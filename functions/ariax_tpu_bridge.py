# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Full-stack Cloud TPU Pallas Mosaic bridge for FreeBindCraft v3.0.0.

Zero heavy top-level imports (pure stdlib at import time). Lazily wires the
complete ``ariax-formers`` Cloud TPU 10-op Pallas Mosaic engine into
ColabDesign AF2 while preserving every FreeBindCraft safety & graph optimization:
  1. ColabDesign compatibility shims (``prng.should_skip_dropout``,
     ``layer_stack.alternating_layer_stack``, ``use_rng`` support).
  2. Pallas TPU BF16 LayerNorm on ``common_modules.LayerNorm`` (strictly AFTER
     the mandatory TPU ``v5p`` Megacore ``prev_*`` optimization barrier).
  3. Full ``EvoformerIteration`` TPU pair/MSA pipeline:
     - Paired VMEM-resident ``TriMul_out -> Drop -> Res -> LN -> TriMul_in``
       (``tpu_resident_trimul_inputs`` / ``tpu_resident_trimul_forward``,
       ``N <= 192, N % 32 == 0``).
     - Resident ``TriAttn`` (``128 <= N <= 192`` on ``v6e``) & ``TriAttn FusedV2``
       with fused ``query_norm + feat_2d_weights`` (``tpu_triangle_ln_bias``) and
       fused residual/dropout.
     - Deferred pair updates + fused ``PairBoundary`` (``tpu_deferred_pair_updates``
       / ``tpu_pair_step`` / ``tpu_pair_boundary``).
     - 3-stage Pallas Mosaic ``TriangleMultiplication`` with fused VJP.
     - Pallas Mosaic ``PairTransition`` (with fused residual add).
     - Pallas Mosaic ``OuterProductMean`` epilogue + ``opm_inv_norm`` hoisting.
     - Fused ``MSARowAttentionWithPairBias`` ``pallas_ln_proj_bias_bf16`` with
       pair passthrough and ``tpu_msa_pair_bias`` / ``tpu_msa_out`` checkpoint tags.
  4. Exact IEEE-FP32 Cloud TPU Fast IPA (``compute_ipa_attn_qk_point_hqk``,
     padding-free ``[H, N, N]`` layout eliminating 32x ``T(8, 128)`` padding) on
     both monomer and multimer ``InvariantPointAttention``.
  5. Graded selective rematerialization (``_tpu_remat.run_tpu_layer_stack`` across
     ``evoformer``, ``extra_msa``, and ``template`` stacks).
"""
from __future__ import annotations

import contextvars
import functools
from typing import Any

_CTX_TPU_EMBED_STACK: contextvars.ContextVar[bool] = contextvars.ContextVar(
    "_fbc_tpu_ariax_embed_stack", default=False
)
_CTX_TPU_TMPL_STACK: contextvars.ContextVar[bool] = contextvars.ContextVar(
    "_fbc_tpu_ariax_tmpl_stack", default=False
)
_HOOKS_INSTALLED: bool = False
_INSTALLED_OPS: tuple[str, ...] = ()


def _maybe_tag_tpu_msa(value: Any, global_config: Any, name: str = "tpu_msa_out") -> Any:
    if bool(getattr(global_config, "use_remat", False)):
        from jax.ad_checkpoint import checkpoint_name

        return checkpoint_name(value, name)
    return value


def _ensure_colabdesign_tpu_compat() -> None:
    """Attach missing helper symbols and register explicit ``Af2ModelBindings`` for ColabDesign."""
    from colabdesign.af.alphafold.model import common_modules, layer_stack, modules, prng, utils
    from ariax_formers.tpu import Af2ModelBindings, set_af2_model_bindings, tpu_ops
    from . import af2_graph_patches

    if not hasattr(prng, "should_skip_dropout"):
        prng.should_skip_dropout = af2_graph_patches.should_skip_dropout

    # Ensure layer_stack classes accept ``use_rng`` even if dead_prng_skip was off.
    ls_cls = getattr(layer_stack, "_LayerStack", None)
    if ls_cls is not None and not getattr(ls_cls, "_fbc_dead_prng_patched", False):
        af2_graph_patches._install_dead_prng_patch()

    if not hasattr(layer_stack, "alternating_layer_stack"):
        def _alternating_layer_stack(
            num_layers: int,
            *,
            even_wrapper=None,
            odd_wrapper=None,
            name=None,
            use_rng: bool = True,
        ):
            return tpu_ops.strided_layer_stack(
                num_layers,
                wrappers=(even_wrapper, odd_wrapper),
                name=name,
                use_rng=use_rng,
            )

        layer_stack.alternating_layer_stack = _alternating_layer_stack

    set_af2_model_bindings(
        Af2ModelBindings(
            layer_stack=layer_stack,
            modules=modules,
            common_modules=common_modules,
            prng=prng,
            utils=utils,
        )
    )


def _install_tpu_layernorm_patch() -> bool:
    """Route eligible BF16 LayerNorms to Pallas TPU AFTER mandatory v5p prev_* barrier."""
    import haiku as hk
    from haiku._src import module as hk_module
    import jax
    from colabdesign.af.alphafold.model import common_modules
    from ariax_formers.tpu import tpu_ops

    cls = getattr(common_modules, "LayerNorm", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_afm_tpu_ln_patched", False):
        return True

    orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)

    def _tpu_ln_call(self, x):
        from . import ariax_formers_bridge, tpu_utils

        name = str(getattr(self, "name", "") or "").lower()
        if "prev" in name and tpu_utils.tpu_needs_prev_layernorm_barrier():
            x = jax.lax.optimization_barrier(x)
        if ariax_formers_bridge.is_tpu_ariax_active() and not hk.running_init():
            fast = tpu_ops.tpu_layernorm_forward(self, x)
            if fast is not None:
                return fast
        return orig_unbound(self, x)

    cls.__call__ = hk_module.wrap_method("__call__", _tpu_ln_call, lambda c=cls: c)
    cls._fbc_afm_tpu_ln_patched = True
    return True


def _install_tpu_dropout_wrapper_patch() -> bool:
    """Layer TPU OPM & fused pair residual hooks onto ``modules.dropout_wrapper``."""
    import haiku as hk
    from colabdesign.af.alphafold.model import modules
    from ariax_formers.tpu import tpu_ops

    orig_dw = getattr(modules, "dropout_wrapper", None)
    if orig_dw is None:
        return False
    if getattr(orig_dw, "_fbc_afm_tpu_dw_patched", False):
        return True
    was_dead_drop = bool(getattr(orig_dw, "_fbc_dead_dropout_patched", False))

    def _tpu_dropout_wrapper(
        module,
        input_act,
        mask,
        safe_key,
        global_config,
        use_dropout,
        output_act=None,
        **kwargs,
    ):
        from . import ariax_formers_bridge

        eff_out = input_act if output_act is None else output_act
        if ariax_formers_bridge.is_tpu_ariax_active() and not hk.running_init():
            if isinstance(module, modules.OuterProductMean):
                fused = tpu_ops.tpu_outer_product_mean_forward(
                    module, input_act, mask, eff_out, safe_key, use_dropout, **kwargs
                )
                if fused is not None:
                    return fused
            if eff_out is input_act and isinstance(
                module,
                (modules.TriangleMultiplication, modules.TriangleAttention, modules.Transition),
            ):
                fused = tpu_ops.tpu_fused_pair_residual(
                    module, input_act, mask, safe_key, use_dropout, **kwargs
                )
                if fused is not None:
                    return fused
        return orig_dw(
            module,
            input_act,
            mask,
            safe_key,
            global_config,
            use_dropout,
            output_act=output_act,
            **kwargs,
        )

    _tpu_dropout_wrapper._fbc_afm_tpu_dw_patched = True  # type: ignore[attr-defined]
    if was_dead_drop:
        _tpu_dropout_wrapper._fbc_dead_dropout_patched = True  # type: ignore[attr-defined]
    modules.dropout_wrapper = _tpu_dropout_wrapper
    return True


def _install_tpu_opm_patch() -> bool:
    """Patch ``modules.OuterProductMean.__call__`` for TPU Mosaic epilogue & fused residual."""
    import haiku as hk
    from haiku._src import module as hk_module
    import jax.numpy as jnp
    from colabdesign.af.alphafold.model import common_modules, modules
    from ariax_formers.tpu import tpu_ops

    cls = getattr(modules, "OuterProductMean", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_afm_tpu_opm_full_patched", False):
        return True
    orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)

    def _tpu_opm_call(
        self,
        act,
        mask,
        *,
        tpu_residual=None,
        tpu_drop_scale=None,
        opm_inv_norm=None,
        is_training: bool = False,
    ):
        from . import ariax_formers_bridge

        if (
            not ariax_formers_bridge.is_tpu_ariax_active()
            or is_training
            or hk.running_init()
        ):
            if tpu_residual is not None:
                delta = orig_unbound(self, act, mask)
                if tpu_drop_scale is not None:
                    delta = delta.astype(jnp.float32) * tpu_drop_scale
                return (tpu_residual.astype(jnp.float32) + delta).astype(tpu_residual.dtype)
            return orig_unbound(self, act, mask)

        gc, cfg = self.global_config, self.config
        c_o = int(cfg.num_outer_channel)
        c_out = int(self.num_output_channel)
        if not tpu_ops.can_use_pallas_opm_epilogue(gc, act, mask, c_o, c_out):
            if tpu_residual is not None:
                delta = orig_unbound(self, act, mask)
                if tpu_drop_scale is not None:
                    delta = delta.astype(jnp.float32) * tpu_drop_scale
                return (tpu_residual.astype(jnp.float32) + delta).astype(tpu_residual.dtype)
            return orig_unbound(self, act, mask)

        mask_f = mask.astype(jnp.float32) if getattr(mask, "dtype", None) == jnp.bool_ else mask
        mask3 = mask_f[..., None].astype(act.dtype)
        act_ln = common_modules.LayerNorm(
            axis=[-1], create_scale=True, create_offset=True, name="layer_norm_input"
        )(act)
        left_act = mask3 * common_modules.Linear(
            c_o, initializer="linear", name="left_projection"
        )(act_ln)
        right_act = mask3 * common_modules.Linear(
            c_o, initializer="linear", name="right_projection"
        )(act_ln)
        init_w = (
            hk.initializers.Constant(0.0)
            if getattr(gc, "zero_init", False)
            else hk.initializers.VarianceScaling(scale=2.0, mode="fan_in")
        )
        output_w = hk.get_parameter(
            "output_w", shape=(c_o, c_o, c_out), dtype=act.dtype, init=init_w
        )
        output_b = hk.get_parameter(
            "output_b",
            shape=(c_out,),
            dtype=act.dtype,
            init=hk.initializers.Constant(0.0),
        )
        return tpu_ops.tpu_opm_epilogue_forward(
            left_act,
            right_act,
            output_w,
            output_b,
            mask_f[..., None],
            opm_inv_norm,
            x_res=tpu_residual,
            drop_scale=tpu_drop_scale,
        )

    cls.__call__ = hk_module.wrap_method("__call__", _tpu_opm_call, lambda c=cls: c)
    cls._fbc_afm_tpu_opm_full_patched = True
    return True


def _install_tpu_msa_row_patch() -> bool:
    """Patch ``modules.MSARowAttentionWithPairBias`` for fused LN+Proj+Bias & pair passthrough."""
    import haiku as hk
    from haiku._src import module as hk_module
    import jax.numpy as jnp
    from colabdesign.af.alphafold.model import common_modules, mapping, modules
    from ariax_formers.tpu import tpu_ops

    cls = getattr(modules, "MSARowAttentionWithPairBias", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_afm_tpu_msarow_patched", False):
        return True
    orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)

    def _tpu_msa_row_call(self, msa_act, msa_mask, pair_act, *, return_pair_passthrough: bool = False):
        from . import ariax_formers_bridge

        if not ariax_formers_bridge.is_tpu_ariax_active() or hk.running_init():
            out = orig_unbound(self, msa_act, msa_mask, pair_act)
            return (pair_act, out) if return_pair_passthrough else out

        c = self.config
        gc = self.global_config
        bias = (1e9 * (msa_mask - 1.0))[:, None, None, :]
        msa_act = common_modules.LayerNorm(
            axis=[-1], create_scale=True, create_offset=True, name="query_norm"
        )(msa_act)

        use_tpu_bias = (
            pair_act.dtype == jnp.bfloat16
            and tpu_ops.tpu_ln_proj_bias_enabled(gc, pair_act, int(c.num_head), msa_row=True)
        )
        if use_tpu_bias:
            with hk.experimental.name_scope("feat_2d_norm"):
                p_scale = hk.get_parameter(
                    "scale",
                    (int(pair_act.shape[-1]),),
                    jnp.float32,
                    init=hk.initializers.Constant(1.0),
                )
                p_offset = hk.get_parameter(
                    "offset",
                    (int(pair_act.shape[-1]),),
                    jnp.float32,
                    init=hk.initializers.Constant(0.0),
                )
        else:
            pair_act_ln = common_modules.LayerNorm(
                axis=[-1], create_scale=True, create_offset=True, name="feat_2d_norm"
            )(pair_act)

        init_factor = 1.0 / jnp.sqrt(int(pair_act.shape[-1]))
        weights = hk.get_parameter(
            "feat_2d_weights",
            shape=(int(pair_act.shape[-1]), int(c.num_head)),
            dtype=msa_act.dtype,
            init=hk.initializers.RandomNormal(stddev=init_factor),
        )
        if use_tpu_bias:
            bias_out = tpu_ops.pallas_ln_proj_bias_bf16(
                pair_act,
                p_scale,
                p_offset,
                weights,
                return_pair_passthrough=bool(return_pair_passthrough),
                use_fast_variance=bool(tpu_ops.active_ln_fast_variance_arg()),
            )
            if return_pair_passthrough:
                pair_act, nonbatched_bias = bias_out
            else:
                nonbatched_bias = bias_out
        else:
            nonbatched_bias = jnp.einsum("qkc,ch->hqk", pair_act_ln, weights)

        nonbatched_bias = _maybe_tag_tpu_msa(nonbatched_bias, gc, "tpu_msa_pair_bias")
        attn_mod = modules.Attention(c, gc, int(msa_act.shape[-1]))
        msa_act = mapping.inference_subbatch(
            attn_mod,
            gc.subbatch_size,
            batched_args=[msa_act, msa_act, bias],
            nonbatched_args=[nonbatched_bias],
            low_memory=False,
        )
        return (pair_act, msa_act) if return_pair_passthrough else msa_act

    cls.__call__ = hk_module.wrap_method("__call__", _tpu_msa_row_call, lambda c=cls: c)
    cls._fbc_afm_tpu_msarow_patched = True
    return True


def _install_tpu_triattn_patch() -> bool:
    """Patch ``modules.TriangleAttention`` for fused LN+Bias, PairBoundary, and FusedV2."""
    import haiku as hk
    from haiku._src import module as hk_module
    import jax.numpy as jnp
    from colabdesign.af.alphafold.model import common_modules, mapping, modules
    from ariax_formers.tpu import tpu_ops

    cls = getattr(modules, "TriangleAttention", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_afm_tpu_triattn_full_patched", False):
        return True
    orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)

    def _tpu_triattn_call(
        self,
        pair_act,
        pair_mask,
        *,
        tpu_update=None,
        tpu_residual_add: bool = False,
        tpu_drop_scale=None,
        return_updated_act: bool = False,
        is_training: bool = False,
    ):
        from . import ariax_formers_bridge

        if (
            not ariax_formers_bridge.is_tpu_ariax_active()
            or is_training
            or hk.running_init()
        ):
            out = orig_unbound(self, pair_act, pair_mask)
            return (pair_act, out) if return_updated_act else out

        c = self.config
        gc = self.global_config
        updated_pair_act = pair_act
        normed_pair_act = None
        nonbatched_bias = None

        init_factor = 1.0 / jnp.sqrt(int(pair_act.shape[-1]))
        weights = hk.get_parameter(
            "feat_2d_weights",
            shape=(int(pair_act.shape[-1]), int(c.num_head)),
            dtype=pair_act.dtype,
            init=hk.initializers.RandomNormal(stddev=init_factor),
        )

        fused = tpu_ops.tpu_triangle_ln_bias(
            gc, pair_act, weights, tpu_update, c.orientation == "per_column"
        )
        if fused is not None:
            updated_pair_act, normed_pair_act, nonbatched_bias = fused
        elif tpu_update is not None:
            updated_pair_act, normed_pair_act = tpu_ops.tpu_pair_boundary(
                pair_act,
                tpu_update,
                "query_norm",
                transpose_norm_out=(c.orientation == "per_column"),
            )

        if normed_pair_act is not None:
            work_act = normed_pair_act
            if c.orientation == "per_column":
                pair_mask = jnp.swapaxes(pair_mask, -1, -2)
        else:
            work_act = updated_pair_act
            if c.orientation == "per_column":
                work_act = jnp.swapaxes(work_act, -2, -3)
                pair_mask = jnp.swapaxes(pair_mask, -1, -2)
            work_act = common_modules.LayerNorm(
                axis=[-1], create_scale=True, create_offset=True, name="query_norm"
            )(work_act)

        if nonbatched_bias is None:
            nonbatched_bias = jnp.einsum("qkc,ch->hqk", work_act, weights)

        if work_act.dtype == jnp.bfloat16:
            out = tpu_ops.tpu_triattn_fused_forward(
                self,
                work_act,
                nonbatched_bias,
                pair_mask,
                x_res=updated_pair_act if tpu_residual_add else None,
                drop_scale=tpu_drop_scale,
            )
            if out is not None:
                if c.orientation == "per_column":
                    out = jnp.swapaxes(out, 0, 1)
                return (updated_pair_act, out) if return_updated_act else out

        if tpu_residual_add:
            raise RuntimeError("tpu_residual_add=True requires tpu_triattn_fused_forward")

        bias = (1e9 * (pair_mask - 1.0))[:, None, None, :]
        attn_mod = modules.Attention(c, gc, int(work_act.shape[-1]))
        out_act = mapping.inference_subbatch(
            attn_mod,
            gc.subbatch_size,
            batched_args=[work_act, work_act, bias],
            nonbatched_args=[nonbatched_bias],
            low_memory=False,
        )
        if c.orientation == "per_column":
            out_act = jnp.swapaxes(out_act, -2, -3)
        return (updated_pair_act, out_act) if return_updated_act else out_act

    cls.__call__ = hk_module.wrap_method("__call__", _tpu_triattn_call, lambda c=cls: c)
    cls._fbc_afm_tpu_triattn_full_patched = True
    return True


def _install_tpu_trimul_patch() -> bool:
    """Patch ``modules.TriangleMultiplication`` for PairBoundary + 3-stage Mosaic."""
    import haiku as hk
    from haiku._src import module as hk_module
    import jax
    import jax.numpy as jnp
    from colabdesign.af.alphafold.model import common_modules, modules, utils
    from ariax_formers.tpu import tpu_ops

    cls = getattr(modules, "TriangleMultiplication", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_afm_tpu_trimul_full_patched", False):
        return True
    orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)

    def _run_normalized_trimul(self, norm_act, left_mask):
        c = self.config
        gc = self.global_config
        mask = left_mask[..., None]
        output_channel = int(norm_act.shape[-1])
        if c.fuse_projection_weights:
            proj_act = mask * common_modules.Linear(
                2 * c.num_intermediate_channel, name="projection"
            )(norm_act)
            gate_values = common_modules.Linear(
                2 * c.num_intermediate_channel,
                name="gate",
                bias_init=1.0,
                initializer=utils.final_init(gc),
            )(norm_act)
            proj_act = proj_act * jax.nn.sigmoid(gate_values)
            left_proj_act = proj_act[:, :, : c.num_intermediate_channel]
            right_proj_act = proj_act[:, :, c.num_intermediate_channel :]
            act = jnp.einsum(c.equation, left_proj_act, right_proj_act)
            act = common_modules.LayerNorm(
                axis=[-1], create_scale=True, create_offset=True, name="center_norm"
            )(act)
        else:
            left_proj_act = mask * common_modules.Linear(
                c.num_intermediate_channel, name="left_projection"
            )(norm_act)
            right_proj_act = mask * common_modules.Linear(
                c.num_intermediate_channel, name="right_projection"
            )(norm_act)
            left_proj_act = left_proj_act * jax.nn.sigmoid(
                common_modules.Linear(
                    c.num_intermediate_channel,
                    bias_init=1.0,
                    initializer=utils.final_init(gc),
                    name="left_gate",
                )(norm_act)
            )
            right_proj_act = right_proj_act * jax.nn.sigmoid(
                common_modules.Linear(
                    c.num_intermediate_channel,
                    bias_init=1.0,
                    initializer=utils.final_init(gc),
                    name="right_gate",
                )(norm_act)
            )
            act = jnp.einsum(c.equation, left_proj_act, right_proj_act)
            act = common_modules.LayerNorm(
                axis=[-1], create_scale=True, create_offset=True, name="center_layer_norm"
            )(act)
        act = common_modules.Linear(
            output_channel, initializer=utils.final_init(gc), name="output_projection"
        )(act)
        gate_out = jax.nn.sigmoid(
            common_modules.Linear(
                output_channel,
                bias_init=1.0,
                initializer=utils.final_init(gc),
                name="gating_linear",
            )(norm_act)
        )
        return act * gate_out

    def _tpu_trimul_call(
        self,
        left_act,
        left_mask,
        *,
        tpu_update=None,
        return_updated_act: bool = False,
        is_training: bool = False,
    ):
        from . import ariax_formers_bridge

        if (
            not ariax_formers_bridge.is_tpu_ariax_active()
            or is_training
            or hk.running_init()
        ):
            out = orig_unbound(self, left_act, left_mask)
            return (left_act, out) if return_updated_act else out

        if tpu_update is not None:
            fused = bool(self.config.fuse_projection_weights)
            updated, normalized = tpu_ops.tpu_pair_boundary(
                left_act,
                tpu_update,
                "left_norm_input" if fused else "layer_norm_input",
            )
            delta = _run_normalized_trimul(self, normalized, left_mask)
            return (updated, delta) if return_updated_act else delta

        fast = tpu_ops.tpu_tri_mul_mosaic_forward(self, left_act, left_mask)
        if fast is not None:
            return (left_act, fast) if return_updated_act else fast

        delta = orig_unbound(self, left_act, left_mask)
        return (left_act, delta) if return_updated_act else delta

    cls.__call__ = hk_module.wrap_method("__call__", _tpu_trimul_call, lambda c=cls: c)
    cls._fbc_afm_tpu_trimul_full_patched = True
    return True


def _install_tpu_transition_patch() -> bool:
    """Patch ``modules.Transition`` for Pallas Mosaic BF16 PairTransition."""
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules
    from ariax_formers.tpu import tpu_ops

    cls = getattr(modules, "Transition", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_afm_tpu_trans_full_patched", False):
        return True
    orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)

    def _tpu_trans_call(self, act, mask, *args, is_training: bool = False, **kwargs):
        from . import ariax_formers_bridge

        if (
            ariax_formers_bridge.is_tpu_ariax_active()
            and not is_training
            and not hk.running_init()
            and not args
            and not kwargs
        ):
            fast = tpu_ops.tpu_transition_forward(self, act, mask)
            if fast is not None:
                return fast
        return orig_unbound(self, act, mask, *args, **kwargs)

    cls.__call__ = hk_module.wrap_method("__call__", _tpu_trans_call, lambda c=cls: c)
    cls._fbc_afm_tpu_trans_full_patched = True
    return True


def _install_tpu_evoformer_iter_patch() -> bool:
    """Patch ``modules.EvoformerIteration`` with full TPU resident/deferred/boundary pipeline."""
    import haiku as hk
    from haiku._src import module as hk_module
    import jax
    import jax.numpy as jnp
    import numpy as np
    from colabdesign.af.alphafold.model import modules, prng
    from ariax_formers.tpu import tpu_ops
    from . import af2_graph_patches

    cls = getattr(modules, "EvoformerIteration", None)
    opm_cls = getattr(modules, "OuterProductMean", None)
    if cls is None or opm_cls is None:
        return False
    af2_graph_patches._ensure_opm_zero_mask_bias(opm_cls)
    if getattr(cls, "_fbc_afm_tpu_evoiter_patched", False):
        return True
    orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)

    def _tpu_evoformer_iter_call(self, activations, masks, use_dropout, safe_key=None):
        from . import ariax_formers_bridge

        if not ariax_formers_bridge.is_tpu_ariax_active() or hk.running_init():
            return orig_unbound(self, activations, masks, use_dropout, safe_key=safe_key)

        c = self.config
        gc = self.global_config
        msa_act, pair_act = activations["msa"], activations["pair"]
        msa_mask, pair_mask = masks["msa"], masks["pair"]

        use_extra_skip = af2_graph_patches.is_extra_msa_skip_active() and bool(self.is_extra_msa)
        if use_extra_skip:
            if isinstance(msa_mask, jax.core.Tracer):
                use_extra_skip = bool(af2_graph_patches._CTX_STATIC_EMPTY_EXTRA_MSA.get())
            else:
                use_extra_skip = bool(np.all(np.asarray(msa_mask) == 0))

        submod_names = (
            af2_graph_patches._EXTRA_SKIP_SUBMODULE_CFG_NAMES
            if use_extra_skip
            else af2_graph_patches._EVO_SUBMODULE_CFG_NAMES
        )
        if af2_graph_patches._skip_all_submod_dropout(c, submod_names, gc, use_dropout):
            sub_keys = iter((af2_graph_patches._NOOP_SAFE_KEY,) * 10)
        else:
            safe_key = prng.SafeKey(hk.next_rng_key()) if safe_key is None else safe_key
            safe_key, *sk_list = safe_key.split(10)
            sub_keys = iter(sk_list)

        dropout_wrapper_fn = functools.partial(
            modules.dropout_wrapper, global_config=gc, use_dropout=use_dropout
        )

        tpu_defer = tpu_ops.tpu_deferred_pair_updates(gc, pair_act, c, use_dropout)
        resident = tpu_ops.tpu_resident_trimul_inputs(gc, pair_act, pair_mask, c, use_dropout)
        defer_opm = resident is None and "outer_product_mean" in tpu_defer
        pending_pair_delta = None

        if use_extra_skip:
            opm_key = next(sub_keys) if c.outer_product_mean.first else None
            next(sub_keys)
            next(sub_keys)
            next(sub_keys)
            if not c.outer_product_mean.first:
                opm_key = next(sub_keys)
            outer_module = modules.OuterProductMean(
                config=c.outer_product_mean,
                global_config=gc,
                num_output_channel=int(pair_act.shape[-1]),
                name="outer_product_mean",
            )
            output_b = outer_module._fbc_zero_mask_bias(msa_act.dtype)
            mask_dtype = jnp.float32 if msa_mask.dtype == jnp.bool_ else msa_mask.dtype
            upd = output_b / jnp.asarray(
                1e-3, dtype=jnp.result_type(output_b.dtype, mask_dtype)
            )
            opm_residual = jnp.broadcast_to(upd.astype(pair_act.dtype), pair_act.shape)
            opm_rate = getattr(c.outer_product_mean, "dropout_rate", 0.0)
            if not af2_graph_patches.should_skip_dropout(opm_rate, gc, use_dropout):
                opm_bdim = (
                    (0 if c.outer_product_mean.orientation == "per_row" else 1)
                    if c.outer_product_mean.shared_dropout
                    else None
                )
                opm_residual = modules.apply_dropout(
                    tensor=opm_residual,
                    safe_key=opm_key,
                    rate=jnp.where(use_dropout, opm_rate, 0),
                    broadcast_dim=opm_bdim,
                )
            if defer_opm:
                pending_pair_delta = opm_residual
            else:
                pair_act = pair_act + opm_residual
        else:
            outer_module = modules.OuterProductMean(
                config=c.outer_product_mean,
                global_config=gc,
                num_output_channel=int(pair_act.shape[-1]),
                name="outer_product_mean",
            )
            opm_inv_norm = masks.get("opm_inv_norm")
            if c.outer_product_mean.first:
                if defer_opm:
                    next(sub_keys)
                    pending_pair_delta = outer_module(
                        msa_act, msa_mask, opm_inv_norm=opm_inv_norm
                    )
                else:
                    pair_act = dropout_wrapper_fn(
                        outer_module,
                        msa_act,
                        msa_mask,
                        safe_key=next(sub_keys),
                        output_act=pair_act,
                        opm_inv_norm=opm_inv_norm,
                    )

            use_msa_pass = (
                pending_pair_delta is None
                and pair_act.dtype == jnp.bfloat16
                and tpu_ops.tpu_ln_proj_bias_passthrough_enabled()
                and tpu_ops.tpu_ln_proj_bias_enabled(
                    gc, pair_act, int(c.msa_row_attention_with_pair_bias.num_head), msa_row=True
                )
            )
            if use_msa_pass:
                row_mod = modules.MSARowAttentionWithPairBias(
                    c.msa_row_attention_with_pair_bias,
                    gc,
                    name="msa_row_attention_with_pair_bias",
                )
                pair_act, row_delta = row_mod(
                    msa_act, msa_mask, pair_act=pair_act, return_pair_passthrough=True
                )
                row_key = next(sub_keys)
                row_rate = getattr(c.msa_row_attention_with_pair_bias, "dropout_rate", 0.0)
                if not af2_graph_patches.should_skip_dropout(row_rate, gc, use_dropout):
                    bdim = (
                        (0 if c.msa_row_attention_with_pair_bias.orientation == "per_row" else 1)
                        if c.msa_row_attention_with_pair_bias.shared_dropout
                        else None
                    )
                    row_delta = modules.apply_dropout(
                        tensor=row_delta,
                        safe_key=row_key,
                        rate=jnp.where(use_dropout, row_rate, 0),
                        broadcast_dim=bdim,
                    )
                msa_act = msa_act + row_delta
            else:
                msa_act = dropout_wrapper_fn(
                    modules.MSARowAttentionWithPairBias(
                        c.msa_row_attention_with_pair_bias,
                        gc,
                        name="msa_row_attention_with_pair_bias",
                    ),
                    msa_act,
                    msa_mask,
                    safe_key=next(sub_keys),
                    pair_act=(
                        pair_act if pending_pair_delta is None else (pair_act + pending_pair_delta)
                    ),
                )

            if not self.is_extra_msa:
                attn_mod = modules.MSAColumnAttention(
                    c.msa_column_attention, gc, name="msa_column_attention"
                )
            else:
                attn_mod = modules.MSAColumnGlobalAttention(
                    c.msa_column_attention, gc, name="msa_column_global_attention"
                )
            msa_act = dropout_wrapper_fn(attn_mod, msa_act, msa_mask, safe_key=next(sub_keys))
            msa_act = dropout_wrapper_fn(
                modules.Transition(c.msa_transition, gc, name="msa_transition"),
                msa_act,
                msa_mask,
                safe_key=next(sub_keys),
            )
            msa_act = _maybe_tag_tpu_msa(msa_act, gc, "tpu_msa_out")

            if not c.outer_product_mean.first:
                if defer_opm:
                    next(sub_keys)
                    pending_pair_delta = outer_module(
                        msa_act, msa_mask, opm_inv_norm=opm_inv_norm
                    )
                else:
                    pair_act = dropout_wrapper_fn(
                        outer_module,
                        msa_act,
                        msa_mask,
                        safe_key=next(sub_keys),
                        output_act=pair_act,
                        opm_inv_norm=opm_inv_norm,
                    )

        tpu_pending = None if pending_pair_delta is None else (pending_pair_delta, None)

        def _pair_submod(submod_name, make_module, cur_pair, p_mask, sk):
            nonlocal tpu_pending
            if tpu_pending is not None or submod_name in tpu_defer:
                updated, tpu_pending = tpu_ops.tpu_pair_step(
                    make_module(),
                    cur_pair,
                    p_mask,
                    sk,
                    use_dropout,
                    tpu_pending,
                    submod_name in tpu_defer,
                )
                return updated
            return dropout_wrapper_fn(make_module(), cur_pair, p_mask, safe_key=sk)

        res = None
        if resident is not None and tpu_pending is None:
            res = tpu_ops.tpu_resident_trimul_forward(
                gc, pair_act, pair_mask, c, resident, sub_keys, use_dropout
            )
        if res is not None:
            pair_act = res
        else:
            pair_act = _pair_submod(
                "triangle_multiplication_outgoing",
                lambda: modules.TriangleMultiplication(
                    c.triangle_multiplication_outgoing,
                    gc,
                    name="triangle_multiplication_outgoing",
                ),
                pair_act,
                pair_mask,
                next(sub_keys),
            )
            pair_act = _pair_submod(
                "triangle_multiplication_incoming",
                lambda: modules.TriangleMultiplication(
                    c.triangle_multiplication_incoming,
                    gc,
                    name="triangle_multiplication_incoming",
                ),
                pair_act,
                pair_mask,
                next(sub_keys),
            )

        pair_act = _pair_submod(
            "triangle_attention_starting_node",
            lambda: modules.TriangleAttention(
                c.triangle_attention_starting_node,
                gc,
                name="triangle_attention_starting_node",
            ),
            pair_act,
            pair_mask,
            next(sub_keys),
        )
        pair_act = _pair_submod(
            "triangle_attention_ending_node",
            lambda: modules.TriangleAttention(
                c.triangle_attention_ending_node,
                gc,
                name="triangle_attention_ending_node",
            ),
            pair_act,
            pair_mask,
            next(sub_keys),
        )
        pair_act = _pair_submod(
            "pair_transition",
            lambda: modules.Transition(c.pair_transition, gc, name="pair_transition"),
            pair_act,
            pair_mask,
            next(sub_keys),
        )
        if tpu_pending is not None:
            pair_act = tpu_ops.apply_pending_pair(pair_act, tpu_pending)
        return {"msa": msa_act, "pair": pair_act}

    cls.__call__ = hk_module.wrap_method("__call__", _tpu_evoformer_iter_call, lambda c=cls: c)
    cls._fbc_afm_tpu_evoiter_patched = True
    return True


def _install_tpu_fast_ipa_hooks() -> bool:
    """Wire exact IEEE-FP32 padding-free TPU Fast IPA on monomer & multimer IPA."""
    import haiku as hk
    from haiku._src import module as hk_module
    import jax
    import jax.numpy as jnp
    import numpy as np
    from colabdesign.af.alphafold.model import common_modules, folding, folding_multimer, geometry
    from ariax_formers.tpu import get_tpu_af2_backend

    ipa_op = get_tpu_af2_backend().get_kernel_ops()["ipa"]

    # 1. Multimer InvariantPointAttention
    fm_ipa = folding_multimer.InvariantPointAttention
    if not getattr(fm_ipa, "_fbc_afm_tpu_ipa_patched", False):
        orig_fm = getattr(fm_ipa.__call__, "__wrapped__", fm_ipa.__call__)

        def _tpu_multi_ipa(
            self,
            inputs_1d,
            inputs_2d,
            mask,
            rigid,
            *,
            attention_2d_bias=None,
            only_attention_2d_bias: bool = False,
        ):
            from . import ariax_formers_bridge

            if (
                only_attention_2d_bias
                or hk.running_init()
                or not ariax_formers_bridge.is_tpu_ariax_active()
            ):
                if only_attention_2d_bias or attention_2d_bias is not None:
                    return orig_fm(
                        self,
                        inputs_1d,
                        inputs_2d,
                        mask,
                        rigid,
                        attention_2d_bias=attention_2d_bias,
                        only_attention_2d_bias=only_attention_2d_bias,
                    )
                return orig_fm(self, inputs_1d, inputs_2d, mask, rigid)
            tpu_mode = ipa_op.mode(self.global_config)
            if tpu_mode == "off":
                if only_attention_2d_bias or attention_2d_bias is not None:
                    return orig_fm(
                        self,
                        inputs_1d,
                        inputs_2d,
                        mask,
                        rigid,
                        attention_2d_bias=attention_2d_bias,
                        only_attention_2d_bias=only_attention_2d_bias,
                    )
                return orig_fm(self, inputs_1d, inputs_2d, mask, rigid)

            num_head = int(self.config.num_head)
            num_point_qk = int(self.config.num_point_qk)
            num_point_v = int(self.config.num_point_v)
            num_scalar_qk = int(self.config.num_scalar_qk)
            num_scalar_v = int(self.config.num_scalar_v)
            num_res, c_in = int(inputs_1d.shape[0]), int(inputs_1d.shape[1])

            point_weights = np.sqrt(1.0 / (max(num_point_qk, 1) * 9.0 / 2.0))
            raw_pw = hk.get_parameter(
                "trainable_point_weights",
                shape=[num_head],
                init=hk.initializers.Constant(np.log(np.exp(1.0) - 1.0)),
            )
            point_weights = point_weights * jnp.logaddexp(raw_pw, jnp.zeros_like(raw_pw))
            scalar_weights = np.sqrt(1.0 / max(num_scalar_qk, 1))

            def _get_lin_params(scope_name, out_shape, *, use_bias=True, init="linear"):
                with hk.experimental.name_scope(scope_name):
                    w_init = common_modules.get_initializer_scale(init, (c_in,))
                    w = hk.get_parameter(
                        "weights", (c_in,) + tuple(out_shape), inputs_1d.dtype, init=w_init
                    )
                    if not use_bias:
                        return w, None
                    b = hk.get_parameter(
                        "bias",
                        tuple(out_shape),
                        inputs_1d.dtype,
                        init=hk.initializers.Constant(0.0),
                    )
                    return w, b

            wq_p, bq_p = _get_lin_params(
                "q_point_projection/point_projection", (num_head, 3 * num_point_qk)
            )
            wk_p, bk_p = _get_lin_params(
                "k_point_projection/point_projection", (num_head, 3 * num_point_qk)
            )
            wv_p, bv_p = _get_lin_params(
                "v_point_projection/point_projection", (num_head, 3 * num_point_v)
            )
            p_qk_dim = 3 * num_point_qk
            p_v_dim = 3 * num_point_v
            w_p_all = jnp.concatenate(
                [
                    wq_p.reshape((c_in, num_head * p_qk_dim)),
                    wk_p.reshape((c_in, num_head * p_qk_dim)),
                    wv_p.reshape((c_in, num_head * p_v_dim)),
                ],
                axis=1,
            )
            b_p_all = jnp.concatenate(
                [
                    bq_p.reshape((num_head * p_qk_dim,)),
                    bk_p.reshape((num_head * p_qk_dim,)),
                    bv_p.reshape((num_head * p_v_dim,)),
                ],
                axis=0,
            )
            p_all = jnp.matmul(inputs_1d, w_p_all, precision=jax.lax.Precision.HIGHEST) + b_p_all
            off_k = num_head * p_qk_dim
            off_v = 2 * off_k
            q_loc = p_all[:, :off_k].reshape((num_res, num_head, 3, num_point_qk))
            k_loc = p_all[:, off_k:off_v].reshape((num_res, num_head, 3, num_point_qk))
            v_loc = p_all[:, off_v:].reshape((num_res, num_head, 3, num_point_v))
            qkv_loc = jnp.concatenate([q_loc, k_loc, v_loc], axis=-1)
            qkv_vec = geometry.Vec3Array(
                qkv_loc[:, :, 0, :], qkv_loc[:, :, 1, :], qkv_loc[:, :, 2, :]
            )
            qkv_glob = rigid[..., None, None].apply_to_point(qkv_vec)
            p_qk = num_point_qk
            qx, qy, qz = qkv_glob.x[:, :, :p_qk], qkv_glob.y[:, :, :p_qk], qkv_glob.z[:, :, :p_qk]
            kx, ky, kz = (
                qkv_glob.x[:, :, p_qk : 2 * p_qk],
                qkv_glob.y[:, :, p_qk : 2 * p_qk],
                qkv_glob.z[:, :, p_qk : 2 * p_qk],
            )
            vx, vy, vz = qkv_glob.x[:, :, 2 * p_qk :], qkv_glob.y[:, :, 2 * p_qk :], qkv_glob.z[:, :, 2 * p_qk :]

            wq_s, _ = _get_lin_params(
                "q_scalar_projection", (num_head, num_scalar_qk), use_bias=False
            )
            wk_s, _ = _get_lin_params(
                "k_scalar_projection", (num_head, num_scalar_qk), use_bias=False
            )
            wv_s, _ = _get_lin_params(
                "v_scalar_projection", (num_head, num_scalar_v), use_bias=False
            )
            s_qk = num_head * num_scalar_qk
            s_v = num_head * num_scalar_v
            w_s_all = jnp.concatenate(
                [
                    wq_s.reshape((c_in, s_qk)),
                    wk_s.reshape((c_in, s_qk)),
                    wv_s.reshape((c_in, s_v)),
                ],
                axis=1,
            )
            s_all = jnp.matmul(inputs_1d, w_s_all, precision=jax.lax.Precision.HIGHEST)
            q_scalar = s_all[:, :s_qk].reshape((num_res, num_head, num_scalar_qk)) * scalar_weights
            k_scalar = s_all[:, s_qk : 2 * s_qk].reshape((num_res, num_head, num_scalar_qk))
            v_scalar = s_all[:, 2 * s_qk :].reshape((num_res, num_head, num_scalar_v))

            attn_qk_point_hqk = ipa_op(
                qx, qy, qz, kx, ky, kz, point_weights, mask=mask, mode=tpu_mode
            )
            attn_qk_scalar_hqk = jnp.matmul(
                jnp.swapaxes(q_scalar, 0, 1),
                jnp.transpose(k_scalar, (1, 2, 0)),
                precision=jax.lax.Precision.HIGHEST,
            )
            attn_logits = attn_qk_scalar_hqk + attn_qk_point_hqk
            if attention_2d_bias is None:
                attention_2d_bias = common_modules.Linear(
                    num_head, precision=jax.lax.Precision.HIGHEST, name="attention_2d"
                )(inputs_2d)
            attn_logits = attn_logits + jnp.transpose(attention_2d_bias, (2, 0, 1))
            mask_2d = mask * jnp.swapaxes(mask, -1, -2)
            attn_logits = (attn_logits - 1e5 * (1.0 - mask_2d[None, :, :])) * np.sqrt(1.0 / 3.0)
            attn_hqk = jax.nn.softmax(attn_logits, axis=-1)

            v_xyz = jnp.concatenate([vx, vy, vz], axis=-1)
            result_scalar = jnp.swapaxes(
                jnp.matmul(
                    attn_hqk, jnp.swapaxes(v_scalar, 0, 1), precision=jax.lax.Precision.HIGHEST
                ),
                0,
                1,
            )
            res_xyz = jnp.swapaxes(
                jnp.matmul(
                    attn_hqk, jnp.swapaxes(v_xyz, 0, 1), precision=jax.lax.Precision.HIGHEST
                ),
                0,
                1,
            )
            result_2d = jnp.matmul(
                jnp.swapaxes(attn_hqk, 0, 1), inputs_2d, precision=jax.lax.Precision.HIGHEST
            )
            flat_shape = [num_res, -1]
            p_v = num_point_v
            result_point_global = geometry.Vec3Array(
                res_xyz[:, :, :p_v].reshape(flat_shape),
                res_xyz[:, :, p_v : 2 * p_v].reshape(flat_shape),
                res_xyz[:, :, 2 * p_v :].reshape(flat_shape),
            )
            result_point_local = rigid[..., None].apply_inverse_to_point(result_point_global)
            final_act = jnp.concatenate(
                [
                    jnp.reshape(result_scalar, flat_shape),
                    result_point_local.x,
                    result_point_local.y,
                    result_point_local.z,
                    result_point_local.norm(self._dist_epsilon),
                    jnp.reshape(result_2d, flat_shape),
                ],
                axis=-1,
            )
            final_init = "zeros" if self._zero_initialize_last else "linear"
            return common_modules.Linear(
                self.config.num_channel,
                initializer=final_init,
                precision=jax.lax.Precision.HIGHEST,
                name="output_projection",
            )(final_act)

        fm_ipa.__call__ = hk_module.wrap_method("__call__", _tpu_multi_ipa, lambda c=fm_ipa: c)
        fm_ipa._fbc_afm_tpu_ipa_patched = True

    # 2. Monomer/pTM InvariantPointAttention
    f_ipa = folding.InvariantPointAttention
    if not getattr(f_ipa, "_fbc_afm_tpu_ipa_patched", False):
        orig_f = getattr(f_ipa.__call__, "__wrapped__", f_ipa.__call__)

        def _tpu_mono_ipa(
            self,
            inputs_1d,
            inputs_2d,
            mask,
            affine,
            *,
            attention_2d_bias=None,
            only_attention_2d_bias: bool = False,
        ):
            from . import ariax_formers_bridge

            if (
                only_attention_2d_bias
                or hk.running_init()
                or not ariax_formers_bridge.is_tpu_ariax_active()
            ):
                if only_attention_2d_bias or attention_2d_bias is not None:
                    return orig_f(
                        self,
                        inputs_1d,
                        inputs_2d,
                        mask,
                        affine,
                        attention_2d_bias=attention_2d_bias,
                        only_attention_2d_bias=only_attention_2d_bias,
                    )
                return orig_f(self, inputs_1d, inputs_2d, mask, affine)
            tpu_mode = ipa_op.mode(self.global_config)
            if tpu_mode == "off":
                if only_attention_2d_bias or attention_2d_bias is not None:
                    return orig_f(
                        self,
                        inputs_1d,
                        inputs_2d,
                        mask,
                        affine,
                        attention_2d_bias=attention_2d_bias,
                        only_attention_2d_bias=only_attention_2d_bias,
                    )
                return orig_f(self, inputs_1d, inputs_2d, mask, affine)

            num_res, c_in = int(inputs_1d.shape[0]), int(inputs_1d.shape[1])
            num_head = int(self.config.num_head)
            num_scalar_qk = int(self.config.num_scalar_qk)
            num_point_qk = int(self.config.num_point_qk)
            num_scalar_v = int(self.config.num_scalar_v)
            num_point_v = int(self.config.num_point_v)
            num_output = int(self.config.num_channel)

            def _get_lin_params(scope_name, out_dim):
                with hk.experimental.name_scope(scope_name):
                    w_init = common_modules.get_initializer_scale("linear", (c_in,))
                    w = hk.get_parameter("weights", (c_in, out_dim), inputs_1d.dtype, init=w_init)
                    b = hk.get_parameter(
                        "bias", (out_dim,), inputs_1d.dtype, init=hk.initializers.Constant(0.0)
                    )
                    return w, b

            s_q_dim = num_head * num_scalar_qk
            s_kv_dim = num_head * (num_scalar_v + num_scalar_qk)
            p_q_dim = num_head * 3 * num_point_qk
            p_kv_dim = num_head * 3 * (num_point_qk + num_point_v)
            wq_s, bq_s = _get_lin_params("q_scalar", s_q_dim)
            wkv_s, bkv_s = _get_lin_params("kv_scalar", s_kv_dim)
            wq_p, bq_p = _get_lin_params("q_point_local", p_q_dim)
            wkv_p, bkv_p = _get_lin_params("kv_point_local", p_kv_dim)
            w_all = jnp.concatenate([wq_s, wkv_s, wq_p, wkv_p], axis=1)
            b_all = jnp.concatenate([bq_s, bkv_s, bq_p, bkv_p], axis=0)
            proj_all = jnp.matmul(inputs_1d, w_all, precision=jax.lax.Precision.HIGHEST) + b_all

            off_skv = s_q_dim
            off_pq = off_skv + s_kv_dim
            off_pkv = off_pq + p_q_dim
            q_scalar = jnp.reshape(proj_all[:, :off_skv], [num_res, num_head, num_scalar_qk])
            kv_scalar = jnp.reshape(
                proj_all[:, off_skv:off_pq], [num_res, num_head, num_scalar_v + num_scalar_qk]
            )
            k_scalar, v_scalar = jnp.split(kv_scalar, [num_scalar_qk], axis=-1)

            q_loc = jnp.split(proj_all[:, off_pq:off_pkv], 3, axis=-1)
            kv_loc = jnp.split(proj_all[:, off_pkv:], 3, axis=-1)
            qkv_loc = [jnp.concatenate([ql, kvl], axis=-1) for ql, kvl in zip(q_loc, kv_loc)]
            qkv_global = affine.apply_to_point(qkv_loc, extra_dims=1)
            q_pt_split = num_head * num_point_qk
            q_point = [
                jnp.reshape(x[:, :q_pt_split], [num_res, num_head, num_point_qk])
                for x in qkv_global
            ]
            kv_point_global = [
                jnp.reshape(x[:, q_pt_split:], [num_res, num_head, num_point_qk + num_point_v])
                for x in qkv_global
            ]
            k_point, v_point = list(
                zip(*[jnp.split(x, [num_point_qk], axis=-1) for x in kv_point_global])
            )

            scalar_weights = np.sqrt(1.0 / (3.0 * max(num_scalar_qk, 1)))
            trainable_point_weights = jax.nn.softplus(
                hk.get_parameter(
                    "trainable_point_weights",
                    shape=[num_head],
                    init=hk.initializers.Constant(np.log(np.exp(1.0) - 1.0)),
                )
            )
            point_weights_1d = (
                np.sqrt(1.0 / (3.0 * max(num_point_qk, 1) * 9.0 / 2.0)) * trainable_point_weights
            )

            attn_qk_point = ipa_op(
                q_point[0],
                q_point[1],
                q_point[2],
                k_point[0],
                k_point[1],
                k_point[2],
                point_weights_1d,
                mask=mask,
                mode=tpu_mode,
            )
            v = jnp.swapaxes(v_scalar, -2, -3)
            q = jnp.swapaxes(scalar_weights * q_scalar, -2, -3)
            k = jnp.swapaxes(k_scalar, -2, -3)
            attn_logits = (
                jnp.matmul(q, jnp.swapaxes(k, -2, -1), precision=jax.lax.Precision.HIGHEST)
                + attn_qk_point
            )
            if attention_2d_bias is None:
                attention_2d = common_modules.Linear(
                    num_head, precision=jax.lax.Precision.HIGHEST, name="attention_2d"
                )(inputs_2d)
                attention_2d = np.sqrt(1.0 / 3.0) * jnp.transpose(attention_2d, [2, 0, 1])
            else:
                attention_2d = attention_2d_bias
            attn_logits = attn_logits + attention_2d
            mask_2d = mask * jnp.swapaxes(mask, -1, -2)
            attn_logits = attn_logits - 1e5 * (1.0 - mask_2d)
            attn = jax.nn.softmax(attn_logits)

            result_scalar = jnp.reshape(
                jnp.swapaxes(
                    jnp.matmul(attn, v, precision=jax.lax.Precision.HIGHEST), -2, -3
                ),
                [num_res, num_head * num_scalar_v],
            )
            v_point_h = [jnp.swapaxes(x, -2, -3) for x in v_point]
            result_point_global = [
                jnp.reshape(
                    jnp.swapaxes(
                        jnp.matmul(attn, vx, precision=jax.lax.Precision.HIGHEST), -2, -3
                    ),
                    [num_res, num_head * num_point_v],
                )
                for vx in v_point_h
            ]
            result_point_local = affine.invert_point(result_point_global, extra_dims=1)
            point_norm = jnp.sqrt(
                self._dist_epsilon
                + jnp.square(result_point_local[0])
                + jnp.square(result_point_local[1])
                + jnp.square(result_point_local[2])
            )
            result_2d = jnp.reshape(
                jnp.matmul(
                    jnp.swapaxes(attn, 0, 1), inputs_2d, precision=jax.lax.Precision.HIGHEST
                ),
                [num_res, num_head * int(inputs_2d.shape[-1])],
            )
            final_act = jnp.concatenate(
                [result_scalar, *result_point_local, point_norm, result_2d], axis=-1
            )
            final_init = "zeros" if self._zero_initialize_last else "linear"
            return common_modules.Linear(
                num_output,
                initializer=final_init,
                precision=jax.lax.Precision.HIGHEST,
                name="output_projection",
            )(final_act)

        f_ipa.__call__ = hk_module.wrap_method("__call__", _tpu_mono_ipa, lambda c=f_ipa: c)
        f_ipa._fbc_afm_tpu_ipa_patched = True

    return True


def _install_tpu_w3_remat_layer_stack_hook() -> bool:
    """Route ColabDesign Evoformer/ExtraMSA/Template stacks through ``_tpu_remat.run_tpu_layer_stack``."""
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import layer_stack, modules, modules_multimer
    from ariax_formers.tpu import get_tpu_af2_backend
    from . import af2_graph_patches

    remat_op = get_tpu_af2_backend().get_kernel_ops()["remat"]

    # Tag functions passed through hk.remat so layer_stack can unwrap & apply W3 strided remat.
    if not getattr(hk.remat, "_fbc_afm_tpu_w3_remat_tagger", False):
        orig_remat = hk.remat

        def _tagging_remat(fun, *, prevent_cse=True, policy=None, static_argnums=()):
            from . import ariax_formers_bridge

            wrapped = orig_remat(
                fun,
                prevent_cse=prevent_cse,
                policy=policy,
                static_argnums=static_argnums,
            )
            if (
                ariax_formers_bridge.is_tpu_ariax_active()
                and policy is None
                and not static_argnums
                and (_CTX_TPU_EMBED_STACK.get() or _CTX_TPU_TMPL_STACK.get())
            ):
                try:
                    wrapped._fbc_tpu_unrematted_fn = fun
                except Exception:
                    pass
            return wrapped

        _tagging_remat._fbc_afm_tpu_w3_remat_tagger = True  # type: ignore[attr-defined]
        if getattr(orig_remat, "_fbc_tpu_remat_patched", False):
            _tagging_remat._fbc_tpu_remat_patched = True  # type: ignore[attr-defined]
            _tagging_remat._fbc_orig_remat = getattr(orig_remat, "_fbc_orig_remat", orig_remat)  # type: ignore[attr-defined]
        hk.remat = _tagging_remat

    orig_ls_fn = layer_stack.layer_stack
    if not getattr(orig_ls_fn, "_fbc_afm_tpu_w3_ls_patched", False):
        def _tpu_w3_layer_stack(num_layers: int, with_state: bool = False, unroll: int = 1, name=None, **kwargs):
            def _iterate(f):
                fallback = orig_ls_fn(
                    num_layers, with_state=with_state, unroll=unroll, name=name, **kwargs
                )(f)

                @functools.wraps(f)
                def _wrapped(*stack_args):
                    from . import ariax_formers_bridge

                    if (
                        not ariax_formers_bridge.is_tpu_ariax_active()
                        or with_state
                        or hk.running_init()
                        or not (_CTX_TPU_EMBED_STACK.get() or _CTX_TPU_TMPL_STACK.get())
                    ):
                        return fallback(*stack_args)

                    unrematted = getattr(f, "_fbc_tpu_unrematted_fn", None)
                    if unrematted is None:
                        return fallback(*stack_args)

                    # Determine stack_kind, seq_len, and global_config cleanly.
                    if _CTX_TPU_TMPL_STACK.get():
                        stack_kind = "template"
                        init_x = stack_args[0] if len(stack_args) == 1 else stack_args
                        act_0 = init_x[0] if isinstance(init_x, tuple) and init_x else init_x
                        seq_len = int(act_0.shape[0]) if getattr(act_0, "ndim", 0) >= 2 else None
                        gc = None
                        for cell in getattr(unrematted, "__closure__", None) or ():
                            try:
                                val = cell.cell_contents
                            except ValueError:
                                continue
                            if hasattr(val, "global_config"):
                                gc = val.global_config
                                break
                    else:
                        evo_iter = None
                        gc = None
                        for cell in getattr(unrematted, "__closure__", None) or ():
                            try:
                                val = cell.cell_contents
                            except ValueError:
                                continue
                            if isinstance(val, modules.EvoformerIteration):
                                evo_iter = val
                                gc = val.global_config
                                break
                        if evo_iter is None:
                            return fallback(*stack_args)
                        stack_kind = "extra_msa" if bool(evo_iter.is_extra_msa) else "evoformer"
                        init_x = stack_args[0] if len(stack_args) == 1 else stack_args
                        act_dict = init_x[0] if isinstance(init_x, tuple) and init_x else None
                        pair = act_dict.get("pair") if isinstance(act_dict, dict) else None
                        seq_len = int(pair.shape[0]) if getattr(pair, "ndim", 0) >= 2 else None

                    if gc is None or seq_len is None:
                        return fallback(*stack_args)

                    skip_hk_rng = bool(
                        af2_graph_patches.is_dead_prng_skip_active()
                        and af2_graph_patches._CTX_STATIC_DROPOUT_OFF.get()
                    )
                    # Temporarily suppress recursion into _tpu_w3_layer_stack while _tpu_remat runs.
                    tok_e = _CTX_TPU_EMBED_STACK.set(False)
                    tok_t = _CTX_TPU_TMPL_STACK.set(False)
                    try:
                        return remat_op.run_layer_stack(
                            int(num_layers),
                            unrematted,
                            init_x,
                            gc,
                            seq_len=seq_len,
                            use_rng=not skip_hk_rng,
                            stack_kind=stack_kind,
                            name=name,
                        )
                    finally:
                        _CTX_TPU_EMBED_STACK.reset(tok_e)
                        _CTX_TPU_TMPL_STACK.reset(tok_t)

                return _wrapped

            return _iterate

        _tpu_w3_layer_stack._fbc_afm_tpu_w3_ls_patched = True  # type: ignore[attr-defined]
        layer_stack.layer_stack = _tpu_w3_layer_stack

    for mod in (modules, modules_multimer):
        cls = getattr(mod, "EmbeddingsAndEvoformer", None)
        if cls is not None and not getattr(cls, "_fbc_afm_tpu_w3_embed_patched", False):
            orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)

            def _make_e(fn):
                def _wrapped_e(self, *args, **kwargs):
                    tok = _CTX_TPU_EMBED_STACK.set(True)
                    try:
                        return fn(self, *args, **kwargs)
                    finally:
                        _CTX_TPU_EMBED_STACK.reset(tok)

                return _wrapped_e

            cls.__call__ = hk_module.wrap_method("__call__", _make_e(orig_unbound), lambda c=cls: c)
            cls._fbc_afm_tpu_w3_embed_patched = True

    ste_cls = getattr(modules_multimer, "SingleTemplateEmbedding", None)
    if ste_cls is not None and not getattr(ste_cls, "_fbc_afm_tpu_w3_tmpl_patched", False):
        orig_ste = getattr(ste_cls.__call__, "__wrapped__", ste_cls.__call__)

        def _wrapped_ste(self, *args, **kwargs):
            tok = _CTX_TPU_TMPL_STACK.set(True)
            try:
                return orig_ste(self, *args, **kwargs)
            finally:
                _CTX_TPU_TMPL_STACK.reset(tok)

        ste_cls.__call__ = hk_module.wrap_method("__call__", _wrapped_ste, lambda c=ste_cls: c)
        ste_cls._fbc_afm_tpu_w3_tmpl_patched = True

    return True


def install_tpu_ariax_hooks() -> dict[str, Any]:
    """Install the complete Cloud TPU ``ariax-formers`` Pallas Mosaic + W3 remat stack."""
    global _HOOKS_INSTALLED, _INSTALLED_OPS
    if _HOOKS_INSTALLED:
        return {"active": True, "ops": _INSTALLED_OPS}

    from . import ariax_formers_bridge

    ariax_formers_bridge.unpatch_colabdesign_plugin_if_active()
    _ensure_colabdesign_tpu_compat()
    ops: list[str] = []
    if _install_tpu_layernorm_patch():
        ops.append("pallas_ln_bf16")
    if _install_tpu_dropout_wrapper_patch():
        ops.append("fused_pair_residual")
    if _install_tpu_opm_patch():
        ops.append("opm_mosaic")
    if _install_tpu_msa_row_patch():
        ops.append("msa_row_ln_proj_bias")
    if _install_tpu_triattn_patch():
        ops.append("triattn_fused_v2_resident")
    if _install_tpu_trimul_patch():
        ops.append("trimul_3stage_resident")
    if _install_tpu_transition_patch():
        ops.append("pair_transition_mosaic")
    if _install_tpu_evoformer_iter_patch():
        ops.append("evo_pair_boundary_resident")
    if _install_tpu_fast_ipa_hooks():
        ops.append("fast_ipa_fp32")
    if _install_tpu_w3_remat_layer_stack_hook():
        ops.append("w3_remat_tiers")

    _HOOKS_INSTALLED = True
    _INSTALLED_OPS = tuple(ops)
    return {"active": True, "ops": _INSTALLED_OPS}
