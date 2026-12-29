# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""StructureModule runtime Haiku monkeypatches (1A): hoisted IPA ``attention_2d``
and gated final-iter-only sidechains for BOTH multimer (``folding_multimer``)
and monomer/pTM (``folding``).

Zero heavy top-level imports; loaded lazily by ``functions.af2_graph_patches``.
"""
from __future__ import annotations

import contextlib
import contextvars
import copy
import os

import jax
import jax.numpy as jnp
import numpy as np

_CTX_SM_ALL_SIDECHAINS: contextvars.ContextVar[bool] = contextvars.ContextVar(
    "_fbc_sm_all_sidechains", default=False
)
_TRUE_VALUES: frozenset[str] = frozenset({"1", "true", "yes", "on"})
_FALSE_VALUES: frozenset[str] = frozenset({"0", "false", "no", "off"})


@contextlib.contextmanager
def sm_all_sidechains_context(active: bool = True):
    """Require all StructureModule fold iterations to compute sidechains (e.g. ``use_sidechains=True``)."""
    tok = _CTX_SM_ALL_SIDECHAINS.set(bool(active))
    try:
        yield
    finally:
        _CTX_SM_ALL_SIDECHAINS.reset(tok)


def _gc_bool(global_config, key: str) -> bool:
    if global_config is None:
        return False
    if isinstance(global_config, dict):
        return bool(global_config.get(key, False))
    getter = getattr(global_config, "get", None)
    if callable(getter):
        try:
            return bool(getter(key, False))
        except Exception:
            pass
    return bool(getattr(global_config, key, False))


def should_compute_all_sidechains(config, global_config) -> bool:
    """Return True when all ``num_layer`` iterations should compute sidechains inside a single ``hk.scan``.

    Live multi-arch GPU profiling (Ada SM89, Blackwell SM120) showed that splitting
    the differentiated ``grad_fn`` StructureModule scan into ``7+1`` regresses step
    time by +26..36 ms and compile time by +4..18 s (breaking backward scan fusion),
    whereas hoisting ``attention_2d`` with a single 8-iter ``hk.scan`` beats stock
    with zero extra VRAM. Therefore, in default ``auto`` mode:
      - Forward-only validation (``fbc_val_only=True`` or ``validation_mode=True``):
        uses ``7+1`` final-iter-only sidechains (no backward scan).
      - Differentiated design ``grad_fn``: keeps a single 8-iter ``hk.scan`` with
        hoisted ``attention_2d`` (set ``FREEBINDCRAFT_AF2_SM_FINAL_ONLY_SC=1`` or
        ``config.final_iter_sidechain_only=True`` to force ``7+1`` in design).
    """
    if _CTX_SM_ALL_SIDECHAINS.get():
        return True
    if _gc_bool(global_config, "fbc_sm_all_sidechains") or _gc_bool(global_config, "use_sidechains"):
        return True
    if config is not None:
        cfg_flag = (
            config.get("final_iter_sidechain_only", None)
            if hasattr(config, "get")
            else getattr(config, "final_iter_sidechain_only", None)
        )
        if cfg_flag is not None:
            return not bool(cfg_flag)
    raw = str(os.environ.get("FREEBINDCRAFT_AF2_SM_FINAL_ONLY_SC", "auto")).strip().lower()
    if raw in _TRUE_VALUES:
        return False
    if raw in _FALSE_VALUES:
        return True
    is_val_only = _gc_bool(global_config, "fbc_val_only") or _gc_bool(global_config, "validation_mode")
    return not is_val_only


def install_sm_opt_patch(
    *,
    is_active_fn,
    should_skip_dropout_fn,
    should_compute_all_sidechains_fn=should_compute_all_sidechains,
) -> bool:
    """Install idempotent StructureModule hoisted IPA ``attention_2d`` + final-iter-only sidechain patches.

    Covers BOTH multimer (``folding_multimer``) and monomer/pTM (``folding``) StructureModules:
      1. Hoists loop-invariant ``attention_2d`` linear projection once outside the 8-iter ``hk.scan``
         while preserving exact Haiku parameter paths
         (``structure_module/fold_iteration/invariant_point_attention/attention_2d``).
      2. Splits the ``num_layer`` scan into ``num_layer - 1`` head iterations (``compute_sidechain=False``)
         plus 1 final iteration (``compute_sidechain=True``) strictly when ``not use_sidechains``.
    """
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af import model as af_model_mod
    from colabdesign.af.alphafold.common import residue_constants
    from colabdesign.af.alphafold.model import (
        all_atom_multimer,
        common_modules,
        folding,
        folding_multimer,
        geometry,
        modules,
        prng,
        quat_affine,
    )

    # --- 1. Multimer InvariantPointAttention ---
    fm_ipa = folding_multimer.InvariantPointAttention
    if not getattr(fm_ipa, "_fbc_sm_opt_patched", False):
        orig_fm_ipa = getattr(fm_ipa.__call__, "__wrapped__", fm_ipa.__call__)

        def _patched_fm_ipa_call(
            self,
            inputs_1d,
            inputs_2d,
            mask,
            rigid,
            *,
            attention_2d_bias=None,
            only_attention_2d_bias: bool = False,
        ):
            if not only_attention_2d_bias and attention_2d_bias is None:
                return orig_fm_ipa(self, inputs_1d, inputs_2d, mask, rigid)
            num_head = self.config.num_head
            if only_attention_2d_bias:
                return common_modules.Linear(num_head, name="attention_2d")(inputs_2d)

            attn_logits = 0.0
            num_point_qk = self.config.num_point_qk
            point_variance = max(num_point_qk, 1) * 9.0 / 2
            point_weights = np.sqrt(1.0 / point_variance)
            softplus = lambda x: jnp.logaddexp(x, jnp.zeros_like(x))
            raw_point_weights = hk.get_parameter(
                "trainable_point_weights",
                shape=[num_head],
                init=hk.initializers.Constant(np.log(np.exp(1.0) - 1.0)),
            )
            point_weights *= softplus(raw_point_weights)
            q_point = folding_multimer.PointProjection(
                [num_head, num_point_qk], self.global_config, name="q_point_projection"
            )(inputs_1d, rigid)
            k_point = folding_multimer.PointProjection(
                [num_head, num_point_qk], self.global_config, name="k_point_projection"
            )(inputs_1d, rigid)
            dist2 = geometry.square_euclidean_distance(
                q_point[:, None, :, :], k_point[None, :, :, :], epsilon=0.0
            )
            attn_logits += -0.5 * jnp.sum(point_weights[:, None] * dist2, axis=-1)

            num_scalar_qk = self.config.num_scalar_qk
            scalar_weights = np.sqrt(1.0 / (max(num_scalar_qk, 1) * 1.0))
            q_scalar = common_modules.Linear(
                [num_head, num_scalar_qk], use_bias=False, name="q_scalar_projection"
            )(inputs_1d)
            k_scalar = common_modules.Linear(
                [num_head, num_scalar_qk], use_bias=False, name="k_scalar_projection"
            )(inputs_1d)
            attn_logits += jnp.einsum("qhc,khc->qkh", q_scalar * scalar_weights, k_scalar)
            attn_logits += attention_2d_bias

            mask_2d = mask * jnp.swapaxes(mask, -1, -2)
            attn_logits -= 1e5 * (1.0 - mask_2d[..., None])
            attn_logits *= np.sqrt(1.0 / 3)
            attn = jax.nn.softmax(attn_logits, axis=-2)

            num_scalar_v = self.config.num_scalar_v
            v_scalar = common_modules.Linear(
                [num_head, num_scalar_v], use_bias=False, name="v_scalar_projection"
            )(inputs_1d)
            result_scalar = jnp.einsum("qkh, khc->qhc", attn, v_scalar)

            num_point_v = self.config.num_point_v
            v_point = folding_multimer.PointProjection(
                [num_head, num_point_v], self.global_config, name="v_point_projection"
            )(inputs_1d, rigid)
            result_point_global = jax.tree_util.tree_map(
                lambda x: jnp.sum(attn[..., None] * x, axis=-3), v_point[None]
            )
            num_query_residues, _ = inputs_1d.shape
            flat_shape = [num_query_residues, -1]
            output_features = [jnp.reshape(result_scalar, flat_shape)]
            result_point_global = jax.tree_util.tree_map(
                lambda r: jnp.reshape(r, flat_shape), result_point_global
            )
            result_point_local = rigid[..., None].apply_inverse_to_point(result_point_global)
            output_features.extend([result_point_local.x, result_point_local.y, result_point_local.z])
            output_features.append(result_point_local.norm(self._dist_epsilon))
            result_attention_over_2d = jnp.einsum("ijh, ijc->ihc", attn, inputs_2d)
            output_features.append(jnp.reshape(result_attention_over_2d, flat_shape))
            final_init = "zeros" if self._zero_initialize_last else "linear"
            return common_modules.Linear(
                self.config.num_channel, initializer=final_init, name="output_projection"
            )(jnp.concatenate(output_features, axis=-1))

        fm_ipa.__call__ = hk_module.wrap_method("__call__", _patched_fm_ipa_call, lambda c=fm_ipa: c)
        fm_ipa._fbc_sm_opt_patched = True

    # --- 2. Multimer FoldIteration ---
    fm_fi = folding_multimer.FoldIteration
    if not getattr(fm_fi, "_fbc_sm_opt_patched", False):
        orig_fm_fi = getattr(fm_fi.__call__, "__wrapped__", fm_fi.__call__)

        def _patched_fm_fi_call(
            self,
            activations,
            aatype,
            sequence_mask,
            update_rigid,
            initial_act,
            use_dropout,
            safe_key=None,
            static_feat_2d=None,
            *,
            attention_2d_bias=None,
            only_attention_2d_bias: bool = False,
            compute_sidechain: bool = True,
        ):
            if (
                not only_attention_2d_bias
                and attention_2d_bias is None
                and compute_sidechain
            ):
                return orig_fm_fi(
                    self,
                    activations,
                    aatype,
                    sequence_mask,
                    update_rigid,
                    initial_act,
                    use_dropout,
                    safe_key=safe_key,
                    static_feat_2d=static_feat_2d,
                )
            c = self.config
            attention_module = getattr(self, "_fbc_ipa_module", None)
            if attention_module is None:
                attention_module = folding_multimer.InvariantPointAttention(self.config, self.global_config)
                self._fbc_ipa_module = attention_module
            if only_attention_2d_bias:
                return attention_module(
                    inputs_1d=None,
                    inputs_2d=static_feat_2d,
                    mask=None,
                    rigid=None,
                    only_attention_2d_bias=True,
                )

            if safe_key is None:
                safe_key = prng.SafeKey(hk.next_rng_key())

            def safe_dropout_fn(tensor, safe_key):
                if should_skip_dropout_fn(getattr(c, "dropout", None), self.global_config, use_dropout):
                    return tensor
                return modules.apply_dropout(
                    tensor=tensor,
                    safe_key=safe_key,
                    rate=jnp.where(use_dropout, c.dropout, 0),
                )

            rigid = activations["rigid"]
            act = activations["act"]
            act += attention_module(
                inputs_1d=act,
                inputs_2d=static_feat_2d,
                mask=sequence_mask,
                rigid=rigid,
                attention_2d_bias=attention_2d_bias,
            )

            safe_key, *sub_keys = safe_key.split(3)
            sub_keys = iter(sub_keys)
            act = safe_dropout_fn(act, next(sub_keys))
            act = common_modules.LayerNorm(
                axis=-1, create_scale=True, create_offset=True, name="attention_layer_norm"
            )(act)
            final_init = "zeros" if self.global_config.zero_init else "linear"

            input_act = act
            for i in range(c.num_layer_in_transition):
                init = "relu" if i < c.num_layer_in_transition - 1 else final_init
                act = common_modules.Linear(c.num_channel, initializer=init, name="transition")(act)
                if i < c.num_layer_in_transition - 1:
                    act = jax.nn.relu(act)
            act += input_act
            act = safe_dropout_fn(act, next(sub_keys))
            act = common_modules.LayerNorm(
                axis=-1, create_scale=True, create_offset=True, name="transition_layer_norm"
            )(act)
            if update_rigid:
                rigid_update = folding_multimer.QuatRigid(self.global_config, init=final_init)(act)
                rigid = rigid @ rigid_update

            outputs = {"rigid": rigid}
            if compute_sidechain:
                outputs["sc"] = folding_multimer.MultiRigidSidechain(c.sidechain, self.global_config)(
                    rigid.scale_translation(c.position_scale), [act, initial_act], aatype
                )
            rigid = geometry.Rigid3Array(rigid.rotation, rigid.translation)
            return {"act": act, "rigid": rigid}, outputs

        fm_fi.__call__ = hk_module.wrap_method("__call__", _patched_fm_fi_call, lambda c=fm_fi: c)
        fm_fi._fbc_sm_opt_patched = True

    # --- 3. Multimer generate_monomer_rigids ---
    orig_gen_multi = getattr(folding_multimer, "generate_monomer_rigids", None)
    if orig_gen_multi is not None and not getattr(orig_gen_multi, "_fbc_sm_opt_patched", False):
        def _patched_generate_monomer_rigids(representations, batch, config, global_config, safe_key):
            if not is_active_fn() or hk.running_init() or config.num_layer < 1:
                return orig_gen_multi(representations, batch, config, global_config, safe_key)
            c = config
            sequence_mask = batch["seq_mask"][:, None]
            act = common_modules.LayerNorm(
                axis=-1, create_scale=True, create_offset=True, name="single_layer_norm"
            )(representations["single"])
            initial_act = act
            act = common_modules.Linear(c.num_channel, name="initial_projection")(act)

            if "initial_atom_pos" in batch:
                atom = residue_constants.atom_order
                atom_pos = batch["initial_atom_pos"]
                if global_config.bfloat16:
                    atom_pos = atom_pos.astype(jnp.float32)
                atom_pos = geometry.Vec3Array.from_array(atom_pos)
                rigid = all_atom_multimer.make_transform_from_reference(
                    a_xyz=atom_pos[:, atom["N"]],
                    b_xyz=atom_pos[:, atom["CA"]],
                    c_xyz=atom_pos[:, atom["C"]],
                ).scale_translation(1 / c.position_scale)
            else:
                rigid = geometry.Rigid3Array.identity(sequence_mask.shape[:-1])

            fold_iteration = folding_multimer.FoldIteration(c, global_config, name="fold_iteration")
            assert len(batch["seq_mask"].shape) == 1
            activations = {"act": act, "rigid": rigid}
            act_2d = common_modules.LayerNorm(
                axis=-1, create_scale=True, create_offset=True, name="pair_layer_norm"
            )(representations["pair"])

            use_dropout = batch.get("use_dropout", False)
            attention_2d_bias = fold_iteration(
                None,
                aatype=None,
                sequence_mask=None,
                update_rigid=False,
                initial_act=None,
                use_dropout=use_dropout,
                safe_key=None,
                static_feat_2d=act_2d,
                only_attention_2d_bias=True,
            )

            def _run_iter(act_carry, key, *, compute_sidechain: bool):
                return fold_iteration(
                    act_carry,
                    initial_act=initial_act,
                    static_feat_2d=act_2d,
                    aatype=batch["aatype"],
                    safe_key=prng.SafeKey(key),
                    sequence_mask=sequence_mask,
                    update_rigid=True,
                    use_dropout=use_dropout,
                    attention_2d_bias=attention_2d_bias,
                    compute_sidechain=compute_sidechain,
                )

            keys = jax.random.split(safe_key.get(), c.num_layer)
            final_only_sc = not should_compute_all_sidechains_fn(c, global_config)
            if final_only_sc:
                if c.num_layer > 1:
                    activations, head_outputs = hk.scan(
                        lambda a, k: _run_iter(a, k, compute_sidechain=False),
                        activations,
                        keys[:-1],
                    )
                else:
                    head_outputs = None
                activations, final_output = _run_iter(activations, keys[-1], compute_sidechain=True)
                if head_outputs is not None:
                    all_rigids = jax.tree_util.tree_map(
                        lambda h, l: jnp.concatenate([h, l[None]], axis=0),
                        head_outputs["rigid"],
                        final_output["rigid"],
                    )
                else:
                    all_rigids = jax.tree_util.tree_map(lambda l: l[None], final_output["rigid"])
                output = {
                    "rigid": all_rigids,
                    "sc": jax.tree_util.tree_map(lambda x: x[None], final_output["sc"]),
                }
            else:
                activations, output = hk.scan(
                    lambda a, k: _run_iter(a, k, compute_sidechain=True),
                    activations,
                    keys,
                )
            output["act"] = activations["act"]
            return output

        _patched_generate_monomer_rigids._fbc_sm_opt_patched = True
        folding_multimer.generate_monomer_rigids = _patched_generate_monomer_rigids

    # --- 4. Monomer/pTM InvariantPointAttention ---
    f_ipa = folding.InvariantPointAttention
    if not getattr(f_ipa, "_fbc_sm_opt_patched", False):
        orig_f_ipa = getattr(f_ipa.__call__, "__wrapped__", f_ipa.__call__)

        def _patched_f_ipa_call(
            self,
            inputs_1d,
            inputs_2d,
            mask,
            affine,
            *,
            attention_2d_bias=None,
            only_attention_2d_bias: bool = False,
        ):
            if not only_attention_2d_bias and attention_2d_bias is None:
                return orig_f_ipa(self, inputs_1d, inputs_2d, mask, affine)
            num_head = self.config.num_head
            attention_2d_weights = np.sqrt(1.0 / 3)
            if only_attention_2d_bias:
                attention_2d = common_modules.Linear(num_head, name="attention_2d")(inputs_2d)
                return attention_2d_weights * jnp.transpose(attention_2d, [2, 0, 1])

            num_residues, _ = inputs_1d.shape
            num_scalar_qk = self.config.num_scalar_qk
            num_point_qk = self.config.num_point_qk
            num_scalar_v = self.config.num_scalar_v
            num_point_v = self.config.num_point_v
            num_output = self.config.num_channel
            assert num_scalar_qk > 0
            assert num_point_qk > 0
            assert num_point_v > 0

            q_scalar = jnp.reshape(
                common_modules.Linear(num_head * num_scalar_qk, name="q_scalar")(inputs_1d),
                [num_residues, num_head, num_scalar_qk],
            )
            kv_scalar = jnp.reshape(
                common_modules.Linear(num_head * (num_scalar_v + num_scalar_qk), name="kv_scalar")(inputs_1d),
                [num_residues, num_head, num_scalar_v + num_scalar_qk],
            )
            k_scalar, v_scalar = jnp.split(kv_scalar, [num_scalar_qk], axis=-1)

            q_point_local = jnp.split(
                common_modules.Linear(num_head * 3 * num_point_qk, name="q_point_local")(inputs_1d),
                3,
                axis=-1,
            )
            q_point = [
                jnp.reshape(x, [num_residues, num_head, num_point_qk])
                for x in affine.apply_to_point(q_point_local, extra_dims=1)
            ]
            kv_point_local = jnp.split(
                common_modules.Linear(
                    num_head * 3 * (num_point_qk + num_point_v), name="kv_point_local"
                )(inputs_1d),
                3,
                axis=-1,
            )
            kv_point_global = [
                jnp.reshape(x, [num_residues, num_head, num_point_qk + num_point_v])
                for x in affine.apply_to_point(kv_point_local, extra_dims=1)
            ]
            k_point, v_point = list(zip(*[jnp.split(x, [num_point_qk], axis=-1) for x in kv_point_global]))

            scalar_variance = max(num_scalar_qk, 1) * 1.0
            point_variance = max(num_point_qk, 1) * 9.0 / 2
            num_logit_terms = 3
            scalar_weights = np.sqrt(1.0 / (num_logit_terms * scalar_variance))
            point_weights = np.sqrt(1.0 / (num_logit_terms * point_variance))
            trainable_point_weights = jax.nn.softplus(
                hk.get_parameter(
                    "trainable_point_weights",
                    shape=[num_head],
                    init=hk.initializers.Constant(np.log(np.exp(1.0) - 1.0)),
                )
            )
            point_weights *= jnp.expand_dims(trainable_point_weights, axis=1)

            v_point = [jnp.swapaxes(x, -2, -3) for x in v_point]
            q_point = [jnp.swapaxes(x, -2, -3) for x in q_point]
            k_point = [jnp.swapaxes(x, -2, -3) for x in k_point]
            dist2 = sum(
                folding.squared_difference(qx[:, :, None, :], kx[:, None, :, :])
                for qx, kx in zip(q_point, k_point)
            )
            attn_qk_point = -0.5 * jnp.sum(point_weights[:, None, None, :] * dist2, axis=-1)

            v = jnp.swapaxes(v_scalar, -2, -3)
            q = jnp.swapaxes(scalar_weights * q_scalar, -2, -3)
            k = jnp.swapaxes(k_scalar, -2, -3)
            attn_logits = jnp.matmul(q, jnp.swapaxes(k, -2, -1)) + attn_qk_point + attention_2d_bias

            mask_2d = mask * jnp.swapaxes(mask, -1, -2)
            attn_logits -= 1e5 * (1.0 - mask_2d)
            attn = jax.nn.softmax(attn_logits)

            result_scalar = jnp.swapaxes(jnp.matmul(attn, v), -2, -3)
            result_point_global = [
                jnp.swapaxes(jnp.sum(attn[:, :, :, None] * vx[:, None, :, :], axis=-2), -2, -3)
                for vx in v_point
            ]
            output_features = [jnp.reshape(result_scalar, [num_residues, num_head * num_scalar_v])]
            result_point_global = [
                jnp.reshape(r, [num_residues, num_head * num_point_v]) for r in result_point_global
            ]
            result_point_local = affine.invert_point(result_point_global, extra_dims=1)
            output_features.extend(result_point_local)
            output_features.append(
                jnp.sqrt(
                    self._dist_epsilon
                    + jnp.square(result_point_local[0])
                    + jnp.square(result_point_local[1])
                    + jnp.square(result_point_local[2])
                )
            )
            result_attention_over_2d = jnp.einsum("hij, ijc->ihc", attn, inputs_2d)
            num_out = num_head * result_attention_over_2d.shape[-1]
            output_features.append(jnp.reshape(result_attention_over_2d, [num_residues, num_out]))
            final_init = "zeros" if self._zero_initialize_last else "linear"
            return common_modules.Linear(
                num_output, initializer=final_init, name="output_projection"
            )(jnp.concatenate(output_features, axis=-1))

        f_ipa.__call__ = hk_module.wrap_method("__call__", _patched_f_ipa_call, lambda c=f_ipa: c)
        f_ipa._fbc_sm_opt_patched = True

    # --- 5. Monomer/pTM FoldIteration ---
    f_fi = folding.FoldIteration
    if not getattr(f_fi, "_fbc_sm_opt_patched", False):
        orig_f_fi = getattr(f_fi.__call__, "__wrapped__", f_fi.__call__)

        def _patched_f_fi_call(
            self,
            activations,
            sequence_mask,
            update_affine,
            initial_act,
            use_dropout,
            safe_key=None,
            static_feat_2d=None,
            aatype=None,
            *,
            attention_2d_bias=None,
            only_attention_2d_bias: bool = False,
            compute_sidechain: bool = True,
        ):
            if (
                not only_attention_2d_bias
                and attention_2d_bias is None
                and compute_sidechain
            ):
                return orig_f_fi(
                    self,
                    activations,
                    sequence_mask,
                    update_affine,
                    initial_act,
                    use_dropout,
                    safe_key=safe_key,
                    static_feat_2d=static_feat_2d,
                    aatype=aatype,
                )
            c = self.config
            attention_module = getattr(self, "_fbc_ipa_module", None)
            if attention_module is None:
                attention_module = folding.InvariantPointAttention(self.config, self.global_config)
                self._fbc_ipa_module = attention_module
            if only_attention_2d_bias:
                return attention_module(
                    inputs_1d=None,
                    inputs_2d=static_feat_2d,
                    mask=None,
                    affine=None,
                    only_attention_2d_bias=True,
                )

            if safe_key is None:
                safe_key = prng.SafeKey(hk.next_rng_key())

            def safe_dropout_fn(tensor, safe_key):
                if should_skip_dropout_fn(getattr(c, "dropout", None), self.global_config, use_dropout):
                    return tensor
                return prng.safe_dropout(
                    tensor=tensor,
                    safe_key=safe_key,
                    rate=jnp.where(use_dropout, c.dropout, 0),
                )

            affine = quat_affine.QuatAffine.from_tensor(activations["affine"])
            act = activations["act"]
            act += attention_module(
                inputs_1d=act,
                inputs_2d=static_feat_2d,
                mask=sequence_mask,
                affine=affine,
                attention_2d_bias=attention_2d_bias,
            )
            safe_key, *sub_keys = safe_key.split(3)
            sub_keys = iter(sub_keys)
            act = safe_dropout_fn(act, next(sub_keys))
            act = common_modules.LayerNorm(
                axis=[-1], create_scale=True, create_offset=True, name="attention_layer_norm"
            )(act)
            final_init = "zeros" if self.global_config.zero_init else "linear"

            input_act = act
            for i in range(c.num_layer_in_transition):
                init = "relu" if i < c.num_layer_in_transition - 1 else final_init
                act = common_modules.Linear(c.num_channel, initializer=init, name="transition")(act)
                if i < c.num_layer_in_transition - 1:
                    act = jax.nn.relu(act)
            act += input_act
            act = safe_dropout_fn(act, next(sub_keys))
            act = common_modules.LayerNorm(
                axis=[-1], create_scale=True, create_offset=True, name="transition_layer_norm"
            )(act)
            if update_affine:
                affine_update = common_modules.Linear(
                    6, initializer=final_init, name="affine_update"
                )(act)
                affine = affine.pre_compose(affine_update)

            affine_tensor = affine.to_tensor()
            outputs = {"affine": affine_tensor}
            if compute_sidechain:
                outputs["sc"] = folding.MultiRigidSidechain(c.sidechain, self.global_config)(
                    affine.scale_translation(c.position_scale), [act, initial_act], aatype
                )
            return {"act": act, "affine": affine_tensor}, outputs

        f_fi.__call__ = hk_module.wrap_method("__call__", _patched_f_fi_call, lambda c=f_fi: c)
        f_fi._fbc_sm_opt_patched = True

    # --- 6. Monomer/pTM generate_affines ---
    orig_gen_mono = getattr(folding, "generate_affines", None)
    if orig_gen_mono is not None and not getattr(orig_gen_mono, "_fbc_sm_opt_patched", False):
        def _patched_generate_affines(representations, batch, config, global_config, safe_key):
            if not is_active_fn() or hk.running_init() or config.num_layer < 1:
                return orig_gen_mono(representations, batch, config, global_config, safe_key)
            c = config
            sequence_mask = batch["seq_mask"][:, None]
            act = common_modules.LayerNorm(
                axis=[-1], create_scale=True, create_offset=True, name="single_layer_norm"
            )(representations["single"])
            initial_act = act
            act = common_modules.Linear(c.num_channel, name="initial_projection")(act)

            if "initial_atom_pos" in batch:
                atom = residue_constants.atom_order
                atom_pos = batch["initial_atom_pos"]
                if global_config.bfloat16:
                    atom_pos = atom_pos.astype(jnp.float32)
                rot, trans = quat_affine.make_transform_from_reference(
                    n_xyz=atom_pos[:, atom["N"]],
                    ca_xyz=atom_pos[:, atom["CA"]],
                    c_xyz=atom_pos[:, atom["C"]],
                )
                affine = quat_affine.QuatAffine(
                    quaternion=quat_affine.rot_to_quat(rot, unstack_inputs=True),
                    translation=trans,
                    rotation=rot,
                    unstack_inputs=True,
                ).scale_translation(1 / c.position_scale)
            else:
                affine = folding.generate_new_affine(sequence_mask)

            fold_iteration = folding.FoldIteration(c, global_config, name="fold_iteration")
            assert len(batch["seq_mask"].shape) == 1
            activations = {"act": act, "affine": affine.to_tensor()}
            act_2d = common_modules.LayerNorm(
                axis=[-1], create_scale=True, create_offset=True, name="pair_layer_norm"
            )(representations["pair"])

            use_dropout = batch.get("use_dropout", False)
            attention_2d_bias = fold_iteration(
                None,
                sequence_mask=None,
                update_affine=False,
                initial_act=None,
                use_dropout=use_dropout,
                safe_key=None,
                static_feat_2d=act_2d,
                aatype=None,
                only_attention_2d_bias=True,
            )

            def _run_iter(act_carry, key, *, compute_sidechain: bool):
                return fold_iteration(
                    act_carry,
                    initial_act=initial_act,
                    static_feat_2d=act_2d,
                    safe_key=prng.SafeKey(key),
                    sequence_mask=sequence_mask,
                    update_affine=True,
                    aatype=batch["aatype"],
                    use_dropout=use_dropout,
                    attention_2d_bias=attention_2d_bias,
                    compute_sidechain=compute_sidechain,
                )

            keys = jax.random.split(safe_key.get(), c.num_layer)
            final_only_sc = not should_compute_all_sidechains_fn(c, global_config)
            if final_only_sc:
                if c.num_layer > 1:
                    activations, head_outputs = hk.scan(
                        lambda a, k: _run_iter(a, k, compute_sidechain=False),
                        activations,
                        keys[:-1],
                    )
                else:
                    head_outputs = None
                activations, final_output = _run_iter(activations, keys[-1], compute_sidechain=True)
                if head_outputs is not None:
                    all_affines = jnp.concatenate(
                        [head_outputs["affine"], final_output["affine"][None]], axis=0
                    )
                else:
                    all_affines = final_output["affine"][None]
                output = {
                    "affine": all_affines,
                    "sc": jax.tree_util.tree_map(lambda x: x[None], final_output["sc"]),
                }
            else:
                activations, output = hk.scan(
                    lambda a, k: _run_iter(a, k, compute_sidechain=True),
                    activations,
                    keys,
                )
            output["act"] = activations["act"]
            return output

        _patched_generate_affines._fbc_sm_opt_patched = True
        folding.generate_affines = _patched_generate_affines

    # --- 7. Propagate ColabDesign partial-protocol `use_sidechains=True` via global_config ---
    orig_get_model = getattr(af_model_mod.mk_af_model, "_get_model", None)
    if orig_get_model is not None and not getattr(orig_get_model, "_fbc_sm_opt_patched", False):
        def _sm_opt_get_model(self, cfg, callback=None):
            need_all_sc = bool(
                getattr(self, "protocol", "") == "partial"
                and (getattr(self, "_args", None) or {}).get("use_sidechains", False)
            )
            if need_all_sc and cfg is not None:
                cfg = copy.deepcopy(cfg)
                gc = getattr(getattr(cfg, "model", None), "global_config", None)
                if gc is not None:
                    if isinstance(gc, dict):
                        gc["fbc_sm_all_sidechains"] = True
                    elif callable(getattr(gc, "unlocked", None)) and getattr(gc, "is_locked", False):
                        with gc.unlocked():
                            gc.fbc_sm_all_sidechains = True
                    else:
                        gc.fbc_sm_all_sidechains = True
            return orig_get_model(self, cfg, callback=callback)

        _sm_opt_get_model._fbc_sm_opt_patched = True
        af_model_mod.mk_af_model._get_model = _sm_opt_get_model

    return True


def snapshot_sm_opt_state() -> dict:
    """Capture mutable ColabDesign symbols touched by StructureModule optimizations."""
    from colabdesign.af import model as af_model_mod
    from colabdesign.af.alphafold.model import folding, folding_multimer

    return {
        "fold_mono_sm_flag": getattr(folding.FoldIteration, "_fbc_sm_opt_patched", None),
        "fold_multi_sm_flag": getattr(folding_multimer.FoldIteration, "_fbc_sm_opt_patched", None),
        "ipa_mono_call": folding.InvariantPointAttention.__call__,
        "ipa_mono_sm_flag": getattr(folding.InvariantPointAttention, "_fbc_sm_opt_patched", None),
        "ipa_multi_call": folding_multimer.InvariantPointAttention.__call__,
        "ipa_multi_sm_flag": getattr(folding_multimer.InvariantPointAttention, "_fbc_sm_opt_patched", None),
        "gen_affines": folding.generate_affines,
        "gen_monomer_rigids": folding_multimer.generate_monomer_rigids,
        "af_get_model": af_model_mod.mk_af_model._get_model,
    }


def restore_sm_opt_state(snap: dict) -> None:
    """Restore mutable ColabDesign symbols captured by ``snapshot_sm_opt_state``."""
    from colabdesign.af import model as af_model_mod
    from colabdesign.af.alphafold.model import folding, folding_multimer

    for obj, attr, val in (
        (folding.FoldIteration, "_fbc_sm_opt_patched", snap.get("fold_mono_sm_flag")),
        (folding_multimer.FoldIteration, "_fbc_sm_opt_patched", snap.get("fold_multi_sm_flag")),
        (folding.InvariantPointAttention, "_fbc_sm_opt_patched", snap.get("ipa_mono_sm_flag")),
        (folding_multimer.InvariantPointAttention, "_fbc_sm_opt_patched", snap.get("ipa_multi_sm_flag")),
    ):
        if val is None and hasattr(obj, attr):
            delattr(obj, attr)
        elif val is not None:
            setattr(obj, attr, val)
    if "ipa_mono_call" in snap:
        folding.InvariantPointAttention.__call__ = snap["ipa_mono_call"]
    if "ipa_multi_call" in snap:
        folding_multimer.InvariantPointAttention.__call__ = snap["ipa_multi_call"]
    if "gen_affines" in snap:
        folding.generate_affines = snap["gen_affines"]
    if "gen_monomer_rigids" in snap:
        folding_multimer.generate_monomer_rigids = snap["gen_monomer_rigids"]
    if "af_get_model" in snap:
        af_model_mod.mk_af_model._get_model = snap["af_get_model"]
