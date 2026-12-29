# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Shared pure-JAX AF2 graph patches (CUDA, TPU & Metal): shallow-MSA bilinear OPM,
static zero-mask `extra_msa_stack` skip, static dead-dropout bypass, N_seq==1
MSA column attention collapse, StructureModule hoisted IPA `attention_2d` +
final-iteration-only sidechains (single owner per backend: `af2_sm_patches` on
CUDA/TPU/CPU, Metal pruning on Metal), dead PRNG split pruning, and zero-template
TemplateEmbedding short-circuit.
Set `FREEBINDCRAFT_AF2_GRAPH_PATCHES=0` (or `--no-fast-kernels`) to disable all.
"""
from __future__ import annotations

import contextlib
import contextvars
import functools
import os
import sys
import warnings

import jax
import jax.numpy as jnp
import numpy as np

_TRUE_VALUES = frozenset({"1", "true", "yes", "on"})
_STRICT_FALSE_VALUES = frozenset({"0", "false", "no", "off"})
_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})
_DEFAULT_FAST_OPM_MAX_NSEQ = 8
_EXTRA_MSA_SKIP_ENABLED = False
_FAST_OPM_ENABLED = False
_FAST_OPM_MAX_NSEQ = _DEFAULT_FAST_OPM_MAX_NSEQ
_SKIP_DEAD_DROPOUT_ENABLED = False
_AF2_SM_OPT_ENABLED = False
_MSACOL_NSEQ1_COLLAPSE_ENABLED = False
_SM_HOIST_IPA_BIAS_ENABLED = False
_SM_FINAL_ITER_SC_ENABLED = False
_SKIP_DEAD_PRNG_ENABLED = False
_TEMPLATE_ZERO_SKIP_ENABLED = False
_CTX_STATIC_EMPTY_EXTRA_MSA: contextvars.ContextVar[bool] = contextvars.ContextVar("_fbc_static_empty_extra_msa", default=False)
_CTX_STATIC_DROPOUT_OFF: contextvars.ContextVar[bool] = contextvars.ContextVar("_fbc_static_dropout_off", default=False)
_CTX_FOLD_SKIP_DROPOUT: contextvars.ContextVar[bool] = contextvars.ContextVar("_fbc_fold_skip_dropout", default=False)
_FOLD_DROPOUT_MODS = frozenset({"colabdesign.af.alphafold.model.folding", "colabdesign.af.alphafold.model.folding_multimer", "functions.af2_graph_patches", "functions.af2_sm_patches"})
_CTX_IPA_2D_BIAS: contextvars.ContextVar[object] = contextvars.ContextVar("_fbc_ipa_2d_bias", default=None)
_CTX_SKIP_SIDECHAIN: contextvars.ContextVar[bool] = contextvars.ContextVar("_fbc_skip_sidechain", default=False)
_CTX_REQUIRE_ALL_SIDECHAINS: contextvars.ContextVar[bool] = contextvars.ContextVar("_fbc_require_all_sidechains", default=False)


class _NoOpSafeKey:
    """Placeholder SafeKey used only when dropout is statically skipped."""

    def get(self):
        raise RuntimeError("NoOpSafeKey.get() must not be called when dropout is statically skipped.")

    def split(self, num_keys: int = 2):
        return (self,) + (None,) * (num_keys - 1)

    def duplicate(self, num_keys: int = 2):
        return (self,) * num_keys


_NOOP_SAFE_KEY = _NoOpSafeKey()
_EVO_SUBMODULE_CFG_NAMES = (
    "outer_product_mean",
    "msa_row_attention_with_pair_bias",
    "msa_column_attention",
    "msa_transition",
    "triangle_multiplication_outgoing",
    "triangle_multiplication_incoming",
    "triangle_attention_starting_node",
    "triangle_attention_ending_node",
    "pair_transition",
)
_EXTRA_SKIP_SUBMODULE_CFG_NAMES = (
    "outer_product_mean",
    "triangle_multiplication_outgoing",
    "triangle_multiplication_incoming",
    "triangle_attention_starting_node",
    "triangle_attention_ending_node",
    "pair_transition",
)


def _env_disabled(name: str, *, default: str = "1") -> bool:
    return os.environ.get(name, default).strip().lower() in _FALSE_VALUES

def _master_disabled() -> bool:
    raw = os.environ.get("FREEBINDCRAFT_AF2_GRAPH_PATCHES")
    if raw is not None and raw.strip() != "":
        return raw.strip().lower() in _FALSE_VALUES
    if os.environ.get("FREEBINDCRAFT_NO_FAST_KERNELS", "").strip().lower() in ("1", "true", "yes", "on"):
        return True
    try:
        backend = str(jax.default_backend()).lower()
    except Exception:
        backend = ""
    if backend in ("gpu", "cuda"):
        return _env_disabled("FREEBINDCRAFT_CUDA_FAST_KERNELS")
    if backend == "metal":
        return _env_disabled("FREEBINDCRAFT_METAL_FAST_KERNELS")
    if backend == "tpu":
        return _env_disabled("FREEBINDCRAFT_TPU_FAST_KERNELS")
    return (
        (_env_disabled("FREEBINDCRAFT_CUDA_FAST_KERNELS") and _env_disabled("FREEBINDCRAFT_METAL_FAST_KERNELS"))
        or _env_disabled("FREEBINDCRAFT_TPU_FAST_KERNELS")
    )

def _parse_int_env(name: str, default: int) -> int:
    raw = os.environ.get(name, "").strip()
    if not raw:
        return default
    try:
        return int(raw)
    except ValueError:
        warnings.warn(f"Invalid integer value for {name}={raw!r}; using default {default}.", RuntimeWarning)
        return default

def _is_metal_backend() -> bool:
    try:
        return jax.default_backend().lower() == "metal"
    except Exception:
        return False

def _extra_msa_skip_env_enabled(environ=None) -> bool:
    """Resolve effective extra_msa_skip env toggle with unified Metal precedence."""
    env = os.environ if environ is None else environ
    checks = (("FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP", _STRICT_FALSE_VALUES),) if _is_metal_backend() else ()
    for key, false_vals in (*checks, ("FREEBINDCRAFT_EXTRA_MSA_SKIP", _FALSE_VALUES)):
        raw = env.get(key)
        if raw is not None and str(raw).strip() != "":
            norm = str(raw).strip().lower()
            if norm in _TRUE_VALUES or norm in false_vals:
                return norm in _TRUE_VALUES
    return True

def is_extra_msa_skip_active() -> bool:
    return _EXTRA_MSA_SKIP_ENABLED and not _env_disabled("FREEBINDCRAFT_AF2_GRAPH_PATCHES") and _extra_msa_skip_env_enabled()

def skip_dead_dropout_enabled(environ=None) -> bool:
    return str((os.environ if environ is None else environ).get("FREEBINDCRAFT_SKIP_DEAD_DROPOUT", "1")).strip().lower() not in _FALSE_VALUES

def is_dead_dropout_skip_active() -> bool:
    return _SKIP_DEAD_DROPOUT_ENABLED and not _env_disabled("FREEBINDCRAFT_AF2_GRAPH_PATCHES") and skip_dead_dropout_enabled()

def af2_sm_opt_enabled(environ=None) -> bool:
    return str((os.environ if environ is None else environ).get("FREEBINDCRAFT_AF2_SM_OPT", "1")).strip().lower() not in _FALSE_VALUES

def is_af2_sm_opt_active() -> bool:
    return _AF2_SM_OPT_ENABLED and not _env_disabled("FREEBINDCRAFT_AF2_GRAPH_PATCHES") and af2_sm_opt_enabled()

def is_msacol_nseq1_collapse_active() -> bool:
    return (
        _MSACOL_NSEQ1_COLLAPSE_ENABLED
        and not _env_disabled("FREEBINDCRAFT_AF2_GRAPH_PATCHES")
        and not _env_disabled("FREEBINDCRAFT_MSACOL_NSEQ1_COLLAPSE")
    )


def is_sm_hoist_ipa_bias_active() -> bool:
    return (
        _SM_HOIST_IPA_BIAS_ENABLED
        and not _env_disabled("FREEBINDCRAFT_AF2_GRAPH_PATCHES")
        and not _env_disabled("FREEBINDCRAFT_SM_HOIST_IPA_BIAS")
    )


def is_sm_final_iter_sc_active() -> bool:
    return (
        _SM_FINAL_ITER_SC_ENABLED
        and not _env_disabled("FREEBINDCRAFT_AF2_GRAPH_PATCHES")
        and not _env_disabled("FREEBINDCRAFT_SM_FINAL_ITER_SC")
    )


def is_dead_prng_skip_active() -> bool:
    return (
        _SKIP_DEAD_PRNG_ENABLED
        and not _env_disabled("FREEBINDCRAFT_AF2_GRAPH_PATCHES")
        and not _env_disabled("FREEBINDCRAFT_SKIP_DEAD_PRNG")
    )


def is_template_zero_skip_active() -> bool:
    return (
        _TEMPLATE_ZERO_SKIP_ENABLED
        and not _env_disabled("FREEBINDCRAFT_AF2_GRAPH_PATCHES")
        and not _env_disabled("FREEBINDCRAFT_TEMPLATE_ZERO_SKIP")
    )


def _is_static_zero_rate(rate) -> bool:
    return isinstance(rate, (int, float, np.integer, np.floating)) and not isinstance(rate, bool) and float(rate) == 0.0

def should_skip_dropout(rate, global_config, use_dropout) -> bool:
    """Return True iff dropout is provably a static no-op (ignores global_config.deterministic; fails closed on None rate)."""
    del global_config
    if not is_dead_dropout_skip_active():
        return False
    if _is_static_zero_rate(rate):
        return True
    if rate is None:
        return False
    if isinstance(use_dropout, (bool, np.bool_)):
        return not bool(use_dropout)
    if isinstance(use_dropout, jax.core.Tracer):
        return _CTX_STATIC_DROPOUT_OFF.get()
    if getattr(use_dropout, "ndim", -1) == 0:
        try:
            return _CTX_STATIC_DROPOUT_OFF.get() and not bool(np.asarray(use_dropout))
        except Exception:
            return False
    return False

def _caller_is_fold_iteration_dropout() -> bool:
    """Return True only when invoked directly from FoldIteration's own ``safe_dropout_fn``."""
    try:
        frame = sys._getframe(2)
        return bool(frame is not None and frame.f_code.co_name == "safe_dropout_fn" and frame.f_globals.get("__name__", "") in _FOLD_DROPOUT_MODS)
    except Exception:
        return False

@contextlib.contextmanager
def _bool_ctx(var: contextvars.ContextVar[bool], active: bool):
    tok = var.set(bool(active))
    try:
        yield
    finally:
        var.reset(tok)

def static_empty_extra_msa_context(active: bool = True):
    """Mark a trace/call whose `extra_msa_mask` is statically guaranteed all-zero."""
    return _bool_ctx(_CTX_STATIC_EMPTY_EXTRA_MSA, active)

def static_dropout_off_context(active: bool = True):
    """Mark a validation-only trace/call whose dynamic `use_dropout` is statically False."""
    return _bool_ctx(_CTX_STATIC_DROPOUT_OFF, active)

def sm_all_sidechains_context(active: bool = True):
    """Require all StructureModule fold iterations to compute sidechains (e.g. ``use_sidechains=True``)."""
    from . import af2_sm_patches
    return af2_sm_patches.sm_all_sidechains_context(active)

def require_all_iter_sidechains_context(active: bool = True):
    """Force all-iteration MultiRigidSidechain execution inside StructureModule."""
    return _bool_ctx(_CTX_REQUIRE_ALL_SIDECHAINS, active)


def _install_dead_dropout_patch() -> bool:
    """Install idempotent dead-dropout bypass on ColabDesign dropout sites and FoldIteration."""
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import folding, folding_multimer, modules, prng
    orig_dw = getattr(modules, "dropout_wrapper", None)
    if orig_dw is not None and not getattr(orig_dw, "_fbc_dead_dropout_patched", False):
        def _patched_dropout_wrapper(module, input_act, mask, safe_key, global_config, use_dropout, output_act=None, **kwargs):
            output_act = input_act if output_act is None else output_act
            residual = module(input_act, mask, **kwargs)
            if not should_skip_dropout(getattr(module.config, "dropout_rate", None), global_config, use_dropout):
                bdim = (0 if module.config.orientation == "per_row" else 1) if module.config.shared_dropout else None
                residual = modules.apply_dropout(tensor=residual, safe_key=safe_key, rate=jnp.where(use_dropout, module.config.dropout_rate, 0), broadcast_dim=bdim)
            return output_act + residual
        _patched_dropout_wrapper._fbc_dead_dropout_patched = True
        remat_mod = sys.modules.get("functions.af2_remat_policy")
        if remat_mod is not None and getattr(remat_mod, "_AF2_REMAT_PATCH_INSTALLED", False):
            modules.dropout_wrapper = remat_mod.wrap_dropout_wrapper(_patched_dropout_wrapper)
        else:
            modules.dropout_wrapper = _patched_dropout_wrapper
    for mod, attr in ((modules, "apply_dropout"), (prng, "safe_dropout")):
        orig_fn = getattr(mod, attr, None)
        if orig_fn is not None and not getattr(orig_fn, "_fbc_dead_dropout_patched", False):
            def _make_drop_wrap(fn):
                def _wrapped(*, tensor, safe_key, rate, **kw):
                    if is_dead_dropout_skip_active() and (_is_static_zero_rate(rate) or (_CTX_FOLD_SKIP_DROPOUT.get() and _caller_is_fold_iteration_dropout())):
                        return tensor
                    return fn(tensor=tensor, safe_key=safe_key, rate=rate, **kw)
                _wrapped._fbc_dead_dropout_patched = True
                return _wrapped
            setattr(mod, attr, _make_drop_wrap(orig_fn))
    for fcls, ud_idx in ((folding.FoldIteration, 4), (folding_multimer.FoldIteration, 5)):
        if not getattr(fcls, "_fbc_dead_dropout_patched", False):
            orig_fc = getattr(fcls.__call__, "__wrapped__", fcls.__call__)
            def _make_fold_wrap(fn, idx):
                def _wrapped(self, *args, **kwargs):
                    ud = kwargs["use_dropout"] if "use_dropout" in kwargs else (args[idx] if len(args) > idx else True)
                    tok = _CTX_FOLD_SKIP_DROPOUT.set(should_skip_dropout(getattr(self.config, "dropout", None), self.global_config, ud))
                    try:
                        return fn(self, *args, **kwargs)
                    finally:
                        _CTX_FOLD_SKIP_DROPOUT.reset(tok)
                return _wrapped
            fcls.__call__ = hk_module.wrap_method("__call__", _make_fold_wrap(orig_fc, ud_idx), lambda c=fcls: c)
            fcls._fbc_dead_dropout_patched = True
    return True

def enable_dead_dropout_skip() -> bool:
    global _SKIP_DEAD_DROPOUT_ENABLED
    _SKIP_DEAD_DROPOUT_ENABLED = _install_dead_dropout_patch() or _SKIP_DEAD_DROPOUT_ENABLED
    return _SKIP_DEAD_DROPOUT_ENABLED

def _ensure_opm_zero_mask_bias(cls) -> None:
    if hasattr(cls, "_fbc_zero_mask_bias"):
        return
    import haiku as hk
    from haiku._src import module as hk_module
    def _zero_mask_bias(self, out_dtype):
        return hk.get_parameter("output_b", shape=(int(self.num_output_channel),), dtype=out_dtype, init=hk.initializers.Constant(0.0))
    cls._fbc_zero_mask_bias = hk_module.wrap_method("__call__", _zero_mask_bias, lambda c=cls: c)

def _install_opm_patch() -> bool:
    """Install idempotent shallow-MSA bilinear OPM directly on `OuterProductMean.__call__`."""
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import common_modules, modules
    cls = getattr(modules, "OuterProductMean", None)
    if cls is None:
        return False
    _ensure_opm_zero_mask_bias(cls)
    if getattr(cls, "_fbc_shared_opm_patched", False):
        return True
    orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)
    def _patched_opm_call(self, act, mask):
        if not _FAST_OPM_ENABLED:
            return orig_unbound(self, act, mask)
        if act.ndim != 3 or not (1 <= int(act.shape[0]) <= _FAST_OPM_MAX_NSEQ) or mask.ndim != 2 or mask.shape != act.shape[:2]:
            return orig_unbound(self, act, mask.astype(jnp.float32) if getattr(mask, "dtype", None) == jnp.bool_ else mask)
        gc, c = self.global_config, self.config
        s, n, _ = act.shape
        co, out_c = int(c.num_outer_channel), int(self.num_output_channel)
        mask_f = mask.astype(jnp.float32) if mask.dtype == jnp.bool_ else mask
        mask3 = mask_f[..., None].astype(act.dtype)
        act = common_modules.LayerNorm([-1], True, True, name="layer_norm_input")(act)
        left_act = mask3 * common_modules.Linear(co, initializer="linear", name="left_projection")(act)
        right_act = mask3 * common_modules.Linear(co, initializer="linear", name="right_projection")(act)
        init_w = hk.initializers.Constant(0.0) if gc.zero_init else hk.initializers.VarianceScaling(scale=2.0, mode="fan_in")
        output_w = hk.get_parameter("output_w", shape=(co, co, out_c), dtype=act.dtype, init=init_w)
        output_b = hk.get_parameter("output_b", shape=(out_c,), dtype=act.dtype, init=hk.initializers.Constant(0.0))
        tmp = jnp.matmul(right_act.reshape((s * n, co)), jnp.transpose(output_w, (1, 0, 2)).reshape((co, co * out_c))).reshape((s, n, co, out_c))
        out = jnp.matmul(jnp.transpose(left_act, (1, 0, 2)).reshape((n, s * co)), jnp.transpose(tmp, (0, 2, 1, 3)).reshape((s * co, n * out_c))).reshape((n, n, out_c)) + output_b
        return out / (1e-3 + jnp.einsum("abc,adc->bdc", mask_f[..., None], mask_f[..., None]))
    cls.__call__ = hk_module.wrap_method("__call__", _patched_opm_call, lambda c=cls: c)
    cls._fbc_shared_opm_patched = True
    return True

def enable_fast_opm(max_nseq: int | None = None) -> bool:
    global _FAST_OPM_ENABLED, _FAST_OPM_MAX_NSEQ
    _FAST_OPM_MAX_NSEQ = max(1, int(_parse_int_env("FREEBINDCRAFT_FAST_OPM_MAX_NSEQ", _DEFAULT_FAST_OPM_MAX_NSEQ) if max_nseq is None else max_nseq))
    _FAST_OPM_ENABLED = _install_opm_patch() or _FAST_OPM_ENABLED
    return _FAST_OPM_ENABLED

def _skip_all_submod_dropout(cfg, names, global_config, use_dropout) -> bool:
    if not is_dead_prng_skip_active():
        return False
    for name in names:
        sub_cfg = getattr(cfg, name, None)
        if sub_cfg is None or not should_skip_dropout(getattr(sub_cfg, "dropout_rate", None), global_config, use_dropout):
            return False
    return True
def _install_evoformer_iteration_patch() -> bool:
    """Patch `modules.EvoformerIteration.__call__` for static zero-mask extra-MSA skip and dead PRNG skip."""
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules, prng
    cls, opm_cls = getattr(modules, "EvoformerIteration", None), getattr(modules, "OuterProductMean", None)
    if cls is None or opm_cls is None:
        return False
    _ensure_opm_zero_mask_bias(opm_cls)
    if getattr(cls, "_fbc_extra_skip_patched", False):
        return True
    orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)
    def _patched_evoformer_iter_call(self, activations, masks, use_dropout, safe_key=None):
        c, gc = self.config, self.global_config
        running_init = hk.running_init()
        use_extra_skip = is_extra_msa_skip_active() and self.is_extra_msa and not running_init
        if use_extra_skip:
            msa_mask = masks["msa"]
            if isinstance(msa_mask, jax.core.Tracer):
                use_extra_skip = _CTX_STATIC_EMPTY_EXTRA_MSA.get()
            else:
                use_extra_skip = bool(np.all(np.asarray(msa_mask) == 0))
        if not use_extra_skip:
            if not running_init and _skip_all_submod_dropout(c, _EVO_SUBMODULE_CFG_NAMES, gc, use_dropout):
                safe_key = _NOOP_SAFE_KEY
            return orig_unbound(self, activations, masks, use_dropout, safe_key=safe_key)
        msa_act, pair_act, pair_mask = activations["msa"], activations["pair"], masks["pair"]
        dropout_wrapper_fn = functools.partial(modules.dropout_wrapper, global_config=gc, use_dropout=use_dropout)
        if _skip_all_submod_dropout(c, _EXTRA_SKIP_SUBMODULE_CFG_NAMES, gc, use_dropout):
            sub_keys = (None,) * 10
        else:
            safe_key = prng.SafeKey(hk.next_rng_key()) if safe_key is None else safe_key
            safe_key, *sub_keys = safe_key.split(10)
        outer_module = modules.OuterProductMean(config=c.outer_product_mean, global_config=gc, num_output_channel=int(pair_act.shape[-1]), name="outer_product_mean")
        opm_idx = 0 if c.outer_product_mean.first else 3
        output_b = outer_module._fbc_zero_mask_bias(msa_act.dtype)
        mask_dtype = jnp.float32 if msa_mask.dtype == jnp.bool_ else msa_mask.dtype
        upd = output_b / jnp.asarray(1e-3, dtype=jnp.result_type(output_b.dtype, mask_dtype))
        opm_rate = getattr(c.outer_product_mean, "dropout_rate", None)
        if should_skip_dropout(opm_rate, gc, use_dropout):
            pair_act = pair_act + upd
        else:
            bdim = (0 if c.outer_product_mean.orientation == "per_row" else 1) if c.outer_product_mean.shared_dropout else None
            pair_act = pair_act + modules.apply_dropout(tensor=jnp.broadcast_to(upd, pair_act.shape), safe_key=sub_keys[opm_idx], rate=jnp.where(use_dropout, opm_rate, 0), broadcast_dim=bdim)
        for (op_cls, op_cfg, op_name), pkey in zip((
            (modules.TriangleMultiplication, c.triangle_multiplication_outgoing, "triangle_multiplication_outgoing"),
            (modules.TriangleMultiplication, c.triangle_multiplication_incoming, "triangle_multiplication_incoming"),
            (modules.TriangleAttention, c.triangle_attention_starting_node, "triangle_attention_starting_node"),
            (modules.TriangleAttention, c.triangle_attention_ending_node, "triangle_attention_ending_node"),
            (modules.Transition, c.pair_transition, "pair_transition"),
        ), sub_keys[4:]):
            pair_act = dropout_wrapper_fn(op_cls(op_cfg, gc, name=op_name), pair_act, pair_mask, safe_key=pkey)
        return {"msa": msa_act, "pair": pair_act}
    cls.__call__ = hk_module.wrap_method("__call__", _patched_evoformer_iter_call, lambda c=cls: c)
    cls._fbc_extra_skip_patched = True
    return True

def enable_extra_msa_skip() -> bool:
    global _EXTRA_MSA_SKIP_ENABLED
    _EXTRA_MSA_SKIP_ENABLED = _install_evoformer_iteration_patch() or _EXTRA_MSA_SKIP_ENABLED
    return _EXTRA_MSA_SKIP_ENABLED

def enable_af2_sm_opt() -> bool:
    """Enable hoisted IPA ``attention_2d`` and gated final-iter-only sidechains."""
    global _AF2_SM_OPT_ENABLED
    from . import af2_sm_patches
    _AF2_SM_OPT_ENABLED = af2_sm_patches.install_sm_opt_patch(is_active_fn=is_af2_sm_opt_active, should_skip_dropout_fn=should_skip_dropout) or _AF2_SM_OPT_ENABLED
    return _AF2_SM_OPT_ENABLED

def _install_msacol_nseq1_patch() -> bool:
    """Install exact N_seq == 1 collapse on MSAColumnAttention and MSAColumnGlobalAttention."""
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import common_modules, modules

    col_cls = getattr(modules, "MSAColumnAttention", None)
    glob_cls = getattr(modules, "MSAColumnGlobalAttention", None)
    if col_cls is None or glob_cls is None:
        return False

    def _collapse_common(self, msa_act, msa_mask, *, is_global: bool):
        c = self.config
        assert len(msa_act.shape) == 3
        assert len(msa_mask.shape) == 2
        assert c.orientation == "per_column"
        key_dim = c.get("key_dim", int(msa_act.shape[-1]))
        value_dim = c.get("value_dim", int(msa_act.shape[-1]))
        num_head = c.num_head
        assert key_dim % num_head == 0
        assert value_dim % num_head == 0
        vd = value_dim // num_head
        n_res, c_m = int(msa_act.shape[1]), int(msa_act.shape[2])
        norm_act = common_modules.LayerNorm(axis=[-1], create_scale=True, create_offset=True, name="query_norm")(msa_act)
        x_2d = norm_act.reshape((n_res, c_m))
        init = hk.initializers.Constant(0.0) if self.global_config.zero_init else modules.glorot_uniform()
        flat_hv = num_head * vd
        with hk.experimental.name_scope("attention"):
            if is_global:
                v_weights = hk.get_parameter("value_w", shape=(c_m, vd), dtype=norm_act.dtype, init=modules.glorot_uniform())
                v = jnp.matmul(x_2d, v_weights)
                o_weights = hk.get_parameter("output_w", shape=(num_head, vd, c_m), dtype=norm_act.dtype, init=init)
                o_bias = hk.get_parameter("output_b", shape=(c_m,), dtype=norm_act.dtype, init=hk.initializers.Constant(0.0))
                if c.gating:
                    gating_weights = hk.get_parameter("gating_w", shape=(c_m, num_head, vd), dtype=norm_act.dtype, init=hk.initializers.Constant(0.0))
                    gating_bias = hk.get_parameter("gating_b", shape=(num_head, vd), dtype=norm_act.dtype, init=hk.initializers.Constant(1.0))
                    gate = jax.nn.sigmoid(jnp.matmul(x_2d, gating_weights.reshape((c_m, flat_hv))).reshape((n_res, num_head, vd)) + gating_bias)
                    weighted_avg = (v[:, None, :] * gate).reshape((n_res, flat_hv))
                    out = jnp.matmul(weighted_avg, o_weights.reshape((flat_hv, c_m))) + o_bias
                else:
                    out = jnp.einsum("qc,hco->qo", v, o_weights) + o_bias
            else:
                v_weights = hk.get_parameter("value_w", shape=(c_m, num_head, vd), dtype=norm_act.dtype, init=modules.glorot_uniform())
                v_2d_shape = (c_m, flat_hv)
                if c.gating:
                    gating_weights = hk.get_parameter("gating_w", shape=(c_m, num_head, vd), dtype=norm_act.dtype, init=hk.initializers.Constant(0.0))
                    gating_bias = hk.get_parameter("gating_b", shape=(num_head, vd), dtype=norm_act.dtype, init=hk.initializers.Constant(1.0))
                    vg_w = jnp.concatenate([v_weights.reshape(v_2d_shape), gating_weights.reshape(v_2d_shape)], axis=1)
                    v, g = jnp.split(jnp.matmul(x_2d, vg_w), 2, axis=-1)
                    weighted_avg = v * jax.nn.sigmoid(g + gating_bias.reshape((-1,)))
                else:
                    weighted_avg = jnp.matmul(x_2d, v_weights.reshape(v_2d_shape))
                o_weights = hk.get_parameter("output_w", shape=(num_head, vd, c_m), dtype=norm_act.dtype, init=init)
                o_bias = hk.get_parameter("output_b", shape=(c_m,), dtype=norm_act.dtype, init=hk.initializers.Constant(0.0))
                out = jnp.matmul(weighted_avg, o_weights.reshape((flat_hv, c_m))) + o_bias
        out_dtype = jnp.result_type(norm_act.dtype, msa_mask.dtype)
        if out.dtype != out_dtype:
            out = out.astype(out_dtype)
        return out.reshape((1, n_res, c_m))

    for cls, flag, is_global in (
        (col_cls, "_fbc_msacol_nseq1_patched", False),
        (glob_cls, "_fbc_msacol_global_nseq1_patched", True),
    ):
        if getattr(cls, flag, False):
            continue
        orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)

        def _make_call(orig_fn, glob_mode):
            def _patched_col(self, msa_act, msa_mask):
                if is_msacol_nseq1_collapse_active() and not hk.running_init() and msa_act.ndim == 3 and int(msa_act.shape[0]) == 1:
                    return _collapse_common(self, msa_act, msa_mask, is_global=glob_mode)
                return orig_fn(self, msa_act, msa_mask)
            return _patched_col

        cls.__call__ = hk_module.wrap_method("__call__", _make_call(orig_unbound, is_global), lambda c=cls: c)
        setattr(cls, flag, True)
    return True


def enable_msacol_nseq1_collapse() -> bool:
    global _MSACOL_NSEQ1_COLLAPSE_ENABLED
    _MSACOL_NSEQ1_COLLAPSE_ENABLED = _install_msacol_nseq1_patch() or _MSACOL_NSEQ1_COLLAPSE_ENABLED
    return _MSACOL_NSEQ1_COLLAPSE_ENABLED


def _should_skip_intermediate_sc(batch, config) -> bool:
    if not is_sm_final_iter_sc_active() or int(config.num_layer) < 1 or _CTX_REQUIRE_ALL_SIDECHAINS.get():
        return False
    sc_flag = batch.get("use_sidechains") if isinstance(batch, dict) else None
    if sc_flag is not None:
        if isinstance(sc_flag, jax.core.Tracer):
            return False
        try:
            if bool(np.asarray(sc_flag)):
                return False
        except Exception:
            return False
    return True


def _compute_hoisted_ipa_bias(common_modules, num_head: int, act_2d, *, is_mono: bool):
    bias = common_modules.Linear(num_head, name="attention_2d")(act_2d)
    if is_mono:
        return np.sqrt(1.0 / 3.0) * jnp.transpose(bias, [2, 0, 1])
    return bias


def _install_structure_module_patch() -> bool:
    """Patch StructureModule IPA bias hoisting and final-iter-only sidechains for monomer & multimer."""
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.common import residue_constants
    from colabdesign.af.alphafold.model import (
        all_atom_multimer,
        common_modules,
        folding,
        folding_multimer,
        geometry,
        prng,
        quat_affine,
    )

    if not getattr(folding.InvariantPointAttention, "_fbc_sm_ipa_patched", False):
        def _patched_mono_ipa(self, inputs_1d, inputs_2d, mask, affine, attention_2d_bias=None, only_attention_2d_bias=False):
            num_head = self.config.num_head
            if only_attention_2d_bias:
                return _compute_hoisted_ipa_bias(common_modules, num_head, inputs_2d, is_mono=True)
            num_residues, _ = inputs_1d.shape
            num_scalar_qk, num_point_qk = self.config.num_scalar_qk, self.config.num_point_qk
            num_scalar_v, num_point_v = self.config.num_scalar_v, self.config.num_point_v
            assert num_scalar_qk > 0 and num_point_qk > 0 and num_point_v > 0
            q_scalar = jnp.reshape(common_modules.Linear(num_head * num_scalar_qk, name="q_scalar")(inputs_1d), [num_residues, num_head, num_scalar_qk])
            kv_scalar = jnp.reshape(common_modules.Linear(num_head * (num_scalar_v + num_scalar_qk), name="kv_scalar")(inputs_1d), [num_residues, num_head, num_scalar_v + num_scalar_qk])
            k_scalar, v_scalar = jnp.split(kv_scalar, [num_scalar_qk], axis=-1)
            q_point_local = jnp.split(common_modules.Linear(num_head * 3 * num_point_qk, name="q_point_local")(inputs_1d), 3, axis=-1)
            q_point = [jnp.reshape(x, [num_residues, num_head, num_point_qk]) for x in affine.apply_to_point(q_point_local, extra_dims=1)]
            kv_point_local = jnp.split(common_modules.Linear(num_head * 3 * (num_point_qk + num_point_v), name="kv_point_local")(inputs_1d), 3, axis=-1)
            kv_point_global = [jnp.reshape(x, [num_residues, num_head, num_point_qk + num_point_v]) for x in affine.apply_to_point(kv_point_local, extra_dims=1)]
            k_point, v_point = list(zip(*[jnp.split(x, [num_point_qk], axis=-1) for x in kv_point_global]))
            scalar_weights = np.sqrt(1.0 / (3.0 * max(num_scalar_qk, 1)))
            point_weights = np.sqrt(1.0 / (3.0 * max(num_point_qk, 1) * 9.0 / 2.0))
            trainable_point_weights = jax.nn.softplus(hk.get_parameter("trainable_point_weights", shape=[num_head], init=hk.initializers.Constant(np.log(np.exp(1.0) - 1.0))))
            point_weights = point_weights * jnp.expand_dims(trainable_point_weights, axis=1)
            v_point = [jnp.swapaxes(x, -2, -3) for x in v_point]
            q_point = [jnp.swapaxes(x, -2, -3) for x in q_point]
            k_point = [jnp.swapaxes(x, -2, -3) for x in k_point]
            dist2 = sum(jnp.square(qx[:, :, None, :] - kx[:, None, :, :]) for qx, kx in zip(q_point, k_point))
            attn_qk_point = -0.5 * jnp.sum(point_weights[:, None, None, :] * dist2, axis=-1)
            attn_qk_scalar = jnp.matmul(jnp.swapaxes(scalar_weights * q_scalar, -2, -3), jnp.swapaxes(jnp.swapaxes(k_scalar, -2, -3), -2, -1))
            attn_logits = attn_qk_scalar + attn_qk_point
            if attention_2d_bias is None:
                attention_2d_bias = _CTX_IPA_2D_BIAS.get()
            if attention_2d_bias is None:
                attention_2d_bias = _compute_hoisted_ipa_bias(common_modules, num_head, inputs_2d, is_mono=True)
            attn_logits = attn_logits + attention_2d_bias
            attn_logits -= 1e5 * (1.0 - mask * jnp.swapaxes(mask, -1, -2))
            attn = jax.nn.softmax(attn_logits)
            result_scalar = jnp.reshape(jnp.swapaxes(jnp.matmul(attn, jnp.swapaxes(v_scalar, -2, -3)), -2, -3), [num_residues, num_head * num_scalar_v])
            result_point_global = [jnp.reshape(jnp.swapaxes(jnp.sum(attn[:, :, :, None] * vx[:, None, :, :], axis=-2), -2, -3), [num_residues, num_head * num_point_v]) for vx in v_point]
            result_point_local = affine.invert_point(result_point_global, extra_dims=1)
            point_norm = jnp.sqrt(self._dist_epsilon + jnp.square(result_point_local[0]) + jnp.square(result_point_local[1]) + jnp.square(result_point_local[2]))
            result_2d = jnp.reshape(jnp.einsum("hij,ijc->ihc", attn, inputs_2d), [num_residues, num_head * inputs_2d.shape[-1]])
            final_act = jnp.concatenate([result_scalar, *result_point_local, point_norm, result_2d], axis=-1)
            return common_modules.Linear(self.config.num_channel, initializer=("zeros" if self._zero_initialize_last else "linear"), name="output_projection")(final_act)

        folding.InvariantPointAttention.__call__ = hk_module.wrap_method("__call__", _patched_mono_ipa, lambda c=folding.InvariantPointAttention: c)
        folding.InvariantPointAttention._fbc_sm_ipa_patched = True

    if not getattr(folding_multimer.InvariantPointAttention, "_fbc_sm_ipa_patched", False):
        def _patched_multi_ipa(self, inputs_1d, inputs_2d, mask, rigid, attention_2d_bias=None, only_attention_2d_bias=False):
            num_head = self.config.num_head
            if only_attention_2d_bias:
                return _compute_hoisted_ipa_bias(common_modules, num_head, inputs_2d, is_mono=False)
            num_point_qk = self.config.num_point_qk
            point_weights = np.sqrt(1.0 / (max(num_point_qk, 1) * 9.0 / 2.0))
            raw_point_weights = hk.get_parameter("trainable_point_weights", shape=[num_head], init=hk.initializers.Constant(np.log(np.exp(1.0) - 1.0)))
            point_weights = point_weights * jnp.logaddexp(raw_point_weights, jnp.zeros_like(raw_point_weights))
            q_point = folding_multimer.PointProjection([num_head, num_point_qk], self.global_config, name="q_point_projection")(inputs_1d, rigid)
            k_point = folding_multimer.PointProjection([num_head, num_point_qk], self.global_config, name="k_point_projection")(inputs_1d, rigid)
            dist2 = geometry.square_euclidean_distance(q_point[:, None, :, :], k_point[None, :, :, :], epsilon=0.0)
            attn_logits = -0.5 * jnp.sum(point_weights[:, None] * dist2, axis=-1)
            num_scalar_qk = self.config.num_scalar_qk
            scalar_weights = np.sqrt(1.0 / max(num_scalar_qk, 1))
            q_scalar = common_modules.Linear([num_head, num_scalar_qk], use_bias=False, name="q_scalar_projection")(inputs_1d) * scalar_weights
            k_scalar = common_modules.Linear([num_head, num_scalar_qk], use_bias=False, name="k_scalar_projection")(inputs_1d)
            attn_logits = attn_logits + jnp.einsum("qhc,khc->qkh", q_scalar, k_scalar)
            if attention_2d_bias is None:
                attention_2d_bias = _CTX_IPA_2D_BIAS.get()
            if attention_2d_bias is None:
                attention_2d_bias = _compute_hoisted_ipa_bias(common_modules, num_head, inputs_2d, is_mono=False)
            attn_logits = attn_logits + attention_2d_bias
            attn_logits -= 1e5 * (1.0 - (mask * jnp.swapaxes(mask, -1, -2))[..., None])
            attn = jax.nn.softmax(attn_logits * np.sqrt(1.0 / 3.0), axis=-2)
            num_scalar_v, num_point_v = self.config.num_scalar_v, self.config.num_point_v
            v_scalar = common_modules.Linear([num_head, num_scalar_v], use_bias=False, name="v_scalar_projection")(inputs_1d)
            result_scalar = jnp.einsum("qkh,khc->qhc", attn, v_scalar)
            v_point = folding_multimer.PointProjection([num_head, num_point_v], self.global_config, name="v_point_projection")(inputs_1d, rigid)
            result_point_global = jax.tree_util.tree_map(lambda x: jnp.sum(attn[..., None] * x, axis=-3), v_point[None])
            flat_shape = [inputs_1d.shape[0], -1]
            result_point_global = jax.tree_util.tree_map(lambda r: jnp.reshape(r, flat_shape), result_point_global)
            result_point_local = rigid[..., None].apply_inverse_to_point(result_point_global)
            result_2d = jnp.reshape(jnp.einsum("ijh,ijc->ihc", attn, inputs_2d), flat_shape)
            final_act = jnp.concatenate([
                jnp.reshape(result_scalar, flat_shape),
                result_point_local.x,
                result_point_local.y,
                result_point_local.z,
                result_point_local.norm(self._dist_epsilon),
                result_2d,
            ], axis=-1)
            return common_modules.Linear(self.config.num_channel, initializer=("zeros" if self._zero_initialize_last else "linear"), name="output_projection")(final_act)

        folding_multimer.InvariantPointAttention.__call__ = hk_module.wrap_method("__call__", _patched_multi_ipa, lambda c=folding_multimer.InvariantPointAttention: c)
        folding_multimer.InvariantPointAttention._fbc_sm_ipa_patched = True

    for mod in (folding, folding_multimer):
        sc_cls = mod.MultiRigidSidechain
        if not getattr(sc_cls, "_fbc_sm_sc_patched", False):
            orig_sc = getattr(sc_cls.__call__, "__wrapped__", sc_cls.__call__)
            def _make_sc_wrap(fn):
                def _patched_sc(self, *args, **kwargs):
                    if _CTX_SKIP_SIDECHAIN.get() and not hk.running_init():
                        return {}
                    return fn(self, *args, **kwargs)
                return _patched_sc
            sc_cls.__call__ = hk_module.wrap_method("__call__", _make_sc_wrap(orig_sc), lambda c=sc_cls: c)
            sc_cls._fbc_sm_sc_patched = True

    if not getattr(folding.FoldIteration, "_fbc_sm_patched", False):
        def _patched_fold_mono(
            self,
            activations=None,
            sequence_mask=None,
            update_affine=False,
            initial_act=None,
            use_dropout=False,
            safe_key=None,
            static_feat_2d=None,
            aatype=None,
            *,
            attention_2d_bias=None,
            only_attention_2d_bias: bool = False,
            compute_sidechain: bool = True,
        ):
            c = self.config
            ipa = getattr(self, "_fbc_ipa_module", None)
            if ipa is None:
                ipa = folding.InvariantPointAttention(self.config, self.global_config)
                self._fbc_ipa_module = ipa
            if only_attention_2d_bias:
                return ipa(None, static_feat_2d, None, None, only_attention_2d_bias=True)
            skip_do = should_skip_dropout(getattr(c, "dropout", None), self.global_config, use_dropout) and not hk.running_init()
            if safe_key is None:
                safe_key = _NOOP_SAFE_KEY if (skip_do and is_dead_prng_skip_active()) else prng.SafeKey(hk.next_rng_key())

            def safe_dropout_fn(tensor, sk):
                if skip_do:
                    return tensor
                return prng.safe_dropout(tensor=tensor, safe_key=sk, rate=jnp.where(use_dropout, c.dropout, 0))

            affine = quat_affine.QuatAffine.from_tensor(activations["affine"])
            act = activations["act"] + ipa(inputs_1d=activations["act"], inputs_2d=static_feat_2d, mask=sequence_mask, affine=affine, attention_2d_bias=attention_2d_bias)
            safe_key, *sub_keys = safe_key.split(3)
            sub_keys = iter(sub_keys)
            act = common_modules.LayerNorm(axis=[-1], create_scale=True, create_offset=True, name="attention_layer_norm")(safe_dropout_fn(act, next(sub_keys)))
            final_init = "zeros" if self.global_config.zero_init else "linear"
            input_act = act
            for i in range(c.num_layer_in_transition):
                act = common_modules.Linear(c.num_channel, initializer=("relu" if i < c.num_layer_in_transition - 1 else final_init), name="transition")(act)
                if i < c.num_layer_in_transition - 1:
                    act = jax.nn.relu(act)
            act = common_modules.LayerNorm(axis=[-1], create_scale=True, create_offset=True, name="transition_layer_norm")(safe_dropout_fn(act + input_act, next(sub_keys)))
            if update_affine:
                affine = affine.pre_compose(common_modules.Linear(6, initializer=final_init, name="affine_update")(act))
            affine_t = affine.to_tensor()
            outputs = {"affine": affine_t}
            if compute_sidechain:
                outputs["sc"] = folding.MultiRigidSidechain(c.sidechain, self.global_config)(affine.scale_translation(c.position_scale), [act, initial_act], aatype)
            else:
                outputs["sc"] = {}
            return {"act": act, "affine": affine_t}, outputs

        folding.FoldIteration.__call__ = hk_module.wrap_method("__call__", _patched_fold_mono, lambda c=folding.FoldIteration: c)
        folding.FoldIteration._fbc_sm_patched = True

    if not getattr(folding_multimer.FoldIteration, "_fbc_sm_patched", False):
        def _patched_fold_multi(
            self,
            activations=None,
            aatype=None,
            sequence_mask=None,
            update_rigid=False,
            initial_act=None,
            use_dropout=False,
            safe_key=None,
            static_feat_2d=None,
            *,
            attention_2d_bias=None,
            only_attention_2d_bias: bool = False,
            compute_sidechain: bool = True,
        ):
            c = self.config
            ipa = getattr(self, "_fbc_ipa_module", None)
            if ipa is None:
                ipa = folding_multimer.InvariantPointAttention(self.config, self.global_config)
                self._fbc_ipa_module = ipa
            if only_attention_2d_bias:
                return ipa(None, static_feat_2d, None, None, only_attention_2d_bias=True)
            skip_do = should_skip_dropout(getattr(c, "dropout", None), self.global_config, use_dropout) and not hk.running_init()
            if safe_key is None:
                safe_key = _NOOP_SAFE_KEY if (skip_do and is_dead_prng_skip_active()) else prng.SafeKey(hk.next_rng_key())

            def safe_dropout_fn(tensor, sk):
                if skip_do:
                    return tensor
                return folding_multimer.modules.apply_dropout(tensor=tensor, safe_key=sk, rate=jnp.where(use_dropout, c.dropout, 0))

            rigid = activations["rigid"]
            act = activations["act"] + ipa(inputs_1d=activations["act"], inputs_2d=static_feat_2d, mask=sequence_mask, rigid=rigid, attention_2d_bias=attention_2d_bias)
            safe_key, *sub_keys = safe_key.split(3)
            sub_keys = iter(sub_keys)
            act = common_modules.LayerNorm(axis=[-1], create_scale=True, create_offset=True, name="attention_layer_norm")(safe_dropout_fn(act, next(sub_keys)))
            final_init = "zeros" if self.global_config.zero_init else "linear"
            input_act = act
            for i in range(c.num_layer_in_transition):
                act = common_modules.Linear(c.num_channel, initializer=("relu" if i < c.num_layer_in_transition - 1 else final_init), name="transition")(act)
                if i < c.num_layer_in_transition - 1:
                    act = jax.nn.relu(act)
            act = common_modules.LayerNorm(axis=[-1], create_scale=True, create_offset=True, name="transition_layer_norm")(safe_dropout_fn(act + input_act, next(sub_keys)))
            if update_rigid:
                rigid = rigid @ folding_multimer.QuatRigid(self.global_config, init=final_init)(act)
            outputs = {"rigid": rigid}
            if compute_sidechain:
                outputs["sc"] = folding_multimer.MultiRigidSidechain(c.sidechain, self.global_config)(rigid.scale_translation(c.position_scale), [act, initial_act], aatype)
            else:
                outputs["sc"] = {}
            return {"act": act, "rigid": geometry.Rigid3Array(rigid.rotation, rigid.translation)}, outputs

        folding_multimer.FoldIteration.__call__ = hk_module.wrap_method("__call__", _patched_fold_multi, lambda c=folding_multimer.FoldIteration: c)
        folding_multimer.FoldIteration._fbc_sm_patched = True

    def _make_gen_fn(mod, orig_gen, *, is_mono: bool):
        pose_key = "affine" if is_mono else "rigid"

        def _patched_gen(representations, batch, config, global_config, safe_key=None):
            running_init = hk.running_init()
            hoist = is_sm_hoist_ipa_bias_active() and not running_init
            final_sc = _should_skip_intermediate_sc(batch, config) and not running_init
            use_dropout = batch.get("use_dropout", False)
            skip_rng = is_dead_prng_skip_active() and not running_init and should_skip_dropout(getattr(config, "dropout", None), global_config, use_dropout)
            if not (hoist or final_sc or skip_rng):
                if safe_key is None:
                    safe_key = prng.SafeKey(hk.next_rng_key())
                return orig_gen(representations, batch, config, global_config, safe_key)
            c = config
            sequence_mask = batch["seq_mask"][:, None]
            act = common_modules.LayerNorm(axis=[-1], create_scale=True, create_offset=True, name="single_layer_norm")(representations["single"])
            initial_act = act
            act = common_modules.Linear(c.num_channel, name="initial_projection")(act)
            if "initial_atom_pos" in batch:
                atom = residue_constants.atom_order
                atom_pos = batch["initial_atom_pos"].astype(jnp.float32) if global_config.bfloat16 else batch["initial_atom_pos"]
                if is_mono:
                    rot, trans = quat_affine.make_transform_from_reference(n_xyz=atom_pos[:, atom["N"]], ca_xyz=atom_pos[:, atom["CA"]], c_xyz=atom_pos[:, atom["C"]])
                    pose = quat_affine.QuatAffine(quaternion=quat_affine.rot_to_quat(rot, unstack_inputs=True), translation=trans, rotation=rot, unstack_inputs=True).scale_translation(1 / c.position_scale)
                else:
                    vec = geometry.Vec3Array.from_array(atom_pos)
                    pose = all_atom_multimer.make_transform_from_reference(a_xyz=vec[:, atom["N"]], b_xyz=vec[:, atom["CA"]], c_xyz=vec[:, atom["C"]]).scale_translation(1 / c.position_scale)
            else:
                pose = mod.generate_new_affine(sequence_mask) if is_mono else geometry.Rigid3Array.identity(sequence_mask.shape[:-1])
            fold_iteration = mod.FoldIteration(c, global_config, name="fold_iteration")
            assert len(batch["seq_mask"].shape) == 1
            activations = {"act": act, pose_key: pose.to_tensor() if is_mono else pose}
            act_2d = common_modules.LayerNorm(axis=[-1], create_scale=True, create_offset=True, name="pair_layer_norm")(representations["pair"])
            bias = fold_iteration(only_attention_2d_bias=True, static_feat_2d=act_2d) if hoist else None

            def _run_iter(act_in, key, *, compute_sidechain: bool):
                sk = _NOOP_SAFE_KEY if key is None else prng.SafeKey(key)
                kw = {"initial_act": initial_act, "static_feat_2d": act_2d, "safe_key": sk, "sequence_mask": sequence_mask, "aatype": batch["aatype"], "use_dropout": use_dropout, "attention_2d_bias": bias, "compute_sidechain": compute_sidechain}
                kw["update_affine" if is_mono else "update_rigid"] = True
                return fold_iteration(act_in, **kw)

            if skip_rng:
                keys = None
            else:
                if safe_key is None:
                    safe_key = prng.SafeKey(hk.next_rng_key())
                keys = jax.random.split(safe_key.get(), c.num_layer)

            if final_sc:
                num_head_layers = int(c.num_layer) - 1
                head_keys = None if keys is None else keys[:-1]
                final_key = None if keys is None else keys[-1]
                if num_head_layers > 0:
                    activations, head_outputs = hk.scan(lambda a, k: _run_iter(a, k, compute_sidechain=False), activations, head_keys, length=num_head_layers)
                else:
                    head_outputs = None
                activations, final_output = _run_iter(activations, final_key, compute_sidechain=True)
                if head_outputs is not None:
                    all_pose = jax.tree_util.tree_map(lambda h, l: jnp.concatenate([h, l[None]], axis=0), head_outputs[pose_key], final_output[pose_key])
                else:
                    all_pose = jax.tree_util.tree_map(lambda l: l[None], final_output[pose_key])
                output = {pose_key: all_pose, "sc": jax.tree_util.tree_map(lambda x: x[None], final_output["sc"])}
            else:
                activations, output = hk.scan(lambda a, k: _run_iter(a, k, compute_sidechain=True), activations, keys, length=int(c.num_layer))
            output["act"] = activations["act"]
            return output

        _patched_gen._fbc_sm_patched = True
        return _patched_gen

    if not getattr(folding.generate_affines, "_fbc_sm_patched", False):
        folding.generate_affines = _make_gen_fn(folding, folding.generate_affines, is_mono=True)
    if not getattr(folding_multimer.generate_monomer_rigids, "_fbc_sm_patched", False):
        folding_multimer.generate_monomer_rigids = _make_gen_fn(folding_multimer, folding_multimer.generate_monomer_rigids, is_mono=False)
    return True


def enable_structure_module_pruning(*, hoist_ipa_bias: bool | None = None, final_iter_sc: bool | None = None) -> bool:
    global _SM_HOIST_IPA_BIAS_ENABLED, _SM_FINAL_ITER_SC_ENABLED
    installed = _install_structure_module_patch()
    if installed:
        _SM_HOIST_IPA_BIAS_ENABLED = True if hoist_ipa_bias is None else bool(hoist_ipa_bias)
        _SM_FINAL_ITER_SC_ENABLED = True if final_iter_sc is None else bool(final_iter_sc)
    return installed


def _install_dead_prng_patch() -> bool:
    """Prune dead PRNG splits inside layer_stack._LayerStack (keeping hk.scan!) and EvoformerIteration."""
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import layer_stack

    _install_evoformer_iteration_patch()
    ls_cls = getattr(layer_stack, "_LayerStack", None)
    if ls_cls is None:
        return False
    if not getattr(ls_cls, "_fbc_dead_prng_patched", False):
        orig_ls_call = getattr(ls_cls.__call__, "__wrapped__", ls_cls.__call__)
        orig_ls_init = ls_cls.__init__
        orig_ns_init = layer_stack._LayerStackNoState.__init__
        orig_ws_init = layer_stack._LayerStackWithState.__init__
        orig_ls_fn = layer_stack.layer_stack

        def _wrap_init(orig_fn):
            def _wrapped(self, *args, use_rng: bool = True, **kwargs):
                orig_fn(self, *args, **kwargs)
                self._use_rng = bool(use_rng)
            return _wrapped

        def _patched_ls_call(self, x, *args_ys):
            if hk.running_init():
                return orig_ls_call(self, x, *args_ys)
            use_rng = getattr(self, "_use_rng", True)
            skip_rng = (not use_rng) or (is_dead_prng_skip_active() and _CTX_STATIC_DROPOUT_OFF.get())
            if not skip_rng:
                return orig_ls_call(self, x, *args_ys)
            count = self._count

            def layer(carry, scanned):
                def getter(next_getter, value, context):
                    trailing_dims = len(context.original_shape) + 1
                    assert value.shape[value.ndim - trailing_dims] == count, (
                        f"Attempting to use a parameter stack of size "
                        f"{value.shape[value.ndim - trailing_dims]} for a LayerStack of size {count}."
                    )
                    sliced_value = jax.lax.dynamic_index_in_dim(value, scanned.i, axis=value.ndim - trailing_dims, keepdims=False)
                    return next_getter(sliced_value)

                with hk.experimental.custom_getter(getter):
                    out_x, z = self._call_wrapped(carry.x, *scanned.args_ys)
                return layer_stack.LayerStackCarry(x=out_x, rng=None), z

            carry = layer_stack.LayerStackCarry(x=x, rng=None)
            scanned = layer_stack.LayerStackScanned(i=jnp.arange(count, dtype=jnp.int32), args_ys=args_ys)
            # Always keep hk.scan (never raw jax.lax.scan) so hk.remat never breaks or leaks RNG tracers.
            carry, zs = hk.scan(layer, carry, scanned, length=count, unroll=self._unroll)
            return carry.x, zs

        def _patched_layer_stack(num_layers: int, with_state: bool = False, unroll: int = 1, name=None, use_rng: bool = True):
            if use_rng:
                return orig_ls_fn(num_layers, with_state=with_state, unroll=unroll, name=name)

            def _iterate(f):
                if with_state:
                    @functools.wraps(f)
                    def _wrapped(x, *args):
                        for ys in args:
                            assert ys.shape[0] == num_layers
                        return layer_stack._LayerStackWithState(f, num_layers, unroll=unroll, name=name, use_rng=False)(x, *args)
                else:
                    layer_stack._check_no_varargs(f)
                    @functools.wraps(f)
                    def _wrapped(*args):
                        ret = layer_stack._LayerStackNoState(f, num_layers, unroll=unroll, name=name, use_rng=False)(args, None)[0]
                        return ret[0] if len(args) == 1 else ret
                return _wrapped

            return _iterate

        ls_cls.__init__ = _wrap_init(orig_ls_init)
        layer_stack._LayerStackNoState.__init__ = _wrap_init(orig_ns_init)
        layer_stack._LayerStackWithState.__init__ = _wrap_init(orig_ws_init)
        ls_cls.__call__ = hk_module.wrap_method("__call__", _patched_ls_call, lambda c=ls_cls: c)
        layer_stack.layer_stack = _patched_layer_stack
        ls_cls._fbc_dead_prng_patched = True
    return True


def enable_dead_prng_skip() -> bool:
    global _SKIP_DEAD_PRNG_ENABLED
    _SKIP_DEAD_PRNG_ENABLED = _install_dead_prng_patch() or _SKIP_DEAD_PRNG_ENABLED
    return _SKIP_DEAD_PRNG_ENABLED


def _install_template_zero_patch() -> bool:
    """Short-circuit `modules.TemplateEmbedding` when `num_templates == 0` outside init."""
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules

    cls = getattr(modules, "TemplateEmbedding", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_template_zero_patched", False):
        return True
    orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)

    def _patched_template_embedding(self, query_embedding, template_batch, mask_2d, multichain_mask_2d, use_dropout):
        if (
            is_template_zero_skip_active()
            and not hk.running_init()
            and int(template_batch["template_mask"].shape[0]) == 0
        ):
            return jnp.zeros_like(query_embedding)
        return orig_unbound(self, query_embedding, template_batch, mask_2d, multichain_mask_2d, use_dropout)

    cls.__call__ = hk_module.wrap_method("__call__", _patched_template_embedding, lambda c=cls: c)
    cls._fbc_template_zero_patched = True
    return True


def enable_template_zero_skip() -> bool:
    global _TEMPLATE_ZERO_SKIP_ENABLED
    _TEMPLATE_ZERO_SKIP_ENABLED = _install_template_zero_patch() or _TEMPLATE_ZERO_SKIP_ENABLED
    return _TEMPLATE_ZERO_SKIP_ENABLED


def enable_af2_graph_patches(
    *,
    include_fast_opm: bool = True,
    opm_max_nseq: int | None = None,
    skip_sm_opt: bool = False,
) -> dict:
    """Enable shared pure-JAX AF2 graph patches according to environment switches."""
    enabled: dict = {}
    if _master_disabled():
        return enabled
    if skip_dead_dropout_enabled() and enable_dead_dropout_skip():
        enabled["skip_dead_dropout"] = True
    if _extra_msa_skip_env_enabled() and enable_extra_msa_skip():
        enabled["extra_msa_skip"] = True
    # Single StructureModule patch owner per backend (never double-patch FoldIteration/IPA):
    # Metal uses final-iter-only sidechains in design+val (measured 1.055x on M5 Max);
    # CUDA/TPU/CPU use `af2_sm_patches` (`sm_opt`: single 8-iter scan in design, 7+1 in val).
    # When ariax-formers owns CUDA StructureModule natively, callers pass skip_sm_opt=True.
    if not skip_sm_opt:
        if _is_metal_backend():
            want_hoist = not _env_disabled("FREEBINDCRAFT_SM_HOIST_IPA_BIAS")
            want_sc = not _env_disabled("FREEBINDCRAFT_SM_FINAL_ITER_SC")
            if (want_hoist or want_sc) and enable_structure_module_pruning(hoist_ipa_bias=want_hoist, final_iter_sc=want_sc):
                if want_hoist:
                    enabled["sm_hoist_ipa_bias"] = True
                if want_sc:
                    enabled["sm_final_iter_sc"] = True
        elif af2_sm_opt_enabled() and enable_af2_sm_opt():
            enabled["sm_opt"] = True
    if include_fast_opm and not _env_disabled("FREEBINDCRAFT_FAST_OPM") and enable_fast_opm(max_nseq=opm_max_nseq):
        enabled["fast_opm"] = True
    if not _env_disabled("FREEBINDCRAFT_MSACOL_NSEQ1_COLLAPSE") and enable_msacol_nseq1_collapse():
        enabled["msacol_nseq1_collapse"] = True
    if not _env_disabled("FREEBINDCRAFT_SKIP_DEAD_PRNG") and enable_dead_prng_skip():
        enabled["skip_dead_prng"] = True
    if not _env_disabled("FREEBINDCRAFT_TEMPLATE_ZERO_SKIP") and enable_template_zero_skip():
        enabled["template_zero_skip"] = True
    return enabled

def snapshot_af2_graph_patch_state() -> dict:
    """Capture all mutable global/ColabDesign state touched by `af2_graph_patches`."""
    from colabdesign.af.alphafold.model import folding, folding_multimer, layer_stack, modules, prng
    from . import af2_sm_patches
    snap = {
        "flags": (
            _EXTRA_MSA_SKIP_ENABLED,
            _FAST_OPM_ENABLED,
            _FAST_OPM_MAX_NSEQ,
            _SKIP_DEAD_DROPOUT_ENABLED,
            _AF2_SM_OPT_ENABLED,
            _MSACOL_NSEQ1_COLLAPSE_ENABLED,
            _SM_HOIST_IPA_BIAS_ENABLED,
            _SM_FINAL_ITER_SC_ENABLED,
            _SKIP_DEAD_PRNG_ENABLED,
            _TEMPLATE_ZERO_SKIP_ENABLED,
        ),
        "opm_call": modules.OuterProductMean.__call__, "opm_flag": getattr(modules.OuterProductMean, "_fbc_shared_opm_patched", None),
        "opm_zero_bias": getattr(modules.OuterProductMean, "_fbc_zero_mask_bias", None),
        "evo_iter_call": modules.EvoformerIteration.__call__, "evo_iter_flag": getattr(modules.EvoformerIteration, "_fbc_extra_skip_patched", None),
        "msacol_call": modules.MSAColumnAttention.__call__, "msacol_flag": getattr(modules.MSAColumnAttention, "_fbc_msacol_nseq1_patched", None),
        "msacol_g_call": modules.MSAColumnGlobalAttention.__call__, "msacol_g_flag": getattr(modules.MSAColumnGlobalAttention, "_fbc_msacol_global_nseq1_patched", None),
        "tmpl_call": modules.TemplateEmbedding.__call__, "tmpl_flag": getattr(modules.TemplateEmbedding, "_fbc_template_zero_patched", None),
        "dropout_wrapper": modules.dropout_wrapper, "apply_dropout": modules.apply_dropout, "safe_dropout": prng.safe_dropout,
        "fold_mono_call": folding.FoldIteration.__call__, "fold_mono_flag": getattr(folding.FoldIteration, "_fbc_dead_dropout_patched", None),
        "fold_mono_sm_prune_flag": getattr(folding.FoldIteration, "_fbc_sm_patched", None),
        "ipa_mono_call": folding.InvariantPointAttention.__call__, "ipa_mono_prune_flag": getattr(folding.InvariantPointAttention, "_fbc_sm_ipa_patched", None),
        "sc_mono_call": folding.MultiRigidSidechain.__call__, "sc_mono_flag": getattr(folding.MultiRigidSidechain, "_fbc_sm_sc_patched", None),
        "gen_mono": folding.generate_affines,
        "fold_multi_call": folding_multimer.FoldIteration.__call__, "fold_multi_flag": getattr(folding_multimer.FoldIteration, "_fbc_dead_dropout_patched", None),
        "fold_multi_sm_prune_flag": getattr(folding_multimer.FoldIteration, "_fbc_sm_patched", None),
        "ipa_multi_call": folding_multimer.InvariantPointAttention.__call__, "ipa_multi_prune_flag": getattr(folding_multimer.InvariantPointAttention, "_fbc_sm_ipa_patched", None),
        "sc_multi_call": folding_multimer.MultiRigidSidechain.__call__, "sc_multi_flag": getattr(folding_multimer.MultiRigidSidechain, "_fbc_sm_sc_patched", None),
        "gen_multi": folding_multimer.generate_monomer_rigids,
        "ls_init": layer_stack._LayerStack.__init__, "ls_call": layer_stack._LayerStack.__call__,
        "ls_ns_init": layer_stack._LayerStackNoState.__init__, "ls_ws_init": layer_stack._LayerStackWithState.__init__,
        "ls_fn": layer_stack.layer_stack, "ls_flag": getattr(layer_stack._LayerStack, "_fbc_dead_prng_patched", None),
    }
    snap.update(af2_sm_patches.snapshot_sm_opt_state())
    return snap

def restore_af2_graph_patch_state(snap: dict) -> None:
    """Restore all mutable global/ColabDesign state captured by `snapshot_af2_graph_patch_state`."""
    global _EXTRA_MSA_SKIP_ENABLED, _FAST_OPM_ENABLED, _FAST_OPM_MAX_NSEQ, _SKIP_DEAD_DROPOUT_ENABLED, _AF2_SM_OPT_ENABLED
    global _MSACOL_NSEQ1_COLLAPSE_ENABLED, _SM_HOIST_IPA_BIAS_ENABLED, _SM_FINAL_ITER_SC_ENABLED
    global _SKIP_DEAD_PRNG_ENABLED, _TEMPLATE_ZERO_SKIP_ENABLED
    from colabdesign.af.alphafold.model import folding, folding_multimer, layer_stack, modules, prng
    from . import af2_sm_patches
    (
        _EXTRA_MSA_SKIP_ENABLED,
        _FAST_OPM_ENABLED,
        _FAST_OPM_MAX_NSEQ,
        _SKIP_DEAD_DROPOUT_ENABLED,
        _AF2_SM_OPT_ENABLED,
        _MSACOL_NSEQ1_COLLAPSE_ENABLED,
        _SM_HOIST_IPA_BIAS_ENABLED,
        _SM_FINAL_ITER_SC_ENABLED,
        _SKIP_DEAD_PRNG_ENABLED,
        _TEMPLATE_ZERO_SKIP_ENABLED,
    ) = snap["flags"]
    for obj, attr, val in (
        (modules.OuterProductMean, "_fbc_shared_opm_patched", snap["opm_flag"]),
        (modules.OuterProductMean, "_fbc_zero_mask_bias", snap["opm_zero_bias"]),
        (modules.EvoformerIteration, "_fbc_extra_skip_patched", snap["evo_iter_flag"]),
        (modules.MSAColumnAttention, "_fbc_msacol_nseq1_patched", snap["msacol_flag"]),
        (modules.MSAColumnGlobalAttention, "_fbc_msacol_global_nseq1_patched", snap["msacol_g_flag"]),
        (modules.TemplateEmbedding, "_fbc_template_zero_patched", snap["tmpl_flag"]),
        (folding.FoldIteration, "_fbc_dead_dropout_patched", snap["fold_mono_flag"]),
        (folding.FoldIteration, "_fbc_sm_patched", snap["fold_mono_sm_prune_flag"]),
        (folding.InvariantPointAttention, "_fbc_sm_ipa_patched", snap["ipa_mono_prune_flag"]),
        (folding.MultiRigidSidechain, "_fbc_sm_sc_patched", snap["sc_mono_flag"]),
        (folding_multimer.FoldIteration, "_fbc_dead_dropout_patched", snap["fold_multi_flag"]),
        (folding_multimer.FoldIteration, "_fbc_sm_patched", snap["fold_multi_sm_prune_flag"]),
        (folding_multimer.InvariantPointAttention, "_fbc_sm_ipa_patched", snap["ipa_multi_prune_flag"]),
        (folding_multimer.MultiRigidSidechain, "_fbc_sm_sc_patched", snap["sc_multi_flag"]),
        (layer_stack._LayerStack, "_fbc_dead_prng_patched", snap["ls_flag"]),
    ):
        delattr(obj, attr) if val is None and hasattr(obj, attr) else (setattr(obj, attr, val) if val is not None else None)
    modules.OuterProductMean.__call__, modules.EvoformerIteration.__call__ = snap["opm_call"], snap["evo_iter_call"]
    modules.MSAColumnAttention.__call__, modules.MSAColumnGlobalAttention.__call__ = snap["msacol_call"], snap["msacol_g_call"]
    modules.TemplateEmbedding.__call__ = snap["tmpl_call"]
    modules.dropout_wrapper, modules.apply_dropout, prng.safe_dropout = snap["dropout_wrapper"], snap["apply_dropout"], snap["safe_dropout"]
    folding.FoldIteration.__call__, folding.InvariantPointAttention.__call__, folding.MultiRigidSidechain.__call__ = snap["fold_mono_call"], snap["ipa_mono_call"], snap["sc_mono_call"]
    folding.generate_affines = snap["gen_mono"]
    folding_multimer.FoldIteration.__call__, folding_multimer.InvariantPointAttention.__call__, folding_multimer.MultiRigidSidechain.__call__ = snap["fold_multi_call"], snap["ipa_multi_call"], snap["sc_multi_call"]
    folding_multimer.generate_monomer_rigids = snap["gen_multi"]
    layer_stack._LayerStack.__init__, layer_stack._LayerStack.__call__ = snap["ls_init"], snap["ls_call"]
    layer_stack._LayerStackNoState.__init__, layer_stack._LayerStackWithState.__init__ = snap["ls_ns_init"], snap["ls_ws_init"]
    layer_stack.layer_stack = snap["ls_fn"]
    af2_sm_patches.restore_sm_opt_state(snap)
