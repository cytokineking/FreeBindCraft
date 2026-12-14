# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Shared pure-JAX AF2 graph patches (CUDA & Metal): shallow-MSA bilinear OPM,
static zero-mask `extra_msa_stack` skip, and static dead-dropout bypass.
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
_CTX_STATIC_EMPTY_EXTRA_MSA: contextvars.ContextVar[bool] = contextvars.ContextVar("_fbc_static_empty_extra_msa", default=False)
_CTX_STATIC_DROPOUT_OFF: contextvars.ContextVar[bool] = contextvars.ContextVar("_fbc_static_dropout_off", default=False)
_CTX_FOLD_SKIP_DROPOUT: contextvars.ContextVar[bool] = contextvars.ContextVar("_fbc_fold_skip_dropout", default=False)


def _env_disabled(name: str, *, default: str = "1") -> bool:
    return os.environ.get(name, default).strip().lower() in _FALSE_VALUES


def _master_disabled() -> bool:
    raw = os.environ.get("FREEBINDCRAFT_AF2_GRAPH_PATCHES")
    if raw is not None and raw.strip() != "":
        return raw.strip().lower() in _FALSE_VALUES
    return _env_disabled("FREEBINDCRAFT_CUDA_FAST_KERNELS") and _env_disabled("FREEBINDCRAFT_METAL_FAST_KERNELS")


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
    env = os.environ if environ is None else environ
    return str(env.get("FREEBINDCRAFT_SKIP_DEAD_DROPOUT", "1")).strip().lower() not in _FALSE_VALUES


def is_dead_dropout_skip_active() -> bool:
    return _SKIP_DEAD_DROPOUT_ENABLED and not _env_disabled("FREEBINDCRAFT_AF2_GRAPH_PATCHES") and skip_dead_dropout_enabled()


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


_FOLD_DROPOUT_MODS = frozenset({"colabdesign.af.alphafold.model.folding", "colabdesign.af.alphafold.model.folding_multimer"})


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


def _install_evoformer_iteration_patch() -> bool:
    """Patch `modules.EvoformerIteration.__call__` (`is_extra_msa=True`) for static zero-mask skip."""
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
        if not is_extra_msa_skip_active() or not self.is_extra_msa or hk.running_init():
            return orig_unbound(self, activations, masks, use_dropout, safe_key=safe_key)
        msa_mask = masks["msa"]
        if isinstance(msa_mask, jax.core.Tracer):
            if not _CTX_STATIC_EMPTY_EXTRA_MSA.get():
                return orig_unbound(self, activations, masks, use_dropout, safe_key=safe_key)
        elif not bool(np.all(np.asarray(msa_mask) == 0)):
            return orig_unbound(self, activations, masks, use_dropout, safe_key=safe_key)
        c, gc = self.config, self.global_config
        msa_act, pair_act, pair_mask = activations["msa"], activations["pair"], masks["pair"]
        safe_key = prng.SafeKey(hk.next_rng_key()) if safe_key is None else safe_key
        dropout_wrapper_fn = functools.partial(modules.dropout_wrapper, global_config=gc, use_dropout=use_dropout)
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


def enable_af2_graph_patches(*, include_fast_opm: bool = True, opm_max_nseq: int | None = None) -> dict:
    """Enable shared pure-JAX AF2 graph patches according to environment switches."""
    enabled: dict = {}
    if _master_disabled():
        return enabled
    if skip_dead_dropout_enabled() and enable_dead_dropout_skip():
        enabled["skip_dead_dropout"] = True
    if _extra_msa_skip_env_enabled() and enable_extra_msa_skip():
        enabled["extra_msa_skip"] = True
    if include_fast_opm and not _env_disabled("FREEBINDCRAFT_FAST_OPM") and enable_fast_opm(max_nseq=opm_max_nseq):
        enabled["fast_opm"] = True
    return enabled


def snapshot_af2_graph_patch_state() -> dict:
    """Capture all mutable global/ColabDesign state touched by `af2_graph_patches`."""
    from colabdesign.af.alphafold.model import folding, folding_multimer, modules, prng
    return {
        "flags": (_EXTRA_MSA_SKIP_ENABLED, _FAST_OPM_ENABLED, _FAST_OPM_MAX_NSEQ, _SKIP_DEAD_DROPOUT_ENABLED),
        "opm_call": modules.OuterProductMean.__call__, "opm_flag": getattr(modules.OuterProductMean, "_fbc_shared_opm_patched", None),
        "opm_zero_bias": getattr(modules.OuterProductMean, "_fbc_zero_mask_bias", None),
        "evo_iter_call": modules.EvoformerIteration.__call__, "evo_iter_flag": getattr(modules.EvoformerIteration, "_fbc_extra_skip_patched", None),
        "dropout_wrapper": modules.dropout_wrapper, "apply_dropout": modules.apply_dropout, "safe_dropout": prng.safe_dropout,
        "fold_mono_call": folding.FoldIteration.__call__, "fold_mono_flag": getattr(folding.FoldIteration, "_fbc_dead_dropout_patched", None),
        "fold_multi_call": folding_multimer.FoldIteration.__call__, "fold_multi_flag": getattr(folding_multimer.FoldIteration, "_fbc_dead_dropout_patched", None),
    }


def restore_af2_graph_patch_state(snap: dict) -> None:
    """Restore all mutable global/ColabDesign state captured by `snapshot_af2_graph_patch_state`."""
    global _EXTRA_MSA_SKIP_ENABLED, _FAST_OPM_ENABLED, _FAST_OPM_MAX_NSEQ, _SKIP_DEAD_DROPOUT_ENABLED
    from colabdesign.af.alphafold.model import folding, folding_multimer, modules, prng
    _EXTRA_MSA_SKIP_ENABLED, _FAST_OPM_ENABLED, _FAST_OPM_MAX_NSEQ, _SKIP_DEAD_DROPOUT_ENABLED = snap["flags"]
    for obj, attr, val in ((modules.OuterProductMean, "_fbc_shared_opm_patched", snap["opm_flag"]), (modules.OuterProductMean, "_fbc_zero_mask_bias", snap["opm_zero_bias"]), (modules.EvoformerIteration, "_fbc_extra_skip_patched", snap["evo_iter_flag"]), (folding.FoldIteration, "_fbc_dead_dropout_patched", snap["fold_mono_flag"]), (folding_multimer.FoldIteration, "_fbc_dead_dropout_patched", snap["fold_multi_flag"])):
        delattr(obj, attr) if val is None and hasattr(obj, attr) else (setattr(obj, attr, val) if val is not None else None)
    modules.OuterProductMean.__call__, modules.EvoformerIteration.__call__ = snap["opm_call"], snap["evo_iter_call"]
    modules.dropout_wrapper, modules.apply_dropout, prng.safe_dropout = snap["dropout_wrapper"], snap["apply_dropout"], snap["safe_dropout"]
    folding.FoldIteration.__call__, folding_multimer.FoldIteration.__call__ = snap["fold_mono_call"], snap["fold_multi_call"]
