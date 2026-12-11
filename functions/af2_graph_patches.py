# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Shared pure-JAX AlphaFold2 graph optimizations for CUDA and Apple Metal.

Two surgical, idempotent, independently toggleable ColabDesign / AF2 patches
preserving exact Haiku parameter paths, shapes, and RNG streams across monomer
(`modules.py`) and multimer (`modules_multimer.py`):

  1. Shared shallow-MSA bilinear `OuterProductMean` (`FREEBINDCRAFT_FAST_OPM`,
     default 1; `FREEBINDCRAFT_FAST_OPM_MAX_NSEQ`, default 8) directly on
     `OuterProductMean.__call__` with exact `out / (1e-3 + norm)` math.
  2. Static-only zero-mask `extra_msa_stack` fast path
     (`FREEBINDCRAFT_EXTRA_MSA_SKIP`, default 1) on `EvoformerIteration.__call__`
     (`is_extra_msa=True`) with zero `hk.cond` and zero `EmbeddingsAndEvoformer`
     forks. Activates only for concretely all-zero masks or inside
     `static_empty_extra_msa_context(True)`.

Set `FREEBINDCRAFT_AF2_GRAPH_PATCHES=0` (or `--no-fast-kernels`) to disable all.
"""
from __future__ import annotations

import contextlib
import contextvars
import functools
import os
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

_CTX_STATIC_EMPTY_EXTRA_MSA: contextvars.ContextVar[bool] = contextvars.ContextVar(
    "_fbc_static_empty_extra_msa", default=False,
)


def _env_disabled(name: str, *, default: str = "1") -> bool:
    return os.environ.get(name, default).strip().lower() in _FALSE_VALUES


def _master_disabled() -> bool:
    """Return True when AF2 graph patches are globally disabled via env or --no-fast-kernels."""
    raw = os.environ.get("FREEBINDCRAFT_AF2_GRAPH_PATCHES")
    if raw is not None and raw.strip() != "":
        return raw.strip().lower() in _FALSE_VALUES
    return (
        _env_disabled("FREEBINDCRAFT_CUDA_FAST_KERNELS", default="1")
        and _env_disabled("FREEBINDCRAFT_METAL_FAST_KERNELS", default="1")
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
    """Resolve effective extra_msa_skip env toggle with unified Metal precedence.

    On Metal, an explicit valid ``FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP`` takes
    precedence over generic ``FREEBINDCRAFT_EXTRA_MSA_SKIP`` (matching
    ``metal_execution_policy.should_enable_metal_extra_msa_skip``).
    """
    env = os.environ if environ is None else environ
    if _is_metal_backend():
        raw_metal = env.get("FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP")
        if raw_metal is not None and str(raw_metal).strip() != "":
            norm = str(raw_metal).strip().lower()
            if norm in _TRUE_VALUES:
                return True
            if norm in _STRICT_FALSE_VALUES:
                return False
    raw_generic = env.get("FREEBINDCRAFT_EXTRA_MSA_SKIP")
    if raw_generic is not None and str(raw_generic).strip() != "":
        norm = str(raw_generic).strip().lower()
        if norm in _TRUE_VALUES:
            return True
        if norm in _FALSE_VALUES:
            return False
    return True


def is_extra_msa_skip_active() -> bool:
    """Return True when static zero-mask extra-MSA skip is enabled and not overridden off."""
    return (
        _EXTRA_MSA_SKIP_ENABLED
        and not _env_disabled("FREEBINDCRAFT_AF2_GRAPH_PATCHES", default="1")
        and _extra_msa_skip_env_enabled()
    )


@contextlib.contextmanager
def static_empty_extra_msa_context(active: bool = True):
    """Mark a trace/call whose `extra_msa_mask` is statically guaranteed all-zero."""
    tok = _CTX_STATIC_EMPTY_EXTRA_MSA.set(bool(active))
    try:
        yield
    finally:
        _CTX_STATIC_EMPTY_EXTRA_MSA.reset(tok)


def _ensure_opm_zero_mask_bias(cls) -> None:
    if hasattr(cls, "_fbc_zero_mask_bias"):
        return
    import haiku as hk
    from haiku._src import module as hk_module

    def _zero_mask_bias(self, out_dtype):
        return hk.get_parameter(
            "output_b", shape=(int(self.num_output_channel),),
            dtype=out_dtype, init=hk.initializers.Constant(0.0),
        )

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

    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, "__wrapped__", orig_call)

    def _patched_opm_call(self, act, mask):
        if not _FAST_OPM_ENABLED:
            return orig_unbound(self, act, mask)
        if (
            act.ndim != 3 or int(act.shape[0]) < 1 or int(act.shape[0]) > _FAST_OPM_MAX_NSEQ
            or mask.ndim != 2 or mask.shape != act.shape[:2]
        ):
            if getattr(mask, "dtype", None) == jnp.bool_:
                mask = mask.astype(jnp.float32)
            return orig_unbound(self, act, mask)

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

        w_ecf = jnp.transpose(output_w, (1, 0, 2)).reshape((co, co * out_c))
        tmp = jnp.matmul(right_act.reshape((s * n, co)), w_ecf).reshape((s, n, co, out_c))
        tmp_2d = jnp.transpose(tmp, (0, 2, 1, 3)).reshape((s * co, n * out_c))
        left_2d = jnp.transpose(left_act, (1, 0, 2)).reshape((n, s * co))
        out = jnp.matmul(left_2d, tmp_2d).reshape((n, n, out_c)) + output_b

        norm = jnp.einsum("abc,adc->bdc", mask_f[..., None], mask_f[..., None])
        return out / (1e-3 + norm)

    cls.__call__ = hk_module.wrap_method("__call__", _patched_opm_call, lambda c=cls: c)
    cls._fbc_shared_opm_patched = True
    return True


def enable_fast_opm(max_nseq: int | None = None) -> bool:
    """Enable shared shallow-MSA bilinear OuterProductMean (default `max_nseq=8`)."""
    global _FAST_OPM_ENABLED, _FAST_OPM_MAX_NSEQ
    if max_nseq is None:
        max_nseq = _parse_int_env("FREEBINDCRAFT_FAST_OPM_MAX_NSEQ", _DEFAULT_FAST_OPM_MAX_NSEQ)
    _FAST_OPM_MAX_NSEQ = max(1, int(max_nseq))
    ok = _install_opm_patch()
    if ok:
        _FAST_OPM_ENABLED = True
    return ok


def _install_evoformer_iteration_patch() -> bool:
    """Patch `modules.EvoformerIteration.__call__` (`is_extra_msa=True`) for static zero-mask skip."""
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules, prng

    cls = getattr(modules, "EvoformerIteration", None)
    opm_cls = getattr(modules, "OuterProductMean", None)
    if cls is None or opm_cls is None:
        return False
    _ensure_opm_zero_mask_bias(opm_cls)
    if getattr(cls, "_fbc_extra_skip_patched", False):
        return True

    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, "__wrapped__", orig_call)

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
        msa_act, pair_act = activations["msa"], activations["pair"]
        pair_mask = masks["pair"]
        if safe_key is None:
            safe_key = prng.SafeKey(hk.next_rng_key())

        dropout_wrapper_fn = functools.partial(modules.dropout_wrapper, global_config=gc, use_dropout=use_dropout)
        safe_key, *sub_keys = safe_key.split(10)
        outer_module = modules.OuterProductMean(
            config=c.outer_product_mean, global_config=gc,
            num_output_channel=int(pair_act.shape[-1]), name="outer_product_mean",
        )
        opm_idx = 0 if c.outer_product_mean.first else 3

        output_b = outer_module._fbc_zero_mask_bias(msa_act.dtype)
        mask_dtype = jnp.float32 if msa_mask.dtype == jnp.bool_ else msa_mask.dtype
        upd = output_b / jnp.asarray(1e-3, dtype=jnp.result_type(output_b.dtype, mask_dtype))
        if float(c.outer_product_mean.dropout_rate) > 0.0:
            bdim = (0 if c.outer_product_mean.orientation == "per_row" else 1) if c.outer_product_mean.shared_dropout else None
            residual = modules.apply_dropout(
                tensor=jnp.broadcast_to(upd, pair_act.shape), safe_key=sub_keys[opm_idx],
                rate=jnp.where(use_dropout, c.outer_product_mean.dropout_rate, 0), broadcast_dim=bdim,
            )
            pair_act = pair_act + residual
        else:
            pair_act = pair_act + upd

        pair_ops = (
            (modules.TriangleMultiplication, c.triangle_multiplication_outgoing, "triangle_multiplication_outgoing"),
            (modules.TriangleMultiplication, c.triangle_multiplication_incoming, "triangle_multiplication_incoming"),
            (modules.TriangleAttention, c.triangle_attention_starting_node, "triangle_attention_starting_node"),
            (modules.TriangleAttention, c.triangle_attention_ending_node, "triangle_attention_ending_node"),
            (modules.Transition, c.pair_transition, "pair_transition"),
        )
        for (op_cls, op_cfg, op_name), pkey in zip(pair_ops, sub_keys[4:]):
            pair_act = dropout_wrapper_fn(op_cls(op_cfg, gc, name=op_name), pair_act, pair_mask, safe_key=pkey)

        # Monomer (`modules.py:1502`) and multimer (`modules_multimer.py:395`) discard `extra_msa_output['msa']`.
        return {"msa": msa_act, "pair": pair_act}

    cls.__call__ = hk_module.wrap_method("__call__", _patched_evoformer_iter_call, lambda c=cls: c)
    cls._fbc_extra_skip_patched = True
    return True


def enable_extra_msa_skip() -> bool:
    """Enable static-only zero-mask extra-MSA skip across monomer and multimer stacks."""
    global _EXTRA_MSA_SKIP_ENABLED
    ok = _install_evoformer_iteration_patch()
    if ok:
        _EXTRA_MSA_SKIP_ENABLED = True
    return ok


def enable_af2_graph_patches(*, include_fast_opm: bool = True, opm_max_nseq: int | None = None) -> dict:
    """Enable shared pure-JAX AF2 graph patches according to environment switches."""
    enabled: dict = {}
    if _master_disabled():
        return enabled
    if _extra_msa_skip_env_enabled() and enable_extra_msa_skip():
        enabled["extra_msa_skip"] = True
    if include_fast_opm and not _env_disabled("FREEBINDCRAFT_FAST_OPM", default="1") and enable_fast_opm(max_nseq=opm_max_nseq):
        enabled["fast_opm"] = True
    return enabled


def snapshot_af2_graph_patch_state() -> dict:
    """Capture all mutable global/ColabDesign state touched by `af2_graph_patches`."""
    from colabdesign.af.alphafold.model import modules
    return {
        "flags": (_EXTRA_MSA_SKIP_ENABLED, _FAST_OPM_ENABLED, _FAST_OPM_MAX_NSEQ),
        "opm_call": modules.OuterProductMean.__call__,
        "opm_flag": getattr(modules.OuterProductMean, "_fbc_shared_opm_patched", None),
        "opm_zero_bias": getattr(modules.OuterProductMean, "_fbc_zero_mask_bias", None),
        "evo_iter_call": modules.EvoformerIteration.__call__,
        "evo_iter_flag": getattr(modules.EvoformerIteration, "_fbc_extra_skip_patched", None),
    }


def restore_af2_graph_patch_state(snap: dict) -> None:
    """Restore all mutable global/ColabDesign state captured by `snapshot_af2_graph_patch_state`."""
    global _EXTRA_MSA_SKIP_ENABLED, _FAST_OPM_ENABLED, _FAST_OPM_MAX_NSEQ
    from colabdesign.af.alphafold.model import modules

    _EXTRA_MSA_SKIP_ENABLED, _FAST_OPM_ENABLED, _FAST_OPM_MAX_NSEQ = snap["flags"]
    for obj, attr, val in (
        (modules.OuterProductMean, "_fbc_shared_opm_patched", snap["opm_flag"]),
        (modules.OuterProductMean, "_fbc_zero_mask_bias", snap["opm_zero_bias"]),
        (modules.EvoformerIteration, "_fbc_extra_skip_patched", snap["evo_iter_flag"]),
    ):
        if val is None:
            if hasattr(obj, attr):
                delattr(obj, attr)
        else:
            setattr(obj, attr, val)
    modules.OuterProductMean.__call__ = snap["opm_call"]
    modules.EvoformerIteration.__call__ = snap["evo_iter_call"]
