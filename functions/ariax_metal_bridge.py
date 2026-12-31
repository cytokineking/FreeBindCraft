# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Apple Silicon Metal M7/M8 native full-trunk bridge for FreeBindCraft v3.0.0.

Zero heavy top-level imports (pure stdlib at import time). Lazily wires
``ariax-formers``'s native C++ Metal engines into ColabDesign AF2:
  1. Host-side ``MetalModelSlabs`` prepacking (cached by ``model_params`` identity
     and leaf fingerprint) threaded across ``jax.jit``, ``jax.vmap`` (``T=4``
     batched design, ``B=2..10`` batched validation), ``val_scan``, ``prev_fn``,
     and ``af2_padding`` with ``in_axes=None``.
  2. Native full-trunk ``Evoformer`` (48 blocks, multimer ``opm_first=True`` &
     monomer ``opm_first=False``) and pair-only ``ExtraMSA`` (4 blocks when
     ``extra_msa_mask`` is proven empty) via ``metal_evo_trunk_grad`` /
     ``metal_evo_trunk_t0`` (exact dual-RNG + native ``custom_vmap``).
  3. Native fused 2-block ``C_t=64`` Multimer ``TemplatePairStack`` + fused
     ``output_layer_norm`` via ``metal_template_pair_stack`` (``caps & 0x40000000``).
  4. Exact IEEE-FP32 native Metal Flash-IPA via ``metal_flash_ipa`` (layered
     cleanly over FreeBindCraft's hoisted ``attention_2d_bias`` + final-iter
     sidechain pruning, supporting native ``custom_vmap``).
"""
from __future__ import annotations

from collections import OrderedDict
from collections.abc import Mapping
import contextlib
import contextvars
import functools
import importlib
import threading
from typing import Any, NamedTuple


class MetalModelSlabs(NamedTuple):
    """JAX PyTree holding pre-packed native Metal BF16/F32 weight slabs."""

    evo_bf16: Any
    evo_f32: Any
    extra_bf16: Any
    extra_f32: Any
    tmpl_bf16: Any
    tmpl_f32: Any


class _MetalTraceState(NamedTuple):
    slabs: MetalModelSlabs
    extra_empty: Any
    stopped_recycle: bool


class _MetalEmbedCtx(NamedTuple):
    evo_self: Any
    batch: Mapping[str, Any]
    is_multimer: bool


class _MetalTemplateCtx(NamedTuple):
    tmpl_self: Any
    padding_mask_2d: Any
    use_dropout: Any


class _MetalTemplateDone(Exception):
    """Internal control-flow signal returning fused Metal template output (with output LN)."""

    def __init__(self, act: Any) -> None:
        super().__init__("metal_template_done")
        self.act = act


_STATIC_BOOL_LOCK = threading.Lock()
_STATIC_BOOL_REGISTERED = False


def _register_static_bool_pytree() -> None:
    global _STATIC_BOOL_REGISTERED
    if _STATIC_BOOL_REGISTERED:
        return
    with _STATIC_BOOL_LOCK:
        if _STATIC_BOOL_REGISTERED:
            return
        try:
            import jax

            jax.tree_util.register_pytree_node(
                _StaticBool,
                lambda x: ((), (x.value,)),
                lambda aux, _c: _StaticBool(aux[0]),
            )
            _STATIC_BOOL_REGISTERED = True
        except Exception:
            pass


class _StaticBool:
    """Zero-leaf JAX PyTree carrying a concrete bool across ``jax.jit`` / ``jax.vmap``."""

    __slots__ = ("value",)

    def __init__(self, value: bool) -> None:
        _register_static_bool_pytree()
        self.value = bool(value)


def _unwrap_static_bool(val: Any) -> bool:
    if isinstance(val, _StaticBool):
        return bool(val.value)
    if isinstance(val, bool):
        return val
    return False


_SLAB_CACHE_LOCK = threading.Lock()
_SLAB_CACHE: OrderedDict[tuple[Any, ...], MetalModelSlabs] = OrderedDict()
_SLAB_CACHE_MAX = 12

_CTX_METAL_TRACE: contextvars.ContextVar[_MetalTraceState | None] = contextvars.ContextVar(
    "_fbc_metal_ariax_trace", default=None
)
_CTX_METAL_EMBED: contextvars.ContextVar[_MetalEmbedCtx | None] = contextvars.ContextVar(
    "_fbc_metal_ariax_embed", default=None
)
_CTX_METAL_TMPL: contextvars.ContextVar[_MetalTemplateCtx | None] = contextvars.ContextVar(
    "_fbc_metal_ariax_tmpl", default=None
)

_DISPATCH_LOCK = threading.Lock()
_DISPATCH_COUNTS: dict[str, int] = {
    "evo_trunk_t0": 0,
    "evo_trunk_grad": 0,
    "extra_msa_t0": 0,
    "extra_msa_grad": 0,
    "template_stack": 0,
    "flash_ipa_multimer": 0,
    "flash_ipa_monomer": 0,
}

_HOOKS_INSTALLED: bool = False
_INSTALLED_OPS: tuple[str, ...] = ()


def _bump_dispatch(key: str) -> None:
    with _DISPATCH_LOCK:
        _DISPATCH_COUNTS[key] = _DISPATCH_COUNTS.get(key, 0) + 1


def get_metal_ariax_dispatch_counts() -> dict[str, int]:
    """Return snapshot of native Metal M7/M8 trace/dispatch counters."""
    with _DISPATCH_LOCK:
        return dict(_DISPATCH_COUNTS)


def reset_metal_ariax_dispatch_counts() -> None:
    """Zero native Metal M7/M8 trace/dispatch counters."""
    with _DISPATCH_LOCK:
        for k in _DISPATCH_COUNTS:
            _DISPATCH_COUNTS[k] = 0


def current_metal_trace_state() -> _MetalTraceState | None:
    return _CTX_METAL_TRACE.get()


@contextlib.contextmanager
def enter_metal_slab_trace_scope(
    slabs: MetalModelSlabs | None,
    extra_empty: Any = None,
    *,
    stopped_recycle: bool = False,
):
    """Bind host-prepacked ``MetalModelSlabs`` inside a JITted/vmapped AF2 trace."""
    if slabs is None:
        yield
        return
    tok = _CTX_METAL_TRACE.set(
        _MetalTraceState(
            slabs=slabs,
            extra_empty=extra_empty,
            stopped_recycle=bool(stopped_recycle),
        )
    )
    try:
        yield
    finally:
        _CTX_METAL_TRACE.reset(tok)


def _has_tracer(tree: Any) -> bool:
    import jax

    return any(isinstance(x, jax.core.Tracer) for x in jax.tree_util.tree_leaves(tree))


def _params_fingerprint(model_params: Mapping[str, Any]) -> tuple[Any, ...]:
    from ariax_formers.metal import metal_ops

    leaves = metal_ops.collect_evoformer_param_leaves(model_params)
    if not leaves:
        return (id(model_params), len(model_params))
    sample = (id(leaves[0]), id(leaves[len(leaves) // 2]), id(leaves[-1]), len(leaves))
    return (id(model_params), sample)


def get_or_pack_metal_slabs(model_params: Mapping[str, Any]) -> MetalModelSlabs | None:
    """Host-pack AF2 Evoformer, ExtraMSA, and TemplatePairStack slabs (LRU-cached)."""
    if not isinstance(model_params, Mapping) or not model_params:
        return None
    if _has_tracer(model_params):
        return None

    key = _params_fingerprint(model_params)
    with _SLAB_CACHE_LOCK:
        cached = _SLAB_CACHE.get(key)
        if cached is not None:
            cached_params, cached_slabs = cached
            if cached_params is model_params:
                _SLAB_CACHE.move_to_end(key)
                return cached_slabs
            _SLAB_CACHE.pop(key, None)

    from ariax_formers.metal import get_metal_af2_backend

    backend = get_metal_af2_backend()

    try:
        evo_bf16, evo_f32 = backend.pack_evo_slab(model_params, as_jax=True)
    except Exception:
        evo_bf16, evo_f32 = None, None

    try:
        extra_bf16, extra_f32 = backend.pack_extra_slab(model_params, as_jax=True)
    except Exception:
        extra_bf16, extra_f32 = None, None

    try:
        packed_tmpl = backend.pack_tmpl_slab(
            model_params,
            include_output_ln=True,
            as_jax=True,
        )
        tmpl_bf16, tmpl_f32 = packed_tmpl if packed_tmpl is not None else (None, None)
    except Exception:
        tmpl_bf16, tmpl_f32 = None, None

    if evo_bf16 is None and extra_bf16 is None and tmpl_bf16 is None:
        return None

    slabs = MetalModelSlabs(
        evo_bf16=evo_bf16,
        evo_f32=evo_f32,
        extra_bf16=extra_bf16,
        extra_f32=extra_f32,
        tmpl_bf16=tmpl_bf16,
        tmpl_f32=tmpl_f32,
    )
    with _SLAB_CACHE_LOCK:
        _SLAB_CACHE[key] = (model_params, slabs)
        _SLAB_CACHE.move_to_end(key)
        while len(_SLAB_CACHE) > _SLAB_CACHE_MAX:
            _SLAB_CACHE.popitem(last=False)
    return slabs


def _detect_host_extra_mask_empty(inputs: Any) -> bool:
    if not isinstance(inputs, Mapping):
        return False
    em = inputs.get("extra_msa_mask")
    if em is None:
        return False
    try:
        import jax
        import numpy as np

        if isinstance(em, jax.core.Tracer):
            return False
        arr = np.asarray(em)
        return arr.size == 0 or not bool(np.any(arr != 0))
    except Exception:
        return False


def host_prepare_metal_slabs(
    model_params: Any,
    inputs: Any = None,
    *,
    cfg: Any = None,
    gc: Any = None,
) -> tuple[bool, MetalModelSlabs | None, Any, Any]:
    """Prepare host-packed ``MetalModelSlabs`` outside JIT/vmap tracing."""
    del cfg, gc
    if not isinstance(model_params, Mapping) or not model_params:
        return False, None, None, None
    if current_metal_trace_state() is not None:
        return False, None, None, None
    slabs = get_or_pack_metal_slabs(model_params)
    if slabs is None:
        return False, None, None, None
    extra_empty = _detect_host_extra_mask_empty(inputs)
    return True, slabs, None, _StaticBool(extra_empty)


def _find_closure_evo_and_masks(fn: Any) -> tuple[Any, Mapping[str, Any] | None]:
    """Inspect ``fn`` closure (and ``__wrapped__`` chain) for ``EvoformerIteration`` and ``masks``."""
    from colabdesign.af.alphafold.model import modules

    evo_iter = None
    masks_dict = None
    seen: set[int] = set()

    def _walk(obj: Any, depth: int) -> None:
        nonlocal evo_iter, masks_dict
        if obj is None or depth > 6 or id(obj) in seen:
            return
        seen.add(id(obj))
        if isinstance(obj, modules.EvoformerIteration):
            if evo_iter is None:
                evo_iter = obj
            return
        if isinstance(obj, Mapping) and "msa" in obj and "pair" in obj:
            if masks_dict is None:
                masks_dict = obj
            return
        if callable(obj):
            wrapped = getattr(obj, "__wrapped__", None)
            if wrapped is not None:
                _walk(wrapped, depth + 1)
            closure = getattr(obj, "__closure__", None)
            if closure:
                for cell in closure:
                    try:
                        val = cell.cell_contents
                    except ValueError:
                        continue
                    _walk(val, depth + 1)
            if isinstance(obj, functools.partial):
                _walk(obj.func, depth + 1)
                for a in obj.args:
                    _walk(a, depth + 1)
                for v in (obj.keywords or {}).values():
                    _walk(v, depth + 1)

    _walk(fn, 0)
    return evo_iter, masks_dict


def _extract_stack_act_and_key(stack_args: tuple[Any, ...]) -> tuple[Any, Any, bool]:
    if len(stack_args) == 1 and isinstance(stack_args[0], tuple) and len(stack_args[0]) == 2:
        return stack_args[0][0], stack_args[0][1], True
    if len(stack_args) >= 2:
        return stack_args[0], stack_args[1], False
    if len(stack_args) == 1:
        return stack_args[0], None, False
    return None, None, False


def _is_noop_safe_key(sk: Any) -> bool:
    return sk is None or type(sk).__name__ == "_NoOpSafeKey"


def _maybe_run_metal_evo_from_layer_stack(
    num_layers: int,
    fn: Any,
    stack_args: tuple[Any, ...],
) -> tuple[bool, Any]:
    """Attempt native Metal C++ dispatch for ExtraMSA or Evoformer ``layer_stack``."""
    import haiku as hk
    import jax
    import jax.numpy as jnp
    from colabdesign.af.alphafold.model import prng
    from ariax_formers.metal import get_metal_af2_backend, metal_ops
    from . import af2_graph_patches

    backend = get_metal_af2_backend()

    embed_ctx = _CTX_METAL_EMBED.get()
    trace_state = _CTX_METAL_TRACE.get()
    if embed_ctx is None or trace_state is None or hk.running_init():
        return False, None

    evo_iter, masks_dict = _find_closure_evo_and_masks(fn)
    if evo_iter is None:
        return False, None

    act, safe_key, packed_tuple = _extract_stack_act_and_key(stack_args)
    if not isinstance(act, Mapping) or "msa" not in act or "pair" not in act:
        return False, None

    msa_act = act["msa"]
    pair_act = act["pair"]
    if (
        getattr(pair_act, "ndim", 0) != 3
        or pair_act.dtype != jnp.bfloat16
        or int(pair_act.shape[-1]) != 128
        or int(pair_act.shape[0]) != int(pair_act.shape[1])
        or int(num_layers) <= 0
    ):
        return False, None

    is_extra = bool(getattr(evo_iter, "is_extra_msa", False))
    slabs = trace_state.slabs
    bf16_slab = slabs.extra_bf16 if is_extra else slabs.evo_bf16
    f32_slab = slabs.extra_f32 if is_extra else slabs.evo_f32
    if bf16_slab is None or f32_slab is None:
        return False, None

    batch = embed_ctx.batch
    gc = evo_iter.global_config
    evo_cfg = evo_iter.config
    opm_first = bool(evo_cfg.outer_product_mean.first)
    caps = int(metal_ops.metal_plugin_capabilities())
    has_ext_abi = metal_ops.native_trunk_grad_available(caps)
    grad_enabled = metal_ops.trunk_grad_enabled(caps)
    t0_enabled = metal_ops.trunk_t0_enabled(caps)

    proven_empty = False
    if is_extra:
        if not has_ext_abi or not grad_enabled:
            return False, None
        extra_mask_raw = (
            masks_dict["msa"]
            if (masks_dict is not None and "msa" in masks_dict)
            else batch.get("extra_msa_mask")
        )
        proven_empty = (
            _unwrap_static_bool(trace_state.extra_empty)
            or bool(af2_graph_patches._CTX_STATIC_EMPTY_EXTRA_MSA.get())
            or backend.is_extra_mask_proven_empty(extra_mask_raw)
        )
        if not proven_empty:
            return False, None
        seq_len = int(pair_act.shape[0])
        if (
            getattr(msa_act, "ndim", 0) != 3
            or int(msa_act.shape[-1]) != 256
            or int(msa_act.shape[1]) != seq_len
            or msa_act.dtype != jnp.bfloat16
        ):
            msa_in = jnp.zeros((1, seq_len, 256), dtype=jnp.bfloat16)
            msa_mask_in = jnp.zeros((1, seq_len), dtype=jnp.bfloat16)
        else:
            msa_in = msa_act
            msa_mask_in = extra_mask_raw.astype(jnp.bfloat16)
    else:
        if (
            getattr(msa_act, "ndim", 0) != 3
            or msa_act.dtype != jnp.bfloat16
            or int(msa_act.shape[-1]) != 256
        ):
            return False, None
        if not opm_first and not has_ext_abi:
            return False, None
        if not (grad_enabled or t0_enabled):
            return False, None
        msa_in = msa_act
        if masks_dict is not None and "msa" in masks_dict:
            msa_mask_in = masks_dict["msa"].astype(jnp.bfloat16)
        else:
            msa_mask_in = batch["msa_mask"].astype(jnp.bfloat16)
            if int(msa_mask_in.shape[0]) != int(msa_in.shape[0]):
                return False, None

    if masks_dict is not None and "pair" in masks_dict:
        pair_mask_in = masks_dict["pair"].astype(jnp.bfloat16)
    else:
        sm = batch["seq_mask"]
        pair_mask_in = (sm[:, None] * sm[None, :]).astype(jnp.bfloat16)

    use_dropout = batch.get("use_dropout", False)
    dr_msa = float(getattr(evo_cfg.msa_row_attention_with_pair_bias, "dropout_rate", 0.15))
    dr_pair = float(getattr(evo_cfg.triangle_multiplication_outgoing, "dropout_rate", 0.25))

    skip_all_dropout = (
        af2_graph_patches.should_skip_dropout(dr_pair, gc, use_dropout)
        and (is_extra or af2_graph_patches.should_skip_dropout(dr_msa, gc, use_dropout))
    )
    skip_hk_rng = bool(
        af2_graph_patches.is_dead_prng_skip_active()
        and af2_graph_patches._CTX_STATIC_DROPOUT_OFF.get()
    )

    if skip_all_dropout:
        rng_keys = jnp.zeros((int(num_layers), 10, 2), dtype=jnp.uint32)
        eff_use_dropout: Any = False
        next_safe_key = safe_key
        if not skip_hk_rng:
            hk.maybe_next_rng_key()
    else:
        if _is_noop_safe_key(safe_key):
            return False, None
        if not skip_hk_rng:
            hk.maybe_next_rng_key()
        root_key = safe_key.get()
        rng_keys, carry_u32 = metal_ops.pack_evoformer_rng_keys(
            root_key, num_blocks=int(num_layers), use_dropout=use_dropout
        )
        next_safe_key = prng.SafeKey(carry_u32)
        eff_use_dropout = use_dropout

    # Always prefer differentiable custom_vjp `metal_evo_trunk_grad` when available:
    # its primal dispatches 0 B-tape T0 automatically for prev_fn/fn/val, while keeping
    # ColabDesign's shared `runner.apply_fn` jax.jit cache 100% AD-safe when prev_fn
    # traces before grad_fn.
    use_grad_path = bool(grad_enabled)
    if is_extra:
        trunk_res = backend.extra_msa(
            msa_in,
            pair_act,
            msa_mask_in,
            pair_mask_in,
            bf16_slab,
            f32_slab,
            rng_keys,
            eff_use_dropout,
            num_blocks=int(num_layers),
            opm_first=opm_first,
            require_grad=use_grad_path,
            pair_only=True,
            proven_empty=proven_empty,
            caps=caps,
            dropout_rate_msa=dr_msa,
            dropout_rate_pair=dr_pair,
            eps=1e-5,
            consume_once=True,
        )
    else:
        trunk_res = backend.evo_trunk(
            msa_in,
            pair_act,
            msa_mask_in,
            pair_mask_in,
            bf16_slab,
            f32_slab,
            rng_keys,
            eff_use_dropout,
            num_blocks=int(num_layers),
            opm_first=opm_first,
            require_grad=use_grad_path,
            caps=caps,
            pair_only=False,
            dropout_rate_msa=dr_msa,
            dropout_rate_pair=dr_pair,
            eps=1e-5,
            consume_once=True,
        )
    if trunk_res is None:
        return False, None
    msa_out, pair_out = trunk_res
    if use_grad_path:
        _bump_dispatch("extra_msa_grad" if is_extra else "evo_trunk_grad")
    else:
        _bump_dispatch("extra_msa_t0" if is_extra else "evo_trunk_t0")

    out_dict = {"msa": msa_act if is_extra else msa_out, "pair": pair_out}
    res = (out_dict, next_safe_key)
    return True, res


def _maybe_run_metal_template_from_layer_stack(
    num_layers: int,
    stack_args: tuple[Any, ...],
) -> tuple[bool, Any]:
    """Attempt native Metal TemplatePairStack + fused output LN inside SingleTemplateEmbedding."""
    import haiku as hk
    import jax.numpy as jnp
    from ariax_formers.metal import get_metal_af2_backend, metal_ops
    from . import af2_graph_patches

    tmpl_ctx = _CTX_METAL_TMPL.get()
    trace_state = _CTX_METAL_TRACE.get()
    if tmpl_ctx is None or trace_state is None or hk.running_init():
        return False, None

    slabs = trace_state.slabs
    if slabs.tmpl_bf16 is None or slabs.tmpl_f32 is None:
        return False, None

    act, safe_subkey, _ = _extract_stack_act_and_key(stack_args)
    if act is None or getattr(act, "ndim", 0) != 3:
        return False, None

    tmpl_self = tmpl_ctx.tmpl_self
    c = tmpl_self.config
    gc = tmpl_self.global_config
    eligible, tmpl_dr = metal_ops.can_use_native_template_stack(
        c.template_pair_stack, gc, act
    )
    if not eligible or int(num_layers) != int(c.template_pair_stack.num_block):
        return False, None

    use_dropout = tmpl_ctx.use_dropout
    skip_all_dropout = af2_graph_patches.should_skip_dropout(tmpl_dr, gc, use_dropout)
    skip_hk_rng = bool(
        af2_graph_patches.is_dead_prng_skip_active()
        and af2_graph_patches._CTX_STATIC_DROPOUT_OFF.get()
    )
    if skip_all_dropout:
        rng_keys = jnp.zeros(
            (int(num_layers), metal_ops.RNG_SPLIT_COUNT, 2),
            dtype=jnp.uint32,
        )
        eff_use_dropout: Any = False
        if not skip_hk_rng:
            hk.maybe_next_rng_key()
    else:
        if _is_noop_safe_key(safe_subkey):
            return False, None
        if not skip_hk_rng:
            hk.maybe_next_rng_key()
        root_key = safe_subkey.get()
        rng_keys, _ = metal_ops.pack_template_rng_keys(
            root_key, num_blocks=int(num_layers), use_dropout=use_dropout
        )
        eff_use_dropout = use_dropout

    backend = get_metal_af2_backend()
    out_act = backend.template_stack(
        act,
        tmpl_ctx.padding_mask_2d,
        slabs.tmpl_bf16,
        slabs.tmpl_f32,
        rng_keys,
        eff_use_dropout,
        num_blocks=int(num_layers),
        dropout_rate=tmpl_dr,
        eps=1e-5,
        apply_output_ln=True,
        consume_once=True,
    )
    if out_act is None:
        return False, None
    _bump_dispatch("template_stack")
    raise _MetalTemplateDone(out_act)


def _install_metal_layer_stack_hook() -> bool:
    """Install single idempotent ``layer_stack.layer_stack`` proxy for Metal trunk & template."""
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import layer_stack, modules, modules_multimer

    orig_ls_fn = layer_stack.layer_stack
    if not getattr(orig_ls_fn, "_fbc_metal_ariax_ls_patched", False):
        def _metal_layer_stack_proxy(num_layers: int, with_state: bool = False, unroll: int = 1, name=None, **kwargs):
            def _iterate(f):
                fallback_runner = orig_ls_fn(
                    num_layers, with_state=with_state, unroll=unroll, name=name, **kwargs
                )(f)

                @functools.wraps(f)
                def _wrapped(*stack_args):
                    from . import ariax_formers_bridge

                    if (
                        ariax_formers_bridge.is_metal_ariax_active()
                        and not with_state
                        and _CTX_METAL_TRACE.get() is not None
                    ):
                        if _CTX_METAL_TMPL.get() is not None:
                            ok_t, out_t = _maybe_run_metal_template_from_layer_stack(
                                num_layers, stack_args
                            )
                            if ok_t:
                                return out_t
                        if _CTX_METAL_EMBED.get() is not None:
                            ok_e, out_e = _maybe_run_metal_evo_from_layer_stack(
                                num_layers, f, stack_args
                            )
                            if ok_e:
                                return out_e
                    return fallback_runner(*stack_args)

                return _wrapped

            return _iterate

        _metal_layer_stack_proxy._fbc_metal_ariax_ls_patched = True  # type: ignore[attr-defined]
        layer_stack.layer_stack = _metal_layer_stack_proxy

    for mod, is_mm in ((modules, False), (modules_multimer, True)):
        cls = getattr(mod, "EmbeddingsAndEvoformer", None)
        if cls is None or getattr(cls, "_fbc_metal_ariax_embed_patched", False):
            continue
        orig_unbound = getattr(cls.__call__, "__wrapped__", cls.__call__)

        def _make_embed_wrap(orig_fn, mm_flag: bool):
            def _wrapped_embed(self, batch, *args, **kwargs):
                tok = _CTX_METAL_EMBED.set(
                    _MetalEmbedCtx(evo_self=self, batch=batch, is_multimer=mm_flag)
                )
                try:
                    return orig_fn(self, batch, *args, **kwargs)
                finally:
                    _CTX_METAL_EMBED.reset(tok)

            return _wrapped_embed

        cls.__call__ = hk_module.wrap_method(
            "__call__", _make_embed_wrap(orig_unbound, is_mm), lambda c=cls: c
        )
        cls._fbc_metal_ariax_embed_patched = True

    ste_cls = getattr(modules_multimer, "SingleTemplateEmbedding", None)
    if ste_cls is not None and not getattr(ste_cls, "_fbc_metal_ariax_tmpl_patched", False):
        orig_ste_unbound = getattr(ste_cls.__call__, "__wrapped__", ste_cls.__call__)

        def _wrapped_ste(
            self,
            query_embedding,
            template_batch,
            padding_mask_2d,
            multichain_mask_2d,
            use_dropout,
            safe_key,
        ):
            tok = _CTX_METAL_TMPL.set(
                _MetalTemplateCtx(
                    tmpl_self=self,
                    padding_mask_2d=padding_mask_2d,
                    use_dropout=use_dropout,
                )
            )
            try:
                return orig_ste_unbound(
                    self,
                    query_embedding,
                    template_batch,
                    padding_mask_2d,
                    multichain_mask_2d,
                    use_dropout,
                    safe_key,
                )
            except _MetalTemplateDone as done:
                return done.act
            finally:
                _CTX_METAL_TMPL.reset(tok)

        ste_cls.__call__ = hk_module.wrap_method("__call__", _wrapped_ste, lambda c=ste_cls: c)
        ste_cls._fbc_metal_ariax_tmpl_patched = True

    return True


def _install_metal_flash_ipa_hooks() -> bool:
    """Wire exact IEEE-FP32 native Metal Flash-IPA into monomer & multimer IPA."""
    import haiku as hk
    from haiku._src import module as hk_module
    import jax
    import jax.numpy as jnp
    import numpy as np
    from colabdesign.af.alphafold.model import common_modules, folding, folding_multimer, geometry
    from ariax_formers.metal import get_metal_af2_backend

    backend = get_metal_af2_backend()
    if not backend.is_eligible("structure_module"):
        return False

    # 1. Multimer InvariantPointAttention
    fm_ipa = folding_multimer.InvariantPointAttention
    if not getattr(fm_ipa, "_fbc_metal_flash_ipa_patched", False):
        orig_fm = getattr(fm_ipa.__call__, "__wrapped__", fm_ipa.__call__)

        def _metal_multi_ipa(
            self,
            inputs_1d,
            inputs_2d,
            mask,
            rigid,
            attention_2d_bias=None,
            only_attention_2d_bias: bool = False,
        ):
            from . import af2_graph_patches, ariax_formers_bridge

            if (
                only_attention_2d_bias
                or hk.running_init()
                or not ariax_formers_bridge.is_metal_ariax_active()
                or not backend.is_eligible("structure_module")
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

            num_head = int(self.config.num_head)
            num_point_qk = int(self.config.num_point_qk)
            num_point_v = int(self.config.num_point_v)
            num_scalar_qk = int(self.config.num_scalar_qk)
            num_scalar_v = int(self.config.num_scalar_v)
            num_res, c_in = int(inputs_1d.shape[0]), int(inputs_1d.shape[1])

            point_variance = max(num_point_qk, 1) * 9.0 / 2.0
            w_c = float(np.sqrt(1.0 / point_variance))
            w_l = float(np.sqrt(1.0 / 3.0))
            scalar_weights = float(np.sqrt(1.0 / max(num_scalar_qk, 1)))

            raw_point_weights = hk.get_parameter(
                "trainable_point_weights",
                shape=[num_head],
                init=hk.initializers.Constant(np.log(np.exp(1.0) - 1.0)),
            )
            pw = jnp.logaddexp(raw_point_weights, jnp.zeros_like(raw_point_weights))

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

            # Fused q/k/v point projections (3 -> 1 GEMM + single rigid.apply_to_point)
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
            q_pt_vec = jnp.stack(
                [qkv_glob.x[:, :, :p_qk], qkv_glob.y[:, :, :p_qk], qkv_glob.z[:, :, :p_qk]],
                axis=-1,
            )
            k_pt_vec = jnp.stack(
                [
                    qkv_glob.x[:, :, p_qk : 2 * p_qk],
                    qkv_glob.y[:, :, p_qk : 2 * p_qk],
                    qkv_glob.z[:, :, p_qk : 2 * p_qk],
                ],
                axis=-1,
            )
            v_pt_vec = jnp.stack(
                [qkv_glob.x[:, :, 2 * p_qk :], qkv_glob.y[:, :, 2 * p_qk :], qkv_glob.z[:, :, 2 * p_qk :]],
                axis=-1,
            )

            # Fused q/k/v scalar projections (3 -> 1 GEMM)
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
            s_all = jnp.matmul(inputs_1d, w_s_all)
            q_scalar = s_all[:, :s_qk].reshape((num_res, num_head, num_scalar_qk)) * scalar_weights
            k_scalar = s_all[:, s_qk : 2 * s_qk].reshape((num_res, num_head, num_scalar_qk))
            v_scalar = s_all[:, 2 * s_qk :].reshape((num_res, num_head, num_scalar_v))

            if attention_2d_bias is None:
                attention_2d_bias = af2_graph_patches._CTX_IPA_2D_BIAS.get()
            if attention_2d_bias is None:
                attention_2d_bias = common_modules.Linear(num_head, name="attention_2d")(inputs_2d)

            mask_2d = mask * jnp.swapaxes(mask, -1, -2)
            ipa_res = backend.structure_module(
                q_scalar,
                k_scalar,
                v_scalar,
                q_pt_vec,
                k_pt_vec,
                v_pt_vec,
                inputs_2d,
                attention_2d_bias,
                mask_2d,
                pw,
                w_c=w_c,
                w_l=w_l,
            )
            if ipa_res is None:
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
            result_scalar, res_pt, result_2d = ipa_res
            _bump_dispatch("flash_ipa_multimer")
            flat_shape = [num_res, -1]
            result_point_global = geometry.Vec3Array(
                res_pt[..., 0].reshape(flat_shape),
                res_pt[..., 1].reshape(flat_shape),
                res_pt[..., 2].reshape(flat_shape),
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
                self.config.num_channel, initializer=final_init, name="output_projection"
            )(final_act)

        fm_ipa.__call__ = hk_module.wrap_method("__call__", _metal_multi_ipa, lambda c=fm_ipa: c)
        fm_ipa._fbc_metal_flash_ipa_patched = True

    # 2. Monomer/pTM InvariantPointAttention
    f_ipa = folding.InvariantPointAttention
    if not getattr(f_ipa, "_fbc_metal_flash_ipa_patched", False):
        orig_f = getattr(f_ipa.__call__, "__wrapped__", f_ipa.__call__)

        def _metal_mono_ipa(
            self,
            inputs_1d,
            inputs_2d,
            mask,
            affine,
            attention_2d_bias=None,
            only_attention_2d_bias: bool = False,
        ):
            from . import af2_graph_patches, ariax_formers_bridge

            if (
                only_attention_2d_bias
                or hk.running_init()
                or not ariax_formers_bridge.is_metal_ariax_active()
                or not backend.is_eligible("structure_module")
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

            # Match monomer folding.py exact scaling: per-term sqrt(1/3), w_l=1.0 so -1e5 mask stays unscaled.
            w_s = float(np.sqrt(1.0 / (3.0 * max(num_scalar_qk, 1))))
            w_c = float(np.sqrt(1.0 / (3.0 * max(num_point_qk, 1) * 9.0 / 2.0)))
            w_b = float(np.sqrt(1.0 / 3.0))
            trainable_point_weights = jax.nn.softplus(
                hk.get_parameter(
                    "trainable_point_weights",
                    shape=[num_head],
                    init=hk.initializers.Constant(np.log(np.exp(1.0) - 1.0)),
                )
            )
            if attention_2d_bias is None:
                attention_2d_bias = af2_graph_patches._CTX_IPA_2D_BIAS.get()
            if attention_2d_bias is None:
                scaled_bias = common_modules.Linear(num_head, name="attention_2d")(inputs_2d) * w_b
            elif tuple(attention_2d_bias.shape) == (num_head, num_res, num_res):
                # Hoisted monomer bias from af2_graph_patches is [H, N, N] and already scaled by w_b.
                scaled_bias = jnp.transpose(attention_2d_bias, (1, 2, 0))
            else:
                scaled_bias = attention_2d_bias * w_b

            mask_2d = mask * jnp.swapaxes(mask, -1, -2)
            q_pt_vec = jnp.stack(q_point, axis=-1)
            k_pt_vec = jnp.stack(k_point, axis=-1)
            v_pt_vec = jnp.stack(v_point, axis=-1)
            ipa_res = backend.structure_module(
                q_scalar * w_s,
                k_scalar,
                v_scalar,
                q_pt_vec,
                k_pt_vec,
                v_pt_vec,
                inputs_2d,
                scaled_bias,
                mask_2d,
                trainable_point_weights,
                w_c=w_c,
                w_l=1.0,
            )
            if ipa_res is None:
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
            result_scalar, res_pt, result_2d = ipa_res
            _bump_dispatch("flash_ipa_monomer")
            result_scalar_flat = jnp.reshape(result_scalar, [num_res, num_head * num_scalar_v])
            result_point_global = [
                jnp.reshape(res_pt[..., i], [num_res, num_head * num_point_v]) for i in range(3)
            ]
            result_point_local = affine.invert_point(result_point_global, extra_dims=1)
            point_norm = jnp.sqrt(
                self._dist_epsilon
                + jnp.square(result_point_local[0])
                + jnp.square(result_point_local[1])
                + jnp.square(result_point_local[2])
            )
            result_2d_flat = jnp.reshape(result_2d, [num_res, num_head * int(inputs_2d.shape[-1])])
            final_act = jnp.concatenate(
                [result_scalar_flat, *result_point_local, point_norm, result_2d_flat], axis=-1
            )
            final_init = "zeros" if self._zero_initialize_last else "linear"
            return common_modules.Linear(
                num_output, initializer=final_init, name="output_projection"
            )(final_act)

        f_ipa.__call__ = hk_module.wrap_method("__call__", _metal_mono_ipa, lambda c=f_ipa: c)
        f_ipa._fbc_metal_flash_ipa_patched = True

    return True


def _wrap_metal_runner_nested_jit(runner: Any) -> None:
    """Bypass nested ``runner.apply`` / ``runner.apply_fn`` JIT caches inside a Metal slab trace.

    ColabDesign's ``RunModel`` wraps both ``apply`` and ``apply_fn`` in ``jax.jit``.
    When an outer ``_SlabAwareJitWrapper`` (e.g. ``prev_fn``, ``grad_fn``, ``val_scan``,
    or ``metal_batched_design``) passes ``MetalModelSlabs`` as traced inputs and binds
    them via ``_CTX_METAL_TRACE``, calling a nested ``jax.jit`` would cache the outer
    ``DynamicJaxprTracer`` inside the inner JIT's ``consts`` and raise
    ``UnexpectedTracerError`` on the next outer trace. Unwrapping ``__wrapped__`` while
    ``_CTX_METAL_TRACE`` is active keeps standalone calls JITted while giving outer
    wrappers a single flat, leak-free XLA trace.
    """
    if runner is None:
        return
    for attr in ("apply_fn", "apply"):
        orig = getattr(runner, attr, None)
        if not callable(orig) or getattr(orig, "_fbc_metal_nested_unwrap", False):
            continue
        raw = getattr(orig, "__wrapped__", None)
        if not callable(raw):
            continue

        def _make_bypass(orig_fn, raw_fn):
            @functools.wraps(orig_fn)
            def _bypass(*args, **kwargs):
                if _CTX_METAL_TRACE.get() is not None:
                    return raw_fn(*args, **kwargs)
                return orig_fn(*args, **kwargs)

            _bypass._fbc_metal_nested_unwrap = True  # type: ignore[attr-defined]
            return _bypass

        setattr(runner, attr, _make_bypass(orig, raw))


def _install_metal_get_model_hook() -> bool:
    """Wrap ``mk_af_model._get_model`` so ``fn`` and ``grad_fn`` inject Metal slabs."""
    from colabdesign.af import model as af_model_mod

    orig_gm = af_model_mod.mk_af_model._get_model
    if getattr(orig_gm, "_fbc_metal_ariax_gm_patched", False):
        return True

    def _get_model_with_metal_slabs(self, cfg, callback=None):
        res = orig_gm(self, cfg, callback=callback)
        from . import ariax_formers_bridge

        if not ariax_formers_bridge.is_metal_ariax_active() or not isinstance(res, dict):
            return res
        runner = res.get("runner")
        _wrap_metal_runner_nested_jit(runner)
        eff_cfg = getattr(runner, "config", cfg) if runner is not None else cfg
        for key, stopped in (("grad_fn", False), ("fn", True)):
            fn = res.get(key)
            if fn is None or getattr(fn, "_fbc_slab_aware_jit", False):
                continue
            raw_fn = getattr(fn, "__wrapped__", fn)
            res[key] = ariax_formers_bridge.wrap_af2_jitted_callable(
                raw_fn,
                cfg=eff_cfg,
                stopped_recycle=stopped,
            )
        return res

    _get_model_with_metal_slabs._fbc_metal_ariax_gm_patched = True  # type: ignore[attr-defined]
    if getattr(orig_gm, "_fbc_prev_fn_patched", False):
        _get_model_with_metal_slabs._fbc_prev_fn_patched = True  # type: ignore[attr-defined]
    af_model_mod.mk_af_model._get_model = _get_model_with_metal_slabs
    return True


def install_metal_ariax_hooks(*, caps: int) -> dict[str, Any]:
    """Install all native Metal full-trunk hooks via public ``ariax_formers.metal`` API (idempotent)."""
    global _HOOKS_INSTALLED, _INSTALLED_OPS
    from ariax_formers.metal import get_metal_af2_backend, metal_ops

    if _HOOKS_INSTALLED:
        return {"active": True, "ops": _INSTALLED_OPS}

    backend = get_metal_af2_backend()
    if not backend.is_eligible("evo_trunk", caps=caps):
        return {"active": False, "reason": f"metal_trunk_disabled_caps_0x{int(caps):x}"}

    from . import ariax_formers_bridge

    ariax_formers_bridge.unpatch_colabdesign_plugin_if_active()

    ops: list[str] = []
    if _install_metal_get_model_hook():
        ops.append("metal_slab_injector")
    if _install_metal_layer_stack_hook():
        if backend.is_eligible("evo_trunk", caps=caps, require_grad=True):
            ops.append("evo_trunk_grad_m8")
            ops.append("extra_msa_pair_only")
        else:
            ops.append("evo_trunk_t0")
        if backend.is_eligible("template_stack", caps=caps):
            ops.append("template_stack_m7")
    if _install_metal_flash_ipa_hooks():
        ops.append("flash_ipa_fp32")

    hw = backend.describe_hardware(probe_device=True)
    caps_v2 = int(hw.get("caps_v2") or metal_ops.metal_plugin_capabilities_v2())
    if caps_v2 & metal_ops.CAP_M7_LOWERCACHE:
        if metal_ops.enable_metal_jax_persistent_cache():
            ops.append("lowercache_m7")
    if caps_v2 & metal_ops.CAP_M8_POOL_RNG:
        ops.append("pool_rng_m8")

    _HOOKS_INSTALLED = True
    _INSTALLED_OPS = tuple(ops)
    return {
        "active": True,
        "ops": _INSTALLED_OPS,
        "caps_v1": hex(int(caps)),
        "caps_v2": hex(caps_v2),
    }
