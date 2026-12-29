# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Opt-in selective Evoformer rematerialization for FreeBindCraft on CUDA.

Defaults strictly to stock ``full`` rematerialization
(``FREEBINDCRAFT_CUDA_REMAT_POLICY=full``) — NEVER enables uncalibrated selective
curves as defaults!

Supported opt-in modes (via ``FREEBINDCRAFT_CUDA_REMAT_POLICY``):
  - ``full`` (default): stock whole-block ``hk.remat(EvoformerIteration)`` with
    zero overhead and untouched stock behavior.
  - ``save_cueq_attn`` (alias ``split_save_cueq_attn``): ``hk.remat`` with
    ``cuda_save_cueq_attn_policy`` saving forward triangle-attention primitive outputs
    (``O + LSE``) while still recomputing QKV projections; supports tail-block
    placement via ``FREEBINDCRAFT_CUDA_REMAT_TAIL_BLOCKS=M``.
  - ``split`` (alias ``adaptive``): first ``count - M`` blocks full ``hk.remat``
    and last ``M`` blocks un-rematted over the exact same ``(count, ...)`` parameter
    stack (``M=0`` unless explicitly set via ``FREEBINDCRAFT_CUDA_REMAT_TAIL_BLOCKS``).
  - ``submod`` (alias ``submodule``): un-rematted outer ``EvoformerIteration`` on the
    last ``M`` blocks (all blocks if ``M`` unset) with inner ``hk.remat`` on 5 heavy
    submodules (``outer_product_mean``, ``msa_transition``,
    ``triangle_multiplication_outgoing``, ``triangle_multiplication_incoming``,
    ``pair_transition``).
  - ``nested_submod``: giant-N / 16-24 GB OOM escape hatch keeping outer
    ``hk.remat(EvoformerIteration)`` AND wrapping 6 heavy pair/MSA submodules in
    inner ``hk.remat``.
  - ``auto``: conservatively resolves directly to stock ``full``.

All selective/split/nested policies are strictly DISABLED when ``use_remat=False``
(e.g. ``stop_gradient`` recycles) or ``validation_mode=True`` / ``fbc_val_only=True``.

Wired via clean, idempotent, reversible runtime monkeypatches on ColabDesign's
``layer_stack`` and Evoformer modules without touching site-packages. Zero heavy
top-level imports so policy signatures can be resolved before JAX loads.
"""
from __future__ import annotations

from collections.abc import Mapping
import contextlib
import contextvars
import functools
import inspect
import os
import sys
from typing import Any, Callable, Optional
import warnings

ENV_REMAT_POLICY = "FREEBINDCRAFT_CUDA_REMAT_POLICY"
ENV_REMAT_TAIL_BLOCKS = "FREEBINDCRAFT_CUDA_REMAT_TAIL_BLOCKS"

CUDA_TRI_ATTN_CHECKPOINT_NAME = "cuda_tri_attn_out"

VALID_REMAT_MODES: frozenset[str] = frozenset({
    "full",
    "save_cueq_attn",
    "split",
    "submod",
    "nested_submod",
    "auto",
})

_MODE_ALIASES: dict[str, str] = {
    "full": "full",
    "stock": "full",
    "save_cueq_attn": "save_cueq_attn",
    "split_save_cueq_attn": "save_cueq_attn",
    "split": "split",
    "adaptive": "split",
    "submod": "submod",
    "submodule": "submod",
    "nested_submod": "nested_submod",
    "auto": "auto",
}

_SUBMOD_WRAP_NAMES: frozenset[str] = frozenset({
    "outer_product_mean",
    "msa_transition",
    "triangle_multiplication_outgoing",
    "triangle_multiplication_incoming",
    "pair_transition",
})

_NESTED_SUBMOD_WRAP_NAMES: frozenset[str] = frozenset({
    "outer_product_mean",
    "triangle_multiplication_outgoing",
    "triangle_multiplication_incoming",
    "triangle_attention_starting_node",
    "triangle_attention_ending_node",
    "pair_transition",
})

_FALSE_VALUES: frozenset[str] = frozenset({"0", "false", "f", "no", "n", "off"})

_INNER_REMAT_CTX: contextvars.ContextVar[Optional[str]] = contextvars.ContextVar(
    "_fbc_cuda_inner_remat_mode", default=None
)
_TRI_ATTN_TAG_CTX: contextvars.ContextVar[Optional[bool]] = contextvars.ContextVar(
    "_fbc_cuda_tri_attn_tag", default=None
)
_IN_TRI_ATTN_SCOPE: contextvars.ContextVar[bool] = contextvars.ContextVar(
    "_fbc_cuda_in_tri_attn_scope", default=False
)
_TRI_ATTN_TAGGED_FLAG: contextvars.ContextVar[Optional[list[bool]]] = contextvars.ContextVar(
    "_fbc_cuda_tri_attn_tagged_flag", default=None
)
_IN_EXTRA_MSA_CTX: contextvars.ContextVar[bool] = contextvars.ContextVar(
    "_fbc_cuda_remat_in_extra_msa", default=False
)
_EVOFORMER_STACK_SCOPE: contextvars.ContextVar[Optional[tuple[Any, int]]] = contextvars.ContextVar(
    "_fbc_cuda_evoformer_stack_scope", default=None
)

_AF2_REMAT_PATCH_INSTALLED: bool = False
_ORIG_LAYER_STACK: Any = None


def _gc_get(global_config: Any, key: str, default: Any = None) -> Any:
    if global_config is None:
        return default
    if isinstance(global_config, Mapping) or hasattr(global_config, "get"):
        try:
            return global_config.get(key, default)
        except Exception:
            pass
    return getattr(global_config, key, default)


def _is_validation_gc(global_config: Any) -> bool:
    return bool(
        _gc_get(global_config, "fbc_val_only", False)
        or _gc_get(global_config, "validation_mode", False)
    )


def _fast_kernels_env_enabled(environ: Mapping[str, str] | None = None) -> bool:
    env = os.environ if environ is None else environ
    return str(env.get("FREEBINDCRAFT_CUDA_FAST_KERNELS", "1")).strip().lower() not in _FALSE_VALUES


def _is_cuda_backend() -> bool:
    try:
        from . import cuda_utils
        return bool(cuda_utils._is_cuda_backend())
    except Exception:
        return False


def canonicalize_remat_mode(
    raw: Optional[str],
    *,
    default: str = "full",
    warn: bool = True,
) -> str:
    """Normalize a CUDA remat mode string to ``VALID_REMAT_MODES`` (invalid warns -> ``'full'``)."""
    if raw is None or not str(raw).strip():
        return default
    key = str(raw).strip().lower()
    if key in _MODE_ALIASES:
        return _MODE_ALIASES[key]
    if warn:
        warnings.warn(
            f"Unknown {ENV_REMAT_POLICY}={raw!r}; falling back to stock 'full' rematerialization.",
            RuntimeWarning,
        )
    return "full"


def _parse_tail_blocks_override(
    count: int | None,
    tail_blocks_override: Optional[int] = None,
    *,
    environ: Mapping[str, str] | None = None,
    warn: bool = True,
) -> Optional[int]:
    if tail_blocks_override is not None:
        val = int(tail_blocks_override)
        return max(0, min(int(count), val)) if count is not None else max(0, val)
    env = os.environ if environ is None else environ
    raw = str(env.get(ENV_REMAT_TAIL_BLOCKS, "") or "").strip()
    if not raw:
        return None
    try:
        val = int(raw)
        return max(0, min(int(count), val)) if count is not None else max(0, val)
    except ValueError:
        if warn:
            warnings.warn(
                f"Invalid integer {ENV_REMAT_TAIL_BLOCKS}={raw!r}; ignoring override.",
                RuntimeWarning,
            )
        return None


def _resolve_mode_and_tail_override(
    *,
    use_remat: bool,
    fast_kernels: bool,
    validation_mode: bool,
    global_config: Any,
    mode_override: Optional[str],
    tail_blocks_override: Optional[int],
    environ: Mapping[str, str] | None = None,
    is_cuda: Optional[bool] = None,
    warn: bool = True,
) -> tuple[str, Optional[int]]:
    if not use_remat:
        return "none", tail_blocks_override
    if validation_mode or _is_validation_gc(global_config):
        return "full", tail_blocks_override
    if not fast_kernels or not _fast_kernels_env_enabled(environ):
        return "full", tail_blocks_override

    if mode_override is not None:
        mode = canonicalize_remat_mode(mode_override, default="full", warn=warn)
    else:
        cuda_ok = _is_cuda_backend() if is_cuda is None else bool(is_cuda)
        if not cuda_ok:
            return "full", tail_blocks_override
        raw = _gc_get(global_config, "cuda_remat_policy", None)
        if raw is None or not str(raw).strip():
            raw = _gc_get(global_config, "cuda_remat_mode", None)
        if raw is None or not str(raw).strip():
            env = os.environ if environ is None else environ
            raw = env.get(ENV_REMAT_POLICY, "")
        mode = canonicalize_remat_mode(raw, default="full", warn=warn)

    if mode == "auto":
        return "full", 0 if tail_blocks_override is None else tail_blocks_override
    return mode, tail_blocks_override


def resolve_remat_mode(
    *,
    use_remat: bool = True,
    fast_kernels: bool = True,
    validation_mode: bool = False,
    global_config: Any = None,
    mode_override: Optional[str] = None,
    environ: Mapping[str, str] | None = None,
    is_cuda: Optional[bool] = None,
) -> str:
    """Resolve effective Evoformer remat mode into ``{'none','full','save_cueq_attn','split','submod','nested_submod'}``."""
    mode, _ = _resolve_mode_and_tail_override(
        use_remat=use_remat,
        fast_kernels=fast_kernels,
        validation_mode=validation_mode,
        global_config=global_config,
        mode_override=mode_override,
        tail_blocks_override=None,
        environ=environ,
        is_cuda=is_cuda,
    )
    return mode


def recommended_tail_blocks(
    n_res: int,
    count: int,
    *,
    mode: str = "save_cueq_attn",
    tail_blocks_override: Optional[int] = None,
    environ: Mapping[str, str] | None = None,
) -> int:
    """Select trailing Evoformer block count ``M`` in ``[0, count]`` for split/tail policies."""
    del n_res
    total_blocks = int(count)
    if total_blocks <= 0:
        return 0
    if str(mode).strip().lower() == "none":
        return total_blocks
    canon = canonicalize_remat_mode(mode, default="full")
    if canon in ("full", "nested_submod", "auto"):
        return 0

    explicit = _parse_tail_blocks_override(total_blocks, tail_blocks_override, environ=environ)
    if explicit is not None:
        return explicit

    if canon in ("save_cueq_attn", "submod"):
        return total_blocks
    return 0


def describe_remat_policy(
    n_res: int,
    count: int = 48,
    *,
    use_remat: bool = True,
    fast_kernels: bool = True,
    validation_mode: bool = False,
    global_config: Any = None,
    mode_override: Optional[str] = None,
    tail_blocks_override: Optional[int] = None,
    environ: Mapping[str, str] | None = None,
    is_cuda: Optional[bool] = None,
) -> dict[str, Any]:
    """Return a structured summary of the resolved CUDA Evoformer remat policy."""
    mode, eff_tail_override = _resolve_mode_and_tail_override(
        use_remat=use_remat,
        fast_kernels=fast_kernels,
        validation_mode=validation_mode,
        global_config=global_config,
        mode_override=mode_override,
        tail_blocks_override=tail_blocks_override,
        environ=environ,
        is_cuda=is_cuda,
    )
    if mode == "none":
        tail_blocks = int(count)
        rematted_blocks = 0
    elif mode in ("full", "nested_submod"):
        tail_blocks = 0
        rematted_blocks = int(count)
    else:
        tail_blocks = recommended_tail_blocks(
            n_res,
            count,
            mode=mode,
            tail_blocks_override=eff_tail_override,
            environ=environ,
        )
        rematted_blocks = max(0, int(count) - tail_blocks)

    return {
        "mode": mode,
        "count": int(count),
        "rematted_blocks": rematted_blocks,
        "tail_blocks": tail_blocks,
        "submod_remat": (mode == "submod" and tail_blocks > 0),
        "nested_submod_remat": (mode == "nested_submod"),
        "save_cueq_attn": (mode == "save_cueq_attn" and tail_blocks > 0),
        "validation_mode": bool(validation_mode or _is_validation_gc(global_config)),
    }


def resolve_remat_policy_signature(
    *,
    is_cuda: bool,
    validation_mode: bool = False,
    environ: Mapping[str, str] | None = None,
) -> tuple[str, Optional[int]]:
    """Return canonical hashable signature ``(mode, tail_blocks_override)`` for compile keys.

    Pure-stdlib only (zero JAX/Haiku imports). Validation and non-CUDA always return
    ``('full', None)``.
    """
    env = os.environ if environ is None else environ
    if not is_cuda or validation_mode or not _fast_kernels_env_enabled(env):
        return ("full", None)
    raw = str(env.get(ENV_REMAT_POLICY, "") or "").strip()
    mode = canonicalize_remat_mode(raw, default="full", warn=False)
    if mode in ("auto", "full", "nested_submod"):
        return ("full" if mode == "auto" else mode, None)
    tail = _parse_tail_blocks_override(None, None, environ=env, warn=False)
    return (mode, tail)


def _is_cueq_tri_attn_fwd_name(raw_name: Any) -> bool:
    """Return True if a primitive/FFI/Pallas target name is a cuEq/CUDA tri-attn fwd kernel."""
    name = str(raw_name or "").strip().lower()
    if not name or "_bwd" in name or "backward" in name:
        return False
    is_fwd = ("_fwd" in name) or ("forward" in name)
    if "triangle_attention_fwd" in name or "tri_attn_fwd" in name:
        return True
    if name.startswith("fbc_cuda_tri_") and is_fwd:
        return True
    if is_fwd and ("triangle_attention" in name or "tri_attn" in name):
        if any(tok in name for tok in ("cueq", "cuex", "cue_")):
            return True
    return False


def cuda_save_cueq_attn_policy(prim, *avals, **params) -> bool:
    """JAX 0.11.2 remat policy saving forward triangle-attention outputs (``O + LSE``).

    Matches the forward primitive directly (``triangle_attention_fwd``, ``ffi_call`` /
    ``custom_call`` target name, ``pallas_call`` kernel name) so backward ``remat2``
    does not replay forward attention while still recomputing QKV projections.
    Also accepts ``checkpoint_name(..., 'cuda_tri_attn_out')`` for SM90 cuDNN,
    fallback attention paths, and CPU tests.
    """
    del avals
    pname = str(getattr(prim, "name", "") or "")
    pname_l = pname.lower()

    if _is_cueq_tri_attn_fwd_name(pname_l):
        return True

    if pname_l in ("ffi_call", "custom_call", "xla_custom_call"):
        target = (
            params.get("target_name")
            or params.get("call_target_name")
            or params.get("name")
            or ""
        )
        if _is_cueq_tri_attn_fwd_name(target):
            return True

    if pname_l == "pallas_call":
        kname = params.get("name", "")
        if _is_cueq_tri_attn_fwd_name(kname):
            return True

    if pname == "name" and params.get("name", "") == CUDA_TRI_ATTN_CHECKPOINT_NAME:
        return True

    return False


cuda_save_cueq_attn_policy.__name__ = "cuda_save_cueq_attn_policy"


@contextlib.contextmanager
def inner_remat_context(mode: str):
    """Scoped override informing ``EvoformerIteration`` which inner remat mode is active."""
    norm = str(mode or "none").strip().lower()
    if norm not in ("none", "submod", "nested_submod"):
        norm = "none"
    token = _INNER_REMAT_CTX.set(norm)
    try:
        yield
    finally:
        _INNER_REMAT_CTX.reset(token)


@contextlib.contextmanager
def tri_attn_tag_context(enabled: bool):
    """Scoped toggle enabling ``cuda_tri_attn_out`` fallback checkpoint tagging."""
    token = _TRI_ATTN_TAG_CTX.set(bool(enabled))
    try:
        yield
    finally:
        _TRI_ATTN_TAG_CTX.reset(token)


@contextlib.contextmanager
def tri_attn_checkpoint_scope(global_config: Any = None):
    """Mark entry into ``TriangleAttention`` so Attention can tag its output when enabled."""
    if not should_tag_tri_attn_out(global_config):
        yield
        return
    token = _IN_TRI_ATTN_SCOPE.set(True)
    flag_tok = _TRI_ATTN_TAGGED_FLAG.set([False])
    try:
        yield
    finally:
        _TRI_ATTN_TAGGED_FLAG.reset(flag_tok)
        _IN_TRI_ATTN_SCOPE.reset(token)


def mark_tri_attn_checkpoint_tagged() -> None:
    """Record that the inner attention kernel already handled ``save_cueq_attn`` checkpointing."""
    flag = _TRI_ATTN_TAGGED_FLAG.get()
    if flag is not None:
        flag[0] = True


def is_tri_attn_checkpoint_tagged() -> bool:
    flag = _TRI_ATTN_TAGGED_FLAG.get()
    return bool(flag is not None and flag[0])


def active_inner_remat_mode(global_config: Any = None) -> str:
    """Return ``'none'``, ``'submod'``, or ``'nested_submod'`` for ``EvoformerIteration``."""
    if _IN_EXTRA_MSA_CTX.get():
        return "none"
    if global_config is not None:
        if not bool(_gc_get(global_config, "use_remat", False)):
            return "none"
        if _is_validation_gc(global_config):
            return "none"
    override = _INNER_REMAT_CTX.get()
    if override is not None:
        return override
    if global_config is None:
        return "none"
    mode = resolve_remat_mode(
        use_remat=bool(_gc_get(global_config, "use_remat", False)),
        fast_kernels=bool(_gc_get(global_config, "fast_kernels", True)),
        validation_mode=_is_validation_gc(global_config),
        global_config=global_config,
    )
    return mode if mode in ("submod", "nested_submod") else "none"


def should_remat_submodule(submod_name: str, inner_remat_mode: str) -> bool:
    """Return True if ``submod_name`` should be wrapped in inner ``hk.remat``."""
    if inner_remat_mode == "submod":
        return submod_name in _SUBMOD_WRAP_NAMES
    if inner_remat_mode == "nested_submod":
        return submod_name in _NESTED_SUBMOD_WRAP_NAMES
    return False


def should_tag_tri_attn_out(global_config: Any = None) -> bool:
    """Return True when ``save_cueq_attn`` fallback tagging is allowed in this pass."""
    if global_config is not None:
        if not bool(_gc_get(global_config, "use_remat", False)):
            return False
        if _is_validation_gc(global_config):
            return False
    override = _TRI_ATTN_TAG_CTX.get()
    if override is not None:
        return bool(override)
    if global_config is None:
        return False
    mode = resolve_remat_mode(
        use_remat=bool(_gc_get(global_config, "use_remat", False)),
        fast_kernels=bool(_gc_get(global_config, "fast_kernels", True)),
        validation_mode=_is_validation_gc(global_config),
        global_config=global_config,
    )
    return mode == "save_cueq_attn"


def should_tag_tri_attn_checkpoint(global_config: Any = None) -> bool:
    """Return True inside ``TriangleAttention`` when Attention should tag its output."""
    return _IN_TRI_ATTN_SCOPE.get() and should_tag_tri_attn_out(global_config)


def is_submod_remat_active(global_config: Any = None) -> bool:
    return active_inner_remat_mode(global_config) == "submod"


def is_nested_submod_remat_active(global_config: Any = None) -> bool:
    return active_inner_remat_mode(global_config) == "nested_submod"


def _effective_unroll(unroll: Any, length: int) -> Any:
    if isinstance(unroll, bool):
        return unroll
    if isinstance(unroll, int):
        return max(1, min(unroll, length))
    return unroll


def _build_split_layer_stack_cls():
    """Lazily construct ``_SplitLayerStackNoState`` inheriting ColabDesign's ``_LayerStack``."""
    import haiku as hk
    import jax
    import jax.numpy as jnp
    from colabdesign.af.alphafold.model import layer_stack as cd_ls

    class _SplitLayerStackNoState(cd_ls._LayerStack):
        """Two-stage no-state LayerStack sharing a single ``(count, ...)`` parameter stack.

        Preserves exact Haiku parameter keys (``__layer_stack_no_state``), ``(count, ...)``
        stacked shapes, global block indices, and ``hk.scan`` RNG carry across the split seam.
        """

        def __init__(
            self,
            f,
            count: int,
            tail_count: int,
            unroll: int = 1,
            head_wrapper: Optional[Callable] = None,
            tail_wrapper: Optional[Callable] = None,
            head_context: Optional[Callable[[], contextlib.AbstractContextManager]] = None,
            tail_context: Optional[Callable[[], contextlib.AbstractContextManager]] = None,
            name: Optional[str] = None,
        ):
            super().__init__(
                count=count,
                unroll=unroll,
                name=name if name is not None else "__layer_stack_no_state",
            )
            cd_ls._check_no_varargs(f)
            self._f = f
            self._tail_count = max(0, min(int(count), int(tail_count)))
            self._head_wrapper = head_wrapper
            self._tail_wrapper = tail_wrapper
            self._head_context = head_context
            self._tail_context = tail_context

        @hk.transparent
        def _call_wrapped(self, args, y):
            del y
            ret = self._f(*args)
            if len(args) == 1:
                ret = (ret,)
            return ret, None

        def __call__(self, x, *args_ys):
            if hk.running_init():
                init_ctx = self._head_context() if self._head_context is not None else cd_ls.nullcontext()
                with init_ctx:
                    return super().__call__(x, *args_ys)

            count = self._count
            if count <= 0:
                return x, None

            head_count = count - self._tail_count
            tail_count = self._tail_count

            def _make_layer(wrapped_f):
                def layer(carry, scanned):
                    rng = carry.rng

                    def getter(next_getter, value, context):
                        trailing_dims = len(context.original_shape) + 1
                        assert value.shape[value.ndim - trailing_dims] == count, (
                            f"Attempting to use a parameter stack of size "
                            f"{value.shape[value.ndim - trailing_dims]} for a LayerStack of "
                            f"size {count}."
                        )
                        sliced_value = jax.lax.dynamic_index_in_dim(
                            value, scanned.i, axis=value.ndim - trailing_dims, keepdims=False
                        )
                        return next_getter(sliced_value)

                    with hk.experimental.custom_getter(getter):
                        if rng is None:
                            ret = wrapped_f(*carry.x)
                        else:
                            rng, rng_ = jax.random.split(rng)
                            with hk.with_rng(rng_):
                                ret = wrapped_f(*carry.x)
                    if len(carry.x) == 1:
                        ret = (ret,)
                    return cd_ls.LayerStackCarry(x=ret, rng=rng), None

                return layer

            carry = cd_ls.LayerStackCarry(x=x, rng=hk.maybe_next_rng_key())

            if head_count > 0:
                head_f = self._head_wrapper(self._f) if self._head_wrapper is not None else self._f
                scanned_head = cd_ls.LayerStackScanned(
                    i=jnp.arange(0, head_count, dtype=jnp.int32),
                    args_ys=None,
                )
                ctx = self._head_context() if self._head_context is not None else cd_ls.nullcontext()
                with ctx:
                    carry, _ = hk.scan(
                        _make_layer(head_f),
                        carry,
                        scanned_head,
                        length=head_count,
                        unroll=_effective_unroll(self._unroll, head_count),
                    )

            if tail_count > 0:
                tail_f = self._tail_wrapper(self._f) if self._tail_wrapper is not None else self._f
                scanned_tail = cd_ls.LayerStackScanned(
                    i=jnp.arange(head_count, count, dtype=jnp.int32),
                    args_ys=None,
                )
                ctx = self._tail_context() if self._tail_context is not None else cd_ls.nullcontext()
                with ctx:
                    carry, _ = hk.scan(
                        _make_layer(tail_f),
                        carry,
                        scanned_tail,
                        length=tail_count,
                        unroll=_effective_unroll(self._unroll, tail_count),
                    )

            return carry.x, None

    return _SplitLayerStackNoState


_SPLIT_LAYER_STACK_CLS: Any = None


def split_layer_stack(
    num_layers: int,
    tail_count: int,
    *,
    unroll: int = 1,
    head_wrapper: Optional[Callable] = None,
    tail_wrapper: Optional[Callable] = None,
    head_context: Optional[Callable[[], contextlib.AbstractContextManager]] = None,
    tail_context: Optional[Callable[[], contextlib.AbstractContextManager]] = None,
    name: Optional[str] = None,
):
    """No-state LayerStack running ``num_layers - tail_count`` head + ``tail_count`` tail layers."""
    global _SPLIT_LAYER_STACK_CLS
    from colabdesign.af.alphafold.model import layer_stack as cd_ls

    if _SPLIT_LAYER_STACK_CLS is None:
        _SPLIT_LAYER_STACK_CLS = _build_split_layer_stack_cls()
    cls = _SPLIT_LAYER_STACK_CLS

    def iterate(f):
        cd_ls._check_no_varargs(f)

        @functools.wraps(f)
        def wrapped(*args):
            ret = cls(
                f,
                count=num_layers,
                tail_count=tail_count,
                unroll=unroll,
                head_wrapper=head_wrapper,
                tail_wrapper=tail_wrapper,
                head_context=head_context,
                tail_context=tail_context,
                name=name,
            )(args, None)[0]
            if len(args) == 1:
                ret = ret[0]
            return ret

        return wrapped

    return iterate


def _stock_layer_stack(num_layers: int, *, unroll: int = 1, name: Optional[str] = None):
    from colabdesign.af.alphafold.model import layer_stack as cd_ls

    orig = _ORIG_LAYER_STACK if _ORIG_LAYER_STACK is not None else cd_ls.layer_stack
    return orig(num_layers, unroll=unroll, name=name)


def _execute_evoformer_stack_with_policy(
    raw_evoformer_fn: Callable,
    count: int,
    stack_arg: Any,
    *,
    n_res: int,
    mode: str,
    eff_tail_override: Optional[int],
    unroll: int = 1,
    name: Optional[str] = None,
):
    import haiku as hk

    if mode == "none":
        with inner_remat_context("none"), tri_attn_tag_context(False):
            return _stock_layer_stack(count, unroll=unroll, name=name)(raw_evoformer_fn)(stack_arg)

    if mode == "full":
        with inner_remat_context("none"), tri_attn_tag_context(False):
            return _stock_layer_stack(count, unroll=unroll, name=name)(
                hk.remat(raw_evoformer_fn)
            )(stack_arg)

    if mode == "nested_submod":
        with inner_remat_context("nested_submod"), tri_attn_tag_context(False):
            return _stock_layer_stack(count, unroll=unroll, name=name)(
                hk.remat(raw_evoformer_fn)
            )(stack_arg)

    if mode == "save_cueq_attn":
        m_tail = recommended_tail_blocks(
            n_res, count, mode="save_cueq_attn", tail_blocks_override=eff_tail_override,
        )
        tail_remat = functools.partial(hk.remat, policy=cuda_save_cueq_attn_policy)
        if m_tail <= 0:
            with inner_remat_context("none"), tri_attn_tag_context(False):
                return _stock_layer_stack(count, unroll=unroll, name=name)(
                    hk.remat(raw_evoformer_fn)
                )(stack_arg)
        if m_tail >= count:
            with inner_remat_context("none"), tri_attn_tag_context(True):
                return _stock_layer_stack(count, unroll=unroll, name=name)(
                    tail_remat(raw_evoformer_fn)
                )(stack_arg)

        @contextlib.contextmanager
        def _head_ctx():
            with inner_remat_context("none"), tri_attn_tag_context(False):
                yield

        @contextlib.contextmanager
        def _tail_ctx():
            with inner_remat_context("none"), tri_attn_tag_context(True):
                yield

        return split_layer_stack(
            count,
            tail_count=m_tail,
            unroll=unroll,
            head_wrapper=hk.remat,
            tail_wrapper=tail_remat,
            head_context=_head_ctx,
            tail_context=_tail_ctx,
            name=name,
        )(raw_evoformer_fn)(stack_arg)

    if mode == "submod":
        m_tail = recommended_tail_blocks(
            n_res, count, mode="submod", tail_blocks_override=eff_tail_override,
        )
        if m_tail <= 0:
            with inner_remat_context("none"), tri_attn_tag_context(False):
                return _stock_layer_stack(count, unroll=unroll, name=name)(
                    hk.remat(raw_evoformer_fn)
                )(stack_arg)
        if m_tail >= count:
            with inner_remat_context("submod"), tri_attn_tag_context(False):
                return _stock_layer_stack(count, unroll=unroll, name=name)(
                    raw_evoformer_fn
                )(stack_arg)

        @contextlib.contextmanager
        def _head_ctx():
            with inner_remat_context("none"), tri_attn_tag_context(False):
                yield

        @contextlib.contextmanager
        def _tail_ctx():
            with inner_remat_context("submod"), tri_attn_tag_context(False):
                yield

        return split_layer_stack(
            count,
            tail_count=m_tail,
            unroll=unroll,
            head_wrapper=hk.remat,
            tail_wrapper=None,
            head_context=_head_ctx,
            tail_context=_tail_ctx,
            name=name,
        )(raw_evoformer_fn)(stack_arg)

    if mode == "split":
        m_tail = recommended_tail_blocks(
            n_res, count, mode="split", tail_blocks_override=eff_tail_override,
        )
        with inner_remat_context("none"), tri_attn_tag_context(False):
            if m_tail <= 0:
                return _stock_layer_stack(count, unroll=unroll, name=name)(
                    hk.remat(raw_evoformer_fn)
                )(stack_arg)
            if m_tail >= count:
                return _stock_layer_stack(count, unroll=unroll, name=name)(
                    raw_evoformer_fn
                )(stack_arg)
            return split_layer_stack(
                count,
                tail_count=m_tail,
                unroll=unroll,
                head_wrapper=hk.remat,
                tail_wrapper=None,
                name=name,
            )(raw_evoformer_fn)(stack_arg)

    raise ValueError(f"Unknown CUDA Evoformer remat mode: {mode!r}")


def run_evoformer_stack(
    evoformer_iteration_fn: Callable,
    count: int,
    msa_act,
    pair_act,
    safe_key,
    *,
    global_config: Any = None,
    use_remat: Optional[bool] = None,
    fast_kernels: Optional[bool] = None,
    validation_mode: Optional[bool] = None,
    unroll: int = 1,
    name: Optional[str] = None,
    mode_override: Optional[str] = None,
    tail_blocks_override: Optional[int] = None,
):
    """Execute an Evoformer stack with the active CUDA rematerialization policy."""
    eff_use_remat = bool(_gc_get(global_config, "use_remat", False)) if use_remat is None else bool(use_remat)
    eff_fast_kernels = bool(_gc_get(global_config, "fast_kernels", True)) if fast_kernels is None else bool(fast_kernels)
    eff_validation = _is_validation_gc(global_config) if validation_mode is None else bool(validation_mode)

    n_res = int(pair_act.shape[0])
    mode, eff_tail_override = _resolve_mode_and_tail_override(
        use_remat=eff_use_remat,
        fast_kernels=eff_fast_kernels,
        validation_mode=eff_validation,
        global_config=global_config,
        mode_override=mode_override,
        tail_blocks_override=tail_blocks_override,
    )
    evoformer_input = {"msa": msa_act, "pair": pair_act}
    evoformer_output, next_key = _execute_evoformer_stack_with_policy(
        evoformer_iteration_fn,
        count,
        (evoformer_input, safe_key),
        n_res=n_res,
        mode=mode,
        eff_tail_override=eff_tail_override,
        unroll=unroll,
        name=name,
    )
    return evoformer_output["msa"], evoformer_output["pair"], next_key


def _module_local_name(module: Any) -> str:
    name = getattr(module, "name", None)
    if isinstance(name, str) and name:
        return name
    full = getattr(module, "module_name", None)
    if isinstance(full, str) and full:
        return full.rsplit("/", 1)[-1]
    return ""


def wrap_dropout_wrapper(orig_dw: Callable) -> Callable:
    """Wrap a ColabDesign ``dropout_wrapper`` to apply inner ``hk.remat`` under ``submod``/``nested_submod``.

    Zero overhead when active inner remat mode is ``'none'`` (default ``full`` mode).
    Preserves ``_fbc_dead_dropout_patched`` when wrapping ``af2_graph_patches``'s wrapper.
    """
    if getattr(orig_dw, "_fbc_remat_dw_patched", False):
        return orig_dw

    def _remat_dropout_wrapper(
        module, input_act, mask, safe_key, global_config, use_dropout, output_act=None, **kwargs
    ):
        inner_mode = active_inner_remat_mode(global_config)
        if inner_mode != "none":
            submod_name = _module_local_name(module)
            if should_remat_submodule(submod_name, inner_mode):
                import haiku as hk

                def _rematted(inp, msk, sk, out_act, kw):
                    return orig_dw(
                        module, inp, msk, sk, global_config, use_dropout, output_act=out_act, **kw
                    )

                return hk.remat(_rematted)(input_act, mask, safe_key, output_act, kwargs)
        return orig_dw(
            module, input_act, mask, safe_key, global_config, use_dropout, output_act=output_act, **kwargs
        )

    _remat_dropout_wrapper._fbc_remat_dw_patched = True
    _remat_dropout_wrapper._fbc_remat_dw_inner = orig_dw
    if getattr(orig_dw, "_fbc_dead_dropout_patched", False):
        _remat_dropout_wrapper._fbc_dead_dropout_patched = True
    return _remat_dropout_wrapper


def _is_main_evoformer_stack_fn(fn: Callable, num_layers: int, scope: tuple[Any, int]) -> bool:
    """Verify ``fn`` is the main (non-extra-MSA) Evoformer iteration closure."""
    _gc, expected_blocks = scope
    if int(num_layers) != int(expected_blocks):
        return False
    raw_fn = inspect.unwrap(fn)
    fname = getattr(raw_fn, "__name__", "") or getattr(fn, "__name__", "")
    if fname != "evoformer_fn":
        return False
    # Confirm closure references an EvoformerIteration with is_extra_msa=False if present.
    closure = getattr(raw_fn, "__closure__", None) or ()
    for cell in closure:
        try:
            val = cell.cell_contents
        except ValueError:
            continue
        if hasattr(val, "is_extra_msa"):
            return not bool(val.is_extra_msa)
    return True


def enable_af2_remat_policy(*, require_cuda: bool = False) -> bool:
    """Install idempotent runtime monkeypatches on ColabDesign for opt-in Evoformer remat.

    When ``FREEBINDCRAFT_CUDA_REMAT_POLICY`` resolves to ``'full'`` (the default),
    all hooks short-circuit immediately to stock ColabDesign behavior with zero overhead.
    """
    global _AF2_REMAT_PATCH_INSTALLED, _ORIG_LAYER_STACK
    if require_cuda and not _is_cuda_backend():
        return False
    if _AF2_REMAT_PATCH_INSTALLED:
        return True

    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import (
        layer_stack as cd_ls,
        modules,
        modules_multimer,
    )

    # 1. Expose split_layer_stack and wrap layer_stack.layer_stack.
    orig_ls = getattr(cd_ls, "layer_stack")
    _ORIG_LAYER_STACK = orig_ls
    if not hasattr(cd_ls, "split_layer_stack"):
        cd_ls.split_layer_stack = split_layer_stack

    if not getattr(orig_ls, "_fbc_remat_ls_patched", False):
        def _patched_layer_stack(
            num_layers: int,
            with_state=False,
            unroll: int = 1,
            name: Optional[str] = None,
            **kwargs,
        ):
            scope = _EVOFORMER_STACK_SCOPE.get()
            if with_state or scope is None:
                return orig_ls(num_layers, with_state=with_state, unroll=unroll, name=name, **kwargs)

            gc, _expected = scope

            def _iterate(f):
                if not _is_main_evoformer_stack_fn(f, num_layers, scope):
                    return orig_ls(num_layers, with_state=False, unroll=unroll, name=name, **kwargs)(f)

                raw_fn = inspect.unwrap(f)

                @functools.wraps(raw_fn)
                def _wrapped(*args):
                    # Extract pair_act residue length N from (( {'msa':..., 'pair':...}, safe_key ),)
                    n_res = 0
                    if len(args) == 1 and isinstance(args[0], tuple) and len(args[0]) >= 1:
                        evo_inp = args[0][0]
                        if isinstance(evo_inp, Mapping) and "pair" in evo_inp:
                            n_res = int(evo_inp["pair"].shape[0])

                    mode, eff_tail_override = _resolve_mode_and_tail_override(
                        use_remat=bool(_gc_get(gc, "use_remat", False)),
                        fast_kernels=bool(_gc_get(gc, "fast_kernels", True)),
                        validation_mode=_is_validation_gc(gc),
                        global_config=gc,
                        mode_override=None,
                        tail_blocks_override=None,
                    )
                    # Zero-overhead untouched stock path when mode is 'full' or 'none'.
                    if mode in ("full", "none"):
                        return orig_ls(num_layers, with_state=False, unroll=unroll, name=name)(f)(*args)

                    stack_arg = args[0] if len(args) == 1 else args
                    return _execute_evoformer_stack_with_policy(
                        raw_fn,
                        int(num_layers),
                        stack_arg,
                        n_res=n_res,
                        mode=mode,
                        eff_tail_override=eff_tail_override,
                        unroll=unroll,
                        name=name,
                    )

                return _wrapped

            return _iterate

        _patched_layer_stack._fbc_remat_ls_patched = True
        cd_ls.layer_stack = _patched_layer_stack

    # 2. Wrap monomer and multimer EmbeddingsAndEvoformer.__call__ to publish stack scope.
    for cls in (
        getattr(modules, "EmbeddingsAndEvoformer", None),
        getattr(modules_multimer, "EmbeddingsAndEvoformer", None),
    ):
        if cls is not None and not getattr(cls, "_fbc_remat_embed_patched", False):
            orig_embed = getattr(cls.__call__, "__wrapped__", cls.__call__)

            def _make_embed_wrap(fn):
                def _wrapped_embed(self, batch, safe_key=None):
                    num_blocks = int(getattr(self.config, "evoformer_num_block", 48))
                    tok = _EVOFORMER_STACK_SCOPE.set((self.global_config, num_blocks))
                    try:
                        return fn(self, batch, safe_key=safe_key)
                    finally:
                        _EVOFORMER_STACK_SCOPE.reset(tok)

                return _wrapped_embed

            cls.__call__ = hk_module.wrap_method("__call__", _make_embed_wrap(orig_embed), lambda c=cls: c)
            cls._fbc_remat_embed_patched = True

    # 3. Track is_extra_msa on EvoformerIteration so extra_msa_stack never gets inner submod remat.
    evo_cls = getattr(modules, "EvoformerIteration", None)
    if evo_cls is not None and not getattr(evo_cls, "_fbc_remat_evo_patched", False):
        orig_evo = getattr(evo_cls.__call__, "__wrapped__", evo_cls.__call__)

        def _wrapped_evo_iter(self, activations, masks, use_dropout, safe_key=None):
            tok = _IN_EXTRA_MSA_CTX.set(bool(self.is_extra_msa))
            try:
                return orig_evo(self, activations, masks, use_dropout, safe_key=safe_key)
            finally:
                _IN_EXTRA_MSA_CTX.reset(tok)

        evo_cls.__call__ = hk_module.wrap_method("__call__", _wrapped_evo_iter, lambda c=evo_cls: c)
        evo_cls._fbc_remat_evo_patched = True

    # 4. Wrap modules.dropout_wrapper for inner submod / nested_submod remat.
    orig_dw = getattr(modules, "dropout_wrapper", None)
    if orig_dw is not None:
        modules.dropout_wrapper = wrap_dropout_wrapper(orig_dw)

    # 5. Wrap TriangleAttention & Attention for save_cueq_attn fallback checkpoint_name tagging.
    ta_cls = getattr(modules, "TriangleAttention", None)
    if ta_cls is not None and not getattr(ta_cls, "_fbc_remat_ta_patched", False):
        orig_ta = getattr(ta_cls.__call__, "__wrapped__", ta_cls.__call__)

        def _wrapped_ta(self, pair_act, pair_mask):
            with tri_attn_checkpoint_scope(self.global_config):
                return orig_ta(self, pair_act, pair_mask)

        ta_cls.__call__ = hk_module.wrap_method("__call__", _wrapped_ta, lambda c=ta_cls: c)
        ta_cls._fbc_remat_ta_patched = True

    attn_cls = getattr(modules, "Attention", None)
    if attn_cls is not None and not getattr(attn_cls, "_fbc_remat_attn_patched", False):
        orig_attn = getattr(attn_cls.__call__, "__wrapped__", attn_cls.__call__)

        def _wrapped_attn(self, q_data, m_data, bias, nonbatched_bias=None):
            out = orig_attn(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)
            if should_tag_tri_attn_checkpoint(self.global_config) and not is_tri_attn_checkpoint_tagged():
                from jax.ad_checkpoint import checkpoint_name

                out = checkpoint_name(out, CUDA_TRI_ATTN_CHECKPOINT_NAME)
                mark_tri_attn_checkpoint_tagged()
            return out

        attn_cls.__call__ = hk_module.wrap_method("__call__", _wrapped_attn, lambda c=attn_cls: c)
        attn_cls._fbc_remat_attn_patched = True

    _AF2_REMAT_PATCH_INSTALLED = True
    return True


def enable_af2_remat_policy_if_opted_in(*, environ: Mapping[str, str] | None = None) -> Optional[str]:
    """Install remat monkeypatch ONLY when an opt-in non-``'full'`` policy is requested on CUDA.

    Under default ``FREEBINDCRAFT_CUDA_REMAT_POLICY=full`` (or unset / uncalibrated ``auto``),
    returns ``None`` without patching any ColabDesign modules (literally zero overhead).
    """
    env = os.environ if environ is None else environ
    if not _is_cuda_backend() or not _fast_kernels_env_enabled(env):
        return None
    raw = str(env.get(ENV_REMAT_POLICY, "") or "").strip()
    if not raw:
        return None
    mode = canonicalize_remat_mode(raw, default="full")
    if mode in ("full", "auto"):
        return None
    if enable_af2_remat_policy(require_cuda=True):
        return mode
    return None


def snapshot_af2_remat_policy_state() -> dict[str, Any]:
    """Capture mutable global/ColabDesign state touched by ``af2_remat_policy``."""
    from colabdesign.af.alphafold.model import (
        layer_stack as cd_ls,
        modules,
        modules_multimer,
    )

    return {
        "installed": _AF2_REMAT_PATCH_INSTALLED,
        "orig_ls_ref": _ORIG_LAYER_STACK,
        "ls_fn": cd_ls.layer_stack,
        "has_split_ls": hasattr(cd_ls, "split_layer_stack"),
        "split_ls_fn": getattr(cd_ls, "split_layer_stack", None),
        "embed_mono_call": modules.EmbeddingsAndEvoformer.__call__,
        "embed_mono_flag": getattr(modules.EmbeddingsAndEvoformer, "_fbc_remat_embed_patched", None),
        "embed_multi_call": modules_multimer.EmbeddingsAndEvoformer.__call__,
        "embed_multi_flag": getattr(modules_multimer.EmbeddingsAndEvoformer, "_fbc_remat_embed_patched", None),
        "evo_call": modules.EvoformerIteration.__call__,
        "evo_flag": getattr(modules.EvoformerIteration, "_fbc_remat_evo_patched", None),
        "dw": modules.dropout_wrapper,
        "ta_call": modules.TriangleAttention.__call__,
        "ta_flag": getattr(modules.TriangleAttention, "_fbc_remat_ta_patched", None),
        "attn_call": modules.Attention.__call__,
        "attn_flag": getattr(modules.Attention, "_fbc_remat_attn_patched", None),
    }


def restore_af2_remat_policy_state(snap: Mapping[str, Any]) -> None:
    """Restore mutable global/ColabDesign state captured by ``snapshot_af2_remat_policy_state``."""
    global _AF2_REMAT_PATCH_INSTALLED, _ORIG_LAYER_STACK
    from colabdesign.af.alphafold.model import (
        layer_stack as cd_ls,
        modules,
        modules_multimer,
    )

    _AF2_REMAT_PATCH_INSTALLED = bool(snap["installed"])
    _ORIG_LAYER_STACK = snap["orig_ls_ref"]
    cd_ls.layer_stack = snap["ls_fn"]
    if snap["has_split_ls"]:
        cd_ls.split_layer_stack = snap["split_ls_fn"]
    elif hasattr(cd_ls, "split_layer_stack"):
        delattr(cd_ls, "split_layer_stack")

    modules.EmbeddingsAndEvoformer.__call__ = snap["embed_mono_call"]
    modules_multimer.EmbeddingsAndEvoformer.__call__ = snap["embed_multi_call"]
    modules.EvoformerIteration.__call__ = snap["evo_call"]
    modules.dropout_wrapper = snap["dw"]
    modules.TriangleAttention.__call__ = snap["ta_call"]
    modules.Attention.__call__ = snap["attn_call"]

    for obj, attr, val in (
        (modules.EmbeddingsAndEvoformer, "_fbc_remat_embed_patched", snap["embed_mono_flag"]),
        (modules_multimer.EmbeddingsAndEvoformer, "_fbc_remat_embed_patched", snap["embed_multi_flag"]),
        (modules.EvoformerIteration, "_fbc_remat_evo_patched", snap["evo_flag"]),
        (modules.TriangleAttention, "_fbc_remat_ta_patched", snap["ta_flag"]),
        (modules.Attention, "_fbc_remat_attn_patched", snap["attn_flag"]),
    ):
        if val is None:
            if hasattr(obj, attr):
                delattr(obj, attr)
        else:
            setattr(obj, attr, val)
