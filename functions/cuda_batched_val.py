# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""In-process ``jax.vmap`` batched AF2 validation engine for NVIDIA CUDA.

Accelerates small-length AF2 validation (primarily ``predict_binder_alone``
monomer folds of 55-128 aa and small ``N <= 128`` target+binder complexes)
while keeping ``N > 128`` strictly serial (``B = 1``).

Calibrated batch-size policy (matching 3-architecture live CUDA sweeps across
Ada SM89, Hopper SM90, and Blackwell SM120):
  * ``FREEBINDCRAFT_CUDA_VAL_BATCH_SIZE=auto`` (default):
      - Non-CUDA backends (CPU / Apple Metal): ``B = 1`` (serial).
      - CUDA with unknown/non-positive VRAM: ``B = 1`` (fail-safe serial).
      - CUDA ``padded_len <= 128`` AND ``effective_vram_gib >= 48.0``: ``B = 10``.
      - CUDA ``padded_len <= 128`` AND ``effective_vram_gib < 48.0``: ``B = 5``.
      - CUDA ``padded_len > 128`` (ALL GPUs): ``B = 1`` (serial).
  * ``FREEBINDCRAFT_CUDA_VAL_BATCH_SIZE=0|1|off|false|no``: ``B = 1`` (disabled).
  * ``FREEBINDCRAFT_CUDA_VAL_BATCH_SIZE=<int>`` (``2..16``, clamped to ``<= 16``):
    explicit fixed static batch width (works on both CUDA and CPU JAX for
    deterministic testing and benchmarking).
  * Invalid env values emit a ``RuntimeWarning`` and fall back safely to ``B = 1``.

Operational safeguards:
  * ``jax.ShapeDtypeStruct`` precompilation/warmup (zero stacked device allocation).
  * Per-``shape_key`` compile lock deduplication + bounded LRU executable cache
    (``maxsize = 16``).
  * Automatic OOM downgrade (``B -> max(1, B // 2) -> 1``) strictly outside the
    ``except`` frame after clearing device references and invoking
    ``cuda_mempool.trim_cuda_async_mempool()`` when available.
  * Clean serial fallback for unsupported modes (``use_initial_guess=True``,
    ``use_initial_atom_pos=True``, ``dropout=True``, RBG PRNG keys, custom
    callbacks, or test doubles lacking AF2 JAX internals).

Zero heavy top-level imports (compatible with ``scripts/lint_repo.py``).
"""
from __future__ import annotations

from collections import OrderedDict
from collections.abc import Callable, Mapping, Sequence
import contextlib
import hashlib
import importlib
import inspect
import math
import os
import re
import sys
import threading
from typing import Any
import warnings

ENV_VAL_BATCH_SIZE = "FREEBINDCRAFT_CUDA_VAL_BATCH_SIZE"
MAX_EXPLICIT_BATCH_SIZE = 16
CUDA_VMAP_CACHE_MAXSIZE = 16
AUTO_MAX_PADDED_LEN = 128
AUTO_LOW_VRAM_B5_MAX_PADDED_LEN = 112
AUTO_HIGH_VRAM_GIB = 48.0
AUTO_HIGH_VRAM_BATCH_SIZE = 10
AUTO_LOW_VRAM_BATCH_SIZE = 5
AUTO_LOW_VRAM_LARGE_BATCH_SIZE = 2

_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})
_MODEL_LOCK_INIT = threading.Lock()
_OOM_WORD_RE = re.compile(r"(?<![A-Za-z0-9_-])oom(?![A-Za-z0-9_-])", re.IGNORECASE)
_ARIAX_TAPE_OOM_RE = re.compile(
    r"(?:tc2_trunk_ext_tape|external[_\s]tape|tape\s+plan).*status\s*=\s*3\b",
    re.IGNORECASE,
)
_OOM_SUBSTRINGS = (
    "resource_exhausted",
    "resource exhausted",
    "cuda_error_out_of_memory",
    "cudaerrormemoryallocation",
    "out of memory",
    "failed to allocate",
    "insufficient memory",
    "tape plan infeasible",
)


def _resolve_cdu(cdu_mod):
    if cdu_mod is not None:
        return cdu_mod
    from . import colabdesign_utils

    return colabdesign_utils


def _is_cuda_backend() -> bool:
    try:
        from . import cuda_utils

        return bool(cuda_utils._is_cuda_backend())
    except Exception:
        return False


def _effective_vram_gib(vram_gib: float | None = None) -> float:
    if vram_gib is not None:
        try:
            val = float(vram_gib)
        except (TypeError, ValueError):
            return 0.0
        return val if (math.isfinite(val) and val > 0.0) else 0.0
    try:
        from . import cuda_utils

        val = float(cuda_utils._effective_gpu_vram_gib())
        return val if (math.isfinite(val) and val > 0.0) else 0.0
    except Exception:
        return 0.0


def parse_cuda_val_batch_size(
    raw: str | int | None = None,
    *,
    environ: Mapping[str, str] | None = None,
) -> int | str:
    """Parse ``FREEBINDCRAFT_CUDA_VAL_BATCH_SIZE`` into ``'auto'`` or an int in ``[1, 16]``.

    Invalid values warn with ``RuntimeWarning`` and fall back safely to ``1`` (serial).
    """
    env = os.environ if environ is None else environ
    value = env.get(ENV_VAL_BATCH_SIZE, "") if raw is None else raw
    if isinstance(value, bool):
        warnings.warn(
            f"Invalid {ENV_VAL_BATCH_SIZE}={value!r}; expected 'auto', '1', or integer in 2..{MAX_EXPLICIT_BATCH_SIZE}. "
            "Falling back to serial validation (1).",
            RuntimeWarning,
        )
        return 1
    if isinstance(value, int):
        if value < 0:
            warnings.warn(
                f"Invalid negative {ENV_VAL_BATCH_SIZE}={value!r}; falling back to serial validation (1).",
                RuntimeWarning,
            )
            return 1
        return 1 if value <= 1 else min(MAX_EXPLICIT_BATCH_SIZE, value)

    norm = str(value).strip().lower()
    if not norm or norm == "auto":
        return "auto"
    if norm in _FALSE_VALUES:
        return 1
    try:
        parsed = int(norm)
    except ValueError:
        warnings.warn(
            f"Invalid {ENV_VAL_BATCH_SIZE}={value!r}; expected 'auto', '1', or integer in 2..{MAX_EXPLICIT_BATCH_SIZE}. "
            "Falling back to serial validation (1).",
            RuntimeWarning,
        )
        return 1
    if parsed < 0:
        warnings.warn(
            f"Invalid negative {ENV_VAL_BATCH_SIZE}={value!r}; falling back to serial validation (1).",
            RuntimeWarning,
        )
        return 1
    if parsed <= 1:
        return 1
    return min(MAX_EXPLICIT_BATCH_SIZE, parsed)


def _auto_batch_width(padded_len: int | None, *, vram_gib: float) -> int:
    """Pick calibrated static ``B_val`` from ``(effective_vram_gib, padded_len)``.

    Calibrated across live Ada SM89 (24 GB), Hopper SM90 (80 GB), and Blackwell SM120 (96 GB):
    - ``>= 48.0 GiB``: ``B = 10`` for ``N <= 128`` (2.98x @ L=80, 1.59x @ L=128 on Blackwell).
    - ``< 48.0 GiB``: ``B = 5`` for ``N <= 112`` (1.89x @ L=80, 1.29x @ L=96, 1.03x @ L=112 on 4090),
      ``B = 2`` for ``113 <= N <= 128`` (1.04x @ L=128 vs 0.90x regression at B=5).
    - ``N > 128``: ``B = 1`` on ALL GPUs.
    """
    if not math.isfinite(vram_gib) or vram_gib <= 0.0:
        return 1
    if vram_gib >= AUTO_HIGH_VRAM_GIB:
        if padded_len is None:
            return AUTO_HIGH_VRAM_BATCH_SIZE
        return AUTO_HIGH_VRAM_BATCH_SIZE if int(padded_len) <= AUTO_MAX_PADDED_LEN else 1
    if padded_len is None:
        return AUTO_LOW_VRAM_BATCH_SIZE
    n = int(padded_len)
    if n <= AUTO_LOW_VRAM_B5_MAX_PADDED_LEN:
        return AUTO_LOW_VRAM_BATCH_SIZE
    if n <= AUTO_MAX_PADDED_LEN:
        return AUTO_LOW_VRAM_LARGE_BATCH_SIZE
    return 1


def cuda_val_batch_size(
    candidate_count: int = 1,
    *,
    padded_len: int | None = None,
    is_cuda: bool | None = None,
    vram_gib: float | None = None,
    raw_mode: str | int | None = None,
    environ: Mapping[str, str] | None = None,
) -> int:
    """Return effective static validation batch width ``B`` (``1`` = serial).

    Policy:
      * ``candidate_count < 2``: always ``1``.
      * ``'auto'`` (default / unset / empty):
          - Non-CUDA backends: ``1``.
          - CUDA with unknown/non-positive VRAM: ``1``.
          - CUDA ``>= 48.0 GiB`` and ``padded_len <= 128``: ``10``.
          - CUDA ``< 48.0 GiB`` and ``padded_len <= 128``: ``5``.
          - CUDA ``padded_len > 128`` (ALL GPUs): ``1``.
      * Explicit ``'0'`` / ``'1'`` / ``'off'`` / invalid: ``1``.
      * Explicit integer ``2..16``: returned directly (clamped to ``<= 16``) on
        both CUDA and CPU JAX for deterministic testing and benchmarking.
    """
    if int(candidate_count) < 2:
        return 1
    mode = parse_cuda_val_batch_size(raw_mode, environ=environ)
    if isinstance(mode, int):
        return 1 if mode <= 1 else mode
    env = os.environ if environ is None else environ
    if str(env.get("FREEBINDCRAFT_CUDA_FAST_KERNELS", "1")).strip().lower() in _FALSE_VALUES:
        return 1
    on_cuda = _is_cuda_backend() if is_cuda is None else bool(is_cuda)
    if not on_cuda:
        return 1
    # Under ariax-formers CUDA, all FFI ops use vmap_method="sequential" while B=1 native
    # monomer/multimer trunks already eliminate XLA launch overhead; default auto to serial
    # B=1 (explicit FREEBINDCRAFT_CUDA_VAL_BATCH_SIZE=N still works for A/B calibration).
    from . import ariax_formers_bridge

    if ariax_formers_bridge.is_cuda_ariax_active():
        return 1
    eff_gib = _effective_vram_gib(vram_gib)
    return _auto_batch_width(padded_len, vram_gib=eff_gib)


def cuda_val_chunk_size(
    candidate_count: int = 1,
    *,
    padded_len: int | None = None,
    is_cuda: bool | None = None,
    vram_gib: float | None = None,
    raw_mode: str | int | None = None,
    environ: Mapping[str, str] | None = None,
) -> int:
    """Return bounded candidate chunk size ``min(candidate_count, cuda_val_batch_size(...))``."""
    n_cands = int(candidate_count)
    if n_cands < 2:
        return 1
    width = cuda_val_batch_size(
        n_cands,
        padded_len=padded_len,
        is_cuda=is_cuda,
        vram_gib=vram_gib,
        raw_mode=raw_mode,
        environ=environ,
    )
    return 1 if width <= 1 else min(n_cands, width)


def _unwrap_jit(fn: Callable) -> Callable:
    """Unwrap FreeBindCraft compile-lock/promotion wrappers and nested ``jax.jit``.

    Preserves ``jax.value_and_grad`` (which sets ``__wrapped__`` via
    ``functools.wraps`` but does NOT expose ``.lower``).
    """
    seen: set[int] = set()
    while id(fn) not in seen:
        seen.add(id(fn))
        orig = getattr(fn, "_fbc_compile_lock_orig", None)
        if orig is not None and orig is not fn:
            fn = orig
            continue
        if hasattr(fn, "lower") and hasattr(fn, "__wrapped__"):
            fn = fn.__wrapped__
            continue
        break
    return fn


def is_out_of_memory(exc: BaseException) -> bool:
    """Return True iff ``exc`` (or its causal chain) represents a GPU/XLA/host OOM error."""
    cur: BaseException | None = exc
    seen: set[int] = set()
    while cur is not None and id(cur) not in seen:
        seen.add(id(cur))
        if isinstance(cur, MemoryError):
            return True
        msg = f"{type(cur).__name__}: {cur}".lower()
        if (
            any(tok in msg for tok in _OOM_SUBSTRINGS)
            or _OOM_WORD_RE.search(msg)
            or _ARIAX_TAPE_OOM_RE.search(msg)
        ):
            return True
        cur = cur.__cause__ if cur.__cause__ is not None else cur.__context__
    return False


def _best_effort_trim_cuda_pool() -> bool:
    """Invoke ``cuda_mempool.trim_cuda_async_mempool()`` (or ``cuda_utils`` fallback) if available."""
    try:
        if not _is_cuda_backend():
            return False
    except Exception:
        return False
    for mod_name in ("functions.cuda_mempool", "functions.cuda_utils"):
        try:
            mod = sys.modules.get(mod_name)
            if mod is None:
                mod = importlib.import_module(mod_name)
            trim_fn = getattr(mod, "trim_cuda_async_mempool", None)
            if callable(trim_fn):
                trim_fn()
                return True
        except Exception:
            continue
    return False


def _is_rbg_key(key: Any) -> bool:
    if key is None:
        return False
    try:
        import jax

        if "rbg" in str(jax.random.key_impl(key)).lower():
            return True
    except Exception:
        pass
    try:
        dtype_impl = getattr(getattr(key, "dtype", None), "impl", None)
        if dtype_impl is not None and "rbg" in str(dtype_impl).lower():
            return True
    except Exception:
        pass
    return False


def _key_signature(key: Any) -> tuple[str, str, tuple[int, ...]]:
    dtype_str = str(getattr(key, "dtype", type(key).__name__))
    impl_str = ""
    try:
        import jax

        impl_str = str(jax.random.key_impl(key))
    except Exception:
        impl_str = str(getattr(getattr(key, "dtype", None), "impl", "") or "")
    shape = tuple(int(d) for d in getattr(key, "shape", ()))
    return (dtype_str, impl_str, shape)


def _model_lock(model: Any) -> threading.RLock:
    lock = model.__dict__.get("_fbc_cuda_val_lock")
    if lock is not None:
        return lock
    with _MODEL_LOCK_INIT:
        lock = model.__dict__.get("_fbc_cuda_val_lock")
        if lock is None:
            lock = threading.RLock()
            model.__dict__["_fbc_cuda_val_lock"] = lock
        return lock


def _get_vmap_cache(model: Any) -> OrderedDict:
    cache = model.__dict__.get("_fbc_cuda_vmap_predict_cache")
    if isinstance(cache, OrderedDict):
        return cache
    od = OrderedDict(cache) if isinstance(cache, dict) else OrderedDict()
    model.__dict__["_fbc_cuda_vmap_predict_cache"] = od
    return od


def _vmap_cache_get(cache: OrderedDict, key: tuple) -> Any:
    val = cache.get(key)
    if val is not None:
        cache.move_to_end(key)
    return val


def _vmap_cache_set(cache: OrderedDict, key: tuple, value: Any, *, maxsize: int = CUDA_VMAP_CACHE_MAXSIZE) -> None:
    limit = max(1, int(maxsize))
    cache[key] = value
    cache.move_to_end(key)
    while len(cache) > limit:
        cache.popitem(last=False)


def _vmap_shape_compile_lock(model: Any, shape_key: tuple) -> threading.Lock:
    with _model_lock(model):
        locks = model.__dict__.setdefault("_fbc_cuda_vmap_compile_locks", {})
        lock = locks.get(shape_key)
        if lock is None:
            lock = threading.Lock()
            locks[shape_key] = lock
        return lock


def model_padded_length(model: Any) -> int | None:
    """Return the effective static residue length (padded capacity or exact total) of ``model``."""
    if model is None:
        return None
    cap = getattr(model, "_fbc_padded_capacity", None)
    if cap is not None:
        try:
            return int(cap)
        except (TypeError, ValueError):
            pass
    inputs = getattr(model, "_inputs", None)
    if isinstance(inputs, Mapping) and "residue_index" in inputs:
        try:
            return int(inputs["residue_index"].shape[0])
        except Exception:
            pass
    lengths = getattr(model, "_lengths", None)
    if lengths:
        try:
            return int(sum(int(x) for x in lengths))
        except Exception:
            pass
    raw_len = getattr(model, "_len", None)
    if raw_len is not None:
        try:
            return int(raw_len)
        except (TypeError, ValueError):
            pass
    return None


def supports_batched_validation(
    model: Any,
    *,
    num_recycles: int | None = None,
    dropout: bool = False,
    require_io_methods: bool = False,
    cdu_mod=None,
) -> tuple[bool, str | None]:
    """Fail-closed eligibility check for in-process ``jax.vmap`` validation on ``model``."""
    if model is None:
        return False, "missing_model"
    model_dict = getattr(model, "_model", None)
    if not isinstance(model_dict, dict):
        return False, "missing_model_dict"
    has_callable = (
        callable(model_dict.get("fn"))
        or (callable(model_dict.get("trunk_step")) and callable(model_dict.get("heads_step")))
    )
    if not has_callable:
        return False, "missing_model_fn"
    model_params_list = getattr(model, "_model_params", None)
    if not model_params_list:
        return False, "missing_model_params"
    inputs = getattr(model, "_inputs", None)
    if not isinstance(inputs, Mapping) or "residue_index" not in inputs:
        return False, "missing_inputs"
    params = getattr(model, "_params", None)
    if not isinstance(params, Mapping) or "seq" not in params:
        return False, "missing_params_seq"
    opt = getattr(model, "opt", None)
    if not isinstance(opt, Mapping):
        return False, "missing_opt"
    args = getattr(model, "_args", None)
    if not isinstance(args, Mapping):
        return False, "missing_args"
    if require_io_methods and (
        not callable(getattr(model, "set_seq", None)) or not callable(getattr(model, "save_pdb", None))
    ):
        return False, "missing_model_methods"

    if bool(args.get("debug", False)):
        return False, "debug_enabled"
    if bool(args.get("use_initial_guess", False)):
        return False, "use_initial_guess"
    if bool(args.get("use_initial_atom_pos", False)):
        return False, "use_initial_atom_pos"
    if bool(args.get("use_multimer", False)) and bool(args.get("use_dgram", False)):
        return False, "multimer_with_dgram"
    if not bool(args.get("clear_prev", True)):
        return False, "clear_prev_disabled"
    # ColabDesign's mk_afdesign_model() initializes model.opt["dropout"] = True even on
    # validation_only models, while predict() always forces dropout=False unless explicitly
    # requested. Reject only an explicit dropout=True request (or explicit non-default opt flag
    # if a caller passes dropout=True), matching _normalize_shared_inputs_for_vmap().
    if bool(dropout):
        return False, "dropout_enabled"

    n_rec = int(opt.get("num_recycles", 0)) if num_recycles is None else int(num_recycles)
    if n_rec < 0:
        return False, "negative_num_recycles"
    recycle_mode = str(args.get("recycle_mode", "last"))
    if n_rec > 0 and recycle_mode != "last":
        return False, f"unsupported_recycle_mode:{recycle_mode}"

    callbacks = getattr(model, "_callbacks", None) or {}
    model_cbs = callbacks.get("model") or {}
    design_cbs = callbacks.get("design") or {}
    if model_cbs.get("pre") or model_cbs.get("post"):
        return False, "custom_model_callbacks"
    if design_cbs.get("pre") or design_cbs.get("post"):
        return False, "custom_design_callbacks"
    loss_cbs = model_cbs.get("loss") or ()
    if loss_cbs:
        cdu = _resolve_cdu(cdu_mod)
        if not cdu._all_loss_callbacks_prev_readonly(model):
            return False, "custom_loss_callbacks"

    runner = model_dict.get("_fbc_fwd_runner") or model_dict.get("runner")
    if runner is not None:
        internal_rec = getattr(getattr(getattr(runner, "config", None), "model", None), "num_recycle", 0)
        if internal_rec:
            return False, "internal_num_recycle"

    # Keep permissive val_cueq on the serial val_scan recovery path so staged XLA failures
    # fall back cleanly to PG4 instead of terminating a batched campaign.
    from . import af2_kernels_pallas, val_scan

    if (
        af2_kernels_pallas.active_validation_tri_mul_backend() == "val_cueq"
        and not af2_kernels_pallas.active_validation_strict_backend()
        and val_scan._model_can_stage_val_cueq(model)
    ):
        return False, "val_cueq_permissive"

    # Respect explicit FREEBINDCRAFT_VAL_FORILOOP=0 when single-trunk scan is unavailable/disabled.
    if n_rec > 0:
        cdu = _resolve_cdu(cdu_mod)
        scan_ok = val_scan.val_single_trunk_scan_enabled(model=model, is_cuda=True) and val_scan.can_use_single_trunk_scan(
            model, False, recycle_mode, n_rec, cdu_mod=cdu, is_cuda=True
        )
        if not scan_ok:
            raw_fori = os.environ.get("FREEBINDCRAFT_VAL_FORILOOP")
            if raw_fori is not None and raw_fori.strip().lower() in _FALSE_VALUES:
                return False, "val_foriloop_disabled"

    return True, None


def _make_abstract_sds(jax_mod, shape: Sequence[int], dtype: Any, *, dev: Any = None):
    from . import runtime_lifecycle

    return runtime_lifecycle._make_abstract_sds(jax_mod, shape, dtype, dev=dev)


def _tree_shape_dtype_sig(tree: Any) -> tuple:
    import jax
    import numpy as np

    leaves, treedef = jax.tree_util.tree_flatten(tree)
    leaf_sigs = []
    for leaf in leaves:
        if hasattr(leaf, "shape") and hasattr(leaf, "dtype"):
            leaf_sigs.append(
                (
                    tuple(int(d) for d in leaf.shape),
                    str(leaf.dtype),
                    bool(getattr(leaf, "weak_type", False)),
                )
            )
        else:
            arr = np.asarray(leaf)
            leaf_sigs.append(
                (
                    tuple(int(d) for d in arr.shape),
                    str(jax.dtypes.canonicalize_dtype(arr.dtype)),
                    True,
                )
            )
    return (repr(treedef), tuple(leaf_sigs))


def _normalize_shared_inputs_for_vmap(
    model: Any,
    *,
    num_recycles: int,
    dev: Any,
    cdu_mod=None,
) -> tuple[dict[str, Any], bool, Any, bool]:
    """Build normalized non-mutating ``(shared_inputs, is_static_empty, extra_msa_ctx, static_no_dropout)``."""
    cdu = _resolve_cdu(cdu_mod)
    jax_mod = cdu.jax
    jnp_mod = cdu.jnp
    np_mod = cdu.np
    from . import af2_padding, val_scan
    from .af2_loss_patches import prepare_static_empty_extra_msa_call

    opt_copy = cdu.copy_dict(model.opt) if callable(getattr(cdu, "copy_dict", None)) else dict(model.opt)
    # Match ColabDesign _af_design.predict() deterministic validation defaults byte-for-byte.
    opt_copy["hard"] = 1.0
    opt_copy["soft"] = 0.0
    opt_copy["temp"] = 1.0
    opt_copy["dropout"] = False
    opt_copy["pssm_hard"] = True
    opt_copy["num_recycles"] = int(num_recycles)
    af2_padding.normalize_design_opt_scalars(opt_copy)

    raw_inputs = {k: v for k, v in model._inputs.items() if k != "prev"}
    raw_inputs["opt"] = opt_copy

    # Normalize bias to float32 zeros matching set_seq(seq, bias=None).
    seq_val = model._params.get("seq")
    if "bias" in raw_inputs and raw_inputs["bias"] is not None:
        bias_shape = tuple(int(d) for d in np_mod.asarray(raw_inputs["bias"]).shape)
        raw_inputs["bias"] = jax_mod.device_put(jnp_mod.zeros(bias_shape, dtype=jnp_mod.float32), dev)
    elif seq_val is not None:
        seq_shape = tuple(int(d) for d in getattr(seq_val, "shape", np_mod.asarray(seq_val).shape))
        if len(seq_shape) >= 2:
            raw_inputs["bias"] = jax_mod.device_put(jnp_mod.zeros(seq_shape[1:], dtype=jnp_mod.float32), dev)

    def _to_device_leaf(val: Any):
        if isinstance(val, np_mod.ndarray):
            return jax_mod.device_put(jnp_mod.asarray(val), dev)
        return val

    # Convert numpy array leaves to canonical device arrays while keeping normalized Python scalars in opt.
    normalized: dict[str, Any] = {}
    for k, v in raw_inputs.items():
        if k == "opt":
            normalized[k] = {
                ok: jax_mod.tree_util.tree_map(_to_device_leaf, ov)
                for ok, ov in v.items()
            }
        else:
            normalized[k] = jax_mod.tree_util.tree_map(_to_device_leaf, v)

    shared_inputs, is_static_empty, extra_msa_ctx = prepare_static_empty_extra_msa_call(
        cdu, model, normalized
    )
    static_no_dropout = val_scan.resolve_validation_static_no_dropout(model, shared_inputs)
    return shared_inputs, bool(is_static_empty), extra_msa_ctx, bool(static_no_dropout)


def _select_single_candidate_callable(
    model: Any,
    *,
    num_recycles: int,
    is_static_empty: bool,
    static_no_dropout: bool,
    cdu_mod=None,
) -> tuple[str, Callable, Callable]:
    """Return ``(exec_mode, single_unwrapped_fn, single_jitted_fn)`` with unified 5-arg signature.

    Signature of both callables:
        ``(params, model_params, shared_inputs, init_prev, keys_arr) -> (loss, aux)``
    where ``keys_arr`` has shape ``(num_recycles + 1, *key_shape)``.
    """
    cdu = _resolve_cdu(cdu_mod)
    jax_mod = cdu.jax
    from . import af2_graph_patches, val_scan

    n_rec = int(num_recycles)
    val_ln_active = val_scan.is_validation_only_model(model)

    if n_rec == 0:
        raw_fn = _unwrap_jit(model._model["fn"])

        def _single_pass(params, model_params, shared_inputs, init_prev, keys_arr):
            inp = dict(shared_inputs)
            inp["prev"] = init_prev
            with val_scan._cuda_ln_val_ctx(val_ln_active):
                if static_no_dropout:
                    with af2_graph_patches.static_dropout_off_context(True):
                        return raw_fn(params, model_params, inp, keys_arr[0])
                return raw_fn(params, model_params, inp, keys_arr[0])

        return "single_pass", _single_pass, jax_mod.jit(_single_pass)

    # Prefer single-trunk jax.lax.scan validation whenever structurally compatible and not opted out.
    scan_opt_enabled = val_scan.val_single_trunk_scan_enabled(model=model, is_cuda=True)
    if scan_opt_enabled and val_scan.can_use_single_trunk_scan(
        model,
        False,
        str((getattr(model, "_args", None) or {}).get("recycle_mode", "last")),
        n_rec,
        cdu_mod=cdu,
        is_cuda=True,
    ):
        bundle, _ = val_scan.get_or_build_validation_scan_bundle(
            model,
            is_static_empty=is_static_empty,
            static_no_dropout=static_no_dropout,
            cdu_mod=cdu,
        )
        inner_scan = _unwrap_jit(bundle["predict_fn"])
        return "val_scan", inner_scan, bundle["predict_fn"]

    # Fallback: single-XLA fori_loop over prev_fn/fn (preserves exact multi-recycle parity).
    use_lean = (
        cdu._lean_stopped_recycle_mode() != "off"
        and cdu._all_loss_callbacks_prev_readonly(model)
    )
    fori_jitted = cdu.build_validation_fori_fn(model, use_lean_prev=use_lean)
    fori_inner = _unwrap_jit(fori_jitted)

    def _fori_wrapped(params, model_params, shared_inputs, init_prev, keys_arr):
        with val_scan._cuda_ln_val_ctx(val_ln_active):
            if static_no_dropout:
                with af2_graph_patches.static_dropout_off_context(True):
                    return fori_inner(params, model_params, shared_inputs, init_prev, keys_arr)
            return fori_inner(params, model_params, shared_inputs, init_prev, keys_arr)

    return "fori_loop", _fori_wrapped, jax_mod.jit(_fori_wrapped)


def build_vmapped_validation_fn(single_fn: Callable) -> Callable:
    """Wrap a 5-arg single-candidate validation function into ``jax.jit(jax.vmap(...))``.

    Maps ``params`` (axis 0) and ``keys_arr`` (axis 0) while sharing frozen
    ``model_params``, ``shared_inputs``, and ``init_prev`` (``in_axes=None``).
    When ``ariax-formers`` CUDA is active, threads unbatched ``PackedModelSlabs``
    with ``in_axes=None`` into the vmapped body.
    """
    import jax
    from . import ariax_formers_bridge

    cfg = getattr(single_fn, "_fbc_af2_cfg", None)
    inner = _unwrap_jit(single_fn)
    if cfg is None:
        cfg = getattr(inner, "_fbc_af2_cfg", None)
    return ariax_formers_bridge.wrap_af2_vmapped_callable(
        inner,
        cfg=cfg,
        in_axes=(0, None, None, None, 0),
        jax_mod=jax,
    )


def _build_shape_key(
    model: Any,
    *,
    exec_mode: str,
    padded_len: int | None,
    num_recycles: int,
    is_static_empty: bool,
    static_no_dropout: bool,
    model_params: Any,
    single_params_sig: tuple,
    single_key_sig: tuple,
    shared_inputs: Mapping[str, Any],
    init_prev: Mapping[str, Any],
) -> tuple:
    from . import val_scan

    scan_sig = val_scan.build_validation_scan_cache_sig(
        model,
        is_static_empty=is_static_empty,
        static_no_dropout=static_no_dropout,
    )
    return (
        exec_mode,
        int(padded_len) if padded_len is not None else None,
        int(num_recycles),
        bool(is_static_empty),
        bool(static_no_dropout),
        scan_sig,
        _tree_shape_dtype_sig(model_params),
        single_params_sig,
        single_key_sig,
        _tree_shape_dtype_sig(shared_inputs),
        _tree_shape_dtype_sig(init_prev),
    )


@contextlib.contextmanager
def _temporary_shuffle_first_false(model: Any):
    model_args = getattr(model, "_args", None)
    if not isinstance(model_args, dict):
        yield
        return
    had = "shuffle_first" in model_args
    prev = model_args.get("shuffle_first")
    model_args["shuffle_first"] = False
    try:
        yield
    finally:
        if had:
            model_args["shuffle_first"] = prev
        else:
            model_args.pop("shuffle_first", None)


def _cross_process_vmap_lock_key(
    *,
    exec_mode: str,
    padded_len: int | None,
    num_recycles: int,
    width: int,
    is_static_empty: bool,
    static_no_dropout: bool,
) -> tuple:
    """Process-independent compile-lock key (no object ``id()``) for cross-worker coordination."""
    from . import val_scan

    return (
        "val_vmap",
        str(exec_mode),
        int(padded_len) if padded_len is not None else None,
        int(num_recycles),
        int(width),
        bool(is_static_empty),
        bool(static_no_dropout),
        val_scan.resolve_validation_policy_signature({}),
    )


def _get_or_compile_vmap_executable(
    model: Any,
    *,
    shape_key: tuple,
    width: int,
    single_fn: Callable,
    params_arg: Any,
    model_params: Any,
    shared_inputs: Mapping[str, Any],
    init_prev: Mapping[str, Any],
    keys_arg: Any,
    compile_blocking: bool = True,
    cross_proc_lock_key: tuple | None = None,
) -> tuple[Callable | None, bool]:
    """Return ``(compiled_runnable, ready)`` under per-``shape_key`` and cross-process locks."""
    cache_key = (shape_key, int(width))
    lock = _model_lock(model)
    with lock:
        cache = _get_vmap_cache(model)
        existing = _vmap_cache_get(cache, cache_key)
    if existing is not None:
        return existing, True

    compile_lock = _vmap_shape_compile_lock(model, shape_key)
    if not compile_lock.acquire(blocking=compile_blocking):
        return None, False
    try:
        with lock:
            cache = _get_vmap_cache(model)
            existing = _vmap_cache_get(cache, cache_key)
        if existing is not None:
            return existing, True

        from . import runtime_lifecycle

        lock_ctx = (
            runtime_lifecycle.compile_shape_lock(cross_proc_lock_key, blocking=compile_blocking)
            if cross_proc_lock_key is not None
            else contextlib.nullcontext(True)
        )
        with lock_ctx as acquired:
            if not acquired:
                return None, False
            if getattr(model, "_cfg", None) is not None and not hasattr(single_fn, "_fbc_af2_cfg"):
                try:
                    setattr(single_fn, "_fbc_af2_cfg", getattr(model, "_cfg", None))
                except Exception:
                    pass
            vmapped_fn = build_vmapped_validation_fn(single_fn)
            if hasattr(vmapped_fn, "lower"):
                compiled_exec = vmapped_fn.lower(
                    params_arg, model_params, shared_inputs, init_prev, keys_arg
                ).compile()
                runnable = compiled_exec if callable(compiled_exec) else vmapped_fn
            else:
                runnable = vmapped_fn

        with lock:
            cache = _get_vmap_cache(model)
            existing = _vmap_cache_get(cache, cache_key)
            if existing is not None:
                runnable = existing
            else:
                _vmap_cache_set(cache, cache_key, runnable)
        return runnable, True
    finally:
        compile_lock.release()


def _abstract_key_spec_from_model(model: Any, jax_mod, *, batch_size: int, cycles: int, dev: Any):
    """Build abstract ``(B, cycles, *key_shape)`` ``ShapeDtypeStruct`` matching ``model``'s key impl."""
    sample_key = None
    key_fn = getattr(model, "key", None)
    if callable(key_fn):
        # Inspect key impl without mutating model.key when possible.
        key_self = getattr(key_fn, "__self__", None)
        cur_k = getattr(key_self, "key", None) if key_self is not None else None
        if cur_k is not None and hasattr(cur_k, "dtype") and hasattr(cur_k, "shape"):
            sample_key = cur_k
    if sample_key is None:
        sample_key = jax_mod.eval_shape(lambda: jax_mod.random.PRNGKey(0))
    if _is_rbg_key(sample_key):
        return None, sample_key
    spec = _make_abstract_sds(
        jax_mod,
        (int(batch_size), int(cycles), *(int(d) for d in sample_key.shape)),
        sample_key.dtype,
        dev=dev,
    )
    return spec, sample_key


def _batched_params_sds(model: Any, jax_mod, jnp_mod, np_mod, *, batch_size: int, dev: Any) -> tuple[dict[str, Any], tuple]:
    params_spec: dict[str, Any] = {}
    single_spec: dict[str, Any] = {}
    for k, v in model._params.items():
        shape = tuple(int(d) for d in getattr(v, "shape", np_mod.asarray(v).shape))
        dtype = jnp_mod.float32 if k == "seq" else jnp_mod.asarray(v).dtype
        params_spec[k] = _make_abstract_sds(jax_mod, (int(batch_size), *shape), dtype, dev=dev)
        single_spec[k] = _make_abstract_sds(jax_mod, shape, dtype, dev=dev)
    return params_spec, _tree_shape_dtype_sig(single_spec)


@contextlib.contextmanager
def _vmap_prepared_spec_context(
    model: Any,
    *,
    model_num: int,
    num_recycles: int,
    batch_size: int,
    cdu,
):
    """Unified shape-key & callable preparation yielding inside ``extra_msa_ctx`` and ``shuffle_first=False``."""
    jax_mod = cdu.jax
    jnp_mod = cdu.jnp
    np_mod = cdu.np
    dev = jax_mod.devices()[0]
    cycles = max(1, int(num_recycles) + 1)
    pad_n = model_padded_length(model)
    keys_probe, sample_key = _abstract_key_spec_from_model(
        model, jax_mod, batch_size=batch_size, cycles=cycles, dev=dev
    )
    if keys_probe is None:
        yield None
        return

    from . import runtime_lifecycle

    model_params = model._model_params[int(model_num)]
    shared_inputs, is_static_empty, extra_msa_ctx, static_no_dropout = _normalize_shared_inputs_for_vmap(
        model, num_recycles=num_recycles, dev=dev, cdu_mod=cdu
    )
    init_prev_spec, _ = runtime_lifecycle._build_abstract_initial_recycle_state(model, cdu, dev)
    _, single_params_sig = _batched_params_sds(model, jax_mod, jnp_mod, np_mod, batch_size=batch_size, dev=dev)
    single_key_sig = _key_signature(sample_key)
    with extra_msa_ctx, _temporary_shuffle_first_false(model):
        exec_mode, single_fn, _single_jit = _select_single_candidate_callable(
            model,
            num_recycles=num_recycles,
            is_static_empty=is_static_empty,
            static_no_dropout=static_no_dropout,
            cdu_mod=cdu,
        )
        shape_key = _build_shape_key(
            model,
            exec_mode=exec_mode,
            padded_len=pad_n,
            num_recycles=num_recycles,
            is_static_empty=is_static_empty,
            static_no_dropout=static_no_dropout,
            model_params=model_params,
            single_params_sig=single_params_sig,
            single_key_sig=single_key_sig,
            shared_inputs=shared_inputs,
            init_prev=init_prev_spec,
        )
        yield {
            "dev": dev,
            "cycles": cycles,
            "pad_n": pad_n,
            "model_params": model_params,
            "shared_inputs": shared_inputs,
            "is_static_empty": is_static_empty,
            "static_no_dropout": static_no_dropout,
            "init_prev_spec": init_prev_spec,
            "exec_mode": exec_mode,
            "single_fn": single_fn,
            "shape_key": shape_key,
        }


def compile_batched_validation(
    model: Any,
    *,
    model_num: int = 0,
    num_recycles: int | None = None,
    batch_size: int | None = None,
    max_batch_cap: int | None = None,
    compile_blocking: bool = True,
    is_cuda: bool | None = None,
    vram_gib: float | None = None,
    raw_mode: str | int | None = None,
    cdu_mod=None,
) -> bool:
    """Lower and XLA-compile a batched ``jax.vmap`` validation executable via ``ShapeDtypeStruct``.

    Performs ZERO stacked device allocations (no ``jnp.stack``) and shares the exact
    ``shape_key``, per-``shape_key`` compile lock, LRU executable cache, and OOM cap
    table with :func:`run_batched_validation_model`.

    Returns ``True`` when compiled/ready (or not applicable / ``B <= 1``), and
    ``False`` when ``compile_blocking=False`` and another thread/process holds the shape lock.
    """
    cdu = _resolve_cdu(cdu_mod)
    n_rec = int((getattr(model, "opt", None) or {}).get("num_recycles", 0)) if num_recycles is None else int(num_recycles)
    eligible, _reason = supports_batched_validation(model, num_recycles=n_rec, cdu_mod=cdu)
    if not eligible:
        return True

    pad_n = model_padded_length(model)
    if batch_size is None:
        eff_bs = cuda_val_batch_size(
            MAX_EXPLICIT_BATCH_SIZE,
            padded_len=pad_n,
            is_cuda=is_cuda,
            vram_gib=vram_gib,
            raw_mode=raw_mode,
        )
    else:
        eff_bs = max(1, min(MAX_EXPLICIT_BATCH_SIZE, int(batch_size)))
    if max_batch_cap is not None and int(max_batch_cap) >= 1:
        eff_bs = min(eff_bs, int(max_batch_cap))
    if eff_bs <= 1:
        return True

    jax_mod, jnp_mod, np_mod = cdu.jax, cdu.jnp, cdu.np
    with _vmap_prepared_spec_context(
        model, model_num=model_num, num_recycles=n_rec, batch_size=eff_bs, cdu=cdu
    ) as spec:
        if spec is None:
            return True
        dev = spec["dev"]
        cycles = spec["cycles"]
        shape_key = spec["shape_key"]
        lock = _model_lock(model)
        compile_bs = eff_bs
        while compile_bs > 1:
            with lock:
                shape_max_bs = model.__dict__.setdefault("_fbc_cuda_val_shape_max_bs", {})
                compile_bs = min(compile_bs, int(shape_max_bs.get(shape_key, compile_bs)))
            if compile_bs <= 1:
                return True

            cache_key = (shape_key, compile_bs)
            params_spec = keys_spec = _runnable = None
            ready = False
            oom_hit = False
            try:
                params_spec, _ = _batched_params_sds(
                    model, jax_mod, jnp_mod, np_mod, batch_size=compile_bs, dev=dev
                )
                keys_spec, _ = _abstract_key_spec_from_model(
                    model, jax_mod, batch_size=compile_bs, cycles=cycles, dev=dev
                )
                _runnable, ready = _get_or_compile_vmap_executable(
                    model,
                    shape_key=shape_key,
                    width=compile_bs,
                    single_fn=spec["single_fn"],
                    params_arg=params_spec,
                    model_params=spec["model_params"],
                    shared_inputs=spec["shared_inputs"],
                    init_prev=spec["init_prev_spec"],
                    keys_arg=keys_spec,
                    compile_blocking=compile_blocking,
                    cross_proc_lock_key=_cross_process_vmap_lock_key(
                        exec_mode=spec["exec_mode"],
                        padded_len=spec["pad_n"],
                        num_recycles=n_rec,
                        width=compile_bs,
                        is_static_empty=spec["is_static_empty"],
                        static_no_dropout=spec["static_no_dropout"],
                    ),
                )
            except Exception as exc:
                if not is_out_of_memory(exc):
                    raise
                oom_hit = True
            else:
                return ready
            finally:
                params_spec = keys_spec = _runnable = None

            if not oom_hit:
                return ready
            next_width = max(1, compile_bs // 2)
            with lock:
                cache = _get_vmap_cache(model)
                cache.pop(cache_key, None)
                shape_max_bs = model.__dict__.setdefault("_fbc_cuda_val_shape_max_bs", {})
                prev_cap = int(shape_max_bs.get(shape_key, compile_bs))
                shape_max_bs[shape_key] = min(prev_cap, next_width)
            _best_effort_trim_cuda_pool()
            if _is_cuda_backend() if is_cuda is None else bool(is_cuda):
                try:
                    from . import runtime_lifecycle as _rl_cbv

                    _rl_cbv.recover_cuda_oom_tier1()
                except Exception:
                    pass
            print(
                f"CUDA batched validation compile OOM at padded_len={pad_n}, batch_size={compile_bs}; "
                f"lowering cap to batch_size={next_width}",
                flush=True,
            )
            compile_bs = next_width
    return True


def has_in_memory_batched_validation(
    model: Any,
    *,
    model_num: int = 0,
    num_recycles: int | None = None,
    batch_size: int,
    cdu_mod=None,
) -> bool:
    """Return True iff the matching ``(shape_key, eff_width)`` executable is already resident."""
    req_w = max(1, min(MAX_EXPLICIT_BATCH_SIZE, int(batch_size)))
    if req_w <= 1:
        return True
    cdu = _resolve_cdu(cdu_mod)
    n_rec = int((getattr(model, "opt", None) or {}).get("num_recycles", 0)) if num_recycles is None else int(num_recycles)
    eligible, _ = supports_batched_validation(model, num_recycles=n_rec, cdu_mod=cdu)
    if not eligible:
        return True

    with _vmap_prepared_spec_context(
        model, model_num=model_num, num_recycles=n_rec, batch_size=req_w, cdu=cdu
    ) as spec:
        if spec is None:
            return True
        shape_key = spec["shape_key"]
    with _model_lock(model):
        shape_max_bs = model.__dict__.get("_fbc_cuda_val_shape_max_bs") or {}
        eff_w = min(req_w, int(shape_max_bs.get(shape_key, req_w)))
        if eff_w <= 1:
            return True
        cache = model.__dict__.get("_fbc_cuda_vmap_predict_cache")
        return isinstance(cache, dict) and (shape_key, eff_w) in cache


def encode_candidate_seq_params(
    model: Any,
    binder_sequence: str,
    *,
    dev: Any = None,
    cdu_mod=None,
) -> dict[str, Any]:
    """Encode ``binder_sequence`` via ``model.set_seq`` without mutating persistent model state."""
    cdu = _resolve_cdu(cdu_mod)
    jax_mod = cdu.jax
    jnp_mod = cdu.jnp
    target_dev = jax_mod.devices()[0] if dev is None else dev
    seq_clean = re.sub("[^A-Z]", "", str(binder_sequence).upper())

    saved_params = dict(model._params)
    had_bias = "bias" in model._inputs
    saved_bias = model._inputs.get("bias")
    try:
        model.set_seq(seq_clean)
        out_params: dict[str, Any] = {}
        for k, v in model._params.items():
            if k == "seq":
                out_params[k] = jax_mod.device_put(jnp_mod.asarray(v, dtype=jnp_mod.float32), target_dev)
            else:
                out_params[k] = jax_mod.device_put(jnp_mod.asarray(v), target_dev)
        return out_params
    finally:
        model._params = saved_params
        if had_bias:
            model._inputs["bias"] = saved_bias
        else:
            model._inputs.pop("bias", None)


def make_candidate_key_fn(
    model: Any,
    seed: int | None,
    mpnn_design_name: str,
    role: str,
    *,
    cdu_mod=None,
) -> Callable[[], Any]:
    """Build per-candidate deterministic key generator matching ``_bind_trajectory_validation_key``."""
    if seed is None:
        return model.key
    cdu = _resolve_cdu(cdu_mod)
    digest = hashlib.sha256(f"{int(seed)}:{mpnn_design_name}:{role}".encode("utf-8")).hexdigest()[:8]
    return cdu.Key(seed=int(digest, 16) & 0x7FFFFFFF).get


def materialize_colabdesign_aux(
    model: Any,
    loss_i: Any,
    aux_i: Mapping[str, Any],
    *,
    model_num: int,
    num_recycles: int,
) -> dict[str, Any]:
    """Build a ColabDesign-compatible ``aux`` dict (including ``aux['all']`` and ``aux['log']``)."""
    import jax
    import numpy as np

    aux_np = jax.tree_util.tree_map(lambda x: np.asarray(x), dict(aux_i))
    aux_np["loss"] = np.asarray(loss_i)
    aux_np["num_recycles"] = int(num_recycles)

    # Expand axis 0 for aux["all"] (matches np.stack([aux]) in af_design.run() for single model_num).
    aux_all = jax.tree_util.tree_map(lambda x: np.expand_dims(x, axis=0), aux_np)
    aux_out = dict(aux_np)
    aux_out["all"] = aux_all

    losses = aux_out.get("losses") or {}
    log: dict[str, Any] = {k: float(np.asarray(v)) for k, v in losses.items()}
    if "plddt" in losses:
        log["plddt"] = float(1.0 - float(np.asarray(losses["plddt"])))
    elif "plddt" in aux_out:
        log["plddt"] = float(np.mean(np.asarray(aux_out["plddt"])))
    for k in ("loss", "i_ptm", "ptm"):
        if k in aux_out:
            log[k] = float(np.asarray(aux_out[k]))
    log["hard"] = 1.0
    log["soft"] = 0.0
    log["temp"] = 1.0

    args = getattr(model, "_args", None) or {}
    if getattr(model, "protocol", None) == "binder" and bool(args.get("redesign", False)):
        wt = getattr(model, "_wt_aatype", None)
        if wt is not None and isinstance(aux_out.get("seq"), Mapping) and "pseudo" in aux_out["seq"]:
            aatype_pred = np.asarray(aux_out["seq"]["pseudo"]).argmax(-1)
            mask = wt != -1
            if np.any(mask):
                log["seqid"] = float((wt[mask] == aatype_pred[..., mask]).mean())

    log["recycles"] = int(num_recycles)
    log["models"] = [int(model_num)]
    aux_out["log"] = log
    return aux_out


def save_model_pdb_from_aux(model: Any, pdb_path: str, cand_aux: Mapping[str, Any]) -> None:
    """Write ``pdb_path`` from ``cand_aux`` via ``model.save_pdb`` without mutating ``_tmp['best']``."""
    model.aux = dict(cand_aux)
    save_fn = model.save_pdb
    try:
        sig = inspect.signature(save_fn)
        params = sig.parameters
        accepts_kw = any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values())
        if "aux" in params or accepts_kw:
            save_fn(pdb_path, aux=model.aux)
            return
        if "get_best" in params:
            save_fn(pdb_path, get_best=False)
            return
    except (TypeError, ValueError):
        pass
    save_fn(pdb_path)


def run_batched_validation_model(
    model: Any,
    seq_params_list: Sequence[Mapping[str, Any]],
    model_num: int,
    keys_per_candidate: Sequence[Any],
    *,
    num_recycles: int,
    batch_size: int | None = None,
    max_batch_cap: int | None = None,
    is_cuda: bool | None = None,
    vram_gib: float | None = None,
    raw_mode: str | int | None = None,
    cdu_mod=None,
) -> list[tuple[Any, dict[str, Any]]]:
    """Run ``jax.vmap`` batched AF2 validation for one ``model_num`` across ``seq_params_list``.

    Partial tail batches are padded up to static ``B`` by replicating the last real
    candidate (no degenerate zero-norm sequences) and outputs are sliced back strictly
    to the real candidate count ``k <= B``. Automatically downgrades ``B -> max(1, B // 2) -> 1``
    on OOM strictly outside the ``except`` frame.
    """
    n_items = len(seq_params_list)
    if n_items == 0:
        return []
    if len(keys_per_candidate) != n_items:
        raise ValueError(
            f"Expected {n_items} per-candidate key arrays to match seq_params_list, got {len(keys_per_candidate)}."
        )

    cdu = _resolve_cdu(cdu_mod)
    jax_mod = cdu.jax
    jnp_mod = cdu.jnp
    dev = jax_mod.devices()[0]
    n_rec = int(num_recycles)

    from . import val_scan

    pad_n = model_padded_length(model)
    model_params = model._model_params[int(model_num)]
    shared_inputs, is_static_empty, extra_msa_ctx, static_no_dropout = _normalize_shared_inputs_for_vmap(
        model, num_recycles=n_rec, dev=dev, cdu_mod=cdu
    )
    init_prev, _ = cdu._build_initial_recycle_state(model, dev)

    if batch_size is None:
        target_bs = cuda_val_batch_size(
            n_items,
            padded_len=pad_n,
            is_cuda=is_cuda,
            vram_gib=vram_gib,
            raw_mode=raw_mode,
        )
    else:
        target_bs = max(1, min(MAX_EXPLICIT_BATCH_SIZE, int(batch_size)))
    if max_batch_cap is not None and int(max_batch_cap) >= 1:
        target_bs = min(target_bs, int(max_batch_cap))

    # Guard against ineligible models, RBG keys (unsupported under vmap), and singleton inputs.
    eligible, _reason = supports_batched_validation(model, num_recycles=n_rec, cdu_mod=cdu)
    has_rbg = any(_is_rbg_key(k[0] if getattr(k, "ndim", 0) >= 1 else k) for k in keys_per_candidate)
    if (not eligible) or has_rbg or n_items == 1:
        target_bs = 1

    outputs: list[tuple[Any, dict[str, Any]] | None] = [None] * n_items

    with extra_msa_ctx, _temporary_shuffle_first_false(model):
        exec_mode, single_fn, single_jit = _select_single_candidate_callable(
            model,
            num_recycles=n_rec,
            is_static_empty=is_static_empty,
            static_no_dropout=static_no_dropout,
            cdu_mod=cdu,
        )

        def _run_serial_indices(indices: Sequence[int]) -> None:
            from . import runtime_lifecycle as _rl_cbv

            on_cuda_serial = _is_cuda_backend() if is_cuda is None else bool(is_cuda)
            for idx in indices:
                p_i = seq_params_list[idx]
                k_src = keys_per_candidate[idx]

                def _exec_one_serial(_p=p_i, _k=k_src):
                    k_dev = jax_mod.device_put(jnp_mod.asarray(_k), dev)
                    return single_jit(_p, model_params, shared_inputs, init_prev, k_dev)

                def _clear_vmap_cache_on_tier2():
                    with _model_lock(model):
                        vcache = model.__dict__.get("_fbc_cuda_vmap_predict_cache")
                        if isinstance(vcache, dict):
                            vcache.clear()

                loss_i, aux_i = _rl_cbv.run_with_cuda_oom_recovery(
                    _exec_one_serial,
                    stage=f"val_batched_serial(L={pad_n})",
                    on_tier2=_clear_vmap_cache_on_tier2,
                    is_cuda=on_cuda_serial,
                    cdu_mod=cdu,
                )
                loss_i, aux_i = jax_mod.device_get((loss_i, aux_i))
                aux_final = val_scan._finalize_validation_aux(model, aux_i)
                outputs[idx] = (loss_i, aux_final)

        if target_bs <= 1:
            _run_serial_indices(range(n_items))
            return outputs  # type: ignore[return-value]

        sample_k0 = keys_per_candidate[0]
        single_k_elem = sample_k0[0] if getattr(sample_k0, "ndim", 0) >= 1 else sample_k0
        shape_key = _build_shape_key(
            model,
            exec_mode=exec_mode,
            padded_len=pad_n,
            num_recycles=n_rec,
            is_static_empty=is_static_empty,
            static_no_dropout=static_no_dropout,
            model_params=model_params,
            single_params_sig=_tree_shape_dtype_sig(seq_params_list[0]),
            single_key_sig=_key_signature(single_k_elem),
            shared_inputs=shared_inputs,
            init_prev=init_prev,
        )
        lock = _model_lock(model)

        def _run_chunk(chunk: list[int], width: int) -> None:
            real_count = len(chunk)
            if real_count == 0:
                return
            with lock:
                shape_max_bs = model.__dict__.setdefault("_fbc_cuda_val_shape_max_bs", {})
                learned_cap = int(shape_max_bs.get(shape_key, width))
            eff_width = min(width, learned_cap)
            if real_count == 1 or eff_width <= 1:
                _run_serial_indices(chunk)
                return
            if real_count > eff_width:
                for sub_start in range(0, real_count, eff_width):
                    _run_chunk(chunk[sub_start : sub_start + eff_width], eff_width)
                return

            pad_count = eff_width - real_count
            padded_chunk = list(chunk) + ([chunk[-1]] * pad_count)
            cache_key = (shape_key, eff_width)

            b_params = b_keys = runnable = b_loss = b_aux = None
            chunk_results: list[tuple[int, tuple[Any, dict[str, Any]]]] | None = None
            oom_hit = False
            try:
                b_params = jax_mod.tree_util.tree_map(
                    lambda *xs: jax_mod.device_put(jnp_mod.stack(xs, axis=0), dev),
                    *(seq_params_list[idx] for idx in padded_chunk),
                )
                b_keys = jax_mod.device_put(
                    jnp_mod.stack([keys_per_candidate[idx] for idx in padded_chunk], axis=0),
                    dev,
                )
                runnable, _ready = _get_or_compile_vmap_executable(
                    model,
                    shape_key=shape_key,
                    width=eff_width,
                    single_fn=single_fn,
                    params_arg=b_params,
                    model_params=model_params,
                    shared_inputs=shared_inputs,
                    init_prev=init_prev,
                    keys_arg=b_keys,
                    compile_blocking=True,
                    cross_proc_lock_key=_cross_process_vmap_lock_key(
                        exec_mode=exec_mode,
                        padded_len=pad_n,
                        num_recycles=n_rec,
                        width=eff_width,
                        is_static_empty=is_static_empty,
                        static_no_dropout=static_no_dropout,
                    ),
                )
                assert runnable is not None
                b_loss, b_aux = runnable(b_params, model_params, shared_inputs, init_prev, b_keys)
                b_loss_host, b_aux_host = jax_mod.device_get((b_loss, b_aux))
                chunk_results = []
                for local_i, orig_idx in enumerate(chunk):
                    loss_i = b_loss_host[local_i]
                    aux_i = jax_mod.tree_util.tree_map(lambda x, idx=local_i: x[idx], b_aux_host)
                    aux_final = val_scan._finalize_validation_aux(model, aux_i)
                    chunk_results.append((orig_idx, (loss_i, aux_final)))
            except Exception as exc:
                if not is_out_of_memory(exc):
                    raise
                oom_hit = True
            else:
                for orig_idx, res in chunk_results:
                    outputs[orig_idx] = res
                return
            finally:
                b_params = b_keys = runnable = b_loss = b_aux = chunk_results = None

            if not oom_hit:
                return
            next_width = max(1, eff_width // 2)
            with lock:
                cache = _get_vmap_cache(model)
                cache.pop(cache_key, None)
                shape_max_bs = model.__dict__.setdefault("_fbc_cuda_val_shape_max_bs", {})
                prev_cap = int(shape_max_bs.get(shape_key, eff_width))
                shape_max_bs[shape_key] = min(prev_cap, next_width)
            _best_effort_trim_cuda_pool()
            if _is_cuda_backend() if is_cuda is None else bool(is_cuda):
                try:
                    from . import runtime_lifecycle as _rl_cbv

                    _rl_cbv.recover_cuda_oom_tier1()
                except Exception:
                    pass
            print(
                f"CUDA batched validation OOM at padded_len={pad_n}, batch_size={eff_width}; "
                f"lowering to batch_size={next_width}",
                flush=True,
            )
            if next_width <= 1:
                _run_serial_indices(chunk)
            else:
                for sub_start in range(0, real_count, next_width):
                    _run_chunk(chunk[sub_start : sub_start + next_width], next_width)

        all_indices = list(range(n_items))
        pos = 0
        while pos < n_items:
            with lock:
                shape_max_bs = model.__dict__.setdefault("_fbc_cuda_val_shape_max_bs", {})
                cur_bs = min(target_bs, int(shape_max_bs.get(shape_key, target_bs)))
            if cur_bs <= 1:
                _run_serial_indices(all_indices[pos:])
                break
            chunk = all_indices[pos : pos + cur_bs]
            pos += len(chunk)
            _run_chunk(chunk, cur_bs)

    if any(out is None for out in outputs):
        raise RuntimeError("CUDA batched validation failed to populate every output slot.")
    return outputs  # type: ignore[return-value]
