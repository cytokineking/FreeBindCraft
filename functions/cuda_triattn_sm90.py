# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Hopper SM90 cuDNN WGMMA TriangleAttention, TriAttn-only chunk_b, and kv_perm compaction.

Implements the calibrated CUDA TriangleAttention dispatch & execution path:
  - Architecture & length gating (``FREEBINDCRAFT_CUDA_TRI_ATTN_BACKEND=auto|cueq|cudnn_sm90``,
    ``FREEBINDCRAFT_CUDA_TRI_ATTN_SM90_MIN_LEN``, default ``384``):
      * ``auto`` routes strictly to cuDNN WGMMA when ``cc == (9, 0)`` (Hopper H100/H200)
        AND ``n_qo >= min_len`` (default ``384``, avoiding the measured ``-13.44%`` H100
        regression at ``N=192``) AND VRAM workspace fits (unchunked or via ``chunk_b``).
      * Ampere (SM80), Ada (SM89), Blackwell (SM100/SM120), and ``N < 384`` stay on
        ``cueq_tri_attn`` under ``auto``.
  - Zero-transpose BTNH ``(B, S, H, D)`` path consuming packed QKVG GEMM outputs directly
    (NEVER uses the reverted ``head_major_all`` / ``head_major_qkv_flat_out`` layouts).
  - Broadcast bias ``(1, H, S, S)`` + ``key_value_seq_lengths`` + dead-row guard
    (``safe_kvl = max(kvl, 1)`` + output zero-masking) so neither forward nor backward
    leaks NaNs or ``dBias`` from all-masked rows.
  - ``custom_vjp`` + ``jax.custom_batching.sequential_vmap`` wrapper so ``jax.vmap``
    batched validation preserves ``(1, H, S, S)`` broadcast bias rank constraints with
    zero cross-lane leakage.
  - ``is_contiguous_prefix_mask`` zero-gather fast path + ``kv_perm`` compaction for
    interior-gap masks (compacting only K/V/mask/bias-last-axis via ``unique_indices=True``
    while keeping Q/gate/output/residual in logical order).
  - TriAttn-only outer-batch chunking (``chunk_b in {256, 128}`` via ``jax.lax.scan`` +
    exact remainder slice) controlled by VRAM caps (``20%`` backward ``fmha_dbias``,
    ``15%`` forward-only) or ``FREEBINDCRAFT_CUDA_TRI_ATTN_CHUNK_B=auto|0|128|256``.

Zero heavy top-level imports so policy/signature helpers can be queried without
initializing JAX, Haiku, or ColabDesign.
"""
from __future__ import annotations

from collections.abc import Mapping
import contextlib
import contextvars
import functools
import math
import os
from typing import Any, Callable
import warnings

TRI_ATTN_BACKEND_ENV = "FREEBINDCRAFT_CUDA_TRI_ATTN_BACKEND"
TRI_ATTN_SM90_MIN_LEN_ENV = "FREEBINDCRAFT_CUDA_TRI_ATTN_SM90_MIN_LEN"
TRI_ATTN_CHUNK_B_ENV = "FREEBINDCRAFT_CUDA_TRI_ATTN_CHUNK_B"

VALID_TRI_ATTN_BACKENDS: frozenset[str] = frozenset({"auto", "cueq", "cudnn_sm90"})
VALID_TRI_ATTN_CHUNK_B_VALUES: tuple[int, ...] = (128, 256)

DEFAULT_SM90_MIN_LEN: int = 384
MIN_SM90_CUDNN_SEQ_LEN: int = 16

# Calibrated VRAM-gated unchunked/chunked length ceilings for Hopper SM90 cuDNN WGMMA
# triangle attention in "auto" mode (H100 80GB SXM/NVL live sweeps):
#   +0.82 GiB @ N=480, +1.74 GiB @ N=640, +14.77 GiB @ N=1280 unchunked,
#   +3.13 GiB @ N=1280 chunk_b=256 -> 42.74 GiB peak on 80 GB H100 SXM.
CUDA_SM90_CUDNN_TRI_MAX_LEN_TIERS_GIB: tuple[tuple[float, int], ...] = (
    (16.0, 480),
    (22.0, 640),
    (42.0, 768),
    (56.0, 1280),
)

# Max fraction of effective VRAM budget permitted for estimated O(B*H*S^2) BF16
# cuDNN fmha_dbias workspace in differentiable backward mode.
SM90_CUDNN_TRI_BWD_WORKSPACE_VRAM_FRAC: float = 0.20
# Forward-only validation allocates no backward dBias workspace; apply separate
# forward cap allowing N=1280 unchunked on >=40 GiB Hopper GPUs.
SM90_CUDNN_TRI_FWD_WORKSPACE_VRAM_FRAC: float = 0.15
SM90_CUDNN_TRI_FWD_MIN_GIB_1280: float = 40.0
# Preferred outer-batch chunk sizes for TriangleAttention-only scan sharding.
SM90_CUDNN_TRI_CHUNK_B_LADDER: tuple[int, ...] = (256, 128)

_FALSE_VALUES: frozenset[str] = frozenset({"0", "false", "f", "no", "n", "off"})

_CTX_TRI_ATTN_CONTIGUOUS_PREFIX: contextvars.ContextVar[bool | None] = contextvars.ContextVar(
    "_fbc_tri_attn_contiguous_prefix", default=None
)
_CTX_TRI_ATTN_KV_PERM: contextvars.ContextVar[Any] = contextvars.ContextVar(
    "_fbc_tri_attn_kv_perm", default=None
)


def _gc_get(global_config: Any, key: str, default: Any = None) -> Any:
    if global_config is None:
        return default
    if isinstance(global_config, Mapping) or hasattr(global_config, "get"):
        try:
            return global_config.get(key, default)
        except Exception:
            pass
    return getattr(global_config, key, default)


def _is_validation_mode_config(global_config: Any) -> bool:
    return bool(
        _gc_get(global_config, "fbc_val_only", False)
        or _gc_get(global_config, "validation_mode", False)
    )


def _is_bf16_or_fp16_dtype(dtype: Any) -> bool:
    if dtype is None:
        return False
    name = getattr(dtype, "name", None)
    if isinstance(name, str):
        return name.strip().lower() in ("bfloat16", "bf16", "float16", "fp16", "f16")
    type_name = getattr(dtype, "__name__", None)
    if isinstance(type_name, str):
        return type_name.strip().lower() in ("bfloat16", "bf16", "float16", "fp16", "f16")
    return str(dtype).strip().lower() in ("bfloat16", "bf16", "float16", "fp16", "f16")


@contextlib.contextmanager
def tri_attn_mask_context(
    *,
    contiguous_prefix: bool | None = None,
    kv_perm: Any = None,
):
    """Scoped declaration of mask layout for TriangleAttention calls.

    Use ``contiguous_prefix=True`` for verified right-padded prefix masks (zero-gather
    fast path) or ``kv_perm=<int32[S]>`` for interior-gap masks.
    """
    tok_prefix = _CTX_TRI_ATTN_CONTIGUOUS_PREFIX.set(contiguous_prefix)
    tok_perm = _CTX_TRI_ATTN_KV_PERM.set(kv_perm)
    try:
        yield
    finally:
        _CTX_TRI_ATTN_KV_PERM.reset(tok_perm)
        _CTX_TRI_ATTN_CONTIGUOUS_PREFIX.reset(tok_prefix)


def tri_attn_backend_mode(
    *,
    environ: Mapping[str, str] | None = None,
    warn: bool = True,
) -> str:
    """Resolve ``FREEBINDCRAFT_CUDA_TRI_ATTN_BACKEND`` to ``'auto'``, ``'cueq'``, or ``'cudnn_sm90'``."""
    env = os.environ if environ is None else environ
    raw = str(env.get(TRI_ATTN_BACKEND_ENV, "auto") or "").strip().lower()
    if not raw or raw == "auto":
        # Honor the documented FREEBINDCRAFT_CUDA_FLASH_ATTN=cueq override unless
        # FREEBINDCRAFT_CUDA_TRI_ATTN_BACKEND explicitly requested another backend.
        flash_pref = str(env.get("FREEBINDCRAFT_CUDA_FLASH_ATTN", "") or "").strip().lower()
        if flash_pref in ("cueq", "cuequivariance"):
            return "cueq"
        return "auto"
    if raw in ("cueq", "cuequivariance"):
        return "cueq"
    if raw == "cudnn_sm90":
        return "cudnn_sm90"
    if warn:
        warnings.warn(
            f"Unknown {TRI_ATTN_BACKEND_ENV}={raw!r} (expected 'auto', 'cueq', or 'cudnn_sm90'); "
            "failing closed to 'cueq'.",
            RuntimeWarning,
        )
    return "cueq"


def resolve_sm90_min_len(
    *,
    environ: Mapping[str, str] | None = None,
    warn: bool = True,
) -> tuple[int, bool]:
    """Parse ``FREEBINDCRAFT_CUDA_TRI_ATTN_SM90_MIN_LEN`` -> ``(min_len, is_explicit)``."""
    env = os.environ if environ is None else environ
    raw = str(env.get(TRI_ATTN_SM90_MIN_LEN_ENV, "") or "").strip()
    if not raw:
        return DEFAULT_SM90_MIN_LEN, False
    try:
        val = int(raw)
    except ValueError:
        if warn:
            warnings.warn(
                f"Invalid integer {TRI_ATTN_SM90_MIN_LEN_ENV}={raw!r}; using default {DEFAULT_SM90_MIN_LEN}.",
                RuntimeWarning,
            )
        return DEFAULT_SM90_MIN_LEN, False
    if val <= 0:
        if warn:
            warnings.warn(
                f"Non-positive {TRI_ATTN_SM90_MIN_LEN_ENV}={raw!r}; using default {DEFAULT_SM90_MIN_LEN}.",
                RuntimeWarning,
            )
        return DEFAULT_SM90_MIN_LEN, False
    if val < MIN_SM90_CUDNN_SEQ_LEN:
        if warn:
            warnings.warn(
                f"{TRI_ATTN_SM90_MIN_LEN_ENV}={val} is below minimum supported length "
                f"{MIN_SM90_CUDNN_SEQ_LEN}; clamping to {MIN_SM90_CUDNN_SEQ_LEN}.",
                RuntimeWarning,
            )
        return MIN_SM90_CUDNN_SEQ_LEN, True
    return val, True


def resolve_tri_attn_chunk_b_override(
    *,
    environ: Mapping[str, str] | None = None,
    warn: bool = True,
) -> str | int:
    """Resolve ``FREEBINDCRAFT_CUDA_TRI_ATTN_CHUNK_B`` into ``'auto'``, ``0``, ``128``, or ``256``."""
    env = os.environ if environ is None else environ
    raw = str(env.get(TRI_ATTN_CHUNK_B_ENV, "auto") or "").strip().lower()
    if not raw or raw == "auto":
        return "auto"
    if raw in _FALSE_VALUES or raw == "none":
        return 0
    try:
        parsed = int(raw)
        if parsed == 0:
            return 0
        if parsed in VALID_TRI_ATTN_CHUNK_B_VALUES:
            return parsed
    except ValueError:
        pass
    if warn:
        warnings.warn(
            f"Invalid {TRI_ATTN_CHUNK_B_ENV}={raw!r} (expected 'auto', '0', '128', or '256'); "
            "falling back to 'auto'.",
            RuntimeWarning,
        )
    return "auto"


def resolve_tri_attn_policy_signature(
    *,
    is_cuda: bool,
    environ: Mapping[str, str] | None = None,
) -> tuple[str, int, str | int]:
    """Return canonical hashable signature ``(backend, sm90_min_len, chunk_b)`` for compile keys.

    Pure-stdlib only (zero JAX/CUDA runtime imports). Deterministic across non-CUDA
    backends regardless of whether ``functions.cuda_utils`` is imported.
    """
    env = os.environ if environ is None else environ
    if (
        not is_cuda
        or str(env.get("FREEBINDCRAFT_CUDA_FAST_KERNELS", "1")).strip().lower() in _FALSE_VALUES
        or str(env.get("FREEBINDCRAFT_CUDA_FLASH_ATTN", "1")).strip().lower() in _FALSE_VALUES
    ):
        return ("stock", DEFAULT_SM90_MIN_LEN, 0)
    backend = tri_attn_backend_mode(environ=env, warn=False)
    min_len, min_len_explicit = resolve_sm90_min_len(environ=env, warn=False)
    eff_min_len = (
        MIN_SM90_CUDNN_SEQ_LEN
        if (backend == "cudnn_sm90" and not min_len_explicit)
        else min_len
    )
    chunk_b = resolve_tri_attn_chunk_b_override(environ=env, warn=False)
    return (backend, eff_min_len, chunk_b)


def _query_cuda_cc() -> tuple[int, int]:
    try:
        from . import cuda_utils
        return cuda_utils._cuda_compute_capability()
    except Exception:
        return (0, 0)


def _query_effective_vram_gib() -> float:
    try:
        from . import cuda_utils
        return float(cuda_utils._effective_gpu_vram_gib())
    except Exception:
        return 0.0


def sm90_cudnn_tri_attn_max_len(
    effective_vram_gib: float | None = None,
    *,
    validation_mode: bool = False,
) -> int:
    """Return VRAM-gated max sequence length for SM90 cuDNN triangle attention in ``'auto'`` mode."""
    gib = _query_effective_vram_gib() if effective_vram_gib is None else float(effective_vram_gib)
    if not math.isfinite(gib) or gib <= 0.0:
        return 0
    cap = 0
    for min_gib, max_len in CUDA_SM90_CUDNN_TRI_MAX_LEN_TIERS_GIB:
        if gib >= min_gib:
            cap = max_len
    if validation_mode and gib >= SM90_CUDNN_TRI_FWD_MIN_GIB_1280:
        cap = max(cap, 1280)
    return cap


def sm90_cudnn_tri_attn_workspace_gib(
    bsz: int,
    num_head: int,
    n_qo: int,
    n_kv: int,
    *,
    validation_mode: bool = False,
) -> float:
    """Estimate cuDNN SDPA workspace in GiB (2 B/elem backward ``fmha_dbias``, 0.5 B/elem forward)."""
    bytes_per_elem = 0.5 if validation_mode else 2.0
    return (float(bsz) * float(num_head) * float(n_qo) * float(n_kv) * bytes_per_elem) / (1024.0 ** 3)


def sm90_cudnn_tri_attn_fits_vram(
    bsz: int,
    num_head: int,
    n_qo: int,
    n_kv: int,
    *,
    effective_vram_gib: float | None = None,
    validation_mode: bool = False,
) -> bool:
    """Return True if the estimated cuDNN SDPA workspace fits the VRAM budget.

    Differentiable backward runs budget the BF16 ``fmha_dbias`` workspace
    (``B * H * n_qo * n_kv * 2`` bytes <= ``0.20 * vram``). Forward-only validation
    runs allocate no backward ``dBias`` buffer and apply a ``0.15 * vram`` forward
    cap (``0.5 B/elem`` conservative scratch, allowing ``N=1280`` unchunked on
    ``>= 40 GiB`` Hopper GPUs).
    """
    gib = _query_effective_vram_gib() if effective_vram_gib is None else float(effective_vram_gib)
    if not math.isfinite(gib) or gib <= 0.0:
        return False
    if max(int(n_qo), int(n_kv)) > sm90_cudnn_tri_attn_max_len(gib, validation_mode=validation_mode):
        return False
    ws_gib = sm90_cudnn_tri_attn_workspace_gib(
        bsz, num_head, n_qo, n_kv, validation_mode=validation_mode
    )
    frac = (
        SM90_CUDNN_TRI_FWD_WORKSPACE_VRAM_FRAC
        if validation_mode
        else SM90_CUDNN_TRI_BWD_WORKSPACE_VRAM_FRAC
    )
    return ws_gib <= frac * gib


def resolve_sm90_cudnn_tri_attn_chunk_b(
    bsz: int,
    num_head: int,
    n_qo: int,
    n_kv: int,
    *,
    validation_mode: bool = False,
    effective_vram_gib: float | None = None,
) -> int | None:
    """Return outer-batch chunk size for SM90 cuDNN ``TriangleAttention``.

    Returns:
      - ``None`` when ``(bsz, num_head, n_qo, n_kv)`` fits unchunked.
      - ``256`` or ``128`` when outer-batch chunking fits within the VRAM budget
        (keeping ``TriMul``, ``PairTransition``, and QKVG projections unchunked).
      - ``0`` when even ``chunk_b=128`` does not fit (caller falls back to ``cueq``).
    """
    gib = _query_effective_vram_gib() if effective_vram_gib is None else float(effective_vram_gib)
    if not math.isfinite(gib) or gib <= 0.0:
        return 0
    if sm90_cudnn_tri_attn_fits_vram(
        bsz, num_head, n_qo, n_kv, effective_vram_gib=gib, validation_mode=validation_mode
    ):
        return None
    if max(int(n_qo), int(n_kv)) > sm90_cudnn_tri_attn_max_len(gib, validation_mode=validation_mode):
        return 0
    for chunk_b in SM90_CUDNN_TRI_CHUNK_B_LADDER:
        if chunk_b < int(bsz) and sm90_cudnn_tri_attn_fits_vram(
            chunk_b, num_head, n_qo, n_kv, effective_vram_gib=gib, validation_mode=validation_mode
        ):
            return chunk_b
    return 0


def resolve_tri_attn_dispatch(
    *,
    bsz: int,
    n_qo: int,
    n_kv: int,
    num_head: int,
    kd: int,
    dtype: Any,
    has_nonbatched_bias: bool,
    bias_shape: tuple[int, ...],
    nonbatched_bias_shape: tuple[int, ...] | None,
    has_prefix_mask: bool = False,
    has_kv_perm: bool = False,
    validation_mode: bool = False,
    cc: tuple[int, int] | None = None,
    effective_vram_gib: float | None = None,
    environ: Mapping[str, str] | None = None,
) -> tuple[str, int | None]:
    """Atomically resolve ``(backend, batch_chunk)`` for TriangleAttention.

    Returns ``(backend, batch_chunk)`` where:
      - ``backend`` is ``'cudnn_sm90'`` or ``'cueq'``
      - ``batch_chunk`` is ``None`` (unchunked) or ``128`` / ``256`` (TriAttn-only scan).
    """
    req_backend = tri_attn_backend_mode(environ=environ)
    chunk_override = resolve_tri_attn_chunk_b_override(environ=environ)
    min_len, min_len_explicit = resolve_sm90_min_len(environ=environ)

    def _cueq_fallback() -> tuple[str, int | None]:
        if isinstance(chunk_override, int) and chunk_override > 0 and chunk_override < int(bsz):
            return "cueq", int(chunk_override)
        return "cueq", None

    if req_backend == "cueq":
        return _cueq_fallback()

    if not (has_prefix_mask or has_kv_perm):
        return _cueq_fallback()
    if not has_nonbatched_bias or not _is_bf16_or_fp16_dtype(dtype):
        return _cueq_fallback()
    if not (
        int(bsz) >= 32
        and int(n_qo) == int(n_kv)
        and int(n_qo) >= MIN_SM90_CUDNN_SEQ_LEN
        and (int(n_qo) % 8 == 0)
        and int(kd) in (16, 32)
        and len(bias_shape) == 4
        and int(bias_shape[1]) == 1
        and int(bias_shape[2]) == 1
        and int(bias_shape[3]) == int(n_kv)
        and int(bias_shape[0]) in (1, int(bsz))
        and nonbatched_bias_shape == (int(num_head), int(n_qo), int(n_kv))
    ):
        return _cueq_fallback()

    eff_cc = _query_cuda_cc() if cc is None else (int(cc[0]), int(cc[1]))

    if req_backend == "auto":
        # HARD GATE: strictly Hopper SM90 (cc == (9, 0)) and n_qo >= min_len (default 384).
        if eff_cc != (9, 0) or int(n_qo) < int(min_len):
            return _cueq_fallback()
        gib = _query_effective_vram_gib() if effective_vram_gib is None else float(effective_vram_gib)
        if chunk_override == "auto":
            resolved = resolve_sm90_cudnn_tri_attn_chunk_b(
                bsz, num_head, n_qo, n_kv,
                validation_mode=validation_mode,
                effective_vram_gib=gib,
            )
            if resolved == 0:
                return _cueq_fallback()
            return "cudnn_sm90", resolved
        if chunk_override == 0:
            if sm90_cudnn_tri_attn_fits_vram(
                bsz, num_head, n_qo, n_kv,
                effective_vram_gib=gib,
                validation_mode=validation_mode,
            ):
                return "cudnn_sm90", None
            return _cueq_fallback()
        # Explicit chunk_b in {128, 256} under auto backend: check VRAM for eff_b.
        eff_b = min(int(bsz), int(chunk_override))
        if sm90_cudnn_tri_attn_fits_vram(
            eff_b, num_head, n_qo, n_kv,
            effective_vram_gib=gib,
            validation_mode=validation_mode,
        ):
            return "cudnn_sm90", (int(chunk_override) if int(chunk_override) < int(bsz) else None)
        return _cueq_fallback()

    # Explicit "cudnn_sm90": block Volta/Turing (sm_70/sm_75) which lack BF16 FlashAttention;
    # allow Hopper, Blackwell, Ada, Ampere, and (0, 0) in mocked CPU tests.
    if eff_cc[0] > 0 and eff_cc[0] < 8:
        return _cueq_fallback()
    eff_min_len = int(min_len) if min_len_explicit else MIN_SM90_CUDNN_SEQ_LEN
    if int(n_qo) < eff_min_len:
        return _cueq_fallback()

    if chunk_override == 0:
        return "cudnn_sm90", None
    if isinstance(chunk_override, int) and chunk_override > 0:
        return "cudnn_sm90", (int(chunk_override) if int(chunk_override) < int(bsz) else None)

    # Explicit cudnn_sm90 with chunk_b="auto": apply VRAM chunk_b when VRAM is known.
    gib = _query_effective_vram_gib() if effective_vram_gib is None else float(effective_vram_gib)
    if math.isfinite(gib) and gib > 0.0:
        resolved = resolve_sm90_cudnn_tri_attn_chunk_b(
            bsz, num_head, n_qo, n_kv,
            validation_mode=validation_mode,
            effective_vram_gib=gib,
        )
        if resolved is None:
            return "cudnn_sm90", None
        if resolved > 0:
            return "cudnn_sm90", int(resolved)
        # Even chunk_b=128 exceeded auto heuristic, but user explicitly forced cudnn_sm90:
        return "cudnn_sm90", (128 if 128 < int(bsz) else None)
    return "cudnn_sm90", None


def _host_valid_mask(mask: Any, *, is_additive_bias: bool = False):
    """Convert a non-tracer 1D/2D host mask array to bool ndarray, or return None if invalid."""
    if mask is None:
        return None
    import jax
    import numpy as np

    if isinstance(mask, jax.core.Tracer):
        return None
    try:
        arr = np.asarray(mask)
    except Exception:
        return None
    if arr.ndim not in (1, 2) or arr.size == 0:
        return None
    if arr.dtype == np.bool_:
        return arr
    if np.issubdtype(arr.dtype, np.number):
        if np.issubdtype(arr.dtype, np.floating) and not np.all(np.isfinite(arr)):
            return None
        threshold = -1e4 if is_additive_bias else 0
        return arr > threshold
    return None


def is_contiguous_prefix_mask(mask: Any, *, is_additive_bias: bool = False) -> bool:
    """Host-side check that a 1D seq_mask or 2D pair_mask has only contiguous right-padded prefixes.

    Returns ``False`` on JAX tracers, empty/non-1D/2D inputs, non-finite values, or
    any interior gap (``False`` followed by ``True``). For 2D masks, checks both rows
    and columns so both ``per_row`` and ``per_column`` TriangleAttention are gap-free.
    """
    import numpy as np

    valid = _host_valid_mask(mask, is_additive_bias=is_additive_bias)
    if valid is None:
        return False
    if valid.ndim == 1:
        return bool(valid.shape[0] <= 1 or np.all(valid[:-1] | ~valid[1:]))
    rows_ok = valid.shape[1] <= 1 or bool(np.all(valid[:, :-1] | ~valid[:, 1:]))
    cols_ok = valid.shape[0] <= 1 or bool(np.all(valid[:-1, :] | ~valid[1:, :]))
    return rows_ok and cols_ok


def analyze_prefix_or_kv_perm(
    mask: Any,
    *,
    is_additive_bias: bool = False,
) -> tuple[bool, bool, Any]:
    """Classify a 1D seq_mask (or 2D pair_mask) for SM90 cuDNN triangle attention.

    Returns ``(is_contiguous_prefix, needs_kv_perm, kv_perm_int32_or_none)``:
      - Contiguous right-padded prefix: ``(True, False, None)`` (zero-gather fast path).
      - 1D mask with interior gap(s): ``(False, True, perm)`` where
        ``perm = concat(live_indices, pad_indices)`` is a stable ``int32[S]`` bijection
        (relative order preserved within live and padded groups).
      - Non-factorizable 2D gap mask, tracer, empty, non-finite, or wrong rank:
        ``(False, False, None)``.
    """
    import numpy as np

    valid = _host_valid_mask(mask, is_additive_bias=is_additive_bias)
    if valid is None:
        return False, False, None
    if valid.ndim == 2:
        rows_ok = valid.shape[1] <= 1 or bool(np.all(valid[:, :-1] | ~valid[:, 1:]))
        cols_ok = valid.shape[0] <= 1 or bool(np.all(valid[:-1, :] | ~valid[1:, :]))
        if rows_ok and cols_ok:
            return True, False, None
        return False, False, None
    if valid.shape[0] <= 1 or bool(np.all(valid[:-1] | ~valid[1:])):
        return True, False, None
    live_idx = np.flatnonzero(valid).astype(np.int32)
    pad_idx = np.flatnonzero(~valid).astype(np.int32)
    return False, True, np.concatenate([live_idx, pad_idx], axis=0)


def analyze_2d_factorizable_kv_perm(
    mask_2d: Any,
    *,
    is_additive_bias: bool = False,
) -> tuple[bool, bool, Any]:
    """Classify a concrete 2D ``[B, S]`` mask as contiguous prefix or shared-1D ``kv_perm``.

    Accepts 2D masks where every live (non-all-False) row shares the exact same 1D
    key mask pattern (e.g. ``seq_mask[:, None] * seq_mask[None, :]`` with interior
    gaps), returning ``(False, True, perm)``; fails closed ``(False, False, None)``
    on genuinely non-factorizable 2D masks (such as per-chain block-diagonal masks).
    """
    import numpy as np

    valid = _host_valid_mask(mask_2d, is_additive_bias=is_additive_bias)
    if valid is None:
        return False, False, None
    if valid.ndim == 1:
        return analyze_prefix_or_kv_perm(valid, is_additive_bias=False)
    rows_ok = valid.shape[1] <= 1 or bool(np.all(valid[:, :-1] | ~valid[:, 1:]))
    if rows_ok:
        return True, False, None
    row_has_valid = np.any(valid, axis=1)
    live_rows = valid[row_has_valid]
    if live_rows.shape[0] == 0:
        return True, False, None
    ref_row = live_rows[0]
    if not bool(np.all(live_rows == ref_row[None, :])):
        return False, False, None
    return analyze_prefix_or_kv_perm(ref_row, is_additive_bias=False)


def compute_kv_perm_from_mask_1d(mask_1d: Any, *, is_additive_bias: bool = False):
    """Pure-JAX helper returning a stable ``int32[S]`` bijection ``concat(live, pad)``."""
    import jax.numpy as jnp

    arr = jnp.asarray(mask_1d)
    if arr.ndim != 1:
        raise ValueError(f"Expected 1D mask_1d, got shape {arr.shape}")
    if arr.dtype == jnp.bool_:
        valid = arr
    else:
        threshold = -1e4 if is_additive_bias else 0
        valid = arr > threshold
    # Sort False (0 = live) before True (1 = pad) stably to preserve relative order.
    return jnp.argsort((~valid).astype(jnp.int32), stable=True).astype(jnp.int32)


def pure_jax_sdpa_ref(
    q,
    k,
    v,
    *,
    bias=None,
    key_value_seq_lengths=None,
    scale: float = 1.0,
    implementation: str | None = None,
):
    """Pure-JAX FP32-accumulated reference matching ``jax.nn.dot_product_attention`` BTNH contract.

    Shapes:
      - ``q``: ``(B, S_qo, H, D)``
      - ``k, v``: ``(B, S_kv, H, D)``
      - ``bias``: optional ``(1_or_B, H, S_qo, S_kv)``
      - ``key_value_seq_lengths``: optional ``(B,)`` int32
    """
    del implementation
    import jax
    import jax.numpy as jnp

    qf = q.astype(jnp.float32) * float(scale)
    kf = k.astype(jnp.float32)
    vf = v.astype(jnp.float32)
    logits = jnp.einsum("bqhd,bkhd->bhqk", qf, kf)
    if bias is not None:
        logits = logits + bias.astype(jnp.float32)
    if key_value_seq_lengths is not None:
        s_kv = int(k.shape[1])
        k_idx = jnp.arange(s_kv, dtype=jnp.int32)[None, None, None, :]
        kvl_mask = k_idx < key_value_seq_lengths[:, None, None, None]
        logits = jnp.where(kvl_mask, logits, jnp.float32(-1e9))
    weights = jax.nn.softmax(logits, axis=-1)
    out = jnp.einsum("bhqk,bkhd->bqhd", weights, vf)
    return out.astype(q.dtype)


def _cudnn_sm90_tri_attn_raw(
    q,
    k,
    v,
    tri_bias,
    kvl,
    *,
    scale: float,
    implementation: str,
    attn_fn: Callable[..., Any] | None = None,
):
    if attn_fn is not None:
        return attn_fn(
            q,
            k,
            v,
            bias=tri_bias,
            key_value_seq_lengths=kvl,
            scale=scale,
            implementation=implementation,
        )
    import jax

    return jax.nn.dot_product_attention(
        q,
        k,
        v,
        bias=tri_bias,
        key_value_seq_lengths=kvl,
        scale=scale,
        implementation=implementation,
    )


def _build_sm90_cudnn_tri_attn_op(
    scale: float,
    implementation: str,
    attn_fn: Callable[..., Any] | None = None,
):
    """Build a ``custom_vjp`` + ``sequential_vmap`` wrapper around cuDNN SDPA tri-attention.

    Unbatched calls invoke attention once in forward and once in backward (saving the VJP
    closure rather than recomputing forward). Under ``jax.vmap``, ``sequential_vmap`` peels
    the vmap axis(es) lane-by-lane so JAX 0.11's cuDNN batcher never fails reshaping
    ``(T, 1, H, S, S)`` to ``(T*B, H, S, S)`` or tiles a shared ``(1, H, S, S)`` bias across
    ``T*B``, preserving exact ``(T, 1, H, S, S)`` ``dBias`` and zero cross-lane leakage.
    """
    import jax
    from jax import custom_batching

    @custom_batching.sequential_vmap
    def _fwd_only(q, k, v, tri_bias, kvl):
        return _cudnn_sm90_tri_attn_raw(
            q, k, v, tri_bias, kvl,
            scale=scale, implementation=implementation, attn_fn=attn_fn,
        )

    @custom_batching.sequential_vmap
    def _vjp_fwd(q, k, v, tri_bias, kvl):
        return jax.vjp(
            lambda qq, kk, vv, bb: _cudnn_sm90_tri_attn_raw(
                qq, kk, vv, bb, kvl,
                scale=scale, implementation=implementation, attn_fn=attn_fn,
            ),
            q,
            k,
            v,
            tri_bias,
        )

    @custom_batching.sequential_vmap
    def _vjp_bwd(vjp_fn, dout):
        dq, dk, dv, db = vjp_fn(dout)
        return (dq, dk, dv, db, None)

    @jax.custom_vjp
    def _op(q, k, v, tri_bias, kvl):
        return _fwd_only(q, k, v, tri_bias, kvl)

    _op.defvjp(_vjp_fwd, _vjp_bwd)
    return _op


@functools.lru_cache(maxsize=32)
def _make_sm90_cudnn_tri_attn_op(scale: float, implementation: str):
    return _build_sm90_cudnn_tri_attn_op(scale, implementation, attn_fn=None)


def cudnn_sm90_triangle_attention_guarded(
    q,
    k,
    v,
    tri_bias,
    tri_mask,
    *,
    scale: float,
    kv_perm=None,
    implementation: str = "cudnn",
    batch_chunk: int | None = None,
    attn_fn: Callable[..., Any] | None = None,
):
    """Run BTNH cuDNN SDPA triangle attention using ``key_value_seq_lengths`` only (no bool mask).

    Shapes:
      - ``q, k, v``: ``(B, S, H, D)`` (BTNH layout; zero transposes vs packed QKVG GEMM)
      - ``tri_bias``: ``(1, H, S, S)`` (or ``(H, S, S)``, auto-expanded to ``(1, H, S, S)``)
      - ``tri_mask``: ``(B, S)`` or ``(1, S)`` bool (contiguous prefix when ``kv_perm is None``)
      - ``kv_perm``: optional ``int32[S]`` bijection compacting only K/V/mask/bias-last-axis
        via ``unique_indices=True`` while keeping Q/output in logical order.

    Dead (all-False) rows use safe dummy ``kvl = 1`` plus output zero-masking on
    ``has_valid`` so forward produces exact ``0.0`` and backward receives exact ``0.0``
    cotangent (preventing NaNs and ensuring exact ``0.0`` ``dBias`` contribution).

    When ``batch_chunk`` is set (``0 < batch_chunk < B``), shards ONLY the outer batch
    axis ``B`` via ``jax.lax.scan`` (plus an exact remainder slice if ``B % batch_chunk != 0``,
    never mutating ``dBias`` with dummy padded rows).
    """
    import jax
    import jax.numpy as jnp

    if tri_bias.ndim == 3:
        tri_bias = tri_bias[None, ...]
    if tri_bias.dtype != q.dtype:
        tri_bias = tri_bias.astype(q.dtype)
    mask_b = jnp.asarray(tri_mask, dtype=jnp.bool_)
    bsz = int(q.shape[0])

    if kv_perm is not None:
        # Compact only the key/value axis S; Q, gate, output, dropout, and residual stay logical.
        # JAX autodiff automatically inverse-permutes dK, dV, and dBias deterministically.
        k = jnp.take(k, kv_perm, axis=1, unique_indices=True)
        v = jnp.take(v, kv_perm, axis=1, unique_indices=True)
        mask_b = jnp.take(mask_b, kv_perm, axis=1)
        tri_bias = jnp.take(tri_bias, kv_perm, axis=-1, unique_indices=True)

    if mask_b.shape[0] == 1 and bsz > 1:
        mask_b = jnp.broadcast_to(mask_b, (bsz, int(mask_b.shape[1])))

    op = (
        _make_sm90_cudnn_tri_attn_op(float(scale), str(implementation))
        if attn_fn is None
        else _build_sm90_cudnn_tri_attn_op(float(scale), str(implementation), attn_fn=attn_fn)
    )

    def _run_chunk(qc, kc, vc, mc):
        has_valid = jnp.any(mc, axis=-1)  # (chunk,)
        kvl = jnp.where(has_valid, jnp.sum(mc, axis=-1, dtype=jnp.int32), jnp.int32(1))
        oc = op(qc, kc, vc, tri_bias, kvl)
        return jnp.where(has_valid[:, None, None, None], oc, jnp.zeros((), dtype=oc.dtype))

    if batch_chunk is None or int(batch_chunk) <= 0 or int(batch_chunk) >= bsz:
        return _run_chunk(q, k, v, mask_b)

    chunk = int(batch_chunk)
    n_full = bsz // chunk
    rem = bsz - n_full * chunk
    outs = []
    if n_full > 0:
        full_len = n_full * chunk
        q_c = q[:full_len].reshape((n_full, chunk, *q.shape[1:]))
        k_c = k[:full_len].reshape((n_full, chunk, *k.shape[1:]))
        v_c = v[:full_len].reshape((n_full, chunk, *v.shape[1:]))
        m_c = mask_b[:full_len].reshape((n_full, chunk, *mask_b.shape[1:]))

        def _scan_body(carry, xs):
            return carry, _run_chunk(*xs)

        _, out_full = jax.lax.scan(_scan_body, None, (q_c, k_c, v_c, m_c))
        outs.append(out_full.reshape((full_len, *out_full.shape[2:])))
    if rem > 0:
        outs.append(
            _run_chunk(
                q[n_full * chunk :],
                k[n_full * chunk :],
                v[n_full * chunk :],
                mask_b[n_full * chunk :],
            )
        )
    return outs[0] if len(outs) == 1 else jnp.concatenate(outs, axis=0)


def _pad_kv_multiple8(k, v, mask, bias):
    import jax.numpy as jnp

    s_kv = int(k.shape[3])
    rem = s_kv % 8
    if rem == 0:
        return k, v, mask, bias
    pad = 8 - rem
    k = jnp.pad(k, ((0, 0), (0, 0), (0, 0), (0, pad), (0, 0)))
    v = jnp.pad(v, ((0, 0), (0, 0), (0, 0), (0, pad), (0, 0)))
    mask = jnp.pad(mask, ((0, 0), (0, 0), (0, 0), (0, 0), (0, pad)), constant_values=False)
    bias = jnp.pad(bias, ((0, 0), (0, 0), (0, 0), (0, 0), (0, pad)))
    return k, v, mask, bias


def cueq_triangle_attention_guarded(
    cuex,
    q,
    k,
    v,
    tri_bias,
    tri_mask,
    *,
    scale: float,
    pad_kv8: bool = False,
    batch_chunk: int | None = None,
):
    """Run ``cuex.triangle_attention`` with dead-row guard, optional ``pad_kv8``, and optional ``chunk_b`` scan.

    Shapes:
      - ``q, k, v``: ``[1, B, H, S, D]``
      - ``tri_bias``: ``[1, 1, H, S, S]``
      - ``tri_mask``: ``[1, B, 1, 1, S]`` bool

    When ``batch_chunk`` is ``None`` (the default for ``cueq``), invokes
    ``cuex.triangle_attention`` directly without altering existing ``cueq`` tiers.
    When ``batch_chunk`` is explicitly requested (``0 < batch_chunk < B``), shards
    ONLY axis 1 (``B``) via ``jax.lax.scan`` + exact remainder slice.
    """
    import jax
    import jax.numpy as jnp

    bsz = int(q.shape[1])

    def _run_chunk(qc, kc, vc, mc):
        has_valid = jnp.any(mc, axis=-1, keepdims=True)  # [1, chunk, 1, 1, 1]
        fallback_col0 = jnp.zeros((1, 1, 1, 1, mc.shape[-1]), dtype=jnp.bool_).at[..., 0].set(True)
        safe_mask = jnp.where(has_valid, mc, fallback_col0)
        tb = tri_bias
        if pad_kv8:
            tb = tb.astype(qc.dtype)
            kc, vc, safe_mask, tb = _pad_kv_multiple8(kc, vc, safe_mask, tb)
        out, _, _ = cuex.triangle_attention(qc, kc, vc, tb, safe_mask, scale=scale)
        return jnp.where(has_valid, out, jnp.zeros((), dtype=out.dtype))

    if batch_chunk is None or int(batch_chunk) <= 0 or int(batch_chunk) >= bsz:
        return _run_chunk(q, k, v, tri_mask)

    chunk = int(batch_chunk)
    n_full = bsz // chunk
    rem = bsz - n_full * chunk
    outs = []
    if n_full > 0:
        full_len = n_full * chunk
        # Reshape [1, full_len, ...] -> [n_full, 1, chunk, ...] so scan steps over axis 0.
        q_c = jnp.swapaxes(q[:, :full_len].reshape((1, n_full, chunk, *q.shape[2:])), 0, 1)
        k_c = jnp.swapaxes(k[:, :full_len].reshape((1, n_full, chunk, *k.shape[2:])), 0, 1)
        v_c = jnp.swapaxes(v[:, :full_len].reshape((1, n_full, chunk, *v.shape[2:])), 0, 1)
        m_c = jnp.swapaxes(tri_mask[:, :full_len].reshape((1, n_full, chunk, *tri_mask.shape[2:])), 0, 1)

        def _scan_body(carry, xs):
            return carry, _run_chunk(*xs)

        _, out_full = jax.lax.scan(_scan_body, None, (q_c, k_c, v_c, m_c))
        # out_full: [n_full, 1, chunk, H, S, D] -> [1, full_len, H, S, D]
        outs.append(jnp.swapaxes(out_full, 0, 1).reshape((1, full_len, *out_full.shape[3:])))
    if rem > 0:
        outs.append(
            _run_chunk(
                q[:, n_full * chunk :],
                k[:, n_full * chunk :],
                v[:, n_full * chunk :],
                tri_mask[:, n_full * chunk :],
            )
        )
    return outs[0] if len(outs) == 1 else jnp.concatenate(outs, axis=1)


def resolve_call_mask_layout(
    global_config: Any,
    bias: Any,
    *,
    n_kv: int,
    kv_perm: Any = None,
) -> tuple[bool, Any]:
    """Resolve ``(has_prefix_mask, effective_kv_perm)`` for an Attention call.

    Precedence:
      1. Explicit ``kv_perm`` argument or ``tri_attn_mask_context(kv_perm=...)``
         (unless ``contiguous_prefix`` is explicitly True, which takes the zero-gather fast path).
      2. Explicit ``tri_attn_mask_context(contiguous_prefix=True)`` or
         ``global_config.contiguous_prefix_mask=True`` -> ``(True, None)``.
      3. Concrete (non-tracer) host ``bias`` array -> analyze for contiguous prefix or
         shared-1D ``kv_perm`` automatically.
      4. Traced ``bias`` with no declared prefix or ``kv_perm`` -> fail closed ``(False, None)``.
    """
    import jax.numpy as jnp

    ctx_prefix = _CTX_TRI_ATTN_CONTIGUOUS_PREFIX.get()
    gc_prefix = _gc_get(global_config, "contiguous_prefix_mask", None)
    has_explicit_prefix = bool(ctx_prefix) if ctx_prefix is not None else bool(gc_prefix)

    if has_explicit_prefix:
        return True, None

    eff_perm = kv_perm if kv_perm is not None else _CTX_TRI_ATTN_KV_PERM.get()
    if eff_perm is not None:
        if (
            bool(_gc_get(global_config, "tri_attn_kv_perm_enabled", True))
            and getattr(eff_perm, "ndim", None) == 1
            and int(eff_perm.shape[0]) == int(n_kv)
            and jnp.issubdtype(eff_perm.dtype, jnp.integer)
        ):
            return False, eff_perm
        return False, None

    # If bias is a concrete host array (not a tracer), classify directly without failing closed.
    if bias is not None and getattr(bias, "ndim", None) == 4 and int(bias.shape[-1]) == int(n_kv):
        mask_2d = bias[:, 0, 0, :]
        if int(mask_2d.shape[0]) == 1:
            is_prefix, needs_perm, perm_np = analyze_prefix_or_kv_perm(
                mask_2d[0], is_additive_bias=True
            )
        else:
            is_prefix, needs_perm, perm_np = analyze_2d_factorizable_kv_perm(
                mask_2d, is_additive_bias=True
            )
        if is_prefix:
            return True, None
        if needs_perm and perm_np is not None and bool(_gc_get(global_config, "tri_attn_kv_perm_enabled", True)):
            return False, jnp.asarray(perm_np, dtype=jnp.int32)

    return False, None
