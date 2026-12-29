# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Strict-O(N^2)-HBM, zero-atomic Pallas Mosaic TPU Flash Triangle Attention.

Implements AlphaFold 2 / Evoformer triangle attention (shared ``tri_bias`` of
shape ``[H, S, S]`` broadcast across batch ``B``) using Google Cloud TPU
Pallas Mosaic kernels with:

- ``[B, H, D, S]`` internal layout so VMEM rows align to TPU 128-lane vector
  registers without head-dim padding waste.
- Zero ``O(N^3)`` attention-matrix HBM materialization in forward or backward.
- Zero HBM atomics in backward (batch reduction into FP32 VMEM accumulator).
- Exact dead-row zeroing (all-masked key rows produce exact 0 output and exact
  0 gradients with zero NaN or ``dBias`` leakage).
- Chip-aware dispatch queried from ``pltpu.get_tpu_info()`` across ``v5e``
  (128x128 MXU, 128 MiB VMEM) and ``v6e`` (256x256 MXU, 128 MiB VMEM):

  * ``bchunk`` (small ``S < small_threshold``, default ``384``): batch-chunked
    ``jax.checkpoint`` XLA attention with FP32 softmax and strict ``O(S^2)``
    bounded working memory — beats Pallas loop overhead on small lengths
    (``N=179``: 1.9x faster than Pallas, 2.1x faster than stock ``chunked``;
    ``N=242``: 1.7x faster than Pallas, 3.1x faster than stock ``chunked``).
  * ``all_h_1pass`` (default Pallas path for ``S <= ~1280`` at ``H=4``):
    single-grid ``grid=(B,)`` keeping all heads of ``tri_bias`` and FP32
    ``dBias`` resident in VMEM with 1-pass fused ``dQ/dK/dV/dBias`` backward,
    zero ``S`` padding, and 0 MiB kernel temp in forward (``N=457``: 4.0x
    faster than stock ``chunked`` and 17x less temp HBM; ``N=617``: 4.3x
    faster and 24x less temp HBM on ``v5e-1``).
  * ``per_head_1pass``: ``grid=(H, B)`` 1-pass fused backward when all heads
    together exceed the VMEM budget (e.g., large ``H`` or ``S ~ 1280..1800``).
  * ``tiled_3pass``: ``128x128`` online-softmax forward + 3-pass zero-atomic
    backward (``dKV``, ``dQ``, ``dBias`` with ``B`` as innermost ``"arbitrary"``
    reduction dim) for arbitrarily long sequences exceeding single-head VMEM.
"""
from __future__ import annotations

import contextlib
import contextvars
import dataclasses
import functools
import importlib.metadata
import os
import threading
import warnings
from collections.abc import Mapping

import jax
from jax.ad_checkpoint import checkpoint_name
import jax.numpy as jnp
import numpy as np

_LOG2E = 1.4426950408889634
_CONSERVATIVE_VMEM_BYTES = 64 * 1024 * 1024  # Conservative fallback (matches v5p 64 MiB/core)
_DEFAULT_VMEM_BYTES = 128 * 1024 * 1024  # v5e / v6e TensorCore VMEM
_DEFAULT_MXU_SIZE = 128
_DEFAULT_VMEM_BUDGET_FRAC = 0.60
_DEFAULT_KERNEL_VMEM_LIMIT_FRAC = 0.8125  # 104 MiB on 128 MiB VMEM
_DEFAULT_SMALL_S_THRESHOLD = 320  # Empirically calibrated on v5e-1 (bchunk <=256; all_h_1pass >=320)
_DEFAULT_BCHUNK_SIZE = 32
_MODE_TO_IMPL = {
    "all_h_1pass": "pallas_all_h",
    "per_head_1pass": "pallas_per_head",
    "tiled_3pass": "pallas_tiled",
    "bchunk": "bchunk",
}
_CANONICAL_MODE_MAP = {k: k for k in _MODE_TO_IMPL} | {v: k for k, v in _MODE_TO_IMPL.items()}
_VALID_IMPLS = frozenset({"auto", "pallas", *_MODE_TO_IMPL.values()})
_FALLBACK_ENV_IMPLS = frozenset({"xla", "chunked", "stock"})

_SELFTEST_CACHE: dict[tuple, bool] = {}
_SELFTEST_LOCK = threading.Lock()
_MODE_OVERRIDE_CTX: contextvars.ContextVar[str | None] = contextvars.ContextVar(
    "fbc_tri_attn_mode_override", default=None
)
_DISPATCH_CAPTURE_CTX: contextvars.ContextVar[list[dict] | None] = contextvars.ContextVar(
    "fbc_tri_attn_dispatch_capture", default=None
)


@dataclasses.dataclass(frozen=True)
class TriAttnPlan(Mapping):
    """Immutable, hashable execution plan mapping (``dict(plan)`` is JSON-serializable)."""

    chip: str
    mode: str
    batch: int
    heads: int
    head_dim: int
    seq_len: int
    s_pad: int
    block_b: int
    block_q: int
    block_k: int
    small_threshold: int
    vmem_bytes: int
    vmem_limit_bytes: int
    est_all_h_vmem_bytes: int
    est_per_head_vmem_bytes: int
    mxu_size: int

    def __getitem__(self, key: str):
        if key not in _PLAN_FIELD_SET:
            raise KeyError(key)
        return getattr(self, key)

    def __iter__(self):
        return iter(_PLAN_FIELDS)

    def __len__(self) -> int:
        return len(_PLAN_FIELDS)

    def copy(self) -> dict:
        return dict(self)


_PLAN_FIELDS = tuple(f.name for f in dataclasses.fields(TriAttnPlan))
_PLAN_FIELD_SET = frozenset(_PLAN_FIELDS)


def _pkg_version(pkg: str, default: str | None = "unknown") -> str | None:
    try:
        return importlib.metadata.version(pkg)
    except Exception:
        return default


def _device_identity() -> str:
    if not _is_tpu():
        return "non_tpu"
    try:
        return str(getattr(jax.devices()[0], "device_kind", "tpu") or "tpu")
    except Exception:
        return "tpu"


def _mode_cache_key(
    mode: str,
    block_size: int,
    bias_dtype: jnp.dtype,
    head_dim: int,
) -> tuple:
    return (
        mode,
        int(block_size),
        str(jnp.dtype(bias_dtype)),
        int(head_dim),
        _device_identity(),
        str(getattr(jax, "__version__", "unknown")),
        _pkg_version("libtpu"),
    )


def is_vmem_compile_error(failure: BaseException) -> bool:
    """Return True when a compilation exception indicates TPU VMEM / Mosaic exhaustion."""
    text = str(failure).lower()
    if "vmem" in text or "vector memory" in text:
        return True
    return "mosaic" in text and (
        "memory" in text or "resource_exhausted" in text or "overflow" in text or "limit" in text
    )


def tri_attn_fallback_ladder(initial_mode: str) -> tuple[str, ...]:
    """Return ordered shape-specific kernel recovery steps after ``initial_mode``."""
    ladder = ("all_h_1pass", "per_head_1pass", "tiled_3pass", "bchunk")
    if initial_mode in ladder:
        return ladder[ladder.index(initial_mode) + 1 :]
    return ()


@contextlib.contextmanager
def tri_attn_mode_override_context(mode: str | None):
    """Temporarily override triangle-attention mode for compile-time VMEM recovery."""
    token = _MODE_OVERRIDE_CTX.set(mode)
    try:
        yield
    finally:
        _MODE_OVERRIDE_CTX.reset(token)


@contextlib.contextmanager
def capture_tri_attn_events():
    """Capture triangle-attention dispatch events emitted within the current scope."""
    events: list[dict] = []
    token = _DISPATCH_CAPTURE_CTX.set(events)
    try:
        yield events
    finally:
        _DISPATCH_CAPTURE_CTX.reset(token)


def _record_dispatch_event(event: dict) -> None:
    sink = _DISPATCH_CAPTURE_CTX.get()
    if sink is not None:
        sink.append(event)


def _is_tpu() -> bool:
    try:
        return jax.default_backend().lower() == "tpu"
    except Exception:
        return False


def _fallback_hw_from_label(label: str) -> tuple[int, int, str]:
    low = str(label or "tpu").strip().lower()
    if _is_v5p_chip(low):
        return _CONSERVATIVE_VMEM_BYTES, 128, label or "tpu v5"
    if "v6" in low or "trillium" in low:
        return _DEFAULT_VMEM_BYTES, 256, label or "v6e"
    if "v5e" in low or "v5 lite" in low:
        return _DEFAULT_VMEM_BYTES, 128, label or "v5e"
    # Unknown TPU generation: default to 64 MiB VMEM so kernels never exceed v5p VMEM.
    return _CONSERVATIVE_VMEM_BYTES, _DEFAULT_MXU_SIZE, label or "tpu"


def _get_tpu_hw() -> tuple[int, int, str]:
    """Return ``(vmem_capacity_bytes, mxu_column_size, chip_label)``."""
    if not _is_tpu():
        return _DEFAULT_VMEM_BYTES, _DEFAULT_MXU_SIZE, "non_tpu"
    dk = _device_identity()
    try:
        from jax.experimental.pallas import tpu as pltpu

        ti = pltpu.get_tpu_info()
        cv = getattr(ti, "chip_version", None)
        label = str(getattr(cv, "value", cv) or dk or "tpu")
        fb_vmem, fb_mxu, _ = _fallback_hw_from_label(label)
        vmem = int(getattr(ti, "vmem_capacity_bytes", 0) or fb_vmem)
        mxu = int(getattr(ti, "mxu_column_size", 0) or fb_mxu)
        return vmem, mxu, label
    except Exception:
        return _fallback_hw_from_label(dk)


def _active_mode_override() -> str | None:
    return _MODE_OVERRIDE_CTX.get()


def _requested_impl_env() -> str:
    return os.environ.get("FREEBINDCRAFT_TPU_TRI_ATTN_IMPL", "auto").strip().lower() or "auto"


def _is_v5p_chip(chip_label: str | None) -> bool:
    if not chip_label:
        return False
    low = str(chip_label).strip().lower()
    if "v5p" in low or low == "5p":
        return True
    # Cloud TPU v5p reports device_kind="TPU v5" (unlike v5e's "TPU v5 lite").
    return low == "tpu v5"


def _normalize_impl(impl: str | None) -> str:
    raw = _requested_impl_env() if impl is None else str(impl).strip().lower()
    raw = _MODE_TO_IMPL.get(raw, raw)
    if raw in _VALID_IMPLS:
        return raw
    return "auto"


def _small_s_threshold(mxu_size: int, *, chip: str | None = None) -> int:
    """Return threshold below which ``bchunk`` beats Pallas loop overhead."""
    override = os.environ.get("FREEBINDCRAFT_TPU_TRI_ATTN_SMALL_THRESHOLD", "").strip()
    if override:
        try:
            return max(0, int(override))
        except ValueError:
            pass
    # v5p Megacore (2.76 TB/s HBM, 128x128 MXU): live N=192 benchmark confirmed
    # native Pallas (292.2 ms, 76.36 traj/hr) beats bchunk (316.0 ms, 66.27 traj/hr).
    if _is_v5p_chip(chip):
        return 0
    # v5e (128 MXU) empirical crossover is S=320 (bchunk faster <=256; all_h_1pass
    # is -32.5% faster grad / -33.2% faster val at S=320 and 2.8-4.3x faster >=457).
    # v6e (256 MXU) empirically prefers all_h_1pass directly for S>=128 (with
    # role-aware val<=256 stock routing handled in _accel_tpu/_tpu_tuning).
    return 128 if mxu_size >= 256 else _DEFAULT_SMALL_S_THRESHOLD


def _est_all_h_vmem_bytes(h: int, d: int, s: int, bias_bytes: int = 2) -> int:
    # Resident tri_bias[H,S,S] + db_acc[H,S,S] FP32 + 4 FP32 (S,S) scratch
    # matrices (logits/p/dp/ds) + double-buffered per-step q/k/v/o/do/dq/dk/dv.
    ss = s * s
    bias_buf = h * ss * (bias_bytes + 4)
    work_buf = 16 * ss
    vec_buf = 16 * h * d * s * 2
    return bias_buf + work_buf + vec_buf


def _est_per_head_vmem_bytes(d: int, s: int, bias_bytes: int = 2) -> int:
    ss = s * s
    bias_buf = ss * (bias_bytes + 4)
    work_buf = 16 * ss
    vec_buf = 16 * d * s * 2
    return bias_buf + work_buf + vec_buf


def _select_bchunk_size(h: int, s: int, vmem_bytes: int) -> int:
    # Keep working activations (bb * H * S^2 * 4B FP32) comfortably in VMEM.
    budget = int(vmem_bytes * 0.45)
    bytes_per_row = max(1, h * s * s * 4)
    cap = max(1, budget // bytes_per_row)
    bb = _DEFAULT_BCHUNK_SIZE
    while bb > 1 and bb > cap:
        bb //= 2
    return max(1, bb)


def _resolve_bchunk_block_b(
    h: int,
    s: int,
    vmem_bytes: int,
    bchunk_block_b: int | None = None,
) -> int:
    if bchunk_block_b is not None:
        bb = int(bchunk_block_b)
        if bb <= 0:
            raise ValueError(f"Expected positive bchunk_block_b, got {bchunk_block_b!r}")
        return bb
    raw = os.environ.get("FREEBINDCRAFT_TPU_TRI_ATTN_BCHUNK_BLOCK_B", "").strip()
    if raw:
        try:
            val = int(raw)
            if val > 0:
                return val
        except ValueError:
            pass
    return _select_bchunk_size(h, s, vmem_bytes)


def _tiled_block_size(block_size: int | None = None, *, mxu_size: int | None = None) -> int:
    if block_size is not None:
        bs = int(block_size)
        if bs in (128, 256):
            return bs
        raise ValueError(f"Unsupported tiled block_size={block_size!r}; expected 128 or 256")
    raw = os.environ.get("FREEBINDCRAFT_TPU_TRI_ATTN_BLOCK_SIZE", "").strip()
    if raw:
        try:
            val = int(raw)
            if val in (128, 256):
                return val
        except ValueError:
            pass
    # v6e (256x256 MXU) full-model tiled_3pass benchmark: bs=256 is 1.65x-2.57x
    # faster end-to-end (N=384/480/640) with faster cold compile and ~0 B extra HBM.
    if mxu_size is None:
        _, mxu_size, _ = _get_tpu_hw()
    return 256 if int(mxu_size) >= 256 else 128


def select_tpu_tri_attn_plan(
    batch: int,
    heads: int,
    head_dim: int,
    seq_len: int,
    *,
    bias_dtype_bytes: int = 2,
    vmem_bytes: int | None = None,
    mxu_size: int | None = None,
    chip: str | None = None,
    impl: str | None = None,
    block_size: int | None = None,
    bchunk_block_b: int | None = None,
) -> TriAttnPlan:
    """Choose immutable strict-O(N^2)-HBM execution plan for TPU triangle attention."""
    if vmem_bytes is None or mxu_size is None:
        hw_vmem, hw_mxu, hw_chip = _get_tpu_hw()
        vmem_bytes = hw_vmem if vmem_bytes is None else int(vmem_bytes)
        mxu_size = hw_mxu if mxu_size is None else int(mxu_size)
        chip = hw_chip if chip is None else str(chip)
    else:
        chip = "explicit" if chip is None else str(chip)

    mode_req = _normalize_impl(impl)
    budget = int(vmem_bytes * _DEFAULT_VMEM_BUDGET_FRAC)
    vmem_limit = int(vmem_bytes * _DEFAULT_KERNEL_VMEM_LIMIT_FRAC)
    small_thr = _small_s_threshold(mxu_size, chip=chip)
    bs = _tiled_block_size(block_size, mxu_size=mxu_size)
    block_q = bs
    block_k = bs
    s_pad = ((seq_len + block_q - 1) // block_q) * block_q
    est_all_h = _est_all_h_vmem_bytes(heads, head_dim, seq_len, bias_dtype_bytes)
    est_per_h = _est_per_head_vmem_bytes(head_dim, seq_len, bias_dtype_bytes)
    bb = _resolve_bchunk_block_b(heads, seq_len, vmem_bytes, bchunk_block_b)
    prefer_per_head_megacore = _is_v5p_chip(chip) and seq_len >= 320 and heads > 1

    if mode_req == "bchunk":
        mode = "bchunk"
    elif mode_req == "pallas_tiled":
        mode = "tiled_3pass"
    elif mode_req == "pallas_per_head":
        mode = "per_head_1pass" if est_per_h <= vmem_limit else "tiled_3pass"
    elif mode_req == "pallas_all_h":
        if est_all_h <= vmem_limit:
            mode = "all_h_1pass"
        elif est_per_h <= vmem_limit:
            mode = "per_head_1pass"
        else:
            mode = "tiled_3pass"
    elif mode_req == "pallas":
        if prefer_per_head_megacore and est_per_h <= budget:
            mode = "per_head_1pass"
        elif est_all_h <= budget:
            mode = "all_h_1pass"
        elif est_per_h <= budget:
            mode = "per_head_1pass"
        else:
            mode = "tiled_3pass"
    else:  # "auto"
        if seq_len < small_thr:
            mode = "bchunk"
        elif prefer_per_head_megacore and est_per_h <= budget:
            mode = "per_head_1pass"
        elif est_all_h <= budget:
            mode = "all_h_1pass"
        elif est_per_h <= budget:
            mode = "per_head_1pass"
        else:
            mode = "tiled_3pass"

    return TriAttnPlan(
        chip=chip,
        mode=mode,
        batch=int(batch),
        heads=int(heads),
        head_dim=int(head_dim),
        seq_len=int(seq_len),
        s_pad=int(s_pad),
        block_b=int(bb),
        block_q=int(block_q),
        block_k=int(block_k),
        small_threshold=int(small_thr),
        vmem_bytes=int(vmem_bytes),
        vmem_limit_bytes=int(vmem_limit),
        est_all_h_vmem_bytes=int(est_all_h),
        est_per_head_vmem_bytes=int(est_per_h),
        mxu_size=int(mxu_size),
    )


def _normalize_seq_mask(seq_mask: jax.Array, batch: int, seq_len: int) -> jax.Array:
    """Normalize ``seq_mask`` to float32 ``[B, 1, S]`` with values in ``{0.0, 1.0}``."""
    m = jnp.asarray(seq_mask)
    if m.ndim == 2:
        m = m[:, None, :]
    elif m.ndim != 3 or m.shape[1] != 1:
        raise ValueError(f"Expected seq_mask shape (B, S) or (B, 1, S), got {m.shape}")
    if m.shape[0] == 1 and batch > 1:
        m = jnp.broadcast_to(m, (batch, 1, m.shape[2]))
    if m.shape[0] != batch or m.shape[2] != seq_len:
        raise ValueError(
            f"seq_mask shape {m.shape} incompatible with batch={batch}, seq_len={seq_len}"
        )
    if m.dtype == jnp.bool_:
        return m.astype(jnp.float32)
    return (m > 0.5).astype(jnp.float32)


def _pad_last_dim_to_multiple(x: jax.Array, multiple: int, value: float = 0.0) -> jax.Array:
    s = int(x.shape[-1])
    pad = (-s) % multiple
    if pad == 0:
        return x
    pad_width = [(0, 0)] * (x.ndim - 1) + [(0, pad)]
    return jnp.pad(x, pad_width, constant_values=jnp.asarray(value, dtype=x.dtype))


def _pad_2d_square_to_multiple(tb: jax.Array, multiple: int) -> jax.Array:
    s = int(tb.shape[-1])
    pad = (-s) % multiple
    if pad == 0:
        return tb
    return jnp.pad(tb, ((0, 0), (0, pad), (0, pad)), constant_values=jnp.asarray(0.0, dtype=tb.dtype))


# ---------------------------------------------------------------------------
# Path 1: Batch-chunked XLA attention (strict O(S^2) bounded memory, small S)
# ---------------------------------------------------------------------------


def _bchunk_attention_bhds(
    q: jax.Array,
    k: jax.Array,
    v: jax.Array,
    tri_bias: jax.Array,
    seq_mask_3d: jax.Array,
    scale: float,
    block_b: int,
) -> jax.Array:
    """Batch-chunked ``jax.checkpoint`` XLA attention in ``[B, H, D, S]`` layout."""
    batch = int(q.shape[0])
    s = int(q.shape[3])
    out_dtype = q.dtype
    sc_f32 = jnp.asarray(scale, dtype=jnp.float32)
    tb_f32 = tri_bias.astype(jnp.float32)

    @jax.checkpoint
    def _chunk(qb, kb, vb, mb):
        k_bool = mb > 0.5  # [bb, 1, S]
        has_v = jnp.any(k_bool, axis=-1, keepdims=True)  # [bb, 1, 1]
        valid_mask = k_bool[:, :, None, :]  # [bb, 1, 1, S]
        has_v_4d = has_v[:, :, None, :]  # [bb, 1, 1, 1]
        # Zero q/k/v on dead rows (and k/v on masked keys) before dots and pass
        # explicitly finite 0.0 logits on dead rows into softmax so even finite
        # inputs whose Q@K^T overflows to inf yield exact 0.0 output and exact
        # 0.0 (NaN-free) gradients.
        zero_in = jnp.zeros((), dtype=out_dtype)
        qb_safe = jnp.where(has_v_4d, qb, zero_in)
        kb_safe = jnp.where(valid_mask, kb, zero_in)
        vb_safe = jnp.where(valid_mask, vb, zero_in)
        # Promote dot accumulation and bias addition to FP32 to match Pallas kernels.
        logits = (
            jnp.einsum("bhds,bhdt->bhst", qb_safe, kb_safe, preferred_element_type=jnp.float32) * sc_f32
            + tb_f32[None]
        )
        logits = jnp.where(has_v_4d, jnp.where(valid_mask, logits, -jnp.inf), 0.0)
        w_out = jax.nn.softmax(logits, axis=-1).astype(out_dtype)
        o = jnp.einsum("bhst,bhdt->bhds", w_out, vb_safe, preferred_element_type=jnp.float32).astype(
            out_dtype
        )
        return jnp.where(has_v_4d, o, zero_in)

    if block_b >= batch:
        return _chunk(q, k, v, seq_mask_3d)

    num_full = batch // block_b
    rem = batch - num_full * block_b
    h, d, s = int(q.shape[1]), int(q.shape[2]), int(q.shape[3])

    def _scan_step(_, xs):
        qb, kb, vb, mb = xs
        return None, _chunk(qb, kb, vb, mb)

    n_main = num_full * block_b
    _, out_main = jax.lax.scan(
        _scan_step,
        None,
        (
            q[:n_main].reshape((num_full, block_b, h, d, s)),
            k[:n_main].reshape((num_full, block_b, h, d, s)),
            v[:n_main].reshape((num_full, block_b, h, d, s)),
            seq_mask_3d[:n_main].reshape((num_full, block_b, 1, s)),
        ),
    )
    out_main = out_main.reshape((n_main, h, d, s))
    if rem == 0:
        return out_main
    out_rem = _chunk(q[n_main:], k[n_main:], v[n_main:], seq_mask_3d[n_main:])
    return jnp.concatenate([out_main, out_rem], axis=0)


# ---------------------------------------------------------------------------
# Path 2: Pallas Mosaic all-H 1-pass fused backward (default for S >= 384)
# ---------------------------------------------------------------------------


def _one_head_fwd(qv, kv, vv, bv, k_mask, has_v, sc: float, *, need_lse: bool):
    """Single-head FP32-softmax attention step shared by 1-pass Pallas kernels."""
    logits = jnp.dot(qv.T, kv, preferred_element_type=jnp.float32) * sc + bv
    logits_masked = jnp.where(k_mask, logits, -jnp.inf)
    m = jnp.where(has_v, jnp.max(logits_masked, axis=1, keepdims=True), 0.0)
    safe_diff = jnp.where(k_mask, logits - m, 0.0)
    p = jnp.where(k_mask, jnp.exp2(safe_diff * _LOG2E), 0.0)
    l = jnp.sum(p, axis=1, keepdims=True)
    inv_l = jnp.where(has_v, 1.0 / jnp.where(has_v, l, 1.0), 0.0)
    p_norm = (p * inv_l).astype(jnp.bfloat16)
    o = jnp.dot(vv, p_norm.T, preferred_element_type=jnp.float32).astype(jnp.bfloat16)
    o = jnp.where(has_v, o, jnp.zeros((), dtype=jnp.bfloat16))
    if need_lse:
        return o, jnp.where(has_v, m, 0.0).T, inv_l.T
    return o


def _one_head_bwd_core(qv, kv, vv, ov, dov, bv, k_mask, m_vec, inv_l_vec, sc: float):
    """Shift-invariant 1-pass backward core shared by all-H and per-head kernels."""
    # Factor inv_l out of the [S, S] matrix into [D, S] dov_r:
    # exact shift invariance at -2e9/+1e8 with zero [S, S] inv_l mul and zero log2().
    logits = jnp.dot(qv.T, kv, preferred_element_type=jnp.float32) * sc + bv
    u = jnp.exp2(jnp.where(k_mask, logits - m_vec.T, -jnp.inf) * _LOG2E)
    dov_r_bf = (dov.astype(jnp.float32) * inv_l_vec).astype(jnp.bfloat16)
    # Match BF16-rounded dov_r on both sides of (dp_r - delta_r) so constant-V /
    # uniform-logit inputs preserve the exact zero-sum softmax gradient invariant.
    delta_r = jnp.sum(dov_r_bf.astype(jnp.float32) * ov, axis=0, keepdims=True)
    dv = jnp.dot(dov_r_bf, u.astype(jnp.bfloat16), preferred_element_type=jnp.float32)
    dp_r = jnp.dot(dov_r_bf.T, vv, preferred_element_type=jnp.float32)
    ds = u * (dp_r - delta_r.T)
    ds_bf = ds.astype(jnp.bfloat16)
    dq = jnp.dot(kv, ds_bf.T, preferred_element_type=jnp.float32) * sc
    dk = jnp.dot(qv, ds_bf, preferred_element_type=jnp.float32) * sc
    return dq, dk, dv, ds


def _tiled_fwd_step(
    q_ref, k_ref, v_ref, b_ref, m_ref, acc_ref, mi_ref, li_ref, kj, sc: float, d_dim: int, bq: int
):
    """Online-softmax tile update shared by tiled_3pass LSE and no-LSE forward kernels."""
    from jax.experimental import pallas as pl

    @pl.when(kj == 0)
    def _init():
        acc_ref[...] = jnp.zeros((d_dim, bq), dtype=jnp.float32)
        mi_ref[...] = jnp.zeros((bq, 1), dtype=jnp.float32)
        li_ref[...] = jnp.zeros((bq, 1), dtype=jnp.float32)

    qv, kv, vv = q_ref[0, 0], k_ref[0, 0], v_ref[0, 0]
    bv = b_ref[0].astype(jnp.float32)
    tile_has_k = jnp.sum(m_ref[0]) > 0.5
    k_mask = m_ref[0] > 0.5
    logits = jnp.dot(qv.T, kv, preferred_element_type=jnp.float32) * sc + bv
    m_ij = jnp.where(tile_has_k, jnp.max(jnp.where(k_mask, logits, -jnp.inf), axis=1, keepdims=True), 0.0)
    m_prev = mi_ref[...]
    prev_valid = li_ref[...] > 0.0
    m_new = jnp.where(prev_valid, jnp.where(tile_has_k, jnp.maximum(m_prev, m_ij), m_prev), m_ij)
    alpha = jnp.where(prev_valid, jnp.exp2(jnp.where(prev_valid, m_prev - m_new, 0.0) * _LOG2E), 0.0)
    p = jnp.where(k_mask, jnp.exp2(jnp.where(k_mask, logits - m_new, 0.0) * _LOG2E), 0.0)
    l_new = li_ref[...] * alpha + jnp.sum(p, axis=1, keepdims=True)
    pv = jnp.dot(vv, p.astype(jnp.bfloat16).T, preferred_element_type=jnp.float32)
    acc_ref[...] = acc_ref[...] * alpha.T + pv
    mi_ref[...] = m_new
    li_ref[...] = l_new


def _tiled_bwd_ds(q_ref, k_ref, v_ref, b_ref, m_ref, m_stat_ref, do_ref, d_ref, sc: float):
    """Shared tile prologue for tiled_3pass dKV, dQ, and dBias backward kernels."""
    qv, kv, vv = q_ref[0, 0], k_ref[0, 0], v_ref[0, 0]
    bv = b_ref[0].astype(jnp.float32)
    k_mask = m_ref[0] > 0.5
    m_vec = m_stat_ref[0, 0]
    dov_r = do_ref[0, 0]
    dr_vec = d_ref[0, 0]
    logits = jnp.dot(qv.T, kv, preferred_element_type=jnp.float32) * sc + bv
    u = jnp.exp2(jnp.where(k_mask, logits - m_vec.T, -jnp.inf) * _LOG2E)
    dp_r = jnp.dot(dov_r.T, vv, preferred_element_type=jnp.float32)
    ds = u * (dp_r - dr_vec.T)
    return qv, kv, dov_r, u, ds


@functools.lru_cache(maxsize=64)
def _make_all_h_1pass_op(scale: float, vmem_limit_bytes: int, bias_dtype: jnp.dtype):
    from jax.experimental import pallas as pl
    from jax.experimental.pallas import tpu as pltpu

    sc = float(scale)
    vlim = int(vmem_limit_bytes)

    def _fwd_call(q, k, v, tb, sm, *, need_lse: bool):
        b_dim, h_dim, d_dim, s_dim = q.shape
        in_specs = [
            pl.BlockSpec((1, h_dim, d_dim, s_dim), lambda b: (b, 0, 0, 0)),
            pl.BlockSpec((1, h_dim, d_dim, s_dim), lambda b: (b, 0, 0, 0)),
            pl.BlockSpec((1, h_dim, d_dim, s_dim), lambda b: (b, 0, 0, 0)),
            pl.BlockSpec((h_dim, s_dim, s_dim), lambda b: (0, 0, 0)),
            pl.BlockSpec((1, 1, s_dim), lambda b: (b, 0, 0)),
        ]
        cp = pltpu.CompilerParams(
            dimension_semantics=("parallel",),
            vmem_limit_bytes=vlim,
            disable_bounds_checks=True,
        )
        o_spec = pl.BlockSpec((1, h_dim, d_dim, s_dim), lambda b: (b, 0, 0, 0))
        o_sds = jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16)

        if need_lse:
            def kernel(q_ref, k_ref, v_ref, b_ref, m_ref, out_ref, stat_ref):
                mv = m_ref[0]
                k_mask, has_v = mv > 0.5, jnp.sum(mv) > 0.5
                m_rows, r_rows = [], []
                for h in range(h_dim):
                    o, m_t, r_t = _one_head_fwd(
                        q_ref[0, h], k_ref[0, h], v_ref[0, h], b_ref[h].astype(jnp.float32),
                        k_mask, has_v, sc, need_lse=True,
                    )
                    out_ref[0, h] = o
                    # Pack row max and inverse normalizer into one [B, 2*H, S] tile.
                    m_rows.append(m_t)
                    r_rows.append(r_t)
                stat_ref[0] = jnp.concatenate(m_rows + r_rows, axis=0)

            return pl.pallas_call(
                kernel,
                out_shape=(o_sds, jax.ShapeDtypeStruct((b_dim, 2 * h_dim, s_dim), jnp.float32)),
                grid=(b_dim,),
                in_specs=in_specs,
                out_specs=[o_spec, pl.BlockSpec((1, 2 * h_dim, s_dim), lambda b: (b, 0, 0))],
                compiler_params=cp,
                name=f"fbc_tpu_tri_allh_fwdlse_h{h_dim}_d{d_dim}_s{s_dim}",
            )(q, k, v, tb, sm)

        def kernel(q_ref, k_ref, v_ref, b_ref, m_ref, out_ref):
            mv = m_ref[0]
            k_mask, has_v = mv > 0.5, jnp.sum(mv) > 0.5
            for h in range(h_dim):
                out_ref[0, h] = _one_head_fwd(
                    q_ref[0, h], k_ref[0, h], v_ref[0, h], b_ref[h].astype(jnp.float32),
                    k_mask, has_v, sc, need_lse=False,
                )

        return pl.pallas_call(
            kernel,
            out_shape=o_sds,
            grid=(b_dim,),
            in_specs=in_specs,
            out_specs=o_spec,
            compiler_params=cp,
            name=f"fbc_tpu_tri_allh_fwd_h{h_dim}_d{d_dim}_s{s_dim}",
        )(q, k, v, tb, sm)

    def _bwd_1pass(q, k, v, tb, sm, out, stat, do):
        b_dim, h_dim, d_dim, s_dim = q.shape

        def kernel(
            q_ref, k_ref, v_ref, b_ref, m_ref, o_ref, stat_ref, do_ref,
            dq_ref, dk_ref, dv_ref, db_ref, db_acc_ref,
        ):
            b_idx = pl.program_id(0)

            @pl.when(b_idx == 0)
            def _init():
                db_acc_ref[...] = jnp.zeros((h_dim, s_dim, s_dim), dtype=jnp.float32)

            mv = m_ref[0]
            k_mask, has_v = mv > 0.5, jnp.sum(mv) > 0.5
            for h in range(h_dim):
                dov = jnp.where(has_v, do_ref[0, h], jnp.zeros((), dtype=jnp.bfloat16))
                dq, dk, dv, ds = _one_head_bwd_core(
                    q_ref[0, h], k_ref[0, h], v_ref[0, h],
                    o_ref[0, h].astype(jnp.float32), dov, b_ref[h].astype(jnp.float32),
                    k_mask, stat_ref[0, h:h + 1, :], stat_ref[0, h_dim + h:h_dim + h + 1, :], sc,
                )
                dq_ref[0, h] = dq.astype(jnp.bfloat16)
                dk_ref[0, h] = dk.astype(jnp.bfloat16)
                dv_ref[0, h] = dv.astype(jnp.bfloat16)
                db_acc_ref[h] = db_acc_ref[h] + ds

            @pl.when(b_idx == (b_dim - 1))
            def _flush():
                db_ref[...] = db_acc_ref[...].astype(bias_dtype)

        return pl.pallas_call(
            kernel,
            out_shape=(
                jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16),
                jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16),
                jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16),
                jax.ShapeDtypeStruct((h_dim, s_dim, s_dim), bias_dtype),
            ),
            grid=(b_dim,),
            in_specs=[
                pl.BlockSpec((1, h_dim, d_dim, s_dim), lambda b: (b, 0, 0, 0)),
                pl.BlockSpec((1, h_dim, d_dim, s_dim), lambda b: (b, 0, 0, 0)),
                pl.BlockSpec((1, h_dim, d_dim, s_dim), lambda b: (b, 0, 0, 0)),
                pl.BlockSpec((h_dim, s_dim, s_dim), lambda b: (0, 0, 0)),
                pl.BlockSpec((1, 1, s_dim), lambda b: (b, 0, 0)),
                pl.BlockSpec((1, h_dim, d_dim, s_dim), lambda b: (b, 0, 0, 0)),
                pl.BlockSpec((1, 2 * h_dim, s_dim), lambda b: (b, 0, 0)),
                pl.BlockSpec((1, h_dim, d_dim, s_dim), lambda b: (b, 0, 0, 0)),
            ],
            out_specs=[
                pl.BlockSpec((1, h_dim, d_dim, s_dim), lambda b: (b, 0, 0, 0)),
                pl.BlockSpec((1, h_dim, d_dim, s_dim), lambda b: (b, 0, 0, 0)),
                pl.BlockSpec((1, h_dim, d_dim, s_dim), lambda b: (b, 0, 0, 0)),
                pl.BlockSpec((h_dim, s_dim, s_dim), lambda b: (0, 0, 0)),
            ],
            scratch_shapes=[pltpu.VMEM((h_dim, s_dim, s_dim), jnp.float32)],
            compiler_params=pltpu.CompilerParams(
                dimension_semantics=("arbitrary",),
                vmem_limit_bytes=vlim,
                disable_bounds_checks=True,
            ),
            name=f"fbc_tpu_tri_allh_bwd_h{h_dim}_d{d_dim}_s{s_dim}",
        )(q, k, v, tb, sm, out, stat, do)

    @jax.custom_vjp
    def _op(q, k, v, tb, sm):
        return _fwd_call(q, k, v, tb, sm, need_lse=False)

    def _fwd(q, k, v, tb, sm):
        o, stat = _fwd_call(q, k, v, tb, sm, need_lse=True)
        o_s = checkpoint_name(o, "tpu_tri_attn_out")
        stat_s = checkpoint_name(stat, "tpu_tri_attn_out")
        return o_s, (q, k, v, tb, sm, o_s, stat_s)

    def _bwd(res, do):
        q, k, v, tb, sm, o, stat = res
        dq, dk, dv, db = _bwd_1pass(q, k, v, tb, sm, o, stat, do.astype(jnp.bfloat16))
        return dq, dk, dv, db, None

    _op.defvjp(_fwd, _bwd)
    return _op


# ---------------------------------------------------------------------------
# Path 3: Pallas Mosaic per-head 1-pass fused backward (large H / S <= 1800)
# ---------------------------------------------------------------------------


@functools.lru_cache(maxsize=64)
def _make_per_head_1pass_op(scale: float, vmem_limit_bytes: int, bias_dtype: jnp.dtype):
    from jax.experimental import pallas as pl
    from jax.experimental.pallas import tpu as pltpu

    sc = float(scale)
    vlim = int(vmem_limit_bytes)

    def _fwd_call(q, k, v, tb, sm, *, need_lse: bool):
        b_dim, h_dim, d_dim, s_dim = q.shape
        in_specs = [
            pl.BlockSpec((1, 1, d_dim, s_dim), lambda h, b: (b, h, 0, 0)),
            pl.BlockSpec((1, 1, d_dim, s_dim), lambda h, b: (b, h, 0, 0)),
            pl.BlockSpec((1, 1, d_dim, s_dim), lambda h, b: (b, h, 0, 0)),
            pl.BlockSpec((1, s_dim, s_dim), lambda h, b: (h, 0, 0)),
            pl.BlockSpec((1, 1, s_dim), lambda h, b: (b, 0, 0)),
        ]
        cp = pltpu.CompilerParams(
            dimension_semantics=("parallel", "parallel"),
            vmem_limit_bytes=vlim,
            disable_bounds_checks=True,
        )
        o_spec = pl.BlockSpec((1, 1, d_dim, s_dim), lambda h, b: (b, h, 0, 0))
        o_sds = jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16)

        if need_lse:
            def kernel(q_ref, k_ref, v_ref, b_ref, m_ref, out_ref, stat_ref):
                mv = m_ref[0]
                k_mask, has_v = mv > 0.5, jnp.sum(mv) > 0.5
                o, m_t, r_t = _one_head_fwd(
                    q_ref[0, 0], k_ref[0, 0], v_ref[0, 0], b_ref[0].astype(jnp.float32),
                    k_mask, has_v, sc, need_lse=True,
                )
                out_ref[0, 0] = o
                stat_ref[0, 0] = jnp.concatenate([m_t, r_t], axis=0)

            return pl.pallas_call(
                kernel,
                out_shape=(o_sds, jax.ShapeDtypeStruct((b_dim, h_dim, 2, s_dim), jnp.float32)),
                grid=(h_dim, b_dim),
                in_specs=in_specs,
                out_specs=[o_spec, pl.BlockSpec((1, 1, 2, s_dim), lambda h, b: (b, h, 0, 0))],
                compiler_params=cp,
                name=f"fbc_tpu_tri_perh_fwdlse_h{h_dim}_d{d_dim}_s{s_dim}",
            )(q, k, v, tb, sm)

        def kernel(q_ref, k_ref, v_ref, b_ref, m_ref, out_ref):
            mv = m_ref[0]
            k_mask, has_v = mv > 0.5, jnp.sum(mv) > 0.5
            out_ref[0, 0] = _one_head_fwd(
                q_ref[0, 0], k_ref[0, 0], v_ref[0, 0], b_ref[0].astype(jnp.float32),
                k_mask, has_v, sc, need_lse=False,
            )

        return pl.pallas_call(
            kernel,
            out_shape=o_sds,
            grid=(h_dim, b_dim),
            in_specs=in_specs,
            out_specs=o_spec,
            compiler_params=cp,
            name=f"fbc_tpu_tri_perh_fwd_h{h_dim}_d{d_dim}_s{s_dim}",
        )(q, k, v, tb, sm)

    def _bwd_1pass(q, k, v, tb, sm, out, stat, do):
        b_dim, h_dim, d_dim, s_dim = q.shape

        def kernel(
            q_ref, k_ref, v_ref, b_ref, m_ref, o_ref, stat_ref, do_ref,
            dq_ref, dk_ref, dv_ref, db_ref, db_acc_ref,
        ):
            b_idx = pl.program_id(1)

            @pl.when(b_idx == 0)
            def _init():
                db_acc_ref[...] = jnp.zeros((s_dim, s_dim), dtype=jnp.float32)

            mv = m_ref[0]
            k_mask, has_v = mv > 0.5, jnp.sum(mv) > 0.5
            dov = jnp.where(has_v, do_ref[0, 0], jnp.zeros((), dtype=jnp.bfloat16))
            dq, dk, dv, ds = _one_head_bwd_core(
                q_ref[0, 0], k_ref[0, 0], v_ref[0, 0],
                o_ref[0, 0].astype(jnp.float32), dov, b_ref[0].astype(jnp.float32),
                k_mask, stat_ref[0, 0, 0:1, :], stat_ref[0, 0, 1:2, :], sc,
            )
            dq_ref[0, 0] = dq.astype(jnp.bfloat16)
            dk_ref[0, 0] = dk.astype(jnp.bfloat16)
            dv_ref[0, 0] = dv.astype(jnp.bfloat16)
            db_acc_ref[...] = db_acc_ref[...] + ds

            @pl.when(b_idx == (b_dim - 1))
            def _flush():
                db_ref[0] = db_acc_ref[...].astype(bias_dtype)

        return pl.pallas_call(
            kernel,
            out_shape=(
                jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16),
                jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16),
                jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16),
                jax.ShapeDtypeStruct((h_dim, s_dim, s_dim), bias_dtype),
            ),
            grid=(h_dim, b_dim),
            in_specs=[
                pl.BlockSpec((1, 1, d_dim, s_dim), lambda h, b: (b, h, 0, 0)),
                pl.BlockSpec((1, 1, d_dim, s_dim), lambda h, b: (b, h, 0, 0)),
                pl.BlockSpec((1, 1, d_dim, s_dim), lambda h, b: (b, h, 0, 0)),
                pl.BlockSpec((1, s_dim, s_dim), lambda h, b: (h, 0, 0)),
                pl.BlockSpec((1, 1, s_dim), lambda h, b: (b, 0, 0)),
                pl.BlockSpec((1, 1, d_dim, s_dim), lambda h, b: (b, h, 0, 0)),
                pl.BlockSpec((1, 1, 2, s_dim), lambda h, b: (b, h, 0, 0)),
                pl.BlockSpec((1, 1, d_dim, s_dim), lambda h, b: (b, h, 0, 0)),
            ],
            out_specs=[
                pl.BlockSpec((1, 1, d_dim, s_dim), lambda h, b: (b, h, 0, 0)),
                pl.BlockSpec((1, 1, d_dim, s_dim), lambda h, b: (b, h, 0, 0)),
                pl.BlockSpec((1, 1, d_dim, s_dim), lambda h, b: (b, h, 0, 0)),
                pl.BlockSpec((1, s_dim, s_dim), lambda h, b: (h, 0, 0)),
            ],
            scratch_shapes=[pltpu.VMEM((s_dim, s_dim), jnp.float32)],
            compiler_params=pltpu.CompilerParams(
                dimension_semantics=("parallel", "arbitrary"),
                vmem_limit_bytes=vlim,
                disable_bounds_checks=True,
            ),
            name=f"fbc_tpu_tri_perh_bwd_h{h_dim}_d{d_dim}_s{s_dim}",
        )(q, k, v, tb, sm, out, stat, do)

    @jax.custom_vjp
    def _op(q, k, v, tb, sm):
        return _fwd_call(q, k, v, tb, sm, need_lse=False)

    def _fwd(q, k, v, tb, sm):
        o, stat = _fwd_call(q, k, v, tb, sm, need_lse=True)
        o_s = checkpoint_name(o, "tpu_tri_attn_out")
        stat_s = checkpoint_name(stat, "tpu_tri_attn_out")
        return o_s, (q, k, v, tb, sm, o_s, stat_s)

    def _bwd(res, do):
        q, k, v, tb, sm, o, stat = res
        dq, dk, dv, db = _bwd_1pass(q, k, v, tb, sm, o, stat, do.astype(jnp.bfloat16))
        return dq, dk, dv, db, None

    _op.defvjp(_fwd, _bwd)
    return _op


# ---------------------------------------------------------------------------
# Path 4: Tiled 128x128 online-softmax + 3-pass zero-atomic backward (huge S)
# ---------------------------------------------------------------------------


@functools.lru_cache(maxsize=64)
def _make_tiled_3pass_op(
    scale: float,
    block_q: int,
    block_k: int,
    vmem_limit_bytes: int,
    bias_dtype: jnp.dtype,
):
    from jax.experimental import pallas as pl
    from jax.experimental.pallas import tpu as pltpu

    sc = float(scale)
    bq = int(block_q)
    bk = int(block_k)
    vlim = int(vmem_limit_bytes)

    def _fwd_kernel_call(q, k, v, tb, sm, *, need_lse: bool):
        b_dim, h_dim, d_dim, s_dim = q.shape
        nq = s_dim // bq
        nk = s_dim // bk

        def _flush_out(hv_ref, out_ref, acc_ref, li_ref):
            has_v = hv_ref[0, 0, 0] > 0.5
            safe_l = jnp.where(has_v, li_ref[...], 1.0)
            inv_l = jnp.where(has_v, 1.0 / safe_l, 0.0)
            o = (acc_ref[...] * inv_l.T).astype(jnp.bfloat16)
            out_ref[0, 0] = jnp.where(has_v, o, jnp.zeros((), dtype=jnp.bfloat16))
            return has_v, inv_l

        def kernel_lse(
            q_ref, k_ref, v_ref, b_ref, m_ref, hv_ref, out_ref, stat_ref, acc_ref, mi_ref, li_ref
        ):
            kj = pl.program_id(3)
            _tiled_fwd_step(q_ref, k_ref, v_ref, b_ref, m_ref, acc_ref, mi_ref, li_ref, kj, sc, d_dim, bq)

            @pl.when(kj == (nk - 1))
            def _flush():
                has_v, inv_l = _flush_out(hv_ref, out_ref, acc_ref, li_ref)
                stat_ref[0, 0] = jnp.concatenate(
                    [jnp.where(has_v, mi_ref[...], 0.0).T, inv_l.T], axis=0
                )

        def kernel_nolse(
            q_ref, k_ref, v_ref, b_ref, m_ref, hv_ref, out_ref, acc_ref, mi_ref, li_ref
        ):
            kj = pl.program_id(3)
            _tiled_fwd_step(q_ref, k_ref, v_ref, b_ref, m_ref, acc_ref, mi_ref, li_ref, kj, sc, d_dim, bq)

            @pl.when(kj == (nk - 1))
            def _flush():
                _flush_out(hv_ref, out_ref, acc_ref, li_ref)

        hv = (jnp.sum(sm, axis=-1, keepdims=True) > 0.5).astype(jnp.float32)  # [B, 1, 1]
        in_specs = [
            pl.BlockSpec((1, 1, d_dim, bq), lambda h, b, qi, kj: (b, h, 0, qi)),
            pl.BlockSpec((1, 1, d_dim, bk), lambda h, b, qi, kj: (b, h, 0, kj)),
            pl.BlockSpec((1, 1, d_dim, bk), lambda h, b, qi, kj: (b, h, 0, kj)),
            pl.BlockSpec((1, bq, bk), lambda h, b, qi, kj: (h, qi, kj)),
            pl.BlockSpec((1, 1, bk), lambda h, b, qi, kj: (b, 0, kj)),
            pl.BlockSpec((1, 1, 1), lambda h, b, qi, kj: (b, 0, 0)),
        ]
        scratch = [
            pltpu.VMEM((d_dim, bq), jnp.float32),
            pltpu.VMEM((bq, 1), jnp.float32),
            pltpu.VMEM((bq, 1), jnp.float32),
        ]
        cp = pltpu.CompilerParams(
            dimension_semantics=("parallel", "parallel", "parallel", "arbitrary"),
            vmem_limit_bytes=vlim,
            disable_bounds_checks=True,
        )
        if need_lse:
            return pl.pallas_call(
                kernel_lse,
                out_shape=(
                    jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16),
                    jax.ShapeDtypeStruct((b_dim, h_dim, 2, s_dim), jnp.float32),
                ),
                grid=(h_dim, b_dim, nq, nk),
                in_specs=in_specs,
                out_specs=[
                    pl.BlockSpec((1, 1, d_dim, bq), lambda h, b, qi, kj: (b, h, 0, qi)),
                    pl.BlockSpec((1, 1, 2, bq), lambda h, b, qi, kj: (b, h, 0, qi)),
                ],
                scratch_shapes=scratch,
                compiler_params=cp,
                name=f"fbc_tpu_tri_tiled_fwdlse_d{d_dim}_s{s_dim}_b{bq}",
            )(q, k, v, tb, sm, hv)
        return pl.pallas_call(
            kernel_nolse,
            out_shape=jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16),
            grid=(h_dim, b_dim, nq, nk),
            in_specs=in_specs,
            out_specs=pl.BlockSpec((1, 1, d_dim, bq), lambda h, b, qi, kj: (b, h, 0, qi)),
            scratch_shapes=scratch,
            compiler_params=cp,
            name=f"fbc_tpu_tri_tiled_fwd_d{d_dim}_s{s_dim}_b{bq}",
        )(q, k, v, tb, sm, hv)

    def _bwd_3pass(q, k, v, tb, sm, out, stat, do):
        b_dim, h_dim, d_dim, s_dim = q.shape
        nq = s_dim // bq
        nk = s_dim // bk
        hv = (jnp.sum(sm, axis=-1, keepdims=True) > 0.5).astype(jnp.float32)  # [B, 1, 1]
        do_masked = jnp.where(hv[:, None, :, :] > 0.5, do, jnp.zeros((), dtype=jnp.bfloat16))
        m_stat = stat[:, :, 0:1, :]
        inv_l = stat[:, :, 1:2, :]
        # Optimization barrier prevents XLA's multi-output multiply-reduce fusion
        # from eliding f32->bf16->f32 inside delta_r_all while dp_r consumes
        # BF16 dov_r_bf, preserving exact zero-sum softmax backward invariance.
        dov_r_bf = jax.lax.optimization_barrier(
            (do_masked.astype(jnp.float32) * inv_l).astype(jnp.bfloat16)
        )
        delta_r_all = jnp.sum(
            dov_r_bf.astype(jnp.float32) * out.astype(jnp.float32),
            axis=2,
            keepdims=True,
        )  # [B, H, 1, S]

        # Pass 1: dK, dV (outer K-block, inner Q-block)
        def dkv_kernel(
            q_ref, k_ref, v_ref, b_ref, m_ref, m_stat_ref, do_ref, d_ref,
            dk_ref, dv_ref, dk_acc_ref, dv_acc_ref,
        ):
            qi = pl.program_id(3)

            @pl.when(qi == 0)
            def _init():
                dk_acc_ref[...] = jnp.zeros((d_dim, bk), dtype=jnp.float32)
                dv_acc_ref[...] = jnp.zeros((d_dim, bk), dtype=jnp.float32)

            qv, _, dov_r, u, ds = _tiled_bwd_ds(q_ref, k_ref, v_ref, b_ref, m_ref, m_stat_ref, do_ref, d_ref, sc)
            dv_acc_ref[...] = dv_acc_ref[...] + jnp.dot(
                dov_r, u.astype(jnp.bfloat16), preferred_element_type=jnp.float32
            )
            dk_acc_ref[...] = dk_acc_ref[...] + jnp.dot(
                qv, ds.astype(jnp.bfloat16), preferred_element_type=jnp.float32
            )

            @pl.when(qi == (nq - 1))
            def _flush():
                dk_ref[0, 0] = (dk_acc_ref[...] * sc).astype(jnp.bfloat16)
                dv_ref[0, 0] = dv_acc_ref[...].astype(jnp.bfloat16)

        cp_bwd = pltpu.CompilerParams(
            dimension_semantics=("parallel", "parallel", "parallel", "arbitrary"),
            vmem_limit_bytes=vlim,
            disable_bounds_checks=True,
        )
        dk, dv = pl.pallas_call(
            dkv_kernel,
            out_shape=(
                jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16),
                jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16),
            ),
            grid=(h_dim, b_dim, nk, nq),
            in_specs=[
                pl.BlockSpec((1, 1, d_dim, bq), lambda h, b, kj, qi: (b, h, 0, qi)),
                pl.BlockSpec((1, 1, d_dim, bk), lambda h, b, kj, qi: (b, h, 0, kj)),
                pl.BlockSpec((1, 1, d_dim, bk), lambda h, b, kj, qi: (b, h, 0, kj)),
                pl.BlockSpec((1, bq, bk), lambda h, b, kj, qi: (h, qi, kj)),
                pl.BlockSpec((1, 1, bk), lambda h, b, kj, qi: (b, 0, kj)),
                pl.BlockSpec((1, 1, 1, bq), lambda h, b, kj, qi: (b, h, 0, qi)),
                pl.BlockSpec((1, 1, d_dim, bq), lambda h, b, kj, qi: (b, h, 0, qi)),
                pl.BlockSpec((1, 1, 1, bq), lambda h, b, kj, qi: (b, h, 0, qi)),
            ],
            out_specs=[
                pl.BlockSpec((1, 1, d_dim, bk), lambda h, b, kj, qi: (b, h, 0, kj)),
                pl.BlockSpec((1, 1, d_dim, bk), lambda h, b, kj, qi: (b, h, 0, kj)),
            ],
            scratch_shapes=[
                pltpu.VMEM((d_dim, bk), jnp.float32),
                pltpu.VMEM((d_dim, bk), jnp.float32),
            ],
            compiler_params=cp_bwd,
            name=f"fbc_tpu_tri_tiled_dkv_d{d_dim}_s{s_dim}_b{bq}",
        )(q, k, v, tb, sm, m_stat, dov_r_bf, delta_r_all)

        # Pass 2: dQ (outer Q-block, inner K-block)
        def dq_kernel(
            q_ref, k_ref, v_ref, b_ref, m_ref, m_stat_ref, do_ref, d_ref, dq_ref, dq_acc_ref
        ):
            kj = pl.program_id(3)

            @pl.when(kj == 0)
            def _init():
                dq_acc_ref[...] = jnp.zeros((d_dim, bq), dtype=jnp.float32)

            _, kv, _, _, ds = _tiled_bwd_ds(q_ref, k_ref, v_ref, b_ref, m_ref, m_stat_ref, do_ref, d_ref, sc)
            dq_acc_ref[...] = dq_acc_ref[...] + jnp.dot(
                kv, ds.astype(jnp.bfloat16).T, preferred_element_type=jnp.float32
            )

            @pl.when(kj == (nk - 1))
            def _flush():
                dq_ref[0, 0] = (dq_acc_ref[...] * sc).astype(jnp.bfloat16)

        dq = pl.pallas_call(
            dq_kernel,
            out_shape=jax.ShapeDtypeStruct((b_dim, h_dim, d_dim, s_dim), jnp.bfloat16),
            grid=(h_dim, b_dim, nq, nk),
            in_specs=[
                pl.BlockSpec((1, 1, d_dim, bq), lambda h, b, qi, kj: (b, h, 0, qi)),
                pl.BlockSpec((1, 1, d_dim, bk), lambda h, b, qi, kj: (b, h, 0, kj)),
                pl.BlockSpec((1, 1, d_dim, bk), lambda h, b, qi, kj: (b, h, 0, kj)),
                pl.BlockSpec((1, bq, bk), lambda h, b, qi, kj: (h, qi, kj)),
                pl.BlockSpec((1, 1, bk), lambda h, b, qi, kj: (b, 0, kj)),
                pl.BlockSpec((1, 1, 1, bq), lambda h, b, qi, kj: (b, h, 0, qi)),
                pl.BlockSpec((1, 1, d_dim, bq), lambda h, b, qi, kj: (b, h, 0, qi)),
                pl.BlockSpec((1, 1, 1, bq), lambda h, b, qi, kj: (b, h, 0, qi)),
            ],
            out_specs=pl.BlockSpec((1, 1, d_dim, bq), lambda h, b, qi, kj: (b, h, 0, qi)),
            scratch_shapes=[pltpu.VMEM((d_dim, bq), jnp.float32)],
            compiler_params=cp_bwd,
            name=f"fbc_tpu_tri_tiled_dq_d{d_dim}_s{s_dim}_b{bq}",
        )(q, k, v, tb, sm, m_stat, dov_r_bf, delta_r_all)

        # Pass 3: Batch-reduced dBias (zero HBM atomics; B is innermost arbitrary dim)
        def db_kernel(
            q_ref, k_ref, v_ref, b_ref, m_ref, m_stat_ref, do_ref, d_ref, db_ref, db_acc_ref
        ):
            b_idx = pl.program_id(3)

            @pl.when(b_idx == 0)
            def _init():
                db_acc_ref[...] = jnp.zeros((bq, bk), dtype=jnp.float32)

            _, _, _, _, ds = _tiled_bwd_ds(q_ref, k_ref, v_ref, b_ref, m_ref, m_stat_ref, do_ref, d_ref, sc)
            db_acc_ref[...] = db_acc_ref[...] + ds

            @pl.when(b_idx == (b_dim - 1))
            def _flush():
                db_ref[0] = db_acc_ref[...].astype(bias_dtype)

        db = pl.pallas_call(
            db_kernel,
            out_shape=jax.ShapeDtypeStruct((h_dim, s_dim, s_dim), bias_dtype),
            grid=(h_dim, nq, nk, b_dim),
            in_specs=[
                pl.BlockSpec((1, 1, d_dim, bq), lambda h, qi, kj, b: (b, h, 0, qi)),
                pl.BlockSpec((1, 1, d_dim, bk), lambda h, qi, kj, b: (b, h, 0, kj)),
                pl.BlockSpec((1, 1, d_dim, bk), lambda h, qi, kj, b: (b, h, 0, kj)),
                pl.BlockSpec((1, bq, bk), lambda h, qi, kj, b: (h, qi, kj)),
                pl.BlockSpec((1, 1, bk), lambda h, qi, kj, b: (b, 0, kj)),
                pl.BlockSpec((1, 1, 1, bq), lambda h, qi, kj, b: (b, h, 0, qi)),
                pl.BlockSpec((1, 1, d_dim, bq), lambda h, qi, kj, b: (b, h, 0, qi)),
                pl.BlockSpec((1, 1, 1, bq), lambda h, qi, kj, b: (b, h, 0, qi)),
            ],
            out_specs=pl.BlockSpec((1, bq, bk), lambda h, qi, kj, b: (h, qi, kj)),
            scratch_shapes=[pltpu.VMEM((bq, bk), jnp.float32)],
            compiler_params=cp_bwd,
            name=f"fbc_tpu_tri_tiled_db_d{d_dim}_s{s_dim}_b{bq}",
        )(q, k, v, tb, sm, m_stat, dov_r_bf, delta_r_all)

        return dq, dk, dv, db

    @jax.custom_vjp
    def _op(q, k, v, tb, sm):
        return _fwd_kernel_call(q, k, v, tb, sm, need_lse=False)

    def _fwd(q, k, v, tb, sm):
        o, stat = _fwd_kernel_call(q, k, v, tb, sm, need_lse=True)
        o_s = checkpoint_name(o, "tpu_tri_attn_out")
        stat_s = checkpoint_name(stat, "tpu_tri_attn_out")
        return o_s, (q, k, v, tb, sm, o_s, stat_s)

    def _bwd(res, do):
        q, k, v, tb, sm, o, stat = res
        dq, dk, dv, db = _bwd_3pass(q, k, v, tb, sm, o, stat, do.astype(jnp.bfloat16))
        return dq, dk, dv, db, None

    _op.defvjp(_fwd, _bwd)
    return _op


# ---------------------------------------------------------------------------
# Public Entry Points & Self-Test
# ---------------------------------------------------------------------------


def tpu_triangle_attention_bhds(
    q: jax.Array,
    k: jax.Array,
    v: jax.Array,
    tri_bias: jax.Array,
    seq_mask: jax.Array,
    *,
    scale: float | None = None,
    impl: str | None = None,
    block_size: int | None = None,
    bchunk_block_b: int | None = None,
) -> jax.Array:
    """Strict-O(N^2)-HBM TPU Triangle Attention taking/returning ``[B, H, D, S]``."""
    if q.ndim != 4 or k.shape != q.shape or v.shape != q.shape:
        raise ValueError(f"Expected matching 4D [B, H, D, S] q/k/v, got {q.shape}, {k.shape}, {v.shape}")
    if q.dtype != k.dtype or q.dtype != v.dtype:
        raise ValueError(
            f"Expected matching q/k/v dtypes, got q={q.dtype}, k={k.dtype}, v={v.dtype}"
        )
    b_dim, h_dim, d_dim, s_dim = (int(x) for x in q.shape)
    if tri_bias.shape != (h_dim, s_dim, s_dim):
        raise ValueError(
            f"Expected tri_bias shape ({h_dim}, {s_dim}, {s_dim}), got {tri_bias.shape}"
        )
    sc = float(d_dim) ** (-0.5) if scale is None else float(scale)
    sm = _normalize_seq_mask(seq_mask, b_dim, s_dim)

    override = _active_mode_override()
    eff_impl = impl
    if eff_impl is None and override is not None:
        eff_impl = _MODE_TO_IMPL.get(override, override)

    plan = select_tpu_tri_attn_plan(
        b_dim,
        h_dim,
        d_dim,
        s_dim,
        bias_dtype_bytes=int(jnp.dtype(tri_bias.dtype).itemsize),
        impl=eff_impl,
        block_size=block_size,
        bchunk_block_b=bchunk_block_b,
    )
    mode = plan["mode"]
    all_bf16 = q.dtype == jnp.bfloat16 and k.dtype == jnp.bfloat16 and v.dtype == jnp.bfloat16
    actual_mode = "bchunk" if (mode == "bchunk" or not all_bf16 or not _is_tpu()) else mode
    _record_dispatch_event(
        {
            "requested_impl": _normalize_impl(eff_impl),
            "mode": actual_mode,
            "shape": (b_dim, h_dim, d_dim, s_dim),
            "q_dtype": str(q.dtype),
            "bias_dtype": str(tri_bias.dtype),
            "block_b": plan["block_b"],
            "block_q": plan["block_q"],
            "block_k": plan["block_k"],
        }
    )
    if actual_mode == "bchunk":
        return _bchunk_attention_bhds(
            q, k, v, tri_bias, sm, sc, block_b=plan["block_b"]
        )

    tb_dtype = jnp.dtype(tri_bias.dtype)
    if tb_dtype not in (jnp.bfloat16, jnp.float32):
        tri_bias = tri_bias.astype(jnp.bfloat16)
        tb_dtype = jnp.dtype(jnp.bfloat16)

    vlim = plan["vmem_limit_bytes"]
    if mode == "all_h_1pass":
        op = _make_all_h_1pass_op(sc, vlim, tb_dtype)
        return op(q, k, v, tri_bias, sm)
    if mode == "per_head_1pass":
        op = _make_per_head_1pass_op(sc, vlim, tb_dtype)
        return op(q, k, v, tri_bias, sm)

    # tiled_3pass: pad S to multiple of block_q=block_k; zero mask on padded
    # keys & zero q/k/v/out/do beyond s_dim so padding never leaks gradients.
    bq = plan["block_q"]
    bk = plan["block_k"]
    qp = _pad_last_dim_to_multiple(q, bq, 0.0)
    kp = _pad_last_dim_to_multiple(k, bk, 0.0)
    vp = _pad_last_dim_to_multiple(v, bk, 0.0)
    tbp = _pad_2d_square_to_multiple(tri_bias, bq)
    smp = _pad_last_dim_to_multiple(sm, bk, 0.0)
    op = _make_tiled_3pass_op(sc, bq, bk, vlim, tb_dtype)
    out_p = op(qp, kp, vp, tbp, smp)
    return out_p[:, :, :, :s_dim]


def _cos_sim_np(a: np.ndarray, b: np.ndarray) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    na = float(np.linalg.norm(af))
    nb = float(np.linalg.norm(bf))
    if na == 0.0 and nb == 0.0:
        return 1.0
    if na == 0.0 or nb == 0.0:
        return 0.0
    return float(np.dot(af, bf) / (na * nb))


def _rel_l2_np(a: np.ndarray, b: np.ndarray) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    nb = float(np.linalg.norm(bf))
    diff = float(np.linalg.norm(af - bf))
    if nb == 0.0:
        return 0.0 if diff == 0.0 else float("inf")
    return diff / nb


def _norm_ratio_np(a: np.ndarray, b: np.ndarray) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    na = float(np.linalg.norm(af))
    nb = float(np.linalg.norm(bf))
    if nb == 0.0:
        return 1.0 if na == 0.0 else float("inf")
    return na / nb


def _grad_metrics_ok(
    actual,
    ref,
    *,
    min_cos: float = 0.99,
    max_rel_l2: float = 0.12,
    min_norm_ratio: float = 0.88,
    max_norm_ratio: float = 1.12,
) -> bool:
    af = np.asarray(jnp.asarray(actual).astype(jnp.float32), dtype=np.float64)
    rf = np.asarray(jnp.asarray(ref).astype(jnp.float32), dtype=np.float64)
    if not (np.all(np.isfinite(af)) and np.all(np.isfinite(rf))):
        return False
    cos = _cos_sim_np(af, rf)
    rel = _rel_l2_np(af, rf)
    ratio = _norm_ratio_np(af, rf)
    return (
        np.isfinite(cos)
        and cos > min_cos
        and np.isfinite(rel)
        and rel <= max_rel_l2
        and np.isfinite(ratio)
        and min_norm_ratio <= ratio <= max_norm_ratio
    )


def _in_non_eval_trace() -> bool:
    try:
        from jax._src import core as jax_core

        if hasattr(jax_core, "trace_ctx") and hasattr(jax_core, "eval_trace"):
            return jax_core.trace_ctx.trace is not jax_core.eval_trace
    except Exception:
        pass
    return False


def _top_level_eval_ctx():
    """Temporarily restore top-level eager evaluation if called during JAX tracing."""
    try:
        from jax._src import core as jax_core

        if hasattr(jax_core, "set_current_trace") and hasattr(jax_core, "eval_trace"):
            return jax_core.set_current_trace(jax_core.eval_trace)
    except Exception:
        pass
    return contextlib.nullcontext()


def _qualify_single_tri_attn_mode(
    canonical_mode: str,
    *,
    block_size: int = 128,
    bias_dtype: jnp.dtype = jnp.bfloat16,
    head_dim: int = 32,
) -> bool:
    test_impl = _MODE_TO_IMPL[canonical_mode]
    bs = _tiled_block_size(block_size)
    tb_dtype = jnp.dtype(bias_dtype)
    d_dim = int(head_dim)
    b_dim, h_dim = 16, 4
    real_b = 12
    if canonical_mode == "tiled_3pass":
        # S=384 exercises at least two live 256-key tiles (padded to 512) and
        # three 128-key tiles, with noncontiguous holes and dead first/middle/last tiles.
        s_dim = 384
        sm_np = np.zeros((b_dim, s_dim), dtype=bool)
        # Rows 0..5: live across [0:300] with noncontiguous holes
        sm_np[:6, :300] = True
        sm_np[:6, 10:20] = False
        sm_np[:6, 128:136] = False
        sm_np[:6, 270:275] = False
        # Rows 6..7: dead first tile ([0:256] dead, [256:300] live)
        sm_np[6:8, 256:300] = True
        # Rows 8..9: dead middle 128-tile ([100:260] dead)
        sm_np[8:10, :100] = True
        sm_np[8:10, 260:300] = True
        # Rows 10..11: dead final tile ([120:384] dead)
        sm_np[10:12, :120] = True
        # Rows 12..15: completely dead batch rows
        valid_a, valid_b = 1, bs + 2
    else:
        s_dim = 32
        sm_np = np.zeros((b_dim, s_dim), dtype=bool)
        sm_np[:real_b, :12] = True
        sm_np[:real_b, 5:7] = False
        valid_a, valid_b = 1, 17

    sc = float(d_dim) ** (-0.5)
    q = jax.random.normal(jax.random.PRNGKey(0), (b_dim, h_dim, d_dim, s_dim), jnp.bfloat16)
    k = jax.random.normal(jax.random.PRNGKey(1), (b_dim, h_dim, d_dim, s_dim), jnp.bfloat16)
    v = jax.random.normal(jax.random.PRNGKey(2), (b_dim, h_dim, d_dim, s_dim), jnp.bfloat16)
    tb = jax.random.normal(jax.random.PRNGKey(3), (h_dim, s_dim, s_dim), tb_dtype)
    do = jax.random.normal(jax.random.PRNGKey(4), (b_dim, h_dim, d_dim, s_dim), jnp.bfloat16)
    sm = jnp.asarray(sm_np)

    def _run_test(q_, k_, v_, tb_, sm_, do_):
        o, vjp_fn = jax.vjp(
            lambda q0, k0, v0, b0: tpu_triangle_attention_bhds(
                q0, k0, v0, b0, sm_, scale=sc, impl=test_impl, block_size=bs
            ),
            q_, k_, v_, tb_,
        )
        dq, dk, dv, db = vjp_fn(do_)
        return o, dq, dk, dv, db

    def _run_ref(q_, k_, v_, tb_, sm_, do_):
        def ref_fn(q0, k0, v0, b0):
            logits = jnp.einsum("bhds,bhdt->bhst", q0, k0) * sc + b0[None]
            has_v = jnp.any(sm_, axis=-1)
            safe_m = jnp.where(has_v[:, None], sm_, True)
            logits = jnp.where(safe_m[:, None, None, :], logits, -jnp.inf)
            m = jax.lax.stop_gradient(jnp.max(logits, axis=-1, keepdims=True))
            p = jnp.where(safe_m[:, None, None, :], jnp.exp(logits - m), 0.0)
            p = p / jnp.maximum(jnp.sum(p, axis=-1, keepdims=True), 1e-30)
            o = jnp.einsum("bhst,bhdt->bhds", p, v0)
            return jnp.where(has_v[:, None, None, None], o, 0.0)

        o, vjp_fn = jax.vjp(ref_fn, q_, k_, v_, tb_)
        dq, dk, dv, db = vjp_fn(do_)
        return o, dq, dk, dv, db

    run_jit = jax.jit(_run_test)
    o, dq, dk, dv, db = run_jit(q, k, v, tb, sm, do)
    ro, rdq, rdk, rdv, rdb = jax.jit(_run_ref)(
        q.astype(jnp.float32),
        k.astype(jnp.float32),
        v.astype(jnp.float32),
        tb.astype(jnp.float32),
        sm,
        do.astype(jnp.float32),
    )
    o_np = np.asarray(o.astype(jnp.float32))
    ro_np = np.asarray(ro)
    dq_np = np.asarray(dq.astype(jnp.float32))
    dk_np = np.asarray(dk.astype(jnp.float32))
    dv_np = np.asarray(dv.astype(jnp.float32))
    db_np = np.asarray(db.astype(jnp.float32))

    globally_masked = ~np.any(sm_np, axis=0)
    per_row_masked = (~sm_np)[:, None, None, :]
    if not (
        bool(np.all(np.isfinite(o_np)))
        and float(np.max(np.abs(o_np - ro_np))) <= 5e-2
        and _rel_l2_np(o_np, ro_np) <= 5e-2
        and float(np.max(np.abs(o_np[real_b:]))) == 0.0
        and float(np.max(np.abs(dq_np[real_b:]))) == 0.0
        and float(np.max(np.abs(np.where(per_row_masked, dk_np, 0.0)))) == 0.0
        and float(np.max(np.abs(np.where(per_row_masked, dv_np, 0.0)))) == 0.0
        and (
            not np.any(globally_masked)
            or float(np.max(np.abs(db_np[:, :, globally_masked]))) == 0.0
        )
        and _grad_metrics_ok(dq_np, rdq)
        and _grad_metrics_ok(dk_np, rdk)
        and _grad_metrics_ok(dv_np, rdv)
        and _grad_metrics_ok(db_np, rdb)
    ):
        return False

    if canonical_mode == "tiled_3pass" and float(np.max(np.abs(db_np[:, :, 256:300]))) == 0.0:
        return False

    # Two-valid-key common-offset invariance probe (reuses compiled shape).
    q_z = jnp.zeros_like(q)
    k_z = jnp.zeros_like(k)
    v_2k_np = np.ones((b_dim, h_dim, d_dim, s_dim), dtype=np.float32)
    v_2k_np[:, :, :, valid_a] = 0.0
    v_2k_np[:, :, :, valid_b] = 1.0
    v_2k = jnp.asarray(v_2k_np, dtype=jnp.bfloat16)
    sm_2k_np = np.zeros((b_dim, s_dim), dtype=bool)
    sm_2k_np[:real_b, valid_a] = True
    sm_2k_np[:real_b, valid_b] = True
    sm_2k = jnp.asarray(sm_2k_np)
    do_1 = jnp.ones_like(do)
    expected_dv = 0.5 * float(s_dim)
    expected_db_a = -0.25 * float(d_dim) * float(real_b)
    expected_db_b = 0.25 * float(d_dim) * float(real_b)

    for offset in (-2e9, 1e8):
        tb_off = jnp.full((h_dim, s_dim, s_dim), offset, dtype=tb_dtype)
        o2, dq2, dk2, dv2, db2 = run_jit(q_z, k_z, v_2k, tb_off, sm_2k, do_1)
        o2_np = np.asarray(o2.astype(jnp.float32))
        dq2_np = np.asarray(dq2.astype(jnp.float32))
        dk2_np = np.asarray(dk2.astype(jnp.float32))
        dv2_np = np.asarray(dv2.astype(jnp.float32))
        db2_np = np.asarray(db2.astype(jnp.float32))
        if not (
            np.all(np.isfinite(o2_np))
            and np.all(np.isfinite(dq2_np))
            and np.all(np.isfinite(dk2_np))
            and np.all(np.isfinite(dv2_np))
            and np.all(np.isfinite(db2_np))
        ):
            return False
        if float(np.max(np.abs(dq2_np))) != 0.0 or float(np.max(np.abs(dk2_np))) != 0.0:
            return False
        if float(np.max(np.abs(o2_np[:real_b] - 0.5))) > 1e-3:
            return False
        if float(np.max(np.abs(o2_np[real_b:]))) != 0.0:
            return False
        if float(np.max(np.abs(dv2_np[:real_b, :, :, valid_a] - expected_dv))) > 1e-2:
            return False
        if float(np.max(np.abs(dv2_np[:real_b, :, :, valid_b] - expected_dv))) > 1e-2:
            return False
        dv2_masked = dv2_np.copy()
        dv2_masked[:real_b, :, :, valid_a] = 0.0
        dv2_masked[:real_b, :, :, valid_b] = 0.0
        if float(np.max(np.abs(dv2_masked))) != 0.0:
            return False
        if float(np.max(np.abs(db2_np[:, :, valid_a] - expected_db_a))) > 1e-2:
            return False
        if float(np.max(np.abs(db2_np[:, :, valid_b] - expected_db_b))) > 1e-2:
            return False
        db2_masked = db2_np.copy()
        db2_masked[:, :, valid_a] = 0.0
        db2_masked[:, :, valid_b] = 0.0
        if float(np.max(np.abs(db2_masked))) != 0.0:
            return False

    # Constant-V, uniform-logit zero-sum softmax gradient invariant probe (reuses compiled shape).
    k_nz = k_z.at[:, :, :, 0].set(jnp.asarray(1.0, dtype=jnp.bfloat16))
    v_ones = jnp.ones_like(v)
    tb_zero = jnp.zeros((h_dim, s_dim, s_dim), dtype=tb_dtype)
    sm_all = jnp.ones((b_dim, s_dim), dtype=bool)
    o3, dq3, dk3, _dv3, db3 = run_jit(q_z, k_nz, v_ones, tb_zero, sm_all, do_1)
    o3_np = np.asarray(o3.astype(jnp.float32))
    dq3_np = np.asarray(dq3.astype(jnp.float32))
    dk3_np = np.asarray(dk3.astype(jnp.float32))
    db3_np = np.asarray(db3.astype(jnp.float32))
    if not (
        np.all(np.isfinite(o3_np))
        and np.all(np.isfinite(dq3_np))
        and np.all(np.isfinite(dk3_np))
        and np.all(np.isfinite(db3_np))
    ):
        return False
    if float(np.max(np.abs(o3_np - 1.0))) > 1e-3:
        return False
    if float(np.max(np.abs(db3_np))) > 1e-6 or float(np.max(np.abs(dq3_np))) > 1e-6 or float(np.max(np.abs(dk3_np))) > 1e-6:
        return False
    return True


def qualify_tpu_tri_attn_mode(
    mode: str,
    *,
    block_size: int = 128,
    bias_dtype: jnp.dtype = jnp.bfloat16,
    head_dim: int = 32,
) -> bool:
    """Independently qualify one TPU triangle-attention mode.

    Each ``(mode, block_size, bias_dtype, head_dim, device_kind, jax, libtpu)``
    entry is cached separately so one failing mode never disables the rest.
    """
    raw_mode = str(mode).strip().lower()
    canonical = _CANONICAL_MODE_MAP.get(raw_mode)
    if canonical is None:
        raise ValueError(
            f"Unknown TPU triangle-attention mode {mode!r}; expected one of "
            f"{sorted(_MODE_TO_IMPL.keys())}"
        )
    if not _is_tpu():
        return False
    bs = _tiled_block_size(block_size)
    tb_dtype = jnp.dtype(bias_dtype)
    d_dim = int(head_dim)
    key = _mode_cache_key(canonical, bs, tb_dtype, d_dim)
    with _SELFTEST_LOCK:
        if key in _SELFTEST_CACHE:
            return _SELFTEST_CACHE[key]
        tracing = _in_non_eval_trace()
        if tracing:
            warnings.warn(
                f"qualify_tpu_tri_attn_mode(mode={canonical!r}) invoked during JAX tracing; "
                "call eagerly outside jit/vjp to avoid private eval-trace fallback.",
                RuntimeWarning,
            )
        ctx = _top_level_eval_ctx() if tracing else contextlib.nullcontext()
        try:
            with ctx:
                ok = bool(
                    _qualify_single_tri_attn_mode(
                        canonical,
                        block_size=bs,
                        bias_dtype=tb_dtype,
                        head_dim=d_dim,
                    )
                )
            _SELFTEST_CACHE[key] = ok
            return ok
        except Exception as exc:
            warnings.warn(
                f"Pallas TPU triangle attention qualification failed "
                f"(mode={canonical!r}, block_size={bs}, bias_dtype={tb_dtype}, head_dim={d_dim}): {exc}",
                RuntimeWarning,
            )
            _SELFTEST_CACHE[key] = False
            return False


def qualify_tpu_tri_attn_for_plan(
    plan: Mapping,
    *,
    bias_dtype: jnp.dtype = jnp.bfloat16,
) -> bool:
    """Qualify the exact resolved ``(mode, block_size, bias_dtype, head_dim)`` of ``plan``.

    Unlike aggregate ``qualify_tpu_tri_attn()``, this checks only the resolved
    plan target so a failing ``tiled_3pass`` never disables a passing
    ``all_h_1pass`` and forced requests that fall back via VMEM budget still
    qualify their actual target mode.
    """
    mode = str(plan["mode"])
    bs = int(plan["block_q"]) if mode == "tiled_3pass" else 128
    d_dim = int(plan["head_dim"])
    return qualify_tpu_tri_attn_mode(
        mode,
        block_size=bs,
        bias_dtype=bias_dtype,
        head_dim=d_dim,
    )


def qualify_tpu_tri_attn(
    req: str | None = None,
    *,
    block_size: int | None = None,
    bias_dtype: jnp.dtype = jnp.bfloat16,
    head_dim: int | None = None,
    require_all: bool = True,
) -> bool:
    """Eagerly qualify relevant Pallas Mosaic TPU attention modes independently.

    When ``head_dim`` is ``None``, qualifies both ``D=32`` and ``D=16`` (the two
    head dimensions present in AF2 Evoformer/MSA attention) and includes
    ``bchunk`` for ``"auto"`` requests. For per-plan gating that never lets one
    failing mode disable another, prefer ``qualify_tpu_tri_attn_for_plan(plan)``;
    for startup availability checks where any passing mode keeps per-plan Pallas
    eligible, pass ``require_all=False``.
    """
    if not _is_tpu():
        return False
    eff_req = _requested_impl_env() if req is None else (str(req).strip().lower() or "auto")
    if eff_req in _FALLBACK_ENV_IMPLS:
        return False
    bs = _tiled_block_size(block_size, mxu_size=_get_tpu_hw()[1])
    head_dims = (32, 16) if head_dim is None else (int(head_dim),)
    if eff_req in _CANONICAL_MODE_MAP:
        results = [
            qualify_tpu_tri_attn_mode(
                eff_req,
                block_size=(bs if _CANONICAL_MODE_MAP[eff_req] == "tiled_3pass" else 128),
                bias_dtype=bias_dtype,
                head_dim=d_dim,
            )
            for d_dim in head_dims
        ]
        return all(results) if require_all else any(results)
    modes = ("all_h_1pass", "per_head_1pass", "tiled_3pass", "bchunk")
    # Evaluate every (mode, head_dim) eagerly without short-circuiting so one
    # failing mode never prevents passing modes from being cached as qualified.
    results = [
        qualify_tpu_tri_attn_mode(
            m,
            block_size=(bs if m == "tiled_3pass" else 128),
            bias_dtype=bias_dtype,
            head_dim=d_dim,
        )
        for m in modes
        for d_dim in head_dims
    ]
    return all(results) if require_all else any(results)


def tpu_tri_attn_selftest_ok() -> bool:
    """Return cached qualification status for Pallas Mosaic TPU attention."""
    return qualify_tpu_tri_attn()
