# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Fused Pallas Triton CUDA kernels (BF16 LayerNorm fwd + split-dx custom_vjp).

Zero external ``triton`` wheel dependency: lowers directly through JAX's built-in
``jax.experimental.pallas`` and ``jax.experimental.pallas.triton`` stack.

Numerical contract:
    ``pallas_layernorm_bf16`` intentionally computes single-pass **centered**
    variance ``sum((x - mean)^2) / C`` in FP32 even when AF2 callers request
    Haiku's ``use_fast_variance=True``. Centered variance avoids catastrophic
    cancellation on near-constant high-magnitude BF16 rows (e.g., ``1024`` with
    small perturbations) while preserving full BF16 checkpoint parity.

Architecture / VRAM / M-gated tuning:
    - Blackwell (``cc[0] >= 12``) AND ``effective_vram_gib >= 36.0`` AND
      ``m <= FREEBINDCRAFT_CUDA_LN_JAX_BWD_MAX_M`` (default ``768^2 = 589824``):
      auto-selects ``(BLOCK_M=32, num_warps=8, num_stages=1, bwd_impl='jax')``
      to avoid the 3.73x Blackwell SM120 Pallas LN backward cliff.
    - Hopper (``sm_90``), Ada (``sm_89``), Ampere (``sm_80``/``sm_86``),
      lower/shared per-worker VRAM (``< 36 GiB``), large tensors (``m > max_m``),
      or non-CUDA: strictly keeps ``bwd_impl='pallas'`` (zero extra VRAM).

Differentiation & batching contract:
    First-order reverse-mode (``@jax.custom_vjp``) with ``@jax.custom_batching.custom_vmap``
    registered on the inner Pallas primitives so ``jax.vmap`` collapses unbatched-param
    batch dimensions into a single fused 1D-grid Triton kernel. The primal output-only
    kernel emits only ``y`` (no mean/rstd buffers). The backward pass splits ``dx``
    (Pallas Triton or pure-JAX inline-cast XLA fusion) from ``dscale`` / ``doffset``
    (pure-JAX FP32 reductions cast to parameter dtypes) so XLA dead-code-eliminates
    affine parameter gradients completely when differentiating only activations/inputs.
"""
from __future__ import annotations

from collections.abc import Mapping
import concurrent.futures
import functools
import math
import os
from typing import NamedTuple
import warnings

import jax
import jax.numpy as jnp
import numpy as np
from jax.experimental import pallas as pl
from jax.experimental.pallas import triton as pltriton

# Exact power-of-2 channel widths covering 100% of Evoformer pair (128),
# MSA (256), extra MSA / template pair (64), and 512-wide projections.
# Non-power-of-2 widths (e.g. structure module single 384) fall back cleanly.
SUPPORTED_LN_WIDTHS: tuple[int, ...] = (64, 128, 256, 512)

# Signed int32 element ceiling for Triton pointer/row-offset arithmetic.
MAX_I32_LN_ELEMS: int = (1 << 31) - 1

# Optional test hook to force interpret=True or interpret=False explicitly.
_PALLAS_INTERPRET_OVERRIDE: bool | None = None

_VALID_BLOCK_M_OVERRIDES: frozenset[int] = frozenset({1, 2, 4, 8, 16, 32, 64, 128})
_VALID_NUM_WARPS_OVERRIDES: frozenset[int] = frozenset({1, 2, 4, 8, 16})
_VALID_LN_BWD_IMPLS: frozenset[str] = frozenset({"pallas", "jax"})
_TRUTHY_ENV: frozenset[str] = frozenset({"1", "true", "yes", "on"})
_FALSY_ENV: frozenset[str] = frozenset({"0", "false", "no", "off"})
_MAX_LN_NUM_STAGES: int = 8

# Calibrated from live multi-arch sweeps (Ampere / Ada / Hopper / Blackwell):
#   - Blackwell SM120 (cc=(12, 0)): (BM=32, W=8, S=1, bwd=jax) fixes a 3.73x LN bwd
#     cliff and recovers -1.2% to -1.9% e2e step time across N=192/480/640, at a cost
#     of +4.0 GiB NVML @ N=480 and +16.0 GiB NVML @ N=640 (38.3 vs 22.3 GiB). Gate auto
#     strictly to cc[0] >= 12, >= 48.0 GiB effective VRAM (protects 32-48 GB cards and
#     2-worker 96 GB cards while keeping full speed on 96 GB RTX PRO 6000), and
#     m <= FREEBINDCRAFT_CUDA_LN_JAX_BWD_MAX_M (default 768^2).
#   - Hopper SM90 (cc=(9, 0)): jax bwd yields only +0.48% to +0.63% while costing
#     +2.52 to +4.46 GiB VRAM. Keep strictly on bwd_impl='pallas' (zero extra VRAM).
_AUTO_LN_JAX_BWD_MIN_CC_MAJOR: int = 12
_AUTO_LN_JAX_BWD_MIN_VRAM_GIB: float = 48.0
_AUTO_LN_JAX_BWD_MAX_M: int = 768 * 768
_AUTO_LN_JAX_BWD_BLOCK_M: int = 32
_AUTO_LN_JAX_BWD_NUM_WARPS: int = 8

_LN_SELFTEST_SCHEMA: str = "fbc_ln_v1"

# In-process selftest cache keyed by (device_key, triton_ver, block_m, num_warps, num_stages, bwd_impl, opt_remat).
_LN_SELFTEST_CACHE: dict[tuple[object, ...], bool] = {}


class LnTuning(NamedTuple):
    """Resolved Pallas Triton LayerNorm kernel tuning knobs."""

    block_m: int      # 0 = auto (_select_block_m), else explicit power-of-2 override
    num_warps: int    # 0 = auto (_select_num_warps), else explicit power-of-2 override
    num_stages: int   # default 1
    bwd_impl: str     # "pallas" (default) or "jax"


def _get_env(
    env: Mapping[str, str] | None,
    primary: str,
    *aliases: str,
) -> tuple[str, str]:
    """Return ``(env_name, raw_value)`` checking primary env var then optional aliases."""
    environ = os.environ if env is None else env
    for name in (primary, *aliases):
        val = environ.get(name)
        if val is not None and str(val).strip() != "":
            return name, str(val).strip()
    return primary, ""


def _parse_int_knob(
    name: str,
    default: int,
    *,
    aliases: tuple[str, ...] = (),
    valid: frozenset[int] | None = None,
    lo: int = 0,
    hi: int = 128,
    env: Mapping[str, str] | None = None,
) -> int:
    used_name, raw = _get_env(env, name, *aliases)
    low = raw.lower()
    if not low or low == "auto":
        return default
    try:
        val = int(low)
    except ValueError:
        warnings.warn(f"Invalid {used_name}={raw!r}; falling back to {default}.", RuntimeWarning)
        return default
    if val == 0 and default == 0:
        return 0
    if valid is not None:
        if val not in valid:
            warnings.warn(
                f"Unsupported {used_name}={val} (valid: {sorted(valid)}); falling back to {default}.",
                RuntimeWarning,
            )
            return default
        return val
    if not (lo <= val <= hi):
        warnings.warn(
            f"Out-of-range {used_name}={val} (valid: [{lo}, {hi}]); falling back to {default}.",
            RuntimeWarning,
        )
        return default
    return val


def _parse_bool_knob(
    name: str,
    default: bool = False,
    *,
    env: Mapping[str, str] | None = None,
) -> bool:
    environ = os.environ if env is None else env
    raw = str(environ.get(name, "")).strip().lower()
    if not raw:
        return default
    if raw in _TRUTHY_ENV:
        return True
    if raw in _FALSY_ENV:
        return False
    warnings.warn(f"Invalid {name}={raw!r}; falling back to {default}.", RuntimeWarning)
    return default


def resolve_ln_opt_remat(env: Mapping[str, str] | None = None) -> bool:
    """Resolve ``FREEBINDCRAFT_CUDA_LN_OPT_REMAT`` (default False; ``1`` enables ``optimize_remat=True``)."""
    return _parse_bool_knob("FREEBINDCRAFT_CUDA_LN_OPT_REMAT", False, env=env)


def _parse_ln_jax_bwd_max_m(env: Mapping[str, str] | None = None) -> tuple[int, bool]:
    """Parse ``FREEBINDCRAFT_CUDA_LN_JAX_BWD_MAX_M`` returning ``(max_m, is_explicit)``."""
    environ = os.environ if env is None else env
    raw = str(environ.get("FREEBINDCRAFT_CUDA_LN_JAX_BWD_MAX_M", "")).strip().lower()
    if not raw or raw == "auto":
        return _AUTO_LN_JAX_BWD_MAX_M, False
    try:
        val = int(raw)
    except ValueError:
        warnings.warn(
            f"Invalid FREEBINDCRAFT_CUDA_LN_JAX_BWD_MAX_M={raw!r}; falling back to {_AUTO_LN_JAX_BWD_MAX_M}.",
            RuntimeWarning,
        )
        return _AUTO_LN_JAX_BWD_MAX_M, False
    if not (0 <= val <= MAX_I32_LN_ELEMS):
        warnings.warn(
            f"Out-of-range FREEBINDCRAFT_CUDA_LN_JAX_BWD_MAX_M={val} (valid: [0, {MAX_I32_LN_ELEMS}]); "
            f"falling back to {_AUTO_LN_JAX_BWD_MAX_M}.",
            RuntimeWarning,
        )
        return _AUTO_LN_JAX_BWD_MAX_M, False
    return val, True


def resolve_ln_jax_bwd_max_m(env: Mapping[str, str] | None = None) -> int:
    """Resolve ``FREEBINDCRAFT_CUDA_LN_JAX_BWD_MAX_M`` row-count ceiling for JAX LN backward (default ``768*768``)."""
    val, _ = _parse_ln_jax_bwd_max_m(env=env)
    return val


def _auto_ln_use_jax_bwd(
    m: int | None = None,
    *,
    is_cuda: bool | None = None,
    vram_gib: float | None = None,
    cc: tuple[int, int] | None = None,
    jax_bwd_max_m: int | None = None,
    env: Mapping[str, str] | None = None,
) -> bool:
    """Return True when auto LN tuning should pick ``bwd_impl='jax'`` (Blackwell SM120+, >=36 GiB CUDA, ``m <= max_m``).

    Hopper (SM90), Ada (SM89), Ampere (SM80/SM86), multi-worker shared cards
    whose effective per-worker VRAM drops below 36.0 GiB, and large tensors
    (``m > max_m``) stay strictly on ``bwd_impl='pallas'`` (zero extra VRAM).
    """
    max_m = resolve_ln_jax_bwd_max_m(env=env) if jax_bwd_max_m is None else int(jax_bwd_max_m)
    if max_m <= 0:
        return False
    if m is not None and int(m) > max_m:
        return False
    try:
        from . import cuda_utils

        on_cuda = cuda_utils._is_cuda_backend() if is_cuda is None else bool(is_cuda)
        if not on_cuda:
            return False
        cap = cuda_utils._cuda_compute_capability() if cc is None else cc
        if int(cap[0]) < _AUTO_LN_JAX_BWD_MIN_CC_MAJOR:
            return False
        eff_gib = (
            float(cuda_utils._effective_gpu_vram_gib())
            if vram_gib is None
            else float(vram_gib)
        )
        return math.isfinite(eff_gib) and eff_gib >= _AUTO_LN_JAX_BWD_MIN_VRAM_GIB
    except Exception:
        return False


def _resolve_ln_tuning_with_max_m(
    m: int | None,
    resolved_max_m: int,
    max_m_explicit: bool,
    *,
    is_cuda: bool | None = None,
    vram_gib: float | None = None,
    cc: tuple[int, int] | None = None,
    env: Mapping[str, str] | None = None,
) -> LnTuning:
    block_m = _parse_int_knob(
        "FREEBINDCRAFT_CUDA_LN_BLOCK_M",
        0,
        valid=_VALID_BLOCK_M_OVERRIDES,
        env=env,
    )
    num_warps = _parse_int_knob(
        "FREEBINDCRAFT_CUDA_LN_WARPS",
        0,
        aliases=("FREEBINDCRAFT_CUDA_LN_NUM_WARPS",),
        valid=_VALID_NUM_WARPS_OVERRIDES,
        env=env,
    )
    num_stages = _parse_int_knob(
        "FREEBINDCRAFT_CUDA_LN_STAGES",
        1,
        aliases=("FREEBINDCRAFT_CUDA_LN_NUM_STAGES",),
        lo=1,
        hi=_MAX_LN_NUM_STAGES,
        env=env,
    )
    environ = os.environ if env is None else env
    raw_bwd = str(environ.get("FREEBINDCRAFT_CUDA_LN_BWD_IMPL", "")).strip().lower()
    if not raw_bwd or raw_bwd == "auto":
        if _auto_ln_use_jax_bwd(
            m,
            is_cuda=is_cuda,
            vram_gib=vram_gib,
            cc=cc,
            jax_bwd_max_m=resolved_max_m,
            env=env,
        ):
            bwd_impl = "jax"
            if block_m == 0:
                block_m = _AUTO_LN_JAX_BWD_BLOCK_M
            if num_warps == 0:
                num_warps = _AUTO_LN_JAX_BWD_NUM_WARPS
        else:
            bwd_impl = "pallas"
    elif raw_bwd in _VALID_LN_BWD_IMPLS:
        bwd_impl = raw_bwd
        # Honor an explicit FREEBINDCRAFT_CUDA_LN_JAX_BWD_MAX_M cap even when BWD_IMPL=jax;
        # leave bare BWD_IMPL=jax uncapped for full-override benchmarking.
        if bwd_impl == "jax" and max_m_explicit:
            if resolved_max_m <= 0 or (m is not None and int(m) > resolved_max_m):
                bwd_impl = "pallas"
    else:
        warnings.warn(
            f"Unknown FREEBINDCRAFT_CUDA_LN_BWD_IMPL={raw_bwd!r}; falling back to 'pallas'.",
            RuntimeWarning,
        )
        bwd_impl = "pallas"
    return LnTuning(block_m=block_m, num_warps=num_warps, num_stages=num_stages, bwd_impl=bwd_impl)


def resolve_ln_tuning(
    m: int | None = None,
    *,
    is_cuda: bool | None = None,
    vram_gib: float | None = None,
    cc: tuple[int, int] | None = None,
    jax_bwd_max_m: int | None = None,
    env: Mapping[str, str] | None = None,
) -> LnTuning:
    """Resolve ``FREEBINDCRAFT_CUDA_LN_{BLOCK_M,WARPS,STAGES,BWD_IMPL,JAX_BWD_MAX_M}`` tuning knobs.

    When ``FREEBINDCRAFT_CUDA_LN_BWD_IMPL`` is unset or ``'auto'``:
      - Blackwell (``cc[0] >= 12``), high-VRAM CUDA (``_effective_gpu_vram_gib() >= 36.0``)
        with ``m <= FREEBINDCRAFT_CUDA_LN_JAX_BWD_MAX_M`` (default ``768*768``):
        ``bwd_impl='jax'`` with auto defaults ``block_m=32, num_warps=8, num_stages=1``.
      - Hopper (``sm_90``), Ada (``sm_89``), Ampere (``sm_80``/``sm_86``), lower/shared
        per-worker VRAM (``< 36 GiB``), large tensors (``m > max_m``), or non-CUDA:
        ``bwd_impl='pallas'`` with ``block_m=0, num_warps=0, num_stages=1`` (zero extra VRAM).

    Explicit ``FREEBINDCRAFT_CUDA_LN_BWD_IMPL=pallas|jax`` and
    ``FREEBINDCRAFT_CUDA_LN_{BLOCK_M,WARPS,STAGES}`` override the auto defaults.
    Setting ``FREEBINDCRAFT_CUDA_LN_JAX_BWD_MAX_M`` explicitly also caps
    ``FREEBINDCRAFT_CUDA_LN_BWD_IMPL=jax`` per tensor so large pair-channel LN backward
    routes through Pallas. ``FREEBINDCRAFT_CUDA_LN_OPT_REMAT=1`` (default ``0``) enables
    ``custom_vjp.defvjp(..., optimize_remat=True)``.
    """
    if jax_bwd_max_m is None:
        resolved_max_m, max_m_explicit = _parse_ln_jax_bwd_max_m(env=env)
    else:
        resolved_max_m, max_m_explicit = int(jax_bwd_max_m), True
    return _resolve_ln_tuning_with_max_m(
        m,
        resolved_max_m,
        max_m_explicit,
        is_cuda=is_cuda,
        vram_gib=vram_gib,
        cc=cc,
        env=env,
    )


_resolve_ln_tuning = resolve_ln_tuning


def resolve_ln_policy_signature(
    *,
    env: Mapping[str, str] | None = None,
    is_cuda: bool | None = None,
    vram_gib: float | None = None,
    cc: tuple[int, int] | None = None,
) -> tuple[object, ...]:
    """Return canonical hashable LN tuning signature for compilation/policy caches."""
    environ = os.environ if env is None else env
    resolved_max_m, max_m_explicit = _parse_ln_jax_bwd_max_m(env=environ)
    opt_remat = resolve_ln_opt_remat(env=environ)
    tuning = _resolve_ln_tuning_with_max_m(
        None,
        resolved_max_m,
        max_m_explicit,
        is_cuda=is_cuda,
        vram_gib=vram_gib,
        cc=cc,
        env=environ,
    )
    raw_bwd = str(environ.get("FREEBINDCRAFT_CUDA_LN_BWD_IMPL", "")).strip().lower()
    bwd_mode = raw_bwd if raw_bwd in _VALID_LN_BWD_IMPLS else "auto"
    return (
        tuning.block_m,
        tuning.num_warps,
        tuning.num_stages,
        tuning.bwd_impl,
        bwd_mode,
        resolved_max_m,
        max_m_explicit,
        opt_remat,
    )


def _run_outside_trace(fn, *, target_device=None):
    """Run ``fn`` at top-level JAX ``trace_ctx`` without ``jax.ensure_compile_time_eval``.

    When invoked inside an active JAX/Haiku trace (e.g., ``jax.jit`` / ``hk.transform``),
    executes ``fn`` inside a 1-worker ``ThreadPoolExecutor`` under
    ``jax.default_device(target_dev)`` where ``target_dev`` is resolved strictly via
    positive CUDA verification (never blindly assuming ``jax.devices()[0]``).
    """
    from . import cuda_utils

    target_dev = target_device
    if target_dev is None:
        default_dev = getattr(jax.config, "jax_default_device", None)
        if default_dev is not None and cuda_utils._is_positive_nvidia_cuda_device(default_dev):
            target_dev = default_dev
        else:
            target_dev = cuda_utils._target_cuda_device()

    def _invoke():
        if target_dev is not None and isinstance(target_dev, jax.Device):
            with jax.default_device(target_dev):
                return fn()
        return fn()

    try:
        from jax._src import core as jax_core

        if jax_core.trace_ctx.is_top_level():
            return _invoke()
    except Exception:
        pass

    with concurrent.futures.ThreadPoolExecutor(max_workers=1) as pool:
        return pool.submit(_invoke).result()


def resolve_interpret_mode(interpret: bool | None = None) -> bool:
    """Resolve whether ``pl.pallas_call`` should run in CPU interpret mode.

    Production calls (``interpret=None``) NEVER fall back silently to interpreter
    mode: they require a positively verified ``sm_80+`` NVIDIA CUDA execution
    device (returning ``False`` for native Triton lowering) and raise
    ``RuntimeError`` otherwise. Interpreter mode is permitted only when the caller
    passes explicit ``interpret=True`` or sets the test-only environment flag
    ``FREEBINDCRAFT_PALLAS_LN_TEST_INTERPRET=1``.
    """
    if interpret is not None:
        return bool(interpret)
    if _PALLAS_INTERPRET_OVERRIDE is not None:
        return bool(_PALLAS_INTERPRET_OVERRIDE)
    if str(os.environ.get("FREEBINDCRAFT_PALLAS_LN_TEST_INTERPRET", "")).strip().lower() in _TRUTHY_ENV:
        return True
    try:
        if jax.default_backend().lower() in ("gpu", "cuda"):
            from . import cuda_utils

            if cuda_utils._is_cuda_device_eligible_for_pallas_ln():
                return False
    except Exception:
        pass
    raise RuntimeError(
        "Pallas Triton BF16 LayerNorm requires an eligible sm_80+ NVIDIA CUDA GPU; "
        "CPU interpreter fallback is disabled in production."
    )


def _select_block_m(m: int, c: int, override_block_m: int = 0) -> tuple[int, bool]:
    """Select power-of-2 row tile BLOCK_M and whether row tail masking is needed.

    Default schedule targets <= 2048 elements per CTA (4 KB BF16 / 8 KB FP32)
    for high occupancy and 128-bit coalesced vector loads without register
    spilling on backward:
      C=64  -> target BLOCK_M=16 (1024 elems)
      C=128 -> target BLOCK_M=16 (2048 elems)
      C=256 -> target BLOCK_M=8  (2048 elems)
      C=512 -> target BLOCK_M=4  (2048 elems)
    When ``override_block_m`` is a positive power of 2, honors it directly with
    tail masking whenever ``m % override_block_m != 0``.
    """
    if override_block_m > 0:
        return override_block_m, (m % override_block_m != 0)
    target = min(16, max(1, 2048 // c))
    if m % target == 0:
        return target, False
    if m < target:
        if (m & (m - 1)) == 0:
            return m, False
        return 1 << (m - 1).bit_length(), True
    if target >= 16 and m % 8 == 0:
        return 8, False
    return target, True


def _select_num_warps(block_m: int, c: int, override_warps: int = 0) -> int:
    """Choose warp count matching tile size (or explicit power-of-2 override)."""
    if override_warps > 0:
        return override_warps
    return 2 if (block_m * c) <= 256 else 4


def _expand_batch_dim(arr: jax.Array, batched: bool, axis_size: int) -> jax.Array:
    if batched:
        return arr
    return jnp.broadcast_to(jnp.expand_dims(arr, 0), (axis_size,) + arr.shape)


def _pallas_ln_fwd_impl(
    x2d: jax.Array,
    scale: jax.Array | None,
    offset: jax.Array | None,
    *,
    eps: float,
    has_scale: bool,
    has_offset: bool,
    save_stats: bool,
    interpret: bool,
    override_block_m: int = 0,
    override_warps: int = 0,
    num_stages: int = 1,
):
    """Single-pass Pallas Triton BF16 LayerNorm forward kernel."""
    m, c = int(x2d.shape[0]), int(x2d.shape[1])
    bm, masked = _select_block_m(m, c, override_block_m=override_block_m)
    num_warps = _select_num_warps(bm, c, override_warps=override_warps)
    inv_c = np.float32(1.0 / c)
    eps32 = np.float32(eps)

    def kernel(*refs):
        idx = 0
        x_ref = refs[idx]
        idx += 1
        s_ref = None
        if has_scale:
            s_ref = refs[idx]
            idx += 1
        o_ref = None
        if has_offset:
            o_ref = refs[idx]
            idx += 1
        y_ref = refs[idx]
        idx += 1
        mean_ref = None
        rstd_ref = None
        if save_stats:
            mean_ref = refs[idx]
            rstd_ref = refs[idx + 1]

        if masked:
            pid = pl.program_id(0)
            row_start = pid * bm
            rows = row_start + jnp.arange(bm, dtype=jnp.int32)
            row_mask = rows < m
            mask2d = row_mask[:, None]
            xv = pltriton.load(
                x_ref.at[pl.ds(row_start, bm), :],
                mask=mask2d,
                other=0.0,
            ).astype(jnp.float32)
        else:
            xv = x_ref[...].astype(jnp.float32)

        # Single-pass centered variance avoids catastrophic cancellation on
        # constant or near-constant high-magnitude rows (e.g. 1024 with small deltas).
        mean = jnp.sum(xv, axis=1) * inv_c
        diff = xv - mean[:, None]
        var = jnp.sum(diff * diff, axis=1) * inv_c
        rstd = jax.lax.rsqrt(var + eps32)
        y = diff * rstd[:, None]
        if has_scale:
            y = y * s_ref[...][None, :]
        if has_offset:
            y = y + o_ref[...][None, :]

        y_bf16 = y.astype(jnp.bfloat16)
        if masked:
            pltriton.store(y_ref.at[pl.ds(row_start, bm), :], y_bf16, mask=mask2d)
            if save_stats:
                pltriton.store(mean_ref.at[pl.ds(row_start, bm)], mean, mask=row_mask)
                pltriton.store(rstd_ref.at[pl.ds(row_start, bm)], rstd, mask=row_mask)
        else:
            y_ref[...] = y_bf16
            if save_stats:
                mean_ref[...] = mean
                rstd_ref[...] = rstd

    args: list[jax.Array] = [x2d]
    in_specs: list[pl.BlockSpec] = [
        pl.BlockSpec((m, c), lambda i: (0, 0))
        if masked
        else pl.BlockSpec((bm, c), lambda i: (i, 0))
    ]
    if has_scale:
        assert scale is not None
        args.append(scale)
        in_specs.append(pl.BlockSpec((c,), lambda i: (0,)))
    if has_offset:
        assert offset is not None
        args.append(offset)
        in_specs.append(pl.BlockSpec((c,), lambda i: (0,)))

    if save_stats:
        out_shape = (
            jax.ShapeDtypeStruct((m, c), jnp.bfloat16),
            jax.ShapeDtypeStruct((m,), jnp.float32),
            jax.ShapeDtypeStruct((m,), jnp.float32),
        )
        out_specs = (
            (
                pl.BlockSpec((m, c), lambda i: (0, 0)),
                pl.BlockSpec((m,), lambda i: (0,)),
                pl.BlockSpec((m,), lambda i: (0,)),
            )
            if masked
            else (
                pl.BlockSpec((bm, c), lambda i: (i, 0)),
                pl.BlockSpec((bm,), lambda i: (i,)),
                pl.BlockSpec((bm,), lambda i: (i,)),
            )
        )
        kname = f"fbc_ln_fwd_stats_c{c}_bm{bm}"
    else:
        out_shape = jax.ShapeDtypeStruct((m, c), jnp.bfloat16)
        out_specs = (
            pl.BlockSpec((m, c), lambda i: (0, 0))
            if masked
            else pl.BlockSpec((bm, c), lambda i: (i, 0))
        )
        kname = f"fbc_ln_fwd_c{c}_bm{bm}"

    return pl.pallas_call(
        kernel,
        out_shape=out_shape,
        grid=(pl.cdiv(m, bm),),
        in_specs=in_specs,
        out_specs=out_specs,
        compiler_params=pltriton.CompilerParams(num_warps=num_warps, num_stages=num_stages),
        interpret=interpret,
        name=kname,
    )(*args)


def _jax_ln_bwd_dx_impl(
    dy2d: jax.Array,
    x2d: jax.Array,
    scale: jax.Array | None,
    mean: jax.Array,
    rstd: jax.Array,
    *,
    has_scale: bool,
) -> jax.Array:
    """Pure-JAX BF16 LayerNorm backward dx reusing saved (mean, rstd) for XLA fusion.

    Keeps the BF16-to-FP32 cast inline (no separate FP32 ``x`` buffer live alongside
    ``x_hat`` and ``dy_s``) and intentionally retains FP32 ``x_hat`` without an extra
    remat layer for exact numerical parity with ``_pallas_ln_bwd_dx_impl``.
    """
    c = int(x2d.shape[1])
    inv_c = np.float32(1.0 / c)
    x_hat = (x2d.astype(jnp.float32) - mean[:, None]) * rstd[:, None]
    dy_s = dy2d.astype(jnp.float32)
    if has_scale and scale is not None:
        dy_s = dy_s * scale[None, :]
    c1 = jnp.sum(dy_s, axis=1, keepdims=True) * inv_c
    c2 = jnp.sum(dy_s * x_hat, axis=1, keepdims=True) * inv_c
    dx = rstd[:, None] * (dy_s - c1 - x_hat * c2)
    return dx.astype(jnp.bfloat16)


def _pallas_ln_bwd_dx_impl(
    dy2d: jax.Array,
    x2d: jax.Array,
    scale: jax.Array | None,
    mean: jax.Array,
    rstd: jax.Array,
    *,
    has_scale: bool,
    interpret: bool,
    override_block_m: int = 0,
    override_warps: int = 0,
    num_stages: int = 1,
) -> jax.Array:
    """Single-pass Pallas Triton BF16 LayerNorm backward dx-only kernel."""
    m, c = int(x2d.shape[0]), int(x2d.shape[1])
    bm, masked = _select_block_m(m, c, override_block_m=override_block_m)
    num_warps = _select_num_warps(bm, c, override_warps=override_warps)
    inv_c = np.float32(1.0 / c)

    def kernel(*refs):
        idx = 0
        dy_ref = refs[idx]
        idx += 1
        x_ref = refs[idx]
        idx += 1
        s_ref = None
        if has_scale:
            s_ref = refs[idx]
            idx += 1
        mean_ref = refs[idx]
        rstd_ref = refs[idx + 1]
        dx_ref = refs[idx + 2]

        if masked:
            pid = pl.program_id(0)
            row_start = pid * bm
            rows = row_start + jnp.arange(bm, dtype=jnp.int32)
            row_mask = rows < m
            mask2d = row_mask[:, None]
            dyv = pltriton.load(
                dy_ref.at[pl.ds(row_start, bm), :],
                mask=mask2d,
                other=0.0,
            ).astype(jnp.float32)
            xv = pltriton.load(
                x_ref.at[pl.ds(row_start, bm), :],
                mask=mask2d,
                other=0.0,
            ).astype(jnp.float32)
            mv = pltriton.load(
                mean_ref.at[pl.ds(row_start, bm)],
                mask=row_mask,
                other=0.0,
            )
            rv = pltriton.load(
                rstd_ref.at[pl.ds(row_start, bm)],
                mask=row_mask,
                other=0.0,
            )
        else:
            dyv = dy_ref[...].astype(jnp.float32)
            xv = x_ref[...].astype(jnp.float32)
            mv = mean_ref[...]
            rv = rstd_ref[...]

        x_hat = (xv - mv[:, None]) * rv[:, None]
        dy_s = dyv * s_ref[...][None, :] if has_scale else dyv
        c1 = jnp.sum(dy_s, axis=1) * inv_c
        c2 = jnp.sum(dy_s * x_hat, axis=1) * inv_c
        dx = rv[:, None] * (dy_s - c1[:, None] - x_hat * c2[:, None])
        dx_bf16 = dx.astype(jnp.bfloat16)

        if masked:
            pltriton.store(dx_ref.at[pl.ds(row_start, bm), :], dx_bf16, mask=mask2d)
        else:
            dx_ref[...] = dx_bf16

    args: list[jax.Array] = [dy2d, x2d]
    in_specs: list[pl.BlockSpec] = (
        [
            pl.BlockSpec((m, c), lambda i: (0, 0)),
            pl.BlockSpec((m, c), lambda i: (0, 0)),
        ]
        if masked
        else [
            pl.BlockSpec((bm, c), lambda i: (i, 0)),
            pl.BlockSpec((bm, c), lambda i: (i, 0)),
        ]
    )
    if has_scale:
        assert scale is not None
        args.append(scale)
        in_specs.append(pl.BlockSpec((c,), lambda i: (0,)))
    args.extend([mean, rstd])
    in_specs.extend(
        [
            pl.BlockSpec((m,), lambda i: (0,)),
            pl.BlockSpec((m,), lambda i: (0,)),
        ]
        if masked
        else [
            pl.BlockSpec((bm,), lambda i: (i,)),
            pl.BlockSpec((bm,), lambda i: (i,)),
        ]
    )
    out_spec = (
        pl.BlockSpec((m, c), lambda i: (0, 0))
        if masked
        else pl.BlockSpec((bm, c), lambda i: (i, 0))
    )

    return pl.pallas_call(
        kernel,
        out_shape=jax.ShapeDtypeStruct((m, c), jnp.bfloat16),
        grid=(pl.cdiv(m, bm),),
        in_specs=in_specs,
        out_specs=out_spec,
        compiler_params=pltriton.CompilerParams(num_warps=num_warps, num_stages=num_stages),
        interpret=interpret,
        name=f"fbc_ln_bwd_dx_c{c}_bm{bm}",
    )(*args)


@functools.lru_cache(maxsize=64)
def _get_pallas_ln_op(
    eps: float,
    has_scale: bool,
    has_offset: bool,
    scale_dtype: jnp.dtype | None,
    offset_dtype: jnp.dtype | None,
    interpret: bool,
    override_block_m: int = 0,
    override_warps: int = 0,
    num_stages: int = 1,
    bwd_impl: str = "pallas",
    opt_remat: bool = False,
    jax_bwd_max_m: int = _AUTO_LN_JAX_BWD_MAX_M,
):
    """Build and cache a rank-polymorphic ``custom_vjp`` + ``custom_vmap`` Pallas LayerNorm op."""
    use_opt_remat = bool(opt_remat)
    # jax_bwd_max_m is kept in the lru_cache key alongside opt_remat so policy changes
    # never alias cached custom_vjp ops.
    _ = int(jax_bwd_max_m)

    def _can_collapse_batch(x: jax.Array, x_batched: bool, axis_size: int) -> bool:
        total_elems = int(x.size) if x_batched else int(x.size) * int(axis_size)
        return total_elems <= MAX_I32_LN_ELEMS

    def _call_fwd(x, sf, of, *, save_stats: bool):
        orig_shape = x.shape
        c = int(orig_shape[-1])
        m = math.prod(int(d) for d in orig_shape[:-1])
        x2d = x.reshape((m, c))
        if save_stats:
            y2d, mean, rstd = _pallas_ln_fwd_impl(
                x2d,
                sf,
                of,
                eps=eps,
                has_scale=has_scale,
                has_offset=has_offset,
                save_stats=True,
                interpret=interpret,
                override_block_m=override_block_m,
                override_warps=override_warps,
                num_stages=num_stages,
            )
            return y2d.reshape(orig_shape), mean.reshape(orig_shape[:-1]), rstd.reshape(orig_shape[:-1])
        y2d = _pallas_ln_fwd_impl(
            x2d,
            sf,
            of,
            eps=eps,
            has_scale=has_scale,
            has_offset=has_offset,
            save_stats=False,
            interpret=interpret,
            override_block_m=override_block_m,
            override_warps=override_warps,
            num_stages=num_stages,
        )
        return y2d.reshape(orig_shape)

    def _call_bwd_dx(dy, x, sf, mean, rstd):
        orig_shape = x.shape
        c = int(orig_shape[-1])
        m = math.prod(int(d) for d in orig_shape[:-1])
        dy2d = dy.reshape((m, c))
        x2d = x.reshape((m, c))
        mean1d = mean.reshape((m,))
        rstd1d = rstd.reshape((m,))
        if bwd_impl == "jax":
            dx2d = _jax_ln_bwd_dx_impl(dy2d, x2d, sf, mean1d, rstd1d, has_scale=has_scale)
        else:
            dx2d = _pallas_ln_bwd_dx_impl(
                dy2d.astype(jnp.bfloat16),
                x2d,
                sf,
                mean1d,
                rstd1d,
                has_scale=has_scale,
                interpret=interpret,
                override_block_m=override_block_m,
                override_warps=override_warps,
                num_stages=num_stages,
            )
        return dx2d.reshape(orig_shape)

    if has_scale and has_offset:

        @jax.custom_batching.custom_vmap
        def _fwd_prim_nostats(x, sf, of):
            return _call_fwd(x, sf, of, save_stats=False)

        @_fwd_prim_nostats.def_vmap
        def _fwd_prim_nostats_vmap(axis_size, in_batched, x, sf, of):
            x_b, s_b, o_b = in_batched
            if not (s_b or o_b) and _can_collapse_batch(x, x_b, axis_size):
                return _fwd_prim_nostats(_expand_batch_dim(x, x_b, axis_size), sf, of), True
            out = jax.vmap(
                lambda xx, ss, oo: _call_fwd(xx, ss, oo, save_stats=False),
                in_axes=tuple(0 if b else None for b in in_batched),
            )(x, sf, of)
            return out, True

        @jax.custom_batching.custom_vmap
        def _fwd_prim_stats(x, sf, of):
            return _call_fwd(x, sf, of, save_stats=True)

        @_fwd_prim_stats.def_vmap
        def _fwd_prim_stats_vmap(axis_size, in_batched, x, sf, of):
            x_b, s_b, o_b = in_batched
            if not (s_b or o_b) and _can_collapse_batch(x, x_b, axis_size):
                return _fwd_prim_stats(_expand_batch_dim(x, x_b, axis_size), sf, of), (True, True, True)
            out = jax.vmap(
                lambda xx, ss, oo: _call_fwd(xx, ss, oo, save_stats=True),
                in_axes=tuple(0 if b else None for b in in_batched),
            )(x, sf, of)
            return out, (True, True, True)

        @jax.custom_batching.custom_vmap
        def _bwd_dx_prim(dy, x, sf, mean, rstd):
            return _call_bwd_dx(dy, x, sf, mean, rstd)

        @_bwd_dx_prim.def_vmap
        def _bwd_dx_prim_vmap(axis_size, in_batched, dy, x, sf, mean, rstd):
            dy_b, x_b, s_b, m_b, r_b = in_batched
            if not s_b and _can_collapse_batch(x, x_b, axis_size):
                dx = _bwd_dx_prim(
                    _expand_batch_dim(dy, dy_b, axis_size),
                    _expand_batch_dim(x, x_b, axis_size),
                    sf,
                    _expand_batch_dim(mean, m_b, axis_size),
                    _expand_batch_dim(rstd, r_b, axis_size),
                )
                return dx, True
            out = jax.vmap(
                _call_bwd_dx,
                in_axes=tuple(0 if b else None for b in in_batched),
            )(dy, x, sf, mean, rstd)
            return out, True

        @jax.custom_vjp
        def _op(x, scale, offset):
            return _fwd_prim_nostats(x, scale.astype(jnp.float32), offset.astype(jnp.float32))

        def _fwd(x, scale, offset):
            sf = scale.astype(jnp.float32)
            of = offset.astype(jnp.float32)
            y, mean, rstd = _fwd_prim_stats(x, sf, of)
            return y, (x, sf, mean, rstd)

        def _bwd(res, dy):
            x, sf, mean, rstd = res
            dx = _bwd_dx_prim(dy, x, sf, mean, rstd)
            # Split dscale & doffset as separate pure-JAX FP32 ops so XLA DCEs
            # them completely when differentiating inputs only (e.g. AF2 grad_fn).
            c = int(x.shape[-1])
            dy_f32 = dy.reshape((-1, c)).astype(jnp.float32)
            x_hat = (x.reshape((-1, c)).astype(jnp.float32) - mean.reshape((-1, 1))) * rstd.reshape((-1, 1))
            dscale = jnp.sum(dy_f32 * x_hat, axis=0).astype(scale_dtype)
            doffset = jnp.sum(dy_f32, axis=0).astype(offset_dtype)
            return dx, dscale, doffset

        _op.defvjp(_fwd, _bwd, optimize_remat=use_opt_remat)
        return _op

    if has_scale:

        @jax.custom_batching.custom_vmap
        def _fwd_prim_nostats(x, sf):
            return _call_fwd(x, sf, None, save_stats=False)

        @_fwd_prim_nostats.def_vmap
        def _fwd_prim_nostats_vmap(axis_size, in_batched, x, sf):
            x_b, s_b = in_batched
            if not s_b and _can_collapse_batch(x, x_b, axis_size):
                return _fwd_prim_nostats(_expand_batch_dim(x, x_b, axis_size), sf), True
            out = jax.vmap(
                lambda xx, ss: _call_fwd(xx, ss, None, save_stats=False),
                in_axes=tuple(0 if b else None for b in in_batched),
            )(x, sf)
            return out, True

        @jax.custom_batching.custom_vmap
        def _fwd_prim_stats(x, sf):
            return _call_fwd(x, sf, None, save_stats=True)

        @_fwd_prim_stats.def_vmap
        def _fwd_prim_stats_vmap(axis_size, in_batched, x, sf):
            x_b, s_b = in_batched
            if not s_b and _can_collapse_batch(x, x_b, axis_size):
                return _fwd_prim_stats(_expand_batch_dim(x, x_b, axis_size), sf), (True, True, True)
            out = jax.vmap(
                lambda xx, ss: _call_fwd(xx, ss, None, save_stats=True),
                in_axes=tuple(0 if b else None for b in in_batched),
            )(x, sf)
            return out, (True, True, True)

        @jax.custom_batching.custom_vmap
        def _bwd_dx_prim(dy, x, sf, mean, rstd):
            return _call_bwd_dx(dy, x, sf, mean, rstd)

        @_bwd_dx_prim.def_vmap
        def _bwd_dx_prim_vmap(axis_size, in_batched, dy, x, sf, mean, rstd):
            dy_b, x_b, s_b, m_b, r_b = in_batched
            if not s_b and _can_collapse_batch(x, x_b, axis_size):
                dx = _bwd_dx_prim(
                    _expand_batch_dim(dy, dy_b, axis_size),
                    _expand_batch_dim(x, x_b, axis_size),
                    sf,
                    _expand_batch_dim(mean, m_b, axis_size),
                    _expand_batch_dim(rstd, r_b, axis_size),
                )
                return dx, True
            out = jax.vmap(
                _call_bwd_dx,
                in_axes=tuple(0 if b else None for b in in_batched),
            )(dy, x, sf, mean, rstd)
            return out, True

        @jax.custom_vjp
        def _op(x, scale):
            return _fwd_prim_nostats(x, scale.astype(jnp.float32))

        def _fwd(x, scale):
            sf = scale.astype(jnp.float32)
            y, mean, rstd = _fwd_prim_stats(x, sf)
            return y, (x, sf, mean, rstd)

        def _bwd(res, dy):
            x, sf, mean, rstd = res
            dx = _bwd_dx_prim(dy, x, sf, mean, rstd)
            c = int(x.shape[-1])
            dy_f32 = dy.reshape((-1, c)).astype(jnp.float32)
            x_hat = (x.reshape((-1, c)).astype(jnp.float32) - mean.reshape((-1, 1))) * rstd.reshape((-1, 1))
            dscale = jnp.sum(dy_f32 * x_hat, axis=0).astype(scale_dtype)
            return dx, dscale

        _op.defvjp(_fwd, _bwd, optimize_remat=use_opt_remat)
        return _op

    if has_offset:

        @jax.custom_batching.custom_vmap
        def _fwd_prim_nostats(x, of):
            return _call_fwd(x, None, of, save_stats=False)

        @_fwd_prim_nostats.def_vmap
        def _fwd_prim_nostats_vmap(axis_size, in_batched, x, of):
            x_b, o_b = in_batched
            if not o_b and _can_collapse_batch(x, x_b, axis_size):
                return _fwd_prim_nostats(_expand_batch_dim(x, x_b, axis_size), of), True
            out = jax.vmap(
                lambda xx, oo: _call_fwd(xx, None, oo, save_stats=False),
                in_axes=tuple(0 if b else None for b in in_batched),
            )(x, of)
            return out, True

        @jax.custom_batching.custom_vmap
        def _fwd_prim_stats(x, of):
            return _call_fwd(x, None, of, save_stats=True)

        @_fwd_prim_stats.def_vmap
        def _fwd_prim_stats_vmap(axis_size, in_batched, x, of):
            x_b, o_b = in_batched
            if not o_b and _can_collapse_batch(x, x_b, axis_size):
                return _fwd_prim_stats(_expand_batch_dim(x, x_b, axis_size), of), (True, True, True)
            out = jax.vmap(
                lambda xx, oo: _call_fwd(xx, None, oo, save_stats=True),
                in_axes=tuple(0 if b else None for b in in_batched),
            )(x, of)
            return out, (True, True, True)

        @jax.custom_batching.custom_vmap
        def _bwd_dx_prim(dy, x, mean, rstd):
            return _call_bwd_dx(dy, x, None, mean, rstd)

        @_bwd_dx_prim.def_vmap
        def _bwd_dx_prim_vmap(axis_size, in_batched, dy, x, mean, rstd):
            dy_b, x_b, m_b, r_b = in_batched
            if _can_collapse_batch(x, x_b, axis_size):
                dx = _bwd_dx_prim(
                    _expand_batch_dim(dy, dy_b, axis_size),
                    _expand_batch_dim(x, x_b, axis_size),
                    _expand_batch_dim(mean, m_b, axis_size),
                    _expand_batch_dim(rstd, r_b, axis_size),
                )
                return dx, True
            out = jax.vmap(
                lambda dd, xx, mm, rr: _call_bwd_dx(dd, xx, None, mm, rr),
                in_axes=tuple(0 if b else None for b in in_batched),
            )(dy, x, mean, rstd)
            return out, True

        @jax.custom_vjp
        def _op(x, offset):
            return _fwd_prim_nostats(x, offset.astype(jnp.float32))

        def _fwd(x, offset):
            of = offset.astype(jnp.float32)
            y, mean, rstd = _fwd_prim_stats(x, of)
            return y, (x, mean, rstd)

        def _bwd(res, dy):
            x, mean, rstd = res
            dx = _bwd_dx_prim(dy, x, mean, rstd)
            c = int(x.shape[-1])
            doffset = jnp.sum(dy.reshape((-1, c)).astype(jnp.float32), axis=0).astype(offset_dtype)
            return dx, doffset

        _op.defvjp(_fwd, _bwd, optimize_remat=use_opt_remat)
        return _op

    @jax.custom_batching.custom_vmap
    def _fwd_prim_nostats(x):
        return _call_fwd(x, None, None, save_stats=False)

    @_fwd_prim_nostats.def_vmap
    def _fwd_prim_nostats_vmap(axis_size, in_batched, x):
        (x_b,) = in_batched
        if _can_collapse_batch(x, x_b, axis_size):
            return _fwd_prim_nostats(_expand_batch_dim(x, x_b, axis_size)), True
        out = jax.vmap(
            lambda xx: _call_fwd(xx, None, None, save_stats=False),
            in_axes=0 if x_b else None,
        )(x)
        return out, True

    @jax.custom_batching.custom_vmap
    def _fwd_prim_stats(x):
        return _call_fwd(x, None, None, save_stats=True)

    @_fwd_prim_stats.def_vmap
    def _fwd_prim_stats_vmap(axis_size, in_batched, x):
        (x_b,) = in_batched
        if _can_collapse_batch(x, x_b, axis_size):
            return _fwd_prim_stats(_expand_batch_dim(x, x_b, axis_size)), (True, True, True)
        out = jax.vmap(
            lambda xx: _call_fwd(xx, None, None, save_stats=True),
            in_axes=0 if x_b else None,
        )(x)
        return out, (True, True, True)

    @jax.custom_batching.custom_vmap
    def _bwd_dx_prim(dy, x, mean, rstd):
        return _call_bwd_dx(dy, x, None, mean, rstd)

    @_bwd_dx_prim.def_vmap
    def _bwd_dx_prim_vmap(axis_size, in_batched, dy, x, mean, rstd):
        dy_b, x_b, m_b, r_b = in_batched
        if _can_collapse_batch(x, x_b, axis_size):
            dx = _bwd_dx_prim(
                _expand_batch_dim(dy, dy_b, axis_size),
                _expand_batch_dim(x, x_b, axis_size),
                _expand_batch_dim(mean, m_b, axis_size),
                _expand_batch_dim(rstd, r_b, axis_size),
            )
            return dx, True
        out = jax.vmap(
            lambda dd, xx, mm, rr: _call_bwd_dx(dd, xx, None, mm, rr),
            in_axes=tuple(0 if b else None for b in in_batched),
        )(dy, x, mean, rstd)
        return out, True

    @jax.custom_vjp
    def _op(x):
        return _fwd_prim_nostats(x)

    def _fwd(x):
        y, mean, rstd = _fwd_prim_stats(x)
        return y, (x, mean, rstd)

    def _bwd(res, dy):
        x, mean, rstd = res
        dx = _bwd_dx_prim(dy, x, mean, rstd)
        return (dx,)

    _op.defvjp(_fwd, _bwd, optimize_remat=use_opt_remat)
    return _op


def pallas_layernorm_bf16(
    x: jax.Array,
    scale: jax.Array | None = None,
    offset: jax.Array | None = None,
    *,
    eps: float = 1e-5,
    interpret: bool | None = None,
) -> jax.Array:
    """Apply fused single-pass Pallas Triton BF16 LayerNorm along the last axis."""
    x = jnp.asarray(x)
    if x.dtype != jnp.bfloat16:
        raise TypeError(f"pallas_layernorm_bf16 requires bfloat16 input, got {x.dtype}")
    if x.ndim < 2:
        raise ValueError(f"pallas_layernorm_bf16 requires rank >= 2, got shape {x.shape}")
    eps_f = float(eps)
    if not math.isfinite(eps_f) or eps_f <= 0.0:
        raise ValueError(f"pallas_layernorm_bf16 requires finite positive eps, got {eps!r}")
    orig_shape = x.shape
    c = int(orig_shape[-1])
    if c not in SUPPORTED_LN_WIDTHS:
        raise ValueError(f"Unsupported channel width {c}; expected one of {SUPPORTED_LN_WIDTHS}")
    allowed_affine_dtypes = (jnp.float32, jnp.bfloat16, jnp.float16)
    has_scale = scale is not None
    has_offset = offset is not None
    if has_scale:
        scale = jnp.asarray(scale)
        if scale.shape != (c,):
            raise ValueError(f"Expected scale shape ({c},), got {scale.shape}")
        if scale.dtype not in allowed_affine_dtypes:
            raise TypeError(f"Unsupported scale dtype {scale.dtype}; expected fp32/bf16/fp16")
    if has_offset:
        offset = jnp.asarray(offset)
        if offset.shape != (c,):
            raise ValueError(f"Expected offset shape ({c},), got {offset.shape}")
        if offset.dtype not in allowed_affine_dtypes:
            raise TypeError(f"Unsupported offset dtype {offset.dtype}; expected fp32/bf16/fp16")
    m = math.prod(int(d) for d in orig_shape[:-1])
    if m == 0:
        return x.astype(jnp.bfloat16)
    if m * c > MAX_I32_LN_ELEMS:
        raise ValueError(f"Input element count {m * c} exceeds int32 ceiling {MAX_I32_LN_ELEMS}")
    x2d = x.reshape((m, c))
    use_interpret = resolve_interpret_mode(interpret)
    resolved_max_m, max_m_explicit = _parse_ln_jax_bwd_max_m()
    opt_remat = resolve_ln_opt_remat()
    tuning = _resolve_ln_tuning_with_max_m(m, resolved_max_m, max_m_explicit)
    op = _get_pallas_ln_op(
        eps_f,
        has_scale,
        has_offset,
        jnp.dtype(scale.dtype) if has_scale else None,
        jnp.dtype(offset.dtype) if has_offset else None,
        use_interpret,
        tuning.block_m,
        tuning.num_warps,
        tuning.num_stages,
        tuning.bwd_impl,
        opt_remat,
        resolved_max_m,
    )
    if has_scale and has_offset:
        y2d = op(x2d, scale, offset)
    elif has_scale:
        y2d = op(x2d, scale)
    elif has_offset:
        y2d = op(x2d, offset)
    else:
        y2d = op(x2d)
    return y2d.reshape(orig_shape)


def _reference_ln_bf16(
    x: jax.Array,
    scale: jax.Array,
    offset: jax.Array,
    *,
    eps: float = 1e-5,
) -> jax.Array:
    xf = x.astype(jnp.float32)
    mean = jnp.mean(xf, axis=-1, keepdims=True)
    diff = xf - mean
    var = jnp.mean(diff * diff, axis=-1, keepdims=True)
    y = diff * jax.lax.rsqrt(var + np.float32(eps)) * scale.astype(jnp.float32) + offset.astype(jnp.float32)
    return y.astype(jnp.bfloat16)


def _run_cuda_pallas_ln_selftest(tuning: LnTuning, opt_remat: bool) -> tuple[bool, str]:
    """Run CUDA fwd + bwd(x, scale, offset) + odd-row + vmap isolation selftest for Pallas LN."""
    from . import cuda_utils

    rng = np.random.default_rng(23)
    for m, c in ((128, 128), (17, 128)):
        x_np = (rng.standard_normal((m, c)) * 1.2 + 0.3).astype(np.float32)
        s_np = (1.0 + rng.standard_normal((c,)) * 0.2).astype(np.float32)
        o_np = (rng.standard_normal((c,)) * 0.1).astype(np.float32)
        cot_np = (rng.standard_normal((m, c)) * 0.5).astype(np.float32)

        x = jnp.asarray(x_np, dtype=jnp.bfloat16)
        s = jnp.asarray(s_np, dtype=jnp.float32)
        o = jnp.asarray(o_np, dtype=jnp.float32)
        cot = jnp.asarray(cot_np, dtype=jnp.float32)

        op = _get_pallas_ln_op(
            1e-5,
            True,
            True,
            jnp.dtype(jnp.float32),
            jnp.dtype(jnp.float32),
            False,
            tuning.block_m,
            tuning.num_warps,
            tuning.num_stages,
            tuning.bwd_impl,
            opt_remat,
            _AUTO_LN_JAX_BWD_MAX_M,
        )

        # 1. Forward-only (save_stats=False) parity.
        y_got = jax.jit(op)(x, s, o)
        y_ref = jax.jit(_reference_ln_bf16)(x, s, o)
        if not bool(jnp.all(jnp.isfinite(y_got))):
            return False, f"m={m} fwd non-finite"
        y_cos = cuda_utils._cos_sim(np.asarray(y_got, np.float32), np.asarray(y_ref, np.float32))
        if y_cos < 0.999:
            return False, f"m={m} fwd cos_sim too low: {y_cos:.6f}"

        # 2. Differentiable value_and_grad parity (dx, dscale, doffset).
        def _loss_got(a, sc, of):
            return jnp.sum(op(a, sc, of).astype(jnp.float32) * cot)

        def _loss_ref(a, sc, of):
            return jnp.sum(_reference_ln_bf16(a, sc, of).astype(jnp.float32) * cot)

        val_g, grads_g = jax.jit(jax.value_and_grad(_loss_got, argnums=(0, 1, 2)))(x, s, o)
        val_r, grads_r = jax.jit(jax.value_and_grad(_loss_ref, argnums=(0, 1, 2)))(x, s, o)
        if not np.isfinite(float(val_g)):
            return False, f"m={m} loss non-finite: {val_g}"
        for name, gg, gr in zip(("dx", "dscale", "doffset"), grads_g, grads_r):
            gg_np = np.asarray(gg, dtype=np.float32)
            gr_np = np.asarray(gr, dtype=np.float32)
            if not np.all(np.isfinite(gg_np)):
                return False, f"m={m} {name} non-finite"
            c_sim = cuda_utils._cos_sim(gg_np, gr_np)
            if c_sim < 0.999:
                return False, f"m={m} {name} cos_sim too low: {c_sim:.6f}"

        # 3. vmap 2-lane isolation check.
        if m == 128:
            xv = jnp.stack([x, x * jnp.bfloat16(-1.5) + jnp.bfloat16(0.25)], axis=0)
            yv_got = jax.jit(jax.vmap(lambda a: op(a, s, o)))(xv)
            diff_lane0 = float(jnp.max(jnp.abs(yv_got[0].astype(jnp.float32) - y_got.astype(jnp.float32))))
            if diff_lane0 > 1e-2:
                return False, f"vmap lane-0 leak: max_abs={diff_lane0:.4e}"
    return True, ""


def cuda_pallas_ln_selftest_ok(*, device=None) -> bool:
    """Return True if Pallas Triton CUDA LayerNorm passes trace-safe cached runtime selftest."""
    from . import cuda_utils

    if cuda_utils._env_disabled("FREEBINDCRAFT_CUDA_FAST_KERNELS") or cuda_utils._env_disabled("FREEBINDCRAFT_CUDA_FUSED_LN"):
        return False
    if not cuda_utils._is_cuda_device_eligible_for_pallas_ln(device=device):
        return False
    cuda_utils._ensure_writable_triton_cache_dir()
    tuning = resolve_ln_tuning(m=128)
    opt_remat = resolve_ln_opt_remat()
    dev_key = cuda_utils._active_cuda_device_key(device=device)
    triton_ver = cuda_utils._pkg_version("triton") or "jax_bundled"
    cache_key = (
        dev_key,
        triton_ver,
        tuning.block_m,
        tuning.num_warps,
        tuning.num_stages,
        tuning.bwd_impl,
        opt_remat,
    )
    if cache_key in _LN_SELFTEST_CACHE:
        return _LN_SELFTEST_CACHE[cache_key]
    try:
        cuda_utils._preload_nvidia_pip_libs()
        fp = cuda_utils._selftest_fingerprint(
            "pallas_layernorm",
            False,
            extra={
                "ln_schema": _LN_SELFTEST_SCHEMA,
                "triton": triton_ver,
                "block_m": tuning.block_m,
                "num_warps": tuning.num_warps,
                "num_stages": tuning.num_stages,
                "bwd_impl": tuning.bwd_impl,
                "opt_remat": opt_remat,
            },
        )
        if cuda_utils._read_cached_selftest(fp) is True:
            _LN_SELFTEST_CACHE[cache_key] = True
            return True
        ok, diag = _run_outside_trace(
            lambda: _run_cuda_pallas_ln_selftest(tuning, opt_remat),
            target_device=device,
        )
        if ok:
            cuda_utils._write_cached_selftest(fp, True)
            _LN_SELFTEST_CACHE[cache_key] = True
            return True
        warnings.warn(
            f"Pallas Triton CUDA LayerNorm self-test failed ({diag}); falling back to stock XLA.",
            RuntimeWarning,
        )
    except Exception as exc:
        warnings.warn(
            f"Pallas Triton CUDA LayerNorm unavailable ({exc!r}); falling back to stock XLA.",
            RuntimeWarning,
        )
    _LN_SELFTEST_CACHE[cache_key] = False
    return False
