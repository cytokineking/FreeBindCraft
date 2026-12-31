# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Accelerated CUDA kernels and preparation helpers for JAX CUDA / ColabDesign.

On NVIDIA GPUs (Ampere+ / Ada / Hopper / Blackwell), stock ColabDesign:
  1. Materializes O(N^3) [N, H, N, N] TriangleAttention score matrices in VRAM.
  2. Mutates the shared model config to `subbatch_size = 4` whenever
     `sum(lengths) > 384`, which (because RunModel holds `cfg` by reference and
     traces lazily) chunks both `fn` and `grad_fn` into 100+ scan iterations.
  3. Runs 4 separate Q/K/V/Gate projections in Attention and separate projection/
     gate/einsum stages in TriangleMultiplication.
  4. Expands shallow-MSA OuterProductMean into an O(N^2 * C_o^2) intermediate.

This module wires:
  - Tier 1 Flash Triangle Attention via NVIDIA cuEquivariance (`cuequivariance-jax`
    + `cuequivariance-ops-jax-cu12`), preloading an explicit list of pip NVIDIA
    shared libraries with `RTLD_GLOBAL` so Conda activation's LD_LIBRARY_PATH
    isolation stays intact, with automatic Tier 2 fallback to JAX/cuDNN
    FlashAttention (`jax.nn.dot_product_attention(..., implementation='cudnn')`,
    padded cleanly on odd sequence lengths).
  - Fused QKVG input GEMM + flat 2D output GEMM in `modules.Attention`.
  - Pure-JAX/cuBLAS PG4 fused `TriangleMultiplication` (both multimer fused and
    monomer unfused parameter layouts, zero Triton dependency).
  - Exact shallow-MSA bilinear `OuterProductMean` (1 <= N_seq <= 8).
  - VRAM-gated unchunked preparation (`subbatch_size = None` up to 512–1024
    depending on GPU VRAM budget) and flash-compatible cliff chunks
    (`subbatch_size in {32, 64, 128}` with remainder-shard `cueq_tri_attn`
    support) strictly when true O(N^2) `cueq_tri_attn` is active (keeping stock
    `384` / `subbatch_size = 4` under FP32 or O(N^3)-bias `cudnn_tri_attn`).
  - Persistent, ABI-namespaced, `filelock`-bounded XLA disk compilation cache
    (`enable_cuda_compilation_cache()`, decoupled from `--no-fast-kernels`, with
    lowered compile-time/size thresholds on non-Metal backends).

Set `FREEBINDCRAFT_CUDA_FAST_KERNELS=0` (or pass `--no-fast-kernels`) to disable
all accelerated CUDA kernel patches and restore stock ColabDesign ops. Note that
neither cuEquivariance backward (which uses GPU `atomicAdd`) nor stock CUDA XLA
is bitwise deterministic across runs.
"""
from __future__ import annotations

from collections.abc import Mapping
import contextlib
import contextvars
import copy
import ctypes
import glob
import hashlib
import importlib.metadata
import importlib.util
import json
import math
import os
import re
import site
import subprocess
import sys
import sysconfig
import tempfile
import threading
import warnings

import jax
import jax.numpy as jnp
import numpy as np

_NVIDIA_LIBS_PRELOADED = False
_MIXED_CUDA_WARNED = False
_CUEQ_SELFTEST_OK: bool | None = None
_CUDNN_SELFTEST_OK: bool | None = None
_CUDA_ACTIVE_FLASH_BACKEND: str | None = None
_O2_CUDA_FLASH_BACKENDS: frozenset[str] = frozenset({"cueq_tri_attn", "ariax_formers"})
_CUDA_UNCHUNKED_MAX_LEN: int = 384
_CUDA_VAL_UNCHUNKED_MAX_LEN: int | None = None
_CUDA_GRAD_UNCHUNKED_EXPLICIT: bool = False
_CUDA_VAL_UNCHUNKED_EXPLICIT: bool = False
_SELFTEST_SCHEMA_VERSION = "v4"
_DEFAULT_XLA_CACHE_MAX_BYTES = 4 * 1024 ** 3  # 4 GiB bounded LRU (engages filelock)

_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})

_CTX_IN_TRIANGLE_ATTENTION: contextvars.ContextVar[bool] = contextvars.ContextVar(
    "_fbc_cuda_in_triangle_attention", default=False,
)
_CTX_CUDA_PALLAS_LN_VAL_ACTIVE: contextvars.ContextVar[bool] = contextvars.ContextVar(
    "_fbc_cuda_pallas_ln_val_active", default=False,
)


@contextlib.contextmanager
def cuda_layernorm_val_context(active: bool = True):
    """Explicitly mark a validation-only, ``backprop=False`` trace/call eligible for Pallas LN."""
    tok = _CTX_CUDA_PALLAS_LN_VAL_ACTIVE.set(bool(active))
    try:
        yield
    finally:
        _CTX_CUDA_PALLAS_LN_VAL_ACTIVE.reset(tok)

# Explicit dependency-ordered soname patterns (never globbing libnvblas or .alt variants)
_EXPLICIT_NVIDIA_PRELOADS_BY_MAJOR: dict[int, tuple[tuple[tuple[str, ...], tuple[str, ...]], ...]] = {
    13: (
        (("cu13", "nvjitlink"), ("libnvJitLink.so.13",)),
        (("cu13", "cuda_nvrtc"), ("libnvrtc-builtins.so.*", "libnvrtc.so.13")),
        (("cu13", "cuda_runtime"), ("libcudart.so.13",)),
        (("cu13", "cublas"), ("libcublasLt.so.13", "libcublas.so.13")),
    ),
    12: (
        (("nvjitlink",), ("libnvJitLink.so.12",)),
        (("cuda_nvrtc",), ("libnvrtc-builtins.so.*", "libnvrtc.so.12")),
        (("cuda_runtime",), ("libcudart.so.12",)),
        (("cublas",), ("libcublasLt.so.12", "libcublas.so.12")),
    ),
}
# Backwards-compatible CUDA 12 preload table
_EXPLICIT_NVIDIA_PRELOADS = tuple(
    (subdirs[0], patterns) for subdirs, patterns in _EXPLICIT_NVIDIA_PRELOADS_BY_MAJOR[12]
)

_CUDA_MAJOR_PROBE_PKGS: dict[int, tuple[str, ...]] = {
    13: (
        "jax-cuda13-plugin",
        "cuequivariance-ops-jax-cu13",
        "cuequivariance-ops-cu13",
        "nvidia-cuda-nvrtc-cu13",
        "nvidia-cudnn-cu13",
        "nvidia-cublas-cu13",
        "nvidia-cuda-runtime-cu13",
    ),
    12: (
        "jax-cuda12-plugin",
        "cuequivariance-ops-jax-cu12",
        "cuequivariance-ops-cu12",
        "nvidia-cuda-nvrtc-cu12",
        "nvidia-cudnn-cu12",
        "nvidia-cublas-cu12",
        "nvidia-cuda-runtime-cu12",
    ),
}


def _env_disabled(name: str) -> bool:
    return os.environ.get(name, "1").strip().lower() in _FALSE_VALUES


def _persistent_caches_disabled(*, check_selftest_env: bool = False) -> bool:
    """Return True when persistent JAX/FreeBindCraft disk caches are disabled."""
    if _env_disabled("JAX_ENABLE_COMPILATION_CACHE"):
        return True
    if _env_disabled("FREEBINDCRAFT_CUDA_COMPILATION_CACHE"):
        return True
    if check_selftest_env and _env_disabled("FREEBINDCRAFT_CUDA_SELFTEST_CACHE"):
        return True
    if getattr(jax.config, "jax_enable_compilation_cache", True) is False:
        return True
    return False


def _is_cuda_backend() -> bool:
    """Return True when JAX's active default backend positively identifies an NVIDIA CUDA GPU.

    Fails closed on unknown or empty device kinds (e.g. generic non-CUDA GPUs).
    """
    try:
        backend = jax.default_backend().lower()
    except Exception:
        return False
    if backend not in ("gpu", "cuda"):
        return False
    try:
        devices = jax.devices()
    except Exception:
        return False
    non_nvidia = ("metal", "amd", "radeon", "instinct", "rocm", "gfx", "apple", "intel", "arc")
    nvidia_markers = (
        "nvidia", "cuda", "geforce", "rtx", "tesla", "quadro", "titan",
        "a100", "h100", "h200", "b100", "b200", "gb200", "gh200",
        "l40", "l4", "v100", "t4", "a10", "a30", "a40", "a6000",
    )
    for d in devices:
        platform = str(getattr(d, "platform", "") or "").lower()
        if platform not in ("gpu", "cuda"):
            continue
        kind = str(getattr(d, "device_kind", "") or "").lower()
        if any(m in kind for m in non_nvidia):
            continue
        client_ver = str(getattr(getattr(d, "client", None), "platform_version", "") or "").lower()
        if any(m in client_ver for m in ("rocm", "hip", "metal")):
            continue
        has_cc = getattr(d, "compute_capability", None) is not None
        if (
            platform == "cuda"
            or has_cc
            or any(m in kind for m in nvidia_markers)
            or "cuda" in client_ver
        ):
            return True
    return False


def _parse_device_compute_capability(device) -> tuple[int, int]:
    """Return ``(major, minor)`` CUDA compute capability for ``device``, or ``(0, 0)`` if unknown."""
    try:
        raw = getattr(device, "compute_capability", None)
        if raw is None:
            return (0, 0)
        if isinstance(raw, tuple) and len(raw) >= 2:
            return (int(raw[0]), int(raw[1]))
        parts = str(raw).strip().split(".")
        if len(parts) >= 2:
            return (int(parts[0]), int(parts[1]))
    except Exception:
        pass
    return (0, 0)


def _is_positive_nvidia_cuda_device(device) -> bool:
    """Return True iff ``device`` positively identifies an NVIDIA CUDA GPU."""
    if device is None:
        return False
    platform = str(getattr(device, "platform", "") or "").lower()
    if platform not in ("gpu", "cuda"):
        return False
    non_nvidia = ("metal", "amd", "radeon", "instinct", "rocm", "gfx", "apple", "intel", "arc")
    nvidia_markers = (
        "nvidia", "cuda", "geforce", "rtx", "tesla", "quadro", "titan",
        "a100", "h100", "h200", "b100", "b200", "gb200", "gh200",
        "l40", "l4", "v100", "t4", "a10", "a30", "a40", "a6000",
    )
    kind = str(getattr(device, "device_kind", "") or "").lower()
    if any(m in kind for m in non_nvidia):
        return False
    client_ver = str(getattr(getattr(device, "client", None), "platform_version", "") or "").lower()
    if any(m in client_ver for m in ("rocm", "hip", "metal")):
        return False
    has_cc = getattr(device, "compute_capability", None) is not None
    return (
        platform == "cuda"
        or has_cc
        or any(m in kind for m in nvidia_markers)
        or "cuda" in client_ver
    )


def _target_cuda_device():
    """Return the active positively verified NVIDIA CUDA device, respecting ``jax_default_device``."""
    try:
        default_dev = getattr(jax.config, "jax_default_device", None)
        if default_dev is not None and _is_positive_nvidia_cuda_device(default_dev):
            return default_dev
    except Exception:
        pass
    if not _is_cuda_backend():
        return None
    for query in ("cuda", "gpu", None):
        try:
            devs = jax.devices() if query is None else jax.devices(query)
        except Exception:
            continue
        for dev in devs or ():
            if _is_positive_nvidia_cuda_device(dev):
                return dev
    return None


def _active_cuda_device_key(device=None) -> str:
    """Return stable identifier for the active CUDA device (used to key selftest caches)."""
    try:
        dev = device if device is not None else _target_cuda_device()
        if dev is None:
            return "cuda:none"
        return f"{getattr(dev, 'device_kind', 'cuda')}:{getattr(dev, 'id', 0)}"
    except Exception:
        return "cuda:none"


def _is_cuda_device_eligible_for_pallas_ln(device=None) -> bool:
    """Return True iff the actual executing CUDA device is a verified ``sm_80+`` NVIDIA GPU."""
    if not _is_cuda_backend():
        return False
    target_dev = device if device is not None else _target_cuda_device()
    if not _is_positive_nvidia_cuda_device(target_dev):
        return False
    cc = _parse_device_compute_capability(target_dev)
    return cc >= (8, 0)


def _cuda_compute_capability() -> tuple[int, int]:
    """Return (major, minor) CUDA compute capability of the active CUDA device, or (0, 0) if unknown."""
    if not _is_cuda_backend():
        return (0, 0)
    try:
        target_dev = _target_cuda_device()
        if target_dev is None:
            return (0, 0)
        return _parse_device_compute_capability(target_dev)
    except Exception:
        pass
    return (0, 0)


def _pkg_version(pkg: str) -> str | None:
    try:
        return importlib.metadata.version(pkg)
    except Exception:
        return None


def installed_cuda_major() -> int | None:
    """Detect the active/installed CUDA major (12 or 13), preferring loaded JAX plugins.

    Emits a single ``RuntimeWarning`` if mixed CUDA 12 and CUDA 13 JAX/NVIDIA/cuEquivariance
    package metadata are both detected in the environment.
    """
    global _MIXED_CUDA_WARNED
    has_jax_13 = bool(_pkg_version("jax-cuda13-plugin"))
    has_jax_12 = bool(_pkg_version("jax-cuda12-plugin"))
    has_13 = has_jax_13 or any(_pkg_version(p) for p in _CUDA_MAJOR_PROBE_PKGS[13][1:])
    has_12 = has_jax_12 or any(_pkg_version(p) for p in _CUDA_MAJOR_PROBE_PKGS[12][1:])
    if has_13 and has_12 and not _MIXED_CUDA_WARNED:
        _MIXED_CUDA_WARNED = True
        warnings.warn(
            "Both CUDA 12 (cu12) and CUDA 13 (cu13) JAX/NVIDIA/cuEquivariance package metadata "
            "are present in this environment; reinstall into a clean venv or uninstall the unused "
            "CUDA extra to avoid shared-library mismatches.",
            RuntimeWarning,
        )
    if "jax_plugins.xla_cuda12" in sys.modules and "jax_plugins.xla_cuda13" not in sys.modules:
        return 12
    if "jax_plugins.xla_cuda13" in sys.modules and "jax_plugins.xla_cuda12" not in sys.modules:
        return 13
    if has_jax_12 and not has_jax_13:
        return 12
    if has_jax_13 and not has_jax_12:
        return 13
    if has_13:
        return 13
    if has_12:
        return 12
    return None


def installed_cueq_ops_jax_version() -> tuple[str, str]:
    """Return ``(package_tag, version)`` matching the active CUDA major when available."""
    preferred = installed_cuda_major()
    order = (preferred, 13 if preferred == 12 else 12) if preferred in (12, 13) else (13, 12)
    for major in order:
        ver = _pkg_version(f"cuequivariance-ops-jax-cu{major}")
        if ver:
            return f"cu{major}", ver
    return "none", "none"


def _nvidia_driver_version() -> str | None:
    try:
        with open("/proc/driver/nvidia/version", "r", encoding="utf-8") as fh:
            text = fh.read()
        m = re.search(r"Kernel Module\s+(\d+(?:\.\d+)+)", text)
        if m:
            return m.group(1)
    except OSError:
        pass
    try:
        out = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=driver_version", "--format=csv,noheader"],
            text=True,
            timeout=5,
            stderr=subprocess.DEVNULL,
        ).strip()
        return out.splitlines()[0].strip() if out else None
    except Exception:
        return None


def _parse_valid_xla_mem_fraction() -> float | None:
    """Parse XLA_*_MEM_FRACTION strictly in (0.0, 1.0], rejecting NaN/Inf/invalid values."""
    frac_raw = (
        os.environ.get("XLA_PYTHON_CLIENT_MEM_FRACTION")
        or os.environ.get("XLA_CLIENT_MEM_FRACTION")
        or ""
    ).strip()
    if not frac_raw:
        return None
    try:
        frac = float(frac_raw)
    except ValueError:
        return None
    if not math.isfinite(frac) or not (0.0 < frac <= 1.0):
        return None
    return frac


def _effective_gpu_vram_gib() -> float:
    """Estimate effective per-worker VRAM budget in allocator-capped GiB for device 0 (0.0 if unknown)."""
    total_gib = 0.0
    free_gib: float | None = None
    self_held_bytes = 0
    dev_ordinal = 0
    from_jax_limit = False
    if _is_cuda_backend():
        try:
            dev0 = jax.devices()[0]
            raw_ord = getattr(dev0, "local_hardware_id", None)
            if isinstance(raw_ord, int) and raw_ord >= 0:
                dev_ordinal = raw_ord
            stats = dev0.memory_stats() or {}
            b_lim = stats.get("bytes_limit")
            if b_lim and int(b_lim) > 0:
                total_gib = float(b_lim) / (1024.0 ** 3)
                from_jax_limit = True
            else:
                self_held_bytes = max(
                    int(stats.get("bytes_in_use") or 0),
                    int(stats.get("pool_bytes") or 0),
                )
        except Exception:
            pass
    if total_gib <= 0.0:
        cmd = ["nvidia-smi", "--query-gpu=memory.total,memory.free", "--format=csv,noheader,nounits"]
        cvd = os.environ.get("CUDA_VISIBLE_DEVICES", "").strip()
        if cvd:
            first_dev = cvd.split(",", 1)[0].strip()
            if first_dev and first_dev != "-1":
                cmd.extend(["-i", first_dev])
        try:
            out = subprocess.check_output(
                cmd,
                text=True,
                timeout=5,
                stderr=subprocess.DEVNULL,
            ).strip()
            if out:
                first_line = out.splitlines()[0].strip()
                parts = [p.strip() for p in first_line.split(",") if p.strip()]
                if parts:
                    parsed_total = float(parts[0]) / 1024.0
                    if math.isfinite(parsed_total) and parsed_total > 0.0:
                        total_gib = parsed_total
                if len(parts) >= 2:
                    parsed_free = float(parts[1]) / 1024.0
                    if math.isfinite(parsed_free) and parsed_free >= 0.0:
                        free_gib = parsed_free
        except Exception:
            total_gib = 0.0
    if not math.isfinite(total_gib) or total_gib <= 0.0:
        return 0.0

    # JAX's bytes_limit already reflects XLA_PYTHON_CLIENT_MEM_FRACTION; avoid double-discounting.
    # Strictly validate the fraction before treating it as authoritative (reject NaN/Inf/<=0/>1).
    frac = _parse_valid_xla_mem_fraction()
    if not from_jax_limit:
        if frac is not None:
            effective_gib = total_gib * frac
        else:
            alloc_kind = os.environ.get("XLA_PYTHON_CLIENT_ALLOCATOR", "").strip().lower()
            prealloc_off = _env_disabled("XLA_PYTHON_CLIENT_PREALLOCATE")
            if alloc_kind != "platform" and not prealloc_off:
                effective_gib = total_gib * 0.75
            else:
                effective_gib = total_gib
        if free_gib is not None:
            from . import ariax_formers_bridge, cuda_mempool

            adjusted_free_gib = free_gib
            reclaimable_pool_bytes = self_held_bytes
            if cuda_mempool.is_cuda_async_allocator_active():
                reserved_bytes = cuda_mempool.cuda_default_mempool_reserved_bytes(
                    device_ordinal=dev_ordinal
                )
                reclaimable_pool_bytes = max(reclaimable_pool_bytes, int(reserved_bytes or 0))
            vmm_mapped_bytes = 0
            if ariax_formers_bridge.is_cuda_ariax_active():
                vmm_mapped_bytes = cuda_mempool.ariax_external_tape_mapped_bytes(
                    device_ordinal=dev_ordinal
                )
            reclaimable_bytes = max(0, int(reclaimable_pool_bytes or 0)) + max(
                0, int(vmm_mapped_bytes or 0)
            )
            if reclaimable_bytes > 0:
                adjusted_free_gib = min(
                    total_gib,
                    free_gib + (float(reclaimable_bytes) / (1024.0 ** 3)),
                )
            effective_gib = min(effective_gib, adjusted_free_gib)
    else:
        effective_gib = total_gib

    # When no valid explicit per-worker fraction was set, divide by same-card co-tenants.
    if frac is None:
        co_raw = (
            os.environ.get("BINDCRAFT_GPU_CO_TENANTS")
            or os.environ.get("BINDCRAFT_WORKERS_PER_GPU")
            or ""
        ).strip()
        if co_raw.isdigit() and int(co_raw) > 1:
            effective_gib = effective_gib / float(int(co_raw))
    return max(0.0, effective_gib)


def _recommended_unchunked_max_len(effective_vram_gib: float, *, validation_only: bool = False) -> int:
    """Choose conservative unchunked length cap for O(N^2) cueq_tri_attn by allocator-capped GiB.

    Delegates through ``functions/cuda_policy.py`` to the canonical pure-stdlib tier
    table in ``functions/contracts.py`` so the multi-worker coordinator and CUDA
    worker runtime always agree identically.
    """
    from .cuda_policy import recommended_unchunked_max_len
    return recommended_unchunked_max_len(effective_vram_gib, validation_only=validation_only)


def _recommended_flash_chunk_size(total_len: int, effective_vram_gib: float, *, validation_only: bool = False) -> int:
    """Choose flash-compatible subbatch chunk size in {32, 64, 128} when N > effective_cap.

    Delegates through ``functions/cuda_policy.py`` to ``functions/contracts.py``.
    """
    from .cuda_policy import recommended_flash_chunk_size
    return recommended_flash_chunk_size(total_len, effective_vram_gib, validation_only=validation_only)


def _select_cuda_flash_chunk_size(
    total_len: int,
    effective_vram_gib: float | None = None,
    *,
    validation_only: bool = False,
) -> int:
    """Resolve flash-safe chunk size for N > effective_cap, honoring declared {32, 64, 128} overrides."""
    from .contracts import CUDA_FLASH_CHUNK_SIZES

    raw = os.environ.get("FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE", "").strip()
    if raw:
        try:
            override = int(raw)
            if override in CUDA_FLASH_CHUNK_SIZES:
                return override
        except ValueError:
            pass
        warnings.warn(
            f"Invalid FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE={raw!r} "
            f"(must be one of {CUDA_FLASH_CHUNK_SIZES}); "
            "falling back to VRAM-tiered flash chunk size.",
            RuntimeWarning,
        )
    vram_gib = _effective_gpu_vram_gib() if effective_vram_gib is None else float(effective_vram_gib)
    return _recommended_flash_chunk_size(total_len, vram_gib, validation_only=validation_only)


def _nvidia_package_roots() -> list[str]:
    """Collect candidate `nvidia/` package parent directories across conda, venv, user-site, and PYTHONPATH."""
    roots: list[str] = []

    def _add(p: str | None) -> None:
        if p and os.path.isdir(p) and p not in roots:
            roots.append(p)

    try:
        import nvidia  # type: ignore[import-not-found]
        for p in getattr(nvidia, "__path__", ()):
            _add(os.path.dirname(os.path.abspath(p)))
    except Exception:
        pass
    paths = sysconfig.get_paths()
    for key in ("purelib", "platlib"):
        _add(paths.get(key))
    try:
        for p in site.getsitepackages():
            _add(p)
    except Exception:
        pass
    if getattr(site, "ENABLE_USER_SITE", False):
        try:
            _add(site.getusersitepackages())
        except Exception:
            pass
    return roots


def _preload_nvidia_pip_libs() -> int:
    """Preload explicit pip-installed NVIDIA CUDA 12/13 shared libraries into global symbol table.

    `installation/linux-activate.sh` strips ambient `LD_LIBRARY_PATH` so pip CUDA
    wheels win over host toolkits. `cuequivariance_ops_jax` dynamically opens
    `libcue_ops.so`, which links against `libnvrtc.so.{12,13}` and friends; loading an
    explicit safe soname list with `RTLD_GLOBAL` satisfies the loader without
    mutating `LD_LIBRARY_PATH` or exposing interposers such as `libnvblas.so`.
    """
    global _NVIDIA_LIBS_PRELOADED
    if _NVIDIA_LIBS_PRELOADED:
        return 0

    major = installed_cuda_major()
    majors_to_try = (major,) if major in _EXPLICIT_NVIDIA_PRELOADS_BY_MAJOR else (13, 12)
    roots = _nvidia_package_roots()
    loaded = 0
    nvrtc_loaded = False
    rtld_global = getattr(ctypes, "RTLD_GLOBAL", 0)
    for cuda_major in majors_to_try:
        for subdirs, patterns in _EXPLICIT_NVIDIA_PRELOADS_BY_MAJOR[cuda_major]:
            for pat in patterns:
                matched_one = False
                for root in roots:
                    for sub in subdirs:
                        lib_dir = os.path.join(root, "nvidia", sub, "lib")
                        if not os.path.isdir(lib_dir):
                            continue
                        for so_path in sorted(glob.glob(os.path.join(lib_dir, pat))):
                            base = os.path.basename(so_path)
                            if ".alt" in base or not os.path.isfile(so_path):
                                continue
                            try:
                                ctypes.CDLL(so_path, mode=rtld_global)
                                loaded += 1
                                if base.startswith("libnvrtc.so"):
                                    nvrtc_loaded = True
                                matched_one = True
                                break
                            except OSError:
                                continue
                        if matched_one:
                            break
                    if matched_one:
                        break
        if nvrtc_loaded:
            break
    if nvrtc_loaded:
        _NVIDIA_LIBS_PRELOADED = True
    return loaded


def cuda_device_info() -> dict:
    """Return metadata for the active CUDA GPU and installed cuEquivariance runtime."""
    major = installed_cuda_major()
    ops_tag, ops_ver = installed_cueq_ops_jax_version()
    core_order = (major, 13 if major == 12 else 12) if major in (12, 13) else (13, 12)
    core_ver = None
    for m in core_order:
        core_ver = _pkg_version(f"cuequivariance-ops-cu{m}")
        if core_ver:
            break
    from . import ariax_formers_bridge

    info = {
        "is_cuda": _is_cuda_backend(),
        "cuda_major": major,
        "device_kind": None,
        "compute_capability": None,
        "cueq_version": _pkg_version("cuequivariance-jax"),
        "cueq_ops_tag": ops_tag,
        "cueq_ops_version": None if ops_ver == "none" else ops_ver,
        "cueq_ops_core_version": core_ver,
        "ariax_formers_version": ariax_formers_bridge.ariax_formers_version(),
        "ariax_formers_active": ariax_formers_bridge.is_cuda_ariax_active(),
    }
    if info["is_cuda"]:
        try:
            d0 = jax.devices()[0]
            info["device_kind"] = getattr(d0, "device_kind", None)
            cc = _cuda_compute_capability()
            if cc != (0, 0):
                info["compute_capability"] = f"{cc[0]}.{cc[1]}"
        except Exception:
            pass
    return info


def _is_cuda_unchunked_prep_installed() -> bool:
    """Return True when `_cuda_prep_model` is installed on `colabdesign.af.prep._af_prep`."""
    prep_mod = sys.modules.get("colabdesign.af.prep")
    if prep_mod is None:
        return False
    cls = getattr(prep_mod, "_af_prep", None)
    return bool(getattr(cls, "_fbc_cuda_unchunked_patched", False))


def cuda_subbatch_threshold(*, validation_only: bool = False) -> int:
    """Return the active total-length threshold above which ColabDesign subbatching triggers."""
    if (
        _env_disabled("FREEBINDCRAFT_CUDA_FAST_KERNELS")
        or _env_disabled("FREEBINDCRAFT_CUDA_UNCHUNKED_PREP")
        or _env_disabled("FREEBINDCRAFT_CUDA_FLASH_ATTN")
        or _CUDA_ACTIVE_FLASH_BACKEND == "cudnn_tri_attn"
    ):
        return 384
    from .cuda_policy import cuda_subbatch_threshold as _policy_threshold

    cueq_active = _CUDA_ACTIVE_FLASH_BACKEND in _O2_CUDA_FLASH_BACKENDS
    prep_installed = _is_cuda_unchunked_prep_installed()

    if cueq_active and prep_installed:
        return _policy_threshold(
            validation_only=validation_only,
            active_unchunked_max_len=_CUDA_UNCHUNKED_MAX_LEN,
            active_val_unchunked_max_len=_CUDA_VAL_UNCHUNKED_MAX_LEN,
            val_cap_is_explicit=_CUDA_VAL_UNCHUNKED_EXPLICIT,
            use_cueq_bf16=True,
        )

    # When unchunked prep IS installed without an active cuEq backend, `_cuda_prep_model`
    # enforces the stock 384 cap regardless of programmatic overrides, so return 384 to
    # keep lookup and prep strictly consistent. Only preserve compatibility with unit tests
    # that mutate `_CUDA_UNCHUNKED_MAX_LEN > 384` directly without installing prep.
    if not prep_installed and _CUDA_UNCHUNKED_MAX_LEN > 384:
        return _policy_threshold(
            validation_only=validation_only,
            active_unchunked_max_len=_CUDA_UNCHUNKED_MAX_LEN,
            active_val_unchunked_max_len=_CUDA_VAL_UNCHUNKED_MAX_LEN if _CUDA_VAL_UNCHUNKED_EXPLICIT else None,
            val_cap_is_explicit=_CUDA_VAL_UNCHUNKED_EXPLICIT,
            use_cueq_bf16=True,
            environ={},
        )
    return 384


def _cuda_subbatch_threshold(*, validation_only: bool = False) -> int:
    """Resolve active CUDA subbatch threshold for design or validation model prep."""
    return cuda_subbatch_threshold(validation_only=validation_only)


def _get_global_config(cfg):
    """Extract ``model.global_config`` from attribute-based or dict-like AF2 configs."""
    if cfg is None:
        return None
    model_cfg = cfg.get("model") if isinstance(cfg, dict) else getattr(cfg, "model", None)
    if model_cfg is None:
        return None
    if isinstance(model_cfg, dict):
        return model_cfg.get("global_config")
    return getattr(model_cfg, "global_config", None)


def _stamp_cuda_global_config(
    cfg,
    *,
    subbatch_size: int | None,
    fbc_val_only: bool,
    contiguous_prefix_mask: bool | None = None,
) -> None:
    """Set ``subbatch_size``, ``fbc_val_only``, and optional ``contiguous_prefix_mask`` on a deep-copied AF2 config."""
    gc = _get_global_config(cfg)
    if gc is None:
        return
    if isinstance(gc, dict):
        gc["subbatch_size"] = subbatch_size
        gc["fbc_val_only"] = bool(fbc_val_only)
        if contiguous_prefix_mask is not None:
            gc["contiguous_prefix_mask"] = bool(contiguous_prefix_mask)
        return
    unlocked = getattr(gc, "unlocked", None)
    if callable(unlocked) and getattr(gc, "is_locked", False):
        with unlocked():
            gc.subbatch_size = subbatch_size
            gc.fbc_val_only = bool(fbc_val_only)
            if contiguous_prefix_mask is not None:
                gc.contiguous_prefix_mask = bool(contiguous_prefix_mask)
    else:
        gc.subbatch_size = subbatch_size
        gc.fbc_val_only = bool(fbc_val_only)
        if contiguous_prefix_mask is not None:
            gc.contiguous_prefix_mask = bool(contiguous_prefix_mask)


def _pad_kv_multiple8(k, v, mask, bias):
    """Delegate to production ``cuda_triattn_sm90._pad_kv_multiple8``."""
    from . import cuda_triattn_sm90

    return cuda_triattn_sm90._pad_kv_multiple8(k, v, mask, bias)


def _pad_odd_for_cudnn(q, k, v, mask_bool, nonbatched_bias):
    """Pad odd S_qo/S_kv by 1 masked residue so JAX 0.11.2 cuDNN backward succeeds."""
    s_qo, s_kv = int(q.shape[1]), int(k.shape[1])
    pad_q = s_qo % 2
    pad_k = s_kv % 2
    if pad_q:
        q = jnp.pad(q, ((0, 0), (0, 1), (0, 0), (0, 0)))
    if pad_k:
        k = jnp.pad(k, ((0, 0), (0, 1), (0, 0), (0, 0)))
        v = jnp.pad(v, ((0, 0), (0, 1), (0, 0), (0, 0)))
        mask_bool = jnp.pad(mask_bool, ((0, 0), (0, 0), (0, 0), (0, 1)), constant_values=False)
    if pad_q or pad_k:
        nonbatched_bias = jnp.pad(nonbatched_bias, ((0, 0), (0, pad_q), (0, pad_k)))
    return q, k, v, mask_bool, nonbatched_bias, s_qo


def _cos_sim(a, b) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    return float(np.dot(af, bf) / (np.linalg.norm(af) * np.linalg.norm(bf) + 1e-12))


def _numpy_tri_attn_ref(q_np, k_np, v_np, b_np, mask_np, scale: float, w_loss):
    """Pure-NumPy float64 reference forward + analytic backward for guarded triangle attention.

    Shapes:
      q_np, k_np, v_np: [N, H, S, D]
      b_np: [1, H, S, S]
      mask_np: [N, 1, 1, S] bool
      w_loss: [N, H, S, D] float64 linear loss weights (may be nonzero on all-masked rows)
    Loss: sum(out * w_loss) (catches sign flips and scale errors, unlike sum(out**2))
    All-masked rows produce identically zero output and zero cotangent propagation.
    """
    qf = np.asarray(q_np, dtype=np.float64)
    kf = np.asarray(k_np, dtype=np.float64)
    vf = np.asarray(v_np, dtype=np.float64)
    bf = np.asarray(b_np, dtype=np.float64)
    mf = np.asarray(mask_np, dtype=bool)
    wf = np.asarray(w_loss, dtype=np.float64)

    has_valid = np.any(mf, axis=-1, keepdims=True)
    logits = np.einsum("nhqd,nhkd->nhqk", qf * scale, kf) + bf
    logits = np.where(mf, logits, -1e9)
    m = np.max(logits, axis=-1, keepdims=True)
    e = np.exp(logits - m)
    p = e / np.sum(e, axis=-1, keepdims=True)
    out = np.where(has_valid, np.einsum("nhqk,nhkd->nhqd", p, vf), 0.0)

    dout = np.where(has_valid, wf, 0.0)
    loss = float(np.sum(out * wf))
    dv = np.einsum("nhqk,nhqd->nhkd", p, dout)
    dp = np.einsum("nhqd,nhkd->nhqk", dout, vf)
    ds = p * (dp - np.sum(p * dp, axis=-1, keepdims=True))
    ds = np.where(mf, ds, 0.0)
    dq = np.einsum("nhqk,nhkd->nhqd", ds, kf) * scale
    dk = np.einsum("nhqk,nhqd->nhkd", ds, qf) * scale
    db = np.sum(ds, axis=0, keepdims=True)
    return loss, out, (dq, dk, dv, db)


def _cueq_triangle_attention_guarded(
    q,
    k,
    v,
    tri_bias,
    tri_mask,
    scale: float,
    *,
    pad_kv8: bool = False,
    cuex_mod=None,
):
    """Delegate to production ``cuda_triattn_sm90.cueq_triangle_attention_guarded``."""
    from . import cuda_triattn_sm90

    if cuex_mod is None:
        import cuequivariance_jax as cuex_mod  # type: ignore[no-redef]
    return cuda_triattn_sm90.cueq_triangle_attention_guarded(
        cuex_mod,
        q,
        k,
        v,
        tri_bias,
        tri_mask,
        scale=scale,
        pad_kv8=pad_kv8,
    )


def _ensure_private_dir(path: str) -> None:
    os.makedirs(path, mode=0o700, exist_ok=True)
    try:
        os.chmod(path, 0o700)
    except OSError:
        pass


def _selftest_cache_dir() -> str | None:
    if _persistent_caches_disabled(check_selftest_env=True):
        return None
    xdg = os.environ.get("XDG_CACHE_HOME", "").strip()
    base = xdg if xdg else os.path.join(os.path.expanduser("~"), ".cache")
    return os.path.join(base, "freebindcraft", f"cuda_selftest_{_SELFTEST_SCHEMA_VERSION}")


def _ensure_writable_triton_cache_dir() -> None:
    """Ensure ``TRITON_CACHE_DIR`` points to a writable directory when unset (e.g. read-only ``$HOME``)."""
    if os.environ.get("TRITON_CACHE_DIR", "").strip():
        return
    candidates: list[str] = []
    jax_cache = os.environ.get("JAX_COMPILATION_CACHE_DIR", "").strip()
    if jax_cache and "://" not in jax_cache:
        candidates.append(os.path.join(jax_cache, "triton"))
    st_dir = _selftest_cache_dir()
    if st_dir:
        candidates.append(os.path.join(st_dir, "triton"))
    candidates.append(os.path.join(tempfile.gettempdir(), f"freebindcraft_triton_{os.getuid()}"))
    for cand in candidates:
        try:
            _ensure_private_dir(cand)
            if os.access(cand, os.W_OK):
                os.environ["TRITON_CACHE_DIR"] = cand
                return
        except OSError:
            continue


def _selftest_fingerprint(
    backend_name: str,
    pad_kv8: bool = False,
    *,
    extra: dict[str, object] | None = None,
) -> str:
    info = cuda_device_info()
    major = info.get("cuda_major")
    cu_suffix = f"cu{major}" if major in (12, 13) else "cu12"
    jax_cuda_plugin = (
        _pkg_version(f"jax-cuda{major}-plugin")
        if major in (12, 13)
        else (_pkg_version("jax-cuda12-plugin") or _pkg_version("jax-cuda13-plugin"))
    )
    key: dict[str, object] = {
        "schema": _SELFTEST_SCHEMA_VERSION,
        "backend": backend_name,
        "cuda_major": major,
        "pad_kv8": bool(pad_kv8),
        "device_kind": info.get("device_kind"),
        "cc": info.get("compute_capability"),
        "driver": _nvidia_driver_version(),
        "jax": _pkg_version("jax"),
        "jaxlib": _pkg_version("jaxlib"),
        "jax_cuda_plugin": jax_cuda_plugin,
        "nvrtc": _pkg_version(f"nvidia-cuda-nvrtc-{cu_suffix}") or _pkg_version("nvidia-cuda-nvrtc"),
        "cudnn": _pkg_version(f"nvidia-cudnn-{cu_suffix}") or _pkg_version("nvidia-cudnn"),
        "cueq": _pkg_version("cuequivariance"),
        "cueq_jax": info.get("cueq_version"),
        "cueq_ops_tag": info.get("cueq_ops_tag"),
        "cueq_ops_core": info.get("cueq_ops_core_version"),
        "cueq_ops": info.get("cueq_ops_version"),
    }
    if extra:
        key.update(extra)
    return json.dumps(key, sort_keys=True)


def _selftest_entry_path(fp: str) -> str | None:
    cache_dir = _selftest_cache_dir()
    if not cache_dir:
        return None
    digest = hashlib.sha256(fp.encode("utf-8")).hexdigest()[:24]
    return os.path.join(cache_dir, f"{digest}.json")


def _read_cached_selftest(fp: str) -> bool | None:
    path = _selftest_entry_path(fp)
    if not path or not os.path.isfile(path):
        return None
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        if isinstance(data, dict) and data.get("fingerprint") == fp and isinstance(data.get("passed"), bool):
            return bool(data["passed"])
        return None
    except Exception:
        return None


def _write_cached_selftest(fp: str, passed: bool) -> None:
    path = _selftest_entry_path(fp)
    if not path:
        return
    try:
        cache_dir = os.path.dirname(path)
        _ensure_private_dir(os.path.dirname(cache_dir))
        _ensure_private_dir(cache_dir)
        payload = {"fingerprint": fp, "passed": bool(passed)}
        fd, tmp = tempfile.mkstemp(dir=cache_dir, prefix=".selftest_", suffix=".tmp")
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                json.dump(payload, fh, indent=2, sort_keys=True)
            os.replace(tmp, path)
        finally:
            if os.path.exists(tmp):
                try:
                    os.remove(tmp)
                except OSError:
                    pass
    except Exception:
        pass


def _verify_cueq_tri_attn(pad_kv8: bool) -> bool:
    """Run a fast synchronous fwd+bwd self-test for cuEquivariance triangle_attention.

    Exercises odd sequence length (S=19), both D=32 (Evoformer) and D=16
    (TemplatePairStack), mixed valid/masked keys, and an all-masked row checked
    for forward & backward finiteness against an independent float64 NumPy oracle.
    """
    global _CUEQ_SELFTEST_OK
    if _CUEQ_SELFTEST_OK is not None:
        return _CUEQ_SELFTEST_OK
    try:
        _preload_nvidia_pip_libs()
        import cuequivariance_jax as cuex
        from cuequivariance_jax.triangle import _triangle_attention as ta_mod

        if not getattr(ta_mod, "HAS_CUE_OPS_JAX", False):
            _CUEQ_SELFTEST_OK = False
            return False

        fp = _selftest_fingerprint("cueq_tri_attn", pad_kv8)
        cached = _read_cached_selftest(fp)
        if cached is True:
            _CUEQ_SELFTEST_OK = True
            return True

        rng = np.random.default_rng(0)
        s_len = 19  # odd length tests non-multiple-of-8 and SM100f padding
        n_rows = 3
        n_valid = 2
        n_heads = 4
        mask_np = np.ones((1, n_rows, 1, 1, s_len), dtype=bool)
        mask_np[:, 1, :, :, s_len - 4 :] = False  # mixed valid/masked keys
        mask_np[:, n_valid:, :, :, :] = False     # all-masked row
        mask_j = jnp.asarray(mask_np)

        ok = True
        fail_diag = ""
        for d_head in (32, 16):
            scale = float(d_head) ** (-0.5)
            q_j = jnp.asarray(rng.standard_normal((1, n_rows, n_heads, s_len, d_head)) * 0.2, dtype=jnp.bfloat16)
            k_j = jnp.asarray(rng.standard_normal((1, n_rows, n_heads, s_len, d_head)) * 0.2, dtype=jnp.bfloat16)
            v_j = jnp.asarray(rng.standard_normal((1, n_rows, n_heads, s_len, d_head)) * 0.2, dtype=jnp.bfloat16)
            b_j = jnp.asarray(rng.standard_normal((1, 1, n_heads, s_len, s_len)) * 0.1, dtype=jnp.bfloat16)
            # Nonzero cotangent on BOTH live and dead rows actively exercises dead-row VJP isolation.
            w_np = rng.standard_normal((n_rows, n_heads, s_len, d_head)).astype(np.float32) * 0.5
            w_j = jnp.asarray(w_np[None, ...], dtype=jnp.float32)

            def _cueq_loss(qq, kk, vv, bb):
                out = _cueq_triangle_attention_guarded(
                    qq, kk, vv, bb, mask_j, scale=scale, pad_kv8=pad_kv8, cuex_mod=cuex
                )
                return jnp.sum(out.astype(jnp.float32) * w_j), out

            (y, full_out), grads = jax.jit(
                jax.value_and_grad(_cueq_loss, argnums=(0, 1, 2, 3), has_aux=True)
            )(q_j, k_j, v_j, b_j)

            ref_y, ref_out, ref_grads = _numpy_tri_attn_ref(
                np.asarray(q_j[0], dtype=np.float32),
                np.asarray(k_j[0], dtype=np.float32),
                np.asarray(v_j[0], dtype=np.float32),
                np.asarray(b_j[0], dtype=np.float32),
                mask_np[0],
                scale=scale,
                w_loss=w_np,
            )
            y_val = float(y)
            max_abs_err = float(np.max(np.abs(np.asarray(full_out[0], dtype=np.float32) - ref_out)))
            out_finite = bool(jnp.all(jnp.isfinite(full_out)))
            grad_finite = all(bool(jnp.all(jnp.isfinite(g))) for g in grads)
            dead_zero = float(np.max(np.abs(np.asarray(full_out[0, n_valid:], dtype=np.float32)))) == 0.0
            grad_cos = [_cos_sim(np.asarray(g[0], dtype=np.float32), rg) for g, rg in zip(grads, ref_grads)]
            case_ok = (
                bool(jnp.isfinite(y))
                and out_finite
                and grad_finite
                and dead_zero
                and max_abs_err <= 5e-2
                and abs(y_val - ref_y) <= max(2e-2, 5e-2 * abs(ref_y))
                and all(c > 0.995 for c in grad_cos)
            )
            if not case_ok:
                ok = False
                fail_diag = (
                    f"d_head={d_head} y={y_val:.4f} ref_y={ref_y:.4f} max_abs_err={max_abs_err:.4e} "
                    f"out_finite={out_finite} grad_finite={grad_finite} dead_zero={dead_zero} "
                    f"grad_cos={[round(c, 5) for c in grad_cos]}"
                )
                break

        _CUEQ_SELFTEST_OK = bool(ok)
        if _CUEQ_SELFTEST_OK:
            _write_cached_selftest(fp, True)
        else:
            warnings.warn(
                f"cuEquivariance CUDA triangle_attention self-test failed ({fail_diag}); "
                "falling back to cuDNN/stock attention.",
                RuntimeWarning,
            )
    except Exception as exc:
        warnings.warn(
            f"cuEquivariance CUDA triangle_attention unavailable ({exc!r}); falling back to cuDNN/stock attention.",
            RuntimeWarning,
        )
        _CUEQ_SELFTEST_OK = False
    return _CUEQ_SELFTEST_OK


def _cudnn_padded_attention(q, k, v, mask_bool, nonbatched_bias, scale: float):
    """Run cuDNN dot_product_attention with odd-length padding and exact all-masked row handling."""
    has_valid = jnp.any(mask_bool, axis=-1, keepdims=True)  # [B_or_1, 1, 1, 1]
    qp, kp, vp, mp, bp, orig_qo = _pad_odd_for_cudnn(
        q, k, v, mask_bool, nonbatched_bias.astype(q.dtype),
    )
    mp_safe = jnp.where(has_valid, mp, True)
    out_cudnn = jax.nn.dot_product_attention(
        qp, kp, vp,
        bias=bp[None, ...],
        mask=mp_safe,
        scale=scale,
        implementation="cudnn",
    )[:, :orig_qo]
    mean_v = jnp.broadcast_to(jnp.mean(v, axis=1, keepdims=True), out_cudnn.shape)
    return jnp.where(has_valid, out_cudnn, mean_v)


def _verify_cudnn_dpa() -> bool:
    """Run a fast synchronous fwd+bwd self-test for JAX/cuDNN dot_product_attention.

    Exercises odd sequence length (S=19, padded to 20), both D=32 and D=16, mixed
    valid/masked keys, and an all-masked row checked for forward & backward finiteness.
    """
    global _CUDNN_SELFTEST_OK
    if _CUDNN_SELFTEST_OK is not None:
        return _CUDNN_SELFTEST_OK
    try:
        fp = _selftest_fingerprint("cudnn_tri_attn", False)
        cached = _read_cached_selftest(fp)
        if cached is True:
            _CUDNN_SELFTEST_OK = True
            return True

        rng = np.random.default_rng(1)
        s_len = 19  # odd length exercises _pad_odd_for_cudnn!
        n_rows = 3
        n_valid = 2
        n_heads = 4
        mask_np = np.ones((n_rows, 1, 1, s_len), dtype=bool)
        mask_np[1, :, :, s_len - 4 :] = False  # mixed valid/masked keys
        mask_np[n_valid:, :, :, :] = False     # all-masked row
        mask_j = jnp.asarray(mask_np)

        ok = True
        fail_diag = ""
        for d_head in (32, 16):
            scale = float(d_head) ** (-0.5)
            q_j = jnp.asarray(rng.standard_normal((n_rows, s_len, n_heads, d_head)) * 0.2, dtype=jnp.bfloat16)
            k_j = jnp.asarray(rng.standard_normal((n_rows, s_len, n_heads, d_head)) * 0.2, dtype=jnp.bfloat16)
            v_j = jnp.asarray(rng.standard_normal((n_rows, s_len, n_heads, d_head)) * 0.2, dtype=jnp.bfloat16)
            b_j = jnp.asarray(rng.standard_normal((n_heads, s_len, s_len)) * 0.1, dtype=jnp.bfloat16)
            w_np_nshd = rng.standard_normal((n_rows, s_len, n_heads, d_head)).astype(np.float32) * 0.5
            w_np_nshd[n_valid:] = 0.0
            w_j = jnp.asarray(w_np_nshd, dtype=jnp.float32)

            def _cudnn_loss(qq, kk, vv, bb):
                out = _cudnn_padded_attention(qq, kk, vv, mask_j, bb, scale)
                return jnp.sum(out.astype(jnp.float32) * w_j), out

            (y, full_out), grads = jax.jit(
                jax.value_and_grad(_cudnn_loss, argnums=(0, 1, 2, 3), has_aux=True)
            )(q_j, k_j, v_j, b_j)

            # Transpose [N, S, H, D] -> [N, H, S, D] for _numpy_tri_attn_ref
            ref_y, ref_out, ref_grads = _numpy_tri_attn_ref(
                np.transpose(np.asarray(q_j, dtype=np.float32), (0, 2, 1, 3)),
                np.transpose(np.asarray(k_j, dtype=np.float32), (0, 2, 1, 3)),
                np.transpose(np.asarray(v_j, dtype=np.float32), (0, 2, 1, 3)),
                np.asarray(b_j, dtype=np.float32)[None, ...],
                mask_np,
                scale=scale,
                w_loss=np.transpose(w_np_nshd, (0, 2, 1, 3)),
            )
            got_grads_nhsd = (
                np.transpose(np.asarray(grads[0], dtype=np.float32), (0, 2, 1, 3)),
                np.transpose(np.asarray(grads[1], dtype=np.float32), (0, 2, 1, 3)),
                np.transpose(np.asarray(grads[2], dtype=np.float32), (0, 2, 1, 3)),
                np.asarray(grads[3], dtype=np.float32)[None, ...],
            )
            y_val = float(y)
            out_nhsd = np.transpose(np.asarray(full_out, dtype=np.float32), (0, 2, 1, 3))
            max_abs_err = float(np.max(np.abs(out_nhsd[:n_valid] - ref_out[:n_valid])))
            out_finite = bool(jnp.all(jnp.isfinite(full_out)))
            grad_finite = all(bool(jnp.all(jnp.isfinite(g))) for g in grads)
            grad_cos = [_cos_sim(g, rg) for g, rg in zip(got_grads_nhsd, ref_grads)]
            case_ok = (
                bool(jnp.isfinite(y))
                and out_finite
                and grad_finite
                and max_abs_err <= 5e-2
                and abs(y_val - ref_y) <= max(2e-2, 5e-2 * abs(ref_y))
                and all(c > 0.995 for c in grad_cos)
            )
            if not case_ok:
                ok = False
                fail_diag = (
                    f"d_head={d_head} y={y_val:.4f} ref_y={ref_y:.4f} max_abs_err={max_abs_err:.4e} "
                    f"out_finite={out_finite} grad_finite={grad_finite} "
                    f"grad_cos={[round(c, 5) for c in grad_cos]}"
                )
                break

        _CUDNN_SELFTEST_OK = bool(ok)
        if _CUDNN_SELFTEST_OK:
            _write_cached_selftest(fp, True)
        else:
            warnings.warn(
                f"cuDNN dot_product_attention self-test failed ({fail_diag}); "
                "falling back to stock XLA attention.",
                RuntimeWarning,
            )
    except Exception as exc:
        warnings.warn(
            f"cuDNN dot_product_attention unavailable ({exc!r}); falling back to stock XLA attention.",
            RuntimeWarning,
        )
        _CUDNN_SELFTEST_OK = False
    return _CUDNN_SELFTEST_OK


def enable_cuda_flash_attention(
    min_batch: int = 32,
    min_seq_len: int = 16,
    *,
    require_cuda: bool = True,
) -> str | None:
    """Route AF2 Attention.__call__ (nonbatched_bias, B >= min_batch) to cuEquivariance or cuDNN.

    Returns the active backend name ('cueq_tri_attn' or 'cudnn_tri_attn'), or None if unavailable.
    """
    global _CUDA_ACTIVE_FLASH_BACKEND
    if require_cuda and not _is_cuda_backend():
        return None
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules
    from colabdesign.af.alphafold.model.modules import glorot_uniform

    cls = getattr(modules, "Attention", None)
    if cls is None:
        return None
    if getattr(cls, "_fbc_cuda_attn_patched", False):
        return _CUDA_ACTIVE_FLASH_BACKEND

    pref = os.environ.get("FREEBINDCRAFT_CUDA_FLASH_ATTN", "1").strip().lower()
    if pref in _FALSE_VALUES:
        return None
    valid_prefs = {"1", "true", "yes", "on", "auto", "cueq", "cuequivariance", "cudnn"}
    if pref not in valid_prefs:
        warnings.warn(
            f"Unrecognized FREEBINDCRAFT_CUDA_FLASH_ATTN={pref!r}; disabling CUDA Flash Attention.",
            RuntimeWarning,
        )
        return None

    cc = _cuda_compute_capability()
    # Volta (sm_70) and Turing (sm_75) lack BF16 FlashAttention support; skip probes cleanly.
    if require_cuda and cc[0] > 0 and cc[0] < 8:
        return None
    pad_kv8 = cc[0] == 10

    chosen = None
    if pref in ("1", "true", "yes", "on", "auto", "cueq", "cuequivariance"):
        if _verify_cueq_tri_attn(pad_kv8=pad_kv8):
            chosen = "cueq_tri_attn"
    if chosen is None and pref in ("1", "true", "yes", "on", "auto", "cudnn"):
        if _verify_cudnn_dpa():
            chosen = "cudnn_tri_attn"
    if chosen is None:
        return None

    cuex = None
    if chosen == "cueq_tri_attn":
        import cuequivariance_jax as cuex  # noqa: F811

    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, "__wrapped__", orig_call)
    use_qkvg = not _env_disabled("FREEBINDCRAFT_CUDA_FLASH_QKVG")

    ta_cls = getattr(modules, "TriangleAttention", None)
    if ta_cls is not None and not getattr(ta_cls, "_fbc_cuda_tri_attn_ctx_patched", False):
        orig_ta_call = ta_cls.__call__
        orig_ta_unbound = getattr(orig_ta_call, "__wrapped__", orig_ta_call)

        def _patched_cuda_tri_attn_ctx(self, pair_act, pair_mask):
            tok = _CTX_IN_TRIANGLE_ATTENTION.set(True)
            remat_mod = sys.modules.get("functions.af2_remat_policy")
            scope_cm = (
                remat_mod.tri_attn_checkpoint_scope(self.global_config)
                if remat_mod is not None
                else contextlib.nullcontext()
            )
            try:
                with scope_cm:
                    return orig_ta_unbound(self, pair_act, pair_mask)
            finally:
                _CTX_IN_TRIANGLE_ATTENTION.reset(tok)

        ta_cls.__call__ = hk_module.wrap_method("__call__", _patched_cuda_tri_attn_ctx, lambda c=ta_cls: c)
        ta_cls._fbc_cuda_tri_attn_ctx_patched = True

    from . import cuda_triattn_sm90

    def _patched_cuda_attn_call(self, q_data, m_data, bias, nonbatched_bias=None):
        key_dim = self.config.get("key_dim", int(q_data.shape[-1]))
        value_dim = self.config.get("value_dim", int(m_data.shape[-1]))
        num_head = self.config.num_head
        if key_dim % num_head != 0 or value_dim % num_head != 0:
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)
        kd = key_dim // num_head
        vd = value_dim // num_head
        gc_subbatch = getattr(self.global_config, "subbatch_size", None)
        try:
            gc_subbatch_int = int(gc_subbatch) if gc_subbatch is not None else None
        except (TypeError, ValueError):
            gc_subbatch_int = None
        allow_small_tri_shard = (
            chosen == "cueq_tri_attn"
            and not _env_disabled("FREEBINDCRAFT_CUDA_FLASH_CHUNKS")
            and _CTX_IN_TRIANGLE_ATTENTION.get()
            and q_data.ndim == 3
            and int(q_data.shape[1]) >= max(min_seq_len, 32)
            and gc_subbatch_int is not None
            and gc_subbatch_int >= max(min_batch, 32)
        )
        eff_min_batch = 1 if allow_small_tri_shard else min_batch
        use_fast = (
            nonbatched_bias is not None
            and q_data.dtype in (jnp.bfloat16, jnp.float16)
            and m_data.dtype == q_data.dtype
            and kd == vd
            and 16 <= kd <= 128
            and kd % 8 == 0
            and q_data.ndim == 3
            and m_data.ndim == 3
            and int(q_data.shape[0]) >= eff_min_batch
            and q_data.shape[0] == m_data.shape[0]
            and q_data.shape[1] == m_data.shape[1]
            and int(q_data.shape[1]) >= min_seq_len
            and bias.ndim == 4
            and bias.shape[1] == 1
            and bias.shape[2] == 1
            and bias.shape[3] == m_data.shape[1]
            and (bias.shape[0] == q_data.shape[0] or bias.shape[0] == 1)
            and nonbatched_bias.ndim == 3
            and nonbatched_bias.shape == (num_head, q_data.shape[1], m_data.shape[1])
        )
        if not use_fast:
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)

        bsz, n_qo, c_in = int(q_data.shape[0]), int(q_data.shape[1]), int(q_data.shape[2])
        n_kv = int(m_data.shape[1])

        has_prefix_mask, effective_kv_perm = cuda_triattn_sm90.resolve_call_mask_layout(
            self.global_config, bias, n_kv=n_kv,
        )
        tri_backend, batch_chunk = cuda_triattn_sm90.resolve_tri_attn_dispatch(
            bsz=bsz,
            n_qo=n_qo,
            n_kv=n_kv,
            num_head=num_head,
            kd=kd,
            dtype=q_data.dtype,
            has_nonbatched_bias=(nonbatched_bias is not None),
            bias_shape=tuple(int(d) for d in bias.shape),
            nonbatched_bias_shape=tuple(int(d) for d in nonbatched_bias.shape),
            has_prefix_mask=has_prefix_mask,
            has_kv_perm=(effective_kv_perm is not None),
            validation_mode=cuda_triattn_sm90._is_validation_mode_config(self.global_config),
        )
        use_sm90 = tri_backend == "cudnn_sm90"
        if not use_sm90 and q_data.dtype != jnp.bfloat16:
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)

        q_weights = hk.get_parameter(
            "query_w", shape=(c_in, num_head, kd),
            dtype=q_data.dtype, init=glorot_uniform(),
        )
        k_weights = hk.get_parameter(
            "key_w", shape=(int(m_data.shape[-1]), num_head, kd),
            dtype=q_data.dtype, init=glorot_uniform(),
        )
        v_weights = hk.get_parameter(
            "value_w", shape=(int(m_data.shape[-1]), num_head, vd),
            dtype=q_data.dtype, init=glorot_uniform(),
        )
        init = (
            hk.initializers.Constant(0.0)
            if self.global_config.zero_init
            else glorot_uniform()
        )
        scale = float(kd) ** (-0.5)
        gate_pre = None

        use_bhsd_layout = (not use_sm90) and (chosen == "cueq_tri_attn")
        if use_qkvg and (q_data is m_data) and self.config.gating:
            gating_weights = hk.get_parameter(
                "gating_w", shape=(c_in, num_head, vd),
                dtype=q_data.dtype, init=hk.initializers.Constant(0.0),
            )
            gating_bias = hk.get_parameter(
                "gating_b", shape=(num_head, vd),
                dtype=q_data.dtype, init=hk.initializers.Constant(1.0),
            )
            w_all = jnp.concatenate(
                [q_weights, k_weights, v_weights, gating_weights], axis=1,
            ).reshape((c_in, 4 * num_head * kd))
            qkvg = jnp.matmul(
                q_data.reshape((bsz * n_qo, c_in)), w_all,
            ).reshape((bsz, n_qo, 4, num_head, kd))
            gate_pre = qkvg[:, :, 3] + gating_bias
            if use_bhsd_layout:
                qkv = jnp.transpose(qkvg[:, :, :3], (2, 0, 3, 1, 4))  # [3, bsz, H, S, D]
                q, k, v = qkv[0][None, ...], qkv[1][None, ...], qkv[2][None, ...]
            else:
                q, k, v = qkvg[:, :, 0], qkvg[:, :, 1], qkvg[:, :, 2]
        else:
            if use_bhsd_layout:
                q = jnp.einsum("bqa,ahc->bhqc", q_data, q_weights)[None, ...]
                k = jnp.einsum("bka,ahc->bhkc", m_data, k_weights)[None, ...]
                v = jnp.einsum("bka,ahc->bhkc", m_data, v_weights)[None, ...]
            else:
                q = jnp.einsum("bqa,ahc->bqhc", q_data, q_weights)
                k = jnp.einsum("bka,ahc->bkhc", m_data, k_weights)
                v = jnp.einsum("bka,ahc->bkhc", m_data, v_weights)

        remat_mod = sys.modules.get("functions.af2_remat_policy")
        if use_sm90:
            tri_bias = nonbatched_bias[None, ...]  # [1, H, S_qo, S_kv]
            tri_mask = (bias > -1e4)[:, 0, 0, :]  # [bsz_or_1, S_kv]
            weighted_avg = cuda_triattn_sm90.cudnn_sm90_triangle_attention_guarded(
                q, k, v, tri_bias, tri_mask,
                scale=scale,
                kv_perm=effective_kv_perm,
                implementation="cudnn",
                batch_chunk=batch_chunk,
            )
            if remat_mod is not None and remat_mod.should_tag_tri_attn_checkpoint(self.global_config):
                from jax.ad_checkpoint import checkpoint_name

                weighted_avg = checkpoint_name(weighted_avg, remat_mod.CUDA_TRI_ATTN_CHECKPOINT_NAME)
                remat_mod.mark_tri_attn_checkpoint_tagged()
        elif chosen == "cueq_tri_attn":
            tri_bias = nonbatched_bias[None, None, ...]  # [1, 1, H, S_qo, S_kv]
            tri_mask = (bias > -1e4)[None, ...]  # [1, bsz_or_1, 1, 1, S_kv]
            if tri_mask.shape[1] == 1 and bsz > 1:
                tri_mask = jnp.broadcast_to(tri_mask, (1, bsz, 1, 1, n_kv))
            out = cuda_triattn_sm90.cueq_triangle_attention_guarded(
                cuex, q, k, v, tri_bias, tri_mask,
                scale=scale,
                pad_kv8=pad_kv8,
                batch_chunk=batch_chunk,
            )
            weighted_avg = jnp.transpose(out[0], (0, 2, 1, 3))  # [bsz, S_qo, H, D]
            if remat_mod is not None:
                remat_mod.mark_tri_attn_checkpoint_tagged()
        else:
            mask_bool = bias > -1e4  # [bsz_or_1, 1, 1, S_kv]
            weighted_avg = _cudnn_padded_attention(q, k, v, mask_bool, nonbatched_bias, scale)
            if remat_mod is not None and remat_mod.should_tag_tri_attn_checkpoint(self.global_config):
                from jax.ad_checkpoint import checkpoint_name

                weighted_avg = checkpoint_name(weighted_avg, remat_mod.CUDA_TRI_ATTN_CHECKPOINT_NAME)
                remat_mod.mark_tri_attn_checkpoint_tagged()

        if self.config.gating:
            if gate_pre is not None:
                weighted_avg = weighted_avg * jax.nn.sigmoid(gate_pre)
            else:
                gating_weights = hk.get_parameter(
                    "gating_w", shape=(c_in, num_head, vd),
                    dtype=q_data.dtype, init=hk.initializers.Constant(0.0),
                )
                gating_bias = hk.get_parameter(
                    "gating_b", shape=(num_head, vd),
                    dtype=q_data.dtype, init=hk.initializers.Constant(1.0),
                )
                gate_values = jax.nn.sigmoid(
                    jnp.einsum("bqc,chv->bqhv", q_data, gating_weights) + gating_bias
                )
                weighted_avg = weighted_avg * gate_values

        o_weights = hk.get_parameter(
            "output_w", shape=(num_head, vd, self.output_dim),
            dtype=q_data.dtype, init=init,
        )
        o_bias = hk.get_parameter(
            "output_b", shape=(self.output_dim,),
            dtype=q_data.dtype, init=hk.initializers.Constant(0.0),
        )
        return (
            jnp.matmul(
                weighted_avg.reshape((bsz * n_qo, num_head * vd)),
                o_weights.reshape((num_head * vd, self.output_dim)),
            )
            + o_bias
        ).reshape((bsz, n_qo, self.output_dim))

    cls.__call__ = hk_module.wrap_method("__call__", _patched_cuda_attn_call, lambda c=cls: c)
    cls._fbc_cuda_attn_patched = True
    _CUDA_ACTIVE_FLASH_BACKEND = chosen
    return chosen


def _make_linear_param_getter():
    import haiku as hk
    from colabdesign.af.alphafold.model import common_modules

    class _LinearParams(hk.Module):
        def __call__(self, in_dim, out_dim, dtype, initializer="linear", bias_init=0.0):
            w_init = common_modules.get_initializer_scale(initializer, (in_dim,))
            w = hk.get_parameter("weights", (in_dim, out_dim), dtype, w_init)
            b = hk.get_parameter("bias", (out_dim,), dtype, hk.initializers.Constant(bias_init))
            return w, b

    return _LinearParams


def cuda_trimul_post_bias_mode(environ=None) -> str:
    """Resolve `FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS` mode (`'off'`, `'val_aligned8'`, or `'all'`).

    Default (`''`/`'1'`/`'auto'`/`'val'`) is `'val_aligned8'`: strictly validation-only
    (`is_validation_only_config(gc)`) AND 8-aligned length (`n % 8 == 0`), capturing the
    +10.5% aligned-validation speedup (including all padded validation buckets) while
    guaranteeing zero design-gradient numerical regression.
    """
    env = os.environ if environ is None else environ
    raw = str(env.get("FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS", "1")).strip().lower()
    if raw in _FALSE_VALUES:
        return "off"
    if raw in ("all", "force", "grad"):
        return "all"
    return "val_aligned8"


def is_cuda_trimul_post_bias_enabled(
    environ=None,
    *,
    validation_only: bool | None = None,
    length: int | None = None,
) -> bool:
    """Return True when TriMul post-transpose bias should activate for this call."""
    mode = cuda_trimul_post_bias_mode(environ=environ)
    if mode == "off":
        return False
    if mode == "all":
        return True
    # Default 'val_aligned8': validation-only AND N % 8 == 0 (never design grad or unaligned shapes).
    if validation_only is False:
        return False
    if length is not None and (int(length) % 8 != 0):
        return False
    return True


def enable_cuda_tri_mul(*, require_cuda: bool = True) -> bool:
    """Route AF2 TriangleMultiplication to fused PG4 + strided batched cuBLAS GEMMs.

    Supports both multimer (`fuse_projection_weights=True`) and unfused monomer/pTM
    (`fuse_projection_weights=False`) Haiku parameter layouts with zero Triton dependency.
    """
    if require_cuda and not _is_cuda_backend():
        return False
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules, common_modules, utils
    from . import af2_kernels_pallas

    cls = getattr(modules, "TriangleMultiplication", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_cuda_tm_patched", False):
        return True
    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, "__wrapped__", orig_call)
    LinearParams = _make_linear_param_getter()

    def _patched_cuda_tm_call(self, left_act, left_mask):
        c = self.config
        gc = self.global_config
        eq = str(c.equation).replace(" ", "")
        use_fast = (
            left_act.dtype in (jnp.bfloat16, jnp.float16)
            and left_act.ndim == 3
            and left_act.shape[0] == left_act.shape[1]
            and left_mask.ndim == 2
            and left_mask.shape == left_act.shape[:2]
            and eq in ("ikc,jkc->ijc", "kjc,kic->ijc")
        )
        if not use_fast:
            return orig_unbound(self, left_act, left_mask)

        if af2_kernels_pallas.is_validation_only_config(gc):
            val_tm_out = af2_kernels_pallas.run_validation_tri_mul(self, left_act, left_mask)
            if val_tm_out is not None:
                return val_tm_out

        n = int(left_act.shape[0])
        c_in = int(left_act.shape[-1])
        c_mid = int(c.num_intermediate_channel)
        incoming = eq == "kjc,kic->ijc"

        if c.fuse_projection_weights:
            norm_act = modules._layer_norm(axis=-1, name="left_norm_input")(left_act)
            w_p, b_p = LinearParams(name="projection")(
                c_in, 2 * c_mid, norm_act.dtype, initializer="linear", bias_init=0.0,
            )
            w_g, b_g = LinearParams(name="gate")(
                c_in, 2 * c_mid, norm_act.dtype, initializer=utils.final_init(gc), bias_init=1.0,
            )
            w_pg = jnp.concatenate([w_p, w_g], axis=1)
        else:
            norm_act = common_modules.LayerNorm(
                axis=[-1], create_scale=True, create_offset=True, name="layer_norm_input",
            )(left_act)
            w_lp, b_lp = LinearParams(name="left_projection")(
                c_in, c_mid, norm_act.dtype, initializer="linear", bias_init=0.0,
            )
            w_rp, b_rp = LinearParams(name="right_projection")(
                c_in, c_mid, norm_act.dtype, initializer="linear", bias_init=0.0,
            )
            w_lg, b_lg = LinearParams(name="left_gate")(
                c_in, c_mid, norm_act.dtype, initializer=utils.final_init(gc), bias_init=1.0,
            )
            w_rg, b_rg = LinearParams(name="right_gate")(
                c_in, c_mid, norm_act.dtype, initializer=utils.final_init(gc), bias_init=1.0,
            )
            w_pg = jnp.concatenate([w_lp, w_rp, w_lg, w_rg], axis=1)
            b_p = jnp.concatenate([b_lp, b_rp], axis=0)
            b_g = jnp.concatenate([b_lg, b_rg], axis=0)

        norm_2d = norm_act.reshape((n * n, c_in))
        if is_cuda_trimul_post_bias_enabled(
            validation_only=af2_kernels_pallas.is_validation_only_config(gc),
            length=n,
        ):
            pg = jnp.matmul(norm_2d, w_pg).reshape((n, n, 4 * c_mid))
            pg_t = jnp.transpose(pg, (2, 0, 1))
            p_t, g_t = jnp.split(pg_t, 2, axis=0)
            ab_t = (
                (p_t + b_p[:, None, None])
                * jax.nn.sigmoid(g_t + b_g[:, None, None])
                * left_mask[None, :, :].astype(norm_act.dtype)
            )
        else:
            b_pg = jnp.concatenate([b_p, b_g], axis=0)
            pg = (jnp.matmul(norm_2d, w_pg) + b_pg).reshape((n, n, 4 * c_mid))
            p, g = jnp.split(pg, 2, axis=-1)
            ab = p * jax.nn.sigmoid(g) * left_mask[..., None].astype(norm_act.dtype)
            ab_t = jnp.transpose(ab, (2, 0, 1))
        a_t, b_t = jnp.split(ab_t, 2, axis=0)
        if incoming:
            # 'kjc,kic->ijc': sum_k left[k,j,c] * right[k,i,c] = (b_t^T @ a_t)
            act_t = jnp.matmul(jnp.swapaxes(b_t, -1, -2), a_t)
        else:
            # 'ikc,jkc->ijc': sum_k left[i,k,c] * right[j,k,c] = (a_t @ b_t^T)
            act_t = jnp.matmul(a_t, jnp.swapaxes(b_t, -1, -2))
        act = jnp.transpose(act_t, (1, 2, 0))

        if c.fuse_projection_weights:
            act = modules._layer_norm(axis=-1, name="center_norm")(act)
        else:
            act = common_modules.LayerNorm(
                axis=[-1], create_scale=True, create_offset=True, name="center_layer_norm",
            )(act)

        w_o, b_o = LinearParams(name="output_projection")(
            c_mid, c_in, act.dtype, initializer=utils.final_init(gc), bias_init=0.0,
        )
        w_go, b_go = LinearParams(name="gating_linear")(
            c_in, c_in, norm_act.dtype, initializer=utils.final_init(gc), bias_init=1.0,
        )
        out_2d = jnp.matmul(act.reshape((n * n, c_mid)), w_o) + b_o
        go_2d = jax.nn.sigmoid(jnp.matmul(norm_2d, w_go) + b_go)
        return (out_2d * go_2d).reshape((n, n, c_in))

    cls.__call__ = hk_module.wrap_method("__call__", _patched_cuda_tm_call, lambda c=cls: c)
    cls._fbc_cuda_tm_patched = True
    return True


def enable_cuda_fast_opm(max_nseq: int | None = None, *, require_cuda: bool = True) -> bool:
    """Use exact bilinear factorization for shallow-MSA OuterProductMean (1 <= N_seq <= max_nseq).

    Delegates to the shared implementation in ``functions/af2_graph_patches.py``.
    """
    if require_cuda and not _is_cuda_backend():
        return False
    from .af2_graph_patches import enable_fast_opm

    return enable_fast_opm(max_nseq=max_nseq)


class _NonValGradFnProxy:
    """Lazy ``grad_fn`` proxy for ``validation_only=True`` models forcing ``fbc_val_only=False``.

    Validation models build forward ``fn`` / ``prev_fn`` / ``runner`` with
    ``fbc_val_only=True``. If any caller ever lowers or invokes ``grad_fn`` on a
    validation-stamped model (even inside nested ``jax.jit`` where AD tracers
    become ``DynamicJaxprTracer``), this proxy builds ``grad_fn`` lazily from a
    deep-copied config stamped ``fbc_val_only=False`` so validation-only kernels
    (such as ``val_cueq``) can NEVER enter ``grad_fn`` while adding zero extra
    ``_get_model`` calls during normal validation.
    """

    _fbc_non_val_grad_proxy = True

    def __init__(self, owner, base_cfg, grad_sb):
        self._owner = owner
        self._base_cfg = copy.deepcopy(base_cfg)
        self._grad_sb = grad_sb
        self._real_grad_fn = None
        self._lock = threading.Lock()

    def _resolve(self):
        real = self._real_grad_fn
        if real is not None:
            return real
        with self._lock:
            real = self._real_grad_fn
            if real is not None:
                return real
            cfg_grad_only = copy.deepcopy(self._base_cfg)
            _stamp_cuda_global_config(
                cfg_grad_only,
                subbatch_size=self._grad_sb,
                fbc_val_only=False,
            )
            real = self._owner._get_model(cfg_grad_only)["grad_fn"]
            self._real_grad_fn = real
            return real

    def __call__(self, *args, **kwargs):
        return self._resolve()(*args, **kwargs)

    def lower(self, *args, **kwargs):
        return self._resolve().lower(*args, **kwargs)

    def trace(self, *args, **kwargs):
        return self._resolve().trace(*args, **kwargs)

    def _cache_size(self):
        real = self._real_grad_fn
        if real is None:
            return 0
        fn = getattr(real, "_cache_size", None)
        return int(fn()) if callable(fn) else 0

    def __getattr__(self, name):
        return getattr(self._resolve(), name)


def enable_cuda_unchunked_prep(
    max_len: int | None = None,
    *,
    val_max_len: int | None = None,
    require_cuda: bool = True,
    force_install: bool = False,
) -> int:
    """Keep ColabDesign subbatch_size=None up to split grad/forward caps under O(N^2) cueq_tri_attn.

    Stock ColabDesign mutates the shared model config to `subbatch_size=4` whenever
    `sum(self._lengths) > 384`, chunking both `fn` and `grad_fn` because RunModel
    holds `cfg` by reference and traces lazily. Under O(N^2) `cueq_tri_attn`,
    gradient caps scale by effective BFC VRAM (384/512/768/1024/1280) while
    forward-only caps scale higher (640/1024/1280/1536/2048) because forward peak
    VRAM is 4-6x lower than gradient peak. In the split band
    (`grad_cap < total_len <= val_cap`), design models build `grad_fn` with
    Flash-safe chunks while building forward `fn`/`prev_fn` (Stage 4 semigreedy)
    unchunked (`subbatch_size=None`).
    """
    global _CUDA_UNCHUNKED_MAX_LEN, _CUDA_VAL_UNCHUNKED_MAX_LEN, _CUDA_GRAD_UNCHUNKED_EXPLICIT, _CUDA_VAL_UNCHUNKED_EXPLICIT
    if require_cuda and not _is_cuda_backend():
        return _CUDA_UNCHUNKED_MAX_LEN

    from colabdesign.af import prep as af_prep

    cls = getattr(af_prep, "_af_prep", None)
    if cls is None:
        return 384
    if getattr(cls, "_fbc_cuda_unchunked_patched", False):
        return _CUDA_UNCHUNKED_MAX_LEN

    from .cuda_policy import resolve_unchunked_caps

    vram_gib = _effective_gpu_vram_gib() if max_len is None else 0.0
    grad_cap, val_cap = resolve_unchunked_caps(
        vram_gib,
        max_len=max_len,
        val_max_len=val_max_len,
    )
    effective_val_cap = grad_cap if val_cap is None else val_cap
    if (
        not force_install
        and grad_cap <= 384
        and effective_val_cap <= 384
        and _env_disabled("FREEBINDCRAFT_CUDA_FLASH_CHUNKS")
    ):
        return 384

    def _cuda_prep_model(self, **kwargs):
        validation_only = bool(kwargs.pop("validation_only", False))
        gc_cur = _get_global_config(self._cfg)
        is_bf16 = (
            bool(gc_cur.get("bfloat16", False))
            if isinstance(gc_cur, dict)
            else bool(getattr(gc_cur, "bfloat16", False))
        )
        use_cueq_bf16 = _CUDA_ACTIVE_FLASH_BACKEND in _O2_CUDA_FLASH_BACKENDS and is_bf16
        flash_chunks_on = use_cueq_bf16 and not _env_disabled("FREEBINDCRAFT_CUDA_FLASH_CHUNKS")
        total_len = int(sum(self._lengths))

        if validation_only:
            effective_cap = _cuda_subbatch_threshold(validation_only=True) if use_cueq_bf16 else 384
            if total_len > effective_cap:
                grad_sb: int | None = (
                    _select_cuda_flash_chunk_size(total_len, validation_only=True)
                    if flash_chunks_on
                    else 4
                )
            else:
                grad_sb = None
            fwd_sb: int | None = grad_sb
        else:
            # Resolve forward and gradient caps independently so an explicit lower val_cap
            # (e.g. grad_cap=1024, val_cap=384 at N=700) still chunks fn/prev_fn.
            # Query validation_only=True first so the final threshold call records validation_only=False.
            val_cap_cur = _cuda_subbatch_threshold(validation_only=True) if use_cueq_bf16 else 384
            grad_cap_cur = _cuda_subbatch_threshold(validation_only=False) if use_cueq_bf16 else 384
            if total_len <= grad_cap_cur:
                grad_sb = None
            else:
                grad_sb = (
                    _select_cuda_flash_chunk_size(total_len, validation_only=False)
                    if flash_chunks_on
                    else 4
                )
            if not use_cueq_bf16:
                fwd_sb = None if total_len <= 384 else 4
            elif total_len > grad_cap_cur and not flash_chunks_on:
                # When FREEBINDCRAFT_CUDA_FLASH_CHUNKS=0, keep design models conservatively
                # at stock subbatch_size=4 above grad_cap (no surprise split-band Flash dispatch).
                fwd_sb = 4
            elif total_len <= val_cap_cur:
                fwd_sb = None
            else:
                fwd_sb = (
                    _select_cuda_flash_chunk_size(total_len, validation_only=True)
                    if flash_chunks_on
                    else 4
                )

        needs_rebuild = (
            not hasattr(self, "_model")
            or self._cfg != self._model["runner"].config
            or getattr(self, "_fbc_cuda_subbatch_size", "unset") != grad_sb
            or getattr(self, "_fbc_cuda_fwd_subbatch_size", "unset") != fwd_sb
            or getattr(self, "_fbc_cuda_validation_only", "unset") != validation_only
        )
        if needs_rebuild:
            # Never mutate ColabDesign's shared global CONFIG_MULTIMER singleton in place,
            # and build callables cleanly from private deep-copied configs so policy
            # transitions and split fwd/grad subbatching never alias or drift.
            inputs_dict = getattr(self, "_inputs", None)
            prefix_mask_flag: bool | None = None
            if isinstance(inputs_dict, Mapping) and "seq_mask" in inputs_dict:
                from . import cuda_triattn_sm90

                prefix_mask_flag = cuda_triattn_sm90.is_contiguous_prefix_mask(inputs_dict["seq_mask"])
            base_cfg = self._cfg
            cfg_grad = copy.deepcopy(base_cfg)
            _stamp_cuda_global_config(
                cfg_grad,
                subbatch_size=grad_sb,
                fbc_val_only=validation_only,
                contiguous_prefix_mask=prefix_mask_flag,
            )
            prepared = self._get_model(cfg_grad)
            if fwd_sb != grad_sb:
                cfg_fwd = copy.deepcopy(base_cfg)
                _stamp_cuda_global_config(
                    cfg_fwd,
                    subbatch_size=fwd_sb,
                    fbc_val_only=validation_only,
                    contiguous_prefix_mask=prefix_mask_flag,
                )
                prepared_fwd = self._get_model(cfg_fwd)
                if "fn" in prepared_fwd:
                    prepared["fn"] = prepared_fwd["fn"]
                if "prev_fn" in prepared_fwd:
                    prepared["prev_fn"] = prepared_fwd["prev_fn"]
                if "runner" in prepared_fwd:
                    prepared["_fbc_fwd_runner"] = prepared_fwd["runner"]
            if validation_only and callable(prepared.get("grad_fn")):
                prepared["grad_fn"] = _NonValGradFnProxy(self, base_cfg, grad_sb)
            if "prev_fn" in prepared:
                prepared["_fbc_prev_fn_compiled"] = False
            prepared.pop("_fbc_fori_predict_cache", None)
            prepared.pop("_fbc_single_trunk_scan_cache", None)
            self._cfg = cfg_grad
            self._model = prepared
            self._fbc_cuda_subbatch_size = grad_sb
            self._fbc_cuda_fwd_subbatch_size = fwd_sb
            self._fbc_cuda_validation_only = validation_only
        self._opt = af_prep.copy_dict(self.opt)
        self.restart(**kwargs)

    cls._prep_model = _cuda_prep_model
    cls._fbc_cuda_unchunked_patched = True
    _CUDA_UNCHUNKED_MAX_LEN = grad_cap
    _CUDA_VAL_UNCHUNKED_MAX_LEN = val_cap
    _CUDA_GRAD_UNCHUNKED_EXPLICIT = max_len is not None
    _CUDA_VAL_UNCHUNKED_EXPLICIT = val_max_len is not None
    return grad_cap


def _disable_jax_compilation_cache() -> None:
    try:
        from jax._src import compilation_cache as _cc
        _cc.reset_cache()
    except Exception:
        pass
    try:
        jax.config.update("jax_enable_compilation_cache", False)
    except Exception:
        pass


def enable_cuda_compilation_cache() -> str | None:
    """Enable JAX's persistent, ABI-namespaced, bounded XLA compilation cache on CUDA.

    Decoupled from `--no-fast-kernels` so stock CUDA also benefits from disk caching.
    Respects `JAX_ENABLE_COMPILATION_CACHE=false`, `FREEBINDCRAFT_CUDA_COMPILATION_CACHE=0`,
    programmatic `jax.config.jax_enable_compilation_cache=False`, and any user-configured
    `JAX_COMPILATION_CACHE_DIR` (including remote URIs such as `gs://`). Lowers JAX's
    persistent cache thresholds (`min_compile_time_secs=0`, `min_entry_size_bytes=-1`) on
    non-Metal backends unless explicitly overridden by the user via
    `JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS` / `JAX_PERSISTENT_CACHE_MIN_ENTRY_SIZE_BYTES`
    or disabled via `FREEBINDCRAFT_CUDA_CACHE_THRESHOLDS=0`. Uses a bounded 4 GiB LRU cache
    on the default directory when `filelock` is available so multi-worker campaigns share the
    cache safely without evicting entries from user-managed directories.
    """
    try:
        if jax.default_backend().lower() == "metal":
            return None
    except Exception:
        pass
    if _env_disabled("JAX_ENABLE_COMPILATION_CACHE"):
        return None
    if getattr(jax.config, "jax_enable_compilation_cache", True) is False:
        return None
    if _env_disabled("FREEBINDCRAFT_CUDA_COMPILATION_CACHE"):
        _disable_jax_compilation_cache()
        return None

    has_filelock = importlib.util.find_spec("filelock") is not None
    # Without filelock, JAX's unbounded cache writes without locks; disable on secondary workers
    worker_id = os.environ.get("BINDCRAFT_WORKER_ID", "").strip()
    if not has_filelock and worker_id and worker_id != "0":
        _disable_jax_compilation_cache()
        return None

    existing = (
        os.environ.get("JAX_COMPILATION_CACHE_DIR", "").strip()
        or str(getattr(jax.config, "jax_compilation_cache_dir", "") or "").strip()
    )
    if existing:
        cache_dir = existing
    else:
        xdg = os.environ.get("XDG_CACHE_HOME", "").strip()
        base = xdg if xdg else os.path.join(os.path.expanduser("~"), ".cache")
        jaxlib_v = (_pkg_version("jaxlib") or "unknown").replace("/", "_")
        ops_tag, ops_ver = installed_cueq_ops_jax_version()
        cueq_v = (ops_ver if ops_tag in ("cu12", "none") else f"{ops_tag}-{ops_ver}").replace("/", "_")
        from . import ariax_formers_bridge

        afm_choice, _ = ariax_formers_bridge.resolve_cuda_kernel_backend(cc=_cuda_compute_capability())
        afm_suffix = (
            f"_{ariax_formers_bridge.ariax_formers_cache_tag(platform='cuda')}"
            if afm_choice == "ariax"
            else ""
        )
        cache_dir = os.path.join(base, "freebindcraft", "jax_xla_cache", f"jaxlib-{jaxlib_v}_cueq-{cueq_v}{afm_suffix}")

    is_remote_uri = "://" in cache_dir
    try:
        if not is_remote_uri:
            if existing:
                os.makedirs(cache_dir, exist_ok=True)
            else:
                _ensure_private_dir(os.path.dirname(os.path.dirname(cache_dir)))
                _ensure_private_dir(os.path.dirname(cache_dir))
                _ensure_private_dir(cache_dir)
            if not os.access(cache_dir, os.W_OK):
                return None
        try:
            from jax._src import compilation_cache as _cc
            _cc.reset_cache()
        except Exception:
            pass
        jax.config.update("jax_enable_compilation_cache", True)
        jax.config.update("jax_compilation_cache_dir", cache_dir)
        if not _env_disabled("FREEBINDCRAFT_CUDA_CACHE_THRESHOLDS"):
            # Guard on os.environ directly (not jax.config's default 1.0 / 0) so we lower
            # defaults cleanly while honoring explicit user JAX_* env overrides first.
            if not os.environ.get("JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS", "").strip():
                min_secs: int | float = 0
                raw_secs = os.environ.get("FREEBINDCRAFT_CUDA_CACHE_MIN_COMPILE_SECS", "").strip()
                if raw_secs:
                    try:
                        parsed_secs = float(raw_secs)
                        if parsed_secs >= 0.0 and np.isfinite(parsed_secs):
                            min_secs = int(parsed_secs) if parsed_secs.is_integer() else parsed_secs
                        else:
                            warnings.warn(
                                f"Invalid FREEBINDCRAFT_CUDA_CACHE_MIN_COMPILE_SECS={raw_secs!r}; using 0.",
                                RuntimeWarning,
                            )
                    except ValueError:
                        warnings.warn(
                            f"Invalid FREEBINDCRAFT_CUDA_CACHE_MIN_COMPILE_SECS={raw_secs!r}; using 0.",
                            RuntimeWarning,
                        )
                jax.config.update("jax_persistent_cache_min_compile_time_secs", min_secs)
            if not os.environ.get("JAX_PERSISTENT_CACHE_MIN_ENTRY_SIZE_BYTES", "").strip():
                min_bytes = -1
                raw_bytes = os.environ.get("FREEBINDCRAFT_CUDA_CACHE_MIN_ENTRY_SIZE_BYTES", "").strip()
                if raw_bytes:
                    try:
                        min_bytes = int(raw_bytes)
                    except ValueError:
                        warnings.warn(
                            f"Invalid FREEBINDCRAFT_CUDA_CACHE_MIN_ENTRY_SIZE_BYTES={raw_bytes!r}; using -1.",
                            RuntimeWarning,
                        )
                jax.config.update("jax_persistent_cache_min_entry_size_bytes", min_bytes)
        # Only bound our own default cache directory so we never evict external entries in shared dirs.
        if not existing and has_filelock and "JAX_COMPILATION_CACHE_MAX_SIZE" not in os.environ:
            cur_max = getattr(jax.config, "jax_compilation_cache_max_size", -1)
            if cur_max == -1:
                jax.config.update("jax_compilation_cache_max_size", _DEFAULT_XLA_CACHE_MAX_BYTES)
        return cache_dir
    except Exception:
        return None


_CUDA_LN_SUPPORTED_WIDTHS: tuple[int, ...] = (64, 128, 256, 512)
_CUDA_LN_MAX_I32_ELEMS: int = (1 << 31) - 1


def _is_last_axis_spec(spec, ndim: int, *, allow_empty: bool = False) -> bool:
    """Return True if a Haiku axis/param_axis spec refers solely to the last axis."""
    if spec is None:
        return allow_empty
    if isinstance(spec, (int, np.integer)) and not isinstance(spec, bool):
        return int(spec) in (-1, ndim - 1)
    if isinstance(spec, (tuple, list)):
        if len(spec) == 0:
            return allow_empty
        return (
            len(spec) == 1
            and isinstance(spec[0], (int, np.integer))
            and not isinstance(spec[0], bool)
            and int(spec[0]) in (-1, ndim - 1)
        )
    return False


def active_cuda_layernorm_scope(env: Mapping[str, str] | None = None) -> str:
    """Resolve Pallas BF16 LayerNorm dispatch scope: ``'all'`` (default), ``'val'``, or ``'off'``."""
    environ = os.environ if env is None else env
    raw = str(environ.get("FREEBINDCRAFT_CUDA_LN_SCOPE", "all")).strip().lower()
    if raw in ("", "all"):
        return "all"
    if raw in ("val", "validation", "val_only", "val-only"):
        return "val"
    if raw in _FALSE_VALUES or raw in ("none", "stock", "disabled"):
        return "off"
    warnings.warn(
        f"Invalid FREEBINDCRAFT_CUDA_LN_SCOPE={raw!r}; expected 'all', 'val', or 'off'. Disabling Pallas LN.",
        RuntimeWarning,
    )
    return "off"


def _has_pallas_triton_support() -> bool:
    """Return True iff JAX exposes ``jax.experimental.pallas`` and ``pallas.triton``."""
    try:
        from jax.experimental import pallas as _pl  # noqa: F401
        from jax.experimental.pallas import triton as _pltriton  # noqa: F401
        return True
    except Exception:
        return False


def active_cuda_layernorm_mode(
    fast_kernels: bool = True,
    *,
    allow_interpret: bool = False,
    env: Mapping[str, str] | None = None,
    is_cuda: bool | None = None,
    role: str | None = None,
    device=None,
) -> str:
    """Resolve effective CUDA LayerNorm backend (``'pallas'`` or ``'stock'``).

    Shared single source of truth for LayerNorm dispatch, startup reporting,
    and persistent disk-cache shape marker signatures. Defaults to ``'all'``
    (``FREEBINDCRAFT_CUDA_LN_SCOPE=all``) across both design ``grad_fn`` and
    validation now that Blackwell SM120 backward tuning and Hopper/low-VRAM
    guards are active; set ``FREEBINDCRAFT_CUDA_LN_SCOPE=val`` or ``off`` to
    restrict or disable.
    """
    environ = os.environ if env is None else env
    if (
        not fast_kernels
        or str(environ.get("FREEBINDCRAFT_CUDA_FAST_KERNELS", "1")).strip().lower() in _FALSE_VALUES
        or str(environ.get("FREEBINDCRAFT_CUDA_FUSED_LN", "1")).strip().lower() in _FALSE_VALUES
    ):
        return "stock"
    scope = active_cuda_layernorm_scope(env=environ)
    if scope == "off":
        return "stock"
    if role is not None:
        norm_role = str(role).strip().lower()
        if norm_role in ("design", "grad", "grad_fn", "design_fn") and scope != "all":
            return "stock"
    if is_cuda is False:
        cuda_ok = False
    else:
        # Even when callers pass explicit is_cuda=True, always verify sm_80+ NVIDIA CUDA capability.
        cuda_ok = _is_cuda_device_eligible_for_pallas_ln(device=device)
    if not (cuda_ok or allow_interpret):
        return "stock"
    impl = str(environ.get("FREEBINDCRAFT_CUDA_LN_IMPL", "pallas")).strip().lower()
    if impl in ("", "pallas"):
        if not allow_interpret and not _has_pallas_triton_support():
            return "stock"
        return "pallas"
    return "stock"


def _resolve_input_exec_device(x):
    """Return the single concrete executing JAX device for ``x`` (or active default_device), else None."""
    if isinstance(x, jax.core.Tracer):
        try:
            default_dev = getattr(jax.config, "jax_default_device", None)
            if default_dev is not None and getattr(default_dev, "platform", None) is not None:
                return default_dev
        except Exception:
            pass
        return None
    try:
        devs_fn = getattr(x, "devices", None)
        if callable(devs_fn):
            devs = devs_fn()
            if len(devs) == 1:
                return next(iter(devs))
    except Exception:
        pass
    return None


def cuda_layernorm_forward(
    ln_module,
    x: jnp.ndarray,
    *,
    interpret: bool | None = None,
    require_selftest: bool | None = None,
):
    """Fused single-pass CUDA BF16 LayerNorm via Pallas Triton.

    Preserves ``common_modules.LayerNorm``'s exact Haiku parameter contract
    (``'scale'``, ``'offset'``, vector shape ``(C,)``, ``dtype=float32``,
    ``scale_init``/``offset_init``, and ``_temp_create_scale``/``_temp_create_offset``
    flags). Always uses single-pass centered variance in FP32 (even when AF2
    callers pass ``use_fast_variance=True``) to avoid catastrophic cancellation
    on near-constant high-magnitude BF16 rows. Defaults to ``FREEBINDCRAFT_CUDA_LN_SCOPE=all``
    (active in both design ``grad_fn`` and validation); when set to ``val``,
    dispatches ONLY inside an active ``cuda_layernorm_val_context(True)``.
    Returns ``None`` whenever disabled, ineligible, or failing selftest so
    ``common_modules.LayerNorm`` falls back cleanly to stock.
    """
    scope = active_cuda_layernorm_scope()
    if scope == "off":
        return None
    if scope == "val" and not _CTX_CUDA_PALLAS_LN_VAL_ACTIVE.get():
        return None

    exec_dev = _resolve_input_exec_device(x) if interpret is not True else None
    if (
        active_cuda_layernorm_mode(
            fast_kernels=True,
            allow_interpret=(interpret is True),
            device=exec_dev,
        )
        != "pallas"
    ):
        return None

    if not hasattr(x, "dtype") or x.dtype != jnp.bfloat16 or x.ndim < 2:
        return None

    c = int(x.shape[-1])
    if c not in _CUDA_LN_SUPPORTED_WIDTHS:
        return None

    m = math.prod(int(dim) for dim in x.shape[:-1])
    if m <= 0 or m * c > _CUDA_LN_MAX_I32_ELEMS:
        return None

    if not _is_last_axis_spec(getattr(ln_module, "axis", None), x.ndim, allow_empty=False):
        return None

    create_scale = bool(getattr(ln_module, "_temp_create_scale", False))
    create_offset = bool(getattr(ln_module, "_temp_create_offset", False))
    if (create_scale or create_offset) and not _is_last_axis_spec(
        getattr(ln_module, "param_axis", (-1,)), x.ndim, allow_empty=True
    ):
        return None

    try:
        eps = float(ln_module.eps)
    except (AttributeError, TypeError, ValueError):
        return None
    if not math.isfinite(eps) or eps <= 0.0:
        return None

    from . import pallas_ln_cuda

    use_interpret = pallas_ln_cuda.resolve_interpret_mode(interpret)
    do_selftest = (not use_interpret) if require_selftest is None else bool(require_selftest)
    if do_selftest and not pallas_ln_cuda.cuda_pallas_ln_selftest_ok(device=exec_dev):
        return None

    import haiku as hk

    param_shape = (c,)
    scale = None
    offset = None
    if create_scale:
        scale = hk.get_parameter("scale", param_shape, jnp.float32, init=ln_module.scale_init)
    if create_offset:
        offset = hk.get_parameter("offset", param_shape, jnp.float32, init=ln_module.offset_init)

    return pallas_ln_cuda.pallas_layernorm_bf16(
        x, scale=scale, offset=offset, eps=eps, interpret=use_interpret
    )


def enable_cuda_fused_layernorm(*, require_cuda: bool = True, interpret: bool | None = None) -> bool:
    """Route eligible AF2 ``common_modules.LayerNorm`` calls to Pallas Triton BF16 LayerNorm.

    Fails closed (no-op returning False) on Apple Metal, CPU, non-CUDA GPUs, or
    when disabled via ``FREEBINDCRAFT_CUDA_FAST_KERNELS=0`` / ``FREEBINDCRAFT_CUDA_FUSED_LN=0``.
    """
    allow_interp = (not require_cuda) and (interpret is True)
    if active_cuda_layernorm_mode(fast_kernels=True, allow_interpret=allow_interp) != "pallas":
        return False

    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import common_modules

    cls = getattr(common_modules, "LayerNorm", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_ln_patched", False):
        return False
    if getattr(cls, "_fbc_cuda_ln_patched", False):
        return True

    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, "__wrapped__", orig_call)

    def _patched_cuda_ln_call(self, x):
        out = cuda_layernorm_forward(self, x, interpret=interpret)
        if out is not None:
            return out
        return orig_unbound(self, x)

    cls.__call__ = hk_module.wrap_method("__call__", _patched_cuda_ln_call, lambda c=cls: c)
    cls._fbc_cuda_ln_patched = True
    return True


def active_cuda_fused_transition_mode(
    fast_kernels: bool = True,
    *,
    allow_interpret: bool = False,
    env: Mapping[str, str] | None = None,
    is_cuda: bool | None = None,
    device=None,
) -> str:
    """Resolve effective CUDA ``modules.Transition`` mode (``'pallas_mode_a'``, ``'flat_2d'``, or ``'stock'``)."""
    from . import pallas_transition_cuda

    return pallas_transition_cuda.active_cuda_fused_transition_mode(
        fast_kernels=fast_kernels,
        allow_interpret=allow_interpret,
        env=env,
        is_cuda=is_cuda,
        device=device,
    )


def enable_cuda_fused_transition(
    *,
    require_cuda: bool = True,
    interpret: bool | None = None,
    require_selftest: bool | None = None,
) -> bool:
    """Route eligible AF2 ``modules.Transition`` calls to Mode-A Pallas Triton with flat-2D fallback.

    Idempotently patches ``colabdesign.af.alphafold.model.modules.Transition.__call__``
    (shared by both monomer ``modules`` and multimer ``modules_multimer``).
    Fails closed (no-op returning False) on non-CUDA backends or when disabled via
    ``FREEBINDCRAFT_CUDA_FAST_KERNELS=0`` / ``FREEBINDCRAFT_CUDA_FUSED_TRANSITION=0``.
    """
    allow_interp = (not require_cuda) and (interpret is True)
    if active_cuda_fused_transition_mode(fast_kernels=True, allow_interpret=allow_interp) == "stock":
        return False

    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules
    from . import pallas_transition_cuda

    cls = getattr(modules, "Transition", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_trans_patched", False):
        return False
    if getattr(cls, "_fbc_cuda_trans_patched", False):
        return True

    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, "__wrapped__", orig_call)

    def _patched_cuda_trans_call(self, act, mask):
        out = pallas_transition_cuda.cuda_transition_forward(
            self,
            act,
            mask,
            interpret=interpret,
            require_selftest=require_selftest,
        )
        if out is not None:
            return out
        return orig_unbound(self, act, mask)

    cls.__call__ = hk_module.wrap_method("__call__", _patched_cuda_trans_call, lambda c=cls: c)
    cls._fbc_cuda_trans_patched = True
    return True


def enable_cuda_fast_kernels() -> dict:
    """Enable accelerated CUDA AF2 kernels automatically on supported NVIDIA GPUs.

    Persistent XLA disk caching is enabled first (and independently of the fast-kernel
    kill switch) so self-tests and subsequent runs share cached compilations cleanly.
    Set `FREEBINDCRAFT_CUDA_FAST_KERNELS=0` (or pass `--no-fast-kernels`) to disable
    all accelerated CUDA kernel patches and restore stock ColabDesign ops.
    """
    enabled: dict = {}
    if not _is_cuda_backend():
        return enabled

    # Always configure persistent XLA compilation cache BEFORE any self-test JITs
    cache_dir = enable_cuda_compilation_cache()
    if cache_dir:
        enabled["xla_cache"] = True

    # Under opt-in cuda_async + PREALLOCATE=false, raise the default mempool release
    # threshold from 0 to the worker VRAM budget to avoid +2.5-5% unmap/re-fault storms.
    from . import af2_weights_bf16, cuda_mempool

    if cuda_mempool.is_cuda_async_allocator_active():
        raw_thr = str(os.environ.get(cuda_mempool.CUDA_ASYNC_RELEASE_THRESHOLD_ENV, "") or "").strip()
        if raw_thr.isdigit() and int(raw_thr) > 1:
            cuda_mempool.configure_cuda_async_mempool_release_threshold()
        else:
            eff_gib = _effective_gpu_vram_gib()
            cuda_mempool.configure_cuda_async_mempool_release_threshold(
                threshold_bytes=int(eff_gib * (1024.0 ** 3)) if eff_gib > 0.0 else None
            )

    # Install idempotent BF16 Evoformer weight residency & direct-np.load patches.
    try:
        af2_weights_bf16.install_bf16_weight_residency_patches()
    except Exception:
        pass

    global _CUDA_ACTIVE_FLASH_BACKEND
    if _env_disabled("FREEBINDCRAFT_CUDA_FAST_KERNELS"):
        from . import af2_kernels_pallas, ariax_formers_bridge, val_scan

        ariax_formers_bridge.set_cuda_ariax_active(False, "fast_kernels_disabled")
        ariax_formers_bridge.unpatch_colabdesign_plugin_if_active()
        _CUDA_ACTIVE_FLASH_BACKEND = None
        af2_kernels_pallas.reset_pallas_validation_state()
        val_scan.set_val_single_trunk_scan_active(False)
        return enabled

    # Primary v3.0.0 path: ariax-formers native CUDA Evoformer + StructureModule engine
    # (sm_80, sm_86, sm_89, sm_90a, sm_120a) with automatic fallback to FreeBindCraft's
    # v2.8 cuEquivariance+Pallas stack on unsupported architectures (e.g., B200 sm_100a)
    # or when --kernel-backend legacy is requested.
    from . import ariax_formers_bridge

    ariax_res = ariax_formers_bridge.activate_cuda_ariax_formers(cc=_cuda_compute_capability())
    if ariax_res.get("active"):
        _CUDA_ACTIVE_FLASH_BACKEND = "ariax_formers"
        enabled["ariax_formers"] = ariax_res.get("version") or True
        enabled["flash_attn"] = "ariax_formers"
        enabled["kernel_backend"] = "ariax"
        if ariax_res.get("arch"):
            enabled["ariax_arch"] = ariax_res["arch"]
        if ariax_res.get("external_tape"):
            enabled["external_tape"] = True

        from .af2_graph_patches import enable_af2_graph_patches

        # Keep pure-JAX graph pruning (extra_msa_skip, template_zero_skip, dead PRNG,
        # dead dropout) while suppressing af2_sm_patches so ariax-formers owns SM natively.
        graph_enabled = enable_af2_graph_patches(include_fast_opm=False, skip_sm_opt=True)
        if graph_enabled:
            enabled.update(graph_enabled)

        # Preserve FreeBindCraft's VRAM-tiered unchunked caps & fbc_val_only tagging.
        if not _env_disabled("FREEBINDCRAFT_CUDA_UNCHUNKED_PREP"):
            max_len = enable_cuda_unchunked_prep(force_install=True)
            if max_len > 384:
                enabled["unchunked_prep"] = max_len
            if not _env_disabled("FREEBINDCRAFT_CUDA_FLASH_CHUNKS"):
                enabled["flash_chunks"] = True
        else:
            enable_cuda_unchunked_prep(max_len=384, val_max_len=384, force_install=True)

        from . import af2_kernels_pallas, val_scan

        af2_kernels_pallas.reset_pallas_validation_state()
        if val_scan.enable_val_single_trunk_scan(require_cuda=True):
            enabled["val_scan"] = True
        return enabled

    flash_backend = None
    if not _env_disabled("FREEBINDCRAFT_CUDA_FLASH_ATTN"):
        flash_backend = enable_cuda_flash_attention()
        if flash_backend:
            enabled["flash_attn"] = flash_backend

    if not _env_disabled("FREEBINDCRAFT_CUDA_TRI_MUL"):
        if enable_cuda_tri_mul():
            enabled["tri_mul"] = True

    if active_cuda_layernorm_mode(fast_kernels=True) == "pallas":
        if enable_cuda_fused_layernorm():
            enabled["fused_ln"] = "pallas"

    trans_mode = active_cuda_fused_transition_mode(fast_kernels=True)
    if trans_mode != "stock":
        if enable_cuda_fused_transition():
            enabled["fused_transition"] = trans_mode

    if (
        not _env_disabled("FREEBINDCRAFT_AF2_GRAPH_PATCHES")
        and not _env_disabled("FREEBINDCRAFT_CUDA_FAST_OPM")
        and not _env_disabled("FREEBINDCRAFT_FAST_OPM")
    ):
        if enable_cuda_fast_opm():
            enabled["fast_opm"] = True

    from .af2_graph_patches import enable_af2_graph_patches

    graph_enabled = enable_af2_graph_patches(include_fast_opm=False)
    if graph_enabled:
        enabled.update(graph_enabled)

    # Only raise ColabDesign's subbatch threshold or enable flash-safe chunks under true
    # O(N^2) cuEquivariance; JAX's cuDNN wrapper broadcasts [N, H, N, N] biases, so keep
    # stock 384 / subbatch_size=4 under cuDNN. Always install `_cuda_prep_model` on CUDA
    # (at stock 384/384 caps when cuEq is inactive) so `fbc_val_only` role stamping works
    # independently of FlashAttention / unchunked-prep toggles.
    prep_installed = False
    if flash_backend == "cueq_tri_attn":
        if not _env_disabled("FREEBINDCRAFT_CUDA_UNCHUNKED_PREP"):
            max_len = enable_cuda_unchunked_prep(force_install=True)
            prep_installed = True
            if max_len > 384:
                enabled["unchunked_prep"] = max_len
            if not _env_disabled("FREEBINDCRAFT_CUDA_FLASH_CHUNKS"):
                enabled["flash_chunks"] = True
        elif not _env_disabled("FREEBINDCRAFT_CUDA_FLASH_CHUNKS"):
            enable_cuda_unchunked_prep(max_len=384, force_install=True)
            prep_installed = True
            enabled["flash_chunks"] = True
    if not prep_installed:
        enable_cuda_unchunked_prep(max_len=384, val_max_len=384, force_install=True)

    from . import af2_kernels_pallas, val_scan

    if val_scan.enable_val_single_trunk_scan(require_cuda=True):
        enabled["val_scan"] = True

    val_enabled = af2_kernels_pallas.enable_pallas_validation_kernels(
        require_cuda=True,
        tri_mul_hook_active=bool(enabled.get("tri_mul")),
    )
    if val_enabled:
        enabled.update(val_enabled)

    from . import af2_remat_policy

    remat_mode = af2_remat_policy.enable_af2_remat_policy_if_opted_in()
    if remat_mode is not None:
        enabled["remat_policy"] = remat_mode

    return enabled
