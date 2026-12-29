# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Multi-GPU / Apple Silicon campaign planning, supervision, and single-owner finalization.

Multi-GPU setting nomenclature and unified memory capping:
  - auto_multi_gpu / --auto-multi-gpu / --no-auto-multi-gpu / BINDCRAFT_AUTO_MULTI_GPU
  - gpu_ids / --gpu-ids / BINDCRAFT_GPU_IDS
  - design_workers / --design-workers / BINDCRAFT_DESIGN_WORKERS
  - workers_per_gpu / --workers-per-gpu / BINDCRAFT_WORKERS_PER_GPU
  - max_workers_per_gpu / --max-workers-per-gpu / BINDCRAFT_MAX_WORKERS_PER_GPU
  - worker_launch_stagger / --worker-launch-stagger / BINDCRAFT_WORKER_LAUNCH_STAGGER
  - gpu_memory_cap / --gpu-memory-cap / BINDCRAFT_GPU_MEMORY_CAP

Pure Python standard library only so the coordinator never imports JAX/PyTorch
and never calls ``cuInit`` or Metal runtime initialization in the parent process
before pinning devices and exporting memory budgets.
"""
from __future__ import annotations

from collections.abc import Mapping
import importlib.util
import json
import math
import os
from pathlib import Path
import platform
import re
import signal
import subprocess
import sys
import threading
import time
import warnings


def _load_contract_constants():
    """Load shared tier/cap constants from sibling contracts.py without heavy imports."""
    contracts_path = Path(__file__).resolve().with_name("contracts.py")
    if contracts_path.is_file():
        try:
            spec = importlib.util.spec_from_file_location("_bindcraft_contracts_dw", contracts_path)
            if spec is not None and spec.loader is not None:
                mod = importlib.util.module_from_spec(spec)
                sys.modules[spec.name] = mod
                spec.loader.exec_module(mod)
                return (
                    float(mod.DEFAULT_CUDA_GPU_MEMORY_CAP),
                    float(mod.DEFAULT_METAL_GPU_MEMORY_CAP),
                    float(mod.MAX_METAL_GPU_MEMORY_CAP),
                    tuple(mod.CUDA_UNCHUNKED_TIERS_GIB),
                    tuple(mod.CUDA_VAL_UNCHUNKED_TIERS_GIB),
                    tuple(mod.CUDA_FLASH_CHUNK_SIZES),
                    mod.recommended_cuda_unchunked_max_len,
                    mod.recommended_cuda_val_unchunked_max_len,
                    mod.recommended_cuda_flash_chunk_size,
                    mod.cuda_expanded_tiers_allowed,
                    mod.effective_design_lru_slots,
                )
        except Exception:
            pass
    fallback_legacy_tiers = ((14.5, 512), (22.0, 768), (42.0, 1024), (68.0, 1280))
    fallback_tiers = (
        (10.5, 448),
        (14.5, 512),
        (17.0, 640),
        (22.0, 768),
        (34.5, 960),
        (42.0, 1024),
        (68.0, 1280),
    )
    fallback_val_tiers = ((10.0, 640), (15.0, 1024), (28.0, 1280), (48.0, 1536), (68.0, 2048))
    fallback_chunk_sizes = (32, 64, 128)

    def _fallback_max_len(effective_vram_gib: float, *, allow_expanded: bool = True) -> int:
        if math.isnan(effective_vram_gib) or effective_vram_gib <= 0.0:
            return 384
        tiers = fallback_tiers if allow_expanded else fallback_legacy_tiers
        for threshold_gib, max_len in reversed(tiers):
            if effective_vram_gib >= threshold_gib:
                return max_len
        return 384

    def _fallback_val_max_len(effective_vram_gib: float) -> int:
        if math.isnan(effective_vram_gib) or effective_vram_gib <= 0.0:
            return 384
        for threshold_gib, max_len in reversed(fallback_val_tiers):
            if effective_vram_gib >= threshold_gib:
                return max_len
        return 384

    def _fallback_flash_chunk(total_len: int, effective_vram_gib: float) -> int:
        n = max(1, int(total_len))
        vram = float(effective_vram_gib)
        if math.isnan(vram) or vram <= 0.0:
            return 32
        base_gib = 3.5 + (18432.0 * n * n) / float(1024 ** 3)
        headroom_gib = vram - base_gib
        if headroom_gib >= 12.0 and n <= 1536 and vram >= 22.0:
            return 128
        if n > 576 and vram < 17.0:
            return 32
        if headroom_gib >= 4.5 and n <= 2048 and vram >= 10.0:
            return 64
        return 32

    def _fallback_expanded_allowed(environ=None, *, workers_per_gpu=None, mps_active=None, **_kw) -> bool:
        if workers_per_gpu is not None and int(workers_per_gpu) > 1:
            return False
        if mps_active is not None:
            return not bool(mps_active)
        env_map = os.environ if environ is None else environ
        if sys.platform != "darwin" and (
            str(env_map.get("CUDA_MPS_PIPE_DIRECTORY", "") or "").strip()
            or str(env_map.get("CUDA_MPS_LOG_DIRECTORY", "") or "").strip()
        ):
            return False
        return True

    def _fallback_effective_design_slots(
        base_design_slots: int,
        *,
        effective_vram_gib: float | None = None,
        max_total_len: int | None = None,
        backend: str | None = None,
    ) -> int:
        slots = max(1, int(base_design_slots))
        if slots <= 1 or effective_vram_gib is None or max_total_len is None:
            return slots
        if backend is not None and str(backend).strip().lower() not in ("gpu", "cuda"):
            return slots
        vram = float(effective_vram_gib)
        if not math.isfinite(vram) or vram <= 0.0 or vram >= 42.0:
            return slots
        if int(max_total_len) > _fallback_max_len(vram, allow_expanded=False):
            return 1
        return slots

    return (
        0.85,
        0.75,
        0.90,
        fallback_tiers,
        fallback_val_tiers,
        fallback_chunk_sizes,
        _fallback_max_len,
        _fallback_val_max_len,
        _fallback_flash_chunk,
        _fallback_expanded_allowed,
        _fallback_effective_design_slots,
    )


(
    DEFAULT_CUDA_GPU_MEMORY_CAP,
    DEFAULT_METAL_GPU_MEMORY_CAP,
    MAX_METAL_GPU_MEMORY_CAP,
    CUDA_UNCHUNKED_TIERS_GIB,
    CUDA_VAL_UNCHUNKED_TIERS_GIB,
    CUDA_FLASH_CHUNK_SIZES,
    recommended_cuda_unchunked_max_len,
    recommended_cuda_val_unchunked_max_len,
    recommended_cuda_flash_chunk_size,
    cuda_expanded_tiers_allowed,
    effective_design_lru_slots,
) = _load_contract_constants()

_METAL_POLICY_MOD = None
_METAL_MEM_POLICY_MOD = None


def _load_metal_execution_policy():
    """Load pure-stdlib metal_execution_policy.py as the single Metal working-set formula owner."""
    global _METAL_POLICY_MOD
    if _METAL_POLICY_MOD is not None:
        return _METAL_POLICY_MOD
    policy_path = (
        Path(__file__).resolve().parents[1]
        / "installation"
        / "colabdesign-metal"
        / "metal_execution_policy.py"
    )
    if policy_path.is_file():
        spec = importlib.util.spec_from_file_location("_bindcraft_metal_policy_dw", policy_path)
        if spec is not None and spec.loader is not None:
            mod = importlib.util.module_from_spec(spec)
            sys.modules[spec.name] = mod
            spec.loader.exec_module(mod)
            _METAL_POLICY_MOD = mod
            return _METAL_POLICY_MOD
    return None


def _load_metal_memory_policy():
    """Load sibling pure-stdlib metal_memory_policy.py without importing functions/__init__.py."""
    global _METAL_MEM_POLICY_MOD
    if _METAL_MEM_POLICY_MOD is not None:
        return _METAL_MEM_POLICY_MOD
    mem_path = Path(__file__).resolve().with_name("metal_memory_policy.py")
    if mem_path.is_file():
        spec = importlib.util.spec_from_file_location("_bindcraft_metal_memory_policy_dw", mem_path)
        if spec is not None and spec.loader is not None:
            mod = importlib.util.module_from_spec(spec)
            sys.modules[spec.name] = mod
            spec.loader.exec_module(mod)
            _METAL_MEM_POLICY_MOD = mod
            return _METAL_MEM_POLICY_MOD
    return None

DESIGN_ACTIVATION_BYTES_PER_RESIDUE_PAIR = 38000
DESIGN_MODEL_RESIDENT_GB = 5.5
# Verified BF16 Evoformer/extra-MSA/template-pair weight savings across 7 cached AF2 models
# (5 multimer + 2 monomer): 7 * 180,774,912 B = 1.1785 GiB (~1.1-1.3 GiB).
BF16_EVOFORMER_WEIGHT_SAVINGS_GB = 1.18
DESIGN_MEMORY_SAFETY_FACTOR = 2.0
GPU_MEMORY_HEADROOM_GB = 4.0
CUDA_DRIVER_FLOOR_GB = 1.0
CUDA_CONTEXT_NON_BFC_GB = 0.75
TMOL_WORKER_VRAM_GB = 1.5
OPENMM_WORKER_VRAM_GB = 1.2
OMM_CUDA_RELAX_VRAM_GB = 0.5
METAL_TMOL_HELPER_GB = 1.5
METAL_OPENMM_HELPER_GB = 1.0
METAL_MIN_PACKING_RAM_GB = 36.0
METAL_AUTO_MIN_RAM_GB = 96.0
METAL_AUTO_MAX_RESIDUES = 160
CUDA_MID_VRAM_TIER_GB = 40.0
CUDA_LARGE_VRAM_TIER_GB = 70.0
MIN_XLA_MEM_FRACTION = 0.10
TIER_SAFETY_MARGIN_GB = 0.25
PACK_FIT_SLACK = 0.10
MAXIMUM_WORKERS_PER_GPU = 8
AUTOMATIC_WORKERS_PER_GPU = 4
DEFAULT_WORKERS_PER_GPU = 1
HOST_MEMORY_PER_WORKER_GB = 6.0
TMOL_HOST_MEMORY_PER_WORKER_GB = 8.0
MAX_THREADS_PER_WORKER = 16
PACKED_LAUNCH_STAGGER_SECONDS = 0.0
AUTO_PACKED_LAUNCH_STAGGER_SECONDS = 20.0
AUTO_PACK_GAIN_THRESHOLD_K2 = 0.15
AUTO_PACK_GAIN_THRESHOLD_K3_PLUS = 0.10
CHUNKING_SLOWDOWN_FACTOR = 3.7

_FALSE_ENV_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})
_TRUE_ENV_VALUES = frozenset({"1", "true", "t", "yes", "y", "on"})
_ENFORCEABLE_XLA_ALLOCATORS = frozenset({"", "default", "bfc"})

XLA_FRACTION_ENV_VARS = (
    "XLA_PYTHON_CLIENT_MEM_FRACTION",
    "XLA_CLIENT_MEM_FRACTION",
)
XLA_MEMORY_ENV_VARS = (
    "XLA_PYTHON_CLIENT_MEM_FRACTION",
    "XLA_CLIENT_MEM_FRACTION",
    "XLA_PYTHON_CLIENT_PREALLOCATE",
    "XLA_CLIENT_PREALLOCATE",
)
XLA_ALLOCATOR_ENV_VARS = (
    "XLA_PYTHON_CLIENT_ALLOCATOR",
    "XLA_CLIENT_ALLOCATOR",
)
_THREAD_CAP_ENV_VARS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "RAYON_NUM_THREADS",
)

_CUDA_DISCOVERY_SNIPPET = """
import ctypes, importlib.util, json, sys
try:
    driver = ctypes.CDLL("libcuda.so.1")
    if driver.cuInit(0) != 0:
        sys.exit(1)
    count = ctypes.c_int()
    if driver.cuDeviceGetCount(ctypes.byref(count)) != 0:
        sys.exit(1)
    has_cueq = bool(
        importlib.util.find_spec("cuequivariance_jax") is not None
        and importlib.util.find_spec("cuequivariance_ops_jax") is not None
    )
    has_ariax_formers = bool(importlib.util.find_spec("ariax_formers") is not None)
    total_mem_fn = getattr(driver, "cuDeviceTotalMem_v2", None) or getattr(driver, "cuDeviceTotalMem", None)
    if total_mem_fn is not None:
        total_mem_fn.argtypes = [ctypes.POINTER(ctypes.c_size_t), ctypes.c_int]
        total_mem_fn.restype = ctypes.c_int
    devices = []
    for ordinal in range(count.value):
        dev = ctypes.c_int()
        blob = (ctypes.c_char * 16)()
        if driver.cuDeviceGet(ctypes.byref(dev), ordinal) != 0 or driver.cuDeviceGetUuid(blob, dev) != 0:
            sys.exit(1)
        h = blob.raw.hex()
        uuid = "GPU-" + "-".join((h[:8], h[8:12], h[12:16], h[16:20], h[20:]))
        def _attr(code, default=0):
            val = ctypes.c_int()
            return int(val.value) if driver.cuDeviceGetAttribute(ctypes.byref(val), code, dev) == 0 else default
        total_gb = 0.0
        if total_mem_fn is not None:
            mem_bytes = ctypes.c_size_t()
            if total_mem_fn(ctypes.byref(mem_bytes), dev) == 0 and mem_bytes.value > 0:
                total_gb = float(mem_bytes.value) / (1024.0 ** 3)
        devices.append({
            "uuid": uuid,
            "cc_major": _attr(75, 0),
            "cc_minor": _attr(76, 0),
            "sm_count": _attr(16, 0),
            "compute_mode": _attr(20, None),
            "total_gb": total_gb,
            "has_cueq_pkg": has_cueq,
            "has_ariax_formers_pkg": has_ariax_formers,
        })
    print(json.dumps(devices))
except Exception:
    sys.exit(1)
"""

_METAL_PROBE_SNIPPET = """
import ctypes, importlib.util, json, os, sys
sg_opt_in = (
    os.environ.get("FREEBINDCRAFT_METAL_SIMDGROUP_FLASH", "").strip().lower() in ("1", "true", "yes", "on")
    or os.environ.get("METALJAX_FORCE_SIMDGROUP_FLASH") == "1"
)
info = {
    "recommended_working_set_gb": None,
    "metal_fbc_caps": None,
    "has_metal_nax": False,
    "has_metal_r2_nax": False,
    "has_metal_simdgroup_flash": False,
    "metal_simdgroup_opt_in": sg_opt_in,
    "has_metal_flash": False,
    "has_metal_o2_dbias": False,
    "has_metal_native_batched_ffi": False,
    "has_metal_super_kernels": False,
    "has_metal_wave5_kernels": False,
}
try:
    objc = ctypes.CDLL("/usr/lib/libobjc.A.dylib")
    metal = ctypes.CDLL("/System/Library/Frameworks/Metal.framework/Metal")
    metal.MTLCreateSystemDefaultDevice.restype = ctypes.c_void_p
    dev = metal.MTLCreateSystemDefaultDevice()
    if dev:
        objc.sel_registerName.argtypes = [ctypes.c_char_p]
        objc.sel_registerName.restype = ctypes.c_void_p
        sel = objc.sel_registerName(b"recommendedMaxWorkingSetSize")
        msg = ctypes.CFUNCTYPE(ctypes.c_uint64, ctypes.c_void_p, ctypes.c_void_p)(
            ("objc_msgSend", objc)
        )
        rws = int(msg(dev, sel))
        if rws > 0:
            info["recommended_working_set_gb"] = rws / (1024.0 ** 3)
except Exception:
    pass
cand_paths = []
env_p = os.environ.get("METALJAX_PLUGIN_PATH", "").strip()
if env_p:
    cand_paths.append(env_p)
for mod_name in ("metaljax", "jax_plugins.metal"):
    try:
        spec = importlib.util.find_spec(mod_name)
    except Exception:
        spec = None
    if spec and spec.submodule_search_locations:
        for base in spec.submodule_search_locations:
            for root, _dirs, files in os.walk(base):
                if "libmetal_pjrt_native.dylib" in files:
                    cand_paths.append(os.path.join(root, "libmetal_pjrt_native.dylib"))
for p in cand_paths:
    if os.path.isfile(p):
        try:
            lib = ctypes.CDLL(p)
            abi_fn = getattr(lib, "metaljax_fbc_kernels_abi", None)
            if abi_fn is not None:
                abi_fn.argtypes = []
                abi_fn.restype = ctypes.c_uint32
                caps = int(abi_fn())
                has_nax = (caps & 0x12) == 0x12
                has_r2_nax = (caps & 0x1a) == 0x1a
                has_sg = (caps & 0x30) == 0x30
                info["metal_fbc_caps"] = caps
                info["has_metal_nax"] = has_nax
                info["has_metal_r2_nax"] = has_r2_nax
                info["has_metal_simdgroup_flash"] = has_sg
                info["has_metal_flash"] = has_nax or (has_sg and sg_opt_in)
                info["has_metal_o2_dbias"] = (caps & 0x40) != 0
                info["has_metal_native_batched_ffi"] = (caps & 0x80) != 0
                info["has_metal_super_kernels"] = (caps & 0x100) != 0
                info["has_metal_wave5_kernels"] = (caps & 0x200) != 0
                break
        except Exception:
            continue
print(json.dumps(info))
"""


def _env_is_disabled(name: str, environ: dict | None = None) -> bool:
    env = os.environ if environ is None else environ
    return (env.get(name, "1") or "1").strip().lower() in _FALSE_ENV_VALUES


def _env_is_truthy(name: str, environ: dict | None = None) -> bool:
    env = os.environ if environ is None else environ
    return (env.get(name) or "").strip().lower() in _TRUE_ENV_VALUES


def has_explicit_xla_memory_env(environ: dict | None = None) -> bool:
    """Return True if any legacy XLA memory env var (fraction or preallocate) is set."""
    env = os.environ if environ is None else environ
    return any(key in env for key in XLA_MEMORY_ENV_VARS)


def has_explicit_xla_fraction_env(environ: dict | None = None) -> bool:
    """Return True if an explicit XLA memory fraction env var is set.

    Unlike ``has_explicit_xla_memory_env``, setting ``XLA_PYTHON_CLIENT_PREALLOCATE=false``
    alone does NOT count as an explicit fraction override.
    """
    env = os.environ if environ is None else environ
    return any(bool((env.get(key) or "").strip()) for key in XLA_FRACTION_ENV_VARS)


def explicit_xla_fraction_value(environ: dict | None = None) -> float | None:
    """Parse explicit XLA memory fraction from env, or return None if unset/invalid."""
    env = os.environ if environ is None else environ
    for key in XLA_FRACTION_ENV_VARS:
        raw = (env.get(key) or "").strip()
        if raw:
            try:
                val = float(raw)
                if math.isfinite(val) and 0.0 < val <= 1.0:
                    return val
            except ValueError:
                continue
    return None


def xla_allocator_is_platform(environ: dict | None = None) -> bool:
    """Return True when XLA's platform allocator is selected."""
    env = os.environ if environ is None else environ
    for key in XLA_ALLOCATOR_ENV_VARS:
        if (env.get(key) or "").strip().lower() == "platform":
            return True
    return False


def xla_allocator_is_unenforceable(environ: dict | None = None) -> bool:
    """Return True when active XLA/TF allocator settings defeat BFC memory fraction limits.

    Detects non-BFC allocators (``platform``, ``cuda_async``, ``vmm``, ``address``) and
    ``TF_FORCE_UNIFIED_MEMORY=1``.
    """
    env = os.environ if environ is None else environ
    for key in XLA_ALLOCATOR_ENV_VARS:
        val = (env.get(key) or "").strip().lower()
        if val not in _ENFORCEABLE_XLA_ALLOCATORS:
            return True
    if _env_is_truthy("TF_FORCE_UNIFIED_MEMORY", env):
        return True
    return False


def set_xla_mem_fraction_env(env: dict, fraction: float) -> None:
    """Set XLA_PYTHON_CLIENT_MEM_FRACTION while stripping XLA_CLIENT_MEM_FRACTION.

    Pinned jaxlib rejects having both fraction variables defined simultaneously.
    """
    env.pop("XLA_CLIENT_MEM_FRACTION", None)
    env.pop("XLA_PYTHON_CLIENT_MEM_FRACTION", None)
    env["XLA_PYTHON_CLIENT_MEM_FRACTION"] = f"{float(fraction):.3f}"


def _parse_optional_positive_int_env(env: dict, key: str) -> int | None:
    raw = (env.get(key) or "").strip()
    if not raw:
        return None
    try:
        val = int(raw)
        return val if val > 0 else None
    except ValueError:
        return None


def running_as_design_worker() -> bool:
    return "BINDCRAFT_WORKER_ID" in os.environ


def coordinator_pid_alive() -> bool:
    raw = (os.environ.get("BINDCRAFT_COORDINATOR_PID") or "").strip()
    if not raw.isdigit() or int(raw) <= 0:
        return False
    try:
        os.kill(int(raw), 0)
        return True
    except PermissionError:
        return True
    except OSError:
        return False


def validate_managed_worker_env(campaign_state) -> tuple[int, int, str]:
    """Validate that ``BINDCRAFT_WORKER_ID`` belongs to a live coordinator invocation."""
    raw_id = (os.environ.get("BINDCRAFT_WORKER_ID") or "").strip()
    raw_count = (os.environ.get("BINDCRAFT_WORKER_COUNT") or "1").strip()
    inv_id = (os.environ.get("BINDCRAFT_INVOCATION_ID") or "").strip()

    wcount = int(raw_count) if (raw_count.isdigit() and int(raw_count) >= 1) else 0
    wid = int(raw_id) if raw_id.isdigit() else -1
    if wid < 0 or wcount < 1 or wid >= wcount:
        raise RuntimeError(
            f"Invalid BINDCRAFT_WORKER_ID={raw_id!r} for BINDCRAFT_WORKER_COUNT={raw_count!r}"
        )
    if not coordinator_pid_alive():
        raise RuntimeError(
            "BINDCRAFT_WORKER_ID is set without a live BINDCRAFT_COORDINATOR_PID; "
            "unset BINDCRAFT_WORKER_* environment variables before launching a standalone run."
        )
    if not inv_id:
        raise RuntimeError(
            "BINDCRAFT_WORKER_ID is set without BINDCRAFT_INVOCATION_ID; "
            "unset BINDCRAFT_WORKER_* environment variables before launching a standalone run."
        )
    state = campaign_state.read()
    if state.get("invocation_id") != inv_id or state.get("status") != "running":
        raise RuntimeError(
            "BINDCRAFT_WORKER_ID does not match an active running campaign invocation "
            f"(expected {inv_id!r}, found invocation={state.get('invocation_id')!r}, "
            f"status={state.get('status')!r})."
        )
    return wid, wcount, inv_id


def _parse_bool(value, name: str) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        norm = value.strip().lower()
        if norm in {"1", "true", "yes", "on"}:
            return True
        if norm in {"0", "false", "no", "off"}:
            return False
    raise ValueError(f"{name} must be a boolean (true/false), got {value!r}")


def _parse_positive_int(value, name: str) -> int:
    if isinstance(value, (bool, float)):
        raise ValueError(f"{name} must be a positive integer, got {value!r}")
    try:
        parsed = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a positive integer, got {value!r}") from exc
    if parsed < 1:
        raise ValueError(f"{name} must be a positive integer, got {value!r}")
    return parsed


def _parse_workers_per_gpu(value, _name: str = "workers_per_gpu") -> int | str:
    if isinstance(value, str) and value.strip().lower() == "auto":
        return "auto"
    return _parse_positive_int(value, "workers_per_gpu")


def _parse_nonnegative_float(value, name: str) -> float:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a finite non-negative number, got {value!r}")
    try:
        parsed = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a finite non-negative number, got {value!r}") from exc
    if not math.isfinite(parsed) or parsed < 0.0:
        raise ValueError(f"{name} must be a finite non-negative number, got {value!r}")
    return parsed


def _parse_gpu_memory_cap(value, name: str = "gpu_memory_cap") -> float | str:
    if isinstance(value, str) and value.strip().lower() == "auto":
        return "auto"
    if isinstance(value, bool):
        raise ValueError(f"{name} must be 'auto' or a finite number in (0, 1], got {value!r}")
    try:
        parsed = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be 'auto' or a finite number in (0, 1], got {value!r}") from exc
    if not math.isfinite(parsed) or parsed <= 0.0 or parsed > 1.0:
        raise ValueError(f"{name} must be 'auto' or a finite number in (0, 1], got {value!r}")
    return parsed


def resolve_effective_gpu_memory_cap(raw_cap, *, platform_name: str = "cuda") -> float:
    """Resolve ``'auto'`` or numeric cap into an effective device occupancy cap in (0, 1]."""
    if raw_cap is None or (isinstance(raw_cap, str) and raw_cap.strip().lower() == "auto"):
        return DEFAULT_METAL_GPU_MEMORY_CAP if platform_name == "metal" else DEFAULT_CUDA_GPU_MEMORY_CAP
    parsed = _parse_gpu_memory_cap(raw_cap, "gpu_memory_cap")
    assert isinstance(parsed, float)
    if platform_name == "metal" and parsed > MAX_METAL_GPU_MEMORY_CAP:
        warnings.warn(
            f"Capping gpu_memory_cap from {parsed:.2f} to {MAX_METAL_GPU_MEMORY_CAP:.2f} on Apple Silicon "
            "to preserve the macOS system memory floor.",
            RuntimeWarning,
        )
        return MAX_METAL_GPU_MEMORY_CAP
    return parsed


def _pick_setting(args, settings: dict, key: str, env_name: str, default, parser=None, *, preserve_empty_cli: bool = False):
    cli_val = getattr(args, key, None)
    if cli_val is not None:
        return parser(cli_val, f"--{key.replace('_', '-')}") if parser else cli_val
    env_val = os.environ.get(env_name)
    if env_val not in (None, ""):
        return parser(env_val, env_name) if parser else env_val
    if key in settings and settings[key] is not None and (preserve_empty_cli or settings[key] != ""):
        return parser(settings[key], key) if parser else settings[key]
    return default


def _has_explicit_setting(args, settings: dict | None, key: str, env_name: str) -> bool:
    if getattr(args, key, None) is not None:
        return True
    if os.environ.get(env_name) not in (None, ""):
        return True
    if settings and key in settings and settings[key] not in (None, ""):
        return True
    return False


def resolve_multi_gpu_config(args, advanced_settings: dict) -> dict:
    """Resolve multi-GPU controls (CLI > env > JSON > default)."""
    settings = advanced_settings or {}
    return {
        "auto_multi_gpu": _pick_setting(args, settings, "auto_multi_gpu", "BINDCRAFT_AUTO_MULTI_GPU", True, _parse_bool),
        "gpu_ids": _pick_setting(args, settings, "gpu_ids", "BINDCRAFT_GPU_IDS", None, preserve_empty_cli=True),
        "design_workers": _pick_setting(args, settings, "design_workers", "BINDCRAFT_DESIGN_WORKERS", None, _parse_positive_int),
        "workers_per_gpu": _pick_setting(args, settings, "workers_per_gpu", "BINDCRAFT_WORKERS_PER_GPU", DEFAULT_WORKERS_PER_GPU, _parse_workers_per_gpu),
        "max_workers_per_gpu": _pick_setting(args, settings, "max_workers_per_gpu", "BINDCRAFT_MAX_WORKERS_PER_GPU", MAXIMUM_WORKERS_PER_GPU, _parse_positive_int),
        "worker_launch_stagger": _pick_setting(args, settings, "worker_launch_stagger", "BINDCRAFT_WORKER_LAUNCH_STAGGER", PACKED_LAUNCH_STAGGER_SECONDS, _parse_nonnegative_float),
        "gpu_memory_cap": _pick_setting(args, settings, "gpu_memory_cap", "BINDCRAFT_GPU_MEMORY_CAP", "auto", _parse_gpu_memory_cap),
    }


def effective_launch_stagger_seconds(args, advanced_settings: dict | None, config: dict, plan: list[dict]) -> float:
    """Return effective inter-rung launch stagger (defaults to 20 s when sharing a GPU)."""
    if _has_explicit_setting(args, advanced_settings, "worker_launch_stagger", "BINDCRAFT_WORKER_LAUNCH_STAGGER"):
        return float(config.get("worker_launch_stagger", PACKED_LAUNCH_STAGGER_SECONDS))
    if any(int(w.get("rung", 0)) >= 1 for w in plan):
        return AUTO_PACKED_LAUNCH_STAGGER_SECONDS
    return float(config.get("worker_launch_stagger", PACKED_LAUNCH_STAGGER_SECONDS))


def _metal_active(environ: dict | None = None) -> bool:
    env = os.environ if environ is None else environ
    jax_plat = (env.get("JAX_PLATFORMS") or env.get("JAX_PLATFORM_NAME") or "").strip().lower()
    if jax_plat:
        plats = [p.strip() for p in jax_plat.split(",") if p.strip()]
        return bool(plats) and plats[0] == "metal"
    return sys.platform == "darwin" and platform.machine().lower() in ("arm64", "aarch64")


def _is_metal_gpu_id(gpu_id: object) -> bool:
    return str(gpu_id).strip().lower().startswith("metal:")


def _load_tpu_env():
    """Load sibling ``tpu_env.py`` without importing ``functions/__init__.py``."""
    mod = sys.modules.get("_bindcraft_tpu_env")
    if mod is not None:
        return mod
    tpu_path = Path(__file__).resolve().with_name("tpu_env.py")
    if not tpu_path.is_file():
        return None
    spec = importlib.util.spec_from_file_location("_bindcraft_tpu_env", tpu_path)
    if spec is None or spec.loader is None:
        return None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["_bindcraft_tpu_env"] = mod
    spec.loader.exec_module(mod)
    return mod


def _is_tpu_gpu_id(gpu_id: object) -> bool:
    return str(gpu_id).strip().lower().startswith("tpu:")


def _tpu_active(environ: dict | None = None) -> bool:
    try:
        tpu_env = _load_tpu_env()
        return bool(tpu_env is not None and tpu_env.tpu_requested(environ))
    except Exception:
        return False


def _visible_tpu_device_ids(environ: dict | None = None) -> list[str]:
    tpu_env = _load_tpu_env()
    if tpu_env is None:
        return []
    chips = tpu_env.visible_tpu_chips(environ)
    return [f"tpu:{c}" for c in chips]


def _discover_cuda_devices_via_subprocess() -> list[dict] | None:
    """Discover visible CUDA UUIDs and attributes in a helper process (no parent cuInit)."""
    try:
        result = subprocess.run(
            [sys.executable, "-c", _CUDA_DISCOVERY_SNIPPET],
            capture_output=True, text=True, timeout=15.0, check=False,
        )
        if result.returncode == 0 and result.stdout.strip():
            parsed = json.loads(result.stdout.strip())
            if isinstance(parsed, list):
                out: list[dict] = []
                for item in parsed:
                    if isinstance(item, dict) and item.get("uuid"):
                        raw_mode = item.get("compute_mode")
                        out.append({
                            "uuid": str(item["uuid"]),
                            "cc_major": int(item.get("cc_major", 0) or 0),
                            "cc_minor": int(item.get("cc_minor", 0) or 0),
                            "sm_count": int(item.get("sm_count", 0) or 0),
                            "compute_mode": raw_mode if type(raw_mode) is int else None,
                            "total_gb": float(item.get("total_gb", 0.0) or 0.0),
                            "has_cueq_pkg": bool(item.get("has_cueq_pkg", False)),
                            "has_ariax_formers_pkg": bool(item.get("has_ariax_formers_pkg", False)),
                        })
                    elif isinstance(item, str):
                        out.append({
                            "uuid": item,
                            "cc_major": 0,
                            "cc_minor": 0,
                            "sm_count": 0,
                            "compute_mode": None,
                            "total_gb": 0.0,
                            "has_cueq_pkg": False,
                            "has_ariax_formers_pkg": False,
                        })
                return out
    except (OSError, subprocess.SubprocessError, ValueError):
        pass
    return None


def _discover_cuda_uuids_via_subprocess() -> list[str] | None:
    """Discover visible CUDA UUIDs in a helper process so the parent never calls cuInit()."""
    devices = _discover_cuda_devices_via_subprocess()
    if devices is None:
        return None
    return [d["uuid"] for d in devices]


def _macos_total_memory_gb() -> float | None:
    try:
        pages = int(os.sysconf("SC_PHYS_PAGES"))
        page_size = int(os.sysconf("SC_PAGE_SIZE"))
        if pages > 0 and page_size > 0:
            return (pages * page_size) / (1024.0 ** 3)
    except (OSError, ValueError, AttributeError):
        pass
    try:
        out = subprocess.run(
            ["/usr/sbin/sysctl", "-n", "hw.memsize"],
            capture_output=True, text=True, timeout=3.0, check=True,
        ).stdout.strip()
        if out.isdigit() and int(out) > 0:
            return int(out) / (1024.0 ** 3)
    except (OSError, subprocess.SubprocessError, ValueError):
        pass
    return None


def _parse_vm_stat_output(output: str, total_gb: float | None = None) -> tuple[float | None, float | None]:
    """Parse macOS ``vm_stat`` output into ``(claimed_gb, non_claimed_gb)``."""
    match = re.search(r"page size of (\d+) bytes", output)
    if not match:
        return None, None
    page_size = int(match.group(1))
    pages: dict[str, int] = {}
    for line in output.splitlines():
        m = re.match(r"^([^:]+):\s*(\d+)\.", line)
        if m:
            pages[m.group(1)] = int(m.group(2))
    required = (
        "Pages wired down",
        "Anonymous pages",
        "Pages purgeable",
        "Pages occupied by compressor",
    )
    if not all(name in pages for name in required):
        return None, None
    claimed_pages = (
        pages["Pages wired down"]
        + max(0, pages["Anonymous pages"] - pages["Pages purgeable"])
        + pages["Pages occupied by compressor"]
    )
    gib = 1024.0 ** 3
    claimed_gb = (claimed_pages * page_size) / gib
    if total_gb is not None and total_gb > 0.0:
        avail_gb = max(0.0, total_gb - claimed_gb)
    else:
        free_pages = (
            pages.get("Pages free", 0)
            + pages.get("Pages speculative", 0)
            + pages.get("Pages purgeable", 0)
            + pages.get("File-backed pages", 0)
        )
        avail_gb = (free_pages * page_size) / gib
    return claimed_gb, avail_gb


def _macos_vm_stat_memory_gb() -> tuple[float | None, float | None]:
    """Return ``(claimed_gb, non_claimed_gb)`` using MetalJAX's host_statistics64 metric."""
    try:
        env = dict(os.environ, LC_ALL="C")
        output = subprocess.run(
            ["/usr/bin/vm_stat"],
            capture_output=True, text=True, timeout=3.0, check=True, env=env,
        ).stdout
        return _parse_vm_stat_output(output, total_gb=_macos_total_memory_gb())
    except (OSError, subprocess.SubprocessError, ValueError):
        return None, None


def _probe_metal_runtime_via_subprocess() -> dict:
    """Query recommendedMaxWorkingSetSize and FBC flash capability in a helper subprocess."""
    try:
        res = subprocess.run(
            [sys.executable, "-c", _METAL_PROBE_SNIPPET],
            capture_output=True, text=True, timeout=10.0, check=False,
        )
        if res.returncode == 0 and res.stdout.strip():
            parsed = json.loads(res.stdout.strip())
            if isinstance(parsed, dict):
                return parsed
    except (OSError, subprocess.SubprocessError, ValueError):
        pass
    return {
        "recommended_working_set_gb": None,
        "metal_fbc_caps": None,
        "has_metal_nax": False,
        "has_metal_r2_nax": False,
        "has_metal_simdgroup_flash": False,
        "metal_simdgroup_opt_in": False,
        "has_metal_flash": False,
        "has_metal_o2_dbias": False,
        "has_metal_native_batched_ffi": False,
        "has_metal_super_kernels": False,
        "has_metal_wave5_kernels": False,
    }


def discover_metal_device(*, probe_runtime: bool = False, environ: dict | None = None) -> dict | None:
    """Discover the unified-memory Apple Silicon Metal device without initializing Metal here."""
    if not _metal_active(environ):
        return None
    total_gb = _macos_total_memory_gb()
    if total_gb is None or total_gb <= 0.0:
        return None
    claimed_gb, avail_gb = _macos_vm_stat_memory_gb()
    if claimed_gb is None:
        claimed_gb = max(0.0, total_gb - (avail_gb or 0.0))
    if avail_gb is None:
        avail_gb = max(0.0, total_gb - claimed_gb)
    rws_gb = None
    metal_fbc_caps = None
    has_flash = False
    has_nax = False
    has_r2_nax = False
    has_sg = False
    sg_opt_in = False
    has_o2_dbias = False
    has_native_batched_ffi = False
    has_super_kernels = False
    has_wave5_kernels = False
    if probe_runtime:
        probed = _probe_metal_runtime_via_subprocess()
        rws_gb = probed.get("recommended_working_set_gb")
        if probed.get("metal_fbc_caps") is not None:
            metal_fbc_caps = int(probed["metal_fbc_caps"])
        has_nax = bool(probed.get("has_metal_nax", False))
        has_r2_nax = bool(
            probed.get(
                "has_metal_r2_nax",
                (metal_fbc_caps & 0x1A) == 0x1A if metal_fbc_caps is not None else has_nax,
            )
        )
        has_sg = bool(probed.get("has_metal_simdgroup_flash", False))
        sg_opt_in = bool(probed.get("metal_simdgroup_opt_in", False))
        has_flash = bool(probed.get("has_metal_flash", has_nax or (has_sg and sg_opt_in)))
        has_o2_dbias = bool(
            probed.get(
                "has_metal_o2_dbias",
                (metal_fbc_caps & 0x40) != 0 if metal_fbc_caps is not None else False,
            )
        )
        has_native_batched_ffi = bool(
            probed.get(
                "has_metal_native_batched_ffi",
                (metal_fbc_caps & 0x80) != 0 if metal_fbc_caps is not None else False,
            )
        )
        has_super_kernels = bool(
            probed.get(
                "has_metal_super_kernels",
                (metal_fbc_caps & 0x100) != 0 if metal_fbc_caps is not None else False,
            )
        )
        has_wave5_kernels = bool(
            probed.get(
                "has_metal_wave5_kernels",
                (metal_fbc_caps & 0x200) != 0 if metal_fbc_caps is not None else False,
            )
        )
    return {
        "device_id": "metal:0",
        "total_gb": float(total_gb),
        "claimed_gb": float(claimed_gb),
        "available_gb": float(avail_gb),
        "recommended_working_set_gb": float(rws_gb) if rws_gb else None,
        "metal_fbc_caps": metal_fbc_caps,
        "has_metal_nax": has_nax,
        "has_metal_r2_nax": has_r2_nax,
        "has_metal_simdgroup_flash": has_sg,
        "metal_simdgroup_opt_in": sg_opt_in,
        "has_metal_flash": has_flash,
        "has_metal_o2_dbias": has_o2_dbias,
        "has_metal_native_batched_ffi": has_native_batched_ffi,
        "has_metal_super_kernels": has_super_kernels,
        "has_metal_wave5_kernels": has_wave5_kernels,
    }


def visible_design_gpus() -> list[str]:
    """Return visible GPU or Cloud TPU identifiers without initializing CUDA, Metal, or PJRT."""
    if _tpu_active():
        return _visible_tpu_device_ids()
    if _metal_active():
        info = discover_metal_device(probe_runtime=False)
        return [info["device_id"]] if info is not None else []
    discovered = _discover_cuda_uuids_via_subprocess()
    if discovered is not None:
        return discovered
    env_visible = os.environ.get("CUDA_VISIBLE_DEVICES")
    if env_visible is not None:
        raw = [item.strip() for item in env_visible.split(",") if item.strip()]
        return [] if (not raw or raw in (["-1"], ["NoDevFiles"])) else raw
    try:
        listing = subprocess.run(
            ["nvidia-smi", "--query-gpu=uuid", "--format=csv,noheader"],
            capture_output=True, text=True, timeout=10.0, check=True,
        ).stdout
        return [line.strip() for line in listing.splitlines() if line.strip()]
    except (OSError, subprocess.SubprocessError):
        return []


def selected_design_gpus(gpu_ids: str | int | list | tuple | None = None) -> list[str]:
    gpus = visible_design_gpus()
    if gpu_ids is None:
        return gpus
    if isinstance(gpu_ids, str):
        norm = gpu_ids.strip()
        if norm.lower() == "all":
            return gpus
        if not norm:
            raise ValueError("gpu_ids must specify at least one GPU index, UUID, or 'all'")
        named = norm.split(",")
    elif isinstance(gpu_ids, (list, tuple)):
        if not gpu_ids:
            raise ValueError("gpu_ids must specify at least one GPU index, UUID, or 'all'")
        named = list(gpu_ids)
    elif isinstance(gpu_ids, bool):
        raise ValueError(f"gpu_ids must be a GPU index, UUID, list, or 'all', got {gpu_ids!r}")
    else:
        named = [gpu_ids]

    # TPU chip selector disambiguation ('tpu:<N>' is strictly physical; bare '<N>' prefers ordinal)
    if gpus and all(_is_tpu_gpu_id(g) for g in gpus):
        tpu_env = _load_tpu_env()
        assert tpu_env is not None

        raw_chips = [tpu_env.parse_tpu_chip_id(g) for g in gpus]
        cleaned = [str(device).strip() for device in named if str(device).strip()]
        if not cleaned:
            raise ValueError("gpu_ids must specify at least one TPU chip index or 'all'")
        sel_chips, missing = tpu_env.resolve_tpu_chip_selection(raw_chips, cleaned)
        if missing:
            raise ValueError(f"requested TPU chips {missing} are not visible to this process")
        return [f"tpu:{c}" for c in sel_chips]

    # Map literal device IDs first, then visible ordinals 0..N-1 so fallback masks
    # like CUDA_VISIBLE_DEVICES=1,0 resolve ordinal "0" to physical card "1".
    aliases = {gpu: gpu for gpu in gpus}
    for ordinal, gpu in enumerate(gpus):
        aliases[str(ordinal)] = gpu
    requested = [str(device).strip() for device in named if str(device).strip()]
    if not requested:
        raise ValueError("gpu_ids must specify at least one GPU index, UUID, or 'all'")
    missing = [device for device in requested if device not in aliases]
    if missing:
        raise ValueError(f"requested GPUs {missing} are not visible to this process")
    return list(dict.fromkeys(aliases[device] for device in requested))


def design_gpu_memory_gb() -> dict[str, tuple[float, float]]:
    """Return mapping of GPU UUID (and nvidia-smi index fallback) -> ``(free_gb, total_gb)``."""
    try:
        listing = subprocess.run(
            ["nvidia-smi", "--query-gpu=index,uuid,memory.free,memory.total", "--format=csv,noheader,nounits"],
            capture_output=True, text=True, timeout=10.0, check=True,
        ).stdout
    except (OSError, subprocess.SubprocessError):
        return {}
    memory: dict[str, tuple[float, float]] = {}
    for line in listing.splitlines():
        fields = [f.strip() for f in line.split(",")]
        if len(fields) == 4:
            try:
                pair = (float(fields[2]) / 1024.0, float(fields[3]) / 1024.0)
                memory[fields[1]] = pair
                memory.setdefault(fields[0], pair)
            except ValueError:
                continue
        elif len(fields) == 3:
            try:
                memory[fields[0]] = (float(fields[1]) / 1024.0, float(fields[2]) / 1024.0)
            except ValueError:
                continue
    return memory


def design_gpu_capabilities() -> dict[str, dict]:
    """Return per-GPU CUDA capability metadata discovered in a helper subprocess."""
    devices = _discover_cuda_devices_via_subprocess()
    if not devices:
        return {}
    return {d["uuid"]: d for d in devices if d.get("uuid")}


def _nvidia_mps_active() -> bool:
    """Fail-closed detection of a live NVIDIA MPS control daemon without starting one.

    Requires BOTH the control pipe and a live ``nvidia-cuda-mps-control`` daemon
    responding with a valid finite percentage in ``(0, 100]``. Missing binary,
    stale pipe, non-zero exit, timeout, or non-numeric output all return False.
    """
    pipe_dir = Path(os.environ.get("CUDA_MPS_PIPE_DIRECTORY", "/tmp/nvidia-mps"))
    if not (pipe_dir / "control").exists():
        return False
    try:
        probe = subprocess.run(
            ["nvidia-cuda-mps-control"],
            input="get_default_active_thread_percentage\n",
            capture_output=True,
            text=True,
            timeout=1.5,
            check=False,
        )
        if probe.returncode != 0:
            return False
        lines = [ln.strip() for ln in (probe.stdout or "").splitlines() if ln.strip()]
        if len(lines) != 1:
            return False
        pct = float(lines[0])
        return math.isfinite(pct) and 0.0 < pct <= 100.0
    except Exception:
        return False


def _nvidia_mps_active_gpus(
    gpus: list[str] | tuple[str, ...],
    *,
    gpu_caps: dict[str, dict] | None = None,
) -> set[str]:
    """Return the subset of ``gpus`` with verified NVIDIA MPS coverage (fail-closed).

    - Requires ``_nvidia_mps_active()`` to confirm a live MPS control daemon first.
    - Queries per-GPU ``nvidia-cuda-mps-server`` attachment via ``nvidia-smi``.
    - Any GPU with an active ``nvidia-cuda-mps-server`` process is positively covered.
    - On a single-GPU Default-mode host/container (``len(host_uuids) == 1`` and
      ``compute_mode == 0``), a live control daemon unambiguously covers that sole GPU
      even before the lazy MPS server spawns on first client attach.
    - Multi-GPU hosts without per-GPU server evidence AND any Exclusive-mode GPU
      (``compute_mode in (1, 3)``) without positive ``nvidia-cuda-mps-server`` attachment
      fail closed to uncovered (``mps_active=False``).
    """
    if not gpus or not _nvidia_mps_active():
        return set()
    try:
        gpu_q = subprocess.run(
            ["nvidia-smi", "--query-gpu=uuid", "--format=csv,noheader"],
            capture_output=True,
            text=True,
            timeout=1.5,
            check=False,
        )
        if gpu_q.returncode != 0:
            return set()
        host_uuids = [ln.strip() for ln in (gpu_q.stdout or "").splitlines() if ln.strip()]
        if not host_uuids:
            return set()
        app_q = subprocess.run(
            ["nvidia-smi", "--query-compute-apps=gpu_uuid,process_name", "--format=csv,noheader"],
            capture_output=True,
            text=True,
            timeout=1.5,
            check=False,
        )
        if app_q.returncode != 0:
            return set()
    except Exception:
        return set()

    server_uuids: set[str] = set()
    for line in (app_q.stdout or "").splitlines():
        parts = [p.strip() for p in line.split(",", 1)]
        if len(parts) == 2 and parts[0] and Path(parts[1]).name == "nvidia-cuda-mps-server":
            server_uuids.add(parts[0])

    caps_map = gpu_caps or {}
    covered: set[str] = set()
    for gpu in gpus:
        meta = caps_map.get(gpu) or {}
        gpu_str = str(gpu).strip()
        gpu_uuid = None
        if gpu_str.startswith("GPU-"):
            gpu_uuid = gpu_str
        elif isinstance(meta.get("uuid"), str) and meta["uuid"].strip():
            gpu_uuid = meta["uuid"].strip()
        elif gpu_str.isdigit():
            idx = int(gpu_str)
            if 0 <= idx < len(host_uuids):
                gpu_uuid = host_uuids[idx]
        if not gpu_uuid:
            continue
        raw_mode = meta.get("compute_mode") if isinstance(meta, dict) else None
        has_known_default_mode = type(raw_mode) is int and raw_mode == 0
        if gpu_uuid in server_uuids:
            covered.add(gpu)
        elif len(host_uuids) == 1 and host_uuids[0] == gpu_uuid and has_known_default_mode:
            covered.add(gpu)
    return covered


def estimate_target_residue_count(starting_pdb: str | None, chains: str | None) -> int:
    if not starting_pdb:
        return 0
    pdb_path = Path(os.path.expanduser(starting_pdb))
    if not pdb_path.is_file():
        return 0
    chain_filter = {c.strip() for c in str(chains).split(",") if c.strip()} if chains else None
    residues: set[tuple[str, str, str]] = set()
    try:
        with pdb_path.open("r", encoding="utf-8", errors="ignore") as stream:
            for line in stream:
                if line.startswith("ATOM  ") and len(line) >= 27:
                    cid = line[21].strip()
                    if not chain_filter or cid in chain_filter:
                        residues.add((cid, line[22:26].strip(), line[26].strip()))
    except OSError:
        return 0
    return len(residues)


def _resolve_relax_engine_modes(
    relax_backend: str | None = None,
    trajectory_relax_backend: str | None = None,
    *,
    backend: str | None = None,
    environ: dict | None = None,
    platform: str | None = None,
) -> tuple[str, str]:
    env = os.environ if environ is None else environ
    plat = sys.platform if platform is None else str(platform)
    raw_relax = str(relax_backend).strip().lower() if relax_backend is not None else ""
    if not raw_relax:
        raw_relax = (env.get("BINDCRAFT_RELAX_BACKEND") or "").strip().lower()
    if not raw_relax:
        raw_relax = (env.get("FREEBINDCRAFT_RELAX_BACKEND") or "").strip().lower()
    if raw_relax in ("", "auto"):
        resolved_relax = (
            "omm-cuda"
            if (str(backend or "").strip().lower() == "openmm" and plat.startswith("linux"))
            else "backend"
        )
    elif raw_relax == "legacy":
        resolved_relax = "backend"
    else:
        resolved_relax = raw_relax

    raw_traj = (
        str(trajectory_relax_backend).strip().lower()
        if trajectory_relax_backend is not None
        else ""
    )
    if not raw_traj:
        raw_traj = (env.get("BINDCRAFT_TRAJECTORY_RELAX_BACKEND") or "").strip().lower()
    if not raw_traj:
        raw_traj = (env.get("FREEBINDCRAFT_TRAJECTORY_RELAX_BACKEND") or "").strip().lower()
    if raw_traj == "legacy":
        resolved_traj = "backend"
    else:
        resolved_traj = raw_traj or resolved_relax

    return resolved_relax, resolved_traj


def _omm_cuda_relax_active(
    relax_backend: str | None = None,
    trajectory_relax_backend: str | None = None,
    *,
    backend: str | None = None,
    environ: dict | None = None,
    platform: str | None = None,
) -> bool:
    resolved_relax, resolved_traj = _resolve_relax_engine_modes(
        relax_backend,
        trajectory_relax_backend,
        backend=backend,
        environ=environ,
        platform=platform,
    )
    return resolved_relax == "omm-cuda" or resolved_traj == "omm-cuda"


def estimate_non_jax_gpu_reserve_gb(
    backend: str | None = None,
    *,
    relax_backend: str | None = None,
    trajectory_relax_backend: str | None = None,
    environ: dict | None = None,
    platform: str | None = None,
) -> float:
    """Return per-worker CUDA VRAM reserved outside JAX's BFC pool.

    Covers the CUDA driver/cuBLAS/cuDNN context (~0.75 GiB) plus separate GPU
    relaxation/scoring runtimes (measured +1.1 GiB for OpenMM, +1.2-1.5 GiB for tmol,
    and ~0.5 GiB persistent context headroom when orthogonal ``omm-cuda`` relax is active).
    """
    extra = 0.0
    if backend == "tmol":
        extra = TMOL_WORKER_VRAM_GB
    elif backend == "openmm":
        extra = OPENMM_WORKER_VRAM_GB
    resolved_relax, resolved_traj = _resolve_relax_engine_modes(
        relax_backend,
        trajectory_relax_backend,
        backend=backend,
        environ=environ,
        platform=platform,
    )
    if resolved_relax == "omm-cuda" or resolved_traj == "omm-cuda":
        if backend == "openmm" and resolved_relax == resolved_traj == "omm-cuda":
            # Both trajectory and MPNN stages use omm-cuda (or fall back together to
            # legacy OpenMM), so only one OpenMM relax engine is resident per worker.
            extra = max(extra, OMM_CUDA_RELAX_VRAM_GB)
        else:
            # Either a non-OpenMM backend (tmol/pyrosetta) or mixed OpenMM stages
            # (one legacy OpenMM + one persistent omm-cuda daemon) hold both contexts.
            extra += OMM_CUDA_RELAX_VRAM_GB
    return CUDA_CONTEXT_NON_BFC_GB + extra


def effective_design_model_resident_gb(
    *,
    bf16_weights: bool | None = None,
    environ: dict | None = None,
) -> float:
    """Return effective resident AF2 model weight footprint in GiB.

    Preserves ``DESIGN_MODEL_RESIDENT_GB`` (5.5 GiB) for FP32 weight residency and
    reflects the ~1.18 GiB savings (7 * 172.4 MiB across 5 multimer + 2 monomer
    models) when CUDA BF16 Evoformer weight residency is enabled.
    When ``bf16_weights`` is ``None``, checks ``FREEBINDCRAFT_CUDA_BF16_WEIGHTS``
    (default ``auto`` -> enabled for CUDA planning, ``0``/false -> FP32 baseline).
    """
    if bf16_weights is None:
        env = os.environ if environ is None else environ
        raw = str(env.get("FREEBINDCRAFT_CUDA_BF16_WEIGHTS", "auto")).strip().lower()
        use_bf16 = raw not in _FALSE_ENV_VALUES
    else:
        use_bf16 = bool(bf16_weights)
    if use_bf16:
        return round(max(0.0, DESIGN_MODEL_RESIDENT_GB - BF16_EVOFORMER_WEIGHT_SAVINGS_GB), 4)
    return float(DESIGN_MODEL_RESIDENT_GB)


def estimate_design_bfc_memory_gb(
    residue_count: int,
    *,
    kernel_mode: str | None = None,
    cache_slots: int = 1,
    bf16_weights: bool = False,
) -> float:
    """Estimate per-worker JAX BFC VRAM working-set requirement in GiB.

    - ``kernel_mode == "cueq_o2"`` uses the empirically calibrated quadratic cuEquivariance
      full-workflow envelope (`4.61 GiB` at N=146, `13.45 GiB` at N=406).
    - ``"stock_or_cudnn_o3"`` (or ``None``) preserves the conservative dense O(N^3)-safe
      envelope (`12.62 GiB` at N=146, `23.53 GiB` at N=406).
    - Passing ``bf16_weights=True`` accounts for the ~1.18 GiB BF16 Evoformer weight
      residency reduction without altering existing default-contract callers.
    """
    n = max(0, int(residue_count))
    if kernel_mode in _O2_CUDA_KERNEL_MODES:
        base_gb = (
            max(1.5, 3.0 - BF16_EVOFORMER_WEIGHT_SAVINGS_GB)
            if bf16_weights
            else 3.0
        )
        bfc = 1.10 * (base_gb + 56.0 * ((n / 1000.0) ** 2))
    else:
        resident_gb = effective_design_model_resident_gb(bf16_weights=bf16_weights)
        bfc = DESIGN_MEMORY_SAFETY_FACTOR * (
            resident_gb
            + DESIGN_ACTIVATION_BYTES_PER_RESIDUE_PAIR * (n ** 2) / 1e9
        )
    if int(cache_slots) > 1:
        extra_slots = int(cache_slots) - 1
        bfc += 0.25 * extra_slots * max(1.0, (n / 406.0) ** 2)
    return float(bfc)


def estimate_design_memory_gb(
    residue_count: int,
    backend: str | None = None,
    *,
    kernel_mode: str | None = None,
    cache_slots: int = 1,
    relax_backend: str | None = None,
    trajectory_relax_backend: str | None = None,
    bf16_weights: bool = False,
) -> float:
    """Estimate total per-worker CUDA VRAM requirement (JAX BFC + non-BFC reserve)."""
    bfc = estimate_design_bfc_memory_gb(
        residue_count,
        kernel_mode=kernel_mode,
        cache_slots=cache_slots,
        bf16_weights=bf16_weights,
    )
    return bfc + estimate_non_jax_gpu_reserve_gb(
        backend,
        relax_backend=relax_backend,
        trajectory_relax_backend=trajectory_relax_backend,
    )


def estimate_metal_working_set_gb(
    residue_count: int,
    *,
    flash_attention: bool = False,
    nax_qualified: bool = False,
    element_bytes: int = 2,
    num_heads: int = 4,
    total_gb: float | None = None,
    co_tenants: int = 1,
    o2_dbias: bool = False,
) -> float:
    """Delegate Apple Silicon working-set estimation to the single canonical owner in metal_execution_policy.py."""
    n = max(1, int(residue_count))
    policy_mod = _load_metal_execution_policy()
    if policy_mod is not None and hasattr(policy_mod, "estimate_metal_design_working_set_bytes"):
        total_bytes = int(float(total_gb) * float(1024 ** 3)) if total_gb is not None else None
        est_bytes = policy_mod.estimate_metal_design_working_set_bytes(
            n,
            int(num_heads),
            int(element_bytes),
            flash_attention=bool(flash_attention),
            nax_qualified=bool(nax_qualified),
            total_bytes=total_bytes,
            co_tenants=max(1, int(co_tenants)),
            o2_dbias=bool(o2_dbias),
        )
        return float(est_bytes) / float(1024 ** 3)
    # Conservative fallback if policy file is absent outside repo checkout.
    ratio = n / 406.0
    scale = max(ratio ** 2, ratio ** 3)
    dtype_heads = max(1.0, (float(element_bytes) / 2.0) * (float(num_heads) / 4.0))
    return float(6.0 + 24.0 * scale * dtype_heads)


def compute_cuda_card_budget_gb(free_gb: float, total_gb: float, memory_cap: float) -> float:
    """Compute usable campaign VRAM budget under total-device-occupancy semantics.

    Algebraically:
        ``free - (1 - cap) * total == cap * total - (total - free) == cap * total - already_used``
    with at least ``CUDA_DRIVER_FLOOR_GB`` (1.0 GiB) kept unallocated for the CUDA driver.
    """
    if total_gb <= 0.0 or free_gb <= 0.0:
        return 0.0
    reserve = max(CUDA_DRIVER_FLOOR_GB, (1.0 - float(memory_cap)) * float(total_gb))
    return max(0.0, float(free_gb) - reserve)


def compute_cuda_worker_bfc_slice_gb(
    free_gb: float,
    total_gb: float,
    worker_count: int,
    backend: str | None = None,
    *,
    memory_cap: float = DEFAULT_CUDA_GPU_MEMORY_CAP,
    relax_backend: str | None = None,
    trajectory_relax_backend: str | None = None,
) -> float:
    """Compute per-worker JAX BFC pool GiB bounded by both total-occupancy cap and free VRAM."""
    if total_gb <= 0.0 or free_gb <= 0.0 or worker_count < 1:
        return 0.0
    budget = compute_cuda_card_budget_gb(free_gb, total_gb, memory_cap)
    non_jax = estimate_non_jax_gpu_reserve_gb(
        backend,
        relax_backend=relax_backend,
        trajectory_relax_backend=trajectory_relax_backend,
    )
    max_phys_bfc = max(0.0, float(free_gb) - CUDA_DRIVER_FLOOR_GB - non_jax)
    return min(max_phys_bfc, max(0.0, (budget / float(worker_count)) - non_jax))


def _fallback_xla_fraction_without_telemetry(
    raw_cap,
    backend: str | None = None,
) -> float:
    """Conservative shared fallback fraction when nvidia-smi telemetry is unavailable.

    Never exceeds HEAD's proven defaults (0.70 tmol/openmm, 0.75 pyrosetta) under
    ``gpu_memory_cap='auto'``, and respects smaller explicit caps strictly.
    """
    cap = resolve_effective_gpu_memory_cap(raw_cap, platform_name="cuda")
    is_auto = raw_cap is None or (isinstance(raw_cap, str) and raw_cap.strip().lower() == "auto")
    if is_auto:
        return 0.70 if backend in ("tmol", "openmm") else 0.75
    reserve_frac = 0.05 if backend in ("tmol", "openmm") else 0.02
    raw = max(0.01, min(cap, cap - reserve_frac))
    return min(cap, math.floor(raw * 1000.0) / 1000.0)


def design_worker_memory_fractions(
    free_gb: float,
    total_gb: float,
    worker_count: int,
    backend: str | None = None,
    *,
    memory_cap: float = DEFAULT_CUDA_GPU_MEMORY_CAP,
    relax_backend: str | None = None,
    trajectory_relax_backend: str | None = None,
) -> list[float]:
    """Compute strictly monotonic, floored XLA BFC memory fractions for 1..N workers.

    Never exceeds ``memory_cap``, never exceeds physical free VRAM minus driver and
    backend reserves, and never floors upward past either ceiling.
    """
    if not total_gb or worker_count < 1:
        return [0.0] * max(0, worker_count)
    bfc_slice = compute_cuda_worker_bfc_slice_gb(
        free_gb,
        total_gb,
        worker_count,
        backend=backend,
        memory_cap=memory_cap,
        relax_backend=relax_backend,
        trajectory_relax_backend=trajectory_relax_backend,
    )
    if bfc_slice <= 0.0:
        return [0.0] * worker_count
    raw = min(float(memory_cap), bfc_slice / float(total_gb))
    # Floor (never round up) to 3 decimals so aggregate occupancy never exceeds memory_cap.
    fraction = math.floor(raw * 1000.0) / 1000.0
    fraction = max(0.0, min(float(memory_cap), fraction))
    return [fraction] * worker_count


def _cgroup_available_memory_gb() -> float | None:
    for limit_p, usage_p in (
        (Path("/sys/fs/cgroup/memory.max"), Path("/sys/fs/cgroup/memory.current")),
        (Path("/sys/fs/cgroup/memory/memory.limit_in_bytes"), Path("/sys/fs/cgroup/memory/memory.usage_in_bytes")),
    ):
        try:
            raw_limit = limit_p.read_text(encoding="utf-8").strip()
            if raw_limit and raw_limit != "max":
                limit_b, usage_b = int(raw_limit), int(usage_p.read_text(encoding="utf-8").strip())
                if 0 < limit_b < (1 << 60):
                    return max(0.0, (limit_b - usage_b) / (1024.0 ** 3))
        except (OSError, ValueError):
            continue
    return None


def available_host_memory_gb() -> float | None:
    if sys.platform == "darwin":
        _, avail_gb = _macos_vm_stat_memory_gb()
        return avail_gb
    host_gb: float | None = None
    try:
        with open("/proc/meminfo", encoding="utf-8") as stream:
            for line in stream:
                if line.startswith("MemAvailable:"):
                    host_gb = int(line.split()[1]) / (1024.0 ** 2)
                    break
    except OSError:
        pass
    cgroup_gb = _cgroup_available_memory_gb()
    if cgroup_gb is not None:
        return min(host_gb, cgroup_gb) if host_gb is not None else cgroup_gb
    return host_gb


def host_memory_worker_ceiling(gpu_count: int, backend: str | None = None) -> int:
    available_gb = available_host_memory_gb()
    if available_gb is None or gpu_count < 1:
        return MAXIMUM_WORKERS_PER_GPU
    per_worker_gb = TMOL_HOST_MEMORY_PER_WORKER_GB if backend == "tmol" else HOST_MEMORY_PER_WORKER_GB
    return max(1, int(available_gb // per_worker_gb) // gpu_count)


def _parse_cgroup_v2_cpu_max(raw: str) -> int | None:
    parts = raw.strip().split()
    if len(parts) == 2 and parts[0] != "max":
        quota, period = int(parts[0]), int(parts[1])
        if quota > 0 and period > 0:
            return max(1, int(quota // period))
    return None


def _cgroup_cpu_quota_cores() -> int | None:
    try:
        raw = Path("/sys/fs/cgroup/cpu.max").read_text(encoding="utf-8")
        val = _parse_cgroup_v2_cpu_max(raw)
        if val is not None:
            return val
    except (OSError, ValueError):
        pass
    try:
        quota = int(Path("/sys/fs/cgroup/cpu/cpu.cfs_quota_us").read_text(encoding="utf-8").strip())
        period = int(Path("/sys/fs/cgroup/cpu/cpu.cfs_period_us").read_text(encoding="utf-8").strip())
        if quota > 0 and period > 0:
            return max(1, int(quota // period))
    except (OSError, ValueError):
        pass
    return None


def available_cpu_cores() -> int | None:
    """Return effective CPU cores respecting sched_getaffinity and cgroup quotas."""
    cores: int | None = None
    if hasattr(os, "sched_getaffinity"):
        try:
            cores = len(os.sched_getaffinity(0))
        except OSError:
            cores = None
    if not cores:
        cores = os.cpu_count()
    cg_cores = _cgroup_cpu_quota_cores()
    if cg_cores is not None:
        return min(cores, cg_cores) if cores else cg_cores
    return cores


def cpu_core_worker_ceiling(gpu_count: int, backend: str | None = None) -> int:
    """Return auto-packing worker ceiling per GPU based on effective CPU cores."""
    cores = available_cpu_cores()
    if not cores or gpu_count < 1:
        return MAXIMUM_WORKERS_PER_GPU
    cores_per_worker = 2
    return max(1, int(cores // cores_per_worker) // gpu_count)


def _resolve_length_bounds(
    residue_count: int | None,
    min_residue_count: int | None = None,
    *,
    target_residue_count: int | None = None,
    binder_length_min: int | None = None,
    binder_length_max: int | None = None,
) -> tuple[int | None, int | None]:
    """Resolve ``(max_total_residues, min_total_residues)`` without ever under-sizing."""
    max_n = int(residue_count) if (residue_count is not None and int(residue_count) > 0) else None
    min_n = int(min_residue_count) if (min_residue_count is not None and int(min_residue_count) > 0) else None
    t_res = int(target_residue_count) if (target_residue_count is not None and int(target_residue_count) > 0) else None
    b_min = int(binder_length_min) if (binder_length_min is not None and int(binder_length_min) > 0) else None
    b_max = int(binder_length_max) if (binder_length_max is not None and int(binder_length_max) > 0) else None
    if b_min is not None and b_max is not None and b_min > b_max:
        b_min, b_max = b_max, b_min
    if max_n is None:
        if t_res is not None and (b_max is not None or b_min is not None):
            max_n = t_res + (b_max if b_max is not None else b_min)
        elif min_n is not None:
            max_n = min_n
        elif t_res is not None:
            max_n = t_res
    if min_n is None and t_res is not None:
        min_n = t_res + (b_min if b_min is not None else (b_max or 0))
    if max_n is not None and min_n is not None and min_n > max_n:
        # Never shrink max_n downward to match a smaller bound (prevents under-sizing workers).
        max_n, min_n = min_n, max_n
    return max_n, min_n


def _openmm_uses_cpu(environ: dict | None = None) -> bool:
    """Return True only when OPENMM_PLATFORM_ORDER selects CPU/Reference before any GPU platform.

    Matches ``openmm.Platform.getPlatformByName`` exact case-sensitivity so unrecognized
    lowercase tokens (e.g. ``cpu,CUDA``) do not misclassify GPU fallback runs as CPU.
    """
    env = os.environ if environ is None else environ
    raw = (env.get("OPENMM_PLATFORM_ORDER") or "").strip()
    if not raw:
        return False
    for tok in (t.strip() for t in raw.split(",") if t.strip()):
        if tok in ("CPU", "Reference"):
            return True
        if tok in ("CUDA", "OpenCL", "Metal"):
            return False
    return False


def _effective_relax_mode(backend: str | None, environ: dict | None = None) -> str:
    """Classify relaxation execution mode into 'cpu_relax', 'gpu_openmm', or 'gpu_tmol'."""
    if backend == "pyrosetta":
        return "cpu_relax"
    if backend == "openmm":
        return "cpu_relax" if _openmm_uses_cpu(environ) else "gpu_openmm"
    return "gpu_tmol"


def _gpu_busy_fraction_prior(
    residue_count: int | None,
    backend: str | None,
    *,
    total_gb: float | None = None,
    environ: dict | None = None,
) -> float:
    """Empirical solo-worker GPU-busy fraction prior `d` from 5-regime Track A + Part B data."""
    n = int(residue_count or 250)
    tot = float(total_gb or 0.0)
    is_small_vram = 0.0 < tot < CUDA_MID_VRAM_TIER_GB
    mode = _effective_relax_mode(backend, environ=environ)
    if mode == "cpu_relax":
        # PyRosetta (or explicitly CPU-forced OpenMM): GPU sits 98-99% idle during relax/score.
        if n <= 180:
            return 0.54
        if n <= 320:
            return 0.62
        if n <= 420:
            return 0.68
        return 0.86
    if mode == "gpu_openmm":
        # Default CUDA OpenMM: subprocess + PDBFixer/FASPR CPU overhead helps small N<=160 on >=40GiB,
        # but saturates/regresses by N>=224 (0.95x measured at CA2 N=406 on L40) and stays k=1 on <40GiB.
        if n <= 160:
            return 0.88 if is_small_vram else 0.70
        if n <= 320:
            return 0.88
        return 0.92
    # gpu_tmol (or unknown GPU-accelerated backend): fast GPU relax (18-47s, 15-43% util),
    # so AF2 design dominates wall-clock time; only small N<=160 on >=40GiB yields a reliable net win.
    if n <= 160:
        return 0.88 if is_small_vram else 0.78
    if n <= 320:
        return 0.89
    return 0.94


def _is_mps_flagship_eligible(
    *,
    total_gb: float | None,
    effective_logical_total_gb: float | None,
    cc_major: int | None,
    sm_count: int | None,
    relax_mode: str | None,
    kernel_mode: str | None,
    omm_relax_active: bool,
) -> bool:
    """Return True when hardware, logical VRAM budget, and runtime mode qualify for MPS flagship packing."""
    tot = float(total_gb or 0.0)
    logical_tot = tot if effective_logical_total_gb is None else float(effective_logical_total_gb)
    cc = int(cc_major or 0)
    sms = int(sm_count or 0)
    is_small_vram = 0.0 < tot < CUDA_MID_VRAM_TIER_GB
    return (
        (not is_small_vram)
        and tot >= CUDA_LARGE_VRAM_TIER_GB
        and logical_tot >= CUDA_LARGE_VRAM_TIER_GB
        and cc >= 9
        and sms >= 120
        and relax_mode == "gpu_tmol"
        and (not omm_relax_active)
        and kernel_mode in _O2_CUDA_KERNEL_MODES
    )


def _cuda_design_cotenancy_efficiency(
    worker_count: int,
    residue_count: int | None,
    *,
    total_gb: float | None = None,
    cc_major: int | None = None,
    sm_count: int | None = None,
    mps_active: bool = False,
    relax_mode: str | None = None,
    kernel_mode: str | None = None,
    effective_logical_total_gb: float | None = None,
    omm_relax_active: bool = False,
) -> float:
    """Empirical pure-AF2 design co-tenancy factor `alpha_gpu(k, N)` vs. 1 unchunked worker.

    Calibrated from Keep-Hot Barrier-Window sweeps (Track A Part A, N=100..740) across
    RTX A6000 (48 GB + 24 GB slice), L40 (48 GB Ada), and H100 PCIe (80 GB Hopper), plus
    paired Campaign 1 MPS sweeps on RTX PRO 6000 (188 SMs, 96 GB, sm_120) and H200 SXM
    (132 SMs, 141 GB, sm_90) under default ``tmol`` with cuEquivariance fast kernels.
    Uses 40/70 GiB thresholds (not literal 48/80) because real cards report 47.99/79.65 GiB.
    """
    k = max(1, int(worker_count))
    if k == 1:
        return 1.0
    n = int(residue_count or 250)
    tot = float(total_gb or 0.0)
    cc = int(cc_major or 0)
    is_small_vram = 0.0 < tot < CUDA_MID_VRAM_TIER_GB
    is_hbm_large = (not is_small_vram) and (tot >= CUDA_LARGE_VRAM_TIER_GB or (tot == 0.0 and cc >= 9))

    # Calibrated CUDA MPS uplift strictly scoped to measured flagship Hopper/Blackwell
    # (>= 70 GiB physical AND logical capped budget, cc >= 9, >= 120 SMs) under default
    # gpu_tmol (excluding omm-cuda relax overrides) with cuEquivariance fast kernels:
    # - N <= 160: k=2 (+54..71%, 1.16..1.29x lat), k=3 (+77..112% / +14.7..24.2% marg, 1.39..1.65x lat)
    # - 160 < N <= 224: k=2 (+44..56%, 1.28..1.38x lat)
    # - All other k (including k>=4, and k=3 for N>160) and N>224 stay strictly on the baseline curve.
    is_mps_flagship_tmol = bool(mps_active) and _is_mps_flagship_eligible(
        total_gb=total_gb,
        effective_logical_total_gb=effective_logical_total_gb,
        cc_major=cc_major,
        sm_count=sm_count,
        relax_mode=relax_mode,
        kernel_mode=kernel_mode,
        omm_relax_active=omm_relax_active,
    )
    if is_mps_flagship_tmol:
        if n <= 160 and k == 2:
            return 1.22
        if n <= 160 and k == 3:
            return 1.38
        if 160 < n <= 224 and k == 2:
            return 1.22

    if n <= 120:
        alpha = 1.08 if is_hbm_large else (0.98 if is_small_vram else 1.05)
    elif n <= 160:
        alpha = 1.08 if is_hbm_large else (0.94 if is_small_vram else 1.00)
    elif n <= 260:
        alpha = 1.00 if is_hbm_large else 0.92
    elif n <= 420:
        alpha = 0.97 if is_hbm_large else 0.85
    else:
        alpha = 0.96 if is_hbm_large else 0.82

    if k >= 3:
        # Multi-context thrashing above k=2 (measured -10% on L40 ubq_tmol, <=+7% on ubq_pyrosetta,
        # and -5%..+6% on pure design); keeps non-MPS auto capped at k=2.
        alpha /= (1.0 + 0.14 * (k - 2))
    return alpha


def estimate_relative_throughput(
    worker_count: int,
    residue_count: int | None,
    backend: str | None = None,
    *,
    chunked: bool = False,
    sm_count: int | None = None,
    mps_active: bool = False,
    total_gb: float | None = None,
    cc_major: int | None = None,
    kernel_mode: str | None = None,
    effective_logical_total_gb: float | None = None,
    relax_backend: str | None = None,
    trajectory_relax_backend: str | None = None,
    environ: dict | None = None,
) -> float:
    """Empirically calibrated Repairman-Roofline campaign throughput vs. 1 unchunked worker."""
    k = max(1, int(worker_count))
    mode = _effective_relax_mode(backend, environ=environ)
    d = _gpu_busy_fraction_prior(residue_count, backend, total_gb=total_gb, environ=environ)
    kappa = CHUNKING_SLOWDOWN_FACTOR if chunked else 1.0
    omm_active = _omm_cuda_relax_active(
        relax_backend=relax_backend,
        trajectory_relax_backend=trajectory_relax_backend,
        environ=environ,
    )
    alpha = _cuda_design_cotenancy_efficiency(
        k,
        residue_count,
        total_gb=total_gb,
        cc_major=cc_major,
        sm_count=sm_count,
        mps_active=mps_active,
        relax_mode=mode,
        kernel_mode=kernel_mode,
        effective_logical_total_gb=effective_logical_total_gb,
        omm_relax_active=omm_active,
    )
    return min(k / (1.0 - d + kappa * d), alpha / (kappa * d))


_O2_CUDA_KERNEL_MODES: frozenset[str] = frozenset({"cueq_o2", "ariax_o2"})
_ARIAX_SUPPORTED_CUDA_ARCHES: frozenset[tuple[int, int]] = frozenset({
    (8, 0),
    (8, 6),
    (8, 9),
    (9, 0),
    (12, 0),
})


def _should_disable_prealloc_for_ariax(
    env: Mapping[str, str],
    *,
    kernel_mode: str | None = None,
) -> bool:
    """Return True when CUDA worker should set XLA_PYTHON_CLIENT_PREALLOCATE=false for AFM_EXTERNAL_TAPE."""
    for key in ("XLA_PYTHON_CLIENT_PREALLOCATE", "XLA_CLIENT_PREALLOCATE"):
        if str(env.get(key) or "").strip():
            return False
    raw_tape = str(env.get("AFM_EXTERNAL_TAPE") or "").strip().lower()
    if raw_tape in _FALSE_ENV_VALUES:
        return False
    if kernel_mode is not None:
        return str(kernel_mode) == "ariax_o2"
    req_kb = str(env.get("FREEBINDCRAFT_KERNEL_BACKEND") or "auto").strip().lower()
    if req_kb in ("legacy", "off", "none", "disabled", "0", "false"):
        return False
    if _env_is_disabled("FREEBINDCRAFT_CUDA_FAST_KERNELS", env):
        return False
    if str(env.get("AFM_DISABLE") or "").strip().lower() in _TRUE_ENV_VALUES:
        return False
    raw_nt = str(env.get("AFM_NATIVE_TRUNK") or "").strip().lower()
    if raw_nt in _FALSE_ENV_VALUES:
        return False
    try:
        return importlib.util.find_spec("ariax_formers") is not None
    except Exception:
        return False


def _should_use_cuda_async_for_ariax(
    env: Mapping[str, str],
    *,
    kernel_mode: str | None = None,
) -> bool:
    """Return True when CUDA worker should pair ``cuda_async`` with ``PREALLOCATE=false`` for ariax-formers.

    Under default BFC + ``PREALLOCATE=false``, JAX disables ``XLA_PYTHON_CLIENT_MEM_FRACTION``
    and retains multi-GiB arenas across the process lifetime, starving external GPU helpers
    (``tmol`` / ``omm-cuda``) on 16-32 GiB GPUs. Pairing ``XLA_PYTHON_CLIENT_ALLOCATOR=cuda_async``
    activates FreeBindCraft's existing high-water release threshold (zero per-step thrash) and
    pre-subprocess ``cuMemPoolTrimTo(..., 0)`` trims while leaving explicit user allocator overrides untouched.
    """
    if not _should_disable_prealloc_for_ariax(env, kernel_mode=kernel_mode):
        return False
    for key in XLA_ALLOCATOR_ENV_VARS:
        if str(env.get(key) or "").strip():
            return False
    if _env_is_truthy("TF_FORCE_UNIFIED_MEMORY", env):
        return False
    return True


def _compute_ariax_external_tape_reserve_gib(
    *,
    total_gb: float,
    residue_count: int | None,
    backend: str | None = None,
    co_tenants: int = 1,
    rung: int = 0,
    planned_fraction: float = 0.0,
) -> float | None:
    """Compute non-tape VRAM reserve (GiB) exported as ``AFM_EXTERNAL_TAPE_RESERVE_GIB``.

    Accounts for CUDA context/driver headroom, AF2 heads/templates/StructureModule activations,
    resident weights/validation models + XLA workspace, external GPU helper headroom
    (``tmol`` / ``openmm``), and not-yet-launched co-tenant workers on staggered multi-worker runs.
    ``ariax-formers`` adds its own peak scratch bytes on top of this reserve.
    """
    total = float(total_gb or 0.0)
    if not math.isfinite(total) or total <= 0.0:
        return None
    eff_len = max(1, int(residue_count)) if (residue_count is not None and int(residue_count) > 0) else 256
    pair_bytes = float(eff_len) * float(eff_len) * 128.0 * 2.0
    ctx_and_safety_gb = max(2.5, total * 0.04)
    heads_tmpl_sm_gb = max(1.0, (36.0 * pair_bytes) / float(1024 ** 3))
    weights_and_rec0_gb = 1.2
    norm_backend = str(backend or "").strip().lower()
    if norm_backend == "tmol":
        helper_gb = 2.5
    elif norm_backend == "openmm":
        helper_gb = 1.5
    else:
        helper_gb = 0.75
    fbc_runtime_cushion_gb = 2.0
    single_reserve_gb = (
        ctx_and_safety_gb
        + heads_tmpl_sm_gb
        + weights_and_rec0_gb
        + helper_gb
        + fbc_runtime_cushion_gb
    )
    peers = max(1, int(co_tenants))
    if peers >= 2 and math.isfinite(float(planned_fraction)) and float(planned_fraction) > 0.0:
        # Already-launched lower rungs have already reduced live cuMemGetInfo() free VRAM;
        # reserve space only for not-yet-launched higher rungs so rung 0 never starves peers
        # and the final rung does not double-count earlier peers.
        remaining_peers = max(0, peers - 1 - max(0, int(rung)))
        single_reserve_gb += float(remaining_peers) * total * float(planned_fraction)
    return round(single_reserve_gb, 2)


def _apply_ariax_cuda_worker_env(
    env: dict,
    *,
    user_env: Mapping[str, str],
    kernel_mode: str | None,
    total_gb: float = 0.0,
    residue_count: int | None = None,
    backend: str | None = None,
    co_tenants: int = 1,
    rung: int = 0,
    planned_fraction: float = 0.0,
    cuda_cc: tuple[int, int] | None = None,
) -> None:
    """Apply ``ariax-formers`` CUDA runtime env guards without clobbering explicit user overrides."""
    disable_prealloc = _should_disable_prealloc_for_ariax(env, kernel_mode=kernel_mode)
    use_cuda_async = _should_use_cuda_async_for_ariax(env, kernel_mode=kernel_mode)
    if disable_prealloc:
        env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    if use_cuda_async:
        env["XLA_PYTHON_CLIENT_ALLOCATOR"] = "cuda_async"
    if kernel_mode == "ariax_o2":
        if not _env_has_nonempty(user_env, "AFM_CMDBUF"):
            env["AFM_CMDBUF"] = "0"
        if cuda_cc == (9, 0) and not _env_has_nonempty(user_env, "AFM_SM90_EXTRA_FAST"):
            env["AFM_SM90_EXTRA_FAST"] = "0"
        raw_tape = str(user_env.get("AFM_EXTERNAL_TAPE") or "").strip().lower()
        if (
            raw_tape not in _FALSE_ENV_VALUES
            and not _env_has_nonempty(user_env, "AFM_EXTERNAL_TAPE_RESERVE_GIB")
        ):
            reserve_gib = _compute_ariax_external_tape_reserve_gib(
                total_gb=total_gb,
                residue_count=residue_count,
                backend=backend,
                co_tenants=co_tenants,
                rung=rung,
                planned_fraction=planned_fraction,
            )
            if reserve_gib is not None:
                env["AFM_EXTERNAL_TAPE_RESERVE_GIB"] = f"{reserve_gib:.2f}"


def _resolve_cuda_kernel_mode(
    card_meta: dict | None,
    *,
    fast_kernels_enabled: bool = True,
    environ: dict | None = None,
) -> str:
    """Mirror cuda_utils.py's ariax-formers & cuEquivariance dispatch gates (pure stdlib)."""
    env = os.environ if environ is None else environ
    req_kb = str(env.get("FREEBINDCRAFT_KERNEL_BACKEND") or "auto").strip().lower()
    if (
        not fast_kernels_enabled
        or req_kb in ("off", "none", "disabled", "0", "false")
        or _env_is_disabled("FREEBINDCRAFT_CUDA_FAST_KERNELS", env)
    ):
        return "stock_or_cudnn_o3"
    flash_override = (env.get("FREEBINDCRAFT_CUDA_FLASH_ATTN") or "").strip().lower()
    if not card_meta:
        return "stock_or_cudnn_o3"

    cc_pair = (int(card_meta.get("cc_major", 0) or 0), int(card_meta.get("cc_minor", 0) or 0))
    afm_disabled = (
        str(env.get("AFM_DISABLE") or "").strip().lower() in _TRUE_ENV_VALUES
        or str(env.get("AFM_NATIVE_TRUNK") or "").strip().lower() in _FALSE_ENV_VALUES
    )
    afm_be = str(env.get("AFM_BACKEND") or "").strip().lower()
    has_ariax = bool(card_meta.get("has_ariax_formers_pkg"))
    if (
        req_kb in ("auto", "ariax", "ariax-formers", "ariax_formers", "afm", "native")
        and has_ariax
        and not afm_disabled
        and (not afm_be or afm_be in ("auto", "cuda"))
        and cc_pair in _ARIAX_SUPPORTED_CUDA_ARCHES
        and (req_kb != "auto" or not flash_override or flash_override in ("1", "true", "auto", "ariax"))
    ):
        return "ariax_o2"

    if flash_override and flash_override not in ("1", "true", "auto", "cueq", "cuequivariance"):
        return "stock_or_cudnn_o3"
    if bool(card_meta.get("has_cueq_pkg")) and cc_pair[0] >= 8:
        return "cueq_o2"
    return "stock_or_cudnn_o3"


def _env_has_nonempty(environ: dict, name: str) -> bool:
    """Return True iff ``name`` is set to a non-empty, non-whitespace value in ``environ``."""
    return bool((environ.get(name) or "").strip())


def _bounded_slice_bfc_gib(
    eff_frac: float,
    total_gb: float,
    free_gb: float,
    worker_count: int,
    *,
    has_telemetry: bool,
) -> float:
    """Compute effective per-worker BFC GiB bounded by live free VRAM per co-tenant."""
    if total_gb <= 0.0 or eff_frac <= 0.0 or worker_count <= 0:
        return 0.0
    slice_gib = float(eff_frac) * float(total_gb)
    if has_telemetry:
        slice_gib = min(slice_gib, max(0.0, float(free_gb)) / float(worker_count))
    return max(0.0, slice_gib)


def _effective_unchunked_cap_for_slice(
    actual_bfc_gib: float,
    *,
    kernel_mode: str,
    worker_count: int,
    mps_active: bool | None = None,
    environ: dict | None = None,
) -> int:
    env = os.environ if environ is None else environ
    if kernel_mode not in _O2_CUDA_KERNEL_MODES:
        return 384
    if _env_is_disabled("FREEBINDCRAFT_CUDA_UNCHUNKED_PREP", env):
        return 384
    env_override = (env.get("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN") or "").strip()
    if env_override:
        try:
            return max(384, int(env_override))
        except ValueError:
            pass
    # Apply boundary buffer for k >= 2 so float/driver jitter never drops a worker off a tier cliff.
    # Suppress expanded tiers when multi-worker packing (k >= 2) or NVIDIA MPS is active.
    margin = TIER_SAFETY_MARGIN_GB if worker_count >= 2 else 0.0
    allow_expanded = cuda_expanded_tiers_allowed(
        environ=env, workers_per_gpu=worker_count, mps_active=mps_active
    )
    return recommended_cuda_unchunked_max_len(
        max(0.0, actual_bfc_gib - margin),
        allow_expanded=allow_expanded,
    )


def _effective_val_unchunked_cap_for_slice(
    actual_bfc_gib: float,
    *,
    kernel_mode: str,
    worker_count: int,
    environ: dict | None = None,
) -> int:
    env = os.environ if environ is None else environ
    if kernel_mode not in _O2_CUDA_KERNEL_MODES:
        return 384
    if _env_is_disabled("FREEBINDCRAFT_CUDA_UNCHUNKED_PREP", env):
        return 384
    for var_name in ("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", "FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"):
        val_override = (env.get(var_name) or "").strip()
        if val_override:
            try:
                return max(384, int(val_override))
            except ValueError:
                break
    grad_override = (env.get("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN") or "").strip()
    if grad_override:
        try:
            return max(384, int(grad_override))
        except ValueError:
            pass
    margin = TIER_SAFETY_MARGIN_GB if worker_count >= 2 else 0.0
    return recommended_cuda_val_unchunked_max_len(max(0.0, actual_bfc_gib - margin))


def _straddling_range_hits_cliff(
    min_res: int | None,
    max_res: int | None,
    solo_tier_cap: int,
    cand_tier_cap: int,
) -> bool:
    """Return True if any length in ``[min_res, max_res]`` that solo unchunks becomes chunked."""
    if not max_res:
        return False
    lo = int(min_res) if (min_res is not None and int(min_res) > 0) else int(max_res)
    hi = int(max_res)
    if lo > hi:
        lo = hi
    # Solo runs at least some lengths unchunked iff lo <= solo_tier_cap.
    if lo > solo_tier_cap:
        return False
    return cand_tier_cap < min(hi, solo_tier_cap)


def choose_cuda_workers_for_card(
    config: dict,
    free_gb: float,
    residue_count: int | None,
    backend: str | None = None,
    *,
    total_gb: float | None = None,
    min_residue_count: int | None = None,
    target_residue_count: int | None = None,
    binder_length_min: int | None = None,
    binder_length_max: int | None = None,
    card_meta: dict | None = None,
    host_ceiling: int | None = None,
    cpu_ceiling: int | None = None,
    fast_kernels_enabled: bool = True,
    cache_slots: int = 1,
    mps_active: bool = False,
    has_telemetry: bool | None = None,
    environ: dict | None = None,
    relax_backend: str | None = None,
    trajectory_relax_backend: str | None = None,
) -> tuple[int, dict]:
    """Select optimal worker count for one CUDA card with full decision trace."""
    env = os.environ if environ is None else environ
    residue_count, min_residue_count = _resolve_length_bounds(
        residue_count,
        min_residue_count,
        target_residue_count=target_residue_count,
        binder_length_min=binder_length_min,
        binder_length_max=binder_length_max,
    )
    requested = config["workers_per_gpu"]
    max_cap = max(1, int(config["max_workers_per_gpu"]))
    raw_cap = config.get("gpu_memory_cap", "auto")
    cap = resolve_effective_gpu_memory_cap(raw_cap, platform_name="cuda")
    kernel_mode = _resolve_cuda_kernel_mode(card_meta, fast_kernels_enabled=fast_kernels_enabled, environ=env)
    raw_compute_mode = (card_meta or {}).get("compute_mode")
    compute_mode = raw_compute_mode if type(raw_compute_mode) is int else None
    cc_major = int((card_meta or {}).get("cc_major", 0) or 0) or None
    sm_count = int((card_meta or {}).get("sm_count", 0) or 0) or None
    tot = float(total_gb or 0.0)
    free = float(free_gb or 0.0)
    if has_telemetry is None:
        has_telemetry = free > 0.0 and (total_gb is None or tot > 0.0)
    effective_total = tot if tot > 0.0 else free
    explicit_xla_frac = explicit_xla_fraction_value(env)

    def _effective_frac_for_k(k: int) -> float:
        if k <= 0:
            return 0.0
        if has_telemetry and effective_total > 0.0:
            planned = design_worker_memory_fractions(
                free,
                effective_total,
                k,
                backend=backend,
                memory_cap=cap,
                relax_backend=relax_backend,
                trajectory_relax_backend=trajectory_relax_backend,
            )[0]
        else:
            planned = _fallback_xla_fraction_without_telemetry(raw_cap, backend=backend) if k == 1 else 0.0
        if explicit_xla_frac is not None:
            if k >= 2:
                return min(explicit_xla_frac, planned)
            return explicit_xla_frac
        return planned

    def _trace(k: int, reason: str, **extra) -> tuple[int, dict]:
        frac = _effective_frac_for_k(k)
        raw_bfc = frac * effective_total if (has_telemetry and effective_total > 0.0 and frac > 0.0) else 0.0
        actual_bfc = _bounded_slice_bfc_gib(
            frac, effective_total, free, k, has_telemetry=has_telemetry,
        ) if (has_telemetry and k > 0) else 0.0
        tier_cap = (
            _effective_unchunked_cap_for_slice(actual_bfc, kernel_mode=kernel_mode, worker_count=k, environ=env)
            if (k > 0 and raw_bfc > 0.0)
            else 384
        )
        chunked = bool(k > 0 and residue_count and int(residue_count) > tier_cap)
        return k, {
            "requested": requested,
            "granted": k,
            "workers": k,
            "reason": reason,
            "cap": cap,
            "kernel_mode": kernel_mode,
            "memory_fraction": frac,
            "bfc_slice_gb": round(actual_bfc, 2),
            "unchunked_max_len": tier_cap if (k > 0 and kernel_mode in _O2_CUDA_KERNEL_MODES and raw_bfc > 0.0) else None,
            "chunked": chunked,
            **extra,
        }

    if compute_mode == 2:
        warnings.warn("CUDA device is in PROHIBITED compute mode; skipping device.", RuntimeWarning)
        return _trace(0, "prohibited_compute_mode")

    if has_telemetry and effective_total > 0.0:
        solo_planned = design_worker_memory_fractions(
            free,
            effective_total,
            1,
            backend=backend,
            memory_cap=cap,
            relax_backend=relax_backend,
            trajectory_relax_backend=trajectory_relax_backend,
        )[0]
        if solo_planned <= 0.0 and explicit_xla_frac is None:
            warnings.warn(
                f"GPU has only {free:.2f}/{effective_total:.2f} GiB free, leaving 0.0 GiB under "
                f"--gpu-memory-cap {cap:.2f} after reserves.",
                RuntimeWarning,
            )
            return _trace(0, "card_above_memory_cap")

    if requested == 1:
        return _trace(1, "default_single")

    def _mps_hint_target_k(granted_k: int) -> int | None:
        if requested != "auto" or mps_active or not residue_count or not has_telemetry:
            return None
        if xla_allocator_is_unenforceable(env):
            return None
        default_cap_h = resolve_effective_gpu_memory_cap("auto", platform_name="cuda")
        logical_tot_h = (
            min(effective_total, effective_total * (float(cap) / float(default_cap_h)))
            if (effective_total > 0.0 and default_cap_h > 0.0)
            else effective_total
        )
        if int(residue_count) > 224:
            return None
        relax_mode_h = _effective_relax_mode(backend, environ=env)
        omm_active_h = _omm_cuda_relax_active(
            relax_backend=relax_backend,
            trajectory_relax_backend=trajectory_relax_backend,
            environ=env,
        )
        if not _is_mps_flagship_eligible(
            total_gb=effective_total,
            effective_logical_total_gb=logical_tot_h,
            cc_major=cc_major,
            sm_count=sm_count,
            relax_mode=relax_mode_h,
            kernel_mode=kernel_mode,
            omm_relax_active=omm_active_h,
        ):
            return None
        mps_k, _ = choose_cuda_workers_for_card(
            config,
            free_gb,
            residue_count,
            backend=backend,
            total_gb=total_gb,
            min_residue_count=min_residue_count,
            target_residue_count=target_residue_count,
            binder_length_min=binder_length_min,
            binder_length_max=binder_length_max,
            card_meta=card_meta,
            host_ceiling=host_ceiling,
            cpu_ceiling=cpu_ceiling,
            fast_kernels_enabled=fast_kernels_enabled,
            cache_slots=cache_slots,
            mps_active=True,
            has_telemetry=has_telemetry,
            relax_backend=relax_backend,
            trajectory_relax_backend=trajectory_relax_backend,
            environ=env,
        )
        return mps_k if mps_k > granted_k else None

    if compute_mode in (1, 3) and not mps_active:
        if requested != "auto" and int(requested) > 1:
            warnings.warn(
                "CUDA device is in Exclusive compute mode without MPS; capping workers_per_gpu to 1.",
                RuntimeWarning,
            )
        hint_k = _mps_hint_target_k(1)
        extra = {"mps_hint_target_k": hint_k} if hint_k else {}
        return _trace(1, "exclusive_compute_mode", **extra)

    if xla_allocator_is_unenforceable(env):
        warnings.warn(
            "Active XLA allocator / TF_FORCE_UNIFIED_MEMORY cannot enforce per-worker BFC memory fractions; "
            "capping packed workers to 1 per GPU.",
            RuntimeWarning,
        )
        return _trace(1, "unenforceable_allocator")

    if not has_telemetry:
        if requested != "auto" and int(requested) > 1:
            warnings.warn(
                "GPU VRAM telemetry unavailable; capping packed workers to 1 per GPU to prevent OOM.",
                RuntimeWarning,
            )
        return _trace(1, "no_vram_telemetry")

    hc = max(1, int(host_ceiling)) if host_ceiling is not None else MAXIMUM_WORKERS_PER_GPU
    cc = max(1, int(cpu_ceiling)) if cpu_ceiling is not None else MAXIMUM_WORKERS_PER_GPU

    if requested == "auto":
        if not residue_count:
            return _trace(1, "unknown_residue_count")
        k_upper = max(1, min(AUTOMATIC_WORKERS_PER_GPU, max_cap, hc, cc))
    else:
        req_n = int(requested)
        k_upper = max(1, min(req_n, max_cap, hc))

    bfc_need = (
        estimate_design_bfc_memory_gb(
            residue_count,
            kernel_mode=kernel_mode,
            cache_slots=cache_slots,
        )
        if residue_count
        else 0.0
    )
    packed_bfc_need = bfc_need * (1.0 + PACK_FIT_SLACK)

    # Use worst-case (maximum) total length for saturation scoring so wide ranges
    # (e.g. N=100..204) never sneak past documented N<=160 / N<=420 saturation cutoffs.
    tput_res = residue_count

    # Scale logical VRAM budget downward if an explicit --gpu-memory-cap restricts a
    # flagship GPU below default occupancy (e.g., capping a 96 GiB card to 24/32 GiB).
    default_cuda_cap = resolve_effective_gpu_memory_cap("auto", platform_name="cuda")
    logical_total_gb = (
        min(effective_total, effective_total * (float(cap) / float(default_cuda_cap)))
        if (effective_total > 0.0 and default_cuda_cap > 0.0)
        else effective_total
    )

    candidates: list[dict] = []
    for k in range(1, k_upper + 1):
        eff_frac = _effective_frac_for_k(k)
        actual_bfc = _bounded_slice_bfc_gib(
            eff_frac, effective_total, free, k, has_telemetry=has_telemetry,
        )
        eff_slots_k = effective_design_lru_slots(
            cache_slots,
            effective_vram_gib=actual_bfc,
            max_total_len=residue_count,
            backend="cuda",
        )
        bfc_need_k = (
            estimate_design_bfc_memory_gb(
                residue_count,
                kernel_mode=kernel_mode,
                cache_slots=eff_slots_k,
            )
            if residue_count
            else 0.0
        )
        packed_bfc_need_k = bfc_need_k * (1.0 + PACK_FIT_SLACK) if k >= 2 else bfc_need_k
        tier_cap = _effective_unchunked_cap_for_slice(
            actual_bfc, kernel_mode=kernel_mode, worker_count=k, mps_active=mps_active, environ=env,
        )
        chunked = bool(residue_count and int(residue_count) > tier_cap)
        fits_mem = (
            eff_frac >= MIN_XLA_MEM_FRACTION
            and (not residue_count or actual_bfc >= packed_bfc_need_k)
        )
        rel_tput = estimate_relative_throughput(
            k,
            tput_res,
            backend,
            chunked=chunked,
            sm_count=sm_count,
            mps_active=mps_active,
            total_gb=effective_total,
            cc_major=cc_major,
            kernel_mode=kernel_mode,
            effective_logical_total_gb=logical_total_gb,
            relax_backend=relax_backend,
            trajectory_relax_backend=trajectory_relax_backend,
            environ=env,
        )
        candidates.append({
            "k": k,
            "fits_mem": fits_mem,
            "actual_bfc": actual_bfc,
            "eff_cache_slots": eff_slots_k,
            "bfc_need": bfc_need_k,
            "tier_cap": tier_cap,
            "chunked": chunked,
            "rel_tput": rel_tput,
        })

    solo_tier_cap = candidates[0]["tier_cap"]

    if requested != "auto":
        # Explicit manual workers_per_gpu: pick highest memory-safe k <= k_upper.
        feasible = [c for c in candidates if c["fits_mem"]]
        chosen = feasible[-1] if feasible else candidates[0]
        if chosen["k"] < int(requested):
            warnings.warn(
                f"Capping explicit --workers-per-gpu {requested} to {chosen['k']} due to "
                f"memory/host ceiling (need ~{packed_bfc_need:.1f} GiB BFC/worker under cap={cap:.2f}).",
                RuntimeWarning,
            )
        if chosen["k"] >= 2 and _straddling_range_hits_cliff(min_residue_count, residue_count, solo_tier_cap, chosen["tier_cap"]):
            flash_chunks_on = (
                fast_kernels_enabled
                and kernel_mode in _O2_CUDA_KERNEL_MODES
                and not _env_is_disabled("FREEBINDCRAFT_CUDA_FLASH_CHUNKS", env)
            )
            if flash_chunks_on:
                raw_chunk = (env.get("FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE") or "").strip()
                override_chunk = None
                if raw_chunk:
                    try:
                        cand_chunk = int(raw_chunk)
                        if cand_chunk in CUDA_FLASH_CHUNK_SIZES:
                            override_chunk = cand_chunk
                    except ValueError:
                        pass
                if override_chunk is not None:
                    chunk_note = (
                        f"triggering Flash-safe cliff chunking (subbatch_size={override_chunk} via "
                        "FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE override in {32, 64, 128} "
                        "under cueq_tri_attn; non-Flash/FP32 falls back to subbatch_size=4)."
                    )
                else:
                    flash_chunk = recommended_cuda_flash_chunk_size(residue_count, chosen["actual_bfc"])
                    chunk_note = (
                        f"triggering Flash-safe cliff chunking (subbatch_size={flash_chunk} in {{32, 64, 128}} "
                        "under cueq_tri_attn; non-Flash/FP32 falls back to subbatch_size=4)."
                    )
            else:
                chunk_note = "triggering non-Flash subbatch_size=4 chunking."
            warnings.warn(
                f"--workers-per-gpu {chosen['k']} reduces JAX BFC slice to {chosen['actual_bfc']:.1f} GiB "
                f"(unchunked cap={chosen['tier_cap']} < solo cap={solo_tier_cap} for N={residue_count}), "
                + chunk_note,
                RuntimeWarning,
            )
        return _trace(
            chosen["k"],
            "explicit_capped" if chosen["k"] < int(requested) else "explicit",
            relative_throughput=round(chosen["rel_tput"], 2),
        )

    # Smart auto mode: hard unchunking-cliff protection (including straddling length ranges)
    # + Repairman-Roofline marginal gain ranking.
    eligible = [c for c in candidates if c["fits_mem"]]
    cliff_vetoed = False
    unchunked_eligible = [
        c for c in eligible
        if c["k"] == 1 or not _straddling_range_hits_cliff(min_residue_count, residue_count, solo_tier_cap, c["tier_cap"])
    ]
    if len(unchunked_eligible) < len(eligible):
        cliff_vetoed = True
    eligible = unchunked_eligible or [candidates[0]]

    best = eligible[0]
    for cand in eligible[1:]:
        hurdle = AUTO_PACK_GAIN_THRESHOLD_K2 if cand["k"] == 2 else AUTO_PACK_GAIN_THRESHOLD_K3_PLUS
        if cand["rel_tput"] >= best["rel_tput"] * (1.0 + hurdle):
            best = cand

    if best["k"] == 1:
        if cliff_vetoed:
            reason = "auto_unchunking_cliff_protected"
        elif k_upper == 1:
            reason = "auto_ceiling_1"
        elif len(eligible) == 1:
            reason = "auto_memory_bound"
        else:
            reason = "auto_gpu_saturated"
    else:
        reason = "auto_cliff_capped" if cliff_vetoed else "auto_throughput_optimal"
    hint_k = _mps_hint_target_k(best["k"])
    extra = {"mps_hint_target_k": hint_k} if hint_k else {}
    return _trace(best["k"], reason, relative_throughput=round(best["rel_tput"], 2), **extra)


def design_workers_per_gpu(
    config: dict,
    free_gb: float,
    residue_count: int | None,
    backend: str | None = None,
    *,
    total_gb: float | None = None,
    min_residue_count: int | None = None,
    target_residue_count: int | None = None,
    binder_length_min: int | None = None,
    binder_length_max: int | None = None,
    card_meta: dict | None = None,
    fast_kernels_enabled: bool = True,
    cache_slots: int = 1,
) -> int:
    """Backward-compatible entry returning the planned worker count for a single CUDA GPU."""
    workers, _ = choose_cuda_workers_for_card(
        config,
        free_gb,
        residue_count,
        backend=backend,
        total_gb=total_gb,
        min_residue_count=min_residue_count,
        target_residue_count=target_residue_count,
        binder_length_min=binder_length_min,
        binder_length_max=binder_length_max,
        card_meta=card_meta,
        fast_kernels_enabled=fast_kernels_enabled,
        cache_slots=cache_slots,
    )
    return workers


def _metal_flash_plan_details(
    info: dict,
    *,
    fast_kernels_enabled: bool,
    environ: dict | None = None,
) -> tuple[bool, bool, bool]:
    """Return ``(has_flash_memory_credit, nax_qualified, o2_dbias)`` via resolve_metal_flash_selection."""
    env = os.environ if environ is None else environ
    effective_env = env
    if info.get("metal_fbc_caps") is not None:
        caps = int(info["metal_fbc_caps"])
    elif (
        "has_metal_nax" in info
        or "has_metal_simdgroup_flash" in info
        or "has_metal_r2_nax" in info
        or "has_metal_o2_dbias" in info
    ):
        caps = 0
        if info.get("has_metal_nax", False):
            # Preserve explicit has_metal_r2_nax=False (0x12) vs full R2 NAX (0x1a).
            caps |= 0x1A if info.get("has_metal_r2_nax", True) else 0x12
        if info.get("has_metal_simdgroup_flash", False):
            caps |= 0x30
        if info.get("has_metal_o2_dbias", False):
            caps |= 0x40
        if info.get("has_metal_native_batched_ffi", False):
            caps |= 0x80
        if info.get("has_metal_super_kernels", False):
            caps |= 0x100
        if info.get("has_metal_wave5_kernels", False):
            caps |= 0x200
        if (
            environ is None
            and "FREEBINDCRAFT_METAL_SIMDGROUP_FLASH" not in env
            and "METALJAX_FORCE_SIMDGROUP_FLASH" not in env
            and info.get("metal_simdgroup_opt_in", False)
        ):
            effective_env = dict(env)
            effective_env["FREEBINDCRAFT_METAL_SIMDGROUP_FLASH"] = "1"
    else:
        # Backward-compatible test fixtures providing only `has_metal_flash`.
        caps = 0x1F if info.get("has_metal_flash", False) else 0x00

    strict_false = frozenset({"0", "false", "f", "no", "n", "off"})
    strict_true = frozenset({"1", "true", "t", "yes", "y", "on"})
    if (
        not fast_kernels_enabled
        or (effective_env.get("FREEBINDCRAFT_METAL_FAST_KERNELS") or "").strip().lower() in strict_false
        or (effective_env.get("FREEBINDCRAFT_NO_FAST_KERNELS") or "").strip().lower() in strict_true
    ):
        return False, False, False

    policy_mod = _load_metal_execution_policy()
    if policy_mod is not None and hasattr(policy_mod, "resolve_metal_flash_selection"):
        sel = policy_mod.resolve_metal_flash_selection(
            caps,
            effective_env,
            flash_disabled_override=(not fast_kernels_enabled),
        )
        flash_credit = bool(sel["flash_memory_credit"])
        nax_q = bool(sel["nax_qualified"])
        o2_dbias = bool(flash_credit and sel.get("o2_dbias", False))
        return flash_credit, nax_q, o2_dbias

    # Conservative fallback if policy file is absent outside repo checkout.
    if not fast_kernels_enabled:
        return False, False, False
    has_nax = (caps & 0x12) == 0x12
    has_r2_nax = (caps & 0x1A) == 0x1A
    has_sg = (caps & 0x30) == 0x30
    has_o2 = (caps & 0x40) != 0
    force_sg = effective_env.get("METALJAX_FORCE_SIMDGROUP_FLASH") == "1"
    sg_opt_in = (
        (effective_env.get("FREEBINDCRAFT_METAL_SIMDGROUP_FLASH") or "").strip().lower()
        in ("1", "true", "yes", "on")
        or force_sg
    )
    strict_false = frozenset({"0", "false", "f", "no", "n", "off"})
    strict_true = frozenset({"1", "true", "t", "yes", "y", "on"})
    if (effective_env.get("FREEBINDCRAFT_METAL_FAST_KERNELS") or "").strip().lower() in strict_false:
        return False, False, False
    if (effective_env.get("FREEBINDCRAFT_NO_FAST_KERNELS") or "").strip().lower() in strict_true:
        return False, False, False
    if (effective_env.get("FREEBINDCRAFT_METAL_FLASH_ATTN") or "").strip().lower() in strict_false:
        return False, False, False
    qkvg_ok = (effective_env.get("FREEBINDCRAFT_METAL_FLASH_QKVG") or "").strip().lower() not in strict_false
    if force_sg and has_sg:
        return True, False, has_o2
    if has_nax:
        nax_q = bool(has_r2_nax and qkvg_ok)
        return nax_q, nax_q, bool(nax_q and has_o2)
    if has_sg and sg_opt_in:
        return True, False, has_o2
    return False, False, False


def _metal_flash_plan_flags(
    info: dict,
    *,
    fast_kernels_enabled: bool,
    environ: dict | None = None,
) -> tuple[bool, bool]:
    """Return ``(has_flash_memory_credit, nax_qualified)`` via shared resolve_metal_flash_selection."""
    flash_credit, nax_q, _o2_dbias = _metal_flash_plan_details(
        info,
        fast_kernels_enabled=fast_kernels_enabled,
        environ=environ,
    )
    return flash_credit, nax_q


def _plan_metal_workers(
    config: dict,
    gpu_id: str,
    *,
    residue_count: int | None = None,
    min_residue_count: int | None = None,
    target_residue_count: int | None = None,
    binder_length_min: int | None = None,
    binder_length_max: int | None = None,
    trajectory_budget: int | None = None,
    backend: str | None = None,
    fast_kernels_enabled: bool = True,
    return_unbounded_count: bool = False,
):
    """Build a memory-budgeted worker plan for Apple Silicon unified memory."""
    residue_count, _min_residue_count = _resolve_length_bounds(
        residue_count,
        min_residue_count,
        target_residue_count=target_residue_count,
        binder_length_min=binder_length_min,
        binder_length_max=binder_length_max,
    )
    requested = config["workers_per_gpu"]
    max_cap = max(1, int(config["max_workers_per_gpu"]))
    cap = resolve_effective_gpu_memory_cap(config.get("gpu_memory_cap", "auto"), platform_name="metal")
    info = discover_metal_device(probe_runtime=True)
    if info is None:
        return ([], 0) if return_unbounded_count else []

    total_gb = info["total_gb"]
    claimed_gb = info["claimed_gb"]
    avail_gb = float(info.get("available_gb", max(0.0, total_gb - claimed_gb)) or 0.0)
    rws_gb = info.get("recommended_working_set_gb")
    has_flash, nax_qualified, o2_dbias = _metal_flash_plan_details(
        info, fast_kernels_enabled=fast_kernels_enabled,
    )
    helper_gb = (
        METAL_TMOL_HELPER_GB if backend == "tmol"
        else (METAL_OPENMM_HELPER_GB if backend == "openmm" else 0.0)
    )

    sys_gb = cap * total_gb
    sys_mb = int(math.floor(sys_gb * 1024.0))
    explicit_sys_mb = _parse_optional_positive_int_env(os.environ, "METALJAX_MEM_SYS_MB")
    if explicit_sys_mb is not None:
        sys_mb = min(sys_mb, explicit_sys_mb)
        sys_gb = sys_mb / 1024.0

    explicit_budget_mb = _parse_optional_positive_int_env(os.environ, "METALJAX_MEM_BUDGET_MB")
    explicit_budget_gb = (explicit_budget_mb / 1024.0) if explicit_budget_mb is not None else None

    # Hold back a drift cushion for multi-worker admission so small macOS fluctuations
    # during staggered startup don't cause a fatal preflight refusal in worker 1.
    drift_cushion_gb = min(4.0, total_gb / 16.0)
    raw_headroom_gb = max(0.0, sys_gb - claimed_gb)
    packed_headroom_gb = max(0.0, raw_headroom_gb - drift_cushion_gb)
    def _need_gb_for_workers(cand_k: int) -> float:
        if not residue_count:
            return 0.0
        return estimate_metal_working_set_gb(
            residue_count,
            flash_attention=has_flash,
            nax_qualified=nax_qualified,
            total_gb=total_gb,
            co_tenants=max(1, int(cand_k)),
            o2_dbias=o2_dbias,
        )

    def _need_mb_for_workers(cand_k: int) -> int:
        return int(math.ceil(_need_gb_for_workers(cand_k) * 1024.0)) if residue_count else 0

    def _effective_worker_budget_gb(cand_k: int) -> float:
        if cand_k == 1:
            base = max(4.0, sys_gb - helper_gb)
        else:
            base = max(0.0, (packed_headroom_gb / float(cand_k)) - helper_gb)
        if rws_gb is not None and rws_gb > 0.0:
            base = min(base, float(rws_gb))
        if explicit_budget_gb is not None:
            base = min(base, explicit_budget_gb)
        return base

    def _effective_worker_budget_mb(cand_k: int) -> int:
        # Match the exact floored MiB budget exported as METALJAX_MEM_BUDGET_MB so an
        # admitted worker can never immediately trip preflight MemoryError on rounding.
        gb = min(_effective_worker_budget_gb(cand_k), max(4.0, sys_gb))
        return int(math.floor(max(0.0, gb) * 1024.0))

    if requested == 1:
        k = 1
        reason = "metal_default_single"
    elif requested == "auto":
        # Empirically calibrated from Apple M5 Max (128 GB unified, Metal 4 NAX Flash):
        # k=2 delivers +23-38% pure AF2 design speedup (N=100..146) and 1.76x tmol bridge
        # with 0 pageouts, while N>=224 saturates (1.06-1.07x). Unlock k=2 strictly on
        # qualified M5 NAX >=96 GiB unified hosts for N<=160 when live headroom, host RAM,
        # and CPU core ceilings all admit both workers.
        per_worker_host_gb = TMOL_HOST_MEMORY_PER_WORKER_GB if backend == "tmol" else HOST_MEMORY_PER_WORKER_GB
        metal_host_ceiling = max(1, int(avail_gb // per_worker_host_gb))
        metal_cpu_ceiling = cpu_core_worker_ceiling(1, backend=backend)
        auto_ceiling = min(2, max_cap, metal_host_ceiling, metal_cpu_ceiling)
        if not residue_count:
            k = 1
            reason = "metal_auto_unknown_size"
        elif not has_flash:
            k = 1
            reason = "metal_auto_no_flash"
        elif not nax_qualified:
            k = 1
            reason = "metal_auto_non_nax"
        elif total_gb < METAL_AUTO_MIN_RAM_GB:
            k = 1
            reason = "metal_auto_ram_conservative"
        elif int(residue_count) > METAL_AUTO_MAX_RESIDUES:
            k = 1
            reason = "metal_auto_saturated"
        elif auto_ceiling < 2:
            k = 1
            reason = "metal_auto_ceiling_1"
        elif _effective_worker_budget_mb(2) >= _need_mb_for_workers(2):
            k = 2
            reason = "metal_auto_packed"
        else:
            k = 1
            reason = "metal_auto_memory_bound"
    else:
        req_n = max(1, min(int(requested), max_cap))
        if req_n > 1 and total_gb < METAL_MIN_PACKING_RAM_GB:
            warnings.warn(
                f"Apple Silicon host has {total_gb:.0f} GiB unified memory (< {METAL_MIN_PACKING_RAM_GB:.0f} GiB); "
                "capping Metal workers to 1 to prevent system memory pressure.",
                RuntimeWarning,
            )
            k = 1
            reason = "metal_low_ram_capped"
        elif req_n > 1 and not residue_count:
            warnings.warn(
                "Target residue count unavailable; capping Apple Silicon workers to 1 to prevent OOM.",
                RuntimeWarning,
            )
            k = 1
            reason = "metal_unknown_size_capped"
        elif req_n > 1:
            max_fit = 1
            for cand_k in range(2, req_n + 1):
                if _effective_worker_budget_mb(cand_k) >= _need_mb_for_workers(cand_k):
                    max_fit = cand_k
            k = max_fit
            if k < req_n:
                packed_need_gb = _need_gb_for_workers(req_n)
                warnings.warn(
                    f"Capping Apple Silicon --workers-per-gpu {req_n} to {k} "
                    f"(headroom {raw_headroom_gb:.1f} GiB under cap={cap:.2f}, need ~{packed_need_gb:.1f} GiB + {helper_gb:.1f} GiB helper/worker).",
                    RuntimeWarning,
                )
                reason = "metal_explicit_memory_capped"
            else:
                reason = "metal_explicit"
        else:
            k = req_n
            reason = "metal_explicit"

    if config.get("design_workers") is not None:
        k = min(k, int(config["design_workers"]))
    unbounded_count = k
    if trajectory_budget is not None and trajectory_budget > 0:
        k = min(k, int(trajectory_budget))

    per_worker_budget_gb = max(4.0, _effective_worker_budget_gb(k))
    # Never exceed sys_gb even on k=1.
    per_worker_budget_gb = min(per_worker_budget_gb, max(4.0, sys_gb))
    budget_mb = int(math.floor(per_worker_budget_gb * 1024.0))

    plan = [
        {
            "gpu": gpu_id,
            "card": 0,
            "rung": rung,
            "platform": "metal",
            "memory_cap": cap,
            "memory_fraction": 0.0,
            "unchunked_max_len": None,
            "metal_sys_mb": sys_mb,
            "metal_budget_mb": budget_mb,
            "metal_fbc_caps": info.get("metal_fbc_caps"),
            "metal_o2_dbias": o2_dbias,
            "residue_count": residue_count,
            "decision": (
                f"metal:0 requested={requested} granted={k} ({reason}, cap={cap:.2f}, "
                f"sys={sys_mb}MiB, budget={budget_mb}MiB/worker, flash={has_flash}, "
                f"nax={nax_qualified}, o2_dbias={o2_dbias})"
            ),
        }
        for rung in range(k)
    ]
    return (plan, unbounded_count) if return_unbounded_count else plan


def _plan_tpu_workers(
    config: dict,
    tpu_devices: list[str],
    *,
    trajectory_budget: int | None = None,
    return_unbounded_count: bool = False,
):
    """Build strict 1-worker-per-chip Cloud TPU plan (VFIO enforces exclusive chip ownership)."""
    tpu_env = _load_tpu_env()
    assert tpu_env is not None

    accel = tpu_env.tpu_accelerator_name() or "tpu"
    requested_total = config.get("design_workers")
    max_workers = len(tpu_devices)
    if requested_total is not None:
        max_workers = min(max_workers, max(1, int(requested_total)))
    unbounded_total = max_workers
    if trajectory_budget is not None and int(trajectory_budget) > 0:
        max_workers = min(max_workers, int(trajectory_budget))

    plan: list[dict] = []
    for idx, dev_id in enumerate(tpu_devices[:max_workers]):
        chip = tpu_env.parse_tpu_chip_id(dev_id)
        plan.append({
            "worker_id": idx,
            "gpu": dev_id,
            "card": chip,
            "slot": 0,
            "rung": 0,
            "platform": "tpu",
            "memory_fraction": None,
            "memory_cap": None,
            "decision": (
                f"TPU chip {chip} ({accel}): 1 worker/chip "
                f"(total={max_workers}/{len(tpu_devices)} chips, exclusive VFIO)"
            ),
        })
    return (plan, unbounded_total) if return_unbounded_count else plan


def plan_design_workers(
    config: dict,
    *,
    residue_count: int | None = None,
    min_residue_count: int | None = None,
    target_residue_count: int | None = None,
    binder_length_min: int | None = None,
    binder_length_max: int | None = None,
    trajectory_budget: int | None = None,
    backend: str | None = None,
    fast_kernels_enabled: bool = True,
    cache_slots: int = 1,
    return_unbounded_count: bool = False,
    relax_backend: str | None = None,
    trajectory_relax_backend: str | None = None,
):
    """Build the concrete worker-to-GPU plan in one pass across CUDA or Apple Silicon Metal."""
    gpus = selected_design_gpus(config.get("gpu_ids"))
    if not gpus:
        return ([], 0) if return_unbounded_count else []

    if gpus and all(_is_tpu_gpu_id(g) for g in gpus):
        return _plan_tpu_workers(
            config,
            gpus,
            trajectory_budget=trajectory_budget,
            return_unbounded_count=return_unbounded_count,
        )

    if len(gpus) == 1 and _is_metal_gpu_id(gpus[0]):
        return _plan_metal_workers(
            config,
            gpus[0],
            residue_count=residue_count,
            min_residue_count=min_residue_count,
            target_residue_count=target_residue_count,
            binder_length_min=binder_length_min,
            binder_length_max=binder_length_max,
            trajectory_budget=trajectory_budget,
            backend=backend,
            fast_kernels_enabled=fast_kernels_enabled,
            return_unbounded_count=return_unbounded_count,
        )

    packing = config["workers_per_gpu"] != 1
    gpu_memory = design_gpu_memory_gb()
    gpu_caps = design_gpu_capabilities()
    host_ceiling = host_memory_worker_ceiling(len(gpus), backend=backend) if packing else 1
    cpu_ceiling = cpu_core_worker_ceiling(len(gpus), backend=backend) if packing else 1
    mps_covered_gpus = _nvidia_mps_active_gpus(gpus, gpu_caps=gpu_caps) if packing else set()
    raw_cap = config.get("gpu_memory_cap", "auto")
    cap = resolve_effective_gpu_memory_cap(raw_cap, platform_name="cuda")
    explicit_xla_frac = explicit_xla_fraction_value()

    per_card: list[int] = []
    card_traces: dict[str, dict] = {}
    card_telemetry: dict[str, tuple[bool, float, float]] = {}

    for idx, gpu in enumerate(gpus):
        meta = gpu_caps.get(gpu)
        mem_pair = gpu_memory.get(gpu)
        if mem_pair is None and str(idx) in gpu_memory and not str(gpu).startswith("GPU-"):
            mem_pair = gpu_memory.get(str(idx))
        if mem_pair is not None:
            free_gb, total_gb = float(mem_pair[0]), float(mem_pair[1])
            has_tel = total_gb > 0.0
        else:
            free_gb, total_gb = 0.0, float((meta or {}).get("total_gb", 0.0) or 0.0)
            has_tel = False
        card_telemetry[gpu] = (has_tel, free_gb, total_gb)

        k_card, trace = choose_cuda_workers_for_card(
            config,
            free_gb,
            residue_count,
            backend=backend,
            total_gb=total_gb,
            min_residue_count=min_residue_count,
            target_residue_count=target_residue_count,
            binder_length_min=binder_length_min,
            binder_length_max=binder_length_max,
            card_meta=meta,
            host_ceiling=host_ceiling if packing else None,
            cpu_ceiling=cpu_ceiling if packing else None,
            fast_kernels_enabled=fast_kernels_enabled,
            cache_slots=cache_slots,
            mps_active=(gpu in mps_covered_gpus),
            has_telemetry=has_tel,
            relax_backend=relax_backend,
            trajectory_relax_backend=trajectory_relax_backend,
        )
        per_card.append(k_card)
        card_traces[gpu] = trace

    if sum(per_card) == 0:
        reasons = ", ".join(f"{g}: {card_traces[g].get('reason')}" for g in gpus)
        raise ValueError(
            f"No visible CUDA GPU has usable capacity under --gpu-memory-cap {cap:.2f} ({reasons}); "
            "free GPU memory, select another device with --gpu-ids, or raise --gpu-memory-cap."
        )

    # Already ordered by rung (0..max_rung-1), round-robin across physical cards.
    plan: list[dict] = []
    for rung in range(max(per_card, default=0)):
        for card, gpu in enumerate(gpus):
            if rung < per_card[card]:
                plan.append({
                    "gpu": gpu,
                    "card": card,
                    "rung": rung,
                    "platform": "cuda",
                    "memory_fraction": 0.0,
                    "unchunked_max_len": None,
                    "metal_sys_mb": None,
                    "metal_budget_mb": None,
                    "decision": "",
                })

    if config.get("design_workers") is not None:
        plan = plan[: int(config["design_workers"])]
    unbounded_count = len(plan)
    if trajectory_budget is not None and trajectory_budget > 0:
        plan = plan[: int(trajectory_budget)]

    # Compute globally capped hypothetical MPS placement across EVERY selected card so
    # multi-GPU and mixed-GPU hints match actual placement under full MPS coverage and
    # never double-spend shared --design-workers or --max-attempts slots across cards.
    hyp_mps_counts: dict[str, int] = {}
    has_any_mps_hint = any(isinstance(card_traces.get(g, {}).get("mps_hint_target_k"), int) for g in gpus)
    if has_any_mps_hint:
        hyp_per_card: list[int] = []
        for idx, gpu in enumerate(gpus):
            if gpu in mps_covered_gpus:
                hyp_per_card.append(per_card[idx])
                continue
            has_tel_h, free_gb_h, total_gb_h = card_telemetry.get(gpu, (False, 0.0, 0.0))
            k_hyp, _ = choose_cuda_workers_for_card(
                config,
                free_gb_h,
                residue_count,
                backend=backend,
                total_gb=total_gb_h,
                min_residue_count=min_residue_count,
                target_residue_count=target_residue_count,
                binder_length_min=binder_length_min,
                binder_length_max=binder_length_max,
                card_meta=gpu_caps.get(gpu),
                host_ceiling=host_ceiling if packing else None,
                cpu_ceiling=cpu_ceiling if packing else None,
                fast_kernels_enabled=fast_kernels_enabled,
                cache_slots=cache_slots,
                mps_active=True,
                has_telemetry=has_tel_h,
                relax_backend=relax_backend,
                trajectory_relax_backend=trajectory_relax_backend,
            )
            hyp_per_card.append(k_hyp)
        hyp_slots: list[str] = []
        for rung in range(max(hyp_per_card, default=0)):
            for card, gpu in enumerate(gpus):
                if rung < hyp_per_card[card]:
                    hyp_slots.append(gpu)
        if config.get("design_workers") is not None:
            hyp_slots = hyp_slots[: int(config["design_workers"])]
        if trajectory_budget is not None and trajectory_budget > 0:
            hyp_slots = hyp_slots[: int(trajectory_budget)]
        for gpu in hyp_slots:
            hyp_mps_counts[gpu] = hyp_mps_counts.get(gpu, 0) + 1

    mem_gpu_uuids = {k for k in gpu_memory if str(k).startswith("GPU-")}
    caps_gpu_uuids = {k for k in gpu_caps if str(k).startswith("GPU-")}
    host_gpu_count = max(
        len(gpus),
        len(caps_gpu_uuids) if caps_gpu_uuids else len(gpu_caps),
        len(mem_gpu_uuids) if mem_gpu_uuids else len(gpu_memory),
    )
    mps_daemon_already_up = bool(packing and has_any_mps_hint and _nvidia_mps_active())

    # Resolve ONE single effective fraction and matching tier per card after final placement.
    warned_missing_tel = False
    for gpu in dict.fromkeys(w["gpu"] for w in plan):
        packed = [w for w in plan if w["gpu"] == gpu]
        has_tel, free_gb, total_gb = card_telemetry.get(gpu, (False, 0.0, 0.0))
        trace = card_traces.get(gpu, {})
        kernel_mode = trace.get("kernel_mode", "stock_or_cudnn_o3")
        reason = trace.get("reason", "default_single")
        req_val = trace.get("requested", config["workers_per_gpu"])

        if has_tel and total_gb > 0.0:
            planned_frac = design_worker_memory_fractions(
                free_gb,
                total_gb,
                len(packed),
                backend=backend,
                memory_cap=cap,
                relax_backend=relax_backend,
                trajectory_relax_backend=trajectory_relax_backend,
            )[0]
        else:
            if not warned_missing_tel and explicit_xla_frac is None:
                warnings.warn(
                    "GPU VRAM telemetry unavailable; applying conservative fallback XLA memory fraction.",
                    RuntimeWarning,
                )
                warned_missing_tel = True
            planned_frac = _fallback_xla_fraction_without_telemetry(raw_cap, backend=backend)

        if explicit_xla_frac is not None:
            if len(packed) >= 2 and planned_frac > 0.0:
                eff_frac = min(explicit_xla_frac, planned_frac)
            else:
                eff_frac = explicit_xla_frac
        else:
            eff_frac = planned_frac

        raw_bfc = eff_frac * total_gb if (total_gb > 0.0 and eff_frac > 0.0) else 0.0
        actual_bfc = _bounded_slice_bfc_gib(
            eff_frac, total_gb, free_gb, len(packed), has_telemetry=has_tel,
        )
        has_budget = raw_bfc > 0.0 and kernel_mode in _O2_CUDA_KERNEL_MODES
        tier_cap = (
            _effective_unchunked_cap_for_slice(actual_bfc, kernel_mode=kernel_mode, worker_count=len(packed))
            if has_budget
            else None
        )
        val_tier_cap = (
            _effective_val_unchunked_cap_for_slice(actual_bfc, kernel_mode=kernel_mode, worker_count=len(packed))
            if has_budget
            else None
        )
        raw_hint_k = trace.get("mps_hint_target_k")
        effective_hint_k = hyp_mps_counts.get(gpu, 0) if isinstance(raw_hint_k, int) else 0
        hint_allowed = isinstance(raw_hint_k, int) and effective_hint_k > len(packed)
        meta_for_hint = gpu_caps.get(gpu) or {}
        raw_mode_hint = meta_for_hint.get("compute_mode") if isinstance(meta_for_hint, dict) else None
        needs_server_attach_note = (
            host_gpu_count > 1
            or mps_daemon_already_up
            or not (type(raw_mode_hint) is int and raw_mode_hint == 0)
        )
        cc_pair_for_worker = (
            int(meta_for_hint.get("cc_major", 0) or 0),
            int(meta_for_hint.get("cc_minor", 0) or 0),
        )
        for worker in packed:
            worker["kernel_mode"] = kernel_mode
            worker["memory_cap"] = cap
            worker["memory_fraction"] = eff_frac
            worker["unchunked_max_len"] = tier_cap
            worker["val_unchunked_max_len"] = val_tier_cap
            worker["total_gb"] = total_gb
            worker["residue_count"] = residue_count
            worker["backend"] = backend
            worker["cuda_cc"] = cc_pair_for_worker if cc_pair_for_worker != (0, 0) else None
            worker["decision"] = (
                f"gpu {worker['card']} requested={req_val} granted={len(packed)} "
                f"({reason}, cap={cap:.2f}, xla_frac={eff_frac:.3f}, "
                f"bfc={actual_bfc:.1f}GiB, mode={kernel_mode}"
                + (f", unchunked<={tier_cap}" if tier_cap else "")
                + ")"
            )
            if hint_allowed:
                if needs_server_attach_note:
                    worker["mps_hint"] = (
                        f"tip: verified NVIDIA CUDA MPS server coverage is not active on gpu {worker['card']}; "
                        f"running nvidia-cuda-mps-control -d with verified per-GPU nvidia-cuda-mps-server "
                        f"attachment unlocks --workers-per-gpu auto k={effective_hint_k} on this flagship GPU "
                        f"(see docs/platforms.md#nvidia-cuda-mps)."
                    )
                else:
                    worker["mps_hint"] = (
                        f"tip: NVIDIA CUDA MPS is not active on gpu {worker['card']}; "
                        f"starting nvidia-cuda-mps-control -d unlocks --workers-per-gpu auto k={effective_hint_k} "
                        f"on this flagship GPU (see docs/platforms.md#nvidia-cuda-mps)."
                    )

    if len(plan) >= 2:
        cores = available_cpu_cores()
        if cores and len(plan) > cores and config["workers_per_gpu"] != "auto":
            warnings.warn(
                f"Planned {len(plan)} concurrent workers on {cores} available CPU cores; "
                "CPU relaxation/scoring may contend.",
                RuntimeWarning,
            )

    return (plan, unbounded_count) if return_unbounded_count else plan


def format_plan_summary(plan: list[dict]) -> list[str]:
    """Return deduplicated per-card decision trace lines for stdout logging."""
    lines: list[str] = []
    seen_cards: set[str] = set()
    for worker in plan:
        key = str(worker.get("gpu"))
        if key in seen_cards:
            continue
        seen_cards.add(key)
        decision = worker.get("decision")
        if decision:
            lines.append(f"worker plan: {decision}")
    return lines


def format_mps_packing_hints(plan: list[dict]) -> list[str]:
    """Return deduplicated per-card CUDA MPS startup tips when flagship packing headroom is idle."""
    lines: list[str] = []
    seen_cards: set[str] = set()
    for worker in plan:
        key = str(worker.get("gpu"))
        if key in seen_cards:
            continue
        seen_cards.add(key)
        hint = worker.get("mps_hint")
        if hint:
            lines.append(str(hint))
    return lines


def apply_single_worker_memory_env(
    config: dict,
    *,
    backend: str | None = None,
    gpu_id: str | None = None,
    planned_worker: dict | None = None,
    explicit_cap_requested: bool = False,
    environ: dict | None = None,
    relax_backend: str | None = None,
    trajectory_relax_backend: str | None = None,
    residue_count: int | None = None,
) -> dict:
    """Apply unified ``--gpu-memory-cap`` to the current single-worker process before JAX import.

    When ``planned_worker`` is supplied (from ``plan_design_workers``), reuses its exact
    resolved fraction/tier/Metal budgets so standalone execution matches ``worker plan:``.
    """
    env = os.environ if environ is None else environ
    is_tpu = (
        (planned_worker.get("platform") == "tpu") if planned_worker
        else (_is_tpu_gpu_id(gpu_id) if gpu_id else _tpu_active(env))
    )
    if is_tpu:
        return {"applied": False, "platform": "tpu", "reason": "tpu_uses_libtpu_hbm"}

    is_metal = (
        (planned_worker.get("platform") == "metal") if planned_worker
        else (_is_metal_gpu_id(gpu_id) if gpu_id else _metal_active(env))
    )

    if is_metal:
        cap = resolve_effective_gpu_memory_cap(config.get("gpu_memory_cap", "auto"), platform_name="metal")
        explicit_sys = _parse_optional_positive_int_env(env, "METALJAX_MEM_SYS_MB")
        explicit_budget = _parse_optional_positive_int_env(env, "METALJAX_MEM_BUDGET_MB")

        if planned_worker and planned_worker.get("metal_sys_mb"):
            sys_mb = int(planned_worker["metal_sys_mb"])
            budget_mb = int(planned_worker["metal_budget_mb"])
        else:
            info = discover_metal_device(probe_runtime=False, environ=env)
            if info is None:
                return {"applied": False, "platform": "metal", "reason": "no_metal_telemetry"}
            total_gb = info["total_gb"]
            rws_gb = info.get("recommended_working_set_gb")
            helper_gb = (
                METAL_TMOL_HELPER_GB if backend == "tmol"
                else (METAL_OPENMM_HELPER_GB if backend == "openmm" else 0.0)
            )
            sys_gb = cap * total_gb
            sys_mb = int(math.floor(sys_gb * 1024.0))
            if explicit_sys is not None:
                sys_mb = min(sys_mb, explicit_sys)
                sys_gb = sys_mb / 1024.0
            budget_gb = max(4.0, sys_gb - helper_gb)
            if rws_gb is not None and rws_gb > 0.0:
                budget_gb = min(budget_gb, float(rws_gb))
            budget_gb = min(budget_gb, max(4.0, sys_gb))
            budget_mb = int(math.floor(budget_gb * 1024.0))

        applied_any = False
        if explicit_sys is None:
            env["METALJAX_MEM_SYS_MB"] = str(sys_mb)
            applied_any = True
        else:
            if explicit_cap_requested and explicit_sys > sys_mb:
                warnings.warn(
                    f"Tightening METALJAX_MEM_SYS_MB from {explicit_sys} to {sys_mb} MiB to honor --gpu-memory-cap.",
                    RuntimeWarning,
                )
                env["METALJAX_MEM_SYS_MB"] = str(sys_mb)
                applied_any = True
            elif explicit_cap_requested:
                warnings.warn(
                    "METALJAX_MEM_SYS_MB is tighter than --gpu-memory-cap and takes precedence.",
                    RuntimeWarning,
                )
        if explicit_budget is None:
            env["METALJAX_MEM_BUDGET_MB"] = str(budget_mb)
            applied_any = True
        elif explicit_cap_requested:
            warnings.warn(
                "METALJAX_MEM_BUDGET_MB is explicitly set and takes precedence over --gpu-memory-cap.",
                RuntimeWarning,
            )
        try:
            from . import metal_memory_policy as _mmp

            m6_updates = _mmp.resolve_m6_flush_env(int(env["METALJAX_MEM_BUDGET_MB"]), env=env)
            if m6_updates:
                env.update(m6_updates)
                applied_any = True
        except Exception as exc:
            warnings.warn(
                f"Failed to compute Metal flush thresholds ({exc!r}); continuing with defaults.",
                RuntimeWarning,
            )
        return {
            "applied": applied_any,
            "platform": "metal",
            "cap": cap,
            "metal_sys_mb": int(env["METALJAX_MEM_SYS_MB"]),
            "metal_budget_mb": int(env["METALJAX_MEM_BUDGET_MB"]),
        }

    def _apply_planned_cuda_caps(target_env: MutableMapping[str, str], worker_plan: Mapping[str, Any] | None) -> None:
        if not worker_plan:
            return
        plan_grad = worker_plan.get("unchunked_max_len")
        plan_val = worker_plan.get("val_unchunked_max_len")
        had_user_grad = _env_has_nonempty(target_env, "FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN")
        has_user_val = (
            _env_has_nonempty(target_env, "BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN")
            or _env_has_nonempty(target_env, "FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN")
        )
        if plan_grad and not had_user_grad:
            target_env["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"] = str(int(plan_grad))
        if plan_val and not had_user_grad and not has_user_val:
            target_env["BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"] = str(int(plan_val))

    # CUDA single-worker path
    if xla_allocator_is_unenforceable(env):
        if explicit_cap_requested:
            warnings.warn(
                "Active XLA allocator / TF_FORCE_UNIFIED_MEMORY ignores BFC fraction caps; "
                "--gpu-memory-cap cannot be enforced.",
                RuntimeWarning,
            )
        _apply_planned_cuda_caps(env, planned_worker)
        return {"applied": False, "platform": "cuda", "reason": "unenforceable_allocator"}

    if has_explicit_xla_fraction_env(env):
        explicit_val = explicit_xla_fraction_value(env)
        if explicit_val is not None and env.get("XLA_CLIENT_MEM_FRACTION") and env.get("XLA_PYTHON_CLIENT_MEM_FRACTION"):
            # Normalize dual aliases so pinned jaxlib never raises ValueError on import.
            set_xla_mem_fraction_env(env, explicit_val)
        if explicit_cap_requested:
            warnings.warn(
                "Explicit XLA_*_MEM_FRACTION is set and takes precedence over --gpu-memory-cap.",
                RuntimeWarning,
            )
        _apply_planned_cuda_caps(env, planned_worker)
        return {"applied": False, "platform": "cuda", "reason": "explicit_xla_fraction"}

    raw_cap = config.get("gpu_memory_cap", "auto")
    cap = resolve_effective_gpu_memory_cap(raw_cap, platform_name="cuda")
    resolved_total_gb = (
        float(planned_worker.get("total_gb") or 0.0)
        if isinstance(planned_worker, Mapping)
        else 0.0
    )
    resolved_lookup_id = gpu_id
    if not resolved_lookup_id:
        cvd = (env.get("CUDA_VISIBLE_DEVICES") or "").strip()
        resolved_lookup_id = cvd.split(",", 1)[0].strip() if cvd else None
    if planned_worker and float(planned_worker.get("memory_fraction") or 0.0) > 0.0:
        frac = float(planned_worker["memory_fraction"])
    else:
        gpu_memory = design_gpu_memory_gb()
        free_gb, total_gb = (0.0, 0.0)
        lookup_id = resolved_lookup_id
        if lookup_id and lookup_id in gpu_memory:
            free_gb, total_gb = gpu_memory[lookup_id]
        elif not lookup_id and gpu_memory:
            vis = visible_design_gpus()
            if vis and vis[0] in gpu_memory:
                free_gb, total_gb = gpu_memory[vis[0]]
            elif len(gpu_memory) == 1 or len({v for v in gpu_memory.values()}) == 1:
                free_gb, total_gb = next(iter(gpu_memory.values()))
        if total_gb > 0.0:
            resolved_total_gb = total_gb

        if total_gb > 0.0:
            frac = design_worker_memory_fractions(
                free_gb,
                total_gb,
                1,
                backend=backend,
                memory_cap=cap,
                relax_backend=relax_backend,
                trajectory_relax_backend=trajectory_relax_backend,
            )[0]
            if frac <= 0.0:
                raise ValueError(
                    f"Selected CUDA GPU has only {free_gb:.2f}/{total_gb:.2f} GiB free, leaving 0.0 GiB "
                    f"under --gpu-memory-cap {cap:.2f}; free GPU memory or raise --gpu-memory-cap."
                )
        else:
            frac = _fallback_xla_fraction_without_telemetry(raw_cap, backend=backend)

    set_xla_mem_fraction_env(env, frac)
    _apply_planned_cuda_caps(env, planned_worker)
    planned_km = planned_worker.get("kernel_mode") if isinstance(planned_worker, Mapping) else None
    resolved_cc = planned_worker.get("cuda_cc") if isinstance(planned_worker, Mapping) else None
    resolved_res = (
        residue_count
        if residue_count is not None
        else (planned_worker.get("residue_count") if isinstance(planned_worker, Mapping) else None)
    )
    resolved_backend = (
        backend
        if backend is not None
        else (planned_worker.get("backend") if isinstance(planned_worker, Mapping) else None)
    )
    if planned_km is None or resolved_cc is None or resolved_total_gb <= 0.0:
        gpu_caps = design_gpu_capabilities()
        card_meta = None
        if resolved_lookup_id and resolved_lookup_id in gpu_caps:
            card_meta = gpu_caps[resolved_lookup_id]
        elif gpu_caps:
            card_meta = next(iter(gpu_caps.values()))
        if isinstance(card_meta, dict):
            if resolved_cc is None:
                cc_pair = (int(card_meta.get("cc_major", 0) or 0), int(card_meta.get("cc_minor", 0) or 0))
                if cc_pair != (0, 0):
                    resolved_cc = cc_pair
            if resolved_total_gb <= 0.0 and float(card_meta.get("total_gb") or 0.0) > 0.0:
                resolved_total_gb = float(card_meta["total_gb"])
            if planned_km is None:
                planned_km = _resolve_cuda_kernel_mode(card_meta, environ=env)
    _apply_ariax_cuda_worker_env(
        env,
        user_env=env,
        kernel_mode=planned_km,
        total_gb=resolved_total_gb,
        residue_count=resolved_res,
        backend=resolved_backend,
        co_tenants=1,
        rung=0,
        planned_fraction=frac,
        cuda_cc=resolved_cc,
    )
    return {"applied": True, "platform": "cuda", "cap": cap, "memory_fraction": frac}


def worker_stop_reason(exit_code: int) -> str:
    if exit_code >= 0:
        return f"exited {exit_code}"
    try:
        return f"killed by {signal.Signals(-exit_code).name}"
    except ValueError:
        return f"killed by signal {-exit_code}"


def campaign_exit_status(exit_codes: list[int]) -> int:
    failure = next((code for code in exit_codes if code), 0)
    return 128 - failure if failure < 0 else failure


def _relay_worker_stream(stream, log_file, console_lock: threading.Lock, prefix: str) -> None:
    try:
        for line in stream:
            log_file.write(line)
            with console_lock:
                sys.stdout.write(f"{prefix}{line}")
                sys.stdout.flush()
    finally:
        try:
            stream.close()
        except OSError:
            pass


def _pgid_alive(pgid: int) -> bool:
    try:
        os.killpg(pgid, 0)
        return True
    except PermissionError:
        return True
    except OSError:
        return False


def _terminate_process_groups(procs: list[subprocess.Popen], grace_seconds: float = 10.0) -> None:
    """Send SIGTERM to every worker group, wait once against a shared deadline, then SIGKILL survivors."""
    if not procs:
        return
    pgids = [p.pid for p in procs]
    for pgid in pgids:
        try:
            os.killpg(pgid, signal.SIGTERM)
        except OSError:
            pass

    deadline = time.monotonic() + max(0.0, float(grace_seconds))
    while time.monotonic() < deadline:
        if all(p.poll() is not None and not _pgid_alive(p.pid) for p in procs):
            return
        time.sleep(0.05)

    for p in procs:
        if _pgid_alive(p.pid):
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except OSError:
                pass
        if p.poll() is None:
            try:
                p.kill()
            except OSError:
                pass
            try:
                p.wait(timeout=2.0)
            except subprocess.TimeoutExpired:
                pass


def _terminate_process_group(proc: subprocess.Popen, grace_seconds: float = 10.0) -> None:
    _terminate_process_groups([proc], grace_seconds=grace_seconds)


_TELEMETRY_MOD_CACHE = None


def _load_telemetry_utils():
    """Load sibling pure-stdlib telemetry_utils.py without importing functions/__init__.py."""
    global _TELEMETRY_MOD_CACHE
    if _TELEMETRY_MOD_CACHE is not None:
        return _TELEMETRY_MOD_CACHE
    try:
        import importlib.util
        tel_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "telemetry_utils.py")
        if not os.path.isfile(tel_path):
            return None
        spec = importlib.util.spec_from_file_location("_bindcraft_telemetry_utils_dw", tel_path)
        if spec is None or spec.loader is None:
            return None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _TELEMETRY_MOD_CACHE = mod
        return mod
    except Exception:
        return None


def launch_design_workers(
    plan: list[dict],
    *,
    worker_command: list[str],
    log_directory: str,
    launch_stagger_seconds: float,
    campaign_state,
    design_paths: dict[str, str],
    finalize_campaign_fn,
    invocation_id: str | None = None,
    owner_lock_fd: int | None = None,
    terminate_grace_seconds: float = 10.0,
    telemetry_design_path: str | None = None,
) -> int:
    """Spawn, supervise, and finalize a multi-GPU or multi-worker FreeBindCraft pool."""
    os.makedirs(log_directory, exist_ok=True)
    processes: list[tuple[int, dict, subprocess.Popen, str]] = []
    log_files = []
    relays: list[threading.Thread] = []
    console_lock = threading.Lock()
    stop_event = threading.Event()
    interrupted = {"signal": None}

    _tel_mod = _load_telemetry_utils()
    _tel_root = telemetry_design_path or os.path.dirname(os.path.abspath(log_directory))
    _coord_tel = None
    _device_sampler = None
    if _tel_mod is not None and _tel_mod.telemetry_enabled():
        try:
            _coord_tel = _tel_mod.TelemetryRecorder(
                _tel_root,
                invocation_id=invocation_id,
                role="coordinator",
            )
            _all_tpu = bool(plan) and all(
                (w.get("platform") == "tpu" or _is_tpu_gpu_id(str(w.get("gpu", ""))))
                for w in plan
            )
            _all_metal = (not _all_tpu) and bool(plan) and all(
                (w.get("platform") == "metal" or _is_metal_gpu_id(str(w.get("gpu", ""))))
                for w in plan
            )
            if not _all_tpu:
                _gpu_uuids = [str(w.get("gpu")) for w in plan if not _is_metal_gpu_id(str(w.get("gpu", "")))]
                _device_sampler = _tel_mod.DeviceTelemetrySampler(
                    _tel_root,
                    invocation_id=invocation_id,
                    platform_mode="metal" if _all_metal else "cuda",
                    gpu_uuids=_gpu_uuids or None,
                    interval_seconds=2.0 if _all_metal else 1.0,
                )
                _device_sampler.start()
            _coord_tel.emit(
                "coordinator_start",
                flush=True,
                worker_count=len(plan),
                launch_stagger_seconds=float(launch_stagger_seconds),
                plan=plan,
            )
        except Exception:
            _coord_tel = None
            _device_sampler = None

    def _is_cancelled() -> bool:
        return stop_event.is_set() or interrupted["signal"] is not None

    # Lock-free signal handler: only records the signal and wakes the supervisor loop.
    def _handle_signal(signum, _frame):
        if interrupted["signal"] is None:
            interrupted["signal"] = signum
        stop_event.set()

    prev_sigint = signal.getsignal(signal.SIGINT)
    prev_sigterm = signal.getsignal(signal.SIGTERM)
    sighup = getattr(signal, "SIGHUP", None)
    prev_sighup = signal.getsignal(sighup) if sighup is not None else None
    is_main = threading.current_thread() is threading.main_thread()
    if is_main:
        signal.signal(signal.SIGINT, _handle_signal)
        signal.signal(signal.SIGTERM, _handle_signal)
        if sighup is not None:
            signal.signal(sighup, _handle_signal)

    explicit_xla_frac = explicit_xla_fraction_value()
    explicit_metal_sys = _parse_optional_positive_int_env(os.environ, "METALJAX_MEM_SYS_MB")
    explicit_metal_budget = _parse_optional_positive_int_env(os.environ, "METALJAX_MEM_BUDGET_MB")
    pass_fds: tuple[int, ...] = ()
    if owner_lock_fd is not None:
        os.set_inheritable(owner_lock_fd, True)
        pass_fds = (owner_lock_fd,)

    card_counts: dict[str, int] = {}
    for w in plan:
        card_key = str(w["gpu"])
        card_counts[card_key] = card_counts.get(card_key, 0) + 1

    cores = available_cpu_cores()
    per_worker_threads = (
        str(min(MAX_THREADS_PER_WORKER, max(1, cores // len(plan))))
        if (cores and len(plan) >= 2)
        else None
    )
    warned_xla_clamp = False
    warned_metal_clamp = False

    try:
        launched_rung = 0
        early_worker_failed = False
        for worker_index, worker in enumerate(plan):
            if _is_cancelled() or early_worker_failed:
                break
            rung = int(worker.get("rung", 0))
            if rung != launched_rung and launch_stagger_seconds > 0:
                # Poll already-spawned workers during stagger so an early crash aborts immediately.
                stagger_end = time.monotonic() + float(launch_stagger_seconds)
                while time.monotonic() < stagger_end:
                    if any((p.poll() is not None and p.poll() != 0) for _, _, p, _ in processes):
                        early_worker_failed = True
                        break
                    remaining = max(0.0, stagger_end - time.monotonic())
                    if stop_event.wait(timeout=min(0.25, remaining)):
                        break
            if _is_cancelled() or early_worker_failed:
                break
            launched_rung = rung

            gpu_id = str(worker["gpu"])
            is_tpu = worker.get("platform") == "tpu" or _is_tpu_gpu_id(gpu_id)
            is_metal = (not is_tpu) and (worker.get("platform") == "metal" or _is_metal_gpu_id(gpu_id))
            co_tenants = card_counts.get(gpu_id, 1)

            env = {
                **os.environ,
                "BINDCRAFT_WORKER_ID": str(worker_index),
                "BINDCRAFT_WORKER_COUNT": str(len(plan)),
                "BINDCRAFT_WORKER_GPU": str(worker["card"]),
                "BINDCRAFT_WORKER_GPU_UUID": str(worker["gpu"]),
                "BINDCRAFT_GPU_CO_TENANTS": str(co_tenants),
                "BINDCRAFT_COORDINATOR_PID": str(os.getpid()),
            }
            if worker.get("memory_cap") is not None:
                env["BINDCRAFT_WORKER_MEMORY_CAP"] = str(worker["memory_cap"])
            if invocation_id:
                env["BINDCRAFT_INVOCATION_ID"] = str(invocation_id)

            if per_worker_threads is not None:
                for t_var in _THREAD_CAP_ENV_VARS:
                    env.setdefault(t_var, per_worker_threads)

            if is_tpu:
                tpu_env = _load_tpu_env()
                assert tpu_env is not None

                tpu_env.apply_single_chip_tpu_env(env, gpu_id)
            elif is_metal:
                env["JAX_PLATFORMS"] = "metal"
                mem_policy = _load_metal_memory_policy()
                if mem_policy is not None:
                    mem_policy.strip_auto_mlx_cbuf_env(env)
                    worker_res = worker.get("residue_count") or None
                    worker_caps = worker.get("metal_fbc_caps")
                    try:
                        cbuf_updates = mem_policy.resolve_cbuf_env(
                            env=env,
                            residue_count=(int(worker_res) if worker_res else None),
                            caps=worker_caps,
                        )
                    except ValueError:
                        cbuf_updates = mem_policy.resolve_cbuf_env(
                            env=env,
                            profile=mem_policy.DEFAULT_CBUF_PROFILE,
                        )
                    if cbuf_updates:
                        env.update(cbuf_updates)
                        env[mem_policy.AUTO_MLX_CBUF_ENV] = "1"
                        env[mem_policy.AUTO_MLX_CBUF_KEYS_ENV] = ",".join(sorted(cbuf_updates))
                if worker.get("metal_sys_mb"):
                    planned_sys = int(worker["metal_sys_mb"])
                    eff_sys = min(explicit_metal_sys, planned_sys) if explicit_metal_sys is not None else planned_sys
                    env["METALJAX_MEM_SYS_MB"] = str(eff_sys)
                if worker.get("metal_budget_mb"):
                    planned_budget = int(worker["metal_budget_mb"])
                    if explicit_metal_budget is not None:
                        if co_tenants >= 2 and explicit_metal_budget > planned_budget:
                            if not warned_metal_clamp:
                                warnings.warn(
                                    f"Clamping inherited METALJAX_MEM_BUDGET_MB={explicit_metal_budget} down to "
                                    f"{planned_budget} MiB/worker for {co_tenants} concurrent Metal workers.",
                                    RuntimeWarning,
                                )
                                warned_metal_clamp = True
                            env["METALJAX_MEM_BUDGET_MB"] = str(planned_budget)
                        else:
                            env["METALJAX_MEM_BUDGET_MB"] = str(min(explicit_metal_budget, planned_budget))
                    else:
                        env["METALJAX_MEM_BUDGET_MB"] = str(planned_budget)
                if mem_policy is not None and env.get("METALJAX_MEM_BUDGET_MB", "").isdigit():
                    try:
                        m6_updates = mem_policy.resolve_m6_flush_env(
                            int(env["METALJAX_MEM_BUDGET_MB"]), env=env
                        )
                        if m6_updates:
                            env.update(m6_updates)
                    except Exception as exc:
                        warnings.warn(
                            f"Failed to compute Metal worker flush thresholds ({exc!r}); continuing with defaults.",
                            RuntimeWarning,
                        )
            else:
                env["CUDA_VISIBLE_DEVICES"] = gpu_id
                env.setdefault("OPENMM_PLATFORM_ORDER", "CUDA")
                planned_frac = float(worker.get("memory_fraction") or 0.0)
                if planned_frac > 0.0:
                    if explicit_xla_frac is not None:
                        if co_tenants >= 2 and explicit_xla_frac > planned_frac + 1e-6:
                            if not warned_xla_clamp:
                                warnings.warn(
                                    f"Clamping inherited XLA memory fraction {explicit_xla_frac:.3f} down to "
                                    f"{planned_frac:.3f} for {co_tenants} workers sharing GPU {worker['card']}.",
                                    RuntimeWarning,
                                )
                                warned_xla_clamp = True
                            set_xla_mem_fraction_env(env, planned_frac)
                        else:
                            set_xla_mem_fraction_env(env, min(explicit_xla_frac, planned_frac) if co_tenants >= 2 else explicit_xla_frac)
                    else:
                        set_xla_mem_fraction_env(env, planned_frac)
                had_user_grad_cap = _env_has_nonempty(os.environ, "FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN")
                has_user_val_cap = (
                    _env_has_nonempty(os.environ, "BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN")
                    or _env_has_nonempty(os.environ, "FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN")
                )
                if worker.get("unchunked_max_len") and not had_user_grad_cap:
                    env["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"] = str(int(worker["unchunked_max_len"]))
                if worker.get("val_unchunked_max_len") and not had_user_grad_cap and not has_user_val_cap:
                    env["BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"] = str(int(worker["val_unchunked_max_len"]))
                _apply_ariax_cuda_worker_env(
                    env,
                    user_env=os.environ,
                    kernel_mode=worker.get("kernel_mode"),
                    total_gb=float(worker.get("total_gb") or 0.0),
                    residue_count=worker.get("residue_count"),
                    backend=worker.get("backend"),
                    co_tenants=co_tenants,
                    rung=rung,
                    planned_fraction=planned_frac,
                    cuda_cc=worker.get("cuda_cc"),
                )

            log_path = os.path.join(log_directory, f"{os.getpid()}_worker_{worker_index:02d}_gpu_{worker['card']}.log")
            log_file = open(log_path, "a", encoding="utf-8", buffering=1)
            log_files.append(log_file)

            proc = subprocess.Popen(
                worker_command,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
                start_new_session=True,
                pass_fds=pass_fds,
            )
            processes.append((worker_index, worker, proc, log_path))
            relay = threading.Thread(
                target=_relay_worker_stream,
                args=(proc.stdout, log_file, console_lock, f"[worker {worker_index} | gpu {worker['card']}] "),
                daemon=True,
            )
            relay.start()
            relays.append(relay)
            with console_lock:
                print(f"worker={worker_index} gpu={worker['card']} ({worker['gpu']}) log={log_path}", flush=True)
            if _coord_tel is not None:
                _coord_tel.emit(
                    "worker_launched",
                    flush=True,
                    child_worker_id=worker_index,
                    child_pid=proc.pid,
                    gpu=str(worker["gpu"]),
                    card=worker["card"],
                    rung=rung,
                    co_tenants=co_tenants,
                )

        finished_codes: dict[int, int] = {}
        abort_signalled = False
        while len(finished_codes) < len(processes):
            if _is_cancelled():
                _terminate_process_groups([p for _, _, p, _ in processes], grace_seconds=terminate_grace_seconds)
                for worker_index, worker, proc, log_path in processes:
                    if worker_index not in finished_codes:
                        code = proc.poll()
                        finished_codes[worker_index] = (
                            -int(interrupted["signal"] or signal.SIGTERM) if code is None else code
                        )
                        campaign_state.record_worker_exit(
                            worker_index, finished_codes[worker_index],
                            gpu=worker["card"], gpu_uuid=str(worker["gpu"]), log_path=log_path,
                            expected_invocation_id=invocation_id,
                        )
                break

            any_exited = False
            for worker_index, worker, proc, log_path in processes:
                if worker_index in finished_codes:
                    continue
                code = proc.poll()
                if code is None:
                    continue
                any_exited = True
                finished_codes[worker_index] = code
                campaign_state.record_worker_exit(
                    worker_index, code,
                    gpu=worker["card"], gpu_uuid=str(worker["gpu"]), log_path=log_path,
                    expected_invocation_id=invocation_id,
                )
                if _coord_tel is not None:
                    _coord_tel.emit(
                        "worker_exited",
                        flush=True,
                        child_worker_id=worker_index,
                        child_pid=proc.pid,
                        exit_code=int(code),
                        gpu=str(worker["gpu"]),
                    )
                if code != 0:
                    with console_lock:
                        print(
                            f"campaign lost design worker {worker_index} (gpu {worker['card']}), "
                            f"{worker_stop_reason(code)} | {log_path}",
                            flush=True,
                        )
                    if not abort_signalled:
                        abort_signalled = True
                        campaign_state.request_stop("worker_failed", expected_invocation_id=invocation_id)

            if len(finished_codes) < len(processes) and not any_exited:
                stop_event.wait(timeout=0.1)

        _terminate_process_groups([p for _, _, p, _ in processes], grace_seconds=min(3.0, terminate_grace_seconds))
        for relay in relays:
            relay.join(timeout=5.0)

        exit_codes = [finished_codes[idx] for idx, _, _, _ in processes]
        if _is_cancelled():
            raise InterruptedError("Coordinator interrupted")

        lost = sum(1 for code in exit_codes if code != 0)
        if lost:
            print(
                f"campaign closed {lost} of {len(exit_codes)} design worker(s) short: "
                "refusing finalization until recovery succeeds; inspect worker logs above",
                flush=True,
            )
            campaign_state.mark_failed(
                stop_reason="worker_failed", workers_failed=lost,
                design_paths=design_paths, expected_invocation_id=invocation_id,
            )
            return campaign_exit_status(exit_codes)

        rc, _ = finalize_campaign_fn(check_cancelled=_is_cancelled)
        if _coord_tel is not None:
            _coord_tel.emit("coordinator_complete", flush=True, finalize_rc=int(rc), exit_codes=exit_codes)
        return int(rc)
    except InterruptedError:
        campaign_state.mark_failed(
            stop_reason="interrupted",
            workers_failed=sum(1 for _, _, p, _ in processes if (p.poll() or 0) != 0),
            design_paths=design_paths,
            expected_invocation_id=invocation_id,
        )
        return 128 + int(interrupted["signal"] or signal.SIGTERM)
    except BaseException as exc:
        if _is_cancelled():
            campaign_state.mark_failed(
                stop_reason="interrupted", workers_failed=0,
                design_paths=design_paths, expected_invocation_id=invocation_id,
            )
            return 128 + int(interrupted["signal"] or signal.SIGTERM)
        if not isinstance(exc, SystemExit):
            try:
                campaign_state.mark_failed(
                    stop_reason="error", workers_failed=max(1, len(plan)),
                    design_paths=design_paths, expected_invocation_id=invocation_id,
                )
            except Exception:
                pass
        raise
    finally:
        if _device_sampler is not None:
            try:
                _device_sampler.stop()
            except Exception:
                pass
        if _coord_tel is not None:
            try:
                _coord_tel.close()
            except Exception:
                pass
        _terminate_process_groups([p for _, _, p, _ in processes], grace_seconds=terminate_grace_seconds)
        if is_main:
            signal.signal(signal.SIGINT, prev_sigint)
            signal.signal(signal.SIGTERM, prev_sigterm)
            if sighup is not None and prev_sighup is not None:
                signal.signal(sighup, prev_sighup)
        for log_file in log_files:
            try:
                log_file.close()
            except OSError:
                pass
