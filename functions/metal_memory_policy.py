# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Apple Silicon unified-memory policy, command-buffer cadence, cache retention, and self-test cache.

Pure Python standard library only; importing this module never imports or initializes JAX or Metal.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping
import ctypes
import ctypes.util
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation, ROUND_CEILING
import hashlib
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import tempfile
import time
from typing import Any

_MIB = 1 << 20
_GIB = 1 << 30
_MIN_BUDGET_MIB = 256
_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})
_TRUE_VALUES = frozenset({"1", "true", "t", "yes", "y", "on"})

# MLX reads MLX_MAX_OPS_PER_BUFFER and MLX_MAX_MB_PER_BUFFER once at Metal device
# creation (metal_client.cc pins defaults with overwrite=0 during dylib static init).
# Setting them before JAX imports/loads libmetal_pjrt_native.dylib overrides the
# plugin defaults while preserving any explicit user-exported values.
# low_mem (100/128) is the default on fbc6+ and N <= 256; balanced (150/256) is used
# on legacy fbc4/fbc5 plugins when residue_count >= 384.
DEFAULT_CBUF_PROFILE = "low_mem"
AUTO_MLX_CBUF_ENV = "_FBC_AUTO_MLX_CBUF"
AUTO_MLX_CBUF_KEYS_ENV = "_FBC_AUTO_MLX_CBUF_KEYS"
METAL_CBUF_PROFILES: dict[str, tuple[int, int]] = {
    "balanced": (150, 256),
    "low_mem": (100, 128),
    "high_n": (200, 512),
    "legacy": (800, 512),
}

DEFAULT_CACHE_PRESSURE_THRESHOLD = 0.80
DEFAULT_MAX_CACHE_BYTES = 8 * _GIB
FBC_METAL_SELFTEST_VERSION = 2
M6_FLUSH_UNLOCK_HIGH_MEM_BYTES = 96 * _GIB
M6_HIGH_MEM_FREE_FLOOR_MIB = 4096
AUTO_METAL_FLUSH_ENV = "_FBC_METAL_AUTO_FLUSH_ENV"
_AUTO_METAL_FLUSH_KEYS = ("METALJAX_FLUSH_FOOTPRINT_MB", "METALJAX_FLUSH_CLEAR_MB")

_HOST_VM_INFO64 = 4
_RUSAGE_INFO_V0 = 0
_PAGE_SIZE_DEFAULT = 16384
_FBC6_CAP_MASK = 0x1C0

_LIBC_CACHE: ctypes.CDLL | None = None
_LIBC_LOADED = False
_CLEAR_CACHE_FN: Callable[[], None] | None = None
_ALLOC_STATS_FNS: tuple[Callable[[], int], Callable[[], int], Callable[[], int]] | None = None
_DYLIB_DIGEST_CACHE: dict[tuple[str, int, int], str] = {}
_CHIP_NAME_CACHE: str | None = None
_MACOS_VERSION_CACHE: str | None = None


class _VmStatistics64Rev1(ctypes.Structure):
    """macOS vm_statistics64 through HOST_VM_INFO64_REV1_COUNT (152 bytes)."""

    _fields_ = [
        ("free_count", ctypes.c_uint32),
        ("active_count", ctypes.c_uint32),
        ("inactive_count", ctypes.c_uint32),
        ("wire_count", ctypes.c_uint32),
        ("zero_fill_count", ctypes.c_uint64),
        ("reactivations", ctypes.c_uint64),
        ("pageins", ctypes.c_uint64),
        ("pageouts", ctypes.c_uint64),
        ("faults", ctypes.c_uint64),
        ("cow_faults", ctypes.c_uint64),
        ("lookups", ctypes.c_uint64),
        ("hits", ctypes.c_uint64),
        ("purges", ctypes.c_uint64),
        ("purgeable_count", ctypes.c_uint32),
        ("speculative_count", ctypes.c_uint32),
        ("decompressions", ctypes.c_uint64),
        ("compressions", ctypes.c_uint64),
        ("swapins", ctypes.c_uint64),
        ("swapouts", ctypes.c_uint64),
        ("compressor_page_count", ctypes.c_uint32),
        ("throttled_count", ctypes.c_uint32),
        ("external_page_count", ctypes.c_uint32),
        ("internal_page_count", ctypes.c_uint32),
        ("total_uncompressed_pages_in_compressor", ctypes.c_uint64),
    ]


class _RusageInfoV0(ctypes.Structure):
    """macOS rusage_info_v0 layout from <sys/resource.h>."""

    _fields_ = [
        ("ri_uuid", ctypes.c_uint8 * 16),
        ("ri_user_time", ctypes.c_uint64),
        ("ri_system_time", ctypes.c_uint64),
        ("ri_pkg_idle_wkups", ctypes.c_uint64),
        ("ri_interrupt_wkups", ctypes.c_uint64),
        ("ri_pageins", ctypes.c_uint64),
        ("ri_wired_size", ctypes.c_uint64),
        ("ri_resident_size", ctypes.c_uint64),
        ("ri_phys_footprint", ctypes.c_uint64),
        ("ri_proc_start_abstime", ctypes.c_uint64),
        ("ri_proc_exit_abstime", ctypes.c_uint64),
    ]


@dataclass(frozen=True)
class UnifiedMemorySnapshot:
    """Point-in-time unified-memory breakdown matching macOS XNU / MetalJAX accounting.

    active_bytes and inactive_bytes partition pageable pages already counted in
    anonymous_bytes (internal) + file_backed_bytes (external), so headroom uses
    claimed_bytes = wired + max(0, anonymous - purgeable) + compressor to avoid
    double-counting reclaimable inactive file-backed pages.
    """

    total_bytes: int
    free_bytes: int
    speculative_bytes: int
    active_bytes: int
    inactive_bytes: int
    wired_bytes: int
    purgeable_bytes: int
    file_backed_bytes: int
    anonymous_bytes: int
    compressor_bytes: int
    claimed_bytes: int
    reclaimable_bytes: int
    pressure_level: int = 1
    source: str = "unknown"


@dataclass(frozen=True)
class MemoryBudgetDecision:
    """Resolved Metal memory-governor env values and byte limits."""

    env: dict[str, str]
    budget_bytes: int
    effective_ceiling_bytes: int
    system_ceiling_bytes: int
    reserve_bytes: int
    worker_count: int
    worker_budget_fraction: float
    snapshot: UnifiedMemorySnapshot
    self_footprint_bytes: int | None
    summary: str


def _get_libc() -> ctypes.CDLL | None:
    global _LIBC_CACHE, _LIBC_LOADED
    if _LIBC_LOADED:
        return _LIBC_CACHE
    _LIBC_LOADED = True
    try:
        name = ctypes.util.find_library("c")
        _LIBC_CACHE = ctypes.CDLL(name) if name else ctypes.CDLL(None)
    except OSError:
        _LIBC_CACHE = None
    return _LIBC_CACHE


def _sysctl_int(name: str, fallback: int | None = None) -> int | None:
    if platform.system() != "Darwin":
        return fallback
    libc = _get_libc()
    if libc is not None:
        try:
            fn = libc.sysctlbyname
            fn.argtypes = [
                ctypes.c_char_p,
                ctypes.c_void_p,
                ctypes.POINTER(ctypes.c_size_t),
                ctypes.c_void_p,
                ctypes.c_size_t,
            ]
            fn.restype = ctypes.c_int
            val64 = ctypes.c_int64(0)
            size = ctypes.c_size_t(ctypes.sizeof(val64))
            if fn(name.encode("ascii"), ctypes.byref(val64), ctypes.byref(size), None, 0) == 0:
                if size.value == ctypes.sizeof(val64):
                    return int(val64.value)
            val32 = ctypes.c_int32(0)
            size = ctypes.c_size_t(ctypes.sizeof(val32))
            if fn(name.encode("ascii"), ctypes.byref(val32), ctypes.byref(size), None, 0) == 0:
                if size.value == ctypes.sizeof(val32):
                    return int(val32.value)
        except (AttributeError, OSError):
            pass
    try:
        out = subprocess.check_output(["sysctl", "-n", name], text=True, stderr=subprocess.DEVNULL).strip()
        return int(out)
    except Exception:
        return fallback


def _sysctl_str(name: str) -> str | None:
    if platform.system() != "Darwin":
        return None
    libc = _get_libc()
    if libc is not None:
        try:
            fn = libc.sysctlbyname
            fn.argtypes = [
                ctypes.c_char_p,
                ctypes.c_void_p,
                ctypes.POINTER(ctypes.c_size_t),
                ctypes.c_void_p,
                ctypes.c_size_t,
            ]
            fn.restype = ctypes.c_int
            size = ctypes.c_size_t(0)
            cname = name.encode("ascii")
            if fn(cname, None, ctypes.byref(size), None, 0) == 0 and size.value > 0:
                buf = ctypes.create_string_buffer(size.value)
                if fn(cname, buf, ctypes.byref(size), None, 0) == 0:
                    return buf.value.decode("utf-8", errors="replace").strip()
        except (AttributeError, OSError):
            pass
    try:
        out = subprocess.check_output(["sysctl", "-n", name], text=True, stderr=subprocess.DEVNULL).strip()
        return out or None
    except Exception:
        return None


def _env_integer(name: str, env: Mapping[str, str]) -> int | None:
    raw = env.get(name, "").strip()
    if not raw:
        return None
    if not re.fullmatch(r"[+-]?[0-9]+", raw):
        raise ValueError(f"{name} must be an integer (MiB for memory limits); got {raw!r}.")
    return int(raw)


def _env_truthy(name: str, env: Mapping[str, str], default: bool = False) -> bool:
    raw = env.get(name)
    if raw is None or not raw.strip():
        return default
    token = raw.strip().lower()
    if token in _TRUE_VALUES:
        return True
    if token in _FALSE_VALUES:
        return False
    return default


def _parse_caps_int(caps: int | str | None) -> int | None:
    if caps is None or isinstance(caps, bool):
        return None
    if isinstance(caps, int):
        return int(caps)
    raw = str(caps).strip().lower()
    if not raw:
        return None
    try:
        return int(raw, 16)
    except ValueError:
        return None


def _normalize_caps_hex(caps: int | str | None) -> str | None:
    if caps is None or isinstance(caps, bool):
        return None
    if isinstance(caps, int):
        return hex(caps)
    raw = str(caps).strip().lower()
    if not raw:
        return None
    try:
        return hex(int(raw, 16))
    except ValueError:
        return raw


def _extract_fbc_revision(text: str | None) -> int | None:
    if not text:
        return None
    m = re.search(r"fbc([0-9]+)", str(text), re.IGNORECASE)
    return int(m.group(1)) if m else None


def is_fbc6_plugin(*, caps: int | str | None = None, env: Mapping[str, str] | None = None) -> bool:
    """Detect fbc6+ MetalJAX plugin (caps & 0x1c0, loaded dylib, path, or version) without JAX init."""
    mapping = os.environ if env is None else env
    caps_int = _parse_caps_int(caps)
    if caps_int is not None:
        return bool(caps_int & _FBC6_CAP_MASK)
    loaded_path = _find_loaded_dylib(
        b"libmetal_pjrt_native.dylib",
        env_override="METALJAX_PLUGIN_PATH",
        env=mapping,
    )
    if loaded_path is not None:
        loaded_caps = _parse_caps_int(_probe_loaded_caps_hex(loaded_path))
        if loaded_caps is not None:
            return bool(loaded_caps & _FBC6_CAP_MASK)
    plugin_path = mapping.get("METALJAX_PLUGIN_PATH", "").strip()
    path_rev = _extract_fbc_revision(plugin_path)
    if path_rev is not None:
        return path_rev >= 6
    try:
        dist_ver = importlib.metadata.version("metaljax")
    except Exception:
        dist_ver = ""
    ver_rev = _extract_fbc_revision(dist_ver)
    if ver_rev is not None:
        return ver_rev >= 6
    return False


def select_auto_cbuf_profile(
    *,
    env: Mapping[str, str] | None = None,
    residue_count: int | None = None,
    caps: int | str | None = None,
) -> str:
    """Auto-select optimal command-buffer cadence without overriding explicit user choices.

    Uses low_mem (100/128) on fbc6+ or N <= 256, and balanced (150/256) on legacy
    fbc4/fbc5 plugins when residue_count >= 384.
    """
    if is_fbc6_plugin(caps=caps, env=env):
        return "low_mem"
    if residue_count is not None:
        n_res = int(residue_count)
        if n_res <= 256:
            return "low_mem"
        if n_res >= 384:
            return "balanced"
    return DEFAULT_CBUF_PROFILE


def strip_auto_mlx_cbuf_env(env: dict[str, str]) -> list[str]:
    """Strip only parent-auto-injected MLX_MAX_* keys, preserving user-exported overrides."""
    has_marker = env.get(AUTO_MLX_CBUF_ENV, "").strip() == "1"
    raw_keys = env.get(AUTO_MLX_CBUF_KEYS_ENV, "").strip()
    if not has_marker and not raw_keys:
        return []
    env.pop(AUTO_MLX_CBUF_ENV, None)
    env.pop(AUTO_MLX_CBUF_KEYS_ENV, None)
    allowed = ("MLX_MAX_OPS_PER_BUFFER", "MLX_MAX_MB_PER_BUFFER")
    targets = tuple(k.strip() for k in raw_keys.split(",") if k.strip() in allowed) if raw_keys else allowed
    removed: list[str] = []
    for key in targets:
        if key in env:
            env.pop(key, None)
            removed.append(key)
    return removed


def resolve_cbuf_profile(
    profile: str | None = None,
    env: Mapping[str, str] | None = None,
    *,
    residue_count: int | None = None,
    caps: int | str | None = None,
) -> str:
    """Resolve and validate the Metal command-buffer cadence profile name."""
    mapping = os.environ if env is None else env
    raw = profile if profile is not None else mapping.get("FREEBINDCRAFT_METAL_CBUF_PROFILE", "")
    name = raw.strip().lower() if raw else ""
    if not name:
        return select_auto_cbuf_profile(env=mapping, residue_count=residue_count, caps=caps)
    if name not in METAL_CBUF_PROFILES:
        valid = ", ".join(METAL_CBUF_PROFILES)
        raise ValueError(f"Unknown FREEBINDCRAFT_METAL_CBUF_PROFILE={raw!r}; expected one of: {valid}.")
    return name


def resolve_cbuf_env(
    env: Mapping[str, str] | None = None,
    profile: str | None = None,
    *,
    residue_count: int | None = None,
    caps: int | str | None = None,
) -> dict[str, str]:
    """Return missing MLX command-buffer env defaults for the selected profile (overwrite=0 semantics)."""
    mapping = os.environ if env is None else env
    selected = resolve_cbuf_profile(profile=profile, env=mapping, residue_count=residue_count, caps=caps)
    ops, mb = METAL_CBUF_PROFILES[selected]
    updates: dict[str, str] = {}
    if not mapping.get("MLX_MAX_OPS_PER_BUFFER", "").strip():
        updates["MLX_MAX_OPS_PER_BUFFER"] = str(ops)
    if not mapping.get("MLX_MAX_MB_PER_BUFFER", "").strip():
        updates["MLX_MAX_MB_PER_BUFFER"] = str(mb)
    return updates


def query_hw_memsize() -> int:
    """Return total physical memory in bytes via hw.memsize (falling back to psutil)."""
    mem = _sysctl_int("hw.memsize")
    if mem is not None and mem > 0:
        return mem
    try:
        import psutil

        return int(psutil.virtual_memory().total)
    except Exception:
        return 0


def query_memory_pressure_level() -> int:
    """Return macOS VM pressure level: 1=normal, 2=warning, 4=critical."""
    level = _sysctl_int("kern.memorystatus_vm_pressure_level", 1)
    return int(level) if level is not None and level > 0 else 1


def query_process_phys_footprint(pid: int | None = None) -> int | None:
    """Return live macOS task physical footprint (ri_phys_footprint) in bytes, or None."""
    if platform.system() != "Darwin":
        return None
    libc = _get_libc()
    if libc is None:
        return None
    try:
        fn = libc.proc_pid_rusage
        fn.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(_RusageInfoV0)]
        fn.restype = ctypes.c_int
        info = _RusageInfoV0()
        target_pid = os.getpid() if pid is None else int(pid)
        rc = fn(target_pid, _RUSAGE_INFO_V0, ctypes.byref(info))
        if rc != 0:
            return None
        return int(info.ri_phys_footprint)
    except (AttributeError, OSError, TypeError):
        return None


def process_phys_footprint_bytes(pid: int | None = None) -> int | None:
    """Return live macOS task physical footprint (ri_phys_footprint) in bytes, or None."""
    return query_process_phys_footprint(pid)


def process_phys_footprint_gib(pid: int | None = None) -> float | None:
    """Return live macOS task physical footprint (ri_phys_footprint) in GiB, or None."""
    raw = query_process_phys_footprint(pid)
    return None if raw is None else float(raw) / float(_GIB)


def _snapshot_from_host_statistics64() -> UnifiedMemorySnapshot | None:
    libc = _get_libc()
    if libc is None:
        return None
    host = None
    try:
        mach_host_self = libc.mach_host_self
        mach_host_self.argtypes = []
        mach_host_self.restype = ctypes.c_uint32

        host_page_size = libc.host_page_size
        host_page_size.argtypes = [ctypes.c_uint32, ctypes.POINTER(ctypes.c_size_t)]
        host_page_size.restype = ctypes.c_int

        host_statistics64 = libc.host_statistics64
        host_statistics64.argtypes = [
            ctypes.c_uint32,
            ctypes.c_int,
            ctypes.c_void_p,
            ctypes.POINTER(ctypes.c_uint32),
        ]
        host_statistics64.restype = ctypes.c_int

        host = mach_host_self()
        page_sz = ctypes.c_size_t(0)
        if host_page_size(host, ctypes.byref(page_sz)) != 0 or page_sz.value == 0:
            page = _PAGE_SIZE_DEFAULT
        else:
            page = int(page_sz.value)

        vm = _VmStatistics64Rev1()
        count = ctypes.c_uint32(ctypes.sizeof(vm) // ctypes.sizeof(ctypes.c_int32))
        if host_statistics64(host, _HOST_VM_INFO64, ctypes.byref(vm), ctypes.byref(count)) != 0:
            return None

        total = query_hw_memsize()
        if total <= 0:
            return None
        pressure = query_memory_pressure_level()
        return _build_snapshot_from_counts(
            total_bytes=total,
            page_size=page,
            free_pages=int(vm.free_count),
            speculative_pages=int(vm.speculative_count),
            active_pages=int(vm.active_count),
            inactive_pages=int(vm.inactive_count),
            wire_pages=int(vm.wire_count),
            purgeable_pages=int(vm.purgeable_count),
            external_pages=int(vm.external_page_count),
            internal_pages=int(vm.internal_page_count),
            compressor_pages=int(vm.compressor_page_count),
            pressure_level=pressure,
            source="host_statistics64",
        )
    except (AttributeError, OSError):
        return None
    finally:
        if host:
            try:
                task_self = ctypes.c_uint32.in_dll(libc, "mach_task_self_").value
                dealloc = libc.mach_port_deallocate
                dealloc.argtypes = [ctypes.c_uint32, ctypes.c_uint32]
                dealloc.restype = ctypes.c_int
                dealloc(task_self, host)
            except (AttributeError, ValueError, OSError):
                pass


def _build_snapshot_from_counts(
    *,
    total_bytes: int,
    page_size: int,
    free_pages: int,
    speculative_pages: int,
    active_pages: int,
    inactive_pages: int,
    wire_pages: int,
    purgeable_pages: int,
    external_pages: int,
    internal_pages: int,
    compressor_pages: int,
    pressure_level: int,
    source: str,
) -> UnifiedMemorySnapshot:
    free_non_spec = max(0, free_pages - speculative_pages) * page_size
    spec_b = max(0, speculative_pages) * page_size
    active_b = max(0, active_pages) * page_size
    inactive_b = max(0, inactive_pages) * page_size
    wired_b = max(0, wire_pages) * page_size
    purgeable_b = max(0, purgeable_pages) * page_size
    file_b = max(0, external_pages) * page_size
    anon_b = max(0, internal_pages) * page_size
    comp_b = max(0, compressor_pages) * page_size
    # Match MetalJAX runtime/memory.cc accounting: purgeable pages are a subset of internal.
    non_purgeable_anon = max(0, internal_pages - purgeable_pages) * page_size
    claimed_b = wired_b + non_purgeable_anon + comp_b
    reclaimable_b = file_b + purgeable_b
    return UnifiedMemorySnapshot(
        total_bytes=int(total_bytes),
        free_bytes=free_non_spec,
        speculative_bytes=spec_b,
        active_bytes=active_b,
        inactive_bytes=inactive_b,
        wired_bytes=wired_b,
        purgeable_bytes=purgeable_b,
        file_backed_bytes=file_b,
        anonymous_bytes=anon_b,
        compressor_bytes=comp_b,
        claimed_bytes=claimed_b,
        reclaimable_bytes=reclaimable_b,
        pressure_level=int(pressure_level),
        source=source,
    )


def _parse_vm_stat_output(text: str, total_bytes: int, pressure_level: int = 1) -> UnifiedMemorySnapshot | None:
    m_page = re.search(r"page size of\s+([0-9]+)\s+bytes", text)
    if not m_page:
        return None
    page = int(m_page.group(1))
    counts: dict[str, int] = {}
    for line in text.splitlines():
        if ":" not in line:
            continue
        key, raw_val = line.split(":", 1)
        val_clean = raw_val.strip().rstrip(".")
        if val_clean.isdigit():
            counts[key.strip().lower()] = int(val_clean)
    if "pages free" not in counts:
        return None
    return _build_snapshot_from_counts(
        total_bytes=total_bytes,
        page_size=page,
        free_pages=counts.get("pages free", 0),
        speculative_pages=counts.get("pages speculative", 0),
        active_pages=counts.get("pages active", 0),
        inactive_pages=counts.get("pages inactive", 0),
        wire_pages=counts.get("pages wired down", 0),
        purgeable_pages=counts.get("pages purgeable", 0),
        external_pages=counts.get("file-backed pages", 0),
        internal_pages=counts.get("anonymous pages", 0),
        compressor_pages=counts.get("pages occupied by compressor", 0),
        pressure_level=pressure_level,
        source="vm_stat",
    )


def _snapshot_from_vm_stat() -> UnifiedMemorySnapshot | None:
    if platform.system() != "Darwin":
        return None
    total = query_hw_memsize()
    if total <= 0:
        return None
    try:
        out = subprocess.check_output(
            ["/usr/bin/vm_stat"],
            text=True,
            stderr=subprocess.DEVNULL,
            env=dict(os.environ, LC_ALL="C"),
        )
        return _parse_vm_stat_output(out, total, pressure_level=query_memory_pressure_level())
    except Exception:
        return None


def _snapshot_from_psutil() -> UnifiedMemorySnapshot:
    import psutil

    vm = psutil.virtual_memory()
    total = int(vm.total)
    available = min(int(vm.available), total)
    free = int(getattr(vm, "free", available))
    active = int(getattr(vm, "active", 0))
    inactive = int(getattr(vm, "inactive", 0))
    wired = int(getattr(vm, "wired", 0))
    claimed = max(0, total - available)
    return UnifiedMemorySnapshot(
        total_bytes=total,
        free_bytes=free,
        speculative_bytes=0,
        active_bytes=active,
        inactive_bytes=inactive,
        wired_bytes=wired,
        purgeable_bytes=0,
        file_backed_bytes=0,
        anonymous_bytes=max(0, claimed - wired),
        compressor_bytes=0,
        claimed_bytes=claimed,
        reclaimable_bytes=0,
        pressure_level=query_memory_pressure_level(),
        source="psutil",
    )


def query_unified_memory() -> UnifiedMemorySnapshot:
    """Query unified-memory counters via host_statistics64, falling back to vm_stat then psutil."""
    if platform.system() == "Darwin":
        snap = _snapshot_from_host_statistics64()
        if snap is not None:
            return snap
        snap = _snapshot_from_vm_stat()
        if snap is not None:
            return snap
    return _snapshot_from_psutil()


def working_set_fraction(total_bytes: int) -> float:
    """Recommended Metal working-set fraction by unified-memory tier."""
    if total_bytes >= 64 * _GIB:
        return 0.85
    if total_bytes >= 32 * _GIB:
        return 0.70
    return 0.60


def _resolve_worker_partition(
    env: Mapping[str, str],
    worker_count: int | None = None,
    worker_budget_fraction: float | None = None,
) -> tuple[int, float]:
    if worker_count is None:
        parsed_count = _env_integer("FREEBINDCRAFT_METAL_WORKER_COUNT", env)
        count = 1 if parsed_count is None else parsed_count
    else:
        count = int(worker_count)
    if count < 1:
        raise ValueError(f"FREEBINDCRAFT_METAL_WORKER_COUNT must be >= 1; got {count}.")

    if worker_budget_fraction is None:
        raw_frac = env.get("FREEBINDCRAFT_METAL_WORKER_BUDGET_FRACTION", "").strip()
        if raw_frac:
            try:
                frac = float(raw_frac)
            except ValueError as exc:
                raise ValueError(
                    f"FREEBINDCRAFT_METAL_WORKER_BUDGET_FRACTION must be in (0, 1]; got {raw_frac!r}."
                ) from exc
        else:
            frac = 1.0 / float(count)
    else:
        frac = float(worker_budget_fraction)
    if not (0.0 < frac <= 1.0):
        raise ValueError(f"worker_budget_fraction must be in (0, 1]; got {frac!r}.")
    return count, frac


def _parse_auto_flush_marker(env: Mapping[str, str]) -> dict[str, str]:
    raw = env.get(AUTO_METAL_FLUSH_ENV, "").strip()
    if not raw:
        return {}
    parsed: dict[str, str] = {}
    for token in raw.split(","):
        if "=" not in token:
            continue
        key, val = token.split("=", 1)
        key = key.strip()
        val = val.strip()
        if key in _AUTO_METAL_FLUSH_KEYS and val:
            parsed[key] = val
    return parsed


def _parse_caps_int(caps: int | str | None) -> int | None:
    if caps is None:
        return None
    if isinstance(caps, int):
        return caps
    raw = str(caps).strip()
    if not raw:
        return None
    try:
        return int(raw, 0)
    except ValueError:
        return None


def m6_flush_unlock_enabled(
    env: Mapping[str, str] | None = None,
    *,
    caps: int | str | None = None,
) -> bool:
    """Return True when high-memory Metal flush scaling is permitted.

    Respects explicit opt-out via ``FREEBINDCRAFT_METAL_M6_FLUSH_UNLOCK=0`` and
    gates off legacy ``MetalJAX`` plugins when ``caps`` is known to be ``< 0x4000``.
    """
    mapping = os.environ if env is None else env
    if not _env_truthy("FREEBINDCRAFT_METAL_M6_FLUSH_UNLOCK", mapping, default=True):
        return False
    parsed_caps = _parse_caps_int(caps)
    if parsed_caps is not None and parsed_caps < 0x4000:
        return False
    return True


def resolve_m6_flush_env(
    budget_mb: int,
    *,
    total_bytes: int | None = None,
    env: Mapping[str, str] | None = None,
    caps: int | str | None = None,
    include_explicit: bool = False,
) -> dict[str, str]:
    """Compute high-memory MetalJAX flush/free-floor env defaults without overriding user vars."""
    mapping = os.environ if env is None else env
    flush_unlock = m6_flush_unlock_enabled(mapping, caps=caps)
    total = query_hw_memsize() if total_bytes is None else max(0, int(total_bytes))
    out: dict[str, str] = {}
    auto_flush_marker = _parse_auto_flush_marker(mapping)
    explicit_fp_raw = mapping.get("METALJAX_FLUSH_FOOTPRINT_MB", "").strip()
    explicit_clear_raw = mapping.get("METALJAX_FLUSH_CLEAR_MB", "").strip()
    explicit_fp = (
        None
        if (explicit_fp_raw and auto_flush_marker.get("METALJAX_FLUSH_FOOTPRINT_MB") == explicit_fp_raw)
        else _env_integer("METALJAX_FLUSH_FOOTPRINT_MB", mapping)
    )
    explicit_clear = (
        None
        if (explicit_clear_raw and auto_flush_marker.get("METALJAX_FLUSH_CLEAR_MB") == explicit_clear_raw)
        else _env_integer("METALJAX_FLUSH_CLEAR_MB", mapping)
    )
    if include_explicit:
        if explicit_fp is not None:
            out["METALJAX_FLUSH_FOOTPRINT_MB"] = str(explicit_fp)
        if explicit_clear is not None:
            out["METALJAX_FLUSH_CLEAR_MB"] = str(explicit_clear)
    if not flush_unlock or total <= 0 or int(budget_mb) <= 0:
        if include_explicit and auto_flush_marker:
            out[AUTO_METAL_FLUSH_ENV] = ""
        return out
    total_mb = total // _MIB
    new_marker: list[str] = []
    if explicit_fp is None:
        max_fp_mb = max(_MIN_BUDGET_MIB, (total_mb * 21) // 32)
        flush_fp_mb = min(max_fp_mb, max(1, (int(budget_mb) * 9) // 10))
        out["METALJAX_FLUSH_FOOTPRINT_MB"] = str(flush_fp_mb)
        new_marker.append(f"METALJAX_FLUSH_FOOTPRINT_MB={flush_fp_mb}")
    if explicit_clear is None:
        max_clear_mb = max(_MIN_BUDGET_MIB, (total_mb * 35) // 64)
        flush_clear_mb = min(max_clear_mb, max(1, (int(budget_mb) * 3) // 4))
        out["METALJAX_FLUSH_CLEAR_MB"] = str(flush_clear_mb)
        new_marker.append(f"METALJAX_FLUSH_CLEAR_MB={flush_clear_mb}")
    if new_marker:
        out[AUTO_METAL_FLUSH_ENV] = ",".join(new_marker)
    elif include_explicit and auto_flush_marker:
        out[AUTO_METAL_FLUSH_ENV] = ""
    if total >= M6_FLUSH_UNLOCK_HIGH_MEM_BYTES and _env_integer("METALJAX_MEM_FREE_FLOOR_MB", mapping) is None:
        out["METALJAX_MEM_FREE_FLOOR_MB"] = str(M6_HIGH_MEM_FREE_FLOOR_MIB)
    return out


def compute_memory_budget(
    snapshot: UnifiedMemorySnapshot | None = None,
    *,
    env: Mapping[str, str] | None = None,
    self_footprint_bytes: int | None = None,
    worker_count: int | None = None,
    worker_budget_fraction: float | None = None,
    include_cbuf_env: bool = True,
    residue_count: int | None = None,
    caps: int | str | None = None,
) -> MemoryBudgetDecision:
    """Compute Metal governor limits from reclaim-aware unified-memory headroom.

    Uses total - other_claimed - reserve (clamped by Metal working-set fraction and
    explicit env caps) so reclaimable macOS file cache / purgeable memory never
    starves the budget while genuine wired + non-purgeable anonymous + compressor
    usage still throttles safely.

    Explicit METALJAX_MEM_BUDGET_MB is treated as a per-process cap and is NOT
    divided again by worker_count.
    """
    mapping = os.environ if env is None else env
    snap = query_unified_memory() if snapshot is None else snapshot
    if self_footprint_bytes is None:
        self_fp = query_process_phys_footprint() if snapshot is None else 0
    else:
        self_fp = int(self_footprint_bytes)

    total = max(0, int(snap.total_bytes))
    raw_reserve = mapping.get("FREEBINDCRAFT_METAL_RESERVE_GIB", "16" if total >= 64 * _GIB else "8")
    try:
        reserve_gib = Decimal(raw_reserve)
    except InvalidOperation as exc:
        raise ValueError("FREEBINDCRAFT_METAL_RESERVE_GIB must be finite and nonnegative.") from exc
    if not reserve_gib.is_finite() or reserve_gib < 0:
        raise ValueError("FREEBINDCRAFT_METAL_RESERVE_GIB must be finite and nonnegative.")
    reserve = int((reserve_gib * _GIB).to_integral_value(rounding=ROUND_CEILING))

    count, frac = _resolve_worker_partition(
        mapping, worker_count=worker_count, worker_budget_fraction=worker_budget_fraction
    )

    ws_cap_bytes = int(total * working_set_fraction(total))
    reserve_cap_bytes = max(0, total - reserve)
    system_cap_bytes = min(ws_cap_bytes, reserve_cap_bytes) if ws_cap_bytes > 0 else reserve_cap_bytes
    explicit_sys = _env_integer("METALJAX_MEM_SYS_MB", mapping)
    if explicit_sys is not None and explicit_sys > 0:
        system_cap_bytes = min(system_cap_bytes, explicit_sys * _MIB)
    system_mb = max(_MIN_BUDGET_MIB, system_cap_bytes // _MIB)

    # Subtract our own footprint so restarts/re-evaluations never double-count it against
    # METALJAX_MEM_BUDGET_MB (which bounds this process's total ri_phys_footprint).
    fp_credit = max(0, int(self_fp)) if self_fp is not None else 0
    other_claimed = max(0, int(snap.claimed_bytes) - fp_credit)
    headroom_bytes = max(0, system_cap_bytes - other_claimed)

    if snap.pressure_level >= 4:
        # Critical kernel pressure: anchor to immediately free + half purgeable memory.
        crit_bytes = max(0, snap.free_bytes + snap.purgeable_bytes // 2 - reserve)
        headroom_bytes = min(headroom_bytes, crit_bytes)
    elif snap.pressure_level == 2:
        headroom_bytes = int(headroom_bytes * 0.80)

    automatic_mb = max(_MIN_BUDGET_MIB, min(system_mb, headroom_bytes // _MIB))
    free_mb = max(0, (reserve + _MIB - 1) // _MIB)

    explicit_budget = _env_integer("METALJAX_MEM_BUDGET_MB", mapping)
    if explicit_budget is not None and explicit_budget > 0:
        budget_mb = min(system_mb, explicit_budget)
        effective_ceiling_mb = budget_mb
    else:
        partitioned_auto_mb = max(_MIN_BUDGET_MIB, int(automatic_mb * frac))
        budget_mb = min(system_mb, partitioned_auto_mb)
        effective_ceiling_mb = max(budget_mb, min(system_mb, int(system_mb * frac)))

    explicit_floor = _env_integer("METALJAX_MEM_FREE_FLOOR_MB", mapping)
    flush_unlock = m6_flush_unlock_enabled(mapping, caps=caps)
    if explicit_floor is not None:
        free_mb = max(free_mb, explicit_floor)
    elif flush_unlock and total >= M6_FLUSH_UNLOCK_HIGH_MEM_BYTES:
        # 4 GiB soft free-list floor on >= 96 GiB Macs with native-trunk MetalJAX;
        # smaller Macs (<= 64 GiB) and legacy plugins keep their existing reserve floor.
        free_mb = min(free_mb, M6_HIGH_MEM_FREE_FLOOR_MIB)

    out_env = {
        "METALJAX_MEM_GOVERNOR": mapping.get("METALJAX_MEM_GOVERNOR", "1"),
        "METALJAX_MEM_BUDGET_MB": str(budget_mb),
        "METALJAX_MEM_SYS_MB": str(system_mb),
        "METALJAX_MEM_FREE_FLOOR_MB": str(free_mb),
    }
    raw_budget_auto = mapping.get("METALJAX_MEM_BUDGET_AUTO", "").strip()
    budget_auto_opted_out = bool(raw_budget_auto) and raw_budget_auto.lower() in _FALSE_VALUES
    if explicit_budget is not None and explicit_budget > 0:
        if raw_budget_auto and not budget_auto_opted_out:
            out_env["METALJAX_MEM_BUDGET_AUTO"] = "0"
    elif budget_auto_opted_out:
        out_env["METALJAX_MEM_BUDGET_AUTO"] = raw_budget_auto
    elif total > 0:
        total_ceiling_mb = int(0.85 * (total // _MIB))
        out_env["METALJAX_MEM_BUDGET_AUTO"] = "1"
        out_env["METALJAX_MEM_CEILING_MB"] = str(min(total_ceiling_mb, effective_ceiling_mb))

    flush_updates = resolve_m6_flush_env(
        budget_mb,
        total_bytes=total,
        env=mapping,
        caps=caps,
        include_explicit=True,
    )
    # Free floor is already resolved above; merge flush thresholds and marker cleanly.
    flush_updates.pop("METALJAX_MEM_FREE_FLOOR_MB", None)
    out_env.update(flush_updates)
    flush_desc = ""
    if "METALJAX_FLUSH_FOOTPRINT_MB" in out_env or "METALJAX_FLUSH_CLEAR_MB" in out_env:
        flush_desc = (
            f"; flush {out_env.get('METALJAX_FLUSH_FOOTPRINT_MB', '?')}/"
            f"{out_env.get('METALJAX_FLUSH_CLEAR_MB', '?')}MiB"
        )
    cbuf_desc = ""
    if include_cbuf_env:
        cbuf_updates = resolve_cbuf_env(env=mapping, residue_count=residue_count, caps=caps)
        out_env.update(cbuf_updates)
        eff_ops = out_env.get("MLX_MAX_OPS_PER_BUFFER") or mapping.get("MLX_MAX_OPS_PER_BUFFER", "?")
        eff_mb = out_env.get("MLX_MAX_MB_PER_BUFFER") or mapping.get("MLX_MAX_MB_PER_BUFFER", "?")
        cbuf_desc = f"; cbuf {eff_ops}ops/{eff_mb}MiB"

    worker_desc = f"; workers {count} ({frac:.2f}x)" if count > 1 or frac < 1.0 else ""
    summary = (
        f"Metal memory: reserve {reserve / _GIB:g} GiB; budget {budget_mb / 1024:.2f} GiB "
        f"(claimed {other_claimed / _GIB:.2f}, reclaimable {snap.reclaimable_bytes / _GIB:.2f} / "
        f"{total / _GIB:.1f} GiB, src={snap.source}); "
        f"system ceiling {system_mb / 1024:.2f} GiB; free floor {free_mb / 1024:.2f} GiB"
        f"{flush_desc}{worker_desc}{cbuf_desc}."
    )
    return MemoryBudgetDecision(
        env=out_env,
        budget_bytes=budget_mb * _MIB,
        effective_ceiling_bytes=effective_ceiling_mb * _MIB,
        system_ceiling_bytes=system_mb * _MIB,
        reserve_bytes=reserve,
        worker_count=count,
        worker_budget_fraction=frac,
        snapshot=snap,
        self_footprint_bytes=self_fp,
        summary=summary,
    )


def system_memory_ceiling_bytes(*, env: Mapping[str, str] | None = None) -> int | None:
    """Return reclaim-aware effective Metal unified-memory ceiling in bytes, or None if unavailable."""
    decision = compute_memory_budget(env=env, include_cbuf_env=False)
    if decision.snapshot.total_bytes <= 0:
        return None
    return int(decision.effective_ceiling_bytes)


def memory_ceiling_gib(*, env: Mapping[str, str] | None = None) -> float | None:
    """Return reclaim-aware effective Metal unified-memory ceiling in GiB, or None if unavailable."""
    raw = system_memory_ceiling_bytes(env=env)
    return None if raw is None else float(raw) / float(_GIB)


def _find_loaded_dylib(
    substring: bytes,
    env_override: str | None = None,
    *,
    env: Mapping[str, str] | None = None,
) -> str | None:
    """Return path of an already dyld-loaded library without loading anything new."""
    mapping = os.environ if env is None else env
    override_real = None
    if env_override:
        override = mapping.get(env_override, "").strip()
        if override and os.path.isfile(override):
            override_real = os.path.realpath(override)
    try:
        proc = ctypes.CDLL(None)
        img_count = proc._dyld_image_count
        img_count.restype = ctypes.c_uint32
        img_name = proc._dyld_get_image_name
        img_name.argtypes = [ctypes.c_uint32]
        img_name.restype = ctypes.c_char_p
        fallback = None
        for i in range(img_count()):
            raw = img_name(i)
            if not raw:
                continue
            decoded = os.fsdecode(raw)
            if override_real is not None and os.path.realpath(decoded) == override_real:
                return decoded
            if fallback is None and substring in raw:
                fallback = decoded
        return fallback
    except (AttributeError, OSError):
        return None


def find_metal_plugin_dylib(*, env: Mapping[str, str] | None = None) -> str | None:
    """Locate libmetal_pjrt_native.dylib without initializing JAX or dlopening the plugin."""
    mapping = os.environ if env is None else env
    override = mapping.get("METALJAX_PLUGIN_PATH", "").strip()
    if override and os.path.isfile(override):
        return override
    loaded = _find_loaded_dylib(b"libmetal_pjrt_native.dylib", env_override="METALJAX_PLUGIN_PATH", env=mapping)
    if loaded and os.path.isfile(loaded):
        return loaded
    try:
        spec = importlib.util.find_spec("metaljax")
    except (ImportError, ValueError):
        return None
    if spec is None:
        return None
    roots: list[str] = []
    if spec.submodule_search_locations:
        roots.extend(spec.submodule_search_locations)
    elif spec.origin:
        roots.append(os.path.dirname(spec.origin))
    for root in roots:
        for rel in (
            os.path.join("lib", "libmetal_pjrt_native.dylib"),
            "libmetal_pjrt_native.dylib",
        ):
            cand = os.path.join(root, rel)
            if os.path.isfile(cand):
                return cand
    return None


def _file_sha256_cached(path: str) -> str | None:
    try:
        real = os.path.realpath(path)
        st = os.stat(real)
        cache_key = (real, st.st_size, st.st_mtime_ns)
        cached = _DYLIB_DIGEST_CACHE.get(cache_key)
        if cached is not None:
            return cached
        with open(real, "rb") as fh:
            if hasattr(hashlib, "file_digest"):
                digest = hashlib.file_digest(fh, "sha256").hexdigest()
            else:
                hasher = hashlib.sha256()
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    hasher.update(chunk)
                digest = hasher.hexdigest()
        _DYLIB_DIGEST_CACHE[cache_key] = digest
        return digest
    except OSError:
        return None


def _chip_name() -> str:
    global _CHIP_NAME_CACHE
    if _CHIP_NAME_CACHE is None:
        brand = _sysctl_str("machdep.cpu.brand_string")
        _CHIP_NAME_CACHE = brand or platform.processor() or platform.machine() or "unknown"
    return _CHIP_NAME_CACHE


def _macos_version() -> str:
    global _MACOS_VERSION_CACHE
    if _MACOS_VERSION_CACHE is None:
        ver = platform.mac_ver()[0] if platform.system() == "Darwin" else ""
        if not ver and platform.system() == "Darwin":
            try:
                ver = subprocess.check_output(["sw_vers", "-productVersion"], text=True, stderr=subprocess.DEVNULL).strip()
            except Exception:
                ver = ""
        _MACOS_VERSION_CACHE = ver or platform.release() or "unknown"
    return _MACOS_VERSION_CACHE


def _probe_loaded_caps_hex(loaded_path: str | None) -> str | None:
    if not loaded_path or not os.path.isfile(loaded_path):
        return None
    try:
        lib = ctypes.CDLL(loaded_path)
        abi_fn = getattr(lib, "metaljax_fbc_kernels_abi", None)
        if abi_fn is None:
            return None
        abi_fn.argtypes = []
        abi_fn.restype = ctypes.c_uint32
        return hex(int(abi_fn()))
    except OSError:
        return None


def metal_plugin_identity(*, caps: int | str | None = None, env: Mapping[str, str] | None = None) -> dict[str, Any]:
    """Return {dylib_path, dylib_sha256, caps, chip, macos_version, loaded} without initializing JAX.

    Only probes metaljax_fbc_kernels_abi() if libmetal_pjrt_native.dylib is already
    dyld-loaded in this process (or if the caller supplies `caps`).
    """
    mapping = os.environ if env is None else env
    loaded_path = _find_loaded_dylib(b"libmetal_pjrt_native.dylib", env_override="METALJAX_PLUGIN_PATH", env=mapping)
    dylib_path = find_metal_plugin_dylib(env=mapping)
    dylib_sha256 = _file_sha256_cached(dylib_path) if dylib_path else None
    if caps is not None:
        caps_hex = _normalize_caps_hex(caps)
    elif loaded_path is not None:
        caps_hex = _probe_loaded_caps_hex(loaded_path)
    else:
        caps_hex = None
    return {
        "dylib_path": dylib_path,
        "dylib_sha256": dylib_sha256,
        "caps": caps_hex,
        "chip": _chip_name(),
        "macos_version": _macos_version(),
        "loaded": loaded_path is not None,
    }


def _metal_allocator_runtime_allowed(env: Mapping[str, str] | None = None) -> bool:
    """Return False when JAX is explicitly configured or active on a non-Metal backend.

    On macOS, `JAX_PLATFORMS=cpu` can still dyld-load `libmetal_pjrt_native.dylib`;
    calling into MLX allocator/cache C++ entrypoints in headless or sandboxed CPU
    sessions triggers an uncaught `[metal::load_device]` abort.
    """
    mapping = os.environ if env is None else env
    for key in ("JAX_PLATFORMS", "JAX_PLATFORM_NAME"):
        raw = str(mapping.get(key, "") or "").strip().lower()
        if raw:
            parts = [p.strip() for p in raw.split(",") if p.strip()]
            if parts and "metal" not in parts:
                return False
    jax_mod = sys.modules.get("jax")
    if jax_mod is not None:
        default_backend = getattr(jax_mod, "default_backend", None)
        if callable(default_backend):
            try:
                if str(default_backend()).lower() != "metal":
                    return False
            except Exception:
                return False
    return True


def query_metal_allocator_bytes() -> dict[str, int] | None:
    """Query live MLX allocator bytes via an already-loaded metaljax plugin (no JAX init)."""
    if not _metal_allocator_runtime_allowed():
        return None
    global _ALLOC_STATS_FNS
    if _ALLOC_STATS_FNS is None:
        loaded_path = _find_loaded_dylib(b"libmetal_pjrt_native.dylib", env_override="METALJAX_PLUGIN_PATH")
        if not loaded_path or not os.path.isfile(loaded_path):
            return None
        try:
            lib = ctypes.CDLL(loaded_path)
            get_active = getattr(lib, "metaljax_get_active_memory", None)
            get_cache = getattr(lib, "metaljax_get_cache_memory", None)
            get_peak = getattr(lib, "metaljax_get_peak_memory", None)
            if get_active is None or get_cache is None or get_peak is None:
                return None
            for fn in (get_active, get_cache, get_peak):
                fn.argtypes = []
                fn.restype = ctypes.c_size_t
            _ALLOC_STATS_FNS = (get_active, get_cache, get_peak)
        except OSError:
            return None
    get_active, get_cache, get_peak = _ALLOC_STATS_FNS
    active = int(get_active())
    cache = int(get_cache())
    peak = int(get_peak())
    return {
        "active_bytes": active,
        "cache_bytes": cache,
        "peak_bytes": peak,
        "bytes_reserved": active + cache,
    }


def clear_metal_cache() -> bool:
    """Release unreferenced MLX buffer pool entries if the Metal plugin is already loaded."""
    if not _metal_allocator_runtime_allowed():
        return False
    global _CLEAR_CACHE_FN
    if _CLEAR_CACHE_FN is None:
        fn = None
        for substr, env_ov, sym in (
            (b"libmetal_pjrt_native.dylib", "METALJAX_PLUGIN_PATH", "metaljax_clear_cache"),
            (b"libmlx_metaljax.dylib", None, "_ZN3mlx4core11clear_cacheEv"),
        ):
            path = _find_loaded_dylib(substr, env_override=env_ov)
            if path and os.path.isfile(path):
                try:
                    lib = ctypes.CDLL(path)
                    cand = getattr(lib, sym, None)
                    if cand is not None:
                        cand.argtypes = []
                        cand.restype = None
                        fn = cand
                        break
                except OSError:
                    continue
        if fn is None:
            return False
        _CLEAR_CACHE_FN = fn
    _CLEAR_CACHE_FN()
    return True


def should_clear_metal_cache(
    *,
    force: bool = False,
    pressure_threshold: float = DEFAULT_CACHE_PRESSURE_THRESHOLD,
    max_cache_bytes: int | None = None,
    budget_bytes: int | None = None,
    footprint_bytes: int | None = None,
    bytes_reserved: int | None = None,
    cache_bytes: int | None = None,
    pressure_level: int | None = None,
    system_claimed_bytes: int | None = None,
    system_ceiling_bytes: int | None = None,
) -> tuple[bool, str]:
    """Pure watermark decision helper for pressure-gated MLX cache clearing."""
    if force:
        return True, "forced"
    if not (0.0 < pressure_threshold <= 1.0):
        raise ValueError(f"pressure_threshold must be in (0, 1]; got {pressure_threshold!r}.")
    if cache_bytes is not None and cache_bytes <= 0:
        return False, "cache_empty"
    if pressure_level is not None and pressure_level >= 2:
        return True, f"os_pressure_{pressure_level}"
    if budget_bytes is not None and budget_bytes > 0:
        watermark = int(budget_bytes * pressure_threshold)
        if footprint_bytes is not None and footprint_bytes >= watermark:
            return True, "footprint_watermark"
        if bytes_reserved is not None and bytes_reserved >= watermark:
            return True, "reserved_watermark"
    if system_ceiling_bytes is not None and system_ceiling_bytes > 0 and system_claimed_bytes is not None:
        if system_claimed_bytes >= int(system_ceiling_bytes * pressure_threshold):
            return True, "system_ceiling_watermark"
    if max_cache_bytes is None:
        if budget_bytes is not None and budget_bytes > 0:
            cap = min(DEFAULT_MAX_CACHE_BYTES, max(512 * _MIB, int(budget_bytes * 0.25)))
        else:
            cap = DEFAULT_MAX_CACHE_BYTES
    else:
        cap = max_cache_bytes
    if cache_bytes is not None and cap > 0 and cache_bytes >= cap:
        return True, "cache_cap"
    return False, "below_watermark"


def maybe_clear_metal_cache(
    force: bool = False,
    pressure_threshold: float = DEFAULT_CACHE_PRESSURE_THRESHOLD,
    *,
    max_cache_bytes: int | None = None,
    budget_bytes: int | None = None,
    system_ceiling_bytes: int | None = None,
    env: Mapping[str, str] | None = None,
    clear_fn: Callable[[], object] | None = None,
    stats_fn: Callable[[], Mapping[str, int] | None] | None = None,
    footprint_fn: Callable[[], int | None] | None = None,
    memory_fn: Callable[[], UnifiedMemorySnapshot | None] | None = None,
) -> bool:
    """Clear MLX's buffer cache only when forced or approaching memory watermarks.

    Returns True if cache clearing was invoked, False if retained.
    """
    mapping = os.environ if env is None else env
    env_force = _env_truthy("FREEBINDCRAFT_METAL_ALWAYS_CLEAR_CACHE", mapping, default=False)
    do_clear = clear_metal_cache if clear_fn is None else clear_fn
    if force or env_force:
        res = do_clear()
        return True if res is None else bool(res)

    if max_cache_bytes is None:
        env_cap_mb = _env_integer("FREEBINDCRAFT_METAL_MAX_CACHE_MB", mapping)
        if env_cap_mb is not None and env_cap_mb > 0:
            max_cache_bytes = env_cap_mb * _MIB

    stats = (query_metal_allocator_bytes if stats_fn is None else stats_fn)()
    if stats is None and clear_fn is None:
        return False
    footprint = (query_process_phys_footprint if footprint_fn is None else footprint_fn)()
    mem = (query_unified_memory if memory_fn is None else memory_fn)()

    clear_needed, _reason = should_clear_metal_cache(
        force=False,
        pressure_threshold=pressure_threshold,
        max_cache_bytes=max_cache_bytes,
        budget_bytes=budget_bytes,
        footprint_bytes=footprint,
        bytes_reserved=(None if stats is None else stats.get("bytes_reserved")),
        cache_bytes=(None if stats is None else stats.get("cache_bytes")),
        pressure_level=(None if mem is None else mem.pressure_level),
        system_claimed_bytes=(None if mem is None else mem.claimed_bytes),
        system_ceiling_bytes=system_ceiling_bytes,
    )
    if not clear_needed:
        return False
    res = do_clear()
    return True if res is None else bool(res)


def selftest_cache_enabled(env: Mapping[str, str] | None = None) -> bool:
    """Return False when FREEBINDCRAFT_METAL_NO_SELFTEST_CACHE=1 disables the disk cache."""
    mapping = os.environ if env is None else env
    return not _env_truthy("FREEBINDCRAFT_METAL_NO_SELFTEST_CACHE", mapping, default=False)


def selftest_cache_dir(env: Mapping[str, str] | None = None) -> Path:
    """Return directory for atomic Metal self-test cache entries."""
    mapping = os.environ if env is None else env
    override = mapping.get("FREEBINDCRAFT_METAL_SELFTEST_CACHE_DIR", "").strip()
    if override:
        return Path(override)
    xdg_cache = mapping.get("XDG_CACHE_HOME", "").strip()
    if xdg_cache:
        return Path(xdg_cache) / "freebindcraft" / "metal_selftest"
    return Path.home() / ".cache" / "freebindcraft" / "metal_selftest"


def make_metal_selftest_cache_key(
    *,
    plugin_dylib_sha256: str | None,
    caps_hex: int | str | None,
    chip_name: str | None = None,
    macos_version: str | None = None,
    selftest_version: int | str = FBC_METAL_SELFTEST_VERSION,
    variant: str = "default",
    flash_direct_pack4: str | None = None,
    flash_v3_tile: str | None = None,
    env: Mapping[str, str] | None = None,
) -> dict[str, str]:
    """Build a normalized self-test cache key dict."""
    mapping = os.environ if env is None else env
    sha = (plugin_dylib_sha256 or "").strip().lower()
    caps = _normalize_caps_hex(caps_hex) or ""
    chip = (_chip_name() if chip_name is None else str(chip_name)).strip()
    os_ver = (_macos_version() if macos_version is None else str(macos_version)).strip()
    st_ver = str(selftest_version).strip()
    var = str(variant).strip().lower() or "default"
    pack4_val = (
        mapping.get("METALJAX_FLASH_DIRECT_PACK4", "")
        if flash_direct_pack4 is None
        else flash_direct_pack4
    )
    v3_tile_val = (
        mapping.get("METALJAX_FLASH_V3_TILE", "")
        if flash_v3_tile is None
        else flash_v3_tile
    )
    return {
        "plugin_dylib_sha256": sha,
        "caps_hex": caps,
        "chip_name": chip,
        "macos_version": os_ver,
        "selftest_version": st_ver,
        "variant": var,
        "metaljax_flash_direct_pack4": str(pack4_val).strip().lower(),
        "metaljax_flash_v3_tile": str(v3_tile_val).strip().lower(),
    }


def _normalize_selftest_key(
    key: Mapping[str, Any] | tuple[Any, ...],
    *,
    env: Mapping[str, str] | None = None,
) -> dict[str, str] | None:
    if isinstance(key, tuple):
        if len(key) < 5:
            return None
        sha, caps, chip, os_ver, st_ver = key[:5]
        variant = key[5] if len(key) >= 6 else "default"
        pack4 = key[6] if len(key) >= 7 else None
        v3_tile = key[7] if len(key) >= 8 else None
        norm = make_metal_selftest_cache_key(
            plugin_dylib_sha256=None if sha is None else str(sha),
            caps_hex=caps,
            chip_name=None if chip is None else str(chip),
            macos_version=None if os_ver is None else str(os_ver),
            selftest_version=st_ver,
            variant=str(variant),
            flash_direct_pack4=None if pack4 is None else str(pack4),
            flash_v3_tile=None if v3_tile is None else str(v3_tile),
            env=env,
        )
    elif isinstance(key, Mapping):
        raw_pack4 = (
            key["metaljax_flash_direct_pack4"]
            if "metaljax_flash_direct_pack4" in key
            else key.get("METALJAX_FLASH_DIRECT_PACK4")
        )
        raw_v3_tile = (
            key["metaljax_flash_v3_tile"]
            if "metaljax_flash_v3_tile" in key
            else key.get("METALJAX_FLASH_V3_TILE")
        )
        norm = make_metal_selftest_cache_key(
            plugin_dylib_sha256=key.get("plugin_dylib_sha256") or key.get("dylib_sha256"),
            caps_hex=key.get("caps_hex") if "caps_hex" in key else key.get("caps"),
            chip_name=key.get("chip_name") if "chip_name" in key else key.get("chip"),
            macos_version=key.get("macos_version"),
            selftest_version=key.get(
                "selftest_version",
                key.get("fbc_selftest_version", FBC_METAL_SELFTEST_VERSION),
            ),
            variant=str(key.get("variant", "default")),
            flash_direct_pack4=raw_pack4,
            flash_v3_tile=raw_v3_tile,
            env=env,
        )
    else:
        return None
    if not (
        norm["plugin_dylib_sha256"]
        and norm["caps_hex"]
        and norm["chip_name"]
        and norm["macos_version"]
        and norm["selftest_version"]
    ):
        return None
    return norm


def _selftest_entry_path(norm_key: dict[str, str], cache_dir: Path) -> Path:
    canonical = json.dumps(norm_key, sort_keys=True, separators=(",", ":"))
    digest = hashlib.sha256(canonical.encode("utf-8")).hexdigest()[:32]
    return cache_dir / f"{digest}.json"


def load_cached_metal_selftest(
    key: Mapping[str, Any] | tuple[Any, ...],
    *,
    cache_dir: str | os.PathLike[str] | None = None,
    env: Mapping[str, str] | None = None,
) -> Any | None:
    """Load a disk-cached Metal self-test result, or None on miss/bypass/invalidation."""
    if not selftest_cache_enabled(env=env):
        return None
    norm = _normalize_selftest_key(key, env=env)
    if norm is None:
        return None
    target_dir = selftest_cache_dir(env=env) if cache_dir is None else Path(cache_dir)
    path = _selftest_entry_path(norm, target_dir)
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(payload, dict) or payload.get("key") != norm or "result" not in payload:
        return None
    return payload["result"]


def save_cached_metal_selftest(
    key: Mapping[str, Any] | tuple[Any, ...],
    result: Any,
    *,
    cache_dir: str | os.PathLike[str] | None = None,
    env: Mapping[str, str] | None = None,
) -> bool:
    """Atomically persist a Metal self-test result keyed by plugin/hardware/version identity."""
    if not selftest_cache_enabled(env=env):
        return False
    norm = _normalize_selftest_key(key, env=env)
    if norm is None:
        return False
    target_dir = selftest_cache_dir(env=env) if cache_dir is None else Path(cache_dir)
    target = _selftest_entry_path(norm, target_dir)
    payload = {
        "key": norm,
        "result": result,
        "saved_at_unix": time.time(),
    }
    tmp_path: str | None = None
    try:
        encoded = json.dumps(payload, sort_keys=True, separators=(",", ":"))
        target_dir.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=str(target_dir),
            prefix=f".{target.stem}.",
            suffix=".tmp",
            delete=False,
        ) as fh:
            tmp_path = fh.name
            fh.write(encoded)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, target)
        return True
    except (OSError, TypeError, ValueError):
        if tmp_path is not None:
            try:
                os.unlink(tmp_path)
            except OSError:
                pass
        return False
