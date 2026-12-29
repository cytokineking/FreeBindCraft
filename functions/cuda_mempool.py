# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Pure-stdlib CUDA async mempool management helpers (``cuMemPool*`` via ``ctypes``).

FreeBindCraft defaults to XLA's BFC allocator (``XLA_PYTHON_CLIENT_MEM_FRACTION``) so
multi-worker VRAM caps and existing campaign packing contracts remain enforceable.
When a deployment opts into ``XLA_PYTHON_CLIENT_ALLOCATOR=cuda_async`` (for example,
elastic VRAM sharing between JAX AF2 and external GPU subprocesses such as Mol-1
``cf-af3``, ``tmol``, or ``omm-cuda``), this module provides:

  1. ``is_cuda_async_allocator_active(env=None)``: checks allocator env settings.
  2. ``cuda_default_mempool_reserved_bytes(device_ordinal=0)``: queries
     ``CU_MEMPOOL_ATTR_RESERVED_MEM_CURRENT`` so ``nvidia-smi`` free-VRAM checks do
     not double-count this process's own cached async mempool pages.
  3. ``configure_cuda_async_mempool_release_threshold(threshold_bytes=None, device_ordinal=0)``:
     raises ``CU_MEMPOOL_ATTR_RELEASE_THRESHOLD`` from ``0`` to a high-water budget
     under ``cuda_async`` + ``PREALLOCATE=false`` to eliminate ``+2.5-5%`` per-step
     unmap/re-fault storms without overwriting any non-zero threshold.
  4. ``trim_cuda_async_mempool(device_ordinal=0)``: calls ``cuMemPoolTrimTo(pool, 0)``
     immediately before launching external GPU subprocesses, returning idle cached
     mempool pages to the CUDA driver while leaving live JAX arrays intact.

Pure Python standard library + ``ctypes`` only (zero JAX/NumPy/PyTorch imports) so
coordinator and stdlib-only modules (``design_workers.py``, ``mol1_utils.py``) can
import this module safely without touching GPU contexts.
"""
from __future__ import annotations

import ctypes
import math
import os
import sys
from typing import Mapping

CU_DEVICE_ATTRIBUTE_MEMORY_POOLS_SUPPORTED = 115
CU_MEMPOOL_ATTR_RELEASE_THRESHOLD = 4
CU_MEMPOOL_ATTR_RESERVED_MEM_CURRENT = 5
CU_MEMPOOL_ATTR_USED_MEM_CURRENT = 7

CUDA_ASYNC_RELEASE_THRESHOLD_ENV = "FREEBINDCRAFT_CUDA_ASYNC_RELEASE_THRESHOLD"
_XLA_ALLOCATOR_ENV_VARS = (
    "XLA_PYTHON_CLIENT_ALLOCATOR",
    "XLA_CLIENT_ALLOCATOR",
)
_XLA_FRACTION_ENV_VARS = (
    "XLA_PYTHON_CLIENT_MEM_FRACTION",
    "XLA_CLIENT_MEM_FRACTION",
)
_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})


def _resolve_env(env: Mapping[str, str] | None) -> Mapping[str, str]:
    return os.environ if env is None else env


def _env_disabled(name: str, env: Mapping[str, str] | None = None) -> bool:
    environ = _resolve_env(env)
    return str(environ.get(name, "1")).strip().lower() in _FALSE_VALUES


def is_cuda_async_allocator_active(env: Mapping[str, str] | None = None) -> bool:
    """Return True iff XLA's ``cuda_async`` allocator is selected in ``env``."""
    environ = _resolve_env(env)
    for key in _XLA_ALLOCATOR_ENV_VARS:
        raw = str(environ.get(key) or "").strip().lower()
        if raw:
            return raw == "cuda_async"
    return False


def _bind_ctypes_sig(fn, argtypes, restype) -> None:
    try:
        fn.argtypes = argtypes
        fn.restype = restype
    except Exception:
        pass


def _cuda_default_mempool_lib_and_handle(
    device_ordinal: int = 0,
    *,
    env: Mapping[str, str] | None = None,
):
    """Return ``(libcuda, cu_dev, CUmemoryPool)`` under ``cuda_async``, or ``(None, None, None)``."""
    if not is_cuda_async_allocator_active(env=env):
        return None, None, None
    try:
        ordinal = int(device_ordinal)
    except (TypeError, ValueError):
        return None, None, None
    if ordinal < 0:
        return None, None, None

    try:
        lib = ctypes.CDLL("libcuda.so.1")
        _bind_ctypes_sig(lib.cuInit, [ctypes.c_uint], ctypes.c_int)
        _bind_ctypes_sig(lib.cuDeviceGet, [ctypes.POINTER(ctypes.c_int), ctypes.c_int], ctypes.c_int)
        _bind_ctypes_sig(
            lib.cuDeviceGetAttribute,
            [ctypes.POINTER(ctypes.c_int), ctypes.c_int, ctypes.c_int],
            ctypes.c_int,
        )
        _bind_ctypes_sig(
            lib.cuDeviceGetDefaultMemPool,
            [ctypes.POINTER(ctypes.c_void_p), ctypes.c_int],
            ctypes.c_int,
        )
        _bind_ctypes_sig(
            lib.cuMemPoolGetAttribute,
            [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p],
            ctypes.c_int,
        )

        if lib.cuInit(0) != 0:
            return None, None, None
        cu_dev = ctypes.c_int(0)
        if lib.cuDeviceGet(ctypes.byref(cu_dev), ordinal) != 0:
            return None, None, None
        mempool_supported = ctypes.c_int(0)
        if (
            lib.cuDeviceGetAttribute(
                ctypes.byref(mempool_supported),
                CU_DEVICE_ATTRIBUTE_MEMORY_POOLS_SUPPORTED,
                cu_dev,
            )
            != 0
            or not mempool_supported.value
        ):
            return None, None, None
        pool = ctypes.c_void_p()
        if lib.cuDeviceGetDefaultMemPool(ctypes.byref(pool), cu_dev) != 0 or not pool.value:
            return None, None, None
        return lib, cu_dev, pool
    except Exception:
        return None, None, None


def cuda_default_mempool_reserved_bytes(
    device_ordinal: int = 0,
    *,
    env: Mapping[str, str] | None = None,
) -> int:
    """Return bytes currently reserved in the CUDA device's default async mempool (0 if inactive/unavailable)."""
    lib, _cu_dev, pool = _cuda_default_mempool_lib_and_handle(device_ordinal=device_ordinal, env=env)
    if lib is None or pool is None:
        return 0
    try:
        val = ctypes.c_uint64(0)
        if (
            lib.cuMemPoolGetAttribute(
                pool,
                CU_MEMPOOL_ATTR_RESERVED_MEM_CURRENT,
                ctypes.byref(val),
            )
            != 0
        ):
            return 0
        return int(val.value)
    except Exception:
        return 0


def _default_release_threshold_bytes(
    lib,
    cu_dev,
    *,
    env: Mapping[str, str] | None = None,
) -> int:
    """Compute a conservative pure-stdlib high-water release threshold in bytes from device total VRAM."""
    environ = _resolve_env(env)
    total_fn = getattr(lib, "cuDeviceTotalMem_v2", None) or getattr(lib, "cuDeviceTotalMem", None)
    if total_fn is None:
        return 0
    _bind_ctypes_sig(total_fn, [ctypes.POINTER(ctypes.c_size_t), ctypes.c_int], ctypes.c_int)
    total_bytes = ctypes.c_size_t(0)
    try:
        if total_fn(ctypes.byref(total_bytes), cu_dev) != 0 or total_bytes.value <= 0:
            return 0
    except Exception:
        return 0

    frac = 0.75
    explicit_frac = False
    for key in _XLA_FRACTION_ENV_VARS:
        raw = str(environ.get(key) or "").strip()
        if raw:
            try:
                parsed = float(raw)
                if math.isfinite(parsed) and 0.0 < parsed <= 1.0:
                    frac = parsed
                    explicit_frac = True
            except ValueError:
                pass
            break

    budget = float(total_bytes.value) * frac
    if not explicit_frac:
        co_raw = str(
            environ.get("BINDCRAFT_GPU_CO_TENANTS")
            or environ.get("BINDCRAFT_WORKERS_PER_GPU")
            or ""
        ).strip()
        if co_raw.isdigit() and int(co_raw) > 1:
            budget = budget / float(int(co_raw))
    return max(0, int(budget))


def configure_cuda_async_mempool_release_threshold(
    threshold_bytes: int | None = None,
    device_ordinal: int = 0,
    *,
    env: Mapping[str, str] | None = None,
) -> bool:
    """Raise CUDA's default mempool release threshold from 0 to a high-water budget under ``cuda_async``.

    Under ``XLA_PYTHON_CLIENT_ALLOCATOR=cuda_async`` + ``XLA_PYTHON_CLIENT_PREALLOCATE=false``,
    XLA leaves ``CU_MEMPOOL_ATTR_RELEASE_THRESHOLD = 0``, causing constant ``cuMemFreeAsync``
    unmap/re-fault storms (+2.5-5% step latency). Setting a high-water threshold eliminates
    the thrash while preallocating 0 bytes upfront.

    Never overwrites a non-zero release threshold already set by XLA or the operator.
    Returns ``False`` (no-op) when ``cuda_async`` is inactive, disabled via
    ``FREEBINDCRAFT_CUDA_ASYNC_RELEASE_THRESHOLD=0``, or the CUDA driver is unavailable.
    """
    if _env_disabled(CUDA_ASYNC_RELEASE_THRESHOLD_ENV, env=env):
        return False
    lib, cu_dev, pool = _cuda_default_mempool_lib_and_handle(device_ordinal=device_ordinal, env=env)
    if lib is None or pool is None:
        return False

    resolved_bytes: int
    if threshold_bytes is None:
        raw_override = str(_resolve_env(env).get(CUDA_ASYNC_RELEASE_THRESHOLD_ENV) or "").strip()
        if raw_override.isdigit() and int(raw_override) > 1:
            resolved_bytes = int(raw_override)
        else:
            resolved_bytes = _default_release_threshold_bytes(lib, cu_dev, env=env)
    else:
        try:
            resolved_bytes = int(threshold_bytes)
        except (TypeError, ValueError):
            return False

    if resolved_bytes <= 0:
        return False

    try:
        set_fn = getattr(lib, "cuMemPoolSetAttribute", None)
        if set_fn is None:
            return False
        _bind_ctypes_sig(
            set_fn,
            [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p],
            ctypes.c_int,
        )
        current = ctypes.c_uint64(0)
        if (
            lib.cuMemPoolGetAttribute(
                pool,
                CU_MEMPOOL_ATTR_RELEASE_THRESHOLD,
                ctypes.byref(current),
            )
            != 0
        ):
            return False
        if current.value != 0:
            return False
        desired = ctypes.c_uint64(resolved_bytes)
        return (
            set_fn(
                pool,
                CU_MEMPOOL_ATTR_RELEASE_THRESHOLD,
                ctypes.byref(desired),
            )
            == 0
        )
    except Exception:
        return False


def ariax_external_tape_mapped_bytes(device_ordinal: int = 0) -> int:
    """Return total CUDA Driver VMM bytes currently mapped by ``ariax-formers`` external tape.

    Sums ``mapped_bytes`` across both VMM tape slots (``slot=0`` main Evoformer and
    ``slot=1`` extra MSA) on ``device_ordinal``. Strictly checks ``sys.modules`` so it
    NEVER eagerly imports ``ariax_formers`` or triggers trunk registration/compilation.
    Returns ``0`` when ``ariax-formers`` is not loaded, inactive, or unavailable.
    """
    af2_mod = sys.modules.get("ariax_formers.af2")
    trunk_ops = sys.modules.get("ariax_formers.jax.trunk_ops")
    stats_fn = None
    if af2_mod is not None and (
        trunk_ops is not None
        or "external_tape_stats" in getattr(af2_mod, "__dict__", {})
    ):
        stats_fn = getattr(af2_mod, "external_tape_stats", None)
    if not callable(stats_fn) and trunk_ops is not None:
        stats_fn = getattr(trunk_ops, "external_tape_stats", None)
    if not callable(stats_fn):
        return 0
    try:
        dev_ord = max(0, int(device_ordinal))
    except (TypeError, ValueError):
        dev_ord = 0
    total = 0
    for slot in (0, 1):
        try:
            try:
                stats = stats_fn(slot=slot, device_ordinal=dev_ord)
            except TypeError:
                stats = stats_fn(slot=slot)
            if isinstance(stats, Mapping) and stats.get("available", True):
                mapped = int(stats.get("mapped_bytes") or 0)
                if mapped > 0:
                    total += mapped
        except Exception:
            continue
    return total


def release_ariax_external_tape_if_loaded(*, clear_jax_caches: bool = True) -> bool:
    """Release ``ariax-formers`` CUDA VMM external tape pool if already loaded in this process.

    Pure-stdlib check on ``sys.modules`` (never imports JAX or ``ariax_formers`` eagerly).
    Because compiled JAX executables embed the active VMM slot epoch, releasing the tape
    also clears JAX's in-memory compilation cache by default so any subsequent AF2 step
    re-reserves the tape cleanly instead of failing with a VMM out-of-memory error.
    """
    af2_mod = sys.modules.get("ariax_formers.af2")
    trunk_ops = sys.modules.get("ariax_formers.jax.trunk_ops")
    release_fn = None
    if af2_mod is not None and (
        trunk_ops is not None
        or "release_external_tape_pool" in getattr(af2_mod, "__dict__", {})
    ):
        release_fn = getattr(af2_mod, "release_external_tape_pool", None)
    if not callable(release_fn) and trunk_ops is not None:
        release_fn = getattr(trunk_ops, "release_external_tape_pool", None)
    if not callable(release_fn):
        return False
    try:
        release_fn()
        if clear_jax_caches:
            jax_mod = sys.modules.get("jax")
            clear_fn = getattr(jax_mod, "clear_caches", None) if jax_mod is not None else None
            if callable(clear_fn):
                clear_fn()
        return True
    except Exception:
        return False


def trim_cuda_async_mempool(
    device_ordinal: int = 0,
    *,
    min_bytes_to_keep: int = 0,
    env: Mapping[str, str] | None = None,
    release_external_tape: bool = False,
) -> bool:
    """Release idle cached pages from CUDA's default async mempool via ``cuMemPoolTrimTo``.

    Safe to call unconditionally before external GPU subprocess launches (``cf-af3``,
    ``tmol``, ``omm-cuda``): returns ``False`` for the async mempool trim when
    ``cuda_async`` is inactive, and never touches live JAX arrays when active.

    Set ``release_external_tape=True`` only at full-phase teardown boundaries (e.g.
    before launching ``cf-af3`` / Mol-1) where releasing ``ariax-formers``'s VMM tape
    and clearing JAX's in-memory compilation cache is desired. Mid-campaign ``tmol`` and
    ``omm-cuda`` trims must leave ``release_external_tape=False`` so cached AF2 design
    executables keep their mapped VMM tape across trajectories.
    """
    if release_external_tape:
        release_ariax_external_tape_if_loaded(clear_jax_caches=True)
    lib, _cu_dev, pool = _cuda_default_mempool_lib_and_handle(device_ordinal=device_ordinal, env=env)
    if lib is None or pool is None:
        return False
    try:
        trim_fn = getattr(lib, "cuMemPoolTrimTo", None)
        if trim_fn is None:
            return False
        _bind_ctypes_sig(trim_fn, [ctypes.c_void_p, ctypes.c_size_t], ctypes.c_int)
        return trim_fn(pool, ctypes.c_size_t(max(0, int(min_bytes_to_keep)))) == 0
    except Exception:
        return False
