# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Native T-batched AlphaFold2 candidate validation for Apple Silicon Metal.

Wraps ColabDesign validation callables with ``jax.jit(jax.vmap(...))`` so
Wave 1 ``custom_vmap`` native batched FFI kernels (``caps & 0x80``, i.e.
``metaljax 0.11.9+fbc7``+) execute multiple MPNN candidates in parallel while
sharing frozen AF2 weights and static target/template tensors.

Fails closed to ``B=1`` on non-Metal backends, legacy ``fbc5`` plugins
(``caps=0x3f``), subbatched models (``subbatch_size is not None``), OS memory
pressure (``pressure_level >= 2``), or insufficient unified-memory headroom.

Zero heavy top-level imports (pure stdlib at import time).
"""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
import hashlib
import math
import os
import re
import sys
import threading
import time
from typing import Any
import weakref

CAP_NATIVE_BATCHED_FFI = 0x80

ENV_VAL_BATCH_SIZE = "FREEBINDCRAFT_METAL_VAL_BATCH_SIZE"
ENV_VAL_BATCH_KILL = "FREEBINDCRAFT_METAL_VAL_BATCH"
ENV_VAL_BATCH_KILL_GENERIC = "FREEBINDCRAFT_VAL_BATCH"
ENV_VAL_COMPLEX_BATCH = "FREEBINDCRAFT_VAL_COMPLEX_BATCH"
ENV_VAL_MONOMER_BATCH = "FREEBINDCRAFT_VAL_MONOMER_BATCH"

_MAX_EXPLICIT_BATCH_SIZE = 10
_ALLOWED_BATCH_TIERS: tuple[int, ...] = (10, 8, 5, 4, 2, 1)
_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})
_TRUE_VALUES = frozenset({"1", "true", "t", "yes", "y", "on"})
_BYTES_PER_GIB = float(1 << 30)

_CACHE_ATTR = "_fbc_metal_vmap_val_cache"
_REGISTRY_LOCK = threading.RLock()
_CACHED_MODELS: "weakref.WeakSet[Any]" = weakref.WeakSet()

# Per-candidate extra transient activation memory estimate (GiB) in BF16
# forward-only validation (calibrated conservatively to keep 36-48 GiB Macs
# pageout-free across complex and monomer waves).
_EXTRA_GIB_PER_CAND_LE_128 = 0.45
_EXTRA_GIB_PER_CAND_LE_256 = 1.25
_EXTRA_GIB_PER_CAND_LE_512 = 3.50

_MIN_AUTO_TOTAL_RAM_GIB = 24.0
_FULL_AUTO_TOTAL_RAM_GIB = 48.0


def _unwrap_jit(fn: Callable) -> Callable:
    """Unwrap a ``jax.jit`` wrapper without stripping ``value_and_grad`` wrappers."""
    raw = getattr(fn, "_fbc_compile_lock_orig", fn)
    if hasattr(raw, "lower") and hasattr(raw, "__wrapped__"):
        return raw.__wrapped__
    return raw


def _is_env_false(name: str, environ: Mapping[str, str]) -> bool:
    raw = environ.get(name)
    if raw is None or not str(raw).strip():
        return False
    return str(raw).strip().lower() in _FALSE_VALUES


def _is_env_true(name: str, environ: Mapping[str, str]) -> bool:
    raw = environ.get(name)
    if raw is None or not str(raw).strip():
        return False
    return str(raw).strip().lower() in _TRUE_VALUES


_CAP_VALUE_RE = re.compile(r"^([0-9]+(?:\.[0-9]+)?)\s*(gib|gb|g|mib|mb|m|bytes?|b)?$")
_CO_TENANT_ENV_VARS: tuple[str, ...] = (
    "BINDCRAFT_GPU_CO_TENANTS",
    "FREEBINDCRAFT_METAL_WORKER_COUNT",
    "BINDCRAFT_WORKERS_PER_GPU",
    "BINDCRAFT_WORKER_COUNT",
)


def _resolve_co_tenants(co_tenants: int | None, environ: Mapping[str, str]) -> int:
    """Resolve effective co-tenant worker count (default 1)."""
    if co_tenants is not None:
        return max(1, int(co_tenants))
    for env_name in _CO_TENANT_ENV_VARS:
        raw = environ.get(env_name)
        if raw is None or not str(raw).strip():
            continue
        try:
            parsed = int(str(raw).strip())
        except ValueError:
            continue
        if parsed > 0:
            return parsed
    return 1


def _parse_worker_memory_cap_gib(
    raw: str | None,
    *,
    total_ram_gib: float | None,
    co_tenants: int = 1,
) -> float | None:
    """Parse ``BINDCRAFT_WORKER_MEMORY_CAP`` into per-worker GiB.

    Supports ``design_workers.py`` fractions in ``(0, 1]`` (scaled by
    ``total_ram_gib / co_tenants`` when machine RAM is known), explicit unit
    suffixes (``GiB``/``GB``/``G``, ``MiB``/``MB``/``M``, ``B``/``bytes``), and
    unitless numbers (GiB in ``(1, 1024]``, MiB in ``(1024, 1<<20)``, bytes
    ``>= 1<<20``).
    """
    if raw is None:
        return None
    norm = str(raw).strip().lower()
    if not norm:
        return None
    match = _CAP_VALUE_RE.match(norm)
    if not match:
        return None
    value = float(match.group(1))
    unit = match.group(2) or ""
    if not math.isfinite(value) or value <= 0.0:
        return None
    if unit in ("gib", "gb", "g"):
        return value
    if unit in ("mib", "mb", "m"):
        return value / 1024.0
    if unit in ("b", "byte", "bytes"):
        return value / _BYTES_PER_GIB
    if value <= 1.0:
        if total_ram_gib is None or not math.isfinite(float(total_ram_gib)) or float(total_ram_gib) <= 0.0:
            return None
        return (value * float(total_ram_gib)) / float(max(1, int(co_tenants)))
    if value <= 1024.0:
        return value
    if value < float(1 << 20):
        return value / 1024.0
    return value / _BYTES_PER_GIB


def _resolve_worker_memory_cap_gib(
    worker_memory_cap_gib: float | None,
    *,
    memory_cap: float | None = None,
    total_ram_gib: float | None,
    co_tenants: int,
    environ: Mapping[str, str],
) -> float | None:
    """Resolve effective per-worker memory cap in GiB (tightest of ALL explicit/env caps)."""
    caps: list[float] = []
    if worker_memory_cap_gib is not None:
        cap = float(worker_memory_cap_gib)
        if not math.isfinite(cap) or cap <= 0.0:
            return 0.0
        caps.append(cap)
    if memory_cap is not None:
        parsed_arg_cap = _parse_worker_memory_cap_gib(
            str(memory_cap),
            total_ram_gib=total_ram_gib,
            co_tenants=co_tenants,
        )
        if parsed_arg_cap is not None and parsed_arg_cap > 0.0:
            caps.append(parsed_arg_cap)
    parsed_cap = _parse_worker_memory_cap_gib(
        environ.get("BINDCRAFT_WORKER_MEMORY_CAP"),
        total_ram_gib=total_ram_gib,
        co_tenants=co_tenants,
    )
    if parsed_cap is not None and parsed_cap > 0.0:
        caps.append(parsed_cap)
    raw_budget_mb = environ.get("METALJAX_MEM_BUDGET_MB")
    if raw_budget_mb is not None and str(raw_budget_mb).strip():
        try:
            budget_mb = float(str(raw_budget_mb).strip())
        except ValueError:
            budget_mb = 0.0
        if math.isfinite(budget_mb) and budget_mb > 0.0:
            caps.append(budget_mb / 1024.0)
    return min(caps) if caps else None


def _query_process_resident_gib() -> float | None:
    """Return max live process resident bytes (phys footprint vs MLX allocator) in GiB."""
    try:
        mmp = sys.modules.get("functions.metal_memory_policy")
        if mmp is None:
            from . import metal_memory_policy as mmp
    except Exception:
        return None
    candidates: list[int] = []
    fp_fn = getattr(mmp, "query_process_phys_footprint", None)
    if callable(fp_fn):
        try:
            fp = fp_fn()
            if fp is not None and int(fp) >= 0:
                candidates.append(int(fp))
        except Exception:
            pass
    alloc_fn = getattr(mmp, "query_metal_allocator_bytes", None)
    if callable(alloc_fn):
        try:
            alloc = alloc_fn()
            if isinstance(alloc, Mapping):
                reserved = alloc.get("bytes_reserved")
                if reserved is None:
                    active = alloc.get("active_bytes")
                    cache = alloc.get("cache_bytes")
                    if active is not None or cache is not None:
                        reserved = int(active or 0) + int(cache or 0)
                if reserved is not None and int(reserved) >= 0:
                    candidates.append(int(reserved))
        except Exception:
            pass
    if not candidates:
        return None
    return float(max(candidates)) / _BYTES_PER_GIB


def _parse_batch_override(raw: str | None, *, env_name: str) -> int | str | None:
    """Parse ``auto|1|2|4|5|8|10`` (or kill value -> ``1``); ``None`` when unset/empty."""
    if raw is None:
        return None
    norm = str(raw).strip().lower()
    if not norm:
        return None
    if norm == "auto":
        return "auto"
    if norm in _FALSE_VALUES:
        return 1
    try:
        parsed = int(norm)
    except ValueError as exc:
        raise ValueError(
            f"Invalid {env_name}={raw!r}; expected 'auto', '1', '2', '4', '5', '8', or '10'."
        ) from exc
    if parsed < 0:
        raise ValueError(f"Invalid {env_name}={raw!r}; batch size must be non-negative.")
    if parsed <= 1:
        return 1
    return min(_MAX_EXPLICIT_BATCH_SIZE, parsed)


def parse_metal_val_batch_size(
    raw: str | None = None,
    *,
    environ: Mapping[str, str] | None = None,
) -> int | str:
    """Parse ``FREEBINDCRAFT_METAL_VAL_BATCH_SIZE``, returning ``'auto'`` or ``1..10``."""
    env = os.environ if environ is None else environ
    value = env.get(ENV_VAL_BATCH_SIZE) if raw is None else raw
    parsed = _parse_batch_override(value, env_name=ENV_VAL_BATCH_SIZE)
    return "auto" if parsed is None else parsed


def _is_metal_backend() -> bool:
    jax_mod = sys.modules.get("jax")
    if jax_mod is None:
        try:
            import jax as jax_mod
        except Exception:
            return False
    try:
        return str(jax_mod.default_backend()).lower() == "metal"
    except Exception:
        return False


def _has_native_batched_ffi(
    caps: int | None = None,
    *,
    environ: Mapping[str, str] | None = None,
) -> bool:
    """Check ``caps & 0x80`` and ``FREEBINDCRAFT_METAL_NATIVE_BATCHED_FFI`` via ``metal_utils``."""
    env = os.environ if environ is None else environ
    try:
        mu = sys.modules.get("functions.metal_utils")
        if mu is None:
            from . import metal_utils as mu
        fn = getattr(mu, "native_batched_ffi_available", None)
        if callable(fn):
            return bool(fn(caps=caps, environ=env))
    except Exception:
        if caps is None:
            return False
    if caps is None:
        return False
    if _is_env_false("FREEBINDCRAFT_METAL_NATIVE_BATCHED_FFI", env):
        return False
    if not _is_env_true("FREEBINDCRAFT_METAL_NATIVE_BATCHED_FFI", env) and (
        _is_env_false("FREEBINDCRAFT_METAL_FAST_KERNELS", env)
        or _is_env_true("FREEBINDCRAFT_NO_FAST_KERNELS", env)
    ):
        return False
    return bool(int(caps) & CAP_NATIVE_BATCHED_FFI)


def _probe_memory_state(
    *,
    total_ram_gib: float | None,
    available_ram_gib: float | None,
    pressure_level: int | None,
) -> tuple[float | None, float | None, int | None]:
    """Fill missing RAM/pressure values via stdlib ``functions.metal_memory_policy``."""
    if total_ram_gib is not None and available_ram_gib is not None and pressure_level is not None:
        return float(total_ram_gib), float(available_ram_gib), int(pressure_level)
    try:
        mmp = sys.modules.get("functions.metal_memory_policy")
        if mmp is None:
            from . import metal_memory_policy as mmp
        snap = mmp.query_unified_memory()
        if snap is None or int(snap.total_bytes) <= 0:
            return total_ram_gib, available_ram_gib, pressure_level
        eff_total = float(snap.total_bytes) / _BYTES_PER_GIB if total_ram_gib is None else float(total_ram_gib)
        eff_avail = (
            max(0.0, float(int(snap.total_bytes) - int(snap.claimed_bytes))) / _BYTES_PER_GIB
            if available_ram_gib is None
            else float(available_ram_gib)
        )
        eff_pressure = int(snap.pressure_level) if pressure_level is None else int(pressure_level)
        return eff_total, eff_avail, eff_pressure
    except Exception:
        return total_ram_gib, available_ram_gib, pressure_level


def _estimate_extra_gib_per_candidate(total_len: int) -> float:
    n = int(total_len)
    if n <= 128:
        return _EXTRA_GIB_PER_CAND_LE_128
    if n <= 256:
        return _EXTRA_GIB_PER_CAND_LE_256
    if n <= 512:
        return _EXTRA_GIB_PER_CAND_LE_512
    return float("inf")


def _auto_table_batch_size(total_len: int, *, is_monomer: bool) -> int:
    """Calibrated Apple Silicon M5 Max auto batch table."""
    n = int(total_len)
    if n > 512:
        return 1
    if is_monomer:
        if n <= 128:
            return 10
        if n <= 256:
            return 4
        return 2
    return 2


def _cap_for_total_ram(batch_size: int, total_len: int, *, is_monomer: bool, total_ram_gib: float | None) -> int:
    """Keep 36-48 GiB Macs pageout-free under default ``auto`` policy."""
    if batch_size <= 1:
        return 1
    if total_ram_gib is None or total_ram_gib < _MIN_AUTO_TOTAL_RAM_GIB:
        return 1
    if total_ram_gib >= _FULL_AUTO_TOTAL_RAM_GIB:
        return batch_size
    n = int(total_len)
    if is_monomer:
        if n <= 128:
            return min(batch_size, 4)
        if n <= 256:
            return min(batch_size, 2)
        return 1
    return min(batch_size, 2) if n <= 256 else 1


def _cap_for_available_ram(
    requested: int,
    total_len: int,
    *,
    total_ram_gib: float | None,
    available_ram_gib: float | None,
) -> int:
    """Step down batch width when live unified-memory headroom is tight or unknown."""
    if requested <= 1 or available_ram_gib is None:
        return 1
    if not math.isfinite(float(available_ram_gib)):
        return 1
    margin_gib = 12.0 if (total_ram_gib is not None and total_ram_gib >= 64.0) else 8.0
    usable_extra_gib = float(available_ram_gib) - margin_gib
    if usable_extra_gib <= 0.0:
        return 1
    per_extra = _estimate_extra_gib_per_candidate(total_len)
    if per_extra <= 0.0:
        return requested
    if (requested - 1) * per_extra <= usable_extra_gib:
        return requested
    for tier in _ALLOWED_BATCH_TIERS:
        if tier < requested and (tier - 1) * per_extra <= usable_extra_gib:
            return tier
    return 1


def resolve_metal_val_batch_size(
    total_len: int,
    *,
    is_monomer: bool,
    caps: int | None = None,
    total_ram_gib: float | None = None,
    available_ram_gib: float | None = None,
    pressure_level: int | None = None,
    subbatch_size: int | None = None,
    environ: Mapping[str, str] | None = None,
    is_metal: bool | None = None,
    fast_kernels: bool | None = None,
    worker_memory_cap_gib: float | None = None,
    memory_cap: float | None = None,
    co_tenants: int | None = None,
) -> int:
    """Resolve safe static T-batch width ``B`` for Metal AF2 validation (``1`` = serial).

    Policy (calibrated on Apple M5 Max unified-memory measurements):
      - Monomer (``is_monomer=True``): ``B=10`` for ``N<=128``, ``B=4`` for
        ``129..256``, ``B=2`` for ``257..512``, ``B=1`` for ``N>512``.
      - Complex (``is_monomer=False``): ``B=2`` for ``N<=512``, ``B=1`` for ``N>512``.

    Supports ``FREEBINDCRAFT_METAL_VAL_BATCH_SIZE=auto|1|2|4|5|8|10``, kill
    switches ``FREEBINDCRAFT_METAL_VAL_BATCH=0`` / ``FREEBINDCRAFT_VAL_BATCH=0``,
    fast-kernel escape hatches (``fast_kernels=False``,
    ``FREEBINDCRAFT_METAL_FAST_KERNELS=0``, ``FREEBINDCRAFT_NO_FAST_KERNELS=1``),
    per-worker caps (``worker_memory_cap_gib``, ``BINDCRAFT_WORKER_MEMORY_CAP``,
    ``METALJAX_MEM_BUDGET_MB``), and per-role overrides
    ``FREEBINDCRAFT_VAL_COMPLEX_BATCH`` / ``FREEBINDCRAFT_VAL_MONOMER_BATCH``
    (for ``scripts/bench_metal_ab.py``).

    Fails closed to ``1`` when not Metal, ``caps & 0x80 == 0`` (e.g. ``fbc5``
    ``0x3f``), ``subbatch_size is not None``, OS ``pressure_level >= 2``, or
    unified-memory headroom is unknown/insufficient.
    """
    env = os.environ if environ is None else environ
    if int(total_len) < 1:
        return 1

    # Fast-kernels and validation kill switches always win first (env disablement cannot be bypassed).
    if (
        fast_kernels is False
        or _is_env_false("FREEBINDCRAFT_METAL_FAST_KERNELS", env)
        or _is_env_true("FREEBINDCRAFT_NO_FAST_KERNELS", env)
    ):
        return 1
    if _is_env_false(ENV_VAL_BATCH_KILL, env) or _is_env_false(ENV_VAL_BATCH_KILL_GENERIC, env):
        return 1

    role_env = ENV_VAL_MONOMER_BATCH if is_monomer else ENV_VAL_COMPLEX_BATCH
    role_override = _parse_batch_override(env.get(role_env), env_name=role_env)
    global_mode = parse_metal_val_batch_size(environ=env)

    if isinstance(role_override, int):
        explicit_b: int | None = role_override
    elif isinstance(global_mode, int):
        explicit_b = global_mode
    else:
        explicit_b = None

    if explicit_b is not None and explicit_b <= 1:
        return 1

    # Fail-closed safety gates (enforced for both auto and explicit overrides).
    if subbatch_size is not None:
        return 1
    on_metal = _is_metal_backend() if is_metal is None else bool(is_metal)
    if not on_metal:
        return 1
    if not _has_native_batched_ffi(caps=caps, environ=env):
        return 1

    eff_total_gib, eff_avail_gib, eff_pressure = _probe_memory_state(
        total_ram_gib=total_ram_gib,
        available_ram_gib=available_ram_gib,
        pressure_level=pressure_level,
    )
    if eff_pressure is not None and eff_pressure >= 2:
        return 1

    eff_co_tenants = _resolve_co_tenants(co_tenants, env)
    eff_cap_gib = _resolve_worker_memory_cap_gib(
        worker_memory_cap_gib,
        memory_cap=memory_cap,
        total_ram_gib=eff_total_gib,
        co_tenants=eff_co_tenants,
        environ=env,
    )
    if eff_cap_gib is not None:
        if eff_cap_gib <= 0.0:
            return 1
        # Fail closed when live process resident footprint OR system headroom is unknown.
        if eff_avail_gib is None:
            return 1
        resident_gib = _query_process_resident_gib()
        if resident_gib is None:
            return 1
        remaining_worker_gib = max(0.0, eff_cap_gib - resident_gib)
        eff_avail_gib = min(eff_avail_gib, remaining_worker_gib)
        eff_total_gib = eff_cap_gib if eff_total_gib is None else min(eff_total_gib, eff_cap_gib)
    elif eff_co_tenants > 1:
        if available_ram_gib is None:
            return 1
        eff_avail_gib = float(eff_avail_gib) / float(eff_co_tenants) if eff_avail_gib is not None else None
        if eff_total_gib is not None:
            eff_total_gib = float(eff_total_gib) / float(eff_co_tenants)

    if explicit_b is not None:
        return _cap_for_available_ram(
            explicit_b,
            int(total_len),
            total_ram_gib=eff_total_gib,
            available_ram_gib=eff_avail_gib,
        )

    target_b = _auto_table_batch_size(int(total_len), is_monomer=bool(is_monomer))
    if target_b <= 1:
        return 1
    target_b = _cap_for_total_ram(
        target_b,
        int(total_len),
        is_monomer=bool(is_monomer),
        total_ram_gib=eff_total_gib,
    )
    if target_b <= 1:
        return 1
    return _cap_for_available_ram(
        target_b,
        int(total_len),
        total_ram_gib=eff_total_gib,
        available_ram_gib=eff_avail_gib,
    )


def metal_val_batch_override_requested(
    *,
    is_monomer: bool,
    environ: Mapping[str, str] | None = None,
) -> bool:
    """Return True if env explicitly requests disabling/setting validation batching."""
    env = os.environ if environ is None else environ
    if _is_env_false(ENV_VAL_BATCH_KILL, env) or _is_env_false(ENV_VAL_BATCH_KILL_GENERIC, env):
        return True
    role_env = ENV_VAL_MONOMER_BATCH if is_monomer else ENV_VAL_COMPLEX_BATCH
    for key in (role_env, ENV_VAL_BATCH_SIZE):
        raw = env.get(key)
        if raw is not None and str(raw).strip() and str(raw).strip().lower() != "auto":
            return True
    return False


def get_model_subbatch_size(model: Any) -> int | None:
    """Safely read ``global_config.subbatch_size`` from a ColabDesign AF2 model."""
    cfg = getattr(model, "_cfg", None)
    if cfg is None:
        return None
    try:
        model_cfg = cfg["model"] if isinstance(cfg, Mapping) else getattr(cfg, "model", None)
        if model_cfg is None:
            return None
        gc = model_cfg["global_config"] if isinstance(model_cfg, Mapping) else getattr(model_cfg, "global_config", None)
        if gc is None:
            return None
        val = gc["subbatch_size"] if isinstance(gc, Mapping) else getattr(gc, "subbatch_size", None)
        return None if val is None else int(val)
    except Exception:
        return None


def get_model_total_len(model: Any, fallback_len: int | None = None) -> int:
    """Return compiled residue length (padded capacity if padded, else sum(``_lengths``))."""
    pad_cap = getattr(model, "_fbc_padded_capacity", None)
    if pad_cap is not None and int(pad_cap) > 0:
        return int(pad_cap)
    lengths = getattr(model, "_lengths", None)
    if lengths:
        try:
            total = sum(int(x) for x in lengths)
            if total > 0:
                return total
        except (TypeError, ValueError):
            pass
    inputs = getattr(model, "_inputs", None)
    if isinstance(inputs, Mapping) and "residue_index" in inputs:
        try:
            return int(inputs["residue_index"].shape[0])
        except Exception:
            pass
    return int(fallback_len or 0)


def supports_batched_af2_validation(model: Any) -> bool:
    """Return True iff ``model`` supports safe T-batched ``jax.jit(jax.vmap(...))`` validation."""
    if model is None:
        return False
    required = ("_model", "_model_params", "_params", "_inputs", "_args", "opt", "_lengths", "save_pdb")
    if not all(hasattr(model, attr) for attr in required):
        return False
    model_dict = getattr(model, "_model", None)
    if not isinstance(model_dict, Mapping) or not callable(model_dict.get("fn")):
        return False
    args = getattr(model, "_args", None) or {}
    if not isinstance(args, Mapping):
        return False
    if args.get("recycle_mode", "last") != "last":
        return False
    if not bool(args.get("clear_prev", True)):
        return False
    if bool(args.get("debug", False)):
        return False
    if bool(args.get("use_multimer", False)) and bool(args.get("use_dgram", False)):
        return False
    callbacks = getattr(model, "_callbacks", None) or {}
    model_cbs = callbacks.get("model") if isinstance(callbacks, Mapping) else None
    if isinstance(model_cbs, Mapping):
        if model_cbs.get("pre") or model_cbs.get("post"):
            return False
        loss_cbs = model_cbs.get("loss") or ()
        if loss_cbs and not all(bool(getattr(cb, "_fbc_prev_readonly", False)) for cb in loss_cbs):
            return False
    return True


def pad_tail_indices(real_count: int, batch_size: int) -> list[int]:
    """Pad ``range(real_count)`` up to ``batch_size`` by repeating the last index."""
    n = int(real_count)
    b = int(batch_size)
    if n <= 0:
        raise ValueError(f"real_count must be positive, got {real_count!r}")
    if b < n:
        raise ValueError(f"batch_size={b} must be >= real_count={n}")
    return list(range(n)) + ([n - 1] * (b - n))


def get_metal_val_cache(model: Any) -> dict[tuple, Callable]:
    """Return the per-model compiled vmap validation cache dict."""
    cache = model.__dict__.get(_CACHE_ATTR)
    if cache is None:
        cache = {}
        model.__dict__[_CACHE_ATTR] = cache
        with _REGISTRY_LOCK:
            _CACHED_MODELS.add(model)
    return cache


def clear_metal_val_cache(model: Any = None) -> int:
    """Clear compiled batched-validation executables on ``model`` (or all cached models)."""
    cleared = 0
    if model is not None:
        cache = getattr(model, "__dict__", {}).pop(_CACHE_ATTR, None)
        if isinstance(cache, dict):
            for fn in cache.values():
                clear_fn = getattr(fn, "clear_cache", None)
                if callable(clear_fn):
                    try:
                        clear_fn()
                    except Exception:
                        pass
            cleared = len(cache)
            cache.clear()
        return cleared

    with _REGISTRY_LOCK:
        models = list(_CACHED_MODELS)
        _CACHED_MODELS.clear()
    for m in models:
        cleared += clear_metal_val_cache(m)
    return cleared


def encode_binder_sequence_one_hot(
    seq_str: str,
    *,
    cap_seq_len: int,
    num_seq: int = 1,
    alphabet_size: int = 20,
    real_binder_len: int | None = None,
):
    """Encode an uppercase amino-acid sequence into ``(num_seq, cap_seq_len, alphabet_size)`` float32."""
    import numpy as np

    try:
        from colabdesign.af.alphafold.common import residue_constants
        aa_order = residue_constants.restype_order
    except Exception:
        alphabet = "ARNDCQEGHILKMFPSTWYV"
        aa_order = {ch: idx for idx, ch in enumerate(alphabet)}

    limit = int(real_binder_len) if real_binder_len is not None else int(cap_seq_len)
    if len(seq_str) > limit:
        raise ValueError(f"Sequence length {len(seq_str)} exceeds active binder length {limit}")
    out = np.zeros((int(num_seq), int(cap_seq_len), int(alphabet_size)), dtype=np.float32)
    for pos, ch in enumerate(seq_str):
        aa_idx = aa_order.get(ch, -1)
        if 0 <= aa_idx < int(alphabet_size):
            out[:, pos, aa_idx] = 1.0
    return out


def make_candidate_validation_key_gen(seed: int | None, mpnn_design_name: str, role: str):
    """Create a deterministic per-candidate ColabDesign ``Key.get`` matching ``_bind_trajectory_validation_key``."""
    if seed is None:
        return None
    from colabdesign.shared.utils import Key

    digest = hashlib.sha256(f"{int(seed)}:{mpnn_design_name}:{role}".encode("utf-8")).hexdigest()[:8]
    return Key(seed=int(digest, 16) & 0x7FFFFFFF).get


def _extract_validation_outputs(loss, aux):
    """Keep only lightweight validation tensors so XLA DCEs ``(B, N, N, 128)`` ``prev_pair``."""
    kept_losses = {}
    raw_losses = aux.get("losses")
    if isinstance(raw_losses, Mapping):
        for k, v in raw_losses.items():
            kept_losses[k] = v
    out = {
        "loss": loss,
        "losses": kept_losses,
    }
    for key in ("atom_positions", "atom_mask", "residue_index", "aatype", "plddt", "pae", "ptm", "i_ptm"):
        if key in aux:
            out[key] = aux[key]
    return out


def _build_vmapped_validation_fn(
    model: Any,
    *,
    num_recycles: int,
    use_lean_prev: bool,
    is_padded_val: bool,
    use_initial_atom_pos: bool,
) -> Callable:
    """Build ``jax.jit(jax.vmap(...))`` over ColabDesign validation recycle passes."""
    import jax
    import jax.numpy as jnp

    model_dict = model._model
    full_fn = _unwrap_jit(model_dict["fn"])
    raw_prev = model_dict.get("prev_fn") if use_lean_prev else None
    prev_fn = _unwrap_jit(raw_prev) if raw_prev is not None else None
    n_rec = max(0, int(num_recycles))

    def _normalize_prev(next_prev, ref_prev):
        return jax.tree_util.tree_map(
            lambda a, ref: a if a.dtype == ref.dtype else a.astype(ref.dtype),
            next_prev,
            ref_prev,
        )

    mask_padded_prev_fn = None
    if is_padded_val:
        from .af2_padding import mask_padded_prev as mask_padded_prev_fn

    def _single_candidate_predict(params_i, model_params, shared_inputs, init_prev, keys_i):
        prev_carry = mask_padded_prev_fn(init_prev, shared_inputs["seq_mask"]) if mask_padded_prev_fn else init_prev
        if n_rec > 0:
            if use_initial_atom_pos:
                init_atom_pos = shared_inputs.get("initial_atom_pos", prev_carry["prev_pos"])
                if mask_padded_prev_fn is not None:
                    valid_1d = (jnp.asarray(shared_inputs["seq_mask"]) > 0)[:, None, None]
                    init_atom_pos = jnp.where(valid_1d, init_atom_pos, jnp.zeros_like(init_atom_pos))

                def _step_pos(idx, carry):
                    p_cur, pos_cur = carry
                    inp = dict(shared_inputs)
                    inp["prev"] = p_cur
                    inp["initial_atom_pos"] = pos_cur
                    if prev_fn is not None:
                        next_prev = prev_fn(params_i, model_params, inp, keys_i[idx])
                    else:
                        _, aux_step = full_fn(params_i, model_params, inp, keys_i[idx])
                        next_prev = aux_step["prev"]
                    next_prev = _normalize_prev(next_prev, p_cur)
                    if mask_padded_prev_fn is not None:
                        next_prev = mask_padded_prev_fn(next_prev, shared_inputs["seq_mask"])
                    next_pos = next_prev["prev_pos"]
                    if next_pos.dtype != pos_cur.dtype:
                        next_pos = next_pos.astype(pos_cur.dtype)
                    return (next_prev, next_pos)

                prev_carry, final_atom_pos = jax.lax.fori_loop(0, n_rec, _step_pos, (prev_carry, init_atom_pos))
                inp_last = dict(shared_inputs)
                inp_last["prev"] = prev_carry
                inp_last["initial_atom_pos"] = final_atom_pos
            else:
                def _step_prev(idx, p_cur):
                    inp = dict(shared_inputs)
                    inp["prev"] = p_cur
                    if prev_fn is not None:
                        next_prev = prev_fn(params_i, model_params, inp, keys_i[idx])
                    else:
                        _, aux_step = full_fn(params_i, model_params, inp, keys_i[idx])
                        next_prev = aux_step["prev"]
                    next_prev = _normalize_prev(next_prev, p_cur)
                    if mask_padded_prev_fn is not None:
                        next_prev = mask_padded_prev_fn(next_prev, shared_inputs["seq_mask"])
                    return next_prev

                prev_carry = jax.lax.fori_loop(0, n_rec, _step_prev, prev_carry)
                inp_last = dict(shared_inputs)
                inp_last["prev"] = prev_carry
        else:
            inp_last = dict(shared_inputs)
            inp_last["prev"] = prev_carry
            if use_initial_atom_pos:
                init_atom_pos = shared_inputs.get("initial_atom_pos", prev_carry["prev_pos"])
                if mask_padded_prev_fn is not None:
                    valid_1d = (jnp.asarray(shared_inputs["seq_mask"]) > 0)[:, None, None]
                    init_atom_pos = jnp.where(valid_1d, init_atom_pos, jnp.zeros_like(init_atom_pos))
                inp_last["initial_atom_pos"] = init_atom_pos

        loss, aux = full_fn(params_i, model_params, inp_last, keys_i[n_rec])
        return _extract_validation_outputs(loss, aux)

    from . import ariax_formers_bridge

    runner = model._model.get("runner") if isinstance(getattr(model, "_model", None), dict) else None
    eff_cfg = getattr(runner, "config", None) if runner is not None else None
    return ariax_formers_bridge.wrap_af2_vmapped_callable(
        _single_candidate_predict,
        cfg=eff_cfg,
        in_axes=(0, None, None, None, 0),
        stopped_recycle=True,
        jax_mod=jax,
    )


def _prepare_predict_opt(model: Any, *, is_padded_val: bool) -> dict[str, Any]:
    """Build prediction ``opt`` dict matching ``colabdesign._af_design.predict`` defaults."""
    import copy

    opt = copy.deepcopy(model.opt)
    opt["hard"] = True
    opt["soft"] = False
    opt["temp"] = 1
    opt["dropout"] = False
    opt["pssm_hard"] = True
    if is_padded_val:
        from .af2_padding import normalize_design_opt_scalars

        normalize_design_opt_scalars(opt)
    return opt


def _build_initial_prev(model: Any, dev: Any):
    """Build zero/template-initialized ``prev`` matching ColabDesign ``_recycle``."""
    try:
        from . import colabdesign_utils as cdu
        if hasattr(cdu, "_build_initial_recycle_state"):
            return cdu._build_initial_recycle_state(model, dev)
    except Exception:
        pass
    import jax
    import jax.numpy as jnp

    a = model._args
    L = int(model._inputs["residue_index"].shape[0])
    prev = {
        "prev_msa_first_row": jax.device_put(jnp.zeros((L, 256), dtype=jnp.float32), dev),
        "prev_pair": jax.device_put(jnp.zeros((L, L, 128), dtype=jnp.float32), dev),
        "prev_pos": jax.device_put(jnp.zeros((L, 37, 3), dtype=jnp.float32), dev),
    }
    if a.get("use_dgram", False):
        prev["prev_dgram"] = jax.device_put(jnp.zeros((L, L, 64), dtype=jnp.float32), dev)
    batch = model._inputs.get("batch")
    if a.get("use_initial_guess") and isinstance(batch, Mapping) and "all_atom_positions" in batch:
        prev["prev_pos"] = jax.device_put(jnp.asarray(batch["all_atom_positions"], dtype=jnp.float32), dev)
    init_atom_pos = None
    if a.get("use_initial_atom_pos"):
        if isinstance(batch, Mapping) and "all_atom_positions" in batch:
            init_atom_pos = jax.device_put(jnp.asarray(batch["all_atom_positions"], dtype=jnp.float32), dev)
        else:
            init_atom_pos = prev["prev_pos"]
    return prev, init_atom_pos


def _slice_and_crop_candidate_aux(
    raw_aux_host: Mapping[str, Any],
    idx: int,
    *,
    is_padded_val: bool,
    real_total: int | None,
    real_binder_len: int | None,
) -> dict[str, Any]:
    """Extract candidate ``idx`` from materialized batched outputs and crop padding."""
    import numpy as np

    aux_i: dict[str, Any] = {}
    for key in ("atom_positions", "atom_mask", "residue_index", "aatype", "plddt", "pae", "ptm", "i_ptm", "loss"):
        if key in raw_aux_host:
            aux_i[key] = np.asarray(raw_aux_host[key][idx])
    if is_padded_val and real_total is not None:
        from .af2_padding import crop_validation_aux

        aux_i = crop_validation_aux(
            aux_i,
            real_total=int(real_total),
            real_binder_len=int(real_binder_len) if real_binder_len is not None else int(real_total),
        )
    return aux_i


def _build_log_from_scalar_slot(raw_scalars_host: Mapping[str, Any], idx: int) -> dict[str, float]:
    """Build exact ColabDesign ``aux['log']`` floats for candidate ``idx``."""
    losses_host = raw_scalars_host.get("losses") or {}
    log: dict[str, float] = {}
    for k, v in losses_host.items():
        log[k] = float(v[idx])
    if "plddt" in log:
        log["plddt"] = float(1.0 - log["plddt"])
    if "ptm" in raw_scalars_host:
        log["ptm"] = float(raw_scalars_host["ptm"][idx])
    if "i_ptm" in raw_scalars_host:
        log["i_ptm"] = float(raw_scalars_host["i_ptm"][idx])
    if "loss" in raw_scalars_host:
        log["loss"] = float(raw_scalars_host["loss"][idx])
    return log


def save_validation_pdb(model: Any, pdb_path: str, aux_i: Mapping[str, Any]) -> None:
    """Write a cropped single-candidate validation PDB without mutating ``model._tmp``."""
    import numpy as np

    all_view = {
        key: np.expand_dims(np.asarray(aux_i[key]), axis=0)
        for key in ("aatype", "residue_index", "atom_positions", "atom_mask", "plddt")
        if key in aux_i
    }
    wrapped = {"all": all_view}
    try:
        model.save_pdb(pdb_path, aux=wrapped)
    except TypeError:
        had_aux = hasattr(model, "aux")
        old_aux = getattr(model, "aux", None)
        model.aux = dict(aux_i, all=all_view)
        try:
            model.save_pdb(pdb_path)
        finally:
            if had_aux:
                model.aux = old_aux
            elif hasattr(model, "aux"):
                delattr(model, "aux")


def run_batched_validation_model(
    model: Any,
    sequences: Sequence[str],
    *,
    model_num: int,
    num_recycles: int,
    keys_per_candidate: Sequence[Any],
    batch_size: int,
    want_arrays_fn: Callable[[int, dict[str, float]], bool] | None = None,
    on_candidate: Callable[[int, dict[str, float], dict[str, Any] | None], None] | None = None,
    telemetry: Any = None,
    telemetry_sub_key: str | None = None,
    telemetry_iter0_key: str | None = None,
) -> list[tuple[dict[str, float], dict[str, Any] | None]]:
    """Run static-shape T-batched validation for ``sequences`` at ``model_num``.

    Tail chunks with ``len(chunk) < batch_size`` are padded with the last real
    candidate so XLA/MLX compiles ONLY ONE executable per
    ``(N, B, recycles, model_type)`` tuple and strictly slices outputs back to
    ``[:len(chunk)]``.

    When ``want_arrays_fn(idx, log_i)`` is supplied, only scalar metrics are
    transferred from device first; heavy arrays (``atom_positions``, ``pae``,
    etc.) are copied to host only if at least one candidate in the chunk needs
    them (so rejected complex candidates skip unnecessary array copies/PDB I/O).
    """
    import contextlib
    import jax
    import jax.numpy as jnp
    import numpy as np

    n_items = len(sequences)
    if n_items == 0:
        return []
    if len(keys_per_candidate) != n_items:
        raise ValueError(f"Expected {n_items} key arrays, got {len(keys_per_candidate)}")
    b_width = int(batch_size)
    if b_width < 1:
        raise ValueError(f"batch_size must be >= 1, got {batch_size!r}")

    a = model._args
    is_padded_val = bool(getattr(model, "_fbc_padded_validation", False))
    use_multimer = bool(a.get("use_multimer", False))
    use_initial_atom_pos = bool(a.get("use_initial_atom_pos", False))
    total_len = get_model_total_len(model)
    cap_seq_len = int(
        getattr(model, "_fbc_cap_seq_len", None)
        or (model._params["seq"].shape[1] if "seq" in model._params else len(sequences[0]))
    )
    real_total = int(getattr(model, "_fbc_real_total_len", total_len)) if is_padded_val else None
    real_binder_len = (
        int(getattr(model, "_fbc_real_binder_len", None))
        if (is_padded_val and getattr(model, "_fbc_real_binder_len", None) is not None)
        else None
    )
    num_seq = int(getattr(model, "_num", 1) or (model._params["seq"].shape[0] if "seq" in model._params else 1))
    alpha = int(a.get("alphabet_size", 20))
    model_type = f"{getattr(model, 'protocol', 'unknown')}:{'multimer' if use_multimer else 'monomer'}"

    dev = jax.devices()[0]
    init_prev, init_atom_pos = _build_initial_prev(model, dev)
    opt_pred = _prepare_predict_opt(model, is_padded_val=is_padded_val)
    shared_raw = {k: v for k, v in model._inputs.items() if k != "prev"}
    shared_raw["opt"] = opt_pred
    # Match ColabDesign predict(): zero bias buffer at static seq shape.
    if "bias" in shared_raw:
        shared_raw["bias"] = np.zeros((cap_seq_len, alpha), dtype=np.float32)
    if use_initial_atom_pos and init_atom_pos is not None:
        shared_raw["initial_atom_pos"] = init_atom_pos

    cdu = sys.modules.get("functions.colabdesign_utils")
    is_static_empty = False
    extra_msa_ctx: Any = contextlib.nullcontext()
    try:
        from .af2_loss_patches import prepare_static_empty_extra_msa_call

        if cdu is not None:
            shared_inputs, is_static_empty, extra_msa_ctx = prepare_static_empty_extra_msa_call(
                cdu, model, shared_raw
            )
        else:
            shared_inputs = shared_raw
    except Exception:
        shared_inputs = shared_raw

    static_no_dropout = False
    dropout_ctx: Any = contextlib.nullcontext()
    try:
        from . import af2_graph_patches, val_scan

        static_no_dropout = bool(val_scan.resolve_validation_static_no_dropout(model, shared_inputs))
        if static_no_dropout:
            shared_inputs = dict(shared_inputs)
            shared_inputs["_fbc_static_dropout_off"] = None
            dropout_ctx = af2_graph_patches.static_dropout_off_context(True)
    except Exception:
        static_no_dropout = False

    raw_full = _unwrap_jit(model._model["fn"])
    raw_prev_entry = model._model.get("prev_fn")
    use_lean_prev = bool(
        raw_prev_entry is not None
        and int(num_recycles) > 0
        and not (use_multimer and bool(a.get("use_dgram", False)))
        and not bool(a.get("debug", False))
    )
    raw_prev = _unwrap_jit(raw_prev_entry) if use_lean_prev else None
    model_params = model._model_params[model_num]

    # Build base template params dict (replacing only "seq" along batch axis 0).
    base_params = {k: v for k, v in model._params.items() if k != "seq"}
    cache_key = (
        total_len,
        b_width,
        int(num_recycles),
        model_type,
        bool(is_padded_val),
        bool(use_initial_atom_pos),
        bool(is_static_empty),
        bool(static_no_dropout),
        bool(use_lean_prev),
        bool(a.get("use_templates", False)),
        id(raw_full),
        id(raw_prev),
    )

    had_shuffle = "shuffle_first" in a
    saved_shuffle = a.get("shuffle_first")
    try:
        if isinstance(a, dict):
            a["shuffle_first"] = False
        cache = get_metal_val_cache(model)
        vmapped_fn = cache.get(cache_key)
        if vmapped_fn is None:
            vmapped_fn = _build_vmapped_validation_fn(
                model,
                num_recycles=int(num_recycles),
                use_lean_prev=use_lean_prev,
                is_padded_val=is_padded_val,
                use_initial_atom_pos=use_initial_atom_pos,
            )
            cache[cache_key] = vmapped_fn

        results: list[tuple[dict[str, float], dict[str, Any] | None]] = []
        encoded_seqs = [
            encode_binder_sequence_one_hot(
                seq_s,
                cap_seq_len=cap_seq_len,
                num_seq=num_seq,
                alphabet_size=alpha,
                real_binder_len=real_binder_len,
            )
            for seq_s in sequences
        ]
        # Pre-broadcast non-seq param leaves across batch width B (supports nested pytrees).
        other_params_batched = jax.tree_util.tree_map(
            lambda v: jnp.broadcast_to(jnp.expand_dims(jnp.asarray(v), 0), (b_width,) + jnp.asarray(v).shape),
            base_params,
        )

        with extra_msa_ctx, dropout_ctx:
            for start in range(0, n_items, b_width):
                chunk_indices = list(range(start, min(n_items, start + b_width)))
                real_count = len(chunk_indices)
                rel_pad = pad_tail_indices(real_count, b_width)
                padded_abs = [chunk_indices[r] for r in rel_pad]

                seq_batch = jax.device_put(
                    jnp.asarray(np.stack([encoded_seqs[i] for i in padded_abs], axis=0), dtype=jnp.float32),
                    dev,
                )
                params_batch = dict(other_params_batched)
                params_batch["seq"] = seq_batch
                _norm_keys = []
                for i in padded_abs:
                    _ki = jnp.asarray(keys_per_candidate[i])
                    if (
                        (jax.dtypes.issubdtype(_ki.dtype, jax.dtypes.prng_key) and _ki.ndim == 0)
                        or (not jax.dtypes.issubdtype(_ki.dtype, jax.dtypes.prng_key) and _ki.ndim == 1)
                    ):
                        _ki = jax.random.split(_ki, int(num_recycles) + 1)
                    _norm_keys.append(_ki)
                keys_batch = jax.device_put(
                    jnp.stack(_norm_keys, axis=0),
                    dev,
                )

                t0 = time.monotonic()
                b_out = vmapped_fn(params_batch, model_params, shared_inputs, init_prev, keys_batch)
                # Fetch lightweight scalars first with ONE device sync.
                scalar_tree = {
                    k: b_out[k]
                    for k in ("losses", "ptm", "i_ptm", "loss")
                    if k in b_out
                }
                scalars_host = jax.device_get(scalar_tree)
                elapsed_s = time.monotonic() - t0
                if telemetry is not None and telemetry_sub_key:
                    per_cand_s = elapsed_s / float(real_count)
                    telemetry.add_sub(telemetry_sub_key, elapsed_s)
                    if telemetry_iter0_key and telemetry.step_stats.get(telemetry_iter0_key) is None:
                        telemetry.step_stats[telemetry_iter0_key] = round(per_cand_s, 6)

                logs_chunk = [_build_log_from_scalar_slot(scalars_host, local_i) for local_i in range(real_count)]
                need_flags = [
                    True if want_arrays_fn is None else bool(want_arrays_fn(chunk_indices[local_i], logs_chunk[local_i]))
                    for local_i in range(real_count)
                ]
                arrays_host: dict[str, Any] | None = None
                if any(need_flags):
                    arr_tree = {
                        k: b_out[k][:real_count]
                        for k in ("atom_positions", "atom_mask", "residue_index", "aatype", "plddt", "pae", "ptm", "i_ptm", "loss")
                        if k in b_out
                    }
                    arrays_host = jax.device_get(arr_tree)

                for local_i in range(real_count):
                    abs_i = chunk_indices[local_i]
                    log_i = logs_chunk[local_i]
                    aux_i = (
                        _slice_and_crop_candidate_aux(
                            arrays_host,
                            local_i,
                            is_padded_val=is_padded_val,
                            real_total=real_total,
                            real_binder_len=real_binder_len,
                        )
                        if (need_flags[local_i] and arrays_host is not None)
                        else None
                    )
                    results.append((log_i, aux_i))
                    if on_candidate is not None:
                        on_candidate(abs_i, log_i, aux_i)
        return results
    finally:
        if isinstance(a, dict):
            if had_shuffle:
                a["shuffle_first"] = saved_shuffle
            else:
                a.pop("shuffle_first", None)


__all__ = [
    "CAP_NATIVE_BATCHED_FFI",
    "ENV_VAL_BATCH_KILL",
    "ENV_VAL_BATCH_KILL_GENERIC",
    "ENV_VAL_BATCH_SIZE",
    "ENV_VAL_COMPLEX_BATCH",
    "ENV_VAL_MONOMER_BATCH",
    "clear_metal_val_cache",
    "encode_binder_sequence_one_hot",
    "get_metal_val_cache",
    "get_model_subbatch_size",
    "get_model_total_len",
    "make_candidate_validation_key_gen",
    "metal_val_batch_override_requested",
    "pad_tail_indices",
    "parse_metal_val_batch_size",
    "resolve_metal_val_batch_size",
    "run_batched_validation_model",
    "save_validation_pdb",
    "supports_batched_af2_validation",
]
