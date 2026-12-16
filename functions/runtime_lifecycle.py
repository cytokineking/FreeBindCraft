# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Lane A1 runtime residency, scoped buffer release, compile locking, and background precompilation.

Zero heavy top-level imports: ColabDesign and JAX symbols are resolved lazily
and dynamically via ``colabdesign_utils`` so ``patch.object(colabdesign_utils, ...)``
and shared mutable state (``_SHARED_AF_PARAMS``, ``_MPNN_MODEL_CACHE``,
``_SHARED_OPT_CACHE``) preserve exact identity.
"""
from __future__ import annotations

import collections
import concurrent.futures
import contextlib
import contextvars
import ctypes
import gc
import hashlib
import inspect
import io
import itertools
import json
import os
import platform
import random
import re
import stat
import subprocess
import sys
import tempfile
import threading
import time
from typing import Callable, Mapping, Sequence
import warnings
import weakref

try:
    import fcntl
except ImportError:  # pragma: no cover - non-POSIX fallback
    fcntl = None

_TRUE_ENV_VALUES = frozenset({"1", "true", "t", "yes", "y", "on"})
_FALSE_ENV_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})

DEFAULT_COMPILE_LOCK_TIMEOUT_S = 600.0
DEFAULT_COMPILE_LOCK_POLL_S = 0.05

# Verified JAX minor-version window for private jax._src.util.clear_all_caches()
# keeping C++ PjitFunctionCache hot without retracing executed functions.
_MIN_VERIFIED_STAGING_PRUNE_JAX = (0, 4)
_MAX_VERIFIED_STAGING_PRUNE_JAX = (0, 13)  # exclusive upper bound

_PROCESS_COMPILE_LOCKS_GUARD = threading.Lock()
_PROCESS_COMPILE_LOCKS: dict[str, threading.Lock] = {}
_HELD_COMPILE_LOCKS_TLS = threading.local()

_CACHE_OBSERVER_LOCK = threading.Lock()
_CACHE_OBSERVER_INSTALLED = False
_CACHE_OBSERVER_TLS = threading.local()

_STAGING_OP_LOCK = threading.Lock()
_STAGING_OP_COND = threading.Condition(_STAGING_OP_LOCK)
_BG_TRACE_ACTIVE = 0
_STAGING_CLEAR_ACTIVE = False
_SHARED_AF_PARAMS_LOCK = threading.RLock()
_STOCK_AF_GET_MODEL_HAIKU_PARAMS = None
_LIBC_MALLOC_TRIM = None
_LIBC_MALLOC_TRIM_PROBED = False


def _env_is_true(name: str, env: Mapping[str, str] | None = None) -> bool:
    environ = os.environ if env is None else env
    raw = str(environ.get(name, "")).strip().lower()
    return raw in _TRUE_ENV_VALUES


def _env_is_false(name: str, env: Mapping[str, str] | None = None) -> bool:
    environ = os.environ if env is None else env
    raw = str(environ.get(name, "")).strip().lower()
    return raw in _FALSE_ENV_VALUES


def _resolve_cdu(cdu_mod, *, require: bool = True):
    if cdu_mod is not None:
        return cdu_mod
    loaded = sys.modules.get("functions.colabdesign_utils")
    if loaded is not None or not require:
        return loaded
    from . import colabdesign_utils
    return colabdesign_utils


def _release_model_state_fallback(model, *, reset_tmp_schema: bool = False) -> None:
    if model is None:
        return
    if hasattr(model, "_tmp") and isinstance(model._tmp, dict):
        if "save" in model._tmp:
            model.opt, model._args, model._params, model._inputs = model._tmp.pop("save")
        model._tmp.clear()
        if reset_tmp_schema:
            model._tmp.update({
                "traj": {"seq": [], "xyz": [], "plddt": [], "pae": []},
                "log": [],
                "best": {},
            })
    if hasattr(model, "aux"):
        try:
            delattr(model, "aux")
        except AttributeError:
            pass
    if hasattr(model, "_inputs") and isinstance(model._inputs, dict):
        model._inputs.pop("prev", None)


def parse_explicit_lru_slots_env(env: Mapping[str, str] | None = None) -> int | None:
    """Return an explicit positive LRU slot override from environment, or ``None``.

    Precedence: ``BINDCRAFT_RUNTIME_LRU_SLOTS`` then ``FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS``.
    """
    environ = os.environ if env is None else env
    for key in ("BINDCRAFT_RUNTIME_LRU_SLOTS", "FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS"):
        raw = environ.get(key)
        if raw is not None and str(raw).strip() != "":
            try:
                val = int(str(raw).strip())
                if val >= 1:
                    return val
            except ValueError:
                return None
    return None


def runtime_role_slots(default: int, *, env: Mapping[str, str] | None = None) -> tuple[int, int, int]:
    """Apply positive design, complex and monomer overrides to the shared limit."""
    environ = os.environ if env is None else env

    def slots(role):
        try:
            value = int(environ.get(f"BINDCRAFT_{role}_LRU_SLOTS", ""))
        except (TypeError, ValueError):
            return default
        return value if value >= 1 else default

    return slots("DESIGN"), slots("COMPLEX"), slots("MONOMER")


def resolve_effective_runtime_role_slots(
    *,
    memory_cap: float | str | None = None,
    vram_gib: float | None = None,
    target_len: int | None = None,
    length_range: tuple[int, int] | list[int] | None = None,
    max_total_len: int | None = None,
    starting_pdb: str | None = None,
    chain: str | None = None,
    backend: str | None = None,
    env: Mapping[str, str] | None = None,
    cdu_mod=None,
) -> tuple[int, int, int]:
    """Authoritative shared effective ``(design, complex, monomer)`` role-slot planner.

    Used identically by live foreground design (`bindcraft.py`), offline XLA warmup
    (`warmup_campaign_shapes`), background compile, and memory admission so the
    ``<42 GiB`` 1-slot expanded-tier restriction and memory-cap sizing never diverge.
    """
    from . import contracts

    eff_backend = backend
    if eff_backend is None:
        cdu = _resolve_cdu(cdu_mod, require=False)
        jax_mod = getattr(cdu, "jax", None) if cdu is not None else sys.modules.get("jax")
        if jax_mod is not None:
            try:
                eff_backend = str(jax_mod.default_backend()).lower()
            except Exception:
                eff_backend = None
        if eff_backend is None:
            eff_backend = "metal" if sys.platform == "darwin" else "cuda"

    if vram_gib is not None:
        eff_vram = float(vram_gib)
    else:
        eff_vram = probe_gpu_vram_gib(cdu_mod=cdu_mod, env=env, memory_cap=memory_cap)
        if eff_vram <= 0.0 and str(eff_backend).lower() in ("gpu", "cuda"):
            try:
                from . import cuda_utils as _cu

                eff_vram = float(_cu._effective_gpu_vram_gib())
            except Exception:
                eff_vram = 0.0

    base_slots = recommended_runtime_lru_slots(
        vram_gib=eff_vram if eff_vram > 0.0 else vram_gib,
        env=env,
        cdu_mod=cdu_mod,
        memory_cap=memory_cap,
    )
    design_slots, complex_slots, binder_slots = runtime_role_slots(base_slots, env=env)

    resolved_max_total = int(max_total_len) if max_total_len is not None else None
    if resolved_max_total is None and length_range is not None:
        from . import af2_padding

        norm_lr = af2_padding.normalize_length_range(length_range)
        t_len = int(target_len) if target_len is not None else None
        if t_len is None and starting_pdb and chain:
            t_len = af2_padding.count_target_residues(starting_pdb, chain)
        if norm_lr is not None and t_len is not None and t_len > 0:
            resolved_max_total = int(t_len) + int(norm_lr[1])

    design_slots = contracts.effective_design_lru_slots(
        design_slots,
        effective_vram_gib=eff_vram if eff_vram > 0.0 else None,
        max_total_len=resolved_max_total,
        backend=eff_backend,
    )
    return design_slots, complex_slots, binder_slots


def _parse_fraction_candidates(values: Sequence[object]) -> float | None:
    valid_fracs: list[float] = []
    for raw in values:
        if raw is None:
            continue
        text = str(raw).strip().lower()
        if not text or text == "auto":
            continue
        try:
            frac = float(text)
            if 0.0 < frac <= 1.0:
                valid_fracs.append(frac)
        except ValueError:
            continue
    return min(valid_fracs) if valid_fracs else None


def _parse_xla_worker_fraction(*, env: Mapping[str, str] | None = None) -> float | None:
    """Return per-worker XLA memory fraction (already divided across co-tenants), or ``None``."""
    environ = os.environ if env is None else env
    return _parse_fraction_candidates(
        (environ.get("XLA_PYTHON_CLIENT_MEM_FRACTION"), environ.get("XLA_CLIENT_MEM_FRACTION"))
    )


def _parse_card_memory_cap_fraction(
    *,
    memory_cap: float | str | None = None,
    env: Mapping[str, str] | None = None,
) -> float | None:
    """Return total-card occupancy cap fraction in (0, 1], or ``None`` if unset/auto."""
    environ = os.environ if env is None else env
    return _parse_fraction_candidates((memory_cap, environ.get("BINDCRAFT_GPU_MEMORY_CAP")))


def probe_gpu_vram_gib(
    *,
    cdu_mod=None,
    env: Mapping[str, str] | None = None,
    memory_cap: float | str | None = None,
) -> float:
    """Best-effort probe of effective per-worker GPU VRAM budget in GiB (0.0 if unknown).

    Never raises and never imports JAX eagerly if ``cdu_mod`` is not already loaded.
    Distinguishes per-worker XLA allocator fractions (``XLA_PYTHON_CLIENT_MEM_FRACTION`` /
    JAX ``bytes_limit``, already sized for one worker — never divided by ``co_tenants`` a
    second time) from card-level occupancy caps (``memory_cap`` / ``BINDCRAFT_GPU_MEMORY_CAP``,
    divided across same-card ``co_tenants``).
    """
    environ = os.environ if env is None else env
    smi_total_gib = 0.0

    # 1. Query nvidia-smi for physical card memory, then compute per-worker effective share.
    cmd = ["nvidia-smi", "--query-gpu=memory.total", "--format=csv,noheader,nounits"]
    cvd = str(environ.get("CUDA_VISIBLE_DEVICES", "")).strip()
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
            smi_total_gib = float(out.splitlines()[0].strip()) / 1024.0
    except Exception:
        smi_total_gib = 0.0

    smi_gib = 0.0
    if smi_total_gib > 0.0:
        co_raw = (
            str(environ.get("BINDCRAFT_GPU_CO_TENANTS", "")).strip()
            or str(environ.get("BINDCRAFT_WORKERS_PER_GPU", "")).strip()
        )
        co_tenants = int(co_raw) if (co_raw.isdigit() and int(co_raw) > 1) else 1
        xla_worker_frac = _parse_xla_worker_fraction(env=environ)
        card_cap_frac = _parse_card_memory_cap_fraction(memory_cap=memory_cap, env=environ)

        smi_candidates: list[float] = []
        if xla_worker_frac is not None:
            # Already a per-worker fraction of physical card memory; do NOT divide by co_tenants.
            smi_candidates.append(smi_total_gib * xla_worker_frac)
        if card_cap_frac is not None:
            # Card-level total occupancy cap; divide across co-tenants on the same card.
            smi_candidates.append((smi_total_gib * card_cap_frac) / float(co_tenants))
        if not smi_candidates:
            smi_candidates.append(smi_total_gib / float(co_tenants))
        smi_gib = min(smi_candidates)

    # 2. Check active JAX device allocator bytes_limit directly (already exact per-worker limit).
    jax_limit_gib = 0.0
    try:
        if cdu_mod is not None and hasattr(cdu_mod, "jax"):
            jax_mod = cdu_mod.jax
        else:
            jax_mod = sys.modules.get("jax")
        if jax_mod is not None:
            stats = jax_mod.devices()[0].memory_stats() or {}
            b_lim = stats.get("bytes_limit")
            if b_lim and int(b_lim) > 0:
                jax_limit_gib = float(b_lim) / float(1024 ** 3)
    except Exception:
        jax_limit_gib = 0.0

    if smi_gib > 0.0 and jax_limit_gib > 0.0:
        return min(smi_gib, jax_limit_gib)
    if jax_limit_gib > 0.0:
        return jax_limit_gib
    return smi_gib


def recommended_runtime_lru_slots(
    vram_gib: float | None = None,
    *,
    env: Mapping[str, str] | None = None,
    cdu_mod=None,
    memory_cap: float | str | None = None,
) -> int:
    """Return bounded LRU slot count for cached AF2 design/validation runtimes.

    Policy:
      - Explicit ``BINDCRAFT_RUNTIME_LRU_SLOTS`` (or legacy ``FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS``)
        always wins when valid (>= 1).
      - ``>= 44.0 GiB`` effective GPU VRAM (covers physical 48 GB L40/A40/A6000/6000 Ada
        cards reporting 44.99–47.99 GiB as well as 80–141 GiB cards) -> ``3`` slots.
      - ``< 44.0 GiB`` (or unknown VRAM) -> ``2`` slots.
    """
    explicit = parse_explicit_lru_slots_env(env=env)
    if explicit is not None:
        return explicit
    effective_vram = (
        probe_gpu_vram_gib(cdu_mod=cdu_mod, env=env, memory_cap=memory_cap)
        if vram_gib is None
        else float(vram_gib)
    )
    if effective_vram >= 44.0:
        return 3
    return 2


def should_hard_reset_on_pressure(
    cdu_mod=None,
    *,
    threshold: float | None = None,
    env: Mapping[str, str] | None = None,
) -> bool:
    """Return True only when device allocator occupancy indicates genuine memory pressure."""
    environ = os.environ if env is None else env
    if threshold is None:
        raw = str(environ.get("BINDCRAFT_HARD_RESET_VRAM_FRACTION", "")).strip()
        if raw:
            try:
                threshold = float(raw)
            except ValueError:
                threshold = 0.92
        else:
            threshold = 0.92
    if not (0.0 < threshold <= 1.0):
        return False
    try:
        cdu = _resolve_cdu(cdu_mod)
        stats = cdu.jax.devices()[0].memory_stats() or {}
        in_use = int(stats.get("bytes_in_use", 0) or 0)
        limit = int(stats.get("bytes_limit", 0) or 0)
        if limit > 0 and (in_use / float(limit)) >= threshold:
            return True
    except Exception:
        return False
    return False


def _trim_process_heap() -> None:
    """Return freed glibc heap arena pages to the OS on Linux (no-op elsewhere)."""
    global _LIBC_MALLOC_TRIM, _LIBC_MALLOC_TRIM_PROBED
    if not sys.platform.startswith("linux"):
        return
    if not _LIBC_MALLOC_TRIM_PROBED:
        _LIBC_MALLOC_TRIM_PROBED = True
        try:
            libc = ctypes.CDLL("libc.so.6")
            fn = getattr(libc, "malloc_trim", None)
            if fn is not None:
                fn.argtypes = [ctypes.c_size_t]
                fn.restype = ctypes.c_int
                _LIBC_MALLOC_TRIM = fn
        except Exception:
            _LIBC_MALLOC_TRIM = None
    if _LIBC_MALLOC_TRIM is not None:
        try:
            _LIBC_MALLOC_TRIM(0)
        except Exception:
            pass


@contextlib.contextmanager
def _bg_trace_guard():
    """Mutually exclude background JAX tracing/prep against staging-cache clearing."""
    global _BG_TRACE_ACTIVE
    with _STAGING_OP_COND:
        while _STAGING_CLEAR_ACTIVE:
            _STAGING_OP_COND.wait()
        _BG_TRACE_ACTIVE += 1
    try:
        yield
    finally:
        with _STAGING_OP_COND:
            _BG_TRACE_ACTIVE = max(0, _BG_TRACE_ACTIVE - 1)
            if _BG_TRACE_ACTIVE == 0:
                _STAGING_OP_COND.notify_all()


def is_bg_trace_active() -> bool:
    """Return True if a background thread is currently inside JAX tracing/prep."""
    with _STAGING_OP_LOCK:
        return _BG_TRACE_ACTIVE > 0


def _parse_jax_major_minor(version_str: str) -> tuple[int, int] | None:
    m = re.match(r"^\s*(\d+)\.(\d+)", str(version_str or ""))
    if not m:
        return None
    return (int(m.group(1)), int(m.group(2)))


def is_staging_cache_prune_supported(
    *,
    env: Mapping[str, str] | None = None,
    jax_version: str | None = None,
) -> bool:
    """Return True only when private JAX staging-cache pruning is enabled and version-verified."""
    if _env_is_true("BINDCRAFT_DISABLE_STAGING_CACHE_PRUNE", env=env):
        return False
    if jax_version is None:
        if "jax" not in sys.modules:
            return False
        jax_mod = sys.modules.get("jax")
        jax_version = str(getattr(jax_mod, "__version__", "")) if jax_mod is not None else ""
    if _env_is_true("BINDCRAFT_FORCE_STAGING_CACHE_PRUNE", env=env):
        return True
    parsed = _parse_jax_major_minor(jax_version)
    if parsed is None:
        return False
    return _MIN_VERIFIED_STAGING_PRUNE_JAX <= parsed < _MAX_VERIFIED_STAGING_PRUNE_JAX


def mark_model_fn_unpromoted(
    model,
    role: str,
    *,
    target_dict: dict | None = None,
    target_key: str | None = None,
) -> bool:
    """Mark a ``lower().compile()``-precompiled callable as unpromoted until first dispatch.

    Defaults to ``model._model[role]``, or targets ``target_dict[target_key]`` (for example,
    Lane B1's single-trunk validation scan ``bundle["predict_fn"]``). Wraps the callable
    with a one-shot pass-through that restores the original callable immediately on first
    execution (zero overhead on subsequent calls) and clears the unpromoted flag so
    staging-cache pruning can proceed safely once promoted into C++ ``PjitFunctionCache``.
    """
    is_custom_target = target_dict is not None or target_key is not None
    container = target_dict if isinstance(target_dict, dict) else getattr(model, "_model", None)
    key = target_key if target_key is not None else role
    if not isinstance(container, dict) or key not in container:
        return False
    track_key = (role, id(container), key) if is_custom_target else role
    cur_fn = container[key]
    raw_fn = getattr(cur_fn, "_fbc_compile_lock_orig", cur_fn)
    cache_size_fn = getattr(raw_fn, "_cache_size", None)
    if callable(cache_size_fn):
        try:
            if int(cache_size_fn()) > 0:
                unpromoted = getattr(model, "_fbc_unpromoted_roles", None)
                if isinstance(unpromoted, set):
                    unpromoted.discard(track_key)
                targets = getattr(model, "_fbc_unpromoted_targets", None)
                if isinstance(targets, dict):
                    targets.pop(track_key, None)
                return False
        except Exception:
            pass

    unpromoted = getattr(model, "_fbc_unpromoted_roles", None)
    if not isinstance(unpromoted, set):
        unpromoted = set()
        try:
            setattr(model, "_fbc_unpromoted_roles", unpromoted)
        except Exception:
            return False
    unpromoted.add(track_key)

    targets = getattr(model, "_fbc_unpromoted_targets", None)
    if is_custom_target:
        if not isinstance(targets, dict):
            targets = {}
            try:
                setattr(model, "_fbc_unpromoted_targets", targets)
            except Exception:
                targets = None
        if isinstance(targets, dict):
            targets[track_key] = (container, key)
    elif isinstance(targets, dict):
        targets.pop(track_key, None)

    if getattr(cur_fn, "_fbc_unpromoted_wrapper", False):
        return True

    orig_callable = cur_fn

    def _promote_on_first_call(*args, **kwargs):
        res = orig_callable(*args, **kwargs)
        if container.get(key) is promotion_ref():
            container[key] = raw_fn if getattr(orig_callable, "_fbc_compile_lock_wrapper", False) else orig_callable
        roles = getattr(model, "_fbc_unpromoted_roles", None)
        if isinstance(roles, set):
            roles.discard(track_key)
        cur_targets = getattr(model, "_fbc_unpromoted_targets", None)
        if isinstance(cur_targets, dict):
            cur_targets.pop(track_key, None)
        return res

    promotion_ref = weakref.ref(_promote_on_first_call)

    _promote_on_first_call._fbc_unpromoted_wrapper = True
    _promote_on_first_call._fbc_unpromoted_precompile = True
    _promote_on_first_call._fbc_compile_lock_orig = raw_fn
    if hasattr(orig_callable, "_fbc_compile_lock_shape"):
        _promote_on_first_call._fbc_compile_lock_shape = orig_callable._fbc_compile_lock_shape
    if hasattr(orig_callable, "lower"):
        _promote_on_first_call.lower = orig_callable.lower
    if callable(cache_size_fn):
        _promote_on_first_call._cache_size = cache_size_fn
    container[key] = _promote_on_first_call
    return True


def _iter_runtime_models(obj):
    if obj is None:
        return
    if hasattr(obj, "_model") and isinstance(getattr(obj, "_model", None), dict):
        yield obj
    for attr in ("model", "complex_model", "binder_model"):
        m = getattr(obj, attr, None)
        if m is not None and m is not obj:
            yield m
    for cache_attr in ("_length_cache", "_complex_cache", "_binder_cache"):
        cache = getattr(obj, cache_attr, None)
        if isinstance(cache, dict):
            for entry in list(cache.values()):
                if isinstance(entry, tuple) and entry and entry[0] is not None:
                    yield entry[0]


def has_unpromoted_precompiled_models(*objs) -> bool:
    """Return True if any model or runtime holds a ``lower().compile()`` fn not yet dispatched."""
    seen: set[int] = set()
    for root in objs:
        for model in _iter_runtime_models(root):
            if id(model) in seen:
                continue
            seen.add(id(model))
            roles = getattr(model, "_fbc_unpromoted_roles", None)
            if not isinstance(roles, set) or not roles:
                continue
            model_dict = getattr(model, "_model", None) or {}
            targets = getattr(model, "_fbc_unpromoted_targets", None)
            still_unpromoted = False
            for role in list(roles):
                if isinstance(targets, dict) and role in targets:
                    t_dict, t_key = targets[role]
                    fn = t_dict.get(t_key) if isinstance(t_dict, dict) else None
                else:
                    fn = model_dict.get(role)
                if fn is None:
                    roles.discard(role)
                    if isinstance(targets, dict):
                        targets.pop(role, None)
                    continue
                raw_fn = getattr(fn, "_fbc_compile_lock_orig", fn)
                cache_size_fn = getattr(raw_fn, "_cache_size", None)
                if callable(cache_size_fn):
                    try:
                        if int(cache_size_fn()) > 0:
                            roles.discard(role)
                            if isinstance(targets, dict):
                                targets.pop(role, None)
                            continue
                    except Exception:
                        pass
                still_unpromoted = True
            if still_unpromoted:
                return True
    return False


def clear_jax_staging_caches(
    *,
    force: bool = False,
    protected_runtimes: Sequence[object] = (),
    env: Mapping[str, str] | None = None,
) -> bool:
    """Prune JAX Python staging/tracing Jaxpr caches while keeping C++ PjitFunctionCache hot.

    Acquires ``_STAGING_OP_COND`` so trace admission (``_bg_trace_guard``) and staging-cache
    clearing are strictly mutually exclusive (no TOCTOU race). Automatically suppresses
    pruning when ``protected_runtimes`` contain any unpromoted ``lower().compile()``
    executable, when a background trace is active (unless ``force=True``), or on
    unverified JAX versions.
    """
    global _STAGING_CLEAR_ACTIVE
    if not is_staging_cache_prune_supported(env=env):
        return False
    if protected_runtimes and has_unpromoted_precompiled_models(*protected_runtimes):
        return False

    with _STAGING_OP_COND:
        if not force and (_BG_TRACE_ACTIVE > 0 or _STAGING_CLEAR_ACTIVE):
            return False
        while _BG_TRACE_ACTIVE > 0 or _STAGING_CLEAR_ACTIVE:
            _STAGING_OP_COND.wait()
        if protected_runtimes and has_unpromoted_precompiled_models(*protected_runtimes):
            return False
        _STAGING_CLEAR_ACTIVE = True

    pruned = False
    try:
        from jax._src import util as _jax_util
        clear_fn = getattr(_jax_util, "clear_all_caches", None)
        if callable(clear_fn):
            clear_fn()
            pruned = True
    except Exception:
        pruned = False
    finally:
        with _STAGING_OP_COND:
            _STAGING_CLEAR_ACTIVE = False
            _STAGING_OP_COND.notify_all()
    if pruned:
        gc.collect()
        _trim_process_heap()
    return pruned


def release_transient_buffers(
    *models,
    reset_tmp_schema: bool = False,
    drop_prev_cache: bool = False,
    clear_jax_caches: bool = False,
    prune_staging_caches: bool = False,
    protected_runtimes: Sequence[object] = (),
    cdu_mod=None,
) -> None:
    """Release dead trajectory/validation outputs without evicting shared weights or XLA caches.

    Replaces destructive inter-trajectory ``clear_mem()`` calls: drops per-trajectory
    ``_tmp``, ``aux``, and ``_inputs["prev"]`` references on any provided model objects,
    runs ``gc.collect()``, trims freed Linux glibc arenas when appropriate, and releases
    unreferenced Metal/MLX pool pages while leaving ``_SHARED_AF_PARAMS``,
    ``_MPNN_MODEL_CACHE``, ``_SHARED_OPT_CACHE``, and live JAX compiled executables intact
    unless ``clear_jax_caches=True`` is explicitly requested.
    """
    cdu = _resolve_cdu(cdu_mod, require=bool(clear_jax_caches))
    for model in models:
        if model is None:
            continue
        if cdu is not None and hasattr(cdu, "_release_af_model_state"):
            cdu._release_af_model_state(model, reset_tmp_schema=reset_tmp_schema)
        else:
            _release_model_state_fallback(model, reset_tmp_schema=reset_tmp_schema)
        if drop_prev_cache and hasattr(model, "_fbc_zero_prev_cache"):
            delattr(model, "_fbc_zero_prev_cache")
    pruned = False
    if prune_staging_caches and not clear_jax_caches:
        pruned = clear_jax_staging_caches(protected_runtimes=protected_runtimes)
    gc.collect()
    if clear_jax_caches and cdu is not None:
        cdu.jax.clear_caches()
        gc.collect()
    if pruned or clear_jax_caches or drop_prev_cache:
        _trim_process_heap()
    if cdu is not None and hasattr(cdu, "_clear_metal_cache"):
        cdu._clear_metal_cache()


_AF_TRIMUL_FUSE_SCOPES = (
    "evoformer_iteration",
    "extra_msa_stack",
    "template_embedding/single_template_embedding/template_embedding_iteration",
    "template_embedding/single_template_embedding/template_pair_stack/__layer_stack_no_state",
)
_AF_TRIMUL_DIRS = ("triangle_multiplication_incoming", "triangle_multiplication_outgoing")


def _resolve_af_params_npz_path(model_name: str, data_dir: str) -> str | None:
    """Resolve AF2 ``.npz`` checkpoint path matching ColabDesign ``af_data.get_model_haiku_params``."""
    candidates = (
        os.path.join(data_dir, "params", f"params_{model_name}.npz"),
        os.path.join(data_dir, f"params_{model_name}.npz"),
        os.path.join(data_dir, "params", f"{model_name}.npz"),
        os.path.join(data_dir, f"{model_name}.npz"),
    )
    for path in candidates:
        if os.path.isfile(path):
            return path
    return None


def _flat_params_to_haiku_numpy(params, *, fuse: bool | None, np_mod) -> dict:
    """Convert flat AF2 NPZ arrays to a Haiku dict and apply optional TriMul fusion on CPU NumPy.

    Avoids running 314 per-leaf GPU ``jnp.array()`` transfers and 16 GPU ``jnp.concatenate()``
    kernels inside ``colabdesign.af.alphafold.model.utils.flat_params_to_haiku``, which can
    corrupt shared AF2 parameters when invoked concurrently from a background thread under
    multi-worker GPU contention.
    """
    tree: dict[str, dict[str, object]] = {}
    for path, array in params.items():
        scope, name = path.split("//")
        bucket = tree.get(scope)
        if bucket is None:
            bucket = {}
            tree[scope] = bucket
        bucket[name] = np_mod.asarray(array)

    if fuse is not None:
        for block_scope in _AF_TRIMUL_FUSE_SCOPES:
            for trimul_dir in _AF_TRIMUL_DIRS:
                base = f"alphafold/alphafold_iteration/evoformer/{block_scope}/{trimul_dir}"
                if fuse and f"{base}/center_layer_norm" in tree:
                    for part in ("gate", "projection"):
                        left = tree.pop(f"{base}/left_{part}")
                        right = tree.pop(f"{base}/right_{part}")
                        tree[f"{base}/{part}"] = {
                            field: np_mod.concatenate([left[field], right[field]], axis=-1)
                            for field in ("bias", "weights")
                        }
                    tree[f"{base}/center_norm"] = tree.pop(f"{base}/center_layer_norm")
                    tree[f"{base}/left_norm_input"] = tree.pop(f"{base}/layer_norm_input")
                if (not fuse) and f"{base}/center_norm" in tree:
                    for part in ("gate", "projection"):
                        fused = tree.pop(f"{base}/{part}")
                        left_out: dict[str, object] = {}
                        right_out: dict[str, object] = {}
                        for field in ("bias", "weights"):
                            arr = fused[field]
                            half = arr.shape[-1] // 2
                            left_out[field] = np_mod.ascontiguousarray(arr[..., :half])
                            right_out[field] = np_mod.ascontiguousarray(arr[..., half:])
                        tree[f"{base}/left_{part}"] = left_out
                        tree[f"{base}/right_{part}"] = right_out
                    tree[f"{base}/center_layer_norm"] = tree.pop(f"{base}/center_norm")
                    tree[f"{base}/layer_norm_input"] = tree.pop(f"{base}/left_norm_input")
    return tree


def _load_haiku_params_cpu_fused(model_name: str, data_dir: str, fuse: bool | None, *, jax_mod, np_mod, dev):
    """Load and fuse AF2 Haiku params strictly on CPU NumPy, then transfer atomically to ``dev``."""
    npz_path = _resolve_af_params_npz_path(str(model_name), str(data_dir))
    if npz_path is None:
        return None
    with open(npz_path, "rb") as fh:
        raw = fh.read()
    with np_mod.load(io.BytesIO(raw), allow_pickle=False) as params:
        cpu_tree = _flat_params_to_haiku_numpy(params, fuse=fuse, np_mod=np_mod)
    loaded = jax_mod.device_put(cpu_tree, dev)
    if hasattr(jax_mod, "block_until_ready"):
        jax_mod.block_until_ready(loaded)
    return loaded


def preload_validation_af_params(
    advanced_settings: Mapping[str, object],
    multimer_validation: bool,
    *,
    cdu_mod=None,
) -> int:
    """Synchronously preload validation AF2 Haiku params on the calling (main) thread.

    Prevents ``BackgroundRuntimeCompiler`` from performing first-time AF2 checkpoint disk
    reads and GPU parameter transfers concurrently with active ``design_model`` CUDA execution.
    """
    cdu = _resolve_cdu(cdu_mod, require=False)
    if cdu is None:
        return 0
    install_param_cache_hooks(cdu)
    from colabdesign.af.alphafold.model import data as af_data

    data_dir = str(advanced_settings.get("af_params_dir") or ".")
    if bool(multimer_validation):
        model_names = tuple(f"model_{k}_multimer_v3" for k in (1, 2, 3, 4, 5))
    else:
        model_names = ("model_1_ptm", "model_2_ptm")

    loaded_count = 0
    for model_name in model_names:
        params = af_data.get_model_haiku_params(model_name=model_name, data_dir=data_dir, fuse=True)
        if params is not None:
            loaded_count += 1
    return loaded_count


def install_param_cache_hooks(cdu_mod=None) -> bool:
    """Install idempotent thread-safe shared AF2 Haiku parameter cache on ``af_data.get_model_haiku_params``.

    Uses ``cdu_mod._SHARED_AF_PARAMS`` directly (exact same dict object), serializes
    installation and loads with reentrant ``_SHARED_AF_PARAMS_LOCK``, fuses stock
    ``.npz`` checkpoints in pure NumPy on CPU before a single synchronized
    ``jax.device_put``, and transparently reloads entries invalidated by ``clear_mem()``.
    """
    global _STOCK_AF_GET_MODEL_HAIKU_PARAMS
    cdu = _resolve_cdu(cdu_mod)
    from colabdesign.af.alphafold.model import data as af_data

    with _SHARED_AF_PARAMS_LOCK:
        if getattr(af_data.get_model_haiku_params, "_fbc_shared_cached", False):
            return True

        orig_get_params = af_data.get_model_haiku_params
        if (
            _STOCK_AF_GET_MODEL_HAIKU_PARAMS is None
            and getattr(orig_get_params, "__module__", "") == af_data.__name__
            and getattr(orig_get_params, "__qualname__", "") == "get_model_haiku_params"
            and not hasattr(orig_get_params, "__wrapped__")
        ):
            _STOCK_AF_GET_MODEL_HAIKU_PARAMS = orig_get_params
        is_stock_loader = (
            _STOCK_AF_GET_MODEL_HAIKU_PARAMS is not None
            and orig_get_params is _STOCK_AF_GET_MODEL_HAIKU_PARAMS
        )

        def _cached_get_params(model_name, data_dir=".", fuse=None):
            jax_mod = cdu.jax
            shared_params = cdu._SHARED_AF_PARAMS
            fuse_key = None if fuse is None else bool(fuse)
            dev = jax_mod.devices()[0]
            dev_key = str(dev)
            key = (
                os.path.realpath(str(data_dir)),
                str(model_name),
                fuse_key,
                jax_mod.default_backend(),
                dev_key,
            )
            with _SHARED_AF_PARAMS_LOCK:
                cached = shared_params.get(key)
                if cached is not None and cdu._tree_has_deleted_array(cached):
                    shared_params.pop(key, None)
                    cached = None
                if cached is not None:
                    return cached
                if is_stock_loader:
                    loaded = _load_haiku_params_cpu_fused(
                        model_name,
                        data_dir,
                        fuse,
                        jax_mod=jax_mod,
                        np_mod=cdu.np,
                        dev=dev,
                    )
                else:
                    loaded = orig_get_params(model_name=model_name, data_dir=data_dir, fuse=fuse)
                if loaded is None:
                    return None
                shared_params[key] = loaded
                return loaded

        _cached_get_params._fbc_shared_cached = True
        af_data.get_model_haiku_params = _cached_get_params
        return True


def retire_runtime_caches(cdu_mod=None, *, hard_reset: bool = True) -> None:
    """Release unreachable runtime buffers (and JAX caches only on explicit ``hard_reset``).

    Preserves stock hard-reset semantics when ``hard_reset=True`` (full runner
    retirement / signature reset / memory-pressure recovery), while allowing
    bounded-LRU switches and normal inter-trajectory boundaries to avoid global
    ``jax.clear_caches()`` wipes via ``release_transient_buffers(...)`` or
    ``hard_reset=False``.
    """
    release_transient_buffers(clear_jax_caches=bool(hard_reset), cdu_mod=cdu_mod)


# ---------------------------------------------------------------------------
# Item 1.7a: Cross-process per-shape compile file lock
# ---------------------------------------------------------------------------

def _get_process_lock(lock_path: str) -> threading.Lock:
    with _PROCESS_COMPILE_LOCKS_GUARD:
        lock = _PROCESS_COMPILE_LOCKS.get(lock_path)
        if lock is None:
            lock = threading.Lock()
            _PROCESS_COMPILE_LOCKS[lock_path] = lock
        return lock


def resolve_xla_cache_dir(
    cache_dir: str | None = None,
    *,
    env: Mapping[str, str] | None = None,
    cdu_mod=None,
) -> str | None:
    """Resolve the active local persistent XLA compilation cache directory, or ``None``.

    Returns ``None`` when persistent compilation caching is disabled via
    ``JAX_ENABLE_COMPILATION_CACHE=0/false``, ``FREEBINDCRAFT_CUDA_COMPILATION_CACHE=0/false``,
    or ``jax.config.jax_enable_compilation_cache=False``.
    """
    environ = os.environ if env is None else env
    if _env_is_false("JAX_ENABLE_COMPILATION_CACHE", env=environ):
        return None
    if _env_is_false("FREEBINDCRAFT_CUDA_COMPILATION_CACHE", env=environ):
        return None
    jax_mod = getattr(cdu_mod, "jax", None) if cdu_mod is not None else sys.modules.get("jax")
    if jax_mod is not None:
        try:
            if getattr(jax_mod.config, "jax_enable_compilation_cache", True) is False:
                return None
        except Exception:
            pass

    base = str(cache_dir or "").strip()
    if not base:
        base = str(environ.get("JAX_COMPILATION_CACHE_DIR", "")).strip()
    if not base and jax_mod is not None:
        try:
            base = str(getattr(jax_mod.config, "jax_compilation_cache_dir", "") or "").strip()
        except Exception:
            base = ""
    if not base or "://" in base:
        return None
    return os.path.abspath(base)


def resolve_compile_lock_dir(
    cache_dir: str | None = None,
    *,
    env: Mapping[str, str] | None = None,
    cdu_mod=None,
) -> str | None:
    """Resolve the local filesystem directory for per-shape XLA compile lock files."""
    if _env_is_true("BINDCRAFT_DISABLE_COMPILE_LOCK", env=env):
        return None
    base = resolve_xla_cache_dir(cache_dir=cache_dir, env=env, cdu_mod=cdu_mod)
    if not base:
        return None
    return os.path.join(base, ".fbc_compile_locks")


def _file_sha256_hex(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _safe_target_pdb_key(starting_pdb: str, *, cdu_mod=None) -> object:
    cdu = _resolve_cdu(cdu_mod, require=False)
    if cdu is not None and hasattr(cdu, "_target_pdb_key"):
        try:
            return cdu._target_pdb_key(starting_pdb)
        except Exception:
            pass
    raw = os.fspath(starting_pdb)
    if "\n" not in raw:
        try:
            st = os.stat(raw)
            return (os.path.realpath(raw), st.st_size, st.st_mtime_ns, _file_sha256_hex(raw))
        except OSError:
            return os.path.realpath(raw)
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def _resolve_val_cuda_limit(*, backend: str, cuda_limit: int | None = None, cdu_mod=None) -> int:
    if cuda_limit is not None:
        return int(cuda_limit)
    if str(backend or "").lower() == "metal":
        from . import af2_padding

        return int(af2_padding.resolve_metal_pad_limits()[0])
    cdu = _resolve_cdu(cdu_mod, require=False)
    if cdu is not None and hasattr(cdu, "_cuda_subbatch_threshold"):
        try:
            return int(cdu._cuda_subbatch_threshold(validation_only=True))
        except Exception:
            pass
    return 384


def build_val_complex_shape_key(
    starting_pdb: str,
    chain: str,
    length: int,
    advanced_settings: Mapping[str, object],
    multimer_validation: bool,
    *,
    cuda_limit: int | None = None,
    padded_capacity: int | None = None,
    cdu_mod=None,
) -> tuple:
    """Return canonical target-, subbatch-, and config-qualified key for complex validation."""
    cdu = _resolve_cdu(cdu_mod, require=False)
    jax_mod = getattr(cdu, "jax", None) if cdu is not None else sys.modules.get("jax")
    backend = ""
    if jax_mod is not None:
        try:
            backend = str(jax_mod.default_backend()).lower()
        except Exception:
            backend = ""
    eff_cuda_limit = _resolve_val_cuda_limit(backend=backend, cuda_limit=cuda_limit, cdu_mod=cdu)
    from . import val_scan as _val_scan

    val_policy_sig = _val_scan.resolve_validation_policy_signature(
        advanced_settings, backend=backend
    )
    len_token = ("pad", int(padded_capacity)) if padded_capacity is not None else int(length)
    return (
        "val_complex",
        backend,
        eff_cuda_limit,
        _safe_target_pdb_key(starting_pdb, cdu_mod=cdu),
        str(chain),
        len_token,
        bool(multimer_validation),
        int(advanced_settings.get("num_recycles_validation", 3)),
        bool(advanced_settings.get("rm_template_seq_predict", False)),
        bool(advanced_settings.get("rm_template_sc_predict", False)),
        bool(advanced_settings.get("predict_initial_guess", False)),
        bool(advanced_settings.get("predict_bigbang", False)),
        *val_policy_sig,
    )


def build_val_binder_shape_key(
    length: int,
    advanced_settings: Mapping[str, object],
    multimer_validation: bool,
    *,
    cuda_limit: int | None = None,
    padded_capacity: int | None = None,
    cdu_mod=None,
) -> tuple:
    """Return canonical subbatch- and config-qualified key for monomer validation."""
    cdu = _resolve_cdu(cdu_mod, require=False)
    jax_mod = getattr(cdu, "jax", None) if cdu is not None else sys.modules.get("jax")
    backend = ""
    if jax_mod is not None:
        try:
            backend = str(jax_mod.default_backend()).lower()
        except Exception:
            backend = ""
    eff_cuda_limit = _resolve_val_cuda_limit(backend=backend, cuda_limit=cuda_limit, cdu_mod=cdu)
    from . import val_scan as _val_scan

    val_policy_sig = _val_scan.resolve_validation_policy_signature(
        advanced_settings, backend=backend
    )
    len_token = ("pad", int(padded_capacity)) if padded_capacity is not None else int(length)
    return (
        "val_binder",
        backend,
        eff_cuda_limit,
        len_token,
        bool(multimer_validation),
        int(advanced_settings.get("num_recycles_validation", 3)),
        *val_policy_sig,
    )


def disk_cache_shape_marker_path(
    shape_key: object,
    *,
    cache_dir: str | None = None,
    env: Mapping[str, str] | None = None,
    cdu_mod=None,
) -> str | None:
    """Return dot-prefixed marker file path inside the persistent XLA cache for ``shape_key``.

    Marker filenames start with ``.`` (``.fbc_shape_<digest>.ok``) so benchmark cache
    file counters (which ignore dot-files and ``.lock`` files) are never perturbed.
    """
    base = resolve_xla_cache_dir(cache_dir=cache_dir, env=env, cdu_mod=cdu_mod)
    if not base:
        return None
    jax_mod = getattr(cdu_mod, "jax", None) if cdu_mod is not None else sys.modules.get("jax")
    backend = ""
    device_kind = ""
    jax_ver = ""
    threefry_lowering = False
    if jax_mod is not None:
        try:
            backend = str(jax_mod.default_backend()).lower()
        except Exception:
            backend = ""
        if backend == "metal" and not cache_dir:
            return None
        jax_ver = str(getattr(jax_mod, "__version__", ""))
        try:
            device_kind = str(getattr(jax_mod.devices()[0], "device_kind", backend))
        except Exception:
            device_kind = backend
        try:
            threefry_lowering = bool(getattr(jax_mod.config, "jax_threefry_gpu_kernel_lowering", False))
        except Exception:
            threefry_lowering = False
    jaxlib_mod = sys.modules.get("jaxlib")
    jaxlib_ver = str(getattr(jaxlib_mod, "__version__", "")) if jaxlib_mod is not None else ""
    environ = os.environ if env is None else env
    pallas_mod = sys.modules.get("functions.af2_kernels_pallas")
    if pallas_mod is not None:
        pallas_val_sig = (
            pallas_mod.active_validation_tri_mul_backend(),
            pallas_mod.active_validation_strict_backend(environ=environ),
        )
    else:
        pallas_val_sig = (
            None,
            str(environ.get("BINDCRAFT_STRICT_BACKEND", "")).strip().lower()
            in {"1", "true", "t", "yes", "y", "on"},
        )
    cuda_ln_mode_val = "stock"
    cuda_ln_mode_design = "stock"
    cuda_ln_scope = "off"
    if backend in ("gpu", "cuda"):
        try:
            cuda_mod = sys.modules.get("functions.cuda_utils")
            if cuda_mod is None:
                from . import cuda_utils as cuda_mod
            if cuda_mod is not None:
                cuda_ln_scope = cuda_mod.active_cuda_layernorm_scope(env=environ)
                cuda_ln_mode_val = cuda_mod.active_cuda_layernorm_mode(
                    env=environ, is_cuda=None, role="val"
                )
                cuda_ln_mode_design = cuda_mod.active_cuda_layernorm_mode(
                    env=environ, is_cuda=None, role="design"
                )
        except Exception:
            cuda_ln_mode_val = "stock"
            cuda_ln_mode_design = "stock"
            cuda_ln_scope = "off"
    _false_env = frozenset({"0", "false", "f", "no", "n", "off"})
    skip_dead_dropout_eff = (
        str(environ.get("FREEBINDCRAFT_AF2_GRAPH_PATCHES", "1")).strip().lower() not in _false_env
        and str(environ.get("FREEBINDCRAFT_SKIP_DEAD_DROPOUT", "1")).strip().lower() not in _false_env
        and not (
            backend in ("gpu", "cuda")
            and str(environ.get("FREEBINDCRAFT_CUDA_FAST_KERNELS", "1")).strip().lower() in _false_env
        )
    )
    raw_tm_pb = str(environ.get("FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS", "1")).strip().lower()
    trimul_post_bias_eff = (
        "off"
        if (
            backend not in ("gpu", "cuda")
            or str(environ.get("FREEBINDCRAFT_CUDA_FAST_KERNELS", "1")).strip().lower() in _false_env
            or str(environ.get("FREEBINDCRAFT_CUDA_TRI_MUL", "1")).strip().lower() in _false_env
            or raw_tm_pb in _false_env
        )
        else ("all" if raw_tm_pb in ("all", "force", "grad") else "val_aligned8")
    )
    is_design_shape = isinstance(shape_key, tuple) and (
        ("design" in shape_key) or ("grad_fn" in shape_key)
    )
    effective_role_ln_mode = cuda_ln_mode_design if is_design_shape else cuda_ln_mode_val
    env_sig = (
        str(environ.get("XLA_FLAGS", "")),
        str(environ.get("JAX_PERSISTENT_CACHE_ENABLE_XLA_CACHES", "")),
        str(environ.get("FREEBINDCRAFT_CUDA_FAST_KERNELS", "")),
        str(environ.get("FREEBINDCRAFT_CUDA_FLASH_ATTN", "")),
        str(environ.get("FREEBINDCRAFT_CUDA_FLASH_QKVG", "")),
        str(environ.get("FREEBINDCRAFT_CUDA_TRI_MUL", "")),
        str(environ.get("FREEBINDCRAFT_CUDA_TRI_MUL_MIN_LEN", "")),
        str(environ.get("FREEBINDCRAFT_CUDA_FAST_OPM", "")),
        str(environ.get("FREEBINDCRAFT_CUDA_UNCHUNKED_PREP", "")),
        str(environ.get("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN", "")),
        str(environ.get("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", "")),
        str(environ.get("FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", "")),
        str(environ.get("FREEBINDCRAFT_CUDA_FLASH_CHUNKS", "")),
        str(environ.get("FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE", "")),
        str(environ.get("FREEBINDCRAFT_AF2_GRAPH_PATCHES", "")),
        str(environ.get("FREEBINDCRAFT_EXTRA_MSA_SKIP", "")),
        str(environ.get("FREEBINDCRAFT_FAST_OPM", "")),
        str(environ.get("FREEBINDCRAFT_FAST_OPM_MAX_NSEQ", "")),
        str(environ.get("FREEBINDCRAFT_LEAN_STOPPED_RECYCLE", "")),
        str(environ.get("FREEBINDCRAFT_VAL_FORILOOP", "")),
        str(environ.get("BINDCRAFT_VAL_SINGLE_TRUNK_SCAN", "")),
        str(environ.get("BINDCRAFT_VAL_DEVICE_SCALARS", "")),
        str(environ.get("BINDCRAFT_CUDA_VAL_KERNEL", "")),
        str(environ.get("BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N", "")),
        str(environ.get("BINDCRAFT_STRICT_BACKEND", "")),
        pallas_val_sig,
        skip_dead_dropout_eff,
        trimul_post_bias_eff,
        effective_role_ln_mode,
        cuda_ln_mode_val,
        cuda_ln_mode_design,
        cuda_ln_scope,
        threefry_lowering,
    )
    payload = repr((shape_key, jax_ver, jaxlib_ver, device_kind, env_sig)).encode("utf-8")
    digest = hashlib.sha256(payload).hexdigest()[:24]
    return os.path.join(base, f".fbc_shape_{digest}.ok")


def _resolve_cache_key_relpath(cache_key: str, base_dir: str) -> str | None:
    """Resolve an exact JAX persistent cache key to its verified file relpath under ``base_dir``."""
    if not cache_key or not base_dir or not os.path.isdir(base_dir):
        return None
    key_str = str(cache_key)
    for rel in (f"{key_str}-cache", key_str):
        if os.path.isabs(rel) or ".." in rel.split(os.sep):
            continue
        if os.path.isfile(os.path.join(base_dir, rel)):
            return rel
    return None


class _ObservedCacheFiles(list):
    """Separate attempted keys from the subset actually read or written on disk."""

    def __init__(self):
        super().__init__()
        self.requested = set()

    def clear(self):
        self.requested.clear()
        super().clear()


def _install_persistent_cache_observer() -> bool:
    """Install a thread-local observer on ``jax._src.compilation_cache`` for exact key attribution."""
    global _CACHE_OBSERVER_INSTALLED
    if _CACHE_OBSERVER_INSTALLED:
        return True
    with _CACHE_OBSERVER_LOCK:
        if _CACHE_OBSERVER_INSTALLED:
            return True
        try:
            from jax._src import compilation_cache as _cc
        except Exception:
            return False
        orig_key = getattr(_cc, "get_cache_key", None)
        orig_get = getattr(_cc, "get_executable_and_time", None)
        orig_put = getattr(_cc, "put_executable_and_time", None)
        if not all(map(callable, (orig_key, orig_get, orig_put))):
            return False

        def _observed_key(*args, **kwargs):
            obs = getattr(_CACHE_OBSERVER_TLS, "active", None)
            if obs is None:
                return orig_key(*args, **kwargs)
            key = None
            try:
                key = orig_key(*args, **kwargs)
                return key
            finally:
                obs[1].requested.add(key if isinstance(key, str) else None)

        def _observed_get(cache_key, *args, **kwargs):
            res = orig_get(cache_key, *args, **kwargs)
            obs = getattr(_CACHE_OBSERVER_TLS, "active", None)
            if obs is not None and isinstance(res, tuple) and res and res[0] is not None:
                obs_dir, recorded = obs
                rel = _resolve_cache_key_relpath(str(cache_key), obs_dir)
                if rel is not None and rel not in recorded:
                    recorded.append(rel)
            return res

        def _observed_put(cache_key, *args, **kwargs):
            obs = getattr(_CACHE_OBSERVER_TLS, "active", None)
            # JAX's filesystem cache silently declines to overwrite existing
            # entries, including corrupt files that previously failed to load.
            existed = obs is not None and _resolve_cache_key_relpath(str(cache_key), obs[0]) is not None
            res = orig_put(cache_key, *args, **kwargs)
            if obs is not None and not existed:
                obs_dir, recorded = obs
                rel = _resolve_cache_key_relpath(str(cache_key), obs_dir)
                if rel is not None and rel not in recorded:
                    recorded.append(rel)
            return res

        _observed_key._fbc_cache_observer = True
        _observed_get._fbc_cache_observer = True
        _observed_put._fbc_cache_observer = True
        _cc.get_cache_key = _observed_key
        _cc.get_executable_and_time = _observed_get
        _cc.put_executable_and_time = _observed_put
        _CACHE_OBSERVER_INSTALLED = True
        return True


@contextlib.contextmanager
def _observe_persistent_cache_keys(base_dir: str | None):
    """Record exact persistent XLA cache artifact relpaths read-hit or written by THIS thread only."""
    recorded = _ObservedCacheFiles()
    enabled = base_dir and _install_persistent_cache_observer()
    prev = getattr(_CACHE_OBSERVER_TLS, "active", None)
    _CACHE_OBSERVER_TLS.active = (base_dir, recorded) if enabled else None
    try:
        yield recorded
    finally:
        _CACHE_OBSERVER_TLS.active = prev


def _cache_artifact_size(path):
    try:
        info = os.stat(path)
    except (OSError, ValueError):
        return None
    return info.st_size if stat.S_ISREG(info.st_mode) and info.st_size > 0 else None


def record_disk_cached_shape(
    shape_key: object,
    *,
    artifacts: Sequence[str] | None = None,
    cache_dir: str | None = None,
    env: Mapping[str, str] | None = None,
    cdu_mod=None,
) -> str | None:
    """Atomically write a verified v3 marker recording exact XLA artifacts owned by ``shape_key``.

    Refuses to write any marker if ``artifacts`` is empty or none of the specified relative
    paths actually exist on disk under the cache directory.
    """
    marker = disk_cache_shape_marker_path(shape_key, cache_dir=cache_dir, env=env, cdu_mod=cdu_mod)
    if not marker or not artifacts:
        return None
    base = os.path.dirname(marker)
    artifact_sizes = {}
    for p in artifacts:
        if not isinstance(p, str) or not p or os.path.isabs(p) or ".." in p.split(os.sep):
            continue
        size = _cache_artifact_size(os.path.join(base, p))
        if size is not None:
            artifact_sizes[p] = size
    if not artifact_sizes:
        return None

    tmp_path = None
    try:
        os.makedirs(base, exist_ok=True)
        payload = json.dumps(
            {
                "version": 3,
                "observer_verified": True,
                "marker": os.path.basename(marker),
                "artifacts": list(artifact_sizes),
                "artifact_sizes": artifact_sizes,
                "written_at": time.time(),
            }
        ).encode("utf-8")
        fd, tmp_path = tempfile.mkstemp(prefix=".fbc_shape_tmp_", suffix=".tmp", dir=base)
        try:
            os.write(fd, payload)
        finally:
            os.close(fd)
        os.replace(tmp_path, marker)
        tmp_path = None
        return marker
    except OSError:
        if tmp_path is not None:
            try:
                os.unlink(tmp_path)
            except OSError:
                pass
        return None


def has_disk_cached_shape(
    shape_key: object,
    *,
    cache_dir: str | None = None,
    env: Mapping[str, str] | None = None,
    cdu_mod=None,
) -> bool:
    """Return True ONLY when ``shape_key`` has a valid v3 observer-verified marker on disk.

    Rejects and auto-unlinks empty, malformed, legacy (v1/v2), unverified, or stale markers
    (never falls back to an "any non-dot file exists" check).
    """
    marker = disk_cache_shape_marker_path(shape_key, cache_dir=cache_dir, env=env, cdu_mod=cdu_mod)
    if not marker or not os.path.isfile(marker):
        return False
    base = os.path.dirname(marker)
    try:
        with open(marker, "rb") as _fh:
            raw = _fh.read()
    except OSError:
        return False

    def _unlink_stale() -> bool:
        try:
            os.unlink(marker)
        except OSError:
            pass
        return False

    if not raw:
        return _unlink_stale()
    try:
        meta = json.loads(raw.decode("utf-8"))
    except Exception:
        return _unlink_stale()
    if (
        not isinstance(meta, dict)
        or meta.get("version") != 3
        or meta.get("observer_verified") is not True
        or meta.get("marker", os.path.basename(marker)) != os.path.basename(marker)
    ):
        return _unlink_stale()
    arts = meta.get("artifacts")
    if not isinstance(arts, list) or not arts:
        return _unlink_stale()
    sizes = meta.get("artifact_sizes")
    if sizes is not None and not isinstance(sizes, dict):
        return _unlink_stale()
    for rel in arts:
        if not isinstance(rel, str) or not rel or os.path.isabs(rel) or ".." in rel.split(os.sep):
            return _unlink_stale()
        size = _cache_artifact_size(os.path.join(base, rel))
        if size is None or (sizes is not None and sizes.get(rel) != size):
            return _unlink_stale()
    return True


@contextlib.contextmanager
def compile_shape_lock(
    shape_key: object,
    *,
    cache_dir: str | None = None,
    blocking: bool = True,
    timeout_s: float = DEFAULT_COMPILE_LOCK_TIMEOUT_S,
    poll_interval_s: float = DEFAULT_COMPILE_LOCK_POLL_S,
    env: Mapping[str, str] | None = None,
    cdu_mod=None,
):
    """Cross-process + intra-process per-shape compile lock in the XLA cache directory.

    Prevents K-worker cold compile storms on multi-GPU hosts so worker 0 compiles
    and populates the persistent XLA cache while sibling workers wait and then
    deserialize the compiled executable cleanly.

    Yields ``True`` when the lock is acquired (or no local cache directory exists),
    or ``False`` immediately when ``blocking=False`` and another thread/process
    already holds the lock for ``shape_key``.
    """
    lock_dir = resolve_compile_lock_dir(cache_dir=cache_dir, env=env, cdu_mod=cdu_mod)
    if not lock_dir:
        yield True
        return

    try:
        os.makedirs(lock_dir, exist_ok=True)
    except OSError as exc:
        warnings.warn(f"Unable to create compile lock dir {lock_dir}: {exc}", RuntimeWarning)
        yield True
        return

    digest = hashlib.sha256(repr(shape_key).encode("utf-8")).hexdigest()[:24]
    lock_path = os.path.join(lock_dir, f"compile_{digest}.lock")
    held = getattr(_HELD_COMPILE_LOCKS_TLS, "paths", None)
    if held is None:
        held = set()
        _HELD_COMPILE_LOCKS_TLS.paths = held
    if lock_path in held:
        # Already held by this thread (e.g., nested outer/inner compile wrapper); reentrant pass-through.
        yield True
        return

    thread_lock = _get_process_lock(lock_path)
    wait_budget = max(0.0, float(timeout_s))
    poll_step = max(0.005, float(poll_interval_s))

    if not blocking:
        if not thread_lock.acquire(blocking=False):
            yield False
            return
    else:
        if not thread_lock.acquire(timeout=wait_budget):
            warnings.warn(
                f"Timed out waiting {wait_budget:.1f}s for in-process compile lock {lock_path}; proceeding unlocked.",
                RuntimeWarning,
            )
            yield True
            return

    held.add(lock_path)
    try:
        if fcntl is not None:
            try:
                fd = os.open(lock_path, os.O_CREAT | os.O_RDWR, 0o600)
            except OSError as exc:
                warnings.warn(f"Unable to open compile lock file {lock_path}: {exc}", RuntimeWarning)
                yield True
                return

            locked = False
            try:
                if not blocking:
                    try:
                        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                        locked = True
                    except BlockingIOError:
                        yield False
                        return
                else:
                    deadline = time.monotonic() + wait_budget
                    while True:
                        try:
                            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                            locked = True
                            break
                        except BlockingIOError:
                            remaining = deadline - time.monotonic()
                            if remaining <= 0.0:
                                warnings.warn(
                                    f"Timed out waiting {wait_budget:.1f}s for cross-process compile lock {lock_path}; proceeding unlocked.",
                                    RuntimeWarning,
                                )
                                break
                            time.sleep(min(poll_step, remaining))
                if locked:
                    try:
                        os.ftruncate(fd, 0)
                        os.lseek(fd, 0, os.SEEK_SET)
                        os.write(
                            fd,
                            f"{platform.node()} {os.getpid()} {threading.get_ident()}\n".encode("utf-8"),
                        )
                    except OSError:
                        pass
                yield True
            finally:
                if locked:
                    try:
                        fcntl.flock(fd, fcntl.LOCK_UN)
                    except OSError:
                        pass
                try:
                    os.close(fd)
                except OSError:
                    pass
        else:  # pragma: no cover - non-POSIX filelock fallback
            try:
                import filelock as _filelock
            except ImportError:
                yield True
                return
            fl = _filelock.FileLock(lock_path)
            try:
                fl.acquire(timeout=0.0 if not blocking else wait_budget)
            except _filelock.Timeout:
                if not blocking:
                    yield False
                    return
                warnings.warn(
                    f"Timed out waiting {wait_budget:.1f}s for compile lock {lock_path}; proceeding unlocked.",
                    RuntimeWarning,
                )
                yield True
                return
            try:
                yield True
            finally:
                fl.release()
    finally:
        held.discard(lock_path)
        thread_lock.release()


def _should_use_foreground_compile_lock(
    *,
    cache_dir: str | None = None,
    env: Mapping[str, str] | None = None,
) -> bool:
    if _env_is_true("BINDCRAFT_DISABLE_COMPILE_LOCK", env=env):
        return False
    if cache_dir:
        return True
    if _env_is_true("BINDCRAFT_FORCE_COMPILE_LOCK", env=env):
        return True
    environ = os.environ if env is None else env
    raw_wc = str(environ.get("BINDCRAFT_WORKER_COUNT", "1")).strip()
    try:
        return int(raw_wc) > 1
    except ValueError:
        return False


def _role_marker_key(shape_key, role):
    """Keep the historical bare shape for forward and separate other roles."""
    if shape_key is None or role == "fn":
        return shape_key
    return (str(role), shape_key)


def _is_design_role(shape_key, role):
    return (isinstance(shape_key, tuple) and shape_key[:1] == ("design",)
            and role in ("grad_fn", "fn"))


def _design_observer_dir(shape_key, role, *, cache_dir, env, cdu_mod):
    if not _is_design_role(shape_key, role):
        return None
    base = resolve_xla_cache_dir(cache_dir=cache_dir, env=env, cdu_mod=cdu_mod)
    jax_mod = getattr(cdu_mod, "jax", None) if cdu_mod is not None else sys.modules.get("jax")
    configured = getattr(getattr(jax_mod, "config", None), "jax_compilation_cache_dir", None)
    if base and configured and base != configured and os.path.realpath(base) != os.path.realpath(configured):
        return None
    return base


def _owned_cache_artifacts(fn, artifacts):
    """Return only an unambiguous persistent cache entry owned by ``fn``."""
    name = getattr(fn, "__name__", None)
    if not isinstance(name, str) or not name:
        return []
    sanitized = re.sub(r"[^0-9A-Za-z_]", "_", name).rstrip("_")
    name_alts = {name}
    if sanitized:
        name_alts.add(sanitized)
    alt_pat = "|".join(re.escape(n) for n in sorted(name_alts))
    pattern = re.compile(r"jit_(?:" + alt_pat + r")-[0-9a-f]{64}(?:-cache)?")
    matches = [path for path in artifacts if pattern.fullmatch(path)]
    if len(matches) != 1:
        return []
    requested = getattr(artifacts, "requested", None)
    if not requested or None in requested:
        return []
    candidates = {key for key in requested if pattern.fullmatch(key)}
    return matches if candidates == {matches[0].removesuffix("-cache")} else []


def _design_artifacts(fn, artifacts):
    """Alias for ``_owned_cache_artifacts`` preserved for design callers/tests."""
    return _owned_cache_artifacts(fn, artifacts)


def _recompute_shape_key_after_val_cueq_fallback(shape_key, *, new_val_tm=None):
    """Update a validation shape key after ``val_cueq`` runtime fallback to PG4."""
    if not isinstance(shape_key, tuple):
        return shape_key
    if len(shape_key) >= 15 and shape_key[0] in ("val_complex", "val_binder"):
        updated = list(shape_key)
        updated[-7] = new_val_tm
        return tuple(updated)
    if "val_cueq" in shape_key:
        return tuple(new_val_tm if elem == "val_cueq" else elem for elem in shape_key)
    return shape_key


def _val_shape_key_matches_model_capacity(
    shape_key,
    *,
    length: int,
    actual_pad_cap: int | None,
) -> bool:
    """Return True iff ``shape_key`` agrees with the prepared validation model's capacity."""
    expected_tok = ("pad", int(actual_pad_cap)) if actual_pad_cap is not None else int(length)
    if isinstance(shape_key, tuple) and len(shape_key) >= 6 and shape_key[0] == "val_complex":
        return shape_key[5] == expected_tok
    if isinstance(shape_key, tuple):
        pad_tokens = [
            elem for elem in shape_key
            if isinstance(elem, tuple) and len(elem) == 2 and elem[0] == "pad"
        ]
        if actual_pad_cap is not None:
            return any(tok == expected_tok for tok in pad_tokens)
        return not pad_tokens
    return True


def wrap_callable_first_compile_lock(
    fn: Callable,
    *,
    role: str,
    shape_key: object,
    on_unwrap: Callable[[Callable], None] | None = None,
    cache_dir: str | None = None,
    env: Mapping[str, str] | None = None,
    cdu_mod=None,
) -> Callable:
    """Lock the first call when requested and observe foreground design cache traffic independently."""
    if not callable(fn) or shape_key is None:
        return fn
    use_lock = _should_use_foreground_compile_lock(cache_dir=cache_dir, env=env)
    observe_dir = _design_observer_dir(shape_key, role, cache_dir=cache_dir, env=env, cdu_mod=cdu_mod)
    if not use_lock and not observe_dir:
        return fn
    if (getattr(fn, "_fbc_compile_lock_shape", None) == shape_key
            and getattr(fn, "_fbc_compile_lock_role", role) == role):
        return fn

    orig_fn = getattr(fn, "_fbc_compile_lock_orig", fn)
    state = {"compiled": False}
    lock_key = (str(role), shape_key)

    def _locked_first_compile(*args, **kwargs):
        if state["compiled"]:
            return orig_fn(*args, **kwargs)
        guard = (compile_shape_lock(lock_key, cache_dir=cache_dir, blocking=True, env=env, cdu_mod=cdu_mod)
                 if use_lock else contextlib.nullcontext())
        with guard:
            if state["compiled"]:
                return orig_fn(*args, **kwargs)
            with _observe_persistent_cache_keys(observe_dir) as artifacts:
                out = orig_fn(*args, **kwargs)
            if use_lock:
                cdu = _resolve_cdu(cdu_mod, require=False)
                jax_mod = getattr(cdu, "jax", None) if cdu is not None else sys.modules.get("jax")
                if jax_mod is not None and hasattr(jax_mod, "block_until_ready"):
                    jax_mod.block_until_ready(out)
            if observe_dir and artifacts:
                try:
                    owned = _design_artifacts(orig_fn, artifacts)
                    if owned:
                        record_disk_cached_shape(_role_marker_key(shape_key, role), artifacts=owned,
                                                 cache_dir=observe_dir, env=env, cdu_mod=cdu_mod)
                except Exception:
                    pass
            state["compiled"] = True
            if callable(on_unwrap):
                try:
                    on_unwrap(orig_fn)
                except Exception:
                    pass
            return out

    _locked_first_compile._fbc_compile_lock_wrapper = True
    _locked_first_compile._fbc_compile_lock_shape = shape_key
    _locked_first_compile._fbc_compile_lock_role = role
    _locked_first_compile._fbc_compile_lock_orig = orig_fn
    if hasattr(orig_fn, "lower"):
        _locked_first_compile.lower = orig_fn.lower
    if callable(getattr(orig_fn, "_cache_size", None)):
        _locked_first_compile._cache_size = orig_fn._cache_size
    return _locked_first_compile


def wrap_model_first_compile_lock(
    model,
    *,
    role: str,
    shape_key: object,
    cache_dir: str | None = None,
    env: Mapping[str, str] | None = None,
    cdu_mod=None,
) -> bool:
    """Install a first-dispatch wrapper and remember the canonical lock key for outer scans."""
    model_dict = getattr(model, "_model", None)
    if not isinstance(model_dict, dict) or role not in model_dict:
        return False
    fn = model_dict[role]

    def restore(orig):
        if model_dict.get(role) is wrapper_ref():
            model_dict[role] = orig

    wrapped = wrap_callable_first_compile_lock(
        fn,
        role=role,
        shape_key=shape_key,
        on_unwrap=restore,
        cache_dir=cache_dir,
        env=env,
        cdu_mod=cdu_mod,
    )
    if wrapped is fn:
        return getattr(fn, "_fbc_compile_lock_shape", None) is not None
    wrapper_ref = weakref.ref(wrapped)

    try:
        shapes_map = getattr(model, "_fbc_compile_lock_shapes", None)
        if not isinstance(shapes_map, dict):
            shapes_map = {}
            setattr(model, "_fbc_compile_lock_shapes", shapes_map)
        shapes_map[str(role)] = shape_key
        dirs_map = getattr(model, "_fbc_compile_lock_cache_dirs", None)
        if not isinstance(dirs_map, dict):
            dirs_map = {}
            setattr(model, "_fbc_compile_lock_cache_dirs", dirs_map)
        dirs_map[str(role)] = cache_dir
    except Exception:
        pass
    model_dict[role] = wrapped
    return True


# ---------------------------------------------------------------------------
# Item 1.7a: Post-step-1 background runtime compiler
# ---------------------------------------------------------------------------

def is_background_compile_enabled(
    *,
    in_campaign_loop: bool = False,
    backend: str | None = None,
    vram_gib: float | None = None,
    memory_cap: float | str | None = None,
    env: Mapping[str, str] | None = None,
    cdu_mod=None,
) -> bool:
    """Return True only when post-step-1 background compilation is permitted.

    Safety invariants:
      - Auto-disabled unless ``in_campaign_loop=True`` (NEVER runs in Tier 0/1 microbenches).
      - Always suppressed when ``BINDCRAFT_DISABLE_BG_COMPILE=1`` (or truthy).
      - Disabled on Metal and sub-18 GiB GPUs unless ``BINDCRAFT_BG_COMPILE=force``.
    """
    if not in_campaign_loop:
        return False
    if _env_is_true("BINDCRAFT_DISABLE_BG_COMPILE", env=env):
        return False
    environ = os.environ if env is None else env
    raw_mode = str(environ.get("BINDCRAFT_BG_COMPILE", "")).strip().lower()
    if raw_mode in _FALSE_ENV_VALUES:
        return False
    if raw_mode == "force":
        return True

    active_backend = backend
    if active_backend is None:
        jax_mod = getattr(cdu_mod, "jax", None) if cdu_mod is not None else sys.modules.get("jax")
        if jax_mod is not None:
            try:
                active_backend = str(jax_mod.default_backend()).lower()
            except Exception:
                active_backend = ""
    if str(active_backend or "").lower() == "metal":
        return False

    effective_vram = (
        probe_gpu_vram_gib(cdu_mod=cdu_mod, env=env, memory_cap=memory_cap)
        if vram_gib is None
        else float(vram_gib)
    )
    if 0.0 < effective_vram < 18.0:
        return False
    return True


class BackgroundRuntimeCompiler:
    """Single-worker daemon background XLA precompiler gated strictly after step 1 completes.

    Uses a dedicated ``daemon=True`` worker thread (not ``ThreadPoolExecutor``, whose
    ``atexit`` hook joins running threads) so ``close(wait=False)`` returns immediately
    without stalling process teardown.

    Tasks registered before step 1 finishes ``block_until_ready()`` are held in a
    FIFO queue and NEVER execute until ``notify_step1_complete(...)`` fires,
    preventing foreground-vs-background XLA/cuBLAS autotuner contention.
    """

    def __init__(
        self,
        *,
        in_campaign_loop: bool = False,
        enabled: bool | None = None,
        backend: str | None = None,
        vram_gib: float | None = None,
        memory_cap: float | str | None = None,
        cache_dir: str | None = None,
        env: Mapping[str, str] | None = None,
        cdu_mod=None,
    ) -> None:
        self._in_campaign_loop = bool(in_campaign_loop)
        self._cache_dir = cache_dir
        self._env = dict(env) if env is not None else None
        self._cdu_mod = cdu_mod
        if _env_is_true("BINDCRAFT_DISABLE_BG_COMPILE", env=env) or not self._in_campaign_loop:
            self._enabled = False
        elif enabled is not None:
            self._enabled = bool(enabled)
        else:
            self._enabled = is_background_compile_enabled(
                in_campaign_loop=self._in_campaign_loop,
                backend=backend,
                vram_gib=vram_gib,
                memory_cap=memory_cap,
                env=env,
                cdu_mod=cdu_mod,
            )
        self._lock = threading.Lock()
        self._cond = threading.Condition(self._lock)
        self._step1_completed = threading.Event()
        self._pending: list[tuple[tuple, Callable, bool]] = []
        self._run_queue: collections.deque[tuple[tuple, Callable, bool, contextvars.Context, concurrent.futures.Future]] = collections.deque()
        self._queued: set[tuple] = set()
        self._completed: set[tuple] = set()
        # Only unfinished work belongs in the barrier. A forced resubmission
        # reuses the task key but creates a fresh Future on every visit.
        self._futures: set[concurrent.futures.Future] = set()
        self._task_futures: dict[tuple, concurrent.futures.Future] = {}
        self._worker_thread: threading.Thread | None = None
        self._active_task_key: tuple | None = None
        self._closed = False
        self.dispatched_count = 0
        self.step1_gate_events = 0

    @property
    def enabled(self) -> bool:
        return self._enabled

    @property
    def step1_completed(self) -> bool:
        return self._step1_completed.is_set()

    @property
    def pending_count(self) -> int:
        with self._lock:
            return len(self._pending)

    def is_completed(self, task_key: tuple) -> bool:
        with self._lock:
            return task_key in self._completed

    def is_inflight(self, task_key: tuple) -> bool:
        """Return True ONLY when ``task_key`` is currently pending, queued, or actively running."""
        with self._lock:
            return task_key in self._queued

    def is_known(self, task_key: tuple) -> bool:
        with self._lock:
            return task_key in self._queued or task_key in self._completed

    def _retire_canceled_future_locked(self, fut: concurrent.futures.Future) -> None:
        if not fut.done():
            if fut.cancel():
                fut.set_running_or_notify_cancel()
        self._futures.discard(fut)

    def has_active_task(self) -> bool:
        with self._lock:
            return self._active_task_key is not None

    def has_active_or_pending(self) -> bool:
        with self._lock:
            return bool(self._pending or self._run_queue or self._active_task_key is not None)

    def _worker_loop(self) -> None:
        while True:
            with self._cond:
                while not self._run_queue and not self._closed:
                    self._cond.wait()
                if not self._run_queue and self._closed:
                    return
                task_key, fn, use_compile_lock, ctx, fut = self._run_queue.popleft()
                if self._closed or fut.cancelled():
                    self._retire_canceled_future_locked(fut)
                    self._queued.discard(task_key)
                    continue
                self._active_task_key = task_key

            result = False
            try:
                if use_compile_lock:
                    with compile_shape_lock(
                        task_key,
                        cache_dir=self._cache_dir,
                        blocking=False,
                        env=self._env,
                        cdu_mod=self._cdu_mod,
                    ) as acquired:
                        if not acquired:
                            result = False
                        else:
                            result = ctx.run(fn)
                else:
                    result = ctx.run(fn)
                completed = result is not False
                if completed:
                    with self._lock:
                        self._completed.add(task_key)
                if not fut.done():
                    fut.set_result(completed)
            except Exception as exc:
                # A strict warning filter or broken warning handler must never
                # strand this future or kill the only queue consumer.
                try:
                    warnings.warn(
                        f"Background compile ({task_key[0] if task_key else task_key}) skipped ({exc}).",
                        RuntimeWarning,
                    )
                except Exception:
                    with contextlib.suppress(Exception):
                        print(f"Background compile {task_key} skipped ({exc}).", file=sys.stderr)
                if not fut.done():
                    fut.set_result(False)
            finally:
                # Release callback closures before sleeping on the idle condition.
                del fn, ctx, result
                with self._cond:
                    self._futures.discard(fut)
                    self._active_task_key = None
                    # _queued tracks only in-flight tasks; clear unconditionally on finish so
                    # LRU-evicted shapes can be resubmitted cleanly with force_resubmit=True.
                    self._queued.discard(task_key)
                    self._cond.notify_all()

    def _ensure_worker_locked(self) -> None:
        if self._worker_thread is None or not self._worker_thread.is_alive():
            self._worker_thread = threading.Thread(
                target=self._worker_loop,
                name="fbc_bg_compile",
                daemon=True,
            )
            self._worker_thread.start()

    def _submit_locked(self, task_key: tuple, fn: Callable, use_compile_lock: bool) -> None:
        if self._closed:
            self._queued.discard(task_key)
            return
        self._ensure_worker_locked()
        ctx = contextvars.copy_context()
        fut: concurrent.futures.Future = concurrent.futures.Future()
        self._run_queue.append((task_key, fn, use_compile_lock, ctx, fut))
        self._futures.add(fut)
        self._task_futures[task_key] = fut
        self.dispatched_count += 1
        self._cond.notify()

    def submit_after_step1(
        self,
        task_key: tuple,
        fn: Callable,
        *,
        use_compile_lock: bool = True,
        force_resubmit: bool = False,
    ) -> bool:
        """Register a background compile task to run only after step 1 completes.

        Always deduplicates in-flight tasks (``_pending`` / ``_run_queue`` / active).
        When ``force_resubmit=True`` (used by the campaign loop on LRU revisits or after
        disk-cache eviction), previously completed keys may be scheduled again.
        """
        if not self._enabled:
            return False
        with self._lock:
            if self._closed or task_key in self._queued:
                return False
            if not force_resubmit and task_key in self._completed:
                return False
            self._queued.add(task_key)
            if self._step1_completed.is_set():
                self._submit_locked(task_key, fn, use_compile_lock)
            else:
                self._pending.append((task_key, fn, use_compile_lock))
        return True

    submit_once = submit_after_step1

    def cancel_pending(self, task_key: tuple) -> bool:
        """Remove an unstarted task from BOTH pre-step-1 ``_pending`` and runnable ``_run_queue``."""
        with self._cond:
            removed = False
            before_pending = len(self._pending)
            self._pending = [item for item in self._pending if item[0] != task_key]
            if len(self._pending) < before_pending:
                removed = True

            if self._run_queue:
                kept = collections.deque()
                for item in self._run_queue:
                    if item[0] == task_key:
                        removed = True
                        self._retire_canceled_future_locked(item[4])
                        self._task_futures.pop(task_key, None)
                    else:
                        kept.append(item)
                self._run_queue = kept

            if removed and self._active_task_key != task_key:
                self._queued.discard(task_key)
            return removed

    def cancel_all_pending(self) -> int:
        """Cancel all unstarted tasks across both ``_pending`` and ``_run_queue``."""
        with self._cond:
            count = len(self._pending)
            for item in self._pending:
                if self._active_task_key != item[0]:
                    self._queued.discard(item[0])
            self._pending.clear()
            while self._run_queue:
                tk, _fn, _ul, _ctx, fut = self._run_queue.popleft()
                count += 1
                self._retire_canceled_future_locked(fut)
                self._task_futures.pop(tk, None)
                if self._active_task_key != tk:
                    self._queued.discard(tk)
            return count

    def drain_and_cancel(
        self,
        task_key: tuple | None = None,
        *,
        timeout: float | None = None,
    ) -> bool:
        """Cancel unstarted task(s) from both queues and wait for any active task to finish."""
        if task_key is not None:
            self.cancel_pending(task_key)
        else:
            self.cancel_all_pending()

        deadline = None if timeout is None else (time.monotonic() + float(timeout))
        with self._cond:
            while self._active_task_key is not None:
                if task_key is not None and self._active_task_key != task_key:
                    return True
                rem = None if deadline is None else max(0.0, deadline - time.monotonic())
                if rem is not None and rem <= 0.0:
                    return False
                self._cond.wait(timeout=rem)
            return True

    def notify_step1_complete(
        self,
        result=None,
        *,
        block_until_ready_fn: Callable | None = None,
    ) -> int:
        """Open the step-1 gate after ``block_until_ready(result)`` and flush pending tasks."""
        if not self._enabled:
            return 0
        if result is not None:
            if block_until_ready_fn is not None:
                block_until_ready_fn(result)
            else:
                cdu = _resolve_cdu(self._cdu_mod, require=False)
                jax_mod = getattr(cdu, "jax", None) if cdu is not None else sys.modules.get("jax")
                if jax_mod is not None and hasattr(jax_mod, "block_until_ready"):
                    jax_mod.block_until_ready(result)
        with self._lock:
            if self._closed:
                return 0
            self._step1_completed.set()
            self.step1_gate_events += 1
            pending = list(self._pending)
            self._pending.clear()
            for task_key, fn, use_lock in pending:
                self._submit_locked(task_key, fn, use_lock)
            return len(pending)

    def reset_step1_gate(self) -> None:
        """Re-arm the step-1 gate before compiling a new unseen shape."""
        with self._lock:
            self._step1_completed.clear()

    def wait_for_task(self, task_key: tuple, timeout: float | None = None) -> bool:
        """Wait for a specific dispatched task to finish (no-op if never dispatched or done)."""
        with self._lock:
            fut = self._task_futures.get(task_key)
        if fut is None:
            return False
        concurrent.futures.wait([fut], timeout=timeout)
        return fut.done()

    def wait_all(self, timeout: float | None = None) -> None:
        """Wait for all currently active/un-canceled dispatched background compile tasks."""
        with self._lock:
            futs = [f for f in self._futures if not f.done() and not f.cancelled()]
        if futs:
            concurrent.futures.wait(futs, timeout=timeout)

    def close(self, wait: bool = False) -> None:
        """Shut down the background compiler cleanly without stalling exit when ``wait=False``."""
        with self._cond:
            self._closed = True
            for item in self._pending:
                if self._active_task_key != item[0]:
                    self._queued.discard(item[0])
            self._pending.clear()
            if not wait:
                while self._run_queue:
                    tk, _fn, _ul, _ctx, fut = self._run_queue.popleft()
                    self._retire_canceled_future_locked(fut)
                    self._task_futures.pop(tk, None)
                    if self._active_task_key != tk:
                        self._queued.discard(tk)
            worker = self._worker_thread
            self._cond.notify_all()
        if wait and worker is not None and worker.is_alive():
            worker.join()


def design_compile_key(model, length, settings, cdu, *, padded_capacity: int | None = None):
    """Canonical compile/disk-marker key for design ``grad_fn`` and ``fn`` graphs."""
    backend = cdu.jax.default_backend()

    def cap(validation):
        if str(backend).lower() == "metal":
            from . import af2_padding

            return int(af2_padding.resolve_metal_pad_limits()[0])
        if not hasattr(cdu, "_cuda_subbatch_threshold"):
            return 384
        return int(cdu._cuda_subbatch_threshold(validation_only=validation))

    graph = tuple((name, json.dumps(settings.get(name), sort_keys=True)) for name in (
        "design_algorithm", "use_rg_loss", "use_i_ptm_loss", "use_termini_distance_loss",
        "rm_template_seq_design", "rm_template_sc_design", "omit_AAs", "save_trajectory_pickle",
    ))
    opt = getattr(model, "opt", None)
    indices = opt.get("hotspot") if isinstance(opt, Mapping) else None
    index_sig = None
    if isinstance(indices, (list, tuple)):
        index_sig = (type(indices).__name__, len(indices))
    elif indices is not None:
        index_sig = (tuple(getattr(indices, "shape", ())), str(getattr(indices, "dtype", type(indices).__name__)))
    pad_cap = (
        padded_capacity
        if padded_capacity is not None
        else (
            getattr(model, "_fbc_padded_capacity", None)
            if getattr(model, "_fbc_padded_design", False)
            else None
        )
    )
    len_token = ("pad", int(pad_cap)) if pad_cap is not None else int(length)
    from . import val_scan as _val_scan

    design_graph_policy = _val_scan.resolve_design_graph_policy_signature(backend=backend)
    return ("design", "v3", graph, backend, cap(False), cap(True), getattr(model, "_target_len", None),
            len_token, bool(settings.get("use_multimer_design", True)),
            int(settings.get("num_recycles_design", 1)), index_sig, design_graph_policy)


@contextlib.contextmanager
def step1_gate_context(af_model, bg_compiler: BackgroundRuntimeCompiler | None, *, cdu_mod=None):
    """Wrap ``af_model.step`` once so ``bg_compiler`` triggers strictly after step 1 finishes."""
    if (
        bg_compiler is None
        or not getattr(bg_compiler, "enabled", False)
        or af_model is None
        or not hasattr(af_model, "step")
    ):
        yield
        return

    had_own = "step" in getattr(af_model, "__dict__", {})
    orig_attr = af_model.__dict__["step"] if had_own else None
    orig_step = getattr(af_model, "step")
    fired = {"done": False}

    def _restore() -> None:
        if had_own:
            setattr(af_model, "step", orig_attr)
        elif "step" in getattr(af_model, "__dict__", {}):
            delattr(af_model, "step")

    def _gated_step(*args, **kwargs):
        out = orig_step(*args, **kwargs)
        if not fired["done"]:
            fired["done"] = True
            _restore()
            sync_payload = (
                out,
                getattr(af_model, "aux", None),
                getattr(af_model, "_params", None),
            )
            bg_compiler.notify_step1_complete(result=sync_payload)
        return out

    setattr(af_model, "step", _gated_step)
    try:
        yield
    finally:
        _restore()


# ---------------------------------------------------------------------------
# Item 1.7a: Persistent XLA warmup entrypoint helper
# ---------------------------------------------------------------------------

@contextlib.contextmanager
def isolated_model_prep_rng(model, *, seed: int = 0, cdu_mod=None):
    """Isolate ``model.prep_inputs(...)`` from mutating global ``np.random`` or ``random``.

    ColabDesign's ``restart()`` -> ``set_seed(None)`` / ``set_seq(None)`` invokes
    ``np.random.seed(None)``, ``random.randint(...)``, and ``np.random.normal(...)``.
    When preparing a validation model on a background thread during a seeded design
    trajectory, mutating global RNG breaks ``--seed`` determinism and causes downstream
    MPNN XLA shape misses. Temporarily binding instance-level ``set_seed`` and ``set_seq``
    on the newly constructed validation model prevents any global RNG touch without
    locking or disturbing the main thread.
    """
    if model is None:
        yield
        return
    cdu = _resolve_cdu(cdu_mod, require=False)
    np_mod = getattr(cdu, "np", None) if cdu is not None else sys.modules.get("numpy")
    had_seed = "set_seed" in getattr(model, "__dict__", {})
    orig_seed_attr = model.__dict__["set_seed"] if had_seed else None
    had_seq = "set_seq" in getattr(model, "__dict__", {})
    orig_seq_attr = model.__dict__["set_seq"] if had_seq else None
    orig_set_seq = getattr(model, "set_seq", None)

    def _isolated_set_seed(req_seed=None):
        from colabdesign.shared.utils import Key
        model.key = Key(seed=int(seed) if req_seed is None else int(req_seed)).get

    def _isolated_set_seq(seq=None, mode=None, bias=None, rm_aa=None, set_state=True, **kwargs):
        if seq is None and kwargs.get("seq_init") is None and np_mod is not None:
            shape = (
                getattr(model, "_num", 1),
                getattr(model, "_len", 1),
                getattr(model, "_args", {}).get("alphabet_size", 20),
            )
            seq = np_mod.zeros(shape, dtype=np_mod.float32)
        return orig_set_seq(seq=seq, mode=mode, bias=bias, rm_aa=rm_aa, set_state=set_state, **kwargs)

    if hasattr(model, "set_seed"):
        setattr(model, "set_seed", _isolated_set_seed)
    if callable(orig_set_seq):
        setattr(model, "set_seq", _isolated_set_seq)
    try:
        yield
    finally:
        if had_seed:
            setattr(model, "set_seed", orig_seed_attr)
        elif "set_seed" in getattr(model, "__dict__", {}):
            delattr(model, "set_seed")
        if had_seq:
            setattr(model, "set_seq", orig_seq_attr)
        elif "set_seq" in getattr(model, "__dict__", {}):
            delattr(model, "set_seq")


def _make_abstract_sds(jax_mod, shape, dtype, *, dev=None):
    """Build a ``jax.ShapeDtypeStruct`` optionally pinned to ``SingleDeviceSharding(dev)``."""
    sharding_mod = getattr(jax_mod, "sharding", None)
    sds_sharding = (
        sharding_mod.SingleDeviceSharding(dev)
        if dev is not None and sharding_mod is not None and hasattr(sharding_mod, "SingleDeviceSharding")
        else None
    )
    norm_shape = tuple(int(d) for d in shape)
    if sds_sharding is not None:
        return jax_mod.ShapeDtypeStruct(norm_shape, dtype, sharding=sds_sharding)
    return jax_mod.ShapeDtypeStruct(norm_shape, dtype)


def _abstract_prng_key_spec(jax_mod, *, batch: int | None = None, stacked: int | None = None, dev=None):
    """Build abstract PRNG key ``ShapeDtypeStruct`` via ``jax.eval_shape`` (zero device ops).

    Pure host abstract trace: never dispatches kernels to CPU or GPU even when
    ``JAX_PLATFORMS=cuda`` excludes the CPU backend completely.
    """
    if stacked is not None:
        n = max(1, int(stacked))
        k_spec = jax_mod.eval_shape(lambda: jax_mod.random.PRNGKey(0))
        return _make_abstract_sds(jax_mod, (n,) + tuple(k_spec.shape), k_spec.dtype, dev=dev)
    if batch is not None:
        n = max(1, int(batch))
        k_spec = jax_mod.eval_shape(
            lambda: jax_mod.random.split(jax_mod.random.split(jax_mod.random.PRNGKey(0))[1], n)
        )
        return _make_abstract_sds(jax_mod, k_spec.shape, k_spec.dtype, dev=dev)
    k_spec = jax_mod.eval_shape(lambda: jax_mod.random.PRNGKey(0))
    return _make_abstract_sds(jax_mod, k_spec.shape, k_spec.dtype, dev=dev)


def _build_abstract_initial_recycle_state(model, cdu, dev):
    """Build pure-abstract ``(prev_dict, init_atom_pos)`` matching ``_build_initial_recycle_state``.

    Uses ``jax.ShapeDtypeStruct`` with ``SingleDeviceSharding(dev)`` so background
    lowering performs zero ``jnp.zeros`` / ``jnp.asarray`` / ``jax.device_put`` calls.
    Falls back to ``cdu._build_initial_recycle_state`` only when explicitly monkeypatched
    in unit tests or when ``residue_index`` is absent on a mock model.
    """
    build_fn = getattr(cdu, "_build_initial_recycle_state", None)
    inputs = getattr(model, "_inputs", None) or {}
    is_stock_builder = (
        type(build_fn).__name__ == "function"
        and getattr(build_fn, "__module__", "") == "functions.colabdesign_utils"
    )
    if (not is_stock_builder and callable(build_fn)) or "residue_index" not in inputs:
        return cdu._build_initial_recycle_state(model, dev)

    jax_mod = cdu.jax
    f32 = cdu.jnp.float32
    a = getattr(model, "_args", None) or {}
    L = int(inputs["residue_index"].shape[0])
    use_dgram = bool(a.get("use_dgram", False))
    prev = {
        "prev_msa_first_row": _make_abstract_sds(jax_mod, (L, 256), f32, dev=dev),
        "prev_pair": _make_abstract_sds(jax_mod, (L, L, 128), f32, dev=dev),
        "prev_pos": _make_abstract_sds(jax_mod, (L, 37, 3), f32, dev=dev),
    }
    if use_dgram:
        prev["prev_dgram"] = _make_abstract_sds(jax_mod, (L, L, 64), f32, dev=dev)

    batch = inputs.get("batch")
    batch_pos_shape = None
    if batch is not None and "all_atom_positions" in batch:
        raw_pos = batch["all_atom_positions"]
        batch_pos_shape = tuple(int(d) for d in getattr(raw_pos, "shape", cdu.np.asarray(raw_pos).shape))
    if a.get("use_initial_guess") and batch_pos_shape is not None:
        prev["prev_pos"] = _make_abstract_sds(jax_mod, batch_pos_shape, f32, dev=dev)

    init_atom_pos = None
    if a.get("use_initial_atom_pos"):
        if batch_pos_shape is not None:
            init_atom_pos = _make_abstract_sds(jax_mod, batch_pos_shape, f32, dev=dev)
        else:
            init_atom_pos = prev["prev_pos"]
    return prev, init_atom_pos


def _normalize_precompile_opt(opt: Mapping, *, role: str, cdu) -> dict:
    """Return a copy of ``opt`` normalized identically to ``_normalize_device_inputs`` / ``predict()``."""
    from . import af2_padding

    copy_fn = getattr(cdu, "copy_dict", None)
    out = copy_fn(opt) if callable(copy_fn) else dict(opt)
    if role == "fn":
        # Match ColabDesign _af_design.predict() defaults so HLO & XLA persistent cache keys match byte-for-byte.
        out["hard"] = 1.0
        out["soft"] = 0.0
        out["temp"] = 1.0
        out["dropout"] = False
        out["pssm_hard"] = True
    af2_padding.normalize_design_opt_scalars(out)
    return out


def precompile_af_model_fn(
    model,
    *,
    role: str = "fn",
    shape_key: object = None,
    cache_dir: str | None = None,
    blocking: bool = True,
    record_marker: bool = True,
    skip_if_disk_cached: bool = False,
    require_persisted: bool = False,
    cdu_mod=None,
) -> bool:
    """Lower and XLA-compile ``model._model[role]`` into persistent cache without mutating RNG/aux.

    Publishes ``mark_model_fn_unpromoted(model, role)`` inside ``_bg_trace_guard()`` so no
    concurrent ``clear_jax_staging_caches()`` call can interleave before unpromoted protection
    is visible. Records a verified v2 disk marker ONLY for exact persistent cache keys
    read-hit or written by THIS thread's compilation (never directory-wide diffing).
    """
    cdu = _resolve_cdu(cdu_mod)
    model_dict = getattr(model, "_model", None)
    if not isinstance(model_dict, dict) or role not in model_dict:
        return False
    model_params_list = getattr(model, "_model_params", None) or ()
    if not model_params_list:
        return False
    from . import val_scan as _val_scan

    use_val_scan = (
        str(role) == "fn"
        and _val_scan.can_use_single_trunk_scan(
            model,
            False,
            (getattr(model, "_args", None) or {}).get("recycle_mode", "last"),
            int((getattr(model, "opt", None) or {}).get("num_recycles", 0)),
            cdu_mod=cdu,
        )
    )
    target_fn = model_dict[role]
    raw_fn = getattr(target_fn, "_fbc_compile_lock_orig", target_fn)
    lower_fn = getattr(raw_fn, "lower", None)
    if not use_val_scan and not callable(lower_fn):
        return False

    resolved_cache = resolve_xla_cache_dir(cache_dir=cache_dir, cdu_mod=cdu)
    if require_persisted and not resolved_cache:
        return False
    from . import af2_kernels_pallas as _pallas_mod

    if str(role) == "fn":
        _pallas_mod.raise_if_strict_after_runtime_disable(
            validation_only=_val_scan.is_validation_only_model(model)
        )
    effective_shape_key = shape_key
    lock_key = (str(role), effective_shape_key if effective_shape_key is not None else id(raw_fn))
    marker_key = _role_marker_key(effective_shape_key, role)
    with compile_shape_lock(lock_key, cache_dir=cache_dir, blocking=blocking, cdu_mod=cdu) as acquired:
        if not acquired:
            return False
        already_persisted = bool(
            marker_key is not None
            and resolved_cache
            and has_disk_cached_shape(marker_key, cache_dir=resolved_cache, cdu_mod=cdu)
        )
        if skip_if_disk_cached and already_persisted:
            return True

        observed_artifacts: Any = []
        compiled_fn = raw_fn
        fallback_occurred = False
        with _bg_trace_guard():
            jax_runtime_err = getattr(getattr(cdu.jax, "errors", None), "JaxRuntimeError", None)
            val_cueq_permissive = (
                str(role) == "fn"
                and jax_runtime_err is not None
                and _pallas_mod.active_validation_tri_mul_backend() == "val_cueq"
                and not _pallas_mod.active_validation_strict_backend()
            )
            if use_val_scan:
                model_args = getattr(model, "_args", None)
                had_shuffle_first = isinstance(model_args, dict) and "shuffle_first" in model_args
                prev_shuffle_first = model_args.get("shuffle_first") if had_shuffle_first else None
                if isinstance(model_args, dict):
                    model_args["shuffle_first"] = False
                try:
                    (
                        params_copy,
                        model_params_0,
                        shared_inputs,
                        init_prev,
                        dummy_keys_arr,
                        is_static_empty,
                        extra_msa_ctx,
                    ) = _val_scan.build_validation_scan_precompile_args(model, cdu_mod=cdu)
                    scan_static_no_dropout = _val_scan.resolve_validation_static_no_dropout(
                        model, shared_inputs
                    )
                    bundle, bundle_cache_sig = _val_scan.get_or_build_validation_scan_bundle(
                        model,
                        is_static_empty=is_static_empty,
                        static_no_dropout=scan_static_no_dropout,
                        shape_key=effective_shape_key,
                        cache_dir=resolved_cache,
                        cdu_mod=cdu,
                    )
                    raw_scan_fn = getattr(
                        bundle["predict_fn"], "_fbc_compile_lock_orig", bundle["predict_fn"]
                    )
                    scan_lower_fn = getattr(raw_scan_fn, "lower", None)
                    if not callable(scan_lower_fn):
                        return False
                    compiled_fn = raw_scan_fn
                    seq_before = _pallas_mod.val_cueq_dispatch_seq()
                    val_ln_scan_ctx = _val_scan._cuda_ln_val_ctx(
                        _val_scan.is_validation_only_model(model)
                    )
                    with extra_msa_ctx, val_ln_scan_ctx, _observe_persistent_cache_keys(resolved_cache) as obs_keys:
                        if val_cueq_permissive:
                            try:
                                scan_lower_fn(
                                    params_copy,
                                    model_params_0,
                                    shared_inputs,
                                    init_prev,
                                    dummy_keys_arr,
                                ).compile()
                                if _pallas_mod.val_cueq_dispatch_seq() > seq_before:
                                    bundle["_fbc_staged_val_cueq"] = True
                            except jax_runtime_err as exc:
                                staged = _val_scan._model_can_stage_val_cueq(model) and (
                                    bool(bundle.get("_fbc_staged_val_cueq"))
                                    or _pallas_mod.val_cueq_dispatch_seq() > seq_before
                                )
                                if not staged:
                                    raise
                                reason = f"val_cueq XLA precompile failed ({exc!r})"
                                warnings.warn(
                                    f"{reason}; disabling val_cueq and precompiling PG4 validation scan.",
                                    RuntimeWarning,
                                )
                                _pallas_mod.disable_val_cueq_on_runtime_error(reason)
                                fallback_occurred = True
                                effective_shape_key = _recompute_shape_key_after_val_cueq_fallback(
                                    shape_key,
                                    new_val_tm=_pallas_mod.active_validation_tri_mul_backend(),
                                )
                                lock_shapes = getattr(model, "_fbc_compile_lock_shapes", None)
                                if isinstance(lock_shapes, dict) and role in lock_shapes:
                                    lock_shapes[role] = effective_shape_key
                                scan_cache = getattr(model, "_model", {}).get("_fbc_single_trunk_scan_cache")
                                if isinstance(scan_cache, dict):
                                    scan_cache.pop(bundle_cache_sig, None)
                                bundle, _ = _val_scan.get_or_build_validation_scan_bundle(
                                    model,
                                    is_static_empty=is_static_empty,
                                    static_no_dropout=scan_static_no_dropout,
                                    shape_key=effective_shape_key,
                                    cache_dir=resolved_cache,
                                    cdu_mod=cdu,
                                )
                                raw_scan_fn = getattr(
                                    bundle["predict_fn"], "_fbc_compile_lock_orig", bundle["predict_fn"]
                                )
                                compiled_fn = raw_scan_fn
                                obs_keys.clear()
                                raw_scan_fn.lower(
                                    params_copy,
                                    model_params_0,
                                    shared_inputs,
                                    init_prev,
                                    dummy_keys_arr,
                                ).compile()
                        else:
                            scan_lower_fn(
                                params_copy,
                                model_params_0,
                                shared_inputs,
                                init_prev,
                                dummy_keys_arr,
                            ).compile()
                        observed_artifacts = obs_keys
                    # Publish unpromoted status BEFORE releasing _bg_trace_guard() against the
                    # actual val_scan bundle["predict_fn"] so foreground predict() promotes it cleanly.
                    mark_model_fn_unpromoted(
                        model,
                        role,
                        target_dict=bundle,
                        target_key="predict_fn",
                    )
                finally:
                    if isinstance(model_args, dict):
                        if had_shuffle_first:
                            model_args["shuffle_first"] = prev_shuffle_first
                        else:
                            model_args.pop("shuffle_first", None)
            else:
                jax_mod = cdu.jax
                dev = jax_mod.devices()[0]
                inputs_copy = dict(getattr(model, "_inputs", {}) or {})
                inputs_copy["opt"] = _normalize_precompile_opt(getattr(model, "opt", {}) or {}, role=role, cdu=cdu)
                if "prev" not in inputs_copy:
                    prev, init_atom_pos = _build_abstract_initial_recycle_state(model, cdu, dev)
                    inputs_copy["prev"] = prev
                    if getattr(model, "_args", {}).get("use_initial_atom_pos") and init_atom_pos is not None:
                        inputs_copy["initial_atom_pos"] = init_atom_pos

                params_copy = dict(getattr(model, "_params", {}) or {})
                if "seq" in params_copy:
                    seq_val = params_copy["seq"]
                    seq_shape = tuple(
                        int(d) for d in getattr(seq_val, "shape", cdu.np.asarray(seq_val).shape)
                    )
                    params_copy["seq"] = _make_abstract_sds(jax_mod, seq_shape, cdu.jnp.float32, dev=dev)

                from .af2_loss_patches import prepare_static_empty_extra_msa_call

                call_inputs, _, extra_msa_ctx = prepare_static_empty_extra_msa_call(cdu, model, inputs_copy)
                dummy_key = _abstract_prng_key_spec(jax_mod, dev=dev)
                is_val_fn_role = (
                    str(role) == "fn" and _val_scan.is_validation_only_model(model)
                )
                static_no_dropout_single = False
                if is_val_fn_role:
                    _val_scan._sync_single_pass_val_policy(model)
                    target_fn = model._model[role]
                    raw_fn = getattr(target_fn, "_fbc_compile_lock_orig", target_fn)
                    lower_fn = getattr(raw_fn, "lower", None)
                    if not callable(lower_fn):
                        return False
                    static_no_dropout_single = _val_scan.resolve_validation_static_no_dropout(
                        model, call_inputs
                    )
                    if static_no_dropout_single:
                        call_inputs = dict(call_inputs)
                        call_inputs["_fbc_static_dropout_off"] = None
                compiled_fn = raw_fn
                from . import af2_graph_patches as _af2_gp_rl

                dropout_ctx = (
                    _af2_gp_rl.static_dropout_off_context(True)
                    if static_no_dropout_single
                    else contextlib.nullcontext()
                )
                val_ln_ctx = _val_scan._cuda_ln_val_ctx(is_val_fn_role)
                seq_before = _pallas_mod.val_cueq_dispatch_seq()
                with extra_msa_ctx, dropout_ctx, val_ln_ctx, _observe_persistent_cache_keys(resolved_cache) as obs_keys:
                    if val_cueq_permissive:
                        try:
                            lower_fn(params_copy, model_params_list[0], call_inputs, dummy_key).compile()
                            if _pallas_mod.val_cueq_dispatch_seq() > seq_before:
                                model._fbc_single_staged_val_cueq = True
                        except jax_runtime_err as exc:
                            staged = _val_scan._model_can_stage_val_cueq(model) and (
                                bool(getattr(model, "_fbc_single_staged_val_cueq", False))
                                or _pallas_mod.val_cueq_dispatch_seq() > seq_before
                            )
                            if not staged:
                                raise
                            reason = f"val_cueq XLA precompile failed ({exc!r})"
                            warnings.warn(
                                f"{reason}; disabling val_cueq and precompiling PG4 validation fn.",
                                RuntimeWarning,
                            )
                            _pallas_mod.disable_val_cueq_on_runtime_error(reason)
                            fallback_occurred = True
                            effective_shape_key = _recompute_shape_key_after_val_cueq_fallback(
                                shape_key,
                                new_val_tm=_pallas_mod.active_validation_tri_mul_backend(),
                            )
                            lock_shapes = getattr(model, "_fbc_compile_lock_shapes", None)
                            if isinstance(lock_shapes, dict) and role in lock_shapes:
                                lock_shapes[role] = effective_shape_key
                            _val_scan._refresh_model_fwd_callables_for_pg4(model)
                            model._fbc_single_staged_val_cueq = False
                            _val_scan._sync_single_pass_val_policy(model)
                            refreshed_fn = model._model[role]
                            refreshed_raw = getattr(refreshed_fn, "_fbc_compile_lock_orig", refreshed_fn)
                            compiled_fn = refreshed_raw
                            obs_keys.clear()
                            refreshed_raw.lower(
                                params_copy, model_params_list[0], call_inputs, dummy_key
                            ).compile()
                    else:
                        lower_fn(params_copy, model_params_list[0], call_inputs, dummy_key).compile()
                        if str(role) == "fn" and _pallas_mod.val_cueq_dispatch_seq() > seq_before:
                            model._fbc_single_staged_val_cueq = True
                    observed_artifacts = obs_keys
                # Publish unpromoted status BEFORE releasing _bg_trace_guard() so no staging-cache
                # prune can interleave between lower().compile() returning and marking the role.
                mark_model_fn_unpromoted(model, role)

        if fallback_occurred:
            marker_key = _role_marker_key(effective_shape_key, role)
            already_persisted = bool(
                marker_key is not None
                and resolved_cache
                and has_disk_cached_shape(marker_key, cache_dir=resolved_cache, cdu_mod=cdu)
            )
        if observed_artifacts:
            observed_artifacts = _owned_cache_artifacts(compiled_fn, observed_artifacts)
        persisted_now = False
        if record_marker and marker_key is not None and resolved_cache and observed_artifacts:
            marker = record_disk_cached_shape(
                marker_key,
                artifacts=observed_artifacts,
                cache_dir=resolved_cache,
                cdu_mod=cdu,
            )
            persisted_now = marker is not None
        elif observed_artifacts and resolved_cache:
            persisted_now = True

        if require_persisted:
            return bool(persisted_now or already_persisted)
        return True


def precompile_val_binder_background(
    length: int,
    advanced_settings: Mapping[str, object],
    multimer_validation: bool,
    *,
    validation_runtime=None,
    cache_dir: str | None = None,
    cdu_mod=None,
) -> bool:
    """Precompile monomer validation ``fn`` for ``length`` on a resident ``validation_runtime``.

    Overlaps monomer model preparation, tracing, and XLA compilation with foreground AF2
    design (strictly CPU-side ``lower().compile()``) so ``predict_binder_alone`` hits a
    warm compiled bucket without foreground compile stalls.
    """
    if validation_runtime is None or _env_is_true("BINDCRAFT_DISABLE_BG_MONOMER_COMPILE"):
        return False
    cdu = _resolve_cdu(cdu_mod)
    get_bm = getattr(validation_runtime, "get_binder_model", None)
    if not callable(get_bm):
        return False
    try:
        sig = inspect.signature(get_bm)
        supports_isolate = (
            "isolate_rng" in sig.parameters
            or any(p.kind == inspect.Parameter.VAR_KEYWORD for p in sig.parameters.values())
        )
    except (TypeError, ValueError):
        supports_isolate = False
    if not supports_isolate:
        return False
    has_warm_bm = getattr(validation_runtime, "has_warm_binder", None)
    if callable(has_warm_bm):
        try:
            if has_warm_bm(int(length)):
                return True
        except Exception:
            pass
    adv = dict(advanced_settings)
    with _bg_trace_guard():
        bm = get_bm(int(length), adv, bool(multimer_validation), isolate_rng=True)
    actual_pad_cap = getattr(bm, "_fbc_padded_capacity", None)
    binder_key = build_val_binder_shape_key(
        int(length),
        adv,
        bool(multimer_validation),
        padded_capacity=actual_pad_cap,
        cdu_mod=cdu,
    )
    return precompile_af_model_fn(
        bm,
        role="fn",
        shape_key=binder_key,
        cache_dir=cache_dir,
        blocking=False,
        skip_if_disk_cached=False,
        cdu_mod=cdu,
    )


def precompile_val_complex_background(
    starting_pdb: str,
    chain: str,
    length: int,
    advanced_settings: Mapping[str, object],
    multimer_validation: bool,
    *,
    validation_runtime=None,
    shape_key: object = None,
    cache_dir: str | None = None,
    include_monomer: bool = True,
    include_mpnn: bool = True,
    cdu_mod=None,
) -> bool:
    """Precompile complex validation (plus monomer & MPNN when resident) without mutating global RNG.

    - When ``validation_runtime`` is provided (standard resident runtime path), prepares and compiles
      complex validation directly on the shared runtime (even when a disk marker exists, overlapping
      model prep + Python tracing + XLA disk deserialization off the foreground critical path),
      then best-effort precompiles the matching monomer validation bucket and ProteinMPNN shape
      during the remaining design window.
      Refuses to retry without RNG isolation if a custom runtime lacks ``isolate_rng``.
    - When ``validation_runtime is None`` (transient/fallback path), compiles via a transient
      ``ValidationModelRuntime(max_cached_lengths=1)`` ONLY when persistent XLA caching is
      enabled and ``shape_key`` is not already verified on disk, then immediately releases it.
    """
    cdu = _resolve_cdu(cdu_mod)
    key = shape_key or build_val_complex_shape_key(
        starting_pdb, chain, length, advanced_settings, multimer_validation, cdu_mod=cdu
    )
    adv = dict(advanced_settings)

    if validation_runtime is not None:
        get_cm = getattr(validation_runtime, "get_complex_model", None)
        if not callable(get_cm):
            return False
        try:
            sig = inspect.signature(get_cm)
            supports_isolate = (
                "isolate_rng" in sig.parameters
                or any(p.kind == inspect.Parameter.VAR_KEYWORD for p in sig.parameters.values())
            )
        except (TypeError, ValueError):
            supports_isolate = False
        if not supports_isolate:
            warnings.warn(
                "Skipping background validation prep because validation_runtime.get_complex_model "
                "does not support isolate_rng=True.",
                RuntimeWarning,
            )
            return False
        with _bg_trace_guard():
            cm = get_cm(
                starting_pdb, chain, starting_pdb, int(length), adv, bool(multimer_validation),
                isolate_rng=True,
            )
        actual_pad_cap = getattr(cm, "_fbc_padded_capacity", None)
        if shape_key is not None and not _val_shape_key_matches_model_capacity(
            shape_key, length=int(length), actual_pad_cap=actual_pad_cap
        ):
            warnings.warn(
                f"Rejecting background validation precompile: supplied shape_key={shape_key!r} "
                f"does not match prepared model capacity {actual_pad_cap!r} (length={int(length)}).",
                RuntimeWarning,
            )
            return False
        eff_key = shape_key or build_val_complex_shape_key(
            starting_pdb,
            chain,
            length,
            advanced_settings,
            multimer_validation,
            padded_capacity=actual_pad_cap,
            cdu_mod=cdu,
        )
        ok_complex = precompile_af_model_fn(
            cm,
            role="fn",
            shape_key=eff_key,
            cache_dir=cache_dir,
            blocking=False,
            skip_if_disk_cached=False,
            cdu_mod=cdu,
        )
        if ok_complex and include_monomer:
            try:
                precompile_val_binder_background(
                    int(length),
                    adv,
                    bool(multimer_validation),
                    validation_runtime=validation_runtime,
                    cache_dir=cache_dir,
                    cdu_mod=cdu,
                )
            except Exception as exc:
                warnings.warn(
                    f"Background monomer validation precompile skipped ({exc}).",
                    RuntimeWarning,
                )
        if ok_complex and include_mpnn and bool(adv.get("enable_mpnn", True)):
            t_len = getattr(cm, "_target_len", None)
            if t_len and int(t_len) > 0:
                try:
                    precompile_mpnn_background(
                        int(t_len),
                        int(length),
                        adv,
                        cache_dir=cache_dir,
                        cdu_mod=cdu,
                    )
                except Exception as exc:
                    warnings.warn(
                        f"Background MPNN precompile skipped ({exc}).",
                        RuntimeWarning,
                    )
        return ok_complex

    # Transient (validation_runtime=None) path: only precompile if persistent XLA caching is active.
    from . import af2_kernels_pallas as _pallas_mod

    _pallas_mod.raise_if_strict_after_runtime_disable(validation_only=True)
    resolved_cache = resolve_xla_cache_dir(cache_dir=cache_dir, cdu_mod=cdu)
    if not resolved_cache:
        return False
    tmp_vr = cdu.ValidationModelRuntime(max_cached_lengths=1)
    try:
        try:
            _, resolved_cap, resolved_padded = tmp_vr.resolve_complex_capacity(
                starting_pdb, chain, int(length)
            )
            expected_uncached_cap = int(resolved_cap) if resolved_padded else None
        except Exception:
            expected_uncached_cap = None
        if shape_key is not None and not _val_shape_key_matches_model_capacity(
            shape_key, length=int(length), actual_pad_cap=expected_uncached_cap
        ):
            warnings.warn(
                f"Rejecting uncached background validation precompile: supplied shape_key={shape_key!r} "
                f"does not match expected capacity {expected_uncached_cap!r} (length={int(length)}).",
                RuntimeWarning,
            )
            return False
        if shape_key is None:
            key = build_val_complex_shape_key(
                starting_pdb,
                chain,
                length,
                advanced_settings,
                multimer_validation,
                padded_capacity=expected_uncached_cap,
                cdu_mod=cdu,
            )
        if has_disk_cached_shape(key, cache_dir=resolved_cache, cdu_mod=cdu):
            return True
        with _bg_trace_guard():
            cm = tmp_vr.get_complex_model(
                starting_pdb, chain, starting_pdb, int(length), adv, bool(multimer_validation),
                isolate_rng=True,
            )
        actual_pad_cap = getattr(cm, "_fbc_padded_capacity", None)
        if shape_key is not None and not _val_shape_key_matches_model_capacity(
            shape_key, length=int(length), actual_pad_cap=actual_pad_cap
        ):
            warnings.warn(
                f"Rejecting uncached background validation precompile: supplied shape_key={shape_key!r} "
                f"does not match prepared model capacity {actual_pad_cap!r} (length={int(length)}).",
                RuntimeWarning,
            )
            return False
        eff_key = shape_key or build_val_complex_shape_key(
            starting_pdb,
            chain,
            length,
            advanced_settings,
            multimer_validation,
            padded_capacity=actual_pad_cap,
            cdu_mod=cdu,
        )
        return precompile_af_model_fn(
            cm,
            role="fn",
            shape_key=eff_key,
            cache_dir=resolved_cache,
            blocking=False,
            skip_if_disk_cached=True,
            cdu_mod=cdu,
        )
    finally:
        tmp_vr.invalidate(hard_reset=False)


def _write_synthetic_two_chain_pdb(path: str, target_len: int, binder_len: int) -> None:
    """Write a minimal valid 2-chain backbone PDB (N, CA, C, O) for MPNN shape warmup."""
    atoms = (
        ("N", 0.0, 0.0, 0.0),
        ("CA", 1.458, 0.0, 0.0),
        ("C", 2.009, 1.420, 0.0),
        ("O", 1.251, 2.390, 0.0),
    )
    serial = 1
    lines: list[str] = []
    for chain_id, n_res, z_off in (("A", max(1, int(target_len)), 0.0), ("B", max(1, int(binder_len)), 12.0)):
        for res_idx in range(1, n_res + 1):
            x_base = float(res_idx) * 3.8
            for atom_name, dx, dy, dz in atoms:
                lines.append(
                    f"ATOM  {serial:5d}  {atom_name:<3s} ALA {chain_id}{res_idx:4d}    "
                    f"{x_base + dx:8.3f}{dy:8.3f}{z_off + dz:8.3f}  1.00 50.00           {atom_name[0]:>2s}\n"
                )
                serial += 1
        lines.append("TER\n")
    lines.append("END\n")
    with open(path, "w", encoding="utf-8") as fh:
        fh.writelines(lines)


def _build_synthetic_mpnn_jit_inputs(
    mpnn_model,
    target_len: int,
    binder_len: int,
    advanced_settings: Mapping[str, object],
    *,
    cdu,
    mutate_model: bool = False,
) -> tuple[dict, bool, int]:
    """Build synthetic MPNN JIT inputs matching ``_patched_sample_parallel`` shapes/dtypes.

    When ``mutate_model=False`` (background precompile path), constructs inputs strictly
    on local NumPy buffers via ``prep_pdb`` without touching ``mpnn_model._inputs`` so
    concurrent foreground calls remain race-free. Applies active MPNN padding buckets.
    """
    from . import mpnn_patches

    t_len = max(1, int(target_len))
    b_len = max(1, int(binder_len))
    omit_aas = advanced_settings.get("omit_AAs") or None
    np_mod = cdu.np

    with tempfile.TemporaryDirectory(prefix="fbc_mpnn_warmup_") as tmp_dir:
        syn_pdb = os.path.join(tmp_dir, "synthetic_complex.pdb")
        _write_synthetic_two_chain_pdb(syn_pdb, t_len, b_len)
        if mutate_model and callable(getattr(mpnn_model, "prep_inputs", None)):
            mpnn_patches.prepare_mpnn_inputs(
                mpnn_model,
                pdb_filename=syn_pdb,
                chain="A,B",
                fix_pos="A",
                rm_aa=omit_aas,
            )
            inputs_dict = dict(getattr(mpnn_model, "_inputs", {}) or {})
            tied_lengths = bool(getattr(mpnn_model, "_tied_lengths", False))
        elif callable(getattr(mpnn_model, "prep_inputs", None)):
            from colabdesign.af.alphafold.common import residue_constants
            from colabdesign.af.prep import prep_pdb

            pdb = prep_pdb(syn_pdb, "A,B", ignore_missing=True)
            atom_idx = tuple(residue_constants.atom_order[k] for k in ("N", "CA", "C", "O"))
            lengths_list = list(pdb["lengths"])
            n_tot = int(sum(lengths_list))
            chain_idx = np_mod.concatenate([[idx] * l for idx, l in enumerate(lengths_list)])
            inputs_dict = {
                "X": pdb["batch"]["all_atom_positions"][:, atom_idx],
                "mask": pdb["batch"]["all_atom_mask"][:, 1],
                "S": pdb["batch"]["aatype"],
                "residue_idx": pdb["residue_index"],
                "chain_idx": chain_idx,
                "lengths": np_mod.array(lengths_list),
                "bias": np_mod.zeros((n_tot, 20)),
                "fix_pos": np_mod.arange(int(lengths_list[0]), dtype=np_mod.int64),
            }
            tied_lengths = False
        else:
            n_tot = t_len + b_len
            inputs_dict = {
                "X": np_mod.zeros((n_tot, 4, 3), dtype=np_mod.float64),
                "mask": np_mod.ones((n_tot,), dtype=np_mod.float64),
                "S": np_mod.zeros((n_tot,), dtype=np_mod.int64),
                "residue_idx": np_mod.concatenate([
                    np_mod.arange(t_len, dtype=np_mod.int64),
                    np_mod.arange(b_len, dtype=np_mod.int64) + t_len + 50,
                ]),
                "chain_idx": np_mod.concatenate([
                    np_mod.zeros(t_len, dtype=np_mod.int64),
                    np_mod.ones(b_len, dtype=np_mod.int64),
                ]),
                "lengths": np_mod.array([t_len, b_len], dtype=np_mod.int64),
                "bias": np_mod.zeros((n_tot, 20), dtype=np_mod.float64),
                "fix_pos": np_mod.arange(t_len, dtype=np_mod.int64),
            }
            tied_lengths = False

    if getattr(mpnn_model, "_fbc_mpnn_setup_applied", False):
        prep_jit = getattr(mpnn_patches, "_prepare_jit_inputs_with_static_fix_mask", None)
        if callable(prep_jit):
            inputs_dict = prep_jit(inputs_dict)
        real_len = mpnn_patches._infer_length(inputs_dict)
        if real_len is not None and not tied_lengths:
            cfg, _, _ = mpnn_patches._live_model_config(mpnn_model)
            k_nbrs = int(cfg.get("k_neighbors", 64))
            cap, pad_active = mpnn_patches.resolve_mpnn_capacity(real_len, k_neighbors=k_nbrs)
            if pad_active and cap > real_len:
                padded_I = mpnn_patches._pad_mpnn_jit_inputs(
                    inputs_dict, real_len=real_len, capacity=cap, k_neighbors=k_nbrs
                )
                if padded_I is not None:
                    inputs_dict = padded_I

    eff_len = int(mpnn_patches._infer_length(inputs_dict) or (t_len + b_len))
    return inputs_dict, tied_lengths, eff_len


def build_mpnn_shape_key(
    eff_len: int,
    batch: int,
    advanced_settings: Mapping[str, object],
    *,
    backend: str | None = None,
    cdu_mod=None,
) -> tuple:
    """Return the canonical lock & XLA disk-cache signature for ProteinMPNN ``_sample_parallel``."""
    if backend is None:
        cdu = _resolve_cdu(cdu_mod)
        backend_str = str(cdu.jax.default_backend()).lower()
    else:
        backend_str = str(backend).lower()
    return (
        "mpnn_sample",
        backend_str,
        int(eff_len),
        max(1, int(batch)),
        float(advanced_settings.get("backbone_noise", 0.0)),
        str(advanced_settings.get("model_path", "")),
        str(advanced_settings.get("mpnn_weights", "")),
    )


def _build_mpnn_dummy_keys(jax_mod, batch: int):
    """Build abstract PRNG keys via ``jax.eval_shape`` so lowering launches zero device kernels."""
    return _abstract_prng_key_spec(jax_mod, batch=batch)


def preload_mpnn_model(
    advanced_settings: Mapping[str, object],
    *,
    cache_dir: str | None = None,
    cdu_mod=None,
) -> bool:
    """Synchronously construct & upgrade the resident MPNN model on the calling (main) thread.

    Must run before submitting background MPNN compilation so background compilation stays
    strictly cache-only and never saves/reseeds/restores process-global RNG concurrently with
    foreground AF2 design.
    """
    if _env_is_true("BINDCRAFT_DISABLE_BG_MPNN_COMPILE"):
        return False
    if not bool(advanced_settings.get("enable_mpnn", True)):
        return False
    if any(k not in advanced_settings for k in ("backbone_noise", "model_path", "mpnn_weights")):
        return False
    cdu = _resolve_cdu(cdu_mod, require=False)
    if cdu is None:
        return False
    if not prewarm_mpnn_model(dict(advanced_settings), cache_dir=cache_dir, blocking=True, cdu_mod=cdu):
        return False

    cache_key = (
        float(advanced_settings["backbone_noise"]),
        str(advanced_settings["model_path"]),
        str(advanced_settings["mpnn_weights"]),
        cdu.jax.default_backend(),
    )
    mpnn_lock = getattr(cdu, "_MPNN_RNG_LOCK", None) or contextlib.nullcontext()
    with mpnn_lock:
        mpnn_model = cdu._MPNN_MODEL_CACHE.get(cache_key)
    if mpnn_model is None:
        return False

    from . import mpnn_patches

    try:
        from colabdesign.mpnn import model as mpnn_model_mod

        mk_cls = getattr(mpnn_model_mod, "mk_mpnn_model", None)
    except Exception:
        mk_cls = None
    if mk_cls is not None and isinstance(mpnn_model, mk_cls):
        mpnn_patches.install_mpnn_hooks()
        mpnn_patches._ensure_instance_upgraded(mpnn_model)
        if hasattr(getattr(mpnn_model, "_model", None), "params"):
            mpnn_patches._get_device_params(mpnn_model, params_mode="device")
    return True


def precompile_mpnn_background(
    target_len: int,
    binder_len: int,
    advanced_settings: Mapping[str, object],
    *,
    cache_dir: str | None = None,
    cdu_mod=None,
) -> bool:
    """Best-effort cache-only CPU background precompile of ProteinMPNN into LRU + XLA disk cache.

    Strictly cache-only: requires the resident MPNN model to have already been constructed on
    the main thread (via ``preload_mpnn_model`` / ``prewarm_mpnn_model`` / ``mpnn_gen_sequence``)
    so background threads never invoke ``mk_mpnn_model`` or touch process-global RNG state.
    """
    if _env_is_true("BINDCRAFT_DISABLE_BG_MPNN_COMPILE"):
        return False
    if not bool(advanced_settings.get("enable_mpnn", True)):
        return False
    if any(k not in advanced_settings for k in ("backbone_noise", "model_path", "mpnn_weights")):
        return False
    t_len = int(target_len)
    b_len = int(binder_len)
    if t_len < 1 or b_len < 1:
        return False
    cdu = _resolve_cdu(cdu_mod)

    cache_key = (
        float(advanced_settings["backbone_noise"]),
        str(advanced_settings["model_path"]),
        str(advanced_settings["mpnn_weights"]),
        cdu.jax.default_backend(),
    )
    mpnn_lock = getattr(cdu, "_MPNN_RNG_LOCK", None) or contextlib.nullcontext()
    with mpnn_lock:
        mpnn_model = cdu._MPNN_MODEL_CACHE.get(cache_key)
    if mpnn_model is None or cdu._tree_has_deleted_array(getattr(mpnn_model, "_params", None)):
        return False

    from . import mpnn_patches

    try:
        from colabdesign.mpnn import model as mpnn_model_mod

        mk_cls = getattr(mpnn_model_mod, "mk_mpnn_model", None)
    except Exception:
        mk_cls = None
    if mk_cls is not None and isinstance(mpnn_model, mk_cls):
        mpnn_patches.install_mpnn_hooks()
        mpnn_patches._ensure_instance_upgraded(mpnn_model)

    sample_fn = getattr(mpnn_model, "_sample_parallel", None)
    precompile_fn = getattr(sample_fn, "precompile", None)
    if not callable(precompile_fn):
        return False

    batch = max(1, int(advanced_settings.get("num_seqs", 1) or 1))
    temperature = float(advanced_settings.get("sampling_temp", 0.1) or 0.1)
    inputs_dict, tied_lengths, eff_len = _build_synthetic_mpnn_jit_inputs(
        mpnn_model, t_len, b_len, advanced_settings, cdu=cdu, mutate_model=False
    )
    keys = _build_mpnn_dummy_keys(cdu.jax, batch)

    has_cached = getattr(sample_fn, "has_cached_key", None)
    if callable(has_cached) and has_cached(keys, inputs_dict, temperature, tied_lengths):
        return True

    backend = str(cdu.jax.default_backend()).lower()
    key = build_mpnn_shape_key(eff_len, batch, advanced_settings, backend=backend)
    resolved_cache = resolve_xla_cache_dir(cache_dir=cache_dir, cdu_mod=cdu)
    with compile_shape_lock(("mpnn_sample", key), cache_dir=cache_dir, blocking=False, cdu_mod=cdu) as acquired:
        if not acquired:
            return False
        with _bg_trace_guard(), _observe_persistent_cache_keys(resolved_cache) as obs_keys:
            precompile_fn(keys, inputs_dict, temperature, tied_lengths)
            observed_artifacts = list(obs_keys)
        if resolved_cache and observed_artifacts:
            record_disk_cached_shape(
                key,
                artifacts=observed_artifacts,
                cache_dir=resolved_cache,
                cdu_mod=cdu,
            )
    return True


def precompile_mpnn_shape(
    mpnn_model,
    target_len: int,
    binder_len: int,
    advanced_settings: Mapping[str, object],
    *,
    shape_key: object = None,
    cache_dir: str | None = None,
    blocking: bool = True,
    require_persisted: bool = False,
    cdu_mod=None,
) -> bool:
    """Lower and XLA-compile ``mpnn_model._sample_parallel`` for ``(target_len + binder_len)``."""
    cdu = _resolve_cdu(cdu_mod)
    sample_fn = getattr(mpnn_model, "_sample_parallel", None)
    lower_fn = getattr(sample_fn, "lower", None)
    if not callable(lower_fn):
        return False

    t_len = max(1, int(target_len))
    b_len = max(1, int(binder_len))
    batch = max(1, int(advanced_settings.get("num_seqs", 1) or 1))
    temperature = float(advanced_settings.get("sampling_temp", 0.1) or 0.1)
    backend = str(cdu.jax.default_backend()).lower()
    inputs_dict, tied_lengths, eff_len = _build_synthetic_mpnn_jit_inputs(
        mpnn_model, t_len, b_len, advanced_settings, cdu=cdu, mutate_model=True
    )
    sample_fn = getattr(mpnn_model, "_sample_parallel", sample_fn)
    lower_fn = getattr(sample_fn, "lower", lower_fn)
    if not callable(lower_fn):
        return False

    key = shape_key or build_mpnn_shape_key(eff_len, batch, advanced_settings, backend=backend)

    resolved_cache = resolve_xla_cache_dir(cache_dir=cache_dir, cdu_mod=cdu)
    if require_persisted and not resolved_cache:
        return False
    with compile_shape_lock(("mpnn_sample", key), cache_dir=cache_dir, blocking=blocking, cdu_mod=cdu) as acquired:
        if not acquired:
            return False
        already_persisted = bool(
            resolved_cache and has_disk_cached_shape(key, cache_dir=resolved_cache, cdu_mod=cdu)
        )
        # Foreground explicit warmup also warms PRNG split kernels into persistent XLA cache.
        _, sub_key = cdu.jax.random.split(cdu.jax.random.PRNGKey(0))
        keys = cdu.jax.random.split(sub_key, batch)
        with _bg_trace_guard(), _observe_persistent_cache_keys(resolved_cache) as obs_keys:
            lower_fn(keys, inputs_dict, temperature, tied_lengths).compile()
            observed_artifacts = list(obs_keys)

        persisted_now = False
        if resolved_cache and observed_artifacts:
            marker = record_disk_cached_shape(
                key,
                artifacts=observed_artifacts,
                cache_dir=resolved_cache,
                cdu_mod=cdu,
            )
            persisted_now = marker is not None

        if require_persisted:
            return bool(persisted_now or already_persisted)
        return True


def prewarm_mpnn_model(
    advanced_settings: dict,
    *,
    cache_dir: str | None = None,
    blocking: bool = False,
    cdu_mod=None,
) -> bool:
    """Ensure the configured ProteinMPNN model is resident in ``cdu._MPNN_MODEL_CACHE``.

    Preserves global ``np.random`` and ``random`` state around ``mk_mpnn_model(...)`` so
    calling this helper (e.g. from ``--warmup-only``) never perturbs seeded RNG state.
    """
    cdu = _resolve_cdu(cdu_mod)
    cache_key = (
        float(advanced_settings["backbone_noise"]),
        str(advanced_settings["model_path"]),
        str(advanced_settings["mpnn_weights"]),
        cdu.jax.default_backend(),
    )
    mpnn_lock = getattr(cdu, "_MPNN_RNG_LOCK", None) or contextlib.nullcontext()
    with mpnn_lock:
        existing = cdu._MPNN_MODEL_CACHE.get(cache_key)
        if existing is not None and not cdu._tree_has_deleted_array(getattr(existing, "_params", None)):
            return True
    with compile_shape_lock(("mpnn_model", cache_key), cache_dir=cache_dir, blocking=blocking, cdu_mod=cdu) as acquired:
        if not acquired:
            return False
        with mpnn_lock:
            existing = cdu._MPNN_MODEL_CACHE.get(cache_key)
            if existing is not None and not cdu._tree_has_deleted_array(getattr(existing, "_params", None)):
                return True
            construct_fn = getattr(cdu, "_construct_mpnn_model_isolated", None)
            if callable(construct_fn):
                mpnn_model = construct_fn(
                    backbone_noise=advanced_settings["backbone_noise"],
                    model_name=advanced_settings["model_path"],
                    weights=advanced_settings["mpnn_weights"],
                )
            else:
                np_state = cdu.np.random.get_state()
                py_state = random.getstate()
                try:
                    mpnn_model = cdu.mk_mpnn_model(
                        backbone_noise=advanced_settings["backbone_noise"],
                        model_name=advanced_settings["model_path"],
                        weights=advanced_settings["mpnn_weights"],
                    )
                finally:
                    cdu.np.random.set_state(np_state)
                    random.setstate(py_state)
            cdu._MPNN_MODEL_CACHE[cache_key] = mpnn_model
            return True


def select_warmup_lengths(
    lengths_cfg: Sequence[int] | None,
    *,
    explicit_lengths: Sequence[int] | None = None,
    env: Mapping[str, str] | None = None,
) -> list[int]:
    """Select deterministic representative binder lengths to pre-compile during warmup."""
    if explicit_lengths is not None:
        return sorted({int(x) for x in explicit_lengths})
    environ = os.environ if env is None else env
    raw_override = str(environ.get("BINDCRAFT_WARMUP_LENGTHS", "")).strip()
    if raw_override:
        parsed = []
        for token in raw_override.replace(";", ",").split(","):
            tok = token.strip()
            if tok:
                parsed.append(int(tok))
        if parsed:
            return sorted(set(parsed))
    if not lengths_cfg:
        return []
    lo = int(min(lengths_cfg))
    hi = int(max(lengths_cfg))
    if lo == hi:
        return [lo]
    if _env_is_true("BINDCRAFT_WARMUP_ALL_LENGTHS", env=env) or (hi - lo) <= 4:
        return list(range(lo, hi + 1))
    mid = (lo + hi) // 2
    return sorted({lo, mid, hi})


def _estimate_target_len_for_warmup(starting_pdb: str, chains: str) -> int | None:
    try:
        from . import design_workers
        res = design_workers.estimate_target_residue_count(starting_pdb, chains)
        if res and int(res) > 0:
            return int(res)
    except Exception:
        pass
    return None


def warmup_campaign_shapes(
    *,
    target_settings: dict,
    advanced_settings: dict,
    design_models: Sequence[int] = (0,),
    prediction_models: Sequence[int] = (0,),
    multimer_validation: bool = False,
    lengths: Sequence[int] | None = None,
    include_design: bool = True,
    include_validation: bool = True,
    include_mpnn: bool = True,
    allow_metal: bool = False,
    cache_dir: str | None = None,
    memory_cap: float | str | None = None,
    cdu_mod=None,
) -> dict:
    """Pre-compile design, validation, and MPNN XLA shapes into the persistent cache.

    Preserves global ``np.random`` and ``random`` state across all warmup steps and
    reports per-role completion in ``summary["ok"]`` and ``summary["incomplete_roles"]``.
    """
    cdu = _resolve_cdu(cdu_mod)
    backend = str(cdu.jax.default_backend()).lower()
    t_start = time.monotonic()
    if backend == "metal" and not allow_metal:
        print(
            "Warmup unavailable on Apple Silicon Metal: Metal backend does not support a persistent XLA disk cache.",
            file=sys.stderr,
            flush=True,
        )
        return {
            "ok": False,
            "skipped": True,
            "reason": "metal_backend_no_persistent_cache",
            "warmed_lengths": [],
            "design_grad": [],
            "design_fn": [],
            "validation_complex": [],
            "validation_binder": [],
            "mpnn": False,
            "mpnn_lengths": [],
            "mpnn_coverage": "none",
            "partial_roles": [],
            "incomplete_roles": ["metal_backend_no_persistent_cache"],
            "elapsed_s": round(time.monotonic() - t_start, 4),
        }

    resolved_cache = resolve_xla_cache_dir(cache_dir=cache_dir, cdu_mod=cdu)
    if not resolved_cache:
        print(
            "Warmup failed: persistent XLA compilation caching is disabled or unconfigured.",
            file=sys.stderr,
            flush=True,
        )
        return {
            "ok": False,
            "skipped": True,
            "reason": "persistent_cache_disabled",
            "warmed_lengths": [],
            "design_grad": [],
            "design_fn": [],
            "validation_complex": [],
            "validation_binder": [],
            "mpnn": False,
            "mpnn_lengths": [],
            "mpnn_coverage": "none",
            "partial_roles": [],
            "incomplete_roles": ["persistent_cache_disabled"],
            "elapsed_s": round(time.monotonic() - t_start, 4),
        }

    warmup_lengths = select_warmup_lengths(target_settings.get("lengths"), explicit_lengths=lengths)
    summary = {
        "ok": True,
        "skipped": False,
        "reason": None,
        "warmed_lengths": list(warmup_lengths),
        "design_grad": [],
        "design_fn": [],
        "validation_complex": [],
        "validation_binder": [],
        "mpnn": False,
        "mpnn_lengths": [],
        "mpnn_coverage": "none",
        "partial_roles": [],
        "incomplete_roles": [],
        "elapsed_s": 0.0,
    }
    starting_pdb = target_settings["starting_pdb"]
    chains = target_settings["chains"]
    hotspot = target_settings.get("target_hotspot_residues") or None
    helicity = float(advanced_settings.get("weights_helicity", 0.0) or 0.0)
    needs_design_grad = str(advanced_settings.get("design_algorithm", "4stage")) != "greedy"
    enable_mpnn = bool(advanced_settings.get("enable_mpnn", True))
    detected_target_len: int | None = None
    raw_lengths = target_settings.get("lengths")
    campaign_length_range: tuple[int, int] | None = None
    if isinstance(raw_lengths, (list, tuple)) and raw_lengths:
        try:
            campaign_length_range = (int(min(raw_lengths)), int(max(raw_lengths)))
        except (TypeError, ValueError):
            campaign_length_range = None
    live_design_slots, live_complex_slots, live_binder_slots = resolve_effective_runtime_role_slots(
        memory_cap=memory_cap,
        length_range=campaign_length_range,
        starting_pdb=starting_pdb,
        chain=chains,
        backend=backend,
        cdu_mod=cdu,
    )
    warmed_design_shapes: set[tuple] = set()
    warmed_val_complex_shapes: set[tuple] = set()
    warmed_val_binder_shapes: set[tuple] = set()

    np_state = cdu.np.random.get_state()
    py_state = random.getstate()
    try:
        for length in warmup_lengths:
            if include_design:
                try:
                    design_rt = cdu.TrajectoryDesignRuntime(
                        max_cached_lengths=live_design_slots,
                        length_range=campaign_length_range,
                    )
                except TypeError:
                    design_rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=1)
                try:
                    af_model = design_rt.prepare(
                        starting_pdb, chains, hotspot, length, 0, helicity, advanced_settings
                    )
                    if detected_target_len is None and getattr(af_model, "_target_len", None):
                        detected_target_len = int(af_model._target_len)
                    design_pad_cap = (
                        getattr(af_model, "_fbc_padded_capacity", None)
                        if getattr(af_model, "_fbc_padded_design", False)
                        else None
                    )
                    shape_base = design_compile_key(
                        af_model, length, advanced_settings, cdu, padded_capacity=design_pad_cap
                    )
                    if shape_base in warmed_design_shapes:
                        if needs_design_grad:
                            summary["design_grad"].append(int(length))
                        summary["design_fn"].append(int(length))
                    else:
                        ok_grad = True
                        if needs_design_grad:
                            ok_grad = precompile_af_model_fn(
                                af_model,
                                role="grad_fn",
                                shape_key=shape_base,
                                cache_dir=resolved_cache,
                                blocking=True,
                                require_persisted=True,
                                cdu_mod=cdu,
                            )
                            if ok_grad:
                                summary["design_grad"].append(int(length))
                        ok_fn = precompile_af_model_fn(
                            af_model,
                            role="fn",
                            shape_key=shape_base,
                            cache_dir=resolved_cache,
                            blocking=True,
                            require_persisted=True,
                            cdu_mod=cdu,
                        )
                        if ok_fn:
                            summary["design_fn"].append(int(length))
                        if ok_grad and ok_fn:
                            warmed_design_shapes.add(shape_base)
                finally:
                    design_rt.invalidate(hard_reset=False)

            if include_validation and enable_mpnn:
                try:
                    val_rt = cdu.ValidationModelRuntime(
                        max_cached_lengths=live_complex_slots,
                        max_binder_lengths=live_binder_slots,
                        length_range=campaign_length_range,
                    )
                except TypeError:
                    val_rt = cdu.ValidationModelRuntime(max_cached_lengths=1)
                try:
                    val_settings = dict(advanced_settings)
                    needs_two_chain_traj = bool(
                        val_settings.get("predict_initial_guess") or val_settings.get("predict_bigbang")
                    )
                    complex_model = None
                    if needs_two_chain_traj:
                        t_len_for_val = detected_target_len or _estimate_target_len_for_warmup(starting_pdb, chains)
                        if t_len_for_val:
                            with tempfile.TemporaryDirectory(prefix="fbc_val_warmup_") as tmp_val_dir:
                                syn_traj = os.path.join(tmp_val_dir, "synthetic_trajectory.pdb")
                                _write_synthetic_two_chain_pdb(syn_traj, t_len_for_val, int(length))
                                complex_model = val_rt.get_complex_model(
                                    starting_pdb, chains, syn_traj, length, val_settings, multimer_validation,
                                    isolate_rng=True,
                                )
                    else:
                        complex_model = val_rt.get_complex_model(
                            starting_pdb, chains, starting_pdb, length, val_settings, multimer_validation,
                            isolate_rng=True,
                        )
                    if complex_model is not None:
                        from . import val_scan as _val_scan

                        _val_scan.configure_validation_scan(complex_model, val_settings)
                        if detected_target_len is None and getattr(complex_model, "_target_len", None):
                            detected_target_len = int(complex_model._target_len)
                        val_complex_key = build_val_complex_shape_key(
                            starting_pdb,
                            chains,
                            length,
                            val_settings,
                            multimer_validation,
                            padded_capacity=getattr(complex_model, "_fbc_padded_capacity", None),
                            cdu_mod=cdu,
                        )
                        if val_complex_key in warmed_val_complex_shapes or precompile_af_model_fn(
                            complex_model,
                            role="fn",
                            shape_key=val_complex_key,
                            cache_dir=resolved_cache,
                            blocking=True,
                            require_persisted=True,
                            cdu_mod=cdu,
                        ):
                            warmed_val_complex_shapes.add(val_complex_key)
                            summary["validation_complex"].append(int(length))

                    binder_model = val_rt.get_binder_model(length, val_settings, multimer_validation)
                    from . import val_scan as _val_scan

                    _val_scan.configure_validation_scan(binder_model, val_settings)
                    val_binder_key = build_val_binder_shape_key(
                        length,
                        val_settings,
                        multimer_validation,
                        padded_capacity=getattr(binder_model, "_fbc_padded_capacity", None),
                        cdu_mod=cdu,
                    )
                    if val_binder_key in warmed_val_binder_shapes or precompile_af_model_fn(
                        binder_model,
                        role="fn",
                        shape_key=val_binder_key,
                        cache_dir=resolved_cache,
                        blocking=True,
                        require_persisted=True,
                        cdu_mod=cdu,
                    ):
                        warmed_val_binder_shapes.add(val_binder_key)
                        summary["validation_binder"].append(int(length))
                finally:
                    val_rt.invalidate(hard_reset=False)
            clear_jax_staging_caches()

        if include_mpnn and enable_mpnn:
            loaded_mpnn = prewarm_mpnn_model(
                advanced_settings, cache_dir=resolved_cache, blocking=True, cdu_mod=cdu
            )
            if loaded_mpnn:
                if detected_target_len is None:
                    detected_target_len = _estimate_target_len_for_warmup(starting_pdb, chains)
                mpnn_cache_key = (
                    float(advanced_settings["backbone_noise"]),
                    str(advanced_settings["model_path"]),
                    str(advanced_settings["mpnn_weights"]),
                    cdu.jax.default_backend(),
                )
                mpnn_model = cdu._MPNN_MODEL_CACHE.get(mpnn_cache_key)
                if mpnn_model is not None and warmup_lengths and detected_target_len:
                    from . import mpnn_patches as _mpnn_warmup_mod

                    prev_mpnn_range = _mpnn_warmup_mod._MPNN_TOTAL_LENGTH_RANGE
                    if campaign_length_range is not None:
                        _mpnn_warmup_mod.configure_mpnn_length_range(
                            int(detected_target_len) + campaign_length_range[0],
                            int(detected_target_len) + campaign_length_range[1],
                        )
                    warmed_mpnn_caps: set[int] = set()
                    try:
                        for length in warmup_lengths:
                            eff_cap, _ = _mpnn_warmup_mod.resolve_mpnn_capacity(
                                int(detected_target_len) + int(length)
                            )
                            if eff_cap in warmed_mpnn_caps:
                                summary["mpnn_lengths"].append(int(length))
                                continue
                            if precompile_mpnn_shape(
                                mpnn_model,
                                detected_target_len,
                                int(length),
                                advanced_settings,
                                cache_dir=resolved_cache,
                                blocking=True,
                                require_persisted=True,
                                cdu_mod=cdu,
                            ):
                                warmed_mpnn_caps.add(eff_cap)
                                summary["mpnn_lengths"].append(int(length))
                    finally:
                        _mpnn_warmup_mod._MPNN_TOTAL_LENGTH_RANGE = prev_mpnn_range
                    clear_jax_staging_caches()
                summary["mpnn"] = (
                    len(summary["mpnn_lengths"]) == len(warmup_lengths)
                    if warmup_lengths
                    else bool(loaded_mpnn)
                )
                if summary["mpnn"]:
                    from . import mpnn_patches as _mpnn_patches_mod
                    static_fix_mask = bool(getattr(_mpnn_patches_mod, "USES_STATIC_FIX_MASK", False))
                    if bool(advanced_settings.get("mpnn_fix_interface", False)) and not static_fix_mask:
                        summary["mpnn_coverage"] = "partial"
                        summary["partial_roles"].append("mpnn(variable_fix_interface_shape)")
                    else:
                        summary["mpnn_coverage"] = "full"
    finally:
        cdu.np.random.set_state(np_state)
        random.setstate(py_state)

    incomplete: list[str] = []
    expected_n = len(warmup_lengths)
    if include_design:
        if needs_design_grad and len(summary["design_grad"]) != expected_n:
            incomplete.append(f"design_grad({len(summary['design_grad'])}/{expected_n})")
        if len(summary["design_fn"]) != expected_n:
            incomplete.append(f"design_fn({len(summary['design_fn'])}/{expected_n})")
    if include_validation and enable_mpnn:
        if len(summary["validation_complex"]) != expected_n:
            incomplete.append(f"validation_complex({len(summary['validation_complex'])}/{expected_n})")
        if len(summary["validation_binder"]) != expected_n:
            incomplete.append(f"validation_binder({len(summary['validation_binder'])}/{expected_n})")
    if include_mpnn and enable_mpnn and not summary["mpnn"]:
        incomplete.append(f"mpnn({len(summary['mpnn_lengths'])}/{expected_n})")
    summary["incomplete_roles"] = incomplete
    summary["ok"] = not incomplete
    summary["elapsed_s"] = round(time.monotonic() - t_start, 4)
    status_label = "complete" if summary["ok"] else f"INCOMPLETE ({', '.join(incomplete)})"
    partial_note = (
        f"; partial_roles={summary['partial_roles']} "
        "(mpnn_fix_interface=True compiles additional shapes for distinct interface-residue counts)"
        if summary["partial_roles"]
        else ""
    )
    print(
        f"Warmup {status_label} in {summary['elapsed_s']:.1f}s "
        f"(lengths={summary['warmed_lengths']}, design_grad={len(summary['design_grad'])}, "
        f"design_fn={len(summary['design_fn'])}, val_complex={len(summary['validation_complex'])}, "
        f"val_binder={len(summary['validation_binder'])}, mpnn={len(summary['mpnn_lengths'])}/{expected_n}"
        f" [{summary['mpnn_coverage']}]){partial_note}.",
        flush=True,
    )
    return summary
