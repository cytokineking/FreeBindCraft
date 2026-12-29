# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Native ``T``-batched multi-trajectory Metal design engine (``T in {2, 4}``).

Runs ``T`` independent binder-design trajectories of identical total length
(exact uniform length or padded length bucket) in lockstep through
``jax.jit(jax.vmap(...))`` over ColabDesign's ``grad_fn``, ``fn``, and optional
lean ``prev_fn``. On MetalJAX plugins advertising capability bit ``0x80``
(``fbc7+``), Wave 1's ``custom_vmap`` rules automatically route batched
attention and pair ops to native ``T``-batched Metal FFI kernels while sharing
one resident copy of AF2 weights and static target templates (``in_axes=None``).

Pure standard library at import time: JAX, NumPy, Optax, ColabDesign, and
runtime helper modules are imported lazily inside functions.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
import contextlib
from dataclasses import dataclass, field
import errno
import hashlib
import math
import os
import shutil
import threading
import time
from typing import Any

CAP_NATIVE_BATCHED_FFI = 0x80
ENV_METAL_DESIGN_BATCH = "FREEBINDCRAFT_METAL_DESIGN_BATCH"
ENV_METAL_DESIGN_BATCH_SIZE = "FREEBINDCRAFT_METAL_DESIGN_BATCH_SIZE"
SUPPORTED_BATCH_SIZES: tuple[int, ...] = (1, 2, 4)
SUPPORTED_DESIGN_ALGORITHMS = frozenset({"4stage"})
HIGHER_IS_BETTER_METRICS = frozenset({"plddt", "ptm", "i_ptm", "seqid", "composite"})

AUTO_MIN_RAM_GIB = 64.0
AUTO_PRESSURE_LIMIT = 2  # Strict guard: requires OS pressure_level < 2.
AUTO_LOW_AVAIL_GIB_T1 = 32.0
AUTO_LOW_AVAIL_GIB_T2 = 48.0
AUTO_T4_MAX_LEN = 256
AUTO_T2_MAX_LEN = 256
_BYTES_PER_GIB = float(1 << 30)

_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})
_TRUE_VALUES = frozenset({"1", "true", "t", "yes", "y", "on"})
_AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
_HEAVY_AUX_KEYS = frozenset({"prev", "cmap", "i_cmap"})


def _parse_kill_switch_enabled(environ: Mapping[str, str] | None = None) -> bool:
    env = os.environ if environ is None else environ
    raw = str(env.get(ENV_METAL_DESIGN_BATCH, "")).strip().lower()
    if not raw:
        return True
    return raw not in _FALSE_VALUES


def parse_metal_design_batch_size_env(environ: Mapping[str, str] | None = None) -> int | str:
    """Parse ``FREEBINDCRAFT_METAL_DESIGN_BATCH_SIZE`` -> ``'auto'`` or ``1|2|4``."""
    env = os.environ if environ is None else environ
    raw = str(env.get(ENV_METAL_DESIGN_BATCH_SIZE, "")).strip().lower()
    if not raw or raw == "auto":
        return "auto"
    if raw in _FALSE_VALUES:
        return 1
    try:
        parsed = int(raw)
    except ValueError as exc:
        raise ValueError(
            f"Invalid {ENV_METAL_DESIGN_BATCH_SIZE}={raw!r}; "
            f"expected 'auto' or one of {SUPPORTED_BATCH_SIZES}."
        ) from exc
    if parsed not in SUPPORTED_BATCH_SIZES:
        raise ValueError(
            f"Invalid {ENV_METAL_DESIGN_BATCH_SIZE}={parsed}; "
            f"expected 'auto' or one of {SUPPORTED_BATCH_SIZES}."
        )
    return parsed


def _env_co_tenants_gt_one(environ: Mapping[str, str] | None) -> bool:
    env = os.environ if environ is None else environ
    for key in ("FREEBINDCRAFT_METAL_WORKER_COUNT", "BINDCRAFT_WORKERS_PER_GPU"):
        raw = str(env.get(key, "")).strip()
        if raw.isdigit() and int(raw) > 1:
            return True
    return False


def _query_default_memory_state(
    environ: Mapping[str, str] | None = None,
) -> tuple[float | None, float | None, int]:
    """Query ``(total_ram_gib, available_ram_gib, pressure_level)`` via ``metal_memory_policy``."""
    try:
        from . import metal_memory_policy as mem_policy

        snap = mem_policy.query_unified_memory()
        total_bytes = int(getattr(snap, "total_bytes", 0) or 0)
        claimed_bytes = int(getattr(snap, "claimed_bytes", 0) or 0)
        pressure = int(getattr(snap, "pressure_level", 4) or 4)
        total_gib = float(total_bytes) / _BYTES_PER_GIB if total_bytes > 0 else None
        live_avail_gib = (
            float(max(0, total_bytes - claimed_bytes)) / _BYTES_PER_GIB if total_bytes > 0 else None
        )
        # Honor an explicit tight METALJAX_MEM_BUDGET_MB cap without double-subtracting auto reserve.
        env = os.environ if environ is None else environ
        raw_budget_mb = str(env.get("METALJAX_MEM_BUDGET_MB", "")).strip()
        if raw_budget_mb.isdigit() and int(raw_budget_mb) > 0:
            cap_gib = float(int(raw_budget_mb)) / 1024.0
            live_avail_gib = cap_gib if live_avail_gib is None else min(live_avail_gib, cap_gib)
        return total_gib, live_avail_gib, pressure
    except Exception:
        return None, None, 4


def _is_metal_backend() -> bool:
    try:
        import jax

        return str(jax.default_backend()).lower() == "metal"
    except Exception:
        return False


def _native_batched_ffi_available(
    *,
    caps: int | None = None,
    environ: Mapping[str, str] | None = None,
) -> bool:
    try:
        from . import metal_utils

        if caps is not None:
            return bool(metal_utils.native_batched_ffi_available(caps=int(caps), environ=environ))
        return bool(metal_utils.native_batched_ffi_available(environ=environ))
    except Exception:
        if caps is None:
            return False
        env = os.environ if environ is None else environ
        raw_mode = str(env.get("FREEBINDCRAFT_METAL_NATIVE_BATCHED_FFI", "")).strip().lower()
        if raw_mode in _FALSE_VALUES:
            return False
        return bool(int(caps) & CAP_NATIVE_BATCHED_FFI)


def _fast_kernels_enabled(
    *,
    fast_kernels: bool,
    environ: Mapping[str, str] | None = None,
) -> bool:
    if not fast_kernels:
        return False
    env = os.environ if environ is None else environ
    try:
        from . import metal_utils

        helper = getattr(metal_utils, "metal_fast_kernels_enabled", None)
        if callable(helper):
            return bool(helper(cli_no_fast_kernels=not fast_kernels, environ=env))
    except Exception:
        pass
    if str(env.get("FREEBINDCRAFT_METAL_FAST_KERNELS", "")).strip().lower() in _FALSE_VALUES:
        return False
    if str(env.get("FREEBINDCRAFT_NO_FAST_KERNELS", "")).strip().lower() in _TRUE_VALUES:
        return False
    return True


def resolve_metal_design_batch_size(
    total_len: int | None,
    *,
    total_ram_gib: float | None = None,
    available_ram_gib: float | None = None,
    pressure_level: int | None = None,
    co_tenants: int = 1,
    caps: int | None = None,
    subbatch_size: int | None = None,
    is_metal: bool | None = None,
    fast_kernels: bool = True,
    remaining_trajectories: int | None = None,
    environ: Mapping[str, str] | None = None,
) -> int:
    """Resolve effective ``T``-batched Metal design width (``1`` means single-trajectory).

    Strict safety guards apply to both ``auto`` and explicit ``2|4`` overrides:
      * ``FREEBINDCRAFT_METAL_DESIGN_BATCH=0`` kill switch returns ``1``.
      * ``co_tenants == 1`` strictly (mutually exclusive with multi-worker Metal).
      * Metal backend with ``fast_kernels=True`` and ``caps & 0x80`` via
        ``metal_utils.native_batched_ffi_available()``.
      * Unified RAM >= 64 GiB, OS ``pressure_level < 2``, and >= 32 GiB live headroom.

    Default ``auto`` schedule (empirically calibrated on Apple M5 Max):
      * ``T=4`` for ``N <= 256`` (capped to ``2`` if live headroom < 48 GiB).
      * ``T=1`` for ``N > 256`` (GPU already compute-saturated) or ``subbatch_size is not None``.
      * Explicit ``FREEBINDCRAFT_METAL_DESIGN_BATCH_SIZE=2|4`` overrides still apply above ``256``.
    """
    if not _parse_kill_switch_enabled(environ):
        return 1

    choice = parse_metal_design_batch_size_env(environ)
    if choice == 1:
        return 1

    if int(co_tenants) != 1 or _env_co_tenants_gt_one(environ):
        return 1

    eff_is_metal = _is_metal_backend() if is_metal is None else bool(is_metal)
    if not eff_is_metal or not _fast_kernels_enabled(fast_kernels=fast_kernels, environ=environ):
        return 1

    if not _native_batched_ffi_available(caps=caps, environ=environ):
        return 1

    eff_total = total_ram_gib
    eff_avail = available_ram_gib
    eff_pressure = pressure_level
    if eff_total is None or eff_avail is None or eff_pressure is None:
        q_total, q_avail, q_pressure = _query_default_memory_state(environ)
        if eff_total is None:
            eff_total = q_total
        if eff_avail is None:
            eff_avail = q_avail
        if eff_pressure is None:
            eff_pressure = q_pressure

    if eff_total is None or not math.isfinite(float(eff_total)) or float(eff_total) < AUTO_MIN_RAM_GIB:
        return 1
    if eff_pressure is None or int(eff_pressure) >= AUTO_PRESSURE_LIMIT:
        return 1
    if eff_avail is not None:
        if not math.isfinite(float(eff_avail)) or float(eff_avail) < AUTO_LOW_AVAIL_GIB_T1:
            return 1

    if isinstance(choice, int):
        return choice

    if remaining_trajectories is not None and int(remaining_trajectories) <= 1:
        return 1
    if subbatch_size is not None:
        return 1
    if total_len is None:
        return 1
    n_res = int(total_len)
    if n_res <= 0:
        return 1
    if n_res <= AUTO_T4_MAX_LEN:
        width = 4
    elif n_res <= AUTO_T2_MAX_LEN:
        width = 2
    else:
        return 1

    if eff_avail is not None and float(eff_avail) < AUTO_LOW_AVAIL_GIB_T2:
        width = min(width, 2)
    if remaining_trajectories is not None and int(remaining_trajectories) == 2:
        width = min(width, 2)
    return width


def can_batch_design_settings(
    advanced_settings: Mapping[str, Any] | None,
    *,
    lengths: Sequence[int] | None = None,
    helicity_values: Sequence[float] | None = None,
    padded_capacity: int | None = None,
    allow_padded: bool = False,
) -> tuple[bool, str]:
    """Return ``(eligible, reason)`` for lockstep ``T``-batched design waves."""
    if not isinstance(advanced_settings, Mapping):
        return False, "missing_advanced_settings"
    alg = str(advanced_settings.get("design_algorithm", "")).strip().lower()
    if alg == "3stage":
        return False, "3stage batching disabled pending recycle ramp and ensemble aux parity"
    if alg not in SUPPORTED_DESIGN_ALGORITHMS:
        return False, f"unsupported_algorithm:{alg or 'missing'}"
    if padded_capacity is not None and not allow_padded:
        return False, "padded_design_requires_per_slot_binder_seq_mask"
    if bool(advanced_settings.get("random_helicity", False)):
        return False, "random_helicity requires per-slot helicity weights"
    if bool(advanced_settings.get("save_trajectory_pickle", False)):
        return False, "save_trajectory_pickle unsupported in batched design"
    if lengths is not None and padded_capacity is None:
        unique_lens = {int(v) for v in lengths}
        if len(unique_lens) > 1:
            return False, "mixed_binder_lengths"
    if helicity_values is not None:
        unique_hel = {round(float(v), 8) for v in helicity_values}
        if len(unique_hel) > 1:
            return False, "heterogeneous_helicity"
    if bool(advanced_settings.get("optimise_beta", False)):
        extra_soft = int(advanced_settings.get("optimise_beta_extra_soft", 0) or 0)
        extra_temp = int(advanced_settings.get("optimise_beta_extra_temp", 0) or 0)
        if extra_soft != 0 or extra_temp != 0:
            return False, "optimise_beta_changes_stage_iters"
    recycle_mode = str(advanced_settings.get("recycle_mode", "last") or "last").strip().lower()
    if recycle_mode != "last":
        return False, f"unsupported_recycle_mode:{recycle_mode}"
    if bool(advanced_settings.get("save_design_animations", False)):
        return False, "animations_enabled"
    return True, ""


def should_use_metal_batched_design(
    total_len: int | None,
    advanced_settings: Mapping[str, Any] | None = None,
    *,
    lengths: Sequence[int] | None = None,
    helicity_values: Sequence[float] | None = None,
    padded_capacity: int | None = None,
    allow_padded: bool = False,
    **policy_kwargs,
) -> bool:
    """Return True when both Metal policy guards and design settings permit ``T >= 2``."""
    width = resolve_metal_design_batch_size(total_len, **policy_kwargs)
    if width <= 1:
        return False
    if advanced_settings is not None:
        ok, _ = can_batch_design_settings(
            advanced_settings,
            lengths=lengths,
            helicity_values=helicity_values,
            padded_capacity=padded_capacity,
            allow_padded=allow_padded,
        )
        if not ok:
            return False
    return True


def build_shared_model_schedule(
    models: Sequence[int | str],
    total_rounds: int,
    *,
    seed: int = 0,
) -> tuple[int | str, ...]:
    """Build a deterministic balanced permutation schedule over ``models``."""
    import numpy as np

    pool = tuple(models)
    if not pool:
        raise ValueError("models must be non-empty")
    rounds = max(0, int(total_rounds))
    if rounds == 0:
        return ()
    if len(pool) == 1:
        return pool * rounds
    digest = hashlib.blake2b(f"fbc-metal-sched:{int(seed)}".encode("utf-8"), digest_size=4).digest()
    rng = np.random.default_rng(int.from_bytes(digest, "little"))
    schedule: list[int | str] = []
    while len(schedule) < rounds:
        for idx in rng.permutation(len(pool)):
            schedule.append(pool[int(idx)])
            if len(schedule) >= rounds:
                break
    return tuple(schedule)


def _unwrap_callable(fn: Callable) -> Callable:
    """Unwrap compile-lock and ``jax.jit`` layers while preserving ``jax.value_and_grad``."""
    cur = fn
    seen: set[int] = set()
    while cur is not None and id(cur) not in seen:
        seen.add(id(cur))
        if hasattr(cur, "_fbc_compile_lock_orig"):
            cur = cur._fbc_compile_lock_orig
        elif hasattr(cur, "lower") and hasattr(cur, "__wrapped__"):
            cur = cur.__wrapped__
        else:
            break
    return cur


def _strip_heavy_in_jit(aux: Any, keep_heavy: bool) -> Any:
    if keep_heavy or not isinstance(aux, dict):
        return aux
    if not any(k in aux for k in _HEAVY_AUX_KEYS):
        return aux
    return {k: v for k, v in aux.items() if k not in _HEAVY_AUX_KEYS}


def _normalize_opt_dict(opt: Mapping[str, Any], *, overrides: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Return a shallow copy of ``opt`` with scalar leaves normalized to fixed-dtype NumPy scalars."""
    import numpy as np

    out = dict(opt)
    if overrides:
        out.update(overrides)
    for k in ("soft", "hard", "temp", "alpha", "fape_cutoff", "mlm_dropout"):
        if k in out and out[k] is not None and not isinstance(out[k], np.ndarray):
            out[k] = np.float32(out[k])
    for k in ("dropout", "pssm_hard"):
        if k in out and out[k] is not None and not isinstance(out[k], np.ndarray):
            out[k] = np.bool_(out[k])
    if "weights" in out and isinstance(out["weights"], Mapping):
        out["weights"] = {
            wk: np.float32(wv) if not isinstance(wv, np.ndarray) else np.asarray(wv, dtype=np.float32)
            for wk, wv in out["weights"].items()
        }
    return out


def _broadcast_mask(mask: Any, leaf: Any) -> Any:
    ndim = getattr(leaf, "ndim", 0)
    if ndim <= 1:
        return mask
    return mask.reshape((mask.shape[0],) + (1,) * (ndim - 1))


def _where_batch_tree(mask_b: Any, new_tree: Any, old_tree: Any, jnp_mod) -> Any:
    """Elementwise ``jnp.where`` along leading batch axis ``T`` for nested dict/array trees."""
    if isinstance(new_tree, dict) and isinstance(old_tree, dict):
        return {
            k: _where_batch_tree(mask_b, new_tree[k], old_tree[k], jnp_mod)
            if k in old_tree
            else new_tree[k]
            for k in new_tree
        }
    if isinstance(new_tree, tuple) and isinstance(old_tree, tuple) and len(new_tree) == len(old_tree):
        return tuple(_where_batch_tree(mask_b, n, o, jnp_mod) for n, o in zip(new_tree, old_tree))
    if isinstance(new_tree, list) and isinstance(old_tree, list) and len(new_tree) == len(old_tree):
        return [_where_batch_tree(mask_b, n, o, jnp_mod) for n, o in zip(new_tree, old_tree)]
    if hasattr(new_tree, "shape") and hasattr(old_tree, "shape"):
        if new_tree.shape == old_tree.shape and new_tree.ndim >= 1 and new_tree.shape[0] == mask_b.shape[0]:
            try:
                if jnp_mod.issubdtype(new_tree.dtype, jnp_mod.number) or new_tree.dtype == jnp_mod.bool_:
                    return jnp_mod.where(_broadcast_mask(mask_b, new_tree), new_tree, old_tree)
            except Exception:
                pass
    return old_tree


def _slice_host_tree(tree: Any, slot_idx: int, np_mod) -> Any:
    """Slice batch slot ``slot_idx`` into fresh writable host NumPy arrays."""
    if isinstance(tree, dict):
        return {k: _slice_host_tree(v, slot_idx, np_mod) for k, v in tree.items()}
    if isinstance(tree, tuple):
        return tuple(_slice_host_tree(v, slot_idx, np_mod) for v in tree)
    if isinstance(tree, list):
        return [_slice_host_tree(v, slot_idx, np_mod) for v in tree]
    if hasattr(tree, "shape") and tree.ndim >= 1:
        return np_mod.array(np_mod.asarray(tree[slot_idx]), copy=True)
    return tree


def _to_host_tree(tree: Any, jax_mod, np_mod) -> Any:
    """Fetch an entire device tree in ONE ``jax.device_get`` call and copy to writable NumPy."""
    host = jax_mod.device_get(tree)

    def _copy_leaf(x):
        if isinstance(x, dict):
            return {k: _copy_leaf(v) for k, v in x.items()}
        if isinstance(x, tuple):
            return tuple(_copy_leaf(v) for v in x)
        if isinstance(x, list):
            return [_copy_leaf(v) for v in x]
        if isinstance(x, np_mod.ndarray):
            return np_mod.array(x, copy=True)
        if hasattr(x, "shape"):
            return np_mod.array(np_mod.asarray(x), copy=True)
        return x

    return _copy_leaf(host)


def _decode_hard_sequence(aux: Mapping[str, Any], length: int | None = None) -> str:
    import numpy as np

    seq_dict = aux.get("seq")
    if not isinstance(seq_dict, Mapping):
        return ""
    hard = seq_dict.get("hard")
    if hard is None:
        hard = seq_dict.get("pseudo")
    if hard is None:
        return ""
    arr = np.asarray(hard)
    if arr.ndim == 3:
        arr = arr[0]
    if arr.ndim == 2:
        idx = arr.argmax(axis=-1)
    else:
        idx = arr
    if length is not None and idx.shape[0] > int(length):
        idx = idx[: int(length)]
    return "".join(_AA_ORDER[int(a)] for a in idx if 0 <= int(a) < len(_AA_ORDER))


def _compute_binder_plddt(aux: Mapping[str, Any], target_len: int, binder_len: int) -> float:
    import numpy as np

    if "plddt" not in aux:
        return 0.0
    plddt = np.asarray(aux["plddt"], dtype=np.float64)
    if plddt.ndim == 0:
        return round(float(plddt), 2)
    b_len = int(binder_len)
    t_len = int(target_len)
    if plddt.shape[0] >= t_len + b_len and t_len > 0:
        val = float(np.mean(plddt[t_len : t_len + b_len]))
    else:
        val = float(np.mean(plddt[:b_len] if t_len == 0 else plddt[-b_len:]))
    return round(val, 2) if math.isfinite(val) else 0.0


def _split_batched_keys(slot_keys: Any, jax_mod) -> tuple[Any, Any]:
    return jax_mod.vmap(lambda k: tuple(jax_mod.random.split(k, 2)))(slot_keys)


def _init_slot_key(spec: "BatchedTrajectorySpec", jax_mod) -> Any:
    if spec.key is not None:
        return spec.key
    return jax_mod.random.PRNGKey(int(spec.seed) & 0xFFFFFFFF)


def _init_slot_params(spec: "BatchedTrajectorySpec", af_model: Any, np_mod) -> dict[str, Any]:
    if spec.initial_params is not None:
        return {
            k: np_mod.array(np_mod.asarray(v), dtype=np_mod.float32, copy=True)
            for k, v in spec.initial_params.items()
        }
    ref_seq = getattr(af_model, "_params", {}).get("seq")
    if ref_seq is not None:
        shape = tuple(np_mod.asarray(ref_seq).shape)
    else:
        num_seq = int(getattr(af_model, "_num", 1))
        alphabet = int((getattr(af_model, "_args", None) or {}).get("alphabet_size", 20))
        shape = (num_seq, int(spec.length), alphabet)
    rng = np_mod.random.default_rng(int(spec.seed) & 0xFFFFFFFF)
    return {"seq": rng.normal(0.0, 0.01, size=shape).astype(np_mod.float32)}


def _build_initial_prev(af_model: Any, jnp_mod, np_mod) -> tuple[dict[str, Any], Any | None]:
    """Build recycle-0 zero ``prev`` matching ``af_model`` shapes (supporting synthetic models)."""
    args = getattr(af_model, "_args", None) or {}
    inputs = getattr(af_model, "_inputs", None) or {}
    existing = inputs.get("prev")
    if isinstance(existing, dict) and existing:
        prev = {k: jnp_mod.zeros_like(jnp_mod.asarray(v, dtype=jnp_mod.float32)) for k, v in existing.items()}
    else:
        length = int(np_mod.asarray(inputs["residue_index"]).shape[0])
        prev = {
            "prev_msa_first_row": jnp_mod.zeros((length, 256), dtype=jnp_mod.float32),
            "prev_pair": jnp_mod.zeros((length, length, 128), dtype=jnp_mod.float32),
            "prev_pos": jnp_mod.zeros((length, 37, 3), dtype=jnp_mod.float32),
        }
        if args.get("use_dgram", False):
            prev["prev_dgram"] = jnp_mod.zeros((length, length, 64), dtype=jnp_mod.float32)

    batch = inputs.get("batch")
    if args.get("use_initial_guess") and isinstance(batch, Mapping) and "all_atom_positions" in batch:
        prev["prev_pos"] = jnp_mod.asarray(batch["all_atom_positions"], dtype=jnp_mod.float32)

    init_atom_pos = None
    if args.get("use_initial_atom_pos"):
        if isinstance(batch, Mapping) and "all_atom_positions" in batch:
            init_atom_pos = jnp_mod.asarray(batch["all_atom_positions"], dtype=jnp_mod.float32)
        else:
            init_atom_pos = prev["prev_pos"]
    return prev, init_atom_pos


def _mutate_slot_sequence(
    seq: Any,
    plddt: Any,
    biased_logits: Any,
    rng: Any,
    *,
    alphabet_size: int = 20,
    mutation_rate: int = 1,
    fix_pos: Any | None = None,
    wt_aatype: Any | None = None,
) -> Any:
    """Independent per-slot replica of ColabDesign ``_mutate`` without mutating global RNG."""
    import numpy as np

    cur = np.array(seq, copy=True)
    if cur.ndim == 1:
        cur = cur[None, :]
    _n, length = cur.shape
    i_prob = np.ones(length, dtype=np.float64) if plddt is None else np.maximum(1.0 - np.asarray(plddt, dtype=np.float64), 0.0)
    i_prob = np.where(np.isfinite(i_prob), i_prob, 0.0)
    if fix_pos is not None and wt_aatype is not None:
        p = np.asarray(fix_pos)
        wt = np.asarray(wt_aatype)
        cur[..., p] = wt[..., p] if wt.ndim >= 2 else wt[p]
        i_prob[p] = 0.0
    prob_sum = float(i_prob.sum())
    if prob_sum <= 0.0:
        return cur
    i_prob = i_prob / prob_sum
    logits_arr = np.asarray(0.0 if biased_logits is None else biased_logits, dtype=np.float64)
    for _ in range(max(1, int(mutation_rate))):
        pos = int(rng.choice(length, p=i_prob))
        if logits_arr.ndim == 3:
            a_logits = logits_arr[0, pos]
        elif logits_arr.ndim == 2:
            a_logits = logits_arr[pos]
        else:
            a_logits = np.broadcast_to(logits_arr, (alphabet_size,))
        masked = a_logits.copy()
        masked[int(cur[0, pos])] -= 1e8
        masked -= np.max(masked)
        probs = np.exp(masked)
        denom = float(probs.sum())
        probs = (probs / denom) if (denom > 0.0 and math.isfinite(denom)) else np.full(alphabet_size, 1.0 / alphabet_size)
        cur[:, pos] = int(rng.choice(alphabet_size, p=probs))
    return cur


class _LogOnlyModelView:
    """Minimal view exposing ``_tmp['log']`` for ``EarlyExitController.check_step``."""

    __slots__ = ("_tmp",)

    def __init__(self, log_history: list[dict[str, Any]]):
        self._tmp = {"log": log_history}


class BatchedTrajectoryAdapter:
    """Drop-in ``af_model``-compatible view exposing ``bindcraft.py``'s downstream contract."""

    def __init__(
        self,
        *,
        best_aux: dict[str, Any],
        last_aux: dict[str, Any],
        log_history: list[dict[str, Any]],
        best_metric: float,
        target_len: int,
        binder_len: int,
        lengths: Sequence[int],
        sequence: str,
        traj_frames: dict[str, list[Any]] | None = None,
    ) -> None:
        self._tmp: dict[str, Any] = {
            "best": {"aux": best_aux, "metric": float(best_metric)},
            "log": list(log_history),
            "traj": traj_frames or {"seq": [], "xyz": [], "plddt": [], "pae": []},
        }
        self.aux: dict[str, Any] = last_aux
        self._target_len = int(target_len)
        self._binder_len = int(binder_len)
        self._lengths = list(lengths)
        self._sequence = str(sequence)

    def get_seq(self, get_best: bool = True) -> list[str]:
        if get_best and self._sequence:
            return [self._sequence]
        src = (
            self._tmp["best"]["aux"]
            if (get_best and isinstance(self._tmp.get("best", {}).get("aux"), Mapping))
            else self.aux
        )
        decoded = _decode_hard_sequence(src, self._binder_len)
        return [decoded or self._sequence]

    def get_seqs(self, get_best: bool = True) -> list[str]:
        return self.get_seq(get_best=get_best)

    def get_loss(self, x: str = "loss"):
        import numpy as np

        return np.array([entry[x] for entry in self._tmp["log"] if x in entry])

    def save_pdb(
        self,
        filename: str | None = None,
        get_best: bool = True,
        renum_pdb: bool = True,
        aux: dict[str, Any] | None = None,
    ) -> str | None:
        import numpy as np
        from colabdesign.af.alphafold.common import protein as af_protein
        from colabdesign.shared.protein import renum_pdb_str

        if aux is None:
            aux = self._tmp["best"]["aux"] if (get_best and "aux" in self._tmp["best"]) else self.aux
        view = aux["all"] if isinstance(aux.get("all"), Mapping) else aux
        required = ("aatype", "residue_index", "atom_positions", "atom_mask", "plddt")
        if not all(k in view for k in required):
            raise ValueError(f"aux missing PDB fields: {[k for k in required if k not in view]}")

        def _ensure_model_axis(arr):
            np_arr = np.asarray(arr)
            return np_arr[None, ...] if (aux.get("all") is None and np_arr.ndim >= 1) else np_arr

        aatype = _ensure_model_axis(view["aatype"])
        ridx = _ensure_model_axis(view["residue_index"])
        atom_pos = _ensure_model_axis(view["atom_positions"])
        atom_mask = _ensure_model_axis(view["atom_mask"])
        plddt = _ensure_model_axis(view["plddt"])
        if atom_pos.ndim == 3:
            atom_pos = atom_pos[None, ...]
            atom_mask = atom_mask[None, ...]
        if aatype.ndim == 1:
            aatype = aatype[None, ...]
        if ridx.ndim == 1:
            ridx = ridx[None, ...]
        if plddt.ndim == 1:
            plddt = plddt[None, ...]
        b_factors = 100.0 * atom_mask * plddt[..., None]

        p_str = ""
        for n in range(atom_pos.shape[0]):
            model_dict = {
                "aatype": aatype[n],
                "residue_index": ridx[n],
                "atom_positions": atom_pos[n],
                "atom_mask": atom_mask[n],
                "b_factors": b_factors[n],
            }
            block = af_protein.to_pdb(af_protein.Protein(**model_dict))
            block = "\n".join(block.splitlines()[1:-2])
            if renum_pdb:
                block = renum_pdb_str(block, self._lengths)
            p_str += f"MODEL{n + 1:8}\n{block}\nENDMDL\n"
        p_str += "END\n"
        if filename is None:
            return p_str
        with open(filename, "w", encoding="utf-8") as fh:
            fh.write(p_str)
        return filename


@dataclass
class BatchedTrajectorySpec:
    """Single trajectory slot passed to :func:`run_batched_design_wave`."""

    design_name: str
    length: int
    seed: int
    helicity_value: float = 0.0
    initial_params: dict[str, Any] | None = None
    bias: Any | None = None
    key: Any | None = None
    early_exit_controller: Any | None = None
    binder_seq_mask: Any | None = None
    meta: dict[str, Any] = field(default_factory=dict)


class BatchedWavePublicationError(OSError):
    """Raised when staging or publishing batched-design wave outputs fails."""


@dataclass
class BatchedTrajectoryOutcome:
    """Per-trajectory result matching ``bindcraft.py``'s downstream pipeline expectations."""

    design_name: str
    length: int
    seed: int
    helicity_value: float
    sequence: str
    best_params: dict[str, Any]
    best_aux: dict[str, Any]
    last_aux: dict[str, Any]
    log_history: list[dict[str, Any]]
    pdb_path: str | None
    terminated: str
    exit_gate: str
    failed_reason: str | None
    nonfinite_skips: int
    early_exit_summary: dict[str, Any] | None
    beta_detected: bool
    ipSAE: float | None
    trajectory_metrics: dict[str, Any]
    stage_durations_s: dict[str, float]
    elapsed_s: float
    trajectory: BatchedTrajectoryAdapter
    meta: dict[str, Any] = field(default_factory=dict)
    staged_pdb_path: str | None = None
    deferred_failures: tuple[str, ...] = ()
    published: bool = True
    render_plots_on_publish: bool = False

    def publish_to_canonical(
        self,
        design_paths: Mapping[str, str] | None,
        failure_csv: str | None = None,
    ) -> str | None:
        """Promote a deferred outcome into canonical dirs, ``failure_csv``, and optional plots."""
        if self.published:
            return self.pdb_path
        dest_path = self.pdb_path
        if self.staged_pdb_path is not None and design_paths is not None:
            dest_key = f"Trajectory/{self.terminated}" if self.terminated else "Trajectory"
            dest_dir = design_paths.get(dest_key) or design_paths.get("Trajectory")
            if dest_dir:
                try:
                    os.makedirs(dest_dir, exist_ok=True)
                    target = os.path.join(dest_dir, f"{self.design_name}.pdb")
                    try:
                        os.replace(self.staged_pdb_path, target)
                    except OSError as move_exc:
                        if move_exc.errno != errno.EXDEV:
                            raise
                        tmp_target = os.path.join(
                            dest_dir,
                            f".{self.design_name}.{os.getpid()}.publish.tmp.pdb",
                        )
                        try:
                            shutil.copyfile(self.staged_pdb_path, tmp_target)
                            os.replace(tmp_target, target)
                        finally:
                            if os.path.exists(tmp_target):
                                try:
                                    os.remove(tmp_target)
                                except OSError:
                                    pass
                        try:
                            os.remove(self.staged_pdb_path)
                        except FileNotFoundError:
                            pass
                    dest_path = target
                except Exception as exc:
                    raise BatchedWavePublicationError(
                        f"Failed to publish staged PDB {self.staged_pdb_path!r} for {self.design_name!r}: {exc}"
                    ) from exc
        for fail_key in self.deferred_failures:
            _update_failure_csv(failure_csv, fail_key)
        self.pdb_path = dest_path
        self.staged_pdb_path = None
        self.published = True
        if self.render_plots_on_publish and design_paths is not None:
            try:
                from .design_loop import render_trajectory_plots_oo

                render_trajectory_plots_oo(self.trajectory, self.design_name, dict(design_paths))
            except Exception:
                pass
        return self.pdb_path

    def discard_staged(self) -> None:
        """Remove any unconsumed staged sibling PDB without touching canonical state."""
        if self.staged_pdb_path is not None:
            try:
                os.remove(self.staged_pdb_path)
            except FileNotFoundError:
                pass
            self.staged_pdb_path = None


class MetalBatchedDesignEngine:
    """Static-``T`` compiled ``jax.jit(jax.vmap(...))`` multi-trajectory ColabDesign engine.

    Compiled executables are cached by ``(model_identity, total_len, batch_size,
    stage_kind, ...)`` so partial waves (padded with inactive dummy lanes),
    mid-wave slot exits, and recycle-count divergence never trigger XLA recompilation.
    """

    def __init__(
        self,
        af_model: Any,
        batch_size: int,
        *,
        model_identity: Any | None = None,
        keep_heavy_aux: bool = False,
        split_key_per_round: bool = True,
    ) -> None:
        bs = int(batch_size)
        if bs < 1:
            raise ValueError(f"batch_size must be >= 1, got {batch_size!r}")
        self.af_model = af_model
        self.batch_size = bs
        self.model_identity = model_identity if model_identity is not None else id(af_model)
        self.keep_heavy_aux = bool(keep_heavy_aux)
        self.split_key_per_round = bool(split_key_per_round)
        self._lock = threading.Lock()
        self._compiled_cache: dict[tuple, Callable] = {}
        self._opt_cache: dict[tuple, tuple[Any, Callable]] = {}

    def clear_cache(self) -> None:
        """Clear all cached compiled ``vmap`` executables and optimizer steps."""
        with self._lock:
            self._compiled_cache.clear()
            self._opt_cache.clear()

    def cache_info(self) -> dict[str, Any]:
        """Return diagnostic summary of cached compiled functions."""
        with self._lock:
            keys = list(self._compiled_cache.keys())
        return {"entries": len(keys), "keys": keys}

    def _total_len(self) -> int:
        inputs = getattr(self.af_model, "_inputs", None) or {}
        if "residue_index" in inputs:
            return int(len(inputs["residue_index"]))
        lengths = getattr(self.af_model, "_lengths", None)
        if lengths:
            return int(sum(lengths))
        return int(getattr(self.af_model, "_target_len", 0)) + int(getattr(self.af_model, "_binder_len", 0))

    def _static_empty_extra_msa(self, inputs: dict[str, Any]) -> tuple[dict[str, Any], bool, Any]:
        try:
            from . import colabdesign_utils
            from .af2_loss_patches import prepare_static_empty_extra_msa_call

            if hasattr(colabdesign_utils, "_should_use_static_empty_extra_msa"):
                return prepare_static_empty_extra_msa_call(colabdesign_utils, self.af_model, inputs)
        except Exception:
            pass
        return inputs, False, contextlib.nullcontext()

    def _get_opt_pair(self, optimizer_name: str, *, norm_seq_grad: bool, padded: bool):
        from . import design_loop

        key = (str(optimizer_name), bool(norm_seq_grad), bool(padded))
        with self._lock:
            entry = self._opt_cache.get(key)
        if entry is None:
            entry = design_loop.build_isolated_batched_opt_step(
                str(optimizer_name),
                norm_seq_grad=bool(norm_seq_grad),
                padded=bool(padded),
            )
            with self._lock:
                entry = self._opt_cache.setdefault(key, entry)
        return entry

    def _get_compiled_fn(
        self,
        *,
        stage_kind: str,
        model_idx: int | str,
        recycles: int = 0,
        inputs_keys: tuple[str, ...],
        batched_input_keys: tuple[str, ...],
        is_static_empty: bool,
        key_dtype: Any,
        key_shape: tuple[int, ...],
    ) -> Callable:
        import jax

        total_len = self._total_len()
        cache_key = (
            self.model_identity,
            total_len,
            self.batch_size,
            str(stage_kind),
            batched_input_keys,
            bool(is_static_empty),
            str(key_dtype),
            tuple(key_shape),
            bool(self.keep_heavy_aux),
        )
        with self._lock:
            fn = self._compiled_cache.get(cache_key)
        if fn is not None:
            return fn

        batched_set = set(batched_input_keys)
        in_axes_inputs = {k: (0 if k in batched_set else None) for k in inputs_keys}
        model_dict = self.af_model._model
        keep_heavy = self.keep_heavy_aux
        runner = model_dict.get("runner")
        eff_cfg = getattr(runner, "config", None) if runner is not None else None
        from . import ariax_formers_bridge

        if stage_kind == "prev":
            if "prev_fn" in model_dict:
                inner = _unwrap_callable(model_dict["prev_fn"])

                def _exec(params, model_params, inputs, key):
                    return inner(params, model_params, dict(inputs), key)
            else:
                inner = _unwrap_callable(model_dict["fn"])

                def _exec(params, model_params, inputs, key):
                    _, aux = inner(params, model_params, dict(inputs), key)
                    return aux["prev"]

            fn = ariax_formers_bridge.wrap_af2_batched_design_callable(
                _exec,
                in_axes=(0, None, in_axes_inputs, 0),
                cfg=eff_cfg,
                stopped_recycle=True,
                jax_mod=jax,
            )
        elif stage_kind == "grad":
            inner = _unwrap_callable(model_dict["grad_fn"])

            def _exec(params, model_params, inputs, key):
                (loss, aux), grad = inner(params, model_params, dict(inputs), key)
                return (loss, _strip_heavy_in_jit(aux, keep_heavy)), grad

            fn = ariax_formers_bridge.wrap_af2_batched_design_callable(
                _exec,
                in_axes=(0, None, in_axes_inputs, 0),
                cfg=eff_cfg,
                stopped_recycle=False,
                jax_mod=jax,
            )
        elif stage_kind == "eval":
            inner = _unwrap_callable(model_dict["fn"])

            def _exec(params, model_params, inputs, key):
                loss, aux = inner(params, model_params, dict(inputs), key)
                return loss, _strip_heavy_in_jit(aux, keep_heavy)

            fn = ariax_formers_bridge.wrap_af2_batched_design_callable(
                _exec,
                in_axes=(0, None, in_axes_inputs, 0),
                cfg=eff_cfg,
                stopped_recycle=True,
                jax_mod=jax,
            )
        else:
            raise ValueError(f"Unknown stage_kind {stage_kind!r}")

        with self._lock:
            fn = self._compiled_cache.setdefault(cache_key, fn)
        return fn

    def _run_recycled_pass(
        self,
        *,
        params_b: dict[str, Any],
        model_params: Any,
        model_idx: int | str,
        base_inputs: dict[str, Any],
        slot_keys: Any,
        num_recycles: int,
        backprop: bool,
        bias_batched: bool = False,
    ) -> tuple[Any, dict[str, Any], dict[str, Any] | None, Any]:
        """Run ``num_recycles + 1`` passes matching ColabDesign ``recycle_mode='last'``."""
        import jax
        import jax.numpy as jnp
        import numpy as np

        n_rec = max(0, int(num_recycles))
        init_prev, init_atom_pos = _build_initial_prev(self.af_model, jnp, np)
        args = getattr(self.af_model, "_args", None) or {}
        use_init_atom_pos = bool(args.get("use_initial_atom_pos", False))

        call_inputs_base = dict(base_inputs)
        call_inputs_base.pop("params", None)
        call_inputs_base.pop("prev", None)
        call_inputs_base, is_static_empty, extra_msa_ctx = self._static_empty_extra_msa(call_inputs_base)

        cur_prev = init_prev
        cur_atom_pos = init_atom_pos
        prev_batched = False

        with extra_msa_ctx:
            for _r in range(n_rec):
                inp_r = dict(call_inputs_base)
                inp_r["prev"] = cur_prev
                batched_keys = []
                if bias_batched and "bias" in inp_r:
                    batched_keys.append("bias")
                if prev_batched:
                    batched_keys.append("prev")
                if use_init_atom_pos and cur_atom_pos is not None:
                    inp_r["initial_atom_pos"] = cur_atom_pos
                    if prev_batched:
                        batched_keys.append("initial_atom_pos")
                if self.split_key_per_round:
                    slot_keys, round_keys = _split_batched_keys(slot_keys, jax)
                else:
                    round_keys = slot_keys
                prev_fn = self._get_compiled_fn(
                    stage_kind="prev",
                    model_idx=model_idx,
                    inputs_keys=tuple(sorted(inp_r.keys())),
                    batched_input_keys=tuple(sorted(batched_keys)),
                    is_static_empty=is_static_empty,
                    key_dtype=round_keys.dtype,
                    key_shape=tuple(round_keys.shape[1:]),
                )
                ordered_inp = {k: inp_r[k] for k in sorted(inp_r.keys())}
                cur_prev = prev_fn(params_b, model_params, ordered_inp, round_keys)
                if use_init_atom_pos and isinstance(cur_prev, Mapping) and "prev_pos" in cur_prev:
                    cur_atom_pos = cur_prev["prev_pos"]
                prev_batched = True

            inp_last = dict(call_inputs_base)
            inp_last["prev"] = cur_prev
            batched_keys = []
            if bias_batched and "bias" in inp_last:
                batched_keys.append("bias")
            if prev_batched:
                batched_keys.append("prev")
            if use_init_atom_pos and cur_atom_pos is not None:
                inp_last["initial_atom_pos"] = cur_atom_pos
                if prev_batched:
                    batched_keys.append("initial_atom_pos")
            if self.split_key_per_round:
                slot_keys, round_keys = _split_batched_keys(slot_keys, jax)
            else:
                round_keys = slot_keys
            stage_kind = "grad" if backprop else "eval"
            exec_fn = self._get_compiled_fn(
                stage_kind=stage_kind,
                model_idx=model_idx,
                inputs_keys=tuple(sorted(inp_last.keys())),
                batched_input_keys=tuple(sorted(batched_keys)),
                is_static_empty=is_static_empty,
                key_dtype=round_keys.dtype,
                key_shape=tuple(round_keys.shape[1:]),
            )
            ordered_inp = {k: inp_last[k] for k in sorted(inp_last.keys())}
            if backprop:
                (loss_b, aux_b), grad_b = exec_fn(params_b, model_params, ordered_inp, round_keys)
                return loss_b, aux_b, grad_b, slot_keys
            loss_b, aux_b = exec_fn(params_b, model_params, ordered_inp, round_keys)
            return loss_b, aux_b, None, slot_keys

    def run_gradient_stage(
        self,
        *,
        stage_name: str,
        iters: int,
        params_b: dict[str, Any],
        opt_state_b: Any,
        slot_keys: Any,
        active_mask: list[bool],
        model_schedule: Sequence[int],
        num_recycles: int,
        soft: float = 0.0,
        e_soft: float | None = None,
        temp: float = 1.0,
        e_temp: float | None = None,
        hard: float = 0.0,
        e_hard: float | None = None,
        step_size: float = 1.0,
        e_step: float | None = None,
        dropout: bool = True,
        save_best: bool = True,
        clear_best: bool = False,
        best_metric: str = "loss",
        best_state: dict[str, Any] | None = None,
        bias_b: Any | None = None,
        binder_seq_mask_b: Any | None = None,
        log_histories: list[list[dict[str, Any]]] | None = None,
        global_step_offsets: list[int] | None = None,
        early_exit_controllers: Sequence[Any] | None = None,
        terminated: list[str] | None = None,
        exit_gates: list[str] | None = None,
        failed_reasons: list[str | None] | None = None,
        nonfinite_skips: list[int] | None = None,
        step_hook: Callable[[str, int, Any, Any], None] | None = None,
        on_early_exit: Callable[[int], None] | None = None,
        num_models_per_step: int = 1,
        all_model_nums: Sequence[int] | None = None,
    ) -> dict[str, Any]:
        """Execute one gradient design stage (``logits``/``soft``/``hard``) across ``T`` slots."""
        import jax
        import jax.numpy as jnp
        import numpy as np

        bs = self.batch_size
        af_model = self.af_model
        args = getattr(af_model, "_args", None) or {}
        base_opt = getattr(af_model, "opt", {}) or {}
        optimizer_name = str(getattr(af_model, "_fbc_opt_name", None) or args.get("optimizer", "sgd"))
        norm_seq_grad = bool(base_opt.get("norm_seq_grad", True))
        learning_rate = float(base_opt.get("learning_rate", 0.1))
        padded_opt = binder_seq_mask_b is not None
        _tx, opt_step_fn = self._get_opt_pair(optimizer_name, norm_seq_grad=norm_seq_grad, padded=padded_opt)

        cur_active = [bool(v) for v in active_mask]
        if terminated is None:
            terminated = [""] * bs
        if exit_gates is None:
            exit_gates = ["FULL"] * bs
        if failed_reasons is None:
            failed_reasons = [None] * bs
        if nonfinite_skips is None:
            nonfinite_skips = [0] * bs
        if log_histories is None:
            log_histories = [[] for _ in range(bs)]
        if global_step_offsets is None:
            global_step_offsets = [0] * bs

        if int(iters) <= 0 or not any(cur_active):
            return {
                "params_b": params_b,
                "opt_state_b": opt_state_b,
                "slot_keys": slot_keys,
                "active_mask": cur_active,
                "best_state": best_state,
                "last_aux_b": None,
                "terminated": terminated,
                "exit_gates": exit_gates,
                "failed_reasons": failed_reasons,
                "nonfinite_skips": nonfinite_skips,
            }

        higher_better = str(best_metric) in HIGHER_IS_BETTER_METRICS
        if best_state is None:
            best_state = {
                "metric_b": jnp.full((bs,), jnp.inf, dtype=jnp.float32),
                "params_b": None,
                "aux_b": None,
                "has_finite_b": jnp.zeros((bs,), dtype=bool),
                "best_step_idx_b": jnp.full((bs,), -1, dtype=jnp.int32),
                "best_metric": str(best_metric),
            }
        elif clear_best:
            # Reset ONLY currently active slots so retired slots preserve their prior best snapshots.
            reset_mask_b = jnp.asarray(cur_active, dtype=bool)
            best_state = dict(best_state)
            prev_step_idx_b = best_state.get("best_step_idx_b")
            if prev_step_idx_b is None:
                prev_step_idx_b = jnp.full((bs,), -1, dtype=jnp.int32)
            best_state["metric_b"] = jnp.where(
                reset_mask_b, jnp.full((bs,), jnp.inf, dtype=jnp.float32), best_state["metric_b"]
            )
            best_state["has_finite_b"] = jnp.where(
                reset_mask_b, jnp.zeros((bs,), dtype=bool), best_state["has_finite_b"]
            )
            best_state["best_step_idx_b"] = jnp.where(
                reset_mask_b, jnp.full((bs,), -1, dtype=jnp.int32), prev_step_idx_b
            )
            if best_state.get("host_overrides"):
                best_state["host_overrides"] = {
                    k: v
                    for k, v in best_state["host_overrides"].items()
                    if not (0 <= k < bs and cur_active[k])
                }
            best_state["best_metric"] = str(best_metric)
        elif best_state.get("best_step_idx_b") is None:
            best_state = dict(best_state)
            best_state["best_step_idx_b"] = jnp.full((bs,), -1, dtype=jnp.int32)

        s_soft, end_soft = float(soft), float(soft if e_soft is None else e_soft)
        s_temp, end_temp = float(temp), float(temp if e_temp is None else e_temp)
        s_hard, end_hard = float(hard), float(hard if e_hard is None else e_hard)
        s_step, end_step = float(step_size), float(step_size if e_step is None else e_step)

        base_inputs = dict(getattr(af_model, "_inputs", {}) or {})
        bias_batched = bias_b is not None
        if bias_batched:
            base_inputs["bias"] = bias_b

        device_active_b = jnp.asarray(cur_active, dtype=bool)
        bad_grad_b = jnp.zeros((bs,), dtype=bool)
        skip_counts_b = jnp.zeros((bs,), dtype=jnp.int32)
        pending_logs: list[tuple[list[bool], dict[str, Any], float, float, float, int, list[int]]] = []
        last_aux_b = None
        last_params_b = None

        def _flush_pending_logs() -> None:
            if not pending_logs:
                return
            payloads = [item[1] for item in pending_logs]
            fetched_list = jax.device_get(payloads)
            for (snap_active, _raw, opt_hard, opt_soft, opt_temp, n_rec, m_nums), fetched in zip(
                pending_logs, fetched_list
            ):
                losses_host = fetched.get("losses") or {}
                loss_host = np.asarray(fetched["loss"], dtype=np.float64) if "loss" in fetched else None
                iptm_host = np.asarray(fetched["i_ptm"], dtype=np.float64) if "i_ptm" in fetched else None
                ptm_host = np.asarray(fetched["ptm"], dtype=np.float64) if "ptm" in fetched else None
                for t in range(bs):
                    if not snap_active[t]:
                        continue
                    entry: dict[str, Any] = {}
                    for lk, lv in losses_host.items():
                        val = float(np.asarray(lv)[t])
                        entry[lk] = val
                    if "plddt" in entry:
                        entry["plddt"] = 1.0 - entry["plddt"]
                    if loss_host is not None:
                        entry["loss"] = float(loss_host[t])
                    if iptm_host is not None:
                        entry["i_ptm"] = float(iptm_host[t])
                    if ptm_host is not None:
                        entry["ptm"] = float(ptm_host[t])
                    entry["hard"] = float(opt_hard)
                    entry["soft"] = float(opt_soft)
                    entry["temp"] = float(opt_temp)
                    entry["recycles"] = int(n_rec)
                    entry["models"] = list(m_nums)
                    log_histories[t].append(entry)
                    global_step_offsets[t] += 1
            pending_logs.clear()

        def _extract_best_metric_vec(loss_b, aux_b):
            if best_metric == "loss":
                val = jnp.asarray(loss_b, dtype=jnp.float32)
            elif best_metric in aux_b:
                val = jnp.asarray(aux_b[best_metric], dtype=jnp.float32)
                if val.ndim > 1:
                    val = jnp.mean(val, axis=tuple(range(1, val.ndim)))
            elif isinstance(aux_b.get("losses"), Mapping) and best_metric in aux_b["losses"]:
                val = jnp.asarray(aux_b["losses"][best_metric], dtype=jnp.float32)
            else:
                val = jnp.asarray(loss_b, dtype=jnp.float32)
            return -val if higher_better else val

        for i in range(int(iters)):
            if not any(cur_active):
                break
            frac = (i + 1) / float(iters)
            cur_soft = s_soft + (end_soft - s_soft) * frac
            cur_hard = s_hard + (end_hard - s_hard) * frac
            cur_temp = end_temp + (s_temp - end_temp) * (1.0 - frac) ** 2
            cur_step = s_step + (end_step - s_step) * frac
            lr_scale = cur_step * ((1.0 - cur_soft) + (cur_soft * cur_temp))
            eff_lr = np.float32(learning_rate * lr_scale)

            step_opt = _normalize_opt_dict(
                base_opt,
                overrides={
                    "soft": cur_soft,
                    "hard": cur_hard,
                    "temp": cur_temp,
                    "dropout": bool(dropout),
                },
            )
            step_inputs = dict(base_inputs)
            step_inputs["opt"] = step_opt

            if num_models_per_step > 1 and all_model_nums:
                step_models = [int(m) for m in list(all_model_nums)[:num_models_per_step]]
            else:
                step_models = [int(model_schedule[i % len(model_schedule)])]

            pre_step_params_b = params_b
            if len(step_models) == 1:
                m_idx = step_models[0]
                loss_b, aux_b, grad_b, slot_keys = self._run_recycled_pass(
                    params_b=params_b,
                    model_params=af_model._model_params[m_idx],
                    model_idx=m_idx,
                    base_inputs=step_inputs,
                    slot_keys=slot_keys,
                    num_recycles=num_recycles,
                    backprop=True,
                    bias_batched=bias_batched,
                )
            else:
                losses_m, auxs_m, grads_m = [], [], []
                for m_idx in step_models:
                    lm, am, gm, slot_keys = self._run_recycled_pass(
                        params_b=params_b,
                        model_params=af_model._model_params[m_idx],
                        model_idx=m_idx,
                        base_inputs=step_inputs,
                        slot_keys=slot_keys,
                        num_recycles=num_recycles,
                        backprop=True,
                        bias_batched=bias_batched,
                    )
                    losses_m.append(lm)
                    auxs_m.append(am)
                    grads_m.append(gm)
                loss_b = jnp.mean(jnp.stack(losses_m, axis=0), axis=0)
                grad_b = jax.tree_util.tree_map(lambda *xs: jnp.mean(jnp.stack(xs, axis=0), axis=0), *grads_m)
                aux_b = dict(auxs_m[0])
                if isinstance(auxs_m[0].get("losses"), Mapping):
                    aux_b["losses"] = {
                        lk: jnp.mean(jnp.stack([am["losses"][lk] for am in auxs_m], axis=0), axis=0)
                        for lk in auxs_m[0]["losses"]
                    }
                for sk in ("i_ptm", "ptm", "plddt"):
                    if sk in auxs_m[0]:
                        aux_b[sk] = jnp.mean(jnp.stack([am[sk] for am in auxs_m], axis=0), axis=0)

            loss_f32_b = jnp.asarray(loss_b, dtype=jnp.float32)
            prev_active_b = device_active_b
            if padded_opt:
                opt_state_b, out_grad_b, params_b, slot_valid_b, _grad_fin_b = opt_step_fn(
                    opt_state_b, grad_b, params_b, eff_lr, prev_active_b, loss_f32_b, binder_seq_mask_b
                )
            else:
                opt_state_b, out_grad_b, params_b, slot_valid_b, _grad_fin_b = opt_step_fn(
                    opt_state_b, grad_b, params_b, eff_lr, prev_active_b, loss_f32_b
                )

            newly_bad_b = prev_active_b & ~slot_valid_b
            bad_grad_b = bad_grad_b | newly_bad_b
            skip_counts_b = skip_counts_b + newly_bad_b.astype(jnp.int32)
            # Latch failed slots inactive on-device IMMEDIATELY (zero host sync per step).
            device_active_b = prev_active_b & slot_valid_b
            last_aux_b = (
                aux_b
                if last_aux_b is None
                else _where_batch_tree(device_active_b, aux_b, last_aux_b, jnp)
            )
            last_params_b = (
                pre_step_params_b
                if last_params_b is None
                else _where_batch_tree(device_active_b, pre_step_params_b, last_params_b, jnp)
            )

            if step_hook is not None:
                step_hook(stage_name, i, pre_step_params_b, loss_f32_b)

            if save_best:
                metric_b = _extract_best_metric_vec(loss_f32_b, aux_b)
                cur_step_idx_b = jnp.asarray(
                    [
                        (global_step_offsets[t] + len(pending_logs)) if cur_active[t] else -1
                        for t in range(bs)
                    ],
                    dtype=jnp.int32,
                )
                valid_fin_b = device_active_b & jnp.isfinite(metric_b)
                if best_state["aux_b"] is None:
                    best_state["params_b"] = pre_step_params_b
                    best_state["aux_b"] = aux_b
                    best_state["metric_b"] = jnp.where(
                        valid_fin_b, metric_b, jnp.full((bs,), jnp.inf, dtype=jnp.float32)
                    )
                    best_state["has_finite_b"] = device_active_b
                    best_state["best_step_idx_b"] = jnp.where(
                        valid_fin_b, cur_step_idx_b, jnp.full((bs,), -1, dtype=jnp.int32)
                    )
                else:
                    is_better_b = valid_fin_b & (metric_b < best_state["metric_b"])
                    best_state["metric_b"] = jnp.where(is_better_b, metric_b, best_state["metric_b"])
                    best_state["params_b"] = _where_batch_tree(is_better_b, pre_step_params_b, best_state["params_b"], jnp)
                    best_state["aux_b"] = _where_batch_tree(is_better_b, aux_b, best_state["aux_b"], jnp)
                    best_state["best_step_idx_b"] = jnp.where(
                        is_better_b, cur_step_idx_b, best_state["best_step_idx_b"]
                    )
                    best_state["has_finite_b"] = best_state["has_finite_b"] | device_active_b

            # Capture tiny scalar log tensors on-device for single batched D2H flush.
            log_bundle: dict[str, Any] = {"loss": loss_f32_b}
            if isinstance(aux_b.get("losses"), Mapping):
                log_bundle["losses"] = {lk: jnp.asarray(lv, dtype=jnp.float32) for lk, lv in aux_b["losses"].items()}
            for sk in ("i_ptm", "ptm"):
                if sk in aux_b:
                    log_bundle[sk] = jnp.asarray(aux_b[sk], dtype=jnp.float32)
            pending_logs.append((list(cur_active), log_bundle, cur_hard, cur_soft, cur_temp, num_recycles, step_models))

            # Early-exit checkpoints (ZERO sync in off/shadow modes; batched single sync only at due step).
            if early_exit_controllers is not None:
                due = False
                for t in range(bs):
                    ctrl = early_exit_controllers[t] if t < len(early_exit_controllers) else None
                    if not cur_active[t] or ctrl is None:
                        continue
                    next_step = global_step_offsets[t] + len(pending_logs)
                    if ctrl.wants_checkpoint(next_step):
                        due = True
                        break
                if due:
                    from .early_exit import EarlyExitTriggered

                    _flush_pending_logs()
                    bad_host = np.asarray(jax.device_get(bad_grad_b))
                    changed = False
                    for t in range(bs):
                        if not cur_active[t]:
                            continue
                        if bool(bad_host[t]):
                            cur_active[t] = False
                            failed_reasons[t] = "nonfinite_gradient"
                            terminated[t] = "LowConfidence"
                            exit_gates[t] = "NONFINITE"
                            changed = True
                            continue
                        ctrl = early_exit_controllers[t] if t < len(early_exit_controllers) else None
                        if ctrl is None:
                            continue
                        step_num = len(log_histories[t])
                        if not ctrl.wants_checkpoint(step_num):
                            continue
                        try:
                            ctrl.check_step(_LogOnlyModelView(log_histories[t]), step_num)
                        except EarlyExitTriggered as exc:
                            cur_active[t] = False
                            failed_reasons[t] = str(exc)
                            terminated[t] = "LowConfidence"
                            exit_gates[t] = exc.gate_name
                            if on_early_exit is not None:
                                on_early_exit(t)
                            changed = True
                    if changed:
                        device_active_b = device_active_b & jnp.asarray(cur_active, dtype=bool)

        # Single end-of-stage flush for logs and nonfinite latches.
        _flush_pending_logs()
        bad_raw, skip_raw, has_fin_raw = jax.device_get(
            (bad_grad_b, skip_counts_b, best_state["has_finite_b"])
        )
        bad_host = np.asarray(bad_raw)
        skip_host = np.asarray(skip_raw)
        has_fin_host = np.asarray(has_fin_raw)
        for t in range(bs):
            nonfinite_skips[t] += int(skip_host[t])
            if cur_active[t] and bool(bad_host[t]):
                cur_active[t] = False
                failed_reasons[t] = "nonfinite_gradient"
                terminated[t] = "LowConfidence"
                exit_gates[t] = "NONFINITE"
            elif cur_active[t] and save_best and not bool(has_fin_host[t]):
                cur_active[t] = False
                failed_reasons[t] = "nonfinite_gradient"
                terminated[t] = "LowConfidence"
                exit_gates[t] = "NONFINITE"

        return {
            "params_b": params_b,
            "last_params_b": last_params_b,
            "opt_state_b": opt_state_b,
            "slot_keys": slot_keys,
            "active_mask": cur_active,
            "best_state": best_state,
            "last_aux_b": last_aux_b,
            "terminated": terminated,
            "exit_gates": exit_gates,
            "failed_reasons": failed_reasons,
            "nonfinite_skips": nonfinite_skips,
            "out_grad_b": None,
        }

    def run_semigreedy_stage(
        self,
        *,
        iters: int,
        tries: int,
        start_seq_b: Any,
        start_plddt_b: Any,
        seq_logits_b: Any | None,
        slot_keys: Any,
        active_mask: list[bool],
        model_schedule: Sequence[int],
        num_recycles: int,
        seeds: Sequence[int],
        bias_b: Any | None = None,
        best_state: dict[str, Any] | None = None,
        save_best: bool = True,
        log_histories: list[list[dict[str, Any]]] | None = None,
        terminated: list[str] | None = None,
        exit_gates: list[str] | None = None,
        failed_reasons: list[str | None] | None = None,
        nonfinite_skips: list[int] | None = None,
    ) -> dict[str, Any]:
        """Execute Stage 4 PSSM semigreedy search across ``T`` slots via ``jax.jit(jax.vmap(fn))``."""
        import jax
        import jax.numpy as jnp
        import numpy as np
        from .design_loop import _is_better_argmin_loss

        bs = self.batch_size
        af_model = self.af_model
        base_opt = getattr(af_model, "opt", {}) or {}
        args = getattr(af_model, "_args", None) or {}
        alphabet_size = int(args.get("alphabet_size", 20))
        target_len = int(getattr(af_model, "_target_len", 0))
        binder_len = int(getattr(af_model, "_binder_len", start_seq_b.shape[-1]))
        cur_active = [bool(v) for v in active_mask]
        if terminated is None:
            terminated = [""] * bs
        if exit_gates is None:
            exit_gates = ["FULL"] * bs
        if failed_reasons is None:
            failed_reasons = [None] * bs
        if nonfinite_skips is None:
            nonfinite_skips = [0] * bs
        if log_histories is None:
            log_histories = [[] for _ in range(bs)]

        cur_seq_np = np.array(np.asarray(start_seq_b), dtype=np.int32, copy=True)
        if cur_seq_np.ndim == 2:
            cur_seq_np = cur_seq_np[:, None, :]
        plddt_np = np.array(np.asarray(start_plddt_b), dtype=np.float64, copy=True)
        base_inputs = dict(getattr(af_model, "_inputs", {}) or {})
        bias_batched = bias_b is not None
        if bias_batched:
            base_inputs["bias"] = bias_b
            bias_np = np.asarray(bias_b, dtype=np.float64)
        else:
            raw_bias = base_inputs.get("bias")
            bias_np = np.zeros((bs, binder_len, alphabet_size), dtype=np.float64) if raw_bias is None else np.broadcast_to(
                np.asarray(raw_bias, dtype=np.float64), (bs, binder_len, alphabet_size)
            )
        if seq_logits_b is not None:
            biased_logits_np = np.asarray(seq_logits_b, dtype=np.float64) + bias_np
        else:
            biased_logits_np = bias_np

        if int(iters) <= 0 or int(tries) <= 0 or not any(cur_active):
            return {
                "seq_b": cur_seq_np,
                "slot_keys": slot_keys,
                "active_mask": cur_active,
                "best_state": best_state,
                "last_aux_b": None,
                "terminated": terminated,
                "exit_gates": exit_gates,
                "failed_reasons": failed_reasons,
                "nonfinite_skips": nonfinite_skips,
            }

        rngs = [
            np.random.default_rng(
                int.from_bytes(hashlib.blake2b(f"sg:{int(seeds[t])}".encode(), digest_size=4).digest(), "little")
            )
            for t in range(bs)
        ]
        fix_pos = base_opt.get("fix_pos")
        wt_aatype = getattr(af_model, "_wt_aatype", None)
        eval_opt = _normalize_opt_dict(
            base_opt,
            overrides={"hard": 1.0, "soft": 0.0, "temp": 1.0, "dropout": False, "pssm_hard": True},
        )
        eval_inputs = dict(base_inputs)
        eval_inputs["opt"] = eval_opt

        # Baseline forward pass matching colabdesign/af/design.py:478 before mutations.
        # Uses model_schedule[0]; mutation iterations use model_schedule[1:] when provided
        # so baseline and iteration 0 draw independent model selections (matching scalar).
        base_m_idx = int(model_schedule[0])
        iter_sched = model_schedule[1:] if len(model_schedule) > int(iters) else model_schedule
        base_params_b = {"seq": jax.nn.one_hot(jnp.asarray(cur_seq_np), alphabet_size, dtype=jnp.float32)}
        _base_loss_b, base_aux_b, _, slot_keys = self._run_recycled_pass(
            params_b=base_params_b,
            model_params=af_model._model_params[base_m_idx],
            model_idx=base_m_idx,
            base_inputs=eval_inputs,
            slot_keys=slot_keys,
            num_recycles=num_recycles,
            backprop=False,
            bias_batched=bias_batched,
        )
        if isinstance(base_aux_b, Mapping) and "plddt" in base_aux_b:
            base_plddt_host = np.asarray(jax.device_get(base_aux_b["plddt"]), dtype=np.float64)
            for t in range(bs):
                if cur_active[t]:
                    plddt_np[t] = base_plddt_host[t]

        last_aux_b = None
        last_aux_slots: dict[int, dict[str, Any]] = {}
        for i in range(int(iters)):
            if not any(cur_active):
                break
            m_idx = int(iter_sched[i % len(iter_sched)])
            best_loss_slot: list[float | None] = [None] * bs
            best_seq_slot: list[np.ndarray | None] = [None] * bs
            best_aux_slot: list[dict[str, Any] | None] = [None] * bs
            slot_had_finite = [False] * bs

            for _try_i in range(int(tries)):
                mut_batch = cur_seq_np.copy()
                for t in range(bs):
                    if not cur_active[t]:
                        continue
                    p_t = plddt_np[t]
                    if p_t.shape[0] >= target_len + binder_len and target_len > 0:
                        p_t = p_t[target_len : target_len + binder_len]
                    elif p_t.shape[0] > binder_len:
                        p_t = p_t[-binder_len:]
                    mut_batch[t] = _mutate_slot_sequence(
                        cur_seq_np[t],
                        p_t,
                        biased_logits_np[t],
                        rngs[t],
                        alphabet_size=alphabet_size,
                        fix_pos=fix_pos,
                        wt_aatype=wt_aatype,
                    )
                params_cand_b = {"seq": jax.nn.one_hot(jnp.asarray(mut_batch), alphabet_size, dtype=jnp.float32)}
                loss_b, aux_b, _, slot_keys = self._run_recycled_pass(
                    params_b=params_cand_b,
                    model_params=af_model._model_params[m_idx],
                    model_idx=m_idx,
                    base_inputs=eval_inputs,
                    slot_keys=slot_keys,
                    num_recycles=num_recycles,
                    backprop=False,
                    bias_batched=bias_batched,
                )
                loss_host = np.asarray(jax.device_get(loss_b), dtype=np.float64)
                aux_host_cache = None
                for t in range(bs):
                    if not cur_active[t]:
                        continue
                    cand_loss = float(loss_host[t])
                    if not math.isfinite(cand_loss):
                        nonfinite_skips[t] += 1
                        continue
                    slot_had_finite[t] = True
                    if _is_better_argmin_loss(cand_loss, best_loss_slot[t]):
                        if aux_host_cache is None:
                            aux_host_cache = _to_host_tree(aux_b, jax, np)
                        best_loss_slot[t] = cand_loss
                        best_seq_slot[t] = mut_batch[t].copy()
                        # Keep only the winning slot's host slice; drop losing trials immediately.
                        best_aux_slot[t] = _slice_host_tree(aux_host_cache, t, np)

            for t in range(bs):
                if not cur_active[t]:
                    continue
                if not slot_had_finite[t] or best_aux_slot[t] is None or best_seq_slot[t] is None:
                    cur_active[t] = False
                    failed_reasons[t] = "nonfinite_gradient"
                    terminated[t] = "LowConfidence"
                    exit_gates[t] = "NONFINITE"
                    continue
                cur_seq_np[t] = best_seq_slot[t]
                win_aux = best_aux_slot[t]
                if "plddt" in win_aux:
                    plddt_np[t] = np.asarray(win_aux["plddt"], dtype=np.float64)
                log_entry: dict[str, Any] = {}
                if isinstance(win_aux.get("losses"), Mapping):
                    for lk, lv in win_aux["losses"].items():
                        log_entry[lk] = float(lv)
                if "plddt" in log_entry:
                    log_entry["plddt"] = 1.0 - log_entry["plddt"]
                log_entry["loss"] = float(best_loss_slot[t])
                for sk in ("i_ptm", "ptm"):
                    if sk in win_aux:
                        log_entry[sk] = float(win_aux[sk])
                log_entry.update({"hard": 1.0, "soft": 0.0, "temp": 1.0, "recycles": int(num_recycles), "models": [m_idx]})
                log_histories[t].append(log_entry)

                if save_best and best_state is not None:
                    bs_metric_name = str(best_state.get("best_metric", "loss"))
                    bs_higher = bs_metric_name in HIGHER_IS_BETTER_METRICS
                    if bs_metric_name == "loss":
                        raw_win_val = float(best_loss_slot[t])
                    elif bs_metric_name in win_aux:
                        arr_m = np.asarray(win_aux[bs_metric_name], dtype=np.float64)
                        raw_win_val = float(np.mean(arr_m)) if arr_m.ndim > 0 else float(arr_m)
                    elif bs_metric_name in log_entry:
                        raw_win_val = float(log_entry[bs_metric_name])
                    else:
                        raw_win_val = float(best_loss_slot[t])
                    win_metric = -raw_win_val if bs_higher else raw_win_val
                    cur_best_host = float(np.asarray(jax.device_get(best_state["metric_b"][t])))
                    if win_metric < cur_best_host:
                        best_state["host_overrides"] = best_state.get("host_overrides") or {}
                        best_state["host_overrides"][t] = {
                            "metric": win_metric,
                            "params": {"seq": np.eye(alphabet_size, dtype=np.float32)[cur_seq_np[t]]},
                            "aux": win_aux,
                            "log": dict(log_entry),
                        }
                        best_state["metric_b"] = best_state["metric_b"].at[t].set(np.float32(win_metric))
                        best_state["has_finite_b"] = best_state["has_finite_b"].at[t].set(True)
                        if best_state.get("best_step_idx_b") is not None:
                            best_state["best_step_idx_b"] = best_state["best_step_idx_b"].at[t].set(
                                np.int32(len(log_histories[t]) - 1)
                            )
                last_aux_slots[t] = win_aux
                last_aux_b = win_aux

        return {
            "seq_b": cur_seq_np,
            "slot_keys": slot_keys,
            "active_mask": cur_active,
            "best_state": best_state,
            "last_aux_b": last_aux_b,
            "last_aux_slots": last_aux_slots,
            "terminated": terminated,
            "exit_gates": exit_gates,
            "failed_reasons": failed_reasons,
            "nonfinite_skips": nonfinite_skips,
        }


def _extract_best_slot_snapshot(
    best_state: dict[str, Any] | None,
    slot_idx: int,
    fallback_params_b: dict[str, Any],
    fallback_aux_b: dict[str, Any] | None,
    jax_mod,
    np_mod,
    *,
    cached_best_params_host: Any = None,
    cached_best_aux_host: Any = None,
) -> tuple[dict[str, Any], dict[str, Any], float]:
    """Return ``(best_params, best_aux, best_metric)`` as writable host NumPy trees."""
    host_overrides = (best_state or {}).get("host_overrides") or {}
    if slot_idx in host_overrides:
        ov = host_overrides[slot_idx]
        aux_h = dict(ov["aux"])
        aux_h["log"] = dict(ov["log"])
        return ov["params"], aux_h, float(ov["metric"])
    if cached_best_params_host is not None and cached_best_aux_host is not None:
        metric_val = float(np_mod.asarray(jax_mod.device_get(best_state["metric_b"][slot_idx])))
        return (
            _slice_host_tree(cached_best_params_host, slot_idx, np_mod),
            _slice_host_tree(cached_best_aux_host, slot_idx, np_mod),
            metric_val,
        )
    params_src = cached_best_params_host if cached_best_params_host is not None else _to_host_tree(fallback_params_b, jax_mod, np_mod)
    aux_src = cached_best_aux_host if cached_best_aux_host is not None else (_to_host_tree(fallback_aux_b, jax_mod, np_mod) if fallback_aux_b is not None else {})
    return (
        _slice_host_tree(params_src, slot_idx, np_mod),
        _slice_host_tree(aux_src, slot_idx, np_mod) if aux_src else {},
        float("inf"),
    )


def _round_trajectory_metrics(raw_log: Mapping[str, Any]) -> dict[str, Any]:
    out = dict(raw_log)
    return {
        k: ((round(float(v), 4) if k == "ipSAE" else round(float(v), 2)) if isinstance(v, float) and math.isfinite(v) else v)
        for k, v in out.items()
    }


def _update_failure_csv(failure_csv: str | None, key: str) -> None:
    if not failure_csv:
        return
    try:
        from .generic_utils import update_failures

        update_failures(failure_csv, key)
    except Exception:
        pass


def run_batched_design_wave(
    af_model: Any,
    specs: Sequence[BatchedTrajectorySpec],
    advanced_settings: Mapping[str, Any],
    *,
    batch_size: int | None = None,
    design_models: Sequence[int | str] | None = None,
    design_paths: Mapping[str, str] | None = None,
    failure_csv: str | None = None,
    engine: MetalBatchedDesignEngine | None = None,
    beta_check_fn: Callable[[dict[str, Any], int], float] | None = None,
    bypass_gates: bool | None = None,
    seed: int = 0,
    step_hook: Callable[[str, int, Any, Any], None] | None = None,
    defer_sibling_publication: bool = False,
    stage_dir: str | None = None,
) -> list[BatchedTrajectoryOutcome]:
    """Run a wave of ``1 <= len(specs) <= T`` compatible trajectories on a shared ``af_model``.

    Partial waves (``len(specs) < T``) are padded with inactive dummy clones of
    ``specs[0]`` so the compiled ``T``-shaped XLA executable is reused with zero
    recompilation. Returns exactly ``len(specs)`` outcomes in input order.
    """
    import jax
    import jax.numpy as jnp
    import numpy as np

    if not specs:
        return []
    n_real = len(specs)
    ok, reason = can_batch_design_settings(
        advanced_settings,
        lengths=[s.length for s in specs],
        helicity_values=[s.helicity_value for s in specs],
        padded_capacity=getattr(af_model, "_fbc_padded_capacity", None)
        if getattr(af_model, "_fbc_padded_design", False)
        else None,
    )
    if not ok:
        raise ValueError(f"Incompatible settings for batched design wave: {reason}")

    if engine is not None:
        bs = engine.batch_size
    elif batch_size is not None:
        bs = int(batch_size)
    else:
        bs = n_real
    if n_real > bs:
        raise ValueError(f"Received {n_real} specs for batch_size={bs}")

    if engine is None:
        engine = MetalBatchedDesignEngine(
            af_model,
            bs,
            keep_heavy_aux=bool(advanced_settings.get("save_trajectory_pickle", False)),
        )

    eff_bypass = (
        (os.environ.get("FREEBINDCRAFT_BENCH_BYPASS_DESIGN_GATES", "").strip() == "1")
        if bypass_gates is None
        else bool(bypass_gates)
    )
    alg = str(advanced_settings.get("design_algorithm", "4stage")).strip().lower()
    base_recycles = int(advanced_settings.get("num_recycles_design", getattr(af_model, "opt", {}).get("num_recycles", 1)))
    soft_iters = int(advanced_settings.get("soft_iterations", 75))
    temp_iters = int(advanced_settings.get("temporary_iterations", 45))
    hard_iters = int(advanced_settings.get("hard_iterations", 5))
    greedy_iters = int(advanced_settings.get("greedy_iterations", 0))
    greedy_pct = float(advanced_settings.get("greedy_percentage", 1))
    optimise_beta = bool(advanced_settings.get("optimise_beta", False))
    beta_recycles = int(advanced_settings.get("optimise_beta_recycles_design", base_recycles))
    target_len = int(getattr(af_model, "_target_len", 0))
    lengths_attr = list(getattr(af_model, "_lengths", [target_len, int(specs[0].length)])) if target_len else [int(specs[0].length)]

    # Resolve model indices.
    model_names = list(getattr(af_model, "_model_names", []))
    if design_models is None:
        model_pool = list(range(len(getattr(af_model, "_model_params", []))))
    else:
        model_pool = [
            int(m) if isinstance(m, int) else model_names.index(m)
            for m in design_models
        ]
    if not model_pool:
        raise ValueError("af_model has no available model parameters")

    # Pad partial waves with inactive clones of specs[0] for static T-shape compilation.
    pad_count = bs - n_real
    padded_specs: list[BatchedTrajectorySpec] = list(specs) + [specs[0]] * pad_count
    active_mask: list[bool] = [True] * n_real + [False] * pad_count
    wave_t0 = time.monotonic()

    # Initialize per-slot params, optimizer state, and PRNG keys independently.
    init_params_list = [_init_slot_params(sp, af_model, np) for sp in padded_specs]
    params_b = {
        k: jnp.stack([jnp.asarray(p[k], dtype=jnp.float32) for p in init_params_list], axis=0)
        for k in init_params_list[0]
    }
    args = getattr(af_model, "_args", None) or {}
    base_opt = getattr(af_model, "opt", {}) or {}
    optimizer_name = str(getattr(af_model, "_fbc_opt_name", None) or args.get("optimizer", "sgd"))
    has_pad_masks = any(sp.binder_seq_mask is not None for sp in padded_specs)
    binder_seq_mask_b = (
        jnp.stack([jnp.asarray(sp.binder_seq_mask, dtype=jnp.float32) for sp in padded_specs], axis=0)
        if has_pad_masks
        else None
    )
    tx, _opt_step_fn = engine._get_opt_pair(
        optimizer_name,
        norm_seq_grad=bool(base_opt.get("norm_seq_grad", True)),
        padded=has_pad_masks,
    )
    opt_state_b = jax.vmap(tx.init)(params_b)
    slot_keys = jnp.stack([_init_slot_key(sp, jax) for sp in padded_specs], axis=0)

    has_per_slot_bias = any(sp.bias is not None for sp in padded_specs)
    bias_b = None
    if has_per_slot_bias:
        shared_bias = (getattr(af_model, "_inputs", None) or {}).get("bias")
        bias_list = [
            np.asarray(sp.bias if sp.bias is not None else shared_bias, dtype=np.float32)
            for sp in padded_specs
        ]
        bias_b = jnp.stack([jnp.asarray(b) for b in bias_list], axis=0)

    eff_stage_dir: str | None = None
    if design_paths is not None and (defer_sibling_publication or stage_dir is not None):
        eff_stage_dir = stage_dir or os.path.join(design_paths["Trajectory"], ".metal_wave_stage")
        os.makedirs(eff_stage_dir, exist_ok=True)
    elif stage_dir is not None:
        eff_stage_dir = stage_dir
        os.makedirs(eff_stage_dir, exist_ok=True)

    ee_ctrls = [
        (sp.early_exit_controller if (active_mask[t] and not eff_bypass) else None)
        for t, sp in enumerate(padded_specs)
    ]
    log_histories: list[list[dict[str, Any]]] = [[] for _ in range(bs)]
    global_step_offsets: list[int] = [0] * bs
    terminated: list[str] = [""] * bs
    exit_gates: list[str] = ["FULL"] * bs
    failed_reasons: list[str | None] = [None] * bs
    deferred_failures: list[list[str]] = [[] for _ in range(bs)]
    nonfinite_skips: list[int] = [0] * bs
    beta_detected: list[bool] = [False] * bs
    stock_s1_failed: list[bool] = [False] * bs
    stage_durations: list[dict[str, float]] = [{} for _ in range(bs)]
    slot_recycles: list[int] = [base_recycles] * bs

    def _record_failure(slot_t: int, key: str) -> None:
        if defer_sibling_publication:
            deferred_failures[slot_t].append(key)
        else:
            _update_failure_csv(failure_csv, key)

    total_rounds = soft_iters + temp_iters + hard_iters + greedy_iters + 12
    sample_models = bool(advanced_settings.get("sample_models", True))
    if sample_models:
        full_sched = build_shared_model_schedule(model_pool, total_rounds, seed=seed)
    else:
        full_sched = tuple([model_pool[0]] * max(0, int(total_rounds)))
    cursor = 0
    best_state: dict[str, Any] | None = None
    last_aux_b: dict[str, Any] | None = None
    last_params_b: dict[str, Any] | None = None
    best_metric_name = str(args.get("best_metric", "loss"))

    def _run_grad_substage(
        s_name: str,
        n_steps: int,
        *,
        rec_override: int | None = None,
        mask_override: list[bool] | None = None,
        advance_cursor: bool = True,
        **kw,
    ):
        nonlocal params_b, opt_state_b, slot_keys, active_mask, best_state, last_aux_b, last_params_b
        nonlocal terminated, exit_gates, failed_reasons, nonfinite_skips, cursor
        if n_steps <= 0:
            if advance_cursor:
                cursor += max(0, n_steps)
            return
        use_mask = list(active_mask) if mask_override is None else list(mask_override)
        if not any(use_mask):
            if advance_cursor:
                cursor += n_steps
            return
        sched_slice = full_sched[cursor : cursor + n_steps]
        t0 = time.monotonic()
        res = engine.run_gradient_stage(
            stage_name=s_name,
            iters=n_steps,
            params_b=params_b,
            opt_state_b=opt_state_b,
            slot_keys=slot_keys,
            active_mask=use_mask,
            model_schedule=sched_slice,
            num_recycles=(base_recycles if rec_override is None else int(rec_override)),
            best_metric=best_metric_name,
            best_state=best_state,
            bias_b=bias_b,
            binder_seq_mask_b=binder_seq_mask_b,
            log_histories=log_histories,
            global_step_offsets=global_step_offsets,
            early_exit_controllers=ee_ctrls,
            terminated=terminated,
            exit_gates=exit_gates,
            failed_reasons=failed_reasons,
            nonfinite_skips=nonfinite_skips,
            step_hook=step_hook,
            on_early_exit=lambda slot_t: _record_failure(slot_t, "Trajectory_early_exit"),
            **kw,
        )
        dt = time.monotonic() - t0
        params_b = res["params_b"]
        opt_state_b = res["opt_state_b"]
        if mask_override is None or all(use_mask):
            slot_keys = res["slot_keys"]
        else:
            slot_keys = _where_batch_tree(jnp.asarray(use_mask, dtype=bool), res["slot_keys"], slot_keys, jnp)
        best_state = res["best_state"]
        if res["last_aux_b"] is not None:
            if last_aux_b is None or all(use_mask):
                last_aux_b = res["last_aux_b"]
            else:
                last_aux_b = _where_batch_tree(jnp.asarray(use_mask, dtype=bool), res["last_aux_b"], last_aux_b, jnp)
        if res.get("last_params_b") is not None:
            if last_params_b is None or all(use_mask):
                last_params_b = res["last_params_b"]
            else:
                last_params_b = _where_batch_tree(
                    jnp.asarray(use_mask, dtype=bool), res["last_params_b"], last_params_b, jnp
                )
        terminated = res["terminated"]
        exit_gates = res["exit_gates"]
        failed_reasons = res["failed_reasons"]
        nonfinite_skips = res["nonfinite_skips"]
        for t in range(bs):
            if use_mask[t]:
                active_mask[t] = res["active_mask"][t]
                stage_durations[t][s_name] = stage_durations[t].get(s_name, 0.0) + dt
        if advance_cursor:
            cursor += n_steps

    def _run_grouped_grad_substage(s_name: str, n_steps: int, **kw):
        nonlocal cursor
        if n_steps <= 0 or not any(active_mask):
            cursor += max(0, n_steps)
            return
        groups: dict[int, list[bool]] = {}
        for t in range(bs):
            if active_mask[t]:
                rc = slot_recycles[t]
                if rc not in groups:
                    groups[rc] = [False] * bs
                groups[rc][t] = True
        if len(groups) == 1:
            rc_only, g_mask = next(iter(groups.items()))
            _run_grad_substage(
                s_name,
                n_steps,
                rec_override=rc_only,
                mask_override=g_mask,
                advance_cursor=False,
                **kw,
            )
        else:
            for rc_val, g_mask in sorted(groups.items()):
                _run_grad_substage(
                    s_name,
                    n_steps,
                    rec_override=rc_val,
                    mask_override=g_mask,
                    advance_cursor=False,
                    **kw,
                )
        cursor += n_steps

    def _best_plddts() -> list[float]:
        if best_state is None or best_state.get("aux_b") is None:
            return [0.0] * bs
        plddt_b = np.asarray(jax.device_get(best_state["aux_b"]["plddt"]), dtype=np.float64)
        out = []
        for t in range(bs):
            b_len = int(padded_specs[t].length)
            out.append(_compute_binder_plddt({"plddt": plddt_b[t]}, target_len, b_len))
        return out

    if alg == "4stage":
        # Stage 1a: initial 50 logits steps.
        s1a_iters = min(50, soft_iters)
        _run_grad_substage("s1a_logits", s1a_iters, soft=0.0, e_soft=0.9, dropout=True, save_best=True)

        # Stock Stage 1 pLDDT gate (> 0.65).
        init_plddts = _best_plddts()
        for t in range(n_real):
            if not active_mask[t]:
                continue
            if init_plddts[t] <= 0.65:
                stock_s1_failed[t] = True
                if not eff_bypass:
                    active_mask[t] = False
                    terminated[t] = "LowConfidence"
                    exit_gates[t] = "S1_50"
                    failed_reasons[t] = f"initial_plddt={init_plddts[t]:.2f}<=0.65"
                    _record_failure(t, "Trajectory_logits_pLDDT")

        # Per-slot DSSP beta-sheet check + Step-50 EarlyExit check (beta protection).
        if any(active_mask):
            from .early_exit import EarlyExitTriggered

            best_aux_host = (
                _to_host_tree(best_state["aux_b"], jax, np)
                if (optimise_beta and best_state is not None and best_state.get("aux_b") is not None)
                else None
            )
            for t in range(n_real):
                if not active_mask[t]:
                    continue
                if optimise_beta and best_aux_host is not None:
                    slot_aux = _slice_host_tree(best_aux_host, t, np)
                    beta_pct = 0.0
                    if beta_check_fn is not None:
                        beta_pct = float(beta_check_fn(slot_aux, int(padded_specs[t].length)))
                    elif design_paths is not None:
                        beta_tmp_dir = (
                            eff_stage_dir
                            if (defer_sibling_publication and t >= 1 and eff_stage_dir is not None)
                            else design_paths["Trajectory"]
                        )
                        tmp_beta_pdb = os.path.join(
                            beta_tmp_dir,
                            f".{padded_specs[t].design_name}.beta_check.pdb",
                        )
                        try:
                            tmp_adapter = BatchedTrajectoryAdapter(
                                best_aux=slot_aux,
                                last_aux=slot_aux,
                                log_history=log_histories[t],
                                best_metric=0.0,
                                target_len=target_len,
                                binder_len=int(padded_specs[t].length),
                                lengths=lengths_attr,
                                sequence=_decode_hard_sequence(slot_aux, padded_specs[t].length),
                            )
                            try:
                                tmp_adapter.save_pdb(tmp_beta_pdb)
                            except Exception as pdb_exc:
                                raise BatchedWavePublicationError(
                                    f"Failed to write beta-check PDB {tmp_beta_pdb!r} for {padded_specs[t].design_name!r}: {pdb_exc}"
                                ) from pdb_exc
                            from .biopython_utils import calc_ss_percentage

                            try:
                                _, beta_pct, *_ = calc_ss_percentage(tmp_beta_pdb, advanced_settings, "B")
                            except Exception:
                                beta_pct = 0.0
                        finally:
                            if os.path.exists(tmp_beta_pdb):
                                try:
                                    os.remove(tmp_beta_pdb)
                                except OSError:
                                    pass
                    if float(beta_pct) > 15.0:
                        beta_detected[t] = True
                        slot_recycles[t] = beta_recycles
                ctrl = ee_ctrls[t]
                if ctrl is not None:
                    ctrl.set_beta_detected(beta_detected[t])
                    try:
                        ctrl.check_step(_LogOnlyModelView(log_histories[t]), 50, force_allow_step50=True)
                    except EarlyExitTriggered as exc:
                        active_mask[t] = False
                        terminated[t] = "LowConfidence"
                        exit_gates[t] = exc.gate_name
                        failed_reasons[t] = str(exc)
                        _record_failure(t, "Trajectory_early_exit")

        # Stage 1b: remaining logits steps (e.g. 25 steps -> Step 75 early-exit checkpoint).
        logits_rem = soft_iters - s1a_iters
        if logits_rem > 0 and any(active_mask):
            _run_grouped_grad_substage("s1b_logits", logits_rem, soft=0.0, e_soft=1.0, dropout=True, save_best=True, clear_best=True)
            # Idempotent Stage-1b boundary Step-75 check (matches colabdesign_utils.py:2103).
            from .early_exit import EarlyExitTriggered

            for t in range(n_real):
                if active_mask[t] and ee_ctrls[t] is not None and len(log_histories[t]) >= 75:
                    try:
                        ee_ctrls[t].check_step(_LogOnlyModelView(log_histories[t]), 75)
                    except EarlyExitTriggered as exc:
                        active_mask[t] = False
                        terminated[t] = "LowConfidence"
                        exit_gates[t] = exc.gate_name
                        failed_reasons[t] = str(exc)
                        _record_failure(t, "Trajectory_early_exit")

        # Stage 2: Softmax optimization.
        if temp_iters > 0 and any(active_mask):
            _run_grouped_grad_substage("s2_soft", temp_iters, soft=1.0, temp=1.0, e_temp=1e-2, dropout=True, save_best=True, clear_best=True)
            sm_plddts = _best_plddts()
            for t in range(n_real):
                if active_mask[t] and sm_plddts[t] <= 0.65 and not eff_bypass:
                    active_mask[t] = False
                    terminated[t] = "LowConfidence"
                    exit_gates[t] = "S2_120"
                    failed_reasons[t] = f"softmax_plddt={sm_plddts[t]:.2f}<=0.65"
                    _record_failure(t, "Trajectory_softmax_pLDDT")

        # Stage 3: One-hot optimization.
        if hard_iters > 0 and any(active_mask):
            _run_grouped_grad_substage("s3_hard", hard_iters, soft=1.0, hard=1.0, temp=1e-2, dropout=False, save_best=True, clear_best=True)
            oh_plddts = _best_plddts()
            for t in range(n_real):
                if active_mask[t] and oh_plddts[t] <= 0.65 and not eff_bypass:
                    active_mask[t] = False
                    terminated[t] = "LowConfidence"
                    exit_gates[t] = "S3_125"
                    failed_reasons[t] = f"onehot_plddt={oh_plddts[t]:.2f}<=0.65"
                    _record_failure(t, "Trajectory_one-hot_pLDDT")

        # Stage 4: PSSM semigreedy search via vmapped forward fn (grouped by slot recycle count).
        sg_last_aux_slots: dict[int, dict[str, Any]] = {}
        if greedy_iters > 0 and any(active_mask):
            greedy_tries = max(1, math.ceil(int(specs[0].length) * (greedy_pct / 100.0)))
            sg_sched = full_sched[cursor : cursor + greedy_iters + 1]
            cursor += greedy_iters + 1
            if last_aux_b is not None and isinstance(last_aux_b.get("seq"), Mapping) and "logits" in last_aux_b["seq"]:
                start_seq_b = np.asarray(jax.device_get(last_aux_b["seq"]["logits"])).argmax(axis=-1)
            else:
                start_seq_b = np.asarray(jax.device_get(params_b["seq"])).argmax(axis=-1)
            start_plddt_b = (
                np.asarray(jax.device_get(last_aux_b["plddt"]), dtype=np.float64)
                if (last_aux_b is not None and "plddt" in last_aux_b)
                else np.zeros((bs, target_len + int(specs[0].length)), dtype=np.float64)
            )
            sg_groups: dict[int, list[bool]] = {}
            for t in range(bs):
                if active_mask[t]:
                    rc = slot_recycles[t]
                    if rc not in sg_groups:
                        sg_groups[rc] = [False] * bs
                    sg_groups[rc][t] = True
            for rc_val, g_mask in sorted(sg_groups.items()):
                t_sg = time.monotonic()
                sg_res = engine.run_semigreedy_stage(
                    iters=greedy_iters,
                    tries=greedy_tries,
                    start_seq_b=start_seq_b,
                    start_plddt_b=start_plddt_b,
                    seq_logits_b=None,
                    slot_keys=slot_keys,
                    active_mask=g_mask,
                    model_schedule=sg_sched,
                    num_recycles=rc_val,
                    seeds=[sp.seed for sp in padded_specs],
                    bias_b=bias_b,
                    best_state=best_state,
                    save_best=True,
                    log_histories=log_histories,
                    terminated=terminated,
                    exit_gates=exit_gates,
                    failed_reasons=failed_reasons,
                    nonfinite_skips=nonfinite_skips,
                )
                sg_dt = time.monotonic() - t_sg
                for t in range(bs):
                    if g_mask[t]:
                        active_mask[t] = sg_res["active_mask"][t]
                        stage_durations[t]["s4_semigreedy"] = (
                            stage_durations[t].get("s4_semigreedy", 0.0) + sg_dt
                        )
                        if isinstance(sg_res.get("last_aux_slots"), Mapping) and t in sg_res["last_aux_slots"]:
                            sg_last_aux_slots[t] = sg_res["last_aux_slots"][t]
                if all(g_mask):
                    slot_keys = sg_res["slot_keys"]
                else:
                    slot_keys = _where_batch_tree(jnp.asarray(g_mask, dtype=bool), sg_res["slot_keys"], slot_keys, jnp)
                best_state = sg_res["best_state"]
                terminated = sg_res["terminated"]
                exit_gates = sg_res["exit_gates"]
                failed_reasons = sg_res["failed_reasons"]
                nonfinite_skips = sg_res["nonfinite_skips"]

    else:  # 3stage
        sg_last_aux_slots = {}
        if soft_iters > 0 and any(active_mask):
            _run_grad_substage("s1_logits", soft_iters, soft=0.0, e_soft=1.0, dropout=True, save_best=True)
        if temp_iters > 0 and any(active_mask):
            _run_grad_substage("s2_soft", temp_iters, soft=1.0, temp=1.0, e_temp=1e-2, dropout=True, save_best=True)
        if hard_iters > 0 and any(active_mask):
            _run_grad_substage(
                "s3_hard",
                hard_iters,
                soft=1.0,
                hard=1.0,
                temp=1e-2,
                dropout=False,
                save_best=True,
                num_models_per_step=len(model_pool),
                all_model_nums=model_pool,
            )

    # Single batched host fetch of winning & final trees for all real slots.
    cached_best_params_host = (
        _to_host_tree(best_state["params_b"], jax, np)
        if (best_state is not None and best_state.get("params_b") is not None)
        else None
    )
    cached_best_aux_host = (
        _to_host_tree(best_state["aux_b"], jax, np)
        if (best_state is not None and best_state.get("aux_b") is not None)
        else None
    )
    cached_last_aux_host = (
        _to_host_tree(last_aux_b, jax, np)
        if last_aux_b is not None
        else None
    )
    has_finite_host = (
        np.asarray(jax.device_get(best_state["has_finite_b"]), dtype=bool)
        if (best_state is not None and best_state.get("has_finite_b") is not None)
        else np.zeros((bs,), dtype=bool)
    )
    best_step_idx_host = (
        np.asarray(jax.device_get(best_state["best_step_idx_b"]), dtype=np.int64)
        if (best_state is not None and best_state.get("best_step_idx_b") is not None)
        else None
    )
    elapsed_total = time.monotonic() - wave_t0

    want_plots = bool(advanced_settings.get("save_design_trajectory_plots", False))
    outcomes: list[BatchedTrajectoryOutcome] = []
    staged_paths_created: list[str] = []
    try:
        for t in range(n_real):
            sp = specs[t]
            b_params, b_aux, b_metric = _extract_best_slot_snapshot(
                best_state,
                t,
                last_params_b if last_params_b is not None else params_b,
                last_aux_b,
                jax,
                np,
                cached_best_params_host=cached_best_params_host,
                cached_best_aux_host=cached_best_aux_host,
            )
            slot_has_finite = bool(has_finite_host[t]) or (
                t in ((best_state or {}).get("host_overrides") or {})
            )
            seq_str = _decode_hard_sequence(b_aux, sp.length) if slot_has_finite else ""
            if "log" not in b_aux or not isinstance(b_aux.get("log"), Mapping):
                best_idx = int(best_step_idx_host[t]) if best_step_idx_host is not None else -1
                if 0 <= best_idx < len(log_histories[t]):
                    b_aux["log"] = dict(log_histories[t][best_idx])
                else:
                    b_aux["log"] = dict(log_histories[t][-1]) if log_histories[t] else {}
            else:
                b_aux["log"] = dict(b_aux["log"])
            if t in sg_last_aux_slots:
                l_aux = dict(sg_last_aux_slots[t])
            elif cached_last_aux_host is not None:
                l_aux = _slice_host_tree(cached_last_aux_host, t, np)
            else:
                l_aux = dict(b_aux)
            l_aux["log"] = dict(log_histories[t][-1]) if log_histories[t] else dict(b_aux["log"])

            final_plddt = _compute_binder_plddt(b_aux, target_len, sp.length)
            adapter = BatchedTrajectoryAdapter(
                best_aux=b_aux,
                last_aux=l_aux,
                log_history=log_histories[t],
                best_metric=b_metric,
                target_len=target_len,
                binder_len=sp.length,
                lengths=lengths_attr,
                sequence=seq_str,
            )

            # When defer_sibling_publication=True, stage ALL slots (including slot 0) first
            # so a PDB write failure on slot k rolls back every staged file with zero partial
            # canonical PDBs or failure_csv mutations; slot 0 is promoted atomically after all
            # slots succeed.
            stage_this_slot = bool(defer_sibling_publication and eff_stage_dir is not None)
            pdb_path: str | None = None
            staged_pdb_path: str | None = None
            work_pdb_path: str | None = None
            if design_paths is not None:
                out_dir = eff_stage_dir if stage_this_slot else design_paths["Trajectory"]
                model_pdb_path = os.path.join(out_dir, f"{sp.design_name}.pdb")
                tmp_pdb = os.path.join(
                    out_dir,
                    f".{sp.design_name}.{os.getpid()}.tmp.pdb",
                )
                try:
                    try:
                        adapter.save_pdb(tmp_pdb)
                        os.replace(tmp_pdb, model_pdb_path)
                    except Exception as pdb_exc:
                        raise BatchedWavePublicationError(
                            f"Failed to write trajectory PDB {model_pdb_path!r} for {sp.design_name!r}: {pdb_exc}"
                        ) from pdb_exc
                    work_pdb_path = model_pdb_path
                    if stage_this_slot:
                        staged_pdb_path = model_pdb_path
                        staged_paths_created.append(model_pdb_path)
                    else:
                        pdb_path = model_pdb_path
                finally:
                    if os.path.exists(tmp_pdb):
                        try:
                            os.remove(tmp_pdb)
                        except OSError:
                            pass

            # Post-design clash / pLDDT / contacts checks when PDB was saved.
            if not terminated[t] and work_pdb_path is not None and os.path.isfile(work_pdb_path):
                from .biopython_utils import calculate_clash_score, hotspot_residues

                ca_clashes = calculate_clash_score(work_pdb_path, 2.5, only_ca=True)
                if ca_clashes > 0 and not eff_bypass:
                    terminated[t] = "Clashing"
                    exit_gates[t] = "CLASH"
                    failed_reasons[t] = f"ca_clashes={ca_clashes}"
                    _record_failure(t, "Trajectory_Clashes")
                elif final_plddt < 0.7 and not eff_bypass:
                    terminated[t] = "LowConfidence"
                    exit_gates[t] = "FINAL_PLDDT"
                    failed_reasons[t] = f"final_plddt={final_plddt:.2f}<0.7"
                    _record_failure(t, "Trajectory_final_pLDDT")
                else:
                    contacts_n = len(hotspot_residues(work_pdb_path).items())
                    if contacts_n < 3 and not eff_bypass:
                        terminated[t] = "LowConfidence"
                        exit_gates[t] = "CONTACTS"
                        failed_reasons[t] = f"contacts={contacts_n}<3"
                        _record_failure(t, "Trajectory_Contacts")

            # ipSAE calculation on surviving trajectories.
            ipsae_val: float | None = None
            if not terminated[t] and "pae" in b_aux:
                try:
                    from .ipsae_utils import calculate_ipsae

                    traj_ipsae = calculate_ipsae(np.asarray(b_aux["pae"]), target_len, sp.length)
                    ipsae_val = float(traj_ipsae["ipSAE"])
                except Exception:
                    ipsae_val = None

            b_aux["log"]["ipSAE"] = ipsae_val
            l_aux["log"]["ipSAE"] = ipsae_val
            traj_metrics = _round_trajectory_metrics(b_aux["log"])
            b_aux["log"]["terminate"] = terminated[t]
            b_aux["log"]["exit_gate"] = exit_gates[t]
            l_aux["log"]["terminate"] = terminated[t]
            l_aux["log"]["exit_gate"] = exit_gates[t]

            # Move terminated PDB into Trajectory/LowConfidence or Trajectory/Clashing (non-staged path only).
            if not stage_this_slot and terminated[t] and pdb_path is not None and design_paths is not None and os.path.exists(pdb_path):
                dest_dir = design_paths.get(f"Trajectory/{terminated[t]}")
                if dest_dir:
                    dest_path = os.path.join(dest_dir, os.path.basename(pdb_path))
                    shutil.move(pdb_path, dest_path)
                    pdb_path = dest_path

            # Shadow replay ALWAYS runs first so causal step checkpoints precede pre_mpnn.
            ee_summary: dict[str, Any] | None = None
            ctrl = ee_ctrls[t]
            if ctrl is not None:
                if getattr(getattr(ctrl, "policy", None), "mode", None) == "shadow":
                    ctrl.evaluate_shadow_from_log(log_histories[t], stock_s1_failed=stock_s1_failed[t])
                if not defer_sibling_publication and not terminated[t]:
                    pre_hit = ctrl.check_pre_mpnn(traj_metrics)
                    if pre_hit is not None:
                        terminated[t] = "LowConfidence"
                        exit_gates[t] = "EARLY_EXIT_PRE_MPNN"
                        failed_reasons[t] = "early_exit_pre_mpnn"
                        b_aux["log"]["terminate"] = terminated[t]
                        b_aux["log"]["exit_gate"] = exit_gates[t]
                        l_aux["log"]["terminate"] = terminated[t]
                        l_aux["log"]["exit_gate"] = exit_gates[t]
                        if pdb_path is not None and design_paths is not None and os.path.exists(pdb_path):
                            dest_dir = design_paths.get("Trajectory/LowConfidence")
                            if dest_dir:
                                dest_path = os.path.join(dest_dir, os.path.basename(pdb_path))
                                shutil.move(pdb_path, dest_path)
                                pdb_path = dest_path
                        _record_failure(t, "Trajectory_early_exit")
                ee_summary = ctrl.summary_dict()

            if want_plots and design_paths is not None and not stage_this_slot:
                try:
                    from .design_loop import render_trajectory_plots_oo

                    render_trajectory_plots_oo(adapter, sp.design_name, dict(design_paths))
                except Exception:
                    pass

            outcomes.append(
                BatchedTrajectoryOutcome(
                    design_name=sp.design_name,
                    length=int(sp.length),
                    seed=int(sp.seed),
                    helicity_value=float(sp.helicity_value),
                    sequence=seq_str,
                    best_params=b_params,
                    best_aux=b_aux,
                    last_aux=l_aux,
                    log_history=log_histories[t],
                    pdb_path=pdb_path,
                    terminated=terminated[t],
                    exit_gate=exit_gates[t],
                    failed_reason=failed_reasons[t],
                    nonfinite_skips=nonfinite_skips[t],
                    early_exit_summary=ee_summary,
                    beta_detected=beta_detected[t],
                    ipSAE=ipsae_val,
                    trajectory_metrics=traj_metrics,
                    stage_durations_s=dict(stage_durations[t]),
                    elapsed_s=elapsed_total,
                    trajectory=adapter,
                    meta=dict(sp.meta),
                    staged_pdb_path=staged_pdb_path,
                    deferred_failures=tuple(deferred_failures[t]),
                    published=not stage_this_slot,
                    render_plots_on_publish=bool(want_plots and stage_this_slot),
                )
            )
        # All slots succeeded: now atomically promote slot 0 when defer_sibling_publication=True.
        if defer_sibling_publication and outcomes:
            outcomes[0].publish_to_canonical(design_paths, failure_csv)
    except BaseException:
        for outcome in outcomes:
            outcome.discard_staged()
        for spath in staged_paths_created:
            if os.path.exists(spath):
                try:
                    os.remove(spath)
                except OSError:
                    pass
        raise
    return outcomes
