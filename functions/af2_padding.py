# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Production single-JIT adaptive length-bucket padding for AF2 validation & design.

Keeps exact-length execution 100% untouched whenever ``distinct_lengths <= slots``
or the corresponding toggle (``FREEBINDCRAFT_PAD_VALIDATION`` /
``FREEBINDCRAFT_PAD_DESIGN``) is ``off``. When ``auto`` (default) and a campaign's
binder-length range exceeds the resident LRU slot count (or when forced via ``on``),
plans optimal DP bucket capacities via ``functions.padding.plan_capacities`` so all
lengths in a bucket share ONE compiled single-JIT XLA executable.

Critical correctness invariants:
  1. ``asym_id``, ``entity_id``, and ``sym_id`` are padded with a distinct chain
     sentinel (``>= 255`` and ``> max(real_ids)``), NEVER ``0``, preventing padded
     residues from sharing ``asym_id_same`` or ``multichain_mask`` with chain 0.
  2. ``seq_mask``, ``msa_mask``, ``extra_msa_mask``, ``template_all_atom_mask``,
     ``template_pseudo_beta_mask``, ``atom14/37_atom_exists``, padded
     ``target_feat``/``msa_feat``, ``params['seq']``/``bias``, and recycled padded
     ``prev`` rows are strictly masked to ``0`` via NaN-safe double-``jnp.where``.
  3. Dynamic ``_fbc_pad_binder_mask``, ``_fbc_pad_target_mask``,
     ``_fbc_pad_binder_seq_mask``, and scalar ``_fbc_pad_target_len`` /
     ``_fbc_pad_binder_len`` replace every trailing ``[-bL:]`` slice and static
     NumPy mask across ColabDesign and BindCraft losses (``plddt``, ``exp_res``,
     ``pae``, ``i_pae``, ``con``, ``i_con``, ``ptm``, ``i_ptm``, ``seq_ent``,
     ``rg``, ``helix``, ``NC``), and dead binder gradients are explicitly zeroed
     inside ``grad_fn``.
  4. Outputs are cropped cleanly back to ``[0:real_total]`` (and ``[0:real_binder]``
     for sequence/gradient tensors) before returning to callers, ``save_pdb``,
     ``calculate_ipsae``, MPNN, or downstream validation.

Zero heavy top-level imports (enforced by ``scripts/lint_repo.py``).
"""
from __future__ import annotations

import math
import os
import sys
import warnings
from typing import Any, Mapping

from .padding import choose_capacity, plan_capacities

DEFAULT_LENGTH_BUCKETS: tuple[int, ...] = ()

PAD_VALIDATION_ENV = "FREEBINDCRAFT_PAD_VALIDATION"
PAD_DESIGN_ENV = "FREEBINDCRAFT_PAD_DESIGN"
PAD_MPNN_ENV = "FREEBINDCRAFT_PAD_MPNN"
VALIDATION_LENGTH_RANGE_ENV = "BINDCRAFT_VALIDATION_LENGTH_RANGE"
DESIGN_LENGTH_RANGE_ENV = "BINDCRAFT_DESIGN_LENGTH_RANGE"

PAD_CHAIN_SENTINEL = 255
DEFAULT_PAD_ALIGNMENT = 8
DEFAULT_DESIGN_PAD_ALIGNMENT = 16
DEFAULT_FALLBACK_BUCKET_STEP = 32

_SUPPORTED_PAD_DESIGN_ALGORITHMS = frozenset({"4stage", "3stage", "2stage", "greedy"})
_AUTO_PAD_DESIGN_ALGORITHMS = _SUPPORTED_PAD_DESIGN_ALGORITHMS
_AUTO_PAD_DESIGN_BACKENDS = frozenset({"gpu", "cuda", "metal", "tpu"})

METAL_CHUNKED_THRESHOLD = 384
METAL_UNCHUNKED_STANDARD_LIMIT = 406
METAL_UNCHUNKED_NAX_LIMIT = 1024
METAL_UNCHUNKED_FBC6_MAX_LIMIT = 1280
_METAL_NAX_LARGE_N_MIN_BYTES = 128 * (1024 ** 3)
METAL_ALIGN4_ENV = "FREEBINDCRAFT_METAL_ALIGN4"
METAL_ALIGN4_MIN_LENGTH = 128
TPU_ALIGN32_ENV = "FREEBINDCRAFT_TPU_ALIGN32"
TPU_ALIGN32_MIN_LENGTH = 128
TPU_ALIGN8_MIN_LENGTH = 32

# fbc6+ (caps & 0x40, O(N^2) dBias) live-budget tiers calibrated from M5 Max ri_phys peaks
# (640: 23.8 GiB, 768: 27.5 GiB, 896: 36.5 GiB, 1024: 38.5 GiB, 1280: 61.0 GiB).
METAL_GRAD_UNCHUNKED_TIERS_FBC6_GIB: tuple[tuple[float, int], ...] = (
    (0.0, 384),
    (18.0, 448),
    (24.0, 512),
    (32.0, 640),
    (40.0, 768),
    (48.0, 896),
    (52.0, 1024),
    (72.0, 1280),
)
# fbc6+ forward-only val peaks: 640: 8.8 GiB, 1024: 10.9 GiB, 1280: 12.8 GiB.
METAL_VAL_UNCHUNKED_TIERS_FBC6_GIB: tuple[tuple[float, int], ...] = (
    (0.0, 512),
    (12.0, 640),
    (16.0, 896),
    (20.0, 1024),
    (24.0, 1280),
)

_TRUE_VALUES = frozenset({"1", "true", "t", "yes", "y", "on"})
_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})


def parse_pad_mode(
    env_name: str = PAD_VALIDATION_ENV,
    *,
    default: str = "auto",
    environ: Mapping[str, str] | None = None,
) -> str:
    """Parse ``auto|on|off`` padding policy from ``env_name``."""
    env = os.environ if environ is None else environ
    raw = env.get(env_name)
    if raw is None or not str(raw).strip():
        return default
    norm = str(raw).strip().lower()
    if norm == "auto":
        return "auto"
    if norm in _TRUE_VALUES:
        return "on"
    if norm in _FALSE_VALUES:
        return "off"
    warnings.warn(
        f"Invalid {env_name}={raw!r}; expected auto, on, or off. Using {default!r}.",
        RuntimeWarning,
    )
    return default


def is_padding_enabled(*, environ: Mapping[str, str] | None = None) -> bool:
    """Return True when validation padding is explicitly forced on via environment.

    Under the default ``auto`` mode (with no range context), returns ``False`` so
    fixed-length runs and narrow ranges stay strictly exact.
    """
    return parse_pad_mode(PAD_VALIDATION_ENV, default="auto", environ=environ) == "on"


def parse_length_range_env(
    env_name: str = VALIDATION_LENGTH_RANGE_ENV,
    *,
    environ: Mapping[str, str] | None = None,
) -> tuple[int, int] | None:
    """Parse an inclusive ``min,max`` binder length range from environment, or ``None``."""
    env = os.environ if environ is None else environ
    raw = env.get(env_name)
    if raw is None or not str(raw).strip():
        return None
    text = str(raw).strip().replace("-", ",").replace(":", ",")
    parts = [p.strip() for p in text.split(",") if p.strip()]
    if len(parts) == 1:
        try:
            val = int(parts[0])
            return (val, val) if val >= 1 else None
        except ValueError:
            return None
    if len(parts) != 2:
        return None
    try:
        lo, hi = int(parts[0]), int(parts[1])
    except ValueError:
        return None
    if lo < 1 or hi < 1:
        return None
    return (min(lo, hi), max(lo, hi))


def normalize_length_range(
    length_range: tuple[int, int] | list[int] | None,
) -> tuple[int, int] | None:
    """Normalize a 1- or 2-element binder length range into ``(min_len, max_len)``."""
    if length_range is None:
        return None
    try:
        vals = [int(x) for x in length_range]
    except (TypeError, ValueError):
        return None
    if not vals or min(vals) < 1:
        return None
    return (min(vals), max(vals))


def select_padded_length(
    length: int,
    *,
    buckets: tuple[int, ...] | None = None,
    enabled: bool = False,
) -> int:
    """Return the padded length for ``length`` (identity when disabled or no buckets)."""
    length_i = int(length)
    if not enabled or not buckets:
        return length_i
    return choose_capacity(length_i, tuple(int(b) for b in buckets))


def unpad_output(arr, actual_length: int):
    """Strip trailing residue padding back to ``actual_length`` along axis 0."""
    shape = getattr(arr, "shape", None)
    if shape is not None and len(shape) >= 1 and int(shape[0]) > int(actual_length):
        return arr[: int(actual_length)]
    return arr


def _clamp_capacity_to_cuda_limit(real_total: int, capacity: int, cuda_limit: int | None) -> int:
    """Never pad an unchunked input across the CUDA subbatch threshold."""
    if cuda_limit is not None:
        lim = int(cuda_limit)
        if lim > 0 and real_total <= lim < capacity:
            return lim
    return int(capacity)


def _is_tight_vram_card(effective_vram_gib: float | None) -> bool:
    """Return True when effective CUDA VRAM is known and below the 40 GiB tight-VRAM threshold."""
    if effective_vram_gib is None:
        return False
    try:
        vram = float(effective_vram_gib)
    except (TypeError, ValueError):
        return False
    return math.isfinite(vram) and 0.0 < vram < 40.0


def _parse_env_mib_to_gib(name: str, env: Mapping[str, str]) -> float | None:
    raw = env.get(name)
    if raw is None or not str(raw).strip():
        return None
    try:
        mb = int(str(raw).strip())
        return float(mb) / 1024.0 if mb > 0 else None
    except ValueError:
        return None


def _resolve_metal_budget_gib(
    *,
    env: Mapping[str, str],
    total_bytes: int | None,
    co_tenants: int,
    budget_gib: float | None,
) -> float | None:
    """Resolve effective per-worker Metal unified-memory budget in GiB."""
    if budget_gib is not None:
        try:
            val = float(budget_gib)
            return val if math.isfinite(val) and val > 0.0 else None
        except (TypeError, ValueError):
            return None
    sys_gib = _parse_env_mib_to_gib("METALJAX_MEM_SYS_MB", env)
    if sys_gib is None and total_bytes is not None and int(total_bytes) > 0:
        sys_gib = (float(total_bytes) * 0.75) / float(1024 ** 3)
    candidates: list[float] = []
    if sys_gib is not None and sys_gib > 0.0:
        candidates.append(sys_gib / float(max(1, co_tenants)))
    proc_gib = _parse_env_mib_to_gib("METALJAX_MEM_BUDGET_MB", env)
    if proc_gib is not None and proc_gib > 0.0:
        candidates.append(proc_gib)
    return min(candidates) if candidates else None


def _resolve_metal_o2_tier_limit(budget_gib: float | None, *, validation_only: bool) -> int:
    tiers = (
        METAL_VAL_UNCHUNKED_TIERS_FBC6_GIB
        if validation_only
        else METAL_GRAD_UNCHUNKED_TIERS_FBC6_GIB
    )
    cap = tiers[0][1]
    if budget_gib is None:
        return cap
    try:
        b = float(budget_gib)
    except (TypeError, ValueError):
        return cap
    if not math.isfinite(b) or b <= 0.0:
        return cap
    for min_gib, max_len in tiers:
        if b >= min_gib:
            cap = max_len
    return cap


def _extract_o2_dbias_from_flash_info(info: Any, metal_utils_mod: Any = None) -> bool:
    """Decode active ``fbc6+`` ``O(N^2)`` dBias support from ``metal_effective_flash_info``."""
    if not isinstance(info, Mapping):
        return False
    if info.get("verified") is False or not info.get("active", False):
        return False
    if "o2_dbias" in info and info["o2_dbias"] is not None:
        return bool(info["o2_dbias"])
    raw_caps = info.get("caps")
    if raw_caps is not None:
        try:
            caps_int = int(raw_caps, 0) if isinstance(raw_caps, str) else int(raw_caps)
            return bool(caps_int & 0x40)
        except (TypeError, ValueError):
            pass
    if metal_utils_mod is not None:
        o2_fn = getattr(metal_utils_mod, "metal_plugin_has_o2_dbias", None)
        if callable(o2_fn):
            try:
                return bool(o2_fn())
            except Exception:
                return False
    return False


def _detect_metal_o2_dbias(
    *,
    environ: Mapping[str, str] | None = None,
    nax_qualified: bool | None = None,
) -> bool:
    """Lazily query ``metal_utils`` for active ``fbc6+`` (``caps & 0x40``) support."""
    if nax_qualified is False:
        return False
    env = os.environ if environ is None else environ
    try:
        from . import metal_utils

        info_fn = getattr(metal_utils, "metal_effective_flash_info", None)
        if callable(info_fn):
            info = info_fn(environ=env)
            return _extract_o2_dbias_from_flash_info(info, metal_utils)
        o2_fn = getattr(metal_utils, "metal_plugin_has_o2_dbias", None)
        if callable(o2_fn):
            return bool(o2_fn())
    except Exception:
        return False
    return False


def _metal_align4_enabled(environ: Mapping[str, str] | None = None) -> bool:
    """Strict opt-in parser for ``FREEBINDCRAFT_METAL_ALIGN4`` (default off)."""
    env = os.environ if environ is None else environ
    raw = env.get(METAL_ALIGN4_ENV)
    if raw is None:
        return False
    return str(raw).strip().lower() in _TRUE_VALUES


def resolve_metal_align4_capacity(
    real_total: int,
    *,
    backend: str,
    o2_dbias: bool = False,
    environ: Mapping[str, str] | None = None,
) -> int:
    """Return ``ceil4(real_total)`` for opt-in Metal ``fbc6+/fbc7+`` alignment when ``N > 128``.

    Strictly opt-in via ``FREEBINDCRAFT_METAL_ALIGN4=1`` (default ``0``) so odd
    fixed-length targets such as PD-L1 (``N=179 -> 180``) can be A/B benchmarked
    against exact length execution on ``fbc7``'s ``N % 4 == 0`` V3 Flash tile
    without changing default fixed-length behavior.
    """
    real_i = int(real_total)
    if real_i < 1:
        raise ValueError(f"real_total must be positive, got {real_total!r}")
    if str(backend or "").strip().lower() != "metal":
        return real_i
    if not bool(o2_dbias) or not _metal_align4_enabled(environ):
        return real_i
    if real_i <= METAL_ALIGN4_MIN_LENGTH or (real_i % 4) == 0:
        return real_i
    return ((real_i + 3) // 4) * 4


def _maybe_apply_metal_align4(
    real_i: int,
    *,
    backend_norm: str | None,
    o2_dbias: bool | None,
    limits: tuple[int | None, ...],
    up_lim: int | None,
    no_pad_above: bool,
    environ: Mapping[str, str] | None,
) -> tuple[int, bool]:
    """Apply opt-in ``FREEBINDCRAFT_METAL_ALIGN4`` on otherwise exact Metal paths."""
    if backend_norm != "metal" or not _metal_align4_enabled(environ):
        return real_i, False
    if up_lim is not None and real_i > up_lim:
        return real_i, False
    active_lims = [int(x) for x in limits if x is not None and int(x) > 0]
    min_lim = min(active_lims) if active_lims else None
    if no_pad_above and min_lim is not None and real_i > min_lim:
        return real_i, False
    eff_o2 = _detect_metal_o2_dbias(environ=environ) if o2_dbias is None else bool(o2_dbias)
    aligned = resolve_metal_align4_capacity(
        real_i, backend=backend_norm, o2_dbias=eff_o2, environ=environ
    )
    for lim_v in active_lims:
        aligned = _clamp_capacity_to_cuda_limit(real_i, aligned, lim_v)
    aligned = _clamp_capacity_to_cuda_limit(real_i, aligned, up_lim)
    if aligned > real_i:
        return aligned, True
    return real_i, False


def tpu_align32_enabled(
    *,
    environ: Mapping[str, str] | None = None,
    ariax_active: bool | None = None,
) -> bool:
    """Return True when Cloud TPU alignment padding (ceil32 for N>=128, ceil8 for N>=32) is enabled.

    Default ON when ``ariax-formers`` Cloud TPU Mosaic is active (so non-multiple-of-32
    fixed-length targets like U146->160, P218->224, C406->416 unlock VMEM-resident
    TriMul/TriAttn and deferred PairBoundary kernels), and default OFF on legacy TPU.
    Override explicitly via ``FREEBINDCRAFT_TPU_ALIGN32=1|0``.
    """
    env = os.environ if environ is None else environ
    raw = env.get(TPU_ALIGN32_ENV)
    if raw is not None and str(raw).strip() != "":
        norm = str(raw).strip().lower()
        if norm in _TRUE_VALUES:
            return True
        if norm in _FALSE_VALUES:
            return False
    if ariax_active is not None:
        return bool(ariax_active)
    try:
        from . import ariax_formers_bridge

        return bool(ariax_formers_bridge.is_tpu_ariax_active())
    except Exception:
        return False


def resolve_tpu_align32_capacity(
    real_total: int,
    *,
    backend: str,
    environ: Mapping[str, str] | None = None,
    ariax_active: bool | None = None,
) -> int:
    """Return TPU Mosaic-aligned capacity (ceil32 for N>=128, ceil8 for 32<=N<128)."""
    real_i = int(real_total)
    if real_i < 1:
        raise ValueError(f"real_total must be positive, got {real_total!r}")
    if str(backend or "").strip().lower() != "tpu":
        return real_i
    if not tpu_align32_enabled(environ=environ, ariax_active=ariax_active):
        return real_i
    if real_i >= TPU_ALIGN32_MIN_LENGTH:
        step = 32
    elif real_i >= TPU_ALIGN8_MIN_LENGTH:
        step = 8
    else:
        return real_i
    if (real_i % step) == 0:
        return real_i
    return ((real_i + step - 1) // step) * step


def _maybe_apply_tpu_align32(
    real_i: int,
    *,
    backend_norm: str | None,
    limits: tuple[int | None, ...],
    up_lim: int | None,
    no_pad_above: bool,
    environ: Mapping[str, str] | None,
) -> tuple[int, bool]:
    """Apply TPU Mosaic ceil32/ceil8 alignment on otherwise exact TPU paths."""
    if backend_norm != "tpu" or not tpu_align32_enabled(environ=environ):
        return real_i, False
    if up_lim is not None and real_i > up_lim:
        return real_i, False
    active_lims = [int(x) for x in limits if x is not None and int(x) > 0]
    min_lim = min(active_lims) if active_lims else None
    if no_pad_above and min_lim is not None and real_i > min_lim:
        return real_i, False
    aligned = resolve_tpu_align32_capacity(real_i, backend=backend_norm, environ=environ)
    for lim_v in active_lims:
        aligned = _clamp_capacity_to_cuda_limit(real_i, aligned, lim_v)
    aligned = _clamp_capacity_to_cuda_limit(real_i, aligned, up_lim)
    if aligned > real_i:
        return aligned, True
    return real_i, False


def _maybe_apply_exact_backend_align(
    real_i: int,
    *,
    backend_norm: str | None,
    o2_dbias: bool | None,
    limits: tuple[int | None, ...],
    up_lim: int | None,
    no_pad_above: bool,
    environ: Mapping[str, str] | None,
) -> tuple[int, bool]:
    if backend_norm == "tpu":
        return _maybe_apply_tpu_align32(
            real_i,
            backend_norm=backend_norm,
            limits=limits,
            up_lim=up_lim,
            no_pad_above=no_pad_above,
            environ=environ,
        )
    return _maybe_apply_metal_align4(
        real_i,
        backend_norm=backend_norm,
        o2_dbias=o2_dbias,
        limits=limits,
        up_lim=up_lim,
        no_pad_above=no_pad_above,
        environ=environ,
    )


def resolve_metal_pad_limits(
    *,
    environ: Mapping[str, str] | None = None,
    total_bytes: int | None = None,
    nax_qualified: bool | None = None,
    co_tenants: int | None = None,
    validation_only: bool = False,
    o2_dbias: bool | None = None,
    budget_gib: float | None = None,
) -> tuple[int, int | None, bool]:
    """Return ``(limit, upper_limit, disallow_above_limit)`` for Apple Silicon Metal padding.

    Matches ``metal_execution_policy.py`` and ColabDesign's Metal preparation preflight:
      - ``FREEBINDCRAFT_METAL_CHUNKING=1``: subbatching activates above ``384``, so
        ``(384, None, False)`` keeps ``<= 384`` unchunked and allows padding above ``384``.
      - ``fbc6+`` (``o2_dbias=True``, i.e. plugin ``caps & 0x40`` with O(N^2) ``dBias``):
        returns ``(tier_cap, None, True)`` calibrated by effective per-worker unified-memory
        budget in GiB (grad ``384..1280``, validation ``512..1280``).
      - Legacy ``fbc5`` (``o2_dbias=False``) unchunked Metal default:
        - Solo (``co_tenants == 1``), ``>= 128 GiB`` unified memory, M5 NAX-qualified:
          ``(406, 1024, False)`` keeps ``<= 406`` from unnecessarily crossing into the
          strict ``> 406`` admission gate and caps large-N buckets at ``1024``.
        - All other Macs (``<= 96 GiB``, M1–M4 non-NAX, or packed ``co_tenants > 1``):
          ``(406, None, True)`` clamps ``<= 406`` capacities at ``406`` so padding never
          triggers a ``> 406`` ``MemoryError`` and never inflates lengths above ``406``.
    """
    env = os.environ if environ is None else environ
    if str(env.get("FREEBINDCRAFT_METAL_CHUNKING", "")).strip() == "1":
        return METAL_CHUNKED_THRESHOLD, None, False

    if co_tenants is None:
        raw_co = env.get("BINDCRAFT_GPU_CO_TENANTS")
        try:
            eff_co = max(1, int(str(raw_co).strip())) if (raw_co is not None and str(raw_co).strip()) else 1
        except ValueError:
            eff_co = 1
    else:
        eff_co = max(1, int(co_tenants))

    eff_total_bytes = total_bytes
    if eff_total_bytes is None and sys.platform == "darwin":
        try:
            page_sz = int(os.sysconf("SC_PAGE_SIZE"))
            phys_pages = int(os.sysconf("SC_PHYS_PAGES"))
            if page_sz > 0 and phys_pages > 0:
                eff_total_bytes = page_sz * phys_pages
        except (AttributeError, OSError, ValueError):
            eff_total_bytes = None

    metal_utils_mod = None
    flash_info = None
    need_flash_info = (nax_qualified is None) or (o2_dbias is None and nax_qualified is not False)
    if need_flash_info:
        try:
            from . import metal_utils as _mu

            metal_utils_mod = _mu
            info_fn = getattr(_mu, "metal_effective_flash_info", None)
            if callable(info_fn):
                flash_info = info_fn(environ=env)
        except Exception:
            metal_utils_mod = None
            flash_info = None

    if o2_dbias is None:
        if nax_qualified is False:
            eff_o2_dbias = False
        elif flash_info is not None:
            eff_o2_dbias = _extract_o2_dbias_from_flash_info(flash_info, metal_utils_mod)
        elif metal_utils_mod is not None and callable(
            getattr(metal_utils_mod, "metal_plugin_has_o2_dbias", None)
        ) and not callable(getattr(metal_utils_mod, "metal_effective_flash_info", None)):
            try:
                eff_o2_dbias = bool(metal_utils_mod.metal_plugin_has_o2_dbias())
            except Exception:
                eff_o2_dbias = False
        else:
            eff_o2_dbias = False
    else:
        eff_o2_dbias = bool(o2_dbias)

    if eff_o2_dbias:
        eff_budget_gib = _resolve_metal_budget_gib(
            env=env,
            total_bytes=eff_total_bytes,
            co_tenants=eff_co,
            budget_gib=budget_gib,
        )
        tier_cap = _resolve_metal_o2_tier_limit(
            eff_budget_gib, validation_only=bool(validation_only)
        )
        return tier_cap, None, True

    eff_nax = nax_qualified
    if eff_nax is None:
        if isinstance(flash_info, Mapping):
            eff_nax = bool(
                flash_info.get("nax_qualified", False)
                and flash_info.get("verified") is not False
                and flash_info.get("active", False)
            )
        else:
            eff_nax = False

    if (
        eff_co == 1
        and bool(eff_nax)
        and eff_total_bytes is not None
        and int(eff_total_bytes) >= _METAL_NAX_LARGE_N_MIN_BYTES
    ):
        return METAL_UNCHUNKED_STANDARD_LIMIT, METAL_UNCHUNKED_NAX_LIMIT, False

    return METAL_UNCHUNKED_STANDARD_LIMIT, None, True


def _plan_partitioned_capacity(
    real_i: int,
    *,
    lo: int,
    hi: int,
    slots_i: int,
    step: int,
    limit: int | None,
    tight_vram: bool = False,
    upper_limit: int | None = None,
    disallow_above_limit: bool = False,
    clamp_to_max: bool = False,
) -> tuple[int, bool]:
    """Plan bucket capacity, partitioning around ``limit`` (and optional ``upper_limit``).

    Never pads a length already above ``limit`` when ``slots_i == 1``, ``tight_vram``, or
    ``disallow_above_limit`` is True, and never pads a length above ``upper_limit``.
    When ``clamp_to_max`` is True (used for automatic Metal padding), the final bucket
    never exceeds ``hi`` so worker admission budgets remain exact upper bounds.
    """
    up_lim = int(upper_limit) if (upper_limit is not None and int(upper_limit) > 0) else None
    if up_lim is not None and real_i > up_lim:
        return real_i, False

    no_pad_above = bool(tight_vram or disallow_above_limit)

    def _cap_out(cap_val: int, ceiling: int | None) -> int:
        c = _clamp_capacity_to_cuda_limit(real_i, cap_val, ceiling)
        if clamp_to_max and c > hi >= real_i:
            c = hi
        return int(c)

    if limit is not None and limit > 0:
        if real_i > limit and (no_pad_above or (lo <= limit < hi and slots_i == 1)):
            return real_i, False
        if lo <= limit < hi:
            if real_i <= limit:
                lower_slots = 1 if (slots_i == 1 or no_pad_above) else max(
                    1,
                    min(
                        slots_i - 1,
                        round(slots_i * (limit - lo + 1) / float(hi - lo + 1)),
                    ),
                )
                if (limit - lo + 1) <= lower_slots:
                    return real_i, False
                caps = plan_capacities(lo, limit, lower_slots, alignment=step)
                if not caps:
                    return real_i, False
                cap = choose_capacity(real_i, caps)
                return _cap_out(cap, limit), True
            # real_i > limit and slots_i >= 2 and not no_pad_above: partition upper range [limit+1, effective_hi]
            lower_slots = max(
                1,
                min(
                    slots_i - 1,
                    round(slots_i * (limit - lo + 1) / float(hi - lo + 1)),
                ),
            )
            upper_slots = max(1, slots_i - lower_slots)
            upper_lo = limit + 1
            eff_hi = min(hi, up_lim) if up_lim is not None else hi
            if eff_hi < upper_lo or (eff_hi - upper_lo + 1) <= upper_slots:
                return real_i, False
            caps = plan_capacities(upper_lo, eff_hi, upper_slots, alignment=step)
            if not caps:
                return real_i, False
            cap = choose_capacity(real_i, caps)
            return _cap_out(cap, up_lim), True
        if lo > limit and up_lim is not None:
            return _plan_partitioned_capacity(
                real_i,
                lo=lo,
                hi=hi,
                slots_i=slots_i,
                step=step,
                limit=up_lim,
                tight_vram=tight_vram,
                upper_limit=None,
                disallow_above_limit=True,
                clamp_to_max=clamp_to_max,
            )
    caps = plan_capacities(lo, hi, slots_i, alignment=step)
    if not caps:
        return real_i, False
    cap = choose_capacity(real_i, caps)
    cap = _cap_out(cap, limit)
    return _cap_out(cap, up_lim), True


def resolve_validation_capacity(
    real_total: int,
    *,
    min_total: int | None = None,
    max_total: int | None = None,
    slots: int = 1,
    cuda_limit: int | None = None,
    alignment: int = DEFAULT_PAD_ALIGNMENT,
    mode: str | None = None,
    backend: str | None = None,
    effective_vram_gib: float | None = None,
    upper_limit: int | None = None,
    disallow_above_limit: bool | None = None,
    o2_dbias: bool | None = None,
    environ: Mapping[str, str] | None = None,
) -> tuple[int, bool]:
    """Resolve ``(capacity, padded_active)`` for AF2 validation.

    Returns ``(real_total, False)`` whenever:
      - ``mode == "off"``, OR
      - ``mode == "auto"`` and either no range is known or ``distinct_lengths <= slots``
        (unless opt-in ``FREEBINDCRAFT_METAL_ALIGN4=1`` aligns odd ``N > 128`` on
        ``fbc6+/fbc7+`` Metal).

    When adaptive padding activates, returns ``(capacity, True)`` even when
    ``real_total == capacity`` at a bucket's upper boundary so all lengths in the
    bucket share one canonical compiled XLA graph.
    """
    real_i = int(real_total)
    if real_i < 1:
        raise ValueError(f"real_total must be positive, got {real_total!r}")
    eff_mode = (
        parse_pad_mode(PAD_VALIDATION_ENV, default="auto", environ=environ)
        if mode is None
        else str(mode).strip().lower()
    )
    if eff_mode == "off":
        return real_i, False

    slots_i = max(1, int(slots))
    step = max(1, int(alignment))
    backend_norm = str(backend).strip().lower() if backend is not None else None
    lim = int(cuda_limit) if (cuda_limit is not None and int(cuda_limit) > 0) else None
    up_lim = int(upper_limit) if (upper_limit is not None and int(upper_limit) > 0) else None
    disallow_above = bool(disallow_above_limit) if disallow_above_limit is not None else False
    if backend_norm == "metal" and lim is None:
        lim, metal_up, metal_disallow = resolve_metal_pad_limits(
            environ=environ, validation_only=True, o2_dbias=o2_dbias
        )
        if up_lim is None:
            up_lim = metal_up
        if disallow_above_limit is None:
            disallow_above = metal_disallow
    tight_vram = _is_tight_vram_card(effective_vram_gib)
    no_pad_above = bool(tight_vram or disallow_above)

    if up_lim is not None and real_i > up_lim:
        return real_i, False

    if min_total is not None and max_total is not None:
        lo = int(min_total)
        hi = int(max_total)
        if lo > hi:
            lo, hi = hi, lo
        if real_i < lo or real_i > hi:
            if eff_mode == "auto":
                return _maybe_apply_exact_backend_align(
                    real_i,
                    backend_norm=backend_norm,
                    o2_dbias=o2_dbias,
                    limits=(lim,),
                    up_lim=up_lim,
                    no_pad_above=no_pad_above,
                    environ=environ,
                )
            lo = min(lo, real_i)
            hi = max(hi, real_i)
        width = hi - lo + 1
        if width <= slots_i:
            if eff_mode == "auto":
                return _maybe_apply_exact_backend_align(
                    real_i,
                    backend_norm=backend_norm,
                    o2_dbias=o2_dbias,
                    limits=(lim,),
                    up_lim=up_lim,
                    no_pad_above=no_pad_above,
                    environ=environ,
                )
            if no_pad_above and lim is not None and real_i > lim:
                return real_i, False
            cap = -(-real_i // step) * step
            cap = _clamp_capacity_to_cuda_limit(real_i, cap, lim)
            cap = _clamp_capacity_to_cuda_limit(real_i, cap, up_lim)
            return cap, True

        return _plan_partitioned_capacity(
            real_i,
            lo=lo,
            hi=hi,
            slots_i=slots_i,
            step=step,
            limit=lim,
            tight_vram=tight_vram,
            upper_limit=up_lim,
            disallow_above_limit=disallow_above,
            clamp_to_max=(eff_mode == "auto" and backend_norm == "metal"),
        )

    if eff_mode == "auto":
        return _maybe_apply_exact_backend_align(
            real_i,
            backend_norm=backend_norm,
            o2_dbias=o2_dbias,
            limits=(lim,),
            up_lim=up_lim,
            no_pad_above=no_pad_above,
            environ=environ,
        )

    if no_pad_above and lim is not None and real_i > lim:
        return real_i, False
    fallback_step = max(step, DEFAULT_FALLBACK_BUCKET_STEP)
    cap = -(-real_i // fallback_step) * fallback_step
    cap = _clamp_capacity_to_cuda_limit(real_i, cap, lim)
    cap = _clamp_capacity_to_cuda_limit(real_i, cap, up_lim)
    return cap, True


def is_padded_validation_model(model) -> bool:
    """Return True when ``model`` is configured as a single-JIT padded validation model."""
    return bool(getattr(model, "_fbc_padded_validation", False))


def is_padded_design_model(model) -> bool:
    """Return True when ``model`` is configured as a single-JIT padded design model."""
    return bool(getattr(model, "_fbc_padded_design", False))


def is_padded_model(model) -> bool:
    """Return True when ``model`` is configured for single-JIT padded validation OR design."""
    return is_padded_validation_model(model) or is_padded_design_model(model)


def resolve_design_capacity(
    real_total: int,
    *,
    min_total: int | None = None,
    max_total: int | None = None,
    slots: int = 1,
    cuda_limit: int | None = None,
    cuda_val_limit: int | None = None,
    alignment: int = DEFAULT_DESIGN_PAD_ALIGNMENT,
    mode: str | None = None,
    backend: str | None = None,
    effective_vram_gib: float | None = None,
    upper_limit: int | None = None,
    disallow_above_limit: bool | None = None,
    o2_dbias: bool | None = None,
    environ: Mapping[str, str] | None = None,
) -> tuple[int, bool]:
    """Resolve ``(capacity, padded_active)`` for AF2 binder design.

    Defaults to ``alignment=16`` (Tensor-Core / cuBLASLt & W2-A2 aligned buckets),
    partitions around the active CUDA/Metal unchunked ceiling when a range straddles it,
    never pads lengths already above the unchunked limit on tight-VRAM (<40 GiB),
    non-NAX / <=96 GiB Metal, or 1-slot straddling ranges, restricts ``auto`` mode
    to qualified GPU backends (CUDA and Apple Silicon Metal) when ``backend`` is specified,
    and applies opt-in ``FREEBINDCRAFT_METAL_ALIGN4=1`` (default off) on odd ``N > 128``
    ``fbc6+/fbc7+`` Metal complexes.
    """
    real_i = int(real_total)
    if real_i < 1:
        raise ValueError(f"real_total must be positive, got {real_total!r}")
    eff_mode = (
        parse_pad_mode(PAD_DESIGN_ENV, default="auto", environ=environ)
        if mode is None
        else str(mode).strip().lower()
    )
    if eff_mode == "off":
        return real_i, False
    backend_norm = str(backend).strip().lower() if backend is not None else None
    if eff_mode == "auto" and backend_norm is not None and backend_norm not in _AUTO_PAD_DESIGN_BACKENDS:
        return real_i, False

    slots_i = max(1, int(slots))
    step = max(1, int(alignment))
    up_lim = int(upper_limit) if (upper_limit is not None and int(upper_limit) > 0) else None
    disallow_above = bool(disallow_above_limit) if disallow_above_limit is not None else False
    if backend_norm == "metal" and cuda_limit is None and cuda_val_limit is None:
        m_lim, m_up, m_disallow = resolve_metal_pad_limits(
            environ=environ, validation_only=False, o2_dbias=o2_dbias
        )
        cuda_limit = m_lim
        cuda_val_limit = m_lim
        if up_lim is None:
            up_lim = m_up
        if disallow_above_limit is None:
            disallow_above = m_disallow
    active_limits = [
        int(lim) for lim in (cuda_limit, cuda_val_limit) if lim is not None and int(lim) > 0
    ]
    min_lim = min(active_limits) if active_limits else None
    tight_vram = _is_tight_vram_card(effective_vram_gib)
    no_pad_above = bool(tight_vram or disallow_above)

    def _clamp_all(cap_val: int) -> int:
        c = _clamp_capacity_to_cuda_limit(real_i, cap_val, cuda_limit)
        c = _clamp_capacity_to_cuda_limit(real_i, c, cuda_val_limit)
        c = _clamp_capacity_to_cuda_limit(real_i, c, up_lim)
        return int(c)

    if up_lim is not None and real_i > up_lim:
        return real_i, False
    if no_pad_above and min_lim is not None and real_i > min_lim:
        return real_i, False

    if min_total is not None and max_total is not None:
        lo = int(min_total)
        hi = int(max_total)
        if lo > hi:
            lo, hi = hi, lo
        if real_i < lo or real_i > hi:
            if eff_mode == "auto":
                return _maybe_apply_exact_backend_align(
                    real_i,
                    backend_norm=backend_norm,
                    o2_dbias=o2_dbias,
                    limits=(cuda_limit, cuda_val_limit),
                    up_lim=up_lim,
                    no_pad_above=no_pad_above,
                    environ=environ,
                )
            lo = min(lo, real_i)
            hi = max(hi, real_i)
        width = hi - lo + 1
        if width <= slots_i:
            if eff_mode == "auto":
                return _maybe_apply_exact_backend_align(
                    real_i,
                    backend_norm=backend_norm,
                    o2_dbias=o2_dbias,
                    limits=(cuda_limit, cuda_val_limit),
                    up_lim=up_lim,
                    no_pad_above=no_pad_above,
                    environ=environ,
                )
            cap = -(-real_i // step) * step
            return _clamp_all(cap), True

        cap, active = _plan_partitioned_capacity(
            real_i,
            lo=lo,
            hi=hi,
            slots_i=slots_i,
            step=step,
            limit=min_lim,
            tight_vram=tight_vram,
            upper_limit=up_lim,
            disallow_above_limit=disallow_above,
            clamp_to_max=(eff_mode == "auto" and backend_norm == "metal"),
        )
        if not active:
            return real_i, False
        return _clamp_all(cap), True

    if eff_mode == "auto":
        return _maybe_apply_exact_backend_align(
            real_i,
            backend_norm=backend_norm,
            o2_dbias=o2_dbias,
            limits=(cuda_limit, cuda_val_limit),
            up_lim=up_lim,
            no_pad_above=no_pad_above,
            environ=environ,
        )

    fallback_step = max(step, DEFAULT_FALLBACK_BUCKET_STEP)
    cap = -(-real_i // fallback_step) * fallback_step
    return _clamp_all(cap), True


def _has_nonempty_fix_pos(fix_pos: Any) -> bool:
    """Safely test whether ``fix_pos`` specifies any fixed residue positions without array truthiness errors."""
    if fix_pos is None:
        return False
    if isinstance(fix_pos, bool):
        return bool(fix_pos)
    if isinstance(fix_pos, str):
        return bool(fix_pos.strip())
    if isinstance(fix_pos, (int, float)):
        return True
    ndim = getattr(fix_pos, "ndim", None)
    size = getattr(fix_pos, "size", None)
    if ndim is not None and size is not None:
        if int(size) == 0:
            return False
        if int(ndim) == 0:
            val = fix_pos.item() if hasattr(fix_pos, "item") else fix_pos
            if isinstance(val, bool):
                return bool(val)
            if isinstance(val, str):
                return bool(val.strip())
            return val is not None
        return True
    if hasattr(fix_pos, "__len__"):
        return len(fix_pos) > 0
    return bool(fix_pos)


def can_pad_design_settings(
    settings: Mapping[str, Any] | None = None,
    *,
    protocol: str = "binder",
    redesign: bool = False,
    use_mlm: bool = False,
    fix_pos: Any = None,
    num_seq: int = 1,
    debug: bool = False,
    mode: str | None = None,
    backend: str | None = None,
) -> tuple[bool, str | None]:
    """Fail-closed eligibility check for single-JIT padded AF2 binder design."""
    if str(protocol) != "binder":
        return False, f"unsupported_protocol:{protocol}"
    if bool(redesign):
        return False, "unsupported_redesign"
    if bool(use_mlm):
        return False, "unsupported_use_mlm"
    if _has_nonempty_fix_pos(fix_pos):
        return False, "unsupported_fix_pos"
    if int(num_seq) != 1:
        return False, f"unsupported_num_seq:{num_seq}"
    if bool(debug):
        return False, "unsupported_debug"
    eff_mode = str(mode).strip().lower() if mode is not None else None
    if eff_mode == "auto":
        if backend is not None and str(backend).strip().lower() not in _AUTO_PAD_DESIGN_BACKENDS:
            return False, f"unsupported_auto_backend:{backend}"
        if not isinstance(settings, Mapping):
            return False, "missing_auto_settings"
    if isinstance(settings, Mapping):
        if bool(settings.get("use_mlm", False)):
            return False, "unsupported_use_mlm"
        if _has_nonempty_fix_pos(settings.get("fix_pos")):
            return False, "unsupported_fix_pos"
        if bool(settings.get("redesign", False)) or settings.get("binder_chain"):
            return False, "unsupported_redesign"
        alg = settings.get("design_algorithm")
        if eff_mode == "auto":
            if alg is None or str(alg) not in _AUTO_PAD_DESIGN_ALGORITHMS:
                return False, f"unqualified_auto_design_algorithm:{alg}"
        elif alg is not None and str(alg) not in _SUPPORTED_PAD_DESIGN_ALGORITHMS:
            return False, f"unsupported_design_algorithm:{alg}"
        n_seq_cfg = settings.get("num_seq")
        if n_seq_cfg is not None and int(n_seq_cfg) != 1:
            return False, f"unsupported_num_seq:{n_seq_cfg}"
    return True, None


def validate_padded_design_callbacks(model) -> tuple[bool, str | None]:
    """Verify every registered model callback on ``model`` is explicitly padding-safe."""
    cbs = (getattr(model, "_callbacks", None) or {}).get("model") or {}
    for stage in ("pre", "post"):
        for cb in cbs.get(stage) or ():
            if not bool(getattr(cb, "_fbc_pad_safe", False)):
                name = getattr(cb, "__name__", type(cb).__name__)
                return False, f"unsupported_{stage}_callback:{name}"
    for cb in cbs.get("loss") or ():
        if not bool(getattr(cb, "_fbc_pad_safe", False)):
            name = getattr(cb, "__name__", type(cb).__name__)
            return False, f"unsupported_loss_callback:{name}"
    return True, None


def _padded_design_callback_sig(model) -> tuple[tuple[Any, ...], tuple[Any, ...], tuple[Any, ...]]:
    """Return an identity signature of currently registered model callbacks."""
    cbs = (getattr(model, "_callbacks", None) or {}).get("model") or {}
    return (
        tuple(cbs.get("pre") or ()),
        tuple(cbs.get("post") or ()),
        tuple(cbs.get("loss") or ()),
    )


def assert_padded_design_dispatch_valid(model) -> None:
    """Validate callbacks and mutable model config before EVERY padded design dispatch."""
    ok_cb, cb_reason = validate_padded_design_callbacks(model)
    if not ok_cb:
        raise RuntimeError(f"Unsupported callback for padded design: {cb_reason}")
    args = getattr(model, "_args", None) or {}
    opt = getattr(model, "opt", None) or {}
    recycle_mode = args.get("recycle_mode")
    if recycle_mode in ("backprop", "add_prev"):
        raise RuntimeError(
            f"Unsupported configuration for padded design: unsupported_recycle_mode:{recycle_mode}"
        )
    ok_cfg, cfg_reason = can_pad_design_settings(
        None,
        protocol=str(getattr(model, "protocol", "")),
        redesign=bool(args.get("redesign", False)),
        use_mlm=bool(args.get("use_mlm", False)),
        fix_pos=opt.get("fix_pos"),
        num_seq=int(getattr(model, "_num", 1)),
        debug=bool(args.get("debug", False)),
    )
    if not ok_cfg:
        raise RuntimeError(f"Unsupported configuration for padded design: {cfg_reason}")


def normalize_design_opt_scalars(opt: dict[str, Any]) -> dict[str, Any]:
    """Normalize ``opt`` scalars in-place to canonical Python/NumPy types to prevent JIT retracing.

    Ensures ``weak_type`` and scalar dtypes stay identical across stages 1–4,
    helicity variations (``0`` vs ``-0.3``), recycle changes, and warmup-to-foreground.
    """
    import numpy as np

    if not isinstance(opt, dict):
        return opt

    def _is_jax_array(val) -> bool:
        mod = getattr(type(val), "__module__", "")
        return mod.startswith("jax")

    for k in ("soft", "hard", "temp", "alpha", "learning_rate", "fape_cutoff"):
        if k in opt and opt[k] is not None and not _is_jax_array(opt[k]):
            if type(opt[k]) is not float:
                opt[k] = float(opt[k])
    for k in ("dropout", "pssm_hard", "norm_seq_grad", "sample_models"):
        if k in opt and opt[k] is not None and not _is_jax_array(opt[k]):
            if type(opt[k]) is not bool:
                opt[k] = bool(opt[k])
    for k in ("num_recycles", "num_models"):
        if k in opt and opt[k] is not None and not _is_jax_array(opt[k]):
            if type(opt[k]) is not int:
                opt[k] = int(opt[k])

    weights = opt.get("weights")
    if isinstance(weights, dict):
        for wk, wv in list(weights.items()):
            if wv is not None and not _is_jax_array(wv) and type(wv) is not float:
                weights[wk] = float(wv)

    for con_key in ("con", "i_con"):
        con_d = opt.get(con_key)
        if isinstance(con_d, dict):
            for ik in ("num", "seqsep"):
                if ik in con_d and con_d[ik] is not None and not _is_jax_array(con_d[ik]):
                    if type(con_d[ik]) is not int:
                        con_d[ik] = int(con_d[ik])
            for fk in ("cutoff", "num_pos"):
                if fk in con_d and con_d[fk] is not None and not _is_jax_array(con_d[fk]):
                    if type(con_d[fk]) is not float:
                        con_d[fk] = float(con_d[fk])
            if "binary" in con_d and con_d["binary"] is not None and not _is_jax_array(con_d["binary"]):
                if type(con_d["binary"]) is not bool:
                    con_d["binary"] = bool(con_d["binary"])

    tmpl = opt.get("template")
    if isinstance(tmpl, dict) and "rm_ic" in tmpl and tmpl["rm_ic"] is not None:
        if not _is_jax_array(tmpl["rm_ic"]) and type(tmpl["rm_ic"]) is not bool:
            tmpl["rm_ic"] = bool(tmpl["rm_ic"])

    if "hotspot" in opt and opt["hotspot"] is not None and not _is_jax_array(opt["hotspot"]):
        hs = opt["hotspot"]
        if not (isinstance(hs, np.ndarray) and hs.dtype == np.int32):
            opt["hotspot"] = np.asarray(hs, dtype=np.int32)

    return opt


def compute_chain_sentinel(real_ids) -> int:
    """Return a positive chain/entity/sym sentinel strictly disjoint from all real IDs."""
    import numpy as np

    arr = np.asarray(real_ids)
    max_id = int(np.max(arr)) if arr.size > 0 else -1
    return max(PAD_CHAIN_SENTINEL, max_id + 1)


def _pad_sequence_to_capacity(seq, *, cap_seq_len: int, alphabet_size: int):
    """Right-pad a sequence string/list/array to ``cap_seq_len`` with zero one-hot rows."""
    import numpy as np
    from colabdesign.af.alphafold.common import residue_constants

    if seq is None:
        return None
    aa_order = residue_constants.restype_order

    def _encode_str(text: str):
        idx = np.asarray([aa_order.get(ch, -1) for ch in text], dtype=np.int32)
        real_len = int(idx.shape[0])
        if real_len > cap_seq_len:
            raise ValueError(
                f"Sequence length {real_len} exceeds padded bucket sequence capacity {cap_seq_len}"
            )
        one_hot = np.zeros((cap_seq_len, alphabet_size), dtype=np.float32)
        valid = (idx >= 0) & (idx < alphabet_size)
        rows = np.nonzero(valid)[0]
        if rows.size > 0:
            one_hot[rows, idx[rows]] = 1.0
        return one_hot

    if isinstance(seq, str):
        return _encode_str(seq)
    if isinstance(seq, list) and seq and isinstance(seq[0], str):
        return np.stack([_encode_str(s) for s in seq], axis=0)

    arr = np.asarray(seq)
    if np.issubdtype(arr.dtype, np.integer):
        if arr.ndim == 1:
            real_len = int(arr.shape[0])
            if real_len > cap_seq_len:
                raise ValueError(f"Sequence length {real_len} exceeds capacity {cap_seq_len}")
            out = np.zeros((cap_seq_len, alphabet_size), dtype=np.float32)
            valid = (arr >= 0) & (arr < alphabet_size)
            rows = np.nonzero(valid)[0]
            if rows.size > 0:
                out[rows, arr[rows]] = 1.0
            return out
        if arr.ndim == 2:
            real_len = int(arr.shape[1])
            if real_len > cap_seq_len:
                raise ValueError(f"Sequence length {real_len} exceeds capacity {cap_seq_len}")
            out = np.zeros((arr.shape[0], cap_seq_len, alphabet_size), dtype=np.float32)
            for b in range(arr.shape[0]):
                valid = (arr[b] >= 0) & (arr[b] < alphabet_size)
                rows = np.nonzero(valid)[0]
                if rows.size > 0:
                    out[b, rows, arr[b, rows]] = 1.0
            return out
        return arr

    if arr.ndim == 2:
        real_len = int(arr.shape[0])
        if real_len > cap_seq_len:
            raise ValueError(f"Sequence length {real_len} exceeds capacity {cap_seq_len}")
        if real_len == cap_seq_len:
            return arr.astype(np.float32, copy=False)
        out = np.zeros((cap_seq_len, arr.shape[1]), dtype=np.float32)
        out[:real_len] = arr
        return out
    if arr.ndim == 3:
        real_len = int(arr.shape[1])
        if real_len > cap_seq_len:
            raise ValueError(f"Sequence length {real_len} exceeds capacity {cap_seq_len}")
        if real_len == cap_seq_len:
            return arr.astype(np.float32, copy=False)
        out = np.zeros((arr.shape[0], cap_seq_len, arr.shape[2]), dtype=np.float32)
        out[:, :real_len] = arr
        return out
    return arr


def _pad_bias_to_capacity(
    bias,
    *,
    cap_seq_len: int,
    alphabet_size: int,
    real_seq_len: int | None = None,
):
    import numpy as np

    if bias is None:
        return None
    arr = np.asarray(bias, dtype=np.float32)
    if real_seq_len is not None:
        logical_len = int(real_seq_len)
        if logical_len < 0 or logical_len > cap_seq_len:
            raise ValueError(
                f"Logical sequence length {logical_len} out of bounds for capacity {cap_seq_len}"
            )
        b_real = np.array(
            np.broadcast_to(arr, (logical_len, alphabet_size)),
            dtype=np.float32,
            copy=True,
        )
        out = np.zeros((cap_seq_len, alphabet_size), dtype=np.float32)
        out[:logical_len] = b_real
        return out
    if arr.ndim == 0 or (arr.ndim == 1 and arr.shape[0] in (1, alphabet_size)):
        return np.broadcast_to(arr, (cap_seq_len, alphabet_size)).copy()
    if arr.ndim == 2:
        real_len = int(arr.shape[0])
        if real_len == 1 and arr.shape[1] in (1, alphabet_size):
            return np.broadcast_to(arr, (cap_seq_len, alphabet_size)).copy()
        if real_len > cap_seq_len:
            raise ValueError(f"Bias length {real_len} exceeds capacity {cap_seq_len}")
        b_real = np.broadcast_to(arr, (real_len, alphabet_size))
        if real_len == cap_seq_len:
            return np.array(b_real, dtype=np.float32, copy=True)
        out = np.zeros((cap_seq_len, alphabet_size), dtype=np.float32)
        out[:real_len] = b_real
        return out
    return np.array(
        np.broadcast_to(arr, (cap_seq_len, alphabet_size)),
        dtype=np.float32,
        copy=True,
    )


def _safe_mask_loss(x, mask):
    """Double-``jnp.where`` NaN-safe masked average matching ``colabdesign.af.loss.mask_loss``."""
    import jax.numpy as jnp

    dtype = jnp.result_type(x, mask)
    x_d = jnp.asarray(x, dtype=dtype)
    m_d = jnp.asarray(mask, dtype=dtype)
    valid = m_d > 0
    safe_x = jnp.where(valid, x_d, jnp.zeros_like(x_d))
    num = jnp.where(valid, safe_x * m_d, jnp.zeros_like(safe_x)).sum()
    den = jnp.asarray(1e-8, dtype=dtype) + jnp.where(valid, m_d, jnp.zeros_like(m_d)).sum()
    return num / den


def get_padded_plddt_loss(outputs, mask_1d):
    """NaN-safe masked pLDDT loss excluding padded positions before softmax."""
    import jax.numpy as jnp
    from colabdesign.af.loss import get_plddt

    m = jnp.asarray(mask_1d, dtype=jnp.float32)
    valid = m > 0
    plddt_out = dict(outputs["predicted_lddt"])
    logits = plddt_out["logits"]
    plddt_out["logits"] = jnp.where(valid[:, None], logits, jnp.zeros_like(logits))
    p = 1.0 - get_plddt({"predicted_lddt": plddt_out})
    return _safe_mask_loss(p, m)


def get_padded_exp_res_loss(outputs, mask_1d):
    """NaN-safe masked experimentally-resolved loss excluding padded positions."""
    import jax
    import jax.numpy as jnp
    from colabdesign.af.alphafold.common import residue_constants

    m = jnp.asarray(mask_1d, dtype=jnp.float32)
    valid = m > 0
    logits_ca = outputs["experimentally_resolved"]["logits"][..., residue_constants.atom_order["CA"]]
    safe_logits = jnp.where(valid, logits_ca, jnp.zeros_like(logits_ca))
    p = 1.0 - jax.nn.sigmoid(safe_logits)
    return _safe_mask_loss(p, m)


def get_padded_pae_loss(outputs, mask_1d, mask_1b):
    """NaN-safe masked PAE / i_PAE loss masking BOTH axes before softmax & symmetrization."""
    import jax.numpy as jnp
    from colabdesign.af.loss import get_pae

    m1 = jnp.asarray(mask_1d, dtype=jnp.float32)
    m2 = jnp.asarray(mask_1b, dtype=jnp.float32)
    valid_2d = (m1[:, None] > 0) & (m2[None, :] > 0)
    # Symmetrization (p + p.T)/2 reads both (i, j) and (j, i).
    sym_valid_2d = valid_2d | valid_2d.T
    pae_out = dict(outputs["predicted_aligned_error"])
    logits = pae_out["logits"]
    pae_out["logits"] = jnp.where(sym_valid_2d[..., None], logits, jnp.zeros_like(logits))
    p = get_pae({"predicted_aligned_error": pae_out}) / 31.0
    p = (p + p.T) / 2.0
    mask_2d = jnp.where(valid_2d, m1[:, None] * m2[None, :], jnp.zeros_like(p))
    return _safe_mask_loss(p, mask_2d)


def _masked_min_k(x, k, mask):
    """NaN-free top-k minimum reduction over valid masked entries (tracer-safe for ``k=inf``)."""
    import jax.numpy as jnp

    mask_b = jnp.asarray(mask) > 0
    x_f = jnp.asarray(x, dtype=jnp.float32)
    # Mask invalid positions to +inf BEFORE sorting so they sort strictly past all real values
    # and never inject NaNs into sort or backward VJP.
    safe_x = jnp.where(mask_b, x_f, jnp.full_like(x_f, jnp.inf))
    y = jnp.sort(safe_x, axis=-1)
    n_valid = mask_b.astype(jnp.int32).sum(axis=-1, keepdims=True)
    idx = jnp.arange(y.shape[-1], dtype=jnp.int32)
    k_f = jnp.asarray(k, dtype=jnp.float32)
    k_mask = (idx.astype(jnp.float32) < k_f) & (idx < n_valid)
    num = jnp.where(k_mask, y, jnp.zeros_like(y)).sum(axis=-1)
    den = k_mask.astype(jnp.float32).sum(axis=-1) + jnp.float32(1e-8)
    return num / den


def get_padded_con_loss(inputs, outputs, con_opt, mask_1d, mask_1b, mask_2d=None):
    """NaN-safe dynamic-mask contact loss (``con`` / ``i_con``) excluding padded slots before top-k."""
    import jax.numpy as jnp
    from colabdesign.af.loss import _get_con_loss, get_dgram_bins

    if "offset" in inputs:
        offset = inputs["offset"]
    else:
        idx = inputs["residue_index"].flatten()
        offset = idx[:, None] - idx[None, :]

    dgram = outputs["distogram"]["logits"]
    dgram_bins = get_dgram_bins(outputs)

    if "seqsep" in con_opt:
        m = jnp.abs(offset) >= con_opt["seqsep"]
    else:
        m = jnp.ones(offset.shape, dtype=jnp.bool_)

    v1 = jnp.asarray(mask_1d) > 0
    v2 = jnp.asarray(mask_1b) > 0
    if mask_2d is None:
        pair_valid = m & v1[:, None] & v2[None, :]
    else:
        pair_valid = m & (jnp.asarray(mask_2d) > 0) & v1[:, None] & v2[None, :]

    safe_dgram = jnp.where(pair_valid[..., None], dgram, jnp.zeros_like(dgram))
    p = _get_con_loss(
        safe_dgram,
        dgram_bins,
        cutoff=con_opt["cutoff"],
        binary=con_opt["binary"],
    )
    p = _masked_min_k(p, con_opt["num"], pair_valid)
    return _masked_min_k(p, con_opt["num_pos"], v1)


def get_padded_ptm(inputs, outputs, interface: bool = False):
    """NaN-safe ``get_ptm`` / ``i_ptm`` sanitizing padded PAE logits before softmax."""
    import jax.numpy as jnp
    from colabdesign.af.alphafold.common import confidence

    seq_mask = jnp.asarray(inputs["seq_mask"], dtype=jnp.float32)
    valid_1d = seq_mask > 0
    valid_2d = valid_1d[:, None] & valid_1d[None, :]
    pae_out = dict(outputs["predicted_aligned_error"])
    logits = pae_out["logits"]
    pae_out["logits"] = jnp.where(valid_2d[..., None], logits, jnp.zeros_like(logits))
    pae_kwargs = {
        "residue_weights": jnp.where(valid_1d, seq_mask, jnp.zeros_like(seq_mask)),
        **pae_out,
    }
    if interface:
        if "asym_id" not in pae_kwargs:
            pae_kwargs["asym_id"] = inputs["asym_id"]
    else:
        pae_kwargs.pop("asym_id", None)
    return confidence.predicted_tm_score(**pae_kwargs, use_jnp=True)


def get_padded_seq_ent_loss(inputs):
    """NaN-safe sequence entropy loss summed strictly over real binder positions."""
    import jax
    import jax.numpy as jnp

    opt = inputs["opt"]
    logits = inputs["seq"]["logits"]
    if "_fbc_pad_binder_seq_mask" in inputs:
        b_mask = jnp.asarray(inputs["_fbc_pad_binder_seq_mask"], dtype=jnp.float32)
    else:
        b_mask = jnp.asarray(inputs["seq_mask"][-logits.shape[1]:], dtype=jnp.float32)
    valid_1d = b_mask > 0
    safe_logits = jnp.where(valid_1d[None, :, None], logits, jnp.zeros_like(logits))
    x = safe_logits / opt["temp"]
    ent = -(jax.nn.softmax(x, axis=-1) * jax.nn.log_softmax(x, axis=-1)).sum(-1)
    valid_2d = jnp.broadcast_to(valid_1d[None, :], ent.shape)
    ent_num = jnp.where(valid_2d, ent, jnp.zeros_like(ent)).sum()
    ent_den = jnp.where(valid_1d, b_mask, jnp.zeros_like(b_mask)).sum() + jnp.float32(1e-8)
    return {"seq_ent": (ent_num / ent_den).mean()}


def _get_target_align_fn(inputs, outputs, target_len: int):
    """Compute target-only Kabsch alignment without touching padded tail coordinates."""
    import jax.numpy as jnp
    from colabdesign.shared.protein import _np_kabsch

    tL = int(target_len)
    batch = inputs["batch"]
    true_t = batch["all_atom_positions"][:tL, 1]
    pred_t = outputs["structure_module"]["final_atom_positions"][:tL, 1]
    t_valid = jnp.asarray(inputs["seq_mask"][:tL]) > 0
    raw_w = jnp.where(t_valid, jnp.asarray(batch["all_atom_mask"][:tL, 1], dtype=jnp.float32), jnp.float32(0.0))
    w_sum = raw_w.sum() + jnp.float32(1e-8)
    w = (raw_w / w_sum)[:, None]
    w_tot = w.sum()
    t_safe = jnp.where(t_valid[:, None], true_t, jnp.zeros_like(true_t))
    p_safe = jnp.where(t_valid[:, None], pred_t, jnp.zeros_like(pred_t))
    t_mu = (t_safe * w).sum(axis=-2, keepdims=True) / w_tot
    p_mu = (p_safe * w).sum(axis=-2, keepdims=True) / w_tot
    aln = _np_kabsch((p_safe - p_mu) * w, t_safe - t_mu)
    return lambda x: (x - p_mu) @ aln + t_mu


def _make_padded_loss_binder(model):
    """Build dynamic-mask ``_loss_binder`` using ``_fbc_pad_binder_mask`` / ``_fbc_pad_target_mask``."""

    def _padded_loss_binder(inputs, outputs, aux):
        import jax.numpy as jnp
        from colabdesign.af.loss import (
            get_dgram_loss,
            get_fape_loss,
            get_rmsd_loss,
        )

        opt = inputs["opt"]
        mask = jnp.asarray(inputs["seq_mask"], dtype=jnp.float32)
        tL = int(model._fbc_pad_target_len)
        b_valid = (jnp.asarray(inputs["_fbc_pad_binder_mask"]) > 0) & (mask > 0)
        binder_id = jnp.where(b_valid, mask, jnp.zeros_like(mask))
        if "hotspot" in opt:
            zeros = jnp.zeros_like(mask)
            hs_idx = opt["hotspot"]
            target_id = zeros.at[hs_idx].set(mask[hs_idx])
            i_con_loss = get_padded_con_loss(inputs, outputs, opt["i_con"], mask_1d=target_id, mask_1b=binder_id)
        else:
            t_valid = (jnp.asarray(inputs["_fbc_pad_target_mask"]) > 0) & (mask > 0)
            target_id = jnp.where(t_valid, mask, jnp.zeros_like(mask))
            i_con_loss = get_padded_con_loss(inputs, outputs, opt["i_con"], mask_1d=binder_id, mask_1b=target_id)

        aux["losses"].update({
            "plddt": get_padded_plddt_loss(outputs, mask_1d=binder_id),
            "exp_res": get_padded_exp_res_loss(outputs, mask_1d=binder_id),
            # Explicit mask_1b=mask excludes padded columns from binder+interface PAE.
            "pae": get_padded_pae_loss(outputs, mask_1d=binder_id, mask_1b=mask),
            "con": get_padded_con_loss(inputs, outputs, opt["con"], mask_1d=binder_id, mask_1b=binder_id),
            "i_con": i_con_loss,
            "i_pae": get_padded_pae_loss(outputs, mask_1d=binder_id, mask_1b=target_id),
        })

        if model._args.get("redesign", False):
            aln = get_rmsd_loss(inputs, outputs, L=tL, include_L=False)
            align_fn = aln["align"]
            aatype = inputs["aatype"]
            cce = get_dgram_loss(inputs, outputs, aatype=aatype, return_mtx=True)
            fape = get_fape_loss(inputs, outputs, clamp=opt["fape_cutoff"], return_mtx=True)
            pair_valid = b_valid[:, None] & (mask[None, :] > 0)
            b_denom = binder_id.sum() + jnp.float32(1e-8)
            aux["losses"].update({
                "rmsd": aln["rmsd"],
                "dgram_cce": jnp.where(pair_valid, cce, jnp.zeros_like(cce)).sum() / b_denom,
                "fape": jnp.where(pair_valid, fape, jnp.zeros_like(fape)).sum() / b_denom,
            })
        else:
            align_fn = _get_target_align_fn(inputs, outputs, target_len=tL)

        if model._args.get("realign", True):
            atom_pos = aux["atom_positions"]
            atom_mask = aux["atom_mask"]
            pos_valid = (atom_mask > 0) & (mask[:, None] > 0)
            safe_pos = jnp.where(pos_valid[..., None], atom_pos, jnp.zeros_like(atom_pos))
            aligned_pos = align_fn(safe_pos)
            aux["atom_positions"] = jnp.where(
                pos_valid[..., None],
                aligned_pos,
                jnp.zeros_like(aligned_pos),
            )

    return _padded_loss_binder


def install_padded_validation_model(
    model,
    *,
    capacity: int,
    target_len: int = 0,
) -> None:
    """Attach instance-level single-JIT padding support to a freshly prepared validation model."""
    import numpy as np

    cap = int(capacity)
    t_len = int(target_len)
    protocol = str(getattr(model, "protocol", ""))
    cap_seq_len = cap - t_len if protocol == "binder" else cap
    if cap_seq_len < 1:
        raise ValueError(f"capacity={cap} must exceed target_len={t_len}")

    inputs = model._inputs
    model._fbc_padded_validation = True
    model._fbc_padded_capacity = cap
    model._fbc_pad_target_len = t_len
    model._fbc_cap_seq_len = cap_seq_len

    # Snapshot canonical base arrays at full bucket capacity before any masking.
    model._fbc_pad_base_res_idx = np.asarray(inputs["residue_index"], dtype=np.int32).copy()
    model._fbc_pad_base_asym_id = np.asarray(inputs["asym_id"], dtype=np.int32).copy()
    model._fbc_pad_base_entity_id = np.asarray(inputs["entity_id"], dtype=np.int32).copy()
    model._fbc_pad_base_sym_id = np.asarray(inputs["sym_id"], dtype=np.int32).copy()
    model._fbc_pad_base_rm = {
        k: np.asarray(inputs[k], dtype=np.bool_).copy()
        for k in ("rm_template", "rm_template_seq", "rm_template_sc")
        if k in inputs
    }
    model._fbc_pad_base_tmpl_masks = {
        k: np.asarray(inputs[k]).copy()
        for k in ("template_all_atom_mask", "template_pseudo_beta_mask")
        if k in inputs
    }

    # Normalize static input dtypes once so all lengths in this bucket share identical XLA types.
    for key in ("seq_mask", "msa_mask", "extra_msa_mask"):
        if key in inputs:
            inputs[key] = np.asarray(inputs[key], dtype=np.float32)
    for key in ("residue_index", "asym_id", "entity_id", "sym_id"):
        if key in inputs:
            inputs[key] = np.asarray(inputs[key], dtype=np.int32)

    orig_set_seq = model.set_seq

    def _padded_set_seq(seq=None, mode=None, bias=None, rm_aa=None, set_state=True, **kwargs):
        alpha = int((getattr(model, "_args", None) or {}).get("alphabet_size", 20))
        real_seq_len = getattr(model, "_fbc_real_binder_len", None)
        if seq is not None and real_seq_len is not None:
            logical_lim = int(real_seq_len)
            if isinstance(seq, str):
                if len(seq) > logical_lim:
                    raise ValueError(
                        f"Sequence length {len(seq)} exceeds active logical length {logical_lim}"
                    )
            elif isinstance(seq, list) and seq and isinstance(seq[0], str):
                for s_item in seq:
                    if len(s_item) > logical_lim:
                        raise ValueError(
                            f"Sequence length {len(s_item)} exceeds active logical length {logical_lim}"
                        )
            else:
                s_arr = np.asarray(seq)
                s_len = (
                    int(s_arr.shape[0])
                    if s_arr.ndim in (1, 2) and np.issubdtype(s_arr.dtype, np.integer) and s_arr.ndim == 1
                    else (
                        int(s_arr.shape[1])
                        if s_arr.ndim == 2 and np.issubdtype(s_arr.dtype, np.integer)
                        else (
                            int(s_arr.shape[0])
                            if s_arr.ndim == 2
                            else (int(s_arr.shape[1]) if s_arr.ndim == 3 else None)
                        )
                    )
                )
                if s_len is not None and s_len > logical_lim and s_len != cap_seq_len:
                    raise ValueError(
                        f"Sequence length {s_len} exceeds active logical length {logical_lim}"
                    )
        padded_seq = _pad_sequence_to_capacity(seq, cap_seq_len=cap_seq_len, alphabet_size=alpha)
        if padded_seq is not None and real_seq_len is not None and int(real_seq_len) < cap_seq_len:
            padded_seq = np.asarray(padded_seq, dtype=np.float32).copy()
            if padded_seq.ndim == 2:
                padded_seq[int(real_seq_len):] = 0.0
            elif padded_seq.ndim == 3:
                padded_seq[:, int(real_seq_len):] = 0.0
        bias_in = bias
        if (
            bias_in is not None
            and real_seq_len is not None
            and bias_in is model._inputs.get("bias")
            and getattr(bias_in, "ndim", 0) == 2
            and int(bias_in.shape[0]) == cap_seq_len
        ):
            bias_in = bias_in[: int(real_seq_len)]
        padded_bias = _pad_bias_to_capacity(
            bias_in,
            cap_seq_len=cap_seq_len,
            alphabet_size=alpha,
            real_seq_len=int(real_seq_len) if real_seq_len is not None else None,
        )
        if padded_bias is not None and real_seq_len is not None and int(real_seq_len) < cap_seq_len:
            padded_bias = np.asarray(padded_bias, dtype=np.float32).copy()
            if padded_bias.ndim == 2:
                padded_bias[int(real_seq_len):] = 0.0
        prev_len = getattr(model, "_len", cap_seq_len)
        model._len = cap_seq_len
        try:
            res = orig_set_seq(
                seq=padded_seq,
                mode=mode,
                bias=padded_bias,
                rm_aa=rm_aa,
                set_state=set_state,
                **kwargs,
            )
        finally:
            model._len = prev_len
        if set_state:
            if isinstance(getattr(model, "_params", None), dict) and "seq" in model._params:
                seq_buf = np.asarray(model._params["seq"], dtype=np.float32).copy()
                if real_seq_len is not None and int(real_seq_len) < cap_seq_len and seq_buf.ndim == 3:
                    seq_buf[:, int(real_seq_len):] = 0.0
                model._params["seq"] = seq_buf
            if isinstance(getattr(model, "_inputs", None), dict) and "bias" in model._inputs:
                bias_buf = np.asarray(model._inputs["bias"], dtype=np.float32).copy()
                if real_seq_len is not None and int(real_seq_len) < cap_seq_len and bias_buf.ndim == 2:
                    bias_buf[int(real_seq_len):] = 0.0
                model._inputs["bias"] = bias_buf
        return res

    _padded_set_seq._fbc_padded_set_seq = True
    model.set_seq = _padded_set_seq

    if protocol == "binder":
        model._get_loss = _make_padded_loss_binder(model)

    # Also protect single-pass `fn` / `prev_fn` (when val_scan is off) by masking padded
    # sequence features through a lightweight instance-level `_get_seq` wrapper.
    orig_get_seq = model._get_seq

    def _padded_get_seq(inp, aux, key=None):
        import jax
        import jax.numpy as jnp

        seq = orig_get_seq(inp, aux, key=key)
        seq_mask = inp.get("seq_mask")
        if seq_mask is not None:
            valid_3d = (jnp.asarray(seq_mask) > 0)[None, :, None]
            seq = jax.tree_util.tree_map(
                lambda x: jnp.where(valid_3d, x, jnp.zeros_like(x))
                if (getattr(x, "ndim", 0) == 3 and x.shape[1] == seq_mask.shape[0])
                else x,
                seq,
            )
        return seq

    _padded_get_seq._fbc_padded_get_seq = True
    model._get_seq = _padded_get_seq


def count_target_residues(starting_pdb: str | os.PathLike, chain: str) -> int | None:
    """Count exact target residues matching ColabDesign ``prep_pdb(..., ignore_missing=True)``."""
    try:
        pdb_path = os.fspath(starting_pdb)
        if "\n" not in pdb_path and not os.path.isfile(pdb_path):
            return None
        from colabdesign.af.prep import prep_pdb

        chains = [c.strip() for c in str(chain).split(",") if c.strip()]
        if not chains:
            return None
        pdb = prep_pdb(pdb_path, chain=",".join(chains), ignore_missing=[True] * len(chains))
        n = int(pdb["residue_index"].shape[0])
        return n if n > 0 else None
    except Exception:
        return None


def update_padded_trajectory_template(
    model,
    *,
    trajectory_pdb: str,
    target_len: int,
    binder_len: int,
    capacity: int,
    settings: Mapping[str, Any],
) -> None:
    """Refresh padded ``batch`` and template flags from ``trajectory_pdb`` without changing shape."""
    import numpy as np
    from colabdesign.af.prep import make_fixed_size, prep_pdb

    t_len = int(target_len)
    b_len = int(binder_len)
    cap = int(capacity)
    real_total = t_len + b_len
    pdb = prep_pdb(trajectory_pdb, chain="A,B", ignore_missing=[True, True])
    n_a = int((pdb["idx"]["chain"] == "A").sum())
    n_b = int((pdb["idx"]["chain"] == "B").sum())
    if n_a != t_len or n_b != b_len:
        raise ValueError(
            f"trajectory_pdb chain lengths ({n_a}, {n_b}) do not match expected ({t_len}, {b_len})"
        )

    model._args["redesign"] = True
    model._wt_aatype = np.asarray(pdb["batch"]["aatype"][t_len:real_total]).copy()
    model.opt["weights"].update({
        "dgram_cce": 1.0,
        "rmsd": 0.0,
        "fape": 0.0,
        "con": 0.0,
        "i_con": 0.0,
        "i_pae": 0.0,
    })
    model.opt["template"]["rm_ic"] = True
    model._inputs["batch"] = make_fixed_size(dict(pdb["batch"]), num_res=cap)

    res_idx = np.asarray(pdb["residue_index"], dtype=np.int32)
    full_res_idx = np.empty((cap,), dtype=np.int32)
    full_res_idx[:real_total] = res_idx
    if cap > real_total:
        full_res_idx[real_total:] = res_idx[-1] + 1 + np.arange(cap - real_total, dtype=np.int32)
    model._fbc_pad_base_res_idx = full_res_idx

    rm_t = np.zeros((cap,), dtype=np.bool_)
    rm_t[real_total:] = True
    rm_seq = np.ones((cap,), dtype=np.bool_)
    rm_seq[:t_len] = bool(settings.get("rm_template_seq_predict", False))
    rm_sc = np.ones((cap,), dtype=np.bool_)
    rm_sc[:t_len] = bool(settings.get("rm_template_sc_predict", False))
    model._fbc_pad_base_rm = {
        "rm_template": rm_t,
        "rm_template_seq": rm_seq,
        "rm_template_sc": rm_sc,
    }


def configure_padded_validation_length(
    model,
    *,
    target_len: int,
    binder_len: int,
    capacity: int,
) -> None:
    """Configure dynamic masks and sentinel chain IDs on a padded validation model for ``binder_len``."""
    import numpy as np

    t_len = int(target_len)
    b_len = int(binder_len)
    cap = int(capacity)
    real_total = t_len + b_len
    if real_total > cap:
        raise ValueError(f"real_total={real_total} exceeds padded capacity={cap}")
    if getattr(model, "_fbc_padded_capacity", None) != cap:
        raise ValueError(
            f"Model capacity {getattr(model, '_fbc_padded_capacity', None)} != requested {cap}"
        )

    inputs = model._inputs
    seq_mask = np.zeros((cap,), dtype=np.float32)
    seq_mask[:real_total] = 1.0
    inputs["seq_mask"] = seq_mask

    if "msa_mask" in inputs:
        n_msa = int(np.asarray(inputs["msa_mask"]).shape[0])
        msa_mask = np.zeros((n_msa, cap), dtype=np.float32)
        msa_mask[:, :real_total] = 1.0
        inputs["msa_mask"] = msa_mask
    if "extra_msa_mask" in inputs:
        n_extra = int(np.asarray(inputs["extra_msa_mask"]).shape[0])
        inputs["extra_msa_mask"] = np.zeros((n_extra, cap), dtype=np.float32)

    # Sentinel-pad asym_id, entity_id, sym_id (NEVER 0, which collides with chain 0).
    for attr_name, key in (
        ("_fbc_pad_base_asym_id", "asym_id"),
        ("_fbc_pad_base_entity_id", "entity_id"),
        ("_fbc_pad_base_sym_id", "sym_id"),
    ):
        base = getattr(model, attr_name)
        sentinel = compute_chain_sentinel(base[:real_total])
        padded_id = np.full((cap,), sentinel, dtype=np.int32)
        padded_id[:real_total] = base[:real_total]
        inputs[key] = padded_id

    inputs["residue_index"] = model._fbc_pad_base_res_idx.astype(np.int32, copy=True)

    for key, base_rm in getattr(model, "_fbc_pad_base_rm", {}).items():
        rm_arr = base_rm.copy()
        rm_arr[real_total:] = True
        inputs[key] = rm_arr

    base_tmpl_masks = getattr(model, "_fbc_pad_base_tmpl_masks", None)
    for tmpl_key in ("template_all_atom_mask", "template_pseudo_beta_mask"):
        if tmpl_key in inputs:
            if isinstance(base_tmpl_masks, Mapping) and tmpl_key in base_tmpl_masks:
                t_arr = np.asarray(base_tmpl_masks[tmpl_key]).copy()
            else:
                t_arr = np.asarray(inputs[tmpl_key]).copy()
            t_arr[:, real_total:] = 0
            inputs[tmpl_key] = t_arr

    binder_mask = np.zeros((cap,), dtype=np.float32)
    binder_mask[t_len:real_total] = 1.0
    target_mask = np.zeros((cap,), dtype=np.float32)
    target_mask[:t_len] = 1.0
    inputs["_fbc_pad_binder_mask"] = binder_mask
    inputs["_fbc_pad_target_mask"] = target_mask

    # Always reset params["seq"] and inputs["bias"] to clean zero buffers at static bucket
    # shape & float32 dtype so prior-length sequences/biases never leak across bucket resizes.
    cap_seq_len = int(model._fbc_cap_seq_len)
    alpha = int((getattr(model, "_args", None) or {}).get("alphabet_size", 20))
    n_seq = int(getattr(model, "_num", 1))
    model._params["seq"] = np.zeros((n_seq, cap_seq_len, alpha), dtype=np.float32)
    inputs["bias"] = np.zeros((cap_seq_len, alpha), dtype=np.float32)

    # Expose exact logical lengths to downstream callers (save_pdb, calculate_ipsae, telemetry).
    model._fbc_real_target_len = t_len
    model._fbc_real_binder_len = b_len
    model._fbc_real_total_len = real_total
    if str(getattr(model, "protocol", "")) == "binder":
        model._target_len = t_len
        model._binder_len = b_len
        model._len = b_len
        model._lengths = [t_len, b_len]
    else:
        model._len = b_len
        model._lengths = [b_len]


def mask_padded_pass_inputs(inputs: dict[str, Any]) -> None:
    """Zero padded residue rows in ``target_feat``, ``msa_feat``, and ``aatype`` inside JIT."""
    import jax.numpy as jnp

    seq_mask = inputs.get("seq_mask")
    if seq_mask is None:
        return
    valid_1d = jnp.asarray(seq_mask) > 0
    if "target_feat" in inputs:
        tf = inputs["target_feat"]
        inputs["target_feat"] = jnp.where(valid_1d[:, None], tf, jnp.zeros_like(tf))
    if "msa_feat" in inputs:
        mf = inputs["msa_feat"]
        inputs["msa_feat"] = jnp.where(valid_1d[None, :, None], mf, jnp.zeros_like(mf))
    if "aatype" in inputs:
        aa = inputs["aatype"]
        inputs["aatype"] = jnp.where(valid_1d, aa, jnp.zeros_like(aa))


def mask_padded_prev(prev_dict: Mapping[str, Any], seq_mask) -> dict[str, Any]:
    """Zero padded residue rows/cols in recycled ``prev`` tensors inside JIT (NaN-safe)."""
    import jax.numpy as jnp

    valid_1d = jnp.asarray(seq_mask) > 0
    valid_2d = valid_1d[:, None] & valid_1d[None, :]
    out: dict[str, Any] = {}
    for key, val in prev_dict.items():
        if key == "prev_pos":
            out[key] = jnp.where(valid_1d[:, None, None], val, jnp.zeros_like(val))
        elif key == "prev_msa_first_row":
            out[key] = jnp.where(valid_1d[:, None], val, jnp.zeros_like(val))
        elif key in ("prev_pair", "prev_dgram"):
            out[key] = jnp.where(valid_2d[..., None], val, jnp.zeros_like(val))
        else:
            out[key] = val
    return out


def crop_validation_aux(
    aux: Mapping[str, Any],
    *,
    real_total: int,
    real_binder_len: int | None = None,
) -> dict[str, Any]:
    """Crop padded validation ``aux`` tensors back to exact ``real_total`` / ``real_binder_len``."""
    import jax

    n = int(real_total)
    b = int(real_binder_len) if real_binder_len is not None else n
    out = dict(aux)

    for key in ("atom_positions", "atom_mask", "residue_index", "aatype", "plddt"):
        if key in out and out[key] is not None:
            val = out[key]
            if getattr(val, "ndim", 0) >= 1 and int(val.shape[0]) > n:
                out[key] = val[:n]

    for key in ("pae", "cmap", "i_cmap"):
        if key in out and out[key] is not None:
            val = out[key]
            if getattr(val, "ndim", 0) >= 2 and (int(val.shape[0]) > n or int(val.shape[1]) > n):
                out[key] = val[:n, :n]

    if "prev" in out and isinstance(out["prev"], Mapping):
        cropped_prev = {}
        for pk, pv in out["prev"].items():
            if pk in ("prev_pos", "prev_msa_first_row") and getattr(pv, "ndim", 0) >= 1 and int(pv.shape[0]) > n:
                cropped_prev[pk] = pv[:n]
            elif pk in ("prev_pair", "prev_dgram") and getattr(pv, "ndim", 0) >= 2 and int(pv.shape[0]) > n:
                cropped_prev[pk] = pv[:n, :n]
            else:
                cropped_prev[pk] = pv
        out["prev"] = cropped_prev

    def _crop_seq_leaf(x):
        if getattr(x, "ndim", 0) >= 2 and int(x.shape[1]) > b:
            return x[:, :b]
        return x

    if "seq" in out and out["seq"] is not None:
        out["seq"] = jax.tree_util.tree_map(_crop_seq_leaf, out["seq"])
    if "seq_pseudo" in out and out["seq_pseudo"] is not None:
        out["seq_pseudo"] = _crop_seq_leaf(out["seq_pseudo"])
    if "grad" in out and out["grad"] is not None:
        out["grad"] = jax.tree_util.tree_map(_crop_seq_leaf, out["grad"])

    return out


def crop_seq_tree(tree, real_binder_len: int):
    """Crop padded ``(N, cap_binder, ...)`` leaves in a sequence/grad PyTree to ``real_binder_len``."""
    import jax

    b = int(real_binder_len)

    def _crop_leaf(x):
        if getattr(x, "ndim", 0) >= 2 and int(x.shape[1]) > b:
            return x[:, :b]
        return x

    return jax.tree_util.tree_map(_crop_leaf, tree)


def crop_design_aux(
    aux: Mapping[str, Any],
    *,
    real_total: int,
    real_binder_len: int,
    crop_grad: bool = True,
) -> dict[str, Any]:
    """Crop padded design ``aux`` tensors back to exact ``real_total`` / ``real_binder_len``."""
    if crop_grad:
        return crop_validation_aux(
            aux,
            real_total=int(real_total),
            real_binder_len=int(real_binder_len),
        )
    grad_saved = aux.get("grad")
    stripped = {k: v for k, v in aux.items() if k != "grad"}
    cropped = crop_validation_aux(
        stripped,
        real_total=int(real_total),
        real_binder_len=int(real_binder_len),
    )
    if "grad" in aux:
        cropped["grad"] = grad_saved
    return cropped


def _normalize_padded_static_input_dtypes(inputs: dict[str, Any]) -> None:
    """Normalize static array leaves in ``inputs`` to canonical float32/int32/bool dtypes."""
    import numpy as np

    for key, val in list(inputs.items()):
        if isinstance(val, dict):
            _normalize_padded_static_input_dtypes(val)
            continue
        if isinstance(val, np.ndarray):
            if np.issubdtype(val.dtype, np.floating) and val.dtype != np.float32:
                inputs[key] = val.astype(np.float32)
            elif np.issubdtype(val.dtype, np.integer) and val.dtype != np.int32:
                inputs[key] = val.astype(np.int32)
            elif val.dtype == np.bool_:
                continue


def _mask_padded_template_inputs_jit(inputs: dict[str, Any]) -> None:
    """Zero padded residue slots in template arrays inside JIT (NaN-safe)."""
    import jax.numpy as jnp

    seq_mask = inputs.get("seq_mask")
    if seq_mask is None:
        return
    valid_1d = jnp.asarray(seq_mask) > 0
    if "template_all_atom_mask" in inputs:
        arr = inputs["template_all_atom_mask"]
        inputs["template_all_atom_mask"] = jnp.where(valid_1d[None, :, None], arr, jnp.zeros_like(arr))
    if "template_all_atom_positions" in inputs:
        arr = inputs["template_all_atom_positions"]
        inputs["template_all_atom_positions"] = jnp.where(
            valid_1d[None, :, None, None], arr, jnp.zeros_like(arr)
        )
    if "template_pseudo_beta_mask" in inputs:
        arr = inputs["template_pseudo_beta_mask"]
        inputs["template_pseudo_beta_mask"] = jnp.where(valid_1d[None, :], arr, jnp.zeros_like(arr))
    if "template_pseudo_beta" in inputs:
        arr = inputs["template_pseudo_beta"]
        inputs["template_pseudo_beta"] = jnp.where(valid_1d[None, :, None], arr, jnp.zeros_like(arr))


def _build_padded_design_callables(model) -> dict[str, Any]:
    """Build single-JIT padded ``grad_fn``, ``fn``, and ``prev_fn`` reusing the prepared runner."""
    from inspect import signature
    import jax
    import jax.numpy as jnp
    from colabdesign.af.inputs import update_aatype, update_seq
    from colabdesign.af.loss import get_contact_map, get_pae, get_plddt
    from colabdesign.shared.utils import Key

    model_dict = getattr(model, "_model", None)
    if not isinstance(model_dict, dict) or "runner" not in model_dict:
        raise RuntimeError("Cannot install padded design callables before model._model['runner'] exists")
    grad_runner = model_dict["runner"]
    fwd_runner = model_dict.get("_fbc_fwd_runner") or grad_runner
    a = model._args

    def _prepare_pass(params, inputs, aux, key_fn):
        ok_cb, cb_reason = validate_padded_design_callbacks(model)
        if not ok_cb:
            raise RuntimeError(f"Unsupported callback for padded design: {cb_reason}")

        inp = dict(inputs)
        inp["params"] = params
        opt = inp["opt"]

        if isinstance(inp.get("prev"), Mapping):
            inp["prev"] = mask_padded_prev(inp["prev"], inp["seq_mask"])

        seq = model._get_seq(inp, aux, key_fn())
        pssm = jnp.where(opt["pssm_hard"], seq["hard"], seq["pseudo"])
        update_seq(seq["pseudo"], inp, seq_pssm=pssm)
        update_aatype(seq["pseudo"][0].argmax(-1), inp)
        mask_padded_pass_inputs(inp)

        valid_1d = jnp.asarray(inp["seq_mask"]) > 0
        inp["msa_mask"] = jnp.where(valid_1d[None, :], inp["msa_mask"], jnp.zeros_like(inp["msa_mask"]))
        if "extra_msa_mask" in inp:
            inp["extra_msa_mask"] = jnp.where(
                valid_1d[None, :], inp["extra_msa_mask"], jnp.zeros_like(inp["extra_msa_mask"])
            )
        inp["seq"] = aux["seq"]

        inp["mask_template_interchain"] = opt["template"]["rm_ic"]
        if a.get("use_templates", False):
            model._update_template(inp, key_fn())
            _mask_padded_template_inputs_jit(inp)

        inp["use_dropout"] = opt["dropout"]
        if "batch" not in inp:
            inp["batch"] = None

        for fn in model._callbacks["model"]["pre"]:
            fn_args = {
                "inputs": inp,
                "opt": opt,
                "aux": aux,
                "seq": seq,
                "key": key_fn(),
                "params": params,
            }
            sub_args = {k: fn_args.get(k, None) for k in signature(fn).parameters}
            fn(**sub_args)
        return inp, seq

    def _clean_prev_f32(prev_dict, seq_mask):
        masked = mask_padded_prev(prev_dict, seq_mask)
        return jax.tree_util.tree_map(
            lambda x: x if getattr(x, "dtype", None) == jnp.float32 else x.astype(jnp.float32),
            masked,
        )

    def _make_full_model(runner_obj):
        def _padded_model(params, model_params, inputs, key):
            aux: dict[str, Any] = {}
            key_fn = Key(key=key).get
            inp, seq = _prepare_pass(params, inputs, aux, key_fn)
            opt = inp["opt"]

            outputs = runner_obj.apply(model_params, key_fn(), inp)
            clean_prev = _clean_prev_f32(outputs["prev"], inp["seq_mask"])
            valid_1d = jnp.asarray(inp["seq_mask"]) > 0
            atom_mask = jnp.where(
                valid_1d[:, None],
                outputs["structure_module"]["final_atom_mask"],
                jnp.zeros_like(outputs["structure_module"]["final_atom_mask"]),
            )
            plddt = jnp.where(valid_1d, get_plddt(outputs), jnp.zeros_like(inp["seq_mask"], dtype=jnp.float32))

            aux.update({
                "atom_positions": outputs["structure_module"]["final_atom_positions"],
                "atom_mask": atom_mask,
                "residue_index": inp["residue_index"],
                "aatype": inp["aatype"],
                "plddt": plddt,
                "pae": get_pae(outputs),
                "ptm": get_padded_ptm(inp, outputs, interface=False),
                "i_ptm": get_padded_ptm(inp, outputs, interface=True),
                "cmap": get_contact_map(outputs, opt["con"]["cutoff"]),
                "i_cmap": get_contact_map(outputs, opt["i_con"]["cutoff"]),
                "prev": clean_prev,
            })

            aux["losses"] = {}
            model._get_loss(inputs=inp, outputs=outputs, aux=aux)
            aux["losses"].update(get_padded_seq_ent_loss(inp))

            for c in ("loss", "post"):
                for fn in model._callbacks["model"][c]:
                    fn_args = {
                        "inputs": inp,
                        "outputs": outputs,
                        "opt": opt,
                        "aux": aux,
                        "seq": seq,
                        "key": key_fn(),
                        "params": params,
                    }
                    sub_args = {k: fn_args.get(k, None) for k in signature(fn).parameters}
                    if c == "loss":
                        aux["losses"].update(fn(**sub_args))
                    else:
                        fn(**sub_args)

            w = opt["weights"]
            loss = sum([v * w[k] if k in w else v for k, v in aux["losses"].items()])
            return loss, aux

        return _padded_model

    padded_model_grad = _make_full_model(grad_runner)
    padded_model_fwd = padded_model_grad if fwd_runner is grad_runner else _make_full_model(fwd_runner)

    def _padded_value_and_grad(params, model_params, inputs, key):
        (loss, aux), grad = jax.value_and_grad(padded_model_grad, has_aux=True, argnums=0)(
            params, model_params, inputs, key
        )
        b_seq_valid = (jnp.asarray(inputs["_fbc_pad_binder_seq_mask"]) > 0)[None, :, None]
        grad_out = dict(grad)
        if "seq" in grad_out:
            grad_out["seq"] = jnp.where(
                b_seq_valid,
                grad_out["seq"],
                jnp.zeros_like(grad_out["seq"]),
            )
        return (loss, aux), grad_out

    def _padded_prev_only(params, model_params, inputs, key):
        aux: dict[str, Any] = {}
        key_fn = Key(key=key).get
        inp, _ = _prepare_pass(params, inputs, aux, key_fn)
        outputs = fwd_runner.apply(model_params, key_fn(), inp)
        return _clean_prev_f32(outputs["prev"], inp["seq_mask"])

    from . import ariax_formers_bridge

    grad_cfg = getattr(grad_runner, "config", getattr(model, "_cfg", None))
    fwd_cfg = getattr(fwd_runner, "config", grad_cfg)

    def _wrap_validated_jit(py_fn, *, cfg=None, stopped_recycle: bool = False):
        jitted = ariax_formers_bridge.wrap_af2_jitted_callable(
            py_fn,
            cfg=cfg,
            stopped_recycle=stopped_recycle,
            model_params_idx=1,
            inputs_idx=2,
            jax_mod=jax,
        )
        traced_sig: list[tuple | None] = [None]

        def _ensure_valid_and_fresh():
            assert_padded_design_dispatch_valid(model)
            cur_sig = _padded_design_callback_sig(model)
            if traced_sig[0] is not None and cur_sig != traced_sig[0]:
                if callable(getattr(jitted, "clear_cache", None)):
                    jitted.clear_cache()
                traced_sig[0] = None
            if traced_sig[0] is None:
                traced_sig[0] = cur_sig

        def _dispatch(*args, **kwargs):
            _ensure_valid_and_fresh()
            return jitted(*args, **kwargs)

        def _lower(*args, **kwargs):
            _ensure_valid_and_fresh()
            return jitted.lower(*args, **kwargs)

        _dispatch.__name__ = jitted.__name__
        _dispatch.__qualname__ = getattr(jitted, "__qualname__", jitted.__name__)
        _dispatch.lower = _lower
        if callable(getattr(jitted, "_cache_size", None)):
            _dispatch._cache_size = jitted._cache_size
        if callable(getattr(jitted, "clear_cache", None)):
            _dispatch.clear_cache = jitted.clear_cache
        _dispatch._fbc_padded_jitted_fn = jitted
        return _dispatch

    rebuilt = dict(model_dict)
    rebuilt["grad_fn"] = _wrap_validated_jit(_padded_value_and_grad, cfg=grad_cfg, stopped_recycle=False)
    rebuilt["fn"] = _wrap_validated_jit(padded_model_fwd, cfg=fwd_cfg, stopped_recycle=False)
    rebuilt["prev_fn"] = _wrap_validated_jit(_padded_prev_only, cfg=fwd_cfg, stopped_recycle=True)
    rebuilt["_fbc_prev_fn_compiled"] = False
    rebuilt["_fbc_padded_design_callables"] = True
    return rebuilt


def install_padded_design_model(
    model,
    *,
    capacity: int,
    target_len: int,
) -> None:
    """Attach instance-level single-JIT padded design support to a freshly prepared binder model."""
    import numpy as np

    cap = int(capacity)
    t_len = int(target_len)
    protocol = str(getattr(model, "protocol", ""))
    args = getattr(model, "_args", None) or {}
    opt = getattr(model, "opt", None) or {}
    ok, reason = can_pad_design_settings(
        None,
        protocol=protocol,
        redesign=bool(args.get("redesign", False)),
        use_mlm=bool(args.get("use_mlm", False)),
        fix_pos=opt.get("fix_pos"),
        num_seq=int(getattr(model, "_num", 1)),
        debug=bool(args.get("debug", False)),
    )
    if not ok:
        raise ValueError(f"Cannot install padded design model: {reason}")
    cap_seq_len = cap - t_len
    if cap_seq_len < 1:
        raise ValueError(f"capacity={cap} must exceed target_len={t_len}")

    inputs = model._inputs
    model._fbc_padded_design = True
    model._fbc_padded_capacity = cap
    model._fbc_pad_target_len = t_len
    model._fbc_cap_seq_len = cap_seq_len

    # Normalize static input dtypes once so all lengths & stages in this bucket share identical XLA types.
    _normalize_padded_static_input_dtypes(inputs)

    # Snapshot canonical base arrays at full bucket capacity before any masking.
    model._fbc_pad_base_res_idx = np.asarray(inputs["residue_index"], dtype=np.int32).copy()
    model._fbc_pad_base_asym_id = np.asarray(inputs["asym_id"], dtype=np.int32).copy()
    model._fbc_pad_base_entity_id = np.asarray(inputs["entity_id"], dtype=np.int32).copy()
    model._fbc_pad_base_sym_id = np.asarray(inputs["sym_id"], dtype=np.int32).copy()
    model._fbc_pad_base_rm = {
        k: np.asarray(inputs[k], dtype=np.bool_).copy()
        for k in ("rm_template", "rm_template_seq", "rm_template_sc")
        if k in inputs
    }
    model._fbc_pad_base_tmpl_masks = {
        k: np.asarray(inputs[k], dtype=np.float32).copy()
        for k in ("template_all_atom_mask", "template_pseudo_beta_mask")
        if k in inputs
    }

    def _padded_design_set_seq(seq=None, mode=None, bias=None, rm_aa=None, set_state=True, **kwargs):
        import jax
        from colabdesign.af.alphafold.common import residue_constants
        from colabdesign.shared.utils import softmax as np_softmax

        alpha = int((getattr(model, "_args", None) or {}).get("alphabet_size", 20))
        num_seq = int(getattr(model, "_num", 1))
        real_seq_len = int(getattr(model, "_fbc_real_binder_len", None) or cap_seq_len)
        aa_order = residue_constants.restype_order

        seq_init = kwargs.pop("seq_init", None)
        if seq_init is not None:
            modes = ["soft", "gumbel", "wildtype", "wt"]
            if isinstance(seq_init, str):
                seq_init = seq_init.split("_")
            if isinstance(seq_init, list) and seq_init[0] in modes:
                mode = seq_init
            else:
                seq = seq_init
        if mode is None:
            mode = []

        # Build bias strictly on [0:real_seq_len], keeping dead slots [real_seq_len:] == 0.0.
        if bias is None:
            b = np.zeros((cap_seq_len, alpha), dtype=np.float32)
        else:
            bias_in = bias
            if (
                bias_in is model._inputs.get("bias")
                and getattr(bias_in, "ndim", 0) == 2
                and int(bias_in.shape[0]) == cap_seq_len
            ):
                bias_in = bias_in[:real_seq_len]
            b = np.asarray(
                _pad_bias_to_capacity(
                    bias_in,
                    cap_seq_len=cap_seq_len,
                    alphabet_size=alpha,
                    real_seq_len=real_seq_len,
                ),
                dtype=np.float32,
            ).copy()
            if real_seq_len < cap_seq_len:
                b[real_seq_len:] = 0.0

        if rm_aa is not None:
            for aa in str(rm_aa).split(","):
                aa_clean = aa.strip()
                if aa_clean:
                    b[:real_seq_len, aa_order[aa_clean]] -= np.float32(1e6)

        if seq is None:
            x = np.zeros((num_seq, cap_seq_len, alpha), dtype=np.float32)
            if hasattr(model, "key"):
                # Match exact unpadded np.random.normal draw count (num_seq * real_seq_len * alpha).
                x[:, :real_seq_len, :] = (
                    0.01 * np.random.normal(size=(num_seq, real_seq_len, alpha))
                ).astype(np.float32)
        else:
            if isinstance(seq, str):
                if len(seq) != real_seq_len:
                    raise ValueError(
                        f"Sequence length {len(seq)} does not match active logical length {real_seq_len}"
                    )
            elif isinstance(seq, list) and seq and isinstance(seq[0], str):
                if len(seq) != num_seq:
                    raise ValueError(
                        f"Sequence batch size {len(seq)} does not match single-sequence padded design (expected {num_seq})"
                    )
                for s_item in seq:
                    if not isinstance(s_item, str) or len(s_item) != real_seq_len:
                        raise ValueError(
                            f"Sequence length {len(s_item) if isinstance(s_item, str) else 'invalid'} "
                            f"does not match active logical length {real_seq_len}"
                        )
            elif isinstance(seq, list) and not seq:
                raise ValueError("Empty sequence list is invalid for padded design")
            else:
                s_arr = np.asarray(seq)
                if np.issubdtype(s_arr.dtype, np.integer):
                    if s_arr.ndim == 1:
                        if int(s_arr.shape[0]) != real_seq_len:
                            raise ValueError(
                                f"Sequence length {int(s_arr.shape[0])} does not match active logical length {real_seq_len}"
                            )
                    elif s_arr.ndim == 2:
                        if int(s_arr.shape[0]) != num_seq:
                            raise ValueError(
                                f"Sequence batch size {int(s_arr.shape[0])} does not match single-sequence padded design (expected {num_seq})"
                            )
                        if int(s_arr.shape[1]) != real_seq_len:
                            raise ValueError(
                                f"Sequence length {int(s_arr.shape[1])} does not match active logical length {real_seq_len}"
                            )
                    else:
                        raise ValueError(
                            f"Unsupported integer sequence shape {s_arr.shape} for padded design"
                        )
                else:
                    if s_arr.ndim == 2:
                        if int(s_arr.shape[0]) != real_seq_len or int(s_arr.shape[1]) != alpha:
                            raise ValueError(
                                f"Sequence shape {s_arr.shape} does not match expected logical shape ({real_seq_len}, {alpha})"
                            )
                    elif s_arr.ndim == 3:
                        if int(s_arr.shape[0]) != num_seq:
                            raise ValueError(
                                f"Sequence batch size {int(s_arr.shape[0])} does not match single-sequence padded design (expected {num_seq})"
                            )
                        if int(s_arr.shape[1]) != real_seq_len or int(s_arr.shape[2]) != alpha:
                            raise ValueError(
                                f"Sequence shape {s_arr.shape} does not match expected logical shape ({num_seq}, {real_seq_len}, {alpha})"
                            )
                    else:
                        raise ValueError(
                            f"Unsupported sequence shape {s_arr.shape} for padded design"
                        )
            padded_seq = _pad_sequence_to_capacity(seq, cap_seq_len=cap_seq_len, alphabet_size=alpha)
            padded_seq = np.asarray(padded_seq, dtype=np.float32)
            if padded_seq.ndim == 2:
                x = np.zeros((num_seq, cap_seq_len, alpha), dtype=np.float32)
                x[0] = padded_seq
            elif padded_seq.ndim == 3 and int(padded_seq.shape[0]) == num_seq:
                x = padded_seq.copy()
            else:
                raise ValueError(
                    f"Padded sequence shape {padded_seq.shape} incompatible with single-sequence padded design (num_seq={num_seq})"
                )
            if kwargs.pop("add_seq", False):
                b = b + x[0] * np.float32(1e7)
                if real_seq_len < cap_seq_len:
                    b[real_seq_len:] = 0.0
            if real_seq_len < cap_seq_len:
                x[:, real_seq_len:, :] = 0.0

        if "gumbel" in mode:
            y_gumbel = np.asarray(
                jax.random.gumbel(model.key(), (num_seq, real_seq_len, alpha)),
                dtype=np.float32,
            )
            x_real = x[:, :real_seq_len, :]
            b_real = b[:real_seq_len, :]
            if "soft" in mode:
                y_real = np_softmax(x_real + b_real + y_gumbel).astype(np.float32)
            elif "alpha" in model.opt:
                y_real = (x_real + y_gumbel / float(model.opt["alpha"])).astype(np.float32)
            else:
                y_real = (x_real + y_gumbel).astype(np.float32)
            x[:, :real_seq_len, :] = np.where(x_real.sum(-1, keepdims=True) == 1, x_real, y_real)
            if real_seq_len < cap_seq_len:
                x[:, real_seq_len:, :] = 0.0

        if set_state:
            model._params["seq"] = x
            model._inputs["bias"] = b
        return None

    _padded_design_set_seq._fbc_padded_set_seq = True
    model.set_seq = _padded_design_set_seq

    def _padded_design_get_seq(inp, aux, key=None):
        import jax
        import jax.numpy as jnp
        from colabdesign.shared.model import soft_seq

        params = inp["params"]
        opt_cur = inp["opt"]
        b_seq_mask = jnp.asarray(inp["_fbc_pad_binder_seq_mask"], dtype=jnp.float32)
        valid_b_3d = (b_seq_mask > 0)[None, :, None]
        valid_b_2d = (b_seq_mask > 0)[:, None]

        raw_seq = jnp.asarray(params["seq"], dtype=jnp.float32)
        safe_seq = jnp.where(valid_b_3d, raw_seq, jnp.zeros_like(raw_seq))
        raw_bias = inp.get("bias")
        safe_bias = (
            jnp.where(
                valid_b_2d,
                jnp.asarray(raw_bias, dtype=jnp.float32),
                jnp.zeros_like(raw_bias, dtype=jnp.float32),
            )
            if raw_bias is not None
            else None
        )
        seq = soft_seq(
            safe_seq,
            safe_bias,
            opt_cur,
            key,
            num_seq=model._num,
            shuffle_first=model._args["shuffle_first"],
        )
        # Zero dead binder slots after soft_seq (softmax(0)=0.05 & argmax one-hot are non-zero).
        seq = jax.tree_util.tree_map(
            lambda x: jnp.where(valid_b_3d, x, jnp.zeros_like(x))
            if (getattr(x, "ndim", 0) == 3 and x.shape[1] == cap_seq_len)
            else x,
            seq,
        )
        aux.update({"seq": seq, "seq_pseudo": seq["pseudo"]})

        seq_target = jax.nn.one_hot(
            inp["batch"]["aatype"][:t_len],
            model._args["alphabet_size"],
        )
        seq_target = jnp.broadcast_to(seq_target, (model._num, *seq_target.shape))
        full_seq = jax.tree_util.tree_map(
            lambda x: jnp.concatenate([seq_target, x], axis=1),
            seq,
        )
        seq_mask = inp.get("seq_mask")
        if seq_mask is not None:
            valid_full_3d = (jnp.asarray(seq_mask) > 0)[None, :, None]
            full_seq = jax.tree_util.tree_map(
                lambda x: jnp.where(valid_full_3d, x, jnp.zeros_like(x))
                if (getattr(x, "ndim", 0) == 3 and x.shape[1] == cap)
                else x,
                full_seq,
            )
        return full_seq

    _padded_design_get_seq._fbc_padded_get_seq = True
    model._get_seq = _padded_design_get_seq

    model._get_loss = _make_padded_loss_binder(model)

    orig_animate = getattr(model, "animate", None)
    if callable(orig_animate):
        def _padded_animate(*an_args, **an_kwargs):
            batch = model._inputs.get("batch")
            real_tot = getattr(model, "_fbc_real_total_len", None)
            if isinstance(batch, dict) and "all_atom_positions" in batch and real_tot is not None:
                orig_pos = batch["all_atom_positions"]
                if getattr(orig_pos, "ndim", 0) >= 1 and int(orig_pos.shape[0]) > int(real_tot):
                    batch["all_atom_positions"] = orig_pos[: int(real_tot)]
                    try:
                        return orig_animate(*an_args, **an_kwargs)
                    finally:
                        batch["all_atom_positions"] = orig_pos
            return orig_animate(*an_args, **an_kwargs)

        model.animate = _padded_animate

    if isinstance(getattr(model, "_model", None), dict) and "runner" in model._model:
        model._model = _build_padded_design_callables(model)


def configure_padded_design_length(
    model,
    *,
    target_len: int,
    binder_len: int,
    capacity: int,
) -> None:
    """Configure dynamic masks, scalar lengths, and sentinel IDs on a padded design model."""
    import numpy as np

    configure_padded_validation_length(
        model,
        target_len=int(target_len),
        binder_len=int(binder_len),
        capacity=int(capacity),
    )
    t_len = int(target_len)
    b_len = int(binder_len)
    cap_seq_len = int(model._fbc_cap_seq_len)
    inputs = model._inputs

    binder_seq_mask = np.zeros((cap_seq_len,), dtype=np.float32)
    binder_seq_mask[:b_len] = 1.0
    inputs["_fbc_pad_binder_seq_mask"] = binder_seq_mask
    inputs["_fbc_pad_target_len"] = np.int32(t_len)
    inputs["_fbc_pad_binder_len"] = np.int32(b_len)
    inputs.pop("prev", None)
    if isinstance(getattr(model, "opt", None), dict):
        normalize_design_opt_scalars(model.opt)
