# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Empirically calibrated Cloud TPU HBM-tier, attention-routing, and remat policies.

Calibrated across Cloud TPU v5e (15.75 GiB usable, 128x128 MXU), v6e Trillium
(31.24 GiB usable, 256x256 MXU), and v5p Megacore (95.73 GiB usable per logical
2-core device, 128x128 MXU) on jax[tpu]==0.11.2 / libtpu==0.0.48.1.
"""
from __future__ import annotations

import os

# Conservative HBM-tiered unchunked ceilings (grad, XLA stock attention, use_remat=True).
TPU_UNCHUNKED_TIERS_GIB: tuple[tuple[float, int], ...] = (
    (12.0, 384),
    (18.0, 448),
    (22.0, 512),
    (36.0, 640),
    (44.0, 768),
    (64.0, 896),
    (90.0, 1024),
)

# Conservative HBM-tiered unchunked ceilings (inference/val, XLA stock attention).
TPU_INFERENCE_UNCHUNKED_TIERS_GIB: tuple[tuple[float, int], ...] = (
    (12.0, 512),
    (20.0, 640),
    (28.0, 768),
    (48.0, 1024),
    (64.0, 1280),
)

# Strict-O(N^2)-HBM Pallas Mosaic Flash Triangle Attention unchunked ceilings:
#   v5e (15.75 GiB) -> grad 640 / val 640
#   v6e (31.24 GiB) -> grad 1024 / val 1024
#   v5p (95.73 GiB) -> grad 1280 / val 1280
TPU_FLASH_UNCHUNKED_TIERS_GIB: tuple[tuple[float, int], ...] = (
    (12.0, 512),
    (14.5, 640),
    (24.0, 896),
    (28.0, 1024),
    (64.0, 1280),
)

TPU_FLASH_INFERENCE_UNCHUNKED_TIERS_GIB: tuple[tuple[float, int], ...] = (
    (12.0, 640),
    (24.0, 1024),
    (64.0, 1280),
)

# Empirically calibrated v6e forward-only validation crossover:
#   On v6e-1 with stock XLA LayerNorm, stock/chunked attention beats Pallas at N<=256
#   (at N=256: stock 311.9 ms vs pallas 321.4 ms and bchunk 378.5 ms).
TPU_V6E_VAL_SMALL_STOCK_MAX_LEN: int = 256

# Selective save_pallas remat HBM ceilings (auto mode):
#   v6e (32 GiB): N<=512 (+8.5-9.0% step speedup; N=640+ stays on block remat)
#   v5p (96 GiB): N<=768 (+9.7-10.1% step speedup)
#   v5e (16 GiB): disabled in auto (HBM too tight)
TPU_SAVE_PALLAS_MAX_LEN_V6E: int = 512
TPU_SAVE_PALLAS_MAX_LEN_V5P: int = 768

TPU_VALID_REMAT_POLICIES: frozenset[str] = frozenset({"block", "save_pallas", "auto"})


def recommended_tpu_unchunked_max_len(
    effective_hbm_gib: float | None = None,
    *,
    is_inference: bool = False,
    flash_attn: bool = False,
) -> int:
    """Choose unchunked length ceiling for TPU triangle attention by usable HBM budget."""
    for env_key in (
        "FREEBINDCRAFT_TPU_VAL_MAX_UNCHUNKED_LEN" if is_inference else "FREEBINDCRAFT_TPU_MAX_UNCHUNKED_LEN",
        "FREEBINDCRAFT_TPU_MAX_UNCHUNKED_LEN",
    ):
        override = os.environ.get(env_key, "").strip()
        if override:
            try:
                return max(384, int(override))
            except ValueError:
                pass
    if effective_hbm_gib is None:
        from . import tpu_utils

        gib = tpu_utils.effective_tpu_hbm_gib()
    else:
        gib = float(effective_hbm_gib)
    if gib <= 0.0:
        return 384
    if flash_attn:
        tiers = (
            TPU_FLASH_INFERENCE_UNCHUNKED_TIERS_GIB
            if is_inference
            else TPU_FLASH_UNCHUNKED_TIERS_GIB
        )
    else:
        tiers = (
            TPU_INFERENCE_UNCHUNKED_TIERS_GIB
            if is_inference
            else TPU_UNCHUNKED_TIERS_GIB
        )
    cap = 384
    for min_gib, max_len in tiers:
        if gib >= min_gib:
            cap = max_len
    return cap


def is_v6e_or_newer(
    chip_version: str | None = None,
    mxu_column_size: int | None = None,
) -> bool:
    """Return True when running on Cloud TPU v6e+ (MXU column size >= 256)."""
    if chip_version is None and mxu_column_size is None:
        from . import tpu_utils

        if not tpu_utils.is_tpu_backend():
            return False
        try:
            info = tpu_utils.tpu_device_info() or {}
        except Exception:
            return False
        chip_version = str(info.get("chip_version") or info.get("device_kind") or "").strip().lower() or None
        mxu_column_size = info.get("mxu_column_size")
    if mxu_column_size is not None and int(mxu_column_size) >= 256:
        return True
    if not chip_version:
        return False
    cv = str(chip_version).strip().lower()
    if cv.startswith("tpu "):
        cv = cv[4:].strip()
    if cv.startswith("v") and len(cv) >= 2 and cv[1].isdigit():
        return int(cv[1]) >= 6
    return False


def is_v5p_chip(chip_version: str | None = None) -> bool:
    """Return True when ``chip_version`` identifies Cloud TPU v5p Megacore."""
    if not chip_version:
        return False
    low = str(chip_version).strip().lower()
    return "v5p" in low or low == "5p" or low == "tpu v5"


def recommended_tpu_attention_route(
    *,
    chip_kind: str | None = None,
    mxu_column_size: int | None = None,
    role: str = "grad",
    seq_len: int,
    heads: int | None = None,
    head_dim: int | None = None,
) -> str | None:
    """Return chip- and role-aware attention override, or ``None`` for default planner.

    Only fires for unqualified/default ``auto`` dispatch (never overrides explicit
    user/env backend selections).
    """
    _ = (heads, head_dim)
    if chip_kind is None and mxu_column_size is None:
        return None
    eff_role = str(role or "grad").strip().lower()
    s = int(seq_len)
    if eff_role in ("val", "eval", "predict", "inference"):
        if is_v6e_or_newer(chip_version=chip_kind, mxu_column_size=mxu_column_size):
            if s <= TPU_V6E_VAL_SMALL_STOCK_MAX_LEN:
                return "stock"
    return None


def resolve_tpu_remat_policy(
    seq_len: int,
    *,
    requested: str | None = None,
    chip_version: str | None = None,
    mxu_column_size: int | None = None,
    effective_hbm_gib: float | None = None,
) -> str:
    """Resolve effective TPU Evoformer remat policy (``'block'`` or ``'save_pallas'``).

    ``'auto'`` promotes ``'save_pallas'`` for ``v6e`` at ``N <= 512`` and ``v5p``
    at ``N <= 768`` (saving +8.5-10.1% step time by avoiding Pallas Flash TriAttn
    recomputation in backward) while keeping ``v5e`` and longer complexes safely
    on full ``'block'`` remat.
    """
    raw = (
        str(requested).strip().lower()
        if requested is not None
        else os.environ.get("FREEBINDCRAFT_TPU_REMAT_POLICY", "auto").strip().lower()
    )
    if raw in ("", "default"):
        raw = "auto"
    if raw not in TPU_VALID_REMAT_POLICIES:
        return "block"
    if raw in ("block", "save_pallas"):
        return raw
    s = int(seq_len)
    if is_v5p_chip(chip_version) or (effective_hbm_gib is not None and float(effective_hbm_gib) >= 64.0):
        return "save_pallas" if s <= TPU_SAVE_PALLAS_MAX_LEN_V5P else "block"
    if is_v6e_or_newer(chip_version=chip_version, mxu_column_size=mxu_column_size) or (
        effective_hbm_gib is not None and float(effective_hbm_gib) >= 28.0
    ):
        return "save_pallas" if s <= TPU_SAVE_PALLAS_MAX_LEN_V6E else "block"
    return "block"
