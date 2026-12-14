# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Lane A4 pure CUDA subbatch/chunking policy helpers.

Splits forward/validation-only (``validation_only=True``) unchunked length caps
from gradient (``validation_only=False``) caps under true O(N^2) ``cueq_tri_attn``
while preserving conservative 384 ceilings under FP32 / Tier-2 ``cudnn_tri_attn``
and backward compatibility for single-knob ``FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN``
deployments.

All mutable CUDA runtime state (``_CUDA_UNCHUNKED_MAX_LEN``,
``_CUDA_VAL_UNCHUNKED_MAX_LEN``, ``_CUDA_VAL_UNCHUNKED_EXPLICIT``,
``_CUDA_ACTIVE_FLASH_BACKEND``, selftest flags) remains in
``functions/cuda_utils.py``. Zero heavy top-level imports.
"""
from __future__ import annotations

from collections.abc import Mapping
import math
import os
import warnings

from .contracts import (
    CUDA_UNCHUNKED_TIERS_GIB as CUDA_GRAD_UNCHUNKED_TIERS_GIB,
    CUDA_VAL_UNCHUNKED_TIERS_GIB,
    cuda_expanded_tiers_allowed,
)

ENV_GRAD_UNCHUNKED_MAX_LEN = "FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"
ENV_VAL_UNCHUNKED_MAX_LEN = "BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"
ENV_VAL_UNCHUNKED_MAX_LEN_ALIAS = "FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"


def _parse_unchunked_max_len_env(
    env_name: str,
    environ: Mapping[str, str] | None = None,
) -> int | None:
    """Parse an integer unchunked-length env override (clamped >= 384), warning if invalid."""
    env = os.environ if environ is None else environ
    raw = (env.get(env_name) or "").strip()
    if not raw:
        return None
    try:
        return max(384, int(raw))
    except ValueError:
        warnings.warn(
            f"Invalid {env_name}={raw!r} (expected integer >= 384); "
            "falling back to VRAM-tiered CUDA unchunked cap.",
            RuntimeWarning,
        )
        return None


def parse_grad_unchunked_max_len_env(environ: Mapping[str, str] | None = None) -> int | None:
    """Parse ``FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN`` if set (clamped to >= 384)."""
    return _parse_unchunked_max_len_env(ENV_GRAD_UNCHUNKED_MAX_LEN, environ)


def parse_val_unchunked_max_len_env(environ: Mapping[str, str] | None = None) -> int | None:
    """Parse ``BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN`` (fallback ``FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN``)."""
    env = os.environ if environ is None else environ
    if (env.get(ENV_VAL_UNCHUNKED_MAX_LEN) or "").strip():
        return _parse_unchunked_max_len_env(ENV_VAL_UNCHUNKED_MAX_LEN, env)
    return _parse_unchunked_max_len_env(ENV_VAL_UNCHUNKED_MAX_LEN_ALIAS, env)


def recommended_unchunked_max_len(
    effective_vram_gib: float,
    *,
    validation_only: bool = False,
    allow_expanded: bool | None = None,
    environ: Mapping[str, str] | None = None,
) -> int:
    """Return conservative unchunked length cap for O(N^2) cueq_tri_attn by allocator-capped GiB.

    When ``validation_only=False``, delegates to ``contracts.recommended_cuda_unchunked_max_len``
    (expanded single-tenant non-MPS tiers ``384 / 448 / 512 / 640 / 768 / 960 / 1024 / 1280``,
    or legacy tiers ``384 / 512 / 768 / 1024 / 1280`` under multi-worker or NVIDIA MPS packing).
    When ``validation_only=True``, delegates to ``contracts.recommended_cuda_val_unchunked_max_len``
    (forward tiers: ``384 / 640 / 1024 / 1280 / 1536 / 2048`` for ``<10 / >=10 / >=15 / >=28 / >=48 / >=68 GiB``).
    """
    vram = float(effective_vram_gib)
    if math.isnan(vram) or vram <= 0.0:
        return 384
    if validation_only:
        from .contracts import recommended_cuda_val_unchunked_max_len

        return recommended_cuda_val_unchunked_max_len(vram)
    from .contracts import recommended_cuda_unchunked_max_len

    expanded = (
        cuda_expanded_tiers_allowed(environ=environ)
        if allow_expanded is None
        else bool(allow_expanded)
    )
    return recommended_cuda_unchunked_max_len(vram, allow_expanded=expanded)


def recommended_flash_chunk_size(
    total_len: int,
    effective_vram_gib: float,
    *,
    validation_only: bool = False,
) -> int:
    """Return flash-compatible subbatch chunk size in ``{32, 64, 128}`` when ``N > cap``."""
    del validation_only  # Keep conservative VRAM-tiered {32, 64, 128} chunks above cap.
    from .contracts import recommended_cuda_flash_chunk_size

    return recommended_cuda_flash_chunk_size(total_len, effective_vram_gib)


def resolve_unchunked_caps(
    effective_vram_gib: float,
    *,
    max_len: int | None = None,
    val_max_len: int | None = None,
    environ: Mapping[str, str] | None = None,
) -> tuple[int, int | None]:
    """Resolve ``(grad_cap, val_cap)`` for ``cuda_utils.enable_cuda_unchunked_prep``.

    Override precedence (consistent with ``cuda_subbatch_threshold``):
      1. Programmatic ``max_len`` / ``val_max_len`` wins over env overrides.
      2. ``BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN`` (or ``FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN``)
         overrides the forward/validation cap independently.
      3. Single-knob ``FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN`` (when neither val env var
         nor programmatic ``val_max_len`` is set) caps BOTH gradient and forward at
         ``grad_cap`` to preserve backward compatibility for existing single-knob deployments.
      4. Otherwise derives split VRAM tiers from ``effective_vram_gib``.

    Returns:
      - ``grad_cap``: int >= 384 stored in ``cuda_utils._CUDA_UNCHUNKED_MAX_LEN``.
      - ``val_cap``: int >= 384 stored in ``cuda_utils._CUDA_VAL_UNCHUNKED_MAX_LEN``,
        or ``None`` when an explicit programmatic ``max_len`` override was supplied
        without ``val_max_len`` or a val env override.
    """
    env = os.environ if environ is None else environ
    env_val_cap = parse_val_unchunked_max_len_env(env)

    if max_len is not None:
        grad_cap = max(384, int(max_len))
        if val_max_len is not None:
            resolved_val: int | None = max(384, int(val_max_len))
        elif env_val_cap is not None:
            resolved_val = env_val_cap
        else:
            resolved_val = None
        return grad_cap, resolved_val

    env_grad_cap = parse_grad_unchunked_max_len_env(env)
    if env_grad_cap is not None:
        grad_cap = env_grad_cap
    else:
        grad_cap = recommended_unchunked_max_len(
            effective_vram_gib, validation_only=False, environ=environ
        )

    if val_max_len is not None:
        resolved_val = max(384, int(val_max_len))
    elif env_val_cap is not None:
        resolved_val = env_val_cap
    elif env_grad_cap is not None:
        # Preserve single-knob FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN ceiling when no
        # separate forward/validation cap was requested.
        resolved_val = grad_cap
    else:
        tier_val = recommended_unchunked_max_len(effective_vram_gib, validation_only=True)
        resolved_val = max(grad_cap, tier_val)
    return grad_cap, resolved_val


def cuda_subbatch_threshold(
    effective_vram_gib: float | None = None,
    *,
    validation_only: bool = False,
    active_unchunked_max_len: int | None = None,
    active_val_unchunked_max_len: int | None = None,
    val_cap_is_explicit: bool = False,
    use_cueq_bf16: bool = True,
    environ: Mapping[str, str] | None = None,
) -> int:
    """Return the active total-length threshold above which CUDA subbatching triggers.

    Pure policy helper with consistent install-time vs. lookup-time precedence:
      - When ``use_cueq_bf16`` is False, always returns the stock ``384`` threshold.
      - When ``validation_only`` is True:
          1. Explicit programmatic ``active_val_unchunked_max_len`` (``val_cap_is_explicit=True``)
          2. ``BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN`` / ``FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN``
          3. Active runtime ``active_val_unchunked_max_len`` or ``active_unchunked_max_len``
          4. Single-knob ``FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN`` ceiling
          5. Forward VRAM tier table from ``effective_vram_gib``.
      - When ``validation_only`` is False:
          1. Active runtime ``active_unchunked_max_len``
          2. ``FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN``
          3. Gradient VRAM tier table from ``effective_vram_gib``.
    """
    if not use_cueq_bf16:
        return 384

    if validation_only:
        if val_cap_is_explicit and active_val_unchunked_max_len is not None:
            return max(384, int(active_val_unchunked_max_len))
        env_val_cap = parse_val_unchunked_max_len_env(environ)
        if env_val_cap is not None:
            return env_val_cap
        if active_val_unchunked_max_len is not None:
            return max(384, int(active_val_unchunked_max_len))
        if active_unchunked_max_len is not None:
            return max(384, int(active_unchunked_max_len))
        env_grad_cap = parse_grad_unchunked_max_len_env(environ)
        if env_grad_cap is not None:
            return env_grad_cap
        if effective_vram_gib is not None:
            return recommended_unchunked_max_len(
                float(effective_vram_gib),
                validation_only=True,
            )
        return 384

    if active_unchunked_max_len is not None:
        return max(384, int(active_unchunked_max_len))
    env_grad_cap = parse_grad_unchunked_max_len_env(environ)
    if env_grad_cap is not None:
        return env_grad_cap
    if effective_vram_gib is not None:
        return recommended_unchunked_max_len(
            float(effective_vram_gib),
            validation_only=False,
            environ=environ,
        )
    return 384
