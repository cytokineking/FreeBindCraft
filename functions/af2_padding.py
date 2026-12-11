# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Lane A4 masked length-bucket padding seam (deferred to Epoch 2).

Epoch 0 keeps padding strictly disabled (identity functions) so all lengths
compile and execute identically to Wave 1. Zero heavy top-level imports.
"""
from __future__ import annotations

DEFAULT_LENGTH_BUCKETS: tuple[int, ...] = ()


def is_padding_enabled() -> bool:
    """Return True when masked length-bucket padding is active (always False in Epoch 0)."""
    return False


def select_padded_length(
    length: int,
    *,
    buckets: tuple[int, ...] | None = None,
    enabled: bool = False,
) -> int:
    """Return the padded length for ``length`` (identity in Epoch 0)."""
    del buckets, enabled
    return int(length)


def unpad_output(arr, actual_length: int):
    """Strip bucket padding back to ``actual_length`` (identity in Epoch 0)."""
    del actual_length
    return arr
