# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Lane C1 CUDA 13 / CUDA Graphs / multi-stream execution seam.

Epoch 0 provides strictly sequential, zero-overhead no-op seams so Lane C1 can
qualify CUDA 13 stacks, CUDA Graphs, and multi-stream monomer validation in
isolated commits. Zero heavy top-level imports.
"""
from __future__ import annotations

from typing import Callable, Iterable, TypeVar

T = TypeVar("T")
R = TypeVar("R")

DEFAULT_CUDA_STREAM_COUNT: int = 1


def is_multi_stream_enabled() -> bool:
    """Return True when multi-stream monomer prediction is active (always False in Epoch 0)."""
    return False


def cuda_runtime_stack_info() -> dict[str, object]:
    """Return Epoch 0 CUDA execution seam metadata without importing JAX/CUDA."""
    return {
        "cuda_graphs_enabled": False,
        "multi_stream_enabled": False,
        "max_streams": DEFAULT_CUDA_STREAM_COUNT,
    }


def run_monomer_predictions(
    predict_fn: Callable[[T], R],
    items: Iterable[T],
    *,
    max_streams: int = DEFAULT_CUDA_STREAM_COUNT,
) -> list[R]:
    """Execute monomer prediction callbacks sequentially in Epoch 0."""
    del max_streams
    return [predict_fn(item) for item in items]
