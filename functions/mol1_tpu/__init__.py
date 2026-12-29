# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).
#
# Upstream notices preserved per THIRD_PARTY_LICENSES.md (Sections 5 & 8):
# - Ported/transcribed from sokrypton/colabfold-cuda (Sergey Ovchinnikov,
#   "THE BEER-WARE LICENSE" Revision 42) and pairs with sokrypton/colabfold-cpp.
# - Implements the Mol-1 architecture by Molence Bio / Molence Research Team
#   (Apache-2.0; https://github.com/molence/Mol-1).

"""Vendored Cloud TPU Mol-1 inference engine (JAX + Pallas Mosaic).

Ports ``sokrypton/colabfold-cuda``'s fast ``cf-af3 --model=mol1`` execution graph
to Google Cloud TPUs (``v5e``, ``v6e`` Trillium, ``v5p`` Megacore), reusing
``sokrypton/colabfold-cpp``'s pure-CPU ``af3-featurise`` / ``fetch-weights``
front-end and FreeBindCraft's ``functions/pallas_tpu.py`` Flash Triangle Attention.
"""
from __future__ import annotations
