#!/usr/bin/env python3
# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Standalone PyTorch/tmol worker for relaxation and interface scoring.

This module intentionally avoids importing ``functions.*`` so it can execute cleanly
inside an isolated Python/tmol environment (for example ``$CONDA_PREFIX/tmol-venv``
on Linux CUDA) without pulling in JAX, OpenMM, or ColabDesign.
"""

import argparse
import contextlib
import gc
import inspect
import json
import math
import os
import platform
import sys
import tempfile
import time
import traceback
import warnings

import numpy as np
import torch
import tmol
from tmol.ops import (
    get_chain_mask,
    per_residue_block_pair_energies,
    res_mask_to_coord_mask,
)
from tmol.pack import (
    FixedAAChiSampler,
    IncludeCurrentSampler,
    create_dunbrack_sampler_from_database,
)
from tmol.pack.rotamer._conjugated_groups import _add_conjugated_group_sampler
from tmol.pose._pose_stack_builder import PoseStackBuilder
from tmol.score import create_mainchain_coordinate_constraints

warnings.filterwarnings(
    "ignore",
    message=".*Sparse invariant checks are implicitly disabled.*",
    category=UserWarning,
)

# Canonical beta_nov2016 fa_ljrep weight (from tmol/database/score_functions/beta2016.sfxn).
_DEFAULT_BETA2016_FA_LJREP = 0.55

# Maximum number of poses scored together in one PoseStack chunk to keep peak helper
# memory well inside the 1.5 GiB tmol reserve (METAL_TMOL_HELPER_GB = 1.5).
DEFAULT_SCORE_BATCH_CHUNK_SIZE = 8

# Default relax PoseStack chunk sizes:
# - <= 2 on < 40 GiB / unknown CUDA so 5-model pTM validation stays well inside VRAM limits
# - 4 on Apple Silicon unified memory and 40-79 GiB CUDA GPUs
# - 8 on >= 80 GiB CUDA (measured 2.28x vs bs=1 and 1.11x vs bs=4 on 20-pose RTX PRO 6000
#   while keeping peak reserved VRAM <= 0.91 GiB and fitting 5-model validation in 1 chunk)
DEFAULT_RELAX_BATCH_CHUNK_SIZE_SMALL_CUDA = 2
DEFAULT_RELAX_BATCH_CHUNK_SIZE_LARGE = 4
DEFAULT_RELAX_BATCH_CHUNK_SIZE_XLARGE_CUDA = 8
CUDA_LARGE_VRAM_THRESHOLD_GIB = 40.0
CUDA_XLARGE_VRAM_THRESHOLD_GIB = 80.0

# Pressure-triggered CUDA caching-allocator cleanup limits for persistent serve_loop.
DEFAULT_CUDA_CACHE_MAX_RESERVED_MIB_LARGE = 1536.0
DEFAULT_CUDA_CACHE_MAX_RESERVED_MIB_SMALL = 768.0
DEFAULT_CUDA_GC_INTERVAL = 16
_SERVE_REQUEST_COUNT = 0
_FAST_RELAX_SUPPORTS_RELEASE_BETWEEN_STAGES = None

# Per-array transient scratch budget for vectorized SASA matrices so combined peak
# scratch stays strictly <= 32 MiB even on large or dense interfaces.
_SASA_SCRATCH_BUDGET_BYTES = 16 * 1024 * 1024


def _fibonacci_sphere(n_points):
    """Return ``[n_points, 3]`` unit vectors evenly distributed on the unit sphere."""
    idx = np.arange(n_points, dtype=np.float64)
    golden_angle = np.pi * (3.0 - np.sqrt(5.0))
    y = 1.0 - 2.0 * (idx + 0.5) / float(n_points)
    radius = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    theta = golden_angle * idx
    return np.stack([radius * np.cos(theta), y, radius * np.sin(theta)], axis=1)


def _build_sphere_patches(sphere_pts, n_patches=128):
    """Partition unit sphere points into compact Voronoi caps for exact bounding-cone culling.

    For every point ``s`` in patch ``b`` with centroid ``mu_b`` and max chord radius ``r_b``,
    Cauchy-Schwarz guarantees ``|s . u - mu_b . u| <= r_b * ||u||`` for any vector ``u``.
    """
    seeds = _fibonacci_sphere(n_patches)
    assign = np.argmax(sphere_pts @ seeds.T, axis=1)
    patch_pts = []
    patch_pts_T = []
    centers = []
    radii = []
    sizes = []
    for p in range(n_patches):
        idx = np.flatnonzero(assign == p)
        if idx.size == 0:
            continue
        pts_p = np.ascontiguousarray(sphere_pts[idx], dtype=np.float64)
        mu = np.mean(pts_p, axis=0)
        rad = float(np.max(np.linalg.norm(pts_p - mu, axis=1)))
        patch_pts.append(pts_p)
        patch_pts_T.append(np.ascontiguousarray(pts_p.T, dtype=np.float64))
        centers.append(mu)
        radii.append(rad)
        sizes.append(int(idx.size))
    centers_arr = np.ascontiguousarray(np.asarray(centers, dtype=np.float64))
    radii_arr = np.ascontiguousarray(np.asarray(radii, dtype=np.float64))
    sizes_arr = np.ascontiguousarray(np.asarray(sizes, dtype=np.int64))
    return {
        "n_pts": int(sphere_pts.shape[0]),
        "centers_T": np.ascontiguousarray(centers_arr.T, dtype=np.float64),
        "centers_T_f32": np.ascontiguousarray(centers_arr.T, dtype=np.float32),
        "radii": radii_arr,
        "radii_f32": np.ascontiguousarray(radii_arr, dtype=np.float32),
        "sizes": sizes_arr,
        "patch_pts": patch_pts,
        "patch_pts_T": patch_pts_T,
    }


_SASA_SPHERE_COARSE = _fibonacci_sphere(200)
_SASA_SPHERE_COARSE_T = np.ascontiguousarray(_SASA_SPHERE_COARSE.T, dtype=np.float64)
_SASA_SPHERE_FINE = _fibonacci_sphere(8192)
_SASA_SPHERE_FINE_PATCHES = _build_sphere_patches(_SASA_SPHERE_FINE, n_patches=128)


@contextlib.contextmanager
def _mps_offload_override(mps_offload):
    """Temporarily override ``TMOL_MPS_OFFLOAD`` for one worker request when explicitly set."""
    if mps_offload is None:
        yield
        return
    prev = os.environ.get("TMOL_MPS_OFFLOAD")
    os.environ["TMOL_MPS_OFFLOAD"] = "1" if bool(mps_offload) else "0"
    try:
        yield
    finally:
        if prev is None:
            os.environ.pop("TMOL_MPS_OFFLOAD", None)
        else:
            os.environ["TMOL_MPS_OFFLOAD"] = prev


def _get_clean_beta2016_score_function(torch_device):
    """Return the memoized beta2016 ScoreFunction with canonical default weights restored."""
    sfxn = tmol.beta2016_score_function(torch_device)
    if abs(float(sfxn.get_weight(tmol.ScoreType.fa_ljrep)) - _DEFAULT_BETA2016_FA_LJREP) > 1e-6:
        sfxn.set_weight(tmol.ScoreType.fa_ljrep, _DEFAULT_BETA2016_FA_LJREP)
    if float(sfxn.get_weight(tmol.ScoreType.constraint)) != 0.0:
        sfxn.set_weight(tmol.ScoreType.constraint, 0.0)
    return sfxn


def select_tmol_device(device_spec=None):
    """Select the torch device for tmol pose stacks and score functions.

    On Apple Silicon, ``tmol`` requires poses on ``cpu`` and automatically offloads
    supported terms and simulated annealing to Metal/MPS.
    """
    if device_spec is None:
        env_device = os.environ.get("BINDCRAFT_TMOL_DEVICE", "").strip()
        if env_device:
            device_spec = env_device
    if device_spec is None or str(device_spec).lower() == "auto":
        if torch.cuda.is_available() and tmol.has_cuda():
            return torch.device("cuda")
        return torch.device("cpu")

    normalized = str(device_spec).lower()
    if normalized == "cuda":
        if not (torch.cuda.is_available() and tmol.has_cuda()):
            raise RuntimeError("CUDA requested for tmol, but CUDA/tmol-cu is unavailable")
        return torch.device("cuda")
    if normalized == "cpu":
        return torch.device("cpu")
    raise ValueError(f"Unsupported tmol device specification: {device_spec!r}")


def mps_offload_active():
    """Return True when tmol Apple Silicon Metal/MPS offload is enabled."""
    try:
        from tmol.score._mps_offload import mps_offload_enabled

        return bool(mps_offload_enabled())
    except Exception:
        return False


def _resolve_chain_masks(pose_stack, binder_chain="B", target_chain="A"):
    """Return boolean masks [n_poses, max_n_blocks] for target (all non-binder) and binder chains.

    Target residues always include every valid non-binder block so multi-chain or
    de-concatenated targets (e.g. chain ``A`` split into ``C,D``) remain consistent
    with separated-complex translation, which shifts only ``binder_chain``.
    """
    mask_b = get_chain_mask(pose_stack, binder_chain)
    if not bool(mask_b.any(dim=1).all()):
        raise ValueError(f"Binder chain {binder_chain!r} not found in pose stack")

    mask_a = (pose_stack.block_type_ind >= 0) & (~mask_b)
    if not bool(mask_a.any(dim=1).all()):
        raise ValueError(
            f"Target chain {target_chain!r} (or non-binder residues) not found in pose stack"
        )
    return mask_a, mask_b


def _extract_block_type_hbond_topology(block_type):
    """Extract real H-bond donor ``(heavy_idx, h_idx)`` pairs and acceptor ``(acc_idx, base_inds)``.

    Uses ``block_type.hbbt_params`` populated by tmol's ``HBondEnergyTerm`` so only
    chemically valid polar H-bond donors and acceptors are considered (excluding
    non-acceptor nitrogens such as backbone amide N, Arg NE/NH1/NH2, Lys NZ, Pro N,
    and sulfur atoms such as Met SD / Cys SG).
    """
    hb = getattr(block_type, "hbbt_params", None)
    if hb is None:
        raise RuntimeError(
            f"BlockType {block_type.name!r} is missing hbbt_params; "
            "render a scoring module before H-bond analysis"
        )

    tile_size = int(hb.tile_donH_inds.shape[1])
    donor_pairs = []
    for tile_idx in range(int(hb.tile_donH_inds.shape[0])):
        for h_local, don_hvy in zip(
            hb.tile_donH_inds[tile_idx], hb.tile_donH_hvy_inds[tile_idx]
        ):
            h_loc_int = int(h_local)
            d_int = int(don_hvy)
            if h_loc_int >= 0 and d_int >= 0:
                donor_pairs.append((d_int, tile_idx * tile_size + h_loc_int))

    bonds = block_type.intrares_indexed_bonds.bonds.detach().cpu().numpy()[0]
    bond_spans = block_type.intrares_indexed_bonds.bond_spans.detach().cpu().numpy()[0]
    is_hydrogen = hb.is_hydrogen

    acc_info = []
    for acc_idx in hb.acc_inds:
        ai = int(acc_idx)
        bases = []
        span_start = int(bond_spans[ai, 0])
        span_end = int(bond_spans[ai, 1])
        for b_idx in range(span_start, span_end):
            nbr = int(bonds[b_idx, 1])
            if 0 <= nbr < block_type.n_atoms and not bool(is_hydrogen[nbr]):
                bases.append(nbr)
        acc_info.append((ai, bases))

    return donor_pairs, acc_info


def _is_valid_hbond_geometry(
    d_coord,
    h_coord,
    a_coord,
    base_coords=None,
    d_ha_max=2.50,
    d_da_max=3.50,
    cos_dha_max=-0.50,
    cos_bah_max=-0.05,
):
    """Check physical donor-H...acceptor distances, D-H...A angle, and B-A...H angle."""
    vec_ha = a_coord - h_coord
    dist_ha = float(np.linalg.norm(vec_ha))
    if dist_ha >= d_ha_max or dist_ha < 1e-6:
        return False

    dist_da = float(np.linalg.norm(d_coord - a_coord))
    if dist_da >= d_da_max:
        return False

    vec_hd = d_coord - h_coord
    norm_hd = float(np.linalg.norm(vec_hd))
    if norm_hd < 1e-6:
        return False

    cos_dha = float(np.dot(vec_hd, vec_ha)) / (norm_hd * dist_ha)
    if cos_dha > cos_dha_max:
        return False

    if base_coords is not None and len(base_coords) > 0:
        base_center = np.mean(base_coords, axis=0)
        vec_ab = base_center - a_coord
        norm_ab = float(np.linalg.norm(vec_ab))
        if norm_ab > 1e-6:
            # vec_ah = h_coord - a_coord = -vec_ha
            cos_bah = float(np.dot(vec_ab, -vec_ha)) / (norm_ab * dist_ha)
            if cos_bah > cos_bah_max:
                return False

    return True


def _resolve_block_type(pose_stack, active_block_types, block_type_ind_np, block_idx, pose_idx=0):
    """Resolve a block's BlockType without triggering per-block CUDA->CPU scalar syncs."""
    if active_block_types is not None and block_type_ind_np is not None:
        return active_block_types[int(block_type_ind_np[block_idx])]
    return pose_stack.block_type(pose_idx, block_idx)


def _get_block_type_hbond_topology(block_type, topo_cache=None):
    """Fetch ``block_type`` H-bond topology, memoized in ``topo_cache`` when provided."""
    if topo_cache is None:
        return _extract_block_type_hbond_topology(block_type)
    bt_key = id(block_type)
    topo = topo_cache.get(bt_key)
    if topo is None:
        topo = _extract_block_type_hbond_topology(block_type)
        topo_cache[bt_key] = topo
    return topo


def _extract_polar_residue_geometry(
    pose_stack,
    coords_np,
    block_idx,
    *,
    active_block_types=None,
    block_type_ind_np=None,
    block_coord_offset_np=None,
    topo_cache=None,
    pose_idx=0,
):
    """Return ``(donor_heavy_H_pairs, acceptor_info, residue_coords)`` for one block."""
    bt = _resolve_block_type(
        pose_stack, active_block_types, block_type_ind_np, block_idx, pose_idx=pose_idx
    )
    offset = (
        int(block_coord_offset_np[block_idx])
        if block_coord_offset_np is not None
        else int(pose_stack.block_coord_offset[pose_idx, block_idx])
    )
    res_coords = coords_np[offset : offset + bt.n_atoms]
    raw_donors, raw_acceptors = _get_block_type_hbond_topology(bt, topo_cache)

    donor_h_pairs = [
        (d_idx, h_idx)
        for d_idx, h_idx in raw_donors
        if np.all(np.isfinite(res_coords[d_idx])) and np.all(np.isfinite(res_coords[h_idx]))
    ]
    acc_info = [
        (
            a_idx,
            [b_idx for b_idx in base_inds if np.all(np.isfinite(res_coords[b_idx]))],
        )
        for a_idx, base_inds in raw_acceptors
        if np.all(np.isfinite(res_coords[a_idx]))
    ]
    return donor_h_pairs, acc_info, res_coords


def _count_atomic_hbonds_in_pair(
    pose_stack,
    coords_np,
    block_a,
    block_b,
    *,
    active_block_types=None,
    block_type_ind_np=None,
    block_coord_offset_np=None,
    topo_cache=None,
    pose_idx=0,
):
    """Count valid cross-residue donor-H...acceptor H-bonds between two blocks."""
    dh_a, acc_a, coords_a = _extract_polar_residue_geometry(
        pose_stack,
        coords_np,
        block_a,
        active_block_types=active_block_types,
        block_type_ind_np=block_type_ind_np,
        block_coord_offset_np=block_coord_offset_np,
        topo_cache=topo_cache,
        pose_idx=pose_idx,
    )
    dh_b, acc_b, coords_b = _extract_polar_residue_geometry(
        pose_stack,
        coords_np,
        block_b,
        active_block_types=active_block_types,
        block_type_ind_np=block_type_ind_np,
        block_coord_offset_np=block_coord_offset_np,
        topo_cache=topo_cache,
        pose_idx=pose_idx,
    )

    count = 0
    for dh_list, donor_coords, acc_list, acc_coords in (
        (dh_a, coords_a, acc_b, coords_b),
        (dh_b, coords_b, acc_a, coords_a),
    ):
        for donor_idx, h_idx in dh_list:
            d_coord = donor_coords[donor_idx]
            h_coord = donor_coords[h_idx]
            for acc_idx, base_inds in acc_list:
                base_coords = acc_coords[base_inds] if base_inds else None
                if _is_valid_hbond_geometry(
                    d_coord,
                    h_coord,
                    acc_coords[acc_idx],
                    base_coords=base_coords,
                    d_ha_max=2.50,
                    d_da_max=3.50,
                    cos_dha_max=-0.50,
                    cos_bah_max=-0.05,
                ):
                    count += 1
    return int(count)


def _count_interface_hbonds(
    pose_stack, sfxn, pair_terms, mask_a, mask_b, cutoff=-0.1, pose_idx=0
):
    """Count interface H-bonds gated by tmol block-pair hbond energy."""
    hb_idx = sfxn.all_score_types().index(tmol.ScoreType.hbond)
    hb_matrix = pair_terms[hb_idx, pose_idx]
    a_indices = torch.where(mask_a[pose_idx])[0].tolist()
    b_indices = torch.where(mask_b[pose_idx])[0].tolist()
    if not a_indices or not b_indices:
        return 0

    hb_sym_np = (hb_matrix + hb_matrix.T).detach().cpu().numpy()
    sub_hb = hb_sym_np[np.ix_(a_indices, b_indices)]
    hit_ai, hit_bi = np.nonzero(sub_hb < cutoff)
    if hit_ai.size == 0:
        return 0

    coords_np = pose_stack.coords[pose_idx].detach().cpu().numpy()
    block_type_ind_np = pose_stack.block_type_ind[pose_idx].detach().cpu().numpy()
    block_coord_offset_np = pose_stack.block_coord_offset[pose_idx].detach().cpu().numpy()
    pbt = getattr(pose_stack, "packed_block_types", None)
    active_block_types = pbt.active_block_types if pbt is not None else None
    topo_cache = {}

    total_hbonds = 0
    for r_i, c_i in zip(hit_ai.tolist(), hit_bi.tolist()):
        total_hbonds += _count_atomic_hbonds_in_pair(
            pose_stack,
            coords_np,
            a_indices[r_i],
            b_indices[c_i],
            active_block_types=active_block_types,
            block_type_ind_np=block_type_ind_np,
            block_coord_offset_np=block_coord_offset_np,
            topo_cache=topo_cache,
            pose_idx=pose_idx,
        )
    return int(total_hbonds)


def _compute_residue_local_frame(block_type, res_coords):
    """Return a 3x3 orthonormal frame (columns e1, e2, e3) rigidly attached to a residue.

    Uses backbone ``(N, CA, C)`` atoms so every Fibonacci SASA sphere rotates identically
    under any global rigid transformation ``R @ x + t``, making atomic SASA strictly
    rigid-rotation and translation invariant. Falls back deterministically to the first
    three finite non-collinear atoms in ``block_type`` if any of ``N/CA/C`` is absent.
    """
    atom_to_idx = getattr(block_type, "atom_to_idx", None)
    if atom_to_idx is not None:
        n_idx = atom_to_idx.get("N")
        ca_idx = atom_to_idx.get("CA")
        c_idx = atom_to_idx.get("C")
    else:
        name_map = {atom.name: idx for idx, atom in enumerate(block_type.atoms)}
        n_idx = name_map.get("N")
        ca_idx = name_map.get("CA")
        c_idx = name_map.get("C")

    if n_idx is not None and ca_idx is not None and c_idx is not None:
        p_n = np.asarray(res_coords[n_idx], dtype=np.float64)
        p_ca = np.asarray(res_coords[ca_idx], dtype=np.float64)
        p_c = np.asarray(res_coords[c_idx], dtype=np.float64)
        if np.all(np.isfinite(p_n)) and np.all(np.isfinite(p_ca)) and np.all(np.isfinite(p_c)):
            v1 = p_ca - p_n
            n1 = float(np.linalg.norm(v1))
            if n1 > 1e-6:
                e1 = v1 / n1
                v2_raw = p_c - p_ca
                v2 = v2_raw - float(np.dot(v2_raw, e1)) * e1
                n2 = float(np.linalg.norm(v2))
                if n2 > 1e-6:
                    e2 = v2 / n2
                    e3 = np.cross(e1, e2)
                    return np.stack([e1, e2, e3], axis=1)

    # Deterministic fallback using canonical atom order (heavy atoms first, then any atom).
    hb = getattr(block_type, "hbbt_params", None)
    is_h = hb.is_hydrogen if hb is not None else None
    heavy_pts = []
    other_pts = []
    for loc in range(block_type.n_atoms):
        pt = np.asarray(res_coords[loc], dtype=np.float64)
        if not np.all(np.isfinite(pt)):
            continue
        if is_h is not None and not bool(is_h[loc]):
            heavy_pts.append(pt)
        else:
            other_pts.append(pt)
    finite_pts = heavy_pts + other_pts
    if len(finite_pts) >= 3:
        p0 = finite_pts[0]
        for j in range(1, len(finite_pts)):
            v1 = finite_pts[j] - p0
            n1 = float(np.linalg.norm(v1))
            if n1 <= 1e-6:
                continue
            e1 = v1 / n1
            for k in range(j + 1, len(finite_pts)):
                v2_raw = finite_pts[k] - p0
                v2 = v2_raw - float(np.dot(v2_raw, e1)) * e1
                n2 = float(np.linalg.norm(v2))
                if n2 > 1e-6:
                    e2 = v2 / n2
                    return np.stack([e1, e2, np.cross(e1, e2)], axis=1)

    return np.eye(3, dtype=np.float64)


def _eval_sphere_batch_direct(
    c_qc,
    c_rq,
    c_fr,
    c_full,
    occ_coords,
    pair_o,
    u_all,
    t_all,
    nr2_e,
    starts,
    ends,
    nonempty_q,
    sphere_pts,
    sphere_T,
    max_scratch_bytes=_SASA_SCRATCH_BUDGET_BYTES,
):
    """Canonical vectorized direct half-space sphere evaluator bounded by neighbor-pair count.

    Uses the exact rigid-frame identity for orthonormal ``frame`` and unit vectors ``s``:
        ``||(qc + rq * (s @ frame.T)) - nc||^2 >= nr^2``
        ``<=> s . ((nc - qc) @ frame) <= (rq^2 + ||nc - qc||^2 - nr^2) / (2 * rq)``
    Adaptively sub-chunks by neighbor-pair count so transient ``[E_sub, n_pts]`` arrays stay
    within ``max_scratch_bytes`` (<= 32 MiB combined peak scratch). Boundary points within
    ``1e-10`` are disambiguated via exact ``np.sum(dv * dv, axis=-1)`` for bit-exact parity.
    """
    n_nonempty = int(nonempty_q.size)
    n_pts = int(sphere_pts.shape[0])
    if n_nonempty == 0 or n_pts == 0:
        return np.zeros(n_nonempty, dtype=np.float64)

    max_pairs = max(1, int(max_scratch_bytes // max(n_pts * 8, 1)))
    q_occl = np.zeros((n_nonempty, n_pts), dtype=bool)

    pos = 0
    while pos < n_nonempty:
        first_qi = int(nonempty_q[pos])
        first_s0, first_s1 = int(starts[first_qi]), int(ends[first_qi])
        first_cnt = first_s1 - first_s0
        if first_cnt > max_pairs:
            # Single dense query exceeds budget: sub-chunk its neighbor edges directly.
            for e0 in range(first_s0, first_s1, max_pairs):
                e1 = min(e0 + max_pairs, first_s1)
                margin = (u_all[e0:e1] @ sphere_T) - t_all[e0:e1, None]
                sub_occl = np.any(margin > 0.0, axis=0)
                border_mask = np.abs(margin) <= 1e-10
                if bool(np.any(border_mask)):
                    b_pts = np.flatnonzero(np.any(border_mask, axis=0))
                    pts_b = c_qc[first_qi] + c_rq[first_qi] * (
                        sphere_pts[b_pts] @ c_fr[first_qi].T
                    )
                    dv = pts_b[:, None, :] - occ_coords[pair_o[e0:e1]][None, :, :]
                    d2 = np.sum(dv * dv, axis=-1)
                    sub_occl[b_pts] = ~np.all(d2 >= nr2_e[e0:e1][None, :], axis=1)
                q_occl[pos] |= sub_occl
                if bool(np.all(q_occl[pos])):
                    break
            pos += 1
            continue

        batch_end = pos + 1
        total_edges = first_cnt
        while batch_end < n_nonempty:
            nxt_qi = int(nonempty_q[batch_end])
            nxt_cnt = int(ends[nxt_qi] - starts[nxt_qi])
            if total_edges + nxt_cnt > max_pairs:
                break
            total_edges += nxt_cnt
            batch_end += 1

        sub_q = nonempty_q[pos:batch_end]
        e_start = int(starts[int(sub_q[0])])
        e_end = int(ends[int(sub_q[-1])])
        rel_starts = starts[sub_q] - e_start

        c_margin = (u_all[e_start:e_end] @ sphere_T) - t_all[e_start:e_end, None]
        c_occl = c_margin > 0.0
        sub_q_occl = np.logical_or.reduceat(c_occl, rel_starts, axis=0)
        border_edges = np.abs(c_margin) <= 1e-10
        if bool(np.any(border_edges)):
            q_border = np.logical_or.reduceat(border_edges, rel_starts, axis=0)
            for local_row, qi_loc in enumerate(sub_q):
                if bool(np.any(q_border[local_row])):
                    b_pts = np.flatnonzero(q_border[local_row])
                    s0, s1 = int(starts[qi_loc]), int(ends[qi_loc])
                    pts_b = c_qc[qi_loc] + c_rq[qi_loc] * (
                        sphere_pts[b_pts] @ c_fr[qi_loc].T
                    )
                    dv = pts_b[:, None, :] - occ_coords[pair_o[s0:s1]][None, :, :]
                    d2 = np.sum(dv * dv, axis=-1)
                    sub_q_occl[local_row, b_pts] = ~np.all(
                        d2 >= nr2_e[s0:s1][None, :], axis=1
                    )
        q_occl[pos:batch_end] = sub_q_occl
        pos = batch_end

    exposed_c = n_pts - np.count_nonzero(q_occl, axis=1)
    return (exposed_c.astype(np.float64) / float(n_pts)) * c_full[nonempty_q]


def _eval_fine_sphere_patches_batch(
    c_qc,
    c_rq,
    c_fr,
    c_full,
    occ_coords,
    f_o,
    f_u,
    f_t,
    f_dist2,
    f_nr2,
    f_starts,
    f_ends,
    need_fine,
    patches=_SASA_SPHERE_FINE_PATCHES,
    max_scratch_bytes=_SASA_SCRATCH_BUDGET_BYTES,
):
    """Canonical 128-patch bounding-cone fine-sphere SASA evaluator bounded by pair count.

    Uses conservative float32 cone culling (``1e-4`` safety band) followed by exact float64
    half-space tests and exact ``np.sum(dv * dv, axis=-1)`` boundary disambiguation.
    """
    n_need = int(need_fine.size)
    if n_need == 0:
        return np.zeros(0, dtype=np.float64)

    patch_sizes = patches["sizes"]
    patch_pts = patches["patch_pts"]
    patch_pts_T = patches["patch_pts_T"]
    centers_T_f32 = patches["centers_T_f32"]
    radii_f32 = patches["radii_f32"]
    n_patches = int(patch_sizes.size)
    n_fine_pts = float(patches["n_pts"])

    # Cone scratch per edge: p_dots (4*P), p_rad (4*P), 2 bool masks (2*P) -> ~12*P bytes.
    max_cone_edges = max(1, int(max_scratch_bytes // max(n_patches * 12, 1)))
    fine_areas = np.zeros(n_need, dtype=np.float64)

    def _score_patch_nbrs(qi_loc, u_q, t_q, o_q, nr2_q, nbr_idx, p):
        if nbr_idx.size == 0:
            return int(patch_sizes[p])
        pts_p = patch_pts[p]
        pts_T = patch_pts_T[p]
        n_p = int(pts_p.shape[0])
        max_patch_nbrs = max(1, int(max_scratch_bytes // max(n_p * 8, 1)))
        exposed = np.ones(n_p, dtype=bool)
        for n0 in range(0, int(nbr_idx.size), max_patch_nbrs):
            sub_nbr = nbr_idx[n0 : n0 + max_patch_nbrs]
            margin = (u_q[sub_nbr] @ pts_T) - t_q[sub_nbr, None]
            sub_occl = np.any(margin > 0.0, axis=0)
            border_mask = np.abs(margin) <= 1e-10
            if bool(np.any(border_mask)):
                b_pts = np.flatnonzero(np.any(border_mask, axis=0))
                pts_b = c_qc[qi_loc] + c_rq[qi_loc] * (
                    pts_p[b_pts] @ c_fr[qi_loc].T
                )
                dv = pts_b[:, None, :] - occ_coords[o_q[sub_nbr]][None, :, :]
                d2 = np.sum(dv * dv, axis=-1)
                sub_occl[b_pts] = ~np.all(d2 >= nr2_q[sub_nbr][None, :], axis=1)
            exposed &= ~sub_occl
            if not bool(np.any(exposed)):
                return 0
        return int(np.count_nonzero(exposed))

    pos = 0
    while pos < n_need:
        s0_first, s1_first = int(f_starts[pos]), int(f_ends[pos])
        first_cnt = s1_first - s0_first
        if first_cnt > max_cone_edges:
            qi_loc = int(need_fine[pos])
            q_full_occl = np.zeros(n_patches, dtype=bool)
            patch_touch_lists = [[] for _ in range(n_patches)]
            for e0 in range(s0_first, s1_first, max_cone_edges):
                e1 = min(e0 + max_cone_edges, s1_first)
                u_f32 = f_u[e0:e1].astype(np.float32)
                unorm_f32 = np.sqrt(f_dist2[e0:e1]).astype(np.float32)
                t_f32 = f_t[e0:e1].astype(np.float32)[:, None]
                p_dots = u_f32 @ centers_T_f32
                p_rad = unorm_f32[:, None] * radii_f32[None, :]
                q_full_occl |= np.any((p_dots - p_rad) > (t_f32 + 1e-4), axis=0)
                if bool(np.all(q_full_occl)):
                    break
                mt_slice = (p_dots + p_rad) >= (t_f32 - 1e-4)
                for p in np.flatnonzero(~q_full_occl):
                    hits = np.flatnonzero(mt_slice[:, p])
                    if hits.size > 0:
                        patch_touch_lists[p].append(hits + (e0 - s0_first))
            if not bool(np.all(q_full_occl)):
                u_q = f_u[s0_first:s1_first]
                t_q = f_t[s0_first:s1_first]
                o_q = f_o[s0_first:s1_first]
                nr2_q = f_nr2[s0_first:s1_first]
                alive_total = 0
                for p in np.flatnonzero(~q_full_occl):
                    nbr_idx = (
                        np.concatenate(patch_touch_lists[p])
                        if patch_touch_lists[p]
                        else np.empty(0, dtype=np.intp)
                    )
                    alive_total += _score_patch_nbrs(qi_loc, u_q, t_q, o_q, nr2_q, nbr_idx, p)
                fine_areas[pos] = (float(alive_total) / n_fine_pts) * c_full[qi_loc]
            pos += 1
            continue

        batch_end = pos + 1
        total_edges = first_cnt
        while batch_end < n_need:
            nxt_cnt = int(f_ends[batch_end] - f_starts[batch_end])
            if total_edges + nxt_cnt > max_cone_edges:
                break
            total_edges += nxt_cnt
            batch_end += 1

        e_start = s0_first
        e_end = int(f_ends[batch_end - 1])
        rel_starts = f_starts[pos:batch_end] - e_start

        f_u_f32 = f_u[e_start:e_end].astype(np.float32)
        f_unorm_f32 = np.sqrt(f_dist2[e_start:e_end]).astype(np.float32)
        f_t_f32 = f_t[e_start:e_end].astype(np.float32)[:, None]
        p_dots = f_u_f32 @ centers_T_f32
        p_rad = f_unorm_f32[:, None] * radii_f32[None, :]
        edge_full_occl = (p_dots - p_rad) > (f_t_f32 + 1e-4)
        q_full_occl = np.logical_or.reduceat(edge_full_occl, rel_starts, axis=0)
        edge_may_touch = (p_dots + p_rad) >= (f_t_f32 - 1e-4)

        for local_fi in np.flatnonzero(~np.all(q_full_occl, axis=1)):
            fi = pos + int(local_fi)
            qi_loc = int(need_fine[fi])
            s0, s1 = int(f_starts[fi]), int(f_ends[fi])
            rs0, rs1 = s0 - e_start, s1 - e_start
            u_q = f_u[s0:s1]
            t_q = f_t[s0:s1]
            o_q = f_o[s0:s1]
            nr2_q = f_nr2[s0:s1]
            mt_q = edge_may_touch[rs0:rs1]
            alive_total = 0
            for p in np.flatnonzero(~q_full_occl[local_fi]):
                nbr_idx = np.flatnonzero(mt_q[:, p])
                alive_total += _score_patch_nbrs(qi_loc, u_q, t_q, o_q, nr2_q, nbr_idx, p)
            fine_areas[fi] = (float(alive_total) / n_fine_pts) * c_full[qi_loc]

        pos = batch_end

    return fine_areas


def _sphere_area(qc, rq, frame, sphere_pts, nc, nr2, neighbor_order, full_area):
    """Thin single-atom wrapper over the canonical vectorized SASA evaluators."""
    n_pts = int(sphere_pts.shape[0])
    if n_pts == 0:
        return 0.0
    if neighbor_order is None or len(neighbor_order) == 0:
        return float(full_area)

    nc_ord = np.ascontiguousarray(nc[neighbor_order], dtype=np.float64)
    nr2_ord = np.ascontiguousarray(nr2[neighbor_order], dtype=np.float64)
    qc_arr = np.asarray(qc, dtype=np.float64).reshape(1, 3)
    rq_val = float(rq)
    rq_arr = np.asarray([rq_val], dtype=np.float64)
    fr_arr = np.asarray(frame, dtype=np.float64).reshape(1, 3, 3)
    full_arr = np.asarray([float(full_area)], dtype=np.float64)

    d_vec = nc_ord - qc_arr[0]
    dist2 = np.sum(d_vec * d_vec, axis=-1)
    u = d_vec @ fr_arr[0]
    t = (rq_val * rq_val + dist2 - nr2_ord) / (2.0 * rq_val)
    n_nbr = int(nc_ord.shape[0])
    pair_o = np.arange(n_nbr, dtype=np.intp)
    starts = np.array([0], dtype=np.intp)
    ends = np.array([n_nbr], dtype=np.intp)
    q_zero = np.array([0], dtype=np.intp)

    if sphere_pts is _SASA_SPHERE_FINE:
        return float(
            _eval_fine_sphere_patches_batch(
                qc_arr,
                rq_arr,
                fr_arr,
                full_arr,
                nc_ord,
                pair_o,
                u,
                t,
                dist2,
                nr2_ord,
                starts,
                ends,
                q_zero,
            )[0]
        )

    sphere_T = (
        _SASA_SPHERE_COARSE_T
        if sphere_pts is _SASA_SPHERE_COARSE
        else np.ascontiguousarray(sphere_pts.T, dtype=np.float64)
    )
    return float(
        _eval_sphere_batch_direct(
            qc_arr,
            rq_arr,
            fr_arr,
            full_arr,
            nc_ord,
            pair_o,
            u,
            t,
            nr2_ord,
            starts,
            ends,
            q_zero,
            sphere_pts,
            sphere_T,
        )[0]
    )


def _compute_atomic_sasa(
    query_indices,
    coords,
    radii,
    probe_radius=1.1,
    occluder_mask=None,
    frames=None,
    max_scratch_bytes=_SASA_SCRATCH_BUDGET_BYTES,
):
    """Compute rigid-rotation-invariant Shrake-Rupley SASA via vectorized two-stage spheres.

    Each query atom's sphere is oriented in its residue's local ``(N, CA, C)`` frame so
    SASA values are strictly invariant to global rigid rotations and translations. Uses a
    batched 200-point coarse sphere to classify clearly exposed atoms and refines borderline
    or buried atoms (``< 2.0`` A^2 coarse area) on a 128-patch bounding-cone-culled 8192-point
    sphere (~0.010 A^2/point resolution) with exact float64 boundary disambiguation, matching
    the reference Shrake-Rupley calculation bit-for-bit.
    """
    n_query = len(query_indices)
    if n_query == 0:
        return np.zeros(0, dtype=np.float64)

    occ_mask = (radii > 0.0) if occluder_mask is None else (occluder_mask & (radii > 0.0))
    occ_coords = coords[occ_mask]
    occ_radii_p = radii[occ_mask] + probe_radius

    q_idx = np.asarray(query_indices, dtype=np.intp)
    q_coords = coords[q_idx]
    q_r0 = radii[q_idx]
    q_radii_p = q_r0 + probe_radius
    out = np.zeros(n_query, dtype=np.float64)

    valid_q = np.flatnonzero(q_r0 > 0.0)
    if valid_q.size == 0:
        return out

    full_areas = 4.0 * np.pi * (q_radii_p[valid_q] ** 2)
    if len(occ_coords) == 0:
        out[valid_q] = full_areas
        return out

    # Bounding-box pre-filter keeps work proportional to the interface rather than full complex size.
    sub_qc = q_coords[valid_q]
    sub_rq = q_radii_p[valid_q]
    max_reach = float(np.max(sub_rq) + np.max(occ_radii_p)) + 0.1
    bb_min = np.min(sub_qc, axis=0) - max_reach
    bb_max = np.max(sub_qc, axis=0) + max_reach
    in_box = np.all((occ_coords >= bb_min) & (occ_coords <= bb_max), axis=1)
    occ_coords = occ_coords[in_box]
    occ_radii_p = occ_radii_p[in_box]

    if len(occ_coords) == 0:
        out[valid_q] = full_areas
        return out

    if frames is None:
        sub_fr = np.broadcast_to(np.eye(3, dtype=np.float64), (valid_q.size, 3, 3))
    elif isinstance(frames, np.ndarray):
        sub_fr = frames[q_idx[valid_q]]
    else:
        sub_fr = np.asarray([frames[int(q_idx[i])] for i in valid_q], dtype=np.float64)

    occ_r2 = occ_radii_p * occ_radii_p
    o_norm2 = np.sum(occ_coords * occ_coords, axis=-1)
    q_norm2 = np.sum(sub_qc * sub_qc, axis=-1)

    n_valid = valid_q.size
    scratch_budget = max(1024, int(max_scratch_bytes))
    # Cap query chunk so [c_n, len(occ_coords)] distance/reach matrices stay within budget.
    q_chunk = max(
        1,
        min(256, int((scratch_budget // 2) // max(len(occ_coords) * 8, 1))),
    )
    for qs in range(0, n_valid, q_chunk):
        qe = min(qs + q_chunk, n_valid)
        c_qc = sub_qc[qs:qe]
        c_rq = sub_rq[qs:qe]
        c_fr = sub_fr[qs:qe]
        c_full = full_areas[qs:qe]
        c_n = qe - qs

        approx_d2 = q_norm2[qs:qe, None] + o_norm2[None, :] - 2.0 * (c_qc @ occ_coords.T)
        reach = c_rq[:, None] + occ_radii_p[None, :]
        cand_q, cand_o = np.nonzero(approx_d2 < (reach * reach + 1e-4))
        if cand_q.size == 0:
            out[valid_q[qs:qe]] = c_full
            continue

        d_vec = occ_coords[cand_o] - c_qc[cand_q]
        dist2 = np.sum(d_vec * d_vec, axis=-1)
        r_sum = c_rq[cand_q] + occ_radii_p[cand_o]
        ok = (dist2 > 1e-10) & (dist2 < (r_sum * r_sum))
        if not bool(np.any(ok)):
            out[valid_q[qs:qe]] = c_full
            continue

        pair_q = cand_q[ok]
        pair_o = cand_o[ok]
        d_vec = d_vec[ok]
        dist2 = dist2[ok]
        u_all = np.einsum("ei,eij->ej", d_vec, c_fr[pair_q])
        rq_e = c_rq[pair_q]
        nr2_e = occ_r2[pair_o]
        t_all = (rq_e * rq_e + dist2 - nr2_e) / (2.0 * rq_e)

        counts = np.bincount(pair_q, minlength=c_n)
        ends = np.cumsum(counts)
        starts = ends - counts

        # Stage 1: batched coarse 200-point sphere bounded by neighbor-pair scratch ceiling.
        area_c = np.empty(c_n, dtype=np.float64)
        empty_q = np.flatnonzero(counts == 0)
        if empty_q.size > 0:
            area_c[empty_q] = c_full[empty_q]
        nonempty_q = np.flatnonzero(counts > 0)
        area_c[nonempty_q] = _eval_sphere_batch_direct(
            c_qc,
            c_rq,
            c_fr,
            c_full,
            occ_coords,
            pair_o,
            u_all,
            t_all,
            nr2_e,
            starts,
            ends,
            nonempty_q,
            _SASA_SPHERE_COARSE,
            _SASA_SPHERE_COARSE_T,
            max_scratch_bytes=scratch_budget,
        )
        out[valid_q[qs:qe]] = area_c

        # Stage 2: batched 128-patch bounding-cone culling for borderline/buried (< 2.0 A^2).
        need_fine = np.flatnonzero((area_c < 2.0) & (counts > 0))
        if need_fine.size == 0:
            continue

        f_counts = counts[need_fine]
        f_ends = np.cumsum(f_counts)
        f_starts = f_ends - f_counts
        if need_fine.size == c_n and int(f_ends[-1]) == pair_q.size:
            f_u, f_t, f_dist2, f_o, f_nr2 = u_all, t_all, dist2, pair_o, nr2_e
        else:
            f_idx = np.concatenate([np.arange(starts[q], ends[q]) for q in need_fine])
            f_u = u_all[f_idx]
            f_t = t_all[f_idx]
            f_dist2 = dist2[f_idx]
            f_o = pair_o[f_idx]
            f_nr2 = nr2_e[f_idx]

        fine_areas = _eval_fine_sphere_patches_batch(
            c_qc,
            c_rq,
            c_fr,
            c_full,
            occ_coords,
            f_o,
            f_u,
            f_t,
            f_dist2,
            f_nr2,
            f_starts,
            f_ends,
            need_fine,
            max_scratch_bytes=scratch_budget,
        )
        out[valid_q[qs + need_fine]] = fine_areas

    return out


def _vectorized_valid_hbond_mask(
    d_coords,
    h_coords,
    a_coords,
    base_centers,
    has_base,
    *,
    d_ha_max=2.65,
    d_da_max=3.60,
    cos_dha_max=-0.45,
    cos_bah_max=-0.05,
):
    """Vectorized float64 equivalent of ``_is_valid_hbond_geometry`` for candidate pairs."""
    n = d_coords.shape[0]
    if n == 0:
        return np.zeros(0, dtype=bool)
    vec_ha = a_coords - h_coords
    dist_ha = np.linalg.norm(vec_ha, axis=-1)
    dist_da = np.linalg.norm(d_coords - a_coords, axis=-1)
    vec_hd = d_coords - h_coords
    norm_hd = np.linalg.norm(vec_hd, axis=-1)

    ok = (dist_ha < d_ha_max) & (dist_ha >= 1e-6) & (dist_da < d_da_max) & (norm_hd >= 1e-6)
    idx_ok = np.flatnonzero(ok)
    if idx_ok.size == 0:
        return ok

    cos_dha = np.einsum("ij,ij->i", vec_hd[idx_ok], vec_ha[idx_ok]) / (
        norm_hd[idx_ok] * dist_ha[idx_ok]
    )
    pass_dha = cos_dha <= cos_dha_max
    ok[idx_ok[~pass_dha]] = False
    idx_ok = idx_ok[pass_dha]
    if idx_ok.size == 0:
        return ok

    sub_has_base = has_base[idx_ok]
    idx_base = idx_ok[sub_has_base]
    if idx_base.size > 0:
        vec_ab = base_centers[idx_base] - a_coords[idx_base]
        norm_ab = np.linalg.norm(vec_ab, axis=-1)
        valid_ab = norm_ab > 1e-6
        if bool(np.any(valid_ab)):
            idx_chk = idx_base[valid_ab]
            cos_bah = np.einsum("ij,ij->i", vec_ab[valid_ab], -vec_ha[idx_chk]) / (
                norm_ab[valid_ab] * dist_ha[idx_chk]
            )
            ok[idx_chk[cos_bah > cos_bah_max]] = False

    return ok


def _min_dist2_below_threshold(query_coords, partner_coords, r2_thresh):
    """Return boolean mask ``[Q]`` where ``min_j ||q_i - p_j||^2 < r2_thresh``."""
    n_q = query_coords.shape[0]
    if n_q == 0 or partner_coords.shape[0] == 0:
        return np.zeros(n_q, dtype=bool)
    r = math.sqrt(float(r2_thresh)) + 0.1
    bb_min = np.min(query_coords, axis=0) - r
    bb_max = np.max(query_coords, axis=0) + r
    in_box = np.all((partner_coords >= bb_min) & (partner_coords <= bb_max), axis=1)
    p_box = partner_coords[in_box]
    if p_box.shape[0] == 0:
        return np.zeros(n_q, dtype=bool)

    q_norm2 = np.einsum("ij,ij->i", query_coords, query_coords)
    p_norm2 = np.einsum("ij,ij->i", p_box, p_box)
    out = np.zeros(n_q, dtype=bool)
    chunk = 256
    for qs in range(0, n_q, chunk):
        qe = min(qs + chunk, n_q)
        approx_d2 = q_norm2[qs:qe, None] + p_norm2[None, :] - 2.0 * (query_coords[qs:qe] @ p_box.T)
        min_approx = np.min(approx_d2, axis=1)
        definite_in = min_approx < (r2_thresh - 1e-4)
        out[qs:qe] = definite_in
        border = (~definite_in) & (min_approx < (r2_thresh + 1e-4))
        for rel_i in np.flatnonzero(border):
            dv = p_box - query_coords[qs + int(rel_i)]
            out[qs + int(rel_i)] = float(np.min(np.sum(dv * dv, axis=-1))) < r2_thresh
    return out


def _count_buried_unsat_hbonds(
    pose_stack,
    sfxn,
    mask_a,
    mask_b,
    probe_radius=1.1,
    burial_cutoff_bound=0.01,
    burial_cutoff_apo=0.20,
    interface_radius=10.0,
    pose_idx=0,
):
    """Count ddG-style newly buried unsatisfied polar heavy atoms at the interface.

    Models Rosetta's ``<BuriedUnsatHbonds report_all_heavy_atom_unsats="true"
    ignore_surface_res="false" use_ddG_style="true" probe_radius="1.1"
    burial_cutoff_apo="0.2" />`` semantics:

    1. Polar heavy atoms are the exact union of donor heavy atoms (with >=1 attached
       polar H) and acceptor heavy atoms from ``bt.hbbt_params``.
    2. Atomic radii use ``tmol``'s ``lj_radius`` from ``sfxn._param_db.scoring.ljlk``
       (matching Rosetta DAlphaBall LJ radii), and each donor heavy atom's effective
       SASA sums the heavy atom plus its attached polar hydrogens in its residue's
       canonical ``(N, CA, C)`` local frame for rigid-rotation invariance.
    3. A polar heavy atom is counted as a buried unsatisfied interface H-bond if it is
       unsatisfied in the bound complex (participates in zero valid inter-residue
       H-bonds across distinct residues, matching Rosetta's default
       ``exclude_intra_res_protein=true``), buried in the bound complex
       (``sasa_bound < 0.01`` A^2), and solvent-exposed in its separated apo monomer
       (``sasa_apo >= 0.20`` A^2, where apo is ``mask_a`` for target and ``mask_b``
       for binder).
    """
    coords_np = np.asarray(pose_stack.coords[pose_idx].detach().cpu().numpy(), dtype=np.float64)
    block_type_ind = pose_stack.block_type_ind[pose_idx].detach().cpu().numpy()
    block_coord_offset = pose_stack.block_coord_offset[pose_idx].detach().cpu().numpy()
    mask_a_np = mask_a[pose_idx].detach().cpu().numpy()
    mask_b_np = mask_b[pose_idx].detach().cpu().numpy()
    n_blocks = int(block_type_ind.shape[0])

    pbt = getattr(pose_stack, "packed_block_types", None)
    active_block_types = pbt.active_block_types if pbt is not None else None
    topo_cache = {}
    bt_radii_cache = {}

    lj_radii_by_type = {
        param.name: float(param.lj_radius)
        for param in sfxn._param_db.scoring.ljlk.atom_type_parameters
    }
    finite_all = np.all(np.isfinite(coords_np), axis=1)

    coord_chunks = []
    radii_chunks = []
    target_chunks = []
    binder_chunks = []
    frame_list = []
    frame_counts = []
    polar_heavy = []  # (flat_heavy_idx, is_binder, [flat_polar_h_indices])
    all_don_d = []
    all_don_h = []
    all_don_blk = []
    all_acc_a = []
    all_acc_bases = []
    all_acc_blk = []
    flat_cursor = 0

    for blk in range(n_blocks):
        bt_id = int(block_type_ind[blk])
        if bt_id < 0:
            continue
        is_a = bool(mask_a_np[blk])
        is_b = bool(mask_b_np[blk])
        if not (is_a or is_b):
            continue
        bt = _resolve_block_type(
            pose_stack, active_block_types, block_type_ind, blk, pose_idx=pose_idx
        )
        offset = int(block_coord_offset[blk])
        n_at = int(bt.n_atoms)
        res_coords = coords_np[offset : offset + n_at]
        res_finite = finite_all[offset : offset + n_at]

        bt_key = id(bt)
        bt_radii = bt_radii_cache.get(bt_key)
        if bt_radii is None:
            bt_radii = np.asarray(
                [lj_radii_by_type.get(atom.atom_type, 1.70) for atom in bt.atoms],
                dtype=np.float64,
            )
            bt_radii_cache[bt_key] = bt_radii

        res_frame = _compute_residue_local_frame(bt, res_coords)
        don_pairs, acc_info = _get_block_type_hbond_topology(bt, topo_cache)

        if bool(np.all(res_finite)):
            base = flat_cursor
            coord_chunks.append(res_coords)
            radii_chunks.append(bt_radii)
            target_chunks.append(np.full(n_at, is_a, dtype=bool))
            binder_chunks.append(np.full(n_at, is_b, dtype=bool))
            frame_list.append(res_frame)
            frame_counts.append(n_at)
            flat_cursor += n_at

            don_to_hs = {}
            for d_idx, h_idx in don_pairs:
                fd = base + d_idx
                fh = base + h_idx
                all_don_d.append(fd)
                all_don_h.append(fh)
                all_don_blk.append(blk)
                don_to_hs.setdefault(fd, []).append(fh)
            acc_set = set()
            for a_idx, base_inds in acc_info:
                fa = base + a_idx
                all_acc_a.append(fa)
                all_acc_bases.append([base + b_idx for b_idx in base_inds])
                all_acc_blk.append(blk)
                acc_set.add(fa)
        else:
            valid_loc = np.flatnonzero(res_finite)
            if valid_loc.size == 0:
                continue
            n_v = int(valid_loc.size)
            loc_to_flat = {int(loc): flat_cursor + idx for idx, loc in enumerate(valid_loc)}
            coord_chunks.append(res_coords[valid_loc])
            radii_chunks.append(bt_radii[valid_loc])
            target_chunks.append(np.full(n_v, is_a, dtype=bool))
            binder_chunks.append(np.full(n_v, is_b, dtype=bool))
            frame_list.append(res_frame)
            frame_counts.append(n_v)
            flat_cursor += n_v

            don_to_hs = {}
            for d_idx, h_idx in don_pairs:
                fd = loc_to_flat.get(d_idx)
                fh = loc_to_flat.get(h_idx)
                if fd is not None and fh is not None:
                    all_don_d.append(fd)
                    all_don_h.append(fh)
                    all_don_blk.append(blk)
                    don_to_hs.setdefault(fd, []).append(fh)
            acc_set = set()
            for a_idx, base_inds in acc_info:
                fa = loc_to_flat.get(a_idx)
                if fa is not None:
                    fbases = [loc_to_flat[b_idx] for b_idx in base_inds if b_idx in loc_to_flat]
                    all_acc_a.append(fa)
                    all_acc_bases.append(fbases)
                    all_acc_blk.append(blk)
                    acc_set.add(fa)

        for fhvy in sorted(set(don_to_hs.keys()) | acc_set):
            polar_heavy.append((fhvy, is_b, don_to_hs.get(fhvy, [])))

    if flat_cursor == 0 or not polar_heavy:
        return 0

    all_coords_np = np.concatenate(coord_chunks, axis=0)
    target_atom_mask = np.concatenate(target_chunks, axis=0)
    binder_atom_mask = np.concatenate(binder_chunks, axis=0)
    all_radii_np = np.concatenate(radii_chunks, axis=0)

    if not bool(np.any(target_atom_mask)) or not bool(np.any(binder_atom_mask)):
        return 0

    # 1. Identify all satisfied polar heavy atoms in the bound complex (intra- or inter-chain).
    satisfied_heavy = set()
    if all_don_d and all_acc_a:
        don_d_arr = np.asarray(all_don_d, dtype=np.intp)
        don_h_arr = np.asarray(all_don_h, dtype=np.intp)
        don_blk_arr = np.asarray(all_don_blk, dtype=np.int64)
        acc_a_arr = np.asarray(all_acc_a, dtype=np.intp)
        acc_blk_arr = np.asarray(all_acc_blk, dtype=np.int64)

        don_h_coords = all_coords_np[don_h_arr]
        acc_coords = all_coords_np[acc_a_arr]
        acc_base_centers = np.zeros((len(all_acc_a), 3), dtype=np.float64)
        acc_has_base = np.zeros(len(all_acc_a), dtype=bool)
        for j, fbases in enumerate(all_acc_bases):
            if fbases:
                acc_has_base[j] = True
                if len(fbases) == 1:
                    acc_base_centers[j] = all_coords_np[fbases[0]]
                else:
                    acc_base_centers[j] = np.mean(all_coords_np[fbases], axis=0)

        h_norm2 = np.einsum("ij,ij->i", don_h_coords, don_h_coords)
        a_norm2 = np.einsum("ij,ij->i", acc_coords, acc_coords)
        r2_ha = 2.65 * 2.65
        chunk_size = 512
        for start in range(0, len(all_don_d), chunk_size):
            end = min(start + chunk_size, len(all_don_d))
            approx_d2 = (
                h_norm2[start:end, None]
                + a_norm2[None, :]
                - 2.0 * (don_h_coords[start:end] @ acc_coords.T)
            )
            rel_i, j = np.nonzero(approx_d2 < (r2_ha + 1e-4))
            if rel_i.size == 0:
                continue
            i_abs = rel_i + start
            # Rosetta beta_nov16 defaults to exclude_intra_res_protein=true in HBondSet.
            inter_res = don_blk_arr[i_abs] != acc_blk_arr[j]
            if not bool(np.any(inter_res)):
                continue
            i_abs = i_abs[inter_res]
            j = j[inter_res]
            fd_cand = don_d_arr[i_abs]
            fh_cand = don_h_arr[i_abs]
            fa_cand = acc_a_arr[j]
            valid_hb = _vectorized_valid_hbond_mask(
                all_coords_np[fd_cand],
                all_coords_np[fh_cand],
                all_coords_np[fa_cand],
                acc_base_centers[j],
                acc_has_base[j],
                d_ha_max=2.65,
                d_da_max=3.60,
                cos_dha_max=-0.45,
                cos_bah_max=-0.05,
            )
            if bool(np.any(valid_hb)):
                satisfied_heavy.update(fd_cand[valid_hb].tolist())
                satisfied_heavy.update(fa_cand[valid_hb].tolist())

    # 2. Restrict burial checks to unsatisfied polar heavy atoms near the partner chain.
    target_coords = all_coords_np[target_atom_mask]
    binder_coords = all_coords_np[binder_atom_mask]
    iface_r2 = float(interface_radius) ** 2

    unsat_target_items = []
    unsat_binder_items = []
    for item in polar_heavy:
        if item[0] in satisfied_heavy:
            continue
        if item[1]:
            unsat_binder_items.append(item)
        else:
            unsat_target_items.append(item)

    unsat_candidates = []
    bound_query_set = set()
    for items, partner_coords in (
        (unsat_target_items, binder_coords),
        (unsat_binder_items, target_coords),
    ):
        if not items:
            continue
        q_idx_arr = np.asarray([it[0] for it in items], dtype=np.intp)
        near_mask = _min_dist2_below_threshold(
            all_coords_np[q_idx_arr], partner_coords, iface_r2
        )
        for k in np.flatnonzero(near_mask):
            fhvy, is_binder, fhs = items[int(k)]
            unsat_candidates.append((fhvy, is_binder, fhs))
            bound_query_set.add(fhvy)
            for fh in fhs:
                bound_query_set.add(fh)

    if not unsat_candidates:
        return 0

    all_frames_arr = np.repeat(
        np.asarray(frame_list, dtype=np.float64),
        np.asarray(frame_counts, dtype=np.intp),
        axis=0,
    )

    # 3. Compute bound SASA for unsatisfied interface polar atoms (heavy + attached polar H).
    bound_query = sorted(bound_query_set)
    sasa_bound_arr = _compute_atomic_sasa(
        bound_query,
        all_coords_np,
        all_radii_np,
        probe_radius=probe_radius,
        occluder_mask=None,
        frames=all_frames_arr,
    )
    sasa_bound_map = dict(zip(bound_query, sasa_bound_arr))

    buried_in_bound = []
    apo_target_query_set = set()
    apo_binder_query_set = set()
    for fhvy, is_binder, fhs in unsat_candidates:
        s_bound = float(sasa_bound_map[fhvy]) + sum(float(sasa_bound_map[fh]) for fh in fhs)
        if s_bound < burial_cutoff_bound:
            buried_in_bound.append((fhvy, is_binder, fhs))
            target_set = apo_binder_query_set if is_binder else apo_target_query_set
            target_set.add(fhvy)
            for fh in fhs:
                target_set.add(fh)

    if not buried_in_bound:
        return 0

    # 4. Compute apo monomer SASA only for atoms buried and unsatisfied in the bound complex.
    sasa_apo_map = {}
    if apo_target_query_set:
        q_target = sorted(apo_target_query_set)
        s_target = _compute_atomic_sasa(
            q_target,
            all_coords_np,
            all_radii_np,
            probe_radius=probe_radius,
            occluder_mask=target_atom_mask,
            frames=all_frames_arr,
        )
        for fi, val in zip(q_target, s_target):
            sasa_apo_map[fi] = float(val)
    if apo_binder_query_set:
        q_binder = sorted(apo_binder_query_set)
        s_binder = _compute_atomic_sasa(
            q_binder,
            all_coords_np,
            all_radii_np,
            probe_radius=probe_radius,
            occluder_mask=binder_atom_mask,
            frames=all_frames_arr,
        )
        for fi, val in zip(q_binder, s_binder):
            sasa_apo_map[fi] = float(val)

    unsat_count = 0
    for fhvy, _is_binder, fhs in buried_in_bound:
        s_apo = float(sasa_apo_map[fhvy]) + sum(float(sasa_apo_map[fh]) for fh in fhs)
        if s_apo >= burial_cutoff_apo:
            unsat_count += 1

    return int(unsat_count)


def _find_interchain_covalent_links(pose_stack, mask_a, mask_b, pose_idx=0):
    """Return sorted list of ``(blk_a, blk_b)`` covalent connections crossing ``mask_a <-> mask_b``."""
    inter_conns = getattr(pose_stack, "inter_residue_connections", None)
    if inter_conns is None:
        return []
    partners = inter_conns[pose_idx, :, :, 0].detach().cpu().numpy()
    ma_np = mask_a[pose_idx].detach().cpu().numpy()
    mb_np = mask_b[pose_idx].detach().cpu().numpy()
    n_blocks = int(partners.shape[0])
    links = set()
    for blk in range(n_blocks):
        if not ma_np[blk]:
            continue
        for partner in partners[blk]:
            p_idx = int(partner)
            if 0 <= p_idx < n_blocks and mb_np[p_idx]:
                links.add((blk, p_idx))
    return sorted(links)


def _interface_residue_masks(pair_total, mask_a, mask_b, threshold=0.05, pose_idx=0):
    """Return ``(if_a, if_b)`` boolean masks over ``mask_a``/``mask_b`` residues with cross-energy > threshold."""
    pair0 = pair_total[pose_idx]
    a_mask = mask_a[pose_idx]
    b_mask = mask_b[pose_idx]
    cross_ab = pair0[a_mask][:, b_mask].abs() + pair0[b_mask][:, a_mask].abs().T
    return cross_ab.sum(dim=1) > threshold, cross_ab.sum(dim=0) > threshold


def _compute_monomer_separated_dg(
    pdb_file,
    binder_chain,
    sfxn,
    e_bound,
    pair_total,
    mask_a,
    mask_b,
    pack_separated=True,
    seed=0,
    torch_device=None,
):
    """Score unbound target and binder monomers separately when an interchain covalent link exists.

    Translating a covalently linked partner by 500 A stretches the interchain bond (e.g.
    an interchain disulfide) and explodes ``e_sep`` to millions of REU. Building target-only
    and binder-only ``AtomArray`` slices drops inter-chain bonds cleanly so each monomer is
    scored as a finite unbound chain. Returns ``(interface_dG, e_sep)`` or ``(None, None)``
    if monomer scoring fails.
    """
    try:
        from tmol.io._pose_stack_from_biotite import pose_stack_from_atom_array
        from tmol.io._structure_io import atom_array_from_file

        dev = torch_device if torch_device is not None else sfxn.device
        arr = atom_array_from_file(str(pdb_file))
        is_binder = arr.chain_id == str(binder_chain)
        if not bool(np.any(is_binder)) or not bool(np.any(~is_binder)):
            raise RuntimeError(
                f"Cannot split monomer chains for binder_chain={binder_chain!r}"
            )

        ps_target = pose_stack_from_atom_array(
            arr[~is_binder].copy(), dev, no_optH=True, packer_seed=int(seed)
        )
        ps_binder = pose_stack_from_atom_array(
            arr[is_binder].copy(), dev, no_optH=True, packer_seed=int(seed)
        )

        if pack_separated:
            if_a, if_b = _interface_residue_masks(pair_total, mask_a, mask_b)
            if ps_target.max_n_blocks == int(if_a.shape[0]) and bool(if_a.any()):
                ps_target = _repack_pose(
                    ps_target, sfxn, pack_mask=if_a.unsqueeze(0), seed=int(seed)
                )
            if ps_binder.max_n_blocks == int(if_b.shape[0]) and bool(if_b.any()):
                ps_binder = _repack_pose(
                    ps_binder, sfxn, pack_mask=if_b.unsqueeze(0), seed=int(seed)
                )

        e_target = float(_score_pose_stack_total_energies(ps_target, sfxn)[0].item())
        e_binder = float(_score_pose_stack_total_energies(ps_binder, sfxn)[0].item())
        e_sep = float(e_target + e_binder)
        interface_dG = float(e_bound - e_sep)
        if not (
            math.isfinite(e_target)
            and math.isfinite(e_binder)
            and math.isfinite(e_sep)
            and math.isfinite(interface_dG)
        ):
            raise RuntimeError(
                f"Non-finite monomer energies: e_target={e_target}, e_binder={e_binder}"
            )
        return interface_dG, e_sep
    except Exception as exc:
        print(
            f"[tmol-Score] WARN: Separated monomer scoring failed for interchain covalent "
            f"complex ({exc}); emitting interface_dG=None.",
            file=sys.stderr,
        )
        return None, None


def _repack_pose(pose_stack, sfxn, pack_mask=None, seed=0):
    """Repack side chains (optionally restricted to ``pack_mask``) with Dunbrack rotamers."""
    palette = tmol.PackerPalette()
    task = tmol.PackerTask(pose_stack, palette)
    task.restrict_to_repacking()
    task.add_conformer_sampler(
        create_dunbrack_sampler_from_database(sfxn._param_db, pose_stack.device)
    )
    task.add_conformer_sampler(FixedAAChiSampler())
    task.add_conformer_sampler(IncludeCurrentSampler())
    _add_conjugated_group_sampler(task, pose_stack)
    if pack_mask is not None:
        task.disable_packing_by_block_mask(~pack_mask)
    return tmol.pack_rotamers(pose_stack, sfxn, task, verbose=False, seed=seed)


def _score_pose_stack_total_energies(pose_stack, sfxn):
    """Return ``[n_poses]`` weighted total energies for ``pose_stack``.

    On CPU (including Apple Silicon with MPS offload), ``render_block_pair_scoring_module``
    evaluates all standard beta2016 terms directly on host in ~3-15 ms instead of paying
    ~40 ms of one-shot ``to_mps()`` transfer/setup overhead inside
    ``render_whole_pose_scoring_module``. On CUDA, ``render_whole_pose_scoring_module``
    already executes on GPU without transfer overhead.
    """
    if pose_stack.device.type == "cpu" and float(sfxn.get_weight(tmol.ScoreType.constraint)) == 0.0:
        bpm = sfxn.render_block_pair_scoring_module(pose_stack)
        return bpm(pose_stack.coords, sum_terms=True, apply_weights=True).sum(dim=(-2, -1))
    return sfxn.render_whole_pose_scoring_module(pose_stack)(pose_stack.coords)


def _compute_separated_dg(
    pose_stack,
    sfxn,
    e_bound,
    pair_total,
    mask_a,
    mask_b,
    pack_separated=True,
    seed=0,
):
    """Compute E_bound - E_separated (optionally repacking former interface residues)."""
    sep_pose = pose_stack.clone()
    coord_mask_b = res_mask_to_coord_mask(sep_pose, mask_b)
    shifted_coords = sep_pose.coords.clone()
    shifted_coords[:, coord_mask_b[0], 0] += 500.0
    sep_pose.coords = shifted_coords

    if pack_separated:
        if_a, if_b = _interface_residue_masks(pair_total, mask_a, mask_b)
        if_mask = torch.zeros_like(mask_a)
        if_mask[0, mask_a[0]] = if_a
        if_mask[0, mask_b[0]] = if_b
        if bool(if_mask.any()):
            sep_pose = _repack_pose(sep_pose, sfxn, pack_mask=if_mask, seed=seed)

    e_sep = float(_score_pose_stack_total_energies(sep_pose, sfxn).sum().item())
    return float(e_bound - e_sep), e_sep


def _compute_separated_dg_batch(
    pose_stack,
    sfxn,
    e_bound_list,
    pair_total,
    mask_a,
    mask_b,
    pack_separated=True,
    seed=0,
):
    """Batched ``E_bound - E_separated`` across a multi-pose ``PoseStack``."""
    n_poses = int(pose_stack.n_poses)
    sep_pose = pose_stack.clone()
    coord_mask_b = res_mask_to_coord_mask(sep_pose, mask_b)
    shifted_coords = sep_pose.coords.clone()
    shifted_coords[coord_mask_b, 0] += 500.0
    sep_pose.coords = shifted_coords

    if pack_separated:
        if_mask = torch.zeros_like(mask_a)
        for i in range(n_poses):
            if_a, if_b = _interface_residue_masks(pair_total, mask_a, mask_b, pose_idx=i)
            if_mask[i, mask_a[i]] = if_a
            if_mask[i, mask_b[i]] = if_b
        if bool(if_mask.any()):
            sep_pose = _repack_pose(sep_pose, sfxn, pack_mask=if_mask, seed=seed)

    e_sep_vec = _score_pose_stack_total_energies(sep_pose, sfxn)
    e_sep_list = [float(v) for v in e_sep_vec.tolist()]
    dg_list = [float(eb - es) for eb, es in zip(e_bound_list, e_sep_list)]
    return dg_list, e_sep_list


def _fast_relax_supports_release_between_stages():
    """Return True if installed ``tmol.fast_relax`` accepts ``release_between_stages``."""
    global _FAST_RELAX_SUPPORTS_RELEASE_BETWEEN_STAGES
    if _FAST_RELAX_SUPPORTS_RELEASE_BETWEEN_STAGES is None:
        try:
            sig = inspect.signature(tmol.fast_relax)
            _FAST_RELAX_SUPPORTS_RELEASE_BETWEEN_STAGES = (
                "release_between_stages" in sig.parameters
            )
        except Exception:
            _FAST_RELAX_SUPPORTS_RELEASE_BETWEEN_STAGES = False
    return bool(_FAST_RELAX_SUPPORTS_RELEASE_BETWEEN_STAGES)


def _resolve_release_between_stages(pose_stack, torch_device):
    """Decide whether ``tmol.fast_relax`` drops scorer/CUDA-graph state between stages.

    Defaults to ``True`` (tmol stock default), which measured 4.5-6.7% faster on
    RTX PRO 6000 Blackwell than retaining state across stages; still honors
    explicit ``FREEBINDCRAFT_TMOL_RELEASE_BETWEEN_STAGES=0/1`` for experiments.
    """
    raw = os.environ.get("FREEBINDCRAFT_TMOL_RELEASE_BETWEEN_STAGES", "auto").strip().lower()
    if raw in ("0", "false", "no", "off"):
        return False
    return True


def _round_coords_array_pdb_3dec(coords_np):
    """Round a coordinate array to exact PDB ``%8.3f`` 3-decimal float32 precision."""
    arr = np.asarray(coords_np, dtype=np.float64)
    out = arr.astype(np.float32, copy=True)
    finite = np.isfinite(arr)
    if np.any(finite):
        vals = arr[finite]
        out[finite] = np.fromiter(
            (float(f"{float(v):8.3f}") for v in vals),
            dtype=np.float32,
            count=int(vals.size),
        )
    return out


def _round_coords_pdb_3dec(coords):
    """Round PoseStack coordinates to exact PDB ``%8.3f`` 3-decimal float32 precision."""
    c_np = coords.detach().cpu().numpy()
    rounded = _round_coords_array_pdb_3dec(c_np)
    return torch.from_numpy(rounded).to(device=coords.device, dtype=coords.dtype)


def _extract_ca_coord_indices(pose_stack, pose_idx=0):
    """Return ordered flat coordinate indices of all standard CA atoms in ``pose_idx``."""
    bti = pose_stack.block_type_ind[pose_idx].detach().cpu().numpy()
    bco = pose_stack.block_coord_offset[pose_idx].detach().cpu().numpy()
    pbt = getattr(pose_stack, "packed_block_types", None)
    active_bts = pbt.active_block_types if pbt is not None else None
    ca_indices = []
    for blk in range(int(bti.shape[0])):
        bt_id = int(bti[blk])
        if bt_id < 0:
            continue
        bt = active_bts[bt_id] if active_bts is not None else pose_stack.block_type(pose_idx, blk)
        atom_to_idx = getattr(bt, "atom_to_idx", None)
        if atom_to_idx is not None:
            ca_loc = atom_to_idx.get("CA")
        else:
            ca_loc = next((i for i, a in enumerate(bt.atoms) if a.name == "CA"), None)
        if ca_loc is not None:
            ca_indices.append(int(bco[blk]) + int(ca_loc))
    return np.asarray(ca_indices, dtype=np.intp)


def _kabsch_align_pose_coords(ref_coords_np, mov_coords_np, ref_ca_idx, mov_ca_idx):
    """Rigidly Kabsch-align ``mov_coords_np`` onto ``ref_coords_np`` over matched CA atoms."""
    n_ca = min(int(ref_ca_idx.size), int(mov_ca_idx.size))
    if n_ca < 3:
        return mov_coords_np.copy()
    ref_ca = np.asarray(ref_coords_np[ref_ca_idx[:n_ca]], dtype=np.float64)
    mov_ca = np.asarray(mov_coords_np[mov_ca_idx[:n_ca]], dtype=np.float64)
    valid = np.all(np.isfinite(ref_ca), axis=1) & np.all(np.isfinite(mov_ca), axis=1)
    if int(np.count_nonzero(valid)) < 3:
        return mov_coords_np.copy()
    fixed = ref_ca[valid]
    moving = mov_ca[valid]
    c_fixed = np.mean(fixed, axis=0)
    c_moving = np.mean(moving, axis=0)
    p = moving - c_moving
    q = fixed - c_fixed
    cov = p.T @ q
    u_mat, _s, vt_mat = np.linalg.svd(cov)
    rot_t = u_mat @ vt_mat
    if np.linalg.det(rot_t) < 0.0:
        vt_adj = vt_mat.copy()
        vt_adj[-1, :] *= -1.0
        rot_t = u_mat @ vt_adj
    tran = c_fixed - (c_moving @ rot_t)
    # Match Bio.PDB.Superimposer (rotran cast to float32 before applying to atom coords).
    rot_f32 = rot_t.astype(np.float32)
    tran_f32 = tran.astype(np.float32)
    aligned = mov_coords_np.astype(np.float32, copy=True)
    finite_rows = np.all(np.isfinite(aligned), axis=1)
    aligned[finite_rows] = (aligned[finite_rows] @ rot_f32) + tran_f32
    return aligned


def _align_and_round_pose_stack(
    relaxed_pose,
    ref_pose_stack=None,
    *,
    align_to_input=False,
    round_pdb_coords=True,
):
    """Optionally apply exact PDB ``%8.3f`` rounding and Bio.PDB-precision CA Kabsch alignment."""
    if not align_to_input and not round_pdb_coords:
        return relaxed_pose

    coords_np = relaxed_pose.coords.detach().cpu().numpy()
    if round_pdb_coords:
        coords_np = _round_coords_array_pdb_3dec(coords_np)

    if align_to_input and ref_pose_stack is not None:
        n_poses = int(relaxed_pose.n_poses)
        ref_all = ref_pose_stack.coords.detach().cpu().numpy()
        aligned_poses = np.empty_like(coords_np, dtype=np.float32)
        for i in range(n_poses):
            ref_ca_idx = _extract_ca_coord_indices(ref_pose_stack, pose_idx=i)
            mov_ca_idx = _extract_ca_coord_indices(relaxed_pose, pose_idx=i)
            aligned_poses[i] = _kabsch_align_pose_coords(
                ref_all[i], coords_np[i], ref_ca_idx, mov_ca_idx
            )
        if round_pdb_coords:
            coords_np = _round_coords_array_pdb_3dec(aligned_poses)
        else:
            coords_np = aligned_poses.astype(np.float32)

    out_pose = relaxed_pose.clone()
    out_pose.coords = torch.from_numpy(coords_np).to(
        device=relaxed_pose.coords.device, dtype=relaxed_pose.coords.dtype
    )
    return out_pose


def _run_fast_relax_stack(
    pose_stack,
    sfxn,
    num_repeats=1,
    constrain_coords=True,
    constraint_weight=1.0,
    verbose=False,
):
    """Run tmol FastRelax on a single- or multi-pose PoseStack and validate finite energies."""
    t0 = time.perf_counter()
    orig_fa_ljrep = float(sfxn.get_weight(tmol.ScoreType.fa_ljrep))
    orig_constraint = float(sfxn.get_weight(tmol.ScoreType.constraint))
    minimizer = None

    try:
        if constrain_coords:
            pose_stack = create_mainchain_coordinate_constraints(pose_stack)
            sfxn.set_weight(tmol.ScoreType.constraint, float(constraint_weight))

        initial_energies = [
            float(v)
            for v in sfxn.render_whole_pose_scoring_module(pose_stack)(pose_stack.coords).tolist()
        ]
        if not initial_energies or not all(math.isfinite(e) for e in initial_energies):
            raise RuntimeError(f"Non-finite initial tmol energy: {initial_energies}")

        move_map = tmol.MoveMap.from_pose_stack(pose_stack)
        move_map.move_all_mc = True
        move_map.move_all_sc = True
        move_map.move_all_jumps = False
        move_map.move_all_root_jumps = False
        minimizer = tmol.KinematicRelaxMinimizer(move_map=move_map)

        fr_kwargs = {
            "minimizer": minimizer,
            "num_repeats": int(num_repeats),
            "ramp_constraints": bool(constrain_coords),
            "verbose": bool(verbose),
        }
        if _fast_relax_supports_release_between_stages():
            fr_kwargs["release_between_stages"] = _resolve_release_between_stages(
                pose_stack, getattr(pose_stack, "device", None)
            )

        relaxed_pose = tmol.fast_relax(
            pose_stack,
            sfxn,
            **fr_kwargs,
        )
    finally:
        # Always release any retained scorer/CUDA-graph/L-BFGS state immediately after
        # FastRelax returns so VRAM never accumulates across requests.
        if minimizer is not None:
            release_hook = getattr(minimizer, "release_retained_state", None)
            if callable(release_hook):
                try:
                    release_hook()
                except Exception:
                    pass
        # tmol.fast_relax ramps fa_ljrep down to 0.022 and modifies constraint on the
        # process-wide memoized ScoreFunction without its own try/finally.
        sfxn.set_weight(tmol.ScoreType.fa_ljrep, orig_fa_ljrep)
        sfxn.set_weight(tmol.ScoreType.constraint, orig_constraint)

    final_energies = [
        float(v)
        for v in sfxn.render_whole_pose_scoring_module(relaxed_pose)(relaxed_pose.coords).tolist()
    ]
    if not final_energies or not all(math.isfinite(e) for e in final_energies):
        raise RuntimeError(f"Non-finite final tmol energy after relax: {final_energies}")

    elapsed = time.perf_counter() - t0
    return relaxed_pose, initial_energies, final_energies, elapsed


def run_tmol_relax(
    input_pdb,
    output_pdb,
    num_repeats=1,
    constrain_coords=True,
    constraint_weight=1.0,
    device=None,
    verbose=False,
    mps_offload=None,
):
    """Relax ``input_pdb`` via tmol FastRelax (KinematicRelaxMinimizer) and save ``output_pdb``."""
    with _mps_offload_override(mps_offload):
        t0 = time.perf_counter()
        torch_device = select_tmol_device(device)
        pose_stack = tmol.pose_stack_from_file(str(input_pdb), torch_device)
        sfxn = _get_clean_beta2016_score_function(torch_device)

        relaxed_pose, initial_energies, final_energies, _ = _run_fast_relax_stack(
            pose_stack,
            sfxn,
            num_repeats=num_repeats,
            constrain_coords=constrain_coords,
            constraint_weight=constraint_weight,
            verbose=verbose,
        )

        tmol.file_from_pose_stack(relaxed_pose, str(output_pdb), format="pdb")
        elapsed = time.perf_counter() - t0
        return {
            "device": torch_device.type,
            "mps_offload": torch_device.type == "cpu" and mps_offload_active(),
            "minimizer_type": "kinematic",
            "num_repeats": int(num_repeats),
            "initial_energy": initial_energies[0],
            "final_energy": final_energies[0],
            "relax_seconds": elapsed,
        }


_CUDA_DEVICE_VRAM_GIB_CACHE = {}


def _query_cuda_device_vram_gib(torch_device):
    """Return process-cached total CUDA VRAM in GiB for ``torch_device``, or None if unavailable."""
    if torch_device is None or torch_device.type != "cuda":
        return None
    dev_idx = torch_device.index
    if dev_idx is None:
        try:
            dev_idx = int(torch.cuda.current_device())
        except Exception:
            dev_idx = 0
    if dev_idx in _CUDA_DEVICE_VRAM_GIB_CACHE:
        return _CUDA_DEVICE_VRAM_GIB_CACHE[dev_idx]
    try:
        props = torch.cuda.get_device_properties(torch_device)
        total_bytes = getattr(props, "total_memory", 0)
        if total_bytes and total_bytes > 0:
            val = float(total_bytes) / (1024.0 ** 3)
            _CUDA_DEVICE_VRAM_GIB_CACHE[dev_idx] = val
            return val
    except Exception:
        return None
    return None


def _resolve_relax_batch_size(torch_device=None, max_batch_size=None):
    """Resolve PoseStack chunk size for ``run_tmol_relax_batch``.

    Precedence:
    1. Explicit ``max_batch_size`` argument.
    2. ``FREEBINDCRAFT_TMOL_RELAX_BATCH_SIZE`` environment variable.
    3. Default ``4`` on Apple Silicon unified memory or CUDA GPUs with ``>= 40 GiB``
       VRAM; ``2`` on CUDA GPUs with ``< 40 GiB`` VRAM or unknown VRAM/platform.
    """
    if max_batch_size is not None:
        val = int(max_batch_size)
        if val < 1:
            raise ValueError(f"max_batch_size must be >= 1, got {max_batch_size!r}")
        return val

    raw_env = os.environ.get("FREEBINDCRAFT_TMOL_RELAX_BATCH_SIZE", "").strip()
    if raw_env:
        try:
            val = int(raw_env)
        except ValueError as exc:
            raise ValueError(
                f"Invalid FREEBINDCRAFT_TMOL_RELAX_BATCH_SIZE={raw_env!r}; expected positive integer"
            ) from exc
        if val < 1:
            raise ValueError(
                f"FREEBINDCRAFT_TMOL_RELAX_BATCH_SIZE must be >= 1, got {raw_env!r}"
            )
        return val

    if torch_device is not None and torch_device.type == "cuda":
        vram_gib = _query_cuda_device_vram_gib(torch_device)
        if vram_gib is not None and vram_gib >= CUDA_XLARGE_VRAM_THRESHOLD_GIB:
            return DEFAULT_RELAX_BATCH_CHUNK_SIZE_XLARGE_CUDA
        if vram_gib is not None and vram_gib >= CUDA_LARGE_VRAM_THRESHOLD_GIB:
            return DEFAULT_RELAX_BATCH_CHUNK_SIZE_LARGE
        return DEFAULT_RELAX_BATCH_CHUNK_SIZE_SMALL_CUDA

    if sys.platform == "darwin" and platform.machine().lower() in ("arm64", "aarch64"):
        return DEFAULT_RELAX_BATCH_CHUNK_SIZE_LARGE

    return DEFAULT_RELAX_BATCH_CHUNK_SIZE_SMALL_CUDA


def run_tmol_relax_batch(
    input_pdbs,
    output_pdbs,
    num_repeats=1,
    constrain_coords=True,
    constraint_weight=1.0,
    device=None,
    verbose=False,
    mps_offload=None,
    max_batch_size=None,
):
    """Relax a batch of PDBs in bounded-size vectorized tmol PoseStack chunks."""
    if len(input_pdbs) != len(output_pdbs):
        raise ValueError(
            f"Mismatched batch lengths: {len(input_pdbs)} inputs vs {len(output_pdbs)} outputs"
        )
    if not input_pdbs:
        raise ValueError("input_pdbs must not be empty")
    if max_batch_size is not None and int(max_batch_size) < 1:
        raise ValueError(f"max_batch_size must be >= 1, got {max_batch_size!r}")
    if len(input_pdbs) == 1:
        # Validate env override even on single-pose batches for consistent error handling.
        _resolve_relax_batch_size(None, max_batch_size=max_batch_size)
        res = run_tmol_relax(
            input_pdbs[0],
            output_pdbs[0],
            num_repeats=num_repeats,
            constrain_coords=constrain_coords,
            constraint_weight=constraint_weight,
            device=device,
            verbose=verbose,
            mps_offload=mps_offload,
        )
        return {
            "device": res["device"],
            "mps_offload": res["mps_offload"],
            "minimizer_type": res["minimizer_type"],
            "num_repeats": res["num_repeats"],
            "n_poses": 1,
            "initial_energies": [res["initial_energy"]],
            "final_energies": [res["final_energy"]],
            "relax_seconds": res["relax_seconds"],
        }

    with _mps_offload_override(mps_offload):
        t0 = time.perf_counter()
        torch_device = select_tmol_device(device)
        chunk_limit = _resolve_relax_batch_size(torch_device, max_batch_size=max_batch_size)
        sfxn = _get_clean_beta2016_score_function(torch_device)
        mps_flag = torch_device.type == "cpu" and mps_offload_active()
        initial_energies = []
        final_energies = []

        for chunk_start in range(0, len(input_pdbs), chunk_limit):
            chunk_in = list(input_pdbs[chunk_start : chunk_start + chunk_limit])
            chunk_out = list(output_pdbs[chunk_start : chunk_start + chunk_limit])
            if len(chunk_in) == 1:
                pose_stack = tmol.pose_stack_from_file(str(chunk_in[0]), torch_device)
                relaxed_pose, init_e, final_e, _ = _run_fast_relax_stack(
                    pose_stack,
                    sfxn,
                    num_repeats=num_repeats,
                    constrain_coords=constrain_coords,
                    constraint_weight=constraint_weight,
                    verbose=verbose,
                )
                tmol.file_from_pose_stack(relaxed_pose, str(chunk_out[0]), format="pdb")
                initial_energies.extend(init_e)
                final_energies.extend(final_e)
                del pose_stack, relaxed_pose
            else:
                single_poses = [tmol.pose_stack_from_file(str(p), torch_device) for p in chunk_in]
                batch_pose = PoseStackBuilder.from_poses(single_poses, torch_device)
                relaxed_batch, init_e, final_e, _ = _run_fast_relax_stack(
                    batch_pose,
                    sfxn,
                    num_repeats=num_repeats,
                    constrain_coords=constrain_coords,
                    constraint_weight=constraint_weight,
                    verbose=verbose,
                )
                for idx, out_pdb in enumerate(chunk_out):
                    tmol.file_from_pose_stack(relaxed_batch.split(idx), str(out_pdb), format="pdb")
                initial_energies.extend(init_e)
                final_energies.extend(final_e)
                del single_poses, batch_pose, relaxed_batch

            if chunk_start + chunk_limit < len(input_pdbs):
                _maybe_release_device_cache(device=torch_device)

        elapsed = time.perf_counter() - t0
        return {
            "device": torch_device.type,
            "mps_offload": mps_flag,
            "minimizer_type": "kinematic",
            "num_repeats": int(num_repeats),
            "n_poses": len(input_pdbs),
            "initial_energies": initial_energies,
            "final_energies": final_energies,
            "relax_seconds": elapsed,
        }


def _score_pose_stack_single(
    pose_stack,
    sfxn,
    *,
    pdb_file=None,
    binder_chain="B",
    target_chain="A",
    pack_separated=True,
    hbond_energy_cutoff=-0.1,
    seed=0,
    torch_device=None,
    mps_flag=None,
    t0=None,
):
    """Score an already-built single-pose ``PoseStack`` with exact ``run_tmol_score`` semantics."""
    t_start = time.perf_counter() if t0 is None else t0
    dev = torch_device if torch_device is not None else pose_stack.device
    if mps_flag is None:
        mps_flag = dev.type == "cpu" and mps_offload_active()

    bpm = sfxn.render_block_pair_scoring_module(pose_stack)
    pair_terms = bpm(pose_stack.coords, sum_terms=False, apply_weights=True)
    pair_total = pair_terms.sum(dim=0)
    e_bound = float(pair_total.sum().item())
    if not math.isfinite(e_bound):
        raise RuntimeError(f"Non-finite tmol complex score: {e_bound}")

    mask_a, mask_b = _resolve_chain_masks(
        pose_stack, binder_chain=binder_chain, target_chain=target_chain
    )
    per_res = per_residue_block_pair_energies(pair_total)
    binder_score = float(per_res[mask_b].sum().item())
    if not math.isfinite(binder_score):
        raise RuntimeError(f"Non-finite tmol binder_score: {binder_score}")

    interchain_links = _find_interchain_covalent_links(pose_stack, mask_a, mask_b)
    if interchain_links:
        print(
            f"[tmol-Score] WARN: Interchain covalent bond (e.g. disulfide) crosses "
            f"binder-target interface ({interchain_links}); scoring unbound chains "
            "separately instead of 500 A rigid translation.",
            file=sys.stderr,
        )
        interface_dG, e_sep = _compute_monomer_separated_dg(
            pdb_file,
            binder_chain,
            sfxn,
            e_bound,
            pair_total,
            mask_a,
            mask_b,
            pack_separated=bool(pack_separated),
            seed=int(seed),
            torch_device=dev,
        )
    else:
        interface_dG, e_sep = _compute_separated_dg(
            pose_stack,
            sfxn,
            e_bound,
            pair_total,
            mask_a,
            mask_b,
            pack_separated=bool(pack_separated),
            seed=int(seed),
        )
        if not math.isfinite(e_sep):
            raise RuntimeError(f"Non-finite tmol separated_energy: {e_sep}")
        if not math.isfinite(interface_dG):
            raise RuntimeError(f"Non-finite tmol interface_dG: {interface_dG}")

    interface_hbonds = _count_interface_hbonds(
        pose_stack,
        sfxn,
        pair_terms,
        mask_a,
        mask_b,
        cutoff=float(hbond_energy_cutoff),
    )
    interface_delta_unsat_hbonds = _count_buried_unsat_hbonds(
        pose_stack,
        sfxn,
        mask_a,
        mask_b,
    )

    elapsed = time.perf_counter() - t_start
    return {
        "device": dev.type,
        "mps_offload": mps_flag,
        "bound_energy": e_bound,
        "separated_energy": e_sep,
        "binder_score": binder_score,
        "interface_dG": interface_dG,
        "interface_interface_hbonds": interface_hbonds,
        "interface_delta_unsat_hbonds": int(interface_delta_unsat_hbonds),
        "interchain_covalent_links": len(interchain_links),
        "score_seconds": elapsed,
    }


def _score_pose_stack_batch_chunk(
    batch_pose,
    single_poses,
    chunk_pdbs,
    sfxn,
    *,
    binder_chain="B",
    target_chain="A",
    pack_separated=True,
    hbond_energy_cutoff=-0.1,
    seed=0,
    torch_device=None,
    mps_flag=None,
):
    """Score an already-built multi-pose ``PoseStack`` chunk with exact batch semantics."""
    t_chunk = time.perf_counter()
    dev = torch_device if torch_device is not None else batch_pose.device
    if mps_flag is None:
        mps_flag = dev.type == "cpu" and mps_offload_active()
    n_chunk = int(batch_pose.n_poses)

    bpm = sfxn.render_block_pair_scoring_module(batch_pose)
    pair_terms = bpm(batch_pose.coords, sum_terms=False, apply_weights=True)
    pair_total = pair_terms.sum(dim=0)
    e_bound_list = [float(v) for v in pair_total.sum(dim=(-2, -1)).tolist()]
    for eb in e_bound_list:
        if not math.isfinite(eb):
            raise RuntimeError(f"Non-finite tmol complex score: {eb}")

    mask_a, mask_b = _resolve_chain_masks(
        batch_pose, binder_chain=binder_chain, target_chain=target_chain
    )
    per_res = per_residue_block_pair_energies(pair_total)
    binder_scores = [float(v) for v in (per_res * mask_b).sum(dim=-1).tolist()]
    for bs in binder_scores:
        if not math.isfinite(bs):
            raise RuntimeError(f"Non-finite tmol binder_score: {bs}")

    links_per_pose = [
        _find_interchain_covalent_links(batch_pose, mask_a, mask_b, pose_idx=i)
        for i in range(n_chunk)
    ]
    normal_indices = [i for i, links in enumerate(links_per_pose) if not links]
    covalent_indices = [i for i, links in enumerate(links_per_pose) if links]

    dg_per_pose = [None] * n_chunk
    esep_per_pose = [None] * n_chunk

    if normal_indices:
        if len(normal_indices) == n_chunk:
            norm_pose = batch_pose
            norm_eb = e_bound_list
            norm_pt = pair_total
            norm_ma = mask_a
            norm_mb = mask_b
        else:
            if single_poses is not None:
                norm_single = [single_poses[i] for i in normal_indices]
            else:
                norm_single = [batch_pose.split(i) for i in normal_indices]
            norm_pose = PoseStackBuilder.from_poses(norm_single, dev)
            norm_eb = [e_bound_list[i] for i in normal_indices]
            norm_idx_t = torch.as_tensor(normal_indices, dtype=torch.long, device=dev)
            norm_width = int(norm_pose.max_n_blocks)
            norm_pt = pair_total.index_select(0, norm_idx_t)[:, :norm_width, :norm_width]
            norm_ma, norm_mb = _resolve_chain_masks(
                norm_pose, binder_chain=binder_chain, target_chain=target_chain
            )

        norm_dgs, norm_eseps = _compute_separated_dg_batch(
            norm_pose,
            sfxn,
            norm_eb,
            norm_pt,
            norm_ma,
            norm_mb,
            pack_separated=bool(pack_separated),
            seed=int(seed),
        )
        for local_k, pose_i in enumerate(normal_indices):
            es = norm_eseps[local_k]
            dg = norm_dgs[local_k]
            if not math.isfinite(es):
                raise RuntimeError(f"Non-finite tmol separated_energy: {es}")
            if not math.isfinite(dg):
                raise RuntimeError(f"Non-finite tmol interface_dG: {dg}")
            dg_per_pose[pose_i] = dg
            esep_per_pose[pose_i] = es

    for pose_i in covalent_indices:
        print(
            f"[tmol-Score] WARN: Interchain covalent bond (e.g. disulfide) crosses "
            f"binder-target interface ({links_per_pose[pose_i]}); scoring unbound chains "
            "separately instead of 500 A rigid translation.",
            file=sys.stderr,
        )
        dg_i, esep_i = _compute_monomer_separated_dg(
            chunk_pdbs[pose_i],
            binder_chain,
            sfxn,
            e_bound_list[pose_i],
            pair_total[pose_i : pose_i + 1],
            mask_a[pose_i : pose_i + 1],
            mask_b[pose_i : pose_i + 1],
            pack_separated=bool(pack_separated),
            seed=int(seed),
            torch_device=dev,
        )
        dg_per_pose[pose_i] = dg_i
        esep_per_pose[pose_i] = esep_i

    chunk_shared_per_pose = (time.perf_counter() - t_chunk) / float(n_chunk)
    chunk_results = []
    for i in range(n_chunk):
        t_pose_post = time.perf_counter()
        hb_i = _count_interface_hbonds(
            batch_pose,
            sfxn,
            pair_terms,
            mask_a,
            mask_b,
            cutoff=float(hbond_energy_cutoff),
            pose_idx=i,
        )
        unsat_i = _count_buried_unsat_hbonds(
            batch_pose,
            sfxn,
            mask_a,
            mask_b,
            pose_idx=i,
        )
        pose_score_seconds = chunk_shared_per_pose + (time.perf_counter() - t_pose_post)
        chunk_results.append(
            {
                "device": dev.type,
                "mps_offload": mps_flag,
                "bound_energy": e_bound_list[i],
                "separated_energy": esep_per_pose[i],
                "binder_score": binder_scores[i],
                "interface_dG": dg_per_pose[i],
                "interface_interface_hbonds": hb_i,
                "interface_delta_unsat_hbonds": int(unsat_i),
                "interchain_covalent_links": len(links_per_pose[i]),
                "score_seconds": pose_score_seconds,
            }
        )

    del pair_terms, pair_total, bpm
    return chunk_results


def run_tmol_score(
    pdb_file,
    binder_chain="B",
    target_chain="A",
    pack_separated=True,
    hbond_energy_cutoff=-0.1,
    device=None,
    seed=0,
    mps_offload=None,
):
    """Score binder energy, separated interface dG, interface H-bonds, and buried unsat H-bonds via tmol."""
    with _mps_offload_override(mps_offload):
        t0 = time.perf_counter()
        torch_device = select_tmol_device(device)
        pose_stack = tmol.pose_stack_from_file(
            str(pdb_file),
            torch_device,
            no_optH=True,
            packer_seed=int(seed),
        )
        sfxn = _get_clean_beta2016_score_function(torch_device)
        return _score_pose_stack_single(
            pose_stack,
            sfxn,
            pdb_file=pdb_file,
            binder_chain=binder_chain,
            target_chain=target_chain,
            pack_separated=pack_separated,
            hbond_energy_cutoff=hbond_energy_cutoff,
            seed=seed,
            torch_device=torch_device,
            t0=t0,
        )


def run_tmol_score_batch(
    pdb_files,
    binder_chain="B",
    target_chain="A",
    pack_separated=True,
    hbond_energy_cutoff=-0.1,
    device=None,
    seed=0,
    max_batch_size=DEFAULT_SCORE_BATCH_CHUNK_SIZE,
    mps_offload=None,
):
    """Score a batch of PDBs in bounded-size PoseStack chunks (default <=8 poses/chunk).

    Vectorizes bound block-pair scoring, separated interface repacking, and separated
    scoring across each chunk while preserving exact single-pose semantics (including
    monomer-separated fallback for any pose containing an interchain covalent link).
    """
    if not pdb_files:
        raise ValueError("pdb_files must not be empty")
    chunk_limit = int(max_batch_size)
    if chunk_limit < 1:
        raise ValueError(f"max_batch_size must be >= 1, got {max_batch_size!r}")

    if len(pdb_files) == 1:
        single = run_tmol_score(
            pdb_files[0],
            binder_chain=binder_chain,
            target_chain=target_chain,
            pack_separated=pack_separated,
            hbond_energy_cutoff=hbond_energy_cutoff,
            device=device,
            seed=seed,
            mps_offload=mps_offload,
        )
        return {
            "device": single["device"],
            "mps_offload": single["mps_offload"],
            "n_poses": 1,
            "results": [single],
            "score_seconds": single["score_seconds"],
        }

    with _mps_offload_override(mps_offload):
        t0 = time.perf_counter()
        torch_device = select_tmol_device(device)
        sfxn = _get_clean_beta2016_score_function(torch_device)
        mps_flag = torch_device.type == "cpu" and mps_offload_active()
        all_results = []

        for chunk_start in range(0, len(pdb_files), chunk_limit):
            chunk_pdbs = list(pdb_files[chunk_start : chunk_start + chunk_limit])
            if len(chunk_pdbs) == 1:
                all_results.append(
                    run_tmol_score(
                        chunk_pdbs[0],
                        binder_chain=binder_chain,
                        target_chain=target_chain,
                        pack_separated=pack_separated,
                        hbond_energy_cutoff=hbond_energy_cutoff,
                        device=device,
                        seed=seed,
                        mps_offload=None,
                    )
                )
                continue

            single_poses = [
                tmol.pose_stack_from_file(
                    str(p),
                    torch_device,
                    no_optH=True,
                    packer_seed=int(seed),
                )
                for p in chunk_pdbs
            ]
            batch_pose = PoseStackBuilder.from_poses(single_poses, torch_device)
            all_results.extend(
                _score_pose_stack_batch_chunk(
                    batch_pose,
                    single_poses,
                    chunk_pdbs,
                    sfxn,
                    binder_chain=binder_chain,
                    target_chain=target_chain,
                    pack_separated=pack_separated,
                    hbond_energy_cutoff=hbond_energy_cutoff,
                    seed=seed,
                    torch_device=torch_device,
                    mps_flag=mps_flag,
                )
            )
            del batch_pose, single_poses
            if chunk_start + chunk_limit < len(pdb_files):
                _maybe_release_device_cache(device=torch_device)

        elapsed = time.perf_counter() - t0
        return {
            "device": torch_device.type,
            "mps_offload": mps_flag,
            "n_poses": len(pdb_files),
            "results": all_results,
            "score_seconds": elapsed,
        }


def run_tmol_relax_and_score(
    input_pdb,
    output_pdb,
    *,
    num_repeats=1,
    constrain_coords=True,
    constraint_weight=1.0,
    binder_chain="B",
    target_chain="A",
    pack_separated=True,
    hbond_energy_cutoff=-0.1,
    seed=0,
    align_to_input=False,
    round_pdb_coords=True,
    device=None,
    verbose=False,
    mps_offload=None,
):
    """Fused relax + interface score reusing the relaxed ``PoseStack`` in memory.

    Rounds relaxed coordinates to exact PDB ``%8.3f`` 3-decimal float32 precision
    before writing ``output_pdb`` and scoring in memory so ``beta_nov16`` metrics
    match re-reading ``output_pdb`` bit-for-bit (0.00 REU).
    """
    with _mps_offload_override(mps_offload):
        t0 = time.perf_counter()
        torch_device = select_tmol_device(device)
        pose_stack = tmol.pose_stack_from_file(str(input_pdb), torch_device)
        sfxn = _get_clean_beta2016_score_function(torch_device)
        mps_flag = torch_device.type == "cpu" and mps_offload_active()

        relaxed_pose, initial_energies, final_energies, _ = _run_fast_relax_stack(
            pose_stack,
            sfxn,
            num_repeats=num_repeats,
            constrain_coords=constrain_coords,
            constraint_weight=constraint_weight,
            verbose=verbose,
        )
        relaxed_pose = _align_and_round_pose_stack(
            relaxed_pose,
            ref_pose_stack=pose_stack if align_to_input else None,
            align_to_input=bool(align_to_input),
            round_pdb_coords=bool(round_pdb_coords),
        )
        tmol.file_from_pose_stack(relaxed_pose, str(output_pdb), format="pdb")
        t_after_relax = time.perf_counter()
        relax_seconds = t_after_relax - t0

        score_res = _score_pose_stack_single(
            relaxed_pose,
            sfxn,
            pdb_file=output_pdb,
            binder_chain=binder_chain,
            target_chain=target_chain,
            pack_separated=pack_separated,
            hbond_energy_cutoff=hbond_energy_cutoff,
            seed=seed,
            torch_device=torch_device,
            mps_flag=mps_flag,
            t0=t_after_relax,
        )
        total_seconds = time.perf_counter() - t0
        relax_meta = {
            "device": torch_device.type,
            "mps_offload": mps_flag,
            "minimizer_type": "kinematic",
            "num_repeats": int(num_repeats),
            "initial_energy": initial_energies[0],
            "final_energy": final_energies[0],
            "relax_seconds": relax_seconds,
            "aligned_to_input": bool(align_to_input),
        }
        return {
            "device": torch_device.type,
            "mps_offload": mps_flag,
            "aligned_to_input": bool(align_to_input),
            "relax": relax_meta,
            "score": score_res,
            "relax_seconds": relax_seconds,
            "score_seconds": score_res["score_seconds"],
            "total_seconds": total_seconds,
        }


def run_tmol_relax_and_score_batch(
    input_pdbs,
    output_pdbs,
    *,
    num_repeats=1,
    constrain_coords=True,
    constraint_weight=1.0,
    binder_chain="B",
    target_chain="A",
    pack_separated=True,
    hbond_energy_cutoff=-0.1,
    seed=0,
    align_to_input=False,
    round_pdb_coords=True,
    device=None,
    verbose=False,
    mps_offload=None,
    max_batch_size=None,
    score_max_batch_size=DEFAULT_SCORE_BATCH_CHUNK_SIZE,
):
    """Fused batched relax + interface score reusing relaxed ``PoseStack`` chunks in memory."""
    if len(input_pdbs) != len(output_pdbs):
        raise ValueError(
            f"Mismatched batch lengths: {len(input_pdbs)} inputs vs {len(output_pdbs)} outputs"
        )
    if not input_pdbs:
        raise ValueError("input_pdbs must not be empty")
    if max_batch_size is not None and int(max_batch_size) < 1:
        raise ValueError(f"max_batch_size must be >= 1, got {max_batch_size!r}")
    score_chunk_limit = int(score_max_batch_size)
    if score_chunk_limit < 1:
        raise ValueError(
            f"score_max_batch_size must be >= 1, got {score_max_batch_size!r}"
        )

    if len(input_pdbs) == 1:
        _resolve_relax_batch_size(None, max_batch_size=max_batch_size)
        single = run_tmol_relax_and_score(
            input_pdbs[0],
            output_pdbs[0],
            num_repeats=num_repeats,
            constrain_coords=constrain_coords,
            constraint_weight=constraint_weight,
            binder_chain=binder_chain,
            target_chain=target_chain,
            pack_separated=pack_separated,
            hbond_energy_cutoff=hbond_energy_cutoff,
            seed=seed,
            align_to_input=align_to_input,
            round_pdb_coords=round_pdb_coords,
            device=device,
            verbose=verbose,
            mps_offload=mps_offload,
        )
        r_meta = single["relax"]
        return {
            "device": single["device"],
            "mps_offload": single["mps_offload"],
            "aligned_to_input": single["aligned_to_input"],
            "n_poses": 1,
            "relax": {
                "device": r_meta["device"],
                "mps_offload": r_meta["mps_offload"],
                "minimizer_type": r_meta["minimizer_type"],
                "num_repeats": r_meta["num_repeats"],
                "n_poses": 1,
                "initial_energies": [r_meta["initial_energy"]],
                "final_energies": [r_meta["final_energy"]],
                "relax_seconds": r_meta["relax_seconds"],
                "aligned_to_input": single["aligned_to_input"],
            },
            "score": {
                "device": single["device"],
                "mps_offload": single["mps_offload"],
                "n_poses": 1,
                "results": [single["score"]],
                "score_seconds": single["score_seconds"],
            },
            "relax_seconds": single["relax_seconds"],
            "score_seconds": single["score_seconds"],
            "total_seconds": single["total_seconds"],
        }

    with _mps_offload_override(mps_offload):
        t0 = time.perf_counter()
        torch_device = select_tmol_device(device)
        chunk_limit = _resolve_relax_batch_size(torch_device, max_batch_size=max_batch_size)
        sfxn = _get_clean_beta2016_score_function(torch_device)
        mps_flag = torch_device.type == "cpu" and mps_offload_active()
        initial_energies = []
        final_energies = []
        score_results = []
        relax_seconds_total = 0.0
        score_seconds_total = 0.0

        # When relax chunk_limit < score_chunk_limit (e.g. relax chunk=1 or 2 while scoring
        # up to 8 together), accumulate relaxed single poses up to score_chunk_limit so
        # batched scoring preserves full PoseStack vectorization without disk re-reads.
        pending_score_poses = []
        pending_score_pdbs = []

        def _flush_pending_scores():
            nonlocal score_seconds_total
            if not pending_score_poses:
                return
            ts0 = time.perf_counter()
            if len(pending_score_poses) == 1:
                score_results.append(
                    _score_pose_stack_single(
                        pending_score_poses[0],
                        sfxn,
                        pdb_file=pending_score_pdbs[0],
                        binder_chain=binder_chain,
                        target_chain=target_chain,
                        pack_separated=pack_separated,
                        hbond_energy_cutoff=hbond_energy_cutoff,
                        seed=seed,
                        torch_device=torch_device,
                        mps_flag=mps_flag,
                        t0=ts0,
                    )
                )
            else:
                score_batch_pose = PoseStackBuilder.from_poses(
                    pending_score_poses, torch_device
                )
                score_results.extend(
                    _score_pose_stack_batch_chunk(
                        score_batch_pose,
                        pending_score_poses,
                        pending_score_pdbs,
                        sfxn,
                        binder_chain=binder_chain,
                        target_chain=target_chain,
                        pack_separated=pack_separated,
                        hbond_energy_cutoff=hbond_energy_cutoff,
                        seed=seed,
                        torch_device=torch_device,
                        mps_flag=mps_flag,
                    )
                )
                del score_batch_pose
            score_seconds_total += time.perf_counter() - ts0
            pending_score_poses.clear()
            pending_score_pdbs.clear()

        for chunk_start in range(0, len(input_pdbs), chunk_limit):
            chunk_in = list(input_pdbs[chunk_start : chunk_start + chunk_limit])
            chunk_out = list(output_pdbs[chunk_start : chunk_start + chunk_limit])
            tr0 = time.perf_counter()

            if len(chunk_in) == 1:
                pose_stack = tmol.pose_stack_from_file(str(chunk_in[0]), torch_device)
                relaxed_pose, init_e, final_e, _ = _run_fast_relax_stack(
                    pose_stack,
                    sfxn,
                    num_repeats=num_repeats,
                    constrain_coords=constrain_coords,
                    constraint_weight=constraint_weight,
                    verbose=verbose,
                )
                relaxed_pose = _align_and_round_pose_stack(
                    relaxed_pose,
                    ref_pose_stack=pose_stack if align_to_input else None,
                    align_to_input=bool(align_to_input),
                    round_pdb_coords=bool(round_pdb_coords),
                )
                tmol.file_from_pose_stack(relaxed_pose, str(chunk_out[0]), format="pdb")
                relax_seconds_total += time.perf_counter() - tr0
                initial_energies.extend(init_e)
                final_energies.extend(final_e)
                del pose_stack

                if score_chunk_limit <= 1:
                    ts0 = time.perf_counter()
                    score_results.append(
                        _score_pose_stack_single(
                            relaxed_pose,
                            sfxn,
                            pdb_file=chunk_out[0],
                            binder_chain=binder_chain,
                            target_chain=target_chain,
                            pack_separated=pack_separated,
                            hbond_energy_cutoff=hbond_energy_cutoff,
                            seed=seed,
                            torch_device=torch_device,
                            mps_flag=mps_flag,
                            t0=ts0,
                        )
                    )
                    score_seconds_total += time.perf_counter() - ts0
                    del relaxed_pose
                else:
                    pending_score_poses.append(relaxed_pose)
                    pending_score_pdbs.append(chunk_out[0])
                    if len(pending_score_poses) >= score_chunk_limit:
                        _flush_pending_scores()
            else:
                single_poses = [
                    tmol.pose_stack_from_file(str(p), torch_device) for p in chunk_in
                ]
                batch_pose = PoseStackBuilder.from_poses(single_poses, torch_device)
                relaxed_batch, init_e, final_e, _ = _run_fast_relax_stack(
                    batch_pose,
                    sfxn,
                    num_repeats=num_repeats,
                    constrain_coords=constrain_coords,
                    constraint_weight=constraint_weight,
                    verbose=verbose,
                )
                relaxed_batch = _align_and_round_pose_stack(
                    relaxed_batch,
                    ref_pose_stack=batch_pose if align_to_input else None,
                    align_to_input=bool(align_to_input),
                    round_pdb_coords=bool(round_pdb_coords),
                )
                split_relaxed = []
                for idx, out_pdb in enumerate(chunk_out):
                    pose_i = relaxed_batch.split(idx)
                    tmol.file_from_pose_stack(pose_i, str(out_pdb), format="pdb")
                    if len(chunk_in) > score_chunk_limit or pending_score_poses or (
                        chunk_limit < score_chunk_limit and len(input_pdbs) > chunk_limit
                    ):
                        split_relaxed.append(pose_i)
                    else:
                        del pose_i
                relax_seconds_total += time.perf_counter() - tr0
                initial_energies.extend(init_e)
                final_energies.extend(final_e)
                del single_poses, batch_pose

                # Common fast path (e.g. 2-model MPNN validation): score the already-built
                # relaxed_batch PoseStack directly with zero PoseStackBuilder rebuild!
                if not split_relaxed:
                    ts0 = time.perf_counter()
                    score_results.extend(
                        _score_pose_stack_batch_chunk(
                            relaxed_batch,
                            None,
                            chunk_out,
                            sfxn,
                            binder_chain=binder_chain,
                            target_chain=target_chain,
                            pack_separated=pack_separated,
                            hbond_energy_cutoff=hbond_energy_cutoff,
                            seed=seed,
                            torch_device=torch_device,
                            mps_flag=mps_flag,
                        )
                    )
                    score_seconds_total += time.perf_counter() - ts0
                    del relaxed_batch
                else:
                    del relaxed_batch
                    for pose_i, out_pdb in zip(split_relaxed, chunk_out):
                        pending_score_poses.append(pose_i)
                        pending_score_pdbs.append(out_pdb)
                        if len(pending_score_poses) >= score_chunk_limit:
                            _flush_pending_scores()
                    del split_relaxed

            if chunk_start + chunk_limit < len(input_pdbs):
                _maybe_release_device_cache(device=torch_device)

        _flush_pending_scores()
        total_seconds = time.perf_counter() - t0
        return {
            "device": torch_device.type,
            "mps_offload": mps_flag,
            "aligned_to_input": bool(align_to_input),
            "n_poses": len(input_pdbs),
            "relax": {
                "device": torch_device.type,
                "mps_offload": mps_flag,
                "minimizer_type": "kinematic",
                "num_repeats": int(num_repeats),
                "n_poses": len(input_pdbs),
                "initial_energies": initial_energies,
                "final_energies": final_energies,
                "relax_seconds": relax_seconds_total,
                "aligned_to_input": bool(align_to_input),
            },
            "score": {
                "device": torch_device.type,
                "mps_offload": mps_flag,
                "n_poses": len(input_pdbs),
                "results": score_results,
                "score_seconds": score_seconds_total,
            },
            "relax_seconds": relax_seconds_total,
            "score_seconds": score_seconds_total,
            "total_seconds": total_seconds,
        }


_WARMUP_DIPEPTIDE_PDB = (
    "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 90.00           N  \n"
    "ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 90.00           C  \n"
    "ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 90.00           C  \n"
    "ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00 90.00           O  \n"
    "ATOM      5  CB  ALA A   1       1.986  -0.760  -1.217  1.00 90.00           C  \n"
    "ATOM      6  N   SER A   2       3.330   1.510   0.000  1.00 90.00           N  \n"
    "ATOM      7  CA  SER A   2       4.000   2.800   0.000  1.00 90.00           C  \n"
    "ATOM      8  C   SER A   2       5.510   2.650   0.000  1.00 90.00           C  \n"
    "ATOM      9  O   SER A   2       6.050   1.540   0.000  1.00 90.00           O  \n"
    "ATOM     10  CB  SER A   2       3.550   3.600   1.220  1.00 90.00           C  \n"
    "ATOM     11  OG  SER A   2       2.150   3.800   1.220  1.00 90.00           O  \n"
    "TER      12      SER A   2\n"
    "END\n"
)


def run_tmol_warmup(device=None, mps_offload=None, seed=0):
    """Pre-initialize tmol device context, beta2016 tables, PDB parser, and packer kernels.

    Uses a tiny 2-residue dipeptide (<10 MiB transient memory) and releases device
    allocator caches immediately so subsequent trajectory/MPNN scoring hits a hot
    worker without paying one-time cold-start latency.
    """
    with _mps_offload_override(mps_offload):
        t0 = time.perf_counter()
        torch_device = select_tmol_device(device)
        sfxn = _get_clean_beta2016_score_function(torch_device)
        mps_flag = torch_device.type == "cpu" and mps_offload_active()
        with tempfile.TemporaryDirectory(prefix="tmol_warmup_") as tmp_dir:
            warm_pdb = os.path.join(tmp_dir, "warm.pdb")
            with open(warm_pdb, "w", encoding="utf-8") as fh:
                fh.write(_WARMUP_DIPEPTIDE_PDB)
            ps = tmol.pose_stack_from_file(
                warm_pdb,
                torch_device,
                no_optH=True,
                packer_seed=int(seed),
            )
            batch_ps = PoseStackBuilder.from_poses([ps, ps], torch_device)
            bpm = sfxn.render_block_pair_scoring_module(batch_ps)
            _ = bpm(batch_ps.coords, sum_terms=False, apply_weights=True)
            repacked = _repack_pose(batch_ps, sfxn, seed=int(seed))
            _ = _score_pose_stack_total_energies(repacked, sfxn)
            del ps, batch_ps, bpm, repacked
        elapsed = time.perf_counter() - t0
        return {
            "pid": os.getpid(),
            "device": torch_device.type,
            "mps_offload": mps_flag,
            "warmup_seconds": elapsed,
            "status": "warm",
        }


def run_tmol_check(pdb_file=None, device=None):
    """Return environment details and optional finite energy smoke test for tmol."""
    torch_device = select_tmol_device(device)
    info = {
        "tmol_version": tmol.__version__,
        "torch_version": torch.__version__,
        "tmol_has_cuda": bool(tmol.has_cuda()),
        "torch_cuda_available": bool(torch.cuda.is_available()),
        "torch_mps_available": bool(torch.backends.mps.is_available()),
        "mps_offload": torch_device.type == "cpu" and mps_offload_active(),
        "device": torch_device.type,
    }
    if pdb_file is not None:
        pose_stack = tmol.pose_stack_from_file(
            str(pdb_file),
            torch_device,
            no_optH=True,
            packer_seed=0,
        )
        sfxn = _get_clean_beta2016_score_function(torch_device)
        score = float(
            sfxn.render_whole_pose_scoring_module(pose_stack)(pose_stack.coords).sum().item()
        )
        if not math.isfinite(score):
            raise RuntimeError(f"Non-finite tmol test energy on {pdb_file}: {score}")
        info["test_pdb"] = str(pdb_file)
        info["test_energy"] = round(score, 2)
    return info


def _write_json(path, payload):
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)


def _configure_runtime_limits():
    """Apply optional CPU thread and Apple MPS allocator limits from environment."""
    omp_raw = (os.environ.get("OMP_NUM_THREADS") or "").strip()
    if omp_raw.isdigit() and int(omp_raw) >= 1:
        try:
            torch.set_num_threads(int(omp_raw))
        except Exception:
            pass
    mps_frac_raw = (os.environ.get("BINDCRAFT_TMOL_MPS_MEMORY_FRACTION") or "").strip()
    if (
        mps_frac_raw
        and hasattr(torch, "mps")
        and hasattr(torch.mps, "set_per_process_memory_fraction")
        and torch.backends.mps.is_available()
    ):
        try:
            frac = float(mps_frac_raw)
            if math.isfinite(frac) and 0.0 < frac <= 1.0:
                torch.mps.set_per_process_memory_fraction(frac)
        except Exception:
            pass


def _release_device_cache():
    """Collect unreachable tensors and empty CUDA/MPS allocator caches unconditionally."""
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    elif hasattr(torch, "mps") and torch.backends.mps.is_available():
        torch.mps.empty_cache()


def _resolve_cache_policy(device=None):
    """Resolve persistent worker cache-release policy (``'pressure'``, ``'periodic'``, or ``'always'``)."""
    raw = os.environ.get("FREEBINDCRAFT_TMOL_CACHE_POLICY", "auto").strip().lower()
    if raw in ("always", "pressure", "periodic"):
        return raw
    if raw and raw != "auto":
        raise ValueError(
            f"Invalid FREEBINDCRAFT_TMOL_CACHE_POLICY={raw!r}; expected auto, pressure, periodic, or always"
        )
    dev_type = None
    if isinstance(device, torch.device):
        dev_type = device.type
    elif isinstance(device, str) and device.strip():
        dev_type = device.strip().lower()
    if dev_type == "cuda" or (dev_type in (None, "auto") and torch.cuda.is_available()):
        return "pressure"
    return "always"


def _resolve_cuda_cache_max_reserved_bytes(device=None):
    """Return max PyTorch CUDA reserved bytes before forcing ``gc.collect`` + ``empty_cache``."""
    raw = os.environ.get("FREEBINDCRAFT_TMOL_CUDA_CACHE_MAX_RESERVED_MIB", "").strip()
    if raw:
        try:
            mib = float(raw)
        except ValueError as exc:
            raise ValueError(
                f"Invalid FREEBINDCRAFT_TMOL_CUDA_CACHE_MAX_RESERVED_MIB={raw!r}"
            ) from exc
        if not math.isfinite(mib) or mib <= 0.0:
            raise ValueError(
                f"FREEBINDCRAFT_TMOL_CUDA_CACHE_MAX_RESERVED_MIB must be > 0, got {raw!r}"
            )
        return int(mib * 1024.0 * 1024.0)
    torch_dev = (
        device
        if isinstance(device, torch.device)
        else (torch.device("cuda") if torch.cuda.is_available() else None)
    )
    vram_gib = _query_cuda_device_vram_gib(torch_dev) if torch_dev is not None else None
    default_mib = (
        DEFAULT_CUDA_CACHE_MAX_RESERVED_MIB_LARGE
        if (vram_gib is not None and vram_gib >= CUDA_LARGE_VRAM_THRESHOLD_GIB)
        else DEFAULT_CUDA_CACHE_MAX_RESERVED_MIB_SMALL
    )
    return int(default_mib * 1024.0 * 1024.0)


def _resolve_cuda_gc_interval():
    """Return request interval for periodic ``gc.collect()`` under pressure/periodic cache policy."""
    raw = os.environ.get("FREEBINDCRAFT_TMOL_GC_INTERVAL", "").strip()
    if not raw:
        return DEFAULT_CUDA_GC_INTERVAL
    try:
        val = int(raw)
    except ValueError as exc:
        raise ValueError(
            f"Invalid FREEBINDCRAFT_TMOL_GC_INTERVAL={raw!r}; expected non-negative integer"
        ) from exc
    if val < 0:
        raise ValueError(f"FREEBINDCRAFT_TMOL_GC_INTERVAL must be >= 0, got {raw!r}")
    return val


def _maybe_release_device_cache(*, force=False, device=None):
    """Pressure-triggered / periodic cache cleanup replacing unconditional per-RPC flushes.

    On CUDA under the default ``pressure`` policy, avoids the ~50-150 ms per-RPC
    ``gc.collect()`` + ``torch.cuda.empty_cache()`` stall while keeping PyTorch's
    caching allocator strictly bounded below ``FREEBINDCRAFT_TMOL_CUDA_CACHE_MAX_RESERVED_MIB``
    and running periodic Python GC every ``FREEBINDCRAFT_TMOL_GC_INTERVAL`` requests.
    """
    global _SERVE_REQUEST_COUNT
    if force:
        _release_device_cache()
        return {"released": True, "gc_ran": True, "reason": "forced"}

    _SERVE_REQUEST_COUNT += 1
    policy = _resolve_cache_policy(device=device)
    if policy == "always":
        _release_device_cache()
        return {"released": True, "gc_ran": True, "reason": "always"}

    gc_interval = _resolve_cuda_gc_interval()
    if torch.cuda.is_available():
        torch_dev = (
            device
            if isinstance(device, torch.device) and device.type == "cuda"
            else torch.device("cuda")
        )
        max_reserved = _resolve_cuda_cache_max_reserved_bytes(device=torch_dev)
        try:
            reserved = int(torch.cuda.memory_reserved(torch_dev))
        except TypeError:
            reserved = int(torch.cuda.memory_reserved())
        vram_gib = _query_cuda_device_vram_gib(torch_dev)
        small_vram_gpu = vram_gib is None or vram_gib < CUDA_LARGE_VRAM_THRESHOLD_GIB
        if policy == "pressure" and reserved > max_reserved:
            _release_device_cache()
            return {
                "released": True,
                "gc_ran": True,
                "reason": "vram_pressure",
                "reserved_bytes": reserved,
            }
        if gc_interval > 0 and (_SERVE_REQUEST_COUNT % gc_interval == 0):
            gc.collect()
            try:
                reserved_after = int(torch.cuda.memory_reserved(torch_dev))
            except TypeError:
                reserved_after = int(torch.cuda.memory_reserved())
            if policy == "periodic" or small_vram_gpu or reserved_after > max_reserved:
                torch.cuda.empty_cache()
                return {
                    "released": True,
                    "gc_ran": True,
                    "reason": "periodic",
                    "reserved_bytes": reserved_after,
                }
            return {
                "released": False,
                "gc_ran": True,
                "reason": "periodic_gc_only",
                "reserved_bytes": reserved_after,
            }
        # On <40 GiB GPUs, empty_cache() costs ~0.08 ms while preventing up to 768 MiB
        # of idle PyTorch cache retention alongside tight JAX / unchunked VRAM budgets.
        if small_vram_gpu:
            torch.cuda.empty_cache()
            return {
                "released": True,
                "gc_ran": False,
                "reason": "small_vram_empty_cache",
                "reserved_bytes": reserved,
            }
        return {
            "released": False,
            "gc_ran": False,
            "reason": "below_threshold",
            "reserved_bytes": reserved,
        }

    if gc_interval > 0 and (_SERVE_REQUEST_COUNT % gc_interval == 0):
        _release_device_cache()
        return {"released": True, "gc_ran": True, "reason": "periodic_non_cuda"}
    return {"released": False, "gc_ran": False, "reason": "skip_non_cuda"}


def _handle_serve_request(req):
    cmd = req.get("cmd")
    if cmd == "ping":
        return {"ok": True, "result": {"pid": os.getpid(), "status": "ready"}}
    if cmd == "warmup":
        try:
            res = run_tmol_warmup(
                device=req.get("device"),
                mps_offload=req.get("mps_offload"),
                seed=req.get("seed", 0),
            )
            return {"ok": True, "result": res}
        finally:
            _release_device_cache()
    if cmd == "check":
        return {
            "ok": True,
            "result": run_tmol_check(pdb_file=req.get("pdb"), device=req.get("device")),
        }
    if cmd == "relax":
        failed = False
        try:
            res = run_tmol_relax(
                input_pdb=req["input"],
                output_pdb=req["output"],
                num_repeats=req.get("num_repeats", 1),
                constrain_coords=req.get("constrain_coords", True),
                constraint_weight=req.get("constraint_weight", 1.0),
                device=req.get("device"),
                verbose=req.get("verbose", False),
                mps_offload=req.get("mps_offload"),
            )
            return {"ok": True, "result": res}
        except Exception:
            failed = True
            raise
        finally:
            _maybe_release_device_cache(force=failed, device=req.get("device"))
    if cmd == "relax_batch":
        failed = False
        try:
            res = run_tmol_relax_batch(
                input_pdbs=req["inputs"],
                output_pdbs=req["outputs"],
                num_repeats=req.get("num_repeats", 1),
                constrain_coords=req.get("constrain_coords", True),
                constraint_weight=req.get("constraint_weight", 1.0),
                device=req.get("device"),
                verbose=req.get("verbose", False),
                mps_offload=req.get("mps_offload"),
                max_batch_size=req.get("max_batch_size"),
            )
            return {"ok": True, "result": res}
        except Exception:
            failed = True
            raise
        finally:
            _maybe_release_device_cache(force=failed, device=req.get("device"))
    if cmd == "score":
        failed = False
        try:
            res = run_tmol_score(
                pdb_file=req["input"],
                binder_chain=req.get("binder_chain", "B"),
                target_chain=req.get("target_chain", "A"),
                pack_separated=req.get("pack_separated", True),
                hbond_energy_cutoff=req.get("hbond_cutoff", -0.1),
                device=req.get("device"),
                seed=req.get("seed", 0),
                mps_offload=req.get("mps_offload"),
            )
            return {"ok": True, "result": res}
        except Exception:
            failed = True
            raise
        finally:
            _maybe_release_device_cache(force=failed, device=req.get("device"))
    if cmd == "score_batch":
        failed = False
        try:
            res = run_tmol_score_batch(
                pdb_files=req["inputs"],
                binder_chain=req.get("binder_chain", "B"),
                target_chain=req.get("target_chain", "A"),
                pack_separated=req.get("pack_separated", True),
                hbond_energy_cutoff=req.get("hbond_cutoff", -0.1),
                device=req.get("device"),
                seed=req.get("seed", 0),
                max_batch_size=req.get("max_batch_size", DEFAULT_SCORE_BATCH_CHUNK_SIZE),
                mps_offload=req.get("mps_offload"),
            )
            return {"ok": True, "result": res}
        except Exception:
            failed = True
            raise
        finally:
            _maybe_release_device_cache(force=failed, device=req.get("device"))
    if cmd == "relax_and_score":
        failed = False
        try:
            res = run_tmol_relax_and_score(
                input_pdb=req["input"],
                output_pdb=req["output"],
                num_repeats=req.get("num_repeats", 1),
                constrain_coords=req.get("constrain_coords", True),
                constraint_weight=req.get("constraint_weight", 1.0),
                binder_chain=req.get("binder_chain", "B"),
                target_chain=req.get("target_chain", "A"),
                pack_separated=req.get("pack_separated", True),
                hbond_energy_cutoff=req.get("hbond_cutoff", -0.1),
                seed=req.get("seed", 0),
                align_to_input=req.get("align_to_input", False),
                round_pdb_coords=req.get("round_pdb_coords", True),
                device=req.get("device"),
                verbose=req.get("verbose", False),
                mps_offload=req.get("mps_offload"),
            )
            return {"ok": True, "result": res}
        except Exception:
            failed = True
            raise
        finally:
            _maybe_release_device_cache(force=failed, device=req.get("device"))
    if cmd == "relax_and_score_batch":
        failed = False
        try:
            res = run_tmol_relax_and_score_batch(
                input_pdbs=req["inputs"],
                output_pdbs=req["outputs"],
                num_repeats=req.get("num_repeats", 1),
                constrain_coords=req.get("constrain_coords", True),
                constraint_weight=req.get("constraint_weight", 1.0),
                binder_chain=req.get("binder_chain", "B"),
                target_chain=req.get("target_chain", "A"),
                pack_separated=req.get("pack_separated", True),
                hbond_energy_cutoff=req.get("hbond_cutoff", -0.1),
                seed=req.get("seed", 0),
                align_to_input=req.get("align_to_input", False),
                round_pdb_coords=req.get("round_pdb_coords", True),
                device=req.get("device"),
                verbose=req.get("verbose", False),
                mps_offload=req.get("mps_offload"),
                max_batch_size=req.get("max_batch_size"),
                score_max_batch_size=req.get(
                    "score_max_batch_size", DEFAULT_SCORE_BATCH_CHUNK_SIZE
                ),
            )
            return {"ok": True, "result": res}
        except Exception:
            failed = True
            raise
        finally:
            _maybe_release_device_cache(force=failed, device=req.get("device"))
    raise ValueError(f"Unknown worker command: {cmd!r}")


def serve_loop():
    """Serve JSON-line requests on stdin and emit responses on duplicated fd 1.

    Redirects fd 1 -> fd 2 so third-party C/Python prints (e.g. atomworks, RDKit,
    FastRelax verbose logs) go to stderr and never corrupt JSON-lines IPC.
    """
    ipc_fd = os.dup(1)
    ipc_out = os.fdopen(ipc_fd, "w", encoding="utf-8", buffering=1)
    os.dup2(2, 1)
    sys.stdout = sys.stderr

    try:
        while True:
            raw_line = sys.stdin.readline()
            if not raw_line:
                break
            line = raw_line.strip()
            if not line:
                continue
            try:
                req = json.loads(line)
                if req.get("cmd") == "shutdown":
                    try:
                        ipc_out.write(
                            json.dumps({"ok": True, "result": {"shutdown": True}}) + "\n"
                        )
                        ipc_out.flush()
                    except BrokenPipeError:
                        pass
                    break
                response = _handle_serve_request(req)
            except Exception as exc:
                response = {
                    "ok": False,
                    "error": f"{type(exc).__name__}: {exc}",
                    "traceback": traceback.format_exc(),
                }
            try:
                ipc_out.write(json.dumps(response) + "\n")
                ipc_out.flush()
            except BrokenPipeError:
                break
    finally:
        try:
            ipc_out.close()
        except BrokenPipeError:
            pass
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    p_relax = subparsers.add_parser("relax")
    p_relax.add_argument("--input", required=True)
    p_relax.add_argument("--output", required=True)
    p_relax.add_argument("--num-repeats", type=int, default=1)
    p_relax.add_argument("--no-constrain-coords", action="store_true")
    p_relax.add_argument("--constraint-weight", type=float, default=1.0)
    p_relax.add_argument("--device", default=None)
    p_relax.add_argument("--no-mps-offload", action="store_true")
    p_relax.add_argument("--verbose", action="store_true")
    p_relax.add_argument("--result-json", required=True)

    p_relax_batch = subparsers.add_parser("relax-batch")
    p_relax_batch.add_argument("--inputs", nargs="+", required=True)
    p_relax_batch.add_argument("--outputs", nargs="+", required=True)
    p_relax_batch.add_argument("--num-repeats", type=int, default=1)
    p_relax_batch.add_argument("--no-constrain-coords", action="store_true")
    p_relax_batch.add_argument("--constraint-weight", type=float, default=1.0)
    p_relax_batch.add_argument("--device", default=None)
    p_relax_batch.add_argument("--no-mps-offload", action="store_true")
    p_relax_batch.add_argument("--max-batch-size", type=int, default=None)
    p_relax_batch.add_argument("--verbose", action="store_true")
    p_relax_batch.add_argument("--result-json", required=True)

    p_score = subparsers.add_parser("score")
    p_score.add_argument("--input", required=True)
    p_score.add_argument("--binder-chain", default="B")
    p_score.add_argument("--target-chain", default="A")
    p_score.add_argument("--no-pack-separated", action="store_true")
    p_score.add_argument("--hbond-cutoff", type=float, default=-0.1)
    p_score.add_argument("--device", default=None)
    p_score.add_argument("--no-mps-offload", action="store_true")
    p_score.add_argument("--seed", type=int, default=0)
    p_score.add_argument("--result-json", required=True)

    p_score_batch = subparsers.add_parser("score-batch")
    p_score_batch.add_argument("--inputs", nargs="+", required=True)
    p_score_batch.add_argument("--binder-chain", default="B")
    p_score_batch.add_argument("--target-chain", default="A")
    p_score_batch.add_argument("--no-pack-separated", action="store_true")
    p_score_batch.add_argument("--hbond-cutoff", type=float, default=-0.1)
    p_score_batch.add_argument("--device", default=None)
    p_score_batch.add_argument("--no-mps-offload", action="store_true")
    p_score_batch.add_argument("--seed", type=int, default=0)
    p_score_batch.add_argument("--max-batch-size", type=int, default=DEFAULT_SCORE_BATCH_CHUNK_SIZE)
    p_score_batch.add_argument("--result-json", required=True)

    p_rs = subparsers.add_parser("relax-and-score")
    p_rs.add_argument("--input", required=True)
    p_rs.add_argument("--output", required=True)
    p_rs.add_argument("--num-repeats", type=int, default=1)
    p_rs.add_argument("--no-constrain-coords", action="store_true")
    p_rs.add_argument("--constraint-weight", type=float, default=1.0)
    p_rs.add_argument("--binder-chain", default="B")
    p_rs.add_argument("--target-chain", default="A")
    p_rs.add_argument("--no-pack-separated", action="store_true")
    p_rs.add_argument("--hbond-cutoff", type=float, default=-0.1)
    p_rs.add_argument("--seed", type=int, default=0)
    p_rs.add_argument("--align-to-input", action="store_true")
    p_rs.add_argument("--no-round-pdb-coords", action="store_true")
    p_rs.add_argument("--device", default=None)
    p_rs.add_argument("--no-mps-offload", action="store_true")
    p_rs.add_argument("--verbose", action="store_true")
    p_rs.add_argument("--result-json", required=True)

    p_rs_batch = subparsers.add_parser("relax-and-score-batch")
    p_rs_batch.add_argument("--inputs", nargs="+", required=True)
    p_rs_batch.add_argument("--outputs", nargs="+", required=True)
    p_rs_batch.add_argument("--num-repeats", type=int, default=1)
    p_rs_batch.add_argument("--no-constrain-coords", action="store_true")
    p_rs_batch.add_argument("--constraint-weight", type=float, default=1.0)
    p_rs_batch.add_argument("--binder-chain", default="B")
    p_rs_batch.add_argument("--target-chain", default="A")
    p_rs_batch.add_argument("--no-pack-separated", action="store_true")
    p_rs_batch.add_argument("--hbond-cutoff", type=float, default=-0.1)
    p_rs_batch.add_argument("--seed", type=int, default=0)
    p_rs_batch.add_argument("--align-to-input", action="store_true")
    p_rs_batch.add_argument("--no-round-pdb-coords", action="store_true")
    p_rs_batch.add_argument("--device", default=None)
    p_rs_batch.add_argument("--no-mps-offload", action="store_true")
    p_rs_batch.add_argument("--max-batch-size", type=int, default=None)
    p_rs_batch.add_argument(
        "--score-max-batch-size", type=int, default=DEFAULT_SCORE_BATCH_CHUNK_SIZE
    )
    p_rs_batch.add_argument("--verbose", action="store_true")
    p_rs_batch.add_argument("--result-json", required=True)

    p_check = subparsers.add_parser("check")
    p_check.add_argument("--pdb", default=None)
    p_check.add_argument("--device", default=None)
    p_check.add_argument("--result-json", default=None)

    subparsers.add_parser("serve")

    args = parser.parse_args(argv)
    _configure_runtime_limits()
    if args.command == "serve":
        return serve_loop()
    if args.command == "relax":
        result = run_tmol_relax(
            input_pdb=args.input,
            output_pdb=args.output,
            num_repeats=args.num_repeats,
            constrain_coords=not args.no_constrain_coords,
            constraint_weight=args.constraint_weight,
            device=args.device,
            verbose=args.verbose,
            mps_offload=(False if args.no_mps_offload else None),
        )
        _write_json(args.result_json, result)
    elif args.command == "relax-batch":
        result = run_tmol_relax_batch(
            input_pdbs=args.inputs,
            output_pdbs=args.outputs,
            num_repeats=args.num_repeats,
            constrain_coords=not args.no_constrain_coords,
            constraint_weight=args.constraint_weight,
            device=args.device,
            verbose=args.verbose,
            mps_offload=(False if args.no_mps_offload else None),
            max_batch_size=args.max_batch_size,
        )
        _write_json(args.result_json, result)
    elif args.command == "score":
        result = run_tmol_score(
            pdb_file=args.input,
            binder_chain=args.binder_chain,
            target_chain=args.target_chain,
            pack_separated=not args.no_pack_separated,
            hbond_energy_cutoff=args.hbond_cutoff,
            device=args.device,
            seed=args.seed,
            mps_offload=(False if args.no_mps_offload else None),
        )
        _write_json(args.result_json, result)
    elif args.command == "score-batch":
        result = run_tmol_score_batch(
            pdb_files=args.inputs,
            binder_chain=args.binder_chain,
            target_chain=args.target_chain,
            pack_separated=not args.no_pack_separated,
            hbond_energy_cutoff=args.hbond_cutoff,
            device=args.device,
            seed=args.seed,
            max_batch_size=args.max_batch_size,
            mps_offload=(False if args.no_mps_offload else None),
        )
        _write_json(args.result_json, result)
    elif args.command == "relax-and-score":
        result = run_tmol_relax_and_score(
            input_pdb=args.input,
            output_pdb=args.output,
            num_repeats=args.num_repeats,
            constrain_coords=not args.no_constrain_coords,
            constraint_weight=args.constraint_weight,
            binder_chain=args.binder_chain,
            target_chain=args.target_chain,
            pack_separated=not args.no_pack_separated,
            hbond_energy_cutoff=args.hbond_cutoff,
            seed=args.seed,
            align_to_input=args.align_to_input,
            round_pdb_coords=not args.no_round_pdb_coords,
            device=args.device,
            verbose=args.verbose,
            mps_offload=(False if args.no_mps_offload else None),
        )
        _write_json(args.result_json, result)
    elif args.command == "relax-and-score-batch":
        result = run_tmol_relax_and_score_batch(
            input_pdbs=args.inputs,
            output_pdbs=args.outputs,
            num_repeats=args.num_repeats,
            constrain_coords=not args.no_constrain_coords,
            constraint_weight=args.constraint_weight,
            binder_chain=args.binder_chain,
            target_chain=args.target_chain,
            pack_separated=not args.no_pack_separated,
            hbond_energy_cutoff=args.hbond_cutoff,
            seed=args.seed,
            align_to_input=args.align_to_input,
            round_pdb_coords=not args.no_round_pdb_coords,
            device=args.device,
            verbose=args.verbose,
            mps_offload=(False if args.no_mps_offload else None),
            max_batch_size=args.max_batch_size,
            score_max_batch_size=args.score_max_batch_size,
        )
        _write_json(args.result_json, result)
    elif args.command == "check":
        result = run_tmol_check(pdb_file=args.pdb, device=args.device)
        if args.result_json:
            _write_json(args.result_json, result)
        else:
            print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
