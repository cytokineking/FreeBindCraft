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
import gc
import json
import math
import os
import sys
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


def _fibonacci_sphere(n_points):
    """Return ``[n_points, 3]`` unit vectors evenly distributed on the unit sphere."""
    idx = np.arange(n_points, dtype=np.float64)
    golden_angle = np.pi * (3.0 - np.sqrt(5.0))
    y = 1.0 - 2.0 * (idx + 0.5) / float(n_points)
    radius = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    theta = golden_angle * idx
    return np.stack([radius * np.cos(theta), y, radius * np.sin(theta)], axis=1)


_SASA_SPHERE_COARSE = _fibonacci_sphere(200)
_SASA_SPHERE_FINE = _fibonacci_sphere(8192)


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
    if not bool(mask_b.any()):
        raise ValueError(f"Binder chain {binder_chain!r} not found in pose stack")

    mask_a = (pose_stack.block_type_ind >= 0) & (~mask_b)
    if not bool(mask_a.any()):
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


def _resolve_block_type(pose_stack, active_block_types, block_type_ind_np, block_idx):
    """Resolve a block's BlockType without triggering per-block CUDA->CPU scalar syncs."""
    if active_block_types is not None and block_type_ind_np is not None:
        return active_block_types[int(block_type_ind_np[block_idx])]
    return pose_stack.block_type(0, block_idx)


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
):
    """Return ``(donor_heavy_H_pairs, acceptor_info, residue_coords)`` for one block."""
    bt = _resolve_block_type(pose_stack, active_block_types, block_type_ind_np, block_idx)
    offset = (
        int(block_coord_offset_np[block_idx])
        if block_coord_offset_np is not None
        else int(pose_stack.block_coord_offset[0, block_idx])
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
    )
    dh_b, acc_b, coords_b = _extract_polar_residue_geometry(
        pose_stack,
        coords_np,
        block_b,
        active_block_types=active_block_types,
        block_type_ind_np=block_type_ind_np,
        block_coord_offset_np=block_coord_offset_np,
        topo_cache=topo_cache,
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


def _count_interface_hbonds(pose_stack, sfxn, pair_terms, mask_a, mask_b, cutoff=-0.1):
    """Count interface H-bonds gated by tmol block-pair hbond energy."""
    hb_idx = sfxn.all_score_types().index(tmol.ScoreType.hbond)
    hb_matrix = pair_terms[hb_idx, 0]
    a_indices = torch.where(mask_a[0])[0].tolist()
    b_indices = torch.where(mask_b[0])[0].tolist()
    if not a_indices or not b_indices:
        return 0

    hb_sym_np = (hb_matrix + hb_matrix.T).detach().cpu().numpy()
    coords_np = pose_stack.coords[0].detach().cpu().numpy()
    block_type_ind_np = pose_stack.block_type_ind[0].detach().cpu().numpy()
    block_coord_offset_np = pose_stack.block_coord_offset[0].detach().cpu().numpy()
    pbt = getattr(pose_stack, "packed_block_types", None)
    active_block_types = pbt.active_block_types if pbt is not None else None
    topo_cache = {}

    total_hbonds = 0
    for ai in a_indices:
        for bi in b_indices:
            if float(hb_sym_np[ai, bi]) < cutoff:
                total_hbonds += _count_atomic_hbonds_in_pair(
                    pose_stack,
                    coords_np,
                    ai,
                    bi,
                    active_block_types=active_block_types,
                    block_type_ind_np=block_type_ind_np,
                    block_coord_offset_np=block_coord_offset_np,
                    topo_cache=topo_cache,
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


def _sphere_area(qc, rq, frame, sphere_pts, nc, nr2, neighbor_order, full_area):
    """Evaluate exposed Fibonacci-sphere surface area with closest-neighbor early pruning."""
    pts = qc + rq * (sphere_pts @ frame.T)
    alive_idx = np.arange(sphere_pts.shape[0])
    for j in neighbor_order:
        if alive_idx.size == 0:
            return 0.0
        dv = pts[alive_idx] - nc[j]
        keep = np.sum(dv * dv, axis=-1) >= nr2[j]
        alive_idx = alive_idx[keep]
    return (float(alive_idx.size) / float(sphere_pts.shape[0])) * full_area


def _compute_atomic_sasa(
    query_indices,
    coords,
    radii,
    probe_radius=1.1,
    occluder_mask=None,
    frames=None,
):
    """Compute rigid-rotation-invariant Shrake-Rupley SASA via two-stage Fibonacci spheres.

    Each query atom's sphere is oriented in its residue's local ``(N, CA, C)`` frame so
    SASA values are strictly invariant to global rigid rotations and translations. Uses a
    200-point coarse sphere to classify clearly exposed atoms and refines borderline or
    buried atoms (``< 2.0`` A^2 coarse area) on an 8192-point sphere (~0.010 A^2/point
    resolution) matching Rosetta's 0.01 A^2 bound and 0.20 A^2 apo burial thresholds.
    """
    n_query = len(query_indices)
    if n_query == 0:
        return np.zeros(0, dtype=np.float64)

    occ_mask = (radii > 0.0) if occluder_mask is None else (occluder_mask & (radii > 0.0))
    occ_coords = coords[occ_mask]
    occ_radii_p = radii[occ_mask] + probe_radius

    q_coords = coords[query_indices]
    q_r0 = radii[query_indices]
    q_radii_p = q_r0 + probe_radius
    out = np.zeros(n_query, dtype=np.float64)

    if len(occ_coords) == 0:
        valid = q_r0 > 0.0
        out[valid] = 4.0 * np.pi * (q_radii_p[valid] ** 2)
        return out

    # Bounding-box pre-filter keeps work proportional to the interface rather than full complex size.
    max_reach = float(np.max(q_radii_p) + np.max(occ_radii_p)) + 0.1
    bb_min = np.min(q_coords, axis=0) - max_reach
    bb_max = np.max(q_coords, axis=0) + max_reach
    in_box = np.all((occ_coords >= bb_min) & (occ_coords <= bb_max), axis=1)
    occ_coords = occ_coords[in_box]
    occ_radii_p = occ_radii_p[in_box]

    if len(occ_coords) == 0:
        valid = q_r0 > 0.0
        out[valid] = 4.0 * np.pi * (q_radii_p[valid] ** 2)
        return out

    identity_frame = np.eye(3, dtype=np.float64)
    for idx, qi in enumerate(query_indices):
        if q_r0[idx] <= 0.0:
            continue
        rq = float(q_radii_p[idx])
        qc = q_coords[idx]
        d_vec = occ_coords - qc
        dist2 = np.sum(d_vec * d_vec, axis=-1)
        reach = rq + occ_radii_p
        nbrs = (dist2 > 1e-10) & (dist2 < (reach * reach))
        full_area = 4.0 * np.pi * rq * rq
        if not np.any(nbrs):
            out[idx] = full_area
            continue

        nc = occ_coords[nbrs]
        nr2 = occ_radii_p[nbrs] ** 2
        neighbor_order = np.argsort(dist2[nbrs])
        frame = frames[qi] if frames is not None else identity_frame

        area_c = _sphere_area(
            qc, rq, frame, _SASA_SPHERE_COARSE, nc, nr2, neighbor_order, full_area
        )
        if area_c >= 2.0:
            out[idx] = area_c
            continue

        out[idx] = _sphere_area(
            qc, rq, frame, _SASA_SPHERE_FINE, nc, nr2, neighbor_order, full_area
        )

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
    coords_np = pose_stack.coords[0].detach().cpu().numpy()
    block_type_ind = pose_stack.block_type_ind[0].detach().cpu().numpy()
    block_coord_offset = pose_stack.block_coord_offset[0].detach().cpu().numpy()
    mask_a_np = mask_a[0].detach().cpu().numpy()
    mask_b_np = mask_b[0].detach().cpu().numpy()
    n_blocks = int(block_type_ind.shape[0])

    pbt = getattr(pose_stack, "packed_block_types", None)
    active_block_types = pbt.active_block_types if pbt is not None else None
    topo_cache = {}

    lj_radii_by_type = {
        param.name: float(param.lj_radius)
        for param in sfxn._param_db.scoring.ljlk.atom_type_parameters
    }

    all_coords = []
    all_is_target = []
    all_is_binder = []
    all_radii = []
    all_frames = []
    polar_heavy = []  # (flat_heavy_idx, is_binder, [flat_polar_h_indices])
    all_don_pairs = []  # (flat_d, flat_h, blk)
    all_accs = []  # (flat_a, [flat_base_indices], blk)

    for blk in range(n_blocks):
        bt_id = int(block_type_ind[blk])
        if bt_id < 0:
            continue
        is_a = bool(mask_a_np[blk])
        is_b = bool(mask_b_np[blk])
        if not (is_a or is_b):
            continue
        bt = _resolve_block_type(pose_stack, active_block_types, block_type_ind, blk)
        offset = int(block_coord_offset[blk])
        res_coords = coords_np[offset : offset + bt.n_atoms]
        res_frame = _compute_residue_local_frame(bt, res_coords)

        loc_to_flat = {}
        for loc, atom in enumerate(bt.atoms):
            xyz = res_coords[loc]
            if not np.all(np.isfinite(xyz)):
                continue
            fi = len(all_coords)
            loc_to_flat[loc] = fi
            all_coords.append(xyz)
            all_is_target.append(is_a)
            all_is_binder.append(is_b)
            all_radii.append(lj_radii_by_type.get(atom.atom_type, 1.70))
            all_frames.append(res_frame)

        don_pairs, acc_info = _get_block_type_hbond_topology(bt, topo_cache)

        don_to_hs = {}
        for d_idx, h_idx in don_pairs:
            fd = loc_to_flat.get(d_idx)
            fh = loc_to_flat.get(h_idx)
            if fd is not None and fh is not None:
                all_don_pairs.append((fd, fh, blk))
                don_to_hs.setdefault(fd, []).append(fh)
        acc_set = set()
        for a_idx, base_inds in acc_info:
            fa = loc_to_flat.get(a_idx)
            if fa is not None:
                fbases = [
                    loc_to_flat[b_idx]
                    for b_idx in base_inds
                    if b_idx in loc_to_flat
                ]
                all_accs.append((fa, fbases, blk))
                acc_set.add(fa)
        for fhvy in sorted(set(don_to_hs.keys()) | acc_set):
            polar_heavy.append((fhvy, is_b, don_to_hs.get(fhvy, [])))

    if not all_coords or not polar_heavy:
        return 0

    all_coords_np = np.asarray(all_coords, dtype=np.float64)
    target_atom_mask = np.asarray(all_is_target, dtype=bool)
    binder_atom_mask = np.asarray(all_is_binder, dtype=bool)
    all_radii_np = np.asarray(all_radii, dtype=np.float64)

    if not bool(np.any(target_atom_mask)) or not bool(np.any(binder_atom_mask)):
        return 0

    # 1. Identify all satisfied polar heavy atoms in the bound complex (intra- or inter-chain).
    satisfied_heavy = set()
    if all_don_pairs and all_accs:
        don_h_coords = all_coords_np[[fh for _, fh, _ in all_don_pairs]]
        acc_coords = all_coords_np[[fa for fa, _, _ in all_accs]]
        # Process donor hydrogens in chunks to bound peak memory on very large complexes.
        chunk_size = 512
        for start in range(0, len(all_don_pairs), chunk_size):
            end = min(start + chunk_size, len(all_don_pairs))
            diff = don_h_coords[start:end, None, :] - acc_coords[None, :, :]
            dist2 = np.sum(diff * diff, axis=-1)
            ii, jj = np.where(dist2 < (2.65 * 2.65))
            for rel_i, j in zip(ii, jj):
                fd, fh, blk_d = all_don_pairs[start + int(rel_i)]
                fa, fbases, blk_a = all_accs[int(j)]
                # Rosetta beta_nov16 defaults to exclude_intra_res_protein=true in HBondSet;
                # empirical 101-complex calibration confirms excluding blk_d == blk_a matches
                # PyRosetta better (MAE 0.257 vs 0.267, r 0.911 vs 0.907).
                if blk_d == blk_a:
                    continue
                base_coords = all_coords_np[fbases] if fbases else None
                if _is_valid_hbond_geometry(
                    all_coords_np[fd],
                    all_coords_np[fh],
                    all_coords_np[fa],
                    base_coords=base_coords,
                    d_ha_max=2.65,
                    d_da_max=3.60,
                    cos_dha_max=-0.45,
                    cos_bah_max=-0.05,
                ):
                    satisfied_heavy.add(fd)
                    satisfied_heavy.add(fa)

    # 2. Restrict burial checks to unsatisfied polar heavy atoms near the partner chain.
    target_coords = all_coords_np[target_atom_mask]
    binder_coords = all_coords_np[binder_atom_mask]
    iface_r2 = float(interface_radius) ** 2

    unsat_candidates = []
    bound_query_set = set()
    for fhvy, is_binder, fhs in polar_heavy:
        if fhvy in satisfied_heavy:
            continue
        partner_coords = target_coords if is_binder else binder_coords
        d_vec = partner_coords - all_coords_np[fhvy]
        if float(np.min(np.sum(d_vec * d_vec, axis=-1))) < iface_r2:
            unsat_candidates.append((fhvy, is_binder, fhs))
            bound_query_set.add(fhvy)
            for fh in fhs:
                bound_query_set.add(fh)

    if not unsat_candidates:
        return 0

    # 3. Compute bound SASA for unsatisfied interface polar atoms (heavy + attached polar H).
    bound_query = sorted(bound_query_set)
    sasa_bound_arr = _compute_atomic_sasa(
        bound_query,
        all_coords_np,
        all_radii_np,
        probe_radius=probe_radius,
        occluder_mask=None,
        frames=all_frames,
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
            frames=all_frames,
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
            frames=all_frames,
        )
        for fi, val in zip(q_binder, s_binder):
            sasa_apo_map[fi] = float(val)

    unsat_count = 0
    for fhvy, _is_binder, fhs in buried_in_bound:
        s_apo = float(sasa_apo_map[fhvy]) + sum(float(sasa_apo_map[fh]) for fh in fhs)
        if s_apo >= burial_cutoff_apo:
            unsat_count += 1

    return int(unsat_count)


def _find_interchain_covalent_links(pose_stack, mask_a, mask_b):
    """Return sorted list of ``(blk_a, blk_b)`` covalent connections crossing ``mask_a <-> mask_b``."""
    inter_conns = getattr(pose_stack, "inter_residue_connections", None)
    if inter_conns is None:
        return []
    partners = inter_conns[0, :, :, 0].detach().cpu().numpy()
    ma_np = mask_a[0].detach().cpu().numpy()
    mb_np = mask_b[0].detach().cpu().numpy()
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


def _interface_residue_masks(pair_total, mask_a, mask_b, threshold=0.05):
    """Return ``(if_a, if_b)`` boolean masks over ``mask_a``/``mask_b`` residues with cross-energy > threshold."""
    pair0 = pair_total[0]
    a_mask = mask_a[0]
    b_mask = mask_b[0]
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

        e_target = float(
            sfxn.render_whole_pose_scoring_module(ps_target)(ps_target.coords).sum().item()
        )
        e_binder = float(
            sfxn.render_whole_pose_scoring_module(ps_binder)(ps_binder.coords).sum().item()
        )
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

    sep_scorer = sfxn.render_whole_pose_scoring_module(sep_pose)
    e_sep = float(sep_scorer(sep_pose.coords).sum().item())
    return float(e_bound - e_sep), e_sep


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

        relaxed_pose = tmol.fast_relax(
            pose_stack,
            sfxn,
            minimizer=minimizer,
            num_repeats=int(num_repeats),
            ramp_constraints=bool(constrain_coords),
            verbose=bool(verbose),
        )
    finally:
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
):
    """Relax ``input_pdb`` via tmol FastRelax (KinematicRelaxMinimizer) and save ``output_pdb``."""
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


def run_tmol_relax_batch(
    input_pdbs,
    output_pdbs,
    num_repeats=1,
    constrain_coords=True,
    constraint_weight=1.0,
    device=None,
    verbose=False,
):
    """Relax a batch of PDBs together in one vectorized tmol PoseStack."""
    if len(input_pdbs) != len(output_pdbs):
        raise ValueError(
            f"Mismatched batch lengths: {len(input_pdbs)} inputs vs {len(output_pdbs)} outputs"
        )
    if not input_pdbs:
        raise ValueError("input_pdbs must not be empty")
    if len(input_pdbs) == 1:
        res = run_tmol_relax(
            input_pdbs[0],
            output_pdbs[0],
            num_repeats=num_repeats,
            constrain_coords=constrain_coords,
            constraint_weight=constraint_weight,
            device=device,
            verbose=verbose,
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

    t0 = time.perf_counter()
    torch_device = select_tmol_device(device)
    single_poses = [tmol.pose_stack_from_file(str(p), torch_device) for p in input_pdbs]
    batch_pose = PoseStackBuilder.from_poses(single_poses, torch_device)
    sfxn = _get_clean_beta2016_score_function(torch_device)

    relaxed_batch, initial_energies, final_energies, _ = _run_fast_relax_stack(
        batch_pose,
        sfxn,
        num_repeats=num_repeats,
        constrain_coords=constrain_coords,
        constraint_weight=constraint_weight,
        verbose=verbose,
    )

    for idx, out_pdb in enumerate(output_pdbs):
        tmol.file_from_pose_stack(relaxed_batch.split(idx), str(out_pdb), format="pdb")

    elapsed = time.perf_counter() - t0
    return {
        "device": torch_device.type,
        "mps_offload": torch_device.type == "cpu" and mps_offload_active(),
        "minimizer_type": "kinematic",
        "num_repeats": int(num_repeats),
        "n_poses": len(input_pdbs),
        "initial_energies": initial_energies,
        "final_energies": final_energies,
        "relax_seconds": elapsed,
    }


def run_tmol_score(
    pdb_file,
    binder_chain="B",
    target_chain="A",
    pack_separated=True,
    hbond_energy_cutoff=-0.1,
    device=None,
    seed=0,
):
    """Score binder energy, separated interface dG, interface H-bonds, and buried unsat H-bonds via tmol."""
    t0 = time.perf_counter()
    torch_device = select_tmol_device(device)
    pose_stack = tmol.pose_stack_from_file(
        str(pdb_file),
        torch_device,
        no_optH=True,
        packer_seed=int(seed),
    )
    sfxn = _get_clean_beta2016_score_function(torch_device)

    e_bound = float(
        sfxn.render_whole_pose_scoring_module(pose_stack)(pose_stack.coords).sum().item()
    )
    if not math.isfinite(e_bound):
        raise RuntimeError(f"Non-finite tmol complex score: {e_bound}")

    bpm = sfxn.render_block_pair_scoring_module(pose_stack)
    pair_terms = bpm(pose_stack.coords, sum_terms=False, apply_weights=True)
    pair_total = pair_terms.sum(dim=0)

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
            torch_device=torch_device,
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

    elapsed = time.perf_counter() - t0
    return {
        "device": torch_device.type,
        "mps_offload": torch_device.type == "cpu" and mps_offload_active(),
        "bound_energy": e_bound,
        "separated_energy": e_sep,
        "binder_score": binder_score,
        "interface_dG": interface_dG,
        "interface_interface_hbonds": interface_hbonds,
        "interface_delta_unsat_hbonds": int(interface_delta_unsat_hbonds),
        "interchain_covalent_links": len(interchain_links),
        "score_seconds": elapsed,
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
    """Collect unreachable tensors and empty CUDA/MPS allocator caches between jobs."""
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    elif hasattr(torch, "mps") and torch.backends.mps.is_available():
        torch.mps.empty_cache()


def _handle_serve_request(req):
    cmd = req.get("cmd")
    if cmd == "ping":
        return {"ok": True, "result": {"pid": os.getpid(), "status": "ready"}}
    if cmd == "check":
        return {
            "ok": True,
            "result": run_tmol_check(pdb_file=req.get("pdb"), device=req.get("device")),
        }
    if cmd == "relax":
        try:
            res = run_tmol_relax(
                input_pdb=req["input"],
                output_pdb=req["output"],
                num_repeats=req.get("num_repeats", 1),
                constrain_coords=req.get("constrain_coords", True),
                constraint_weight=req.get("constraint_weight", 1.0),
                device=req.get("device"),
                verbose=req.get("verbose", False),
            )
            return {"ok": True, "result": res}
        finally:
            _release_device_cache()
    if cmd == "relax_batch":
        try:
            res = run_tmol_relax_batch(
                input_pdbs=req["inputs"],
                output_pdbs=req["outputs"],
                num_repeats=req.get("num_repeats", 1),
                constrain_coords=req.get("constrain_coords", True),
                constraint_weight=req.get("constraint_weight", 1.0),
                device=req.get("device"),
                verbose=req.get("verbose", False),
            )
            return {"ok": True, "result": res}
        finally:
            _release_device_cache()
    if cmd == "score":
        try:
            res = run_tmol_score(
                pdb_file=req["input"],
                binder_chain=req.get("binder_chain", "B"),
                target_chain=req.get("target_chain", "A"),
                pack_separated=req.get("pack_separated", True),
                hbond_energy_cutoff=req.get("hbond_cutoff", -0.1),
                device=req.get("device"),
                seed=req.get("seed", 0),
            )
            return {"ok": True, "result": res}
        finally:
            _release_device_cache()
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
    p_relax.add_argument("--verbose", action="store_true")
    p_relax.add_argument("--result-json", required=True)

    p_relax_batch = subparsers.add_parser("relax-batch")
    p_relax_batch.add_argument("--inputs", nargs="+", required=True)
    p_relax_batch.add_argument("--outputs", nargs="+", required=True)
    p_relax_batch.add_argument("--num-repeats", type=int, default=1)
    p_relax_batch.add_argument("--no-constrain-coords", action="store_true")
    p_relax_batch.add_argument("--constraint-weight", type=float, default=1.0)
    p_relax_batch.add_argument("--device", default=None)
    p_relax_batch.add_argument("--verbose", action="store_true")
    p_relax_batch.add_argument("--result-json", required=True)

    p_score = subparsers.add_parser("score")
    p_score.add_argument("--input", required=True)
    p_score.add_argument("--binder-chain", default="B")
    p_score.add_argument("--target-chain", default="A")
    p_score.add_argument("--no-pack-separated", action="store_true")
    p_score.add_argument("--hbond-cutoff", type=float, default=-0.1)
    p_score.add_argument("--device", default=None)
    p_score.add_argument("--seed", type=int, default=0)
    p_score.add_argument("--result-json", required=True)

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
