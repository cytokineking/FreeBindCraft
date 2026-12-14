"""Phase 0 unit, parity, IPC, thread-safety, and async-overlap tests for tmol."""
from __future__ import annotations

import ast
import concurrent.futures
import contextlib
import copy
import functools
import gc
import importlib.util
import io
import math
import os
from pathlib import Path
import sys
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import warnings
import zipfile

import numpy as np
from Bio.PDB import Chain, PDBIO, PDBParser
from Bio.PDB.Polypeptide import is_aa

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

# Defer full `functions` package imports (which pull matplotlib/openmm/freesasa) so
# isolated `tmol-venv` environments on Linux CUDA can import this module and execute
# `VectorizedSasaAndBatchScoringParityTests` directly against `functions/tmol_worker.py`.
try:
    from functions import (
        campaign_state,
        generic_utils,
        pr_alternative_utils,
        pyrosetta_utils,
        telemetry_utils,
        tmol_utils,
    )

    _HAS_FULL_FUNCTIONS = True
except ImportError:
    campaign_state = None
    generic_utils = None
    pr_alternative_utils = None
    pyrosetta_utils = None
    telemetry_utils = None
    tmol_utils = None
    _HAS_FULL_FUNCTIONS = False

PDL1_PYROSETTA_ZIP = ROOT / "performance_data/pdl1_miniprotein/PDL1-pyrosetta.zip"
PDL1_SAMPLE_MEMBER = "3_PDL1_l66_s627125_mpnn8_model1.pdb"
EXAMPLE_UBQ = ROOT / "example/ubiquitin_1ubq.pdb"

_TMOL_WORKER_MOD = None


def _load_tmol_worker():
    """Load ``functions/tmol_worker.py`` standalone without importing ``functions/__init__.py``."""
    global _TMOL_WORKER_MOD
    if _TMOL_WORKER_MOD is None:
        worker_path = ROOT / "functions" / "tmol_worker.py"
        spec = importlib.util.spec_from_file_location("_phase0_tmol_worker", worker_path)
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _TMOL_WORKER_MOD = mod
    return _TMOL_WORKER_MOD


def _extract_sample_pdb(dest_dir: Path, filename: str = PDL1_SAMPLE_MEMBER) -> Path:
    dest = dest_dir / filename
    with zipfile.ZipFile(PDL1_PYROSETTA_ZIP) as archive:
        dest.write_bytes(archive.read(PDL1_SAMPLE_MEMBER))
    return dest


def _reference_sphere_area(qc, rq, frame, sphere_pts, nc, nr2, neighbor_order, full_area):
    """Exact pre-Phase-0 reference implementation of ``_sphere_area``."""
    pts = qc + rq * (sphere_pts @ frame.T)
    alive_idx = np.arange(sphere_pts.shape[0])
    for j in neighbor_order:
        if alive_idx.size == 0:
            return 0.0
        dv = pts[alive_idx] - nc[j]
        keep = np.sum(dv * dv, axis=-1) >= nr2[j]
        alive_idx = alive_idx[keep]
    return (float(alive_idx.size) / float(sphere_pts.shape[0])) * full_area


def _reference_compute_atomic_sasa(
    query_indices, coords, radii, probe_radius=1.1, occluder_mask=None, frames=None
):
    """Exact pre-Phase-0 reference implementation of ``_compute_atomic_sasa``."""
    tmol_worker = _load_tmol_worker()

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
    id_frame = np.eye(3, dtype=np.float64)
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
        order = np.argsort(dist2[nbrs])
        frame = frames[qi] if frames is not None else id_frame
        area_c = _reference_sphere_area(
            qc, rq, frame, tmol_worker._SASA_SPHERE_COARSE, nc, nr2, order, full_area
        )
        if area_c >= 2.0:
            out[idx] = area_c
            continue
        out[idx] = _reference_sphere_area(
            qc, rq, frame, tmol_worker._SASA_SPHERE_FINE, nc, nr2, order, full_area
        )
    return out


def _strip_nterm_amide_h(residue):
    if "H" in residue:
        residue.detach_child("H")


def _make_disulfide_pdb(src_pdb: Path, out_pdb: Path, *, long_split: bool = False) -> Path:
    """Create a 2-chain complex crossing PD-L1's native CYD(23)-CYD(97) disulfide."""
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("ss", str(src_pdb))
    model = struct[0]
    res_a = [r for r in model["A"] if is_aa(r, standard=True)]
    del model["B"]
    if long_split:
        seg_a = res_a[:58]
        seg_b = res_a[58:]
    else:
        seg_a = res_a[15:34]
        seg_b = res_a[87:106]
    _strip_nterm_amide_h(seg_a[0])
    _strip_nterm_amide_h(seg_b[0])
    for r in list(model["A"]):
        model["A"].detach_child(r.id)
    for idx, r in enumerate(seg_a, start=1):
        r.id = (" ", idx, " ")
        model["A"].add(r)
    ch_b = Chain.Chain("B")
    for idx, r in enumerate(seg_b, start=1):
        r.id = (" ", idx, " ")
        ch_b.add(r)
    model.add(ch_b)
    io_obj = PDBIO()
    io_obj.set_structure(struct)
    io_obj.save(str(out_pdb))
    return out_pdb


def _make_cropped_complex_pdb(
    src_pdb: Path,
    out_pdb: Path,
    *,
    a_slice: slice = slice(25, 70),
    b_slice: slice = slice(0, 40),
    shift: tuple[float, float, float] = (0.0, 0.0, 0.0),
) -> Path:
    """Create a shorter 2-chain complex preserving a genuine repackable A-B interface."""
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("crop", str(src_pdb))
    model = struct[0]
    res_a = [r for r in model["A"] if is_aa(r, standard=True)][a_slice]
    res_b = [r for r in model["B"] if is_aa(r, standard=True)][b_slice]
    _strip_nterm_amide_h(res_a[0])
    _strip_nterm_amide_h(res_b[0])
    for cid, keep in (("A", res_a), ("B", res_b)):
        for r in list(model[cid]):
            model[cid].detach_child(r.id)
        for idx, r in enumerate(keep, start=1):
            r.id = (" ", idx, " ")
            model[cid].add(r)
    if any(shift):
        offset = np.asarray(shift, dtype=np.float64)
        for atom in struct.get_atoms():
            atom.set_coord(np.asarray(atom.get_coord(), dtype=np.float64) + offset)
    io_obj = PDBIO()
    io_obj.set_structure(struct)
    io_obj.save(str(out_pdb))
    return out_pdb


@unittest.skipUnless(importlib.util.find_spec("tmol") is not None, "tmol not importable in current Python")
class VectorizedSasaAndBatchScoringParityTests(unittest.TestCase):
    """Standalone worker tests runnable in isolated ``tmol-venv`` without matplotlib/jax."""

    def test_vectorized_sphere_area_and_sasa_exact_parity_including_exact_boundary(self):
        import torch
        import tmol

        tmol_worker = _load_tmol_worker()

        # Verify dead duplicate helper was eliminated in favor of a single canonical SASA engine.
        self.assertFalse(hasattr(tmol_worker, "_sphere_area_from_patches"))

        # 1. Adversarial exact-radius boundary test: place a neighbor so specific sphere points
        # sit at exact Euclidean distance == nr (testing <=1e-10 exact boundary disambiguation).
        rng = np.random.default_rng(12345)
        q_mat, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        if np.linalg.det(q_mat) < 0:
            q_mat[:, 0] = -q_mat[:, 0]
        qc = np.array([12.34, -5.67, 8.91], dtype=np.float64)
        rq = 2.65
        nr = 2.80
        full_area = 4.0 * np.pi * rq * rq
        for sphere in (tmol_worker._SASA_SPHERE_COARSE, tmol_worker._SASA_SPHERE_FINE):
            pts = qc + rq * (sphere @ q_mat.T)
            nc_list = []
            for p_idx in (0, 17, 73, sphere.shape[0] - 1):
                dir_v = rng.normal(size=3)
                dir_v /= np.linalg.norm(dir_v)
                nc_list.append(pts[p_idx] + nr * dir_v)
            for _ in range(8):
                dir_v = rng.normal(size=3)
                dir_v /= np.linalg.norm(dir_v)
                nc_list.append(qc + rng.uniform(2.0, 4.2) * dir_v)
            nc = np.asarray(nc_list, dtype=np.float64)
            nr2 = np.full(nc.shape[0], nr * nr, dtype=np.float64)
            order = np.argsort(np.sum((nc - qc) ** 2, axis=-1))

            ref = _reference_sphere_area(qc, rq, q_mat, sphere, nc, nr2, order, full_area)
            vec = tmol_worker._sphere_area(qc, rq, q_mat, sphere, nc, nr2, order, full_area)
            self.assertEqual(vec, ref, f"sphere n={sphere.shape[0]}: vec={vec} ref={ref}")

        # 2. Real PDL1 complex: verify every polar atom SASA matches reference bit-for-bit,
        # including under tiny scratch budget that forces adaptive pair-count sub-chunking.
        with tempfile.TemporaryDirectory() as tmp:
            src_pdb = _extract_sample_pdb(Path(tmp))
            ps = tmol.pose_stack_from_file(
                str(src_pdb), torch.device("cpu"), no_optH=True, packer_seed=0
            )
            sfxn = tmol_worker._get_clean_beta2016_score_function(torch.device("cpu"))
            sfxn.render_block_pair_scoring_module(ps)

            coords_np = np.asarray(ps.coords[0].detach().cpu().numpy(), dtype=np.float64)
            bti = ps.block_type_ind[0].detach().cpu().numpy()
            bco = ps.block_coord_offset[0].detach().cpu().numpy()
            lj_radii = {
                p.name: float(p.lj_radius)
                for p in sfxn._param_db.scoring.ljlk.atom_type_parameters
            }
            all_coords, all_radii, all_frames = [], [], []
            for blk in range(len(bti)):
                bt = ps.block_type(0, blk)
                off = int(bco[blk])
                rc = coords_np[off : off + bt.n_atoms]
                fr = tmol_worker._compute_residue_local_frame(bt, rc)
                for loc, atom in enumerate(bt.atoms):
                    if np.all(np.isfinite(rc[loc])):
                        all_coords.append(rc[loc])
                        all_radii.append(lj_radii.get(atom.atom_type, 1.70))
                        all_frames.append(fr)
            coords_arr = np.asarray(all_coords, dtype=np.float64)
            radii_arr = np.asarray(all_radii, dtype=np.float64)
            frames_arr = np.asarray(all_frames, dtype=np.float64)
            query = list(range(0, len(coords_arr), 7))

            ref_sasa = _reference_compute_atomic_sasa(
                query, coords_arr, radii_arr, probe_radius=1.1, frames=all_frames
            )
            vec_sasa = tmol_worker._compute_atomic_sasa(
                query, coords_arr, radii_arr, probe_radius=1.1, frames=frames_arr
            )
            self.assertLessEqual(float(np.max(np.abs(vec_sasa - ref_sasa))), 1e-12)

            # Adaptive neighbor-pair sub-chunking under tight scratch budget must stay bit-exact.
            vec_tight = tmol_worker._compute_atomic_sasa(
                query[:40],
                coords_arr,
                radii_arr,
                probe_radius=1.1,
                frames=frames_arr,
                max_scratch_bytes=16 * 1024,
            )
            self.assertLessEqual(float(np.max(np.abs(vec_tight - ref_sasa[:40]))), 1e-12)

            # Also verify list-of-frames, frames=None, and zero-radius query handling.
            vec_list_frames = tmol_worker._compute_atomic_sasa(
                query[:25], coords_arr, radii_arr, probe_radius=1.1, frames=all_frames
            )
            self.assertLessEqual(float(np.max(np.abs(vec_list_frames - ref_sasa[:25]))), 1e-12)

            radii_with_zero = radii_arr.copy()
            radii_with_zero[query[0]] = 0.0
            s_zero = tmol_worker._compute_atomic_sasa(
                query[:5], coords_arr, radii_with_zero, probe_radius=1.1, frames=None
            )
            self.assertEqual(s_zero[0], 0.0)

    def test_exact_two_sphere_sasa_tie_breaker_across_burial_cutoff(self):
        """Exact two-sphere fine-grid tie must match np.sum(dv*dv) across the 0.01 A^2 cutoff."""
        tmol_worker = _load_tmol_worker()
        sphere = tmol_worker._SASA_SPHERE_FINE
        rq = 2.5
        probe = 1.1
        pts = rq * sphere

        # Construct a deterministic 2-sphere fine-grid geometry where point 0 is strictly
        # exposed and point 1 sits on the exact float64 tie where sum(dv*dv) < nr2 <= einsum.
        # On rq=2.5, 1 exposed point = 0.00958738 A^2 (< 0.01 buried) while 2 points =
        # 0.01917476 A^2 (>= 0.01 exposed).
        nc = -3.7 * sphere[0]
        r0_occ = 5.099129331905512
        nr2 = (r0_occ + probe) ** 2
        dv_all = pts - nc
        d2_sum = np.sum(dv_all * dv_all, axis=-1)
        d2_ein = np.einsum("ij,ij->i", dv_all, dv_all)

        # Fallback dynamic search if BLAS/CPU architecture changes FMA rounding.
        if not (int(np.count_nonzero(d2_sum >= nr2)) == 1 and int(np.count_nonzero(d2_ein >= nr2)) == 2):
            found = None
            for k in range(50):
                for d_i in range(10, 60):
                    cand_nc = -(d_i * 0.1) * sphere[k]
                    dv_c = pts - cand_nc
                    ds = np.sum(dv_c * dv_c, axis=-1)
                    de = np.einsum("ij,ij->i", dv_c, dv_c)
                    ord_idx = np.argsort(-ds)
                    t0, t1, t2 = ord_idx[0], ord_idx[1], ord_idx[2]
                    if ds[t0] > ds[t1] > ds[t2] and ds[t1] < de[t1]:
                        nr_p = float(np.sqrt(de[t1]))
                        for cand_r0 in (
                            nr_p - probe,
                            float(np.nextafter(nr_p - probe, np.inf)),
                            float(np.nextafter(nr_p - probe, -np.inf)),
                        ):
                            c_nr2 = (cand_r0 + probe) ** 2
                            if ds[t1] < c_nr2 <= de[t1]:
                                found = (cand_nc, cand_r0, c_nr2)
                                break
                    if found is not None:
                        break
                if found is not None:
                    break
            if found is not None:
                nc, r0_occ, nr2 = found

        coords = np.array([[0.0, 0.0, 0.0], nc], dtype=np.float64)
        radii = np.array([rq - probe, r0_occ], dtype=np.float64)
        full_area = 4.0 * np.pi * rq * rq

        ref = _reference_compute_atomic_sasa([0], coords, radii, probe_radius=probe)[0]
        got_batch = tmol_worker._compute_atomic_sasa([0], coords, radii, probe_radius=probe)[0]
        got_sphere = tmol_worker._sphere_area(
            coords[0], rq, np.eye(3, dtype=np.float64), sphere,
            coords[1:2], np.array([nr2], dtype=np.float64), np.array([0]), full_area,
        )
        self.assertEqual(got_batch, ref)
        self.assertEqual(got_sphere, ref)
        self.assertAlmostEqual(ref, full_area / 8192.0, places=12)
        self.assertLess(got_batch, 0.01)

    def test_mixed_length_disulfide_batch_longest_covalent_and_accurate_timer(self):
        """Longest pose covalent + shorter pose repackable interface must not crash PackerTask."""
        import torch
        import tmol

        tmol_worker = _load_tmol_worker()

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src_pdb = _extract_sample_pdb(tmp_path, "full.pdb")
            long_ss_pdb = _make_disulfide_pdb(
                src_pdb, tmp_path / "long_disulfide.pdb", long_split=True
            )
            short_norm_pdb = _make_cropped_complex_pdb(
                src_pdb, tmp_path / "short_normal.pdb", a_slice=slice(25, 70), b_slice=slice(0, 40)
            )
            short_norm_2 = _make_cropped_complex_pdb(
                src_pdb,
                tmp_path / "short_normal_2.pdb",
                a_slice=slice(25, 65),
                b_slice=slice(0, 38),
                shift=(8.0, -5.0, 3.0),
            )

            # Confirm preconditions: covalent pose is strictly longer than both normal poses.
            ps_ss = tmol.pose_stack_from_file(str(long_ss_pdb), torch.device("cpu"), no_optH=True, packer_seed=0)
            ps_sh1 = tmol.pose_stack_from_file(str(short_norm_pdb), torch.device("cpu"), no_optH=True, packer_seed=0)
            ps_sh2 = tmol.pose_stack_from_file(str(short_norm_2), torch.device("cpu"), no_optH=True, packer_seed=0)
            self.assertGreater(ps_ss.max_n_blocks, ps_sh1.max_n_blocks)
            self.assertGreater(ps_ss.max_n_blocks, ps_sh2.max_n_blocks)
            ma_ss, mb_ss = tmol_worker._resolve_chain_masks(ps_ss)
            self.assertGreaterEqual(len(tmol_worker._find_interchain_covalent_links(ps_ss, ma_ss, mb_ss)), 1)

            batch_paths = [str(long_ss_pdb), str(short_norm_pdb), str(short_norm_2)]
            # 1. Deterministic no-pack exact parity (0.0001 REU tolerance across all widths).
            serial_nopack = [
                tmol_worker.run_tmol_score(p, device="cpu", seed=0, pack_separated=False)
                for p in batch_paths
            ]
            batched_nopack = tmol_worker.run_tmol_score_batch(
                batch_paths, device="cpu", seed=0, pack_separated=False, max_batch_size=4
            )
            for idx, (s_res, b_res) in enumerate(zip(serial_nopack, batched_nopack["results"])):
                with self.subTest(mode="no_pack", pose_idx=idx):
                    self.assertAlmostEqual(b_res["bound_energy"], s_res["bound_energy"], delta=1e-3)
                    self.assertAlmostEqual(b_res["binder_score"], s_res["binder_score"], delta=1e-3)
                    self.assertAlmostEqual(b_res["interface_dG"], s_res["interface_dG"], delta=1e-3)

            # 2. Full pack_separated=True parity (exercises PackerTask on shrunk normal-pose subset!).
            serial = [
                tmol_worker.run_tmol_score(p, device="cpu", seed=0, pack_separated=True)
                for p in batch_paths
            ]
            # Ensure the shorter poses actually exercise separated interface repacking.
            self.assertLess(serial[1]["interface_dG"], -5.0)
            self.assertLess(serial[2]["interface_dG"], -5.0)

            batched = tmol_worker.run_tmol_score_batch(
                batch_paths, device="cpu", seed=0, pack_separated=True, max_batch_size=4
            )
            self.assertEqual(batched["n_poses"], 3)
            self.assertEqual(len(batched["results"]), 3)
            dg_tol = 0.05 if batched.get("mps_offload") else 0.75
            for idx, (s_res, b_res) in enumerate(zip(serial, batched["results"])):
                with self.subTest(mode="pack", pose_idx=idx):
                    self.assertEqual(
                        b_res["interface_interface_hbonds"], s_res["interface_interface_hbonds"]
                    )
                    self.assertEqual(
                        b_res["interface_delta_unsat_hbonds"], s_res["interface_delta_unsat_hbonds"]
                    )
                    self.assertEqual(
                        b_res["interchain_covalent_links"], s_res["interchain_covalent_links"]
                    )
                    self.assertAlmostEqual(b_res["binder_score"], s_res["binder_score"], delta=0.05)
                    self.assertAlmostEqual(b_res["interface_dG"], s_res["interface_dG"], delta=dg_tol)

            # Verify per-pose score_seconds timer finishes AFTER H-bond and buried-unsat evaluation.
            orig_unsat = tmol_worker._count_buried_unsat_hbonds

            def _slow_unsat(*a, **k):
                time.sleep(0.06)
                return orig_unsat(*a, **k)

            with patch.object(tmol_worker, "_count_buried_unsat_hbonds", side_effect=_slow_unsat):
                timed_batch = tmol_worker.run_tmol_score_batch(
                    [str(short_norm_pdb), str(short_norm_2)],
                    device="cpu",
                    seed=0,
                    max_batch_size=2,
                )
            for r in timed_batch["results"]:
                self.assertGreaterEqual(r["score_seconds"], 0.055)
            self.assertGreaterEqual(
                sum(r["score_seconds"] for r in timed_batch["results"]),
                0.115,
            )

    def test_run_tmol_score_batch_chunking_and_validation(self):
        tmol_worker = _load_tmol_worker()

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            pdb1 = _extract_sample_pdb(tmp_path, "pose1.pdb")
            pdb2 = _extract_sample_pdb(tmp_path, "pose2.pdb")
            ss_pdb = _make_disulfide_pdb(pdb1, tmp_path / "pose_disulfide.pdb")

            # Rotate pose2 to ensure distinct coordinates in the same batch.
            parser = PDBParser(QUIET=True)
            rng = np.random.default_rng(99)
            q_mat, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            if np.linalg.det(q_mat) < 0:
                q_mat[:, 0] = -q_mat[:, 0]
            struct = parser.get_structure("p2", str(pdb2))
            for atom in struct.get_atoms():
                atom.set_coord(
                    (q_mat @ np.asarray(atom.get_coord(), dtype=np.float64))
                    + np.array([15.0, -8.0, 4.0])
                )
            io_obj = PDBIO()
            io_obj.set_structure(struct)
            io_obj.save(str(pdb2))

            batch_paths = [str(pdb1), str(ss_pdb), str(pdb2), str(pdb1), str(pdb2)]
            # Deterministic non-repacked batch matches serial to 1e-3 REU on every pose.
            serial_nopack = [
                tmol_worker.run_tmol_score(p, device="cpu", seed=0, pack_separated=False)
                for p in batch_paths
            ]
            batched_nopack = tmol_worker.run_tmol_score_batch(
                batch_paths, device="cpu", seed=0, pack_separated=False, max_batch_size=2
            )
            for idx, (s_res, b_res) in enumerate(zip(serial_nopack, batched_nopack["results"])):
                with self.subTest(mode="no_pack", pose_idx=idx):
                    self.assertAlmostEqual(b_res["bound_energy"], s_res["bound_energy"], delta=1e-3)
                    self.assertAlmostEqual(b_res["binder_score"], s_res["binder_score"], delta=1e-3)
                    self.assertAlmostEqual(b_res["interface_dG"], s_res["interface_dG"], delta=1e-3)

            serial = [
                tmol_worker.run_tmol_score(p, device="cpu", seed=0, pack_separated=True)
                for p in batch_paths
            ]
            batched = tmol_worker.run_tmol_score_batch(
                batch_paths, device="cpu", seed=0, pack_separated=True, max_batch_size=2
            )
            self.assertEqual(batched["n_poses"], 5)
            self.assertEqual(len(batched["results"]), 5)
            # Note: CPU-only tmol.pack_rotamers uses per-pose Philox lane offsets
            # (unit = pose_idx * n_traj + traj) with fewer SA trajectories than MPS/CUDA,
            # allowing small ~0.4 REU rotamer SA differences on pose_idx > 0 within a chunk.
            dg_tol = 0.05 if batched.get("mps_offload") else 0.75
            for idx, (s_res, b_res) in enumerate(zip(serial, batched["results"])):
                with self.subTest(mode="pack", pose_idx=idx):
                    self.assertEqual(
                        b_res["interface_interface_hbonds"], s_res["interface_interface_hbonds"]
                    )
                    self.assertEqual(
                        b_res["interface_delta_unsat_hbonds"], s_res["interface_delta_unsat_hbonds"]
                    )
                    self.assertEqual(
                        b_res["interchain_covalent_links"], s_res["interchain_covalent_links"]
                    )
                    self.assertAlmostEqual(b_res["bound_energy"], s_res["bound_energy"], delta=1e-3)
                    self.assertAlmostEqual(b_res["binder_score"], s_res["binder_score"], delta=0.05)
                    self.assertAlmostEqual(b_res["interface_dG"], s_res["interface_dG"], delta=dg_tol)

            with self.assertRaises(ValueError):
                tmol_worker.run_tmol_score_batch([])
            with self.assertRaises(ValueError):
                tmol_worker.run_tmol_score_batch([str(pdb1)], max_batch_size=0)

    def test_run_tmol_relax_batch_chunking_and_default_policy(self):
        """run_tmol_relax_batch chunks 5 poses with max_batch_size=2 and gates defaults by VRAM."""
        import torch

        tmol_worker = _load_tmol_worker()

        # 1. Verify hardware/env default chunking policy.
        clean_env = {
            k: v for k, v in os.environ.items() if k != "FREEBINDCRAFT_TMOL_RELAX_BATCH_SIZE"
        }
        cuda_dev = torch.device("cuda")
        cpu_dev = torch.device("cpu")
        with patch.dict(os.environ, clean_env, clear=True):
            with patch.object(tmol_worker, "_query_cuda_device_vram_gib", return_value=24.0):
                self.assertEqual(tmol_worker._resolve_relax_batch_size(cuda_dev), 2)
            with patch.object(tmol_worker, "_query_cuda_device_vram_gib", return_value=None):
                self.assertEqual(tmol_worker._resolve_relax_batch_size(cuda_dev), 2)
            with patch.object(tmol_worker, "_query_cuda_device_vram_gib", return_value=40.0):
                self.assertEqual(tmol_worker._resolve_relax_batch_size(cuda_dev), 4)
            with patch.object(tmol_worker, "_query_cuda_device_vram_gib", return_value=96.0):
                self.assertEqual(tmol_worker._resolve_relax_batch_size(cuda_dev), 8)
            with patch.object(tmol_worker.sys, "platform", "darwin"), \
                 patch.object(tmol_worker.platform, "machine", return_value="arm64"):
                self.assertEqual(tmol_worker._resolve_relax_batch_size(cpu_dev), 4)
            with patch.object(tmol_worker.sys, "platform", "linux"):
                self.assertEqual(tmol_worker._resolve_relax_batch_size(cpu_dev), 2)

        with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_RELAX_BATCH_SIZE": "3"}):
            self.assertEqual(tmol_worker._resolve_relax_batch_size(cuda_dev), 3)
            self.assertEqual(tmol_worker._resolve_relax_batch_size(cuda_dev, max_batch_size=2), 2)
        with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_RELAX_BATCH_SIZE": "0"}):
            with self.assertRaises(ValueError):
                tmol_worker._resolve_relax_batch_size(cpu_dev)

        # 2. End-to-end 5-pose chunking test (chunks of [2, 2, 1]) preserving exact ordering & schema.
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src = _extract_sample_pdb(tmp_path, "base.pdb")
            # Build 5 distinct tiny complexes with distinct chain lengths (8..12 residues) so
            # exact input->output ordering is directly verifiable by residue count on disk!
            in_pdbs = []
            out_pdbs = []
            expected_res_counts = []
            for idx in range(5):
                n_a = 4 + idx
                n_b = 4
                p_in = _make_cropped_complex_pdb(
                    src,
                    tmp_path / f"tiny_in_{idx}.pdb",
                    a_slice=slice(0, n_a),
                    b_slice=slice(0, n_b),
                    shift=(float(idx) * 2.0, 0.0, 0.0),
                )
                in_pdbs.append(str(p_in))
                out_pdbs.append(str(tmp_path / f"tiny_out_{idx}.pdb"))
                expected_res_counts.append(n_a + n_b)

            chunk_sizes = []
            orig_fast_relax = tmol_worker._run_fast_relax_stack

            def _spy_relax(pose_stack, *args, **kwargs):
                chunk_sizes.append(int(pose_stack.n_poses))
                return orig_fast_relax(pose_stack, *args, **kwargs)

            with patch.object(tmol_worker, "_run_fast_relax_stack", side_effect=_spy_relax):
                meta = tmol_worker.run_tmol_relax_batch(
                    in_pdbs,
                    out_pdbs,
                    device="cpu",
                    mps_offload=False,
                    max_batch_size=2,
                )

            self.assertEqual(chunk_sizes, [2, 2, 1])
            self.assertEqual(meta["device"], "cpu")
            self.assertEqual(meta["mps_offload"], False)
            self.assertEqual(meta["minimizer_type"], "kinematic")
            self.assertEqual(meta["num_repeats"], 1)
            self.assertEqual(meta["n_poses"], 5)
            self.assertEqual(len(meta["initial_energies"]), 5)
            self.assertEqual(len(meta["final_energies"]), 5)
            self.assertTrue(all(math.isfinite(e) for e in meta["initial_energies"]))
            self.assertTrue(all(math.isfinite(e) for e in meta["final_energies"]))
            self.assertGreater(meta["relax_seconds"], 0.0)

            parser = PDBParser(QUIET=True)
            for out_p, expected_n in zip(out_pdbs, expected_res_counts):
                self.assertTrue(Path(out_p).is_file())
                st = parser.get_structure("chk", out_p)
                got_n = sum(1 for ch in st[0] for r in ch if is_aa(r, standard=True))
                self.assertEqual(got_n, expected_n)

            with self.assertRaises(ValueError):
                tmol_worker.run_tmol_relax_batch(in_pdbs[:1], out_pdbs[:1], max_batch_size=0)


@unittest.skipUnless(
    _HAS_FULL_FUNCTIONS and tmol_utils is not None and tmol_utils.is_tmol_available(),
    "full BindCraft functions + tmol required for IPC parity tests",
)
class TmolIpcBatchScoringParityTests(unittest.TestCase):
    def setUp(self):
        self.addCleanup(tmol_utils.shutdown_tmol_worker)

    def test_persistent_and_oneshot_ipc_score_batch_and_parallel_alt_parity(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            pdb1 = _extract_sample_pdb(tmp_path, "pose1.pdb")
            pdb2 = _extract_sample_pdb(tmp_path, "pose2.pdb")

            single_ipc = tmol_utils.tmol_score_interface_subprocess(
                str(pdb1), binder_chain="B", fallback_to_alt=False, device="cpu", mps_offload=False
            )
            batch_serial_alt = tmol_utils.tmol_score_interface_batch_subprocess(
                [str(pdb1), str(pdb2)],
                binder_chain="B",
                fallback_to_alt=False,
                max_batch_size=2,
                device="cpu",
                mps_offload=False,
                alt_threads=1,
            )
            batch_par_alt = tmol_utils.tmol_score_interface_batch_subprocess(
                [str(pdb1), str(pdb2)],
                binder_chain="B",
                fallback_to_alt=False,
                max_batch_size=2,
                device="cpu",
                mps_offload=False,
                alt_threads=4,
            )
            self.assertEqual(len(batch_par_alt), 2)
            self.assertEqual(batch_par_alt, batch_serial_alt)
            self.assertEqual(
                batch_par_alt[0][0]["interface_interface_hbonds"],
                single_ipc[0]["interface_interface_hbonds"],
            )
            self.assertEqual(
                batch_par_alt[0][0]["interface_delta_unsat_hbonds"],
                single_ipc[0]["interface_delta_unsat_hbonds"],
            )
            self.assertAlmostEqual(
                batch_par_alt[0][0]["interface_dG"], single_ipc[0]["interface_dG"], delta=0.05
            )
            self.assertAlmostEqual(
                batch_par_alt[0][0]["binder_score"], single_ipc[0]["binder_score"], delta=0.05
            )

            with patch.dict(os.environ, {"BINDCRAFT_TMOL_PERSISTENT": "0"}):
                batch_oneshot = tmol_utils.tmol_score_interface_batch_subprocess(
                    [str(pdb1), str(pdb2)],
                    binder_chain="B",
                    fallback_to_alt=False,
                    device="cpu",
                    mps_offload=False,
                )
            self.assertEqual(batch_oneshot[0][0]["interface_dG"], batch_par_alt[0][0]["interface_dG"])
            self.assertEqual(
                batch_oneshot[0][0]["interface_delta_unsat_hbonds"],
                batch_par_alt[0][0]["interface_delta_unsat_hbonds"],
            )


@unittest.skipUnless(_HAS_FULL_FUNCTIONS, "full BindCraft functions required")
class FreeSasaThreadSafetyTests(unittest.TestCase):
    def test_pr_alternative_utils_has_zero_os_dup_or_dup2_calls(self):
        src = (ROOT / "functions" / "pr_alternative_utils.py").read_text(encoding="utf-8")
        tree = ast.parse(src, filename="functions/pr_alternative_utils.py")
        bad_calls = []
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
                if node.func.attr in ("dup", "dup2"):
                    bad_calls.append((node.lineno, node.func.attr))
        self.assertEqual(
            bad_calls,
            [],
            f"pr_alternative_utils.py must never mutate process-global fd=2: {bad_calls}",
        )

    def test_concurrent_4_thread_freesasa_preserves_fd2_stderr_and_matches_serial(self):
        """Write to fd=2 concurrently while 4 threads run FreeSASA -> zero lost writes & exact parity."""
        if not pr_alternative_utils._HAS_FREESASA:
            self.skipTest("freesasa not installed in current Python")

        with tempfile.TemporaryDirectory() as tmp:
            pdb_path = str(_extract_sample_pdb(Path(tmp), "pdl1_sasa.pdb"))
            serial_ref = pr_alternative_utils._compute_sasa_metrics_with_freesasa(
                pdb_path, binder_chain="B"
            )
            self.assertTrue(all(v is not None and math.isfinite(v) for v in serial_ref))

            # Redirect fd=2 to a pipe in this controlled test so any os.dup2(devnull, 2) race
            # would immediately swallow sentinel writes!
            r_fd, w_fd = os.pipe()
            saved_fd2 = os.dup(2)
            start_barrier = threading.Barrier(5)
            writer_done = threading.Event()
            sentinels = [f"FD2-SENTINEL-{i:04d}\n" for i in range(200)]

            def _fd2_writer():
                start_barrier.wait(timeout=5.0)
                for line in sentinels:
                    os.write(2, line.encode("ascii"))
                    time.sleep(0.0005)
                writer_done.set()

            def _freesasa_worker(_idx):
                start_barrier.wait(timeout=5.0)
                outs = []
                for _ in range(3):
                    outs.append(
                        pr_alternative_utils._compute_sasa_metrics_with_freesasa(
                            pdb_path, binder_chain="B"
                        )
                    )
                return outs

            captured_chunks = []

            def _pipe_reader():
                while True:
                    chunk = os.read(r_fd, 4096)
                    if not chunk:
                        break
                    captured_chunks.append(chunk)

            reader_thread = threading.Thread(target=_pipe_reader, daemon=True)
            reader_thread.start()
            os.dup2(w_fd, 2)
            os.close(w_fd)
            try:
                with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
                    writer_fut = pool.submit(_fd2_writer)
                    worker_futs = [pool.submit(_freesasa_worker, i) for i in range(4)]
                    writer_fut.result(timeout=30.0)
                    all_worker_outs = [f.result(timeout=30.0) for f in worker_futs]
            finally:
                os.dup2(saved_fd2, 2)
                os.close(saved_fd2)
                reader_thread.join(timeout=5.0)
                os.close(r_fd)

            captured_text = b"".join(captured_chunks).decode("ascii", errors="replace")
            for line in sentinels:
                self.assertIn(line, captured_text, f"fd=2 lost write {line!r} during concurrent FreeSASA!")
            for worker_outs in all_worker_outs:
                for metrics in worker_outs:
                    self.assertEqual(metrics, serial_ref)

    def test_freesasa_altloc_duplicate_atom_fallback_and_trailing_newline_guard(self):
        """Altloc/duplicate PDBs fall back to Bio.PDB bit-exact parity; clean/no-NL PDBs stay fast."""
        if not pr_alternative_utils._HAS_FREESASA:
            self.skipTest("freesasa not installed in current Python")

        import freesasa
        from Bio.PDB import Model as BioModel, Structure as BioStructure
        from functions.biopython_utils import resolve_target_chains

        def _legacy_biopython_freesasa(pdb_path: str, binder_chain: str = "B"):
            parser = PDBParser(QUIET=True)
            model_bp = parser.get_structure("legacy", pdb_path)[0]
            target_chains = resolve_target_chains(model_bp, binder_chain=binder_chain)
            cfg_path = ROOT / "functions" / "freesasa_naccess.cfg"
            clf = freesasa.Classifier(str(cfg_path)) if cfg_path.is_file() else None

            def _load_fs(path_str: str):
                return freesasa.Structure(path_str, classifier=clf) if clf is not None else freesasa.Structure(path_str)

            st_c = _load_fs(pdb_path)
            res_c = freesasa.calc(st_c)
            sel_defs = [f"binder, chain {binder_chain}"]
            if target_chains:
                sel_defs.append(f"target, chain {'+'.join(target_chains)}")
            sel_c = freesasa.selectArea(sel_defs, st_c, res_c)
            b_in_c = float(sel_c["binder"])
            t_in_c = float(sel_c["target"]) if target_chains else 0.0

            def _write_sub(chain_ids):
                sub_s = BioStructure.Structure("sub")
                sub_m = BioModel.Model(0)
                for cid in chain_ids:
                    sub_m.add(copy.deepcopy(model_bp[cid]))
                sub_s.add(sub_m)
                io_o = PDBIO()
                io_o.set_structure(sub_s)
                tf = tempfile.NamedTemporaryFile(suffix=".pdb", delete=False)
                tf.close()
                io_o.save(tf.name)
                return tf.name

            b_mono = 0.0
            t_mono = 0.0
            hydro_frac = 0.0
            tmp_b = tmp_t = None
            try:
                if binder_chain in model_bp:
                    tmp_b = _write_sub([binder_chain])
                    st_b = _load_fs(tmp_b)
                    res_b = freesasa.calc(st_b)
                    b_mono = float(res_b.totalArea())
                    h_area = float(
                        freesasa.selectArea(
                            ["hydro, resn ala+val+leu+ile+met+phe+pro+trp+tyr+cys+gly"],
                            st_b,
                            res_b,
                        )["hydro"]
                    )
                    hydro_frac = (h_area / b_mono) if b_mono > 0.0 else 0.0
                if target_chains:
                    tmp_t = _write_sub(target_chains)
                    st_t = _load_fs(tmp_t)
                    res_t = freesasa.calc(st_t)
                    t_mono = float(res_t.totalArea())
            finally:
                for p in (tmp_b, tmp_t):
                    if p and os.path.isfile(p):
                        os.remove(p)
            return (hydro_frac, b_in_c, b_mono, t_in_c, t_mono)

        def _atom_line(
            serial: int,
            name: str,
            altloc: str,
            resname: str,
            chain: str,
            resseq: int,
            xyz: tuple[float, float, float],
            elem: str,
            occ: float = 1.0,
        ) -> str:
            x, y, z = xyz
            return (
                f"ATOM  {serial:5d} {name:4s}{altloc:1s}{resname:>3s} {chain:1s}"
                f"{resseq:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{20.00:6.2f}"
                f"          {elem:>2s}  "
            )

        chain_a_lines = [
            _atom_line(1, " N  ", " ", "ALA", "A", 1, (0.000, 0.000, 0.000), "N"),
            _atom_line(2, " CA ", " ", "ALA", "A", 1, (1.458, 0.000, 0.000), "C"),
            _atom_line(3, " C  ", " ", "ALA", "A", 1, (2.009, 1.420, 0.000), "C"),
            _atom_line(4, " O  ", " ", "ALA", "A", 1, (1.251, 2.390, 0.000), "O"),
            _atom_line(5, " CB ", " ", "ALA", "A", 1, (1.960, -0.770, -1.210), "C"),
            "TER",
        ]
        chain_b_clean = [
            _atom_line(6, " N  ", " ", "ALA", "B", 1, (6.000, 0.000, 0.000), "N"),
            _atom_line(7, " CA ", " ", "ALA", "B", 1, (7.458, 0.000, 0.000), "C"),
            _atom_line(8, " C  ", " ", "ALA", "B", 1, (8.009, 1.420, 0.000), "C"),
            _atom_line(9, " O  ", " ", "ALA", "B", 1, (7.251, 2.390, 0.000), "O"),
            _atom_line(10, " CB ", " ", "ALA", "B", 1, (7.960, -0.770, -1.210), "C"),
        ]
        # B-before-A alternate locations for CB (B close to CA, A shifted far out so SASA differs!)
        chain_b_altloc_ba = [
            _atom_line(6, " N  ", " ", "ALA", "B", 1, (6.000, 0.000, 0.000), "N"),
            _atom_line(7, " CA ", " ", "ALA", "B", 1, (7.458, 0.000, 0.000), "C"),
            _atom_line(8, " C  ", " ", "ALA", "B", 1, (8.009, 1.420, 0.000), "C"),
            _atom_line(9, " O  ", " ", "ALA", "B", 1, (7.251, 2.390, 0.000), "O"),
            _atom_line(10, " CB ", "B", "ALA", "B", 1, (7.600, -0.200, -0.300), "C", occ=0.40),
            _atom_line(11, " CB ", "A", "ALA", "B", 1, (9.500, -1.900, -2.500), "C", occ=0.60),
        ]
        # Duplicate atom record (blank altloc) at a shifted coordinate
        chain_b_dup_atom = [
            *chain_b_clean,
            _atom_line(11, " CB ", " ", "ALA", "B", 1, (10.500, -2.500, -2.500), "C"),
        ]
        # Combined: B-before-A altloc + duplicate atom record (no trailing newline on file!)
        chain_b_combined = [
            *chain_b_altloc_ba,
            _atom_line(12, " O  ", " ", "ALA", "B", 1, (10.200, 3.800, 1.500), "O"),
        ]

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)

            # 1. Clean PDB WITHOUT trailing newline + real production PDL1 PDB stay on fast path.
            clean_no_nl = tmp_path / "clean_no_nl.pdb"
            clean_no_nl.write_text("\n".join(chain_a_lines + chain_b_clean), encoding="utf-8")
            self.assertFalse(clean_no_nl.read_text(encoding="utf-8").endswith("\n"))

            order, lines_by_chain, needs_bp = pr_alternative_utils._read_first_model_pdb_chains(
                str(clean_no_nl)
            )
            self.assertEqual(order, ["A", "B"])
            self.assertFalse(needs_bp)
            for ch_lines in lines_by_chain.values():
                self.assertTrue(all(ln.endswith("\n") for ln in ch_lines))

            ref_clean = _legacy_biopython_freesasa(str(clean_no_nl), binder_chain="B")
            with patch.object(
                pr_alternative_utils,
                "_write_biopython_chains_tmp_pdb",
                wraps=pr_alternative_utils._write_biopython_chains_tmp_pdb,
            ) as spy_bp_write:
                got_clean = pr_alternative_utils._compute_sasa_metrics_with_freesasa(
                    str(clean_no_nl), binder_chain="B"
                )
            self.assertEqual(spy_bp_write.call_count, 0, "Clean PDB must stay on fast single-pass path")
            self.assertEqual(got_clean, ref_clean)

            # Production PDL1 PDB must also stay on fast path with zero Bio.PDB fallback.
            pdl1_pdb = _extract_sample_pdb(tmp_path, "pdl1_clean.pdb")
            _ord_p, _lines_p, needs_bp_pdl1 = pr_alternative_utils._read_first_model_pdb_chains(
                str(pdl1_pdb)
            )
            self.assertFalse(needs_bp_pdl1)
            with patch.object(
                pr_alternative_utils,
                "_write_biopython_chains_tmp_pdb",
                wraps=pr_alternative_utils._write_biopython_chains_tmp_pdb,
            ) as spy_bp_pdl1:
                got_pdl1 = pr_alternative_utils._compute_sasa_metrics_with_freesasa(
                    str(pdl1_pdb), binder_chain="B"
                )
            self.assertEqual(spy_bp_pdl1.call_count, 0)
            self.assertEqual(got_pdl1, _legacy_biopython_freesasa(str(pdl1_pdb), binder_chain="B"))

            # 2. Synthetic B-before-A altloc, duplicate-atom, and combined PDBs (all lacking
            #    trailing newline) trigger Bio.PDB fallback and match legacy Bio.PDB bit-for-bit!
            for tag, b_lines in (
                ("altloc_b_before_a", chain_b_altloc_ba),
                ("duplicate_atom", chain_b_dup_atom),
                ("combined_altloc_dup_no_nl", chain_b_combined),
            ):
                with self.subTest(case=tag):
                    pdb_p = tmp_path / f"{tag}.pdb"
                    pdb_p.write_text("\n".join(chain_a_lines + b_lines), encoding="utf-8")
                    self.assertFalse(pdb_p.read_text(encoding="utf-8").endswith("\n"))

                    _ord, ch_lines, needs_bp_case = pr_alternative_utils._read_first_model_pdb_chains(
                        str(pdb_p)
                    )
                    self.assertTrue(needs_bp_case, f"{tag} must flag needs_biopython=True")
                    for lines in ch_lines.values():
                        self.assertTrue(all(ln.endswith("\n") for ln in lines))

                    ref_metrics = _legacy_biopython_freesasa(str(pdb_p), binder_chain="B")
                    with patch.object(
                        pr_alternative_utils,
                        "_write_biopython_chains_tmp_pdb",
                        wraps=pr_alternative_utils._write_biopython_chains_tmp_pdb,
                    ) as spy_bp_fallback:
                        got_metrics = pr_alternative_utils._compute_sasa_metrics_with_freesasa(
                            str(pdb_p), binder_chain="B"
                        )
                    self.assertGreaterEqual(
                        spy_bp_fallback.call_count,
                        1,
                        f"{tag} must use legacy Bio.PDB chain normalization fallback",
                    )
                    self.assertEqual(got_metrics, ref_metrics)

                    # Confirm our altloc_b_before_a & duplicate_atom fixtures genuinely would
                    # have diverged under raw un-normalized line partitioning!
                    if tag in ("altloc_b_before_a", "duplicate_atom"):
                        raw_b_tmp = tmp_path / f"{tag}_raw_b.pdb"
                        raw_b_tmp.write_text("".join(ch_lines["B"]) + "END\n", encoding="utf-8")
                        cfg_path = ROOT / "functions" / "freesasa_naccess.cfg"
                        clf = freesasa.Classifier(str(cfg_path)) if cfg_path.is_file() else None
                        st_raw = (
                            freesasa.Structure(str(raw_b_tmp), classifier=clf)
                            if clf is not None
                            else freesasa.Structure(str(raw_b_tmp))
                        )
                        raw_area = float(freesasa.calc(st_raw).totalArea())
                        self.assertNotAlmostEqual(
                            raw_area,
                            ref_metrics[2],
                            places=3,
                            msg=f"{tag} fixture should distinguish raw vs Bio.PDB SASA",
                        )


@unittest.skipUnless(_HAS_FULL_FUNCTIONS, "full BindCraft functions required")
class TmolScoreBatchAndAsyncErrorHandlingTests(unittest.TestCase):
    def test_score_batch_ipc_error_fallback_strict_mode_and_parallel_ordering(self):
        with tempfile.TemporaryDirectory() as tmp:
            p1 = _extract_sample_pdb(Path(tmp), "p1.pdb")
            p2 = _extract_sample_pdb(Path(tmp), "p2.pdb")
            p3 = _extract_sample_pdb(Path(tmp), "p3.pdb")
            alt_stub = (
                {"interface_dSASA": 1000.0, "interface_nres": 10, "interface_dG": -10.0, "binder_score": -1.0},
                {"A": 10},
                "B1",
            )

            # 1. Fallback enabled -> falls back to per-structure tmol_score_interface.
            clean_env = {
                k: v for k, v in os.environ.items()
                if k not in ("BINDCRAFT_STRICT_BACKEND", "BINDCRAFT_TMOL_NO_FALLBACK")
            }
            with patch.dict(os.environ, clean_env, clear=True), \
                 patch.object(tmol_utils.alt, "pr_alternative_score_interface", side_effect=lambda *a, **k: (dict(alt_stub[0]), dict(alt_stub[1]), alt_stub[2])), \
                 patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=RuntimeError("ipc-batch-boom")), \
                 patch.object(tmol_utils, "tmol_score_interface", return_value=alt_stub) as mock_single:
                res = tmol_utils.tmol_score_interface_batch_subprocess(
                    [str(p1), str(p2)], fallback_to_alt=True
                )
            self.assertEqual(len(res), 2)
            self.assertEqual(mock_single.call_count, 2)

            # 2. Strict mode -> raises immediately without fallback.
            with patch.dict(os.environ, {"BINDCRAFT_TMOL_NO_FALLBACK": "1"}, clear=False), \
                 patch.object(tmol_utils.alt, "pr_alternative_score_interface", side_effect=lambda *a, **k: (dict(alt_stub[0]), dict(alt_stub[1]), alt_stub[2])), \
                 patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=RuntimeError("strict-boom")):
                with self.assertRaisesRegex(RuntimeError, "strict-boom"):
                    tmol_utils.tmol_score_interface_batch_subprocess([str(p1), str(p2)])

            # 3. Malformed response length -> raises under strict mode.
            with patch.dict(os.environ, {"BINDCRAFT_TMOL_NO_FALLBACK": "1"}, clear=False), \
                 patch.object(tmol_utils.alt, "pr_alternative_score_interface", side_effect=lambda *a, **k: (dict(alt_stub[0]), dict(alt_stub[1]), alt_stub[2])), \
                 patch.object(tmol_utils, "_invoke_tmol_worker", return_value={"device": "cpu", "results": [{}]}):
                with self.assertRaisesRegex(RuntimeError, "returned 1 items for 2 inputs"):
                    tmol_utils.tmol_score_interface_batch_subprocess([str(p1), str(p2)])

            # 4. Threaded parent alt scoring preserves exact input order even with reversed completion times
            #    and propagates exceptions cleanly.
            delays = {"p1": 0.08, "p2": 0.04, "p3": 0.0}

            def _ordered_alt(path, **_kw):
                tag = Path(path).stem
                time.sleep(delays[tag])
                return (
                    {"interface_dSASA": 1000.0, "interface_nres": 10, "tag": tag},
                    {"A": 1},
                    f"B_{tag}",
                )

            tmol_payload = {
                "device": "cpu",
                "results": [
                    {
                        "device": "cpu",
                        "binder_score": -100.0 - i,
                        "interface_dG": -20.0 - i,
                        "interface_interface_hbonds": 3 + i,
                        "interface_delta_unsat_hbonds": i,
                    }
                    for i in range(3)
                ],
            }
            with patch.object(tmol_utils.alt, "pr_alternative_score_interface", side_effect=_ordered_alt), \
                 patch.object(tmol_utils, "_invoke_tmol_worker", return_value=tmol_payload):
                merged = tmol_utils.tmol_score_interface_batch_subprocess(
                    [str(p1), str(p2), str(p3)], alt_threads=3, fallback_to_alt=False
                )
            self.assertEqual([m[0]["tag"] for m in merged], ["p1", "p2", "p3"])
            self.assertEqual([m[2] for m in merged], ["B_p1", "B_p2", "B_p3"])
            self.assertEqual([m[0]["interface_dG"] for m in merged], [-20.0, -21.0, -22.0])

            def _boom_on_second(path, **_kw):
                if Path(path).stem == "p2":
                    raise ValueError("alt-pose2-boom")
                return (dict(alt_stub[0]), dict(alt_stub[1]), alt_stub[2])

            with patch.object(tmol_utils.alt, "pr_alternative_score_interface", side_effect=_boom_on_second), \
                 patch.object(tmol_utils, "_invoke_tmol_worker", return_value=tmol_payload):
                with self.assertRaisesRegex(ValueError, "alt-pose2-boom"):
                    tmol_utils.tmol_score_interface_batch_subprocess(
                        [str(p1), str(p2), str(p3)], alt_threads=3, fallback_to_alt=True
                    )

    def test_async_tmol_enabled_planner_and_vram_gating(self):
        """Resource-gated auto policy: Apple & k=1 >=40 GiB CUDA -> True; k=2 or <40 GiB CUDA -> False."""
        base_env = {
            k: v
            for k, v in os.environ.items()
            if k not in (
                "FREEBINDCRAFT_ASYNC_TMOL",
                "FREEBINDCRAFT_ASYNC_TMOL_MPS_OFFLOAD",
                "BINDCRAFT_GPU_CO_TENANTS",
                "FREEBINDCRAFT_WORKERS_PER_GPU",
                "BINDCRAFT_WORKERS_PER_GPU",
            )
        }
        with patch.dict(os.environ, base_env, clear=True):
            # Apple Silicon -> True by default.
            with patch.object(tmol_utils, "_is_apple_silicon", return_value=True):
                self.assertTrue(tmol_utils.async_tmol_enabled())
                self.assertIsNone(tmol_utils.resolve_async_tmol_mps_offload())

            # Non-Apple (Linux CUDA) gating matrix:
            with patch.object(tmol_utils, "_is_apple_silicon", return_value=False):
                # k=1 + >=40 GiB CUDA -> True
                with patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=96.0):
                    self.assertTrue(tmol_utils.async_tmol_enabled())
                with patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=40.0):
                    self.assertTrue(tmol_utils.async_tmol_enabled())

                # k=1 + <40 GiB or unknown CUDA -> False
                with patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=24.0):
                    self.assertFalse(tmol_utils.async_tmol_enabled())
                with patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=39.0):
                    self.assertFalse(tmol_utils.async_tmol_enabled())
                with patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=None):
                    self.assertFalse(tmol_utils.async_tmol_enabled())

                # Packed multi-worker CUDA (k=2) via any worker-packing env -> False even on 96 GiB!
                with patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=96.0):
                    for env_var in (
                        "BINDCRAFT_GPU_CO_TENANTS",
                        "FREEBINDCRAFT_WORKERS_PER_GPU",
                        "BINDCRAFT_WORKERS_PER_GPU",
                    ):
                        with self.subTest(env_var=env_var):
                            with patch.dict(os.environ, {env_var: "2"}):
                                self.assertFalse(tmol_utils.async_tmol_enabled())

                    # Realized co_tenants=1 overrides inherited BINDCRAFT_WORKERS_PER_GPU=2.
                    with patch.dict(
                        os.environ,
                        {"BINDCRAFT_GPU_CO_TENANTS": "1", "BINDCRAFT_WORKERS_PER_GPU": "2"},
                    ):
                        self.assertTrue(tmol_utils.async_tmol_enabled())

                # Explicit FREEBINDCRAFT_ASYNC_TMOL=1 still fails closed on multi-worker tenancy
                # and <40 GiB CUDA unless explicit unsafe override is opted into on single-worker.
                with patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=16.0):
                    with patch.dict(
                        os.environ,
                        {"FREEBINDCRAFT_ASYNC_TMOL": "1", "BINDCRAFT_GPU_CO_TENANTS": "2"},
                    ):
                        self.assertFalse(tmol_utils.async_tmol_enabled())
                    with patch.dict(
                        os.environ,
                        {"FREEBINDCRAFT_ASYNC_TMOL": "1", "BINDCRAFT_GPU_CO_TENANTS": "1"},
                    ):
                        self.assertFalse(tmol_utils.async_tmol_enabled())
                    with patch.dict(
                        os.environ,
                        {
                            "FREEBINDCRAFT_ASYNC_TMOL": "1",
                            "BINDCRAFT_GPU_CO_TENANTS": "1",
                            "FREEBINDCRAFT_ASYNC_TMOL_UNSAFE_OVERRIDE": "1",
                        },
                    ):
                        self.assertTrue(tmol_utils.async_tmol_enabled())
                    with patch.dict(
                        os.environ,
                        {
                            "FREEBINDCRAFT_ASYNC_TMOL": "1",
                            "BINDCRAFT_GPU_CO_TENANTS": "2",
                            "FREEBINDCRAFT_ASYNC_TMOL_UNSAFE_OVERRIDE": "1",
                        },
                    ):
                        self.assertFalse(tmol_utils.async_tmol_enabled())

        for off_val in ("0", "false", "OFF", "no"):
            with patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_TMOL": off_val}):
                self.assertFalse(tmol_utils.async_tmol_enabled())
            with patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_TMOL_MPS_OFFLOAD": off_val}):
                self.assertIs(tmol_utils.resolve_async_tmol_mps_offload(), False)

        with patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_TMOL_MPS_OFFLOAD": "1"}):
            self.assertIs(tmol_utils.resolve_async_tmol_mps_offload(), True)

        cli_args = tmol_utils._payload_to_cli_args(
            "score_batch",
            {"inputs": ["a.pdb", "b.pdb"], "max_batch_size": 4, "mps_offload": False},
        )
        self.assertEqual(cli_args[0], "score-batch")
        self.assertIn("--no-mps-offload", cli_args)
        self.assertIn("--max-batch-size", cli_args)
        self.assertEqual(cli_args[cli_args.index("--max-batch-size") + 1], "4")

        relax_cli = tmol_utils._payload_to_cli_args(
            "relax_batch",
            {"inputs": ["a.pdb", "b.pdb"], "outputs": ["oa.pdb", "ob.pdb"], "max_batch_size": 2},
        )
        self.assertEqual(relax_cli[0], "relax-batch")
        self.assertIn("--max-batch-size", relax_cli)
        self.assertEqual(relax_cli[relax_cli.index("--max-batch-size") + 1], "2")

    def test_async_scope_overlaps_timeout_cancellation_and_keyboard_interrupt_teardown(self):
        relax_started = threading.Event()
        allow_relax_finish = threading.Event()
        score_called = {"count": 0}

        def fake_invoke(command, payload, timeout=None, persistent=None):
            if command == "relax_batch":
                relax_started.set()
                allow_relax_finish.wait(timeout=5.0)
                for src, dst in zip(payload["inputs"], payload["outputs"]):
                    Path(dst).write_text(Path(src).read_text(encoding="utf-8"), encoding="utf-8")
                return {"device": "cpu", "n_poses": len(payload["inputs"])}
            raise AssertionError(f"Unexpected command: {command}")

        def fake_score_batch(paths, **kwargs):
            score_called["count"] += 1
            return [({"interface_dG": -20.0}, {"A": 1}, "B1") for _ in paths]

        with tempfile.TemporaryDirectory() as tmp:
            p1 = _extract_sample_pdb(Path(tmp), "in1.pdb")
            p2 = _extract_sample_pdb(Path(tmp), "in2.pdb")
            o1, o2 = Path(tmp) / "out1.pdb", Path(tmp) / "out2.pdb"

            # Case 1: Normal overlap — background relax runs while main thread continues.
            with patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=fake_invoke), \
                 patch.object(tmol_utils, "tmol_score_interface_batch", side_effect=fake_score_batch):
                scope = tmol_utils.async_tmol_relax_scope(
                    enabled=True, score_after_relax={"binder_chain": "B"}
                )
                with scope:
                    resp = tmol_utils.tmol_relax_batch_subprocess([(str(p1), str(o1)), (str(p2), str(o2))])
                self.assertEqual(resp, {"async_dispatched": True})
                self.assertIsNotNone(scope.job)
                self.assertTrue(relax_started.wait(timeout=2.0), "Background relax did not start concurrently!")
                self.assertFalse(scope.job.done)
                allow_relax_finish.set()
                res = scope.job.result(timeout=5.0)
                scope.cleanup()
            self.assertEqual(score_called["count"], 1)
            self.assertTrue(o1.is_file() and o2.is_file())
            self.assertIn(os.path.abspath(str(o1)), res["score_results"])
            self.assertIn(os.path.abspath(str(o2)), res["score_results"])

            # Case 2: AsyncTmolJob.result(timeout=...) raises TimeoutError -> _joined MUST remain
            # False so subsequent close()/cleanup() still cancels pending scoring!
            relax_started.clear()
            allow_relax_finish.clear()
            score_called["count"] = 0
            o3, o4 = Path(tmp) / "out3.pdb", Path(tmp) / "out4.pdb"
            with patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=fake_invoke), \
                 patch.object(tmol_utils, "tmol_score_interface_batch", side_effect=fake_score_batch):
                scope = tmol_utils.async_tmol_relax_scope(
                    enabled=True, score_after_relax={"binder_chain": "B"}
                )
                with scope:
                    tmol_utils.tmol_relax_batch_subprocess([(str(p1), str(o3)), (str(p2), str(o4))])
                self.assertTrue(relax_started.wait(timeout=2.0))
                with self.assertRaises(TimeoutError):
                    scope.job.result(timeout=0.02)
                self.assertFalse(
                    scope.job._joined,
                    "TimeoutError must NOT mark AsyncTmolJob as joined!",
                )
                threading.Timer(0.05, allow_relax_finish.set).start()
                scope.cleanup()
            self.assertTrue(scope.job.done)
            self.assertTrue(scope.job._joined)
            self.assertEqual(
                score_called["count"],
                0,
                "Pending follow-up score MUST be cancelled after result(timeout=...) + close()!",
            )

            # Case 3: KeyboardInterrupt inside scope triggers abort teardown without hanging!
            relax_started.clear()
            allow_relax_finish.clear()
            score_called["count"] = 0
            o5, o6 = Path(tmp) / "out5.pdb", Path(tmp) / "out6.pdb"
            abort_calls = {"count": 0, "args": []}

            def _fake_abort(*args, **kwargs):
                abort_calls["count"] += 1
                abort_calls["args"].append((args, kwargs))
                allow_relax_finish.set()

            with patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=fake_invoke), \
                 patch.object(tmol_utils, "tmol_score_interface_batch", side_effect=fake_score_batch), \
                 patch.object(tmol_utils, "_abort_persistent_workers", side_effect=_fake_abort):
                scope = tmol_utils.async_tmol_relax_scope(
                    enabled=True, score_after_relax={"binder_chain": "B"}
                )
                t_int = time.monotonic()
                with self.assertRaises(KeyboardInterrupt):
                    with scope:
                        tmol_utils.tmol_relax_batch_subprocess([(str(p1), str(o5)), (str(p2), str(o6))])
                        self.assertTrue(relax_started.wait(timeout=2.0))
                        raise KeyboardInterrupt("simulated SIGINT")
                elapsed_int = time.monotonic() - t_int
            self.assertEqual(abort_calls["count"], 1)
            self.assertEqual(score_called["count"], 0)
            self.assertLess(elapsed_int, 2.0)

    def test_async_close_timeout_preserves_unjoined_and_scoped_worker_abort(self):
        """close(timeout=0) leaves _joined=False; subsequent close(abort=True) aborts only job's worker."""
        # 1. Running Future with custom abort handler: close(timeout=0) -> _joined=False -> close(abort=True) -> called once.
        handler_calls = {"count": 0}
        release_task = threading.Event()
        task_started = threading.Event()

        def _blocking_task():
            task_started.set()
            release_task.wait(timeout=5.0)
            return {"relax_meta": {}, "score_results": None}

        def _abort_handler():
            handler_calls["count"] += 1
            release_task.set()

        with concurrent.futures.ThreadPoolExecutor(max_workers=1) as pool:
            fut = pool.submit(_blocking_task)
            self.assertTrue(task_started.wait(timeout=2.0))
            job = tmol_utils.AsyncTmolJob(
                [("in.pdb", "out.pdb")],
                fut,
                threading.Event(),
                {},
                abort_handler=_abort_handler,
            )
            job.close(timeout=0)
            self.assertFalse(
                job._joined,
                "close(timeout=0) on a running Future MUST leave _joined=False",
            )
            self.assertFalse(fut.done())
            self.assertEqual(handler_calls["count"], 0)

            job.close(abort=True)
            self.assertTrue(job._joined)
            self.assertEqual(handler_calls["count"], 1)

            # Second close(abort=True) is a no-op once joined.
            job.close(abort=True)
            self.assertEqual(handler_calls["count"], 1)

        # 2. Scoped worker termination: two registered _PersistentTmolWorker instances in
        #    _PERSISTENT_WORKERS — aborting a job MUST terminate ONLY its bound worker,
        #    leaving an unrelated registered worker completely untouched!
        job_exe = os.path.abspath("/fake/tmol_job_worker/python")
        other_exe = os.path.abspath("/fake/tmol_unrelated_worker/python")
        job_worker = tmol_utils._PersistentTmolWorker(job_exe)
        unrelated_worker = tmol_utils._PersistentTmolWorker(other_exe)

        with tmol_utils._PERSISTENT_WORKERS_LOCK:
            saved_workers = dict(tmol_utils._PERSISTENT_WORKERS)
            tmol_utils._PERSISTENT_WORKERS[job_exe] = job_worker
            tmol_utils._PERSISTENT_WORKERS[other_exe] = unrelated_worker
        try:
            release_scoped = threading.Event()
            started_scoped = threading.Event()

            def _scoped_blocker():
                started_scoped.set()
                release_scoped.wait(timeout=5.0)
                return {"relax_meta": {}, "score_results": None}

            orig_job_term = job_worker.terminate_now

            def _job_term_and_release():
                orig_job_term()
                release_scoped.set()

            with patch.object(job_worker, "terminate_now", side_effect=_job_term_and_release) as spy_job_term, \
                 patch.object(unrelated_worker, "terminate_now", wraps=unrelated_worker.terminate_now) as spy_other_term:
                with concurrent.futures.ThreadPoolExecutor(max_workers=1) as pool:
                    fut = pool.submit(_scoped_blocker)
                    self.assertTrue(started_scoped.wait(timeout=2.0))
                    job = tmol_utils.AsyncTmolJob(
                        [("in.pdb", "out.pdb")],
                        fut,
                        threading.Event(),
                        {},
                        workers=[job_worker],
                    )
                    job.close(timeout=0)
                    self.assertFalse(job._joined)
                    self.assertFalse(fut.done())
                    self.assertEqual(spy_job_term.call_count, 0)
                    self.assertEqual(spy_other_term.call_count, 0)

                    job.close(abort=True)
                    self.assertTrue(job._joined)
                    self.assertEqual(spy_job_term.call_count, 1)
                    self.assertEqual(spy_other_term.call_count, 0)
                    self.assertEqual(unrelated_worker._abort_gen, 0)

            # 3. End-to-end AsyncTmolRelaxScope binding via resolve_tmol_python():
            #    close(timeout=0) -> _joined=False -> close(abort=True) kills only job_worker!
            release_scope_task = threading.Event()
            started_scope_task = threading.Event()

            def _fake_worker_request(payload, timeout=None):
                started_scope_task.set()
                release_scope_task.wait(timeout=5.0)
                raise tmol_utils._TmolWorkerAbortedError("aborted")

            def _job_term_scope():
                orig_job_term()
                release_scope_task.set()

            with tempfile.TemporaryDirectory() as tmp:
                p1 = _extract_sample_pdb(Path(tmp), "s1.pdb")
                p2 = _extract_sample_pdb(Path(tmp), "s2.pdb")
                o1, o2 = Path(tmp) / "so1.pdb", Path(tmp) / "so2.pdb"
                with patch.object(tmol_utils, "resolve_tmol_python", return_value=job_exe), \
                     patch.object(job_worker, "request", side_effect=_fake_worker_request), \
                     patch.object(job_worker, "terminate_now", side_effect=_job_term_scope) as spy_scope_job, \
                     patch.object(unrelated_worker, "terminate_now", wraps=unrelated_worker.terminate_now) as spy_scope_other:
                    scope = tmol_utils.async_tmol_relax_scope(enabled=True)
                    with scope:
                        tmol_utils.tmol_relax_batch_subprocess(
                            [(str(p1), str(o1)), (str(p2), str(o2))],
                            persistent=True,
                        )
                    self.assertTrue(started_scope_task.wait(timeout=2.0))
                    scope.job.close(timeout=0)
                    self.assertFalse(scope.job._joined)
                    self.assertEqual(spy_scope_job.call_count, 0)
                    self.assertEqual(spy_scope_other.call_count, 0)

                    scope.cleanup(abort=True)
                    self.assertTrue(scope.job._joined)
                    self.assertEqual(spy_scope_job.call_count, 1)
                    self.assertEqual(spy_scope_other.call_count, 0)
                    self.assertEqual(unrelated_worker._abort_gen, 0)
        finally:
            with tmol_utils._PERSISTENT_WORKERS_LOCK:
                tmol_utils._PERSISTENT_WORKERS.clear()
                tmol_utils._PERSISTENT_WORKERS.update(saved_workers)

    def test_async_singleton_relax_batch_strips_max_batch_size_and_honors_mps_offload(self):
        """Singleton tmol_relax_batch([(src, dst)]) works inside AsyncTmolRelaxScope and honors per-call mps_offload."""
        seen_calls = []

        def fake_invoke(command, payload, timeout=None, persistent=None):
            seen_calls.append((command, dict(payload)))
            if command == "relax":
                Path(payload["output"]).write_text(
                    Path(payload["input"]).read_text(encoding="utf-8"),
                    encoding="utf-8",
                )
                return {
                    "device": "cpu",
                    "mps_offload": payload.get("mps_offload"),
                    "initial_energy": -10.0,
                    "final_energy": -12.0,
                }
            if command == "relax_batch":
                for src, dst in zip(payload["inputs"], payload["outputs"]):
                    Path(dst).write_text(Path(src).read_text(encoding="utf-8"), encoding="utf-8")
                return {
                    "device": "cpu",
                    "mps_offload": payload.get("mps_offload"),
                    "n_poses": len(payload["inputs"]),
                }
            raise AssertionError(f"Unexpected command: {command}")

        with tempfile.TemporaryDirectory() as tmp:
            p1 = _extract_sample_pdb(Path(tmp), "single_in1.pdb")
            p2 = _extract_sample_pdb(Path(tmp), "single_in2.pdb")
            o1 = Path(tmp) / "single_out1.pdb"
            o2 = Path(tmp) / "single_out2.pdb"
            o3 = Path(tmp) / "single_out3.pdb"
            o4 = Path(tmp) / "batch_out1.pdb"
            o5 = Path(tmp) / "batch_out2.pdb"

            with patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=fake_invoke):
                # 1. Singleton tmol_relax_batch with default max_batch_size=None inherits scope mps_offload=False.
                scope1 = tmol_utils.async_tmol_relax_scope(enabled=True, mps_offload=False)
                with scope1:
                    resp1 = tmol_utils.tmol_relax_batch([(str(p1), str(o1))])
                self.assertEqual(resp1, {"async_dispatched": True})
                res1 = scope1.job.result(timeout=5.0)
                scope1.cleanup()
                self.assertTrue(o1.is_file())
                self.assertEqual(seen_calls[-1][0], "relax")
                self.assertIs(seen_calls[-1][1].get("mps_offload"), False)
                self.assertIs(res1["relax_meta"]["mps_offload"], False)

                # 2. Singleton tmol_relax_batch with explicit max_batch_size=2 and per-call mps_offload=True
                #    strips max_batch_size before scalar tmol_relax and overrides scope mps_offload=False.
                scope2 = tmol_utils.async_tmol_relax_scope(enabled=True, mps_offload=False)
                with scope2:
                    resp2 = tmol_utils.tmol_relax_batch(
                        [(str(p1), str(o2))],
                        max_batch_size=2,
                        mps_offload=True,
                    )
                self.assertEqual(resp2, {"async_dispatched": True})
                res2 = scope2.job.result(timeout=5.0)
                scope2.cleanup()
                self.assertTrue(o2.is_file())
                self.assertEqual(seen_calls[-1][0], "relax")
                self.assertIs(seen_calls[-1][1].get("mps_offload"), True)
                self.assertIs(res2["relax_meta"]["mps_offload"], True)

                # 3. Scalar tmol_relax with explicit per-call mps_offload=False overrides scope mps_offload=True.
                scope3 = tmol_utils.async_tmol_relax_scope(enabled=True, mps_offload=True)
                with scope3:
                    resp3 = tmol_utils.tmol_relax(str(p1), str(o3), mps_offload=False)
                self.assertEqual(resp3, {"async_dispatched": True})
                res3 = scope3.job.result(timeout=5.0)
                scope3.cleanup()
                self.assertTrue(o3.is_file())
                self.assertEqual(seen_calls[-1][0], "relax")
                self.assertIs(seen_calls[-1][1].get("mps_offload"), False)
                self.assertIs(res3["relax_meta"]["mps_offload"], False)

                # 4. Multi-pair tmol_relax_batch preserves max_batch_size and honors explicit mps_offload=False.
                scope4 = tmol_utils.async_tmol_relax_scope(enabled=True, mps_offload=True)
                with scope4:
                    resp4 = tmol_utils.tmol_relax_batch(
                        [(str(p1), str(o4)), (str(p2), str(o5))],
                        max_batch_size=2,
                        mps_offload=False,
                    )
                self.assertEqual(resp4, {"async_dispatched": True})
                res4 = scope4.job.result(timeout=5.0)
                scope4.cleanup()
                self.assertTrue(o4.is_file() and o5.is_file())
                self.assertEqual(seen_calls[-1][0], "relax_batch")
                self.assertEqual(seen_calls[-1][1].get("max_batch_size"), 2)
                self.assertIs(seen_calls[-1][1].get("mps_offload"), False)
                self.assertIs(res4["relax_meta"]["mps_offload"], False)

    def test_async_tmol_enabled_caches_cuda_vram_probe_and_os_alt_threads_default(self):
        """async_tmol_enabled() probes nvidia-smi at most once per process (for both hit and miss)."""
        self.addCleanup(tmol_utils._reset_cuda_vram_cache)
        base_env = {
            k: v
            for k, v in os.environ.items()
            if k not in (
                "FREEBINDCRAFT_ASYNC_TMOL",
                "FREEBINDCRAFT_SCORE_ALT_THREADS",
                "BINDCRAFT_GPU_CO_TENANTS",
                "FREEBINDCRAFT_WORKERS_PER_GPU",
                "BINDCRAFT_WORKERS_PER_GPU",
                "CUDA_VISIBLE_DEVICES",
                "BINDCRAFT_WORKER_GPU_UUID",
                "BINDCRAFT_WORKER_GPU",
            )
        }
        with patch.dict(os.environ, base_env, clear=True):
            # 1. Positive probe cached across repeated async_tmol_enabled() calls.
            tmol_utils._reset_cuda_vram_cache()
            with patch.object(tmol_utils, "_is_apple_silicon", return_value=False), \
                 patch.object(tmol_utils.shutil, "which", return_value="/usr/bin/nvidia-smi") as mock_which, \
                 patch.object(tmol_utils.subprocess, "check_output", return_value="98304\n") as mock_smi:
                results = [tmol_utils.async_tmol_enabled() for _ in range(5)]
            self.assertEqual(results, [True] * 5)
            self.assertEqual(mock_smi.call_count, 1)
            self.assertEqual(mock_which.call_count, 1)

            # 2. Failed/None probe is also cached so hot path never re-spawns nvidia-smi.
            tmol_utils._reset_cuda_vram_cache()
            with patch.object(tmol_utils, "_is_apple_silicon", return_value=False), \
                 patch.object(tmol_utils.shutil, "which", return_value="/usr/bin/nvidia-smi") as mock_which_fail, \
                 patch.object(
                     tmol_utils.subprocess, "check_output", side_effect=OSError("nvidia-smi unavailable")
                 ) as mock_smi_fail:
                results_fail = [tmol_utils.async_tmol_enabled() for _ in range(5)]
            self.assertEqual(results_fail, [False] * 5)
            self.assertEqual(mock_smi_fail.call_count, 1)
            self.assertEqual(mock_which_fail.call_count, 1)

            # 3. Verify OS-aware default in _resolve_score_alt_threads matches updated docstrings.
            with patch.object(tmol_utils.sys, "platform", "darwin"):
                self.assertEqual(tmol_utils._resolve_score_alt_threads(4), 4)
                self.assertEqual(tmol_utils._resolve_score_alt_threads(1), 1)
            with patch.object(tmol_utils.sys, "platform", "linux"):
                self.assertEqual(tmol_utils._resolve_score_alt_threads(4), 1)
                self.assertEqual(tmol_utils._resolve_score_alt_threads(1), 1)


@unittest.skipUnless(_HAS_FULL_FUNCTIONS, "full BindCraft functions required")
class BindcraftAsyncOrchestrationTests(unittest.TestCase):
    """AST-sliced bindcraft.py driver tests verifying async overlap, dispatch identity, telemetry, and cleanup."""

    _DRIVER_CODE = None
    _BASE_SCORES = {
        "binder_score": -100.0,
        "surface_hydrophobicity": 0.25,
        "interface_sc": 0.72,
        "interface_packstat": None,
        "interface_dG": -32.5,
        "interface_dSASA": 1400.0,
        "interface_dG_SASA_ratio": -2.32,
        "interface_fraction": 20.0,
        "interface_hydrophobicity": 45.0,
        "interface_nres": 15,
        "interface_interface_hbonds": 6,
        "interface_hbond_percentage": 40.0,
        "interface_delta_unsat_hbonds": 1,
        "interface_delta_unsat_hbonds_percentage": 6.67,
    }

    @classmethod
    def _driver_code(cls):
        if cls._DRIVER_CODE is None:
            source = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
            start = next(
                i for i, n in enumerate(source.body)
                if isinstance(n, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == "script_start_time" for t in n.targets)
            )
            end = next(
                i for i, n in enumerate(source.body)
                if isinstance(n, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == "elapsed_time" for t in n.targets)
            )
            cls._DRIVER_CODE = compile(
                ast.fix_missing_locations(ast.Module(body=source.body[start:end], type_ignores=[])),
                str(ROOT / "bindcraft.py"),
                "exec",
            )
        return cls._DRIVER_CODE

    def _run_driver(
        self,
        sub_dir: Path,
        *,
        scoring_backend: str = "tmol",
        async_enabled: bool = True,
        relax_sleep: float = 0.0,
        score_sleep: float = 0.0,
        mono_sleep: float = 0.0,
        mono_raises: Exception | None = None,
        relax_raises: Exception | None = None,
        wrap_score_interface: bool = False,
        enable_telemetry: bool = False,
    ):
        paths = campaign_state.generate_directories(sub_dir)
        traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
        rec = {
            "mpnn": [],
            "accepted": [],
            "events": [],
            "batch_score_calls": 0,
            "single_score_calls": 0,
            "telemetry_records": [],
        }
        events_lock = threading.Lock()
        relax_entered = threading.Event()
        mono_entered = threading.Event()

        def log_event(ev):
            with events_lock:
                rec["events"].append(ev)

        class FakeTraj:
            aux = {"log": {"terminate": "", "ipSAE": 0.72}}
            _tmp = {"best": {"aux": {"log": {"plddt": 0.88, "ptm": 0.75, "i_ptm": 0.68, "pae": 0.12, "i_pae": 0.22, "ipSAE": 0.72}}}}
            def get_seq(self, get_best=True): return ["A" * 65]

        class FakeShutil:
            def copy(self, src, dst):
                name = os.path.basename(src)
                if dst == paths["Accepted"]:
                    rec["accepted"].append(name)
                if os.path.exists(src):
                    (Path(dst) / name).write_text(Path(src).read_text())

        class FakeRandom:
            def randint(self, *a, **k): return [1]
            def choice(self, values): return values[0]

        class FakeModel:
            def prep_inputs(self, **k): pass

        def fake_tmol_relax_batch(pairs, **kwargs):
            log_event("relax_start")
            relax_entered.set()
            if relax_sleep > 0:
                time.sleep(relax_sleep)
            if relax_raises is not None:
                raise relax_raises
            for _src, dst in pairs:
                Path(dst).write_text("RELAXED\n", encoding="utf-8")
            log_event("relax_end")
            return {"device": "cpu", "n_poses": len(pairs)}

        def fake_tmol_score_batch(pdb_files, **kwargs):
            rec["batch_score_calls"] += 1
            log_event("score_batch")
            if score_sleep > 0:
                time.sleep(score_sleep)
            out = []
            for p in pdb_files:
                m = 1 if "_model1" in os.path.basename(p) else 2
                s = dict(self._BASE_SCORES)
                s["interface_dG"] = -30.0 - m
                out.append((s, {"A": m}, f"B{m},B{m+10}"))
            return out

        def canonical_score_interface(pdb_path, binder_chain="B", **k):
            rec["single_score_calls"] += 1
            log_event("score_single")
            m = 1 if "_model1" in os.path.basename(pdb_path) else 2
            s = dict(self._BASE_SCORES)
            s["interface_dG"] = -30.0 - m
            return s, {"A": m}, f"B{m},B{m+10}"

        if wrap_score_interface:
            # Mimic a custom scorer decorated with @functools.wraps(pyrosetta_utils.score_interface)
            # whose __module__ happens to be "functions.pyrosetta_utils" — identity check must NOT bypass it!
            @functools.wraps(pyrosetta_utils.score_interface)
            def active_score_interface(pdb_path, binder_chain="B", **k):
                return canonical_score_interface(pdb_path, binder_chain=binder_chain, **k)
        else:
            active_score_interface = canonical_score_interface

        def fake_predict_complex(model, seq, mpnn_name, *a, **k):
            pairs = []
            stats = {}
            for m in (1, 2):
                p_in = Path(paths["MPNN"]) / f"{mpnn_name}_model{m}.pdb"
                p_out = Path(paths["MPNN/Relaxed"]) / f"{mpnn_name}_model{m}.pdb"
                p_in.write_text(f"M{m}\n", encoding="utf-8")
                pairs.append((str(p_in), str(p_out)))
                stats[m] = {"pLDDT": 0.85 + 0.05 * m, "pTM": 0.72, "i_pTM": 0.66, "pAE": 0.18, "i_pAE": 0.22, "ipSAE": 0.70}
            t_rel = time.monotonic()
            if k.get("backend") == "tmol":
                tmol_utils.tmol_relax_batch_subprocess(pairs)
            else:
                fake_tmol_relax_batch(pairs)
            tel = k.get("telemetry")
            if tel is not None:
                tel.add_sub("mpnn_relax_s", time.monotonic() - t_rel)
            return stats, True, {}

        def fake_predict_alone(model, seq, mpnn_name, *a, **k):
            log_event("mono_start")
            mono_entered.set()
            t_m = time.monotonic()
            if mono_sleep > 0:
                time.sleep(mono_sleep)
            if mono_raises is not None:
                raise mono_raises
            for m in (1, 2):
                (Path(paths["MPNN/Binder"]) / f"{mpnn_name}_model{m}.pdb").write_text(f"B{m}\n", encoding="utf-8")
            tel = k.get("telemetry")
            if tel is not None:
                tel.add_sub("af2_monomer_s", time.monotonic() - t_m)
            log_event("mono_end")
            return {1: {"pLDDT": 0.88, "pTM": 0.76, "pAE": 0.14}, 2: {"pLDDT": 0.89, "pTM": 0.77, "pAE": 0.13}}

        def _insert_data(csv_path, data_row, cols=None):
            if csv_path.endswith("mpnn.csv"):
                rec["mpnn"].append(dict(zip(design_labels, data_row)))

        class _FakeTelemetryRecorder:
            enabled = True

            def emit(self, kind, **fields):
                if kind == "trajectory":
                    rec["telemetry_records"].append(fields)

        advanced = dict(
            design_algorithm="4stage", enable_mpnn=True, num_seqs=1,
            force_reject_AA=False, omit_AAs="", optimise_beta=False, num_recycles_validation=3,
            af_params_dir="unused", predict_initial_guess=False, predict_bigbang=False,
            rm_template_seq_predict=False, rm_template_sc_predict=False,
            save_mpnn_fasta=False, remove_unrelaxed_complex=False, remove_binder_monomer=False,
            save_design_animations=False, remove_unrelaxed_trajectory=False,
            max_mpnn_sequences=1, start_monitoring=100, enable_rejection_check=False,
        )
        target = dict(
            design_path=str(sub_dir), binder_name="UBQ", starting_pdb=str(EXAMPLE_UBQ),
            chains="A", target_hotspot_residues="A44", lengths=[65, 65], number_of_final_designs=1,
        )
        env = dict(
            time=time, os=os, gc=gc, warnings=warnings,
            np=SimpleNamespace(random=FakeRandom(), arange=lambda a, b: list(range(a, b))),
            shutil=FakeShutil(), copy_dict=copy.deepcopy,
            args=SimpleNamespace(rank_by="i_pTM", max_attempts=1, attempts_per_length=1, accepted_per_length=1),
            cache_enabled=False, TrajectoryDesignRuntime=lambda: None,
            target_settings=target, advanced_settings=advanced, filters={}, design_paths=paths,
            mpnn_csv=str(sub_dir / "mpnn.csv"), trajectory_csv=str(sub_dir / "trajectories.csv"),
            final_csv=str(sub_dir / "final.csv"), failure_csv=str(sub_dir / "failures.csv"),
            rejected_mpnn_full_stats_csv=str(sub_dir / "rejected.csv"),
            filter_column_names_for_rejected_log=[],
            trajectory_labels=traj_labels, design_labels=design_labels, final_labels=final_labels,
            settings_file="target", filters_file="filters", advanced_file="advanced",
            design_models=[0], prediction_models=[0, 1], multimer_validation=False,
            use_pyrosetta=(scoring_backend == "pyrosetta"), scoring_backend=scoring_backend,
            pyrosetta_utils=SimpleNamespace(score_interface=canonical_score_interface),
            async_tmol_relax_scope=tmol_utils.async_tmol_relax_scope,
            async_tmol_enabled=tmol_utils.async_tmol_enabled,
            tmol_score_interface_batch_subprocess=fake_tmol_score_batch,
            check_accepted_designs=lambda *a, **k: len(rec["accepted"]) >= 1,
            check_n_trajectories=lambda *a, **k: False,
            load_helicity=lambda s: 0, binder_hallucination=lambda *a, **k: FakeTraj(),
            pr_relax=lambda *a, **k: None, calculate_clash_score=lambda *a: 0,
            calc_ss_percentage=lambda *a, **k: (50.0, 10.0, 40.0, 60.0, 10.0, 30.0, 0.88, 0.90),
            score_interface=active_score_interface,
            validate_design_sequence=lambda *a: "", target_pdb_rmsd=lambda *a: 0.5,
            unaligned_rmsd=lambda *a, **k: 0.4, insert_data=_insert_data,
            mpnn_gen_sequence=lambda *a, **k: {"seq": ["A" * 65], "score": [1.0], "seqid": [0.5]},
            mk_afdesign_model=lambda **k: FakeModel(),
            predict_binder_complex=fake_predict_complex,
            predict_binder_alone=fake_predict_alone,
            calculate_averages=generic_utils.calculate_averages,
            check_filters=lambda *a: True, clear_mem=lambda: None, clear_dssp_cache=lambda: None,
        )
        if enable_telemetry:
            env["_telemetry"] = _FakeTelemetryRecorder()
            env["_telemetry_mod"] = telemetry_utils

        def _intercept_relax_batch(pairs, **kwargs):
            active_scope = getattr(tmol_utils._ASYNC_TMOL_SCOPE_TLS, "scope", None)
            if active_scope is not None and active_scope.accepts_submission():
                return active_scope.submit_relax(pairs, **kwargs)
            return fake_tmol_relax_batch(pairs, **kwargs)

        with patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_TMOL": "1" if async_enabled else "0"}), \
             patch.object(tmol_utils, "tmol_relax_batch", side_effect=_intercept_relax_batch), \
             patch.object(tmol_utils, "tmol_score_interface_batch", side_effect=fake_tmol_score_batch), \
             contextlib.redirect_stdout(io.StringIO()):
            t0 = time.monotonic()
            exec(self._driver_code(), env)
            rec["elapsed_s"] = time.monotonic() - t0
        return rec

    def test_async_overlap_matches_sync_csv_and_overlaps_wall_time(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rec_sync = self._run_driver(
                root / "sync", scoring_backend="tmol", async_enabled=False, relax_sleep=0.18, mono_sleep=0.18
            )
            rec_async = self._run_driver(
                root / "async", scoring_backend="tmol", async_enabled=True, relax_sleep=0.18, mono_sleep=0.18
            )
            rec_openmm = self._run_driver(
                root / "openmm", scoring_backend="openmm", async_enabled=True, relax_sleep=0.02, mono_sleep=0.02
            )

            # 1. Exact CSV parity (ignoring elapsed time text column)
            self.assertEqual(len(rec_sync["mpnn"]), 1)
            self.assertEqual(len(rec_async["mpnn"]), 1)
            row_sync = {k: v for k, v in rec_sync["mpnn"][0].items() if k != "MPNN_Time"}
            row_async = {k: v for k, v in rec_async["mpnn"][0].items() if k != "MPNN_Time"}
            self.assertEqual(row_async, row_sync)
            self.assertEqual(rec_async["accepted"], rec_sync["accepted"])

            # 2. Async actually overlapped relax (0.18s) and mono (0.18s) -> total << 0.36s,
            #    and mono_start occurred BEFORE relax_end!
            self.assertLess(rec_async["elapsed_s"], rec_sync["elapsed_s"] - 0.08)
            self.assertLess(
                rec_async["events"].index("mono_start"),
                rec_async["events"].index("relax_end"),
                f"Expected mono_start before relax_end, got events={rec_async['events']}",
            )
            self.assertEqual(rec_async["batch_score_calls"], 1)
            self.assertEqual(rec_sync["batch_score_calls"], 1)

            # 3. Non-tmol backend (openmm) stays strictly sequential (relax_end -> score -> mono_start)
            self.assertLess(
                rec_openmm["events"].index("relax_end"),
                rec_openmm["events"].index("mono_start"),
                f"OpenMM must stay sequential, got events={rec_openmm['events']}",
            )
            self.assertEqual(rec_openmm["batch_score_calls"], 0)

    def test_wrapped_score_interface_identity_check_and_non_double_counted_telemetry(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # 1. A @functools.wraps(pyrosetta_utils.score_interface) custom scorer must NOT be bypassed.
            rec_wrapped = self._run_driver(
                root / "wrapped",
                scoring_backend="tmol",
                async_enabled=True,
                relax_sleep=0.02,
                mono_sleep=0.02,
                wrap_score_interface=True,
            )
            self.assertEqual(rec_wrapped["batch_score_calls"], 0)
            self.assertGreaterEqual(rec_wrapped["single_score_calls"], 2)

            # 2. Async telemetry records wait_seconds on foreground critical path and records
            #    background relax/score work separately without double-counting into mpnn_loop_total_s!
            rec_tel = self._run_driver(
                root / "tel",
                scoring_backend="tmol",
                async_enabled=True,
                relax_sleep=0.16,
                score_sleep=0.08,
                mono_sleep=0.10,
                enable_telemetry=True,
            )
            self.assertEqual(len(rec_tel["telemetry_records"]), 1)
            trec = rec_tel["telemetry_records"][0]
            mpnn_wall = trec["stages"]["mpnn_loop_total_s"]
            subs = trec["sub_stages"]
            bg = trec["async_work"]

            # Foreground critical-path wait recorded cleanly (~0.14s = 0.24s bg - 0.10s overlapped mono).
            self.assertGreater(subs["mpnn_tmol_async_wait_s"], 0.08)
            # Background work recorded separately in async_work, NOT added into mpnn_relax_s/mpnn_score_s!
            self.assertGreaterEqual(bg["tmol_relax_bg_s"], 0.14)
            self.assertGreaterEqual(bg["tmol_score_bg_s"], 0.06)
            self.assertLess(subs["mpnn_relax_s"], 0.05)
            self.assertLess(subs["mpnn_score_s"], 0.05)

            # Foreground MPNN sub-stages must NEVER double-count past mpnn_loop_total_s!
            fg_mpnn_sum = (
                subs["af2_complex_m1_s"]
                + subs["af2_complex_m2plus_s"]
                + subs["ipsae_val_s"]
                + subs["mpnn_relax_s"]
                + subs["val_prep_monomer_s"]
                + subs["af2_monomer_s"]
                + subs["monomer_align_rmsd_s"]
                + subs["mpnn_tmol_async_wait_s"]
                + subs["mpnn_score_s"]
                + subs["mpnn_csv_filter_io_s"]
            )
            self.assertLessEqual(fg_mpnn_sum, mpnn_wall + 0.02)

    def test_async_propagates_monomer_and_background_tmol_failures_cleanly(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # 1. Monomer failure cancels follow-up score and propagates monomer error cleanly.
            with self.assertRaisesRegex(RuntimeError, "monomer-boom"):
                self._run_driver(
                    root / "mono_fail",
                    scoring_backend="tmol",
                    async_enabled=True,
                    relax_sleep=0.10,
                    mono_sleep=0.01,
                    mono_raises=RuntimeError("monomer-boom"),
                )

            # 2. Background tmol failure propagates deterministically on join.
            with self.assertRaisesRegex(RuntimeError, "relax-boom"):
                self._run_driver(
                    root / "relax_fail",
                    scoring_backend="tmol",
                    async_enabled=True,
                    relax_sleep=0.05,
                    mono_sleep=0.02,
                    relax_raises=RuntimeError("relax-boom"),
                )


if __name__ == "__main__":
    unittest.main()
