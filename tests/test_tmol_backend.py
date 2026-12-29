from __future__ import annotations

import contextlib
import importlib.util
import io
import math
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import zipfile
import numpy as np
from Bio.PDB import PDBIO, PDBParser, Polypeptide, Superimposer
import concurrent.futures
import threading
import time

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from functions import pr_alternative_utils, tmol_utils
from functions.biopython_utils import is_aa

_HAS_FULL_FUNCTIONS = True

ROOT = Path(__file__).resolve().parents[1]

PDL1_PYROSETTA_ZIP = ROOT / "performance_data/pdl1_miniprotein/PDL1-pyrosetta.zip"

PDL1_SAMPLE_MEMBER = "3_PDL1_l66_s627125_mpnn8_model1.pdb"

def _extract_sample_pdb(dest_dir: Path, filename: str = PDL1_SAMPLE_MEMBER) -> Path:
    dest = dest_dir / filename
    with zipfile.ZipFile(PDL1_PYROSETTA_ZIP) as archive:
        dest.write_bytes(archive.read(PDL1_SAMPLE_MEMBER))
    return dest

def _set_chain_bfactors(pdb_path: Path, chain_bfactors: dict[str, float]) -> None:
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("bf", str(pdb_path))
    for chain in structure[0]:
        if chain.id in chain_bfactors:
            val = chain_bfactors[chain.id]
            for residue in chain:
                for atom in residue:
                    atom.set_bfactor(val)
    io_obj = PDBIO()
    io_obj.set_structure(structure)
    io_obj.save(str(pdb_path))

def _ca_rmsd(ref_pdb: Path, test_pdb: Path) -> float:
    parser = PDBParser(QUIET=True)
    ref_struct = parser.get_structure("ref", str(ref_pdb))
    test_struct = parser.get_structure("test", str(test_pdb))
    ref_ca = [
        res["CA"]
        for ch in ref_struct[0]
        for res in ch
        if is_aa(res, standard=True) and "CA" in res
    ]
    test_ca = [
        res["CA"]
        for ch in test_struct[0]
        for res in ch
        if is_aa(res, standard=True) and "CA" in res
    ]
    assert len(ref_ca) == len(test_ca) and len(ref_ca) > 0
    sup = Superimposer()
    sup.set_atoms(ref_ca, test_ca)
    return float(sup.rms)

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
        full_area = 4.0 * np.pi * (rq ** 2)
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

class TmolBackendCliAndRoutingTests(unittest.TestCase):
    def test_strict_env_hooks_disable_fallbacks_enforce_device_and_timeout(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src_pdb = _extract_sample_pdb(tmp_path)
            out_pdb = tmp_path / "strict_out.pdb"
            out_pdb2 = tmp_path / "strict_out2.pdb"

            # BINDCRAFT_TMOL_NO_FALLBACK=1 causes relax, relax_batch, and score to fail fast
            with patch.dict(
                os.environ,
                {
                    "BINDCRAFT_TMOL_NO_FALLBACK": "1",
                    "BINDCRAFT_TMOL_DEVICE": "cuda",
                    "BINDCRAFT_TMOL_TIMEOUT_SECONDS": "45",
                },
                clear=False,
            ):
                captured = {}

                def _fake_invoke(command, payload, timeout=None, persistent=None):
                    captured[command] = (dict(payload), timeout)
                    raise RuntimeError("simulated worker error")

                with patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=_fake_invoke), \
                     patch.object(tmol_utils.alt, "openmm_relax_subprocess") as mock_openmm:
                    with self.assertRaisesRegex(RuntimeError, "simulated worker error"):
                        tmol_utils.tmol_relax_subprocess(str(src_pdb), str(out_pdb))
                    mock_openmm.assert_not_called()
                    self.assertEqual(captured["relax"][0]["device"], "cuda")
                    self.assertEqual(captured["relax"][1], 45.0)

                    with self.assertRaisesRegex(RuntimeError, "simulated worker error"):
                        tmol_utils.tmol_relax_batch_subprocess(
                            [(str(src_pdb), str(out_pdb)), (str(src_pdb), str(out_pdb2))]
                        )
                    self.assertEqual(captured["relax_batch"][0]["device"], "cuda")
                    self.assertEqual(captured["relax_batch"][1], 45.0)

                sentinel_scores = {"interface_dSASA": 100.0, "interface_nres": 10}
                with patch.object(
                    tmol_utils.alt,
                    "pr_alternative_score_interface",
                    return_value=(dict(sentinel_scores), {"A": 1}, "B4"),
                ), patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=_fake_invoke):
                    with self.assertRaisesRegex(RuntimeError, "simulated worker error"):
                        tmol_utils.tmol_score_interface_subprocess(str(src_pdb), binder_chain="B")
                    self.assertEqual(captured["score"][0]["device"], "cuda")
                    self.assertEqual(captured["score"][1], 45.0)

                # Device mismatch reported by worker must raise even if worker returned ok
                with patch.object(
                    tmol_utils.alt,
                    "pr_alternative_score_interface",
                    return_value=(dict(sentinel_scores), {"A": 1}, "B4"),
                ), patch.object(
                    tmol_utils,
                    "_invoke_tmol_worker",
                    return_value={
                        "device": "cpu",
                        "binder_score": -100.0,
                        "interface_dG": -20.0,
                        "interface_interface_hbonds": 4,
                        "interface_delta_unsat_hbonds": 2,
                    },
                ):
                    with self.assertRaisesRegex(RuntimeError, "expected 'cuda'"):
                        tmol_utils.tmol_score_interface_subprocess(str(src_pdb), binder_chain="B")

            # Invalid timeout values fail fast instead of becoming unbounded
            for bad_timeout in ("0", "-5", "nan", "inf", "abc"):
                with self.subTest(bad_timeout=bad_timeout), \
                     patch.dict(os.environ, {"BINDCRAFT_TMOL_TIMEOUT_SECONDS": bad_timeout}, clear=False):
                    with self.assertRaises(ValueError):
                        tmol_utils._resolve_tmol_timeout(None)

            # Invalid device value fails fast
            with patch.dict(os.environ, {"BINDCRAFT_TMOL_DEVICE": "tpu"}, clear=False):
                with self.assertRaises(ValueError):
                    tmol_utils._resolve_tmol_device(None)

@unittest.skipUnless(tmol_utils.is_tmol_available(), "tmol is not installed in current Python")
class TmolPhysicsIntegrationTests(unittest.TestCase):
    def setUp(self):
        self.addCleanup(tmol_utils.shutdown_tmol_worker)

    def test_multisegment_target_deconcatenation_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src_pdb = _extract_sample_pdb(tmp_path)
            _set_chain_bfactors(src_pdb, {"A": 33.25, "B": 77.5})

            # Create a synthetic two-chain starting PDB matching chain A's 115 target residues (50 + 65).
            parser = PDBParser(QUIET=True)
            src_struct = parser.get_structure("src", str(src_pdb))
            a_residues = [res for res in src_struct[0]["A"] if Polypeptide.is_aa(res, standard=True)]
            self.assertEqual(len(a_residues), 115)

            starting_pdb = tmp_path / "starting_two_chain.pdb"
            # Split src_pdb chain A into A (50 aa) and C (65 aa) in starting_pdb
            from functions.biopython_utils import split_chain_into_subchains

            two_chain_raw = tmp_path / "two_chain_raw.pdb"
            split_chain_into_subchains(str(src_pdb), "A", [50, 65], ["A", "C"], str(two_chain_raw))
            two_struct = parser.get_structure("two", str(two_chain_raw))
            del two_struct[0]["B"]
            io_obj = PDBIO()
            io_obj.set_structure(two_struct)
            io_obj.save(str(starting_pdb))

            out_pdb = tmp_path / "deconcat_relaxed.pdb"
            perf = {}
            captured_score_inputs = []
            orig_invoke = tmol_utils._invoke_tmol_worker

            def _spy_invoke(command, payload, timeout=None, persistent=None):
                if command == "score":
                    captured_score_inputs.append(payload["input"])
                    # Verify the deconcatenated temp file exists and has split chains C, D plus binder B.
                    spy_struct = parser.get_structure("spy", payload["input"])
                    self.assertEqual([ch.id for ch in spy_struct[0]], ["C", "D", "B"])
                return orig_invoke(command, payload, timeout=timeout, persistent=persistent)

            with patch.dict(
                os.environ,
                {"BINDCRAFT_STARTING_PDB": str(starting_pdb), "BINDCRAFT_TARGET_CHAINS": "A,C"},
            ):
                work_in, deconcat_tmp, reconcat_spec = tmol_utils._prepare_deconcat_pdb(str(src_pdb))
                self.assertIsNotNone(deconcat_tmp)
                self.assertEqual(reconcat_spec, (["C", "D"], "A"))
                if deconcat_tmp and os.path.isfile(deconcat_tmp):
                    os.remove(deconcat_tmp)

                tmol_utils.tmol_relax_subprocess(
                    str(src_pdb), str(out_pdb), fallback_to_openmm=False, perf_report=perf
                )

                # Scoring must also de-concatenate chain A -> C, D and clean up the temporary PDB.
                with patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=_spy_invoke):
                    scores_deconcat, _, _ = tmol_utils.tmol_score_interface_subprocess(
                        str(out_pdb), binder_chain="B", fallback_to_alt=False
                    )

            self.assertEqual(len(captured_score_inputs), 1)
            self.assertNotEqual(captured_score_inputs[0], str(out_pdb))
            self.assertFalse(os.path.exists(captured_score_inputs[0]))
            self.assertLess(scores_deconcat["binder_score"], 0.0)
            self.assertLess(scores_deconcat["interface_dG"], 0.0)
            self.assertIsNone(scores_deconcat["interface_packstat"])
            self.assertGreaterEqual(scores_deconcat["interface_delta_unsat_hbonds"], 0)

            self.assertFalse(perf.get("used_fallback"))
            out_struct = parser.get_structure("out", str(out_pdb))
            self.assertEqual([ch.id for ch in out_struct[0]], ["A", "B"])
            out_a_res = [r for r in out_struct[0]["A"] if is_aa(r, standard=True)]
            out_b_res = [r for r in out_struct[0]["B"] if is_aa(r, standard=True)]
            self.assertEqual(len(out_a_res), 115)
            self.assertEqual(len(out_b_res), 66)
            self.assertLess(_ca_rmsd(src_pdb, out_pdb), 1.5)
            self.assertAlmostEqual(out_a_res[0]["CA"].get_bfactor(), 33.25, places=2)
            self.assertAlmostEqual(out_b_res[0]["CA"].get_bfactor(), 77.5, places=2)

            # Verify _resolve_chain_masks selects ALL non-binder chains (C + D = 115 residues).
            if importlib.util.find_spec("tmol") is not None:
                import torch
                import tmol
                from functions import tmol_worker

                split_pdb = tmp_path / "split_for_masks.pdb"
                split_chain_into_subchains(str(out_pdb), "A", [50, 65], ["C", "D"], str(split_pdb))
                ps_multi = tmol.pose_stack_from_file(
                    str(split_pdb), torch.device("cpu"), no_optH=True, packer_seed=0
                )
                mask_a, mask_b = tmol_worker._resolve_chain_masks(
                    ps_multi, binder_chain="B", target_chain="A"
                )
                self.assertEqual(int(mask_a[0].sum().item()), 115)
                self.assertEqual(int(mask_b[0].sum().item()), 66)

                # Even if target chains are A + C (where A exists), C must still be included in mask_a.
                split_ac_pdb = tmp_path / "split_ac_for_masks.pdb"
                split_chain_into_subchains(str(out_pdb), "A", [50, 65], ["A", "C"], str(split_ac_pdb))
                ps_ac = tmol.pose_stack_from_file(
                    str(split_ac_pdb), torch.device("cpu"), no_optH=True, packer_seed=0
                )
                mask_ac, mask_b2 = tmol_worker._resolve_chain_masks(
                    ps_ac, binder_chain="B", target_chain="A"
                )
                self.assertEqual(int(mask_ac[0].sum().item()), 115)
                self.assertEqual(int(mask_b2[0].sum().item()), 66)

    @unittest.skipUnless(importlib.util.find_spec("tmol") is not None, "tmol not importable in current Python")
    def test_fa_ljrep_and_constraint_restored_after_relax_exception_and_in_score(self):
        import torch
        import tmol
        from functions import tmol_worker

        with tempfile.TemporaryDirectory() as tmp:
            src_pdb = _extract_sample_pdb(Path(tmp))
            dev = torch.device("cpu")
            ps = tmol.pose_stack_from_file(str(src_pdb), dev, no_optH=True, packer_seed=0)
            sfxn = tmol_worker._get_clean_beta2016_score_function(dev)
            baseline_ljrep = float(sfxn.get_weight(tmol.ScoreType.fa_ljrep))
            self.assertAlmostEqual(baseline_ljrep, 0.55, places=5)
            self.assertEqual(float(sfxn.get_weight(tmol.ScoreType.constraint)), 0.0)

            def _failing_fast_relax(pose_stack, score_fn, **kwargs):
                # Mimic tmol.fast_relax ramping fa_ljrep down mid-schedule before crashing.
                score_fn.set_weight(tmol.ScoreType.fa_ljrep, 0.022)
                score_fn.set_weight(tmol.ScoreType.constraint, 0.25)
                raise RuntimeError("simulated mid-ramp relax crash")

            with patch.object(tmol, "fast_relax", side_effect=_failing_fast_relax):
                with self.assertRaisesRegex(RuntimeError, "simulated mid-ramp relax crash"):
                    tmol_worker._run_fast_relax_stack(
                        ps, sfxn, num_repeats=1, constrain_coords=True, constraint_weight=1.0
                    )

            # Both memoized weights must be restored immediately in finally:.
            self.assertAlmostEqual(
                float(sfxn.get_weight(tmol.ScoreType.fa_ljrep)), baseline_ljrep, places=5
            )
            self.assertEqual(float(sfxn.get_weight(tmol.ScoreType.constraint)), 0.0)

            # Scoring must also self-heal if memoized sfxn was corrupted beforehand.
            clean_res = tmol_worker.run_tmol_score(str(src_pdb), device="cpu", seed=0)
            sfxn.set_weight(tmol.ScoreType.fa_ljrep, 0.022)
            sfxn.set_weight(tmol.ScoreType.constraint, 2.5)
            healed_res = tmol_worker.run_tmol_score(str(src_pdb), device="cpu", seed=0)
            self.assertAlmostEqual(
                float(sfxn.get_weight(tmol.ScoreType.fa_ljrep)), 0.55, places=5
            )
            self.assertEqual(float(sfxn.get_weight(tmol.ScoreType.constraint)), 0.0)
            self.assertEqual(healed_res["bound_energy"], clean_res["bound_energy"])
            self.assertEqual(healed_res["interface_dG"], clean_res["interface_dG"])

    @unittest.skipUnless(importlib.util.find_spec("tmol") is not None, "tmol not importable in current Python")
    def test_buried_unsat_hbonds_three_regimes_and_real_complex(self):
        import torch
        import tmol
        from functions import tmol_worker

        with tempfile.TemporaryDirectory() as tmp:
            src_pdb = _extract_sample_pdb(Path(tmp))
            ps_ref = tmol.pose_stack_from_file(
                str(src_pdb), torch.device("cpu"), no_optH=True, packer_seed=0
            )
            sfxn = tmol_worker._get_clean_beta2016_score_function(torch.device("cpu"))
            sfxn.render_block_pair_scoring_module(ps_ref)

            # Real PDL1 complex: bound has buried unsats and H-bonds; 50 A separation has 0 of both.
            ma_ref, mb_ref = tmol_worker._resolve_chain_masks(ps_ref, "B", "A")
            unsat_bound = tmol_worker._count_buried_unsat_hbonds(ps_ref, sfxn, ma_ref, mb_ref)
            self.assertGreaterEqual(unsat_bound, 1)

            ps_sep = ps_ref.clone()
            cm_b = tmol_worker.res_mask_to_coord_mask(ps_sep, mb_ref)
            sc = ps_sep.coords.clone()
            sc[:, cm_b[0], 0] += 50.0
            ps_sep.coords = sc
            self.assertEqual(
                tmol_worker._count_buried_unsat_hbonds(ps_sep, sfxn, ma_ref, mb_ref), 0
            )

            # Controlled 3-regime synthetic test using real PRO (single polar atom O) and ALA BlockTypes:
            #   1) Exposed polar O -> 0 unsats
            #   2) Buried unsatisfied polar O -> 1 unsat
            #   3) Buried polar O satisfied by linear N-H...O H-bond -> 0 unsats
            pro_idx = next(
                i for i in range(ps_ref.max_n_blocks) if ps_ref.block_type(0, i).name == "PRO"
            )
            ala_idx = next(
                i for i in range(ps_ref.max_n_blocks) if ps_ref.block_type(0, i).name == "ALA"
            )
            bt_pro = ps_ref.block_type(0, pro_idx)
            bt_ala = ps_ref.block_type(0, ala_idx)

            o_off = int(ps_ref.block_coord_offset[0, pro_idx])
            pro_c0 = ps_ref.coords[0, o_off : o_off + bt_pro.n_atoms].detach().cpu().numpy().copy()
            o_loc = next(i for i, a in enumerate(bt_pro.atoms) if a.name == "O")
            c_loc = next(i for i, a in enumerate(bt_pro.atoms) if a.name == "C")
            pro_c0 -= pro_c0[o_loc]
            ex = pro_c0[o_loc] - pro_c0[c_loc]
            ex /= np.linalg.norm(ex)
            tmp_v = np.array([0.0, 1.0, 0.0]) if abs(ex[1]) < 0.9 else np.array([0.0, 0.0, 1.0])
            ey = np.cross(ex, tmp_v)
            ey /= np.linalg.norm(ey)
            ez = np.cross(ex, ey)
            pro_a = pro_c0 @ np.stack([ex, ey, ez], axis=0).T  # O at origin, C along -X

            ring_inds = [i for i, a in enumerate(bt_pro.atoms) if a.name in ("CA", "CB", "CG", "CD")]
            base_cage = pro_a - np.mean(pro_a[ring_inds], axis=0)
            uo = base_cage[o_loc] / np.linalg.norm(base_cage[o_loc])
            tv = np.array([0.0, 1.0, 0.0]) if abs(uo[1]) < 0.9 else np.array([0.0, 0.0, 1.0])
            vy = np.cross(uo, tv)
            vy /= np.linalg.norm(vy)
            vz = np.cross(uo, vy)
            base_cage = base_cage @ np.stack([uo, vy, vz], axis=0).T

            def _rot_x_to(direction):
                d = np.asarray(direction, dtype=np.float64)
                d /= np.linalg.norm(d)
                ref = np.array([0.0, 1.0, 0.0]) if abs(d[1]) < 0.9 else np.array([0.0, 0.0, 1.0])
                y = np.cross(d, ref)
                y /= np.linalg.norm(y)
                z = np.cross(d, y)
                return np.stack([d, y, z], axis=1)

            cage_dirs = [
                [1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1],
                [1, 1, 0], [1, -1, 0], [1, 0, 1], [1, 0, -1],
            ]
            cage_blocks = []
            for d in cage_dirs:
                dv = np.asarray(d, dtype=np.float64)
                dv /= np.linalg.norm(dv)
                cage_blocks.append((bt_pro, (base_cage @ _rot_x_to(dv).T) + 2.9 * dv))

            def _make_stub_stack(blocks_a, blocks_b):
                all_blks = blocks_a + blocks_b
                coords_list, offsets, cur = [], [], 0
                for bt, c in all_blks:
                    offsets.append(cur)
                    coords_list.append(c)
                    cur += bt.n_atoms
                coords = torch.tensor(np.concatenate(coords_list, axis=0)[None, :, :], dtype=torch.float32)
                bti = torch.arange(len(all_blks), dtype=torch.int32)[None, :]
                bco = torch.tensor([offsets], dtype=torch.int32)
                ma = torch.tensor([[i < len(blocks_a) for i in range(len(all_blks))]], dtype=torch.bool)
                return (
                    SimpleNamespace(
                        coords=coords,
                        block_type_ind=bti,
                        block_coord_offset=bco,
                        block_type=lambda _pi, bi: all_blks[bi][0],
                    ),
                    ma,
                    ~ma,
                )

            # 1) Exposed polar O
            cage_far = [(bt, c + np.array([40.0, 0.0, 0.0])) for bt, c in cage_blocks]
            ps_exp, ma_e, mb_e = _make_stub_stack([(bt_pro, pro_a)], cage_far)
            self.assertEqual(tmol_worker._count_buried_unsat_hbonds(ps_exp, sfxn, ma_e, mb_e), 0)

            # 2) Buried unsatisfied polar O
            ps_bur, ma_u, mb_u = _make_stub_stack([(bt_pro, pro_a)], cage_blocks)
            self.assertEqual(tmol_worker._count_buried_unsat_hbonds(ps_bur, sfxn, ma_u, mb_u), 1)

            # 3) Buried polar O satisfied by linear ALA N-H...O H-bond
            ala_off = int(ps_ref.block_coord_offset[0, ala_idx])
            ala_c0 = ps_ref.coords[0, ala_off : ala_off + bt_ala.n_atoms].detach().cpu().numpy().copy()
            n_loc = next(i for i, a in enumerate(bt_ala.atoms) if a.name == "N")
            h_loc = next(i for i, a in enumerate(bt_ala.atoms) if a.name == "H")
            ala_c0 -= ala_c0[h_loc]
            uhn = ala_c0[n_loc] - ala_c0[h_loc]
            uhn /= np.linalg.norm(uhn)
            tv2 = np.array([0.0, 1.0, 0.0]) if abs(uhn[1]) < 0.9 else np.array([0.0, 0.0, 1.0])
            vy2 = np.cross(uhn, tv2)
            vy2 /= np.linalg.norm(vy2)
            vz2 = np.cross(uhn, vy2)
            ala_donor = ala_c0 @ np.stack([uhn, vy2, vz2], axis=0).T + np.array([1.90, 0.0, 0.0])
            ps_sat, ma_s, mb_s = _make_stub_stack([(bt_pro, pro_a)], [(bt_ala, ala_donor)] + cage_blocks[1:])
            self.assertEqual(tmol_worker._count_buried_unsat_hbonds(ps_sat, sfxn, ma_s, mb_s), 0)

    @unittest.skipUnless(importlib.util.find_spec("tmol") is not None, "tmol not importable in current Python")
    def test_interchain_disulfide_does_not_explode_interface_dG(self):
        from Bio.PDB import Chain
        from functions import tmol_worker

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src_pdb = _extract_sample_pdb(tmp_path)

            # Extract two non-clashing segments around PD-L1's native CYD(23)-CYD(97) disulfide
            # into separate chains A (residues 16..34) and B (residues 88..106).
            parser = PDBParser(QUIET=True)
            struct = parser.get_structure("ss", str(src_pdb))
            model = struct[0]
            res_a = [r for r in model["A"] if is_aa(r, standard=True)]
            del model["B"]

            seg_a = res_a[15:34]
            seg_b = res_a[87:106]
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

            ss_pdb = tmp_path / "interchain_disulfide.pdb"
            io_obj = PDBIO()
            io_obj.set_structure(struct)
            io_obj.save(str(ss_pdb))

            stderr_buf = io.StringIO()
            with contextlib.redirect_stderr(stderr_buf):
                res = tmol_worker.run_tmol_score(
                    str(ss_pdb), binder_chain="B", target_chain="A", device="cpu", seed=0
                )

            # binder_score must match the bound-pose binder subtotal (consistent with Rosetta
            # TotalEnergyMetric on ChainSelector(binder_chain)), while interface_dG stays finite
            # and bounded via monomer-separated scoring.
            import torch
            import tmol

            ps_ss = tmol.pose_stack_from_file(
                str(ss_pdb), torch.device("cpu"), no_optH=True, packer_seed=0
            )
            sfxn = tmol_worker._get_clean_beta2016_score_function(torch.device("cpu"))
            pair_total = sfxn.render_block_pair_scoring_module(ps_ss)(
                ps_ss.coords, sum_terms=False, apply_weights=True
            ).sum(dim=0)
            _, mask_b = tmol_worker._resolve_chain_masks(ps_ss, binder_chain="B", target_chain="A")
            expected_bound_binder = float(
                tmol_worker.per_residue_block_pair_energies(pair_total)[mask_b].sum().item()
            )

            self.assertEqual(res["interchain_covalent_links"], 1)
            self.assertIn("Interchain covalent bond", stderr_buf.getvalue())
            self.assertIsNotNone(res["interface_dG"])
            self.assertIsNotNone(res["binder_score"])
            self.assertTrue(math.isfinite(res["interface_dG"]))
            self.assertTrue(math.isfinite(res["binder_score"]))
            self.assertAlmostEqual(res["binder_score"], expected_bound_binder, places=4)
            # Must be physically bounded (previously exploded to ~ -2.4e6 REU!).
            self.assertLess(abs(res["interface_dG"]), 500.0)
            self.assertLess(abs(res["binder_score"]), 500.0)

            # End-to-end through tmol_score_interface must propagate the finite monomer-separated dG.
            scores, _, _ = tmol_utils.tmol_score_interface(
                str(ss_pdb), binder_chain="B", use_subprocess=False, fallback_to_alt=False
            )
            self.assertAlmostEqual(scores["interface_dG"], round(res["interface_dG"], 2), places=2)
            self.assertAlmostEqual(scores["binder_score"], round(expected_bound_binder, 2), places=2)
            self.assertIsNone(scores["interface_packstat"])

            # If monomer scoring fails, interface_dG and dG_SASA_ratio propagate as None cleanly
            # while bound-pose binder_score is preserved.
            with patch.object(
                tmol_worker, "_compute_monomer_separated_dg", return_value=(None, None)
            ):
                scores_none, _, _ = tmol_utils.tmol_score_interface(
                    str(ss_pdb), binder_chain="B", use_subprocess=False, fallback_to_alt=True
                )
            self.assertIsNone(scores_none["interface_dG"])
            self.assertIsNone(scores_none["interface_dG_SASA_ratio"])
            self.assertAlmostEqual(
                scores_none["binder_score"], round(expected_bound_binder, 2), places=2
            )

@unittest.skipUnless(
    importlib.util.find_spec("tmol") is not None and importlib.util.find_spec("torch") is not None,
    "tmol/torch not importable in current Python",
)
class FusedRelaxAndScoreParityTests(unittest.TestCase):
    def setUp(self):
        self.addCleanup(tmol_utils.shutdown_tmol_worker)

    def test_fused_relax_and_score_exact_zero_reu_parity_against_reloaded_pdb(self):
        from functions import tmol_worker

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src = _extract_sample_pdb(tmp_path)
            out_unaligned = tmp_path / "fused_raw.pdb"
            out_aligned = tmp_path / "fused_aligned.pdb"

            # 1) Single pose without alignment -> must match run_tmol_score(out) bit-for-bit (0.00 REU)
            fused_raw = tmol_worker.run_tmol_relax_and_score(
                str(src),
                str(out_unaligned),
                align_to_input=False,
                round_pdb_coords=True,
                device="cpu",
                seed=0,
            )
            reloaded_raw = tmol_worker.run_tmol_score(
                str(out_unaligned),
                device="cpu",
                seed=0,
            )
            for key in (
                "bound_energy",
                "separated_energy",
                "binder_score",
                "interface_dG",
                "interface_interface_hbonds",
                "interface_delta_unsat_hbonds",
            ):
                self.assertEqual(
                    fused_raw["score"][key],
                    reloaded_raw[key],
                    f"Non-zero diff on {key}: fused={fused_raw['score'][key]} vs reloaded={reloaded_raw[key]}",
                )

            # 2) Single pose WITH align_to_input=True -> written PDB is CA-aligned AND matches reload bit-for-bit!
            fused_aln = tmol_worker.run_tmol_relax_and_score(
                str(src),
                str(out_aligned),
                align_to_input=True,
                round_pdb_coords=True,
                device="cpu",
                seed=0,
            )
            reloaded_aln = tmol_worker.run_tmol_score(
                str(out_aligned),
                device="cpu",
                seed=0,
            )
            for key in (
                "bound_energy",
                "separated_energy",
                "binder_score",
                "interface_dG",
                "interface_interface_hbonds",
                "interface_delta_unsat_hbonds",
            ):
                self.assertEqual(
                    fused_aln["score"][key],
                    reloaded_aln[key],
                    f"Aligned fused diff on {key}: {fused_aln['score'][key]} vs {reloaded_aln[key]}",
                )

            # 3) 2-pose batch through tmol_utils.tmol_relax_and_score_batch (in-process)
            src2 = tmp_path / "sample2.pdb"
            src2.write_text(src.read_text(encoding="utf-8"), encoding="utf-8")
            dst1 = tmp_path / "final1.pdb"
            dst2 = tmp_path / "final2.pdb"
            relax_meta, score_list = tmol_utils.tmol_relax_and_score_batch(
                [(str(src), str(dst1)), (str(src2), str(dst2))],
                use_subprocess=False,
                device="cpu",
                seed=0,
                fallback_to_openmm=False,
                fallback_to_alt=False,
            )
            self.assertEqual(relax_meta["n_poses"], 2)
            self.assertEqual(len(score_list), 2)
            self.assertTrue(dst1.is_file() and dst2.is_file())

            # Re-scoring finalized PDBs (after B-factor restore & clean) MUST match fused scores 0.00 REU!
            rescore_list = tmol_utils.tmol_score_interface_batch(
                [str(dst1), str(dst2)],
                use_subprocess=False,
                device="cpu",
                seed=0,
                fallback_to_alt=False,
            )
            for idx in range(2):
                fused_scores = score_list[idx][0]
                ref_scores = rescore_list[idx][0]
                for key in (
                    "binder_score",
                    "interface_dG",
                    "interface_dG_SASA_ratio",
                    "interface_dSASA",
                    "interface_interface_hbonds",
                    "interface_delta_unsat_hbonds",
                ):
                    self.assertEqual(
                        fused_scores[key],
                        ref_scores[key],
                        f"Pose {idx} finalized PDB diff on {key}: fused={fused_scores[key]} vs ref={ref_scores[key]}",
                    )

@unittest.skipUnless(importlib.util.find_spec("tmol") is not None, "tmol not importable in current Python")
class VectorizedSasaAndBatchScoringParityTests(unittest.TestCase):
    """Standalone worker tests runnable in isolated ``tmol-venv`` without matplotlib/jax."""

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
        full_area = 4.0 * np.pi * (rq ** 2)

        ref = _reference_compute_atomic_sasa([0], coords, radii, probe_radius=probe)[0]
        got_batch = tmol_worker._compute_atomic_sasa([0], coords, radii, probe_radius=probe)[0]
        self.assertEqual(got_batch, ref)
        self.assertAlmostEqual(ref, full_area / 8192.0, places=12)
        self.assertLess(got_batch, 0.01)

@unittest.skipUnless(_HAS_FULL_FUNCTIONS, "full BindCraft functions required")
class FreeSasaThreadSafetyTests(unittest.TestCase):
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

if __name__ == "__main__":
    unittest.main()
