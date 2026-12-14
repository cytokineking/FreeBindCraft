"""Unit and integration tests for Wave 3 Lane 1D tmol pipeline optimizations.

Covers:
1. Pressure-triggered / periodic device cache release in ``functions/tmol_worker.py``.
2. FastRelax ``release_between_stages`` policy and guaranteed retained-state cleanup.
3. Fused ``relax_and_score`` / ``relax_and_score_batch`` RPC, exact PDB 3-decimal
   coordinate rounding (0.00 REU parity), in-worker Kabsch CA alignment, fast B-factor
   restore preserving coordinates byte-for-byte, and fallback safety.
4. Bounded depth=1 ``AsyncTmolDrainSlot``, ``async_tmol_cross_traj_enabled`` VRAM/co-tenant
   gating, ``predict_scheduler_next_length_if_invariant``, and AST-sliced ``bindcraft.py``
   multi-trajectory + multi-MPNN overlap with exact CSV/rejection/stop/error parity.
"""
from __future__ import annotations

import ast
import contextlib
import copy
import importlib.util
import io
import os
from pathlib import Path
import sys
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import MagicMock, patch
import warnings
import zipfile

import numpy as np
from Bio.PDB import PDBParser, Polypeptide, Superimposer

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from functions import campaign_state, generic_utils, telemetry_utils, tmol_utils, trajectory_scheduler

PDL1_PYROSETTA_ZIP = ROOT / "performance_data/pdl1_miniprotein/PDL1-pyrosetta.zip"
PDL1_SAMPLE_MEMBER = "3_PDL1_l66_s627125_mpnn8_model1.pdb"
EXAMPLE_UBQ = ROOT / "example/ubiquitin_1ubq.pdb"


def _extract_sample_pdb(dest_dir: Path, name: str = PDL1_SAMPLE_MEMBER) -> Path:
    dest = dest_dir / name
    with zipfile.ZipFile(PDL1_PYROSETTA_ZIP) as archive:
        dest.write_bytes(archive.read(PDL1_SAMPLE_MEMBER))
    return dest


@unittest.skipUnless(
    importlib.util.find_spec("tmol") is not None and importlib.util.find_spec("torch") is not None,
    "tmol/torch not importable in current Python",
)
class TmolWorkerCacheAndFastRelaxPolicyTests(unittest.TestCase):
    def setUp(self):
        from functions import tmol_worker

        self.tw = tmol_worker
        self._orig_req_count = tmol_worker._SERVE_REQUEST_COUNT

    def tearDown(self):
        self.tw._SERVE_REQUEST_COUNT = self._orig_req_count

    def test_pressure_triggered_cache_release_skips_below_threshold_and_flushes_on_pressure(self):
        tw = self.tw
        tw._SERVE_REQUEST_COUNT = 0
        reserved_box = {"bytes": 400 * 1024 * 1024}  # 400 MiB

        with patch.dict(
            os.environ,
            {
                "FREEBINDCRAFT_TMOL_CACHE_POLICY": "pressure",
                "FREEBINDCRAFT_TMOL_CUDA_CACHE_MAX_RESERVED_MIB": "1024",
                "FREEBINDCRAFT_TMOL_GC_INTERVAL": "4",
            },
            clear=False,
        ), patch.object(tw.torch.cuda, "is_available", return_value=True), \
             patch.object(tw, "_query_cuda_device_vram_gib", return_value=96.0), \
             patch.object(tw.torch.cuda, "memory_reserved", side_effect=lambda *_a, **_kw: reserved_box["bytes"]), \
             patch.object(tw.torch.cuda, "empty_cache") as mock_empty, \
             patch.object(tw.gc, "collect") as mock_gc:

            # Requests 1..3 below 1024 MiB threshold -> ZERO gc.collect(), ZERO empty_cache()!
            for _ in range(3):
                info = tw._maybe_release_device_cache(device="cuda")
                self.assertFalse(info["released"])
                self.assertFalse(info["gc_ran"])
                self.assertEqual(info["reason"], "below_threshold")
            self.assertEqual(mock_gc.call_count, 0)
            self.assertEqual(mock_empty.call_count, 0)

            # Request 4 hits gc_interval=4 -> runs gc.collect() ONLY (still below threshold -> no empty_cache)
            info4 = tw._maybe_release_device_cache(device="cuda")
            self.assertTrue(info4["gc_ran"])
            self.assertFalse(info4["released"])
            self.assertEqual(info4["reason"], "periodic_gc_only")
            self.assertEqual(mock_gc.call_count, 1)
            self.assertEqual(mock_empty.call_count, 0)

            # Request 5 exceeds 1024 MiB threshold -> immediate gc.collect() + empty_cache()!
            reserved_box["bytes"] = 1200 * 1024 * 1024
            info5 = tw._maybe_release_device_cache(device="cuda")
            self.assertTrue(info5["released"])
            self.assertEqual(info5["reason"], "vram_pressure")
            self.assertEqual(mock_gc.call_count, 2)
            self.assertEqual(mock_empty.call_count, 1)

            # Force=True always flushes unconditionally (used on errors/OOM)
            reserved_box["bytes"] = 100 * 1024 * 1024
            info_f = tw._maybe_release_device_cache(force=True, device="cuda")
            self.assertTrue(info_f["released"])
            self.assertEqual(info_f["reason"], "forced")
            self.assertEqual(mock_gc.call_count, 3)
            self.assertEqual(mock_empty.call_count, 2)

    def test_always_and_periodic_cache_policies_and_invalid_env_validation(self):
        tw = self.tw
        tw._SERVE_REQUEST_COUNT = 0
        with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_CACHE_POLICY": "always"}, clear=False), \
             patch.object(tw, "_release_device_cache") as mock_rel:
            info = tw._maybe_release_device_cache(device="cuda")
            self.assertTrue(info["released"])
            self.assertEqual(info["reason"], "always")
            mock_rel.assert_called_once()

        tw._SERVE_REQUEST_COUNT = 0
        with patch.dict(
            os.environ,
            {
                "FREEBINDCRAFT_TMOL_CACHE_POLICY": "periodic",
                "FREEBINDCRAFT_TMOL_GC_INTERVAL": "2",
                "FREEBINDCRAFT_TMOL_CUDA_CACHE_MAX_RESERVED_MIB": "2048",
            },
            clear=False,
        ), patch.object(tw.torch.cuda, "is_available", return_value=True), \
             patch.object(tw, "_query_cuda_device_vram_gib", return_value=96.0), \
             patch.object(tw.torch.cuda, "memory_reserved", return_value=200 * 1024 * 1024), \
             patch.object(tw.torch.cuda, "empty_cache") as mock_empty, \
             patch.object(tw.gc, "collect") as mock_gc:
            self.assertFalse(tw._maybe_release_device_cache(device="cuda")["released"])
            info2 = tw._maybe_release_device_cache(device="cuda")
            self.assertTrue(info2["released"])
            self.assertEqual(info2["reason"], "periodic")
            self.assertEqual(mock_gc.call_count, 1)
            self.assertEqual(mock_empty.call_count, 1)

        with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_CACHE_POLICY": "bogus"}, clear=False):
            with self.assertRaises(ValueError):
                tw._resolve_cache_policy("cuda")
        with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_CUDA_CACHE_MAX_RESERVED_MIB": "-5"}, clear=False):
            with self.assertRaises(ValueError):
                tw._resolve_cuda_cache_max_reserved_bytes()
        with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_GC_INTERVAL": "-1"}, clear=False):
            with self.assertRaises(ValueError):
                tw._resolve_cuda_gc_interval()

    def test_serve_request_forces_cache_release_on_exception(self):
        tw = self.tw
        with patch.object(tw, "run_tmol_relax", side_effect=RuntimeError("CUDA OOM")), \
             patch.object(tw, "_maybe_release_device_cache") as mock_maybe:
            with self.assertRaisesRegex(RuntimeError, "CUDA OOM"):
                tw._handle_serve_request({"cmd": "relax", "input": "a.pdb", "output": "b.pdb", "device": "cuda"})
            mock_maybe.assert_called_once_with(force=True, device="cuda")

    def test_release_between_stages_policy_and_guaranteed_cleanup(self):
        import torch

        tw = self.tw
        small_ps = SimpleNamespace(n_poses=2, max_n_blocks=200)
        huge_ps = SimpleNamespace(n_poses=8, max_n_blocks=900)
        cuda_dev = torch.device("cuda")
        cpu_dev = torch.device("cpu")

        with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_RELEASE_BETWEEN_STAGES": "auto"}, clear=False), \
             patch.object(tw, "_query_cuda_device_vram_gib", return_value=96.0):
            # Pruned after RTX PRO 6000 profiling showed release_between_stages=False regressed -6.7%
            self.assertTrue(tw._resolve_release_between_stages(small_ps, cuda_dev))
            self.assertTrue(tw._resolve_release_between_stages(huge_ps, cuda_dev))
            self.assertTrue(tw._resolve_release_between_stages(small_ps, cpu_dev))
            self.assertEqual(tw._resolve_relax_batch_size(cuda_dev), 8)

        with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_RELEASE_BETWEEN_STAGES": "1"}, clear=False):
            self.assertTrue(tw._resolve_release_between_stages(small_ps, cuda_dev))
        with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_RELEASE_BETWEEN_STAGES": "0"}, clear=False):
            self.assertFalse(tw._resolve_release_between_stages(huge_ps, cpu_dev))

    def test_kabsch_align_matches_biopython_superimposer_and_rounding_preserves_nan(self):
        import torch

        tw = self.tw
        rng = np.random.default_rng(12345)
        with tempfile.TemporaryDirectory() as tmp:
            src = _extract_sample_pdb(Path(tmp))
            struct = PDBParser(QUIET=True).get_structure("ref", str(src))
            ca_ref = np.array(
                [
                    res["CA"].get_coord()
                    for ch in struct[0]
                    for res in ch
                    if Polypeptide.is_aa(res, standard=True) and "CA" in res
                ],
                dtype=np.float64,
            )
            # Apply known rigid transform + small perturbation
            q_mat, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            if np.linalg.det(q_mat) < 0:
                q_mat[:, 0] = -q_mat[:, 0]
            t_vec = np.array([15.25, -22.75, 8.5], dtype=np.float64)
            ca_mov = (ca_ref @ q_mat.T) + t_vec + rng.normal(scale=0.15, size=ca_ref.shape)

            # Biopython Superimposer reference (computes rot/tran via SVDSuperimposer and applies as float32)
            from Bio.SVDSuperimposer import SVDSuperimposer

            sup = SVDSuperimposer()
            sup.set(ca_ref, ca_mov)
            sup.run()
            rot, tran = sup.get_rotran()
            bio_aligned = (ca_mov.astype(np.float32) @ rot.astype(np.float32)) + tran.astype(np.float32)

            idx = np.arange(len(ca_ref), dtype=np.intp)
            our_aligned = tw._kabsch_align_pose_coords(ca_ref, ca_mov, idx, idx)
            self.assertLess(float(np.max(np.abs(our_aligned - bio_aligned))), 1e-5)

            # Rounding preserves NaN padding and matches %8.3f
            t_in = torch.tensor([[1.2346, -0.0004, float("nan")]], dtype=torch.float32)
            t_out = tw._round_coords_pdb_3dec(t_in)
            self.assertAlmostEqual(float(t_out[0, 0]), 1.235, places=6)
            self.assertAlmostEqual(float(t_out[0, 1]), 0.0, places=6)
            self.assertTrue(bool(torch.isnan(t_out[0, 2])))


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

    def test_fast_bfactor_capture_restore_and_fused_fallback_safety(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src = _extract_sample_pdb(tmp_path)
            dst = tmp_path / "copy.pdb"
            dst.write_text(src.read_text(encoding="utf-8"), encoding="utf-8")

            # Verify fast B-factor capture matches Biopython PDBParser
            fast_bf = tmol_utils._capture_residue_bfactors(str(src))
            bio_bf = {}
            st = PDBParser(QUIET=True).get_structure("o", str(src))
            for ch in st[0]:
                for res in ch:
                    if Polypeptide.is_aa(res, standard=True):
                        a = res["CA"] if "CA" in res else next(res.get_atoms())
                        bio_bf[(ch.id, res.id)] = float(a.get_bfactor())
            self.assertEqual(fast_bf, bio_bf)

            # Verify _fast_restore_bfactors_and_clean preserves coordinate columns [30:54] byte-for-byte
            orig_atom_coords = [
                ln[30:54] for ln in dst.read_text(encoding="utf-8").splitlines() if ln.startswith("ATOM  ")
            ]
            custom_bf = {k: 77.25 for k in fast_bf}
            self.assertTrue(tmol_utils._fast_restore_bfactors_and_clean(str(dst), custom_bf))
            new_atom_lines = [
                ln for ln in dst.read_text(encoding="utf-8").splitlines() if ln.startswith("ATOM  ")
            ]
            self.assertEqual([ln[30:54] for ln in new_atom_lines], orig_atom_coords)
            self.assertTrue(all(ln[60:66] == " 77.25" for ln in new_atom_lines))

            # Verify CLI args builder for fused commands
            rs_args = tmol_utils._payload_to_cli_args(
                "relax_and_score",
                {"input": "a.pdb", "output": "b.pdb", "align_to_input": True, "mps_offload": False},
            )
            self.assertEqual(rs_args[0], "relax-and-score")
            self.assertIn("--align-to-input", rs_args)
            self.assertIn("--no-mps-offload", rs_args)

            rsb_args = tmol_utils._payload_to_cli_args(
                "relax_and_score_batch",
                {
                    "inputs": ["a.pdb", "b.pdb"],
                    "outputs": ["oa.pdb", "ob.pdb"],
                    "align_to_input": True,
                    "max_batch_size": 2,
                    "score_max_batch_size": 8,
                },
            )
            self.assertEqual(rsb_args[0], "relax-and-score-batch")
            self.assertIn("--align-to-input", rsb_args)
            self.assertIn("--max-batch-size", rsb_args)
            self.assertIn("--score-max-batch-size", rsb_args)

            # Fallback safety: fused failure falls back to separate relax + score when fallback enabled
            out_fb = tmp_path / "fb.pdb"
            clean_env = {
                k: v for k, v in os.environ.items()
                if k not in ("BINDCRAFT_STRICT_BACKEND", "BINDCRAFT_TMOL_NO_FALLBACK")
            }
            with patch.dict(os.environ, clean_env, clear=True), \
                 patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=RuntimeError("fused-boom")), \
                 patch.object(tmol_utils, "tmol_relax", return_value={"device": "cpu"}) as mock_rel, \
                 patch.object(
                     tmol_utils,
                     "tmol_score_interface",
                     return_value=({"interface_dG": -15.0}, {"A": 1}, "B1"),
                 ) as mock_sc:
                r_meta, s_tup = tmol_utils.tmol_relax_and_score_subprocess(str(src), str(out_fb))
                self.assertEqual(r_meta, {"device": "cpu"})
                self.assertEqual(s_tup[0]["interface_dG"], -15.0)
                mock_rel.assert_called_once()
                mock_sc.assert_called_once()

            # Strict no-fallback raises directly
            with patch.dict(os.environ, {"BINDCRAFT_TMOL_NO_FALLBACK": "1"}, clear=False), \
                 patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=RuntimeError("fused-strict-boom")):
                with self.assertRaisesRegex(RuntimeError, "fused-strict-boom"):
                    tmol_utils.tmol_relax_and_score_subprocess(str(src), str(out_fb))

    def test_async_scope_fused_timing_excludes_worker_lock_queue_wait(self):
        with tempfile.TemporaryDirectory() as tmp:
            p_in = str(Path(tmp) / "in.pdb")
            p_out = str(Path(tmp) / "out.pdb")
            Path(p_in).write_text("END\n")

            def _slow_queued_fused(pairs, **kwargs):
                # Simulate 0.15s queued behind a previous job on _PersistentTmolWorker._lock,
                # while actual worker relax took 0.04s and score+alt took 0.02s.
                time.sleep(0.15)
                return (
                    {"device": "cuda", "relax_seconds": 0.04, "score_seconds": 0.02},
                    [({"interface_dG": -12.0}, {"A": 1}, "B1") for _ in pairs],
                )

            with patch.object(tmol_utils, "tmol_relax_and_score_batch", side_effect=_slow_queued_fused), \
                 patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_FUSED_RELAX_SCORE": "1"}, clear=False):
                with tmol_utils.AsyncTmolRelaxScope(
                    enabled=True, score_after_relax={"binder_chain": "B"}
                ) as scope:
                    scope.submit_relax([(p_in, p_out)], use_subprocess=False)
                    job = scope.job
                    res = job.result(timeout=5.0)
                self.assertIn(p_out, res["score_results"])
                self.assertAlmostEqual(job.relax_seconds, 0.04, places=3)
                self.assertAlmostEqual(job.score_seconds, 0.02, places=3)
                self.assertLess(job.score_seconds, 0.05)


class CrossTrajectoryPolicyAndDrainSlotTests(unittest.TestCase):
    def test_cross_traj_enabled_respects_env_co_tenants_and_vram_headroom(self):
        clean_env = {
            k: v for k, v in os.environ.items()
            if k not in (
                "FREEBINDCRAFT_ASYNC_TMOL",
                "FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ",
                "BINDCRAFT_GPU_CO_TENANTS",
                "FREEBINDCRAFT_WORKERS_PER_GPU",
                "BINDCRAFT_WORKERS_PER_GPU",
            )
        }
        with patch.dict(os.environ, clean_env, clear=True), \
             patch.object(tmol_utils, "_is_apple_silicon", return_value=False):
            # Single worker, 96 GiB total, 12 GiB free -> enabled
            self.assertTrue(
                tmol_utils.async_tmol_cross_traj_enabled(
                    workers_per_gpu=1, cuda_vram_gib=96.0, cuda_free_vram_gib=12.0
                )
            )
            # Multi-worker packing -> disabled even with huge VRAM!
            self.assertFalse(
                tmol_utils.async_tmol_cross_traj_enabled(
                    workers_per_gpu=2, cuda_vram_gib=96.0, cuda_free_vram_gib=40.0
                )
            )
            # Tight total VRAM (< 40 GiB) -> disabled
            self.assertFalse(
                tmol_utils.async_tmol_cross_traj_enabled(
                    workers_per_gpu=1, cuda_vram_gib=24.0, cuda_free_vram_gib=12.0
                )
            )
            # Tight live free VRAM (< 3.0 GiB) -> disabled
            self.assertFalse(
                tmol_utils.async_tmol_cross_traj_enabled(
                    workers_per_gpu=1, cuda_vram_gib=96.0, cuda_free_vram_gib=2.0
                )
            )
            # omm-cuda adds 0.5 GiB headroom -> 3.2 GiB free disabled, 3.6 GiB free enabled
            self.assertFalse(
                tmol_utils.async_tmol_cross_traj_enabled(
                    workers_per_gpu=1, cuda_vram_gib=96.0, cuda_free_vram_gib=3.2, relax_backend="omm-cuda"
                )
            )
            self.assertTrue(
                tmol_utils.async_tmol_cross_traj_enabled(
                    workers_per_gpu=1, cuda_vram_gib=96.0, cuda_free_vram_gib=3.6, relax_backend="omm-cuda"
                )
            )
            # Explicit disable overrides everything
            with patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ": "0"}):
                self.assertFalse(
                    tmol_utils.async_tmol_cross_traj_enabled(
                        workers_per_gpu=1, cuda_vram_gib=96.0, cuda_free_vram_gib=40.0
                    )
                )
            # FREEBINDCRAFT_ASYNC_TMOL=0 also disables cross-traj even if CROSS_TRAJ=1
            with patch.dict(
                os.environ,
                {"FREEBINDCRAFT_ASYNC_TMOL": "0", "FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ": "1"},
            ):
                self.assertFalse(
                    tmol_utils.async_tmol_cross_traj_enabled(
                        workers_per_gpu=1, cuda_vram_gib=96.0, cuda_free_vram_gib=40.0
                    )
                )

    def test_drain_slot_fifo_order_depth1_error_propagation_and_abort(self):
        slot = tmol_utils.AsyncTmolDrainSlot()
        log = []

        # 1) Deferring item 1, buffering reject log, rejecting double-adoption until explicitly drained!
        slot.defer(
            SimpleNamespace(done=False),
            None,
            lambda: (log.append("fin1"), {"accepted_delta": 1})[1],
            abort_fn=lambda: log.append("abort1"),
        )
        slot.append_deferred_reject(lambda: log.append("rej2"))
        self.assertTrue(slot.has_pending)
        self.assertFalse(slot.is_ready())

        with self.assertRaises(RuntimeError):
            slot.defer(
                SimpleNamespace(done=True),
                None,
                lambda: (log.append("fin3"), {"accepted_delta": 0})[1],
            )
        dr1 = slot.drain()
        self.assertEqual(dr1, {"accepted_delta": 1})
        self.assertEqual(log, ["fin1", "rej2"])

        slot.defer(
            SimpleNamespace(done=True),
            None,
            lambda: (log.append("fin3"), {"accepted_delta": 0})[1],
        )
        self.assertTrue(slot.is_ready())
        drained, res = slot.drain_if_ready()
        self.assertTrue(drained)
        self.assertEqual(res, {"accepted_delta": 0})
        self.assertEqual(log, ["fin1", "rej2", "fin3"])

        # 2) Exception in finalize_fn invokes abort_fn + traj_abort_fn and re-raises
        log.clear()
        slot.defer(
            SimpleNamespace(done=True),
            None,
            lambda: (_ for _ in ()).throw(RuntimeError("worker-died")),
            abort_fn=lambda: log.append("cand_abort"),
        )
        slot.attach_trajectory_finalizer(
            lambda: log.append("traj_fin"),
            traj_abort_fn=lambda: log.append("traj_abort"),
        )
        with self.assertRaisesRegex(RuntimeError, "worker-died"):
            slot.drain()
        self.assertEqual(log, ["cand_abort", "traj_abort"])
        self.assertFalse(slot.has_pending)

        # 3) Explicit abort cleans scope + abort_fn + traj_abort_fn
        log.clear()
        fake_scope = MagicMock()
        slot.defer(
            SimpleNamespace(done=False),
            fake_scope,
            lambda: {"accepted_delta": 0},
            abort_fn=lambda: log.append("c_abort"),
        )
        slot.attach_trajectory_finalizer(
            lambda: log.append("t_fin"),
            traj_abort_fn=lambda: log.append("t_abort"),
        )
        slot.abort(timeout=0.5)
        fake_scope.cleanup.assert_called_once_with(abort=True, timeout=0.5)
        self.assertEqual(log, ["c_abort", "t_abort"])
        self.assertFalse(slot.has_pending)

    def test_predict_scheduler_next_length_invariance_cases(self):
        # 1) Fixed length [70, 70] -> always invariant when remaining_designs >= 2
        sched_fixed = trajectory_scheduler.TrajectoryLengthScheduler(
            70, 70, remaining_designs=5, max_attempts=5, attempts_per_visit=5, accepted_per_visit=1
        )
        self.assertEqual(sched_fixed.next_length(5, 5), 70)
        self.assertEqual(
            tmol_utils.predict_scheduler_next_length_if_invariant(sched_fixed, 5, 4, traj_accepted_so_far=0),
            (True, 70),
        )
        # If remaining_designs == 1, accepting pending would end campaign -> MUST NOT overlap!
        self.assertEqual(
            tmol_utils.predict_scheduler_next_length_if_invariant(sched_fixed, 1, 4, traj_accepted_so_far=0),
            (False, None),
        )

        # 2) Multi-length [65, 150], accepted_per_visit=1, attempts_per_visit=3:
        sched_multi = trajectory_scheduler.TrajectoryLengthScheduler(
            65, 150, remaining_designs=10, max_attempts=10, attempts_per_visit=3, accepted_per_visit=1
        )
        first_len = sched_multi.next_length(10, 10)
        # Attempt 1/3, accepted_so_far=0: if rejected stays on first_len, if accepted switches bin -> AMBIGUOUS!
        self.assertEqual(
            tmol_utils.predict_scheduler_next_length_if_invariant(sched_multi, 10, 9, traj_accepted_so_far=0),
            (False, None),
        )
        # Record 2 rejected attempts -> now on attempt 3/3: BOTH reject and accept finish visit -> INVARIANT!
        sched_multi.record(0)
        sched_multi.record(0)
        ok_last, next_len_last = tmol_utils.predict_scheduler_next_length_if_invariant(
            sched_multi, 10, 7, traj_accepted_so_far=0
        )
        self.assertTrue(ok_last)
        self.assertNotEqual(next_len_last, first_len)

        # 3) Multi-length with accepted_per_visit=2, attempts_per_visit=5, attempt 1/5, accepted_so_far=0:
        #    Even if pending is accepted (0+1=1 < 2), visit continues at same length -> INVARIANT!
        sched_acc2 = trajectory_scheduler.TrajectoryLengthScheduler(
            65, 150, remaining_designs=10, max_attempts=10, attempts_per_visit=5, accepted_per_visit=2
        )
        l0 = sched_acc2.next_length(10, 10)
        self.assertEqual(
            tmol_utils.predict_scheduler_next_length_if_invariant(sched_acc2, 10, 9, traj_accepted_so_far=0),
            (True, l0),
        )


class BindcraftDriverCrossTrajectoryOverlapTests(unittest.TestCase):
    _DRIVER_CODE = None
    _BASE_SCORES = {
        "binder_score": -120.0,
        "surface_hydrophobicity": 0.25,
        "interface_sc": 0.72,
        "interface_packstat": None,
        "interface_dG": -32.5,
        "interface_dSASA": 1100.0,
        "interface_dG_SASA_ratio": -2.95,
        "interface_fraction": 0.22,
        "interface_hydrophobicity": 0.45,
        "interface_nres": 16,
        "interface_interface_hbonds": 5,
        "interface_hbond_percentage": 31.25,
        "interface_delta_unsat_hbonds": 2,
        "interface_delta_unsat_hbonds_percentage": 12.5,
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

    def _run_multi_traj_driver(
        self,
        sub_dir: Path,
        *,
        cross_traj: bool,
        max_attempts: int = 2,
        num_seqs: int = 3,
        max_mpnn_sequences: int = 3,
        number_of_final_designs: int = 10,
        design_sleep: float = 0.14,
        complex_sleep: float = 0.08,
        mono_sleep: float = 0.03,
        relax_sleep: float = 0.14,
        fail_af2_indices: set[int] | None = None,
        reject_filter_indices: set[int] | None = None,
        relax_raises_on_call: int | None = None,
        cache_enabled: bool = False,
    ):
        paths = campaign_state.generate_directories(sub_dir)
        traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
        rec = {
            "mpnn": [],
            "rejected_log": [],
            "accepted": [],
            "events": [],
            "telemetry": [],
        }
        ev_lock = threading.Lock()
        relax_call_num = {"n": 0}
        traj_counter = {"n": 0}
        mpnn_global_idx = {"n": 0}
        fail_af2 = set(fail_af2_indices or ())
        reject_filter = set(reject_filter_indices or ())

        def log_ev(name):
            with ev_lock:
                rec["events"].append(name)

        class FakeTraj:
            aux = {"log": {"terminate": "", "ipSAE": 0.72}}
            _tmp = {"best": {"aux": {"log": {"plddt": 0.88, "ptm": 0.75, "i_ptm": 0.68, "pae": 0.12, "i_pae": 0.22, "ipSAE": 0.72}}}}
            def get_seq(self, get_best=True):
                return ["A" * 70]

        class FakeShutil:
            def copy(self, src, dst):
                name = os.path.basename(src)
                if dst == paths["Accepted"]:
                    rec["accepted"].append(name)
                if os.path.exists(src):
                    (Path(dst) / name).write_text(Path(src).read_text(encoding="utf-8"), encoding="utf-8")

        seed_seq = iter([101, 202, 303, 404, 505])

        class FakeRandom:
            def randint(self, *a, **k):
                return [next(seed_seq)]
            def choice(self, values):
                return values[0]

        class FakeModel:
            def prep_inputs(self, **k):
                pass

        def fake_hallucination(dname, *a, **k):
            traj_counter["n"] += 1
            log_ev(f"design_start:{dname}")
            if design_sleep > 0:
                time.sleep(design_sleep)
            (Path(paths["Trajectory"]) / f"{dname}.pdb").write_text("TRAJ\n", encoding="utf-8")
            log_ev(f"design_end:{dname}")
            return FakeTraj()

        def fake_tmol_relax_batch(pairs, **kwargs):
            relax_call_num["n"] += 1
            cid = relax_call_num["n"]
            tag = os.path.basename(pairs[0][1]).split("_model")[0]
            log_ev(f"relax_start:{tag}")
            if relax_sleep > 0:
                time.sleep(relax_sleep)
            if relax_raises_on_call is not None and cid == relax_raises_on_call:
                raise RuntimeError(f"simulated-tmol-crash-{cid}")
            for _src, dst in pairs:
                Path(dst).write_text("RELAXED\n", encoding="utf-8")
            log_ev(f"relax_end:{tag}")
            return {"device": "cpu", "n_poses": len(pairs)}

        def fake_tmol_score_batch(pdb_files, **kwargs):
            out = []
            for p in pdb_files:
                m = 1 if "_model1" in os.path.basename(p) else 2
                s = dict(self._BASE_SCORES)
                s["interface_dG"] = -30.0 - m
                out.append((s, {"A": m}, f"B{m}"))
            return out

        def canonical_score(pdb_path, binder_chain="B", **k):
            return dict(self._BASE_SCORES), {"A": 1}, "B1"

        def fake_predict_complex(model, seq, mpnn_name, *a, **k):
            mpnn_global_idx["n"] += 1
            idx = mpnn_global_idx["n"]
            log_ev(f"complex_start:{mpnn_name}")
            if complex_sleep > 0:
                time.sleep(complex_sleep)
            log_ev(f"complex_end:{mpnn_name}")
            if idx in fail_af2:
                return {1: {"pLDDT": 0.40}}, False, {"1_pLDDT": 1}
            pairs = []
            stats = {}
            for m in (1, 2):
                p_in = Path(paths["MPNN"]) / f"{mpnn_name}_model{m}.pdb"
                p_out = Path(paths["MPNN/Relaxed"]) / f"{mpnn_name}_model{m}.pdb"
                p_in.write_text(f"M{m}\n", encoding="utf-8")
                pairs.append((str(p_in), str(p_out)))
                stats[m] = {"pLDDT": 0.86 + 0.02 * m, "pTM": 0.72, "i_pTM": 0.68, "pAE": 0.16, "i_pAE": 0.20, "ipSAE": 0.71}
            tmol_utils.tmol_relax_batch_subprocess(pairs)
            return stats, True, {}

        def fake_predict_alone(model, seq, mpnn_name, *a, **k):
            if mono_sleep > 0:
                time.sleep(mono_sleep)
            for m in (1, 2):
                (Path(paths["MPNN/Binder"]) / f"{mpnn_name}_model{m}.pdb").write_text(f"B{m}\n", encoding="utf-8")
            return {1: {"pLDDT": 0.88, "pTM": 0.76, "pAE": 0.14}, 2: {"pLDDT": 0.89, "pTM": 0.77, "pAE": 0.13}}

        def _insert_data(csv_path, data_row, cols=None):
            if csv_path.endswith("mpnn.csv"):
                row = dict(zip(design_labels, data_row))
                rec["mpnn"].append(row)
                log_ev(f"csv_commit:{row['Design']}")
            elif csv_path.endswith("rejected.csv"):
                rec["rejected_log"].append(data_row[0])
                log_ev(f"rej_log:{data_row[0]}")

        def _check_filters(mpnn_data, labels, filters_arg):
            dname = mpnn_data[0]
            # Parse mpnn suffix to trigger deterministic filter rejections
            m_num = int(dname.split("_mpnn")[-1])
            if m_num in reject_filter:
                return ["Average_dG"]
            return True

        class _FakeTel:
            enabled = True
            def emit(self, kind, **fields):
                if kind == "trajectory":
                    rec["telemetry"].append(fields)

        seqs = [f"{chr(65 + (i % 20))}" * 70 for i in range(num_seqs)]
        advanced = dict(
            design_algorithm="4stage", enable_mpnn=True, num_seqs=num_seqs,
            force_reject_AA=False, omit_AAs="", optimise_beta=False, num_recycles_validation=3,
            af_params_dir="unused", predict_initial_guess=False, predict_bigbang=False,
            rm_template_seq_predict=False, rm_template_sc_predict=False,
            save_mpnn_fasta=False, remove_unrelaxed_complex=False, remove_binder_monomer=False,
            save_design_animations=False, remove_unrelaxed_trajectory=True,
            max_mpnn_sequences=max_mpnn_sequences, start_monitoring=100, enable_rejection_check=False,
        )
        target = dict(
            design_path=str(sub_dir), binder_name="UBQ", starting_pdb=str(EXAMPLE_UBQ),
            chains="A", target_hotspot_residues="A44", lengths=[70, 70],
            number_of_final_designs=number_of_final_designs,
        )
        env = dict(
            time=time, os=os,
            # Stub gc.collect() alongside clear_mem/clear_dssp_cache so full-suite
            # CPython cycle-GC pauses (~250ms with JAX+PyTorch loaded) do not overrun
            # the synthetic 140ms relax_sleep overlap window.
            gc=SimpleNamespace(collect=lambda: 0),
            warnings=warnings,
            np=SimpleNamespace(random=FakeRandom(), arange=lambda a, b: list(range(a, b))),
            shutil=FakeShutil(), copy_dict=copy.deepcopy,
            args=SimpleNamespace(rank_by="i_pTM", max_attempts=max_attempts, attempts_per_length=5, accepted_per_length=1),
            cache_enabled=cache_enabled,
            TrajectoryScheduleCheckpoint=trajectory_scheduler.TrajectoryScheduleCheckpoint,
            scheduling_identity=trajectory_scheduler.scheduling_identity,
            TrajectoryDesignRuntime=lambda: None,
            target_settings=target, advanced_settings=advanced, filters={}, design_paths=paths,
            mpnn_csv=str(sub_dir / "mpnn.csv"), trajectory_csv=str(sub_dir / "trajectories.csv"),
            final_csv=str(sub_dir / "final.csv"), failure_csv=str(sub_dir / "failures.csv"),
            rejected_mpnn_full_stats_csv=str(sub_dir / "rejected.csv"),
            filter_column_names_for_rejected_log=["dG", "pLDDT"],
            trajectory_labels=traj_labels, design_labels=design_labels, final_labels=final_labels,
            settings_file="target", filters_file="filters", advanced_file="advanced",
            design_models=[0], prediction_models=[0, 1], multimer_validation=False,
            use_pyrosetta=False, scoring_backend="tmol",
            pyrosetta_utils=SimpleNamespace(score_interface=canonical_score),
            async_tmol_relax_scope=tmol_utils.async_tmol_relax_scope,
            async_tmol_enabled=tmol_utils.async_tmol_enabled,
            async_tmol_cross_traj_enabled=tmol_utils.async_tmol_cross_traj_enabled,
            AsyncTmolDrainSlot=tmol_utils.AsyncTmolDrainSlot,
            predict_scheduler_next_length_if_invariant=tmol_utils.predict_scheduler_next_length_if_invariant,
            tmol_score_interface_batch_subprocess=fake_tmol_score_batch,
            check_accepted_designs=lambda *a, **k: len(rec["accepted"]) >= number_of_final_designs,
            check_n_trajectories=lambda *a, **k: False,
            load_helicity=lambda s: 0, binder_hallucination=fake_hallucination,
            pr_relax=lambda *a, **k: None, calculate_clash_score=lambda *a: 0,
            calc_ss_percentage=lambda *a, **k: (50.0, 10.0, 40.0, 60.0, 10.0, 30.0, 0.88, 0.90),
            score_interface=canonical_score,
            validate_design_sequence=lambda *a: "", target_pdb_rmsd=lambda *a: 0.5,
            unaligned_rmsd=lambda *a, **k: 0.4, insert_data=_insert_data,
            update_failures=lambda *a, **k: None,
            mpnn_gen_sequence=lambda *a, **k: {
                "seq": [seqs[i] for i in range(num_seqs)],
                "score": [1.0 + 0.1 * i for i in range(num_seqs)],
                "seqid": [0.5 for _ in range(num_seqs)],
            },
            mk_afdesign_model=lambda **k: FakeModel(),
            predict_binder_complex=fake_predict_complex,
            predict_binder_alone=fake_predict_alone,
            calculate_averages=generic_utils.calculate_averages,
            check_filters=_check_filters, clear_mem=lambda: None, clear_dssp_cache=lambda: None,
            _telemetry=_FakeTel(), _telemetry_mod=telemetry_utils,
        )

        def _intercept_relax_batch(pairs, **kwargs):
            active_scope = getattr(tmol_utils._ASYNC_TMOL_SCOPE_TLS, "scope", None)
            if active_scope is not None and active_scope.accepts_submission():
                return active_scope.submit_relax(pairs, **kwargs)
            return fake_tmol_relax_batch(pairs, **kwargs)

        with patch.dict(
            os.environ,
            {
                "FREEBINDCRAFT_ASYNC_TMOL": "1",
                "FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ": "1" if cross_traj else "0",
            },
        ), patch.object(tmol_utils, "tmol_relax_batch", side_effect=_intercept_relax_batch), \
             patch.object(tmol_utils, "tmol_score_interface_batch", side_effect=fake_tmol_score_batch), \
             contextlib.redirect_stdout(io.StringIO()):
            t0 = time.monotonic()
            exec(self._driver_code(), env)
            rec["elapsed_s"] = time.monotonic() - t0
        return rec

    def test_cross_traj_and_intra_traj_overlap_exact_parity_and_wall_time_gain(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rec_off = self._run_multi_traj_driver(
                root / "off",
                cross_traj=False,
                max_attempts=2,
                num_seqs=3,
                max_mpnn_sequences=3,
                number_of_final_designs=10,
                fail_af2_indices={2},       # mpnn2 of traj1 fails AF2 while mpnn1 is in-flight
                reject_filter_indices={1},  # mpnn1 fails interface filter -> tests rejected_log FIFO order!
                cache_enabled=True,
            )
            rec_on = self._run_multi_traj_driver(
                root / "on",
                cross_traj=True,
                max_attempts=2,
                num_seqs=3,
                max_mpnn_sequences=3,
                number_of_final_designs=10,
                fail_af2_indices={2},
                reject_filter_indices={1},
                cache_enabled=True,
            )

            # 1) Exact CSV row-by-row parity (ignoring elapsed time text)
            rows_off = [{k: v for k, v in r.items() if k != "MPNN_Time"} for r in rec_off["mpnn"]]
            rows_on = [{k: v for k, v in r.items() if k != "MPNN_Time"} for r in rec_on["mpnn"]]
            self.assertEqual(rows_on, rows_off)
            self.assertEqual(rec_on["accepted"], rec_off["accepted"])
            self.assertEqual(rec_on["rejected_log"], rec_off["rejected_log"])
            self.assertEqual(len(rec_on["telemetry"]), 2)

            # 2) Verify actual cross-trajectory overlap: traj2 design_start occurs BEFORE traj1 mpnn3 relax_end!
            self.assertLess(
                rec_on["events"].index("design_start:UBQ_l70_s202"),
                rec_on["events"].index("relax_end:UBQ_l70_s101_mpnn3"),
                f"Expected traj2 design_start before traj1 mpnn3 relax_end, got {rec_on['events']}",
            )
            # 3) Verify actual intra-trajectory overlap: traj1 mpnn2 complex_start before mpnn1 relax_end!
            self.assertLess(
                rec_on["events"].index("complex_start:UBQ_l70_s101_mpnn2"),
                rec_on["events"].index("relax_end:UBQ_l70_s101_mpnn1"),
                f"Expected mpnn2 complex_start before mpnn1 relax_end, got {rec_on['events']}",
            )
            # 4) Verify measurable wall-time reduction
            self.assertLess(rec_on["elapsed_s"], rec_off["elapsed_s"] - 0.15)

    def test_cross_traj_respects_acceptance_stop_limit_and_propagates_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # 1) Exact stop parity when number_of_final_designs=2 (cannot overshoot!)
            rec_off = self._run_multi_traj_driver(
                root / "stop_off",
                cross_traj=False,
                max_attempts=3,
                num_seqs=2,
                max_mpnn_sequences=2,
                number_of_final_designs=2,
                design_sleep=0.02,
                complex_sleep=0.02,
                mono_sleep=0.01,
                relax_sleep=0.05,
            )
            rec_on = self._run_multi_traj_driver(
                root / "stop_on",
                cross_traj=True,
                max_attempts=3,
                num_seqs=2,
                max_mpnn_sequences=2,
                number_of_final_designs=2,
                design_sleep=0.02,
                complex_sleep=0.02,
                mono_sleep=0.01,
                relax_sleep=0.05,
            )
            self.assertEqual(len(rec_on["accepted"]), 2)
            self.assertEqual(rec_on["accepted"], rec_off["accepted"])
            self.assertEqual(len(rec_on["mpnn"]), len(rec_off["mpnn"]))

            # 2) Background tmol error during cross-trajectory overlap propagates cleanly without hanging
            with self.assertRaisesRegex(RuntimeError, "simulated-tmol-crash-2"):
                self._run_multi_traj_driver(
                    root / "err",
                    cross_traj=True,
                    max_attempts=2,
                    num_seqs=2,
                    max_mpnn_sequences=2,
                    number_of_final_designs=10,
                    design_sleep=0.03,
                    complex_sleep=0.02,
                    mono_sleep=0.01,
                    relax_sleep=0.05,
                    relax_raises_on_call=2,
                )


if __name__ == "__main__":
    unittest.main()
