# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
import copy
import weakref
import jax
import jax.numpy as jnp

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from colabdesign import mk_afdesign_model
from colabdesign.af import design as af_design, utils as af_utils
from colabdesign.shared import model as shared_model
from colabdesign.shared.utils import Key
from functions import colabdesign_utils as cdu, design_loop, runtime_lifecycle
colabdesign_utils = cdu
design = cdu

ROOT = Path(__file__).resolve().parents[1]

class _MiniDesignModel(shared_model.design_model, af_design._af_design, af_utils._af_utils):
    """Minimal model stub for streaming semigreedy retention & tie-break tests."""

    def __init__(self, L_target: int = 6, L_binder: int = 4, *, seed: int = 42):
        L = L_target + L_binder
        self.protocol, self._num, self._len = "binder", 1, L_binder
        self._target_len, self._binder_len, self._lengths = L_target, L_binder, [L_target, L_binder]
        self._args = {
            "recycle_mode": "last", "clear_prev": True, "use_dgram": False,
            "use_initial_guess": False, "use_initial_atom_pos": False, "debug": False,
            "redesign": False, "optimizer": "sgd", "best_metric": "loss",
            "traj_iter": 1, "traj_max": 10000, "alphabet_size": 20, "shuffle_first": True,
        }
        self.opt = {
            "num_recycles": 1, "num_models": 1, "sample_models": False,
            "hard": 0.0, "soft": 0.0, "temp": 1.0, "dropout": False, "pssm_hard": True,
            "norm_seq_grad": True, "alpha": 2.0, "learning_rate": 0.1, "fape_cutoff": 10.0,
            "weights": {"plddt": 0.1, "pae": 0.1},
        }
        self._opt = copy.deepcopy(self.opt)
        self._callbacks = {"model": {"pre": [], "post": [], "loss": []}, "design": {"pre": [], "post": []}}
        self._params = {"seq": np.ones((1, L_binder, 20), dtype=np.float32) * 0.05}
        self._inputs = {"residue_index": np.arange(L, dtype=np.int32), "bias": np.zeros((L_binder, 20), dtype=np.float32)}
        self._tmp = {"traj": {"seq": [], "xyz": [], "plddt": [], "pae": []}, "log": [], "best": {}}
        self._k = 0
        self._model_names = ["model_1"]
        self._model_params = [{"scale": jnp.float32(1.0)}]
        self.key = Key(seed=seed).get
        self.set_optimizer()

class TestRuntimeResidencyAcrossTrajectories(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads(
            (ROOT / "settings_advanced/default_4stage_multimer.json").read_text(encoding="utf-8")
        )
        self.pdb = str(ROOT / "example/ubiquitin_1ubq.pdb")
        self.traj_pdb = str(ROOT / "example/PDL1.pdb")

    def test_binder_hallucination_runtime_none_uses_scoped_release_not_clear_mem(self):
        """binder_hallucination(runtime=None) must never call destructive clear_mem()."""
        with (
            patch.object(
                cdu,
                "clear_mem",
                side_effect=AssertionError("clear_mem() must not be called in binder_hallucination"),
            ),
            patch.object(
                runtime_lifecycle,
                "release_transient_buffers",
                wraps=runtime_lifecycle.release_transient_buffers,
            ) as release_spy,
            patch.object(
                cdu.TrajectoryDesignRuntime,
                "prepare",
                side_effect=RuntimeError("stop-after-prepare"),
            ),
        ):
            with self.assertRaisesRegex(RuntimeError, "stop-after-prepare"):
                cdu.binder_hallucination(
                    "test_d",
                    self.pdb,
                    "A",
                    "44",
                    64,
                    7,
                    -0.3,
                    [0],
                    self.settings,
                    {"Trajectory": "/tmp"},
                    "/tmp/fail.csv",
                    runtime=None,
                )
        self.assertGreaterEqual(release_spy.call_count, 1)

class TestCompileShapeLockAndWarmupCli(unittest.TestCase):
    def test_compile_shape_lock_serializes_concurrent_subprocesses(self):
        with tempfile.TemporaryDirectory() as tmp:
            log_path = Path(tmp) / "events.jsonl"
            worker_code = (
                "import json, sys, time\n"
                f"sys.path.insert(0, {str(ROOT)!r})\n"
                "from functions import runtime_lifecycle\n"
                "cache_dir, log_file, wid = sys.argv[1], sys.argv[2], int(sys.argv[3])\n"
                "with runtime_lifecycle.compile_shape_lock(('mp_shape', 512), cache_dir=cache_dir, blocking=True, poll_interval_s=0.01, env={'BINDCRAFT_COMPILE_LOCK_SKIP_READY': '0'}) as ok:\n"
                "    assert ok\n"
                "    t0 = time.time()\n"
                "    time.sleep(0.12)\n"
                "    t1 = time.time()\n"
                "    with open(log_file, 'a', encoding='utf-8') as fh:\n"
                "        fh.write(json.dumps({'wid': wid, 't0': t0, 't1': t1}) + '\\n')\n"
            )
            procs = [
                subprocess.Popen(
                    [sys.executable, "-c", worker_code, tmp, str(log_path), str(i)],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                for i in range(3)
            ]
            for p in procs:
                out, err = p.communicate(timeout=20.0)
                self.assertEqual(p.returncode, 0, msg=err + out)

            rows = [json.loads(line) for line in log_path.read_text(encoding="utf-8").splitlines() if line.strip()]
            self.assertEqual(len(rows), 3)
            rows.sort(key=lambda r: r["t0"])
            for prev_row, next_row in zip(rows, rows[1:]):
                self.assertGreaterEqual(
                    next_row["t0"],
                    prev_row["t1"] - 0.005,
                    msg=f"Overlapping cross-process lock intervals: {rows}",
                )

class TestIteration3Gate2CouncilFixes(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads(
            (ROOT / "settings_advanced/default_4stage_multimer.json").read_text(encoding="utf-8")
        )
        self.pdb = str(ROOT / "example/ubiquitin_1ubq.pdb")

    def test_target_pdb_same_size_and_mtime_chain_break_invalidates_design_and_validation_caches(self):
        """P1-1: Editing a target PDB while keeping identical size and mtime invalidates caches."""
        with tempfile.TemporaryDirectory() as tmp:
            pdb_path = Path(tmp) / "target.pdb"
            orig_text = Path(self.pdb).read_text(encoding="utf-8")
            pdb_path.write_text(orig_text, encoding="utf-8")
            st_orig = pdb_path.stat()

            design_rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=2)
            val_rt = cdu.ValidationModelRuntime(max_cached_lengths=2)
            with patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)):
                m_des_orig = design_rt.prepare(str(pdb_path), "A", None, 65, 11, 0.0, self.settings)
                m_val_orig = val_rt.get_complex_model(str(pdb_path), "A", str(pdb_path), 65, self.settings, False)
                des_idx_orig = np.array(m_des_orig._inputs["residue_index"], copy=True)
                val_idx_orig = np.array(m_val_orig._inputs["residue_index"], copy=True)

                # Shift residue numbers >= 41 by +10 while keeping exact line/file byte length and mtime
                edited_lines = []
                for line in orig_text.splitlines(keepends=True):
                    if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 26:
                        resseq = int(line[22:26])
                        if resseq >= 41:
                            line = line[:22] + f"{resseq + 10:4d}" + line[26:]
                    edited_lines.append(line)
                edited_text = "".join(edited_lines)
                self.assertEqual(len(edited_text.encode("utf-8")), st_orig.st_size)
                pdb_path.write_text(edited_text, encoding="utf-8")
                os.utime(pdb_path, ns=(st_orig.st_atime_ns, st_orig.st_mtime_ns))
                st_edit = pdb_path.stat()
                self.assertEqual(st_edit.st_size, st_orig.st_size)
                self.assertEqual(st_edit.st_mtime_ns, st_orig.st_mtime_ns)

                # Re-prepare both cached runtimes — content SHA-256 must trigger invalidation
                m_des_new = design_rt.prepare(str(pdb_path), "A", None, 65, 11, 0.0, self.settings)
                m_val_new = val_rt.get_complex_model(str(pdb_path), "A", str(pdb_path), 65, self.settings, False)
                self.assertTrue(design_rt.last_prepare_fresh)
                self.assertTrue(val_rt.last_complex_fresh)

                # Must match fresh cold preparation and differ from pre-edit indices
                cold_des = cdu.TrajectoryDesignRuntime(max_cached_lengths=1).prepare(
                    str(pdb_path), "A", None, 65, 11, 0.0, self.settings
                )
                cold_val = cdu.ValidationModelRuntime(max_cached_lengths=1).get_complex_model(
                    str(pdb_path), "A", str(pdb_path), 65, self.settings, False
                )
                np.testing.assert_array_equal(m_des_new._inputs["residue_index"], cold_des._inputs["residue_index"])
                np.testing.assert_array_equal(m_val_new._inputs["residue_index"], cold_val._inputs["residue_index"])
                self.assertFalse(np.array_equal(des_idx_orig, m_des_new._inputs["residue_index"]))
                self.assertFalse(np.array_equal(val_idx_orig, m_val_new._inputs["residue_index"]))

class TestCpuFusedParamLoaderAndThreadSafety(unittest.TestCase):
    def _build_synthetic_npz(self, path: Path, *, pre_fused: bool = False) -> dict[str, np.ndarray]:
        rng = np.random.default_rng(7)
        base = "alphafold/alphafold_iteration/evoformer/evoformer_iteration/triangle_multiplication_incoming"
        arrays = {
            "alphafold/alphafold_iteration/other//weights": rng.standard_normal((4, 3)).astype(np.float32),
        }
        if not pre_fused:
            arrays[f"{base}/center_layer_norm//scale"] = rng.standard_normal((6,)).astype(np.float32)
            arrays[f"{base}/layer_norm_input//scale"] = rng.standard_normal((6,)).astype(np.float32)
            for part in ("gate", "projection"):
                for side in ("left", "right"):
                    arrays[f"{base}/{side}_{part}//weights"] = rng.standard_normal((6, 4)).astype(np.float32)
                    arrays[f"{base}/{side}_{part}//bias"] = rng.standard_normal((4,)).astype(np.float32)
        else:
            arrays[f"{base}/center_norm//scale"] = rng.standard_normal((6,)).astype(np.float32)
            arrays[f"{base}/left_norm_input//scale"] = rng.standard_normal((6,)).astype(np.float32)
            for part in ("gate", "projection"):
                arrays[f"{base}/{part}//weights"] = rng.standard_normal((6, 8)).astype(np.float32)
                arrays[f"{base}/{part}//bias"] = rng.standard_normal((8,)).astype(np.float32)
        np.savez(path, **arrays)
        return arrays

    def test_cpu_numpy_fusion_matches_stock_flat_params_to_haiku(self):
        from colabdesign.af.alphafold.model import utils as af_utils

        with tempfile.TemporaryDirectory() as tmp:
            for pre_fused, fuse_flag in ((False, True), (False, None), (True, False)):
                npz_path = Path(tmp) / f"params_model_{pre_fused}_{fuse_flag}.npz"
                self._build_synthetic_npz(npz_path, pre_fused=pre_fused)
                with np.load(npz_path, allow_pickle=False) as loaded_ref:
                    ref_tree = af_utils.flat_params_to_haiku(loaded_ref, fuse=fuse_flag)
                with np.load(npz_path, allow_pickle=False) as loaded_cpu:
                    cpu_tree = runtime_lifecycle._flat_params_to_haiku_numpy(
                        loaded_cpu, fuse=fuse_flag, np_mod=np
                    )
                self.assertEqual(set(cpu_tree.keys()), set(ref_tree.keys()))
                for scope, sub in ref_tree.items():
                    self.assertEqual(set(cpu_tree[scope].keys()), set(sub.keys()))
                    for name, ref_arr in sub.items():
                        got = cpu_tree[scope][name]
                        self.assertIsInstance(got, np.ndarray)
                        np.testing.assert_array_equal(got, np.asarray(ref_arr))

class TestCommit2GpuNormSeqGradAndOptaxStep(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        colabdesign_utils._install_colabdesign_runtime_optimizations()

    @staticmethod
    def _cpu_ref_norm_seq_grad(g_np: np.ndarray) -> np.ndarray:
        eff_l = (np.square(g_np).sum(-1, keepdims=True) > 0).sum(-2, keepdims=True)
        gn = np.linalg.norm(g_np, axis=(-1, -2), keepdims=True)
        return g_np * np.sqrt(eff_l) / (gn + 1e-7)

    def test_gpu_jit_norm_seq_grad_and_sgd_matches_cpu_numpy_reference(self):
        import optax

        rng = np.random.default_rng(2026)
        cases = [
            ("standard_65", rng.normal(scale=0.1, size=(1, 65, 20)).astype(np.float32), True, 0.1 * 0.73),
            ("long_150", rng.normal(scale=0.25, size=(1, 150, 20)).astype(np.float32), True, 0.05),
            ("multi_seq", rng.normal(scale=0.05, size=(4, 40, 20)).astype(np.float32), True, 0.2),
            ("zero_grad", np.zeros((1, 65, 20), dtype=np.float32), True, 0.1),
            (
                "partial_zero_rows",
                np.concatenate(
                    [
                        np.zeros((1, 25, 20), dtype=np.float32),
                        rng.normal(scale=0.3, size=(1, 40, 20)).astype(np.float32),
                    ],
                    axis=1,
                ),
                True,
                0.15,
            ),
            ("unnorm_sgd", rng.normal(scale=0.1, size=(1, 50, 20)).astype(np.float32), False, 0.12),
        ]

        norm_fn = design_loop.get_jitted_norm_seq_grad(colabdesign_utils)
        for label, g_np, do_norm, lr in cases:
            with self.subTest(case=label):
                p_np = rng.normal(scale=0.02, size=g_np.shape).astype(np.float32)
                g_ref = self._cpu_ref_norm_seq_grad(g_np) if do_norm else g_np.copy()
                if do_norm:
                    g_jax = np.asarray(norm_fn(jnp.asarray(g_np)))
                    self.assertTrue(np.all(np.isfinite(g_jax)))
                    self.assertLess(float(np.max(np.abs(g_jax - g_ref))), 1e-6)

                tx_ref = optax.sgd(1.0)
                st_ref = tx_ref.init({"seq": jnp.asarray(p_np)})
                upd_ref, st_ref = tx_ref.update({"seq": jnp.asarray(g_ref)}, st_ref, {"seq": jnp.asarray(p_np)})
                grad_out_ref = jax.tree_util.tree_map(lambda x: -x, upd_ref)
                params_ref = jax.tree_util.tree_map(lambda x, g: x - lr * g, {"seq": jnp.asarray(p_np)}, grad_out_ref)

                fused = design_loop.get_jitted_opt_step("sgd", norm_seq_grad=do_norm, cdu_mod=colabdesign_utils)
                st_opt = tx_ref.init({"seq": jnp.asarray(p_np)})
                _, grad_out_opt, params_opt = fused(
                    st_opt,
                    {"seq": jnp.asarray(g_np)},
                    {"seq": jnp.asarray(p_np)},
                    jnp.asarray(lr, dtype=jnp.float32),
                )

                self.assertTrue(np.all(np.isfinite(np.asarray(grad_out_opt["seq"]))))
                self.assertTrue(np.all(np.isfinite(np.asarray(params_opt["seq"]))))
                self.assertLess(float(np.max(np.abs(np.asarray(grad_out_opt["seq"]) - np.asarray(grad_out_ref["seq"])))), 1e-6)
                self.assertLess(float(np.max(np.abs(np.asarray(params_opt["seq"]) - np.asarray(params_ref["seq"])))), 1e-6)

class TestIteration2AsyncPipelineAndStreamingSemigreedy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        colabdesign_utils._install_colabdesign_runtime_optimizations()

    def test_streaming_semigreedy_matches_first_winner_ties_nan_safety_and_o1_retention(self):
        # 3 trials per iter, 2 iters:
        # Iter 0 trial losses: [0.6, 0.4, 0.4] -> trial 1 MUST win (first-winner tie-breaking!)
        # Iter 1 trial losses: [0.5, nan, 0.3] -> trial 2 MUST win (finite beats NaN!)
        m = _MiniDesignModel(L_target=6, L_binder=4, seed=11)
        m._fbc_skip_traj_capture = True
        trial_losses = iter([
            0.9,  # initial predict
            0.6, 0.4, 0.4,  # iter 0 (3 tries)
            0.5, float("nan"), 0.3,  # iter 1 (3 tries)
        ])
        mut_counter = {"n": 0}
        aux_refs: list[weakref.ref] = []

        def _det_mutate(seq, plddt=None, logits=None, mutation_rate=1):
            mut_counter["n"] += 1
            out = np.zeros_like(np.asarray(seq))
            out[0, 0] = mut_counter["n"] % 20
            return out

        def _det_predict(seq=None, return_aux=False, **kw):
            lv = next(trial_losses)
            aux = design_loop._LazyHostAuxDict(np_mod=np)
            aux["loss"] = np.array(lv, dtype=np.float32)
            aux["plddt"] = np.full((10,), 0.85, dtype=np.float32)
            aux["log"] = {"loss": lv, "plddt": 0.85, "ptm": 0.7, "i_ptm": 0.7}
            aux["tag"] = mut_counter["n"]
            m.aux = aux
            if mut_counter["n"] > 0:
                aux_refs.append(weakref.ref(aux))
            if return_aux:
                return aux

        s4_durs: list[float] = []
        with (
            patch.object(m, "_mutate", side_effect=_det_mutate),
            patch.object(m, "predict", side_effect=_det_predict),
            colabdesign_utils._observe_method_durations(m, "predict", s4_durs),
        ):
            m.design_semigreedy(iters=2, tries=3, models=[0], num_models=1, save_best=True, verbose=False)

        # 1 initial predict + 2 iters * 3 tries = 7 predict calls recorded by telemetry wrapper
        self.assertEqual(len(s4_durs), 7)
        # Exact np.argmin parity: iter 0 winner is tag=2 (0.4, beat tie tag=3);
        # iter 1 winner is tag=5 (first NaN, matching np.argmin([0.5, nan, 0.3]) == 1).
        self.assertEqual(m._tmp["log"][0]["loss"], 0.4)
        self.assertTrue(np.isnan(m._tmp["log"][1]["loss"]))
        self.assertEqual(m.aux["tag"], 5)
        self.assertAlmostEqual(m._tmp["best"]["metric"], 0.4, places=6)
        # Losing trials (tags 1, 3, 4, 6) were released immediately (O(1) retention, not kept in buff!)
        self.assertIsNone(aux_refs[0]())  # tag 1 (losing)
        self.assertIsNone(aux_refs[2]())  # tag 3 (tie loser)
        self.assertIsNone(aux_refs[3]())  # tag 4 (losing)
        self.assertIsNone(aux_refs[5]())  # tag 6 (post-NaN loser)

class TestVectorizedIpsaeAndDefaultOffMediaContracts(unittest.TestCase):
    @staticmethod
    def _reference_calculate_ipsae_raw(pae_matrix, target_len, binder_len, pae_cutoff=10.0):
        from functions.ipsae_utils import calc_d0, ptm_func

        interface_pae = pae_matrix[target_len:, :target_len]
        valid_mask = interface_pae < pae_cutoff
        n0dom = int(np.any(valid_mask, axis=1).sum() + np.any(valid_mask, axis=0).sum())

        ipsae_byres = []
        for i in range(binder_len):
            valid = valid_mask[i]
            if valid.any():
                d0res = calc_d0(valid.sum())
                ipsae_byres.append(ptm_func(interface_pae[i][valid], d0res).mean())
            else:
                ipsae_byres.append(0.0)
        b_max = float(np.array(ipsae_byres).max()) if len(ipsae_byres) > 0 else 0.0

        interface_pae_rev = pae_matrix[:target_len, target_len:]
        valid_mask_rev = interface_pae_rev < pae_cutoff
        ipsae_byres_rev = []
        for i in range(target_len):
            valid = valid_mask_rev[i]
            if valid.any():
                d0res = calc_d0(valid.sum())
                ipsae_byres_rev.append(ptm_func(interface_pae_rev[i][valid], d0res).mean())
            else:
                ipsae_byres_rev.append(0.0)
        t_max = float(np.array(ipsae_byres_rev).max()) if len(ipsae_byres_rev) > 0 else 0.0
        return b_max, t_max, max(b_max, t_max), n0dom

    def test_vectorized_calculate_ipsae_matches_reference_across_random_and_edge_cases(self):
        from functions import ipsae_utils

        rng = np.random.default_rng(1337)
        for dtype in (np.float32, np.float64):
            for tlen, blen, cutoff in (
                (100, 65, 10.0),
                (217, 73, 10.0),
                (300, 106, 12.0),
                (15, 12, 8.0),
                (1, 1, 10.0),
            ):
                pae = rng.uniform(0.0, 28.0, size=(tlen + blen, tlen + blen)).astype(dtype)
                pae[tlen:, :tlen] *= dtype(0.45)
                ref_b, ref_t, ref_max, ref_n0 = self._reference_calculate_ipsae_raw(pae, tlen, blen, cutoff)

                vec_b = ipsae_utils._max_directional_ipsae(pae[tlen:, :tlen], pae[tlen:, :tlen] < cutoff)
                vec_t = ipsae_utils._max_directional_ipsae(pae[:tlen, tlen:], pae[:tlen, tlen:] < cutoff)
                self.assertEqual(vec_b, ref_b)
                self.assertEqual(vec_t, ref_t)

                got = ipsae_utils.calculate_ipsae(pae, tlen, blen, pae_cutoff=cutoff)
                self.assertEqual(got["n0dom"], ref_n0)
                self.assertAlmostEqual(got["ipSAE"], round(ref_max, 4), places=7)
                self.assertAlmostEqual(got["ipSAE_binder"], round(ref_b, 4), places=7)
                self.assertAlmostEqual(got["ipSAE_target"], round(ref_t, 4), places=7)

        pae_asym = np.full((30, 30), 25.0, dtype=np.float64)
        pae_asym[:20, 20:] = 2.0
        _, _, ref_max, _ = self._reference_calculate_ipsae_raw(pae_asym, 20, 10, 10.0)
        got_asym = ipsae_utils.calculate_ipsae(pae_asym, 20, 10, pae_cutoff=10.0)
        self.assertEqual(got_asym["n0dom"], 0)
        self.assertEqual(got_asym["ipSAE_binder"], 0.0)
        self.assertGreater(got_asym["ipSAE_target"], 0.1)
        self.assertEqual(got_asym["ipSAE"], round(ref_max, 4))

        self.assertEqual(
            ipsae_utils.calculate_ipsae(np.full((25, 25), 15.0, dtype=np.float32), 15, 10),
            {"ipSAE": 0.0, "ipSAE_binder": 0.0, "ipSAE_target": 0.0, "n0dom": 0},
        )
        self.assertEqual(
            ipsae_utils.calculate_ipsae(np.zeros((10, 10), dtype=np.float32), 10, 0),
            {"ipSAE": 0.0, "ipSAE_binder": 0.0, "ipSAE_target": 0.0, "n0dom": 0},
        )
        self.assertEqual(
            ipsae_utils.calculate_ipsae(np.zeros((10, 10), dtype=np.float32), 0, 10),
            {"ipSAE": 0.0, "ipSAE_binder": 0.0, "ipSAE_target": 0.0, "n0dom": 0},
        )

        pae_nan = np.full((12, 12), np.nan, dtype=np.float64)
        pae_nan[7, 0:4] = 3.0
        pae_nan[0, 7:10] = np.inf
        got_nan = ipsae_utils.calculate_ipsae(pae_nan, 7, 5, pae_cutoff=10.0)
        self.assertTrue(np.isfinite(got_nan["ipSAE"]))
        self.assertGreater(got_nan["ipSAE_binder"], 0.0)
        self.assertEqual(got_nan["ipSAE_target"], 0.0)

        # P2-8: Exact float32 rounding-boundary & reduction-order parity with baseline ptm_func
        pae_f32_edge = np.array([[0.0, 12.0], [1.99844253, 0.0]], dtype=np.float32)
        got_edge = ipsae_utils.calculate_ipsae(pae_f32_edge, 1, 1)
        self.assertEqual(got_edge["ipSAE"], 0.2127)
        self.assertEqual(got_edge["ipSAE_binder"], 0.2127)

        pae_f32_9x9 = np.full((9, 9), 12.0, dtype=np.float32)
        pae_f32_9x9[8, :8] = np.array([1.8, 6.4, 12.0, 3.3, 3.9, 7.4, 0.9, 3.5], dtype=np.float32)
        got_9x9 = ipsae_utils.calculate_ipsae(pae_f32_9x9, 8, 1)
        self.assertEqual(got_9x9["ipSAE"], 0.1576)
        self.assertEqual(got_9x9["ipSAE_binder"], 0.1576)

        with self.assertRaises(ValueError):
            ipsae_utils.calculate_ipsae(np.zeros((10, 10)), 6, 5)

class TrajectoryRuntimeTests(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads((ROOT / 'settings_advanced/default_4stage_multimer.json').read_text())
        self.pdb = str(ROOT / 'example/ubiquitin_1ubq.pdb')
        self.runtime = design.TrajectoryDesignRuntime()
        factory = patch.object(design, 'mk_afdesign_model',
                               side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw))
        self.build = factory.start()
        self.addCleanup(factory.stop)

    def test_shared_af_params_survives_clear_mem_and_distinguishes_fuse(self):
        from colabdesign.af.alphafold.model import data as af_data
        from colabdesign.shared.utils import clear_mem

        design._install_colabdesign_runtime_optimizations()
        design._SHARED_AF_PARAMS.clear()
        calls = []

        # Wrap the underlying loader inside _cached_get_params by calling prepare once first,
        # then directly exercising af_data.get_model_haiku_params with real jax.Array leaves.
        real_cached = af_data.get_model_haiku_params
        self.assertTrue(getattr(real_cached, '_fbc_shared_cached', False))

        def fake_loader(model_name, data_dir='.', fuse=None):
            calls.append((model_name, fuse))
            if model_name == 'missing_model':
                return None
            return {'w': design.jnp.ones((4, 4), dtype=design.jnp.float32) * (len(calls) + 1)}

        # Reinstall on top of fake_loader to verify _cached_get_params semantics directly.
        orig_flag = design._RUNTIME_OPTS_INSTALLED
        orig_fn = af_data.get_model_haiku_params
        try:
            design._RUNTIME_OPTS_INSTALLED = False
            af_data.get_model_haiku_params = fake_loader
            design._install_colabdesign_runtime_optimizations()
            cached_fn = af_data.get_model_haiku_params

            p1 = cached_fn('m1', data_dir='.', fuse=None)
            p2 = cached_fn('m1', data_dir='.', fuse=None)
            self.assertIs(p1, p2)
            self.assertEqual(len(calls), 1)

            # fuse=None vs fuse=False vs fuse=True must not collide.
            p_false = cached_fn('m1', data_dir='.', fuse=False)
            p_true = cached_fn('m1', data_dir='.', fuse=True)
            self.assertIsNot(p_false, p1)
            self.assertIsNot(p_true, p_false)
            self.assertEqual(len(calls), 3)

            # Missing checkpoint returning None must never be cached.
            self.assertIsNone(cached_fn('missing_model', data_dir='.', fuse=True))
            self.assertIsNone(cached_fn('missing_model', data_dir='.', fuse=True))
            self.assertEqual(len(calls), 5)

            # Simulating default uncached trajectory: clear_mem deletes all live jax.Array buffers.
            clear_mem()
            self.assertTrue(p1['w'].is_deleted())
            p3 = cached_fn('m1', data_dir='.', fuse=None)
            self.assertIsNot(p3, p1)
            self.assertFalse(p3['w'].is_deleted())
            np.testing.assert_array_equal(np.asarray(p3['w']), np.ones((4, 4), dtype=np.float32) * 7.0)
        finally:
            design._SHARED_AF_PARAMS.clear()
            af_data.get_model_haiku_params = orig_fn
            design._RUNTIME_OPTS_INSTALLED = orig_flag

class TestXlaFlagsPreservation(unittest.TestCase):
    def test_colabdesign_utils_import_preserves_xla_flags_in_fresh_subprocess(self):
        with tempfile.TemporaryDirectory() as tmp_mpl:
            cases = (
                ("unset", None, "--xla_gpu_enable_triton_gemm=false"),
                (
                    "caller_other_flags",
                    "--xla_gpu_autotune_level=0 --xla_gpu_force_compilation_parallelism=4",
                    "--xla_gpu_autotune_level=0 --xla_gpu_force_compilation_parallelism=4 --xla_gpu_enable_triton_gemm=false",
                ),
                (
                    "caller_explicit_triton_true",
                    "--xla_gpu_autotune_level=0 --xla_gpu_enable_triton_gemm=true",
                    "--xla_gpu_autotune_level=0 --xla_gpu_enable_triton_gemm=true",
                ),
            )
            for label, input_flags, expected_flags in cases:
                with self.subTest(case=label):
                    env = dict(os.environ)
                    env["PYTHONPATH"] = str(ROOT)
                    env["MPLCONFIGDIR"] = tmp_mpl
                    if input_flags is None:
                        env.pop("XLA_FLAGS", None)
                    else:
                        env["XLA_FLAGS"] = input_flags
                    proc = subprocess.run(
                        [
                            sys.executable,
                            "-c",
                            "import os, functions.colabdesign_utils; print(os.environ.get('XLA_FLAGS', ''))",
                        ],
                        cwd=str(ROOT),
                        env=env,
                        capture_output=True,
                        text=True,
                    )
                    self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
                    got = proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else ""
                    self.assertEqual(got, expected_flags)


class TestBackgroundCompilerShutdown(unittest.TestCase):
    def test_close_wait_with_cancel_queued_joins_active_and_cancels_queued(self):
        import threading
        from functions import runtime_lifecycle as rl

        started = threading.Event()
        release = threading.Event()
        ran: list[str] = []

        def task_a():
            started.set()
            release.wait(timeout=5.0)
            ran.append("a")
            return True

        def task_b():
            ran.append("b")
            return True

        bg = rl.BackgroundRuntimeCompiler(in_campaign_loop=True, enabled=True)
        bg.notify_step1_complete()
        bg.submit_after_step1(("a",), task_a, use_compile_lock=False)
        self.assertTrue(started.wait(timeout=5.0))
        bg.submit_after_step1(("b",), task_b, use_compile_lock=False)

        closed = threading.Event()

        def _do_close():
            bg.close(wait=True, cancel_queued=True)
            closed.set()

        t = threading.Thread(target=_do_close)
        t.start()
        # Active task has not finished yet, so close(wait=True) must block until it finishes
        self.assertFalse(closed.wait(timeout=0.05))
        release.set()
        t.join(timeout=5.0)
        self.assertTrue(closed.is_set())
        self.assertFalse(bg.has_active_task())
        self.assertEqual(ran, ["a"])


if __name__ == "__main__":
    unittest.main()
