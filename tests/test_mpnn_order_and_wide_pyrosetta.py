import ast
import copy
import csv
import gc
import json
import math
import multiprocessing
import os
import subprocess
import sys
import tempfile
import time
import unittest
import warnings
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from functions import campaign_state, contracts, pyrosetta_async, pyrosetta_utils, tmol_utils
from tests.test_pyrosetta_async import _write_mock_pyrosetta_worker

EXAMPLE_UBQ = ROOT / "example" / "UBQ.pdb"


def _write_csv_header(csv_path, columns):
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        csv.writer(fh).writerow(columns)


def _mp_race_publish_worker(
    design_dir,
    mpnn_csv,
    design_labels,
    src_pdb,
    design_name,
    seq,
    target_designs,
    barrier,
    out_queue,
):
    """Subprocess worker for strict multi-driver final-slot race test."""
    paths = {
        "Accepted": os.path.join(design_dir, "Accepted"),
    }
    state = campaign_state.CampaignState(design_dir)
    # Wait until both OS processes are simultaneously ready at the publication lock.
    barrier.wait()
    row = [None] * len(design_labels)
    row[0] = design_name
    row[6] = seq
    ok, _path = state.try_publish_accepted_design(
        None,
        design_paths=paths,
        mpnn_csv=mpnn_csv,
        mpnn_row=row,
        design_labels=design_labels,
        best_model_pdb=src_pdb,
        expected_invocation_id=None,
        target_designs_override=target_designs,
    )
    out_queue.put((design_name, bool(ok)))


class ResolveMpnnSelectionAndSizingTests(unittest.TestCase):
    def test_resolve_mpnn_selection_policy_all_backends_and_guards(self):
        active_filters = {"Average_i_pTM": {"threshold": 0.5, "higher": True}}
        no_filters = {"Average_i_pTM": {"threshold": None, "higher": True}}
        adv_default = {"save_all": False, "num_seqs": 20, "max_mpnn_sequences": 2}

        # Default without --mol1: stock order (screen_all_mpnn=False), wide PyRosetta waves enabled on wide host
        pol_pyro_default = contracts.resolve_mpnn_selection_policy(
            screen_all_mpnn=None,
            mol1_enabled=False,
            scoring_backend="pyrosetta",
            relax_backend="auto",
            async_pyrosetta_workers=40,
            poses_per_candidate=2,
            gpu_workers=1,
            filters=active_filters,
            advanced_settings=adv_default,
            env={},
        )
        self.assertFalse(pol_pyro_default.screen_all_mpnn)
        self.assertFalse(pol_pyro_default.screen_all_first)
        self.assertIsNone(pol_pyro_default.af2_rank_metric)
        self.assertFalse(pol_pyro_default.mol1_pool_active)
        self.assertTrue(pol_pyro_default.wide_pyro_waves)

        # Narrow PyRosetta (W=2, P=2 -> wave=1) or multi-driver or non-pyrosetta -> wide_pyro_waves=False
        for kw in (
            dict(scoring_backend="pyrosetta", async_pyrosetta_workers=2, gpu_workers=1),
            dict(scoring_backend="pyrosetta", async_pyrosetta_workers=40, gpu_workers=2),
            dict(scoring_backend="pyrosetta", relax_backend="omm-cuda", async_pyrosetta_workers=40),
            dict(scoring_backend="tmol", async_pyrosetta_workers=40),
            dict(scoring_backend="openmm", async_pyrosetta_workers=40),
        ):
            pol = contracts.resolve_mpnn_selection_policy(
                filters=active_filters, advanced_settings=adv_default, env={}, **kw
            )
            self.assertFalse(pol.wide_pyro_waves, f"Expected wide_pyro_waves=False for {kw}")
            self.assertFalse(pol.screen_all_mpnn)

        # Explicit --screen-all-mpnn without --mol1 works identically across ALL backends & honors --rank-by
        for backend, rb in (
            ("pyrosetta", "auto"),
            ("tmol", "auto"),
            ("openmm", "auto"),
            ("tmol", "omm-cuda"),
            ("pyrosetta", "omm-cuda"),
        ):
            pol_iptm = contracts.resolve_mpnn_selection_policy(
                screen_all_mpnn=True, mol1_enabled=False, rank_by="i_pTM",
                scoring_backend=backend, relax_backend=rb,
                filters=active_filters, advanced_settings=adv_default, env={},
            )
            self.assertTrue(pol_iptm.screen_all_mpnn and pol_iptm.screen_all_first)
            self.assertEqual(pol_iptm.af2_rank_metric, "i_pTM")
            self.assertFalse(pol_iptm.mol1_pool_active)

            pol_ipsae = contracts.resolve_mpnn_selection_policy(
                screen_all_mpnn=True, mol1_enabled=False, rank_by="ipSAE",
                scoring_backend=backend, relax_backend=rb,
                filters=active_filters, advanced_settings=adv_default, env={},
            )
            self.assertEqual(pol_ipsae.af2_rank_metric, "ipSAE")

        # Default WITH --mol1: pool_active=True, pool_cap=num_seqs (all), overlap-friendly (screen_all_first=False)
        pol_mol1_def = contracts.resolve_mpnn_selection_policy(
            screen_all_mpnn=None, mol1_enabled=True, rank_by="mol1",
            filters=active_filters, advanced_settings=adv_default, env={},
        )
        self.assertTrue(pol_mol1_def.screen_all_mpnn)
        self.assertTrue(pol_mol1_def.mol1_pool_active)
        self.assertFalse(pol_mol1_def.screen_all_first)
        self.assertIsNone(pol_mol1_def.af2_rank_metric)
        self.assertEqual(pol_mol1_def.mol1_pool_cap, 20)
        self.assertEqual(pol_mol1_def.local_pass_limit, 20)

        # --mol1 --mol1-pool 6 (bounded cap C < K < N): screens all AF2 first, collects up to 6
        pol_mol1_6 = contracts.resolve_mpnn_selection_policy(
            mol1_enabled=True, mol1_pool="6", rank_by="mol1",
            filters=active_filters, advanced_settings=adv_default, env={},
        )
        self.assertTrue(pol_mol1_6.mol1_pool_active and pol_mol1_6.screen_all_first)
        self.assertEqual(pol_mol1_6.mol1_pool_cap, 6)
        self.assertEqual(pol_mol1_6.af2_rank_metric, "i_pTM")

        # --mol1 --no-screen-all-mpnn or --mol1 --mol1-pool off -> validate-only
        for kw in (
            dict(screen_all_mpnn=False, mol1_enabled=True),
            dict(mol1_enabled=True, mol1_pool="off"),
            dict(mol1_enabled=True, mol1_pool="2"),
        ):
            pol_val = contracts.resolve_mpnn_selection_policy(
                filters=active_filters, advanced_settings=adv_default, env={}, **kw
            )
            self.assertFalse(pol_val.mol1_pool_active, f"Expected validate-only for {kw}")

        # Diagnostic runs fall back cleanly under implicit --mol1, reject explicit --mol1-pool expansion
        for diag_kw in (
            dict(filters=no_filters, advanced_settings=adv_default),
            dict(filters=active_filters, advanced_settings={**adv_default, "save_all": True}),
            dict(filters=active_filters, advanced_settings=adv_default, bypass_gates=True),
        ):
            pol_fb = contracts.resolve_mpnn_selection_policy(mol1_enabled=True, env={}, **diag_kw)
            self.assertFalse(pol_fb.mol1_pool_active)
            with self.assertRaises(ValueError):
                contracts.resolve_mpnn_selection_policy(
                    mol1_enabled=True, mol1_pool="all", env={}, **diag_kw
                )
        # When num_seqs == max_mpnn_sequences, --mol1-pool all reduces cleanly to ordinary validate-only (no larger pool)
        pol_eq_n = contracts.resolve_mpnn_selection_policy(
            mol1_enabled=True,
            mol1_pool="all",
            filters=active_filters,
            advanced_settings={**adv_default, "num_seqs": 2, "max_mpnn_sequences": 2},
            env={},
        )
        self.assertFalse(pol_eq_n.mol1_pool_active)

        # Invalid flag combinations fail fast
        for bad_kw in (
            dict(mol1_enabled=False, mol1_pool="6"),
            dict(mol1_enabled=True, screen_all_mpnn=False, mol1_pool="6"),
            dict(mol1_enabled=True, mol1_pool="1"),
            dict(mol1_enabled=True, mol1_pool="25"),
            dict(mol1_enabled=True, mol1_pool="bogus"),
        ):
            with self.assertRaises(ValueError, msg=f"Expected ValueError for {bad_kw}"):
                contracts.resolve_mpnn_selection_policy(
                    filters=active_filters, advanced_settings=adv_default, env={}, **bad_kw
                )

    def test_big_server_full_wave_sizing_and_queue_depth(self):
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("BINDCRAFT_ASYNC_PYROSETTA", None)
            os.environ.pop("BINDCRAFT_PYROSETTA_WORKERS", None)
            os.environ.pop("BINDCRAFT_ASYNC_PYROSETTA_QUEUE_DEPTH", None)

            # 256-vCPU / 1511 GiB server: full wave = num_seqs(20) * P(2) = 40 workers!
            w_big = pyrosetta_async.resolve_pyrosetta_worker_count(
                "auto",
                gpu_workers=1,
                cpu_count=256,
                avail_ram_gib=1511.0,
                wide_mode=True,
                poses_per_candidate=2,
                num_seqs=20,
            )
            self.assertEqual(w_big, 40)
            q_big = pyrosetta_async.resolve_async_pyrosetta_queue_depth(
                w_big, poses_per_candidate=2, num_seqs=20,
            )
            self.assertEqual(q_big, 21)

            # 64-vCPU / 256 GiB server: also hits full wave 40 workers!
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count(
                    "auto", gpu_workers=1, cpu_count=64, avail_ram_gib=256.0, wide_mode=True,
                ),
                40,
            )

            # 8-vCPU / 16 GiB workstation: min(6, 5, 40) = 5 workers
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count(
                    "auto", gpu_workers=1, cpu_count=8, avail_ram_gib=16.0, wide_mode=True,
                ),
                5,
            )

            # Small num_seqs (e.g. num_seqs=8, P=2): caps at 16 rather than 40
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count(
                    "auto", gpu_workers=1, cpu_count=256, avail_ram_gib=1511.0,
                    wide_mode=True, poses_per_candidate=2, num_seqs=8,
                ),
                16,
            )

    def test_lifo_hot_worker_reuse_and_lazy_scaling(self):
        """Big max_workers pool spawns only 1 child for 1-pose work and scales lazily on bursts."""
        with tempfile.TemporaryDirectory() as td:
            worker_script = _write_mock_pyrosetta_worker(os.path.join(td, "mock_w.py"))

            def _touch(name):
                p = os.path.join(td, name)
                with open(p, "w", encoding="utf-8") as fh:
                    fh.write("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 80.00           C\nEND\n")
                return p

            pool = pyrosetta_async.AsyncPyRosettaPool(
                16,
                python_exe=sys.executable,
                worker_script=worker_script,
            )
            try:
                # 3 sequential 1-pose jobs -> only 1 worker ever spawned!
                for idx in range(3):
                    sc = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
                    job = sc.submit_relax([(_touch(f"FAST_s{idx}.pdb"), os.path.join(td, "rel", f"s{idx}.pdb"))])
                    job.result()
                self.assertEqual(len(pool.active_pids()), 1)

                # Now a 4-pose concurrent burst -> scales lazily to 4 PIDs (not 16!)
                sc_burst = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
                burst_pairs = [
                    (_touch(f"SLOW_b{i}.pdb"), os.path.join(td, "rel", f"b{i}.pdb"))
                    for i in range(4)
                ]
                sc_burst.submit_relax(burst_pairs).result()
                pids_after_burst = set(pool.active_pids())
                self.assertEqual(len(pids_after_burst), 4)

                # Next 1-pose task reuses one of the 4 hot workers, spawning 0 new PIDs
                sc_hot = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
                sc_hot.submit_relax([(_touch("FAST_hot.pdb"), os.path.join(td, "rel", "hot.pdb"))]).result()
                self.assertEqual(set(pool.active_pids()), pids_after_burst)
            finally:
                pool.shutdown(graceful=True)

    def test_cli_screen_all_mpnn_and_mol1_pool_parsing_and_forwarding(self):
        script = str(ROOT / "bindcraft.py")
        missing = str(ROOT / "__definitely_missing_screen_all_probe__.json")
        for extra_args in (
            ["--screen-all-mpnn"],
            ["--no-screen-all-mpnn"],
            ["--mol1", "--mol1-pool", "6"],
            ["--mol1", "--mol1-pool", "all"],
            ["--mol1", "--no-screen-all-mpnn"],
        ):
            proc = subprocess.run(
                [sys.executable, script, "--settings", missing, *extra_args],
                capture_output=True,
                text=True,
                timeout=15,
            )
            self.assertIn("FileNotFoundError", proc.stderr, f"Unexpected failure for {extra_args}: {proc.stderr}")

        # Removed --mpnn-order flag is rejected cleanly by argparse
        bad = subprocess.run(
            [sys.executable, script, "--settings", missing, "--mpnn-order", "iptm"],
            capture_output=True,
            text=True,
            timeout=15,
        )
        self.assertEqual(bad.returncode, 2)
        self.assertIn("--mpnn-order", bad.stderr)

        # Verify _build_worker_command forwards --screen-all-mpnn, --no-screen-all-mpnn, and --mol1-pool cleanly
        src = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
        self.assertIn('"--screen-all-mpnn"', src)
        self.assertIn('"--no-screen-all-mpnn"', src)
        self.assertIn('"--mol1-pool"', src)


class PredictBinderComplexRunRelaxFlagTests(unittest.TestCase):
    def test_run_relax_false_retains_passer_and_cleans_failer(self):
        from functions import colabdesign_utils

        with tempfile.TemporaryDirectory() as td:
            paths = campaign_state.generate_directories(td)
            failure_csv = os.path.join(td, "failures.csv")

            class FakePredModel:
                def __init__(self, iptm_val):
                    self.iptm_val = iptm_val
                    self._len = 10
                    self._target_len = 10
                    self._binder_len = 10
                    self.aux = {}

                def predict(self, seq=None, models=None, num_recycles=3, verbose=False):
                    self.aux = {
                        "log": {
                            "plddt": 0.90,
                            "ptm": 0.85,
                            "i_ptm": self.iptm_val,
                            "pae": 0.10,
                            "i_pae": 0.15,
                        },
                        "pae": [[1.0] * 20 for _ in range(20)],
                    }

                def save_pdb(self, out_path):
                    with open(out_path, "w", encoding="utf-8") as fh:
                        fh.write("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00           C\nEND\n")

                def set_seq(self, seq):
                    pass

                def set_seed(self, seed):
                    pass

            adv = {"num_recycles_validation": 1, "save_all": False, "predict_initial_guess": False}
            filters = {"1_i_pTM": {"threshold": 0.60, "higher": True}}
            relax_calls = []

            def fake_pr_relax_batch(pairs, **kw):
                relax_calls.append(list(pairs))
                for _s, dst in pairs:
                    os.makedirs(os.path.dirname(dst), exist_ok=True)
                    with open(dst, "w", encoding="utf-8") as fh:
                        fh.write("RELAXED\n")

            with patch.object(colabdesign_utils, "pr_relax_batch", side_effect=fake_pr_relax_batch), \
                 patch.object(colabdesign_utils, "calculate_ipsae", return_value={"ipSAE": 0.72}), \
                 patch.object(colabdesign_utils, "update_failures", return_value=None):
                # 1) Passing candidate with run_relax=False: PDB retained, relax NOT called!
                stats, passed, details = colabdesign_utils.predict_binder_complex(
                    FakePredModel(0.82), "A" * 10, "cand_pass",
                    str(EXAMPLE_UBQ), "A", 10, str(EXAMPLE_UBQ), [0, 1], adv, filters,
                    paths, failure_csv, seed=1, run_relax=False,
                )
                self.assertTrue(passed)
                self.assertEqual(relax_calls, [])
                self.assertTrue(os.path.isfile(os.path.join(paths["MPNN"], "cand_pass_model1.pdb")))
                self.assertTrue(os.path.isfile(os.path.join(paths["MPNN"], "cand_pass_model2.pdb")))
                self.assertAlmostEqual(stats[1]["ipSAE"], 0.72)

                # Now explicitly run relax_binder_complex on the retained passing PDBs
                colabdesign_utils.relax_binder_complex("cand_pass", [0, 1], paths)
                self.assertEqual(len(relax_calls), 1)
                self.assertEqual(len(relax_calls[0]), 2)

                # 2) Failing candidate with run_relax=False (save_all=False): PDB deleted!
                _stats_f, passed_f, _det_f = colabdesign_utils.predict_binder_complex(
                    FakePredModel(0.30), "A" * 10, "cand_fail",
                    str(EXAMPLE_UBQ), "A", 10, str(EXAMPLE_UBQ), [0, 1], adv, filters,
                    paths, failure_csv, seed=1, run_relax=False,
                )
                self.assertFalse(passed_f)
                self.assertFalse(os.path.exists(os.path.join(paths["MPNN"], "cand_fail_model1.pdb")))

                # 3) Default run_relax=True still relaxes inline
                relax_calls.clear()
                _s2, p2, _d2 = colabdesign_utils.predict_binder_complex(
                    FakePredModel(0.85), "A" * 10, "cand_inline",
                    str(EXAMPLE_UBQ), "A", 10, str(EXAMPLE_UBQ), [0, 1], adv, filters,
                    paths, failure_csv, seed=1,
                )
                self.assertTrue(p2)
                self.assertEqual(len(relax_calls), 1)


class BindcraftDriverMpnnOrderAndWidePoolTests(unittest.TestCase):
    _DRIVER_CODE = None
    _BASE_SCORES = {
        "binder_score": -1.0, "surface_hydrophobicity": 0.25, "interface_sc": 0.65,
        "interface_packstat": None, "interface_dG": -35.0, "interface_dSASA": 1200.0,
        "interface_dG_SASA_ratio": -2.5, "interface_fraction": 20.0,
        "interface_hydrophobicity": 50.0, "interface_nres": 12,
        "interface_interface_hbonds": 5, "interface_hbond_percentage": 50.0,
        "interface_delta_unsat_hbonds": 1, "interface_delta_unsat_hbonds_percentage": 10.0,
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

    def _run_driver_scenario(
        self,
        sub_dir,
        *,
        scoring_backend="pyrosetta",
        relax_backend=None,
        mpnn_order="iptm",
        mpnn_specs,
        max_mpnn_sequences=2,
        number_of_final_designs=10,
        max_attempts=1,
        save_all=False,
        pyro_pool=None,
        use_campaign_state=True,
        rank_by="i_pTM",
        mol1_pool_mode=False,
    ):
        out_dir = Path(sub_dir)
        paths = campaign_state.generate_directories(out_dir)
        traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
        mpnn_csv = str(out_dir / "mpnn_design_stats.csv")
        traj_csv = str(out_dir / "trajectory_stats.csv")
        final_csv = str(out_dir / "final_design_stats.csv")
        fail_csv = str(out_dir / "failure_csv.csv")
        rej_csv = str(out_dir / "rejected_mpnn_full_stats.csv")
        _ledger_obj = None
        _inv_id = None
        if use_campaign_state:
            _write_csv_header(mpnn_csv, design_labels)
            _write_csv_header(traj_csv, traj_labels)
            _write_csv_header(final_csv, final_labels)
            _write_csv_header(rej_csv, ["Design", "Sequence", "dG", "i_pTM"])
            _ledger_obj = campaign_state.CampaignState(str(out_dir))
            _inv_id = "test-inv-1"
            _ledger_obj.start_invocation(
                invocation_id=_inv_id,
                target_designs=number_of_final_designs,
                max_trajectories=None,
                max_attempts=max_attempts,
                rank_by="i_pTM",
                workers_planned=1,
                design_paths=paths,
            )

        events = []
        mol1_calls = []
        seq_to_spec = {spec["seq"]: spec for spec in mpnn_specs}
        name_to_spec = {}

        class FakeTraj:
            aux = {"log": {"terminate": "", "ipSAE": 0.65}}
            _tmp = {"best": {"aux": {"log": {"plddt": 0.88, "ptm": 0.78, "i_ptm": 0.72, "pae": 0.1, "i_pae": 0.2, "ipSAE": 0.65}}}}
            def get_seq(self, get_best=True): return ["A" * 65]

        class FakeRandom:
            def __init__(self):
                self._c = 0
            def randint(self, *a, **k):
                self._c += 1
                return [100 + self._c]
            def choice(self, values):
                return values[0]

        class FakeModel:
            def prep_inputs(self, **k): pass

        def predict_binder_complex(
            model, seq, mpnn_name, start_pdb, chains, length, traj_pdb, pred_models,
            adv_s, filts, dpaths, fcsv, seed=0, use_pyrosetta=False, backend="tmol",
            relax_backend=None, telemetry=None, run_relax=True,
        ):
            spec = seq_to_spec[seq]
            name_to_spec[mpnn_name] = spec
            events.append(("screen", mpnn_name, spec["iptm"]))
            passed = bool(spec.get("af2_pass", True))
            if passed:
                for m in pred_models:
                    prefix = spec.get("pdb_prefix", "FAST_")
                    p = Path(dpaths["MPNN"]) / f"{mpnn_name}_model{m+1}.pdb"
                    p.write_text(f"REMARK {prefix}{mpnn_name}\nATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00           C\nEND\n")
            stats = {
                m + 1: {
                    "pLDDT": 0.90, "pTM": 0.80, "i_pTM": spec["iptm"],
                    "pAE": 0.12, "i_pAE": 0.15, "ipSAE": spec.get("ipsae", 0.70),
                    "_raw_i_ptm": spec.get("raw_iptm", spec["iptm"]),
                    "_raw_ipSAE": spec.get("raw_ipsae", spec.get("ipsae", 0.70)),
                }
                for m in pred_models
            }
            if passed and run_relax:
                relax_binder_complex(mpnn_name, pred_models, dpaths, use_pyrosetta=use_pyrosetta, backend=backend, relax_backend=relax_backend)
            return stats, passed, ({} if passed else {"Average_i_pTM": "fail"})

        def relax_binder_complex(mpnn_name, pred_models, dpaths, use_pyrosetta=False, backend="tmol", relax_backend=None, telemetry=None):
            spec = name_to_spec[mpnn_name]
            events.append(("relax", mpnn_name, spec["iptm"]))
            pairs = []
            for m in pred_models:
                src = os.path.join(dpaths["MPNN"], f"{mpnn_name}_model{m+1}.pdb")
                dst = os.path.join(dpaths["MPNN/Relaxed"], f"{mpnn_name}_model{m+1}.pdb")
                # Allow slow/fast hint via filename prefix when using real mock pyrosetta worker!
                if pyro_pool is not None and spec.get("worker_tag"):
                    tagged_src = os.path.join(dpaths["MPNN"], f"{spec['worker_tag']}_{mpnn_name}_model{m+1}.pdb")
                    if os.path.exists(src):
                        Path(tagged_src).write_text(Path(src).read_text())
                    pairs.append((tagged_src, dst))
                else:
                    pairs.append((src, dst))
            if pyro_pool is not None:
                scope = pyrosetta_async.active_async_pyrosetta_scope()
                if scope is not None:
                    scope.submit_relax(pairs)
                    return
            for src, dst in pairs:
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                Path(dst).write_text(Path(src).read_text() if os.path.exists(src) else "RELAXED\n")

        def score_interface(pdb_path, binder_chain="B", **k):
            base = os.path.basename(pdb_path)
            mpnn_name = base.rsplit("_model", 1)[0]
            spec = name_to_spec.get(mpnn_name, {})
            sc = dict(self._BASE_SCORES)
            sc["interface_dG"] = spec.get("dG", -35.0)
            events.append(("score", mpnn_name))
            return sc, {"A": 1}, "B1,B2"

        def check_filters(mpnn_data, labels, filts):
            row = dict(zip(labels, mpnn_data))
            name = row["Design"]
            spec = name_to_spec[name]
            if spec.get("final_pass", True):
                return True
            return {"Average_dG": "fail"}

        def maybe_score_design_inline(**kw):
            mol1_calls.append(kw.get("design_name"))

        def predict_binder_alone(model, seq, mpnn_name, length, *a, **kw):
            for m in pred_models:
                (Path(paths["MPNN/Binder"]) / f"{mpnn_name}_model{m+1}.pdb").write_text("MONOMER\n")
            return {m + 1: {"pLDDT": 0.9, "pTM": 0.8, "pAE": 0.1} for m in pred_models}

        def calculate_averages(stats, handle_aa=False):
            if not stats:
                return {}
            keys = set()
            for d in stats.values():
                keys.update(d.keys())
            out = {}
            for k in keys:
                vals = [d[k] for d in stats.values() if k in d and isinstance(d[k], (int, float)) and not isinstance(d[k], bool)]
                if vals:
                    out[k] = round(sum(vals) / len(vals), 4)
            return out

        advanced = dict(
            design_algorithm="4stage", enable_mpnn=True, num_seqs=len(mpnn_specs),
            force_reject_AA=False, omit_AAs="", optimise_beta=False, num_recycles_validation=1,
            af_params_dir="unused", predict_initial_guess=False, predict_bigbang=False,
            rm_template_seq_predict=False, rm_template_sc_predict=False,
            save_mpnn_fasta=False, remove_unrelaxed_complex=False, remove_binder_monomer=False,
            save_design_animations=False, remove_unrelaxed_trajectory=False,
            save_all=save_all, max_mpnn_sequences=max_mpnn_sequences,
            start_monitoring=100, enable_rejection_check=False,
        )
        target = dict(
            design_path=str(out_dir), binder_name="UBQ", starting_pdb=str(EXAMPLE_UBQ),
            chains="A", target_hotspot_residues="A44", lengths=[65, 65],
            number_of_final_designs=number_of_final_designs,
        )
        pred_models = [0, 1]
        _mol1_real_mod = __import__("bindcraft_stdlib").load_mol1_utils(repo_root=ROOT) if mol1_pool_mode else None
        _mol1_cfg_obj = (
            _mol1_real_mod.Mol1Config(enabled=True, recycles=3, samples=2, steps=50, seed=101, max_rmsd=2.5, use_msa=False)
            if mol1_pool_mode
            else None
        )
        _sel_pol = contracts.resolve_mpnn_selection_policy(
            screen_all_mpnn=(True if mol1_pool_mode else (mpnn_order == "iptm")),
            mol1_enabled=bool(mol1_pool_mode),
            rank_by=("mol1" if mol1_pool_mode else rank_by),
            scoring_backend=scoring_backend,
            relax_backend=relax_backend,
            async_pyrosetta_workers=(pyro_pool.num_workers if pyro_pool is not None else 0),
            gpu_workers=1,
            filters={"Average_dG": {"threshold": -20.0, "higher": False}},
            advanced_settings=advanced,
            env={},
        )
        _driver_insert_data = (
            (lambda csv_p, row_v, cols=None: campaign_state.locked_append_csv_row(csv_p, row_v, cols))
            if (mol1_pool_mode and use_campaign_state)
            else (lambda *a, **k: None)
        )
        env = dict(
            time=time, os=os, gc=gc, warnings=warnings, shutil=__import__("shutil"),
            np=SimpleNamespace(random=FakeRandom(), arange=lambda a, b: list(range(a, b))),
            copy_dict=copy.deepcopy,
            args=SimpleNamespace(
                rank_by=("mol1" if mol1_pool_mode else rank_by),
                max_attempts=max_attempts,
                screen_all_mpnn=(True if mol1_pool_mode else (mpnn_order == "iptm")),
                mol1_pool=None,
            ),
            TrajectoryDesignRuntime=lambda *a, **k: None,
            target_settings=target, advanced_settings=advanced,
            filters={"Average_dG": {"threshold": -20.0, "higher": False}},
            design_paths=paths,
            mpnn_csv=mpnn_csv, trajectory_csv=traj_csv, final_csv=final_csv,
            failure_csv=fail_csv, rejected_mpnn_full_stats_csv=rej_csv,
            filter_column_names_for_rejected_log=["dG", "i_pTM"],
            rejected_stats_columns=["Design", "Sequence", "dG", "i_pTM"],
            trajectory_labels=traj_labels, design_labels=design_labels, final_labels=final_labels,
            settings_file="target", filters_file="filters", advanced_file="advanced",
            design_models=[0], prediction_models=pred_models,
            multimer_validation=False,
            use_pyrosetta=(scoring_backend == "pyrosetta"),
            scoring_backend=scoring_backend,
            relax_backend=relax_backend,
            _mpnn_selection_policy=_sel_pol,
            _worker_count=1,
            _pyrosetta_async_pool=pyro_pool,
            _pyrosetta_async_mod=pyrosetta_async if pyro_pool is not None else None,
            _pyrosetta_async_q_depth=(
                pyrosetta_async.resolve_async_pyrosetta_queue_depth(
                    pyro_pool.num_workers, poses_per_candidate=2, num_seqs=len(mpnn_specs),
                )
                if pyro_pool is not None
                else 0
            ),
            AsyncTmolDrainQueue=tmol_utils.AsyncTmolDrainQueue,
            resolve_async_tmol_queue_depth=lambda **kw: 1,
            _cross_traj_enabled_fn=lambda **kw: False,
            _campaign_state_mod=campaign_state if use_campaign_state else None,
            _campaign_ledger=_ledger_obj,
            invocation_id=_inv_id,
            worker_count=1,
            is_coordinator_worker=bool(mol1_pool_mode),
            rank_by_column=("Mol1_Interface_ipTM" if mol1_pool_mode else rank_by),
            _mol1_mod=(
                SimpleNamespace(
                    maybe_score_design_inline=maybe_score_design_inline,
                    stage_mol1_pool_candidate=_mol1_real_mod.stage_mol1_pool_candidate,
                    write_mol1_pool_manifest=_mol1_real_mod.write_mol1_pool_manifest,
                )
                if mol1_pool_mode
                else SimpleNamespace(maybe_score_design_inline=maybe_score_design_inline)
            ),
            _mol1_config=_mol1_cfg_obj,
            _mol1_inline_state=None,
            check_accepted_designs=lambda dpaths, mcsv, flabels, fcsv, adv, tset, dlabels, **kw: (
                len(list(Path(dpaths["Accepted"]).glob("*.pdb"))) >= number_of_final_designs
            ),
            check_n_trajectories=lambda *a, **k: False,
            load_helicity=lambda *a, **k: 0.5,
            check_filters=check_filters,
            calc_helicity=lambda *a, **k: 0.5,
            mk_design_model=lambda *a, **k: FakeModel(),
            mk_afdesign_model=lambda *a, **k: FakeModel(),
            binder_hallucination=lambda *a, **k: (events.append(("traj_design",)) or FakeTraj()),
            save_trajectory_pdb=lambda traj, pdb_path: Path(pdb_path).write_text("TRAJ\n"),
            calculate_clash_score=lambda *a, **k: 0,
            pr_relax=lambda src, dst, **k: Path(dst).write_text("RELAXED_TRAJ\n"),
            score_interface=score_interface,
            calc_ss_percentage=lambda *a, **k: (50.0, 10.0, 40.0, 60.0, 10.0, 30.0, 0.88, 0.90),
            mpnn_gen_sequence=lambda *a, **k: {
                "seq": [s["seq"] for s in mpnn_specs],
                "score": [1.0] * len(mpnn_specs),
                "seqid": [0.5] * len(mpnn_specs),
            },
            predict_binder_complex=predict_binder_complex,
            relax_binder_complex=relax_binder_complex,
            predict_binder_alone=predict_binder_alone,
            unaligned_rmsd=lambda *a, **k: 0.5,
            target_pdb_rmsd=lambda *a, **k: 0.5,
            calculate_averages=calculate_averages,
            validate_design_sequence=lambda *a, **k: "",
            insert_data=_driver_insert_data,
            update_failures=lambda *a, **k: None,
            save_fasta=lambda *a, **k: None,
            clear_mem=lambda: None,
            clear_dssp_cache=lambda: None,
            _tmol_score_batch_fn=None,
        )
        exec(self._driver_code(), env)
        return out_dir, paths, events, mol1_calls, env

    def test_iptm_order_all_four_backends_ranking_ties_nan_and_fallthrough(self):
        """Verify iptm mode across pyrosetta/tmol/openmm/omm-cuda: screens all, sorts desc with stable ties & NaN last, falls through on late reject."""
        specs = [
            # ordinal 1: NaN i_pTM (must sort LAST!)
            {"seq": "A" * 60 + "AAAAA", "iptm": float("nan"), "af2_pass": True, "final_pass": True},
            # ordinal 2: 0.72 (ties with ordinal 5 -> ordinal 2 MUST beat ordinal 5!)
            {"seq": "A" * 60 + "BBBBB", "iptm": 0.72, "af2_pass": True, "final_pass": True},
            # ordinal 3: 0.95 (highest, but FAILS late dG filter -> must fall through!)
            {"seq": "A" * 60 + "CCCCC", "iptm": 0.95, "af2_pass": True, "final_pass": False, "dG": -5.0},
            # ordinal 4: AF2 screen reject (must NEVER be relaxed!)
            {"seq": "A" * 60 + "DDDDD", "iptm": 0.99, "af2_pass": False, "final_pass": True},
            # ordinal 5: 0.72 (tied with ordinal 2 -> loses tie-break!)
            {"seq": "A" * 60 + "EEEEE", "iptm": 0.72, "af2_pass": True, "final_pass": True},
            # ordinal 6: 0.88 (2nd highest -> ACCEPTED!)
            {"seq": "A" * 60 + "FFFFF", "iptm": 0.88, "af2_pass": True, "final_pass": True},
        ]
        for backend, rb in (
            ("pyrosetta", None),
            ("tmol", None),
            ("openmm", None),
            ("tmol", "omm-cuda"),
        ):
            with tempfile.TemporaryDirectory() as td:
                out_dir, paths, events, mol1_calls, _env = self._run_driver_scenario(
                    os.path.join(td, f"{backend}_{rb}"),
                    scoring_backend=backend,
                    relax_backend=rb,
                    mpnn_order="iptm",
                    mpnn_specs=specs,
                    max_mpnn_sequences=2,
                )
                screen_events = [e[1] for e in events if e[0] == "screen"]
                relax_events = [e[1] for e in events if e[0] == "relax"]
                # Pass 1 screened ALL 6 before Pass 2 relaxed ANY!
                self.assertEqual(len(screen_events), 6, f"{backend}/{rb}")
                first_relax_idx = next(i for i, e in enumerate(events) if e[0] == "relax")
                last_screen_idx = max(i for i, e in enumerate(events) if e[0] == "screen")
                self.assertGreater(first_relax_idx, last_screen_idx, f"{backend}/{rb}: must finish Pass-1 before Pass-2")

                # Relax order: mpnn3 (0.95, late reject) -> mpnn6 (0.88, accept #1) -> mpnn2 (0.72 tie winner, accept #2) -> STOP!
                # mpnn5 (0.72 tie loser) and mpnn1 (NaN) are NEVER relaxed!
                suffixes = [n.split("_")[-1] for n in relax_events]
                self.assertEqual(suffixes, ["mpnn3", "mpnn6", "mpnn2"], f"Wrong relax order for {backend}/{rb}: {suffixes}")

                # Accepted designs & Mol-1 calls are ONLY mpnn6 and mpnn2!
                accepted = sorted(p.name for p in Path(paths["Accepted"]).glob("*.pdb"))
                self.assertEqual(len(accepted), 2)
                self.assertTrue(any("_mpnn6_" in a for a in accepted))
                self.assertTrue(any("_mpnn2_" in a for a in accepted))
                self.assertEqual([n.split("_")[-1] for n in mol1_calls], ["mpnn6", "mpnn2"])

                # Un-dispatched passers (mpnn5, mpnn1) had their unrelaxed PDBs cleaned up!
                leftover_unrelaxed = [p.name for p in Path(paths["MPNN"]).glob("*.pdb")]
                self.assertFalse(any("_mpnn5_" in f or "_mpnn1_" in f for f in leftover_unrelaxed), leftover_unrelaxed)

                # Zero leaked sequence reservations in campaign_state!
                self.assertEqual(
                    campaign_state._load_active_mpnn_reservations_unlocked(Path(out_dir)),
                    {},
                )

    def test_stock_mode_stops_lazily_without_screening_tail(self):
        specs = [
            {"seq": "A" * 60 + f"SEQ{i:02d}", "iptm": 0.70 + 0.01 * i, "af2_pass": True, "final_pass": True}
            for i in range(6)
        ]
        with tempfile.TemporaryDirectory() as td:
            _out, _paths, events, mol1_calls, _env = self._run_driver_scenario(
                td,
                scoring_backend="tmol",
                mpnn_order="stock",
                mpnn_specs=specs,
                max_mpnn_sequences=2,
            )
            screens = [e[1].split("_")[-1] for e in events if e[0] == "screen"]
            self.assertEqual(screens, ["mpnn1", "mpnn2"])
            self.assertEqual([n.split("_")[-1] for n in mol1_calls], ["mpnn1", "mpnn2"])

    def test_zero_and_one_passer_edge_cases(self):
        # 0 passers
        specs_zero = [
            {"seq": "A" * 60 + f"Z{i:04d}", "iptm": 0.3, "af2_pass": False, "final_pass": False}
            for i in range(3)
        ]
        with tempfile.TemporaryDirectory() as td:
            _out, paths, events, mol1_calls, _env = self._run_driver_scenario(
                td, scoring_backend="pyrosetta", mpnn_order="iptm", mpnn_specs=specs_zero,
            )
            self.assertEqual([e for e in events if e[0] == "relax"], [])
            self.assertEqual(mol1_calls, [])
            self.assertEqual(list(Path(paths["Accepted"]).glob("*.pdb")), [])

        # 1 passer
        specs_one = [
            {"seq": "A" * 60 + "ONE01", "iptm": 0.4, "af2_pass": False},
            {"seq": "A" * 60 + "ONE02", "iptm": 0.85, "af2_pass": True, "final_pass": True},
        ]
        with tempfile.TemporaryDirectory() as td:
            _out, paths, events, mol1_calls, _env = self._run_driver_scenario(
                td, scoring_backend="pyrosetta", mpnn_order="iptm", mpnn_specs=specs_one, max_mpnn_sequences=2,
            )
            self.assertEqual([e[1].split("_")[-1] for e in events if e[0] == "relax"], ["mpnn2"])
            self.assertEqual(len(list(Path(paths["Accepted"]).glob("*.pdb"))), 1)
            self.assertEqual(len(mol1_calls), 1)

    def test_stock_order_wide_pyrosetta_waves_keep_exact_stock_winners(self):
        """Wide PyRosetta with --screen-all-mpnn OFF launches parallel wave in stock order,
        commits exact stock winners (mpnn1, mpnn2) over higher-i_pTM mpnn4/5, and skips mpnn7..8."""
        specs = [
            {"seq": "A" * 60 + "AAA01", "iptm": 0.72, "af2_pass": True, "final_pass": True, "worker_tag": "SLOW"},
            {"seq": "A" * 60 + "AAA02", "iptm": 0.73, "af2_pass": True, "final_pass": True, "worker_tag": "SLOW"},
            {"seq": "A" * 60 + "AAA03", "iptm": 0.85, "af2_pass": True, "final_pass": True, "worker_tag": "FAST"},
            {"seq": "A" * 60 + "AAA04", "iptm": 0.95, "af2_pass": True, "final_pass": True, "worker_tag": "FAST"},
            {"seq": "A" * 60 + "AAA05", "iptm": 0.94, "af2_pass": True, "final_pass": True, "worker_tag": "FAST"},
            {"seq": "A" * 60 + "AAA06", "iptm": 0.91, "af2_pass": True, "final_pass": True, "worker_tag": "FAST"},
            {"seq": "A" * 60 + "AAA07", "iptm": 0.99, "af2_pass": True, "final_pass": True, "worker_tag": "FAST"},
            {"seq": "A" * 60 + "AAA08", "iptm": 0.98, "af2_pass": True, "final_pass": True, "worker_tag": "FAST"},
        ]
        with tempfile.TemporaryDirectory() as td:
            worker_script = _write_mock_pyrosetta_worker(os.path.join(td, "mock_stock_wide_w.py"))
            pool = pyrosetta_async.AsyncPyRosettaPool(
                12, python_exe=sys.executable, worker_script=worker_script
            )
            try:
                _od, paths, events, mol1_calls, _env = self._run_driver_scenario(
                    os.path.join(td, "run"),
                    scoring_backend="pyrosetta",
                    mpnn_order="stock",
                    mpnn_specs=specs,
                    max_mpnn_sequences=2,
                    number_of_final_designs=10,
                    max_attempts=1,
                    pyro_pool=pool,
                    use_campaign_state=True,
                )
            finally:
                pool.shutdown(graceful=True)
            screened = [e[1] for e in events if e[0] == "screen"]
            # pool(12) -> wave_candidates=6, queue_depth=7 -> at most 7 screened before cap stops wave (never mpnn8)
            self.assertLessEqual(len(screened), 7)
            self.assertNotIn("UBQ_l65_s101_mpnn8", screened)
            accepted = sorted(campaign_state.valid_accepted_pdb_map(paths).keys())
            self.assertEqual(accepted, ["UBQ_l65_s101_mpnn1", "UBQ_l65_s101_mpnn2"])
            self.assertEqual(mol1_calls, ["UBQ_l65_s101_mpnn1", "UBQ_l65_s101_mpnn2"])

    def test_screen_all_mpnn_unrounded_tiebreak_and_ipsae_ranking(self):
        """Unrounded _raw_i_ptm breaks 2-decimal ties; exact i_pTM ties break by _raw_ipSAE;
        --rank-by ipSAE sorts primarily by _raw_ipSAE."""
        specs = [
            {"seq": "A" * 60 + "TIE01", "iptm": 0.81, "raw_iptm": 0.806, "ipsae": 0.60, "af2_pass": True, "final_pass": True},
            {"seq": "A" * 60 + "TIE02", "iptm": 0.81, "raw_iptm": 0.814, "ipsae": 0.62, "af2_pass": True, "final_pass": True},
            {"seq": "A" * 60 + "TIE03", "iptm": 0.81, "raw_iptm": 0.814, "ipsae": 0.75, "af2_pass": True, "final_pass": True},
            {"seq": "A" * 60 + "TIE04", "iptm": 0.77, "raw_iptm": 0.771, "ipsae": 0.85, "af2_pass": True, "final_pass": True},
        ]
        with tempfile.TemporaryDirectory() as td:
            _od1, paths1, _ev1, _m1, _e1 = self._run_driver_scenario(
                os.path.join(td, "iptm"), scoring_backend="openmm", mpnn_order="iptm",
                rank_by="i_pTM", mpnn_specs=specs, max_mpnn_sequences=2,
            )
            acc_iptm = sorted(campaign_state.valid_accepted_pdb_map(paths1).keys())
            self.assertEqual(acc_iptm, ["UBQ_l65_s101_mpnn2", "UBQ_l65_s101_mpnn3"])

            _od2, paths2, _ev2, _m2, _e2 = self._run_driver_scenario(
                os.path.join(td, "ipsae"), scoring_backend="openmm", mpnn_order="iptm",
                rank_by="ipSAE", mpnn_specs=specs, max_mpnn_sequences=2,
            )
            acc_ipsae = sorted(campaign_state.valid_accepted_pdb_map(paths2).keys())
            self.assertEqual(acc_ipsae, ["UBQ_l65_s101_mpnn3", "UBQ_l65_s101_mpnn4"])

    def test_mol1_pool_mode_driver_loop_stages_privately_and_reserves_slots(self):
        """Real bindcraft.py driver loop with mol1_pool_active=True stages ALL 4 filter-passers
        under Mol1/Pool/, writes mpnn_design_stats.csv once each, leaves Accepted/ empty, skips
        inline Mol-1, reserves q=2 slots, and stops claiming with pool_ready before traj 2."""
        specs = [
            {"seq": "A" * 60 + "PL001", "iptm": 0.75, "af2_pass": True, "final_pass": True},
            {"seq": "A" * 60 + "PL002", "iptm": 0.82, "af2_pass": True, "final_pass": True},
            {"seq": "A" * 60 + "PL003", "iptm": 0.79, "af2_pass": True, "final_pass": False, "dG": -5.0},
            {"seq": "A" * 60 + "PL004", "iptm": 0.84, "af2_pass": True, "final_pass": True},
            {"seq": "A" * 60 + "PL005", "iptm": 0.88, "af2_pass": True, "final_pass": True},
        ]
        with tempfile.TemporaryDirectory() as td:
            out_dir, paths, events, mol1_calls, env = self._run_driver_scenario(
                td,
                scoring_backend="openmm",
                mpnn_specs=specs,
                max_mpnn_sequences=2,
                number_of_final_designs=2,
                max_attempts=3,
                use_campaign_state=True,
                mol1_pool_mode=True,
            )
            traj_events = [e for e in events if e[0] == "traj_design"]
            self.assertEqual(len(traj_events), 1)
            self.assertEqual(env.get("_driver_stop_reason"), "pool_ready")
            self.assertEqual(mol1_calls, [])
            self.assertEqual(list(Path(paths["Accepted"]).glob("*.pdb")), [])
            ledger = env["_campaign_ledger"]
            self.assertEqual(ledger.effective_design_slots(paths), (0, 2))
            pending = ledger.pending_mol1_pools(design_paths=paths)
            self.assertEqual(len(pending), 1)
            self.assertEqual(pending[0]["pool_size"], 4)
            self.assertEqual(pending[0]["reserved_slots"], 2)
            manifest = json.loads((out_dir / pending[0]["manifest_rel"]).read_text(encoding="utf-8"))
            self.assertTrue(manifest["complete"])
            self.assertEqual(len(manifest["candidates"]), 4)
            with open(out_dir / "mpnn_design_stats.csv", "r", encoding="utf-8-sig", newline="") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(len(rows), 5)
            self.assertEqual(len({r["Design"] for r in rows}), 5)

    def test_wide_async_pyrosetta_single_wave_reverse_completion_and_mol1_guard(self):
        """Real AsyncPyRosettaPool(12): 6 passers launch in ONE wave; #1/#2 SLOW, #3..#6 FAST.
        FIFO commits ONLY #1 & #2, skips #3..#6 BEFORE CSV/Mol-1, cleans files, preserves worker PIDs!"""
        with tempfile.TemporaryDirectory() as td:
            worker_script = _write_mock_pyrosetta_worker(os.path.join(td, "mock_wide_w.py"))
            pool = pyrosetta_async.AsyncPyRosettaPool(
                12,
                python_exe=sys.executable,
                worker_script=worker_script,
            )
            try:
                # 6 passers ordered by descending iptm:
                # rank 1 (mpnn4, 0.94, SLOW), rank 2 (mpnn2, 0.90, SLOW),
                # ranks 3..6 (mpnn1/3/5/6, FAST -> complete BEFORE #1/#2!)
                specs = [
                    {"seq": "A" * 60 + "W0001", "iptm": 0.80, "af2_pass": True, "final_pass": True, "worker_tag": "FAST"},
                    {"seq": "A" * 60 + "W0002", "iptm": 0.90, "af2_pass": True, "final_pass": True, "worker_tag": "SLOW"},
                    {"seq": "A" * 60 + "W0003", "iptm": 0.78, "af2_pass": True, "final_pass": True, "worker_tag": "FAST"},
                    {"seq": "A" * 60 + "W0004", "iptm": 0.94, "af2_pass": True, "final_pass": True, "worker_tag": "SLOW"},
                    {"seq": "A" * 60 + "W0005", "iptm": 0.76, "af2_pass": True, "final_pass": True, "worker_tag": "FAST"},
                    {"seq": "A" * 60 + "W0006", "iptm": 0.74, "af2_pass": True, "final_pass": True, "worker_tag": "FAST"},
                ]
                out_dir, paths, events, mol1_calls, _env = self._run_driver_scenario(
                    os.path.join(td, "run"),
                    scoring_backend="pyrosetta",
                    mpnn_order="iptm",
                    mpnn_specs=specs,
                    max_mpnn_sequences=2,
                    number_of_final_designs=10,
                    max_attempts=2,
                    pyro_pool=pool,
                )
                # Verify cross-trajectory handoff occurred: traj 2 design started BEFORE traj 1 committed!
                traj_design_indices = [i for i, e in enumerate(events) if e[0] == "traj_design"]
                self.assertEqual(len(traj_design_indices), 2)
                # All 6 candidates of traj 1 were submitted in ONE wave before traj 2 design started!
                s101_relaxes = [i for i, e in enumerate(events) if e[0] == "relax" and "s101_" in e[1]]
                self.assertEqual(len(s101_relaxes), 6)
                self.assertLess(max(s101_relaxes), traj_design_indices[1], "Full wave must submit before traj 2 starts")

                # Workers were NEVER killed when cap was hit: every spawned worker stays alive!
                # (LifoQueue lazy scaling may reuse fast warm workers instead of spawning all 12 under load.)
                spawned_workers = sum(1 for w in pool._workers if w._req_seq > 0)
                self.assertGreaterEqual(spawned_workers, 4, "At least 4 concurrent SLOW poses must spawn workers")
                self.assertEqual(
                    len(pool.active_pids()),
                    spawned_workers,
                    f"Healthy persistent workers must survive cap-skip! active={pool.active_pids()} spawned={spawned_workers}",
                )

                # Traj 1 commits top-2 i_pTM (mpnn4=0.94, mpnn2=0.90) despite reverse completion;
                # Traj 2 dedupes W0004/W0002 and commits top-2 of the 4 released sequences (mpnn1=0.80, mpnn2=0.78)!
                self.assertEqual(
                    mol1_calls,
                    ["UBQ_l65_s101_mpnn4", "UBQ_l65_s101_mpnn2", "UBQ_l65_s102_mpnn1", "UBQ_l65_s102_mpnn2"],
                    f"Surplus fast candidates must NEVER call Mol-1: {mol1_calls}",
                )

                # Exact 4 accepted PDBs + exact 4 rows in mpnn_design_stats.csv (zero surplus rows!)
                accepted = sorted(p.name for p in Path(paths["Accepted"]).glob("*.pdb"))
                self.assertEqual(len(accepted), 4)
                mpnn_lines = Path(out_dir / "mpnn_design_stats.csv").read_text(encoding="utf-8").strip().splitlines()
                self.assertEqual(len(mpnn_lines), 5, f"Expected header + 4 rows, got {mpnn_lines}")

                # Surplus relaxed PDBs for s101_mpnn1/3/5/6 and s102_mpnn3/4 were cleaned up!
                leftover_rel = [p.name for p in Path(paths["MPNN/Relaxed"]).glob("*.pdb")]
                for skipped in ("s101_mpnn1_", "s101_mpnn3_", "s101_mpnn5_", "s101_mpnn6_", "s102_mpnn3_", "s102_mpnn4_"):
                    self.assertFalse(any(skipped in f for f in leftover_rel), f"Surplus relaxed PDB not cleaned: {leftover_rel}")

                # Zero leaked sequence reservations!
                self.assertEqual(
                    campaign_state._load_active_mpnn_reservations_unlocked(Path(out_dir)),
                    {},
                )

                # Also verify save_all=True retains surplus candidate files instead of deleting them
                out_sa, paths_sa, _ev_sa, mol1_sa, _env_sa = self._run_driver_scenario(
                    os.path.join(td, "run_save_all"),
                    scoring_backend="pyrosetta",
                    mpnn_order="iptm",
                    mpnn_specs=specs,
                    max_mpnn_sequences=2,
                    number_of_final_designs=10,
                    max_attempts=1,
                    save_all=True,
                    pyro_pool=pool,
                )
                self.assertEqual([n.split("_")[-1] for n in mol1_sa], ["mpnn4", "mpnn2"])
                saved_rel = [p.name for p in Path(paths_sa["MPNN/Relaxed"]).glob("*.pdb")]
                self.assertTrue(any("_mpnn1_" in f for f in saved_rel), f"save_all=True must retain surplus PDBs: {saved_rel}")
            finally:
                pool.shutdown(graceful=True)


class StrictMultiDriverPublishRaceTests(unittest.TestCase):
    def test_concurrent_final_slot_race_never_overshoots_target_designs(self):
        """Two OS processes racing simultaneously for the final campaign slot produce exact target_designs."""
        with tempfile.TemporaryDirectory() as td:
            paths = campaign_state.generate_directories(td)
            _traj_l, design_labels, _final_l = campaign_state.generate_dataframe_labels()
            mpnn_csv = os.path.join(td, "mpnn_design_stats.csv")
            _write_csv_header(mpnn_csv, design_labels)

            # Seed 1 already-accepted design (target_designs = 2 -> only 1 slot left!)
            pdb_seed = os.path.join(td, "UBQ_seed_mpnn1_model1.pdb")
            Path(pdb_seed).write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00           C\nEND\n")
            st = campaign_state.CampaignState(td)
            row0 = [None] * len(design_labels)
            row0[0] = "UBQ_seed_mpnn1"
            row0[6] = "A" * 65
            ok0, _p0 = st.try_publish_accepted_design(
                None,
                design_paths=paths,
                mpnn_csv=mpnn_csv,
                mpnn_row=row0,
                design_labels=design_labels,
                best_model_pdb=pdb_seed,
                target_designs_override=2,
            )
            self.assertTrue(ok0)

            pdb_a = os.path.join(td, "UBQ_raceA_mpnn1_model1.pdb")
            pdb_b = os.path.join(td, "UBQ_raceB_mpnn1_model1.pdb")
            Path(pdb_a).write_text("ATOM      1  CA  ALA A   1       1.000   0.000   0.000  1.00 90.00           C\nEND\n")
            Path(pdb_b).write_text("ATOM      1  CA  ALA A   1       2.000   0.000   0.000  1.00 90.00           C\nEND\n")

            ctx = multiprocessing.get_context("spawn")
            barrier = ctx.Barrier(2)
            out_q = ctx.Queue()
            p1 = ctx.Process(
                target=_mp_race_publish_worker,
                args=(td, mpnn_csv, design_labels, pdb_a, "UBQ_raceA_mpnn1", "C" * 65, 2, barrier, out_q),
            )
            p2 = ctx.Process(
                target=_mp_race_publish_worker,
                args=(td, mpnn_csv, design_labels, pdb_b, "UBQ_raceB_mpnn1", "D" * 65, 2, barrier, out_q),
            )
            p1.start()
            p2.start()
            p1.join(timeout=15)
            p2.join(timeout=15)
            self.assertEqual(p1.exitcode, 0)
            self.assertEqual(p2.exitcode, 0)

            results = [out_q.get(timeout=5), out_q.get(timeout=5)]
            winners = [r for r in results if r[1]]
            losers = [r for r in results if not r[1]]
            self.assertEqual(len(winners), 1, f"Expected exactly 1 winner, got {results}")
            self.assertEqual(len(losers), 1, f"Expected exactly 1 loser, got {results}")

            # Exact 2 accepted PDBs and exact 2 rows in mpnn_design_stats.csv!
            accepted = sorted(p.name for p in Path(paths["Accepted"]).glob("*.pdb"))
            self.assertEqual(len(accepted), 2, f"Overshoot in Accepted/: {accepted}")
            lines = Path(mpnn_csv).read_text(encoding="utf-8").strip().splitlines()
            self.assertEqual(len(lines), 3, f"Overshoot in mpnn_design_stats.csv: {lines}")


class AstraAuditFootgunRegressionTests(unittest.TestCase):
    def test_nested_cgroup_v2_and_cgroup_v1_cap_auto_workers_on_256cpu_host(self):
        """256-CPU / 1.5-TiB host constrained to 16 CPUs / 96 GiB in nested v2 or v1 -> 14 workers (NOT 40!)."""
        with tempfile.TemporaryDirectory() as td:
            # 1) Nested cgroup v2 (/kubepods/burstable/pod123)
            cg_v2 = Path(td) / "cg_v2"
            leaf_v2 = cg_v2 / "kubepods" / "burstable" / "pod123"
            leaf_v2.mkdir(parents=True)
            (cg_v2 / "cpu.max").write_text("max 100000\n", encoding="utf-8")
            (cg_v2 / "memory.max").write_text("max\n", encoding="utf-8")
            (cg_v2 / "memory.current").write_text("0\n", encoding="utf-8")
            (leaf_v2 / "cpu.max").write_text("1600000 100000\n", encoding="utf-8")
            (leaf_v2 / "memory.max").write_text(str(96 * (1024 ** 3)) + "\n", encoding="utf-8")
            (leaf_v2 / "memory.current").write_text(str(4 * (1024 ** 3)) + "\n", encoding="utf-8")
            proc_v2 = Path(td) / "proc_cgroup_v2"
            proc_v2.write_text("0::/kubepods/burstable/pod123\n", encoding="utf-8")
            meminfo = Path(td) / "meminfo"
            meminfo.write_text("MemTotal: 1572864000 kB\nMemAvailable: 1468006400 kB\n", encoding="utf-8")

            with patch.object(os, "cpu_count", return_value=256), \
                 patch.object(os, "sched_getaffinity", return_value=set(range(256)), create=True):
                c_v2 = pyrosetta_async._available_cpu_count(cgroup_root=str(cg_v2), proc_cgroup_path=str(proc_v2))
                r_v2 = pyrosetta_async._available_host_ram_gib(
                    cgroup_root=str(cg_v2), proc_cgroup_path=str(proc_v2), proc_meminfo_path=str(meminfo),
                )
            self.assertEqual(c_v2, 16)
            self.assertAlmostEqual(r_v2, 92.0, delta=0.1)
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count(
                    "auto", gpu_workers=1, cpu_count=c_v2, avail_ram_gib=r_v2, wide_mode=True,
                ),
                14,
            )

            # 2) cgroup v1 (/docker/abc123)
            cg_v1 = Path(td) / "cg_v1"
            cpu_leaf = cg_v1 / "cpu" / "docker" / "abc123"
            mem_leaf = cg_v1 / "memory" / "docker" / "abc123"
            cpu_leaf.mkdir(parents=True)
            mem_leaf.mkdir(parents=True)
            (cpu_leaf / "cpu.cfs_quota_us").write_text("1600000\n", encoding="utf-8")
            (cpu_leaf / "cpu.cfs_period_us").write_text("100000\n", encoding="utf-8")
            (mem_leaf / "memory.limit_in_bytes").write_text(str(96 * (1024 ** 3)) + "\n", encoding="utf-8")
            (mem_leaf / "memory.usage_in_bytes").write_text(str(6 * (1024 ** 3)) + "\n", encoding="utf-8")
            proc_v1 = Path(td) / "proc_cgroup_v1"
            proc_v1.write_text("5:cpu,cpuacct:/docker/abc123\n8:memory:/docker/abc123\n", encoding="utf-8")

            with patch.object(os, "cpu_count", return_value=256), \
                 patch.object(os, "sched_getaffinity", return_value=set(range(256)), create=True):
                c_v1 = pyrosetta_async._available_cpu_count(cgroup_root=str(cg_v1), proc_cgroup_path=str(proc_v1))
                r_v1 = pyrosetta_async._available_host_ram_gib(
                    cgroup_root=str(cg_v1), proc_cgroup_path=str(proc_v1), proc_meminfo_path=str(meminfo),
                )
            self.assertEqual(c_v1, 16)
            self.assertAlmostEqual(r_v1, 90.0, delta=0.1)
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count(
                    "auto", gpu_workers=1, cpu_count=c_v1, avail_ram_gib=r_v1, wide_mode=True,
                ),
                14,
            )

    def test_failed_speculative_loser_does_not_kill_successful_campaign(self):
        """If #1 & #2 satisfy cap, a worker crash on speculative loser #3 is cleanly ignored (no campaign crash)."""
        harness = BindcraftDriverMpnnOrderAndWidePoolTests()
        with tempfile.TemporaryDirectory() as td:
            worker_script = _write_mock_pyrosetta_worker(os.path.join(td, "mock_crash_loser.py"))
            pool = pyrosetta_async.AsyncPyRosettaPool(
                8, python_exe=sys.executable, worker_script=worker_script,
            )
            try:
                specs = [
                    {"seq": "A" * 60 + "L0001", "iptm": 0.94, "af2_pass": True, "final_pass": True, "worker_tag": "SLOW"},
                    {"seq": "A" * 60 + "L0002", "iptm": 0.90, "af2_pass": True, "final_pass": True, "worker_tag": "SLOW"},
                    {"seq": "A" * 60 + "L0003", "iptm": 0.80, "af2_pass": True, "final_pass": True, "worker_tag": "CRASH"},
                ]
                out_dir, paths, _events, mol1_calls, _env = harness._run_driver_scenario(
                    os.path.join(td, "run"),
                    scoring_backend="pyrosetta",
                    mpnn_order="iptm",
                    mpnn_specs=specs,
                    max_mpnn_sequences=2,
                    number_of_final_designs=2,
                    max_attempts=1,
                    pyro_pool=pool,
                )
                accepted = sorted(p.name for p in Path(paths["Accepted"]).glob("*.pdb"))
                self.assertEqual(len(accepted), 2)
                self.assertEqual([n.split("_")[-1] for n in mol1_calls], ["mpnn1", "mpnn2"])
                self.assertEqual(campaign_state._load_active_mpnn_reservations_unlocked(Path(out_dir)), {})
            finally:
                pool.shutdown(graceful=True)

    def test_publication_stages_pdb_before_csv_and_fails_closed_on_read_error(self):
        """Missing/invalid source PDB must NOT append to mpnn_csv; transient CSV read OSError must raise."""
        with tempfile.TemporaryDirectory() as td:
            paths = campaign_state.generate_directories(td)
            _tl, design_labels, _fl = campaign_state.generate_dataframe_labels()
            mpnn_csv = os.path.join(td, "mpnn_design_stats.csv")
            _write_csv_header(mpnn_csv, design_labels)
            st = campaign_state.CampaignState(td)

            # 1) Empty/corrupt PDB fails staging BEFORE CSV append -> 0 rows written, sequence NOT consumed!
            bad_pdb = os.path.join(td, "UBQ_bad_mpnn1_model1.pdb")
            Path(bad_pdb).write_text("", encoding="utf-8")
            row = [None] * len(design_labels)
            row[0] = "UBQ_bad_mpnn1"
            row[6] = "M" * 65
            with self.assertRaises(OSError):
                st.try_publish_accepted_design(
                    None, design_paths=paths, mpnn_csv=mpnn_csv, mpnn_row=row,
                    design_labels=design_labels, best_model_pdb=bad_pdb, target_designs_override=2,
                )
            self.assertEqual(len(Path(mpnn_csv).read_text(encoding="utf-8").strip().splitlines()), 1)
            self.assertEqual(list(Path(paths["Accepted"]).glob("*.pdb")), [])

            # 2) Failed os.replace leaves CSV untouched and sequence reservable on retry!
            good_pdb = os.path.join(td, "UBQ_ok_mpnn1_model1.pdb")
            Path(good_pdb).write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00           C\nEND\n")
            with patch.object(campaign_state.os, "replace", side_effect=OSError("simulated rename failure")):
                with self.assertRaises(OSError):
                    st.try_publish_accepted_design(
                        None, design_paths=paths, mpnn_csv=mpnn_csv, mpnn_row=row,
                        design_labels=design_labels, best_model_pdb=good_pdb, target_designs_override=1,
                    )
            self.assertEqual(len(Path(mpnn_csv).read_text(encoding="utf-8").strip().splitlines()), 1)
            self.assertEqual(list(Path(paths["Accepted"]).glob("*.pdb")), [])
            self.assertTrue(
                campaign_state.locked_reserve_mpnn_sequence(td, mpnn_csv, row[6], claim_id="claim_retry")
            )
            campaign_state.locked_release_mpnn_sequence(td, row[6], claim_id="claim_retry")

            # 3) Failed CSV append after os.replace cleans up Accepted PDB so nothing leaks!
            with patch.object(campaign_state, "locked_append_csv_row", side_effect=OSError("simulated csv append failure")):
                with self.assertRaises(OSError):
                    st.try_publish_accepted_design(
                        None, design_paths=paths, mpnn_csv=mpnn_csv, mpnn_row=row,
                        design_labels=design_labels, best_model_pdb=good_pdb, target_designs_override=1,
                    )
            self.assertEqual(list(Path(paths["Accepted"]).glob("*.pdb")), [])

            # 4) Valid publish works, then transient CSV read OSError fails CLOSED (raises, never overshoots!)
            ok, _p = st.try_publish_accepted_design(
                None, design_paths=paths, mpnn_csv=mpnn_csv, mpnn_row=row,
                design_labels=design_labels, best_model_pdb=good_pdb, target_designs_override=1,
            )
            self.assertTrue(ok)
            with patch.object(campaign_state, "_read_csv_column_locked", side_effect=OSError("transient IO error")):
                with self.assertRaises(OSError):
                    st.try_publish_accepted_design(
                        None, design_paths=paths, mpnn_csv=mpnn_csv, mpnn_row=row,
                        design_labels=design_labels, best_model_pdb=good_pdb, target_designs_override=1,
                    )

    def test_queue_depth_override_and_all_nan_average_filter_rejection(self):
        from functions import generic_utils

        active_filters = {"Average_i_pTM": {"threshold": 0.5, "higher": True}}
        adv = {"save_all": False, "num_seqs": 20, "max_mpnn_sequences": 2}
        # Queue depth 1 disables wide_pyro_waves even with 14 workers
        self.assertFalse(
            contracts.resolve_mpnn_selection_policy(
                scoring_backend="pyrosetta", async_pyrosetta_workers=14,
                async_queue_depth=1, filters=active_filters, advanced_settings=adv, env={},
            ).wide_pyro_waves,
        )
        # All-NaN Average_i_pTM must be rejected by check_filters, while genuine None PackStat still skips!
        labels = ["Average_i_pTM", "1_i_pTM", "2_i_pTM", "Average_PackStat", "1_PackStat", "2_PackStat"]
        row_nan = [None, float("nan"), float("nan"), None, None, None]
        filts = {
            "Average_i_pTM": {"threshold": 0.5, "higher": True},
            "Average_PackStat": {"threshold": 0.5, "higher": True},
        }
        unmet = generic_utils.check_filters(row_nan, labels, filts)
        self.assertIsInstance(unmet, list)
        self.assertIn("Average_i_pTM", unmet)
        self.assertNotIn("Average_PackStat", unmet)

    def test_p1_6_wide_stock_order_pyrosetta_does_not_persist_deferred_af2_rejections_after_cap(self):
        """P1 #6: Speculative AF2 rejection on candidate #3 must NOT be persisted after #1 & #2 satisfy cap."""
        harness = BindcraftDriverMpnnOrderAndWidePoolTests()
        with tempfile.TemporaryDirectory() as td:
            worker_script = _write_mock_pyrosetta_worker(os.path.join(td, "mock_deferred_rej.py"))
            pool = pyrosetta_async.AsyncPyRosettaPool(
                8, python_exe=sys.executable, worker_script=worker_script,
            )
            try:
                specs = [
                    {"seq": "A" * 60 + "S0001", "iptm": 0.90, "af2_pass": True, "final_pass": True, "worker_tag": "SLOW"},
                    {"seq": "A" * 60 + "S0002", "iptm": 0.88, "af2_pass": True, "final_pass": True, "worker_tag": "SLOW"},
                    {"seq": "A" * 60 + "S0003", "iptm": 0.20, "af2_pass": False, "final_pass": False},
                ]
                out_dir, paths, _events, _mol1_calls, _env = harness._run_driver_scenario(
                    os.path.join(td, "run_wide_stock"),
                    scoring_backend="pyrosetta",
                    mpnn_order="stock",
                    mpnn_specs=specs,
                    max_mpnn_sequences=2,
                    number_of_final_designs=2,
                    max_attempts=1,
                    pyro_pool=pool,
                    use_campaign_state=True,
                )
                accepted = sorted(p.name for p in Path(paths["Accepted"]).glob("*.pdb"))
                self.assertEqual(len(accepted), 2)
                # Candidate #3's speculative AF2 rejection MUST NOT be logged to rejected_mpnn_full_stats.csv
                rej_csv = Path(out_dir) / "rejected_mpnn_full_stats.csv"
                with rej_csv.open("r", encoding="utf-8-sig", newline="") as fh:
                    rej_rows = list(csv.DictReader(fh))
                self.assertEqual(rej_rows, [])
                # Sequence reservation for candidate #3 MUST still be released!
                self.assertEqual(campaign_state._load_active_mpnn_reservations_unlocked(Path(out_dir)), {})
            finally:
                pool.shutdown(graceful=True)

    def test_p1_7_calculate_ipsae_preserves_unrounded_ipsae_raw_for_close_ties(self):
        """P1 #7: calculate_ipsae exposes full-precision ipSAE_raw alongside 4-decimal ipSAE."""
        import numpy as np
        from functions import ipsae_utils

        # Build two PAE matrices whose ipSAE values both round to the same 4-decimal value
        # but differ at the 5th decimal place.
        t_len, b_len = 10, 10
        pae_a = np.full((t_len + b_len, t_len + b_len), 25.0, dtype=np.float64)
        pae_b = np.full((t_len + b_len, t_len + b_len), 25.0, dtype=np.float64)
        pae_a[t_len:, :t_len] = 1.50000
        pae_a[:t_len, t_len:] = 1.50000
        pae_b[t_len:, :t_len] = 1.50005
        pae_b[:t_len, t_len:] = 1.50005

        res_a_pub = ipsae_utils.calculate_ipsae(pae_a, t_len, b_len)
        self.assertEqual(set(res_a_pub.keys()), {"ipSAE", "ipSAE_binder", "ipSAE_target", "n0dom"})
        res_a = ipsae_utils.calculate_ipsae(pae_a, t_len, b_len, return_raw=True)
        res_b = ipsae_utils.calculate_ipsae(pae_b, t_len, b_len, return_raw=True)
        self.assertEqual(res_a["ipSAE"], res_b["ipSAE"])
        self.assertIn("ipSAE_raw", res_a)
        self.assertIn("ipSAE_raw", res_b)
        self.assertGreater(res_a["ipSAE_raw"], res_b["ipSAE_raw"])


if __name__ == "__main__":
    unittest.main()
