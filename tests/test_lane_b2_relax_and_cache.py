# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Unit tests for Lane B2: content-hashed DSSP cache, checks_out_of_reach, and omm-cuda relax."""
from __future__ import annotations

import argparse
import ast
import contextlib
import copy
import functools
import gc
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile
import threading
import time
import types
import unittest
from unittest.mock import patch
import warnings

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import bindcraft_stdlib

contracts = bindcraft_stdlib.load_contracts(repo_root=ROOT)
campaign_state = bindcraft_stdlib.load_campaign_state(repo_root=ROOT)


def _load_biopython_utils_isolated():
    for req_mod in ("Bio", "numpy", "scipy"):
        if importlib.util.find_spec(req_mod) is None:
            return None
    fake_pkg = types.ModuleType("functions")
    fake_pkg.__path__ = [str(ROOT / "functions")]
    log_mod = bindcraft_stdlib.load_stdlib_module(
        "functions.logging_utils", "functions/logging_utils.py", repo_root=ROOT
    )
    fake_pkg.logging_utils = log_mod
    with patch.dict(sys.modules, {"functions": fake_pkg, "functions.logging_utils": log_mod}):
        return bindcraft_stdlib.load_stdlib_module(
            "functions.biopython_utils", "functions/biopython_utils.py", repo_root=ROOT, reload=True
        )


class TestDsspContentHashedCache(unittest.TestCase):
    def setUp(self):
        self.bpu = _load_biopython_utils_isolated()
        if self.bpu is None:
            self.skipTest("Bio/numpy/scipy not installed in this Python interpreter")
        self.bpu.clear_dssp_cache()
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.addCleanup(self.bpu.clear_dssp_cache)

    def test_dssp_cache_key_format_for_file_vs_nonexistent_path(self):
        missing = os.path.join(self.tmp.name, "missing.pdb")
        self.assertEqual(self.bpu._dssp_cache_key(missing), missing)

        pdb_path = Path(self.tmp.name) / "real.pdb"
        payload = b"ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 90.00           C\nEND\n"
        pdb_path.write_bytes(payload)
        real_p = os.path.realpath(str(pdb_path))
        st = os.stat(real_p)
        key = self.bpu._dssp_cache_key(str(pdb_path))
        self.assertEqual(
            key,
            (
                real_p,
                int(st.st_dev),
                int(st.st_ino),
                int(st.st_size),
                int(st.st_mtime_ns),
                int(st.st_ctime_ns),
            ),
        )

    def test_dssp_cache_invalidates_on_same_path_overwritten_content_even_same_size_and_mtime(self):
        pdb_path = Path(self.tmp.name) / "reused.pdb"
        content_v1 = b"ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 90.00           C\n"
        content_v2 = b"ATOM      1  CA  ALA A   1       9.000   8.000   7.000  1.00 90.00           C\n"
        self.assertEqual(len(content_v1), len(content_v2))
        pdb_path.write_bytes(content_v1)
        st_v1 = os.stat(pdb_path)

        calls = {"count": 0}

        def fake_run_dssp(_model, _pdb_file, _dssp_path):
            calls["count"] += 1
            return {"version": calls["count"], "bytes": pdb_path.read_bytes()}

        with patch.object(self.bpu, "_run_dssp", side_effect=fake_run_dssp):
            res1 = self.bpu.safe_dssp_calculation(object(), str(pdb_path), "dssp")
            res1_cached = self.bpu.safe_dssp_calculation(object(), str(pdb_path), "dssp")
            self.assertIs(res1_cached, res1)
            self.assertEqual(calls["count"], 1)

            # Overwrite same path with equal byte length AND identical mtime_ns -> sha256 MUST invalidate!
            pdb_path.write_bytes(content_v2)
            os.utime(pdb_path, ns=(st_v1.st_atime_ns, st_v1.st_mtime_ns))

            res2 = self.bpu.safe_dssp_calculation(object(), str(pdb_path), "dssp")
            self.assertEqual(calls["count"], 2)
            self.assertIsNot(res2, res1)
            self.assertEqual(res2["version"], 2)
            self.assertEqual(res2["bytes"], content_v2)

            # Subsequent call on unchanged v2 file hits cache
            res2_cached = self.bpu.safe_dssp_calculation(object(), str(pdb_path), "dssp")
            self.assertIs(res2_cached, res2)
            self.assertEqual(calls["count"], 2)

    def test_dssp_cache_preserves_failure_caching_on_immutable_file_and_recovers_on_overwrite(self):
        pdb_path = Path(self.tmp.name) / "flaky.pdb"
        pdb_path.write_bytes(b"CORRUPT_PDB_PAYLOAD\n")
        calls = {"count": 0}

        def fail_on_corrupt(_model, path, _dssp_path):
            calls["count"] += 1
            if b"CORRUPT" in Path(path).read_bytes():
                raise OSError("bad pdb")
            return {"ok": True}

        with patch.object(self.bpu, "_run_dssp", side_effect=fail_on_corrupt):
            self.assertIsNone(self.bpu.safe_dssp_calculation(object(), str(pdb_path), "dssp", max_retries=2))
            count_after_fail = calls["count"]
            self.assertGreater(count_after_fail, 0)
            # Same immutable file content must hit failure cache (zero extra invocations)
            self.assertIsNone(self.bpu.safe_dssp_calculation(object(), str(pdb_path), "dssp", max_retries=2))
            self.assertEqual(calls["count"], count_after_fail)

            # Overwriting the same path with valid content produces a new immutable key and succeeds
            pdb_path.write_bytes(b"ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 90.00           C\n")
            res = self.bpu.safe_dssp_calculation(object(), str(pdb_path), "dssp", max_retries=2)
            self.assertEqual(res, {"ok": True})
            self.assertEqual(calls["count"], count_after_fail + 1)


class TestChecksOutOfReach(unittest.TestCase):
    def test_higher_true_and_higher_false_bounds_with_exact_rounding_boundaries(self):
        # 2-model higher=True (Average_pLDDT >= 0.80, upper bound 1.0, 2-decimal rounding)
        f_hi = {"Average_pLDDT": {"threshold": 0.80, "higher": True}}
        self.assertEqual(contracts.checks_out_of_reach(f_hi, {1: {"pLDDT": 0.58}}, total_models=2), ["Average_pLDDT"])
        # (0.59 + 1.0) / 2 = 0.795 -> round(0.795, 2) == 0.80 -> MUST NOT short-circuit!
        self.assertEqual(contracts.checks_out_of_reach(f_hi, {1: {"pLDDT": 0.59}}, total_models=2), [])

        # 5-model higher=True (Average_pLDDT >= 0.80)
        obs_fail_5 = {1: {"pLDDT": 0.65}, 2: {"pLDDT": 0.66}, 3: {"pLDDT": 0.66}}  # (1.97 + 2.0)/5 = 0.794 -> 0.79
        obs_pass_5 = {1: {"pLDDT": 0.66}, 2: {"pLDDT": 0.66}, 3: {"pLDDT": 0.66}}  # (1.98 + 2.0)/5 = 0.796 -> 0.80
        self.assertEqual(contracts.checks_out_of_reach(f_hi, obs_fail_5, total_models=5), ["Average_pLDDT"])
        self.assertEqual(contracts.checks_out_of_reach(f_hi, obs_pass_5, total_models=5), [])

        # 2-model 4-decimal ipSAE (Average_ipSAE >= 0.60, upper bound 1.0)
        f_ipsae = {"Average_ipSAE": {"threshold": 0.60, "higher": True}}
        self.assertEqual(
            contracts.checks_out_of_reach(f_ipsae, {1: {"ipSAE": 0.1998}}, total_models=2),
            ["Average_ipSAE"],
        )
        # (0.1999 + 1.0)/2 = 0.59995 -> round(..., 4) == 0.6000 -> reachable!
        self.assertEqual(
            contracts.checks_out_of_reach(f_ipsae, {1: {"ipSAE": 0.1999}}, total_models=2),
            [],
        )

        # 2-model higher=False (Average_i_pAE <= 0.35, lower bound 0.0)
        f_lo = {"Average_i_pAE": {"threshold": 0.35, "higher": False}}
        self.assertEqual(contracts.checks_out_of_reach(f_lo, {1: {"i_pAE": 0.72}}, total_models=2), ["Average_i_pAE"])
        # (0.71 + 0.0)/2 = 0.355 -> round(0.355, 2) == 0.35 -> MUST NOT short-circuit!
        self.assertEqual(contracts.checks_out_of_reach(f_lo, {1: {"i_pAE": 0.71}}, total_models=2), [])

        # Unbounded-above pAE with higher=True must NEVER falsely short-circuit
        f_unbounded = {"Average_pAE": {"threshold": 0.80, "higher": True}}
        self.assertEqual(contracts.checks_out_of_reach(f_unbounded, {1: {"pAE": 0.0}}, total_models=2), [])

        # Prefixed Binder_RMSD (higher=False, lower bound 0.0)
        f_rmsd = {"Average_Binder_RMSD": {"threshold": 3.5, "higher": False}}
        self.assertEqual(
            contracts.checks_out_of_reach(f_rmsd, {1: {"RMSD": 7.02}}, total_models=2, metric_prefix="Binder_"),
            ["Average_Binder_RMSD"],
        )
        self.assertEqual(
            contracts.checks_out_of_reach(f_rmsd, {1: {"RMSD": 7.00}}, total_models=2, metric_prefix="Binder_"),
            [],
        )

    def test_disabled_under_save_all_no_filters_and_terminal_model(self):
        no_filters = json.loads((ROOT / "settings_filters/no_filters.json").read_text(encoding="utf-8"))
        default_filters = json.loads((ROOT / "settings_filters/default_filters.json").read_text(encoding="utf-8"))

        self.assertFalse(contracts.has_active_filters(no_filters))
        self.assertTrue(contracts.has_active_filters(default_filters))

        terrible = {1: {"pLDDT": 0.0, "pTM": 0.0, "i_pTM": 0.0, "pAE": 10.0, "i_pAE": 10.0}}
        # Disabled when no_filters.json is active
        self.assertEqual(contracts.checks_out_of_reach(no_filters, terrible, total_models=5), [])
        # Disabled when save_all=True
        self.assertEqual(contracts.checks_out_of_reach(default_filters, terrible, total_models=5, save_all=True), [])
        # Disabled when no models remain
        self.assertEqual(contracts.checks_out_of_reach(default_filters, terrible, total_models=1), [])
        # Active when filters enabled and models remain:
        # With total=2 and i_pTM=0.0, best possible average is (0.0+1.0)/2 = 0.50 == threshold (reachable!),
        # whereas pLDDT (0.50 < 0.80), pTM (0.50 < 0.55), and i_pAE (5.00 > 0.35) are out of reach.
        out = contracts.checks_out_of_reach(default_filters, terrible, total_models=2, save_all=False)
        self.assertEqual(set(out), {"Average_pLDDT", "Average_pTM", "Average_i_pAE"})
        # With 2 observed models of 0.0 out of 3, Average_i_pTM best possible is 1/3 = 0.33 < 0.50 -> out of reach!
        terrible_two = {1: terrible[1], 2: dict(terrible[1])}
        out_two = contracts.checks_out_of_reach(default_filters, terrible_two, total_models=3, save_all=False)
        self.assertEqual(set(out_two), {"Average_pLDDT", "Average_pTM", "Average_i_pTM", "Average_i_pAE"})

    def test_predict_binder_complex_and_alone_short_circuit_and_parity(self):
        import numpy as np
        from functions import colabdesign_utils, generic_utils

        no_filters = json.loads((ROOT / "settings_filters/no_filters.json").read_text(encoding="utf-8"))

        class _FakeModel:
            _target_len = 5
            _binder_len = 5

            def __init__(self, metrics_by_model):
                self.metrics_by_model = metrics_by_model
                self.predict_calls = []
                self.save_pdb_calls = []
                self.aux = {}

            def set_seq(self, _seq):
                pass

            def predict(self, seq=None, models=None, num_recycles=3, verbose=False):
                m_idx = models[0]
                self.predict_calls.append(m_idx)
                self.aux = {
                    "log": dict(self.metrics_by_model[m_idx]),
                    "pae": np.full((10, 10), 2.0, dtype=np.float32),
                }

            def save_pdb(self, path):
                self.save_pdb_calls.append(str(path))
                Path(path).write_text("ATOM\n", encoding="utf-8")

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)

            # 1) predict_binder_complex: Average_pLDDT=0.80 active, per-model 1_pLDDT=None -> Model 1=0.55 skips Model 2
            avg_only_filters = {
                "1_pLDDT": {"threshold": None, "higher": True},
                "2_pLDDT": {"threshold": None, "higher": True},
                "Average_pLDDT": {"threshold": 0.80, "higher": True},
            }
            metrics_bad = {
                0: {"plddt": 0.55, "ptm": 0.70, "i_ptm": 0.65, "pae": 0.15, "i_pae": 0.20},
                1: {"plddt": 0.99, "ptm": 0.90, "i_ptm": 0.90, "pae": 0.05, "i_pae": 0.05},
            }
            paths_sc = campaign_state.generate_directories(tmp_path / "complex_sc")
            failure_csv = tmp_path / "complex_sc" / "failure_csv.csv"
            campaign_state.locked_init_failure_csv(failure_csv, ROOT / "settings_filters/default_filters.json")

            # 0) Default OFF (no BINDCRAFT_EARLY_FILTER_PRUNE): preserves default CSV contract (runs ALL models!)
            paths_def = campaign_state.generate_directories(tmp_path / "complex_default_off")
            fm_def = _FakeModel(metrics_bad)
            relax_seen_def = []
            with patch.dict(
                os.environ,
                {"BINDCRAFT_EARLY_FILTER_PRUNE": "", "FREEBINDCRAFT_EARLY_FILTER_PRUNE": ""},
                clear=False,
            ), patch.object(colabdesign_utils, "pr_relax_batch", side_effect=lambda pairs, **k: relax_seen_def.append(pairs)):
                stats_def, passed_def, failures_def = colabdesign_utils.predict_binder_complex(
                    fm_def, "AAAAA", "C0_mpnn1", "t.pdb", "A", 5, "traj.pdb",
                    [0, 1], {"num_recycles_validation": 3}, avg_only_filters,
                    paths_def, str(failure_csv), use_pyrosetta=False, backend="tmol",
                )
            self.assertTrue(passed_def)
            self.assertEqual(failures_def, {})
            self.assertEqual(fm_def.predict_calls, [0, 1])
            self.assertEqual(len(relax_seen_def), 1)
            self.assertIn(2, stats_def)

            # 1) Opt-in BINDCRAFT_EARLY_FILTER_PRUNE=1: Average_pLDDT=0.80 active -> Model 1=0.55 skips Model 2
            fm_sc = _FakeModel(metrics_bad)
            with patch.dict(os.environ, {"BINDCRAFT_EARLY_FILTER_PRUNE": "1"}, clear=False), \
                 patch.object(colabdesign_utils, "pr_relax_batch", side_effect=AssertionError("must skip relax")):
                stats, passed, failures = colabdesign_utils.predict_binder_complex(
                    fm_sc, "AAAAA", "C1_mpnn1", "t.pdb", "A", 5, "traj.pdb",
                    [0, 1], {"num_recycles_validation": 3}, avg_only_filters,
                    paths_sc, str(failure_csv), use_pyrosetta=False, backend="tmol",
                )
            self.assertFalse(passed)
            self.assertEqual(fm_sc.predict_calls, [0])
            self.assertEqual(fm_sc.save_pdb_calls, [])
            self.assertEqual(failures, {"Average_pLDDT": 1})
            self.assertNotIn(2, stats)

            # Verify failure_csv mapped Average_pLDDT -> pLDDT column (no spurious Average_pLDDT column)
            header = campaign_state.locked_read_csv_header(failure_csv)
            self.assertIn("pLDDT", header)
            self.assertNotIn("Average_pLDDT", header)

            # 2) Same metrics with save_all=True MUST run all models even when BINDCRAFT_EARLY_FILTER_PRUNE=1
            paths_sa = campaign_state.generate_directories(tmp_path / "complex_sa")
            fm_sa = _FakeModel(metrics_bad)
            relax_seen_sa = []
            with patch.dict(os.environ, {"BINDCRAFT_EARLY_FILTER_PRUNE": "1"}, clear=False), \
                 patch.object(colabdesign_utils, "pr_relax_batch", side_effect=lambda pairs, **k: relax_seen_sa.append(pairs)), \
                 patch.object(colabdesign_utils, "update_failures", return_value=None):
                stats_sa, passed_sa, _ = colabdesign_utils.predict_binder_complex(
                    fm_sa, "AAAAA", "C2_mpnn1", "t.pdb", "A", 5, "traj.pdb",
                    [0, 1], {"num_recycles_validation": 3, "save_all": True}, avg_only_filters,
                    paths_sa, str(failure_csv), use_pyrosetta=False, backend="tmol",
                )
            self.assertTrue(passed_sa)
            self.assertEqual(fm_sa.predict_calls, [0, 1])
            self.assertEqual(len(relax_seen_sa), 1)
            self.assertEqual(len(relax_seen_sa[0]), 2)
            self.assertIn(2, stats_sa)

            # 3) Same metrics with no_filters.json MUST run all models even when BINDCRAFT_EARLY_FILTER_PRUNE=1
            paths_nf = campaign_state.generate_directories(tmp_path / "complex_nf")
            fm_nf = _FakeModel(metrics_bad)
            relax_seen_nf = []
            with patch.dict(os.environ, {"BINDCRAFT_EARLY_FILTER_PRUNE": "1"}, clear=False), \
                 patch.object(colabdesign_utils, "pr_relax_batch", side_effect=lambda pairs, **k: relax_seen_nf.append(pairs)):
                stats_nf, passed_nf, failures_nf = colabdesign_utils.predict_binder_complex(
                    fm_nf, "AAAAA", "C3_mpnn1", "t.pdb", "A", 5, "traj.pdb",
                    [0, 1], {"num_recycles_validation": 3}, no_filters,
                    paths_nf, str(failure_csv), use_pyrosetta=False, backend="tmol",
                )
            self.assertTrue(passed_nf)
            self.assertEqual(failures_nf, {})
            self.assertEqual(fm_nf.predict_calls, [0, 1])
            self.assertEqual(len(relax_seen_nf), 1)
            self.assertEqual(len(relax_seen_nf[0]), 2)

            # 4) predict_binder_alone: default OFF runs all 5 models; opt-in BINDCRAFT_EARLY_FILTER_PRUNE=1 stops at 2!
            mono_filters = {
                "Average_Binder_pLDDT": {"threshold": 0.80, "higher": True},
                "1_Binder_pLDDT": {"threshold": None, "higher": True},
                "2_Binder_pLDDT": {"threshold": None, "higher": True},
                "3_Binder_pLDDT": {"threshold": None, "higher": True},
                "4_Binder_pLDDT": {"threshold": None, "higher": True},
                "5_Binder_pLDDT": {"threshold": None, "higher": True},
            }
            mono_metrics = {
                0: {"plddt": 0.40, "ptm": 0.60, "pae": 0.20},
                1: {"plddt": 0.50, "ptm": 0.60, "pae": 0.20},
                2: {"plddt": 0.99, "ptm": 0.99, "pae": 0.01},
                3: {"plddt": 0.99, "ptm": 0.99, "pae": 0.01},
                4: {"plddt": 0.99, "ptm": 0.99, "pae": 0.01},
            }
            paths_mono_def = campaign_state.generate_directories(tmp_path / "mono_def")
            fm_mono_def = _FakeModel(mono_metrics)
            with patch.dict(
                os.environ,
                {"BINDCRAFT_EARLY_FILTER_PRUNE": "", "FREEBINDCRAFT_EARLY_FILTER_PRUNE": ""},
                clear=False,
            ), patch.object(colabdesign_utils, "align_pdbs", return_value=None):
                b_stats_def = colabdesign_utils.predict_binder_alone(
                    fm_mono_def, "AAAAA", "M0_mpnn1", 5, "traj.pdb", "B",
                    [0, 1, 2, 3, 4], {"num_recycles_validation": 3}, paths_mono_def,
                    use_pyrosetta=False, backend="tmol", filters=mono_filters,
                )
            self.assertEqual(fm_mono_def.predict_calls, [0, 1, 2, 3, 4])
            self.assertEqual(set(b_stats_def.keys()), {1, 2, 3, 4, 5})

            paths_mono = campaign_state.generate_directories(tmp_path / "mono_sc")
            fm_mono = _FakeModel(mono_metrics)
            with patch.dict(os.environ, {"BINDCRAFT_EARLY_FILTER_PRUNE": "1"}, clear=False), \
                 patch.object(colabdesign_utils, "align_pdbs", return_value=None):
                b_stats = colabdesign_utils.predict_binder_alone(
                    fm_mono, "AAAAA", "M1_mpnn1", 5, "traj.pdb", "B",
                    [0, 1, 2, 3, 4], {"num_recycles_validation": 3}, paths_mono,
                    use_pyrosetta=False, backend="tmol", filters=mono_filters,
                )
            self.assertEqual(fm_mono.predict_calls, [0, 1])
            self.assertEqual(set(b_stats.keys()), {1, 2})
            # Verify skipped models emit None and check_filters decision matches full 5-model evaluation
            b_avgs_sc = generic_utils.calculate_averages(b_stats)
            labels = ["Average_Binder_pLDDT", "1_Binder_pLDDT", "2_Binder_pLDDT", "3_Binder_pLDDT", "4_Binder_pLDDT", "5_Binder_pLDDT"]
            row_sc = [b_avgs_sc.get("pLDDT")] + [b_stats.get(m, {}).get("pLDDT", None) for m in range(1, 6)]
            self.assertEqual(row_sc[3:], [None, None, None])
            self.assertNotEqual(generic_utils.check_filters(row_sc, labels, mono_filters), True)

            # Full evaluation (save_all=True) gives the EXACT same rejection decision
            paths_mono_sa = campaign_state.generate_directories(tmp_path / "mono_sa")
            fm_mono_sa = _FakeModel(mono_metrics)
            with patch.dict(os.environ, {"BINDCRAFT_EARLY_FILTER_PRUNE": "1"}, clear=False), \
                 patch.object(colabdesign_utils, "align_pdbs", return_value=None):
                b_stats_full = colabdesign_utils.predict_binder_alone(
                    fm_mono_sa, "AAAAA", "M2_mpnn1", 5, "traj.pdb", "B",
                    [0, 1, 2, 3, 4], {"num_recycles_validation": 3, "save_all": True}, paths_mono_sa,
                    use_pyrosetta=False, backend="tmol", filters=mono_filters,
                )
            self.assertEqual(fm_mono_sa.predict_calls, [0, 1, 2, 3, 4])
            b_avgs_full = generic_utils.calculate_averages(b_stats_full)
            row_full = [b_avgs_full.get("pLDDT")] + [b_stats_full.get(m, {}).get("pLDDT", None) for m in range(1, 6)]
            self.assertNotEqual(generic_utils.check_filters(row_full, labels, mono_filters), True)

            # 5) Exhaustive boundary sweep proving 100% identical accept/reject decisions vs full evaluation
            sweep_filters = {
                "Average_pLDDT": {"threshold": 0.80, "higher": True},
                "Average_i_pAE": {"threshold": 0.35, "higher": False},
            }
            sweep_labels = ["Average_pLDDT", "Average_i_pAE"]
            for m1_plddt in (0.57, 0.58, 0.59, 0.60, 0.79, 0.80):
                for m2_plddt in (0.79, 0.80, 0.99, 1.00):
                    for m1_ipae in (0.69, 0.70, 0.71, 0.72, 0.73):
                        for m2_ipae in (0.00, 0.01, 0.35):
                            obs1 = {1: {"pLDDT": m1_plddt, "i_pAE": m1_ipae}}
                            obs_full = {
                                1: {"pLDDT": m1_plddt, "i_pAE": m1_ipae},
                                2: {"pLDDT": m2_plddt, "i_pAE": m2_ipae},
                            }
                            full_avgs = generic_utils.calculate_averages(obs_full)
                            full_accepted = (
                                generic_utils.check_filters(
                                    [full_avgs["pLDDT"], full_avgs["i_pAE"]], sweep_labels, sweep_filters
                                )
                                is True
                            )
                            oor = contracts.checks_out_of_reach(sweep_filters, obs1, total_models=2)
                            if oor:
                                # Whenever checks_out_of_reach triggers, full evaluation MUST NOT accept,
                                # AND partial-average check_filters MUST ALSO reject.
                                self.assertFalse(
                                    full_accepted,
                                    f"False reject for m1=({m1_plddt},{m1_ipae}), m2=({m2_plddt},{m2_ipae}), oor={oor}",
                                )
                                part_avgs = generic_utils.calculate_averages(obs1)
                                self.assertNotEqual(
                                    generic_utils.check_filters(
                                        [part_avgs["pLDDT"], part_avgs["i_pAE"]], sweep_labels, sweep_filters
                                    ),
                                    True,
                                )


_SAMPLE_PDB = (
    "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 88.50           N  \n"
    "ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 88.50           C  \n"
    "ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 88.50           C  \n"
    "ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00 88.50           O  \n"
    "ATOM      5  CB  ALA A   1       1.986  -0.760  -1.217  1.00 88.50           C  \n"
    "ATOM      6  N   ALA A   2       3.330   1.510   0.000  1.00 91.25           N  \n"
    "ATOM      7  CA  ALA A   2       4.000   2.800   0.000  1.00 91.25           C  \n"
    "ATOM      8  C   ALA A   2       5.510   2.650   0.000  1.00 91.25           C  \n"
    "ATOM      9  O   ALA A   2       6.050   1.540   0.000  1.00 91.25           O  \n"
    "ATOM     10  CB  ALA A   2       3.550   3.600   1.220  1.00 91.25           C  \n"
    "TER      11      ALA A   2\n"
    "ATOM     12  N   GLY B   1      10.000   0.000   0.000  1.00 77.00           N  \n"
    "ATOM     13  CA  GLY B   1      11.458   0.000   0.000  1.00 77.00           C  \n"
    "ATOM     14  C   GLY B   1      12.009   1.420   0.000  1.00 77.00           C  \n"
    "ATOM     15  O   GLY B   1      11.251   2.390   0.000  1.00 77.00           O  \n"
    "ATOM     16  N   GLY B   2      13.330   1.510   0.000  1.00 79.50           N  \n"
    "ATOM     17  CA  GLY B   2      14.000   2.800   0.000  1.00 79.50           C  \n"
    "ATOM     18  C   GLY B   2      15.510   2.650   0.000  1.00 79.50           C  \n"
    "ATOM     19  O   GLY B   2      16.050   1.540   0.000  1.00 79.50           O  \n"
    "TER      20      GLY B   2\n"
    "END\n"
)


def _write_mock_executable(path: Path, body: str) -> str:
    path.write_text(f"#!{sys.executable}\n{body}", encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return str(path)


def _write_mock_faspr(directory: Path, *, name: str = "mock_faspr.py", body: str | None = None) -> str:
    """Create an executable mock FASPR script and colocated ``dun2010bbdep.bin``."""
    (directory / "dun2010bbdep.bin").write_bytes(b"MOCK_DUN2010")
    script = body or """
import os, sys
assert os.path.isfile("dun2010bbdep.bin"), "cwd must contain dun2010bbdep.bin"
args = sys.argv[1:]
in_p = args[args.index("-i") + 1]
out_p = args[args.index("-o") + 1]
with open(in_p, "r", encoding="utf-8") as fi:
    text = fi.read()
for ln in text.splitlines():
    if ln.startswith("ATOM  ") and len(ln) >= 78 and ln[76:78].strip().upper() == "H":
        sys.stderr.write("unexpected hydrogen passed to FASPR\\n")
        sys.exit(9)
with open(out_p, "w", encoding="utf-8") as fo:
    fo.write(text)
"""
    return _write_mock_executable(directory / name, script)


class TestOmmCudaRelaxBackendAndContracts(unittest.TestCase):
    def setUp(self):
        self.relax_backends = bindcraft_stdlib.load_stdlib_module(
            "functions.relax_backends", "functions/relax_backends.py", repo_root=ROOT, reload=True
        )
        self._faspr_td = tempfile.TemporaryDirectory()
        self.addCleanup(self._faspr_td.cleanup)
        self.mock_faspr_bin = _write_mock_faspr(Path(self._faspr_td.name))
        self._faspr_env_patch = patch.dict(os.environ, {"FASPR_BIN": self.mock_faspr_bin}, clear=False)
        self._faspr_env_patch.start()
        self.addCleanup(self._faspr_env_patch.stop)
        self.addCleanup(self.relax_backends.shutdown_omm_relax_workers)

    def test_resolve_relax_and_trajectory_relax_backends_and_env_overrides(self):
        rb = self.relax_backends
        clean_env = {
            "BINDCRAFT_RELAX_BACKEND": "",
            "FREEBINDCRAFT_RELAX_BACKEND": "",
            "BINDCRAFT_TRAJECTORY_RELAX_BACKEND": "",
            "FREEBINDCRAFT_TRAJECTORY_RELAX_BACKEND": "",
        }
        with patch.dict(os.environ, clean_env, clear=False):
            self.assertEqual(rb.resolve_relax_backend(None), "backend")
            self.assertEqual(rb.resolve_relax_backend("auto"), "backend")
            self.assertEqual(rb.resolve_relax_backend("backend"), "backend")
            self.assertEqual(rb.resolve_relax_backend("legacy"), "backend")
            self.assertEqual(rb.resolve_relax_backend("omm-cuda"), "omm-cuda")

            # --backend openmm auto-selects omm-cuda on Linux, stays legacy on macOS,
            # while pyrosetta/tmol preserve native Rosetta force fields under auto.
            self.assertEqual(
                rb.resolve_relax_backend(None, scoring_backend="openmm", platform="linux"),
                "omm-cuda",
            )
            self.assertEqual(
                rb.resolve_relax_backend("auto", scoring_backend="openmm", platform="linux"),
                "omm-cuda",
            )
            self.assertEqual(
                rb.resolve_relax_backend("legacy", scoring_backend="openmm", platform="linux"),
                "backend",
            )
            self.assertEqual(
                rb.resolve_relax_backend(None, scoring_backend="openmm", platform="darwin"),
                "backend",
            )
            self.assertEqual(
                rb.resolve_relax_backend("auto", scoring_backend="tmol", platform="linux"),
                "backend",
            )
            self.assertEqual(
                rb.resolve_relax_backend("auto", scoring_backend="pyrosetta", platform="linux"),
                "backend",
            )

            self.assertEqual(rb.resolve_trajectory_relax_backend(None), "backend")
            self.assertEqual(
                rb.resolve_trajectory_relax_backend(None, scoring_backend="openmm", platform="linux"),
                "omm-cuda",
            )
            self.assertEqual(
                rb.resolve_trajectory_relax_backend("legacy", scoring_backend="openmm", platform="linux"),
                "backend",
            )
            self.assertEqual(rb.resolve_trajectory_relax_backend(None, relax_backend="omm-cuda"), "omm-cuda")
            self.assertEqual(rb.resolve_trajectory_relax_backend("backend", relax_backend="omm-cuda"), "backend")
            self.assertEqual(rb.resolve_trajectory_relax_backend("omm-cuda", relax_backend="backend"), "omm-cuda")

            # Runtime resolver: auto-preferred omm-cuda falls back cleanly if unavailable,
            # while explicit omm-cuda remains strict fail-fast.
            r_ok, t_ok, b_ok, n_ok = rb.resolve_runtime_relax_backends(
                None, None, scoring_backend="openmm", platform="linux",
                require_bin_fn=lambda: "/fake/omm-relax",
            )
            self.assertEqual((r_ok, t_ok, b_ok, n_ok), ("omm-cuda", "omm-cuda", "/fake/omm-relax", None))

            def _missing_bin():
                raise rb.OmmRelaxUnavailableError("nvcc not installed")

            r_fb, t_fb, b_fb, n_fb = rb.resolve_runtime_relax_backends(
                None, None, scoring_backend="openmm", platform="linux",
                require_bin_fn=_missing_bin,
            )
            self.assertEqual((r_fb, t_fb, b_fb), ("backend", "backend", None))
            self.assertIsNotNone(n_fb)
            self.assertIn("legacy Python OpenMM", n_fb)

            with self.assertRaises(rb.OmmRelaxUnavailableError):
                rb.resolve_runtime_relax_backends(
                    "omm-cuda", None, scoring_backend="openmm", platform="linux",
                    require_bin_fn=_missing_bin,
                )

            with self.assertRaises(ValueError):
                rb.resolve_relax_backend("bogus")
            with self.assertRaises(ValueError):
                rb.resolve_trajectory_relax_backend("auto")

        with patch.dict(
            os.environ,
            {
                "BINDCRAFT_RELAX_BACKEND": "omm-cuda",
                "BINDCRAFT_TRAJECTORY_RELAX_BACKEND": "backend",
            },
            clear=False,
        ):
            self.assertEqual(rb.resolve_relax_backend(None), "omm-cuda")
            self.assertEqual(rb.resolve_relax_backend("backend"), "backend")
            self.assertEqual(rb.resolve_trajectory_relax_backend(None), "backend")
            self.assertEqual(rb.resolve_trajectory_relax_backend("omm-cuda"), "omm-cuda")

    def test_dispatch_omm_cuda_persistent_daemon_single_and_batch(self):
        rb = self.relax_backends
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            mock_bin = _write_mock_executable(
                td_path / "mock_omm_relax_serve.py",
                """
import json, os, sys
if "--serve" in sys.argv:
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        req = json.loads(line)
        cmd = req.get("cmd")
        if cmd == "ping":
            print(json.dumps({"ok": True, "protocol": 1, "mode": "serve"}), flush=True)
        elif cmd == "shutdown":
            print(json.dumps({"ok": True, "shutdown": True}), flush=True)
            sys.exit(0)
        elif cmd == "relax":
            in_text = open(req["pdb"], "r", encoding="utf-8").read()
            # Ensure hydrogens were stripped before invoking omm-relax
            for ln in in_text.splitlines():
                if ln.startswith("ATOM  ") and len(ln) >= 78 and ln[76:78].strip() == "H":
                    print(json.dumps({"ok": False, "error": "unexpected hydrogen in input"}), flush=True)
                    break
            else:
                # Apply non-rigid internal coordinate shift & overwrite B-factors with 0.00 in mock output
                out_lines = []
                for ln in in_text.splitlines():
                    if ln.startswith("ATOM  ") and len(ln) >= 66:
                        an = ln[12:16].strip()
                        dx = 0.08 if an in ("O", "CB") else 0.02
                        x = float(ln[30:38]) + dx
                        y = float(ln[38:46]) - 0.03
                        z = float(ln[46:54]) + 0.02
                        ln = f"{ln[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{ln[54:60]}  0.00{ln[66:]}"
                    out_lines.append(ln)
                open(req["out"], "w", encoding="utf-8").write("\\n".join(out_lines) + "\\n")
                print(json.dumps({
                    "ok": True,
                    "initial_energy": 120.0,
                    "final_energy": -42.5,
                    "rmsd": 0.12,
                    "passes": 1,
                    "evaluations": 15,
                    "residues_with_violations": 0,
                    "excluded": 0,
                    "status": 0,
                    "seconds": 0.012,
                    "pid": os.getpid(),
                }), flush=True)
    sys.exit(0)
sys.stderr.write("unexpected non-serve call\\n")
sys.exit(2)
""",
            )
            # Include an H atom in input PDB to verify heavy-atom stripping before omm-relax
            pdb_with_h = _SAMPLE_PDB.replace(
                "TER      11      ALA A   2\n",
                "ATOM     99  H   ALA A   2       3.100   1.000   0.000  1.00 91.25           H  \n"
                "TER      11      ALA A   2\n",
            )
            in1 = td_path / "m1.pdb"
            in2 = td_path / "m2.pdb"
            out1 = td_path / "m1_rel.pdb"
            out2 = td_path / "m2_rel.pdb"
            in1.write_text(pdb_with_h, encoding="utf-8")
            in2.write_text(_SAMPLE_PDB, encoding="utf-8")

            env_patch = {
                "BINDCRAFT_OMM_RELAX_BIN": mock_bin,
                "BINDCRAFT_OMM_RELAX_PERSISTENT": "1",
                "BINDCRAFT_STARTING_PDB": "",
                "BINDCRAFT_TARGET_CHAINS": "",
            }
            with patch.dict(os.environ, env_patch, clear=False):
                self.assertEqual(rb.resolve_omm_relax_binary(), os.path.abspath(mock_bin))
                self.assertTrue(rb.is_omm_relax_available())

                meta1 = rb.dispatch_relax(
                    str(in1),
                    str(out1),
                    use_pyrosetta=False,
                    backend="tmol",
                    relax_backend="omm-cuda",
                    fallback_fn=lambda *a, **k: (_ for _ in ()).throw(AssertionError("must not call fallback")),
                )
                self.assertTrue(out1.is_file())
                self.assertEqual(meta1["mode"], "serve")
                self.assertIn("88.50", out1.read_text(encoding="utf-8"))
                self.assertIn("91.25", out1.read_text(encoding="utf-8"))

                batch_metas = rb.dispatch_relax_batch(
                    [(str(in1), str(out1)), (str(in2), str(out2))],
                    use_pyrosetta=False,
                    backend="tmol",
                    relax_backend="omm-cuda",
                    fallback_batch_fn=lambda *a, **k: (_ for _ in ()).throw(AssertionError("must not call fallback")),
                )
                self.assertEqual(len(batch_metas), 2)
                self.assertTrue(out2.is_file())
                # Persistent daemon MUST reuse the same worker PID across single + batch calls
                self.assertEqual(meta1["worker_pid"], batch_metas[0]["worker_pid"])
                self.assertEqual(batch_metas[0]["worker_pid"], batch_metas[1]["worker_pid"])

                rb.shutdown_omm_relax_workers()
                self.assertEqual(len(rb._OMM_WORKERS), 0)

    def test_dispatch_omm_cuda_oneshot_fallback_when_binary_lacks_serve(self):
        rb = self.relax_backends
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            mock_bin = _write_mock_executable(
                td_path / "mock_omm_relax_oneshot.py",
                """
import json, sys
in_p = out_p = None
for a in sys.argv[1:]:
    if a.startswith("--pdb="):
        in_p = a.split("=", 1)[1]
    elif a.startswith("--out="):
        out_p = a.split("=", 1)[1]
    elif a.startswith(("--max-outer=", "--max-iterations=", "--tolerance=", "--seed=")):
        pass
    else:
        sys.stderr.write(f"Error: omm-relax: unknown argument {a} (--help)\\n")
        sys.exit(1)
out_lines = []
for ln in open(in_p, "r", encoding="utf-8"):
    if ln.startswith("ATOM  ") and len(ln) >= 54:
        an = ln[12:16].strip()
        dx = 0.09 if an in ("O", "CB") else 0.02
        x = float(ln[30:38]) + dx
        y = float(ln[38:46]) + 0.02
        z = float(ln[46:54]) - 0.01
        ln = f"{ln[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{ln[54:]}"
    out_lines.append(ln)
open(out_p, "w", encoding="utf-8").writelines(out_lines)
print(json.dumps({"ok": True, "initial_energy": 50.0, "final_energy": -10.0, "rmsd": 0.05, "passes": 1, "evaluations": 8, "residues_with_violations": 0, "excluded": 0, "status": 0, "seconds": 0.02}))
""",
            )
            in_pdb = td_path / "in.pdb"
            out_pdb = td_path / "out.pdb"
            in_pdb.write_text(_SAMPLE_PDB, encoding="utf-8")

            with patch.dict(
                os.environ,
                {
                    "BINDCRAFT_OMM_RELAX_BIN": mock_bin,
                    "BINDCRAFT_OMM_RELAX_PERSISTENT": "1",
                    "BINDCRAFT_STARTING_PDB": "",
                    "BINDCRAFT_TARGET_CHAINS": "",
                },
                clear=False,
            ):
                meta = rb.dispatch_relax(
                    str(in_pdb),
                    str(out_pdb),
                    use_pyrosetta=False,
                    backend="tmol",
                    relax_backend="omm-cuda",
                    fallback_fn=lambda *a, **k: (_ for _ in ()).throw(AssertionError("must not call fallback")),
                )
                self.assertEqual(meta["mode"], "oneshot")
                self.assertTrue(out_pdb.is_file())

    def test_omm_cuda_strict_and_missing_binary_fail_fast_never_substitutes_tmol(self):
        rb = self.relax_backends
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            in_pdb = td_path / "in.pdb"
            out_pdb = td_path / "out.pdb"
            in_pdb.write_text(_SAMPLE_PDB, encoding="utf-8")

            fallback_calls = []
            def _forbidden_fallback(*a, **k):
                fallback_calls.append((a, k))
                return "SUBSTITUTED_TMOL"

            # 1) Missing binary under BINDCRAFT_STRICT_BACKEND=1
            with patch.dict(
                os.environ,
                {
                    "BINDCRAFT_OMM_RELAX_BIN": str(td_path / "does_not_exist"),
                    "BINDCRAFT_STRICT_BACKEND": "1",
                },
                clear=False,
            ):
                with self.assertRaises(rb.OmmRelaxUnavailableError) as ctx:
                    rb.dispatch_relax(
                        str(in_pdb), str(out_pdb), use_pyrosetta=False, backend="tmol",
                        relax_backend="omm-cuda", fallback_fn=_forbidden_fallback,
                    )
                self.assertIn("BINDCRAFT_STRICT_BACKEND=1", str(ctx.exception))
                with self.assertRaises(rb.OmmRelaxUnavailableError):
                    rb.dispatch_relax_batch(
                        [(str(in_pdb), str(out_pdb))], use_pyrosetta=False, backend="tmol",
                        relax_backend="omm-cuda", fallback_batch_fn=_forbidden_fallback,
                    )
                self.assertEqual(fallback_calls, [])

            # 2) Failing binary MUST raise RuntimeError and NEVER call fallback_fn
            failing_bin = _write_mock_executable(
                td_path / "mock_omm_fail.py",
                """
import json, sys
if "--serve" in sys.argv:
    for line in sys.stdin:
        req = json.loads(line)
        if req.get("cmd") == "ping":
            print(json.dumps({"ok": True, "protocol": 1, "mode": "serve"}), flush=True)
        elif req.get("cmd") == "relax":
            print(json.dumps({"ok": False, "error": "CUDA: out of memory", "cuda_error": True}), flush=True)
        elif req.get("cmd") == "shutdown":
            print(json.dumps({"ok": True, "shutdown": True}), flush=True)
            sys.exit(0)
    sys.exit(0)
sys.stderr.write("CUDA: out of memory\\n")
sys.exit(1)
""",
            )
            with patch.dict(
                os.environ,
                {
                    "BINDCRAFT_OMM_RELAX_BIN": failing_bin,
                    "BINDCRAFT_STRICT_BACKEND": "1",
                    "BINDCRAFT_STARTING_PDB": "",
                    "BINDCRAFT_TARGET_CHAINS": "",
                },
                clear=False,
            ):
                with self.assertRaises(RuntimeError) as err_ctx:
                    rb.dispatch_relax(
                        str(in_pdb), str(out_pdb), use_pyrosetta=False, backend="tmol",
                        relax_backend="omm-cuda", fallback_fn=_forbidden_fallback,
                    )
                self.assertIn("out of memory", str(err_ctx.exception))
                self.assertEqual(fallback_calls, [])

            # 3) Explicit relax_backend="backend" MUST stay on backend even if BINDCRAFT_RELAX_BACKEND=omm-cuda
            seen_backend = []
            with patch.dict(os.environ, {"BINDCRAFT_RELAX_BACKEND": "omm-cuda"}, clear=False):
                res = rb.dispatch_relax(
                    str(in_pdb),
                    str(out_pdb),
                    use_pyrosetta=False,
                    backend="tmol",
                    relax_backend="backend",
                    fallback_fn=lambda p_in, p_out, **kw: seen_backend.append((p_in, p_out, kw)) or "backend_ok",
                )
            self.assertEqual(res, "backend_ok")
            self.assertEqual(len(seen_backend), 1)

    def test_bindcraft_cli_parser_and_worker_command_forwarding(self):
        src = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
        tree = ast.parse(src, filename="bindcraft.py")

        # 1) Parse CLI slice exactly as lint_repo / test_trajectory_cli do
        start = src.index("parser = argparse.ArgumentParser")
        end = src.index("args = parser.parse_args()")
        parser_src = src[start:end]
        env = {"argparse": argparse}
        exec(compile(parser_src, "bindcraft_parser", "exec"), env)
        parser = env["parser"]

        parsed = parser.parse_args([
            "--backend", "tmol",
            "--relax-backend", "omm-cuda",
            "--trajectory-relax-backend", "backend",
        ])
        self.assertEqual(parsed.backend, "tmol")
        self.assertEqual(parsed.relax_backend, "omm-cuda")
        self.assertEqual(parsed.trajectory_relax_backend, "backend")

        parsed_default = parser.parse_args(["--backend", "openmm"])
        self.assertIsNone(parsed_default.relax_backend)
        self.assertIsNone(parsed_default.trajectory_relax_backend)

        with self.assertRaises(SystemExit):
            parser.parse_args(["--relax-backend", "invalid"])
        with self.assertRaises(SystemExit):
            parser.parse_args(["--trajectory-relax-backend", "auto"])

        # 2) Extract _build_worker_command via AST and verify forwarding
        fn_node = next(
            n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "_build_worker_command"
        )
        mod = ast.Module(body=[fn_node], type_ignores=[])
        ast.fix_missing_locations(mod)
        fn_env = {"sys": sys, "os": os, "__file__": str(ROOT / "bindcraft.py")}
        exec(compile(mod, "bindcraft_worker_cmd", "exec"), fn_env)
        build_cmd = fn_env["_build_worker_command"]

        cli_args = types.SimpleNamespace(
            rank_by="i_pTM",
            no_pyrosetta=False,
            backend="tmol",
            relax_backend="omm-cuda",
            trajectory_relax_backend="backend",
            max_attempts=None,
            seed=42,
            verbose=False,
            debug_pdbs=False,
            no_plots=False,
            no_animations=False,
            no_fast_kernels=False,
        )
        cmd = build_cmd(cli_args, "s.json", "f.json", "a.json")
        self.assertIn("--backend", cmd)
        self.assertEqual(cmd[cmd.index("--backend") + 1], "tmol")
        self.assertIn("--relax-backend", cmd)
        self.assertEqual(cmd[cmd.index("--relax-backend") + 1], "omm-cuda")
        self.assertIn("--trajectory-relax-backend", cmd)
        self.assertEqual(cmd[cmd.index("--trajectory-relax-backend") + 1], "backend")

        # Minimal namespace omitting optional relax_backend attributes must not raise AttributeError
        minimal_args = types.SimpleNamespace(
            rank_by="i_pTM",
            no_pyrosetta=True,
            backend=None,
            max_attempts=None,
            seed=None,
            verbose=False,
            debug_pdbs=False,
            no_plots=False,
            no_animations=False,
        )
        cmd_min = build_cmd(minimal_args, "s.json", "f.json", "a.json")
        self.assertNotIn("--relax-backend", cmd_min)
        self.assertNotIn("--trajectory-relax-backend", cmd_min)

    def test_valid_scoring_backends_ast_literal_and_score_interface_identity_untouched(self):
        pr_src = (ROOT / "functions" / "pyrosetta_utils.py").read_text(encoding="utf-8")
        pr_tree = ast.parse(pr_src, filename="functions/pyrosetta_utils.py")
        literal_val = None
        for node in pr_tree.body:
            if isinstance(node, ast.Assign):
                for target in node.targets:
                    if isinstance(target, ast.Name) and target.id == "VALID_SCORING_BACKENDS":
                        literal_val = ast.literal_eval(node.value)
        self.assertEqual(literal_val, ("pyrosetta", "openmm", "tmol"))

        from functions import pyrosetta_utils

        orig_score_interface = pyrosetta_utils.score_interface
        self.assertEqual(pyrosetta_utils.VALID_SCORING_BACKENDS, ("pyrosetta", "openmm", "tmol"))
        self.assertIs(pyrosetta_utils.score_interface, orig_score_interface)

        # Verify pr_relax_batch(..., relax_backend="backend") stays on backend even with env override
        seen_pr = []
        with patch.dict(os.environ, {"BINDCRAFT_RELAX_BACKEND": "omm-cuda"}, clear=False), \
             patch.object(pyrosetta_utils, "pr_relax", side_effect=lambda *a, **k: seen_pr.append((a, k))):
            pyrosetta_utils.pr_relax_batch(
                [("a.pdb", "b.pdb")], use_pyrosetta=False, backend="openmm", relax_backend="backend"
            )
        self.assertEqual(len(seen_pr), 1)
        self.assertEqual(seen_pr[0][1].get("relax_backend"), "backend")
        self.assertIs(pyrosetta_utils.score_interface, orig_score_interface)

    def test_vendored_omm_relax_sources_build_script_and_licenses(self):
        vendor_dir = ROOT / "third_party" / "omm_relax"
        required = [
            "LICENSE",
            "README.md",
            "build_omm_relax.sh",
            "relax_main.cu",
            "relax_lib.cu",
            "pipeline.h",
            "cleanup.h",
            "minimize.h",
            "violations.h",
            "lbfgs_gpu.cuh",
            "relax_gpu.cuh",
            "relax.h",
            "amber99sb.inc",
            "af2_violations.inc",
            "gen_amber99sb.py",
            "gen_af2_violations.py",
            "lbfgs/lbfgs.h",
            "lbfgs/lbfgs.cpp",
            "lbfgs/arithmetic_ansi.h",
        ]
        for rel in required:
            self.assertTrue((vendor_dir / rel).is_file(), f"Missing vendored file: {rel}")

        build_sh = vendor_dir / "build_omm_relax.sh"
        self.assertTrue(os.access(build_sh, os.X_OK), "build_omm_relax.sh must be executable")
        syntax = subprocess.run(["bash", "-n", str(build_sh)], capture_output=True, text=True, check=False)
        self.assertEqual(syntax.returncode, 0, syntax.stderr)
        help_res = subprocess.run(["bash", str(build_sh), "--help"], capture_output=True, text=True, check=False)
        self.assertEqual(help_res.returncode, 0, help_res.stderr)
        self.assertIn("--archs=", help_res.stdout)

        # Beerware + MIT attribution preserved in both vendored LICENSE and THIRD_PARTY_LICENSES.md
        licenses_md = (ROOT / "THIRD_PARTY_LICENSES.md").read_text(encoding="utf-8")
        self.assertIn("THE BEER-WARE LICENSE", licenses_md)
        self.assertIn("colabfold-cuda", licenses_md)
        self.assertIn("Sergey Ovchinnikov", licenses_md)
        self.assertIn("liblbfgs", licenses_md)
        self.assertIn("Naoaki Okazaki", licenses_md)


class TestOmmCudaAsyncOverlapAndTmolPrewarm(unittest.TestCase):
    """Iteration #2 tests: async tmol worker prewarm, async omm-cuda + tmol overlap, and fused finalize."""

    _BASE_SCORES = {
        "binder_score": -95.0,
        "surface_hydrophobicity": 0.24,
        "interface_sc": 0.71,
        "interface_packstat": None,
        "interface_dG": -31.0,
        "interface_dSASA": 1380.0,
        "interface_dG_SASA_ratio": -2.25,
        "interface_fraction": 19.5,
        "interface_hydrophobicity": 44.0,
        "interface_nres": 14,
        "interface_interface_hbonds": 5,
        "interface_hbond_percentage": 35.71,
        "interface_delta_unsat_hbonds": 1,
        "interface_delta_unsat_hbonds_percentage": 7.14,
    }

    def setUp(self):
        from functions import relax_backends, tmol_utils

        self.relax_backends = relax_backends
        self.tmol_utils = tmol_utils
        self._faspr_td = tempfile.TemporaryDirectory()
        self.addCleanup(self._faspr_td.cleanup)
        self.mock_faspr_bin = _write_mock_faspr(Path(self._faspr_td.name))
        self._faspr_env_patch = patch.dict(os.environ, {"FASPR_BIN": self.mock_faspr_bin}, clear=False)
        self._faspr_env_patch.start()
        self.addCleanup(self._faspr_env_patch.stop)
        self.addCleanup(relax_backends.shutdown_omm_relax_workers)
        self.addCleanup(tmol_utils.shutdown_tmol_worker)

    def test_tmol_prewarm_policy_single_spawn_and_fast_shutdown(self):
        tu = self.tmol_utils
        base_env = {
            k: v
            for k, v in os.environ.items()
            if k not in ("BINDCRAFT_TMOL_PREWARM", "BINDCRAFT_TMOL_PERSISTENT", "FREEBINDCRAFT_ASYNC_TMOL")
        }
        with patch.dict(os.environ, base_env, clear=True):
            with patch.object(tu, "_is_apple_silicon", return_value=False):
                self.assertTrue(tu.tmol_prewarm_enabled(workers_per_gpu=1, cuda_vram_gib=80.0, cuda_free_vram_gib=10.0))
                self.assertFalse(tu.tmol_prewarm_enabled(workers_per_gpu=2, cuda_vram_gib=80.0, cuda_free_vram_gib=10.0))
                self.assertFalse(tu.tmol_prewarm_enabled(workers_per_gpu=1, cuda_vram_gib=24.0, cuda_free_vram_gib=10.0))
                with patch.object(tu, "_probe_cuda_free_vram_gib", return_value=0.0) as spy_free:
                    self.assertFalse(tu.tmol_prewarm_enabled(workers_per_gpu=1, cuda_vram_gib=80.0))
                    self.assertEqual(spy_free.call_count, 1)
            with patch.dict(os.environ, {"BINDCRAFT_TMOL_PREWARM": "0"}):
                self.assertFalse(tu.tmol_prewarm_enabled(workers_per_gpu=1, cuda_vram_gib=140.0))
            with patch.dict(os.environ, {"BINDCRAFT_TMOL_PREWARM": "1", "BINDCRAFT_TMOL_PERSISTENT": "0"}):
                self.assertFalse(tu.tmol_prewarm_enabled(workers_per_gpu=1, cuda_vram_gib=140.0))

        # Mock tmol_worker serve script tracking spawn count & PID reuse across warmup -> score
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            spawn_log = td_path / "spawns.log"
            mock_worker = td_path / "mock_tmol_worker.py"
            mock_worker.write_text(
                f"""
import json, os, sys, time
with open({str(spawn_log)!r}, "a", encoding="utf-8") as sf:
    sf.write(f"{{os.getpid()}}\\n")
for line in sys.stdin:
    line = line.strip()
    if not line:
        continue
    req = json.loads(line)
    cmd = req.get("cmd")
    if cmd == "shutdown":
        print(json.dumps({{"ok": True, "result": {{"shutdown": True}}}}), flush=True)
        break
    if cmd == "warmup":
        if os.environ.get("MOCK_SLOW_WARMUP") == "1":
            time.sleep(8.0)
        else:
            time.sleep(0.05)
        print(json.dumps({{"ok": True, "result": {{"pid": os.getpid(), "device": "cpu", "warmup_seconds": 0.05, "status": "warm"}}}}), flush=True)
    elif cmd == "score":
        print(json.dumps({{"ok": True, "result": {{"pid": os.getpid(), "device": "cpu", "interface_dG": -25.0}}}}), flush=True)
    else:
        print(json.dumps({{"ok": True, "result": {{"pid": os.getpid()}}}}), flush=True)
""",
                encoding="utf-8",
            )

            # 1) Single-spawn idempotency: warmup launches worker once, subsequent score reuses exact PID
            with patch.dict(os.environ, {"BINDCRAFT_TMOL_PERSISTENT": "1", "BINDCRAFT_TMOL_PREWARM": "1"}, clear=False), \
                 patch.object(tu, "_tmol_worker_path", return_value=str(mock_worker)), \
                 patch.object(tu, "resolve_tmol_python", return_value=sys.executable):
                self.assertTrue(tu.start_tmol_worker_prewarm_async(device="cpu"))
                self.assertFalse(tu.start_tmol_worker_prewarm_async(device="cpu"))
                # Wait briefly for warmup to spawn before sending score
                deadline = time.monotonic() + 3.0
                while tu.get_tmol_worker_pid() is None and time.monotonic() < deadline:
                    time.sleep(0.01)
                warm_pid = tu.get_tmol_worker_pid()
                self.assertIsNotNone(warm_pid)
                score_res = tu._invoke_tmol_worker("score", {"input": "dummy.pdb", "device": "cpu"})
                self.assertEqual(score_res["pid"], warm_pid)
                self.assertEqual(tu.get_tmol_worker_pid(), warm_pid)
                tu.shutdown_tmol_worker()

            spawned_pids = [ln.strip() for ln in spawn_log.read_text(encoding="utf-8").splitlines() if ln.strip()]
            self.assertEqual(len(spawned_pids), 1, f"Expected exactly 1 worker spawn, got {spawned_pids}")

            # 2) Fast teardown: shutdown_tmol_worker() during an in-flight slow warmup must not hang
            with patch.dict(
                os.environ,
                {"BINDCRAFT_TMOL_PERSISTENT": "1", "BINDCRAFT_TMOL_PREWARM": "1", "MOCK_SLOW_WARMUP": "1"},
                clear=False,
            ), \
                 patch.object(tu, "_tmol_worker_path", return_value=str(mock_worker)), \
                 patch.object(tu, "resolve_tmol_python", return_value=sys.executable):
                self.assertTrue(tu.start_tmol_worker_prewarm_async(device="cpu"))
                deadline = time.monotonic() + 3.0
                while tu.get_tmol_worker_pid() is None and time.monotonic() < deadline:
                    time.sleep(0.01)
                self.assertIsNotNone(tu.get_tmol_worker_pid())
                t_stop = time.monotonic()
                tu.shutdown_tmol_worker()
                self.assertLess(time.monotonic() - t_stop, 2.5)

    def test_tmol_worker_real_warmup_and_pid_reuse(self):
        tu = self.tmol_utils
        if not tu.is_tmol_available():
            self.skipTest("tmol not installed in test Python")
        with patch.dict(os.environ, {"BINDCRAFT_TMOL_PERSISTENT": "1", "BINDCRAFT_TMOL_PREWARM": "1"}, clear=False):
            worker = tu._get_persistent_worker(tu.resolve_tmol_python())
            res = worker.warmup({"device": "cpu", "mps_offload": False}, timeout=60.0)
            self.assertEqual(res["status"], "warm")
            self.assertEqual(res["device"], "cpu")
            warm_pid = res["pid"]
            self.assertEqual(tu.get_tmol_worker_pid(), warm_pid)
            # Second warmup on an already-running worker is an immediate no-op with zero extra spawn
            res2 = worker.warmup({"device": "cpu", "mps_offload": False}, timeout=60.0)
            self.assertTrue(res2.get("skipped"))
            self.assertEqual(res2.get("pid"), warm_pid)
            # Subsequent ping reuses exact same PID
            ping_res = tu._invoke_tmol_worker("ping", {})
            self.assertEqual(ping_res["pid"], warm_pid)

    def test_fused_single_pass_align_restore_clean_parity(self):
        rb = self.relax_backends
        from Bio.PDB import PDBParser
        from functions import biopython_utils, generic_utils

        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            src = td_path / "src.pdb"
            src.write_text(_SAMPLE_PDB, encoding="utf-8")

            # Shift + rotate coordinates and zero B-factors + prepend a REMARK line
            mutated_lines = ["REMARK   1 SHOULD BE CLEANED\n"]
            for ln in _SAMPLE_PDB.splitlines(keepends=True):
                if ln.startswith("ATOM  "):
                    x = float(ln[30:38]) + 12.5
                    y = float(ln[38:46]) - 4.25
                    z = float(ln[46:54]) + 3.0
                    ln = f"{ln[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{ln[54:60]}  0.00{ln[66:]}"
                mutated_lines.append(ln)
            mutated_text = "".join(mutated_lines)

            legacy_out = td_path / "legacy.pdb"
            fused_out = td_path / "fused.pdb"
            legacy_out.write_text(mutated_text, encoding="utf-8")
            fused_out.write_text(mutated_text, encoding="utf-8")

            # Legacy 3-step pipeline (via tmol_utils B-factor helpers)
            from functions import tmol_utils as _tu_bf
            bf = _tu_bf._capture_residue_bfactors(str(src))
            biopython_utils.biopython_align_all_ca(str(src), str(legacy_out))
            _tu_bf._restore_residue_bfactors(str(legacy_out), bf)
            generic_utils.clean_pdb(str(legacy_out))

            # Fused single-pass pipeline
            bf2, ref_ca, ref_heavy = rb._capture_source_reference(str(src))
            rb._align_restore_and_clean_single_pass(
                str(fused_out), ref_ca, bf2, ref_heavy_atoms=ref_heavy
            )

            fused_text = fused_out.read_text(encoding="utf-8")
            self.assertNotIn("REMARK", fused_text)
            self.assertEqual(fused_text, legacy_out.read_text(encoding="utf-8"))

            st = PDBParser(QUIET=True).get_structure("chk", str(fused_out))
            self.assertAlmostEqual(st[0]["A"][1]["CA"].get_bfactor(), 88.50, places=2)
            self.assertAlmostEqual(st[0]["B"][2]["CA"].get_bfactor(), 79.50, places=2)

    def test_async_omm_cuda_relax_and_tmol_score_overlap_failure_and_abort(self):
        rb = self.relax_backends
        tu = self.tmol_utils
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            delay_file = td_path / "delay.txt"
            fail_flag = td_path / "fail.flag"
            delay_file.write_text("0.08", encoding="utf-8")
            mock_bin = _write_mock_executable(
                td_path / "mock_omm_async.py",
                f"""
import json, os, sys, time
DELAY_FILE = {str(delay_file)!r}
FAIL_FLAG = {str(fail_flag)!r}
if "--serve" in sys.argv:
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        req = json.loads(line)
        cmd = req.get("cmd")
        if cmd == "ping":
            print(json.dumps({{"ok": True, "protocol": 1, "mode": "serve"}}), flush=True)
        elif cmd == "shutdown":
            print(json.dumps({{"ok": True, "shutdown": True}}), flush=True)
            sys.exit(0)
        elif cmd == "relax":
            delay = float(open(DELAY_FILE, "r", encoding="utf-8").read().strip())
            if delay > 0:
                time.sleep(delay)
            if os.path.exists(FAIL_FLAG):
                print(json.dumps({{"ok": False, "error": "CUDA kernel error", "cuda_error": True}}), flush=True)
                continue
            out_lines = []
            for ln in open(req["pdb"], "r", encoding="utf-8"):
                if ln.startswith("ATOM  ") and len(ln) >= 54:
                    an = ln[12:16].strip()
                    dx = 0.08 if an in ("O", "CB") else 0.02
                    x = float(ln[30:38]) + dx
                    y = float(ln[38:46]) - 0.02
                    z = float(ln[46:54]) + 0.01
                    ln = f"{{ln[:30]}}{{x:8.3f}}{{y:8.3f}}{{z:8.3f}}{{ln[54:]}}"
                out_lines.append(ln)
            open(req["out"], "w", encoding="utf-8").writelines(out_lines)
            print(json.dumps({{"ok": True, "initial_energy": 100.0, "final_energy": -25.0, "rmsd": 0.06, "passes": 1, "status": 0, "seconds": delay, "pid": os.getpid()}}), flush=True)
    sys.exit(0)
sys.exit(2)
""",
            )
            in1, in2 = td_path / "m1.pdb", td_path / "m2.pdb"
            out1, out2 = td_path / "m1_rel.pdb", td_path / "m2_rel.pdb"
            in1.write_text(_SAMPLE_PDB, encoding="utf-8")
            in2.write_text(_SAMPLE_PDB, encoding="utf-8")

            score_calls = []

            def fake_score_batch(paths, **kwargs):
                score_calls.append(list(paths))
                return [(dict(self._BASE_SCORES), {"A": 2}, "B1,B2") for _ in paths]

            base_env = {
                "BINDCRAFT_OMM_RELAX_BIN": mock_bin,
                "BINDCRAFT_OMM_RELAX_PERSISTENT": "1",
                "BINDCRAFT_STARTING_PDB": "",
                "BINDCRAFT_TARGET_CHAINS": "",
            }
            # 1) Normal async omm-cuda relax + tmol batch score overlap
            with patch.dict(os.environ, base_env, clear=False), \
                 patch.object(tu, "tmol_score_interface_batch", side_effect=fake_score_batch):
                scope = tu.async_tmol_relax_scope(
                    enabled=True, score_after_relax={"binder_chain": "B"}
                )
                t0 = time.monotonic()
                with scope:
                    resp = rb.dispatch_relax_batch(
                        [(str(in1), str(out1)), (str(in2), str(out2))],
                        use_pyrosetta=False,
                        backend="tmol",
                        relax_backend="omm-cuda",
                        fallback_batch_fn=lambda *a, **k: (_ for _ in ()).throw(AssertionError("must not fall back to tmol")),
                    )
                dispatch_dt = time.monotonic() - t0
                self.assertEqual(resp, {"async_dispatched": True})
                self.assertIsNotNone(scope.job)
                self.assertLess(dispatch_dt, 0.12)
                self.assertFalse(scope.job.done)
                res = scope.job.result(timeout=5.0)
                scope.cleanup()
            self.assertTrue(out1.is_file() and out2.is_file())
            self.assertEqual(res["relax_backend"], "omm-cuda")
            self.assertEqual(len(score_calls), 1)
            self.assertIn(os.path.abspath(str(out1)), res["score_results"])
            self.assertIn(os.path.abspath(str(out2)), res["score_results"])

            # 2) Background omm-cuda failure on warm daemon propagates cleanly and never runs score or tmol fallback
            score_calls.clear()
            delay_file.write_text("0.01", encoding="utf-8")
            fail_flag.write_text("1", encoding="utf-8")
            out3, out4 = td_path / "m3_rel.pdb", td_path / "m4_rel.pdb"
            with patch.dict(
                os.environ,
                {**base_env, "BINDCRAFT_STRICT_BACKEND": "1"},
                clear=False,
            ), patch.object(tu, "tmol_score_interface_batch", side_effect=fake_score_batch):
                scope_err = tu.async_tmol_relax_scope(
                    enabled=True, score_after_relax={"binder_chain": "B"}
                )
                with scope_err:
                    rb.dispatch_relax_batch(
                        [(str(in1), str(out3)), (str(in2), str(out4))],
                        use_pyrosetta=False,
                        backend="tmol",
                        relax_backend="omm-cuda",
                        fallback_batch_fn=lambda *a, **k: (_ for _ in ()).throw(AssertionError("must not fall back to tmol")),
                    )
                with self.assertRaisesRegex(RuntimeError, "CUDA kernel error"):
                    scope_err.job.result(timeout=5.0)
                scope_err.cleanup()
            self.assertEqual(score_calls, [])

            # 3) KeyboardInterrupt inside scope aborts in-flight omm-relax daemon rapidly without hanging
            score_calls.clear()
            fail_flag.unlink()
            delay_file.write_text("8.0", encoding="utf-8")
            out5, out6 = td_path / "m5_rel.pdb", td_path / "m6_rel.pdb"
            with patch.dict(os.environ, base_env, clear=False), \
                 patch.object(tu, "tmol_score_interface_batch", side_effect=fake_score_batch):
                scope_int = tu.async_tmol_relax_scope(
                    enabled=True, score_after_relax={"binder_chain": "B"}
                )
                t_int = time.monotonic()
                with self.assertRaises(KeyboardInterrupt):
                    with scope_int:
                        rb.dispatch_relax_batch(
                            [(str(in1), str(out5)), (str(in2), str(out6))],
                            use_pyrosetta=False,
                            backend="tmol",
                            relax_backend="omm-cuda",
                        )
                        time.sleep(0.15)
                        raise KeyboardInterrupt("simulated SIGINT")
                elapsed_int = time.monotonic() - t_int
            self.assertLess(elapsed_int, 3.0)
            self.assertEqual(score_calls, [])

    def test_bindcraft_driver_async_omm_cuda_overlap_csv_parity_and_prewarm(self):
        """AST-sliced bindcraft.py driver overlaps omm-cuda relax + tmol score with monomer AF2 & prewarms tmol."""
        from functions import generic_utils, pyrosetta_utils, telemetry_utils

        rb = self.relax_backends
        tu = self.tmol_utils
        src_tree = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
        start = next(
            i for i, n in enumerate(src_tree.body)
            if isinstance(n, ast.Assign)
            and any(isinstance(t, ast.Name) and t.id == "script_start_time" for t in n.targets)
        )
        end = next(
            i for i, n in enumerate(src_tree.body)
            if isinstance(n, ast.Assign)
            and any(isinstance(t, ast.Name) and t.id == "elapsed_time" for t in n.targets)
        )
        driver_code = compile(
            ast.fix_missing_locations(ast.Module(body=src_tree.body[start:end], type_ignores=[])),
            str(ROOT / "bindcraft.py"),
            "exec",
        )

        def run_case(
            sub_dir: Path,
            *,
            async_enabled: bool,
            relax_backend_val: str = "omm-cuda",
            traj_relax_backend_val: str = "omm-cuda",
            relax_delay: float = 0.08,
            score_delay: float = 0.08,
            mono_delay: float = 0.16,
            wrap_score_interface: bool = False,
        ):
            paths = campaign_state.generate_directories(sub_dir)
            traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
            rec = {
                "mpnn": [],
                "accepted": [],
                "events": [],
                "prewarm_calls": 0,
                "batch_score_calls": 0,
                "single_score_calls": 0,
                "telemetry_records": [],
            }
            ev_lock = threading.Lock()

            def log_event(ev):
                with ev_lock:
                    rec["events"].append(ev)

            mock_bin = _write_mock_executable(
                sub_dir / "mock_omm_driver.py",
                """
import json, os, sys, time
if "--serve" in sys.argv:
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        req = json.loads(line)
        cmd = req.get("cmd")
        if cmd == "ping":
            print(json.dumps({"ok": True, "protocol": 1, "mode": "serve"}), flush=True)
        elif cmd == "shutdown":
            print(json.dumps({"ok": True, "shutdown": True}), flush=True)
            sys.exit(0)
        elif cmd == "relax":
            d = float(os.environ.get("MOCK_DRIVER_RELAX_DELAY", "0.08"))
            if d > 0:
                time.sleep(d)
            out_lines = []
            for ln in open(req["pdb"], "r", encoding="utf-8"):
                if ln.startswith("ATOM  ") and len(ln) >= 54:
                    an = ln[12:16].strip()
                    dx = 0.08 if an in ("O", "CB") else 0.02
                    x = float(ln[30:38]) + dx
                    y = float(ln[38:46]) - 0.02
                    z = float(ln[46:54]) + 0.01
                    ln = f"{ln[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{ln[54:]}"
                out_lines.append(ln)
            open(req["out"], "w", encoding="utf-8").writelines(out_lines)
            print(json.dumps({"ok": True, "initial_energy": 90.0, "final_energy": -30.0, "rmsd": 0.05, "passes": 1, "status": 0, "seconds": d, "pid": os.getpid()}), flush=True)
    sys.exit(0)
sys.exit(2)
""",
            )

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
                        (Path(dst) / name).write_text(Path(src).read_text(encoding="utf-8"), encoding="utf-8")

            class FakeRandom:
                def randint(self, *a, **k): return [1]
                def choice(self, values): return values[0]

            class FakeModel:
                def prep_inputs(self, **k): pass

            class FakeTelRecorder:
                enabled = True
                def emit(self, kind, **fields):
                    if kind == "trajectory":
                        rec["telemetry_records"].append(fields)

            def fake_prewarm():
                rec["prewarm_calls"] += 1
                log_event("tmol_prewarm")
                return True

            def fake_bh(*a, **k):
                log_event("binder_hallucination")
                return FakeTraj()

            orig_omm_batch = rb.omm_relax_batch

            def tracked_omm_batch(pairs, **kw):
                # Record start/end only when executing synchronously (inside bg thread or sync path)
                if rb._active_async_relax_scope() is None:
                    log_event("omm_relax_start")
                    out = orig_omm_batch(pairs, **kw)
                    log_event("omm_relax_end")
                    return out
                return orig_omm_batch(pairs, **kw)

            def fake_tmol_score_batch(pdb_files, **kw):
                rec["batch_score_calls"] += 1
                log_event("tmol_score_batch")
                if score_delay > 0:
                    time.sleep(score_delay)
                out = []
                for p in pdb_files:
                    m = 1 if "_model1" in os.path.basename(p) else 2
                    s = dict(self._BASE_SCORES)
                    s["interface_dG"] = -30.0 - m
                    out.append((s, {"A": m}, f"B{m}"))
                return out

            def canonical_score_interface(pdb_path, binder_chain="B", **kw):
                rec["single_score_calls"] += 1
                log_event("score_single")
                m = 1 if "_model1" in os.path.basename(pdb_path) else 2
                s = dict(self._BASE_SCORES)
                s["interface_dG"] = -30.0 - m
                return s, {"A": m}, f"B{m}"

            if wrap_score_interface:
                @functools.wraps(pyrosetta_utils.score_interface)
                def active_score_interface(pdb_path, binder_chain="B", **kw):
                    return canonical_score_interface(pdb_path, binder_chain=binder_chain, **kw)
            else:
                active_score_interface = canonical_score_interface

            def fake_predict_complex(model, seq, mpnn_name, *a, **k):
                pairs = []
                stats = {}
                for m in (1, 2):
                    p_in = Path(paths["MPNN"]) / f"{mpnn_name}_model{m}.pdb"
                    p_out = Path(paths["MPNN/Relaxed"]) / f"{mpnn_name}_model{m}.pdb"
                    p_in.write_text(_SAMPLE_PDB, encoding="utf-8")
                    pairs.append((str(p_in), str(p_out)))
                    stats[m] = {"pLDDT": 0.85 + 0.05 * m, "pTM": 0.72, "i_pTM": 0.66, "pAE": 0.18, "i_pAE": 0.22, "ipSAE": 0.70}
                t_rel = time.monotonic()
                rb.dispatch_relax_batch(
                    pairs,
                    use_pyrosetta=False,
                    backend=k.get("backend"),
                    relax_backend=k.get("relax_backend"),
                    fallback_batch_fn=lambda *fa, **fk: (_ for _ in ()).throw(AssertionError("unexpected fallback")),
                )
                tel = k.get("telemetry")
                if tel is not None:
                    tel.add_sub("mpnn_relax_s", time.monotonic() - t_rel)
                return stats, True, {}

            def fake_predict_alone(model, seq, mpnn_name, *a, **k):
                log_event("mono_start")
                t_m = time.monotonic()
                if mono_delay > 0:
                    time.sleep(mono_delay)
                for m in (1, 2):
                    (Path(paths["MPNN/Binder"]) / f"{mpnn_name}_model{m}.pdb").write_text(_SAMPLE_PDB, encoding="utf-8")
                tel = k.get("telemetry")
                if tel is not None:
                    tel.add_sub("af2_monomer_s", time.monotonic() - t_m)
                log_event("mono_end")
                return {1: {"pLDDT": 0.88, "pTM": 0.76, "pAE": 0.14}, 2: {"pLDDT": 0.89, "pTM": 0.77, "pAE": 0.13}}

            def _insert_data(csv_path, data_row, cols=None):
                if csv_path.endswith("mpnn.csv"):
                    rec["mpnn"].append(dict(zip(design_labels, data_row)))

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
                design_path=str(sub_dir), binder_name="UBQ", starting_pdb=str(ROOT / "example/ubiquitin_1ubq.pdb"),
                chains="A", target_hotspot_residues="A44", lengths=[65, 65], number_of_final_designs=1,
            )
            env = dict(
                time=time, os=os, gc=gc, warnings=warnings,
                np=types.SimpleNamespace(random=FakeRandom(), arange=lambda a, b: list(range(a, b))),
                shutil=FakeShutil(), copy_dict=copy.deepcopy,
                args=types.SimpleNamespace(rank_by="i_pTM", max_attempts=1),
                TrajectoryDesignRuntime=lambda *a, **k: None,
                target_settings=target, advanced_settings=advanced, filters={}, design_paths=paths,
                mpnn_csv=str(sub_dir / "mpnn.csv"), trajectory_csv=str(sub_dir / "trajectories.csv"),
                final_csv=str(sub_dir / "final.csv"), failure_csv=str(sub_dir / "failures.csv"),
                rejected_mpnn_full_stats_csv=str(sub_dir / "rejected.csv"),
                filter_column_names_for_rejected_log=[],
                trajectory_labels=traj_labels, design_labels=design_labels, final_labels=final_labels,
                settings_file="target", filters_file="filters", advanced_file="advanced",
                design_models=[0], prediction_models=[0, 1], multimer_validation=False,
                use_pyrosetta=False, scoring_backend="tmol",
                relax_backend=relax_backend_val,
                trajectory_relax_backend=traj_relax_backend_val,
                pyrosetta_utils=types.SimpleNamespace(score_interface=canonical_score_interface),
                async_tmol_relax_scope=tu.async_tmol_relax_scope,
                async_tmol_enabled=tu.async_tmol_enabled,
                start_tmol_worker_prewarm_async=fake_prewarm,
                tmol_score_interface_batch_subprocess=fake_tmol_score_batch,
                check_accepted_designs=lambda *a, **k: len(rec["accepted"]) >= 1,
                check_n_trajectories=lambda *a, **k: False,
                load_helicity=lambda s: 0, binder_hallucination=fake_bh,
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
                _telemetry=FakeTelRecorder(),
                _telemetry_mod=telemetry_utils,
            )

            env_patch = {
                "FREEBINDCRAFT_ASYNC_TMOL": "1" if async_enabled else "0",
                "BINDCRAFT_OMM_RELAX_BIN": mock_bin,
                "BINDCRAFT_OMM_RELAX_PERSISTENT": "1",
                "BINDCRAFT_STARTING_PDB": "",
                "BINDCRAFT_TARGET_CHAINS": "",
                "MOCK_DRIVER_RELAX_DELAY": str(relax_delay),
            }
            with patch.dict(os.environ, env_patch, clear=False), \
                 patch.object(rb, "omm_relax_batch", side_effect=tracked_omm_batch), \
                 patch.object(tu, "tmol_score_interface_batch", side_effect=fake_tmol_score_batch), \
                 contextlib.redirect_stdout(io.StringIO()):
                t0 = time.monotonic()
                exec(driver_code, env)
                rec["elapsed_s"] = time.monotonic() - t0
            rb.shutdown_omm_relax_workers()
            return rec

        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            rec_sync = run_case(root / "sync", async_enabled=False)
            rec_async = run_case(root / "async", async_enabled=True)
            rec_wrapped = run_case(
                root / "wrapped", async_enabled=True, relax_delay=0.02, score_delay=0.02, mono_delay=0.02,
                wrap_score_interface=True,
            )
            rec_no_prewarm = run_case(
                root / "no_prewarm", async_enabled=True, traj_relax_backend_val="backend",
                relax_delay=0.01, score_delay=0.01, mono_delay=0.01,
            )

            # 1) Prewarm runs once before binder_hallucination only when trajectory_relax_backend != backend
            self.assertEqual(rec_async["prewarm_calls"], 1)
            self.assertLess(
                rec_async["events"].index("tmol_prewarm"),
                rec_async["events"].index("binder_hallucination"),
            )
            self.assertEqual(rec_no_prewarm["prewarm_calls"], 0)

            # 2) Exact CSV parity between sync and async omm-cuda + tmol
            _time_cols = {"MPNN_Time", "DesignTime"}
            row_sync = {k: v for k, v in rec_sync["mpnn"][0].items() if k not in _time_cols}
            row_async = {k: v for k, v in rec_async["mpnn"][0].items() if k not in _time_cols}
            self.assertEqual(row_async, row_sync)
            self.assertEqual(rec_async["accepted"], rec_sync["accepted"])

            # 3) Real concurrency: mono_start occurs before omm_relax_end, and async is strictly faster
            self.assertLess(
                rec_async["events"].index("mono_start"),
                rec_async["events"].index("omm_relax_end"),
                f"Expected mono_start before omm_relax_end, got events={rec_async['events']}",
            )
            self.assertLess(rec_async["elapsed_s"], rec_sync["elapsed_s"] - 0.08)
            self.assertEqual(rec_async["batch_score_calls"], 1)

            # 4) Telemetry records background omm-cuda relax + tmol score without double-counting
            trec = rec_async["telemetry_records"][0]
            subs = trec["sub_stages"]
            bg = trec["async_work"]
            self.assertGreaterEqual(bg["tmol_relax_bg_s"], 0.14)
            self.assertGreaterEqual(bg["tmol_score_bg_s"], 0.06)
            self.assertLess(subs["mpnn_relax_s"], 0.05)
            self.assertLess(subs["mpnn_score_s"], 0.05)
            fg_sum = (
                subs["af2_complex_m1_s"] + subs["af2_complex_m2plus_s"] + subs["ipsae_val_s"]
                + subs["mpnn_relax_s"] + subs["val_prep_monomer_s"] + subs["af2_monomer_s"]
                + subs["monomer_align_rmsd_s"] + subs["mpnn_tmol_async_wait_s"]
                + subs["mpnn_score_s"] + subs["mpnn_csv_filter_io_s"]
            )
            self.assertLessEqual(fg_sum, trec["stages"]["mpnn_loop_total_s"] + 0.02)

            # 5) Wrapped score_interface still bypasses tmol batch scoring
            self.assertEqual(rec_wrapped["batch_score_calls"], 0)
            self.assertGreaterEqual(rec_wrapped["single_score_calls"], 3)  # 1 traj + 2 MPNN models


class TestGate2AuditRepairs(unittest.TestCase):
    """Regression suite covering every Gate 2 Audit P0/P1/P2 repair."""

    def setUp(self):
        from functions import biopython_utils, contracts, design_workers, relax_backends, tmol_utils

        self.rb = relax_backends
        self.tu = tmol_utils
        self.bp = biopython_utils
        self.contracts = contracts
        self.dw = design_workers
        self._faspr_td = tempfile.TemporaryDirectory()
        self.addCleanup(self._faspr_td.cleanup)
        self.mock_faspr_bin = _write_mock_faspr(Path(self._faspr_td.name))
        self._faspr_env_patch = patch.dict(os.environ, {"FASPR_BIN": self.mock_faspr_bin}, clear=False)
        self._faspr_env_patch.start()
        self.addCleanup(self._faspr_env_patch.stop)
        self.addCleanup(relax_backends.shutdown_omm_relax_workers)
        self.addCleanup(tmol_utils.shutdown_tmol_worker)
        self.addCleanup(biopython_utils.clear_dssp_cache)

    def test_p0_rejects_copythrough_zero_disp_atomless_bad_meta_and_preserves_dst(self):
        rb = self.rb
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            src = td_path / "in.pdb"
            dst = td_path / "out.pdb"
            src.write_text(_SAMPLE_PDB, encoding="utf-8")
            sentinel = "REMARK SENTINEL ORIGINAL DST MUST REMAIN UNTOUCHED\n"
            dst.write_text(sentinel, encoding="utf-8")

            # 1) max_outer <= 0 rejected immediately before spawning binary
            with self.assertRaises(ValueError):
                rb._resolve_omm_options(max_outer=0)
            with self.assertRaises(ValueError):
                rb._resolve_omm_options(max_iterations=-1)
            with self.assertRaises(ValueError):
                rb._resolve_omm_options(tolerance=float("nan"))

            # 2) Mock binary supporting targeted P0 failure modes
            mode_file = td_path / "mode.txt"
            mock_bin = _write_mock_executable(
                td_path / "mock_p0.py",
                f"""
import json, shutil, sys
MODE = open({str(mode_file)!r}, "r", encoding="utf-8").read().strip()

def emit(in_p, out_p, is_serve):
    if MODE == "copythrough":
        shutil.copyfile(in_p, out_p)
        meta = {{"initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.0, "passes": 1, "status": 0}}
    elif MODE == "zero_disp":
        text = "REMARK CHANGED HASH ONLY\\n" + open(in_p, "r", encoding="utf-8").read()
        open(out_p, "w", encoding="utf-8").write(text)
        meta = {{"initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.0, "passes": 1, "status": 0}}
    elif MODE == "rigid_shift":
        out_lines = []
        for ln in open(in_p, "r", encoding="utf-8"):
            if ln.startswith("ATOM  ") and len(ln) >= 54:
                x = float(ln[30:38]) + 0.25
                ln = f"{{ln[:30]}}{{x:8.3f}}{{ln[38:]}}"
            out_lines.append(ln)
        open(out_p, "w", encoding="utf-8").writelines(out_lines)
        meta = {{"initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.25, "passes": 1, "status": 0}}
    elif MODE == "end_only":
        open(out_p, "w", encoding="utf-8").write("END\\n")
        meta = {{"initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 1, "status": 0}}
    elif MODE == "ca_only":
        out_lines = []
        for ln in open(in_p, "r", encoding="utf-8"):
            if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA":
                x = float(ln[30:38]) + 0.08
                out_lines.append(f"{{ln[:30]}}{{x:8.3f}}{{ln[38:]}}")
            elif ln.startswith(("TER", "END")):
                out_lines.append(ln)
        open(out_p, "w", encoding="utf-8").writelines(out_lines)
        meta = {{"initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 1, "status": 0}}
    elif MODE == "altloc_nan":
        _write_nonrigid(in_p, out_p, add_altloc_nan=True)
        meta = {{"initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 1, "status": 0}}
    elif MODE == "missing_ok":
        _write_nonrigid(in_p, out_p)
        print(json.dumps({{"initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 1, "status": 0}}), flush=True)
        return
    elif MODE == "missing_status":
        _write_nonrigid(in_p, out_p)
        print(json.dumps({{"ok": True, "initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 1}}), flush=True)
        return
    elif MODE == "nan_energy":
        _write_nonrigid(in_p, out_p)
        print('{{"ok": true, "initial_energy": 10.0, "final_energy": NaN, "rmsd": 0.1, "passes": 1, "status": 0}}', flush=True)
        return
    elif MODE == "zero_passes":
        _write_nonrigid(in_p, out_p)
        meta = {{"initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 0, "status": 0}}
    elif MODE == "hard_lbfgs":
        _write_nonrigid(in_p, out_p)
        meta = {{"initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 1, "status": -1024}}
    elif MODE == "invalid_params_995":
        _write_nonrigid(in_p, out_p)
        meta = {{"initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 1, "status": -995}}
    elif MODE == "increase_grad_994":
        _write_nonrigid(in_p, out_p)
        meta = {{"initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 1, "status": -994}}
    elif MODE == "rounding_ok_1001":
        _write_nonrigid(in_p, out_p)
        meta = {{"initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 1, "status": -1001}}
    else:
        raise SystemExit(2)
    meta["ok"] = True
    print(json.dumps(meta), flush=True)

def _write_nonrigid(in_p, out_p, add_altloc_nan=False):
    out_lines = []
    for ln in open(in_p, "r", encoding="utf-8"):
        if ln.startswith("ATOM  ") and len(ln) >= 54:
            an = ln[12:16].strip()
            dx = 0.08 if an in ("O", "CB") else 0.02
            x = float(ln[30:38]) + dx
            ln_out = f"{{ln[:30]}}{{x:8.3f}}{{ln[38:]}}"
            if add_altloc_nan and an == "CB" and ln[21] == "A" and int(ln[22:26]) == 1:
                out_lines.append(f"{{ln_out[:16]}}A{{ln_out[17:54]}}  0.60{{ln_out[60:]}}")
                out_lines.append(f"{{ln_out[:16]}}B{{ln_out[17:30]}}     nan{{ln_out[38:54]}}  0.40{{ln_out[60:]}}")
                continue
            ln = ln_out
        out_lines.append(ln)
    open(out_p, "w", encoding="utf-8").writelines(out_lines)

if "--serve" in sys.argv:
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        req = json.loads(line)
        cmd = req.get("cmd")
        if cmd == "ping":
            print(json.dumps({{"ok": True, "protocol": 1}}), flush=True)
        elif cmd == "shutdown":
            print(json.dumps({{"ok": True}}), flush=True)
            sys.exit(0)
        elif cmd == "relax":
            emit(req["pdb"], req["out"], True)
    sys.exit(0)

args = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
emit(args["--pdb"], args["--out"], False)
""",
            )

            base_env = {
                "BINDCRAFT_OMM_RELAX_BIN": mock_bin,
                "BINDCRAFT_STARTING_PDB": "",
                "BINDCRAFT_TARGET_CHAINS": "",
            }
            cases = [
                ("end_only", True, "no standard amino acid CA atoms"),
                ("ca_only", False, "missing .* source heavy atom"),
                ("ca_only", True, "missing .* source heavy atom"),
                ("altloc_nan", False, "non-finite coordinate"),
                ("altloc_nan", True, "non-finite coordinate"),
                ("missing_ok", False, "missing/false 'ok'"),
                ("missing_ok", True, "without ok=true"),
                ("missing_status", False, "omitted required minimizer 'status'"),
                ("missing_status", True, "omitted required minimizer 'status'"),
                ("nan_energy", True, "non-finite final_energy"),
                ("zero_passes", True, "invalid pass count"),
                ("hard_lbfgs", True, "hard L-BFGS failure"),
                ("invalid_params_995", False, "hard L-BFGS failure"),
                ("invalid_params_995", True, "hard L-BFGS failure"),
                ("increase_grad_994", True, "hard L-BFGS failure"),
            ]
            for mode, persistent, pattern in cases:
                mode_file.write_text(mode, encoding="utf-8")
                with self.subTest(mode=mode, persistent=persistent):
                    with patch.dict(os.environ, base_env, clear=False):
                        with self.assertRaisesRegex(RuntimeError, pattern):
                            rb.omm_relax_single(
                                str(src), str(dst), binary_path=mock_bin, persistent=persistent
                            )
                    # Destination file must remain completely untouched before os.replace
                    self.assertEqual(dst.read_text(encoding="utf-8"), sentinel)
                rb.shutdown_omm_relax_workers()

            # Positive check: LBFGSERR_ROUNDING_ERROR (-1001) with genuine non-rigid motion MUST succeed on both transports
            for persistent in (False, True):
                mode_file.write_text("rounding_ok_1001", encoding="utf-8")
                dst_ok = td_path / f"ok_1001_{int(persistent)}.pdb"
                with patch.dict(os.environ, base_env, clear=False):
                    meta_ok = rb.omm_relax_single(
                        str(src), str(dst_ok), binary_path=mock_bin, persistent=persistent
                    )
                self.assertEqual(meta_ok["status"], -1001)
                self.assertTrue(dst_ok.is_file())
                rb.shutdown_omm_relax_workers()

        # Verify C++ source hardening invariants & exact lbfgs.h enum parity
        relax_main = (ROOT / "third_party/omm_relax/relax_main.cu").read_text(encoding="utf-8")
        pipeline_h = (ROOT / "third_party/omm_relax/pipeline.h").read_text(encoding="utf-8")
        lbfgs_cuh = (ROOT / "third_party/omm_relax/lbfgs_gpu.cuh").read_text(encoding="utf-8")
        cleanup_h = (ROOT / "third_party/omm_relax/cleanup.h").read_text(encoding="utf-8")
        self.assertNotIn("finiteOrZero", relax_main)
        self.assertIn("maxOuter <= 0", pipeline_h)
        self.assertIn("isHardLbfgsFailure", lbfgs_cuh)
        self.assertIn("isHardLbfgsFailure(hstatus)", cleanup_h)
        self.assertIn("isHardLbfgsFailure(oxtStatus)", cleanup_h)
        self.assertNotIn(-995, rb._ACCEPTABLE_LBFGS_STATUSES)
        self.assertNotIn(-994, rb._ACCEPTABLE_LBFGS_STATUSES)
        self.assertIn(-1001, rb._ACCEPTABLE_LBFGS_STATUSES)
        cxx = shutil.which("clang++") or shutil.which("g++")
        if cxx:
            with tempfile.TemporaryDirectory() as td_c:
                probe_bin = Path(td_c) / "lbfgs_enum_probe"
                probe_src = r"""
#include <cstdio>
#include "lbfgs/lbfgs.h"
int main() {
    printf("%d %d %d %d %d %d %d %d %d %d %d\n",
        LBFGS_SUCCESS, LBFGS_STOP, LBFGS_ALREADY_MINIMIZED,
        LBFGSERR_ROUNDING_ERROR, LBFGSERR_MINIMUMSTEP, LBFGSERR_MAXIMUMSTEP,
        LBFGSERR_MAXIMUMLINESEARCH, LBFGSERR_MAXIMUMITERATION, LBFGSERR_WIDTHTOOSMALL,
        LBFGSERR_INVALIDPARAMETERS, LBFGSERR_INCREASEGRADIENT);
    return 0;
}
"""
                comp = subprocess.run(
                    [cxx, "-x", "c++", "-std=c++17", f"-I{ROOT / 'third_party/omm_relax'}", "-", "-o", str(probe_bin)],
                    input=probe_src, text=True, capture_output=True, timeout=30,
                )
                self.assertEqual(comp.returncode, 0, msg=comp.stderr)
                run_p = subprocess.run([str(probe_bin)], text=True, capture_output=True, timeout=10)
                self.assertEqual(run_p.returncode, 0)
                vals = [int(v) for v in run_p.stdout.strip().split()]
                self.assertEqual(set(vals[:9]), set(rb._ACCEPTABLE_LBFGS_STATUSES))
                self.assertNotIn(vals[9], rb._ACCEPTABLE_LBFGS_STATUSES)
                self.assertNotIn(vals[10], rb._ACCEPTABLE_LBFGS_STATUSES)

    def test_p1_1_nterm_h_to_h1_canonicalization_single_and_batch_tmol_exact_retention(self):
        """N-term Amber99SB H,H2,H3 -> H1,H2,H3 retains exact minimized coords in tmol(no_optH=True)."""
        rb = self.rb
        tu = self.tu
        if not tu.is_tmol_available():
            self.skipTest("tmol not installed in test Python")

        import numpy as np
        from Bio.PDB import PDBParser

        ubq_lines = [
            ln for ln in (ROOT / "example/ubiquitin_1ubq.pdb").read_text(encoding="utf-8").splitlines(keepends=True)
            if ln.startswith("ATOM  ")
        ]
        ch_a = [ln for ln in ubq_lines if ln[21] == "A" and int(ln[22:26]) in (1, 2, 3)]
        ch_b = []
        for ln in ubq_lines:
            if ln[21] == "A" and int(ln[22:26]) in (19, 20, 21):
                new_rn = int(ln[22:26]) - 18
                ch_b.append(ln[:21] + "B" + f"{new_rn:4d}" + ln[26:])
        complex_pdb_text = "".join(ch_a + ["TER\n"] + ch_b + ["TER\nEND\n"])

        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            src = td_path / "complex_in.pdb"
            src.write_text(complex_pdb_text, encoding="utf-8")

            # Build a mock omm-relax emitting Amber99SB H, H2, H3 on A:1 (MET, non-ideal rotated dihedral),
            # H2, H3 on B:1 (PRO), and internal amide H on A:2 (GLN) and B:2 (SER).
            mock_bin = _write_mock_executable(
                td_path / "mock_omm_amber_h.py",
                """
import json, math, sys
import numpy as np
from Bio.PDB import PDBParser

def fmt(serial, name, resn, chain, resi, xyz, elem="H"):
    an = f" {name:<3s}" if len(name) < 4 else f"{name:<4s}"
    return f"ATOM  {serial:5d} {an} {resn:3s} {chain}{resi:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00 50.00          {elem:>2s}  \\n"

def relax_pdb(in_p, out_p):
    st = PDBParser(QUIET=True).get_structure("x", in_p)
    shift = np.array([0.06, -0.02, 0.03])
    nA = st[0]["A"][1]["N"].coord + shift
    caA = st[0]["A"][1]["CA"].coord + shift
    u = nA - caA; u = u / np.linalg.norm(u)
    v1 = np.cross(u, np.array([0.0, 0.0, 1.0])); v1 /= np.linalg.norm(v1)
    v2 = np.cross(u, v1)
    # Intentionally rotated dihedral so rebuilding H1 at ideal angle would deviate strongly
    angles = [0.42, 0.42 + 2.0 * math.pi / 3.0, 0.42 + 4.0 * math.pi / 3.0]
    h_a1 = [nA + 1.01 * (u / 3.0 + math.sqrt(8.0 / 9.0) * (math.cos(a) * v1 + math.sin(a) * v2)) for a in angles]

    nB = st[0]["B"][1]["N"].coord + shift
    caB = st[0]["B"][1]["CA"].coord + shift
    cdB = st[0]["B"][1]["CD"].coord + shift
    uB = (nB - caB) / np.linalg.norm(nB - caB) + (nB - cdB) / np.linalg.norm(nB - cdB)
    uB /= np.linalg.norm(uB)
    vB = np.cross(caB - nB, cdB - nB); vB /= np.linalg.norm(vB)
    h_b1 = [nB + 1.01 * (0.577 * uB + 0.816 * vB), nB + 1.01 * (0.577 * uB - 0.816 * vB)]

    def amide_h(ch, prev_r, cur_r):
        n = st[0][ch][cur_r]["N"].coord + shift
        ca = st[0][ch][cur_r]["CA"].coord + shift
        c = st[0][ch][prev_r]["C"].coord + shift
        u2 = (n - ca) / np.linalg.norm(n - ca) + (n - c) / np.linalg.norm(n - c)
        u2 /= np.linalg.norm(u2)
        return n + 1.01 * u2

    h_a2 = amide_h("A", 1, 2)
    h_b2 = amide_h("B", 1, 2)

    out = []
    ser = 1
    for ln in open(in_p, "r", encoding="utf-8"):
        if ln.startswith("ATOM  "):
            ch = ln[21]
            rn = int(ln[22:26])
            an = ln[12:16].strip()
            extra_x = 0.04 if an == "O" else 0.0
            x = float(ln[30:38]) + shift[0] + extra_x
            y = float(ln[38:46]) + shift[1]
            z = float(ln[46:54]) + shift[2]
            out.append(f"{ln[:6]}{ser:5d}{ln[11:30]}{x:8.3f}{y:8.3f}{z:8.3f}{ln[54:]}")
            ser += 1
            if ch == "A" and rn == 1 and an == "N":
                for nm, xyz in zip(("H", "H2", "H3"), h_a1):
                    out.append(fmt(ser, nm, "MET", "A", 1, xyz)); ser += 1
            elif ch == "A" and rn == 2 and an == "N":
                out.append(fmt(ser, "H", "GLN", "A", 2, h_a2)); ser += 1
            elif ch == "B" and rn == 1 and an == "N":
                for nm, xyz in zip(("H2", "H3"), h_b1):
                    out.append(fmt(ser, nm, "PRO", "B", 1, xyz)); ser += 1
            elif ch == "B" and rn == 2 and an == "N":
                out.append(fmt(ser, "H", "SER", "B", 2, h_b2)); ser += 1
        elif ln.startswith(("TER", "END")):
            out.append(ln)
    open(out_p, "w", encoding="utf-8").writelines(out)

if "--serve" in sys.argv:
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        req = json.loads(line)
        cmd = req.get("cmd")
        if cmd == "ping":
            print(json.dumps({"ok": True, "protocol": 1}), flush=True)
        elif cmd == "shutdown":
            print(json.dumps({"ok": True}), flush=True)
            sys.exit(0)
        elif cmd == "relax":
            relax_pdb(req["pdb"], req["out"])
            print(json.dumps({"ok": True, "initial_energy": 50.0, "final_energy": -40.0, "rmsd": 0.07, "passes": 1, "status": 0}), flush=True)
    sys.exit(0)
sys.exit(2)
""",
            )

            out_single = td_path / "single_relaxed.pdb"
            out_b1 = td_path / "batch1_relaxed.pdb"
            out_b2 = td_path / "batch2_relaxed.pdb"
            env_patch = {
                "BINDCRAFT_OMM_RELAX_BIN": mock_bin,
                "BINDCRAFT_OMM_RELAX_PERSISTENT": "1",
                "BINDCRAFT_STARTING_PDB": "",
                "BINDCRAFT_TARGET_CHAINS": "",
            }
            with patch.dict(os.environ, env_patch, clear=False):
                rb.omm_relax_single(str(src), str(out_single), binary_path=mock_bin)
                rb.omm_relax_batch(
                    [(str(src), str(out_b1)), (str(src), str(out_b2))],
                    binary_path=mock_bin,
                )

            # Verify atom names + real tmol loading (in subprocess so C++ stdout/stderr are captured cleanly)
            probe_code = """
import json, sys, numpy as np, torch, tmol
from Bio.PDB import PDBParser
pdb_path = sys.argv[1]
st = PDBParser(QUIET=True).get_structure("fin", pdb_path)
ps = tmol.pose_stack_from_file(pdb_path, device=torch.device("cpu"), no_optH=True)
bt_a1 = ps.packed_block_types.active_block_types[ps.block_type_ind[0, 0].item()]
bt_a2 = ps.packed_block_types.active_block_types[ps.block_type_ind[0, 1].item()]
bt_b1 = ps.packed_block_types.active_block_types[ps.block_type_ind[0, 3].item()]
bt_b2 = ps.packed_block_types.active_block_types[ps.block_type_ind[0, 4].item()]

def diff(bt, block_idx, ch, resi, atom_name):
    idx = bt.atom_to_idx[atom_name]
    c_tmol = ps.coords[0, ps.block_coord_offset[0, block_idx].item() + idx].numpy()
    c_pdb = st[0][ch][resi][atom_name].coord
    return float(np.linalg.norm(c_tmol - c_pdb))

res = {
    "a1_block": bt_a1.name,
    "b1_block": bt_b1.name,
    "a1_has_H": "H" in st[0]["A"][1],
    "a1_has_H1": "H1" in st[0]["A"][1],
    "b1_has_H": "H" in st[0]["B"][1],
    "b1_has_H1": "H1" in st[0]["B"][1],
    "diffs": {
        "A1_H1": diff(bt_a1, 0, "A", 1, "H1"),
        "A1_H2": diff(bt_a1, 0, "A", 1, "H2"),
        "A1_H3": diff(bt_a1, 0, "A", 1, "H3"),
        "A2_H": diff(bt_a2, 1, "A", 2, "H"),
        "B1_H2": diff(bt_b1, 3, "B", 1, "H2"),
        "B1_H3": diff(bt_b1, 3, "B", 1, "H3"),
        "B2_H": diff(bt_b2, 4, "B", 2, "H"),
    },
}
print("TMOL_PROBE_JSON:" + json.dumps(res))
"""
            for label, out_path in [("single", out_single), ("batch1", out_b1), ("batch2", out_b2)]:
                with self.subTest(label=label):
                    proc = subprocess.run(
                        [tu.resolve_tmol_python(), "-c", probe_code, str(out_path)],
                        capture_output=True,
                        text=True,
                        timeout=60,
                    )
                    combined = (proc.stdout or "") + "\n" + (proc.stderr or "")
                    self.assertEqual(proc.returncode, 0, msg=combined)
                    self.assertNotIn("failed to resolve a block type", combined.lower())
                    json_line = next(
                        ln.split("TMOL_PROBE_JSON:", 1)[1]
                        for ln in proc.stdout.splitlines()
                        if ln.startswith("TMOL_PROBE_JSON:")
                    )
                    data = json.loads(json_line)
                    self.assertEqual(data["a1_block"], "MET:nterm")
                    self.assertEqual(data["b1_block"], "PRO:nterm")
                    self.assertFalse(data["a1_has_H"])
                    self.assertTrue(data["a1_has_H1"])
                    self.assertFalse(data["b1_has_H"])
                    self.assertFalse(data["b1_has_H1"])
                    for k, d in data["diffs"].items():
                        self.assertLess(d, 1e-3, f"{label} {k} coordinate drift {d}")

        # Verify C++ writePdb compiles and canonicalizes N-term H -> H1 while preserving internal H and Proline H2/H3
        relax_h = (ROOT / "third_party/omm_relax/relax.h").read_text(encoding="utf-8")
        self.assertIn("renameNtermH", relax_h)
        cxx = shutil.which("clang++") or shutil.which("g++")
        if cxx:
            with tempfile.TemporaryDirectory() as td_r:
                probe_bin = Path(td_r) / "relax_writepdb_probe"
                probe_src = r"""
#include <cassert>
#include <string>
#include "relax.h"
int main() {
    using namespace omm_relax;
    Structure s;
    Residue nterm{"ALA", "A", "   1 ", {{"N","N",{0,0,0},1}, {"H","H",{0.1,0,0},1}, {"H2","H",{0,0.1,0},1}, {"H3","H",{0,0,0.1},1}}};
    Residue mid{"ALA", "A", "   2 ", {{"N","N",{0.3,0,0},1}, {"H","H",{0.4,0,0},1}}};
    Residue pro{"PRO", "B", "   1 ", {{"N","N",{1.0,0,0},1}, {"H2","H",{1.1,0,0},1}, {"H3","H",{1.0,0.1,0},1}}};
    s.chains.push_back({nterm, mid});
    s.chains.push_back({pro});
    std::string out = writePdb(s);
    assert(out.find(" H1  ALA A   1 ") != std::string::npos);
    assert(out.find(" H   ALA A   1 ") == std::string::npos);
    assert(out.find(" H2  ALA A   1 ") != std::string::npos);
    assert(out.find(" H3  ALA A   1 ") != std::string::npos);
    assert(out.find(" H   ALA A   2 ") != std::string::npos);
    assert(out.find(" H2  PRO B   1 ") != std::string::npos);
    assert(out.find(" H3  PRO B   1 ") != std::string::npos);
    assert(out.find(" H1  PRO B   1 ") == std::string::npos);
    return 0;
}
"""
                comp = subprocess.run(
                    [cxx, "-x", "c++", "-std=c++17", f"-I{ROOT / 'third_party/omm_relax'}", "-", "-o", str(probe_bin)],
                    input=probe_src, text=True, capture_output=True, timeout=30,
                )
                self.assertEqual(comp.returncode, 0, msg=comp.stderr)
                run_r = subprocess.run([str(probe_bin)], text=True, capture_output=True, timeout=10)
                self.assertEqual(run_r.returncode, 0, msg=run_r.stderr)

    def test_p1_2_abort_inter_pair_no_respawn_oneshot_reap_and_warmup_shutdown_race(self):
        rb = self.rb
        tu = self.tu
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            in1, in2, in3 = td_path / "m1.pdb", td_path / "m2.pdb", td_path / "m3.pdb"
            for p in (in1, in2, in3):
                p.write_text(_SAMPLE_PDB, encoding="utf-8")

            # A) Persistent batch: abort during pair 1 -> pairs 2 & 3 NEVER respawn daemon or publish files
            spawn_log = td_path / "serve_spawns.log"
            started_flag = td_path / "serve_started.flag"
            mock_serve = _write_mock_executable(
                td_path / "mock_abort_serve.py",
                f"""
import json, os, sys, time
with open({str(spawn_log)!r}, "a", encoding="utf-8") as sf:
    sf.write(f"{{os.getpid()}}\\n")
for line in sys.stdin:
    line = line.strip()
    if not line:
        continue
    req = json.loads(line)
    cmd = req.get("cmd")
    if cmd == "ping":
        print(json.dumps({{"ok": True, "protocol": 1}}), flush=True)
    elif cmd == "shutdown":
        print(json.dumps({{"ok": True}}), flush=True)
        sys.exit(0)
    elif cmd == "relax":
        with open({str(started_flag)!r}, "w", encoding="utf-8") as f:
            f.write(str(os.getpid()))
        time.sleep(8.0)
        print(json.dumps({{"ok": True, "initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 1, "status": 0}}), flush=True)
""",
            )
            out1, out2, out3 = td_path / "o1.pdb", td_path / "o2.pdb", td_path / "o3.pdb"
            env_serve = {
                "BINDCRAFT_OMM_RELAX_BIN": mock_serve,
                "BINDCRAFT_OMM_RELAX_PERSISTENT": "1",
                "BINDCRAFT_STARTING_PDB": "",
                "BINDCRAFT_TARGET_CHAINS": "",
            }
            with patch.dict(os.environ, env_serve, clear=False):
                scope = tu.async_tmol_relax_scope(enabled=True)
                with scope:
                    rb.omm_relax_batch(
                        [(str(in1), str(out1)), (str(in2), str(out2)), (str(in3), str(out3))],
                        binary_path=mock_serve,
                        persistent=True,
                    )
                deadline = time.monotonic() + 3.0
                while not started_flag.exists() and time.monotonic() < deadline:
                    time.sleep(0.01)
                self.assertTrue(started_flag.exists())
                t0 = time.monotonic()
                scope.cleanup(abort=True)
                self.assertLess(time.monotonic() - t0, 2.5)
            spawns = [ln.strip() for ln in spawn_log.read_text(encoding="utf-8").splitlines() if ln.strip()]
            self.assertEqual(len(spawns), 1, f"Daemon must not respawn after abort; spawns={spawns}")
            self.assertFalse(out1.exists())
            self.assertFalse(out2.exists())
            self.assertFalse(out3.exists())

            # B) One-shot Popen child: abort kills AND reaps active child before cleanup returns
            oneshot_pid_file = td_path / "oneshot_pid.txt"
            mock_oneshot = _write_mock_executable(
                td_path / "mock_abort_oneshot.py",
                f"""
import os, sys, time
with open({str(oneshot_pid_file)!r}, "w", encoding="utf-8") as f:
    f.write(str(os.getpid()))
time.sleep(10.0)
""",
            )
            out4, out5 = td_path / "o4.pdb", td_path / "o5.pdb"
            env_oneshot = {
                "BINDCRAFT_OMM_RELAX_BIN": mock_oneshot,
                "BINDCRAFT_OMM_RELAX_PERSISTENT": "0",
                "BINDCRAFT_STARTING_PDB": "",
                "BINDCRAFT_TARGET_CHAINS": "",
            }
            with patch.dict(os.environ, env_oneshot, clear=False):
                scope_os = tu.async_tmol_relax_scope(enabled=True)
                with scope_os:
                    rb.omm_relax_batch(
                        [(str(in1), str(out4)), (str(in2), str(out5))],
                        binary_path=mock_oneshot,
                        persistent=False,
                    )
                deadline = time.monotonic() + 3.0
                while not oneshot_pid_file.exists() and time.monotonic() < deadline:
                    time.sleep(0.01)
                self.assertTrue(oneshot_pid_file.exists())
                child_pid = int(oneshot_pid_file.read_text(encoding="utf-8").strip())
                t0 = time.monotonic()
                scope_os.cleanup(abort=True)
                self.assertLess(time.monotonic() - t0, 2.5)
                self.assertTrue(scope_os.job.done)
            # Reaped process must no longer exist (ESRCH)
            with self.assertRaises(ProcessLookupError):
                os.kill(child_pid, 0)
            self.assertEqual(rb._ACTIVE_ONESHOT_PROCS, {})
            self.assertFalse(out4.exists())
            self.assertFalse(out5.exists())

            # C) _PersistentTmolWorker.warmup() vs shutdown() race right before Popen
            mock_tmol = td_path / "mock_tmol_slow_warmup.py"
            mock_tmol.write_text(
                """
import json, sys, time
for line in sys.stdin:
    req = json.loads(line)
    if req.get("cmd") == "warmup":
        time.sleep(8.0)
        print(json.dumps({"ok": True, "result": {"status": "warm"}}), flush=True)
    elif req.get("cmd") == "shutdown":
        print(json.dumps({"ok": True, "result": {}}), flush=True)
        break
""",
                encoding="utf-8",
            )
            worker = tu._PersistentTmolWorker(sys.executable)
            orig_cleanup = worker._cleanup_process
            entered_ensure = threading.Event()
            release_ensure = threading.Event()

            def gated_cleanup(*a, **k):
                orig_cleanup(*a, **k)
                entered_ensure.set()
                release_ensure.wait(timeout=3.0)

            warmup_errors = []

            def run_warmup():
                try:
                    worker.warmup({"device": "cpu"}, timeout=15.0)
                except Exception as exc:
                    warmup_errors.append(exc)

            with patch.object(tu, "_tmol_worker_path", return_value=str(mock_tmol)), \
                 patch.object(worker, "_cleanup_process", side_effect=gated_cleanup):
                t_w = threading.Thread(target=run_warmup, daemon=True)
                t_w.start()
                self.assertTrue(entered_ensure.wait(timeout=2.0))
                t_sd_start = time.monotonic()
                t_sd = threading.Thread(target=worker.shutdown, daemon=True)
                t_sd.start()
                time.sleep(0.05)
                release_ensure.set()
                t_sd.join(timeout=2.5)
                t_w.join(timeout=2.5)
                self.assertFalse(t_sd.is_alive(), "shutdown() deadlocked or waited for warmup")
                self.assertFalse(t_w.is_alive(), "warmup() did not abort promptly")
                self.assertLess(time.monotonic() - t_sd_start, 2.5)
                self.assertIsNone(worker.pid)

    def test_p1_3_multichain_deconcat_failfast_residue_id_alignment_and_violations_h(self):
        rb = self.rb
        from Bio.PDB import PDBParser
        import numpy as np

        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            src = td_path / "src.pdb"
            src.write_text(_SAMPLE_PDB, encoding="utf-8")

            # 1) 1-residue segment fails fast (never silently passes broken topology) and cleans temp
            fake_tmp = td_path / "deconcat_tmp.pdb"
            fake_tmp.write_text(_SAMPLE_PDB, encoding="utf-8")
            with patch.object(
                self.bp, "prepare_deconcatenated_pdb", return_value=(str(fake_tmp), ["C", "D"], [1, 3])
            ):
                with self.assertRaisesRegex(RuntimeError, "1-residue segment"):
                    rb._prepare_deconcat_pdb(str(src))
            self.assertFalse(fake_tmp.exists())

            # 2) De-concatenation exception fails fast rather than silently swallowing
            with patch.object(
                self.bp, "prepare_deconcatenated_pdb", side_effect=RuntimeError("split mismatch")
            ):
                with self.assertRaisesRegex(RuntimeError, "de-concatenation failed"):
                    rb._prepare_deconcat_pdb(str(src))

            # 3) Residue-identity CA alignment rejects missing/extra/mismatched residues
            bf, ref_ca, ref_heavy = rb._capture_source_reference(str(src))

            dropped = td_path / "dropped.pdb"
            dropped_lines = [
                ln for ln in _SAMPLE_PDB.splitlines(keepends=True)
                if not (ln.startswith("ATOM  ") and ln[21] == "A" and int(ln[22:26]) == 2)
            ]
            dropped.write_text("".join(dropped_lines), encoding="utf-8")
            with self.assertRaisesRegex(RuntimeError, "residue mismatch"):
                rb._align_restore_and_clean_single_pass(
                    str(dropped), ref_ca, bf, ref_heavy_atoms=ref_heavy
                )

            wrong_id = td_path / "wrong_id.pdb"
            wrong_lines = []
            for ln in _SAMPLE_PDB.splitlines(keepends=True):
                if ln.startswith("ATOM  ") and ln[21] == "A" and int(ln[22:26]) == 2:
                    ln = ln[:22] + "  99" + ln[26:]
                wrong_lines.append(ln)
            wrong_id.write_text("".join(wrong_lines), encoding="utf-8")
            with self.assertRaisesRegex(RuntimeError, "residue mismatch"):
                rb._align_restore_and_clean_single_pass(
                    str(wrong_id), ref_ca, bf, ref_heavy_atoms=ref_heavy
                )

            # 4) Reordered chains (B before A) with genuine internal motion still superimpose accurately by (chain.id, residue.id)
            reordered = td_path / "reordered.pdb"
            ch_a_lines = [ln for ln in _SAMPLE_PDB.splitlines(keepends=True) if ln.startswith("ATOM  ") and ln[21] == "A"]
            ch_b_lines = [ln for ln in _SAMPLE_PDB.splitlines(keepends=True) if ln.startswith("ATOM  ") and ln[21] == "B"]
            shifted_reordered = []
            for ln in ch_b_lines + ["TER\n"] + ch_a_lines + ["TER\nEND\n"]:
                if ln.startswith("ATOM  "):
                    an = ln[12:16].strip()
                    dx = 10.08 if an in ("O", "CB") else 10.0
                    x = float(ln[30:38]) + dx
                    y = float(ln[38:46]) - 5.0
                    ln = f"{ln[:30]}{x:8.3f}{y:8.3f}{ln[46:]}"
                shifted_reordered.append(ln)
            reordered.write_text("".join(shifted_reordered), encoding="utf-8")
            rb._align_restore_and_clean_single_pass(
                str(reordered), ref_ca, bf, ref_heavy_atoms=ref_heavy
            )
            st_ref = PDBParser(QUIET=True).get_structure("r", str(src))
            st_aln = PDBParser(QUIET=True).get_structure("a", str(reordered))
            for ch in ("A", "B"):
                for r in (1, 2):
                    d = float(np.linalg.norm(st_ref[0][ch][r]["CA"].coord - st_aln[0][ch][r]["CA"].coord))
                    self.assertLess(d, 1e-2)

            # 5) Malformed configured starting PDB + 2 requested chains MUST raise (never silently return unsplit input)
            bad_start = td_path / "malformed_start.pdb"
            bad_start.write_text("NOT A VALID PDB FILE\n", encoding="utf-8")
            with patch.dict(
                os.environ,
                {"BINDCRAFT_STARTING_PDB": str(bad_start), "BINDCRAFT_TARGET_CHAINS": "A,B"},
                clear=False,
            ):
                with self.assertRaisesRegex(RuntimeError, "BINDCRAFT_STARTING_PDB"):
                    rb._prepare_deconcat_pdb(str(src))

            # 6) Configured lengths [2, 2] vs observed [2, 1] split MUST fail fast & remove temp file
            #    Build a 3-residue chain A PDB split into C (2 res) + D (1 res)
            good_start_2x2 = td_path / "start_2x2.pdb"
            good_start_2x2.write_text(_SAMPLE_PDB, encoding="utf-8")  # A has 2 res, B has 2 res -> lengths=[2, 2]
            three_res_concat = td_path / "three_res_concat.pdb"
            a_res = [ln for ln in _SAMPLE_PDB.splitlines(keepends=True) if ln.startswith("ATOM  ") and ln[21] == "A"]
            b_res1 = [
                ln[:21] + "A" + "   3" + ln[26:]
                for ln in _SAMPLE_PDB.splitlines(keepends=True)
                if ln.startswith("ATOM  ") and ln[21] == "B" and int(ln[22:26]) == 1
            ]
            b_binder = [ln for ln in _SAMPLE_PDB.splitlines(keepends=True) if ln.startswith("ATOM  ") and ln[21] == "B"]
            three_res_concat.write_text(
                "".join(a_res + b_res1 + ["TER\n"] + b_binder + ["TER\nEND\n"]), encoding="utf-8"
            )
            with patch.dict(
                os.environ,
                {"BINDCRAFT_STARTING_PDB": str(good_start_2x2), "BINDCRAFT_TARGET_CHAINS": "A,B"},
                clear=False,
            ):
                with self.assertRaisesRegex(RuntimeError, "observed 1-residue segment|count mismatch"):
                    rb._prepare_deconcat_pdb(str(three_res_concat))

        # 7) Compiled C++ host probe of violations.h: insertion codes (10 -> 10A) + cross-chain clashes (A:10 vs B:10 & A:10 vs B:11)
        viol_h = (ROOT / "third_party/omm_relax/violations.h").read_text(encoding="utf-8")
        self.assertIn("if (j >= N || i >= j) return;", viol_h)
        self.assertIn("const bool sameChain = (chainI == chainJ);", viol_h)
        self.assertIn("if (a.chainIdx != b.chainIdx || b.chainResIdx != a.chainResIdx + 1) continue;", viol_h)
        cxx = shutil.which("clang++") or shutil.which("g++")
        if cxx:
            with tempfile.TemporaryDirectory() as td_v:
                probe_bin = Path(td_v) / "violations_probe"
                ubq_path = str(ROOT / "example/ubiquitin_1ubq.pdb")
                probe_src = f"""
#include <cassert>
#include <fstream>
#include <string>
#include <vector>
#include "violations.h"
int main() {{
    using namespace omm_relax;
    std::ifstream ifs({json.dumps(ubq_path)});
    std::string line, pdb_ins, pdb_cross_same, pdb_cross_adj;
    std::vector<std::string> r10, r11, r12;
    while (std::getline(ifs, line)) {{
        if (line.rfind("ATOM  ", 0) != 0 || line[21] != 'A') continue;
        int rn = std::stoi(line.substr(22, 4));
        if (rn == 10) r10.push_back(line);
        else if (rn == 11) r11.push_back(line);
        else if (rn == 12) r12.push_back(line);
    }}
    for (auto l : r10) pdb_ins += l + "\\n";
    for (auto l : r11) {{ l.replace(22, 5, "  10A"); pdb_ins += l + "\\n"; }}
    for (auto l : r12) {{ l.replace(22, 5, "  11 "); pdb_ins += l + "\\n"; }}
    pdb_ins += "TER\\nEND\\n";
    Structure s_ins = readPdb(pdb_ins);
    ViolationReport v_ins = findViolations(s_ins);
    assert(v_ins.residues == 0);
    Structure s_bad = s_ins;
    for (auto& a : s_bad.chains[0][1].atoms) a.x[0] += 0.25;
    ViolationReport v_bad = findViolations(s_bad);
    assert(v_bad.perResidue[0] == 1 && v_bad.perResidue[1] == 1);
    for (auto l : r10) pdb_cross_same += l + "\\n";
    pdb_cross_same += "TER\\n";
    for (auto l : r10) {{ l[21] = 'B'; pdb_cross_same += l + "\\n"; }}
    pdb_cross_same += "TER\\nEND\\n";
    ViolationReport v_same = findViolations(readPdb(pdb_cross_same));
    assert(v_same.perResidue[0] == 1 && v_same.perResidue[1] == 1);
    for (auto l : r10) pdb_cross_adj += l + "\\n";
    pdb_cross_adj += "TER\\n";
    for (auto l : r11) {{ l[21] = 'B'; pdb_cross_adj += l + "\\n"; }}
    pdb_cross_adj += "TER\\nEND\\n";
    ViolationReport v_adj = findViolations(readPdb(pdb_cross_adj));
    assert(v_adj.perResidue[0] == 1 && v_adj.perResidue[1] == 1);
    return 0;
}}
"""
                comp = subprocess.run(
                    [
                        cxx, "-x", "c++", "-std=c++17", "-DOMM_RELAX_HOST_TEST", "-DOMM_RELAX_THROW_ON_FAIL",
                        f"-I{ROOT / 'third_party/omm_relax'}", "-", "-o", str(probe_bin),
                    ],
                    input=probe_src, text=True, capture_output=True, timeout=30,
                )
                self.assertEqual(comp.returncode, 0, msg=comp.stderr)
                run_v = subprocess.run([str(probe_bin)], text=True, capture_output=True, timeout=10)
                self.assertEqual(run_v.returncode, 0, msg=run_v.stderr)

    def test_p1_2_concurrent_oneshot_abort_isolation_and_paused_publish_synchronization(self):
        """Aborting Job A never kills Job B sharing the same binary; paused os.replace cannot publish after abort."""
        rb = self.rb
        tu = self.tu
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            in_a, in_b = td_path / "a.pdb", td_path / "b.pdb"
            out_a, out_b = td_path / "a_out.pdb", td_path / "b_out.pdb"
            in_a.write_text("REMARK JOB_A\n" + _SAMPLE_PDB, encoding="utf-8")
            in_b.write_text("REMARK JOB_B\n" + _SAMPLE_PDB, encoding="utf-8")

            pid_a_file = td_path / "pid_a.txt"
            pid_b_file = td_path / "pid_b.txt"
            release_b_flag = td_path / "release_b.flag"
            mock_shared = _write_mock_executable(
                td_path / "mock_shared_oneshot.py",
                f"""
import json, os, sys, time
args = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
in_p, out_p = args["--pdb"], args["--out"]
if "REMARK JOB_A" in open(in_p, "r", encoding="utf-8").read():
    open({str(pid_a_file)!r}, "w", encoding="utf-8").write(str(os.getpid()))
    time.sleep(10.0)
else:
    open({str(pid_b_file)!r}, "w", encoding="utf-8").write(str(os.getpid()))
    deadline = time.monotonic() + 8.0
    while not os.path.exists({str(release_b_flag)!r}) and time.monotonic() < deadline:
        time.sleep(0.02)
out_lines = []
for ln in open(in_p, "r", encoding="utf-8"):
    if ln.startswith("ATOM  ") and len(ln) >= 54:
        an = ln[12:16].strip()
        dx = 0.08 if an in ("O", "CB") else 0.02
        x = float(ln[30:38]) + dx
        ln = f"{{ln[:30]}}{{x:8.3f}}{{ln[38:]}}"
    out_lines.append(ln)
open(out_p, "w", encoding="utf-8").writelines(out_lines)
print(json.dumps({{"ok": True, "initial_energy": 20.0, "final_energy": -10.0, "rmsd": 0.06, "passes": 1, "status": 0}}), flush=True)
""",
            )
            env_os = {
                "BINDCRAFT_OMM_RELAX_BIN": mock_shared,
                "BINDCRAFT_OMM_RELAX_PERSISTENT": "0",
                "BINDCRAFT_STARTING_PDB": "",
                "BINDCRAFT_TARGET_CHAINS": "",
            }
            # 1) Concurrent two-job one-shot abort isolation
            with patch.dict(os.environ, env_os, clear=False):
                scope_a = tu.async_tmol_relax_scope(enabled=True)
                scope_b = tu.async_tmol_relax_scope(enabled=True)
                with scope_a:
                    rb.omm_relax_single(str(in_a), str(out_a), binary_path=mock_shared, persistent=False)
                with scope_b:
                    rb.omm_relax_single(str(in_b), str(out_b), binary_path=mock_shared, persistent=False)

                deadline = time.monotonic() + 3.0
                while (not pid_a_file.exists() or not pid_b_file.exists()) and time.monotonic() < deadline:
                    time.sleep(0.01)
                self.assertTrue(pid_a_file.exists() and pid_b_file.exists())
                pid_a = int(pid_a_file.read_text(encoding="utf-8").strip())
                pid_b = int(pid_b_file.read_text(encoding="utf-8").strip())

                # Abort Job A ONLY -> Job A child killed & reaped, Job B child stays alive & finishes cleanly!
                scope_a.cleanup(abort=True)
                self.assertTrue(scope_a.job.done)
                with self.assertRaises(ProcessLookupError):
                    os.kill(pid_a, 0)
                os.kill(pid_b, 0)  # Job B child MUST still be alive!

                release_b_flag.write_text("go", encoding="utf-8")
                res_b = scope_b.job.result(timeout=5.0)
                scope_b.cleanup()
                self.assertEqual(res_b["relax_backend"], "omm-cuda")
                self.assertTrue(out_b.is_file())
                self.assertFalse(out_a.exists())

            # 2) Publication paused at os.replace vs cleanup(abort=True):
            #    _joined MUST stay False while done=False, and releasing os.replace MUST NOT overwrite dst!
            out_p = td_path / "paused_dst.pdb"
            sentinel = "REMARK SENTINEL PAUSED PUBLISH MUST NOT OVERWRITE\n"
            out_p.write_text(sentinel, encoding="utf-8")
            entered_replace = threading.Event()
            release_replace = threading.Event()
            orig_replace = os.replace

            def paused_replace(src_p, dst_p):
                if os.path.abspath(dst_p) == os.path.abspath(str(out_p)):
                    entered_replace.set()
                    release_replace.wait(timeout=5.0)
                return orig_replace(src_p, dst_p)

            release_b_flag.write_text("go", encoding="utf-8")
            with patch.dict(os.environ, env_os, clear=False), \
                 patch.object(rb.os, "replace", side_effect=paused_replace):
                scope_p = tu.async_tmol_relax_scope(enabled=True)
                with scope_p:
                    rb.omm_relax_single(str(in_b), str(out_p), binary_path=mock_shared, persistent=False)
                self.assertTrue(entered_replace.wait(timeout=3.0))
                # Short timeout while paused inside os.replace: _joined MUST remain False when done is False!
                scope_p.cleanup(abort=True, timeout=0.1)
                self.assertFalse(scope_p.job.done)
                self.assertFalse(scope_p.job._joined)
                # Release paused write: staged work_out was revoked on abort, so sentinel dst MUST remain untouched!
                release_replace.set()
                scope_p.job.close(abort=True, timeout=2.0)
                self.assertTrue(scope_p.job.done)
                self.assertTrue(scope_p.job._joined)
            self.assertEqual(out_p.read_text(encoding="utf-8"), sentinel)

            # 3) Paused publication with injected EACCES on staged unlink:
            #    3a) Single transient EACCES: registration kept -> retried in close(abort=True) -> revoked & sentinel preserved!
            out_e1 = td_path / "paused_eacces_once.pdb"
            out_e1.write_text(sentinel, encoding="utf-8")
            entered_e1 = threading.Event()
            release_e1 = threading.Event()
            remove_calls_e1 = []
            orig_remove = os.remove

            def paused_replace_e1(src_p, dst_p):
                if os.path.abspath(dst_p) == os.path.abspath(str(out_e1)):
                    entered_e1.set()
                    release_e1.wait(timeout=5.0)
                return orig_replace(src_p, dst_p)

            def flaky_remove_once(path):
                if ".omm_relax_" in os.path.basename(str(path)):
                    remove_calls_e1.append(str(path))
                    if len(remove_calls_e1) == 1:
                        raise PermissionError(13, "Permission denied", str(path))
                return orig_remove(path)

            with patch.dict(os.environ, env_os, clear=False), \
                 patch.object(rb.os, "replace", side_effect=paused_replace_e1), \
                 patch.object(rb.os, "remove", side_effect=flaky_remove_once):
                scope_e1 = tu.async_tmol_relax_scope(enabled=True)
                with scope_e1:
                    rb.omm_relax_single(str(in_b), str(out_e1), binary_path=mock_shared, persistent=False)
                self.assertTrue(entered_e1.wait(timeout=3.0))
                scope_e1.cleanup(abort=True, timeout=0.1)
                self.assertGreaterEqual(len(remove_calls_e1), 2, "Failed revocation must keep registration and retry")
                release_e1.set()
                scope_e1.job.close(abort=True, timeout=2.0)
            self.assertEqual(out_e1.read_text(encoding="utf-8"), sentinel)

            #    3b) Persistent EACCES while paused inside os.replace MUST surface incomplete abort error!
            out_e2 = td_path / "paused_eacces_perm.pdb"
            out_e2.write_text(sentinel, encoding="utf-8")
            entered_e2 = threading.Event()
            release_e2 = threading.Event()

            def paused_replace_e2(src_p, dst_p):
                if os.path.abspath(dst_p) == os.path.abspath(str(out_e2)):
                    entered_e2.set()
                    release_e2.wait(timeout=5.0)
                return orig_replace(src_p, dst_p)

            def always_eacces_remove(path):
                if ".omm_relax_" in os.path.basename(str(path)):
                    raise PermissionError(13, "Permission denied", str(path))
                return orig_remove(path)

            with patch.dict(os.environ, env_os, clear=False), \
                 patch.object(rb.os, "replace", side_effect=paused_replace_e2), \
                 patch.object(rb.os, "remove", side_effect=always_eacces_remove):
                scope_e2 = tu.async_tmol_relax_scope(enabled=True)
                with scope_e2:
                    rb.omm_relax_single(str(in_b), str(out_e2), binary_path=mock_shared, persistent=False)
                self.assertTrue(entered_e2.wait(timeout=3.0))
                with self.assertRaisesRegex(RuntimeError, "abort incomplete"):
                    scope_e2.cleanup(abort=True, timeout=0.1)
                self.assertFalse(scope_e2.job._joined)
                self.assertFalse(scope_e2.job.done)
                release_e2.set()
                # Let thread exit cleanly for test teardown
                scope_e2.job._future.result(timeout=3.0)

            #    3c) Real OS EACCES via chmod 0o000 on staging directory (os.path.exists would have
            #        swallowed EACCES and dropped registration; direct os.remove MUST retain registration
            #        and surface RuntimeError!)
            if hasattr(os, "geteuid") and os.geteuid() != 0:
                locked_dir = td_path / "locked_stage_dir"
                locked_dir.mkdir()
                out_locked = locked_dir / "locked_dst.pdb"
                out_locked.write_text(sentinel, encoding="utf-8")
                entered_lk = threading.Event()
                release_lk = threading.Event()

                def paused_replace_lk(src_p, dst_p):
                    if os.path.abspath(dst_p) == os.path.abspath(str(out_locked)):
                        entered_lk.set()
                        release_lk.wait(timeout=5.0)
                    return orig_replace(src_p, dst_p)

                with patch.dict(os.environ, env_os, clear=False), \
                     patch.object(rb.os, "replace", side_effect=paused_replace_lk):
                    scope_lk = tu.async_tmol_relax_scope(enabled=True)
                    with scope_lk:
                        rb.omm_relax_single(str(in_b), str(out_locked), binary_path=mock_shared, persistent=False)
                    self.assertTrue(entered_lk.wait(timeout=3.0))
                    try:
                        os.chmod(locked_dir, 0o000)
                        with self.assertRaisesRegex(RuntimeError, "abort incomplete"):
                            scope_lk.cleanup(abort=True, timeout=0.1)
                        self.assertTrue(
                            any(rb._STAGED_WORK_OUTS.values()),
                            "Staged file registration must be retained on real directory EACCES",
                        )
                        self.assertFalse(scope_lk.job._joined)
                        self.assertFalse(scope_lk.job.done)
                    finally:
                        os.chmod(locked_dir, 0o700)
                        # Now revocation succeeds on retry before releasing os.replace!
                        scope_lk.job._abort_job_workers()
                        release_lk.set()
                        scope_lk.job.close(abort=True, timeout=2.0)
                self.assertEqual(out_locked.read_text(encoding="utf-8"), sentinel)

    def test_p0_altloc_aware_displacement_and_completeness_and_p1_2_atomic_daemon_detach(self):
        """Altloc-keyed displacement rejects rigid-shifted/dropped dual-altloc CB; daemon abort detaches PID atomically."""
        rb = self.rb
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            # 1) P0 dual-altloc input PDB (19 heavy atoms: CB on A:1 has altloc A and B)
            alt_lines = []
            for ln in _SAMPLE_PDB.splitlines(keepends=True):
                if ln.startswith("ATOM  ") and ln[21] == "A" and int(ln[22:26]) == 1 and ln[12:16].strip() == "CB":
                    alt_lines.append(f"{ln[:16]}A{ln[17:54]}  0.60{ln[60:]}")
                    bx = float(ln[30:38]) + 0.45
                    alt_lines.append(f"{ln[:16]}B{ln[17:30]}{bx:8.3f}{ln[38:54]}  0.40{ln[60:]}")
                else:
                    alt_lines.append(ln)
            src_alt = td_path / "dual_altloc.pdb"
            src_alt.write_text("".join(alt_lines), encoding="utf-8")
            dst_alt = td_path / "dual_altloc_out.pdb"
            sentinel = "REMARK SENTINEL DUAL ALTLOC\n"
            dst_alt.write_text(sentinel, encoding="utf-8")

            mode_f = td_path / "alt_mode.txt"
            mock_alt = _write_mock_executable(
                td_path / "mock_altloc.py",
                f"""
import json, sys
MODE = open({str(mode_f)!r}, "r", encoding="utf-8").read().strip()
def run(in_p, out_p):
    out = []
    for ln in open(in_p, "r", encoding="utf-8"):
        if ln.startswith("ATOM  ") and len(ln) >= 54:
            an = ln[12:16].strip()
            alt = ln[16:17]
            if MODE == "rigid_025":
                x = float(ln[30:38]) + 0.25
                ln = f"{{ln[:30]}}{{x:8.3f}}{{ln[38:]}}"
            elif MODE == "drop_alt_b_move_o":
                if an == "CB" and alt == "B":
                    continue
                dx = 0.08 if an == "O" else 0.02
                x = float(ln[30:38]) + dx
                ln = f"{{ln[:30]}}{{x:8.3f}}{{ln[38:]}}"
            elif MODE == "valid_both_move_o":
                dx = 0.08 if an == "O" else 0.02
                x = float(ln[30:38]) + dx
                ln = f"{{ln[:30]}}{{x:8.3f}}{{ln[38:]}}"
        out.append(ln)
    open(out_p, "w", encoding="utf-8").writelines(out)
    print(json.dumps({{"ok": True, "initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 1, "status": 0}}), flush=True)
if "--serve" in sys.argv:
    for line in sys.stdin:
        line = line.strip()
        if not line: continue
        req = json.loads(line)
        if req.get("cmd") == "ping":
            print(json.dumps({{"ok": True, "protocol": 1}}), flush=True)
        elif req.get("cmd") == "shutdown":
            print(json.dumps({{"ok": True}}), flush=True)
            sys.exit(0)
        elif req.get("cmd") == "relax":
            run(req["pdb"], req["out"])
    sys.exit(0)
args = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
run(args["--pdb"], args["--out"])
""",
            )
            env_alt = {
                "BINDCRAFT_OMM_RELAX_BIN": mock_alt,
                "BINDCRAFT_STARTING_PDB": "",
                "BINDCRAFT_TARGET_CHAINS": "",
            }
            for persistent in (False, True):
                # Genuine relaxation preserving atom completeness MUST succeed
                mode_f.write_text("valid_both_move_o", encoding="utf-8")
                dst_ok = td_path / f"alt_ok_{int(persistent)}.pdb"
                with patch.dict(os.environ, env_alt, clear=False):
                    rb.omm_relax_single(str(src_alt), str(dst_ok), binary_path=mock_alt, persistent=persistent)
                self.assertTrue(dst_ok.is_file())
                rb.shutdown_omm_relax_workers()

            # 2) P1-2 Atomic daemon detach under _proc_lock: paused Job A abort cannot SIGTERM Job B!
            gate_a = td_path / "gate_a.flag"
            pid_log = td_path / "daemon_pids.log"
            mock_handoff = _write_mock_executable(
                td_path / "mock_daemon_handoff.py",
                f"""
import json, os, sys, time
open({str(pid_log)!r}, "a", encoding="utf-8").write(f"{{os.getpid()}}\\n")
for line in sys.stdin:
    line = line.strip()
    if not line: continue
    req = json.loads(line)
    cmd = req.get("cmd")
    if cmd == "ping":
        print(json.dumps({{"ok": True, "protocol": 1}}), flush=True)
    elif cmd == "shutdown":
        print(json.dumps({{"ok": True}}), flush=True)
        sys.exit(0)
    elif cmd == "relax":
        if os.path.basename(req["pdb"]) == "ha.pdb":
            deadline = time.monotonic() + 5.0
            while not os.path.exists({str(gate_a)!r}) and time.monotonic() < deadline:
                time.sleep(0.01)
        out = []
        for ln in open(req["pdb"], "r", encoding="utf-8"):
            if ln.startswith("ATOM  ") and len(ln) >= 54:
                dx = 0.08 if ln[12:16].strip() in ("O", "CB") else 0.02
                x = float(ln[30:38]) + dx
                ln = f"{{ln[:30]}}{{x:8.3f}}{{ln[38:]}}"
            out.append(ln)
        open(req["out"], "w", encoding="utf-8").writelines(out)
        print(json.dumps({{"ok": True, "initial_energy": 10.0, "final_energy": -5.0, "rmsd": 0.1, "passes": 1, "status": 0}}), flush=True)
""",
            )
            ha, hb = td_path / "ha.pdb", td_path / "hb.pdb"
            ha_out, hb_out = td_path / "ha_out.pdb", td_path / "hb_out.pdb"
            ha.write_text(_SAMPLE_PDB, encoding="utf-8")
            hb.write_text(_SAMPLE_PDB, encoding="utf-8")

            worker = rb._get_omm_worker(mock_handoff)
            opts = rb._resolve_omm_options()
            # Warm daemon on a fast request first so PID 1 exists
            with patch.dict(os.environ, {"BINDCRAFT_STARTING_PDB": "", "BINDCRAFT_TARGET_CHAINS": ""}, clear=False):
                m_warm = worker.relax(str(hb), str(hb_out), opts, timeout=10.0, abort_token="warm")
                pid_1 = m_warm["worker_pid"]

                # Launch Job A on PID 1 (blocked waiting on gate_a)
                a_res = []
                def run_a():
                    try:
                        a_res.append(worker.relax(str(ha), str(ha_out), opts, timeout=10.0, abort_token="tok_A"))
                    except Exception as exc:
                        a_res.append(exc)

                t_a = threading.Thread(target=run_a, daemon=True)
                t_a.start()
                deadline = time.monotonic() + 3.0
                while worker._current_owner_token != "tok_A" and time.monotonic() < deadline:
                    time.sleep(0.005)
                self.assertEqual(worker._current_owner_token, "tok_A")

                # Pause terminate_now right at _terminate_and_reap_proc AFTER _proc_lock detached self._proc!
                reap_entered = threading.Event()
                reap_release = threading.Event()
                orig_reap = rb._terminate_and_reap_proc

                def paused_reap(proc):
                    reap_entered.set()
                    reap_release.wait(timeout=5.0)
                    return orig_reap(proc)

                with patch.object(rb, "_terminate_and_reap_proc", side_effect=paused_reap):
                    t_abort = threading.Thread(
                        target=lambda: worker.terminate_now(owner_token="tok_A"), daemon=True
                    )
                    t_abort.start()
                    self.assertTrue(reap_entered.wait(timeout=3.0))
                    # Detachment happened atomically under _proc_lock before releasing it!
                    self.assertIsNone(worker._proc)
                    gate_a.write_text("go", encoding="utf-8")
                    t_a.join(timeout=3.0)
                    # Now start Job B while Job A's reap is still paused -> Job B MUST spawn a fresh PID != pid_1!
                    m_b = worker.relax(str(hb), str(hb_out), opts, timeout=10.0, abort_token="tok_B")
                    pid_b = m_b["worker_pid"]
                    self.assertNotEqual(pid_b, pid_1, "Job B must never reuse a detached dying daemon PID")
                    # Resume Job A's paused reap -> MUST NOT kill Job B's PID!
                    reap_release.set()
                    t_abort.join(timeout=3.0)
                    # Confirm Job B's PID is STILL alive and serves another request with zero replay!
                    m_b2 = worker.relax(str(hb), str(hb_out), opts, timeout=10.0, abort_token="tok_B2")
                    self.assertEqual(m_b2["worker_pid"], pid_b)
            rb.shutdown_omm_relax_workers()

    def test_p1_4_early_filter_prune_cli_opt_in_and_default_off(self):
        # Default OFF unless opted in via env or explicit flag
        clean_env = {k: v for k, v in os.environ.items() if k != "BINDCRAFT_EARLY_FILTER_PRUNE"}
        with patch.dict(os.environ, clean_env, clear=True):
            self.assertFalse(self.contracts.early_filter_prune_enabled())
        with patch.dict(os.environ, {"BINDCRAFT_EARLY_FILTER_PRUNE": "1"}, clear=False):
            self.assertTrue(self.contracts.early_filter_prune_enabled())
        self.assertTrue(self.contracts.early_filter_prune_enabled(explicit=True))
        self.assertFalse(self.contracts.early_filter_prune_enabled(explicit=False))
        # Strict boolean parsing for JSON string values (must NOT treat "false" as True!)
        self.assertFalse(self.contracts.early_filter_prune_enabled(explicit="false"))
        self.assertFalse(self.contracts.early_filter_prune_enabled(explicit="False"))
        self.assertFalse(self.contracts.early_filter_prune_enabled(explicit="0"))
        self.assertFalse(self.contracts.early_filter_prune_enabled(explicit=""))
        self.assertTrue(self.contracts.early_filter_prune_enabled(explicit="true"))
        self.assertTrue(self.contracts.early_filter_prune_enabled(explicit="1"))
        with self.assertRaises(ValueError):
            self.contracts.early_filter_prune_enabled(explicit="maybe")

        src = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
        tree = ast.parse(src, filename="bindcraft.py")
        start = src.index("parser = argparse.ArgumentParser")
        end = src.index("args = parser.parse_args()")
        parser_env = {"argparse": argparse}
        exec(compile(src[start:end], "bindcraft_parser", "exec"), parser_env)
        parser = parser_env["parser"]

        fn_node = next(
            n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "_build_worker_command"
        )
        mod = ast.Module(body=[fn_node], type_ignores=[])
        ast.fix_missing_locations(mod)
        fn_env = {"sys": sys, "os": os, "__file__": str(ROOT / "bindcraft.py")}
        exec(compile(mod, "bindcraft_worker_cmd", "exec"), fn_env)
        build_worker_cmd = fn_env["_build_worker_command"]

        args_default = parser.parse_args([])
        self.assertFalse(args_default.early_filter_prune)
        cmd_default = build_worker_cmd(args_default, "s.json", "f.json", "a.json")
        self.assertNotIn("--early-filter-prune", cmd_default)

        args_opt_in = parser.parse_args(["--early-filter-prune"])
        self.assertTrue(args_opt_in.early_filter_prune)
        cmd_opt_in = build_worker_cmd(args_opt_in, "s.json", "f.json", "a.json")
        self.assertIn("--early-filter-prune", cmd_opt_in)

    def test_p2_dssp_binary_key_no_jax_leak_vram_headroom_and_license_provenance(self):
        # P2-6: DSSP cache key includes binary identity, and speculative cache_failure=False never caches None
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            pdb = td_path / "p.pdb"
            pdb.write_text(_SAMPLE_PDB, encoding="utf-8")
            bin1 = _write_mock_executable(td_path / "dssp_a", "exit 0\n")
            bin2 = _write_mock_executable(td_path / "dssp_b", "exit 0\n")
            k1 = self.bp._dssp_cache_key(str(pdb), dssp_path=bin1)
            k2 = self.bp._dssp_cache_key(str(pdb), dssp_path=bin2)
            self.assertNotEqual(k1, k2)

            # Replacing executable with a NEW inode of IDENTICAL size and PRESERVED mtime still invalidates key!
            st_orig = os.stat(bin1)
            orig_size = st_orig.st_size
            orig_mtime_ns = st_orig.st_mtime_ns
            replacement_bin = td_path / "dssp_a_new"
            # Construct replacement of exact same byte length as bin1
            orig_bytes = Path(bin1).read_bytes()
            rep_bytes = orig_bytes.replace(b"0", b"1")
            if rep_bytes == orig_bytes:
                rep_bytes = b"#" + orig_bytes[1:]
            self.assertEqual(len(rep_bytes), orig_size)
            replacement_bin.write_bytes(rep_bytes)
            os.chmod(replacement_bin, 0o755)
            os.utime(replacement_bin, ns=(st_orig.st_atime_ns, orig_mtime_ns))
            os.replace(replacement_bin, bin1)
            st_new = os.stat(bin1)
            self.assertEqual(st_new.st_size, orig_size)
            self.assertEqual(st_new.st_mtime_ns, orig_mtime_ns)
            k1_replaced = self.bp._dssp_cache_key(str(pdb), dssp_path=bin1)
            self.assertNotEqual(k1, k1_replaced)

            # Requesting generic alias "dssp" when ONLY "mkdssp" is on PATH resolves & caches under mkdssp's realpath!
            bin_dir = td_path / "fake_path_bin"
            bin_dir.mkdir()
            fake_mkdssp = bin_dir / "mkdssp"
            fake_mkdssp.write_bytes(b"#!/bin/sh\n# v1\nexit 0\n")
            os.chmod(fake_mkdssp, 0o755)
            self.bp.clear_dssp_cache()
            alias_calls = []

            def alias_dssp(model, path, dssp=None):
                alias_calls.append(dssp)
                content = Path(dssp).read_bytes() if os.path.isfile(str(dssp)) else b""
                ss = "E" if b"# v2" in content else "H"
                return {("A", (" ", 1, " ")): (1, "A", ss, 0.5)}

            with patch.dict(os.environ, {"PATH": str(bin_dir)}, clear=False), \
                 patch.object(self.bp, "DSSP", side_effect=alias_dssp):
                r_alias1 = self.bp.safe_dssp_calculation(object(), str(pdb), dssp_path="dssp", max_retries=1)
                self.assertEqual(r_alias1[("A", (" ", 1, " "))][2], "H")
                self.assertEqual(alias_calls[-1], os.path.realpath(str(fake_mkdssp)))
                # Replace mkdssp with same size + preserved mtime -> alias "dssp" MUST miss stale H and return E!
                st_m1 = os.stat(fake_mkdssp)
                tmp_m2 = bin_dir / "mkdssp.new"
                tmp_m2.write_bytes(b"#!/bin/sh\n# v2\nexit 0\n")
                os.chmod(tmp_m2, 0o755)
                os.utime(tmp_m2, ns=(st_m1.st_atime_ns, st_m1.st_mtime_ns))
                os.replace(tmp_m2, fake_mkdssp)
                r_alias2 = self.bp.safe_dssp_calculation(object(), str(pdb), dssp_path="dssp", max_retries=1)
                self.assertEqual(r_alias2[("A", (" ", 1, " "))][2], "E")

            self.bp.clear_dssp_cache()
            calls = []
            should_fail = [True]

            def flaky_dssp(model, path, dssp=None):
                calls.append(dssp)
                if should_fail[0]:
                    raise RuntimeError("transient speculative failure")
                return {("A", (" ", 1, " ")): (1, "A", "H", 0.5)}

            with patch.object(self.bp, "DSSP", side_effect=flaky_dssp), \
                 patch("time.sleep"):
                res_spec = self.bp.safe_dssp_calculation(
                    object(), str(pdb), dssp_path=bin1, max_retries=1, cache_failure=False
                )
                self.assertIsNone(res_spec)
                self.assertEqual(len(self.bp._dssp_cache), 0)
                should_fail[0] = False
                res_fg = self.bp.safe_dssp_calculation(
                    object(), str(pdb), dssp_path=bin1, max_retries=1, cache_failure=True
                )
                self.assertIsNotNone(res_fg)
                self.assertGreaterEqual(len(calls), 2)

            # Fallback executable result is cached under executed binary's key, NOT primary's key!
            self.bp.clear_dssp_cache()
            primary_broken = [True]
            exec_log = []

            def fallback_dssp(model, path, dssp=None):
                exec_log.append(dssp)
                if os.path.realpath(str(dssp)) == os.path.realpath(bin1) and primary_broken[0]:
                    raise RuntimeError("primary broken")
                is_mk = os.path.basename(str(dssp)) == "mkdssp"
                return {("A", (" ", 1, " ")): (1, "A", "E" if is_mk else "H", 0.5)}

            with patch.dict(os.environ, {"PATH": str(bin_dir)}, clear=False), \
                 patch.object(self.bp, "DSSP", side_effect=fallback_dssp):
                r_fb = self.bp.safe_dssp_calculation(object(), str(pdb), dssp_path=bin1, max_retries=1)
                self.assertEqual(r_fb[("A", (" ", 1, " "))][2], "E")
                self.assertNotIn(self.bp._dssp_cache_key(str(pdb), dssp_path=bin1), self.bp._dssp_cache)
                self.assertIn(self.bp._dssp_cache_key(str(pdb), dssp_path=str(fake_mkdssp)), self.bp._dssp_cache)
                # Fixing primary must execute primary instead of returning stale fallback cache!
                primary_broken[0] = False
                r_fixed = self.bp.safe_dssp_calculation(object(), str(pdb), dssp_path=bin1, max_retries=1)
                self.assertEqual(r_fixed[("A", (" ", 1, " "))][2], "H")

            # Fallback when ONLY "dssp" (NOT "mkdssp") is on PATH: unresolved "mkdssp" MUST be skipped
            # so Biopython never runs "dssp" under literal "mkdssp"; replacing "dssp" in-place (same
            # size & preserved mtime) MUST invalidate the cache!
            dssp_only_dir = td_path / "dssp_only_bin"
            dssp_only_dir.mkdir()
            fake_dssp = dssp_only_dir / "dssp"
            fake_dssp.write_bytes(b"#!/bin/sh\n# d1\nexit 0\n")
            os.chmod(fake_dssp, 0o755)
            self.bp.clear_dssp_cache()
            dssp_only_calls = []

            def dssp_only_cb(model, path, dssp=None):
                dssp_only_calls.append(dssp)
                if os.path.realpath(str(dssp)) == os.path.realpath(bin1):
                    raise RuntimeError("primary broken")
                # Ensure unresolved literal "mkdssp" is NEVER passed to Biopython!
                self.assertNotEqual(dssp, "mkdssp")
                content = Path(dssp).read_bytes() if os.path.isfile(str(dssp)) else b""
                ss = "E" if b"# d2" in content else "H"
                return {("A", (" ", 1, " ")): (1, "A", ss, 0.5)}

            with patch.dict(os.environ, {"PATH": str(dssp_only_dir)}, clear=False), \
                 patch.object(self.bp, "DSSP", side_effect=dssp_only_cb):
                r_d1 = self.bp.safe_dssp_calculation(object(), str(pdb), dssp_path=bin1, max_retries=1)
                self.assertEqual(r_d1[("A", (" ", 1, " "))][2], "H")
                self.assertEqual(dssp_only_calls[-1], os.path.realpath(str(fake_dssp)))
                self.assertNotIn(self.bp._dssp_cache_key(str(pdb), dssp_path="mkdssp"), self.bp._dssp_cache)
                # Replace dssp in-place with identical size & preserved mtime -> MUST miss stale H and return E!
                st_d1 = os.stat(fake_dssp)
                tmp_d2 = dssp_only_dir / "dssp.new"
                tmp_d2.write_bytes(b"#!/bin/sh\n# d2\nexit 0\n")
                os.chmod(tmp_d2, 0o755)
                os.utime(tmp_d2, ns=(st_d1.st_atime_ns, st_d1.st_mtime_ns))
                os.replace(tmp_d2, fake_dssp)
                r_d2 = self.bp.safe_dssp_calculation(object(), str(pdb), dssp_path=bin1, max_retries=1)
                self.assertEqual(r_d2[("A", (" ", 1, " "))][2], "E")

        # P2-7: Zero generic_utils or jax imports anywhere in functions/relax_backends.py + local clean works
        rb_src = (ROOT / "functions/relax_backends.py").read_text(encoding="utf-8")
        rb_tree = ast.parse(rb_src)
        for node in ast.walk(rb_tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    self.assertNotIn("jax", alias.name.split("."))
                    self.assertNotIn("generic_utils", alias.name.split("."))
            elif isinstance(node, ast.ImportFrom):
                mod = node.module or ""
                self.assertNotIn("jax", mod.split("."))
                self.assertNotIn("generic_utils", mod.split("."))
        with tempfile.TemporaryDirectory() as td:
            src_c = Path(td) / "src.pdb"
            dirty = Path(td) / "dirty.pdb"
            src_c.write_text(_SAMPLE_PDB, encoding="utf-8")
            dirty.write_text("REMARK DROP ME\n" + _SAMPLE_PDB, encoding="utf-8")
            bf_c, ca_c, heavy_c = self.rb._capture_source_reference(str(src_c))
            self.rb._align_restore_and_clean_single_pass(str(dirty), ca_c, bf_c, ref_heavy_atoms=heavy_c)
            self.assertNotIn("REMARK", dirty.read_text(encoding="utf-8"))
            self.assertIn("ATOM  ", dirty.read_text(encoding="utf-8"))

        # P2-8: VRAM headroom (+0.5 GiB for persistent OMM context) + OpenStructure license provenance
        clean_env = {
            k: v for k, v in os.environ.items()
            if k not in (
                "FREEBINDCRAFT_ASYNC_TMOL", "BINDCRAFT_TMOL_PREWARM", "BINDCRAFT_TMOL_PERSISTENT",
                "BINDCRAFT_RELAX_BACKEND", "BINDCRAFT_TRAJECTORY_RELAX_BACKEND",
            )
        }
        with patch.dict(os.environ, clean_env, clear=True), \
             patch.object(self.tu, "_is_apple_silicon", return_value=False):
            self.assertTrue(self.tu.async_tmol_enabled(workers_per_gpu=1, cuda_vram_gib=40.0, relax_backend="backend"))
            self.assertFalse(self.tu.async_tmol_enabled(workers_per_gpu=1, cuda_vram_gib=40.0, relax_backend="omm-cuda"))
            self.assertTrue(self.tu.async_tmol_enabled(workers_per_gpu=1, cuda_vram_gib=40.5, relax_backend="omm-cuda"))
            self.assertFalse(
                self.tu.tmol_prewarm_enabled(
                    workers_per_gpu=1, cuda_vram_gib=40.0, cuda_free_vram_gib=10.0, relax_backend="omm-cuda"
                )
            )
            self.assertTrue(
                self.tu.tmol_prewarm_enabled(
                    workers_per_gpu=1, cuda_vram_gib=40.5, cuda_free_vram_gib=10.0, relax_backend="omm-cuda"
                )
            )
            # Even when caller supplies cuda_vram_gib=80, omitting cuda_free_vram_gib MUST probe live free memory!
            with patch.object(self.tu, "_probe_cuda_free_vram_gib", return_value=0.0) as spy_free0:
                self.assertFalse(
                    self.tu.tmol_prewarm_enabled(workers_per_gpu=1, cuda_vram_gib=80.0, relax_backend="omm-cuda")
                )
                self.assertEqual(spy_free0.call_count, 1)
            with patch.object(self.tu, "_probe_cuda_free_vram_gib", return_value=None) as spy_free_none:
                self.assertFalse(
                    self.tu.tmol_prewarm_enabled(workers_per_gpu=1, cuda_vram_gib=80.0, relax_backend="omm-cuda")
                )
                self.assertEqual(spy_free_none.call_count, 1)
            with patch.object(self.tu, "_probe_cuda_free_vram_gib", return_value=6.0) as spy_free_ok:
                self.assertTrue(
                    self.tu.tmol_prewarm_enabled(workers_per_gpu=1, cuda_vram_gib=80.0, relax_backend="omm-cuda")
                )
                self.assertEqual(spy_free_ok.call_count, 1)
            # Live free VRAM gating on prewarm (needs 2.5 + 0.5 = 3.0 GiB free for omm-cuda)
            self.assertFalse(
                self.tu.tmol_prewarm_enabled(
                    workers_per_gpu=1, cuda_vram_gib=80.0, cuda_free_vram_gib=2.8, relax_backend="omm-cuda"
                )
            )
            self.assertTrue(
                self.tu.tmol_prewarm_enabled(
                    workers_per_gpu=1, cuda_vram_gib=80.0, cuda_free_vram_gib=3.1, relax_backend="omm-cuda"
                )
            )
            # Live probe path: total=80 GiB, free=1.5 GiB -> prewarm MUST be disabled!
            self.tu._reset_cuda_vram_cache()
            with patch.object(self.tu, "_probe_cuda_vram_gib", return_value=80.0), \
                 patch.object(self.tu, "_probe_cuda_free_vram_gib", return_value=1.5):
                self.assertFalse(self.tu.tmol_prewarm_enabled(workers_per_gpu=1, relax_backend="omm-cuda"))
            with patch.object(self.tu, "_probe_cuda_vram_gib", return_value=80.0), \
                 patch.object(self.tu, "_probe_cuda_free_vram_gib", return_value=6.0):
                self.assertTrue(self.tu.tmol_prewarm_enabled(workers_per_gpu=1, relax_backend="omm-cuda"))
            self.tu._reset_cuda_vram_cache()

            self.assertAlmostEqual(
                self.dw.estimate_non_jax_gpu_reserve_gb("tmol", relax_backend="backend"), 2.25
            )
            self.assertAlmostEqual(
                self.dw.estimate_non_jax_gpu_reserve_gb("tmol", relax_backend="omm-cuda"), 2.75
            )
            # Campaign planner & single-worker cap propagate CLI-only relax_backend="omm-cuda" (+0.5 GiB reserve)
            cfg = {
                "auto_multi_gpu": True,
                "gpu_ids": ["0"],
                "workers_per_gpu": 1,
                "max_workers_per_gpu": 1,
                "design_workers": None,
                "gpu_memory_cap": 0.85,
            }
            with patch.object(self.dw, "selected_design_gpus", return_value=["0"]), \
                 patch.object(self.dw, "design_gpu_memory_gb", return_value={"0": (40.0, 40.0)}), \
                 patch.object(self.dw, "design_gpu_capabilities", return_value={"0": {"total_gb": 40.0, "cc_major": 8}}):
                plan_std = self.dw.plan_design_workers(cfg, residue_count=150, backend="tmol", relax_backend="backend")
                plan_omm = self.dw.plan_design_workers(cfg, residue_count=150, backend="tmol", relax_backend="omm-cuda")
                self.assertLess(plan_omm[0]["memory_fraction"], plan_std[0]["memory_fraction"])
                env_std, env_omm = {}, {}
                self.dw.apply_single_worker_memory_env(
                    cfg, backend="tmol", gpu_id="0", environ=env_std, relax_backend="backend"
                )
                self.dw.apply_single_worker_memory_env(
                    cfg, backend="tmol", gpu_id="0", environ=env_omm, relax_backend="omm-cuda"
                )
                self.assertLess(
                    float(env_omm["XLA_PYTHON_CLIENT_MEM_FRACTION"]),
                    float(env_std["XLA_PYTHON_CLIENT_MEM_FRACTION"]),
                )

        lic_text = (ROOT / "THIRD_PARTY_LICENSES.md").read_text(encoding="utf-8")
        self.assertIn("OpenStructure", lic_text)
        self.assertIn("LGPL-3.0", lic_text)
        self.assertIn("7102c63615b64735c4941278d92b554ec94415f8", lic_text)
        self.assertIn("stereo_chemical_props.txt", lic_text)
        self.assertIn("alphafold.common.residue_constants", lic_text)


class TestOmmRelaxAutoBuildAndInstallerGuard(unittest.TestCase):
    """Tests for omm-relax auto-build guard, build_omm_relax.sh hash/arch parity, installer & Docker wiring."""

    def setUp(self):
        self.rb = bindcraft_stdlib.load_stdlib_module(
            "functions.relax_backends", "functions/relax_backends.py", repo_root=ROOT, reload=True
        )
        self.addCleanup(self.rb.shutdown_omm_relax_workers)

    def _make_fake_vendor_repo(self, td_path: Path, *, nvcc_release: str = "12.9", fail_build: bool = False):
        vendor_dir = td_path / "third_party" / "omm_relax"
        (vendor_dir / "lbfgs").mkdir(parents=True)
        for rel in self.rb._OMM_RELAX_SOURCE_FILES:
            (vendor_dir / rel).write_text(f"// stub {rel}\n", encoding="utf-8")
        shutil.copy2(ROOT / "third_party" / "omm_relax" / "build_omm_relax.sh", vendor_dir / "build_omm_relax.sh")
        (vendor_dir / "build_omm_relax.sh").chmod(0o755)

        build_log = td_path / "nvcc_calls.jsonl"
        mock_nvcc = _write_mock_executable(
            td_path / "mock_nvcc",
            f"""
import json, os, stat, sys, time
args = sys.argv[1:]
if "--version" in args:
    print("Cuda compilation tools, release {nvcc_release}, V{nvcc_release}.86")
    sys.exit(0)
if {fail_build!r}:
    sys.stderr.write("nvcc fatal: synthetic compile failure\\n")
    sys.exit(2)
out_idx = args.index("-o") + 1
out_path = args[out_idx]
time.sleep(0.05)
with open({str(build_log)!r}, "a", encoding="utf-8") as lf:
    lf.write(json.dumps(args) + "\\n")
with open(out_path, "w", encoding="utf-8") as fh:
    fh.write("#!/bin/sh\\nif [ \\"$1\\" = \\"--help\\" ]; then echo ok; exit 0; fi\\nexit 0\\n")
os.chmod(out_path, os.stat(out_path).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
""",
        )
        return vendor_dir, mock_nvcc, build_log

    def test_build_script_portable_archs_and_python_source_sha_parity(self):
        rb = self.rb
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            vendor_dir, mock_nvcc_129, log_129 = self._make_fake_vendor_repo(td_path / "r129", nvcc_release="12.9")
            out_bin = vendor_dir / "bin" / "omm-relax"
            res = subprocess.run(
                ["bash", str(vendor_dir / "build_omm_relax.sh"), f"--nvcc={mock_nvcc_129}", "--archs=portable"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(res.returncode, 0, res.stderr + res.stdout)
            self.assertTrue(out_bin.is_file())
            meta = rb._read_omm_relax_meta(str(out_bin))
            self.assertEqual(meta.get("archs"), "80,86,89,90,100,120")
            self.assertEqual(meta.get("ptx_arch"), "120")
            self.assertEqual(meta.get("sources_sha256"), rb._omm_relax_sources_sha256(str(vendor_dir)))
            self.assertEqual(len(log_129.read_text(encoding="utf-8").splitlines()), 1)

            # B200 (sm_100) must report up_to_date against the CUDA 12.9 portable binary
            with patch.object(rb, "_repo_root", return_value=str(td_path / "r129")), \
                 patch.object(rb, "_probe_visible_cuda_sm_caps", return_value=(100,)):
                self.assertEqual(rb.omm_relax_binary_needs_build(str(out_bin)), (False, "up_to_date"))

            # Re-running build_omm_relax.sh with unchanged sources hits stamp cache (0 extra nvcc calls)
            res2 = subprocess.run(
                ["bash", str(vendor_dir / "build_omm_relax.sh"), f"--nvcc={mock_nvcc_129}", "--archs=portable"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(res2.returncode, 0, res2.stderr + res2.stdout)
            self.assertIn("up to date", res2.stdout)
            self.assertEqual(len(log_129.read_text(encoding="utf-8").splitlines()), 1)

            # Composable --archs=portable,103 expands and deduplicates cleanly (and portable,100 dedupes 100)
            res_103 = subprocess.run(
                ["bash", str(vendor_dir / "build_omm_relax.sh"), f"--nvcc={mock_nvcc_129}", "--archs=portable,103"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(res_103.returncode, 0, res_103.stderr + res_103.stdout)
            meta_103 = rb._read_omm_relax_meta(str(out_bin))
            self.assertEqual(meta_103.get("archs"), "80,86,89,90,100,120,103")
            self.assertEqual(meta_103.get("ptx_arch"), "120")

            res_75 = subprocess.run(
                ["bash", str(vendor_dir / "build_omm_relax.sh"), f"--nvcc={mock_nvcc_129}", "--archs=portable,100,75"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(res_75.returncode, 0, res_75.stderr + res_75.stdout)
            meta_75 = rb._read_omm_relax_meta(str(out_bin))
            self.assertEqual(meta_75.get("archs"), "80,86,89,90,100,120,75")
            self.assertEqual(meta_75.get("ptx_arch"), "120")

            # CUDA 12.4 nvcc portable arch list omits sm_100/sm_120 (uses 80,86,89,90 + PTX 90)
            v124, mock_nvcc_124, _ = self._make_fake_vendor_repo(td_path / "r124", nvcc_release="12.4")
            res_124 = subprocess.run(
                ["bash", str(v124 / "build_omm_relax.sh"), f"--nvcc={mock_nvcc_124}", "--archs=portable"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(res_124.returncode, 0, res_124.stderr + res_124.stdout)
            meta_124 = rb._read_omm_relax_meta(str(v124 / "bin" / "omm-relax"))
            self.assertEqual(meta_124.get("archs"), "80,86,89,90")
            self.assertEqual(meta_124.get("ptx_arch"), "90")

    def test_nvcc_auto_discovery_skips_broken_wrapper_and_sorts_cuda_versions_numerically(self):
        rb = self.rb
        build_sh = str(ROOT / "third_party" / "omm_relax" / "build_omm_relax.sh")
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fake_usr_local = td_path / "usr_local"

            # 1) Broken wrapper on PATH (/usr/local/bin/nvcc) with NO cuda_runtime.h headers
            stub_bin_dir = fake_usr_local / "bin"
            stub_bin_dir.mkdir(parents=True)
            stub_nvcc = _write_mock_executable(stub_bin_dir / "nvcc", "import sys; sys.exit(1)\n")

            # 2) Valid toolkit under cuda-12.9 (standard include/cuda_runtime.h)
            (fake_usr_local / "cuda-12.9" / "bin").mkdir(parents=True)
            c129_nvcc = _write_mock_executable(
                fake_usr_local / "cuda-12.9" / "bin" / "nvcc",
                'print("Cuda compilation tools, release 12.9, V12.9.86")\n',
            )
            (fake_usr_local / "cuda-12.9" / "include").mkdir(parents=True)
            (fake_usr_local / "cuda-12.9" / "include" / "cuda_runtime.h").write_text("// ok\n", encoding="utf-8")

            base_env = {
                "PATH": f"{stub_bin_dir}:/usr/bin:/bin",
                "OMM_RELAX_NVCC": "",
                "CONDA_PREFIX": "",
                "CUDA_HOME": "",
                "CUDA_PATH": "",
                "_OMM_RELAX_CUDA_SEARCH_ROOT": str(fake_usr_local),
            }
            with patch.dict(os.environ, base_env, clear=False):
                # Both Python find_nvcc() and build_omm_relax.sh --print-nvcc skip stub and select cuda-12.9
                self.assertEqual(rb.find_nvcc(), os.path.realpath(c129_nvcc))
                sh_res = subprocess.run(
                    ["bash", build_sh, "--print-nvcc"],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(sh_res.returncode, 0, sh_res.stderr)
                self.assertEqual(sh_res.stdout.strip(), os.path.realpath(c129_nvcc))

            # 3) Add cuda-12.10 with targets/x86_64-linux/include/cuda_runtime.h -> must beat cuda-12.9 numerically
            (fake_usr_local / "cuda-12.10" / "bin").mkdir(parents=True)
            c1210_nvcc = _write_mock_executable(
                fake_usr_local / "cuda-12.10" / "bin" / "nvcc",
                'print("Cuda compilation tools, release 12.10, V12.10.1")\n',
            )
            (fake_usr_local / "cuda-12.10" / "targets" / "x86_64-linux" / "include").mkdir(parents=True)
            (fake_usr_local / "cuda-12.10" / "targets" / "x86_64-linux" / "include" / "cuda_runtime.h").write_text(
                "// ok\n", encoding="utf-8"
            )
            with patch.dict(os.environ, base_env, clear=False):
                self.assertEqual(rb.find_nvcc(), os.path.realpath(c1210_nvcc))
                sh_res_10 = subprocess.run(
                    ["bash", build_sh, "--print-nvcc"],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(sh_res_10.returncode, 0, sh_res_10.stderr)
                self.assertEqual(sh_res_10.stdout.strip(), os.path.realpath(c1210_nvcc))

            # 4) Symlink on PATH pointing to valid toolkit nvcc resolves to real toolkit nvcc and passes header check
            sym_dir = td_path / "sym_bin"
            sym_dir.mkdir()
            sym_nvcc = sym_dir / "nvcc"
            sym_nvcc.symlink_to(c129_nvcc)
            sym_env = dict(base_env, PATH=f"{stub_bin_dir}:{sym_dir}:/usr/bin:/bin")
            with patch.dict(os.environ, sym_env, clear=False):
                self.assertEqual(rb.find_nvcc(), os.path.realpath(c129_nvcc))
                sh_sym = subprocess.run(
                    ["bash", build_sh, "--print-nvcc"],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(sh_sym.returncode, 0, sh_sym.stderr)
                self.assertEqual(sh_sym.stdout.strip(), os.path.realpath(c129_nvcc))

            # 5) Explicit OMM_RELAX_NVCC / --nvcc stays strict (never silently substitutes another compiler)
            strict_env = dict(base_env, OMM_RELAX_NVCC=stub_nvcc)
            with patch.dict(os.environ, strict_env, clear=False):
                self.assertEqual(rb.find_nvcc(), os.path.abspath(stub_nvcc))
                sh_strict = subprocess.run(
                    ["bash", build_sh, "--print-nvcc"],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(sh_strict.returncode, 0, sh_strict.stderr)
                self.assertEqual(sh_strict.stdout.strip(), stub_nvcc)

            missing_strict = dict(base_env, OMM_RELAX_NVCC=str(td_path / "no_such_nvcc"))
            with patch.dict(os.environ, missing_strict, clear=False):
                self.assertIsNone(rb.find_nvcc())
                sh_miss = subprocess.run(
                    ["bash", build_sh, "--print-nvcc"],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertNotEqual(sh_miss.returncode, 0)

    def test_ensure_omm_relax_auto_build_staleness_arch_mismatch_and_lock(self):
        rb = self.rb
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            vendor_dir, mock_nvcc, build_log = self._make_fake_vendor_repo(td_path, nvcc_release="12.9")
            expected_bin = str(vendor_dir / "bin" / "omm-relax")
            clean_env = {
                "BINDCRAFT_OMM_RELAX_BIN": "",
                "BINDCRAFT_OMM_RELAX_AUTO_BUILD": "1",
                "OMM_RELAX_NVCC": mock_nvcc,
                "OMM_RELAX_ARCHS": "",
            }
            with patch.object(rb, "_repo_root", return_value=str(td_path)), \
                 patch.object(rb, "_probe_visible_cuda_sm_caps", return_value=(89,)), \
                 patch.dict(os.environ, clean_env, clear=False), \
                 contextlib.redirect_stdout(io.StringIO()):
                # 1) Missing binary -> concurrent threads compile exactly ONCE under build lock
                results: list[str] = []
                errors: list[Exception] = []

                def _worker():
                    try:
                        results.append(rb.require_omm_relax_binary())
                    except Exception as exc:
                        errors.append(exc)

                threads = [threading.Thread(target=_worker) for _ in range(4)]
                for t in threads:
                    t.start()
                for t in threads:
                    t.join()
                self.assertEqual(errors, [])
                self.assertEqual(results, [expected_bin] * 4)
                self.assertEqual(len(build_log.read_text(encoding="utf-8").splitlines()), 1)

                # 2) Subsequent call on portable/matching binary is an immediate fast-path hit
                self.assertEqual(rb.require_omm_relax_binary(), expected_bin)
                self.assertEqual(len(build_log.read_text(encoding="utf-8").splitlines()), 1)

                # 3) Future GPU (sm_130 >= ptx_arch=120) stays up-to-date via PTX forward-compat
                with patch.object(rb, "_probe_visible_cuda_sm_caps", return_value=(130,)):
                    self.assertEqual(rb.omm_relax_binary_needs_build(expected_bin), (False, "up_to_date"))

                # 4) Modifying a vendored source file triggers automatic rebuild
                (vendor_dir / "relax_main.cu").write_text("// updated source\n", encoding="utf-8")
                needs, reason = rb.omm_relax_binary_needs_build(expected_bin)
                self.assertTrue(needs)
                self.assertEqual(reason, "sources_changed")
                self.assertEqual(rb.require_omm_relax_binary(), expected_bin)
                self.assertEqual(len(build_log.read_text(encoding="utf-8").splitlines()), 2)

                # 5) Binary compiled only for sm_120 running on sm_89 triggers portable rebuild including sm_100
                Path(f"{expected_bin}.meta").write_text(
                    f"sources_sha256={rb._omm_relax_sources_sha256(str(vendor_dir))}\narchs=120\nptx_arch=120\n",
                    encoding="utf-8",
                )
                needs_arch, reason_arch = rb.omm_relax_binary_needs_build(expected_bin)
                self.assertTrue(needs_arch)
                self.assertTrue(reason_arch.startswith("arch_mismatch"), reason_arch)
                self.assertEqual(rb.require_omm_relax_binary(), expected_bin)
                self.assertEqual(len(build_log.read_text(encoding="utf-8").splitlines()), 3)
                self.assertEqual(rb._read_omm_relax_meta(expected_bin).get("archs"), "80,86,89,90,100,120")

                # 6) GPU arch not in portable (e.g. sm_103) passes --archs=portable,103 so next call is up_to_date (no loop)
                with patch.object(rb, "_probe_visible_cuda_sm_caps", return_value=(103,)):
                    needs_103, reason_103 = rb.omm_relax_binary_needs_build(expected_bin)
                    self.assertTrue(needs_103)
                    self.assertIn("sm_103", reason_103)
                    self.assertEqual(rb.require_omm_relax_binary(), expected_bin)
                    self.assertEqual(len(build_log.read_text(encoding="utf-8").splitlines()), 4)
                    self.assertEqual(rb._read_omm_relax_meta(expected_bin).get("archs"), "80,86,89,90,100,120,103")
                    self.assertEqual(rb.omm_relax_binary_needs_build(expected_bin), (False, "up_to_date"))
                    self.assertEqual(rb.require_omm_relax_binary(), expected_bin)
                    self.assertEqual(len(build_log.read_text(encoding="utf-8").splitlines()), 4)

                # 7) Pre-built compatible binary in runtime container with NO nvcc still succeeds cleanly
                with patch.object(rb, "find_nvcc", return_value=None):
                    self.assertEqual(rb.require_omm_relax_binary(), expected_bin)

                # 8) Confirmed arch_mismatch when nvcc is absent or auto-build=0 MUST fail fast (not crash mid-run)
                Path(f"{expected_bin}.meta").write_text(
                    f"sources_sha256={rb._omm_relax_sources_sha256(str(vendor_dir))}\narchs=80,86,89,90,120\nptx_arch=120\n",
                    encoding="utf-8",
                )
                with patch.object(rb, "_probe_visible_cuda_sm_caps", return_value=(100,)):
                    with patch.object(rb, "find_nvcc", return_value=None):
                        with self.assertRaises(rb.OmmRelaxUnavailableError) as mm_ctx:
                            rb.require_omm_relax_binary()
                        self.assertIn("arch_mismatch", str(mm_ctx.exception))
                        self.assertIn("--archs=portable,100", str(mm_ctx.exception))
                    with patch.dict(os.environ, {"BINDCRAFT_OMM_RELAX_AUTO_BUILD": "0"}, clear=False):
                        with self.assertRaises(rb.OmmRelaxUnavailableError) as dis_ctx:
                            rb.require_omm_relax_binary()
                        self.assertIn("BINDCRAFT_OMM_RELAX_AUTO_BUILD=0", str(dis_ctx.exception))
                        self.assertIn("arch_mismatch", str(dis_ctx.exception))

    def test_probe_visible_cuda_sm_caps_supports_indices_and_uuids(self):
        rb = self.rb
        fake_stdout = "GPU-aaaa-1111, 8.6\nGPU-bbbb-2222, 10.0\n"
        fake_proc = subprocess.CompletedProcess([], 0, stdout=fake_stdout, stderr="")
        with patch.object(rb.shutil, "which", return_value="/usr/bin/nvidia-smi"), \
             patch.object(rb.subprocess, "run", return_value=fake_proc):
            with patch.dict(os.environ, {"CUDA_VISIBLE_DEVICES": ""}, clear=False):
                self.assertEqual(rb._probe_visible_cuda_sm_caps(), (86, 100))
            with patch.dict(os.environ, {"CUDA_VISIBLE_DEVICES": "1"}, clear=False):
                self.assertEqual(rb._probe_visible_cuda_sm_caps(), (100,))
            with patch.dict(os.environ, {"CUDA_VISIBLE_DEVICES": "GPU-bbbb-2222"}, clear=False):
                self.assertEqual(rb._probe_visible_cuda_sm_caps(), (100,))
            with patch.dict(os.environ, {"CUDA_VISIBLE_DEVICES": "none"}, clear=False):
                self.assertEqual(rb._probe_visible_cuda_sm_caps(), ())

    def test_ensure_omm_relax_fail_fast_controls_and_no_fallthrough(self):
        rb = self.rb
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            _, mock_nvcc, build_log = self._make_fake_vendor_repo(td_path, nvcc_release="12.9")
            with patch.object(rb, "_repo_root", return_value=str(td_path)):
                # 1) BINDCRAFT_OMM_RELAX_AUTO_BUILD=0 refuses to compile and raises OmmRelaxUnavailableError
                with patch.dict(
                    os.environ,
                    {
                        "BINDCRAFT_OMM_RELAX_BIN": "",
                        "BINDCRAFT_OMM_RELAX_AUTO_BUILD": "0",
                        "OMM_RELAX_NVCC": mock_nvcc,
                    },
                    clear=False,
                ):
                    with self.assertRaises(rb.OmmRelaxUnavailableError) as ctx:
                        rb.require_omm_relax_binary()
                    self.assertIn("BINDCRAFT_OMM_RELAX_AUTO_BUILD=0", str(ctx.exception))
                    self.assertFalse(build_log.exists())

                # 2) Explicit missing path NEVER triggers auto-build
                with patch.dict(
                    os.environ,
                    {
                        "BINDCRAFT_OMM_RELAX_BIN": "",
                        "BINDCRAFT_OMM_RELAX_AUTO_BUILD": "1",
                        "OMM_RELAX_NVCC": mock_nvcc,
                    },
                    clear=False,
                ):
                    with self.assertRaises(rb.OmmRelaxUnavailableError):
                        rb.require_omm_relax_binary(explicit_path=str(td_path / "missing_custom"))
                    self.assertFalse(build_log.exists())

                # 3) Missing nvcc fails fast with actionable error
                with patch.dict(
                    os.environ,
                    {"BINDCRAFT_OMM_RELAX_BIN": "", "BINDCRAFT_OMM_RELAX_AUTO_BUILD": "1"},
                    clear=False,
                ), patch.object(rb, "find_nvcc", return_value=None):
                    with self.assertRaises(rb.OmmRelaxUnavailableError) as nvcc_ctx:
                        rb.require_omm_relax_binary()
                    self.assertIn("nvcc", str(nvcc_ctx.exception))

            # 4) Failing nvcc build raises OmmRelaxUnavailableError with stderr excerpt
            fail_root = td_path / "fail_repo"
            _, fail_nvcc, _ = self._make_fake_vendor_repo(fail_root, fail_build=True)
            with patch.object(rb, "_repo_root", return_value=str(fail_root)), \
                 patch.dict(
                     os.environ,
                     {
                         "BINDCRAFT_OMM_RELAX_BIN": "",
                         "BINDCRAFT_OMM_RELAX_AUTO_BUILD": "1",
                         "OMM_RELAX_NVCC": fail_nvcc,
                     },
                     clear=False,
                 ), \
                 contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaises(rb.OmmRelaxUnavailableError) as fail_ctx:
                    rb.require_omm_relax_binary()
                self.assertIn("synthetic compile failure", str(fail_ctx.exception))

    def test_installer_dockerfile_and_coordinator_omm_relax_wiring(self):
        install_sh = (ROOT / "install_linux.sh").read_text(encoding="utf-8")
        dockerfile = (ROOT / "Dockerfile").read_text(encoding="utf-8")
        dockerignore = (ROOT / ".dockerignore").read_text(encoding="utf-8")
        bindcraft_py = (ROOT / "bindcraft.py").read_text(encoding="utf-8")

        self.assertIn("third_party/omm_relax/build_omm_relax.sh", install_sh)
        self.assertIn("--print-nvcc", install_sh)
        self.assertIn("--archs=portable", install_sh)
        self.assertIn("AS omm-builder", dockerfile)
        self.assertIn("build_omm_relax.sh --archs=portable --force", dockerfile)
        self.assertIn("COPY --from=omm-builder /omm_build/bin/ /app/third_party/omm_relax/bin/", dockerfile)
        self.assertIn("third_party/omm_relax/bin/", dockerignore)

        # Coordinator must resolve/ensure omm-relax before launch_design_workers in multi-worker mode
        coord_pos = bindcraft_py.index("_coord_relax_mod.resolve_runtime_relax_backends(")
        launch_pos = bindcraft_py.index("_design_workers_mod.launch_design_workers(")
        self.assertLess(coord_pos, launch_pos)

    def test_faspr_essential_pipeline_order_failure_arch_and_abort(self):
        """Verify FASPR is strictly required, runs before omm-relax, rejects bad ELF arch, and aborts cleanly."""
        rb = bindcraft_stdlib.load_stdlib_module(
            "functions.relax_backends", "functions/relax_backends.py", repo_root=ROOT, reload=True
        )
        self.addCleanup(rb.shutdown_omm_relax_workers)

        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            order_log = td_path / "order.log"

            # 1. Host FASPR discovery: bundled x86_64 functions/FASPR skipped on Linux aarch64 & macOS
            # (including PATH aliases to bundled binary), selecting native PATH FASPR instead!
            path_faspr_dir = td_path / "arm_bin"
            path_faspr_dir.mkdir()
            arm_faspr = _write_mock_executable(path_faspr_dir / "FASPR", "import sys; sys.exit(0)\n")
            (path_faspr_dir / "dun2010bbdep.bin").write_bytes(b"ROT")

            clean_faspr_env = {k: v for k, v in os.environ.items() if k != "FASPR_BIN"}
            clean_faspr_env["PATH"] = str(path_faspr_dir)
            with patch.dict(os.environ, clean_faspr_env, clear=True):
                f_arm, d_arm, e_arm = rb.find_faspr_binary(sys_platform="linux", machine="aarch64")
                self.assertEqual((f_arm, os.path.realpath(d_arm), e_arm), (arm_faspr, os.path.realpath(str(path_faspr_dir)), None))
                f_mac, d_mac, e_mac = rb.find_faspr_binary(sys_platform="darwin", machine="arm64")
                self.assertEqual((f_mac, os.path.realpath(d_mac), e_mac), (arm_faspr, os.path.realpath(str(path_faspr_dir)), None))
                f_x86, _d_x86, e_x86 = rb.find_faspr_binary(sys_platform="linux", machine="x86_64")
                self.assertIsNone(e_x86)
                self.assertTrue(str(f_x86).endswith(os.path.join("functions", "FASPR")))

            # PATH alias pointing to bundled functions/FASPR is also skipped on aarch64
            clean_faspr_env["PATH"] = os.path.join(rb._repo_root(), "functions")
            with patch.dict(os.environ, clean_faspr_env, clear=True):
                f_alias, _d_alias, e_alias = rb.find_faspr_binary(sys_platform="linux", machine="aarch64")
                self.assertIsNone(f_alias)
                self.assertIn("x86_64", str(e_alias))

            # Cached default omm-relax binary avoids repeated source hashing / nvidia-smi probes per pose
            rb.clear_relax_binary_caches()
            fake_default_bin = _write_mock_executable(td_path / "omm-relax-cached", "import sys; sys.exit(0)\n")
            probe_calls = {"count": 0}

            def _counting_needs_build(_path):
                probe_calls["count"] += 1
                return False, "up_to_date"

            no_override_env = {k: v for k, v in os.environ.items() if k != "BINDCRAFT_OMM_RELAX_BIN"}
            with patch.dict(os.environ, no_override_env, clear=True), \
                 patch.object(rb, "default_omm_relax_binary_path", return_value=fake_default_bin), \
                 patch.object(rb, "omm_relax_binary_needs_build", side_effect=_counting_needs_build):
                b1 = rb._resolve_cached_omm_relax_binary(None)
                b2 = rb._resolve_cached_omm_relax_binary(None)
                b3 = rb._resolve_cached_omm_relax_binary(None)
                self.assertEqual((b1, b2, b3), (fake_default_bin, fake_default_bin, fake_default_bin))
                self.assertEqual(probe_calls["count"], 1)
            rb.clear_relax_binary_caches()

            # Missing rotamer library must fail require_faspr_binary
            no_rot_dir = td_path / "no_rot"
            no_rot_dir.mkdir()
            orphan_faspr = _write_mock_executable(no_rot_dir / "FASPR", "import sys; sys.exit(0)\n")
            with patch.dict(os.environ, {"FASPR_BIN": orphan_faspr}, clear=False):
                with self.assertRaises(rb.OmmRelaxUnavailableError) as rot_ctx:
                    rb.require_faspr_binary()
                self.assertIn("dun2010bbdep.bin", str(rot_ctx.exception))

            # Missing FASPR under --backend openmm auto falls back cleanly WITHOUT invoking nvcc/require_bin_fn,
            # while explicit --relax-backend omm-cuda fails fast!
            bin_called = []

            def _should_not_compile():
                bin_called.append(True)
                return "/fake/omm-relax"

            with patch.dict(os.environ, {"FASPR_BIN": orphan_faspr}, clear=False):
                r_fb, t_fb, b_fb, n_fb = rb.resolve_runtime_relax_backends(
                    None, None, scoring_backend="openmm", platform="linux",
                    require_bin_fn=_should_not_compile,
                )
                self.assertEqual((r_fb, t_fb, b_fb), ("backend", "backend", None))
                self.assertIsNotNone(n_fb)
                self.assertIn("dun2010bbdep.bin", n_fb)
                self.assertEqual(bin_called, [], "missing FASPR must short-circuit before omm-relax compilation")

                with self.assertRaises(rb.OmmRelaxUnavailableError):
                    rb.resolve_runtime_relax_backends(
                        "omm-cuda", None, scoring_backend="openmm", platform="linux",
                        require_bin_fn=_should_not_compile,
                    )

            # 2. Verify exact order: strip H -> FASPR repack -> omm-relax -> align/restore B-factors -> cleanup
            faspr_dir = td_path / "faspr_ok"
            faspr_dir.mkdir()
            mock_faspr = _write_mock_faspr(
                faspr_dir,
                body=f"""
import os, sys
assert os.path.isfile("dun2010bbdep.bin")
args = sys.argv[1:]
in_p = args[args.index("-i") + 1]
out_p = args[args.index("-o") + 1]
with open({str(order_log)!r}, "a", encoding="utf-8") as lg:
    lg.write("FASPR\\n")
out_lines = ["REMARK FASPR_REPACKED\\n"]
for ln in open(in_p, "r", encoding="utf-8"):
    if ln.startswith("ATOM  ") and len(ln) >= 78 and ln[76:78].strip().upper() == "H":
        sys.stderr.write("unexpected hydrogen in FASPR input\\n")
        sys.exit(7)
    if ln.startswith("ATOM  ") and ln[12:16].strip() == "CB":
        x = float(ln[30:38]) + 0.15
        ln = f"{{ln[:30]}}{{x:8.3f}}{{ln[38:]}}"
    out_lines.append(ln)
open(out_p, "w", encoding="utf-8").writelines(out_lines)
""",
            )
            mock_omm = _write_mock_executable(
                td_path / "mock_omm_check_faspr.py",
                f"""
import json, sys
in_p = [a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--pdb=")][0]
out_p = [a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--out=")][0]
txt = open(in_p, "r", encoding="utf-8").read()
assert "REMARK FASPR_REPACKED" in txt, "omm-relax did not receive FASPR-repacked PDB"
with open({str(order_log)!r}, "a", encoding="utf-8") as lg:
    lg.write("OMM_RELAX\\n")
out_lines = []
for ln in txt.splitlines():
    if ln.startswith("ATOM  ") and len(ln) >= 66:
        an = ln[12:16].strip()
        dx = 0.05 if an == "O" else 0.01
        x = float(ln[30:38]) + dx
        ln = f"{{ln[:30]}}{{x:8.3f}}{{ln[38:60]}}  0.00{{ln[66:]}}"
    out_lines.append(ln)
open(out_p, "w", encoding="utf-8").write("\\n".join(out_lines) + "\\n")
print(json.dumps({{
    "ok": True, "initial_energy": 50.0, "final_energy": -25.0,
    "rmsd": 0.09, "passes": 1, "status": 0, "seconds": 0.01
}}), flush=True)
""",
            )
            src_pdb = td_path / "in.pdb"
            dst_pdb = td_path / "out.pdb"
            src_pdb.write_text(_SAMPLE_PDB, encoding="utf-8")

            with patch.dict(
                os.environ,
                {
                    "FASPR_BIN": mock_faspr,
                    "BINDCRAFT_OMM_RELAX_BIN": mock_omm,
                    "BINDCRAFT_OMM_RELAX_PERSISTENT": "0",
                    "BINDCRAFT_STARTING_PDB": "",
                    "BINDCRAFT_TARGET_CHAINS": "",
                },
                clear=False,
            ):
                meta = rb.omm_relax_single(str(src_pdb), str(dst_pdb))
                self.assertTrue(dst_pdb.is_file())
                self.assertEqual(order_log.read_text(encoding="utf-8").splitlines(), ["FASPR", "OMM_RELAX"])
                self.assertGreaterEqual(meta["faspr_seconds"], 0.0)
                self.assertEqual(meta["faspr_binary"], os.path.abspath(mock_faspr))
                # Original B-factors restored
                self.assertIn("88.50", dst_pdb.read_text(encoding="utf-8"))
                # No leftover .omm_faspr_* temp files
                self.assertEqual(list(td_path.glob(".omm_faspr_*")), [])

            # 3. FASPR non-zero exit must fail fast (never skip FASPR, never publish dst_pdb, clean up temps)
            faspr_fail_dir = td_path / "faspr_fail"
            faspr_fail_dir.mkdir()
            mock_faspr_fail = _write_mock_faspr(
                faspr_fail_dir,
                body="import sys; sys.stderr.write('rotamer boom\\n'); sys.exit(42)\n",
            )
            dst_fail = td_path / "out_fail.pdb"
            with patch.dict(
                os.environ,
                {
                    "FASPR_BIN": mock_faspr_fail,
                    "BINDCRAFT_OMM_RELAX_BIN": mock_omm,
                    "BINDCRAFT_OMM_RELAX_PERSISTENT": "0",
                },
                clear=False,
            ):
                with self.assertRaises(RuntimeError) as f_ctx:
                    rb.omm_relax_single(str(src_pdb), str(dst_fail))
                self.assertIn("exited with code 42", str(f_ctx.exception))
                self.assertFalse(dst_fail.exists())
                self.assertEqual(list(td_path.glob(".omm_faspr_*")), [])

            # 4. Aborting during an in-flight FASPR subprocess kills it immediately and cleans up temps
            faspr_slow_dir = td_path / "faspr_slow"
            faspr_slow_dir.mkdir()
            started_flag = td_path / "faspr_started"
            mock_faspr_slow = _write_mock_faspr(
                faspr_slow_dir,
                body=f"import time; open({str(started_flag)!r}, 'w').write('1'); time.sleep(30)\n",
            )
            aborted_ev = threading.Event()
            tok = "test-faspr-abort-tok"
            dst_abort = td_path / "out_abort.pdb"
            err_box: list[BaseException] = []

            def _run_slow():
                try:
                    rb.omm_relax_single(
                        str(src_pdb),
                        str(dst_abort),
                        binary_path=mock_omm,
                        faspr_path=mock_faspr_slow,
                        persistent=False,
                        _abort_check=aborted_ev.is_set,
                        _abort_token=tok,
                    )
                except BaseException as exc:
                    err_box.append(exc)

            th = threading.Thread(target=_run_slow, daemon=True)
            th.start()
            deadline = time.monotonic() + 5.0
            while not started_flag.exists() and time.monotonic() < deadline:
                time.sleep(0.02)
            self.assertTrue(started_flag.exists(), "slow mock FASPR failed to launch")
            aborted_ev.set()
            rb.abort_omm_relax_workers([mock_omm], abort_token=tok)
            th.join(timeout=5.0)
            self.assertFalse(th.is_alive(), "FASPR abort hung instead of terminating immediately")
            self.assertTrue(err_box and isinstance(err_box[0], rb._OmmWorkerAbortedError), f"unexpected: {err_box!r}")
            self.assertFalse(dst_abort.exists())
            self.assertEqual(list(td_path.glob(".omm_faspr_*")), [])


if __name__ == "__main__":
    unittest.main()
