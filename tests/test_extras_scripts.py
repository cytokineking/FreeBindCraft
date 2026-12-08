"""Unit tests for extras analysis, rescoring, and comparison utilities."""
from __future__ import annotations

import ast
import csv
import importlib.util
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock, patch

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import bindcraft_stdlib


def _load(name: str, rel: str):
    return bindcraft_stdlib.load_stdlib_module(name, rel, repo_root=ROOT, reload=True)


def _has_pandas() -> bool:
    return importlib.util.find_spec("pandas") is not None


def _load_production_check_filters():
    """Extract production check_filters() from functions/generic_utils.py without GPU imports."""
    import numpy as np

    src_path = ROOT / "functions/generic_utils.py"
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    fn_node = next(
        node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == "check_filters"
    )
    mod = ast.fix_missing_locations(ast.Module(body=[fn_node], type_ignores=[]))
    ns = {"math": math, "np": np}
    exec(compile(mod, str(src_path), "exec"), ns)
    return ns["check_filters"]


class AnalyzeRejectionsTests(unittest.TestCase):
    def setUp(self):
        if not _has_pandas():
            self.skipTest("pandas not installed in this Python interpreter")
        self.mod = _load("_test_analyze_rejections", "extras/analyze_bindcraft_rejections.py")
        self.contracts = bindcraft_stdlib.load_contracts(repo_root=ROOT)
        self.check_filters = _load_production_check_filters()

    def test_parity_with_production_check_filters_on_unprefixed_missing_and_nonfinite(self):
        import pandas as pd

        filters = {
            "MPNN_score": {"threshold": 1.0, "higher": False},
            "MPNN_seq_recovery": {"threshold": 0.25, "higher": True},
            "Average_pLDDT": {"threshold": 0.80, "higher": True},
            "Average_dG": {"threshold": -10.0, "higher": False},
            "Average_PackStat": {"threshold": 0.65, "higher": True},
            "Average_InterfaceAAs": {
                "K": {"threshold": 3, "higher": False},
                "M": {"threshold": 1, "higher": False},
            },
        }
        active = self.contracts.extract_active_filters(filters)
        self.assertEqual(
            {fs.json_key for fs in active},
            {"MPNN_score", "MPNN_seq_recovery", "Average_pLDDT", "Average_dG", "Average_PackStat", "Average_InterfaceAAs"},
        )

        cases = [
            (
                "all_pass_with_honest_none_missing",
                {
                    "MPNN_score": 0.8,
                    "MPNN_seq_recovery": 0.4,
                    "Average_pLDDT": 0.9,
                    "Average_dG": -15.0,
                    "Average_PackStat": None,
                    "Average_InterfaceAAs": {"K": 1, "M": None},
                },
                set(),
            ),
            (
                "mpnn_score_over_threshold",
                {
                    "MPNN_score": 1.5,
                    "MPNN_seq_recovery": 0.4,
                    "Average_pLDDT": 0.9,
                    "Average_dG": -15.0,
                    "Average_PackStat": None,
                    "Average_InterfaceAAs": {"K": 1, "M": 0},
                },
                {"MPNN_score"},
            ),
            (
                "nan_under_active_lower_bound",
                {
                    "MPNN_score": 0.8,
                    "MPNN_seq_recovery": 0.4,
                    "Average_pLDDT": float("nan"),
                    "Average_dG": -15.0,
                    "Average_PackStat": None,
                    "Average_InterfaceAAs": {"K": 1, "M": 0},
                },
                {"pLDDT"},
            ),
            (
                "pos_inf_under_active_lower_bound",
                {
                    "MPNN_score": 0.8,
                    "MPNN_seq_recovery": 0.4,
                    "Average_pLDDT": float("inf"),
                    "Average_dG": -15.0,
                    "Average_PackStat": None,
                    "Average_InterfaceAAs": {"K": 1, "M": 0},
                },
                {"pLDDT"},
            ),
            (
                "neg_inf_under_active_upper_bound",
                {
                    "MPNN_score": 0.8,
                    "MPNN_seq_recovery": 0.4,
                    "Average_pLDDT": 0.9,
                    "Average_dG": float("-inf"),
                    "Average_PackStat": None,
                    "Average_InterfaceAAs": {"K": 1, "M": 0},
                },
                {"dG"},
            ),
            (
                "empty_string_missing_parity",
                {
                    "MPNN_score": "",
                    "MPNN_seq_recovery": 0.4,
                    "Average_pLDDT": 0.9,
                    "Average_dG": -15.0,
                    "Average_PackStat": "",
                    "Average_InterfaceAAs": "",
                },
                set(),
            ),
            (
                "empty_string_inside_interface_aas_parity",
                {
                    "MPNN_score": 0.8,
                    "MPNN_seq_recovery": 0.4,
                    "Average_pLDDT": 0.9,
                    "Average_dG": -15.0,
                    "Average_PackStat": None,
                    "Average_InterfaceAAs": {"K": 1, "M": ""},
                },
                set(),
            ),
            (
                "nan_in_interface_aas",
                {
                    "MPNN_score": 0.8,
                    "MPNN_seq_recovery": 0.4,
                    "Average_pLDDT": 0.9,
                    "Average_dG": -15.0,
                    "Average_PackStat": None,
                    "Average_InterfaceAAs": {"K": float("nan"), "M": 0},
                },
                {"InterfaceAAs_K"},
            ),
        ]

        for name, row_dict, expected_bases in cases:
            with self.subTest(case=name):
                labels = list(row_dict.keys())
                values = [row_dict[k] for k in labels]
                prod_res = self.check_filters(values, labels, filters)
                if prod_res is True:
                    prod_bases = set()
                else:
                    prod_bases = set()
                    for unmet in prod_res:
                        if "_InterfaceAAs_" in unmet:
                            prod_bases.add("InterfaceAAs_" + unmet.split("_InterfaceAAs_", 1)[1])
                        else:
                            _, base = self.contracts.key_prefix_and_base(unmet)
                            prod_bases.add(base or unmet)
                self.assertEqual(prod_bases, expected_bases)

                # Exercise analyzer on both dict and object-dtype Series
                self.assertEqual(self.mod.evaluate_row_against_filters(row_dict, active), prod_bases)
                self.assertEqual(
                    self.mod.evaluate_row_against_filters(pd.Series(row_dict, dtype=object), active),
                    prod_bases,
                )

    def test_default_mode_resolves_settings_filters_and_distinguishes_empty_vs_nonfinite_csv_cells(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = Path(tmp) / "run_a"
            out_dir = Path(tmp) / "out"
            run_dir.mkdir()
            mpnn_rows = [
                {
                    "Design": "D_pass",
                    "Sequence": "AAAA",
                    "Average_i_pTM": "0.70",
                    "Average_pLDDT": "0.90",
                    "1_pLDDT": "0.90",
                    "Average_dG": "-25.0",
                    "Average_PackStat": "",  # honest missing None in CSV -> must skip!
                    "Average_InterfaceAAs": "{'K': 1, 'M': 0}",
                    "Filters": "default_filters",
                },
                {
                    "Design": "D_pyro_only",
                    "Sequence": "BBBB",
                    "Average_i_pTM": "0.85",
                    "Average_pLDDT": "0.90",
                    "1_pLDDT": "0.90",
                    "Average_dG": "5.0",
                    "Average_PackStat": "",
                    "Average_InterfaceAAs": "{'K': 1, 'M': 0}",
                    "Filters": "default_filters",
                },
                {
                    "Design": "D_af2_fail",
                    "Sequence": "CCCC",
                    "Average_i_pTM": "0.95",
                    "Average_pLDDT": "0.90",
                    "1_pLDDT": "0.50",
                    "Average_dG": "-20.0",
                    "Average_PackStat": "",
                    "Average_InterfaceAAs": "{'K': 1, 'M': 0}",
                    "Filters": "default_filters",
                },
                {
                    "Design": "D_nonfinite",
                    "Sequence": "DDDD",
                    "Average_i_pTM": "0.80",
                    "Average_pLDDT": "inf",  # nonfinite under active lower bound -> must reject!
                    "1_pLDDT": "0.90",
                    "Average_dG": "-20.0",
                    "Average_PackStat": "",
                    "Average_InterfaceAAs": "{'K': 1, 'M': 0}",
                    "Filters": "default_filters",
                },
            ]
            with (run_dir / "mpnn_design_stats.csv").open("w", newline="", encoding="utf-8") as fh:
                writer = csv.DictWriter(fh, fieldnames=list(mpnn_rows[0].keys()))
                writer.writeheader()
                writer.writerows(mpnn_rows)

            with (run_dir / "final_design_stats.csv").open("w", newline="", encoding="utf-8") as fh:
                writer = csv.DictWriter(fh, fieldnames=["Rank", "Design", "Average_i_pTM"])
                writer.writeheader()
                writer.writerow({"Rank": 1, "Design": "D_pass", "Average_i_pTM": 0.70})

            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "extras/analyze_bindcraft_rejections.py"),
                    "--input-dir",
                    str(run_dir),
                    "--filter-mode",
                    "default",
                    "--output-dir",
                    str(out_dir),
                ],
                cwd=tmp,
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)

            with (out_dir / "annotated_rejections.csv").open("r", encoding="utf-8") as fh:
                ann_rows = {r["design_name"]: r for r in csv.DictReader(fh)}
            self.assertEqual(set(ann_rows.keys()), {"D_pyro_only", "D_af2_fail", "D_nonfinite"})
            self.assertEqual(ann_rows["D_pyro_only"]["pyrosetta_only"], "1")
            self.assertEqual(ann_rows["D_pyro_only"]["hypothetical_rank"], "1.0")
            self.assertEqual(ann_rows["D_af2_fail"]["pyrosetta_only"], "0")
            self.assertEqual(ann_rows["D_af2_fail"]["pLDDT"], "1")
            self.assertEqual(ann_rows["D_nonfinite"]["pLDDT"], "1")

    def test_serialized_nan_inf_in_unfiltered_interface_aa_does_not_false_reject_other_aas(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = Path(tmp) / "run_aa"
            out_dir = Path(tmp) / "out_aa"
            run_dir.mkdir()
            custom_filters = Path(tmp) / "m_only.json"
            custom_filters.write_text(
                json.dumps({
                    "Average_InterfaceAAs": {
                        "K": {"threshold": None, "higher": False},
                        "M": {"threshold": 1, "higher": False},
                    }
                }),
                encoding="utf-8",
            )
            mpnn_rows = [
                {"Design": "D_nan_k", "Sequence": "AAAA", "Average_i_pTM": "0.8", "Average_InterfaceAAs": str({"K": float("nan"), "M": 0})},
                {"Design": "D_inf_k", "Sequence": "BBBB", "Average_i_pTM": "0.8", "Average_InterfaceAAs": str({"K": float("inf"), "M": 0})},
                {"Design": "D_ninf_k", "Sequence": "CCCC", "Average_i_pTM": "0.8", "Average_InterfaceAAs": str({"K": float("-inf"), "M": 0})},
                {"Design": "D_list_k", "Sequence": "EEEE", "Average_i_pTM": "0.8", "Average_InterfaceAAs": str({"K": [], "M": 0})},
                {"Design": "D_bad_m", "Sequence": "DDDD", "Average_i_pTM": "0.8", "Average_InterfaceAAs": str({"K": float("nan"), "M": 2})},
            ]
            with (run_dir / "mpnn_design_stats.csv").open("w", newline="", encoding="utf-8") as fh:
                writer = csv.DictWriter(fh, fieldnames=list(mpnn_rows[0].keys()))
                writer.writeheader()
                writer.writerows(mpnn_rows)

            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "extras/analyze_bindcraft_rejections.py"),
                    "--input-dir",
                    str(run_dir),
                    "--filter-mode",
                    "custom",
                    "--filters-path",
                    str(custom_filters),
                    "--output-dir",
                    str(out_dir),
                ],
                cwd=tmp,
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            with (out_dir / "annotated_rejections.csv").open("r", encoding="utf-8") as fh:
                ann_rows = {r["design_name"]: r for r in csv.DictReader(fh)}
            # Only D_bad_m failed M <= 1; D_nan_k, D_inf_k, D_ninf_k must all be accepted!
            self.assertEqual(set(ann_rows.keys()), {"D_bad_m"})
            self.assertEqual(ann_rows["D_bad_m"]["InterfaceAAs_M"], "1")


class LazyPyRosettaExtrasTests(unittest.TestCase):
    def setUp(self):
        if not _has_pandas():
            self.skipTest("pandas not installed in this Python interpreter")

    def _run_lazy_init_check(self, rel_path: str):
        fake_pr = MagicMock()
        fake_pr_utils = types.ModuleType("functions.pyrosetta_utils")
        fake_pr_utils.PYROSETTA_AVAILABLE = True
        fake_pr_utils.pr = None
        fake_pr_utils.load_pyrosetta = MagicMock(return_value=fake_pr)
        fake_pr_utils.score_interface = MagicMock()
        fake_pr_utils.pr_relax = MagicMock()

        fake_bio = types.ModuleType("functions.biopython_utils")
        fake_bio.calculate_clash_score = MagicMock(return_value=0)

        fake_alt = types.ModuleType("functions.pr_alternative_utils")
        fake_alt.pr_alternative_score_interface = MagicMock()

        fake_pkg = types.ModuleType("functions")
        fake_pkg.__path__ = [str(ROOT / "functions")]
        fake_pkg.pr_alternative_utils = fake_alt
        fake_pkg.pyrosetta_utils = fake_pr_utils
        fake_pkg.biopython_utils = fake_bio

        contracts_mod = bindcraft_stdlib.load_contracts(repo_root=ROOT)

        patched_modules = {
            "functions": fake_pkg,
            "functions.contracts": contracts_mod,
            "functions.pyrosetta_utils": fake_pr_utils,
            "functions.biopython_utils": fake_bio,
            "functions.pr_alternative_utils": fake_alt,
        }
        with patch.dict(sys.modules, patched_modules):
            mod = _load(f"_test_lazy_{Path(rel_path).stem}", rel_path)
            ok = mod.try_init_pyrosetta("/tmp/DAlphaBall.gcc", verbose=False)
            self.assertTrue(ok, f"{rel_path} failed to initialize lazy PyRosetta")
            fake_pr_utils.load_pyrosetta.assert_called_once()
            fake_pr.init.assert_called_once()
            return mod

    def test_all_three_pyrosetta_extras_use_lazy_loader(self):
        self._run_lazy_init_check("extras/compare_interface_metrics_all.py")
        self._run_lazy_init_check("extras/compare_pyrosetta_bypass_scores.py")
        rescore_mod = self._run_lazy_init_check("extras/rescore_accepted_with_rosetta.py")

        self.assertIn("ipSAE", rescore_mod.CORE_LABELS)
        self.assertEqual(
            rescore_mod.parse_filename_design_and_model("3_PDL1_l66_s627125_mpnn8_model2.pdb"),
            ("PDL1_l66_s627125_mpnn8", 2),
        )
        self.assertEqual(
            rescore_mod.parse_filename_design_and_model("PDL1_l66_s627125_mpnn8_model1.pdb"),
            ("PDL1_l66_s627125_mpnn8", 1),
        )
        with tempfile.TemporaryDirectory() as tmp:
            old_cwd = os.getcwd()
            try:
                os.chdir(tmp)
                loaded = rescore_mod.load_filters_json_for_mode("default", None)
                self.assertIn("Average_pLDDT", loaded)
            finally:
                os.chdir(old_cwd)

    def test_compare_pyrosetta_bypass_no_pyrosetta_executes_cli_and_writes_csv(self):
        mod = self._run_lazy_init_check("extras/compare_pyrosetta_bypass_scores.py")
        with tempfile.TemporaryDirectory() as tmp:
            pdb_dir = Path(tmp) / "pdbs"
            pdb_dir.mkdir()
            (pdb_dir / "design_1.pdb").write_text("END\n", encoding="utf-8")
            out_csv = Path(tmp) / "out.csv"

            seen_calls = []

            def fake_score(pdb_path, binder_chain="B", enable_pyrosetta=False, dalphaball_path=None, verbose=True):
                seen_calls.append((Path(pdb_path).name, binder_chain, enable_pyrosetta, dalphaball_path))
                return {"pdb": Path(pdb_path).name, "enable_pyrosetta": enable_pyrosetta}

            with (
                patch.object(mod, "ensure_binaries_executable"),
                patch.object(mod, "score_one_pdb", side_effect=fake_score),
                patch.object(
                    sys,
                    "argv",
                    [
                        "compare_pyrosetta_bypass_scores.py",
                        "--pdb-dir",
                        str(pdb_dir),
                        "--output",
                        str(out_csv),
                        "--no-pyrosetta",
                        "--workers",
                        "1",
                    ],
                ),
            ):
                mod.main()

            self.assertEqual(seen_calls, [("design_1.pdb", "B", False, None)])
            self.assertTrue(out_csv.is_file())
            with out_csv.open("r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["pdb"], "design_1.pdb")


if __name__ == "__main__":
    unittest.main()
