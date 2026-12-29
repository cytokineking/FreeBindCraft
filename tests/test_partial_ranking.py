from __future__ import annotations

import ast
import copy
import os
from pathlib import Path
import shutil
import tempfile
import time
import unittest
from unittest.mock import Mock
import pandas as pd
import importlib.util
import math
import sys
import bindcraft_stdlib

ROOT = Path(__file__).resolve().parents[1]

source = ast.parse((ROOT / 'functions/generic_utils.py').read_text())

function = next(n for n in source.body if isinstance(n, ast.FunctionDef)
                and n.name == 'check_accepted_designs')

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

class PartialRankingTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.accepted = self.root / 'Accepted'
        self.ranked = self.accepted / 'Ranked'
        self.ranked.mkdir(parents=True)
        self.paths = {'Accepted': str(self.accepted), 'Accepted/Ranked': str(self.ranked),
                      'Trajectory/Animation': 'animations', 'Trajectory/Plots': 'plots'}
        self.labels = ['Design', 'Average_i_pTM', 'Average_ipSAE']
        self.final_labels = ['Rank', *self.labels]
        self.csv = self.root / 'mpnn.csv'
        self.final = self.root / 'final.csv'
        self.target = {'number_of_final_designs': 10, 'binder_name': 'UBQ'}
        self.archive = Mock()
        env = dict(os=os, pd=pd, shutil=shutil, time=time, vprint=lambda *a: None,
                   zip_and_empty_folder=self.archive)
        exec(compile(ast.Module(body=[function], type_ignores=[]),
                     str(ROOT / 'functions/generic_utils.py'), 'exec'), env)
        self.rank = env['check_accepted_designs']

    def populate(self):
        pd.DataFrame([['low', .6, .9], ['high', .9, .6], ['rejected', .99, .99]],
                     columns=self.labels).to_csv(self.csv, index=False)
        for name in ('low', 'high'):
            (self.accepted / f'{name}_model1.pdb').write_text(name)
        (self.ranked / 'stale.pdb').write_text('stale')

    def call(self, **kwargs):
        return self.rank(self.paths, self.csv, self.final_labels, self.final,
                         {'zip_animations': True, 'zip_plots': True},
                         self.target, self.labels, **kwargs)

    def test_partial_ranking_uses_only_accepted_designs_and_preserves_inputs(self):
        self.populate()
        original = copy.deepcopy(self.target)
        self.assertFalse(self.call(finalize=True))
        result = pd.read_csv(self.final)
        self.assertEqual(result['Design'].tolist(), ['high', 'low'])
        self.assertEqual(result['Rank'].tolist(), [1, 2])
        self.assertEqual(sorted(p.name for p in self.ranked.iterdir()),
                         ['1_high_model1.pdb', '2_low_model1.pdb'])
        self.assertEqual((self.ranked / '1_high_model1.pdb').read_text(), 'high')
        self.assertEqual(self.target, original)
        self.assertTrue((self.accepted / 'low_model1.pdb').exists())
        self.archive.assert_not_called()

    def test_requested_metric_and_repeat_finalization_refresh_ranks(self):
        self.populate()
        self.call(finalize=True)
        self.call(finalize=True, rank_by='Average_ipSAE')
        self.assertEqual(pd.read_csv(self.final)['Design'].tolist(), ['low', 'high'])
        self.assertEqual(sorted(p.name for p in self.ranked.iterdir()),
                         ['1_low_model1.pdb', '2_high_model1.pdb'])

    def test_no_accepted_outputs_writes_header_without_reading_missing_mpnn_csv(self):
        (self.ranked / 'stale.pdb').write_text('stale')
        self.assertFalse(self.call(finalize=True))
        self.assertEqual(pd.read_csv(self.final).columns.tolist(), self.final_labels)
        self.assertTrue(pd.read_csv(self.final).empty)
        self.assertEqual(list(self.ranked.iterdir()), [])
        self.archive.assert_not_called()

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

if __name__ == "__main__":
    unittest.main()
