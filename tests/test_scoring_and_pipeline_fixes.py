from __future__ import annotations

import copy
import csv
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import warnings
import numpy as np
from Bio.PDB import PDBIO, PDBParser
import importlib
import importlib.util
import types
import bindcraft_stdlib
import math
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from functions import biopython_utils
from functions import campaign_state
from functions import generic_utils
from functions import pr_alternative_utils as alt
from functions.biopython_utils import _run_dssp
from functions import biopython_utils as bpu
from functions import scoring_cache as sc

ROOT = Path(__file__).resolve().parents[1]

EXAMPLE_UBQ = ROOT / "example" / "ubiquitin_1ubq.pdb"

def _make_mini_complex_pdb(
    out_path: Path,
    *,
    target_chain: str = "A",
    binder_chain: str = "B",
    target_residues=(1, 2, 3, 4, 5, 6),
    binder_residues=(1, 2, 3, 4, 5),
    binder_shift=(6.5, 0.0, 0.0),
    target_bfactor_offset: float = 0.0,
) -> Path:
    """Build a tiny real-geometry 2-chain complex PDB from ubiquitin_1ubq.pdb."""
    parser = PDBParser(QUIET=True)
    src = parser.get_structure("ubq", str(EXAMPLE_UBQ))
    src_chain = src[0]["A"]

    from Bio.PDB import Chain, Model, Structure

    struct = Structure.Structure("mini")
    model = Model.Model(0)

    t_chain = Chain.Chain(target_chain)
    for new_idx, src_resseq in enumerate(target_residues, start=1):
        res = copy.deepcopy(src_chain[(" ", src_resseq, " ")])
        res.detach_parent()
        res.id = (" ", new_idx, " ")
        for atom in res:
            if target_bfactor_offset:
                atom.set_bfactor(round(target_bfactor_offset + new_idx * 1.5, 2))
        t_chain.add(res)
    model.add(t_chain)

    b_chain = Chain.Chain(binder_chain)
    shift_vec = np.array(binder_shift, dtype=float)
    for new_idx, src_resseq in enumerate(binder_residues, start=1):
        res = copy.deepcopy(src_chain[(" ", src_resseq, " ")])
        res.detach_parent()
        res.id = (" ", new_idx, " ")
        for atom in res:
            atom.set_coord(atom.get_coord() + shift_vec)
            atom.set_bfactor(round(80.0 + new_idx, 2))
        b_chain.add(res)
    model.add(b_chain)

    struct.add(model)
    io_writer = PDBIO()
    io_writer.set_structure(struct)
    io_writer.save(str(out_path))
    return out_path

PROBE = 'parse error at line 1: This file does not seem to be an mmCIF file\n'

DSSP_SOURCE = importlib.import_module('Bio.PDB.DSSP').__file__

contracts = bindcraft_stdlib.load_contracts(repo_root=ROOT)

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

def _ref_unaligned_rmsd(ref_pdb, aln_pdb, ref_cid, aln_cid):
    parser = PDBParser(QUIET=True)
    s_ref = parser.get_structure("ref", ref_pdb)[0][ref_cid.split(",")[0]]
    s_aln = parser.get_structure("aln", aln_pdb)[0][aln_cid.split(",")[0]]
    a_ref = [r["CA"] for r in s_ref if is_aa(r) and "CA" in r]
    a_aln = [r["CA"] for r in s_aln if is_aa(r) and "CA" in r]
    n = min(len(a_ref), len(a_aln))
    if n == 0:
        return None
    sq = 0.0
    for ra, aa in zip(a_ref[:n], a_aln[:n]):
        sq += sum((ra.coord - aa.coord) ** 2)
    return round(math.sqrt(sq / n), 2)

class TestGenericUtilsAveragesAndFilters(unittest.TestCase):
    def test_calculate_averages_handles_none_nan_ipsae_4dp_and_interface_aas_none(self):
        stats = {
            1: {
                "pLDDT": 0.85,
                "ipSAE": 0.75124,
                "ShapeComplementarity": 0.72,
                "PackStat": None,
                "dG": float("nan"),
                "InterfaceAAs": {"A": 2, "L": 4},
            },
            2: {
                "pLDDT": 0.90,
                "ipSAE": 0.76128,
                "ShapeComplementarity": None,
                "PackStat": None,
                "dG": float("inf"),
                "InterfaceAAs": None,
            },
            3: {
                "pLDDT": float("nan"),
                "ipSAE": None,
                "ShapeComplementarity": float("nan"),
                "PackStat": None,
                "dG": -12.0,
                "InterfaceAAs": {"A": 4, "L": 6},
            },
        }
        avg = generic_utils.calculate_averages(stats, handle_aa=True)
        # pLDDT averages only valid finite models (1 and 2): (0.85 + 0.90) / 2 = 0.875 -> 0.88
        self.assertEqual(avg["pLDDT"], 0.88)
        # ipSAE keeps 4 decimal places across valid models (1 and 2): (0.75124 + 0.76128) / 2 = 0.75626 -> 0.7563
        self.assertEqual(avg["ipSAE"], 0.7563)
        # ShapeComplementarity averages only model 1 (not divided by 3 or treating None as 0!)
        self.assertEqual(avg["ShapeComplementarity"], 0.72)
        # PackStat has 0 valid values -> honest None, not 0.0
        self.assertIsNone(avg["PackStat"])
        # dG ignores NaN and inf, averages only model 3
        self.assertEqual(avg["dG"], -12.0)
        # InterfaceAAs averages across 2 valid dict models (models 1 and 3), ignoring model 2's None
        self.assertEqual(avg["InterfaceAAs"], {"A": 3.0, "L": 5.0})

    def test_check_filters_skips_none_and_rejects_nan_and_inf(self):
        labels = [
            "Average_pLDDT",
            "Average_PackStat",
            "Average_ShapeComplementarity",
            "Average_dG",
            "Average_InterfaceAAs",
            "1_pLDDT",
            "3_pLDDT",
        ]
        filters = {
            "Average_pLDDT": {"threshold": 0.80, "higher": True},
            "Average_PackStat": {"threshold": 0.50, "higher": True},
            "Average_ShapeComplementarity": {"threshold": 0.60, "higher": True},
            "Average_dG": {"threshold": 0.0, "higher": False},
            "Average_InterfaceAAs": {
                "K": {"threshold": 3, "higher": False},
                "M": {"threshold": None, "higher": False},
            },
            "1_pLDDT": {"threshold": 0.80, "higher": True},
            "3_pLDDT": {"threshold": 0.80, "higher": True},
        }

        # Honest None values (PackStat, sc-rs failure ShapeComplementarity, unrun model 3) are skipped -> PASS
        data_with_nones = [0.85, None, None, -15.0, {"K": 1, "M": float("nan")}, 0.85, None]
        self.assertIs(generic_utils.check_filters(data_with_nones, labels, filters), True)

        # NaN and inf with active thresholds MUST be rejected (in both scalar and InterfaceAAs)
        data_with_nonfinite = [
            float("nan"),
            None,
            float("-inf"),
            np.float64("nan"),
            {"K": float("nan"), "M": float("nan")},
            float("inf"),
            None,
        ]
        unmet = generic_utils.check_filters(data_with_nonfinite, labels, filters)
        self.assertIsInstance(unmet, list)
        self.assertIn("Average_pLDDT", unmet)
        self.assertIn("Average_ShapeComplementarity", unmet)
        self.assertIn("Average_dG", unmet)
        self.assertIn("Average_InterfaceAAs_K", unmet)
        self.assertNotIn("Average_InterfaceAAs_M", unmet)  # threshold is None
        self.assertIn("1_pLDDT", unmet)
        self.assertNotIn("Average_PackStat", unmet)
        self.assertNotIn("3_pLDDT", unmet)

class TestOpenMMAndAlternativeScoring(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tmp_path = Path(self.tmp.name)

    def test_sc_rs_failure_modes_return_none_never_070(self):
        complex_pdb = _make_mini_complex_pdb(self.tmp_path / "sc_modes.pdb")

        # 1. Missing binary
        with patch.object(alt.shutil, "which", return_value=None), \
             patch.object(alt.os.path, "isfile", return_value=False), \
             patch.dict(os.environ, {"SC_RS_BIN": "", "SC_BIN": ""}):
            self.assertIsNone(alt._calculate_shape_complementarity(str(complex_pdb)))

        # 2. Timeout
        fake_sc = self.tmp_path / "fake_sc.sh"
        fake_sc.write_text("#!/bin/sh\necho '{\"sc\": 0.5}'\n", encoding="utf-8")
        fake_sc.chmod(fake_sc.stat().st_mode | stat.S_IXUSR)
        with patch.dict(os.environ, {"SC_RS_BIN": str(fake_sc)}), \
             patch.object(alt.subprocess, "run", side_effect=subprocess.TimeoutExpired(cmd=["sc"], timeout=1)):
            self.assertIsNone(alt._calculate_shape_complementarity(str(complex_pdb)))

        # 3. Invalid JSON / NaN
        bad_proc = SimpleNamespace(stdout='{"sc": "not-a-number"}')
        with patch.dict(os.environ, {"SC_RS_BIN": str(fake_sc)}), \
             patch.object(alt.subprocess, "run", return_value=bad_proc):
            self.assertIsNone(alt._calculate_shape_complementarity(str(complex_pdb)))

        nan_proc = SimpleNamespace(stdout='{"sc": NaN}')
        with patch.dict(os.environ, {"SC_RS_BIN": str(fake_sc)}), \
             patch.object(alt.subprocess, "run", return_value=nan_proc):
            self.assertIsNone(alt._calculate_shape_complementarity(str(complex_pdb)))

        # 4. Valid score still parses cleanly
        ok_proc = SimpleNamespace(stdout='{"sc": 0.642}')
        with patch.dict(os.environ, {"SC_RS_BIN": str(fake_sc)}), \
             patch.object(alt.subprocess, "run", return_value=ok_proc):
            self.assertAlmostEqual(alt._calculate_shape_complementarity(str(complex_pdb)), 0.642)

class TestBiopythonUtilsGuardsAndInterface(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tmp_path = Path(self.tmp.name)

    def test_multichain_target_ac_vs_binder_b_consistent_across_hotspot_biopython_and_freesasa(self):
        """Multi-chain target A+C vs binder B: hotspot_residues, Biopython SASA, and FreeSASA all include both A and C."""
        from Bio.PDB import Chain, Model, Structure

        src = PDBParser(QUIET=True).get_structure("ubq", str(EXAMPLE_UBQ))[0]["A"]
        multi_pdb = self.tmp_path / "target_ac_binder_b.pdb"
        struct = Structure.Structure("ac_b")
        model = Model.Model(0)

        # Chain A sits near binder residues 1-2; Chain C sits near binder residues 4-5 (far from A)
        chain_a = Chain.Chain("A")
        for idx, rs in enumerate((1, 2), start=1):
            r = copy.deepcopy(src[(" ", rs, " ")])
            r.detach_parent()
            r.id = (" ", idx, " ")
            chain_a.add(r)
        model.add(chain_a)

        chain_c = Chain.Chain("C")
        for idx, rs in enumerate((5, 6), start=1):
            r = copy.deepcopy(src[(" ", rs, " ")])
            r.detach_parent()
            r.id = (" ", idx, " ")
            chain_c.add(r)
        model.add(chain_c)

        chain_b = Chain.Chain("B")
        shift = np.array([5.5, 0.0, 0.0], dtype=float)
        for idx, rs in enumerate((1, 2, 3, 4, 5, 6), start=1):
            r = copy.deepcopy(src[(" ", rs, " ")])
            r.detach_parent()
            r.id = (" ", idx, " ")
            for a in r:
                a.set_coord(a.get_coord() + shift)
            chain_b.add(r)
        model.add(chain_b)

        struct.add(model)
        io_w = PDBIO()
        io_w.set_structure(struct)
        io_w.save(str(multi_pdb))

        self.assertEqual(biopython_utils.resolve_target_chains(["A", "C", "B"], "B", None), ["A", "C"])
        self.assertEqual(biopython_utils.resolve_target_chains(["A", "C", "B"], "B", "A,C"), ["A", "C"])
        self.assertEqual(biopython_utils.resolve_target_chains(["A", "C", "B"], "B", ["C", "A"]), ["C", "A"])

        # hotspot_residues default (target_chain=None) must match explicit "A,C" and include contacts from BOTH A and C
        hs_default = biopython_utils.hotspot_residues(str(multi_pdb), binder_chain="B", atom_distance_cutoff=6.5)
        hs_ac = biopython_utils.hotspot_residues(str(multi_pdb), binder_chain="B", atom_distance_cutoff=6.5, target_chain="A,C")
        hs_a_only = biopython_utils.hotspot_residues(str(multi_pdb), binder_chain="B", atom_distance_cutoff=6.5, target_chain="A")
        hs_c_only = biopython_utils.hotspot_residues(str(multi_pdb), binder_chain="B", atom_distance_cutoff=6.5, target_chain="C")
        self.assertEqual(hs_default, hs_ac)
        self.assertTrue(len(hs_a_only) > 0 and len(hs_c_only) > 0)
        self.assertEqual(set(hs_default.keys()), set(hs_a_only.keys()) | set(hs_c_only.keys()))
        self.assertGreater(len(hs_default), len(hs_a_only))

        # Biopython SASA default (None) matches explicit "A,C" and includes BOTH A and C (strictly larger than A alone)
        bp_default = alt._compute_sasa_metrics(str(multi_pdb), binder_chain="B")
        bp_ac = alt._compute_sasa_metrics(str(multi_pdb), binder_chain="B", target_chain="A,C")
        bp_a = alt._compute_sasa_metrics(str(multi_pdb), binder_chain="B", target_chain="A")
        for x, y in zip(bp_default, bp_ac):
            self.assertAlmostEqual(x, y, places=6)
        self.assertGreater(bp_default[3], bp_a[3] + 100.0)  # target_sasa_in_complex includes C
        self.assertGreater(bp_default[4], bp_a[4] + 100.0)  # target_sasa_monomer includes C

        # FreeSASA default (None) matches explicit "A,C" and includes BOTH A and C (strictly larger than A alone)
        if alt._HAS_FREESASA:
            fs_default = alt._compute_sasa_metrics_with_freesasa(str(multi_pdb), binder_chain="B")
            fs_ac = alt._compute_sasa_metrics_with_freesasa(str(multi_pdb), binder_chain="B", target_chain="A,C")
            fs_a = alt._compute_sasa_metrics_with_freesasa(str(multi_pdb), binder_chain="B", target_chain="A")
            for x, y in zip(fs_default, fs_ac):
                self.assertAlmostEqual(x, y, places=6)
            self.assertGreater(fs_default[3], fs_a[3] + 100.0)
            self.assertGreater(fs_default[4], fs_a[4] + 100.0)

class TestFilterPresetsAndCampaignStateCsv(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tmp_path = Path(self.tmp.name)

    def test_tail_repair_preserves_valid_row_with_quoted_newline_and_trims_torn_quoted_newline_cleanly(self):
        """P0 Bug 2a: quoted newline in final row without trailing \\n must NOT be split or swallow next append."""
        quoted_valid = self.tmp_path / "quoted_valid.csv"
        quoted_valid.write_bytes(
            b'Design,Notes,pLDDT\n'
            b'D1,"first\nsecond",0.85\n'
            b'D2,"note line A\nnote line B",0.90'
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            campaign_state.locked_append_csv_row(
                quoted_valid, ["D3", "clean", "0.95"], columns=["Design", "Notes", "pLDDT"]
            )
        self.assertEqual(len(caught), 0, msg="Valid quoted-newline final row must NOT trigger truncation warning")
        with quoted_valid.open("r", encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(
            rows,
            [
                {"Design": "D1", "Notes": "first\nsecond", "pLDDT": "0.85"},
                {"Design": "D2", "Notes": "note line A\nnote line B", "pLDDT": "0.90"},
                {"Design": "D3", "Notes": "clean", "pLDDT": "0.95"},
            ],
        )

        # Genuinely torn row cut inside a quoted multi-line field: MUST truncate at start of D2, NOT at inner \n
        quoted_torn = self.tmp_path / "quoted_torn.csv"
        quoted_torn.write_bytes(
            b'Design,Notes,pLDDT\n'
            b'D1,"first\nsecond",0.85\n'
            b'D2,"torn line A\ntorn line B'
        )
        with self.assertWarns(RuntimeWarning):
            campaign_state.locked_append_csv_row(
                quoted_torn, ["D3", "after", "0.91"], columns=["Design", "Notes", "pLDDT"]
            )
        with quoted_torn.open("r", encoding="utf-8", newline="") as f:
            rows_torn = list(csv.DictReader(f))
        self.assertEqual(
            rows_torn,
            [
                {"Design": "D1", "Notes": "first\nsecond", "pLDDT": "0.85"},
                {"Design": "D3", "Notes": "after", "pLDDT": "0.91"},
            ],
        )

    def test_csv_migration_wider_row_under_legacy_header_creates_backup_and_zero_data_loss(self):
        """P0 Bug 2b: wider row under legacy header creates .pre_migration.<ts>.bak and maps values accurately."""
        # Case 1: newer 4-col row (with ipSAE) appended to a 3-col legacy header missing ipSAE
        legacy_csv = self.tmp_path / "legacy_ipsae.csv"
        original_bytes = (
            b"Design,i_pAE,i_pLDDT\n"
            b"D1,0.20,0.90\n"
            b"D2,0.18,0.7512,0.92\n"
        )
        legacy_csv.write_bytes(original_bytes)
        required = ["Design", "i_pAE", "ipSAE", "i_pLDDT"]

        with self.assertWarnsRegex(RuntimeWarning, "pre-migration backup"):
            migrated = campaign_state.locked_migrate_csv_columns(legacy_csv, required)
        self.assertTrue(migrated)
        # Idempotent on second call
        self.assertFalse(campaign_state.locked_migrate_csv_columns(legacy_csv, required))

        backups = list(self.tmp_path.glob("legacy_ipsae.csv.pre_migration.*.bak"))
        self.assertEqual(len(backups), 1)
        self.assertEqual(backups[0].read_bytes(), original_bytes)

        with legacy_csv.open("r", encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(
            rows,
            [
                {"Design": "D1", "i_pAE": "0.20", "ipSAE": "", "i_pLDDT": "0.90"},
                {"Design": "D2", "i_pAE": "0.18", "ipSAE": "0.7512", "i_pLDDT": "0.92"},
            ],
        )

        # Case 2: unmatched wider overflow row preserves extra fields in _extra_col_* + backup
        overflow_csv = self.tmp_path / "overflow.csv"
        overflow_bytes = b"Design,pLDDT\nD1,0.85,extra_a,extra_b\n"
        overflow_csv.write_bytes(overflow_bytes)
        with self.assertWarnsRegex(RuntimeWarning, "pre-migration backup"):
            self.assertTrue(campaign_state.locked_migrate_csv_columns(overflow_csv, ["Design", "pLDDT"]))
        self.assertFalse(campaign_state.locked_migrate_csv_columns(overflow_csv, ["Design", "pLDDT"]))
        with overflow_csv.open("r", encoding="utf-8", newline="") as f:
            ov_rows = list(csv.DictReader(f))
        self.assertEqual(
            ov_rows,
            [{"Design": "D1", "pLDDT": "0.85", "_extra_col_1": "extra_a", "_extra_col_2": "extra_b"}],
        )

class DsspWarningTest(unittest.TestCase):
    def run_case(self, message, result, filename='input.pdb', fail=False):
        def calculate(*args, **kwargs):
            warnings.warn_explicit(message, UserWarning, DSSP_SOURCE, 199)
            if fail:
                raise RuntimeError('DSSP failed to produce an output')
            return result
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter('always')
            with patch('functions.biopython_utils.DSSP', side_effect=calculate):
                if fail:
                    with self.assertRaisesRegex(RuntimeError, 'failed to produce'):
                        _run_dssp(None, filename, 'mkdssp')
                else:
                    self.assertIs(_run_dssp(None, filename, 'mkdssp'), result)
        return [str(notice.message) for notice in captured]

    def test_suppresses_only_successful_pdb_probe(self):
        self.assertEqual(self.run_case(PROBE, {'residue': 'H'}), [])

    def test_preserves_failed_and_empty_results(self):
        self.assertEqual(self.run_case(PROBE, None, fail=True), [PROBE])
        self.assertEqual(self.run_case(PROBE, {}), [PROBE])

    def test_preserves_other_diagnostics_and_mmcif_errors(self):
        combined = PROBE + 'Another DSSP problem\n'
        self.assertEqual(self.run_case(combined, {'residue': 'H'}), [combined])
        self.assertEqual(self.run_case(PROBE, {'residue': 'H'}, 'input.cif'), [PROBE])

class TestDsspContentHashedCache(unittest.TestCase):
    def setUp(self):
        self.bpu = _load_biopython_utils_isolated()
        if self.bpu is None:
            self.skipTest("Bio/numpy/scipy not installed in this Python interpreter")
        self.bpu.clear_dssp_cache()
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.addCleanup(self.bpu.clear_dssp_cache)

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

class TestW4ScoringCpuCleanup(unittest.TestCase):
    def setUp(self):
        bpu.clear_dssp_cache()
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.addCleanup(bpu.clear_dssp_cache)
        self.tmp_path = Path(self.tmp.name)

    def test_unaligned_rmsd_exact_threshold_rounding_parity(self):
        """MUST-FIX #4: Cached biopython_unaligned_rmsd must match stock BioPython on 3.51 / 6.01 boundaries."""
        src_chain = PDBParser(QUIET=True).get_structure("u", str(EXAMPLE_UBQ))[0]["A"]
        base_ca = np.round(
            np.array([r["CA"].coord for r in src_chain if is_aa(r) and "CA" in r][:70], dtype=np.float32),
            3,
        ).astype(np.float32)

        def _write_ca_pdb(path: Path, coords: np.ndarray) -> Path:
            lines = []
            for idx, (x, y, z) in enumerate(coords, start=1):
                lines.append(
                    f"ATOM  {idx:5d}  CA  ALA B{idx:4d}    "
                    f"{float(x):8.3f}{float(y):8.3f}{float(z):8.3f}  1.00 80.00           C  \n"
                )
            lines.append("TER\nEND\n")
            path.write_text("".join(lines), encoding="utf-8")
            return path

        ref_pdb = _write_ca_pdb(self.tmp_path / "rmsd_ref_70.pdb", base_ca)
        for target_val, expected_rmsd, broken_f64_rmsd in (
            (3.505, 3.51, 3.50),
            (6.005, 6.01, 6.00),
        ):
            rng = np.random.default_rng(12345)
            cand_coords = None
            for _ in range(5000):
                dx = rng.normal(0.0, target_val / math.sqrt(3.0), size=(70, 3))
                scale = target_val / math.sqrt(float(np.mean(np.sum(dx * dx, axis=1))))
                cand = np.round(base_ca + dx * scale, 3).astype(np.float32)
                sq_leg = 0.0
                for rc, ac in zip(base_ca, cand):
                    sq_leg += sum((rc - ac) ** 2)
                r_leg = round(math.sqrt(sq_leg / 70), 2)
                diff = base_ca - cand
                r_f64 = round(math.sqrt(float(np.sum((diff * diff).astype(np.float64))) / 70), 2)
                if r_leg == expected_rmsd and r_f64 == broken_f64_rmsd:
                    cand_coords = cand
                    break
            self.assertIsNotNone(cand_coords, f"Failed to synthesize boundary fixture for {expected_rmsd}")
            cand_pdb = _write_ca_pdb(self.tmp_path / f"rmsd_cand_{expected_rmsd}.pdb", cand_coords)
            sc.clear_pdb_cache()
            self.assertTrue(sc.get_parsed_pdb(str(cand_pdb)).is_fast_path)
            legacy_val = _ref_unaligned_rmsd(str(ref_pdb), str(cand_pdb), "B", "B")
            cached_val = bpu.biopython_unaligned_rmsd(str(ref_pdb), str(cand_pdb), "B", "B")
            self.assertEqual(legacy_val, expected_rmsd)
            self.assertEqual(cached_val, legacy_val)

if __name__ == "__main__":
    unittest.main()
