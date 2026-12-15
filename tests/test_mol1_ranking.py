# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Behavioral ranking, provenance, byte-identical output, and reversibility tests for Mol-1."""
from __future__ import annotations

import csv
import filecmp
from pathlib import Path
import sys
import tempfile
import unittest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import bindcraft_stdlib

contracts = bindcraft_stdlib.load_contracts(repo_root=REPO_ROOT)
campaign_state = bindcraft_stdlib.load_campaign_state(repo_root=REPO_ROOT)
mol1_utils = bindcraft_stdlib.load_mol1_utils(repo_root=REPO_ROOT)


def _seed_campaign(
    root: Path,
    designs: list[tuple[str, str, float, float]],
) -> tuple[dict[str, str], Path, Path, list[str], list[str]]:
    dpaths = campaign_state.generate_directories(root)
    _t_labels, d_labels, f_labels = campaign_state.generate_dataframe_labels()
    mpnn_csv = root / "mpnn_design_stats.csv"
    final_csv = root / "final_design_stats.csv"

    with mpnn_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(d_labels)
        for idx, (dname, seq, iptm, ipsae) in enumerate(designs, start=1):
            row = {col: "" for col in d_labels}
            row.update({
                "Design": dname,
                "Sequence": seq,
                "Length": str(len(seq)),
                "Average_i_pTM": f"{iptm:.4f}",
                "Average_ipSAE": f"{ipsae:.4f}",
            })
            w.writerow([row[c] for c in d_labels])
            pdb_path = Path(dpaths["Accepted"]) / f"{dname}_model1.pdb"
            pdb_path.write_text(f"ATOM      1  CA  ALA A   1       {idx}.000   0.000   0.000  1.00 50.00           C\nEND\n", encoding="utf-8")
    return dpaths, mpnn_csv, final_csv, d_labels, f_labels


def _write_mol1_scores(root: Path, entries: list[dict[str, str]]) -> None:
    for e in entries:
        row = {col: "" for col in mol1_utils.MOL1_LEDGER_COLUMNS}
        row.update(e)
        mol1_utils.upsert_mol1_score_row(root, row)


def _read_final_rows(final_csv: Path) -> tuple[list[str], list[dict[str, str]]]:
    with final_csv.open("r", encoding="utf-8", newline="") as fh:
        r = csv.DictReader(fh)
        return list(r.fieldnames or []), list(r)


class TestMol1RankingAndProvenance(unittest.TestCase):
    def test_disabled_run_has_zero_mol1_columns(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            dpaths, mpnn_csv, final_csv, d_labels, f_labels = _seed_campaign(
                root, [("d1", "ACDEF", 0.72, 0.65), ("d2", "GHIKL", 0.88, 0.71)]
            )
            res = campaign_state.finalize_ranked_outputs(
                dpaths, mpnn_csv, f_labels, final_csv,
                {"zip_animations": False, "zip_plots": False},
                {"number_of_final_designs": 2},
                d_labels, rank_by="Average_i_pTM",
            )
            self.assertTrue(res["finalized"])
            header, rows = _read_final_rows(final_csv)
            for col in contracts.MOL1_SCORE_COLUMNS:
                self.assertNotIn(col, header)
            self.assertEqual([r["Design"] for r in rows], ["d2", "d1"])

    def test_strict_3_tier_ordering_pose_disqualification_and_reversibility(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            dpaths, mpnn_csv, final_csv, d_labels, f_labels = _seed_campaign(
                root,
                [
                    ("d_ok_low", "ACDEF", 0.60, 0.55),
                    ("d_ok_high", "GHIKL", 0.70, 0.82),
                    ("d_pose_bad", "MNPQR", 0.92, 0.88),
                    ("d_clash", "STVWY", 0.95, 0.91),
                    ("d_failed", "AAAAA", 0.85, 0.70),
                    ("d_unscored", "CCCCC", 0.90, 0.75),
                ],
            )
            _write_mol1_scores(
                root,
                [
                    {"Design": "d_ok_low", "Sequence": "ACDEF", "Mol1_Status": "ok", "Mol1_Pose_Pass": "1",
                     "Mol1_Interface_ipTM": "0.8100", "Mol1_Best_Interface_ipTM": "0.8400", "Mol1_Binder_RMSD": "1.2", "Mol1_has_clash": "0"},
                    {"Design": "d_ok_high", "Sequence": "GHIKL", "Mol1_Status": "ok", "Mol1_Pose_Pass": "1",
                     "Mol1_Interface_ipTM": "0.8800", "Mol1_Best_Interface_ipTM": "0.9000", "Mol1_Binder_RMSD": "0.9", "Mol1_has_clash": "0"},
                    # High ipTM (0.97) but bad pose -> strictly Tier 1 below ALL Tier 0 ok designs!
                    {"Design": "d_pose_bad", "Sequence": "MNPQR", "Mol1_Status": "pose_mismatch", "Mol1_Pose_Pass": "0",
                     "Mol1_Interface_ipTM": "0.9700", "Mol1_Best_Interface_ipTM": "0.9800", "Mol1_Binder_RMSD": "6.5", "Mol1_has_clash": "0"},
                    # Clash -> Tier 1 sub-tier 1 strictly behind pose_mismatch
                    {"Design": "d_clash", "Sequence": "STVWY", "Mol1_Status": "clash", "Mol1_Pose_Pass": "0",
                     "Mol1_Interface_ipTM": "0.9900", "Mol1_Best_Interface_ipTM": "0.9900", "Mol1_Binder_RMSD": "0.8", "Mol1_has_clash": "1"},
                    {"Design": "d_failed", "Sequence": "AAAAA", "Mol1_Status": "failed", "Mol1_Pose_Pass": "0"},
                ],
            )

            res = campaign_state.finalize_ranked_outputs(
                dpaths, mpnn_csv, f_labels, final_csv,
                {"zip_animations": False, "zip_plots": False},
                {"number_of_final_designs": 6},
                d_labels, rank_by="mol1",
            )
            self.assertEqual(res["mol1_ok_designs"], 2)
            header, rows = _read_final_rows(final_csv)
            for col in contracts.MOL1_SCORE_COLUMNS:
                self.assertIn(col, header)
            self.assertEqual(
                [r["Design"] for r in rows],
                ["d_ok_high", "d_ok_low", "d_pose_bad", "d_clash", "d_unscored", "d_failed"],
            )
            # Byte-identical ranked PDBs matching Accepted/
            validated = campaign_state.validate_ranked_inventory(
                output_dir=root, final_csv=final_csv, ranked_dir=Path(dpaths["Accepted/Ranked"]),
                accepted_dir=Path(dpaths["Accepted"]), target_designs=6, require_goal=True,
            )
            self.assertEqual(validated, 6)
            for rank_idx, row in enumerate(rows, start=1):
                d = row["Design"]
                self.assertTrue(
                    filecmp.cmp(
                        Path(dpaths["Accepted"]) / f"{d}_model1.pdb",
                        Path(dpaths["Accepted/Ranked"]) / f"{rank_idx}_{d}_model1.pdb",
                        shallow=False,
                    )
                )

            # Reversible switch back to AF2 i_pTM and ipSAE preserves Mol1_* columns!
            campaign_state.finalize_ranked_outputs(
                dpaths, mpnn_csv, f_labels, final_csv,
                {"zip_animations": False, "zip_plots": False},
                {"number_of_final_designs": 6},
                d_labels, rank_by="i_pTM",
            )
            _, rows_iptm = _read_final_rows(final_csv)
            self.assertEqual(rows_iptm[0]["Design"], "d_clash")
            self.assertEqual(rows_iptm[0]["Mol1_Status"], "clash")

            campaign_state.finalize_ranked_outputs(
                dpaths, mpnn_csv, f_labels, final_csv,
                {"zip_animations": False, "zip_plots": False},
                {"number_of_final_designs": 6},
                d_labels, rank_by="ipSAE",
            )
            _, rows_ipsae = _read_final_rows(final_csv)
            self.assertEqual(rows_ipsae[0]["Design"], "d_clash")

    def test_sequence_mismatch_prevents_stale_mol1_score_join(self):
        """P0 regression: historical Mol-1 row with different Sequence must NOT attach to current design."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            dpaths, mpnn_csv, final_csv, d_labels, f_labels = _seed_campaign(
                root, [("d1", "NEWSEQ", 0.80, 0.70)]
            )
            _write_mol1_scores(
                root,
                [{"Design": "d1", "Sequence": "OLDSEQ", "Mol1_Status": "ok", "Mol1_Pose_Pass": "1",
                  "Mol1_Interface_ipTM": "0.9500", "Mol1_Binder_RMSD": "0.8", "Mol1_has_clash": "0"}],
            )
            res = campaign_state.finalize_ranked_outputs(
                dpaths, mpnn_csv, f_labels, final_csv,
                {"zip_animations": False, "zip_plots": False},
                {"number_of_final_designs": 1},
                d_labels, rank_by="mol1",
            )
            self.assertEqual(res["mol1_ok_designs"], 0)
            _, rows = _read_final_rows(final_csv)
            self.assertEqual(rows[0]["Mol1_Status"], "")
            self.assertEqual(rows[0]["Mol1_Interface_ipTM"], "")

    def test_provisional_reconcile_enriches_mol1_columns(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            dpaths, mpnn_csv, final_csv, d_labels, f_labels = _seed_campaign(
                root, [("d1", "ACDEF", 0.82, 0.75)]
            )
            campaign_state.locked_reconcile_provisional_final_csv(
                design_paths=dpaths, mpnn_csv=mpnn_csv, final_labels=f_labels,
                final_csv=final_csv, design_labels=d_labels, rank_by="Average_i_pTM",
            )
            _write_mol1_scores(
                root,
                [{"Design": "d1", "Sequence": "ACDEF", "Mol1_Status": "ok", "Mol1_Pose_Pass": "1",
                  "Mol1_Interface_ipTM": "0.8900", "Mol1_Binder_RMSD": "1.1", "Mol1_has_clash": "0"}],
            )
            campaign_state.locked_reconcile_provisional_final_csv(
                design_paths=dpaths, mpnn_csv=mpnn_csv, final_labels=f_labels,
                final_csv=final_csv, design_labels=d_labels, rank_by="mol1",
                preserve_existing_valid=True,
            )
            header, rows = _read_final_rows(final_csv)
            self.assertIn("Mol1_Interface_ipTM", header)
            self.assertEqual(rows[0]["Mol1_Status"], "ok")
            self.assertEqual(rows[0]["Mol1_Interface_ipTM"], "0.8900")


if __name__ == "__main__":
    unittest.main()
