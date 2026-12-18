# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""End-to-end integration tests for Mol-1 CLI, offline finalize, inline hook, and rescorer."""
from __future__ import annotations

import csv
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
TESTS_DIR = Path(__file__).resolve().parent
if str(TESTS_DIR) not in sys.path:
    sys.path.insert(0, str(TESTS_DIR))

import bindcraft_stdlib
from test_mol1_utils import make_helix_coords, write_fake_cf_af3, write_pdb

contracts = bindcraft_stdlib.load_contracts(repo_root=REPO_ROOT)
campaign_state = bindcraft_stdlib.load_campaign_state(repo_root=REPO_ROOT)
mol1_utils = bindcraft_stdlib.load_mol1_utils(repo_root=REPO_ROOT)
rescore_cli = bindcraft_stdlib.load_stdlib_module(
    "_test_rescore_mol1", "extras/rescore_accepted_with_mol1.py", repo_root=REPO_ROOT
)


def _setup_run(
    root: Path,
    *,
    designs: list[tuple[str, str, float, float]],
    target_seq: str = "ACDEFGHIKLMNPQRSTVWY",
    omit_from_mpnn: set[str] | None = None,
) -> tuple[Path, Path, Path]:
    run_dir = root / "run"
    dpaths = campaign_state.generate_directories(run_dir)
    t_pts = make_helix_coords(len(target_seq))
    start_pdb = write_pdb(root / "target.pdb", [("A", target_seq, t_pts)])

    t_labels, d_labels, _fl = campaign_state.generate_dataframe_labels()
    traj_csv = run_dir / "trajectory_stats.csv"
    with traj_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(t_labels)
        w.writerow(["traj_1"] + [""] * (len(t_labels) - 1))
    fail_csv = run_dir / "failure_csv.csv"
    with fail_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Failure", "Count"])
        w.writerow(["none", "0"])
    mpnn_csv = run_dir / "mpnn_design_stats.csv"
    omit = omit_from_mpnn or set()
    with mpnn_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(d_labels)
        for dname, seq, iptm, ipsae in designs:
            b_pts = make_helix_coords(len(seq), offset=(15.0, 5.0, 0.0))
            write_pdb(
                Path(dpaths["Accepted"]) / f"{dname}_model1.pdb",
                [("A", target_seq, t_pts), ("B", seq, b_pts)],
            )
            if dname not in omit:
                row = {c: "" for c in d_labels}
                row.update({
                    "Design": dname,
                    "Sequence": seq,
                    "Length": str(len(seq)),
                    "Average_i_pTM": f"{iptm:.4f}",
                    "Average_ipSAE": f"{ipsae:.4f}",
                })
                w.writerow([row[c] for c in d_labels])

    settings_json = root / "target.json"
    settings_json.write_text(
        json.dumps({
            "design_path": str(run_dir),
            "binder_name": "TestTarget",
            "starting_pdb": str(start_pdb),
            "chains": "A",
            "target_hotspot_residues": "1",
            "lengths": [20, 20],
            "number_of_final_designs": len(designs),
        }),
        encoding="utf-8",
    )
    return run_dir, start_pdb, settings_json


class TestMol1InlineHookAndCatchup(unittest.TestCase):
    def test_maybe_score_design_inline_scores_and_defers_cleanly(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            t_seq = "ACDEFGHIKLMNPQRSTVWY"
            b_seq = "WYTPSQRNMLKIHGFEDCAK"
            run_dir, start_pdb, _ = _setup_run(root, designs=[("d1", b_seq, 0.80, 0.72)], target_seq=t_seq)
            dpaths = campaign_state.generate_directories(run_dir)
            _tl, d_labels, f_labels = campaign_state.generate_dataframe_labels()
            mpnn_csv = run_dir / "mpnn_design_stats.csv"
            final_csv = run_dir / "final_design_stats.csv"
            campaign_state.locked_reconcile_provisional_final_csv(
                design_paths=dpaths, mpnn_csv=mpnn_csv, final_labels=f_labels,
                final_csv=final_csv, design_labels=d_labels, rank_by="Average_i_pTM",
            )

            cf_bin = write_fake_cf_af3(root / "cf-af3", mode="ok", sample_iptms=[0.87, 0.89])
            cfg = mol1_utils.Mol1Config(enabled=True, use_msa=False, samples=2, bin_path=str(cf_bin))
            inline_state: dict[str, object] = {"deferred": False, "manifest": None, "cf_bin": None}

            with mock.patch.object(mol1_utils, "can_score_mol1_inline", return_value=(True, 10, "ok")):
                res = mol1_utils.maybe_score_design_inline(
                    design_path=run_dir,
                    design_name="d1",
                    sequence=b_seq,
                    accepted_pdb=Path(dpaths["Accepted"]) / "d1_model1.pdb",
                    config=cfg,
                    inline_state=inline_state,
                    starting_pdb=start_pdb,
                    chains="A",
                    design_labels=d_labels,
                    final_csv=final_csv,
                    design_paths=dpaths,
                    mpnn_csv=mpnn_csv,
                    final_labels=f_labels,
                    rank_by="Mol1_Interface_ipTM",
                )
            self.assertEqual(res["status"], "ok")
            self.assertFalse(inline_state["deferred"])
            with final_csv.open("r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(rows[0]["Mol1_Status"], "ok")

            # Memory refusal latches deferred=True fail-open
            mem_bin = write_fake_cf_af3(root / "cf-mem", mode="mem_refusal")
            cfg_mem = mol1_utils.Mol1Config(enabled=True, use_msa=False, samples=2, bin_path=str(mem_bin))
            state_mem: dict[str, object] = {"deferred": False, "manifest": None, "cf_bin": None}
            with mock.patch.object(mol1_utils, "can_score_mol1_inline", return_value=(True, 8, "ok")):
                res_mem = mol1_utils.maybe_score_design_inline(
                    design_path=run_dir,
                    design_name="d1",
                    sequence=b_seq,
                    accepted_pdb=Path(dpaths["Accepted"]) / "d1_model1.pdb",
                    config=cfg_mem,
                    inline_state=state_mem,
                    starting_pdb=start_pdb,
                    chains="A",
                )
            self.assertEqual(res_mem["status"], "deferred")
            self.assertTrue(state_mem["deferred"])

    def test_catchup_scores_missing_mpnn_design_and_single_flight_multi_gpu(self):
        """P0 regressions: accepted PDB missing from mpnn CSV still scored; multi-GPU warms first design."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            run_dir, start_pdb, _ = _setup_run(
                root,
                designs=[
                    ("d1", "WYTPSQRNMLKIHGFEDCAK", 0.80, 0.70),
                    ("d2", "ACDEFGHIKLMNPQRSTVWY", 0.75, 0.65),
                    ("d3", "GHIKLMNPQRSTVWYACDEF", 0.78, 0.68),
                ],
                omit_from_mpnn={"d2"},
            )
            log_file = root / "calls.jsonl"
            cf_bin = write_fake_cf_af3(root / "cf-af3", mode="ok", sample_iptms=[0.84, 0.86], log_file=log_file)
            cfg = mol1_utils.Mol1Config(enabled=True, use_msa=False, samples=2, bin_path=str(cf_bin))

            summary = mol1_utils.run_mol1_catchup(
                run_dir, config=cfg, starting_pdb=start_pdb, chains="A", gpu_ids=["GPU-0", "GPU-1"]
            )
            self.assertEqual(summary["total"], 3)
            self.assertEqual(summary["scored"], 3)
            self.assertEqual(summary["ok"], 3)
            self.assertEqual(summary["failed"], 0)

            calls = [json.loads(line) for line in log_file.read_text(encoding="utf-8").splitlines()]
            self.assertEqual(len(calls), 3)
            self.assertEqual(calls[0]["cuda"], "GPU-0")  # single-flight warmup design ran first on GPU-0
            self.assertEqual({c["cuda"] for c in calls}, {"GPU-0", "GPU-1"})

            # Second run with identical inputs hits cache 100% (zero new cf-af3 calls)
            summary2 = mol1_utils.run_mol1_catchup(
                run_dir, config=cfg, starting_pdb=start_pdb, chains="A", gpu_ids=["GPU-0", "GPU-1"]
            )
            self.assertEqual(summary2["cached"], 3)
            self.assertEqual(summary2["attempted"], 0)
            self.assertEqual(len(log_file.read_text(encoding="utf-8").splitlines()), 3)

            # Mutating d1's accepted PDB pose updates RMSD/status locally from cached CIF (ZERO new GPU folds!)
            acc1 = run_dir / "Accepted" / "d1_model1.pdb"
            t_seq = "ACDEFGHIKLMNPQRSTVWY"
            b1_seq = "WYTPSQRNMLKIHGFEDCAK"
            write_pdb(
                acc1,
                [
                    ("A", t_seq, make_helix_coords(len(t_seq))),
                    ("B", b1_seq, make_helix_coords(len(b1_seq), offset=(21.0, 5.0, 0.0))),  # shifted 6A -> pose_mismatch
                ],
            )
            summary3 = mol1_utils.run_mol1_catchup(
                run_dir, config=cfg, starting_pdb=start_pdb, chains="A"
            )
            self.assertEqual(summary3["attempted"], 0)
            self.assertEqual(summary3["cached"], 3)
            self.assertEqual(summary3["re_gated"], 1)
            self.assertEqual(len(log_file.read_text(encoding="utf-8").splitlines()), 3)
            scores3 = campaign_state.load_mol1_scores_by_design(run_dir)
            self.assertEqual(scores3["d1"]["Mol1_Status"], "pose_mismatch")
            self.assertEqual(scores3["d2"]["Mol1_Status"], "ok")


class TestStandaloneRescorerAndOfflineFinalize(unittest.TestCase):
    def test_rescorer_end_to_end_aliases_campaign_state_and_offline_finalize(self):
        """P0 regressions: rescorer updates .campaign_state.json; --finalize-only stays 100% offline/CPU."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            run_dir, start_pdb, settings_json = _setup_run(
                root,
                designs=[
                    ("d1", "WYTPSQRNMLKIHGFEDCAK", 0.72, 0.65),
                    ("d2", "ACDEFGHIKLMNPQRSTVWY", 0.88, 0.80),
                ],
            )
            cf_bin = write_fake_cf_af3(
                root / "cf-af3",
                mode="ok",
                binder_shift=(3.0, 0.0, 0.0),  # ~3.0 A shift -> fails 2.5 A gate, passes 3.5 A gate!
                sample_iptms=[0.90, 0.92],
            )

            with mock.patch.object(rescore_cli.design_workers, "selected_design_gpus", return_value=["GPU-A"]):
                rc = rescore_cli.main([
                    "--design-path", str(run_dir),
                    "--settings", str(settings_json),
                    "--mol1-no-msa",
                    "--mol1-recycles", "7",
                    "--mol1-samples", "2",
                    "--mol1-max-rmsd", "2.5",
                    "--mol1-bin", str(cf_bin),
                    "--gpu-ids", "0",
                    "--rank-by", "mol1",
                ])
            self.assertEqual(rc, 0)

            # .campaign_state.json must be synchronized with Mol1_Interface_ipTM!
            state = campaign_state.read_campaign_state(run_dir)
            self.assertIsNotNone(state)
            self.assertEqual(state["rank_by"], "Mol1_Interface_ipTM")
            self.assertTrue(state["finalized"])

            manifest_before = (run_dir / "Mol1" / "target_manifest.json").read_text(encoding="utf-8")

            # Remove cf-af3 completely and run bindcraft.py --finalize-only --rank-by mol1 --mol1-max-rmsd 3.5
            # WITHOUT repeating --no-msa / --mol1-recycles / --mol1-samples!
            # Must succeed strictly offline/CPU-only and NEVER mutate target_manifest.json!
            cf_bin.unlink()
            proc = subprocess.run(
                [
                    sys.executable, str(REPO_ROOT / "bindcraft.py"),
                    "--settings", str(settings_json),
                    "--finalize-only",
                    "--rank-by", "mol1",
                    "--mol1-max-rmsd", "3.5",
                ],
                capture_output=True,
                text=True,
                env={**os.environ, "CF_AF3_BIN": str(cf_bin)},
                check=False,
            )
            self.assertEqual(proc.returncode, 0, f"stdout={proc.stdout}\nstderr={proc.stderr}")
            self.assertEqual(
                (run_dir / "Mol1" / "target_manifest.json").read_text(encoding="utf-8"),
                manifest_before,
            )
            with (run_dir / "final_design_stats.csv").open("r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            self.assertTrue(all(r["Mol1_Status"] == "ok" for r in rows))

    def test_rescorer_returns_nonzero_when_all_predictions_fail(self):
        """P0 regression: 100% failed scoring MUST return exit code 1, not 0."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            run_dir, _start_pdb, settings_json = _setup_run(
                root, designs=[("d1", "WYTPSQRNMLKIHGFEDCAK", 0.80, 0.70)]
            )
            bad_bin = write_fake_cf_af3(root / "cf-bad", mode="fail")
            with mock.patch.object(rescore_cli.design_workers, "selected_design_gpus", return_value=[]):
                stderr_buf = io.StringIO()
                with mock.patch.object(sys, "stderr", stderr_buf):
                    rc = rescore_cli.main([
                        str(run_dir),
                        "--settings", str(settings_json),
                        "--no-msa",
                        "--samples", "1",
                        "--bin", str(bad_bin),
                    ])
            self.assertEqual(rc, 1)
            self.assertIn("CUDA kernel error", stderr_buf.getvalue())

    def test_rescorer_handles_inventory_validation_error_with_recovery_hint(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            run_dir, _start_pdb, settings_json = _setup_run(
                root, designs=[("d1", "WYTPSQRNMLKIHGFEDCAK", 0.80, 0.70)]
            )
            cf_bin = write_fake_cf_af3(root / "cf-ok", mode="ok", sample_iptms=[0.85])
            with (
                mock.patch.object(rescore_cli.design_workers, "selected_design_gpus", return_value=[]),
                mock.patch.object(
                    rescore_cli.campaign_state.CampaignState,
                    "finalize_campaign",
                    side_effect=campaign_state.InventoryValidationError("corrupt table"),
                ),
            ):
                stderr_buf = io.StringIO()
                with mock.patch.object(sys, "stderr", stderr_buf):
                    rc = rescore_cli.main([
                        str(run_dir),
                        "--settings", str(settings_json),
                        "--no-msa",
                        "--samples", "1",
                        "--bin", str(cf_bin),
                    ])
            self.assertEqual(rc, 2)
            self.assertIn("--rank-by none", stderr_buf.getvalue())

    def test_rescorer_rejects_invalid_gpu_ids_via_selected_design_gpus(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            run_dir, _start_pdb, settings_json = _setup_run(
                root, designs=[("d1", "WYTPSQRNMLKIHGFEDCAK", 0.80, 0.70)]
            )
            with mock.patch.object(
                rescore_cli.design_workers,
                "selected_design_gpus",
                side_effect=ValueError("GPU index 9 out of range"),
            ):
                rc = rescore_cli.main([
                    str(run_dir), "--settings", str(settings_json), "--gpus", "9"
                ])
            self.assertEqual(rc, 2)

    def test_rescorer_top_n_scores_only_top_af2_designs_and_rejects_nonpositive(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            run_dir, _start_pdb, settings_json = _setup_run(
                root,
                designs=[
                    ("d_low", "WYTPSQRNMLKIHGFEDCAK", 0.60, 0.55),
                    ("d_high", "ACDEFGHIKLMNPQRSTVWA", 0.92, 0.88),
                    ("d_mid", "MNPQRSTVWYACDEFGHIKL", 0.78, 0.72),
                ],
            )
            log_file = root / "cf_top.jsonl"
            cf_bin = write_fake_cf_af3(root / "cf-ok", mode="ok", sample_iptms=[0.85], log_file=log_file)
            with mock.patch.object(rescore_cli.design_workers, "selected_design_gpus", return_value=[]):
                # Non-positive --top must fail fast with exit code 2.
                rc_bad = rescore_cli.main([
                    str(run_dir), "--settings", str(settings_json), "--top", "0", "--bin", str(cf_bin),
                ])
                self.assertEqual(rc_bad, 2)

                rc = rescore_cli.main([
                    str(run_dir),
                    "--settings", str(settings_json),
                    "--no-msa",
                    "--samples", "1",
                    "--top", "2",
                    "--bin", str(cf_bin),
                ])
            self.assertEqual(rc, 0)
            calls = [json.loads(ln) for ln in log_file.read_text(encoding="utf-8").splitlines() if ln.strip()]
            self.assertEqual(len(calls), 2)
            with (run_dir / "final_design_stats.csv").open("r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(len(rows), 3)
            scored_names = {r["Design"] for r in rows if r["Mol1_Status"] == "ok"}
            self.assertEqual(scored_names, {"d_high", "d_mid"})
            self.assertEqual(rows[-1]["Design"], "d_low")
            self.assertEqual(rows[-1]["Mol1_Status"], "")

    def test_bindcraft_single_worker_coordinator_routes_mol1_and_fails_open_on_msa_outage(self):
        """Verify --no-auto-multi-gpu --mol1 routes via coordinator and survives MSA server outage."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            run_dir, start_pdb, settings_json = _setup_run(
                root, designs=[("d1", "WYTPSQRNMLKIHGFEDCAK", 0.80, 0.72)]
            )
            # Target goal > accepted count (2 > 1) so early-stop doesn't fire and coordinator plans 1 worker.
            settings = json.loads(settings_json.read_text(encoding="utf-8"))
            settings["number_of_final_designs"] = 2
            settings_json.write_text(json.dumps(settings), encoding="utf-8")

            cf_bin = write_fake_cf_af3(root / "cf-af3", mode="ok", sample_iptms=[0.88, 0.90])

            # Test coordinator handoff & fail-open MSA behavior via a tiny shim script that intercepts
            # launch_design_workers (simulating worker exit with max_attempts_reached) without importing JAX.
            shim = root / "run_coord_test.py"
            shim.write_text(
                f"""import os, sys, runpy
sys.path.insert(0, {str(REPO_ROOT)!r})
import bindcraft_stdlib
dw = bindcraft_stdlib.load_design_workers(repo_root={str(REPO_ROOT)!r})
m1 = bindcraft_stdlib.load_mol1_utils(repo_root={str(REPO_ROOT)!r})

dw.plan_design_workers = lambda *a, **kw: ([{{"gpu": "0", "card": "0", "worker_id": "w0"}}], 1)
dw.selected_design_gpus = lambda *a, **kw: ["0"]

# Simulate transient MSA outage during coordinator startup; workers must STILL launch and catch-up run!
orig_prep = m1.prepare_mol1_target
calls = []
def flaky_prep(*a, **kw):
    calls.append(kw.get("fetch_msa"))
    if kw.get("fetch_msa"):
        raise RuntimeError("simulated HTTP 503 outage")
    return orig_prep(*a, **kw)
m1.prepare_mol1_target = flaky_prep

def fake_launch(plan, *, worker_command, campaign_state, design_paths, finalize_campaign_fn, invocation_id, **kw):
    assert len(plan) == 1, f"expected 1-worker coordinator plan, got {{plan}}"
    assert "--mol1" in worker_command
    assert "--mol1-msa-server" not in worker_command, "server URL/creds must never leak into worker argv"
    claim_id, _stop, _n = campaign_state.claim_trajectory(
        0, design_paths=design_paths, expected_invocation_id=invocation_id
    )
    campaign_state.finish_trajectory(
        claim_id, 0, completed=True, design_paths=design_paths, expected_invocation_id=invocation_id
    )
    campaign_state.record_worker_stop_reason(
        0, "max_attempts_reached",
        expected_invocation_id=invocation_id,
    )
    # Restore non-MSA catchup or let catch-up warn and finalize cleanly
    rc, _ = finalize_campaign_fn()
    return rc
dw.launch_design_workers = fake_launch

sys.argv = [
    {str(REPO_ROOT / "bindcraft.py")!r},
    "--settings", {str(settings_json)!r},
    "--no-auto-multi-gpu",
    "--mol1",
    "--mol1-samples", "2",
    "--mol1-msa-server", "https://user:secret@msa.example.invalid",
    "--mol1-bin", {str(cf_bin)!r},
    "--max-attempts", "1",
]
runpy.run_path({str(REPO_ROOT / "bindcraft.py")!r}, run_name="__main__")
""",
                encoding="utf-8",
            )
            proc = subprocess.run(
                [sys.executable, str(shim)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, f"stdout={proc.stdout}\nstderr={proc.stderr}")
            self.assertIn("campaign coordinator (Mol-1 VRAM handoff): 1 design worker", proc.stdout)
            self.assertIn("deferring Mol-1 MSA fetch to post-worker catch-up", proc.stderr)
            self.assertNotIn("secret", proc.stdout + proc.stderr)
            manifest = json.loads((run_dir / "Mol1" / "target_manifest.json").read_text(encoding="utf-8"))
            self.assertNotIn("secret", json.dumps(manifest))


if __name__ == "__main__":
    unittest.main()
