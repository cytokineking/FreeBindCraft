from __future__ import annotations

import argparse
import ast
import contextlib
import csv
import importlib.util
import io
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]

def _load(name: str, rel: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod

campaign_state = _load("test_campaign_state_mod", "functions/campaign_state.py")

design_workers = _load("test_design_workers_mod", "functions/design_workers.py")

_source = ast.parse((ROOT / "bindcraft.py").read_text())

_start = next(
    i for i, node in enumerate(_source.body)
    if isinstance(node, ast.Assign)
    and any(isinstance(t, ast.Name) and t.id == "parser" for t in node.targets)
)

_end = next(
    i for i, node in enumerate(_source.body[_start:], _start)
    if isinstance(node, ast.If)
    and isinstance(node.test, ast.Compare)
    and isinstance(node.test.left, ast.Attribute)
    and node.test.left.attr == "seed"
)

_CLI_PARSER = compile(
    ast.fix_missing_locations(ast.Module(body=_source.body[_start:_end], type_ignores=[])),
    str(ROOT / "bindcraft.py"),
    "exec",
)

def _parse_cli(*arguments):
    env = {"argparse": argparse}
    with patch.object(sys, "argv", ["bindcraft.py", *arguments]):
        exec(_CLI_PARSER, env)
    return env["args"]

def _verify_ranked_inventory(output_dir: Path, expected_count: int, *, goal_target: int | None = None) -> None:
    """Validate ranked outputs using FreeBindCraft's validator (and an optional external validator)."""
    validated = campaign_state.validate_ranked_inventory(
        output_dir=output_dir,
        final_csv=output_dir / "final_design_stats.csv",
        ranked_dir=output_dir / "Accepted" / "Ranked",
        accepted_dir=output_dir / "Accepted",
        target_designs=goal_target,
        require_goal=goal_target is not None,
        require_all_tables=goal_target is not None,
    )
    assert validated == expected_count, f"expected {expected_count} ranked rows, got {validated}"
    external_validator = os.environ.get("BINDCRAFT_EXTERNAL_INVENTORY_VALIDATOR")
    if goal_target is not None and external_validator and Path(external_validator).is_file():
        proc = subprocess.run(
            [sys.executable, external_validator, str(output_dir), str(goal_target)],
            capture_output=True,
            text=True,
        )
        assert proc.returncode == 0, f"External inventory check failed: {proc.stderr}\n{proc.stdout}"

_SYNTHETIC_WORKER_SCRIPT = r"""
import importlib.util, json, os, random, sys, time
from pathlib import Path

root = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
mode = sys.argv[3]  # goal | exhaust_partial | exhaust_zero | max_attempts | low_acceptance | fail_worker1 | silent_exit

def load(name, rel):
    spec = importlib.util.spec_from_file_location(name, root / rel)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod

cs = load("_w_cs", "functions/campaign_state.py")

worker_id = int(os.environ["BINDCRAFT_WORKER_ID"])
worker_count = int(os.environ["BINDCRAFT_WORKER_COUNT"])
inv_id = os.environ.get("BINDCRAFT_INVOCATION_ID")

if mode == "silent_exit":
    sys.exit(0)

if mode == "fail_worker1" and worker_id == 1:
    # Claim one trajectory, do not write a PDB, signal sibling worker, and crash immediately.
    paths = cs.generate_directories(out_dir)
    state = cs.CampaignState(out_dir)
    claim_id = None
    try:
        claim_id, reason, _ = state.claim_trajectory(
            worker_id, design_paths=paths, expected_invocation_id=inv_id
        )
        if claim_id is not None:
            state.reserve_design_name(
                claim_id, f"FAIL_l80_s{worker_id}", paths, expected_invocation_id=inv_id
            )
    finally:
        (out_dir / ".worker1_claimed").write_text(str(claim_id or ""), encoding="utf-8")
    sys.exit(17)

if mode == "fail_worker1" and worker_id != 1:
    # Synchronize strictly with worker 1's claim sentinel (no wall-clock race deadline).
    sentinel = out_dir / ".worker1_claimed"
    while not sentinel.exists():
        time.sleep(0.005)

paths = cs.generate_directories(out_dir)
traj_labels, design_labels, _ = cs.generate_dataframe_labels()
traj_csv = out_dir / "trajectory_stats.csv"
mpnn_csv = out_dir / "mpnn_design_stats.csv"
failure_csv = out_dir / "failure_csv.csv"
state = cs.CampaignState(out_dir)

rng = random.Random(1000 + worker_id)
enable_rej = (mode == "low_acceptance")

while True:
    claim_id, reason, _ = state.claim_trajectory(
        worker_id,
        design_paths=paths,
        enable_rejection_check=enable_rej,
        start_monitoring=4,
        acceptance_rate=0.5,
        expected_invocation_id=inv_id,
    )
    if claim_id is None:
        if reason:
            state.record_worker_stop_reason(worker_id, reason, expected_invocation_id=inv_id)
        break

    length = rng.randint(65, 200)
    design_name = None
    for _ in range(32):
        candidate = f"BINDER_l{length}_s{rng.randint(1, 999999)}"
        if state.reserve_design_name(claim_id, candidate, paths, expected_invocation_id=inv_id):
            design_name = candidate
            break
    assert design_name is not None

    time.sleep(rng.uniform(0.005, 0.02))
    # Decide deterministically (synchronized across concurrent workers) whether to accept
    accept = False
    if mode == "goal":
        accept = True
    elif mode in ("exhaust_partial", "max_attempts"):
        quota_limit = 2 if mode == "exhaust_partial" else 1
        quota_lock = out_dir / ".test_accept_quota.lock"
        quota_file = out_dir / ".test_accept_quota.json"
        with cs.locked_file(quota_lock):
            current = 0
            if quota_file.is_file():
                current = int(json.loads(quota_file.read_text(encoding="utf-8")).get("accepted", 0))
            if current < quota_limit:
                cs.atomic_write_json(quota_file, {"accepted": current + 1})
                accept = True

    if accept:
        (Path(paths["Trajectory/Relaxed"]) / f"{design_name}.pdb").write_text(f"TRAJ {design_name}\n")
        trow = {label: "" for label in traj_labels}
        trow["Design"] = design_name
        cs.locked_append_csv_row(traj_csv, [trow[label] for label in traj_labels])
        mpnn_name = f"{design_name}_mpnn1"
        row = {label: "" for label in design_labels}
        row["Design"] = mpnn_name
        row["Sequence"] = "A" * length
        row["Average_i_pTM"] = f"{0.5 + worker_id * 0.1 + rng.random() * 0.05:.4f}"
        row["Average_ipSAE"] = f"{0.4 + worker_id * 0.1 + rng.random() * 0.05:.4f}"
        cs.locked_append_csv_row(mpnn_csv, [row[label] for label in design_labels])
        tmp_src = Path(paths["MPNN/Relaxed"]) / f"{mpnn_name}_model1.pdb"
        tmp_src.write_text(f"ACCEPTED {mpnn_name}\n")
        cs.atomic_copy_file(tmp_src, Path(paths["Accepted"]) / tmp_src.name)
    else:
        (Path(paths["Trajectory/Clashing"]) / f"{design_name}.pdb").write_text(f"CLASH {design_name}\n")
        cs.locked_update_failure_csv(failure_csv, {"Trajectory_Clashes": 1, "1_pLDDT": 1})

    state.finish_trajectory(claim_id, worker_id, completed=True, design_paths=paths, expected_invocation_id=inv_id)
"""

source = ast.parse((ROOT / 'bindcraft.py').read_text())

class MultiGpuCliAndConfigTests(unittest.TestCase):
    def test_precedence_cli_over_env_over_json_over_default(self):
        adv = {
            "auto_multi_gpu": False,
            "gpu_ids": "0",
            "design_workers": 2,
            "workers_per_gpu": 2,
            "max_workers_per_gpu": 4,
            "worker_launch_stagger": 3.0,
            "gpu_memory_cap": 0.78,
        }
        # JSON beats default
        cfg = design_workers.resolve_multi_gpu_config(_parse_cli(), adv)
        self.assertEqual(cfg, adv)

        # Env beats JSON
        env_patch = {
            "BINDCRAFT_AUTO_MULTI_GPU": "true",
            "BINDCRAFT_GPU_IDS": "0,1",
            "BINDCRAFT_DESIGN_WORKERS": "6",
            "BINDCRAFT_WORKERS_PER_GPU": "auto",
            "BINDCRAFT_MAX_WORKERS_PER_GPU": "3",
            "BINDCRAFT_WORKER_LAUNCH_STAGGER": "0.5",
            "BINDCRAFT_GPU_MEMORY_CAP": "0.82",
        }
        with patch.dict(os.environ, env_patch, clear=False):
            cfg_env = design_workers.resolve_multi_gpu_config(_parse_cli(), adv)
        self.assertTrue(cfg_env["auto_multi_gpu"])
        self.assertEqual(cfg_env["gpu_ids"], "0,1")
        self.assertEqual(cfg_env["design_workers"], 6)
        self.assertEqual(cfg_env["workers_per_gpu"], "auto")
        self.assertEqual(cfg_env["max_workers_per_gpu"], 3)
        self.assertEqual(cfg_env["worker_launch_stagger"], 0.5)
        self.assertEqual(cfg_env["gpu_memory_cap"], 0.82)

        # CLI beats env
        cli = _parse_cli(
            "--no-auto-multi-gpu",
            "--gpu-ids", "1",
            "--design-workers", "1",
            "--workers-per-gpu", "1",
            "--max-workers-per-gpu", "2",
            "--worker-launch-stagger", "0",
            "--gpu-memory-cap", "0.90",
        )
        with patch.dict(os.environ, env_patch, clear=False):
            cfg_cli = design_workers.resolve_multi_gpu_config(cli, adv)
        self.assertFalse(cfg_cli["auto_multi_gpu"])
        self.assertEqual(cfg_cli["gpu_ids"], "1")
        self.assertEqual(cfg_cli["design_workers"], 1)
        self.assertEqual(cfg_cli["workers_per_gpu"], 1)
        self.assertEqual(cfg_cli["max_workers_per_gpu"], 2)
        self.assertEqual(cfg_cli["worker_launch_stagger"], 0.0)
        self.assertEqual(cfg_cli["gpu_memory_cap"], 0.90)

class MultiProcessCoordinationAndExhaustionTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.worker_script = Path(self.tmp.name) / "synthetic_worker.py"
        self.worker_script.write_text(_SYNTHETIC_WORKER_SCRIPT, encoding="utf-8")

    def _run_pool(
        self,
        name: str,
        mode: str,
        *,
        worker_count: int = 4,
        target_designs: int = 4,
        max_trajectories=None,
        max_attempts=None,
        enable_rejection_check: bool = False,
    ) -> tuple[int, Path, dict]:
        out_dir = Path(self.tmp.name) / name
        paths = campaign_state.generate_directories(out_dir)
        (out_dir / "target.pdb").write_text("TARGET\n", encoding="utf-8")
        traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
        campaign_state.locked_ensure_csv(out_dir / "trajectory_stats.csv", traj_labels)
        campaign_state.locked_ensure_csv(out_dir / "mpnn_design_stats.csv", design_labels)
        campaign_state.locked_ensure_csv(out_dir / "final_design_stats.csv", final_labels)
        campaign_state.locked_init_failure_csv(
            out_dir / "failure_csv.csv", ROOT / "settings_filters/default_filters.json"
        )

        cstate = campaign_state.CampaignState(out_dir)
        inv_id = "inv-test-" + name
        # Build worker pool & launch using unified finalize_campaign
        cstate.start_invocation(
            invocation_id=inv_id,
            target_designs=target_designs,
            max_trajectories=max_trajectories,
            max_attempts=max_attempts,
            rank_by="Average_i_pTM",
            workers_planned=worker_count,
            design_paths=paths,
        )
        plan = [
            {"gpu": f"GPU-{i}", "card": i, "rung": 0, "memory_fraction": 0.0}
            for i in range(worker_count)
        ]
        target_settings = {"number_of_final_designs": target_designs}
        advanced_settings = {
            "zip_animations": False,
            "zip_plots": False,
            "enable_rejection_check": enable_rejection_check,
            "start_monitoring": 4,
            "acceptance_rate": 0.5,
        }
        stop_kwargs = dict(
            enable_rejection_check=enable_rejection_check,
            start_monitoring=4,
            acceptance_rate=0.5,
        )
        with contextlib.redirect_stdout(io.StringIO()):
            code = design_workers.launch_design_workers(
                plan,
                worker_command=[sys.executable, str(self.worker_script), str(ROOT), str(out_dir), mode],
                log_directory=str(out_dir / "workers"),
                launch_stagger_seconds=0.0,
                campaign_state=cstate,
                design_paths=paths,
                finalize_campaign_fn=lambda check_cancelled=None: cstate.finalize_campaign(
                    design_paths=paths,
                    mpnn_csv=out_dir / "mpnn_design_stats.csv",
                    final_labels=final_labels,
                    final_csv=out_dir / "final_design_stats.csv",
                    advanced_settings=advanced_settings,
                    target_settings=target_settings,
                    design_labels=design_labels,
                    rank_by="Average_i_pTM",
                    stop_reason_kwargs=stop_kwargs,
                    expected_invocation_id=inv_id,
                    require_worker_reasons=True,
                    check_cancelled=check_cancelled,
                ),
                invocation_id=inv_id,
            )
        return code, out_dir, campaign_state.read_campaign_state(out_dir)

    def test_four_workers_goal_reached_single_owner_finalization(self):
        code, out_dir, state = self._run_pool("goal4", "goal", worker_count=4, target_designs=4)
        self.assertEqual(code, 0)
        self.assertEqual(state["status"], "completed")
        self.assertEqual(state["stop_reason"], "goal_reached")
        self.assertTrue(state["goal_reached"])
        self.assertFalse(state["exhausted"])
        self.assertTrue(state["finalized"])
        self.assertGreaterEqual(state["accepted_designs"], 4)
        self.assertEqual(state["ranked_designs"], state["accepted_designs"])
        _verify_ranked_inventory(out_dir, state["accepted_designs"], goal_target=4)
        self.assertEqual(len(list((out_dir / "workers").glob("*.log"))), 4)

    def test_worker_crash_refuses_finalization_and_resume_reconciles_stale_inflight(self):
        code, out_dir, state = self._run_pool(
            "fail_w1", "fail_worker1", worker_count=2, target_designs=5, max_trajectories=3
        )
        self.assertEqual(code, 17)
        self.assertEqual(state["status"], "failed")
        self.assertEqual(state["stop_reason"], "worker_failed")
        self.assertFalse(state["finalized"])
        self.assertEqual(state["workers_failed"], 1)
        # Worker 1 died with an in_flight claim that never landed on disk
        self.assertTrue(len(state["in_flight"]) >= 1)

        # Resuming reconciles stale in_flight so only trajectories actually on disk count
        paths = campaign_state.generate_directories(out_dir)
        on_disk = campaign_state.count_unique_trajectories(paths)
        cstate = campaign_state.CampaignState(out_dir)
        resumed = cstate.start_invocation(
            target_designs=5, max_trajectories=3, max_attempts=None,
            rank_by="Average_i_pTM", workers_planned=1, design_paths=paths,
        )
        self.assertEqual(resumed["in_flight"], {})
        self.assertEqual(resumed["completed_trajectories"], on_disk)
        self.assertEqual(resumed["claimed_trajectories"], on_disk)

class CampaignHardeningAndCsvLockingTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.worker_script = Path(self.tmp.name) / "synthetic_worker.py"
        self.worker_script.write_text(_SYNTHETIC_WORKER_SCRIPT, encoding="utf-8")

    def test_owner_lock_blocks_second_invocation_and_stale_claim_rejected(self):
        out_dir = Path(self.tmp.name) / "owner_lock"
        paths = campaign_state.generate_directories(out_dir)
        cstate = campaign_state.CampaignState(out_dir)
        lock1 = campaign_state.CampaignOwnerLock(out_dir)
        inv1 = lock1.acquire()
        self.addCleanup(lock1.release)

        cstate.start_invocation(
            invocation_id=inv1, target_designs=2, max_trajectories=2, max_attempts=None,
            rank_by="Average_i_pTM", workers_planned=1, design_paths=paths,
        )
        claim_id, reason, _ = cstate.claim_trajectory(0, design_paths=paths, expected_invocation_id=inv1)
        self.assertIsNotNone(claim_id)
        self.assertIsNone(reason)

        # Second owner lock acquisition must fail immediately
        with self.assertRaises(campaign_state.CampaignOwnerLockError):
            campaign_state.CampaignOwnerLock(out_dir).acquire()

        # Stale invocation or nonexistent claim must be rejected
        with self.assertRaises(campaign_state.StaleWorkError):
            cstate.reserve_design_name(claim_id, "X_l70_s1", paths, expected_invocation_id="stale-inv")
        with self.assertRaises(campaign_state.StaleWorkError):
            cstate.reserve_design_name("nonexistent-claim", "X_l70_s1", paths, expected_invocation_id=inv1)

    def test_per_candidate_mpnn_reservation_preserves_unevaluated_tail_and_fences_stale_release(self):
        out_dir = Path(self.tmp.name) / "mpnn_tail"
        campaign_state.generate_directories(out_dir)
        _, design_labels, _ = campaign_state.generate_dataframe_labels()
        mpnn_csv = out_dir / "mpnn_design_stats.csv"
        rej_csv = out_dir / "rejected_mpnn_full_stats.csv"
        campaign_state.locked_ensure_csv(mpnn_csv, design_labels)
        campaign_state.locked_ensure_csv(rej_csv, ["Design", "Sequence", "pLDDT"])
        cands = [{"seq": "AAAA"}, {"seq": "BBBB"}, {"seq": "CCCC"}]

        self.assertEqual([c["seq"] for c in campaign_state.locked_filter_unseen_mpnn_sequences(
            out_dir, mpnn_csv, cands, rejected_csv=rej_csv)], ["AAAA", "BBBB", "CCCC"])
        # Reserve AAAA, write early-reject row to rejected_mpnn_full_stats.csv, then release
        self.assertTrue(campaign_state.locked_reserve_mpnn_sequence(
            out_dir, mpnn_csv, "AAAA", invocation_id="inv-1", claim_id="c1", rejected_csv=rej_csv))
        self.assertFalse(campaign_state.locked_reserve_mpnn_sequence(
            out_dir, mpnn_csv, "AAAA", invocation_id="inv-1", claim_id="c2", rejected_csv=rej_csv))
        campaign_state.locked_append_dict_csv_row(rej_csv, {"Design": "D1", "Sequence": "AAAA", "pLDDT": 1})
        campaign_state.locked_release_mpnn_sequence(out_dir, "AAAA", invocation_id="inv-1", claim_id="c1")

        # Reserve BBBB then simulate crash without writing CSV; owner retires stale reservations on resume
        self.assertTrue(campaign_state.locked_reserve_mpnn_sequence(
            out_dir, mpnn_csv, "BBBB", invocation_id="inv-1", claim_id="c1", rejected_csv=rej_csv))
        campaign_state.clear_stale_mpnn_reservations(out_dir, "inv-2")
        self.assertEqual([c["seq"] for c in campaign_state.locked_filter_unseen_mpnn_sequences(
            out_dir, mpnn_csv, cands, rejected_csv=rej_csv)], ["BBBB", "CCCC"])

        # Stale worker trying to release inv-2's active reservation must NOT erase it
        self.assertTrue(campaign_state.locked_reserve_mpnn_sequence(
            out_dir, mpnn_csv, "BBBB", invocation_id="inv-2", claim_id="c9", rejected_csv=rej_csv))
        campaign_state.locked_release_mpnn_sequence(out_dir, "BBBB", invocation_id="inv-1", claim_id="c1")
        self.assertFalse(campaign_state.locked_reserve_mpnn_sequence(
            out_dir, mpnn_csv, "BBBB", invocation_id="inv-2", claim_id="c10", rejected_csv=rej_csv))

    def test_rerank_rollback_on_rename_and_replace_and_verified_zip(self):
        out_dir = Path(self.tmp.name) / "rerank_rollback"
        paths = campaign_state.generate_directories(out_dir)
        traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
        campaign_state.locked_ensure_csv(out_dir / "trajectory_stats.csv", traj_labels)
        mpnn_csv = out_dir / "mpnn_design_stats.csv"
        final_csv = out_dir / "final_design_stats.csv"
        campaign_state.locked_ensure_csv(mpnn_csv, design_labels)
        row = {l: "" for l in design_labels}
        row.update({"Design": "D1_mpnn1", "Sequence": "AAA", "Average_i_pTM": "0.8"})
        campaign_state.locked_append_csv_row(mpnn_csv, [row[l] for l in design_labels])
        (Path(paths["Accepted"]) / "D1_mpnn1_model1.pdb").write_text("GOOD\n")

        cstate = campaign_state.CampaignState(out_dir)
        cstate.start_invocation(
            invocation_id="inv-r", target_designs=1, max_trajectories=None,
            max_attempts=None, rank_by="Average_i_pTM", workers_planned=1, design_paths=paths,
        )
        campaign_state.finalize_ranked_outputs(
            paths, mpnn_csv, final_labels, final_csv,
            {"zip_animations": False, "zip_plots": False},
            {"number_of_final_designs": 1}, design_labels, finalize=True,
            on_before_publish=lambda: cstate.begin_finalization(expected_invocation_id="inv-r"),
        )
        cstate.mark_finalized(
            stop_reason="goal_reached", rank_by="Average_i_pTM", design_paths=paths,
            ranked_designs=1, goal_reached=True, expected_invocation_id="inv-r",
        )

        # Case 1: fail right between moving old Ranked aside and renaming staging -> Ranked
        real_rename = os.rename
        def _fail_staging_rename(src, dst):
            if Path(dst) == Path(paths["Accepted/Ranked"]) and ".Ranked.staging." in str(src):
                raise OSError("simulated rename failure")
            return real_rename(src, dst)

        with patch.object(campaign_state.os, "rename", side_effect=_fail_staging_rename):
            with self.assertRaises(OSError):
                campaign_state.finalize_ranked_outputs(
                    paths, mpnn_csv, final_labels, final_csv,
                    {"zip_animations": False, "zip_plots": False},
                    {"number_of_final_designs": 1}, design_labels, finalize=True,
                    on_before_publish=lambda: cstate.begin_finalization(expected_invocation_id="inv-r"),
                )
        self.assertFalse(cstate.read()["finalized"])
        self.assertEqual(cstate.read()["status"], "finalizing")
        _verify_ranked_inventory(out_dir, 1)

        # Case 2: fail on final_design_stats.csv os.replace
        real_replace = os.replace
        def _fail_only_final_csv_replace(src, dst):
            if Path(dst) == final_csv:
                raise OSError("simulated preemption")
            return real_replace(src, dst)

        with patch.object(campaign_state.os, "replace", side_effect=_fail_only_final_csv_replace):
            with self.assertRaises(OSError):
                campaign_state.finalize_ranked_outputs(
                    paths, mpnn_csv, final_labels, final_csv,
                    {"zip_animations": False, "zip_plots": False},
                    {"number_of_final_designs": 1}, design_labels, finalize=True,
                    on_before_publish=lambda: cstate.begin_finalization(expected_invocation_id="inv-r"),
                )
        self.assertFalse(cstate.read()["finalized"])
        _verify_ranked_inventory(out_dir, 1)

        # Safe ZIP test
        anim_dir = Path(paths["Trajectory/Animation"])
        (anim_dir / "a.html").write_text("<html>a</html>")
        campaign_state._zip_and_empty_folder(anim_dir, ".html")
        self.assertFalse((anim_dir / "a.html").exists())
        self.assertTrue((anim_dir.parent / "Animation.zip").is_file())

    def test_multiprocess_csv_file_locking_stress_zero_collisions(self):
        """Stress-test POSIX flock across 4 concurrent processes writing all 5 shared CSVs."""
        out_dir = Path(self.tmp.name) / "csv_stress"
        out_dir.mkdir()
        traj_csv = out_dir / "trajectory_stats.csv"
        mpnn_csv = out_dir / "mpnn_design_stats.csv"
        final_csv = out_dir / "final_design_stats.csv"
        fail_csv = out_dir / "failure_csv.csv"
        rej_csv = out_dir / "rejected_mpnn_full_stats.csv"
        campaign_state.locked_ensure_csv(traj_csv, ["Design", "Worker", "Iter"])
        campaign_state.locked_ensure_csv(mpnn_csv, ["Design", "Sequence", "Average_i_pTM"])
        campaign_state.locked_ensure_csv(final_csv, ["Rank", "Design", "Sequence", "Average_i_pTM"])
        campaign_state.locked_init_failure_csv(fail_csv, ROOT / "settings_filters/default_filters.json")
        campaign_state.locked_ensure_csv(rej_csv, ["Design", "Sequence", "pLDDT"])

        # Simulate a torn trailing line before workers start to test auto-recovery
        with traj_csv.open("ab") as stream:
            stream.write(b"TORN_HALF_ROW,0")

        hammer_code = r"""
import importlib.util, sys
from pathlib import Path
root, out_dir, wid = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
spec = importlib.util.spec_from_file_location("cs", root / "functions/campaign_state.py")
cs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cs)
for i in range(40):
    cs.locked_append_csv_row(out_dir / "trajectory_stats.csv", [f"W{wid}_I{i}", wid, i])
    cs.locked_append_csv_row(out_dir / "mpnn_design_stats.csv", [f"W{wid}_I{i}_mpnn1", f"SEQ_{wid}_{i}", "0.80"])
    cs.locked_append_csv_row(out_dir / "final_design_stats.csv", [i + 1, f"W{wid}_I{i}_mpnn1", f"SEQ_{wid}_{i}", "0.80"])
    cs.locked_update_failure_csv(out_dir / "failure_csv.csv", {"Trajectory_Clashes": 1, f"CustomCol_{wid}": 1})
    cs.locked_append_dict_csv_row(
        out_dir / "rejected_mpnn_full_stats.csv",
        {"Design": f"W{wid}_I{i}", "Sequence": "AAA", "pLDDT": 1, f"CustomCol_{wid}": 1},
        default_columns=["Design", "Sequence", "pLDDT"],
        missing_fill=0,
    )
"""
        procs = [
            subprocess.Popen([sys.executable, "-c", hammer_code, str(ROOT), str(out_dir), str(w)])
            for w in range(4)
        ]
        for proc in procs:
            self.assertEqual(proc.wait(timeout=30), 0)

        for csv_p in (traj_csv, mpnn_csv, final_csv):
            with csv_p.open(newline="", encoding="utf-8") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 160, msg=f"{csv_p.name} lost rows")
            self.assertEqual(len({r["Design"] for r in rows}), 160)

        with fail_csv.open(newline="", encoding="utf-8") as stream:
            frow = next(csv.DictReader(stream))
        self.assertEqual(int(frow["Trajectory_Clashes"]), 160)
        for w in range(4):
            self.assertEqual(int(frow[f"CustomCol_{w}"]), 40)

        with rej_csv.open(newline="", encoding="utf-8") as stream:
            rreader = csv.DictReader(stream)
            rcols = list(rreader.fieldnames or [])
            rrows = list(rreader)
        self.assertEqual(len(rrows), 160)
        for w in range(4):
            self.assertIn(f"CustomCol_{w}", rcols)
            self.assertEqual(sum(int(r[f"CustomCol_{w}"]) for r in rrows), 40)

class DriverStateTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def test_discard_metal_batched_design_queue_discards_before_releasing_claims(self):
        fn_node = next(
            n for n in ast.walk(source)
            if isinstance(n, ast.FunctionDef) and n.name == '_discard_metal_batched_design_queue'
        )
        mod = compile(ast.fix_missing_locations(ast.Module(body=[fn_node], type_ignores=[])), str(ROOT / 'bindcraft.py'), 'exec')
        events = []

        class FakeOutcome:
            def __init__(self, name):
                self.name = name

            def discard_staged(self):
                events.append(('discard', self.name))

        class FakeLedger:
            def finish_trajectory(self, cid, worker_id, *, completed, design_paths, expected_invocation_id):
                events.append(('finish', cid, completed))

        ns = {
            '_metal_batched_design_queue': [
                ('cid-1', object(), FakeOutcome('sib1')),
                ('cid-2', object(), FakeOutcome('sib2')),
            ],
            '_ledger': FakeLedger(),
            '_state_worker_id': 0,
            'design_paths': {},
            '_invocation_id': 'inv-1',
        }
        exec(mod, ns)
        ns['_discard_metal_batched_design_queue']()
        self.assertEqual(ns['_metal_batched_design_queue'], [])
        self.assertEqual(
            events,
            [('discard', 'sib1'), ('finish', 'cid-1', False), ('discard', 'sib2'), ('finish', 'cid-2', False)],
        )

    def test_ledger_check_stop_before_queued_claim_enforces_low_acceptance_rate(self):
        import bindcraft_stdlib
        CampaignState = bindcraft_stdlib.load_campaign_state(repo_root=ROOT).CampaignState

        root = Path(self.tmp.name) / 'queued-stop'
        paths = {}
        for key in ('Trajectory', 'Trajectory/LowConfidence', 'Trajectory/Clashing', 'Accepted', 'Accepted/Ranked', 'MPNN'):
            d = root / key
            d.mkdir(parents=True, exist_ok=True)
            paths[key] = str(d)
        ledger = CampaignState(root)
        ledger.start_invocation(
            invocation_id='inv-q',
            target_designs=10,
            max_trajectories=None,
            max_attempts=4,
            rank_by='Average_i_pTM',
            workers_planned=1,
            design_paths=paths,
        )
        c0, stop0, _ = ledger.claim_trajectory(0, design_paths=paths, enable_rejection_check=True, start_monitoring=1, acceptance_rate=0.5, expected_invocation_id='inv-q')
        c1, stop1, _ = ledger.claim_trajectory(0, design_paths=paths, enable_rejection_check=True, start_monitoring=1, acceptance_rate=0.5, expected_invocation_id='inv-q')
        self.assertIsNotNone(c0)
        self.assertIsNotNone(c1)
        self.assertIsNone(stop0)
        self.assertIsNone(stop1)
        # Complete slot 0 with zero accepted designs -> completed=1 >= start_monitoring=1 and 0/1 < 0.5.
        ledger.finish_trajectory(c0, 0, completed=True, design_paths=paths, expected_invocation_id='inv-q')
        reason = ledger.check_stop_before_queued_claim(
            design_paths=paths,
            enable_rejection_check=True,
            start_monitoring=1,
            acceptance_rate=0.5,
            expected_invocation_id='inv-q',
        )
        self.assertEqual(reason, 'low_acceptance_rate')
        # Releasing queued sibling c1 with completed=False leaves completed_trajectories == 1.
        ledger.finish_trajectory(c1, 0, completed=False, design_paths=paths, expected_invocation_id='inv-q')
        self.assertEqual(ledger.completed_trajectories_count(), 1)

if __name__ == "__main__":
    unittest.main()
