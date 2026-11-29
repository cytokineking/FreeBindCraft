"""Tests for BindCraft2-style multi-GPU coordination, locked outputs, and exhaustion state."""
from __future__ import annotations

import argparse
import ast
import contextlib
import csv
import filecmp
import importlib.util
import io
import json
import os
from pathlib import Path
import re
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
scheduler_mod = _load("test_traj_sched_multi_mod", "functions/trajectory_scheduler.py")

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
    env = {
        "argparse": argparse,
        "DEFAULT_TRAJECTORY_REPEATS": 5,
        "DEFAULT_TRAJECTORY_ACCEPTED_DESIGNS": 1,
    }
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


# Inline synthetic worker executed via subprocess.Popen to stress real multi-process locking.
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
ts = load("_w_ts", "functions/trajectory_scheduler.py")

worker_id = int(os.environ["BINDCRAFT_WORKER_ID"])
worker_count = int(os.environ["BINDCRAFT_WORKER_COUNT"])
inv_id = os.environ.get("BINDCRAFT_INVOCATION_ID")
bin_count_raw = os.environ.get("BINDCRAFT_SCHEDULER_BIN_COUNT")
bin_count = int(bin_count_raw) if (bin_count_raw and bin_count_raw.isdigit()) else None

if mode == "silent_exit":
    sys.exit(0)

if mode == "fail_worker1" and worker_id == 1:
    # Claim one trajectory, do not write a PDB, and crash immediately.
    paths = cs.generate_directories(out_dir)
    state = cs.CampaignState(out_dir)
    claim_id, reason, _ = state.claim_trajectory(
        worker_id, design_paths=paths, expected_invocation_id=inv_id
    )
    if claim_id is not None:
        state.reserve_design_name(
            claim_id, f"FAIL_l80_s{worker_id}", paths, expected_invocation_id=inv_id
        )
    sys.exit(17)

paths = cs.generate_directories(out_dir)
traj_labels, design_labels, _ = cs.generate_dataframe_labels()
traj_csv = out_dir / "trajectory_stats.csv"
mpnn_csv = out_dir / "mpnn_design_stats.csv"
failure_csv = out_dir / "failure_csv.csv"
state = cs.CampaignState(out_dir)

rng = random.Random(1000 + worker_id)
sched_path = out_dir / f".trajectory-schedule.worker{worker_id}.json"
sched_id = ts.scheduling_identity(
    {"starting_pdb": str(out_dir / "target.pdb"), "lengths": [65, 200], "number_of_final_designs": 4},
    {"weights": 1},
    {"f": 1},
    worker_id=worker_id,
    worker_count=worker_count,
    bin_count=bin_count,
)
checkpoint = None
enable_rej = (mode == "low_acceptance")

while True:
    if checkpoint is not None and checkpoint.inflight is not None:
        assert checkpoint.finish_attempt(cs.accepted_pdb_names(paths))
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

    accepted_now = cs.accepted_pdb_names(paths)
    if checkpoint is None:
        checkpoint = ts.TrajectoryScheduleCheckpoint(
            sched_path, sched_id, 65, 200, 10, None, accepted_now,
            shared_output=True, worker_id=worker_id, worker_count=worker_count,
            bin_count=bin_count,
        )
    length = checkpoint.scheduler.next_length(10)
    design_name = None
    for _ in range(32):
        candidate = f"BINDER_l{length}_s{rng.randint(1, 999999)}"
        if state.reserve_design_name(claim_id, candidate, paths, expected_invocation_id=inv_id):
            design_name = candidate
            break
    assert design_name is not None
    assert checkpoint.begin_attempt(design_name, cs.accepted_pdb_names(paths))

    time.sleep(rng.uniform(0.005, 0.02))
    # Decide deterministically (independent of which worker wins a claim) whether to accept
    accept = False
    if mode == "goal":
        accept = True
    elif mode == "exhaust_partial":
        # Exactly 2 accepted designs across the campaign regardless of worker scheduling
        accept = len(cs.matched_accepted_designs(paths, mpnn_csv)) < 2 and (worker_id in (0, 1))
    elif mode == "max_attempts":
        accept = len(cs.matched_accepted_designs(paths, mpnn_csv)) < 1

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

if checkpoint is not None and checkpoint.inflight is not None:
    assert checkpoint.finish_attempt(cs.accepted_pdb_names(paths))
"""


class MultiGpuCliAndConfigTests(unittest.TestCase):
    def test_bindcraft2_nomenclature_flags_parse_and_validate(self):
        defaults = _parse_cli()
        self.assertIsNone(defaults.auto_multi_gpu)
        self.assertIsNone(defaults.gpu_ids)
        self.assertIsNone(defaults.design_workers)
        self.assertIsNone(defaults.workers_per_gpu)
        self.assertIsNone(defaults.max_workers_per_gpu)
        self.assertIsNone(defaults.worker_launch_stagger)
        self.assertFalse(defaults.finalize_only)

        parsed = _parse_cli(
            "--no-auto-multi-gpu",
            "--gpu-ids", "0,1",
            "--design-workers", "4",
            "--workers-per-gpu", "auto",
            "--max-workers-per-gpu", "2",
            "--worker-launch-stagger", "1.5",
            "--finalize-only",
        )
        self.assertFalse(parsed.auto_multi_gpu)
        self.assertEqual(parsed.gpu_ids, "0,1")
        self.assertEqual(parsed.design_workers, 4)
        self.assertEqual(parsed.workers_per_gpu, "auto")
        self.assertEqual(parsed.max_workers_per_gpu, 2)
        self.assertEqual(parsed.worker_launch_stagger, 1.5)
        self.assertTrue(parsed.finalize_only)

        for bad in (
            ("--design-workers", "0"),
            ("--max-workers-per-gpu", "-1"),
            ("--workers-per-gpu", "0"),
            ("--workers-per-gpu", "many"),
            ("--worker-launch-stagger", "-0.5"),
        ):
            with self.subTest(bad=bad), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as caught:
                    _parse_cli(*bad)
                self.assertEqual(caught.exception.code, 2)

    def test_precedence_cli_over_env_over_json_over_default(self):
        adv = {
            "auto_multi_gpu": False,
            "gpu_ids": "0",
            "design_workers": 2,
            "workers_per_gpu": 2,
            "max_workers_per_gpu": 4,
            "worker_launch_stagger": 3.0,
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
        }
        with patch.dict(os.environ, env_patch, clear=False):
            cfg_env = design_workers.resolve_multi_gpu_config(_parse_cli(), adv)
        self.assertTrue(cfg_env["auto_multi_gpu"])
        self.assertEqual(cfg_env["gpu_ids"], "0,1")
        self.assertEqual(cfg_env["design_workers"], 6)
        self.assertEqual(cfg_env["workers_per_gpu"], "auto")
        self.assertEqual(cfg_env["max_workers_per_gpu"], 3)
        self.assertEqual(cfg_env["worker_launch_stagger"], 0.5)

        # CLI beats env
        cli = _parse_cli(
            "--no-auto-multi-gpu",
            "--gpu-ids", "1",
            "--design-workers", "1",
            "--workers-per-gpu", "1",
            "--max-workers-per-gpu", "2",
            "--worker-launch-stagger", "0",
        )
        with patch.dict(os.environ, env_patch, clear=False):
            cfg_cli = design_workers.resolve_multi_gpu_config(cli, adv)
        self.assertFalse(cfg_cli["auto_multi_gpu"])
        self.assertEqual(cfg_cli["gpu_ids"], "1")
        self.assertEqual(cfg_cli["design_workers"], 1)
        self.assertEqual(cfg_cli["workers_per_gpu"], 1)
        self.assertEqual(cfg_cli["max_workers_per_gpu"], 2)
        self.assertEqual(cfg_cli["worker_launch_stagger"], 0.0)

    def test_plan_design_workers_multi_gpu_budget_and_tmol_headroom(self):
        fake_gpus = [f"GPU-00000000-0000-0000-0000-00000000000{i}" for i in range(4)]
        fake_mem = {gpu: (94.0, 96.0) for gpu in fake_gpus}

        with patch.object(design_workers, "visible_design_gpus", return_value=fake_gpus), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value=fake_mem), \
             patch.object(design_workers, "available_host_memory_gb", return_value=256.0):
            # Default: 1 worker per visible GPU -> 4 workers across 4 cards
            base_cfg = design_workers.resolve_multi_gpu_config(_parse_cli(), {})
            plan = design_workers.plan_design_workers(base_cfg, residue_count=250, backend="tmol")
            self.assertEqual(len(plan), 4)
            self.assertEqual([w["card"] for w in plan], [0, 1, 2, 3])
            self.assertEqual([w["memory_fraction"] for w in plan], [0.0, 0.0, 0.0, 0.0])

            # Trajectory budget < GPU count caps fan-out to budget
            capped = design_workers.plan_design_workers(base_cfg, residue_count=250, trajectory_budget=2, backend="tmol")
            self.assertEqual(len(capped), 2)
            self.assertEqual([w["card"] for w in capped], [0, 1])

            # Subset via --gpu-ids 1,3
            subset_cfg = design_workers.resolve_multi_gpu_config(_parse_cli("--gpu-ids", "1,3"), {})
            subset = design_workers.plan_design_workers(subset_cfg, residue_count=250, backend="tmol")
            self.assertEqual([w["gpu"] for w in subset], [fake_gpus[1], fake_gpus[3]])

            # Packing 2 workers per GPU scales XLA memory_fraction accounting for tmol reserve
            packed_cfg = design_workers.resolve_multi_gpu_config(
                _parse_cli("--gpu-ids", "0,1", "--workers-per-gpu", "2"), {}
            )
            packed = design_workers.plan_design_workers(packed_cfg, residue_count=250, backend="tmol")
            self.assertEqual(len(packed), 4)
            # Rung 0 spreads across cards 0,1 before rung 1
            self.assertEqual([w["card"] for w in packed], [0, 1, 0, 1])
            self.assertTrue(all(0.35 < w["memory_fraction"] < 0.50 for w in packed))

            # Invalid GPU ID raises ValueError
            bad_cfg = design_workers.resolve_multi_gpu_config(_parse_cli("--gpu-ids", "9"), {})
            with self.assertRaisesRegex(ValueError, "not visible"):
                design_workers.plan_design_workers(bad_cfg)


class MultiWorkerSchedulerTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def test_identity_is_path_independent_and_worker_scoped(self):
        dir_a = Path(self.tmp.name) / "host_a"
        dir_b = Path(self.tmp.name) / "host_b"
        dir_a.mkdir()
        dir_b.mkdir()
        pdb_a = dir_a / "PDL1.pdb"
        pdb_b = dir_b / "PDL1.pdb"
        pdb_a.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000\n")
        pdb_b.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000\n")

        t_a = {"starting_pdb": str(pdb_a), "lengths": [65, 200], "number_of_final_designs": 20, "design_path": "/a"}
        t_b = {"starting_pdb": str(pdb_b), "lengths": [65, 200], "number_of_final_designs": 20, "design_path": "/b"}
        id_a = scheduler_mod.scheduling_identity(t_a, {"weights": 1, "gpu_ids": "0"}, {"f": 1})
        id_b = scheduler_mod.scheduling_identity(t_b, {"weights": 1, "gpu_ids": "0,1"}, {"f": 1})
        self.assertEqual(id_a, id_b)

        # Multi-worker identities differ across worker_id and worker_count
        id_w0_2 = scheduler_mod.scheduling_identity(t_a, {"weights": 1}, {"f": 1}, worker_id=0, worker_count=2)
        id_w1_2 = scheduler_mod.scheduling_identity(t_a, {"weights": 1}, {"f": 1}, worker_id=1, worker_count=2)
        id_w0_4 = scheduler_mod.scheduling_identity(t_a, {"weights": 1}, {"f": 1}, worker_id=0, worker_count=4)
        self.assertEqual(len({id_a, id_w0_2, id_w1_2, id_w0_4}), 4)

    def test_four_workers_partition_bins_even_for_goal_one_and_ignore_sibling_pdbs(self):
        # Even with remaining_designs=1, 4 workers get 4 distinct initial lengths
        initial_lengths = []
        for wid in range(4):
            sched = scheduler_mod.TrajectoryLengthScheduler(
                65, 200, remaining_designs=1, worker_id=wid, worker_count=4
            )
            initial_lengths.append(sched.next_length(1))
        self.assertEqual(initial_lengths, [82, 116, 150, 184])

        # Shared output checkpoint absorbs sibling PDBs without resetting history
        cp_path = Path(self.tmp.name) / ".trajectory-schedule.worker0.json"
        accepted = set()
        cp = scheduler_mod.TrajectoryScheduleCheckpoint(
            cp_path, "id-w0", 65, 200, 10, None, accepted,
            shared_output=True, worker_id=0, worker_count=2,
        )
        length0 = cp.scheduler.next_length(10)
        self.assertEqual(length0, 82)
        # Sibling adds a PDB before begin_attempt
        accepted.add("UBQ_l116_s999_mpnn1_model1.pdb")
        self.assertTrue(cp.begin_attempt("UBQ_l82_s1", accepted))
        # Another sibling adds a PDB while worker 0's attempt is in flight, AND worker 0 accepts 1
        accepted.add("UBQ_l116_s888_mpnn1_model1.pdb")
        accepted.add("UBQ_l82_s1_mpnn1_model1.pdb")
        self.assertTrue(cp.finish_attempt(accepted))
        self.assertEqual(cp.scheduler.bins[0].accepted, 1)
        # Worker 0 advances to bin 2 (150), NOT bin 1 (116) owned by worker 1
        self.assertEqual(cp.scheduler.next_length(8), 150)

        # Resume after sibling adds another PDB still succeeds cleanly
        accepted.add("UBQ_l184_s777_mpnn1_model1.pdb")
        resumed = scheduler_mod.TrajectoryScheduleCheckpoint(
            cp_path, "id-w0", 65, 200, 7, None, accepted,
            shared_output=True, worker_id=0, worker_count=2,
        )
        self.assertEqual(resumed.scheduler.next_length(7), 150)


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
        bin_count = design_workers.compute_scheduler_bin_count(65, 200, target_designs, worker_count)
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

    def test_four_workers_trajectory_exhaustion_with_partial_designs(self):
        code, out_dir, state = self._run_pool(
            "exhaust_partial", "exhaust_partial", worker_count=4, target_designs=10, max_trajectories=6
        )
        self.assertEqual(code, 0)
        self.assertEqual(state["status"], "completed")
        self.assertEqual(state["stop_reason"], "max_trajectories_reached")
        self.assertFalse(state["goal_reached"])
        self.assertTrue(state["exhausted"])
        self.assertTrue(state["finalized"])
        # Zero budget overshoot across 4 concurrent workers
        self.assertEqual(state["completed_trajectories"], 6)
        self.assertGreaterEqual(state["accepted_designs"], 1)
        self.assertEqual(state["ranked_designs"], state["accepted_designs"])
        _verify_ranked_inventory(out_dir, state["accepted_designs"])
        # Verify locked failure_csv.csv lost zero updates (clashing = 6 - accepted)
        with (out_dir / "failure_csv.csv").open(newline="", encoding="utf-8") as stream:
            fail_row = next(csv.DictReader(stream))
        expected_clashes = 6 - state["accepted_designs"]
        self.assertEqual(int(fail_row["Trajectory_Clashes"]), expected_clashes)
        self.assertEqual(int(fail_row["pLDDT"]), expected_clashes)

    def test_four_workers_trajectory_exhaustion_with_zero_accepted(self):
        code, out_dir, state = self._run_pool(
            "exhaust_zero", "exhaust_zero", worker_count=4, target_designs=5, max_trajectories=4
        )
        self.assertEqual(code, 0)
        self.assertEqual(state["status"], "completed")
        self.assertEqual(state["stop_reason"], "max_trajectories_reached")
        self.assertFalse(state["goal_reached"])
        self.assertTrue(state["exhausted"])
        self.assertTrue(state["finalized"])
        self.assertEqual(state["completed_trajectories"], 4)
        self.assertEqual(state["accepted_designs"], 0)
        self.assertEqual(state["ranked_designs"], 0)
        _verify_ranked_inventory(out_dir, 0)

    def test_four_workers_shared_max_attempts_cap(self):
        code, out_dir, state = self._run_pool(
            "max_attempts", "max_attempts", worker_count=4, target_designs=10, max_attempts=5
        )
        self.assertEqual(code, 0)
        self.assertEqual(state["status"], "completed")
        self.assertEqual(state["stop_reason"], "max_attempts_reached")
        self.assertFalse(state["goal_reached"])
        self.assertTrue(state["exhausted"])
        self.assertTrue(state["finalized"])
        self.assertEqual(state["invocation_completed_attempts"], 5)
        self.assertEqual(state["completed_trajectories"], 5)
        self.assertEqual(state["accepted_designs"], 1)
        _verify_ranked_inventory(out_dir, 1)

    def test_low_acceptance_rate_stops_and_finalizes(self):
        code, out_dir, state = self._run_pool(
            "low_acc", "low_acceptance", worker_count=2, target_designs=10,
            max_trajectories=50, enable_rejection_check=True,
        )
        self.assertEqual(code, 0)
        self.assertEqual(state["status"], "completed")
        self.assertEqual(state["stop_reason"], "low_acceptance_rate")
        self.assertFalse(state["goal_reached"])
        self.assertTrue(state["exhausted"])
        self.assertTrue(state["finalized"])
        self.assertLess(state["completed_trajectories"], 50)
        _verify_ranked_inventory(out_dir, 0)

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

    def test_cli_finalize_only_runs_without_gpu_or_jax(self):
        out_dir = Path(self.tmp.name) / "finalize_cli"
        paths = campaign_state.generate_directories(out_dir)
        traj_labels, design_labels, _ = campaign_state.generate_dataframe_labels()
        traj_csv = out_dir / "trajectory_stats.csv"
        mpnn_csv = out_dir / "mpnn_design_stats.csv"
        campaign_state.locked_ensure_csv(traj_csv, traj_labels)
        campaign_state.locked_ensure_csv(mpnn_csv, design_labels)
        for idx, iptm in ((1, "0.61"), (2, "0.89")):
            tname = f"PDL1_l70_s{idx}"
            dname = f"{tname}_mpnn1"
            (Path(paths["Trajectory/Relaxed"]) / f"{tname}.pdb").write_text(f"TRAJ {tname}\n")
            trow = {label: "" for label in traj_labels}
            trow["Design"] = tname
            campaign_state.locked_append_csv_row(traj_csv, [trow[label] for label in traj_labels])
            row = {label: "" for label in design_labels}
            row["Design"] = dname
            row["Sequence"] = "A" * 70
            row["Average_i_pTM"] = iptm
            campaign_state.locked_append_csv_row(mpnn_csv, [row[label] for label in design_labels])
            (Path(paths["Accepted"]) / f"{dname}_model1.pdb").write_text(f"PDB {dname}\n")

        settings_json = out_dir / "settings.json"
        settings_json.write_text(json.dumps({
            "design_path": str(out_dir),
            "binder_name": "PDL1",
            "starting_pdb": str(ROOT / "example/PDL1.pdb"),
            "chains": "A",
            "target_hotspot_residues": "56",
            "lengths": [65, 100],
            "number_of_final_designs": 2,
        }))

        # Run using plain system python3 (no JAX/torch/pandas installed!) to prove zero GPU deps
        proc = subprocess.run(
            [
                sys.executable, str(ROOT / "bindcraft.py"),
                "--finalize-only",
                "--settings", str(settings_json),
                "--filters", str(ROOT / "settings_filters/default_filters.json"),
                "--advanced", str(ROOT / "settings_advanced/default_4stage_multimer.json"),
            ],
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr + proc.stdout)
        _verify_ranked_inventory(out_dir, 2, goal_target=2)
        with (out_dir / "final_design_stats.csv").open(newline="", encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual([r["Design"] for r in rows], ["PDL1_l70_s2_mpnn1", "PDL1_l70_s1_mpnn1"])
        state = campaign_state.read_campaign_state(out_dir)
        self.assertEqual(state["status"], "completed")
        self.assertEqual(state["stop_reason"], "goal_reached")
        self.assertTrue(state["finalized"])


class CodexHardeningAndCsvLockingTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.worker_script = Path(self.tmp.name) / "synthetic_worker.py"
        self.worker_script.write_text(_SYNTHETIC_WORKER_SCRIPT, encoding="utf-8")

    def _write_settings(self, out_dir: Path, *, target_designs: int = 2, max_trajectories=False):
        settings = out_dir.parent / f"{out_dir.name}_settings.json"
        advanced = out_dir.parent / f"{out_dir.name}_advanced.json"
        settings.write_text(json.dumps({
            "design_path": str(out_dir),
            "binder_name": "PDL1",
            "starting_pdb": str(ROOT / "example/PDL1.pdb"),
            "chains": "A",
            "target_hotspot_residues": "56",
            "lengths": [65, 100],
            "number_of_final_designs": target_designs,
        }))
        adv_data = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
        adv_data["max_trajectories"] = max_trajectories
        advanced.write_text(json.dumps(adv_data))
        return settings, advanced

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

    def test_stray_inherited_worker_id_rejected(self):
        out_dir = Path(self.tmp.name) / "stray_worker"
        out_dir.mkdir()
        settings, advanced = self._write_settings(out_dir, target_designs=1)
        env = dict(os.environ, BINDCRAFT_WORKER_ID="0", BINDCRAFT_WORKER_COUNT="2")
        env.pop("BINDCRAFT_COORDINATOR_PID", None)
        env.pop("BINDCRAFT_INVOCATION_ID", None)
        proc = subprocess.run(
            [
                sys.executable, str(ROOT / "bindcraft.py"),
                "--settings", str(settings),
                "--filters", str(ROOT / "settings_filters/default_filters.json"),
                "--advanced", str(advanced),
            ],
            env=env, capture_output=True, text=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("BINDCRAFT_WORKER_ID", proc.stderr)

    def test_orphan_and_empty_accepted_pdbs_cannot_certify_goal_reached(self):
        out_dir = Path(self.tmp.name) / "orphan_goal"
        paths = campaign_state.generate_directories(out_dir)
        traj_labels, design_labels, _ = campaign_state.generate_dataframe_labels()
        campaign_state.locked_ensure_csv(out_dir / "trajectory_stats.csv", traj_labels)
        campaign_state.locked_ensure_csv(out_dir / "mpnn_design_stats.csv", design_labels)
        # Orphan PDB (no MPNN row) + empty PDB + bad suffix PDB
        (Path(paths["Accepted"]) / "ORPHAN_l70_s1_mpnn1_model1.pdb").write_text("ATOM\n")
        (Path(paths["Accepted"]) / "EMPTY_l70_s2_mpnn1_model1.pdb").write_text("")
        (Path(paths["Accepted"]) / "BADNAME.pdb").write_text("ATOM\n")
        settings, advanced = self._write_settings(out_dir, target_designs=1)

        proc = subprocess.run(
            [
                sys.executable, str(ROOT / "bindcraft.py"),
                "--finalize-only",
                "--settings", str(settings),
                "--filters", str(ROOT / "settings_filters/default_filters.json"),
                "--advanced", str(advanced),
            ],
            capture_output=True, text=True,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        state = campaign_state.read_campaign_state(out_dir)
        self.assertFalse(state["goal_reached"])
        self.assertEqual(state["ranked_designs"], 0)
        self.assertEqual(state["stop_reason"], "manual_finalization")

    def test_nonexistent_finalize_only_path_rejected_without_creating_dir(self):
        missing_dir = Path(self.tmp.name) / "does_not_exist"
        settings, advanced = self._write_settings(missing_dir, target_designs=1)
        proc = subprocess.run(
            [
                sys.executable, str(ROOT / "bindcraft.py"),
                "--finalize-only",
                "--settings", str(settings),
                "--filters", str(ROOT / "settings_filters/default_filters.json"),
                "--advanced", str(advanced),
            ],
            capture_output=True, text=True,
        )
        self.assertEqual(proc.returncode, 2)
        self.assertFalse(missing_dir.exists())

    def test_already_exhausted_one_worker_resume_takes_cpu_fast_path(self):
        out_dir = Path(self.tmp.name) / "exhausted_fastpath"
        paths = campaign_state.generate_directories(out_dir)
        (Path(paths["Trajectory/Clashing"]) / "PDL1_l70_s1.pdb").write_text("CLASH\n")
        (Path(paths["Trajectory/Clashing"]) / "PDL1_l70_s2.pdb").write_text("CLASH\n")
        # Legacy CSV missing ipSAE column should still migrate on the fast path
        (out_dir / "trajectory_stats.csv").write_text("Design,Protocol\nPDL1_l70_s1,4stage\n")
        settings, advanced = self._write_settings(out_dir, target_designs=5, max_trajectories=2)

        # Runs under plain stdlib python3 (no JAX installed) with --no-auto-multi-gpu!
        proc = subprocess.run(
            [
                sys.executable, str(ROOT / "bindcraft.py"),
                "--no-auto-multi-gpu",
                "--settings", str(settings),
                "--filters", str(ROOT / "settings_filters/default_filters.json"),
                "--advanced", str(advanced),
            ],
            capture_output=True, text=True,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr + proc.stdout)
        state = campaign_state.read_campaign_state(out_dir)
        self.assertEqual(state["status"], "completed")
        self.assertEqual(state["stop_reason"], "max_trajectories_reached")
        self.assertTrue(state["exhausted"])
        self.assertTrue(state["finalized"])
        with (out_dir / "trajectory_stats.csv").open(newline="") as stream:
            headers = next(csv.reader(stream))
        self.assertIn("ipSAE", headers)

    def test_unexpected_zero_exit_and_mixed_silent_worker_mark_campaign_failed(self):
        # Case A: all workers exit 0 silently
        out_dir = Path(self.tmp.name) / "silent_exit"
        paths = campaign_state.generate_directories(out_dir)
        traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
        campaign_state.locked_ensure_csv(out_dir / "trajectory_stats.csv", traj_labels)
        campaign_state.locked_ensure_csv(out_dir / "mpnn_design_stats.csv", design_labels)
        cstate = campaign_state.CampaignState(out_dir)
        cstate.start_invocation(
            invocation_id="inv-silent", target_designs=5, max_trajectories=None,
            max_attempts=None, rank_by="Average_i_pTM", workers_planned=2, design_paths=paths,
        )
        plan = [{"gpu": "GPU-0", "card": 0, "rung": 0}, {"gpu": "GPU-1", "card": 1, "rung": 0}]
        with contextlib.redirect_stdout(io.StringIO()):
            code = design_workers.launch_design_workers(
                plan,
                worker_command=[sys.executable, str(self.worker_script), str(ROOT), str(out_dir), "silent_exit"],
                log_directory=str(out_dir / "workers"),
                launch_stagger_seconds=0.0,
                campaign_state=cstate,
                design_paths=paths,
                finalize_campaign_fn=lambda check_cancelled=None: cstate.finalize_campaign(
                    design_paths=paths, mpnn_csv=out_dir / "mpnn_design_stats.csv",
                    final_labels=final_labels, final_csv=out_dir / "final_design_stats.csv",
                    advanced_settings={"zip_animations": False, "zip_plots": False},
                    target_settings={"number_of_final_designs": 5}, design_labels=design_labels,
                    rank_by="Average_i_pTM", stop_reason_kwargs={}, expected_invocation_id="inv-silent",
                    require_worker_reasons=True, check_cancelled=check_cancelled,
                ),
                invocation_id="inv-silent",
            )
        self.assertEqual(code, 1)
        state = campaign_state.read_campaign_state(out_dir)
        self.assertEqual(state["status"], "failed")
        self.assertEqual(state["stop_reason"], "unexpected_exit")
        self.assertFalse(state["finalized"])

        # Case B: mixed worker pool (worker 0 completes max_attempts=1 cleanly, worker 1 exits 0 silently)
        out_mix = Path(self.tmp.name) / "mixed_silent"
        paths_m = campaign_state.generate_directories(out_mix)
        campaign_state.locked_ensure_csv(out_mix / "trajectory_stats.csv", traj_labels)
        campaign_state.locked_ensure_csv(out_mix / "mpnn_design_stats.csv", design_labels)
        campaign_state.locked_init_failure_csv(out_mix / "failure_csv.csv", ROOT / "settings_filters/default_filters.json")
        cmix = campaign_state.CampaignState(out_mix)
        cmix.start_invocation(
            invocation_id="inv-mix", target_designs=5, max_trajectories=None,
            max_attempts=1, rank_by="Average_i_pTM", workers_planned=2, design_paths=paths_m,
        )
        mixed_script = Path(self.tmp.name) / "mixed_worker.py"
        mixed_script.write_text(
            "import os, sys, subprocess\n"
            "if os.environ['BINDCRAFT_WORKER_ID'] == '1': sys.exit(0)\n"
            "sys.exit(subprocess.call([sys.executable, sys.argv[1], sys.argv[2], sys.argv[3], 'max_attempts']))\n",
            encoding="utf-8",
        )
        with contextlib.redirect_stdout(io.StringIO()):
            mix_code = design_workers.launch_design_workers(
                plan,
                worker_command=[sys.executable, str(mixed_script), str(self.worker_script), str(ROOT), str(out_mix)],
                log_directory=str(out_mix / "workers"),
                launch_stagger_seconds=0.0,
                campaign_state=cmix,
                design_paths=paths_m,
                finalize_campaign_fn=lambda check_cancelled=None: cmix.finalize_campaign(
                    design_paths=paths_m, mpnn_csv=out_mix / "mpnn_design_stats.csv",
                    final_labels=final_labels, final_csv=out_mix / "final_design_stats.csv",
                    advanced_settings={"zip_animations": False, "zip_plots": False},
                    target_settings={"number_of_final_designs": 5}, design_labels=design_labels,
                    rank_by="Average_i_pTM", stop_reason_kwargs={}, expected_invocation_id="inv-mix",
                    require_worker_reasons=True, check_cancelled=check_cancelled,
                ),
                invocation_id="inv-mix",
            )
        self.assertEqual(mix_code, 1)
        mstate = campaign_state.read_campaign_state(out_mix)
        self.assertEqual(mstate["status"], "failed")
        self.assertEqual(mstate["stop_reason"], "unexpected_exit")

    def test_descendant_cleanup_and_real_sigterm_during_stagger(self):
        # 1) Descendant in worker process group is terminated even after leader exits
        marker = Path(self.tmp.name) / "descendant_survived"
        child_code = "import sys, time, pathlib; time.sleep(0.4); pathlib.Path(sys.argv[1]).write_text('alive')"
        leader_code = (
            "import subprocess, sys; "
            "subprocess.Popen([sys.executable, '-c', sys.argv[1], sys.argv[2]], "
            "stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); sys.exit(17)"
        )
        leader = subprocess.Popen(
            [sys.executable, "-c", leader_code, child_code, str(marker)],
            start_new_session=True,
        )
        leader.wait()
        design_workers._terminate_process_group(leader, grace_seconds=0.2)
        import time
        time.sleep(0.5)
        self.assertFalse(marker.exists(), "Descendant process survived leader exit and group cleanup")

        # 2) Real SIGTERM delivered to coordinator during launch stagger stops late worker launch
        out_sig = Path(self.tmp.name) / "stagger_sig"
        out_sig.mkdir()
        late_marker = out_sig / "late_worker_launched"
        coord_runner = Path(self.tmp.name) / "coord_stagger.py"
        coord_runner.write_text(
            "import importlib.util, os, sys\n"
            "from pathlib import Path\n"
            "root, out_dir = Path(sys.argv[1]), Path(sys.argv[2])\n"
            "def load(n, r):\n"
            "    s = importlib.util.spec_from_file_location(n, root / r)\n"
            "    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m\n"
            "cs = load('cs', 'functions/campaign_state.py')\n"
            "dw = load('dw', 'functions/design_workers.py')\n"
            "paths = cs.generate_directories(out_dir)\n"
            "cstate = cs.CampaignState(out_dir)\n"
            "cstate.start_invocation(invocation_id='inv-sig', target_designs=2, max_trajectories=None,\n"
            "    max_attempts=None, rank_by='Average_i_pTM', workers_planned=2, design_paths=paths)\n"
            "plan = [{'gpu': 'GPU-0', 'card': 0, 'rung': 0}, {'gpu': 'GPU-0', 'card': 0, 'rung': 1}]\n"
            "wcode = \"import os, time, pathlib; (pathlib.Path(os.environ['LATE']) if os.environ['BINDCRAFT_WORKER_ID']=='1' else pathlib.Path(os.environ['W0'])).write_text('1'); time.sleep(5)\"\n"
            "os.environ['LATE'] = str(out_dir / 'late_worker_launched')\n"
            "os.environ['W0'] = str(out_dir / 'w0_started')\n"
            "rc = dw.launch_design_workers(plan, worker_command=[sys.executable, '-c', wcode],\n"
            "    log_directory=str(out_dir / 'workers'), launch_stagger_seconds=3.0,\n"
            "    campaign_state=cstate, design_paths=paths,\n"
            "    finalize_campaign_fn=lambda check_cancelled=None: (0, None),\n"
            "    invocation_id='inv-sig', terminate_grace_seconds=0.5)\n"
            "sys.exit(rc)\n",
            encoding="utf-8",
        )
        import signal as _signal
        cproc = subprocess.Popen([sys.executable, str(coord_runner), str(ROOT), str(out_sig)])
        deadline = time.monotonic() + 5.0
        while not (out_sig / "w0_started").exists() and time.monotonic() < deadline:
            time.sleep(0.05)
        self.assertTrue((out_sig / "w0_started").exists())
        cproc.send_signal(_signal.SIGTERM)
        rc = cproc.wait(timeout=10)
        self.assertEqual(rc, 128 + int(_signal.SIGTERM))
        self.assertFalse(late_marker.exists(), "Worker 1 launched after SIGTERM during stagger")
        s = campaign_state.read_campaign_state(out_sig)
        self.assertEqual(s["status"], "failed")
        self.assertEqual(s["stop_reason"], "interrupted")

    def test_debug_pdbs_excluded_and_stale_claim_tracked_in_incomplete_downstream(self):
        out_dir = Path(self.tmp.name) / "debug_pdbs"
        paths = campaign_state.generate_directories(out_dir)
        relaxed = Path(paths["Trajectory/Relaxed"])
        (relaxed / "PDL1_l70_s1.pdb").write_text("TRAJ\n")
        (relaxed / "PDL1_l70_s1.debug_pdbfixer.pdb").write_text("DEBUG\n")
        (relaxed / "PDL1_l70_s1.debug_post_faspr.pdb").write_text("DEBUG\n")
        self.assertEqual(campaign_state.count_unique_trajectories(paths), 1)

        cstate = campaign_state.CampaignState(out_dir)
        inv1 = "inv-1"
        cstate.start_invocation(
            invocation_id=inv1, target_designs=5, max_trajectories=10, max_attempts=None,
            rank_by="Average_i_pTM", workers_planned=1, design_paths=paths,
        )
        claim_id, _, _ = cstate.claim_trajectory(0, design_paths=paths, expected_invocation_id=inv1)
        cstate.reserve_design_name(claim_id, "PDL1_l70_s2", paths, expected_invocation_id=inv1)
        # Simulate older PDB deleted while stale claim s2 landed before crash
        (relaxed / "PDL1_l70_s1.pdb").unlink()
        (Path(paths["Trajectory"]) / "PDL1_l70_s2.pdb").write_text("TRAJ2\n")
        resumed = cstate.start_invocation(
            invocation_id="inv-2", target_designs=5, max_trajectories=10, max_attempts=None,
            rank_by="Average_i_pTM", workers_planned=1, design_paths=paths,
        )
        self.assertEqual(resumed["completed_trajectories"], 2)
        self.assertIn("PDL1_l70_s2", resumed["incomplete_downstream_designs"])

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

    def test_invalid_limits_and_empty_gpu_ids_and_xla_vars_rejected(self):
        for bad in (0, -5, True, 1.5, "zero", "true"):
            with self.assertRaises(ValueError, msg=f"expected rejection for {bad!r}"):
                campaign_state.normalize_max_trajectories(bad)
        for ok in (None, False, ""):
            self.assertIsNone(campaign_state.normalize_max_trajectories(ok))
        for bad_target in (0, -1, True, "abc"):
            with self.assertRaises(ValueError):
                campaign_state.validate_target_designs(bad_target)
        with self.assertRaises(ValueError):
            design_workers._parse_nonnegative_float(float("nan"), "stagger")
        with self.assertRaises(ValueError):
            design_workers._parse_nonnegative_float(float("inf"), "stagger")
        with patch.object(design_workers, "visible_design_gpus", return_value=["1", "0"]):
            # Fallback numeric mask "1,0": visible ordinal "0" MUST resolve to first visible card ("1")
            self.assertEqual(design_workers.selected_design_gpus("0"), ["1"])
            for empty_val in ("", " , ", []):
                with self.assertRaises(ValueError):
                    design_workers.selected_design_gpus(empty_val)
        with patch.object(design_workers, "available_host_memory_gb", return_value=0.0):
            # Known zero host headroom must return ceiling 1, never 8
            self.assertEqual(design_workers.host_memory_worker_ceiling(2), 1)
        self.assertTrue(design_workers.has_explicit_xla_memory_env({"XLA_CLIENT_MEM_FRACTION": "0.5"}))
        # Missing VRAM telemetry must cap explicit workers_per_gpu > 1 down to 1
        with self.assertWarns(RuntimeWarning):
            n = design_workers.design_workers_per_gpu(
                {"workers_per_gpu": 2, "max_workers_per_gpu": 8}, free_gb=0.0, residue_count=200, total_gb=0.0
            )
        self.assertEqual(n, 1)

    def test_real_bindcraft_entrypoint_through_wildcard_import(self):
        """Run the actual bindcraft.py script (including `from functions import *`) with stubbed science."""
        out_dir = Path(self.tmp.name) / "real_entry"
        settings, advanced = self._write_settings(out_dir, target_designs=1, max_trajectories=2)
        runner = Path(self.tmp.name) / "real_entry_runner.py"
        runner.write_text(
            "import os, runpy, sys, types\n"
            "from pathlib import Path\n"
            "root, settings, filters_p, adv = sys.argv[1:5]\n"
            "sys.path.insert(0, root)\n"
            "# Build lightweight fake `functions` package whose `__all__` includes `campaign_state` module\n"
            "# to verify `from functions import *` NEVER shadows bindcraft.py's live ledger instance!\n"
            "import importlib.util\n"
            "cs_spec = importlib.util.spec_from_file_location('functions.campaign_state', Path(root) / 'functions/campaign_state.py')\n"
            "cs_mod = importlib.util.module_from_spec(cs_spec)\n"
            "cs_spec.loader.exec_module(cs_mod)\n"
            "fn_pkg = types.ModuleType('functions')\n"
            "fn_pkg.__path__ = [str(Path(root) / 'functions')]\n"
            "fn_pkg.campaign_state = cs_mod\n"
            "_seed_box = [40]\n"
            "class FakeNumpy:\n"
            "    @staticmethod\n"
            "    def arange(a, b): return list(range(a, b))\n"
            "    class random:\n"
            "        @staticmethod\n"
            "        def seed(x): pass\n"
            "        @staticmethod\n"
            "        def randint(lo, high=None, size=None, dtype=None):\n"
            "            _seed_box[0] += 1\n"
            "            return [_seed_box[0]]\n"
            "        @staticmethod\n"
            "        def choice(a): return int(a[0])\n"
            "fn_pkg.np = FakeNumpy\n"
            "fn_pkg.PYROSETTA_AVAILABLE = False\n"
            "fn_pkg.pr = None\n"
            "fn_pkg.check_jax_gpu = lambda: None\n"
            "fn_pkg.load_af2_models = lambda u: ([0], [0], True)\n"
            "fn_pkg.perform_advanced_settings_check = lambda a, b: a\n"
            "fn_pkg.load_helicity = lambda a: 0.0\n"
            "fn_pkg.copy_dict = lambda d: dict(d)\n"
            "fn_pkg.update_failures = cs_mod.locked_update_failure_csv\n"
            "fn_pkg.TrajectoryDesignRuntime = lambda: None\n"
            "def fake_hallucination(dname, *a, **k):\n"
            "    paths = a[8]\n"
            "    (Path(paths['Trajectory/Clashing']) / f'{dname}.pdb').write_text('CLASH\\n')\n"
            "    cs_mod.locked_update_failure_csv(a[9], 'Trajectory_Clashes')\n"
            "    return types.SimpleNamespace(_tmp={'best': {'aux': {'log': {'plddt': 0.5, 'ptm': 0.5, 'i_ptm': 0.1, 'pae': 10.0, 'i_pae': 10.0}}}}, aux={'log': {'terminate': 'Clashing'}})\n"
            "fn_pkg.binder_hallucination = fake_hallucination\n"
            "gen_mod = types.ModuleType('functions.generic_utils')\n"
            "gen_mod.insert_data = cs_mod.locked_append_csv_row\n"
            "bio_mod = types.ModuleType('functions.biopython_utils')\n"
            "bio_mod.clear_dssp_cache = lambda: None\n"
            "sys.modules['functions'] = fn_pkg\n"
            "sys.modules['functions.campaign_state'] = cs_mod\n"
            "sys.modules['functions.generic_utils'] = gen_mod\n"
            "sys.modules['functions.biopython_utils'] = bio_mod\n"
            "sys.argv = [str(Path(root) / 'bindcraft.py'), '--no-auto-multi-gpu', '--no-pyrosetta',\n"
            "    '--settings', settings, '--filters', filters_p, '--advanced', adv]\n"
            "runpy.run_path(str(Path(root) / 'bindcraft.py'), run_name='__main__')\n",
            encoding="utf-8",
        )
        proc = subprocess.run(
            [sys.executable, str(runner), str(ROOT), str(settings),
             str(ROOT / "settings_filters/default_filters.json"), str(advanced)],
            capture_output=True, text=True,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr + proc.stdout)
        state = campaign_state.read_campaign_state(out_dir)
        self.assertEqual(state["status"], "completed")
        self.assertEqual(state["stop_reason"], "max_trajectories_reached")
        self.assertEqual(state["completed_trajectories"], 2)
        self.assertTrue(state["exhausted"])
        self.assertTrue(state["finalized"])

    def test_coordinator_pinned_bins_disjoint_and_legacy_checkpoint_migrates(self):
        # Two workers with pinned bin_count=4 cannot overlap even when remaining_designs differs
        s0 = scheduler_mod.TrajectoryLengthScheduler(65, 200, 4, worker_id=0, worker_count=2, bin_count=4)
        s1 = scheduler_mod.TrajectoryLengthScheduler(65, 200, 3, worker_id=1, worker_count=2, bin_count=4)
        ranges0 = {(s0.bins[i].low, s0.bins[i].high) for i in s0._allowed_bins}
        ranges1 = {(s1.bins[i].low, s1.bins[i].high) for i in s1._allowed_bins}
        self.assertFalse(ranges0 & ranges1)

        # Pre-upgrade single-process checkpoint migrates seamlessly via legacy_identities
        pdb = Path(self.tmp.name) / "target.pdb"
        pdb.write_text("ATOM\n")
        target = {"design_path": str(self.tmp.name), "starting_pdb": str(pdb), "lengths": [65, 200]}
        adv = {"af_params_dir": "/old/host/params", "dssp_path": "/old/dssp", "weights": 1}
        flt = {"pLDDT": 0.8}
        old_id = scheduler_mod.legacy_scheduling_identity(target, adv, flt)
        new_id = scheduler_mod.scheduling_identity(target, adv, flt)
        # Host tool paths do not change portable identity
        adv_moved = {"af_params_dir": "/new/host/params", "dssp_path": "/new/dssp", "weights": 1}
        self.assertEqual(new_id, scheduler_mod.scheduling_identity(target, adv_moved, flt))

        ckpt_path = Path(self.tmp.name) / ".trajectory-schedule.json"
        c_old = scheduler_mod.TrajectoryScheduleCheckpoint(ckpt_path, old_id, 65, 200, 10, None, set())
        l1 = c_old.scheduler.next_length(10)
        c_old.begin_attempt(f"T_l{l1}_s1", set())
        c_old.finish_attempt(set())
        c_migrated = scheduler_mod.TrajectoryScheduleCheckpoint(
            ckpt_path, new_id, 65, 200, 10, None, set(), legacy_identities=[old_id]
        )
        self.assertEqual(c_migrated.scheduler.bins[0].attempted, 1)
        self.assertEqual(json.loads(ckpt_path.read_text())["identity"], new_id)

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


if __name__ == "__main__":
    unittest.main()
