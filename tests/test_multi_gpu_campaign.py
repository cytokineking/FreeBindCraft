"""Tests for multi-GPU coordination, locked outputs, and exhaustion state."""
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
import shutil
import subprocess
import sys
import tempfile
import threading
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

if checkpoint is not None and checkpoint.inflight is not None:
    assert checkpoint.finish_attempt(cs.accepted_pdb_names(paths))
"""


class MultiGpuCliAndConfigTests(unittest.TestCase):
    def test_multi_gpu_nomenclature_flags_parse_and_validate(self):
        defaults = _parse_cli()
        self.assertIsNone(defaults.auto_multi_gpu)
        self.assertIsNone(defaults.gpu_ids)
        self.assertIsNone(defaults.design_workers)
        self.assertIsNone(defaults.workers_per_gpu)
        self.assertIsNone(defaults.max_workers_per_gpu)
        self.assertIsNone(defaults.worker_launch_stagger)
        self.assertIsNone(defaults.gpu_memory_cap)
        self.assertFalse(defaults.finalize_only)

        parsed = _parse_cli(
            "--no-auto-multi-gpu",
            "--gpu-ids", "0,1",
            "--design-workers", "4",
            "--workers-per-gpu", "auto",
            "--max-workers-per-gpu", "2",
            "--worker-launch-stagger", "1.5",
            "--gpu-memory-cap", "0.80",
            "--finalize-only",
        )
        self.assertFalse(parsed.auto_multi_gpu)
        self.assertEqual(parsed.gpu_ids, "0,1")
        self.assertEqual(parsed.design_workers, 4)
        self.assertEqual(parsed.workers_per_gpu, "auto")
        self.assertEqual(parsed.max_workers_per_gpu, 2)
        self.assertEqual(parsed.worker_launch_stagger, 1.5)
        self.assertEqual(parsed.gpu_memory_cap, "0.80")
        self.assertTrue(parsed.finalize_only)
        self.assertEqual(_parse_cli("--gpu-memory-cap", "auto").gpu_memory_cap, "auto")

        for bad in (
            ("--design-workers", "0"),
            ("--max-workers-per-gpu", "-1"),
            ("--workers-per-gpu", "0"),
            ("--workers-per-gpu", "many"),
            ("--worker-launch-stagger", "-0.5"),
            ("--gpu-memory-cap", "0"),
            ("--gpu-memory-cap", "-0.2"),
            ("--gpu-memory-cap", "1.1"),
            ("--gpu-memory-cap", "nan"),
            ("--gpu-memory-cap", "inf"),
            ("--gpu-memory-cap", "high"),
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

    def test_plan_design_workers_multi_gpu_budget_and_tmol_headroom(self):
        fake_gpus = [f"GPU-00000000-0000-0000-0000-00000000000{i}" for i in range(4)]
        fake_mem = {gpu: (94.0, 96.0) for gpu in fake_gpus}

        with patch.object(design_workers, "visible_design_gpus", return_value=fake_gpus), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value=fake_mem), \
             patch.object(design_workers, "design_gpu_capabilities", return_value={}), \
             patch.object(design_workers, "available_host_memory_gb", return_value=256.0), \
             patch.object(design_workers, "available_cpu_cores", return_value=32):
            # Default: 1 worker per visible GPU -> 4 workers across 4 cards, unified 0.85 occupancy cap
            base_cfg = design_workers.resolve_multi_gpu_config(_parse_cli(), {})
            plan = design_workers.plan_design_workers(base_cfg, residue_count=250, backend="tmol")
            self.assertEqual(len(plan), 4)
            self.assertEqual([w["card"] for w in plan], [0, 1, 2, 3])
            self.assertTrue(all(0.75 < w["memory_fraction"] <= 0.85 for w in plan))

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

    def test_smart_cuda_auto_packing_cliff_protection_and_memory_cap_semantics(self):
        l40_id = "GPU-00000000-0000-0000-0000-000000000040"
        rtx_id = "GPU-00000000-0000-0000-0000-000000000096"
        g24_id = "GPU-00000000-0000-0000-0000-000000000024"
        cueq_meta = {
            l40_id: {"uuid": l40_id, "cc_major": 8, "cc_minor": 9, "sm_count": 142, "compute_mode": 0, "has_cueq_pkg": True},
            rtx_id: {"uuid": rtx_id, "cc_major": 12, "cc_minor": 0, "sm_count": 188, "compute_mode": 0, "has_cueq_pkg": True},
            g24_id: {"uuid": g24_id, "cc_major": 8, "cc_minor": 9, "sm_count": 58, "compute_mode": 0, "has_cueq_pkg": True},
        }
        auto_cfg = design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "auto"), {})

        # 1. Total-device-occupancy budget accounts for pre-existing GPU occupancy + openmm/tmol reserves
        self.assertAlmostEqual(design_workers.compute_cuda_card_budget_gb(47.0, 48.0, 0.85), 39.8, places=3)
        self.assertAlmostEqual(design_workers.compute_cuda_card_budget_gb(30.0, 48.0, 0.85), 22.8, places=3)
        self.assertGreater(
            design_workers.estimate_non_jax_gpu_reserve_gb("openmm"),
            design_workers.estimate_non_jax_gpu_reserve_gb("pyrosetta"),
        )
        # Floored (never rounded up): 17.40 / 48.0 = 0.3625 -> 0.362
        fracs_l40 = design_workers.design_worker_memory_fractions(46.5, 48.0, 2, backend="tmol", memory_cap=0.85)
        self.assertEqual(fracs_l40, [0.362, 0.362])

        # 2. L40 48 GB + CA2 (N=406) + pyrosetta -> picks k=2 unchunked (k=3 rejected by memory + cliff)
        with patch.object(design_workers, "visible_design_gpus", return_value=[l40_id]), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={l40_id: (46.5, 48.0)}), \
             patch.object(design_workers, "design_gpu_capabilities", return_value=cueq_meta), \
             patch.object(design_workers, "available_host_memory_gb", return_value=128.0), \
             patch.object(design_workers, "available_cpu_cores", return_value=16):
            plan_l40_pr = design_workers.plan_design_workers(auto_cfg, residue_count=406, backend="pyrosetta")
            self.assertEqual(len(plan_l40_pr), 2)
            # Multi-worker packing (k=2) suppresses expanded tiers to legacy cap 512 (not 640)
            self.assertEqual(plan_l40_pr[0]["unchunked_max_len"], 512)

            # Pure cliff veto: multi-worker packing (k>=2) suppresses expanded tiers back to legacy
            # caps (384/512/768). At N=390 under free=47.5/48.0 cap=0.95, k=3 fits memory+10% slack
            # (~14.28 >= 13.94 GiB) yet drops below the legacy 14.5 GiB unchunking tier (384 < 390),
            # so auto vetoes k=3 strictly on the cliff.
            cliff_cfg = design_workers.resolve_multi_gpu_config(
                _parse_cli("--workers-per-gpu", "auto", "--gpu-memory-cap", "0.95"), {}
            )
            with patch.object(design_workers, "design_gpu_memory_gb", return_value={l40_id: (47.5, 48.0)}):
                plan_cliff = design_workers.plan_design_workers(cliff_cfg, residue_count=390, backend="pyrosetta")
            self.assertEqual(len(plan_cliff), 2)
            self.assertIn("cliff", plan_cliff[0]["decision"])

            # Pure cliff protection back to k=1: on a 32 GB card (free=31.5, cap=0.95) at N=390,
            # k=2 fits memory+10% slack (~14.18 >= 13.94 GiB) yet drops below legacy 14.5 GiB (384 < 390).
            k_g32, trace_g32 = design_workers.choose_cuda_workers_for_card(
                cliff_cfg, 31.5, 390, backend="pyrosetta", total_gb=32.0, card_meta=cueq_meta[l40_id]
            )
            self.assertEqual(k_g32, 1)
            self.assertEqual(trace_g32["reason"], "auto_unchunking_cliff_protected")

            # L40 + CA2 (N=406) + tmol -> GPU-saturated, auto stays at k=1
            plan_l40_tmol_ca2 = design_workers.plan_design_workers(auto_cfg, residue_count=406, backend="tmol")
            self.assertEqual(len(plan_l40_tmol_ca2), 1)
            self.assertIn("auto_gpu_saturated", plan_l40_tmol_ca2[0]["decision"])

            # L40 + Ubiquitin (N=146) + tmol -> high overlap gain, auto packs k=2
            plan_l40_tmol_ubq = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            self.assertEqual(len(plan_l40_tmol_ubq), 2)

            # Default inter-rung stagger becomes 20 s automatically when sharing a GPU, 0 when explicit 0
            self.assertEqual(
                design_workers.effective_launch_stagger_seconds(_parse_cli(), {}, auto_cfg, plan_l40_pr),
                design_workers.AUTO_PACKED_LAUNCH_STAGGER_SECONDS,
            )
            explicit_zero_cli = _parse_cli("--worker-launch-stagger", "0")
            explicit_zero_cfg = design_workers.resolve_multi_gpu_config(explicit_zero_cli, {})
            self.assertEqual(
                design_workers.effective_launch_stagger_seconds(explicit_zero_cli, {}, explicit_zero_cfg, plan_l40_pr),
                0.0,
            )

        # 3. 24 GB card + CA2 (N=406) + pyrosetta -> k=2 vetoed by cliff/VRAM, stays at k=1; Ubiquitin -> k=2
        with patch.object(design_workers, "visible_design_gpus", return_value=[g24_id]), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={g24_id: (23.2, 24.0)}), \
             patch.object(design_workers, "design_gpu_capabilities", return_value=cueq_meta), \
             patch.object(design_workers, "available_host_memory_gb", return_value=128.0), \
             patch.object(design_workers, "available_cpu_cores", return_value=16):
            self.assertEqual(len(design_workers.plan_design_workers(auto_cfg, residue_count=406, backend="pyrosetta")), 1)
            self.assertEqual(len(design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="pyrosetta")), 2)

        # 4. 96 GB card + CA2 + pyrosetta -> picks k=2 (throughput-optimal, never blindly 7!)
        with patch.object(design_workers, "visible_design_gpus", return_value=[rtx_id]), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={rtx_id: (94.0, 96.0)}), \
             patch.object(design_workers, "design_gpu_capabilities", return_value=cueq_meta), \
             patch.object(design_workers, "available_host_memory_gb", return_value=256.0), \
             patch.object(design_workers, "available_cpu_cores", return_value=32):
            plan_96 = design_workers.plan_design_workers(auto_cfg, residue_count=406, backend="pyrosetta")
            self.assertEqual(len(plan_96), 2)
            # Multi-worker packing (k=2) suppresses expanded tiers back to legacy cap 768 (22..42 GiB slice)
            self.assertEqual(plan_96[0]["unchunked_max_len"], 768)

        # 5. Exclusive_Process compute mode & platform allocator force auto=1
        excl_meta = dict(cueq_meta[l40_id], compute_mode=3)
        k_excl, trace_excl = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 46.5, 146, backend="pyrosetta", total_gb=48.0, card_meta=excl_meta
        )
        self.assertEqual(k_excl, 1)
        self.assertEqual(trace_excl["reason"], "exclusive_compute_mode")

        with patch.dict(os.environ, {"XLA_PYTHON_CLIENT_ALLOCATOR": "platform"}, clear=False):
            with self.assertWarns(RuntimeWarning):
                k_plat, trace_plat = design_workers.choose_cuda_workers_for_card(
                    auto_cfg, 46.5, 146, backend="pyrosetta", total_gb=48.0, card_meta=cueq_meta[l40_id]
                )
        self.assertEqual(k_plat, 1)
        self.assertEqual(trace_plat["reason"], "unenforceable_allocator")

        # 6. XLA_PYTHON_CLIENT_PREALLOCATE=false does NOT suppress fraction injection;
        # set_xla_mem_fraction_env strips XLA_CLIENT_MEM_FRACTION to avoid jaxlib crash.
        env_prealloc = {"XLA_PYTHON_CLIENT_PREALLOCATE": "false", "XLA_CLIENT_MEM_FRACTION": "0.95"}
        self.assertFalse(design_workers.has_explicit_xla_fraction_env({"XLA_PYTHON_CLIENT_PREALLOCATE": "false"}))
        design_workers.set_xla_mem_fraction_env(env_prealloc, 0.412)
        self.assertNotIn("XLA_CLIENT_MEM_FRACTION", env_prealloc)
        self.assertEqual(env_prealloc["XLA_PYTHON_CLIENT_MEM_FRACTION"], "0.412")
        self.assertEqual(env_prealloc["XLA_PYTHON_CLIENT_PREALLOCATE"], "false")

    def test_apple_silicon_metal_planning_caps_and_single_worker_env(self):
        # Metal default cap is 0.75; explicit 0.85 honored; > 0.90 clamped with warning
        self.assertEqual(design_workers.resolve_effective_gpu_memory_cap("auto", platform_name="metal"), 0.75)
        self.assertEqual(design_workers.resolve_effective_gpu_memory_cap(0.85, platform_name="metal"), 0.85)
        with self.assertWarns(RuntimeWarning):
            self.assertEqual(design_workers.resolve_effective_gpu_memory_cap(0.95, platform_name="metal"), 0.90)

        m5_128 = {
            "device_id": "metal:0",
            "total_gb": 128.0,
            "claimed_gb": 20.0,
            "available_gb": 108.0,
            "recommended_working_set_gb": 96.0,
            "has_metal_flash": True,
        }
        mac_24 = {
            "device_id": "metal:0",
            "total_gb": 24.0,
            "claimed_gb": 6.0,
            "available_gb": 18.0,
            "recommended_working_set_gb": 16.0,
            "has_metal_flash": False,
        }
        with patch.object(design_workers, "_metal_active", return_value=True), \
             patch.object(design_workers, "discover_metal_device", return_value=m5_128):
            self.assertEqual(design_workers.visible_design_gpus(), ["metal:0"])
            # Metal auto stays conservative at k=1
            auto_cfg = design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "auto"), {})
            plan_auto = design_workers.plan_design_workers(auto_cfg, residue_count=406, backend="tmol")
            self.assertEqual(len(plan_auto), 1)
            self.assertEqual(plan_auto[0]["platform"], "metal")
            self.assertEqual(plan_auto[0]["metal_sys_mb"], int(0.75 * 128 * 1024))

            # Manual --workers-per-gpu 2 on 128 GB M5 Max unlocks 2 partitioned workers
            man2_cfg = design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "2"), {})
            plan_2 = design_workers.plan_design_workers(man2_cfg, residue_count=406, backend="tmol")
            self.assertEqual(len(plan_2), 2)
            self.assertEqual([w["rung"] for w in plan_2], [0, 1])
            self.assertEqual(plan_2[0]["metal_sys_mb"], 98304)
            # (96 - 20 - 4 drift cushion) / 2 - 1.5 = 34.5 GiB = 35328 MiB per worker
            self.assertEqual(plan_2[0]["metal_budget_mb"], 35328)

            # Single-worker Metal env injection sets METALJAX_MEM_SYS_MB & BUDGET_MB without touching CUDA vars
            test_env = {"JAX_PLATFORMS": "metal"}
            res = design_workers.apply_single_worker_memory_env(
                auto_cfg, backend="tmol", gpu_id="metal:0", environ=test_env
            )
            self.assertTrue(res["applied"])
            self.assertEqual(test_env["METALJAX_MEM_SYS_MB"], "98304")
            self.assertEqual(test_env["METALJAX_MEM_BUDGET_MB"], str(int((96.0 - 1.5) * 1024)))
            self.assertNotIn("XLA_PYTHON_CLIENT_MEM_FRACTION", test_env)

        # Low-RAM 24 GB Mac refuses manual k=2 packing and caps back to 1
        with patch.object(design_workers, "_metal_active", return_value=True), \
             patch.object(design_workers, "discover_metal_device", return_value=mac_24):
            man2_cfg = design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "2"), {})
            with self.assertWarns(RuntimeWarning):
                plan_24 = design_workers.plan_design_workers(man2_cfg, residue_count=146, backend="pyrosetta")
            self.assertEqual(len(plan_24), 1)

        # Single-worker CUDA env injection uses unified occupancy semantics (replaces old 0.70 tmol hack)
        cuda_env = {"XLA_PYTHON_CLIENT_PREALLOCATE": "false", "XLA_CLIENT_MEM_FRACTION": ""}
        with patch.object(design_workers, "_metal_active", return_value=False), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={"GPU-0": (94.0, 96.0)}):
            res_cuda = design_workers.apply_single_worker_memory_env(
                design_workers.resolve_multi_gpu_config(_parse_cli(), {}),
                backend="tmol", gpu_id="GPU-0", environ=cuda_env,
            )
        self.assertTrue(res_cuda["applied"])
        self.assertNotIn("XLA_CLIENT_MEM_FRACTION", cuda_env)
        # (94.0 - 14.4 - 2.25) / 96.0 = 0.8057 -> floored 0.805
        self.assertEqual(cuda_env["XLA_PYTHON_CLIENT_MEM_FRACTION"], "0.805")

    def test_track_a_calibrated_auto_packing_cuda_and_metal_policies(self):
        """Verify empirically calibrated Track A auto-packing rules across CUDA tiers and Metal."""
        l40_id = "GPU-00000000-0000-0000-0000-000000000040"
        h100_id = "GPU-00000000-0000-0000-0000-000000000080"
        g24_id = "GPU-00000000-0000-0000-0000-000000000024"
        # Use real-world reported VRAM sizes (47.99 / 79.65 GiB), never brittle literal 48/80 GiB.
        meta = {
            l40_id: {"uuid": l40_id, "cc_major": 8, "cc_minor": 9, "sm_count": 142, "compute_mode": 0, "has_cueq_pkg": True},
            h100_id: {"uuid": h100_id, "cc_major": 9, "cc_minor": 0, "sm_count": 114, "compute_mode": 0, "has_cueq_pkg": True},
            g24_id: {"uuid": g24_id, "cc_major": 8, "cc_minor": 9, "sm_count": 58, "compute_mode": 0, "has_cueq_pkg": True},
        }
        auto_cfg = design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "auto"), {})

        # 1. CUDA tmol: packs k=2 for small N<=160 on >=40 GiB cards, stays k=1 for N>160 (fixes L40/A6000 regression)
        for card_id, (free_gb, total_gb) in ((l40_id, (46.5, 47.99)), (h100_id, (78.0, 79.65))):
            k146, _ = design_workers.choose_cuda_workers_for_card(
                auto_cfg, free_gb, 146, backend="tmol", total_gb=total_gb, card_meta=meta[card_id], environ={},
            )
            self.assertEqual(k146, 2, msg=f"expected k=2 for {card_id} N=146 tmol")
            for n_sat in (224, 320, 406):
                k_sat, trace_sat = design_workers.choose_cuda_workers_for_card(
                    auto_cfg, free_gb, n_sat, backend="tmol", total_gb=total_gb, card_meta=meta[card_id], environ={},
                )
                self.assertEqual(k_sat, 1, msg=f"expected k=1 for {card_id} N={n_sat} tmol")
                self.assertEqual(trace_sat["reason"], "auto_gpu_saturated")

        # 2. CUDA <40 GiB cards (24 GB RTX 4090 & 32 GB cc=12 RTX 5090): stay k=1 under tmol/GPU openmm, k=2 pyrosetta
        g32_meta = {"uuid": "GPU-32", "cc_major": 12, "cc_minor": 0, "sm_count": 170, "compute_mode": 0, "has_cueq_pkg": True}
        for total_gb_s, free_gb_s, card_m in ((23.99, 23.2, meta[g24_id]), (31.99, 31.2, g32_meta)):
            for n_sm in (100, 146):
                for gpu_b in ("tmol", "openmm"):
                    k_sm_gpu, _ = design_workers.choose_cuda_workers_for_card(
                        auto_cfg, free_gb_s, n_sm, backend=gpu_b, total_gb=total_gb_s, card_meta=card_m, environ={},
                    )
                    self.assertEqual(k_sm_gpu, 1, msg=f"expected k=1 for {total_gb_s} GiB {gpu_b} N={n_sm}")
        k24_pr, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 23.2, 146, backend="pyrosetta", total_gb=23.99, card_meta=meta[g24_id], environ={},
        )
        self.assertEqual(k24_pr, 2)

        # 2b. Wide range [100, 204] on L40 tmol stays k=1 (uses max_n=204, never midpoint 152)
        k_wide, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 46.5, 204, min_residue_count=100, backend="tmol", total_gb=47.99,
            card_meta=meta[l40_id], environ={},
        )
        self.assertEqual(k_wide, 1)

        # 3. CUDA OpenMM defaults to GPU relax (k=1 at N=224); case-sensitive CPU check matches OpenMM runtime
        k_omm_gpu, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 46.5, 224, backend="openmm", total_gb=47.99, card_meta=meta[l40_id], environ={},
        )
        self.assertEqual(k_omm_gpu, 1)
        # Lowercase 'cpu,CUDA' falls through to CUDA in OpenMM -> must stay GPU profile (k=1)
        k_omm_lower, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 46.5, 224, backend="openmm", total_gb=47.99, card_meta=meta[l40_id],
            environ={"OPENMM_PLATFORM_ORDER": "cpu,CUDA"},
        )
        self.assertEqual(k_omm_lower, 1)
        k_omm_cpu, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 46.5, 224, backend="openmm", total_gb=47.99, card_meta=meta[l40_id],
            environ={"OPENMM_PLATFORM_ORDER": "CPU"},
        )
        self.assertEqual(k_omm_cpu, 2)

        # 4. CUDA PyRosetta: capped at k=2 (never speculative k=3/4 even on H100 N=100 + MPS); k=1 above N=420
        k_h100_100, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 78.0, 100, backend="pyrosetta", total_gb=79.65, card_meta=meta[h100_id],
            mps_active=True, environ={},
        )
        self.assertEqual(k_h100_100, 2)
        k_h100_512, trace_512 = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 78.0, 512, backend="pyrosetta", total_gb=79.65, card_meta=meta[h100_id], environ={},
        )
        self.assertEqual(k_h100_512, 1)
        self.assertEqual(trace_512["reason"], "auto_gpu_saturated")

        # 5. Structured (target_residue_count, binder_length_min, binder_length_max) never under-sizes
        self.assertEqual(
            design_workers._resolve_length_bounds(None, 406, target_residue_count=76),
            (406, 406),
        )
        k_struct, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 46.5, None, backend="tmol", total_gb=47.99,
            target_residue_count=76, binder_length_min=24, binder_length_max=70,
            card_meta=meta[l40_id], environ={},
        )
        self.assertEqual(k_struct, 2)
        k_struct_lg, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 46.5, None, backend="tmol", total_gb=47.99,
            target_residue_count=174, binder_length_min=50, binder_length_max=150,
            card_meta=meta[l40_id], environ={},
        )
        self.assertEqual(k_struct_lg, 1)

        # 6. Apple Silicon Metal auto: isolate from ambient FREEBINDCRAFT_METAL_* / METALJAX_* env vars
        clean_metal_env = {
            k: v for k, v in os.environ.items()
            if not k.startswith(("FREEBINDCRAFT_METAL_", "METALJAX_"))
        }
        m5_128_clean = {
            "device_id": "metal:0", "total_gb": 128.0, "claimed_gb": 36.0,
            "available_gb": 92.0, "recommended_working_set_gb": 107.5, "has_metal_flash": True,
        }
        with patch.dict(os.environ, clean_metal_env, clear=True), \
             patch.object(design_workers, "_metal_active", return_value=True), \
             patch.object(design_workers, "discover_metal_device", return_value=m5_128_clean), \
             patch.object(design_workers, "available_cpu_cores", return_value=16):
            p_m5_146 = design_workers.plan_design_workers(
                auto_cfg, target_residue_count=76, binder_length_min=70, binder_length_max=70, backend="tmol",
            )
            self.assertEqual(len(p_m5_146), 2)
            self.assertIn("metal_auto_packed", p_m5_146[0]["decision"])

            # Saturated N=224 stays k=1
            p_m5_224 = design_workers.plan_design_workers(auto_cfg, residue_count=224, backend="tmol")
            self.assertEqual(len(p_m5_224), 1)
            self.assertIn("metal_auto_saturated", p_m5_224[0]["decision"])

            # --max-workers-per-gpu 1 stays binding on Metal auto
            cap1_cfg = design_workers.resolve_multi_gpu_config(
                _parse_cli("--workers-per-gpu", "auto", "--max-workers-per-gpu", "1"), {},
            )
            p_m5_cap1 = design_workers.plan_design_workers(cap1_cfg, residue_count=146, backend="tmol")
            self.assertEqual(len(p_m5_cap1), 1)
            self.assertIn("metal_auto_ceiling_1", p_m5_cap1[0]["decision"])

            # --no-fast-kernels disables flash -> stays k=1
            p_m5_nof = design_workers.plan_design_workers(
                auto_cfg, residue_count=146, backend="tmol", fast_kernels_enabled=False,
            )
            self.assertEqual(len(p_m5_nof), 1)
            self.assertIn("metal_auto_no_flash", p_m5_nof[0]["decision"])

        # Sub-MiB boundary check: floored budget_mb (6479 MiB) < ceil(need_gb*1024) (6480 MiB) must NOT admit k=2
        m5_boundary = dict(m5_128_clean, claimed_gb=76.3446044921875, available_gb=51.6553955078125)
        with patch.dict(os.environ, clean_metal_env, clear=True), \
             patch.object(design_workers, "_metal_active", return_value=True), \
             patch.object(design_workers, "discover_metal_device", return_value=m5_boundary), \
             patch.object(design_workers, "available_cpu_cores", return_value=16):
            p_edge = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            self.assertEqual(len(p_edge), 1)
            self.assertIn("metal_auto_memory_bound", p_edge[0]["decision"])

        # Busy desktop M5 128 GB (claimed=86 GiB under default cap=0.75 -> 96 GiB sys) stays k=1 safely
        m5_128_busy = dict(m5_128_clean, claimed_gb=86.0, available_gb=42.0)
        with patch.dict(os.environ, clean_metal_env, clear=True), \
             patch.object(design_workers, "_metal_active", return_value=True), \
             patch.object(design_workers, "discover_metal_device", return_value=m5_128_busy), \
             patch.object(design_workers, "available_cpu_cores", return_value=16):
            p_busy = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            self.assertEqual(len(p_busy), 1)
            self.assertIn("metal_auto_memory_bound", p_busy[0]["decision"])

        # Untested 64 GB flash-enabled Mac stays conservative k=1 under auto
        m5_64 = dict(m5_128_clean, total_gb=64.0, claimed_gb=16.0, available_gb=48.0, recommended_working_set_gb=48.0)
        with patch.dict(os.environ, clean_metal_env, clear=True), \
             patch.object(design_workers, "_metal_active", return_value=True), \
             patch.object(design_workers, "discover_metal_device", return_value=m5_64), \
             patch.object(design_workers, "available_cpu_cores", return_value=14):
            p_64 = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            self.assertEqual(len(p_64), 1)
            self.assertIn("metal_auto_ram_conservative", p_64[0]["decision"])

    def test_memory_cap_edge_cases_and_real_launch_env_capture(self):
        """Cover memory-cap and environment-override edge cases including child environment capture."""
        clean_env = {
            k: v for k, v in os.environ.items()
            if not k.startswith(("XLA_", "METALJAX_", "FREEBINDCRAFT_", "TF_FORCE_UNIFIED_MEMORY",
                                 "JAX_PLATFORMS", "JAX_PLATFORM_NAME",
                                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                                 "RAYON_NUM_THREADS", "OPENMM_PLATFORM_ORDER"))
        }
        g96 = "GPU-00000000-0000-0000-0000-000000000096"
        g48 = "GPU-00000000-0000-0000-0000-000000000048"
        g24 = "GPU-00000000-0000-0000-0000-000000000024"
        cueq_meta = {
            g96: {"uuid": g96, "cc_major": 12, "cc_minor": 0, "sm_count": 188, "compute_mode": 0, "has_cueq_pkg": True},
            g48: {"uuid": g48, "cc_major": 8, "cc_minor": 9, "sm_count": 142, "compute_mode": 0, "has_cueq_pkg": True},
            g24: {"uuid": g24, "cc_major": 8, "cc_minor": 9, "sm_count": 58, "compute_mode": 0, "has_cueq_pkg": True},
        }

        with patch.dict(os.environ, clean_env, clear=True):
            # 1. Monotonicity & no cap bypass: busy 96 GB card (46 used, 50 free) at cap=0.50 -> frac=0.0 (never 98.9%!)
            self.assertEqual(
                design_workers.design_worker_memory_fractions(50.0, 96.0, 1, backend="tmol", memory_cap=0.50),
                [0.0],
            )
            # Valid small cap 0.05 never jumps upward to 0.10
            frac_005 = design_workers.design_worker_memory_fractions(94.0, 96.0, 1, backend="pyrosetta", memory_cap=0.05)[0]
            self.assertGreater(frac_005, 0.0)
            self.assertLessEqual(frac_005, 0.05)
            # Nearly full 48 GB card (6 GB free) at cap=0.85 leaves 0 budget -> raises ValueError instead of OOMing
            with patch.object(design_workers, "visible_design_gpus", return_value=[g48]), \
                 patch.object(design_workers, "design_gpu_memory_gb", return_value={g48: (6.0, 48.0)}), \
                 patch.object(design_workers, "design_gpu_capabilities", return_value=cueq_meta):
                with self.assertWarns(RuntimeWarning), self.assertRaisesRegex(ValueError, "usable capacity"):
                    design_workers.plan_design_workers(
                        design_workers.resolve_multi_gpu_config(_parse_cli(), {}),
                        residue_count=146, backend="tmol",
                    )

            # 2. Missing telemetry still applies conservative fallback cap to multi-GPU launched children
            with patch.object(design_workers, "visible_design_gpus", return_value=[g48, g96]), \
                 patch.object(design_workers, "design_gpu_memory_gb", return_value={}), \
                 patch.object(design_workers, "design_gpu_capabilities", return_value={}):
                cfg_cap20 = design_workers.resolve_multi_gpu_config(_parse_cli("--gpu-memory-cap", "0.20"), {})
                with self.assertWarns(RuntimeWarning):
                    plan_notel = design_workers.plan_design_workers(cfg_cap20, residue_count=146, backend="tmol")
                self.assertEqual(len(plan_notel), 2)
                self.assertTrue(all(0.0 < w["memory_fraction"] <= 0.20 for w in plan_notel))

            # 3. Tighter inherited XLA fraction (0.15 on 96 GB = 14.4 GiB) MUST govern BOTH fraction and unchunked tier (448, never 960!)
            with patch.dict(os.environ, {"XLA_PYTHON_CLIENT_MEM_FRACTION": "0.15"}, clear=False), \
                 patch.object(design_workers, "visible_design_gpus", return_value=[g96]), \
                 patch.object(design_workers, "design_gpu_memory_gb", return_value={g96: (94.0, 96.0)}), \
                 patch.object(design_workers, "design_gpu_capabilities", return_value=cueq_meta), \
                 patch.object(design_workers, "available_host_memory_gb", return_value=256.0), \
                 patch.object(design_workers, "available_cpu_cores", return_value=32):
                cfg_k2 = design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "2"), {})
                plan_tight = design_workers.plan_design_workers(cfg_k2, residue_count=146, backend="pyrosetta")
                self.assertEqual(len(plan_tight), 2)
                self.assertAlmostEqual(plan_tight[0]["memory_fraction"], 0.15, places=3)
                # Multi-worker packing (k=2) suppresses expanded 448 tier to legacy cap 384 on 14.4 GiB
                self.assertEqual(plan_tight[0]["unchunked_max_len"], 384)

            # 4. Dual XLA_CLIENT_MEM_FRACTION + XLA_PYTHON_CLIENT_MEM_FRACTION normalized in standalone mode
            dual_env = {"XLA_CLIENT_MEM_FRACTION": "0.40", "XLA_PYTHON_CLIENT_MEM_FRACTION": "0.40"}
            with patch.object(design_workers, "_metal_active", return_value=False):
                design_workers.apply_single_worker_memory_env(
                    design_workers.resolve_multi_gpu_config(_parse_cli(), {}),
                    backend="tmol", environ=dual_env,
                )
            self.assertNotIn("XLA_CLIENT_MEM_FRACTION", dual_env)
            self.assertEqual(dual_env["XLA_PYTHON_CLIENT_MEM_FRACTION"], "0.400")

            # 5. Kernel env overrides: FREEBINDCRAFT_CUDA_FLASH_ATTN=cudnn reverts to stock_or_cudnn_o3 (23.5 GiB need)
            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_ATTN": "cudnn"}, clear=False):
                k_cudnn, trace_cudnn = design_workers.choose_cuda_workers_for_card(
                    design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "auto"), {}),
                    46.5, 406, backend="pyrosetta", total_gb=48.0, card_meta=cueq_meta[g48],
                )
                self.assertEqual(k_cudnn, 1)
                self.assertEqual(trace_cudnn["kernel_mode"], "stock_or_cudnn_o3")

            # 6. Straddling length range [420, 530] triggers cliff protection even though N_max=530 > 512
            self.assertTrue(design_workers._straddling_range_hits_cliff(420, 530, solo_tier_cap=512, cand_tier_cap=384))
            self.assertFalse(design_workers._straddling_range_hits_cliff(520, 530, solo_tier_cap=512, cand_tier_cap=384))
            k_straddle, trace_straddle = design_workers.choose_cuda_workers_for_card(
                design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "auto", "--gpu-memory-cap", "0.70"), {}),
                31.5, 530, backend="pyrosetta", total_gb=32.0, min_residue_count=420, card_meta=cueq_meta[g48],
            )
            self.assertEqual(k_straddle, 1)
            self.assertEqual(trace_straddle["unchunked_max_len"], 640)

            # 7. TF_FORCE_UNIFIED_MEMORY=1 & compute_mode==2 & Exclusive+MPS
            with patch.dict(os.environ, {"TF_FORCE_UNIFIED_MEMORY": "1"}, clear=False):
                with self.assertWarns(RuntimeWarning):
                    k_um, trace_um = design_workers.choose_cuda_workers_for_card(
                        design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "2"), {}),
                        94.0, 146, backend="pyrosetta", total_gb=96.0, card_meta=cueq_meta[g96],
                    )
                self.assertEqual(k_um, 1)
                self.assertEqual(trace_um["reason"], "unenforceable_allocator")

            prohib = dict(cueq_meta[g48], compute_mode=2)
            with self.assertWarns(RuntimeWarning):
                k_prohib, trace_prohib = design_workers.choose_cuda_workers_for_card(
                    design_workers.resolve_multi_gpu_config(_parse_cli(), {}),
                    46.5, 146, backend="pyrosetta", total_gb=48.0, card_meta=prohib,
                )
            self.assertEqual(k_prohib, 0)
            self.assertEqual(trace_prohib["reason"], "prohibited_compute_mode")

            excl = dict(cueq_meta[g48], compute_mode=3)
            k_mps, _ = design_workers.choose_cuda_workers_for_card(
                design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "2"), {}),
                46.5, 146, backend="pyrosetta", total_gb=48.0, card_meta=excl, mps_active=True,
            )
            self.assertEqual(k_mps, 2)

            # 8. Metal admission honors FREEBINDCRAFT_METAL_FLASH_ATTN=0 and inherited METALJAX_MEM_BUDGET_MB=8192
            m5_128 = {
                "device_id": "metal:0", "total_gb": 128.0, "claimed_gb": 46.0,
                "available_gb": 82.0, "recommended_working_set_gb": 107.5, "has_metal_flash": True,
            }
            with patch.object(design_workers, "_metal_active", return_value=True), \
                 patch.object(design_workers, "discover_metal_device", return_value=m5_128):
                man2 = design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "2"), {})
                with patch.dict(os.environ, {"FREEBINDCRAFT_METAL_FLASH_ATTN": "0"}, clear=False):
                    with self.assertWarns(RuntimeWarning):
                        # Under dense 30 GiB estimate, (96 - 46 - 4)/2 - 1.5 = 21.5 < 30 -> capped to 1
                        p_dense = design_workers.plan_design_workers(man2, residue_count=406, backend="tmol")
                    self.assertEqual(len(p_dense), 1)
                with patch.dict(os.environ, {"METALJAX_MEM_BUDGET_MB": "8192"}, clear=False):
                    with self.assertWarns(RuntimeWarning):
                        p_tight_m = design_workers.plan_design_workers(man2, residue_count=406, backend="tmol")
                    self.assertEqual(len(p_tight_m), 1)
                    self.assertEqual(p_tight_m[0]["metal_budget_mb"], 8192)

            # 9. Parsers: vm_stat & cgroup v2 cpu.max
            sample_vm = (
                "Mach Virtual Memory Statistics: (page size of 16384 bytes)\n"
                "Pages wired down: 65536.\n"
                "Anonymous pages: 131072.\n"
                "Pages purgeable: 0.\n"
                "Pages occupied by compressor: 65536.\n"
            )
            claimed, avail = design_workers._parse_vm_stat_output(sample_vm, total_gb=16.0)
            self.assertAlmostEqual(claimed, 4.0, places=3)
            self.assertAlmostEqual(avail, 12.0, places=3)
            self.assertEqual(design_workers._parse_cgroup_v2_cpu_max("400000 100000\n"), 4)
            self.assertIsNone(design_workers._parse_cgroup_v2_cpu_max("max 100000\n"))

            # 10. Real launch_design_workers env capture: CUDA k=2 (192-core host -> OPENBLAS<=16, OPENMM=CUDA, XLA stripped)
            with tempfile.TemporaryDirectory() as td:
                td_p = Path(td)
                paths = campaign_state.generate_directories(td_p)
                cstate = campaign_state.CampaignState(td_p)
                cstate.start_invocation(
                    invocation_id="inv-env", target_designs=2, max_trajectories=None,
                    max_attempts=None, rank_by="Average_i_pTM", workers_planned=2, design_paths=paths,
                )
                dumper = td_p / "dump_env.py"
                dumper.write_text(
                    "import json, os, pathlib, sys\n"
                    "wid = os.environ['BINDCRAFT_WORKER_ID']\n"
                    "pathlib.Path(sys.argv[1], f'env_{wid}.json').write_text(json.dumps(dict(os.environ)))\n",
                    encoding="utf-8",
                )
                plan_env = [
                    {"gpu": g96, "card": 0, "rung": 0, "platform": "cuda", "memory_fraction": 0.406, "unchunked_max_len": 768},
                    {"gpu": g96, "card": 0, "rung": 1, "platform": "cuda", "memory_fraction": 0.406, "unchunked_max_len": 768},
                ]
                parent_env = dict(
                    clean_env,
                    XLA_PYTHON_CLIENT_PREALLOCATE="false",
                    XLA_CLIENT_MEM_FRACTION="0.90",
                )
                with patch.dict(os.environ, parent_env, clear=True), \
                     patch.object(design_workers, "available_cpu_cores", return_value=192), \
                     self.assertWarns(RuntimeWarning), \
                     contextlib.redirect_stdout(io.StringIO()):
                    rc = design_workers.launch_design_workers(
                        plan_env,
                        worker_command=[sys.executable, str(dumper), str(td_p)],
                        log_directory=str(td_p / "workers"),
                        launch_stagger_seconds=0.0,
                        campaign_state=cstate,
                        design_paths=paths,
                        finalize_campaign_fn=lambda check_cancelled=None: (0, None),
                        invocation_id="inv-env",
                    )
                self.assertEqual(rc, 0)
                for wid in ("0", "1"):
                    cenv = json.loads((td_p / f"env_{wid}.json").read_text())
                    self.assertEqual(cenv["CUDA_VISIBLE_DEVICES"], g96)
                    self.assertEqual(cenv["XLA_PYTHON_CLIENT_MEM_FRACTION"], "0.406")
                    self.assertNotIn("XLA_CLIENT_MEM_FRACTION", cenv)
                    self.assertEqual(cenv["XLA_PYTHON_CLIENT_PREALLOCATE"], "false")
                    self.assertEqual(cenv["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"], "768")
                    self.assertEqual(cenv["OPENMM_PLATFORM_ORDER"], "CUDA")
                    self.assertEqual(int(cenv["OPENBLAS_NUM_THREADS"]), 16)
                    self.assertEqual(int(cenv["OMP_NUM_THREADS"]), 16)

                # 11. Metal k=2 launch env: NO CUDA_VISIBLE_DEVICES, exact METALJAX_MEM_SYS_MB & BUDGET_MB
                metal_plan = [
                    {"gpu": "metal:0", "card": 0, "rung": 0, "platform": "metal", "metal_sys_mb": 98304, "metal_budget_mb": 34816},
                    {"gpu": "metal:0", "card": 0, "rung": 1, "platform": "metal", "metal_sys_mb": 98304, "metal_budget_mb": 34816},
                ]
                td_m = td_p / "metal"
                mpaths = campaign_state.generate_directories(td_m)
                mstate = campaign_state.CampaignState(td_m)
                mstate.start_invocation(
                    invocation_id="inv-m", target_designs=2, max_trajectories=None,
                    max_attempts=None, rank_by="Average_i_pTM", workers_planned=2, design_paths=mpaths,
                )
                with patch.dict(os.environ, clean_env, clear=True), \
                     contextlib.redirect_stdout(io.StringIO()):
                    rc_m = design_workers.launch_design_workers(
                        metal_plan,
                        worker_command=[sys.executable, str(dumper), str(td_m)],
                        log_directory=str(td_m / "workers"),
                        launch_stagger_seconds=0.0,
                        campaign_state=mstate,
                        design_paths=mpaths,
                        finalize_campaign_fn=lambda check_cancelled=None: (0, None),
                        invocation_id="inv-m",
                    )
                self.assertEqual(rc_m, 0)
                menv = json.loads((td_m / "env_0.json").read_text())
                self.assertNotIn("CUDA_VISIBLE_DEVICES", menv)
                self.assertEqual(menv["JAX_PLATFORMS"], "metal")
                self.assertEqual(menv["METALJAX_MEM_SYS_MB"], "98304")
                self.assertEqual(menv["METALJAX_MEM_BUDGET_MB"], "34816")

                # 12. Early worker crash during stagger aborts BEFORE spawning rung 1
                td_c = td_p / "crash_stagger"
                cpaths = campaign_state.generate_directories(td_c)
                crash_state = campaign_state.CampaignState(td_c)
                crash_state.start_invocation(
                    invocation_id="inv-c", target_designs=2, max_trajectories=None,
                    max_attempts=None, rank_by="Average_i_pTM", workers_planned=2, design_paths=cpaths,
                )
                crasher = td_c / "crash0.py"
                crasher.write_text(
                    "import os, pathlib, sys\n"
                    "if os.environ['BINDCRAFT_WORKER_ID'] == '0': sys.exit(9)\n"
                    "pathlib.Path(sys.argv[1], 'rung1_ran').write_text('1')\n",
                    encoding="utf-8",
                )
                with patch.dict(os.environ, clean_env, clear=True), \
                     contextlib.redirect_stdout(io.StringIO()):
                    rc_c = design_workers.launch_design_workers(
                        plan_env,
                        worker_command=[sys.executable, str(crasher), str(td_c)],
                        log_directory=str(td_c / "workers"),
                        launch_stagger_seconds=10.0,
                        campaign_state=crash_state,
                        design_paths=cpaths,
                        finalize_campaign_fn=lambda check_cancelled=None: (0, None),
                        invocation_id="inv-c",
                    )
                self.assertEqual(rc_c, 9)
                self.assertFalse((td_c / "rung1_ran").exists())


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

    def test_provisional_final_csv_atomic_live_updates_dedup_and_unlocked_reader(self):
        """4 concurrent workers write provisional final_design_stats.csv atomically while an unlocked reader polls."""
        out_dir = Path(self.tmp.name) / "live_final_stress"
        out_dir.mkdir()
        final_csv = out_dir / "final_design_stats.csv"
        cols = ["Rank", "Design", "Sequence", "Average_i_pTM"]
        campaign_state.locked_ensure_csv(final_csv, cols)
        os.chmod(final_csv, 0o644)

        # Verify snapshot isolation for an already-open reader handle across atomic update
        handle_before = final_csv.open("r", encoding="utf-8", newline="")
        try:
            self.assertTrue(
                campaign_state.locked_append_provisional_final_row(
                    final_csv, ["", "PRE_D0_mpnn1", "SEQ_PRE", "0.81"], cols
                )
            )
            # Old open handle still reads the complete prior header-only snapshot untouched
            self.assertEqual(handle_before.read().strip(), "Rank,Design,Sequence,Average_i_pTM")
        finally:
            handle_before.close()
        # File permissions (0644) must survive atomic replacement
        self.assertEqual(os.stat(final_csv).st_mode & 0o777, 0o644)

        read_errors: list[str] = []
        stop_reading = threading.Event()
        max_rows_seen = [0]

        def _live_reader():
            while not stop_reading.is_set():
                try:
                    with final_csv.open(newline="", encoding="utf-8") as stream:
                        rows = list(csv.DictReader(stream))
                    if not rows:
                        read_errors.append("empty snapshot observed after PRE_D0_mpnn1 published")
                    designs = [r.get("Design", "") for r in rows]
                    if len(designs) != len(set(designs)):
                        read_errors.append(f"duplicate designs observed: {designs}")
                    for r in rows:
                        if r.get("Rank") != "" or not r.get("Design") or not r.get("Average_i_pTM"):
                            read_errors.append(f"corrupt/partial row observed: {r!r}")
                    if len(rows) > max_rows_seen[0]:
                        max_rows_seen[0] = len(rows)
                except Exception as exc:
                    read_errors.append(f"unlocked read error: {exc!r}")

        reader = threading.Thread(target=_live_reader, daemon=True)
        reader.start()

        worker_code = r"""
import importlib.util, sys
from pathlib import Path
root, final_p, wid = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
spec = importlib.util.spec_from_file_location("cs", root / "functions/campaign_state.py")
cs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cs)
cols = ["Rank", "Design", "Sequence", "Average_i_pTM"]
# All 4 workers race on the same shared Design ID; only one should insert it
cs.locked_append_provisional_final_row(final_p, ["", "SHARED_RACE_mpnn1", "SEQ_RACE", "0.90"], cols)
for i in range(25):
    row = ["", f"W{wid}_D{i}_mpnn1", f"SEQ_{wid}_{i}", "0.82"]
    assert cs.locked_append_provisional_final_row(final_p, row, cols) is True
    # Duplicate retry for same Design must be idempotent
    assert cs.locked_append_provisional_final_row(final_p, row, cols) is False
"""
        procs = [
            subprocess.Popen([sys.executable, "-c", worker_code, str(ROOT), str(final_csv), str(w)])
            for w in range(4)
        ]
        try:
            for proc in procs:
                self.assertEqual(proc.wait(timeout=30), 0)
        finally:
            stop_reading.set()
            reader.join(timeout=5)

        self.assertEqual(read_errors, [])
        self.assertGreater(max_rows_seen[0], 0)
        with final_csv.open(newline="", encoding="utf-8") as stream:
            final_rows = list(csv.DictReader(stream))
        self.assertEqual(len(final_rows), 102)
        self.assertEqual(len({r["Design"] for r in final_rows}), 102)
        self.assertTrue(all(r["Rank"] == "" for r in final_rows))
        self.assertEqual(os.stat(final_csv).st_mode & 0o777, 0o644)

    def test_resumed_reconcile_publish_failure_abandoned_staging_and_finalize_only(self):
        """End-to-end resume reconciliation, publish rollback, abandoned staging cleanup, and torn-preview --finalize-only."""
        out_dir = Path(self.tmp.name) / "resume_provisional"
        paths = campaign_state.generate_directories(out_dir)
        traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
        traj_csv = out_dir / "trajectory_stats.csv"
        mpnn_csv = out_dir / "mpnn_design_stats.csv"
        final_csv = out_dir / "final_design_stats.csv"
        campaign_state.locked_ensure_csv(traj_csv, traj_labels)
        campaign_state.locked_ensure_csv(mpnn_csv, design_labels)

        def _add_accepted(name, seq, iptm):
            row = {col: "" for col in design_labels}
            row.update({"Design": name, "Sequence": seq, "Average_i_pTM": str(iptm)})
            campaign_state.locked_append_csv_row(mpnn_csv, [row[c] for c in design_labels], design_labels)
            (Path(paths["Accepted"]) / f"{name}_model1.pdb").write_text(f"PDB {name}\n", encoding="utf-8")
            return [row[c] for c in design_labels]

        _add_accepted("T_l70_s1_mpnn1", "A" * 70, 0.72)
        trow = {col: "" for col in traj_labels}
        trow["Design"] = "T_l70_s1"
        campaign_state.locked_append_csv_row(traj_csv, [trow[c] for c in traj_labels], traj_labels)
        (Path(paths["Trajectory/Relaxed"]) / "T_l70_s1.pdb").write_text("TRAJ1\n", encoding="utf-8")

        cstate = campaign_state.CampaignState(out_dir)
        cstate.start_invocation(
            invocation_id="inv-1", target_designs=1, max_trajectories=None,
            max_attempts=None, rank_by="Average_i_pTM", workers_planned=1, design_paths=paths,
        )
        rc, _ = cstate.finalize_campaign(
            design_paths=paths, mpnn_csv=mpnn_csv, final_labels=final_labels, final_csv=final_csv,
            advanced_settings={"zip_animations": False, "zip_plots": False},
            target_settings={"number_of_final_designs": 1}, design_labels=design_labels,
            rank_by="Average_i_pTM", stop_reason_kwargs={}, expected_invocation_id="inv-1",
        )
        self.assertEqual(rc, 0)
        _verify_ranked_inventory(out_dir, 1)

        # Simulate a second design accepted before crash (PDB + mpnn_csv present, final_csv missed)
        _add_accepted("T_l70_s2_mpnn1", "C" * 70, 0.80)

        # Resume invocation for target=3: owner clears finalized and reconciles provisional final_csv
        cstate.start_invocation(
            invocation_id="inv-2", target_designs=3, max_trajectories=None,
            max_attempts=None, rank_by="Average_i_pTM", workers_planned=2, design_paths=paths,
        )
        reconciled = campaign_state.locked_reconcile_provisional_final_csv(
            design_paths=paths, mpnn_csv=mpnn_csv, final_labels=final_labels,
            final_csv=final_csv, design_labels=design_labels,
        )
        self.assertEqual(reconciled, 2)
        with final_csv.open(newline="", encoding="utf-8") as stream:
            prov_rows = list(csv.DictReader(stream))
        self.assertEqual([r["Design"] for r in prov_rows], ["T_l70_s1_mpnn1", "T_l70_s2_mpnn1"])
        self.assertTrue(all(r["Rank"] == "" for r in prov_rows))

        # Worker accepts a 3rd design with highest score -> immediately visible in final_csv
        mpnn_d3 = _add_accepted("T_l70_s3_mpnn1", "D" * 70, 0.95)
        self.assertTrue(
            campaign_state.locked_append_provisional_final_row(final_csv, ["", *mpnn_d3], final_labels)
        )
        with final_csv.open(newline="", encoding="utf-8") as stream:
            live_rows = list(csv.DictReader(stream))
        self.assertEqual(len(live_rows), 3)
        self.assertEqual(live_rows[2]["Design"], "T_l70_s3_mpnn1")
        self.assertEqual(live_rows[2]["Rank"], "")

        # Simulate one-shot os.replace publish failure (fail only first replace targeting final_csv)
        pre_publish_csv_bytes = final_csv.read_bytes()
        real_replace = os.replace
        failed_once = {"done": False}
        def _fail_once(src, dst):
            if Path(dst) == final_csv and not failed_once["done"]:
                failed_once["done"] = True
                raise OSError("simulated transient replace failure")
            return real_replace(src, dst)

        with patch.object(campaign_state.os, "replace", side_effect=_fail_once):
            with self.assertRaises(OSError):
                campaign_state.finalize_ranked_outputs(
                    paths, mpnn_csv, final_labels, final_csv,
                    {"zip_animations": False, "zip_plots": False},
                    {"number_of_final_designs": 3}, design_labels,
                    rank_by="Average_i_pTM", finalize=True, require_all_tables=True,
                )

        # Verify the injected failure actually fired and rolled back BOTH final_csv and old Ranked/
        self.assertTrue(failed_once["done"])
        self.assertEqual(final_csv.read_bytes(), pre_publish_csv_bytes)
        self.assertEqual(
            sorted(p.name for p in Path(paths["Accepted/Ranked"]).glob("*.pdb")),
            ["1_T_l70_s1_mpnn1_model1.pdb"],
        )

        # Leave a corrupt/torn provisional final_csv, an abandoned 0-byte .Ranked.staging.* PDB,
        # AND a 0-byte file inside the old Accepted/Ranked/ being replaced
        final_csv.write_bytes(b"Rank,\xff\xfeCORRUPT")
        abandoned = Path(paths["Accepted"]) / ".Ranked.staging.killed123"
        abandoned.mkdir()
        (abandoned / "1_T_l70_s3_mpnn1_model1.pdb").write_bytes(b"")
        (Path(paths["Accepted/Ranked"]) / "1_T_l70_s1_mpnn1_model1.pdb").write_bytes(b"")

        # CLI --finalize-only must recover cleanly without failing on corrupt final_csv or abandoned stage
        settings_json = out_dir / "settings.json"
        settings_json.write_text(json.dumps({
            "design_path": str(out_dir),
            "binder_name": "T",
            "starting_pdb": str(ROOT / "example/PDL1.pdb"),
            "chains": "A",
            "target_hotspot_residues": "56",
            "lengths": [65, 80],
            "number_of_final_designs": 3,
        }), encoding="utf-8")
        proc = subprocess.run(
            [sys.executable, str(ROOT / "bindcraft.py"), "--settings", str(settings_json), "--finalize-only"],
            capture_output=True, text=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
        self.assertFalse(abandoned.exists())
        _verify_ranked_inventory(out_dir, 3)
        with final_csv.open(newline="", encoding="utf-8") as stream:
            ranked_rows = list(csv.DictReader(stream))
        self.assertEqual(
            [(r["Rank"], r["Design"]) for r in ranked_rows],
            [("1", "T_l70_s3_mpnn1"), ("2", "T_l70_s2_mpnn1"), ("3", "T_l70_s1_mpnn1")],
        )

    def test_partial_backup_copy_failure_preserves_original_and_symlink_rejected(self):
        """Partial backup copy failure must never clobber final_csv; symlinks are rejected."""
        out_dir = Path(self.tmp.name) / "backup_and_symlink"
        paths = campaign_state.generate_directories(out_dir)
        _, design_labels, final_labels = campaign_state.generate_dataframe_labels()
        mpnn_csv = out_dir / "mpnn_design_stats.csv"
        final_csv = out_dir / "final_design_stats.csv"
        campaign_state.locked_ensure_csv(mpnn_csv, design_labels)
        row = {col: "" for col in design_labels}
        row.update({"Design": "D1_mpnn1", "Sequence": "AAA", "Average_i_pTM": "0.85"})
        campaign_state.locked_append_csv_row(mpnn_csv, [row[c] for c in design_labels], design_labels)
        (Path(paths["Accepted"]) / "D1_mpnn1_model1.pdb").write_text("GOOD\n", encoding="utf-8")

        orig_bytes = b"Rank,Design\n1,D1_mpnn1\n"
        final_csv.write_bytes(orig_bytes)

        real_copyfile = shutil.copyfile
        def _partial_backup_fail(src, dst, *a, **k):
            if ".prev." in str(dst):
                Path(dst).write_bytes(b"Rank,")
                raise OSError("disk full during backup copy")
            return real_copyfile(src, dst, *a, **k)

        with patch.object(campaign_state.shutil, "copyfile", side_effect=_partial_backup_fail):
            with self.assertRaises(OSError):
                campaign_state.finalize_ranked_outputs(
                    paths, mpnn_csv, final_labels, final_csv,
                    {"zip_animations": False, "zip_plots": False},
                    {"number_of_final_designs": 1}, design_labels, finalize=True,
                )

        # Original final_csv must be completely untouched and partial .prev.* cleaned up
        self.assertEqual(final_csv.read_bytes(), orig_bytes)
        self.assertEqual(list(out_dir.glob("*.prev.*")), [])

        # Symlink final_csv must be rejected by provisional append, reconcile, and finalize
        outside = Path(self.tmp.name) / "outside_final.csv"
        outside.write_text("Rank,Design\n", encoding="utf-8")
        final_csv.unlink()
        final_csv.symlink_to(outside)
        with self.assertRaises(campaign_state.InventoryValidationError):
            campaign_state.locked_append_provisional_final_row(final_csv, ["", "D1_mpnn1"], ["Rank", "Design"])
        with self.assertRaises(campaign_state.InventoryValidationError):
            campaign_state.locked_reconcile_provisional_final_csv(paths, mpnn_csv, final_labels, final_csv, design_labels)
        with self.assertRaises(campaign_state.InventoryValidationError):
            campaign_state.finalize_ranked_outputs(
                paths, mpnn_csv, final_labels, final_csv,
                {"zip_animations": False, "zip_plots": False},
                {"number_of_final_designs": 1}, design_labels, finalize=True,
            )
        self.assertEqual(outside.read_text(encoding="utf-8"), "Rank,Design\n")

    def test_bindcraft_record_accepted_final_row_live_and_nonfatal_on_preview_error(self):
        """Verify bindcraft.py's _record_accepted_final_row writes atomically, skips 0-byte PDBs, and warns non-fatally on error."""
        tree = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
        fn_node = next(
            node for node in tree.body
            if isinstance(node, ast.FunctionDef) and node.name == "_record_accepted_final_row"
        )
        mod = ast.fix_missing_locations(ast.Module(body=[fn_node], type_ignores=[]))
        out_dir = Path(self.tmp.name) / "driver_preview_helper"
        paths = campaign_state.generate_directories(out_dir)
        _, _, final_labels = campaign_state.generate_dataframe_labels()
        final_csv = out_dir / "final_design_stats.csv"
        campaign_state.locked_ensure_csv(final_csv, final_labels)

        env = {
            "_cs_mod": campaign_state,
            "final_csv": str(final_csv),
            "final_labels": final_labels,
            "insert_data": lambda *a: (_ for _ in ()).throw(AssertionError("should use _cs_mod")),
        }
        exec(compile(mod, str(ROOT / "bindcraft.py"), "exec"), env)
        record_fn = env["_record_accepted_final_row"]

        # 1) 0-byte or .tmp accepted PDB must NOT advertise a phantom row in final_design_stats.csv
        empty_pdb = Path(paths["Accepted"]) / "T_l70_s1_mpnn1_model1.pdb"
        empty_pdb.write_bytes(b"")
        tmp_named_pdb = Path(paths["Accepted"]) / "T.tmp_l70_s1_mpnn1_model1.pdb"
        tmp_named_pdb.write_text("ATOM 1\n", encoding="utf-8")
        row = [""] + ["T_l70_s1_mpnn1"] + [""] * (len(final_labels) - 2)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            record_fn(row, accepted_pdb_path=str(empty_pdb))
            record_fn(row, accepted_pdb_path=str(tmp_named_pdb))
        self.assertIn("invalid or empty", buf.getvalue())
        with final_csv.open(newline="", encoding="utf-8") as stream:
            self.assertEqual(list(csv.DictReader(stream)), [])

        # 2) Valid accepted PDB publishes row immediately before finalization
        empty_pdb.write_text("ATOM 1\n", encoding="utf-8")
        record_fn(row, accepted_pdb_path=str(empty_pdb))
        with final_csv.open(newline="", encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["Rank"], "")
        self.assertEqual(rows[0]["Design"], "T_l70_s1_mpnn1")

        # 3) Unreadable/corrupt existing CSV or transient read error NEVER wipes prior published bytes
        orig_bytes = final_csv.read_bytes()
        with patch.object(Path, "read_bytes", side_effect=OSError("transient read failure")):
            with self.assertRaises(OSError):
                campaign_state.locked_append_provisional_final_row(
                    final_csv, [""] + ["T_l70_s2_mpnn1"] + [""] * (len(final_labels) - 2), final_labels
                )
        self.assertEqual(final_csv.read_bytes(), orig_bytes)
        # Missing file with positional values and columns=None must fail cleanly
        with self.assertRaises(ValueError):
            campaign_state.locked_append_provisional_final_row(out_dir / "missing_final.csv", ["", "D1"], None)

        # 4) Preview I/O error emits warning and returns cleanly (does not abort worker)
        buf2 = io.StringIO()
        with patch.object(campaign_state, "locked_append_provisional_final_row", side_effect=OSError("transient io")):
            with contextlib.redirect_stdout(buf2):
                record_fn(row, accepted_pdb_path=str(empty_pdb))
        self.assertIn("Warning: failed to update provisional final_design_stats.csv", buf2.getvalue())

        # 5) Corrupted provisional final_design_stats.csv mid-run self-heals live from Accepted/ + mpnn_csv
        _, design_labels, _ = campaign_state.generate_dataframe_labels()
        mpnn_csv = out_dir / "mpnn_design_stats.csv"
        campaign_state.locked_ensure_csv(mpnn_csv, design_labels)
        for dname, seq, iptm in (("T_l70_s1_mpnn1", "A" * 70, "0.75"), ("T_l70_s2_mpnn1", "C" * 70, "0.88")):
            drow = {col: "" for col in design_labels}
            drow.update({"Design": dname, "Sequence": seq, "Average_i_pTM": iptm})
            campaign_state.locked_append_csv_row(mpnn_csv, [drow[c] for c in design_labels], design_labels)
            (Path(paths["Accepted"]) / f"{dname}_model1.pdb").write_text(f"PDB {dname}\n", encoding="utf-8")

        env.update({
            "os": os,
            "design_paths": paths,
            "mpnn_csv": str(mpnn_csv),
            "design_labels": design_labels,
            "rank_by_column": "Average_i_pTM",
        })
        final_csv.write_bytes(b"Rank,\xff\xfeCORRUPT_MID_RUN")
        row2 = [""] + ["T_l70_s2_mpnn1"] + [""] * (len(final_labels) - 2)
        buf3 = io.StringIO()
        with contextlib.redirect_stdout(buf3):
            record_fn(row2, accepted_pdb_path=str(Path(paths["Accepted"]) / "T_l70_s2_mpnn1_model1.pdb"))
        self.assertIn("rebuilt corrupted provisional final_design_stats.csv (2 design(s))", buf3.getvalue())
        with final_csv.open(newline="", encoding="utf-8") as stream:
            healed_rows = list(csv.DictReader(stream))
        self.assertEqual([r["Design"] for r in healed_rows], ["T_l70_s1_mpnn1", "T_l70_s2_mpnn1"])
        self.assertTrue(all(r["Rank"] == "" for r in healed_rows))

        # 6) preserve_existing_valid=True merges without clobbering newer sibling rows already healed
        self.assertTrue(
            campaign_state.locked_append_provisional_final_row(
                final_csv,
                [""] + ["T_l70_s3_mpnn1"] + [""] * (len(final_labels) - 2),
                final_labels,
            )
        )
        # Reconcile with preserve_existing_valid=True when mpnn_csv only has s1 & s2 must keep s3!
        merged_count = campaign_state.locked_reconcile_provisional_final_csv(
            design_paths=paths,
            mpnn_csv=mpnn_csv,
            final_labels=final_labels,
            final_csv=final_csv,
            design_labels=design_labels,
            rank_by="Average_i_pTM",
            preserve_existing_valid=True,
        )
        self.assertEqual(merged_count, 3)
        with final_csv.open(newline="", encoding="utf-8") as stream:
            merged_rows = list(csv.DictReader(stream))
        self.assertEqual([r["Design"] for r in merged_rows], ["T_l70_s1_mpnn1", "T_l70_s2_mpnn1", "T_l70_s3_mpnn1"])

    def test_live_monitor_permissions_truncation_healer_oserror_bom_and_symlink_mpnn(self):
        """Regression tests for live CSV permissions, truncation healer, OSError, BOM, and symlink handling."""
        out_dir = Path(self.tmp.name) / "live_monitor_fixes"
        paths = campaign_state.generate_directories(out_dir)
        _, design_labels, final_labels = campaign_state.generate_dataframe_labels()
        mpnn_csv = out_dir / "mpnn_design_stats.csv"
        final_csv = out_dir / "final_design_stats.csv"

        # 1) Freshly created CSVs and Ranked/ must get umask-adjusted permissions (not 0600/0700)
        expected_file_mode = campaign_state._default_file_mode()
        expected_dir_mode = campaign_state._default_dir_mode()
        campaign_state.locked_ensure_csv(final_csv, final_labels)
        self.assertEqual(os.stat(final_csv).st_mode & 0o777, expected_file_mode)
        self.assertNotEqual(os.stat(final_csv).st_mode & 0o777, 0o600)

        # 4) UTF-8 BOM-prefixed canonical mpnn_design_stats.csv must be detected, migrated, and append cleanly
        with mpnn_csv.open("wb") as raw:
            buf = io.StringIO()
            w = csv.writer(buf)
            w.writerow(design_labels)
            row_a = {c: "" for c in design_labels}
            row_a.update({"Design": "T_l70_s1_mpnn1", "Sequence": "A" * 70, "Average_i_pTM": "0.75"})
            w.writerow([row_a[c] for c in design_labels])
            raw.write(b"\xef\xbb\xbf" + buf.getvalue().encode("utf-8"))
        self.assertTrue(campaign_state.locked_migrate_csv_columns(mpnn_csv, design_labels))
        self.assertFalse(mpnn_csv.read_bytes().startswith(b"\xef\xbb\xbf"))
        row_b = {c: "" for c in design_labels}
        row_b.update({"Design": "T_l70_s2_mpnn1", "Sequence": "C" * 70, "Average_i_pTM": "0.85"})
        campaign_state.locked_append_csv_row(mpnn_csv, [row_b[c] for c in design_labels], design_labels)
        with mpnn_csv.open(newline="", encoding="utf-8") as stream:
            self.assertEqual([r["Design"] for r in csv.DictReader(stream)], ["T_l70_s1_mpnn1", "T_l70_s2_mpnn1"])

        # Seed A and B as accepted PDBs, then test C under truncation/malformed/mixed-rank scenarios
        for dname in ("T_l70_s1_mpnn1", "T_l70_s2_mpnn1"):
            (Path(paths["Accepted"]) / f"{dname}_model1.pdb").write_text(f"PDB {dname}\n", encoding="utf-8")
        row_c = {c: "" for c in design_labels}
        row_c.update({"Design": "T_l70_s3_mpnn1", "Sequence": "D" * 70, "Average_i_pTM": "0.92"})
        campaign_state.locked_append_csv_row(mpnn_csv, [row_c[c] for c in design_labels], design_labels)
        pdb_c = Path(paths["Accepted"]) / "T_l70_s3_mpnn1_model1.pdb"
        pdb_c.write_text("PDB T_l70_s3_mpnn1\n", encoding="utf-8")

        tree = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
        fn_node = next(
            node for node in tree.body
            if isinstance(node, ast.FunctionDef) and node.name == "_record_accepted_final_row"
        )
        env = {
            "os": os,
            "_cs_mod": campaign_state,
            "design_paths": paths,
            "mpnn_csv": str(mpnn_csv),
            "design_labels": design_labels,
            "final_csv": str(final_csv),
            "final_labels": final_labels,
            "rank_by_column": "Average_i_pTM",
            "insert_data": lambda *a: (_ for _ in ()).throw(AssertionError("should use _cs_mod")),
        }
        exec(compile(ast.fix_missing_locations(ast.Module(body=[fn_node], type_ignores=[])), str(ROOT / "bindcraft.py"), "exec"), env)
        record_fn = env["_record_accepted_final_row"]
        c_final_row = [""] + [row_c[c] for c in design_labels]

        # 2a) 0-byte truncation -> accepting C rebuilds [A, B, C]
        final_csv.write_bytes(b"")
        with contextlib.redirect_stdout(io.StringIO()):
            record_fn(c_final_row, accepted_pdb_path=str(pdb_c))
        with final_csv.open(newline="", encoding="utf-8") as stream:
            self.assertEqual([r["Design"] for r in csv.DictReader(stream)], ["T_l70_s1_mpnn1", "T_l70_s2_mpnn1", "T_l70_s3_mpnn1"])

        # 2b) Header-only truncation -> accepting C rebuilds [A, B, C]
        campaign_state.locked_ensure_csv(final_csv.with_suffix(".hdr"), final_labels)
        shutil.copyfile(final_csv.with_suffix(".hdr"), final_csv)
        with contextlib.redirect_stdout(io.StringIO()):
            record_fn(c_final_row, accepted_pdb_path=str(pdb_c))
        with final_csv.open(newline="", encoding="utf-8") as stream:
            self.assertEqual([r["Design"] for r in csv.DictReader(stream)], ["T_l70_s1_mpnn1", "T_l70_s2_mpnn1", "T_l70_s3_mpnn1"])

        # 2c) Mid-row truncation (wrong column count) or mixed numeric Rank -> rebuilds clean blank-rank [A, B, C]
        final_csv.write_text(",".join(final_labels) + "\n,T_l70_s1_mpnn1,HALF_ROW\n", encoding="utf-8")
        with contextlib.redirect_stdout(io.StringIO()):
            record_fn(c_final_row, accepted_pdb_path=str(pdb_c))
        with final_csv.open(newline="", encoding="utf-8") as stream:
            rows_after_half = list(csv.DictReader(stream))
        self.assertEqual([r["Design"] for r in rows_after_half], ["T_l70_s1_mpnn1", "T_l70_s2_mpnn1", "T_l70_s3_mpnn1"])

        final_csv.write_text(
            ",".join(final_labels) + "\n" + ",".join(["1", "T_l70_s1_mpnn1"] + [""] * (len(final_labels) - 2)) + "\n",
            encoding="utf-8",
        )
        with contextlib.redirect_stdout(io.StringIO()):
            record_fn(c_final_row, accepted_pdb_path=str(pdb_c))
        with final_csv.open(newline="", encoding="utf-8") as stream:
            rows_after_rank = list(csv.DictReader(stream))
        self.assertEqual([r["Design"] for r in rows_after_rank], ["T_l70_s1_mpnn1", "T_l70_s2_mpnn1", "T_l70_s3_mpnn1"])
        self.assertTrue(all(r["Rank"] == "" for r in rows_after_rank))

        # 3) Transient OSError while reading existing healed final_csv under preserve_existing_valid=True
        #    MUST propagate and leave the published [A, B, C] file untouched!
        good_bytes = final_csv.read_bytes()
        with patch.object(campaign_state, "_read_provisional_csv_unlocked", side_effect=OSError("transient nfs read")):
            with self.assertRaises(OSError):
                campaign_state.locked_reconcile_provisional_final_csv(
                    design_paths=paths, mpnn_csv=mpnn_csv, final_labels=final_labels,
                    final_csv=final_csv, design_labels=design_labels,
                    rank_by="Average_i_pTM", preserve_existing_valid=True,
                )
        self.assertEqual(final_csv.read_bytes(), good_bytes)

        # 1b) Fresh finalize_ranked_outputs (when final_csv was deleted) gets umask-adjusted file & Ranked/ dir modes
        final_csv.unlink()
        shutil.rmtree(paths["Accepted/Ranked"], ignore_errors=True)
        campaign_state.finalize_ranked_outputs(
            paths, mpnn_csv, final_labels, final_csv,
            {"zip_animations": False, "zip_plots": False},
            {"number_of_final_designs": 3}, design_labels, finalize=True,
        )
        self.assertEqual(os.stat(final_csv).st_mode & 0o777, expected_file_mode)
        self.assertEqual(os.stat(paths["Accepted/Ranked"]).st_mode & 0o777, expected_dir_mode)

        # 5) Symlinked authoritative mpnn_design_stats.csv must raise InventoryValidationError (never silently publish 0 designs)
        real_mpnn = out_dir / "real_mpnn.csv"
        shutil.move(str(mpnn_csv), str(real_mpnn))
        mpnn_csv.symlink_to(real_mpnn)
        ranked_before = final_csv.read_bytes()
        with self.assertRaises(campaign_state.InventoryValidationError):
            campaign_state.locked_reconcile_provisional_final_csv(
                design_paths=paths, mpnn_csv=mpnn_csv, final_labels=final_labels,
                final_csv=final_csv, design_labels=design_labels,
            )
        with self.assertRaises(campaign_state.InventoryValidationError):
            campaign_state.finalize_ranked_outputs(
                paths, mpnn_csv, final_labels, final_csv,
                {"zip_animations": False, "zip_plots": False},
                {"number_of_final_designs": 3}, design_labels, finalize=True,
            )
        self.assertEqual(final_csv.read_bytes(), ranked_before)

    def test_metal_probe_snippet_and_planner_nax_vs_opt_in_sg_agreement_and_cuda_cliff_warning(self):
        """Verify _METAL_PROBE_SNIPPET on caps=0x35/0x3f/0x20, planner/policy agreement, and updated CUDA cliff warning."""
        import ctypes as _ctypes
        import tempfile as _tempfile
        import warnings as _warnings

        def _exec_probe_snippet(caps_value: int, env_extra: dict) -> dict:
            with _tempfile.NamedTemporaryFile(suffix=".dylib") as fake_dylib:
                class _FakeAbiFn:
                    argtypes = []
                    restype = None
                    def __call__(self):
                        return caps_value

                class _FakeLib:
                    def __init__(self, path):
                        self.path = path
                        if path == fake_dylib.name:
                            self.metaljax_fbc_kernels_abi = _FakeAbiFn()

                clean_env = {
                    k: v for k, v in os.environ.items()
                    if not k.startswith(("FREEBINDCRAFT_METAL_", "METALJAX_"))
                }
                clean_env["METALJAX_PLUGIN_PATH"] = fake_dylib.name
                clean_env.update(env_extra)
                buf = io.StringIO()
                with (
                    patch.dict(os.environ, clean_env, clear=True),
                    patch.object(_ctypes, "CDLL", side_effect=lambda p, *a, **kw: _FakeLib(p)),
                    contextlib.redirect_stdout(buf),
                ):
                    exec(compile(design_workers._METAL_PROBE_SNIPPET, "<metal_probe>", "exec"), {})
                return json.loads(buf.getvalue().strip())

        # 1) M1-M4 fbc5 (caps=0x35) without opt-in -> has_metal_flash=False
        p35_off = _exec_probe_snippet(0x35, {})
        self.assertFalse(p35_off["has_metal_nax"])
        self.assertTrue(p35_off["has_metal_simdgroup_flash"])
        self.assertFalse(p35_off["metal_simdgroup_opt_in"])
        self.assertFalse(p35_off["has_metal_flash"])

        # 2) M1-M4 fbc5 (caps=0x35) with typo -> has_metal_flash=False
        p35_typo = _exec_probe_snippet(0x35, {"FREEBINDCRAFT_METAL_SIMDGROUP_FLASH": "typo"})
        self.assertFalse(p35_typo["metal_simdgroup_opt_in"])
        self.assertFalse(p35_typo["has_metal_flash"])

        # 3) M1-M4 fbc5 (caps=0x35) with explicit opt-in -> has_metal_flash=True, has_metal_nax=False
        for opt_var in ("FREEBINDCRAFT_METAL_SIMDGROUP_FLASH", "METALJAX_FORCE_SIMDGROUP_FLASH"):
            p35_on = _exec_probe_snippet(0x35, {opt_var: "1"})
            self.assertFalse(p35_on["has_metal_nax"])
            self.assertTrue(p35_on["has_metal_simdgroup_flash"])
            self.assertTrue(p35_on["metal_simdgroup_opt_in"])
            self.assertTrue(p35_on["has_metal_flash"])

        # 4) Bare 0x20 without v2 ABI 0x10 -> rejected even with opt-in!
        p20_on = _exec_probe_snippet(0x20, {"FREEBINDCRAFT_METAL_SIMDGROUP_FLASH": "1"})
        self.assertFalse(p20_on["has_metal_nax"])
        self.assertFalse(p20_on["has_metal_simdgroup_flash"])
        self.assertFalse(p20_on["has_metal_flash"])

        # 5) M5 NAX (caps=0x3f) without opt-in -> preserves raw metal_fbc_caps=0x3f, has_metal_r2_nax=True
        p3f = _exec_probe_snippet(0x3F, {})
        self.assertEqual(p3f["metal_fbc_caps"], 0x3F)
        self.assertTrue(p3f["has_metal_nax"])
        self.assertTrue(p3f["has_metal_r2_nax"])
        self.assertTrue(p3f["has_metal_simdgroup_flash"])
        self.assertFalse(p3f["metal_simdgroup_opt_in"])
        self.assertTrue(p3f["has_metal_flash"])

        # 5b) Legacy NAX caps=0x12 preserves metal_fbc_caps=0x12 (has_metal_r2_nax=False) -> planner denies Flash credit & NAX qual!
        p12 = _exec_probe_snippet(0x12, {})
        self.assertEqual(p12["metal_fbc_caps"], 0x12)
        self.assertTrue(p12["has_metal_nax"])
        self.assertFalse(p12["has_metal_r2_nax"])
        self.assertEqual(
            design_workers._metal_flash_plan_flags(p12, fast_kernels_enabled=True, environ={}),
            (False, False),
        )

        # 5c) Native C++ literal "1" grammar: METALJAX_FORCE_SIMDGROUP_FLASH=true does NOT opt in SG
        p35_force_true = _exec_probe_snippet(0x35, {"METALJAX_FORCE_SIMDGROUP_FLASH": "true"})
        self.assertFalse(p35_force_true["metal_simdgroup_opt_in"])
        self.assertFalse(p35_force_true["has_metal_flash"])
        self.assertEqual(
            design_workers._metal_flash_plan_flags(p3f, fast_kernels_enabled=True, environ={"METALJAX_FORCE_SIMDGROUP_FLASH": "true"}),
            (True, True),
        )
        # fbc4 0x1f + METALJAX_FORCE_SIMDGROUP_FLASH=1 cleanly falls through to NAX
        p1f = _exec_probe_snippet(0x1F, {"METALJAX_FORCE_SIMDGROUP_FLASH": "1"})
        self.assertEqual(p1f["metal_fbc_caps"], 0x1F)
        self.assertEqual(
            design_workers._metal_flash_plan_flags(p1f, fast_kernels_enabled=True, environ={"METALJAX_FORCE_SIMDGROUP_FLASH": "1"}),
            (True, True),
        )

        # 6) _plan_metal_workers keeps auto k=2 strictly on qualified M5 NAX (NOT opt-in SG!)
        clean_metal_env = {
            k: v for k, v in os.environ.items()
            if not k.startswith(("FREEBINDCRAFT_METAL_", "METALJAX_"))
        }
        auto_cfg = design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "auto"), {})
        sg_128 = {
            "device_id": "metal:0", "total_gb": 128.0, "claimed_gb": 20.0,
            "available_gb": 108.0, "recommended_working_set_gb": 96.0,
            "metal_fbc_caps": 0x35,
            "has_metal_nax": False, "has_metal_simdgroup_flash": True,
            "metal_simdgroup_opt_in": True, "has_metal_flash": True,
        }
        with patch.dict(os.environ, {**clean_metal_env, "FREEBINDCRAFT_METAL_SIMDGROUP_FLASH": "1"}, clear=True), \
             patch.object(design_workers, "_metal_active", return_value=True), \
             patch.object(design_workers, "discover_metal_device", return_value=sg_128), \
             patch.object(design_workers, "available_cpu_cores", return_value=16):
            plan_sg_auto = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            self.assertEqual(len(plan_sg_auto), 1)
            self.assertIn("metal_auto_non_nax", plan_sg_auto[0]["decision"])

        nax_128 = dict(sg_128, metal_fbc_caps=0x3F, has_metal_nax=True, has_metal_r2_nax=True, metal_simdgroup_opt_in=False)
        with patch.dict(os.environ, clean_metal_env, clear=True), \
             patch.object(design_workers, "_metal_active", return_value=True), \
             patch.object(design_workers, "discover_metal_device", return_value=nax_128), \
             patch.object(design_workers, "available_cpu_cores", return_value=16):
            plan_nax_auto = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            self.assertEqual(len(plan_nax_auto), 2)
            self.assertIn("metal_auto_packed", plan_nax_auto[0]["decision"])

            # Solo N=512 on 128 GiB NAX estimates 29 GiB, while explicit k=2 (co_tenants=2) stays on
            # conservative cubic (54.06 GiB/worker > 34.5 GiB/worker) and safely caps to k=1!
            self.assertEqual(
                design_workers.estimate_metal_working_set_gb(512, flash_attention=True, nax_qualified=True, total_gb=128.0, co_tenants=1),
                29.0,
            )
            self.assertGreater(
                design_workers.estimate_metal_working_set_gb(512, flash_attention=True, nax_qualified=True, total_gb=128.0, co_tenants=2),
                50.0,
            )
            man2_cfg = design_workers.resolve_multi_gpu_config(_parse_cli("--workers-per-gpu", "2"), {})
            with _warnings.catch_warnings(record=True):
                _warnings.simplefilter("always")
                plan_nax_512 = design_workers.plan_design_workers(man2_cfg, residue_count=512, backend="tmol")
            self.assertEqual(len(plan_nax_512), 1)

            # Explicit k=2 at N=406 (22 GiB/worker <= 34.5 GiB/worker) still fits k=2 cleanly!
            plan_nax_406 = design_workers.plan_design_workers(man2_cfg, residue_count=406, backend="tmol")
            self.assertEqual(len(plan_nax_406), 2)

        with patch.dict(os.environ, {**clean_metal_env, "FREEBINDCRAFT_METAL_SIMDGROUP_FLASH": "1"}, clear=True), \
             patch.object(design_workers, "_metal_active", return_value=True), \
             patch.object(design_workers, "discover_metal_device", return_value=sg_128), \
             patch.object(design_workers, "available_cpu_cores", return_value=16), \
             _warnings.catch_warnings(record=True):
            _warnings.simplefilter("always")
            plan_sg_512 = design_workers.plan_design_workers(man2_cfg, residue_count=512, backend="tmol")
            self.assertEqual(len(plan_sg_512), 1)

        # 7) Updated CUDA cliff warning accurately describes Flash-safe cliff chunking (not ~3.7x subbatch=4)
        #    and reflects explicit FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE overrides in {32, 64, 128}
        cueq_card = {"uuid": "GPU-48", "cc_major": 8, "cc_minor": 9, "sm_count": 142, "compute_mode": 0, "has_cueq_pkg": True}
        man3_cfg = design_workers.resolve_multi_gpu_config(
            _parse_cli("--workers-per-gpu", "3", "--gpu-memory-cap", "0.95"), {}
        )
        with _warnings.catch_warnings(record=True) as caught, \
             patch.object(design_workers, "estimate_design_bfc_memory_gb", return_value=10.0):
            _warnings.simplefilter("always")
            k_man3, _ = design_workers.choose_cuda_workers_for_card(
                man3_cfg, 47.5, 460, backend="pyrosetta", total_gb=48.0,
                card_meta=cueq_card, environ={},
            )
        self.assertEqual(k_man3, 3)
        cliff_msgs = [str(w.message) for w in caught if "unchunked cap=" in str(w.message)]
        self.assertTrue(cliff_msgs, f"Expected cliff warning, got {[str(w.message) for w in caught]}")
        self.assertIn("Flash-safe cliff chunking", cliff_msgs[0])
        self.assertNotIn("3.7x", cliff_msgs[0])

        with _warnings.catch_warnings(record=True) as caught_ov, \
             patch.object(design_workers, "estimate_design_bfc_memory_gb", return_value=10.0):
            _warnings.simplefilter("always")
            design_workers.choose_cuda_workers_for_card(
                man3_cfg, 47.5, 460, backend="pyrosetta", total_gb=48.0,
                card_meta=cueq_card, environ={"FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE": "128"},
            )
        ov_msgs = [str(w.message) for w in caught_ov if "unchunked cap=" in str(w.message)]
        self.assertTrue(ov_msgs)
        self.assertIn("subbatch_size=128 via FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE override", ov_msgs[0])

    def test_cuda_mps_flagship_tmol_recalibration_and_liveness_probe(self):
        auto_cfg = design_workers.resolve_multi_gpu_config(
            _parse_cli("--workers-per-gpu", "auto"), {}
        )
        rtx_pro_6000 = {"uuid": "GPU-96", "cc_major": 12, "cc_minor": 0, "sm_count": 188, "compute_mode": 0, "has_cueq_pkg": True}
        h200 = {"uuid": "GPU-141", "cc_major": 9, "cc_minor": 0, "sm_count": 132, "compute_mode": 0, "has_cueq_pkg": True}
        l40s = {"uuid": "GPU-48", "cc_major": 8, "cc_minor": 9, "sm_count": 142, "compute_mode": 0, "has_cueq_pkg": True}
        rtx_5090 = {"uuid": "GPU-32", "cc_major": 12, "cc_minor": 0, "sm_count": 170, "compute_mode": 0, "has_cueq_pkg": True}
        low_sm_hopper = {"uuid": "GPU-H", "cc_major": 9, "cc_minor": 0, "sm_count": 96, "compute_mode": 0, "has_cueq_pkg": True}

        # Flagship >= 70 GiB Hopper/Blackwell (>= 120 SMs) under tmol + MPS:
        # N <= 160 -> k=3 (never k=4); 160 < N <= 224 -> k=2; N >= 225 -> k=1.
        for meta, free_gb, tot_gb in ((rtx_pro_6000, 95.0, 95.0), (h200, 140.0, 140.0)):
            k146_mps, _ = design_workers.choose_cuda_workers_for_card(
                auto_cfg, free_gb, 146, backend="tmol", total_gb=tot_gb, card_meta=meta, mps_active=True, environ={},
            )
            k220_mps, _ = design_workers.choose_cuda_workers_for_card(
                auto_cfg, free_gb, 220, backend="tmol", total_gb=tot_gb, card_meta=meta, mps_active=True, environ={},
            )
            k225_mps, _ = design_workers.choose_cuda_workers_for_card(
                auto_cfg, free_gb, 225, backend="tmol", total_gb=tot_gb, card_meta=meta, mps_active=True, environ={},
            )
            k406_mps, _ = design_workers.choose_cuda_workers_for_card(
                auto_cfg, free_gb, 406, backend="tmol", total_gb=tot_gb, card_meta=meta, mps_active=True, environ={},
            )
            self.assertEqual((k146_mps, k220_mps, k225_mps, k406_mps), (3, 2, 1, 1))

            # Without MPS: unchanged conservative rules (k=2 at N<=160, k=1 at N=220 and N=406)
            k146_no, _ = design_workers.choose_cuda_workers_for_card(
                auto_cfg, free_gb, 146, backend="tmol", total_gb=tot_gb, card_meta=meta, mps_active=False, environ={},
            )
            k220_no, _ = design_workers.choose_cuda_workers_for_card(
                auto_cfg, free_gb, 220, backend="tmol", total_gb=tot_gb, card_meta=meta, mps_active=False, environ={},
            )
            self.assertEqual((k146_no, k220_no), (2, 1))

        # Non-flagship GPUs, non-tmol backends, omm-cuda relax overrides, --no-fast-kernels,
        # and capped flagships (24/32 GiB logical cap) stay strictly on baseline decisions!
        k_l40s, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 47.0, 220, backend="tmol", total_gb=47.5, card_meta=l40s, mps_active=True, environ={},
        )
        k_5090, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 31.0, 146, backend="tmol", total_gb=31.5, card_meta=rtx_5090, mps_active=True, environ={},
        )
        k_lowsm, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 95.0, 220, backend="tmol", total_gb=95.0, card_meta=low_sm_hopper, mps_active=True, environ={},
        )
        k_omm, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 95.0, 220, backend="openmm", total_gb=95.0, card_meta=rtx_pro_6000, mps_active=True, environ={},
        )
        k_omm_relax, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 140.0, 146, backend="tmol", total_gb=140.0, card_meta=h200,
            mps_active=True, relax_backend="omm-cuda", environ={},
        )
        k_omm_traj, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 140.0, 146, backend="tmol", total_gb=140.0, card_meta=h200,
            mps_active=True, trajectory_relax_backend="omm-cuda", environ={},
        )
        k_no_fast, _ = design_workers.choose_cuda_workers_for_card(
            auto_cfg, 140.0, 146, backend="tmol", total_gb=140.0, card_meta=h200,
            mps_active=True, fast_kernels_enabled=False, environ={},
        )
        cap32_cfg = design_workers.resolve_multi_gpu_config(
            _parse_cli("--workers-per-gpu", "auto", "--gpu-memory-cap", "0.335"), {}
        )
        k_cap32, _ = design_workers.choose_cuda_workers_for_card(
            cap32_cfg, 95.593, 220, backend="tmol", total_gb=95.593, card_meta=rtx_pro_6000,
            mps_active=True, environ={},
        )
        self.assertEqual(
            (k_l40s, k_5090, k_lowsm, k_omm, k_omm_relax, k_omm_traj, k_no_fast, k_cap32),
            (1, 1, 1, 1, 2, 2, 2, 1),
        )

        # Unmeasured k>=4 throughput estimates stay strictly identical between MPS and non-MPS
        for n_check in (146, 220):
            t_k4_mps = design_workers.estimate_relative_throughput(
                4, n_check, "tmol", sm_count=132, mps_active=True, total_gb=140.0, cc_major=9,
                kernel_mode="cueq_o2", effective_logical_total_gb=140.0, environ={},
            )
            t_k4_no = design_workers.estimate_relative_throughput(
                4, n_check, "tmol", sm_count=132, mps_active=False, total_gb=140.0, cc_major=9,
                kernel_mode="cueq_o2", effective_logical_total_gb=140.0, environ={},
            )
            self.assertEqual(t_k4_mps, t_k4_no)

        # _nvidia_mps_active is fail-closed: rejects missing binary, stale pipe, timeout,
        # non-numeric diagnostic output, and out-of-range values; accepts only valid (0, 100].
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "control").write_text("")
            with patch.dict(os.environ, {"CUDA_MPS_PIPE_DIRECTORY": tmp}):
                with patch.object(
                    design_workers.subprocess,
                    "run",
                    return_value=subprocess.CompletedProcess(["nvidia-cuda-mps-control"], 1, "", "no daemon"),
                ):
                    self.assertFalse(design_workers._nvidia_mps_active())
                with patch.object(
                    design_workers.subprocess,
                    "run",
                    return_value=subprocess.CompletedProcess(["nvidia-cuda-mps-control"], 0, "warning: disconnected\n", ""),
                ):
                    self.assertFalse(design_workers._nvidia_mps_active())
                with patch.object(
                    design_workers.subprocess,
                    "run",
                    return_value=subprocess.CompletedProcess(["nvidia-cuda-mps-control"], 0, "0.0\n", ""),
                ):
                    self.assertFalse(design_workers._nvidia_mps_active())
                with patch.object(
                    design_workers.subprocess,
                    "run",
                    return_value=subprocess.CompletedProcess(["nvidia-cuda-mps-control"], 0, "nan\n", ""),
                ):
                    self.assertFalse(design_workers._nvidia_mps_active())
                with patch.object(
                    design_workers.subprocess,
                    "run",
                    side_effect=subprocess.TimeoutExpired(["nvidia-cuda-mps-control"], 1.5),
                ):
                    self.assertFalse(design_workers._nvidia_mps_active())
                with patch.object(design_workers.subprocess, "run", side_effect=FileNotFoundError()):
                    self.assertFalse(design_workers._nvidia_mps_active())
                with patch.object(
                    design_workers.subprocess,
                    "run",
                    return_value=subprocess.CompletedProcess(["nvidia-cuda-mps-control"], 0, "100.0\n", ""),
                ):
                    self.assertTrue(design_workers._nvidia_mps_active())

        # Per-GPU MPS coverage in plan_design_workers:
        # 1) Two exclusive-mode H200s where MPS daemon is alive but covers ONLY GPU-0 ->
        #    GPU-0 gets k=3, GPU-1 (uncovered exclusive) gets k=1!
        # 2) Two exclusive-mode H200s with unknown per-GPU coverage (no server listed) ->
        #    BOTH fail closed to k=1!
        # 3) Single-GPU Default-mode H200 with live control daemon (lazy server) -> k=3;
        #    single-GPU Exclusive-mode H200 with unknown coverage (no server listed) -> k=1!
        h200_excl_0 = {"uuid": "GPU-H200-0", "cc_major": 9, "cc_minor": 0, "sm_count": 132, "compute_mode": 3, "has_cueq_pkg": True}
        h200_excl_1 = {"uuid": "GPU-H200-1", "cc_major": 9, "cc_minor": 0, "sm_count": 132, "compute_mode": 3, "has_cueq_pkg": True}
        h200_def_0 = {"uuid": "GPU-H200-0", "cc_major": 9, "cc_minor": 0, "sm_count": 132, "compute_mode": 0, "has_cueq_pkg": True}

        def _fake_smi_factory(uuids_out: str, apps_out: str):
            def _fake_run(cmd, **kw):
                if "--query-gpu=uuid" in cmd:
                    return subprocess.CompletedProcess(cmd, 0, uuids_out, "")
                if "--query-compute-apps=gpu_uuid,process_name" in cmd:
                    return subprocess.CompletedProcess(cmd, 0, apps_out, "")
                return subprocess.CompletedProcess(cmd, 1, "", "unexpected")
            return _fake_run

        with patch.object(design_workers, "_nvidia_mps_active", return_value=True), \
             patch.object(design_workers, "selected_design_gpus", return_value=["GPU-H200-0", "GPU-H200-1"]), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={"GPU-H200-0": (140.0, 140.4), "GPU-H200-1": (140.0, 140.4)}), \
             patch.object(design_workers, "design_gpu_capabilities", return_value={"GPU-H200-0": h200_excl_0, "GPU-H200-1": h200_excl_1}), \
             patch.object(design_workers, "host_memory_worker_ceiling", return_value=8), \
             patch.object(design_workers, "cpu_core_worker_ceiling", return_value=8):
            # Only GPU-H200-0 has an active nvidia-cuda-mps-server (GPU-H200-1 has uppercase lookalike)
            with patch.object(
                design_workers.subprocess,
                "run",
                side_effect=_fake_smi_factory(
                    "GPU-H200-0\nGPU-H200-1\n",
                    "GPU-H200-0, /usr/bin/nvidia-cuda-mps-server\nGPU-H200-1, /bin/NVIDIA-CUDA-MPS-SERVER\n",
                ),
            ):
                plan_partial = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            counts_partial = {"GPU-H200-0": 0, "GPU-H200-1": 0}
            for item in plan_partial:
                counts_partial[item["gpu"]] += 1
            self.assertEqual(counts_partial, {"GPU-H200-0": 3, "GPU-H200-1": 1})

            # Unknown coverage (no nvidia-cuda-mps-server listed) on 2 exclusive H200s -> both k=1
            with patch.object(
                design_workers.subprocess,
                "run",
                side_effect=_fake_smi_factory("GPU-H200-0\nGPU-H200-1\n", ""),
            ):
                plan_unknown = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            counts_unknown = {"GPU-H200-0": 0, "GPU-H200-1": 0}
            for item in plan_unknown:
                counts_unknown[item["gpu"]] += 1
            self.assertEqual(counts_unknown, {"GPU-H200-0": 1, "GPU-H200-1": 1})

        # Single-GPU host: Default mode with live daemon -> k=3; Exclusive/unknown/malformed -> fail closed
        with patch.object(design_workers, "_nvidia_mps_active", return_value=True), \
             patch.object(design_workers, "selected_design_gpus", return_value=["GPU-H200-0"]), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={"GPU-H200-0": (140.0, 140.4)}), \
             patch.object(design_workers, "host_memory_worker_ceiling", return_value=8), \
             patch.object(design_workers, "cpu_core_worker_ceiling", return_value=8), \
             patch.object(design_workers.subprocess, "run", side_effect=_fake_smi_factory("GPU-H200-0\n", "")):
            with patch.object(design_workers, "design_gpu_capabilities", return_value={"GPU-H200-0": h200_def_0}):
                plan_1gpu_def = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            self.assertEqual(len(plan_1gpu_def), 3)
            with patch.object(design_workers, "design_gpu_capabilities", return_value={"GPU-H200-0": h200_excl_0}):
                plan_1gpu_excl = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            self.assertEqual(len(plan_1gpu_excl), 1)
            for bad_mode in (None, False, 0.5, float("inf"), "0"):
                bad_meta = dict(h200_def_0, compute_mode=bad_mode)
                self.assertEqual(
                    design_workers._nvidia_mps_active_gpus(["GPU-H200-0"], gpu_caps={"GPU-H200-0": bad_meta}),
                    set(),
                )
                with patch.object(design_workers, "design_gpu_capabilities", return_value={"GPU-H200-0": bad_meta}):
                    plan_bad = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
                # Falls back to baseline non-MPS k=2 (no MPS uplift, no OverflowError)
                self.assertEqual(len(plan_bad), 2)

        # Discovery preserves unknown/bool/null compute_mode as None (never coerces to 0)
        for raw_json_mode in ("null", "false", "0.5"):
            payload = (
                f'[{{"uuid": "GPU-H200-0", "cc_major": 9, "cc_minor": 0, "sm_count": 132, '
                f'"compute_mode": {raw_json_mode}, "total_gb": 140.4, "has_cueq_pkg": true}}]'
            )
            with patch.object(
                design_workers.subprocess,
                "run",
                return_value=subprocess.CompletedProcess(["py"], 0, payload, ""),
            ):
                caps = design_workers.design_gpu_capabilities()
            self.assertIsNone(caps["GPU-H200-0"]["compute_mode"])

    def test_mps_packing_startup_hint_ux(self):
        """Verify non-intrusive CUDA MPS startup hint fires only when flagship MPS unlocks higher k."""
        auto_cfg = {
            "auto_multi_gpu": True,
            "gpu_ids": None,
            "design_workers": None,
            "workers_per_gpu": "auto",
            "max_workers_per_gpu": 8,
            "gpu_memory_cap": "auto",
        }
        h200_def = {"uuid": "GPU-H200-0", "cc_major": 9, "cc_minor": 0, "sm_count": 132, "compute_mode": 0, "has_cueq_pkg": True}
        h200_excl = dict(h200_def, compute_mode=3)
        l40s = {"uuid": "GPU-L40S", "cc_major": 8, "cc_minor": 9, "sm_count": 142, "compute_mode": 0, "has_cueq_pkg": True}

        with patch.object(design_workers, "_nvidia_mps_active", return_value=False), \
             patch.object(design_workers, "selected_design_gpus", return_value=["GPU-H200-0"]), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={"GPU-H200-0": (140.0, 140.4)}), \
             patch.object(design_workers, "design_gpu_capabilities", return_value={"GPU-H200-0": h200_def}), \
             patch.object(design_workers, "host_memory_worker_ceiling", return_value=8), \
             patch.object(design_workers, "cpu_core_worker_ceiling", return_value=8):
            # Default flagship auto without MPS: N=146 -> k=2 granted, hint recommends k=3
            plan_146 = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            self.assertEqual(len(plan_146), 2)
            hints_146 = design_workers.format_mps_packing_hints(plan_146)
            self.assertEqual(len(hints_146), 1)
            self.assertIn("k=3", hints_146[0])
            self.assertIn("docs/platforms.md#nvidia-cuda-mps", hints_146[0])

            # N=220 -> k=1 granted, hint recommends k=2
            plan_220 = design_workers.plan_design_workers(auto_cfg, residue_count=220, backend="tmol")
            self.assertEqual(len(plan_220), 1)
            hints_220 = design_workers.format_mps_packing_hints(plan_220)
            self.assertEqual(len(hints_220), 1)
            self.assertIn("k=2", hints_220[0])

            # Both omm-cuda relax overrides stay withheld from auto MPS uplift -> NO MPS hint
            self.assertEqual(
                design_workers.format_mps_packing_hints(
                    design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol", trajectory_relax_backend="omm-cuda")
                ),
                [],
            )
            self.assertEqual(
                design_workers.format_mps_packing_hints(
                    design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol", relax_backend="omm-cuda")
                ),
                [],
            )

            # Suppressed when N>224, --workers-per-gpu 1, --no-fast-kernels, budget=1, design_workers=2, or low free VRAM
            self.assertEqual(design_workers.format_mps_packing_hints(design_workers.plan_design_workers(auto_cfg, residue_count=406, backend="tmol")), [])
            self.assertEqual(design_workers.format_mps_packing_hints(design_workers.plan_design_workers(dict(auto_cfg, workers_per_gpu=1), residue_count=146, backend="tmol")), [])
            self.assertEqual(design_workers.format_mps_packing_hints(design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol", fast_kernels_enabled=False)), [])
            self.assertEqual(design_workers.format_mps_packing_hints(design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol", trajectory_budget=1)), [])
            self.assertEqual(design_workers.format_mps_packing_hints(design_workers.plan_design_workers(dict(auto_cfg, design_workers=2), residue_count=146, backend="tmol")), [])
            self.assertEqual(design_workers.format_mps_packing_hints(design_workers.plan_design_workers(dict(auto_cfg, gpu_memory_cap=0.20), residue_count=146, backend="tmol")), [])

        # Low free VRAM (only 29 GiB free on 140.4 GiB H200 -> ~7.9 GiB under 0.85 cap): k=1 fits, k=2/3 do not -> NO false hint!
        with patch.object(design_workers, "_nvidia_mps_active", return_value=False), \
             patch.object(design_workers, "selected_design_gpus", return_value=["GPU-H200-0"]), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={"GPU-H200-0": (29.0, 140.4)}), \
             patch.object(design_workers, "design_gpu_capabilities", return_value={"GPU-H200-0": h200_def}), \
             patch.object(design_workers, "host_memory_worker_ceiling", return_value=8), \
             patch.object(design_workers, "cpu_core_worker_ceiling", return_value=8):
            plan_low_free = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            self.assertEqual(len(plan_low_free), 1)
            self.assertEqual(design_workers.format_mps_packing_hints(plan_low_free), [])

        # Exclusive-mode flagship without MPS: granted k=1, hint recommends k=3 with server attachment note
        with patch.object(design_workers, "_nvidia_mps_active", return_value=False), \
             patch.object(design_workers, "selected_design_gpus", return_value=["GPU-H200-0"]), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={"GPU-H200-0": (140.0, 140.4)}), \
             patch.object(design_workers, "design_gpu_capabilities", return_value={"GPU-H200-0": h200_excl}), \
             patch.object(design_workers, "host_memory_worker_ceiling", return_value=8), \
             patch.object(design_workers, "cpu_core_worker_ceiling", return_value=8):
            plan_excl = design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            self.assertEqual(len(plan_excl), 1)
            hints_excl = design_workers.format_mps_packing_hints(plan_excl)
            self.assertEqual(len(hints_excl), 1)
            self.assertIn("k=3", hints_excl[0])
            self.assertIn("nvidia-cuda-mps-server", hints_excl[0])

        # Multi-GPU global-cap hint allocation: never double-spend shared worker slots!
        h200_def_1 = dict(h200_def, uuid="GPU-H200-1")
        h200_excl_1 = dict(h200_excl, uuid="GPU-H200-1")
        with patch.object(design_workers, "_nvidia_mps_active", return_value=False), \
             patch.object(design_workers, "selected_design_gpus", return_value=["GPU-H200-0", "GPU-H200-1"]), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={"GPU-H200-0": (140.0, 140.4), "GPU-H200-1": (140.0, 140.4)}), \
             patch.object(design_workers, "host_memory_worker_ceiling", return_value=8), \
             patch.object(design_workers, "cpu_core_worker_ceiling", return_value=8):
            with patch.object(design_workers, "design_gpu_capabilities", return_value={"GPU-H200-0": h200_def, "GPU-H200-1": h200_def_1}):
                # --design-workers 5: non-MPS grants (2, 2); MPS grants (3, 2) -> ONLY gpu 0 gets k=3 hint!
                hints_dw5 = design_workers.format_mps_packing_hints(
                    design_workers.plan_design_workers(dict(auto_cfg, design_workers=5), residue_count=146, backend="tmol")
                )
                self.assertEqual(len(hints_dw5), 1)
                self.assertIn("gpu 0", hints_dw5[0])
                self.assertIn("k=3", hints_dw5[0])
                self.assertIn("nvidia-cuda-mps-server", hints_dw5[0])

                # --max-attempts 5: same global cap -> ONLY gpu 0 gets k=3 hint!
                hints_b5 = design_workers.format_mps_packing_hints(
                    design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol", trajectory_budget=5)
                )
                self.assertEqual(len(hints_b5), 1)
                self.assertIn("gpu 0", hints_b5[0])
                self.assertIn("k=3", hints_b5[0])

            with patch.object(design_workers, "design_gpu_capabilities", return_value={"GPU-H200-0": h200_excl, "GPU-H200-1": h200_excl_1}):
                # Two Exclusive-mode H200s capped at --design-workers 4: non-MPS (1, 1); MPS grants (2, 2) -> both hint k=2!
                hints_excl4 = design_workers.format_mps_packing_hints(
                    design_workers.plan_design_workers(dict(auto_cfg, design_workers=4), residue_count=146, backend="tmol")
                )
                self.assertEqual(len(hints_excl4), 2)
                self.assertIn("gpu 0", hints_excl4[0])
                self.assertIn("k=2", hints_excl4[0])
                self.assertIn("nvidia-cuda-mps-server", hints_excl4[0])
                self.assertIn("gpu 1", hints_excl4[1])
                self.assertIn("k=2", hints_excl4[1])
                self.assertIn("nvidia-cuda-mps-server", hints_excl4[1])

        # Mixed-GPU Exclusive A100 + Default H200 with --design-workers 4:
        # Full MPS grants (2, 2), so H200 (already at 2) must NOT emit a false k=3 hint!
        a100_excl = {"uuid": "GPU-A100", "cc_major": 8, "cc_minor": 0, "sm_count": 108, "compute_mode": 3, "has_cueq_pkg": True}
        with patch.object(design_workers, "_nvidia_mps_active", return_value=False), \
             patch.object(design_workers, "selected_design_gpus", return_value=["GPU-A100", "GPU-H200-0"]), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={"GPU-A100": (79.0, 80.0), "GPU-H200-0": (140.0, 140.4)}), \
             patch.object(design_workers, "design_gpu_capabilities", return_value={"GPU-A100": a100_excl, "GPU-H200-0": h200_def}), \
             patch.object(design_workers, "host_memory_worker_ceiling", return_value=8), \
             patch.object(design_workers, "cpu_core_worker_ceiling", return_value=8):
            plan_mixed_4 = design_workers.plan_design_workers(dict(auto_cfg, design_workers=4), residue_count=146, backend="tmol")
            self.assertEqual([w["gpu"] for w in plan_mixed_4].count("GPU-H200-0"), 2)
            self.assertEqual(design_workers.format_mps_packing_hints(plan_mixed_4), [])
            # With --design-workers 5, full MPS grants (2, 3), so H200 legitimately hints k=3
            hints_mixed_5 = design_workers.format_mps_packing_hints(
                design_workers.plan_design_workers(dict(auto_cfg, design_workers=5), residue_count=146, backend="tmol")
            )
            self.assertEqual(len(hints_mixed_5), 1)
            self.assertIn("k=3", hints_mixed_5[0])

        # Multi-GPU host with ONLY 1 Default H200 selected (daemon already up, zero server attachments):
        # Coverage checks host GPU count (>1) and requires nvidia-cuda-mps-server attachment -> hint must say so!
        with patch.object(design_workers, "_nvidia_mps_active", return_value=True), \
             patch.object(design_workers, "_nvidia_mps_active_gpus", return_value=set()), \
             patch.object(design_workers, "selected_design_gpus", return_value=["GPU-H200-0"]), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={"GPU-A100": (79.0, 80.0), "GPU-H200-0": (140.0, 140.4)}), \
             patch.object(design_workers, "design_gpu_capabilities", return_value={"GPU-A100": a100_excl, "GPU-H200-0": h200_def}), \
             patch.object(design_workers, "host_memory_worker_ceiling", return_value=8), \
             patch.object(design_workers, "cpu_core_worker_ceiling", return_value=8):
            hints_sel1 = design_workers.format_mps_packing_hints(
                design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")
            )
            self.assertEqual(len(hints_sel1), 1)
            self.assertIn("k=3", hints_sel1[0])
            self.assertIn("nvidia-cuda-mps-server", hints_sel1[0])

        # Explicit non-OMM stage value MUST override inherited BINDCRAFT_RELAX_BACKEND=omm-cuda
        with patch.dict(os.environ, {"BINDCRAFT_RELAX_BACKEND": "omm-cuda"}, clear=False):
            self.assertFalse(design_workers._omm_cuda_relax_active("backend", None))
            self.assertFalse(design_workers._omm_cuda_relax_active("auto", None))
            self.assertTrue(design_workers._omm_cuda_relax_active(None, None))
            self.assertTrue(design_workers._omm_cuda_relax_active("backend", "omm-cuda"))
        with patch.dict(os.environ, {"BINDCRAFT_TRAJECTORY_RELAX_BACKEND": "omm-cuda"}, clear=False):
            self.assertTrue(design_workers._omm_cuda_relax_active("backend", None))
            self.assertFalse(design_workers._omm_cuda_relax_active("backend", "backend"))

        # Non-flagship 48 GiB Ada card -> NO hint
        with patch.object(design_workers, "_nvidia_mps_active", return_value=False), \
             patch.object(design_workers, "selected_design_gpus", return_value=["GPU-L40S"]), \
             patch.object(design_workers, "design_gpu_memory_gb", return_value={"GPU-L40S": (47.5, 48.0)}), \
             patch.object(design_workers, "design_gpu_capabilities", return_value={"GPU-L40S": l40s}), \
             patch.object(design_workers, "host_memory_worker_ceiling", return_value=8), \
             patch.object(design_workers, "cpu_core_worker_ceiling", return_value=8):
            self.assertEqual(design_workers.format_mps_packing_hints(design_workers.plan_design_workers(auto_cfg, residue_count=146, backend="tmol")), [])


if __name__ == "__main__":
    unittest.main()
