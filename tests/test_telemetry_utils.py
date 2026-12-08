"""Unit tests for Phase 0 pure-stdlib sidecar telemetry (functions/telemetry_utils.py)."""
from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import tempfile
import time
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import bindcraft_stdlib

telemetry_utils = bindcraft_stdlib.load_stdlib_module(
    "_test_telemetry_utils",
    os.path.join("functions", "telemetry_utils.py"),
    repo_root=str(ROOT),
)


class TelemetryUtilsTests(unittest.TestCase):
    def test_recorder_writes_jsonl_and_honors_disable_env(self):
        with tempfile.TemporaryDirectory() as tmp:
            with mock.patch.dict(os.environ, {"BINDCRAFT_TELEMETRY": "0"}):
                self.assertFalse(telemetry_utils.telemetry_enabled())
                rec_off = telemetry_utils.TelemetryRecorder(tmp, invocation_id="inv1", role="worker", worker_id=0)
                self.assertFalse(rec_off.enabled)
                self.assertIsNone(rec_off.file_path)
                rec_off.emit("manifest", flush=True, foo=1)
                rec_off.close()
                self.assertFalse((Path(tmp) / "telemetry").exists())

            with mock.patch.dict(os.environ, {"BINDCRAFT_TELEMETRY": "1"}):
                self.assertTrue(telemetry_utils.telemetry_enabled())
                rec = telemetry_utils.TelemetryRecorder(
                    tmp, invocation_id="inv_abc", role="worker", worker_id=2, device_id="GPU-0"
                )
                self.assertTrue(rec.enabled)
                self.assertIsNotNone(rec.file_path)
                rec.emit("manifest", worker_count=2)
                rec.emit("worker_init", flush=True, t_import_jax_s=1.23)
                rec.close()

                lines = Path(rec.file_path).read_text(encoding="utf-8").splitlines()
                self.assertEqual(len(lines), 2)
                r1, r2 = json.loads(lines[0]), json.loads(lines[1])
                self.assertEqual(r1["v"], 1)
                self.assertEqual(r1["kind"], "manifest")
                self.assertEqual(r1["event_seq"], 1)
                self.assertEqual(r1["worker_id"], 2)
                self.assertEqual(r2["kind"], "worker_init")
                self.assertEqual(r2["event_seq"], 2)
                self.assertAlmostEqual(r2["t_import_jax_s"], 1.23, places=4)

    def test_trajectory_telemetry_partition_of_unity_and_step_stats(self):
        t0 = 1_000_000_000
        tt = telemetry_utils.TrajectoryTelemetry(attempt_index=1, claim_id="c1", start_mono_ns=t0)
        tt.design_name = "UBQ_l70_s42"
        tt.L_target = 76
        tt.L_binder = 70
        tt.N_total = 146
        tt.mark_stage("claim_sched_s", end_mono_ns=t0 + 100_000_000)       # 0.1s
        tt.mark_stage("af2_design_total_s", end_mono_ns=t0 + 34_100_000_000)  # 34.0s
        tt.mark_stage("traj_relax_s", end_mono_ns=t0 + 40_100_000_000)      # 6.0s
        tt.mark_stage("traj_score_s", end_mono_ns=t0 + 42_100_000_000)      # 2.0s
        tt.mark_stage("mpnn_gen_s", end_mono_ns=t0 + 43_100_000_000)        # 1.0s
        tt.mark_stage("val_prep_complex_s", end_mono_ns=t0 + 44_100_000_000)  # 1.0s
        tt.mark_stage("mpnn_loop_total_s", end_mono_ns=t0 + 54_100_000_000)   # 10.0s
        tt.record_step_durations("s1", [10.0, 0.5, 0.5, 0.6, 0.7])
        tt.record_step_durations("s4", [2.0, 0.2, 0.25])
        tt.exit_gate = "FULL"
        tt.status = "completed"

        rec = tt.to_record(end_mono_ns=t0 + 54_500_000_000)  # +0.4s trailing cleanup
        self.assertAlmostEqual(rec["dur_total_s"], 54.5, places=5)
        self.assertAlmostEqual(rec["stages"]["traj_cleanup_s"], 0.4, places=5)
        self.assertLess(abs(rec["unaccounted_s"]), 1e-5)
        self.assertEqual(rec["step_stats"]["s1_iter0_s"], 10.0)
        self.assertAlmostEqual(rec["step_stats"]["s1_iter_median_s"], 0.55, places=5)
        self.assertEqual(rec["step_stats"]["s1_n_iters"], 5)
        self.assertEqual(rec["step_stats"]["s4_eval_count"], 3)
        self.assertEqual(len(rec["spans"]), 8)

    def test_sample_worker_memory_stdlib_safe(self):
        snap = telemetry_utils.sample_worker_memory()
        self.assertIsInstance(snap["mono_ns"], int)
        self.assertIsNotNone(snap["ru_maxrss_bytes"])
        self.assertGreater(snap["ru_maxrss_bytes"], 0)
        if sys.platform == "darwin":
            self.assertIsNotNone(snap["physical_footprint_bytes"])
            self.assertGreater(snap["physical_footprint_bytes"], 0)

    def test_device_sampler_metal_mocked_writes_jsonl(self):
        with tempfile.TemporaryDirectory() as tmp:
            fake_vm = {
                "page_size_bytes": 16384,
                "system_claimed_bytes": 60 * 1024**3,
                "compressor_bytes": 4 * 1024**3,
                "pageouts": 0,
                "swapouts": 0,
            }
            with mock.patch.object(telemetry_utils, "sample_macos_vm_stat", return_value=fake_vm):
                sampler = telemetry_utils.DeviceTelemetrySampler(
                    tmp,
                    invocation_id="inv_dev",
                    platform_mode="metal",
                    interval_seconds=0.5,
                    enabled=True,
                )
                sampler.start()
                time.sleep(0.15)
                sampler.stop()

            dev_files = list((Path(tmp) / "telemetry" / "inv_dev").glob("device-*.jsonl"))
            self.assertEqual(len(dev_files), 1)
            rows = [json.loads(line) for line in dev_files[0].read_text(encoding="utf-8").splitlines() if line.strip()]
            self.assertGreaterEqual(len(rows), 1)
            self.assertEqual(rows[0]["kind"], "device_sample")
            self.assertEqual(rows[0]["platform"], "metal")
            self.assertEqual(rows[0]["pageouts"], 0)

    def test_failed_stage_attributed_to_active_stage_not_cleanup(self):
        t0 = 1_000_000_000
        u0 = 1_700_000_000_000_000_000
        tt = telemetry_utils.TrajectoryTelemetry(
            attempt_index=1, claim_id="c_fail", start_mono_ns=t0, start_utc_ns=u0
        )
        tt.mark_stage("claim_sched_s", end_mono_ns=t0 + 100_000_000, next_stage="af2_design_total_s")
        # Simulate crash 8.0s into AF2 design, followed by 1.0s ledger cleanup.
        fail_ns = t0 + 8_100_000_000
        tt.mark_stage(tt._active_stage, end_mono_ns=fail_ns, next_stage="traj_cleanup_s")
        tt.status = "error"
        tt.exit_gate = "ERROR"
        rec = tt.to_record(end_mono_ns=fail_ns + 1_000_000_000, trailing_stage="traj_cleanup_s")
        self.assertEqual(rec["start_utc_ns"], u0)
        self.assertAlmostEqual(rec["stages"]["claim_sched_s"], 0.1, places=5)
        self.assertAlmostEqual(rec["stages"]["af2_design_total_s"], 8.0, places=5)
        self.assertAlmostEqual(rec["stages"]["traj_cleanup_s"], 1.0, places=5)
        self.assertLess(abs(rec["unaccounted_s"]), 1e-5)

    def test_cuda_device_sampler_stop_waits_after_kill_and_closes_stdout(self):
        class FakeStdout:
            def __init__(self):
                self.closed = False
            def __iter__(self):
                return iter([])
            def close(self):
                self.closed = True

        class StubbornProc:
            def __init__(self):
                self.stdout = FakeStdout()
                self.terminated = False
                self.killed = False
                self.wait_calls = 0
                self._alive = True
            def poll(self):
                return None if self._alive else -9
            def terminate(self):
                self.terminated = True
            def wait(self, timeout=None):
                self.wait_calls += 1
                if self.wait_calls == 1:
                    raise telemetry_utils.subprocess.TimeoutExpired("nvidia-smi", timeout or 1.0)
                self._alive = False
                return -9
            def kill(self):
                self.killed = True

        proc = StubbornProc()
        with tempfile.TemporaryDirectory() as tmp:
            sampler = telemetry_utils.DeviceTelemetrySampler(
                tmp, invocation_id="inv_race", platform_mode="cuda", enabled=True
            )
            sampler._proc = proc
            sampler.stop()
            self.assertTrue(proc.terminated)
            self.assertTrue(proc.killed)
            self.assertEqual(proc.wait_calls, 2)
            self.assertTrue(proc.stdout.closed)

    def test_recorder_open_failure_emits_warning(self):
        with tempfile.TemporaryDirectory() as tmp:
            blocker = Path(tmp) / "telemetry"
            blocker.write_text("not-a-dir", encoding="utf-8")
            with self.assertWarns(RuntimeWarning):
                rec = telemetry_utils.TelemetryRecorder(
                    tmp, invocation_id="inv_open_err", role="worker", worker_id=0, enabled=True
                )
            self.assertFalse(rec.enabled)
            self.assertIsNone(rec.file_path)


if __name__ == "__main__":
    unittest.main()
