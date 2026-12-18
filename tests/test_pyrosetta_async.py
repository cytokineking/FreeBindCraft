"""Unit tests for the persistent spawned CPU worker pool for async PyRosetta."""
from __future__ import annotations

import os
import sys
import tempfile
import textwrap
import time
import unittest
from unittest.mock import patch

from functions import pyrosetta_async, pyrosetta_utils, tmol_utils


def _write_mock_pyrosetta_worker(path: str) -> str:
    """Write a standalone JSON-line worker mirroring pyrosetta_worker.py (with OS stdout noise!)."""
    src = textwrap.dedent(
        """\
        import json, os, sys, time

        proto_fd = os.dup(1)
        os.dup2(2, 1)
        proto_out = os.fdopen(proto_fd, "w", encoding="utf-8", buffering=1)

        def send(obj):
            proto_out.write(json.dumps(obj) + "\\n")
            proto_out.flush()

        for raw in sys.stdin:
            line = raw.strip()
            if not line:
                continue
            req = json.loads(line)
            req_id = req.get("id")
            cmd = req.get("cmd")
            # Emit noisy C++/stdout chatter to verify fd 1 redirection protects JSON protocol
            sys.stdout.write("core.init: noisy rosetta banner\\n")
            sys.stdout.flush()
            if cmd == "shutdown":
                send({"id": req_id, "ok": True, "shutdown": True})
                sys.exit(0)
            if cmd in ("init", "ping"):
                send({"id": req_id, "ok": True, "pid": os.getpid(), "init_seconds": 0.01})
                continue
            src_pdb = req.get("pdb_file", "")
            dst_pdb = req.get("relaxed_pdb_path", "")
            if "CRASH" in src_pdb:
                send({"id": req_id, "ok": False, "error": "Simulated FastRelax failure"})
                continue
            if "SLEEP_LONG" in src_pdb:
                time.sleep(30.0)
            elif "SLOW" in src_pdb:
                time.sleep(0.35)
            else:
                time.sleep(0.08)
            if dst_pdb:
                os.makedirs(os.path.dirname(os.path.abspath(dst_pdb)), exist_ok=True)
                with open(dst_pdb, "w", encoding="utf-8") as fh:
                    fh.write(f"REMARK relaxed by pid={os.getpid()} from {os.path.basename(src_pdb)}\\nEND\\n")
            resp = {
                "id": req_id,
                "ok": True,
                "pid": os.getpid(),
                "relax_seconds": 0.08,
            }
            if cmd == "relax_and_score":
                resp["score_seconds"] = 0.02
                resp["interface_scores"] = {"interface_dG": -35.5, "interface_sc": 0.74}
                resp["interface_AA"] = {"A": 2}
                resp["interface_residues"] = "B1,B2"
            send(resp)
        """
    )
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(src)
    return path


class AsyncPyRosettaSizingTests(unittest.TestCase):
    def test_worker_count_auto_sizing_and_kill_switches(self):
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("BINDCRAFT_ASYNC_PYROSETTA", None)
            os.environ.pop("BINDCRAFT_PYROSETTA_WORKERS", None)
            # Unset defaults to 0 (opt-in synchronous unless default_to_auto=True)
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count(None, gpu_workers=1, cpu_count=16, avail_ram_gib=64.0),
                0,
            )
            # Explicit "auto": 16 CPUs, 64 GiB RAM, 1 GPU worker -> stock auto max (4)
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count("auto", gpu_workers=1, cpu_count=16, avail_ram_gib=64.0),
                4,
            )
            # 16 CPUs, 64 GiB RAM, 4 GPU workers -> multi-driver stock cap = poses_per_candidate (2)
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count("auto", gpu_workers=4, cpu_count=16, avail_ram_gib=64.0),
                2,
            )
            # Wide auto mode on big server (64-256 vCPU / 256-1511 GiB) -> full wave 40 workers (20 x 2)
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count(
                    "auto", gpu_workers=1, cpu_count=256, avail_ram_gib=1511.0, wide_mode=True,
                ),
                40,
            )
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count(
                    "auto", gpu_workers=1, cpu_count=23, avail_ram_gib=74.6, wide_mode=True,
                ),
                21,
            )
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count(
                    None, gpu_workers=1, cpu_count=64, avail_ram_gib=256.0, wide_mode=True, default_to_auto=True,
                ),
                40,
            )
            # Exhausted CPU (<=2 vCPUs) -> 0 (synchronous)
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count("auto", gpu_workers=1, cpu_count=2, avail_ram_gib=64.0, wide_mode=True),
                0,
            )
            # Tight RAM (6 GiB) -> 50% = 3 GiB / 1.5 GiB = 2 workers; ultra-tight (2 GiB) -> 0 workers
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count("auto", gpu_workers=1, cpu_count=32, avail_ram_gib=6.0),
                2,
            )
            self.assertEqual(
                pyrosetta_async.resolve_pyrosetta_worker_count("auto", gpu_workers=1, cpu_count=32, avail_ram_gib=2.0),
                0,
            )
            # Explicit override up to HARD_MAX_WORKERS (64) & 0 disable
            self.assertEqual(pyrosetta_async.resolve_pyrosetta_worker_count(8, gpu_workers=1), 8)
            self.assertEqual(pyrosetta_async.resolve_pyrosetta_worker_count(48, gpu_workers=1), 48)
            self.assertEqual(pyrosetta_async.resolve_pyrosetta_worker_count(99, gpu_workers=1), 64)
            self.assertEqual(pyrosetta_async.resolve_pyrosetta_worker_count(0, gpu_workers=1), 0)
            self.assertEqual(pyrosetta_async.resolve_pyrosetta_worker_count("0", gpu_workers=1), 0)

        with patch.dict(os.environ, {"BINDCRAFT_ASYNC_PYROSETTA": "0"}):
            self.assertEqual(pyrosetta_async.resolve_pyrosetta_worker_count(4), 0)

    def test_real_cli_parsing_numeric_pyrosetta_workers_and_gpu_memory_cap(self):
        import subprocess

        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        script = os.path.join(root, "bindcraft.py")
        missing = os.path.join(root, "__definitely_missing_settings_probe__.json")

        for extra_args in (
            ["--pyrosetta-workers", "0"],
            ["--pyrosetta-workers", "8"],
            ["--gpu-memory-cap", "auto", "--pyrosetta-workers", "2"],
            ["--early-exit", "safe"],
        ):
            proc = subprocess.run(
                [sys.executable, script, "--settings", missing, *extra_args],
                capture_output=True,
                text=True,
                timeout=15,
            )
            self.assertNotIn("NameError", proc.stderr, f"Unexpected NameError for {extra_args}: {proc.stderr}")
            self.assertIn("FileNotFoundError", proc.stderr, f"Expected parse success -> missing settings for {extra_args}: {proc.stderr}")

        # Out-of-range --gpu-memory-cap alone must still be rejected by argparse
        bad_cap = subprocess.run(
            [sys.executable, script, "--settings", missing, "--gpu-memory-cap", "1.5"],
            capture_output=True,
            text=True,
            timeout=15,
        )
        self.assertEqual(bad_cap.returncode, 2)
        self.assertIn("--gpu-memory-cap", bad_cap.stderr)

    def test_queue_depth_calculation(self):
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("BINDCRAFT_ASYNC_PYROSETTA_QUEUE_DEPTH", None)
            self.assertEqual(pyrosetta_async.resolve_async_pyrosetta_queue_depth(4, poses_per_candidate=2), 3)
            self.assertEqual(pyrosetta_async.resolve_async_pyrosetta_queue_depth(8, poses_per_candidate=2), 5)
            self.assertEqual(pyrosetta_async.resolve_async_pyrosetta_queue_depth(1, poses_per_candidate=2), 2)


class AsyncPyRosettaPoolSubprocessTests(unittest.TestCase):
    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        self.worker_script = _write_mock_pyrosetta_worker(os.path.join(self.td.name, "mock_pyro_worker.py"))

    def tearDown(self):
        pyrosetta_async.shutdown_pyrosetta_pool(graceful=False)
        self.td.cleanup()

    def _touch(self, name: str) -> str:
        p = os.path.join(self.td.name, name)
        with open(p, "w", encoding="utf-8") as fh:
            fh.write("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 80.00           C\nEND\n")
        return p

    def test_parallel_multi_pose_execution_and_pr_relax_batch_interception(self):
        pool = pyrosetta_async.AsyncPyRosettaPool(
            4,
            init_flags="-mute all",
            python_exe=sys.executable,
            worker_script=self.worker_script,
        )
        try:
            # Submit 2 candidates x 2 SLOW poses (0.35s each -> 1.40s serial, ~0.45s on 4 workers!)
            pairs_c1 = [
                (self._touch("SLOW_c1_m1.pdb"), os.path.join(self.td.name, "rel", "c1_m1.pdb")),
                (self._touch("SLOW_c1_m2.pdb"), os.path.join(self.td.name, "rel", "c1_m2.pdb")),
            ]
            pairs_c2 = [
                (self._touch("SLOW_c2_m1.pdb"), os.path.join(self.td.name, "rel", "c2_m1.pdb")),
                (self._touch("SLOW_c2_m2.pdb"), os.path.join(self.td.name, "rel", "c2_m2.pdb")),
            ]

            t0 = time.monotonic()
            scope1 = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
            with patch.object(pyrosetta_utils, "PYROSETTA_AVAILABLE", True):
                with scope1:
                    pyrosetta_utils.pr_relax_batch(pairs_c1, use_pyrosetta=True, backend="pyrosetta")

            scope2 = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
            with patch.object(pyrosetta_utils, "PYROSETTA_AVAILABLE", True):
                with scope2:
                    pyrosetta_utils.pr_relax_batch(pairs_c2, use_pyrosetta=True, backend="pyrosetta")

            res1 = scope1.job.result()
            res2 = scope2.job.result()
            elapsed = time.monotonic() - t0

            # 4 x 0.35s poses ran in parallel across 4 workers (< 1.1s even including Python spawn)
            self.assertLess(elapsed, 1.15, f"Expected parallel speedup across 4 workers, took {elapsed:.2f}s")
            self.assertEqual(len(pool.active_pids()), 4)
            for _src, dst in pairs_c1 + pairs_c2:
                self.assertTrue(os.path.isfile(dst))
            self.assertEqual(res1["score_results"][os.path.abspath(pairs_c1[0][1])][0]["interface_dG"], -35.5)
            self.assertEqual(res2["score_results"][os.path.abspath(pairs_c2[1][1])][2], "B1,B2")
            self.assertGreater(scope1.job.relax_seconds, 0.0)
            self.assertGreater(scope1.job.score_seconds, 0.0)
        finally:
            pool.shutdown(graceful=True)

    def test_fifo_drain_queue_order_and_error_isolation(self):
        pool = pyrosetta_async.AsyncPyRosettaPool(
            2,
            python_exe=sys.executable,
            worker_script=self.worker_script,
        )
        try:
            q = tmol_utils.AsyncTmolDrainQueue(max_depth=3)
            committed = []

            # Candidate 1 is SLOW (0.35s); Candidate 2 is FAST (0.08s) -> FIFO must commit C1 then C2!
            sc1 = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
            j1 = sc1.submit_relax([(self._touch("SLOW_fifo1.pdb"), os.path.join(self.td.name, "rel", "f1.pdb"))])
            q.defer(j1, sc1, lambda: (j1.result(), committed.append("C1"), {"accepted_delta": 1})[-1])

            sc2 = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
            j2 = sc2.submit_relax([(self._touch("FAST_fifo2.pdb"), os.path.join(self.td.name, "rel", "f2.pdb"))])
            q.defer(j2, sc2, lambda: (j2.result(), committed.append("C2"), {"accepted_delta": 1})[-1])

            agg = q.drain()
            self.assertEqual(committed, ["C1", "C2"])
            self.assertEqual(agg["accepted_delta"], 2)

            # Worker error propagates cleanly and aborts subsequent queued entries
            aborted = []
            sc_bad = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
            j_bad = sc_bad.submit_relax([(self._touch("CRASH_c3.pdb"), os.path.join(self.td.name, "rel", "f3.pdb"))])
            q.defer(j_bad, sc_bad, lambda: j_bad.result(), abort_fn=lambda: aborted.append("C3"))

            sc_next = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
            j_next = sc_next.submit_relax([(self._touch("SLOW_c4.pdb"), os.path.join(self.td.name, "rel", "f4.pdb"))])
            q.defer(j_next, sc_next, lambda: j_next.result(), abort_fn=lambda: aborted.append("C4"))

            with self.assertRaises(RuntimeError) as ctx:
                q.drain()
            self.assertIn("Simulated FastRelax failure", str(ctx.exception))
            self.assertEqual(aborted, ["C3", "C4"])
        finally:
            pool.shutdown(graceful=True)

    def test_abort_kills_inflight_workers_without_spawning_replacements(self):
        pool = pyrosetta_async.AsyncPyRosettaPool(
            1,
            python_exe=sys.executable,
            worker_script=self.worker_script,
        )
        try:
            q = tmol_utils.AsyncTmolDrainQueue(max_depth=2)
            sc1 = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
            j1 = sc1.submit_relax([(self._touch("SLEEP_LONG_1.pdb"), os.path.join(self.td.name, "rel", "s1.pdb"))])
            q.defer(j1, sc1, lambda: j1.result())

            # Wait briefly until worker 0 has spawned and is running SLEEP_LONG_1
            deadline = time.monotonic() + 3.0
            while not pool.active_pids() and time.monotonic() < deadline:
                time.sleep(0.05)
            initial_pids = pool.active_pids()
            self.assertEqual(len(initial_pids), 1)

            # Queue a second job while worker 0 is busy
            sc2 = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
            j2 = sc2.submit_relax([(self._touch("FAST_queued_2.pdb"), os.path.join(self.td.name, "rel", "s2.pdb"))])
            q.defer(j2, sc2, lambda: j2.result())

            # Pre-signal + abort must terminate worker 0 cleanly and NEVER spawn a fresh worker for j2!
            t0 = time.monotonic()
            q.abort()
            self.assertLess(time.monotonic() - t0, 3.0)
            time.sleep(0.15)
            self.assertEqual(pool.active_pids(), [], "Queued job must not spawn a replacement worker after abort")
            self.assertFalse(os.path.exists(os.path.join(self.td.name, "rel", "s2.pdb")))
        finally:
            pool.shutdown(graceful=False)

    def test_sigint_during_blocking_drain_spawns_zero_replacement_workers(self):
        import signal
        import subprocess
        import threading

        spawned_pids = []
        real_popen = subprocess.Popen

        def _tracking_popen(*args, **kwargs):
            proc = real_popen(*args, **kwargs)
            spawned_pids.append(proc.pid)
            return proc

        pool = pyrosetta_async.AsyncPyRosettaPool(
            1,
            python_exe=sys.executable,
            worker_script=self.worker_script,
        )
        try:
            with patch.object(pyrosetta_async.subprocess, "Popen", side_effect=_tracking_popen):
                q = tmol_utils.AsyncTmolDrainQueue(max_depth=2)
                sc1 = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
                j1 = sc1.submit_relax([(self._touch("SLEEP_LONG_sig1.pdb"), os.path.join(self.td.name, "rel", "sig1.pdb"))])
                q.defer(j1, sc1, lambda: j1.result())

                deadline = time.monotonic() + 3.0
                while not spawned_pids and time.monotonic() < deadline:
                    time.sleep(0.05)
                self.assertEqual(len(spawned_pids), 1)

                sc2 = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
                j2 = sc2.submit_relax([(self._touch("SLEEP_LONG_sig2.pdb"), os.path.join(self.td.name, "rel", "sig2.pdb"))])
                q.defer(j2, sc2, lambda: j2.result())

                def _fire_sigint():
                    time.sleep(0.25)
                    os.kill(os.getpid(), signal.SIGINT)

                t = threading.Thread(target=_fire_sigint, daemon=True)
                t.start()
                with self.assertRaises(KeyboardInterrupt):
                    q.drain()
                t.join(timeout=2.0)
                time.sleep(0.25)
                self.assertEqual(
                    len(spawned_pids),
                    1,
                    f"SIGINT during drain must not spawn replacement workers; spawned PIDs={spawned_pids}",
                )
                self.assertEqual(pool.active_pids(), [])
        finally:
            pool.shutdown(graceful=False)

    def test_partial_submit_failure_aborts_first_pose_cleanly(self):
        pool = pyrosetta_async.AsyncPyRosettaPool(
            2,
            python_exe=sys.executable,
            worker_script=self.worker_script,
        )
        try:
            real_submit = pool.submit_pose
            call_count = [0]

            def _fail_on_second(*args, **kwargs):
                call_count[0] += 1
                if call_count[0] == 2:
                    raise RuntimeError("Simulated submission error on pose 2")
                return real_submit(*args, **kwargs)

            sc = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
            out1 = os.path.join(self.td.name, "rel", "partial1.pdb")
            out2 = os.path.join(self.td.name, "rel", "partial2.pdb")
            with patch.object(pool, "submit_pose", side_effect=_fail_on_second):
                with self.assertRaises(RuntimeError):
                    sc.submit_relax([(self._touch("SLOW_part1.pdb"), out1), (self._touch("SLOW_part2.pdb"), out2)])
            self.assertIsNone(sc.job)
            time.sleep(0.5)
            self.assertFalse(os.path.exists(out1), "First pose must be aborted on partial submit failure")
        finally:
            pool.shutdown(graceful=False)

    def test_failed_sibling_aborts_slow_pose_promptly(self):
        pool = pyrosetta_async.AsyncPyRosettaPool(
            2,
            python_exe=sys.executable,
            worker_script=self.worker_script,
        )
        try:
            sc = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
            t0 = time.monotonic()
            job = sc.submit_relax([
                (self._touch("SLEEP_LONG_sib1.pdb"), os.path.join(self.td.name, "rel", "sib1.pdb")),
                (self._touch("CRASH_sib2.pdb"), os.path.join(self.td.name, "rel", "sib2.pdb")),
            ])
            with self.assertRaises(RuntimeError) as ctx:
                job.result()
            self.assertIn("Simulated FastRelax failure", str(ctx.exception))
            self.assertLess(time.monotonic() - t0, 4.0, "Slow sibling must be aborted promptly when pose 2 fails")
        finally:
            pool.shutdown(graceful=False)

    def test_standalone_sigterm_handler_registered_outside_telemetry_block(self):
        import ast

        repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        with open(os.path.join(repo_root, "bindcraft.py"), "r", encoding="utf-8") as fh:
            tree = ast.parse(fh.read())

        top_level_sigterm = False
        nested_inside_telemetry = False
        for node in tree.body:
            if isinstance(node, ast.If):
                src_seg = ast.dump(node)
                if "_handle_standalone_sigterm" in src_seg:
                    if "telemetry_enabled" in ast.dump(node.test):
                        nested_inside_telemetry = True
                    else:
                        top_level_sigterm = True
        self.assertTrue(top_level_sigterm, "SIGTERM handler must be registered at top level outside telemetry block")
        self.assertFalse(nested_inside_telemetry, "SIGTERM handler must NOT be gated on telemetry_enabled()")

    def test_pyrosetta_worker_standalone_scoring_cache_parses_without_functions_package(self):
        """Regression: spawned pyrosetta_worker loads scoring_cache.py via spec_from_file_location
        (__package__ == ''), so get_parsed_pdb and _hotspot_residues_standalone must work without
        relative imports or importing functions/__init__.py."""
        import json
        import subprocess

        repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        pdb_path = os.path.join(self.td.name, "mini_complex.pdb")
        with open(pdb_path, "w", encoding="utf-8") as fh:
            fh.write(
                "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 50.00           C\n"
                "TER       2\n"
                "ATOM      3  CA  GLY B   1       3.000   0.000   0.000  1.00 50.00           C\n"
                "TER       4\n"
                "END\n"
            )
        worker_py = os.path.join(repo_root, "functions", "pyrosetta_worker.py")
        probe = (
            "import importlib.util, json, sys\n"
            f"spec = importlib.util.spec_from_file_location('_pw_test', {worker_py!r})\n"
            "pw = importlib.util.module_from_spec(spec)\n"
            "spec.loader.exec_module(pw)\n"
            "sc = pw._load_scoring_cache()\n"
            "assert sc is not None and not sc.__package__\n"
            f"parsed = sc.get_parsed_pdb({pdb_path!r})\n"
            f"hs = pw._hotspot_residues_standalone({pdb_path!r}, binder_chain='B', scoring_cache_mod=sc)\n"
            "assert 'functions' not in sys.modules\n"
            "print(json.dumps({'chains': list(parsed.chain_order), 'hotspots': hs}))\n"
        )
        proc = subprocess.run(
            [sys.executable, "-c", probe],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, f"stderr:\n{proc.stderr}\nstdout:\n{proc.stdout}")
        data = json.loads(proc.stdout.strip())
        self.assertEqual(data["chains"], ["A", "B"])
        self.assertEqual(data["hotspots"], {"1": "G"})


if __name__ == "__main__":
    unittest.main()
