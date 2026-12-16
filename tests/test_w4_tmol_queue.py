"""Unit and integration tests for Wave 4 Lane 4B: Deep FIFO tmol queue & PoseStack coalescing."""
from __future__ import annotations

import ast
import concurrent.futures
import contextlib
import copy
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import MagicMock, patch
import warnings

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from functions import campaign_state, generic_utils, telemetry_utils, tmol_utils

EXAMPLE_UBQ = ROOT / "example/ubiquitin_1ubq.pdb"


class AsyncTmolDrainQueueTests(unittest.TestCase):
    def test_queue_depth_config_and_validation(self):
        clean_env = {
            k: v for k, v in os.environ.items()
            if k != "FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH"
        }
        with patch.dict(os.environ, clean_env, clear=True):
            self.assertEqual(
                tmol_utils.resolve_async_tmol_queue_depth(),
                tmol_utils.DEFAULT_ASYNC_TMOL_QUEUE_DEPTH,
            )
            q_def = tmol_utils.AsyncTmolDrainQueue()
            self.assertEqual(q_def.max_depth, tmol_utils.DEFAULT_ASYNC_TMOL_QUEUE_DEPTH)

        with patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH": "6"}, clear=False):
            self.assertEqual(tmol_utils.resolve_async_tmol_queue_depth(), 6)
            self.assertEqual(tmol_utils.AsyncTmolDrainQueue().max_depth, 6)

        with patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH": "999"}, clear=False):
            self.assertEqual(
                tmol_utils.resolve_async_tmol_queue_depth(),
                tmol_utils.MAX_ASYNC_TMOL_QUEUE_DEPTH,
            )

        for bad in ("0", "-3", "nope"):
            with self.subTest(bad=bad), patch.dict(
                os.environ, {"FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH": bad}, clear=False
            ):
                with self.assertRaises(ValueError):
                    tmol_utils.resolve_async_tmol_queue_depth()

        # Backward-compatible AsyncTmolDrainSlot defaults strictly to depth=1
        slot = tmol_utils.AsyncTmolDrainSlot()
        self.assertEqual(slot.max_depth, 1)
        slot.defer(SimpleNamespace(done=False), None, lambda: {"accepted_delta": 0})
        self.assertTrue(slot.is_full)
        with self.assertRaises(RuntimeError):
            slot.defer(SimpleNamespace(done=False), None, lambda: {"accepted_delta": 0})

    def test_fifo_ordering_contiguous_ready_drain_and_tail_traj_finalizer(self):
        q = tmol_utils.AsyncTmolDrainQueue(max_depth=4)
        log = []
        j1 = SimpleNamespace(done=False)
        j2 = SimpleNamespace(done=True)   # Ready OUT OF ORDER behind j1!
        j3 = SimpleNamespace(done=False)

        q.defer(j1, None, lambda: (log.append("fin1"), {"accepted_delta": 1})[1])
        q.append_deferred_reject(lambda: log.append("rej1b"))
        q.defer(j2, None, lambda: (log.append("fin2"), {"accepted_delta": 0})[1])
        q.append_deferred_reject(lambda: log.append("rej2b"))
        q.defer(j3, None, lambda: (log.append("fin3"), {"accepted_delta": 1})[1])
        q.attach_trajectory_finalizer(lambda: log.append("traj_fin"))

        self.assertEqual(q.pending_count, 3)
        self.assertFalse(q.is_full)
        self.assertTrue(q.has_trajectory_finalizer)
        # Head (j1) is NOT ready even though j2 is ready -> must NOT drain out of order!
        self.assertFalse(q.is_ready())
        self.assertEqual(q.drain_if_ready(), (False, None))
        self.assertEqual(log, [])

        # Once j1 finishes, drain_if_ready drains BOTH j1 and j2 contiguously, stops at j3!
        j1.done = True
        ok, res = q.drain_if_ready()
        self.assertTrue(ok)
        self.assertEqual(res, {"accepted_delta": 1})
        self.assertEqual(log, ["fin1", "rej1b", "fin2", "rej2b"])
        self.assertEqual(q.pending_count, 1)
        self.assertTrue(q.has_trajectory_finalizer)

        # Final drain commits j3 and runs tail trajectory finalizer
        j3.done = True
        res_tail = q.drain()
        self.assertEqual(res_tail, {"accepted_delta": 1, "trajectory_done": True})
        self.assertEqual(log, ["fin1", "rej1b", "fin2", "rej2b", "fin3", "traj_fin"])
        self.assertFalse(q.has_pending)

    def test_drain_one_and_exception_aborts_all_subsequent_entries(self):
        q = tmol_utils.AsyncTmolDrainQueue(max_depth=4)
        log = []
        s1, s2, s3 = MagicMock(), MagicMock(), MagicMock()
        j3 = SimpleNamespace(done=False, request_abort=lambda: log.append("j3_req_abort"))

        q.defer(
            SimpleNamespace(done=True), s1,
            lambda: (log.append("fin1"), {"accepted_delta": 1})[1],
            abort_fn=lambda: log.append("ab1"),
        )
        q.defer(
            SimpleNamespace(done=True), s2,
            lambda: (_ for _ in ()).throw(RuntimeError("boom-on-2")),
            abort_fn=lambda: log.append("ab2"),
        )
        q.append_deferred_reject(
            lambda: log.append("rej2_write"),
            abort_callback=lambda: log.append("rej2_rel"),
        )
        q.defer(
            j3, s3,
            lambda: (log.append("fin3"), {"accepted_delta": 1})[1],
            abort_fn=lambda: log.append("ab3"),
        )
        q.append_deferred_reject(
            lambda: log.append("rej3_write"),
            abort_callback=lambda: log.append("rej3_rel"),
        )
        q.attach_trajectory_finalizer(
            lambda: log.append("traj_fin"),
            traj_abort_fn=lambda: log.append("traj_abort"),
        )

        # drain_one commits only entry 1
        r1 = q.drain_one(run_traj_finalizer=False)
        self.assertEqual(r1, {"accepted_delta": 1})
        self.assertEqual(q.pending_count, 2)

        # Full drain fails on entry 2 -> pre-signals entry 3 FIRST, then aborts entry 2 + entry 3 + traj_abort!
        with self.assertRaisesRegex(RuntimeError, "boom-on-2"):
            q.drain()
        self.assertFalse(q.has_pending)
        self.assertEqual(
            log,
            ["fin1", "j3_req_abort", "rej2_rel", "ab2", "rej3_rel", "ab3", "traj_abort"],
        )
        s3.cleanup.assert_called_once_with(abort=True, timeout=2.0)

    def test_abort_pre_signals_all_jobs_before_cleanup(self):
        q = tmol_utils.AsyncTmolDrainQueue(max_depth=4)
        events = []

        class _FakeJob:
            done = False
            def __init__(self, idx):
                self.idx = idx
            def request_abort(self):
                events.append(f"pre_abort_{self.idx}")

        class _FakeScope:
            def __init__(self, idx):
                self.idx = idx
            def cleanup(self, *, abort=False, timeout=None):
                events.append(f"cleanup_{self.idx}")

        for idx in (1, 2, 3):
            q.defer(
                _FakeJob(idx),
                _FakeScope(idx),
                lambda: {"accepted_delta": 0},
                abort_fn=lambda i=idx: events.append(f"ab_fn_{i}"),
            )
        q.attach_trajectory_finalizer(
            lambda: events.append("traj_fin"),
            traj_abort_fn=lambda: events.append("traj_abort"),
        )
        q.abort(timeout=0.5)
        # All pre_abort signals fire BEFORE any scope cleanup so killed worker cannot respawn!
        self.assertEqual(events[:3], ["pre_abort_1", "pre_abort_2", "pre_abort_3"])
        self.assertIn("traj_abort", events)
        self.assertNotIn("traj_fin", events)
        self.assertFalse(q.has_pending)

    def test_queue_depth_strictly_coupled_to_effective_coalescing(self):
        """MUST-FIX #2: Effective depth clamps to 1 unless persistent native tmol coalescing fits >=2 candidates."""
        clean_env = {
            k: v
            for k, v in os.environ.items()
            if k not in (
                "FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH",
                "FREEBINDCRAFT_TMOL_COALESCE",
                "BINDCRAFT_TMOL_PERSISTENT",
                "BINDCRAFT_RELAX_BACKEND",
                "FREEBINDCRAFT_RELAX_BACKEND",
                "FREEBINDCRAFT_TMOL_RELAX_BATCH_SIZE",
            )
        }
        with patch.dict(os.environ, clean_env, clear=True), \
             patch.object(tmol_utils, "_is_apple_silicon", return_value=False):
            # Eligible 96 GiB (max_poses=8) & 48 GiB (max_poses=4) with 2-pose candidates -> depth 8
            self.assertEqual(
                tmol_utils.resolve_async_tmol_queue_depth(
                    relax_backend="backend", poses_per_candidate=2, cuda_vram_gib=96.0
                ),
                8,
            )
            self.assertEqual(
                tmol_utils.resolve_async_tmol_queue_depth(
                    relax_backend="backend", poses_per_candidate=2, cuda_vram_gib=48.0
                ),
                8,
            )

            # 1) FREEBINDCRAFT_TMOL_COALESCE=0 clamps strictly to 1
            with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_COALESCE": "0"}):
                self.assertEqual(
                    tmol_utils.resolve_async_tmol_queue_depth(
                        relax_backend="backend", poses_per_candidate=2, cuda_vram_gib=96.0
                    ),
                    1,
                )

            # 2) Persistent worker disabled (env or arg) clamps strictly to 1
            with patch.dict(os.environ, {"BINDCRAFT_TMOL_PERSISTENT": "0"}):
                self.assertEqual(
                    tmol_utils.resolve_async_tmol_queue_depth(
                        relax_backend="backend", poses_per_candidate=2, cuda_vram_gib=96.0
                    ),
                    1,
                )
            self.assertEqual(
                tmol_utils.resolve_async_tmol_queue_depth(
                    relax_backend="backend", poses_per_candidate=2, persistent=False, cuda_vram_gib=96.0
                ),
                1,
            )

            # 3) Custom relax_backend (omm-cuda via arg or env) clamps strictly to 1
            self.assertEqual(
                tmol_utils.resolve_async_tmol_queue_depth(
                    relax_backend="omm-cuda", poses_per_candidate=2, cuda_vram_gib=96.0
                ),
                1,
            )
            with patch.dict(os.environ, {"BINDCRAFT_RELAX_BACKEND": "omm-cuda"}):
                self.assertEqual(
                    tmol_utils.resolve_async_tmol_queue_depth(
                        poses_per_candidate=2, cuda_vram_gib=96.0
                    ),
                    1,
                )

            # 4) 2 * poses_per_candidate exceeding effective batch limit clamps strictly to 1
            #    96 GiB limit=8 -> 5 poses (2*5=10 > 8) -> 1
            self.assertEqual(
                tmol_utils.resolve_async_tmol_queue_depth(
                    relax_backend="backend", poses_per_candidate=5, cuda_vram_gib=96.0
                ),
                1,
            )
            #    48 GiB limit=4 -> 3 poses (2*3=6 > 4) -> 1
            self.assertEqual(
                tmol_utils.resolve_async_tmol_queue_depth(
                    relax_backend="backend", poses_per_candidate=3, cuda_vram_gib=48.0
                ),
                1,
            )
            #    Explicit batch limit=2 -> 2 poses (2*2=4 > 2) -> 1
            with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_RELAX_BATCH_SIZE": "2"}):
                self.assertEqual(
                    tmol_utils.resolve_async_tmol_queue_depth(
                        relax_backend="backend", poses_per_candidate=2, cuda_vram_gib=96.0
                    ),
                    1,
                )
            #    Single-pose candidates (singular RPC does not coalesce) -> 1
            self.assertEqual(
                tmol_utils.resolve_async_tmol_queue_depth(
                    relax_backend="backend", poses_per_candidate=1, cuda_vram_gib=96.0
                ),
                1,
            )


class PersistentWorkerCoalescingTests(unittest.TestCase):
    @staticmethod
    def _make_rsb_payload(tag: str, *, n: int = 2, binder_chain: str = "B", seed: int = 0, max_batch_size: int | None = None):
        p = {
            "cmd": "relax_and_score_batch",
            "inputs": [f"/tmp/{tag}_in_{i}.pdb" for i in range(n)],
            "outputs": [f"/tmp/{tag}_out_{i}.pdb" for i in range(n)],
            "num_repeats": 1,
            "constrain_coords": True,
            "constraint_weight": 1.0,
            "binder_chain": binder_chain,
            "target_chain": "A",
            "pack_separated": True,
            "hbond_cutoff": -0.1,
            "seed": seed,
            "align_to_input": True,
            "round_pdb_coords": True,
            "device": "cuda",
            "score_max_batch_size": 8,
            "verbose": False,
        }
        if max_batch_size is not None:
            p["max_batch_size"] = max_batch_size
        return p

    @staticmethod
    def _fake_rsb_response(payload):
        ins = payload["inputs"]
        n = len(ins)
        return {
            "ok": True,
            "result": {
                "device": "cuda",
                "mps_offload": False,
                "aligned_to_input": True,
                "n_poses": n,
                "relax": {
                    "device": "cuda",
                    "mps_offload": False,
                    "minimizer_type": "kinematic",
                    "num_repeats": 1,
                    "n_poses": n,
                    "initial_energies": [float(i + 1) for i in range(n)],
                    "final_energies": [float(-(i + 10)) for i in range(n)],
                    "relax_seconds": 4.0,
                    "aligned_to_input": True,
                },
                "score": {
                    "device": "cuda",
                    "mps_offload": False,
                    "n_poses": n,
                    "results": [
                        {
                            "device": "cuda",
                            "binder_score": -100.0 - i,
                            "interface_dG": -30.0 - i,
                            "interface_interface_hbonds": i + 1,
                            "interface_delta_unsat_hbonds": 1,
                            "tag_in": inp,
                        }
                        for i, inp in enumerate(ins)
                    ],
                    "score_seconds": 1.0,
                },
                "relax_seconds": 4.0,
                "score_seconds": 1.0,
                "total_seconds": 5.0,
            },
        }

    def test_idle_dispatch_immediate_and_queued_waiters_coalesce_with_exact_split(self):
        worker = tmol_utils._PersistentTmolWorker(sys.executable)
        sent_batches = []
        first_started = threading.Event()
        release_first = threading.Event()

        def fake_send_once(payload, timeout):
            sent_batches.append((payload["cmd"], list(payload["inputs"]), list(payload["outputs"])))
            if len(sent_batches) == 1:
                first_started.set()
                release_first.wait(timeout=5.0)
            return self._fake_rsb_response(payload)

        with patch.object(worker, "_send_once", side_effect=fake_send_once), \
             patch.object(tmol_utils, "_is_apple_silicon", return_value=False), \
             patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=96.0), \
             patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_COALESCE": "1"}, clear=False):
            with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
                f1 = pool.submit(worker.request, self._make_rsb_payload("c1"))
                self.assertTrue(first_started.wait(timeout=2.0))
                # While c1 is active, queue c2, c3, c4 (6 poses total <= max_poses=8)
                f2 = pool.submit(worker.request, self._make_rsb_payload("c2"))
                f3 = pool.submit(worker.request, self._make_rsb_payload("c3"))
                f4 = pool.submit(worker.request, self._make_rsb_payload("c4"))
                # Wait until all 3 followers are queued behind c1
                deadline = time.monotonic() + 2.0
                while time.monotonic() < deadline:
                    with worker._queue_cond:
                        if len(worker._pending_requests) == 3:
                            break
                    time.sleep(0.005)
                self.assertEqual(len(worker._pending_requests), 3)
                release_first.set()

                r1 = f1.result(timeout=5.0)
                r2 = f2.result(timeout=5.0)
                r3 = f3.result(timeout=5.0)
                r4 = f4.result(timeout=5.0)

        # Exactly TWO RPCs total: [c1 (2 poses)] immediately, then [c2+c3+c4 (6 poses)] coalesced!
        self.assertEqual(len(sent_batches), 2)
        self.assertEqual(len(sent_batches[0][1]), 2)
        self.assertEqual(len(sent_batches[1][1]), 6)
        self.assertEqual(worker._coalesced_batches, 1)
        self.assertEqual(worker._coalesced_requests, 3)

        # Verify exact per-job slice ownership and prorated timings (sum == exact batch GPU time)
        for tag, res in (("c1", r1), ("c2", r2), ("c3", r3), ("c4", r4)):
            self.assertEqual(res["n_poses"], 2)
            self.assertEqual(res["relax"]["n_poses"], 2)
            self.assertEqual(len(res["relax"]["initial_energies"]), 2)
            self.assertEqual(len(res["score"]["results"]), 2)
            self.assertEqual(
                [item["tag_in"] for item in res["score"]["results"]],
                [f"/tmp/{tag}_in_0.pdb", f"/tmp/{tag}_in_1.pdb"],
            )
        self.assertAlmostEqual(
            r2["relax_seconds"] + r3["relax_seconds"] + r4["relax_seconds"], 4.0, places=5
        )
        self.assertAlmostEqual(
            r2["score_seconds"] + r3["score_seconds"] + r4["score_seconds"], 1.0, places=5
        )

    def test_coalescing_respects_max_poses_incompatibility_and_disable_toggle(self):
        worker = tmol_utils._PersistentTmolWorker(sys.executable)
        sent_sizes = []
        first_started = threading.Event()
        release_first = threading.Event()

        def fake_send_once(payload, timeout):
            sent_sizes.append((len(payload["inputs"]), payload.get("binder_chain")))
            if len(sent_sizes) == 1:
                first_started.set()
                release_first.wait(timeout=5.0)
            return self._fake_rsb_response(payload)

        # 1) 48 GiB GPU -> max_poses=4; 3 waiting 2-pose jobs (2 compat + 1 diff chain) split as [4], [2]
        with patch.object(worker, "_send_once", side_effect=fake_send_once), \
             patch.object(tmol_utils, "_is_apple_silicon", return_value=False), \
             patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=48.0), \
             patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_COALESCE": "1"}, clear=False):
            with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
                f1 = pool.submit(worker.request, self._make_rsb_payload("a1"))
                self.assertTrue(first_started.wait(timeout=2.0))
                f2 = pool.submit(worker.request, self._make_rsb_payload("a2"))
                f3 = pool.submit(worker.request, self._make_rsb_payload("a3"))
                f4 = pool.submit(worker.request, self._make_rsb_payload("a4"))
                f5 = pool.submit(worker.request, self._make_rsb_payload("a5", binder_chain="C"))
                deadline = time.monotonic() + 2.0
                while time.monotonic() < deadline:
                    with worker._queue_cond:
                        if len(worker._pending_requests) == 4:
                            break
                    time.sleep(0.005)
                release_first.set()
                for fut in (f1, f2, f3, f4, f5):
                    self.assertEqual(fut.result(timeout=5.0)["n_poses"], 2)

        # a1(2) -> [a2+a3](4, capped by 48 GiB max_poses=4) -> a4(2, incompatible with a5's chain="C") -> a5(2)
        self.assertEqual(sent_sizes, [(2, "B"), (4, "B"), (2, "B"), (2, "C")])

        # 2) FREEBINDCRAFT_TMOL_COALESCE=0 forces strictly solo RPCs
        sent_sizes.clear()
        first_started.clear()
        release_first.clear()
        with patch.object(worker, "_send_once", side_effect=fake_send_once), \
             patch.object(tmol_utils, "_is_apple_silicon", return_value=False), \
             patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=96.0), \
             patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_COALESCE": "0"}, clear=False):
            with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
                f1 = pool.submit(worker.request, self._make_rsb_payload("d1"))
                self.assertTrue(first_started.wait(timeout=2.0))
                f2 = pool.submit(worker.request, self._make_rsb_payload("d2"))
                f3 = pool.submit(worker.request, self._make_rsb_payload("d3"))
                deadline = time.monotonic() + 2.0
                while time.monotonic() < deadline:
                    with worker._queue_cond:
                        if len(worker._pending_requests) == 2:
                            break
                    time.sleep(0.005)
                release_first.set()
                for fut in (f1, f2, f3):
                    self.assertEqual(fut.result(timeout=5.0)["n_poses"], 2)
        self.assertEqual(sent_sizes, [(2, "B"), (2, "B"), (2, "B")])

    def test_coalesced_error_isolation_and_queued_plus_inflight_abort_isolation(self):
        # 1) Error isolation: corrupt PDB in c3 fails merged batch -> c2 succeeds solo, only c3 raises!
        worker = tmol_utils._PersistentTmolWorker(sys.executable)
        first_started = threading.Event()
        release_first = threading.Event()

        def fake_send_error(payload, timeout):
            ins = payload["inputs"]
            if "/tmp/ok1_in_0.pdb" in ins:
                first_started.set()
                release_first.wait(timeout=5.0)
                return self._fake_rsb_response(payload)
            if any("bad3" in p for p in ins):
                return {"ok": False, "error": "ValueError: corrupt bad3 pdb"}
            return self._fake_rsb_response(payload)

        with patch.object(worker, "_send_once", side_effect=fake_send_error), \
             patch.object(tmol_utils, "_is_apple_silicon", return_value=False), \
             patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=96.0), \
             patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_COALESCE": "1"}, clear=False):
            with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
                f1 = pool.submit(worker.request, self._make_rsb_payload("ok1"))
                self.assertTrue(first_started.wait(timeout=2.0))
                f2 = pool.submit(worker.request, self._make_rsb_payload("ok2"))
                f3 = pool.submit(worker.request, self._make_rsb_payload("bad3"))
                deadline = time.monotonic() + 2.0
                while time.monotonic() < deadline:
                    with worker._queue_cond:
                        if len(worker._pending_requests) == 2:
                            break
                    time.sleep(0.005)
                release_first.set()
                self.assertEqual(f1.result(timeout=5.0)["n_poses"], 2)
                self.assertEqual(f2.result(timeout=5.0)["n_poses"], 2)
                with self.assertRaisesRegex(RuntimeError, "corrupt bad3 pdb"):
                    f3.result(timeout=5.0)

        # 2) Queued abort isolation: aborting queued job never kills active job's subprocess
        worker2 = tmol_utils._PersistentTmolWorker(sys.executable)
        active_started = threading.Event()
        release_active = threading.Event()
        fake_proc = MagicMock()
        fake_proc.poll.return_value = None
        worker2._proc = fake_proc
        tok1, tok2 = object(), object()
        ab2 = threading.Event()

        def fake_send_active(payload, timeout):
            active_started.set()
            release_active.wait(timeout=5.0)
            return self._fake_rsb_response(payload)

        with patch.object(worker2, "_send_once", side_effect=fake_send_active):
            with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
                f1 = pool.submit(
                    worker2.request, self._make_rsb_payload("act1"), job_token=tok1
                )
                self.assertTrue(active_started.wait(timeout=2.0))
                f2 = pool.submit(
                    worker2.request,
                    self._make_rsb_payload("q2"),
                    job_token=tok2,
                    abort_event=ab2,
                )
                deadline = time.monotonic() + 2.0
                while time.monotonic() < deadline:
                    with worker2._queue_cond:
                        if len(worker2._pending_requests) == 1:
                            break
                    time.sleep(0.005)
                # Abort queued job 2
                ab2.set()
                worker2.terminate_now(expected_token=tok2)
                with self.assertRaises(tmol_utils._TmolWorkerAbortedError):
                    f2.result(timeout=2.0)
                fake_proc.terminate.assert_not_called()
                release_active.set()
                self.assertEqual(f1.result(timeout=2.0)["n_poses"], 2)

        # 3) In-flight coalesced abort isolation: aborting 1 member of coalesced [c2, c3] fails c3, recovers c2!
        worker3 = tmol_utils._PersistentTmolWorker(sys.executable)
        c1_started = threading.Event()
        release_c1 = threading.Event()
        coalesced_started = threading.Event()
        release_coalesced = threading.Event()
        tok_a, tok_b, tok_c = object(), object(), object()
        ab_c = threading.Event()
        orig_term3 = worker3.terminate_now

        def fake_term3(*, expected_token=None):
            orig_term3(expected_token=expected_token)
            if expected_token is tok_c:
                release_coalesced.set()

        def fake_send3(payload, timeout):
            ins = payload["inputs"]
            if len(ins) == 2 and "m1" in ins[0]:
                c1_started.set()
                release_c1.wait(timeout=5.0)
                return self._fake_rsb_response(payload)
            if len(ins) == 4:
                coalesced_started.set()
                release_coalesced.wait(timeout=5.0)
                raise EOFError("terminated-for-c3")
            return self._fake_rsb_response(payload)

        with patch.object(worker3, "_send_once", side_effect=fake_send3), \
             patch.object(worker3, "terminate_now", side_effect=fake_term3), \
             patch.object(tmol_utils, "_is_apple_silicon", return_value=False), \
             patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=96.0), \
             patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_COALESCE": "1"}, clear=False):
            with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
                fa = pool.submit(worker3.request, self._make_rsb_payload("m1"), job_token=tok_a)
                self.assertTrue(c1_started.wait(timeout=2.0))
                fb = pool.submit(worker3.request, self._make_rsb_payload("m2"), job_token=tok_b)
                fc = pool.submit(
                    worker3.request,
                    self._make_rsb_payload("m3"),
                    job_token=tok_c,
                    abort_event=ab_c,
                )
                deadline = time.monotonic() + 2.0
                while time.monotonic() < deadline:
                    with worker3._queue_cond:
                        if len(worker3._pending_requests) == 2:
                            break
                    time.sleep(0.005)
                release_c1.set()
                self.assertTrue(coalesced_started.wait(timeout=2.0))
                ab_c.set()
                worker3.terminate_now(expected_token=tok_c)
                with self.assertRaises(tmol_utils._TmolWorkerAbortedError):
                    fc.result(timeout=2.0)
                self.assertEqual(fa.result(timeout=2.0)["n_poses"], 2)
                self.assertEqual(fb.result(timeout=2.0)["n_poses"], 2)


class BindcraftDeepFifoQueueDriverTests(unittest.TestCase):
    _DRIVER_CODE = None
    _BASE_SCORES = {
        "binder_score": -120.0,
        "surface_hydrophobicity": 0.25,
        "interface_sc": 0.72,
        "interface_packstat": None,
        "interface_dG": -32.5,
        "interface_dSASA": 1100.0,
        "interface_dG_SASA_ratio": -2.95,
        "interface_fraction": 0.22,
        "interface_hydrophobicity": 0.45,
        "interface_nres": 16,
        "interface_interface_hbonds": 5,
        "interface_hbond_percentage": 31.25,
        "interface_delta_unsat_hbonds": 2,
        "interface_delta_unsat_hbonds_percentage": 12.5,
    }

    @classmethod
    def _driver_code(cls):
        if cls._DRIVER_CODE is None:
            source = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
            start = next(
                i for i, n in enumerate(source.body)
                if isinstance(n, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == "script_start_time" for t in n.targets)
            )
            end = next(
                i for i, n in enumerate(source.body)
                if isinstance(n, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == "elapsed_time" for t in n.targets)
            )
            cls._DRIVER_CODE = compile(
                ast.fix_missing_locations(ast.Module(body=source.body[start:end], type_ignores=[])),
                str(ROOT / "bindcraft.py"),
                "exec",
            )
        return cls._DRIVER_CODE

    def _run_driver(
        self,
        sub_dir: Path,
        *,
        cross_traj: bool = True,
        queue_depth: int = 8,
        max_attempts: int = 2,
        num_seqs: int = 5,
        max_mpnn_sequences: int = 5,
        number_of_final_designs: int = 20,
        design_sleep: float = 0.28,
        complex_sleep: float = 0.025,
        mono_sleep: float = 0.015,
        relax_sleep: float = 0.09,
        fail_af2_global: set[int] | None = None,
        reject_filter_mpnn_nums: set[int] | None = None,
        relax_raises_on_call: int | None = None,
        extra_env: dict[str, str] | None = None,
        relax_backend: str = "backend",
    ):
        paths = campaign_state.generate_directories(sub_dir)
        traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
        rec = {
            "mpnn": [],
            "rejected_log": [],
            "accepted": [],
            "events": [],
            "telemetry": [],
            "max_inflight_relax": 0,
            "traj1_unfinished_at_traj2_start": 0,
        }
        ev_lock = threading.Lock()
        worker_lock = threading.Lock()
        relax_call_num = {"n": 0}
        mpnn_global_idx = {"n": 0}
        inflight = {"n": 0}
        traj1_pending_tags = set()
        fail_af2 = set(fail_af2_global or ())
        reject_filter = set(reject_filter_mpnn_nums or ())

        def log_ev(name):
            with ev_lock:
                rec["events"].append(name)

        class FakeTraj:
            def __init__(self, traj_len: int):
                self._len = traj_len
                self.aux = {"log": {"terminate": "", "ipSAE": 0.72}}
                self._tmp = {"best": {"aux": {"log": {"plddt": 0.88, "ptm": 0.75, "i_ptm": 0.68, "pae": 0.12, "i_pae": 0.22, "ipSAE": 0.72}}}}

            def get_seq(self, get_best=True):
                return ["A" * self._len]

        class FakeShutil:
            def copy(self, src, dst):
                name = os.path.basename(src)
                if dst == paths["Accepted"]:
                    rec["accepted"].append(name)
                if os.path.exists(src):
                    (Path(dst) / name).write_text(Path(src).read_text(encoding="utf-8"), encoding="utf-8")

        seed_seq = iter([101, 202, 303, 404, 505])

        class FakeRandom:
            def randint(self, *a, **k):
                return [next(seed_seq)]
            def choice(self, values):
                return values[0]

        class FakeModel:
            def prep_inputs(self, **k):
                pass

        def fake_hallucination(dname, _pdb, _chains, _hs, length, *a, **k):
            with ev_lock:
                if "s202" in dname:
                    rec["traj1_unfinished_at_traj2_start"] = len(traj1_pending_tags)
                rec["events"].append(f"design_start:{dname}")
            if design_sleep > 0:
                time.sleep(design_sleep)
            (Path(paths["Trajectory"]) / f"{dname}.pdb").write_text("TRAJ\n", encoding="utf-8")
            log_ev(f"design_end:{dname}")
            return FakeTraj(int(length))

        def fake_tmol_relax_batch(pairs, **kwargs):
            tag = os.path.basename(pairs[0][1]).split("_model")[0]
            with ev_lock:
                inflight["n"] += 1
                rec["max_inflight_relax"] = max(rec["max_inflight_relax"], inflight["n"])
                if "s101" in tag:
                    traj1_pending_tags.add(tag)
            try:
                with worker_lock:
                    relax_call_num["n"] += 1
                    cid = relax_call_num["n"]
                    log_ev(f"relax_start:{tag}")
                    if relax_sleep > 0:
                        time.sleep(relax_sleep)
                    if relax_raises_on_call is not None and cid == relax_raises_on_call:
                        raise RuntimeError(f"simulated-tmol-crash-{cid}")
                    for _src, dst in pairs:
                        Path(dst).write_text("RELAXED\n", encoding="utf-8")
                    log_ev(f"relax_end:{tag}")
                    return {"device": "cpu", "n_poses": len(pairs), "relax_seconds": relax_sleep}
            finally:
                with ev_lock:
                    inflight["n"] -= 1
                    traj1_pending_tags.discard(tag)

        def fake_tmol_score_batch(pdb_files, **kwargs):
            out = []
            for p in pdb_files:
                m = 1 if "_model1" in os.path.basename(p) else 2
                s = dict(self._BASE_SCORES)
                s["interface_dG"] = -30.0 - m
                out.append((s, {"A": m}, f"B{m}"))
            return out

        def canonical_score(pdb_path, binder_chain="B", **k):
            return dict(self._BASE_SCORES), {"A": 1}, "B1"

        def fake_predict_complex(model, seq, mpnn_name, *a, **k):
            mpnn_global_idx["n"] += 1
            idx = mpnn_global_idx["n"]
            log_ev(f"complex_start:{mpnn_name}")
            if complex_sleep > 0:
                time.sleep(complex_sleep)
            if idx in fail_af2:
                return {1: {"pLDDT": 0.40}}, False, {"1_pLDDT": 1}
            pairs = []
            stats = {}
            for m in (1, 2):
                p_in = Path(paths["MPNN"]) / f"{mpnn_name}_model{m}.pdb"
                p_out = Path(paths["MPNN/Relaxed"]) / f"{mpnn_name}_model{m}.pdb"
                p_in.write_text(f"M{m}\n", encoding="utf-8")
                pairs.append((str(p_in), str(p_out)))
                stats[m] = {"pLDDT": 0.86 + 0.02 * m, "pTM": 0.72, "i_pTM": 0.68, "pAE": 0.16, "i_pAE": 0.20, "ipSAE": 0.71}
            tmol_utils.tmol_relax_batch_subprocess(pairs)
            return stats, True, {}

        def fake_predict_alone(model, seq, mpnn_name, *a, **k):
            if mono_sleep > 0:
                time.sleep(mono_sleep)
            for m in (1, 2):
                (Path(paths["MPNN/Binder"]) / f"{mpnn_name}_model{m}.pdb").write_text(f"B{m}\n", encoding="utf-8")
            return {1: {"pLDDT": 0.88, "pTM": 0.76, "pAE": 0.14}, 2: {"pLDDT": 0.89, "pTM": 0.77, "pAE": 0.13}}

        def _insert_data(csv_path, data_row, cols=None):
            if csv_path.endswith("mpnn.csv"):
                row = dict(zip(design_labels, data_row))
                rec["mpnn"].append(row)
                log_ev(f"csv_commit:{row['Design']}")
            elif csv_path.endswith("rejected.csv"):
                rec["rejected_log"].append(data_row[0])
                log_ev(f"rej_log:{data_row[0]}")

        def _check_filters(mpnn_data, labels, filters_arg):
            dname = mpnn_data[0]
            m_num = int(dname.split("_mpnn")[-1])
            if m_num in reject_filter:
                return ["Average_dG"]
            return True

        class _FakeTel:
            enabled = True
            def emit(self, kind, **fields):
                if kind == "trajectory":
                    rec["telemetry"].append(fields)

        advanced = dict(
            design_algorithm="4stage", enable_mpnn=True, num_seqs=num_seqs,
            force_reject_AA=False, omit_AAs="", optimise_beta=False, num_recycles_validation=3,
            af_params_dir="unused", predict_initial_guess=False, predict_bigbang=False,
            rm_template_seq_predict=False, rm_template_sc_predict=False,
            save_mpnn_fasta=False, remove_unrelaxed_complex=False, remove_binder_monomer=False,
            save_design_animations=False, remove_unrelaxed_trajectory=True,
            max_mpnn_sequences=max_mpnn_sequences, start_monitoring=100, enable_rejection_check=False,
        )
        target = dict(
            design_path=str(sub_dir), binder_name="UBQ", starting_pdb=str(EXAMPLE_UBQ),
            chains="A", target_hotspot_residues="A44", lengths=[70, 70],
            number_of_final_designs=number_of_final_designs,
        )
        env = dict(
            time=time, os=os, gc=SimpleNamespace(collect=lambda: 0), warnings=warnings,
            np=SimpleNamespace(random=FakeRandom(), arange=lambda a, b: list(range(a, b))),
            shutil=FakeShutil(), copy_dict=copy.deepcopy,
            args=SimpleNamespace(rank_by="i_pTM", max_attempts=max_attempts),
            TrajectoryDesignRuntime=lambda *a, **k: None,
            target_settings=target, advanced_settings=advanced, filters={}, design_paths=paths,
            mpnn_csv=str(sub_dir / "mpnn.csv"), trajectory_csv=str(sub_dir / "trajectories.csv"),
            final_csv=str(sub_dir / "final.csv"), failure_csv=str(sub_dir / "failures.csv"),
            rejected_mpnn_full_stats_csv=str(sub_dir / "rejected.csv"),
            filter_column_names_for_rejected_log=["dG", "pLDDT"],
            trajectory_labels=traj_labels, design_labels=design_labels, final_labels=final_labels,
            settings_file="target", filters_file="filters", advanced_file="advanced",
            design_models=[0], prediction_models=[0, 1], multimer_validation=False,
            use_pyrosetta=False, scoring_backend="tmol", relax_backend=relax_backend,
            pyrosetta_utils=SimpleNamespace(score_interface=canonical_score),
            async_tmol_relax_scope=tmol_utils.async_tmol_relax_scope,
            async_tmol_enabled=lambda *a, **k: True,
            async_tmol_cross_traj_enabled=lambda *a, **k: bool(cross_traj),
            AsyncTmolDrainQueue=tmol_utils.AsyncTmolDrainQueue,
            AsyncTmolDrainSlot=tmol_utils.AsyncTmolDrainSlot,
            resolve_async_tmol_queue_depth=tmol_utils.resolve_async_tmol_queue_depth,
            tmol_score_interface_batch_subprocess=fake_tmol_score_batch,
            check_accepted_designs=lambda *a, **k: len(rec["accepted"]) >= number_of_final_designs,
            check_n_trajectories=lambda *a, **k: False,
            load_helicity=lambda s: 0, binder_hallucination=fake_hallucination,
            pr_relax=lambda *a, **k: None, calculate_clash_score=lambda *a: 0,
            calc_ss_percentage=lambda *a, **k: (50.0, 10.0, 40.0, 60.0, 10.0, 30.0, 0.88, 0.90),
            score_interface=canonical_score,
            validate_design_sequence=lambda *a: "", target_pdb_rmsd=lambda *a: 0.5,
            unaligned_rmsd=lambda *a, **k: 0.4, insert_data=_insert_data,
            update_failures=lambda *a, **k: None,
            mpnn_gen_sequence=lambda *a, **k: {
                "seq": [f"{chr(65 + (i % 20))}" * 70 for i in range(num_seqs)],
                "score": [1.0 + 0.1 * i for i in range(num_seqs)],
                "seqid": [0.5 for _ in range(num_seqs)],
            },
            mk_afdesign_model=lambda **k: FakeModel(),
            predict_binder_complex=fake_predict_complex,
            predict_binder_alone=fake_predict_alone,
            calculate_averages=generic_utils.calculate_averages,
            check_filters=_check_filters, clear_mem=lambda: None, clear_dssp_cache=lambda: None,
            _telemetry=_FakeTel(), _telemetry_mod=telemetry_utils,
        )

        def _intercept_relax_batch(pairs, **kwargs):
            active_scope = getattr(tmol_utils._ASYNC_TMOL_SCOPE_TLS, "scope", None)
            if active_scope is not None and active_scope.accepts_submission():
                return active_scope.submit_relax(pairs, **kwargs)
            return fake_tmol_relax_batch(pairs, **kwargs)

        patch_env = {
            "FREEBINDCRAFT_ASYNC_TMOL": "1",
            "FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ": "1" if cross_traj else "0",
            "FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH": str(queue_depth),
        }
        if extra_env:
            patch_env.update(extra_env)
        with patch.dict(os.environ, patch_env), \
             patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=96.0), \
             patch.object(tmol_utils, "tmol_relax_batch", side_effect=_intercept_relax_batch), \
             patch.object(tmol_utils, "tmol_score_interface_batch", side_effect=fake_tmol_score_batch), \
             contextlib.redirect_stdout(io.StringIO()):
            t0 = time.monotonic()
            exec(self._driver_code(), env)
            rec["elapsed_s"] = time.monotonic() - t0
        return rec

    def test_deep_fifo_carries_multiple_candidates_across_boundary_with_exact_parity(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            common = dict(
                max_attempts=2,
                num_seqs=6,
                max_mpnn_sequences=6,
                number_of_final_designs=20,
                design_sleep=0.35,
                complex_sleep=0.015,
                mono_sleep=0.01,
                relax_sleep=0.08,
                fail_af2_global={3},        # mpnn3 of traj1 fails base AF2 while mpnn1..2 in flight
                reject_filter_mpnn_nums={2}, # mpnn2 fails interface filter -> FIFO rejected_log check!
            )
            rec_off = self._run_driver(root / "off", cross_traj=False, queue_depth=1, **common)
            rec_d1 = self._run_driver(root / "d1", cross_traj=True, queue_depth=1, **common)
            rec_d8 = self._run_driver(root / "d8", cross_traj=True, queue_depth=8, **common)

            rows_off = [{k: v for k, v in r.items() if k != "MPNN_Time"} for r in rec_off["mpnn"]]
            rows_d1 = [{k: v for k, v in r.items() if k != "MPNN_Time"} for r in rec_d1["mpnn"]]
            rows_d8 = [{k: v for k, v in r.items() if k != "MPNN_Time"} for r in rec_d8["mpnn"]]

            self.assertEqual(rows_d8, rows_off)
            self.assertEqual(rows_d8, rows_d1)
            self.assertEqual(rec_d8["accepted"], rec_off["accepted"])
            self.assertEqual(rec_d8["rejected_log"], rec_off["rejected_log"])
            self.assertEqual(len(rec_d8["telemetry"]), 2)

            # Deep queue MUST carry multiple (>=2) unfinished traj1 candidates into traj2 AF2 design
            # (whereas depth=1 can carry at most 1)!
            self.assertLessEqual(rec_d1["traj1_unfinished_at_traj2_start"], 1)
            self.assertGreaterEqual(rec_d8["traj1_unfinished_at_traj2_start"], 2)
            # And deep queue beats depth=1 wall time on traj1!
            self.assertLess(rec_d8["elapsed_s"], rec_d1["elapsed_s"] - 0.08)

    def test_deep_fifo_strictly_respects_max_mpnn_sequences_and_final_designs_limits(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # 1) Tight max_mpnn_sequences=3 out of num_seqs=6, with mpnn1 & mpnn2 rejected by interface filter!
            rec_off = self._run_driver(
                root / "mpnn_cap_off",
                cross_traj=False,
                queue_depth=1,
                max_attempts=1,
                num_seqs=6,
                max_mpnn_sequences=3,
                number_of_final_designs=20,
                design_sleep=0.02,
                complex_sleep=0.01,
                mono_sleep=0.005,
                relax_sleep=0.04,
                reject_filter_mpnn_nums={1, 2},
            )
            rec_d8 = self._run_driver(
                root / "mpnn_cap_d8",
                cross_traj=True,
                queue_depth=8,
                max_attempts=1,
                num_seqs=6,
                max_mpnn_sequences=3,
                number_of_final_designs=20,
                design_sleep=0.02,
                complex_sleep=0.01,
                mono_sleep=0.005,
                relax_sleep=0.04,
                reject_filter_mpnn_nums={1, 2},
            )
            self.assertEqual(len(rec_d8["accepted"]), 3)
            self.assertEqual(rec_d8["accepted"], rec_off["accepted"])
            self.assertEqual(
                [r["Design"] for r in rec_d8["mpnn"]],
                [r["Design"] for r in rec_off["mpnn"]],
            )
            self.assertEqual(rec_d8["rejected_log"], rec_off["rejected_log"])

            # 2) Tight global number_of_final_designs=4 across multi-trajectory boundary (ZERO overshoot!)
            rec_g_off = self._run_driver(
                root / "global_cap_off",
                cross_traj=False,
                queue_depth=1,
                max_attempts=3,
                num_seqs=3,
                max_mpnn_sequences=3,
                number_of_final_designs=4,
                design_sleep=0.05,
                complex_sleep=0.01,
                mono_sleep=0.005,
                relax_sleep=0.04,
            )
            rec_g_d8 = self._run_driver(
                root / "global_cap_d8",
                cross_traj=True,
                queue_depth=8,
                max_attempts=3,
                num_seqs=3,
                max_mpnn_sequences=3,
                number_of_final_designs=4,
                design_sleep=0.05,
                complex_sleep=0.01,
                mono_sleep=0.005,
                relax_sleep=0.04,
            )
            self.assertEqual(len(rec_g_d8["accepted"]), 4)
            self.assertEqual(rec_g_d8["accepted"], rec_g_off["accepted"])
            self.assertEqual(
                [r["Design"] for r in rec_g_d8["mpnn"]],
                [r["Design"] for r in rec_g_off["mpnn"]],
            )

    def test_deep_fifo_mid_queue_crash_propagates_cleanly_without_partial_later_commit(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaisesRegex(RuntimeError, "simulated-tmol-crash-2"):
                self._run_driver(
                    root / "crash",
                    cross_traj=True,
                    queue_depth=8,
                    max_attempts=2,
                    num_seqs=4,
                    max_mpnn_sequences=4,
                    number_of_final_designs=20,
                    design_sleep=0.05,
                    complex_sleep=0.01,
                    mono_sleep=0.005,
                    relax_sleep=0.04,
                    relax_raises_on_call=2,
                )

    def test_driver_clamps_depth_to_one_when_coalescing_disabled_or_omm_cuda(self):
        """MUST-FIX #2 driver check: COALESCE=0 or relax_backend=omm-cuda keeps at most 1 queued candidate."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            common = dict(
                cross_traj=True,
                queue_depth=8,
                max_attempts=2,
                num_seqs=5,
                max_mpnn_sequences=5,
                number_of_final_designs=20,
                design_sleep=0.25,
                complex_sleep=0.01,
                mono_sleep=0.01,
                relax_sleep=0.06,
            )
            rec_nocoal = self._run_driver(
                root / "nocoal", extra_env={"FREEBINDCRAFT_TMOL_COALESCE": "0"}, **common
            )
            rec_omm = self._run_driver(root / "omm", relax_backend="omm-cuda", **common)
            self.assertLessEqual(rec_nocoal["traj1_unfinished_at_traj2_start"], 1)
            self.assertLessEqual(rec_omm["traj1_unfinished_at_traj2_start"], 1)

    def test_ctrl_c_interrupt_pre_signals_siblings_with_zero_fresh_worker_pid_or_retry(self):
        """MUST-FIX #3: Interrupting FIFO head drain or unadopted scope never spawns a fresh worker PID."""
        standin_script = (
            "import json, os, sys, time\n"
            "log_path = os.environ['TEST_TMOL_LOG']\n"
            "pid = os.getpid()\n"
            "with open(log_path, 'a', encoding='utf-8') as fh:\n"
            "    fh.write(json.dumps({'ev': 'spawn', 'pid': pid}) + '\\n')\n"
            "for line in sys.stdin:\n"
            "    line = line.strip()\n"
            "    if not line:\n"
            "        continue\n"
            "    req = json.loads(line)\n"
            "    cmd = req.get('cmd')\n"
            "    if cmd == 'shutdown':\n"
            "        break\n"
            "    ins = req.get('inputs') or []\n"
            "    outs = req.get('outputs') or []\n"
            "    with open(log_path, 'a', encoding='utf-8') as fh:\n"
            "        fh.write(json.dumps({'ev': 'req', 'pid': pid, 'cmd': cmd, 'n': len(ins)}) + '\\n')\n"
            "    if any('mpnn1_' in p for p in ins) and len(ins) == 2:\n"
            "        time.sleep(0.15)\n"
            "    else:\n"
            "        time.sleep(10.0)\n"
            "    for out_p in outs:\n"
            "        with open(out_p, 'w', encoding='utf-8') as out_fh:\n"
            "            out_fh.write('ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 80.00           C  \\nEND\\n')\n"
            "    n = len(ins)\n"
            "    resp = {'ok': True, 'result': {\n"
            "        'device': 'cpu', 'mps_offload': False, 'aligned_to_input': True, 'n_poses': n,\n"
            "        'relax': {'device': 'cpu', 'mps_offload': False, 'minimizer_type': 'kinematic',\n"
            "                  'num_repeats': 1, 'n_poses': n, 'initial_energies': [1.0]*n,\n"
            "                  'final_energies': [-10.0]*n, 'relax_seconds': 0.05, 'aligned_to_input': True},\n"
            "        'score': {'device': 'cpu', 'mps_offload': False, 'n_poses': n,\n"
            "                  'results': [{'device': 'cpu', 'binder_score': -100.0, 'interface_dG': -30.0,\n"
            "                               'interface_interface_hbonds': 3, 'interface_delta_unsat_hbonds': 1}]*n,\n"
            "                  'score_seconds': 0.02},\n"
            "        'relax_seconds': 0.05, 'score_seconds': 0.02, 'total_seconds': 0.07,\n"
            "    }}\n"
            "    sys.stdout.write(json.dumps(resp) + '\\n')\n"
            "    sys.stdout.flush()\n"
        )

        for mode in ("interrupt_head_drain", "interrupt_unadopted_scope"):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                worker_py = root / "standin_worker.py"
                worker_py.write_text(standin_script, encoding="utf-8")
                log_file = root / "worker_events.jsonl"
                sub_dir = root / "run"
                paths = campaign_state.generate_directories(sub_dir)
                traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
                tmol_utils.shutdown_tmol_worker()
                self.addCleanup(tmol_utils.shutdown_tmol_worker)

                orig_job_result = tmol_utils.AsyncTmolJob.result
                interrupt_fired = {"done": False}
                mono_calls = {"n": 0}

                def _interrupt_on_head_result(job_self, timeout=None):
                    if mode == "interrupt_head_drain" and not interrupt_fired["done"]:
                        # Wait briefly until the coalesced [mpnn2, mpnn3] batch is active on the stand-in worker
                        deadline = time.monotonic() + 3.0
                        while time.monotonic() < deadline:
                            if log_file.exists():
                                evs = [json.loads(l) for l in log_file.read_text().splitlines() if l.strip()]
                                if any(e["ev"] == "req" and e["n"] >= 4 for e in evs):
                                    break
                            time.sleep(0.02)
                        interrupt_fired["done"] = True
                        raise KeyboardInterrupt("simulated-ctrl-c-in-head-drain")
                    return orig_job_result(job_self, timeout=timeout)

                def _fake_predict_complex(model, seq, mpnn_name, *a, **k):
                    pairs = []
                    stats = {}
                    for m in (1, 2):
                        p_in = Path(paths["MPNN"]) / f"{mpnn_name}_model{m}.pdb"
                        p_out = Path(paths["MPNN/Relaxed"]) / f"{mpnn_name}_model{m}.pdb"
                        p_in.write_text(
                            "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 80.00           C  \n"
                            "ATOM      2  CA  ALA B   1       5.000   0.000   0.000  1.00 80.00           C  \n"
                            "END\n",
                            encoding="utf-8",
                        )
                        pairs.append((str(p_in), str(p_out)))
                        stats[m] = {"pLDDT": 0.90, "pTM": 0.75, "i_pTM": 0.70, "pAE": 0.12, "i_pAE": 0.18, "ipSAE": 0.72}
                    tmol_utils.tmol_relax_batch_subprocess(pairs)
                    return stats, True, {}

                def _fake_predict_alone(model, seq, mpnn_name, *a, **k):
                    mono_calls["n"] += 1
                    if mode == "interrupt_unadopted_scope" and mono_calls["n"] == 3:
                        # Cand 1 & 2 are queued in _tmol_drain_slot, cand 3 is unadopted in-flight on the same worker!
                        deadline = time.monotonic() + 3.0
                        while time.monotonic() < deadline:
                            if log_file.exists():
                                evs = [json.loads(l) for l in log_file.read_text().splitlines() if l.strip()]
                                if any(e["ev"] == "req" and e["n"] >= 4 for e in evs):
                                    break
                            time.sleep(0.02)
                        raise KeyboardInterrupt("simulated-ctrl-c-in-unadopted-scope")
                    for m in (1, 2):
                        (Path(paths["MPNN/Binder"]) / f"{mpnn_name}_model{m}.pdb").write_text("END\n", encoding="utf-8")
                    return {1: {"pLDDT": 0.90, "pTM": 0.76, "pAE": 0.12}, 2: {"pLDDT": 0.90, "pTM": 0.76, "pAE": 0.12}}

                class _FakeTraj:
                    aux = {"log": {"terminate": "", "ipSAE": 0.72}}
                    _tmp = {"best": {"aux": {"log": {"plddt": 0.88, "ptm": 0.75, "i_ptm": 0.68, "pae": 0.12, "i_pae": 0.22, "ipSAE": 0.72}}}}
                    def get_seq(self, get_best=True):
                        return ["A" * 70]

                class _FakeRandom:
                    def __init__(self):
                        self._s = iter([101, 202])
                    def randint(self, *a, **k):
                        return [next(self._s)]
                    def choice(self, values):
                        return values[0]

                def _fake_hallucination(dname, *a, **k):
                    (Path(paths["Trajectory"]) / f"{dname}.pdb").write_text("END\n", encoding="utf-8")
                    return _FakeTraj()

                def _fake_alt_score(*a, **k):
                    return dict(self._BASE_SCORES), {"A": 1}, "B1"

                canonical_score = lambda *a, **k: (dict(self._BASE_SCORES), {"A": 1}, "B1")
                advanced = dict(
                    design_algorithm="4stage", enable_mpnn=True, num_seqs=3,
                    force_reject_AA=False, omit_AAs="", optimise_beta=False, num_recycles_validation=3,
                    af_params_dir="unused", predict_initial_guess=False, predict_bigbang=False,
                    rm_template_seq_predict=False, rm_template_sc_predict=False,
                    save_mpnn_fasta=False, remove_unrelaxed_complex=False, remove_binder_monomer=False,
                    save_design_animations=False, remove_unrelaxed_trajectory=True,
                    max_mpnn_sequences=3, start_monitoring=100, enable_rejection_check=False,
                )
                target = dict(
                    design_path=str(sub_dir), binder_name="UBQ", starting_pdb=str(EXAMPLE_UBQ),
                    chains="A", target_hotspot_residues="A44", lengths=[70, 70],
                    number_of_final_designs=20,
                )
                env = dict(
                    time=time, os=os, gc=SimpleNamespace(collect=lambda: 0), warnings=warnings,
                    np=SimpleNamespace(random=_FakeRandom(), arange=lambda a, b: list(range(a, b))),
                    shutil=SimpleNamespace(copy=lambda s, d: None), copy_dict=copy.deepcopy,
                    args=SimpleNamespace(rank_by="i_pTM", max_attempts=1),
                    TrajectoryDesignRuntime=lambda *a, **k: None,
                    target_settings=target, advanced_settings=advanced, filters={}, design_paths=paths,
                    mpnn_csv=str(sub_dir / "mpnn.csv"), trajectory_csv=str(sub_dir / "trajectories.csv"),
                    final_csv=str(sub_dir / "final.csv"), failure_csv=str(sub_dir / "failures.csv"),
                    rejected_mpnn_full_stats_csv=str(sub_dir / "rejected.csv"),
                    filter_column_names_for_rejected_log=["dG", "pLDDT"],
                    trajectory_labels=traj_labels, design_labels=design_labels, final_labels=final_labels,
                    settings_file="target", filters_file="filters", advanced_file="advanced",
                    design_models=[0], prediction_models=[0, 1], multimer_validation=False,
                    use_pyrosetta=False, scoring_backend="tmol", relax_backend="backend",
                    pyrosetta_utils=SimpleNamespace(score_interface=canonical_score),
                    async_tmol_relax_scope=tmol_utils.async_tmol_relax_scope,
                    async_tmol_enabled=lambda *a, **k: True,
                    async_tmol_cross_traj_enabled=lambda *a, **k: True,
                    AsyncTmolDrainQueue=tmol_utils.AsyncTmolDrainQueue,
                    resolve_async_tmol_queue_depth=tmol_utils.resolve_async_tmol_queue_depth,
                    tmol_score_interface_batch_subprocess=tmol_utils.tmol_score_interface_batch_subprocess,
                    check_accepted_designs=lambda *a, **k: False,
                    check_n_trajectories=lambda *a, **k: False,
                    load_helicity=lambda s: 0, binder_hallucination=_fake_hallucination,
                    pr_relax=lambda *a, **k: None, calculate_clash_score=lambda *a: 0,
                    calc_ss_percentage=lambda *a, **k: (50.0, 10.0, 40.0, 60.0, 10.0, 30.0, 0.88, 0.90),
                    score_interface=canonical_score,
                    validate_design_sequence=lambda *a: "", target_pdb_rmsd=lambda *a: 0.5,
                    unaligned_rmsd=lambda *a, **k: 0.4, insert_data=lambda *a, **k: None,
                    update_failures=lambda *a, **k: None,
                    mpnn_gen_sequence=lambda *a, **k: {
                        "seq": [f"{chr(65 + i)}" * 70 for i in range(3)],
                        "score": [1.0, 1.1, 1.2],
                        "seqid": [0.5, 0.5, 0.5],
                    },
                    mk_afdesign_model=lambda **k: SimpleNamespace(prep_inputs=lambda **kw: None),
                    predict_binder_complex=_fake_predict_complex,
                    predict_binder_alone=_fake_predict_alone,
                    calculate_averages=generic_utils.calculate_averages,
                    check_filters=lambda *a, **k: True, clear_mem=lambda: None, clear_dssp_cache=lambda: None,
                    _telemetry=SimpleNamespace(enabled=False, emit=lambda *a, **k: None),
                    _telemetry_mod=telemetry_utils,
                )

                with patch.dict(
                    os.environ,
                    {
                        "TEST_TMOL_LOG": str(log_file),
                        "FREEBINDCRAFT_ASYNC_TMOL": "1",
                        "FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ": "1",
                        "FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH": "8",
                        "FREEBINDCRAFT_TMOL_COALESCE": "1",
                        "FREEBINDCRAFT_TMOL_FUSED_RELAX_SCORE": "1",
                        "BINDCRAFT_TMOL_PERSISTENT": "1",
                    },
                ), patch.object(tmol_utils, "_tmol_worker_path", return_value=str(worker_py)), \
                     patch.object(tmol_utils, "resolve_tmol_python", return_value=sys.executable), \
                     patch.object(tmol_utils, "_query_cuda_vram_gib", return_value=96.0), \
                     patch.object(tmol_utils.alt, "pr_alternative_score_interface", side_effect=_fake_alt_score), \
                     patch.object(tmol_utils.AsyncTmolJob, "result", _interrupt_on_head_result), \
                     contextlib.redirect_stdout(io.StringIO()):
                    with self.assertRaises(KeyboardInterrupt):
                        exec(self._driver_code(), env)
                # Give any stray background thread a brief moment so a broken retry would surface
                time.sleep(0.15)
                events = [json.loads(l) for l in log_file.read_text().splitlines() if l.strip()]
                spawns = [e["pid"] for e in events if e["ev"] == "spawn"]
                reqs = [e for e in events if e["ev"] == "req"]
                self.assertEqual(len(spawns), 1, f"Fresh worker PID spawned on Ctrl-C ({mode}): {events}")
                self.assertTrue(
                    any(e["n"] >= 4 for e in reqs),
                    f"Expected coalesced multi-candidate batch before interrupt ({mode}): {events}",
                )
                # Expect initial mpnn1 (n=2) + coalesced [mpnn2, mpnn3] (n=4), NEVER a solo retry after abort!
                self.assertEqual(len(reqs), 2, f"Unexpected surviving-sibling retry on Ctrl-C ({mode}): {events}")


if __name__ == "__main__":
    unittest.main()
