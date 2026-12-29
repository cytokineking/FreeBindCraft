from __future__ import annotations

import concurrent.futures
import os
import sys
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import MagicMock, patch
from pathlib import Path
import tempfile
from unittest.mock import patch

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from functions import tmol_utils

class AsyncTmolDrainQueueTests(unittest.TestCase):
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

class TestP1Lane1DTmolAndBindcraftSafety(unittest.TestCase):
    """P1 #7 + Adjudication #4: Revocation fence, tenancy/headroom checks, resumed monitoring, deferred telemetry, CSV errors."""

    def test_publish_revocation_fence_blocks_post_abort_move_and_raises_if_wedged(self):
        with tempfile.TemporaryDirectory() as tmp:
            work_out = Path(tmp) / "work_out.pdb"
            dst_pdb = Path(tmp) / "final.pdb"
            work_out.write_text("ATOM 1\n", encoding="utf-8")

            abort_ev = threading.Event()
            fence = tmol_utils._PublishRevocationFence(abort_event=abort_ev)
            tracker = tmol_utils._JobWorkerTracker(abort_event=abort_ev, publish_fence=fence)

            # Case A: revoke() before publish() -> move is atomically blocked, dst never created!
            ready = threading.Event()
            proceed = threading.Event()
            exc_box: list[BaseException] = []

            def _bg_publish():
                tmol_utils._ASYNC_TMOL_JOB_TLS.tracker = tracker
                try:
                    ready.set()
                    proceed.wait(timeout=2.0)
                    item = {
                        "work_out": str(work_out),
                        "dst_pdb": str(dst_pdb),
                        "src_pdb": str(work_out),
                        "basename": "test.pdb",
                        "reconcat_spec": None,
                        "original_bfactors": {},
                    }
                    with patch.object(tmol_utils, "_fast_restore_bfactors_and_clean", return_value=True):
                        tmol_utils._finalize_single_relax_item(item, already_aligned=True)
                except BaseException as exc:
                    exc_box.append(exc)
                finally:
                    tmol_utils._ASYNC_TMOL_JOB_TLS.tracker = None

            import concurrent.futures

            ex = concurrent.futures.ThreadPoolExecutor(max_workers=1)
            fut = ex.submit(_bg_publish)
            self.assertTrue(ready.wait(timeout=2.0))
            job = tmol_utils.AsyncTmolJob(
                [(str(work_out), str(dst_pdb))],
                fut,
                threading.Event(),
                {},
                _worker_tracker=tracker,
                abort_event=abort_ev,
                publish_fence=fence,
            )
            # Revoke fence while background thread is paused before move
            job.close(abort=True, timeout=0.05)
            self.assertTrue(fence.revoked)
            proceed.set()
            fut.result(timeout=2.0)
            ex.shutdown(wait=True)
            self.assertFalse(dst_pdb.exists(), "Revoked job MUST NOT publish destination PDB")
            self.assertTrue(any(isinstance(e, tmol_utils._TmolWorkerAbortedError) for e in exc_box))

            # Case B: Wedged lock holder during close(abort=True) -> MUST raise RuntimeError!
            wedge_lock = threading.Lock()
            wedge_lock.acquire()
            release_bg = threading.Event()
            try:
                ex2 = concurrent.futures.ThreadPoolExecutor(max_workers=1)
                fut2 = ex2.submit(lambda: release_bg.wait(timeout=2.0))
                fence2 = tmol_utils._PublishRevocationFence(
                    abort_event=threading.Event(), external_lock=wedge_lock
                )
                job2 = tmol_utils.AsyncTmolJob(
                    [], fut2, threading.Event(), {}, publish_fence=fence2
                )
                with self.assertRaisesRegex(RuntimeError, "Async relax abort incomplete"):
                    job2.close(abort=True, timeout=0.02)
            finally:
                wedge_lock.release()
                release_bg.set()
                ex2.shutdown(wait=True)

if __name__ == "__main__":
    unittest.main()
