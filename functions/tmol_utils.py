# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""PyRosetta-free relaxation and interface scoring backed by tmol and fallbacks.

Uses ``tmol`` (executed in an isolated worker subprocess by default so PyTorch
does not collide with JAX/Metal/XLA contexts) for FastRelax relaxation,
``binder_score``, separated ``interface_dG``, ``interface_dG_SASA_ratio``,
``interface_interface_hbonds`` / ``interface_hbond_percentage``, and ddG-style
buried unsatisfied interface H-bonds (``interface_delta_unsat_hbonds`` /
``interface_delta_unsat_hbonds_percentage``). ``interface_packstat`` is emitted
as ``None`` because PackStat is not computed without PyRosetta. Remaining
geometry metrics (``sc-rs`` shape complementarity, FreeSASA/Biopython SASA
metrics, and interface residue accounting) come from
``functions.pr_alternative_utils``.

Important: This module deliberately performs no top-level ``torch`` or ``tmol``
imports so importing ``functions`` in the JAX process remains lightweight and free
of PyTorch initialization.
"""

import atexit
import collections
import concurrent.futures
import importlib.util
import inspect
import json
import logging
import math
import os
import pathlib
import platform
import selectors
import shutil
import subprocess
import sys
import tempfile
import threading
import time

from Bio.PDB import PDBIO, PDBParser, Polypeptide

from . import cuda_mempool
from . import pr_alternative_utils as alt
from .biopython_utils import (
    biopython_align_all_ca,
    merge_chains_into_single,
    prepare_deconcatenated_pdb,
)
from .generic_utils import clean_pdb
from .logging_utils import vprint

DEFAULT_TMOL_SCORE_BATCH_SIZE = 8
DEFAULT_SCORE_ALT_THREADS = 4
DEFAULT_TMOL_TIMEOUT_SECONDS = 600.0
DEFAULT_ASYNC_TMOL_QUEUE_DEPTH = 8
MAX_ASYNC_TMOL_QUEUE_DEPTH = 32
CUDA_ASYNC_TMOL_MIN_VRAM_GIB = 40.0
CUDA_XLARGE_VRAM_THRESHOLD_GIB = 80.0
CUDA_OMM_CONTEXT_HEADROOM_GIB = 0.5
CUDA_TMOL_PREWARM_MIN_FREE_VRAM_GIB = 2.5
CUDA_CROSS_TRAJ_MIN_FREE_VRAM_GIB = 3.0
_COALESCEABLE_BATCH_CMDS = frozenset({"relax_and_score_batch", "relax_batch"})

_STANDARD_AA_3 = frozenset({
    "ALA", "ARG", "ASN", "ASP", "CYS",
    "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO",
    "SER", "THR", "TRP", "TYR", "VAL",
})
_CLEAN_PDB_PREFIXES = ("ATOM", "HETATM", "MODEL", "TER", "END", "LINK", "CONECT", "SSBOND")

_TMOL_AVAILABILITY_CACHE = {}
_PERSISTENT_WORKERS = {}
_PERSISTENT_WORKERS_LOCK = threading.Lock()
_TMOL_PREWARM_LOCK = threading.Lock()
_ASYNC_TMOL_SCOPE_TLS = threading.local()
_ASYNC_TMOL_JOB_TLS = threading.local()
_CUDA_VRAM_CACHE_UNSET = object()
_CACHED_CUDA_TOTAL_VRAM_GIB = _CUDA_VRAM_CACHE_UNSET
_CUDA_VRAM_CACHE_LOCK = threading.Lock()


class _PublishRevocationFence:
    """Per-job mutual-exclusion fence serializing output publication against cancellation/revocation."""

    def __init__(self, *, abort_event=None, external_lock=None):
        self._lock = external_lock if external_lock is not None else threading.Lock()
        self._abort_event = abort_event
        self._revoked = False

    @property
    def lock(self):
        return self._lock

    @property
    def revoked(self) -> bool:
        return self._revoked

    def publish(self, publish_fn, *, label: str = ""):
        """Run ``publish_fn()`` atomically under the fence iff not revoked or aborted."""
        with self._lock:
            if self._revoked or (self._abort_event is not None and self._abort_event.is_set()):
                raise _TmolWorkerAbortedError(
                    f"tmol relax aborted before publishing {label or 'output'}"
                )
            return publish_fn()

    def revoke(self, *, timeout: float | None = None) -> bool:
        """Atomically latch ``revoked=True`` under the fence so no future publish can execute."""
        if self._abort_event is not None:
            self._abort_event.set()
        if timeout is None:
            acquired = self._lock.acquire()
        else:
            acquired = self._lock.acquire(timeout=max(0.0, float(timeout)))
        if not acquired:
            return False
        try:
            self._revoked = True
            return True
        finally:
            self._lock.release()


class _JobWorkerTracker:
    """Thread-safe record of ``_PersistentTmolWorker`` instances bound to one async job."""

    def __init__(self, *, abort_event=None, publish_fence=None):
        self._lock = threading.Lock()
        self._workers = []
        self.job_token = object()
        self.abort_event = abort_event
        self.publish_fence = publish_fence

    def bind(self, worker):
        if worker is None:
            return
        with self._lock:
            if worker not in self._workers:
                self._workers.append(worker)

    def snapshot(self):
        with self._lock:
            return list(self._workers)


class _TmolWorkerAbortedError(RuntimeError):
    """Raised when an in-flight persistent tmol worker is force-aborted on teardown."""


def _is_native_tmol_relax_backend(relax_backend=None):
    """Return True iff relaxation uses native ``tmol`` (not ``omm-cuda`` or another custom backend)."""
    raw = relax_backend
    if raw is None or not str(raw).strip():
        raw = (
            os.environ.get("BINDCRAFT_RELAX_BACKEND", "").strip()
            or os.environ.get("FREEBINDCRAFT_RELAX_BACKEND", "").strip()
        )
    if not raw:
        return True
    return str(raw).strip().lower() in ("backend", "auto", "tmol")


def resolve_async_tmol_queue_depth(
    default=DEFAULT_ASYNC_TMOL_QUEUE_DEPTH,
    *,
    relax_backend=None,
    poses_per_candidate=None,
    persistent=None,
    device=None,
    fused=None,
    max_batch_size=None,
    score_max_batch_size=DEFAULT_TMOL_SCORE_BATCH_SIZE,
    cuda_vram_gib=None,
):
    """Return bounded effective FIFO queue depth ``K`` for :class:`AsyncTmolDrainQueue`.

    Reads ``FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH`` (positive integer clamped to
    ``[1, MAX_ASYNC_TMOL_QUEUE_DEPTH]``; default ``8``). Clamps effective depth
    strictly to ``1`` unless persistent native ``tmol`` coalescing is enabled
    (``FREEBINDCRAFT_TMOL_COALESCE`` on, persistent worker enabled, native ``tmol``
    relax rather than custom ``omm-cuda``) AND, when ``poses_per_candidate`` is
    supplied, at least two candidate requests (``2 * poses_per_candidate``, with
    ``poses_per_candidate >= 2`` for batch RPC coalescing) fit within the effective
    ``tmol`` relax/score batch limit.
    """
    raw = os.environ.get("FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH", "").strip()
    if not raw:
        val = int(default)
    else:
        try:
            val = int(raw)
        except ValueError as exc:
            raise ValueError(
                f"Invalid FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH={raw!r}; expected positive integer"
            ) from exc
    if val < 1:
        raise ValueError(
            f"FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH must be >= 1, got {val!r}"
        )
    bounded = min(val, MAX_ASYNC_TMOL_QUEUE_DEPTH)
    if bounded <= 1:
        return 1
    if (
        not tmol_coalesce_enabled()
        or not _use_persistent_worker(persistent)
        or not _is_native_tmol_relax_backend(relax_backend)
    ):
        return 1
    if poses_per_candidate is not None:
        n_poses = int(poses_per_candidate)
        if n_poses < 2:
            return 1
        use_fused = tmol_fused_relax_score_enabled() if fused is None else bool(fused)
        probe_payload = {
            "cmd": "relax_and_score_batch" if use_fused else "relax_batch",
            "device": _resolve_tmol_device(device),
            "score_max_batch_size": score_max_batch_size,
        }
        if max_batch_size is not None:
            probe_payload["max_batch_size"] = max_batch_size
        eff_limit = _resolve_tmol_coalesce_max_poses(
            probe_payload, cuda_vram_gib=cuda_vram_gib
        )
        if (2 * n_poses) > eff_limit:
            return 1
    return bounded


def tmol_coalesce_enabled():
    """Return True when waiting compatible persistent-worker batch RPCs coalesce (default True)."""
    raw = os.environ.get("FREEBINDCRAFT_TMOL_COALESCE", "1").strip().lower()
    return raw not in ("0", "false", "off", "no", "disabled")


def _resolve_tmol_coalesce_max_poses(payload, *, cuda_vram_gib=None):
    """Resolve max combined poses per coalesced RPC matching ``tmol_worker._resolve_relax_batch_size``."""
    explicit_max = payload.get("max_batch_size")
    if explicit_max is not None:
        relax_lim = max(1, int(explicit_max))
    else:
        raw_env = os.environ.get("FREEBINDCRAFT_TMOL_RELAX_BATCH_SIZE", "").strip()
        if raw_env:
            try:
                parsed = int(raw_env)
                relax_lim = parsed if parsed >= 1 else 2
            except ValueError:
                relax_lim = 2
        else:
            dev = str(payload.get("device") or "").strip().lower()
            if dev == "cpu":
                relax_lim = 4 if (_is_apple_silicon() or _is_tpu_backend()) else 2
            elif _is_apple_silicon():
                relax_lim = 4
            else:
                vram_gib = _query_cuda_vram_gib() if cuda_vram_gib is None else cuda_vram_gib
                if vram_gib is not None and vram_gib >= CUDA_XLARGE_VRAM_THRESHOLD_GIB:
                    relax_lim = 8
                elif vram_gib is not None and vram_gib >= CUDA_ASYNC_TMOL_MIN_VRAM_GIB:
                    relax_lim = 4
                else:
                    relax_lim = 2
    if payload.get("cmd") == "relax_and_score_batch":
        score_lim = max(
            1, int(payload.get("score_max_batch_size", DEFAULT_TMOL_SCORE_BATCH_SIZE))
        )
        return max(1, min(relax_lim, score_lim))
    return max(1, relax_lim)


def _coalesce_compat_key(payload):
    """Return a hashable compatibility key for coalesceable batch payloads, or None."""
    if not isinstance(payload, dict) or not tmol_coalesce_enabled():
        return None
    cmd = payload.get("cmd")
    if cmd not in _COALESCEABLE_BATCH_CMDS:
        return None
    ins = payload.get("inputs")
    outs = payload.get("outputs")
    if (
        not isinstance(ins, list)
        or not isinstance(outs, list)
        or len(ins) < 1
        or len(ins) != len(outs)
    ):
        return None
    key = tuple(
        (k, payload[k])
        for k in sorted(payload.keys())
        if k not in ("inputs", "outputs")
    )
    try:
        hash(key)
    except TypeError:
        return None
    return key


def _merge_coalesced_payloads(batch):
    """Combine inputs/outputs of compatible ``_PendingRpc`` tickets into one worker payload."""
    merged = dict(batch[0].payload)
    merged["inputs"] = [p for ticket in batch for p in ticket.payload["inputs"]]
    merged["outputs"] = [p for ticket in batch for p in ticket.payload["outputs"]]
    return merged


def _split_coalesced_result(cmd, merged_res, pose_counts):
    """Split a coalesced ``relax_and_score_batch`` or ``relax_batch`` worker result per ticket."""
    if not isinstance(merged_res, dict):
        raise ValueError(f"Expected dict result for {cmd}, got {type(merged_res).__name__}")
    total_poses = sum(int(c) for c in pose_counts)
    if total_poses <= 0:
        raise ValueError(f"Invalid pose_counts={pose_counts!r}")

    if cmd == "relax_and_score_batch":
        relax_part = merged_res.get("relax")
        score_part = merged_res.get("score")
        if not isinstance(relax_part, dict) or not isinstance(score_part, dict):
            raise ValueError("Coalesced relax_and_score_batch missing relax/score dicts")
        init_e = relax_part.get("initial_energies")
        final_e = relax_part.get("final_energies")
        score_items = score_part.get("results")
        if (
            not isinstance(init_e, list)
            or not isinstance(final_e, list)
            or not isinstance(score_items, list)
            or len(init_e) != total_poses
            or len(final_e) != total_poses
            or len(score_items) != total_poses
        ):
            raise ValueError(
                f"Coalesced relax_and_score_batch length mismatch for total_poses={total_poses}"
            )
        r_total = float(merged_res.get("relax_seconds", relax_part.get("relax_seconds", 0.0)))
        s_total = float(merged_res.get("score_seconds", score_part.get("score_seconds", 0.0)))
        t_total = float(merged_res.get("total_seconds", r_total + s_total))
        out = []
        offset = 0
        for count in pose_counts:
            end = offset + count
            frac = float(count) / float(total_poses)
            sub_relax = dict(relax_part)
            sub_relax["n_poses"] = count
            sub_relax["initial_energies"] = list(init_e[offset:end])
            sub_relax["final_energies"] = list(final_e[offset:end])
            sub_relax["relax_seconds"] = r_total * frac
            sub_score = dict(score_part)
            sub_score["n_poses"] = count
            sub_score["results"] = list(score_items[offset:end])
            sub_score["score_seconds"] = s_total * frac
            sub_outer = dict(merged_res)
            sub_outer["n_poses"] = count
            sub_outer["relax"] = sub_relax
            sub_outer["score"] = sub_score
            sub_outer["relax_seconds"] = r_total * frac
            sub_outer["score_seconds"] = s_total * frac
            sub_outer["total_seconds"] = t_total * frac
            out.append(sub_outer)
            offset = end
        return out

    if cmd == "relax_batch":
        init_e = merged_res.get("initial_energies")
        final_e = merged_res.get("final_energies")
        if (
            not isinstance(init_e, list)
            or not isinstance(final_e, list)
            or len(init_e) != total_poses
            or len(final_e) != total_poses
        ):
            raise ValueError(
                f"Coalesced relax_batch length mismatch for total_poses={total_poses}"
            )
        r_total = float(merged_res.get("relax_seconds", 0.0))
        out = []
        offset = 0
        for count in pose_counts:
            end = offset + count
            frac = float(count) / float(total_poses)
            sub = dict(merged_res)
            sub["n_poses"] = count
            sub["initial_energies"] = list(init_e[offset:end])
            sub["final_energies"] = list(final_e[offset:end])
            sub["relax_seconds"] = r_total * frac
            out.append(sub)
            offset = end
        return out

    raise ValueError(f"Unsupported coalesced command: {cmd!r}")


class _PendingRpc:
    """Ticket for one caller waiting on a ``_PersistentTmolWorker`` RPC (solo or coalesced)."""

    __slots__ = (
        "payload",
        "eff_timeout",
        "deadline",
        "job_token",
        "abort_event",
        "coalesce_key",
        "n_poses",
        "max_poses",
        "claimed",
        "done_event",
        "result",
        "error",
    )

    def __init__(
        self,
        payload,
        *,
        eff_timeout,
        deadline,
        job_token,
        abort_event,
        coalesce_key,
        n_poses,
        max_poses,
    ):
        self.payload = payload
        self.eff_timeout = eff_timeout
        self.deadline = deadline
        self.job_token = job_token
        self.abort_event = abort_event
        self.coalesce_key = coalesce_key
        self.n_poses = n_poses
        self.max_poses = max_poses
        self.claimed = False
        self.done_event = threading.Event()
        self.result = None
        self.error = None


class _PersistentTmolWorker:
    """Long-lived PyTorch/tmol worker subprocess communicating via JSON lines."""

    def __init__(self, python_exe):
        self.python_exe = os.path.abspath(python_exe)
        self._proc = None
        self._lock = threading.Lock()
        self._proc_lock = threading.Lock()
        self._queue_cond = threading.Condition(threading.Lock())
        self._busy = False
        self._pending_requests = collections.deque()
        self._stderr_lines = collections.deque(maxlen=200)
        self._stderr_thread = None
        self._abort_gen = 0
        self._active_job_token = None
        self._active_job_tokens = set()
        self._prewarming = False
        self._prewarm_dispatched = False
        self._shutdown_requested = False
        self._coalesced_batches = 0
        self._coalesced_requests = 0

    @property
    def pid(self):
        proc = self._proc
        if proc is not None and proc.poll() is None:
            return proc.pid
        return None

    def _drain_stderr(self, pipe):
        try:
            for raw_line in iter(pipe.readline, b""):
                text = raw_line.decode("utf-8", errors="replace")
                self._stderr_lines.append(text.rstrip())
                if logging.getLogger("functions").isEnabledFor(logging.DEBUG):
                    try:
                        sys.stderr.write(text)
                    except Exception:
                        pass
        except Exception:
            pass
        finally:
            try:
                pipe.close()
            except Exception:
                pass

    def _ensure_started(self):
        with self._proc_lock:
            if self._shutdown_requested:
                raise _TmolWorkerAbortedError("tmol persistent worker is shutting down")
            if self._proc is not None and self._proc.poll() is None:
                return
        self._cleanup_process()
        self._stderr_lines.clear()
        with self._proc_lock:
            if self._shutdown_requested:
                raise _TmolWorkerAbortedError("tmol persistent worker is shutting down")
            cuda_mempool.trim_cuda_async_mempool()
            worker_env = dict(os.environ)
            if _is_tpu_backend():
                # Scope CPU OpenMP/MKL threads per TPU worker so multi-chip VMs
                # (v5p-8 / v5e-8) do not oversubscribe host vCPUs across helpers.
                explicit_t = str(worker_env.get("BINDCRAFT_TMOL_CPU_THREADS", "") or "").strip()
                if explicit_t.isdigit() and int(explicit_t) >= 1:
                    per_worker_threads = str(int(explicit_t))
                else:
                    try:
                        n_tpu_workers = max(1, int(worker_env.get("BINDCRAFT_WORKER_COUNT", "1") or 1))
                    except ValueError:
                        n_tpu_workers = 1
                    cpus = int(os.cpu_count() or 1)
                    per_worker_threads = str(max(1, (cpus - 2) // n_tpu_workers))
                for _tvar in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
                    worker_env[_tvar] = per_worker_threads
            proc = subprocess.Popen(
                [self.python_exe, _tmol_worker_path(), "serve"],
                cwd=_repo_root(),
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                bufsize=0,
                env=worker_env,
            )
            self._proc = proc
        self._stderr_thread = threading.Thread(
            target=self._drain_stderr,
            args=(proc.stderr,),
            name=f"tmol-worker-stderr-{proc.pid}",
            daemon=True,
        )
        self._stderr_thread.start()

    def _cleanup_process(self, graceful=False):
        with self._proc_lock:
            proc = self._proc
            self._proc = None
        if proc is None:
            return
        try:
            if graceful and proc.poll() is None and proc.stdin is not None:
                try:
                    proc.stdin.write(b'{"cmd": "shutdown"}\n')
                    proc.stdin.flush()
                except Exception:
                    pass
            if proc.stdin is not None:
                try:
                    proc.stdin.close()
                except Exception:
                    pass
            if proc.poll() is None:
                if graceful:
                    try:
                        proc.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        proc.terminate()
                        try:
                            proc.wait(timeout=3)
                        except subprocess.TimeoutExpired:
                            proc.kill()
                            proc.wait(timeout=3)
                else:
                    proc.terminate()
                    try:
                        proc.wait(timeout=2)
                    except subprocess.TimeoutExpired:
                        proc.kill()
                        proc.wait(timeout=2)
            else:
                proc.wait()
            for stream in (proc.stdout, proc.stderr):
                if stream is not None:
                    try:
                        stream.close()
                    except Exception:
                        pass
        except Exception:
            pass

    def _stderr_tail(self):
        return "\n".join(self._stderr_lines).strip()

    def _read_response_line(self, proc, timeout):
        stdout = proc.stdout
        if stdout is None:
            raise EOFError("tmol worker stdout closed")
        if timeout is None:
            line = stdout.readline()
            if not line:
                raise EOFError("tmol worker exited unexpectedly (EOF)")
            return line

        fd = stdout.fileno()
        buf = bytearray()
        deadline = time.monotonic() + float(timeout)
        with selectors.DefaultSelector() as sel:
            sel.register(fd, selectors.EVENT_READ)
            while True:
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    raise TimeoutError(f"tmol worker timed out after {timeout}s")
                events = sel.select(timeout=remaining)
                if not events:
                    raise TimeoutError(f"tmol worker timed out after {timeout}s")
                # Lockstep protocol sends one response per request; read 1 byte at a time
                # only for the final newline boundary if needed, or read small chunks?
                # Wait: reading 1-line JSON with os.read(fd, 1) avoids over-reading into
                # unbuffered FileIO and takes negligible time for ~250-byte JSON responses.
                ch = os.read(fd, 1)
                if not ch:
                    raise EOFError("tmol worker exited unexpectedly (EOF)")
                buf.extend(ch)
                if ch == b"\n":
                    return bytes(buf)

    def _send_once(self, payload, timeout):
        if str(payload.get("device") or "").strip().lower() != "cpu":
            cuda_mempool.trim_cuda_async_mempool()
        self._ensure_started()
        proc = self._proc
        req_bytes = (json.dumps(payload) + "\n").encode("utf-8")
        try:
            proc.stdin.write(req_bytes)
            proc.stdin.flush()
            raw_line = self._read_response_line(proc, timeout)
        except TimeoutError:
            self._cleanup_process(graceful=False)
            raise
        except (BrokenPipeError, EOFError, OSError) as exc:
            self._cleanup_process(graceful=False)
            raise exc

        resp = json.loads(raw_line.decode("utf-8"))
        if not isinstance(resp, dict):
            raise RuntimeError(f"Malformed tmol worker response: {resp!r}")
        return resp

    def _execute_single_rpc_locked(
        self, payload, eff_timeout, deadline, *, job_token=None, abort_event=None
    ):
        """Execute one RPC while holding ``self._lock`` (exact retry/timeout/abort semantics)."""
        if abort_event is not None and abort_event.is_set():
            raise _TmolWorkerAbortedError("tmol persistent worker request aborted while queued")
        with self._proc_lock:
            if self._shutdown_requested:
                raise _TmolWorkerAbortedError("tmol persistent worker is shutting down")
            self._active_job_token = job_token
            self._active_job_tokens = {job_token} if job_token is not None else set()
            start_gen = self._abort_gen
        try:
            last_exc = None
            for attempt in range(2):
                if abort_event is not None and abort_event.is_set():
                    raise _TmolWorkerAbortedError("tmol persistent worker aborted")
                rem_timeout = None
                if deadline is not None:
                    rem_timeout = deadline - time.monotonic()
                    if rem_timeout <= 0.0:
                        raise TimeoutError(
                            f"tmol persistent worker request exceeded timeout ({eff_timeout:.1f}s)"
                        )
                try:
                    resp = self._send_once(payload, rem_timeout)
                    break
                except TimeoutError:
                    # TimeoutError subclasses OSError in Python 3; fail immediately
                    # rather than waiting through a second full timeout.
                    raise
                except (BrokenPipeError, EOFError, OSError) as exc:
                    if self._abort_gen != start_gen or (
                        abort_event is not None and abort_event.is_set()
                    ):
                        raise _TmolWorkerAbortedError("tmol persistent worker aborted") from exc
                    last_exc = exc
                    if attempt == 0:
                        vprint(
                            f"[tmol-Worker] Restarting persistent worker after unexpected disconnect: {exc}"
                        )
                        continue
                    tail = self._stderr_tail()
                    detail = f"{exc}\n{tail}".strip() if tail else str(exc)
                    raise RuntimeError(f"tmol persistent worker failed: {detail}") from exc
            else:
                raise RuntimeError(f"tmol persistent worker failed: {last_exc}")
        finally:
            with self._proc_lock:
                self._active_job_token = None
                self._active_job_tokens.clear()

        if not resp.get("ok"):
            if logging.getLogger("functions").isEnabledFor(logging.DEBUG) and resp.get("traceback"):
                sys.stderr.write(resp["traceback"])
            raise RuntimeError(resp.get("error") or "tmol worker command failed")
        return resp["result"]

    def _execute_coalesced_batch_locked(self, batch):
        """Execute a coalesced multi-ticket batch while holding ``self._lock``.

        Falls back cleanly to per-ticket isolation if the merged RPC errors or if
        one member is aborted while siblings remain active.
        """
        active = []
        for ticket in batch:
            if self._shutdown_requested or (
                ticket.abort_event is not None and ticket.abort_event.is_set()
            ):
                ticket.error = _TmolWorkerAbortedError("tmol persistent worker request aborted")
                ticket.done_event.set()
            else:
                active.append(ticket)

        if not active:
            return
        if len(active) == 1:
            t0 = active[0]
            try:
                t0.result = self._execute_single_rpc_locked(
                    t0.payload,
                    t0.eff_timeout,
                    t0.deadline,
                    job_token=t0.job_token,
                    abort_event=t0.abort_event,
                )
            except BaseException as exc:
                t0.error = exc
            finally:
                t0.done_event.set()
            return

        cmd = active[0].payload["cmd"]
        merged_payload = _merge_coalesced_payloads(active)
        deadlines = [t.deadline for t in active if t.deadline is not None]
        batch_deadline = min(deadlines) if deadlines else None
        batch_eff_timeout = min(
            (t.eff_timeout for t in active if t.eff_timeout is not None),
            default=DEFAULT_TMOL_TIMEOUT_SECONDS,
        )

        with self._proc_lock:
            if self._shutdown_requested:
                for ticket in active:
                    ticket.error = _TmolWorkerAbortedError("tmol persistent worker is shutting down")
                    ticket.done_event.set()
                return
            self._active_job_token = active[0].job_token
            self._active_job_tokens = {
                t.job_token for t in active if t.job_token is not None
            }
            start_gen = self._abort_gen

        # Re-check abort events AFTER publishing _active_job_tokens so no abort
        # can slip between queue claim and subprocess dispatch.
        still_active = []
        for ticket in active:
            if ticket.abort_event is not None and ticket.abort_event.is_set():
                ticket.error = _TmolWorkerAbortedError("tmol persistent worker request aborted")
                ticket.done_event.set()
            else:
                still_active.append(ticket)
        if len(still_active) != len(active):
            with self._proc_lock:
                self._active_job_token = None
                self._active_job_tokens.clear()
            if still_active:
                self._execute_coalesced_batch_locked(still_active)
            return

        resp = None
        batch_timeout_exc = None
        needs_isolation = False
        try:
            for attempt in range(2):
                if any(t.abort_event is not None and t.abort_event.is_set() for t in active):
                    needs_isolation = True
                    break
                rem_timeout = None
                if batch_deadline is not None:
                    rem_timeout = batch_deadline - time.monotonic()
                    if rem_timeout <= 0.0:
                        batch_timeout_exc = TimeoutError(
                            f"tmol persistent worker coalesced request exceeded timeout ({batch_eff_timeout:.1f}s)"
                        )
                        break
                try:
                    resp = self._send_once(merged_payload, rem_timeout)
                    break
                except TimeoutError as exc:
                    batch_timeout_exc = exc
                    break
                except (BrokenPipeError, EOFError, OSError) as exc:
                    if self._abort_gen != start_gen or any(
                        t.abort_event is not None and t.abort_event.is_set() for t in active
                    ):
                        needs_isolation = True
                        break
                    if attempt == 0:
                        vprint(
                            f"[tmol-Worker] Restarting persistent worker after unexpected disconnect: {exc}"
                        )
                        continue
                    needs_isolation = True
                    break
        finally:
            with self._proc_lock:
                self._active_job_token = None
                self._active_job_tokens.clear()

        if batch_timeout_exc is not None:
            for ticket in active:
                ticket.error = batch_timeout_exc
                ticket.done_event.set()
            return

        if not needs_isolation and isinstance(resp, dict) and resp.get("ok"):
            try:
                per_ticket = _split_coalesced_result(
                    cmd, resp["result"], [t.n_poses for t in active]
                )
            except Exception as split_exc:
                vprint(
                    f"[tmol-Worker] WARN: Coalesced batch result split failed ({split_exc}); "
                    "isolating requests individually."
                )
                needs_isolation = True
            else:
                self._coalesced_batches += 1
                self._coalesced_requests += len(active)
                vprint(
                    f"[tmol-Worker] Coalesced {len(active)} {cmd} RPCs "
                    f"({sum(t.n_poses for t in active)} poses) in one PoseStack pass"
                )
                for ticket, sub_res in zip(active, per_ticket):
                    if ticket.abort_event is not None and ticket.abort_event.is_set():
                        ticket.error = _TmolWorkerAbortedError("tmol persistent worker aborted")
                    else:
                        ticket.result = sub_res
                    ticket.done_event.set()
                return

        if not needs_isolation and isinstance(resp, dict) and not resp.get("ok"):
            vprint(
                f"[tmol-Worker] WARN: Coalesced {cmd} batch ({len(active)} jobs) returned error "
                f"({resp.get('error')}); retrying non-aborted jobs individually for isolation."
            )

        # Resolve aborted members immediately so callers tearing down never wait on surviving siblings.
        survivors = []
        for ticket in active:
            if self._shutdown_requested or (
                ticket.abort_event is not None and ticket.abort_event.is_set()
            ):
                ticket.error = _TmolWorkerAbortedError("tmol persistent worker aborted")
                ticket.done_event.set()
            else:
                survivors.append(ticket)

        # Isolate surviving members solo so innocent siblings recover cleanly.
        for ticket in survivors:
            if self._shutdown_requested or (
                ticket.abort_event is not None and ticket.abort_event.is_set()
            ):
                ticket.error = _TmolWorkerAbortedError("tmol persistent worker aborted")
                ticket.done_event.set()
                continue
            try:
                ticket.result = self._execute_single_rpc_locked(
                    ticket.payload,
                    ticket.eff_timeout,
                    ticket.deadline,
                    job_token=ticket.job_token,
                    abort_event=ticket.abort_event,
                )
            except BaseException as exc:
                ticket.error = exc
            finally:
                ticket.done_event.set()

    def request(self, payload, timeout=None, *, job_token=None, abort_event=None):
        eff_timeout = _resolve_tmol_timeout(timeout)
        deadline = (time.monotonic() + eff_timeout) if eff_timeout is not None else None
        if abort_event is not None and abort_event.is_set():
            raise _TmolWorkerAbortedError("tmol persistent worker request aborted before lock")
        if self._shutdown_requested:
            raise _TmolWorkerAbortedError("tmol persistent worker is shutting down")

        ckey = _coalesce_compat_key(payload)
        n_poses = len(payload["inputs"]) if ckey is not None else 0
        max_poses = _resolve_tmol_coalesce_max_poses(payload) if ckey is not None else 0
        ticket = _PendingRpc(
            payload,
            eff_timeout=eff_timeout,
            deadline=deadline,
            job_token=job_token,
            abort_event=abort_event,
            coalesce_key=ckey,
            n_poses=n_poses,
            max_poses=max_poses,
        )

        leader_batch = None
        with self._queue_cond:
            self._pending_requests.append(ticket)
            while not ticket.claimed:
                if self._shutdown_requested or (
                    abort_event is not None and abort_event.is_set()
                ):
                    try:
                        self._pending_requests.remove(ticket)
                    except ValueError:
                        pass
                    self._queue_cond.notify_all()
                    raise _TmolWorkerAbortedError(
                        "tmol persistent worker request aborted while queued"
                    )
                if not self._busy and self._pending_requests and self._pending_requests[0] is ticket:
                    self._busy = True
                    self._pending_requests.popleft()
                    ticket.claimed = True
                    leader_batch = [ticket]
                    if ckey is not None and n_poses < max_poses:
                        total_poses = n_poses
                        seen_outs = set(payload.get("outputs") or ())
                        while self._pending_requests:
                            nxt = self._pending_requests[0]
                            if self._shutdown_requested or (
                                nxt.abort_event is not None and nxt.abort_event.is_set()
                            ):
                                self._pending_requests.popleft()
                                nxt.claimed = True
                                nxt.error = _TmolWorkerAbortedError(
                                    "tmol persistent worker request aborted while queued"
                                )
                                nxt.done_event.set()
                                continue
                            if (
                                nxt.coalesce_key != ckey
                                or (total_poses + nxt.n_poses) > max_poses
                            ):
                                break
                            nxt_outs = set(nxt.payload.get("outputs") or ())
                            if seen_outs & nxt_outs:
                                break
                            self._pending_requests.popleft()
                            nxt.claimed = True
                            leader_batch.append(nxt)
                            total_poses += nxt.n_poses
                            seen_outs.update(nxt_outs)
                    break

                wait_s = None
                if deadline is not None:
                    rem = deadline - time.monotonic()
                    if rem <= 0.0:
                        try:
                            self._pending_requests.remove(ticket)
                        except ValueError:
                            pass
                        self._queue_cond.notify_all()
                        raise TimeoutError(
                            f"Timed out waiting {eff_timeout:.1f}s for tmol persistent worker request lock"
                        )
                    wait_s = min(rem, 0.05) if abort_event is not None else rem
                elif abort_event is not None:
                    wait_s = 0.05
                self._queue_cond.wait(timeout=wait_s)

        if leader_batch is None:
            # Follower path: claimed into another leader's coalesced batch.
            while not ticket.done_event.is_set():
                rem = (deadline - time.monotonic()) if deadline is not None else None
                if rem is not None and rem <= 0.0:
                    raise TimeoutError(
                        f"tmol persistent worker request exceeded timeout ({eff_timeout:.1f}s)"
                    )
                wait_slice = min(rem, 0.1) if rem is not None else 0.1
                ticket.done_event.wait(timeout=wait_slice)
            if ticket.error is not None:
                raise ticket.error
            return ticket.result

        # Leader path: hold self._lock while running solo or coalesced batch RPC.
        lock_acquired = False
        try:
            if deadline is not None:
                rem = deadline - time.monotonic()
                if rem <= 0.0:
                    timeout_err = TimeoutError(
                        f"Timed out waiting {eff_timeout:.1f}s for tmol persistent worker request lock"
                    )
                    for member in leader_batch:
                        member.error = timeout_err
                        member.done_event.set()
                    raise timeout_err
                lock_acquired = self._lock.acquire(timeout=rem)
            else:
                lock_acquired = self._lock.acquire()
            if not lock_acquired:
                timeout_err = TimeoutError(
                    f"Timed out waiting {eff_timeout:.1f}s for tmol persistent worker request lock"
                )
                for member in leader_batch:
                    member.error = timeout_err
                    member.done_event.set()
                raise timeout_err

            if len(leader_batch) == 1:
                return self._execute_single_rpc_locked(
                    payload,
                    eff_timeout,
                    deadline,
                    job_token=job_token,
                    abort_event=abort_event,
                )

            self._execute_coalesced_batch_locked(leader_batch)
            if ticket.error is not None:
                raise ticket.error
            return ticket.result
        except BaseException as exc:
            for member in leader_batch[1:]:
                if not member.done_event.is_set():
                    member.error = exc
                    member.done_event.set()
            raise
        finally:
            if lock_acquired:
                self._lock.release()
            with self._queue_cond:
                self._busy = False
                self._queue_cond.notify_all()

    def warmup(self, payload=None, timeout=120.0):
        """Pre-warm the persistent worker once if it has not already started.

        Never spawns a second worker: if the worker is already alive (e.g. a real
        request ran first) or shutting down, returns immediately without sending a
        warmup RPC.
        """
        with self._lock:
            with self._proc_lock:
                if self._shutdown_requested:
                    return {"skipped": True, "reason": "shutdown"}
                if self._proc is not None and self._proc.poll() is None:
                    return {"skipped": True, "reason": "already_started", "pid": self._proc.pid}
                start_gen = self._abort_gen
                self._prewarming = True
            try:
                req = {"cmd": "warmup"}
                if payload:
                    req.update(payload)
                resp = self._send_once(req, timeout)
            except (BrokenPipeError, EOFError, OSError) as exc:
                if self._abort_gen != start_gen or self._shutdown_requested:
                    raise _TmolWorkerAbortedError("tmol persistent worker warmup aborted") from exc
                raise RuntimeError(f"tmol persistent worker warmup failed: {exc}") from exc
            finally:
                with self._proc_lock:
                    self._prewarming = False
                    should_clean = self._shutdown_requested
                if should_clean:
                    self._cleanup_process(graceful=False)

        if not resp.get("ok"):
            raise RuntimeError(resp.get("error") or "tmol worker warmup failed")
        return resp["result"]

    def terminate_now(self, *, expected_token=None):
        """Force-terminate and reap an in-flight worker subprocess without blocking on ``_lock``.

        When ``expected_token`` is supplied, only terminates if that exact request token
        currently owns (or participates in) the active RPC (preventing an aborted queued job
        from killing another job's active RPC). Always wakes queued waiters so aborted tickets
        exit promptly.
        """
        with self._proc_lock:
            if expected_token is not None and (
                self._active_job_token is not expected_token
                and expected_token not in self._active_job_tokens
            ):
                proc = None
            else:
                self._abort_gen += 1
                proc = self._proc
        with self._queue_cond:
            self._queue_cond.notify_all()
        if proc is None:
            return
        try:
            if proc.poll() is None:
                proc.terminate()
                try:
                    proc.wait(timeout=1.0)
                except subprocess.TimeoutExpired:
                    proc.kill()
                    proc.wait(timeout=1.0)
            else:
                proc.wait()
        except Exception:
            pass

    def shutdown_if_idle(self):
        """Gracefully stop this worker's subprocess only if completely idle.

        Leaves ``_shutdown_requested`` untouched so future ``tmol`` calls cleanly
        respawn a fresh subprocess on demand, and never disturbs an active RPC,
        queued request, or prewarm. Returns ``True`` iff an alive idle subprocess
        was stopped.
        """
        with self._queue_cond:
            if self._busy or self._pending_requests:
                return False
        if not self._lock.acquire(blocking=False):
            return False
        try:
            with self._proc_lock:
                if (
                    self._shutdown_requested
                    or self._prewarming
                    or self._active_job_token is not None
                    or self._active_job_tokens
                    or self._proc is None
                    or self._proc.poll() is not None
                ):
                    return False
            self._cleanup_process(graceful=True)
            return True
        finally:
            self._lock.release()

    def shutdown(self):
        with self._proc_lock:
            self._shutdown_requested = True
            was_prewarming = self._prewarming
            if was_prewarming:
                self._abort_gen += 1
                proc = self._proc
            else:
                proc = None
        with self._queue_cond:
            self._queue_cond.notify_all()
        if proc is not None:
            try:
                if proc.poll() is None:
                    proc.terminate()
                    try:
                        proc.wait(timeout=1.0)
                    except subprocess.TimeoutExpired:
                        proc.kill()
                        proc.wait(timeout=1.0)
                else:
                    proc.wait()
            except Exception:
                pass
        with self._lock:
            self._cleanup_process(graceful=not was_prewarming)


def _get_persistent_worker(python_exe):
    key = os.path.abspath(python_exe)
    with _PERSISTENT_WORKERS_LOCK:
        worker = _PERSISTENT_WORKERS.get(key)
        if worker is None:
            worker = _PersistentTmolWorker(key)
            _PERSISTENT_WORKERS[key] = worker
        return worker


def get_tmol_worker_pid():
    """Return PID of the active persistent tmol worker for ``resolve_tmol_python()``, if any."""
    key = os.path.abspath(resolve_tmol_python())
    with _PERSISTENT_WORKERS_LOCK:
        worker = _PERSISTENT_WORKERS.get(key)
        return worker.pid if worker is not None else None


def _abort_persistent_workers(workers=None, *, worker_keys=None, expected_token=None):
    """Force-terminate persistent tmol workers so interrupt teardown never hangs.

    When ``workers`` and/or ``worker_keys`` are supplied, terminates only those
    scoped workers and leaves unrelated registered workers untouched. When both
    are ``None``, terminates all registered persistent workers.
    """
    if workers is None and worker_keys is None:
        with _PERSISTENT_WORKERS_LOCK:
            targets = list(_PERSISTENT_WORKERS.values())
    else:
        targets = []
        if workers is not None:
            for worker in workers:
                if worker is not None and worker not in targets:
                    targets.append(worker)
        if worker_keys is not None:
            with _PERSISTENT_WORKERS_LOCK:
                for key in worker_keys:
                    if not key:
                        continue
                    worker = _PERSISTENT_WORKERS.get(os.path.abspath(key))
                    if worker is not None and worker not in targets:
                        targets.append(worker)
    for worker in targets:
        if expected_token is not None:
            term_fn = worker.terminate_now
            try:
                accepts_tok = "expected_token" in inspect.signature(term_fn).parameters
            except (TypeError, ValueError):
                accepts_tok = False
            if accepts_tok:
                term_fn(expected_token=expected_token)
            else:
                term_fn()
        else:
            worker.terminate_now()


def shutdown_idle_tmol_workers():
    """Gracefully stop idle persistent ``tmol`` subprocesses to reclaim GPU VRAM.

    Unlike :func:`shutdown_tmol_worker`, active or queued workers are left untouched
    and stopped workers stay registered so subsequent ``tmol`` requests respawn
    transparently. Returns the number of idle subprocesses stopped.
    """
    with _PERSISTENT_WORKERS_LOCK:
        workers = list(_PERSISTENT_WORKERS.values())
    stopped = 0
    for worker in workers:
        try:
            if worker.shutdown_if_idle():
                stopped += 1
        except Exception:
            continue
    return stopped


def shutdown_tmol_worker():
    """Gracefully stop any active persistent tmol worker subprocesses."""
    with _PERSISTENT_WORKERS_LOCK:
        workers = list(_PERSISTENT_WORKERS.values())
        _PERSISTENT_WORKERS.clear()
    for worker in workers:
        worker.shutdown()


atexit.register(shutdown_tmol_worker)


def _env_truthy(name):
    return os.environ.get(name, "").strip().lower() in ("1", "true", "yes", "on")


def _tmol_no_fallback_enabled():
    return _env_truthy("BINDCRAFT_TMOL_NO_FALLBACK") or _env_truthy("BINDCRAFT_STRICT_BACKEND")


def tmol_fused_relax_score_enabled():
    """Return True when fused ``relax_and_score[_batch]`` RPC is enabled (default True)."""
    raw = os.environ.get("FREEBINDCRAFT_TMOL_FUSED_RELAX_SCORE", "1").strip().lower()
    return raw not in ("0", "false", "off", "no", "disabled")


_tmol_fused_relax_score_enabled = tmol_fused_relax_score_enabled


def _resolve_tmol_device(device=None):
    spec = device if device is not None else os.environ.get("BINDCRAFT_TMOL_DEVICE", "").strip() or None
    if spec is None:
        return "cpu" if _is_tpu_backend() else None
    normalized = str(spec).strip().lower()
    if normalized not in ("auto", "cuda", "cpu"):
        raise ValueError(f"Unsupported tmol device specification: {spec!r}")
    return normalized


def _openmm_fallback_allowed(fallback_to_openmm=None) -> bool:
    """Return True only when OpenMM fallback is both allowed by policy and actually installed."""
    if _is_tpu_backend() or not getattr(alt, "_HAS_OPENMM", True):
        return False
    return (not _tmol_no_fallback_enabled()) if fallback_to_openmm is None else bool(fallback_to_openmm)


def _resolve_tmol_timeout(timeout=None):
    if timeout is None:
        raw = os.environ.get("BINDCRAFT_TMOL_TIMEOUT_SECONDS", "").strip()
        if not raw:
            return DEFAULT_TMOL_TIMEOUT_SECONDS
        try:
            value = float(raw)
        except ValueError as exc:
            raise ValueError(f"Invalid BINDCRAFT_TMOL_TIMEOUT_SECONDS={raw!r}") from exc
    else:
        value = float(timeout)
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"tmol timeout must be a positive finite number, got {value!r}")
    return value


def _verify_tmol_device(meta, requested_device):
    if requested_device in ("cuda", "cpu") and isinstance(meta, dict):
        reported = str(meta.get("device") or "").strip().lower()
        if reported != requested_device:
            raise RuntimeError(
                f"tmol worker executed on device={reported!r}, expected {requested_device!r}"
            )


def _use_persistent_worker(persistent=None):
    if persistent is not None:
        return bool(persistent)
    env_val = os.environ.get("BINDCRAFT_TMOL_PERSISTENT", "1").strip().lower()
    return env_val not in ("0", "false", "off", "no")


def _payload_to_cli_args(command, payload):
    if command == "relax":
        args = [
            "relax",
            "--input",
            payload["input"],
            "--output",
            payload["output"],
            "--num-repeats",
            str(int(payload.get("num_repeats", 1))),
            "--constraint-weight",
            str(float(payload.get("constraint_weight", 1.0))),
        ]
        if not payload.get("constrain_coords", True):
            args.append("--no-constrain-coords")
        if payload.get("device") is not None:
            args.extend(["--device", str(payload["device"])])
        if payload.get("mps_offload") is False:
            args.append("--no-mps-offload")
        if payload.get("verbose"):
            args.append("--verbose")
        return args
    if command == "relax_batch":
        args = [
            "relax-batch",
            "--inputs",
            *[str(p) for p in payload["inputs"]],
            "--outputs",
            *[str(p) for p in payload["outputs"]],
            "--num-repeats",
            str(int(payload.get("num_repeats", 1))),
            "--constraint-weight",
            str(float(payload.get("constraint_weight", 1.0))),
        ]
        if not payload.get("constrain_coords", True):
            args.append("--no-constrain-coords")
        if payload.get("device") is not None:
            args.extend(["--device", str(payload["device"])])
        if payload.get("mps_offload") is False:
            args.append("--no-mps-offload")
        if payload.get("max_batch_size") is not None:
            args.extend(["--max-batch-size", str(int(payload["max_batch_size"]))])
        if payload.get("verbose"):
            args.append("--verbose")
        return args
    if command == "score":
        args = [
            "score",
            "--input",
            payload["input"],
            "--binder-chain",
            str(payload.get("binder_chain", "B")),
            "--target-chain",
            str(payload.get("target_chain", "A")),
            "--hbond-cutoff",
            str(float(payload.get("hbond_cutoff", -0.1))),
            "--seed",
            str(int(payload.get("seed", 0))),
        ]
        if not payload.get("pack_separated", True):
            args.append("--no-pack-separated")
        if payload.get("device") is not None:
            args.extend(["--device", str(payload["device"])])
        if payload.get("mps_offload") is False:
            args.append("--no-mps-offload")
        return args
    if command == "score_batch":
        args = [
            "score-batch",
            "--inputs",
            *[str(p) for p in payload["inputs"]],
            "--binder-chain",
            str(payload.get("binder_chain", "B")),
            "--target-chain",
            str(payload.get("target_chain", "A")),
            "--hbond-cutoff",
            str(float(payload.get("hbond_cutoff", -0.1))),
            "--seed",
            str(int(payload.get("seed", 0))),
            "--max-batch-size",
            str(int(payload.get("max_batch_size", DEFAULT_TMOL_SCORE_BATCH_SIZE))),
        ]
        if not payload.get("pack_separated", True):
            args.append("--no-pack-separated")
        if payload.get("device") is not None:
            args.extend(["--device", str(payload["device"])])
        if payload.get("mps_offload") is False:
            args.append("--no-mps-offload")
        return args
    if command == "check":
        args = ["check"]
        if payload.get("pdb") is not None:
            args.extend(["--pdb", str(payload["pdb"])])
        if payload.get("device") is not None:
            args.extend(["--device", str(payload["device"])])
        return args
    if command == "relax_and_score":
        args = [
            "relax-and-score",
            "--input",
            payload["input"],
            "--output",
            payload["output"],
            "--num-repeats",
            str(int(payload.get("num_repeats", 1))),
            "--constraint-weight",
            str(float(payload.get("constraint_weight", 1.0))),
            "--binder-chain",
            str(payload.get("binder_chain", "B")),
            "--target-chain",
            str(payload.get("target_chain", "A")),
            "--hbond-cutoff",
            str(float(payload.get("hbond_cutoff", -0.1))),
            "--seed",
            str(int(payload.get("seed", 0))),
        ]
        if not payload.get("constrain_coords", True):
            args.append("--no-constrain-coords")
        if not payload.get("pack_separated", True):
            args.append("--no-pack-separated")
        if payload.get("align_to_input"):
            args.append("--align-to-input")
        if payload.get("round_pdb_coords") is False:
            args.append("--no-round-pdb-coords")
        if payload.get("device") is not None:
            args.extend(["--device", str(payload["device"])])
        if payload.get("mps_offload") is False:
            args.append("--no-mps-offload")
        if payload.get("verbose"):
            args.append("--verbose")
        return args
    if command == "relax_and_score_batch":
        args = [
            "relax-and-score-batch",
            "--inputs",
            *[str(p) for p in payload["inputs"]],
            "--outputs",
            *[str(p) for p in payload["outputs"]],
            "--num-repeats",
            str(int(payload.get("num_repeats", 1))),
            "--constraint-weight",
            str(float(payload.get("constraint_weight", 1.0))),
            "--binder-chain",
            str(payload.get("binder_chain", "B")),
            "--target-chain",
            str(payload.get("target_chain", "A")),
            "--hbond-cutoff",
            str(float(payload.get("hbond_cutoff", -0.1))),
            "--seed",
            str(int(payload.get("seed", 0))),
            "--score-max-batch-size",
            str(int(payload.get("score_max_batch_size", DEFAULT_TMOL_SCORE_BATCH_SIZE))),
        ]
        if not payload.get("constrain_coords", True):
            args.append("--no-constrain-coords")
        if not payload.get("pack_separated", True):
            args.append("--no-pack-separated")
        if payload.get("align_to_input"):
            args.append("--align-to-input")
        if payload.get("round_pdb_coords") is False:
            args.append("--no-round-pdb-coords")
        if payload.get("device") is not None:
            args.extend(["--device", str(payload["device"])])
        if payload.get("mps_offload") is False:
            args.append("--no-mps-offload")
        if payload.get("max_batch_size") is not None:
            args.extend(["--max-batch-size", str(int(payload["max_batch_size"]))])
        if payload.get("verbose"):
            args.append("--verbose")
        return args
    raise ValueError(f"Unknown worker command: {command!r}")


def _invoke_tmol_worker(command, payload, timeout=None, persistent=None):
    """Run ``command`` in either a persistent daemon worker or a one-shot subprocess."""
    resolved_timeout = _resolve_tmol_timeout(timeout)
    python_exe = resolve_tmol_python()
    if _use_persistent_worker(persistent):
        worker = _get_persistent_worker(python_exe)
        tracker = getattr(_ASYNC_TMOL_JOB_TLS, "tracker", None)
        job_token = getattr(tracker, "job_token", None) if tracker is not None else None
        abort_ev = getattr(tracker, "abort_event", None) if tracker is not None else None
        if tracker is not None:
            tracker.bind(worker)
        try:
            return worker.request(
                {"cmd": command, **payload},
                timeout=resolved_timeout,
                job_token=job_token,
                abort_event=abort_ev,
            )
        except TypeError:
            return worker.request({"cmd": command, **payload}, timeout=resolved_timeout)
    return _run_tmol_worker_subprocess(
        _payload_to_cli_args(command, payload),
        tmol_python=python_exe,
        timeout=resolved_timeout,
    )


def _is_executable_file(path):
    return bool(path) and os.path.isfile(path) and os.access(path, os.X_OK)


def resolve_tmol_python():
    """Return the Python interpreter path used to run tmol workers.

    Checks ``TMOL_PYTHON`` first, then ``$CONDA_PREFIX/tmol-venv/bin/python``
    (for Linux CUDA installs isolating PyTorch from JAX), and finally falls
    back to ``sys.executable``.
    """
    env_python = os.environ.get("TMOL_PYTHON", "").strip()
    if env_python and _is_executable_file(env_python):
        return env_python

    conda_prefix = os.environ.get("CONDA_PREFIX", "").strip()
    if conda_prefix:
        venv_python = os.path.join(conda_prefix, "tmol-venv", "bin", "python")
        if _is_executable_file(venv_python):
            return venv_python

    return sys.executable


def is_tmol_available(force_refresh=False):
    """Return True if ``tmol`` and ``torch`` are importable in ``resolve_tmol_python()``."""
    tmol_python = resolve_tmol_python()
    if not force_refresh and tmol_python in _TMOL_AVAILABILITY_CACHE:
        return _TMOL_AVAILABILITY_CACHE[tmol_python]

    available = False
    if os.path.abspath(tmol_python) == os.path.abspath(sys.executable):
        available = (
            importlib.util.find_spec("tmol") is not None
            and importlib.util.find_spec("torch") is not None
        )
    else:
        try:
            proc = subprocess.run(
                [
                    tmol_python,
                    "-c",
                    "import importlib.util, sys; "
                    "sys.exit(0 if (importlib.util.find_spec('tmol') "
                    "and importlib.util.find_spec('torch')) else 1)",
                ],
                capture_output=True,
                text=True,
                timeout=15,
            )
            available = proc.returncode == 0
        except Exception:
            available = False

    _TMOL_AVAILABILITY_CACHE[tmol_python] = available
    return available


def _tmol_worker_path():
    return str(pathlib.Path(__file__).resolve().with_name("tmol_worker.py"))


def _repo_root():
    return str(pathlib.Path(__file__).resolve().parents[1])


def _run_tmol_worker_subprocess(worker_args, tmol_python=None, timeout=None):
    """Execute ``functions/tmol_worker.py`` via ``resolve_tmol_python()`` and parse result JSON."""
    python_exe = tmol_python or resolve_tmol_python()
    worker = _tmol_worker_path()
    want_verbose = logging.getLogger("functions").isEnabledFor(logging.DEBUG)

    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tf:
        result_json_path = tf.name

    try:
        cmd = [python_exe, worker, *worker_args, "--result-json", result_json_path]
        cuda_mempool.trim_cuda_async_mempool()
        proc = subprocess.run(
            cmd,
            cwd=_repo_root(),
            capture_output=True,
            text=True,
            timeout=timeout,
        )
        if want_verbose:
            if proc.stdout:
                sys.stdout.write(proc.stdout)
            if proc.stderr:
                sys.stderr.write(proc.stderr)
        if proc.returncode != 0:
            err_detail = (proc.stderr or proc.stdout or "").strip()
            raise RuntimeError(
                f"tmol_worker exited with code {proc.returncode}: {err_detail}"
            )
        with open(result_json_path, "r", encoding="utf-8") as handle:
            return json.load(handle)
    finally:
        try:
            if os.path.isfile(result_json_path):
                os.remove(result_json_path)
        except Exception:
            pass


def _capture_residue_bfactors(pdb_file_path):
    """Record original per-residue B-factors (CA or first atom) keyed by (chain, residue_id)."""
    bfactors = {}
    has_ca = set()
    try:
        with open(pdb_file_path, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("ENDMDL"):
                    break
                if not line.startswith("ATOM  ") or len(line) < 66:
                    continue
                resname = line[17:20].strip()
                if resname not in _STANDARD_AA_3:
                    continue
                chain_id = line[21:22]
                resseq = int(line[22:26])
                icode = line[26:27]
                key = (chain_id, (" ", resseq, icode))
                atom_name = line[12:16].strip()
                if atom_name == "CA":
                    bfactors[key] = float(line[60:66])
                    has_ca.add(key)
                elif key not in has_ca and key not in bfactors:
                    bfactors[key] = float(line[60:66])
        if bfactors:
            return bfactors
    except Exception:
        bfactors = {}
    parser = PDBParser(QUIET=True)
    try:
        structure = parser.get_structure("original", pdb_file_path)
        for model in structure:
            for chain in model:
                for residue in chain:
                    if not Polypeptide.is_aa(residue, standard=True):
                        continue
                    atom = residue["CA"] if "CA" in residue else next(residue.get_atoms(), None)
                    if atom is not None:
                        bfactors[(chain.id, residue.id)] = float(atom.get_bfactor())
    except Exception:
        return {}
    return bfactors


def _fast_restore_bfactors_and_clean(pdb_file_path, bfactors):
    """Single-pass PDB clean + B-factor restore preserving coordinate columns byte-for-byte."""
    try:
        with open(pdb_file_path, "r", encoding="utf-8", errors="replace") as fh:
            lines = fh.readlines()
        out_lines = []
        for line in lines:
            if not line.startswith(_CLEAN_PDB_PREFIXES):
                continue
            if bfactors and line.startswith("ATOM  ") and len(line) >= 66:
                chain_id = line[21:22]
                resseq = int(line[22:26])
                icode = line[26:27]
                val = bfactors.get((chain_id, (" ", resseq, icode)))
                if val is not None:
                    bf_str = f"{val:6.2f}"
                    if len(bf_str) != 6:
                        raise ValueError(f"B-factor {val!r} overflows PDB width")
                    line = line[:60] + bf_str + line[66:]
            out_lines.append(line)
        with open(pdb_file_path, "w", encoding="utf-8") as fh:
            fh.writelines(out_lines)
        return True
    except Exception:
        return False


def _restore_residue_bfactors(pdb_file_path, bfactors):
    """Apply saved residue B-factors onto all atoms of matching residues in ``pdb_file_path``."""
    if not bfactors:
        return
    parser = PDBParser(QUIET=True)
    try:
        structure = parser.get_structure("relaxed", pdb_file_path)
        changed = False
        for model in structure:
            for chain in model:
                for residue in chain:
                    val = bfactors.get((chain.id, residue.id))
                    if val is not None:
                        for atom in residue:
                            atom.set_bfactor(val)
                        changed = True
        if changed:
            io = PDBIO()
            io.set_structure(structure)
            io.save(pdb_file_path)
    except Exception:
        pass


def _prepare_deconcat_pdb(pdb_file_path):
    """Split concatenated chain 'A' into target segments if BINDCRAFT env context requires it."""
    try:
        deconcat_tmp, new_chain_ids, _lengths = prepare_deconcatenated_pdb(
            pdb_file_path, source_chain_id="A"
        )
    except Exception as exc:
        vprint(f"[tmol-Relax] De-concatenation skipped: {exc}")
        return pdb_file_path, None, None
    if not deconcat_tmp or not new_chain_ids:
        return pdb_file_path, None, None
    return deconcat_tmp, deconcat_tmp, (new_chain_ids, "A")


def _prepare_single_relax_item(src_pdb, dst_pdb):
    """Prepare original B-factors, optional de-concatenation, and temp output path."""
    os.makedirs(os.path.dirname(dst_pdb) or ".", exist_ok=True)
    original_bfactors = _capture_residue_bfactors(src_pdb)
    work_in, deconcat_tmp, reconcat_spec = _prepare_deconcat_pdb(src_pdb)
    with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as tf_out:
        work_out = tf_out.name
    return {
        "src_pdb": src_pdb,
        "dst_pdb": dst_pdb,
        "basename": os.path.basename(src_pdb),
        "original_bfactors": original_bfactors,
        "work_in": work_in,
        "deconcat_tmp": deconcat_tmp,
        "reconcat_spec": reconcat_spec,
        "work_out": work_out,
    }


def _finalize_single_relax_item(item, *, already_aligned=False):
    """Validate, re-concatenate, align, restore B-factors, clean, and move relaxed PDB."""
    work_out = item["work_out"]
    if not work_out or not os.path.isfile(work_out) or os.path.getsize(work_out) == 0:
        raise RuntimeError(f"tmol relax produced empty output for {item['basename']}")

    reconcat_spec = item["reconcat_spec"]
    if reconcat_spec is not None:
        src_chains, dest_chain = reconcat_spec
        vprint(f"[tmol-Relax] Re-concatenating segments {src_chains} back into chain {dest_chain}")
        merge_chains_into_single(
            work_out, src_chains, dest_chain_id=dest_chain, output_path=work_out
        )

    if already_aligned:
        if not _fast_restore_bfactors_and_clean(work_out, item["original_bfactors"]):
            _restore_residue_bfactors(work_out, item["original_bfactors"])
            clean_pdb(work_out)
    else:
        biopython_align_all_ca(item["src_pdb"], work_out)
        if not _fast_restore_bfactors_and_clean(work_out, item["original_bfactors"]):
            _restore_residue_bfactors(work_out, item["original_bfactors"])
            clean_pdb(work_out)
    tracker = getattr(_ASYNC_TMOL_JOB_TLS, "tracker", None)
    publish_fence = getattr(tracker, "publish_fence", None) if tracker is not None else None
    if publish_fence is not None:
        def _publish_move():
            shutil.move(work_out, item["dst_pdb"])
            item["work_out"] = None

        publish_fence.publish(_publish_move, label=item["basename"])
    else:
        abort_ev = getattr(tracker, "abort_event", None) if tracker is not None else None
        if abort_ev is not None and abort_ev.is_set():
            raise _TmolWorkerAbortedError(
                f"tmol relax aborted before publishing {item['basename']}"
            )
        shutil.move(work_out, item["dst_pdb"])
        item["work_out"] = None


def _cleanup_relax_item(item):
    for tmp_file in (item.get("deconcat_tmp"), item.get("work_out")):
        try:
            if tmp_file and os.path.isfile(tmp_file):
                os.remove(tmp_file)
        except Exception:
            pass


def tmol_relax(
    pdb_file_path,
    output_pdb_path,
    use_subprocess=True,
    fallback_to_openmm=None,
    num_repeats=1,
    constrain_coords=True,
    constraint_weight=1.0,
    timeout=None,
    device=None,
    perf_report=None,
    persistent=None,
    mps_offload=None,
):
    """Relax a PDB structure with tmol FastRelax, aligning and preserving B-factors.

    Falls back to ``openmm_relax_subprocess`` / ``openmm_relax`` on failure when
    fallback is enabled (default unless ``BINDCRAFT_TMOL_NO_FALLBACK=1`` or
    ``BINDCRAFT_STRICT_BACKEND=1``).
    """
    active_scope = getattr(_ASYNC_TMOL_SCOPE_TLS, "scope", None)
    if active_scope is not None and active_scope.accepts_submission():
        return active_scope.submit_relax(
            [(os.path.abspath(pdb_file_path), os.path.abspath(output_pdb_path))],
            use_subprocess=use_subprocess,
            fallback_to_openmm=fallback_to_openmm,
            num_repeats=num_repeats,
            constrain_coords=constrain_coords,
            constraint_weight=constraint_weight,
            timeout=timeout,
            device=device,
            perf_report=perf_report,
            persistent=persistent,
            mps_offload=mps_offload,
        )

    t0 = time.time()
    allow_fallback = _openmm_fallback_allowed(fallback_to_openmm)
    resolved_device = _resolve_tmol_device(device)
    resolved_timeout = _resolve_tmol_timeout(timeout)
    basename = os.path.basename(pdb_file_path)
    src_pdb = os.path.abspath(pdb_file_path)
    dst_pdb = os.path.abspath(output_pdb_path)
    vprint(f"[tmol-Relax] Initiating tmol FastRelax for {basename} (subprocess={use_subprocess})")

    item = None
    try:
        item = _prepare_single_relax_item(src_pdb, dst_pdb)

        if use_subprocess:
            payload = {
                "input": item["work_in"],
                "output": item["work_out"],
                "num_repeats": int(num_repeats),
                "constrain_coords": bool(constrain_coords),
                "constraint_weight": float(constraint_weight),
                "device": resolved_device,
                "verbose": logging.getLogger("functions").isEnabledFor(logging.DEBUG),
            }
            if mps_offload is not None:
                payload["mps_offload"] = bool(mps_offload)
            meta = _invoke_tmol_worker("relax", payload, timeout=resolved_timeout, persistent=persistent)
        else:
            from . import tmol_worker

            meta = tmol_worker.run_tmol_relax(
                item["work_in"],
                item["work_out"],
                num_repeats=num_repeats,
                constrain_coords=constrain_coords,
                constraint_weight=constraint_weight,
                device=resolved_device,
                verbose=logging.getLogger("functions").isEnabledFor(logging.DEBUG),
                mps_offload=mps_offload,
            )

        _verify_tmol_device(meta, resolved_device)
        _finalize_single_relax_item(item)

        elapsed = time.time() - t0
        if isinstance(perf_report, dict):
            perf_report.update(meta)
            perf_report["total_seconds"] = elapsed
            perf_report["used_fallback"] = False
        vprint(
            f"[tmol-Relax] Completed {basename} in {elapsed:.2f}s "
            f"(device={meta.get('device')}, mps_offload={meta.get('mps_offload')}, "
            f"E={meta.get('initial_energy', 0):.1f}->{meta.get('final_energy', 0):.1f})"
        )
        return meta
    except _TmolWorkerAbortedError:
        raise
    except Exception as exc:
        if not allow_fallback:
            raise
        print(f"[tmol-Relax] WARN: tmol FastRelax failed for {basename} ({exc}); falling back to OpenMM relax.")
        if isinstance(perf_report, dict):
            perf_report["used_fallback"] = True
            perf_report["fallback_reason"] = str(exc)
        if use_subprocess:
            return alt.openmm_relax_subprocess(src_pdb, dst_pdb, use_gpu_relax=True)
        return alt.openmm_relax(src_pdb, dst_pdb, use_gpu_relax=True)
    finally:
        if item is not None:
            _cleanup_relax_item(item)


def tmol_relax_subprocess(pdb_file_path, output_pdb_path, **kwargs):
    """Run ``tmol_relax`` inside a fresh isolated worker subprocess."""
    kwargs.pop("use_subprocess", None)
    return tmol_relax(pdb_file_path, output_pdb_path, use_subprocess=True, **kwargs)


def tmol_relax_batch(
    pdb_pairs,
    use_subprocess=True,
    fallback_to_openmm=None,
    num_repeats=1,
    constrain_coords=True,
    constraint_weight=1.0,
    timeout=None,
    device=None,
    perf_report=None,
    persistent=None,
    mps_offload=None,
    max_batch_size=None,
):
    """Relax multiple ``(input_pdb, output_pdb)`` structures together in bounded PoseStack chunks.

    Falls back cleanly to sequential ``tmol_relax`` (which preserves per-structure
    OpenMM fallback if needed) when batch execution fails and fallback is enabled.
    """
    pairs = [(os.path.abspath(src), os.path.abspath(dst)) for src, dst in pdb_pairs]
    if not pairs:
        return {}
    if max_batch_size is not None and int(max_batch_size) < 1:
        raise ValueError(f"max_batch_size must be >= 1, got {max_batch_size!r}")
    active_scope = getattr(_ASYNC_TMOL_SCOPE_TLS, "scope", None)
    if active_scope is not None and active_scope.accepts_submission():
        return active_scope.submit_relax(
            pairs,
            use_subprocess=use_subprocess,
            fallback_to_openmm=fallback_to_openmm,
            num_repeats=num_repeats,
            constrain_coords=constrain_coords,
            constraint_weight=constraint_weight,
            timeout=timeout,
            device=device,
            perf_report=perf_report,
            persistent=persistent,
            mps_offload=mps_offload,
            max_batch_size=max_batch_size,
        )

    allow_openmm_fallback = _openmm_fallback_allowed(fallback_to_openmm)
    allow_batch_retry = (not _tmol_no_fallback_enabled()) if fallback_to_openmm is None else bool(fallback_to_openmm)
    resolved_device = _resolve_tmol_device(device)
    resolved_timeout = _resolve_tmol_timeout(timeout)
    if len(pairs) == 1:
        return tmol_relax(
            pairs[0][0],
            pairs[0][1],
            use_subprocess=use_subprocess,
            fallback_to_openmm=allow_openmm_fallback,
            num_repeats=num_repeats,
            constrain_coords=constrain_coords,
            constraint_weight=constraint_weight,
            timeout=resolved_timeout,
            device=resolved_device,
            perf_report=perf_report,
            persistent=persistent,
            mps_offload=mps_offload,
        )

    t0 = time.time()
    vprint(
        f"[tmol-RelaxBatch] Initiating batched tmol FastRelax for {len(pairs)} structures "
        f"(subprocess={use_subprocess})"
    )
    items = []
    published_any = False
    try:
        for src, dst in pairs:
            items.append(_prepare_single_relax_item(src, dst))
        inputs = [item["work_in"] for item in items]
        outputs = [item["work_out"] for item in items]

        if use_subprocess:
            payload = {
                "inputs": inputs,
                "outputs": outputs,
                "num_repeats": int(num_repeats),
                "constrain_coords": bool(constrain_coords),
                "constraint_weight": float(constraint_weight),
                "device": resolved_device,
                "verbose": logging.getLogger("functions").isEnabledFor(logging.DEBUG),
            }
            if mps_offload is not None:
                payload["mps_offload"] = bool(mps_offload)
            if max_batch_size is not None:
                payload["max_batch_size"] = int(max_batch_size)
            meta = _invoke_tmol_worker("relax_batch", payload, timeout=resolved_timeout, persistent=persistent)
        else:
            from . import tmol_worker

            meta = tmol_worker.run_tmol_relax_batch(
                inputs,
                outputs,
                num_repeats=num_repeats,
                constrain_coords=constrain_coords,
                constraint_weight=constraint_weight,
                device=resolved_device,
                verbose=logging.getLogger("functions").isEnabledFor(logging.DEBUG),
                mps_offload=mps_offload,
                max_batch_size=max_batch_size,
            )

        _verify_tmol_device(meta, resolved_device)
        for item in items:
            _finalize_single_relax_item(item)

        elapsed = time.time() - t0
        if isinstance(perf_report, dict):
            perf_report.update(meta)
            perf_report["total_seconds"] = elapsed
            perf_report["used_fallback"] = False
            perf_report["used_batch_fallback"] = False
        vprint(
            f"[tmol-RelaxBatch] Completed {len(pairs)} structures in {elapsed:.2f}s "
            f"(device={meta.get('device')}, mps_offload={meta.get('mps_offload')})"
        )
        return meta
    except _TmolWorkerAbortedError:
        for item in items:
            _cleanup_relax_item(item)
        items = []
        raise
    except Exception as exc:
        for item in items:
            _cleanup_relax_item(item)
        items = []
        if not allow_batch_retry:
            raise
        print(
            f"[tmol-RelaxBatch] WARN: batched tmol FastRelax failed ({exc}); "
            "falling back to per-structure relaxation."
        )
        if isinstance(perf_report, dict):
            perf_report["used_batch_fallback"] = True
            perf_report["batch_fallback_reason"] = str(exc)
        results = []
        for src, dst in pairs:
            results.append(
                tmol_relax(
                    src,
                    dst,
                    use_subprocess=use_subprocess,
                    fallback_to_openmm=allow_openmm_fallback,
                    num_repeats=num_repeats,
                    constrain_coords=constrain_coords,
                    constraint_weight=constraint_weight,
                    timeout=resolved_timeout,
                    device=resolved_device,
                    persistent=persistent,
                    mps_offload=mps_offload,
                )
            )
        return {"fallback_results": results}
    finally:
        for item in items:
            _cleanup_relax_item(item)


def tmol_relax_batch_subprocess(pdb_pairs, **kwargs):
    """Run ``tmol_relax_batch`` inside an isolated worker subprocess."""
    kwargs.pop("use_subprocess", None)
    return tmol_relax_batch(pdb_pairs, use_subprocess=True, **kwargs)


def _merge_tmol_score_result(interface_scores, tmol_res):
    """Merge ``tmol`` physics scores into ``pr_alternative_score_interface`` metrics in place."""
    raw_dSASA = interface_scores.get("interface_dSASA")
    interface_nres = int(interface_scores.get("interface_nres") or 0)

    raw_binder_score = tmol_res.get("binder_score")
    raw_interface_dG = tmol_res.get("interface_dG")
    binder_score = None if raw_binder_score is None else float(raw_binder_score)
    interface_dG = None if raw_interface_dG is None else float(raw_interface_dG)
    interface_hbonds = int(tmol_res["interface_interface_hbonds"])
    interface_unsats = int(tmol_res["interface_delta_unsat_hbonds"])

    if raw_dSASA is None or interface_dG is None:
        dG_sasa_ratio = None
    else:
        interface_dSASA = float(raw_dSASA)
        dG_sasa_ratio = (
            (round((interface_dG / interface_dSASA) * 100.0, 2) + 0.0)
            if interface_dSASA > 0.0
            else 0.0
        )
    hbond_pct = (
        (round((interface_hbonds / interface_nres) * 100.0, 2) + 0.0)
        if interface_nres > 0
        else None
    )
    unsat_pct = (
        (round((interface_unsats / interface_nres) * 100.0, 2) + 0.0)
        if interface_nres > 0
        else None
    )

    interface_scores["binder_score"] = (
        (round(binder_score, 2) + 0.0) if binder_score is not None else None
    )
    interface_scores["interface_dG"] = (
        (round(interface_dG, 2) + 0.0) if interface_dG is not None else None
    )
    interface_scores["interface_dG_SASA_ratio"] = dG_sasa_ratio
    interface_scores["interface_packstat"] = None
    interface_scores["interface_interface_hbonds"] = interface_hbonds
    interface_scores["interface_hbond_percentage"] = hbond_pct
    interface_scores["interface_delta_unsat_hbonds"] = interface_unsats
    interface_scores["interface_delta_unsat_hbonds_percentage"] = unsat_pct
    return interface_scores


def tmol_score_interface(
    pdb_file,
    binder_chain="B",
    target_chain="A",
    sasa_engine="auto",
    use_subprocess=True,
    fallback_to_alt=None,
    pack_separated=True,
    hbond_energy_cutoff=-0.1,
    timeout=None,
    device=None,
    seed=0,
    persistent=None,
    mps_offload=None,
):
    """Score interface using tmol physics where supported and pr_alternative_utils elsewhere.

    Computes ``binder_score``, separated ``interface_dG``, ``interface_dG_SASA_ratio``,
    ``interface_interface_hbonds`` / ``interface_hbond_percentage``, and ddG-style
    ``interface_delta_unsat_hbonds`` / ``interface_delta_unsat_hbonds_percentage``
    via ``tmol``. Emits ``interface_packstat = None`` (uncomputed without PyRosetta),
    and retains ``sc-rs`` shape complementarity, FreeSASA/Biopython SASA metrics,
    and Biopython interface residue lists from ``pr_alternative_score_interface``.
    """
    t0 = time.time()
    allow_fallback = (not _tmol_no_fallback_enabled()) if fallback_to_alt is None else bool(fallback_to_alt)
    resolved_device = _resolve_tmol_device(device)
    resolved_timeout = _resolve_tmol_timeout(timeout)
    basename = os.path.basename(pdb_file)
    vprint(f"[tmol-Score] Scoring {basename} (binder={binder_chain}, subprocess={use_subprocess})")

    deconcat_tmp = None
    src_pdb = os.path.abspath(pdb_file)
    if str(target_chain) == "A" and str(binder_chain) != "A":
        work_in, deconcat_tmp, _reconcat_spec = _prepare_deconcat_pdb(src_pdb)
    else:
        work_in = src_pdb

    try:
        if use_subprocess:
            payload = {
                "input": os.path.abspath(work_in),
                "binder_chain": str(binder_chain),
                "target_chain": str(target_chain),
                "pack_separated": bool(pack_separated),
                "hbond_cutoff": float(hbond_energy_cutoff),
                "device": resolved_device,
                "seed": int(seed),
            }
            if mps_offload is not None:
                payload["mps_offload"] = bool(mps_offload)

            # Overlap parent-process SASA/SC geometry scoring with the isolated tmol subprocess.
            worker_box = {}
            parent_tracker = getattr(_ASYNC_TMOL_JOB_TLS, "tracker", None)

            def _run_worker():
                prev_tracker = getattr(_ASYNC_TMOL_JOB_TLS, "tracker", None)
                _ASYNC_TMOL_JOB_TLS.tracker = parent_tracker
                try:
                    worker_box["result"] = _invoke_tmol_worker(
                        "score", payload, timeout=resolved_timeout, persistent=persistent
                    )
                except BaseException as exc:
                    worker_box["error"] = exc
                finally:
                    _ASYNC_TMOL_JOB_TLS.tracker = prev_tracker

            worker_thread = threading.Thread(
                target=_run_worker,
                name="tmol-score-ipc",
                daemon=True,
            )
            worker_thread.start()
            try:
                interface_scores, interface_AA, interface_residues_pdb_ids_str = (
                    alt.pr_alternative_score_interface(
                        pdb_file,
                        binder_chain=binder_chain,
                        target_chain=target_chain,
                        sasa_engine=sasa_engine,
                    )
                )
            finally:
                worker_thread.join()

            if "error" in worker_box:
                raise worker_box["error"]
            tmol_res = worker_box["result"]
        else:
            interface_scores, interface_AA, interface_residues_pdb_ids_str = (
                alt.pr_alternative_score_interface(
                    pdb_file,
                    binder_chain=binder_chain,
                    target_chain=target_chain,
                    sasa_engine=sasa_engine,
                )
            )
            from . import tmol_worker

            tmol_res = tmol_worker.run_tmol_score(
                work_in,
                binder_chain=binder_chain,
                target_chain=target_chain,
                pack_separated=pack_separated,
                hbond_energy_cutoff=hbond_energy_cutoff,
                device=resolved_device,
                seed=seed,
                mps_offload=mps_offload,
            )

        _verify_tmol_device(tmol_res, resolved_device)
        _merge_tmol_score_result(interface_scores, tmol_res)

        vprint(
            f"[tmol-Score] Completed {basename} in {time.time()-t0:.2f}s "
            f"(binder_score={interface_scores['binder_score']}, dG={interface_scores['interface_dG']}, "
            f"hbonds={interface_scores['interface_interface_hbonds']}, "
            f"unsats={interface_scores['interface_delta_unsat_hbonds']}, "
            f"mps_offload={tmol_res.get('mps_offload')})"
        )
        return interface_scores, interface_AA, interface_residues_pdb_ids_str
    except _TmolWorkerAbortedError:
        raise
    except Exception as exc:
        if not allow_fallback:
            raise
        if "interface_scores" not in locals():
            raise
        print(f"[tmol-Score] WARN: tmol scoring failed for {basename} ({exc}); falling back to alternative placeholders.")
        return interface_scores, interface_AA, interface_residues_pdb_ids_str
    finally:
        if deconcat_tmp and os.path.isfile(deconcat_tmp):
            try:
                os.remove(deconcat_tmp)
            except Exception:
                pass


def tmol_score_interface_subprocess(pdb_file, binder_chain="B", **kwargs):
    """Run ``tmol_score_interface`` using a fresh isolated worker subprocess."""
    kwargs.pop("use_subprocess", None)
    return tmol_score_interface(pdb_file, binder_chain=binder_chain, use_subprocess=True, **kwargs)


def _resolve_score_alt_threads(n_poses, alt_threads=None):
    """Resolve bounded thread count for parent FreeSASA/sc-rs scoring across poses.

    Reads ``FREEBINDCRAFT_SCORE_ALT_THREADS`` (OS-aware default when unset: ``4``
    on macOS for ``>= 2`` poses, ``1`` on Linux/other platforms to avoid Cython
    FreeSASA GIL contention; ``1`` always for single-pose calls), clamped to
    ``[1, max(1, n_poses)]``.
    """
    n = max(1, int(n_poses))
    if n <= 1:
        return 1
    if alt_threads is None:
        raw = os.environ.get("FREEBINDCRAFT_SCORE_ALT_THREADS", "").strip()
        if not raw:
            # macOS benefits from 4 threads overlapping Rust sc-rs subprocesses
            # (3.9-5.4x E2E); on Linux, Cython freesasa.calc holds the GIL so
            # serial (1) avoids thread contention (~10-15% faster, 2.8-3.3x E2E).
            val = DEFAULT_SCORE_ALT_THREADS if sys.platform == "darwin" else 1
        else:
            try:
                val = int(raw)
            except ValueError as exc:
                raise ValueError(
                    f"Invalid FREEBINDCRAFT_SCORE_ALT_THREADS={raw!r}; expected positive integer"
                ) from exc
    else:
        val = int(alt_threads)
    if val < 1:
        raise ValueError(f"alt_threads must be >= 1, got {val!r}")
    return min(val, n)


def _score_alt_interfaces_parallel(
    paths,
    *,
    binder_chain="B",
    target_chain="A",
    sasa_engine="auto",
    alt_threads=None,
):
    """Run ``pr_alternative_score_interface`` across ``paths`` with bounded concurrency.

    Preserves exact deterministic input-order outputs and exception propagation.
    Safe to run concurrently because ``pr_alternative_utils`` configures
    ``freesasa.setVerbosity(freesasa.nowarnings)`` once at import time and never
    mutates process-global ``stderr`` (fd 2).
    """
    n_workers = _resolve_score_alt_threads(len(paths), alt_threads=alt_threads)

    def _score_one(path):
        return alt.pr_alternative_score_interface(
            path,
            binder_chain=binder_chain,
            target_chain=target_chain,
            sasa_engine=sasa_engine,
        )

    if n_workers <= 1 or len(paths) <= 1:
        return [_score_one(p) for p in paths]

    with concurrent.futures.ThreadPoolExecutor(
        max_workers=n_workers,
        thread_name_prefix="tmol-alt-score",
    ) as pool:
        futures = [pool.submit(_score_one, p) for p in paths]
        try:
            return [fut.result() for fut in futures]
        except BaseException:
            for fut in futures:
                fut.cancel()
            raise


def tmol_score_interface_batch(
    pdb_files,
    binder_chain="B",
    target_chain="A",
    sasa_engine="auto",
    use_subprocess=True,
    fallback_to_alt=None,
    pack_separated=True,
    hbond_energy_cutoff=-0.1,
    timeout=None,
    device=None,
    seed=0,
    persistent=None,
    max_batch_size=DEFAULT_TMOL_SCORE_BATCH_SIZE,
    mps_offload=None,
    alt_threads=None,
):
    """Score multiple PDB interfaces together in bounded tmol PoseStack chunks.

    Returns a list of ``(interface_scores, interface_AA, interface_residues_pdb_ids_str)``
    tuples aligned 1-to-1 with ``pdb_files``. Parent-process FreeSASA/SC geometry
    calculations overlap with the isolated ``tmol_worker`` batch call when
    ``use_subprocess=True``, with cross-pose concurrency bounded by
    ``FREEBINDCRAFT_SCORE_ALT_THREADS`` (OS-aware default: ``4`` on macOS,
    ``1`` on Linux/other platforms).
    """
    paths = [os.path.abspath(p) for p in pdb_files]
    if not paths:
        return []
    if len(paths) == 1:
        return [
            tmol_score_interface(
                paths[0],
                binder_chain=binder_chain,
                target_chain=target_chain,
                sasa_engine=sasa_engine,
                use_subprocess=use_subprocess,
                fallback_to_alt=fallback_to_alt,
                pack_separated=pack_separated,
                hbond_energy_cutoff=hbond_energy_cutoff,
                timeout=timeout,
                device=device,
                seed=seed,
                persistent=persistent,
                mps_offload=mps_offload,
            )
        ]

    t0 = time.time()
    allow_fallback = (not _tmol_no_fallback_enabled()) if fallback_to_alt is None else bool(fallback_to_alt)
    resolved_device = _resolve_tmol_device(device)
    resolved_timeout = _resolve_tmol_timeout(timeout)
    chunk_limit = max(1, int(max_batch_size))
    vprint(
        f"[tmol-ScoreBatch] Scoring {len(paths)} structures "
        f"(binder={binder_chain}, max_batch_size={chunk_limit}, subprocess={use_subprocess})"
    )

    work_inputs = []
    deconcat_tmps = []
    alt_results = None
    try:
        for src_pdb in paths:
            if str(target_chain) == "A" and str(binder_chain) != "A":
                work_in, deconcat_tmp, _spec = _prepare_deconcat_pdb(src_pdb)
            else:
                work_in, deconcat_tmp = src_pdb, None
            work_inputs.append(os.path.abspath(work_in))
            if deconcat_tmp:
                deconcat_tmps.append(deconcat_tmp)

        if use_subprocess:
            payload = {
                "inputs": work_inputs,
                "binder_chain": str(binder_chain),
                "target_chain": str(target_chain),
                "pack_separated": bool(pack_separated),
                "hbond_cutoff": float(hbond_energy_cutoff),
                "device": resolved_device,
                "seed": int(seed),
                "max_batch_size": chunk_limit,
            }
            if mps_offload is not None:
                payload["mps_offload"] = bool(mps_offload)

            worker_box = {}
            parent_tracker = getattr(_ASYNC_TMOL_JOB_TLS, "tracker", None)

            def _run_worker():
                prev_tracker = getattr(_ASYNC_TMOL_JOB_TLS, "tracker", None)
                _ASYNC_TMOL_JOB_TLS.tracker = parent_tracker
                try:
                    worker_box["result"] = _invoke_tmol_worker(
                        "score_batch", payload, timeout=resolved_timeout, persistent=persistent
                    )
                except BaseException as exc:
                    worker_box["error"] = exc
                finally:
                    _ASYNC_TMOL_JOB_TLS.tracker = prev_tracker

            worker_thread = threading.Thread(
                target=_run_worker,
                name="tmol-score-batch-ipc",
                daemon=True,
            )
            worker_thread.start()
            try:
                alt_results = _score_alt_interfaces_parallel(
                    paths,
                    binder_chain=binder_chain,
                    target_chain=target_chain,
                    sasa_engine=sasa_engine,
                    alt_threads=alt_threads,
                )
            finally:
                worker_thread.join()

            if "error" in worker_box:
                raise worker_box["error"]
            batch_meta = worker_box["result"]
        else:
            alt_results = _score_alt_interfaces_parallel(
                paths,
                binder_chain=binder_chain,
                target_chain=target_chain,
                sasa_engine=sasa_engine,
                alt_threads=alt_threads,
            )
            from . import tmol_worker

            batch_meta = tmol_worker.run_tmol_score_batch(
                work_inputs,
                binder_chain=binder_chain,
                target_chain=target_chain,
                pack_separated=pack_separated,
                hbond_energy_cutoff=hbond_energy_cutoff,
                device=resolved_device,
                seed=seed,
                max_batch_size=chunk_limit,
                mps_offload=mps_offload,
            )

        _verify_tmol_device(batch_meta, resolved_device)
        tmol_items = batch_meta.get("results")
        if not isinstance(tmol_items, list) or len(tmol_items) != len(paths):
            raise RuntimeError(
                f"tmol score_batch returned {len(tmol_items) if isinstance(tmol_items, list) else type(tmol_items).__name__} "
                f"items for {len(paths)} inputs"
            )

        merged = []
        for (scores, iface_aa, iface_res), item_res in zip(alt_results, tmol_items):
            _verify_tmol_device(item_res, resolved_device)
            _merge_tmol_score_result(scores, item_res)
            merged.append((scores, iface_aa, iface_res))

        vprint(
            f"[tmol-ScoreBatch] Completed {len(paths)} structures in {time.time()-t0:.2f}s "
            f"(device={batch_meta.get('device')}, mps_offload={batch_meta.get('mps_offload')})"
        )
        return merged
    except _TmolWorkerAbortedError:
        raise
    except Exception as exc:
        if not allow_fallback:
            raise
        if alt_results is None:
            raise
        print(
            f"[tmol-ScoreBatch] WARN: batched tmol scoring failed ({exc}); "
            "falling back to per-structure scoring."
        )
        return [
            tmol_score_interface(
                p,
                binder_chain=binder_chain,
                target_chain=target_chain,
                sasa_engine=sasa_engine,
                use_subprocess=use_subprocess,
                fallback_to_alt=True,
                pack_separated=pack_separated,
                hbond_energy_cutoff=hbond_energy_cutoff,
                timeout=resolved_timeout,
                device=resolved_device,
                seed=seed,
                persistent=persistent,
                mps_offload=mps_offload,
            )
            for p in paths
        ]
    finally:
        for tmp_file in deconcat_tmps:
            if tmp_file and os.path.isfile(tmp_file):
                try:
                    os.remove(tmp_file)
                except Exception:
                    pass


def tmol_score_interface_batch_subprocess(pdb_files, binder_chain="B", **kwargs):
    """Run ``tmol_score_interface_batch`` inside an isolated worker subprocess."""
    kwargs.pop("use_subprocess", None)
    return tmol_score_interface_batch(
        pdb_files, binder_chain=binder_chain, use_subprocess=True, **kwargs
    )


def tmol_relax_and_score(
    pdb_file_path,
    output_pdb_path,
    *,
    binder_chain="B",
    target_chain="A",
    sasa_engine="auto",
    use_subprocess=True,
    fallback_to_openmm=None,
    fallback_to_alt=None,
    num_repeats=1,
    constrain_coords=True,
    constraint_weight=1.0,
    pack_separated=True,
    hbond_energy_cutoff=-0.1,
    timeout=None,
    device=None,
    seed=0,
    perf_report=None,
    persistent=None,
    mps_offload=None,
):
    """Fused single-structure tmol FastRelax + interface scoring in one worker RPC.

    Aligns to input CA coordinates and applies exact PDB ``%8.3f`` rounding inside
    the worker before writing ``output_pdb_path`` and scoring the in-memory
    ``PoseStack`` directly, eliminating a second RPC round-trip, disk re-read,
    PoseStack rebuild, and redundant Biopython PDB parse/write passes while
    preserving exact 0.00 REU score parity with the written PDB.
    """
    t0 = time.time()
    allow_relax_fallback = _openmm_fallback_allowed(fallback_to_openmm)
    allow_score_fallback = (
        (not _tmol_no_fallback_enabled())
        if fallback_to_alt is None
        else bool(fallback_to_alt)
    )
    resolved_device = _resolve_tmol_device(device)
    resolved_timeout = _resolve_tmol_timeout(timeout)
    src_pdb = os.path.abspath(pdb_file_path)
    dst_pdb = os.path.abspath(output_pdb_path)
    basename = os.path.basename(src_pdb)

    item = None
    published = False
    try:
        item = _prepare_single_relax_item(src_pdb, dst_pdb)
        # Multi-chain targets requiring post-relax chain re-concatenation must be scored
        # on the canonical post-chain-restore PDB rather than pre-restore worker chains.
        if item["reconcat_spec"] is not None:
            _cleanup_relax_item(item)
            item = None
            relax_meta = tmol_relax(
                src_pdb,
                dst_pdb,
                use_subprocess=use_subprocess,
                fallback_to_openmm=allow_relax_fallback,
                num_repeats=num_repeats,
                constrain_coords=constrain_coords,
                constraint_weight=constraint_weight,
                timeout=resolved_timeout,
                device=resolved_device,
                perf_report=perf_report,
                persistent=persistent,
                mps_offload=mps_offload,
            )
            score_tuple = tmol_score_interface(
                dst_pdb,
                binder_chain=binder_chain,
                target_chain=target_chain,
                sasa_engine=sasa_engine,
                use_subprocess=use_subprocess,
                fallback_to_alt=allow_score_fallback,
                pack_separated=pack_separated,
                hbond_energy_cutoff=hbond_energy_cutoff,
                timeout=resolved_timeout,
                device=resolved_device,
                seed=seed,
                persistent=persistent,
                mps_offload=mps_offload,
            )
            return relax_meta, score_tuple
        if use_subprocess:
            payload = {
                "input": item["work_in"],
                "output": item["work_out"],
                "num_repeats": int(num_repeats),
                "constrain_coords": bool(constrain_coords),
                "constraint_weight": float(constraint_weight),
                "binder_chain": str(binder_chain),
                "target_chain": str(target_chain),
                "pack_separated": bool(pack_separated),
                "hbond_cutoff": float(hbond_energy_cutoff),
                "seed": int(seed),
                "align_to_input": True,
                "round_pdb_coords": True,
                "device": resolved_device,
                "verbose": logging.getLogger("functions").isEnabledFor(logging.DEBUG),
            }
            if mps_offload is not None:
                payload["mps_offload"] = bool(mps_offload)
            fused = _invoke_tmol_worker(
                "relax_and_score", payload, timeout=resolved_timeout, persistent=persistent
            )
        else:
            from . import tmol_worker

            fused = tmol_worker.run_tmol_relax_and_score(
                item["work_in"],
                item["work_out"],
                num_repeats=num_repeats,
                constrain_coords=constrain_coords,
                constraint_weight=constraint_weight,
                binder_chain=binder_chain,
                target_chain=target_chain,
                pack_separated=pack_separated,
                hbond_energy_cutoff=hbond_energy_cutoff,
                seed=seed,
                align_to_input=True,
                round_pdb_coords=True,
                device=resolved_device,
                verbose=logging.getLogger("functions").isEnabledFor(logging.DEBUG),
                mps_offload=mps_offload,
            )

        _verify_tmol_device(fused, resolved_device)
        relax_meta = fused["relax"]
        tmol_score_res = fused["score"]
        _verify_tmol_device(relax_meta, resolved_device)
        _verify_tmol_device(tmol_score_res, resolved_device)

        _finalize_single_relax_item(item, already_aligned=bool(fused.get("aligned_to_input", True)))
        published = True
        t_alt0 = time.monotonic()
        interface_scores, interface_AA, interface_residues_pdb_ids_str = (
            alt.pr_alternative_score_interface(
                dst_pdb,
                binder_chain=binder_chain,
                target_chain=target_chain,
                sasa_engine=sasa_engine,
            )
        )
        alt_score_s = time.monotonic() - t_alt0
        _merge_tmol_score_result(interface_scores, tmol_score_res)

        elapsed = time.time() - t0
        worker_score_s = float(fused.get("score_seconds", 0.0))
        relax_meta = dict(relax_meta)
        relax_meta["tmol_score_seconds"] = worker_score_s
        relax_meta["alt_score_seconds"] = alt_score_s
        relax_meta["score_seconds"] = worker_score_s + alt_score_s
        if isinstance(perf_report, dict):
            perf_report.update(relax_meta)
            perf_report["total_seconds"] = elapsed
            perf_report["fused_relax_score"] = True
            perf_report["used_fallback"] = False
        vprint(
            f"[tmol-RelaxScore] Completed {basename} in {elapsed:.2f}s "
            f"(dG={interface_scores['interface_dG']}, binder_score={interface_scores['binder_score']})"
        )
        return relax_meta, (interface_scores, interface_AA, interface_residues_pdb_ids_str)
    except _TmolWorkerAbortedError:
        raise
    except Exception as exc:
        if item is not None:
            _cleanup_relax_item(item)
            item = None
        if published or not (allow_relax_fallback or allow_score_fallback):
            raise
        vprint(
            f"[tmol-RelaxScore] WARN: fused relax+score failed for {basename} ({exc}); "
            "falling back to separate relax + score."
        )
        relax_meta = tmol_relax(
            src_pdb,
            dst_pdb,
            use_subprocess=use_subprocess,
            fallback_to_openmm=allow_relax_fallback,
            num_repeats=num_repeats,
            constrain_coords=constrain_coords,
            constraint_weight=constraint_weight,
            timeout=resolved_timeout,
            device=resolved_device,
            perf_report=perf_report,
            persistent=persistent,
            mps_offload=mps_offload,
        )
        score_tuple = tmol_score_interface(
            dst_pdb,
            binder_chain=binder_chain,
            target_chain=target_chain,
            sasa_engine=sasa_engine,
            use_subprocess=use_subprocess,
            fallback_to_alt=allow_score_fallback,
            pack_separated=pack_separated,
            hbond_energy_cutoff=hbond_energy_cutoff,
            timeout=resolved_timeout,
            device=resolved_device,
            seed=seed,
            persistent=persistent,
            mps_offload=mps_offload,
        )
        return relax_meta, score_tuple
    finally:
        if item is not None:
            _cleanup_relax_item(item)


def tmol_relax_and_score_subprocess(pdb_file_path, output_pdb_path, **kwargs):
    """Run ``tmol_relax_and_score`` inside the isolated tmol worker subprocess."""
    kwargs.pop("use_subprocess", None)
    return tmol_relax_and_score(
        pdb_file_path, output_pdb_path, use_subprocess=True, **kwargs
    )


def tmol_relax_and_score_batch(
    pdb_pairs,
    *,
    binder_chain="B",
    target_chain="A",
    sasa_engine="auto",
    use_subprocess=True,
    fallback_to_openmm=None,
    fallback_to_alt=None,
    num_repeats=1,
    constrain_coords=True,
    constraint_weight=1.0,
    pack_separated=True,
    hbond_energy_cutoff=-0.1,
    timeout=None,
    device=None,
    seed=0,
    perf_report=None,
    persistent=None,
    mps_offload=None,
    max_batch_size=None,
    score_max_batch_size=DEFAULT_TMOL_SCORE_BATCH_SIZE,
    alt_threads=None,
):
    """Fused batched tmol FastRelax + interface scoring in one worker RPC."""
    pairs = [(os.path.abspath(src), os.path.abspath(dst)) for src, dst in pdb_pairs]
    if not pairs:
        return {}, []
    if max_batch_size is not None and int(max_batch_size) < 1:
        raise ValueError(f"max_batch_size must be >= 1, got {max_batch_size!r}")
    if len(pairs) == 1:
        r_meta, s_tup = tmol_relax_and_score(
            pairs[0][0],
            pairs[0][1],
            binder_chain=binder_chain,
            target_chain=target_chain,
            sasa_engine=sasa_engine,
            use_subprocess=use_subprocess,
            fallback_to_openmm=fallback_to_openmm,
            fallback_to_alt=fallback_to_alt,
            num_repeats=num_repeats,
            constrain_coords=constrain_coords,
            constraint_weight=constraint_weight,
            pack_separated=pack_separated,
            hbond_energy_cutoff=hbond_energy_cutoff,
            timeout=timeout,
            device=device,
            seed=seed,
            perf_report=perf_report,
            persistent=persistent,
            mps_offload=mps_offload,
        )
        return r_meta, [s_tup]

    t0 = time.time()
    allow_relax_fallback = _openmm_fallback_allowed(fallback_to_openmm)
    allow_score_fallback = (
        (not _tmol_no_fallback_enabled())
        if fallback_to_alt is None
        else bool(fallback_to_alt)
    )
    resolved_device = _resolve_tmol_device(device)
    resolved_timeout = _resolve_tmol_timeout(timeout)
    score_chunk_limit = max(1, int(score_max_batch_size))

    items = []
    published_any = False
    try:
        for src, dst in pairs:
            items.append(_prepare_single_relax_item(src, dst))
        if any(it["reconcat_spec"] is not None for it in items):
            for it in items:
                _cleanup_relax_item(it)
            items = []
            relax_meta = tmol_relax_batch(
                pairs,
                use_subprocess=use_subprocess,
                fallback_to_openmm=allow_relax_fallback,
                num_repeats=num_repeats,
                constrain_coords=constrain_coords,
                constraint_weight=constraint_weight,
                timeout=resolved_timeout,
                device=resolved_device,
                perf_report=perf_report,
                persistent=persistent,
                mps_offload=mps_offload,
                max_batch_size=max_batch_size,
            )
            dst_paths = [dst for _src, dst in pairs]
            score_list = tmol_score_interface_batch(
                dst_paths,
                binder_chain=binder_chain,
                target_chain=target_chain,
                sasa_engine=sasa_engine,
                use_subprocess=use_subprocess,
                fallback_to_alt=allow_score_fallback,
                pack_separated=pack_separated,
                hbond_energy_cutoff=hbond_energy_cutoff,
                timeout=resolved_timeout,
                device=resolved_device,
                seed=seed,
                persistent=persistent,
                max_batch_size=score_chunk_limit,
                mps_offload=mps_offload,
                alt_threads=alt_threads,
            )
            return relax_meta, score_list
        inputs = [item["work_in"] for item in items]
        outputs = [item["work_out"] for item in items]

        if use_subprocess:
            payload = {
                "inputs": inputs,
                "outputs": outputs,
                "num_repeats": int(num_repeats),
                "constrain_coords": bool(constrain_coords),
                "constraint_weight": float(constraint_weight),
                "binder_chain": str(binder_chain),
                "target_chain": str(target_chain),
                "pack_separated": bool(pack_separated),
                "hbond_cutoff": float(hbond_energy_cutoff),
                "seed": int(seed),
                "align_to_input": True,
                "round_pdb_coords": True,
                "device": resolved_device,
                "score_max_batch_size": score_chunk_limit,
                "verbose": logging.getLogger("functions").isEnabledFor(logging.DEBUG),
            }
            if mps_offload is not None:
                payload["mps_offload"] = bool(mps_offload)
            if max_batch_size is not None:
                payload["max_batch_size"] = int(max_batch_size)
            fused = _invoke_tmol_worker(
                "relax_and_score_batch",
                payload,
                timeout=resolved_timeout,
                persistent=persistent,
            )
        else:
            from . import tmol_worker

            fused = tmol_worker.run_tmol_relax_and_score_batch(
                inputs,
                outputs,
                num_repeats=num_repeats,
                constrain_coords=constrain_coords,
                constraint_weight=constraint_weight,
                binder_chain=binder_chain,
                target_chain=target_chain,
                pack_separated=pack_separated,
                hbond_energy_cutoff=hbond_energy_cutoff,
                seed=seed,
                align_to_input=True,
                round_pdb_coords=True,
                device=resolved_device,
                verbose=logging.getLogger("functions").isEnabledFor(logging.DEBUG),
                mps_offload=mps_offload,
                max_batch_size=max_batch_size,
                score_max_batch_size=score_chunk_limit,
            )

        _verify_tmol_device(fused, resolved_device)
        relax_meta = fused["relax"]
        score_meta = fused["score"]
        _verify_tmol_device(relax_meta, resolved_device)
        _verify_tmol_device(score_meta, resolved_device)
        tmol_items = score_meta.get("results")
        if not isinstance(tmol_items, list) or len(tmol_items) != len(pairs):
            raise RuntimeError(
                f"tmol relax_and_score_batch returned invalid score result count for {len(pairs)} inputs"
            )

        already_aligned = bool(fused.get("aligned_to_input", True))
        dst_paths = []
        for item in items:
            _finalize_single_relax_item(item, already_aligned=already_aligned)
            published_any = True
            dst_paths.append(item["dst_pdb"])

        t_alt0 = time.monotonic()
        alt_results = _score_alt_interfaces_parallel(
            dst_paths,
            binder_chain=binder_chain,
            target_chain=target_chain,
            sasa_engine=sasa_engine,
            alt_threads=alt_threads,
        )
        alt_score_s = time.monotonic() - t_alt0
        merged = []
        for (scores, iface_aa, iface_res), item_res in zip(alt_results, tmol_items):
            _verify_tmol_device(item_res, resolved_device)
            _merge_tmol_score_result(scores, item_res)
            merged.append((scores, iface_aa, iface_res))

        elapsed = time.time() - t0
        worker_score_s = float(fused.get("score_seconds", 0.0))
        relax_meta = dict(relax_meta)
        relax_meta["tmol_score_seconds"] = worker_score_s
        relax_meta["alt_score_seconds"] = alt_score_s
        relax_meta["score_seconds"] = worker_score_s + alt_score_s
        if isinstance(perf_report, dict):
            perf_report.update(relax_meta)
            perf_report["total_seconds"] = elapsed
            perf_report["fused_relax_score"] = True
            perf_report["used_fallback"] = False
        vprint(
            f"[tmol-RelaxScoreBatch] Completed {len(pairs)} structures in {elapsed:.2f}s "
            f"(device={fused.get('device')}, mps_offload={fused.get('mps_offload')})"
        )
        return relax_meta, merged
    except _TmolWorkerAbortedError:
        for item in items:
            _cleanup_relax_item(item)
        items = []
        raise
    except Exception as exc:
        for item in items:
            _cleanup_relax_item(item)
        items = []
        if published_any or not (allow_relax_fallback or allow_score_fallback):
            raise
        vprint(
            f"[tmol-RelaxScoreBatch] WARN: fused batch relax+score failed ({exc}); "
            "falling back to separate relax_batch + score_batch."
        )
        relax_meta = tmol_relax_batch(
            pairs,
            use_subprocess=use_subprocess,
            fallback_to_openmm=allow_relax_fallback,
            num_repeats=num_repeats,
            constrain_coords=constrain_coords,
            constraint_weight=constraint_weight,
            timeout=resolved_timeout,
            device=resolved_device,
            perf_report=perf_report,
            persistent=persistent,
            mps_offload=mps_offload,
            max_batch_size=max_batch_size,
        )
        dst_paths = [dst for _src, dst in pairs]
        score_list = tmol_score_interface_batch(
            dst_paths,
            binder_chain=binder_chain,
            target_chain=target_chain,
            sasa_engine=sasa_engine,
            use_subprocess=use_subprocess,
            fallback_to_alt=allow_score_fallback,
            pack_separated=pack_separated,
            hbond_energy_cutoff=hbond_energy_cutoff,
            timeout=resolved_timeout,
            device=resolved_device,
            seed=seed,
            persistent=persistent,
            max_batch_size=score_chunk_limit,
            mps_offload=mps_offload,
            alt_threads=alt_threads,
        )
        return relax_meta, score_list
    finally:
        for item in items:
            _cleanup_relax_item(item)


def tmol_relax_and_score_batch_subprocess(pdb_pairs, **kwargs):
    """Run ``tmol_relax_and_score_batch`` inside the isolated tmol worker subprocess."""
    kwargs.pop("use_subprocess", None)
    return tmol_relax_and_score_batch(pdb_pairs, use_subprocess=True, **kwargs)


_CANONICAL_TMOL_RELAX = tmol_relax
_CANONICAL_TMOL_RELAX_BATCH = tmol_relax_batch
_CANONICAL_TMOL_SCORE_INTERFACE = tmol_score_interface
_CANONICAL_TMOL_SCORE_INTERFACE_BATCH = tmol_score_interface_batch


def _is_apple_silicon():
    return sys.platform == "darwin" and platform.machine().lower() in ("arm64", "aarch64")


def _detect_workers_per_gpu():
    """Return active/configured workers sharing the current GPU (default 1)."""
    for env_key in (
        "BINDCRAFT_GPU_CO_TENANTS",
        "FREEBINDCRAFT_WORKERS_PER_GPU",
        "BINDCRAFT_WORKERS_PER_GPU",
    ):
        raw = os.environ.get(env_key, "").strip()
        if not raw or raw.lower() == "auto":
            continue
        try:
            parsed = int(raw)
        except ValueError:
            continue
        if parsed >= 1:
            return parsed
    return 1


def _reset_cuda_vram_cache():
    """Reset the process-cached CUDA total VRAM probe (primarily for tests)."""
    global _CACHED_CUDA_TOTAL_VRAM_GIB
    with _CUDA_VRAM_CACHE_LOCK:
        _CACHED_CUDA_TOTAL_VRAM_GIB = _CUDA_VRAM_CACHE_UNSET


def _select_cuda_nvidia_smi_target():
    """Return ``(enabled, gpu_selector)`` for ``nvidia-smi`` queries without importing torch."""
    cvd = os.environ.get("CUDA_VISIBLE_DEVICES", "").strip()
    if cvd:
        first_dev = cvd.split(",", 1)[0].strip()
        if first_dev.lower() in ("-1", "none", "void"):
            return False, ""
    else:
        first_dev = ""

    if shutil.which("nvidia-smi") is None:
        return False, ""

    gpu_sel = (
        os.environ.get("BINDCRAFT_WORKER_GPU_UUID", "").strip()
        or os.environ.get("BINDCRAFT_WORKER_GPU", "").strip()
    )
    if gpu_sel.lower().startswith("metal"):
        gpu_sel = ""
    if not gpu_sel:
        gpu_sel = first_dev
    return True, gpu_sel


def _probe_cuda_vram_gib():
    """Probe total VRAM (GiB) of the active CUDA GPU via ``nvidia-smi`` without importing torch."""
    ok, gpu_sel = _select_cuda_nvidia_smi_target()
    if not ok:
        return None
    cmd = ["nvidia-smi", "--query-gpu=memory.total", "--format=csv,noheader,nounits"]
    if gpu_sel:
        cmd.extend(["-i", gpu_sel])
    try:
        out = subprocess.check_output(
            cmd,
            text=True,
            timeout=5,
            stderr=subprocess.DEVNULL,
        ).strip()
        if out:
            first_field = out.splitlines()[0].split(",", 1)[0].strip()
            mib = float(first_field)
            if math.isfinite(mib) and mib > 0.0:
                return mib / 1024.0
    except Exception:
        return None
    return None


def _probe_cuda_free_vram_gib():
    """Probe live free VRAM (GiB) of the active CUDA GPU via ``nvidia-smi`` (uncached)."""
    ok, gpu_sel = _select_cuda_nvidia_smi_target()
    if not ok:
        return None
    cmd = ["nvidia-smi", "--query-gpu=memory.free", "--format=csv,noheader,nounits"]
    if gpu_sel:
        cmd.extend(["-i", gpu_sel])
    try:
        out = subprocess.check_output(
            cmd,
            text=True,
            timeout=5,
            stderr=subprocess.DEVNULL,
        ).strip()
        if out:
            first_field = out.splitlines()[0].split(",", 1)[0].strip()
            mib = float(first_field)
            if math.isfinite(mib) and mib >= 0.0:
                return mib / 1024.0
    except Exception:
        return None
    return None


def _query_cuda_vram_gib(*, force_refresh=False):
    """Return process-cached total VRAM (GiB) of the active CUDA GPU without importing torch."""
    global _CACHED_CUDA_TOTAL_VRAM_GIB
    if not force_refresh:
        cached = _CACHED_CUDA_TOTAL_VRAM_GIB
        if cached is not _CUDA_VRAM_CACHE_UNSET:
            return cached
    with _CUDA_VRAM_CACHE_LOCK:
        if not force_refresh and _CACHED_CUDA_TOTAL_VRAM_GIB is not _CUDA_VRAM_CACHE_UNSET:
            return _CACHED_CUDA_TOTAL_VRAM_GIB
        result = _probe_cuda_vram_gib()
        _CACHED_CUDA_TOTAL_VRAM_GIB = result
        return result


def _omm_cuda_context_active(relax_backend=None):
    """Return True when persistent ``omm-cuda`` relax context headroom (~0.5 GiB) applies."""
    if relax_backend is not None and str(relax_backend).strip().lower() == "omm-cuda":
        return True
    for env_key in (
        "BINDCRAFT_RELAX_BACKEND",
        "FREEBINDCRAFT_RELAX_BACKEND",
        "BINDCRAFT_TRAJECTORY_RELAX_BACKEND",
        "FREEBINDCRAFT_TRAJECTORY_RELAX_BACKEND",
    ):
        if os.environ.get(env_key, "").strip().lower() == "omm-cuda":
            return True
    return False


def _is_tpu_backend():
    """Return True on Cloud TPU hosts where ``tmol`` runs on CPU with zero TPU contention."""
    jax_mod = sys.modules.get("jax")
    if jax_mod is not None:
        try:
            # When JAX is already initialized, its active backend is authoritative
            # (never let stale TPU env vars misclassify live CUDA/Metal runs).
            return str(jax_mod.default_backend()).lower() == "tpu"
        except Exception:
            pass
    try:
        from . import tpu_env

        return bool(tpu_env.tpu_requested())
    except Exception:
        return False


def _is_nvidia_mps_active():
    """Return True when NVIDIA CUDA MPS packing is active (never True on Apple Silicon/TPU)."""
    if _is_apple_silicon() or _is_tpu_backend():
        return False
    try:
        from . import contracts

        return bool(contracts.is_nvidia_mps_active())
    except Exception:
        return bool(
            os.environ.get("CUDA_MPS_PIPE_DIRECTORY", "").strip()
            or os.environ.get("CUDA_MPS_LOG_DIRECTORY", "").strip()
        )


def async_tmol_enabled(
    *,
    workers_per_gpu=None,
    cuda_vram_gib=None,
    cuda_free_vram_gib=None,
    check_free_vram=False,
    relax_backend=None,
    extra_vram_headroom_gib=None,
    mps_active=None,
):
    """Return whether async ``tmol`` overlap should be enabled for the current runtime.

    Precedence:
    1. Explicit ``FREEBINDCRAFT_ASYNC_TMOL=0/false/off`` disables async overlap.
    2. Positive NVIDIA MPS exclusion: disabled whenever NVIDIA CUDA MPS packing is active.
    3. Verified single-worker tenancy: disabled whenever ``workers_per_gpu != 1`` (even when
       ``FREEBINDCRAFT_ASYNC_TMOL=1`` is explicitly set).
    4. Enabled on Apple Silicon (proven 0 pageouts / contention).
    5. On CUDA, requires ``>= 40 GiB`` total VRAM (plus ``+0.5 GiB`` for ``omm-cuda``) and,
       when ``check_free_vram=True`` or ``cuda_free_vram_gib`` is provided, fresh live free
       VRAM headroom (``>= 3.0 GiB`` + ``omm-cuda`` headroom), failing closed unless
       ``FREEBINDCRAFT_ASYNC_TMOL_UNSAFE_OVERRIDE=1`` is explicitly opted into.
    """
    raw = os.environ.get("FREEBINDCRAFT_ASYNC_TMOL", "").strip().lower()
    if raw in ("0", "false", "off", "no", "disabled"):
        return False

    mps_on = _is_nvidia_mps_active() if mps_active is None else bool(mps_active)
    if mps_on:
        return False

    k_workers = _detect_workers_per_gpu() if workers_per_gpu is None else int(workers_per_gpu)
    if k_workers != 1:
        return False

    if _is_apple_silicon() or _is_tpu_backend():
        return True

    unsafe_override = (
        os.environ.get("FREEBINDCRAFT_ASYNC_TMOL_UNSAFE_OVERRIDE", "").strip().lower()
        in ("1", "true", "yes", "on")
    )
    if raw in ("1", "true", "yes", "on", "enabled") and unsafe_override:
        return True

    vram_gib = _query_cuda_vram_gib() if cuda_vram_gib is None else cuda_vram_gib
    if vram_gib is None:
        return False
    try:
        vram_val = float(vram_gib)
    except (TypeError, ValueError):
        return False
    if extra_vram_headroom_gib is None:
        headroom = CUDA_OMM_CONTEXT_HEADROOM_GIB if _omm_cuda_context_active(relax_backend) else 0.0
    else:
        headroom = max(0.0, float(extra_vram_headroom_gib))
    if not (math.isfinite(vram_val) and vram_val >= (CUDA_ASYNC_TMOL_MIN_VRAM_GIB + headroom)):
        return False

    if check_free_vram or cuda_free_vram_gib is not None:
        free_gib = _probe_cuda_free_vram_gib() if cuda_free_vram_gib is None else cuda_free_vram_gib
        if free_gib is None:
            return False
        try:
            free_val = float(free_gib)
        except (TypeError, ValueError):
            return False
        min_free = CUDA_CROSS_TRAJ_MIN_FREE_VRAM_GIB + headroom
        if not (math.isfinite(free_val) and free_val >= min_free):
            return False

    return True


def async_tmol_cross_traj_enabled(
    *,
    workers_per_gpu=None,
    cuda_vram_gib=None,
    cuda_free_vram_gib=None,
    relax_backend=None,
    mps_active=None,
):
    """Return whether bounded 1-deep cross-candidate / cross-trajectory async tmol overlap is enabled.

    Precedence:
    1. Explicit ``FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ=0/false/off`` disables overlap.
    2. Requires ``async_tmol_enabled(...)``, single-worker GPU residency
       (``workers_per_gpu == 1``), and NO active NVIDIA MPS daemon.
    3. On Apple Silicon, enabled (both auto and explicit ``1``).
    4. On CUDA, requires ``>= 40 GiB`` total VRAM and fresh live free VRAM headroom
       (``>= 3.0 GiB``, +0.5 GiB when ``omm-cuda`` is active) even when explicitly opted in.
    """
    raw = os.environ.get("FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ", "").strip().lower()
    if raw in ("0", "false", "off", "no", "disabled"):
        return False

    mps_on = _is_nvidia_mps_active() if mps_active is None else bool(mps_active)
    if mps_on:
        return False

    k_workers = _detect_workers_per_gpu() if workers_per_gpu is None else int(workers_per_gpu)
    if k_workers != 1:
        return False

    if not async_tmol_enabled(
        workers_per_gpu=k_workers,
        cuda_vram_gib=cuda_vram_gib,
        relax_backend=relax_backend,
        mps_active=mps_on,
    ):
        return False

    if _is_apple_silicon() or _is_tpu_backend():
        return True

    vram_gib = _query_cuda_vram_gib() if cuda_vram_gib is None else cuda_vram_gib
    if vram_gib is None:
        return False
    try:
        vram_val = float(vram_gib)
    except (TypeError, ValueError):
        return False
    headroom = CUDA_OMM_CONTEXT_HEADROOM_GIB if _omm_cuda_context_active(relax_backend) else 0.0
    if not (math.isfinite(vram_val) and vram_val >= (CUDA_ASYNC_TMOL_MIN_VRAM_GIB + headroom)):
        return False

    free_gib = _probe_cuda_free_vram_gib() if cuda_free_vram_gib is None else cuda_free_vram_gib
    if free_gib is None:
        return False
    try:
        free_val = float(free_gib)
    except (TypeError, ValueError):
        return False
    min_free = CUDA_CROSS_TRAJ_MIN_FREE_VRAM_GIB + headroom
    return math.isfinite(free_val) and free_val >= min_free


class AsyncTmolDrainQueue:
    """Bounded depth=K FIFO deferred finalization queue for async ``tmol`` relax+score jobs.

    Allows up to ``max_depth`` passing MPNN candidates (and optionally their enclosing
    trajectory finalizer across the trajectory N -> N+1 boundary) to finish ``tmol``
    in the background while AF2 runs on GPU, preserving strict FIFO CSV/log ordering,
    acceptance-limit parity, resource cleanup, and exception propagation.
    """

    def __init__(self, max_depth=None):
        if max_depth is None:
            max_depth = resolve_async_tmol_queue_depth()
        depth = int(max_depth)
        if depth < 1:
            raise ValueError(f"max_depth must be >= 1, got {max_depth!r}")
        self._max_depth = depth
        self._entries = collections.deque()

    @property
    def max_depth(self):
        return self._max_depth

    @property
    def pending_count(self):
        return len(self._entries)

    @property
    def has_pending(self):
        return bool(self._entries)

    @property
    def is_full(self):
        return len(self._entries) >= self._max_depth

    @property
    def has_trajectory_finalizer(self):
        return any(entry.get("traj_finalize_fn") is not None for entry in self._entries)

    def is_ready(self):
        """Return True when the oldest (FIFO head) pending entry has finished its background job."""
        if not self._entries:
            return False
        job = self._entries[0].get("job")
        return job is None or bool(job.done)

    def all_ready(self):
        """Return True when the queue is non-empty and every pending entry is ready."""
        if not self._entries:
            return False
        return all(
            (entry.get("job") is None or bool(entry["job"].done))
            for entry in self._entries
        )

    def defer(self, job, scope, finalize_fn, *, abort_fn=None):
        """Enqueue one in-flight candidate finalizer (strictly bounded by ``max_depth``)."""
        if len(self._entries) >= self._max_depth:
            raise RuntimeError(
                f"{type(self).__name__} is full (max_depth={self._max_depth}); "
                "drain() or abort() before calling defer()."
            )
        self._entries.append({
            "job": job,
            "scope": scope,
            "finalize_fn": finalize_fn,
            "abort_fn": abort_fn,
            "deferred_rejects": [],
            "traj_finalize_fn": None,
            "traj_abort_fn": None,
        })

    def append_deferred_reject(self, callback, *, abort_callback=None):
        """Queue a rejection-log callback strictly after the most recently deferred candidate."""
        if not self._entries:
            try:
                callback()
            except BaseException:
                if abort_callback is not None:
                    try:
                        abort_callback()
                    except Exception:
                        pass
                raise
            return
        self._entries[-1]["deferred_rejects"].append((callback, abort_callback))

    def attach_trajectory_finalizer(self, traj_finalize_fn, *, traj_abort_fn=None):
        """Attach trajectory finalization to the tail entry so it runs only after all candidates commit."""
        if not self._entries:
            raise RuntimeError(
                f"Cannot attach trajectory finalizer when {type(self).__name__} is empty"
            )
        self._entries[-1]["traj_finalize_fn"] = traj_finalize_fn
        self._entries[-1]["traj_abort_fn"] = traj_abort_fn

    @staticmethod
    def _pre_signal_abort(entries):
        """Signal abort on every queued job first so killing the active worker never spawns a new one."""
        for entry in entries:
            job = entry.get("job")
            if job is not None:
                req_abort = getattr(job, "request_abort", None)
                if callable(req_abort):
                    try:
                        req_abort()
                    except Exception:
                        pass

    def pre_signal_abort(self):
        """Non-blocking pre-signal of abort on every queued job before any scope tears down a worker."""
        if self._entries:
            self._pre_signal_abort(list(self._entries))

    @staticmethod
    def _abort_entry(
        entry,
        *,
        flushed_rejects=0,
        run_traj_abort=True,
        timeout=2.0,
        abort_scope=True,
    ):
        if abort_scope:
            scope = entry.get("scope")
            if scope is not None:
                try:
                    scope.cleanup(abort=True, timeout=timeout)
                except Exception:
                    pass
        for _cb, ab in entry["deferred_rejects"][flushed_rejects:]:
            if ab is not None:
                try:
                    ab()
                except Exception:
                    pass
        if entry["abort_fn"] is not None:
            try:
                entry["abort_fn"]()
            except Exception:
                pass
        if run_traj_abort and entry["traj_abort_fn"] is not None:
            try:
                entry["traj_abort_fn"]()
            except Exception:
                pass

    @staticmethod
    def _aggregate_results(results):
        if not results:
            return None
        if len(results) == 1:
            return results[0]
        total_acc = 0
        traj_done = False
        for res in results:
            if isinstance(res, dict):
                total_acc += int(res.get("accepted_delta", 0))
                if res.get("trajectory_done"):
                    traj_done = True
        out = {"accepted_delta": total_acc}
        if traj_done:
            out["trajectory_done"] = True
        return out

    def _drain_head_entry(self, *, run_traj_finalizer=True):
        entry = self._entries.popleft()
        flushed_rejects = 0
        try:
            res = entry["finalize_fn"]()
            for cb, _ab in entry["deferred_rejects"]:
                cb()
                flushed_rejects += 1
            if run_traj_finalizer and entry["traj_finalize_fn"] is not None:
                entry["traj_finalize_fn"]()
                if isinstance(res, dict):
                    res = dict(res)
                    res["trajectory_done"] = True
            return res
        except BaseException:
            remaining = list(self._entries)
            self._entries.clear()
            self._pre_signal_abort([entry] + remaining)
            self._abort_entry(
                entry,
                flushed_rejects=flushed_rejects,
                run_traj_abort=run_traj_finalizer,
                abort_scope=False,
            )
            for rem in remaining:
                self._abort_entry(rem, run_traj_abort=True, abort_scope=True)
            raise

    def drain_one(self, *, run_traj_finalizer=True):
        """Wait for only the oldest (FIFO head) pending candidate and return its result."""
        if not self._entries:
            return None
        return self._drain_head_entry(run_traj_finalizer=run_traj_finalizer)

    def drain(self, *, run_traj_finalizer=True):
        """Wait for all pending candidates in strict FIFO order, flush logs/CSV, and return aggregated result."""
        if not self._entries:
            return None
        results = []
        while self._entries:
            results.append(self._drain_head_entry(run_traj_finalizer=run_traj_finalizer))
        return self._aggregate_results(results)

    def drain_if_ready(self, *, run_traj_finalizer=True):
        """Non-blocking poll: drain all contiguous ready FIFO head entries immediately."""
        if not self.is_ready():
            return False, None
        results = []
        while self.is_ready():
            results.append(self._drain_head_entry(run_traj_finalizer=run_traj_finalizer))
        return True, self._aggregate_results(results)

    def abort(self, *, timeout=2.0):
        """Force-abort all pending background jobs and release their reservations/claims."""
        if not self._entries:
            return
        entries = list(self._entries)
        self._entries.clear()
        self._pre_signal_abort(entries)
        for entry in entries:
            self._abort_entry(entry, run_traj_abort=True, timeout=timeout, abort_scope=True)


class AsyncTmolDrainSlot(AsyncTmolDrainQueue):
    """Backward-compatible depth=1 specialization of :class:`AsyncTmolDrainQueue`."""

    def __init__(self, max_depth=1):
        super().__init__(max_depth=max_depth)


def tmol_prewarm_enabled(
    *,
    workers_per_gpu=None,
    cuda_vram_gib=None,
    cuda_free_vram_gib=None,
    relax_backend=None,
):
    """Return whether background pre-warming of the persistent ``tmol`` worker is enabled.

    Enabled when persistent workers are active and either ``BINDCRAFT_TMOL_PREWARM``
    explicitly opts in or (in ``auto`` mode) ``async_tmol_enabled(...)`` allows safe
    overlap alongside JAX AND sufficient live free VRAM headroom is available on CUDA
    (at least ``2.5 GiB`` + ``0.5 GiB`` when ``omm-cuda`` is active).
    """
    if not _use_persistent_worker():
        return False
    raw = os.environ.get("BINDCRAFT_TMOL_PREWARM", "").strip().lower()
    if raw in ("0", "false", "off", "no", "disabled"):
        return False
    if raw in ("1", "true", "yes", "on", "enabled"):
        return True
    if not async_tmol_enabled(
        workers_per_gpu=workers_per_gpu,
        cuda_vram_gib=cuda_vram_gib,
        relax_backend=relax_backend,
    ):
        return False
    if _is_apple_silicon():
        return True
    # Always verify live free VRAM headroom on CUDA whenever caller leaves free VRAM unspecified
    free_gib = _probe_cuda_free_vram_gib() if cuda_free_vram_gib is None else cuda_free_vram_gib
    if free_gib is None:
        return False
    try:
        free_val = float(free_gib)
    except (TypeError, ValueError):
        return False
    headroom = CUDA_OMM_CONTEXT_HEADROOM_GIB if _omm_cuda_context_active(relax_backend) else 0.0
    min_free = CUDA_TMOL_PREWARM_MIN_FREE_VRAM_GIB + headroom
    return math.isfinite(free_val) and free_val >= min_free


def start_tmol_worker_prewarm_async(
    *,
    device=None,
    mps_offload=None,
    timeout=120.0,
    force=False,
    relax_backend=None,
):
    """Asynchronously pre-warm the singleton persistent ``tmol`` worker subprocess.

    Intended to run during Trajectory 1 AF2 design when ``scoring_backend == 'tmol'``
    and trajectory relaxation uses an orthogonal engine (such as ``omm-cuda``), so
    ``traj_score_s`` hits a warm ``tmol`` worker instead of paying a cold start.

    Guaranteed single-spawn and idempotent per persistent worker: returns ``True``
    if a background warmup thread was launched, or ``False`` if skipped/already warm.
    """
    if not force and not tmol_prewarm_enabled(relax_backend=relax_backend):
        return False
    if not _use_persistent_worker():
        return False

    python_exe = os.path.abspath(resolve_tmol_python())
    worker = _get_persistent_worker(python_exe)
    with _TMOL_PREWARM_LOCK:
        if worker._shutdown_requested or worker._prewarm_dispatched or worker.pid is not None:
            return False
        worker._prewarm_dispatched = True

    resolved_device = _resolve_tmol_device(device)
    payload = {"device": resolved_device}
    if mps_offload is not None:
        payload["mps_offload"] = bool(mps_offload)

    def _run_prewarm():
        try:
            res = worker.warmup(payload, timeout=timeout)
            if isinstance(res, dict) and not res.get("skipped"):
                vprint(
                    f"[tmol-Prewarm] Persistent tmol worker warm "
                    f"(pid={res.get('pid')}, device={res.get('device')}, "
                    f"warmup={float(res.get('warmup_seconds', 0.0)):.2f}s)"
                )
        except Exception as exc:
            vprint(f"[tmol-Prewarm] Non-fatal background warmup did not complete: {exc}")

    thread = threading.Thread(
        target=_run_prewarm,
        name="tmol-prewarm",
        daemon=True,
    )
    thread.start()
    return True


def resolve_async_tmol_mps_offload():
    """Resolve MPS offload policy for ``tmol`` running concurrently with MetalJAX.

    Checks ``FREEBINDCRAFT_ASYNC_TMOL_MPS_OFFLOAD`` (``0/false/off`` -> CPU-only,
    ``1/true/on`` -> allow MPS offload, ``auto``/unset -> preserve native MPS offload).
    Empirical quiet M5 Max benchmarking showed forcing ``TMOL_MPS_OFFLOAD=0`` slows
    2-pose FastRelax by 1.68-1.79x (+47-61% total wall time), whereas native MPS
    offload achieves 0 pageouts, 0 governor stalls, and -8.8% to -9.0% wall-time gain
    overlapping MetalJAX ``predict_binder_alone``.
    """
    raw = os.environ.get("FREEBINDCRAFT_ASYNC_TMOL_MPS_OFFLOAD", "auto").strip().lower()
    if raw in ("0", "false", "off", "no"):
        return False
    if raw in ("1", "true", "on", "yes"):
        return True
    return None


class AsyncTmolJob:
    """Handle for an asynchronous background ``tmol`` relax (+ optional batch score) job."""

    def __init__(
        self,
        relax_pairs,
        future,
        cancel_score_event,
        timing_box,
        *,
        workers=None,
        worker_keys=None,
        _worker_tracker=None,
        abort_handler=None,
        abort_event=None,
        publish_lock=None,
        publish_fence=None,
    ):
        self.relax_pairs = list(relax_pairs)
        self._future = future
        self._cancel_score_event = cancel_score_event
        self._timing = timing_box
        self._joined = False
        self.wait_seconds = 0.0
        self._workers_lock = threading.Lock()
        self._workers = []
        self._worker_keys = set()
        self._worker_tracker = _worker_tracker
        self._abort_handler = abort_handler
        self._abort_event = abort_event
        if publish_fence is not None:
            self._publish_fence = publish_fence
            self._publish_lock = publish_fence.lock
        elif publish_lock is not None:
            self._publish_fence = _PublishRevocationFence(
                abort_event=abort_event, external_lock=publish_lock
            )
            self._publish_lock = publish_lock
        else:
            self._publish_fence = None
            self._publish_lock = None
        if workers is not None:
            for worker in workers:
                self.bind_worker(worker)
        if worker_keys is not None:
            for key in worker_keys:
                if key:
                    self._worker_keys.add(os.path.abspath(key))

    def bind_worker(self, worker):
        """Associate a specific ``_PersistentTmolWorker`` instance with this job."""
        if worker is None:
            return
        with self._workers_lock:
            if worker not in self._workers:
                self._workers.append(worker)

    def _abort_job_workers(self):
        """Force-terminate only the persistent worker(s) bound to this job.

        Returns ``False`` when a custom abort handler reports incomplete revocation
        (e.g. staged temp file unlink failed with ``EACCES``), ``True`` otherwise.
        """
        handler_ok = True
        if self._abort_handler is not None:
            try:
                res = self._abort_handler()
                if res is False:
                    handler_ok = False
            except Exception:
                handler_ok = False
        with self._workers_lock:
            bound_workers = list(self._workers)
            bound_keys = tuple(self._worker_keys)
        if self._worker_tracker is not None:
            for worker in self._worker_tracker.snapshot():
                if worker not in bound_workers:
                    bound_workers.append(worker)
        job_token = (
            getattr(self._worker_tracker, "job_token", None)
            if self._worker_tracker is not None
            else None
        )
        if bound_workers or bound_keys:
            _abort_persistent_workers(
                bound_workers,
                worker_keys=bound_keys,
                expected_token=job_token,
            )
        return handler_ok

    @property
    def relax_seconds(self):
        return float(self._timing.get("relax_seconds", 0.0))

    @property
    def score_seconds(self):
        return float(self._timing.get("score_seconds", 0.0))

    @property
    def dispatch_seconds(self):
        return float(self._timing.get("dispatch_seconds", 0.0))

    @property
    def done(self):
        return self._future.done()

    def cancel_pending_score(self):
        """Skip the optional post-relax scoring stage if relax has not finished yet."""
        self._cancel_score_event.set()

    def request_abort(self):
        """Non-blocking signal cancelling pending score and latching abort before teardown."""
        self.cancel_pending_score()
        if self._abort_event is not None:
            self._abort_event.set()
        self._future.cancel()

    def result(self, timeout=None):
        """Wait for the background tmol job and return ``{'relax_meta': ..., 'score_results': ...}``.

        Only marks ``_joined = True`` when the underlying future completes normally or
        raises its own exception — never on ``TimeoutError`` from waiting or an external
        ``KeyboardInterrupt``, so ``close()`` still cancels pending follow-up scoring.
        """
        t_wait = time.monotonic()
        try:
            res = self._future.result(timeout=timeout)
        except BaseException as exc:
            if not self._joined:
                self.wait_seconds += time.monotonic() - t_wait
                if self._future.done() and not self._future.cancelled():
                    try:
                        if self._future.exception(timeout=0) is exc:
                            self._joined = True
                    except Exception:
                        pass
            raise
        else:
            if not self._joined:
                self.wait_seconds += time.monotonic() - t_wait
                self._joined = True
            return res

    def close(self, *, abort=False, timeout=None):
        """Cancel pending scoring and finish or abort background work cleanly.

        When ``abort=True`` (e.g. ``SIGINT`` / ``KeyboardInterrupt`` teardown), cancels
        pending futures, terminates only the persistent ``tmol`` worker(s) bound to
        this job, and waits boundedly so shutdown never hangs indefinitely.

        When ``abort=False`` and ``timeout`` expires while the background future is
        still running, leaves ``_joined`` as ``False`` so a subsequent ``close()`` or
        ``close(abort=True)`` still joins or aborts the job cleanly.
        """
        if self._joined:
            return
        self.cancel_pending_score()
        self._future.cancel()
        if abort:
            wait_limit = 2.0 if timeout is None else max(0.0, float(timeout))
            if self._abort_event is not None:
                self._abort_event.set()
            fence_revoked = None
            if self._publish_fence is not None:
                fence_revoked = self._publish_fence.revoke(timeout=wait_limit)
            revoked_ok = self._abort_job_workers()
            try:
                self._future.result(timeout=wait_limit)
            except BaseException:
                pass
            if not self._future.done():
                # Re-run worker abort once in case a child was mid-spawn or revocation failed transiently.
                revoked_ok = self._abort_job_workers()
                retry_wait = min(0.5, wait_limit) if timeout is not None else 0.5
                if self._publish_fence is not None and not fence_revoked:
                    fence_revoked = self._publish_fence.revoke(timeout=retry_wait)
                try:
                    self._future.result(timeout=retry_wait)
                except BaseException:
                    pass
            publish_safe = self._future.done() or (fence_revoked is True)
            if not publish_safe and self._publish_fence is None and self._publish_lock is not None:
                lock_wait = min(0.05, wait_limit) if timeout is not None else 0.05
                acquired = self._publish_lock.acquire(timeout=lock_wait)
                if acquired:
                    self._publish_lock.release()
                    publish_safe = True
            # Only mark joined when the background future has genuinely completed.
            self._joined = bool(self._future.done())
            has_independent_revocation = (self._abort_handler is not None) and bool(revoked_ok)
            if not self._future.done() and not publish_safe and not has_independent_revocation:
                raise RuntimeError(
                    "Async relax abort incomplete: background publication is still possible "
                    "and staged output revocation failed."
                )
            return

        try:
            self._future.result(timeout=timeout)
        except (TimeoutError, concurrent.futures.TimeoutError):
            if self._future.done():
                self._joined = True
            return
        except Exception:
            if self._future.done():
                self._joined = True
        except BaseException:
            if self._abort_event is not None:
                self._abort_event.set()
            self._abort_job_workers()
            if self._future.done():
                self._joined = True
            raise
        else:
            self._joined = True


class AsyncTmolRelaxScope:
    """Thread-local context manager turning one ``tmol_relax[_batch]`` call asynchronous.

    Intended to wrap ``predict_binder_complex(...)`` so that once complex AF2 filters pass,
    ``pr_relax_batch`` dispatches ``tmol`` FastRelax (and optional batched interface scoring)
    to a background thread backed by the persistent ``tmol_worker`` subprocess, returning
    immediately so JAX can run the independent ``predict_binder_alone`` pass in parallel.
    """

    def __init__(self, *, enabled=True, mps_offload=None, score_after_relax=None):
        self.enabled = bool(enabled)
        self.mps_offload = mps_offload
        self.score_after_relax = dict(score_after_relax) if score_after_relax else None
        self.job = None
        self._prev_scope = None
        self._submitted = False
        self._executor = None

    def accepts_submission(self):
        return self.enabled and (not self._submitted)

    def submit_relax(self, pairs, **relax_kwargs):
        t_disp = time.monotonic()
        self._submitted = True
        relax_kwargs = dict(relax_kwargs)
        # Honor explicit per-call mps_offload (True/False) over the scope's default.
        caller_mps_offload = relax_kwargs.get("mps_offload")
        relax_kwargs["mps_offload"] = (
            self.mps_offload if caller_mps_offload is None else caller_mps_offload
        )
        score_cfg = self.score_after_relax
        cancel_score_event = threading.Event()
        abort_event = threading.Event()
        publish_fence = _PublishRevocationFence(abort_event=abort_event)
        timing_box = {}
        worker_tracker = _JobWorkerTracker(
            abort_event=abort_event, publish_fence=publish_fence
        )
        uses_persistent = (
            bool(relax_kwargs.get("use_subprocess", True))
            and _use_persistent_worker(relax_kwargs.get("persistent"))
        )
        initial_worker_keys = (
            (os.path.abspath(resolve_tmol_python()),) if uses_persistent else ()
        )

        def _worker_task():
            prev_tracker = getattr(_ASYNC_TMOL_JOB_TLS, "tracker", None)
            _ASYNC_TMOL_JOB_TLS.tracker = worker_tracker
            try:
                if abort_event.is_set():
                    raise _TmolWorkerAbortedError("tmol async job aborted before start")
                t_r0 = time.monotonic()
                can_fuse = (
                    score_cfg is not None
                    and not cancel_score_event.is_set()
                    and not abort_event.is_set()
                    and tmol_fused_relax_score_enabled()
                    and tmol_relax is _CANONICAL_TMOL_RELAX
                    and tmol_relax_batch is _CANONICAL_TMOL_RELAX_BATCH
                    and tmol_score_interface is _CANONICAL_TMOL_SCORE_INTERFACE
                    and tmol_score_interface_batch is _CANONICAL_TMOL_SCORE_INTERFACE_BATCH
                )
                if can_fuse:
                    relaxed_paths = [dst for _src, dst in pairs]
                    relax_meta, score_list = tmol_relax_and_score_batch(
                        pairs,
                        binder_chain=score_cfg.get("binder_chain", "B"),
                        target_chain=score_cfg.get("target_chain", "A"),
                        sasa_engine=score_cfg.get("sasa_engine", "auto"),
                        use_subprocess=relax_kwargs.get("use_subprocess", True),
                        fallback_to_openmm=relax_kwargs.get("fallback_to_openmm"),
                        fallback_to_alt=score_cfg.get("fallback_to_alt"),
                        num_repeats=relax_kwargs.get("num_repeats", 1),
                        constrain_coords=relax_kwargs.get("constrain_coords", True),
                        constraint_weight=relax_kwargs.get("constraint_weight", 1.0),
                        pack_separated=score_cfg.get("pack_separated", True),
                        hbond_energy_cutoff=score_cfg.get("hbond_energy_cutoff", -0.1),
                        timeout=relax_kwargs.get("timeout"),
                        device=relax_kwargs.get("device"),
                        seed=score_cfg.get("seed", 0),
                        perf_report=relax_kwargs.get("perf_report"),
                        persistent=relax_kwargs.get("persistent"),
                        mps_offload=relax_kwargs.get("mps_offload"),
                        max_batch_size=relax_kwargs.get("max_batch_size"),
                        score_max_batch_size=score_cfg.get(
                            "max_batch_size", DEFAULT_TMOL_SCORE_BATCH_SIZE
                        ),
                        alt_threads=score_cfg.get("alt_threads"),
                    )
                    total_bg = time.monotonic() - t_r0
                    r_sec = float(relax_meta.get("relax_seconds", 0.0)) if isinstance(relax_meta, dict) else 0.0
                    timing_box["relax_seconds"] = min(total_bg, max(0.0, r_sec))
                    if isinstance(relax_meta, dict) and "score_seconds" in relax_meta:
                        s_sec = float(relax_meta.get("score_seconds", 0.0))
                        timing_box["score_seconds"] = min(total_bg, max(0.0, s_sec))
                    else:
                        timing_box["score_seconds"] = max(0.0, total_bg - timing_box["relax_seconds"])
                    score_results = dict(zip(relaxed_paths, score_list))
                    return {"relax_meta": relax_meta, "score_results": score_results}

                if len(pairs) == 1:
                    src, dst = pairs[0]
                    scalar_kwargs = dict(relax_kwargs)
                    scalar_kwargs.pop("max_batch_size", None)
                    relax_meta = tmol_relax(src, dst, **scalar_kwargs)
                else:
                    relax_meta = tmol_relax_batch(pairs, **relax_kwargs)
                timing_box["relax_seconds"] = time.monotonic() - t_r0

                score_results = None
                if (
                    score_cfg is not None
                    and not cancel_score_event.is_set()
                    and not abort_event.is_set()
                ):
                    relaxed_paths = [dst for _src, dst in pairs]
                    t_s0 = time.monotonic()
                    score_list = tmol_score_interface_batch(
                        relaxed_paths,
                        binder_chain=score_cfg.get("binder_chain", "B"),
                        target_chain=score_cfg.get("target_chain", "A"),
                        sasa_engine=score_cfg.get("sasa_engine", "auto"),
                        use_subprocess=relax_kwargs.get("use_subprocess", True),
                        fallback_to_alt=score_cfg.get("fallback_to_alt"),
                        pack_separated=score_cfg.get("pack_separated", True),
                        hbond_energy_cutoff=score_cfg.get("hbond_energy_cutoff", -0.1),
                        timeout=relax_kwargs.get("timeout"),
                        device=relax_kwargs.get("device"),
                        seed=score_cfg.get("seed", 0),
                        persistent=relax_kwargs.get("persistent"),
                        max_batch_size=score_cfg.get(
                            "max_batch_size", DEFAULT_TMOL_SCORE_BATCH_SIZE
                        ),
                        mps_offload=self.mps_offload,
                        alt_threads=score_cfg.get("alt_threads"),
                    )
                    timing_box["score_seconds"] = time.monotonic() - t_s0
                    score_results = dict(zip(relaxed_paths, score_list))

                return {"relax_meta": relax_meta, "score_results": score_results}
            finally:
                _ASYNC_TMOL_JOB_TLS.tracker = prev_tracker

        self._executor = concurrent.futures.ThreadPoolExecutor(
            max_workers=1, thread_name_prefix="tmol-async"
        )
        future = self._executor.submit(_worker_task)
        timing_box["dispatch_seconds"] = time.monotonic() - t_disp
        self.job = AsyncTmolJob(
            pairs,
            future,
            cancel_score_event,
            timing_box,
            worker_keys=initial_worker_keys,
            _worker_tracker=worker_tracker,
            abort_event=abort_event,
            publish_fence=publish_fence,
        )
        return {"async_dispatched": True}

    def submit_custom_relax(
        self,
        pairs,
        *,
        relax_callable,
        abort_handler=None,
        publish_lock=None,
        relax_backend="custom",
        use_subprocess=True,
        timeout=None,
        device=None,
        persistent=None,
    ):
        """Run an orthogonal relax callable (e.g. ``omm-cuda``) + optional ``tmol`` batch score asynchronously."""
        t_disp = time.monotonic()
        self._submitted = True
        norm_pairs = [(os.path.abspath(src), os.path.abspath(dst)) for src, dst in pairs]
        score_cfg = self.score_after_relax
        cancel_score_event = threading.Event()
        abort_event = threading.Event()
        publish_fence = _PublishRevocationFence(
            abort_event=abort_event, external_lock=publish_lock
        )
        timing_box = {}
        worker_tracker = _JobWorkerTracker(
            abort_event=abort_event, publish_fence=publish_fence
        )
        uses_persistent_tmol = (
            score_cfg is not None
            and bool(use_subprocess)
            and _use_persistent_worker(persistent)
        )
        initial_worker_keys = (
            (os.path.abspath(resolve_tmol_python()),) if uses_persistent_tmol else ()
        )

        try:
            _sig = inspect.signature(relax_callable)
            _accepts_abort_check = (
                "abort_check" in _sig.parameters
                or any(
                    p.kind == inspect.Parameter.VAR_KEYWORD
                    for p in _sig.parameters.values()
                )
            )
        except (TypeError, ValueError):
            _accepts_abort_check = False

        def _worker_task():
            prev_tracker = getattr(_ASYNC_TMOL_JOB_TLS, "tracker", None)
            _ASYNC_TMOL_JOB_TLS.tracker = worker_tracker
            try:
                if abort_event.is_set():
                    raise _TmolWorkerAbortedError("async relax+score job aborted before start")
                t_r0 = time.monotonic()
                if _accepts_abort_check:
                    relax_meta = relax_callable(norm_pairs, abort_check=abort_event.is_set)
                else:
                    relax_meta = relax_callable(norm_pairs)
                timing_box["relax_seconds"] = time.monotonic() - t_r0

                score_results = None
                if (
                    score_cfg is not None
                    and not cancel_score_event.is_set()
                    and not abort_event.is_set()
                ):
                    relaxed_paths = [dst for _src, dst in norm_pairs]
                    t_s0 = time.monotonic()
                    score_list = tmol_score_interface_batch(
                        relaxed_paths,
                        binder_chain=score_cfg.get("binder_chain", "B"),
                        target_chain=score_cfg.get("target_chain", "A"),
                        sasa_engine=score_cfg.get("sasa_engine", "auto"),
                        use_subprocess=use_subprocess,
                        fallback_to_alt=score_cfg.get("fallback_to_alt"),
                        pack_separated=score_cfg.get("pack_separated", True),
                        hbond_energy_cutoff=score_cfg.get("hbond_energy_cutoff", -0.1),
                        timeout=timeout,
                        device=device,
                        seed=score_cfg.get("seed", 0),
                        persistent=persistent,
                        max_batch_size=score_cfg.get(
                            "max_batch_size", DEFAULT_TMOL_SCORE_BATCH_SIZE
                        ),
                        mps_offload=self.mps_offload,
                        alt_threads=score_cfg.get("alt_threads"),
                    )
                    timing_box["score_seconds"] = time.monotonic() - t_s0
                    score_results = dict(zip(relaxed_paths, score_list))

                return {
                    "relax_meta": relax_meta,
                    "score_results": score_results,
                    "relax_backend": relax_backend,
                }
            finally:
                _ASYNC_TMOL_JOB_TLS.tracker = prev_tracker

        self._executor = concurrent.futures.ThreadPoolExecutor(
            max_workers=1, thread_name_prefix=f"{relax_backend}-tmol-async"
        )
        future = self._executor.submit(_worker_task)
        timing_box["dispatch_seconds"] = time.monotonic() - t_disp
        self.job = AsyncTmolJob(
            norm_pairs,
            future,
            cancel_score_event,
            timing_box,
            worker_keys=initial_worker_keys,
            _worker_tracker=worker_tracker,
            abort_handler=abort_handler,
            abort_event=abort_event,
            publish_lock=publish_fence.lock,
            publish_fence=publish_fence,
        )
        return {"async_dispatched": True}

    def __enter__(self):
        if self.enabled:
            self._prev_scope = getattr(_ASYNC_TMOL_SCOPE_TLS, "scope", None)
            _ASYNC_TMOL_SCOPE_TLS.scope = self
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        if self.enabled:
            _ASYNC_TMOL_SCOPE_TLS.scope = self._prev_scope
        if exc_type is not None:
            is_base_abort = not issubclass(exc_type, Exception)
            self.cleanup(abort=is_base_abort)
        return False

    def cleanup(self, *, abort=None, timeout=None):
        """Join or abort any unjoined background job and shut down the single-worker executor."""
        if abort is None:
            active_exc = sys.exc_info()[0]
            abort = active_exc is not None and not issubclass(active_exc, Exception)
        interrupted = bool(abort)
        try:
            if self.job is not None:
                self.job.close(abort=interrupted, timeout=timeout)
        except BaseException:
            interrupted = True
            raise
        finally:
            if self._executor is not None:
                self._executor.shutdown(wait=not interrupted, cancel_futures=True)
                self._executor = None


def async_tmol_relax_scope(*, enabled=None, mps_offload=None, score_after_relax=None):
    """Create an ``AsyncTmolRelaxScope`` gated by ``FREEBINDCRAFT_ASYNC_TMOL``."""
    is_enabled = async_tmol_enabled() if enabled is None else bool(enabled)
    resolved_mps = resolve_async_tmol_mps_offload() if mps_offload is None else mps_offload
    return AsyncTmolRelaxScope(
        enabled=is_enabled,
        mps_offload=resolved_mps,
        score_after_relax=score_after_relax,
    )
