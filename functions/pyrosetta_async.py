# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Persistent spawned CPU worker pool for asynchronous PyRosetta relax and scoring.

Mirrors the battle-tested ``AsyncTmolRelaxScope`` / ``AsyncTmolDrainQueue`` contract
so PyRosetta ``FastRelax`` + ``InterfaceAnalyzerMover`` overlap in parallel across
multiple CPU cores while AF2 continues on GPU — with zero GPU VRAM contention,
strict FIFO commit ordering, and full budget/abort safety.

Pure-stdlib module (safe to import from the coordinator or tests without JAX/PyRosetta).
"""
from __future__ import annotations

import atexit
import collections
import concurrent.futures
import json
import math
import os
import pathlib
import queue
import subprocess
import sys
import threading
import time
from typing import Any

_FALSEY_ENV = frozenset({"0", "false", "no", "off", "disabled"})
_TRUTHY_ENV = frozenset({"1", "true", "yes", "on", "enabled"})

DEFAULT_AUTO_MAX_WORKERS = 8
DEFAULT_AUTO_STOCK_MAX_WORKERS = 8
DEFAULT_AUTO_WIDE_MAX_WORKERS = 40
HARD_MAX_WORKERS = 64
ESTIMATED_WORKER_RAM_GIB = 1.5
DEFAULT_RPC_TIMEOUT_S = 900.0

_ASYNC_PYRO_SCOPE_TLS = threading.local()
_POOL_LOCK = threading.Lock()
_GLOBAL_POOL: AsyncPyRosettaPool | None = None


class PyRosettaWorkerAbortedError(RuntimeError):
    """Raised when an async PyRosetta job is cancelled/aborted before completion."""


def _repo_root() -> str:
    return str(pathlib.Path(__file__).resolve().parent.parent)


def _pyrosetta_worker_path() -> str:
    return str(pathlib.Path(__file__).resolve().with_name("pyrosetta_worker.py"))


def _cgroup_ancestor_dirs(
    root: str,
    rel_path: str,
) -> list[str]:
    """Return cgroup directories from leaf ``root/rel_path`` up to ``root`` (deduped)."""
    root_norm = os.path.normpath(root)
    rel_clean = str(rel_path or "").strip().lstrip("/")
    dirs: list[str] = []
    if rel_clean:
        cur = os.path.normpath(os.path.join(root_norm, rel_clean))
        while True:
            if cur == root_norm or cur.startswith(root_norm + os.sep):
                if cur not in dirs:
                    dirs.append(cur)
            if cur == root_norm or os.path.dirname(cur) == cur:
                break
            cur = os.path.dirname(cur)
    if root_norm not in dirs:
        dirs.append(root_norm)
    return dirs


def _parse_proc_self_cgroup(proc_cgroup_path: str = "/proc/self/cgroup") -> tuple[str | None, dict[str, str]]:
    """Parse ``/proc/self/cgroup`` into ``(v2_rel_path, {controller: v1_rel_path})``."""
    v2_rel: str | None = None
    v1_map: dict[str, str] = {}
    try:
        with open(proc_cgroup_path, "r", encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split(":", 2)
                if len(parts) != 3:
                    continue
                hier_id, controllers, rel = parts
                if hier_id == "0" and controllers == "":
                    v2_rel = rel
                elif controllers:
                    for ctrl in controllers.split(","):
                        ctrl = ctrl.strip()
                        if ctrl:
                            v1_map[ctrl] = rel
    except OSError:
        pass
    return v2_rel, v1_map


def _available_cpu_count(
    *,
    cgroup_root: str = "/sys/fs/cgroup",
    proc_cgroup_path: str = "/proc/self/cgroup",
) -> int:
    """Best-effort effective CPU count respecting sched_getaffinity and cgroup v2/v1 quotas."""
    try:
        if hasattr(os, "sched_getaffinity"):
            cpus = len(os.sched_getaffinity(0))
        else:
            cpus = int(os.cpu_count() or 1)
    except Exception:
        cpus = int(os.cpu_count() or 1)

    v2_rel, v1_map = _parse_proc_self_cgroup(proc_cgroup_path)

    # cgroup v2: walk leaf -> root ancestors and take the tightest non-"max" quota
    for d in _cgroup_ancestor_dirs(cgroup_root, v2_rel or ""):
        cpu_max = os.path.join(d, "cpu.max")
        try:
            if os.path.isfile(cpu_max):
                with open(cpu_max, "r", encoding="utf-8") as fh:
                    parts = fh.read().strip().split()
                if len(parts) == 2 and parts[0] != "max":
                    quota, period = int(parts[0]), int(parts[1])
                    if quota > 0 and period > 0:
                        cpus = min(cpus, max(1, int(quota // period)))
        except Exception:
            pass

    # cgroup v1: check cpu / cpu,cpuacct hierarchies walking leaf -> controller root
    v1_cpu_roots: list[tuple[str, str]] = []
    if "cpu" in v1_map:
        for base_name in ("cpu", "cpu,cpuacct"):
            base_dir = os.path.join(cgroup_root, base_name)
            if os.path.isdir(base_dir):
                v1_cpu_roots.append((base_dir, v1_map["cpu"]))
    else:
        for base_name in ("cpu", "cpu,cpuacct"):
            base_dir = os.path.join(cgroup_root, base_name)
            if os.path.isdir(base_dir):
                v1_cpu_roots.append((base_dir, ""))
    for base_dir, rel in v1_cpu_roots:
        for d in _cgroup_ancestor_dirs(base_dir, rel):
            q_path = os.path.join(d, "cpu.cfs_quota_us")
            p_path = os.path.join(d, "cpu.cfs_period_us")
            try:
                if os.path.isfile(q_path) and os.path.isfile(p_path):
                    with open(q_path, "r", encoding="utf-8") as fq:
                        quota = int(fq.read().strip())
                    with open(p_path, "r", encoding="utf-8") as fp:
                        period = int(fp.read().strip())
                    if quota > 0 and period > 0:
                        cpus = min(cpus, max(1, int(quota // period)))
            except Exception:
                pass

    return max(1, cpus)


def _available_host_ram_gib(
    *,
    cgroup_root: str = "/sys/fs/cgroup",
    proc_cgroup_path: str = "/proc/self/cgroup",
    proc_meminfo_path: str = "/proc/meminfo",
) -> float | None:
    """Best-effort available host/cgroup RAM in GiB (Linux /proc/meminfo + cgroup v2/v1 or macOS sysconf)."""
    host_gib: float | None = None
    try:
        if os.path.isfile(proc_meminfo_path):
            mem_avail_kb = None
            mem_total_kb = None
            with open(proc_meminfo_path, "r", encoding="utf-8") as fh:
                for line in fh:
                    if line.startswith("MemAvailable:"):
                        mem_avail_kb = int(line.split()[1])
                        break
                    if line.startswith("MemTotal:"):
                        mem_total_kb = int(line.split()[1])
            kb = mem_avail_kb if mem_avail_kb is not None else mem_total_kb
            if kb is not None and kb > 0:
                host_gib = kb / (1024.0 * 1024.0)
        elif hasattr(os, "sysconf"):
            pages = os.sysconf("SC_PHYS_PAGES")
            page_size = os.sysconf("SC_PAGE_SIZE")
            if isinstance(pages, int) and isinstance(page_size, int) and pages > 0 and page_size > 0:
                host_gib = (pages * page_size) / (1024.0 ** 3)
    except Exception:
        pass

    v2_rel, v1_map = _parse_proc_self_cgroup(proc_cgroup_path)
    # Ignore cgroup v1 sentinel "unlimited" limits (>= 1 PiB)
    _UNLIMITED_BYTES = 1 << 50

    # cgroup v2: walk leaf -> root ancestors and take the tightest remaining memory
    for d in _cgroup_ancestor_dirs(cgroup_root, v2_rel or ""):
        max_p = os.path.join(d, "memory.max")
        cur_p = os.path.join(d, "memory.current")
        try:
            if os.path.isfile(max_p) and os.path.isfile(cur_p):
                with open(max_p, "r", encoding="utf-8") as fm:
                    raw_max = fm.read().strip()
                if raw_max and raw_max != "max":
                    lim_b = int(raw_max)
                    if 0 < lim_b < _UNLIMITED_BYTES:
                        with open(cur_p, "r", encoding="utf-8") as fc:
                            cur_b = int(fc.read().strip())
                        cg_gib = max(0.0, (lim_b - cur_b) / (1024.0 ** 3))
                        host_gib = cg_gib if host_gib is None else min(host_gib, cg_gib)
        except Exception:
            pass

    # cgroup v1: walk leaf -> memory controller root
    mem_base = os.path.join(cgroup_root, "memory")
    if os.path.isdir(mem_base):
        for d in _cgroup_ancestor_dirs(mem_base, v1_map.get("memory", "")):
            lim_p = os.path.join(d, "memory.limit_in_bytes")
            use_p = os.path.join(d, "memory.usage_in_bytes")
            try:
                if os.path.isfile(lim_p) and os.path.isfile(use_p):
                    with open(lim_p, "r", encoding="utf-8") as fl:
                        lim_b = int(fl.read().strip())
                    if 0 < lim_b < _UNLIMITED_BYTES:
                        with open(use_p, "r", encoding="utf-8") as fu:
                            cur_b = int(fu.read().strip())
                        cg_gib = max(0.0, (lim_b - cur_b) / (1024.0 ** 3))
                        host_gib = cg_gib if host_gib is None else min(host_gib, cg_gib)
            except Exception:
                pass

    return host_gib


def resolve_pyrosetta_resource_cap(
    *,
    gpu_workers: int = 1,
    cpu_count: int | None = None,
    avail_ram_gib: float | None = None,
    max_workers: int = DEFAULT_AUTO_WIDE_MAX_WORKERS,
) -> int:
    """Compute host CPU + RAM worker capacity per local design driver (may return 0)."""
    cpus = int(cpu_count) if cpu_count is not None else _available_cpu_count()
    g_workers = max(1, int(gpu_workers or 1))
    cpu_cap = max(0, (cpus - 2) // g_workers)
    if cpu_cap < 1:
        return 0
    ram_gib = _available_host_ram_gib() if avail_ram_gib is None else float(avail_ram_gib)
    if ram_gib is None or ram_gib <= 0:
        return 0
    # Budget at most 50% of available host/cgroup RAM at conservative 1.5 GiB/worker
    # across all G local design drivers so small/medium hosts stay safe while big
    # servers (e.g. 64-256 vCPUs, 256+ GiB RAM) unlock full single-wave relaxation.
    ram_cap = int((ram_gib * 0.50) // (ESTIMATED_WORKER_RAM_GIB * g_workers))
    if ram_cap < 1:
        return 0
    return max(0, min(int(max_workers), cpu_cap, ram_cap))


def resolve_pyrosetta_worker_count(
    requested: str | int | None = None,
    *,
    gpu_workers: int = 1,
    cpu_count: int | None = None,
    avail_ram_gib: float | None = None,
    wide_mode: bool = False,
    poses_per_candidate: int = 2,
    max_mpnn_sequences: int = 2,
    num_seqs: int = 20,
    default_to_auto: bool = False,
) -> int:
    """Resolve persistent CPU worker count for async PyRosetta.

    Precedence:
      1. ``BINDCRAFT_ASYNC_PYROSETTA=0`` -> returns ``0`` (explicit kill-switch).
      2. Explicit ``requested`` (CLI ``--pyrosetta-workers``) or ``BINDCRAFT_PYROSETTA_WORKERS``:
         - Unset / empty -> ``"auto"`` when ``default_to_auto=True``, else ``0``.
         - ``0`` -> synchronous PyRosetta.
         - Positive int -> clamped to ``[1, HARD_MAX_WORKERS]``.
         - ``"auto"`` -> sizes from effective CPUs (affinity + cgroup quota, minus 2-core reserve),
           50% of available RAM at 1.5 GiB/child divided across ``gpu_workers``, and useful workload
           concurrency:
             * multi-driver (``gpu_workers > 1``): ``poses_per_candidate`` per driver
             * single-driver stock: ``min(DEFAULT_AUTO_STOCK_MAX_WORKERS, poses_per_candidate * max_mpnn_sequences)``
             * single-driver wide (``wide_mode=True``): ``min(DEFAULT_AUTO_WIDE_MAX_WORKERS, poses_per_candidate * num_seqs)``
               — scaling cleanly up to a full single-wave relaxation (up to 40 workers = 20 candidates x 2 models)
               on high-CPU / high-RAM servers while staying safely bounded on smaller hosts.
    """
    kill_env = os.environ.get("BINDCRAFT_ASYNC_PYROSETTA", "").strip().lower()
    if kill_env in _FALSEY_ENV:
        return 0

    raw = requested
    if raw is None or str(raw).strip() == "":
        raw = os.environ.get("BINDCRAFT_PYROSETTA_WORKERS", "")
    s = "" if raw is None else str(raw).strip().lower()
    if not s:
        if not default_to_auto:
            return 0
        s = "auto"
    if s != "auto":
        try:
            n = int(s)
        except ValueError as exc:
            raise ValueError(
                f"Invalid pyrosetta_workers value {raw!r}; expected 'auto' or non-negative integer"
            ) from exc
        if n < 0:
            raise ValueError(
                f"Invalid pyrosetta_workers value {raw!r}; must be >= 0"
            )
        return min(HARD_MAX_WORKERS, n)

    g_workers = max(1, int(gpu_workers or 1))
    p = max(1, int(poses_per_candidate or 2))
    cap_mpnn = max(1, int(max_mpnn_sequences or 2))
    n_seqs = max(cap_mpnn, int(num_seqs or 20))
    if g_workers > 1:
        useful_cap = p
    elif wide_mode:
        useful_cap = min(DEFAULT_AUTO_WIDE_MAX_WORKERS, max(p, p * n_seqs))
    else:
        useful_cap = min(DEFAULT_AUTO_STOCK_MAX_WORKERS, max(p, p * cap_mpnn))

    resource_cap = resolve_pyrosetta_resource_cap(
        gpu_workers=g_workers,
        cpu_count=cpu_count,
        avail_ram_gib=avail_ram_gib,
        max_workers=useful_cap,
    )
    return max(0, min(resource_cap, useful_cap))


def resolve_async_pyrosetta_queue_depth(
    num_workers: int,
    *,
    poses_per_candidate: int = 2,
    num_seqs: int = 20,
) -> int:
    """Resolve FIFO candidate queue depth matching CPU pool parallelism (supports full-wave bursts)."""
    max_cap = max(16, min(HARD_MAX_WORKERS, int(num_seqs or 20) + 1))
    raw = os.environ.get("BINDCRAFT_ASYNC_PYROSETTA_QUEUE_DEPTH", "").strip()
    if raw:
        try:
            val = int(raw)
        except ValueError as exc:
            raise ValueError(f"Invalid BINDCRAFT_ASYNC_PYROSETTA_QUEUE_DEPTH={raw!r}") from exc
        if val < 1:
            raise ValueError("BINDCRAFT_ASYNC_PYROSETTA_QUEUE_DEPTH must be >= 1")
        return min(max_cap, val)
    w = max(1, int(num_workers))
    p = max(1, int(poses_per_candidate))
    return max(1, min(max_cap, int(math.ceil(w / p)) + 1))


def active_async_pyrosetta_scope() -> AsyncPyRosettaRelaxScope | None:
    """Return the thread-local active ``AsyncPyRosettaRelaxScope`` if one is entered."""
    return getattr(_ASYNC_PYRO_SCOPE_TLS, "scope", None)


class _PersistentPyRosettaWorker:
    """One persistent spawned PyRosetta CPU subprocess communicating over JSON lines."""

    def __init__(
        self,
        worker_idx: int,
        *,
        python_exe: str | None = None,
        worker_script: str | None = None,
        init_flags: str = "",
        dispatch_halted: threading.Event | None = None,
    ) -> None:
        self.worker_idx = int(worker_idx)
        self.python_exe = os.path.abspath(python_exe or sys.executable)
        self.worker_script = os.path.abspath(worker_script or _pyrosetta_worker_path())
        self.init_flags = str(init_flags)
        self._dispatch_halted = dispatch_halted
        self._proc: subprocess.Popen[bytes] | None = None
        self._proc_lock = threading.Lock()
        self._stderr_lines: collections.deque[str] = collections.deque(maxlen=100)
        self._stderr_thread: threading.Thread | None = None
        self._initialized = False
        self._closed = False
        self._req_seq = 0
        self._active_job_token: int | None = None

    @property
    def pid(self) -> int | None:
        with self._proc_lock:
            p = self._proc
            if p is not None and p.poll() is None:
                return p.pid
            return None

    def _drain_stderr(self, pipe) -> None:
        try:
            for raw in iter(pipe.readline, b""):
                self._stderr_lines.append(raw.decode("utf-8", errors="replace").rstrip())
        except Exception:
            pass
        finally:
            try:
                pipe.close()
            except Exception:
                pass

    def _is_aborted(self, abort_event: threading.Event | None) -> bool:
        return bool(
            (abort_event is not None and abort_event.is_set())
            or (self._dispatch_halted is not None and self._dispatch_halted.is_set())
        )

    def _ensure_started(self, abort_event: threading.Event | None = None) -> None:
        if self._is_aborted(abort_event):
            raise PyRosettaWorkerAbortedError("PyRosetta worker aborted before spawn")
        with self._proc_lock:
            if self._closed or self._is_aborted(abort_event):
                raise PyRosettaWorkerAbortedError("PyRosetta worker pool is closed or halted")
            if self._proc is not None and self._proc.poll() is None:
                return
        self.cleanup_process(graceful=False)
        self._stderr_lines.clear()
        self._initialized = False

        if self._is_aborted(abort_event):
            raise PyRosettaWorkerAbortedError("PyRosetta worker aborted before spawn")

        env = dict(os.environ)
        # Keep spawned CPU workers strictly off GPUs and force single-thread BLAS/OpenMP
        env["CUDA_VISIBLE_DEVICES"] = ""
        env["JAX_PLATFORMS"] = "cpu"
        env["OMP_NUM_THREADS"] = "1"
        env["OPENBLAS_NUM_THREADS"] = "1"
        env["MKL_NUM_THREADS"] = "1"

        with self._proc_lock:
            if self._closed or self._is_aborted(abort_event):
                raise PyRosettaWorkerAbortedError("PyRosetta worker pool is closed or halted")
            proc = subprocess.Popen(
                [self.python_exe, "-u", self.worker_script, "serve"],
                cwd=_repo_root(),
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                bufsize=0,
                env=env,
            )
            self._proc = proc
        self._stderr_thread = threading.Thread(
            target=self._drain_stderr,
            args=(proc.stderr,),
            name=f"pyrosetta-worker-{self.worker_idx}-stderr",
            daemon=True,
        )
        self._stderr_thread.start()

    def _send_and_recv(
        self,
        payload: dict[str, Any],
        *,
        timeout: float = DEFAULT_RPC_TIMEOUT_S,
        abort_event: threading.Event | None = None,
    ) -> dict[str, Any]:
        with self._proc_lock:
            proc = self._proc
        if proc is None or proc.poll() is not None or proc.stdin is None or proc.stdout is None:
            raise RuntimeError("PyRosetta worker subprocess is not running")

        self._req_seq += 1
        req_id = self._req_seq
        msg = dict(payload)
        msg["id"] = req_id
        encoded = (json.dumps(msg) + "\n").encode("utf-8")

        try:
            proc.stdin.write(encoded)
            proc.stdin.flush()
        except OSError as exc:
            self.cleanup_process(graceful=False)
            if abort_event is not None and abort_event.is_set():
                raise PyRosettaWorkerAbortedError("PyRosetta worker aborted during write") from exc
            raise RuntimeError(f"PyRosetta worker write failed: {exc}") from exc

        line_box: list[bytes] = []
        err_box: list[BaseException] = []

        def _reader() -> None:
            try:
                line_box.append(proc.stdout.readline())
            except BaseException as exc:  # pragma: no cover
                err_box.append(exc)

        t = threading.Thread(target=_reader, daemon=True)
        t.start()
        deadline = time.monotonic() + max(0.5, float(timeout))
        while t.is_alive():
            if self._is_aborted(abort_event):
                self.cleanup_process(graceful=False)
                t.join(timeout=1.0)
                raise PyRosettaWorkerAbortedError("PyRosetta worker aborted while running RPC")
            rem = deadline - time.monotonic()
            if rem <= 0:
                self.cleanup_process(graceful=False)
                t.join(timeout=1.0)
                raise TimeoutError(
                    f"PyRosetta worker {self.worker_idx} timed out after {timeout:.1f}s on {payload.get('cmd')!r}"
                )
            t.join(timeout=min(0.1, rem))

        if err_box:
            self.cleanup_process(graceful=False)
            raise RuntimeError(f"PyRosetta worker read error: {err_box[0]}") from err_box[0]

        raw_resp = line_box[0] if line_box else b""
        if not raw_resp:
            rc = proc.poll()
            tail = "\n".join(list(self._stderr_lines)[-20:])
            self.cleanup_process(graceful=False)
            if self._is_aborted(abort_event):
                raise PyRosettaWorkerAbortedError("PyRosetta worker aborted")
            raise RuntimeError(
                f"PyRosetta worker {self.worker_idx} exited unexpectedly (code={rc}). "
                f"Stderr tail:\n{tail}"
            )

        try:
            resp = json.loads(raw_resp.decode("utf-8", errors="replace"))
        except json.JSONDecodeError as exc:
            self.cleanup_process(graceful=False)
            raise RuntimeError(
                f"Malformed JSON from PyRosetta worker {self.worker_idx}: {raw_resp[:200]!r}"
            ) from exc

        if resp.get("id") != req_id:
            self.cleanup_process(graceful=False)
            raise RuntimeError(
                f"PyRosetta worker {self.worker_idx} protocol mismatch: expected id={req_id}, got {resp.get('id')!r}"
            )
        if not resp.get("ok"):
            err_msg = resp.get("error", "Unknown PyRosetta worker error")
            tb = resp.get("traceback", "")
            raise RuntimeError(f"PyRosetta worker {self.worker_idx} failed: {err_msg}\n{tb}".rstrip())
        return resp

    def invoke(
        self,
        cmd: str,
        payload: dict[str, Any],
        *,
        timeout: float = DEFAULT_RPC_TIMEOUT_S,
        abort_event: threading.Event | None = None,
        job_token: int | None = None,
    ) -> dict[str, Any]:
        with self._proc_lock:
            self._active_job_token = job_token
        try:
            self._ensure_started(abort_event=abort_event)
            if not self._initialized:
                self._send_and_recv(
                    {"cmd": "init", "init_flags": self.init_flags},
                    timeout=min(timeout, 120.0),
                    abort_event=abort_event,
                )
                self._initialized = True
            full_payload = dict(payload)
            full_payload["cmd"] = cmd
            full_payload.setdefault("init_flags", self.init_flags)
            return self._send_and_recv(full_payload, timeout=timeout, abort_event=abort_event)
        finally:
            with self._proc_lock:
                self._active_job_token = None

    @staticmethod
    def _terminate_detached_proc(proc: subprocess.Popen[bytes] | None, *, graceful: bool = False) -> None:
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
                        proc.wait(timeout=3.0)
                    except subprocess.TimeoutExpired:
                        proc.terminate()
                        try:
                            proc.wait(timeout=2.0)
                        except subprocess.TimeoutExpired:
                            proc.kill()
                            proc.wait(timeout=2.0)
                else:
                    proc.terminate()
                    try:
                        proc.wait(timeout=1.5)
                    except subprocess.TimeoutExpired:
                        proc.kill()
                        proc.wait(timeout=2.0)
            if proc.stdout is not None:
                try:
                    proc.stdout.close()
                except Exception:
                    pass
        except Exception:
            pass

    def kill_if_running_job(self, job_token: int) -> None:
        # Atomically verify job token and detach process under _proc_lock so a stale
        # cancellation can never kill a worker leased to a newer job.
        proc = None
        with self._proc_lock:
            if self._active_job_token == job_token and self._proc is not None:
                proc = self._proc
                self._proc = None
                self._initialized = False
        self._terminate_detached_proc(proc, graceful=False)

    def cleanup_process(self, *, graceful: bool = False) -> None:
        with self._proc_lock:
            proc = self._proc
            self._proc = None
            self._initialized = False
        self._terminate_detached_proc(proc, graceful=graceful)

    def close(self, *, graceful: bool = True) -> None:
        with self._proc_lock:
            self._closed = True
        self.cleanup_process(graceful=graceful)


class AsyncPyRosettaPool:
    """Bounded pool of persistent CPU PyRosetta worker subprocesses."""

    def __init__(
        self,
        num_workers: int,
        *,
        init_flags: str = "",
        python_exe: str | None = None,
        worker_script: str | None = None,
    ) -> None:
        self.num_workers = max(1, min(HARD_MAX_WORKERS, int(num_workers)))
        self.init_flags = str(init_flags)
        self.python_exe = python_exe
        self.worker_script = worker_script
        self._dispatch_halted = threading.Event()
        self._workers = [
            _PersistentPyRosettaWorker(
                i,
                python_exe=python_exe,
                worker_script=worker_script,
                init_flags=self.init_flags,
                dispatch_halted=self._dispatch_halted,
            )
            for i in range(self.num_workers)
        ]
        # Use LifoQueue so hot already-initialized workers are reused first on small
        # bursts while larger pools (up to 40 workers on big servers) spawn extra
        # children lazily on demand only when peak wave concurrency actually requires them.
        self._idle: queue.LifoQueue[_PersistentPyRosettaWorker] = queue.LifoQueue()
        for w in reversed(self._workers):
            self._idle.put(w)
        self._executor = concurrent.futures.ThreadPoolExecutor(
            max_workers=self.num_workers,
            thread_name_prefix="pyrosetta-cpu-pool",
        )
        self._closed = False
        self._token_lock = threading.Lock()
        self._next_token = 1
        self._prewarm_started = False

    def next_job_token(self) -> int:
        with self._token_lock:
            tok = self._next_token
            self._next_token += 1
            return tok

    def active_pids(self) -> list[int]:
        pids = []
        for w in self._workers:
            p = w.pid
            if p is not None:
                pids.append(p)
        return pids

    def prewarm_async(self, count: int | None = None) -> None:
        """Lazily spawn and initialize up to ``count`` workers in the background."""
        if self._closed or self._prewarm_started:
            return
        self._prewarm_started = True
        n = min(self.num_workers, max(1, int(count if count is not None else min(2, self.num_workers))))

        def _warm_one() -> None:
            worker = None
            try:
                worker = self._idle.get(timeout=0.5)
                if not self._closed:
                    worker.invoke("ping", {}, timeout=120.0)
            except Exception:
                pass
            finally:
                if worker is not None:
                    self._idle.put(worker)

        for _ in range(n):
            try:
                self._executor.submit(_warm_one)
            except RuntimeError:
                break

    def halt_dispatch(self) -> None:
        """Stop all queued or future pose spawns immediately (safe on SIGINT / fatal abort)."""
        self._dispatch_halted.set()

    def abort_all(self) -> None:
        """Halt dispatch first, then immediately terminate all running worker subprocesses."""
        self._dispatch_halted.set()
        for w in self._workers:
            w.cleanup_process(graceful=False)

    def _run_pose_rpc(
        self,
        cmd: str,
        payload: dict[str, Any],
        *,
        timeout: float,
        abort_event: threading.Event,
        job_token: int,
    ) -> dict[str, Any]:
        if self._closed or self._dispatch_halted.is_set() or abort_event.is_set():
            raise PyRosettaWorkerAbortedError("PyRosetta job aborted before checkout")

        worker = None
        while worker is None:
            if self._closed or self._dispatch_halted.is_set() or abort_event.is_set():
                raise PyRosettaWorkerAbortedError("PyRosetta job aborted while waiting for CPU worker")
            try:
                worker = self._idle.get(timeout=0.1)
            except queue.Empty:
                continue

        try:
            if self._closed or self._dispatch_halted.is_set() or abort_event.is_set():
                raise PyRosettaWorkerAbortedError("PyRosetta job aborted after checkout")
            return worker.invoke(
                cmd,
                payload,
                timeout=timeout,
                abort_event=abort_event,
                job_token=job_token,
            )
        finally:
            self._idle.put(worker)

    def submit_pose(
        self,
        cmd: str,
        payload: dict[str, Any],
        *,
        timeout: float = DEFAULT_RPC_TIMEOUT_S,
        abort_event: threading.Event,
        job_token: int,
    ) -> concurrent.futures.Future[dict[str, Any]]:
        if self._closed or self._dispatch_halted.is_set() or abort_event.is_set():
            fut: concurrent.futures.Future[dict[str, Any]] = concurrent.futures.Future()
            fut.set_exception(PyRosettaWorkerAbortedError("PyRosetta pool closed or job aborted"))
            return fut
        return self._executor.submit(
            self._run_pose_rpc,
            cmd,
            payload,
            timeout=timeout,
            abort_event=abort_event,
            job_token=job_token,
        )

    def abort_job(self, job_token: int) -> None:
        for w in self._workers:
            w.kill_if_running_job(job_token)

    def shutdown(self, *, graceful: bool = True) -> None:
        self._closed = True
        self._dispatch_halted.set()
        for w in self._workers:
            w.close(graceful=graceful)
        self._executor.shutdown(wait=False, cancel_futures=True)


def get_pyrosetta_pool(
    num_workers: int,
    *,
    init_flags: str = "",
    python_exe: str | None = None,
    worker_script: str | None = None,
) -> AsyncPyRosettaPool:
    """Return or create the process-wide persistent PyRosetta CPU worker pool."""
    global _GLOBAL_POOL
    with _POOL_LOCK:
        if (
            _GLOBAL_POOL is not None
            and not _GLOBAL_POOL._closed
            and _GLOBAL_POOL.num_workers == max(1, min(HARD_MAX_WORKERS, int(num_workers)))
            and _GLOBAL_POOL.init_flags == str(init_flags)
            and _GLOBAL_POOL.worker_script == worker_script
        ):
            return _GLOBAL_POOL
        if _GLOBAL_POOL is not None:
            _GLOBAL_POOL.shutdown(graceful=True)
        _GLOBAL_POOL = AsyncPyRosettaPool(
            num_workers,
            init_flags=init_flags,
            python_exe=python_exe,
            worker_script=worker_script,
        )
        return _GLOBAL_POOL


def shutdown_pyrosetta_pool(*, graceful: bool = True) -> None:
    """Shut down the global persistent PyRosetta CPU worker pool cleanly."""
    global _GLOBAL_POOL
    with _POOL_LOCK:
        pool = _GLOBAL_POOL
        _GLOBAL_POOL = None
    if pool is not None:
        pool.shutdown(graceful=graceful)


atexit.register(shutdown_pyrosetta_pool)


class AsyncPyRosettaJob:
    """Handle for one candidate's background PyRosetta relax (+ optional score) across poses.

    Duck-type compatible with ``AsyncTmolJob`` so ``AsyncTmolDrainQueue`` and
    ``bindcraft.py`` handle both backends with zero duplicated queue logic.
    """

    def __init__(
        self,
        pool: AsyncPyRosettaPool,
        job_token: int,
        futures_by_dst: list[tuple[str, concurrent.futures.Future[dict[str, Any]]]],
        *,
        abort_event: threading.Event,
        score_after_relax: bool,
    ) -> None:
        self._pool = pool
        self._job_token = int(job_token)
        self._futures_by_dst = list(futures_by_dst)
        self._abort_event = abort_event
        self._score_after_relax = bool(score_after_relax)
        self.wait_seconds: float = 0.0
        self.relax_seconds: float = 0.0
        self.score_seconds: float = 0.0
        self._resolved = False
        self._cached_result: dict[str, Any] | None = None
        self._cached_exc: BaseException | None = None

    @property
    def done(self) -> bool:
        return self._resolved or all(f.done() for _dst, f in self._futures_by_dst)

    def request_abort(self) -> None:
        self._abort_event.set()

    def abort(self, timeout: float = 2.0) -> None:
        self._abort_event.set()
        for _dst, fut in self._futures_by_dst:
            fut.cancel()
        self._pool.abort_job(self._job_token)
        deadline = time.monotonic() + max(0.1, float(timeout))
        for _dst, fut in self._futures_by_dst:
            rem = deadline - time.monotonic()
            if rem <= 0:
                break
            try:
                fut.result(timeout=rem)
            except BaseException:
                pass

    def result(self) -> dict[str, Any]:
        if self._resolved:
            if self._cached_exc is not None:
                raise self._cached_exc
            return self._cached_result or {}

        t_wait0 = time.monotonic()
        score_results: dict[str, tuple[dict[str, Any], dict[str, int], str]] = {}
        relax_s_total = 0.0
        score_s_total = 0.0
        first_exc: BaseException | None = None
        fut_to_dst = {fut: dst_path for dst_path, fut in self._futures_by_dst}
        pending = set(fut_to_dst.keys())
        try:
            while pending:
                done, pending = concurrent.futures.wait(
                    pending,
                    timeout=0.2,
                    return_when=concurrent.futures.FIRST_COMPLETED,
                )
                for fut in done:
                    dst_path = fut_to_dst[fut]
                    try:
                        resp = fut.result()
                    except BaseException as exc:
                        if first_exc is None:
                            first_exc = exc
                            if not isinstance(exc, Exception):
                                self._pool.halt_dispatch()
                            self._abort_event.set()
                            for rem in pending:
                                rem.cancel()
                            self._pool.abort_job(self._job_token)
                        continue
                    relax_s_total += float(resp.get("relax_seconds", 0.0))
                    score_s_total += float(resp.get("score_seconds", 0.0))
                    if self._score_after_relax and "interface_scores" in resp:
                        score_results[os.path.abspath(dst_path)] = (
                            resp["interface_scores"],
                            resp["interface_AA"],
                            resp["interface_residues"],
                        )
                if first_exc is not None:
                    # Wait briefly for aborted siblings to finish tearing down before raising
                    if pending:
                        concurrent.futures.wait(pending, timeout=2.0)
                    break
        except BaseException as exc:
            # Fatal interrupt (e.g. KeyboardInterrupt / SystemExit) while waiting in drain():
            # halt ALL pool dispatch FIRST so killing this job's worker can NEVER spawn a
            # replacement process for a queued sibling entry!
            if not isinstance(exc, Exception):
                self._pool.halt_dispatch()
            self._abort_event.set()
            for rem in pending:
                rem.cancel()
            self._pool.abort_job(self._job_token)
            self.wait_seconds = time.monotonic() - t_wait0
            self.relax_seconds = relax_s_total
            self.score_seconds = score_s_total
            self._resolved = True
            self._cached_exc = exc
            raise
        finally:
            if not self._resolved:
                self.wait_seconds = time.monotonic() - t_wait0
                self.relax_seconds = relax_s_total
                self.score_seconds = score_s_total
                self._resolved = True

        if first_exc is not None:
            self._cached_exc = first_exc
            raise first_exc

        self._cached_result = {
            "relax_meta": {"backend": "pyrosetta_async_pool", "poses": len(self._futures_by_dst)},
            "score_results": score_results if self._score_after_relax else None,
        }
        return self._cached_result


class AsyncPyRosettaRelaxScope:
    """Thread-local context manager turning one ``pr_relax_batch`` PyRosetta call asynchronous."""

    def __init__(
        self,
        pool: AsyncPyRosettaPool,
        *,
        enabled: bool = True,
        score_after_relax: dict[str, Any] | None = None,
        timeout: float = DEFAULT_RPC_TIMEOUT_S,
    ) -> None:
        self._pool = pool
        self.enabled = bool(enabled)
        self.score_after_relax = dict(score_after_relax) if score_after_relax else None
        self.timeout = float(timeout)
        self.job: AsyncPyRosettaJob | None = None
        self._prev_scope = None
        self._submitted = False
        self._cleaned = False

    def accepts_submission(self) -> bool:
        return self.enabled and (not self._submitted)

    def submit_relax(self, pairs: list[tuple[str, str]]) -> AsyncPyRosettaJob:
        self._submitted = True
        abort_event = threading.Event()
        job_token = self._pool.next_job_token()
        do_score = self.score_after_relax is not None
        binder_chain = (
            str(self.score_after_relax.get("binder_chain", "B"))
            if self.score_after_relax
            else "B"
        )
        cmd = "relax_and_score" if do_score else "relax"
        futures_by_dst: list[tuple[str, concurrent.futures.Future[dict[str, Any]]]] = []
        try:
            for src, dst in pairs:
                payload: dict[str, Any] = {
                    "pdb_file": os.path.abspath(src),
                    "relaxed_pdb_path": os.path.abspath(dst),
                }
                if do_score:
                    payload["binder_chain"] = binder_chain
                fut = self._pool.submit_pose(
                    cmd,
                    payload,
                    timeout=self.timeout,
                    abort_event=abort_event,
                    job_token=job_token,
                )
                futures_by_dst.append((dst, fut))
        except BaseException:
            # Continuous ownership: abort any already-submitted poses before re-raising
            abort_event.set()
            for _dst, f in futures_by_dst:
                f.cancel()
            self._pool.abort_job(job_token)
            raise
        self.job = AsyncPyRosettaJob(
            self._pool,
            job_token,
            futures_by_dst,
            abort_event=abort_event,
            score_after_relax=do_score,
        )
        return self.job

    def __enter__(self) -> AsyncPyRosettaRelaxScope:
        self._prev_scope = getattr(_ASYNC_PYRO_SCOPE_TLS, "scope", None)
        _ASYNC_PYRO_SCOPE_TLS.scope = self
        return self

    def __exit__(self, exc_type, exc_val, exc_tb) -> bool:
        _ASYNC_PYRO_SCOPE_TLS.scope = self._prev_scope
        self._prev_scope = None
        if exc_type is not None and self.job is not None:
            self.cleanup(abort=True)
        return False

    def cleanup(self, *, abort: bool = False, timeout: float = 2.0) -> None:
        if self._cleaned:
            return
        self._cleaned = True
        if abort and self.job is not None:
            self.job.abort(timeout=timeout)
