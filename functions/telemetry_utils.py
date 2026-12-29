# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Pure-stdlib lock-free sidecar stage, memory, and hardware telemetry for FreeBindCraft.

Writes append-only JSONL sidecars under ``<design_path>/telemetry/<invocation_id>/``
without modifying any CSV or campaign-state schemas. Safe to import from the pure-stdlib
coordinator (never imports JAX, NumPy, PyTorch, or PyRosetta).
"""
from __future__ import annotations

from collections.abc import Mapping
import ctypes
import importlib.metadata
import json
import os
import platform
import re
import shutil
import socket
import statistics
import subprocess
import sys
import threading
import time
import warnings
from typing import Any

try:
    import resource
except Exception:  # pragma: no cover - non-POSIX
    resource = None  # type: ignore[assignment]


SCHEMA_VERSION = 1

_FALSEY_ENV = frozenset({"0", "false", "no", "off", "disabled"})

# Canonical trajectory exit gates (separating contacts from pLDDT and downstream skips).
EXIT_GATES = frozenset({
    "S1_50",
    "S2_120",
    "S3_125",
    "EARLY_EXIT_T35",
    "EARLY_EXIT_T50",
    "EARLY_EXIT_T75",
    "EARLY_EXIT_T90",
    "EARLY_EXIT_PRE_MPNN",
    "CLASH",
    "FINAL_PLDDT",
    "CONTACTS",
    "NO_INTERFACE",
    "DUP_MPNN",
    "FULL",
    "ERROR",
    "UNKNOWN",
})


def telemetry_enabled() -> bool:
    """Return True unless BINDCRAFT_TELEMETRY explicitly disables sidecar telemetry."""
    raw = os.environ.get("BINDCRAFT_TELEMETRY", "").strip().lower()
    return raw not in _FALSEY_ENV


def telemetry_dir(design_path: str, invocation_id: str | None = None) -> str:
    """Return the sidecar telemetry directory for an invocation (outside DESIGN_PATH_NAMES)."""
    inv = re.sub(r"[^A-Za-z0-9._-]+", "_", str(invocation_id or "default")).strip("_") or "default"
    return os.path.join(os.path.abspath(design_path), "telemetry", inv)


def _safe_float(value: Any) -> float | None:
    if value is None or isinstance(value, bool):
        return None
    try:
        f = float(value)
    except (TypeError, ValueError):
        return None
    if f != f or f in (float("inf"), float("-inf")):
        return None
    return f


def _safe_int(value: Any) -> int | None:
    if value is None or isinstance(value, bool):
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def sample_macos_process_footprint() -> tuple[int | None, int | None]:
    """Return (phys_footprint_bytes, lifetime_max_phys_footprint_bytes) on macOS."""
    if sys.platform != "darwin":
        return None, None

    class RusageInfoV4(ctypes.Structure):
        _fields_ = [("ri_uuid", ctypes.c_uint8 * 16)] + [
            ("ri_" + name, ctypes.c_uint64)
            for name in (
                "user_time system_time pkg_idle_wkups interrupt_wkups pageins "
                "wired_size resident_size phys_footprint proc_start_abstime proc_exit_abstime "
                "child_user_time child_system_time child_pkg_idle_wkups child_interrupt_wkups "
                "child_pageins child_elapsed_abstime diskio_bytesread diskio_byteswritten "
                "cpu_time_qos_default cpu_time_qos_maintenance cpu_time_qos_background "
                "cpu_time_qos_utility cpu_time_qos_legacy cpu_time_qos_user_initiated "
                "cpu_time_qos_user_interactive billed_system_time serviced_system_time "
                "logical_writes lifetime_max_phys_footprint instructions cycles billed_energy "
                "serviced_energy interval_max_phys_footprint runnable_time"
            ).split()
        ]

    try:
        lib = ctypes.CDLL("/usr/lib/libproc.dylib", use_errno=True)
        lib.proc_pid_rusage.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_void_p]
        lib.proc_pid_rusage.restype = ctypes.c_int
        usage = RusageInfoV4()
        if lib.proc_pid_rusage(os.getpid(), 4, ctypes.byref(usage)) == 0:
            return int(usage.ri_phys_footprint), int(usage.ri_lifetime_max_phys_footprint)
    except (OSError, AttributeError):
        pass
    return None, None


def sample_macos_vm_stat() -> dict[str, int | None] | None:
    """Parse macOS vm_stat matching MetalJAX's host_statistics64 claimed formula."""
    if sys.platform != "darwin":
        return None
    try:
        env = dict(os.environ, LC_ALL="C")
        output = subprocess.run(
            ["/usr/bin/vm_stat"],
            check=True,
            capture_output=True,
            text=True,
            timeout=3,
            env=env,
        ).stdout
        match = re.search(r"page size of (\d+) bytes", output)
        if not match:
            return None
        page_size = int(match.group(1))
        pages = {
            m.group(1).strip(): int(m.group(2))
            for line in output.splitlines()
            if (m := re.match(r"^([^:]+):\s*(\d+)\.", line))
        }
        wired = pages.get("Pages wired down")
        anon = pages.get("Anonymous pages")
        purgeable = pages.get("Pages purgeable", 0)
        compressor = pages.get("Pages occupied by compressor")
        if wired is None or anon is None or compressor is None:
            return None
        claimed_bytes = page_size * (wired + max(0, anon - purgeable) + compressor)
        return {
            "page_size_bytes": page_size,
            "system_claimed_bytes": int(claimed_bytes),
            "compressor_bytes": int(page_size * compressor),
            "pageouts": _safe_int(pages.get("Pageouts")),
            "swapouts": _safe_int(pages.get("Swapouts")),
        }
    except (OSError, subprocess.SubprocessError, ValueError):
        return None


_GIB_BYTES = float(1 << 30)


def _bytes_to_gib(value: Any) -> float | None:
    num = _safe_float(value)
    if num is None:
        return None
    return round(num / _GIB_BYTES, 6)


def _load_metal_memory_policy_stdlib() -> Any | None:
    """Lazily load functions/metal_memory_policy.py via bindcraft_stdlib without importing functions/__init__.py."""
    repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    rel_path = os.path.join("functions", "metal_memory_policy.py")
    full_path = os.path.join(repo_root, rel_path)
    if not os.path.isfile(full_path):
        return None
    try:
        import bindcraft_stdlib

        return bindcraft_stdlib.load_stdlib_module(
            "_bindcraft_metal_memory_policy_telemetry",
            rel_path,
            repo_root=repo_root,
        )
    except Exception:
        pass
    try:
        import importlib.util

        mod_name = "_bindcraft_metal_memory_policy_telemetry"
        existing = sys.modules.get(mod_name)
        if existing is not None:
            existing_file = getattr(existing, "__file__", None)
            if existing_file is not None and os.path.realpath(existing_file) == os.path.realpath(full_path):
                return existing
        spec = importlib.util.spec_from_file_location(mod_name, full_path)
        if spec is None or spec.loader is None:
            return None
        mod = importlib.util.module_from_spec(spec)
        sys.modules[mod_name] = mod
        spec.loader.exec_module(mod)
        return mod
    except Exception:
        return None


def _metal_backend_active_for_alloc_stats() -> bool:
    """Guard query_metal_allocator_bytes() so CPU-backend JAX never triggers MLX metal::load_device.

    On macOS, JAX discovers and dyld-loads libmetal_pjrt_native.dylib even under
    JAX_PLATFORMS=cpu, where calling metaljax_get_active_memory() can abort the
    process with an uncaught C++ std::runtime_error if no Metal device is active.
    """
    jax_mod = sys.modules.get("jax")
    if jax_mod is None:
        return True
    try:
        return str(jax_mod.default_backend()).strip().lower() == "metal"
    except Exception:
        return False


def _collect_metal_telemetry_snapshot_impl(
    environ: Mapping[str, str] | None = None,
    *,
    vm_stat: dict[str, int | None] | None = None,
) -> dict[str, Any]:
    snap: dict[str, Any] = {
        "phys_footprint_gib": None,
        "mlx_active_gib": None,
        "mlx_cache_gib": None,
        "mlx_peak_gib": None,
        "pressure_level": None,
        "macos_pageouts": None,
        "cbuf_ops": None,
        "cbuf_mb": None,
        "metal_plugin_caps": None,
        "metal_plugin_version": None,
    }
    if sys.platform != "darwin":
        return snap

    mapping = os.environ if environ is None else environ
    snap["cbuf_ops"] = _safe_int(mapping.get("MLX_MAX_OPS_PER_BUFFER"))
    snap["cbuf_mb"] = _safe_int(mapping.get("MLX_MAX_MB_PER_BUFFER"))

    try:
        snap["metal_plugin_version"] = str(importlib.metadata.version("metaljax"))
    except Exception:
        snap["metal_plugin_version"] = None

    vm = sample_macos_vm_stat() if vm_stat is None else vm_stat
    if isinstance(vm, dict):
        snap["macos_pageouts"] = _safe_int(vm.get("pageouts"))

    pol = _load_metal_memory_policy_stdlib()
    if pol is not None:
        try:
            fp_gib = pol.process_phys_footprint_gib()
            snap["phys_footprint_gib"] = round(float(fp_gib), 6) if _safe_float(fp_gib) is not None else None
        except Exception:
            pass
        if _metal_backend_active_for_alloc_stats():
            try:
                alloc = pol.query_metal_allocator_bytes()
                if isinstance(alloc, Mapping):
                    snap["mlx_active_gib"] = _bytes_to_gib(alloc.get("active_bytes"))
                    snap["mlx_cache_gib"] = _bytes_to_gib(alloc.get("cache_bytes"))
                    snap["mlx_peak_gib"] = _bytes_to_gib(alloc.get("peak_bytes"))
            except Exception:
                pass
        try:
            snap["pressure_level"] = _safe_int(pol.query_memory_pressure_level())
        except Exception:
            pass
        try:
            ident = pol.metal_plugin_identity(env=mapping)
            if isinstance(ident, Mapping):
                caps_val = ident.get("caps")
                snap["metal_plugin_caps"] = str(caps_val) if caps_val is not None else None
        except Exception:
            pass

    if snap["phys_footprint_gib"] is None:
        phys_bytes, _ = sample_macos_process_footprint()
        snap["phys_footprint_gib"] = _bytes_to_gib(phys_bytes)

    return snap


def collect_metal_telemetry_snapshot(environ: Mapping[str, str] | None = None) -> dict[str, Any]:
    """Collect a pure-stdlib Apple Silicon Metal telemetry snapshot (never imports JAX or functions/__init__.py).

    Returns all 10 keys set to ``None`` gracefully on non-Darwin platforms.
    """
    return _collect_metal_telemetry_snapshot_impl(environ=environ)


def sample_worker_memory() -> dict[str, Any]:
    """Snapshot process RSS, macOS physical footprint, and in-worker JAX allocator stats.

    Never imports JAX; inspects ``sys.modules.get("jax")`` only if the worker has already
    imported JAX, keeping this module strictly stdlib-safe.
    """
    snap: dict[str, Any] = {
        "mono_ns": time.monotonic_ns(),
        "ru_maxrss_bytes": None,
        "physical_footprint_bytes": None,
        "lifetime_peak_footprint_bytes": None,
        "jax_platform": None,
        "jax_bytes_in_use": None,
        "jax_peak_bytes_in_use": None,
        "jax_bytes_limit": None,
        "jax_pool_bytes": None,
    }
    if resource is not None:
        try:
            maxrss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            # macOS reports bytes; Linux reports KiB.
            snap["ru_maxrss_bytes"] = maxrss if sys.platform == "darwin" else maxrss * 1024
        except Exception:
            pass

    if sys.platform == "darwin":
        phys, peak_phys = sample_macos_process_footprint()
        snap["physical_footprint_bytes"] = phys
        snap["lifetime_peak_footprint_bytes"] = peak_phys

    jax_mod = sys.modules.get("jax")
    if jax_mod is not None:
        try:
            devs = jax_mod.local_devices()
            if devs:
                dev = devs[0]
                snap["jax_platform"] = str(getattr(dev, "platform", "") or "")
                mstats_fn = getattr(dev, "memory_stats", None)
                if callable(mstats_fn):
                    mstats = mstats_fn() or {}
                    if isinstance(mstats, dict):
                        snap["jax_bytes_in_use"] = _safe_int(mstats.get("bytes_in_use"))
                        snap["jax_peak_bytes_in_use"] = _safe_int(mstats.get("peak_bytes_in_use"))
                        snap["jax_bytes_limit"] = _safe_int(mstats.get("bytes_limit"))
                        snap["jax_pool_bytes"] = _safe_int(mstats.get("pool_bytes"))
        except Exception:
            pass
    return snap


def _json_default(obj: Any) -> Any:
    if hasattr(obj, "item") and callable(obj.item):
        try:
            return obj.item()
        except Exception:
            pass
    return str(obj)


class TelemetryRecorder:
    """Lock-free single-writer append-only JSONL telemetry stream."""

    def __init__(
        self,
        design_path: str,
        *,
        invocation_id: str | None = None,
        role: str = "worker",
        worker_id: int | None = None,
        device_id: str | None = None,
        enabled: bool | None = None,
        file_prefix: str | None = None,
    ) -> None:
        self.enabled = telemetry_enabled() if enabled is None else bool(enabled)
        self.invocation_id = str(invocation_id or "default")
        self.role = str(role)
        self.worker_id = worker_id
        self.device_id = device_id
        self.host_id = socket.gethostname()
        self.pid = os.getpid()
        self._event_seq = 0
        self._lock = threading.Lock()
        self._fh = None
        self.file_path: str | None = None

        if not self.enabled:
            return

        tdir = telemetry_dir(design_path, self.invocation_id)
        try:
            os.makedirs(tdir, exist_ok=True)
            if file_prefix:
                fname = f"{file_prefix}-{self.pid}.jsonl"
            elif self.role == "worker":
                wid = 0 if worker_id is None else int(worker_id)
                fname = f"worker-{wid:02d}-{self.pid}.jsonl"
            else:
                fname = f"{self.role}-{self.pid}.jsonl"
            self.file_path = os.path.join(tdir, fname)
            self._fh = open(self.file_path, "a", encoding="utf-8", buffering=65536)
        except OSError as exc:
            warnings.warn(
                f"Telemetry recorder could not open {self.file_path} ({exc}); disabling telemetry.",
                RuntimeWarning,
            )
            self.enabled = False
            self._fh = None
            self.file_path = None

    def emit(self, kind: str, *, flush: bool = False, **fields: Any) -> None:
        if not self.enabled or self._fh is None:
            return
        with self._lock:
            self._event_seq += 1
            record: dict[str, Any] = {
                "v": SCHEMA_VERSION,
                "kind": str(kind),
                "invocation_id": self.invocation_id,
                "host_id": self.host_id,
                "pid": self.pid,
                "role": self.role,
                "worker_id": self.worker_id,
                "device_id": self.device_id,
                "event_seq": self._event_seq,
                "mono_ns": time.monotonic_ns(),
                "utc_ns": time.time_ns(),
            }
            record.update(fields)
            try:
                self._fh.write(json.dumps(record, default=_json_default, separators=(",", ":")) + "\n")
                if flush:
                    self._fh.flush()
            except OSError:
                pass

    def flush(self) -> None:
        if not self.enabled or self._fh is None:
            return
        with self._lock:
            try:
                self._fh.flush()
            except OSError:
                pass

    def close(self) -> None:
        with self._lock:
            fh = self._fh
            self._fh = None
            self.enabled = False
        if fh is not None:
            try:
                fh.flush()
                fh.close()
            except OSError:
                pass


class TrajectoryTelemetry:
    """Exhaustive single-attempt stage accumulator (zero black holes).

    Maintains a single non-overlapping top-level cursor ``_cursor_ns`` so adjacent
    phases share exact transition timestamps, plus detailed sub-stage timings for AF2
    design and MPNN validation.
    """

    TOP_LEVEL_STAGES = (
        "claim_sched_s",
        "af2_design_total_s",
        "traj_relax_s",
        "traj_score_s",
        "mpnn_gen_s",
        "val_prep_complex_s",
        "mpnn_loop_total_s",
        "traj_cleanup_s",
    )

    def __init__(
        self,
        *,
        attempt_index: int = 0,
        claim_id: str | None = None,
        start_mono_ns: int | None = None,
        start_utc_ns: int | None = None,
    ) -> None:
        now_ns = time.monotonic_ns() if start_mono_ns is None else int(start_mono_ns)
        self.start_mono_ns = now_ns
        self.start_utc_ns = time.time_ns() if start_utc_ns is None else int(start_utc_ns)
        self._cursor_ns = now_ns
        self._active_stage: str = "claim_sched_s"
        self.attempt_index = int(attempt_index)
        self.claim_id = claim_id
        self.design_name: str | None = None
        self.L_target: int | None = None
        self.L_binder: int | None = None
        self.N_total: int | None = None
        self.seed: int | None = None
        self.design_algorithm: str | None = None
        self.beta_optimised: bool = False
        self.beta_pct: float | None = None
        self.exit_gate: str = "UNKNOWN"
        self.natural_exit_gate: str | None = None
        self.gates_bypassed: bool = False
        self.design_cache_hit: bool | None = None
        self.design_residency: str | None = None
        self.design_padded_capacity: int | None = None
        self.val_complex_cache_hit: bool | None = None
        self.val_monomer_cache_hit: bool | None = None
        self.val_complex_padded_capacity: int | None = None
        self.val_monomer_padded_capacity: int | None = None
        self.status: str = "in_progress"

        # Non-overlapping top-level stage durations (seconds).
        self.stages: dict[str, float] = {k: 0.0 for k in self.TOP_LEVEL_STAGES}
        # Monotonic (start_mono_ns, end_mono_ns) spans for overlap / concurrency analysis.
        self.spans: list[dict[str, Any]] = []
        # Detailed sub-stages inside af2_design_total_s and mpnn_loop_total_s.
        self.sub_stages: dict[str, float] = {
            "af2_prepare_s": 0.0,
            "af2_design_alg_s": 0.0,
            "af2_s1a_logits50_s": 0.0,
            "af2_beta_dssp_s": 0.0,
            "af2_s1b_logits_s": 0.0,
            "af2_s2_soft_s": 0.0,
            "af2_s3_hard_s": 0.0,
            "af2_s4_greedy_s": 0.0,
            "traj_post_io_s": 0.0,
            "af2_complex_m1_s": 0.0,
            "af2_complex_m2plus_s": 0.0,
            "ipsae_val_s": 0.0,
            "mpnn_relax_s": 0.0,
            "mpnn_score_s": 0.0,
            "mpnn_tmol_async_wait_s": 0.0,
            "mpnn_pyrosetta_async_wait_s": 0.0,
            "val_prep_monomer_s": 0.0,
            "af2_monomer_s": 0.0,
            "monomer_align_rmsd_s": 0.0,
            "mpnn_csv_filter_io_s": 0.0,
        }
        # Overlapped background work durations (reported separately; never summed into foreground stages).
        self.async_work: dict[str, float] = {
            "tmol_relax_bg_s": 0.0,
            "tmol_score_bg_s": 0.0,
            "pyrosetta_relax_bg_s": 0.0,
            "pyrosetta_score_bg_s": 0.0,
        }
        # Iteration step summaries (isolating iter_0 compile/deserialization).
        self.step_stats: dict[str, Any] = {
            "s1_iter0_s": None,
            "s1_iter_median_s": None,
            "s1_iter_p95_s": None,
            "s1_n_iters": 0,
            "s4_iter0_s": None,
            "s4_iter_median_s": None,
            "s4_eval_count": 0,
            "val_m1_iter0_s": None,
            "val_mono_iter0_s": None,
        }
        self.counts: dict[str, int] = {
            "n_mpnn_raw": 0,
            "n_mpnn_eligible": 0,
            "n_mpnn_unseen": 0,
            "n_mpnn_attempted": 0,
            "n_mpnn_m1_passed": 0,
            "n_mpnn_af2_passed": 0,
            "n_mpnn_relax_submitted": 0,
            "n_mpnn_accepted": 0,
            "n_mpnn_rejected": 0,
            "n_mpnn_nonfinite_skipped": 0,
            "n_mpnn_skipped_cap": 0,
        }
        self.memory: dict[str, Any] = {}
        self.early_exit: dict[str, Any] | None = None

    def record_design_residency(self, seen_lengths, *, adopted: bool = False, cache_enabled: bool = True):
        """Distinguish a return after eviction from a worker's first compilation of a shape/bucket.

        These labels describe the live resident model only (not executable/disk-cache hits).
        """
        del adopted, cache_enabled
        if self.L_binder is None or self.design_cache_hit is None:
            return
        shape_key = (
            ("pad", int(self.design_padded_capacity))
            if self.design_padded_capacity is not None
            else int(self.L_binder)
        )
        if self.design_cache_hit:
            self.design_residency = "resident"
        else:
            self.design_residency = "reentry" if shape_key in seen_lengths else "first_use"
        seen_lengths.add(shape_key)

    def set_active_stage(self, stage_key: str) -> None:
        self._active_stage = str(stage_key)

    def mark_stage(
        self,
        stage_key: str,
        *,
        end_mono_ns: int | None = None,
        next_stage: str | None = None,
    ) -> float:
        """Advance the non-overlapping top-level cursor and accumulate into ``stage_key``."""
        now_ns = time.monotonic_ns() if end_mono_ns is None else int(end_mono_ns)
        dur_ns = max(0, now_ns - self._cursor_ns)
        dur_s = dur_ns / 1e9
        self.stages[stage_key] = self.stages.get(stage_key, 0.0) + dur_s
        if dur_ns > 0:
            self.spans.append({
                "stage": stage_key,
                "start_mono_ns": self._cursor_ns,
                "end_mono_ns": now_ns,
                "dur_s": round(dur_s, 6),
            })
        self._cursor_ns = now_ns
        self._active_stage = str(next_stage) if next_stage is not None else "traj_cleanup_s"
        return dur_s

    def add_sub(self, key: str, dur_s: float) -> None:
        self.sub_stages[key] = self.sub_stages.get(key, 0.0) + max(0.0, float(dur_s))

    def add_async_work(self, key: str, dur_s: float) -> None:
        """Accumulate overlapped background work duration separately from foreground stages."""
        self.async_work[key] = self.async_work.get(key, 0.0) + max(0.0, float(dur_s))

    def record_step_durations(self, prefix: str, durations_s: list[float]) -> None:
        if not durations_s:
            return
        vals = [float(x) for x in durations_s if x is not None and x >= 0.0]
        if not vals:
            return
        self.step_stats[f"{prefix}_iter0_s"] = round(vals[0], 6)
        warm = vals[1:] if len(vals) > 1 else vals
        self.step_stats[f"{prefix}_iter_median_s"] = round(float(statistics.median(warm)), 6)
        if prefix == "s1":
            s_warm = sorted(warm)
            p95_idx = min(len(s_warm) - 1, int(0.95 * (len(s_warm) - 1)))
            self.step_stats["s1_iter_p95_s"] = round(float(s_warm[p95_idx]), 6)
            self.step_stats["s1_n_iters"] = len(vals)
        elif prefix == "s4":
            self.step_stats["s4_eval_count"] = len(vals)

    def to_record(self, *, end_mono_ns: int | None = None, trailing_stage: str | None = None) -> dict[str, Any]:
        now_ns = time.monotonic_ns() if end_mono_ns is None else int(end_mono_ns)
        # Close any remaining trailing time into the active stage (or explicit trailing_stage).
        if now_ns > self._cursor_ns:
            self.mark_stage(trailing_stage or self._active_stage or "traj_cleanup_s", end_mono_ns=now_ns)
        dur_total_s = max(0.0, (now_ns - self.start_mono_ns) / 1e9)
        summed = sum(self.stages.values())
        unaccounted_s = dur_total_s - summed
        return {
            "attempt_index": self.attempt_index,
            "claim_id": self.claim_id,
            "design_name": self.design_name,
            "L_target": self.L_target,
            "L_binder": self.L_binder,
            "N_total": self.N_total,
            "seed": self.seed,
            "design_algorithm": self.design_algorithm,
            "beta_optimised": self.beta_optimised,
            "beta_pct": self.beta_pct,
            "exit_gate": self.exit_gate,
            "natural_exit_gate": self.natural_exit_gate,
            "gates_bypassed": self.gates_bypassed,
            "design_cache_hit": self.design_cache_hit,
            "design_residency": self.design_residency,
            "design_padded_capacity": self.design_padded_capacity,
            "val_complex_cache_hit": self.val_complex_cache_hit,
            "val_monomer_cache_hit": self.val_monomer_cache_hit,
            "val_complex_padded_capacity": self.val_complex_padded_capacity,
            "val_monomer_padded_capacity": self.val_monomer_padded_capacity,
            "status": self.status,
            "start_mono_ns": self.start_mono_ns,
            "end_mono_ns": now_ns,
            "start_utc_ns": self.start_utc_ns,
            "end_utc_ns": time.time_ns(),
            "dur_total_s": round(dur_total_s, 6),
            "unaccounted_s": round(unaccounted_s, 6),
            "stages": {k: round(v, 6) for k, v in self.stages.items()},
            "sub_stages": {k: round(v, 6) for k, v in self.sub_stages.items()},
            "async_work": {k: round(v, 6) for k, v in self.async_work.items()},
            "step_stats": dict(self.step_stats),
            "counts": dict(self.counts),
            "spans": self.spans,
            "memory": self.memory,
            **({"early_exit": self.early_exit} if self.early_exit is not None else {}),
        }


class DeviceTelemetrySampler:
    """Background hardware time-series recorder (CUDA 1 Hz nvidia-smi pipe or macOS 2 s vm_stat)."""

    def __init__(
        self,
        design_path: str,
        *,
        invocation_id: str | None = None,
        platform_mode: str = "auto",
        gpu_uuids: list[str] | None = None,
        interval_seconds: float = 1.0,
        enabled: bool | None = None,
    ) -> None:
        self.enabled = telemetry_enabled() if enabled is None else bool(enabled)
        self.design_path = design_path
        self.invocation_id = str(invocation_id or "default")
        self.gpu_uuids = {str(u).strip() for u in (gpu_uuids or []) if str(u).strip()}
        self.interval_seconds = max(0.5, float(interval_seconds))
        if platform_mode == "auto":
            self.platform_mode = "metal" if sys.platform == "darwin" else "cuda"
        else:
            self.platform_mode = str(platform_mode).lower()

        self._stop_event = threading.Event()
        self._proc_lock = threading.Lock()
        self._thread: threading.Thread | None = None
        self._proc: subprocess.Popen[str] | None = None
        self._recorder: TelemetryRecorder | None = None

    def start(self) -> None:
        if not self.enabled or self._thread is not None:
            return
        self._recorder = TelemetryRecorder(
            self.design_path,
            invocation_id=self.invocation_id,
            role="device",
            file_prefix="device",
            enabled=True,
        )
        if not self._recorder.enabled:
            self._recorder = None
            return
        target = self._run_metal_loop if self.platform_mode == "metal" else self._run_cuda_loop
        self._thread = threading.Thread(target=target, name="fbc-device-telemetry", daemon=True)
        self._thread.start()

    def _run_cuda_loop(self) -> None:
        rec = self._recorder
        if rec is None:
            return
        if shutil.which("nvidia-smi") is None:
            rec.emit("device_sampler_unavailable", platform="cuda", reason="nvidia_smi_missing", flush=True)
            return
        interval_int = max(1, int(round(self.interval_seconds)))
        cmd = [
            "nvidia-smi",
            "--query-gpu=index,uuid,utilization.gpu,utilization.memory,memory.used,memory.total,power.draw,clocks.current.sm,temperature.gpu",
            "--format=csv,noheader,nounits",
            "-l",
            str(interval_int),
        ]
        with self._proc_lock:
            if self._stop_event.is_set():
                return
            try:
                proc = subprocess.Popen(
                    cmd,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.DEVNULL,
                    text=True,
                    bufsize=1,
                )
                self._proc = proc
            except OSError:
                rec.emit("device_sampler_unavailable", platform="cuda", reason="nvidia_smi_missing", flush=True)
                return

        stdout = proc.stdout
        if stdout is None:
            return
        n_lines = 0
        try:
            for raw_line in stdout:
                if self._stop_event.is_set():
                    break
                parts = [p.strip() for p in raw_line.strip().split(",")]
                if len(parts) < 9:
                    continue
                gpu_idx, gpu_uuid = parts[0], parts[1]
                if self.gpu_uuids and gpu_uuid not in self.gpu_uuids and gpu_idx not in self.gpu_uuids:
                    continue
                used_mib = _safe_float(parts[4])
                total_mib = _safe_float(parts[5])
                n_lines += 1
                rec.emit(
                    "device_sample",
                    flush=(n_lines % 10 == 0),
                    platform="cuda",
                    gpu_index=_safe_int(gpu_idx),
                    gpu_uuid=gpu_uuid,
                    gpu_util_pct=_safe_float(parts[2]),
                    memory_util_pct=_safe_float(parts[3]),
                    device_used_bytes=int(used_mib * 1024 * 1024) if used_mib is not None else None,
                    device_total_bytes=int(total_mib * 1024 * 1024) if total_mib is not None else None,
                    power_w=_safe_float(parts[6]),
                    sm_clock_mhz=_safe_float(parts[7]),
                    temperature_c=_safe_float(parts[8]),
                )
        except Exception:
            pass

    def _run_metal_loop(self) -> None:
        rec = self._recorder
        if rec is None:
            return
        poll_s = max(2.0, self.interval_seconds)
        n_samples = 0
        while not self._stop_event.is_set():
            t0 = time.monotonic_ns()
            vm = sample_macos_vm_stat()
            sample_dur_ns = time.monotonic_ns() - t0
            if vm is not None:
                n_samples += 1
                metal_snap = _collect_metal_telemetry_snapshot_impl(vm_stat=vm)
                extra_metal = {k: v for k, v in metal_snap.items() if k not in vm and v is not None}
                rec.emit(
                    "device_sample",
                    flush=(n_samples % 5 == 0),
                    platform="metal",
                    sample_duration_ns=sample_dur_ns,
                    **vm,
                    **extra_metal,
                )
            self._stop_event.wait(timeout=poll_s)

    def stop(self) -> None:
        self._stop_event.set()
        with self._proc_lock:
            proc = self._proc
            self._proc = None
        if proc is not None:
            if proc.poll() is None:
                try:
                    proc.terminate()
                    proc.wait(timeout=2.0)
                except Exception:
                    try:
                        proc.kill()
                        proc.wait(timeout=2.0)
                    except Exception:
                        pass
            if proc.stdout is not None:
                try:
                    proc.stdout.close()
                except Exception:
                    pass
        thread = self._thread
        self._thread = None
        if thread is not None and thread.is_alive():
            thread.join(timeout=3.0)
        if self._recorder is not None:
            self._recorder.close()
            self._recorder = None


def collect_host_manifest(
    *,
    design_path: str | None = None,
    worker_count: int = 1,
    scoring_backend: str | None = None,
    cache_enabled: bool = False,
    memory_cap: float | None = None,
    fast_kernels_enabled: bool = True,
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Collect lightweight stdlib host/environment metadata for the invocation manifest."""
    info: dict[str, Any] = {
        "os": platform.platform(),
        "machine": platform.machine(),
        "python_version": platform.python_version(),
        "cpu_count": os.cpu_count(),
        "worker_count": int(worker_count),
        "scoring_backend": scoring_backend,
        "cache_enabled": bool(cache_enabled),
        "memory_cap": _safe_float(memory_cap),
        "fast_kernels_enabled": bool(fast_kernels_enabled),
        "xla_mem_fraction": os.environ.get("XLA_PYTHON_CLIENT_MEM_FRACTION"),
        "xla_preallocate": os.environ.get("XLA_PYTHON_CLIENT_PREALLOCATE"),
        "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES"),
        "cuda_max_unchunked_len": os.environ.get("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"),
        "metal_budget_mb": os.environ.get("METALJAX_MEM_BUDGET_MB"),
        "metal_sys_mb": os.environ.get("METALJAX_MEM_SYS_MB"),
        "metal_cbuf_profile": os.environ.get("FREEBINDCRAFT_METAL_CBUF_PROFILE"),
        "metal_cbuf_ops": _safe_int(os.environ.get("MLX_MAX_OPS_PER_BUFFER")) if sys.platform == "darwin" else None,
        "metal_cbuf_mb": _safe_int(os.environ.get("MLX_MAX_MB_PER_BUFFER")) if sys.platform == "darwin" else None,
        "metal_selftest_cache_disabled": (
            os.environ.get("FREEBINDCRAFT_METAL_NO_SELFTEST_CACHE")
            if sys.platform == "darwin"
            else None
        ),
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        "design_path": os.path.abspath(design_path) if design_path else None,
        "mono_anchor_ns": time.monotonic_ns(),
        "utc_anchor_ns": time.time_ns(),
    }
    jax_mod = sys.modules.get("jax")
    if jax_mod is not None:
        info["jax_version"] = getattr(jax_mod, "__version__", None)
        try:
            devs = jax_mod.local_devices()
            if devs:
                info["jax_device_kind"] = str(getattr(devs[0], "device_kind", "") or "")
                info["jax_platform"] = str(getattr(devs[0], "platform", "") or "")
        except Exception:
            pass
    if sys.platform == "darwin":
        metal_snap = collect_metal_telemetry_snapshot()
        info["metal_plugin_caps"] = metal_snap["metal_plugin_caps"]
        info["metal_plugin_version"] = metal_snap["metal_plugin_version"]
    if extra:
        info.update(extra)
    return info
