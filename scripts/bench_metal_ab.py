#!/usr/bin/env python3
# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Hermetic interleaved Metal A/B, ablation, capacity, and campaign benchmark harness.

Pure Python standard library coordinator (never imports JAX, NumPy, or Metal in the
parent process) that launches every arm measurement in a fresh isolated subprocess:

  - Explicit per-arm ``--python-a/--python-b``, ``--repo-a/--repo-b``, and
    ``--env-a/--env-b`` so interleaved A/B runs can compare distinct virtualenvs and
    git checkouts (e.g. ``fbc5`` + ``master`` vs ``fbc7`` + ``feat/apple-silicon-fbc7``)
    or single-factor env flag ablations within the same checkout.
  - Darwin ``proc_pid_rusage(RUSAGE_INFO_V4)`` live 50 ms polling for peak
    ``ri_phys_footprint``, ``vm_stat`` ``Pageouts:`` deltas, MLX allocator stats
    (``active/cache/peak``), ``metal_plugin_identity()`` (``caps``, ``version``),
    cold compile + warm steady median/IQR, ``METALJAX_TIMING=1`` breakdown, and
    numerical loss/gradient/pLDDT/i_pTM parity.

Modes:
  ab         Interleaved (A, B, A, B, ...) AF2 grad + val microbenchmark on PDL1.pdb.
  ablations  Single-factor interleaved A/B suite: cbuf_100_128, trimul_fused_ln,
             pair_trans_nax, evo_post_op, msacol_nseq1, sm_pruning, align4, eigh_align,
             val_batch (B=2 complex / B=10 monomer).
  capacity   Isolated fresh-subprocess ladder across N=640, 768, 896, 1024, 1280
             (grad + val) reporting pass/oom, step time, peak footprint, and pageouts.
  campaign   Interleaved end-to-end PD-L1 short campaign via bindcraft.py measuring
             warm traj/hr, peak footprint, and pageouts.
"""
from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
import ctypes
from dataclasses import dataclass, field
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import signal
import statistics
import subprocess
import sys
import tempfile
import threading
import time
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
SCHEMA_VERSION = "fbc_metal_ab_v1"

DEFAULT_CAPACITY_LENS: tuple[int, ...] = (640, 768, 896, 1024, 1280)
ALL_ABLATIONS: tuple[str, ...] = (
    "cbuf_100_128",
    "trimul_fused_ln",
    "pair_trans_nax",
    "evo_post_op",
    "msacol_nseq1",
    "sm_pruning",
    "align4",
    "eigh_align",
    "val_batch",
)

SANITIZED_ENV_PREFIXES: tuple[str, ...] = (
    "FREEBINDCRAFT_",
    "BINDCRAFT_",
    "JAX_",
    "METALJAX_",
    "MLX_",
    "XLA_",
    "AFM_",
)
SANITIZED_ENV_KEYS: frozenset[str] = frozenset({
    "PYTHONPATH",
    "PYTHONOPTIMIZE",
    "PYTEST_ADDOPTS",
    "TRITON_CACHE_DIR",
    "CUDA_CACHE_PATH",
    "CUDA_CACHE_DISABLE",
    "ALPHAFOLD_DATA_DIR",
})

# Canonical 20-AA repeating motif used for deterministic validation sequences.
_FIXED_SEQ_ALPHABET = "AEKLRDVIQSTNGYFMWPHC"
_RUSAGE_INFO_V4 = 4
_DARWIN_LIBSYSTEM = None
_DARWIN_RUSAGE_LOCK = threading.Lock()


# ---------------------------------------------------------------------------
# Darwin telemetry (pure stdlib ctypes + vm_stat + METALJAX_TIMING parser)
# ---------------------------------------------------------------------------

class _DarwinRUsageInfoV4(ctypes.Structure):
    """Exact macOS `<sys/resource.h>` `struct rusage_info_v4` (296 bytes)."""

    _fields_ = [
        ("ri_uuid", ctypes.c_uint8 * 16),
        ("ri_user_time", ctypes.c_uint64),
        ("ri_system_time", ctypes.c_uint64),
        ("ri_pkg_idle_wkups", ctypes.c_uint64),
        ("ri_interrupt_wkups", ctypes.c_uint64),
        ("ri_pageins", ctypes.c_uint64),
        ("ri_wired_size", ctypes.c_uint64),
        ("ri_resident_size", ctypes.c_uint64),
        ("ri_phys_footprint", ctypes.c_uint64),
        ("ri_proc_start_abstime", ctypes.c_uint64),
        ("ri_proc_exit_abstime", ctypes.c_uint64),
        ("ri_child_user_time", ctypes.c_uint64),
        ("ri_child_system_time", ctypes.c_uint64),
        ("ri_child_pkg_idle_wkups", ctypes.c_uint64),
        ("ri_child_interrupt_wkups", ctypes.c_uint64),
        ("ri_child_pageins", ctypes.c_uint64),
        ("ri_child_elapsed_abstime", ctypes.c_uint64),
        ("ri_diskio_bytesread", ctypes.c_uint64),
        ("ri_diskio_byteswritten", ctypes.c_uint64),
        ("ri_cpu_time_qos_default", ctypes.c_uint64),
        ("ri_cpu_time_qos_maintenance", ctypes.c_uint64),
        ("ri_cpu_time_qos_background", ctypes.c_uint64),
        ("ri_cpu_time_qos_utility", ctypes.c_uint64),
        ("ri_cpu_time_qos_legacy", ctypes.c_uint64),
        ("ri_cpu_time_qos_user_initiated", ctypes.c_uint64),
        ("ri_cpu_time_qos_user_interactive", ctypes.c_uint64),
        ("ri_billed_system_time", ctypes.c_uint64),
        ("ri_serviced_system_time", ctypes.c_uint64),
        ("ri_logical_writes", ctypes.c_uint64),
        ("ri_lifetime_max_phys_footprint", ctypes.c_uint64),
        ("ri_instructions", ctypes.c_uint64),
        ("ri_cycles", ctypes.c_uint64),
        ("ri_billed_energy", ctypes.c_uint64),
        ("ri_serviced_energy", ctypes.c_uint64),
        ("ri_interval_max_phys_footprint", ctypes.c_uint64),
        ("ri_runnable_time", ctypes.c_uint64),
    ]


def _get_darwin_libsystem():
    global _DARWIN_LIBSYSTEM
    if sys.platform != "darwin":
        return None
    with _DARWIN_RUSAGE_LOCK:
        if _DARWIN_LIBSYSTEM is None:
            lib = ctypes.CDLL("/usr/lib/libSystem.B.dylib")
            fn = lib.proc_pid_rusage
            fn.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_void_p]
            fn.restype = ctypes.c_int
            _DARWIN_LIBSYSTEM = lib
        return _DARWIN_LIBSYSTEM


def sample_darwin_pid_rusage(pid: int) -> dict[str, int] | None:
    """Return physical footprint & RSS bytes for `pid` via `proc_pid_rusage(RUSAGE_INFO_V4)`."""
    if sys.platform != "darwin":
        return None
    try:
        lib = _get_darwin_libsystem()
        if lib is None:
            return None
        info = _DarwinRUsageInfoV4()
        rc = lib.proc_pid_rusage(int(pid), _RUSAGE_INFO_V4, ctypes.byref(info))
        if rc != 0:
            return None
        return {
            "phys_footprint_bytes": int(info.ri_phys_footprint),
            "lifetime_max_phys_footprint_bytes": int(info.ri_lifetime_max_phys_footprint),
            "resident_size_bytes": int(info.ri_resident_size),
            "wired_size_bytes": int(info.ri_wired_size),
        }
    except (OSError, AttributeError, ValueError):
        return None


def parse_vm_stat_pageouts(text: str | None) -> int | None:
    """Parse cumulative `Pageouts:` counter from macOS `vm_stat` output."""
    if not text:
        return None
    m = re.search(r"^\s*Pageouts:\s*([0-9]+)\.", text, re.MULTILINE)
    if not m:
        return None
    try:
        return int(m.group(1))
    except ValueError:
        return None


def read_macos_pageouts() -> int | None:
    if sys.platform != "darwin":
        return None
    try:
        out = subprocess.check_output(
            ["/usr/bin/vm_stat"],
            text=True,
            stderr=subprocess.DEVNULL,
            timeout=2.0,
            env=dict(os.environ, LC_ALL="C"),
        )
        return parse_vm_stat_pageouts(out)
    except (OSError, subprocess.SubprocessError):
        return None


def parse_metaljax_timing(output: str) -> dict[str, Any] | None:
    """Parse `METALJAX_TIMING=1` lines across legacy summary, fbc4, and fbc6/fbc7 formats."""
    if not output:
        return None
    line_re = re.compile(
        r"dispatches=(?P<dispatches>\d+)\s+"
        r"cbufs=(?P<cbufs>\d+)\(\+empty\s+(?P<empty_cbufs>\d+)\)\s+"
        r"gpu_busy_ms=(?P<gpu_busy_ms>[0-9.]+)\(sum\s+(?P<gpu_busy_sum_ms>[0-9.]+)\)\s+"
        r"gpu_idle_ms=(?P<gpu_idle_ms>[0-9.]+)\s+"
        r"gap_ms=(?P<gap_ms>[0-9.]+)\s+"
        r"queue_ms=(?P<queue_ms>[0-9.]+)\s+"
        r"wall_ms=(?P<wall_ms>[0-9.]+)"
        r"(?:\s+pending=(?P<pending>\d+))?"
        r"(?:\s+slice_update_donated=(?P<slice_update_donated>\d+))?"
        r"(?:\s+slice_update_copied=(?P<slice_update_copied>\d+))?"
    )
    entries: list[dict[str, Any]] = []
    for m in line_re.finditer(output):
        busy = float(m.group("gpu_busy_ms"))
        idle = float(m.group("gpu_idle_ms"))
        denom = busy + idle
        item: dict[str, Any] = {
            "dispatches": int(m.group("dispatches")),
            "cbufs": int(m.group("cbufs")),
            "empty_cbufs": int(m.group("empty_cbufs")),
            "gpu_busy_ms": busy,
            "gpu_busy_sum_ms": float(m.group("gpu_busy_sum_ms")),
            "gpu_idle_ms": idle,
            "gap_ms": float(m.group("gap_ms")),
            "queue_ms": float(m.group("queue_ms")),
            "wall_ms": float(m.group("wall_ms")),
            "gpu_busy_pct": round((busy / denom) * 100.0, 2) if denom > 0 else None,
        }
        for opt_k in ("pending", "slice_update_donated", "slice_update_copied"):
            raw = m.group(opt_k)
            if raw is not None:
                item[opt_k] = int(raw)
        entries.append(item)

    prefix_re = re.compile(r"\[metaljax-timing\]\s+(?P<fn>[^:\s]+):\s*(?P<rest>.+)")
    kv_re = re.compile(
        r"(?P<key>[A-Za-z_][A-Za-z0-9_]*)=(?P<val>[-+]?[0-9]+(?:\.[0-9]+)?)(?:ms|mb|mib)?\b",
        re.IGNORECASE,
    )
    int_keys = frozenset({
        "disp", "dispatches", "cbufs", "empty_cbufs", "pending",
        "slice_update_donated", "slice_update_copied",
    })
    fbc6_markers = frozenset({
        "disp", "dispatches", "cbufs", "gpu_busy_ms", "gpu_idle_ms", "foot_mb", "peak_foot_mb",
    })
    call_entries: list[dict[str, Any]] = []
    for line in output.splitlines():
        pm = prefix_re.search(line)
        if not pm:
            continue
        kvs = list(kv_re.finditer(pm.group("rest")))
        if not kvs:
            continue
        call_item: dict[str, Any] = {"fn": pm.group("fn")}
        seen_keys: set[str] = set()
        for km in kvs:
            k = km.group("key").lower()
            raw_v = km.group("val")
            seen_keys.add(k)
            call_item[k] = int(raw_v) if (k in int_keys and "." not in raw_v) else float(raw_v)
            if k == "disp":
                call_item["dispatches"] = int(call_item[k])
        call_item["format"] = "fbc6+" if (seen_keys & fbc6_markers) else "fbc4"
        busy_c = call_item.get("gpu_busy_ms")
        idle_c = call_item.get("gpu_idle_ms")
        if busy_c is not None and idle_c is not None:
            denom_c = float(busy_c) + float(idle_c)
            call_item["gpu_busy_pct"] = round((float(busy_c) / denom_c) * 100.0, 2) if denom_c > 0 else None
        call_entries.append(call_item)

    if not entries and not call_entries:
        return None
    if not entries:
        return {
            "last": call_entries[-1],
            "count": len(call_entries),
            "entries": call_entries,
            "format": call_entries[-1]["format"],
        }
    out: dict[str, Any] = {"last": entries[-1], "count": len(entries), "entries": entries}
    if call_entries:
        out["call_entries"] = call_entries
    return out


# ---------------------------------------------------------------------------
# Spec parsing, hermetic env, fixtures, and subprocess monitoring
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ArmSpec:
    label: str
    python: str
    repo_dir: str
    env: dict[str, str] = field(default_factory=dict)


@dataclass(frozen=True)
class CaseSpec:
    name: str
    target_pdb: str
    binder_len: int
    total_n: int | None = None
    hotspot: str | None = None
    grad_model: str = "model_1_multimer_v3"
    grad_recycles: int = 1
    val_model: str = "model_4_multimer_v3"
    val_recycles: int = 3
    val_batch_complex: int = 1
    val_batch_monomer: int = 1
    subbatch_size: str | int | None = "auto"


def parse_env_spec(raw_items: str | Sequence[str] | None) -> dict[str, str]:
    """Parse ``KEY=VAL,KEY2=VAL2`` or JSON object string(s) into a flat env dict."""
    if not raw_items:
        return {}
    items = [raw_items] if isinstance(raw_items, str) else list(raw_items)
    env: dict[str, str] = {}
    for raw in items:
        text = str(raw or "").strip()
        if not text:
            continue
        if text.startswith("{"):
            parsed = json.loads(text)
            if not isinstance(parsed, dict):
                raise ValueError(f"JSON env spec must be an object, got {type(parsed).__name__}")
            for k, v in parsed.items():
                key = str(k).strip()
                if not key:
                    raise ValueError(f"Empty env key in {text!r}")
                env[key] = str(v)
            continue
        for tok in text.split(","):
            part = tok.strip()
            if not part:
                continue
            if "=" not in part:
                raise ValueError(f"Expected KEY=VAL in env spec {text!r}, got {part!r}")
            k, v = part.split("=", 1)
            key = k.strip()
            if not key:
                raise ValueError(f"Empty env key in env spec {text!r}")
            env[key] = v.strip()
    return env


def make_hermetic_env(
    *,
    repo_dir: str,
    params_dir: str,
    isolation_root: str,
    extra_env: Mapping[str, str] | None = None,
    base_env: Mapping[str, str] | None = None,
) -> dict[str, str]:
    """Build a sanitized subprocess environment with explicit per-arm overrides applied last."""
    src = os.environ if base_env is None else base_env
    env: dict[str, str] = {}
    for k, v in src.items():
        if k in SANITIZED_ENV_KEYS or k.startswith(SANITIZED_ENV_PREFIXES):
            continue
        env[k] = v
    real_repo = os.path.realpath(repo_dir)
    env["PYTHONPATH"] = real_repo
    env["JAX_PLATFORMS"] = "metal"
    env["XDG_CACHE_HOME"] = os.path.join(isolation_root, "xdg_cache")
    env["MPLCONFIGDIR"] = os.path.join(isolation_root, "mpl_cache")
    env["JAX_COMPILATION_CACHE_DIR"] = os.path.join(isolation_root, "jax_cache")
    if params_dir:
        env["BINDCRAFT_AF2_PARAMS"] = os.path.realpath(params_dir)
    if extra_env:
        for k, v in extra_env.items():
            env[str(k)] = str(v)
    return env


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    except Exception:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def _resolve_params_dir(raw: str | None, repo_dir: str) -> str:
    if raw:
        return os.path.realpath(raw)
    env_p = (os.environ.get("BINDCRAFT_AF2_PARAMS") or "").strip()
    if env_p:
        return os.path.realpath(env_p)
    repo_p = Path(repo_dir).resolve()
    candidates = [repo_p / "params", REPO_ROOT / "params"]
    if repo_p.parent.name == ".worktrees":
        candidates.append(repo_p.parents[1] / "params")
    if REPO_ROOT.parent.name == ".worktrees":
        candidates.append(REPO_ROOT.parents[1] / "params")
    for cand in candidates:
        if cand.is_dir():
            return os.path.realpath(cand)
    return ""


def _extract_chain_residues(pdb_path: Path, chain_id: str = "A") -> list[list[str]]:
    residues: list[list[str]] = []
    cur_key: tuple[str, str] | None = None
    cur_lines: list[str] = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM  ") or len(line) < 54 or line[21] != chain_id:
            continue
        if line[16] not in (" ", "A"):
            continue
        res_key = (line[22:26].strip(), line[26].strip())
        if res_key != cur_key:
            if cur_lines:
                residues.append(cur_lines)
            cur_key = res_key
            cur_lines = [line]
        else:
            cur_lines.append(line)
    if cur_lines:
        residues.append(cur_lines)
    return [r for r in residues if {"N", "CA", "C", "O"}.issubset({ln[12:16].strip() for ln in r})]


def ensure_target_fixture(src_pdb: Path, fixtures_dir: Path, target_len: int) -> Path:
    """Create a deterministic, coordinate-complete single-chain-A target PDB of exact length."""
    fixtures_dir.mkdir(parents=True, exist_ok=True)
    src_res = _extract_chain_residues(src_pdb, "A")
    if not src_res:
        raise RuntimeError(f"Could not extract complete chain A residues from {src_pdb}")
    out_pdb = fixtures_dir / f"target_L{int(target_len)}.pdb"
    if len(src_res) == int(target_len):
        if not out_pdb.is_file():
            shutil.copy2(src_pdb, out_pdb)
        return out_pdb
    if out_pdb.is_file() and len(_extract_chain_residues(out_pdb, "A")) == int(target_len):
        return out_pdb

    out_lines: list[str] = []
    atom_serial = 1
    tile_size = len(src_res)
    for idx in range(int(target_len)):
        tile_idx = idx // tile_size
        res_lines = src_res[idx % tile_size]
        tx = (tile_idx % 3) * 55.0
        ty = ((tile_idx // 3) % 3) * 55.0
        tz = (tile_idx // 9) * 55.0
        res_seq = idx + 1
        for line in res_lines:
            x = float(line[30:38]) + tx
            y = float(line[38:46]) + ty
            z = float(line[46:54]) + tz
            tail = line[54:] if len(line) > 54 else "  1.00 20.00           C  "
            out_lines.append(
                f"ATOM  {atom_serial % 100000:5d} {line[12:16]} {line[17:20]} A{res_seq % 10000:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}{tail}"
            )
            atom_serial += 1
    out_lines.extend(["TER", "END"])
    _atomic_write_text(out_pdb, "\n".join(out_lines) + "\n")
    return out_pdb


def _extract_json_marker(stdout: str, marker: str = "FBC_METAL_AB_JSON:") -> dict[str, Any] | None:
    for line in reversed(stdout.splitlines()):
        idx = line.find(marker)
        if idx >= 0:
            payload = line[idx + len(marker):].strip()
            try:
                data = json.loads(payload)
                return data if isinstance(data, dict) else None
            except json.JSONDecodeError:
                continue
    return None


def _classify_failure(output: str, returncode: int | None, timed_out: bool) -> str:
    if timed_out:
        return "timeout"
    low = (output or "").lower()
    oom_markers = (
        "out of memory",
        "resource_exhausted",
        "insufficient memory",
        "failed to allocate",
        "metal memory budget",
        "exceeds recommended working set",
        "killed",
    )
    if returncode == -9 or returncode == 137 or any(m in low for m in oom_markers):
        return "oom"
    return "error"


def _run_monitored_subprocess(
    *,
    cmd: Sequence[str],
    cwd: str,
    env: Mapping[str, str],
    timeout_s: float,
    poll_interval_s: float = 0.05,
) -> dict[str, Any]:
    """Run a child subprocess with live Darwin `proc_pid_rusage(V4)` polling and `vm_stat` pageout delta."""
    pageouts_before = read_macos_pageouts()
    t0 = time.monotonic()
    proc = subprocess.Popen(
        list(cmd),
        cwd=cwd,
        env=dict(env),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        start_new_session=True,
    )
    peak_phys = 0
    peak_lifetime = 0
    peak_rss = 0
    saw_rusage = False
    stop_event = threading.Event()

    def _poll() -> None:
        nonlocal peak_phys, peak_lifetime, peak_rss, saw_rusage
        while not stop_event.is_set():
            snap = sample_darwin_pid_rusage(proc.pid)
            if snap is not None:
                saw_rusage = True
                if snap["phys_footprint_bytes"] > peak_phys:
                    peak_phys = snap["phys_footprint_bytes"]
                if snap["lifetime_max_phys_footprint_bytes"] > peak_lifetime:
                    peak_lifetime = snap["lifetime_max_phys_footprint_bytes"]
                if snap["resident_size_bytes"] > peak_rss:
                    peak_rss = snap["resident_size_bytes"]
            stop_event.wait(timeout=poll_interval_s)

    poller = threading.Thread(target=_poll, name="fbc-ab-rusage", daemon=True)
    poller.start()

    timed_out = False
    stdout = ""
    try:
        stdout, _ = proc.communicate(timeout=max(1.0, float(timeout_s)))
    except subprocess.TimeoutExpired:
        timed_out = True
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except OSError:
            pass
        try:
            stdout, _ = proc.communicate(timeout=5.0)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except OSError:
                pass
            stdout, _ = proc.communicate(timeout=5.0)
    finally:
        stop_event.set()
        poller.join(timeout=2.0)

    wall_s = time.monotonic() - t0
    pageouts_after = read_macos_pageouts()
    pageouts_delta = (
        max(0, pageouts_after - pageouts_before)
        if (pageouts_before is not None and pageouts_after is not None)
        else None
    )
    eff_peak_bytes = max(peak_phys, peak_lifetime) if saw_rusage else None
    return {
        "returncode": int(proc.returncode or 0) if not timed_out else -1,
        "timed_out": timed_out,
        "wall_s": round(wall_s, 4),
        "stdout": stdout or "",
        "telemetry": {
            "peak_phys_footprint_gib": round(eff_peak_bytes / float(1 << 30), 4) if eff_peak_bytes is not None else None,
            "peak_live_phys_footprint_gib": round(peak_phys / float(1 << 30), 4) if saw_rusage else None,
            "peak_lifetime_footprint_gib": round(peak_lifetime / float(1 << 30), 4) if saw_rusage else None,
            "peak_rss_gib": round(peak_rss / float(1 << 30), 4) if saw_rusage else None,
            "macos_pageouts_before": pageouts_before,
            "macos_pageouts_after": pageouts_after,
            "macos_pageouts_delta": pageouts_delta,
        },
    }


# ---------------------------------------------------------------------------
# Isolated AF2 grad/val child script
# ---------------------------------------------------------------------------

METAL_PROBE_CHILD_SCRIPT = r"""
import ctypes, hashlib, importlib.metadata, json, math, os, statistics, sys, time
from pathlib import Path

cfg = json.loads(sys.argv[1])
repo = os.path.realpath(os.environ["PYTHONPATH"].split(os.pathsep)[0])
sys.path = [repo] + [p for p in sys.path if os.path.realpath(p) != repo]

import functions as _fbc_functions
_actual_fn = os.path.realpath(_fbc_functions.__file__)
if not _actual_fn.startswith(repo + os.sep):
    raise RuntimeError(f"Out-of-tree functions import: {_actual_fn} vs {repo}")

import jax
import jax.numpy as jnp
import numpy as np

from functions import check_jax_gpu, load_helicity
from functions.colabdesign_utils import TrajectoryDesignRuntime, ValidationModelRuntime
from functions.generic_utils import load_af2_models, perform_advanced_settings_check


def _iqr(vals):
    s = sorted(vals)
    if len(s) >= 4:
        q = statistics.quantiles(s, n=4)
        return q[2] - q[0]
    return s[-1] - s[0] if s else 0.0


def _sync_tree(obj):
    if isinstance(obj, jax.Array):
        jax.block_until_ready(obj)
        return
    if isinstance(obj, (tuple, list)):
        for x in obj:
            _sync_tree(x)
        return
    if isinstance(obj, dict):
        for v in obj.values():
            _sync_tree(v)


def _find_loaded_dylib(substr):
    try:
        proc = ctypes.CDLL(None)
        img_count = proc._dyld_image_count
        img_count.restype = ctypes.c_uint32
        img_name = proc._dyld_get_image_name
        img_name.argtypes = [ctypes.c_uint32]
        img_name.restype = ctypes.c_char_p
        for i in range(img_count()):
            raw = img_name(i)
            if raw and substr in raw:
                return os.fsdecode(raw)
    except Exception:
        pass
    return None


def _collect_plugin_identity():
    ident = {}
    mu = sys.modules.get("functions.metal_utils")
    if mu is not None and callable(getattr(mu, "metal_plugin_identity", None)):
        try:
            ident = dict(mu.metal_plugin_identity() or {})
        except Exception:
            ident = {}
    if not ident.get("version"):
        try:
            ident["version"] = importlib.metadata.version("metaljax")
        except Exception:
            ident["version"] = "unknown"
    path = ident.get("path") or _find_loaded_dylib(b"libmetal_pjrt_native.dylib")
    if path and os.path.isfile(path):
        ident["path"] = path
        if not ident.get("sha256"):
            try:
                with open(path, "rb") as fh:
                    ident["sha256"] = hashlib.file_digest(fh, "sha256").hexdigest()
            except Exception:
                pass
        if not ident.get("caps"):
            try:
                lib = ctypes.CDLL(path)
                abi_fn = getattr(lib, "metaljax_fbc_kernels_abi", None)
                if abi_fn is not None:
                    abi_fn.argtypes = []
                    abi_fn.restype = ctypes.c_uint32
                    ident["caps"] = hex(int(abi_fn()))
            except Exception:
                pass
    return ident


def _collect_mlx_allocator_stats():
    mmp = sys.modules.get("functions.metal_memory_policy")
    if mmp is not None and callable(getattr(mmp, "query_metal_allocator_bytes", None)):
        try:
            st = mmp.query_metal_allocator_bytes()
            if isinstance(st, dict):
                return st
        except Exception:
            pass
    path = _find_loaded_dylib(b"libmetal_pjrt_native.dylib")
    if not path or not os.path.isfile(path):
        return None
    try:
        lib = ctypes.CDLL(path)
        ga = getattr(lib, "metaljax_get_active_memory", None)
        gc = getattr(lib, "metaljax_get_cache_memory", None)
        gp = getattr(lib, "metaljax_get_peak_memory", None)
        if ga is None or gc is None or gp is None:
            return None
        for fn in (ga, gc, gp):
            fn.argtypes = []
            fn.restype = ctypes.c_size_t
        active, cache, peak = int(ga()), int(gc()), int(gp())
        return {
            "active_bytes": active,
            "cache_bytes": cache,
            "peak_bytes": peak,
            "bytes_reserved": active + cache,
        }
    except Exception:
        return None


def _collect_self_rusage_footprint_gib():
    if sys.platform != "darwin":
        return None
    try:
        class _RI4(ctypes.Structure):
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
        lib = ctypes.CDLL("/usr/lib/libSystem.B.dylib")
        lib.proc_pid_rusage.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_void_p]
        lib.proc_pid_rusage.restype = ctypes.c_int
        info = _RI4()
        if lib.proc_pid_rusage(os.getpid(), 4, ctypes.byref(info)) == 0:
            return round(max(int(info.ri_phys_footprint), int(info.ri_lifetime_max_phys_footprint)) / float(1 << 30), 4)
    except Exception:
        pass
    return None


def _collect_jax_mem_stats():
    try:
        devs = jax.local_devices()
        if devs and hasattr(devs[0], "memory_stats"):
            raw = devs[0].memory_stats() or {}
            return {k: int(v) if isinstance(v, (int, np.integer)) else float(v) for k, v in raw.items() if isinstance(v, (int, float, np.number))}
    except Exception:
        pass
    return {}


def _finite_or_none(val):
    try:
        f = float(val)
        return f if math.isfinite(f) else None
    except Exception:
        return None


def _fixed_seq(length, offset=0):
    alpha = "AEKLRDVIQSTNGYFMWPHC"
    return "".join(alpha[(i * 7 + offset * 3) % len(alpha)] for i in range(int(length)))


os.environ["FREEBINDCRAFT_BENCH_BYPASS_DESIGN_GATES"] = "1"
active_kernels = check_jax_gpu() or {}

base_adv_path = Path(repo) / "settings_advanced" / "default_4stage_multimer.json"
adv = json.loads(base_adv_path.read_text(encoding="utf-8"))
adv.update({
    "design_algorithm": "4stage",
    "optimise_beta": False,
    "num_recycles_design": int(cfg["grad_recycles"]),
    "num_recycles_validation": int(cfg["val_recycles"]),
    "sample_models": False,
    "save_design_animations": False,
    "save_design_trajectory_plots": False,
    "save_trajectory_pickle": False,
    "zip_animations": False,
    "zip_plots": False,
    "enable_rejection_check": False,
    "af_params_dir": str(cfg["params_dir"]),
})
adv = perform_advanced_settings_check(adv, repo)
design_models, prediction_models, multimer_validation = load_af2_models(adv["use_multimer_design"])
helicity_val = float(load_helicity(adv))

target_pdb = str(cfg["target_pdb"])
binder_len = int(cfg["binder_len"])
hotspot = cfg.get("hotspot")
seed = int(cfg.get("seed", 101))
mode = str(cfg["mode"])
warmup_reps = int(cfg["warmup_reps"])
timed_reps = int(cfg["timed_reps"])
parity_npz_path = cfg.get("parity_npz_path")

parity_arrays = {}
has_nonfinite = False
loss_val = None
grad_norm = None
design_grad_norm = None
metrics = {}
val_batch_stats = {}

if mode == "grad":
    rt = TrajectoryDesignRuntime()
    af_model = rt.prepare(target_pdb, "A", hotspot, binder_len, seed, helicity_val, adv)
    model_list = [design_models[0]]
    captured = {"grad_vec": None, "design_vec": None}
    orig_grad_fn = af_model._model.get("grad_fn") if isinstance(getattr(af_model, "_model", None), dict) else None

    def _capture_grad_fn(*args, **kwargs):
        out = orig_grad_fn(*args, **kwargs)
        try:
            grads = out[1]
            leaves = [np.asarray(x, dtype=np.float32).reshape(-1) for x in jax.tree_util.tree_leaves(grads) if hasattr(x, "dtype") and jnp.issubdtype(x.dtype, jnp.inexact)]
            if leaves:
                captured["grad_vec"] = np.concatenate(leaves)
            if isinstance(grads, dict) and "seq" in grads:
                captured["design_vec"] = np.asarray(grads["seq"], dtype=np.float32).reshape(-1)
        except Exception:
            pass
        return out

    def _run_grad_step(capture_parity=False):
        if capture_parity and callable(orig_grad_fn):
            af_model._model["grad_fn"] = _capture_grad_fn
        try:
            af_model.design_logits(
                iters=1, e_soft=0.9, models=model_list, num_models=1,
                sample_models=False, ramp_recycles=False, save_best=False, verbose=False,
            )
            aux = getattr(af_model, "aux", {}) or {}
            _sync_tree(aux.get("plddt"))
            _sync_tree(aux.get("loss"))
            return aux
        finally:
            if capture_parity and callable(orig_grad_fn):
                af_model._model["grad_fn"] = orig_grad_fn

    t0 = time.perf_counter()
    aux0 = _run_grad_step(capture_parity=True)
    cold_total_s = time.perf_counter() - t0
    loss_val = _finite_or_none(aux0.get("loss"))
    if loss_val is None:
        has_nonfinite = True
    log0 = aux0.get("log") or {}
    for k in ("plddt", "ptm", "i_ptm", "pae", "i_pae"):
        if k in log0:
            v = _finite_or_none(log0[k])
            if v is None:
                has_nonfinite = True
            metrics[k] = v
    if captured["grad_vec"] is not None:
        gv = captured["grad_vec"]
        if np.all(np.isfinite(gv)):
            grad_norm = float(np.linalg.norm(gv))
            parity_arrays["all_grad"] = gv
        else:
            has_nonfinite = True
    if captured["design_vec"] is not None:
        dv = captured["design_vec"]
        if np.all(np.isfinite(dv)):
            design_grad_norm = float(np.linalg.norm(dv))
            parity_arrays["design_grad"] = dv
        else:
            has_nonfinite = True
    if "plddt" in aux0:
        pl = np.asarray(aux0["plddt"], dtype=np.float32)
        if np.all(np.isfinite(pl)):
            parity_arrays["plddt"] = pl
        else:
            has_nonfinite = True

    for _ in range(warmup_reps):
        _run_grad_step(capture_parity=False)
    samples_ms = []
    for _ in range(timed_reps):
        ts = time.perf_counter()
        _run_grad_step(capture_parity=False)
        samples_ms.append((time.perf_counter() - ts) * 1000.0)
    real_n = int(getattr(af_model, "_target_len", 0)) + int(getattr(af_model, "_binder_len", binder_len))
    padded_n = int(getattr(af_model, "_fbc_padded_capacity", None) or sum(getattr(af_model, "_lengths", [real_n])))
else:
    val_rt = ValidationModelRuntime()
    c_model = val_rt.get_complex_model(target_pdb, "A", target_pdb, binder_len, adv, multimer_validation)
    b_complex = max(1, int(cfg.get("val_batch_complex", 1)))
    b_monomer = max(1, int(cfg.get("val_batch_monomer", 1)))
    complex_seqs = [_fixed_seq(binder_len, offset=i) for i in range(b_complex)]
    m_num = prediction_models[0]
    _mbv_mod = None
    try:
        from functions import metal_batched_val as _mbv_mod
    except Exception:
        _mbv_mod = None
    _c_total_len = int(getattr(c_model, "_target_len", 0)) + int(getattr(c_model, "_binder_len", binder_len))
    _eff_c_batch = (
        _mbv_mod.resolve_metal_val_batch_size(_c_total_len, is_monomer=False)
        if (_mbv_mod is not None and b_complex > 1)
        else 1
    )
    _c_keys = [
        jax.random.split(jax.random.PRNGKey(seed + i), int(adv["num_recycles_validation"]) + 1)
        for i in range(b_complex)
    ]

    def _run_val_complex():
        if _mbv_mod is not None and _eff_c_batch > 1 and b_complex > 1:
            res = _mbv_mod.run_batched_validation_model(
                c_model,
                complex_seqs,
                model_num=int(m_num),
                num_recycles=int(adv["num_recycles_validation"]),
                keys_per_candidate=_c_keys,
                batch_size=min(_eff_c_batch, b_complex),
                want_arrays_fn=lambda idx, log_i: idx == (len(complex_seqs) - 1),
            )
            last_log, last_arr = res[-1]
            out_aux = {"log": dict(last_log)}
            if isinstance(last_arr, dict) and "plddt" in last_arr:
                out_aux["plddt"] = last_arr["plddt"]
            return out_aux
        for seq_s in complex_seqs:
            c_model.predict(seq=seq_s, models=[m_num], num_recycles=adv["num_recycles_validation"], verbose=False)
            aux = getattr(c_model, "aux", {}) or {}
            _sync_tree(aux.get("plddt"))
        return getattr(c_model, "aux", {}) or {}

    t0 = time.perf_counter()
    aux0 = _run_val_complex()
    cold_total_s = time.perf_counter() - t0
    log0 = aux0.get("log") or {}
    for k in ("plddt", "ptm", "i_ptm", "pae", "i_pae"):
        if k in log0:
            v = _finite_or_none(log0[k])
            if v is None:
                has_nonfinite = True
            metrics[k] = v
    if "plddt" in aux0:
        pl = np.asarray(aux0["plddt"], dtype=np.float32)
        if np.all(np.isfinite(pl)):
            parity_arrays["plddt"] = pl
        else:
            has_nonfinite = True

    for _ in range(warmup_reps):
        _run_val_complex()
    samples_ms = []
    for _ in range(timed_reps):
        ts = time.perf_counter()
        _run_val_complex()
        samples_ms.append((time.perf_counter() - ts) * 1000.0)
    val_batch_stats["complex_batch_size"] = b_complex
    val_batch_stats["complex_eff_batch"] = _eff_c_batch
    val_batch_stats["complex_ms_per_seq"] = round(statistics.median(samples_ms) / float(b_complex), 3)

    if b_monomer > 1:
        b_model = val_rt.get_binder_model(binder_len, adv, multimer_validation) if hasattr(val_rt, "get_binder_model") else None
        if b_model is not None:
            mono_seqs = [_fixed_seq(binder_len, offset=100 + i) for i in range(b_monomer)]
            _eff_m_batch = (
                _mbv_mod.resolve_metal_val_batch_size(binder_len, is_monomer=True)
                if _mbv_mod is not None
                else 1
            )
            _m_keys = [
                jax.random.split(jax.random.PRNGKey(seed + 1000 + i), int(adv["num_recycles_validation"]) + 1)
                for i in range(b_monomer)
            ]

            def _run_val_monomer():
                if _mbv_mod is not None and _eff_m_batch > 1:
                    _mbv_mod.run_batched_validation_model(
                        b_model,
                        mono_seqs,
                        model_num=int(m_num),
                        num_recycles=int(adv["num_recycles_validation"]),
                        keys_per_candidate=_m_keys,
                        batch_size=min(_eff_m_batch, b_monomer),
                        want_arrays_fn=lambda idx, log_i: False,
                    )
                else:
                    for seq_s in mono_seqs:
                        b_model.set_seq(seq_s)
                        b_model.predict(models=[m_num], num_recycles=adv["num_recycles_validation"], verbose=False)
                        _sync_tree((getattr(b_model, "aux", {}) or {}).get("plddt"))

            _run_val_monomer()
            mono_ms = []
            for _ in range(max(1, timed_reps)):
                ts = time.perf_counter()
                _run_val_monomer()
                mono_ms.append((time.perf_counter() - ts) * 1000.0)
            val_batch_stats["monomer_batch_size"] = b_monomer
            val_batch_stats["monomer_eff_batch"] = _eff_m_batch
            val_batch_stats["monomer_median_ms"] = round(statistics.median(mono_ms), 3)
            val_batch_stats["monomer_ms_per_seq"] = round(statistics.median(mono_ms) / float(b_monomer), 3)

    real_n = int(getattr(c_model, "_target_len", 0)) + int(getattr(c_model, "_binder_len", binder_len))
    padded_n = int(getattr(c_model, "_fbc_padded_capacity", None) or sum(getattr(c_model, "_lengths", [real_n])))

if parity_npz_path and parity_arrays:
    np.savez(parity_npz_path, **parity_arrays)
else:
    parity_npz_path = None

med_ms = statistics.median(samples_ms)
out = {
    "ok": True,
    "mode": mode,
    "repo_dir": repo,
    "backend": jax.default_backend(),
    "real_len": real_n,
    "padded_len": padded_n,
    "cold_total_s": round(cold_total_s, 4),
    "warm_median_ms": round(med_ms, 3),
    "warm_iqr_ms": round(_iqr(samples_ms), 3),
    "net_compile_s": round(max(0.0, cold_total_s - med_ms / 1000.0), 4),
    "samples_ms": [round(x, 3) for x in samples_ms],
    "loss_value": loss_val,
    "grad_norm": grad_norm,
    "design_grad_norm": design_grad_norm,
    "val_metrics": metrics,
    "val_batch_stats": val_batch_stats,
    "parity_has_nonfinite": bool(has_nonfinite),
    "parity_npz_path": parity_npz_path,
    "active_kernels": active_kernels,
    "metal_plugin_identity": _collect_plugin_identity(),
    "mlx_allocator_stats": _collect_mlx_allocator_stats(),
    "jax_memory_stats": _collect_jax_mem_stats(),
    "child_peak_phys_footprint_gib": _collect_self_rusage_footprint_gib(),
}
print("FBC_METAL_AB_JSON:" + json.dumps(out), flush=True)
"""


# ---------------------------------------------------------------------------
# Stats, parity comparison, and aggregation (pure stdlib + optional numpy npz)
# ---------------------------------------------------------------------------

def _stats(vals: Sequence[float | None]) -> dict[str, float | int | None]:
    clean = [float(v) for v in vals if v is not None and math.isfinite(float(v))]
    if not clean:
        return {"n": 0, "median": None, "iqr": None, "min": None, "max": None}
    s = sorted(clean)
    iqr = (statistics.quantiles(s, n=4)[2] - statistics.quantiles(s, n=4)[0]) if len(s) >= 4 else (s[-1] - s[0])
    return {
        "n": len(s),
        "median": round(statistics.median(s), 4),
        "iqr": round(iqr, 4),
        "min": round(s[0], 4),
        "max": round(s[-1], 4),
    }


def _load_parity_npz(runs: Sequence[Mapping[str, Any]]) -> dict[str, Any] | None:
    for r in runs:
        p = r.get("parity_npz_path")
        if p and os.path.isfile(p):
            try:
                import numpy as np  # lazy: never imported at module load
                with np.load(p, allow_pickle=False) as arc:
                    return {k: np.asarray(arc[k], dtype=np.float64) for k in arc.files}
            except Exception:
                return None
    return None


def _vector_cosine(a: Any, b: Any) -> float | None:
    import numpy as np

    aa = np.asarray(a, dtype=np.float64).reshape(-1)
    bb = np.asarray(b, dtype=np.float64).reshape(-1)
    if aa.shape != bb.shape or aa.size == 0:
        return None
    if not (np.all(np.isfinite(aa)) and np.all(np.isfinite(bb))):
        return float("nan")
    na = float(np.linalg.norm(aa))
    nb = float(np.linalg.norm(bb))
    if na == 0.0 and nb == 0.0:
        return 1.0
    if na == 0.0 or nb == 0.0:
        return 0.0
    return float(np.dot(aa, bb) / (na * nb))


def compare_parity(
    runs_a: Sequence[Mapping[str, Any]],
    runs_b: Sequence[Mapping[str, Any]],
    mode: str,
) -> dict[str, Any]:
    """Compare numerical loss/grad_norm/grad_cosine (grad) or pLDDT/i_pTM/pTM/PAE (val)."""
    ok_a = [r for r in runs_a if r.get("ok")]
    ok_b = [r for r in runs_b if r.get("ok")]
    if not ok_a or not ok_b:
        return {"status": "unavailable", "reason": "missing_ok_runs"}
    if any(bool(r.get("parity_has_nonfinite")) for r in (*ok_a, *ok_b)):
        return {"status": "mismatch", "reason": "nonfinite_parity_value"}

    arr_a = _load_parity_npz(ok_a)
    arr_b = _load_parity_npz(ok_b)

    def _metric_diffs() -> tuple[dict[str, dict[str, float]], float, bool]:
        diffs: dict[str, dict[str, float]] = {}
        max_abs = 0.0
        bad = False
        keys = sorted(
            set().union(*(set((r.get("val_metrics") or {}).keys()) for r in ok_a))
            & set().union(*(set((r.get("val_metrics") or {}).keys()) for r in ok_b))
        )
        for k in keys:
            va_raw = [(r.get("val_metrics") or {})[k] for r in ok_a if k in (r.get("val_metrics") or {})]
            vb_raw = [(r.get("val_metrics") or {})[k] for r in ok_b if k in (r.get("val_metrics") or {})]
            if any(x is None or not math.isfinite(float(x)) for x in (*va_raw, *vb_raw)):
                bad = True
                continue
            va = statistics.median(float(x) for x in va_raw)
            vb = statistics.median(float(x) for x in vb_raw)
            d = abs(vb - va)
            diffs[k] = {"a": round(va, 5), "b": round(vb, 5), "abs_diff": round(d, 5)}
            if k in ("plddt", "ptm", "i_ptm") and d > max_abs:
                max_abs = d
        return diffs, max_abs, bad

    if mode == "grad":
        la = [float(r["loss_value"]) for r in ok_a if r.get("loss_value") is not None]
        lb = [float(r["loss_value"]) for r in ok_b if r.get("loss_value") is not None]
        if not la or not lb:
            return {"status": "unavailable", "reason": "missing_loss_values"}
        ma, mb = statistics.median(la), statistics.median(lb)
        if not (math.isfinite(ma) and math.isfinite(mb)):
            return {"status": "mismatch", "reason": "nonfinite_loss"}
        abs_diff = abs(mb - ma)
        rel_diff = abs_diff / max(abs(ma), 1e-12)

        def _rel_pair(field_name: str) -> float | None:
            xa = [float(r[field_name]) for r in ok_a if r.get(field_name) is not None]
            xb = [float(r[field_name]) for r in ok_b if r.get(field_name) is not None]
            if not xa or not xb:
                return None
            ga, gb = statistics.median(xa), statistics.median(xb)
            if not (math.isfinite(ga) and math.isfinite(gb)):
                return float("nan")
            return abs(gb - ga) / max(abs(ga), 1e-12)

        gn_rel = _rel_pair("grad_norm")
        dgn_rel = _rel_pair("design_grad_norm")
        all_cos = _vector_cosine(arr_a["all_grad"], arr_b["all_grad"]) if (arr_a and arr_b and "all_grad" in arr_a and "all_grad" in arr_b) else None
        des_cos = _vector_cosine(arr_a["design_grad"], arr_b["design_grad"]) if (arr_a and arr_b and "design_grad" in arr_a and "design_grad" in arr_b) else None
        metrics, max_m_diff, bad_m = _metric_diffs()
        nonfinite_extra = bad_m or any(
            v is not None and not math.isfinite(v) for v in (gn_rel, dgn_rel, all_cos, des_cos)
        )
        if nonfinite_extra:
            return {"status": "mismatch", "reason": "nonfinite_grad_or_metric"}
        ok = (
            abs_diff <= max(1e-2, 5e-2 * abs(ma))
            and (gn_rel is None or gn_rel <= 0.10)
            and (dgn_rel is None or dgn_rel <= 0.10)
            and (des_cos is None or des_cos >= 0.99)
            and (all_cos is None or all_cos >= 0.99)
            and max_m_diff <= 0.05
        )
        return {
            "status": "ok" if ok else "mismatch",
            "loss_a": round(ma, 6),
            "loss_b": round(mb, 6),
            "abs_diff": round(abs_diff, 6),
            "rel_diff": round(rel_diff, 6),
            "grad_norm_rel_diff": round(gn_rel, 6) if gn_rel is not None else None,
            "design_grad_norm_rel_diff": round(dgn_rel, 6) if dgn_rel is not None else None,
            "all_grad_cosine": round(all_cos, 6) if all_cos is not None else None,
            "design_grad_cosine": round(des_cos, 6) if des_cos is not None else None,
            "metrics": metrics,
        }

    metrics, max_m_diff, bad_m = _metric_diffs()
    if not metrics and not (arr_a and arr_b):
        return {"status": "unavailable", "reason": "missing_val_metrics"}
    if bad_m:
        return {"status": "mismatch", "reason": "nonfinite_val_metric", "metrics": metrics}
    plddt_max_abs = None
    if arr_a and arr_b and "plddt" in arr_a and "plddt" in arr_b:
        import numpy as np
        xa, xb = arr_a["plddt"], arr_b["plddt"]
        if xa.shape != xb.shape or not (np.all(np.isfinite(xa)) and np.all(np.isfinite(xb))):
            return {"status": "mismatch", "reason": "plddt_shape_or_nonfinite", "metrics": metrics}
        plddt_max_abs = round(float(np.max(np.abs(xb - xa))) if xa.size else 0.0, 5)
    ok = max_m_diff <= 0.05 and (plddt_max_abs is None or plddt_max_abs <= 0.05)
    return {
        "status": "ok" if ok else "mismatch",
        "max_abs_diff": round(max_m_diff, 5),
        "plddt_array_max_abs_diff": plddt_max_abs,
        "metrics": metrics,
    }


def _mlx_gib(run: Mapping[str, Any], key: str) -> float | None:
    st = run.get("mlx_allocator_stats")
    if isinstance(st, Mapping) and st.get(key) is not None:
        return float(st[key]) / float(1 << 30)
    return None


def _summarize_arm(runs: Sequence[Mapping[str, Any]], spec: ArmSpec) -> dict[str, Any]:
    ok_runs = [r for r in runs if r.get("ok")]
    sample = ok_runs[0] if ok_runs else {}
    phys_vals = [
        r["metal_peak_phys_footprint_gib"]
        if r.get("metal_peak_phys_footprint_gib") is not None
        else r.get("child_peak_phys_footprint_gib")
        for r in ok_runs
    ]
    po_vals = [int(r["macos_pageouts_delta"]) for r in ok_runs if r.get("macos_pageouts_delta") is not None]
    ident = sample.get("metal_plugin_identity") or {}
    return {
        "label": spec.label,
        "python": spec.python,
        "repo_dir": spec.repo_dir,
        "env": dict(spec.env),
        "ok_count": len(ok_runs),
        "total_count": len(runs),
        "real_len": sample.get("real_len"),
        "padded_len": sample.get("padded_len"),
        "plugin_version": ident.get("version"),
        "plugin_caps": ident.get("caps"),
        "plugin_sha256": ident.get("sha256"),
        "active_kernels": sample.get("active_kernels"),
        "warm_ms": _stats([r.get("warm_median_ms") for r in ok_runs]),
        "cold_s": _stats([r.get("cold_total_s") for r in ok_runs]),
        "net_compile_s": _stats([r.get("net_compile_s") for r in ok_runs]),
        "peak_phys_footprint_gib": _stats(phys_vals),
        "mlx_active_gib": _stats([_mlx_gib(r, "active_bytes") for r in ok_runs]),
        "mlx_cache_gib": _stats([_mlx_gib(r, "cache_bytes") for r in ok_runs]),
        "mlx_peak_gib": _stats([_mlx_gib(r, "peak_bytes") for r in ok_runs]),
        "macos_pageouts_delta_sum": sum(po_vals) if po_vals else None,
        "macos_pageouts_delta_max": max(po_vals) if po_vals else None,
    }


def summarize_ab_pair(
    *,
    name: str,
    case: CaseSpec,
    mode: str,
    arm_a: ArmSpec,
    arm_b: ArmSpec,
    runs_a: Sequence[Mapping[str, Any]],
    runs_b: Sequence[Mapping[str, Any]],
    order: Sequence[str],
) -> dict[str, Any]:
    sa = _summarize_arm(runs_a, arm_a)
    sb = _summarize_arm(runs_b, arm_b)
    wa = sa["warm_ms"]["median"]
    wb = sb["warm_ms"]["median"]
    delta_ms = rel_pct = speedup = None
    if wa is not None and wb is not None and wa > 0 and wb > 0:
        delta_ms = round(wb - wa, 3)
        rel_pct = round(((wb - wa) / wa) * 100.0, 2)
        speedup = round(wa / wb, 4)
    return {
        "name": name,
        "case": case.name,
        "mode": mode,
        "execution_order": list(order),
        "arm_a": sa,
        "arm_b": sb,
        "comparison": {
            "delta_ms_b_minus_a": delta_ms,
            "relative_delta_pct": rel_pct,
            "speedup_a_over_b": speedup,
            "parity": compare_parity(runs_a, runs_b, mode),
        },
        "runs": {"a": list(runs_a), "b": list(runs_b)},
    }


# ---------------------------------------------------------------------------
# Ablation, capacity, and campaign builders
# ---------------------------------------------------------------------------

def build_ablation_specs(
    *,
    base_python: str,
    base_repo: str,
    target_pdb: str,
    binder_len: int,
    selected: Sequence[str],
    hotspot: str | None = None,
    grad_recycles: int = 1,
    val_recycles: int = 3,
) -> list[tuple[str, CaseSpec, str, ArmSpec, ArmSpec]]:
    """Build single-factor A/B specs for all 9 FreeBindCraft Apple Silicon ablations."""
    base_case = CaseSpec(
        name=f"pdl1_L{binder_len}",
        target_pdb=target_pdb,
        binder_len=binder_len,
        hotspot=hotspot,
        grad_recycles=grad_recycles,
        val_recycles=val_recycles,
    )
    val_batch_case = CaseSpec(
        name=f"pdl1_L{binder_len}_val_batch",
        target_pdb=target_pdb,
        binder_len=binder_len,
        hotspot=hotspot,
        grad_recycles=grad_recycles,
        val_recycles=val_recycles,
        val_batch_complex=2,
        val_batch_monomer=10,
    )
    registry: dict[str, tuple[str, CaseSpec, str, ArmSpec, ArmSpec]] = {
        "cbuf_100_128": (
            "cbuf_100_128", base_case, "grad",
            ArmSpec("cbuf_800_512", base_python, base_repo, {"MLX_MAX_OPS_PER_BUFFER": "800", "MLX_MAX_MB_PER_BUFFER": "512"}),
            ArmSpec("cbuf_100_128", base_python, base_repo, {"MLX_MAX_OPS_PER_BUFFER": "100", "MLX_MAX_MB_PER_BUFFER": "128"}),
        ),
        "trimul_fused_ln": (
            "trimul_fused_ln", base_case, "grad",
            ArmSpec("trimul_fused_ln_off", base_python, base_repo, {"FREEBINDCRAFT_METAL_TRIMUL_FUSED_LN": "0"}),
            ArmSpec("trimul_fused_ln_on", base_python, base_repo, {"FREEBINDCRAFT_METAL_TRIMUL_FUSED_LN": "1"}),
        ),
        "pair_trans_nax": (
            "pair_trans_nax", base_case, "grad",
            ArmSpec("pair_trans_nax_off", base_python, base_repo, {"FREEBINDCRAFT_METAL_PAIR_TRANS_NAX": "0"}),
            ArmSpec("pair_trans_nax_on", base_python, base_repo, {"FREEBINDCRAFT_METAL_PAIR_TRANS_NAX": "1"}),
        ),
        "evo_post_op": (
            "evo_post_op", base_case, "grad",
            ArmSpec("evo_post_op_off", base_python, base_repo, {"FREEBINDCRAFT_METAL_EVO_POST_OP": "0"}),
            ArmSpec("evo_post_op_on", base_python, base_repo, {"FREEBINDCRAFT_METAL_EVO_POST_OP": "1"}),
        ),
        "msacol_nseq1": (
            "msacol_nseq1", base_case, "grad",
            ArmSpec("msacol_nseq1_off", base_python, base_repo, {"FREEBINDCRAFT_MSACOL_NSEQ1_COLLAPSE": "0"}),
            ArmSpec("msacol_nseq1_on", base_python, base_repo, {"FREEBINDCRAFT_MSACOL_NSEQ1_COLLAPSE": "1"}),
        ),
        "sm_pruning": (
            "sm_pruning", base_case, "grad",
            ArmSpec("sm_pruning_off", base_python, base_repo, {
                "FREEBINDCRAFT_SM_HOIST_IPA_BIAS": "0",
                "FREEBINDCRAFT_SM_FINAL_ITER_SC": "0",
            }),
            ArmSpec("sm_pruning_on", base_python, base_repo, {
                "FREEBINDCRAFT_SM_HOIST_IPA_BIAS": "1",
                "FREEBINDCRAFT_SM_FINAL_ITER_SC": "1",
            }),
        ),
        "align4": (
            "align4", base_case, "grad",
            ArmSpec("align4_off", base_python, base_repo, {"FREEBINDCRAFT_METAL_ALIGN4": "0"}),
            ArmSpec("align4_on", base_python, base_repo, {"FREEBINDCRAFT_METAL_ALIGN4": "1"}),
        ),
        "eigh_align": (
            "eigh_align", base_case, "grad",
            ArmSpec("eigh_align_off", base_python, base_repo, {"FREEBINDCRAFT_METAL_ALIGN_IMPL": "jacobi"}),
            ArmSpec("eigh_align_on", base_python, base_repo, {"FREEBINDCRAFT_METAL_ALIGN_IMPL": "eigh"}),
        ),
        "val_batch": (
            "val_batch", val_batch_case, "val",
            ArmSpec("val_batch_off", base_python, base_repo, {
                "FREEBINDCRAFT_METAL_VAL_BATCH_SIZE": "1",
                "FREEBINDCRAFT_VAL_BATCH": "0",
                "FREEBINDCRAFT_METAL_VAL_BATCH": "0",
            }),
            ArmSpec("val_batch_on", base_python, base_repo, {
                "FREEBINDCRAFT_METAL_VAL_BATCH_SIZE": "auto",
                "FREEBINDCRAFT_VAL_BATCH": "1",
                "FREEBINDCRAFT_METAL_VAL_BATCH": "1",
                "FREEBINDCRAFT_VAL_COMPLEX_BATCH": "2",
                "FREEBINDCRAFT_VAL_MONOMER_BATCH": "10",
            }),
        ),
    }
    out = []
    for name in selected:
        if name not in registry:
            raise ValueError(f"Unknown ablation {name!r}; expected subset of {list(ALL_ABLATIONS)}")
        out.append(registry[name])
    return out


def build_capacity_cases(
    *,
    lens: Sequence[int],
    binder_len: int,
    src_target_pdb: Path,
    fixtures_dir: Path | None = None,
) -> list[CaseSpec]:
    cases: list[CaseSpec] = []
    for total_n in lens:
        n_int = int(total_n)
        t_len = n_int - int(binder_len)
        if t_len <= 0:
            raise ValueError(f"Capacity rung N={n_int} must exceed binder_len={binder_len}")
        pdb_path = (
            str(ensure_target_fixture(src_target_pdb, fixtures_dir, t_len))
            if fixtures_dir is not None
            else f"<fixture_L{t_len}.pdb>"
        )
        cases.append(CaseSpec(
            name=f"cap_N{n_int}",
            target_pdb=pdb_path,
            binder_len=int(binder_len),
            total_n=n_int,
            hotspot=None,
            subbatch_size=None,
        ))
    return cases


def compute_campaign_warm_traj_per_hr(
    telemetry_dir: Path | None,
    wall_s: float,
    max_attempts: int,
    *,
    completed_attempts: int | None = None,
) -> dict[str, Any]:
    """Compute overall and warm (excluding attempt 0 compile) traj/hr from sidecar telemetry JSONL.

    Never fabricates throughput from ``max_attempts`` when telemetry is missing or incomplete.
    """
    attempt_durs: list[float] = []
    if telemetry_dir is not None and telemetry_dir.is_dir():
        for jsonl in sorted(telemetry_dir.rglob("worker-*.jsonl")):
            for line in jsonl.read_text(encoding="utf-8", errors="ignore").splitlines():
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError:
                    continue
                if rec.get("kind") in ("trajectory_end", "attempt_end", "trajectory"):
                    dur = rec.get("dur_total_s")
                    if dur is not None and math.isfinite(float(dur)) and float(dur) > 0:
                        attempt_durs.append(float(dur))
    verified_completed = (
        int(completed_attempts)
        if completed_attempts is not None
        else len(attempt_durs)
    )
    overall_tph = (
        (float(verified_completed) / wall_s * 3600.0)
        if (wall_s > 0 and verified_completed > 0)
        else None
    )
    warm_tph = None
    warm_median_s = None
    if len(attempt_durs) >= 2:
        warm = attempt_durs[1:]
        warm_median_s = round(statistics.median(warm), 3)
        if warm_median_s > 0:
            warm_tph = round(3600.0 / warm_median_s, 2)
    elif len(attempt_durs) == 1:
        warm_median_s = round(attempt_durs[0], 3)
        if warm_median_s > 0:
            warm_tph = round(3600.0 / warm_median_s, 2)
    return {
        "n_telemetry_attempts": len(attempt_durs),
        "verified_completed_attempts": verified_completed,
        "requested_max_attempts": int(max_attempts),
        "telemetry_complete": bool(max_attempts > 0 and len(attempt_durs) >= int(max_attempts)),
        "overall_traj_per_hr": round(overall_tph, 2) if overall_tph is not None else None,
        "warm_median_traj_s": warm_median_s,
        "warm_traj_per_hr": warm_tph,
    }


# ---------------------------------------------------------------------------
# Probe and campaign execution
# ---------------------------------------------------------------------------

def _run_probe(
    *,
    arm: ArmSpec,
    case: CaseSpec,
    mode: str,
    params_dir: str,
    work_root: str,
    warmup_reps: int,
    timed_reps: int,
    timeout_s: float,
    enable_timing: bool,
    seed: int = 101,
) -> dict[str, Any]:
    iso_dir = tempfile.mkdtemp(prefix=f"fbc_{arm.label}_{case.name}_{mode}_", dir=work_root)
    try:
        extra_env = dict(arm.env)
        if case.subbatch_size is None:
            extra_env.setdefault("FREEBINDCRAFT_METAL_CHUNKING", "0")
        if enable_timing:
            extra_env.setdefault("METALJAX_TIMING", "1")
        env = make_hermetic_env(
            repo_dir=arm.repo_dir,
            params_dir=params_dir,
            isolation_root=iso_dir,
            extra_env=extra_env,
        )
        parity_npz = os.path.join(work_root, f"parity_{os.path.basename(iso_dir)}.npz")
        cfg = {
            "mode": mode,
            "target_pdb": os.path.realpath(case.target_pdb),
            "binder_len": int(case.binder_len),
            "hotspot": case.hotspot,
            "params_dir": os.path.realpath(params_dir) if params_dir else "",
            "grad_recycles": int(case.grad_recycles),
            "val_recycles": int(case.val_recycles),
            "val_batch_complex": int(case.val_batch_complex),
            "val_batch_monomer": int(case.val_batch_monomer),
            "warmup_reps": int(warmup_reps),
            "timed_reps": int(timed_reps),
            "seed": int(seed),
            "parity_npz_path": parity_npz,
        }
        res = _run_monitored_subprocess(
            cmd=[arm.python, "-c", METAL_PROBE_CHILD_SCRIPT, json.dumps(cfg)],
            cwd=arm.repo_dir,
            env=env,
            timeout_s=timeout_s,
        )
        telem = res["telemetry"]
        timing = parse_metaljax_timing(res["stdout"])
        parsed = _extract_json_marker(res["stdout"])
        if res["returncode"] != 0 or res["timed_out"] or parsed is None:
            status = _classify_failure(res["stdout"], res["returncode"], res["timed_out"])
            return {
                "ok": False,
                "status": status,
                "arm": arm.label,
                "case": case.name,
                "mode": mode,
                "returncode": res["returncode"],
                "timed_out": res["timed_out"],
                "wall_s": res["wall_s"],
                "metal_peak_phys_footprint_gib": telem["peak_phys_footprint_gib"],
                "macos_pageouts_delta": telem["macos_pageouts_delta"],
                "metaljax_timing": timing,
                "error_tail": res["stdout"][-1200:],
            }
        parsed.update({
            "arm": arm.label,
            "case": case.name,
            "status": "pass",
            "process_wall_s": res["wall_s"],
            "metal_peak_phys_footprint_gib": telem["peak_phys_footprint_gib"],
            "macos_pageouts_delta": telem["macos_pageouts_delta"],
            "darwin_telemetry": telem,
            "metaljax_timing": timing,
        })
        return parsed
    finally:
        shutil.rmtree(iso_dir, ignore_errors=True)


def _run_interleaved_ab(
    *,
    name: str,
    case: CaseSpec,
    mode: str,
    arm_a: ArmSpec,
    arm_b: ArmSpec,
    params_dir: str,
    work_root: str,
    repeats: int,
    warmup_reps: int,
    timed_reps: int,
    cooldown_s: float,
    timeout_s: float,
    enable_timing: bool,
    seed: int = 101,
) -> dict[str, Any]:
    runs_a: list[dict[str, Any]] = []
    runs_b: list[dict[str, Any]] = []
    order: list[str] = []
    schedule = [pair for _ in range(max(1, int(repeats))) for pair in (("A", arm_a), ("B", arm_b))]
    for idx, (tag, arm) in enumerate(schedule):
        round_idx = (idx // 2) + 1
        print(f"[{name}] round {round_idx}/{repeats} arm {tag} ({arm.label}) {mode} ...", flush=True)
        res = _run_probe(
            arm=arm,
            case=case,
            mode=mode,
            params_dir=params_dir,
            work_root=work_root,
            warmup_reps=warmup_reps,
            timed_reps=timed_reps,
            timeout_s=timeout_s,
            enable_timing=enable_timing,
            seed=seed,
        )
        order.append(f"{tag}:{arm.label}")
        (runs_a if tag == "A" else runs_b).append(res)
        if res.get("ok"):
            ident = res.get("metal_plugin_identity") or {}
            print(
                f"  -> N={res.get('padded_len')} warm={res['warm_median_ms']:.1f}ms "
                f"cold={res['cold_total_s']:.2f}s foot={res.get('metal_peak_phys_footprint_gib')} GiB "
                f"po_d={res.get('macos_pageouts_delta')} caps={ident.get('caps')}",
                flush=True,
            )
        else:
            print(f"  -> FAILED status={res.get('status')} rc={res.get('returncode')}", flush=True)
        if idx + 1 < len(schedule) and cooldown_s > 0:
            time.sleep(cooldown_s)
    return summarize_ab_pair(
        name=name, case=case, mode=mode, arm_a=arm_a, arm_b=arm_b,
        runs_a=runs_a, runs_b=runs_b, order=order,
    )


def _run_campaign_arm(
    *,
    arm: ArmSpec,
    target_pdb: str,
    binder_len: int,
    max_attempts: int,
    backend: str,
    params_dir: str,
    filters_path: str,
    advanced_path: str,
    work_root: str,
    seed: int,
    timeout_s: float,
) -> dict[str, Any]:
    iso_dir = tempfile.mkdtemp(prefix=f"fbc_camp_{arm.label}_", dir=work_root)
    try:
        out_dir = os.path.join(iso_dir, "run_out")
        settings_path = os.path.join(iso_dir, "settings.json")
        adv_override_path = os.path.join(iso_dir, "advanced.json")
        adv_data = json.loads(Path(advanced_path).read_text(encoding="utf-8"))
        adv_data["af_params_dir"] = os.path.realpath(params_dir)
        adv_data["save_design_animations"] = False
        adv_data["save_design_trajectory_plots"] = False
        num_seqs = max(1, int(adv_data.get("num_seqs", 20) or 20))
        settings = {
            "design_path": out_dir,
            "binder_name": "PDL1",
            "starting_pdb": os.path.realpath(target_pdb),
            "chains": "A",
            "target_hotspot_residues": "56",
            "lengths": [int(binder_len), int(binder_len)],
            # Unreachable goal so `--max-attempts` is the exact fixed-work stop condition.
            "number_of_final_designs": max(1, int(max_attempts)) * num_seqs + 10,
        }
        Path(settings_path).write_text(json.dumps(settings, indent=2) + "\n", encoding="utf-8")
        Path(adv_override_path).write_text(json.dumps(adv_data, indent=2) + "\n", encoding="utf-8")

        env = make_hermetic_env(
            repo_dir=arm.repo_dir,
            params_dir=params_dir,
            isolation_root=iso_dir,
            extra_env=arm.env,
        )
        cmd = [
            arm.python,
            os.path.join(arm.repo_dir, "bindcraft.py"),
            "--settings", settings_path,
            "--filters", os.path.realpath(filters_path),
            "--advanced", adv_override_path,
            "--max-attempts", str(int(max_attempts)),
            "--early-exit", "off",
            "--backend", backend,
            "--seed", str(int(seed)),
        ]
        res = _run_monitored_subprocess(cmd=cmd, cwd=arm.repo_dir, env=env, timeout_s=timeout_s)
        telem = res["telemetry"]
        tph = compute_campaign_warm_traj_per_hr(Path(out_dir) / "telemetry", res["wall_s"], max_attempts)
        proc_ok = res["returncode"] == 0 and not res["timed_out"]
        telem_ok = bool(tph["telemetry_complete"])
        ok = proc_ok and telem_ok
        status = (
            "pass"
            if ok
            else (
                "incomplete_telemetry"
                if proc_ok and not telem_ok
                else _classify_failure(res["stdout"], res["returncode"], res["timed_out"])
            )
        )
        return {
            "ok": ok,
            "status": status,
            "arm": arm.label,
            "backend": backend,
            "max_attempts": int(max_attempts),
            "wall_s": res["wall_s"],
            "metal_peak_phys_footprint_gib": telem["peak_phys_footprint_gib"],
            "macos_pageouts_delta": telem["macos_pageouts_delta"],
            "returncode": res["returncode"],
            "timed_out": res["timed_out"],
            **tph,
            "error_tail": "" if ok else res["stdout"][-1200:],
        }
    finally:
        shutil.rmtree(iso_dir, ignore_errors=True)


# ---------------------------------------------------------------------------
# Markdown renderer & CLI
# ---------------------------------------------------------------------------

def render_markdown_report(report: Mapping[str, Any]) -> str:
    """Render a compact, readable Markdown summary for any benchmark mode."""
    plan = report.get("plan") or {}
    mode = plan.get("mode", "unknown")
    lines = [
        f"# FreeBindCraft Metal A/B Benchmark Report (`{mode}`)",
        "",
        f"- **Timestamp (UTC)**: `{report.get('timestamp_utc', '')}`",
        f"- **Host**: `{platform.node()}` / `{platform.machine()}` / `{platform.platform()}`",
        f"- **Schema**: `{report.get('schema_version', SCHEMA_VERSION)}`",
        "",
    ]
    results = report.get("results") or {}

    if mode in ("ab", "ablations"):
        lines.extend([
            "| Benchmark | Mode | Arm A (ms, IQR) | Arm B (ms, IQR) | Δ (B−A) | Speedup A/B | Foot A/B (GiB) | MLX Peak A/B (GiB) | Pageouts A/B | Caps A/B | Parity |",
            "|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|",
        ])
        for name, item in results.items():
            a = item["arm_a"]
            b = item["arm_b"]
            cmp = item["comparison"]
            delta_s = f"{cmp['relative_delta_pct']:+.2f}%" if cmp.get("relative_delta_pct") is not None else "n/a"
            spd_s = f"{cmp['speedup_a_over_b']:.3f}x" if cmp.get("speedup_a_over_b") is not None else "n/a"
            a_ms = f"{a['warm_ms']['median']} ({a['warm_ms']['iqr']})"
            b_ms = f"{b['warm_ms']['median']} ({b['warm_ms']['iqr']})"
            ft = f"{a['peak_phys_footprint_gib']['median']} / {b['peak_phys_footprint_gib']['median']}"
            mx = f"{a['mlx_peak_gib']['median']} / {b['mlx_peak_gib']['median']}"
            po = f"{a['macos_pageouts_delta_sum']} / {b['macos_pageouts_delta_sum']}"
            cp = f"{a.get('plugin_caps') or '?'} / {b.get('plugin_caps') or '?'}"
            par = (cmp.get("parity") or {}).get("status", "n/a")
            lines.append(f"| `{name}` | `{item['mode']}` | {a_ms} | {b_ms} | {delta_s} | {spd_s} | {ft} | {mx} | {po} | `{cp}` | `{par}` |")
    elif mode == "capacity":
        lines.extend([
            "| N | Mode | Status | Warm (ms) | Cold (s) | Peak Foot (GiB) | MLX Peak (GiB) | Pageouts Δ | Caps |",
            "|---:|---|---|---:|---:|---:|---:|---:|---|",
        ])
        for n_key, entry in results.items():
            for pm, run in entry.items():
                mx = run.get("mlx_allocator_stats") or {}
                mx_peak = round(float(mx["peak_bytes"]) / float(1 << 30), 3) if mx.get("peak_bytes") is not None else None
                caps = (run.get("metal_plugin_identity") or {}).get("caps")
                lines.append(
                    f"| {n_key} | `{pm}` | `{run.get('status')}` | {run.get('warm_median_ms')} | "
                    f"{run.get('cold_total_s')} | {run.get('metal_peak_phys_footprint_gib')} | "
                    f"{mx_peak} | {run.get('macos_pageouts_delta')} | `{caps or '?'}` |"
                )
    elif mode == "campaign":
        lines.extend([
            "| Arm | Backend | Attempts | OK | Wall (s) | Warm traj/hr | Overall traj/hr | Peak Foot (GiB) | Pageouts Δ |",
            "|---|---|---:|---|---:|---:|---:|---:|---:|",
        ])
        for tag in ("a", "b"):
            for r in (results.get("runs") or {}).get(tag, []):
                lines.append(
                    f"| `{r.get('arm')}` | `{r.get('backend')}` | {r.get('max_attempts')} | `{r.get('ok')}` | "
                    f"{r.get('wall_s')} | {r.get('warm_traj_per_hr')} | {r.get('overall_traj_per_hr')} | "
                    f"{r.get('metal_peak_phys_footprint_gib')} | {r.get('macos_pageouts_delta')} |"
                )
    lines.append("")
    return "\n".join(lines)


def _parse_modes(raw: str, default_mode: str) -> list[str]:
    val = (raw or default_mode).strip().lower()
    if val == "both":
        return ["grad", "val"]
    if val in ("grad", "val"):
        return [val]
    raise ValueError(f"Invalid --probe-mode {raw!r}; expected grad, val, or both")


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="FreeBindCraft hermetic Apple Silicon Metal A/B benchmark harness (pure-stdlib coordinator).",
    )
    p.add_argument("--mode", required=True, choices=("ab", "ablations", "capacity", "campaign"))
    p.add_argument("--python-a", default=sys.executable, help="Python executable for Arm A (and default for ablations/capacity).")
    p.add_argument("--python-b", default="", help="Python executable for Arm B (defaults to --python-a).")
    p.add_argument("--repo-a", default=str(REPO_ROOT), help="Checkout path for Arm A (and default for ablations/capacity).")
    p.add_argument("--repo-b", default="", help="Checkout path for Arm B (defaults to --repo-a).")
    p.add_argument("--label-a", default="arm_a")
    p.add_argument("--label-b", default="arm_b")
    p.add_argument("--env-a", action="append", default=[], help="Env overrides for Arm A (KEY=VAL,K2=V2 or JSON object; repeatable).")
    p.add_argument("--env-b", action="append", default=[], help="Env overrides for Arm B (KEY=VAL,K2=V2 or JSON object; repeatable).")
    p.add_argument("--params-dir", default="", help="Pre-staged AF2 params dir (refuses to download).")
    p.add_argument("--target-pdb", default=str(REPO_ROOT / "example" / "PDL1.pdb"))
    p.add_argument("--binder-len", type=int, default=64, help="Binder length (with PDL1 115 aa: 64->N=179, 65->N=180, 250->N=365).")
    p.add_argument("--hotspot", default="56", help="Hotspot residue string (empty string disables hotspot).")
    p.add_argument("--probe-mode", default="", help="grad, val, or both (default: both for ab/capacity).")
    p.add_argument("--grad-recycles", type=int, default=1)
    p.add_argument("--val-recycles", type=int, default=3)
    p.add_argument("--repeats", type=int, default=3, help="Interleaved A/B rounds.")
    p.add_argument("--warmup-reps", type=int, default=2)
    p.add_argument("--timed-reps", type=int, default=5)
    p.add_argument("--cooldown-s", type=float, default=5.0)
    p.add_argument("--timeout-s", type=float, default=900.0)
    p.add_argument("--seed", type=int, default=101)
    p.add_argument("--no-timing", action="store_true", help="Do not inject METALJAX_TIMING=1.")
    p.add_argument("--ablations", default=",".join(ALL_ABLATIONS), help="Comma-separated ablation subset.")
    p.add_argument("--capacity-lens", default=",".join(str(n) for n in DEFAULT_CAPACITY_LENS))
    p.add_argument("--max-attempts", type=int, default=4, help="Attempts per campaign arm.")
    p.add_argument("--backend", default="tmol", choices=("tmol", "openmm"))
    p.add_argument("--filters", default=str(REPO_ROOT / "settings_filters" / "no_filters.json"))
    p.add_argument("--advanced", default=str(REPO_ROOT / "settings_advanced" / "default_4stage_multimer.json"))
    p.add_argument("--out-json", default="", help="Write full JSON results atomically to this path.")
    p.add_argument("--out-md", default="", help="Write Markdown summary atomically to this path.")
    p.add_argument("--dry-run", action="store_true", help="Print resolved plan without launching child GPU workloads.")
    return p


def build_plan(args: argparse.Namespace) -> dict[str, Any]:
    repo_a = os.path.realpath(args.repo_a)
    repo_b = os.path.realpath(args.repo_b or args.repo_a)
    py_a = os.path.abspath(args.python_a)
    py_b = os.path.abspath(args.python_b or args.python_a)
    env_a = parse_env_spec(args.env_a)
    env_b = parse_env_spec(args.env_b)
    params_dir = _resolve_params_dir(args.params_dir, repo_a)

    plan: dict[str, Any] = {
        "mode": args.mode,
        "params_dir": params_dir,
        "target_pdb": os.path.realpath(args.target_pdb),
        "binder_len": int(args.binder_len),
        "hotspot": args.hotspot.strip() or None,
        "repeats": int(args.repeats),
        "warmup_reps": int(args.warmup_reps),
        "timed_reps": int(args.timed_reps),
        "cooldown_s": float(args.cooldown_s),
        "timeout_s": float(args.timeout_s),
        "enable_timing": not bool(args.no_timing),
        "arm_a": {"label": args.label_a, "python": py_a, "repo_dir": repo_a, "env": env_a},
        "arm_b": {"label": args.label_b, "python": py_b, "repo_dir": repo_b, "env": env_b},
    }
    if args.mode == "ab":
        plan["probe_modes"] = _parse_modes(args.probe_mode, "both")
    elif args.mode == "ablations":
        selected = [x.strip() for x in args.ablations.split(",") if x.strip()]
        specs = build_ablation_specs(
            base_python=py_a,
            base_repo=repo_a,
            target_pdb=plan["target_pdb"],
            binder_len=int(args.binder_len),
            selected=selected,
            hotspot=plan["hotspot"],
            grad_recycles=int(args.grad_recycles),
            val_recycles=int(args.val_recycles),
        )
        plan["ablations"] = [
            {
                "name": name,
                "mode": pm,
                "arm_a": {"label": a.label, "env": a.env},
                "arm_b": {"label": b.label, "env": b.env},
            }
            for name, _c, pm, a, b in specs
        ]
    elif args.mode == "capacity":
        lens = [int(x.strip()) for x in args.capacity_lens.split(",") if x.strip()]
        plan["capacity_lens"] = lens
        plan["probe_modes"] = _parse_modes(args.probe_mode, "both")
    else:
        plan["max_attempts"] = int(args.max_attempts)
        plan["backend"] = args.backend
        plan["filters"] = os.path.realpath(args.filters)
        plan["advanced"] = os.path.realpath(args.advanced)
    return plan


def main(argv: Sequence[str] | None = None) -> int:
    args = build_arg_parser().parse_args(list(argv) if argv is not None else None)
    plan = build_plan(args)
    if args.dry_run:
        print(json.dumps(plan, indent=2))
        return 0

    params_dir = plan["params_dir"]
    if not params_dir or not os.path.isdir(params_dir):
        print(
            f"ERROR: --params-dir (or BINDCRAFT_AF2_PARAMS) must point to existing AF2 weights; got {params_dir!r}.",
            file=sys.stderr,
        )
        return 2

    arm_a = ArmSpec(plan["arm_a"]["label"], plan["arm_a"]["python"], plan["arm_a"]["repo_dir"], plan["arm_a"]["env"])
    arm_b = ArmSpec(plan["arm_b"]["label"], plan["arm_b"]["python"], plan["arm_b"]["repo_dir"], plan["arm_b"]["env"])
    work_root = tempfile.mkdtemp(prefix="fbc_metal_ab_")
    report: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "plan": plan,
        "results": {},
    }
    try:
        if args.mode == "ab":
            case = CaseSpec(
                name=f"pdl1_L{args.binder_len}",
                target_pdb=plan["target_pdb"],
                binder_len=int(args.binder_len),
                hotspot=plan["hotspot"],
                grad_recycles=int(args.grad_recycles),
                val_recycles=int(args.val_recycles),
            )
            for pm in plan["probe_modes"]:
                report["results"][f"{case.name}_{pm}"] = _run_interleaved_ab(
                    name=f"{case.name}_{pm}",
                    case=case,
                    mode=pm,
                    arm_a=arm_a,
                    arm_b=arm_b,
                    params_dir=params_dir,
                    work_root=work_root,
                    repeats=int(args.repeats),
                    warmup_reps=int(args.warmup_reps),
                    timed_reps=int(args.timed_reps),
                    cooldown_s=float(args.cooldown_s),
                    timeout_s=float(args.timeout_s),
                    enable_timing=bool(plan["enable_timing"]),
                    seed=int(args.seed),
                )
        elif args.mode == "ablations":
            selected = [x.strip() for x in args.ablations.split(",") if x.strip()]
            specs = build_ablation_specs(
                base_python=arm_a.python,
                base_repo=arm_a.repo_dir,
                target_pdb=plan["target_pdb"],
                binder_len=int(args.binder_len),
                selected=selected,
                hotspot=plan["hotspot"],
                grad_recycles=int(args.grad_recycles),
                val_recycles=int(args.val_recycles),
            )
            for name, case, pm, ab_a, ab_b in specs:
                report["results"][name] = _run_interleaved_ab(
                    name=name,
                    case=case,
                    mode=pm,
                    arm_a=ArmSpec(ab_a.label, ab_a.python, ab_a.repo_dir, {**arm_a.env, **ab_a.env}),
                    arm_b=ArmSpec(ab_b.label, ab_b.python, ab_b.repo_dir, {**arm_a.env, **ab_b.env}),
                    params_dir=params_dir,
                    work_root=work_root,
                    repeats=int(args.repeats),
                    warmup_reps=int(args.warmup_reps),
                    timed_reps=int(args.timed_reps),
                    cooldown_s=float(args.cooldown_s),
                    timeout_s=float(args.timeout_s),
                    enable_timing=bool(plan["enable_timing"]),
                    seed=int(args.seed),
                )
        elif args.mode == "capacity":
            fixtures_dir = Path(work_root) / "fixtures"
            cases = build_capacity_cases(
                lens=plan["capacity_lens"],
                binder_len=int(args.binder_len),
                src_target_pdb=Path(plan["target_pdb"]),
                fixtures_dir=fixtures_dir,
            )
            for case in cases:
                cap_entry: dict[str, Any] = {}
                for pm in plan["probe_modes"]:
                    print(f"[CAPACITY] N={case.total_n} ({pm}) ...", flush=True)
                    run = _run_probe(
                        arm=arm_a,
                        case=case,
                        mode=pm,
                        params_dir=params_dir,
                        work_root=work_root,
                        warmup_reps=1,
                        timed_reps=2,
                        timeout_s=float(args.timeout_s),
                        enable_timing=bool(plan["enable_timing"]),
                        seed=int(args.seed),
                    )
                    cap_entry[pm] = run
                    print(
                        f"  -> status={run.get('status')} warm={run.get('warm_median_ms')}ms "
                        f"foot={run.get('metal_peak_phys_footprint_gib')} GiB po_d={run.get('macos_pageouts_delta')}",
                        flush=True,
                    )
                    if float(args.cooldown_s) > 0:
                        time.sleep(float(args.cooldown_s))
                report["results"][str(case.total_n)] = cap_entry
        else:
            runs_a: list[dict[str, Any]] = []
            runs_b: list[dict[str, Any]] = []
            order: list[str] = []
            schedule = [pair for _ in range(max(1, int(args.repeats))) for pair in (("A", arm_a), ("B", arm_b))]
            for idx, (tag, arm) in enumerate(schedule):
                round_idx = (idx // 2) + 1
                print(f"[CAMPAIGN] round {round_idx}/{args.repeats} arm {tag} ({arm.label}) backend={args.backend} ...", flush=True)
                res = _run_campaign_arm(
                    arm=arm,
                    target_pdb=plan["target_pdb"],
                    binder_len=int(args.binder_len),
                    max_attempts=int(args.max_attempts),
                    backend=args.backend,
                    params_dir=params_dir,
                    filters_path=plan["filters"],
                    advanced_path=plan["advanced"],
                    work_root=work_root,
                    seed=int(args.seed) + round_idx - 1,
                    timeout_s=float(args.timeout_s),
                )
                order.append(f"{tag}:{arm.label}")
                (runs_a if tag == "A" else runs_b).append(res)
                print(
                    f"  -> ok={res['ok']} wall={res['wall_s']}s warm_tph={res['warm_traj_per_hr']} "
                    f"foot={res['metal_peak_phys_footprint_gib']} GiB po_d={res['macos_pageouts_delta']}",
                    flush=True,
                )
                if idx + 1 < len(schedule) and float(args.cooldown_s) > 0:
                    time.sleep(float(args.cooldown_s))
            report["results"] = {
                "execution_order": order,
                "runs": {"a": runs_a, "b": runs_b},
                "arm_a_warm_traj_per_hr": _stats([r.get("warm_traj_per_hr") for r in runs_a if r.get("ok")]),
                "arm_b_warm_traj_per_hr": _stats([r.get("warm_traj_per_hr") for r in runs_b if r.get("ok")]),
            }

        md_text = render_markdown_report(report)
        if args.out_json:
            _atomic_write_text(Path(args.out_json), json.dumps(report, indent=2) + "\n")
            print(f"[SAVED JSON] {args.out_json}", flush=True)
        if args.out_md:
            _atomic_write_text(Path(args.out_md), md_text)
            print(f"[SAVED MD] {args.out_md}", flush=True)
        print("\n" + md_text, flush=True)
        return 0
    finally:
        shutil.rmtree(work_root, ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main())
