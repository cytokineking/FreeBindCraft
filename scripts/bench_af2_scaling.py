#!/usr/bin/env python3
"""Path-independent multi-worker AF2 design scaling & bridge benchmark (Track A).

Eliminates stochastic survivor-count skew, Wave-1 XLA deserialization pollution,
and multi-worker tail-drain stragglers via a two-part protocol:

  Part A (Pure AF2 Design Scaling Sweep):
    Runs the real ColabDesign TrajectoryDesignRuntime 4-stage loop with
    FREEBINDCRAFT_BENCH_BYPASS_DESIGN_GATES=1 and optimise_beta=False across a
    deterministic (L_target, L_binder) length grid and matched single-residue
    unchunking-cliff probes. All k workers warm up untimed, synchronize on a
    common barrier, measure steady-state canonical blocks (preserving the exact
    50:25 logits split, best-state resets, configured helicity, and 75:45:5:15
    stage ratio), and for k > 1 keep running unrecorded drain steps until every
    worker completes its measured blocks (100% k-way co-tenancy).

  Part B (Deterministic Frozen Bridge Anchor):
    Connects pure-design scaling to real end-to-end campaigns without a 3x relax
    sweep by replaying archived passing trajectories paired with their real
    archived score-ordered top-2 MPNN sequences through trajectory relax/score,
    MPNN generation (num_seqs=20), and production num_recycles_validation=3
    under no_filters.json with BINDCRAFT_STRICT_BACKEND=1.

Coordinator stays pure-stdlib (never imports JAX) and spawns worker subprocesses
using functions/design_workers.py's exact CUDA BFC / Apple Metal memory envs
pinned to a single device.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import signal
import statistics
import subprocess
import sys
import tempfile
import threading
import time
from types import SimpleNamespace
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import bindcraft_stdlib

_dw = bindcraft_stdlib.load_stdlib_module(
    "_bench_scaling_design_workers",
    os.path.join("functions", "design_workers.py"),
    repo_root=str(ROOT),
)
_tel = bindcraft_stdlib.load_stdlib_module(
    "_bench_scaling_telemetry_utils",
    os.path.join("functions", "telemetry_utils.py"),
    repo_root=str(ROOT),
)
_contracts = bindcraft_stdlib.load_stdlib_module(
    "_bench_scaling_contracts",
    os.path.join("functions", "contracts.py"),
    repo_root=str(ROOT),
)

BENCH_SCHEMA_VERSION = "trackA_v3"

# Canonical 75:45:5:15 ratio = 15:9:1:3 (with 50:25 = 2:1 logits split inside Stage 1).
# scale_factor = 0.4 -> 30 (20+10)/18/2/6 (50 design updates + 6 greedy iters)
# scale_factor = 0.2 -> 15 (10+5)/9/1/3   (25 design updates + 3 greedy iters)
CORE_GRID: list[dict[str, Any]] = [
    {"id": "P1_100",       "L_t": 76,  "L_b": 24,  "ks": [1, 2, 3, 4], "schedule": (30, 18, 2, 6), "blocks": 3},
    {"id": "P2_146",       "L_t": 76,  "L_b": 70,  "ks": [1, 2, 3, 4], "schedule": (30, 18, 2, 6), "blocks": 3},
    {"id": "P3a_224_s50",  "L_t": 174, "L_b": 50,  "ks": [1, 2, 3],    "schedule": (30, 18, 2, 6), "blocks": 3},
    {"id": "P3b_224_l150", "L_t": 74,  "L_b": 150, "ks": [1, 2, 3],    "schedule": (30, 18, 2, 6), "blocks": 3},
    {"id": "P4_320",       "L_t": 224, "L_b": 96,  "ks": [1, 2, 3],    "schedule": (30, 18, 2, 6), "blocks": 2},
    {"id": "P5_406",       "L_t": 256, "L_b": 150, "ks": [1, 2],       "schedule": (15, 9, 1, 3),  "blocks": 2},
    {"id": "P6_512",       "L_t": 416, "L_b": 96,  "ks": [1, 2],       "schedule": (15, 9, 1, 3),  "blocks": 2},
    {"id": "P7_560",       "L_t": 440, "L_b": 120, "ks": [1, 2],       "schedule": (15, 9, 1, 3),  "blocks": 1},
    {"id": "P8_740",       "L_t": 590, "L_b": 150, "ks": [1, 2],       "schedule": (15, 9, 1, 3),  "blocks": 1},
]

QUICK_GRID: list[dict[str, Any]] = [
    {"id": "P2_146",       "L_t": 76,  "L_b": 70,  "ks": [1, 2],       "schedule": (15, 9, 1, 3),  "blocks": 2},
    {"id": "P3a_224_s50",  "L_t": 174, "L_b": 50,  "ks": [1, 2],       "schedule": (15, 9, 1, 3),  "blocks": 2},
    {"id": "P3b_224_l150", "L_t": 74,  "L_b": 150, "ks": [1, 2],       "schedule": (15, 9, 1, 3),  "blocks": 2},
    {"id": "P5_406",       "L_t": 256, "L_b": 150, "ks": [1, 2],       "schedule": (15, 9, 1, 3),  "blocks": 1},
]

# Matched single-residue CUDA unchunking cliff probes (k=1 at identical BFC slice).
CLIFF_PROBES: list[dict[str, Any]] = [
    {"id": "CLIFF_384_fast",    "pair": "384_385", "L_t": 288, "L_b": 96, "cap_env": 384, "expected_subbatch": None, "schedule": (15, 9, 1, 3), "blocks": 1},
    {"id": "CLIFF_385_chunked", "pair": "384_385", "L_t": 289, "L_b": 96, "cap_env": 384, "expected_subbatch": 4,    "schedule": (15, 9, 1, 3), "blocks": 1},
    {"id": "CLIFF_385_fast",    "pair": "384_385", "L_t": 289, "L_b": 96, "cap_env": 512, "expected_subbatch": None, "schedule": (15, 9, 1, 3), "blocks": 1},
    {"id": "CLIFF_512_fast",    "pair": "512_513", "L_t": 416, "L_b": 96, "cap_env": 512, "expected_subbatch": None, "schedule": (15, 9, 1, 3), "blocks": 1},
    {"id": "CLIFF_513_chunked", "pair": "512_513", "L_t": 417, "L_b": 96, "cap_env": 512, "expected_subbatch": 4,    "schedule": (15, 9, 1, 3), "blocks": 1},
    {"id": "CLIFF_513_fast",    "pair": "512_513", "L_t": 417, "L_b": 96, "cap_env": 768, "expected_subbatch": None, "schedule": (15, 9, 1, 3), "blocks": 1},
]

# Real archived BindCraft trajectories paired with their exact top-2 score-ordered MPNN sequences.
BRIDGE_ANCHORS: list[dict[str, Any]] = [
    {
        "anchor_id": "ubq_146",
        "L_t": 76,
        "L_b": 70,
        "traj_candidates": [
            "runs/multipack-benchmark-20261206/apple/ubiquitin_tmol_w1_n6/output/Trajectory/UBQ_MP_l70_s121958.pdb",
            "benchmarks/fixtures/UBQ_MP_l70_s121958.pdb",
        ],
        "fixed_seqs": [
            "SPVLERLRERFAPEDWPLVEEALEWFDEFMAKEKETEKDYEPDSQEDLDEMKLWYVEAFMVYRGVPVRDL",
            "SPVEERLRRRFPEEDWPRVREALEWFEKFMEEEKKTEKDYEPDSQEDLDEMKLWYVEAFMVYEGIPVRDL",
        ],
    },
    {
        "anchor_id": "ca2_406",
        "L_t": 256,
        "L_b": 150,
        "traj_candidates": [
            "runs/multipack-benchmark-20261206/cuda_l40/extracted/ca2_tmol_w1/output/Trajectory/CA2_MP_l150_s121958.pdb",
            "benchmarks/fixtures/CA2_MP_l150_s121958.pdb",
        ],
        "fixed_seqs": [
            "MSEAEKRNEYYRRLVELLGKRVPEVLEEAKAKGVKVPSAALHHLPNYLLYVLKEAYNDPNVSEEVKKELALVIAEIFRKLAEQAEGEAKEILLEMADLLGDPENLDWEKLEELKEKLREASDVETDPTPEEKAFMEKLYETLWEIRKEAE",
            "MSEAEKRQEYYKKLVEYLGEEIPKVIEEAKKKGVKIPNAALHHLPNYLLYQLLKAYNDPNVSEEIKKELALVVAEILRKLAEQAEGELKEILLEMSELLGNPENFDEKKLLELKEQLREASDVETDPTEEEKEFMEKLYETLWNIEKKAK",
        ],
    },
]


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


def _atomic_write_json(path: Path, payload: Any) -> None:
    _atomic_write_text(path, json.dumps(payload, indent=2) + "\n")


def _coord_pid_alive(pid: int | None) -> bool:
    if not pid or pid <= 0:
        return True
    try:
        os.kill(int(pid), 0)
        return True
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError:
        return False


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _cell_fingerprint(payload: dict[str, Any]) -> str:
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()[:24]


def _find_source_pdb(preferred_len: int) -> Path:
    ubq = ROOT / "example" / "ubiquitin_1ubq.pdb"
    pdl1 = ROOT / "example" / "PDL1.pdb"
    ca2_candidates = [
        ROOT / "runs/metal-pr36-benchmark-20261028/inputs/ca2/fixed-fixture/target.pdb",
        ROOT / "runs/expanded-gpu-benchmark-20261023/inputs/fixed-fixture/target.pdb",
        ROOT / "benchmarks/fixtures/ca2_256.pdb",
    ]
    if preferred_len == 76 and ubq.is_file():
        return ubq
    if preferred_len == 115 and pdl1.is_file():
        return pdl1
    for c in ca2_candidates:
        if c.is_file():
            return c
    if pdl1.is_file():
        return pdl1
    return ubq


def _extract_chain_residues(pdb_path: Path, chain_id: str = "A") -> list[list[str]]:
    """Return ordered list of residues (each a list of ATOM lines) from chain_id."""
    residues: list[list[str]] = []
    cur_key: tuple[str, str] | None = None
    cur_lines: list[str] = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM  "):
            continue
        if len(line) < 54:
            continue
        if line[21] != chain_id:
            continue
        alt = line[16]
        if alt not in (" ", "A"):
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
    complete = []
    for res in residues:
        atoms = {l[12:16].strip() for l in res}
        if {"N", "CA", "C", "O"}.issubset(atoms):
            complete.append(res)
    return complete


def ensure_target_fixture(fixtures_dir: Path, target_len: int) -> tuple[Path, str]:
    """Return (pdb_path, sha256) for a deterministic, coordinate-complete single-chain A target."""
    fixtures_dir.mkdir(parents=True, exist_ok=True)
    src = _find_source_pdb(target_len)
    src_res = _extract_chain_residues(src, "A")
    out_pdb = fixtures_dir / f"target_L{target_len}.pdb"
    if len(src_res) == target_len:
        if not out_pdb.is_file():
            shutil.copy2(src, out_pdb)
        return out_pdb, _sha256_file(out_pdb)

    if out_pdb.is_file():
        existing_res = _extract_chain_residues(out_pdb, "A")
        if len(existing_res) == target_len:
            return out_pdb, _sha256_file(out_pdb)

    if not src_res:
        raise RuntimeError(f"Could not extract complete chain A residues from {src}")

    out_lines: list[str] = []
    atom_serial = 1
    tile_size = len(src_res)
    for idx in range(target_len):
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
            new_line = (
                f"ATOM  {atom_serial:5d} {line[12:16]} {line[17:20]} A{res_seq:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}{tail}"
            )
            out_lines.append(new_line)
            atom_serial += 1
    out_lines.append("TER")
    out_lines.append("END")
    _atomic_write_text(out_pdb, "\n".join(out_lines) + "\n")
    verify = _extract_chain_residues(out_pdb, "A")
    if len(verify) != target_len:
        raise RuntimeError(f"Generated fixture {out_pdb} has {len(verify)} residues, expected {target_len}")
    return out_pdb, _sha256_file(out_pdb)


def _start_coord_watchdog(coord_pid: int | None) -> None:
    """Exit worker immediately if coordinator disappears (even mid-XLA-compile)."""
    if not coord_pid or int(coord_pid) <= 0:
        return
    pid_i = int(coord_pid)

    def _watch() -> None:
        while True:
            time.sleep(1.0)
            if not _coord_pid_alive(pid_i):
                os._exit(2)

    t = threading.Thread(target=_watch, name="fbc-coord-watchdog", daemon=True)
    t.start()


def _extract_chain_resnames(pdb_path: Path, chain_id: str = "A") -> list[str]:
    return [res[0][17:20].strip() for res in _extract_chain_residues(pdb_path, chain_id)]


def _ensure_bridge_target_fixture(fixtures_dir: Path, anchor_id: str, traj_pdb: Path, expected_L_t: int) -> tuple[Path, str]:
    """Return a target PDB whose Chain A sequence matches traj_pdb Chain A 100%."""
    traj_a_res = _extract_chain_residues(traj_pdb, "A")
    if len(traj_a_res) != expected_L_t:
        raise RuntimeError(f"Bridge trajectory {traj_pdb} has {len(traj_a_res)} Chain A residues, expected {expected_L_t}")
    traj_seq = [r[0][17:20].strip() for r in traj_a_res]

    # Prefer original starting target PDB ONLY if its Chain A sequence matches 100%.
    src_cand = _find_source_pdb(expected_L_t)
    if src_cand.is_file() and _extract_chain_resnames(src_cand, "A") == traj_seq:
        out_pdb = fixtures_dir / f"bridge_target_{anchor_id}.pdb"
        if not out_pdb.is_file() or _extract_chain_resnames(out_pdb, "A") != traj_seq:
            shutil.copy2(src_cand, out_pdb)
        return out_pdb, _sha256_file(out_pdb)

    # Otherwise extract Chain A verbatim from the archived bridge trajectory PDB!
    out_pdb = fixtures_dir / f"bridge_target_{anchor_id}.pdb"
    lines: list[str] = []
    for res in traj_a_res:
        lines.extend(res)
    lines.append("TER")
    lines.append("END")
    _atomic_write_text(out_pdb, "\n".join(lines) + "\n")
    if _extract_chain_resnames(out_pdb, "A") != traj_seq:
        raise RuntimeError(f"Extracted bridge target {out_pdb} Chain A mismatch vs {traj_pdb}")
    return out_pdb, _sha256_file(out_pdb)


def _env_fingerprint_fields(envs: list[dict[str, str]]) -> dict[str, Any]:
    return {
        "cuda_fast_kernels": os.environ.get("FREEBINDCRAFT_CUDA_FAST_KERNELS"),
        "metal_fast_kernels": os.environ.get("FREEBINDCRAFT_METAL_FAST_KERNELS"),
        "xla_mem_fractions": [e.get("XLA_PYTHON_CLIENT_MEM_FRACTION") for e in envs],
        "cuda_max_unchunked_lens": [e.get("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN") for e in envs],
        "metal_sys_mbs": [e.get("METALJAX_MEM_SYS_MB") for e in envs],
        "metal_budget_mbs": [e.get("METALJAX_MEM_BUDGET_MB") for e in envs],
    }


def _find_archived_bridge_trajectory(anchor: dict[str, Any]) -> Path | None:
    for rel in anchor.get("traj_candidates", []):
        p = ROOT / rel
        if p.is_file():
            a_len = len(_extract_chain_residues(p, "A"))
            b_len = len(_extract_chain_residues(p, "B"))
            if a_len == int(anchor["L_t"]) and b_len == int(anchor["L_b"]):
                return p
    return None


def _base_advanced_settings(schedule: tuple[int, int, int, int]) -> dict[str, Any]:
    base_path = ROOT / "settings_advanced" / "default_4stage_multimer.json"
    adv = json.loads(base_path.read_text(encoding="utf-8"))
    s_soft, s_temp, s_hard, s_greedy = schedule
    adv.update({
        "design_algorithm": "4stage",
        "soft_iterations": int(s_soft),
        "temporary_iterations": int(s_temp),
        "hard_iterations": int(s_hard),
        "greedy_iterations": int(s_greedy),
        "greedy_percentage": 1,
        "optimise_beta": False,
        "num_recycles_design": 1,
        "num_recycles_validation": 3,
        "num_seqs": 20,
        "max_mpnn_sequences": 2,
        "enable_rejection_check": False,
        "save_design_animations": False,
        "save_design_trajectory_plots": False,
        "save_trajectory_pickle": False,
        "zip_animations": False,
        "zip_plots": False,
        "trajectory_cache": True,
        "af_params_dir": str(ROOT / "params"),
    })
    return adv


def _inspect_runner_subbatch(af_model: Any) -> Any:
    """Read the real traced subbatch_size from ColabDesign's runner config."""
    try:
        return af_model._model["runner"].config.model.global_config.subbatch_size
    except Exception:
        pass
    try:
        return af_model._config.model.global_config.subbatch_size
    except Exception:
        return "UNKNOWN"


# =============================================================================
# WORKER SUBPROCESS ENTRYPOINT (Imports JAX/ColabDesign ONLY inside worker!)
# =============================================================================
def _run_design_worker(args: argparse.Namespace) -> int:
    spec = json.loads(Path(args.worker_spec).read_text(encoding="utf-8"))
    wid = int(spec["worker_id"])
    k_total = int(spec.get("k", 1))
    coord_pid = spec.get("coord_pid")
    coord_dir = Path(spec["coord_dir"])
    out_json = coord_dir / f"worker_{wid:02d}_result.json"
    ready_file = coord_dir / f"ready_{wid:02d}.json"
    done_file = coord_dir / f"done_{wid:02d}.json"
    go_flag = coord_dir / "go.flag"
    stop_flag = coord_dir / "stop.flag"
    abort_flag = coord_dir / "abort.flag"

    os.environ["FREEBINDCRAFT_BENCH_BYPASS_DESIGN_GATES"] = "1"
    _start_coord_watchdog(coord_pid)
    t_proc_start = time.monotonic()

    try:
        import jax
        from functions import check_jax_gpu, load_helicity
        from functions.colabdesign_utils import (
            TrajectoryDesignRuntime,
            _observe_method_durations,
        )
        from functions.generic_utils import load_af2_models, perform_advanced_settings_check

        active_kernels = check_jax_gpu() or {}
        t_after_jax = time.monotonic()

        active_flash_backend = None
        cuda_threshold = None
        if jax.default_backend().lower() in ("gpu", "cuda"):
            try:
                from functions import cuda_utils
                active_flash_backend = getattr(cuda_utils, "_CUDA_ACTIVE_FLASH_BACKEND", None)
                cuda_threshold = cuda_utils.cuda_subbatch_threshold()
            except Exception:
                pass
        elif jax.default_backend().lower() == "metal":
            active_flash_backend = (
                "metal_flash_tri_attn"
                if (active_kernels.get("flash_attn") or active_kernels.get("flash_tri_attn"))
                else "metal_stock"
            )

        adv = perform_advanced_settings_check(dict(spec["advanced_settings"]), str(ROOT))
        design_models, _, _ = load_af2_models(adv["use_multimer_design"])
        helicity_val = float(load_helicity(adv))

        target_pdb = str(spec["target_pdb"])
        L_b = int(spec["L_b"])
        s_soft, s_temp, s_hard, s_greedy = [int(x) for x in spec["schedule"]]
        # Preserve production 50:25 (2:1) Stage-1 logits split & best-state reset.
        s1a = (2 * s_soft) // 3 if s_soft >= 3 else s_soft
        s1b = s_soft - s1a
        greedy_tries = math.ceil(L_b * (adv["greedy_percentage"] / 100.0))
        num_blocks = int(spec["blocks"])
        seed_base = int(spec["seed_base"])

        runtime = TrajectoryDesignRuntime()
        t_warm0 = time.monotonic()
        af_model = runtime.prepare(
            target_pdb, "A", None, L_b, seed_base + wid * 97, helicity_val, adv
        )

        # Untimed warmup of BOTH grad_fn (design_logits) and fn (predict) executables.
        af_model.design_logits(
            iters=2, e_soft=0.9, models=design_models, num_models=1,
            sample_models=adv["sample_models"], ramp_recycles=False, save_best=True, verbose=False,
        )
        warm_seq = af_model.aux["seq"]["logits"].argmax(-1)
        af_model.predict(seq=warm_seq, models=[design_models[0]], num_recycles=adv["num_recycles_design"], verbose=False)
        jax.block_until_ready(af_model.aux["plddt"])
        warmup_s = time.monotonic() - t_warm0

        actual_L_t = int(getattr(af_model, "_target_len", spec["L_t"]))
        actual_L_b = int(getattr(af_model, "_binder_len", L_b))
        traced_subbatch = _inspect_runner_subbatch(af_model)
        mem_warmup = _tel.sample_worker_memory()

        ready_payload = {
            "worker_id": wid,
            "pid": os.getpid(),
            "status": "ready",
            "import_jax_s": round(t_after_jax - t_proc_start, 4),
            "warmup_s": round(warmup_s, 4),
            "actual_L_t": actual_L_t,
            "actual_L_b": actual_L_b,
            "actual_N": actual_L_t + actual_L_b,
            "helicity_value": helicity_val,
            "s1_split": [s1a, s1b],
            "traced_subbatch_size": traced_subbatch,
            "active_flash_backend": active_flash_backend,
            "cuda_subbatch_threshold": cuda_threshold,
            "xla_mem_fraction": os.environ.get("XLA_PYTHON_CLIENT_MEM_FRACTION"),
            "cuda_max_unchunked_len": os.environ.get("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"),
            "metal_budget_mb": os.environ.get("METALJAX_MEM_BUDGET_MB"),
            "metal_sys_mb": os.environ.get("METALJAX_MEM_SYS_MB"),
            "mem_warmup": mem_warmup,
        }
        _atomic_write_json(ready_file, ready_payload)

        # Wait for barrier release from coordinator (with coordinator liveness check).
        while not go_flag.exists():
            if abort_flag.exists() or not _coord_pid_alive(coord_pid):
                return 2
            time.sleep(0.05)

        block_records: list[dict[str, Any]] = []
        all_update_durs: list[float] = []
        all_greedy_durs: list[float] = []
        t_window_start_ns = time.monotonic_ns()

        for b_idx in range(num_blocks):
            if abort_flag.exists() or not _coord_pid_alive(coord_pid):
                return 2
            t_b0 = time.monotonic()
            af_model = runtime.prepare(
                target_pdb, "A", None, L_b, seed_base + b_idx * 1009 + wid * 17, helicity_val, adv
            )
            update_durs: list[float] = []
            greedy_durs: list[float] = []

            t_upd0 = time.monotonic()
            with _observe_method_durations(af_model, "step", update_durs):
                if s1a > 0:
                    af_model.design_logits(
                        iters=s1a, e_soft=0.9, models=design_models, num_models=1,
                        sample_models=adv["sample_models"], ramp_recycles=False, save_best=True, verbose=False,
                    )
                if s1b > 0:
                    af_model.clear_best()
                    af_model.design_logits(
                        iters=s1b, e_soft=1.0, models=design_models, num_models=1,
                        sample_models=adv["sample_models"], ramp_recycles=False, save_best=True, verbose=False,
                    )
                if s_soft > 0:
                    af_model._tmp["seq_logits"] = af_model.aux["seq"]["logits"]
                if s_temp > 0:
                    af_model.clear_best()
                    af_model.design_soft(
                        s_temp, e_temp=1e-2, models=design_models, num_models=1,
                        sample_models=adv["sample_models"], ramp_recycles=False, save_best=True, verbose=False,
                    )
                if s_hard > 0:
                    af_model.clear_best()
                    af_model.design_hard(
                        s_hard, temp=1e-2, models=design_models, num_models=1,
                        sample_models=adv["sample_models"], dropout=False, ramp_recycles=False, save_best=True, verbose=False,
                    )
            jax.block_until_ready(af_model.aux["plddt"])
            updates_wall_s = time.monotonic() - t_upd0

            t_grd0 = time.monotonic()
            with _observe_method_durations(af_model, "predict", greedy_durs):
                if s_greedy > 0:
                    af_model.design_pssm_semigreedy(
                        soft_iters=0, hard_iters=s_greedy, tries=greedy_tries,
                        models=design_models, num_models=1,
                        sample_models=adv["sample_models"], ramp_models=False, save_best=True, verbose=False,
                    )
            jax.block_until_ready(af_model.aux["plddt"])
            greedy_wall_s = time.monotonic() - t_grd0
            block_wall_s = time.monotonic() - t_b0

            expected_updates = s_soft + s_temp + s_hard
            expected_greedy = (1 + s_greedy * greedy_tries) if s_greedy > 0 else 0
            if len(update_durs) != expected_updates or len(greedy_durs) != expected_greedy:
                raise RuntimeError(
                    f"Step count mismatch: got ({len(update_durs)}, {len(greedy_durs)}), "
                    f"expected ({expected_updates}, {expected_greedy})"
                )

            all_update_durs.extend(update_durs)
            all_greedy_durs.extend(greedy_durs)
            block_records.append({
                "block": b_idx,
                "block_wall_s": round(block_wall_s, 6),
                "updates_wall_s": round(updates_wall_s, 6),
                "greedy_wall_s": round(greedy_wall_s, 6),
                "n_updates": len(update_durs),
                "n_greedy": len(greedy_durs),
                "median_update_s": round(statistics.median(update_durs), 6) if update_durs else None,
                "median_greedy_s": round(statistics.median(greedy_durs), 6) if greedy_durs else None,
            })

        t_window_end_ns = time.monotonic_ns()
        mem_post = _tel.sample_worker_memory()
        _atomic_write_json(done_file, {"worker_id": wid, "done_mono_ns": t_window_end_ns})

        # Keep-Hot Tail Drain ONLY for multi-worker co-tenancy (k > 1); skip for solo runs!
        drain_steps = 0
        if k_total > 1:
            while not stop_flag.exists() and not abort_flag.exists() and _coord_pid_alive(coord_pid):
                af_model.design_logits(
                    iters=2, e_soft=0.9, models=design_models, num_models=1,
                    sample_models=adv["sample_models"], ramp_recycles=False, save_best=False, verbose=False,
                )
                jax.block_until_ready(af_model.aux["plddt"])
                drain_steps += 2

        measured_s = (t_window_end_ns - t_window_start_ns) / 1e9
        total_updates = len(all_update_durs)
        total_greedy = len(all_greedy_durs)
        full_updates = 125
        full_greedy = 1 + 15 * greedy_tries
        mean_upd_s = sum(all_update_durs) / total_updates if total_updates else 0.0
        mean_grd_s = sum(all_greedy_durs) / total_greedy if total_greedy else 0.0
        proj_full_design_s = full_updates * mean_upd_s + full_greedy * mean_grd_s

        result = {
            "status": "ok",
            "worker_id": wid,
            "pid": os.getpid(),
            "actual_L_t": actual_L_t,
            "actual_L_b": actual_L_b,
            "actual_N": actual_L_t + actual_L_b,
            "helicity_value": helicity_val,
            "s1_split": [s1a, s1b],
            "greedy_tries": greedy_tries,
            "traced_subbatch_size": traced_subbatch,
            "active_flash_backend": active_flash_backend,
            "cuda_subbatch_threshold": cuda_threshold,
            "xla_mem_fraction": os.environ.get("XLA_PYTHON_CLIENT_MEM_FRACTION"),
            "cuda_max_unchunked_len": os.environ.get("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"),
            "metal_budget_mb": os.environ.get("METALJAX_MEM_BUDGET_MB"),
            "metal_sys_mb": os.environ.get("METALJAX_MEM_SYS_MB"),
            "warmup_s": round(warmup_s, 4),
            "measured_window_s": round(measured_s, 6),
            "window_start_mono_ns": t_window_start_ns,
            "window_end_mono_ns": t_window_end_ns,
            "n_blocks": num_blocks,
            "n_updates": total_updates,
            "n_greedy": total_greedy,
            "drain_steps": drain_steps,
            "updates_per_s": round(total_updates / sum(b["updates_wall_s"] for b in block_records), 6),
            "greedy_per_s": round(total_greedy / sum(b["greedy_wall_s"] for b in block_records), 6) if total_greedy else 0.0,
            "blocks_per_s": round(num_blocks / measured_s, 6),
            "mean_update_s": round(mean_upd_s, 6),
            "median_update_s": round(statistics.median(all_update_durs), 6) if all_update_durs else None,
            "p95_update_s": round(sorted(all_update_durs)[min(len(all_update_durs) - 1, int(0.95 * (len(all_update_durs) - 1)))], 6) if all_update_durs else None,
            "mean_greedy_s": round(mean_grd_s, 6),
            "median_greedy_s": round(statistics.median(all_greedy_durs), 6) if all_greedy_durs else None,
            "projected_full_4stage_design_s": round(proj_full_design_s, 4),
            "mem_warmup": mem_warmup,
            "mem_post": mem_post,
            "blocks": block_records,
        }
        _atomic_write_json(out_json, result)
        return 0
    except Exception as exc:
        err = {"status": "error", "worker_id": wid, "error": f"{type(exc).__name__}: {exc}"}
        try:
            _atomic_write_json(ready_file, err)
            _atomic_write_json(out_json, err)
        except Exception:
            pass
        raise


def _run_bridge_worker(args: argparse.Namespace) -> int:
    """Part B worker: replay archived trajectory through real relax/score/MPNN/3-recycle validation."""
    spec = json.loads(Path(args.worker_spec).read_text(encoding="utf-8"))
    wid = int(spec["worker_id"])
    k_total = int(spec.get("k", 1))
    coord_pid = spec.get("coord_pid")
    coord_dir = Path(spec["coord_dir"])
    out_json = coord_dir / f"worker_{wid:02d}_result.json"
    ready_file = coord_dir / f"ready_{wid:02d}.json"
    done_file = coord_dir / f"done_{wid:02d}.json"
    go_flag = coord_dir / "go.flag"
    stop_flag = coord_dir / "stop.flag"
    abort_flag = coord_dir / "abort.flag"

    os.environ["BINDCRAFT_STRICT_BACKEND"] = "1"
    _start_coord_watchdog(coord_pid)
    backend = str(spec["backend"])
    work_root = coord_dir / f"w{wid:02d}_out"
    design_paths = {
        k: str(work_root / k)
        for k in (
            "Trajectory", "Trajectory/Relaxed", "Trajectory/LowConfidence",
            "Trajectory/Clashing", "Trajectory/Plots", "Trajectory/Animation",
            "MPNN", "MPNN/Relaxed", "MPNN/Binder", "Accepted", "Rejected",
        )
    }
    for p in design_paths.values():
        os.makedirs(p, exist_ok=True)
    failure_csv = str(work_root / "failure_csv.csv")
    _atomic_write_text(Path(failure_csv), "Trajectory_Clashes\n0\n")

    def _should_stop_drain() -> bool:
        return stop_flag.exists() or abort_flag.exists() or not _coord_pid_alive(coord_pid)

    try:
        from functions import (
            check_jax_gpu,
            load_af2_models,
            perform_advanced_settings_check,
            pr_relax,
            score_interface,
            mpnn_gen_sequence,
            ValidationModelRuntime,
            predict_binder_complex,
            predict_binder_alone,
            unaligned_rmsd,
            target_pdb_rmsd,
            calc_ss_percentage,
            calculate_clash_score,
            load_pyrosetta,
            is_tmol_available,
        )

        check_jax_gpu()
        use_pyrosetta = False
        if backend == "pyrosetta":
            pr_mod = load_pyrosetta()
            if pr_mod is None:
                raise RuntimeError("PyRosetta requested for bridge under BINDCRAFT_STRICT_BACKEND=1 but not installed")
            adv_tmp = perform_advanced_settings_check(dict(spec["advanced_settings"]), str(ROOT))
            pr_mod.init(
                f'-ignore_unrecognized_res -ignore_zero_occupancy -mute all '
                f'-holes:dalphaball {adv_tmp["dalphaball_path"]} '
                f'-corrections::beta_nov16 true -relax:default_repeats 1'
            )
            use_pyrosetta = True
        elif backend == "tmol":
            if not is_tmol_available():
                raise RuntimeError("tmol requested for bridge under BINDCRAFT_STRICT_BACKEND=1 but unavailable")

        adv = perform_advanced_settings_check(dict(spec["advanced_settings"]), str(ROOT))
        _, prediction_models, multimer_validation = load_af2_models(adv["use_multimer_design"])
        filters = json.loads((ROOT / "settings_filters" / "no_filters.json").read_text(encoding="utf-8"))

        target_pdb = str(spec["target_pdb"])
        src_traj_pdb = Path(spec["traj_pdb"])
        L_b = int(spec["L_b"])
        fixed_seqs: list[str] = list(spec["fixed_seqs"])
        n_replays = int(spec["replays"])

        val_rt = ValidationModelRuntime()

        def _exec_one_replay(tag: str, *, allow_early_stop: bool = False) -> dict[str, Any] | None:
            tt = _tel.TrajectoryTelemetry(attempt_index=1, claim_id=tag)
            tt.design_name = tag
            tt.L_binder = L_b
            traj_pdb = os.path.join(design_paths["Trajectory"], f"{tag}.pdb")
            shutil.copy2(src_traj_pdb, traj_pdb)
            traj_relaxed = os.path.join(design_paths["Trajectory/Relaxed"], f"{tag}.pdb")
            tt.mark_stage("claim_sched_s", next_stage="traj_relax_s")

            if allow_early_stop and _should_stop_drain():
                return None
            pr_relax(traj_pdb, traj_relaxed, use_pyrosetta=use_pyrosetta, backend=backend)
            if not os.path.isfile(traj_relaxed) or os.path.getsize(traj_relaxed) == 0:
                raise RuntimeError(f"Trajectory relax failed to write {traj_relaxed}")
            if _sha256_file(Path(traj_pdb)) == _sha256_file(Path(traj_relaxed)):
                raise RuntimeError(f"Trajectory relax fallback copy detected (byte-identical PDB): {traj_relaxed}")
            n_relaxes = 1
            tt.mark_stage("traj_relax_s", next_stage="traj_score_s")

            if allow_early_stop and _should_stop_drain():
                return None
            _ = calculate_clash_score(traj_pdb)
            _ = calculate_clash_score(traj_relaxed)
            _, _, iface_res = score_interface(traj_relaxed, "B", use_pyrosetta=use_pyrosetta, backend=backend)
            n_scorings = 1
            if not iface_res or not str(iface_res).strip():
                raise RuntimeError(f"Bridge trajectory {tag} produced empty interface residues")
            _ = calc_ss_percentage(traj_pdb, adv, "B", interface_residues=iface_res)
            _ = target_pdb_rmsd(traj_pdb, target_pdb, "A")
            tt.mark_stage("traj_score_s", next_stage="mpnn_gen_s")

            if allow_early_stop and _should_stop_drain():
                return None
            mpnn_out = mpnn_gen_sequence(traj_pdb, "B", iface_res, adv, clear_gpu_memory=False)
            n_mpnn_draws = len(mpnn_out.get("seq", []))
            if n_mpnn_draws != int(adv["num_seqs"]):
                raise RuntimeError(f"Expected {adv['num_seqs']} MPNN draws, got {n_mpnn_draws}")
            tt.counts["n_mpnn_raw"] = n_mpnn_draws
            tt.mark_stage("mpnn_gen_s", next_stage="val_prep_complex_s")

            if allow_early_stop and _should_stop_drain():
                return None
            c_model = val_rt.get_complex_model(target_pdb, "A", traj_pdb, L_b, adv, multimer_validation)
            tt.mark_stage("val_prep_complex_s", next_stage="mpnn_loop_total_s")

            b_model = None
            n_complex_preds = 0
            n_mono_preds = 0
            for idx_s, seq in enumerate(fixed_seqs):
                if allow_early_stop and _should_stop_drain():
                    return None
                m_name = f"{tag}_mpnn{idx_s + 1}"
                tt.counts["n_mpnn_attempted"] += 1
                c_stats, passed, _ = predict_binder_complex(
                    c_model, seq, m_name, target_pdb, "A", L_b, traj_pdb,
                    prediction_models, adv, filters, design_paths, failure_csv,
                    use_pyrosetta=use_pyrosetta, backend=backend, telemetry=tt,
                )
                n_complex_preds += len(c_stats)
                if not passed:
                    raise RuntimeError(f"Expected no_filters bridge candidate {m_name} to pass AF2 filters")

                if allow_early_stop and _should_stop_drain():
                    return None
                t_sc = time.monotonic()
                for m_num in prediction_models:
                    mpdb = os.path.join(design_paths["MPNN"], f"{m_name}_model{m_num+1}.pdb")
                    mrpdb = os.path.join(design_paths["MPNN/Relaxed"], f"{m_name}_model{m_num+1}.pdb")
                    if not os.path.isfile(mrpdb) or os.path.getsize(mrpdb) == 0:
                        raise RuntimeError(f"Missing relaxed MPNN structure {mrpdb}")
                    if os.path.isfile(mpdb) and _sha256_file(Path(mpdb)) == _sha256_file(Path(mrpdb)):
                        raise RuntimeError(f"MPNN relax fallback copy detected (byte-identical PDB): {mrpdb}")
                    n_relaxes += 1
                    _ = calculate_clash_score(mpdb)
                    _ = calculate_clash_score(mrpdb)
                    _, _, m_iface = score_interface(mrpdb, "B", use_pyrosetta=use_pyrosetta, backend=backend)
                    n_scorings += 1
                    _ = calc_ss_percentage(mpdb, adv, "B", interface_residues=m_iface)
                    _ = unaligned_rmsd(traj_pdb, mpdb, "B", "B", use_pyrosetta=use_pyrosetta, backend=backend)
                    _ = target_pdb_rmsd(mpdb, target_pdb, "A")
                tt.add_sub("mpnn_score_s", time.monotonic() - t_sc)

                if allow_early_stop and _should_stop_drain():
                    return None
                if b_model is None:
                    t_mp = time.monotonic()
                    b_model = val_rt.get_binder_model(L_b, adv, multimer_validation)
                    tt.add_sub("val_prep_monomer_s", time.monotonic() - t_mp)
                b_stats = predict_binder_alone(
                    b_model, seq, m_name, L_b, traj_pdb, "B", prediction_models,
                    adv, design_paths, use_pyrosetta=use_pyrosetta, backend=backend, telemetry=tt,
                )
                n_mono_preds += len(b_stats)
                t_mr = time.monotonic()
                for m_num in prediction_models:
                    bpdb = os.path.join(design_paths["MPNN/Binder"], f"{m_name}_model{m_num+1}.pdb")
                    _ = unaligned_rmsd(traj_pdb, bpdb, "B", "A", use_pyrosetta=use_pyrosetta, backend=backend)
                tt.add_sub("monomer_align_rmsd_s", time.monotonic() - t_mr)
                tt.counts["n_mpnn_accepted"] += 1

            tt.mark_stage("mpnn_loop_total_s", next_stage="traj_cleanup_s")
            tt.exit_gate = "FULL"
            tt.status = "completed"
            rec = tt.to_record(trailing_stage="traj_cleanup_s")
            expected_preds = len(fixed_seqs) * len(prediction_models)
            expected_rs = 1 + expected_preds
            rec["observed_counts"] = {
                "mpnn_draws": n_mpnn_draws,
                "candidates": len(fixed_seqs),
                "complex_preds": n_complex_preds,
                "monomer_preds": n_mono_preds,
                "relaxes": n_relaxes,
                "scorings": n_scorings,
                "interface_res_count": len([x for x in str(iface_res).split(",") if x.strip()]),
            }
            if (
                n_complex_preds != expected_preds
                or n_mono_preds != expected_preds
                or n_relaxes != expected_rs
                or n_scorings != expected_rs
            ):
                raise RuntimeError(f"Bridge observed count assertion failed: {rec['observed_counts']}")
            return rec

        # Untimed warmup replay (warms complex + monomer XLA graphs and backend worker).
        warm_rec = _exec_one_replay(f"w{wid}_warm")
        assert warm_rec is not None
        _atomic_write_json(ready_file, {
            "worker_id": wid,
            "pid": os.getpid(),
            "status": "ready",
            "warmup_s": warm_rec["dur_total_s"],
            "observed_counts": warm_rec["observed_counts"],
            "mem_warmup": _tel.sample_worker_memory(),
        })

        while not go_flag.exists():
            if abort_flag.exists() or not _coord_pid_alive(coord_pid):
                return 2
            time.sleep(0.05)

        t0_ns = time.monotonic_ns()
        replay_recs = []
        for r in range(n_replays):
            if abort_flag.exists() or not _coord_pid_alive(coord_pid):
                return 2
            rec_r = _exec_one_replay(f"w{wid}_r{r}")
            assert rec_r is not None
            replay_recs.append(rec_r)
        t1_ns = time.monotonic_ns()
        _atomic_write_json(done_file, {"worker_id": wid, "done_mono_ns": t1_ns})

        drain_replays = 0
        if k_total > 1:
            while not _should_stop_drain():
                drained = _exec_one_replay(f"w{wid}_drain{drain_replays}", allow_early_stop=True)
                if drained is None:
                    break
                drain_replays += 1

        _atomic_write_json(out_json, {
            "status": "ok",
            "worker_id": wid,
            "pid": os.getpid(),
            "backend": backend,
            "window_start_mono_ns": t0_ns,
            "window_end_mono_ns": t1_ns,
            "measured_window_s": round((t1_ns - t0_ns) / 1e9, 4),
            "warmup_s": warm_rec["dur_total_s"],
            "n_replays": n_replays,
            "drain_replays": drain_replays,
            "mean_replay_s": round(statistics.mean(r["dur_total_s"] for r in replay_recs), 4),
            "replays": replay_recs,
            "mem_post": _tel.sample_worker_memory(),
        })
        return 0
    except Exception as exc:
        err = {"status": "error", "worker_id": wid, "error": f"{type(exc).__name__}: {exc}"}
        try:
            _atomic_write_json(ready_file, err)
            _atomic_write_json(out_json, err)
        except Exception:
            pass
        raise


# =============================================================================
# COORDINATOR (Pure Stdlib — Never Imports JAX!)
# =============================================================================
def _select_pinned_gpu(platform_mode: str, requested_gpu_id: str | None = None) -> str | None:
    """Discover visible GPUs and pin ONE device strictly matching platform_mode."""
    vis = _dw.visible_design_gpus()
    if platform_mode == "metal":
        matching = [g for g in vis if _dw._is_metal_gpu_id(str(g))]
    else:
        matching = [g for g in vis if not _dw._is_metal_gpu_id(str(g))]
    if not matching:
        return None
    if requested_gpu_id is not None:
        req = str(requested_gpu_id).strip()
        if req in matching:
            return req
        if req.isdigit() and 0 <= int(req) < len(matching):
            return matching[int(req)]
        return None
    return str(matching[0])


def _plan_worker_envs(
    *,
    platform_mode: str,
    k: int,
    L_t: int,
    L_b: int,
    memory_cap: float,
    backend: str = "pyrosetta",
    override_unchunked_cap: int | None = None,
    pinned_gpu: str | None = None,
    strict_backend: bool = False,
) -> tuple[bool, list[dict[str, str]], dict[str, Any]]:
    """Compute exact single-GPU worker envs via design_workers.py; return (admitted, envs, meta)."""
    target_gpu = _select_pinned_gpu(platform_mode, pinned_gpu)
    if target_gpu is None:
        return False, [], {
            "requested_k": int(k),
            "granted_k": 0,
            "pinned_gpu": None,
            "reason": f"no_visible_{platform_mode}_gpu",
            "plan_summary": [],
            "plan": [],
        }

    N = int(L_t) + int(L_b)
    args_ns = SimpleNamespace(
        auto_multi_gpu=True,
        gpu_ids=target_gpu,
        design_workers=int(k),
        workers_per_gpu=int(k),
        max_workers_per_gpu=max(8, int(k)),
        worker_launch_stagger=0.0,
        gpu_memory_cap=float(memory_cap),
    )
    cfg = _dw.resolve_multi_gpu_config(args_ns, {})
    try:
        plan, _ = _dw.plan_design_workers(
            cfg,
            residue_count=N,
            min_residue_count=N,
            trajectory_budget=None,
            backend=backend,
            fast_kernels_enabled=True,
            trajectory_cache=True,
            cache_slots=1,
            return_unbounded_count=True,
        )
    except ValueError as exc:
        return False, [], {
            "requested_k": int(k),
            "granted_k": 0,
            "pinned_gpu": target_gpu,
            "reason": str(exc),
            "plan_summary": [],
            "plan": [],
        }
    granted_k = len(plan)
    same_gpu = all(str(w.get("gpu")) == target_gpu for w in plan)
    want_metal = (platform_mode == "metal")
    same_platform = all(
        (w.get("platform") == "metal" or _dw._is_metal_gpu_id(str(w.get("gpu", "")))) == want_metal
        for w in plan
    )
    meta = {
        "requested_k": int(k),
        "granted_k": granted_k,
        "pinned_gpu": target_gpu,
        "same_gpu": same_gpu,
        "same_platform": same_platform,
        "plan_summary": _dw.format_plan_summary(plan),
        "plan": plan,
    }
    if granted_k < int(k) or not same_gpu or not same_platform:
        return False, [], meta

    cores = _dw.available_cpu_cores()
    threads = str(min(_dw.MAX_THREADS_PER_WORKER, max(1, cores // int(k)))) if (cores and int(k) >= 2) else None
    envs: list[dict[str, str]] = []
    for w in plan[: int(k)]:
        env = dict(os.environ)
        env["BINDCRAFT_TELEMETRY"] = "0"  # Harness manages device sampler directly.
        if strict_backend:
            env["BINDCRAFT_STRICT_BACKEND"] = "1"
        if threads:
            for tv in _dw._THREAD_CAP_ENV_VARS:
                env[tv] = threads
        is_metal = w.get("platform") == "metal" or _dw._is_metal_gpu_id(str(w.get("gpu", "")))
        if is_metal:
            env["JAX_PLATFORMS"] = "metal"
            if w.get("metal_sys_mb"):
                env["METALJAX_MEM_SYS_MB"] = str(int(w["metal_sys_mb"]))
            if w.get("metal_budget_mb"):
                env["METALJAX_MEM_BUDGET_MB"] = str(int(w["metal_budget_mb"]))
        else:
            env["CUDA_VISIBLE_DEVICES"] = str(w["gpu"])
            env["OPENMM_PLATFORM_ORDER"] = "CUDA"
            frac = float(w.get("memory_fraction") or 0.0)
            if frac > 0:
                _dw.set_xla_mem_fraction_env(env, frac)
            had_user_grad_cap = _dw._env_has_nonempty(os.environ, "FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN")
            has_user_val_cap = (
                _dw._env_has_nonempty(os.environ, "BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN")
                or _dw._env_has_nonempty(os.environ, "FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN")
            )
            if override_unchunked_cap is not None:
                env["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"] = str(int(override_unchunked_cap))
                if not has_user_val_cap:
                    env.pop("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
                    env.pop("FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            elif not had_user_grad_cap:
                if w.get("unchunked_max_len"):
                    env["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"] = str(int(w["unchunked_max_len"]))
                else:
                    env.pop("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN", None)
                if not has_user_val_cap:
                    if w.get("val_unchunked_max_len"):
                        env["BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"] = str(int(w["val_unchunked_max_len"]))
                    else:
                        env.pop("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
        envs.append(env)
    return True, envs, meta


def _run_barrier_cell(
    *,
    cell_id: str,
    worker_mode: str,
    out_dir: Path,
    k: int,
    envs: list[dict[str, str]],
    base_spec: dict[str, Any],
    platform_mode: str,
    gpu_uuids: list[str] | None,
    warmup_timeout_s: float = 3600.0,
    run_timeout_s: float = 3600.0,
) -> dict[str, Any]:
    coord_dir = out_dir / "work" / cell_id
    if coord_dir.exists():
        shutil.rmtree(coord_dir)
    coord_dir.mkdir(parents=True, exist_ok=True)

    procs: list[tuple[int, subprocess.Popen, Any]] = []
    go_flag = coord_dir / "go.flag"
    stop_flag = coord_dir / "stop.flag"
    abort_flag = coord_dir / "abort.flag"
    sampler = None
    is_main = threading.current_thread() is threading.main_thread()
    prev_sigterm = signal.getsignal(signal.SIGTERM) if is_main else None
    if is_main:
        def _coord_sigterm(signum, _frame):
            raise SystemExit(128 + int(signum))
        signal.signal(signal.SIGTERM, _coord_sigterm)
    try:
        coord_pid = os.getpid()
        for wid in range(k):
            wspec = dict(base_spec, worker_id=wid, k=k, coord_pid=coord_pid, coord_dir=str(coord_dir))
            wspec_path = coord_dir / f"spec_{wid:02d}.json"
            _atomic_write_json(wspec_path, wspec)
            log_fh = (coord_dir / f"worker_{wid:02d}.log").open("w", encoding="utf-8")
            proc = subprocess.Popen(
                [sys.executable, str(Path(__file__).resolve()), worker_mode, str(wspec_path)],
                env=envs[wid],
                stdout=log_fh,
                stderr=subprocess.STDOUT,
                text=True,
                start_new_session=True,
            )
            procs.append((wid, proc, log_fh))

        # Wait until all k workers atomically publish ready_{wid}.json (monitoring ALL workers' liveness).
        warmup_deadline = time.monotonic() + warmup_timeout_s
        ready_info: dict[int, dict] = {}
        while len(ready_info) < k:
            if time.monotonic() > warmup_deadline:
                _atomic_write_text(abort_flag, "timeout_warmup\n")
                raise TimeoutError(f"Cell {cell_id}: warmup barrier timed out after {warmup_timeout_s}s")
            for wid, proc, _ in procs:
                rf = coord_dir / f"ready_{wid:02d}.json"
                if wid not in ready_info and rf.is_file():
                    data = json.loads(rf.read_text(encoding="utf-8"))
                    if data.get("status") != "ready":
                        _atomic_write_text(abort_flag, "worker_error\n")
                        raise RuntimeError(f"Cell {cell_id} worker {wid} failed warmup: {data}")
                    ready_info[wid] = data
                if proc.poll() is not None:
                    _atomic_write_text(abort_flag, "worker_died_warmup\n")
                    raise RuntimeError(f"Cell {cell_id} worker {wid} exited during warmup rc={proc.returncode}")
            time.sleep(0.1)

        # Start hardware telemetry sampler strictly over the steady-state timed window!
        sampler = _tel.DeviceTelemetrySampler(
            str(coord_dir),
            invocation_id=cell_id,
            platform_mode=platform_mode,
            gpu_uuids=gpu_uuids,
            interval_seconds=2.0 if platform_mode == "metal" else 1.0,
            enabled=True,
        )
        sampler.start()
        t_go_ns = time.monotonic_ns()
        _atomic_write_text(go_flag, f"{t_go_ns}\n")

        # Reset timed-run deadline at GO! Monitor ALL workers (even already-done drainers for errors).
        run_deadline = time.monotonic() + run_timeout_s
        done_info: dict[int, dict] = {}
        while len(done_info) < k:
            if time.monotonic() > run_deadline:
                _atomic_write_text(abort_flag, "timeout_run\n")
                raise TimeoutError(f"Cell {cell_id}: timed window exceeded {run_timeout_s}s")
            for wid, proc, _ in procs:
                df = coord_dir / f"done_{wid:02d}.json"
                if wid not in done_info and df.is_file():
                    done_info[wid] = json.loads(df.read_text(encoding="utf-8"))
                rc = proc.poll()
                if rc is not None:
                    # Re-check atomic done marker after exit so a fast k=1 worker exiting 0
                    # between the initial is_file() and poll() is never mistaken for a crash.
                    if wid not in done_info and df.is_file():
                        done_info[wid] = json.loads(df.read_text(encoding="utf-8"))
                    if wid not in done_info:
                        _atomic_write_text(abort_flag, "worker_died_run\n")
                        raise RuntimeError(f"Cell {cell_id} worker {wid} died during timed window rc={rc}")
                    if rc != 0:
                        _atomic_write_text(abort_flag, "worker_failed_drain\n")
                        raise RuntimeError(f"Cell {cell_id} worker {wid} failed during drain rc={rc}")
            time.sleep(0.1)

        last_done_ns = max(int(d["done_mono_ns"]) for d in done_info.values())
        t_stop_ns = time.monotonic_ns()
        _atomic_write_text(stop_flag, f"{t_stop_ns}\n")
        sampler.stop()
        sampler = None

        # Join workers cleanly.
        for wid, proc, _ in procs:
            proc.wait(timeout=300)
            if proc.returncode != 0:
                raise RuntimeError(f"Cell {cell_id} worker {wid} exited rc={proc.returncode}")

        worker_results = [
            json.loads((coord_dir / f"worker_{wid:02d}_result.json").read_text(encoding="utf-8"))
            for wid in range(k)
        ]

        dev_summary: dict[str, Any] = {}
        dev_files = list((coord_dir / "telemetry" / cell_id).glob("device-*.jsonl"))
        if dev_files:
            samples = [
                json.loads(line)
                for line in dev_files[0].read_text(encoding="utf-8").splitlines()
                if line.strip()
            ]
            dev_samples = [s for s in samples if s.get("kind") == "device_sample"]
            dev_summary["n_samples"] = len(dev_samples)
            if platform_mode == "cuda" and dev_samples:
                utils = [s["gpu_util_pct"] for s in dev_samples if s.get("gpu_util_pct") is not None]
                mem_utils = [s["memory_util_pct"] for s in dev_samples if s.get("memory_util_pct") is not None]
                used = [s["device_used_bytes"] for s in dev_samples if s.get("device_used_bytes") is not None]
                pwr = [s["power_w"] for s in dev_samples if s.get("power_w") is not None]
                dev_summary.update({
                    "mean_gpu_util_pct": round(statistics.mean(utils), 2) if utils else None,
                    "mean_mem_util_pct": round(statistics.mean(mem_utils), 2) if mem_utils else None,
                    "peak_vram_gib": round(max(used) / (1024**3), 3) if used else None,
                    "mean_power_w": round(statistics.mean(pwr), 1) if pwr else None,
                })
            elif platform_mode == "metal" and dev_samples:
                claimed = [s["system_claimed_bytes"] for s in dev_samples if s.get("system_claimed_bytes") is not None]
                po = [s["pageouts"] for s in dev_samples if s.get("pageouts") is not None]
                so = [s["swapouts"] for s in dev_samples if s.get("swapouts") is not None]
                dev_summary.update({
                    "peak_claimed_gib": round(max(claimed) / (1024**3), 3) if claimed else None,
                    "pageouts_delta": (max(po) - min(po)) if len(po) >= 2 else 0,
                    "swapouts_delta": (max(so) - min(so)) if len(so) >= 2 else 0,
                })

        barrier_elapsed_s = max(1e-6, (last_done_ns - t_go_ns) / 1e9)
        return {
            "status": "ok",
            "cell_id": cell_id,
            "k": k,
            "go_mono_ns": t_go_ns,
            "last_done_mono_ns": last_done_ns,
            "barrier_window_s": round(barrier_elapsed_s, 4),
            "device_telemetry": dev_summary,
            "workers": worker_results,
        }
    finally:
        if is_main and prev_sigterm is not None:
            try:
                signal.signal(signal.SIGTERM, prev_sigterm)
            except Exception:
                pass
        if sampler is not None:
            try:
                sampler.stop()
            except Exception:
                pass
        for _, proc, log_fh in procs:
            if proc.poll() is None:
                try:
                    _dw._terminate_process_group(proc, grace_seconds=5.0)
                except Exception:
                    pass
            try:
                log_fh.close()
            except Exception:
                pass


def _aggregate_design_cell(raw: dict[str, Any]) -> dict[str, Any]:
    ws = raw["workers"]
    k = int(raw["k"])
    barrier_s = float(raw["barrier_window_s"])
    total_blocks = sum(int(w["n_blocks"]) for w in ws)
    total_updates = sum(int(w["n_updates"]) for w in ws)
    total_greedy = sum(int(w["n_greedy"]) for w in ws)

    # True barrier throughput (total completed blocks / time from GO to last completion).
    barrier_blocks_per_s = total_blocks / barrier_s if barrier_s > 0 else 0.0
    # Per-worker steady-state summed rates (for diagnostic comparison with barrier rate).
    sum_worker_blocks_per_s = sum(w["blocks_per_s"] for w in ws)
    agg_updates_per_s = sum(w["updates_per_s"] for w in ws)
    agg_greedy_per_s = sum(w["greedy_per_s"] for w in ws)
    mean_proj_full_s = statistics.mean(w["projected_full_4stage_design_s"] for w in ws)
    # Skew factor: ratio of true barrier rate to sum of per-worker rates (<= 1.0).
    skew_ratio = (barrier_blocks_per_s / sum_worker_blocks_per_s) if sum_worker_blocks_per_s > 0 else 1.0
    barrier_proj_full_per_hr = (k * 3600.0 / mean_proj_full_s) * min(1.0, skew_ratio) if mean_proj_full_s > 0 else 0.0

    jax_peaks = [
        w["mem_post"]["jax_peak_bytes_in_use"]
        for w in ws
        if (w.get("mem_post") or {}).get("jax_peak_bytes_in_use") is not None
    ]
    metal_peaks = [
        w["mem_post"]["lifetime_peak_footprint_bytes"]
        for w in ws
        if (w.get("mem_post") or {}).get("lifetime_peak_footprint_bytes") is not None
    ]
    return {
        **raw,
        "summary": {
            "actual_L_t": ws[0]["actual_L_t"],
            "actual_L_b": ws[0]["actual_L_b"],
            "actual_N": ws[0]["actual_N"],
            "traced_subbatch_size": ws[0]["traced_subbatch_size"],
            "active_flash_backend": ws[0].get("active_flash_backend"),
            "xla_mem_fraction": ws[0].get("xla_mem_fraction"),
            "metal_budget_mb": ws[0].get("metal_budget_mb"),
            "metal_sys_mb": ws[0].get("metal_sys_mb"),
            "barrier_window_s": round(barrier_s, 4),
            "barrier_blocks_per_s": round(barrier_blocks_per_s, 5),
            "sum_worker_blocks_per_s": round(sum_worker_blocks_per_s, 5),
            "barrier_skew_ratio": round(skew_ratio, 4),
            "agg_updates_per_s": round(agg_updates_per_s, 4),
            "agg_greedy_per_s": round(agg_greedy_per_s, 4),
            "mean_per_worker_full_4stage_design_s": round(mean_proj_full_s, 3),
            "barrier_proj_full_4stage_per_hr": round(barrier_proj_full_per_hr, 3),
            "total_updates": total_updates,
            "total_greedy": total_greedy,
            "max_worker_jax_peak_gib": round(max(jax_peaks) / (1024**3), 3) if jax_peaks else None,
            "max_worker_metal_peak_gib": round(max(metal_peaks) / (1024**3), 3) if metal_peaks else None,
        },
    }


def _try_load_cached_ok(cell_path: Path, expected_fp: str, overwrite: bool) -> dict[str, Any] | None:
    if overwrite or not cell_path.is_file():
        return None
    try:
        cached = json.loads(cell_path.read_text(encoding="utf-8"))
    except Exception:
        return None
    if cached.get("status") == "ok" and cached.get("cell_fingerprint") == expected_fp:
        return cached
    return None


def _run_coordinator(args: argparse.Namespace) -> int:
    out_dir = Path(args.out).resolve()
    cells_dir = out_dir / "cells"
    fixtures_dir = out_dir / "fixtures"
    cells_dir.mkdir(parents=True, exist_ok=True)
    fixtures_dir.mkdir(parents=True, exist_ok=True)

    platform_mode = args.platform
    if platform_mode == "auto":
        platform_mode = "metal" if sys.platform == "darwin" else "cuda"
    memory_cap = args.gpu_memory_cap
    if memory_cap is None:
        memory_cap = _dw.resolve_effective_gpu_memory_cap("auto", platform_name=platform_mode)

    pinned_gpu = _select_pinned_gpu(platform_mode, args.gpu_id)
    if pinned_gpu is None:
        print(f"Error: no visible {platform_mode} GPU matched --gpu-id={args.gpu_id!r}.", file=sys.stderr)
        return 2

    grid = QUICK_GRID if args.profile == "quick" else CORE_GRID
    if args.points:
        wanted = {x.strip() for x in args.points.split(",") if x.strip()}
        grid = [p for p in grid if p["id"] in wanted]
    if args.max_n:
        grid = [p for p in grid if (p["L_t"] + p["L_b"]) <= args.max_n]

    all_cells: list[dict[str, Any]] = []
    any_failure = False
    manifest = {
        "schema_version": BENCH_SCHEMA_VERSION,
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "platform": platform_mode,
        "pinned_gpu": pinned_gpu,
        "profile": args.profile,
        "memory_cap": float(memory_cap),
        "host": platform.platform(),
        "machine": platform.machine(),
        "cpu_count": os.cpu_count(),
    }
    _atomic_write_json(out_dir / "manifest.json", manifest)

    # Part A: Pure AF2 Design Scaling Sweep
    print(
        f"=== Track A Part A: Pure AF2 Design Scaling Sweep "
        f"({platform_mode}, gpu={pinned_gpu}, cap={memory_cap:.2f}, {len(grid)} shapes) ===",
        flush=True,
    )
    for pt in grid:
        L_t, L_b = int(pt["L_t"]), int(pt["L_b"])
        N = L_t + L_b
        pdb_path, pdb_sha = ensure_target_fixture(fixtures_dir, L_t)
        schedule = tuple(pt["schedule"])
        blocks = int(args.blocks_override or pt["blocks"])
        ks = [int(k) for k in pt["ks"] if k <= args.max_k]
        if args.ks:
            ks = [int(x.strip()) for x in args.ks.split(",") if x.strip()]

        for rep in range(args.replicates):
            rep_ks = list(ks) if (rep % 2 == 0) else list(reversed(ks))
            for k in rep_ks:
                cell_id = f"{pt['id']}_k{k}_r{rep}"
                cell_path = cells_dir / f"{cell_id}.json"
                admitted, envs, plan_meta = _plan_worker_envs(
                    platform_mode=platform_mode,
                    k=k,
                    L_t=L_t,
                    L_b=L_b,
                    memory_cap=memory_cap,
                    backend="pyrosetta",  # Pure AF2 design: zero extra tmol/openmm GPU reserve!
                    pinned_gpu=pinned_gpu,
                )
                fp = _cell_fingerprint({
                    "schema": BENCH_SCHEMA_VERSION,
                    "kind": "design",
                    "platform": platform_mode,
                    "pinned_gpu": pinned_gpu,
                    "memory_cap": float(memory_cap),
                    "L_t": L_t,
                    "L_b": L_b,
                    "pdb_sha": pdb_sha,
                    "schedule": list(schedule),
                    "blocks": blocks,
                    "k": k,
                    "rep": rep,
                    "env": _env_fingerprint_fields(envs),
                })
                if not admitted:
                    rec = {
                        "status": "admission_clamped",
                        "cell_fingerprint": fp,
                        "cell_id": cell_id,
                        "point_id": pt["id"],
                        "L_t": L_t,
                        "L_b": L_b,
                        "N": N,
                        "requested_k": k,
                        "granted_k": plan_meta["granted_k"],
                        "reason": plan_meta.get("reason"),
                        "pinned_gpu": pinned_gpu,
                        "plan_summary": plan_meta["plan_summary"],
                    }
                    _atomic_write_json(cell_path, rec)
                    all_cells.append(rec)
                    print(f"[CLAMPED] {cell_id}: requested={k} granted={plan_meta['granted_k']}", flush=True)
                    continue

                cached = _try_load_cached_ok(cell_path, fp, args.overwrite)
                if cached is not None:
                    all_cells.append(cached)
                    print(f"[SKIP CACHED] {cell_id}: status=ok fp={fp[:8]}", flush=True)
                    continue

                gpu_uuids = [pinned_gpu] if platform_mode == "cuda" else None
                base_spec = {
                    "target_pdb": str(pdb_path),
                    "target_pdb_sha256": pdb_sha,
                    "L_t": L_t,
                    "L_b": L_b,
                    "schedule": list(schedule),
                    "blocks": blocks,
                    "seed_base": 42000 + rep * 1000,
                    "advanced_settings": _base_advanced_settings(schedule),
                }
                print(f"[START] {cell_id} (L_t={L_t}, L_b={L_b}, N={N}, k={k}, sched={schedule}, blocks={blocks})", flush=True)
                try:
                    raw = _run_barrier_cell(
                        cell_id=cell_id,
                        worker_mode="--worker-design",
                        out_dir=out_dir,
                        k=k,
                        envs=envs,
                        base_spec=base_spec,
                        platform_mode=platform_mode,
                        gpu_uuids=gpu_uuids,
                    )
                    agg = _aggregate_design_cell(raw)
                    agg.update({
                        "cell_fingerprint": fp,
                        "point_id": pt["id"],
                        "replicate": rep,
                        "pinned_gpu": pinned_gpu,
                        "plan_summary": plan_meta["plan_summary"],
                    })
                    _atomic_write_json(cell_path, agg)
                    all_cells.append(agg)
                    sm = agg["summary"]
                    print(
                        f"[DONE]  {cell_id}: barrier={sm['barrier_blocks_per_s']:.4f}blk/s "
                        f"upd={sm['agg_updates_per_s']:.3f}/s proj={sm['barrier_proj_full_4stage_per_hr']:.1f}/hr "
                        f"subbatch={sm['traced_subbatch_size']} dev={agg['device_telemetry']}",
                        flush=True,
                    )
                except Exception as exc:
                    err_rec = {
                        "status": "error",
                        "cell_fingerprint": fp,
                        "cell_id": cell_id,
                        "point_id": pt["id"],
                        "L_t": L_t,
                        "L_b": L_b,
                        "N": N,
                        "k": k,
                        "error": str(exc),
                    }
                    _atomic_write_json(cell_path, err_rec)
                    all_cells.append(err_rec)
                    any_failure = True
                    print(f"[ERROR] {cell_id}: {exc}", flush=True)

    # Matched single-residue CUDA unchunking cliff probes
    cliff_cells: list[dict[str, Any]] = []
    if args.include_cliffs and platform_mode == "cuda":
        print("=== Track A Cliff Probes (CUDA single-residue subbatch_size=4 transitions) ===", flush=True)
        for cp in CLIFF_PROBES:
            L_t, L_b = int(cp["L_t"]), int(cp["L_b"])
            N = L_t + L_b
            if args.max_n and N > args.max_n:
                continue
            cell_id = cp["id"]
            cell_path = cells_dir / f"{cell_id}.json"
            pdb_path, pdb_sha = ensure_target_fixture(fixtures_dir, L_t)
            admitted, envs, plan_meta = _plan_worker_envs(
                platform_mode="cuda",
                k=1,
                L_t=L_t,
                L_b=L_b,
                memory_cap=memory_cap,
                backend="pyrosetta",
                override_unchunked_cap=int(cp["cap_env"]),
                pinned_gpu=pinned_gpu,
            )
            fp = _cell_fingerprint({
                "schema": BENCH_SCHEMA_VERSION,
                "kind": "cliff",
                "platform": "cuda",
                "pinned_gpu": pinned_gpu,
                "memory_cap": float(memory_cap),
                "L_t": L_t,
                "L_b": L_b,
                "pdb_sha": pdb_sha,
                "cap_env": int(cp["cap_env"]),
                "schedule": list(cp["schedule"]),
                "blocks": int(cp["blocks"]),
                "env": _env_fingerprint_fields(envs),
            })
            if not admitted:
                rec = {
                    "status": "admission_clamped",
                    "cell_fingerprint": fp,
                    "cell_id": cell_id,
                    "point_id": cell_id,
                    "cliff_pair": cp["pair"],
                    "cliff_cap_env": int(cp["cap_env"]),
                    "L_t": L_t,
                    "L_b": L_b,
                    "N": N,
                    "reason": plan_meta.get("reason"),
                    "plan_summary": plan_meta["plan_summary"],
                }
                _atomic_write_json(cell_path, rec)
                cliff_cells.append(rec)
                all_cells.append(rec)
                print(f"[CLAMPED] {cell_id}", flush=True)
                continue

            cached = _try_load_cached_ok(cell_path, fp, args.overwrite)
            if cached is not None:
                cliff_cells.append(cached)
                all_cells.append(cached)
                print(f"[SKIP CACHED] {cell_id}: status=ok", flush=True)
                continue

            base_spec = {
                "target_pdb": str(pdb_path),
                "target_pdb_sha256": pdb_sha,
                "L_t": L_t,
                "L_b": L_b,
                "schedule": list(cp["schedule"]),
                "blocks": int(cp["blocks"]),
                "seed_base": 99000,
                "advanced_settings": _base_advanced_settings(tuple(cp["schedule"])),
            }
            print(f"[START] {cell_id} (N={N}, cap_env={cp['cap_env']}, expect_subbatch={cp['expected_subbatch']})", flush=True)
            try:
                raw = _run_barrier_cell(
                    cell_id=cell_id,
                    worker_mode="--worker-design",
                    out_dir=out_dir,
                    k=1,
                    envs=envs,
                    base_spec=base_spec,
                    platform_mode="cuda",
                    gpu_uuids=[pinned_gpu],
                )
                agg = _aggregate_design_cell(raw)
                sm = agg["summary"]
                checks = []
                if sm["actual_N"] != N:
                    checks.append(f"actual_N={sm['actual_N']}!=expected_{N}")
                if sm["traced_subbatch_size"] != cp["expected_subbatch"]:
                    checks.append(f"subbatch={sm['traced_subbatch_size']}!=expected_{cp['expected_subbatch']}")
                if sm.get("active_flash_backend") != "cueq_tri_attn":
                    checks.append(f"flash_backend={sm.get('active_flash_backend')}!=cueq_tri_attn")

                agg.update({
                    "status": "ok" if not checks else "validation_failed",
                    "validation_errors": checks,
                    "cell_fingerprint": fp,
                    "point_id": cell_id,
                    "cliff_pair": cp["pair"],
                    "cliff_cap_env": int(cp["cap_env"]),
                    "expected_subbatch": cp["expected_subbatch"],
                    "pinned_gpu": pinned_gpu,
                    "plan_summary": plan_meta["plan_summary"],
                })
                if checks:
                    any_failure = True
                _atomic_write_json(cell_path, agg)
                cliff_cells.append(agg)
                all_cells.append(agg)
                print(
                    f"[DONE]  {cell_id}: status={agg['status']} upd={sm['agg_updates_per_s']:.3f}/s "
                    f"subbatch={sm['traced_subbatch_size']} flash={sm.get('active_flash_backend')} "
                    f"xla_frac={sm.get('xla_mem_fraction')}",
                    flush=True,
                )
            except Exception as exc:
                err_rec = {
                    "status": "error",
                    "cell_fingerprint": fp,
                    "cell_id": cell_id,
                    "point_id": cell_id,
                    "cliff_pair": cp["pair"],
                    "cliff_cap_env": int(cp["cap_env"]),
                    "L_t": L_t,
                    "L_b": L_b,
                    "N": N,
                    "error": str(exc),
                }
                _atomic_write_json(cell_path, err_rec)
                cliff_cells.append(err_rec)
                all_cells.append(err_rec)
                any_failure = True
                print(f"[ERROR] {cell_id}: {exc}", flush=True)

        # Pair-level post-check across BOTH cached and newly executed cliff cells!
        pairs_by_name: dict[str, list[dict[str, Any]]] = {}
        for cc in cliff_cells:
            if cc.get("status") == "ok" and cc.get("cliff_pair"):
                pairs_by_name.setdefault(str(cc["cliff_pair"]), []).append(cc)
        for pair_name, members in pairs_by_name.items():
            fracs = {str((m.get("summary") or {}).get("xla_mem_fraction")) for m in members}
            if len(fracs) > 1:
                any_failure = True
                msg = f"allocator_limit_mismatch_in_pair:{pair_name}={sorted(fracs)}"
                for m in members:
                    m["status"] = "validation_failed"
                    errs = list(m.get("validation_errors") or [])
                    if msg not in errs:
                        errs.append(msg)
                    m["validation_errors"] = errs
                    _atomic_write_json(cells_dir / f"{m['cell_id']}.json", m)
                print(f"[CLIFF PAIR MISMATCH] {msg}", flush=True)

    # Part B: Deterministic Frozen Bridge Anchor (real 3-recycle validation + relax/score)
    bridge_results: list[dict[str, Any]] = []
    if args.run_bridge:
        backends = [b.strip() for b in args.bridge_backends.split(",") if b.strip()]
        print(f"=== Track A Part B: Deterministic 3-Recycle Bridge ({backends}) ===", flush=True)
        for anchor in BRIDGE_ANCHORS:
            anchor_id = anchor["anchor_id"]
            L_t, L_b = int(anchor["L_t"]), int(anchor["L_b"])
            fixed_seqs = list(anchor["fixed_seqs"])
            traj_pdb = _find_archived_bridge_trajectory(anchor)
            if traj_pdb is None:
                any_failure = True
                miss_rec = {
                    "status": "missing_archive",
                    "anchor_id": anchor_id,
                    "L_t": L_t,
                    "L_b": L_b,
                    "searched": anchor.get("traj_candidates", []),
                }
                bridge_results.append(miss_rec)
                print(f"[ERROR BRIDGE] {anchor_id}: matching archived trajectory PDB not found", flush=True)
                continue
            traj_sha = _sha256_file(traj_pdb)
            target_pdb, target_sha = _ensure_bridge_target_fixture(fixtures_dir, anchor_id, traj_pdb, L_t)
            for backend in backends:
                for k in (1, 2):
                    cell_id = f"bridge_{anchor_id}_{backend}_k{k}"
                    cell_path = cells_dir / f"{cell_id}.json"
                    admitted, envs, plan_meta = _plan_worker_envs(
                        platform_mode=platform_mode,
                        k=k,
                        L_t=L_t,
                        L_b=L_b,
                        memory_cap=memory_cap,
                        backend=backend,
                        pinned_gpu=pinned_gpu,
                        strict_backend=True,
                    )
                    fp = _cell_fingerprint({
                        "schema": BENCH_SCHEMA_VERSION,
                        "kind": "bridge",
                        "platform": platform_mode,
                        "pinned_gpu": pinned_gpu,
                        "memory_cap": float(memory_cap),
                        "anchor_id": anchor_id,
                        "backend": backend,
                        "k": k,
                        "target_sha": target_sha,
                        "traj_sha": traj_sha,
                        "fixed_seqs": fixed_seqs,
                        "replays": int(args.bridge_replays),
                        "env": _env_fingerprint_fields(envs),
                    })
                    if not admitted:
                        rec = {
                            "status": "admission_clamped",
                            "cell_fingerprint": fp,
                            "cell_id": cell_id,
                            "anchor_id": anchor_id,
                            "backend": backend,
                            "requested_k": k,
                            "granted_k": plan_meta["granted_k"],
                            "reason": plan_meta.get("reason"),
                            "plan_summary": plan_meta["plan_summary"],
                        }
                        _atomic_write_json(cell_path, rec)
                        bridge_results.append(rec)
                        continue
                    cached = _try_load_cached_ok(cell_path, fp, args.overwrite)
                    if cached is not None:
                        bridge_results.append(cached)
                        print(f"[SKIP CACHED] {cell_id}: status=ok", flush=True)
                        continue
                    gpu_uuids = [pinned_gpu] if platform_mode == "cuda" else None
                    base_spec = {
                        "backend": backend,
                        "target_pdb": str(target_pdb),
                        "traj_pdb": str(traj_pdb),
                        "L_t": L_t,
                        "L_b": L_b,
                        "fixed_seqs": fixed_seqs,
                        "replays": int(args.bridge_replays),
                        "advanced_settings": _base_advanced_settings((75, 45, 5, 15)),
                    }
                    print(f"[START] {cell_id} (traj={traj_pdb.name})", flush=True)
                    try:
                        raw = _run_barrier_cell(
                            cell_id=cell_id,
                            worker_mode="--worker-bridge",
                            out_dir=out_dir,
                            k=k,
                            envs=envs,
                            base_spec=base_spec,
                            platform_mode=platform_mode,
                            gpu_uuids=gpu_uuids,
                        )
                        raw.update({
                            "cell_fingerprint": fp,
                            "anchor_id": anchor_id,
                            "backend": backend,
                            "pinned_gpu": pinned_gpu,
                            "traj_pdb": str(traj_pdb),
                            "plan_summary": plan_meta["plan_summary"],
                        })
                        _atomic_write_json(cell_path, raw)
                        bridge_results.append(raw)
                        mean_r = statistics.mean(w["mean_replay_s"] for w in raw["workers"])
                        print(f"[DONE]  {cell_id}: mean_replay={mean_r:.1f}s barrier={raw['barrier_window_s']:.1f}s dev={raw['device_telemetry']}", flush=True)
                    except Exception as exc:
                        err = {
                            "status": "error",
                            "cell_fingerprint": fp,
                            "cell_id": cell_id,
                            "anchor_id": anchor_id,
                            "backend": backend,
                            "k": k,
                            "error": str(exc),
                        }
                        _atomic_write_json(cell_path, err)
                        bridge_results.append(err)
                        any_failure = True
                        print(f"[ERROR] {cell_id}: {exc}", flush=True)

    summary = {
        "manifest": manifest,
        "any_failure": any_failure,
        "design_cells": all_cells,
        "cliff_cells": cliff_cells,
        "bridge_cells": bridge_results,
    }
    _atomic_write_json(out_dir / "scaling_summary.json", summary)
    print(
        f"Wrote {out_dir / 'scaling_summary.json'} "
        f"({len(all_cells)} design/cliff cells, {len(bridge_results)} bridge cells, any_failure={any_failure})",
        flush=True,
    )
    return 1 if any_failure else 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Path-independent AF2 design scaling & bridge benchmark.")
    parser.add_argument("--worker-design", dest="worker_spec", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--worker-bridge", dest="bridge_spec", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--out", default=str(ROOT / "runs" / "scaling-bench"), help="Output directory")
    parser.add_argument("--profile", choices=("core", "quick"), default="core")
    parser.add_argument("--platform", choices=("auto", "cuda", "metal"), default="auto")
    parser.add_argument("--gpu-id", default=None, help="Specific GPU index or UUID to pin (default: first matching platform)")
    parser.add_argument("--gpu-memory-cap", type=float, default=None)
    parser.add_argument("--points", default="", help="Comma-separated point IDs to run")
    parser.add_argument("--ks", default="", help="Override comma-separated k list (e.g. 1,2)")
    parser.add_argument("--max-k", type=int, default=4)
    parser.add_argument("--max-n", type=int, default=None)
    parser.add_argument("--blocks-override", type=int, default=None)
    parser.add_argument("--replicates", type=int, default=1)
    parser.add_argument("--include-cliffs", action="store_true")
    parser.add_argument("--run-bridge", action="store_true")
    parser.add_argument("--bridge-backends", default="tmol,pyrosetta")
    parser.add_argument("--bridge-replays", type=int, default=2)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    if args.worker_spec:
        return _run_design_worker(args)
    if args.bridge_spec:
        args.worker_spec = args.bridge_spec
        return _run_bridge_worker(args)
    return _run_coordinator(args)


if __name__ == "__main__":
    raise SystemExit(main())
