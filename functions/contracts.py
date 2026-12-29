# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Typed repository contracts, backend capabilities, and schema validators.

Pure Python standard library only (no JAX, PyTorch, OpenMM, pandas, numpy, or
PyRosetta imports) so coordinator code, CLI tools, and repo lints can load this
module via ``bindcraft_stdlib.load_contracts()`` without triggering
``functions/__init__.py`` or GPU runtime initialization.
"""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
import math
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import time
from typing import Any, Literal, Protocol, TypedDict

BackendName = Literal["pyrosetta", "openmm", "tmol"]
VALID_SCORING_BACKENDS: tuple[BackendName, ...] = ("pyrosetta", "openmm", "tmol")

RankMetric = Literal["i_pTM", "ipSAE", "mol1"]
VALID_RANK_METRICS: tuple[RankMetric, ...] = ("i_pTM", "ipSAE", "mol1")

MOL1_DIRNAME: str = "Mol1"
MOL1_SCORES_FILENAME: str = "mol1_scores.csv"


def file_stat_key(path: str | os.PathLike) -> tuple[str, int, int, int, int, int]:
    """Return a fast process-local file identity ``(realpath, dev, ino, size, mtime_ns, ctime_ns)``."""
    real = os.path.realpath(os.fspath(path))
    st = os.stat(real)
    return (
        real,
        int(st.st_dev),
        int(st.st_ino),
        int(st.st_size),
        int(st.st_mtime_ns),
        int(st.st_ctime_ns),
    )

MOL1_SCORE_COLUMNS: tuple[str, ...] = (
    "Mol1_Status",
    "Mol1_Pose_Pass",
    "Mol1_Interface_ipTM",
    "Mol1_Best_Interface_ipTM",
    "Mol1_iB_RMSD",
    "Mol1_Epitope_RMSD",
    "Mol1_Fnat",
    "Mol1_Contact_Precision",
    "Mol1_Ref_Contacts",
    "Mol1_Binder_RMSD",
    "Mol1_Binder_Chain_ipTM",
    "Mol1_Chain_Pair_ipTM",
    "Mol1_ipTM",
    "Mol1_pTM",
    "Mol1_Interface_PAE_min",
    "Mol1_Binder_pLDDT",
    "Mol1_has_clash",
    "Mol1_Ranking_Score",
)

_RANK_BY_COLUMN_MAP: dict[str, str] = {
    "i_pTM": "Average_i_pTM",
    "Average_i_pTM": "Average_i_pTM",
    "ipSAE": "Average_ipSAE",
    "Average_ipSAE": "Average_ipSAE",
    "mol1": "Mol1_Interface_ipTM",
    "Mol1_Interface_ipTM": "Mol1_Interface_ipTM",
}


def resolve_rank_by_column(rank_by: str) -> str:
    """Resolve a CLI ``--rank-by`` metric or canonical column name to its CSV column."""
    if not isinstance(rank_by, str):
        raise ValueError(
            f"Unknown rank_by metric {rank_by!r}; expected one of {VALID_RANK_METRICS} "
            "or canonical column names ('Average_i_pTM', 'Average_ipSAE', 'Mol1_Interface_ipTM')."
        )
    col = _RANK_BY_COLUMN_MAP.get(rank_by.strip())
    if col is None:
        raise ValueError(
            f"Unknown rank_by metric {rank_by!r}; expected one of {VALID_RANK_METRICS} "
            "or canonical column names ('Average_i_pTM', 'Average_ipSAE', 'Mol1_Interface_ipTM')."
        )
    return col


def is_mol1_rank_by(rank_by: str | None) -> bool:
    """Return True iff ``rank_by`` selects Mol-1 4-tier ranking."""
    return isinstance(rank_by, str) and rank_by.strip() in ("mol1", "Mol1_Interface_ipTM")


def parse_finite_float(val: object) -> float | None:
    """Parse ``val`` as a finite float, returning ``None`` for blank, bool, or non-finite values."""
    if val is None or isinstance(val, bool):
        return None
    if isinstance(val, str):
        raw = val.strip()
        if not raw:
            return None
        try:
            num = float(raw)
        except (ValueError, OverflowError):
            return None
        return num if math.isfinite(num) else None
    try:
        num = float(val)
    except (TypeError, ValueError, OverflowError):
        return None
    return num if math.isfinite(num) else None


def mol1_rank_sort_key(row: Mapping[str, object]) -> tuple[int, int, float, float, float, str]:
    """Canonical strict 4-tier sort key for Mol-1 ranked designs.

    - Tier 0 (qualified): ``Mol1_Status == "ok"`` with finite ``Mol1_Interface_ipTM``.
    - Tier 1 (unverified pose): ``Mol1_Status == "unverified_pose"`` with finite
      ``Mol1_Interface_ipTM`` (clash-free, but sparse/degenerate interface or
      unresolved large-homomer symmetry).
    - Tier 2 (disqualified): ``pose_mismatch`` (sub-tier 0) strictly before ``clash`` (sub-tier 1).
    - Tier 3 (failed / unscored): ranked by ``Average_i_pTM`` descending, then ``Design``.
    """
    raw_status = row.get("Mol1_Status")
    status = "" if raw_status is None else str(raw_status).strip()
    iface = parse_finite_float(row.get("Mol1_Interface_ipTM"))
    best_iface = parse_finite_float(row.get("Mol1_Best_Interface_ipTM"))
    af2_iptm = parse_finite_float(row.get("Average_i_pTM"))
    if af2_iptm is None:
        af2_iptm = parse_finite_float(row.get("AF2_Average_i_pTM"))
    raw_design = row.get("Design")
    if raw_design is None or str(raw_design).strip() == "":
        raw_design = row.get("\ufeffDesign")
    design = "" if raw_design is None else str(raw_design).strip()

    if status == "ok" and iface is not None:
        return (
            0,
            0,
            -iface,
            -(best_iface if best_iface is not None else float("-inf")),
            -(af2_iptm if af2_iptm is not None else float("-inf")),
            design,
        )
    if status == "unverified_pose" and iface is not None:
        return (
            1,
            0,
            -iface,
            -(best_iface if best_iface is not None else float("-inf")),
            -(af2_iptm if af2_iptm is not None else float("-inf")),
            design,
        )
    if status in ("pose_mismatch", "clash"):
        return (
            2,
            0 if status == "pose_mismatch" else 1,
            -(iface if iface is not None else float("-inf")),
            -(best_iface if best_iface is not None else float("-inf")),
            -(af2_iptm if af2_iptm is not None else float("-inf")),
            design,
        )
    return (
        3,
        0,
        -(af2_iptm if af2_iptm is not None else float("-inf")),
        0.0,
        0.0,
        design,
    )

CampaignStatus = Literal["running", "finalizing", "completed", "failed"]
VALID_CAMPAIGN_STATUSES: frozenset[str] = frozenset({
    "running",
    "finalizing",
    "completed",
    "failed",
})

ExhaustionStopReason = Literal[
    "max_trajectories_reached",
    "max_attempts_reached",
    "low_acceptance_rate",
]
ValidWorkerStopReason = Literal[
    "goal_reached",
    "pool_ready",
    "max_trajectories_reached",
    "max_attempts_reached",
    "low_acceptance_rate",
]
StopReason = Literal[
    "goal_reached",
    "max_trajectories_reached",
    "max_attempts_reached",
    "low_acceptance_rate",
    "manual_finalization",
    "worker_failed",
    "mol1_pool_failed",
    "interrupted",
    "unexpected_exit",
    "inventory_invalid",
    "error",
]

EXHAUSTION_STOP_REASONS: frozenset[str] = frozenset({
    "max_trajectories_reached",
    "max_attempts_reached",
    "low_acceptance_rate",
})
VALID_WORKER_STOP_REASONS: frozenset[str] = frozenset({
    "goal_reached",
    "pool_ready",
    "max_trajectories_reached",
    "max_attempts_reached",
    "low_acceptance_rate",
})
FAILURE_STOP_REASONS: frozenset[str] = frozenset({
    "worker_failed",
    "mol1_pool_failed",
    "interrupted",
    "unexpected_exit",
    "inventory_invalid",
    "error",
})
ALL_STOP_REASONS: frozenset[str] = (
    VALID_WORKER_STOP_REASONS | FAILURE_STOP_REASONS | frozenset({"manual_finalization"})
)

TRAJECTORY_FOLDERS: tuple[str, ...] = (
    "Trajectory",
    "Trajectory/Relaxed",
    "Trajectory/LowConfidence",
    "Trajectory/Clashing",
)

CORE_LABELS: tuple[str, ...] = (
    "pLDDT",
    "pTM",
    "i_pTM",
    "pAE",
    "i_pAE",
    "ipSAE",
    "i_pLDDT",
    "ss_pLDDT",
    "Unrelaxed_Clashes",
    "Relaxed_Clashes",
    "Binder_Energy_Score",
    "Surface_Hydrophobicity",
    "ShapeComplementarity",
    "PackStat",
    "dG",
    "dSASA",
    "dG/dSASA",
    "Interface_SASA_%",
    "Interface_Hydrophobicity",
    "n_InterfaceResidues",
    "n_InterfaceHbonds",
    "InterfaceHbondsPercentage",
    "n_InterfaceUnsatHbonds",
    "InterfaceUnsatHbondsPercentage",
    "Interface_Helix%",
    "Interface_BetaSheet%",
    "Interface_Loop%",
    "Binder_Helix%",
    "Binder_BetaSheet%",
    "Binder_Loop%",
    "InterfaceAAs",
    "Hotspot_RMSD",
    "Target_RMSD",
    "Binder_pLDDT",
    "Binder_pTM",
    "Binder_pAE",
    "Binder_RMSD",
)

INTERFACE_SCORE_KEY_TO_CSV_BASE: dict[str, str] = {
    "binder_score": "Binder_Energy_Score",
    "surface_hydrophobicity": "Surface_Hydrophobicity",
    "interface_sc": "ShapeComplementarity",
    "interface_packstat": "PackStat",
    "interface_dG": "dG",
    "interface_dSASA": "dSASA",
    "interface_dG_SASA_ratio": "dG/dSASA",
    "interface_fraction": "Interface_SASA_%",
    "interface_hydrophobicity": "Interface_Hydrophobicity",
    "interface_nres": "n_InterfaceResidues",
    "interface_interface_hbonds": "n_InterfaceHbonds",
    "interface_hbond_percentage": "InterfaceHbondsPercentage",
    "interface_delta_unsat_hbonds": "n_InterfaceUnsatHbonds",
    "interface_delta_unsat_hbonds_percentage": "InterfaceUnsatHbondsPercentage",
}

STANDARD_AMINO_ACIDS: frozenset[str] = frozenset("ACDEFGHIKLMNPQRSTVWY")
HYDROPHOBIC_AA_SET: frozenset[str] = frozenset("ACFGILMPVWY")
INTERFACE_CONTACT_DISTANCE_A: float = 4.0

# Legacy OpenMM placeholder values still evaluated against active filters by check_filters().
OPENMM_PLACEHOLDER_SCORE_KEYS: dict[str, float | int] = {
    "binder_score": -1.0,
    "interface_dG": -10.0,
    "interface_dG_SASA_ratio": 0.0,
    "interface_interface_hbonds": 5,
    "interface_hbond_percentage": 60.0,
}

OPENMM_PLACEHOLDER_CSV_METRICS: dict[str, float | int] = {
    INTERFACE_SCORE_KEY_TO_CSV_BASE[k]: v
    for k, v in OPENMM_PLACEHOLDER_SCORE_KEYS.items()
}

# Metrics emitted as honest None (skipped by check_filters()) per backend.
BACKEND_MISSING_CSV_METRICS: dict[BackendName, frozenset[str]] = {
    "pyrosetta": frozenset(),
    "tmol": frozenset({"PackStat"}),
    "openmm": frozenset({
        "PackStat",
        "n_InterfaceUnsatHbonds",
        "InterfaceUnsatHbondsPercentage",
    }),
}

BACKEND_PLACEHOLDER_CSV_METRICS: dict[BackendName, dict[str, float | int]] = {
    "pyrosetta": {},
    "tmol": {},
    "openmm": dict(OPENMM_PLACEHOLDER_CSV_METRICS),
}

OPENMM_DEBUG_PDB_SUFFIXES: tuple[str, ...] = (
    ".debug_deconcat.pdb",
    ".debug_pdbfixer.pdb",
    ".debug_post_initial_relax.pdb",
    ".debug_post_faspr.pdb",
)

# Matches noisy OpenCL compiler dep-file errors under standard OS temp directories (no '..' traversal).
OPENCL_DEP_NOISE_RE = re.compile(
    r"^\s*Failed to read file:\s+"
    r"(?:/private)?/(?:tmp|var/tmp|var/folders/(?!\.\.(?:/|$))[^/\s]+/(?!\.\.(?:/|$))[^/\s]+/T|dev/shm)"
    r"(?:/(?!\.\.(?:/|$))[^/\s]+)*/dep-[0-9a-fA-F]+\.d\s*$"
)
_OPENCL_DEP_LINE_RE = re.compile(r"^\s*Failed to read file:\s+(.+?)\s*$")
_OPENCL_DEP_BASENAME_RE = re.compile(r"^dep-[0-9a-fA-F]+\.d$")


def is_opencl_dep_noise_line(
    line: str,
    *,
    extra_tmpdirs: Iterable[str | os.PathLike[str]] = (),
) -> bool:
    """Return True only for unprefixed OpenCL dep-*.d stderr noise strictly inside temp dirs."""
    m = _OPENCL_DEP_LINE_RE.match(line)
    if not m:
        return False
    raw_path = m.group(1)
    p = Path(raw_path)
    if not p.is_absolute() or ".." in p.parts or not _OPENCL_DEP_BASENAME_RE.fullmatch(p.name):
        return False
    if OPENCL_DEP_NOISE_RE.match(line):
        return True
    candidate_roots: list[Path] = []
    for raw_root in (
        tempfile.gettempdir(),
        os.environ.get("TMPDIR"),
        os.environ.get("TEMP"),
        os.environ.get("TMP"),
        *extra_tmpdirs,
    ):
        if raw_root:
            candidate_roots.append(Path(raw_root))
    resolved_p = p.resolve(strict=False)
    for root in candidate_roots:
        resolved_root = root.resolve(strict=False)
        for candidate_path, candidate_root in ((p, root), (resolved_p, resolved_root)):
            try:
                if candidate_path.is_relative_to(candidate_root):
                    return True
            except Exception:
                continue
    return False


DEFAULT_CUDA_GPU_MEMORY_CAP: float = 0.85
DEFAULT_METAL_GPU_MEMORY_CAP: float = 0.75
MAX_METAL_GPU_MEMORY_CAP: float = 0.90

# Empirically calibrated allocator-capped GiB tiers for O(N^2) cueq_tri_attn gradient unchunking.
# Verified on physical 16/24/32/48 GB NVIDIA GPUs (RTX A4000, RTX 4090, RTX 5090, 45 GiB ECC L40S)
# under full-process campaign load (resident TrajectoryDesignRuntime + ValidationModelRuntime complex
# val_scan & monomer + live persistent tmol CUDA worker + Trajectory-2 design grad, 0 OOMs):
#   < 10.5 GiB -> 384  (8-12 GB cards / very tight multi-worker slices)
#   10.5..14.5 -> 448  (16 GB cards, e.g. RTX A4000/4080S; prod 0.85+tmol = 10.64 GiB; N=448 fixes
#                        chunked inversion 8.97->7.19 s [1.25x], 8.85->7.50 GiB isolated; full-process
#                        peak = 9.48 GiB [10.9% BFC / 25.2% phys headroom]; N=512 OOMs full-process)
#   14.5..16.5 -> 512  (tight 24 GB / packed slices; full-process N=512 peak ~11.4 GiB; guards N=640
#                        full-process peak of 15.62 GiB)
#   16.5..22.0 -> 640  (24 GB cards, e.g. RTX 4090/3090; prod 0.85+tmol = 17.31 GiB; N=640 fixes
# Legacy conservative CUDA unchunked tiers (used under multi-worker / NVIDIA MPS packing
# and as the residency-guard baseline below 42 GiB).
LEGACY_CUDA_UNCHUNKED_TIERS_GIB: tuple[tuple[float, int], ...] = (
    (14.5, 512),
    (22.0, 768),
    (42.0, 1024),
    (68.0, 1280),
)

# Empirically calibrated allocator-capped GiB tiers for O(N^2) cueq_tri_attn gradient unchunking.
#   < 10.5 GiB -> 384  (8-12 GB cards)
#   10.5..14.5 -> 448  (16 GB cards, e.g. RTX A4000; prod 0.85+tmol = 10.64 GiB; N=448 fixes chunked
#                        inversion 8.97->7.19 s [1.25x], 8.85->7.50 GiB isolated; full-process peak = 9.48 GiB)
#   14.5..17.0 -> 512  (tight 20-24 GB slices / 16.5-16.9 GiB BFC where N=640 leaves <1 GiB headroom)
#   17.0..22.0 -> 640  (24 GB cards, e.g. RTX 4090; prod 0.85+tmol = 17.31 GiB; N=640 fixes
#                        chunked inversion 7.01->6.23 s [1.13x], 16.23->13.45 GiB isolated; full-process
#                        peak = 15.62 GiB [9.8% BFC / 19.5% phys headroom]; residency-guarded to 1 slot)
#   22.0..34.5 -> 768  (32 GB cards, e.g. RTX 5090; prod 0.85+tmol = 24.02 GiB; full-process N=768
#                        peak = 20.12 GiB; 30 GiB/896 tier held pending dedicated 30 GiB floor qualification)
#   34.5..42.0 -> 960  (48 GB cards, e.g. L40/L40S/RTX 6000 Ada; prod 0.85+tmol ECC L40S = 34.89 GiB;
#                        N=960 fixes chunked inversion 21.60->18.62 s [1.16x], 34.30->27.91 GiB isolated;
#                        full-process peak = 30.54 GiB [12.5% BFC / 17.2% phys headroom]; residency-guarded)
#   42.0..68.0 -> 1024 (64-80 GB cards, e.g. H100/A100 under 0.70-0.85 BFC; measured N=1024 peak = 29.63 GiB)
#   >= 68.0    -> 1280 (96 GB+ cards, e.g. RTX PRO 6000/H200/B200; fixes measured N=1280 chunked inversion:
#                        17.968 -> 15.327 s, 59.61 -> 46.21 GiB unchunked)
CUDA_UNCHUNKED_TIERS_GIB: tuple[tuple[float, int], ...] = (
    (10.5, 448),
    (14.5, 512),
    (17.0, 640),
    (22.0, 768),
    (34.5, 960),
    (42.0, 1024),
    (68.0, 1280),
)

_NVIDIA_MPS_PROBE_CACHE: tuple[float, bool] | None = None
_NVIDIA_MPS_PROBE_TTL_S: float = 5.0


def detect_cuda_workers_per_gpu(environ: Mapping[str, str] | None = None) -> int:
    """Return active/configured workers sharing the current CUDA GPU (default 1)."""
    env = os.environ if environ is None else environ
    for env_key in (
        "BINDCRAFT_GPU_CO_TENANTS",
        "FREEBINDCRAFT_WORKERS_PER_GPU",
        "BINDCRAFT_WORKERS_PER_GPU",
    ):
        raw = str(env.get(env_key, "") or "").strip()
        if not raw or raw.lower() == "auto":
            continue
        try:
            parsed = int(raw)
        except ValueError:
            continue
        if parsed >= 1:
            return parsed
    return 1


def reset_nvidia_mps_probe_cache() -> None:
    """Clear the TTL-cached live NVIDIA MPS probe result (for tests or state changes)."""
    global _NVIDIA_MPS_PROBE_CACHE
    _NVIDIA_MPS_PROBE_CACHE = None


def _probe_live_nvidia_mps_proc_and_pipe() -> bool:
    """Fast zero-subprocess Linux check for active NVIDIA MPS daemon process or control pipe."""
    try:
        if os.path.isdir("/proc"):
            for entry in os.listdir("/proc"):
                if not entry.isdigit():
                    continue
                try:
                    with open(f"/proc/{entry}/comm", "r", encoding="utf-8", errors="ignore") as fh:
                        comm = fh.read().strip().lower()
                    if "nvidia-cuda-mps" in comm:
                        return True
                except OSError:
                    continue
    except OSError:
        pass
    try:
        st = os.stat("/tmp/nvidia-mps/control")
        if stat.S_ISFIFO(st.st_mode) or stat.S_ISSOCK(st.st_mode):
            return True
    except OSError:
        pass
    return False


def is_nvidia_mps_active(
    environ: Mapping[str, str] | None = None,
    *,
    probe_nvidia_smi: bool = True,
) -> bool:
    """Return True when NVIDIA CUDA MPS packing is active (never True for Apple Metal MPS)."""
    global _NVIDIA_MPS_PROBE_CACHE
    if sys.platform == "darwin":
        return False
    env = os.environ if environ is None else environ
    explicit = str(env.get("BINDCRAFT_CUDA_MPS_ACTIVE", "") or "").strip().lower()
    if explicit in ("1", "true", "t", "yes", "y", "on"):
        return True
    if explicit in ("0", "false", "f", "no", "n", "off"):
        return False
    if str(env.get("CUDA_MPS_PIPE_DIRECTORY", "") or "").strip():
        return True
    if str(env.get("CUDA_MPS_LOG_DIRECTORY", "") or "").strip():
        return True
    # Only skip live probing for caller-supplied synthetic env dicts (never for None or os.environ).
    if not probe_nvidia_smi or (environ is not None and environ is not os.environ):
        return False
    now = time.monotonic()
    cached = _NVIDIA_MPS_PROBE_CACHE
    if cached is not None and (now - cached[0]) < _NVIDIA_MPS_PROBE_TTL_S:
        return cached[1]
    detected = _probe_live_nvidia_mps_proc_and_pipe()
    if not detected and shutil.which("nvidia-smi") is not None:
        try:
            out = subprocess.check_output(
                ["nvidia-smi", "--query-compute-apps=process_name", "--format=csv,noheader"],
                text=True,
                timeout=3,
                stderr=subprocess.DEVNULL,
            )
            detected = "nvidia-cuda-mps" in out.lower()
        except Exception:
            detected = False
    _NVIDIA_MPS_PROBE_CACHE = (now, detected)
    return detected


def cuda_expanded_tiers_allowed(
    environ: Mapping[str, str] | None = None,
    *,
    workers_per_gpu: int | None = None,
    mps_active: bool | None = None,
    probe_nvidia_smi: bool = True,
) -> bool:
    """Return True iff single-tenant non-MPS CUDA execution permits expanded unchunked tiers."""
    wpg = detect_cuda_workers_per_gpu(environ) if workers_per_gpu is None else int(workers_per_gpu)
    if wpg > 1:
        return False
    mps = (
        is_nvidia_mps_active(environ, probe_nvidia_smi=probe_nvidia_smi)
        if mps_active is None
        else bool(mps_active)
    )
    return not mps


def legacy_cuda_unchunked_max_len(effective_vram_gib: float) -> int:
    """Return legacy conservative unchunked length cap (384/512/768/1024/1280)."""
    vram = float(effective_vram_gib)
    if math.isnan(vram) or vram <= 0.0:
        return 384
    cap = 384
    for min_gib, max_len in LEGACY_CUDA_UNCHUNKED_TIERS_GIB:
        if vram >= min_gib:
            cap = max_len
    return cap


def recommended_cuda_unchunked_max_len(
    effective_vram_gib: float,
    *,
    allow_expanded: bool = True,
) -> int:
    """Return conservative unchunked length cap for O(N^2) cueq_tri_attn by allocator-capped GiB."""
    vram = float(effective_vram_gib)
    if math.isnan(vram) or vram <= 0.0:
        return 384
    if not allow_expanded:
        return legacy_cuda_unchunked_max_len(vram)
    cap = 384
    for min_gib, max_len in CUDA_UNCHUNKED_TIERS_GIB:
        if vram >= min_gib:
            cap = max_len
    return cap


CUDA_TIGHT_VRAM_PAD_CEILING_GIB: float = 40.0
CUDA_EXPANDED_TIER_SINGLE_SLOT_CEILING_GIB: float = 42.0


def is_expanded_cuda_unchunked_tier(total_len: int, effective_vram_gib: float) -> bool:
    """Return True when ``total_len`` enters an expanded tier above the legacy cap on ``< 42 GiB``."""
    vram = float(effective_vram_gib)
    if math.isnan(vram) or vram <= 0.0 or vram >= CUDA_EXPANDED_TIER_SINGLE_SLOT_CEILING_GIB:
        return False
    n = int(total_len)
    return n > legacy_cuda_unchunked_max_len(vram)


def effective_design_lru_slots(
    base_design_slots: int,
    *,
    effective_vram_gib: float | None = None,
    max_total_len: int | None = None,
    backend: str | None = None,
) -> int:
    """Authoritative effective AF2 design LRU slot resolver shared across live, warmup, and admission.

    Caps design residency to ``1`` slot on CUDA GPUs with ``effective_vram_gib < 42.0 GiB``
    whenever ``max_total_len`` enters an expanded unchunked tier (above the legacy cap).
    """
    slots = max(1, int(base_design_slots))
    if slots <= 1:
        return slots
    if backend is not None and str(backend).strip().lower() not in ("gpu", "cuda"):
        return slots
    if effective_vram_gib is None or max_total_len is None:
        return slots
    try:
        vram = float(effective_vram_gib)
    except (TypeError, ValueError):
        return slots
    if not math.isfinite(vram) or vram <= 0.0 or vram >= CUDA_EXPANDED_TIER_SINGLE_SLOT_CEILING_GIB:
        return slots
    if is_expanded_cuda_unchunked_tier(int(max_total_len), vram):
        return 1
    return slots


# Empirically calibrated allocator-capped GiB tiers for O(N^2) cueq_tri_attn forward/validation-only unchunking.
# Forward peak VRAM is 4-6x lower than gradient remat peak (N=512: 1.62 vs 8.75 GiB, N=768: 2.64 vs 17.49 GiB,
# N=1024: 4.06 vs 29.63 GiB):
#   < 10.0 GiB -> 384
#   10.0..15.0 -> 640  (16 GB RTX A4000 under 0.70-0.85 BFC)
#   15.0..28.0 -> 1024 (24 GB RTX 4090 under 0.70-0.85 BFC)
#   28.0..48.0 -> 1280 (48 GB L40 / L40S / RTX 6000 Ada under 0.70-0.85 BFC)
#   48.0..68.0 -> 1536 (80 GB H100 / A100 under 0.70-0.85 BFC)
#   >= 68.0    -> 2048 (96 GB RTX PRO 6000 / 141 GB H200 / 180 GB B200)
CUDA_VAL_UNCHUNKED_TIERS_GIB: tuple[tuple[float, int], ...] = (
    (10.0, 640),
    (15.0, 1024),
    (28.0, 1280),
    (48.0, 1536),
    (68.0, 2048),
)


def recommended_cuda_val_unchunked_max_len(effective_vram_gib: float) -> int:
    """Return conservative forward/validation-only unchunked length cap for O(N^2) cueq_tri_attn."""
    vram = float(effective_vram_gib)
    if math.isnan(vram) or vram <= 0.0:
        return 384
    cap = 384
    for min_gib, max_len in CUDA_VAL_UNCHUNKED_TIERS_GIB:
        if vram >= min_gib:
            cap = max_len
    return cap


CUDA_FLASH_CHUNK_SIZES: tuple[int, ...] = (32, 64, 128)


def recommended_cuda_flash_chunk_size(total_len: int, effective_vram_gib: float) -> int:
    """Return a flash-compatible subbatch size in ``{32, 64, 128}`` when chunking under cueq_tri_attn.

    When ``total_len`` exceeds the unchunked length cap, stock ColabDesign drops
    straight to ``subbatch_size = 4``, which falls below ``cueq_tri_attn``'s
    batch dispatch threshold and triggers a 2.6-4.7x slowdown. Choosing a
    VRAM-tiered chunk size in ``{32, 64, 128}`` keeps ``cueq_tri_attn`` active
    while bounding per-shard activation workspace after accounting for weights
    (~3.5 GiB) and 48-block remat pair carries (~18 KiB * N^2).
    """
    n = max(1, int(total_len))
    vram = float(effective_vram_gib)
    if math.isnan(vram) or vram <= 0.0:
        return 32
    base_gib = 3.5 + (18432.0 * n * n) / float(1024 ** 3)
    headroom_gib = vram - base_gib
    if headroom_gib >= 12.0 and n <= 1536 and vram >= 22.0:
        return 128
    # Guard tight <17.0 GiB slices at N > 576 (e.g. N=640 at 16.5 GiB) against the
    # measured sb=64 chunked VRAM inversion (16.23 GiB isolated peak) by dropping to 32.
    if n > 576 and vram < 17.0:
        return 32
    if headroom_gib >= 4.5 and n <= 2048 and vram >= 10.0:
        return 64
    return 32


@dataclass(frozen=True)
class MultiGpuControlSpec:
    key: str
    cli_flag: str
    env_var: str
    default: Any


MULTI_GPU_CONTROLS: tuple[MultiGpuControlSpec, ...] = (
    MultiGpuControlSpec("auto_multi_gpu", "--auto-multi-gpu", "BINDCRAFT_AUTO_MULTI_GPU", True),
    MultiGpuControlSpec("gpu_ids", "--gpu-ids", "BINDCRAFT_GPU_IDS", "all"),
    MultiGpuControlSpec("design_workers", "--design-workers", "BINDCRAFT_DESIGN_WORKERS", None),
    MultiGpuControlSpec("workers_per_gpu", "--workers-per-gpu", "BINDCRAFT_WORKERS_PER_GPU", 1),
    MultiGpuControlSpec("max_workers_per_gpu", "--max-workers-per-gpu", "BINDCRAFT_MAX_WORKERS_PER_GPU", 8),
    MultiGpuControlSpec("worker_launch_stagger", "--worker-launch-stagger", "BINDCRAFT_WORKER_LAUNCH_STAGGER", 0.0),
    MultiGpuControlSpec("gpu_memory_cap", "--gpu-memory-cap", "BINDCRAFT_GPU_MEMORY_CAP", "auto"),
)


@dataclass(frozen=True)
class WizardDesignProfile:
    name: str
    min_length: int
    max_length: int | None
    default_lengths: tuple[int, int]
    filter_presets: tuple[str, ...]
    default_filter: str
    advanced_presets: tuple[str, ...]
    default_advanced: str


WIZARD_PEPTIDE_PROFILE = WizardDesignProfile(
    name="peptide",
    min_length=8,
    max_length=30,
    default_lengths=(8, 25),
    filter_presets=("peptide_filters", "peptide_relaxed_filters", "no_filters"),
    default_filter="peptide_filters",
    advanced_presets=(
        "peptide_3stage_multimer",
        "peptide_3stage_multimer_mpnn",
        "peptide_3stage_multimer_flexible",
        "peptide_3stage_multimer_mpnn_flexible",
    ),
    default_advanced="peptide_3stage_multimer",
)

WIZARD_MINIPROTEIN_PROFILE = WizardDesignProfile(
    name="miniprotein",
    min_length=31,
    max_length=None,
    default_lengths=(65, 150),
    filter_presets=("default_filters", "relaxed_filters", "no_filters"),
    default_filter="default_filters",
    advanced_presets=(
        "default_4stage_multimer",
        "default_4stage_multimer_mpnn",
        "default_4stage_multimer_flexible",
        "default_4stage_multimer_hardtarget",
        "default_4stage_multimer_flexible_hardtarget",
        "default_4stage_multimer_mpnn_flexible",
        "default_4stage_multimer_mpnn_hardtarget",
        "default_4stage_multimer_mpnn_flexible_hardtarget",
        "betasheet_4stage_multimer",
        "betasheet_4stage_multimer_mpnn",
        "betasheet_4stage_multimer_flexible",
        "betasheet_4stage_multimer_hardtarget",
        "betasheet_4stage_multimer_flexible_hardtarget",
        "betasheet_4stage_multimer_mpnn_flexible",
        "betasheet_4stage_multimer_mpnn_hardtarget",
        "betasheet_4stage_multimer_mpnn_flexible_hardtarget",
    ),
    default_advanced="default_4stage_multimer",
)


class TargetSettings(TypedDict):
    design_path: str
    binder_name: str
    starting_pdb: str
    chains: str
    target_hotspot_residues: str | None
    lengths: list[int]
    number_of_final_designs: int


class CampaignStateRecord(TypedDict, total=False):
    schema_version: int
    status: CampaignStatus
    stop_reason: StopReason | None
    latched_stop_reason: StopReason | None
    goal_reached: bool
    exhausted: bool
    finalized: bool
    rank_by: str
    target_designs: int
    accepted_designs: int
    reserved_pool_slots: int
    ranked_designs: int
    max_trajectories: int | None
    claimed_trajectories: int
    completed_trajectories: int
    completed_design_names: list[str]
    incomplete_downstream_designs: list[str]
    in_flight: dict[str, Any]
    mol1_pool_order: list[str]
    mol1_pools: dict[str, Any]
    invocation_id: str | None
    invocation_max_attempts: int | None
    invocation_claimed_attempts: int
    invocation_completed_attempts: int
    workers_planned: int
    workers_failed: int
    workers: dict[str, Any]
    updated_at: str
    finished_at: str | None


MODEL_PREFIXES: tuple[str, ...] = ("1_", "2_", "3_", "4_", "5_")
UNPREFIXED_FILTER_KEYS: frozenset[str] = frozenset({
    "MPNN_score",
    "MPNN_seq_recovery",
})
VALID_PREFIXED_FILTER_BASES: frozenset[str] = frozenset(CORE_LABELS)


class FilterSpecProtocol(Protocol):
    json_key: str
    base_key: str
    threshold: float
    higher: bool
    is_interface_aas: bool
    aa: str | None

    def signature(self) -> tuple[float, bool]: ...


@dataclass(frozen=True)
class FilterSpec:
    json_key: str
    base_key: str
    threshold: float
    higher: bool
    is_interface_aas: bool = False
    aa: str | None = None

    def signature(self) -> tuple[float, bool]:
        return (self.threshold, self.higher)


def _is_finite_number(val: Any) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return False
    try:
        return math.isfinite(float(val))
    except OverflowError:
        return False


def key_prefix_and_base(json_key: str) -> tuple[str | None, str | None]:
    """Return ``(prefix, base)`` for ``Average_``, ``1_``..``5_``, or unprefixed filter keys."""
    if json_key in UNPREFIXED_FILTER_KEYS:
        return ("", json_key)
    if json_key.startswith("Average_"):
        return ("Average_", json_key.split("_", 1)[1])
    for prefix in MODEL_PREFIXES:
        if json_key.startswith(prefix):
            return (prefix, json_key.split("_", 1)[1])
    return (None, None)


def extract_active_filters(filters_json: dict[str, Any]) -> list[FilterSpec]:
    """Extract all active (non-null threshold) rules from a BindCraft filter JSON."""
    active: list[FilterSpec] = []
    for key, spec in filters_json.items():
        prefix, base = key_prefix_and_base(key)
        if prefix is None or base is None or not isinstance(spec, dict):
            continue
        if base == "InterfaceAAs":
            for aa, aa_spec in spec.items():
                if not isinstance(aa_spec, dict):
                    continue
                threshold = aa_spec.get("threshold")
                if threshold is None:
                    continue
                active.append(
                    FilterSpec(
                        json_key=key,
                        base_key=f"InterfaceAAs_{aa}",
                        threshold=float(threshold),
                        higher=bool(aa_spec.get("higher", False)),
                        is_interface_aas=True,
                        aa=str(aa),
                    )
                )
        else:
            threshold = spec.get("threshold")
            if threshold is None:
                continue
            active.append(
                FilterSpec(
                    json_key=key,
                    base_key=base,
                    threshold=float(threshold),
                    higher=bool(spec.get("higher", False)),
                )
            )
    return active


def classify_filter_value(val: Any) -> tuple[Literal["missing", "nonfinite", "finite"], float | None]:
    """Classify a candidate metric value matching ``generic_utils.check_filters()``.

    - ``None`` / empty CSV strings -> ``("missing", None)`` (skipped by filters)
    - ``NaN`` / ``+inf`` / ``-inf`` / overflowing numbers -> ``("nonfinite", ...)`` (rejected)
    - Finite numeric values -> ``("finite", float(val))``
    """
    if val is None or isinstance(val, bool):
        return ("missing", None)
    if isinstance(val, str):
        stripped = val.strip()
        if not stripped or stripped.lower() == "none":
            return ("missing", None)
        try:
            num = float(stripped)
        except OverflowError:
            return ("nonfinite", None)
        except ValueError:
            return ("missing", None)
        return ("finite", num) if math.isfinite(num) else ("nonfinite", num)
    if isinstance(val, (int, float)) or hasattr(val, "__float__"):
        try:
            num = float(val)
        except OverflowError:
            return ("nonfinite", None)
        except (TypeError, ValueError):
            return ("missing", None)
        return ("finite", num) if math.isfinite(num) else ("nonfinite", num)
    return ("missing", None)


def filter_value_fails(val: Any, threshold: float, higher: bool) -> bool:
    """Return True iff ``val`` fails an active filter rule (matching ``check_filters()``)."""
    kind, num = classify_filter_value(val)
    if kind == "missing":
        return False
    if kind == "nonfinite":
        return True
    assert num is not None
    return (num < threshold) if higher else (num > threshold)


# Provable mathematical bounds (lower, upper) for AF2 validation metrics used by
# checks_out_of_reach(). ``None`` means unbounded in that direction (never short-circuited).
REACHABLE_METRIC_BOUNDS: dict[str, tuple[float | None, float | None]] = {
    "pLDDT": (0.0, 1.0),
    "pTM": (0.0, 1.0),
    "i_pTM": (0.0, 1.0),
    "pAE": (0.0, None),
    "i_pAE": (0.0, None),
    "ipSAE": (0.0, 1.0),
    "Binder_pLDDT": (0.0, 1.0),
    "Binder_pTM": (0.0, 1.0),
    "Binder_pAE": (0.0, None),
    "Binder_RMSD": (0.0, None),
}


def early_filter_prune_enabled(explicit: Any = None) -> bool:
    """Return True only when opt-in ``checks_out_of_reach`` early pruning is explicitly enabled.

    Default is ``False`` so default campaign CSV output contracts (every MPNN row
    written and every monomer model column populated) remain 100% unchanged unless
    the user opts in via ``--early-filter-prune`` or ``BINDCRAFT_EARLY_FILTER_PRUNE=1``.
    """
    if explicit is not None:
        if isinstance(explicit, bool):
            return explicit
        if isinstance(explicit, int) and explicit in (0, 1):
            return bool(explicit)
        if isinstance(explicit, str):
            raw = explicit.strip().lower()
            if raw in ("1", "true", "yes", "on"):
                return True
            if raw in ("0", "false", "no", "off", ""):
                return False
        raise ValueError(
            f"Invalid early_filter_prune setting {explicit!r}; expected bool or 'true'/'false'/'1'/'0'."
        )
    for env_key in ("BINDCRAFT_EARLY_FILTER_PRUNE", "FREEBINDCRAFT_EARLY_FILTER_PRUNE"):
        raw = os.environ.get(env_key, "").strip().lower()
        if raw in ("1", "true", "yes", "on"):
            return True
        if raw in ("0", "false", "no", "off"):
            return False
    return False


def has_active_filters(filters: dict[str, Any] | None) -> bool:
    """Return True iff ``filters`` defines at least one active (non-null) threshold."""
    if not isinstance(filters, dict) or not filters:
        return False
    return bool(extract_active_filters(filters))


def checks_out_of_reach(
    filters: dict[str, Any] | None,
    observed_stats: dict[int, dict[str, Any]],
    total_models: int,
    *,
    metric_prefix: str = "",
    allowed_metrics: Iterable[str] | None = None,
    save_all: bool = False,
    bounds: dict[str, tuple[float | None, float | None]] | None = None,
) -> list[str]:
    """Return active ``Average_*`` filter keys provably unreachable across remaining models.

    Computes the tightest mathematically possible final rounded mean (matching
    ``generic_utils.calculate_averages()`` rounding: 4 decimals for ``ipSAE``, 2 decimals
    otherwise) assuming every remaining model achieves the best provable bound in
    ``REACHABLE_METRIC_BOUNDS``.

    Strictly disabled (returns ``[]``) when ``save_all=True``, when ``filters`` has no
    active thresholds (e.g. ``no_filters.json``), or when no models remain.
    """
    if save_all or not isinstance(filters, dict) or not filters:
        return []
    if not observed_stats or int(total_models) <= 0:
        return []
    remaining_models = int(total_models) - len(observed_stats)
    if remaining_models <= 0:
        return []

    metric_bounds = REACHABLE_METRIC_BOUNDS if bounds is None else bounds
    if allowed_metrics is not None:
        candidate_stats = list(dict.fromkeys(str(m) for m in allowed_metrics))
    else:
        seen_stats: dict[str, None] = {}
        for model_dict in observed_stats.values():
            if isinstance(model_dict, dict):
                for key in model_dict.keys():
                    seen_stats.setdefault(str(key), None)
        candidate_stats = list(seen_stats.keys())

    out_of_reach: list[str] = []
    for stat_key in candidate_stats:
        full_metric = f"{metric_prefix}{stat_key}" if metric_prefix else stat_key
        filter_key = f"Average_{full_metric}"
        spec = filters.get(filter_key)
        if not isinstance(spec, dict):
            continue
        threshold = spec.get("threshold")
        if threshold is None or not _is_finite_number(threshold):
            continue
        threshold_f = float(threshold)
        higher = bool(spec.get("higher", True))

        bound_pair = metric_bounds.get(full_metric)
        if bound_pair is None:
            continue
        lower_bound, upper_bound = bound_pair

        finite_vals: list[float] = []
        for model_dict in observed_stats.values():
            if not isinstance(model_dict, dict) or stat_key not in model_dict:
                continue
            kind, num = classify_filter_value(model_dict[stat_key])
            if kind == "finite" and num is not None:
                finite_vals.append(num)
        if not finite_vals:
            continue

        # Guard against scale mismatches (e.g. synthetic 0-100 pLDDT inputs): never
        # apply a bound that observed values themselves already violate.
        if upper_bound is not None and any(v > upper_bound for v in finite_vals):
            continue
        if lower_bound is not None and any(v < lower_bound for v in finite_vals):
            continue

        denom = len(finite_vals) + remaining_models
        digits = 4 if (stat_key == "ipSAE" or full_metric == "ipSAE") else 2
        if higher:
            if upper_bound is None:
                continue
            best_raw = (sum(finite_vals) + remaining_models * float(upper_bound)) / denom
            best_rounded = round(min(float(upper_bound), best_raw + 1e-12), digits)
            if best_rounded < threshold_f:
                out_of_reach.append(filter_key)
        else:
            if lower_bound is None:
                continue
            best_raw = (sum(finite_vals) + remaining_models * float(lower_bound)) / denom
            best_rounded = round(max(float(lower_bound), best_raw - 1e-12), digits)
            if best_rounded > threshold_f:
                out_of_reach.append(filter_key)

    return out_of_reach


def resolve_filter_json_path(
    basename_or_path: str,
    *,
    cwd: str | os.PathLike[str] | None = None,
    repo_root: str | os.PathLike[str] | None = None,
) -> Path | None:
    """Resolve a filter preset name from ``cwd`` first, then ``<repo_root>/settings_filters/``."""
    raw = str(basename_or_path).strip()
    if not raw:
        return None
    filename = raw if raw.endswith(".json") else f"{raw}.json"
    direct = Path(raw)
    if direct.is_absolute():
        for abs_candidate in (direct, Path(filename)):
            if abs_candidate.is_file():
                return abs_candidate.resolve()
        return None
    search_cwd = Path(cwd) if cwd is not None else Path.cwd()
    for rel_candidate in (direct, Path(filename)):
        cwd_candidate = search_cwd / rel_candidate
        if cwd_candidate.is_file():
            return cwd_candidate.resolve()
    if len(Path(filename).parts) == 1:
        root = Path(repo_root) if repo_root is not None else Path(__file__).resolve().parents[1]
        repo_candidate = root / "settings_filters" / filename
        if repo_candidate.is_file():
            return repo_candidate.resolve()
    return None


def validate_target_settings_dict(
    data: Any, *, repo_root: Path | None = None
) -> list[str]:
    """Validate a target settings JSON dict and return a list of error strings."""
    if not isinstance(data, dict):
        return ["Target settings JSON must be an object"]
    errors: list[str] = []
    required = (
        "design_path",
        "binder_name",
        "starting_pdb",
        "chains",
        "target_hotspot_residues",
        "lengths",
        "number_of_final_designs",
    )
    for key in required:
        if key not in data:
            errors.append(f"Missing required key {key!r}")
    if "design_path" in data and (not isinstance(data["design_path"], str) or not data["design_path"].strip()):
        errors.append("design_path must be a non-empty string")
    if "binder_name" in data and (not isinstance(data["binder_name"], str) or not data["binder_name"].strip()):
        errors.append("binder_name must be a non-empty string")
    if "starting_pdb" in data and (not isinstance(data["starting_pdb"], str) or not data["starting_pdb"].strip()):
        errors.append("starting_pdb must be a non-empty string")
    if "chains" in data and (not isinstance(data["chains"], str) or not data["chains"].strip()):
        errors.append("chains must be a non-empty string")
    if "target_hotspot_residues" in data:
        hotspots = data["target_hotspot_residues"]
        if hotspots is not None and not isinstance(hotspots, str):
            errors.append(f"target_hotspot_residues must be a string or null, got {type(hotspots).__name__}")
    if "lengths" in data:
        lengths = data["lengths"]
        if (
            not isinstance(lengths, list)
            or len(lengths) != 2
            or any(isinstance(x, bool) or not isinstance(x, int) or x < 1 for x in lengths)
        ):
            errors.append(f"lengths must be [min_int, max_int] with positive integers, got {lengths!r}")
        elif lengths[0] > lengths[1]:
            errors.append(f"lengths min ({lengths[0]}) exceeds max ({lengths[1]})")
    if "number_of_final_designs" in data:
        n = data["number_of_final_designs"]
        if isinstance(n, bool) or not isinstance(n, int) or n < 1:
            errors.append(f"number_of_final_designs must be a positive int, got {n!r}")
    if repo_root is not None and isinstance(data.get("starting_pdb"), str) and data["starting_pdb"].strip():
        pdb_path = Path(data["starting_pdb"])
        resolved = pdb_path if pdb_path.is_absolute() else (repo_root / pdb_path)
        if not resolved.is_file():
            errors.append(f"starting_pdb does not exist: {data['starting_pdb']}")
    return errors


def validate_filter_json_dict(data: Any) -> list[str]:
    """Validate a filter preset JSON dict and return a list of error strings."""
    errors: list[str] = []
    if not isinstance(data, dict) or not data:
        return ["Filter JSON must be a non-empty object"]
    for key, spec in data.items():
        if not isinstance(key, str):
            errors.append(f"Filter key must be a string, got {key!r}")
            continue
        prefix, base = key_prefix_and_base(key)
        if prefix is None or base is None:
            errors.append(f"Unrecognized filter key prefix: {key!r}")
            continue
        if prefix != "" and base not in VALID_PREFIXED_FILTER_BASES:
            errors.append(f"Unrecognized filter metric {base!r} in key {key!r}")
            continue
        if not isinstance(spec, dict):
            errors.append(f"Filter {key!r} must map to an object")
            continue
        if base == "InterfaceAAs":
            for aa, aa_spec in spec.items():
                if not isinstance(aa, str) or aa not in STANDARD_AMINO_ACIDS:
                    errors.append(f"Filter {key!r} has unrecognized amino acid key {aa!r}")
                    continue
                if not isinstance(aa_spec, dict) or "threshold" not in aa_spec or "higher" not in aa_spec:
                    errors.append(f"Filter {key!r}[{aa!r}] must contain 'threshold' and 'higher'")
                    continue
                thr = aa_spec["threshold"]
                if thr is not None and not _is_finite_number(thr):
                    errors.append(f"Filter {key!r}[{aa!r}] threshold must be null or finite number, got {thr!r}")
                if not isinstance(aa_spec["higher"], bool):
                    errors.append(f"Filter {key!r}[{aa!r}] higher must be bool, got {aa_spec['higher']!r}")
        else:
            if "threshold" not in spec or "higher" not in spec:
                errors.append(f"Filter {key!r} must contain 'threshold' and 'higher'")
                continue
            thr = spec["threshold"]
            if thr is not None and not _is_finite_number(thr):
                errors.append(f"Filter {key!r} threshold must be null or finite number, got {thr!r}")
            if not isinstance(spec["higher"], bool):
                errors.append(f"Filter {key!r} higher must be bool, got {spec['higher']!r}")
    return errors


@dataclass(frozen=True)
class MpnnSelectionPolicy:
    """Resolved per-backbone MPNN screening, ordering, and Mol-1 pooling policy."""

    screen_all_mpnn: bool
    screen_all_first: bool
    af2_rank_metric: str | None  # None (stock order) | "i_pTM" | "ipSAE"
    mol1_pool_active: bool
    mol1_pool_cap: int
    max_mpnn_sequences: int
    num_seqs: int
    local_pass_limit: int
    wide_pyro_waves: bool
    reason: str


def _parse_optional_env_bool(raw: object, env_name: str) -> bool | None:
    if raw is None:
        return None
    if isinstance(raw, bool):
        return raw
    txt = str(raw).strip().lower()
    if not txt:
        return None
    if txt in ("1", "true", "yes", "on"):
        return True
    if txt in ("0", "false", "no", "off"):
        return False
    raise ValueError(f"Invalid boolean value {raw!r} for {env_name}; expected true/false or 1/0.")


def parse_mol1_pool_arg(raw: object) -> tuple[str, int | None]:
    """Parse ``--mol1-pool`` value into ``('unset' | 'off' | 'all' | 'cap', int | None)``."""
    if raw is None:
        return ("unset", None)
    if isinstance(raw, bool):
        raise ValueError(f"Invalid --mol1-pool value {raw!r}; expected 'all', 'off', or a positive integer.")
    if isinstance(raw, int):
        if raw < 1:
            raise ValueError(f"--mol1-pool must be 'all', 'off', or a positive integer, got {raw!r}.")
        return ("cap", int(raw))
    txt = str(raw).strip().lower()
    if not txt:
        return ("unset", None)
    if txt == "all":
        return ("all", None)
    if txt in ("off", "none"):
        return ("off", None)
    try:
        val = int(txt)
    except ValueError as exc:
        raise ValueError(
            f"Invalid --mol1-pool value {raw!r}; expected 'all', 'off', or a positive integer."
        ) from exc
    if val < 1:
        raise ValueError(f"--mol1-pool must be 'all', 'off', or a positive integer, got {raw!r}.")
    return ("cap", val)


def resolve_mpnn_selection_policy(
    *,
    screen_all_mpnn: bool | None = None,
    mol1_enabled: bool = False,
    mol1_pool: str | int | None = None,
    rank_by: str | None = None,
    scoring_backend: str = "pyrosetta",
    relax_backend: str | None = None,
    async_pyrosetta_workers: int = 0,
    async_queue_depth: int | None = None,
    gpu_workers: int = 1,
    filters: dict[str, Any] | None = None,
    advanced_settings: dict[str, Any] | None = None,
    poses_per_candidate: int = 2,
    bypass_gates: bool = False,
    env: Mapping[str, str] | None = None,
) -> MpnnSelectionPolicy:
    """Resolve unified MPNN candidate screening, AF2 ranking, and Mol-1 pooling behavior.

    Rules:
      - ``--screen-all-mpnn`` defaults to ``True`` when ``--mol1`` is enabled and ``False`` otherwise.
      - Without ``--mol1``:
          * ``screen_all_mpnn=False``: stop at the first ``max_mpnn_sequences`` filter passers in stock order.
          * ``screen_all_mpnn=True``: AF2-screen all eligible sequences, sort AF2 passers by the active
            AF2 metric (``ipSAE`` when ``--rank-by ipSAE``, else unrounded ``i_pTM`` with ``ipSAE`` tie-break),
            and relax in ranked order until ``max_mpnn_sequences`` pass filters.
      - With ``--mol1``:
          * ``screen_all_mpnn=False`` (``--no-screen-all-mpnn``) or ``--mol1-pool off``: validate-only on
            the ``max_mpnn_sequences`` kept designs.
          * ``screen_all_mpnn=True`` (default) on active-filter expandable runs: stage up to ``pool_cap``
            (default ``all`` = ``num_seqs``) filter-passing variants per backbone privately in
            ``Mol1/Pool/<traj>/`` and let post-worker batched Mol-1 select the top ``max_mpnn_sequences``.
          * Under ``pool_cap == num_seqs`` (``all``), relaxation overlaps immediately with AF2 screening
            from sequence 1 (no blocking pre-screen barrier and zero AF2 proxy bias). Under bounded
            ``C < K < N``, AF2 screens all ``N`` first and relaxes highest-AF2 candidates until ``K`` pass.
      - Wide parallel PyRosetta waves activate on single-driver native async PyRosetta whenever
        ``wave_width > 1``, preserving exact stock selection when ``screen_all_mpnn=False``.
    """
    env_map: Mapping[str, str] = os.environ if env is None else env
    explicit_screen = screen_all_mpnn
    if explicit_screen is None:
        explicit_screen = _parse_optional_env_bool(
            env_map.get("BINDCRAFT_SCREEN_ALL_MPNN"),
            "BINDCRAFT_SCREEN_ALL_MPNN",
        )

    raw_pool = mol1_pool
    pool_from_cli = raw_pool is not None and not (isinstance(raw_pool, str) and not raw_pool.strip())
    if not pool_from_cli and mol1_enabled:
        env_pool = env_map.get("BINDCRAFT_MOL1_POOL")
        if env_pool is not None and str(env_pool).strip():
            raw_pool = env_pool
    pool_kind, pool_val = parse_mol1_pool_arg(raw_pool)

    if pool_kind != "unset" and not mol1_enabled:
        raise ValueError("--mol1-pool requires --mol1 (or --rank-by mol1).")
    if explicit_screen is False and pool_kind in ("all", "cap"):
        raise ValueError("--mol1-pool cannot be combined with --no-screen-all-mpnn.")

    adv = advanced_settings if isinstance(advanced_settings, dict) else {}
    num_seqs = max(1, int(adv.get("num_seqs", 20) or 20))
    max_mpnn = max(1, int(adv.get("max_mpnn_sequences", 2) or 2))
    save_all = bool(adv.get("save_all", False))
    active_filters = has_active_filters(filters)

    if pool_kind == "cap" and pool_val is not None:
        if pool_val < max_mpnn:
            raise ValueError(
                f"--mol1-pool ({pool_val}) must be >= max_mpnn_sequences ({max_mpnn})."
            )
        if pool_val > num_seqs:
            raise ValueError(
                f"--mol1-pool ({pool_val}) must be <= num_seqs ({num_seqs})."
            )

    sb = str(scoring_backend or "").strip().lower()
    rb = str(relax_backend or "").strip().lower()
    w = max(0, int(async_pyrosetta_workers or 0))
    p = max(1, int(poses_per_candidate or 2))
    wave_width = w // p
    if async_queue_depth is not None:
        wave_width = min(wave_width, max(0, int(async_queue_depth)))
    wide_pyro_waves = bool(
        sb == "pyrosetta"
        and rb != "omm-cuda"
        and w > 0
        and int(gpu_workers or 1) <= 1
        and wave_width > 1
    )

    af2_metric = (
        "ipSAE"
        if str(rank_by or "").strip() in ("ipSAE", "Average_ipSAE")
        else "i_pTM"
    )

    def _build(
        *,
        screen_all: bool,
        screen_first: bool,
        metric: str | None,
        pool_active: bool,
        pool_cap: int,
        reason: str,
    ) -> MpnnSelectionPolicy:
        return MpnnSelectionPolicy(
            screen_all_mpnn=screen_all,
            screen_all_first=screen_first,
            af2_rank_metric=metric,
            mol1_pool_active=pool_active,
            mol1_pool_cap=pool_cap,
            max_mpnn_sequences=max_mpnn,
            num_seqs=num_seqs,
            local_pass_limit=(pool_cap if pool_active else max_mpnn),
            wide_pyro_waves=wide_pyro_waves,
            reason=reason,
        )

    if not mol1_enabled:
        eff_screen = bool(explicit_screen) if explicit_screen is not None else False
        return _build(
            screen_all=eff_screen,
            screen_first=eff_screen,
            metric=(af2_metric if eff_screen else None),
            pool_active=False,
            pool_cap=max_mpnn,
            reason=(f"explicit_screen_all_{af2_metric}" if eff_screen else "stock_default"),
        )

    if pool_kind == "off":
        eff_screen = bool(explicit_screen) if explicit_screen is not None else False
        return _build(
            screen_all=eff_screen,
            screen_first=eff_screen,
            metric=(af2_metric if eff_screen else None),
            pool_active=False,
            pool_cap=max_mpnn,
            reason="mol1_pool_explicit_off",
        )

    if explicit_screen is False:
        return _build(
            screen_all=False,
            screen_first=False,
            metric=None,
            pool_active=False,
            pool_cap=max_mpnn,
            reason="mol1_validate_only_no_screen_all",
        )

    explicit_expand = (pool_kind == "all") or (pool_kind == "cap" and pool_val is not None and pool_val > max_mpnn)
    requested_cap = num_seqs if pool_kind in ("unset", "all") else int(pool_val or max_mpnn)
    if requested_cap <= max_mpnn:
        return _build(
            screen_all=False,
            screen_first=False,
            metric=None,
            pool_active=False,
            pool_cap=max_mpnn,
            reason=f"mol1_pool_eq_cap:{requested_cap}=={max_mpnn}",
        )

    non_expand_reason = None
    if bypass_gates:
        non_expand_reason = "benchmark_bypass_gates"
    elif save_all:
        non_expand_reason = "save_all_enabled"
    elif not active_filters:
        non_expand_reason = "no_active_filters"
    elif num_seqs <= max_mpnn:
        non_expand_reason = f"num_seqs_le_cap:{num_seqs}<={max_mpnn}"

    if non_expand_reason is not None:
        if explicit_expand:
            raise ValueError(
                f"Cannot expand Mol-1 per-backbone pool ({non_expand_reason}); "
                "omit --mol1-pool (or set max_mpnn_sequences=num_seqs) for diagnostic runs."
            )
        return _build(
            screen_all=False,
            screen_first=False,
            metric=None,
            pool_active=False,
            pool_cap=max_mpnn,
            reason=f"mol1_validate_only_{non_expand_reason}",
        )

    is_exhaustive = requested_cap >= num_seqs
    return _build(
        screen_all=True,
        screen_first=(not is_exhaustive),
        metric=(None if is_exhaustive else af2_metric),
        pool_active=True,
        pool_cap=requested_cap,
        reason=("mol1_pool_all" if is_exhaustive else f"mol1_pool_cap_{requested_cap}"),
    )
