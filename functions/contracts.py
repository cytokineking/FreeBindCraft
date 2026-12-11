# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Typed repository contracts, backend capabilities, and schema validators.

Pure Python standard library only (no JAX, PyTorch, OpenMM, pandas, numpy, or
PyRosetta imports) so coordinator code, CLI tools, and repo lints can load this
module via ``bindcraft_stdlib.load_contracts()`` without triggering
``functions/__init__.py`` or GPU runtime initialization.
"""

from collections.abc import Iterable
from dataclasses import dataclass
import math
import os
from pathlib import Path
import re
import tempfile
from typing import Any, Literal, Protocol, TypedDict

BackendName = Literal["pyrosetta", "openmm", "tmol"]
VALID_SCORING_BACKENDS: tuple[BackendName, ...] = ("pyrosetta", "openmm", "tmol")

RankMetric = Literal["i_pTM", "ipSAE"]
VALID_RANK_METRICS: tuple[RankMetric, ...] = ("i_pTM", "ipSAE")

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
    "max_trajectories_reached",
    "max_attempts_reached",
    "low_acceptance_rate",
})
FAILURE_STOP_REASONS: frozenset[str] = frozenset({
    "worker_failed",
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

# Empirically calibrated allocator-capped GiB tiers for O(N^2) cueq_tri_attn unchunking:
#   < 14.5 GiB -> 384 (16 GB cards)
#   14.5..22.0 -> 512 (24 GB cards; measured N=512 multimer grad peak = 8.75 GiB)
#   22.0..42.0 -> 768 (32-48 GB cards; measured N=768 peak = 17.49 GiB; keeps 48 GB cards safe at 0.85 cap)
#   >= 42.0    -> 1024 (64-96+ GB cards; measured N=1024 peak = 29.63 GiB)
CUDA_UNCHUNKED_TIERS_GIB: tuple[tuple[float, int], ...] = (
    (14.5, 512),
    (22.0, 768),
    (42.0, 1024),
)


def recommended_cuda_unchunked_max_len(effective_vram_gib: float) -> int:
    """Return conservative unchunked length cap for O(N^2) cueq_tri_attn by allocator-capped GiB."""
    if effective_vram_gib <= 0.0:
        return 384
    cap = 384
    for min_gib, max_len in CUDA_UNCHUNKED_TIERS_GIB:
        if effective_vram_gib >= min_gib:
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
    if effective_vram_gib <= 0.0:
        return 32
    base_gib = 3.5 + (18432.0 * n * n) / float(1024 ** 3)
    headroom_gib = float(effective_vram_gib) - base_gib
    if headroom_gib >= 12.0 and n <= 1536 and effective_vram_gib >= 22.0:
        return 128
    if headroom_gib >= 4.5 and n <= 2048 and effective_vram_gib >= 10.0:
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
    ranked_designs: int
    max_trajectories: int | None
    claimed_trajectories: int
    completed_trajectories: int
    completed_design_names: list[str]
    incomplete_downstream_designs: list[str]
    in_flight: dict[str, Any]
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
