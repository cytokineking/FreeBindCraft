# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Optional Mol-1 co-folding validation and pose-agreement gating via native ``cf-af3``.

Pure Python standard library only (no JAX, PyTorch, NumPy, pandas, or BioPython) so the
coordinator, ``--finalize-only``, and standalone post-hoc rescorer never touch GPU memory
or load heavy scientific runtimes.
"""
from __future__ import annotations

from collections.abc import Callable, Collection, Iterable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import ctypes
from dataclasses import dataclass
from datetime import datetime, timezone
from decimal import Decimal, InvalidOperation
import gzip
import hashlib
import io
import itertools
import json
import math
import os
from pathlib import Path
import queue
import random
import re
import shutil
import signal
import subprocess
import sys
import tarfile
import tempfile
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
import uuid

_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
import bindcraft_stdlib as _stdlib  # noqa: E402

_contracts = _stdlib.load_contracts(repo_root=_REPO_ROOT)
_campaign_state = _stdlib.load_campaign_state(repo_root=_REPO_ROOT)
_design_workers = _stdlib.load_design_workers(repo_root=_REPO_ROOT)
_cuda_mempool = _stdlib.load_stdlib_module(
    "_bindcraft_cuda_mempool", "functions/cuda_mempool.py", repo_root=_REPO_ROOT
)

DEFAULT_MOL1_RECYCLES: int = 19
DEFAULT_MOL1_SAMPLES: int = 5
DEFAULT_MOL1_STEPS: int = 200
DEFAULT_MOL1_SEED: int = 101
DEFAULT_MOL1_MAX_RMSD: float = 2.5
DEFAULT_MOL1_POSE_GATE: bool = True
INTERFACE_EPITOPE_CUTOFF: float = 10.0
INTERFACE_BINDER_CUTOFF: float = 8.0
INTERFACE_CONTACT_CUTOFF: float = 5.0
INTERFACE_MIN_FNAT: float = 0.5
INTERFACE_MAX_EPITOPE_RMSD: float = 2.5
MIN_INTERFACE_REF_CONTACTS: int = 6
MIN_INTERFACE_CONTACT_RESIDUES: int = 3
MIN_EPITOPE_BACKBONE_ATOMS: int = 9
MIN_BINDER_INTERFACE_BACKBONE_ATOMS: int = 9
MAX_SYMMETRY_PERMUTATIONS: int = 24
MAX_CONTACTING_SYMMETRY_ASSIGNMENTS: int = 64
_GATE_RMSD_TOL: float = 1e-9
_GATE_FNAT_TOL: float = 1e-12
_BACKBONE_ATOMS: tuple[str, str, str, str] = ("N", "CA", "C", "O")
_VALID_SCORED_STATUSES: frozenset[str] = frozenset({"ok", "unverified_pose", "pose_mismatch", "clash"})
DEFAULT_MOL1_MSA_MIN_CHAIN_LEN: int = 15
DEFAULT_COLABFOLD_MSA_SERVER: str = "https://api.colabfold.com"
DEFAULT_MOL1_MSA_TIMEOUT_SECONDS: float = 300.0
DEFAULT_MOL1_FOLD_TIMEOUT_SECONDS: float = 600.0
DEFAULT_INLINE_MIN_METAL_TOTAL_GIB: float = 48.0
DEFAULT_INLINE_MIN_METAL_LARGE_TOTAL_GIB: float = 64.0
DEFAULT_INLINE_MIN_METAL_FREE_GIB: float = 9.0
DEFAULT_INLINE_MIN_METAL_FREE_MSA_GIB: float = 18.0
DEFAULT_INLINE_MIN_METAL_MID_FREE_GIB: float = 16.0
_MACOS_RUSAGE_INFO_V4: int = 4
_COLABFOLD_USER_AGENT: str = "Mozilla/5.0 (compatible; localfold)"

MOL1_DIRNAME: str = _contracts.MOL1_DIRNAME
MOL1_SCORES_FILENAME: str = _contracts.MOL1_SCORES_FILENAME
MOL1_MANIFEST_FILENAME: str = "target_manifest.json"
MOL1_TEMPLATE_RELPATH: str = "templates/target_template.pdb"
MOL1_MSAS_SUBDIR: str = "msas"
MOL1_PREDICTIONS_SUBDIR: str = "predictions"
MOL1_POOL_SUBDIR: str = "Pool"
MOL1_POOL_MANIFEST_FILENAME: str = "pool.json"
MOL1_POOL_SCORES_FILENAME: str = "pool_scores.json"

_BATCH_SUPPORT_CACHE: dict[tuple[str, float | None], bool] = {}


class Mol1PoolSelectionError(RuntimeError):
    """Raised when Mol-1 per-backbone pool scoring or promotion fails resumably."""

MOL1_SCORE_COLUMNS: tuple[str, ...] = _contracts.MOL1_SCORE_COLUMNS
is_mol1_rank_by = _contracts.is_mol1_rank_by
mol1_rank_sort_key = _contracts.mol1_rank_sort_key

MOL1_LEDGER_COLUMNS: tuple[str, ...] = (
    "Mol1_Rank",
    "Design",
    "Sequence",
    *MOL1_SCORE_COLUMNS,
    "Mol1_Samples",
    "Mol1_Recycles",
    "Mol1_MSA_Mode",
    "Mol1_Template",
    "Mol1_Max_RMSD",
    "Mol1_Prediction_Hash",
    "Mol1_Accepted_Stat",
    "Mol1_Runtime_s",
    "Mol1_CIF",
    "Mol1_Accepted_PDB",
    "AF2_Average_i_pTM",
    "AF2_Average_ipSAE",
)

# Canonical 20 + common modified/protonated PDB/OpenMM/Amber/CHARMM protein residue aliases.
_AA3_CANONICAL: dict[str, tuple[str, str]] = {
    "ALA": ("A", "ALA"), "ARG": ("R", "ARG"), "ASN": ("N", "ASN"), "ASP": ("D", "ASP"),
    "CYS": ("C", "CYS"), "GLN": ("Q", "GLN"), "GLU": ("E", "GLU"), "GLY": ("G", "GLY"),
    "HIS": ("H", "HIS"), "ILE": ("I", "ILE"), "LEU": ("L", "LEU"), "LYS": ("K", "LYS"),
    "MET": ("M", "MET"), "PHE": ("F", "PHE"), "PRO": ("P", "PRO"), "SER": ("S", "SER"),
    "THR": ("T", "THR"), "TRP": ("W", "TRP"), "TYR": ("Y", "TYR"), "VAL": ("V", "VAL"),
    # Selenomethionine (often HETATM in crystal structures) and protonation/PTM aliases:
    "MSE": ("M", "MET"),
    "HID": ("H", "HIS"), "HIE": ("H", "HIS"), "HIP": ("H", "HIS"),
    "HSD": ("H", "HIS"), "HSE": ("H", "HIS"), "HSP": ("H", "HIS"),
    "CYX": ("C", "CYS"), "CYM": ("C", "CYS"), "CSS": ("C", "CYS"),
    "ASH": ("D", "ASP"), "GLH": ("E", "GLU"), "LYN": ("K", "LYS"),
    "SEP": ("S", "SER"), "TPO": ("T", "THR"), "PTR": ("Y", "TYR"),
}
_HETATM_PROTEIN_RESNAMES: frozenset[str] = frozenset({"MSE", "SEP", "TPO", "PTR"})

_TRUTHY: frozenset[str] = frozenset({"1", "true", "t", "yes", "y", "on"})
_FALSY: frozenset[str] = frozenset({"0", "false", "f", "no", "n", "off"})


class Mol1UnavailableError(RuntimeError):
    """Raised when Mol-1 validation is requested but ``cf-af3`` or inputs are unavailable."""


@dataclass(frozen=True)
class Mol1Config:
    enabled: bool = False
    recycles: int = DEFAULT_MOL1_RECYCLES
    samples: int = DEFAULT_MOL1_SAMPLES
    steps: int = DEFAULT_MOL1_STEPS
    seed: int = DEFAULT_MOL1_SEED
    max_rmsd: float = DEFAULT_MOL1_MAX_RMSD
    pose_gate: bool = DEFAULT_MOL1_POSE_GATE
    use_template: bool = True
    use_msa: bool = True
    msa_server: str | None = None
    no_fp8: bool = False
    bin_path: str | None = None
    weights_dir: str | None = None
    force: bool = False
    inline_mode: str = "auto"


def _effective_max_rmsd(config: Mol1Config) -> float:
    return 0.0 if not config.pose_gate else float(config.max_rmsd)


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _sha256_file(path: str | os.PathLike) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _parse_finite(val: object) -> float | None:
    return _contracts.parse_finite_float(val)


def _fmt_float(val: float | None, decimals: int = 4) -> str:
    if val is None or not math.isfinite(val):
        return ""
    return f"{val:.{decimals}f}"


def _fmt_exact_float(val: float | None) -> str:
    """Lossless IEEE-754 float formatting for decision-bearing CSV fields (e.g. RMSD)."""
    if val is None or not math.isfinite(val):
        return ""
    return repr(float(val))


def sanitize_url_for_display(url: str | None) -> str:
    """Return URL with any embedded username/password stripped for logs and manifests."""
    raw = (url or "").strip()
    if not raw:
        return DEFAULT_COLABFOLD_MSA_SERVER
    try:
        parsed = urllib.parse.urlsplit(raw)
        if parsed.username is not None or parsed.password is not None:
            host = parsed.hostname or ""
            if ":" in host and not host.startswith("["):
                host = f"[{host}]"
            netloc = f"{host}:{parsed.port}" if parsed.port else host
            return urllib.parse.urlunsplit((parsed.scheme, netloc, parsed.path, "", "")).rstrip("/")
        return urllib.parse.urlunsplit((parsed.scheme, parsed.netloc, parsed.path, "", "")).rstrip("/")
    except Exception:
        return raw.rstrip("/")


def _validate_msa_server_url(url: str | None) -> str | None:
    if url is None:
        return None
    cleaned = str(url).strip().rstrip("/")
    if not cleaned:
        return None
    if not (cleaned.startswith("http://") or cleaned.startswith("https://")):
        raise ValueError(f"Mol-1 MSA server URL must start with http:// or https://, got {url!r}")
    return cleaned


def _parse_int(value: object, name: str, *, min_value: int = 0) -> int:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be an integer >= {min_value}, got {value!r}")
    try:
        parsed = int(str(value).strip()) if isinstance(value, str) else int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be an integer >= {min_value}, got {value!r}") from exc
    if parsed < min_value:
        raise ValueError(f"{name} must be >= {min_value}, got {parsed}")
    return parsed


def _parse_float(value: object, name: str) -> float:
    parsed = _parse_finite(value)
    if parsed is None:
        raise ValueError(f"{name} must be a finite number, got {value!r}")
    return parsed


def _parse_strict_bool(value: object, name: str) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, int) and value in (0, 1):
        return bool(value)
    if isinstance(value, str):
        tok = value.strip().lower()
        if tok in _TRUTHY:
            return True
        if tok in _FALSY:
            return False
    raise ValueError(f"{name} must be a boolean, got {value!r}")


def _sanitize_token(text: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip())
    return cleaned.strip("._-") or "item"


def _effective_timeout(env_var: str, default_s: float, env: Mapping[str, str] | None = None) -> float:
    env_map = os.environ if env is None else env
    raw = str(env_map.get(env_var, "") or env_map.get("BINDCRAFT_MOL1_TIMEOUT_SECONDS", "") or "").strip()
    if raw:
        try:
            val = float(raw)
            if math.isfinite(val) and val > 0.0:
                return val
        except ValueError:
            pass
    return default_s


# ---------------------------------------------------------------------------
# Binary discovery, preflight, and config resolution
# ---------------------------------------------------------------------------

def _abs_path(p: str | os.PathLike) -> Path:
    """Return an absolute Path without rewriting platform symlinks (e.g. macOS /var -> /private/var)."""
    return Path(os.path.abspath(os.path.expanduser(str(p))))


def _abs_bin_arg(bin_path: str) -> str:
    raw = str(bin_path).strip()
    if not raw:
        return raw
    if os.sep in raw or (os.altsep and os.altsep in raw) or raw.startswith("~"):
        return str(_abs_path(raw))
    return raw


def _file_stat_token(path: str | os.PathLike) -> str:
    """Cheap file-stat token (size:mtime_ns) to detect reference PDB changes without hashing."""
    try:
        st = os.stat(path)
        return f"{st.st_size}:{st.st_mtime_ns}"
    except OSError:
        return ""


def _resolve_template_spec(design_path: str | os.PathLike, manifest: Mapping[str, object]) -> str:
    """Resolve template PDB paths in ``template_spec`` against the current campaign root."""
    raw_spec = str(manifest.get("template_spec") or "").strip()
    root = _abs_path(design_path)
    mol1_dir = root / MOL1_DIRNAME
    default_tmpl = mol1_dir / MOL1_TEMPLATE_RELPATH
    if not raw_spec:
        if default_tmpl.is_file():
            cids = list(manifest.get("template_chain_ids") or manifest.get("target_chains") or [])
            if cids:
                return "+".join(f"{default_tmpl}:{cid}@{idx}" for idx, cid in enumerate(cids))
        return ""
    resolved_parts: list[str] = []
    for part in raw_spec.split("+"):
        if ":" in part:
            path_str, chain_tok = part.rsplit(":", 1)
            cand = Path(os.path.expanduser(path_str))
            if default_tmpl.is_file() and (cand.name == default_tmpl.name or not cand.is_file()):
                cand = default_tmpl
            elif not cand.is_absolute():
                abs_cwd = _abs_path(cand)
                cand = abs_cwd if abs_cwd.is_file() else (default_tmpl if default_tmpl.is_file() else abs_cwd)
            resolved_parts.append(f"{cand}:{chain_tok}")
        else:
            resolved_parts.append(part)
    return "+".join(resolved_parts)


def resolve_cf_af3_binary(
    explicit_bin: str | None = None,
    *,
    env: Mapping[str, str] | None = None,
    repo_root: str | os.PathLike | None = None,
) -> str | None:
    """Locate an executable ``cf-af3`` binary following documented precedence."""
    env_map: Mapping[str, str] = os.environ if env is None else env
    root = Path(repo_root).resolve() if repo_root is not None else _REPO_ROOT

    def _is_exec(p: Path) -> str | None:
        return str(_abs_path(p)) if p.is_file() and os.access(p, os.X_OK) else None

    if explicit_bin is not None and str(explicit_bin).strip():
        cand = Path(os.path.expanduser(str(explicit_bin).strip()))
        return _is_exec(cand)

    env_bin = str(env_map.get("CF_AF3_BIN") or "").strip()
    if env_bin:
        return _is_exec(Path(os.path.expanduser(env_bin)))

    candidates: list[Path] = [
        root / ".local" / "bin" / "cf-af3",
        root / ".local" / "colabfold-af3" / "cf-af3",
        Path(os.path.expanduser("~/.local/bin/cf-af3")),
        Path("/opt/colabfold-metal/cf-af3" if sys.platform == "darwin" else "/opt/colabfold-cuda/cf-af3"),
    ]
    for cand in candidates:
        found = _is_exec(cand)
        if found:
            return found

    which_bin = shutil.which("cf-af3", path=env_map.get("PATH"))
    if which_bin:
        return _is_exec(Path(which_bin))
    return None


def _arg_attr(args: object | None, *names: str, default: object = None) -> object:
    if args is None:
        return default
    for name in names:
        if isinstance(args, Mapping):
            if name in args and args[name] is not None:
                return args[name]
        elif hasattr(args, name):
            val = getattr(args, name)
            if val is not None:
                return val
    return default


def resolve_mol1_config(
    args: object | None = None,
    *,
    env: Mapping[str, str] | None = None,
) -> Mol1Config:
    """Resolve ``Mol1Config`` from CLI args + env vars (lazy when Mol-1 is disabled)."""
    rank_by = _arg_attr(args, "rank_by", default=None)
    enabled = bool(_arg_attr(args, "mol1", "enabled", default=False)) or is_mol1_rank_by(
        str(rank_by) if rank_by is not None else None
    )
    if not enabled:
        return Mol1Config(enabled=False)

    env_map: Mapping[str, str] = os.environ if env is None else env

    def _env_bool(key: str) -> bool:
        return str(env_map.get(key, "") or "").strip().lower() in _TRUTHY

    def _abs_path(val: object) -> str | None:
        s = str(val or "").strip()
        return os.path.abspath(os.path.expanduser(s)) if s else None

    msa_server_raw = (
        _arg_attr(args, "mol1_msa_server", "msa_server")
        or str(env_map.get("BINDCRAFT_MOL1_MSA_SERVER", "") or "").strip()
        or str(env_map.get("COLABFOLD_MSA_SERVER", "") or "").strip()
        or None
    )
    raw_inline = str(env_map.get("BINDCRAFT_MOL1_INLINE", "auto") or "auto").strip().lower()
    if raw_inline in _TRUTHY:
        inline_mode = "1"
    elif raw_inline in _FALSY:
        inline_mode = "0"
    elif raw_inline == "auto":
        inline_mode = "auto"
    else:
        raise ValueError(f"BINDCRAFT_MOL1_INLINE must be 'auto', '0', or '1'; got {raw_inline!r}")

    raw_pose_gate = _arg_attr(args, "mol1_pose_gate", "pose_gate", default=None)
    raw_no_pose_gate = _arg_attr(args, "mol1_no_pose_gate", "no_pose_gate", default=None)
    pose_gate = DEFAULT_MOL1_POSE_GATE
    if raw_pose_gate is not None:
        pose_gate = _parse_strict_bool(raw_pose_gate, "mol1_pose_gate")
    if raw_no_pose_gate is not None:
        no_pg = _parse_strict_bool(raw_no_pose_gate, "mol1_no_pose_gate")
        if raw_pose_gate is not None and no_pg == pose_gate:
            raise ValueError("Conflicting mol1_pose_gate and mol1_no_pose_gate values")
        if raw_pose_gate is None:
            pose_gate = not no_pg

    raw_max_rmsd = _arg_attr(args, "mol1_max_rmsd", "max_rmsd", default=None)
    if raw_max_rmsd is not None:
        max_rmsd = _parse_float(raw_max_rmsd, "mol1_max_rmsd")
        if (not pose_gate) and max_rmsd > 0.0:
            raise ValueError(
                "mol1_pose_gate=False (--no-mol1-pose-gate) cannot be combined with a positive mol1_max_rmsd"
            )
    else:
        max_rmsd = 0.0 if not pose_gate else DEFAULT_MOL1_MAX_RMSD

    return Mol1Config(
        enabled=True,
        recycles=_parse_int(_arg_attr(args, "mol1_recycles", "recycles", default=DEFAULT_MOL1_RECYCLES), "mol1_recycles", min_value=0),
        samples=_parse_int(_arg_attr(args, "mol1_samples", "samples", default=DEFAULT_MOL1_SAMPLES), "mol1_samples", min_value=1),
        steps=_parse_int(_arg_attr(args, "mol1_steps", "steps", default=DEFAULT_MOL1_STEPS), "mol1_steps", min_value=1),
        seed=_parse_int(_arg_attr(args, "mol1_seed", "seed", default=DEFAULT_MOL1_SEED), "mol1_seed", min_value=0),
        max_rmsd=max_rmsd,
        pose_gate=pose_gate,
        use_template=not bool(_arg_attr(args, "mol1_no_template", "no_template", default=False)),
        use_msa=not (bool(_arg_attr(args, "mol1_no_msa", "no_msa", default=False)) or _env_bool("BINDCRAFT_MOL1_NO_MSA")),
        msa_server=_validate_msa_server_url(str(msa_server_raw) if msa_server_raw else None),
        no_fp8=bool(_arg_attr(args, "mol1_no_fp8", "no_fp8", default=False)) or _env_bool("BINDCRAFT_MOL1_NO_FP8"),
        bin_path=_abs_path(_arg_attr(args, "mol1_bin", "bin_path", "cf_af3_bin")),
        weights_dir=_abs_path(_arg_attr(args, "mol1_weights_dir", "weights_dir") or env_map.get("LOCALFOLD_WEIGHTS_DIR")),
        force=bool(_arg_attr(args, "mol1_force", "force", default=False)),
        inline_mode=inline_mode,
    )


def preflight_mol1(
    config: Mol1Config,
    *,
    starting_pdb: str | os.PathLike | None = None,
    chains: str | Sequence[str] | None = None,
    env: Mapping[str, str] | None = None,
    repo_root: str | os.PathLike | None = None,
) -> str:
    """Verify ``cf-af3`` exists, is genuinely ``cf-af3`` (prints ``--model``), and inputs are readable."""
    cf_af3_bin = resolve_cf_af3_binary(config.bin_path, env=env, repo_root=repo_root)
    if cf_af3_bin is None:
        hint = (
            f"Explicit --mol1-bin / CF_AF3_BIN not found or not executable: {config.bin_path}"
            if config.bin_path
            else (
                "Mol-1 validation requested (--mol1 / --rank-by mol1), but native `cf-af3` was not found.\n"
                "Install it with:\n"
                "  bash extras/install_colabfold_af3.sh\n"
                "or set CF_AF3_BIN=/path/to/cf-af3."
            )
        )
        raise Mol1UnavailableError(hint)

    try:
        proc = subprocess.run(
            [cf_af3_bin, "--help"],
            capture_output=True,
            text=True,
            timeout=15.0,
            check=False,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        raise Mol1UnavailableError(f"Mol-1 binary {cf_af3_bin!r} failed preflight (--help): {exc}") from exc

    combined = f"{proc.stdout or ''}\n{proc.stderr or ''}".strip()
    if "--model" not in combined:
        snippet = combined[-400:] if len(combined) > 400 else combined
        raise Mol1UnavailableError(
            f"Executable {cf_af3_bin!r} does not appear to be `cf-af3` "
            f"(--help exited {proc.returncode}, missing `--model` flag): {snippet or 'no output'}"
        )

    if config.weights_dir is not None and not Path(config.weights_dir).is_dir():
        raise Mol1UnavailableError(
            f"Configured Mol-1 weights directory does not exist or is not a directory: {config.weights_dir}"
        )

    if starting_pdb is not None:
        pdb_path = Path(os.path.expanduser(str(starting_pdb)))
        if not pdb_path.is_file():
            raise FileNotFoundError(f"Starting target structure not found: {pdb_path}")
        _extract_requested_target_chains(pdb_path, chains)

    return cf_af3_bin


# ---------------------------------------------------------------------------
# Unified pure-stdlib PDB / mmCIF parser + template normalizer
# ---------------------------------------------------------------------------

@dataclass
class _ResidueRecord:
    chain_id: str
    resseq: int
    icode: str
    resname: str
    aa1: str
    atoms: dict[str, tuple[int, tuple[float, float, float], float, float, str]]


@dataclass
class _ChainData:
    chain_id: str
    residues: list[_ResidueRecord]

    @property
    def sequence(self) -> str:
        return "".join(r.aa1 for r in self.residues)

    @property
    def ca_coords(self) -> list[tuple[float, float, float] | None]:
        return [r.atoms["CA"][1] if "CA" in r.atoms else None for r in self.residues]

    @property
    def bb_coords(self) -> list[tuple[tuple[float, float, float] | None, ...]]:
        return [
            tuple(r.atoms[a][1] if a in r.atoms else None for a in _BACKBONE_ATOMS)
            for r in self.residues
        ]

    @property
    def heavy_atoms(self) -> list[tuple[tuple[float, float, float], int]]:
        out: list[tuple[tuple[float, float, float], int]] = []
        for idx, r in enumerate(self.residues):
            for entry in r.atoms.values():
                out.append((entry[1], idx))
        return out


def _altloc_rank(altloc: str) -> int | None:
    ch = altloc.strip()
    if not ch or ch == ".":
        return 0
    if ch == "A":
        return 1
    if len(ch) == 1 and ch.isalnum():
        return 2 + ord(ch)
    return None


def _is_hydrogen(atom_name: str, element: str = "") -> bool:
    elem = element.strip().upper()
    if elem in (".", "?"):
        elem = ""
    if elem:
        return elem in ("H", "D", "T")
    name = atom_name.strip().upper()
    return bool(name) and (
        name[0] in ("H", "D")
        or (len(name) >= 2 and name[0].isdigit() and name[1] in ("H", "D"))
    )


def _infer_element(atom_name: str, element_raw: str) -> str:
    elem = re.sub(r"[^A-Za-z]", "", element_raw or "").upper()
    if elem:
        return elem[:2]
    stripped = atom_name.strip().upper()
    for ch in stripped:
        if ch.isalpha():
            return ch
    return "C"


def _add_parsed_atom(
    chain_order: list[str],
    chain_res_order: dict[str, list[tuple]],
    chain_res_map: dict[str, dict[tuple, _ResidueRecord]],
    *,
    chain_id: str,
    res_key: tuple,
    resseq: int,
    icode: str,
    resname: str,
    atom_name: str,
    alt_rank: int,
    xyz: tuple[float, float, float],
    occ: float,
    bfac: float,
    element: str,
) -> None:
    mapped = _AA3_CANONICAL.get(resname)
    if mapped is None:
        return
    aa1, canon_resname = mapped
    if chain_id not in chain_res_map:
        chain_order.append(chain_id)
        chain_res_order[chain_id] = []
        chain_res_map[chain_id] = {}
    res_dict = chain_res_map[chain_id]
    rec = res_dict.get(res_key)
    if rec is None:
        rec = _ResidueRecord(
            chain_id=chain_id,
            resseq=resseq,
            icode=icode,
            resname=canon_resname,
            aa1=aa1,
            atoms={},
        )
        res_dict[res_key] = rec
        chain_res_order[chain_id].append(res_key)
    atom_key = atom_name.strip().upper()
    prev = rec.atoms.get(atom_key)
    if prev is None or alt_rank < prev[0]:
        rec.atoms[atom_key] = (alt_rank, xyz, occ, bfac, element)


def _finalize_chains(
    chain_order: list[str],
    chain_res_order: dict[str, list[tuple]],
    chain_res_map: dict[str, dict[tuple, _ResidueRecord]],
) -> list[_ChainData]:
    return [
        _ChainData(cid, [chain_res_map[cid][k] for k in chain_res_order[cid]])
        for cid in chain_order
        if chain_res_order[cid]
    ]


def _parse_pdb_chains(path: Path) -> list[_ChainData]:
    chain_order: list[str] = []
    chain_res_order: dict[str, list[tuple]] = {}
    chain_res_map: dict[str, dict[tuple, _ResidueRecord]] = {}
    seen_atom = False

    with path.open("r", encoding="utf-8", errors="replace") as stream:
        for line in stream:
            rec_type = line[:6].strip()
            if rec_type == "ENDMDL":
                if seen_atom:
                    break
                continue
            if rec_type not in ("ATOM", "HETATM") or len(line) < 54:
                continue
            resname = line[17:20].strip().upper()
            if rec_type == "HETATM" and resname not in _HETATM_PROTEIN_RESNAMES:
                continue
            if resname not in _AA3_CANONICAL:
                continue
            alt_rank = _altloc_rank(line[16] if len(line) > 16 else " ")
            if alt_rank is None:
                continue
            atom_name = line[12:16].strip()
            element_raw = line[76:78].strip() if len(line) >= 78 else ""
            if not atom_name or _is_hydrogen(atom_name, element_raw):
                continue
            try:
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            except ValueError:
                continue
            if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
                continue
            seen_atom = True
            try:
                occ = float(line[54:60]) if len(line) >= 60 and line[54:60].strip() else 1.0
            except ValueError:
                occ = 1.0
            try:
                bfac = float(line[60:66]) if len(line) >= 66 and line[60:66].strip() else 0.0
            except ValueError:
                bfac = 0.0
            chain_id = (line[21] if len(line) > 21 else " ").strip() or "A"
            resseq_str = line[22:26].strip()
            try:
                resseq = int(resseq_str)
            except ValueError:
                resseq = len(chain_res_order.get(chain_id, ())) + 1
            icode = (line[26] if len(line) > 26 else " ").strip()
            _add_parsed_atom(
                chain_order,
                chain_res_order,
                chain_res_map,
                chain_id=chain_id,
                res_key=(resseq_str, icode),
                resseq=resseq,
                icode=icode,
                resname=resname,
                atom_name=atom_name,
                alt_rank=alt_rank,
                xyz=(x, y, z),
                occ=occ,
                bfac=bfac,
                element=_infer_element(atom_name, element_raw),
            )
    return _finalize_chains(chain_order, chain_res_order, chain_res_map)


def _tokenize_cif_line(line: str) -> list[str]:
    tokens: list[str] = []
    n = len(line)
    i = 0
    while i < n:
        while i < n and line[i] in " \t\r\n":
            i += 1
        if i >= n or line[i] == "#":
            break
        ch = line[i]
        if ch in ("'", '"'):
            quote = ch
            i += 1
            start = i
            while i < n and not (line[i] == quote and (i + 1 == n or line[i + 1] in " \t\r\n")):
                i += 1
            tokens.append(line[start:i])
            if i < n:
                i += 1
        else:
            start = i
            while i < n and line[i] not in " \t\r\n":
                i += 1
            tokens.append(line[start:i])
    return tokens


def _parse_cif_chains(path: Path) -> list[_ChainData]:
    chain_order: list[str] = []
    chain_res_order: dict[str, list[tuple]] = {}
    chain_res_map: dict[str, dict[tuple, _ResidueRecord]] = {}

    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    n = len(lines)
    found_atom_site = False
    while i < n:
        stripped = lines[i].strip()
        if stripped != "loop_":
            i += 1
            continue
        i += 1
        cols: list[str] = []
        while i < n and lines[i].lstrip().startswith("_"):
            cols.append(lines[i].strip().split()[0])
            i += 1
        if not cols or not cols[0].startswith("_atom_site."):
            continue
        found_atom_site = True
        col_idx = {c: idx for idx, c in enumerate(cols)}
        ncols = len(cols)
        first_model: str | None = None
        buf: list[str] = []

        while i < n:
            raw = lines[i]
            s = raw.strip()
            if not s or s.startswith("#"):
                i += 1
                continue
            if s == "loop_" or s.startswith(("data_", "save_", "_")):
                break
            buf.extend(_tokenize_cif_line(raw))
            i += 1
            while len(buf) >= ncols:
                row = buf[:ncols]
                del buf[:ncols]
                group = row[col_idx["_atom_site.group_PDB"]].upper() if "_atom_site.group_PDB" in col_idx else "ATOM"
                if group not in ("ATOM", "HETATM"):
                    continue
                if "_atom_site.pdbx_PDB_model_num" in col_idx:
                    mnum = row[col_idx["_atom_site.pdbx_PDB_model_num"]]
                    if first_model is None:
                        first_model = mnum
                    elif mnum != first_model:
                        continue
                resname = (
                    row[col_idx["_atom_site.label_comp_id"]]
                    if "_atom_site.label_comp_id" in col_idx
                    else row[col_idx.get("_atom_site.auth_comp_id", -1)]
                    if "_atom_site.auth_comp_id" in col_idx
                    else ""
                ).strip().upper()
                if group == "HETATM" and resname not in _HETATM_PROTEIN_RESNAMES:
                    continue
                if resname not in _AA3_CANONICAL:
                    continue
                alt_raw = row[col_idx["_atom_site.label_alt_id"]] if "_atom_site.label_alt_id" in col_idx else "."
                alt_rank = _altloc_rank("" if alt_raw in (".", "?") else alt_raw)
                if alt_rank is None:
                    continue
                atom_name = (
                    row[col_idx["_atom_site.label_atom_id"]]
                    if "_atom_site.label_atom_id" in col_idx
                    else row[col_idx.get("_atom_site.auth_atom_id", -1)]
                    if "_atom_site.auth_atom_id" in col_idx
                    else ""
                ).strip()
                elem_raw = row[col_idx["_atom_site.type_symbol"]] if "_atom_site.type_symbol" in col_idx else ""
                if not atom_name or _is_hydrogen(atom_name, elem_raw):
                    continue
                try:
                    x = float(row[col_idx["_atom_site.Cartn_x"]])
                    y = float(row[col_idx["_atom_site.Cartn_y"]])
                    z = float(row[col_idx["_atom_site.Cartn_z"]])
                except (KeyError, ValueError):
                    continue
                if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
                    continue

                chain_id = ""
                for ck in ("_atom_site.auth_asym_id", "_atom_site.label_asym_id"):
                    if ck in col_idx and row[col_idx[ck]] not in (".", "?"):
                        chain_id = row[col_idx[ck]].strip()
                        break
                chain_id = chain_id or "A"

                seq_raw = ""
                for sk in ("_atom_site.auth_seq_id", "_atom_site.label_seq_id"):
                    if sk in col_idx and row[col_idx[sk]] not in (".", "?"):
                        seq_raw = row[col_idx[sk]].strip()
                        break
                icode_raw = row[col_idx["_atom_site.pdbx_PDB_ins_code"]] if "_atom_site.pdbx_PDB_ins_code" in col_idx else ""
                icode = "" if icode_raw in (".", "?") else icode_raw.strip()
                try:
                    resseq = int(seq_raw)
                except ValueError:
                    resseq = len(chain_res_order.get(chain_id, ())) + 1
                try:
                    occ = float(row[col_idx["_atom_site.occupancy"]]) if "_atom_site.occupancy" in col_idx else 1.0
                except ValueError:
                    occ = 1.0
                try:
                    bfac = float(row[col_idx["_atom_site.B_iso_or_equiv"]]) if "_atom_site.B_iso_or_equiv" in col_idx else 0.0
                except ValueError:
                    bfac = 0.0

                _add_parsed_atom(
                    chain_order,
                    chain_res_order,
                    chain_res_map,
                    chain_id=chain_id,
                    res_key=(seq_raw, icode),
                    resseq=resseq,
                    icode=icode,
                    resname=resname,
                    atom_name=atom_name,
                    alt_rank=alt_rank,
                    xyz=(x, y, z),
                    occ=occ,
                    bfac=bfac,
                    element=_infer_element(atom_name, elem_raw),
                )
        if buf:
            raise ValueError(
                f"Truncated _atom_site row in mmCIF {path.name} ({len(buf)}/{ncols} trailing tokens)"
            )
        if found_atom_site:
            break
    return _finalize_chains(chain_order, chain_res_order, chain_res_map)


def _parse_structure_chains(path: str | os.PathLike) -> list[_ChainData]:
    p = Path(path)
    if p.suffix.lower() in (".cif", ".mmcif"):
        return _parse_cif_chains(p)
    return _parse_pdb_chains(p)


def _parse_requested_chains(chains: str | Sequence[str] | None) -> list[str]:
    if chains is None:
        return []
    raw_items = re.split(r"[\s,;]+", chains.strip()) if isinstance(chains, str) else [str(c).strip() for c in chains]
    out: list[str] = []
    seen: set[str] = set()
    for item in raw_items:
        if item and item not in seen:
            out.append(item)
            seen.add(item)
    return out


def _extract_requested_target_chains(
    starting_pdb: str | os.PathLike,
    chains: str | Sequence[str] | None,
) -> list[_ChainData]:
    all_chains = _parse_structure_chains(starting_pdb)
    if not all_chains:
        raise ValueError(f"No standard protein chains found in structure: {starting_pdb}")
    requested = _parse_requested_chains(chains)
    if not requested:
        return all_chains
    by_id = {c.chain_id: c for c in all_chains}
    missing = [cid for cid in requested if cid not in by_id]
    if missing:
        avail = [c.chain_id for c in all_chains]
        raise ValueError(
            f"Requested target chain(s) {missing} not found in {starting_pdb}; available chains: {avail}"
        )
    return [by_id[cid] for cid in requested]


def _format_clean_target_template_pdb(
    chains_data: Sequence[_ChainData],
) -> tuple[list[str], str]:
    """Format normalized single-model heavy-atom template PDB with canonical 1-char chain IDs."""
    alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789abcdefghijklmnopqrstuvwxyz"
    used: set[str] = set()
    template_chain_ids: list[str] = []
    for ch in chains_data:
        if len(ch.chain_id) == 1 and ch.chain_id in alphabet and ch.chain_id not in used:
            cid = ch.chain_id
        else:
            cid = next((c for c in alphabet if c not in used), None)
            if cid is None:
                raise ValueError("Too many target chains for single-character PDB template chain IDs")
        used.add(cid)
        template_chain_ids.append(cid)

    lines: list[str] = []
    serial = 1
    for ch, out_cid in zip(chains_data, template_chain_ids):
        for res_idx, res in enumerate(ch.residues, start=1):
            for atom_name, (_rank, (x, y, z), occ, bfac, elem) in res.atoms.items():
                aname = f" {atom_name:<3s}" if len(atom_name) < 4 else atom_name[:4]
                lines.append(
                    f"ATOM  {serial % 100000:5d} {aname:4s} {res.resname:>3s} {out_cid:1s}"
                    f"{res_idx % 10000:4d}    {x:8.3f}{y:8.3f}{z:8.3f}"
                    f"{occ:6.2f}{bfac:6.2f}          {elem:>2s}\n"
                )
                serial += 1
        lines.append(f"TER   {serial % 100000:5d}      {ch.residues[-1].resname:>3s} {out_cid:1s}\n")
        serial += 1
    lines.append("END\n")
    return template_chain_ids, "".join(lines)


def _write_clean_target_template_pdb(
    chains_data: Sequence[_ChainData],
    dest_path: Path,
) -> tuple[list[str], str]:
    """Write normalized single-model heavy-atom template PDB and return ``(chain_ids, sha256_16)``."""
    template_chain_ids, text = _format_clean_target_template_pdb(chains_data)
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    with _campaign_state._atomic_write_file(dest_path, newline="") as stream:
        stream.write(text)
    return template_chain_ids, hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


# ---------------------------------------------------------------------------
# Pure-stdlib ColabFold MMseqs2 HTTP client (zero GPU load, bounded timeout)
# ---------------------------------------------------------------------------

def _extract_a3m_query_block(contents: str, query_id: int = 101) -> str:
    text = contents.replace("\r", "")
    prefix = f">{query_id}"
    for raw_block in text.split("\0"):
        trimmed = raw_block.strip()
        if trimmed.startswith(prefix) and (
            len(trimmed) == len(prefix) or trimmed[len(prefix)].isspace()
        ):
            return trimmed
    raise RuntimeError(f"MMseqs2 result archive missing >{query_id} query block")


def _http_request_with_retries(
    url: str,
    *,
    form_data: dict[str, str] | None = None,
    deadline: float,
    check_cancelled: Callable[[], bool] | None = None,
    label: str = "MMseqs2 request",
) -> bytes:
    encoded = urllib.parse.urlencode(form_data).encode("utf-8") if form_data is not None else None
    headers = {"User-Agent": _COLABFOLD_USER_AGENT}
    if encoded is not None:
        headers["Content-Type"] = "application/x-www-form-urlencoded;charset=UTF-8"

    host = (urllib.parse.urlsplit(url).hostname or "").lower()
    opener = (
        urllib.request.build_opener(urllib.request.ProxyHandler({}))
        if host in ("127.0.0.1", "localhost", "::1")
        else None
    )

    last_err = f"{label} failed"
    for attempt in range(5):
        if check_cancelled is not None and check_cancelled():
            raise InterruptedError(f"{label} cancelled")
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            raise TimeoutError(f"{label} timed out")
        req = urllib.request.Request(url, data=encoded, headers=headers)
        try:
            ctx = (
                opener.open(req, timeout=min(60.0, max(1.0, remaining)))
                if opener is not None
                else urllib.request.urlopen(req, timeout=min(60.0, max(1.0, remaining)))
            )
            with ctx as resp:
                status = getattr(resp, "status", 200)
                body = resp.read()
            if 200 <= status < 300:
                return body
            last_err = f"{label} failed: HTTP {status}"
            if status not in (429, 500, 502, 503, 504):
                break
        except urllib.error.HTTPError as exc:
            last_err = f"{label} failed: HTTP {exc.code}"
            if exc.code not in (429, 500, 502, 503, 504):
                break
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = f"{label} failed: {exc}"
        backoff = min(0.5 * (2 ** attempt), max(0.0, deadline - time.monotonic()))
        if backoff > 0:
            time.sleep(backoff)
    raise RuntimeError(last_err)


def _a3m_first_sequence(block: str) -> str:
    lines = [ln.strip() for ln in block.splitlines() if ln.strip()]
    if len(lines) < 2 or not lines[0].startswith(">"):
        return ""
    seq_parts: list[str] = []
    for ln in lines[1:]:
        if ln.startswith(">"):
            break
        seq_parts.append(ln)
    return re.sub(r"[a-z-]", "", "".join(seq_parts)).upper()


def _strip_leading_fasta_record(block: str) -> str:
    lines = block.splitlines()
    for i in range(1, len(lines)):
        if lines[i].startswith(">"):
            return "\n".join(lines[i:]).strip()
    return ""


def fetch_colabfold_msas_http(
    sequences: Sequence[str],
    *,
    msa_server: str | None = None,
    timeout_seconds: float | None = None,
    check_cancelled: Callable[[], bool] | None = None,
) -> dict[str, str]:
    """Fetch unpaired A3Ms for one or more unique target chains in a single batched MMseqs2 ticket.

    Pure stdlib HTTP (zero GPU load). Supports standard ColabFold servers (UniRef + env DB)
    as well as UniRef-only or custom-named environmental A3M servers.
    """
    unique_seqs: list[str] = []
    seen: set[str] = set()
    for raw_seq in sequences:
        seq = re.sub(r"\s+", "", raw_seq).upper()
        if not seq or any(ch not in "ARNDCQEGHILKMFPSTWYVX" for ch in seq):
            raise ValueError(f"Invalid protein sequence for MSA search: {raw_seq!r}")
        if seq not in seen:
            seen.add(seq)
            unique_seqs.append(seq)
    if not unique_seqs:
        return {}

    ordered_queries = [(101 + idx, seq) for idx, seq in enumerate(unique_seqs)]
    query_fasta = "".join(f">{qid}\n{seq}\n" for qid, seq in ordered_queries)

    base = (msa_server or DEFAULT_COLABFOLD_MSA_SERVER).rstrip("/") + "/"
    timeout_s = (
        float(timeout_seconds)
        if timeout_seconds is not None
        else _effective_timeout("BINDCRAFT_MOL1_MSA_TIMEOUT_SECONDS", DEFAULT_MOL1_MSA_TIMEOUT_SECONDS)
    )
    deadline = time.monotonic() + max(5.0, timeout_s)

    def _sleep_poll() -> None:
        wait = min(5.0 + random.random() * 4.0, max(0.0, deadline - time.monotonic()))
        end = time.monotonic() + wait
        while time.monotonic() < end:
            if check_cancelled is not None and check_cancelled():
                raise InterruptedError("MMseqs2 MSA search cancelled")
            time.sleep(min(0.25, max(0.0, end - time.monotonic())))

    ticket = ""
    status = "UNKNOWN"
    while not ticket:
        if time.monotonic() >= deadline:
            raise TimeoutError(f"ColabFold MSA submission timed out after {timeout_s:.0f}s")
        raw = _http_request_with_retries(
            f"{base}ticket/msa",
            form_data={"q": query_fasta, "mode": "env"},
            deadline=deadline,
            check_cancelled=check_cancelled,
            label="MMseqs2 submission",
        )
        payload = json.loads(raw.decode("utf-8", errors="replace"))
        status = str(payload.get("status") or "ERROR").upper()
        ticket = str(payload.get("id") or "")
        if status in ("UNKNOWN", "RATELIMIT"):
            ticket = ""
            _sleep_poll()
            continue
        if status in ("ERROR", "MAINTENANCE") or not ticket:
            raise RuntimeError(f"MMseqs2 submission returned status={status!r}")

    while status in ("UNKNOWN", "PENDING", "RUNNING", "RATELIMIT"):
        if time.monotonic() >= deadline:
            raise TimeoutError(f"ColabFold MSA search timed out after {timeout_s:.0f}s (status={status})")
        _sleep_poll()
        raw = _http_request_with_retries(
            f"{base}ticket/{ticket}",
            deadline=deadline,
            check_cancelled=check_cancelled,
            label="MMseqs2 status",
        )
        payload = json.loads(raw.decode("utf-8", errors="replace"))
        status = str(payload.get("status") or "ERROR").upper()

    if status != "COMPLETE":
        raise RuntimeError(f"MMseqs2 search ended with status={status!r}")

    archive_bytes = _http_request_with_retries(
        f"{base}result/download/{ticket}",
        deadline=deadline,
        check_cancelled=check_cancelled,
        label="MMseqs2 result download",
    )
    try:
        tar_bytes = gzip.decompress(archive_bytes)
    except OSError:
        tar_bytes = archive_bytes

    uniref_text: str | None = None
    env_texts: list[tuple[str, str]] = []
    with tarfile.open(fileobj=io.BytesIO(tar_bytes), mode="r:*") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            bname = os.path.basename(member.name)
            bname_lower = bname.lower()
            if bname_lower == "uniref.a3m":
                fh = tf.extractfile(member)
                if fh is not None:
                    uniref_text = fh.read().decode("utf-8", errors="replace")
            elif bname_lower.endswith(".a3m") and (
                bname_lower == "env.a3m"
                or "bfd" in bname_lower
                or "mgnify" in bname_lower
                or "envdb" in bname_lower
            ):
                fh = tf.extractfile(member)
                if fh is not None:
                    env_texts.append((bname, fh.read().decode("utf-8", errors="replace")))

    if uniref_text is None:
        raise RuntimeError("MMseqs2 result archive missing uniref.a3m")
    env_texts.sort(key=lambda item: item[0])

    out: dict[str, str] = {}
    for qid, seq in ordered_queries:
        uniref_block = _extract_a3m_query_block(uniref_text, qid)
        if _a3m_first_sequence(uniref_block) != seq:
            raise RuntimeError("MMseqs2 returned an A3M whose query sequence does not match target chain")
        parts = [uniref_block]
        for _bname, env_text in env_texts:
            try:
                env_block = _extract_a3m_query_block(env_text, qid)
            except RuntimeError:
                continue
            if _a3m_first_sequence(env_block) != seq:
                raise RuntimeError("MMseqs2 returned an environmental A3M whose query sequence does not match target chain")
            env_hits = _strip_leading_fasta_record(env_block)
            if env_hits:
                parts.append(env_hits)
        out[seq] = "\n".join(parts) + "\n"
    return out


def fetch_colabfold_msa_http(
    sequence: str,
    *,
    msa_server: str | None = None,
    timeout_seconds: float | None = None,
    check_cancelled: Callable[[], bool] | None = None,
) -> str:
    """Fetch a single-chain unpaired A3M from the ColabFold MMseqs2 API using pure stdlib HTTP."""
    seq = re.sub(r"\s+", "", sequence).upper()
    return fetch_colabfold_msas_http(
        [seq],
        msa_server=msa_server,
        timeout_seconds=timeout_seconds,
        check_cancelled=check_cancelled,
    )[seq]


# ---------------------------------------------------------------------------
# Target manifest preparation & prediction provenance hash
# ---------------------------------------------------------------------------

def load_mol1_manifest(design_path: str | os.PathLike) -> dict | None:
    """Read ``Mol1/target_manifest.json`` without mutating disk, or return ``None``."""
    mpath = Path(design_path) / MOL1_DIRNAME / MOL1_MANIFEST_FILENAME
    if not _campaign_state._is_valid_regular_file(mpath):
        return None
    try:
        data = json.loads(mpath.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except (OSError, ValueError):
        return None


def _active_mol1_engine_tag(config: Mol1Config | None = None) -> str:
    """Return engine discriminator for TPU Mol-1 so CUDA/Metal and TPU fold caches never mix."""
    if not _design_workers._tpu_active():
        return ""
    return "tpu_mol1_jax_v1"


def _mol1_weights_already_cached(weights_dir: str | None = None) -> bool:
    """Return True when the local Mol-1 weight bundle is already present and non-trivial."""
    raw = str(weights_dir or os.environ.get("LOCALFOLD_WEIGHTS_DIR") or "").strip()
    base = Path(os.path.expanduser(raw)) if raw else (Path.home() / ".cache" / "localfold")
    candidates = [
        base,
        base / "mol1.int8.bin.zst",
        base / "af3am-mol1" / "mol1.int8.bin.zst",
        base / "mol1.bin.zst",
        base / "af3am-mol1" / "mol1.bin.zst",
    ]
    for cand in candidates:
        try:
            if cand.is_file() and cand.stat().st_size >= 100 * 1024 * 1024:
                return True
        except OSError:
            continue
    return False


def compute_mol1_prediction_hash(
    *,
    target_seqs: Sequence[str],
    config: Mol1Config,
    template_sha256: str = "",
    template_chain_ids: Sequence[str] = (),
    msa_sha256: Sequence[str] = (),
    engine: str = "",
) -> str:
    """Portable fold cache key (schema v3: independent of local paths, GPU, or binary build)."""
    target_content = {
        "template_chain_ids": list(template_chain_ids) if config.use_template else [],
        "template_sha256": template_sha256 if config.use_template else "",
        "msa_sha256": list(msa_sha256) if config.use_msa else [],
    }
    target_digest = hashlib.sha256(
        json.dumps(target_content, sort_keys=True).encode("utf-8")
    ).hexdigest()[:16]
    payload: dict[str, object] = {
        "schema": 3,
        "model": "mol1",
        "target_seqs": list(target_seqs),
        "use_template": bool(config.use_template),
        "use_msa": bool(config.use_msa),
        "target_content_digest": target_digest,
        "recycles": int(config.recycles),
        "samples": int(config.samples),
        "steps": int(config.steps),
        "seed": int(config.seed),
        "no_fp8": bool(config.no_fp8),
    }
    if engine:
        payload["engine"] = str(engine)
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()[:16]


def _compute_legacy_v2_prediction_hash(
    *,
    target_seqs: Sequence[str],
    config: Mol1Config,
    template_sha256: str = "",
    msa_sha256: Sequence[str] = (),
    cf_af3_fingerprint: str = "",
) -> str:
    """Reconstruct v2.4-v2.6 cache key from a prior manifest's ``cf_af3_fingerprint``."""
    payload = {
        "schema": 2,
        "target_seqs": list(target_seqs),
        "use_template": bool(config.use_template),
        "template_sha256": template_sha256 if config.use_template else "",
        "use_msa": bool(config.use_msa),
        "msa_sha256": list(msa_sha256) if config.use_msa else [],
        "recycles": int(config.recycles),
        "samples": int(config.samples),
        "steps": int(config.steps),
        "seed": int(config.seed),
        "no_fp8": bool(config.no_fp8),
        "cf_af3_fingerprint": str(cf_af3_fingerprint or ""),
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()[:16]


def prepare_mol1_target(
    design_path: str | os.PathLike,
    starting_pdb: str | os.PathLike | None,
    chains: str | Sequence[str] | None,
    config: Mol1Config,
    *,
    cf_af3_bin: str | None = None,
    fetch_msa: bool = True,
    allow_write: bool = True,
    fetch_msa_fn: Callable[[str, str | None], str] | None = None,
    check_cancelled: Callable[[], bool] | None = None,
) -> dict:
    """Prepare normalized target template, cached target-only MSAs, and ``target_manifest.json``.

    Never mutates disk when ``allow_write=False``. When ``allow_write=True``, always refreshes
    the template and manifest from current inputs (fetching MSAs only when ``fetch_msa=True``
    and cached A3Ms are missing or invalid).
    """
    del cf_af3_bin  # Fold cache identity is portable across cf-af3 builds.
    root = _abs_path(design_path)
    mol1_dir = root / MOL1_DIRNAME
    manifest_path = mol1_dir / MOL1_MANIFEST_FILENAME
    template_path = mol1_dir / MOL1_TEMPLATE_RELPATH
    msas_dir = mol1_dir / MOL1_MSAS_SUBDIR
    requested_chains = _parse_requested_chains(chains)
    server_display = sanitize_url_for_display(config.msa_server)

    existing = load_mol1_manifest(root)
    old_v2_fp = (
        str(existing.get("cf_af3_fingerprint") or existing.get("legacy_cf_af3_fingerprint") or "")
        if isinstance(existing, dict)
        and (
            existing.get("schema_version") == 2
            or "cf_af3_fingerprint" in existing
            or "legacy_cf_af3_fingerprint" in existing
        )
        else None
    )

    # Parse target structure if available; otherwise reuse cached manifest if chains match.
    chains_data: list[_ChainData] | None = None
    if starting_pdb is not None and Path(os.path.expanduser(str(starting_pdb))).is_file():
        chains_data = _extract_requested_target_chains(Path(os.path.expanduser(str(starting_pdb))), chains)
        target_chains = [c.chain_id for c in chains_data]
        target_seqs = [c.sequence for c in chains_data]
    elif existing is not None and template_path.is_file():
        cached_chains = list(existing.get("target_chains") or [])
        if requested_chains and cached_chains != requested_chains:
            raise ValueError(
                f"Requested chains {requested_chains} do not match cached manifest chains {cached_chains} "
                "and starting_pdb is unavailable."
            )
        target_chains = cached_chains
        target_seqs = list(existing.get("target_seqs") or [])
    else:
        raise FileNotFoundError(
            f"Cannot prepare Mol-1 target: starting_pdb is missing ({starting_pdb!r}) "
            f"and no cached manifest exists at {manifest_path}."
        )

    existing_msa_files = list((existing or {}).get("msa_files") or [])
    existing_server = str((existing or {}).get("msa_server_display") or "")
    existing_seqs = list((existing or {}).get("target_seqs") or [])
    msa_files_valid = (
        existing is not None
        and existing_seqs == target_seqs
        and len(existing_msa_files) == len(target_seqs)
        and (not config.use_msa or existing_server == server_display)
        and all(
            (not config.use_msa)
            or (len(seq) < DEFAULT_MOL1_MSA_MIN_CHAIN_LEN and rel == "")
            or (bool(rel) and (mol1_dir / rel).is_file() and (mol1_dir / rel).stat().st_size > 0)
            for seq, rel in zip(target_seqs, existing_msa_files)
        )
    )

    def _legacy_hash_if_applicable(tmpl_sha: str, msa_shas_list: Sequence[str]) -> str:
        if old_v2_fp is None or _active_mol1_engine_tag(config):
            return ""
        return _compute_legacy_v2_prediction_hash(
            target_seqs=target_seqs,
            config=config,
            template_sha256=tmpl_sha,
            msa_sha256=msa_shas_list,
            cf_af3_fingerprint=old_v2_fp,
        )

    if not allow_write:
        if chains_data is not None:
            ro_chain_ids, ro_text = _format_clean_target_template_pdb(chains_data)
            tmpl_sha = hashlib.sha256(ro_text.encode("utf-8")).hexdigest()[:16] if config.use_template else ""
        else:
            ro_chain_ids = list((existing or {}).get("template_chain_ids") or target_chains)
            tmpl_sha = _sha256_file(template_path)[:16] if (config.use_template and template_path.is_file()) else ""
        if config.use_msa:
            if msa_files_valid:
                rels = list(existing_msa_files)
                shas = [_sha256_file(mol1_dir / rel)[:16] if rel else "" for rel in rels]
            else:
                rels = [""] * len(target_seqs)
                shas = ["__missing_msa__"] * len(target_seqs)
        else:
            rels = [""] * len(target_seqs)
            shas = []
        out = dict(existing or {})
        out["target_chains"] = target_chains
        out["template_chain_ids"] = ro_chain_ids
        out["target_seqs"] = target_seqs
        out["msa_files"] = rels
        if config.use_template:
            resolved_spec = _resolve_template_spec(root, out)
            if resolved_spec:
                out["template_spec"] = resolved_spec
        out["prediction_hash"] = compute_mol1_prediction_hash(
            target_seqs=target_seqs,
            config=config,
            template_sha256=tmpl_sha,
            template_chain_ids=ro_chain_ids,
            msa_sha256=shas,
            engine=_active_mol1_engine_tag(config),
        )
        legacy_h = _legacy_hash_if_applicable(tmpl_sha, shas)
        if legacy_h:
            out["legacy_v2_prediction_hash"] = legacy_h
        return out

    # Write or keep normalized template PDB.
    mol1_dir.mkdir(parents=True, exist_ok=True)
    if chains_data is not None:
        template_chain_ids, template_sha = _write_clean_target_template_pdb(chains_data, template_path)
    else:
        template_chain_ids = list((existing or {}).get("template_chain_ids") or target_chains)
        template_sha = _sha256_file(template_path)[:16] if template_path.is_file() else ""

    template_spec = "+".join(
        f"{template_path}:{cid}@{idx}" for idx, cid in enumerate(template_chain_ids)
    )

    # Resolve target-only MSAs (cached per unique sequence >= 15 aa; short chains single-seq).
    msa_files: list[str] = [""] * len(target_seqs)
    msa_shas: list[str] = [""] * len(target_seqs)
    if config.use_msa:
        if msa_files_valid:
            msa_files = list(existing_msa_files)
            msa_shas = [
                _sha256_file(mol1_dir / rel)[:16] if rel else ""
                for rel in msa_files
            ]
        elif fetch_msa:
            msas_dir.mkdir(parents=True, exist_ok=True)
            eligible: list[tuple[int, str, str]] = []
            seen_seqs: set[str] = set()
            for idx, (cid, seq) in enumerate(zip(target_chains, target_seqs)):
                if len(seq) < DEFAULT_MOL1_MSA_MIN_CHAIN_LEN or seq in seen_seqs:
                    continue
                seen_seqs.add(seq)
                eligible.append((idx, cid, seq))
            staged_by_seq: dict[str, tuple[Path, str]] = {}
            dest_by_seq: dict[str, str] = {}
            try:
                if eligible:
                    if fetch_msa_fn is not None:
                        fetched_by_seq = {}
                        for _idx, cid, seq in eligible:
                            print(
                                f"Mol-1: fetching cached target MSA for chain {cid} ({len(seq)} aa) "
                                f"from {server_display}...",
                                flush=True,
                            )
                            fetched_by_seq[seq] = fetch_msa_fn(seq, config.msa_server)
                    else:
                        chain_desc = ", ".join(f"{cid} ({len(seq)} aa)" for _idx, cid, seq in eligible)
                        print(
                            f"Mol-1: fetching cached target MSA for chain(s) {chain_desc} "
                            f"from {server_display}...",
                            flush=True,
                        )
                        fetched_by_seq = fetch_colabfold_msas_http(
                            [seq for _idx, _cid, seq in eligible],
                            msa_server=config.msa_server,
                            check_cancelled=check_cancelled,
                        )
                    for first_idx, cid, seq in eligible:
                        a3m_text = fetched_by_seq.get(seq, "")
                        if not a3m_text or not a3m_text.strip().startswith(">"):
                            raise RuntimeError(f"Empty or invalid A3M returned for target chain {cid}")
                        fname = f"chain_{first_idx:02d}_{_sanitize_token(cid)}.a3m"
                        rel = f"{MOL1_MSAS_SUBDIR}/{fname}"
                        tmp_a3m = msas_dir / f".{fname}.{uuid.uuid4().hex[:8]}.tmp"
                        tmp_a3m.write_text(a3m_text, encoding="utf-8")
                        digest = _sha256_file(tmp_a3m)[:16]
                        staged_by_seq[seq] = (tmp_a3m, digest)
                        dest_by_seq[seq] = rel
                    for idx, seq in enumerate(target_seqs):
                        if seq in dest_by_seq:
                            msa_files[idx] = dest_by_seq[seq]
                            msa_shas[idx] = staged_by_seq[seq][1]
                    # Commit all staged A3Ms atomically only after every eligible chain succeeded.
                    for seq, (tmp_path, _digest) in staged_by_seq.items():
                        os.replace(tmp_path, mol1_dir / dest_by_seq[seq])
            except BaseException:
                for tmp_path, _digest in staged_by_seq.values():
                    tmp_path.unlink(missing_ok=True)
                raise

    pred_hash = compute_mol1_prediction_hash(
        target_seqs=target_seqs,
        config=config,
        template_sha256=template_sha,
        template_chain_ids=template_chain_ids,
        msa_sha256=msa_shas,
        engine=_active_mol1_engine_tag(config),
    )
    legacy_h = _legacy_hash_if_applicable(template_sha, msa_shas)

    manifest = {
        "schema_version": 3,
        "updated_at": _utc_now(),
        "starting_pdb": str(starting_pdb) if starting_pdb is not None else (existing or {}).get("starting_pdb"),
        "target_chains": target_chains,
        "template_chain_ids": template_chain_ids,
        "target_seqs": target_seqs,
        "template_relpath": MOL1_TEMPLATE_RELPATH,
        "template_spec": template_spec,
        "template_sha256": template_sha,
        "use_template": bool(config.use_template),
        "use_msa": bool(config.use_msa),
        "msa_server_display": server_display if config.use_msa else "",
        "msa_files": msa_files,
        "msa_sha256": msa_shas,
        "recycles": int(config.recycles),
        "samples": int(config.samples),
        "steps": int(config.steps),
        "seed": int(config.seed),
        "no_fp8": bool(config.no_fp8),
        "max_rmsd": float(_effective_max_rmsd(config)),
        "pose_gate": bool(config.pose_gate),
        "prediction_hash": pred_hash,
    }
    if old_v2_fp is not None:
        manifest["legacy_cf_af3_fingerprint"] = old_v2_fp
    _campaign_state.atomic_write_json(manifest_path, manifest)
    if legacy_h:
        manifest["legacy_v2_prediction_hash"] = legacy_h
    return manifest


# ---------------------------------------------------------------------------
# Horn unit-quaternion rigid-body superposition + homomer pose RMSD
# ---------------------------------------------------------------------------

def _jacobi_largest_eigenvector_4x4(mat: list[list[float]]) -> list[float]:
    """Return unit eigenvector of the largest eigenvalue of a symmetric 4x4 matrix."""
    a = [list(row) for row in mat]
    v = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for _ in range(50):
        p, q, max_val = 0, 1, 0.0
        for i in range(4):
            for j in range(i + 1, 4):
                if abs(a[i][j]) > max_val:
                    max_val, p, q = abs(a[i][j]), i, j
        if max_val < 1e-13:
            break
        diff = a[q][q] - a[p][p]
        if abs(diff) < 1e-15:
            theta = math.pi / 4.0 if a[p][q] >= 0.0 else -math.pi / 4.0
        else:
            theta = 0.5 * math.atan2(2.0 * a[p][q], diff)
        c, s = math.cos(theta), math.sin(theta)
        app, aqq, apq = a[p][p], a[q][q], a[p][q]
        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        a[p][q] = a[q][p] = 0.0
        for r in range(4):
            if r != p and r != q:
                arp, arq = a[r][p], a[r][q]
                a[r][p] = a[p][r] = c * arp - s * arq
                a[r][q] = a[q][r] = s * arp + c * arq
        for r in range(4):
            vrp, vrq = v[r][p], v[r][q]
            v[r][p] = c * vrp - s * vrq
            v[r][q] = s * vrp + c * vrq
    best_col = max(range(4), key=lambda k: a[k][k])
    vec = [v[r][best_col] for r in range(4)]
    norm = math.sqrt(sum(x * x for x in vec))
    return [x / norm for x in vec] if norm > 0 else [1.0, 0.0, 0.0, 0.0]


def _horn_rigid_transform(
    mobile: Sequence[tuple[float, float, float]],
    reference: Sequence[tuple[float, float, float]],
) -> tuple[list[list[float]], tuple[float, float, float]]:
    """Optimal proper rotation ``R`` and translation ``t`` minimizing ``||R*m + t - r||^2``."""
    n = len(mobile)
    if n < 3 or n != len(reference):
        raise ValueError(f"Need >=3 paired points for Horn superposition, got {n} vs {len(reference)}")
    cm = tuple(sum(p[i] for p in mobile) / n for i in range(3))
    cr = tuple(sum(p[i] for p in reference) / n for i in range(3))
    s = [[0.0] * 3 for _ in range(3)]
    for mp, rp in zip(mobile, reference):
        mx, my, mz = mp[0] - cm[0], mp[1] - cm[1], mp[2] - cm[2]
        rx, ry, rz = rp[0] - cr[0], rp[1] - cr[1], rp[2] - cr[2]
        s[0][0] += mx * rx; s[0][1] += mx * ry; s[0][2] += mx * rz
        s[1][0] += my * rx; s[1][1] += my * ry; s[1][2] += my * rz
        s[2][0] += mz * rx; s[2][1] += mz * ry; s[2][2] += mz * rz
    sxx, sxy, sxz = s[0]
    syx, syy, syz = s[1]
    szx, szy, szz = s[2]
    nmat = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ]
    w, x, y, z = _jacobi_largest_eigenvector_4x4(nmat)
    rot = [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
        [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
        [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
    ]
    t = tuple(cr[i] - sum(rot[i][j] * cm[j] for j in range(3)) for i in range(3))
    return rot, (t[0], t[1], t[2])


def _apply_rmsd(
    mobile: Sequence[tuple[float, float, float]],
    reference: Sequence[tuple[float, float, float]],
    rot: list[list[float]],
    trans: tuple[float, float, float],
) -> float:
    sq = 0.0
    for mp, rp in zip(mobile, reference):
        px = rot[0][0] * mp[0] + rot[0][1] * mp[1] + rot[0][2] * mp[2] + trans[0]
        py = rot[1][0] * mp[0] + rot[1][1] * mp[1] + rot[1][2] * mp[2] + trans[1]
        pz = rot[2][0] * mp[0] + rot[2][1] * mp[1] + rot[2][2] * mp[2] + trans[2]
        dx, dy, dz = px - rp[0], py - rp[1], pz - rp[2]
        sq += dx * dx + dy * dy + dz * dz
    return math.sqrt(sq / len(mobile))


def _jacobi_eigen_3x3(
    mat: Sequence[Sequence[float]],
) -> tuple[list[float], list[tuple[float, float, float]]]:
    """Return ``(evals_desc, evecs_cols)`` of a symmetric 3x3 matrix via Jacobi rotations."""
    a = [[float(mat[r][c]) for c in range(3)] for r in range(3)]
    v = [[1.0 if r == c else 0.0 for c in range(3)] for r in range(3)]
    scale = max(1.0, abs(a[0][0]) + abs(a[1][1]) + abs(a[2][2]))
    tol = 1e-15 * scale
    for _ in range(50):
        p, q, max_val = 0, 1, 0.0
        for i in range(3):
            for j in range(i + 1, 3):
                val = abs(a[i][j])
                if val > max_val:
                    max_val, p, q = val, i, j
        if max_val <= tol:
            break
        diff = a[q][q] - a[p][p]
        if abs(diff) <= 1e-30:
            theta = math.pi / 4.0 if a[p][q] >= 0.0 else -math.pi / 4.0
        else:
            theta = 0.5 * math.atan2(2.0 * a[p][q], diff)
        c, s = math.cos(theta), math.sin(theta)
        app, aqq, apq = a[p][p], a[q][q], a[p][q]
        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        a[p][q] = a[q][p] = 0.0
        for r in range(3):
            if r != p and r != q:
                arp, arq = a[r][p], a[r][q]
                a[r][p] = a[p][r] = c * arp - s * arq
                a[r][q] = a[q][r] = s * arp + c * arq
        for r in range(3):
            vrp, vrq = v[r][p], v[r][q]
            v[r][p] = c * vrp - s * vrq
            v[r][q] = s * vrp + c * vrq
    order = sorted(range(3), key=lambda k: a[k][k], reverse=True)
    evals = [a[k][k] for k in order]
    evecs: list[tuple[float, float, float]] = []
    for k in order:
        vx, vy, vz = v[0][k], v[1][k], v[2][k]
        norm = math.sqrt(vx * vx + vy * vy + vz * vz)
        if norm > 0.0:
            evecs.append((vx / norm, vy / norm, vz / norm))
        else:
            evecs.append((1.0 if k == 0 else 0.0, 1.0 if k == 1 else 0.0, 1.0 if k == 2 else 0.0))
    return evals, evecs


def _cross3(a: tuple[float, float, float], b: tuple[float, float, float]) -> tuple[float, float, float]:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _kabsch_align_checked(
    mobile: Sequence[tuple[float, float, float]],
    reference: Sequence[tuple[float, float, float]],
    *,
    min_plane_rms: float = 1e-2,
    min_cov_sv: float = 1e-4,
) -> tuple[list[list[float]], tuple[float, float, float]] | None:
    """Nondegenerate proper rigid superposition returning ``None`` for collinear/collapsed/reflection-degenerate sets."""
    n = len(mobile)
    if n < 3 or n != len(reference):
        return None
    sx_m = sy_m = sz_m = 0.0
    sx_r = sy_r = sz_r = 0.0
    for mp, rp in zip(mobile, reference):
        mx, my, mz = mp
        rx, ry, rz = rp
        if not (
            math.isfinite(mx) and math.isfinite(my) and math.isfinite(mz)
            and math.isfinite(rx) and math.isfinite(ry) and math.isfinite(rz)
        ):
            return None
        sx_m += mx; sy_m += my; sz_m += mz
        sx_r += rx; sy_r += ry; sz_r += rz
    inv_n = 1.0 / n
    cm = (sx_m * inv_n, sy_m * inv_n, sz_m * inv_n)
    cr = (sx_r * inv_n, sy_r * inv_n, sz_r * inv_n)

    gp = [[0.0] * 3 for _ in range(3)]
    gq = [[0.0] * 3 for _ in range(3)]
    cov = [[0.0] * 3 for _ in range(3)]
    for mp, rp in zip(mobile, reference):
        px, py, pz = mp[0] - cm[0], mp[1] - cm[1], mp[2] - cm[2]
        qx, qy, qz = rp[0] - cr[0], rp[1] - cr[1], rp[2] - cr[2]
        gp[0][0] += px * px; gp[0][1] += px * py; gp[0][2] += px * pz
        gp[1][1] += py * py; gp[1][2] += py * pz; gp[2][2] += pz * pz
        gq[0][0] += qx * qx; gq[0][1] += qx * qy; gq[0][2] += qx * qz
        gq[1][1] += qy * qy; gq[1][2] += qy * qz; gq[2][2] += qz * qz
        cov[0][0] += px * qx; cov[0][1] += px * qy; cov[0][2] += px * qz
        cov[1][0] += py * qx; cov[1][1] += py * qy; cov[1][2] += py * qz
        cov[2][0] += pz * qx; cov[2][1] += pz * qy; cov[2][2] += pz * qz

    gp[1][0] = gp[0][1]; gp[2][0] = gp[0][2]; gp[2][1] = gp[1][2]
    gq[1][0] = gq[0][1]; gq[2][0] = gq[0][2]; gq[2][1] = gq[1][2]
    for r in range(3):
        for c in range(3):
            gp[r][c] *= inv_n
            gq[r][c] *= inv_n

    evals_p, _ = _jacobi_eigen_3x3(gp)
    evals_q, _ = _jacobi_eigen_3x3(gq)
    sp1 = math.sqrt(max(0.0, evals_p[1]))
    sq1 = math.sqrt(max(0.0, evals_q[1]))
    if not (math.isfinite(sp1) and math.isfinite(sq1)) or sp1 < min_plane_rms or sq1 < min_plane_rms:
        return None

    # A = cov^T @ cov (symmetric PSD); eigenvectors are V columns of cov = U S V^T.
    ctc = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(i, 3):
            val = cov[0][i] * cov[0][j] + cov[1][i] * cov[1][j] + cov[2][i] * cov[2][j]
            ctc[i][j] = ctc[j][i] = val
    evals_c, v_cols = _jacobi_eigen_3x3(ctc)
    s0 = math.sqrt(max(0.0, evals_c[0]))
    s1 = math.sqrt(max(0.0, evals_c[1]))
    if not (math.isfinite(s0) and math.isfinite(s1)) or s1 < min_cov_sv:
        return None

    v0, v1 = v_cols[0], v_cols[1]
    v2_raw = _cross3(v0, v1)
    v2_norm = math.sqrt(v2_raw[0] ** 2 + v2_raw[1] ** 2 + v2_raw[2] ** 2)
    if v2_norm < 1e-12:
        return None
    v2 = (v2_raw[0] / v2_norm, v2_raw[1] / v2_norm, v2_raw[2] / v2_norm)

    def _matvec(m: Sequence[Sequence[float]], vec: tuple[float, float, float]) -> tuple[float, float, float]:
        return (
            m[0][0] * vec[0] + m[0][1] * vec[1] + m[0][2] * vec[2],
            m[1][0] * vec[0] + m[1][1] * vec[1] + m[1][2] * vec[2],
            m[2][0] * vec[0] + m[2][1] * vec[1] + m[2][2] * vec[2],
        )

    u0_raw = _matvec(cov, v0)
    u0_norm = math.sqrt(u0_raw[0] ** 2 + u0_raw[1] ** 2 + u0_raw[2] ** 2)
    if u0_norm < min_cov_sv:
        return None
    u0 = (u0_raw[0] / u0_norm, u0_raw[1] / u0_norm, u0_raw[2] / u0_norm)

    u1_raw = _matvec(cov, v1)
    proj = u0[0] * u1_raw[0] + u0[1] * u1_raw[1] + u0[2] * u1_raw[2]
    u1_orth = (u1_raw[0] - proj * u0[0], u1_raw[1] - proj * u0[1], u1_raw[2] - proj * u0[2])
    u1_norm = math.sqrt(u1_orth[0] ** 2 + u1_orth[1] ** 2 + u1_orth[2] ** 2)
    if u1_norm < 1e-12:
        return None
    u1 = (u1_orth[0] / u1_norm, u1_orth[1] / u1_norm, u1_orth[2] / u1_norm)

    u2_raw = _cross3(u0, u1)
    u2_norm = math.sqrt(u2_raw[0] ** 2 + u2_raw[1] ** 2 + u2_raw[2] ** 2)
    if u2_norm < 1e-12:
        return None
    u2 = (u2_raw[0] / u2_norm, u2_raw[1] / u2_norm, u2_raw[2] / u2_norm)

    cov_v2 = _matvec(cov, v2)
    s2_signed = u2[0] * cov_v2[0] + u2[1] * cov_v2[1] + u2[2] * cov_v2[2]
    if not math.isfinite(s2_signed):
        return None
    # Reject reflection-degenerate fits where det(R_raw) < 0 and s_cov[1] ~= s_cov[2].
    if s2_signed < 0.0 and (s1 - abs(s2_signed)) <= max(min_cov_sv, 1e-6 * s0):
        return None

    # Both U and V are right-handed orthonormal (det=+1), so R = V @ U^T is the exact
    # optimal proper rotation (det(R) = +1) maximizing tr(R @ cov) = s0 + s1 + s2_signed.
    rot = [
        [v0[r] * u0[c] + v1[r] * u1[c] + v2[r] * u2[c] for c in range(3)]
        for r in range(3)
    ]
    trans = (
        cr[0] - (rot[0][0] * cm[0] + rot[0][1] * cm[1] + rot[0][2] * cm[2]),
        cr[1] - (rot[1][0] * cm[0] + rot[1][1] * cm[1] + rot[1][2] * cm[2]),
        cr[2] - (rot[2][0] * cm[0] + rot[2][1] * cm[1] + rot[2][2] * cm[2]),
    )
    if not (
        all(math.isfinite(x) for row in rot for x in row)
        and all(math.isfinite(x) for x in trans)
    ):
        return None
    return rot, trans


def _linear_sum_assignment(cost: Sequence[Sequence[float]]) -> tuple[list[int], list[int]]:
    """Exact minimum-weight linear assignment (pure-stdlib Hungarian algorithm)."""
    n_rows = len(cost)
    if n_rows == 0:
        return [], []
    n_cols = len(cost[0])
    if n_cols == 0:
        return [], []
    transposed = n_rows > n_cols
    if transposed:
        mat = [[float(cost[r][c]) for r in range(n_rows)] for c in range(n_cols)]
        n, m = n_cols, n_rows
    else:
        mat = [[float(cost[r][c]) for c in range(n_cols)] for r in range(n_rows)]
        n, m = n_rows, n_cols

    u = [0.0] * (n + 1)
    v = [0.0] * (m + 1)
    p = [0] * (m + 1)
    way = [0] * (m + 1)
    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = [math.inf] * (m + 1)
        used = [False] * (m + 1)
        while True:
            used[j0] = True
            i0 = p[j0]
            delta = math.inf
            j1 = 0
            row_i0 = mat[i0 - 1]
            for j in range(1, m + 1):
                if not used[j]:
                    cur = row_i0[j - 1] - u[i0] - v[j]
                    if cur < minv[j]:
                        minv[j] = cur
                        way[j] = j0
                    if minv[j] < delta:
                        delta = minv[j]
                        j1 = j
            for j in range(m + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while True:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            if j0 == 0:
                break

    pairs: list[tuple[int, int]] = []
    for j in range(1, m + 1):
        if p[j] > 0:
            if transposed:
                pairs.append((j - 1, p[j] - 1))
            else:
                pairs.append((p[j] - 1, j - 1))
    pairs.sort()
    return [r for r, _ in pairs], [c for _, c in pairs]


@dataclass(frozen=True)
class Mol1PoseMetrics:
    """Unified epitope-aligned interface pose metrics + diagnostic global RMSD."""

    pose_rmsd: float | None = None
    ib_rmsd: float | None = None
    epitope_rmsd: float | None = None
    fnat: float | None = None
    contact_precision: float | None = None
    ref_contacts: int | None = None
    interface_supported: bool = False
    symmetry_unresolved: bool = False
    structure_error: str = ""
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True)
class _RefInterfaceCache:
    t_bb: list[tuple[tuple[float, float, float] | None, ...]]
    b_bb: list[tuple[tuple[float, float, float] | None, ...]]
    epitope_mask: list[bool]
    binder_mask: list[bool]
    ref_contacts: set[tuple[int, int]]
    contact_supported: bool


def _concat_chain_atoms(
    chains: Sequence[_ChainData],
) -> tuple[
    list[tuple[tuple[float, float, float] | None, ...]],
    list[tuple[tuple[float, float, float], int]],
    int,
    list[int],
]:
    bb_all: list[tuple[tuple[float, float, float] | None, ...]] = []
    heavy_all: list[tuple[tuple[float, float, float], int]] = []
    offsets: list[int] = []
    total_res = 0
    for ch in chains:
        offsets.append(total_res)
        bb_all.extend(ch.bb_coords)
        for xyz, local_idx in ch.heavy_atoms:
            heavy_all.append((xyz, local_idx + total_res))
        total_res += len(ch.residues)
    return bb_all, heavy_all, total_res, offsets


def _heavy_atom_interface_sets(
    t_heavy: Sequence[tuple[tuple[float, float, float], int]],
    b_heavy: Sequence[tuple[tuple[float, float, float], int]],
    n_t_res: int,
    n_b_res: int,
    *,
    epitope_cutoff: float = INTERFACE_EPITOPE_CUTOFF,
    binder_cutoff: float = INTERFACE_BINDER_CUTOFF,
    contact_cutoff: float = INTERFACE_CONTACT_CUTOFF,
) -> tuple[list[bool], list[bool], set[tuple[int, int]]]:
    """Compute reference epitope mask ``E``, binder interface mask ``B``, and ``<5 A`` residue contact pairs."""
    epitope_mask = [False] * n_t_res
    binder_mask = [False] * n_b_res
    contacts: set[tuple[int, int]] = set()
    if not t_heavy or not b_heavy:
        return epitope_mask, binder_mask, contacts

    max_cut = max(epitope_cutoff, binder_cutoff, contact_cutoff)
    cell = max_cut + 1e-5
    e2 = epitope_cutoff * epitope_cutoff
    b2 = binder_cutoff * binder_cutoff
    c2 = contact_cutoff * contact_cutoff
    floor = math.floor

    if len(b_heavy) <= len(t_heavy):
        bx_min = by_min = bz_min = math.inf
        bx_max = by_max = bz_max = -math.inf
        grid: dict[tuple[int, int, int], list[tuple[float, float, float, int]]] = {}
        for (x, y, z), bres in b_heavy:
            if x < bx_min: bx_min = x
            if x > bx_max: bx_max = x
            if y < by_min: by_min = y
            if y > by_max: by_max = y
            if z < bz_min: bz_min = z
            if z > bz_max: bz_max = z
            key = (floor(x / cell), floor(y / cell), floor(z / cell))
            bucket = grid.get(key)
            if bucket is None:
                grid[key] = [(x, y, z, bres)]
            else:
                bucket.append((x, y, z, bres))
        bx_min -= max_cut; bx_max += max_cut
        by_min -= max_cut; by_max += max_cut
        bz_min -= max_cut; bz_max += max_cut
        grid_get = grid.get
        for (tx, ty, tz), tres in t_heavy:
            if tx < bx_min or tx > bx_max or ty < by_min or ty > by_max or tz < bz_min or tz > bz_max:
                continue
            gx, gy, gz = floor(tx / cell), floor(ty / cell), floor(tz / cell)
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        bucket = grid_get((gx + dx, gy + dy, gz + dz))
                        if bucket is None:
                            continue
                        for bx, by, bz, bres in bucket:
                            ddx = tx - bx
                            ddy = ty - by
                            ddz = tz - bz
                            d2 = ddx * ddx + ddy * ddy + ddz * ddz
                            if d2 < e2:
                                epitope_mask[tres] = True
                                if d2 < b2:
                                    binder_mask[bres] = True
                                    if d2 < c2:
                                        contacts.add((tres, bres))
                            elif d2 < b2:
                                binder_mask[bres] = True
                                if d2 < c2:
                                    contacts.add((tres, bres))
                            elif d2 < c2:
                                contacts.add((tres, bres))
    else:
        tx_min = ty_min = tz_min = math.inf
        tx_max = ty_max = tz_max = -math.inf
        grid = {}
        for (x, y, z), tres in t_heavy:
            if x < tx_min: tx_min = x
            if x > tx_max: tx_max = x
            if y < ty_min: ty_min = y
            if y > ty_max: ty_max = y
            if z < tz_min: tz_min = z
            if z > tz_max: tz_max = z
            key = (floor(x / cell), floor(y / cell), floor(z / cell))
            bucket = grid.get(key)
            if bucket is None:
                grid[key] = [(x, y, z, tres)]
            else:
                bucket.append((x, y, z, tres))
        tx_min -= max_cut; tx_max += max_cut
        ty_min -= max_cut; ty_max += max_cut
        tz_min -= max_cut; tz_max += max_cut
        grid_get = grid.get
        for (bx, by, bz), bres in b_heavy:
            if bx < tx_min or bx > tx_max or by < ty_min or by > ty_max or bz < tz_min or bz > tz_max:
                continue
            gx, gy, gz = floor(bx / cell), floor(by / cell), floor(bz / cell)
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        bucket = grid_get((gx + dx, gy + dy, gz + dz))
                        if bucket is None:
                            continue
                        for tx, ty, tz, tres in bucket:
                            ddx = tx - bx
                            ddy = ty - by
                            ddz = tz - bz
                            d2 = ddx * ddx + ddy * ddy + ddz * ddz
                            if d2 < e2:
                                epitope_mask[tres] = True
                                if d2 < b2:
                                    binder_mask[bres] = True
                                    if d2 < c2:
                                        contacts.add((tres, bres))
                            elif d2 < b2:
                                binder_mask[bres] = True
                                if d2 < c2:
                                    contacts.add((tres, bres))
                            elif d2 < c2:
                                contacts.add((tres, bres))
    return epitope_mask, binder_mask, contacts


def _heavy_atom_contact_pairs(
    t_heavy: Sequence[tuple[tuple[float, float, float], int]],
    b_heavy: Sequence[tuple[tuple[float, float, float], int]],
    *,
    contact_cutoff: float = INTERFACE_CONTACT_CUTOFF,
) -> set[tuple[int, int]]:
    """Compute all ``(target_res, binder_res)`` heavy-atom residue contact pairs with ``d_ij < contact_cutoff``."""
    contacts: set[tuple[int, int]] = set()
    if not t_heavy or not b_heavy:
        return contacts
    cell = contact_cutoff + 1e-5
    c2 = contact_cutoff * contact_cutoff
    floor = math.floor

    if len(b_heavy) <= len(t_heavy):
        bx_min = by_min = bz_min = math.inf
        bx_max = by_max = bz_max = -math.inf
        grid: dict[tuple[int, int, int], list[tuple[float, float, float, int]]] = {}
        for (x, y, z), bres in b_heavy:
            if x < bx_min: bx_min = x
            if x > bx_max: bx_max = x
            if y < by_min: by_min = y
            if y > by_max: by_max = y
            if z < bz_min: bz_min = z
            if z > bz_max: bz_max = z
            key = (floor(x / cell), floor(y / cell), floor(z / cell))
            bucket = grid.get(key)
            if bucket is None:
                grid[key] = [(x, y, z, bres)]
            else:
                bucket.append((x, y, z, bres))
        bx_min -= contact_cutoff; bx_max += contact_cutoff
        by_min -= contact_cutoff; by_max += contact_cutoff
        bz_min -= contact_cutoff; bz_max += contact_cutoff
        grid_get = grid.get
        for (tx, ty, tz), tres in t_heavy:
            if tx < bx_min or tx > bx_max or ty < by_min or ty > by_max or tz < bz_min or tz > bz_max:
                continue
            gx, gy, gz = floor(tx / cell), floor(ty / cell), floor(tz / cell)
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        bucket = grid_get((gx + dx, gy + dy, gz + dz))
                        if bucket is None:
                            continue
                        for bx, by, bz, bres in bucket:
                            ddx = tx - bx
                            ddy = ty - by
                            ddz = tz - bz
                            if ddx * ddx + ddy * ddy + ddz * ddz < c2:
                                contacts.add((tres, bres))
    else:
        tx_min = ty_min = tz_min = math.inf
        tx_max = ty_max = tz_max = -math.inf
        grid = {}
        for (x, y, z), tres in t_heavy:
            if x < tx_min: tx_min = x
            if x > tx_max: tx_max = x
            if y < ty_min: ty_min = y
            if y > ty_max: ty_max = y
            if z < tz_min: tz_min = z
            if z > tz_max: tz_max = z
            key = (floor(x / cell), floor(y / cell), floor(z / cell))
            bucket = grid.get(key)
            if bucket is None:
                grid[key] = [(x, y, z, tres)]
            else:
                bucket.append((x, y, z, tres))
        tx_min -= contact_cutoff; tx_max += contact_cutoff
        ty_min -= contact_cutoff; ty_max += contact_cutoff
        tz_min -= contact_cutoff; tz_max += contact_cutoff
        grid_get = grid.get
        for (bx, by, bz), bres in b_heavy:
            if bx < tx_min or bx > tx_max or by < ty_min or by > ty_max or bz < tz_min or bz > tz_max:
                continue
            gx, gy, gz = floor(bx / cell), floor(by / cell), floor(bz / cell)
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        bucket = grid_get((gx + dx, gy + dy, gz + dz))
                        if bucket is None:
                            continue
                        for tx, ty, tz, tres in bucket:
                            ddx = tx - bx
                            ddy = ty - by
                            ddz = tz - bz
                            if ddx * ddx + ddy * ddy + ddz * ddz < c2:
                                contacts.add((tres, bres))
    return contacts


def _has_min_contact_support(contacts: set[tuple[int, int]]) -> bool:
    if len(contacts) < MIN_INTERFACE_REF_CONTACTS:
        return False
    t_res = {i for i, _ in contacts}
    b_res = {j for _, j in contacts}
    return len(t_res) >= MIN_INTERFACE_CONTACT_RESIDUES and len(b_res) >= MIN_INTERFACE_CONTACT_RESIDUES


def _build_ref_interface_cache(
    ref_t: Sequence[_ChainData],
    ref_b: Sequence[_ChainData],
) -> _RefInterfaceCache:
    t_bb, t_heavy, n_t, _ = _concat_chain_atoms(ref_t)
    b_bb, b_heavy, n_b, _ = _concat_chain_atoms(ref_b)
    e_mask, b_mask, c_ref = _heavy_atom_interface_sets(t_heavy, b_heavy, n_t, n_b)
    return _RefInterfaceCache(
        t_bb=t_bb,
        b_bb=b_bb,
        epitope_mask=e_mask,
        binder_mask=b_mask,
        ref_contacts=c_ref,
        contact_supported=_has_min_contact_support(c_ref),
    )


def _passes_interface_pose_gate(
    ib_rmsd: float | None,
    epitope_rmsd: float | None,
    fnat: float | None,
    max_rmsd: float,
) -> bool:
    return bool(
        ib_rmsd is not None
        and epitope_rmsd is not None
        and fnat is not None
        and math.isfinite(ib_rmsd)
        and math.isfinite(epitope_rmsd)
        and math.isfinite(fnat)
        and ib_rmsd <= max_rmsd + _GATE_RMSD_TOL
        and fnat >= INTERFACE_MIN_FNAT - _GATE_FNAT_TOL
        and epitope_rmsd <= INTERFACE_MAX_EPITOPE_RMSD + _GATE_RMSD_TOL
    )


def _evaluate_single_interface(
    ref_cache: _RefInterfaceCache,
    pred_t: Sequence[_ChainData],
    pred_b: Sequence[_ChainData],
) -> tuple[float | None, float | None, float | None, float | None, int, bool]:
    """Evaluate ``(ib_rmsd, epitope_rmsd, fnat, contact_precision, ref_contacts, interface_supported)``."""
    n_ref_contacts = len(ref_cache.ref_contacts)
    if not ref_cache.contact_supported:
        return None, None, None, None, n_ref_contacts, False

    pred_t_bb, pred_t_heavy, n_t, _ = _concat_chain_atoms(pred_t)
    pred_b_bb, pred_b_heavy, n_b, _ = _concat_chain_atoms(pred_b)
    if n_t != len(ref_cache.t_bb) or n_b != len(ref_cache.b_bb):
        return None, None, None, None, n_ref_contacts, False

    ref_e_pts: list[tuple[float, float, float]] = []
    pred_e_pts: list[tuple[float, float, float]] = []
    n_e_res = 0
    for idx, is_e in enumerate(ref_cache.epitope_mask):
        if not is_e:
            continue
        r_bb = ref_cache.t_bb[idx]
        p_bb = pred_t_bb[idx]
        matched = False
        for a in range(4):
            ra, pa = r_bb[a], p_bb[a]
            if ra is not None and pa is not None:
                ref_e_pts.append(ra)
                pred_e_pts.append(pa)
                matched = True
        if matched:
            n_e_res += 1

    ref_b_pts: list[tuple[float, float, float]] = []
    pred_b_pts: list[tuple[float, float, float]] = []
    n_b_res = 0
    for idx, is_b in enumerate(ref_cache.binder_mask):
        if not is_b:
            continue
        r_bb = ref_cache.b_bb[idx]
        p_bb = pred_b_bb[idx]
        matched = False
        for a in range(4):
            ra, pa = r_bb[a], p_bb[a]
            if ra is not None and pa is not None:
                ref_b_pts.append(ra)
                pred_b_pts.append(pa)
                matched = True
        if matched:
            n_b_res += 1

    if (
        n_e_res < MIN_INTERFACE_CONTACT_RESIDUES
        or n_b_res < MIN_INTERFACE_CONTACT_RESIDUES
        or len(ref_e_pts) < MIN_EPITOPE_BACKBONE_ATOMS
        or len(ref_b_pts) < MIN_BINDER_INTERFACE_BACKBONE_ATOMS
    ):
        return None, None, None, None, n_ref_contacts, False

    fit = _kabsch_align_checked(pred_e_pts, ref_e_pts)
    if fit is None:
        return None, None, None, None, n_ref_contacts, False
    rot, trans = fit

    epitope_rmsd = _apply_rmsd(pred_e_pts, ref_e_pts, rot, trans)
    ib_rmsd = _apply_rmsd(pred_b_pts, ref_b_pts, rot, trans)
    if not (math.isfinite(epitope_rmsd) and math.isfinite(ib_rmsd)):
        return None, None, None, None, n_ref_contacts, False

    c_pred = _heavy_atom_contact_pairs(pred_t_heavy, pred_b_heavy)
    n_native = len(ref_cache.ref_contacts & c_pred)
    fnat = n_native / n_ref_contacts
    contact_precision = (n_native / len(c_pred)) if c_pred else 0.0
    return ib_rmsd, epitope_rmsd, fnat, contact_precision, n_ref_contacts, True


def _complete_target_perm_by_hungarian(
    ref_t: Sequence[_ChainData],
    pred_t: Sequence[_ChainData],
    fixed_map: Mapping[int, int],
) -> tuple[int, ...] | None:
    """Extend a partial target chain mapping ``ref_idx -> pred_idx`` via Hungarian CA assignment."""
    n = len(ref_t)
    if not fixed_map:
        return tuple(range(n))
    mob_pts: list[tuple[float, float, float]] = []
    ref_pts: list[tuple[float, float, float]] = []
    for r_idx, p_idx in fixed_map.items():
        for mp, rp in zip(pred_t[p_idx].ca_coords, ref_t[r_idx].ca_coords):
            if mp is not None and rp is not None:
                mob_pts.append(mp)
                ref_pts.append(rp)
    if len(ref_pts) < 3:
        return None
    rot, trans = _horn_rigid_transform(mob_pts, ref_pts)

    aligned_pred_ca: list[list[tuple[float, float, float] | None]] = []
    for ch in pred_t:
        al: list[tuple[float, float, float] | None] = []
        for mp in ch.ca_coords:
            if mp is None:
                al.append(None)
            else:
                al.append((
                    rot[0][0] * mp[0] + rot[0][1] * mp[1] + rot[0][2] * mp[2] + trans[0],
                    rot[1][0] * mp[0] + rot[1][1] * mp[1] + rot[1][2] * mp[2] + trans[1],
                    rot[2][0] * mp[0] + rot[2][1] * mp[1] + rot[2][2] * mp[2] + trans[2],
                ))
        aligned_pred_ca.append(al)

    groups: dict[str, list[int]] = {}
    for idx, ch in enumerate(ref_t):
        groups.setdefault(ch.sequence, []).append(idx)

    perm = list(range(n))
    for r_idx, p_idx in fixed_map.items():
        perm[r_idx] = p_idx
    used_pred = set(fixed_map.values())

    for positions in groups.values():
        rem_ref = [idx for idx in positions if idx not in fixed_map]
        rem_pred = [idx for idx in positions if idx not in used_pred]
        if len(rem_ref) != len(rem_pred):
            return None
        k = len(rem_ref)
        if k == 0:
            continue
        if k == 1:
            perm[rem_ref[0]] = rem_pred[0]
            continue
        cost = [[0.0] * k for _ in range(k)]
        for ri, r_pos in enumerate(rem_ref):
            r_ca = ref_t[r_pos].ca_coords
            for ci, p_pos in enumerate(rem_pred):
                p_ca = aligned_pred_ca[p_pos]
                sq = 0.0
                for rp, pp in zip(r_ca, p_ca):
                    if rp is not None and pp is not None:
                        dx, dy, dz = pp[0] - rp[0], pp[1] - rp[1], pp[2] - rp[2]
                        sq += dx * dx + dy * dy + dz * dz
                cost[ri][ci] = sq
        row_ind, col_ind = _linear_sum_assignment(cost)
        for ri, ci in zip(row_ind, col_ind):
            perm[rem_ref[ri]] = rem_pred[ci]
    return tuple(perm)


def _candidate_target_permutations(
    ref_t: Sequence[_ChainData],
    pred_t: Sequence[_ChainData],
    epitope_counts_by_target_chain: Sequence[int],
    contact_counts_by_target_chain: Sequence[int],
) -> tuple[list[tuple[int, ...]], bool]:
    """Generate role-preserving target chain permutations with exact search or anchor-guided Hungarian."""
    n = len(ref_t)
    identity = tuple(range(n))
    if n <= 1:
        return [identity], True

    seqs = [ch.sequence for ch in ref_t]
    groups: dict[str, list[int]] = {}
    for idx, seq in enumerate(seqs):
        groups.setdefault(seq, []).append(idx)

    total_perms = 1
    for g in groups.values():
        total_perms *= math.factorial(len(g))
        if total_perms > MAX_SYMMETRY_PERMUTATIONS:
            break

    if total_perms <= MAX_SYMMETRY_PERMUTATIONS:
        return _sequence_identical_permutations(seqs, cap=MAX_SYMMETRY_PERMUTATIONS), True

    # Large homomer (total_perms > 24): enumerate every target chain contributing to the reference
    # epitope (< 10 A, superset of < 5 A contacts) up to MAX_CONTACTING_SYMMETRY_ASSIGNMENTS.
    active_by_group: list[tuple[list[int], list[int]]] = []
    active_assignments = 1
    for g in groups.values():
        if len(g) <= 1:
            continue
        a_in_g = [idx for idx in g if epitope_counts_by_target_chain[idx] > 0]
        if a_in_g:
            active_by_group.append((a_in_g, g))
            active_assignments *= math.perm(len(g), len(a_in_g))

    perms_out: list[tuple[int, ...]] = []
    seen: set[tuple[int, ...]] = set()

    def _add_perm(p: tuple[int, ...] | None) -> bool:
        if p is None:
            return False
        if p not in seen:
            seen.add(p)
            perms_out.append(p)
        return True

    _add_perm(identity)

    if active_by_group and active_assignments <= MAX_CONTACTING_SYMMETRY_ASSIGNMENTS:
        per_group_choices = [
            list(itertools.permutations(all_pos, len(a_pos)))
            for a_pos, all_pos in active_by_group
        ]
        all_completed = True
        for combo in itertools.product(*per_group_choices):
            fixed: dict[int, int] = {}
            for (a_pos, _), assigned in zip(active_by_group, combo):
                for r_idx, p_idx in zip(a_pos, assigned):
                    fixed[r_idx] = p_idx
            if not _add_perm(_complete_target_perm_by_hungarian(ref_t, pred_t, fixed)):
                all_completed = False
        return perms_out, all_completed

    # Fallback for very large multi-chain-bridged homomers: anchor-guided Hungarian over anchor candidates.
    anchor_idx = max(
        range(n),
        key=lambda idx: (contact_counts_by_target_chain[idx], epitope_counts_by_target_chain[idx], -idx),
    )
    anchor_group = groups[ref_t[anchor_idx].sequence]
    for p_cand in anchor_group:
        _add_perm(_complete_target_perm_by_hungarian(ref_t, pred_t, {anchor_idx: p_cand}))
    for p in _sequence_identical_permutations(seqs, cap=MAX_SYMMETRY_PERMUTATIONS):
        _add_perm(p)
    interface_exhaustive = not active_by_group
    return perms_out, interface_exhaustive


def _split_accepted_target_binder(
    acc_chains: Sequence[_ChainData],
    target_seqs: Sequence[str],
    binder_upper: str,
) -> tuple[list[_ChainData] | None, _ChainData | None, str]:
    """Extract logical per-chain target structures and binder structure from ``accepted_pdb``."""
    n_target = len(target_seqs)
    expected_target_concat = "".join(target_seqs)
    if (
        len(acc_chains) == n_target + 1
        and [c.sequence for c in acc_chains[:n_target]] == list(target_seqs)
        and acc_chains[-1].sequence == binder_upper
    ):
        return list(acc_chains[:n_target]), acc_chains[-1], ""
    if (
        len(acc_chains) == 2
        and acc_chains[0].sequence == expected_target_concat
        and acc_chains[1].sequence == binder_upper
    ):
        ref_t: list[_ChainData] = []
        offset = 0
        for idx, exp_seq in enumerate(target_seqs):
            seg_len = len(exp_seq)
            ref_t.append(_ChainData(f"T{idx}", acc_chains[0].residues[offset : offset + seg_len]))
            offset += seg_len
        return ref_t, acc_chains[1], ""
    obs_lens = [(c.chain_id, len(c.sequence)) for c in acc_chains]
    return (
        None,
        None,
        (
            f"Accepted PDB sequence mismatch vs target/binder "
            f"(expected target={len(expected_target_concat)} aa, binder={len(binder_upper)} aa; "
            f"observed chains={obs_lens})"
        ),
    )


def evaluate_mol1_pose(
    accepted_pdb: str | os.PathLike,
    predicted_cif: str | os.PathLike,
    target_seqs: Sequence[str],
    binder_seq: str,
    *,
    max_rmsd: float = DEFAULT_MOL1_MAX_RMSD,
    _select_by_global: bool = False,
) -> Mol1PoseMetrics:
    """Compute epitope-aligned interface pose metrics and diagnostic global RMSD under one consistent assignment."""
    ref_path = Path(accepted_pdb)
    pred_path = Path(predicted_cif)
    if not ref_path.is_file():
        return Mol1PoseMetrics(structure_error=f"Reference PDB missing: {ref_path}")
    if not pred_path.is_file():
        return Mol1PoseMetrics(structure_error=f"Predicted CIF missing: {pred_path}")

    try:
        acc_chains = _parse_structure_chains(ref_path)
        pred_chains = _parse_structure_chains(pred_path)
    except (OSError, ValueError) as exc:
        return Mol1PoseMetrics(structure_error=f"Failed reading structures for pose validation: {exc}")

    n_target = len(target_seqs)
    if n_target < 1:
        return Mol1PoseMetrics(structure_error="No target chains specified for pose validation")
    if len(pred_chains) != n_target + 1:
        return Mol1PoseMetrics(
            structure_error=(
                f"Predicted CIF chain count mismatch: expected {n_target + 1} "
                f"({n_target} target + 1 binder), found {len(pred_chains)}"
            )
        )

    binder_upper = binder_seq.strip().upper()
    if pred_chains[-1].sequence != binder_upper:
        return Mol1PoseMetrics(
            structure_error=(
                f"Predicted binder sequence length mismatch: expected {len(binder_upper)} aa, "
                f"found {len(pred_chains[-1].sequence)} aa"
            )
        )
    for idx, exp_seq in enumerate(target_seqs):
        if pred_chains[idx].sequence != exp_seq:
            return Mol1PoseMetrics(
                structure_error=(
                    f"Predicted target chain {idx} length/seq mismatch: expected {len(exp_seq)} aa, "
                    f"found {len(pred_chains[idx].sequence)} aa"
                )
            )

    ref_t, ref_b_chain, split_err = _split_accepted_target_binder(acc_chains, target_seqs, binder_upper)
    if split_err or ref_t is None or ref_b_chain is None:
        return Mol1PoseMetrics(structure_error=split_err or "Accepted PDB sequence mismatch")

    ref_b = [ref_b_chain]
    pred_t = list(pred_chains[:n_target])
    pred_b = [pred_chains[-1]]

    # Guard against newline-boundary CIF truncation inside the final predicted binder residue.
    if ref_b_chain.residues and pred_b[0].residues:
        ref_last = ref_b_chain.residues[-1]
        pred_last = pred_b[0].residues[-1]
        if all(a in ref_last.atoms for a in _BACKBONE_ATOMS) and not all(
            a in pred_last.atoms for a in _BACKBONE_ATOMS
        ):
            return Mol1PoseMetrics(
                structure_error="Predicted CIF appears truncated (incomplete final binder residue backbone)"
            )
        if ref_last.aa1 != "G" and "CB" in ref_last.atoms and "CB" not in pred_last.atoms:
            return Mol1PoseMetrics(
                structure_error="Predicted CIF appears truncated (missing CB on final non-Gly binder residue)"
            )

    combined_ref_cache = _build_ref_interface_cache(ref_t, ref_b)

    t_offsets: list[int] = []
    acc = 0
    for ch in ref_t:
        t_offsets.append(acc)
        acc += len(ch.residues)
    epitope_counts_by_t = [
        sum(1 for flag in combined_ref_cache.epitope_mask[t_offsets[i] : t_offsets[i] + len(ref_t[i].residues)] if flag)
        for i in range(n_target)
    ]
    contact_counts_by_t = [0] * n_target
    for t_res_idx, _ in combined_ref_cache.ref_contacts:
        for ch_idx in range(n_target):
            start = t_offsets[ch_idx]
            end = start + len(ref_t[ch_idx].residues)
            if start <= t_res_idx < end:
                contact_counts_by_t[ch_idx] += 1
                break

    t_perms, interface_exhaustive = _candidate_target_permutations(
        ref_t, pred_t, epitope_counts_by_t, contact_counts_by_t
    )
    use_interface_selection = not _select_by_global
    eff_max_rmsd = max_rmsd if max_rmsd > 0.0 else DEFAULT_MOL1_MAX_RMSD

    ref_t_ca = [pt for c in ref_t for pt in c.ca_coords]
    binder_pairs = [
        (p, a) for p, a in zip(pred_b[0].ca_coords, ref_b[0].ca_coords) if p is not None and a is not None
    ]
    mob_binder_ca = [p for p, _ in binder_pairs]
    ref_binder_ca = [a for _, a in binder_pairs]

    best_key: tuple | None = None
    best_metrics: Mol1PoseMetrics | None = None
    best_passes_interface = False

    for tp in t_perms:
        pred_t_assigned = [pred_t[i] for i in tp]
        pred_t_ca = [pt for c in pred_t_assigned for pt in c.ca_coords]
        t_pairs = [
            (p, a) for p, a in zip(pred_t_ca, ref_t_ca) if p is not None and a is not None
        ]
        pose_rmsd: float | None = None
        if len(t_pairs) >= 3 and len(binder_pairs) >= 3:
            rot_g, trans_g = _horn_rigid_transform([p for p, _ in t_pairs], [a for _, a in t_pairs])
            cand_rmsd = _apply_rmsd(mob_binder_ca, ref_binder_ca, rot_g, trans_g)
            if math.isfinite(cand_rmsd):
                pose_rmsd = cand_rmsd

        ib_rmsd, epitope_rmsd, fnat, contact_prec, ref_c, iface_sup = _evaluate_single_interface(
            combined_ref_cache, pred_t_assigned, pred_b
        )
        passes_iface = bool(iface_sup and _passes_interface_pose_gate(ib_rmsd, epitope_rmsd, fnat, eff_max_rmsd))
        cand = Mol1PoseMetrics(
            pose_rmsd=pose_rmsd,
            ib_rmsd=ib_rmsd,
            epitope_rmsd=epitope_rmsd,
            fnat=fnat,
            contact_precision=contact_prec,
            ref_contacts=ref_c,
            interface_supported=iface_sup,
        )
        if use_interface_selection:
            key = (
                0 if passes_iface else 1,
                0 if iface_sup else 1,
                ib_rmsd if ib_rmsd is not None else math.inf,
                -(fnat if fnat is not None else -1.0),
                epitope_rmsd if epitope_rmsd is not None else math.inf,
                pose_rmsd if pose_rmsd is not None else math.inf,
            )
        else:
            key = (
                pose_rmsd if pose_rmsd is not None else math.inf,
                0 if passes_iface else 1,
                ib_rmsd if ib_rmsd is not None else math.inf,
            )
        if best_key is None or key < best_key:
            best_key = key
            best_metrics = cand
            best_passes_interface = passes_iface

    if best_metrics is None:
        return Mol1PoseMetrics(structure_error="Unable to align target chains between reference and prediction")

    if (
        not interface_exhaustive
        and use_interface_selection
        and best_metrics.interface_supported
        and not best_passes_interface
    ):
        # Flag unresolved symmetry only when the predicted binder still forms <5 A contacts with the homomer target.
        _, pt_heavy, _, _ = _concat_chain_atoms(pred_t)
        _, pb_heavy, _, _ = _concat_chain_atoms(pred_b)
        if _heavy_atom_contact_pairs(pt_heavy, pb_heavy):
            warn = (
                "homomer target symmetry exceeded exact permutation budget without a passing match; "
                "marking pose unverified_pose"
            )
            return Mol1PoseMetrics(
                pose_rmsd=best_metrics.pose_rmsd,
                ib_rmsd=best_metrics.ib_rmsd,
                epitope_rmsd=best_metrics.epitope_rmsd,
                fnat=best_metrics.fnat,
                contact_precision=best_metrics.contact_precision,
                ref_contacts=best_metrics.ref_contacts,
                interface_supported=best_metrics.interface_supported,
                symmetry_unresolved=True,
                warnings=(warn,),
            )

    return best_metrics


def compute_target_aligned_binder_rmsd(
    accepted_pdb: str | os.PathLike,
    predicted_cif: str | os.PathLike,
    target_seqs: Sequence[str],
    binder_seq: str,
    *,
    return_reason: bool = False,
) -> float | None | tuple[float | None, str | None]:
    """Superimpose predicted complex onto ``accepted_pdb`` over target Cα atoms and return binder Cα RMSD (Å)."""
    def _fail(msg: str):
        return (None, msg) if return_reason else None

    metrics = evaluate_mol1_pose(
        accepted_pdb,
        predicted_cif,
        target_seqs,
        binder_seq,
        _select_by_global=True,
    )
    if metrics.structure_error:
        return _fail(metrics.structure_error)
    if metrics.pose_rmsd is None:
        return _fail("Fewer than 3 paired target or binder CA atoms for rigid superposition")
    return (metrics.pose_rmsd, None) if return_reason else metrics.pose_rmsd


def _sequence_identical_permutations(seqs: Sequence[str], *, cap: int = 24) -> list[tuple[int, ...]]:
    """Return up to ``cap`` target-chain index permutations preserving per-position sequences."""
    n = len(seqs)
    identity = tuple(range(n))
    if n <= 1 or len(set(seqs)) == n:
        return [identity]
    groups: dict[str, list[int]] = {}
    for idx, seq in enumerate(seqs):
        groups.setdefault(seq, []).append(idx)
    dup_groups = [idxs for idxs in groups.values() if len(idxs) > 1]
    out: list[tuple[int, ...]] = []
    for combo in itertools.product(*(itertools.islice(itertools.permutations(g), cap) for g in dup_groups)):
        perm = list(identity)
        for orig_idxs, perm_idxs in zip(dup_groups, combo):
            for dst, src in zip(orig_idxs, perm_idxs):
                perm[dst] = src
        out.append(tuple(perm))
        if len(out) >= cap:
            break
    return out


# ---------------------------------------------------------------------------
# Strict cf-af3 summary_confidences parsing & pose/clash gate
# ---------------------------------------------------------------------------

def _parse_single_summary_json(
    path: Path,
    num_target_chains: int,
) -> dict[str, object]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"Summary JSON is not an object: {path.name}")
    n_chains = num_target_chains + 1
    binder_idx = num_target_chains

    cp_iptm = data.get("chain_pair_iptm")
    if not isinstance(cp_iptm, list) or len(cp_iptm) != n_chains:
        raise ValueError(f"Malformed chain_pair_iptm in {path.name} (expected {n_chains}x{n_chains})")
    binder_row = cp_iptm[binder_idx]
    if not isinstance(binder_row, list) or len(binder_row) != n_chains:
        raise ValueError(f"Malformed chain_pair_iptm row in {path.name}")
    pair_iptms: list[float] = []
    for t in range(num_target_chains):
        v_bt = _parse_finite(binder_row[t])
        if v_bt is None or v_bt < 0.0 or v_bt > 1.0:
            raise ValueError(f"Invalid chain_pair_iptm[{binder_idx}][{t}]={binder_row[t]!r} in {path.name}")
        t_row = cp_iptm[t]
        if not isinstance(t_row, list) or len(t_row) != n_chains:
            raise ValueError(f"Malformed chain_pair_iptm row {t} in {path.name}")
        v_tb = _parse_finite(t_row[binder_idx])
        if v_tb is None or v_tb < 0.0 or v_tb > 1.0:
            raise ValueError(f"Invalid chain_pair_iptm[{t}][{binder_idx}]={t_row[binder_idx]!r} in {path.name}")
        pair_iptms.append(0.5 * (v_bt + v_tb))

    pae_min: float | None = None
    cp_pae = data.get("chain_pair_pae_min")
    if isinstance(cp_pae, list) and len(cp_pae) == n_chains:
        pae_vals: list[float] = []
        for t in range(num_target_chains):
            for i, j in ((binder_idx, t), (t, binder_idx)):
                if isinstance(cp_pae[i], list) and len(cp_pae[i]) == n_chains:
                    pv = _parse_finite(cp_pae[i][j])
                    if pv is not None and pv >= 0.0:
                        pae_vals.append(pv)
        if pae_vals:
            pae_min = min(pae_vals)

    chain_iptm = data.get("chain_iptm")
    binder_chain_iptm = (
        _parse_finite(chain_iptm[binder_idx])
        if isinstance(chain_iptm, list) and len(chain_iptm) == n_chains
        else None
    )

    chain_plddt = data.get("chain_plddt")
    binder_plddt = (
        _parse_finite(chain_plddt[binder_idx])
        if isinstance(chain_plddt, list) and len(chain_plddt) == n_chains
        else None
    )
    if binder_plddt is not None and binder_plddt > 1.0:
        binder_plddt = binder_plddt / 100.0

    # has_clash MUST be explicitly present and finite (never coerce None/missing to 0).
    raw_clash = data.get("has_clash")
    if isinstance(raw_clash, bool):
        has_clash = 1 if raw_clash else 0
    else:
        clash_num = _parse_finite(raw_clash)
        if clash_num is None:
            raise ValueError(f"Missing or invalid has_clash={raw_clash!r} in {path.name}")
        has_clash = 1 if clash_num > 0.0 else 0

    iptm = _parse_finite(data.get("iptm"))
    ptm = _parse_finite(data.get("ptm"))
    ranking_score = _parse_finite(data.get("ranking_score"))
    if iptm is None or ptm is None:
        raise ValueError(f"Missing iptm/ptm in {path.name}")

    return {
        "interface_iptm": max(pair_iptms),
        "pair_iptms": pair_iptms,
        "binder_chain_iptm": binder_chain_iptm,
        "iptm": iptm,
        "ptm": ptm,
        "pae_min": pae_min,
        "binder_plddt": binder_plddt,
        "has_clash": has_clash,
        "ranking_score": ranking_score,
    }


def _format_pose_metrics_fields(pose_metrics: Mol1PoseMetrics | None) -> dict[str, str]:
    if pose_metrics is None:
        return {
            "Mol1_iB_RMSD": "",
            "Mol1_Epitope_RMSD": "",
            "Mol1_Fnat": "",
            "Mol1_Contact_Precision": "",
            "Mol1_Ref_Contacts": "",
            "Mol1_Binder_RMSD": "",
        }
    return {
        "Mol1_iB_RMSD": _fmt_exact_float(pose_metrics.ib_rmsd),
        "Mol1_Epitope_RMSD": _fmt_exact_float(pose_metrics.epitope_rmsd),
        "Mol1_Fnat": _fmt_exact_float(pose_metrics.fnat),
        "Mol1_Contact_Precision": _fmt_float(pose_metrics.contact_precision, 4),
        "Mol1_Ref_Contacts": str(int(pose_metrics.ref_contacts)) if pose_metrics.ref_contacts is not None else "",
        "Mol1_Binder_RMSD": _fmt_exact_float(pose_metrics.pose_rmsd),
    }


def classify_mol1_state(
    *,
    has_clash: int | None,
    pose_rmsd: float | None = None,
    max_rmsd: float = DEFAULT_MOL1_MAX_RMSD,
    pose_gate: bool = DEFAULT_MOL1_POSE_GATE,
    has_target: bool = True,
    has_reference_cif: bool = True,
    pose_metrics: Mol1PoseMetrics | None = None,
    ib_rmsd: float | None = None,
    epitope_rmsd: float | None = None,
    fnat: float | None = None,
    interface_supported: bool | None = None,
    symmetry_unresolved: bool = False,
    structure_error: str = "",
) -> tuple[int | None, str]:
    """Apply steric clash veto and the epitope-aligned interface pose gate."""
    if has_clash is None:
        return None, "failed"
    if pose_metrics is not None:
        if pose_rmsd is None:
            pose_rmsd = pose_metrics.pose_rmsd
        if ib_rmsd is None:
            ib_rmsd = pose_metrics.ib_rmsd
        if epitope_rmsd is None:
            epitope_rmsd = pose_metrics.epitope_rmsd
        if fnat is None:
            fnat = pose_metrics.fnat
        if interface_supported is None:
            interface_supported = pose_metrics.interface_supported
        symmetry_unresolved = symmetry_unresolved or pose_metrics.symmetry_unresolved
        structure_error = structure_error or pose_metrics.structure_error

    if not has_target:
        if has_clash > 0:
            return None, "clash"
        return None, "ok"

    # Check structural errors BEFORE disabled-gate bypass so corrupt/mismatched CIFs never silently qualify.
    if has_reference_cif and structure_error:
        return None, "failed"

    if (not pose_gate) or (max_rmsd <= 0.0):
        if has_clash > 0:
            return 1, "clash"
        return 1, "ok"

    if not has_reference_cif:
        if has_clash > 0:
            return None, "clash"
        return None, "unverified_pose"

    if not interface_supported or symmetry_unresolved:
        if has_clash > 0:
            return None, "clash"
        return None, "unverified_pose"

    if (
        ib_rmsd is None
        or epitope_rmsd is None
        or fnat is None
        or not (math.isfinite(ib_rmsd) and math.isfinite(epitope_rmsd) and math.isfinite(fnat))
    ):
        return None, "failed"

    pose_pass = 1 if _passes_interface_pose_gate(ib_rmsd, epitope_rmsd, fnat, max_rmsd) else 0
    if has_clash > 0:
        return pose_pass, "clash"
    if pose_pass == 0:
        return 0, "pose_mismatch"
    return 1, "ok"


def _evaluate_mol1_gate(
    *,
    has_clash: int | None,
    rmsd: float | None,
    max_rmsd: float,
    pose_gate: bool = DEFAULT_MOL1_POSE_GATE,
) -> tuple[str, str]:
    """Legacy scalar-RMSD gate fallback used only when ``pose_metrics`` is omitted."""
    if has_clash is None:
        return ("failed", "")
    if rmsd is None or not math.isfinite(rmsd):
        return ("failed", "")
    if (not pose_gate) or max_rmsd <= 0.0:
        return ("clash", "1") if has_clash > 0 else ("ok", "1")
    pose_pass = 0 if rmsd > max_rmsd + _GATE_RMSD_TOL else 1
    if has_clash > 0:
        return ("clash", str(pose_pass))
    if pose_pass == 0:
        return ("pose_mismatch", "0")
    return ("ok", "1")


def _sample_summary_paths(stem: Path, expected_n: int, seed: int | None = None) -> list[Path]:
    """Locate per-sample ``summary_confidences.json`` paths (supporting unseeded and ``_seed<N>_sample<k>`` names)."""
    unseeded = [Path(f"{stem}_sample{k}_summary_confidences.json") for k in range(expected_n)]
    if all(p.is_file() for p in unseeded):
        return unseeded
    candidate_seeds: list[str] = []
    if seed is not None:
        candidate_seeds.append(str(int(seed)))
    elif stem.parent.is_dir():
        pat = re.compile(rf"^{re.escape(stem.name)}_seed(\d+)_sample0_summary_confidences\.json$")
        for entry in sorted(stem.parent.iterdir(), key=lambda p: p.name):
            m = pat.match(entry.name)
            if m:
                candidate_seeds.append(m.group(1))
                break
    best = unseeded
    best_count = sum(1 for p in unseeded if p.is_file())
    for s in candidate_seeds:
        seeded = [Path(f"{stem}_seed{s}_sample{k}_summary_confidences.json") for k in range(expected_n)]
        count = sum(1 for p in seeded if p.is_file())
        if count > best_count:
            best = seeded
            best_count = count
    return best


def parse_mol1_prediction(
    out_cif: str | os.PathLike,
    *,
    num_target_chains: int,
    n_samples: int,
    max_rmsd: float,
    rmsd: float | None = None,
    pose_metrics: Mol1PoseMetrics | None = None,
    pose_gate: bool = DEFAULT_MOL1_POSE_GATE,
    seed: int | None = None,
) -> dict[str, str]:
    """Parse complete ``cf-af3`` sample summaries and evaluate the interface pose/clash gate.

    Requires all ``n_samples`` ``sample{k}_summary_confidences.json`` (or seeded
    ``seed{seed}_sample{k}_summary_confidences.json``) files when ``n_samples > 1``
    so partial runs never silently qualify.
    """
    cif_path = Path(out_cif)
    stem = cif_path.with_suffix("")
    top_summary = Path(f"{stem}_summary_confidences.json")
    if not top_summary.is_file():
        raise FileNotFoundError(f"Missing top-ranked summary JSON: {top_summary}")

    top_parsed = _parse_single_summary_json(top_summary, num_target_chains)

    expected_n = max(1, int(n_samples))
    sample_paths = _sample_summary_paths(stem, expected_n, seed=seed)
    present_samples = [p for p in sample_paths if p.is_file()]
    if expected_n > 1:
        if len(present_samples) != expected_n:
            raise ValueError(
                f"Incomplete sample summaries for {cif_path.name}: found {len(present_samples)}/{expected_n}"
            )
        sample_dicts = [_parse_single_summary_json(p, num_target_chains) for p in present_samples]
    else:
        sample_dicts = [_parse_single_summary_json(present_samples[0], num_target_chains)] if present_samples else [top_parsed]

    def _mean(vals: Sequence[float | None]) -> float | None:
        clean = [v for v in vals if v is not None and math.isfinite(v)]
        return (sum(clean) / len(clean)) if clean else None

    iface_vals = [float(d["interface_iptm"]) for d in sample_dicts]
    mean_iface = sum(iface_vals) / len(iface_vals)
    best_iface = max(iface_vals)

    mean_pairs = [
        sum(float(d["pair_iptms"][t]) for d in sample_dicts) / len(sample_dicts)
        for t in range(num_target_chains)
    ]

    # Top-ranked structure determines interface pose metrics and clash gate.
    has_clash = int(top_parsed["has_clash"])
    if pose_metrics is not None:
        pose_pass_int, status = classify_mol1_state(
            has_clash=has_clash,
            pose_metrics=pose_metrics,
            max_rmsd=max_rmsd,
            pose_gate=pose_gate,
        )
        pose_pass = "" if pose_pass_int is None else str(pose_pass_int)
        pose_fields = _format_pose_metrics_fields(pose_metrics)
    else:
        status, pose_pass = _evaluate_mol1_gate(
            has_clash=has_clash, rmsd=rmsd, max_rmsd=max_rmsd, pose_gate=pose_gate
        )
        pose_fields = _format_pose_metrics_fields(None)
        pose_fields["Mol1_Binder_RMSD"] = _fmt_exact_float(rmsd)

    return {
        "Mol1_Status": status,
        "Mol1_Pose_Pass": pose_pass,
        "Mol1_Interface_ipTM": _fmt_float(mean_iface, 4),
        "Mol1_Best_Interface_ipTM": _fmt_float(best_iface, 4),
        **pose_fields,
        "Mol1_Binder_Chain_ipTM": _fmt_float(_mean([d["binder_chain_iptm"] for d in sample_dicts]), 4),
        "Mol1_Chain_Pair_ipTM": ";".join(f"{v:.4f}" for v in mean_pairs),
        "Mol1_ipTM": _fmt_float(_mean([d["iptm"] for d in sample_dicts]), 4),
        "Mol1_pTM": _fmt_float(_mean([d["ptm"] for d in sample_dicts]), 4),
        "Mol1_Interface_PAE_min": _fmt_float(_mean([d["pae_min"] for d in sample_dicts]), 3),
        "Mol1_Binder_pLDDT": _fmt_float(_mean([d["binder_plddt"] for d in sample_dicts]), 4),
        "Mol1_has_clash": str(has_clash),
        "Mol1_Ranking_Score": _fmt_float(_mean([d["ranking_score"] for d in sample_dicts]), 4),
    }


# ---------------------------------------------------------------------------
# Memory probing & inline VRAM/unified-RAM eligibility gate
# ---------------------------------------------------------------------------

class _MacOSRUsageInfoV4(ctypes.Structure):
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


def _metal_memory_policy_attr(name: str):
    """Lazily resolve a helper from `functions.metal_memory_policy` without importing `functions/__init__.py`."""
    if "functions.metal_memory_policy" in sys.modules:
        mod = sys.modules["functions.metal_memory_policy"]
        return None if mod is None else getattr(mod, name, None)
    policy_path = _REPO_ROOT / "functions" / "metal_memory_policy.py"
    if not policy_path.is_file():
        return None
    try:
        mod = _stdlib.load_stdlib_module(
            "_bindcraft_metal_memory_policy",
            "functions/metal_memory_policy.py",
            repo_root=_REPO_ROOT,
        )
    except Exception:
        return None
    return getattr(mod, name, None)


def _metal_reserve_gib(total_gib: float) -> float:
    default_reserve = "16" if total_gib >= DEFAULT_INLINE_MIN_METAL_LARGE_TOTAL_GIB else "8"
    raw = (os.environ.get("BINDCRAFT_METAL_RESERVE_GIB", default_reserve) or default_reserve).strip() or default_reserve
    try:
        val = Decimal(raw)
        if val.is_finite() and val >= 0:
            return float(val)
    except InvalidOperation:
        pass
    return float(default_reserve)


def _macos_total_ram_gib() -> float | None:
    query_fn = _metal_memory_policy_attr("query_unified_memory")
    if callable(query_fn):
        try:
            snap = query_fn()
            total_b = int(getattr(snap, "total_bytes", 0) or 0) if snap is not None else 0
            if total_b > 0:
                return float(total_b) / float(1 << 30)
        except Exception:
            pass
    hw_fn = _metal_memory_policy_attr("query_hw_memsize")
    if callable(hw_fn):
        try:
            raw_b = hw_fn()
            if raw_b is not None and int(raw_b) > 0:
                return float(int(raw_b)) / float(1 << 30)
        except Exception:
            pass
    try:
        meta = _design_workers.discover_metal_device()
        if isinstance(meta, dict) and meta.get("total_gb") is not None:
            return float(meta["total_gb"])
    except Exception:
        pass
    try:
        val = _design_workers._macos_total_memory_gb()
        return float(val) if val is not None else None
    except Exception:
        return None


def _macos_memory_pressure_level() -> int:
    """Return macOS VM pressure level (1=normal, 2=warning, 4=critical), defaulting to 1."""
    if sys.platform != "darwin":
        return 1
    p_fn = _metal_memory_policy_attr("query_memory_pressure_level")
    if callable(p_fn):
        try:
            level = p_fn()
            if level is not None and int(level) > 0:
                return int(level)
        except Exception:
            pass
    query_fn = _metal_memory_policy_attr("query_unified_memory")
    if callable(query_fn):
        try:
            snap = query_fn()
            level = getattr(snap, "pressure_level", None) if snap is not None else None
            if level is not None and int(level) > 0:
                return int(level)
        except Exception:
            pass
    try:
        libc = ctypes.CDLL("libc.dylib")
        fn = libc.sysctlbyname
        fn.argtypes = [
            ctypes.c_char_p,
            ctypes.c_void_p,
            ctypes.POINTER(ctypes.c_size_t),
            ctypes.c_void_p,
            ctypes.c_size_t,
        ]
        fn.restype = ctypes.c_int
        val32 = ctypes.c_int32(0)
        size = ctypes.c_size_t(ctypes.sizeof(val32))
        if fn(b"kern.memorystatus_vm_pressure_level", ctypes.byref(val32), ctypes.byref(size), None, 0) == 0:
            if val32.value > 0:
                return int(val32.value)
    except (AttributeError, OSError, ValueError):
        pass
    try:
        out = subprocess.check_output(
            ["/usr/sbin/sysctl", "-n", "kern.memorystatus_vm_pressure_level"],
            text=True,
            stderr=subprocess.DEVNULL,
            timeout=2.0,
        ).strip()
        if out.isdigit() and int(out) > 0:
            return int(out)
    except (OSError, subprocess.SubprocessError, ValueError):
        pass
    return 1


def process_phys_footprint_gib(pid: int | None = None) -> float | None:
    """Query live macOS process physical footprint (GiB) via `metal_memory_policy` or `proc_pid_rusage(V4)`."""
    target_pid = os.getpid() if pid is None else int(pid)
    policy_gib_fn = _metal_memory_policy_attr("process_phys_footprint_gib")
    if callable(policy_gib_fn):
        try:
            val = policy_gib_fn(target_pid)
            if val is not None and math.isfinite(float(val)):
                return float(val)
        except Exception:
            pass
    policy_bytes_fn = _metal_memory_policy_attr("process_phys_footprint_bytes")
    if callable(policy_bytes_fn):
        try:
            raw_bytes = policy_bytes_fn(target_pid)
            if raw_bytes is not None and int(raw_bytes) >= 0:
                return float(int(raw_bytes)) / float(1 << 30)
        except Exception:
            pass
    if sys.platform != "darwin":
        return None
    try:
        libc = ctypes.CDLL("libc.dylib")
        fn = libc.proc_pid_rusage
        fn.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_void_p]
        fn.restype = ctypes.c_int
        info = _MacOSRUsageInfoV4()
        rc = fn(target_pid, _MACOS_RUSAGE_INFO_V4, ctypes.byref(info))
        if rc != 0:
            return None
        return float(info.ri_phys_footprint) / float(1 << 30)
    except (AttributeError, OSError, ValueError):
        return None


def metal_memory_ceiling_gib() -> float | None:
    """Return effective Apple Silicon Metal unified-memory ceiling (GiB)."""
    policy_gib_fn = _metal_memory_policy_attr("memory_ceiling_gib")
    if callable(policy_gib_fn):
        try:
            val = policy_gib_fn()
            if val is not None and math.isfinite(float(val)) and float(val) > 0:
                return float(val)
        except Exception:
            pass
    policy_bytes_fn = _metal_memory_policy_attr("system_memory_ceiling_bytes")
    if callable(policy_bytes_fn):
        try:
            raw_bytes = policy_bytes_fn()
            if raw_bytes is not None and int(raw_bytes) > 0:
                return float(int(raw_bytes)) / float(1 << 30)
        except Exception:
            pass
    total_gib = _macos_total_ram_gib()
    if total_gib is None or not math.isfinite(total_gib) or total_gib <= 0:
        return None
    ceiling = max(0.0, total_gib - _metal_reserve_gib(total_gib))
    raw_sys = (os.environ.get("METALJAX_MEM_SYS_MB") or "").strip()
    if raw_sys.isdigit() and int(raw_sys) > 0:
        ceiling = min(ceiling, float(int(raw_sys)) / 1024.0)
    raw_budget = (os.environ.get("METALJAX_MEM_BUDGET_MB") or "").strip()
    if raw_budget.isdigit() and int(raw_budget) > 0:
        ceiling = min(ceiling, float(int(raw_budget)) / 1024.0)
    return ceiling


def _available_system_memory_and_pressure() -> tuple[float | None, int | None]:
    """Return unscaled `(available_gib, pressure_level)` using `metal_memory_policy` or `_design_workers`."""
    if sys.platform == "darwin":
        query_fn = _metal_memory_policy_attr("query_unified_memory")
        if callable(query_fn):
            try:
                snap = query_fn()
                if snap is not None and getattr(snap, "source", "") != "psutil":
                    total_b = int(getattr(snap, "total_bytes", 0) or 0)
                    claimed_b = int(getattr(snap, "claimed_bytes", 0) or 0)
                    if total_b > 0:
                        avail_b = max(0, min(total_b, total_b - claimed_b))
                        raw_p = getattr(snap, "pressure_level", None)
                        p_level = int(raw_p) if raw_p is not None and int(raw_p) > 0 else None
                        return float(avail_b) / float(1 << 30), p_level
            except Exception:
                pass
        try:
            _claimed, non_claimed = _design_workers._macos_vm_stat_memory_gb()
            if non_claimed is not None and math.isfinite(float(non_claimed)):
                return float(non_claimed), _macos_memory_pressure_level()
        except Exception:
            pass
    return None, None


def _default_flush_metal_cache() -> None:
    """Fail-open lazy MLX allocator pool flush without importing `functions/__init__.py`."""
    maybe_fn = _metal_memory_policy_attr("maybe_clear_metal_cache")
    if callable(maybe_fn):
        try:
            maybe_fn(force=True)
            return
        except Exception:
            pass
    clear_fn = _metal_memory_policy_attr("clear_metal_cache")
    if callable(clear_fn):
        try:
            clear_fn()
            return
        except Exception:
            pass
    mu = sys.modules.get("functions.metal_utils")
    if mu is not None:
        mu_clear = getattr(mu, "clear_metal_cache", None)
        if callable(mu_clear):
            try:
                mu_clear()
            except Exception:
                pass


def live_metal_headroom_gib(
    pid: int | None = None,
    system_ram_gib: float | None = None,
    ceiling_gib: float | None = None,
    footprint_gib: float | None = None,
    available_ram_gib: float | None = None,
    pressure_level: int | None = None,
) -> float | None:
    """Estimate conservative live Apple Silicon unified-memory headroom (GiB) for inline Mol-1.

    Combines ``min(ceiling - ri_phys_footprint, available - reserve)`` with macOS VM pressure
    awareness: ``pressure_level >= 4`` fails closed to ``0.0`` and ``pressure_level == 2``
    scales headroom by ``0.80x``. Returns ``None`` if no live probe succeeds.
    """
    eff_pressure: int | None = int(pressure_level) if pressure_level is not None else None
    if eff_pressure is not None and eff_pressure >= 4:
        return 0.0

    explicit_args = (
        system_ram_gib is not None
        or ceiling_gib is not None
        or footprint_gib is not None
        or available_ram_gib is not None
    )
    eff_total = float(system_ram_gib) if system_ram_gib is not None else _macos_total_ram_gib()
    reserve_gib = _metal_reserve_gib(eff_total) if (eff_total is not None and math.isfinite(eff_total)) else 16.0
    eff_ceiling = metal_memory_ceiling_gib() if ceiling_gib is None else float(ceiling_gib)
    if eff_ceiling is None and eff_total is not None and math.isfinite(eff_total) and eff_total > 0:
        eff_ceiling = max(0.0, eff_total - reserve_gib)

    eff_footprint = process_phys_footprint_gib(pid) if footprint_gib is None else float(footprint_gib)
    candidates: list[float] = []
    if eff_ceiling is not None and eff_footprint is not None:
        if math.isfinite(eff_ceiling) and math.isfinite(eff_footprint):
            candidates.append(max(0.0, eff_ceiling - max(0.0, eff_footprint)))

    if available_ram_gib is not None:
        eff_avail: float | None = float(available_ram_gib)
    elif not explicit_args:
        eff_avail, snap_pressure = _available_system_memory_and_pressure()
        if eff_pressure is None and snap_pressure is not None:
            eff_pressure = snap_pressure
    else:
        eff_avail = None

    if eff_pressure is None and not explicit_args:
        eff_pressure = _macos_memory_pressure_level()

    if eff_pressure is not None and eff_pressure >= 4:
        return 0.0

    if eff_avail is not None and math.isfinite(eff_avail):
        candidates.append(max(0.0, eff_avail - reserve_gib))

    if not candidates:
        return None
    headroom = min(candidates)
    if eff_pressure is not None and eff_pressure == 2:
        headroom *= 0.80
    return headroom


def _query_free_cuda_vram_gib(gpu_id: str | None = None) -> float | None:
    try:
        mem_map = _design_workers.design_gpu_memory_gb()
    except Exception:
        return None
    if not mem_map:
        return None
    if gpu_id and str(gpu_id) in mem_map:
        return float(mem_map[str(gpu_id)][0])
    # Fallback to first entry when CUDA_VISIBLE_DEVICES already pinned a single device.
    first = next(iter(mem_map.values()))
    return float(first[0])


def _metal_inline_min_headroom_gib(total_gib: float, use_msa: bool) -> float:
    if total_gib >= DEFAULT_INLINE_MIN_METAL_LARGE_TOTAL_GIB:
        return DEFAULT_INLINE_MIN_METAL_FREE_MSA_GIB if use_msa else DEFAULT_INLINE_MIN_METAL_FREE_GIB
    return DEFAULT_INLINE_MIN_METAL_FREE_MSA_GIB if use_msa else DEFAULT_INLINE_MIN_METAL_MID_FREE_GIB


def can_score_mol1_inline(
    config: Mol1Config,
    *,
    co_tenants: int = 1,
    mps_active: bool = False,
    gpu_id: str | None = None,
    platform_name: str | None = None,
    free_vram_gib: float | None = None,
    darwin_total_gib: float | None = None,
    darwin_avail_gib: float | None = None,
    headroom_gib: float | None = None,
    pressure_level: int | None = None,
    footprint_gib: float | None = None,
) -> tuple[bool, int | None, str]:
    """Return ``(allowed, memory_cap_gb, reason)`` for immediate post-acceptance scoring.

    Honors ``BINDCRAFT_MOL1_INLINE=0`` (always defer) and ``BINDCRAFT_MOL1_INLINE=1``
    (force inline on both CUDA and macOS). Under ``auto``:
    - Rejects multi-tenant / NVIDIA MPS packed GPUs.
    - CUDA: requires ``>= 10.0 GiB`` free VRAM (with MSA) or ``>= 8.5 GiB`` (no MSA) so
      80 GB A100/H100 under default ``0.85`` cap (~11.95 GiB free) qualifies cleanly.
    - Apple Silicon: defers on OS pressure ``>= 2``, requires ``>= 48.0 GiB`` total RAM,
      and checks ``live_metal_headroom_gib()`` (or explicit ``headroom_gib`` / legacy
      ``darwin_avail_gib``) against MSA-aware thresholds (``>= 18.0 GiB`` with MSA,
      ``>= 9.0 GiB`` no-MSA on ``>= 64 GiB`` Macs; ``>= 16.0 GiB`` no-MSA on 48-63 GiB Macs).
    """
    if not config.enabled:
        return (False, None, "mol1 disabled")
    if config.inline_mode == "0":
        return (False, None, "BINDCRAFT_MOL1_INLINE=0")
    if int(co_tenants) > 1 or mps_active:
        return (False, None, "multi-tenant or NVIDIA MPS active")
    if (
        (gpu_id is not None and _design_workers._is_tpu_gpu_id(str(gpu_id)))
        or _design_workers._tpu_active()
    ):
        return (False, None, "Cloud TPU VFIO exclusive chip lock (runs post-worker)")

    plat = platform_name or sys.platform
    if plat == "darwin":
        total = float(darwin_total_gib) if darwin_total_gib is not None else _macos_total_ram_gib()
        live_probe_mode = headroom_gib is None and darwin_avail_gib is None

        if config.inline_mode == "1":
            avail_for_cap = (
                float(headroom_gib)
                if headroom_gib is not None
                else (float(darwin_avail_gib) if darwin_avail_gib is not None else live_metal_headroom_gib(
                    system_ram_gib=darwin_total_gib,
                    footprint_gib=footprint_gib,
                    pressure_level=pressure_level,
                ))
            )
            cap = int(max(6, math.floor(avail_for_cap - 2.0))) if (avail_for_cap is not None and math.isfinite(avail_for_cap)) else None
            return (True, cap, "forced via BINDCRAFT_MOL1_INLINE=1")

        eff_pressure = (
            int(pressure_level)
            if pressure_level is not None
            else (_macos_memory_pressure_level() if live_probe_mode else 1)
        )
        if eff_pressure >= 2:
            return (False, None, f"macOS memory pressure level {eff_pressure} >= 2; deferring inline Mol-1")

        if total is None or not math.isfinite(total) or total < DEFAULT_INLINE_MIN_METAL_TOTAL_GIB:
            return (
                False,
                None,
                f"macOS unified RAM {total or 0:.1f} GiB < {DEFAULT_INLINE_MIN_METAL_TOTAL_GIB:.0f} GiB",
            )

        min_req = _metal_inline_min_headroom_gib(total, config.use_msa)
        mode_label = "target MSA" if config.use_msa else "no-MSA"

        if headroom_gib is not None:
            eff_avail: float | None = float(headroom_gib)
            metric_label = "available headroom"
        elif darwin_avail_gib is not None:
            eff_avail = float(darwin_avail_gib)
            metric_label = "available unified RAM"
        else:
            eff_avail = live_metal_headroom_gib(
                system_ram_gib=darwin_total_gib,
                footprint_gib=footprint_gib,
                pressure_level=eff_pressure,
            )
            metric_label = "live available headroom"

        if eff_avail is None or not math.isfinite(eff_avail):
            return (
                False,
                None,
                "unable to query live macOS available unified-memory headroom; deferring inline Mol-1",
            )
        if eff_avail < min_req:
            return (
                False,
                None,
                f"macOS {metric_label} {eff_avail:.1f} GiB < {min_req:.1f} GiB ({mode_label})",
            )
        cap = int(max(6, math.floor(eff_avail - 2.0)))
        return (True, cap, f"macOS unified RAM ok ({metric_label}={eff_avail:.1f}/{total:.1f} GiB, {mode_label})")

    free_gib = free_vram_gib if free_vram_gib is not None else _query_free_cuda_vram_gib(gpu_id)
    if config.inline_mode == "1":
        cap = int(max(6, math.floor(free_gib - 1.5))) if free_gib is not None else None
        return (True, cap, "forced via BINDCRAFT_MOL1_INLINE=1")
    min_req = 10.0 if config.use_msa else 8.5
    if free_gib is None:
        return (False, None, "could not query free CUDA VRAM")
    if free_gib < min_req:
        return (False, None, f"free CUDA VRAM {free_gib:.2f} GiB < {min_req:.1f} GiB")
    cap = int(max(6, math.floor(free_gib - 1.5)))
    return (True, cap, f"free CUDA VRAM {free_gib:.2f} GiB >= {min_req:.1f} GiB")


class Mol1CatchUpQueue:
    """Thread-safe FIFO queue for deferred Mol-1 refolds with cache-flush + live-headroom catch-up."""

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._queued: list[str] = []
        self._seen: set[str] = set()

    def __len__(self) -> int:
        with self._lock:
            return len(self._queued)

    def __bool__(self) -> bool:
        return len(self) > 0

    def enqueue(self, design_names: Iterable[str]) -> list[str]:
        added: list[str] = []
        with self._lock:
            for raw in design_names:
                name = str(raw or "").strip()
                if not name or name in self._seen:
                    continue
                self._queued.append(name)
                self._seen.add(name)
                added.append(name)
        return added

    def pending(self) -> list[str]:
        with self._lock:
            return list(self._queued)

    def _requeue_front(self, names: Iterable[str]) -> None:
        with self._lock:
            restored: list[str] = []
            restored_set: set[str] = set()
            for raw in names:
                name = str(raw or "").strip()
                if not name or name in restored_set:
                    continue
                restored.append(name)
                restored_set.add(name)
            tail = [name for name in self._queued if name not in restored_set]
            self._queued = restored + tail
            self._seen = set(self._queued)

    def drain_ready(
        self,
        *,
        config: Mol1Config | None = None,
        flush_cache_fn: Callable[[], object] | None = None,
        headroom_fn: Callable[[], float | None] | None = None,
        pressure_fn: Callable[[], int | None] | None = None,
        run_batch_fn: Callable[[list[str]], Iterable[str] | None] | None = None,
        max_batch_size: int | None = None,
        co_tenants: int = 1,
        mps_active: bool = False,
        platform_name: str | None = None,
        darwin_total_gib: float | None = None,
        force: bool = False,
    ) -> tuple[list[str], list[str], str]:
        """Flush MLX cache, verify live headroom, and run a batch of deferred Mol-1 validations.

        Returns ``(completed_designs, remaining_designs, reason)``. On memory refusal or
        transient exception, the batch is restored to the front of the queue without dropping designs.
        """
        with self._lock:
            if not self._queued:
                return [], [], "empty"
            snapshot = list(self._queued)
        if not force and (int(co_tenants) > 1 or mps_active):
            return [], snapshot, "multi-tenant or NVIDIA MPS active"

        plat = platform_name or sys.platform
        if callable(flush_cache_fn):
            flush_cache_fn()
        elif plat == "darwin":
            _default_flush_metal_cache()

        if not force:
            eff_config = config if config is not None else Mol1Config(enabled=True, inline_mode="auto")
            if plat == "darwin":
                eff_pressure = (
                    int(pressure_fn())
                    if callable(pressure_fn) and pressure_fn is not None
                    else (1 if headroom_fn is not None else None)
                )
                headroom = (
                    live_metal_headroom_gib(
                        system_ram_gib=darwin_total_gib,
                        pressure_level=eff_pressure,
                    )
                    if headroom_fn is None
                    else headroom_fn()
                )
                if headroom is None or not math.isfinite(float(headroom)):
                    return [], self.pending(), "unable to query live macOS available unified-memory headroom; keeping deferred"
                allowed, _cap, reason = can_score_mol1_inline(
                    eff_config,
                    co_tenants=co_tenants,
                    mps_active=mps_active,
                    platform_name="darwin",
                    darwin_total_gib=darwin_total_gib,
                    headroom_gib=float(headroom),
                    pressure_level=eff_pressure,
                )
            else:
                free_gib = _query_free_cuda_vram_gib() if headroom_fn is None else headroom_fn()
                allowed, _cap, reason = can_score_mol1_inline(
                    eff_config,
                    co_tenants=co_tenants,
                    mps_active=mps_active,
                    platform_name=plat,
                    free_vram_gib=free_gib,
                )
            if not allowed:
                return [], self.pending(), reason
        else:
            reason = "forced catch-up"

        with self._lock:
            if not self._queued:
                return [], [], "empty"
            take = len(self._queued) if max_batch_size is None else max(1, int(max_batch_size))
            batch = self._queued[:take]
            self._queued = self._queued[take:]
            self._seen = set(self._queued)

        if not callable(run_batch_fn):
            self._requeue_front(batch)
            return [], self.pending(), "no runner provided"

        try:
            still_deferred = run_batch_fn(list(batch))
        except Exception as exc:
            self._requeue_front(batch)
            return [], self.pending(), f"deferred_retry: {exc}"

        retry_names: list[str] = []
        if still_deferred:
            deferred_set = {str(name).strip() for name in still_deferred if str(name).strip()}
            retry_names = [name for name in batch if name in deferred_set]
            if retry_names:
                self._requeue_front(retry_names)
        retry_set = set(retry_names)
        completed = [name for name in batch if name not in retry_set]
        status_reason = f"partial_deferred ({len(retry_names)} requeued)" if retry_names else reason
        return completed, self.pending(), status_reason


# ---------------------------------------------------------------------------
# Ledger read/write & offline re-gating
# ---------------------------------------------------------------------------

def _write_mol1_ledger(
    design_path: str | os.PathLike,
    rows_by_design: Mapping[str, Mapping[str, str]],
) -> Path:
    mol1_dir = Path(design_path) / MOL1_DIRNAME
    mol1_dir.mkdir(parents=True, exist_ok=True)
    scores_path = mol1_dir / MOL1_SCORES_FILENAME
    sorted_rows = sorted(rows_by_design.values(), key=mol1_rank_sort_key)
    with _campaign_state._atomic_write_file(scores_path, newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(MOL1_LEDGER_COLUMNS)
        for rank_idx, r in enumerate(sorted_rows, start=1):
            out = dict(r)
            out["Mol1_Rank"] = str(rank_idx)
            writer.writerow([out.get(col, "") for col in MOL1_LEDGER_COLUMNS])
    return scores_path


def upsert_mol1_score_row(
    design_path: str | os.PathLike,
    row: Mapping[str, str],
) -> Path:
    """Atomically upsert one design row into ``Mol1/mol1_scores.csv`` without swallowing read errors."""
    mol1_dir = Path(design_path) / MOL1_DIRNAME
    mol1_dir.mkdir(parents=True, exist_ok=True)
    scores_path = mol1_dir / MOL1_SCORES_FILENAME
    dname = str(row.get("Design") or "").strip()
    if not dname:
        raise ValueError("Cannot upsert Mol-1 score row with blank Design name")
    with _campaign_state.locked_file(_campaign_state._csv_lock_path(scores_path)):
        existing = _read_ledger_unlocked(scores_path)
        existing[dname] = {col: str(row.get(col, "")) for col in MOL1_LEDGER_COLUMNS}
        return _write_mol1_ledger(design_path, existing)


def _read_ledger_unlocked(scores_path: Path) -> dict[str, dict[str, str]]:
    if not scores_path.is_file() or scores_path.stat().st_size == 0:
        return {}
    rows: dict[str, dict[str, str]] = {}
    with scores_path.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        for raw in reader:
            if not isinstance(raw, dict):
                continue
            dname = (raw.get("Design") or raw.get("\ufeffDesign") or "").strip()
            if not dname:
                continue
            cleaned = {
                k.lstrip("\ufeff"): ("" if v is None else str(v).strip())
                for k, v in raw.items()
                if k is not None
            }
            cleaned["Design"] = dname
            rows[dname] = cleaned
    return rows


def _resolve_cached_cif(mol1_dir: Path, row: Mapping[str, str] | None, design_name: str) -> Path:
    """Resolve a cached prediction CIF resiliently across relocated campaign directories."""
    raw = (row.get("Mol1_CIF") or "").strip() if row else ""
    candidates: list[Path] = []
    if raw:
        p = Path(raw)
        if p.is_absolute():
            candidates.append(p)
        else:
            candidates.append(mol1_dir / p)
        candidates.append(mol1_dir / MOL1_PREDICTIONS_SUBDIR / p.name)
    candidates.append(mol1_dir / MOL1_PREDICTIONS_SUBDIR / f"{_sanitize_token(design_name)}.cif")
    for cand in candidates:
        if cand.is_file():
            return cand
    return candidates[0] if candidates else Path()


def _resolve_cached_ref_pdb(
    design_path: Path,
    row: Mapping[str, str] | None,
    design_name: str,
    accepted_map: Mapping[str, str] | None = None,
) -> Path | None:
    """Resolve the authoritative reference Accepted PDB for ``design_name``."""
    accepted_dir = design_path / "Accepted"
    if accepted_map is not None:
        mapped = accepted_map.get(design_name)
        if mapped:
            cand = accepted_dir / mapped
            if cand.is_file():
                return cand
    raw = (row.get("Mol1_Accepted_PDB") or "").strip() if row else ""
    if raw:
        p = Path(raw)
        if p.is_absolute() and p.is_file():
            return p
        cand = accepted_dir / p.name
        if cand.is_file():
            return cand
    return None


def _pose_field_changed(old_raw: str | None, new_raw: str) -> bool:
    old_s = (old_raw or "").strip()
    new_s = new_raw.strip()
    if old_s == new_s:
        return False
    if not old_s or not new_s:
        return True
    old_f = _parse_finite(old_s)
    new_f = _parse_finite(new_s)
    if old_f is not None and new_f is not None:
        return not math.isclose(old_f, new_f, rel_tol=0.0, abs_tol=1e-9)
    return True


def regate_mol1_scores_offline(
    design_path: str | os.PathLike,
    *,
    max_rmsd: float | None = None,
    pose_gate: bool | None = None,
    migrate_legacy: bool = False,
    active_designs: set[str] | None = None,
    expected_prediction_hash: str | None = None,
    legacy_prediction_hash: str | None = None,
    target_seqs: Sequence[str] | None = None,
) -> dict[str, int]:
    """Strictly CPU-only, network-free re-gating of existing ``Mol1/mol1_scores.csv`` rows.

    Re-evaluates ``Mol1_Status`` / ``Mol1_Pose_Pass`` using full-precision stored
    interface pose metrics (recomputing interface geometry locally from cached CIF +
    ``Accepted/*.pdb`` whenever interface columns are missing, ``Accepted/*.pdb``
    changed on disk, status is ``unverified_pose``, or homomer symmetry applies)
    without invoking ``cf-af3`` or touching ``target_manifest.json``.

    When ``migrate_legacy=True`` and neither ``max_rmsd`` nor ``pose_gate`` is given,
    preserves each row's recorded gate setting while migrating legacy rows (missing
    interface metrics) or refreshing stale ``Mol1_Accepted_Stat`` / model-changed rows.
    """
    eff_pose_gate: bool | None = None
    if pose_gate is not None:
        eff_pose_gate = _parse_strict_bool(pose_gate, "pose_gate")
    parsed_max_rmsd: float | None = None
    if max_rmsd is not None:
        parsed_max_rmsd = _parse_float(max_rmsd, "max_rmsd")
        if eff_pose_gate is False and parsed_max_rmsd > 0.0:
            raise ValueError("pose_gate=False (--no-mol1-pose-gate) cannot be combined with a positive max_rmsd")
    do_regate = (parsed_max_rmsd is not None) or (eff_pose_gate is not None)
    if do_regate and eff_pose_gate is None:
        eff_pose_gate = True
    inspect_structures = do_regate or bool(migrate_legacy)

    root = Path(design_path)
    mol1_dir = root / MOL1_DIRNAME
    scores_path = mol1_dir / MOL1_SCORES_FILENAME
    stats = {
        "total": 0,
        "re_gated": 0,
        "ok": 0,
        "unverified_pose": 0,
        "pose_mismatch": 0,
        "clash": 0,
        "failed": 0,
    }
    if not scores_path.is_file() or scores_path.stat().st_size == 0:
        return stats

    if target_seqs is not None:
        resolved_target_seqs: list[str] = [str(s).strip().upper() for s in target_seqs if str(s).strip()]
    else:
        manifest_ro = load_mol1_manifest(root) if inspect_structures else None
        resolved_target_seqs = list((manifest_ro or {}).get("target_seqs") or [])
    has_homomers = bool(resolved_target_seqs and len(resolved_target_seqs) > len(set(resolved_target_seqs)))
    accepted_map: dict[str, str] | None = None
    if inspect_structures and (root / "Accepted").is_dir():
        try:
            accepted_map = _campaign_state.valid_accepted_pdb_map({"Accepted": str(root / "Accepted")})
        except Exception:
            accepted_map = None

    with _campaign_state.locked_file(_campaign_state._csv_lock_path(scores_path)):
        rows = _read_ledger_unlocked(scores_path)
        if not rows:
            return stats
        changed = False
        if active_designs is not None:
            stale = [k for k in rows if k not in active_designs]
            if stale:
                for k in stale:
                    del rows[k]
                changed = True
        if expected_prediction_hash:
            valid_hashes = {"", expected_prediction_hash}
            if legacy_prediction_hash:
                valid_hashes.add(legacy_prediction_hash)
            incompat = [
                k for k, r in rows.items()
                if (r.get("Mol1_Prediction_Hash") or "").strip() not in valid_hashes
            ]
            if incompat:
                for k in incompat:
                    del rows[k]
                changed = True
            if legacy_prediction_hash:
                for r in rows.values():
                    if (r.get("Mol1_Prediction_Hash") or "").strip() == legacy_prediction_hash:
                        r["Mol1_Prediction_Hash"] = expected_prediction_hash
                        changed = True
        for dname, row in rows.items():
            stats["total"] += 1
            cur_status = (row.get("Mol1_Status") or "").strip()
            if inspect_structures and cur_status in _VALID_SCORED_STATUSES:
                raw_clash = _parse_finite(row.get("Mol1_has_clash"))
                clash_val = (1 if raw_clash > 0 else 0) if raw_clash is not None else None
                ib_val = _parse_finite(row.get("Mol1_iB_RMSD"))
                epi_val = _parse_finite(row.get("Mol1_Epitope_RMSD"))
                fnat_val = _parse_finite(row.get("Mol1_Fnat"))
                has_iface = (
                    ib_val is not None
                    and epi_val is not None
                    and fnat_val is not None
                    and bool((row.get("Mol1_Ref_Contacts") or "").strip())
                )

                ref_pdb = _resolve_cached_ref_pdb(root, row, dname, accepted_map=accepted_map)
                ref_stat = _file_stat_token(ref_pdb) if (ref_pdb is not None and ref_pdb.is_file()) else ""
                stored_stat = (row.get("Mol1_Accepted_Stat") or "").strip()
                stored_pdb_name = (row.get("Mol1_Accepted_PDB") or "").strip()
                pdb_name_changed = bool(ref_pdb is not None and stored_pdb_name and stored_pdb_name != ref_pdb.name)
                stat_changed = bool(ref_stat and stored_stat != ref_stat)
                ref_changed = stat_changed or pdb_name_changed

                if do_regate:
                    assert eff_pose_gate is not None
                    row_pose_gate = eff_pose_gate
                    if parsed_max_rmsd is not None:
                        row_max_rmsd = parsed_max_rmsd
                    elif not row_pose_gate:
                        row_max_rmsd = 0.0
                    else:
                        stored_max = _parse_finite(row.get("Mol1_Max_RMSD"))
                        row_max_rmsd = (
                            stored_max if (stored_max is not None and stored_max > 0.0) else DEFAULT_MOL1_MAX_RMSD
                        )
                    # Verify cached CIF structure locally whenever structures are present on disk
                    # so truncated/corrupt CIFs (including outside --top N) cannot be promoted.
                    need_local_eval = True
                else:
                    # migrate_legacy=True without explicit override: preserve recorded gate settings and
                    # only refresh rows missing interface metrics or with a changed Accepted PDB on disk.
                    if has_iface and not ref_changed:
                        stats[cur_status] += 1
                        continue
                    stored_max = _parse_finite(row.get("Mol1_Max_RMSD"))
                    if stored_max is not None and stored_max <= 0.0:
                        row_pose_gate = False
                        row_max_rmsd = 0.0
                    else:
                        row_pose_gate = True
                        row_max_rmsd = stored_max if stored_max is not None else DEFAULT_MOL1_MAX_RMSD
                    need_local_eval = True

                pose_metrics: Mol1PoseMetrics | None = None
                if need_local_eval and resolved_target_seqs:
                    seq = (row.get("Sequence") or "").strip().upper()
                    cif_path = _resolve_cached_cif(mol1_dir, row, dname)
                    if seq and cif_path.is_file() and ref_pdb is not None and ref_pdb.is_file():
                        pose_metrics = evaluate_mol1_pose(
                            ref_pdb, cif_path, resolved_target_seqs, seq, max_rmsd=row_max_rmsd
                        )

                if not do_regate and pose_metrics is None and not ref_changed:
                    # No local structures available to migrate an unchanged legacy row; leave untouched.
                    stats[cur_status] += 1
                    continue

                pose_fields_changed = False
                if pose_metrics is not None:
                    if not pose_metrics.structure_error:
                        for col, val in _format_pose_metrics_fields(pose_metrics).items():
                            if _pose_field_changed(row.get(col), val):
                                row[col] = val
                                changed = True
                                pose_fields_changed = True
                        if ref_stat and stored_stat != ref_stat:
                            row["Mol1_Accepted_Stat"] = ref_stat
                            changed = True
                        if ref_pdb is not None and stored_pdb_name != ref_pdb.name:
                            row["Mol1_Accepted_PDB"] = ref_pdb.name
                            changed = True
                    pose_pass_int, new_status = classify_mol1_state(
                        has_clash=clash_val,
                        pose_metrics=pose_metrics,
                        max_rmsd=row_max_rmsd,
                        pose_gate=row_pose_gate,
                    )
                elif ref_changed:
                    # Accepted PDB changed on disk but cached CIF is unavailable for local recomputation:
                    # invalidate stale geometry rather than preserving an outdated pose qualification.
                    for col, val in _format_pose_metrics_fields(None).items():
                        if (row.get(col) or "") != val:
                            row[col] = val
                            changed = True
                            pose_fields_changed = True
                    if ref_stat and stored_stat != ref_stat:
                        row["Mol1_Accepted_Stat"] = ref_stat
                        changed = True
                    if ref_pdb is not None and stored_pdb_name != ref_pdb.name:
                        row["Mol1_Accepted_PDB"] = ref_pdb.name
                        changed = True
                    pose_pass_int, new_status = classify_mol1_state(
                        has_clash=clash_val,
                        interface_supported=False,
                        max_rmsd=row_max_rmsd,
                        pose_gate=row_pose_gate,
                        has_reference_cif=False,
                    )
                elif has_iface and cur_status != "unverified_pose":
                    pose_pass_int, new_status = classify_mol1_state(
                        has_clash=clash_val,
                        ib_rmsd=ib_val,
                        epitope_rmsd=epi_val,
                        fnat=fnat_val,
                        interface_supported=True,
                        max_rmsd=row_max_rmsd,
                        pose_gate=row_pose_gate,
                    )
                else:
                    pose_pass_int, new_status = classify_mol1_state(
                        has_clash=clash_val,
                        interface_supported=False,
                        max_rmsd=row_max_rmsd,
                        pose_gate=row_pose_gate,
                        has_reference_cif=False,
                    )

                new_pass = "" if pose_pass_int is None else str(pose_pass_int)
                new_cut_str = _fmt_exact_float(0.0 if not row_pose_gate else row_max_rmsd)
                gate_changed = (
                    new_status != cur_status
                    or (row.get("Mol1_Pose_Pass") or "") != new_pass
                    or _pose_field_changed(row.get("Mol1_Max_RMSD"), new_cut_str)
                )
                if gate_changed:
                    row["Mol1_Status"] = new_status
                    row["Mol1_Pose_Pass"] = new_pass
                    row["Mol1_Max_RMSD"] = new_cut_str
                    changed = True
                if gate_changed or pose_fields_changed:
                    stats["re_gated"] += 1
            final_st = (row.get("Mol1_Status") or "").strip()
            if final_st in _VALID_SCORED_STATUSES:
                stats[final_st] += 1
            else:
                stats["failed"] += 1
        if changed:
            _write_mol1_ledger(design_path, rows)
    return stats


# ---------------------------------------------------------------------------
# Bounded, cancellable subprocess execution + staged non-destructive scoring
# ---------------------------------------------------------------------------

def _run_subprocess_bounded(
    cmd: Sequence[str],
    *,
    env: Mapping[str, str] | None = None,
    cwd: str | os.PathLike | None = None,
    timeout_seconds: float,
    check_cancelled: Callable[[], bool] | None = None,
) -> tuple[int, str, str]:
    """Run subprocess in its own process group with bounded deadline and cancellation cleanup."""
    _cuda_mempool.trim_cuda_async_mempool(release_external_tape=True)
    proc = subprocess.Popen(
        list(cmd),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=dict(env) if env is not None else None,
        cwd=str(cwd) if cwd is not None else None,
        start_new_session=True,
    )

    def _terminate_group() -> None:
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except OSError:
            try:
                proc.terminate()
            except OSError:
                pass
        try:
            proc.wait(timeout=3.0)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except OSError:
                try:
                    proc.kill()
                except OSError:
                    pass
            try:
                proc.wait(timeout=2.0)
            except subprocess.TimeoutExpired:
                pass

    deadline = time.monotonic() + max(1.0, float(timeout_seconds))
    try:
        while True:
            if check_cancelled is not None and check_cancelled():
                _terminate_group()
                raise InterruptedError("cf-af3 subprocess cancelled")
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                _terminate_group()
                raise TimeoutError(f"cf-af3 timed out after {timeout_seconds:.0f}s")
            try:
                stdout, stderr = proc.communicate(timeout=min(0.25, remaining))
                return int(proc.returncode or 0), stdout or "", stderr or ""
            except subprocess.TimeoutExpired:
                continue
    except KeyboardInterrupt:
        _terminate_group()
        raise InterruptedError("cf-af3 subprocess interrupted")
    except BaseException:
        if proc.poll() is None:
            _terminate_group()
        raise
    finally:
        for stream in (proc.stdout, proc.stderr):
            if stream is not None:
                try:
                    stream.close()
                except OSError:
                    pass


def _is_design_prediction_file(name: str, safe_stem: str, *, include_binder_a3m: bool = False) -> bool:
    if name == f"{safe_stem}.cif":
        return True
    prefixes = (
        f"{safe_stem}_summary_confidences",
        f"{safe_stem}_confidences",
        f"{safe_stem}_sample",
    )
    if include_binder_a3m and name == f"{safe_stem}_binder.a3m":
        return True
    if name.startswith(prefixes):
        return True
    return bool(re.match(rf"^{re.escape(safe_stem)}_seed\d+_sample", name))


def _remove_design_files(pred_dir: Path, safe_stem: str) -> None:
    """Remove all prediction artifacts belonging strictly to ``safe_stem`` (no glob wildcards)."""
    if not pred_dir.is_dir():
        return
    for entry in pred_dir.iterdir():
        if entry.is_file() and _is_design_prediction_file(entry.name, safe_stem, include_binder_a3m=True):
            entry.unlink(missing_ok=True)


def _build_cf_af3_command(
    *,
    cf_af3_bin: str,
    design_path: Path,
    manifest: Mapping[str, object],
    config: Mol1Config,
    binder_seq: str,
    staged_cif: Path,
    staged_binder_a3m: Path,
    memory_gb: int | None = None,
) -> list[str]:
    root = _abs_path(design_path)
    mol1_dir = root / MOL1_DIRNAME
    abs_staged_cif = _abs_path(staged_cif)
    abs_staged_binder_a3m = _abs_path(staged_binder_a3m)
    target_seqs = list(manifest["target_seqs"])
    seq_arg = ":".join([*target_seqs, binder_seq])

    cmd = [
        _abs_bin_arg(cf_af3_bin),
        "--model=mol1",
        f"--sequence={seq_arg}",
        f"--recycles={int(config.recycles)}",
        f"--steps={int(config.steps)}",
        f"--samples={int(config.samples)}",
        f"--seed={int(config.seed)}",
        f"--out={abs_staged_cif}",
    ]
    if config.use_template:
        tmpl_spec = _resolve_template_spec(root, manifest)
        if tmpl_spec:
            cmd.append(f"--template={tmpl_spec}")
    if config.use_msa:
        msa_rels = list(manifest.get("msa_files") or [])
        if any(bool(r) for r in msa_rels):
            # Single-sequence dummy A3M for short target chains & de novo binder (NEVER searched).
            abs_staged_binder_a3m.write_text(f">query\n{binder_seq}\n", encoding="utf-8")
            a3m_parts: list[str] = []
            for idx, (seq, rel) in enumerate(zip(target_seqs, msa_rels)):
                if rel and (mol1_dir / rel).is_file():
                    a3m_parts.append(str(_abs_path(mol1_dir / rel)))
                else:
                    short_a3m = abs_staged_cif.parent / f"target_short_{idx}.a3m"
                    short_a3m.write_text(f">query\n{seq}\n", encoding="utf-8")
                    a3m_parts.append(str(_abs_path(short_a3m)))
            a3m_parts.append(str(abs_staged_binder_a3m))
            cmd.append(f"--a3m={','.join(a3m_parts)}")
    if config.no_fp8:
        cmd.append("--no-fp8")
    if config.weights_dir:
        cmd.append(f"--weights-dir={_abs_path(config.weights_dir)}")
    if memory_gb is not None and int(memory_gb) > 0:
        cmd.append(f"--memory={int(memory_gb)}")
    return cmd


def _subprocess_env_for_gpu(gpu_id: str | None) -> dict[str, str]:
    env = dict(os.environ)
    if gpu_id is not None and str(gpu_id).strip():
        gid = str(gpu_id).strip()
        if _design_workers._is_tpu_gpu_id(gid):
            tpu_env = _stdlib.load_tpu_env(repo_root=_REPO_ROOT)
            tpu_env.apply_single_chip_tpu_env(env, gid)
        elif not _design_workers._is_metal_gpu_id(gid):
            env["CUDA_VISIBLE_DEVICES"] = gid
    return env


def score_design_mol1(
    design_path: str | os.PathLike,
    *,
    design_name: str,
    sequence: str,
    accepted_pdb: str | os.PathLike,
    manifest: Mapping[str, object],
    config: Mol1Config,
    cf_af3_bin: str,
    af2_row: Mapping[str, str] | None = None,
    memory_gb: int | None = None,
    gpu_id: str | None = None,
    defer_on_memory_refusal: bool = False,
    check_cancelled: Callable[[], bool] | None = None,
    timeout_seconds: float | None = None,
) -> dict[str, object]:
    """Run ``cf-af3 --model=mol1`` in a staging dir, validate, atomically publish, and persist score.

    Preserves any previously valid prediction outputs on disk if a replacement attempt fails.
    """
    t0 = time.monotonic()
    root = _abs_path(design_path)
    mol1_dir = root / MOL1_DIRNAME
    pred_dir = mol1_dir / MOL1_PREDICTIONS_SUBDIR
    pred_dir.mkdir(parents=True, exist_ok=True)

    safe_stem = _sanitize_token(design_name)
    pub_cif = pred_dir / f"{safe_stem}.cif"
    binder_seq = sequence.strip().upper()
    target_seqs = list(manifest["target_seqs"])
    acc_path = _abs_path(accepted_pdb)
    acc_stat = _file_stat_token(acc_path) if acc_path.is_file() else ""

    stage_dir = Path(tempfile.mkdtemp(dir=pred_dir, prefix=f".tmp_{safe_stem}_"))
    staged_cif = stage_dir / f"{safe_stem}.cif"
    staged_binder_a3m = stage_dir / f"{safe_stem}_binder.a3m"

    def _base_ledger_row(metrics: Mapping[str, str], cif_rel: str) -> dict[str, str]:
        row = {col: "" for col in MOL1_LEDGER_COLUMNS}
        row.update({
            "Design": design_name,
            "Sequence": binder_seq,
            "Mol1_Samples": str(config.samples),
            "Mol1_Recycles": str(config.recycles),
            "Mol1_MSA_Mode": "target_cached" if config.use_msa else "none",
            "Mol1_Template": "1" if config.use_template else "0",
            "Mol1_Max_RMSD": _fmt_exact_float(_effective_max_rmsd(config)),
            "Mol1_Prediction_Hash": str(manifest.get("prediction_hash") or ""),
            "Mol1_Accepted_Stat": acc_stat,
            "Mol1_Runtime_s": f"{time.monotonic() - t0:.2f}",
            "Mol1_CIF": cif_rel,
            "Mol1_Accepted_PDB": str(acc_path.name),
            "AF2_Average_i_pTM": str((af2_row or {}).get("Average_i_pTM") or ""),
            "AF2_Average_ipSAE": str((af2_row or {}).get("Average_ipSAE") or ""),
        })
        for col in MOL1_SCORE_COLUMNS:
            if col in metrics:
                row[col] = str(metrics[col])
        return row

    def _fail_result(reason: str) -> dict[str, object]:
        failed_row = _base_ledger_row({"Mol1_Status": "failed", "Mol1_Pose_Pass": ""}, "")
        preserve_prior = False
        if pub_cif.is_file():
            existing_row = _campaign_state.load_mol1_scores_by_design(root, full_rows=True).get(design_name)
            existing_hash = (existing_row.get("Mol1_Prediction_Hash") or "").strip() if existing_row else ""
            cur_hash = str(manifest.get("prediction_hash") or "").strip()
            if existing_hash and cur_hash and existing_hash != cur_hash:
                # Different target/config run: verify prior CIF parses cleanly, has >=1 target chain,
                # exact binder sequence match, and intact final binder residue backbone.
                try:
                    parsed_prior = _parse_cif_chains(pub_cif)
                    if (
                        len(parsed_prior) >= 2
                        and all(len(c.residues) >= 1 for c in parsed_prior[:-1])
                        and parsed_prior[-1].sequence == binder_seq
                    ):
                        prior_last = parsed_prior[-1].residues[-1]
                        acc_prior = _parse_structure_chains(acc_path)
                        ref_last = acc_prior[-1].residues[-1] if (acc_prior and acc_prior[-1].residues) else None
                        bb_ok = (
                            ref_last is None
                            or not all(a in ref_last.atoms for a in _BACKBONE_ATOMS)
                            or all(a in prior_last.atoms for a in _BACKBONE_ATOMS)
                        )
                        cb_ok = (
                            ref_last is None
                            or ref_last.aa1 == "G"
                            or "CB" not in ref_last.atoms
                            or "CB" in prior_last.atoms
                        )
                        preserve_prior = bb_ok and cb_ok
                except (OSError, ValueError):
                    preserve_prior = False
            else:
                prior_pose = evaluate_mol1_pose(acc_path, pub_cif, target_seqs, binder_seq)
                preserve_prior = not prior_pose.structure_error
        if not preserve_prior:
            upsert_mol1_score_row(root, failed_row)
        return {"status": "failed", "reason": reason, "row": failed_row, "runtime_s": time.monotonic() - t0}

    try:
        cmd = _build_cf_af3_command(
            cf_af3_bin=cf_af3_bin,
            design_path=root,
            manifest=manifest,
            config=config,
            binder_seq=binder_seq,
            staged_cif=staged_cif,
            staged_binder_a3m=staged_binder_a3m,
            memory_gb=memory_gb,
        )
        fold_timeout = (
            float(timeout_seconds)
            if timeout_seconds is not None
            else _effective_timeout("BINDCRAFT_MOL1_FOLD_TIMEOUT_SECONDS", DEFAULT_MOL1_FOLD_TIMEOUT_SECONDS)
        )
        try:
            rc, stdout, stderr = _run_subprocess_bounded(
                cmd,
                env=_subprocess_env_for_gpu(gpu_id),
                cwd=stage_dir,
                timeout_seconds=fold_timeout,
                check_cancelled=check_cancelled,
            )
        except (TimeoutError, OSError) as exc:
            return _fail_result(str(exc))

        if rc != 0 or not staged_cif.is_file():
            combined = "\n".join(x for x in (stderr.strip(), stdout.strip()) if x).strip()
            snippet = combined[-500:] if len(combined) > 500 else (combined or f"exit code {rc}")
            if defer_on_memory_refusal and memory_gb is not None and not staged_cif.is_file():
                return {"status": "deferred", "reason": snippet, "row": None, "runtime_s": time.monotonic() - t0}
            return _fail_result(snippet)

        pose_metrics = evaluate_mol1_pose(
            acc_path, staged_cif, target_seqs, binder_seq, max_rmsd=_effective_max_rmsd(config)
        )
        if pose_metrics.structure_error:
            reason = pose_metrics.structure_error
            print(f"Warning: Mol-1 pose alignment failed for {design_name}: {reason}", file=sys.stderr, flush=True)
            return _fail_result(reason)
        for warn in pose_metrics.warnings:
            print(f"Warning: Mol-1 pose validation ({design_name}): {warn}", file=sys.stderr, flush=True)

        try:
            metrics = parse_mol1_prediction(
                staged_cif,
                num_target_chains=len(target_seqs),
                n_samples=config.samples,
                max_rmsd=config.max_rmsd,
                pose_metrics=pose_metrics,
                pose_gate=config.pose_gate,
                seed=config.seed,
            )
        except (OSError, ValueError) as exc:
            return _fail_result(f"Failed parsing Mol-1 output for {design_name}: {exc}")

        # Validation succeeded: replace published prediction artifacts atomically.
        _remove_design_files(pred_dir, safe_stem)
        for item in stage_dir.iterdir():
            if item.is_file() and _is_design_prediction_file(item.name, safe_stem):
                os.replace(item, pred_dir / item.name)

        cif_rel = f"{MOL1_PREDICTIONS_SUBDIR}/{safe_stem}.cif"
        full_row = _base_ledger_row(metrics, cif_rel)
        upsert_mol1_score_row(root, full_row)
        return {
            "status": full_row["Mol1_Status"],
            "reason": None,
            "row": full_row,
            "runtime_s": time.monotonic() - t0,
        }
    finally:
        shutil.rmtree(stage_dir, ignore_errors=True)


# ---------------------------------------------------------------------------
# Extracted inline acceptance hook (replaces 114-line nested block in bindcraft.py)
# ---------------------------------------------------------------------------

def maybe_score_design_inline(
    *,
    design_path: str | os.PathLike,
    design_name: str,
    sequence: str,
    accepted_pdb: str | os.PathLike,
    config: Mol1Config | None,
    inline_state: dict[str, object] | None,
    starting_pdb: str | os.PathLike | None = None,
    chains: str | Sequence[str] | None = None,
    design_labels: Sequence[str] | None = None,
    mpnn_data: Sequence[object] | None = None,
    final_csv: str | os.PathLike | None = None,
    design_paths: dict[str, str] | None = None,
    mpnn_csv: str | os.PathLike | None = None,
    final_labels: Sequence[str] | None = None,
    rank_by: str = "Mol1_Interface_ipTM",
    single_worker_gpu: str | None = None,
    flush_metal_cache_fn: Callable[[], object] | None = None,
) -> dict[str, object] | None:
    """Fail-open immediate post-acceptance Mol-1 scoring hook for ``bindcraft.py``."""
    if config is None or not config.enabled or not isinstance(inline_state, dict):
        return None
    if inline_state.get("deferred"):
        return None

    try:
        co_tenants = _contracts.detect_cuda_workers_per_gpu()
        mps_active = _contracts.is_nvidia_mps_active()
        gpu_id = (
            os.environ.get("BINDCRAFT_WORKER_GPU_UUID")
            or single_worker_gpu
            or ((os.environ.get("CUDA_VISIBLE_DEVICES") or "").split(",")[0].strip() or None)
        )
        # Flush freed MLX pool buffers on Apple Silicon BEFORE probing live headroom
        # so pooled inactive buffers do not trigger false deferrals.
        if sys.platform == "darwin" and config.inline_mode != "0" and int(co_tenants) <= 1 and not mps_active:
            if callable(flush_metal_cache_fn):
                try:
                    flush_metal_cache_fn()
                except Exception:
                    pass
            else:
                _default_flush_metal_cache()
        ok, mem_cap, reason = can_score_mol1_inline(
            config, co_tenants=co_tenants, mps_active=mps_active, gpu_id=gpu_id
        )
        if not ok:
            inline_state["deferred"] = True
            print(f"Mol-1 inline deferred ({reason}); will run after worker exit.", flush=True)
            return {"status": "deferred", "reason": reason}

        manifest = inline_state.get("manifest")
        if manifest is None:
            manifest = prepare_mol1_target(
                design_path, starting_pdb, chains, config, fetch_msa=False, allow_write=False
            )
            if not (Path(design_path) / MOL1_DIRNAME / MOL1_MANIFEST_FILENAME).is_file():
                manifest = prepare_mol1_target(
                    design_path, starting_pdb, chains, config, fetch_msa=False, allow_write=True
                )
            inline_state["manifest"] = manifest

        # If use_msa=True but coordinator deferred MSA fetch due to server outage, defer inline too.
        if config.use_msa:
            mol1_dir = Path(design_path) / MOL1_DIRNAME
            need_msa = any(
                len(seq) >= DEFAULT_MOL1_MSA_MIN_CHAIN_LEN and (not rel or not (mol1_dir / rel).is_file())
                for seq, rel in zip(manifest.get("target_seqs") or [], manifest.get("msa_files") or [])
            )
            if need_msa:
                inline_state["deferred"] = True
                print("Mol-1 inline deferred (target MSA not yet cached); will run after worker exit.", flush=True)
                return {"status": "deferred", "reason": "target MSA not yet cached"}

        cf_bin = inline_state.get("cf_bin")
        if cf_bin is None:
            cf_bin = resolve_cf_af3_binary(config.bin_path)
            inline_state["cf_bin"] = cf_bin
        if not cf_bin:
            inline_state["deferred"] = True
            print("Mol-1 inline deferred (cf-af3 binary not found in worker); will run after worker exit.", flush=True)
            return {"status": "deferred", "reason": "cf-af3 binary not found"}

        af2_row = (
            {k: ("" if v is None else str(v)) for k, v in zip(design_labels, mpnn_data)}
            if design_labels and mpnn_data and len(design_labels) == len(mpnn_data)
            else None
        )
        res = score_design_mol1(
            design_path,
            design_name=design_name,
            sequence=sequence,
            accepted_pdb=accepted_pdb,
            manifest=manifest,
            config=config,
            cf_af3_bin=str(cf_bin),
            af2_row=af2_row,
            memory_gb=mem_cap,
            gpu_id=gpu_id,
            defer_on_memory_refusal=True,
        )
        if res.get("status") == "deferred":
            inline_state["deferred"] = True
            print(
                f"Mol-1 inline deferred ({res.get('reason') or 'memory refusal'}); will run after worker exit.",
                flush=True,
            )
            return res

        row = res.get("row")
        if isinstance(row, Mapping):
            if final_csv and design_paths and mpnn_csv and final_labels:
                try:
                    _campaign_state.locked_reconcile_provisional_final_csv(
                        design_paths=design_paths,
                        mpnn_csv=mpnn_csv,
                        final_labels=list(final_labels),
                        final_csv=final_csv,
                        design_labels=list(design_labels or []),
                        rank_by=rank_by,
                        preserve_existing_valid=True,
                    )
                except Exception:
                    pass
            ib_num = _parse_finite(row.get("Mol1_iB_RMSD"))
            if ib_num is None:
                ib_num = _parse_finite(row.get("Mol1_Binder_RMSD"))
            ib_disp = f"{ib_num:.2f}A" if ib_num is not None else "n/a"
            fnat_num = _parse_finite(row.get("Mol1_Fnat"))
            fnat_disp = f" Fnat={fnat_num:.2f}" if fnat_num is not None else ""
            print(
                f"Mol-1 {design_name}: status={row.get('Mol1_Status') or res.get('status')} "
                f"ipTM={row.get('Mol1_Interface_ipTM') or 'n/a'} iB-RMSD={ib_disp}{fnat_disp} "
                f"({res.get('runtime_s', 0.0):.1f}s)",
                flush=True,
            )
            if res.get("status") == "failed" and res.get("reason"):
                print(f"  Mol-1 error ({design_name}): {res['reason']}", file=sys.stderr, flush=True)
        return res
    except Exception as exc:
        inline_state["deferred"] = True
        print(f"Mol-1 inline deferred (error: {exc}); will run after worker exit.", flush=True)
        return {"status": "deferred", "reason": str(exc)}


# ---------------------------------------------------------------------------
# Post-worker & standalone catch-up runner (single-flight warmup + multi-GPU)
# ---------------------------------------------------------------------------

def _load_mpnn_rows_by_design(mpnn_csv: str | os.PathLike | None) -> dict[str, dict[str, str]]:
    if not mpnn_csv:
        return {}
    path = Path(mpnn_csv)
    if not path.is_file() or path.stat().st_size == 0:
        return {}
    out: dict[str, dict[str, str]] = {}
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if not isinstance(row, dict):
                continue
            dname = (row.get("Design") or row.get("\ufeffDesign") or "").strip()
            if not dname:
                continue
            # Prefer highest AF2 i_pTM if duplicate rows exist.
            prev = out.get(dname)
            if prev is None or (_parse_finite(row.get("Average_i_pTM")) or -1.0) > (_parse_finite(prev.get("Average_i_pTM")) or -1.0):
                out[dname] = {k.lstrip("\ufeff"): ("" if v is None else str(v).strip()) for k, v in row.items() if k}
    return out


def _is_valid_mol1_cache_entry(
    row: Mapping[str, str] | None,
    *,
    cif_path: Path,
    sequence: str,
    prediction_hash: str,
    n_samples: int,
    seed: int | None = None,
    legacy_prediction_hash: str = "",
) -> bool:
    """Unified fold-cache validity check for both public ledger and private pool rows."""
    if not row:
        return False
    status = (row.get("Mol1_Status") or "").strip()
    if status not in _VALID_SCORED_STATUSES:
        return False
    if (row.get("Sequence") or "").strip().upper() != sequence.strip().upper():
        return False
    row_hash = (row.get("Mol1_Prediction_Hash") or "").strip()
    valid_hashes = {prediction_hash} if prediction_hash else set()
    if legacy_prediction_hash:
        valid_hashes.add(legacy_prediction_hash)
    if not row_hash or row_hash not in valid_hashes:
        return False
    if not cif_path.is_file() or cif_path.stat().st_size == 0:
        return False
    stem = cif_path.with_suffix("")
    if not Path(f"{stem}_summary_confidences.json").is_file():
        return False
    if n_samples > 1:
        sample_paths = _sample_summary_paths(stem, n_samples, seed=seed)
        if not all(p.is_file() for p in sample_paths):
            return False
    return True


def _refresh_cached_pose_row(
    row: Mapping[str, str],
    *,
    cif_path: Path,
    ref_pdb: Path,
    target_seqs: Sequence[str],
    sequence: str,
    config: Mol1Config,
    prediction_hash: str,
    verify_structure: bool = False,
) -> tuple[dict[str, str] | None, bool, bool]:
    """Recompute interface pose metrics locally when needed and reapply the current pose gate.

    Returns ``(updated_row_or_none, row_changed, gate_or_pose_changed)``. Returns ``None`` for
    the row if local structure/sequence validation fails or refreshed status is invalid so the
    caller can treat the entry as a cache miss and re-fold cleanly.
    """
    updated = dict(row)
    changed = False
    regated = False

    cur_status = (updated.get("Mol1_Status") or "").strip()
    ref_stat = _file_stat_token(ref_pdb)
    stored_stat = (updated.get("Mol1_Accepted_Stat") or "").strip()
    eff_max = _effective_max_rmsd(config)
    new_max_str = _fmt_exact_float(eff_max)
    stored_max_str = (updated.get("Mol1_Max_RMSD") or "").strip()

    ib_val = _parse_finite(updated.get("Mol1_iB_RMSD"))
    epi_val = _parse_finite(updated.get("Mol1_Epitope_RMSD"))
    fnat_val = _parse_finite(updated.get("Mol1_Fnat"))
    has_iface = (
        ib_val is not None
        and epi_val is not None
        and fnat_val is not None
        and bool((updated.get("Mol1_Ref_Contacts") or "").strip())
    )

    need_recompute = (
        verify_structure
        or (bool(ref_stat) and stored_stat != ref_stat)
        or (not has_iface)
        or (cur_status == "unverified_pose")
        or _pose_field_changed(stored_max_str, new_max_str)
    )

    raw_clash = _parse_finite(updated.get("Mol1_has_clash"))
    clash_val = (1 if raw_clash > 0 else 0) if raw_clash is not None else None

    if need_recompute:
        pose_metrics = evaluate_mol1_pose(
            ref_pdb, cif_path, target_seqs, sequence, max_rmsd=eff_max
        )
        if pose_metrics.structure_error:
            return None, False, False
        for col, val in _format_pose_metrics_fields(pose_metrics).items():
            if _pose_field_changed(updated.get(col), val):
                updated[col] = val
                changed = True
                regated = True
        if ref_stat and stored_stat != ref_stat:
            updated["Mol1_Accepted_Stat"] = ref_stat
            changed = True
        if ref_pdb.name and (updated.get("Mol1_Accepted_PDB") or "").strip() != ref_pdb.name:
            updated["Mol1_Accepted_PDB"] = ref_pdb.name
            changed = True
        pose_pass_int, new_status = classify_mol1_state(
            has_clash=clash_val,
            pose_metrics=pose_metrics,
            max_rmsd=config.max_rmsd,
            pose_gate=config.pose_gate,
        )
    else:
        pose_pass_int, new_status = classify_mol1_state(
            has_clash=clash_val,
            ib_rmsd=ib_val,
            epitope_rmsd=epi_val,
            fnat=fnat_val,
            interface_supported=True,
            max_rmsd=config.max_rmsd,
            pose_gate=config.pose_gate,
        )

    if new_status not in _VALID_SCORED_STATUSES:
        return None, False, False

    new_pass = "" if pose_pass_int is None else str(pose_pass_int)
    if (
        (updated.get("Mol1_Status") or "").strip() != new_status
        or (updated.get("Mol1_Pose_Pass") or "").strip() != new_pass
        or _pose_field_changed(stored_max_str, new_max_str)
    ):
        updated["Mol1_Status"] = new_status
        updated["Mol1_Pose_Pass"] = new_pass
        updated["Mol1_Max_RMSD"] = new_max_str
        changed = True
        regated = True

    if prediction_hash and (updated.get("Mol1_Prediction_Hash") or "").strip() != prediction_hash:
        updated["Mol1_Prediction_Hash"] = prediction_hash
        changed = True

    return updated, changed, regated


def run_mol1_catchup(
    design_path: str | os.PathLike,
    *,
    config: Mol1Config,
    starting_pdb: str | os.PathLike | None = None,
    chains: str | Sequence[str] | None = None,
    mpnn_csv: str | os.PathLike | None = None,
    design_paths: dict[str, str] | None = None,
    cf_af3_bin: str | None = None,
    gpu_ids: Sequence[str] | None = None,
    top_n: int | None = None,
    skip_force_designs: Collection[str] | None = None,
    check_cancelled: Callable[[], bool] | None = None,
    fetch_msa_fn: Callable[[str, str | None], str] | None = None,
) -> dict[str, object]:
    """Score all unscored/stale accepted designs with Mol-1 and re-gate cached entries."""
    if top_n is not None:
        top_n = int(top_n)
        if top_n <= 0:
            raise ValueError(f"--top must be >= 1, got {top_n}")
    root = _abs_path(design_path)
    dpaths = (
        {k: str(_abs_path(v)) for k, v in design_paths.items()}
        if design_paths
        else {"Accepted": str(root / "Accepted")}
    )
    accepted_dir = Path(dpaths["Accepted"])
    binder_map = _campaign_state.valid_accepted_pdb_map(dpaths)
    skip_force_set = {str(d).strip() for d in (skip_force_designs or ()) if str(d).strip()}

    if not binder_map:
        return {
            "total": 0, "attempted": 0, "scored": 0, "cached": 0, "re_gated": 0,
            "ok": 0, "unverified_pose": 0, "pose_mismatch": 0, "clash": 0, "failed": 0,
            "prediction_hash": "", "scores_csv": str(root / MOL1_DIRNAME / MOL1_SCORES_FILENAME),
        }

    mpnn_by_design = _load_mpnn_rows_by_design(mpnn_csv or (root / "mpnn_design_stats.csv"))
    candidates: list[tuple[str, str, Path, dict[str, str] | None]] = []
    for dname in sorted(binder_map):
        pdb_path = accepted_dir / binder_map[dname]
        af2_row = mpnn_by_design.get(dname)
        seq = (af2_row.get("Sequence") or "").strip().upper() if af2_row else ""
        if not seq:
            if mpnn_by_design and af2_row is None:
                print(
                    f"Warning: accepted design {dname} missing from mpnn_design_stats.csv; "
                    "extracting binder sequence directly from Accepted PDB.",
                    file=sys.stderr,
                    flush=True,
                )
            parsed_acc = _parse_structure_chains(pdb_path)
            if len(parsed_acc) >= 2:
                seq = parsed_acc[-1].sequence
        if not seq:
            print(f"Warning: could not determine binder sequence for {dname}; skipping.", file=sys.stderr, flush=True)
            continue
        candidates.append((dname, seq, pdb_path, af2_row))

    all_active_names = {c[0] for c in candidates}
    if top_n is not None and len(candidates) > top_n:
        def _af2_sort_key(cand: tuple[str, str, Path, dict[str, str] | None]) -> tuple[int, float, str]:
            val = _parse_finite((cand[3] or {}).get("Average_i_pTM"))
            return (0, -val, cand[0]) if val is not None else (1, 0.0, cand[0])

        candidates.sort(key=_af2_sort_key)
        candidates = candidates[:top_n]
        print(
            f"Mol-1: restricting scoring to top {len(candidates)}/{len(all_active_names)} "
            "accepted designs by AF2 Average_i_pTM.",
            flush=True,
        )

    # Load existing ledger strictly (never silently wipe on read error).
    existing_ledger = _campaign_state.load_mol1_scores_by_design(root, strict_errors=True, full_rows=True)
    resolved_bin = cf_af3_bin or resolve_cf_af3_binary(config.bin_path)

    mol1_dir_root = root / MOL1_DIRNAME

    def _partition_cache(pred_hash: str, legacy_hash: str) -> tuple[list[tuple], list[tuple]]:
        cached, todo = [], []
        for cand in candidates:
            dname, seq, _pdb, _af2 = cand
            row = existing_ledger.get(dname)
            cif_path = _resolve_cached_cif(mol1_dir_root, row, dname) if row else Path()
            allow_cache = (not config.force) or (dname in skip_force_set)
            if allow_cache and row and _is_valid_mol1_cache_entry(
                row,
                cif_path=cif_path,
                sequence=seq,
                prediction_hash=pred_hash,
                legacy_prediction_hash=legacy_hash,
                n_samples=config.samples,
                seed=config.seed,
            ):
                cached.append(cand)
            else:
                todo.append(cand)
        return cached, todo

    manifest_ro = prepare_mol1_target(
        root, starting_pdb, chains, config, cf_af3_bin=resolved_bin, fetch_msa=False, allow_write=False
    )
    pred_hash_ro = str(manifest_ro.get("prediction_hash") or "")
    legacy_hash_ro = str(manifest_ro.get("legacy_v2_prediction_hash") or "")
    cached_cands, pending = _partition_cache(pred_hash_ro, legacy_hash_ro)

    manifest = manifest_ro
    pred_hash = pred_hash_ro
    legacy_hash = legacy_hash_ro
    if pending:
        resolved_bin = preflight_mol1(config, starting_pdb=starting_pdb, chains=chains)
        manifest = prepare_mol1_target(
            root,
            starting_pdb,
            chains,
            config,
            cf_af3_bin=resolved_bin,
            fetch_msa=config.use_msa,
            fetch_msa_fn=fetch_msa_fn,
            check_cancelled=check_cancelled,
        )
        pred_hash = str(manifest.get("prediction_hash") or "")
        legacy_hash = str(manifest.get("legacy_v2_prediction_hash") or "")
        if pred_hash != pred_hash_ro:
            cached_cands, pending = _partition_cache(pred_hash, legacy_hash)

    # Recompute RMSD locally if reference PDB changed, reapply current max_rmsd gate, and upgrade v2 hashes.
    re_gated_count = 0
    cached_names: list[str] = []
    target_seqs_cur = list(manifest.get("target_seqs") or [])
    for cand in cached_cands:
        dname, seq, pdb_path, _af2 = cand
        row = existing_ledger.get(dname)
        cif_path = _resolve_cached_cif(mol1_dir_root, row, dname)
        updated_row, changed, regated_flag = _refresh_cached_pose_row(
            row or {},
            cif_path=cif_path,
            ref_pdb=pdb_path,
            target_seqs=target_seqs_cur,
            sequence=seq,
            config=config,
            prediction_hash=pred_hash,
            verify_structure=True,
        )
        if updated_row is None:
            pending.append(cand)
            continue
        cached_names.append(dname)
        if changed:
            upsert_mol1_score_row(root, updated_row)
            existing_ledger[dname] = updated_row
        if regated_flag:
            re_gated_count += 1

    # If a local RMSD refresh demoted a cached item back to pending, ensure preflight/manifest are ready.
    if pending and manifest is manifest_ro:
        resolved_bin = preflight_mol1(config, starting_pdb=starting_pdb, chains=chains)
        manifest = prepare_mol1_target(
            root,
            starting_pdb,
            chains,
            config,
            cf_af3_bin=resolved_bin,
            fetch_msa=config.use_msa,
            fetch_msa_fn=fetch_msa_fn,
            check_cancelled=check_cancelled,
        )
        pred_hash = str(manifest.get("prediction_hash") or "")

    attempted = len(pending)
    scored_non_failed = 0
    failed_count = 0
    completed_idx = 0
    total_pending = len(pending)

    def _run_one(cand: tuple[str, str, Path, dict[str, str] | None], gpu: str | None) -> tuple[str, dict[str, object]]:
        dname, seq, pdb_path, af2_row = cand
        res = score_design_mol1(
            root,
            design_name=dname,
            sequence=seq,
            accepted_pdb=pdb_path,
            manifest=manifest,
            config=config,
            cf_af3_bin=str(resolved_bin),
            af2_row=af2_row,
            gpu_id=gpu,
            check_cancelled=check_cancelled,
        )
        return dname, res

    def _record_result(dname: str, res: dict[str, object]) -> None:
        nonlocal completed_idx, scored_non_failed, failed_count
        completed_idx += 1
        st = str(res.get("status") or "failed")
        row = res.get("row") if isinstance(res.get("row"), Mapping) else {}
        iptm = row.get("Mol1_Interface_ipTM") or "n/a"
        ib_val = _parse_finite(row.get("Mol1_iB_RMSD"))
        if ib_val is None:
            ib_val = _parse_finite(row.get("Mol1_Binder_RMSD"))
        ib_disp = f"{ib_val:.2f}A" if ib_val is not None else "n/a"
        fnat_val = _parse_finite(row.get("Mol1_Fnat"))
        fnat_disp = f" Fnat={fnat_val:.2f}" if fnat_val is not None else ""
        rt = float(res.get("runtime_s") or 0.0)
        print(
            f"[{completed_idx}/{total_pending}] Mol-1 {dname}: status={st} "
            f"ipTM={iptm} iB-RMSD={ib_disp}{fnat_disp} ({rt:.1f}s)",
            flush=True,
        )
        if st == "failed":
            failed_count += 1
            reason = str(res.get("reason") or "unknown error")
            print(f"  Mol-1 failed ({dname}): {reason}", file=sys.stderr, flush=True)
        else:
            scored_non_failed += 1

    def _run_catchup_chunk(
        chunk: list[tuple[str, str, Path, dict[str, str] | None]],
        gpu: str | None,
    ) -> list[tuple[str, dict[str, object]]]:
        """Run a catch-up chunk in one HBM-resident ``cf-af3 --batch`` call on TPU when eligible."""
        abs_cf_bin = _abs_bin_arg(str(resolved_bin))
        is_tpu_chunk = bool(
            (gpu is not None and _design_workers._is_tpu_gpu_id(gpu))
            or _design_workers._tpu_active()
        )
        can_batch = bool(is_tpu_chunk and len(chunk) >= 2 and supports_cf_af3_batch(abs_cf_bin))
        if not can_batch:
            return [_run_one(cand, gpu) for cand in chunk]

        mol1_dir = root / MOL1_DIRNAME
        pred_dir = mol1_dir / MOL1_PREDICTIONS_SUBDIR
        pred_dir.mkdir(parents=True, exist_ok=True)
        target_seqs = list(manifest["target_seqs"])
        tmpl_spec = _resolve_template_spec(root, manifest) if config.use_template else ""
        msa_rels = list(manifest.get("msa_files") or []) if config.use_msa else []
        use_msa_arg = bool(config.use_msa and any(bool(r) for r in msa_rels))
        batch_root = _abs_path(tempfile.mkdtemp(dir=pred_dir, prefix=".tmp_catchup_batch_"))
        try:
            if any(ch.isspace() for ch in str(batch_root)) or (tmpl_spec and any(ch.isspace() for ch in tmpl_spec)):
                return [_run_one(cand, gpu) for cand in chunk]
            if use_msa_arg and any(rel and any(ch.isspace() for ch in str(_abs_path(mol1_dir / rel))) for rel in msa_rels):
                return [_run_one(cand, gpu) for cand in chunk]

            lines: list[str] = []
            staged: list[tuple[tuple[str, str, Path, dict[str, str] | None], Path, str]] = []
            short_a3m: dict[int, Path] = {}
            if use_msa_arg:
                for idx, (seq, rel) in enumerate(zip(target_seqs, msa_rels)):
                    if not (rel and (mol1_dir / rel).is_file()):
                        sp = batch_root / f"target_short_{idx}.a3m"
                        sp.write_text(f">query\n{seq}\n", encoding="utf-8")
                        short_a3m[idx] = sp
            for cand in chunk:
                dname, seq, _pdb_path, _af2_row = cand
                bseq = seq.strip().upper()
                safe_stem = _sanitize_token(dname)
                out_cif = batch_root / f"{safe_stem}.cif"
                parts = [str(out_cif), f"--sequence={':'.join([*target_seqs, bseq])}"]
                if tmpl_spec:
                    parts.append(f"--template={tmpl_spec}")
                if use_msa_arg:
                    ba3m = batch_root / f"{safe_stem}_binder.a3m"
                    ba3m.write_text(f">query\n{bseq}\n", encoding="utf-8")
                    a3ms = [
                        str(_abs_path(mol1_dir / rel)) if (rel and (mol1_dir / rel).is_file()) else str(_abs_path(short_a3m[i]))
                        for i, rel in enumerate(msa_rels)
                    ]
                    a3ms.append(str(_abs_path(ba3m)))
                    parts.append(f"--a3m={','.join(a3ms)}")
                lines.append(" ".join(parts))
                staged.append((cand, out_cif, safe_stem))

            batch_file = batch_root / "batch.txt"
            batch_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
            cmd = [
                abs_cf_bin,
                "--model=mol1",
                f"--batch={batch_file}",
                f"--recycles={int(config.recycles)}",
                f"--steps={int(config.steps)}",
                f"--samples={int(config.samples)}",
                f"--seed={int(config.seed)}",
            ]
            if config.no_fp8:
                cmd.append("--no-fp8")
            if config.weights_dir:
                cmd.append(f"--weights-dir={_abs_path(config.weights_dir)}")
            per_item_t = _effective_timeout("BINDCRAFT_MOL1_FOLD_TIMEOUT_SECONDS", DEFAULT_MOL1_FOLD_TIMEOUT_SECONDS)
            t_b0 = time.monotonic()
            try:
                _run_subprocess_bounded(
                    cmd,
                    env=_subprocess_env_for_gpu(gpu),
                    cwd=batch_root,
                    timeout_seconds=per_item_t * len(chunk),
                    check_cancelled=check_cancelled,
                )
            except (TimeoutError, OSError):
                pass
            per_rt = (time.monotonic() - t_b0) / max(len(chunk), 1)

            results: list[tuple[str, dict[str, object]]] = []
            for cand, out_cif, safe_stem in staged:
                dname, seq, pdb_path, af2_row = cand
                if not out_cif.is_file():
                    results.append(_run_one(cand, gpu))
                    continue
                acc_path = _abs_path(pdb_path)
                bseq = seq.strip().upper()
                pose_metrics = evaluate_mol1_pose(
                    acc_path, out_cif, target_seqs, bseq, max_rmsd=_effective_max_rmsd(config)
                )
                if pose_metrics.structure_error:
                    results.append(_run_one(cand, gpu))
                    continue
                try:
                    metrics = parse_mol1_prediction(
                        out_cif,
                        num_target_chains=len(target_seqs),
                        n_samples=config.samples,
                        max_rmsd=config.max_rmsd,
                        pose_metrics=pose_metrics,
                        pose_gate=config.pose_gate,
                        seed=config.seed,
                    )
                except (OSError, ValueError):
                    results.append(_run_one(cand, gpu))
                    continue
                _remove_design_files(pred_dir, safe_stem)
                for fitem in batch_root.iterdir():
                    if fitem.is_file() and _is_design_prediction_file(fitem.name, safe_stem):
                        os.replace(fitem, pred_dir / fitem.name)
                row: dict[str, str] = {col: "" for col in MOL1_LEDGER_COLUMNS}
                row.update({
                    "Design": dname,
                    "Sequence": bseq,
                    "Mol1_Samples": str(config.samples),
                    "Mol1_Recycles": str(config.recycles),
                    "Mol1_MSA_Mode": "target_cached" if config.use_msa else "none",
                    "Mol1_Template": "1" if config.use_template else "0",
                    "Mol1_Max_RMSD": _fmt_exact_float(_effective_max_rmsd(config)),
                    "Mol1_Prediction_Hash": pred_hash,
                    "Mol1_Accepted_Stat": _file_stat_token(acc_path),
                    "Mol1_Runtime_s": f"{per_rt:.2f}",
                    "Mol1_CIF": f"{MOL1_PREDICTIONS_SUBDIR}/{safe_stem}.cif",
                    "Mol1_Accepted_PDB": str(acc_path.name),
                    "AF2_Average_i_pTM": str((af2_row or {}).get("Average_i_pTM") or ""),
                    "AF2_Average_ipSAE": str((af2_row or {}).get("Average_ipSAE") or ""),
                })
                for col in MOL1_SCORE_COLUMNS:
                    if col in metrics:
                        row[col] = str(metrics[col])
                upsert_mol1_score_row(root, row)
                results.append((dname, {"status": row["Mol1_Status"], "reason": None, "row": row, "runtime_s": per_rt}))
            return results
        finally:
            shutil.rmtree(batch_root, ignore_errors=True)

    clean_gpus = [str(g).strip() for g in (gpu_ids or []) if str(g).strip()]
    if pending:
        # Single-flight first design only when weights are NOT already verified locally.
        remaining = list(pending)
        if len(clean_gpus) > 1 and len(remaining) > 1 and not _mol1_weights_already_cached(config.weights_dir):
            first_cand = remaining.pop(0)
            dname, res = _run_one(first_cand, clean_gpus[0])
            _record_result(dname, res)

        if len(clean_gpus) <= 1 or len(remaining) <= 1:
            single_gpu = clean_gpus[0] if clean_gpus else None
            if check_cancelled is not None and check_cancelled():
                raise InterruptedError("Mol-1 catch-up cancelled")
            for dname, res in _run_catchup_chunk(remaining, single_gpu):
                _record_result(dname, res)
        elif any(_design_workers._is_tpu_gpu_id(g) for g in clean_gpus) or _design_workers._tpu_active():
            # Shard across TPU chips so each chip runs one HBM-resident --batch process.
            shards: list[list[tuple[str, str, Path, dict[str, str] | None]]] = [[] for _ in clean_gpus]
            for idx, cand in enumerate(remaining):
                shards[idx % len(clean_gpus)].append(cand)
            record_lock = threading.Lock()
            with ThreadPoolExecutor(max_workers=len(clean_gpus)) as pool:
                futs = [
                    pool.submit(_run_catchup_chunk, shard, gpu)
                    for gpu, shard in zip(clean_gpus, shards)
                    if shard
                ]
                for fut in as_completed(futs):
                    for dname, res in fut.result():
                        with record_lock:
                            _record_result(dname, res)
        else:
            work_q: queue.Queue = queue.Queue()
            for cand in remaining:
                work_q.put(cand)
            record_lock = threading.Lock()
            cancelled_err: list[BaseException] = []

            def _run_gpu_worker(gpu: str) -> None:
                while not cancelled_err:
                    if check_cancelled is not None and check_cancelled():
                        cancelled_err.append(InterruptedError("Mol-1 catch-up cancelled"))
                        return
                    try:
                        cand = work_q.get_nowait()
                    except queue.Empty:
                        return
                    try:
                        dname, res = _run_one(cand, gpu)
                    except InterruptedError as exc:
                        cancelled_err.append(exc)
                        return
                    except Exception as exc:
                        dname, res = cand[0], {"status": "failed", "reason": str(exc), "row": None, "runtime_s": 0.0}
                    with record_lock:
                        _record_result(dname, res)

            with ThreadPoolExecutor(max_workers=len(clean_gpus)) as pool:
                futs = [pool.submit(_run_gpu_worker, g) for g in clean_gpus]
                for fut in as_completed(futs):
                    fut.result()
            if cancelled_err:
                raise cancelled_err[0]

    # Prune deleted designs and incompatible-hash rows, and uniformly re-gate all compatible
    # cached rows (including legacy v2 hashes and entries outside --top N) ONLY when this run
    # actually produced or reused at least one valid score under the current config.
    has_valid_active = scored_non_failed > 0 or len(cached_names) > 0
    if has_valid_active:
        on_disk_manifest = load_mol1_manifest(root)
        if (
            on_disk_manifest is not None
            and list(on_disk_manifest.get("target_seqs") or []) != list(manifest.get("target_seqs") or [])
        ):
            # Restore on-disk target_manifest.json if a prior failed incompatible target run left stale target_seqs.
            prepare_mol1_target(
                root,
                starting_pdb,
                chains,
                config,
                cf_af3_bin=resolved_bin,
                fetch_msa=False,
                allow_write=True,
            )
    active_hash_filter = pred_hash if has_valid_active else None
    final_counts = regate_mol1_scores_offline(
        root,
        max_rmsd=_effective_max_rmsd(config) if has_valid_active else None,
        pose_gate=config.pose_gate if has_valid_active else None,
        active_designs=all_active_names if has_valid_active else None,
        expected_prediction_hash=active_hash_filter,
        legacy_prediction_hash=(legacy_hash if has_valid_active else None),
        target_seqs=(list(manifest.get("target_seqs") or []) if has_valid_active else None),
    )
    re_gated_count += final_counts["re_gated"]
    return {
        "total": len(candidates),
        "attempted": attempted,
        "scored": scored_non_failed,
        "cached": len(cached_names),
        "re_gated": re_gated_count,
        "ok": final_counts["ok"],
        "unverified_pose": final_counts["unverified_pose"],
        "pose_mismatch": final_counts["pose_mismatch"],
        "clash": final_counts["clash"],
        "failed": max(failed_count, final_counts["failed"]),
        "prediction_hash": str(manifest.get("prediction_hash") or ""),
        "scores_csv": str(root / MOL1_DIRNAME / MOL1_SCORES_FILENAME),
    }


# ---------------------------------------------------------------------------
# Shared terminal summary table (used by bindcraft.py and rescore CLI)
# ---------------------------------------------------------------------------

def format_mol1_summary_table(
    rows: Sequence[Mapping[str, str]],
    *,
    rank_by: str = "mol1",
    limit: int = 10,
) -> str:
    """Format a compact terminal summary table showing active Mol-1 + AF2 metrics."""
    if not rows:
        return "No scored designs to display."
    is_ipsae = str(rank_by).strip() in ("ipSAE", "Average_ipSAE")
    af2_label = "AF2_ipSAE" if is_ipsae else "AF2_i_pTM"
    lines = [f"\nTop {min(limit, len(rows))} designs (rank_by={rank_by}):"]
    header = (
        f"  {'Rank':<6} {'Design':<34} {'Status':<16} {'Mol1_i_ipTM':<12} "
        f"{'iB_RMSD':<8} {'Fnat':<6} {af2_label:<10}"
    )
    lines.append(header)
    lines.append("  " + "-" * (len(header) - 2))
    for row in rows[:limit]:
        rank_val = (row.get("Rank") or row.get("Mol1_Rank") or "-").strip() or "-"
        design_val = (row.get("Design") or "").strip()
        status_val = (row.get("Mol1_Status") or "").strip() or "-"
        mol1_iptm = (row.get("Mol1_Interface_ipTM") or "").strip() or "-"
        ib_num = _parse_finite(row.get("Mol1_iB_RMSD"))
        if ib_num is None:
            ib_num = _parse_finite(row.get("Mol1_Binder_RMSD"))
        ib_disp = f"{ib_num:.2f}" if ib_num is not None else "-"
        fnat_num = _parse_finite(row.get("Mol1_Fnat"))
        fnat_disp = f"{fnat_num:.2f}" if fnat_num is not None else "-"
        af2_val = (
            (row.get("Average_ipSAE") or row.get("AF2_Average_ipSAE") or "").strip()
            if is_ipsae
            else (row.get("Average_i_pTM") or row.get("AF2_Average_i_pTM") or "").strip()
        ) or "-"
        lines.append(
            f"  {rank_val:<6} {design_val:<34} {status_val:<16} {mol1_iptm:<12} "
            f"{ib_disp:<8} {fnat_disp:<6} {af2_val:<10}"
        )
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Architecture 2: Private per-backbone Mol-1 pool staging, batched scoring,
# and crash-safe winner promotion (single post-worker coordinator path)
# ---------------------------------------------------------------------------

def supports_cf_af3_batch(cf_af3_bin: str) -> bool:
    """Return True if ``cf-af3 --help`` advertises ``--batch`` support (cached per binary)."""
    resolved = str(Path(cf_af3_bin).resolve()) if cf_af3_bin else ""
    mtime: float | None = None
    try:
        mtime = Path(resolved).stat().st_mtime
    except OSError:
        pass
    cache_key = (resolved, mtime)
    if cache_key in _BATCH_SUPPORT_CACHE:
        return _BATCH_SUPPORT_CACHE[cache_key]
    try:
        proc = subprocess.run(
            [cf_af3_bin, "--help"],
            capture_output=True,
            text=True,
            timeout=15.0,
            check=False,
        )
        combined = f"{proc.stdout or ''}\n{proc.stderr or ''}"
        supported = "--batch" in combined
    except (OSError, subprocess.SubprocessError):
        supported = False
    _BATCH_SUPPORT_CACHE[cache_key] = supported
    return supported


def _pool_dir_for_trajectory(design_path: str | os.PathLike, trajectory_name: str) -> Path:
    return Path(design_path) / MOL1_DIRNAME / MOL1_POOL_SUBDIR / _sanitize_token(trajectory_name)


def stage_mol1_pool_candidate(
    design_path: str | os.PathLike,
    *,
    trajectory_name: str,
    design_name: str,
    sequence: str,
    ordinal: int,
    relaxed_pdb: str | os.PathLike,
    af2_iptm: object = None,
    af2_ipsae: object = None,
    best_model_number: int | None = None,
) -> dict[str, object]:
    """Atomically copy one filter-passing relaxed AF2 PDB into ``Mol1/Pool/<traj>/``."""
    root = Path(design_path)
    src = Path(relaxed_pdb)
    if not src.name.endswith(".pdb") or not _campaign_state.is_valid_accepted_pdb_path(src):
        raise OSError(f"Cannot stage invalid or empty relaxed PDB for Mol-1 pool: {src}")
    pdb_match = _campaign_state.ACCEPTED_PDB_RE.fullmatch(src.name)
    if not pdb_match or pdb_match.group(1) != str(design_name).strip():
        raise ValueError(
            f"Staged relaxed PDB filename {src.name!r} does not match design {design_name!r}"
        )
    pdir = _pool_dir_for_trajectory(root, trajectory_name)
    pdir.mkdir(parents=True, exist_ok=True)
    dst = pdir / src.name
    _campaign_state.atomic_copy_file(src, dst)
    if not dst.is_file() or dst.stat().st_size <= 0:
        raise OSError(f"Staged Mol-1 pool PDB copy produced invalid or empty file: {dst}")

    rel_pdb = str(dst.relative_to(root))
    return {
        "design": str(design_name).strip(),
        "sequence": str(sequence).strip().upper(),
        "ordinal": int(ordinal),
        "pdb_rel": rel_pdb,
        "af2_iptm": ("" if af2_iptm is None else str(af2_iptm)),
        "af2_ipsae": ("" if af2_ipsae is None else str(af2_ipsae)),
        "best_model_number": int(best_model_number) if best_model_number is not None else None,
    }


def write_mol1_pool_manifest(
    design_path: str | os.PathLike,
    *,
    trajectory_name: str,
    invocation_id: str | None,
    candidates: Sequence[Mapping[str, object]],
    complete: bool = True,
) -> str:
    """Atomically write ``Mol1/Pool/<traj>/pool.json`` and return its path relative to ``design_path``."""
    root = Path(design_path)
    pdir = _pool_dir_for_trajectory(root, trajectory_name)
    pdir.mkdir(parents=True, exist_ok=True)
    manifest_path = pdir / MOL1_POOL_MANIFEST_FILENAME
    payload = {
        "schema_version": 1,
        "trajectory": str(trajectory_name).strip(),
        "invocation_id": invocation_id,
        "complete": bool(complete),
        "candidates": [dict(c) for c in candidates],
    }
    _campaign_state.atomic_write_json(manifest_path, payload)
    return str(manifest_path.relative_to(root))


def _load_pool_manifest(design_path: Path, pool_entry: Mapping[str, object]) -> tuple[Path, dict[str, object]]:
    rel = str(pool_entry.get("manifest_rel") or "").strip()
    if not rel:
        raise Mol1PoolSelectionError(f"Mol-1 pool {pool_entry.get('trajectory')!r} missing manifest_rel")
    mpath = _abs_path(design_path) / rel
    if not mpath.is_file():
        raise Mol1PoolSelectionError(f"Missing Mol-1 pool manifest: {mpath}")
    try:
        data = json.loads(mpath.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise Mol1PoolSelectionError(f"Unreadable Mol-1 pool manifest {mpath}: {exc}") from exc
    if not isinstance(data, dict) or not data.get("complete"):
        raise Mol1PoolSelectionError(f"Mol-1 pool manifest is incomplete or invalid: {mpath}")
    cands = data.get("candidates")
    if not isinstance(cands, list) or not cands:
        raise Mol1PoolSelectionError(f"Mol-1 pool manifest has no candidates: {mpath}")
    expected_pool_size = max(0, int(pool_entry.get("pool_size", 0) or 0))
    expected_reserved = max(0, int(pool_entry.get("reserved_slots", 0) or 0))
    min_required = max(expected_pool_size, expected_reserved)
    if min_required > 0 and len(cands) < min_required:
        raise Mol1PoolSelectionError(
            f"Mol-1 pool manifest {mpath} truncated: has {len(cands)} candidate(s), "
            f"expected at least {min_required} (pool_size={expected_pool_size}, reserved_slots={expected_reserved})"
        )
    seen_designs: set[str] = set()
    for raw_c in cands:
        if not isinstance(raw_c, dict):
            raise Mol1PoolSelectionError(f"Mol-1 pool manifest {mpath} contains non-dict candidate entry")
        dn = str(raw_c.get("design") or "").strip()
        if not dn or dn in seen_designs:
            raise Mol1PoolSelectionError(
                f"Mol-1 pool manifest {mpath} has blank or duplicate candidate design {dn!r}"
            )
        seen_designs.add(dn)
    return mpath.parent, data


def _load_pool_scores_cache(pool_dir: Path) -> dict[str, dict[str, str]]:
    cache_path = pool_dir / MOL1_POOL_SCORES_FILENAME
    if not cache_path.is_file():
        return {}
    try:
        raw = json.loads(cache_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    if not isinstance(raw, dict):
        return {}
    out: dict[str, dict[str, str]] = {}
    for k, v in raw.items():
        if isinstance(v, dict):
            out[str(k)] = {str(ck): str(cv) for ck, cv in v.items()}
    return out


def _save_pool_scores_cache(pool_dir: Path, scores: Mapping[str, Mapping[str, str]]) -> None:
    cache_path = pool_dir / MOL1_POOL_SCORES_FILENAME
    _campaign_state.atomic_write_json(cache_path, {str(k): dict(v) for k, v in scores.items()})


def _build_pool_ledger_row(
    *,
    design_name: str,
    sequence: str,
    staged_pdb: Path,
    metrics: Mapping[str, str],
    manifest: Mapping[str, object],
    config: Mol1Config,
    runtime_s: float,
    af2_iptm: str = "",
    af2_ipsae: str = "",
) -> dict[str, str]:
    safe_stem = _sanitize_token(design_name)
    row = {col: "" for col in MOL1_LEDGER_COLUMNS}
    row.update({
        "Design": design_name,
        "Sequence": sequence.strip().upper(),
        "Mol1_Samples": str(config.samples),
        "Mol1_Recycles": str(config.recycles),
        "Mol1_MSA_Mode": "target_cached" if config.use_msa else "none",
        "Mol1_Template": "1" if config.use_template else "0",
        "Mol1_Max_RMSD": _fmt_exact_float(_effective_max_rmsd(config)),
        "Mol1_Prediction_Hash": str(manifest.get("prediction_hash") or ""),
        "Mol1_Accepted_Stat": _file_stat_token(staged_pdb),
        "Mol1_Runtime_s": f"{runtime_s:.2f}",
        "Mol1_CIF": f"{MOL1_PREDICTIONS_SUBDIR}/{safe_stem}.cif",
        "Mol1_Accepted_PDB": staged_pdb.name,
        "AF2_Average_i_pTM": str(af2_iptm or ""),
        "AF2_Average_ipSAE": str(af2_ipsae or ""),
    })
    for col in MOL1_SCORE_COLUMNS:
        if col in metrics:
            row[col] = str(metrics[col])
    return row


def _commit_staged_prediction_to_dir(stage_dir: Path, dst_pred_dir: Path, safe_stem: str) -> None:
    dst_pred_dir.mkdir(parents=True, exist_ok=True)
    _remove_design_files(dst_pred_dir, safe_stem)
    for item in stage_dir.iterdir():
        if item.is_file() and _is_design_prediction_file(item.name, safe_stem):
            os.replace(item, dst_pred_dir / item.name)


def _copy_prediction_files_atomic(src_pred_dir: Path, dst_pred_dir: Path, safe_stem: str) -> None:
    """Atomically copy all Mol-1 prediction files for ``safe_stem`` preserving source files for crash recovery."""
    dst_pred_dir.mkdir(parents=True, exist_ok=True)
    src_files = [
        item for item in sorted(src_pred_dir.iterdir(), key=lambda p: p.name)
        if item.is_file() and _is_design_prediction_file(item.name, safe_stem)
    ]
    if not src_files:
        raise FileNotFoundError(f"Missing private Mol-1 prediction files for {safe_stem!r} in {src_pred_dir}")
    for src_item in src_files:
        _campaign_state.atomic_copy_file(src_item, dst_pred_dir / src_item.name)


def _score_pool_item_single(
    *,
    design_path: Path,
    item: Mapping[str, object],
    manifest: Mapping[str, object],
    config: Mol1Config,
    cf_af3_bin: str,
    gpu_id: str | None = None,
    check_cancelled: Callable[[], bool] | None = None,
    timeout_seconds: float | None = None,
) -> tuple[bool, dict[str, str] | None, str | None]:
    """Score one private pool candidate via single ``cf-af3 --sequence=...`` invocation."""
    t0 = time.monotonic()
    abs_root = _abs_path(design_path)
    dname = str(item["design"])
    binder_seq = str(item["sequence"]).strip().upper()
    staged_pdb = _abs_path(str(item["staged_pdb"]))
    pool_pred_dir = _abs_path(str(item["pool_pred_dir"]))
    pool_pred_dir.mkdir(parents=True, exist_ok=True)
    safe_stem = _sanitize_token(dname)
    target_seqs = list(manifest["target_seqs"])

    stage_dir = _abs_path(tempfile.mkdtemp(dir=pool_pred_dir, prefix=f".tmp_{safe_stem}_"))
    staged_cif = stage_dir / f"{safe_stem}.cif"
    staged_binder_a3m = stage_dir / f"{safe_stem}_binder.a3m"
    try:
        cmd = _build_cf_af3_command(
            cf_af3_bin=cf_af3_bin,
            design_path=abs_root,
            manifest=manifest,
            config=config,
            binder_seq=binder_seq,
            staged_cif=staged_cif,
            staged_binder_a3m=staged_binder_a3m,
        )
        fold_timeout = (
            float(timeout_seconds)
            if timeout_seconds is not None
            else _effective_timeout("BINDCRAFT_MOL1_FOLD_TIMEOUT_SECONDS", DEFAULT_MOL1_FOLD_TIMEOUT_SECONDS)
        )
        try:
            rc, stdout, stderr = _run_subprocess_bounded(
                cmd,
                env=_subprocess_env_for_gpu(gpu_id),
                cwd=stage_dir,
                timeout_seconds=fold_timeout,
                check_cancelled=check_cancelled,
            )
        except (TimeoutError, OSError) as exc:
            return False, None, str(exc)

        if rc != 0 or not staged_cif.is_file():
            combined = "\n".join(x for x in (stderr.strip(), stdout.strip()) if x).strip()
            snippet = combined[-500:] if len(combined) > 500 else (combined or f"exit code {rc}")
            return False, None, snippet

        pose_metrics = evaluate_mol1_pose(
            staged_pdb, staged_cif, target_seqs, binder_seq, max_rmsd=_effective_max_rmsd(config)
        )
        if pose_metrics.structure_error:
            return False, None, pose_metrics.structure_error

        try:
            metrics = parse_mol1_prediction(
                staged_cif,
                num_target_chains=len(target_seqs),
                n_samples=config.samples,
                max_rmsd=config.max_rmsd,
                pose_metrics=pose_metrics,
                pose_gate=config.pose_gate,
                seed=config.seed,
            )
        except (OSError, ValueError) as exc:
            return False, None, f"Failed parsing Mol-1 output for {dname}: {exc}"

        _commit_staged_prediction_to_dir(stage_dir, pool_pred_dir, safe_stem)
        row = _build_pool_ledger_row(
            design_name=dname,
            sequence=binder_seq,
            staged_pdb=staged_pdb,
            metrics=metrics,
            manifest=manifest,
            config=config,
            runtime_s=time.monotonic() - t0,
            af2_iptm=str(item.get("af2_iptm") or ""),
            af2_ipsae=str(item.get("af2_ipsae") or ""),
        )
        return True, row, None
    finally:
        shutil.rmtree(stage_dir, ignore_errors=True)


def _score_pool_chunk_batched(
    *,
    design_path: Path,
    items: Sequence[Mapping[str, object]],
    manifest: Mapping[str, object],
    config: Mol1Config,
    cf_af3_bin: str,
    gpu_id: str | None = None,
    use_batch: bool = True,
    check_cancelled: Callable[[], bool] | None = None,
    timeout_seconds: float | None = None,
    on_item_scored: Callable[[Mapping[str, object], dict[str, str]], None] | None = None,
) -> tuple[dict[str, dict[str, str]], dict[str, str]]:
    """Score a chunk of private pool candidates on one GPU using ``cf-af3 --batch`` with per-item fallback."""
    scored: dict[str, dict[str, str]] = {}
    errors: dict[str, str] = {}
    if not items:
        return scored, errors

    abs_root = _abs_path(design_path)
    mol1_dir = abs_root / MOL1_DIRNAME
    target_seqs = list(manifest["target_seqs"])
    tmpl_spec = _resolve_template_spec(abs_root, manifest) if config.use_template else ""
    msa_rels = list(manifest.get("msa_files") or []) if config.use_msa else []
    use_msa_arg = bool(config.use_msa and any(bool(r) for r in msa_rels))
    abs_cf_bin = _abs_bin_arg(cf_af3_bin)

    can_batch = bool(use_batch and len(items) >= 2 and supports_cf_af3_batch(abs_cf_bin))
    pool_root = mol1_dir / MOL1_POOL_SUBDIR
    pool_root.mkdir(parents=True, exist_ok=True)
    batch_root = _abs_path(tempfile.mkdtemp(dir=pool_root, prefix=".tmp_batch_"))
    try:
        # Check whitespace safety for --batch token parsing (cf-af3 splits batch lines on whitespace).
        if can_batch:
            if any(ch.isspace() for ch in str(batch_root)) or (tmpl_spec and any(ch.isspace() for ch in tmpl_spec)):
                can_batch = False
            elif use_msa_arg:
                for rel in msa_rels:
                    if rel and any(ch.isspace() for ch in str(_abs_path(mol1_dir / rel))):
                        can_batch = False
                        break

        retry_items: list[Mapping[str, object]] = list(items)
        if can_batch:
            t_batch0 = time.monotonic()
            lines: list[str] = []
            staged_entries: list[tuple[Mapping[str, object], Path, str]] = []
            short_a3m_paths: dict[int, Path] = {}
            if use_msa_arg:
                for idx, (seq, rel) in enumerate(zip(target_seqs, msa_rels)):
                    if not (rel and (mol1_dir / rel).is_file()):
                        sp = batch_root / f"target_short_{idx}.a3m"
                        sp.write_text(f">query\n{seq}\n", encoding="utf-8")
                        short_a3m_paths[idx] = sp

            for item in items:
                dname = str(item["design"])
                binder_seq = str(item["sequence"]).strip().upper()
                safe_stem = _sanitize_token(dname)
                out_cif = batch_root / f"{safe_stem}.cif"
                seq_arg = ":".join([*target_seqs, binder_seq])
                parts = [str(out_cif), f"--sequence={seq_arg}"]
                if tmpl_spec:
                    parts.append(f"--template={tmpl_spec}")
                if use_msa_arg:
                    binder_a3m = batch_root / f"{safe_stem}_binder.a3m"
                    binder_a3m.write_text(f">query\n{binder_seq}\n", encoding="utf-8")
                    a3m_parts: list[str] = []
                    for idx, rel in enumerate(msa_rels):
                        if rel and (mol1_dir / rel).is_file():
                            a3m_parts.append(str(_abs_path(mol1_dir / rel)))
                        else:
                            a3m_parts.append(str(_abs_path(short_a3m_paths[idx])))
                    a3m_parts.append(str(_abs_path(binder_a3m)))
                    parts.append(f"--a3m={','.join(a3m_parts)}")
                lines.append(" ".join(parts))
                staged_entries.append((item, out_cif, safe_stem))

            batch_file = batch_root / "batch.txt"
            batch_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
            cmd = [
                abs_cf_bin,
                "--model=mol1",
                f"--batch={batch_file}",
                f"--recycles={int(config.recycles)}",
                f"--steps={int(config.steps)}",
                f"--samples={int(config.samples)}",
                f"--seed={int(config.seed)}",
            ]
            if config.no_fp8:
                cmd.append("--no-fp8")
            if config.weights_dir:
                cmd.append(f"--weights-dir={_abs_path(config.weights_dir)}")

            def _harvest_batch_outputs(per_item_rt: float) -> list[Mapping[str, object]]:
                incomplete: list[Mapping[str, object]] = []
                for item, out_cif, safe_stem in staged_entries:
                    dname = str(item["design"])
                    if dname in scored:
                        continue
                    binder_seq = str(item["sequence"]).strip().upper()
                    staged_pdb = _abs_path(str(item["staged_pdb"]))
                    pool_pred_dir = _abs_path(str(item["pool_pred_dir"]))
                    if not out_cif.is_file():
                        incomplete.append(item)
                        continue
                    pose_metrics = evaluate_mol1_pose(
                        staged_pdb, out_cif, target_seqs, binder_seq, max_rmsd=_effective_max_rmsd(config)
                    )
                    if pose_metrics.structure_error:
                        incomplete.append(item)
                        continue
                    try:
                        metrics = parse_mol1_prediction(
                            out_cif,
                            num_target_chains=len(target_seqs),
                            n_samples=config.samples,
                            max_rmsd=config.max_rmsd,
                            pose_metrics=pose_metrics,
                            pose_gate=config.pose_gate,
                            seed=config.seed,
                        )
                    except (OSError, ValueError):
                        incomplete.append(item)
                        continue
                    _commit_staged_prediction_to_dir(batch_root, pool_pred_dir, safe_stem)
                    row = _build_pool_ledger_row(
                        design_name=dname,
                        sequence=binder_seq,
                        staged_pdb=staged_pdb,
                        metrics=metrics,
                        manifest=manifest,
                        config=config,
                        runtime_s=per_item_rt,
                        af2_iptm=str(item.get("af2_iptm") or ""),
                        af2_ipsae=str(item.get("af2_ipsae") or ""),
                    )
                    scored[dname] = row
                    if on_item_scored is not None:
                        on_item_scored(item, row)
                return incomplete

            per_item_timeout = (
                float(timeout_seconds)
                if timeout_seconds is not None
                else _effective_timeout("BINDCRAFT_MOL1_FOLD_TIMEOUT_SECONDS", DEFAULT_MOL1_FOLD_TIMEOUT_SECONDS)
            )
            batch_timeout = per_item_timeout * max(1, len(items))
            rc = -1
            batch_err_txt = ""
            try:
                rc, stdout, stderr = _run_subprocess_bounded(
                    cmd,
                    env=_subprocess_env_for_gpu(gpu_id),
                    cwd=batch_root,
                    timeout_seconds=batch_timeout,
                    check_cancelled=check_cancelled,
                )
                if rc != 0:
                    combined = "\n".join(x for x in (stderr.strip(), stdout.strip()) if x).strip()
                    batch_err_txt = combined[-400:] if len(combined) > 400 else (combined or f"exit code {rc}")
            except InterruptedError:
                # Preserve any already-completed valid CIFs in private pool cache before propagating cancel.
                dt_cancel = time.monotonic() - t_batch0
                _harvest_batch_outputs(dt_cancel / max(1, len(items)))
                raise
            except (TimeoutError, OSError) as exc:
                batch_err_txt = str(exc)

            dt_batch = time.monotonic() - t_batch0
            retry_items = _harvest_batch_outputs(dt_batch / max(1, len(items)))
            if retry_items and batch_err_txt:
                print(
                    f"Mol-1 batch exited with {len(retry_items)}/{len(items)} incomplete item(s) "
                    f"({batch_err_txt}); retrying unfinished item(s) individually at unchanged depth.",
                    file=sys.stderr,
                    flush=True,
                )

        # Individual fallback/retry for any item not completed by --batch (or when --batch unsupported).
        for item in retry_items:
            if check_cancelled is not None and check_cancelled():
                raise InterruptedError("Mol-1 pool scoring cancelled")
            dname = str(item["design"])
            ok, row, err = _score_pool_item_single(
                design_path=abs_root,
                item=item,
                manifest=manifest,
                config=config,
                cf_af3_bin=abs_cf_bin,
                gpu_id=gpu_id,
                check_cancelled=check_cancelled,
                timeout_seconds=timeout_seconds,
            )
            if ok and row is not None:
                scored[dname] = row
                if on_item_scored is not None:
                    on_item_scored(item, row)
            else:
                errors[dname] = err or "Mol-1 prediction failed"
    finally:
        shutil.rmtree(batch_root, ignore_errors=True)
    return scored, errors


def _copy_winner_optional_visuals(
    design_paths: Mapping[str, str],
    trajectory_name: str,
    advanced_settings: Mapping[str, object] | None,
) -> None:
    if not isinstance(advanced_settings, Mapping):
        return
    if advanced_settings.get("save_design_animations"):
        src_anim = Path(design_paths.get("Trajectory/Animation", "")) / f"{trajectory_name}.html"
        dst_anim_dir = design_paths.get("Accepted/Animation")
        if dst_anim_dir and src_anim.is_file():
            dst_anim = Path(dst_anim_dir) / f"{trajectory_name}.html"
            if not dst_anim.exists():
                Path(dst_anim_dir).mkdir(parents=True, exist_ok=True)
                shutil.copy2(src_anim, dst_anim)
    if advanced_settings.get("save_design_trajectory_plots", False):
        src_plot_dir = Path(design_paths.get("Trajectory/Plots", ""))
        dst_plot_dir = design_paths.get("Accepted/Plots")
        if dst_plot_dir and src_plot_dir.is_dir():
            Path(dst_plot_dir).mkdir(parents=True, exist_ok=True)
            for pf in sorted(src_plot_dir.iterdir(), key=lambda p: p.name):
                if pf.is_file() and pf.name.startswith(trajectory_name) and pf.name.endswith(".png"):
                    dst_p = Path(dst_plot_dir) / pf.name
                    if not dst_p.exists():
                        shutil.copy2(pf, dst_p)


def run_mol1_pool_selection(
    design_path: str | os.PathLike,
    *,
    ledger: object,
    config: Mol1Config,
    design_paths: dict[str, str],
    mpnn_csv: str | os.PathLike,
    final_labels: list[str],
    final_csv: str | os.PathLike,
    design_labels: list[str],
    rank_by: str,
    starting_pdb: str | os.PathLike | None = None,
    chains: str | Sequence[str] | None = None,
    advanced_settings: Mapping[str, object] | None = None,
    cf_af3_bin: str | None = None,
    gpu_ids: Sequence[str] | None = None,
    expected_invocation_id: str | None = None,
    check_cancelled: Callable[[], bool] | None = None,
    fetch_msa_fn: Callable[[str, str | None], str] | None = None,
    timeout_seconds: float | None = None,
) -> dict[str, object]:
    """Score all pending per-backbone Mol-1 pools in batches and atomically promote winners.

    Resumes cleanly under any updated Mol-1 settings:
      1. Skips pools with zero remaining quota and already-published candidates.
      2. Scores all uncached unpublished candidates via ``cf-af3 --model=mol1 --batch``
         (one process per distinct CUDA GPU, or one Metal process) with per-item retry.
      3. Re-gates all cached rows against current ``config.max_rmsd`` and reference PDBs
         before ranking every unpublished candidate in each pool under current settings.
      4. Atomically publishes Mol-1 artifacts/rows and ``Accepted/`` PDBs without
         duplicating ``mpnn_design_stats.csv`` rows, respecting remaining campaign capacity.
      5. Reconciles provisional ``final_design_stats.csv``.
    """
    root = _abs_path(design_path)
    pending_pools = ledger.pending_mol1_pools(design_paths=design_paths)
    if not pending_pools:
        return {
            "pools_processed": 0,
            "candidates_total": 0,
            "candidates_scored": 0,
            "candidates_cached": 0,
            "winners_promoted": 0,
            "qualified_winners": 0,
            "lower_tier_winners": 0,
            "promoted_designs": [],
        }

    already_accepted = _campaign_state.matched_accepted_designs(design_paths, mpnn_csv, strict=False)

    # Load only pools that still have remaining quota > 0; close zero-quota pools immediately.
    loaded_pools: list[dict[str, object]] = []
    for pentry in pending_pools:
        traj = str(pentry["trajectory"])
        pdir, mdata = _load_pool_manifest(root, pentry)
        raw_cands = list(mdata["candidates"])
        done_in_pool = sum(1 for rc in raw_cands if str(rc["design"]).strip() in already_accepted)
        total_quota = max(0, int(pentry.get("reserved_slots", 0) or 0))
        need = max(0, total_quota - done_in_pool)
        if need <= 0:
            ledger.mark_mol1_pool_promoted(
                traj,
                design_paths=design_paths,
                mpnn_csv=mpnn_csv,
                expected_invocation_id=expected_invocation_id,
            )
            continue

        pool_pred_dir = pdir / MOL1_PREDICTIONS_SUBDIR
        pool_scores = _load_pool_scores_cache(pdir)
        cands_by_name: dict[str, dict[str, object]] = {}
        unpublished_cands: list[dict[str, object]] = []
        for raw_c in raw_cands:
            dname = str(raw_c["design"]).strip()
            if dname in already_accepted:
                continue
            rel_pdb = str(raw_c["pdb_rel"])
            staged_pdb = root / rel_pdb
            if not staged_pdb.is_file() or not _campaign_state.is_valid_accepted_pdb_path(staged_pdb):
                raise Mol1PoolSelectionError(
                    f"Staged Mol-1 pool PDB missing or invalid for {dname} ({staged_pdb})"
                )
            item = {
                "trajectory": traj,
                "design": dname,
                "sequence": str(raw_c["sequence"]).strip().upper(),
                "ordinal": int(raw_c.get("ordinal", 0)),
                "staged_pdb": str(staged_pdb),
                "af2_iptm": str(raw_c.get("af2_iptm") or ""),
                "af2_ipsae": str(raw_c.get("af2_ipsae") or ""),
                "pool_dir": str(pdir),
                "pool_pred_dir": str(pool_pred_dir),
            }
            cands_by_name[dname] = item
            unpublished_cands.append(item)
        loaded_pools.append({
            "entry": dict(pentry),
            "trajectory": traj,
            "need": need,
            "pool_dir": pdir,
            "pool_pred_dir": pool_pred_dir,
            "pool_scores": pool_scores,
            "candidates": unpublished_cands,
            "cands_by_name": cands_by_name,
        })

    if not loaded_pools:
        return {
            "pools_processed": 0,
            "candidates_total": 0,
            "candidates_scored": 0,
            "candidates_cached": 0,
            "winners_promoted": 0,
            "qualified_winners": 0,
            "lower_tier_winners": 0,
            "promoted_designs": [],
        }

    # Determine which unpublished candidates need Mol-1 folding (reusing private cache where valid).
    resolved_bin = cf_af3_bin or resolve_cf_af3_binary(config.bin_path)
    manifest_ro = prepare_mol1_target(
        root, starting_pdb, chains, config, cf_af3_bin=resolved_bin, fetch_msa=False, allow_write=False
    )
    pred_hash_ro = str(manifest_ro.get("prediction_hash") or "")
    legacy_hash_ro = str(manifest_ro.get("legacy_v2_prediction_hash") or "")

    def _collect_work(
        pred_hash: str,
        legacy_hash: str,
        target_seqs_cur: Sequence[str],
    ) -> tuple[list[dict[str, object]], int]:
        todo: list[dict[str, object]] = []
        cached = 0
        for pinfo in loaded_pools:
            p_scores: dict[str, dict[str, str]] = pinfo["pool_scores"]
            p_pred_dir: Path = pinfo["pool_pred_dir"]
            scores_dirty = False
            for item in pinfo["candidates"]:
                dname = str(item["design"])
                safe_stem = _sanitize_token(dname)
                cif_path = p_pred_dir / f"{safe_stem}.cif"
                row = p_scores.get(dname)
                if (not config.force) and _is_valid_mol1_cache_entry(
                    row,
                    cif_path=cif_path,
                    sequence=str(item["sequence"]),
                    prediction_hash=pred_hash,
                    legacy_prediction_hash=legacy_hash,
                    n_samples=config.samples,
                    seed=config.seed,
                ):
                    refreshed, changed, _ = _refresh_cached_pose_row(
                        row or {},
                        cif_path=cif_path,
                        ref_pdb=Path(str(item["staged_pdb"])),
                        target_seqs=target_seqs_cur,
                        sequence=str(item["sequence"]),
                        config=config,
                        prediction_hash=pred_hash,
                        verify_structure=True,
                    )
                    if refreshed is not None and (refreshed.get("Mol1_Status") or "").strip() in _VALID_SCORED_STATUSES:
                        if changed:
                            p_scores[dname] = refreshed
                            scores_dirty = True
                        cached += 1
                        continue
                todo.append(item)
            if scores_dirty:
                _save_pool_scores_cache(pinfo["pool_dir"], p_scores)
        return todo, cached

    pending_items, cached_count = _collect_work(
        pred_hash_ro, legacy_hash_ro, list(manifest_ro.get("target_seqs") or [])
    )
    manifest = manifest_ro
    pred_hash = pred_hash_ro
    if pending_items:
        resolved_bin = preflight_mol1(config, starting_pdb=starting_pdb, chains=chains)
        manifest = prepare_mol1_target(
            root,
            starting_pdb,
            chains,
            config,
            cf_af3_bin=resolved_bin,
            fetch_msa=config.use_msa,
            fetch_msa_fn=fetch_msa_fn,
            check_cancelled=check_cancelled,
        )
        pred_hash = str(manifest.get("prediction_hash") or "")
        legacy_hash = str(manifest.get("legacy_v2_prediction_hash") or "")
        if pred_hash != pred_hash_ro:
            pending_items, cached_count = _collect_work(
                pred_hash, legacy_hash, list(manifest.get("target_seqs") or [])
            )

    total_candidates = len(pending_items) + cached_count
    scored_count = 0
    errors_all: dict[str, str] = {}
    pool_by_traj = {str(p["trajectory"]): p for p in loaded_pools}
    cache_lock = threading.Lock()
    progress_idx = [0]

    def _on_scored(item: Mapping[str, object], row: dict[str, str]) -> None:
        nonlocal scored_count
        traj = str(item["trajectory"])
        dname = str(item["design"])
        pinfo = pool_by_traj[traj]
        with cache_lock:
            pinfo["pool_scores"][dname] = row
            _save_pool_scores_cache(pinfo["pool_dir"], pinfo["pool_scores"])
            scored_count += 1
            progress_idx[0] += 1
            ib_val = _parse_finite(row.get("Mol1_iB_RMSD"))
            if ib_val is None:
                ib_val = _parse_finite(row.get("Mol1_Binder_RMSD"))
            ib_disp = f"{ib_val:.2f}A" if ib_val is not None else "n/a"
            fnat_val = _parse_finite(row.get("Mol1_Fnat"))
            fnat_disp = f" Fnat={fnat_val:.2f}" if fnat_val is not None else ""
            print(
                f"[Mol-1 pool {progress_idx[0]}/{len(pending_items)}] {dname}: "
                f"status={row.get('Mol1_Status')} ipTM={row.get('Mol1_Interface_ipTM') or 'n/a'} "
                f"iB-RMSD={ib_disp}{fnat_disp} ({row.get('Mol1_Runtime_s') or '0.0'}s)",
                flush=True,
            )

    if pending_items:
        if check_cancelled is not None and check_cancelled():
            raise InterruptedError("Mol-1 pool scoring cancelled")
        clean_gpus = list(dict.fromkeys(
            str(g).strip() for g in (gpu_ids or [])
            if str(g).strip() and not _design_workers._is_metal_gpu_id(str(g))
        ))
        use_batch_flag = supports_cf_af3_batch(str(resolved_bin))
        print(
            f"Mol-1 pool selection: folding {len(pending_items)} variant(s) across "
            f"{len(loaded_pools)} backbone(s) ({cached_count} cached, "
            f"batch={'on' if use_batch_flag else 'off'}, "
            f"gpus={','.join(clean_gpus) if clean_gpus else 'default'}).",
            flush=True,
        )

        remaining = list(pending_items)
        # Single-flight first candidate on multi-GPU only if weights aren't already cached locally.
        if len(clean_gpus) > 1 and len(remaining) > 1 and not _mol1_weights_already_cached(config.weights_dir):
            first_item = remaining.pop(0)
            ok0, row0, err0 = _score_pool_item_single(
                design_path=root,
                item=first_item,
                manifest=manifest,
                config=config,
                cf_af3_bin=str(resolved_bin),
                gpu_id=clean_gpus[0],
                check_cancelled=check_cancelled,
                timeout_seconds=timeout_seconds,
            )
            if ok0 and row0 is not None:
                _on_scored(first_item, row0)
            else:
                err_msg = err0 or "Mol-1 prediction failed"
                raise Mol1PoolSelectionError(
                    f"Mol-1 pool single-flight warmup failed for {first_item['design']} ({err_msg}); "
                    "aborting before multi-GPU fan-out. Resume the campaign to retry."
                )

        if len(clean_gpus) <= 1 or len(remaining) <= 1:
            single_gpu = clean_gpus[0] if clean_gpus else None
            _sc, _errs = _score_pool_chunk_batched(
                design_path=root,
                items=remaining,
                manifest=manifest,
                config=config,
                cf_af3_bin=str(resolved_bin),
                gpu_id=single_gpu,
                use_batch=use_batch_flag,
                check_cancelled=check_cancelled,
                timeout_seconds=timeout_seconds,
                on_item_scored=_on_scored,
            )
            errors_all.update(_errs)
        else:
            # Partition remaining items round-robin across distinct physical GPUs (1 batch process/GPU).
            buckets: list[list[dict[str, object]]] = [[] for _ in clean_gpus]
            for idx, it in enumerate(remaining):
                buckets[idx % len(clean_gpus)].append(it)
            active_pairs = [(g, b) for g, b in zip(clean_gpus, buckets) if b]
            cancelled_exc: list[BaseException] = []

            def _run_gpu_chunk(g: str, chunk: list[dict[str, object]]) -> dict[str, str]:
                try:
                    _sc, _errs = _score_pool_chunk_batched(
                        design_path=root,
                        items=chunk,
                        manifest=manifest,
                        config=config,
                        cf_af3_bin=str(resolved_bin),
                        gpu_id=g,
                        use_batch=use_batch_flag,
                        check_cancelled=check_cancelled,
                        timeout_seconds=timeout_seconds,
                        on_item_scored=_on_scored,
                    )
                    return _errs
                except InterruptedError as exc:
                    cancelled_exc.append(exc)
                    return {}

            with ThreadPoolExecutor(max_workers=len(active_pairs)) as pool:
                futs = [pool.submit(_run_gpu_chunk, g, b) for g, b in active_pairs]
                for fut in as_completed(futs):
                    errors_all.update(fut.result())
            if cancelled_exc:
                raise cancelled_exc[0]

    if check_cancelled is not None and check_cancelled():
        raise InterruptedError("Mol-1 pool selection cancelled before promotion")

    if errors_all:
        failed_list = ", ".join(f"{k} ({v})" for k, v in sorted(errors_all.items())[:5])
        raise Mol1PoolSelectionError(
            f"Mol-1 pool scoring failed for {len(errors_all)} candidate(s) after retry: {failed_list}. "
            "Completed pool predictions remain cached under Mol1/Pool/; resume the campaign to retry."
        )

    # Re-gate cached rows against current settings, rank unpublished candidates, and promote directly.
    winners_promoted_total = 0
    qualified_total = 0
    lower_tier_total = 0
    promoted_designs_all: list[str] = []
    pub_pred_dir = root / MOL1_DIRNAME / MOL1_PREDICTIONS_SUBDIR
    target_seqs_cur = list(manifest.get("target_seqs") or [])

    for pinfo in loaded_pools:
        if check_cancelled is not None and check_cancelled():
            raise InterruptedError("Mol-1 pool promotion cancelled")
        traj = str(pinfo["trajectory"])
        need = int(pinfo["need"])
        p_scores: dict[str, dict[str, str]] = pinfo["pool_scores"]
        p_pred_dir: Path = pinfo["pool_pred_dir"]
        cands_by_name: dict[str, dict[str, object]] = pinfo["cands_by_name"]

        scored_rows: list[dict[str, str]] = []
        missing_scores: list[str] = []
        scores_dirty = False
        for item in pinfo["candidates"]:
            dname = str(item["design"])
            srow = p_scores.get(dname)
            if not srow or (srow.get("Mol1_Status") or "") not in _VALID_SCORED_STATUSES:
                missing_scores.append(dname)
                continue
            safe_stem = _sanitize_token(dname)
            cif_path = p_pred_dir / f"{safe_stem}.cif"
            refreshed, changed, _ = _refresh_cached_pose_row(
                srow,
                cif_path=cif_path,
                ref_pdb=Path(str(item["staged_pdb"])),
                target_seqs=target_seqs_cur,
                sequence=str(item["sequence"]),
                config=config,
                prediction_hash=pred_hash,
                verify_structure=True,
            )
            if refreshed is None or (refreshed.get("Mol1_Status") or "").strip() not in _VALID_SCORED_STATUSES:
                missing_scores.append(dname)
                continue
            if changed:
                p_scores[dname] = refreshed
                scores_dirty = True
            # Enrich with AF2_Average_i_pTM for canonical tie-break in mol1_rank_sort_key.
            rank_row = dict(refreshed)
            if not rank_row.get("Average_i_pTM") and item.get("af2_iptm"):
                rank_row["Average_i_pTM"] = str(item["af2_iptm"])
            scored_rows.append(rank_row)

        if scores_dirty:
            _save_pool_scores_cache(pinfo["pool_dir"], p_scores)

        if missing_scores:
            raise Mol1PoolSelectionError(
                f"Mol-1 pool {traj} missing complete predictions for {missing_scores}; "
                "refusing partial selection."
            )
        if len(scored_rows) < need:
            raise Mol1PoolSelectionError(
                f"Mol-1 pool {traj} has only {len(scored_rows)} scored candidate(s) "
                f"for {need} remaining slot(s); refusing incomplete selection."
            )

        scored_rows.sort(key=mol1_rank_sort_key)
        chosen_rows = scored_rows[:need]
        winner_names = [str(r["Design"]) for r in chosen_rows]
        q_ok = 0
        q_lower = 0
        actually_promoted: list[str] = []

        for r in chosen_rows:
            wname = str(r["Design"])
            item = cands_by_name[wname]
            srow = p_scores[wname]
            safe_stem = _sanitize_token(wname)
            pub_row = dict(srow)
            pub_row["Design"] = wname
            pub_row["Sequence"] = str(item["sequence"])
            pub_row["Mol1_CIF"] = f"{MOL1_PREDICTIONS_SUBDIR}/{safe_stem}.cif"
            pub_row["Mol1_Accepted_PDB"] = Path(str(item["staged_pdb"])).name
            pub_row["Mol1_Accepted_Stat"] = _file_stat_token(str(item["staged_pdb"]))

            def _publish_winner_mol1_artifacts(
                _src_dir=p_pred_dir,
                _dst_dir=pub_pred_dir,
                _stem=safe_stem,
                _row=pub_row,
            ) -> None:
                _copy_prediction_files_atomic(_src_dir, _dst_dir, _stem)
                upsert_mol1_score_row(root, _row)

            promoted, _dst = ledger.promote_mol1_pool_winner(
                traj,
                design_name=wname,
                staged_pdb=str(item["staged_pdb"]),
                expected_sequence=str(item["sequence"]),
                design_paths=design_paths,
                mpnn_csv=mpnn_csv,
                expected_invocation_id=expected_invocation_id,
                on_before_pdb_publish=_publish_winner_mol1_artifacts,
            )
            if not promoted:
                break
            _copy_winner_optional_visuals(design_paths, traj, advanced_settings)
            winners_promoted_total += 1
            promoted_designs_all.append(wname)
            actually_promoted.append(wname)
            if (srow.get("Mol1_Status") or "") == "ok":
                q_ok += 1
            else:
                q_lower += 1

        tier_note = (
            f" ({q_lower} lower-tier unverified_pose/pose_mismatch/clash fallback)"
            if q_lower > 0
            else ""
        )
        print(
            f"Mol-1 pool {traj}: compared {len(scored_rows)} filter-passing variant(s), "
            f"promoted {len(actually_promoted)} winner(s) [{q_ok} ok{tier_note}]: {', '.join(actually_promoted)}",
            flush=True,
        )

        ledger.mark_mol1_pool_promoted(
            traj,
            design_paths=design_paths,
            mpnn_csv=mpnn_csv,
            expected_invocation_id=expected_invocation_id,
        )
        qualified_total += q_ok
        lower_tier_total += q_lower

    _campaign_state.locked_reconcile_provisional_final_csv(
        design_paths=design_paths,
        mpnn_csv=mpnn_csv,
        final_labels=final_labels,
        final_csv=final_csv,
        design_labels=design_labels,
        rank_by=rank_by,
    )
    return {
        "pools_processed": len(loaded_pools),
        "candidates_total": total_candidates,
        "candidates_scored": scored_count,
        "candidates_cached": cached_count,
        "winners_promoted": winners_promoted_total,
        "qualified_winners": qualified_total,
        "lower_tier_winners": lower_tier_total,
        "promoted_designs": promoted_designs_all,
    }
