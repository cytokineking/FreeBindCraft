# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Optional Mol-1 co-folding validation and pose-agreement gating via native ``cf-af3``.

Pure Python standard library only (no JAX, PyTorch, NumPy, pandas, or BioPython) so the
coordinator, ``--finalize-only``, and standalone post-hoc rescorer never touch GPU memory
or load heavy scientific runtimes.
"""
from __future__ import annotations

from collections.abc import Callable, Collection, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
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

DEFAULT_MOL1_RECYCLES: int = 19
DEFAULT_MOL1_SAMPLES: int = 5
DEFAULT_MOL1_STEPS: int = 200
DEFAULT_MOL1_SEED: int = 101
DEFAULT_MOL1_MAX_RMSD: float = 2.5
DEFAULT_MOL1_MSA_MIN_CHAIN_LEN: int = 15
DEFAULT_COLABFOLD_MSA_SERVER: str = "https://api.colabfold.com"
DEFAULT_MOL1_MSA_TIMEOUT_SECONDS: float = 300.0
DEFAULT_MOL1_FOLD_TIMEOUT_SECONDS: float = 600.0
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
    use_template: bool = True
    use_msa: bool = True
    msa_server: str | None = None
    no_fp8: bool = False
    bin_path: str | None = None
    weights_dir: str | None = None
    force: bool = False
    inline_mode: str = "auto"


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

    return Mol1Config(
        enabled=True,
        recycles=_parse_int(_arg_attr(args, "mol1_recycles", "recycles", default=DEFAULT_MOL1_RECYCLES), "mol1_recycles", min_value=0),
        samples=_parse_int(_arg_attr(args, "mol1_samples", "samples", default=DEFAULT_MOL1_SAMPLES), "mol1_samples", min_value=1),
        steps=_parse_int(_arg_attr(args, "mol1_steps", "steps", default=DEFAULT_MOL1_STEPS), "mol1_steps", min_value=1),
        seed=_parse_int(_arg_attr(args, "mol1_seed", "seed", default=DEFAULT_MOL1_SEED), "mol1_seed", min_value=0),
        max_rmsd=_parse_float(_arg_attr(args, "mol1_max_rmsd", "max_rmsd", default=DEFAULT_MOL1_MAX_RMSD), "mol1_max_rmsd"),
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
    if elem in ("H", "D"):
        return True
    name = atom_name.strip().upper()
    return bool(name) and (name[0] == "H" or (len(name) >= 2 and name[0].isdigit() and name[1] == "H"))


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
    prev = rec.atoms.get(atom_name)
    if prev is None or alt_rank < prev[0]:
        rec.atoms[atom_name] = (alt_rank, xyz, occ, bfac, element)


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


def compute_mol1_prediction_hash(
    *,
    target_seqs: Sequence[str],
    config: Mol1Config,
    template_sha256: str = "",
    template_chain_ids: Sequence[str] = (),
    msa_sha256: Sequence[str] = (),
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
    payload = {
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
        if old_v2_fp is None:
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
        "max_rmsd": float(config.max_rmsd),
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


def compute_target_aligned_binder_rmsd(
    accepted_pdb: str | os.PathLike,
    predicted_cif: str | os.PathLike,
    target_seqs: Sequence[str],
    binder_seq: str,
    *,
    return_reason: bool = False,
) -> float | None | tuple[float | None, str | None]:
    """Superimpose predicted complex onto ``accepted_pdb`` over target Cα atoms and return binder Cα RMSD (Å).

    Evaluates homomer target chain permutations when ``len(target_seqs) <= 4`` and returns the
    minimum binder Cα RMSD across sequence-preserving permutations.
    """
    def _fail(msg: str):
        return (None, msg) if return_reason else None

    try:
        acc_chains = _parse_structure_chains(accepted_pdb)
        pred_chains = _parse_structure_chains(predicted_cif)
    except OSError as exc:
        return _fail(f"Failed reading structures for RMSD: {exc}")

    n_target = len(target_seqs)
    if len(pred_chains) != n_target + 1:
        return _fail(
            f"Predicted CIF chain count mismatch: expected {n_target + 1} "
            f"({n_target} target + 1 binder), found {len(pred_chains)}"
        )

    expected_target_concat = "".join(target_seqs)
    binder_upper = binder_seq.strip().upper()
    if pred_chains[-1].sequence != binder_upper:
        return _fail(
            f"Predicted binder sequence length mismatch: expected {len(binder_upper)} aa, "
            f"found {len(pred_chains[-1].sequence)} aa"
        )
    for idx, exp_seq in enumerate(target_seqs):
        if pred_chains[idx].sequence != exp_seq:
            return _fail(
                f"Predicted target chain {idx} length/seq mismatch: expected {len(exp_seq)} aa, "
                f"found {len(pred_chains[idx].sequence)} aa"
            )

    # FreeBindCraft's Accepted/*.pdb concatenates target chains into chain A and puts binder in chain B,
    # or occasionally preserves individual target chains followed by the binder chain.
    if len(acc_chains) == 2 and acc_chains[0].sequence == expected_target_concat and acc_chains[1].sequence == binder_upper:
        acc_target_ca = acc_chains[0].ca_coords
        acc_binder_ca = acc_chains[1].ca_coords
    elif (
        len(acc_chains) == n_target + 1
        and [c.sequence for c in acc_chains[:n_target]] == list(target_seqs)
        and acc_chains[-1].sequence == binder_upper
    ):
        acc_target_ca = [pt for c in acc_chains[:n_target] for pt in c.ca_coords]
        acc_binder_ca = acc_chains[-1].ca_coords
    else:
        obs_lens = [(c.chain_id, len(c.sequence)) for c in acc_chains]
        return _fail(
            f"Accepted PDB sequence mismatch vs target/binder "
            f"(expected target={len(expected_target_concat)} aa, binder={len(binder_upper)} aa; "
            f"observed chains={obs_lens})"
        )

    pred_binder_ca = pred_chains[-1].ca_coords
    binder_pairs = [
        (p, a) for p, a in zip(pred_binder_ca, acc_binder_ca) if p is not None and a is not None
    ]
    if len(binder_pairs) < 3:
        return _fail(f"Fewer than 3 paired binder CA atoms ({len(binder_pairs)})")
    mob_binder = [p for p, _ in binder_pairs]
    ref_binder = [a for _, a in binder_pairs]

    # Build sequence-preserving target chain permutations lazily (bounded to cap=24 for any K).
    perms = _sequence_identical_permutations(target_seqs, cap=24)

    best_rmsd: float | None = None
    for perm in perms:
        pred_target_ca = [pt for idx in perm for pt in pred_chains[idx].ca_coords]
        t_pairs = [
            (p, a) for p, a in zip(pred_target_ca, acc_target_ca) if p is not None and a is not None
        ]
        if len(t_pairs) < 3:
            continue
        rot, trans = _horn_rigid_transform([p for p, _ in t_pairs], [a for _, a in t_pairs])
        rmsd = _apply_rmsd(mob_binder, ref_binder, rot, trans)
        if best_rmsd is None or rmsd < best_rmsd:
            best_rmsd = rmsd

    if best_rmsd is None:
        return _fail("Fewer than 3 paired target CA atoms for rigid superposition")
    return (best_rmsd, None) if return_reason else best_rmsd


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


def _evaluate_mol1_gate(
    *,
    has_clash: int | None,
    rmsd: float | None,
    max_rmsd: float,
) -> tuple[str, str]:
    """Evaluate 3-tier gate from full-precision ``has_clash`` and ``rmsd``."""
    if has_clash is None:
        return ("failed", "0")
    if has_clash > 0:
        return ("clash", "0")
    if rmsd is None or not math.isfinite(rmsd):
        return ("failed", "0")
    if max_rmsd > 0.0 and rmsd > max_rmsd:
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
    rmsd: float | None,
    seed: int | None = None,
) -> dict[str, str]:
    """Parse complete ``cf-af3`` sample summaries and evaluate pose/clash gate.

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

    # Top-ranked structure determines pose RMSD and clash gate.
    has_clash = int(top_parsed["has_clash"])
    status, pose_pass = _evaluate_mol1_gate(has_clash=has_clash, rmsd=rmsd, max_rmsd=max_rmsd)

    return {
        "Mol1_Status": status,
        "Mol1_Pose_Pass": pose_pass,
        "Mol1_Interface_ipTM": _fmt_float(mean_iface, 4),
        "Mol1_Best_Interface_ipTM": _fmt_float(best_iface, 4),
        "Mol1_Binder_RMSD": _fmt_exact_float(rmsd),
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
) -> tuple[bool, int | None, str]:
    """Return ``(allowed, memory_cap_gb, reason)`` for immediate post-acceptance scoring.

    Honors ``BINDCRAFT_MOL1_INLINE=0`` (always defer) and ``BINDCRAFT_MOL1_INLINE=1``
    (force inline on both CUDA and macOS). Under ``auto``:
    - Rejects multi-tenant / NVIDIA MPS packed GPUs.
    - CUDA: requires ``>= 10.0 GiB`` free VRAM (with MSA) or ``>= 8.5 GiB`` (no MSA) so
      80 GB A100/H100 under default ``0.85`` cap (~11.95 GiB free) qualifies cleanly.
    - Apple Silicon: checks live available unified memory (``>= 16.0 GiB``) and total RAM
      (``>= 48.0 GiB``) via ``design_workers``.
    """
    if not config.enabled:
        return (False, None, "mol1 disabled")
    if config.inline_mode == "0":
        return (False, None, "BINDCRAFT_MOL1_INLINE=0")
    if int(co_tenants) > 1 or mps_active:
        return (False, None, "multi-tenant or NVIDIA MPS active")

    plat = platform_name or sys.platform
    if plat == "darwin":
        total = darwin_total_gib
        avail = darwin_avail_gib
        if total is None or avail is None:
            meta = _design_workers.discover_metal_device()
            if isinstance(meta, dict):
                if total is None and meta.get("total_gb") is not None:
                    total = float(meta["total_gb"])
            if total is None:
                total = _design_workers._macos_total_memory_gb()
            if avail is None:
                _claimed, non_claimed = _design_workers._macos_vm_stat_memory_gb()
                avail = non_claimed
        if config.inline_mode == "1":
            cap = int(max(6, math.floor(avail - 2.0))) if avail is not None else None
            return (True, cap, "forced via BINDCRAFT_MOL1_INLINE=1")
        if total is None or total < 48.0:
            return (False, None, f"macOS unified RAM {total or 0:.1f} GiB < 48 GiB")
        if avail is not None and avail < 16.0:
            return (False, None, f"macOS available unified RAM {avail:.1f} GiB < 16 GiB")
        cap = int(max(8, math.floor((avail if avail is not None else total * 0.25) - 2.0)))
        return (True, cap, f"macOS unified RAM ok (avail={avail or 0:.1f}/{total:.1f} GiB)")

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


def regate_mol1_scores_offline(
    design_path: str | os.PathLike,
    *,
    max_rmsd: float | None = None,
    active_designs: set[str] | None = None,
    expected_prediction_hash: str | None = None,
) -> dict[str, int]:
    """Strictly CPU-only, network-free re-gating of existing ``Mol1/mol1_scores.csv`` rows.

    Re-evaluates ``Mol1_Status`` / ``Mol1_Pose_Pass`` using full-precision stored
    ``Mol1_Binder_RMSD`` and ``Mol1_has_clash`` without invoking ``cf-af3`` or touching
    ``target_manifest.json``.
    """
    mol1_dir = Path(design_path) / MOL1_DIRNAME
    scores_path = mol1_dir / MOL1_SCORES_FILENAME
    stats = {"total": 0, "re_gated": 0, "ok": 0, "pose_mismatch": 0, "clash": 0, "failed": 0}
    if not scores_path.is_file() or scores_path.stat().st_size == 0:
        return stats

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
            incompat = [
                k for k, r in rows.items()
                if (r.get("Mol1_Prediction_Hash") or "").strip() not in ("", expected_prediction_hash)
            ]
            if incompat:
                for k in incompat:
                    del rows[k]
                changed = True
        for dname, row in rows.items():
            stats["total"] += 1
            cur_status = (row.get("Mol1_Status") or "").strip()
            if max_rmsd is not None and cur_status in ("ok", "pose_mismatch", "clash"):
                raw_clash = _parse_finite(row.get("Mol1_has_clash"))
                clash_val = (1 if raw_clash > 0 else 0) if raw_clash is not None else None
                rmsd_val = _parse_finite(row.get("Mol1_Binder_RMSD"))
                new_status, new_pass = _evaluate_mol1_gate(
                    has_clash=clash_val, rmsd=rmsd_val, max_rmsd=float(max_rmsd)
                )
                new_cut_str = _fmt_exact_float(float(max_rmsd))
                if (
                    new_status != cur_status
                    or row.get("Mol1_Pose_Pass") != new_pass
                    or row.get("Mol1_Max_RMSD") != new_cut_str
                ):
                    row["Mol1_Status"] = new_status
                    row["Mol1_Pose_Pass"] = new_pass
                    row["Mol1_Max_RMSD"] = new_cut_str
                    stats["re_gated"] += 1
                    changed = True
            final_st = (row.get("Mol1_Status") or "").strip()
            if final_st in ("ok", "pose_mismatch", "clash"):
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
    if gpu_id is not None and str(gpu_id).strip() and not _design_workers._is_metal_gpu_id(str(gpu_id)):
        env["CUDA_VISIBLE_DEVICES"] = str(gpu_id).strip()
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
            "Mol1_Max_RMSD": _fmt_exact_float(config.max_rmsd),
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
        failed_row = _base_ledger_row({"Mol1_Status": "failed", "Mol1_Pose_Pass": "0"}, "")
        if not pub_cif.is_file():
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

        rmsd, rmsd_reason = compute_target_aligned_binder_rmsd(
            acc_path, staged_cif, target_seqs, binder_seq, return_reason=True
        )
        if rmsd is None:
            reason = rmsd_reason or "Target-aligned binder RMSD alignment failed"
            print(f"Warning: Mol-1 RMSD alignment failed for {design_name}: {reason}", file=sys.stderr, flush=True)
            return _fail_result(reason)

        try:
            metrics = parse_mol1_prediction(
                staged_cif,
                num_target_chains=len(target_seqs),
                n_samples=config.samples,
                max_rmsd=config.max_rmsd,
                rmsd=rmsd,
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
            rmsd_num = _parse_finite(row.get("Mol1_Binder_RMSD"))
            rmsd_disp = f"{rmsd_num:.2f}A" if rmsd_num is not None else "n/a"
            print(
                f"Mol-1 {design_name}: status={row.get('Mol1_Status') or res.get('status')} "
                f"ipTM={row.get('Mol1_Interface_ipTM') or 'n/a'} RMSD={rmsd_disp} "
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
    if status not in ("ok", "pose_mismatch", "clash"):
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
) -> tuple[dict[str, str] | None, bool, bool]:
    """Recompute RMSD locally if the reference PDB changed and reapply current ``max_rmsd`` gate.

    Returns ``(updated_row_or_none, row_changed, gate_or_rmsd_changed)``. Returns ``None`` for
    the row only if local RMSD alignment fails so the caller can treat the entry as a cache miss.
    """
    updated = dict(row)
    changed = False
    regated = False

    ref_stat = _file_stat_token(ref_pdb)
    stored_stat = (updated.get("Mol1_Accepted_Stat") or "").strip()
    rmsd_val = _parse_finite(updated.get("Mol1_Binder_RMSD"))

    if ref_stat and (stored_stat != ref_stat or rmsd_val is None):
        new_rmsd = compute_target_aligned_binder_rmsd(ref_pdb, cif_path, target_seqs, sequence)
        if new_rmsd is None or not math.isfinite(new_rmsd):
            return None, False, False
        if rmsd_val is None or not math.isclose(rmsd_val, new_rmsd, rel_tol=0.0, abs_tol=1e-9):
            updated["Mol1_Binder_RMSD"] = _fmt_exact_float(new_rmsd)
            changed = True
            regated = True
        if stored_stat != ref_stat:
            updated["Mol1_Accepted_Stat"] = ref_stat
            changed = True
        rmsd_val = new_rmsd

    raw_clash = _parse_finite(updated.get("Mol1_has_clash"))
    clash_val = (1 if raw_clash > 0 else 0) if raw_clash is not None else None
    new_status, new_pass = _evaluate_mol1_gate(
        has_clash=clash_val, rmsd=rmsd_val, max_rmsd=config.max_rmsd
    )
    new_max_str = _fmt_exact_float(config.max_rmsd)
    if (
        (updated.get("Mol1_Status") or "").strip() != new_status
        or (updated.get("Mol1_Pose_Pass") or "").strip() != new_pass
        or (updated.get("Mol1_Max_RMSD") or "").strip() != new_max_str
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
            "ok": 0, "pose_mismatch": 0, "clash": 0, "failed": 0,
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

    def _partition_cache(pred_hash: str, legacy_hash: str) -> tuple[list[tuple], list[tuple]]:
        cached, todo = [], []
        for cand in candidates:
            dname, seq, _pdb, _af2 = cand
            row = existing_ledger.get(dname)
            cif_rel = (row.get("Mol1_CIF") or "").strip() if row else ""
            cif_path = (root / MOL1_DIRNAME / cif_rel) if cif_rel else Path()
            allow_cache = (not config.force) or (dname in skip_force_set)
            if allow_cache and cif_rel and _is_valid_mol1_cache_entry(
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
        cif_path = root / MOL1_DIRNAME / str((row or {}).get("Mol1_CIF") or "")
        updated_row, changed, regated_flag = _refresh_cached_pose_row(
            row or {},
            cif_path=cif_path,
            ref_pdb=pdb_path,
            target_seqs=target_seqs_cur,
            sequence=seq,
            config=config,
            prediction_hash=pred_hash,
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
        rmsd_val = _parse_finite(row.get("Mol1_Binder_RMSD"))
        rmsd_disp = f"{rmsd_val:.2f}A" if rmsd_val is not None else "n/a"
        rt = float(res.get("runtime_s") or 0.0)
        print(
            f"[{completed_idx}/{total_pending}] Mol-1 {dname}: status={st} "
            f"ipTM={iptm} RMSD={rmsd_disp} ({rt:.1f}s)",
            flush=True,
        )
        if st == "failed":
            failed_count += 1
            reason = str(res.get("reason") or "unknown error")
            print(f"  Mol-1 failed ({dname}): {reason}", file=sys.stderr, flush=True)
        else:
            scored_non_failed += 1

    clean_gpus = [str(g).strip() for g in (gpu_ids or []) if str(g).strip()]
    if pending:
        # Single-flight first design when fanning out across multiple GPUs so weights download
        # never races concurrently into ~/.cache/localfold.
        remaining = list(pending)
        if len(clean_gpus) > 1 and len(remaining) > 1:
            first_cand = remaining.pop(0)
            dname, res = _run_one(first_cand, clean_gpus[0])
            _record_result(dname, res)

        if len(clean_gpus) <= 1 or len(remaining) <= 1:
            single_gpu = clean_gpus[0] if clean_gpus else None
            for cand in remaining:
                if check_cancelled is not None and check_cancelled():
                    raise InterruptedError("Mol-1 catch-up cancelled")
                dname, res = _run_one(cand, single_gpu)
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

    # Prune deleted designs and incompatible-hash rows (during active rescoring with new hits/scores).
    active_hash_filter = pred_hash if (scored_non_failed > 0 or len(cached_names) > 0) else None
    final_counts = regate_mol1_scores_offline(
        root,
        max_rmsd=None,
        active_designs=all_active_names,
        expected_prediction_hash=active_hash_filter,
    )
    return {
        "total": len(candidates),
        "attempted": attempted,
        "scored": scored_non_failed,
        "cached": len(cached_names),
        "re_gated": re_gated_count,
        "ok": final_counts["ok"],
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
    header = f"  {'Rank':<6} {'Design':<34} {'Status':<14} {'Mol1_i_ipTM':<12} {'RMSD(A)':<9} {af2_label:<10}"
    lines.append(header)
    lines.append("  " + "-" * (len(header) - 2))
    for row in rows[:limit]:
        rank_val = (row.get("Rank") or row.get("Mol1_Rank") or "-").strip() or "-"
        design_val = (row.get("Design") or "").strip()
        status_val = (row.get("Mol1_Status") or "").strip() or "-"
        mol1_iptm = (row.get("Mol1_Interface_ipTM") or "").strip() or "-"
        rmsd_num = _parse_finite(row.get("Mol1_Binder_RMSD"))
        rmsd_disp = f"{rmsd_num:.2f}" if rmsd_num is not None else "-"
        af2_val = (
            (row.get("Average_ipSAE") or row.get("AF2_Average_ipSAE") or "").strip()
            if is_ipsae
            else (row.get("Average_i_pTM") or row.get("AF2_Average_i_pTM") or "").strip()
        ) or "-"
        lines.append(
            f"  {rank_val:<6} {design_val:<34} {status_val:<14} {mol1_iptm:<12} {rmsd_disp:<9} {af2_val:<10}"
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
        "Mol1_Max_RMSD": _fmt_exact_float(config.max_rmsd),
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

        rmsd, rmsd_reason = compute_target_aligned_binder_rmsd(
            staged_pdb, staged_cif, target_seqs, binder_seq, return_reason=True
        )
        if rmsd is None:
            return False, None, rmsd_reason or "Target-aligned binder RMSD alignment failed"

        try:
            metrics = parse_mol1_prediction(
                staged_cif,
                num_target_chains=len(target_seqs),
                n_samples=config.samples,
                max_rmsd=config.max_rmsd,
                rmsd=rmsd,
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
                    rmsd, _rmsd_reason = compute_target_aligned_binder_rmsd(
                        staged_pdb, out_cif, target_seqs, binder_seq, return_reason=True
                    )
                    if rmsd is None:
                        incomplete.append(item)
                        continue
                    try:
                        metrics = parse_mol1_prediction(
                            out_cif,
                            num_target_chains=len(target_seqs),
                            n_samples=config.samples,
                            max_rmsd=config.max_rmsd,
                            rmsd=rmsd,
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

    def _collect_work(pred_hash: str, legacy_hash: str) -> tuple[list[dict[str, object]], int]:
        todo: list[dict[str, object]] = []
        cached = 0
        for pinfo in loaded_pools:
            p_scores: dict[str, dict[str, str]] = pinfo["pool_scores"]
            p_pred_dir: Path = pinfo["pool_pred_dir"]
            for item in pinfo["candidates"]:
                dname = str(item["design"])
                safe_stem = _sanitize_token(dname)
                cif_path = p_pred_dir / f"{safe_stem}.cif"
                if (not config.force) and _is_valid_mol1_cache_entry(
                    p_scores.get(dname),
                    cif_path=cif_path,
                    sequence=str(item["sequence"]),
                    prediction_hash=pred_hash,
                    legacy_prediction_hash=legacy_hash,
                    n_samples=config.samples,
                    seed=config.seed,
                ):
                    cached += 1
                else:
                    todo.append(item)
        return todo, cached

    pending_items, cached_count = _collect_work(pred_hash_ro, legacy_hash_ro)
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
            pending_items, cached_count = _collect_work(pred_hash, legacy_hash)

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
            rmsd_val = _parse_finite(row.get("Mol1_Binder_RMSD"))
            rmsd_disp = f"{rmsd_val:.2f}A" if rmsd_val is not None else "n/a"
            print(
                f"[Mol-1 pool {progress_idx[0]}/{len(pending_items)}] {dname}: "
                f"status={row.get('Mol1_Status')} ipTM={row.get('Mol1_Interface_ipTM') or 'n/a'} "
                f"RMSD={rmsd_disp} ({row.get('Mol1_Runtime_s') or '0.0'}s)",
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
        # Single-flight first candidate on multi-GPU so weights cache download never races.
        if len(clean_gpus) > 1 and len(remaining) > 1:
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
            if not srow or (srow.get("Mol1_Status") or "") not in ("ok", "pose_mismatch", "clash"):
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
            )
            if refreshed is None:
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
            f" ({q_lower} lower-tier pose_mismatch/clash fallback)"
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
