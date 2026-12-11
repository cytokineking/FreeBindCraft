# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Lane B2 orthogonal structure-relaxation dispatch seam and ``omm-cuda`` integration.

Keeps ``VALID_SCORING_BACKENDS`` and ``score_interface`` identity untouched in
``functions/pyrosetta_utils.py`` while providing orthogonal
``--relax-backend {auto,backend,omm-cuda}`` and
``--trajectory-relax-backend {backend,omm-cuda}`` dispatch backed by the
vendored CUDA Amber99SB ``omm-relax`` binary (``third_party/omm_relax/``).

Zero heavy top-level imports (enforced by ``scripts/lint_repo.py``).
"""
from __future__ import annotations

import atexit
import collections
import hashlib
import io
import json
import logging
import math
import os
import pathlib
import selectors
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import uuid
from typing import Any, Callable, Iterable

VALID_RELAX_BACKENDS: tuple[str, ...] = ("auto", "backend", "omm-cuda")
VALID_TRAJECTORY_RELAX_BACKENDS: tuple[str, ...] = ("backend", "omm-cuda")

DEFAULT_OMM_MAX_OUTER: int = 3
DEFAULT_OMM_MAX_ITERATIONS: int = 0
DEFAULT_OMM_TOLERANCE: float = 9.99976  # 2.39 * 4.184 kJ/mol/nm (AF2 AmberRelaxation)
DEFAULT_OMM_SEED: int = 0
DEFAULT_OMM_TIMEOUT_SECONDS: float = 600.0

_TRUTHY = ("1", "true", "yes", "on")
_FALSY = ("0", "false", "f", "no", "n", "off")


class OmmRelaxUnavailableError(RuntimeError):
    """Raised when ``omm-cuda`` relaxation is requested but the binary cannot be found."""


def strict_backend_enabled() -> bool:
    """Return True when ``BINDCRAFT_STRICT_BACKEND`` requests strict fail-fast."""
    return os.environ.get("BINDCRAFT_STRICT_BACKEND", "").strip().lower() in _TRUTHY


def _is_executable_file(path: str | None) -> bool:
    return bool(path) and os.path.isfile(path) and os.access(path, os.X_OK)


def _repo_root() -> str:
    return str(pathlib.Path(__file__).resolve().parents[1])


def default_omm_relax_binary_path() -> str:
    """Return the default vendored ``omm-relax`` binary path inside the repository."""
    return os.path.join(_repo_root(), "third_party", "omm_relax", "bin", "omm-relax")


def resolve_omm_relax_binary(explicit_path: str | None = None) -> str | None:
    """Locate an executable ``omm-relax`` CUDA binary or return ``None``.

    Search precedence:
    1. ``explicit_path`` argument (if provided; no fallthrough if invalid).
    2. ``BINDCRAFT_OMM_RELAX_BIN`` environment variable (if set; no fallthrough if invalid).
    3. ``<repo_root>/third_party/omm_relax/bin/omm-relax``.
    """
    if explicit_path is not None and str(explicit_path).strip():
        cand = os.path.abspath(os.path.expanduser(str(explicit_path).strip()))
        return cand if _is_executable_file(cand) else None

    env_bin = os.environ.get("BINDCRAFT_OMM_RELAX_BIN", "").strip()
    if env_bin:
        cand = os.path.abspath(os.path.expanduser(env_bin))
        return cand if _is_executable_file(cand) else None

    default_bin = default_omm_relax_binary_path()
    if _is_executable_file(default_bin):
        return default_bin
    return None


def is_omm_relax_available(explicit_path: str | None = None) -> bool:
    """Return True if an executable ``omm-relax`` binary is discoverable."""
    return resolve_omm_relax_binary(explicit_path=explicit_path) is not None


def require_omm_relax_binary(explicit_path: str | None = None) -> str:
    """Return the resolved ``omm-relax`` binary path or fail fast with an actionable error."""
    resolved = resolve_omm_relax_binary(explicit_path=explicit_path)
    if resolved is not None:
        return resolved

    env_bin = os.environ.get("BINDCRAFT_OMM_RELAX_BIN", "").strip()
    if explicit_path is not None and str(explicit_path).strip():
        where = f"explicit path {explicit_path!r}"
    elif env_bin:
        where = f"BINDCRAFT_OMM_RELAX_BIN={env_bin!r}"
    else:
        where = f"default path {default_omm_relax_binary_path()!r}"

    strict_note = " (BINDCRAFT_STRICT_BACKEND=1)" if strict_backend_enabled() else ""
    raise OmmRelaxUnavailableError(
        f"Relax backend 'omm-cuda' requested{strict_note}, but no executable omm-relax binary "
        f"was found at {where}. Build it on a CUDA host with "
        "'bash third_party/omm_relax/build_omm_relax.sh' or set BINDCRAFT_OMM_RELAX_BIN. "
        "FreeBindCraft will not silently substitute tmol/openmm/pyrosetta."
    )


def resolve_relax_backend(
    relax_backend: str | None = None,
    *,
    env_var: str = "BINDCRAFT_RELAX_BACKEND",
) -> str:
    """Resolve the active relaxation engine name (``'backend'`` or ``'omm-cuda'``).

    Precedence:
    1. Explicit ``relax_backend`` argument.
    2. ``env_var`` (default ``BINDCRAFT_RELAX_BACKEND``).
    3. Legacy ``FREEBINDCRAFT_RELAX_BACKEND`` when ``env_var`` is the default.
    4. Default ``'backend'`` (``'auto'`` also resolves to ``'backend'`` to preserve
       force-field parity unless ``'omm-cuda'`` is explicitly requested).
    """
    raw = relax_backend
    if raw is None or not str(raw).strip():
        raw = os.environ.get(env_var, "").strip()
    if (not raw) and env_var == "BINDCRAFT_RELAX_BACKEND":
        raw = os.environ.get("FREEBINDCRAFT_RELAX_BACKEND", "").strip()
    if not raw:
        return "backend"
    normalized = str(raw).strip().lower()
    if normalized not in VALID_RELAX_BACKENDS:
        raise ValueError(
            f"Unknown relax backend {raw!r}; expected one of {VALID_RELAX_BACKENDS}"
        )
    if normalized == "auto":
        return "backend"
    return normalized


def resolve_trajectory_relax_backend(
    trajectory_relax_backend: str | None = None,
    *,
    relax_backend: str | None = None,
    env_var: str = "BINDCRAFT_TRAJECTORY_RELAX_BACKEND",
) -> str:
    """Resolve the pre-MPNN trajectory relaxation engine (``'backend'`` or ``'omm-cuda'``).

    Precedence:
    1. Explicit ``trajectory_relax_backend`` argument.
    2. ``env_var`` (default ``BINDCRAFT_TRAJECTORY_RELAX_BACKEND``).
    3. Legacy ``FREEBINDCRAFT_TRAJECTORY_RELAX_BACKEND`` when ``env_var`` is the default.
    4. Inherits ``resolve_relax_backend(relax_backend)``.
    """
    raw = trajectory_relax_backend
    if raw is None or not str(raw).strip():
        raw = os.environ.get(env_var, "").strip()
    if (not raw) and env_var == "BINDCRAFT_TRAJECTORY_RELAX_BACKEND":
        raw = os.environ.get("FREEBINDCRAFT_TRAJECTORY_RELAX_BACKEND", "").strip()
    if not raw:
        return resolve_relax_backend(relax_backend)
    normalized = str(raw).strip().lower()
    if normalized not in VALID_TRAJECTORY_RELAX_BACKENDS:
        raise ValueError(
            f"Unknown trajectory relax backend {raw!r}; "
            f"expected one of {VALID_TRAJECTORY_RELAX_BACKENDS}"
        )
    return normalized


def _resolve_omm_persistent(persistent: bool | None = None) -> bool:
    if persistent is not None:
        return bool(persistent)
    raw = os.environ.get("BINDCRAFT_OMM_RELAX_PERSISTENT", "1").strip().lower()
    return raw not in _FALSY


def _resolve_omm_timeout(timeout: float | None = None) -> float:
    if timeout is not None:
        return float(timeout)
    raw = os.environ.get("BINDCRAFT_OMM_RELAX_TIMEOUT", "").strip()
    if raw:
        try:
            val = float(raw)
            if val > 0:
                return val
        except ValueError:
            pass
    return DEFAULT_OMM_TIMEOUT_SECONDS


def _resolve_omm_options(
    *,
    max_outer: int | None = None,
    max_iterations: int | None = None,
    tolerance: float | None = None,
    seed: int | None = None,
) -> dict[str, Any]:
    def _env_int(name: str, default: int) -> int:
        raw = os.environ.get(name, "").strip()
        if not raw:
            return default
        try:
            return int(raw)
        except ValueError:
            return default

    def _env_float(name: str, default: float) -> float:
        raw = os.environ.get(name, "").strip()
        if not raw:
            return default
        try:
            return float(raw)
        except ValueError:
            return default

    resolved_max_outer = (
        int(max_outer) if max_outer is not None else _env_int("BINDCRAFT_OMM_MAX_OUTER", DEFAULT_OMM_MAX_OUTER)
    )
    resolved_max_iters = (
        int(max_iterations) if max_iterations is not None else _env_int("BINDCRAFT_OMM_MAX_ITERATIONS", DEFAULT_OMM_MAX_ITERATIONS)
    )
    resolved_tol = (
        float(tolerance) if tolerance is not None else _env_float("BINDCRAFT_OMM_TOLERANCE", DEFAULT_OMM_TOLERANCE)
    )
    resolved_seed = int(seed) if seed is not None else _env_int("BINDCRAFT_OMM_SEED", DEFAULT_OMM_SEED)

    if resolved_max_outer <= 0:
        raise ValueError(f"omm-relax max_outer must be >= 1, got {resolved_max_outer!r}")
    if resolved_max_iters < 0:
        raise ValueError(f"omm-relax max_iterations must be >= 0, got {resolved_max_iters!r}")
    if not math.isfinite(resolved_tol) or resolved_tol <= 0.0:
        raise ValueError(f"omm-relax tolerance must be finite and > 0, got {resolved_tol!r}")

    return {
        "max_outer": resolved_max_outer,
        "max_iterations": resolved_max_iters,
        "tolerance": resolved_tol,
        "seed": resolved_seed,
    }


def _vprint(msg: str) -> None:
    try:
        from .logging_utils import vprint

        vprint(msg)
    except Exception:
        pass


def _is_hydrogen_atom_line(line: str) -> bool:
    if not (line.startswith("ATOM  ") or line.startswith("HETATM")):
        return False
    element = line[76:78].strip().upper() if len(line) >= 78 else ""
    if element:
        return element in ("H", "D")
    atom_name = line[12:16].strip().upper() if len(line) >= 16 else ""
    if not atom_name:
        return False
    if atom_name[0] == "H":
        return True
    if len(atom_name) >= 2 and atom_name[0].isdigit() and atom_name[1] == "H":
        return True
    return False


def _strip_hydrogens_if_present(pdb_path: str) -> tuple[str, str | None]:
    """Return ``(heavy_pdb_path, temp_path_to_cleanup)``.

    ``omm-relax`` expects heavy-atom input structures (like raw AF2 predictions)
    and places hydrogens during its internal ``cleanProtein`` pass. If the input
    already contains hydrogen records, strip them into a temporary PDB so
    ``buildSystem`` never sees duplicate hydrogens.
    """
    with open(pdb_path, "r", encoding="utf-8", errors="replace") as fh:
        lines = fh.readlines()

    has_h = any(_is_hydrogen_atom_line(line) for line in lines)
    if not has_h:
        return pdb_path, None

    with tempfile.NamedTemporaryFile(
        mode="w", suffix=".heavy.pdb", encoding="utf-8", delete=False
    ) as tf:
        for line in lines:
            if _is_hydrogen_atom_line(line):
                continue
            tf.write(line)
        heavy_tmp = tf.name
    return heavy_tmp, heavy_tmp


_CLEAN_PDB_PREFIXES: tuple[str, ...] = (
    "ATOM",
    "HETATM",
    "MODEL",
    "TER",
    "END",
    "LINK",
    "CONECT",
    "SSBOND",
)

# Acceptable liblbfgs return statuses matching third_party/omm_relax/lbfgs/lbfgs.h verbatim.
# Note: -995 is LBFGSERR_INVALIDPARAMETERS and -994 is LBFGSERR_INCREASEGRADIENT (both hard failures).
_ACCEPTABLE_LBFGS_STATUSES: frozenset[int] = frozenset({
    0,      # LBFGS_SUCCESS / LBFGS_CONVERGENCE
    1,      # LBFGS_STOP
    2,      # LBFGS_ALREADY_MINIMIZED
    -1001,  # LBFGSERR_ROUNDING_ERROR
    -1000,  # LBFGSERR_MINIMUMSTEP
    -999,   # LBFGSERR_MAXIMUMSTEP
    -998,   # LBFGSERR_MAXIMUMLINESEARCH
    -997,   # LBFGSERR_MAXIMUMITERATION
    -996,   # LBFGSERR_WIDTHTOOSMALL
})


def _sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _clean_pdb_file(pdb_path: str) -> None:
    """Filter PDB records in place without importing JAX-bearing ``generic_utils``."""
    with open(pdb_path, "r", encoding="utf-8", errors="replace") as f_in:
        kept = [line for line in f_in if line.startswith(_CLEAN_PDB_PREFIXES)]
    with open(pdb_path, "w", encoding="utf-8") as f_out:
        f_out.writelines(kept)


def _is_finite_number(val: Any) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return False
    return math.isfinite(float(val))


def _validate_omm_result_meta(
    meta: Any,
    *,
    require_ok: bool = True,
    context: str,
) -> dict[str, Any]:
    """Validate ``omm-relax`` JSON result metadata strictly before accepting output."""
    if not isinstance(meta, dict) or not meta:
        raise RuntimeError(f"omm-relax ({context}) returned empty or non-object metadata: {meta!r}")
    if require_ok and meta.get("ok") is not True:
        err_msg = str(meta.get("error") or f"missing/false 'ok' field in response: {meta!r}")
        raise RuntimeError(f"omm-relax ({context}) failed: {err_msg}")
    if "ok" in meta and meta.get("ok") is False:
        err_msg = str(meta.get("error") or "unknown omm-relax error")
        raise RuntimeError(f"omm-relax ({context}) failed: {err_msg}")

    for req_key in ("initial_energy", "final_energy"):
        if req_key not in meta or not _is_finite_number(meta[req_key]):
            raise RuntimeError(
                f"omm-relax ({context}) returned missing or non-finite {req_key}: {meta.get(req_key)!r}"
            )
    for opt_num in ("rmsd", "seconds"):
        if opt_num in meta and not _is_finite_number(meta[opt_num]):
            raise RuntimeError(
                f"omm-relax ({context}) returned non-finite {opt_num}: {meta.get(opt_num)!r}"
            )

    passes = meta.get("passes")
    if isinstance(passes, bool) or not isinstance(passes, int) or passes < 1:
        raise RuntimeError(
            f"omm-relax ({context}) returned invalid pass count {passes!r} (expected integer >= 1)"
        )
    if "status" not in meta:
        raise RuntimeError(
            f"omm-relax ({context}) omitted required minimizer 'status' field: {meta!r}"
        )
    st = meta["status"]
    if isinstance(st, bool) or not isinstance(st, int) or st not in _ACCEPTABLE_LBFGS_STATUSES:
        raise RuntimeError(
            f"omm-relax ({context}) reported hard L-BFGS failure status={st!r}"
        )
    return meta


def _canonicalize_nterm_hydrogens_in_structure(structure: Any) -> int:
    """Rename N-terminal amine proton ``H -> H1`` when ``H2`` & ``H3`` exist (and ``H1`` absent).

    Matches Rosetta/tmol ``:nterm`` atom naming so ``tmol.pose_stack_from_file(..., no_optH=True)``
    retains all 3 minimized N-terminal proton coordinates without rebuilding ``H1`` into clashes.
    Preserves internal backbone amide ``H`` and N-terminal Proline (``H2``/``H3`` only).
    """
    renamed = 0
    for model in structure:
        for chain in model:
            for residue in chain:
                if "H" in residue and "H2" in residue and "H3" in residue and "H1" not in residue:
                    atoms = list(residue.get_atoms())
                    for atom in atoms:
                        residue.detach_child(atom.id)
                    for atom in atoms:
                        if atom.id == "H":
                            atom.id = "H1"
                            atom.name = "H1"
                            atom.fullname = " H1 "
                            renamed += 1
                        residue.add(atom)
    return renamed


def _capture_source_reference(
    pdb_file_path: str,
) -> tuple[
    dict[tuple[str, Any], float],
    dict[tuple[str, Any], Any],
    dict[tuple[str, Any, str, str], tuple[float, float, float]],
]:
    """Parse ``pdb_file_path`` once to capture residue B-factors, keyed CA atoms, and altloc-keyed heavy coords."""
    from Bio.PDB import PDBParser, Polypeptide

    bfactors: dict[tuple[str, Any], float] = {}
    ref_ca_by_key: dict[tuple[str, Any], Any] = {}
    ref_heavy_coords: dict[tuple[str, Any, str, str], tuple[float, float, float]] = {}
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("original", pdb_file_path)
    for model in structure:
        for chain in model:
            for residue in chain:
                if not Polypeptide.is_aa(residue, standard=True):
                    continue
                res_key = (chain.id, residue.id)
                if "CA" in residue:
                    ca_atom = residue["CA"]
                    ref_ca_by_key[res_key] = ca_atom
                    bfactors[res_key] = float(ca_atom.get_bfactor())
                else:
                    atom = next(residue.get_atoms(), None)
                    if atom is not None:
                        bfactors[res_key] = float(atom.get_bfactor())
                for atom in residue.get_unpacked_list():
                    elem = (getattr(atom, "element", "") or "").strip().upper()
                    aname = atom.get_name().strip().upper()
                    if elem in ("H", "D") or (not elem and aname.startswith("H")):
                        continue
                    altloc = atom.get_altloc() or " "
                    c = atom.coord
                    ref_heavy_coords[(chain.id, residue.id, atom.get_name(), altloc)] = (
                        float(c[0]),
                        float(c[1]),
                        float(c[2]),
                    )
    return bfactors, ref_ca_by_key, ref_heavy_coords


def _capture_residue_bfactors(pdb_file_path: str) -> dict[tuple[str, Any], float]:
    """Lazily record original per-residue CA B-factors keyed by ``(chain_id, residue_id)``."""
    try:
        bfactors, _ref_ca, _ref_heavy = _capture_source_reference(pdb_file_path)
        return bfactors
    except Exception:
        return {}


def _restore_residue_bfactors(pdb_file_path: str, bfactors: dict[tuple[str, Any], float]) -> None:
    """Lazily restore saved per-residue B-factors onto all atoms of matching residues."""
    if not bfactors:
        return
    try:
        from Bio.PDB import PDBIO, PDBParser
    except Exception:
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
            pdb_io = PDBIO()
            pdb_io.set_structure(structure)
            pdb_io.save(pdb_file_path)
    except Exception:
        pass


def _count_standard_aa_by_chain(pdb_path: str) -> dict[str, int]:
    """Return observed ``{chain_id: standard_aa_residue_count}`` for the first model in ``pdb_path``."""
    from Bio.PDB import PDBParser, Polypeptide

    structure = PDBParser(QUIET=True).get_structure("chk_chains", pdb_path)
    model = next(structure.get_models(), None)
    if model is None:
        return {}
    counts: dict[str, int] = {}
    for chain in model:
        counts[chain.id] = sum(
            1 for residue in chain if Polypeptide.is_aa(residue, standard=True)
        )
    return counts


def _prepare_deconcat_pdb(pdb_file_path: str) -> tuple[str, str | None, tuple[list[str], str] | None]:
    """De-concatenate chain ``'A'`` into target subchains for multi-segment targets.

    Validates the configured starting PDB (when set) and the *actually observed*
    chain/residue counts produced in the de-concatenated PDB, failing fast on
    malformed starting PDBs, observed count mismatches, or 1-residue chains
    (which ``omm-relax``'s ``cleanup.h`` would drop).
    """
    from .biopython_utils import prepare_deconcatenated_pdb

    start_path = os.environ.get("BINDCRAFT_STARTING_PDB", "").strip()
    chains_spec = os.environ.get("BINDCRAFT_TARGET_CHAINS", "").strip()
    requested_chains = [c.strip() for c in chains_spec.split(",") if c.strip()] if chains_spec else []

    if start_path and requested_chains:
        if not os.path.isfile(start_path):
            raise RuntimeError(
                f"omm-cuda configured BINDCRAFT_STARTING_PDB does not exist: {start_path!r}"
            )
        try:
            start_counts = _count_standard_aa_by_chain(start_path)
        except Exception as exc:
            raise RuntimeError(
                f"omm-cuda failed to parse configured BINDCRAFT_STARTING_PDB {start_path!r}: {exc}"
            ) from exc
        if not start_counts:
            raise RuntimeError(
                f"omm-cuda configured BINDCRAFT_STARTING_PDB {start_path!r} contains no valid standard amino-acid chains"
            )
        missing_req = [cid for cid in requested_chains if start_counts.get(cid, 0) <= 0]
        if missing_req:
            raise RuntimeError(
                f"omm-cuda configured target chain(s) {missing_req} missing or empty in starting PDB {start_path!r} "
                f"(observed chains: {start_counts})"
            )

    try:
        deconcat_tmp, new_chain_ids, lengths = prepare_deconcatenated_pdb(
            pdb_file_path, source_chain_id="A"
        )
    except Exception as exc:
        raise RuntimeError(
            f"omm-cuda multi-chain target de-concatenation failed for {os.path.basename(pdb_file_path)}: {exc}"
        ) from exc

    if not deconcat_tmp or not new_chain_ids:
        if len(requested_chains) >= 2 and start_path:
            raise RuntimeError(
                f"omm-cuda multi-chain target ({chains_spec!r} in {start_path!r}) failed to de-concatenate "
                f"for {os.path.basename(pdb_file_path)}; refusing to relax unsplit concatenated chain"
            )
        return pdb_file_path, None, None

    try:
        observed_counts = _count_standard_aa_by_chain(deconcat_tmp)
        exp_lengths = [int(x) for x in (lengths or [])]
        obs_target_counts = [observed_counts.get(cid, 0) for cid in new_chain_ids]

        if any(cnt < 2 for cnt in obs_target_counts):
            raise RuntimeError(
                f"omm-cuda cannot safely relax multi-segment target with observed 1-residue segment(s) "
                f"(observed={dict(zip(new_chain_ids, obs_target_counts))}, configured={exp_lengths}) "
                f"because omm-relax drops 1-residue chains; use --relax-backend backend."
            )
        if exp_lengths and any(seg_len < 2 for seg_len in exp_lengths):
            raise RuntimeError(
                f"omm-cuda cannot safely relax multi-segment target with 1-residue segment(s) "
                f"(lengths={exp_lengths}) because omm-relax drops 1-residue chains; use --relax-backend backend."
            )
        if exp_lengths and (len(obs_target_counts) != len(exp_lengths) or obs_target_counts != exp_lengths):
            raise RuntimeError(
                f"omm-cuda de-concatenated target segment count mismatch for {os.path.basename(pdb_file_path)}: "
                f"observed={dict(zip(new_chain_ids, obs_target_counts))} vs expected={exp_lengths}"
            )
        short_other = {cid: cnt for cid, cnt in observed_counts.items() if cnt < 2}
        if short_other:
            raise RuntimeError(
                f"omm-cuda observed chain(s) with <2 residues after de-concatenation ({short_other}); "
                f"use --relax-backend backend."
            )
    except Exception:
        try:
            os.remove(deconcat_tmp)
        except OSError:
            pass
        raise

    return deconcat_tmp, deconcat_tmp, (list(new_chain_ids), "A")


def _register_staged_work_out(abort_token: str | None, work_out: str) -> None:
    if not abort_token or not work_out:
        return
    with _STAGED_WORK_OUTS_LOCK:
        _STAGED_WORK_OUTS.setdefault(abort_token, set()).add(work_out)


def _unregister_staged_work_out(abort_token: str | None, work_out: str | None) -> None:
    if not abort_token or not work_out:
        return
    with _STAGED_WORK_OUTS_LOCK:
        paths = _STAGED_WORK_OUTS.get(abort_token)
        if paths is not None:
            paths.discard(work_out)
            if not paths:
                _STAGED_WORK_OUTS.pop(abort_token, None)


def _prepare_omm_relax_item(
    src_pdb: str,
    dst_pdb: str,
    *,
    abort_token: str | None = None,
) -> dict[str, Any]:
    dst_dir = os.path.dirname(dst_pdb) or "."
    os.makedirs(dst_dir, exist_ok=True)
    original_bfactors, ref_ca_by_key, ref_heavy_coords = _capture_source_reference(src_pdb)
    if not ref_ca_by_key:
        raise RuntimeError(
            f"omm-relax input PDB contains no standard amino acid CA atoms: {os.path.basename(src_pdb)}"
        )
    deconcat_in, deconcat_tmp, reconcat_spec = _prepare_deconcat_pdb(src_pdb)
    work_in, heavy_tmp = _strip_hydrogens_if_present(deconcat_in)
    src_sha256 = _sha256_file(src_pdb)
    work_in_sha256 = src_sha256 if work_in == src_pdb else _sha256_file(work_in)
    with tempfile.NamedTemporaryFile(
        dir=dst_dir, prefix=".omm_relax_", suffix=".pdb", delete=False
    ) as tf_out:
        work_out = tf_out.name
    _register_staged_work_out(abort_token, work_out)
    return {
        "src_pdb": src_pdb,
        "dst_pdb": dst_pdb,
        "basename": os.path.basename(src_pdb),
        "original_bfactors": original_bfactors,
        "ref_ca_by_key": ref_ca_by_key,
        "ref_heavy_coords": ref_heavy_coords,
        "src_sha256": src_sha256,
        "work_in_sha256": work_in_sha256,
        "work_in": work_in,
        "deconcat_tmp": deconcat_tmp,
        "heavy_tmp": heavy_tmp,
        "reconcat_spec": reconcat_spec,
        "work_out": work_out,
        "abort_token": abort_token,
    }


def _align_restore_and_clean_single_pass(
    work_out: str,
    ref_ca_by_key: dict[tuple[str, Any], Any],
    bfactors: dict[tuple[str, Any], float],
    *,
    ref_heavy_coords: dict[tuple[str, Any, str, str], tuple[float, float, float]] | None = None,
    require_displacement: bool = True,
) -> None:
    """Validate all atoms/altlocs, canonicalize N-term H->H1, align by residue ID, verify post-alignment displacement, and clean."""
    from Bio.PDB import PDBIO, PDBParser, Polypeptide, Superimposer

    if not ref_ca_by_key:
        raise RuntimeError("Source reference has no standard amino acid CA atoms")

    structure = PDBParser(QUIET=True).get_structure("relaxed", work_out)
    _canonicalize_nterm_hydrogens_in_structure(structure)

    align_ca_by_key: dict[tuple[str, Any], Any] = {}
    actual_heavy_keys: set[tuple[str, Any, str, str]] = set()
    all_unpacked_atoms: list[Any] = []

    for model in structure:
        for chain in model:
            for residue in chain:
                res_key = (chain.id, residue.id)
                is_std_aa = Polypeptide.is_aa(residue, standard=True)
                res_atoms = residue.get_unpacked_list()
                for atom in res_atoms:
                    all_unpacked_atoms.append(atom)
                    c = atom.coord
                    cx, cy, cz = float(c[0]), float(c[1]), float(c[2])
                    if not (math.isfinite(cx) and math.isfinite(cy) and math.isfinite(cz)):
                        raise RuntimeError(
                            f"omm-relax produced non-finite coordinate on {chain.id}:{residue.id[1]}:{atom.get_name()} "
                            f"(altloc={atom.get_altloc()!r})"
                        )
                    if is_std_aa:
                        elem = (getattr(atom, "element", "") or "").strip().upper()
                        aname = atom.get_name().strip().upper()
                        if not (elem in ("H", "D") or (not elem and aname.startswith("H"))):
                            altloc = atom.get_altloc() or " "
                            actual_heavy_keys.add((chain.id, residue.id, atom.get_name(), altloc))
                if is_std_aa and "CA" in residue:
                    align_ca_by_key[res_key] = residue["CA"]
                if bfactors:
                    val = bfactors.get(res_key)
                    if val is not None:
                        for atom in res_atoms:
                            atom.set_bfactor(val)

    if not all_unpacked_atoms or not align_ca_by_key:
        raise RuntimeError("omm-relax output contains no standard amino acid CA atoms")

    expected_keys = set(ref_ca_by_key.keys())
    actual_keys = set(align_ca_by_key.keys())
    if len(align_ca_by_key) != len(ref_ca_by_key) or actual_keys != expected_keys:
        missing = sorted(expected_keys - actual_keys)[:5]
        extra = sorted(actual_keys - expected_keys)[:5]
        raise RuntimeError(
            f"omm-relax output residue mismatch: got {len(align_ca_by_key)} CA atoms "
            f"vs expected {len(ref_ca_by_key)} (missing={missing}, extra={extra})"
        )

    if ref_heavy_coords is not None:
        expected_heavy_keys = set(ref_heavy_coords.keys())
        missing_heavy = expected_heavy_keys - actual_heavy_keys
        if missing_heavy:
            sample_missing = sorted(missing_heavy)[:5]
            raise RuntimeError(
                f"omm-relax output missing {len(missing_heavy)}/{len(expected_heavy_keys)} "
                f"source heavy atoms (e.g. {sample_missing})"
            )

    matched_ref_ca = [ref_ca_by_key[k] for k in ref_ca_by_key]
    matched_aln_ca = [align_ca_by_key[k] for k in ref_ca_by_key]
    sup = Superimposer()
    sup.set_atoms(matched_ref_ca, matched_aln_ca)
    sup.apply(all_unpacked_atoms)

    buf = io.StringIO()
    pdb_io = PDBIO()
    pdb_io.set_structure(structure)
    pdb_io.save(buf)
    cleaned_lines = [
        line
        for line in buf.getvalue().splitlines(keepends=True)
        if line.startswith(_CLEAN_PDB_PREFIXES)
    ]

    atom_line_count = 0
    matched_published_heavy: set[tuple[str, Any, str, str]] = set()
    max_published_heavy_disp_sq = 0.0
    for line in cleaned_lines:
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atom_line_count += 1
        if len(line) < 54:
            raise RuntimeError(f"omm-relax cleaned PDB contains truncated coordinate line: {line!r}")
        try:
            px = float(line[30:38])
            py = float(line[38:46])
            pz = float(line[46:54])
        except ValueError as exc:
            raise RuntimeError(f"omm-relax cleaned PDB contains unparseable coordinates: {line!r}") from exc
        if not (math.isfinite(px) and math.isfinite(py) and math.isfinite(pz)):
            raise RuntimeError(f"omm-relax cleaned PDB contains non-finite coordinates: {line!r}")
        if ref_heavy_coords is not None and line.startswith("ATOM  "):
            ch = line[21:22]
            try:
                resseq = int(line[22:26])
            except ValueError:
                continue
            icode = line[26:27]
            aname = line[12:16].strip()
            altloc = line[16:17]
            atom_key = (ch, (" ", resseq, icode), aname, altloc)
            ref_xyz = ref_heavy_coords.get(atom_key)
            if ref_xyz is not None:
                matched_published_heavy.add(atom_key)
                dx = px - round(ref_xyz[0], 3)
                dy = py - round(ref_xyz[1], 3)
                dz = pz - round(ref_xyz[2], 3)
                d2 = dx * dx + dy * dy + dz * dz
                if d2 > max_published_heavy_disp_sq:
                    max_published_heavy_disp_sq = d2

    if atom_line_count == 0:
        raise RuntimeError("omm-relax cleaned output contains no ATOM/HETATM records")

    if require_displacement and ref_heavy_coords is not None:
        if len(matched_published_heavy) < len(ref_heavy_coords) or max_published_heavy_disp_sq <= 1e-12:
            raise RuntimeError(
                "omm-relax output had zero post-alignment heavy-atom coordinate displacement on published PDB "
                "(possible rigid-body shift or unrelaxed copy-through)"
            )

    with open(work_out, "w", encoding="utf-8") as fh:
        fh.writelines(cleaned_lines)


def _finalize_omm_relax_item(
    item: dict[str, Any],
    *,
    abort_check: Callable[[], bool] | None = None,
    publish_lock: threading.Lock | None = None,
) -> None:
    work_out = item["work_out"]
    if not work_out or not os.path.isfile(work_out) or os.path.getsize(work_out) == 0:
        raise RuntimeError(f"omm-relax produced empty output for {item['basename']}")

    work_out_sha256 = _sha256_file(work_out)
    if work_out_sha256 == item["work_in_sha256"] or work_out_sha256 == item["src_sha256"]:
        raise RuntimeError(
            f"omm-relax produced byte-identical copy-through output for {item['basename']}"
        )

    reconcat_spec = item["reconcat_spec"]
    if reconcat_spec is not None:
        from .biopython_utils import merge_chains_into_single

        src_chains, dest_chain = reconcat_spec
        _vprint(f"[omm-cuda-Relax] Re-concatenating segments {src_chains} back into chain {dest_chain}")
        merge_chains_into_single(
            work_out, src_chains, dest_chain_id=dest_chain, output_path=work_out
        )

    _align_restore_and_clean_single_pass(
        work_out,
        item["ref_ca_by_key"],
        item.get("original_bfactors") or {},
        ref_heavy_coords=item.get("ref_heavy_coords"),
        require_displacement=True,
    )

    def _do_publish() -> None:
        if abort_check is not None and abort_check():
            raise _OmmWorkerAbortedError(
                f"omm-relax aborted before publishing output for {item['basename']}"
            )
        try:
            os.replace(work_out, item["dst_pdb"])
        except FileNotFoundError as exc:
            if abort_check is not None and abort_check():
                raise _OmmWorkerAbortedError(
                    f"omm-relax aborted during publication for {item['basename']}"
                ) from exc
            raise
        item["work_out"] = None
        _unregister_staged_work_out(item.get("abort_token"), work_out)

    if publish_lock is not None:
        with publish_lock:
            _do_publish()
    else:
        _do_publish()


def _cleanup_omm_relax_item(item: dict[str, Any] | None) -> None:
    if not item:
        return
    _unregister_staged_work_out(item.get("abort_token"), item.get("work_out"))
    for key in ("heavy_tmp", "deconcat_tmp", "work_out"):
        tmp_file = item.get(key)
        if tmp_file and os.path.isfile(tmp_file):
            try:
                os.remove(tmp_file)
            except OSError:
                pass


def _parse_last_json_line(stdout_text: str) -> dict[str, Any]:
    for line in reversed((stdout_text or "").splitlines()):
        stripped = line.strip()
        if stripped.startswith("{") and stripped.endswith("}"):
            try:
                parsed = json.loads(stripped)
                if isinstance(parsed, dict):
                    return parsed
            except json.JSONDecodeError:
                continue
    return {}


# Job-scoped tracking: owner_token -> (binary_path, {active Popen children})
_ACTIVE_ONESHOT_PROCS: dict[str, tuple[str, set[subprocess.Popen[str]]]] = {}
_ACTIVE_ONESHOT_LOCK = threading.Lock()
# Job-scoped staged temp files revoked on abort so paused os.replace cannot overwrite dst_pdb
_STAGED_WORK_OUTS: dict[str, set[str]] = {}
_STAGED_WORK_OUTS_LOCK = threading.Lock()


def _terminate_and_reap_proc(proc: subprocess.Popen[Any]) -> None:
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
    finally:
        for stream in (proc.stdin, proc.stdout, proc.stderr):
            if stream is not None:
                try:
                    stream.close()
                except Exception:
                    pass


def _run_omm_relax_oneshot(
    binary_path: str,
    in_pdb: str,
    out_pdb: str,
    opts: dict[str, Any],
    timeout: float,
    *,
    abort_check: Callable[[], bool] | None = None,
    abort_token: str | None = None,
) -> dict[str, Any]:
    if abort_check is not None and abort_check():
        raise _OmmWorkerAbortedError("omm-relax oneshot aborted before launch")

    bin_key = os.path.abspath(binary_path)
    owner_key = abort_token or f"oneshot:{uuid.uuid4().hex}"
    cmd = [
        binary_path,
        f"--pdb={in_pdb}",
        f"--out={out_pdb}",
        f"--max-outer={int(opts['max_outer'])}",
        f"--max-iterations={int(opts['max_iterations'])}",
        f"--tolerance={float(opts['tolerance'])}",
        f"--seed={int(opts['seed'])}",
    ]
    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    with _ACTIVE_ONESHOT_LOCK:
        entry = _ACTIVE_ONESHOT_PROCS.get(owner_key)
        if entry is None:
            _ACTIVE_ONESHOT_PROCS[owner_key] = (bin_key, {proc})
        else:
            entry[1].add(proc)
    try:
        if abort_check is not None and abort_check():
            _terminate_and_reap_proc(proc)
            raise _OmmWorkerAbortedError("omm-relax oneshot aborted during launch")
        try:
            stdout_text, stderr_text = proc.communicate(timeout=timeout)
        except subprocess.TimeoutExpired as exc:
            _terminate_and_reap_proc(proc)
            raise TimeoutError(f"omm-relax oneshot timed out after {timeout}s") from exc
    finally:
        with _ACTIVE_ONESHOT_LOCK:
            entry = _ACTIVE_ONESHOT_PROCS.get(owner_key)
            if entry is not None:
                entry[1].discard(proc)
                if not entry[1]:
                    _ACTIVE_ONESHOT_PROCS.pop(owner_key, None)
        _terminate_and_reap_proc(proc)

    if abort_check is not None and abort_check():
        raise _OmmWorkerAbortedError("omm-relax oneshot aborted")
    if proc.returncode != 0:
        detail = (stderr_text or stdout_text or "").strip()
        raise RuntimeError(
            f"omm-relax ({binary_path}) exited with code {proc.returncode}: {detail}"
        )
    meta = _parse_last_json_line(stdout_text)
    meta = _validate_omm_result_meta(meta, require_ok=True, context="oneshot")
    meta["mode"] = "oneshot"
    return meta


class _PersistentOmmRelaxWorker:
    """Long-lived ``omm-relax --serve`` CUDA daemon with automatic oneshot fallback.

    Amortizes CUDA context creation (~150 ms) across structures while retaining
    compatibility with upstream ``omm-relax`` binaries that only support single-shot
    ``--pdb=... --out=...`` invocations.
    """

    def __init__(self, binary_path: str):
        self.binary_path = binary_path
        self._lock = threading.Lock()
        self._proc_lock = threading.Lock()
        self._proc: subprocess.Popen[bytes] | None = None
        self._stderr_lines: collections.deque[str] = collections.deque(maxlen=80)
        self._stderr_thread: threading.Thread | None = None
        self._serve_supported: bool | None = None
        self._abort_gen: int = 0
        self._current_owner_token: str | None = None

    @property
    def pid(self) -> int | None:
        proc = self._proc
        if proc is not None and proc.poll() is None:
            return proc.pid
        return None

    def _drain_stderr(self, pipe) -> None:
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

    def _stderr_tail(self) -> str:
        return "\n".join(self._stderr_lines).strip()

    def _cleanup_process(self, graceful: bool = False) -> None:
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
                wait_s = 5.0 if graceful else 2.0
                try:
                    proc.wait(timeout=wait_s)
                except subprocess.TimeoutExpired:
                    proc.terminate()
                    try:
                        proc.wait(timeout=2.0)
                    except subprocess.TimeoutExpired:
                        proc.kill()
                        proc.wait(timeout=2.0)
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

    def _read_response_line(self, proc: subprocess.Popen[bytes], timeout: float | None) -> bytes:
        stdout = proc.stdout
        if stdout is None:
            raise EOFError("omm-relax daemon stdout closed")
        if timeout is None:
            line = stdout.readline()
            if not line:
                raise EOFError("omm-relax daemon exited unexpectedly (EOF)")
            return line

        fd = stdout.fileno()
        buf = bytearray()
        deadline = time.monotonic() + float(timeout)
        with selectors.DefaultSelector() as sel:
            sel.register(fd, selectors.EVENT_READ)
            while True:
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    raise TimeoutError(f"omm-relax daemon timed out after {timeout}s")
                events = sel.select(timeout=remaining)
                if not events:
                    raise TimeoutError(f"omm-relax daemon timed out after {timeout}s")
                ch = os.read(fd, 1)
                if not ch:
                    raise EOFError("omm-relax daemon exited unexpectedly (EOF)")
                buf.extend(ch)
                if ch == b"\n":
                    return bytes(buf)

    def _start_and_probe(
        self,
        timeout: float,
        *,
        start_gen: int | None = None,
        abort_check: Callable[[], bool] | None = None,
    ) -> subprocess.Popen[bytes] | None:
        with self._proc_lock:
            existing = self._proc
        if existing is not None and existing.poll() is None:
            return existing
        self._cleanup_process(graceful=False)
        self._stderr_lines.clear()

        with self._proc_lock:
            if (start_gen is not None and self._abort_gen != start_gen) or (
                abort_check is not None and abort_check()
            ):
                raise _OmmWorkerAbortedError("omm-relax daemon aborted before spawn")
            proc = subprocess.Popen(
                [self.binary_path, "--serve"],
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                bufsize=0,
            )
            self._proc = proc
        self._stderr_thread = threading.Thread(
            target=self._drain_stderr,
            args=(proc.stderr,),
            name=f"omm-relax-stderr-{proc.pid}",
            daemon=True,
        )
        self._stderr_thread.start()

        if self._serve_supported is True:
            return proc

        probe_timeout = min(30.0, float(timeout))
        try:
            assert proc.stdin is not None
            proc.stdin.write(b'{"cmd": "ping"}\n')
            proc.stdin.flush()
            raw = self._read_response_line(proc, probe_timeout)
            resp = json.loads(raw.decode("utf-8", errors="replace"))
            if isinstance(resp, dict) and resp.get("ok") is True:
                self._serve_supported = True
                return proc
        except TimeoutError:
            self._cleanup_process(graceful=False)
            raise
        except Exception:
            pass

        # Drain stderr briefly so we can detect upstream binaries rejecting `--serve`.
        if self._stderr_thread is not None:
            self._stderr_thread.join(timeout=0.5)
        self._cleanup_process(graceful=False)
        self._serve_supported = False
        _vprint(
            f"[omm-cuda-Relax] Binary {self.binary_path} does not support --serve; "
            "using single-shot omm-relax invocations."
        )
        return None

    def _send_relax_once(
        self,
        payload: dict[str, Any],
        timeout: float,
        *,
        start_gen: int | None = None,
        abort_check: Callable[[], bool] | None = None,
    ) -> dict[str, Any]:
        proc = self._start_and_probe(timeout, start_gen=start_gen, abort_check=abort_check)
        if proc is None:
            raise _ServeUnsupportedError()
        assert proc.stdin is not None
        req_bytes = (json.dumps(payload) + "\n").encode("utf-8")
        try:
            proc.stdin.write(req_bytes)
            proc.stdin.flush()
            raw_line = self._read_response_line(proc, timeout)
        except TimeoutError:
            self._cleanup_process(graceful=False)
            raise
        except (BrokenPipeError, EOFError, OSError) as exc:
            stderr_tail = self._stderr_tail()
            self._cleanup_process(graceful=False)
            raise _WorkerRestartableError(
                f"omm-relax daemon connection lost ({exc})"
                + (f": {stderr_tail}" if stderr_tail else "")
            ) from exc

        try:
            resp = json.loads(raw_line.decode("utf-8", errors="replace"))
        except json.JSONDecodeError as exc:
            stderr_tail = self._stderr_tail()
            self._cleanup_process(graceful=False)
            raise RuntimeError(
                f"omm-relax daemon returned invalid JSON: {raw_line!r}"
                + (f" (stderr: {stderr_tail})" if stderr_tail else "")
            ) from exc

        if not isinstance(resp, dict):
            self._cleanup_process(graceful=False)
            raise RuntimeError(f"omm-relax daemon returned non-object response: {resp!r}")

        if resp.get("ok") is not True:
            err_msg = str(resp.get("error") or f"unexpected omm-relax response without ok=true: {resp!r}")
            if resp.get("cuda_error") or resp.get("ok") is not False:
                self._cleanup_process(graceful=False)
            raise RuntimeError(f"omm-relax failed: {err_msg}")

        resp = _validate_omm_result_meta(resp, require_ok=True, context="serve")
        resp["mode"] = "serve"
        resp["worker_pid"] = proc.pid
        return resp

    def relax(
        self,
        in_pdb: str,
        out_pdb: str,
        opts: dict[str, Any],
        *,
        timeout: float,
        abort_check: Callable[[], bool] | None = None,
        abort_token: str | None = None,
    ) -> dict[str, Any]:
        payload = {
            "cmd": "relax",
            "pdb": in_pdb,
            "out": out_pdb,
            "max_outer": int(opts["max_outer"]),
            "max_iterations": int(opts["max_iterations"]),
            "tolerance": float(opts["tolerance"]),
            "seed": int(opts["seed"]),
        }
        with self._lock:
            if abort_check is not None and abort_check():
                raise _OmmWorkerAbortedError("omm-relax daemon aborted before request")
            with self._proc_lock:
                self._current_owner_token = abort_token
                start_gen = self._abort_gen
            try:
                if self._serve_supported is False:
                    return _run_omm_relax_oneshot(
                        self.binary_path,
                        in_pdb,
                        out_pdb,
                        opts,
                        timeout,
                        abort_check=abort_check,
                        abort_token=abort_token,
                    )
                for attempt in range(2):
                    if abort_check is not None and abort_check():
                        raise _OmmWorkerAbortedError("omm-relax daemon aborted before attempt")
                    try:
                        return self._send_relax_once(
                            payload, timeout, start_gen=start_gen, abort_check=abort_check
                        )
                    except _ServeUnsupportedError:
                        if self._abort_gen != start_gen or (abort_check is not None and abort_check()):
                            raise _OmmWorkerAbortedError("omm-relax daemon aborted")
                        return _run_omm_relax_oneshot(
                            self.binary_path,
                            in_pdb,
                            out_pdb,
                            opts,
                            timeout,
                            abort_check=abort_check,
                            abort_token=abort_token,
                        )
                    except _WorkerRestartableError as exc:
                        if self._abort_gen != start_gen or (abort_check is not None and abort_check()):
                            raise _OmmWorkerAbortedError("omm-relax daemon aborted") from exc
                        if attempt == 1:
                            raise
                raise RuntimeError("omm-relax daemon failed after restart")
            finally:
                with self._proc_lock:
                    if self._current_owner_token == abort_token:
                        self._current_owner_token = None

    def terminate_now(self, *, owner_token: str | None = None) -> None:
        """Atomically detach and force-terminate an owned ``omm-relax`` daemon without blocking on ``_lock``."""
        with self._proc_lock:
            if owner_token is not None and self._current_owner_token != owner_token:
                return
            self._abort_gen += 1
            proc = self._proc
            # Detach before releasing _proc_lock so a subsequent job can NEVER reuse this dying PID.
            self._proc = None
            if proc is not None:
                try:
                    if proc.poll() is None:
                        proc.terminate()
                except Exception:
                    pass
        if proc is None:
            return
        _terminate_and_reap_proc(proc)

    def shutdown(self) -> None:
        with self._lock:
            self._cleanup_process(graceful=True)


class _OmmWorkerAbortedError(RuntimeError):
    """Raised when an in-flight persistent ``omm-relax`` daemon is force-aborted on teardown."""


class _ServeUnsupportedError(Exception):
    """Internal signal that the external binary lacks ``--serve`` support."""


class _WorkerRestartableError(RuntimeError):
    """Internal signal that the persistent daemon died between requests and can restart once."""


_OMM_WORKERS: dict[str, _PersistentOmmRelaxWorker] = {}
_OMM_WORKERS_LOCK = threading.Lock()


def _get_omm_worker(binary_path: str) -> _PersistentOmmRelaxWorker:
    key = os.path.abspath(binary_path)
    with _OMM_WORKERS_LOCK:
        worker = _OMM_WORKERS.get(key)
        if worker is None:
            worker = _PersistentOmmRelaxWorker(key)
            _OMM_WORKERS[key] = worker
        return worker


def abort_omm_relax_workers(
    binary_paths: Iterable[str] | None = None,
    *,
    abort_token: str | None = None,
) -> bool:
    """Force-terminate and reap scoped (or all) ``omm-relax`` daemons, one-shot children, and staged files.

    Keeps staged-file registrations intact until unlink actually succeeds (or the file is
    confirmed absent) and returns ``True`` iff no staged output files remain unrevoked.
    """
    revoked_all = True
    with _STAGED_WORK_OUTS_LOCK:
        if abort_token is not None:
            token_items = [(abort_token, list(_STAGED_WORK_OUTS.get(abort_token, ())))]
        else:
            token_items = [(tok, list(paths)) for tok, paths in _STAGED_WORK_OUTS.items()]

    for tok, staged_paths in token_items:
        for p in staged_paths:
            if not p:
                _unregister_staged_work_out(tok, p)
                continue
            try:
                os.remove(p)
                _unregister_staged_work_out(tok, p)
            except FileNotFoundError:
                _unregister_staged_work_out(tok, p)
            except OSError:
                # Keep registration so retries / callers know revocation did not complete.
                revoked_all = False

    keys: set[str] | None = None
    if binary_paths is not None:
        keys = {os.path.abspath(p) for p in binary_paths if p}

    with _OMM_WORKERS_LOCK:
        if keys is None:
            targets = list(_OMM_WORKERS.values())
        else:
            targets = [
                _OMM_WORKERS[k] for k in keys if k in _OMM_WORKERS
            ]
    for worker in targets:
        try:
            worker.terminate_now(owner_token=abort_token)
        except Exception:
            pass

    with _ACTIVE_ONESHOT_LOCK:
        if abort_token is not None:
            entry = _ACTIVE_ONESHOT_PROCS.get(abort_token)
            oneshot_procs = list(entry[1]) if entry is not None else []
        elif keys is None:
            oneshot_procs = [p for _bk, group in _ACTIVE_ONESHOT_PROCS.values() for p in group]
        else:
            oneshot_procs = [
                p
                for bk, group in _ACTIVE_ONESHOT_PROCS.values()
                if bk in keys
                for p in group
            ]
    for proc in oneshot_procs:
        _terminate_and_reap_proc(proc)
    return revoked_all


def shutdown_omm_relax_workers() -> None:
    """Gracefully terminate all persistent ``omm-relax`` daemons."""
    with _OMM_WORKERS_LOCK:
        workers = list(_OMM_WORKERS.values())
        _OMM_WORKERS.clear()
    for worker in workers:
        try:
            worker.shutdown()
        except Exception:
            pass


atexit.register(shutdown_omm_relax_workers)


def _active_async_relax_scope():
    """Return an accepting thread-local ``AsyncTmolRelaxScope`` without importing heavy modules."""
    tmol_mod = sys.modules.get("functions.tmol_utils")
    if tmol_mod is None:
        return None
    tls = getattr(tmol_mod, "_ASYNC_TMOL_SCOPE_TLS", None)
    scope = getattr(tls, "scope", None) if tls is not None else None
    if (
        scope is not None
        and callable(getattr(scope, "accepts_submission", None))
        and callable(getattr(scope, "submit_custom_relax", None))
        and scope.accepts_submission()
    ):
        return scope
    return None


def omm_relax_single(
    pdb_file: str,
    relaxed_pdb_path: str,
    *,
    binary_path: str | None = None,
    persistent: bool | None = None,
    timeout: float | None = None,
    max_outer: int | None = None,
    max_iterations: int | None = None,
    tolerance: float | None = None,
    seed: int | None = None,
    perf_report: dict[str, Any] | None = None,
    _abort_check: Callable[[], bool] | None = None,
    _abort_token: str | None = None,
    _publish_lock: threading.Lock | None = None,
) -> dict[str, Any]:
    """Relax a single PDB structure using the CUDA ``omm-relax`` binary.

    Never falls back to ``tmol``, ``openmm``, or ``pyrosetta``.
    """
    if _abort_check is not None and _abort_check():
        raise _OmmWorkerAbortedError("omm-relax aborted before start")
    resolved_bin = require_omm_relax_binary(binary_path)
    src_pdb = os.path.abspath(pdb_file)
    dst_pdb = os.path.abspath(relaxed_pdb_path)
    if not os.path.isfile(src_pdb):
        raise FileNotFoundError(f"omm-relax input PDB not found: {src_pdb}")

    active_scope = _active_async_relax_scope() if perf_report is None else None
    if active_scope is not None:
        job_token = uuid.uuid4().hex
        job_publish_lock = threading.Lock()

        def _run_single_sync(pairs, *, abort_check=None):
            p_in, p_out = pairs[0]
            return omm_relax_single(
                p_in,
                p_out,
                binary_path=resolved_bin,
                persistent=persistent,
                timeout=timeout,
                max_outer=max_outer,
                max_iterations=max_iterations,
                tolerance=tolerance,
                seed=seed,
                _abort_check=abort_check,
                _abort_token=job_token,
                _publish_lock=job_publish_lock,
            )

        return active_scope.submit_custom_relax(
            [(src_pdb, dst_pdb)],
            relax_callable=_run_single_sync,
            abort_handler=lambda: abort_omm_relax_workers([resolved_bin], abort_token=job_token),
            publish_lock=job_publish_lock,
            relax_backend="omm-cuda",
            timeout=timeout,
        )

    use_persistent = _resolve_omm_persistent(persistent)
    resolved_timeout = _resolve_omm_timeout(timeout)
    opts = _resolve_omm_options(
        max_outer=max_outer,
        max_iterations=max_iterations,
        tolerance=tolerance,
        seed=seed,
    )

    t0 = time.monotonic()
    item = None
    try:
        if _abort_check is not None and _abort_check():
            raise _OmmWorkerAbortedError("omm-relax aborted before prepare")
        item = _prepare_omm_relax_item(src_pdb, dst_pdb, abort_token=_abort_token)
        if _abort_check is not None and _abort_check():
            raise _OmmWorkerAbortedError("omm-relax aborted before execution")
        if use_persistent:
            worker = _get_omm_worker(resolved_bin)
            meta = worker.relax(
                item["work_in"],
                item["work_out"],
                opts,
                timeout=resolved_timeout,
                abort_check=_abort_check,
                abort_token=_abort_token,
            )
        else:
            meta = _run_omm_relax_oneshot(
                resolved_bin,
                item["work_in"],
                item["work_out"],
                opts,
                resolved_timeout,
                abort_check=_abort_check,
                abort_token=_abort_token,
            )
        _finalize_omm_relax_item(
            item,
            abort_check=_abort_check,
            publish_lock=_publish_lock,
        )
        meta["total_seconds"] = round(time.monotonic() - t0, 6)
        meta["binary_path"] = resolved_bin
        if isinstance(perf_report, dict):
            perf_report.update(meta)
        _vprint(
            f"[omm-cuda-Relax] Relaxed {item['basename']} in {meta['total_seconds']:.3f}s "
            f"(mode={meta.get('mode')})"
        )
        return meta
    finally:
        _cleanup_omm_relax_item(item)


def omm_relax_batch(
    pdb_pairs: Iterable[tuple[str, str]],
    *,
    binary_path: str | None = None,
    persistent: bool | None = None,
    timeout: float | None = None,
    max_outer: int | None = None,
    max_iterations: int | None = None,
    tolerance: float | None = None,
    seed: int | None = None,
    _abort_check: Callable[[], bool] | None = None,
    _abort_token: str | None = None,
    _publish_lock: threading.Lock | None = None,
) -> list[dict[str, Any]] | dict[str, Any]:
    """Relax a batch of ``(input_pdb, output_pdb)`` structures over one warm ``omm-relax`` daemon.

    When called inside an active ``AsyncTmolRelaxScope``, dispatches ``omm-cuda``
    relaxation (followed by optional batched ``tmol`` scoring) asynchronously so
    monomer AF2 validation overlaps in parallel. Never falls back to ``tmol``,
    ``openmm``, or ``pyrosetta``.
    """
    pairs = [(os.path.abspath(src), os.path.abspath(dst)) for src, dst in pdb_pairs]
    if not pairs:
        return []
    if _abort_check is not None and _abort_check():
        raise _OmmWorkerAbortedError("omm-relax batch aborted before start")
    resolved_bin = require_omm_relax_binary(binary_path)
    for src_pdb, _dst_pdb in pairs:
        if not os.path.isfile(src_pdb):
            raise FileNotFoundError(f"omm-relax input PDB not found: {src_pdb}")

    active_scope = _active_async_relax_scope()
    if active_scope is not None:
        job_token = uuid.uuid4().hex
        job_publish_lock = threading.Lock()

        def _run_batch_sync(norm_pairs, *, abort_check=None):
            return omm_relax_batch(
                norm_pairs,
                binary_path=resolved_bin,
                persistent=persistent,
                timeout=timeout,
                max_outer=max_outer,
                max_iterations=max_iterations,
                tolerance=tolerance,
                seed=seed,
                _abort_check=abort_check,
                _abort_token=job_token,
                _publish_lock=job_publish_lock,
            )

        return active_scope.submit_custom_relax(
            pairs,
            relax_callable=_run_batch_sync,
            abort_handler=lambda: abort_omm_relax_workers([resolved_bin], abort_token=job_token),
            publish_lock=job_publish_lock,
            relax_backend="omm-cuda",
            timeout=timeout,
        )

    results: list[dict[str, Any]] = []
    for pdb_file, relaxed_pdb_path in pairs:
        if _abort_check is not None and _abort_check():
            raise _OmmWorkerAbortedError("omm-relax batch aborted between pairs")
        results.append(
            omm_relax_single(
                pdb_file,
                relaxed_pdb_path,
                binary_path=resolved_bin,
                persistent=persistent,
                timeout=timeout,
                max_outer=max_outer,
                max_iterations=max_iterations,
                tolerance=tolerance,
                seed=seed,
                _abort_check=_abort_check,
                _abort_token=_abort_token,
                _publish_lock=_publish_lock,
            )
        )
    return results


def dispatch_relax(
    pdb_file: str,
    relaxed_pdb_path: str,
    *,
    use_pyrosetta: bool = True,
    backend: str | None = None,
    relax_backend: str | None = None,
    fallback_fn: Callable[..., object] | None = None,
):
    """Dispatch single-structure relaxation to the resolved relax backend.

    - ``'backend'`` / ``'auto'`` delegate to ``fallback_fn`` (or lazily to
      ``functions.pyrosetta_utils.pr_relax`` with ``relax_backend='backend'``).
    - ``'omm-cuda'`` invokes ``omm_relax_single`` and fails fast if unavailable
      or on error (NEVER silently substituting ``tmol``/``openmm``/``pyrosetta``).
    """
    resolved = resolve_relax_backend(relax_backend)
    if resolved == "omm-cuda":
        return omm_relax_single(pdb_file, relaxed_pdb_path)
    if fallback_fn is not None:
        return fallback_fn(
            pdb_file,
            relaxed_pdb_path,
            use_pyrosetta=use_pyrosetta,
            backend=backend,
        )
    from . import pyrosetta_utils

    return pyrosetta_utils.pr_relax(
        pdb_file,
        relaxed_pdb_path,
        use_pyrosetta=use_pyrosetta,
        backend=backend,
        relax_backend="backend",
    )


def dispatch_relax_batch(
    pdb_pairs: Iterable[tuple[str, str]],
    *,
    use_pyrosetta: bool = True,
    backend: str | None = None,
    relax_backend: str | None = None,
    fallback_batch_fn: Callable[..., object] | None = None,
):
    """Dispatch batched structure relaxation to the resolved relax backend."""
    pairs = list(pdb_pairs)
    if not pairs:
        return None
    resolved = resolve_relax_backend(relax_backend)
    if resolved == "omm-cuda":
        return omm_relax_batch(pairs)
    if fallback_batch_fn is not None:
        return fallback_batch_fn(
            pairs,
            use_pyrosetta=use_pyrosetta,
            backend=backend,
        )
    from . import pyrosetta_utils

    return pyrosetta_utils.pr_relax_batch(
        pairs,
        use_pyrosetta=use_pyrosetta,
        backend=backend,
        relax_backend="backend",
    )
