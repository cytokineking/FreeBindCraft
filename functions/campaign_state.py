# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Crash-safe shared campaign state, locked CSV I/O, and single-owner ranking.

Pure Python standard library only (no JAX, PyTorch, or pandas imports) so the
multi-GPU coordinator and ``--finalize-only`` can manage campaign state and
ranking without touching GPU memory or loading scientific runtimes.
"""
from __future__ import annotations

from collections.abc import Mapping
from contextlib import contextmanager
import csv
from datetime import datetime, timezone
import importlib.util
import io
import json
import math
import os
from pathlib import Path
import re
import shutil
import stat
import sys
import tempfile
import threading
import uuid
import warnings
import zipfile

try:
    import fcntl
except ImportError:  # pragma: no cover - non-POSIX fallback
    fcntl = None


def _load_sibling_contracts():
    contracts_path = Path(__file__).resolve().with_name("contracts.py")
    existing = sys.modules.get("_bindcraft_contracts")
    if existing is not None and getattr(existing, "__file__", None):
        if Path(existing.__file__).resolve() == contracts_path:
            return existing
    spec = importlib.util.spec_from_file_location("_bindcraft_contracts", contracts_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load contracts module at {contracts_path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["_bindcraft_contracts"] = mod
    spec.loader.exec_module(mod)
    return mod


_CONTRACTS = _load_sibling_contracts()

CAMPAIGN_STATE_FILENAME = ".campaign_state.json"
CAMPAIGN_LOCK_FILENAME = ".campaign_state.lock"
CAMPAIGN_OWNER_LOCK_FILENAME = ".campaign_owner.lock"
FINALIZE_LOCK_FILENAME = ".finalize.lock"
MPNN_SEQS_STATE_FILENAME = ".mpnn_sequences.json"
MPNN_SEQS_LOCK_FILENAME = ".mpnn_sequences.lock"
MOL1_DIRNAME: str = _CONTRACTS.MOL1_DIRNAME
MOL1_POOL_SUBDIR: str = "Pool"
MOL1_SCORES_FILENAME: str = _CONTRACTS.MOL1_SCORES_FILENAME
MOL1_SCORE_COLUMNS: tuple[str, ...] = _CONTRACTS.MOL1_SCORE_COLUMNS
_MOL1_SCORE_COLUMN_SET: frozenset[str] = frozenset(MOL1_SCORE_COLUMNS)
is_mol1_rank_by = _CONTRACTS.is_mol1_rank_by
mol1_rank_sort_key = _CONTRACTS.mol1_rank_sort_key
_RANK_BY_ALIASES: dict[str, str] = {
    "i_pTM": "Average_i_pTM",
    "ipSAE": "Average_ipSAE",
    "mol1": "Mol1_Interface_ipTM",
}

ACCEPTED_PDB_RE = re.compile(r"^(.+)_model(\d+)\.pdb$")
RANKED_PDB_RE = re.compile(r"^(\d+)_(.+)_model(\d+)\.pdb$")
_DEBUG_PDB_MARKER = ".debug_"

TRAJECTORY_FOLDERS = (
    "Trajectory", "Trajectory/Relaxed", "Trajectory/LowConfidence", "Trajectory/Clashing",
)
DESIGN_PATH_NAMES = (
    "Accepted", "Accepted/Ranked", "Accepted/Animation", "Accepted/Plots", "Accepted/Pickle",
    "Trajectory", "Trajectory/Relaxed", "Trajectory/Plots", "Trajectory/Clashing",
    "Trajectory/LowConfidence", "Trajectory/Animation", "Trajectory/Pickle",
    "MPNN", "MPNN/Binder", "MPNN/Sequences", "MPNN/Relaxed", "Rejected",
)
EXHAUSTION_STOP_REASONS = frozenset({
    "max_trajectories_reached", "max_attempts_reached", "low_acceptance_rate",
})
VALID_WORKER_STOP_REASONS = frozenset({
    "goal_reached", "pool_ready", "max_trajectories_reached", "max_attempts_reached", "low_acceptance_rate",
})


class CampaignOwnerLockError(RuntimeError):
    """Another BindCraft invocation currently owns this output directory."""


class StaleWorkError(RuntimeError):
    """A worker attempted to mutate state for a superseded invocation or claim."""


class InventoryValidationError(ValueError):
    """Final ranked outputs failed integrity validation."""


CORE_LABELS: tuple[str, ...] = (
    "pLDDT", "pTM", "i_pTM", "pAE", "i_pAE", "ipSAE", "i_pLDDT", "ss_pLDDT",
    "Unrelaxed_Clashes", "Relaxed_Clashes", "Binder_Energy_Score",
    "Surface_Hydrophobicity", "ShapeComplementarity", "PackStat", "dG", "dSASA",
    "dG/dSASA", "Interface_SASA_%", "Interface_Hydrophobicity", "n_InterfaceResidues",
    "n_InterfaceHbonds", "InterfaceHbondsPercentage", "n_InterfaceUnsatHbonds",
    "InterfaceUnsatHbondsPercentage", "Interface_Helix%", "Interface_BetaSheet%",
    "Interface_Loop%", "Binder_Helix%", "Binder_BetaSheet%", "Binder_Loop%",
    "InterfaceAAs", "Hotspot_RMSD", "Target_RMSD", "Binder_pLDDT", "Binder_pTM",
    "Binder_pAE", "Binder_RMSD",
)


def generate_dataframe_labels() -> tuple[list[str], list[str], list[str]]:
    """Return canonical CSV column headers (pure stdlib, no pandas/JAX)."""
    trajectory_labels = [
        "Design", "Protocol", "Length", "Seed", "Helicity", "Target_Hotspot", "Sequence",
        "InterfaceResidues", "pLDDT", "pTM", "i_pTM", "pAE", "i_pAE", "ipSAE", "i_pLDDT",
        "ss_pLDDT", "Unrelaxed_Clashes", "Relaxed_Clashes", "Binder_Energy_Score",
        "Surface_Hydrophobicity", "ShapeComplementarity", "PackStat", "dG", "dSASA",
        "dG/dSASA", "Interface_SASA_%", "Interface_Hydrophobicity", "n_InterfaceResidues",
        "n_InterfaceHbonds", "InterfaceHbondsPercentage", "n_InterfaceUnsatHbonds",
        "InterfaceUnsatHbondsPercentage", "Interface_Helix%", "Interface_BetaSheet%",
        "Interface_Loop%", "Binder_Helix%", "Binder_BetaSheet%", "Binder_Loop%",
        "InterfaceAAs", "Target_RMSD", "TrajectoryTime", "Notes", "TargetSettings",
        "Filters", "AdvancedSettings",
    ]
    core_labels = list(CORE_LABELS)
    design_labels = [
        "Design", "Protocol", "Length", "Seed", "Helicity", "Target_Hotspot",
        "Sequence", "InterfaceResidues", "MPNN_score", "MPNN_seq_recovery",
    ]
    for label in core_labels:
        design_labels += ["Average_" + label] + [f"{i}_{label}" for i in range(1, 6)]
    design_labels += ["DesignTime", "Notes", "TargetSettings", "Filters", "AdvancedSettings"]
    return trajectory_labels, design_labels, ["Rank"] + design_labels


def generate_directories(design_path: str | os.PathLike) -> dict[str, str]:
    """Create standard BindCraft output directories and return their path map."""
    design_paths: dict[str, str] = {}
    for name in DESIGN_PATH_NAMES:
        path = os.path.join(str(design_path), name)
        os.makedirs(path, exist_ok=True)
        design_paths[name] = path
    return design_paths


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def validate_target_designs(value) -> int:
    """Validate that ``number_of_final_designs`` is a positive integer."""
    if isinstance(value, bool):
        raise ValueError(f"number_of_final_designs must be a positive integer, got {value!r}")
    if isinstance(value, int):
        parsed = value
    elif isinstance(value, str) and value.strip().isdigit():
        parsed = int(value.strip())
    else:
        raise ValueError(f"number_of_final_designs must be a positive integer, got {value!r}")
    if parsed < 1:
        raise ValueError(f"number_of_final_designs must be a positive integer, got {value!r}")
    return parsed


def normalize_max_trajectories(value) -> int | None:
    """Return a positive integer trajectory cap, or None when explicitly disabled."""
    if value is None or value is False or value == "":
        return None
    if value is True:
        raise ValueError("max_trajectories must be false/null or a positive integer, got True")
    if isinstance(value, int):
        parsed = value
    elif isinstance(value, str):
        raw = value.strip()
        if not raw or raw.lower() in {"false", "none", "null"}:
            return None
        raw = raw[1:] if raw.startswith("+") else raw
        if not raw.isdigit():
            raise ValueError(f"max_trajectories must be false/null or a positive integer, got {value!r}")
        parsed = int(raw)
    else:
        raise ValueError(f"max_trajectories must be false/null or a positive integer, got {value!r}")
    if parsed < 1:
        raise ValueError(f"max_trajectories must be false/null or a positive integer, got {value!r}")
    return parsed


def _require_fcntl():
    if fcntl is None:
        raise RuntimeError("POSIX fcntl file locking is required for multi-worker safety")
    return fcntl


def _resolve_write_target(path: str | os.PathLike) -> Path:
    """Follow an existing symlink before deriving sibling lock/temp paths for atomic replace."""
    p = Path(path)
    return Path(os.path.realpath(p)) if p.is_symlink() else p


def _csv_lock_path(csv_path: str | os.PathLike) -> Path:
    target = _resolve_write_target(csv_path)
    return target.parent / f".{target.name}.lock"


@contextmanager
def locked_file(lock_path: str | os.PathLike):
    """Acquire an exclusive POSIX advisory lock on ``lock_path``."""
    fl = _require_fcntl()
    path = Path(lock_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    stream = path.open("a+", encoding="utf-8")
    try:
        fl.flock(stream.fileno(), fl.LOCK_EX)
        yield stream
    finally:
        try:
            fl.flock(stream.fileno(), fl.LOCK_UN)
        finally:
            stream.close()


_UMASK_LOCK = threading.Lock()


def _default_file_mode() -> int:
    """Return process umask-adjusted mode for newly created regular files (e.g. 0o644)."""
    with _UMASK_LOCK:
        cur = os.umask(0o077)
        os.umask(cur)
    return 0o666 & ~cur


def _default_dir_mode() -> int:
    """Return process umask-adjusted mode for newly created directories (e.g. 0o755)."""
    with _UMASK_LOCK:
        cur = os.umask(0o077)
        os.umask(cur)
    return 0o777 & ~cur


@contextmanager
def _atomic_write_file(path: str | os.PathLike, *, mode: str = "w", newline: str | None = None):
    """Write to a sibling temp file, fsync, and atomically replace ``path``."""
    target = _resolve_write_target(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    existing_mode: int | None = None
    try:
        if target.exists():
            existing_mode = stat.S_IMODE(target.stat().st_mode)
    except OSError:
        existing_mode = None
    tmp_name = None
    kwargs = {"dir": target.parent, "prefix": f".{target.name}.", "suffix": ".tmp", "delete": False}
    if "b" not in mode:
        kwargs["encoding"] = "utf-8"
        if newline is not None:
            kwargs["newline"] = newline
    try:
        with tempfile.NamedTemporaryFile(mode=mode, **kwargs) as stream:
            tmp_name = stream.name
            yield stream
            stream.flush()
            os.fsync(stream.fileno())
        os.chmod(tmp_name, existing_mode if existing_mode is not None else _default_file_mode())
        os.replace(tmp_name, target)
        tmp_name = None
    finally:
        if tmp_name is not None and os.path.exists(tmp_name):
            try:
                os.unlink(tmp_name)
            except OSError:
                pass


def atomic_write_text(path: str | os.PathLike, content: str) -> None:
    with _atomic_write_file(path, mode="w") as stream:
        stream.write(content)


def atomic_write_json(path: str | os.PathLike, payload: dict) -> None:
    atomic_write_text(path, json.dumps(payload, indent=2, sort_keys=True) + "\n")


def atomic_copy_file(src: str | os.PathLike, dst: str | os.PathLike) -> str:
    """Copy ``src`` to ``dst`` atomically via a synced sibling temp file."""
    src_path = Path(src)
    dst_path = Path(dst)
    if dst_path.is_dir():
        dst_path = dst_path / src_path.name
    with _atomic_write_file(dst_path, mode="wb") as out_stream:
        with src_path.open("rb") as in_stream:
            shutil.copyfileobj(in_stream, out_stream)
    return str(dst_path)


class CampaignOwnerLock:
    """Exclusive non-blocking lock held for the lifetime of one campaign owner.

    The coordinator passes ``fileno()`` to managed workers via ``pass_fds`` so
    that even a ``SIGKILL`` on the coordinator keeps ``LOCK_EX`` held until all
    surviving worker writers exit.
    """

    def __init__(self, design_path: str | os.PathLike, *, invocation_id: str | None = None):
        self.design_path = Path(design_path)
        self.lock_path = self.design_path / CAMPAIGN_OWNER_LOCK_FILENAME
        self.invocation_id = invocation_id or uuid.uuid4().hex
        self._stream = None

    def fileno(self) -> int | None:
        return self._stream.fileno() if self._stream is not None else None

    def acquire(self) -> str:
        if self._stream is not None:
            return self.invocation_id
        fl = _require_fcntl()
        self.lock_path.parent.mkdir(parents=True, exist_ok=True)
        stream = self.lock_path.open("a+", encoding="utf-8")
        try:
            try:
                fl.flock(stream.fileno(), fl.LOCK_EX | fl.LOCK_NB)
            except BlockingIOError:
                stream.seek(0)
                holder = stream.read().strip()
                stream.close()
                suffix = f" (held by {holder})" if holder else ""
                raise CampaignOwnerLockError(
                    f"Another BindCraft invocation already owns {self.design_path}{suffix}"
                ) from None
            stream.seek(0)
            stream.truncate()
            stream.write(f"pid={os.getpid()} invocation_id={self.invocation_id}\n")
            stream.flush()
            self._stream = stream
            return self.invocation_id
        except BaseException:
            try:
                stream.close()
            except OSError:
                pass
            raise

    def release(self) -> None:
        stream = self._stream
        self._stream = None
        if stream is None:
            return
        try:
            _require_fcntl().flock(stream.fileno(), fcntl.LOCK_UN)
        finally:
            try:
                stream.close()
            except OSError:
                pass

    def __enter__(self) -> str:
        return self.acquire()

    def __exit__(self, _exc_type, _exc, _tb) -> None:
        self.release()


def _is_valid_regular_file(path: str | os.PathLike) -> bool:
    p = Path(path)
    try:
        return p.is_file() and p.stat().st_size > 0
    except OSError:
        return False


def is_valid_accepted_pdb_path(path: str | os.PathLike) -> bool:
    """Return True iff ``path`` is a nonempty PDB accepted by inventory rules."""
    p = Path(path)
    name = p.name
    if (not name.endswith(".pdb") or name.startswith(".")
            or _DEBUG_PDB_MARKER in name or ".tmp" in name or ".beta_check" in name):
        return False
    if not ACCEPTED_PDB_RE.fullmatch(name):
        return False
    return _is_valid_regular_file(p)


def _list_pdb_names(directory: str | os.PathLike, *, require_nonempty: bool = False) -> list[str]:
    path = Path(directory)
    if not path.is_dir():
        return []
    names: list[str] = []
    for name in sorted(os.listdir(path)):
        if (not name.endswith(".pdb") or name.startswith(".")
                or _DEBUG_PDB_MARKER in name or ".tmp" in name or ".beta_check" in name):
            continue
        entry = path / name
        if not entry.is_file():
            continue
        if require_nonempty:
            try:
                if entry.stat().st_size <= 0:
                    continue
            except OSError:
                continue
        names.append(name)
    return names


def valid_accepted_pdb_map(design_paths: dict[str, str]) -> dict[str, str]:
    """Return deterministic ``{design_stem: filename}`` for valid nonempty Accepted PDBs."""
    mapping: dict[str, str] = {}
    for name in _list_pdb_names(design_paths["Accepted"], require_nonempty=True):
        match = ACCEPTED_PDB_RE.fullmatch(name)
        if match:
            mapping.setdefault(match.group(1), name)
    return mapping


def _read_csv_column_locked(
    csv_path: str | os.PathLike,
    column: str,
    *,
    strict: bool = False,
) -> set[str]:
    path = Path(csv_path)
    if not _is_valid_regular_file(path):
        if strict and path.exists():
            raise OSError(f"Expected regular CSV file at {path}")
        return set()
    values: set[str] = set()
    with locked_file(_csv_lock_path(path)):
        try:
            with path.open("r", encoding="utf-8-sig", newline="") as stream:
                for row in csv.DictReader(stream):
                    val = (row.get(column) or row.get(f"\ufeff{column}") or "").strip()
                    if val:
                        values.add(val)
        except OSError:
            if strict:
                raise
            return set()
    return values


def accepted_pdb_names(design_paths: dict[str, str]) -> set[str]:
    return set(valid_accepted_pdb_map(design_paths).values())


def matched_accepted_designs(
    design_paths: dict[str, str],
    mpnn_csv: str | os.PathLike | None = None,
    *,
    strict: bool = False,
) -> set[str]:
    """Return unique design stems present in BOTH Accepted/ and ``mpnn_design_stats.csv``."""
    binder_map = valid_accepted_pdb_map(design_paths)
    if not binder_map:
        return set()
    csv_path = mpnn_csv or (Path(design_paths["Accepted"]).parent / "mpnn_design_stats.csv")
    return set(binder_map).intersection(_read_csv_column_locked(csv_path, "Design", strict=strict))


def ranked_pdb_names(design_paths: dict[str, str]) -> set[str]:
    return set(_list_pdb_names(design_paths["Accepted/Ranked"], require_nonempty=True))


def unique_trajectory_pdb_names(design_paths: dict[str, str]) -> set[str]:
    names: set[str] = set()
    for key in TRAJECTORY_FOLDERS:
        folder = design_paths.get(key)
        if folder:
            names.update(_list_pdb_names(folder, require_nonempty=True))
    return names


def unique_trajectory_design_names(design_paths: dict[str, str]) -> set[str]:
    return {name[:-4] for name in unique_trajectory_pdb_names(design_paths)}


def count_unique_trajectories(design_paths: dict[str, str]) -> int:
    return len(unique_trajectory_pdb_names(design_paths))


def _scan_csv_record_boundaries(data: bytes) -> tuple[list[tuple[int, int]], bool]:
    """Scan logical CSV record ``(start_byte, end_byte)`` spans without splitting on quoted newlines.

    ASCII ``"`` (0x22), ``,`` (0x2C), ``\\n`` (0x0A), and ``\\r`` (0x0D) never occur inside
    multi-byte UTF-8 sequences, so scanning raw bytes yields exact UTF-8 byte offsets.
    """
    records: list[tuple[int, int]] = []
    in_quotes = False
    at_field_start = True
    rec_start = 0
    n = len(data)
    i = 0
    while i < n:
        b = data[i]
        if in_quotes:
            if b == 0x22:  # '"'
                if i + 1 < n and data[i + 1] == 0x22:
                    i += 2
                    continue
                in_quotes = False
        else:
            if b == 0x22 and at_field_start:
                in_quotes = True
                at_field_start = False
            elif b == 0x2C:  # ','
                at_field_start = True
            elif b == 0x0A:  # '\n'
                records.append((rec_start, i + 1))
                rec_start = i + 1
                at_field_start = True
            elif b != 0x0D:  # '\r'
                at_field_start = False
        i += 1
    if rec_start < n:
        records.append((rec_start, n))
    return records, in_quotes


def _repair_torn_csv_tail_unlocked(target: Path) -> bool:
    """Repair a CSV file lacking a trailing newline without dropping valid complete rows.

    Uses quote-aware logical CSV record scanning so quoted newlines inside a valid final
    row are never split or truncated. If the final logical record parses cleanly (balanced
    quotes, valid UTF-8, and field count >= header width), append ``\\n`` in place and
    return ``False``. If the final logical record is genuinely torn (unclosed quote,
    invalid UTF-8, or fewer fields than the header), truncate at the exact start offset
    of that torn logical record and emit a ``RuntimeWarning``.
    """
    if not target.is_file() or target.stat().st_size == 0:
        return False
    with target.open("rb+") as stream:
        stream.seek(-1, os.SEEK_END)
        if stream.read(1) == b"\n":
            return False
        data = target.read_bytes()
        records, in_quotes_at_eof = _scan_csv_record_boundaries(data)
        if not records:
            return False

        if len(records) == 1:
            # Single header line without trailing newline: terminate it cleanly if valid.
            if not in_quotes_at_eof:
                try:
                    data.decode("utf-8")
                except UnicodeDecodeError:
                    return False
                stream.seek(0, os.SEEK_END)
                stream.write(b"\n")
                stream.flush()
                os.fsync(stream.fileno())
            return False

        header_start, header_end = records[0]
        tail_start, tail_end = records[-1]

        tail_is_complete = False
        if not in_quotes_at_eof:
            try:
                header_text = data[header_start:header_end].decode("utf-8")
                tail_text = data[tail_start:tail_end].decode("utf-8")
                header_rows = list(csv.reader(io.StringIO(header_text, newline="")))
                header_cols = header_rows[0] if header_rows else []
                if header_cols and tail_text.strip("\r") != "":
                    parsed_tail = list(csv.reader(io.StringIO(tail_text, newline="")))
                    if len(parsed_tail) == 1 and len(parsed_tail[0]) >= len(header_cols):
                        tail_is_complete = True
            except (UnicodeDecodeError, csv.Error):
                tail_is_complete = False

        if tail_is_complete:
            stream.seek(0, os.SEEK_END)
            stream.write(b"\n")
            stream.flush()
            os.fsync(stream.fileno())
            return False

        stream.seek(0)
        stream.truncate(tail_start)
        stream.flush()
        os.fsync(stream.fileno())
        warnings.warn(
            f"Trimmed unterminated trailing partial row in {target.name} before append.",
            RuntimeWarning,
        )
        return True


def locked_read_csv_header(csv_path: str | os.PathLike) -> list[str]:
    target = Path(csv_path)
    if not target.exists():
        return []
    with locked_file(_csv_lock_path(target)):
        if not target.exists() or target.stat().st_size == 0:
            return []
        try:
            with target.open("r", encoding="utf-8", newline="") as stream:
                return next(csv.reader(stream), [])
        except OSError:
            return []


def locked_ensure_csv(csv_path: str | os.PathLike, columns: list[str]) -> bool:
    """Create ``csv_path`` with ``columns`` header under lock if missing or empty."""
    target = Path(csv_path)
    with locked_file(_csv_lock_path(target)):
        if target.exists() and target.stat().st_size > 0:
            _repair_torn_csv_tail_unlocked(target)
            return False
        with _atomic_write_file(target, newline="") as stream:
            csv.writer(stream).writerow(columns)
        return True


def locked_migrate_csv_columns(
    csv_path: str | os.PathLike,
    required_columns: list[str],
    *,
    fill_value: str = "",
) -> bool:
    """Locked atomic CSV schema migration aligning column order, missing columns, and row widths.

    If any existing row is wider than the file's legacy header, writes a timestamped
    backup (``<file>.pre_migration.<ts>.bak``) before rewriting and emits a warning so
    durable data is never silently lost. Wider rows whose length matches ``required_columns``
    when the legacy header is a subset of ``required_columns`` are mapped positionally
    against ``required_columns``; any other overflow fields are preserved in explicit
    ``_extra_col_*`` columns rather than dropped or shifted onto wrong metrics.
    """
    target = Path(csv_path)
    with locked_file(_csv_lock_path(target)):
        if not target.exists() or target.stat().st_size == 0:
            return False
        _repair_torn_csv_tail_unlocked(target)
        with target.open("rb") as raw_stream:
            raw_has_bom = raw_stream.read(3) == b"\xef\xbb\xbf"
        with target.open("r", encoding="utf-8-sig", newline="") as stream:
            raw_reader = csv.reader(stream)
            raw_existing = next(raw_reader, [])
            if not raw_existing:
                return False
            existing = [col.lstrip("\ufeff") for col in raw_existing]
            had_bom_col = raw_has_bom or (existing != raw_existing)
            raw_rows = list(raw_reader)

        dedup_extra: list[str] = []
        seen_cols = set(required_columns)
        for col in existing:
            if col not in seen_cols:
                dedup_extra.append(col)
                seen_cols.add(col)
        new_cols = list(required_columns) + dedup_extra

        wider_rows = [r for r in raw_rows if len(r) > len(existing)]
        row_width_mismatch = any(len(raw_row) != len(existing) for raw_row in raw_rows)
        if existing == new_cols and not row_width_mismatch and not had_bom_col:
            return False

        old_is_strict_subset = (
            len(existing) < len(required_columns)
            and set(existing).issubset(set(required_columns))
        )

        extra_overflow_cols: list[str] = []
        if wider_rows:
            ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
            backup_path = target.parent / f"{target.name}.pre_migration.{ts}.bak"
            if backup_path.exists():
                backup_path = target.parent / f"{target.name}.pre_migration.{ts}.{uuid.uuid4().hex[:6]}.bak"
            atomic_copy_file(target, backup_path)
            warnings.warn(
                f"Detected {len(wider_rows)} row(s) wider than legacy header ({len(existing)} cols) "
                f"in {target.name} during migration; saved pre-migration backup to {backup_path.name}.",
                RuntimeWarning,
            )
            max_unmatched_overflow = 0
            for r in wider_rows:
                if not (old_is_strict_subset and len(r) == len(required_columns)):
                    max_unmatched_overflow = max(max_unmatched_overflow, len(r) - len(existing))
            for k in range(1, max_unmatched_overflow + 1):
                extra_name = f"_extra_col_{k}"
                while extra_name in new_cols or extra_name in extra_overflow_cols:
                    extra_name = f"_{extra_name}"
                extra_overflow_cols.append(extra_name)
            new_cols.extend(extra_overflow_cols)

        with _atomic_write_file(target, newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=new_cols, extrasaction="ignore")
            writer.writeheader()
            for raw_row in raw_rows:
                row_map: dict[str, str] = {}
                if len(raw_row) > len(existing) and old_is_strict_subset and len(raw_row) == len(required_columns):
                    for idx, col in enumerate(required_columns):
                        row_map[col] = raw_row[idx]
                else:
                    for idx, col in enumerate(existing):
                        val = raw_row[idx] if idx < len(raw_row) else fill_value
                        if col not in row_map or (row_map[col] == "" and val != ""):
                            row_map[col] = val
                    if len(raw_row) > len(existing):
                        for extra_idx, extra_val in enumerate(raw_row[len(existing):]):
                            if extra_idx < len(extra_overflow_cols):
                                row_map[extra_overflow_cols[extra_idx]] = extra_val
                writer.writerow({c: row_map.get(c, fill_value) for c in new_cols})
        return True


def locked_append_csv_row(
    csv_path: str | os.PathLike,
    row_values: list | dict[str, object],
    columns: list[str] | None = None,
    *,
    fill_value: str = "",
) -> None:
    """Append one row to ``csv_path`` under an exclusive sidecar lock.

    When ``columns`` is supplied (or ``row_values`` is a dict), values are aligned
    to the target CSV's actual header by column name. If the file does not yet exist
    or is empty and ``columns`` is supplied (for either list or dict rows), writes
    both the header and the row atomically.
    """
    target = Path(csv_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    with locked_file(_csv_lock_path(target)):
        _repair_torn_csv_tail_unlocked(target)
        header: list[str] = []
        if target.exists() and target.stat().st_size > 0:
            with target.open("r", encoding="utf-8-sig", newline="") as stream:
                header = [c.lstrip("\ufeff") for c in next(csv.reader(stream), [])]

        if isinstance(row_values, dict) or columns is not None:
            row_map = row_values if isinstance(row_values, dict) else dict(zip(columns, row_values))
            target_cols = header or list(columns if columns is not None else row_map.keys())
            formatted = [
                fill_value if row_map.get(col) is None else row_map.get(col, fill_value)
                for col in target_cols
            ]
            if not header:
                with _atomic_write_file(target, newline="") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(target_cols)
                    writer.writerow(formatted)
                return
        else:
            formatted = [fill_value if v is None else v for v in row_values]
            if header and len(formatted) < len(header):
                formatted.extend([fill_value] * (len(header) - len(formatted)))

        with target.open("a", encoding="utf-8", newline="") as stream:
            csv.writer(stream).writerow(formatted)
            stream.flush()
            os.fsync(stream.fileno())


def _read_provisional_csv_unlocked(
    target: Path,
    columns: list[str] | None,
    key_column: str,
    *,
    strict_provisional: bool = False,
) -> tuple[list[str], list[list[str]]]:
    """Read and validate an existing provisional CSV in memory without mutating ``target``."""
    if not target.exists() or target.stat().st_size == 0:
        return [], []
    raw_bytes = target.read_bytes()
    records, in_quotes_at_eof = _scan_csv_record_boundaries(raw_bytes)
    if in_quotes_at_eof or not records:
        raise InventoryValidationError(f"Unreadable or truncated provisional {target.name}")
    try:
        text = raw_bytes.decode("utf-8-sig")
        parsed = list(csv.reader(io.StringIO(text, newline="")))
    except (UnicodeDecodeError, csv.Error) as exc:
        raise InventoryValidationError(f"Unreadable provisional {target.name}: {exc}") from exc
    if not parsed or not parsed[0]:
        raise InventoryValidationError(f"Empty header in provisional {target.name}")
    existing_header = [c.lstrip("\ufeff") for c in parsed[0]]
    existing_rows = list(parsed[1:])
    if columns and key_column in columns and key_column not in existing_header:
        if existing_rows:
            raise InventoryValidationError(
                f"Provisional {target.name} missing required column {key_column!r}"
            )
        # Empty/truncated stub header with no data rows: reset cleanly to canonical schema.
        return [], []
    if strict_provisional and existing_rows:
        expected_width = len(existing_header)
        rank_idx = existing_header.index("Rank") if "Rank" in existing_header else None
        key_idx = existing_header.index(key_column) if key_column in existing_header else None
        seen_keys: set[str] = set()
        for row in existing_rows:
            if len(row) != expected_width:
                raise InventoryValidationError(
                    f"Truncated or malformed row width in provisional {target.name} "
                    f"({len(row)} != {expected_width})"
                )
            if rank_idx is not None and row[rank_idx].strip() != "":
                raise InventoryValidationError(
                    f"Non-blank Rank value {row[rank_idx]!r} in provisional {target.name}"
                )
            if key_idx is not None:
                dkey = row[key_idx].strip()
                if not dkey or dkey in seen_keys:
                    raise InventoryValidationError(
                        f"Blank or duplicate {key_column!r} ({dkey!r}) in provisional {target.name}"
                    )
                seen_keys.add(dkey)
    return existing_header, existing_rows


def _expand_with_mol1_columns(columns: list[str]) -> list[str]:
    """Return a copy of ``columns`` with any missing ``MOL1_SCORE_COLUMNS`` appended in order."""
    out = list(columns)
    seen = set(out)
    for col in MOL1_SCORE_COLUMNS:
        if col not in seen:
            out.append(col)
            seen.add(col)
    return out


def _merge_mol1_row(
    row: Mapping[str, str],
    mol1_by_design: Mapping[str, Mapping[str, str]],
    design_name: str,
) -> dict[str, str]:
    """Return a copy of ``row`` enriched with ``MOL1_SCORE_COLUMNS`` when sequence provenance matches."""
    merged = dict(row)
    mol1_vals = mol1_by_design.get(design_name)
    if mol1_vals is not None:
        row_seq = (merged.get("Sequence") or "").strip().upper()
        mol1_seq = (mol1_vals.get("Sequence") or "").strip().upper()
        if row_seq and mol1_seq and row_seq != mol1_seq:
            mol1_vals = None
    for col in MOL1_SCORE_COLUMNS:
        merged[col] = mol1_vals.get(col, "") if mol1_vals is not None else merged.get(col, "")
    return merged


def locked_append_provisional_final_row(
    final_csv: str | os.PathLike,
    row_values: list | dict[str, object],
    columns: list[str] | None = None,
    *,
    key_column: str = "Design",
    fill_value: str = "",
    expected_min_rows: int | None = None,
) -> bool:
    """Atomically append one deduplicated provisional row to ``final_design_stats.csv``.

    Holds ``.final_design_stats.csv.lock`` across a read-only snapshot, strict provisional
    validation, deduplication, and atomic temp-file replacement so concurrent workers
    serialize cleanly and unlocked live readers never observe in-place mutations or
    partially written rows. Raises ``InventoryValidationError`` on corrupt/truncated/drifted
    provisional files so callers can trigger an authoritative rebuild from ``Accepted/`` +
    ``mpnn_design_stats.csv`` without ever erasing prior rows. Returns ``True`` if a new
    row was written, or ``False`` if ``key_column`` already exists in the file.
    """
    target = Path(final_csv)
    target.parent.mkdir(parents=True, exist_ok=True)
    with locked_file(_csv_lock_path(target)):
        existing_header, existing_rows = _read_provisional_csv_unlocked(
            target, columns, key_column, strict_provisional=True
        )

        if isinstance(row_values, Mapping) or columns is not None:
            row_map = dict(row_values) if isinstance(row_values, Mapping) else dict(zip(columns, row_values))
            target_cols = list(existing_header) if existing_header else list(columns if columns is not None else row_map.keys())
            formatted = [
                fill_value if row_map.get(col) is None else str(row_map.get(col, fill_value))
                for col in target_cols
            ]
        else:
            if not existing_header:
                raise ValueError("columns required when creating provisional final CSV from positional values")
            target_cols = list(existing_header)
            formatted = [fill_value if v is None else str(v) for v in row_values]
            if len(formatted) < len(target_cols):
                formatted.extend([fill_value] * (len(target_cols) - len(formatted)))

        already_present = False
        if target_cols and key_column in target_cols:
            key_idx = target_cols.index(key_column)
            new_key = formatted[key_idx].strip() if key_idx < len(formatted) else ""
            if new_key:
                already_present = any(
                    key_idx < len(row) and row[key_idx].strip() == new_key
                    for row in existing_rows
                )

        resulting_count = len(existing_rows) + (0 if already_present else 1)
        if expected_min_rows is not None and resulting_count < expected_min_rows:
            raise InventoryValidationError(
                f"Provisional {target.name} has {resulting_count} row(s), fewer than "
                f"{expected_min_rows} accepted PDB(s)"
            )
        if already_present:
            return False

        with _atomic_write_file(target, newline="") as stream:
            writer = csv.writer(stream)
            if target_cols:
                writer.writerow(target_cols)
            writer.writerows(existing_rows)
            writer.writerow(formatted)
        return True


def _load_authoritative_mpnn_rows(
    mpnn_path: Path,
    *,
    require_when_accepted: bool,
) -> list[dict[str, str]]:
    """Read authoritative ``mpnn_design_stats.csv`` under lock; fail cleanly if invalid when needed."""
    try:
        is_valid = mpnn_path.is_file() and mpnn_path.stat().st_size > 0
    except OSError as exc:
        if require_when_accepted:
            raise InventoryValidationError(f"Unable to access authoritative table {mpnn_path.name}: {exc}") from exc
        return []
    if not is_valid:
        if require_when_accepted:
            raise InventoryValidationError(f"Missing or empty authoritative table: {mpnn_path.name}")
        return []
    with locked_file(_csv_lock_path(mpnn_path)):
        try:
            with mpnn_path.open("r", encoding="utf-8-sig", newline="") as stream:
                return list(csv.DictReader(stream))
        except (OSError, UnicodeDecodeError, csv.Error) as exc:
            raise InventoryValidationError(f"Failed to read authoritative table {mpnn_path.name}: {exc}") from exc


def locked_reconcile_provisional_final_csv(
    design_paths: dict[str, str],
    mpnn_csv: str | os.PathLike,
    final_labels: list[str],
    final_csv: str | os.PathLike,
    design_labels: list[str],
    *,
    rank_by: str | None = None,
    preserve_existing_valid: bool = False,
) -> int:
    """Atomically rebuild provisional ``final_design_stats.csv`` with blank ranks.

    Reconstitutes every accepted design matching valid PDBs in ``Accepted/`` and rows
    in ``mpnn_design_stats.csv``. Used both by the campaign owner before launching
    workers on resume and as a live self-heal fallback if a worker encounters a corrupt
    or drifted provisional file. When ``preserve_existing_valid`` is True and a sibling
    worker has already healed ``final_csv`` concurrently, any newer valid rows already
    in ``final_csv`` are merged rather than overwritten by an older snapshot (transient
    read ``OSError`` propagates so healthy published rows are never overwritten).
    """
    accepted_dir = Path(design_paths["Accepted"])
    design_root = accepted_dir.parent
    mpnn_path = Path(mpnn_csv)
    final_path = Path(final_csv)
    final_path.parent.mkdir(parents=True, exist_ok=True)

    binder_by_design = valid_accepted_pdb_map(design_paths)
    rows: list[dict[str, str]] = (
        _load_authoritative_mpnn_rows(mpnn_path, require_when_accepted=True)
        if binder_by_design
        else []
    )

    mol1_by_design = load_mol1_scores_by_design(design_root)
    effective_rank_by = _normalize_rank_by(rank_by)
    mol1_ranking = is_mol1_rank_by(effective_rank_by)
    include_mol1 = (
        bool(mol1_by_design)
        or mol1_ranking
        or any(col in _MOL1_SCORE_COLUMN_SET for col in final_labels)
    )
    reconcile_labels = _expand_with_mol1_columns(list(final_labels)) if include_mol1 else list(final_labels)

    # Preserve appearance order for unique designs; if duplicate Design rows exist,
    # select the highest-scoring row matching finalize_ranked_outputs() semantics.
    best_by_design: dict[str, tuple[tuple, dict[str, str]]] = {}
    ordered_designs: list[str] = []
    for row in rows:
        design_name = (row.get("Design") or row.get("\ufeffDesign") or "").strip()
        if not design_name:
            continue
        binder = binder_by_design.get(design_name)
        if binder is None:
            continue
        src_pdb = accepted_dir / binder
        if not is_valid_accepted_pdb_path(src_pdb):
            continue
        merged_row = _merge_mol1_row(row, mol1_by_design, design_name) if include_mol1 else row
        if mol1_ranking:
            score_key: tuple = mol1_rank_sort_key(merged_row)
        elif effective_rank_by:
            score_key = _sort_metric_key(merged_row.get(effective_rank_by))
        else:
            score_key = (0, 0.0)
        if design_name not in best_by_design:
            ordered_designs.append(design_name)
            best_by_design[design_name] = (score_key, merged_row)
        elif effective_rank_by and score_key < best_by_design[design_name][0]:
            best_by_design[design_name] = (score_key, merged_row)

    provisional_rows: list[list[str]] = []
    for design_name in ordered_designs:
        row = best_by_design[design_name][1]
        provisional_rows.append([
            "" if label == "Rank" else (
                design_name if label == "Design" else row.get(label, "")
            )
            for label in reconcile_labels
        ])

    with locked_file(_csv_lock_path(final_path)):
        out_header = list(reconcile_labels)
        out_rows = list(provisional_rows)
        if preserve_existing_valid and final_path.exists() and final_path.stat().st_size > 0:
            try:
                cur_header, cur_rows = _read_provisional_csv_unlocked(
                    final_path, reconcile_labels, "Design", strict_provisional=True
                )
            except InventoryValidationError:
                # Only replace on genuine provisional corruption; let transient OSError propagate
                # so an older healer snapshot can never overwrite rows published by sibling workers.
                cur_header, cur_rows = [], []
            if cur_header and "Design" in cur_header:
                # Sibling healer already produced a valid CSV; merge missing designs without
                # dropping rows written concurrently after our mpnn_csv snapshot.
                out_header = (
                    _expand_with_mol1_columns(cur_header)
                    if include_mol1
                    else list(cur_header)
                )
                pad_count = len(out_header) - len(cur_header)
                cur_design_idx = out_header.index("Design")
                mol1_col_indices = (
                    {col: out_header.index(col) for col in MOL1_SCORE_COLUMNS if col in out_header}
                    if include_mol1
                    else {}
                )
                existing_keys: set[str] = set()
                merged_rows: list[list[str]] = []
                for r in cur_rows:
                    row_out = list(r) + ([""] * pad_count if pad_count > 0 else [])
                    dkey = row_out[cur_design_idx].strip() if cur_design_idx < len(row_out) else ""
                    if dkey:
                        existing_keys.add(dkey)
                        if mol1_col_indices and dkey in mol1_by_design:
                            mol1_vals = mol1_by_design[dkey]
                            for col, col_idx in mol1_col_indices.items():
                                if mol1_vals.get(col):
                                    row_out[col_idx] = mol1_vals[col]
                    merged_rows.append(row_out)
                for prov_row in provisional_rows:
                    row_map = dict(zip(reconcile_labels, prov_row))
                    dkey = (row_map.get("Design") or "").strip()
                    if dkey and dkey not in existing_keys:
                        existing_keys.add(dkey)
                        merged_rows.append([row_map.get(col, "") for col in out_header])
                out_rows = merged_rows
        with _atomic_write_file(final_path, newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(out_header)
            writer.writerows(out_rows)
    return len(out_rows)


def locked_append_dict_csv_row(
    csv_path: str | os.PathLike,
    row_dict: dict[str, object],
    *,
    default_columns: list[str] | None = None,
    missing_fill: object = 0,
) -> list[str]:
    """Append a row by column name under lock, migrating headers atomically if needed."""
    target = Path(csv_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    with locked_file(_csv_lock_path(target)):
        _repair_torn_csv_tail_unlocked(target)
        existing: list[str] = []
        if target.exists() and target.stat().st_size > 0:
            with target.open("r", encoding="utf-8", newline="") as stream:
                existing = next(csv.reader(stream), [])

        desired = list(existing or (default_columns or []))
        for key in list(default_columns or []) + list(row_dict.keys()):
            if key not in desired:
                desired.append(key)

        def _row_out(cols: list[str], src: dict) -> dict:
            return {
                c: ("" if (c in src and src[c] is None) else src.get(c, missing_fill))
                for c in cols
            }

        if not existing or desired != existing:
            old_rows: list[dict] = []
            if existing and target.exists() and target.stat().st_size > 0:
                with target.open("r", encoding="utf-8", newline="") as stream:
                    old_rows = list(csv.DictReader(stream))
            with _atomic_write_file(target, newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=desired)
                writer.writeheader()
                for old in old_rows:
                    writer.writerow({
                        c: (old[c] if c in old and old[c] is not None else missing_fill)
                        for c in desired
                    })
                writer.writerow(_row_out(desired, row_dict))
            return desired

        with target.open("a", encoding="utf-8", newline="") as stream:
            csv.DictWriter(stream, fieldnames=existing).writerow(_row_out(existing, row_dict))
            stream.flush()
            os.fsync(stream.fileno())
        return existing


def locked_init_failure_csv(
    failure_csv: str | os.PathLike,
    filter_json: str | os.PathLike,
) -> list[str]:
    """Atomically initialize ``failure_csv`` from ``filter_json`` and return column names."""
    target = Path(failure_csv)
    with locked_file(_csv_lock_path(target)):
        if target.exists() and target.stat().st_size > 0:
            with target.open("r", encoding="utf-8", newline="") as stream:
                return next(csv.reader(stream), [])

        data = json.loads(Path(filter_json).read_text(encoding="utf-8"))
        names = [
            "Trajectory_logits_pLDDT", "Trajectory_softmax_pLDDT", "Trajectory_one-hot_pLDDT",
            "Trajectory_final_pLDDT", "Trajectory_Contacts", "Trajectory_Clashes",
            "Trajectory_WrongHotspot",
        ]
        special_prefixes = ("Average_", "1_", "2_", "3_", "4_", "5_")
        seen: set[str] = set()
        for key in data.keys():
            col = key
            for prefix in special_prefixes:
                if key.startswith(prefix):
                    col = key.split("_", 1)[1]
                    break
            if "InterfaceAAs" in col:
                for aa in "ACDEFGHIKLMNPQRSTVWY":
                    variant = f"InterfaceAAs_{aa}"
                    if variant not in seen:
                        names.append(variant)
                        seen.add(variant)
            elif col not in seen:
                names.append(col)
                seen.add(col)

        with _atomic_write_file(target, newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(names)
            writer.writerow([0] * len(names))
        return names


def locked_update_failure_csv(
    failure_csv: str | os.PathLike,
    increments: dict[str, int] | str,
    *,
    strip_numeric_prefix: bool = True,
) -> dict[str, int]:
    """Atomically read-increment-replace ``failure_csv`` under its exclusive lock."""
    target = Path(failure_csv)

    def _norm(name: str) -> str:
        if not strip_numeric_prefix:
            return name
        if name.startswith("Average_") and len(name) > len("Average_"):
            return name[len("Average_"):]
        parts = name.split("_")
        return "_".join(parts[1:]) if (parts and parts[0].isdigit() and len(parts) > 1) else name

    deltas: dict[str, int] = {}
    if isinstance(increments, dict):
        for k, v in increments.items():
            c = _norm(str(k))
            deltas[c] = deltas.get(c, 0) + int(v)
    else:
        deltas[_norm(str(increments))] = 1

    with locked_file(_csv_lock_path(target)):
        columns: list[str] = []
        counts: dict[str, int] = {}
        if target.exists() and target.stat().st_size > 0:
            with target.open("r", encoding="utf-8", newline="") as stream:
                reader = csv.DictReader(stream)
                columns = list(reader.fieldnames or [])
                first = next(reader, None) or {}
                for col in columns:
                    raw = first.get(col, 0)
                    try:
                        counts[col] = int(float(raw)) if raw not in (None, "") else 0
                    except (TypeError, ValueError):
                        counts[col] = 0

        for col, delta in deltas.items():
            if col not in counts:
                columns.append(col)
                counts[col] = 0
            counts[col] += delta

        with _atomic_write_file(target, newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(columns)
            writer.writerow([counts[col] for col in columns])
        return counts


# --- Per-candidate MPNN sequence reservation (CSV-backed durable history) ---

def _load_active_mpnn_reservations_unlocked(root: Path) -> dict[str, dict]:
    state_file = root / MPNN_SEQS_STATE_FILENAME
    if not state_file.is_file():
        return {}
    try:
        loaded = json.loads(state_file.read_text(encoding="utf-8"))
        in_flight = loaded.get("in_flight") if isinstance(loaded, dict) else None
        return dict(in_flight) if isinstance(in_flight, dict) else {}
    except (OSError, ValueError):
        return {}


def _save_active_mpnn_reservations_unlocked(root: Path, in_flight: dict[str, dict]) -> None:
    atomic_write_json(root / MPNN_SEQS_STATE_FILENAME, {"schema_version": 2, "in_flight": in_flight})


def clear_stale_mpnn_reservations(design_path: str | os.PathLike, invocation_id: str) -> None:
    """Owner-only cleanup retiring abandoned MPNN reservations from earlier invocations."""
    root = Path(design_path)
    with locked_file(root / MPNN_SEQS_LOCK_FILENAME):
        in_flight = _load_active_mpnn_reservations_unlocked(root)
        kept = {
            seq: meta for seq, meta in in_flight.items()
            if isinstance(meta, dict) and meta.get("invocation_id") == invocation_id
        }
        if kept != in_flight:
            _save_active_mpnn_reservations_unlocked(root, kept)


def _durable_evaluated_mpnn_sequences(
    mpnn_csv: str | os.PathLike,
    rejected_csv: str | os.PathLike | None = None,
) -> set[str]:
    seen = _read_csv_column_locked(mpnn_csv, "Sequence")
    if rejected_csv is not None:
        seen.update(_read_csv_column_locked(rejected_csv, "Sequence"))
    return seen


def locked_filter_unseen_mpnn_sequences(
    design_path: str | os.PathLike,
    mpnn_csv: str | os.PathLike,
    candidates: list[dict],
    *,
    rejected_csv: str | os.PathLike | None = None,
) -> list[dict]:
    """Return candidates not yet recorded in MPNN/rejected CSVs or actively reserved."""
    root = Path(design_path)
    with locked_file(root / MPNN_SEQS_LOCK_FILENAME):
        blocked = _durable_evaluated_mpnn_sequences(mpnn_csv, rejected_csv)
        blocked.update(_load_active_mpnn_reservations_unlocked(root).keys())
        seen_local: set[str] = set()
        result: list[dict] = []
        for entry in candidates:
            seq = str(entry.get("seq") or "").strip()
            if not seq or seq in blocked or seq in seen_local:
                continue
            seen_local.add(seq)
            result.append(entry)
        return result


def locked_reserve_mpnn_sequence(
    design_path: str | os.PathLike,
    mpnn_csv: str | os.PathLike,
    sequence: str,
    *,
    invocation_id: str | None = None,
    claim_id: str | None = None,
    rejected_csv: str | os.PathLike | None = None,
) -> bool:
    """Atomically reserve one MPNN sequence immediately before evaluation."""
    seq = str(sequence or "").strip()
    if not seq:
        return False
    root = Path(design_path)
    with locked_file(root / MPNN_SEQS_LOCK_FILENAME):
        in_flight = _load_active_mpnn_reservations_unlocked(root)
        if seq in in_flight or seq in _durable_evaluated_mpnn_sequences(mpnn_csv, rejected_csv):
            return False
        in_flight[seq] = {"invocation_id": invocation_id, "claim_id": claim_id}
        _save_active_mpnn_reservations_unlocked(root, in_flight)
        return True


def locked_release_mpnn_sequence(
    design_path: str | os.PathLike,
    sequence: str,
    *,
    invocation_id: str | None = None,
    claim_id: str | None = None,
) -> None:
    """Release an MPNN reservation ONLY if owned by ``(invocation_id, claim_id)``."""
    seq = str(sequence or "").strip()
    if not seq:
        return
    root = Path(design_path)
    with locked_file(root / MPNN_SEQS_LOCK_FILENAME):
        in_flight = _load_active_mpnn_reservations_unlocked(root)
        meta = in_flight.get(seq)
        if not isinstance(meta, dict):
            return
        if invocation_id is not None and meta.get("invocation_id") != invocation_id:
            return
        if claim_id is not None and meta.get("claim_id") != claim_id:
            return
        in_flight.pop(seq, None)
        _save_active_mpnn_reservations_unlocked(root, in_flight)


# --- Verified archival & single-owner atomic ranking ---

def _normalize_rank_by(rank_by: str | None) -> str | None:
    if rank_by is None:
        return None
    key = str(rank_by).strip()
    return _RANK_BY_ALIASES.get(key, key)


def load_mol1_scores_by_design(
    design_root: str | os.PathLike,
    *,
    strict_errors: bool = False,
    full_rows: bool = False,
) -> dict[str, dict[str, str]]:
    """Read ``<design_root>/Mol1/mol1_scores.csv`` under lock if present as a regular file.

    Preserves ``Sequence`` (and full ledger columns when ``full_rows=True``) so callers can
    verify sequence provenance before joining scores into ``final_design_stats.csv``.
    When ``strict_errors=True``, read/parse failures raise instead of returning ``{}`` so
    write paths never silently wipe prior ledger rows.
    """
    mol1_dir = Path(design_root) / MOL1_DIRNAME
    if not mol1_dir.is_dir():
        return {}
    scores_path = mol1_dir / MOL1_SCORES_FILENAME
    if not _is_valid_regular_file(scores_path):
        return {}
    scores_by_design: dict[str, dict[str, str]] = {}
    with locked_file(_csv_lock_path(scores_path)):
        if not _is_valid_regular_file(scores_path):
            return {}
        try:
            with scores_path.open("r", encoding="utf-8-sig", newline="") as stream:
                reader = csv.DictReader(stream)
                for row in reader:
                    if not isinstance(row, dict):
                        continue
                    design_name = (row.get("Design") or row.get("\ufeffDesign") or "").strip()
                    if not design_name:
                        continue
                    if full_rows:
                        cleaned = {
                            k.lstrip("\ufeff"): ("" if v is None else str(v).strip())
                            for k, v in row.items()
                            if k is not None
                        }
                        cleaned["Design"] = design_name
                        scores_by_design[design_name] = cleaned
                    else:
                        entry = {
                            col: ("" if row.get(col) is None else str(row.get(col)).strip())
                            for col in MOL1_SCORE_COLUMNS
                        }
                        if row.get("Sequence") is not None:
                            entry["Sequence"] = str(row.get("Sequence")).strip()
                        scores_by_design[design_name] = entry
        except (OSError, UnicodeDecodeError, csv.Error):
            if strict_errors:
                raise
            return {}
    return scores_by_design


def _sort_metric_key(raw_value) -> tuple[int, float]:
    if raw_value is None or raw_value == "":
        return (1, 0.0)
    try:
        val = float(raw_value)
    except (TypeError, ValueError):
        return (1, 0.0)
    return (0, -val) if math.isfinite(val) else (1, 0.0)


def _zip_and_empty_folder(folder_path: str | os.PathLike, extension: str) -> None:
    """Stage, sync, and verify a zip archive before deleting archived inputs."""
    folder = Path(folder_path)
    if not folder.is_dir():
        return
    sources = [
        folder / name for name in sorted(os.listdir(folder))
        if name.endswith(extension) and not name.startswith(".")
        and (folder / name).is_file()
    ]
    if not sources:
        return

    zip_filename = _resolve_write_target(folder.parent / (folder.name + ".zip"))
    source_names = {p.name for p in sources}
    fd, tmp_name = tempfile.mkstemp(dir=zip_filename.parent, prefix=f".{zip_filename.name}.", suffix=".tmp")
    os.close(fd)
    tmp_zip = Path(tmp_name)
    try:
        with zipfile.ZipFile(tmp_zip, "w", zipfile.ZIP_DEFLATED) as dst_zf:
            if zip_filename.is_file():
                with zipfile.ZipFile(zip_filename, "r") as prev_zf:
                    for info in prev_zf.infolist():
                        if info.filename not in source_names:
                            dst_zf.writestr(info, prev_zf.read(info.filename))
            for file_path in sources:
                dst_zf.write(file_path, arcname=file_path.name)
        with open(tmp_zip, "rb") as stream:
            os.fsync(stream.fileno())
        with zipfile.ZipFile(tmp_zip, "r") as verify_zf:
            bad = verify_zf.testzip()
            if bad is not None:
                raise OSError(f"Archive verification failed for member {bad}")
            missing = source_names - set(verify_zf.namelist())
            if missing:
                raise OSError(f"Archive missing expected members: {sorted(missing)}")
        os.replace(tmp_zip, zip_filename)
        tmp_zip = None
    finally:
        if tmp_zip is not None and tmp_zip.exists():
            try:
                tmp_zip.unlink()
            except OSError:
                pass
    for file_path in sources:
        try:
            file_path.unlink()
        except FileNotFoundError:
            pass


def validate_ranked_inventory(
    *,
    output_dir: str | os.PathLike,
    final_csv: str | os.PathLike,
    ranked_dir: str | os.PathLike,
    accepted_dir: str | os.PathLike,
    target_designs: int | None = None,
    require_goal: bool = False,
    require_all_tables: bool = False,
) -> int:
    """Validate ranked outputs and required final CSV/PDB invariants."""
    output, accepted, ranked, final_path = Path(output_dir), Path(accepted_dir), Path(ranked_dir), Path(final_csv)

    for directory in (output, accepted, ranked):
        if not directory.is_dir():
            raise InventoryValidationError(f"Invalid result directory: {directory}")
    if not _is_valid_regular_file(final_path):
        raise InventoryValidationError("Missing or empty final_design_stats.csv")

    if require_all_tables:
        for table_name in ("mpnn_design_stats.csv", "trajectory_stats.csv"):
            if not _is_valid_regular_file(output / table_name):
                raise InventoryValidationError(f"Missing or empty scientific table: {table_name}")

    with final_path.open("r", encoding="utf-8", newline="") as source:
        reader = csv.DictReader(source)
        if "Rank" not in (reader.fieldnames or []) or "Design" not in (reader.fieldnames or []):
            raise InventoryValidationError("Final ranking table missing Rank/Design columns")
        rows = list(reader)

    expected: set[tuple[int, str]] = set()
    seen_designs: set[str] = set()
    for row in rows:
        try:
            rank_val = int(row["Rank"])
        except (TypeError, ValueError) as exc:
            raise InventoryValidationError(f"Invalid Rank value: {row.get('Rank')!r}") from exc
        design_val = (row.get("Design") or "").strip()
        if not design_val or design_val in seen_designs:
            raise InventoryValidationError(f"Invalid or duplicate Design in final table: {design_val!r}")
        seen_designs.add(design_val)
        expected.add((rank_val, design_val))

    if {r for r, _ in expected} != set(range(1, len(rows) + 1)):
        raise InventoryValidationError("Final ranking table ranks are not consecutive 1..N")
    if require_goal and (target_designs is None or int(target_designs) < 1 or len(rows) < int(target_designs)):
        raise InventoryValidationError(f"Incomplete final ranking table: {len(rows)} < target {target_designs}")

    ranked_files = list(ranked.glob("*.pdb"))
    if len(ranked_files) != len(rows):
        raise InventoryValidationError(f"Ranked PDB count ({len(ranked_files)}) differs from table ({len(rows)})")
    for path in ranked_files:
        if not _is_valid_regular_file(path):
            raise InventoryValidationError(f"Invalid or empty ranked PDB: {path.name}")
        match = RANKED_PDB_RE.fullmatch(path.name)
        if not match or (int(match.group(1)), match.group(2)) not in expected:
            raise InventoryValidationError(f"Ranked structure differs from final table: {path.name}")
        expected.remove((int(match.group(1)), match.group(2)))
        original = accepted / path.name.partition("_")[2]
        if not _is_valid_regular_file(original):
            raise InventoryValidationError(f"Ranked structure missing accepted source: {path.name}")
    return len(rows)


def finalize_ranked_outputs(
    design_paths: dict[str, str],
    mpnn_csv: str | os.PathLike,
    final_labels: list[str],
    final_csv: str | os.PathLike,
    advanced_settings: dict,
    target_settings: dict,
    design_labels: list[str],
    rank_by: str = "Average_i_pTM",
    *,
    finalize: bool = True,
    archive_fn=None,
    on_before_publish=None,
    check_cancelled=None,
    require_all_tables: bool = False,
) -> dict:
    """Single-owner atomic ranking with staged validation and locked rollback."""
    accepted_dir = Path(design_paths["Accepted"])
    ranked_dir = Path(design_paths["Accepted/Ranked"])
    design_root = accepted_dir.parent
    final_path = Path(final_csv)
    target_count = validate_target_designs(target_settings["number_of_final_designs"])

    with locked_file(design_root / FINALIZE_LOCK_FILENAME):
        binder_by_design = valid_accepted_pdb_map(design_paths)
        mol1_by_design = load_mol1_scores_by_design(design_root)
        effective_rank_by = _normalize_rank_by(rank_by) or "Average_i_pTM"
        mol1_ranking = is_mol1_rank_by(effective_rank_by)
        include_mol1 = bool(mol1_by_design) or mol1_ranking

        out_final_labels = _expand_with_mol1_columns(list(final_labels)) if include_mol1 else list(final_labels)
        out_design_labels = _expand_with_mol1_columns(list(design_labels)) if include_mol1 else list(design_labels)

        rows: list[dict[str, str]] = []
        mpnn_path = Path(mpnn_csv)
        if binder_by_design:
            raw_rows = _load_authoritative_mpnn_rows(mpnn_path, require_when_accepted=True)
            if include_mol1:
                rows = [
                    _merge_mol1_row(
                        raw_row,
                        mol1_by_design,
                        (raw_row.get("Design") or raw_row.get("\ufeffDesign") or "").strip(),
                    )
                    for raw_row in raw_rows
                ]
            else:
                rows = raw_rows
            if mol1_ranking:
                rows.sort(key=mol1_rank_sort_key)
            else:
                rows.sort(key=lambda row: _sort_metric_key(row.get(effective_rank_by)))

        final_rows: list[list] = []
        ranked_copies: list[tuple[Path, str]] = []
        matched_designs: set[str] = set()
        rank = 1
        for row in rows:
            design_name = (row.get("Design") or row.get("\ufeffDesign") or "").strip()
            if not design_name or design_name in matched_designs:
                continue
            binder = binder_by_design.get(design_name)
            if binder is None:
                continue
            src_pdb = accepted_dir / binder
            match = ACCEPTED_PDB_RE.fullmatch(binder)
            if not match or not _is_valid_regular_file(src_pdb):
                continue
            matched_designs.add(design_name)
            ranked_name = f"{rank}_{design_name}_model{match.group(2)}.pdb"
            final_rows.append([rank] + [
                design_name if label == "Design" else row.get(label, "")
                for label in out_design_labels
            ])
            ranked_copies.append((src_pdb, ranked_name))
            rank += 1

        unmatched_accepted = sorted(set(binder_by_design) - matched_designs)
        if unmatched_accepted:
            warnings.warn(
                f"Accepted PDB(s) missing from {mpnn_path.name} and omitted from ranked outputs: "
                f"{', '.join(unmatched_accepted[:5])}"
                + (f" (+{len(unmatched_accepted) - 5} more)" if len(unmatched_accepted) > 5 else ""),
                RuntimeWarning,
                stacklevel=2,
            )

        mol1_ok_count = 0
        if include_mol1 and out_design_labels:
            try:
                st_idx = out_design_labels.index("Mol1_Status") + 1
                mol1_ok_count = sum(1 for r in final_rows if str(r[st_idx]).strip() == "ok")
            except ValueError:
                mol1_ok_count = 0

        goal_reached = len(ranked_copies) >= target_count
        if not goal_reached and not finalize:
            return {
                "goal_reached": False,
                "finalized": False,
                "accepted_designs": len(matched_designs),
                "ranked_designs": len(_list_pdb_names(ranked_dir, require_nonempty=True)),
                "mol1_ok_designs": mol1_ok_count,
            }

        if check_cancelled is not None and check_cancelled():
            raise InterruptedError("Finalization cancelled before staging")

        accepted_dir.mkdir(parents=True, exist_ok=True)
        write_final_path = _resolve_write_target(final_path)
        write_final_path.parent.mkdir(parents=True, exist_ok=True)
        staging_dir = Path(tempfile.mkdtemp(dir=accepted_dir, prefix=".Ranked.staging."))
        tmp_csv: Path | None = None
        backup_ranked: Path | None = None
        backup_csv: Path | None = None
        cand_backup_csv: Path | None = None
        rollback_failed = False

        try:
            for src_pdb, ranked_name in ranked_copies:
                dst_pdb = staging_dir / ranked_name
                shutil.copyfile(src_pdb, dst_pdb)
                with open(dst_pdb, "rb") as stream:
                    os.fsync(stream.fileno())

            with tempfile.NamedTemporaryFile(
                mode="w", encoding="utf-8", newline="", dir=write_final_path.parent,
                prefix=f".{write_final_path.name}.", suffix=".tmp", delete=False,
            ) as stream:
                tmp_csv = Path(stream.name)
                writer = csv.writer(stream)
                writer.writerow(out_final_labels)
                writer.writerows(final_rows)
                stream.flush()
                os.fsync(stream.fileno())

            # Validate staged generation completely BEFORE touching any visible output.
            validate_ranked_inventory(
                output_dir=design_root,
                final_csv=tmp_csv,
                ranked_dir=staging_dir,
                accepted_dir=accepted_dir,
                target_designs=target_count,
                require_goal=goal_reached,
                require_all_tables=bool(require_all_tables and goal_reached),
            )
            if check_cancelled is not None and check_cancelled():
                raise InterruptedError("Finalization cancelled before publication")

            if on_before_publish is not None:
                on_before_publish()

            token = uuid.uuid4().hex[:10]
            # Hold final_csv lock across BOTH publication and any rollback.
            with locked_file(_csv_lock_path(write_final_path)):
                try:
                    existing_csv_mode: int | None = None
                    if write_final_path.exists():
                        existing_csv_mode = stat.S_IMODE(write_final_path.stat().st_mode)
                        cand_backup_csv = write_final_path.parent / f".{write_final_path.name}.prev.{token}"
                        shutil.copyfile(write_final_path, cand_backup_csv)
                        os.chmod(cand_backup_csv, existing_csv_mode)
                        with open(cand_backup_csv, "rb") as stream:
                            os.fsync(stream.fileno())
                        # Only promote to rollback backup after copy + chmod + fsync completes.
                        backup_csv = cand_backup_csv
                        cand_backup_csv = None
                    os.chmod(tmp_csv, existing_csv_mode if existing_csv_mode is not None else _default_file_mode())

                    if ranked_dir.is_symlink():
                        if not ranked_dir.is_dir():
                            raise InventoryValidationError(f"Broken Ranked symlink: {ranked_dir}")
                        ranked_target = Path(os.path.realpath(ranked_dir))
                        staged_names = {p.name for p in staging_dir.glob("*.pdb")}
                        for existing_pdb in ranked_target.glob("*.pdb"):
                            if RANKED_PDB_RE.fullmatch(existing_pdb.name) and existing_pdb.name not in staged_names:
                                existing_pdb.unlink(missing_ok=True)
                        for staged_pdb in staging_dir.glob("*.pdb"):
                            atomic_copy_file(staged_pdb, ranked_target / staged_pdb.name)
                        shutil.rmtree(staging_dir, ignore_errors=True)
                    else:
                        existing_ranked_mode: int | None = None
                        if ranked_dir.exists():
                            existing_ranked_mode = stat.S_IMODE(ranked_dir.stat().st_mode)
                            backup_ranked = accepted_dir / f".Ranked.prev.{token}"
                            os.rename(ranked_dir, backup_ranked)
                        os.chmod(staging_dir, existing_ranked_mode if existing_ranked_mode is not None else _default_dir_mode())
                        os.rename(staging_dir, ranked_dir)

                    os.replace(tmp_csv, write_final_path)
                    tmp_csv = None
                except BaseException:
                    # Roll back strictly based on which backups exist; retain backup if restore fails.
                    if backup_csv is not None and backup_csv.exists():
                        try:
                            os.replace(backup_csv, write_final_path)
                            backup_csv = None
                        except OSError:
                            rollback_failed = True
                    if backup_ranked is not None and backup_ranked.exists():
                        try:
                            if ranked_dir.exists():
                                failed_dir = accepted_dir / f".Ranked.failed.{uuid.uuid4().hex[:8]}"
                                os.rename(ranked_dir, failed_dir)
                                shutil.rmtree(failed_dir, ignore_errors=True)
                            os.rename(backup_ranked, ranked_dir)
                            backup_ranked = None
                        except OSError:
                            rollback_failed = True
                    raise

            if backup_ranked is not None and backup_ranked.exists():
                shutil.rmtree(backup_ranked, ignore_errors=True)
                backup_ranked = None
            if backup_csv is not None and backup_csv.exists():
                backup_csv.unlink(missing_ok=True)
                backup_csv = None
            for leftover in os.listdir(accepted_dir):
                if leftover.startswith((".Ranked.staging.", ".Ranked.prev.", ".Ranked.failed.")):
                    cand = accepted_dir / leftover
                    if cand.is_dir() and not cand.is_symlink():
                        shutil.rmtree(cand, ignore_errors=True)
        finally:
            if tmp_csv is not None and tmp_csv.exists():
                tmp_csv.unlink(missing_ok=True)
            if cand_backup_csv is not None and cand_backup_csv.exists():
                cand_backup_csv.unlink(missing_ok=True)
            if staging_dir.exists():
                shutil.rmtree(staging_dir, ignore_errors=True)
            if not rollback_failed and backup_csv is not None and backup_csv.exists():
                backup_csv.unlink(missing_ok=True)

        zip_fn = archive_fn or _zip_and_empty_folder
        if goal_reached and advanced_settings.get("zip_animations"):
            zip_fn(design_paths["Trajectory/Animation"], ".html")
        if goal_reached and advanced_settings.get("zip_plots"):
            zip_fn(design_paths["Trajectory/Plots"], ".png")

        return {
            "goal_reached": goal_reached,
            "finalized": True,
            "accepted_designs": len(matched_designs),
            "ranked_designs": len(ranked_copies),
            "mol1_ok_designs": mol1_ok_count,
        }


def read_campaign_state(design_path: str | os.PathLike) -> dict | None:
    path = Path(design_path) / CAMPAIGN_STATE_FILENAME
    if not path.is_file():
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except (OSError, ValueError):
        return None


def format_campaign_close_messages(state: dict) -> list[str]:
    """Format multi-worker exhaustion and close summary lines."""
    lines: list[str] = []
    accepted = int(state.get("accepted_designs", 0))
    target = int(state.get("target_designs", 0))
    completed = int(state.get("completed_trajectories", 0))
    stop_reason = state.get("stop_reason")
    rank_by = state.get("rank_by") or "Average_i_pTM"

    if stop_reason == "max_trajectories_reached" and target and accepted < target:
        max_traj = state.get("max_trajectories")
        if accepted == 0:
            lines.append(
                f"campaign stopped at max_trajectories={max_traj}: {completed} trajectories ran "
                "and none were accepted, so the settings rather than the budget are what to change"
            )
        else:
            projected = -(-target * completed // accepted)
            lines.append(
                f"campaign stopped at max_trajectories={max_traj}: {accepted}/{target} accepted "
                f"in {completed} trajectories, so {target} needs roughly {projected} at this rate"
            )
    elif stop_reason == "max_attempts_reached" and target and accepted < target:
        lines.append(
            f"campaign stopped at max_attempts={state.get('invocation_max_attempts')}: "
            f"{int(state.get('invocation_completed_attempts', 0))} new attempt(s) this invocation, "
            f"{accepted}/{target} accepted overall ({completed} total trajectories)"
        )
    elif stop_reason == "low_acceptance_rate" and target and accepted < target:
        lines.append(
            f"campaign stopped by acceptance-rate check: {accepted}/{target} accepted "
            f"after {completed} trajectories"
        )

    plural = "y" if completed == 1 else "ies"
    suffix = f" ({stop_reason})" if stop_reason else ""
    lines.append(
        f"campaign done: {accepted} accepted design(s) after {completed} trajector{plural}"
        f"{suffix}, ranked by {rank_by}"
    )
    return lines


class CampaignState:
    """File-locked shared ledger coordinating multi-GPU workers & exhaustion detection."""

    SCHEMA_VERSION = 2

    def __init__(self, design_path: str | os.PathLike, *, create_dir: bool = True):
        self.design_path = Path(design_path)
        self.state_path = self.design_path / CAMPAIGN_STATE_FILENAME
        self.lock_path = self.design_path / CAMPAIGN_LOCK_FILENAME
        if create_dir:
            self.design_path.mkdir(parents=True, exist_ok=True)

    @classmethod
    def _default_state(cls) -> dict:
        return {
            "schema_version": cls.SCHEMA_VERSION,
            "status": "running",
            "stop_reason": None,
            "latched_stop_reason": None,
            "goal_reached": False,
            "exhausted": False,
            "finalized": False,
            "rank_by": "Average_i_pTM",
            "target_designs": 0,
            "accepted_designs": 0,
            "reserved_pool_slots": 0,
            "ranked_designs": 0,
            "max_trajectories": None,
            "claimed_trajectories": 0,
            "completed_trajectories": 0,
            "completed_design_names": [],
            "incomplete_downstream_designs": [],
            "in_flight": {},
            "mol1_pool_order": [],
            "mol1_pools": {},
            "invocation_id": None,
            "invocation_max_attempts": None,
            "invocation_claimed_attempts": 0,
            "invocation_completed_attempts": 0,
            "workers_planned": 1,
            "workers_failed": 0,
            "workers": {},
            "updated_at": _utc_now(),
            "finished_at": None,
        }

    def _load_unlocked(self) -> dict:
        if not self.state_path.is_file():
            return self._default_state()
        try:
            loaded = json.loads(self.state_path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            raise RuntimeError(
                f"Corrupt or unreadable campaign ledger {self.state_path}: {exc}. "
                "Inspect or remove it before resuming."
            ) from exc
        if not isinstance(loaded, dict):
            raise RuntimeError(f"Invalid campaign ledger root in {self.state_path}")
        state = self._default_state()
        state.update(loaded)
        if not isinstance(state.get("in_flight"), dict):
            state["in_flight"] = {}
        if not isinstance(state.get("workers"), dict):
            state["workers"] = {}
        if not isinstance(state.get("completed_design_names"), list):
            state["completed_design_names"] = []
        if not isinstance(state.get("incomplete_downstream_designs"), list):
            state["incomplete_downstream_designs"] = []
        if not isinstance(state.get("mol1_pool_order"), list):
            state["mol1_pool_order"] = []
        if not isinstance(state.get("mol1_pools"), dict):
            state["mol1_pools"] = {}
        state.pop("mol1_pool_config", None)
        state["schema_version"] = self.SCHEMA_VERSION
        return state

    @staticmethod
    def _ordered_pool_names(state: dict) -> list[str]:
        pools = state.get("mol1_pools") or {}
        seen: set[str] = set()
        order: list[str] = []
        for name in state.get("mol1_pool_order") or []:
            key = str(name)
            if key in pools and key not in seen:
                seen.add(key)
                order.append(key)
        for key in pools:
            skey = str(key)
            if skey not in seen:
                seen.add(skey)
                order.append(skey)
        return order

    def _pool_candidate_names_unlocked(self, entry: dict) -> list[str]:
        """Return candidate design names belonging to a pool (cached on entry or read from manifest)."""
        cands = entry.get("candidate_designs")
        if isinstance(cands, list) and cands:
            return [str(c) for c in cands if str(c)]
        rel = str(entry.get("manifest_rel") or "").strip()
        if rel:
            mpath = self.design_path / rel
            if mpath.is_file():
                try:
                    mdata = json.loads(mpath.read_text(encoding="utf-8"))
                    names = [
                        str(rc.get("design") or "").strip()
                        for rc in (mdata.get("candidates") or [])
                        if isinstance(rc, dict) and str(rc.get("design") or "").strip()
                    ]
                    if names:
                        entry["candidate_designs"] = names
                        return names
                except (OSError, ValueError):
                    pass
        return [str(w) for w in (entry.get("winner_designs") or []) if str(w)]

    def _recompute_reserved_pool_slots_unlocked(
        self,
        state: dict,
        matched_accepted: set[str],
        *,
        target_designs: int | None = None,
    ) -> int:
        """Derive pending reserved slot count ``R`` from ordered pool quotas and matched accepted designs.

        When ``target_designs`` is provided (> 0), trims pending pool quotas sequentially against
        ``room = max(0, target_designs - len(matched_accepted))`` so lowering the campaign goal
        on resume never refuses or overshoots.
        """
        pools = state.get("mol1_pools") or {}
        room: int | None = (
            max(0, int(target_designs) - len(matched_accepted))
            if (target_designs is not None and int(target_designs) > 0)
            else None
        )
        total_reserved = 0
        for traj_name in self._ordered_pool_names(state):
            entry = pools.get(traj_name)
            if not isinstance(entry, dict):
                continue
            status = str(entry.get("status") or "").strip()
            if status not in ("reserved", "winners_frozen"):
                continue
            # Normalize legacy winners_frozen to reserved; remaining quota is total_quota - published_from_pool.
            cands = self._pool_candidate_names_unlocked(entry)
            published = [c for c in cands if c in matched_accepted]
            done = len(published)
            total_quota = max(0, int(entry.get("reserved_slots", 0) or 0))
            want = max(0, total_quota - done)
            if room is not None:
                take = min(want, room)
                room -= take
            else:
                take = want
            entry["promoted_designs"] = published
            if take <= 0:
                entry["reserved_slots"] = done
                entry["status"] = "promoted" if done > 0 else "surplus"
            else:
                entry["reserved_slots"] = done + take
                entry["status"] = "reserved"
                total_reserved += take
        state["reserved_pool_slots"] = total_reserved
        return total_reserved

    @staticmethod
    def _assert_invocation(state: dict, expected_invocation_id: str | None) -> None:
        if expected_invocation_id is not None and state.get("invocation_id") != expected_invocation_id:
            raise StaleWorkError(
                f"Campaign invocation mismatch: worker holds {expected_invocation_id!r}, "
                f"active invocation is {state.get('invocation_id')!r}"
            )

    @staticmethod
    def _worker_slot(state: dict, worker_id: int) -> dict:
        return state.setdefault("workers", {}).setdefault(
            str(worker_id), {"status": "running", "claimed": 0, "completed": 0}
        )

    @contextmanager
    def _locked_state(self):
        with locked_file(self.lock_path):
            state = self._load_unlocked()
            yield state
            state["claimed_trajectories"] = (
                int(state.get("completed_trajectories", 0)) + len(state.get("in_flight") or {})
            )
            state["updated_at"] = _utc_now()
            atomic_write_json(self.state_path, state)

    def read(self) -> dict:
        with locked_file(self.lock_path):
            return self._load_unlocked()

    def start_invocation(
        self,
        *,
        invocation_id: str | None = None,
        target_designs: int,
        max_trajectories: int | None,
        max_attempts: int | None,
        rank_by: str,
        workers_planned: int,
        design_paths: dict[str, str],
    ) -> dict:
        inv_id = invocation_id or uuid.uuid4().hex
        target = validate_target_designs(target_designs)
        max_traj = normalize_max_trajectories(max_trajectories)
        max_att = int(max_attempts) if max_attempts is not None else None
        if max_att is not None and max_att < 1:
            raise ValueError(f"max_attempts must be a positive integer, got {max_attempts!r}")

        clear_stale_mpnn_reservations(self.design_path, inv_id)
        with self._locked_state() as state:
            had_ledger = self.state_path.is_file()
            disk_stems = unique_trajectory_design_names(design_paths)
            completed_set = {str(n) for n in state["completed_design_names"] if str(n)}
            incomplete_set = {str(n) for n in state["incomplete_downstream_designs"] if str(n)}

            newly_landed_stale = 0
            for entry in state["in_flight"].values():
                dname = (entry or {}).get("design_name")
                if dname and dname in disk_stems and dname not in completed_set:
                    completed_set.add(dname)
                    incomplete_set.add(dname)
                    newly_landed_stale += 1

            completed_set.update(disk_stems)
            completed_count = (
                max(int(state.get("completed_trajectories", 0)) + newly_landed_stale, len(completed_set))
                if had_ledger
                else len(completed_set)
            )
            matched_now = matched_accepted_designs(design_paths)
            reserved_now = self._recompute_reserved_pool_slots_unlocked(
                state, matched_now, target_designs=target
            )
            state.update({
                "in_flight": {},
                "completed_design_names": sorted(completed_set),
                "incomplete_downstream_designs": sorted(incomplete_set),
                "completed_trajectories": completed_count,
                "claimed_trajectories": completed_count,
                "accepted_designs": len(matched_now),
                "reserved_pool_slots": reserved_now,
                "ranked_designs": len(ranked_pdb_names(design_paths)),
                "target_designs": target,
                "max_trajectories": max_traj,
                "rank_by": _normalize_rank_by(rank_by) or "Average_i_pTM",
                "invocation_id": inv_id,
                "invocation_max_attempts": max_att,
                "invocation_claimed_attempts": 0,
                "invocation_completed_attempts": 0,
                "workers_planned": int(workers_planned),
                "workers_failed": 0,
                "workers": {},
                "status": "running",
                "stop_reason": None,
                "latched_stop_reason": None,
                "goal_reached": False,
                "exhausted": False,
                "finalized": False,
                "finished_at": None,
            })
            return dict(state)

    def pending_mol1_pools(self, design_paths: dict[str, str] | None = None) -> list[dict]:
        """Return pending (``reserved`` or ``winners_frozen``) Mol-1 pools in reservation order."""
        with locked_file(self.lock_path):
            state = self._load_unlocked()
            if design_paths is not None:
                matched = matched_accepted_designs(design_paths)
                self._recompute_reserved_pool_slots_unlocked(state, matched)
            pools = state.get("mol1_pools") or {}
            out: list[dict] = []
            for traj in self._ordered_pool_names(state):
                entry = pools.get(traj)
                if isinstance(entry, dict) and str(entry.get("status") or "") in ("reserved", "winners_frozen"):
                    out.append(dict(entry))
            return out

    def has_pending_mol1_pools(self, design_paths: dict[str, str] | None = None) -> bool:
        return bool(self.pending_mol1_pools(design_paths=design_paths))

    def effective_design_slots(self, design_paths: dict[str, str]) -> tuple[int, int]:
        """Return ``(accepted_count, reserved_pool_slots)`` under the campaign lock."""
        with locked_file(self.lock_path):
            state = self._load_unlocked()
            matched = matched_accepted_designs(design_paths)
            reserved = self._recompute_reserved_pool_slots_unlocked(state, matched)
            return len(matched), reserved

    def cleanup_incomplete_mol1_pools(self, *, expected_invocation_id: str | None = None) -> list[str]:
        """Remove unrecorded partial directories under ``Mol1/Pool/`` without touching committed pools."""
        removed: list[str] = []
        pool_root = self.design_path / MOL1_DIRNAME / MOL1_POOL_SUBDIR
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            if not pool_root.is_dir():
                return removed
            committed_dirs: set[str] = set()
            for entry in (state.get("mol1_pools") or {}).values():
                if not isinstance(entry, dict):
                    continue
                rel = str(entry.get("manifest_rel") or "").strip()
                if rel:
                    p = (self.design_path / rel).parent
                    committed_dirs.add(p.name)
                tname = str(entry.get("trajectory") or "").strip()
                if tname:
                    committed_dirs.add(tname)
            for child in sorted(pool_root.iterdir(), key=lambda p: p.name):
                if child.name in committed_dirs:
                    continue
                if child.is_dir() and not child.is_symlink():
                    shutil.rmtree(child, ignore_errors=True)
                    removed.append(child.name)
            return removed

    def clear_pending_mol1_pools(self, *, expected_invocation_id: str | None = None) -> int:
        """Release all pending Mol-1 pool reservations (e.g. when resuming without ``--mol1``).

        Keeps staged pool directories and ``mpnn_design_stats.csv`` intact while setting
        pending entries to closed (``surplus``) with zero reserved slots.
        """
        cleared = 0
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            pools = state.get("mol1_pools") or {}
            for traj in self._ordered_pool_names(state):
                entry = pools.get(traj)
                if not isinstance(entry, dict):
                    continue
                if str(entry.get("status") or "") in ("reserved", "winners_frozen"):
                    done = len(entry.get("promoted_designs") or [])
                    entry["reserved_slots"] = done
                    entry["status"] = "promoted" if done > 0 else "surplus"
                    cleared += 1
            state["reserved_pool_slots"] = 0
        return cleared

    def commit_mol1_pool(
        self,
        claim_id: str | None,
        *,
        trajectory_name: str,
        manifest_rel: str,
        pool_size: int,
        max_mpnn_sequences: int,
        design_paths: dict[str, str],
        mpnn_csv: str | os.PathLike | None = None,
        candidate_designs: list[str] | None = None,
        expected_invocation_id: str | None = None,
        target_designs_override: int | None = None,
    ) -> tuple[int, int, int]:
        """Atomically register a completed per-backbone Mol-1 pool and reserve ``q`` winner slots.

        Returns ``(reserved_slots_for_pool, total_accepted_A, total_reserved_R)``.
        """
        traj = str(trajectory_name).strip()
        if not traj:
            raise ValueError("trajectory_name must be non-empty")
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            if claim_id is not None and claim_id not in state["in_flight"]:
                raise StaleWorkError(f"Claim {claim_id!r} is no longer active")

            matched = matched_accepted_designs(design_paths, mpnn_csv, strict=bool(mpnn_csv))
            accepted = len(matched)
            reserved_before = self._recompute_reserved_pool_slots_unlocked(state, matched)

            existing = (state.get("mol1_pools") or {}).get(traj)
            if isinstance(existing, dict):
                state["accepted_designs"] = accepted
                return int(existing.get("reserved_slots", 0) or 0), accepted, reserved_before

            target = (
                int(target_designs_override)
                if target_designs_override is not None
                else int(state.get("target_designs", 0) or 0)
            )
            cap_c = max(1, int(max_mpnn_sequences or 1))
            psize = max(0, int(pool_size or 0))
            if target > 0:
                q = min(cap_c, psize, max(0, target - accepted - reserved_before))
            else:
                q = min(cap_c, psize)

            entry = {
                "trajectory": traj,
                "status": "reserved" if q > 0 else "surplus",
                "manifest_rel": str(manifest_rel),
                "pool_size": psize,
                "reserved_slots": q,
                "candidate_designs": [str(c).strip() for c in (candidate_designs or []) if str(c).strip()],
                "promoted_designs": [],
                "created_at": _utc_now(),
            }
            state.setdefault("mol1_pools", {})[traj] = entry
            if traj not in state.setdefault("mol1_pool_order", []):
                state["mol1_pool_order"].append(traj)

            reserved_after = self._recompute_reserved_pool_slots_unlocked(state, matched)
            state["accepted_designs"] = accepted
            return q, accepted, reserved_after

    def promote_mol1_pool_winner(
        self,
        trajectory_name: str,
        *,
        design_name: str,
        staged_pdb: str | os.PathLike,
        expected_sequence: str,
        design_paths: dict[str, str],
        mpnn_csv: str | os.PathLike,
        expected_invocation_id: str | None = None,
        on_before_pdb_publish=None,
    ) -> tuple[bool, str]:
        """Atomically promote one Mol-1 pool winner into ``Accepted/`` without duplicating CSV rows.

        Verifies existing ``mpnn_design_stats.csv`` row & sequence, staged PDB filename/nonempty
        content, pool quota, and remaining campaign capacity before publishing Mol-1 artifacts
        and atomically copying the PDB into ``Accepted/``.
        """
        traj = str(trajectory_name).strip()
        dname = str(design_name).strip()
        exp_seq = str(expected_sequence or "").strip().upper()
        src_path = Path(staged_pdb)

        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            entry = (state.get("mol1_pools") or {}).get(traj)
            if not isinstance(entry, dict):
                raise KeyError(f"Unknown Mol-1 pool trajectory {traj!r}")
            status = str(entry.get("status") or "")
            if status not in ("reserved", "winners_frozen", "promoted"):
                raise RuntimeError(
                    f"Cannot promote winner {dname!r} for closed Mol-1 pool {traj!r} (status={status!r})"
                )

            mpnn_rows = _load_authoritative_mpnn_rows(Path(mpnn_csv), require_when_accepted=True)
            matching_rows = [
                r for r in mpnn_rows
                if (r.get("Design") or r.get("\ufeffDesign") or "").strip() == dname
            ]
            if not matching_rows:
                raise InventoryValidationError(
                    f"Mol-1 pool winner {dname!r} has no row in {Path(mpnn_csv).name}"
                )
            if exp_seq:
                if not any((r.get("Sequence") or "").strip().upper() == exp_seq for r in matching_rows):
                    raise InventoryValidationError(
                        f"Mol-1 pool winner {dname!r} sequence does not match {Path(mpnn_csv).name}"
                    )

            accepted_dir = Path(design_paths["Accepted"])
            accepted_dir.mkdir(parents=True, exist_ok=True)
            src_match = ACCEPTED_PDB_RE.fullmatch(src_path.name)
            if not src_match or src_match.group(1) != dname:
                raise InventoryValidationError(
                    f"Staged Mol-1 pool PDB filename {src_path.name!r} does not match winner {dname!r}"
                )
            dst_path = accepted_dir / src_path.name

            matched = matched_accepted_designs(design_paths, mpnn_csv, strict=True)
            if dname in matched:
                accepted_map = valid_accepted_pdb_map(design_paths)
                existing_fname = accepted_map.get(dname)
                existing_dst = (accepted_dir / existing_fname) if existing_fname else dst_path
                if on_before_pdb_publish is not None:
                    on_before_pdb_publish()
                self._recompute_reserved_pool_slots_unlocked(state, matched)
                state["accepted_designs"] = len(matched)
                return True, str(existing_dst)

            target = int(state.get("target_designs", 0) or 0)
            if target > 0 and len(matched) >= target:
                self._recompute_reserved_pool_slots_unlocked(state, matched, target_designs=target)
                state["accepted_designs"] = len(matched)
                return False, ""

            cands = self._pool_candidate_names_unlocked(entry)
            done = sum(1 for c in cands if c in matched)
            total_quota = max(0, int(entry.get("reserved_slots", 0) or 0))
            if done >= total_quota:
                self._recompute_reserved_pool_slots_unlocked(state, matched)
                state["accepted_designs"] = len(matched)
                return False, ""

            if not src_path.name.endswith(".pdb") or not is_valid_accepted_pdb_path(src_path):
                raise InventoryValidationError(
                    f"Staged Mol-1 pool PDB for {dname!r} is missing or invalid: {src_path}"
                )

            if on_before_pdb_publish is not None:
                on_before_pdb_publish()

            atomic_copy_file(src_path, dst_path)
            matched_after = set(matched)
            matched_after.add(dname)
            self._recompute_reserved_pool_slots_unlocked(state, matched_after)
            state["accepted_designs"] = len(matched_after)
            return True, str(dst_path)

    def mark_mol1_pool_promoted(
        self,
        trajectory_name: str,
        *,
        design_paths: dict[str, str],
        mpnn_csv: str | os.PathLike | None = None,
        expected_invocation_id: str | None = None,
    ) -> dict:
        """Close a pool once its quota is filled (or mark surplus if zero slots remained)."""
        traj = str(trajectory_name).strip()
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            entry = (state.get("mol1_pools") or {}).get(traj)
            if not isinstance(entry, dict):
                raise KeyError(f"Unknown Mol-1 pool trajectory {traj!r}")
            matched = matched_accepted_designs(design_paths, mpnn_csv, strict=bool(mpnn_csv))
            cands = self._pool_candidate_names_unlocked(entry)
            published = [c for c in cands if c in matched]
            entry["promoted_designs"] = published
            entry["reserved_slots"] = len(published)
            entry["status"] = "promoted" if published else "surplus"
            self._recompute_reserved_pool_slots_unlocked(state, matched)
            state["accepted_designs"] = len(matched)
            return dict(entry)

    def set_workers_planned(self, workers_planned: int, *, expected_invocation_id: str | None = None) -> None:
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            state["workers_planned"] = int(workers_planned)

    def request_stop(self, reason: str, *, expected_invocation_id: str | None = None) -> None:
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            if not state.get("latched_stop_reason"):
                state["latched_stop_reason"] = str(reason)

    def completed_trajectories_count(self) -> int:
        """Return authoritative persisted completed trajectory count from the campaign ledger."""
        with locked_file(self.lock_path):
            state = self._load_unlocked()
            return int(state.get("completed_trajectories", 0))

    def remaining_trajectory_budget(self) -> int | None:
        with locked_file(self.lock_path):
            state = self._load_unlocked()
            limits: list[int] = []
            max_traj = normalize_max_trajectories(state.get("max_trajectories"))
            if max_traj is not None:
                active = int(state.get("completed_trajectories", 0)) + len(state.get("in_flight") or {})
                limits.append(max(0, max_traj - active))
            inv_max = state.get("invocation_max_attempts")
            if inv_max is not None:
                limits.append(max(0, int(inv_max) - int(state.get("invocation_claimed_attempts", 0))))
            return min(limits) if limits else None

    def check_stop_before_queued_claim(
        self,
        *,
        design_paths: dict[str, str],
        enable_rejection_check: bool = False,
        start_monitoring: int = 600,
        acceptance_rate: float = 0.01,
        expected_invocation_id: str | None = None,
    ) -> str | None:
        """Check ledger stopping criteria before dequeuing an already-claimed wave sibling."""
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            latched = state.get("latched_stop_reason")
            if latched == "worker_failed":
                return "worker_failed"
            matched = matched_accepted_designs(design_paths)
            accepted = len(matched)
            reserved = self._recompute_reserved_pool_slots_unlocked(state, matched)
            state["accepted_designs"] = accepted
            target = int(state.get("target_designs", 0))
            if target > 0 and accepted >= target:
                return "goal_reached"
            if target > 0 and (accepted + reserved) >= target:
                return "pool_ready"
            if latched:
                return str(latched)
            completed = int(state.get("completed_trajectories", 0))
            effective_pos = accepted + reserved
            if (
                enable_rejection_check
                and start_monitoring is not None
                and completed >= int(start_monitoring)
                and completed > 0
                and (effective_pos / completed) < float(acceptance_rate)
            ):
                state["latched_stop_reason"] = "low_acceptance_rate"
                return "low_acceptance_rate"
            return None

    def claim_trajectory(
        self,
        worker_id: int,
        *,
        design_paths: dict[str, str],
        enable_rejection_check: bool = False,
        start_monitoring: int = 600,
        acceptance_rate: float = 0.01,
        expected_invocation_id: str | None = None,
    ) -> tuple[str | None, str | None, int]:
        """Atomically check stop criteria and claim one trajectory slot."""
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)

            latched = state.get("latched_stop_reason")
            if latched == "worker_failed":
                return None, "worker_failed", 0

            matched = matched_accepted_designs(design_paths)
            accepted = len(matched)
            reserved = self._recompute_reserved_pool_slots_unlocked(state, matched)
            state["accepted_designs"] = accepted
            target = int(state.get("target_designs", 0))
            if target > 0 and accepted >= target:
                return None, "goal_reached", 0
            if target > 0 and (accepted + reserved) >= target:
                return None, "pool_ready", 0
            if latched:
                return None, str(latched), 0

            completed = int(state.get("completed_trajectories", 0))
            in_flight = state["in_flight"]
            max_traj = normalize_max_trajectories(state.get("max_trajectories"))
            if max_traj is not None and (completed + len(in_flight)) >= max_traj:
                return None, "max_trajectories_reached", 0

            inv_max = state.get("invocation_max_attempts")
            inv_claimed = int(state.get("invocation_claimed_attempts", 0))
            if inv_max is not None and inv_claimed >= int(inv_max):
                return None, "max_attempts_reached", 0

            effective_pos = accepted + reserved
            if (enable_rejection_check and start_monitoring is not None
                    and completed >= int(start_monitoring) and completed > 0
                    and (effective_pos / completed) < float(acceptance_rate)):
                state["latched_stop_reason"] = "low_acceptance_rate"
                return None, "low_acceptance_rate", 0

            claim_id = f"w{worker_id}-{uuid.uuid4().hex[:12]}"
            in_flight[claim_id] = {"worker_id": worker_id, "design_name": None}
            state["invocation_claimed_attempts"] = inv_claimed + 1
            worker = self._worker_slot(state, worker_id)
            worker["status"] = "running"
            worker["claimed"] = int(worker.get("claimed", 0)) + 1
            rem = max(0, int(inv_max) - state["invocation_claimed_attempts"]) if inv_max is not None else 0
            return claim_id, None, rem

    def reserve_design_name(
        self,
        claim_id: str,
        design_name: str,
        design_paths: dict[str, str],
        *,
        expected_invocation_id: str | None = None,
    ) -> bool:
        """Atomically ensure ``design_name`` is unique on disk and among live workers."""
        pdb_name = f"{design_name}.pdb"
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            in_flight = state["in_flight"]
            if claim_id not in in_flight:
                raise StaleWorkError(f"Claim {claim_id!r} is no longer active")
            if design_name in state["completed_design_names"]:
                return False
            if any((Path(design_paths[k]) / pdb_name).exists() for k in TRAJECTORY_FOLDERS if k in design_paths):
                return False
            if any(oid != claim_id and (e or {}).get("design_name") == design_name for oid, e in in_flight.items()):
                return False
            in_flight[claim_id]["design_name"] = design_name
            return True

    def try_publish_accepted_design(
        self,
        claim_id: str | None,
        *,
        design_paths: dict[str, str],
        mpnn_csv: str | os.PathLike,
        mpnn_row: list | dict[str, object],
        design_labels: list[str] | None,
        best_model_pdb: str | os.PathLike,
        expected_invocation_id: str | None = None,
        target_designs_override: int | None = None,
    ) -> tuple[bool, str | None]:
        """Atomically verify remaining campaign acceptance room and publish one accepted design.

        Holds the campaign state lock strictly in ``state -> CSV`` lock order while:
          1. Verifying invocation ownership and live trajectory claim.
          2. Recounting matched accepted designs against ``target_designs``.
          3. Appending the authoritative ``mpnn_design_stats.csv`` row and atomically
             copying + validating ``best_model_pdb`` into ``Accepted/``.

        Returns ``(True, accepted_pdb_path)`` if published, or ``(False, None)`` if the
        campaign target was already reached by another worker/batch (in which case neither
        the MPNN CSV row nor the Accepted PDB is written).
        """
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            if claim_id is not None and claim_id not in state["in_flight"]:
                raise StaleWorkError(f"Claim {claim_id!r} is no longer active")

            matched_pub = matched_accepted_designs(design_paths, mpnn_csv, strict=True)
            accepted = len(matched_pub)
            reserved_pub = self._recompute_reserved_pool_slots_unlocked(state, matched_pub)
            target = (
                int(target_designs_override)
                if target_designs_override is not None
                else int(state.get("target_designs", 0))
            )
            if target > 0 and (accepted + reserved_pub) >= target:
                state["accepted_designs"] = accepted
                return False, None

            # Stage and validate the accepted PDB BEFORE appending to mpnn_design_stats.csv
            # so copy/disk failures never permanently consume the sequence in CSV.
            src_path = Path(best_model_pdb)
            accepted_dir = Path(design_paths["Accepted"])
            accepted_dir.mkdir(parents=True, exist_ok=True)
            dst_path = accepted_dir / src_path.name
            published = False
            try:
                if not src_path.name.endswith(".pdb") or not is_valid_accepted_pdb_path(src_path):
                    raise OSError(
                        f"Accepted PDB copy source is invalid or empty: {src_path}"
                    )
                atomic_copy_file(src_path, dst_path)
                if not dst_path.is_file() or dst_path.stat().st_size <= 0:
                    raise OSError(
                        f"Accepted PDB copy produced invalid or empty file: {dst_path}"
                    )
                published = True
                locked_append_csv_row(mpnn_csv, mpnn_row, design_labels or None)
            except BaseException:
                if published:
                    try:
                        dst_path.unlink(missing_ok=True)
                    except OSError:
                        pass
                raise
            state["accepted_designs"] = accepted + 1
            return True, str(dst_path)

    def finish_trajectory(
        self,
        claim_id: str,
        worker_id: int,
        *,
        completed: bool,
        design_paths: dict[str, str],
        expected_invocation_id: str | None = None,
    ) -> dict:
        """Commit a completed trajectory or release an abandoned claim."""
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            entry = state["in_flight"].pop(claim_id, None)
            if entry is None:
                if completed:
                    raise StaleWorkError(f"Claim {claim_id!r} is no longer active")
                return dict(state)

            dname = entry.get("design_name")
            landed = completed or bool(dname and dname in unique_trajectory_design_names(design_paths))
            if landed:
                completed_names = set(state["completed_design_names"])
                if dname:
                    completed_names.add(str(dname))
                    state["completed_design_names"] = sorted(completed_names)
                    if not completed:
                        incomplete = set(state["incomplete_downstream_designs"])
                        incomplete.add(str(dname))
                        state["incomplete_downstream_designs"] = sorted(incomplete)
                state["completed_trajectories"] = max(
                    int(state.get("completed_trajectories", 0)) + 1,
                    len(completed_names),
                )
                state["invocation_completed_attempts"] = int(state.get("invocation_completed_attempts", 0)) + 1
                worker = self._worker_slot(state, worker_id)
                worker["completed"] = int(worker.get("completed", 0)) + 1
            else:
                state["invocation_claimed_attempts"] = max(0, int(state.get("invocation_claimed_attempts", 0)) - 1)
                worker = state.get("workers", {}).get(str(worker_id))
                if worker is not None:
                    worker["claimed"] = max(0, int(worker.get("claimed", 0)) - 1)

            state["accepted_designs"] = len(matched_accepted_designs(design_paths))
            state["claimed_trajectories"] = int(state.get("completed_trajectories", 0)) + len(state["in_flight"])
            return dict(state)

    def record_worker_stop_reason(
        self,
        worker_id: int,
        stop_reason: str,
        *,
        expected_invocation_id: str | None = None,
    ) -> None:
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            self._worker_slot(state, worker_id)["stop_reason"] = str(stop_reason)

    def record_worker_exit(
        self,
        worker_id: int,
        exit_code: int,
        *,
        gpu: str | int | None = None,
        gpu_uuid: str | None = None,
        log_path: str | None = None,
        expected_invocation_id: str | None = None,
    ) -> None:
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            worker = self._worker_slot(state, worker_id)
            worker["exit_code"] = int(exit_code)
            worker["status"] = "completed" if exit_code == 0 else "failed"
            if gpu is not None:
                worker["gpu"] = str(gpu)
            if gpu_uuid is not None:
                worker["gpu_uuid"] = str(gpu_uuid)
            if log_path is not None:
                worker["log"] = str(log_path)

    def determine_stop_reason(
        self,
        *,
        design_paths: dict[str, str],
        enable_rejection_check: bool = False,
        start_monitoring: int = 600,
        acceptance_rate: float = 0.01,
        preferred_reason: str | None = None,
        target_designs: int | None = None,
        max_trajectories=None,
        allow_manual_fallback: bool = True,
        require_worker_reasons: bool = False,
    ) -> str | None:
        with locked_file(self.lock_path):
            state = self._load_unlocked()
            # When certifying a worker pool, EVERY planned worker must have recorded
            # a recognized stop reason before any aggregate campaign stop is certified.
            if require_worker_reasons:
                workers = state.get("workers") or {}
                planned = int(state.get("workers_planned", 0))
                if not workers or (planned > 0 and len(workers) < planned):
                    return None
                if any((w or {}).get("stop_reason") not in VALID_WORKER_STOP_REASONS for w in workers.values()):
                    return None

            matched_det = matched_accepted_designs(design_paths)
            accepted = len(matched_det)
            reserved_det = self._recompute_reserved_pool_slots_unlocked(state, matched_det)
            target = validate_target_designs(target_designs) if target_designs is not None else int(state.get("target_designs", 0))
            if target > 0 and accepted >= target:
                return "goal_reached"

            completed = max(
                int(state.get("completed_trajectories", 0)),
                len(state.get("completed_design_names") or []),
                count_unique_trajectories(design_paths),
            )
            max_traj = (
                normalize_max_trajectories(max_trajectories)
                if max_trajectories is not None
                else normalize_max_trajectories(state.get("max_trajectories"))
            )
            if max_traj is not None and completed >= max_traj:
                return "max_trajectories_reached"

            inv_max = state.get("invocation_max_attempts")
            if inv_max is not None and int(state.get("invocation_completed_attempts", 0)) >= int(inv_max):
                return "max_attempts_reached"

            if state.get("latched_stop_reason") == "low_acceptance_rate":
                return "low_acceptance_rate"
            if (enable_rejection_check and start_monitoring is not None
                    and completed >= int(start_monitoring) and completed > 0
                    and ((accepted + reserved_det) / completed) < float(acceptance_rate)):
                return "low_acceptance_rate"

            if preferred_reason:
                return preferred_reason
            return "manual_finalization" if allow_manual_fallback else None

    def begin_finalization(self, *, expected_invocation_id: str | None = None) -> None:
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            state["status"] = "finalizing"
            state["finalized"] = False
            state["finished_at"] = None

    def mark_finalized(
        self,
        *,
        stop_reason: str,
        rank_by: str,
        design_paths: dict[str, str],
        ranked_designs: int,
        goal_reached: bool,
        target_designs: int | None = None,
        max_trajectories=None,
        expected_invocation_id: str | None = None,
    ) -> dict:
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            completed_names = set(state["completed_design_names"])
            completed_names.update(unique_trajectory_design_names(design_paths))
            if target_designs is not None:
                state["target_designs"] = validate_target_designs(target_designs)
            if max_trajectories is not None:
                state["max_trajectories"] = normalize_max_trajectories(max_trajectories)
            completed_val = max(int(state.get("completed_trajectories", 0)), len(completed_names))
            state.update({
                "in_flight": {},
                "completed_design_names": sorted(completed_names),
                "completed_trajectories": completed_val,
                "claimed_trajectories": completed_val,
                "accepted_designs": len(matched_accepted_designs(design_paths)),
                "ranked_designs": int(ranked_designs),
                "rank_by": _normalize_rank_by(rank_by) or "Average_i_pTM",
                "stop_reason": str(stop_reason),
                "goal_reached": bool(goal_reached),
                "exhausted": bool(not goal_reached and stop_reason in EXHAUSTION_STOP_REASONS),
                "finalized": True,
                "status": "completed",
                "finished_at": _utc_now(),
            })
            return dict(state)

    def mark_failed(
        self,
        *,
        stop_reason: str = "worker_failed",
        workers_failed: int = 1,
        design_paths: dict[str, str] | None = None,
        expected_invocation_id: str | None = None,
    ) -> dict:
        with self._locked_state() as state:
            self._assert_invocation(state, expected_invocation_id)
            if design_paths:
                state["accepted_designs"] = len(matched_accepted_designs(design_paths))
                state["ranked_designs"] = len(ranked_pdb_names(design_paths))
            state.update({
                "status": "failed",
                "stop_reason": str(stop_reason),
                "goal_reached": False,
                "exhausted": False,
                "finalized": False,
                "workers_failed": int(workers_failed),
                "finished_at": _utc_now(),
            })
            return dict(state)

    def finalize_campaign(
        self,
        *,
        design_paths: dict[str, str],
        mpnn_csv: str | os.PathLike,
        final_labels: list[str],
        final_csv: str | os.PathLike,
        advanced_settings: dict,
        target_settings: dict,
        design_labels: list[str],
        rank_by: str,
        stop_reason_kwargs: dict,
        expected_invocation_id: str | None = None,
        preferred_reason: str | None = None,
        allow_manual_fallback: bool = False,
        require_worker_reasons: bool = False,
        check_cancelled=None,
        require_all_tables: bool = True,
        target_designs: int | None = None,
        max_trajectories=None,
    ) -> tuple[int, dict | None]:
        """Single owner finalization entry point shared by CLI, fast-path, standalone, and pool."""
        pending_pools = self.pending_mol1_pools(design_paths=design_paths)
        if pending_pools:
            print(
                f"Note: {len(pending_pools)} pending Mol-1 selection pool(s) remain under Mol1/Pool/; "
                "ranking currently Accepted/ designs while leaving pending pools resumable.",
                flush=True,
            )
            canonical_rank_by = _normalize_rank_by(rank_by) or "Average_i_pTM"
            try:
                result = finalize_ranked_outputs(
                    design_paths, mpnn_csv, final_labels, final_csv,
                    advanced_settings, target_settings, design_labels,
                    rank_by=canonical_rank_by, finalize=True,
                    check_cancelled=check_cancelled,
                    require_all_tables=False,
                )
            except InventoryValidationError as err:
                print(f"Error: {err}", flush=True)
                return 1, None
            with self._locked_state() as state:
                state["accepted_designs"] = len(matched_accepted_designs(design_paths))
                state["ranked_designs"] = int(result["ranked_designs"])
                state["rank_by"] = canonical_rank_by
                snap = dict(state)
            print(
                f"ranked {result['ranked_designs']} currently accepted design(s) by {canonical_rank_by} "
                f"({len(pending_pools)} Mol-1 pool(s) still pending; resume bindcraft.py --mol1 to promote them).",
                flush=True,
            )
            return 0, snap
        stop_reason = self.determine_stop_reason(
            design_paths=design_paths,
            preferred_reason=preferred_reason,
            allow_manual_fallback=allow_manual_fallback,
            require_worker_reasons=require_worker_reasons,
            target_designs=target_designs,
            max_trajectories=max_trajectories,
            **stop_reason_kwargs,
        )
        if stop_reason is None:
            self.mark_failed(
                stop_reason="unexpected_exit",
                workers_failed=max(1, int(self.read().get("workers_planned", 1))),
                design_paths=design_paths,
                expected_invocation_id=expected_invocation_id,
            )
            print("campaign exited 0 without reaching a valid stop condition (unexpected_exit)", flush=True)
            return 1, None

        if check_cancelled is not None and check_cancelled():
            raise InterruptedError("Finalization cancelled before staging")

        canonical_rank_by = _normalize_rank_by(rank_by) or "Average_i_pTM"
        try:
            result = finalize_ranked_outputs(
                design_paths, mpnn_csv, final_labels, final_csv,
                advanced_settings, target_settings, design_labels,
                rank_by=canonical_rank_by, finalize=True,
                on_before_publish=lambda: self.begin_finalization(expected_invocation_id=expected_invocation_id),
                check_cancelled=check_cancelled,
                require_all_tables=require_all_tables,
            )
        except InventoryValidationError as err:
            self.mark_failed(
                stop_reason="inventory_invalid",
                workers_failed=0,
                design_paths=design_paths,
                expected_invocation_id=expected_invocation_id,
            )
            print(f"Error: {err}", flush=True)
            return 1, None

        if check_cancelled is not None and check_cancelled():
            raise InterruptedError("Finalization cancelled before commit")

        final_reason = "goal_reached" if result["goal_reached"] else stop_reason
        if final_reason == "goal_reached" and not result["goal_reached"]:
            if allow_manual_fallback:
                final_reason = "manual_finalization"
            else:
                self.mark_failed(
                    stop_reason="inventory_invalid",
                    workers_failed=0,
                    design_paths=design_paths,
                    expected_invocation_id=expected_invocation_id,
                )
                print("Error: accepted outputs did not validate for goal_reached.", flush=True)
                return 1, None

        final_state = self.mark_finalized(
            stop_reason=final_reason,
            rank_by=canonical_rank_by,
            design_paths=design_paths,
            ranked_designs=result["ranked_designs"],
            goal_reached=result["goal_reached"],
            target_designs=target_designs,
            max_trajectories=max_trajectories,
            expected_invocation_id=expected_invocation_id,
        )
        for line in format_campaign_close_messages(final_state):
            print(line, flush=True)
        if is_mol1_rank_by(canonical_rank_by) and int(result.get("ranked_designs", 0)) > 0:
            ok_cnt = int(result.get("mol1_ok_designs", 0))
            total_ranked = int(result.get("ranked_designs", 0))
            if ok_cnt == 0:
                print(
                    f"Warning: 0/{total_ranked} accepted design(s) passed the Mol-1 pose/clash gate "
                    "(Tier 0); Accepted/Ranked/ contains unverified/disqualified/unscored designs in Tier 1-3.",
                    flush=True,
                )
            else:
                print(
                    f"Mol-1 gate summary: {ok_cnt}/{total_ranked} accepted design(s) passed Tier 0 (ok).",
                    flush=True,
                )
        return 0, final_state
