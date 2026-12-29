# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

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
import contextlib
import glob
import hashlib
import io
import json
import logging
import math
import os
import pathlib
import platform as _platform
import re
import selectors
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import uuid
from typing import Any, Callable, Iterable

VALID_RELAX_BACKENDS: tuple[str, ...] = ("auto", "backend", "legacy", "omm-cuda")
VALID_TRAJECTORY_RELAX_BACKENDS: tuple[str, ...] = ("backend", "legacy", "omm-cuda")

DEFAULT_OMM_MAX_OUTER: int = 3
DEFAULT_OMM_MAX_ITERATIONS: int = 0
DEFAULT_OMM_TOLERANCE: float = 9.99976  # 2.39 * 4.184 kJ/mol/nm (AF2 AmberRelaxation)
DEFAULT_OMM_SEED: int = 0
DEFAULT_OMM_TIMEOUT_SECONDS: float = 600.0
DEFAULT_OMM_BUILD_TIMEOUT_SECONDS: float = 300.0
FASPR_ROTAMER_LIBRARY: str = "dun2010bbdep.bin"

_TRUTHY = ("1", "true", "yes", "on")
_FALSY = ("0", "false", "f", "no", "n", "off")

_OMM_RELAX_SOURCE_FILES: tuple[str, ...] = (
    "relax_main.cu",
    "pipeline.h",
    "cleanup.h",
    "minimize.h",
    "violations.h",
    "lbfgs_gpu.cuh",
    "relax_gpu.cuh",
    "relax.h",
    "amber99sb.inc",
    "af2_violations.inc",
    "lbfgs/lbfgs.h",
    "lbfgs/lbfgs.cpp",
    "lbfgs/arithmetic_ansi.h",
)

_OMM_BUILD_THREAD_LOCK = threading.Lock()
_RESOLVED_BIN_CACHE_LOCK = threading.Lock()
_RESOLVED_OMM_BIN_CACHE: dict[tuple[str, str, str, str], str] = {}
_RESOLVED_FASPR_BIN_CACHE: dict[tuple[str, str, str, str], tuple[str, str]] = {}


def clear_relax_binary_caches() -> None:
    """Clear process-local resolved ``omm-relax`` / ``FASPR`` binary caches."""
    with _RESOLVED_BIN_CACHE_LOCK:
        _RESOLVED_OMM_BIN_CACHE.clear()
        _RESOLVED_FASPR_BIN_CACHE.clear()


def _trim_cuda_async_mempool_before_gpu_subprocess() -> bool:
    """Release idle cached JAX ``cuda_async`` mempool pages before launching ``omm-relax``."""
    try:
        if __package__:
            from . import cuda_mempool
        else:
            from functions import cuda_mempool
        return bool(cuda_mempool.trim_cuda_async_mempool())
    except Exception:
        return False


class OmmRelaxUnavailableError(RuntimeError):
    """Raised when ``omm-cuda`` relaxation is requested but the binary cannot be found."""


def strict_backend_enabled() -> bool:
    """Return True when ``BINDCRAFT_STRICT_BACKEND`` requests strict fail-fast."""
    return os.environ.get("BINDCRAFT_STRICT_BACKEND", "").strip().lower() in _TRUTHY


def _is_executable_file(path: str | None) -> bool:
    return bool(path) and os.path.isfile(path) and os.access(path, os.X_OK)


def _repo_root() -> str:
    return str(pathlib.Path(__file__).resolve().parents[1])


def _omm_relax_vendor_dir() -> str:
    return os.path.join(_repo_root(), "third_party", "omm_relax")


def default_omm_relax_binary_path() -> str:
    """Return the default vendored ``omm-relax`` binary path inside the repository."""
    return os.path.join(_omm_relax_vendor_dir(), "bin", "omm-relax")


def omm_relax_auto_build_enabled(auto_build: bool | None = None) -> bool:
    """Return True when on-demand compilation of vendored ``omm-relax`` is enabled."""
    if auto_build is not None:
        return bool(auto_build)
    raw = os.environ.get("BINDCRAFT_OMM_RELAX_AUTO_BUILD", "").strip()
    if not raw:
        raw = os.environ.get("FREEBINDCRAFT_OMM_RELAX_AUTO_BUILD", "").strip()
    if not raw:
        return True
    return raw.lower() not in _FALSY


def _parse_cuda_dir_version(path: str) -> tuple[int, ...]:
    base = os.path.basename(os.path.dirname(os.path.dirname(path)))
    m = re.search(r"cuda-(\d+(?:\.\d+)*)", base)
    if not m:
        return (0,)
    return tuple(int(part) for part in m.group(1).split("."))


def _nvcc_has_cuda_headers(real_nvcc: str) -> bool:
    """Return True when the toolkit root for ``real_nvcc`` provides ``cuda_runtime.h``."""
    cuda_root = os.path.dirname(os.path.dirname(real_nvcc))
    if os.path.isfile(os.path.join(cuda_root, "include", "cuda_runtime.h")):
        return True
    if cuda_root == "/usr" and os.path.isfile("/usr/include/cuda_runtime.h"):
        return True
    for header in glob.glob(os.path.join(cuda_root, "targets", "*", "include", "cuda_runtime.h")):
        if os.path.isfile(header):
            return True
    return False


def _resolve_valid_auto_nvcc(cand: str | None) -> str | None:
    """Resolve symlinks on an auto-discovered ``nvcc`` candidate and verify its CUDA headers."""
    if not cand or not _is_executable_file(cand):
        return None
    real_nvcc = os.path.realpath(cand)
    if not _is_executable_file(real_nvcc):
        return None
    if not _nvcc_has_cuda_headers(real_nvcc):
        return None
    return real_nvcc


def _pip_nvidia_roots() -> list[str]:
    """Return candidate pip ``nvidia`` namespace roots (pure stdlib; zero heavy imports)."""
    roots: list[str] = []
    override = os.environ.get("_OMM_RELAX_PIP_NVIDIA_ROOT", "").strip()
    if override:
        for entry in override.split(os.pathsep):
            if entry and os.path.isdir(entry):
                roots.append(os.path.abspath(entry))
        return roots

    seen: set[str] = set()

    def _add(path: str) -> None:
        if path and os.path.isdir(path):
            rp = os.path.realpath(path)
            if rp not in seen:
                seen.add(rp)
                roots.append(path)

    conda_prefix = os.environ.get("CONDA_PREFIX", "").strip()
    if conda_prefix:
        for cand in sorted(glob.glob(os.path.join(conda_prefix, "lib", "python*", "site-packages", "nvidia"))):
            _add(cand)
    try:
        import importlib.util as _ilu

        spec = _ilu.find_spec("nvidia")
        locs = getattr(spec, "submodule_search_locations", None) if spec is not None else None
        for loc in locs or ():
            _add(str(loc))
    except Exception:
        pass
    return roots


def _find_pip_cuda_nvcc(*, cuda_search_root: str = "/usr/local") -> str | None:
    """Pair a headerless ``nvcc`` (e.g. conda-forge ``cuda-nvcc-tools``) with pip ``nvidia`` headers & libcudart."""
    valid_nv_root: str | None = None
    for nv_root in _pip_nvidia_roots():
        inc_dirs = [d for d in sorted(glob.glob(os.path.join(nv_root, "*", "include"))) if os.path.isdir(d)]
        has_rt_hdr = any(os.path.isfile(os.path.join(d, "cuda_runtime.h")) for d in inc_dirs)
        has_cg_hdr = any(os.path.isfile(os.path.join(d, "cooperative_groups.h")) for d in inc_dirs)
        if not (has_rt_hdr and has_cg_hdr):
            continue
        lib_dirs = [d for d in sorted(glob.glob(os.path.join(nv_root, "*", "lib"))) if os.path.isdir(d)]
        has_cudart = any(
            os.path.isfile(os.path.join(d, name))
            for d in lib_dirs
            for name in ("libcudart_static.a", "libcudart.so", "libcudart.so.12", "libcudart.so.13")
        )
        if has_cudart:
            valid_nv_root = nv_root
            break
    if valid_nv_root is None:
        return None

    for path_entry in os.environ.get("PATH", "").split(os.pathsep):
        if not path_entry:
            continue
        cand = os.path.join(path_entry, "nvcc")
        if _is_executable_file(cand):
            return os.path.realpath(cand)
    fallback_cands: list[str] = []
    for env_key in ("CONDA_PREFIX", "CUDA_HOME", "CUDA_PATH"):
        base = os.environ.get(env_key, "").strip()
        if base:
            fallback_cands.append(os.path.join(os.path.expanduser(base), "bin", "nvcc"))
    fallback_cands.append(os.path.join(cuda_search_root, "cuda", "bin", "nvcc"))
    fallback_cands.append(os.path.join(valid_nv_root, "cuda_nvcc", "bin", "nvcc"))
    for cand in fallback_cands:
        if _is_executable_file(cand):
            return os.path.realpath(cand)
    return None


def find_nvcc(explicit_nvcc: str | None = None) -> str | None:
    """Locate an executable ``nvcc`` compiler or return ``None``.

    Explicit ``explicit_nvcc`` / ``OMM_RELAX_NVCC`` values are honored strictly with no
    fallback. Auto-discovery resolves symlinks, skips wrapper/stub ``nvcc`` binaries whose
    toolkit root lacks ``cuda_runtime.h``, and falls back to pip-installed ``nvidia`` CUDA
    wheels when no system CUDA toolkit is present.
    """
    req = explicit_nvcc if (explicit_nvcc is not None and str(explicit_nvcc).strip()) else os.environ.get("OMM_RELAX_NVCC", "").strip()
    if req:
        expanded = os.path.expanduser(str(req).strip())
        if _is_executable_file(expanded):
            return os.path.abspath(expanded)
        found = shutil.which(expanded)
        return os.path.abspath(found) if found and _is_executable_file(found) else None

    for path_entry in os.environ.get("PATH", "").split(os.pathsep):
        if not path_entry:
            continue
        resolved = _resolve_valid_auto_nvcc(os.path.join(path_entry, "nvcc"))
        if resolved is not None:
            return resolved

    cuda_search_root = os.environ.get("_OMM_RELAX_CUDA_SEARCH_ROOT", "").strip() or "/usr/local"
    candidates: list[str] = []
    for env_key in ("CONDA_PREFIX", "CUDA_HOME", "CUDA_PATH"):
        base = os.environ.get(env_key, "").strip()
        if base:
            candidates.append(os.path.join(os.path.expanduser(base), "bin", "nvcc"))
    candidates.append(os.path.join(cuda_search_root, "cuda", "bin", "nvcc"))
    for cand in candidates:
        resolved = _resolve_valid_auto_nvcc(cand)
        if resolved is not None:
            return resolved

    versioned = [
        p
        for p in glob.glob(os.path.join(cuda_search_root, "cuda-*", "bin", "nvcc"))
        if _is_executable_file(p)
    ]
    versioned.sort(key=_parse_cuda_dir_version, reverse=True)
    for cand in versioned:
        resolved = _resolve_valid_auto_nvcc(cand)
        if resolved is not None:
            return resolved
    return _find_pip_cuda_nvcc(cuda_search_root=cuda_search_root)


def _omm_relax_sources_sha256(vendor_dir: str | None = None) -> str | None:
    """Compute path-independent SHA-256 over vendored ``omm-relax`` sources (matches build script)."""
    vdir = vendor_dir or _omm_relax_vendor_dir()
    lines: list[str] = []
    for rel in _OMM_RELAX_SOURCE_FILES:
        fpath = os.path.join(vdir, rel)
        if not os.path.isfile(fpath):
            return None
        lines.append(f"{rel} {_sha256_file(fpath)}\n")
    return hashlib.sha256("".join(lines).encode("utf-8")).hexdigest()


def _read_omm_relax_meta(binary_path: str) -> dict[str, str]:
    meta_path = f"{binary_path}.meta"
    meta: dict[str, str] = {}
    if not os.path.isfile(meta_path):
        return meta
    try:
        with open(meta_path, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if not line or "=" not in line:
                    continue
                k, v = line.split("=", 1)
                meta[k.strip()] = v.strip()
    except OSError:
        return {}
    return meta


def _probe_visible_cuda_sm_caps() -> tuple[int, ...]:
    """Return sorted visible NVIDIA GPU SM integers (e.g. ``(89,)``, ``(100,)``, ``(120,)``), or ``()``."""
    cvd = os.environ.get("CUDA_VISIBLE_DEVICES")
    selected_indices: list[int] | None = None
    selected_uuids: list[str] | None = None
    if cvd is not None:
        raw = cvd.strip()
        if raw.lower() in ("none", "nodevfiles", "-1"):
            return ()
        if raw:
            parts = [p.strip() for p in raw.split(",") if p.strip()]
            if parts and all(p.isdigit() for p in parts):
                selected_indices = [int(p) for p in parts]
            elif parts:
                selected_uuids = parts

    smi = shutil.which("nvidia-smi")
    if not smi:
        return ()
    try:
        proc = subprocess.run(
            [smi, "--query-gpu=uuid,compute_cap", "--format=csv,noheader"],
            capture_output=True,
            text=True,
            timeout=5.0,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return ()
    if proc.returncode != 0:
        return ()

    rows: list[tuple[str, int]] = []
    for raw_line in proc.stdout.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if "," in line:
            uuid_part, cap_part = line.rsplit(",", 1)
            gpu_uuid = uuid_part.strip()
            tok = cap_part.strip().replace(".", "")
        else:
            gpu_uuid = ""
            tok = line.replace(".", "")
        if tok.isdigit():
            rows.append((gpu_uuid, int(tok)))

    if selected_indices is not None:
        filtered = [rows[idx][1] for idx in selected_indices if 0 <= idx < len(rows)]
        return tuple(sorted(set(filtered)))
    if selected_uuids is not None:
        matched = [
            cap
            for gpu_uuid, cap in rows
            if gpu_uuid and any(gpu_uuid == sel or gpu_uuid.startswith(sel) for sel in selected_uuids)
        ]
        return tuple(sorted(set(matched)))
    return tuple(sorted(set(cap for _, cap in rows)))


def omm_relax_binary_needs_build(binary_path: str | None = None) -> tuple[bool, str]:
    """Return ``(needs_build, reason)`` for the vendored ``omm-relax`` binary."""
    default_bin = os.path.abspath(default_omm_relax_binary_path())
    path = os.path.abspath(binary_path) if binary_path else default_bin
    if not _is_executable_file(path):
        return True, "missing"
    if path != default_bin:
        return False, "custom_binary"

    vdir = _omm_relax_vendor_dir()
    meta = _read_omm_relax_meta(path)
    cur_sha = _omm_relax_sources_sha256(vdir)
    if cur_sha is not None:
        recorded_sha = meta.get("sources_sha256", "")
        if recorded_sha:
            if recorded_sha != cur_sha:
                return True, "sources_changed"
        else:
            try:
                bin_mtime = os.path.getmtime(path)
                for rel in _OMM_RELAX_SOURCE_FILES:
                    if os.path.getmtime(os.path.join(vdir, rel)) > bin_mtime + 1e-3:
                        return True, "sources_newer_than_binary"
            except OSError:
                pass

    archs_raw = meta.get("archs", "").strip()
    if archs_raw and archs_raw != "native":
        compiled_sms = {int(tok.strip()) for tok in archs_raw.split(",") if tok.strip().isdigit()}
        ptx_raw = meta.get("ptx_arch", "").strip()
        ptx_arch = int(ptx_raw) if ptx_raw.isdigit() else None
        if compiled_sms:
            for sm in _probe_visible_cuda_sm_caps():
                if sm in compiled_sms:
                    continue
                if ptx_arch is not None and sm >= ptx_arch:
                    continue
                return True, f"arch_mismatch(gpu=sm_{sm},built={archs_raw})"

    return False, "up_to_date"


def _is_writable_target_dir(dir_path: str) -> bool:
    cur = os.path.abspath(dir_path)
    while not os.path.exists(cur):
        parent = os.path.dirname(cur)
        if parent == cur:
            return False
        cur = parent
    return os.path.isdir(cur) and os.access(cur, os.W_OK)


@contextlib.contextmanager
def _omm_relax_build_lock(lock_path: str, *, timeout: float = DEFAULT_OMM_BUILD_TIMEOUT_SECONDS):
    os.makedirs(os.path.dirname(lock_path), exist_ok=True)
    with _OMM_BUILD_THREAD_LOCK:
        try:
            from filelock import FileLock
        except ImportError:
            FileLock = None

        if FileLock is not None:
            fl = FileLock(lock_path, timeout=timeout)
            with fl:
                yield
            return

        try:
            import fcntl
        except ImportError:
            yield
            return

        fd = os.open(lock_path, os.O_CREAT | os.O_RDWR, 0o666)
        deadline = time.monotonic() + float(timeout)
        try:
            while True:
                try:
                    fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    break
                except BlockingIOError:
                    if time.monotonic() >= deadline:
                        raise TimeoutError(f"Timed out waiting for omm-relax build lock {lock_path}")
                    time.sleep(0.1)
            try:
                yield
            finally:
                fcntl.flock(fd, fcntl.LOCK_UN)
        finally:
            os.close(fd)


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


def _is_bundled_faspr_host(
    *,
    sys_platform: str | None = None,
    machine: str | None = None,
) -> bool:
    """Return True only on Linux x86_64 hosts where the checked-in ``functions/FASPR`` ELF runs."""
    plat = (sys.platform if sys_platform is None else str(sys_platform)).strip().lower()
    mach = (_platform.machine() if machine is None else str(machine)).strip().lower()
    return plat.startswith("linux") and mach in ("x86_64", "amd64")


def _resolve_faspr_rotamer_dir(bin_path: str) -> str | None:
    """Return directory containing colocated ``dun2010bbdep.bin`` for ``bin_path``, or ``None``."""
    seen: set[str] = set()
    for cand_dir in (
        os.path.dirname(os.path.realpath(bin_path)),
        os.path.dirname(os.path.abspath(bin_path)),
    ):
        if not cand_dir or cand_dir in seen:
            continue
        seen.add(cand_dir)
        if os.path.isfile(os.path.join(cand_dir, FASPR_ROTAMER_LIBRARY)):
            return cand_dir
    return None


def find_faspr_binary(
    explicit_path: str | None = None,
    *,
    sys_platform: str | None = None,
    machine: str | None = None,
) -> tuple[str | None, str | None, str | None]:
    """Locate a host-runnable ``FASPR`` binary and its colocated rotamer-library directory.

    Search order:
    1. ``explicit_path`` argument (strict; no fallthrough if invalid).
    2. ``FASPR_BIN`` environment variable (strict; no fallthrough if invalid).
    3. Bundled ``<repo_root>/functions/FASPR`` (Linux x86_64 only).
    4. ``FASPR`` on ``PATH`` (skipping aliases to the bundled x86_64 ELF on other hosts).

    Returns ``(binary_path, rotamer_dir, error_reason)``.
    """
    bundled = os.path.join(_repo_root(), "functions", "FASPR")
    bundled_real = os.path.realpath(bundled) if os.path.exists(bundled) else None
    bundled_ok_for_host = _is_bundled_faspr_host(sys_platform=sys_platform, machine=machine)

    def _validate_candidate(
        cand: str, label: str, *, allow_bundled_mismatch: bool = False
    ) -> tuple[str | None, str | None, str | None]:
        abs_cand = os.path.abspath(os.path.expanduser(cand))
        if os.path.isfile(abs_cand) and not os.access(abs_cand, os.X_OK):
            try:
                os.chmod(abs_cand, os.stat(abs_cand).st_mode | 0o755)
            except OSError:
                pass
        if not _is_executable_file(abs_cand):
            return None, None, f"{label} ({abs_cand!r}) is not an executable file"
        if (
            not allow_bundled_mismatch
            and not bundled_ok_for_host
            and bundled_real is not None
            and os.path.realpath(abs_cand) == bundled_real
        ):
            plat = sys.platform if sys_platform is None else str(sys_platform)
            mach = _platform.machine() if machine is None else str(machine)
            return None, None, f"{label} ({abs_cand!r}) is bundled Linux x86_64 ELF, unusable on {plat}/{mach}"
        rot_dir = _resolve_faspr_rotamer_dir(abs_cand)
        if rot_dir is None:
            return (
                None,
                None,
                f"{label} ({abs_cand!r}) is missing colocated {FASPR_ROTAMER_LIBRARY}",
            )
        return abs_cand, rot_dir, None

    if explicit_path is not None and str(explicit_path).strip():
        return _validate_candidate(str(explicit_path).strip(), "explicit FASPR path", allow_bundled_mismatch=True)

    env_bin = os.environ.get("FASPR_BIN", "").strip()
    if env_bin:
        return _validate_candidate(env_bin, "FASPR_BIN", allow_bundled_mismatch=True)

    reasons: list[str] = []
    if bundled_ok_for_host:
        if os.path.exists(bundled):
            f_bin, f_dir, f_err = _validate_candidate(bundled, "bundled functions/FASPR")
            if f_bin is not None:
                return f_bin, f_dir, None
            if f_err:
                reasons.append(f_err)
        else:
            reasons.append(f"bundled functions/FASPR ({bundled!r}) not found")
    elif os.path.exists(bundled):
        plat = sys.platform if sys_platform is None else str(sys_platform)
        mach = _platform.machine() if machine is None else str(machine)
        reasons.append(f"bundled functions/FASPR is Linux x86_64 only (host={plat}/{mach})")

    which_faspr = shutil.which("FASPR")
    if which_faspr:
        f_bin, f_dir, f_err = _validate_candidate(which_faspr, "PATH FASPR")
        if f_bin is not None:
            return f_bin, f_dir, None
        if f_err:
            reasons.append(f_err)

    return None, None, "; ".join(reasons) or "FASPR binary not found"


def require_faspr_binary(
    explicit_path: str | None = None,
    *,
    sys_platform: str | None = None,
    machine: str | None = None,
) -> tuple[str, str]:
    """Return ``(faspr_bin, faspr_dir)`` required for ``omm-cuda`` side-chain repacking, or fail fast."""
    strict_note = " (BINDCRAFT_STRICT_BACKEND=1)" if strict_backend_enabled() else ""
    faspr_bin, faspr_dir, reason = find_faspr_binary(
        explicit_path=explicit_path,
        sys_platform=sys_platform,
        machine=machine,
    )
    if faspr_bin is not None and faspr_dir is not None:
        return faspr_bin, faspr_dir
    raise OmmRelaxUnavailableError(
        f"Relax backend 'omm-cuda' requires FASPR side-chain repacking{strict_note}, "
        f"but no compatible FASPR binary + {FASPR_ROTAMER_LIBRARY} was found ({reason}). "
        "Ensure functions/FASPR and functions/dun2010bbdep.bin are present and runnable "
        "for this architecture (or set FASPR_BIN). FreeBindCraft will not skip FASPR or "
        "silently substitute tmol/openmm/pyrosetta."
    )


def is_omm_relax_available(
    explicit_path: str | None = None,
    *,
    faspr_path: str | None = None,
) -> bool:
    """Return True if both an executable ``omm-relax`` binary and compatible ``FASPR`` are discoverable."""
    if resolve_omm_relax_binary(explicit_path=explicit_path) is None:
        return False
    faspr_bin, faspr_dir, _err = find_faspr_binary(explicit_path=faspr_path)
    return faspr_bin is not None and faspr_dir is not None


def ensure_omm_relax_binary(
    explicit_path: str | None = None,
    *,
    auto_build: bool | None = None,
    timeout: float = DEFAULT_OMM_BUILD_TIMEOUT_SECONDS,
) -> str:
    """Ensure an executable, up-to-date ``omm-relax`` binary is ready, compiling on demand if needed.

    Explicit overrides (``explicit_path`` or ``BINDCRAFT_OMM_RELAX_BIN``) never auto-build
    or fall through. For the default vendored repository path, when the binary is missing,
    out of date with ``third_party/omm_relax/`` sources, or incompatible with the visible
    GPU architecture, FreeBindCraft compiles it under a process-safe lock when ``nvcc`` is
    available (unless disabled via ``BINDCRAFT_OMM_RELAX_AUTO_BUILD=0``).
    """
    strict_note = " (BINDCRAFT_STRICT_BACKEND=1)" if strict_backend_enabled() else ""
    env_bin = os.environ.get("BINDCRAFT_OMM_RELAX_BIN", "").strip()
    if (explicit_path is not None and str(explicit_path).strip()) or env_bin:
        resolved = resolve_omm_relax_binary(explicit_path=explicit_path)
        if resolved is not None:
            return resolved
        where = (
            f"explicit path {explicit_path!r}"
            if (explicit_path is not None and str(explicit_path).strip())
            else f"BINDCRAFT_OMM_RELAX_BIN={env_bin!r}"
        )
        raise OmmRelaxUnavailableError(
            f"Relax backend 'omm-cuda' requested{strict_note}, but no executable omm-relax binary "
            f"was found at {where}. Build it on a CUDA host with "
            "'bash third_party/omm_relax/build_omm_relax.sh' or set BINDCRAFT_OMM_RELAX_BIN. "
            "FreeBindCraft will not silently substitute tmol/openmm/pyrosetta."
        )

    default_bin = default_omm_relax_binary_path()
    needs_build, reason = omm_relax_binary_needs_build(default_bin)
    if not needs_build:
        return default_bin

    exists_now = _is_executable_file(default_bin)
    is_arch_mismatch = reason.startswith("arch_mismatch")

    def _portable_arch_spec() -> str:
        visible_sms = _probe_visible_cuda_sm_caps()
        if visible_sms:
            return f"portable,{','.join(str(sm) for sm in visible_sms)}"
        return "portable"

    if not omm_relax_auto_build_enabled(auto_build):
        if exists_now and not is_arch_mismatch:
            logging.getLogger(__name__).warning(
                "omm-relax binary at %s needs rebuild (%s), but BINDCRAFT_OMM_RELAX_AUTO_BUILD is disabled; using existing binary.",
                default_bin,
                reason,
            )
            return default_bin
        if exists_now and is_arch_mismatch:
            arch_arg = _portable_arch_spec()
            raise OmmRelaxUnavailableError(
                f"Relax backend 'omm-cuda' requested{strict_note}, but existing omm-relax binary "
                f"at {default_bin!r} is incompatible with the visible GPU ({reason}) and automatic "
                "recompilation is disabled (BINDCRAFT_OMM_RELAX_AUTO_BUILD=0). Rebuild it on a CUDA "
                f"host with 'bash third_party/omm_relax/build_omm_relax.sh --archs={arch_arg} --force' "
                "or set BINDCRAFT_OMM_RELAX_BIN. FreeBindCraft will not silently substitute "
                "tmol/openmm/pyrosetta."
            )
        raise OmmRelaxUnavailableError(
            f"Relax backend 'omm-cuda' requested{strict_note}, but no executable omm-relax binary "
            f"was found at default path {default_bin!r} and automatic compilation is disabled "
            "(BINDCRAFT_OMM_RELAX_AUTO_BUILD=0). Build it on a CUDA host with "
            "'bash third_party/omm_relax/build_omm_relax.sh' or set BINDCRAFT_OMM_RELAX_BIN. "
            "FreeBindCraft will not silently substitute tmol/openmm/pyrosetta."
        )

    build_script = os.path.join(_omm_relax_vendor_dir(), "build_omm_relax.sh")
    if not os.path.isfile(build_script):
        if exists_now and not is_arch_mismatch:
            return default_bin
        if exists_now and is_arch_mismatch:
            raise OmmRelaxUnavailableError(
                f"Relax backend 'omm-cuda' requested{strict_note}, but existing omm-relax binary "
                f"at {default_bin!r} is incompatible with the visible GPU ({reason}) and build "
                f"script {build_script!r} is missing. Provide a compatible binary via "
                "BINDCRAFT_OMM_RELAX_BIN. FreeBindCraft will not silently substitute "
                "tmol/openmm/pyrosetta."
            )
        raise OmmRelaxUnavailableError(
            f"Relax backend 'omm-cuda' requested{strict_note}, but neither {default_bin!r} "
            f"nor build script {build_script!r} exists. "
            "FreeBindCraft will not silently substitute tmol/openmm/pyrosetta."
        )

    nvcc_path = find_nvcc()
    if nvcc_path is None:
        if exists_now and not is_arch_mismatch:
            logging.getLogger(__name__).warning(
                "omm-relax binary at %s appears stale (%s), but usable nvcc was not found; continuing with existing binary.",
                default_bin,
                reason,
            )
            return default_bin
        if exists_now and is_arch_mismatch:
            arch_arg = _portable_arch_spec()
            raise OmmRelaxUnavailableError(
                f"Relax backend 'omm-cuda' requested{strict_note}, but existing omm-relax binary "
                f"at {default_bin!r} is incompatible with the visible GPU ({reason}) and automatic "
                "recompilation could not find a usable 'nvcc' (with cuda_runtime.h headers). "
                "Rebuild it on a host with the CUDA toolkit using "
                f"'bash third_party/omm_relax/build_omm_relax.sh --archs={arch_arg} --force' "
                "(or set OMM_RELAX_NVCC / BINDCRAFT_OMM_RELAX_BIN). "
                "FreeBindCraft will not silently substitute tmol/openmm/pyrosetta."
            )
        raise OmmRelaxUnavailableError(
            f"Relax backend 'omm-cuda' requested{strict_note}, but no executable omm-relax binary "
            f"was found at default path {default_bin!r} and automatic build could not find a usable "
            "'nvcc' (with cuda_runtime.h headers) on PATH, CONDA_PREFIX, CUDA_HOME, or "
            "/usr/local/cuda*. Install the CUDA toolkit (nvcc) and run "
            "'bash third_party/omm_relax/build_omm_relax.sh' (or set OMM_RELAX_NVCC / "
            "BINDCRAFT_OMM_RELAX_BIN). FreeBindCraft will not silently substitute tmol/openmm/pyrosetta."
        )

    target_dir = os.path.dirname(default_bin)
    if not _is_writable_target_dir(target_dir):
        if exists_now and not is_arch_mismatch:
            logging.getLogger(__name__).warning(
                "omm-relax binary at %s needs rebuild (%s), but %s is not writable; continuing with existing binary.",
                default_bin,
                reason,
                target_dir,
            )
            return default_bin
        if exists_now and is_arch_mismatch:
            arch_arg = _portable_arch_spec()
            raise OmmRelaxUnavailableError(
                f"Relax backend 'omm-cuda' requested{strict_note}, but existing omm-relax binary "
                f"at {default_bin!r} is incompatible with the visible GPU ({reason}) and target "
                f"directory {target_dir!r} is not writable for automatic recompilation. Rebuild it "
                f"into a writable path with 'bash third_party/omm_relax/build_omm_relax.sh "
                f"--archs={arch_arg} --out=...' and set BINDCRAFT_OMM_RELAX_BIN. "
                "FreeBindCraft will not silently substitute tmol/openmm/pyrosetta."
            )
        raise OmmRelaxUnavailableError(
            f"Relax backend 'omm-cuda' requested{strict_note}, but {default_bin!r} is missing and "
            f"target directory {target_dir!r} is not writable for automatic compilation. Build it "
            "into a writable path with 'bash third_party/omm_relax/build_omm_relax.sh --out=...' "
            "and set BINDCRAFT_OMM_RELAX_BIN. FreeBindCraft will not silently substitute tmol/openmm/pyrosetta."
        )

    lock_path = os.path.join(target_dir, ".omm_relax_build.lock")
    try:
        with _omm_relax_build_lock(lock_path, timeout=timeout):
            needs_build, reason = omm_relax_binary_needs_build(default_bin)
            if not needs_build:
                return default_bin

            cmd = ["bash", build_script, f"--nvcc={nvcc_path}", f"--out={default_bin}"]
            if reason.startswith("arch_mismatch"):
                cmd.append(f"--archs={_portable_arch_spec()}")
            if reason != "missing":
                cmd.append("--force")

            print(
                f"[omm-cuda] Compiling vendored omm-relax binary ({reason}) with {nvcc_path}...",
                flush=True,
            )
            t0 = time.monotonic()
            proc = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                timeout=float(timeout),
                check=False,
            )
            elapsed = time.monotonic() - t0
            if proc.returncode != 0 or not _is_executable_file(default_bin):
                detail = (proc.stderr or proc.stdout or "").strip()
                if len(detail) > 600:
                    detail = detail[-600:]
                raise OmmRelaxUnavailableError(
                    f"Relax backend 'omm-cuda' requested{strict_note}, and automatic compilation of "
                    f"vendored omm-relax failed (exit={proc.returncode}): {detail or 'no output'}. "
                    "Re-run 'bash third_party/omm_relax/build_omm_relax.sh' to diagnose. "
                    "FreeBindCraft will not silently substitute tmol/openmm/pyrosetta."
                )
            still_needs, still_reason = omm_relax_binary_needs_build(default_bin)
            if still_needs and still_reason.startswith("arch_mismatch"):
                raise OmmRelaxUnavailableError(
                    f"Relax backend 'omm-cuda' requested{strict_note}, and rebuilt omm-relax at "
                    f"{default_bin!r} is still incompatible with the visible GPU ({still_reason}). "
                    "Verify your CUDA toolkit supports this GPU architecture or set "
                    "BINDCRAFT_OMM_RELAX_BIN. FreeBindCraft will not silently substitute "
                    "tmol/openmm/pyrosetta."
                )
            print(f"[omm-cuda] Built omm-relax in {elapsed:.1f}s: {default_bin}", flush=True)
            return default_bin
    except OmmRelaxUnavailableError:
        raise
    except (TimeoutError, subprocess.TimeoutExpired, OSError) as exc:
        raise OmmRelaxUnavailableError(
            f"Relax backend 'omm-cuda' requested{strict_note}, and automatic compilation of "
            f"vendored omm-relax failed: {exc}. "
            "FreeBindCraft will not silently substitute tmol/openmm/pyrosetta."
        ) from exc


def require_omm_relax_binary(
    explicit_path: str | None = None,
    *,
    auto_build: bool | None = None,
) -> str:
    """Return the resolved ``omm-relax`` binary path, auto-compiling if needed or failing fast."""
    return ensure_omm_relax_binary(explicit_path=explicit_path, auto_build=auto_build)


_ORIG_REQUIRE_OMM_RELAX_BINARY = require_omm_relax_binary
_ORIG_REQUIRE_FASPR_BINARY = require_faspr_binary


def _resolve_cached_omm_relax_binary(explicit_path: str | None = None) -> str:
    """Reuse startup-verified ``omm-relax`` binary per worker without re-hashing or re-probing nvidia-smi."""
    if require_omm_relax_binary is not _ORIG_REQUIRE_OMM_RELAX_BINARY:
        return require_omm_relax_binary(explicit_path)
    exp = str(explicit_path or "").strip()
    env_bin = os.environ.get("BINDCRAFT_OMM_RELAX_BIN", "").strip()
    if exp or env_bin:
        return require_omm_relax_binary(explicit_path)
    key = (
        default_omm_relax_binary_path(),
        os.environ.get("CUDA_VISIBLE_DEVICES", ""),
        os.environ.get("BINDCRAFT_OMM_RELAX_AUTO_BUILD", ""),
        os.environ.get("OMM_RELAX_NVCC", ""),
    )
    with _RESOLVED_BIN_CACHE_LOCK:
        cached = _RESOLVED_OMM_BIN_CACHE.get(key)
    if cached and _is_executable_file(cached):
        return cached
    resolved = require_omm_relax_binary(None)
    with _RESOLVED_BIN_CACHE_LOCK:
        _RESOLVED_OMM_BIN_CACHE[key] = resolved
    return resolved


def _resolve_cached_faspr_binary(explicit_path: str | None = None) -> tuple[str, str]:
    """Reuse startup-verified ``(faspr_bin, faspr_dir)`` per worker."""
    if require_faspr_binary is not _ORIG_REQUIRE_FASPR_BINARY:
        return require_faspr_binary(explicit_path)
    exp = str(explicit_path or "").strip()
    if exp:
        return require_faspr_binary(explicit_path)
    key = (
        _repo_root(),
        os.environ.get("FASPR_BIN", "").strip(),
        os.environ.get("PATH", ""),
        f"{sys.platform}:{_platform.machine()}",
    )
    with _RESOLVED_BIN_CACHE_LOCK:
        cached = _RESOLVED_FASPR_BIN_CACHE.get(key)
    if cached and _is_executable_file(cached[0]) and os.path.isfile(os.path.join(cached[1], FASPR_ROTAMER_LIBRARY)):
        return cached
    resolved = require_faspr_binary(None)
    with _RESOLVED_BIN_CACHE_LOCK:
        _RESOLVED_FASPR_BIN_CACHE[key] = resolved
    return resolved


def _is_tpu_host() -> bool:
    try:
        import importlib.util as _ilu

        mod = sys.modules.get("_bindcraft_tpu_env")
        if mod is None:
            tp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tpu_env.py")
            if os.path.isfile(tp):
                spec = _ilu.spec_from_file_location("_bindcraft_tpu_env", tp)
                if spec is not None and spec.loader is not None:
                    mod = _ilu.module_from_spec(spec)
                    sys.modules["_bindcraft_tpu_env"] = mod
                    spec.loader.exec_module(mod)
        return bool(mod is not None and mod.tpu_requested())
    except Exception:
        return False


def is_auto_omm_cuda_host(*, platform: str | None = None) -> bool:
    """Return True on Linux NVIDIA hosts eligible to prefer ``omm-cuda`` for ``--backend openmm``."""
    plat = sys.platform if platform is None else str(platform)
    if not plat.startswith("linux"):
        return False
    return not _is_tpu_host()


def _raw_relax_choice(
    relax_backend: str | None = None,
    *,
    env_var: str = "BINDCRAFT_RELAX_BACKEND",
) -> str:
    raw = relax_backend
    if raw is None or not str(raw).strip():
        raw = os.environ.get(env_var, "").strip()
    if (not raw) and env_var == "BINDCRAFT_RELAX_BACKEND":
        raw = os.environ.get("FREEBINDCRAFT_RELAX_BACKEND", "").strip()
    return str(raw or "").strip().lower()


def resolve_relax_backend(
    relax_backend: str | None = None,
    *,
    scoring_backend: str | None = None,
    env_var: str = "BINDCRAFT_RELAX_BACKEND",
    platform: str | None = None,
) -> str:
    """Resolve the active relaxation engine name (``'backend'`` or ``'omm-cuda'``).

    Precedence:
    1. Explicit ``relax_backend`` argument.
    2. ``env_var`` (default ``BINDCRAFT_RELAX_BACKEND``).
    3. Legacy ``FREEBINDCRAFT_RELAX_BACKEND`` when ``env_var`` is the default.
    4. Default ``'auto'``: prefers ``'omm-cuda'`` on Linux NVIDIA hosts when
       ``scoring_backend == 'openmm'``, and ``'backend'`` for Rosetta scoring
       backends (``pyrosetta`` / ``tmol``) or non-Linux hosts. ``'legacy'`` is
       an explicit alias for ``'backend'`` (Python OpenMM + FASPR on ``openmm``).
    """
    normalized = _raw_relax_choice(relax_backend, env_var=env_var)
    if normalized and normalized not in VALID_RELAX_BACKENDS:
        raise ValueError(
            f"Unknown relax backend {relax_backend or normalized!r}; expected one of {VALID_RELAX_BACKENDS}"
        )
    if normalized in ("", "auto"):
        sb = str(scoring_backend or "").strip().lower()
        if sb == "openmm" and is_auto_omm_cuda_host(platform=platform):
            return "omm-cuda"
        return "backend"
    if normalized == "legacy":
        return "backend"
    return normalized


def resolve_trajectory_relax_backend(
    trajectory_relax_backend: str | None = None,
    *,
    relax_backend: str | None = None,
    resolved_relax_backend: str | None = None,
    scoring_backend: str | None = None,
    env_var: str = "BINDCRAFT_TRAJECTORY_RELAX_BACKEND",
    platform: str | None = None,
) -> str:
    """Resolve the pre-MPNN trajectory relaxation engine (``'backend'`` or ``'omm-cuda'``).

    Precedence:
    1. Explicit ``trajectory_relax_backend`` argument.
    2. ``env_var`` (default ``BINDCRAFT_TRAJECTORY_RELAX_BACKEND``).
    3. Legacy ``FREEBINDCRAFT_TRAJECTORY_RELAX_BACKEND`` when ``env_var`` is the default.
    4. Inherits ``resolved_relax_backend`` (or ``resolve_relax_backend(relax_backend, ...)``).
    """
    raw = trajectory_relax_backend
    if raw is None or not str(raw).strip():
        raw = os.environ.get(env_var, "").strip()
    if (not raw) and env_var == "BINDCRAFT_TRAJECTORY_RELAX_BACKEND":
        raw = os.environ.get("FREEBINDCRAFT_TRAJECTORY_RELAX_BACKEND", "").strip()
    if not raw:
        if resolved_relax_backend is not None:
            return "backend" if str(resolved_relax_backend).strip().lower() == "legacy" else str(resolved_relax_backend).strip().lower()
        return resolve_relax_backend(
            relax_backend,
            scoring_backend=scoring_backend,
            platform=platform,
        )
    normalized = str(raw).strip().lower()
    if normalized not in VALID_TRAJECTORY_RELAX_BACKENDS:
        raise ValueError(
            f"Unknown trajectory relax backend {raw!r}; "
            f"expected one of {VALID_TRAJECTORY_RELAX_BACKENDS}"
        )
    if normalized == "legacy":
        return "backend"
    return normalized


def resolve_runtime_relax_backends(
    relax_backend: str | None = None,
    trajectory_relax_backend: str | None = None,
    *,
    scoring_backend: str | None = None,
    platform: str | None = None,
    require_bin_fn: Callable[[], str] | None = None,
    require_faspr_fn: Callable[[], tuple[str, str]] | None = None,
) -> tuple[str, str, str | None, str | None]:
    """Resolve runtime ``(relax_backend, trajectory_relax_backend, omm_bin, fallback_notice)``.

    Explicit ``omm-cuda`` requests remain strict fail-fast. When ``omm-cuda`` was
    chosen automatically for ``--backend openmm`` (``--relax-backend auto`` / unset)
    and ``FASPR`` or ``omm-relax`` is unavailable or cannot be compiled, falls back
    cleanly once to legacy Python OpenMM (``'backend'``) and returns a human-readable
    notice.
    """
    raw_relax = _raw_relax_choice(relax_backend)
    raw_traj = (
        str(trajectory_relax_backend).strip().lower()
        if trajectory_relax_backend is not None and str(trajectory_relax_backend).strip()
        else (
            os.environ.get("BINDCRAFT_TRAJECTORY_RELAX_BACKEND", "").strip().lower()
            or os.environ.get("FREEBINDCRAFT_TRAJECTORY_RELAX_BACKEND", "").strip().lower()
        )
    )
    eff_relax = resolve_relax_backend(
        relax_backend,
        scoring_backend=scoring_backend,
        platform=platform,
    )
    eff_traj = resolve_trajectory_relax_backend(
        trajectory_relax_backend,
        relax_backend=relax_backend,
        resolved_relax_backend=eff_relax,
        scoring_backend=scoring_backend,
        platform=platform,
    )
    if _is_tpu_host() and (
        str(scoring_backend or "").strip().lower() == "openmm"
        or eff_relax == "omm-cuda"
        or eff_traj == "omm-cuda"
    ):
        raise ValueError(
            "OpenMM / omm-cuda relaxation is not supported on Cloud TPU VMs. "
            "Use --backend tmol (async CPU tmol, installed via installation/tmol-linux-cpu-requirements.txt) "
            "or --backend pyrosetta (async CPU PyRosetta)."
        )
    if eff_relax != "omm-cuda" and eff_traj != "omm-cuda":
        return eff_relax, eff_traj, None, None

    explicit_omm = (raw_relax == "omm-cuda") or (raw_traj == "omm-cuda")
    req_fn = require_bin_fn or require_omm_relax_binary
    req_faspr = require_faspr_fn or (
        (lambda: require_faspr_binary(sys_platform=platform))
        if platform is not None
        else require_faspr_binary
    )
    try:
        # Check FASPR first (instant) before attempting an nvcc build of omm-relax.
        faspr_res = req_faspr()
        omm_bin = req_fn()
        if (
            require_bin_fn is None
            and require_faspr_fn is None
            and platform is None
            and not os.environ.get("BINDCRAFT_OMM_RELAX_BIN", "").strip()
        ):
            with _RESOLVED_BIN_CACHE_LOCK:
                _RESOLVED_OMM_BIN_CACHE[(
                    default_omm_relax_binary_path(),
                    os.environ.get("CUDA_VISIBLE_DEVICES", ""),
                    os.environ.get("BINDCRAFT_OMM_RELAX_AUTO_BUILD", ""),
                    os.environ.get("OMM_RELAX_NVCC", ""),
                )] = omm_bin
                _RESOLVED_FASPR_BIN_CACHE[(
                    _repo_root(),
                    os.environ.get("FASPR_BIN", "").strip(),
                    os.environ.get("PATH", ""),
                    f"{sys.platform}:{_platform.machine()}",
                )] = faspr_res
        return eff_relax, eff_traj, omm_bin, None
    except OmmRelaxUnavailableError as exc:
        if explicit_omm:
            raise
        notice = (
            f"Note: omm-cuda GPU relaxation is unavailable for --backend openmm ({exc}); "
            "falling back to legacy Python OpenMM relaxation."
        )
        return "backend", "backend", None, notice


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
    """Validate ``omm-relax`` JSON result metadata before accepting output."""
    if not isinstance(meta, dict) or not meta:
        raise RuntimeError(f"omm-relax ({context}) returned empty or non-object metadata: {meta!r}")
    if (require_ok and meta.get("ok") is not True) or meta.get("ok") is False:
        err_msg = str(meta.get("error") or f"missing/false 'ok' field in response: {meta!r}")
        raise RuntimeError(f"omm-relax ({context}) failed: {err_msg}")

    for req_key in ("initial_energy", "final_energy"):
        if req_key not in meta or not _is_finite_number(meta[req_key]):
            raise RuntimeError(
                f"omm-relax ({context}) returned missing or non-finite {req_key}: {meta.get(req_key)!r}"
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
    dict[tuple[str, Any], frozenset[str]],
]:
    """Parse ``pdb_file_path`` once to capture residue B-factors, keyed CA atoms, and per-residue heavy atom names."""
    from Bio.PDB import PDBParser, Polypeptide

    bfactors: dict[tuple[str, Any], float] = {}
    ref_ca_by_key: dict[tuple[str, Any], Any] = {}
    ref_heavy_atoms: dict[tuple[str, Any], frozenset[str]] = {}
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
                heavy_names: set[str] = set()
                for atom in residue.get_unpacked_list():
                    elem = (getattr(atom, "element", "") or "").strip().upper()
                    aname = atom.get_name().strip().upper()
                    if elem in ("H", "D") or (not elem and aname.startswith("H")):
                        continue
                    heavy_names.add(atom.get_name().strip())
                ref_heavy_atoms[res_key] = frozenset(heavy_names)
    return bfactors, ref_ca_by_key, ref_heavy_atoms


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
    original_bfactors, ref_ca_by_key, ref_heavy_atoms = _capture_source_reference(src_pdb)
    if not ref_ca_by_key:
        raise RuntimeError(
            f"omm-relax input PDB contains no standard amino acid CA atoms: {os.path.basename(src_pdb)}"
        )
    deconcat_in, deconcat_tmp, reconcat_spec = _prepare_deconcat_pdb(src_pdb)
    work_in, heavy_tmp = _strip_hydrogens_if_present(deconcat_in)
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
        "ref_heavy_atoms": ref_heavy_atoms,
        "work_in": work_in,
        "deconcat_tmp": deconcat_tmp,
        "heavy_tmp": heavy_tmp,
        "faspr_tmp": None,
        "reconcat_spec": reconcat_spec,
        "work_out": work_out,
        "abort_token": abort_token,
    }


def _align_restore_and_clean_single_pass(
    work_out: str,
    ref_ca_by_key: dict[tuple[str, Any], Any],
    bfactors: dict[tuple[str, Any], float],
    *,
    ref_heavy_atoms: dict[tuple[str, Any], frozenset[str]] | None = None,
) -> None:
    """Validate finite coordinates & residue/atom completeness, canonicalize N-term H->H1, align CA, restore B-factors, and clean."""
    from Bio.PDB import PDBIO, PDBParser, Polypeptide, Superimposer

    if not ref_ca_by_key:
        raise RuntimeError("Source reference has no standard amino acid CA atoms")

    structure = PDBParser(QUIET=True).get_structure("relaxed", work_out)
    _canonicalize_nterm_hydrogens_in_structure(structure)

    align_ca_by_key: dict[tuple[str, Any], Any] = {}
    actual_heavy_by_res: dict[tuple[str, Any], set[str]] = {}
    all_unpacked_atoms: list[Any] = []

    for model in structure:
        for chain in model:
            for residue in chain:
                res_key = (chain.id, residue.id)
                is_std_aa = Polypeptide.is_aa(residue, standard=True)
                res_atoms = residue.get_unpacked_list()
                heavy_names = actual_heavy_by_res.setdefault(res_key, set()) if is_std_aa else None
                for atom in res_atoms:
                    all_unpacked_atoms.append(atom)
                    c = atom.coord
                    cx, cy, cz = float(c[0]), float(c[1]), float(c[2])
                    if not (math.isfinite(cx) and math.isfinite(cy) and math.isfinite(cz)):
                        raise RuntimeError(
                            f"omm-relax produced non-finite coordinate on {chain.id}:{residue.id[1]}:{atom.get_name()} "
                            f"(altloc={atom.get_altloc()!r})"
                        )
                    if heavy_names is not None:
                        elem = (getattr(atom, "element", "") or "").strip().upper()
                        aname = atom.get_name().strip().upper()
                        if not (elem in ("H", "D") or (not elem and aname.startswith("H"))):
                            heavy_names.add(atom.get_name().strip())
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

    if ref_heavy_atoms is not None:
        missing_heavy: list[tuple[str, Any, str]] = []
        for res_key, expected_names in ref_heavy_atoms.items():
            missing_names = expected_names - actual_heavy_by_res.get(res_key, set())
            for aname in sorted(missing_names):
                missing_heavy.append((res_key[0], res_key[1], aname))
        if missing_heavy:
            raise RuntimeError(
                f"omm-relax output missing {len(missing_heavy)} source heavy atom(s) "
                f"(e.g. {missing_heavy[:5]})"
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
    if not any(line.startswith(("ATOM  ", "HETATM")) for line in cleaned_lines):
        raise RuntimeError("omm-relax cleaned output contains no ATOM/HETATM records")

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
        ref_heavy_atoms=item.get("ref_heavy_atoms"),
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
    for key in ("faspr_tmp", "heavy_tmp", "deconcat_tmp", "work_out"):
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


def _run_faspr_repack(
    in_pdb: str,
    out_pdb: str,
    *,
    faspr_bin: str,
    faspr_dir: str,
    omm_binary_path: str,
    timeout: float,
    abort_check: Callable[[], bool] | None = None,
    abort_token: str | None = None,
) -> float:
    """Run mandatory ``FASPR`` side-chain repacking before ``omm-relax`` GPU minimization."""
    if abort_check is not None and abort_check():
        raise _OmmWorkerAbortedError("FASPR repack aborted before launch")

    t0 = time.monotonic()
    bin_key = os.path.abspath(omm_binary_path)
    owner_key = abort_token or f"faspr:{uuid.uuid4().hex}"
    cmd = [faspr_bin, "-i", os.path.abspath(in_pdb), "-o", os.path.abspath(out_pdb)]
    proc = subprocess.Popen(
        cmd,
        cwd=faspr_dir,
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
            raise _OmmWorkerAbortedError("FASPR repack aborted during launch")
        try:
            stdout_text, stderr_text = proc.communicate(timeout=timeout)
        except subprocess.TimeoutExpired as exc:
            _terminate_and_reap_proc(proc)
            raise TimeoutError(
                f"FASPR side-chain repacking timed out after {timeout}s on {os.path.basename(in_pdb)}"
            ) from exc
    finally:
        with _ACTIVE_ONESHOT_LOCK:
            entry = _ACTIVE_ONESHOT_PROCS.get(owner_key)
            if entry is not None:
                entry[1].discard(proc)
                if not entry[1]:
                    _ACTIVE_ONESHOT_PROCS.pop(owner_key, None)
        _terminate_and_reap_proc(proc)

    if abort_check is not None and abort_check():
        raise _OmmWorkerAbortedError("FASPR repack aborted")
    if proc.returncode != 0:
        detail = (stderr_text or stdout_text or "").strip()
        if len(detail) > 600:
            detail = detail[-600:]
        raise RuntimeError(
            f"FASPR ({faspr_bin}) exited with code {proc.returncode} on "
            f"{os.path.basename(in_pdb)}: {detail or 'no output'}"
        )
    if not os.path.isfile(out_pdb) or os.path.getsize(out_pdb) == 0:
        raise RuntimeError(
            f"FASPR ({faspr_bin}) produced empty output for {os.path.basename(in_pdb)}"
        )
    return time.monotonic() - t0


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
    _trim_cuda_async_mempool_before_gpu_subprocess()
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
            _trim_cuda_async_mempool_before_gpu_subprocess()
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
        _trim_cuda_async_mempool_before_gpu_subprocess()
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

    def shutdown_if_idle(self) -> bool:
        """Gracefully terminate this persistent daemon only when idle (non-blocking)."""
        if not self._lock.acquire(blocking=False):
            return False
        try:
            with self._proc_lock:
                if (
                    self._current_owner_token is not None
                    or self._proc is None
                    or self._proc.poll() is not None
                ):
                    return False
            self._cleanup_process(graceful=True)
            return True
        finally:
            self._lock.release()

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


def shutdown_idle_omm_relax_workers() -> int:
    """Gracefully terminate idle persistent ``omm-relax`` daemons to reclaim GPU VRAM."""
    with _OMM_WORKERS_LOCK:
        workers = list(_OMM_WORKERS.values())
    stopped = 0
    for worker in workers:
        try:
            if worker.shutdown_if_idle():
                stopped += 1
        except Exception:
            continue
    return stopped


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
    faspr_path: str | None = None,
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
    """Relax a single PDB structure using ``FASPR`` side-chain repacking + CUDA ``omm-relax``.

    ``FASPR`` side-chain repacking is an essential stage of the ``omm-cuda`` pathway;
    never skips ``FASPR`` and never falls back to ``tmol``, ``openmm``, or ``pyrosetta``.
    """
    if _abort_check is not None and _abort_check():
        raise _OmmWorkerAbortedError("omm-relax aborted before start")
    resolved_faspr_bin, resolved_faspr_dir = _resolve_cached_faspr_binary(faspr_path)
    resolved_bin = _resolve_cached_omm_relax_binary(binary_path)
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
                faspr_path=resolved_faspr_bin,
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
            raise _OmmWorkerAbortedError("omm-relax aborted before FASPR repack")

        dst_dir = os.path.dirname(dst_pdb) or "."
        with tempfile.NamedTemporaryFile(
            dir=dst_dir, prefix=".omm_faspr_", suffix=".pdb", delete=False
        ) as tf_faspr:
            faspr_tmp = tf_faspr.name
        item["faspr_tmp"] = faspr_tmp

        faspr_seconds = _run_faspr_repack(
            item["work_in"],
            faspr_tmp,
            faspr_bin=resolved_faspr_bin,
            faspr_dir=resolved_faspr_dir,
            omm_binary_path=resolved_bin,
            timeout=resolved_timeout,
            abort_check=_abort_check,
            abort_token=_abort_token,
        )
        item["work_in"] = faspr_tmp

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
        meta["faspr_seconds"] = round(faspr_seconds, 6)
        meta["faspr_binary"] = resolved_faspr_bin
        meta["total_seconds"] = round(time.monotonic() - t0, 6)
        meta["binary_path"] = resolved_bin
        if isinstance(perf_report, dict):
            perf_report.update(meta)
        _vprint(
            f"[omm-cuda-Relax] Relaxed {item['basename']} in {meta['total_seconds']:.3f}s "
            f"(faspr={faspr_seconds:.3f}s, mode={meta.get('mode')})"
        )
        return meta
    finally:
        _cleanup_omm_relax_item(item)


def omm_relax_batch(
    pdb_pairs: Iterable[tuple[str, str]],
    *,
    binary_path: str | None = None,
    faspr_path: str | None = None,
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
    """Relax a batch of ``(input_pdb, output_pdb)`` structures with ``FASPR`` + warm ``omm-relax`` daemon.

    When called inside an active ``AsyncTmolRelaxScope``, dispatches ``omm-cuda``
    relaxation (followed by optional batched ``tmol`` scoring) asynchronously so
    monomer AF2 validation overlaps in parallel. Never skips ``FASPR`` and never
    falls back to ``tmol``, ``openmm``, or ``pyrosetta``.
    """
    pairs = [(os.path.abspath(src), os.path.abspath(dst)) for src, dst in pdb_pairs]
    if not pairs:
        return []
    if _abort_check is not None and _abort_check():
        raise _OmmWorkerAbortedError("omm-relax batch aborted before start")
    resolved_faspr_bin, _resolved_faspr_dir = _resolve_cached_faspr_binary(faspr_path)
    resolved_bin = _resolve_cached_omm_relax_binary(binary_path)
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
                faspr_path=resolved_faspr_bin,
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
                faspr_path=resolved_faspr_bin,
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
