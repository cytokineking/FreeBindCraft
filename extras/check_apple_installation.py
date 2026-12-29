#!/usr/bin/env python3
"""Verify Apple Silicon MetalJAX 0.11.9+fbc8 installation, kernels, memory policy, and PDL1 benchmark.

This uses an existing published design, not a newly generated candidate. Run:
JAX_PLATFORMS=metal .venv-metaljax/bin/python extras/check_apple_installation.py
"""
from __future__ import annotations

from collections.abc import Mapping
import hashlib
import importlib.util
import json
import logging
import os
from pathlib import Path
import sys
from typing import Any
import zipfile

ROOT = Path(__file__).resolve().parents[1]

_TRUE_ENV_VALUES = frozenset({"1", "true", "yes", "on"})
_FALSE_ENV_VALUES = frozenset({"0", "false", "no", "off"})
_GRAPH_PRUNING_KEYS = frozenset({
    "fast_opm",
    "skip_dead_dropout",
    "extra_msa_skip",
    "msacol_nseq1_collapse",
    "sm_hoist_ipa_bias",
    "sm_final_iter_sc",
    "skip_dead_prng",
    "template_zero_skip",
})
_PRESSURE_LABELS = {1: "normal", 2: "warning", 4: "critical"}


def _parse_caps_int(caps: int | str | None) -> int:
    if caps is None or isinstance(caps, bool):
        return 0
    if isinstance(caps, int):
        return int(caps)
    raw = str(caps).strip().lower()
    if not raw:
        return 0
    return int(raw, 16) if raw.startswith("0x") or any(ch in "abcdef" for ch in raw) else int(raw, 0)


def _load_stdlib_helper(mod_name: str, rel_path: str, repo_root: Path | None = None) -> Any | None:
    root = ROOT if repo_root is None else Path(repo_root)
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    try:
        import bindcraft_stdlib

        return bindcraft_stdlib.load_stdlib_module(mod_name, rel_path, repo_root=root)
    except Exception:
        return None


def load_metaljax_release_manifest(repo_root: Path | None = None) -> dict[str, Any]:
    """Load ``installation/metaljax/release.json`` from the repository root."""
    root = ROOT if repo_root is None else Path(repo_root)
    manifest_path = root / "installation" / "metaljax" / "release.json"
    return json.loads(manifest_path.read_text(encoding="utf-8"))


def decode_metal_caps(caps: int | str | None, *, environ: Mapping[str, str] | None = None) -> dict[str, Any]:
    """Decode the MetalJAX capability bitmask (including ``0x3ff`` + native full-trunk bits) and effective Flash backend."""
    env = os.environ if environ is None else environ
    c = _parse_caps_int(caps)
    raw_sg = str(env.get("FREEBINDCRAFT_METAL_SIMDGROUP_FLASH", "")).strip().lower()
    sg_opt_in = raw_sg in _TRUE_ENV_VALUES or env.get("METALJAX_FORCE_SIMDGROUP_FLASH") == "1"
    raw_fk = str(env.get("FREEBINDCRAFT_METAL_FAST_KERNELS", "")).strip().lower()
    raw_fa = str(env.get("FREEBINDCRAFT_METAL_FLASH_ATTN", "")).strip().lower()
    enabled_by_env = (raw_fk not in _FALSE_ENV_VALUES) and (raw_fa not in _FALSE_ENV_VALUES)

    nax_flash = (c & 0x12) == 0x12
    r2_nax = (c & 0x1A) == 0x1A
    simdgroup_flash = (c & 0x30) == 0x30
    sg_effective = simdgroup_flash and sg_opt_in
    if not enabled_by_env:
        effective_flash_backend = "none"
    elif nax_flash:
        effective_flash_backend = "nax"
    elif sg_effective:
        effective_flash_backend = "simdgroup"
    else:
        effective_flash_backend = "none"

    return {
        "caps": c,
        "caps_hex": hex(c),
        "fbc_kernels": bool(c & 0x01),
        "nax_bit": bool(c & 0x02),
        "r2_portable": bool(c & 0x04),
        "r2_nax_bit": bool(c & 0x08),
        "flash_v2_bit": bool(c & 0x10),
        "simdgroup_bit": bool(c & 0x20),
        "o2_dbias": bool(c & 0x40),
        "native_batched_ffi": bool(c & 0x80),
        "super_kernels": bool(c & 0x100),
        "wave5_kernels": bool(c & 0x200),
        "native_trunk_t0": bool(c & 0x4000),
        "native_trunk_grad": bool(c & 0x8000),
        "native_full_trunk": bool(c & (0x4000 | 0x8000)),
        "nax_flash": nax_flash,
        "r2_nax": r2_nax,
        "simdgroup_flash": simdgroup_flash,
        "simdgroup_opt_in": sg_opt_in,
        "flash_attn": nax_flash or sg_effective,
        "flash_qkvg": r2_nax or sg_effective,
        "effective_flash_backend": effective_flash_backend,
    }


def verify_metaljax_release(
    plugin_info: Mapping[str, Any],
    release_manifest: Mapping[str, Any],
) -> dict[str, Any]:
    """Verify installed ``metaljax`` version and native dylib SHA-256 digests against ``release.json``.

    Emits a graceful warning (``status="warning_legacy_fbc7"`` or ``"warning_legacy_fbc5"``,
    ``ok=True``) for older ``0.11.9+fbc7`` / ``0.11.9+fbc5`` installs so existing environments
    remain diagnosable without failing hard.
    """
    expected_version = str(release_manifest.get("version") or "")
    expected_plugin_sha = str(release_manifest.get("plugin_sha256") or "").lower() or None
    expected_mlx_sha = str(release_manifest.get("mlx_runtime_sha256") or "").lower() or None

    actual_version = str(plugin_info.get("version") or "unknown")
    actual_plugin_raw = plugin_info.get("sha256") or plugin_info.get("dylib_sha256")
    actual_plugin_sha = str(actual_plugin_raw).lower() if actual_plugin_raw else None
    actual_mlx_raw = plugin_info.get("mlx_sha256")
    actual_mlx_sha = str(actual_mlx_raw).lower() if actual_mlx_raw else None

    plugin_match = (
        (actual_plugin_sha == expected_plugin_sha)
        if (actual_plugin_sha is not None and expected_plugin_sha is not None)
        else None
    )
    mlx_match = (
        (actual_mlx_sha == expected_mlx_sha)
        if (actual_mlx_sha is not None and expected_mlx_sha is not None)
        else None
    )

    warnings_out: list[str] = []
    errors_out: list[str] = []
    actual_lower = actual_version.lower()
    legacy_fbc5 = "+fbc5" in actual_lower or actual_lower.endswith("fbc5")
    legacy_fbc7 = "+fbc7" in actual_lower or actual_lower.endswith("fbc7")

    if legacy_fbc5:
        warnings_out.append(
            f"Legacy metaljax {actual_version} detected (expected {expected_version}); "
            "fbc7/fbc8 capabilities are unavailable. Re-run bash install_apple_silicon.sh to upgrade."
        )
        if plugin_match is False:
            warnings_out.append(
                f"libmetal_pjrt_native.dylib sha256 differs from {expected_version} release manifest (expected for legacy fbc5)."
            )
        if mlx_match is False:
            warnings_out.append(
                f"libmlx_metaljax.dylib sha256 differs from {expected_version} release manifest (expected for legacy fbc5)."
            )
        return {
            "ok": True,
            "status": "warning_legacy_fbc5",
            "expected_version": expected_version,
            "actual_version": actual_version,
            "expected_plugin_sha256": expected_plugin_sha,
            "actual_plugin_sha256": actual_plugin_sha,
            "plugin_sha256_match": plugin_match,
            "expected_mlx_sha256": expected_mlx_sha,
            "actual_mlx_sha256": actual_mlx_sha,
            "mlx_sha256_match": mlx_match,
            "legacy_fbc5": True,
            "legacy_fbc7": False,
            "warnings": warnings_out,
            "errors": errors_out,
        }

    if legacy_fbc7 and expected_version != actual_version:
        warnings_out.append(
            f"Legacy metaljax {actual_version} detected (expected {expected_version}); "
            "native full-trunk ariax-formers Metal acceleration (caps >= 0x4000) is unavailable, "
            "falling back to the fbc7 T=4 stack. Re-run bash install_apple_silicon.sh to upgrade."
        )
        if plugin_match is False:
            warnings_out.append(
                f"libmetal_pjrt_native.dylib sha256 differs from {expected_version} release manifest (expected for legacy fbc7)."
            )
        if mlx_match is False:
            warnings_out.append(
                f"libmlx_metaljax.dylib sha256 differs from {expected_version} release manifest (expected for legacy fbc7)."
            )
        return {
            "ok": True,
            "status": "warning_legacy_fbc7",
            "expected_version": expected_version,
            "actual_version": actual_version,
            "expected_plugin_sha256": expected_plugin_sha,
            "actual_plugin_sha256": actual_plugin_sha,
            "plugin_sha256_match": plugin_match,
            "expected_mlx_sha256": expected_mlx_sha,
            "actual_mlx_sha256": actual_mlx_sha,
            "mlx_sha256_match": mlx_match,
            "legacy_fbc5": False,
            "legacy_fbc7": True,
            "warnings": warnings_out,
            "errors": errors_out,
        }

    if actual_version != expected_version:
        errors_out.append(f"metaljax version mismatch: installed={actual_version!r}, expected={expected_version!r}")
    if expected_plugin_sha is not None and plugin_match is False:
        errors_out.append(
            f"libmetal_pjrt_native.dylib sha256 mismatch: installed={actual_plugin_sha}, expected={expected_plugin_sha}"
        )
    if expected_mlx_sha is not None and mlx_match is False:
        errors_out.append(
            f"libmlx_metaljax.dylib sha256 mismatch: installed={actual_mlx_sha}, expected={expected_mlx_sha}"
        )

    incomplete = (
        (expected_plugin_sha is not None and plugin_match is None)
        or (expected_mlx_sha is not None and mlx_match is None)
    )
    if incomplete and not errors_out:
        if expected_plugin_sha is not None and plugin_match is None:
            warnings_out.append("libmetal_pjrt_native.dylib sha256 unavailable (plugin not loaded or path missing).")
        if expected_mlx_sha is not None and mlx_match is None:
            warnings_out.append("libmlx_metaljax.dylib sha256 unavailable (MLX dylib not found).")
        status = "incomplete"
        ok = False
    elif errors_out:
        status = "mismatch"
        ok = False
    else:
        status = "ok"
        ok = True

    return {
        "ok": ok,
        "status": status,
        "expected_version": expected_version,
        "actual_version": actual_version,
        "expected_plugin_sha256": expected_plugin_sha,
        "actual_plugin_sha256": actual_plugin_sha,
        "plugin_sha256_match": plugin_match,
        "expected_mlx_sha256": expected_mlx_sha,
        "actual_mlx_sha256": actual_mlx_sha,
        "mlx_sha256_match": mlx_match,
        "legacy_fbc5": False,
        "legacy_fbc7": False,
        "warnings": warnings_out,
        "errors": errors_out,
    }


def _file_sha256(path: Path) -> str | None:
    if not path.is_file():
        return None
    hasher = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def verify_colabdesign_metal_patch(
    repo_root: Path = ROOT,
    *,
    colabdesign_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Verify installed ``colabdesign-metal`` patch files against ``manifest.json`` SHA-256 digests.

    Pure stdlib (never imports ``colabdesign`` or ``jax``). Checks
    ``af/metal_execution_policy.py`` and every other target listed in
    ``installation/colabdesign-metal/manifest.json``.
    """
    remedy = (
        "Re-run `bash install_apple_silicon.sh` (or `python installation/apply_colabdesign_metal.py`) "
        "to upgrade existing fbc5 colabdesign-metal policy files."
    )
    manifest_path = Path(repo_root) / "installation" / "colabdesign-metal" / "manifest.json"
    if not manifest_path.is_file():
        return {
            "ok": False,
            "status": "missing_manifest",
            "package_dir": None,
            "source_commit": None,
            "files": {},
            "policy_file": "af/metal_execution_policy.py",
            "policy_sha256_match": None,
            "warnings": [],
            "errors": [f"Missing colabdesign-metal manifest: {manifest_path}"],
        }
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest_files = manifest.get("files") or {}
    previous_revisions = manifest.get("previous_revisions") or []

    package: Path | None = None
    if colabdesign_dir is not None:
        package = Path(colabdesign_dir)
    else:
        try:
            spec = importlib.util.find_spec("colabdesign")
        except (ImportError, ValueError):
            spec = None
        if spec is not None:
            if spec.submodule_search_locations:
                package = Path(next(iter(spec.submodule_search_locations)))
            elif spec.origin:
                package = Path(spec.origin).resolve().parent

    if package is None or not package.is_dir():
        return {
            "ok": False,
            "status": "missing_package",
            "package_dir": str(package) if package is not None else None,
            "source_commit": manifest.get("source_commit"),
            "files": {},
            "policy_file": "af/metal_execution_policy.py",
            "policy_sha256_match": None,
            "warnings": [],
            "errors": [f"ColabDesign package not found in active environment. {remedy}"],
        }

    file_results: dict[str, dict[str, Any]] = {}
    errors_out: list[str] = []
    warnings_out: list[str] = []
    missing_any = False
    mismatch_any = False

    for rel_path, meta in sorted(manifest_files.items()):
        expected_sha = str((meta or {}).get("after") or "").strip().lower() or None
        target = package / rel_path
        actual_sha = _file_sha256(target)
        exists = actual_sha is not None
        matched = (actual_sha == expected_sha) if (exists and expected_sha is not None) else False if expected_sha is not None else None
        stale_prev = False
        if exists and expected_sha is not None and not matched:
            for prev in previous_revisions:
                prev_sha = str(((prev or {}).get("files") or {}).get(rel_path) or "").strip().lower()
                if prev_sha and actual_sha == prev_sha:
                    stale_prev = True
                    break
        file_results[rel_path] = {
            "exists": exists,
            "expected_sha256": expected_sha,
            "actual_sha256": actual_sha,
            "match": matched,
            "stale_previous_revision": stale_prev,
        }
        if not exists:
            missing_any = True
            errors_out.append(f"Installed colabdesign/{rel_path} is missing. {remedy}")
        elif expected_sha is not None and not matched:
            mismatch_any = True
            label = "stale previous revision" if stale_prev else "SHA-256 mismatch"
            errors_out.append(
                f"Installed colabdesign/{rel_path} {label}: "
                f"installed={actual_sha}, expected={expected_sha}. {remedy}"
            )

    if mismatch_any:
        status = "mismatch"
    elif missing_any:
        status = "missing_files"
    else:
        status = "ok"

    return {
        "ok": not errors_out,
        "status": status,
        "package_dir": str(package),
        "source_commit": manifest.get("source_commit"),
        "files": file_results,
        "policy_file": "af/metal_execution_policy.py",
        "policy_sha256_match": (file_results.get("af/metal_execution_policy.py") or {}).get("match"),
        "warnings": warnings_out,
        "errors": errors_out,
    }


def collect_apple_runtime_diagnostics(
    *,
    enabled_kernels: Mapping[str, Any] | None = None,
    plugin_info: Mapping[str, Any] | None = None,
    environ: Mapping[str, str] | None = None,
    repo_root: Path | None = None,
) -> dict[str, Any]:
    """Collect decoded Metal caps, active kernels/graph patches, memory policy, cbuf, and selftest-cache info."""
    env = os.environ if environ is None else environ
    caps_raw = (plugin_info or {}).get("caps") if plugin_info is not None else None
    decoded_caps = decode_metal_caps(caps_raw, environ=env)

    active_all = sorted(k for k, v in (enabled_kernels or {}).items() if v)
    pair_trans_nax_on = (
        ("transition" in active_all)
        and decoded_caps["super_kernels"]
        and str(env.get("FREEBINDCRAFT_METAL_PAIR_TRANS_NAX", "1")).strip().lower() not in _FALSE_ENV_VALUES
    )
    active_kernels = [
        ("pair_transition_nax" if (k == "transition" and pair_trans_nax_on) else k)
        for k in active_all
        if k not in _GRAPH_PRUNING_KEYS
    ]
    active_graph_patches = [k for k in active_all if k in _GRAPH_PRUNING_KEYS]

    mem_policy = _load_stdlib_helper(
        "_bindcraft_metal_memory_policy_check",
        os.path.join("functions", "metal_memory_policy.py"),
        repo_root=repo_root,
    )
    telem_mod = _load_stdlib_helper(
        "_bindcraft_telemetry_utils_check",
        os.path.join("functions", "telemetry_utils.py"),
        repo_root=repo_root,
    )

    memory: dict[str, Any] = {
        "budget_gib": None,
        "effective_ceiling_gib": None,
        "system_ceiling_gib": None,
        "phys_footprint_gib": None,
        "pressure_level": None,
        "macos_pageouts": None,
    }
    cbuf: dict[str, Any] = {
        "profile": env.get("FREEBINDCRAFT_METAL_CBUF_PROFILE") or None,
        "ops": env.get("MLX_MAX_OPS_PER_BUFFER") or None,
        "mb": env.get("MLX_MAX_MB_PER_BUFFER") or None,
        "source": (
            "env"
            if (str(env.get("MLX_MAX_OPS_PER_BUFFER", "")).strip() and str(env.get("MLX_MAX_MB_PER_BUFFER", "")).strip())
            else "default_profile"
        ),
    }
    selftest_cache: dict[str, Any] = {
        "enabled": str(env.get("FREEBINDCRAFT_METAL_NO_SELFTEST_CACHE", "")).strip().lower() not in _TRUE_ENV_VALUES,
        "dir": env.get("FREEBINDCRAFT_METAL_SELFTEST_CACHE_DIR") or None,
        "entry_count": None,
    }

    if mem_policy is not None:
        try:
            cbuf["profile"] = mem_policy.resolve_cbuf_profile(env=env, caps=decoded_caps["caps"])
            updates = mem_policy.resolve_cbuf_env(env=env, caps=decoded_caps["caps"])
            cbuf["ops"] = str(env.get("MLX_MAX_OPS_PER_BUFFER", "")).strip() or updates.get("MLX_MAX_OPS_PER_BUFFER")
            cbuf["mb"] = str(env.get("MLX_MAX_MB_PER_BUFFER", "")).strip() or updates.get("MLX_MAX_MB_PER_BUFFER")
            cbuf["source"] = "default_profile" if updates else "env"
        except Exception:
            pass
        try:
            decision = mem_policy.compute_memory_budget(env=env, include_cbuf_env=False, caps=decoded_caps["caps"])
            gib = float(1 << 30)
            memory["budget_gib"] = round(decision.budget_bytes / gib, 2)
            memory["effective_ceiling_gib"] = round(decision.effective_ceiling_bytes / gib, 2)
            memory["system_ceiling_gib"] = round(decision.system_ceiling_bytes / gib, 2)
            memory["pressure_level"] = int(decision.snapshot.pressure_level)
            if decision.self_footprint_bytes is not None:
                memory["phys_footprint_gib"] = round(decision.self_footprint_bytes / gib, 3)
        except Exception:
            pass
        try:
            enabled_st = bool(mem_policy.selftest_cache_enabled(env=env))
            cache_dir = Path(mem_policy.selftest_cache_dir(env=env))
            selftest_cache["enabled"] = enabled_st
            selftest_cache["dir"] = str(cache_dir)
            selftest_cache["entry_count"] = (
                sum(1 for _ in cache_dir.glob("*.json")) if cache_dir.is_dir() else 0
            )
        except Exception:
            pass

    if telem_mod is not None:
        try:
            snap = telem_mod.collect_metal_telemetry_snapshot(environ=env)
            if memory["phys_footprint_gib"] is None and snap.get("phys_footprint_gib") is not None:
                memory["phys_footprint_gib"] = snap["phys_footprint_gib"]
            if memory["pressure_level"] is None and snap.get("pressure_level") is not None:
                memory["pressure_level"] = snap["pressure_level"]
            memory["macos_pageouts"] = snap.get("macos_pageouts")
        except Exception:
            pass

    patch_check = verify_colabdesign_metal_patch(repo_root=ROOT if repo_root is None else Path(repo_root))

    return {
        "decoded_caps": decoded_caps,
        "active_kernels": active_kernels,
        "active_graph_patches": active_graph_patches,
        "memory": memory,
        "cbuf": cbuf,
        "selftest_cache": selftest_cache,
        "colabdesign_metal_patch": patch_check,
    }


def format_apple_diagnostics_summary(
    verification: Mapping[str, Any],
    diagnostics: Mapping[str, Any],
) -> str:
    """Format a concise human-readable verification and runtime diagnostics report."""
    dc = diagnostics.get("decoded_caps") or {}
    mem = diagnostics.get("memory") or {}
    cbuf = diagnostics.get("cbuf") or {}
    st = diagnostics.get("selftest_cache") or {}
    cdm = diagnostics.get("colabdesign_metal_patch") or {}
    p_lvl = mem.get("pressure_level")
    p_label = _PRESSURE_LABELS.get(p_lvl, "unknown") if p_lvl is not None else "unknown"
    lines = [
        f"MetalJAX release check: status={verification.get('status')} "
        f"(installed={verification.get('actual_version')}, expected={verification.get('expected_version')})",
        f"  libmetal_pjrt_native.dylib sha256 match: {verification.get('plugin_sha256_match')} ({verification.get('actual_plugin_sha256')})",
        f"  libmlx_metaljax.dylib sha256 match:      {verification.get('mlx_sha256_match')} ({verification.get('actual_mlx_sha256')})",
        f"  colabdesign-metal patch: status={cdm.get('status')} "
        f"policy_sha256_match={cdm.get('policy_sha256_match')}",
        f"  caps={dc.get('caps_hex')} flash_backend={dc.get('effective_flash_backend')} "
        f"o2_dbias={int(bool(dc.get('o2_dbias')))} native_batched_ffi={int(bool(dc.get('native_batched_ffi')))} "
        f"super_kernels={int(bool(dc.get('super_kernels')))} wave5_kernels={int(bool(dc.get('wave5_kernels')))} "
        f"native_full_trunk={int(bool(dc.get('native_full_trunk')))} "
        f"simdgroup_flash={int(bool(dc.get('simdgroup_flash')))} simdgroup_opt_in={int(bool(dc.get('simdgroup_opt_in')))}",
        f"  active kernels: {', '.join(diagnostics.get('active_kernels') or []) or 'none'}",
        f"  AF2 graph patches: {', '.join(diagnostics.get('active_graph_patches') or []) or 'none'}",
        f"  unified memory: budget={mem.get('budget_gib')} GiB, ceiling={mem.get('effective_ceiling_gib')} GiB, "
        f"phys_footprint={mem.get('phys_footprint_gib')} GiB, pressure={p_lvl} ({p_label}), pageouts={mem.get('macos_pageouts')}",
        f"  MLX cbuf cadence: {cbuf.get('ops')} ops / {cbuf.get('mb')} MiB (profile={cbuf.get('profile')}, source={cbuf.get('source')})",
        f"  selftest disk cache: {'enabled' if st.get('enabled') else 'disabled'} ({st.get('dir')}, entries={st.get('entry_count')})",
    ]
    for msg in verification.get("warnings") or ():
        lines.append(f"  WARNING: {msg}")
    for msg in cdm.get("warnings") or ():
        lines.append(f"  WARNING: {msg}")
    for msg in verification.get("errors") or ():
        lines.append(f"  ERROR: {msg}")
    for msg in cdm.get("errors") or ():
        lines.append(f"  ERROR: {msg}")
    return "\n".join(lines)


def main() -> int:
    sys.path.insert(0, str(ROOT))
    os.chdir(ROOT)
    os.environ.setdefault("JAX_PLATFORMS", "metal")
    os.environ["OPENMM_PLATFORM_ORDER"] = "OpenCL"
    os.environ["LIBCIFPP_DATA_DIR"] = str(ROOT / ".local/dssp/share/libcifpp")
    os.environ["FASPR_BIN"] = str(ROOT / ".local/src/FASPR/FASPR")
    os.environ["SC_RS_BIN"] = str(ROOT / ".local/src/sc-rs/target/release/sc")

    import jax
    import jax.numpy as jnp
    import haiku as hk
    from Bio.PDB import PDBParser, DSSP
    from functions import check_jax_gpu, calc_ss_percentage, score_interface, mpnn_gen_sequence, tmol_relax_subprocess
    from functions.metal_utils import enable_metal_fast_kernels, metal_plugin_identity
    from functions.pr_alternative_utils import openmm_relax

    logging.basicConfig(level=logging.WARNING)
    logging.getLogger("functions").setLevel(logging.DEBUG)
    enabled_kernels = check_jax_gpu() or {}
    plugin_info = metal_plugin_identity()
    enabled_kernels = enable_metal_fast_kernels() or enabled_kernels
    release_manifest = load_metaljax_release_manifest(ROOT)
    verification = verify_metaljax_release(plugin_info, release_manifest)
    diagnostics = collect_apple_runtime_diagnostics(
        enabled_kernels=enabled_kernels,
        plugin_info=plugin_info,
        repo_root=ROOT,
    )
    print(format_apple_diagnostics_summary(verification, diagnostics))
    if not verification["ok"]:
        print("MetalJAX release verification failed.", file=sys.stderr)
        return 1
    patch_check = diagnostics.get("colabdesign_metal_patch") or verify_colabdesign_metal_patch(ROOT)
    if not patch_check["ok"]:
        print(
            "ColabDesign Metal patch verification failed; re-run `bash install_apple_silicon.sh` "
            "(or `python installation/apply_colabdesign_metal.py`) to update stale/missing policy files.",
            file=sys.stderr,
        )
        return 1

    # Exercise AF2 forward + backward kernels (Attention, TriMul, Transition, LayerNorm) on a tiny graph.
    from colabdesign.af.alphafold.model import config as af_config, modules as af_modules

    _af_cfg = af_config.model_config("model_1_multimer")
    _af_gc = _af_cfg.model.global_config
    _af_gc.bfloat16 = True
    _af_gc.subbatch_size = None
    _af_gc.use_remat = False
    _af_gc.zero_init = False
    _af_ec = _af_cfg.model.embeddings_and_evoformer.evoformer
    _af_n = 32
    _af_pair = jax.random.normal(jax.random.PRNGKey(0), (_af_n, _af_n, 128), jnp.bfloat16)
    _af_mask = jnp.ones((_af_n, _af_n), jnp.float32)

    def _af_smoke_fn(p, pm):
        p = af_modules.TriangleMultiplication(_af_ec.triangle_multiplication_outgoing, _af_gc)(p, pm)
        p = af_modules.TriangleAttention(_af_ec.triangle_attention_starting_node, _af_gc)(p, pm)
        p = af_modules.Transition(_af_ec.pair_transition, _af_gc)(p, pm)
        return jnp.sum(p.astype(jnp.float32) ** 2)

    _af_t = hk.transform(_af_smoke_fn)
    _af_params = _af_t.init(jax.random.PRNGKey(1), _af_pair, _af_mask)
    _af_loss, _af_grad = jax.jit(
        jax.value_and_grad(lambda x: _af_t.apply(_af_params, jax.random.PRNGKey(2), x, _af_mask))
    )(_af_pair)
    _af_smoke_loss = float(_af_loss)
    assert (
        bool(jnp.isfinite(_af_loss))
        and _af_smoke_loss > 0.0
        and bool(jnp.all(jnp.isfinite(_af_grad)))
        and float(jnp.max(jnp.abs(_af_grad))) > 0.0
    ), ("AF2 kernel smoke failed", _af_smoke_loss)
    del _af_loss, _af_grad, _af_params, _af_pair, _af_mask

    folder = ROOT / "runs/native-validation"
    folder.mkdir(parents=True, exist_ok=True)
    pdb = str(folder / "reference.pdb")
    out = str(folder / "relaxed.pdb")
    with zipfile.ZipFile("performance_data/pdl1_miniprotein/PDL1-freebindcraft.zip") as archive:
        Path(pdb).write_bytes(archive.read("8_PDL1_l65_s321660_mpnn17_model1.pdb"))
    a = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
    a.update(dssp_path=str(ROOT / ".local/dssp/bin/mkdssp"), num_seqs=1, max_mpnn_sequences=1)
    dssp = DSSP(PDBParser(QUIET=True).get_structure("p", pdb)[0], pdb, dssp=a["dssp_path"])
    assert len(dssp) == 180, len(dssp)
    ss = calc_ss_percentage(pdb, a, "B")
    assert sum(ss[:3]) > 99
    perf: dict[str, Any] = {}
    plat = openmm_relax(pdb, out, override_platform_order=["OpenCL"], perf_report=perf)
    assert plat == "OpenCL" and perf["faspr_success"] and perf["post_faspr_min_platform"] == "OpenCL", perf
    metrics, aa, residues = score_interface(out, "B", use_pyrosetta=False)
    assert metrics["interface_nres"] > 0 and residues, metrics
    tmol_installed = importlib.util.find_spec("tmol") is not None
    tmol_perf = None
    tmol_metrics = None
    if tmol_installed:
        tmol_out = str(folder / "relaxed_tmol.pdb")
        tmol_perf = {}
        tmol_relax_subprocess(pdb, tmol_out, perf_report=tmol_perf)
        assert os.path.isfile(tmol_out) and not tmol_perf.get("used_fallback"), tmol_perf
        tmol_metrics, _, tmol_residues = score_interface(tmol_out, "B", backend="tmol")
        assert tmol_metrics["interface_nres"] > 0 and tmol_residues, tmol_metrics
        assert (
            tmol_metrics["interface_packstat"] is None
            and isinstance(tmol_metrics["interface_delta_unsat_hbonds"], int)
            and tmol_metrics["interface_delta_unsat_hbonds"] >= 0
        ), tmol_metrics
        assert tmol_metrics["binder_score"] < 0 and tmol_metrics["interface_dG"] < 0, tmol_metrics
    seqs = mpnn_gen_sequence(out, "B", residues, a)
    assert len(seqs["seq"]) == 1 and len(seqs["seq"][0].replace("/", "")) == 180
    report = dict(
        reference="Bundled benchmark complex, not the new design",
        metal_plugin=plugin_info,
        metal_plugin_caps=plugin_info["caps"],
        decoded_caps=diagnostics["decoded_caps"],
        release_verification=verification,
        colabdesign_metal_patch=patch_check,
        runtime_diagnostics=diagnostics,
        enabled_metal_kernels=sorted(enabled_kernels),
        af2_kernel_smoke_loss=_af_smoke_loss,
        dssp_residues=len(dssp),
        secondary_structure=ss[:3],
        relaxation=perf,
        interface=metrics,
        tmol_installed=tmol_installed,
        tmol_relaxation=tmol_perf,
        tmol_interface=tmol_metrics,
        mpnn_sequence=seqs["seq"][0][-65:],
    )
    (folder / "report.json").write_text(json.dumps(report, indent=2, default=float) + "\n")
    print(json.dumps(report, indent=2, default=float))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
