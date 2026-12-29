#!/usr/bin/env python3
"""Executable repository contract linter (pure Python standard library).

Replaces prose rules and stale documentation checklists with fast,
deterministic checks over code, JSON presets, dependency manifests, shell
scripts, and any remaining tracked Markdown files.
"""
from __future__ import annotations

import ast
import json
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import bindcraft_stdlib

HEAVY_MODULES = frozenset({
    "jax",
    "jaxlib",
    "torch",
    "tmol",
    "openmm",
    "pdbfixer",
    "pandas",
    "numpy",
    "pyrosetta",
    "colabdesign",
    "Bio",
    "scipy",
    "matplotlib",
    "freesasa",
    "seaborn",
})

STDLIB_ONLY_MODULES = (
    "bindcraft_stdlib.py",
    "functions/campaign_state.py",
    "functions/cuda_mempool.py",
    "functions/cuda_policy.py",
    "functions/design_workers.py",
    "functions/early_exit.py",
    "functions/contracts.py",
    "functions/metal_memory_policy.py",
    "functions/mol1_utils.py",
    "functions/pyrosetta_async.py",
    "functions/telemetry_utils.py",
    "functions/tpu_env.py",
    "functions/tpu_policy.py",
    "functions/xla_flags.py",
    "extras/rescore_accepted_with_mol1.py",
)

SEAM_LAZY_RUNTIME_MODULES = (
    "functions/xla_flags.py",
    "functions/runtime_lifecycle.py",
    "functions/design_loop.py",
    "functions/mpnn_patches.py",
    "functions/af2_loss_patches.py",
    "functions/af2_remat_policy.py",
    "functions/af2_weights_bf16.py",
    "functions/cuda_batched_val.py",
    "functions/cuda_policy.py",
    "functions/cuda_triattn_sm90.py",
    "functions/padding.py",
    "functions/af2_padding.py",
    "functions/af2_kernels_pallas.py",
    "functions/val_scan.py",
    "functions/relax_backends.py",
    "functions/ariax_formers_bridge.py",
    "functions/ariax_metal_bridge.py",
    "functions/ariax_tpu_bridge.py",
    "functions/metal_batched_val.py",
    "functions/metal_batched_design.py",
)

SEAM_FORBIDDEN_TOP_LEVEL_IMPORTS = frozenset({
    "jax",
    "haiku",
    "colabdesign",
    "cuequivariance_jax",
    "cuequivariance_ops_jax",
    "torch",
    "tmol",
    "triton",
    "colabfold_kernels",
    "ariax_formers",
})

SHELL_SCRIPTS = (
    "install_bindcraft.sh",
    "install_linux.sh",
    "install_apple_silicon.sh",
    "run_apple_silicon.sh",
    "docker-entrypoint.sh",
    "bindcraft.slurm",
    "installation/linux-activate.sh",
    "installation/linux-deactivate.sh",
    "extras/check_ulimit.sh",
    "extras/install_colabfold_af3.sh",
)

BUNDLED_BINARIES = (
    "functions/dssp",
    "functions/sc",
    "functions/FASPR",
    "functions/DAlphaBall.gcc",
)


def _load_module(name: str, rel_path: str):
    return bindcraft_stdlib.load_stdlib_module(name, rel_path, repo_root=ROOT)


def _tracked_files(pattern: str | None = None) -> list[Path]:
    cmd = ["git", "ls-files"]
    if pattern:
        cmd.append(pattern)
    try:
        out = subprocess.check_output(cmd, cwd=ROOT, text=True, stderr=subprocess.DEVNULL)
        return [ROOT / line for line in out.splitlines() if line.strip() and (ROOT / line).exists()]
    except Exception:
        paths: list[Path] = []
        skip = {
            ".git", ".claude", ".python", ".uv-cache", ".micromamba",
            ".metaljax-src", ".local", ".pytest_cache", "__pycache__",
            "runs", "remote_artifacts", "bindcraft_out", "inputs",
            "mosaic", "params",
        }
        for p in ROOT.rglob(pattern or "*"):
            rel_parts = p.relative_to(ROOT).parts
            if any(part in skip or part.startswith(".venv") for part in rel_parts):
                continue
            if p.is_file():
                paths.append(p)
        return sorted(paths)


def _github_heading_slugs(markdown_text: str) -> set[str]:
    slugs: set[str] = set()
    counts: dict[str, int] = {}
    in_code = False
    for line in markdown_text.splitlines():
        stripped = line.strip()
        if stripped.startswith("```"):
            in_code = not in_code
            continue
        if in_code:
            continue
        for m in re.finditer(r'<a\s+(?:name|id)=["\']([^"\']+)["\']', line):
            slugs.add(m.group(1))
        hm = re.match(r"^#{1,6}\s+(.+?)\s*#*$", line)
        if hm:
            raw = hm.group(1)
            raw = re.sub(r"`([^`]*)`", r"\1", raw)
            raw = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", raw)
            raw = re.sub(r"<[^>]+>", "", raw)
            raw = raw.strip().lower()
            slug = re.sub(r"[^\w\s-]", "", raw)
            slug = re.sub(r"\s+", "-", slug).strip("-")
            if slug:
                idx = counts.get(slug, 0)
                counts[slug] = idx + 1
                slugs.add(slug if idx == 0 else f"{slug}-{idx}")
    return slugs


def check_markdown_links_and_anchors(md_paths: list[Path] | None = None) -> list[str]:
    errors: list[str] = []
    root_resolved = ROOT.resolve()
    if md_paths is not None:
        md_files = list(md_paths)
    else:
        seen_md = {p.resolve(): p for p in _tracked_files("*.md")}
        for extra_file in ("README.md", "AGENTS.md", "CLAUDE.md", "THIRD_PARTY_LICENSES.md"):
            cand_file = ROOT / extra_file
            if cand_file.is_file():
                seen_md.setdefault(cand_file.resolve(), cand_file)
        for extra_dir in (ROOT / "docs", ROOT / "LICENSES", ROOT / "performance_data"):
            if extra_dir.is_dir():
                for candidate in sorted(extra_dir.glob("*.md")):
                    seen_md.setdefault(candidate.resolve(), candidate)
        md_files = sorted(seen_md.values())
    destinations: set[Path] = set()
    lexical_local: set[str] = set()
    slug_cache: dict[Path, set[str]] = {}
    md_link_re = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
    md_ref_def_re = re.compile(r"^[ ]{0,3}\[([^\]]+)\]:\s*<?([^\s>]+)>?")
    md_ref_use_re = re.compile(r"!?\[([^\]]*)\]\[([^\]]*)\]")
    html_attr_re = re.compile(r"""<(?:img|source)\b[^>]*\bsrc=["']([^"']+)["']|<a\b[^>]*\bhref=["']([^"']+)["']""", re.I)
    html_srcset_re = re.compile(r"""<(?:img|source)\b[^>]*\bsrcset=["']([^"']+)["']""", re.I)

    for md_path in md_files:
        text = md_path.read_text(encoding="utf-8")
        slug_cache[md_path.resolve()] = _github_heading_slugs(text)

    for md_path in md_files:
        text = md_path.read_text(encoding="utf-8")
        # Build a fenced-code-masked copy preserving line numbers for multiline HTML tags
        lines = text.splitlines(keepends=True)
        masked_lines: list[str] = []
        in_code = False
        for line in lines:
            if line.strip().startswith("```"):
                in_code = not in_code
                masked_lines.append("\n" if line.endswith("\n") else "")
                continue
            masked_lines.append(("\n" if line.endswith("\n") else "") if in_code else line)
        masked_text = "".join(masked_lines)

        entries: list[tuple[int, str]] = []
        ref_defs: dict[str, tuple[int, str]] = {}
        for lineno, line in enumerate(masked_lines, 1):
            rm = md_ref_def_re.match(line)
            if rm:
                ref_defs.setdefault(rm.group(1).strip().lower(), (lineno, rm.group(2).strip()))
            for m in md_link_re.finditer(line):
                entries.append((lineno, m.group(1).strip()))
        if ref_defs:
            used_labels: set[str] = set()
            for lineno, line in enumerate(masked_lines, 1):
                for um in md_ref_use_re.finditer(line):
                    label = (um.group(2) or um.group(1)).strip().lower()
                    if label in ref_defs and label not in used_labels:
                        used_labels.add(label)
                        entries.append(ref_defs[label])
        for hm in html_attr_re.finditer(masked_text):
            val = (hm.group(1) or hm.group(2) or "").strip()
            if val:
                lineno = masked_text.count("\n", 0, hm.start()) + 1
                entries.append((lineno, val))
        for sm in html_srcset_re.finditer(masked_text):
            lineno = masked_text.count("\n", 0, sm.start()) + 1
            for candidate in sm.group(1).split(","):
                url_tok = candidate.strip().split()[0] if candidate.strip() else ""
                if url_tok:
                    entries.append((lineno, url_tok))

        try:
            display = str(md_path.relative_to(ROOT))
        except ValueError:
            display = str(md_path)

        for lineno, target in entries:
            if not target or target.startswith(("http://", "https://", "mailto:")):
                continue
            path_part, _, anchor = target.partition("#")
            if path_part:
                # Normalize lexically before dereferencing symlinks so ignored symlinks
                # pointing outside ROOT cannot escape git check-ignore or repo checks.
                lexical = Path(os.path.normpath(str(md_path.parent.resolve() / path_part)))
                if not lexical.is_relative_to(root_resolved):
                    errors.append(
                        f"{display}:{lineno}: local link escapes repository root {target!r}"
                    )
                    continue
                lexical_local.add(str(lexical.relative_to(root_resolved)))
                resolved = lexical.resolve()
                if not resolved.is_relative_to(root_resolved):
                    errors.append(
                        f"{display}:{lineno}: local link resolves outside repository root {target!r}"
                    )
                    continue
                destinations.add(resolved)
                if not resolved.exists():
                    errors.append(
                        f"{display}:{lineno}: broken local link {target!r}"
                    )
                    continue
            else:
                resolved = md_path.resolve()
            if anchor and resolved.suffix.lower() == ".md":
                anchors = slug_cache.get(resolved)
                if anchors is None:
                    anchors = _github_heading_slugs(resolved.read_text(encoding="utf-8"))
                    slug_cache[resolved] = anchors
                if anchor not in anchors:
                    try:
                        target_display = str(resolved.relative_to(ROOT))
                    except ValueError:
                        target_display = str(resolved)
                    errors.append(
                        f"{display}:{lineno}: broken anchor #{anchor} in {target_display}"
                    )
    local = sorted(lexical_local)
    if local and (ROOT / ".git").exists():
        try:
            ignored = subprocess.run(
                ["git", "check-ignore", "-z", "--stdin"], cwd=ROOT,
                input="\0".join(local) + "\0", text=True, capture_output=True,
            )
            if ignored.returncode not in (0, 1):
                errors.append(f"git check-ignore failed: {ignored.stderr.strip()}")
            errors.extend(f"link to gitignored path: {p}" for p in ignored.stdout.split("\0") if p)
        except OSError:
            pass
    if md_paths is None:
        for directory in ("performance_data/figures", "performance_data/provenance/figures"):
            for pattern in ("*.png", "*.svg"):
                for figure in (ROOT / directory).rglob(pattern):
                    if figure.resolve() not in destinations:
                        errors.append(f"unreferenced figure: {figure.relative_to(ROOT)}")
    return errors


def check_telemetry_documentation() -> list[str]:
    from unittest.mock import patch

    telemetry = _load_module("_lint_telemetry", "functions/telemetry_utils.py")
    with patch.dict(os.environ):
        os.environ.pop("BINDCRAFT_TELEMETRY", None)
        if not telemetry.telemetry_enabled():
            return ["telemetry_enabled() must default to True"]
    obsolete = re.compile(r"enabled\s+(?:with|via)\s+`?BINDCRAFT_TELEMETRY=1", re.I)
    return [f"{p.relative_to(ROOT)}: telemetry is enabled by default"
            for p in _tracked_files("*.md") if obsolete.search(p.read_text(encoding="utf-8"))]


def check_code_doc_references(paths: list[Path] | None = None) -> list[str]:
    """Ensure local Markdown path references in code/scripts resolve to existing files."""
    errors: list[str] = []
    if paths is None:
        candidates = [
            p for p in _tracked_files()
            if (p.suffix in {".py", ".sh"} or p.name == "Dockerfile")
            and p.resolve() != Path(__file__).resolve()
            and (len(p.relative_to(ROOT).parts) == 0 or p.relative_to(ROOT).parts[0] != "tests")
        ]
    else:
        candidates = list(paths)

    md_ref_re = re.compile(r"(?<![A-Za-z0-9_/:.-])((?:[A-Za-z0-9_.-]+/)*[A-Za-z0-9_.-]+\.md)\b")
    url_prefix_re = re.compile(r"https?://\S*$")

    for path in candidates:
        text = path.read_text(encoding="utf-8", errors="ignore")
        for lineno, line in enumerate(text.splitlines(), 1):
            for m in md_ref_re.finditer(line):
                prefix = line[: m.start()]
                if url_prefix_re.search(prefix):
                    continue
                ref = m.group(1)
                if "*" in ref or "{" in ref:
                    continue
                if (ROOT / ref).is_file() or (path.parent / ref).is_file():
                    continue
                try:
                    display = str(path.relative_to(ROOT))
                except ValueError:
                    display = str(path)
                errors.append(f"{display}:{lineno}: broken local doc reference {ref!r}")
    return errors


def check_no_placeholder_urls() -> list[str]:
    errors: list[str] = []
    for path in _tracked_files():
        if path.suffix not in {".md", ".py", ".sh", ".json", ".txt", ".yml", ".yaml"}:
            continue
        if path.resolve() == Path(__file__).resolve():
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        if "github.com/your-repo" in text:
            errors.append(f"{path.relative_to(ROOT)}: contains placeholder URL 'github.com/your-repo'")
    return errors


def _top_level_imported_roots(tree: ast.AST) -> set[str]:
    roots: set[str] = set()
    for node in tree.body if isinstance(tree, ast.Module) else []:
        if isinstance(node, ast.Import):
            for alias in node.names:
                roots.add(alias.name.split(".", 1)[0])
        elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            roots.add(node.module.split(".", 1)[0])
    return roots


def _all_imported_roots(tree: ast.AST) -> set[str]:
    roots: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                roots.add(alias.name.split(".", 1)[0])
        elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            roots.add(node.module.split(".", 1)[0])
    return roots


def check_stdlib_coordinator_isolation() -> list[str]:
    errors: list[str] = []
    for rel in STDLIB_ONLY_MODULES:
        path = ROOT / rel
        if not path.is_file():
            errors.append(f"Missing required stdlib-only module: {rel}")
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        forbidden = sorted(_all_imported_roots(tree) & HEAVY_MODULES)
        if forbidden:
            errors.append(f"{rel}: imports heavy/GPU dependencies {forbidden}; must remain pure stdlib")
    return errors


def check_lazy_runtime_imports() -> list[str]:
    errors: list[str] = []

    tmol_utils = ROOT / "functions/tmol_utils.py"
    tree = ast.parse(tmol_utils.read_text(encoding="utf-8"), filename=str(tmol_utils))
    bad_top = sorted(_top_level_imported_roots(tree) & {"torch", "tmol"})
    if bad_top:
        errors.append(f"functions/tmol_utils.py: forbids top-level imports of {bad_top}")

    cuda_utils = ROOT / "functions/cuda_utils.py"
    if not cuda_utils.is_file():
        errors.append("functions/cuda_utils.py is missing")
    else:
        cu_tree = ast.parse(cuda_utils.read_text(encoding="utf-8"), filename=str(cuda_utils))
        bad_cu = sorted(
            _top_level_imported_roots(cu_tree)
            & {"cuequivariance_jax", "cuequivariance_ops_jax", "haiku", "colabdesign", "torch", "triton"}
        )
        if bad_cu:
            errors.append(f"functions/cuda_utils.py: forbids top-level imports of {bad_cu}")
    if not (ROOT / "tests/test_cuda_kernels.py").is_file():
        errors.append("tests/test_cuda_kernels.py is missing")

    for rel_path in SEAM_LAZY_RUNTIME_MODULES:
        seam_path = ROOT / rel_path
        if not seam_path.is_file():
            errors.append(f"{rel_path} is missing")
            continue
        seam_tree = ast.parse(seam_path.read_text(encoding="utf-8"), filename=str(seam_path))
        bad_seam = sorted(_top_level_imported_roots(seam_tree) & SEAM_FORBIDDEN_TOP_LEVEL_IMPORTS)
        if bad_seam:
            errors.append(f"{rel_path}: forbids top-level imports of {bad_seam}")

    # Ban importing lazy `pr` by value from pyrosetta_utils across functions/ and extras/
    for folder in ("functions", "extras"):
        for py_path in sorted((ROOT / folder).glob("*.py")):
            if py_path.name == "pyrosetta_utils.py":
                continue
            mod_tree = ast.parse(py_path.read_text(encoding="utf-8"), filename=str(py_path))
            for node in ast.walk(mod_tree):
                if isinstance(node, ast.ImportFrom) and node.module in {
                    "pyrosetta_utils",
                    "functions.pyrosetta_utils",
                }:
                    imported = {alias.name for alias in node.names}
                    if "pr" in imported:
                        errors.append(
                            f"{py_path.relative_to(ROOT)}:{node.lineno}: imports lazy 'pr' by value from "
                            f"{node.module}; call load_pyrosetta() instead"
                        )
    return errors


def _parse_req_pins(req_path: Path) -> tuple[dict[str, str], str | None, str | None]:
    pins: dict[str, str] = {}
    colab_sha: str | None = None
    metaljax_line: str | None = None
    for raw in req_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or line.startswith("--"):
            continue
        m_pin = re.match(r"^([A-Za-z0-9_.-]+)(?:\[[^\]]+\])?==([^\s]+)$", line)
        if m_pin:
            pins[m_pin.group(1).lower()] = m_pin.group(2)
        if line.startswith("colabdesign @ git+"):
            m_sha = re.search(r"@([0-9a-f]{40})$", line)
            if m_sha:
                colab_sha = m_sha.group(1)
        if line.startswith("metaljax @ "):
            metaljax_line = line
    return pins, colab_sha, metaljax_line


def check_dependency_and_manifest_parity() -> list[str]:
    errors: list[str] = []
    linux_req = ROOT / "installation/linux-cuda12-requirements.txt"
    tpu_req = ROOT / "installation/linux-tpu-requirements.txt"
    apple_req = ROOT / "installation/apple-silicon-requirements.txt"
    tmol_linux_req = ROOT / "installation/tmol-linux-cuda12-requirements.txt"
    tmol_cpu_req = ROOT / "installation/tmol-linux-cpu-requirements.txt"
    manifest = json.loads((ROOT / "installation/colabdesign-metal/manifest.json").read_text(encoding="utf-8"))
    release = json.loads((ROOT / "installation/metaljax/release.json").read_text(encoding="utf-8"))

    linux_pins, linux_colab_sha, _ = _parse_req_pins(linux_req)
    tpu_pins, tpu_colab_sha, _ = _parse_req_pins(tpu_req)
    apple_pins, apple_colab_sha, apple_metaljax_line = _parse_req_pins(apple_req)
    tmol_pins, _, _ = _parse_req_pins(tmol_linux_req)
    tmol_cpu_pins, _, _ = _parse_req_pins(tmol_cpu_req)

    manifest_sha = manifest.get("source_commit")
    if linux_colab_sha != manifest_sha:
        errors.append(
            f"ColabDesign commit mismatch: linux-cuda12-requirements.txt={linux_colab_sha} vs manifest.json={manifest_sha}"
        )
    if tpu_colab_sha != manifest_sha:
        errors.append(
            f"ColabDesign commit mismatch: linux-tpu-requirements.txt={tpu_colab_sha} vs manifest.json={manifest_sha}"
        )
    if apple_colab_sha != manifest_sha:
        errors.append(
            f"ColabDesign commit mismatch: apple-silicon-requirements.txt={apple_colab_sha} vs manifest.json={manifest_sha}"
        )
    if tpu_pins.get("jax") != linux_pins.get("jax") or tpu_pins.get("jaxlib") != linux_pins.get("jaxlib"):
        errors.append(
            f"TPU requirements jax/jaxlib ({tpu_pins.get('jax')}/{tpu_pins.get('jaxlib')}) "
            f"must match linux-cuda12-requirements.txt ({linux_pins.get('jax')}/{linux_pins.get('jaxlib')})"
        )
    if "libtpu" not in tpu_pins or "filelock" not in tpu_pins:
        errors.append("linux-tpu-requirements.txt must pin both libtpu and filelock")
    if tmol_cpu_pins.get("tmol") != tmol_pins.get("tmol"):
        errors.append(
            f"tmol-linux-cpu-requirements.txt tmol pin ({tmol_cpu_pins.get('tmol')}) "
            f"does not match tmol-linux-cuda12-requirements.txt ({tmol_pins.get('tmol')})"
        )

    cueq_pkgs = (
        "cuequivariance",
        "cuequivariance-jax",
        "cuequivariance-ops-cu12",
        "cuequivariance-ops-jax-cu12",
    )
    cueq_vers = {p: linux_pins.get(p) for p in cueq_pkgs}
    if any(v is None for v in cueq_vers.values()) or len(set(cueq_vers.values())) != 1:
        errors.append(
            f"linux-cuda12-requirements.txt cuEquivariance pins must all be present and match: {cueq_vers!r}"
        )
    if "filelock" not in linux_pins:
        errors.append("linux-cuda12-requirements.txt must pin filelock for bounded JAX XLA compilation cache")

    if apple_pins.get("jax") != release.get("jax") or apple_pins.get("jaxlib") != release.get("jaxlib"):
        errors.append(
            f"MetalJAX release.json jax/jaxlib ({release.get('jax')}/{release.get('jaxlib')}) "
            f"does not match apple-silicon-requirements.txt ({apple_pins.get('jax')}/{apple_pins.get('jaxlib')})"
        )
    expected_wheel_url = release["wheel"]["url"]
    expected_wheel_sha = release["wheel"]["sha256"]
    if not apple_metaljax_line or expected_wheel_url not in apple_metaljax_line or expected_wheel_sha not in apple_metaljax_line:
        errors.append("apple-silicon-requirements.txt metaljax wheel URL/sha256 does not match installation/metaljax/release.json")

    dockerfile_text = (ROOT / "Dockerfile").read_text(encoding="utf-8")
    m_cuda = re.search(r"FROM\s+nvidia/cuda:(\d+\.\d+)\.", dockerfile_text)
    cuda_mm = m_cuda.group(1) if m_cuda else None
    tmol_cuda_tk = tmol_pins.get("cuda-toolkit", "")
    if not cuda_mm or not tmol_cuda_tk.startswith(cuda_mm + "."):
        errors.append(f"CUDA version mismatch: Dockerfile={cuda_mm} vs tmol-linux-cuda12-requirements.txt cuda-toolkit={tmol_cuda_tk}")

    driver_mod = _load_module("_lint_check_linux_driver", "extras/check_linux_driver.py")
    min_driver_str = f"{driver_mod.MINIMUM_DRIVER[0]}.{driver_mod.MINIMUM_DRIVER[1]:02d}.{driver_mod.MINIMUM_DRIVER[2]:02d}"

    version_patterns = (
        (r"\bJAX\s+(\d+\.\d+\.\d+)\b", linux_pins.get("jax"), "JAX"),
        (r"\bNumPy\s+(\d+\.\d+\.\d+)\b", linux_pins.get("numpy"), "NumPy"),
        (r"\bFlax\s+(\d+\.\d+\.\d+)\b", linux_pins.get("flax"), "Flax"),
        (r"\bOpenMM\s+(\d+\.\d+\.\d+)\b", linux_pins.get("openmm"), "OpenMM"),
        (r"\bPyTorch\s+(\d+\.\d+\.\d+\+cu\d+)\b", tmol_pins.get("torch"), "PyTorch"),
        (r"`tmol`\s+(\d+\.\d+\.\d+)\b", tmol_pins.get("tmol"), "tmol"),
    )
    for md_path in _tracked_files("*.md"):
        if "performance_data" in md_path.parts:
            continue
        text = md_path.read_text(encoding="utf-8")
        for m in re.finditer(
            r"driver(?:\s+at\s+least\s+as\s+recent\s+as\s+|\s*(?:>=|≥)\s*|\s+)(?:\*\*|__|`)?(\d{3}\.\d{2}\.\d{2})",
            text,
            re.I,
        ):
            if m.group(1) != min_driver_str:
                errors.append(
                    f"{md_path.relative_to(ROOT)}: states driver {m.group(1)}, but extras/check_linux_driver.py requires {min_driver_str}"
                )
        for pat, expected, label in version_patterns:
            if not expected:
                continue
            for m in re.finditer(pat, text):
                if m.group(1) != expected:
                    errors.append(
                        f"{md_path.relative_to(ROOT)}: states {label} {m.group(1)}, but requirements pin {expected}"
                    )
    return errors


def _extract_assignments_from_stmts(stmts: list[ast.stmt]) -> dict[str, tuple[str, ...] | str]:
    found: dict[str, tuple[str, ...] | str] = {}
    for stmt in stmts:
        if isinstance(stmt, ast.Assign) and len(stmt.targets) == 1 and isinstance(stmt.targets[0], ast.Name):
            name = stmt.targets[0].id
            if isinstance(stmt.value, (ast.List, ast.Tuple)) and all(
                isinstance(elt, ast.Constant) and isinstance(elt.value, str) for elt in stmt.value.elts
            ):
                found[name] = tuple(elt.value for elt in stmt.value.elts)
            elif isinstance(stmt.value, ast.Constant) and isinstance(stmt.value.value, str):
                found[name] = stmt.value.value
    return found


def _extract_wizard_profiles_from_source(source: str, filename: str = "<wizard>") -> dict[str, dict[str, tuple[str, ...] | str]]:
    """Extract per-profile (peptide vs miniprotein) wizard menus and defaults."""
    tree = ast.parse(source, filename=filename)
    profiles: dict[str, dict[str, tuple[str, ...] | str]] = {"peptide": {}, "miniprotein": {}}
    for node in ast.walk(tree):
        if isinstance(node, ast.If) and isinstance(node.test, ast.Name) and node.test.id == "is_peptide":
            pep_assigns = _extract_assignments_from_stmts(node.body)
            mini_assigns = _extract_assignments_from_stmts(node.orelse)
            for key in ("filter_order", "default_filter_name", "adv_order", "default_adv_name"):
                if key in pep_assigns:
                    profiles["peptide"][key] = pep_assigns[key]
                if key in mini_assigns:
                    profiles["miniprotein"][key] = mini_assigns[key]
    return profiles


def _check_wizard_design_type_selector(source: str, wizard_rel: str) -> list[str]:
    """Verify wizard option '1. Miniprotein' / '2. Peptide' maps is_peptide == (dtype_choice.strip() == '2')."""
    errors: list[str] = []
    if "1. Miniprotein" not in source or "2. Peptide" not in source:
        errors.append(f"{wizard_rel}: missing expected '1. Miniprotein' / '2. Peptide' menu prompts")
    tree = ast.parse(source, filename=wizard_rel)
    valid_assign = False
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Assign)
            and len(node.targets) == 1
            and isinstance(node.targets[0], ast.Name)
            and node.targets[0].id == "is_peptide"
            and isinstance(node.value, ast.Compare)
            and len(node.value.ops) == 1
            and isinstance(node.value.ops[0], ast.Eq)
            and len(node.value.comparators) == 1
            and isinstance(node.value.comparators[0], ast.Constant)
            and node.value.comparators[0].value == "2"
            and isinstance(node.value.left, ast.Call)
            and isinstance(node.value.left.func, ast.Attribute)
            and node.value.left.func.attr == "strip"
            and isinstance(node.value.left.func.value, ast.Name)
            and node.value.left.func.value.id == "dtype_choice"
        ):
            valid_assign = True
            break
    if not valid_assign:
        errors.append(f"{wizard_rel}: expected is_peptide = (dtype_choice.strip() == '2')")
    return errors


def check_wizard_source_parity(wizard_rel: str, source: str, *, contracts=None) -> list[str]:
    """Validate one wizard source's design-type selector and per-profile menus against contracts and disk."""
    errors: list[str] = []
    if contracts is None:
        contracts = bindcraft_stdlib.load_contracts(repo_root=ROOT)
    errors.extend(_check_wizard_design_type_selector(source, wizard_rel))
    disk_filters = {p.stem for p in (ROOT / "settings_filters").glob("*.json")}
    disk_adv = {p.stem for p in (ROOT / "settings_advanced").glob("*.json")}

    extracted = _extract_wizard_profiles_from_source(source, filename=wizard_rel)
    expected_profiles = {
        "peptide": contracts.WIZARD_PEPTIDE_PROFILE,
        "miniprotein": contracts.WIZARD_MINIPROTEIN_PROFILE,
    }
    for profile_name, expected in expected_profiles.items():
        actual = extracted[profile_name]
        f_order = actual.get("filter_order")
        f_default = actual.get("default_filter_name")
        a_order = actual.get("adv_order")
        a_default = actual.get("default_adv_name")

        if f_order != expected.filter_presets:
            errors.append(
                f"{wizard_rel}: {profile_name} filter_order {f_order!r} != contracts.py {expected.filter_presets!r}"
            )
        elif isinstance(f_order, tuple):
            missing_f = set(f_order) - disk_filters
            if missing_f:
                errors.append(f"{wizard_rel}: {profile_name} references missing filter presets {sorted(missing_f)}")
        if f_default != expected.default_filter:
            errors.append(
                f"{wizard_rel}: {profile_name} default_filter_name {f_default!r} != contracts.py {expected.default_filter!r}"
            )

        if a_order != expected.advanced_presets:
            errors.append(
                f"{wizard_rel}: {profile_name} adv_order {a_order!r} != contracts.py {expected.advanced_presets!r}"
            )
        elif isinstance(a_order, tuple):
            missing_a = set(a_order) - disk_adv
            if missing_a:
                errors.append(f"{wizard_rel}: {profile_name} references missing advanced presets {sorted(missing_a)}")
        if a_default != expected.default_advanced:
            errors.append(
                f"{wizard_rel}: {profile_name} default_adv_name {a_default!r} != contracts.py {expected.default_advanced!r}"
            )
    return errors


def check_settings_json_and_wizard_parity() -> list[str]:
    errors: list[str] = []
    contracts = bindcraft_stdlib.load_contracts(repo_root=ROOT)

    for target_file in sorted((ROOT / "settings_target").glob("*.json")):
        data = json.loads(target_file.read_text(encoding="utf-8"))
        for err in contracts.validate_target_settings_dict(data, repo_root=ROOT):
            errors.append(f"{target_file.relative_to(ROOT)}: {err}")

    for filter_file in sorted((ROOT / "settings_filters").glob("*.json")):
        data = json.loads(filter_file.read_text(encoding="utf-8"))
        for err in contracts.validate_filter_json_dict(data):
            errors.append(f"{filter_file.relative_to(ROOT)}: {err}")
        if filter_file.name == "no_filters.json":
            active = contracts.extract_active_filters(data)
            if active:
                errors.append(f"{filter_file.relative_to(ROOT)}: expected 0 active filters, found {len(active)}")
        if filter_file.name == "default_filters.json":
            for k in ("1_n_InterfaceUnsatHbonds", "2_n_InterfaceUnsatHbonds", "Average_n_InterfaceUnsatHbonds"):
                spec = data.get(k, {})
                if spec.get("threshold") != 4 or spec.get("higher") is not False:
                    errors.append(f"default_filters.json: expected {k} threshold=4 higher=False, got {spec!r}")
        if filter_file.name in {
            "default_filters.json",
            "relaxed_filters.json",
            "peptide_filters.json",
            "peptide_relaxed_filters.json",
        }:
            spec = data.get("5_InterfaceUnsatHbondsPercentage", {})
            if spec.get("threshold") is not None or spec.get("higher") is not False:
                errors.append(
                    f"{filter_file.relative_to(ROOT)}: expected 5_InterfaceUnsatHbondsPercentage disabled with higher=False, got {spec!r}"
                )

    for adv_file in sorted((ROOT / "settings_advanced").glob("*.json")):
        data = json.loads(adv_file.read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            errors.append(f"{adv_file.relative_to(ROOT)}: must be a JSON object")
            continue
        if "trajectory_cache" in data and not isinstance(data["trajectory_cache"], bool):
            errors.append(f"{adv_file.relative_to(ROOT)}: trajectory_cache must be boolean")

    for wizard_rel in ("bindcraft.py", "docker_cli.py"):
        source = (ROOT / wizard_rel).read_text(encoding="utf-8")
        errors.extend(check_wizard_source_parity(wizard_rel, source, contracts=contracts))
    return errors


def check_contract_code_parity() -> list[str]:
    errors: list[str] = []
    contracts = bindcraft_stdlib.load_contracts(repo_root=ROOT)
    campaign_state = bindcraft_stdlib.load_campaign_state(repo_root=ROOT)
    design_workers = bindcraft_stdlib.load_design_workers(repo_root=ROOT)

    if tuple(campaign_state.CORE_LABELS) != contracts.CORE_LABELS:
        errors.append("functions/campaign_state.py CORE_LABELS differs from functions/contracts.py")
    if tuple(campaign_state.TRAJECTORY_FOLDERS) != contracts.TRAJECTORY_FOLDERS:
        errors.append("functions/campaign_state.py TRAJECTORY_FOLDERS differs from functions/contracts.py")
    if campaign_state.EXHAUSTION_STOP_REASONS != contracts.EXHAUSTION_STOP_REASONS:
        errors.append("functions/campaign_state.py EXHAUSTION_STOP_REASONS differs from functions/contracts.py")
    if campaign_state.VALID_WORKER_STOP_REASONS != contracts.VALID_WORKER_STOP_REASONS:
        errors.append("functions/campaign_state.py VALID_WORKER_STOP_REASONS differs from functions/contracts.py")

    contract_state_keys = set(contracts.CampaignStateRecord.__annotations__.keys())
    runtime_state_keys = set(campaign_state.CampaignState._default_state().keys())
    if contract_state_keys != runtime_state_keys:
        missing = sorted(runtime_state_keys - contract_state_keys)
        extra = sorted(contract_state_keys - runtime_state_keys)
        errors.append(
            f"CampaignStateRecord keys drift from CampaignState._default_state(): missing={missing}, extra={extra}"
        )

    dw_text = (ROOT / "functions/design_workers.py").read_text(encoding="utf-8")
    for ctrl in contracts.MULTI_GPU_CONTROLS:
        if ctrl.env_var not in dw_text:
            errors.append(f"functions/design_workers.py missing env var {ctrl.env_var}")
    if design_workers.MAXIMUM_WORKERS_PER_GPU != 8 or design_workers.DEFAULT_WORKERS_PER_GPU != 1:
        errors.append("functions/design_workers.py worker packing constants drifted from expected defaults (1, 8)")
    if tuple(design_workers.CUDA_UNCHUNKED_TIERS_GIB) != tuple(contracts.CUDA_UNCHUNKED_TIERS_GIB):
        errors.append("functions/design_workers.py CUDA_UNCHUNKED_TIERS_GIB drifted from functions/contracts.py")
    if (
        design_workers.DEFAULT_CUDA_GPU_MEMORY_CAP != contracts.DEFAULT_CUDA_GPU_MEMORY_CAP
        or design_workers.DEFAULT_METAL_GPU_MEMORY_CAP != contracts.DEFAULT_METAL_GPU_MEMORY_CAP
        or design_workers.MAX_METAL_GPU_MEMORY_CAP != contracts.MAX_METAL_GPU_MEMORY_CAP
    ):
        errors.append("functions/design_workers.py memory cap constants drifted from functions/contracts.py")

    # Verify pyrosetta_utils VALID_SCORING_BACKENDS via AST (no heavy imports)
    pr_tree = ast.parse((ROOT / "functions/pyrosetta_utils.py").read_text(encoding="utf-8"))
    for node in pr_tree.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "VALID_SCORING_BACKENDS" for t in node.targets
        ):
            val = ast.literal_eval(node.value)
            if tuple(val) != contracts.VALID_SCORING_BACKENDS:
                errors.append(
                    f"functions/pyrosetta_utils.py VALID_SCORING_BACKENDS={val!r} != contracts.py {contracts.VALID_SCORING_BACKENDS!r}"
                )

    alt_text = (ROOT / "functions/pr_alternative_utils.py").read_text(encoding="utf-8")
    for suffix in contracts.OPENMM_DEBUG_PDB_SUFFIXES:
        if suffix not in alt_text:
            errors.append(f"functions/pr_alternative_utils.py missing OpenMM debug suffix {suffix!r}")
    if 'HYDROPHOBIC_AA_SET = set("ACFGILMPVWY")' not in alt_text:
        errors.append("functions/pr_alternative_utils.py HYDROPHOBIC_AA_SET drifted from ACFGILMPVWY")
    return errors


def check_shell_scripts_syntax() -> list[str]:
    errors: list[str] = []
    for rel in SHELL_SCRIPTS:
        path = ROOT / rel
        if not path.is_file():
            errors.append(f"Missing shell script: {rel}")
            continue
        res = subprocess.run(["bash", "-n", str(path)], capture_output=True, text=True)
        if res.returncode != 0:
            errors.append(f"{rel}: bash -n syntax error: {res.stderr.strip()}")
    return errors


def check_bundled_binary_permissions() -> list[str]:
    """Ensure bundled native executables have +x in BOTH working tree and Git index."""
    errors: list[str] = []
    for rel in BUNDLED_BINARIES:
        path = ROOT / rel
        if not path.is_file():
            errors.append(f"Missing bundled binary: {rel}")
            continue
        if not (path.stat().st_mode & 0o100):
            errors.append(
                f"{rel}: missing working-tree execute bit (+x); chmod +x and commit"
            )

    # Also verify Git index modes directly so a local chmod or untracked removal cannot hide drift.
    in_git_repo = False
    try:
        subprocess.check_output(
            ["git", "rev-parse", "--is-inside-work-tree"],
            cwd=ROOT,
            text=True,
            stderr=subprocess.DEVNULL,
        )
        in_git_repo = True
    except Exception:
        in_git_repo = False

    if in_git_repo:
        out = subprocess.check_output(
            ["git", "ls-files", "-s", "--", *BUNDLED_BINARIES],
            cwd=ROOT,
            text=True,
            stderr=subprocess.DEVNULL,
        )
        index_modes: dict[str, str] = {}
        for line in out.splitlines():
            parts = line.split("\t", 1)
            if len(parts) != 2:
                continue
            mode = parts[0].split()[0]
            index_modes[parts[1]] = mode
        for rel in BUNDLED_BINARIES:
            mode = index_modes.get(rel)
            if mode is None:
                errors.append(f"{rel}: not tracked in Git index (expected mode 100755)")
            elif mode != "100755":
                errors.append(
                    f"{rel}: Git index mode is {mode} (expected 100755); run 'git update-index --chmod=+x {rel}'"
                )
    return errors


_FILTER_SPEC_IDENT_RE = re.compile(
    r"^(?:fs|filter_spec|filter_specs|active_filter|active_filters|specs)$"
)


def _annotation_is_any_or_any_container(ann: ast.AST | None) -> bool:
    if ann is None:
        return False
    if isinstance(ann, ast.Name) and ann.id == "Any":
        return True
    if isinstance(ann, ast.Attribute) and ann.attr == "Any":
        return True
    if isinstance(ann, ast.Subscript):
        base = ann.value
        base_name = base.id if isinstance(base, ast.Name) else (base.attr if isinstance(base, ast.Attribute) else "")
        if base_name in {"list", "List", "Sequence", "Iterable", "Collection", "set", "Set", "frozenset"}:
            return _annotation_is_any_or_any_container(ann.slice)
        if base_name in {"tuple", "Tuple"}:
            if isinstance(ann.slice, ast.Tuple) and ann.slice.elts:
                return _annotation_is_any_or_any_container(ann.slice.elts[0])
            return _annotation_is_any_or_any_container(ann.slice)
    return False


def check_no_duplicate_contract_tables(paths: list[Path] | None = None) -> list[str]:
    """Ensure extras scripts derive backends, MODEL_PREFIXES, CORE_LABELS, and FilterSpec types from contracts.py."""
    errors: list[str] = []
    contracts = bindcraft_stdlib.load_contracts(repo_root=ROOT)
    backend_set = set(contracts.VALID_SCORING_BACKENDS)
    model_prefix_set = set(contracts.MODEL_PREFIXES)
    core_labels_set = set(contracts.CORE_LABELS)

    target_paths = list(paths) if paths is not None else sorted((ROOT / "extras").glob("*.py"))

    for py_path in target_paths:
        tree = ast.parse(py_path.read_text(encoding="utf-8"), filename=str(py_path))
        try:
            display = str(py_path.relative_to(ROOT))
        except ValueError:
            display = str(py_path)

        for node in ast.walk(tree):
            # Catch literal backend tuples/lists/sets, MODEL_PREFIXES, or CORE_LABELS anywhere
            # (covers ast.Assign, ast.AnnAssign, inline add_argument(choices=...), etc.).
            if isinstance(node, (ast.List, ast.Tuple, ast.Set)):
                if all(isinstance(e, ast.Constant) and isinstance(e.value, str) for e in node.elts):
                    elts = {e.value for e in node.elts}
                    if len(node.elts) == len(backend_set) and elts == backend_set:
                        errors.append(
                            f"{display}:{node.lineno}: hardcodes scoring backend literal; derive from functions/contracts.py"
                        )
                    elif len(node.elts) == len(model_prefix_set) and elts == model_prefix_set:
                        errors.append(
                            f"{display}:{node.lineno}: hardcodes MODEL_PREFIXES literal; import from functions/contracts.py"
                        )
                    elif len(node.elts) >= 20 and elts.issubset(core_labels_set) and len(elts) >= len(core_labels_set) - 2:
                        errors.append(
                            f"{display}:{node.lineno}: hardcodes CORE_LABELS literal; import from functions/contracts.py"
                        )

            # Catch explicit CORE_LABELS assignment via either Assign or AnnAssign
            if isinstance(node, ast.Assign):
                for tgt in node.targets:
                    if isinstance(tgt, ast.Name) and tgt.id == "CORE_LABELS" and isinstance(node.value, (ast.List, ast.Tuple, ast.Set)):
                        errors.append(
                            f"{display}:{node.lineno}: hardcodes CORE_LABELS literal; import from functions/contracts.py"
                        )
            elif isinstance(node, ast.AnnAssign):
                if isinstance(node.target, ast.Name):
                    if node.target.id == "CORE_LABELS" and isinstance(node.value, (ast.List, ast.Tuple, ast.Set)):
                        errors.append(
                            f"{display}:{node.lineno}: hardcodes CORE_LABELS literal; import from functions/contracts.py"
                        )
                    if _FILTER_SPEC_IDENT_RE.match(node.target.id) and _annotation_is_any_or_any_container(node.annotation):
                        errors.append(
                            f"{display}:{node.lineno}: annotates {node.target.id!r} with Any; use FilterSpec or FilterSpecProtocol"
                        )

            # Catch Any-typed FilterSpec function parameters
            if isinstance(node, ast.arg):
                if _FILTER_SPEC_IDENT_RE.match(node.arg) and _annotation_is_any_or_any_container(node.annotation):
                    errors.append(
                        f"{display}:{node.lineno}: annotates parameter {node.arg!r} with Any; use FilterSpec or FilterSpecProtocol"
                    )
    return errors


def check_bindcraft_parser_ast_slice(src_text: str | None = None) -> list[str]:
    """Verify bindcraft.py CLI parser AST slice, registered choices/flags, and parsing behavior."""
    import argparse
    import contextlib
    import io
    from unittest.mock import patch

    errors: list[str] = []
    contracts = bindcraft_stdlib.load_contracts(repo_root=ROOT)
    src_path = ROOT / "bindcraft.py"
    source = src_text if src_text is not None else src_path.read_text(encoding="utf-8")
    try:
        tree = ast.parse(source, filename=str(src_path))
        start = next(
            i
            for i, node in enumerate(tree.body)
            if isinstance(node, ast.Assign)
            and any(isinstance(t, ast.Name) and t.id == "parser" for t in node.targets)
        )
        end = next(
            i
            for i, node in enumerate(tree.body[start:], start)
            if isinstance(node, ast.If)
            and isinstance(node.test, ast.Compare)
            and isinstance(node.test.left, ast.Attribute)
            and node.test.left.attr == "seed"
        )
        code = compile(
            ast.fix_missing_locations(ast.Module(body=tree.body[start:end], type_ignores=[])),
            str(src_path),
            "exec",
        )
        env = {
            "argparse": argparse,
        }
        with contextlib.redirect_stderr(io.StringIO()), patch.object(sys, "argv", ["bindcraft.py", "--backend", "tmol"]):
            exec(code, env)

        parser = env["parser"]
        option_actions = parser._option_string_actions

        # Verify registered choices against functions/contracts.py
        backend_action = option_actions.get("--backend")
        if backend_action is None or tuple(backend_action.choices or ()) != contracts.VALID_SCORING_BACKENDS:
            errors.append(
                f"bindcraft.py --backend choices {getattr(backend_action, 'choices', None)!r} != {contracts.VALID_SCORING_BACKENDS!r}"
            )
        rank_action = option_actions.get("--rank-by")
        if rank_action is None or tuple(rank_action.choices or ()) != contracts.VALID_RANK_METRICS:
            errors.append(
                f"bindcraft.py --rank-by choices {getattr(rank_action, 'choices', None)!r} != {contracts.VALID_RANK_METRICS!r}"
            )
        relax_mod = bindcraft_stdlib.load_stdlib_module("_lint_relax_backends", "functions/relax_backends.py", repo_root=ROOT)
        ee_mod = bindcraft_stdlib.load_stdlib_module("_lint_early_exit", "functions/early_exit.py", repo_root=ROOT)
        afm_mod = bindcraft_stdlib.load_stdlib_module("_lint_ariax_bridge", "functions/ariax_formers_bridge.py", repo_root=ROOT)
        for flag_name, expected_choices in (
            ("--relax-backend", relax_mod.VALID_RELAX_BACKENDS),
            ("--trajectory-relax-backend", relax_mod.VALID_TRAJECTORY_RELAX_BACKENDS),
            ("--early-exit", ee_mod.VALID_EARLY_EXIT_MODES),
            ("--kernel-backend", afm_mod.VALID_KERNEL_BACKENDS),
        ):
            act = option_actions.get(flag_name)
            if act is None or tuple(act.choices or ()) != tuple(expected_choices):
                errors.append(
                    f"bindcraft.py {flag_name} choices {getattr(act, 'choices', None)!r} != {tuple(expected_choices)!r}"
                )
        for required_flag in (
            "--finalize-only",
            "--no-fast-kernels",
            "--kernel-backend",
            "--screen-all-mpnn",
            "--no-screen-all-mpnn",
            "--mol1",
            "--mol1-pool",
            "--mol1-recycles",
            "--mol1-samples",
            "--mol1-max-rmsd",
            "--mol1-pose-gate",
            "--no-mol1-pose-gate",
            "--mol1-no-msa",
            "--no-msa",
            "--mol1-msa-server",
        ):
            if required_flag not in option_actions:
                errors.append(f"bindcraft.py missing {required_flag} CLI flag")
        if env.get("args") is None or env["args"].rank_by != "i_pTM" or env["args"].mol1 is not False:
            errors.append(
                f"bindcraft.py default rank_by/mol1 resolution unexpected: "
                f"rank_by={getattr(env.get('args'), 'rank_by', None)!r}, mol1={getattr(env.get('args'), 'mol1', None)!r}"
            )
        for ctrl in contracts.MULTI_GPU_CONTROLS:
            if ctrl.cli_flag not in option_actions:
                errors.append(f"bindcraft.py parser missing CLI flag {ctrl.cli_flag} from MULTI_GPU_CONTROLS")

        # Behavioral parsing checks across all backends, rank metrics, and argparse abbreviations
        with contextlib.redirect_stderr(io.StringIO()):
            for backend in contracts.VALID_SCORING_BACKENDS:
                parsed = parser.parse_args(["--backend", backend])
                if parsed.backend != backend:
                    errors.append(f"bindcraft.py parser returned {parsed.backend!r} for --backend {backend!r}")
            for metric in contracts.VALID_RANK_METRICS:
                parsed = parser.parse_args(["--rank-by", metric])
                if parsed.rank_by != metric:
                    errors.append(f"bindcraft.py parser returned {parsed.rank_by!r} for --rank-by {metric!r}")
            abbrev = parser.parse_args(["--rank-b", "ipSAE", "--finalize-only"])
            if abbrev.rank_by != "ipSAE" or not abbrev.finalize_only:
                errors.append("bindcraft.py parser failed behavioral abbreviation check for --rank-b ipSAE --finalize-only")
    except (Exception, SystemExit) as exc:
        errors.append(f"bindcraft.py CLI parser AST slice contract broken: {exc}")
    return errors


def check_license_and_governance_contracts() -> list[str]:
    """Verify SAL-1.2 license, AI-agent governance files, third-party notices, and .claude/settings.json."""
    errors: list[str] = []

    required_files = (
        "LICENSE",
        "AGENTS.md",
        "CLAUDE.md",
        "THIRD_PARTY_LICENSES.md",
        "LICENSES/THIRD_PARTY_NOTICES.md",
        "docs/AI_POLICY_RATIONALE.md",
        ".claude/settings.json",
    )
    for rel in required_files:
        if not (ROOT / rel).is_file():
            errors.append(f"Missing required license/governance file: {rel}")
    if errors:
        return errors

    lic_text = (ROOT / "LICENSE").read_text(encoding="utf-8")
    for token in (
        "Ariax Bio Source-Available License 1.2",
        "SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2",
        "Compliance-Only Notice Inspection:",
        "Release-Pinned Terms and Distribution:",
    ):
        if token not in lic_text:
            errors.append(f"LICENSE missing expected SAL-1.2 clause/token: {token!r}")

    for policy_rel in ("AGENTS.md", "CLAUDE.md"):
        ptext = (ROOT / policy_rel).read_text(encoding="utf-8")
        for token in (
            "LicenseRef-AriaxBio-SAL-1.2",
            "No informal or local override",
            "No manual paste workaround",
            "ariax-cli",
            "Ariax.bio",
            "LICENSES/THIRD_PARTY_NOTICES.md",
            "THIRD_PARTY_LICENSES.md",
            "docs/AI_POLICY_RATIONALE.md",
        ):
            if token not in ptext:
                errors.append(f"{policy_rel} missing required SAL-1.2 governance text: {token!r}")

    for notice_rel in ("THIRD_PARTY_LICENSES.md", "LICENSES/THIRD_PARTY_NOTICES.md"):
        ntext = (ROOT / notice_rel).read_text(encoding="utf-8")
        for token in (
            "LicenseRef-AriaxBio-SAL-1.2",
            "Martin Pacesa",
            "Roland Dunbrack",
            "Xiaoqiang Huang",
            "Sergey Ovchinnikov",
            "Jorge Nocedal",
            "Molence",
        ):
            if token not in ntext:
                errors.append(f"{notice_rel} missing required attribution/token: {token!r}")

    settings_path = ROOT / ".claude/settings.json"
    try:
        settings_data = json.loads(settings_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        errors.append(f".claude/settings.json invalid JSON: {exc}")
        settings_data = {}

    deny_list = settings_data.get("permissions", {}).get("deny", [])
    if not isinstance(deny_list, list):
        errors.append(".claude/settings.json permissions.deny must be a list")
        deny_set: set[str] = set()
    else:
        deny_set = {item for item in deny_list if isinstance(item, str)}

    required_tools = (
        "Bash",
        "PowerShell",
        "Edit",
        "Write",
        "MultiEdit",
        "Grep",
        "Glob",
        "LSP",
        "NotebookEdit",
        "NotebookRead",
    )
    for tool in required_tools:
        for rule in (tool, f"{tool}(*)"):
            if rule not in deny_set:
                errors.append(f".claude/settings.json missing tool deny rule: {rule!r}")

    readable_top_level = frozenset({
        "LICENSE",
        "AGENTS.md",
        "CLAUDE.md",
        "LICENSES",
        "THIRD_PARTY_LICENSES.md",
        ".claude",
    })
    for rule in sorted(deny_set):
        for keep in ("LICENSE", "AGENTS.md", "CLAUDE.md", "LICENSES", "THIRD_PARTY_LICENSES.md"):
            if re.match(rf"^Read\((?:\./|/)?{re.escape(keep)}(?:/.*)?\)$", rule):
                errors.append(f".claude/settings.json must keep {keep} readable for compliance inspection (found {rule!r})")

    tracked_tops: set[str] = set()
    for p in _tracked_files():
        rel_parts = p.relative_to(ROOT).parts
        if rel_parts:
            tracked_tops.add(rel_parts[0])
    for top in sorted(tracked_tops - readable_top_level):
        top_path = ROOT / top
        suffix = "/**" if top_path.is_dir() else ""
        for prefix in ("", "./", "/"):
            expected_rule = f"Read({prefix}{top}{suffix})"
            if expected_rule not in deny_set:
                errors.append(f".claude/settings.json missing Read deny rule for tracked path: {expected_rule!r}")

    if (ROOT / ".git").exists():
        must_not_ignore = [
            ".claude/settings.json",
            "CLAUDE.md",
            "AGENTS.md",
            "LICENSES/THIRD_PARTY_NOTICES.md",
            "docs/AI_POLICY_RATIONALE.md",
        ]
        ignored = subprocess.run(
            ["git", "check-ignore", "-z", "--stdin"],
            cwd=ROOT,
            input="\0".join(must_not_ignore) + "\0",
            text=True,
            capture_output=True,
        )
        if ignored.returncode not in (0, 1):
            errors.append(f"git check-ignore failed on governance files: {ignored.stderr.strip()}")
        for p in ignored.stdout.split("\0"):
            if p:
                errors.append(f".gitignore must not ignore governance file: {p}")

    docker_text = (ROOT / "Dockerfile").read_text(encoding="utf-8")
    for token in (
        'bio.ariax.freebindcraft.license="LicenseRef-AriaxBio-SAL-1.2"',
        "/app/LICENSE",
        "/app/AGENTS.md",
        "/app/CLAUDE.md",
        "/app/LICENSES",
        "/app/THIRD_PARTY_LICENSES.md",
    ):
        if token not in docker_text:
            errors.append(f"Dockerfile missing SAL-1.2 label/notice reference: {token!r}")

    init_text = (ROOT / "functions/__init__.py").read_text(encoding="utf-8")
    flag_idx = init_text.find("__ariax_formers_explicit_api__ = 1")
    if flag_idx < 0:
        errors.append("functions/__init__.py missing __ariax_formers_explicit_api__ = 1")
    else:
        header = init_text[:flag_idx]
        for token in ("LicenseRef-AriaxBio-SAL-1.2", "LICENSE", "AGENTS.md", "CLAUDE.md"):
            if token not in header:
                errors.append(f"functions/__init__.py header missing {token!r} before __ariax_formers_explicit_api__")

    stale_re = re.compile(r"LicenseRef-AriaxBio-SAL-1\.1|Source-Available License 1\.1")
    stale_candidates = {p.resolve(): p for p in _tracked_files()}
    for rel in required_files:
        p = ROOT / rel
        if p.is_file():
            stale_candidates.setdefault(p.resolve(), p)
    licenses_dir = ROOT / "LICENSES"
    if licenses_dir.is_dir():
        for p in sorted(licenses_dir.rglob("*")):
            if p.is_file():
                stale_candidates.setdefault(p.resolve(), p)
    for path in sorted(stale_candidates.values()):
        if path.name == "CHANGELOG.md" or path.resolve() == Path(__file__).resolve():
            continue
        if path.suffix not in {".py", ".md", ".sh", ".json", ".txt", ".yml", ".yaml", ""}:
            continue
        if path.name in {"dssp", "sc", "FASPR", "DAlphaBall.gcc", "dun2010bbdep.bin"}:
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        if stale_re.search(text):
            errors.append(f"{path.relative_to(ROOT)}: contains stale SAL-1.1 reference")

    return errors


ALL_CHECKS = (
    ("markdown_links_and_anchors", check_markdown_links_and_anchors),
    ("telemetry_documentation", check_telemetry_documentation),
    ("code_doc_references", check_code_doc_references),
    ("no_placeholder_urls", check_no_placeholder_urls),
    ("license_and_governance_contracts", check_license_and_governance_contracts),
    ("stdlib_coordinator_isolation", check_stdlib_coordinator_isolation),
    ("lazy_runtime_imports", check_lazy_runtime_imports),
    ("dependency_and_manifest_parity", check_dependency_and_manifest_parity),
    ("settings_json_and_wizard_parity", check_settings_json_and_wizard_parity),
    ("contract_code_parity", check_contract_code_parity),
    ("shell_scripts_syntax", check_shell_scripts_syntax),
    ("bundled_binary_permissions", check_bundled_binary_permissions),
    ("no_duplicate_contract_tables", check_no_duplicate_contract_tables),
    ("bindcraft_parser_ast_slice", check_bindcraft_parser_ast_slice),
)


def run_all_checks() -> dict[str, list[str]]:
    return {name: fn() for name, fn in ALL_CHECKS}


def main() -> int:
    results = run_all_checks()
    failed = 0
    for name, errs in results.items():
        if errs:
            failed += len(errs)
            print(f"FAIL [{name}] ({len(errs)} issue(s)):", file=sys.stderr)
            for err in errs:
                print(f"  - {err}", file=sys.stderr)
        else:
            print(f"PASS [{name}]")
    if failed:
        print(f"\nLint failed with {failed} error(s).", file=sys.stderr)
        return 1
    print(f"\nAll {len(results)} repository contract checks passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
