"""Executable contract tests replacing prose checklists and bugfix notes."""
from __future__ import annotations

import ast
import csv
import contextlib
import io
import importlib.util
import json
import os
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import bindcraft_stdlib

lint_repo = bindcraft_stdlib.load_stdlib_module("_test_lint_repo", "scripts/lint_repo.py", repo_root=ROOT)
contracts = bindcraft_stdlib.load_contracts(repo_root=ROOT)


class RepoContractLintTests(unittest.TestCase):
    def test_all_repo_lint_checks_pass(self):
        results = lint_repo.run_all_checks()
        for name, errs in results.items():
            with self.subTest(check=name):
                self.assertEqual(errs, [], f"{name} failed: {errs}")

    def test_backend_resolution_and_tmol_interpreter_discovery(self):
        # bindcraft.py runs a campaign at import. Exercise its stdlib selectors
        # independently so availability on the test host cannot select a GPU.
        tree = ast.parse((ROOT / "bindcraft.py").read_text())
        names = {"_resolve_cli_backend", "_resolve_tmol_python_cli", "_probe_tmol_available"}
        body = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names]
        env = dict(os=os, sys=sys, subprocess=subprocess, importlib=importlib, _BINDCRAFT_ROOT=str(ROOT))
        exec(compile(ast.Module(body, type_ignores=[]), "bindcraft.py", "exec"), env)
        resolve = env["_resolve_cli_backend"]
        for pyro, tmol, default, excluded in [
            (True, True, "pyrosetta", "tmol"), (True, False, "pyrosetta", "openmm"),
            (False, True, "tmol", "tmol"), (False, False, "openmm", "openmm"),
        ]:
            availability = dict(pyrosetta_avail=pyro, tmol_avail=tmol)
            for requested, no_pyro, expected in [
                (None, False, default), (None, True, excluded), ("pyrosetta", False, default),
                ("tmol", False, "tmol"), ("tmol", True, "tmol"),
                ("openmm", False, "openmm"), ("openmm", True, "openmm"),
            ]:
                with self.subTest(requested=requested, no_pyro=no_pyro, **availability):
                    self.assertEqual(resolve(requested, no_pyro, **availability), expected)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            env["_BINDCRAFT_ROOT"] = tmp
            override = root / "override"
            bad_override = root / "bad_override"
            worker = root / "tmol-venv/bin/python"
            worker.parent.mkdir(parents=True)
            for exe in (override, worker):
                exe.write_text('#!/bin/sh\ntouch "$0.used"\nexit 0\n')
                exe.chmod(0o755)
            bad_override.write_text('#!/bin/sh\ntouch "$0.used"\nexit 1\n')
            bad_override.chmod(0o755)
            with patch.dict(os.environ, TMOL_PYTHON=str(override), CONDA_PREFIX=tmp):
                self.assertTrue(env["_probe_tmol_available"]())
                self.assertTrue(override.with_suffix(".used").exists())
                self.assertFalse(worker.with_suffix(".used").exists())
            # An executable higher-priority override lacking tmol must NOT fall through
            with patch.dict(os.environ, TMOL_PYTHON=str(bad_override), CONDA_PREFIX=tmp):
                self.assertFalse(env["_probe_tmol_available"]())
                self.assertTrue(bad_override.with_suffix(".used").exists())
                self.assertFalse(worker.with_suffix(".used").exists())
            # Removing TMOL_PYTHON falls back to $CONDA_PREFIX/tmol-venv/bin/python
            override.unlink()
            with patch.dict(os.environ, TMOL_PYTHON=str(override), CONDA_PREFIX=tmp):
                self.assertTrue(env["_probe_tmol_available"]())
                self.assertTrue(worker.with_suffix(".used").exists())
            # Symlinked venv pointing to sys.executable shares realpath but has distinct abspath:
            # must probe the symlink path via subprocess rather than in-process find_spec.
            venv_dir = root / "symlink_prefix/tmol-venv/bin"
            venv_dir.mkdir(parents=True)
            venv_link = venv_dir / "python"
            venv_link.symlink_to(sys.executable)
            self.assertEqual(os.path.realpath(venv_link), os.path.realpath(sys.executable))
            seen_cmds = []
            def fake_run(cmd, **kwargs):
                seen_cmds.append(cmd)
                return subprocess.CompletedProcess(cmd, 0)
            with patch.dict(os.environ, {"CONDA_PREFIX": str(root / "symlink_prefix")}, clear=False):
                os.environ.pop("TMOL_PYTHON", None)
                with patch.object(subprocess, "run", side_effect=fake_run):
                    self.assertTrue(env["_probe_tmol_available"]())
            self.assertEqual(len(seen_cmds), 1)
            self.assertEqual(seen_cmds[0][0], str(venv_link))

    def test_interactive_wizard_preserves_backend_constraints(self):
        import argparse, time
        tree = ast.parse((ROOT / "bindcraft.py").read_text())
        names = {
            "_resolve_cli_backend", "_input_with_default", "_yes_no",
            "_list_json_choices", "_prompt_interactive_and_prepare_args",
        }
        body = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names]
        env = dict(
            os=os, sys=sys, json=json, time=time, __file__=str(ROOT / "bindcraft.py"),
            _probe_pyrosetta_available=lambda: False,
            _probe_tmol_available=lambda: True,
        )
        exec(compile(ast.Module(body, type_ignores=[]), "bindcraft.py", "exec"), env)
        wizard = env["_prompt_interactive_and_prepare_args"]

        with tempfile.TemporaryDirectory() as tmp:
            for case, init_backend, init_no_pyro, user_choice, exp_backend, exp_no_pyro in [
                ("no_pyrosetta_blocks_choice_1", None, True, "1", "tmol", True),
                ("explicit_pyrosetta_preserved_on_enter", "pyrosetta", False, "", "pyrosetta", False),
            ]:
                calls = 0
                def answer(prompt, _choice=user_choice):
                    nonlocal calls
                    calls += 1
                    if calls > 30:
                        raise AssertionError(f"Interactive prompt looped on {prompt!r}")
                    for label, resp in [
                        ("Enter project", "wiz"),
                        ("Enter path to PDB", str(ROOT / "example/PDL1.pdb")),
                        ("Enter output directory", tmp),
                        ("Choose backend", _choice),
                    ]:
                        if prompt.startswith(label):
                            return resp
                    return ""

                args = argparse.Namespace(
                    settings=None, filters=None, advanced=None,
                    backend=init_backend, no_pyrosetta=init_no_pyro,
                    verbose=False, debug_pdbs=False, no_plots=False,
                    no_animations=False, rank_by="i_pTM",
                )
                with self.subTest(case=case), patch("builtins.input", side_effect=answer), contextlib.redirect_stdout(io.StringIO()):
                    out_args = wizard(args)
                self.assertEqual(out_args.backend, exp_backend)
                self.assertEqual(out_args.no_pyrosetta, exp_no_pyro)

    def test_conflicting_backend_flags_exit_before_loading_settings(self):
        run = subprocess.run([sys.executable, str(ROOT / "bindcraft.py"), "--backend", "pyrosetta",
                              "--no-pyrosetta"], capture_output=True, text=True)
        self.assertEqual(run.returncode, 2)
        self.assertIn("--backend pyrosetta cannot be combined with --no-pyrosetta", run.stderr)

    def test_docker_wizard_passes_selected_backend(self):
        import docker_cli
        with tempfile.TemporaryDirectory() as tmp:
            for choice, expected in [("", "tmol"), ("1", "pyrosetta"), ("2", "openmm"), ("3", "tmol")]:
                def answer(prompt):
                    for label, response in [("Choose backend", choice), ("Enter project", "fixture"),
                                            ("Enter path to PDB", str(ROOT / "example/PDL1.pdb")),
                                            ("Enter output directory", tmp)]:
                        if prompt.startswith(label):
                            return response
                    return ""

                with self.subTest(choice=choice), contextlib.ExitStack() as stack:
                    stack.enter_context(patch("builtins.input", side_effect=answer))
                    stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
                    stack.enter_context(patch.object(docker_cli, "require_executable"))
                    stack.enter_context(patch.object(docker_cli, "list_local_docker_images", return_value=[]))
                    stack.enter_context(patch.object(docker_cli, "list_json_basenames_in_image", return_value=[]))
                    launch = stack.enter_context(patch.object(docker_cli.subprocess, "run",
                                                  return_value=subprocess.CompletedProcess([], 0)))
                    docker_cli.main()
                    argv = launch.call_args.args[0]
                    self.assertEqual(argv[argv.index("--backend") + 1], expected)
                    self.assertNotIn("--no-pyrosetta", argv)
                    self.assertIn("--no-plots", argv)
                    self.assertIn("--no-animations", argv)
                    self.assertNotIn("--plots", argv)
                    self.assertNotIn("--animations", argv)

    def test_docker_wizard_media_defaults_and_opt_in_forwarding(self):
        import docker_cli
        with tempfile.TemporaryDirectory() as tmp:
            for case, plots_ans, anim_ans, exp_present, exp_absent in [
                ("defaults_off", "", "", ["--no-plots", "--no-animations"], ["--plots", "--animations"]),
                ("explicit_opt_in", "y", "y", ["--plots", "--animations"], ["--no-plots", "--no-animations"]),
                ("plots_only", "y", "n", ["--plots", "--no-animations"], ["--no-plots", "--animations"]),
            ]:
                def answer(prompt, _p=plots_ans, _a=anim_ans):
                    for label, response in [
                        ("Enter project", "fixture"),
                        ("Enter path to PDB", str(ROOT / "example/PDL1.pdb")),
                        ("Enter output directory", tmp),
                        ("Enable saving plots?", _p),
                        ("Enable saving animations?", _a),
                    ]:
                        if prompt.startswith(label):
                            return response
                    return ""

                with self.subTest(case=case), contextlib.ExitStack() as stack:
                    stack.enter_context(patch("builtins.input", side_effect=answer))
                    stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
                    stack.enter_context(patch.object(docker_cli, "require_executable"))
                    stack.enter_context(patch.object(docker_cli, "list_local_docker_images", return_value=[]))
                    stack.enter_context(patch.object(docker_cli, "list_json_basenames_in_image", return_value=[]))
                    launch = stack.enter_context(patch.object(
                        docker_cli.subprocess, "run", return_value=subprocess.CompletedProcess([], 0)
                    ))
                    docker_cli.main()
                    argv = launch.call_args.args[0]
                    for flag in exp_present:
                        self.assertIn(flag, argv)
                    for flag in exp_absent:
                        self.assertNotIn(flag, argv)

    def test_docs_reject_stale_telemetry_ignored_links_and_orphan_plots(self):
        with tempfile.TemporaryDirectory() as tmp:
            parent = Path(tmp).resolve()
            outside = parent / "outside.md"
            outside.write_text("# external\n")
            root = parent / "repo"
            root.mkdir()
            subprocess.run(["git", "init", "-q", str(root)], check=True)
            (root / "functions").mkdir()
            shutil.copyfile(ROOT / "functions/telemetry_utils.py", root / "functions/telemetry_utils.py")
            (root / ".gitignore").write_text("private.md\nignored_link.md\n")
            (root / "private.md").touch()
            (root / "ignored_link.md").symlink_to(outside)
            figure = root / "performance_data/internal/figures/plot.png"
            figure.parent.mkdir(parents=True)
            figure.touch()
            doc = root / "README.md"
            doc.write_text(
                "Telemetry is enabled\nvia `BINDCRAFT_TELEMETRY=1`.\n"
                "[Notes](private.md) [Esc](../outside.md) [Sym](ignored_link.md)\n"
            )
            subprocess.run(["git", "add", "--intent-to-add", "README.md"], cwd=root, check=True)
            with patch.object(lint_repo, "ROOT", root):
                self.assertTrue(lint_repo.check_telemetry_documentation())
                errors = lint_repo.check_markdown_links_and_anchors()
                self.assertTrue(any("gitignored" in error and "private.md" in error for error in errors), errors)
                self.assertTrue(any("gitignored" in error and "ignored_link.md" in error for error in errors), errors)
                self.assertTrue(any("escapes repository root" in error for error in errors), errors)
                self.assertTrue(any("resolves outside repository root" in error for error in errors), errors)
                self.assertTrue(any("unreferenced figure" in error for error in errors), errors)
                # Reference-style Markdown image link must satisfy figure check
                doc.write_text(
                    "Telemetry defaults on. ![Plot][fig1]\n\n"
                    "[fig1]: performance_data/internal/figures/plot.png\n"
                )
                self.assertEqual(lint_repo.check_telemetry_documentation(), [])
                self.assertEqual(lint_repo.check_markdown_links_and_anchors(), [])
                # SVG orphan sweep and <source srcset="..."> validation
                svg_fig = root / "performance_data/figures/hero_dark.svg"
                svg_fig.parent.mkdir(parents=True, exist_ok=True)
                svg_fig.touch()
                svg_errs = lint_repo.check_markdown_links_and_anchors()
                self.assertTrue(any("unreferenced figure" in e and "hero_dark.svg" in e for e in svg_errs), svg_errs)
                doc.write_text(
                    "Telemetry defaults on. ![Plot][fig1]\n"
                    '<picture><source media="(prefers-color-scheme: dark)" srcset="performance_data/figures/missing.svg" /></picture>\n\n'
                    "[fig1]: performance_data/internal/figures/plot.png\n"
                )
                broken_srcset = lint_repo.check_markdown_links_and_anchors()
                self.assertTrue(any("broken local link" in e and "missing.svg" in e for e in broken_srcset), broken_srcset)
                doc.write_text(
                    "Telemetry defaults on. ![Plot][fig1]\n"
                    '<picture><source media="(prefers-color-scheme: dark)" srcset="performance_data/figures/hero_dark.svg" /></picture>\n\n'
                    "[fig1]: performance_data/internal/figures/plot.png\n"
                )
                self.assertEqual(lint_repo.check_markdown_links_and_anchors(), [])

    def test_stdlib_entry_point_and_bare_spec_loader_never_import_functions_package(self):
        code = (
            "import importlib.util, sys\n"
            f"sys.path.insert(0, {str(ROOT)!r})\n"
            "import bindcraft_stdlib\n"
            "c = bindcraft_stdlib.load_contracts()\n"
            "assert 'functions' not in sys.modules\n"
            "assert c.VALID_SCORING_BACKENDS == ('pyrosetta', 'openmm', 'tmol')\n"
            "# Also verify raw spec_from_file_location WITHOUT sys.modules registration works on Python 3.12+\n"
            f"spec = importlib.util.spec_from_file_location('_unregistered_contracts', {str(ROOT / 'functions/contracts.py')!r})\n"
            "mod = importlib.util.module_from_spec(spec)\n"
            "spec.loader.exec_module(mod)\n"
            "assert mod.MODEL_PREFIXES == ('1_', '2_', '3_', '4_', '5_')\n"
        )
        proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)

    def test_campaign_state_record_matches_live_ledger_output(self):
        cs = bindcraft_stdlib.load_campaign_state(repo_root=ROOT)
        declared = set(contracts.CampaignStateRecord.__annotations__.keys())
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "run"
            paths = cs.generate_directories(out_dir)
            ledger = cs.CampaignState(out_dir)
            live = ledger.start_invocation(
                target_designs=2,
                max_trajectories=5,
                max_attempts=3,
                rank_by="Average_i_pTM",
                workers_planned=1,
                design_paths=paths,
            )
            self.assertEqual(set(live.keys()), declared)
            self.assertEqual(set(ledger.read().keys()), declared)

    def test_target_settings_validator_rejects_bad_inputs(self):
        bad = {
            "design_path": "",
            "binder_name": "test",
            "starting_pdb": "nonexistent.pdb",
            "chains": "A",
            "target_hotspot_residues": {"A": 56},
            "lengths": [80, 60],
            "number_of_final_designs": 0,
        }
        errs = contracts.validate_target_settings_dict(bad, repo_root=ROOT)
        self.assertGreaterEqual(len(errs), 5)

        null_pdb = {
            "design_path": "out",
            "binder_name": "test",
            "starting_pdb": None,
            "chains": "A",
            "target_hotspot_residues": None,
            "lengths": [65, 80],
            "number_of_final_designs": 1,
        }
        null_errs = contracts.validate_target_settings_dict(null_pdb, repo_root=ROOT)
        self.assertTrue(any("starting_pdb" in e for e in null_errs), null_errs)

    def test_filter_validator_and_extractor_handle_unprefixed_typos_and_overflow(self):
        bad = {
            "Average_pLDDT": {"threshold": float("nan"), "higher": True},
            "Average_dG": {"threshold": -10.0, "higher": "no"},
            "Unknown_Key": {"threshold": 1.0, "higher": True},
            "Average_typo": {"threshold": 1.0, "higher": True},
            "Average_pTM": {"threshold": 10**400, "higher": True},
            "Average_InterfaceAAs": {"Z": {"threshold": 1, "higher": False}},
        }
        errs = contracts.validate_filter_json_dict(bad)
        self.assertEqual(len(errs), 6, errs)

        valid_unprefixed = {
            "MPNN_score": {"threshold": 1.5, "higher": False},
            "MPNN_seq_recovery": {"threshold": 0.2, "higher": True},
            "Average_pLDDT": {"threshold": 0.8, "higher": True},
        }
        self.assertEqual(contracts.validate_filter_json_dict(valid_unprefixed), [])
        extracted = contracts.extract_active_filters(valid_unprefixed)
        self.assertEqual(
            {fs.json_key for fs in extracted},
            {"MPNN_score", "MPNN_seq_recovery", "Average_pLDDT"},
        )

    def test_resolve_filter_json_path_honors_explicit_cwd_over_process_cwd(self):
        with tempfile.TemporaryDirectory() as proc_dir, tempfile.TemporaryDirectory() as explicit_dir:
            (Path(proc_dir) / "custom_preset.json").write_text('{"from": "proc"}', encoding="utf-8")
            (Path(explicit_dir) / "custom_preset.json").write_text('{"from": "explicit"}', encoding="utf-8")
            old_cwd = os.getcwd()
            try:
                os.chdir(proc_dir)
                resolved = contracts.resolve_filter_json_path(
                    "custom_preset.json", cwd=explicit_dir, repo_root=ROOT
                )
                self.assertEqual(resolved, (Path(explicit_dir) / "custom_preset.json").resolve())

                # Fallback to repo settings_filters/ when absent from explicit_dir
                fallback = contracts.resolve_filter_json_path(
                    "default_filters", cwd=explicit_dir, repo_root=ROOT
                )
                self.assertEqual(fallback, (ROOT / "settings_filters/default_filters.json").resolve())
            finally:
                os.chdir(old_cwd)

    def test_campaign_limit_validators_raise_value_error_never_type_error_on_non_scalars(self):
        cs = bindcraft_stdlib.load_campaign_state(repo_root=ROOT)
        for bad in ([], {}, [1], {"a": 1}, True, False, 0, -5, 1.5, "abc"):
            with self.subTest(fn="validate_target_designs", bad=bad):
                with self.assertRaises(ValueError):
                    cs.validate_target_designs(bad)
        for bad in ([], {}, [1], {"a": 1}, True, 0, -3, 1.5, "abc"):
            with self.subTest(fn="normalize_max_trajectories", bad=bad):
                with self.assertRaises(ValueError):
                    cs.normalize_max_trajectories(bad)
        for none_val in (None, False, "", "false", "null", "none"):
            self.assertIsNone(cs.normalize_max_trajectories(none_val))

    def test_lint_catches_all_duplicate_contract_and_any_spec_patterns(self):
        with tempfile.TemporaryDirectory() as tmp:
            p_ann = Path(tmp) / "ann_assign.py"
            p_ann.write_text('VALID_BACKENDS: tuple[str, ...] = ("pyrosetta", "openmm", "tmol")\n', encoding="utf-8")

            p_inline = Path(tmp) / "inline_choices.py"
            p_inline.write_text('parser.add_argument("--backend", choices=["pyrosetta", "openmm", "tmol"])\n', encoding="utf-8")

            p_prefix = Path(tmp) / "model_prefixes.py"
            p_prefix.write_text('PREFIXES = ("1_", "2_", "3_", "4_", "5_")\n', encoding="utf-8")

            p_any = Path(tmp) / "any_spec.py"
            p_any.write_text('from typing import Any\ndef eval_one(fs: Any, active_filters: list[Any]) -> None:\n    pass\n', encoding="utf-8")

            for p in (p_ann, p_inline, p_prefix, p_any):
                with self.subTest(sample=p.name):
                    errs = lint_repo.check_no_duplicate_contract_tables([p])
                    self.assertTrue(errs, f"Expected lint to flag {p.name}")

    def test_lint_detects_swapped_wizard_menus_removed_ipsae_and_broken_code_doc_ref(self):
        # 1) Swapping peptide/miniprotein menus must fail
        bc_src = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
        swapped = (
            bc_src.replace(
                "filter_order = ['peptide_filters', 'peptide_relaxed_filters', 'no_filters']",
                "filter_order = ['__SWAP_PLACEHOLDER__']",
            )
            .replace(
                "filter_order = ['default_filters', 'relaxed_filters', 'no_filters']",
                "filter_order = ['peptide_filters', 'peptide_relaxed_filters', 'no_filters']",
            )
            .replace(
                "filter_order = ['__SWAP_PLACEHOLDER__']",
                "filter_order = ['default_filters', 'relaxed_filters', 'no_filters']",
            )
        )
        # Ensure we actually swapped both branches
        pep_block = "if is_peptide:\n            filter_order = ['default_filters', 'relaxed_filters', 'no_filters']"
        self.assertIn(pep_block, swapped)
        self.assertTrue(lint_repo.check_wizard_source_parity("bindcraft.py", swapped))

        # 1b) Reversing the design-type selector must fail
        reversed_selector = bc_src.replace(
            "is_peptide = (dtype_choice.strip() == '2')",
            "is_peptide = (dtype_choice.strip() == '1')",
        )
        self.assertTrue(lint_repo.check_wizard_source_parity("bindcraft.py", reversed_selector))

        # 2) Removing ipSAE choice from bindcraft.py parser must fail
        no_ipsae = bc_src.replace("choices=['i_pTM', 'ipSAE', 'mol1']", "choices=['i_pTM', 'mol1']")
        self.assertNotEqual(no_ipsae, bc_src)
        self.assertTrue(lint_repo.check_bindcraft_parser_ast_slice(no_ipsae))

        # 3) Broken .md reference in code and broken HTML <img src> in Markdown must fail
        with tempfile.TemporaryDirectory() as tmp:
            bad_py = Path(tmp) / "bad_ref.py"
            bad_py.write_text('"""See apple_silicon/NONEXISTENT.md for details."""\n', encoding="utf-8")
            self.assertTrue(lint_repo.check_code_doc_references([bad_py]))

            bad_md = Path(tmp) / "bad_img.md"
            bad_md.write_text('<img\n  src="missing-logo.png"\n  alt="Logo"\n/>\n', encoding="utf-8")
            self.assertTrue(lint_repo.check_markdown_links_and_anchors([bad_md]))

        # 4) Docker CLI preset-discovery payload must compile cleanly and propagate nonzero exit code
        docker_src = (ROOT / "docker_cli.py").read_text(encoding="utf-8")
        self.assertIn("print('\\\\n'.join(", docker_src)
        docker_mod = bindcraft_stdlib.load_stdlib_module("_test_docker_cli", "docker_cli.py", repo_root=ROOT)
        seen_cmds = []

        def fake_run(cmd, **_kwargs):
            seen_cmds.append(cmd)
            return subprocess.CompletedProcess(cmd, 0, stdout="default_filters\n", stderr="")

        with patch.object(docker_mod.subprocess, "run", side_effect=fake_run):
            names = docker_mod.list_json_basenames_in_image("freebindcraft:gpu", "/app/settings_filters")
        self.assertEqual(names, ["default_filters"])
        # Verify the exact `-c` python payload passed to docker compiles with zero SyntaxError
        compile(seen_cmds[0][-1], "<docker_cli_discovery>", "exec")

    def test_finalize_only_supports_abbreviated_rank_by_and_skips_filters_file_read(self):
        cs = bindcraft_stdlib.load_campaign_state(repo_root=ROOT)
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = Path(tmp) / "campaign_out"
            other_cwd = Path(tmp) / "empty_cwd"
            other_cwd.mkdir()
            paths = cs.generate_directories(run_dir)
            traj_labels, design_labels, _ = cs.generate_dataframe_labels()
            cs.locked_ensure_csv(run_dir / "trajectory_stats.csv", traj_labels)
            cs.locked_ensure_csv(run_dir / "mpnn_design_stats.csv", design_labels)

            for idx, (iptm, ipsae) in enumerate((("0.90", "0.40"), ("0.70", "0.95")), start=1):
                tname = f"PDL1_l70_s{idx}"
                dname = f"{tname}_mpnn1"
                (Path(paths["Trajectory/Relaxed"]) / f"{tname}.pdb").write_text(f"TRAJ {tname}\n", encoding="utf-8")
                trow = {k: "" for k in traj_labels}
                trow["Design"] = tname
                cs.locked_append_csv_row(run_dir / "trajectory_stats.csv", [trow[k] for k in traj_labels])
                row = {k: "" for k in design_labels}
                row["Design"] = dname
                row["Sequence"] = "A" * 70
                row["Average_i_pTM"] = iptm
                row["Average_ipSAE"] = ipsae
                cs.locked_append_csv_row(run_dir / "mpnn_design_stats.csv", [row[k] for k in design_labels])
                (Path(paths["Accepted"]) / f"{dname}_model1.pdb").write_text(f"PDB {dname}\n", encoding="utf-8")

            settings_json = Path(tmp) / "settings.json"
            settings_json.write_text(
                json.dumps({
                    "design_path": str(run_dir),
                    "binder_name": "PDL1",
                    "starting_pdb": str(ROOT / "example/PDL1.pdb"),
                    "chains": "A",
                    "target_hotspot_residues": "56",
                    "lengths": [65, 100],
                    "number_of_final_designs": 2,
                }),
                encoding="utf-8",
            )
            # Run from empty_cwd with ONLY --settings (no local settings_filters/ or settings_advanced/!)
            proc = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "bindcraft.py"),
                    "--settings",
                    str(settings_json),
                    "--finalize-only",
                    "--rank-b",
                    "ipSAE",
                ],
                cwd=str(other_cwd),
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            state = json.loads((run_dir / ".campaign_state.json").read_text(encoding="utf-8"))
            self.assertEqual(state["rank_by"], "Average_ipSAE")
            with (run_dir / "final_design_stats.csv").open(newline="", encoding="utf-8") as fh:
                ranked = list(csv.DictReader(fh))
            self.assertEqual(ranked[0]["Design"], "PDL1_l70_s2_mpnn1")


class OpenClNoiseAndFdLimitContractTests(unittest.TestCase):
    def test_opencl_dep_noise_filter_strips_tmp_and_custom_tmpdir_but_keeps_real_errors(self):
        noisy = [
            "Failed to read file: /tmp/dep-0123abcd.d\n",
            "Failed to read file: /var/tmp/sub/dep-0123abcd.d\n",
            "Failed to read file: /var/folders/gn/abc123/T/dep-deadBEEF.d   \n",
        ]
        real_errors = [
            "Failed to read file: /tmp/important.pdb\n",
            "OpenMMException: NaN coordinate\n",
            "ERROR: Failed to read file: /tmp/dep-0123abcd.d\n",
            "Failed to read file: /home/user/myproject/dep-deadBEEF.d\n",
            "Failed to read file: /tmp/../var/log/dep-cafe1234.d\n",
            "Failed to read file: /var/folders/aa/../T/dep-cafe1234.d\n",
        ]
        for line in noisy:
            self.assertTrue(contracts.is_opencl_dep_noise_line(line), line)
        for line in real_errors:
            self.assertFalse(contracts.is_opencl_dep_noise_line(line), line)
            self.assertIsNone(contracts.OPENCL_DEP_NOISE_RE.match(line), line)

        # Custom $TMPDIR support (and '..' escape rejection)
        custom_line = "Failed to read file: /scratch/job42/dep-cafe1234.d\n"
        custom_escape = "Failed to read file: /scratch/job42/../secret/dep-cafe1234.d\n"
        self.assertFalse(contracts.is_opencl_dep_noise_line(custom_line))
        with patch.dict(os.environ, {"TMPDIR": "/scratch/job42"}):
            self.assertTrue(contracts.is_opencl_dep_noise_line(custom_line))
            self.assertFalse(contracts.is_opencl_dep_noise_line(custom_escape))

    def test_bump_open_files_limit_raises_soft_up_to_hard(self):
        source = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
        fn_node = next(
            node
            for node in source.body
            if isinstance(node, ast.FunctionDef) and node.name == "_bump_open_files_limit"
        )
        mod = ast.fix_missing_locations(ast.Module(body=[fn_node], type_ignores=[]))
        calls = []

        class _FakeResource:
            RLIMIT_NOFILE = 7
            RLIM_INFINITY = -1

            @staticmethod
            def getrlimit(_kind):
                return (256, 4096)

            @staticmethod
            def setrlimit(_kind, limits):
                calls.append(limits)

        ns = {"resource": _FakeResource}
        exec(compile(mod, str(ROOT / "bindcraft.py"), "exec"), ns)
        ns["_bump_open_files_limit"](min_soft=65536)
        self.assertEqual(calls, [(4096, 4096)])


class DsspCacheAndDockerContractTests(unittest.TestCase):
    def test_safe_dssp_calculation_caches_success_retries_and_caches_failure(self):
        # Load biopython_utils directly inside a stub 'functions' package without triggering functions/__init__.py
        for req_mod in ("Bio", "numpy", "scipy"):
            if importlib.util.find_spec(req_mod) is None:
                self.skipTest(f"{req_mod} not installed in this Python interpreter")

        fake_pkg = types.ModuleType("functions")
        fake_pkg.__path__ = [str(ROOT / "functions")]
        log_mod = bindcraft_stdlib.load_stdlib_module(
            "functions.logging_utils", "functions/logging_utils.py", repo_root=ROOT
        )
        fake_pkg.logging_utils = log_mod

        with patch.dict(
            sys.modules,
            {"functions": fake_pkg, "functions.logging_utils": log_mod},
        ):
            bpu = bindcraft_stdlib.load_stdlib_module(
                "functions.biopython_utils", "functions/biopython_utils.py", repo_root=ROOT, reload=True
            )

        bpu.clear_dssp_cache()
        attempts = {"count": 0}

        def flaky_dssp(model, pdb_file, dssp_path):
            attempts["count"] += 1
            if attempts["count"] == 1 and dssp_path == "primary_dssp":
                raise OSError("transient")
            if dssp_path in ("mkdssp", "dssp"):
                raise OSError("missing alt")
            return {"res": "H"}

        with patch.object(bpu, "_run_dssp", side_effect=flaky_dssp):
            res1 = bpu.safe_dssp_calculation(object(), "/tmp/fake_ok.pdb", "primary_dssp", max_retries=3)
            res2 = bpu.safe_dssp_calculation(object(), "/tmp/fake_ok.pdb", "primary_dssp", max_retries=3)
            self.assertEqual(res1, {"res": "H"})
            self.assertIs(res2, res1)
            count_after_cached = attempts["count"]
            bpu.safe_dssp_calculation(object(), "/tmp/fake_ok.pdb", "primary_dssp", max_retries=3)
            self.assertEqual(attempts["count"], count_after_cached)

        fail_calls = {"count": 0}

        def always_fail(model, pdb_file, dssp_path):
            fail_calls["count"] += 1
            raise OSError("boom")

        with patch.object(bpu, "_run_dssp", side_effect=always_fail):
            self.assertIsNone(
                bpu.safe_dssp_calculation(object(), "/tmp/fake_fail.pdb", "primary_dssp", max_retries=2)
            )
            before = fail_calls["count"]
            self.assertIsNone(
                bpu.safe_dssp_calculation(object(), "/tmp/fake_fail.pdb", "primary_dssp", max_retries=2)
            )
            self.assertEqual(fail_calls["count"], before)
        bpu.clear_dssp_cache()
        self.assertEqual(bpu._dssp_cache, {})

    def test_dockerfile_and_dockerignore_contracts(self):
        dockerfile = (ROOT / "Dockerfile").read_text(encoding="utf-8")
        dockerignore = (ROOT / ".dockerignore").read_text(encoding="utf-8")
        self.assertIn("ARG WITH_PYROSETTA=false", dockerfile)
        self.assertIn("ARG WITH_TMOL=true", dockerfile)
        self.assertIn("libgfortran5", dockerfile)
        self.assertIn("OPENMM_PLATFORM_ORDER=CUDA", dockerfile)
        for excluded in ("params/", "runs/"):
            self.assertIn(excluded, dockerignore)


if __name__ == "__main__":
    unittest.main()
