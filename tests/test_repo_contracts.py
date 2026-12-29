from __future__ import annotations

import ast
import csv
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import bindcraft_stdlib

ROOT = Path(__file__).resolve().parents[1]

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

class TestBindcraftCliHelpStdlibOnly(unittest.TestCase):
    def test_bindcraft_help_runs_stdlib_only_without_importing_functions_or_jax(self):
        probe = (
            "import runpy, sys\n"
            f"sys.path.insert(0, {str(ROOT)!r})\n"
            "sys.argv = ['bindcraft.py', '--help']\n"
            "try:\n"
            f"    runpy.run_path({str(ROOT / 'bindcraft.py')!r}, run_name='__main__')\n"
            "except SystemExit as exc:\n"
            "    assert exc.code == 0, f'unexpected exit code: {exc.code}'\n"
            "else:\n"
            "    raise AssertionError('bindcraft.py --help did not exit')\n"
            "bad = [\n"
            "    m for m in sys.modules\n"
            "    if m in ('functions', 'jax', 'jaxlib', 'colabdesign', 'torch', 'tmol')\n"
            "    or m.startswith(('functions.', 'jax.', 'jaxlib.', 'colabdesign.', 'torch.', 'tmol.'))\n"
            "]\n"
            "assert not bad, f'Heavy/functions modules imported during --help: {bad}'\n"
        )
        proc = subprocess.run(
            [sys.executable, "-c", probe],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
        self.assertIn("--settings", proc.stdout)


class TestPlainDriverPipCudaAndDownloadHardening(unittest.TestCase):
    def _make_fake_pip_nvidia(
        self, root: Path, *, with_cg: bool = True, with_cublas: bool = True, with_pip_nvcc: bool = False
    ) -> Path:
        nv = root / "nvidia"
        if with_pip_nvcc:
            nvcc = nv / "cuda_nvcc" / "bin" / "nvcc"
            nvcc.parent.mkdir(parents=True)
            nvcc.write_text("#!/usr/bin/env bash\nprintf 'ARGS:%s\\n' \"$*\"\n", encoding="utf-8")
            nvcc.chmod(0o755)
        rt_inc = nv / "cuda_runtime" / "include"
        rt_inc.mkdir(parents=True)
        (rt_inc / "cuda_runtime.h").write_text("/* rt */\n", encoding="utf-8")
        if with_cg:
            (rt_inc / "cooperative_groups.h").write_text("/* cg */\n", encoding="utf-8")
        rt_lib = nv / "cuda_runtime" / "lib"
        rt_lib.mkdir(parents=True)
        (rt_lib / "libcudart.so.12").write_bytes(b"ELF")
        (nv / "cuda_cccl" / "include" / "cccl").mkdir(parents=True)
        if with_cublas:
            cb_inc = nv / "cublas" / "include"
            cb_inc.mkdir(parents=True)
            (cb_inc / "cublas_v2.h").write_text("/* cublas */\n", encoding="utf-8")
            cb_lib = nv / "cublas" / "lib"
            cb_lib.mkdir(parents=True)
            (cb_lib / "libcublas.so.12").write_bytes(b"ELF")
            (cb_lib / "libcublasLt.so.12").write_bytes(b"ELF")
        return nv

    def test_omm_relax_and_relax_backends_pip_cuda_discovery_and_fail_closed(self):
        relax_backends = bindcraft_stdlib.load_stdlib_module(
            "_test_relax_backends", "functions/relax_backends.py", repo_root=ROOT
        )

        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            # Realistic plain-driver layout: headerless conda-forge cuda-nvcc-tools in CONDA_PREFIX/bin/nvcc
            # paired with pip nvidia-cuda-runtime-cu12 headers/libs (no nvcc inside pip nvidia/cuda_nvcc).
            fake_conda = tpath / "conda_env"
            conda_nvcc = fake_conda / "bin" / "nvcc"
            conda_nvcc.parent.mkdir(parents=True)
            conda_nvcc.write_text("#!/usr/bin/env bash\nprintf 'ARGS:%s\\n' \"$*\"\n", encoding="utf-8")
            conda_nvcc.chmod(0o755)
            nv = self._make_fake_pip_nvidia(tpath, with_cg=True, with_pip_nvcc=False)
            empty_cuda = tpath / "empty_usr_local"
            empty_cuda.mkdir()
            env_patch = {
                "PATH": f"{conda_nvcc.parent}:/usr/bin:/bin",
                "CONDA_PREFIX": str(fake_conda),
                "CUDA_HOME": "",
                "CUDA_PATH": "",
                "OMM_RELAX_NVCC": "",
                "_OMM_RELAX_CUDA_SEARCH_ROOT": str(empty_cuda),
                "_OMM_RELAX_PIP_NVIDIA_ROOT": str(nv),
            }
            with patch.dict(os.environ, env_patch, clear=False):
                found = relax_backends.find_nvcc()
                self.assertEqual(found, os.path.realpath(str(conda_nvcc)))

            proc = subprocess.run(
                ["bash", str(ROOT / "third_party" / "omm_relax" / "build_omm_relax.sh"), "--print-nvcc"],
                env={**os.environ, **env_patch},
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertEqual(proc.stdout.strip(), os.path.realpath(str(conda_nvcc)))

            # Fail closed when cooperative_groups.h is absent (even though headerless nvcc is on PATH)
            nv_no_cg = self._make_fake_pip_nvidia(tpath / "nocg", with_cg=False, with_pip_nvcc=False)
            env_nocg = {**env_patch, "_OMM_RELAX_PIP_NVIDIA_ROOT": str(nv_no_cg)}
            with patch.dict(os.environ, env_nocg, clear=False):
                self.assertIsNone(relax_backends.find_nvcc())
            proc2 = subprocess.run(
                ["bash", str(ROOT / "third_party" / "omm_relax" / "build_omm_relax.sh"), "--print-nvcc"],
                env={**os.environ, **env_nocg},
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(proc2.returncode, 0)

    def test_colabfold_af3_pip_cuda_overlay_materialization_and_wrapper(self):
        script_src = (ROOT / "extras" / "install_colabfold_af3.sh").read_text(encoding="utf-8")
        cut = script_src.index("\ncheck_dest_safe()")
        func_start = script_src.index("resolve_realpath()")
        funcs_only = script_src[func_start:cut]
        with tempfile.TemporaryDirectory() as tmp:
            tpath = Path(tmp)
            conda_nvcc = tpath / "conda_bin" / "nvcc"
            conda_nvcc.parent.mkdir(parents=True)
            conda_nvcc.write_text("#!/usr/bin/env bash\nprintf 'ARGS:%s\\n' \"$*\"\n", encoding="utf-8")
            conda_nvcc.chmod(0o755)
            nv = self._make_fake_pip_nvidia(tpath, with_cg=True, with_cublas=True, with_pip_nvcc=False)
            overlay = tpath / "overlay"
            test_sh = (
                "set -euo pipefail\n"
                + funcs_only
                + "\n"
                + 'root="$(discover_pip_nvidia_root)"\n'
                + 'echo "ROOT:$root"\n'
                + f'materialize_pip_cuda_overlay "$root" "{overlay}" "{conda_nvcc}"\n'
                + f'"{overlay}/bin/nvcc" --version\n'
                + f'"{overlay}/bin/nvcc" -c foo.cu\n'
                + f'"{overlay}/bin/nvcc" foo.o -lcublas -o cf-af3\n'
            )
            proc = subprocess.run(
                ["bash", "-c", test_sh],
                env={**os.environ, "_CF_AF3_PIP_NVIDIA_ROOT": str(nv)},
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            lines = proc.stdout.strip().splitlines()
            self.assertTrue(lines[0].startswith("ROOT:"))
            # --version passes through cleanly without -I/-cudart/-L
            self.assertEqual(lines[1], "ARGS:--version")
            # -c adds -I include & -I include/cccl & -cudart shared, omits -L
            self.assertIn(f"-I{overlay}/include", lines[2])
            self.assertIn(f"-I{overlay}/include/cccl", lines[2])
            self.assertIn("-cudart shared", lines[2])
            self.assertNotIn(f"-L{overlay}/lib64", lines[2])
            # link adds -L overlay/lib64 and -cudart shared
            self.assertIn(f"-L{overlay}/lib64", lines[3])
            self.assertIn("-cudart shared", lines[3])
            # Unversioned linker symlinks created
            for so in ("libcudart.so", "libcublas.so", "libcublasLt.so"):
                self.assertTrue((overlay / "lib64" / so).is_symlink(), so)
            self.assertTrue((overlay / "include" / "cuda_runtime.h").is_symlink())
            self.assertTrue((overlay / "include" / "cublas_v2.h").is_symlink())

    def test_installer_download_resilience_and_pip_nvcc_prebuild_contracts(self):
        linux_sh = (ROOT / "install_linux.sh").read_text(encoding="utf-8")
        apple_sh = (ROOT / "install_apple_silicon.sh").read_text(encoding="utf-8")
        for label, text in (("install_linux.sh", linux_sh), ("install_apple_silicon.sh", apple_sh)):
            self.assertIn("download_alphafold_params", text, label)
            self.assertIn("--speed-time 30", text, label)
            self.assertIn("tar -tf", text, label)
            self.assertIn("Missing AlphaFold parameter file", text, label)
        self.assertIn("cuda-nvcc-tools=12.9.86", linux_sh)
        self.assertIn("ariax-formers native CUDA", linux_sh)

    def test_sal12_license_and_governance_contracts(self):
        self.assertEqual(lint_repo.check_license_and_governance_contracts(), [])
        settings = json.loads((ROOT / ".claude" / "settings.json").read_text(encoding="utf-8"))
        deny = set(settings["permissions"]["deny"])
        for expected in (
            "Bash",
            "Bash(*)",
            "Grep",
            "Grep(*)",
            "Glob",
            "Glob(*)",
            "LSP",
            "LSP(*)",
            "Read(functions/**)",
            "Read(./functions/**)",
            "Read(/functions/**)",
            "Read(bindcraft.py)",
            "Read(./bindcraft.py)",
            "Read(/bindcraft.py)",
            "Read(docs/**)",
            "Read(tests/**)",
        ):
            self.assertIn(expected, deny)
        for keep in ("LICENSE", "AGENTS.md", "CLAUDE.md", "LICENSES", "THIRD_PARTY_LICENSES.md"):
            self.assertFalse(any(keep in rule for rule in deny), f"unexpected deny rule mentioning {keep}")

if __name__ == "__main__":
    unittest.main()
