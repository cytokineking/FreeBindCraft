"""Unit and integration tests for the PyRosetta-free tmol relaxation/scoring backend."""

import argparse
import ast
import contextlib
import importlib.util
import io
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import zipfile

import numpy as np
from Bio.PDB import PDBIO, PDBParser, Polypeptide, Superimposer

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from functions import pyrosetta_utils, tmol_utils
from functions.biopython_utils import calculate_clash_score, is_aa

PDL1_PYROSETTA_ZIP = ROOT / "performance_data/pdl1_miniprotein/PDL1-pyrosetta.zip"
PDL1_SAMPLE_MEMBER = "3_PDL1_l66_s627125_mpnn8_model1.pdb"

_source = ast.parse((ROOT / "bindcraft.py").read_text())
_start = next(
    i
    for i, node in enumerate(_source.body)
    if isinstance(node, ast.Assign)
    and any(isinstance(target, ast.Name) and target.id == "parser" for target in node.targets)
)
_end = next(
    i
    for i, node in enumerate(_source.body[_start:], _start)
    if isinstance(node, ast.If)
    and isinstance(node.test, ast.Compare)
    and isinstance(node.test.left, ast.Attribute)
    and node.test.left.attr == "seed"
)
_CLI_PARSER = compile(
    ast.fix_missing_locations(ast.Module(body=_source.body[_start:_end], type_ignores=[])),
    str(ROOT / "bindcraft.py"),
    "exec",
)


def _extract_sample_pdb(dest_dir: Path) -> Path:
    dest = dest_dir / PDL1_SAMPLE_MEMBER
    with zipfile.ZipFile(PDL1_PYROSETTA_ZIP) as archive:
        dest.write_bytes(archive.read(PDL1_SAMPLE_MEMBER))
    return dest


def _set_chain_bfactors(pdb_path: Path, chain_bfactors: dict[str, float]) -> None:
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("bf", str(pdb_path))
    for chain in structure[0]:
        if chain.id in chain_bfactors:
            val = chain_bfactors[chain.id]
            for residue in chain:
                for atom in residue:
                    atom.set_bfactor(val)
    io_obj = PDBIO()
    io_obj.set_structure(structure)
    io_obj.save(str(pdb_path))


def _ca_rmsd(ref_pdb: Path, test_pdb: Path) -> float:
    parser = PDBParser(QUIET=True)
    ref_struct = parser.get_structure("ref", str(ref_pdb))
    test_struct = parser.get_structure("test", str(test_pdb))
    ref_ca = [
        res["CA"]
        for ch in ref_struct[0]
        for res in ch
        if is_aa(res, standard=True) and "CA" in res
    ]
    test_ca = [
        res["CA"]
        for ch in test_struct[0]
        for res in ch
        if is_aa(res, standard=True) and "CA" in res
    ]
    assert len(ref_ca) == len(test_ca) and len(ref_ca) > 0
    sup = Superimposer()
    sup.set_atoms(ref_ca, test_ca)
    return float(sup.rms)


class TmolBackendCliAndRoutingTests(unittest.TestCase):
    def parse_cli(self, *arguments):
        env = {
            "argparse": argparse,
            "DEFAULT_TRAJECTORY_REPEATS": 5,
            "DEFAULT_TRAJECTORY_ACCEPTED_DESIGNS": 1,
        }
        with patch.object(sys, "argv", ["bindcraft.py", *arguments]):
            exec(_CLI_PARSER, env)
        return env["args"]

    def test_bindcraft_cli_backend_flags_and_validation(self):
        self.assertIsNone(self.parse_cli().backend)
        for choice in ("pyrosetta", "openmm", "tmol"):
            with self.subTest(choice=choice):
                args = self.parse_cli("--backend", choice)
                self.assertEqual(args.backend, choice)

        # Launcher auto-prepends --no-pyrosetta before user arguments; both must parse cleanly.
        combined = self.parse_cli("--no-pyrosetta", "--backend", "tmol")
        self.assertTrue(combined.no_pyrosetta)
        self.assertEqual(combined.backend, "tmol")

        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as caught:
                self.parse_cli("--backend", "invalid-engine")
            self.assertEqual(caught.exception.code, 2)

    def test_resolve_scoring_backend_matrix(self):
        cases = [
            (True, None, True, "pyrosetta"),
            (True, None, False, "openmm"),
            (False, None, True, "openmm"),
            (False, None, False, "openmm"),
            (False, "tmol", True, "tmol"),
            (False, "tmol", False, "tmol"),
            (True, "openmm", True, "openmm"),
            (True, "pyrosetta", True, "pyrosetta"),
            (True, "pyrosetta", False, "openmm"),
        ]
        clean_env = {k: v for k, v in os.environ.items() if k != "BINDCRAFT_STRICT_BACKEND"}
        with patch.dict(os.environ, clean_env, clear=True):
            for use_pr, backend, pr_avail, expected in cases:
                with self.subTest(use_pr=use_pr, backend=backend, pr_avail=pr_avail):
                    with patch.object(pyrosetta_utils, "PYROSETTA_AVAILABLE", pr_avail):
                        self.assertEqual(
                            pyrosetta_utils.resolve_scoring_backend(use_pyrosetta=use_pr, backend=backend),
                            expected,
                        )

        with self.assertRaises(ValueError):
            pyrosetta_utils.resolve_scoring_backend(backend="does-not-exist")

    def test_resolve_tmol_python_precedence(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            env_py = root / "env_python"
            env_py.write_text("#!/bin/sh\nexit 0\n")
            env_py.chmod(0o755)

            conda_prefix = root / "conda_env"
            venv_py = conda_prefix / "tmol-venv/bin/python"
            venv_py.parent.mkdir(parents=True)
            venv_py.write_text("#!/bin/sh\nexit 0\n")
            venv_py.chmod(0o755)

            with patch.dict(
                os.environ,
                {"TMOL_PYTHON": str(env_py), "CONDA_PREFIX": str(conda_prefix)},
                clear=True,
            ):
                self.assertEqual(tmol_utils.resolve_tmol_python(), str(env_py))

            with patch.dict(os.environ, {"CONDA_PREFIX": str(conda_prefix)}, clear=True):
                self.assertEqual(tmol_utils.resolve_tmol_python(), str(venv_py))

            with patch.dict(os.environ, {}, clear=True):
                self.assertEqual(tmol_utils.resolve_tmol_python(), sys.executable)

    def test_tmol_utils_import_does_not_load_torch_or_tmol(self):
        proc = subprocess.run(
            [
                sys.executable,
                "-c",
                (
                    "import sys, functions.tmol_utils as tu; "
                    "assert 'torch' not in sys.modules and 'tmol' not in sys.modules; "
                    "assert tu.is_tmol_available(); "
                    "assert 'torch' not in sys.modules and 'tmol' not in sys.modules"
                ),
            ],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr or proc.stdout)

    def test_fallbacks_when_tmol_worker_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src_pdb = _extract_sample_pdb(tmp_path)
            out_pdb = tmp_path / "fallback_out.pdb"

            with patch.object(
                tmol_utils, "_invoke_tmol_worker", side_effect=RuntimeError("boom")
            ), patch.object(
                tmol_utils.alt, "openmm_relax_subprocess", return_value="MockOpenMM"
            ) as mock_openmm:
                res = tmol_utils.tmol_relax_subprocess(str(src_pdb), str(out_pdb), fallback_to_openmm=True)
                self.assertEqual(res, "MockOpenMM")
                mock_openmm.assert_called_once()

            sentinel_scores = {
                "binder_score": -1.0,
                "interface_dG": -10.0,
                "interface_packstat": 0.65,
                "interface_delta_unsat_hbonds": 1,
                "interface_delta_unsat_hbonds_percentage": 0.0,
            }
            with patch.object(
                tmol_utils.alt,
                "pr_alternative_score_interface",
                return_value=(dict(sentinel_scores), {"A": 1}, "B4"),
            ), patch.object(
                tmol_utils, "_invoke_tmol_worker", side_effect=RuntimeError("boom")
            ):
                scores, aa, res_ids = tmol_utils.tmol_score_interface_subprocess(
                    str(src_pdb), binder_chain="B", fallback_to_alt=True
                )
                self.assertEqual(scores["binder_score"], -1.0)
                self.assertEqual(scores["interface_dG"], -10.0)
                self.assertEqual(scores["interface_packstat"], 0.65)
                self.assertEqual(aa, {"A": 1})
                self.assertEqual(res_ids, "B4")

    def test_strict_env_hooks_disable_fallbacks_enforce_device_and_timeout(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src_pdb = _extract_sample_pdb(tmp_path)
            out_pdb = tmp_path / "strict_out.pdb"
            out_pdb2 = tmp_path / "strict_out2.pdb"

            # BINDCRAFT_TMOL_NO_FALLBACK=1 causes relax, relax_batch, and score to fail fast
            with patch.dict(
                os.environ,
                {
                    "BINDCRAFT_TMOL_NO_FALLBACK": "1",
                    "BINDCRAFT_TMOL_DEVICE": "cuda",
                    "BINDCRAFT_TMOL_TIMEOUT_SECONDS": "45",
                },
                clear=False,
            ):
                captured = {}

                def _fake_invoke(command, payload, timeout=None, persistent=None):
                    captured[command] = (dict(payload), timeout)
                    raise RuntimeError("simulated worker error")

                with patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=_fake_invoke), \
                     patch.object(tmol_utils.alt, "openmm_relax_subprocess") as mock_openmm:
                    with self.assertRaisesRegex(RuntimeError, "simulated worker error"):
                        tmol_utils.tmol_relax_subprocess(str(src_pdb), str(out_pdb))
                    mock_openmm.assert_not_called()
                    self.assertEqual(captured["relax"][0]["device"], "cuda")
                    self.assertEqual(captured["relax"][1], 45.0)

                    with self.assertRaisesRegex(RuntimeError, "simulated worker error"):
                        tmol_utils.tmol_relax_batch_subprocess(
                            [(str(src_pdb), str(out_pdb)), (str(src_pdb), str(out_pdb2))]
                        )
                    self.assertEqual(captured["relax_batch"][0]["device"], "cuda")
                    self.assertEqual(captured["relax_batch"][1], 45.0)

                sentinel_scores = {"interface_dSASA": 100.0, "interface_nres": 10}
                with patch.object(
                    tmol_utils.alt,
                    "pr_alternative_score_interface",
                    return_value=(dict(sentinel_scores), {"A": 1}, "B4"),
                ), patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=_fake_invoke):
                    with self.assertRaisesRegex(RuntimeError, "simulated worker error"):
                        tmol_utils.tmol_score_interface_subprocess(str(src_pdb), binder_chain="B")
                    self.assertEqual(captured["score"][0]["device"], "cuda")
                    self.assertEqual(captured["score"][1], 45.0)

                # Device mismatch reported by worker must raise even if worker returned ok
                with patch.object(
                    tmol_utils.alt,
                    "pr_alternative_score_interface",
                    return_value=(dict(sentinel_scores), {"A": 1}, "B4"),
                ), patch.object(
                    tmol_utils,
                    "_invoke_tmol_worker",
                    return_value={
                        "device": "cpu",
                        "binder_score": -100.0,
                        "interface_dG": -20.0,
                        "interface_interface_hbonds": 4,
                        "interface_delta_unsat_hbonds": 2,
                    },
                ):
                    with self.assertRaisesRegex(RuntimeError, "expected 'cuda'"):
                        tmol_utils.tmol_score_interface_subprocess(str(src_pdb), binder_chain="B")

            # Invalid timeout values fail fast instead of becoming unbounded
            for bad_timeout in ("0", "-5", "nan", "inf", "abc"):
                with self.subTest(bad_timeout=bad_timeout), \
                     patch.dict(os.environ, {"BINDCRAFT_TMOL_TIMEOUT_SECONDS": bad_timeout}, clear=False):
                    with self.assertRaises(ValueError):
                        tmol_utils._resolve_tmol_timeout(None)

            # Invalid device value fails fast
            with patch.dict(os.environ, {"BINDCRAFT_TMOL_DEVICE": "tpu"}, clear=False):
                with self.assertRaises(ValueError):
                    tmol_utils._resolve_tmol_device(None)

    def test_persistent_worker_does_not_retry_timeout_error(self):
        worker = tmol_utils._PersistentTmolWorker(sys.executable)
        with patch.object(worker, "_send_once", side_effect=TimeoutError("timed out")) as mock_send:
            with self.assertRaisesRegex(TimeoutError, "timed out"):
                worker.request({"cmd": "ping"}, timeout=0.05)
            self.assertEqual(mock_send.call_count, 1)

        # Transient pipe/EOF errors must still retry once.
        with patch.object(
            worker,
            "_send_once",
            side_effect=[BrokenPipeError("pipe broke"), {"ok": True, "result": {"status": "ok"}}],
        ) as mock_send:
            res = worker.request({"cmd": "ping"}, timeout=1.0)
            self.assertEqual(res, {"status": "ok"})
            self.assertEqual(mock_send.call_count, 2)

    def test_tmol_score_interface_emits_none_packstat_and_handles_zero_interface_nres(self):
        clean_env = {
            k: v for k, v in os.environ.items()
            if k not in ("BINDCRAFT_TMOL_DEVICE", "BINDCRAFT_STRICT_BACKEND", "BINDCRAFT_TMOL_NO_FALLBACK")
        }
        with patch.dict(os.environ, clean_env, clear=True), tempfile.TemporaryDirectory() as tmp:
            src_pdb = _extract_sample_pdb(Path(tmp))
            worker_payload = {
                "device": "cpu",
                "binder_score": -120.456,
                "interface_dG": -35.123,
                "interface_interface_hbonds": 6,
                "interface_delta_unsat_hbonds": 3,
            }
            with patch.object(
                tmol_utils.alt,
                "pr_alternative_score_interface",
                return_value=(
                    {"interface_dSASA": 0.0, "interface_nres": 0, "interface_packstat": 0.65},
                    {"A": 0},
                    "",
                ),
            ), patch.object(tmol_utils, "_invoke_tmol_worker", return_value=worker_payload):
                scores_zero, _, _ = tmol_utils.tmol_score_interface_subprocess(
                    str(src_pdb), binder_chain="B", fallback_to_alt=False
                )
            self.assertIsNone(scores_zero["interface_packstat"])
            self.assertEqual(scores_zero["interface_interface_hbonds"], 6)
            self.assertIsNone(scores_zero["interface_hbond_percentage"])
            self.assertEqual(scores_zero["interface_delta_unsat_hbonds"], 3)
            self.assertIsNone(scores_zero["interface_delta_unsat_hbonds_percentage"])

            with patch.object(
                tmol_utils.alt,
                "pr_alternative_score_interface",
                return_value=(
                    {"interface_dSASA": 1500.0, "interface_nres": 20, "interface_packstat": 0.65},
                    {"A": 20},
                    "B1",
                ),
            ), patch.object(tmol_utils, "_invoke_tmol_worker", return_value=worker_payload):
                scores_pos, _, _ = tmol_utils.tmol_score_interface_subprocess(
                    str(src_pdb), binder_chain="B", fallback_to_alt=False
                )
            self.assertIsNone(scores_pos["interface_packstat"])
            self.assertEqual(scores_pos["interface_hbond_percentage"], 30.0)
            self.assertEqual(scores_pos["interface_delta_unsat_hbonds"], 3)
            self.assertEqual(scores_pos["interface_delta_unsat_hbonds_percentage"], 15.0)
            self.assertEqual(scores_pos["interface_dG_SASA_ratio"], round((-35.123 / 1500.0) * 100.0, 2))

            # interface_dSASA=None must preserve interface_dG_SASA_ratio=None (never 0.0).
            with patch.object(
                tmol_utils.alt,
                "pr_alternative_score_interface",
                return_value=(
                    {"interface_dSASA": None, "interface_nres": 10, "interface_packstat": None},
                    {"A": 10},
                    "B1",
                ),
            ), patch.object(tmol_utils, "_invoke_tmol_worker", return_value=worker_payload):
                scores_none_sasa, _, _ = tmol_utils.tmol_score_interface_subprocess(
                    str(src_pdb), binder_chain="B", fallback_to_alt=False
                )
            self.assertIsNone(scores_none_sasa["interface_dG_SASA_ratio"])
            self.assertEqual(scores_none_sasa["interface_dG"], -35.12)

            # interface_dSASA=0.0 with finite interface_dG keeps ratio=0.0.
            self.assertEqual(scores_zero["interface_dG_SASA_ratio"], 0.0)

            # Worker emitting interface_dG=None / binder_score=None must propagate None cleanly
            # rather than crashing float(None) and falling back to OpenMM placeholders.
            none_energy_payload = {
                "device": "cpu",
                "binder_score": None,
                "interface_dG": None,
                "interface_interface_hbonds": 2,
                "interface_delta_unsat_hbonds": 1,
            }
            with patch.object(
                tmol_utils.alt,
                "pr_alternative_score_interface",
                return_value=(
                    {"interface_dSASA": 1200.0, "interface_nres": 10, "interface_dG": -10.0, "binder_score": -1.0},
                    {"A": 10},
                    "B1",
                ),
            ), patch.object(tmol_utils, "_invoke_tmol_worker", return_value=none_energy_payload):
                scores_none_e, _, _ = tmol_utils.tmol_score_interface_subprocess(
                    str(src_pdb), binder_chain="B", fallback_to_alt=True
                )
            self.assertIsNone(scores_none_e["binder_score"])
            self.assertIsNone(scores_none_e["interface_dG"])
            self.assertIsNone(scores_none_e["interface_dG_SASA_ratio"])
            self.assertIsNone(scores_none_e["interface_packstat"])
            self.assertEqual(scores_none_e["interface_interface_hbonds"], 2)
            self.assertEqual(scores_none_e["interface_delta_unsat_hbonds"], 1)

    def test_prepare_deconcat_pdb_cleans_up_temp_on_failure_and_validates(self):
        from functions import biopython_utils

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src_pdb = _extract_sample_pdb(tmp_path)
            starting_pdb = tmp_path / "start.pdb"
            starting_pdb.write_text(src_pdb.read_text())

            # Wrapper delegation: maps (tmp, ids, lengths) -> (tmp, tmp, (ids, 'A')) and handles None/errors.
            with patch.object(
                tmol_utils,
                "prepare_deconcatenated_pdb",
                return_value=(str(tmp_path / "split.pdb"), ["C", "D"], [50, 65]),
            ):
                work_in, tmp_file, spec = tmol_utils._prepare_deconcat_pdb(str(src_pdb))
            self.assertEqual(work_in, str(tmp_path / "split.pdb"))
            self.assertEqual(tmp_file, str(tmp_path / "split.pdb"))
            self.assertEqual(spec, (["C", "D"], "A"))

            with patch.object(
                tmol_utils, "prepare_deconcatenated_pdb", side_effect=RuntimeError("helper-boom")
            ):
                work_in_err, tmp_err, spec_err = tmol_utils._prepare_deconcat_pdb(str(src_pdb))
            self.assertEqual(work_in_err, str(src_pdb))
            self.assertIsNone(tmp_err)
            self.assertIsNone(spec_err)

            # End-to-end cleanup and validation through shared biopython_utils.prepare_deconcatenated_pdb.
            scratch_tmp = tmp_path / "deconcat_scratch"
            scratch_tmp.mkdir()
            with patch.dict(
                os.environ,
                {
                    "BINDCRAFT_STARTING_PDB": str(starting_pdb),
                    "BINDCRAFT_TARGET_CHAINS": "A,C",
                    "TMPDIR": str(scratch_tmp),
                },
            ), patch.object(tempfile, "tempdir", str(scratch_tmp)), patch.object(
                biopython_utils, "compute_target_segment_lengths", return_value=[50, 65]
            ):
                # Case 1: split_chain_into_subchains raises -> no temp file leaked.
                with patch.object(
                    biopython_utils, "split_chain_into_subchains", side_effect=RuntimeError("split-boom")
                ):
                    work_in1, tmp_file1, spec1 = tmol_utils._prepare_deconcat_pdb(str(src_pdb))
                self.assertEqual(work_in1, str(src_pdb))
                self.assertIsNone(tmp_file1)
                self.assertIsNone(spec1)
                self.assertEqual(list(scratch_tmp.iterdir()), [])

                # Case 2: split writes a mismatched/truncated PDB -> rejected and temp removed.
                def _write_truncated(_in, source_chain_id, subchain_lengths, new_chain_ids, output_path):
                    Path(output_path).write_text(
                        "ATOM      1  CA  ALA C   1       0.000   0.000   0.000  1.00 50.00           C\nEND\n"
                    )

                with patch.object(
                    biopython_utils, "split_chain_into_subchains", side_effect=_write_truncated
                ):
                    work_in2, tmp_file2, spec2 = tmol_utils._prepare_deconcat_pdb(str(src_pdb))
                self.assertEqual(work_in2, str(src_pdb))
                self.assertIsNone(tmp_file2)
                self.assertIsNone(spec2)
                self.assertEqual(list(scratch_tmp.iterdir()), [])

    def test_strict_backend_blocks_pyrosetta_downgrade_and_import_is_lazy(self):
        with patch.object(pyrosetta_utils, "PYROSETTA_AVAILABLE", False), \
             patch.dict(os.environ, {"BINDCRAFT_STRICT_BACKEND": "1"}, clear=False):
            with self.assertRaisesRegex(RuntimeError, "BINDCRAFT_STRICT_BACKEND=1"):
                pyrosetta_utils.resolve_scoring_backend(use_pyrosetta=True, backend="pyrosetta")
            with self.assertRaisesRegex(RuntimeError, "BINDCRAFT_STRICT_BACKEND=1"):
                pyrosetta_utils.resolve_scoring_backend(use_pyrosetta=True, backend=None)
            self.assertEqual(pyrosetta_utils.resolve_scoring_backend(use_pyrosetta=False, backend="tmol"), "tmol")
            self.assertEqual(pyrosetta_utils.resolve_scoring_backend(use_pyrosetta=False, backend="openmm"), "openmm")

        # Importing functions.pyrosetta_utils must not eagerly import pyrosetta into sys.modules
        proc = subprocess.run(
            [
                sys.executable,
                "-c",
                "import sys, functions.pyrosetta_utils as pu; assert 'pyrosetta' not in sys.modules",
            ],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr or proc.stdout)

    def test_linux_activate_preserves_host_driver_dir_and_strips_cuda_toolkit(self):
        activate = ROOT / "installation/linux-activate.sh"
        deactivate = ROOT / "installation/linux-deactivate.sh"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            driver_dir = root / "lib64-nvidia"
            toolkit_dir = root / "cuda-12-both"
            plain_toolkit = root / "cuda-toolkit"
            for d in (driver_dir, toolkit_dir, plain_toolkit):
                d.mkdir()
            (driver_dir / "libcuda.so.1").write_text("")
            (toolkit_dir / "libcuda.so.1").write_text("")
            (toolkit_dir / "libcudart.so.12").write_text("")
            (plain_toolkit / "libcudart.so.12").write_text("")

            env_mixed = os.environ.copy()
            env_mixed["LD_LIBRARY_PATH"] = f"{driver_dir}:{toolkit_dir}:{plain_toolkit}"
            proc = subprocess.run(
                [
                    "bash",
                    "-uc",
                    (
                        f'source "{activate}" && source "{activate}" && '
                        'printf "ACT=%s\\n" "${LD_LIBRARY_PATH-<UNSET>}" && '
                        f'source "{deactivate}" && '
                        'printf "DEACT=%s\\n" "${LD_LIBRARY_PATH-<UNSET>}"'
                    ),
                ],
                env=env_mixed,
                capture_output=True,
                text=True,
                check=True,
            )
            self.assertIn(f"ACT={driver_dir}\n", proc.stdout)
            self.assertIn(f"DEACT={driver_dir}:{toolkit_dir}:{plain_toolkit}\n", proc.stdout)

            env_toolkit_only = os.environ.copy()
            env_toolkit_only["LD_LIBRARY_PATH"] = f"{toolkit_dir}:{plain_toolkit}"
            proc_unset = subprocess.run(
                [
                    "bash",
                    "-uc",
                    f'source "{activate}" && printf "ACT=%s\\n" "${{LD_LIBRARY_PATH-<UNSET>}}"',
                ],
                env=env_toolkit_only,
                capture_output=True,
                text=True,
                check=True,
            )
            self.assertEqual(proc_unset.stdout.strip(), "ACT=<UNSET>")


@unittest.skipUnless(tmol_utils.is_tmol_available(), "tmol is not installed in current Python")
class TmolPhysicsIntegrationTests(unittest.TestCase):
    def setUp(self):
        self.addCleanup(tmol_utils.shutdown_tmol_worker)

    def test_persistent_worker_reuses_pid_restarts_on_crash_and_shuts_down(self):
        tmol_utils.shutdown_tmol_worker()
        self.assertIsNone(tmol_utils.get_tmol_worker_pid())

        with tempfile.TemporaryDirectory() as tmp:
            src_pdb = _extract_sample_pdb(Path(tmp))
            scores1, _, _ = tmol_utils.tmol_score_interface_subprocess(
                str(src_pdb), binder_chain="B", fallback_to_alt=False
            )
            pid1 = tmol_utils.get_tmol_worker_pid()
            self.assertIsNotNone(pid1)

            scores2, _, _ = tmol_utils.tmol_score_interface_subprocess(
                str(src_pdb), binder_chain="B", fallback_to_alt=False
            )
            pid2 = tmol_utils.get_tmol_worker_pid()
            self.assertEqual(pid2, pid1)
            self.assertEqual(scores2, scores1)

            # Kill the persistent daemon and confirm transparent auto-restart on next request.
            os.kill(pid1, signal.SIGKILL)
            time.sleep(0.1)
            scores3, _, _ = tmol_utils.tmol_score_interface_subprocess(
                str(src_pdb), binder_chain="B", fallback_to_alt=False
            )
            pid3 = tmol_utils.get_tmol_worker_pid()
            self.assertIsNotNone(pid3)
            self.assertNotEqual(pid3, pid1)
            self.assertEqual(scores3, scores1)

            tmol_utils.shutdown_tmol_worker()
            self.assertIsNone(tmol_utils.get_tmol_worker_pid())

            # One-shot opt-out must not spawn a lingering daemon.
            with patch.dict(os.environ, {"BINDCRAFT_TMOL_PERSISTENT": "0"}):
                scores_oneshot, _, _ = tmol_utils.tmol_score_interface_subprocess(
                    str(src_pdb), binder_chain="B", fallback_to_alt=False
                )
            self.assertIsNone(tmol_utils.get_tmol_worker_pid())
            self.assertEqual(scores_oneshot, scores1)
    def test_real_tmol_relax_and_score_subprocess_and_inprocess(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src_pdb = _extract_sample_pdb(tmp_path)
            _set_chain_bfactors(src_pdb, {"A": 42.5, "B": 88.25})

            # 1. Subprocess relax via pyrosetta_utils.pr_relax(..., backend='tmol')
            rel_sub = tmp_path / "relaxed_sub.pdb"
            pyrosetta_utils.pr_relax(str(src_pdb), str(rel_sub), use_pyrosetta=False, backend="tmol")
            self.assertTrue(rel_sub.is_file() and rel_sub.stat().st_size > 0)
            self.assertLess(_ca_rmsd(src_pdb, rel_sub), 1.5)
            self.assertEqual(calculate_clash_score(str(rel_sub)), 0)

            parser = PDBParser(QUIET=True)
            rel_struct = parser.get_structure("rel", str(rel_sub))
            self.assertEqual([ch.id for ch in rel_struct[0]], ["A", "B"])
            b_a = next(res["CA"].get_bfactor() for res in rel_struct[0]["A"] if is_aa(res, standard=True))
            b_b = next(res["CA"].get_bfactor() for res in rel_struct[0]["B"] if is_aa(res, standard=True))
            self.assertAlmostEqual(b_a, 42.5, places=2)
            self.assertAlmostEqual(b_b, 88.25, places=2)

            # 2. Subprocess score via pyrosetta_utils.score_interface(..., backend='tmol')
            scores_sub, aa_sub, res_sub = pyrosetta_utils.score_interface(
                str(rel_sub), binder_chain="B", use_pyrosetta=False, backend="tmol"
            )
            self.assertLess(scores_sub["binder_score"], 0.0)
            self.assertLess(scores_sub["interface_dG"], 0.0)
            self.assertGreater(scores_sub["interface_dSASA"], 0.0)
            self.assertGreater(scores_sub["interface_nres"], 0)
            self.assertGreaterEqual(scores_sub["interface_interface_hbonds"], 0)
            self.assertAlmostEqual(
                scores_sub["interface_dG_SASA_ratio"],
                round((scores_sub["interface_dG"] / scores_sub["interface_dSASA"]) * 100.0, 2),
                delta=0.05,
            )
            self.assertAlmostEqual(
                scores_sub["interface_hbond_percentage"],
                round((scores_sub["interface_interface_hbonds"] / scores_sub["interface_nres"]) * 100.0, 2),
                delta=0.05,
            )
            self.assertIsNone(scores_sub["interface_packstat"])
            self.assertIsInstance(scores_sub["interface_delta_unsat_hbonds"], int)
            self.assertGreaterEqual(scores_sub["interface_delta_unsat_hbonds"], 0)
            self.assertAlmostEqual(
                scores_sub["interface_delta_unsat_hbonds_percentage"],
                round((scores_sub["interface_delta_unsat_hbonds"] / scores_sub["interface_nres"]) * 100.0, 2),
                delta=0.05,
            )
            self.assertTrue(res_sub)
            self.assertEqual(sum(aa_sub.values()), scores_sub["interface_nres"])

            # 3-4. Direct in-process sanity checks when tmol is importable in the host venv
            if importlib.util.find_spec("tmol") is not None:
                scores_inp, _, _ = tmol_utils.tmol_score_interface(
                    str(rel_sub), binder_chain="B", use_subprocess=False, fallback_to_alt=False
                )
                self.assertEqual(scores_inp["binder_score"], scores_sub["binder_score"])
                self.assertEqual(scores_inp["interface_dG"], scores_sub["interface_dG"])
                self.assertEqual(
                    scores_inp["interface_interface_hbonds"],
                    scores_sub["interface_interface_hbonds"],
                )
                self.assertEqual(
                    scores_inp["interface_delta_unsat_hbonds"],
                    scores_sub["interface_delta_unsat_hbonds"],
                )
                self.assertIsNone(scores_inp["interface_packstat"])

                rel_inp = tmp_path / "relaxed_inp.pdb"
                perf = {}
                tmol_utils.tmol_relax(
                    str(src_pdb),
                    str(rel_inp),
                    use_subprocess=False,
                    fallback_to_openmm=False,
                    perf_report=perf,
                )
                self.assertTrue(rel_inp.is_file())
                self.assertFalse(perf.get("used_fallback"))
                self.assertLess(_ca_rmsd(src_pdb, rel_inp), 1.5)

    def test_multisegment_target_deconcatenation_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src_pdb = _extract_sample_pdb(tmp_path)
            _set_chain_bfactors(src_pdb, {"A": 33.25, "B": 77.5})

            # Create a synthetic two-chain starting PDB matching chain A's 115 target residues (50 + 65).
            parser = PDBParser(QUIET=True)
            src_struct = parser.get_structure("src", str(src_pdb))
            a_residues = [res for res in src_struct[0]["A"] if Polypeptide.is_aa(res, standard=True)]
            self.assertEqual(len(a_residues), 115)

            starting_pdb = tmp_path / "starting_two_chain.pdb"
            # Split src_pdb chain A into A (50 aa) and C (65 aa) in starting_pdb
            from functions.biopython_utils import split_chain_into_subchains

            two_chain_raw = tmp_path / "two_chain_raw.pdb"
            split_chain_into_subchains(str(src_pdb), "A", [50, 65], ["A", "C"], str(two_chain_raw))
            two_struct = parser.get_structure("two", str(two_chain_raw))
            del two_struct[0]["B"]
            io_obj = PDBIO()
            io_obj.set_structure(two_struct)
            io_obj.save(str(starting_pdb))

            out_pdb = tmp_path / "deconcat_relaxed.pdb"
            perf = {}
            captured_score_inputs = []
            orig_invoke = tmol_utils._invoke_tmol_worker

            def _spy_invoke(command, payload, timeout=None, persistent=None):
                if command == "score":
                    captured_score_inputs.append(payload["input"])
                    # Verify the deconcatenated temp file exists and has split chains C, D plus binder B.
                    spy_struct = parser.get_structure("spy", payload["input"])
                    self.assertEqual([ch.id for ch in spy_struct[0]], ["C", "D", "B"])
                return orig_invoke(command, payload, timeout=timeout, persistent=persistent)

            with patch.dict(
                os.environ,
                {"BINDCRAFT_STARTING_PDB": str(starting_pdb), "BINDCRAFT_TARGET_CHAINS": "A,C"},
            ):
                work_in, deconcat_tmp, reconcat_spec = tmol_utils._prepare_deconcat_pdb(str(src_pdb))
                self.assertIsNotNone(deconcat_tmp)
                self.assertEqual(reconcat_spec, (["C", "D"], "A"))
                if deconcat_tmp and os.path.isfile(deconcat_tmp):
                    os.remove(deconcat_tmp)

                tmol_utils.tmol_relax_subprocess(
                    str(src_pdb), str(out_pdb), fallback_to_openmm=False, perf_report=perf
                )

                # Scoring must also de-concatenate chain A -> C, D and clean up the temporary PDB.
                with patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=_spy_invoke):
                    scores_deconcat, _, _ = tmol_utils.tmol_score_interface_subprocess(
                        str(out_pdb), binder_chain="B", fallback_to_alt=False
                    )

            self.assertEqual(len(captured_score_inputs), 1)
            self.assertNotEqual(captured_score_inputs[0], str(out_pdb))
            self.assertFalse(os.path.exists(captured_score_inputs[0]))
            self.assertLess(scores_deconcat["binder_score"], 0.0)
            self.assertLess(scores_deconcat["interface_dG"], 0.0)
            self.assertIsNone(scores_deconcat["interface_packstat"])
            self.assertGreaterEqual(scores_deconcat["interface_delta_unsat_hbonds"], 0)

            self.assertFalse(perf.get("used_fallback"))
            out_struct = parser.get_structure("out", str(out_pdb))
            self.assertEqual([ch.id for ch in out_struct[0]], ["A", "B"])
            out_a_res = [r for r in out_struct[0]["A"] if is_aa(r, standard=True)]
            out_b_res = [r for r in out_struct[0]["B"] if is_aa(r, standard=True)]
            self.assertEqual(len(out_a_res), 115)
            self.assertEqual(len(out_b_res), 66)
            self.assertLess(_ca_rmsd(src_pdb, out_pdb), 1.5)
            self.assertAlmostEqual(out_a_res[0]["CA"].get_bfactor(), 33.25, places=2)
            self.assertAlmostEqual(out_b_res[0]["CA"].get_bfactor(), 77.5, places=2)

            # Verify _resolve_chain_masks selects ALL non-binder chains (C + D = 115 residues).
            if importlib.util.find_spec("tmol") is not None:
                import torch
                import tmol
                from functions import tmol_worker

                split_pdb = tmp_path / "split_for_masks.pdb"
                split_chain_into_subchains(str(out_pdb), "A", [50, 65], ["C", "D"], str(split_pdb))
                ps_multi = tmol.pose_stack_from_file(
                    str(split_pdb), torch.device("cpu"), no_optH=True, packer_seed=0
                )
                mask_a, mask_b = tmol_worker._resolve_chain_masks(
                    ps_multi, binder_chain="B", target_chain="A"
                )
                self.assertEqual(int(mask_a[0].sum().item()), 115)
                self.assertEqual(int(mask_b[0].sum().item()), 66)

                # Even if target chains are A + C (where A exists), C must still be included in mask_a.
                split_ac_pdb = tmp_path / "split_ac_for_masks.pdb"
                split_chain_into_subchains(str(out_pdb), "A", [50, 65], ["A", "C"], str(split_ac_pdb))
                ps_ac = tmol.pose_stack_from_file(
                    str(split_ac_pdb), torch.device("cpu"), no_optH=True, packer_seed=0
                )
                mask_ac, mask_b2 = tmol_worker._resolve_chain_masks(
                    ps_ac, binder_chain="B", target_chain="A"
                )
                self.assertEqual(int(mask_ac[0].sum().item()), 115)
                self.assertEqual(int(mask_b2[0].sum().item()), 66)

    @unittest.skipUnless(importlib.util.find_spec("tmol") is not None, "tmol not importable in current Python")
    def test_fa_ljrep_and_constraint_restored_after_relax_exception_and_in_score(self):
        import torch
        import tmol
        from functions import tmol_worker

        with tempfile.TemporaryDirectory() as tmp:
            src_pdb = _extract_sample_pdb(Path(tmp))
            dev = torch.device("cpu")
            ps = tmol.pose_stack_from_file(str(src_pdb), dev, no_optH=True, packer_seed=0)
            sfxn = tmol_worker._get_clean_beta2016_score_function(dev)
            baseline_ljrep = float(sfxn.get_weight(tmol.ScoreType.fa_ljrep))
            self.assertAlmostEqual(baseline_ljrep, 0.55, places=5)
            self.assertEqual(float(sfxn.get_weight(tmol.ScoreType.constraint)), 0.0)

            def _failing_fast_relax(pose_stack, score_fn, **kwargs):
                # Mimic tmol.fast_relax ramping fa_ljrep down mid-schedule before crashing.
                score_fn.set_weight(tmol.ScoreType.fa_ljrep, 0.022)
                score_fn.set_weight(tmol.ScoreType.constraint, 0.25)
                raise RuntimeError("simulated mid-ramp relax crash")

            with patch.object(tmol, "fast_relax", side_effect=_failing_fast_relax):
                with self.assertRaisesRegex(RuntimeError, "simulated mid-ramp relax crash"):
                    tmol_worker._run_fast_relax_stack(
                        ps, sfxn, num_repeats=1, constrain_coords=True, constraint_weight=1.0
                    )

            # Both memoized weights must be restored immediately in finally:.
            self.assertAlmostEqual(
                float(sfxn.get_weight(tmol.ScoreType.fa_ljrep)), baseline_ljrep, places=5
            )
            self.assertEqual(float(sfxn.get_weight(tmol.ScoreType.constraint)), 0.0)

            # Scoring must also self-heal if memoized sfxn was corrupted beforehand.
            clean_res = tmol_worker.run_tmol_score(str(src_pdb), device="cpu", seed=0)
            sfxn.set_weight(tmol.ScoreType.fa_ljrep, 0.022)
            sfxn.set_weight(tmol.ScoreType.constraint, 2.5)
            healed_res = tmol_worker.run_tmol_score(str(src_pdb), device="cpu", seed=0)
            self.assertAlmostEqual(
                float(sfxn.get_weight(tmol.ScoreType.fa_ljrep)), 0.55, places=5
            )
            self.assertEqual(float(sfxn.get_weight(tmol.ScoreType.constraint)), 0.0)
            self.assertEqual(healed_res["bound_energy"], clean_res["bound_energy"])
            self.assertEqual(healed_res["interface_dG"], clean_res["interface_dG"])

    @unittest.skipUnless(importlib.util.find_spec("tmol") is not None, "tmol not importable in current Python")
    def test_no_optH_determinism_and_coordinate_preservation(self):
        import torch
        import tmol
        from functions import tmol_worker

        with tempfile.TemporaryDirectory() as tmp:
            src_pdb = _extract_sample_pdb(Path(tmp))
            # Verify run_tmol_score and run_tmol_check pass no_optH=True and deterministic packer_seed.
            recorded_calls = []
            orig_from_file = tmol.pose_stack_from_file

            def _spy_from_file(*args, **kwargs):
                recorded_calls.append(dict(kwargs))
                return orig_from_file(*args, **kwargs)

            with patch.object(tmol, "pose_stack_from_file", side_effect=_spy_from_file):
                res1 = tmol_worker.run_tmol_score(str(src_pdb), device="cpu", seed=7)
                res2 = tmol_worker.run_tmol_score(str(src_pdb), device="cpu", seed=7)
                chk = tmol_worker.run_tmol_check(pdb_file=str(src_pdb), device="cpu")

            self.assertEqual(len(recorded_calls), 3)
            self.assertTrue(recorded_calls[0].get("no_optH"))
            self.assertEqual(recorded_calls[0].get("packer_seed"), 7)
            self.assertTrue(recorded_calls[1].get("no_optH"))
            self.assertEqual(recorded_calls[1].get("packer_seed"), 7)
            self.assertTrue(recorded_calls[2].get("no_optH"))
            self.assertEqual(recorded_calls[2].get("packer_seed"), 0)
            self.assertTrue(math.isfinite(chk["test_energy"]))

            # Determinism across repeated calls with identical seed.
            for key in (
                "bound_energy",
                "separated_energy",
                "binder_score",
                "interface_dG",
                "interface_interface_hbonds",
                "interface_delta_unsat_hbonds",
            ):
                self.assertEqual(res1[key], res2[key], f"Non-deterministic {key}")

            # Verify no_optH=True does NOT mutate Asn/Gln/His coordinates on an already-protonated PDB.
            parser = PDBParser(QUIET=True)
            pdb_struct = parser.get_structure("orig", str(src_pdb))
            ps_noopt = orig_from_file(str(src_pdb), torch.device("cpu"), no_optH=True, packer_seed=0)
            coords_np = ps_noopt.coords[0].detach().cpu().numpy()
            pdb_residues = [
                res
                for ch in pdb_struct[0]
                for res in ch
                if Polypeptide.is_aa(res, standard=True)
            ]
            nqh_checked = 0
            for blk_idx, res in enumerate(pdb_residues):
                if res.get_resname() not in ("ASN", "GLN", "HIS"):
                    continue
                bt = ps_noopt.block_type(0, blk_idx)
                offset = int(ps_noopt.block_coord_offset[0, blk_idx])
                for loc, atom in enumerate(bt.atoms):
                    if atom.name in res:
                        diff = float(
                            np.linalg.norm(coords_np[offset + loc] - res[atom.name].get_coord())
                        )
                        self.assertLess(
                            diff,
                            1e-2,
                            f"Coordinate mutated for {res.get_resname()} {res.id[1]} {atom.name}: {diff}",
                        )
                        nqh_checked += 1
            self.assertGreater(nqh_checked, 20)

    @unittest.skipUnless(importlib.util.find_spec("tmol") is not None, "tmol not importable in current Python")
    def test_hbond_params_specificity_and_no_floor(self):
        import torch
        import tmol
        from functions import tmol_worker

        with tempfile.TemporaryDirectory() as tmp:
            src_pdb = _extract_sample_pdb(Path(tmp))
            ps = tmol.pose_stack_from_file(
                str(src_pdb), torch.device("cpu"), no_optH=True, packer_seed=0
            )
            sfxn = tmol_worker._get_clean_beta2016_score_function(torch.device("cpu"))
            sfxn.render_block_pair_scoring_module(ps)
            coords_np = ps.coords[0].detach().cpu().numpy()

            by_name = {}
            for blk_idx in range(ps.max_n_blocks):
                bt = ps.block_type(0, blk_idx)
                by_name.setdefault(bt.name, blk_idx)

            # PRO: zero donors, only O as acceptor (never N).
            pro_dh, pro_acc, _ = tmol_worker._extract_polar_residue_geometry(
                ps, coords_np, by_name["PRO"]
            )
            bt_pro = ps.block_type(0, by_name["PRO"])
            self.assertEqual(pro_dh, [])
            self.assertEqual([bt_pro.atoms[a].name for a, _ in pro_acc], ["O"])

            # MET: only O as acceptor (never SD or N).
            met_dh, met_acc, _ = tmol_worker._extract_polar_residue_geometry(
                ps, coords_np, by_name["MET"]
            )
            bt_met = ps.block_type(0, by_name["MET"])
            self.assertEqual([bt_met.atoms[a].name for a, _ in met_acc], ["O"])
            self.assertEqual([(bt_met.atoms[d].name, bt_met.atoms[h].name) for d, h in met_dh], [("N", "H")])

            # ARG: all 6 polar donor Hs present; ONLY backbone O is an acceptor (never NE/NH1/NH2/N).
            arg_dh, arg_acc, _ = tmol_worker._extract_polar_residue_geometry(
                ps, coords_np, by_name["ARG"]
            )
            bt_arg = ps.block_type(0, by_name["ARG"])
            self.assertEqual([bt_arg.atoms[a].name for a, _ in arg_acc], ["O"])
            self.assertEqual(len(arg_dh), 6)

            # LYS: 4 polar donor Hs (N-H + NZ-HZ1/2/3); ONLY O is an acceptor (never NZ/N).
            lys_dh, lys_acc, _ = tmol_worker._extract_polar_residue_geometry(
                ps, coords_np, by_name["LYS"]
            )
            bt_lys = ps.block_type(0, by_name["LYS"])
            self.assertEqual([bt_lys.atoms[a].name for a, _ in lys_acc], ["O"])
            self.assertEqual(len(lys_dh), 4)

            # SER: both N and OG donate; O and OG accept.
            ser_dh, ser_acc, _ = tmol_worker._extract_polar_residue_geometry(
                ps, coords_np, by_name["SER"]
            )
            bt_ser = ps.block_type(0, by_name["SER"])
            self.assertEqual({bt_ser.atoms[a].name for a, _ in ser_acc}, {"O", "OG"})
            self.assertEqual({bt_ser.atoms[d].name for d, _ in ser_dh}, {"N", "OG"})

            # No max(count, 1) floor: well-separated residues must return 0, never 1.
            shifted_coords = coords_np.copy()
            off_b = int(ps.block_coord_offset[0, by_name["ARG"]])
            shifted_coords[off_b : off_b + bt_arg.n_atoms] += np.array([100.0, 0.0, 0.0])
            self.assertEqual(
                tmol_worker._count_atomic_hbonds_in_pair(
                    ps, shifted_coords, by_name["ASP"], by_name["ARG"]
                ),
                0,
            )

    @unittest.skipUnless(importlib.util.find_spec("tmol") is not None, "tmol not importable in current Python")
    def test_buried_unsat_hbonds_three_regimes_and_real_complex(self):
        import torch
        import tmol
        from functions import tmol_worker

        with tempfile.TemporaryDirectory() as tmp:
            src_pdb = _extract_sample_pdb(Path(tmp))
            ps_ref = tmol.pose_stack_from_file(
                str(src_pdb), torch.device("cpu"), no_optH=True, packer_seed=0
            )
            sfxn = tmol_worker._get_clean_beta2016_score_function(torch.device("cpu"))
            sfxn.render_block_pair_scoring_module(ps_ref)

            # Real PDL1 complex: bound has buried unsats and H-bonds; 50 A separation has 0 of both.
            ma_ref, mb_ref = tmol_worker._resolve_chain_masks(ps_ref, "B", "A")
            unsat_bound = tmol_worker._count_buried_unsat_hbonds(ps_ref, sfxn, ma_ref, mb_ref)
            self.assertGreaterEqual(unsat_bound, 1)

            ps_sep = ps_ref.clone()
            cm_b = tmol_worker.res_mask_to_coord_mask(ps_sep, mb_ref)
            sc = ps_sep.coords.clone()
            sc[:, cm_b[0], 0] += 50.0
            ps_sep.coords = sc
            self.assertEqual(
                tmol_worker._count_buried_unsat_hbonds(ps_sep, sfxn, ma_ref, mb_ref), 0
            )

            # Controlled 3-regime synthetic test using real PRO (single polar atom O) and ALA BlockTypes:
            #   1) Exposed polar O -> 0 unsats
            #   2) Buried unsatisfied polar O -> 1 unsat
            #   3) Buried polar O satisfied by linear N-H...O H-bond -> 0 unsats
            pro_idx = next(
                i for i in range(ps_ref.max_n_blocks) if ps_ref.block_type(0, i).name == "PRO"
            )
            ala_idx = next(
                i for i in range(ps_ref.max_n_blocks) if ps_ref.block_type(0, i).name == "ALA"
            )
            bt_pro = ps_ref.block_type(0, pro_idx)
            bt_ala = ps_ref.block_type(0, ala_idx)

            o_off = int(ps_ref.block_coord_offset[0, pro_idx])
            pro_c0 = ps_ref.coords[0, o_off : o_off + bt_pro.n_atoms].detach().cpu().numpy().copy()
            o_loc = next(i for i, a in enumerate(bt_pro.atoms) if a.name == "O")
            c_loc = next(i for i, a in enumerate(bt_pro.atoms) if a.name == "C")
            pro_c0 -= pro_c0[o_loc]
            ex = pro_c0[o_loc] - pro_c0[c_loc]
            ex /= np.linalg.norm(ex)
            tmp_v = np.array([0.0, 1.0, 0.0]) if abs(ex[1]) < 0.9 else np.array([0.0, 0.0, 1.0])
            ey = np.cross(ex, tmp_v)
            ey /= np.linalg.norm(ey)
            ez = np.cross(ex, ey)
            pro_a = pro_c0 @ np.stack([ex, ey, ez], axis=0).T  # O at origin, C along -X

            ring_inds = [i for i, a in enumerate(bt_pro.atoms) if a.name in ("CA", "CB", "CG", "CD")]
            base_cage = pro_a - np.mean(pro_a[ring_inds], axis=0)
            uo = base_cage[o_loc] / np.linalg.norm(base_cage[o_loc])
            tv = np.array([0.0, 1.0, 0.0]) if abs(uo[1]) < 0.9 else np.array([0.0, 0.0, 1.0])
            vy = np.cross(uo, tv)
            vy /= np.linalg.norm(vy)
            vz = np.cross(uo, vy)
            base_cage = base_cage @ np.stack([uo, vy, vz], axis=0).T

            def _rot_x_to(direction):
                d = np.asarray(direction, dtype=np.float64)
                d /= np.linalg.norm(d)
                ref = np.array([0.0, 1.0, 0.0]) if abs(d[1]) < 0.9 else np.array([0.0, 0.0, 1.0])
                y = np.cross(d, ref)
                y /= np.linalg.norm(y)
                z = np.cross(d, y)
                return np.stack([d, y, z], axis=1)

            cage_dirs = [
                [1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1],
                [1, 1, 0], [1, -1, 0], [1, 0, 1], [1, 0, -1],
            ]
            cage_blocks = []
            for d in cage_dirs:
                dv = np.asarray(d, dtype=np.float64)
                dv /= np.linalg.norm(dv)
                cage_blocks.append((bt_pro, (base_cage @ _rot_x_to(dv).T) + 2.9 * dv))

            def _make_stub_stack(blocks_a, blocks_b):
                all_blks = blocks_a + blocks_b
                coords_list, offsets, cur = [], [], 0
                for bt, c in all_blks:
                    offsets.append(cur)
                    coords_list.append(c)
                    cur += bt.n_atoms
                coords = torch.tensor(np.concatenate(coords_list, axis=0)[None, :, :], dtype=torch.float32)
                bti = torch.arange(len(all_blks), dtype=torch.int32)[None, :]
                bco = torch.tensor([offsets], dtype=torch.int32)
                ma = torch.tensor([[i < len(blocks_a) for i in range(len(all_blks))]], dtype=torch.bool)
                return (
                    SimpleNamespace(
                        coords=coords,
                        block_type_ind=bti,
                        block_coord_offset=bco,
                        block_type=lambda _pi, bi: all_blks[bi][0],
                    ),
                    ma,
                    ~ma,
                )

            # 1) Exposed polar O
            cage_far = [(bt, c + np.array([40.0, 0.0, 0.0])) for bt, c in cage_blocks]
            ps_exp, ma_e, mb_e = _make_stub_stack([(bt_pro, pro_a)], cage_far)
            self.assertEqual(tmol_worker._count_buried_unsat_hbonds(ps_exp, sfxn, ma_e, mb_e), 0)

            # 2) Buried unsatisfied polar O
            ps_bur, ma_u, mb_u = _make_stub_stack([(bt_pro, pro_a)], cage_blocks)
            self.assertEqual(tmol_worker._count_buried_unsat_hbonds(ps_bur, sfxn, ma_u, mb_u), 1)

            # 3) Buried polar O satisfied by linear ALA N-H...O H-bond
            ala_off = int(ps_ref.block_coord_offset[0, ala_idx])
            ala_c0 = ps_ref.coords[0, ala_off : ala_off + bt_ala.n_atoms].detach().cpu().numpy().copy()
            n_loc = next(i for i, a in enumerate(bt_ala.atoms) if a.name == "N")
            h_loc = next(i for i, a in enumerate(bt_ala.atoms) if a.name == "H")
            ala_c0 -= ala_c0[h_loc]
            uhn = ala_c0[n_loc] - ala_c0[h_loc]
            uhn /= np.linalg.norm(uhn)
            tv2 = np.array([0.0, 1.0, 0.0]) if abs(uhn[1]) < 0.9 else np.array([0.0, 0.0, 1.0])
            vy2 = np.cross(uhn, tv2)
            vy2 /= np.linalg.norm(vy2)
            vz2 = np.cross(uhn, vy2)
            ala_donor = ala_c0 @ np.stack([uhn, vy2, vz2], axis=0).T + np.array([1.90, 0.0, 0.0])
            ps_sat, ma_s, mb_s = _make_stub_stack([(bt_pro, pro_a)], [(bt_ala, ala_donor)] + cage_blocks[1:])
            self.assertEqual(tmol_worker._count_buried_unsat_hbonds(ps_sat, sfxn, ma_s, mb_s), 0)

    @unittest.skipUnless(importlib.util.find_spec("tmol") is not None, "tmol not importable in current Python")
    def test_finite_energy_checks_in_run_tmol_score(self):
        import torch
        from functions import tmol_worker

        with tempfile.TemporaryDirectory() as tmp:
            src_pdb = _extract_sample_pdb(Path(tmp))

            # Non-finite e_sep / interface_dG must raise RuntimeError.
            with patch.object(
                tmol_worker, "_compute_separated_dg", return_value=(-10.0, float("nan"))
            ):
                with self.assertRaisesRegex(RuntimeError, "Non-finite tmol separated_energy"):
                    tmol_worker.run_tmol_score(str(src_pdb), device="cpu", seed=0)

            with patch.object(
                tmol_worker, "_compute_separated_dg", return_value=(float("inf"), -100.0)
            ):
                with self.assertRaisesRegex(RuntimeError, "Non-finite tmol interface_dG"):
                    tmol_worker.run_tmol_score(str(src_pdb), device="cpu", seed=0)

            # Non-finite binder_score must raise RuntimeError.
            with patch.object(
                tmol_worker,
                "per_residue_block_pair_energies",
                side_effect=lambda pt: torch.full(
                    (1, pt.shape[1]), float("nan"), dtype=pt.dtype, device=pt.device
                ),
            ):
                with self.assertRaisesRegex(RuntimeError, "Non-finite tmol binder_score"):
                    tmol_worker.run_tmol_score(str(src_pdb), device="cpu", seed=0)

    def test_tmol_relax_batch_preserves_bfactors_and_falls_back_on_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src1 = _extract_sample_pdb(tmp_path)
            src2 = tmp_path / "pose2.pdb"
            shutil_src = src1.read_text()
            src2.write_text(shutil_src)
            _set_chain_bfactors(src1, {"A": 21.25, "B": 64.5})
            _set_chain_bfactors(src2, {"A": 19.75, "B": 91.0})

            out1 = tmp_path / "batch_out1.pdb"
            out2 = tmp_path / "batch_out2.pdb"
            pyrosetta_utils.pr_relax_batch(
                [(str(src1), str(out1)), (str(src2), str(out2))],
                use_pyrosetta=False,
                backend="tmol",
            )
            self.assertTrue(out1.is_file() and out2.is_file())
            self.assertLess(_ca_rmsd(src1, out1), 1.5)
            self.assertLess(_ca_rmsd(src2, out2), 1.5)
            self.assertEqual(calculate_clash_score(str(out1)), 0)
            self.assertEqual(calculate_clash_score(str(out2)), 0)

            parser = PDBParser(QUIET=True)
            s1 = parser.get_structure("s1", str(out1))[0]
            s2 = parser.get_structure("s2", str(out2))[0]
            self.assertAlmostEqual(
                next(r["CA"].get_bfactor() for r in s1["B"] if is_aa(r, standard=True)),
                64.5,
                places=2,
            )
            self.assertAlmostEqual(
                next(r["CA"].get_bfactor() for r in s2["B"] if is_aa(r, standard=True)),
                91.0,
                places=2,
            )

            perf = {}
            out_fb1 = tmp_path / "fb1.pdb"
            out_fb2 = tmp_path / "fb2.pdb"
            clean_fb_env = {
                k: v for k, v in os.environ.items()
                if k not in ("BINDCRAFT_STRICT_BACKEND", "BINDCRAFT_TMOL_NO_FALLBACK")
            }
            with patch.dict(os.environ, clean_fb_env, clear=True):
                with patch.object(tmol_utils, "_invoke_tmol_worker", side_effect=RuntimeError("batch-boom")) as mock_inv:
                    with patch.object(tmol_utils, "tmol_relax", return_value={"ok": True}) as mock_single:
                        tmol_utils.tmol_relax_batch(
                            [(str(src1), str(out_fb1)), (str(src2), str(out_fb2))],
                            perf_report=perf,
                        )
            self.assertEqual(mock_inv.call_count, 1)
            self.assertEqual(mock_single.call_count, 2)
            self.assertTrue(perf.get("used_batch_fallback"))
            self.assertIn("batch-boom", perf.get("batch_fallback_reason", ""))

    @unittest.skipUnless(importlib.util.find_spec("tmol") is not None, "tmol not importable in current Python")
    def test_rigid_rotation_and_translation_invariance(self):
        import torch
        import tmol
        from functions import tmol_worker

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src_pdb = _extract_sample_pdb(tmp_path)
            base_res = tmol_worker.run_tmol_score(str(src_pdb), device="cpu", seed=0)
            self.assertEqual(base_res["interface_delta_unsat_hbonds"], 4)
            self.assertEqual(base_res["interface_interface_hbonds"], 5)

            parser = PDBParser(QUIET=True)
            rng = np.random.default_rng(2026)

            # 1) Full end-to-end PDB rotation + translation invariance through run_tmol_score.
            for rot_idx in range(4):
                q_mat, _ = np.linalg.qr(rng.normal(size=(3, 3)))
                if np.linalg.det(q_mat) < 0:
                    q_mat[:, 0] = -q_mat[:, 0]
                t_vec = rng.uniform(-75.0, 75.0, size=3)

                struct = parser.get_structure(f"rot{rot_idx}", str(src_pdb))
                for atom in struct.get_atoms():
                    coord = np.asarray(atom.get_coord(), dtype=np.float64)
                    atom.set_coord((q_mat @ coord) + t_vec)

                rot_pdb = tmp_path / f"rotated_{rot_idx}.pdb"
                io_obj = PDBIO()
                io_obj.set_structure(struct)
                io_obj.save(str(rot_pdb))

                rot_res = tmol_worker.run_tmol_score(str(rot_pdb), device="cpu", seed=0)
                with self.subTest(rot_idx=rot_idx):
                    self.assertEqual(
                        rot_res["interface_delta_unsat_hbonds"],
                        base_res["interface_delta_unsat_hbonds"],
                    )
                    self.assertEqual(
                        rot_res["interface_interface_hbonds"],
                        base_res["interface_interface_hbonds"],
                    )
                    self.assertAlmostEqual(
                        rot_res["interface_dG"], base_res["interface_dG"], delta=0.75
                    )
                    self.assertAlmostEqual(
                        rot_res["binder_score"], base_res["binder_score"], delta=0.75
                    )

            # 2) Exact in-memory rigid transforms on PoseStack (no PDB 3-decimal rounding).
            ps = tmol.pose_stack_from_file(
                str(src_pdb), torch.device("cpu"), no_optH=True, packer_seed=0
            )
            sfxn = tmol_worker._get_clean_beta2016_score_function(torch.device("cpu"))
            bpm = sfxn.render_block_pair_scoring_module(ps)
            ma, mb = tmol_worker._resolve_chain_masks(ps, "B", "A")
            base_unsat = tmol_worker._count_buried_unsat_hbonds(ps, sfxn, ma, mb)
            base_hb = tmol_worker._count_interface_hbonds(
                ps, sfxn, bpm(ps.coords, sum_terms=False, apply_weights=True), ma, mb
            )
            for rot_idx in range(6):
                q_mat, _ = np.linalg.qr(rng.normal(size=(3, 3)))
                if np.linalg.det(q_mat) < 0:
                    q_mat[:, 0] = -q_mat[:, 0]
                t_vec = rng.uniform(-100.0, 100.0, size=3)
                ps_rot = ps.clone()
                c_np = ps.coords[0].detach().cpu().numpy().astype(np.float64)
                ps_rot.coords = torch.tensor(
                    ((c_np @ q_mat.T) + t_vec)[None, :, :], dtype=ps.coords.dtype
                )
                self.assertEqual(
                    tmol_worker._count_buried_unsat_hbonds(ps_rot, sfxn, ma, mb),
                    base_unsat,
                )
                self.assertEqual(
                    tmol_worker._count_interface_hbonds(
                        ps_rot, sfxn, bpm(ps_rot.coords, sum_terms=False, apply_weights=True), ma, mb
                    ),
                    base_hb,
                )

    @unittest.skipUnless(importlib.util.find_spec("tmol") is not None, "tmol not importable in current Python")
    def test_interchain_disulfide_does_not_explode_interface_dG(self):
        from Bio.PDB import Chain
        from functions import tmol_worker

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            src_pdb = _extract_sample_pdb(tmp_path)

            # Extract two non-clashing segments around PD-L1's native CYD(23)-CYD(97) disulfide
            # into separate chains A (residues 16..34) and B (residues 88..106).
            parser = PDBParser(QUIET=True)
            struct = parser.get_structure("ss", str(src_pdb))
            model = struct[0]
            res_a = [r for r in model["A"] if is_aa(r, standard=True)]
            del model["B"]

            seg_a = res_a[15:34]
            seg_b = res_a[87:106]
            for r in list(model["A"]):
                model["A"].detach_child(r.id)
            for idx, r in enumerate(seg_a, start=1):
                r.id = (" ", idx, " ")
                model["A"].add(r)

            ch_b = Chain.Chain("B")
            for idx, r in enumerate(seg_b, start=1):
                r.id = (" ", idx, " ")
                ch_b.add(r)
            model.add(ch_b)

            ss_pdb = tmp_path / "interchain_disulfide.pdb"
            io_obj = PDBIO()
            io_obj.set_structure(struct)
            io_obj.save(str(ss_pdb))

            stderr_buf = io.StringIO()
            with contextlib.redirect_stderr(stderr_buf):
                res = tmol_worker.run_tmol_score(
                    str(ss_pdb), binder_chain="B", target_chain="A", device="cpu", seed=0
                )

            # binder_score must match the bound-pose binder subtotal (consistent with Rosetta
            # TotalEnergyMetric on ChainSelector(binder_chain)), while interface_dG stays finite
            # and bounded via monomer-separated scoring.
            import torch
            import tmol

            ps_ss = tmol.pose_stack_from_file(
                str(ss_pdb), torch.device("cpu"), no_optH=True, packer_seed=0
            )
            sfxn = tmol_worker._get_clean_beta2016_score_function(torch.device("cpu"))
            pair_total = sfxn.render_block_pair_scoring_module(ps_ss)(
                ps_ss.coords, sum_terms=False, apply_weights=True
            ).sum(dim=0)
            _, mask_b = tmol_worker._resolve_chain_masks(ps_ss, binder_chain="B", target_chain="A")
            expected_bound_binder = float(
                tmol_worker.per_residue_block_pair_energies(pair_total)[mask_b].sum().item()
            )

            self.assertEqual(res["interchain_covalent_links"], 1)
            self.assertIn("Interchain covalent bond", stderr_buf.getvalue())
            self.assertIsNotNone(res["interface_dG"])
            self.assertIsNotNone(res["binder_score"])
            self.assertTrue(math.isfinite(res["interface_dG"]))
            self.assertTrue(math.isfinite(res["binder_score"]))
            self.assertAlmostEqual(res["binder_score"], expected_bound_binder, places=4)
            # Must be physically bounded (previously exploded to ~ -2.4e6 REU!).
            self.assertLess(abs(res["interface_dG"]), 500.0)
            self.assertLess(abs(res["binder_score"]), 500.0)

            # End-to-end through tmol_score_interface must propagate the finite monomer-separated dG.
            scores, _, _ = tmol_utils.tmol_score_interface(
                str(ss_pdb), binder_chain="B", use_subprocess=False, fallback_to_alt=False
            )
            self.assertAlmostEqual(scores["interface_dG"], round(res["interface_dG"], 2), places=2)
            self.assertAlmostEqual(scores["binder_score"], round(expected_bound_binder, 2), places=2)
            self.assertIsNone(scores["interface_packstat"])

            # If monomer scoring fails, interface_dG and dG_SASA_ratio propagate as None cleanly
            # while bound-pose binder_score is preserved.
            with patch.object(
                tmol_worker, "_compute_monomer_separated_dg", return_value=(None, None)
            ):
                scores_none, _, _ = tmol_utils.tmol_score_interface(
                    str(ss_pdb), binder_chain="B", use_subprocess=False, fallback_to_alt=True
                )
            self.assertIsNone(scores_none["interface_dG"])
            self.assertIsNone(scores_none["interface_dG_SASA_ratio"])
            self.assertAlmostEqual(
                scores_none["binder_score"], round(expected_bound_binder, 2), places=2
            )


_STAGED_DALPHABALL_CACHE = {}


def _find_runnable_dalphaball():
    """Return path to a native runnable DAlphaBall binary for this platform, or None."""
    candidate = os.environ.get("BINDCRAFT_DALPHABALL_PATH", "").strip()
    if not candidate:
        default_bin = ROOT / "functions" / "DAlphaBall.gcc"
        if default_bin.is_file():
            candidate = str(default_bin)
    if not candidate or not os.path.isfile(candidate):
        return None
    if candidate in _STAGED_DALPHABALL_CACHE:
        return _STAGED_DALPHABALL_CACHE[candidate]
    try:
        with open(candidate, "rb") as handle:
            magic = handle.read(4)
    except OSError:
        return None
    # ELF binaries cannot execute on macOS, and Mach-O binaries cannot execute on Linux.
    if magic == b"\x7fELF" and not sys.platform.startswith("linux"):
        return None
    if (
        magic in (b"\xcf\xfa\xed\xfe", b"\xfe\xed\xfa\xcf", b"\xce\xfa\xed\xfe", b"\xca\xfe\xba\xbe")
        and sys.platform != "darwin"
    ):
        return None
    if os.access(candidate, os.X_OK):
        _STAGED_DALPHABALL_CACHE[candidate] = candidate
        return candidate
    # Repo copy may lack +x on a fresh checkout; stage an executable copy outside the repo.
    import atexit
    import shutil

    tmp_dir = tempfile.mkdtemp(prefix="bindcraft_dalphaball_")
    atexit.register(shutil.rmtree, tmp_dir, True)
    staged = Path(tmp_dir) / Path(candidate).name
    staged.write_bytes(Path(candidate).read_bytes())
    staged.chmod(0o755)
    _STAGED_DALPHABALL_CACHE[candidate] = str(staged)
    return str(staged)


@unittest.skipUnless(
    tmol_utils.is_tmol_available() and pyrosetta_utils.PYROSETTA_AVAILABLE,
    "Parity test requires both tmol and PyRosetta",
)
class TmolPyRosettaParityTests(unittest.TestCase):
    _pyrosetta_initialized = False

    def setUp(self):
        self.addCleanup(tmol_utils.shutdown_tmol_worker)
        dalphaball = _find_runnable_dalphaball()
        if dalphaball is None:
            self.skipTest(
                "pyrosetta_utils.score_interface requires a native runnable DAlphaBall binary "
                "(set BINDCRAFT_DALPHABALL_PATH or run on Linux x86_64)"
            )
        if not TmolPyRosettaParityTests._pyrosetta_initialized:
            pr = pyrosetta_utils.load_pyrosetta()
            if pr is None:
                self.skipTest("PyRosetta could not be imported")
            flags = [
                "-ignore_unrecognized_res",
                "-ignore_zero_occupancy",
                "-mute all",
                f"-holes:dalphaball {dalphaball}",
                "-corrections::beta_nov16 true",
                "-relax:default_repeats 1",
            ]
            pr.init(" ".join(flags))
            TmolPyRosettaParityTests._pyrosetta_initialized = True

    def test_tmol_vs_pyrosetta_interface_scoring_parity(self):
        env_pdbs = os.environ.get("BINDCRAFT_PARITY_PDBS", "").strip()
        with tempfile.TemporaryDirectory() as tmp:
            if env_pdbs:
                pdb_paths = [Path(p.strip()) for p in env_pdbs.split(",") if p.strip()]
            else:
                pdb_paths = [_extract_sample_pdb(Path(tmp))]

            self.assertTrue(pdb_paths, "No PDB paths available for tmol vs PyRosetta parity test")

            metrics = (
                "interface_interface_hbonds",
                "interface_delta_unsat_hbonds",
                "interface_hbond_percentage",
                "interface_delta_unsat_hbonds_percentage",
                "interface_dG",
                "binder_score",
            )
            header = f"\n{'PDB':<36s} {'Metric':<38s} {'tmol':>10s} {'PyRosetta':>10s} {'Diff':>10s}"
            print(header)
            print("-" * len(header.lstrip("\n")))

            for pdb_path in pdb_paths:
                self.assertTrue(pdb_path.is_file(), f"Parity PDB not found: {pdb_path}")
                tmol_scores, _, _ = tmol_utils.tmol_score_interface(
                    str(pdb_path), binder_chain="B", fallback_to_alt=False
                )
                pr_scores, _, _ = pyrosetta_utils.score_interface(
                    str(pdb_path), binder_chain="B", use_pyrosetta=True, backend="pyrosetta"
                )

                for key in metrics:
                    t_val = tmol_scores.get(key)
                    p_val = pr_scores.get(key)
                    diff_str = (
                        f"{(float(t_val) - float(p_val)):+.2f}"
                        if (t_val is not None and p_val is not None)
                        else "N/A"
                    )
                    t_str = f"{t_val:.2f}" if isinstance(t_val, float) else str(t_val)
                    p_str = f"{p_val:.2f}" if isinstance(p_val, float) else str(p_val)
                    print(f"{pdb_path.name[:35]:<36s} {key:<38s} {t_str:>10s} {p_str:>10s} {diff_str:>10s}")

                with self.subTest(pdb=pdb_path.name):
                    tmol_hb = tmol_scores["interface_interface_hbonds"]
                    pr_hb = pr_scores["interface_interface_hbonds"]
                    tmol_unsat = tmol_scores["interface_delta_unsat_hbonds"]
                    pr_unsat = pr_scores["interface_delta_unsat_hbonds"]
                    tmol_dg = tmol_scores["interface_dG"]
                    pr_dg = pr_scores["interface_dG"]
                    tmol_binder = tmol_scores["binder_score"]
                    pr_binder = pr_scores["binder_score"]
                    tmol_nres = tmol_scores["interface_nres"]

                    self.assertIsNone(tmol_scores["interface_packstat"])
                    self.assertTrue(math.isfinite(tmol_hb) and tmol_hb >= 0)
                    self.assertTrue(math.isfinite(pr_hb) and pr_hb >= 0)
                    self.assertTrue(math.isfinite(tmol_unsat) and tmol_unsat >= 0)
                    self.assertTrue(math.isfinite(pr_unsat) and pr_unsat >= 0)
                    self.assertTrue(math.isfinite(tmol_dg) and math.isfinite(pr_dg))
                    self.assertTrue(math.isfinite(tmol_binder) and math.isfinite(pr_binder))

                    if tmol_nres and tmol_nres > 0:
                        self.assertAlmostEqual(
                            tmol_scores["interface_hbond_percentage"],
                            round((tmol_hb / tmol_nres) * 100.0, 2),
                            delta=0.05,
                        )
                        self.assertAlmostEqual(
                            tmol_scores["interface_delta_unsat_hbonds_percentage"],
                            round((tmol_unsat / tmol_nres) * 100.0, 2),
                            delta=0.05,
                        )

                    hb_tol = max(2, int(round(0.35 * max(pr_hb, 1))))
                    unsat_tol = max(2, int(round(0.45 * max(pr_unsat, 1))))
                    self.assertLessEqual(
                        abs(tmol_hb - pr_hb),
                        hb_tol,
                        f"{pdb_path.name}: H-bond mismatch tmol={tmol_hb} vs PyRosetta={pr_hb} (tol={hb_tol})",
                    )
                    self.assertLessEqual(
                        abs(tmol_unsat - pr_unsat),
                        unsat_tol,
                        f"{pdb_path.name}: Unsat H-bond mismatch tmol={tmol_unsat} vs PyRosetta={pr_unsat} (tol={unsat_tol})",
                    )

                    # Bounded energy parity guards against scorefunction regressions (e.g. fa_ljrep leak).
                    if abs(pr_dg) >= 10.0:
                        self.assertEqual(
                            math.copysign(1.0, tmol_dg),
                            math.copysign(1.0, pr_dg),
                            f"{pdb_path.name}: interface_dG sign mismatch tmol={tmol_dg} vs PyRosetta={pr_dg}",
                        )
                    dg_tol = max(15.0, 0.35 * abs(pr_dg))
                    self.assertLessEqual(
                        abs(tmol_dg - pr_dg),
                        dg_tol,
                        f"{pdb_path.name}: interface_dG mismatch tmol={tmol_dg} vs PyRosetta={pr_dg} (tol={dg_tol:.2f})",
                    )

                    if abs(pr_binder) >= 10.0:
                        self.assertEqual(
                            math.copysign(1.0, tmol_binder),
                            math.copysign(1.0, pr_binder),
                            f"{pdb_path.name}: binder_score sign mismatch tmol={tmol_binder} vs PyRosetta={pr_binder}",
                        )
                    binder_tol = max(45.0, 0.45 * abs(pr_binder))
                    self.assertLessEqual(
                        abs(tmol_binder - pr_binder),
                        binder_tol,
                        f"{pdb_path.name}: binder_score mismatch tmol={tmol_binder} vs PyRosetta={pr_binder} (tol={binder_tol:.2f})",
                    )


if __name__ == "__main__":
    unittest.main()
