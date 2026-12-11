# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Unit and subprocess contract tests for the Epoch 0 product seam architecture."""
from __future__ import annotations

import ast
import copy
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from functions import (
    af2_kernels_pallas,
    af2_loss_patches,
    af2_padding,
    colabdesign_utils,
    contracts,
    cuda_policy,
    cuda_stream_runner,
    cuda_utils,
    design_loop,
    mpnn_patches,
    pyrosetta_utils,
    relax_backends,
    runtime_lifecycle,
    val_scan,
    xla_flags,
)
from tests.test_cuda_kernels import _restore_cuda_patch_state, _snapshot_cuda_patch_state

ROOT = Path(__file__).resolve().parents[1]


class TestXlaFlagsPreservation(unittest.TestCase):
    def test_merge_and_context_preserve_caller_flags_and_default_triton_flag(self):
        # 1. Unset or empty XLA_FLAGS gets ColabDesign's default triton_gemm=false
        env: dict[str, str] = {}
        with xla_flags.preserve_xla_flags_for_colabdesign(env):
            env["XLA_FLAGS"] = "--xla_gpu_enable_triton_gemm=false"
        self.assertEqual(env["XLA_FLAGS"], "--xla_gpu_enable_triton_gemm=false")

        env_ws = {"XLA_FLAGS": "   "}
        with xla_flags.preserve_xla_flags_for_colabdesign(env_ws):
            env_ws["XLA_FLAGS"] = "--xla_gpu_enable_triton_gemm=false"
        self.assertEqual(env_ws["XLA_FLAGS"], "--xla_gpu_enable_triton_gemm=false")

        # 2. Caller flags without triton_gemm are restored verbatim + default appended
        env_caller = {"XLA_FLAGS": "--xla_gpu_autotune_level=0 --xla_dump_to=/tmp/hlo"}
        with xla_flags.preserve_xla_flags_for_colabdesign(env_caller):
            env_caller["XLA_FLAGS"] = "--xla_gpu_enable_triton_gemm=false"
        self.assertEqual(
            env_caller["XLA_FLAGS"],
            "--xla_gpu_autotune_level=0 --xla_dump_to=/tmp/hlo --xla_gpu_enable_triton_gemm=false",
        )

        # 3. Caller flags that explicitly specify triton_gemm are preserved verbatim (no duplicate)
        for explicit in (
            "--xla_gpu_enable_triton_gemm=true",
            "--xla_gpu_autotune_level=0 --xla_gpu_enable_triton_gemm=true",
            "--xla_gpu_enable_triton_gemm=false",
            "--xla_gpu_enable_triton_gemm",
            "--noxla_gpu_enable_triton_gemm",
        ):
            with self.subTest(explicit=explicit):
                env_exp = {"XLA_FLAGS": explicit}
                with xla_flags.preserve_xla_flags_for_colabdesign(env_exp):
                    env_exp["XLA_FLAGS"] = "--xla_gpu_enable_triton_gemm=false"
                self.assertEqual(env_exp["XLA_FLAGS"], explicit)

        # 4. Exception inside context restores exact pre-existing env state
        env_err = {"XLA_FLAGS": "--xla_gpu_autotune_level=2"}
        with self.assertRaises(RuntimeError):
            with xla_flags.preserve_xla_flags_for_colabdesign(env_err):
                env_err["XLA_FLAGS"] = "--xla_gpu_enable_triton_gemm=false"
                raise RuntimeError("boom")
        self.assertEqual(env_err["XLA_FLAGS"], "--xla_gpu_autotune_level=2")

        env_err_unset: dict[str, str] = {}
        with self.assertRaises(RuntimeError):
            with xla_flags.preserve_xla_flags_for_colabdesign(env_err_unset):
                env_err_unset["XLA_FLAGS"] = "--xla_gpu_enable_triton_gemm=false"
                raise RuntimeError("boom")
        self.assertNotIn("XLA_FLAGS", env_err_unset)

    def test_colabdesign_utils_import_preserves_xla_flags_in_fresh_subprocess(self):
        with tempfile.TemporaryDirectory() as tmp_mpl:
            cases = (
                ("unset", None, "--xla_gpu_enable_triton_gemm=false"),
                (
                    "caller_other_flags",
                    "--xla_gpu_autotune_level=0 --xla_gpu_force_compilation_parallelism=4",
                    "--xla_gpu_autotune_level=0 --xla_gpu_force_compilation_parallelism=4 --xla_gpu_enable_triton_gemm=false",
                ),
                (
                    "caller_explicit_triton_true",
                    "--xla_gpu_autotune_level=0 --xla_gpu_enable_triton_gemm=true",
                    "--xla_gpu_autotune_level=0 --xla_gpu_enable_triton_gemm=true",
                ),
            )
            for label, input_flags, expected_flags in cases:
                with self.subTest(case=label):
                    env = dict(os.environ)
                    env["PYTHONPATH"] = str(ROOT)
                    env["MPLCONFIGDIR"] = tmp_mpl
                    if input_flags is None:
                        env.pop("XLA_FLAGS", None)
                    else:
                        env["XLA_FLAGS"] = input_flags
                    proc = subprocess.run(
                        [
                            sys.executable,
                            "-c",
                            "import os, functions.colabdesign_utils; print(os.environ.get('XLA_FLAGS', ''))",
                        ],
                        cwd=str(ROOT),
                        env=env,
                        capture_output=True,
                        text=True,
                    )
                    self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
                    got = proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else ""
                    self.assertEqual(got, expected_flags)

    def test_colabdesign_utils_ast_wraps_colabdesign_imports_in_preserve_xla_flags(self):
        tree = ast.parse((ROOT / "functions" / "colabdesign_utils.py").read_text(encoding="utf-8"))
        xla_import_line = None
        with_line = None
        bare_colabdesign_lines: list[int] = []

        for node in tree.body:
            if (
                isinstance(node, ast.ImportFrom)
                and node.module == "xla_flags"
                and any(alias.name == "preserve_xla_flags_for_colabdesign" for alias in node.names)
            ):
                xla_import_line = node.lineno
            elif isinstance(node, ast.With):
                for item in node.items:
                    if (
                        isinstance(item.context_expr, ast.Call)
                        and isinstance(item.context_expr.func, ast.Name)
                        and item.context_expr.func.id == "preserve_xla_flags_for_colabdesign"
                    ):
                        with_line = node.lineno
            elif isinstance(node, ast.ImportFrom) and node.module and node.module.split(".")[0] == "colabdesign":
                bare_colabdesign_lines.append(node.lineno)
            elif isinstance(node, ast.Import) and any(
                alias.name.split(".")[0] == "colabdesign" for alias in node.names
            ):
                bare_colabdesign_lines.append(node.lineno)

        self.assertIsNotNone(xla_import_line, "preserve_xla_flags_for_colabdesign must be imported at top level")
        self.assertIsNotNone(with_line, "colabdesign imports must be wrapped in preserve_xla_flags_for_colabdesign()")
        self.assertLess(xla_import_line, with_line)
        self.assertEqual(bare_colabdesign_lines, [], f"Unwrapped top-level colabdesign imports: {bare_colabdesign_lines}")


class TestPerLaneInstallersAndDynamicLookups(unittest.TestCase):
    def setUp(self):
        from colabdesign.af import design as af_design
        from colabdesign.af import model as af_model_mod
        from colabdesign.af.alphafold.model import data as af_data
        from colabdesign.shared import model as shared_model

        self._orig_installed = colabdesign_utils._RUNTIME_OPTS_INSTALLED
        self._orig_get_params = af_data.get_model_haiku_params
        self._orig_get_model = af_model_mod.mk_af_model._get_model
        self._orig_single = af_design._af_design._single
        self._orig_single_prev = getattr(af_design._af_design, "_single_prev", None)
        self._orig_recycle = af_design._af_design._recycle
        self._orig_run = af_design._af_design.run
        self._orig_save_results = af_design._af_design._save_results
        self._orig_step = af_design._af_design.step
        self._orig_design = af_design._af_design.design
        self._orig_predict = af_design._af_design.predict
        self._orig_design_semigreedy = af_design._af_design.design_semigreedy
        self._orig_norm_seq_grad = shared_model.design_model._norm_seq_grad
        self._orig_set_opt = shared_model.design_model.set_optimizer

    def tearDown(self):
        from colabdesign.af import design as af_design
        from colabdesign.af import model as af_model_mod
        from colabdesign.af.alphafold.model import data as af_data
        from colabdesign.shared import model as shared_model

        af_data.get_model_haiku_params = self._orig_get_params
        af_model_mod.mk_af_model._get_model = self._orig_get_model
        af_design._af_design._single = self._orig_single
        if self._orig_single_prev is None:
            if hasattr(af_design._af_design, "_single_prev"):
                delattr(af_design._af_design, "_single_prev")
        else:
            af_design._af_design._single_prev = self._orig_single_prev
        af_design._af_design._recycle = self._orig_recycle
        af_design._af_design.run = self._orig_run
        af_design._af_design._save_results = self._orig_save_results
        af_design._af_design.step = self._orig_step
        af_design._af_design.design = self._orig_design
        af_design._af_design.predict = self._orig_predict
        af_design._af_design.design_semigreedy = self._orig_design_semigreedy
        shared_model.design_model._norm_seq_grad = self._orig_norm_seq_grad
        shared_model.design_model.set_optimizer = self._orig_set_opt
        colabdesign_utils._RUNTIME_OPTS_INSTALLED = self._orig_installed

    def test_deterministic_order_idempotence_and_reset(self):
        from colabdesign.af import design as af_design
        from colabdesign.af import model as af_model_mod
        from colabdesign.af.alphafold.model import data as af_data
        from colabdesign.shared import model as shared_model

        call_order: list[tuple[str, object]] = []
        orig_a1 = runtime_lifecycle.install_param_cache_hooks
        orig_a3 = af2_loss_patches.install_model_loss_hooks
        orig_a2 = design_loop.install_design_loop_hooks
        orig_b1 = val_scan.install_validation_recycle_hooks

        colabdesign_utils._RUNTIME_OPTS_INSTALLED = False
        with (
            patch.object(
                runtime_lifecycle,
                "install_param_cache_hooks",
                side_effect=lambda mod=None: (call_order.append(("A1", mod)), orig_a1(mod))[1],
            ),
            patch.object(
                af2_loss_patches,
                "install_model_loss_hooks",
                side_effect=lambda mod=None: (call_order.append(("A3", mod)), orig_a3(mod))[1],
            ),
            patch.object(
                design_loop,
                "install_design_loop_hooks",
                side_effect=lambda mod=None: (call_order.append(("A2", mod)), orig_a2(mod))[1],
            ),
            patch.object(
                val_scan,
                "install_validation_recycle_hooks",
                side_effect=lambda mod=None: (call_order.append(("B1", mod)), orig_b1(mod))[1],
            ),
        ):
            colabdesign_utils._install_colabdesign_runtime_optimizations()
            self.assertEqual([tag for tag, _ in call_order], ["A1", "A3", "A2", "B1"])
            self.assertTrue(all(mod is colabdesign_utils for _, mod in call_order))
            self.assertTrue(colabdesign_utils._RUNTIME_OPTS_INSTALLED)

            # Second call is gated by _RUNTIME_OPTS_INSTALLED
            colabdesign_utils._install_colabdesign_runtime_optimizations()
            self.assertEqual(len(call_order), 4)

            # Resetting _RUNTIME_OPTS_INSTALLED = False re-invokes all 4 idempotent installers
            colabdesign_utils._RUNTIME_OPTS_INSTALLED = False
            colabdesign_utils._install_colabdesign_runtime_optimizations()
            self.assertEqual([tag for tag, _ in call_order], ["A1", "A3", "A2", "B1", "A1", "A3", "A2", "B1"])

        # Direct repeated per-lane calls preserve exact installed function identities (no double wrapping)
        snap_before = (
            af_data.get_model_haiku_params,
            af_model_mod.mk_af_model._get_model,
            af_design._af_design._single,
            af_design._af_design._single_prev,
            af_design._af_design._recycle,
            af_design._af_design.run,
            af_design._af_design._save_results,
            af_design._af_design.step,
            af_design._af_design.design,
            af_design._af_design.predict,
            af_design._af_design.design_semigreedy,
            shared_model.design_model._norm_seq_grad,
            shared_model.design_model.set_optimizer,
        )
        self.assertTrue(runtime_lifecycle.install_param_cache_hooks(colabdesign_utils))
        self.assertTrue(af2_loss_patches.install_model_loss_hooks(colabdesign_utils))
        self.assertTrue(design_loop.install_design_loop_hooks(colabdesign_utils))
        self.assertTrue(val_scan.install_validation_recycle_hooks(colabdesign_utils))
        snap_after = (
            af_data.get_model_haiku_params,
            af_model_mod.mk_af_model._get_model,
            af_design._af_design._single,
            af_design._af_design._single_prev,
            af_design._af_design._recycle,
            af_design._af_design.run,
            af_design._af_design._save_results,
            af_design._af_design.step,
            af_design._af_design.design,
            af_design._af_design.predict,
            af_design._af_design.design_semigreedy,
            shared_model.design_model._norm_seq_grad,
            shared_model.design_model.set_optimizer,
        )
        for fn_before, fn_after in zip(snap_before, snap_after):
            self.assertIs(fn_before, fn_after)

    def test_shared_containers_and_dynamic_patch_object_lookups(self):
        from colabdesign.af.alphafold.model import data as af_data

        params_dict_before = colabdesign_utils._SHARED_AF_PARAMS
        opt_dict_before = colabdesign_utils._SHARED_OPT_CACHE
        mpnn_dict_before = colabdesign_utils._MPNN_MODEL_CACHE

        calls: list[str] = []

        def fake_loader(model_name, data_dir=".", fuse=None):
            calls.append(model_name)
            return {"w": len(calls)}

        colabdesign_utils._SHARED_AF_PARAMS.clear()
        try:
            af_data.get_model_haiku_params = fake_loader
            colabdesign_utils._RUNTIME_OPTS_INSTALLED = False
            colabdesign_utils._install_colabdesign_runtime_optimizations()

            # Uses the exact same _SHARED_AF_PARAMS dict object on colabdesign_utils
            res1 = af_data.get_model_haiku_params("m_epoch0", data_dir=".", fuse=True)
            self.assertIs(colabdesign_utils._SHARED_AF_PARAMS, params_dict_before)
            self.assertIs(colabdesign_utils._SHARED_OPT_CACHE, opt_dict_before)
            self.assertIs(colabdesign_utils._MPNN_MODEL_CACHE, mpnn_dict_before)
            self.assertEqual(len(colabdesign_utils._SHARED_AF_PARAMS), 1)

            # Dynamic lookup of patch.object(colabdesign_utils, "_tree_has_deleted_array")
            with patch.object(colabdesign_utils, "_tree_has_deleted_array", return_value=True) as deleted_spy:
                res2 = af_data.get_model_haiku_params("m_epoch0", data_dir=".", fuse=True)
                self.assertEqual(deleted_spy.call_count, 1)
                self.assertIsNot(res2, res1)
                self.assertEqual(len(calls), 2)

            # Dynamic lookup in retire_runtime_caches
            with (
                patch.object(colabdesign_utils.jax, "clear_caches") as clear_jax,
                patch.object(colabdesign_utils, "_clear_metal_cache") as clear_metal,
            ):
                runtime_lifecycle.retire_runtime_caches(colabdesign_utils)
                self.assertEqual(clear_jax.call_count, 1)
                self.assertEqual(clear_metal.call_count, 1)

            # Dynamic lookup inside design_loop._single & val_scan._recycle
            from colabdesign.af import design as af_design
            from colabdesign.shared.utils import Key
            import jax.numpy as jnp
            import numpy as np

            class _MiniModel(af_design._af_design):
                def __init__(self):
                    self._args = {"recycle_mode": "last", "clear_prev": True, "use_dgram": False, "use_initial_guess": False, "use_initial_atom_pos": False, "debug": False}
                    self.opt = {"num_recycles": 1}
                    self._callbacks = {"model": {"pre": [], "post": [], "loss": []}}
                    self._params = {"seq": np.ones((1, 2, 20), dtype=np.float32)}
                    self._inputs = {"residue_index": np.arange(4, dtype=np.int32)}
                    self.key = Key(seed=1).get
                    self._model = {
                        "fn": lambda p, mp, inp, k: (jnp.float32(1.0), {"prev": inp["prev"]}),
                        "grad_fn": lambda p, mp, inp, k: ((jnp.float32(1.0), {"prev": inp["prev"]}), {"seq": np.zeros_like(p["seq"])}),
                        "prev_fn": lambda p, mp, inp, k: inp["prev"],
                        "_fbc_prev_fn_compiled": False,
                    }

            mini = _MiniModel()
            with (
                patch.object(colabdesign_utils, "_normalize_device_inputs", wraps=colabdesign_utils._normalize_device_inputs) as norm_spy,
                patch.object(colabdesign_utils, "_should_use_lean_prev", return_value=True) as lean_spy,
                patch.dict(os.environ, {"FREEBINDCRAFT_VAL_FORILOOP": "0"}, clear=False),
            ):
                mini._recycle({}, num_recycles=1, backprop=True)
                self.assertEqual(lean_spy.call_count, 1)
                self.assertEqual(norm_spy.call_count, 2)
                self.assertTrue(mini._model["_fbc_prev_fn_compiled"])
        finally:
            colabdesign_utils._SHARED_AF_PARAMS.clear()


class TestCudaPolicyAndValidationOnlyPrep(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()

    def tearDown(self):
        _restore_cuda_patch_state(self._snap)

    def test_cuda_policy_preserves_exact_wave1_thresholds(self):
        expected_val_by_vram = {
            0.0: 384,
            12.0: 640,
            14.5: 640,
            16.0: 1024,
            22.0: 1024,
            41.5: 1280,
            42.0: 1280,
            60.0: 1536,
            80.0: 2048,
            96.0: 2048,
        }
        for vram, expected_val in expected_val_by_vram.items():
            expected_grad = contracts.recommended_cuda_unchunked_max_len(vram)
            self.assertEqual(cuda_policy.cuda_subbatch_threshold(effective_vram_gib=vram, validation_only=False), expected_grad)
            self.assertEqual(cuda_policy.cuda_subbatch_threshold(effective_vram_gib=vram, validation_only=True), expected_val)
            self.assertEqual(cuda_policy.recommended_unchunked_max_len(vram, validation_only=False), expected_grad)
            self.assertEqual(cuda_policy.recommended_unchunked_max_len(vram, validation_only=True), expected_val)
            self.assertGreaterEqual(expected_val, expected_grad)

        self.assertEqual(cuda_policy.cuda_subbatch_threshold(effective_vram_gib=96.0, validation_only=True, use_cueq_bf16=False), 384)

        cuda_utils._CUDA_UNCHUNKED_MAX_LEN = 768
        cuda_utils._CUDA_VAL_UNCHUNKED_MAX_LEN = None
        self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 768)
        self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 768)
        self.assertEqual(cuda_utils._cuda_subbatch_threshold(validation_only=False), 768)
        self.assertEqual(cuda_utils._cuda_subbatch_threshold(validation_only=True), 768)
        self.assertEqual(colabdesign_utils._cuda_subbatch_threshold(validation_only=False), 768)
        self.assertEqual(colabdesign_utils._cuda_subbatch_threshold(validation_only=True), 768)

    def test_cuda_prep_model_pops_validation_only_and_stamps_fbc_val_only(self):
        from colabdesign.af import prep as af_prep
        from colabdesign.af.alphafold.model import config as af_config

        cls = af_prep._af_prep
        cuda_utils.enable_cuda_unchunked_prep(max_len=512, require_cuda=False)
        cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"

        class _Runner:
            def __init__(self, cfg):
                self.config = cfg

        class _Dummy(cls):
            def __init__(self, lengths, cfg_obj):
                self._cfg = cfg_obj
                self._lengths = list(lengths)
                self.opt = {"a": 1}
                self.restart_kwargs: list[dict] = []
                self.built_cfgs: list[object] = []

            def _get_model(self, cfg):
                self.built_cfgs.append(cfg)
                return {"runner": _Runner(cfg), "fn": ("fn", len(self.built_cfgs))}

            def restart(self, **kwargs):
                self.restart_kwargs.append(dict(kwargs))

        # 1. Attribute/ConfigDict config (real ColabDesign model_1_multimer ConfigDict)
        shared_cfg = copy.deepcopy(af_config.model_config("model_1_multimer"))
        shared_cfg.model.global_config.bfloat16 = True
        shared_cfg.model.global_config.subbatch_size = 4

        seen_val_flags: list[bool] = []
        orig_thresh = cuda_utils._cuda_subbatch_threshold

        def _spy_thresh(*, validation_only: bool = False) -> int:
            seen_val_flags.append(validation_only)
            return orig_thresh(validation_only=validation_only)

        with patch.object(cuda_utils, "_cuda_subbatch_threshold", side_effect=_spy_thresh):
            d_obj = _Dummy([200, 100], shared_cfg)
            d_obj._prep_model(validation_only=True, seed=17)
            self.assertEqual(seen_val_flags[-1], True)
            self.assertEqual(d_obj.restart_kwargs[-1], {"seed": 17})
            self.assertNotIn("validation_only", d_obj.restart_kwargs[-1])
            self.assertIs(d_obj._cfg.model.global_config.fbc_val_only, True)
            self.assertTrue(af2_kernels_pallas.is_validation_only_config(d_obj._cfg.model.global_config))
            self.assertFalse(hasattr(shared_cfg.model.global_config, "fbc_val_only"))

            # Flip validation_only False -> triggers clean rebuild & stamps False
            d_obj._prep_model(seed=18)
            self.assertEqual(seen_val_flags[-1], False)
            self.assertEqual(d_obj.restart_kwargs[-1], {"seed": 18})
            self.assertIs(d_obj._cfg.model.global_config.fbc_val_only, False)
            self.assertFalse(af2_kernels_pallas.is_validation_only_config(d_obj._cfg.model.global_config))
            self.assertEqual(len(d_obj.built_cfgs), 2)

            # Same validation_only=False again does not spuriously rebuild
            d_obj._prep_model(seed=19)
            self.assertEqual(len(d_obj.built_cfgs), 2)

        # 2. Dict-like config
        dict_cfg = {"model": {"global_config": {"bfloat16": True, "subbatch_size": 4}}}
        d_dict = _Dummy([200, 100], dict_cfg)
        d_dict._prep_model(validation_only=True, rm_aa="C")
        self.assertEqual(d_dict.restart_kwargs[-1], {"rm_aa": "C"})
        self.assertIs(d_dict._cfg["model"]["global_config"]["fbc_val_only"], True)
        self.assertIsNone(d_dict._cfg["model"]["global_config"]["subbatch_size"])
        self.assertNotIn("fbc_val_only", dict_cfg["model"]["global_config"])

    def test_validation_model_runtime_passes_validation_only_true_to_threshold(self):
        from colabdesign import mk_afdesign_model

        settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text(encoding="utf-8"))
        pdb = str(ROOT / "example/ubiquitin_1ubq.pdb")
        rt = colabdesign_utils.ValidationModelRuntime()
        seen_kwargs: list[dict] = []

        def _spy_threshold(**kwargs):
            seen_kwargs.append(dict(kwargs))
            return 384

        with (
            patch.object(colabdesign_utils.jax, "default_backend", return_value="gpu"),
            patch.object(colabdesign_utils, "_cuda_subbatch_threshold", side_effect=_spy_threshold),
            patch.object(
                colabdesign_utils,
                "mk_afdesign_model",
                side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw),
            ),
        ):
            rt.get_complex_model(pdb, "A", pdb, 60, settings, True)
            rt.get_binder_model(60, settings, True)

        self.assertEqual(seen_kwargs, [{"validation_only": True}, {"validation_only": True}])


class TestOrthogonalSeamsAndInvariants(unittest.TestCase):
    def test_relax_backends_preserves_pyrosetta_contracts_and_delegates(self):
        self.assertEqual(pyrosetta_utils.VALID_SCORING_BACKENDS, ("pyrosetta", "openmm", "tmol"))
        seen: list[tuple] = []

        def _fake_fallback(pdb_in, pdb_out, *, use_pyrosetta=True, backend=None):
            seen.append((pdb_in, pdb_out, use_pyrosetta, backend))
            return "ok"

        self.assertEqual(
            relax_backends.dispatch_relax(
                "in.pdb", "out.pdb", use_pyrosetta=False, backend="tmol", fallback_fn=_fake_fallback
            ),
            "ok",
        )
        self.assertEqual(seen, [("in.pdb", "out.pdb", False, "tmol")])

        with self.assertRaises(ValueError):
            relax_backends.resolve_relax_backend("bogus-engine")
        with patch.dict(os.environ, {"BINDCRAFT_OMM_RELAX_BIN": "/nonexistent/omm-relax"}, clear=False):
            with self.assertRaises(relax_backends.OmmRelaxUnavailableError):
                relax_backends.dispatch_relax("in.pdb", "out.pdb", relax_backend="omm-cuda")

    def test_mpnn_padding_pallas_stream_seams_and_af2_graph_patches_loc(self):
        recorded: list[dict] = []

        class _FakeMpnn:
            def prep_inputs(self, **kwargs):
                recorded.append(kwargs)
                return "prepped"

        self.assertTrue(mpnn_patches.install_mpnn_hooks())
        self.assertEqual(
            mpnn_patches.prepare_mpnn_inputs(
                _FakeMpnn(), pdb_filename="traj.pdb", chain="A,B", fix_pos="A", rm_aa="C"
            ),
            "prepped",
        )
        self.assertEqual(recorded, [{"pdb_filename": "traj.pdb", "chain": "A,B", "fix_pos": "A", "rm_aa": "C"}])

        self.assertFalse(af2_padding.is_padding_enabled())
        self.assertEqual(af2_padding.select_padded_length(217), 217)
        self.assertEqual(af2_kernels_pallas.enable_pallas_validation_kernels(require_cuda=False), {})
        self.assertIsNone(af2_kernels_pallas.select_validation_attention_kernel(compute_capability=(12, 0), validation_only=True))
        self.assertFalse(cuda_stream_runner.is_multi_stream_enabled())
        self.assertEqual(cuda_stream_runner.run_monomer_predictions(lambda x: x * 2, [1, 2, 3]), [2, 4, 6])

        loc = len((ROOT / "functions" / "af2_graph_patches.py").read_text(encoding="utf-8").splitlines())
        self.assertLessEqual(loc, 350)

    def test_lint_repo_enforces_lazy_runtime_imports_for_all_seam_modules(self):
        import bindcraft_stdlib

        lint_repo = bindcraft_stdlib.load_stdlib_module("_test_epoch0_lint", "scripts/lint_repo.py", repo_root=ROOT)
        self.assertEqual(lint_repo.check_lazy_runtime_imports(), [])
        expected_seams = {
            "functions/xla_flags.py",
            "functions/runtime_lifecycle.py",
            "functions/design_loop.py",
            "functions/mpnn_patches.py",
            "functions/af2_loss_patches.py",
            "functions/cuda_policy.py",
            "functions/af2_padding.py",
            "functions/af2_kernels_pallas.py",
            "functions/val_scan.py",
            "functions/relax_backends.py",
            "functions/cuda_stream_runner.py",
        }
        self.assertTrue(expected_seams.issubset(set(lint_repo.SEAM_LAZY_RUNTIME_MODULES)))

        # Negative control: top-level heavy import in a seam module MUST be caught
        with tempfile.TemporaryDirectory() as tmp:
            fake_root = Path(tmp)
            (fake_root / "functions").mkdir(parents=True)
            (fake_root / "extras").mkdir(parents=True)
            (fake_root / "tests").mkdir(parents=True)
            (fake_root / "tests" / "test_cuda_kernels.py").write_text("# stub\n", encoding="utf-8")
            (fake_root / "functions" / "tmol_utils.py").write_text("# clean\n", encoding="utf-8")
            (fake_root / "functions" / "cuda_utils.py").write_text("# clean\n", encoding="utf-8")
            for rel in lint_repo.SEAM_LAZY_RUNTIME_MODULES:
                (fake_root / rel).write_text("# clean\n", encoding="utf-8")
            (fake_root / "functions" / "af2_kernels_pallas.py").write_text(
                "import jax\nimport colabfold_kernels\n", encoding="utf-8"
            )
            with patch.object(lint_repo, "ROOT", fake_root):
                errs = lint_repo.check_lazy_runtime_imports()
            self.assertTrue(
                any("af2_kernels_pallas.py" in e and "colabfold_kernels" in e and "jax" in e for e in errs),
                errs,
            )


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


if __name__ == "__main__":
    unittest.main()
