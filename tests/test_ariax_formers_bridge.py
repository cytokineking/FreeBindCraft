# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

from __future__ import annotations

import ast
import contextlib
import os
from pathlib import Path
import subprocess
import sys
import types
import unittest
from unittest import mock

import bindcraft_stdlib

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

bridge = bindcraft_stdlib.load_stdlib_module(
    "_test_ariax_formers_bridge", "functions/ariax_formers_bridge.py", repo_root=ROOT
)
design_workers = bindcraft_stdlib.load_design_workers(repo_root=ROOT)
cuda_mempool = bindcraft_stdlib.load_stdlib_module(
    "_test_cuda_mempool_afm", "functions/cuda_mempool.py", repo_root=ROOT
)


class TestAriaxFormersPolicyMatrix(unittest.TestCase):
    def test_cuda_arch_and_backend_resolution_matrix(self):
        # All 5 supported architectures auto-select ariax when installed
        for cc in ((8, 0), (8, 6), (8, 9), (9, 0), (12, 0)):
            with self.subTest(cc=cc):
                choice, reason = bridge.resolve_cuda_kernel_backend(
                    cc=cc, has_ariax_pkg=True, environ={}
                )
                self.assertEqual(choice, "ariax")
                self.assertEqual(reason, "auto_ariax_cuda")

        # Blackwell datacenter sm_100a (B200) and Volta/Turing auto-fallback to legacy
        for cc in ((10, 0), (7, 0), (7, 5)):
            with self.subTest(unsupported_cc=cc):
                choice, reason = bridge.resolve_cuda_kernel_backend(
                    cc=cc, has_ariax_pkg=True, environ={}
                )
                self.assertEqual(choice, "legacy")
                self.assertIn(f"sm_{cc[0]}{cc[1]}", reason)

        # Missing package auto-falls back to legacy
        choice, reason = bridge.resolve_cuda_kernel_backend(
            cc=(12, 0), has_ariax_pkg=False, environ={}
        )
        self.assertEqual((choice, reason), ("legacy", "ariax_formers_not_installed"))

        # Explicit overrides honored
        self.assertEqual(
            bridge.resolve_cuda_kernel_backend(
                cc=(12, 0), has_ariax_pkg=True, environ={"FREEBINDCRAFT_KERNEL_BACKEND": "legacy"}
            )[0],
            "legacy",
        )
        self.assertEqual(
            bridge.resolve_cuda_kernel_backend(
                cc=(12, 0), has_ariax_pkg=True, environ={"FREEBINDCRAFT_KERNEL_BACKEND": "off"}
            )[0],
            "off",
        )
        self.assertEqual(
            bridge.resolve_cuda_kernel_backend(
                cc=(12, 0), has_ariax_pkg=True, environ={"AFM_DISABLE": "1"}
            )[0],
            "legacy",
        )
        self.assertEqual(
            bridge.resolve_cuda_kernel_backend(
                cc=(12, 0), has_ariax_pkg=True, environ={"FREEBINDCRAFT_CUDA_FLASH_ATTN": "cueq"}
            )[0],
            "legacy",
        )

        # Explicit --kernel-backend ariax on unsupported B200 sm_100a fails loud
        with self.assertRaises(RuntimeError) as ctx:
            bridge.activate_cuda_ariax_formers(
                cc=(10, 0),
                environ={"FREEBINDCRAFT_KERNEL_BACKEND": "ariax"},
            )
        self.assertIn("ariax-formers is unavailable", str(ctx.exception))

    def test_tpu_and_metal_backend_resolution(self):
        self.assertEqual(
            bridge.resolve_tpu_kernel_backend(has_ariax_tpu=True, environ={}),
            ("ariax", "auto_ariax_tpu"),
        )
        # All Gen-5/6/7 Cloud TPUs (v5e, v5p, v6e) auto-enable ariax Mosaic;
        # older unsupported generations (e.g. v4) stay on legacy pallas_tpu unless explicitly overridden.
        for chip in ("v6e", "v5p", "v5e"):
            self.assertEqual(
                bridge.resolve_tpu_kernel_backend(chip_version=chip, has_ariax_tpu=True, environ={}),
                ("ariax", "auto_ariax_tpu"),
            )
        self.assertEqual(
            bridge.resolve_tpu_kernel_backend(chip_version="v4", has_ariax_tpu=True, environ={}),
            ("legacy", "tpu_chip_v4_prefers_legacy_pallas"),
        )
        self.assertEqual(
            bridge.resolve_tpu_kernel_backend(
                chip_version="v4",
                has_ariax_tpu=True,
                environ={"FREEBINDCRAFT_KERNEL_BACKEND": "ariax"},
            ),
            ("ariax", "explicit_ariax"),
        )
        self.assertEqual(
            bridge.resolve_tpu_kernel_backend(has_ariax_tpu=False, environ={}),
            ("legacy", "ariax_formers_tpu_not_installed"),
        )
        self.assertEqual(
            bridge.resolve_tpu_kernel_backend(
                has_ariax_tpu=True, environ={"FREEBINDCRAFT_KERNEL_BACKEND": "legacy"}
            ),
            ("legacy", "explicit_legacy"),
        )
        self.assertEqual(
            bridge.resolve_tpu_kernel_backend(
                has_ariax_tpu=True, environ={"FREEBINDCRAFT_TPU_FAST_KERNELS": "0"}
            )[0],
            "off",
        )

        # Metal fbc7 (caps=0x3ff) stays on FreeBindCraft legacy stack; M7/M8 (>=0x4000) promotes ariax
        choice_fbc7, reason_fbc7 = bridge.resolve_metal_kernel_backend(
            caps=0x3FF, has_ariax_metal=True, environ={}
        )
        self.assertEqual(choice_fbc7, "legacy")
        self.assertIn("0x3ff", reason_fbc7)

        choice_m7, reason_m7 = bridge.resolve_metal_kernel_backend(
            caps=0x43FF, has_ariax_metal=True, environ={}
        )
        self.assertEqual((choice_m7, reason_m7), ("ariax", "metal_m7_m8_native_trunk"))

    def test_design_workers_ariax_o2_and_preallocate_policy(self):
        pro6000 = {"cc_major": 12, "cc_minor": 0, "has_cueq_pkg": True, "has_ariax_formers_pkg": True}
        b200 = {"cc_major": 10, "cc_minor": 0, "has_cueq_pkg": True, "has_ariax_formers_pkg": True}
        self.assertEqual(design_workers._resolve_cuda_kernel_mode(pro6000, environ={}), "ariax_o2")
        self.assertEqual(
            design_workers._resolve_cuda_kernel_mode(
                pro6000, environ={"FREEBINDCRAFT_KERNEL_BACKEND": "legacy"}
            ),
            "cueq_o2",
        )
        self.assertEqual(design_workers._resolve_cuda_kernel_mode(b200, environ={}), "cueq_o2")

        # Quadratic memory envelope & unchunked caps match cueq_o2 identically
        self.assertEqual(
            design_workers.estimate_design_bfc_memory_gb(406, kernel_mode="ariax_o2"),
            design_workers.estimate_design_bfc_memory_gb(406, kernel_mode="cueq_o2"),
        )
        self.assertEqual(
            design_workers._effective_unchunked_cap_for_slice(
                45.0, kernel_mode="ariax_o2", worker_count=1, environ={}
            ),
            design_workers._effective_unchunked_cap_for_slice(
                45.0, kernel_mode="cueq_o2", worker_count=1, environ={}
            ),
        )

        # Preallocate disabled automatically for ariax_o2 unless user explicitly set it or disabled tape
        self.assertTrue(design_workers._should_disable_prealloc_for_ariax({}, kernel_mode="ariax_o2"))
        self.assertFalse(
            design_workers._should_disable_prealloc_for_ariax(
                {"XLA_PYTHON_CLIENT_PREALLOCATE": "true"}, kernel_mode="ariax_o2"
            )
        )
        self.assertFalse(
            design_workers._should_disable_prealloc_for_ariax(
                {"AFM_EXTERNAL_TAPE": "0"}, kernel_mode="ariax_o2"
            )
        )
        self.assertFalse(design_workers._should_disable_prealloc_for_ariax({}, kernel_mode="cueq_o2"))

        # cuda_async pairs with PREALLOCATE=false unless user explicitly set an allocator
        self.assertTrue(design_workers._should_use_cuda_async_for_ariax({}, kernel_mode="ariax_o2"))
        self.assertFalse(
            design_workers._should_use_cuda_async_for_ariax(
                {"XLA_PYTHON_CLIENT_ALLOCATOR": "bfc"}, kernel_mode="ariax_o2"
            )
        )
        self.assertFalse(
            design_workers._should_use_cuda_async_for_ariax(
                {"TF_FORCE_UNIFIED_MEMORY": "1"}, kernel_mode="ariax_o2"
            )
        )
        self.assertFalse(design_workers._should_use_cuda_async_for_ariax({}, kernel_mode="cueq_o2"))

    def test_ariax_external_tape_reserve_and_hopper_extra_fast_guard(self):
        # Single-worker reserve scales cleanly with total VRAM, length, and backend
        res_4090_c406_tmol = design_workers._compute_ariax_external_tape_reserve_gib(
            total_gb=24.0, residue_count=406, backend="tmol"
        )
        res_4090_c406_omm = design_workers._compute_ariax_external_tape_reserve_gib(
            total_gb=24.0, residue_count=406, backend="openmm"
        )
        res_pro6000_c406 = design_workers._compute_ariax_external_tape_reserve_gib(
            total_gb=96.0, residue_count=406, backend="tmol"
        )
        res_pro6000_768 = design_workers._compute_ariax_external_tape_reserve_gib(
            total_gb=96.0, residue_count=768, backend="tmol"
        )
        self.assertGreater(res_4090_c406_tmol, 9.0)
        self.assertGreater(res_4090_c406_tmol, res_4090_c406_omm)
        self.assertLess(res_pro6000_c406, 13.0)
        self.assertGreater(res_pro6000_768, res_pro6000_c406 + 3.0)

        # Multi-worker MPS rungs reserve only for unlaunched higher rungs (never double-counting)
        r0 = design_workers._compute_ariax_external_tape_reserve_gib(
            total_gb=96.0, residue_count=146, backend="tmol", co_tenants=3, rung=0, planned_fraction=0.27
        )
        r1 = design_workers._compute_ariax_external_tape_reserve_gib(
            total_gb=96.0, residue_count=146, backend="tmol", co_tenants=3, rung=1, planned_fraction=0.27
        )
        r2 = design_workers._compute_ariax_external_tape_reserve_gib(
            total_gb=96.0, residue_count=146, backend="tmol", co_tenants=3, rung=2, planned_fraction=0.27
        )
        self.assertGreater(r0, r1)
        self.assertGreater(r1, r2)
        self.assertAlmostEqual(r0 - r1, r1 - r2, delta=0.1)

        # Unified worker env sets cuda_async, AFM_CMDBUF=0, reserve, and Hopper AFM_SM90_EXTRA_FAST=0
        h100_env: dict[str, str] = {}
        design_workers._apply_ariax_cuda_worker_env(
            h100_env,
            user_env={},
            kernel_mode="ariax_o2",
            total_gb=80.0,
            residue_count=406,
            backend="tmol",
            cuda_cc=(9, 0),
        )
        self.assertEqual(h100_env["XLA_PYTHON_CLIENT_PREALLOCATE"], "false")
        self.assertEqual(h100_env["XLA_PYTHON_CLIENT_ALLOCATOR"], "cuda_async")
        self.assertEqual(h100_env["AFM_CMDBUF"], "0")
        self.assertEqual(h100_env["AFM_SM90_EXTRA_FAST"], "0")
        self.assertIn("AFM_EXTERNAL_TAPE_RESERVE_GIB", h100_env)

        # Non-Hopper Blackwell sm_120a does NOT set AFM_SM90_EXTRA_FAST, and user overrides win
        bw_env: dict[str, str] = {"AFM_EXTERNAL_TAPE_RESERVE_GIB": "15.0"}
        design_workers._apply_ariax_cuda_worker_env(
            bw_env,
            user_env={"AFM_EXTERNAL_TAPE_RESERVE_GIB": "15.0", "AFM_CMDBUF": "1"},
            kernel_mode="ariax_o2",
            total_gb=96.0,
            residue_count=406,
            backend="tmol",
            cuda_cc=(12, 0),
        )
        self.assertNotIn("AFM_SM90_EXTRA_FAST", bw_env)
        self.assertEqual(bw_env["AFM_EXTERNAL_TAPE_RESERVE_GIB"], "15.0")
        self.assertNotIn("AFM_CMDBUF", bw_env)

        # Bridge helper mirrors Hopper sm_90a guard
        self.assertTrue(bridge.should_disable_sm90_extra_fast((9, 0), environ={}))
        self.assertFalse(bridge.should_disable_sm90_extra_fast((12, 0), environ={}))
        self.assertFalse(
            bridge.should_disable_sm90_extra_fast((9, 0), environ={"AFM_SM90_EXTRA_FAST": "1"})
        )

    def test_cuda_mempool_releases_loaded_ariax_external_tape(self):
        called = []
        cleared = []
        fake_af2 = types.SimpleNamespace(release_external_tape_pool=lambda: called.append("af2"))
        fake_jax = types.SimpleNamespace(clear_caches=lambda: cleared.append(True))
        with mock.patch.dict(
            sys.modules, {"ariax_formers.af2": fake_af2, "jax": fake_jax}
        ):
            # Default mid-campaign trim (tmol/omm-cuda) must preserve active VMM tape for cached XLA executables
            res = cuda_mempool.trim_cuda_async_mempool(env={})
            self.assertFalse(res)
            self.assertEqual(called, [])
            self.assertEqual(cleared, [])
            # Explicit full-phase release (e.g. before cf-af3/Mol-1) releases VMM tape via ariax_formers.af2 and clears JAX caches
            res_rel = cuda_mempool.trim_cuda_async_mempool(env={}, release_external_tape=True)
            self.assertFalse(res_rel)
            self.assertEqual(called, ["af2"])
            self.assertEqual(cleared, [True])

    def test_no_private_ariax_formers_imports_and_explicit_api_ownership(self):
        """Static AST hygiene: zero private ariax_formers.*._* imports in functions/ and explicit-API ownership."""
        functions_dir = ROOT / "functions"
        violations: list[str] = []

        def _has_private_segment(dotted: str) -> bool:
            return any(seg.startswith("_") for seg in dotted.split(".") if seg)

        for path in sorted(functions_dir.rglob("*.py")):
            rel = path.relative_to(ROOT).as_posix()
            tree = ast.parse(path.read_text(encoding="utf-8"), filename=rel)
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    for alias in node.names:
                        if alias.name.startswith("ariax_formers") and _has_private_segment(alias.name):
                            violations.append(f"{rel}:{node.lineno}: import {alias.name}")
                elif isinstance(node, ast.ImportFrom):
                    mod = node.module or ""
                    if mod.startswith("ariax_formers"):
                        for alias in node.names:
                            full = f"{mod}.{alias.name}"
                            if _has_private_segment(full):
                                violations.append(f"{rel}:{node.lineno}: from {mod} import {alias.name}")
                elif isinstance(node, ast.Call):
                    fn = node.func
                    is_dyn_import = (
                        (isinstance(fn, ast.Attribute) and fn.attr == "import_module")
                        or (isinstance(fn, ast.Name) and fn.id in ("import_module", "__import__"))
                    )
                    if is_dyn_import and node.args:
                        arg0 = node.args[0]
                        if (
                            isinstance(arg0, ast.Constant)
                            and isinstance(arg0.value, str)
                            and arg0.value.startswith("ariax_formers")
                            and _has_private_segment(arg0.value)
                        ):
                            violations.append(f"{rel}:{node.lineno}: dynamic import {arg0.value!r}")

        self.assertEqual(
            violations,
            [],
            "Found private ariax_formers.*._* imports in functions/:\n" + "\n".join(violations),
        )

        # Verify functions/__init__.py sets __ariax_formers_explicit_api__ = 1 and
        # __ariax_formers_explicit_api_targets__ = ("colabdesign", "custom_design") BEFORE submodule imports
        init_path = functions_dir / "__init__.py"
        init_tree = ast.parse(init_path.read_text(encoding="utf-8"), filename=str(init_path))
        flag_lineno: int | None = None
        targets_lineno: int | None = None
        targets_value: tuple[object, ...] | None = None
        first_submod_import_lineno: int | None = None
        for stmt in init_tree.body:
            if isinstance(stmt, ast.Assign):
                for target in stmt.targets:
                    if isinstance(target, ast.Name) and target.id == "__ariax_formers_explicit_api__":
                        if isinstance(stmt.value, ast.Constant) and stmt.value.value == 1:
                            flag_lineno = stmt.lineno
                    elif isinstance(target, ast.Name) and target.id == "__ariax_formers_explicit_api_targets__":
                        if isinstance(stmt.value, ast.Tuple) and all(
                            isinstance(elt, ast.Constant) for elt in stmt.value.elts
                        ):
                            targets_lineno = stmt.lineno
                            targets_value = tuple(elt.value for elt in stmt.value.elts)
            elif isinstance(stmt, ast.ImportFrom) and stmt.level >= 1:
                if first_submod_import_lineno is None:
                    first_submod_import_lineno = stmt.lineno
        self.assertIsNotNone(flag_lineno, "functions/__init__.py must set __ariax_formers_explicit_api__ = 1")
        self.assertEqual(
            targets_value,
            ("colabdesign", "custom_design"),
            "functions/__init__.py must set __ariax_formers_explicit_api_targets__ = ('colabdesign', 'custom_design')",
        )
        self.assertIsNotNone(targets_lineno)
        if first_submod_import_lineno is not None:
            self.assertLess(
                flag_lineno,
                first_submod_import_lineno,
                "__ariax_formers_explicit_api__ = 1 must precede relative submodule imports in functions/__init__.py",
            )
            self.assertLess(
                targets_lineno,
                first_submod_import_lineno,
                "__ariax_formers_explicit_api_targets__ must precede relative submodule imports in functions/__init__.py",
            )

        # Verify ariax-formers honors __ariax_formers_explicit_api__ == 1 when installed
        try:
            import ariax_formers.core.backends as afm_backends
            import ariax_formers.core.env as afm_env
            import ariax_formers.plugins as afm_plugins
        except ImportError:
            return

        fake_pkg = types.ModuleType("functions")
        fake_pkg.__ariax_formers_explicit_api__ = 1  # type: ignore[attr-defined]
        prior_functions = sys.modules.get("functions")
        target_pkg = prior_functions if prior_functions is not None else fake_pkg
        if prior_functions is not None:
            self.assertEqual(getattr(prior_functions, "__ariax_formers_explicit_api__", None), 1)
            self.assertEqual(
                getattr(prior_functions, "__ariax_formers_explicit_api_targets__", None),
                ("colabdesign", "custom_design"),
            )
        with mock.patch.dict(sys.modules, {"functions": target_pkg}):
            self.assertTrue(afm_env.package_uses_explicit_api("functions"))
            for backend_name in ("cuda", "metal", "tpu", "auto"):
                self.assertEqual(
                    afm_backends.host_native_accel_detected("functions", backend_name),
                    (True, "explicit_api"),
                )
            # If running against an older ariax-formers build that still registers the
            # legacy Layer-3 FreeBindCraftPlugin, verify it also yields cleanly.
            try:
                fbc_plugin = afm_plugins.get_plugin("freebindcraft")
            except KeyError:
                fbc_plugin = None
            if fbc_plugin is not None:
                for backend_name in ("cuda", "metal", "tpu", "auto"):
                    self.assertEqual(
                        afm_backends.host_native_accel_detected("freebindcraft", backend_name),
                        (True, "explicit_api"),
                    )
                res = fbc_plugin.patch(strict=False)
                self.assertFalse(res.active)
                self.assertEqual(res.reason, "explicit_api")

    def test_ariax_formers_cache_tag_cuda_tpu_metal(self):
        tag_cuda_default = bridge.ariax_formers_cache_tag(platform="cuda", environ={})
        tag_cuda_tape0 = bridge.ariax_formers_cache_tag(
            platform="cuda", environ={"AFM_EXTERNAL_TAPE": "0"}
        )
        tag_tpu = bridge.ariax_formers_cache_tag(platform="tpu", environ={})
        tag_metal = bridge.ariax_formers_cache_tag(platform="metal", environ={})
        self.assertTrue(tag_cuda_default.startswith("afm-"))
        self.assertTrue(tag_cuda_default.endswith("_tape1"))
        self.assertTrue(tag_cuda_tape0.endswith("_tape0"))
        self.assertNotEqual(tag_cuda_default, tag_cuda_tape0)
        self.assertTrue(tag_tpu.startswith("afm-"))
        self.assertTrue(tag_metal.startswith("afm-"))

    def test_unpatch_colabdesign_plugin_if_active_and_early_return_paths(self):
        # 1. Absent from sys.modules -> False without triggering any import
        with mock.patch.dict(sys.modules, {}, clear=False):
            sys.modules.pop("ariax_formers.plugins", None)
            self.assertFalse(bridge.unpatch_colabdesign_plugin_if_active())
            self.assertNotIn("ariax_formers.plugins", sys.modules)

        # 2. Loaded but inactive -> False and unpatch() not called
        unpatched: list[str] = []
        inactive_plugin = types.SimpleNamespace(
            active=False, unpatch=lambda: unpatched.append("inactive")
        )
        fake_plugins_inactive = types.SimpleNamespace(
            get_plugin=lambda name: inactive_plugin if name == "colabdesign" else None
        )
        with mock.patch.dict(sys.modules, {"ariax_formers.plugins": fake_plugins_inactive}):
            self.assertFalse(bridge.unpatch_colabdesign_plugin_if_active())
            self.assertEqual(unpatched, [])

        # 3. Loaded and active -> calls unpatch() and returns True
        class _ActivePlugin:
            def __init__(self) -> None:
                self.active = True
                self.calls = 0

            def unpatch(self) -> None:
                self.calls += 1
                self.active = False

        active_plugin = _ActivePlugin()
        fake_plugins_active = types.SimpleNamespace(
            get_plugin=lambda name: active_plugin if name == "colabdesign" else None
        )
        with mock.patch.dict(sys.modules, {"ariax_formers.plugins": fake_plugins_active}):
            self.assertTrue(bridge.unpatch_colabdesign_plugin_if_active())
            self.assertEqual(active_plugin.calls, 1)
            self.assertFalse(active_plugin.active)
            # Second call is a clean no-op
            self.assertFalse(bridge.unpatch_colabdesign_plugin_if_active())

            # Early-return choice != "ariax" paths on CUDA/TPU/Metal defensively unpatch
            for fn, kwargs in (
                (
                    bridge.activate_cuda_ariax_formers,
                    {"cc": (12, 0), "environ": {"FREEBINDCRAFT_KERNEL_BACKEND": "legacy"}},
                ),
                (
                    bridge.activate_cuda_ariax_formers,
                    {"cc": (12, 0), "environ": {"FREEBINDCRAFT_KERNEL_BACKEND": "off"}},
                ),
                (
                    bridge.activate_cuda_ariax_formers,
                    {"cc": (12, 0), "environ": {"FREEBINDCRAFT_NO_FAST_KERNELS": "1"}},
                ),
                (
                    bridge.activate_tpu_ariax_formers,
                    {"chip_version": "v6e", "environ": {"FREEBINDCRAFT_KERNEL_BACKEND": "legacy"}},
                ),
                (
                    bridge.activate_metal_ariax_formers,
                    {"caps": 0x3FF, "environ": {}},
                ),
            ):
                active_plugin.active = True
                prev_calls = active_plugin.calls
                res = fn(**kwargs)
                self.assertFalse(res["active"])
                self.assertEqual(active_plugin.calls, prev_calls + 1)
                self.assertFalse(active_plugin.active)

        # 4. Failing get_plugin/unpatch fails open cleanly
        broken_plugins = types.SimpleNamespace(
            get_plugin=lambda _name: (_ for _ in ()).throw(RuntimeError("boom"))
        )
        with mock.patch.dict(sys.modules, {"ariax_formers.plugins": broken_plugins}):
            self.assertFalse(bridge.unpatch_colabdesign_plugin_if_active())

    def test_metal_and_tpu_hook_installers_unpatch_before_hooking(self):
        # Verify install_metal_ariax_hooks unpatches colabdesign plugin BEFORE _install_metal_get_model_hook
        # and install_tpu_ariax_hooks unpatches BEFORE installing TPU Mosaic hooks.
        import importlib

        try:
            metal_bridge = importlib.import_module("functions.ariax_metal_bridge")
            tpu_bridge = importlib.import_module("functions.ariax_tpu_bridge")
            afm_bridge = importlib.import_module("functions.ariax_formers_bridge")
        except Exception:
            self.skipTest("functions package dependencies unavailable in current interpreter")

        # Confirm functions/__init__.py exports the exact explicit-API targets tuple at runtime
        import functions as fbc_pkg

        self.assertEqual(getattr(fbc_pkg, "__ariax_formers_explicit_api__", None), 1)
        self.assertEqual(
            getattr(fbc_pkg, "__ariax_formers_explicit_api_targets__", None),
            ("colabdesign", "custom_design"),
        )

        # Metal ordering check
        metal_events: list[str] = []
        fake_metal_backend = types.SimpleNamespace(
            is_eligible=lambda *_a, **_kw: True,
            describe_hardware=lambda **_kw: {"caps_v2": 0},
        )
        fake_metal_ops = types.SimpleNamespace(
            metal_plugin_capabilities_v2=lambda: 0,
            CAP_M7_LOWERCACHE=1,
            CAP_M8_POOL_RNG=2,
            enable_metal_jax_persistent_cache=lambda: False,
        )
        fake_afm_metal = types.SimpleNamespace(
            get_metal_af2_backend=lambda: fake_metal_backend,
            metal_ops=fake_metal_ops,
        )
        with (
            mock.patch.dict(sys.modules, {"ariax_formers.metal": fake_afm_metal}),
            mock.patch.object(metal_bridge, "_HOOKS_INSTALLED", False),
            mock.patch.object(metal_bridge, "_INSTALLED_OPS", ()),
            mock.patch.object(
                afm_bridge,
                "unpatch_colabdesign_plugin_if_active",
                side_effect=lambda: (metal_events.append("unpatch"), True)[1],
            ),
            mock.patch.object(
                metal_bridge,
                "_install_metal_get_model_hook",
                side_effect=lambda: (metal_events.append("metal_get_model"), True)[1],
            ),
            mock.patch.object(metal_bridge, "_install_metal_layer_stack_hook", return_value=False),
            mock.patch.object(metal_bridge, "_install_metal_flash_ipa_hooks", return_value=False),
        ):
            res_m = metal_bridge.install_metal_ariax_hooks(caps=0xC000)
            self.assertTrue(res_m["active"])
            self.assertEqual(metal_events, ["unpatch", "metal_get_model"])

        # TPU ordering check
        tpu_events: list[str] = []
        with (
            mock.patch.object(tpu_bridge, "_HOOKS_INSTALLED", False),
            mock.patch.object(tpu_bridge, "_INSTALLED_OPS", ()),
            mock.patch.object(
                afm_bridge,
                "unpatch_colabdesign_plugin_if_active",
                side_effect=lambda: (tpu_events.append("unpatch"), True)[1],
            ),
            mock.patch.object(
                tpu_bridge,
                "_ensure_colabdesign_tpu_compat",
                side_effect=lambda: tpu_events.append("tpu_compat"),
            ),
            mock.patch.object(
                tpu_bridge,
                "_install_tpu_layernorm_patch",
                side_effect=lambda: (tpu_events.append("tpu_ln"), True)[1],
            ),
            mock.patch.object(tpu_bridge, "_install_tpu_dropout_wrapper_patch", return_value=False),
            mock.patch.object(tpu_bridge, "_install_tpu_opm_patch", return_value=False),
            mock.patch.object(tpu_bridge, "_install_tpu_msa_row_patch", return_value=False),
            mock.patch.object(tpu_bridge, "_install_tpu_triattn_patch", return_value=False),
            mock.patch.object(tpu_bridge, "_install_tpu_trimul_patch", return_value=False),
            mock.patch.object(tpu_bridge, "_install_tpu_transition_patch", return_value=False),
            mock.patch.object(tpu_bridge, "_install_tpu_evoformer_iter_patch", return_value=False),
            mock.patch.object(tpu_bridge, "_install_tpu_fast_ipa_hooks", return_value=False),
            mock.patch.object(tpu_bridge, "_install_tpu_w3_remat_layer_stack_hook", return_value=False),
        ):
            res_t = tpu_bridge.install_tpu_ariax_hooks()
            self.assertTrue(res_t["active"])
            self.assertEqual(tpu_events, ["unpatch", "tpu_compat", "tpu_ln"])

        # Top-level entrypoints must unpatch ColabDesignPlugin BEFORE applying any
        # FreeBindCraft Metal/TPU/graph patches so unpatch() never clobbers IPA/graph hooks.
        metal_utils = importlib.import_module("functions.metal_utils")
        tpu_utils = importlib.import_module("functions.tpu_utils")
        import functions.af2_graph_patches as af2_gp

        top_metal_events: list[str] = []
        with (
            mock.patch.object(metal_utils.jax, "default_backend", return_value="metal"),
            mock.patch.object(metal_utils, "metal_plugin_has_fbc_kernels", return_value=False),
            mock.patch.object(metal_utils, "_resolve_flash_eligibility", return_value={"eligible": False}),
            mock.patch.object(metal_utils, "metal_fast_kernels_enabled", return_value=True),
            mock.patch.object(metal_utils, "enable_metal_fast_transition", return_value=False),
            mock.patch.object(metal_utils, "enable_metal_fast_opm", return_value=False),
            mock.patch.object(metal_utils, "metal_extra_msa_skip_policy", return_value=(True, {})),
            mock.patch.object(metal_utils, "enable_metal_persistent_cache", return_value=None),
            mock.patch.object(metal_utils, "metal_plugin_capabilities", return_value=0),
            mock.patch.object(metal_utils, "evo_post_op_enabled", return_value=False),
            mock.patch.object(
                afm_bridge,
                "unpatch_colabdesign_plugin_if_active",
                side_effect=lambda: (top_metal_events.append("unpatch"), True)[1],
            ),
            mock.patch.object(
                af2_gp,
                "enable_af2_graph_patches",
                side_effect=lambda **_kw: (top_metal_events.append("graph_patches"), {})[1],
            ),
            mock.patch.object(
                afm_bridge,
                "activate_metal_ariax_formers",
                side_effect=lambda **_kw: (top_metal_events.append("activate_metal"), {"active": False})[1],
            ),
        ):
            metal_utils.enable_metal_fast_kernels()
            self.assertEqual(top_metal_events, ["unpatch", "graph_patches", "activate_metal"])

        top_tpu_events: list[str] = []
        with (
            mock.patch.object(tpu_utils, "is_tpu_backend", return_value=True),
            mock.patch.object(tpu_utils, "enable_tpu_compilation_cache", return_value=None),
            mock.patch.object(tpu_utils, "enable_tpu_prev_layernorm_barrier", return_value=False),
            mock.patch.object(tpu_utils, "enable_tpu_selective_remat", return_value=False),
            mock.patch.object(tpu_utils, "enable_tpu_flash_attention", return_value=False),
            mock.patch.object(tpu_utils, "tpu_device_info", return_value={"chip_version": "v6e"}),
            mock.patch.object(tpu_utils, "enable_tpu_unchunked_prep", return_value=384),
            mock.patch.object(
                afm_bridge,
                "unpatch_colabdesign_plugin_if_active",
                side_effect=lambda: (top_tpu_events.append("unpatch"), True)[1],
            ),
            mock.patch.object(
                af2_gp,
                "enable_af2_graph_patches",
                side_effect=lambda **_kw: (top_tpu_events.append("graph_patches"), {})[1],
            ),
            mock.patch.object(
                afm_bridge,
                "activate_tpu_ariax_formers",
                side_effect=lambda **_kw: (top_tpu_events.append("activate_tpu"), {"active": False})[1],
            ),
        ):
            tpu_utils.enable_tpu_fast_kernels()
            self.assertEqual(top_tpu_events, ["unpatch", "graph_patches", "activate_tpu"])

    def test_cli_kernel_backend_validation_and_stdlib_help(self):
        proc = subprocess.run(
            [sys.executable, str(ROOT / "bindcraft.py"), "--no-fast-kernels", "--kernel-backend", "ariax"],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 2)
        self.assertIn("--no-fast-kernels cannot be combined", proc.stderr)


class TestAriaxFormersJaxSeams(unittest.TestCase):
    def setUp(self):
        try:
            import jax  # noqa: F401
        except Exception:
            self.skipTest("JAX not installed in current test interpreter")

    def test_val_scan_policy_signature_length_and_invalidation(self):
        from functions import val_scan

        sig_legacy = val_scan.resolve_validation_policy_signature(
            {}, backend="cuda", environ={"FREEBINDCRAFT_KERNEL_BACKEND": "legacy"}
        )
        sig_ariax = val_scan.resolve_validation_policy_signature(
            {}, backend="cuda", environ={"FREEBINDCRAFT_KERNEL_BACKEND": "ariax"}
        )
        sig_notape = val_scan.resolve_validation_policy_signature(
            {},
            backend="cuda",
            environ={"FREEBINDCRAFT_KERNEL_BACKEND": "ariax", "AFM_EXTERNAL_TAPE": "0"},
        )
        self.assertEqual(len(sig_legacy), val_scan.VAL_POLICY_SIG_LEN)
        self.assertEqual(len(sig_ariax), val_scan.VAL_POLICY_SIG_LEN)
        self.assertEqual(val_scan.VAL_POLICY_SIG_VAL_TM_IDX, 2)
        self.assertNotEqual(sig_legacy, sig_ariax)
        self.assertNotEqual(sig_ariax, sig_notape)

        dsig_legacy = val_scan.resolve_design_graph_policy_signature(
            backend="cuda", environ={"FREEBINDCRAFT_KERNEL_BACKEND": "legacy"}
        )
        dsig_ariax = val_scan.resolve_design_graph_policy_signature(
            backend="cuda", environ={"FREEBINDCRAFT_KERNEL_BACKEND": "ariax"}
        )
        self.assertNotEqual(dsig_legacy, dsig_ariax)

    def test_slab_aware_jit_and_vmap_inject_slabs_outside_lax_scan(self):
        import jax
        import jax.numpy as jnp
        from functions import ariax_formers_bridge as afm_bridge

        observed_meta: list[tuple[object, object, bool]] = []
        active_slabs: list[object] = []
        active_meta: list[object] = []

        from collections import namedtuple

        FakeSlabs = namedtuple("FakeSlabs", ["evo"])

        def fake_prepare_host_slabs(mp, inp=None, *, cfg=None, gc=None, strict=False, plugin_name="af2"):
            del cfg, gc, strict, plugin_name
            if any(isinstance(x, jax.core.Tracer) for x in jax.tree_util.tree_leaves(mp)):
                return False, None, None, None
            if active_slabs:
                return False, None, None, None
            return True, FakeSlabs(evo=mp["w"] * 2.0), None, jnp.asarray(True)

        @contextlib.contextmanager
        def fake_slab_trace_scope(slabs, pair_steps=None, extra_empty=None, *, stopped_recycle=False):
            meta = types.SimpleNamespace(
                in_alphafold=True,
                pair_steps=pair_steps,
                extra_mask_proven_empty=extra_empty,
                in_stopped_recycle=bool(stopped_recycle),
            )
            active_meta.append(meta)
            active_slabs.append(slabs)
            try:
                yield slabs
            finally:
                active_slabs.pop()
                active_meta.pop()

        fake_af2 = types.SimpleNamespace(
            prepare_host_slabs=fake_prepare_host_slabs,
            slab_trace_scope=fake_slab_trace_scope,
            current_trace_slabs=lambda: active_slabs[-1] if active_slabs else None,
        )

        def scan_body_model(params, model_params, shared_inputs, init_prev, keys_arr):
            def _step(carry, _k):
                slabs_now = fake_af2.current_trace_slabs()
                meta_now = active_meta[-1] if active_meta else None
                observed_meta.append((slabs_now is not None, meta_now.in_alphafold, meta_now.in_stopped_recycle))
                return carry + slabs_now.evo + params, None

            out, _ = jax.lax.scan(_step, init_prev, keys_arr)
            return out

        with (
            mock.patch.object(afm_bridge, "_ACTIVE_CUDA_ARIAX", True),
            mock.patch.dict(sys.modules, {"ariax_formers.af2": fake_af2}),
        ):
            wrapped = afm_bridge.wrap_af2_jitted_callable(
                scan_body_model, stopped_recycle=True, jax_mod=jax
            )
            params = jnp.asarray(1.0)
            mp = {"w": jnp.asarray(3.0)}
            inp = {"x": jnp.asarray(0.0)}
            init_prev = jnp.asarray(0.0)
            keys = jnp.arange(3)

            # Both .lower(...).compile()(...) and direct __call__ must inject slabs cleanly
            lowered = wrapped.lower(params, mp, inp, init_prev, keys)
            compiled = lowered.compile()
            out_aot = compiled(params, mp, inp, init_prev, keys)
            self.assertAlmostEqual(float(out_aot), 21.0, places=5)
            out = wrapped(params, mp, inp, init_prev, keys)
            # 3 scan steps * (2*3.0 + 1.0) = 21.0
            self.assertAlmostEqual(float(out), 21.0, places=5)
            self.assertTrue(observed_meta)
            self.assertTrue(all(x == (True, True, True) for x in observed_meta))

            # Explicit vmap wrapper also threads unbatched slabs with in_axes=None (both eager & AOT)
            vmapped = afm_bridge.wrap_af2_vmapped_callable(scan_body_model, jax_mod=jax)
            b_params = jnp.asarray([1.0, 2.0])
            b_keys = jnp.stack([keys, keys], axis=0)
            out_b_aot = vmapped.lower(b_params, mp, inp, init_prev, b_keys).compile()(
                b_params, mp, inp, init_prev, b_keys
            )
            self.assertAlmostEqual(float(out_b_aot[0]), 21.0, places=5)
            self.assertAlmostEqual(float(out_b_aot[1]), 24.0, places=5)
            out_b = vmapped(b_params, mp, inp, init_prev, b_keys)
            self.assertAlmostEqual(float(out_b[0]), 21.0, places=5)
            self.assertAlmostEqual(float(out_b[1]), 24.0, places=5)

    def test_tpu_config_stamping_and_save_pallas_policy(self):
        from functions import tpu_utils

        cfg = {"model": {"global_config": {"subbatch_size": 4}}}
        tpu_utils._stamp_tpu_global_config(
            cfg,
            subbatch_size=None,
            fbc_val_only=True,
            remat_policy="save_pallas",
            ariax_mosaic=True,
        )
        gc = cfg["model"]["global_config"]
        self.assertIsNone(gc["subbatch_size"])
        self.assertTrue(gc["fbc_val_only"])
        self.assertEqual(gc["attention_backend"], "pallas")
        self.assertTrue(gc["fast_kernels"])
        self.assertTrue(gc["validation_mode"])

        prim = types.SimpleNamespace(name="pallas_call")
        self.assertTrue(tpu_utils._tpu_save_pallas_policy(prim, name="fbc_tpu_tri_all_h_fwd"))
        self.assertTrue(tpu_utils._tpu_save_pallas_policy(prim, name="triattn_fused_v2_fwd"))
        self.assertTrue(tpu_utils._tpu_save_pallas_policy(prim, name="tpu_triattn_resident_fwd"))
        self.assertTrue(tpu_utils._tpu_save_pallas_policy(prim, name="afm_trimul_outin_fwd"))
        self.assertTrue(tpu_utils._tpu_save_pallas_policy(prim, name="tpu_trimul_outin_fwd"))
        self.assertFalse(tpu_utils._tpu_save_pallas_policy(prim, name="triattn_fused_v2_bwd"))

    def test_tpu_align32_and_metal_batched_slab_wrapper(self):
        import jax
        import jax.numpy as jnp
        from functions import af2_padding, ariax_formers_bridge as afm_bridge, ariax_metal_bridge

        # TPU align32 rounds N>=128 to ceil32 and 32<=N<128 to ceil8 when TPU ariax is active
        self.assertEqual(
            af2_padding.resolve_tpu_align32_capacity(146, backend="tpu", ariax_active=True), 160
        )
        self.assertEqual(
            af2_padding.resolve_tpu_align32_capacity(218, backend="tpu", ariax_active=True), 224
        )
        self.assertEqual(
            af2_padding.resolve_tpu_align32_capacity(406, backend="tpu", ariax_active=True), 416
        )
        self.assertEqual(
            af2_padding.resolve_tpu_align32_capacity(70, backend="tpu", ariax_active=True), 72
        )
        self.assertEqual(
            af2_padding.resolve_tpu_align32_capacity(146, backend="tpu", ariax_active=False), 146
        )
        self.assertEqual(
            af2_padding.resolve_tpu_align32_capacity(
                146, backend="tpu", ariax_active=True, environ={"FREEBINDCRAFT_TPU_ALIGN32": "0"}
            ),
            146,
        )
        # Never crosses the unchunked cap
        with mock.patch.object(afm_bridge, "_ACTIVE_TPU_ARIAX", True):
            cap, active = af2_padding.resolve_design_capacity(
                146, min_total=146, max_total=146, slots=1, cuda_limit=512, cuda_val_limit=512, backend="tpu", environ={}
            )
            self.assertEqual((cap, active), (160, True))
            cap_clamp, active_clamp = af2_padding.resolve_design_capacity(
                512, min_total=512, max_total=512, slots=1, cuda_limit=512, cuda_val_limit=512, backend="tpu", environ={}
            )
            self.assertEqual((cap_clamp, active_clamp), (512, False))

        # Metal M7/M8 batched design wrapper threads MetalModelSlabs + _StaticBool with in_axes=None
        observed: list[tuple[bool, bool, bool]] = []

        def _fake_prepare(mp, inputs=None, *, cfg=None, gc=None):
            slabs = ariax_metal_bridge.MetalModelSlabs(
                evo_bf16=mp["w"] * 3.0,
                evo_f32=None,
                extra_bf16=None,
                extra_f32=None,
                tmpl_bf16=None,
                tmpl_f32=None,
            )
            return True, slabs, None, ariax_metal_bridge._StaticBool(True)

        def _batched_step(params, model_params, inputs, key):
            st = ariax_metal_bridge.current_metal_trace_state()
            observed.append((
                st is not None,
                ariax_metal_bridge._unwrap_static_bool(st.extra_empty) if st is not None else False,
                bool(st.stopped_recycle) if st is not None else False,
            ))
            return params + st.slabs.evo_bf16 + inputs["x"] + key

        with (
            mock.patch.object(afm_bridge, "_ACTIVE_CUDA_ARIAX", False),
            mock.patch.object(afm_bridge, "_ACTIVE_METAL_ARIAX", True),
            mock.patch.object(ariax_metal_bridge, "host_prepare_metal_slabs", side_effect=_fake_prepare),
        ):
            wrapped = afm_bridge.wrap_af2_batched_design_callable(
                _batched_step,
                in_axes=(0, None, {"x": None}, 0),
                stopped_recycle=True,
                jax_mod=jax,
            )
            out = wrapped(
                jnp.asarray([1.0, 2.0]),
                {"w": jnp.asarray(4.0)},
                {"x": jnp.asarray(10.0)},
                jnp.asarray([0.5, 1.5]),
            )
            # [1 + 12 + 10 + 0.5, 2 + 12 + 10 + 1.5] = [23.5, 25.5]
            self.assertAlmostEqual(float(out[0]), 23.5, places=5)
            self.assertAlmostEqual(float(out[1]), 25.5, places=5)
            self.assertTrue(observed and all(x == (True, True, True) for x in observed))


if __name__ == "__main__":
    unittest.main()
