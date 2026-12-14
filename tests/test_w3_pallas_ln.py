# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Unit tests for Wave 3 Lane 1B: Zero-dependency Pallas Triton BF16 LayerNorm.

Covers:
  1. Pallas CPU interpreter parity across all 4 affine combinations on aligned &
     odd shapes ((256, 128), (17, 128), (3, 512), (32, 64), (3, 7, 256),
     (2, 3, 5, 512), (1, 128)), including BF16 checkpoint params and exact
     Haiku parameter tree compatibility.
  2. Adverse nearly-constant BF16 row ([1024]*511 + [1020]) through AF2's
     modules._layer_norm (use_fast_variance=True), verifying centered FP32
     variance avoids catastrophic cancellation.
  3. JAX transforms: jax.lax.scan, colabdesign layer_stack, jax.checkpoint
     (remat), jax.vmap (batched/unbatched params, in_axes=1, nested vmap,
     vmap(grad)), output-only primal kernel, and exact jaxpr/HLO DCE of
     dscale/doffset when differentiating only x (argnums=0).
  4. Direct Pallas Triton MLIR lowering verification (zero constvars, valid
     Triton IR across widths 64/128/256/512, odd/prime M=617, large grids
     640^2/1024^2/1280^2, all 4 affine combos, fwd/bwd, and vmap) with zero
     external triton wheel dependency.
  5. m == 0 fallback, int32 element ceiling guard, fail-closed non-CUDA backend
     guard (Apple Metal, CPU, AMD/ROCm, unknown generic GPU), env disable
     toggles (FREEBINDCRAFT_CUDA_FUSED_LN=0, FREEBINDCRAFT_CUDA_FAST_KERNELS=0,
     pruned impl names), and disk-cache shape marker separation.
"""
from __future__ import annotations

import ast
import math
import os
from pathlib import Path
import re
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import haiku as hk
import jax
import jax.numpy as jnp
import numpy as np
from colabdesign.af.alphafold.model import common_modules, layer_stack, modules
from jax._src import sharding_impls
from jax._src.interpreters import mlir
from jax._src.interpreters import partial_eval as pe
from jax._src.pallas import pallas_call as pallas_call_lib
from jax._src.pallas.triton import lowering as triton_lowering

from functions import cuda_utils, pallas_ln_cuda, runtime_lifecycle

ROOT = Path(__file__).resolve().parents[1]


def _cos_sim(a, b) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    denom = np.linalg.norm(af) * np.linalg.norm(bf)
    if denom == 0.0:
        return 1.0 if np.allclose(af, bf) else 0.0
    return float(np.dot(af, bf) / denom)


def _walk_pallas_eqns(jaxpr):
    for eqn in jaxpr.eqns:
        if eqn.primitive is pallas_call_lib.pallas_call_p:
            yield eqn
        for val in eqn.params.values():
            if hasattr(val, "jaxpr"):
                yield from _walk_pallas_eqns(val.jaxpr)
            elif hasattr(val, "eqns"):
                yield from _walk_pallas_eqns(val)


def _centered_ln_ref(x, scale, offset, eps: float = 1e-5):
    xf = x.astype(jnp.float32)
    mean = jnp.mean(xf, axis=-1, keepdims=True)
    var = jnp.mean((xf - mean) ** 2, axis=-1, keepdims=True)
    y = (xf - mean) * jax.lax.rsqrt(var + np.float32(eps))
    bcast = (1,) * (x.ndim - 1) + (int(x.shape[-1]),)
    if scale is not None:
        y = y * scale.astype(jnp.float32).reshape(bcast)
    if offset is not None:
        y = y + offset.astype(jnp.float32).reshape(bcast)
    return y.astype(jnp.bfloat16)


def _snapshot_ln_patch():
    return (
        common_modules.LayerNorm.__call__,
        getattr(common_modules.LayerNorm, "_fbc_cuda_ln_patched", None),
        getattr(common_modules.LayerNorm, "_fbc_ln_patched", None),
    )


def _restore_ln_patch(snap):
    orig_call, cuda_flag, metal_flag = snap
    common_modules.LayerNorm.__call__ = orig_call
    if cuda_flag is None:
        if hasattr(common_modules.LayerNorm, "_fbc_cuda_ln_patched"):
            delattr(common_modules.LayerNorm, "_fbc_cuda_ln_patched")
    else:
        common_modules.LayerNorm._fbc_cuda_ln_patched = cuda_flag
    if metal_flag is None:
        if hasattr(common_modules.LayerNorm, "_fbc_ln_patched"):
            delattr(common_modules.LayerNorm, "_fbc_ln_patched")
    else:
        common_modules.LayerNorm._fbc_ln_patched = metal_flag


class TestW3PallasLayerNorm(unittest.TestCase):
    def setUp(self):
        self._ln_snap = _snapshot_ln_patch()

    def tearDown(self):
        _restore_ln_patch(self._ln_snap)

    def test_zero_external_triton_wheel_imports(self):
        """Neither functions/pallas_ln_cuda.py nor functions/cuda_utils.py imports external triton."""
        for rel in ("functions/pallas_ln_cuda.py", "functions/cuda_utils.py"):
            tree = ast.parse((ROOT / rel).read_text(encoding="utf-8"))
            imported_roots: set[str] = set()
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    for alias in node.names:
                        imported_roots.add(alias.name.split(".", 1)[0])
                elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
                    imported_roots.add(node.module.split(".", 1)[0])
            self.assertNotIn("triton", imported_roots, f"{rel} must not depend on external triton wheel")

    def test_fail_closed_cuda_backend_and_interpret_mode(self):
        """_is_cuda_backend() fails closed and production resolve_interpret_mode() never falls back to CPU interpreter."""
        with patch.object(jax, "default_backend", return_value="cpu"):
            self.assertFalse(cuda_utils._is_cuda_backend())
            with self.assertRaises(RuntimeError):
                pallas_ln_cuda.resolve_interpret_mode(None)

        with patch.object(jax, "default_backend", return_value="metal"):
            self.assertFalse(cuda_utils._is_cuda_backend())
            with self.assertRaises(RuntimeError):
                pallas_ln_cuda.resolve_interpret_mode(None)

        with patch.object(jax, "default_backend", return_value="gpu"):
            # Empty device_kind on generic 'gpu' platform without compute_capability -> fail closed
            with patch.object(jax, "devices", return_value=[SimpleNamespace(platform="gpu", device_kind="")]):
                self.assertFalse(cuda_utils._is_cuda_backend())
                with self.assertRaises(RuntimeError):
                    pallas_ln_cuda.resolve_interpret_mode(None)

            # AMD / ROCm / Metal / Intel -> False
            for bad_kind in ("AMD Instinct MI300X", "Apple M4 Max Metal", "Intel Arc A770", "gfx1100"):
                with patch.object(jax, "devices", return_value=[SimpleNamespace(platform="gpu", device_kind=bad_kind)]):
                    self.assertFalse(cuda_utils._is_cuda_backend(), f"must reject {bad_kind}")

            # ROCm client platform_version -> False even with ambiguous kind
            rocm_dev = SimpleNamespace(
                platform="gpu",
                device_kind="GPU",
                compute_capability="9.0",
                client=SimpleNamespace(platform_version="rocm 6.2"),
            )
            with patch.object(jax, "devices", return_value=[rocm_dev]):
                self.assertFalse(cuda_utils._is_cuda_backend())

            # Pre-Ampere (sm_75) -> ineligible for Pallas LN!
            turing_dev = SimpleNamespace(
                platform="gpu",
                device_kind="NVIDIA Tesla T4",
                compute_capability="7.5",
            )
            with patch.object(jax, "devices", return_value=[turing_dev]):
                self.assertTrue(cuda_utils._is_cuda_backend())
                self.assertFalse(cuda_utils._is_cuda_device_eligible_for_pallas_ln())
                with self.assertRaises(RuntimeError):
                    pallas_ln_cuda.resolve_interpret_mode(None)

            # Positive NVIDIA CUDA sm_80+ device -> True and native lowering (interpret=False)
            nv_dev = SimpleNamespace(
                platform="gpu",
                device_kind="NVIDIA RTX PRO 6000 Blackwell Server Edition",
                compute_capability="12.0",
            )
            with patch.object(jax, "devices", return_value=[nv_dev]):
                self.assertTrue(cuda_utils._is_cuda_backend())
                self.assertTrue(cuda_utils._is_cuda_device_eligible_for_pallas_ln())
                self.assertFalse(pallas_ln_cuda.resolve_interpret_mode(None))

            cuda_plat = SimpleNamespace(platform="cuda", device_kind="")
            with patch.object(jax, "devices", return_value=[cuda_plat]):
                self.assertTrue(cuda_utils._is_cuda_backend())

            cc_dev = SimpleNamespace(platform="gpu", device_kind="Custom GPU", compute_capability="12.0")
            with patch.object(jax, "devices", return_value=[cc_dev]):
                self.assertTrue(cuda_utils._is_cuda_backend())

        # Explicit interpret flag and test-only env flag override backend detection deterministically
        self.assertTrue(pallas_ln_cuda.resolve_interpret_mode(True))
        self.assertFalse(pallas_ln_cuda.resolve_interpret_mode(False))
        with patch.dict(os.environ, {"FREEBINDCRAFT_PALLAS_LN_TEST_INTERPRET": "1"}, clear=False):
            self.assertTrue(pallas_ln_cuda.resolve_interpret_mode(None))

        # Non-CUDA backend leaves common_modules.LayerNorm completely untouched (zero overhead)
        orig_call = common_modules.LayerNorm.__call__
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=False):
            self.assertFalse(cuda_utils.enable_cuda_fused_layernorm())
            self.assertIs(common_modules.LayerNorm.__call__, orig_call)
            self.assertEqual(cuda_utils.active_cuda_layernorm_mode(), "stock")

    def test_eligibility_env_toggles_m0_and_i32_ceiling(self):
        """Verify env toggles, width whitelist, dtype/rank/axis checks, m==0, and int32 ceiling."""
        clean_env = {
            "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
            "FREEBINDCRAFT_CUDA_FUSED_LN": "1",
            "FREEBINDCRAFT_CUDA_LN_IMPL": "pallas",
        }
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_is_cuda_device_eligible_for_pallas_ln", return_value=True), \
             patch.dict(os.environ, clean_env, clear=False), \
             cuda_utils.cuda_layernorm_val_context(True):
            self.assertEqual(cuda_utils.active_cuda_layernorm_mode(), "pallas")

            def _run_direct(x, *, axis=(-1,), param_axis=None, create_scale=True, create_offset=True):
                seen = []

                def _fn(inp):
                    mod = common_modules.LayerNorm(
                        axis=axis,
                        create_scale=create_scale,
                        create_offset=create_offset,
                        param_axis=param_axis,
                        name="ln",
                    )
                    res = cuda_utils.cuda_layernorm_forward(mod, inp, interpret=True)
                    seen.append(res is not None)
                    return mod(inp) if res is None else res

                t = hk.without_apply_rng(hk.transform(_fn))
                params = t.init(jax.random.PRNGKey(0), x)
                seen.clear()
                _ = t.apply(params, x)
                return seen[0]

            # Supported widths: 64, 128, 256, 512
            for c in (64, 128, 256, 512):
                self.assertTrue(_run_direct(jnp.ones((4, c), jnp.bfloat16)), f"width {c} must be eligible")

            # Unsupported widths (including AF2 structure-module 384) fall back cleanly
            for c in (32, 96, 384, 768):
                self.assertFalse(_run_direct(jnp.ones((4, c), jnp.bfloat16)), f"width {c} must fall back")

            # Dtype / rank / axis / m==0 guards
            self.assertFalse(_run_direct(jnp.ones((4, 128), jnp.float32)))
            self.assertFalse(_run_direct(jnp.ones((4, 128), jnp.float16)))
            self.assertFalse(_run_direct(jnp.ones((128,), jnp.bfloat16)))
            self.assertFalse(_run_direct(jnp.ones((0, 128), jnp.bfloat16)))
            self.assertFalse(_run_direct(jnp.ones((4, 128), jnp.bfloat16), axis=(0,)))
            self.assertFalse(_run_direct(jnp.ones((4, 8, 128), jnp.bfloat16), axis=(-2, -1)))
            self.assertFalse(_run_direct(jnp.ones((4, 128), jnp.bfloat16), param_axis=(0,)))

            # Direct pallas_layernorm_bf16 m==0 returns empty bf16 safely (fwd + grad)
            empty_x = jnp.zeros((0, 128), dtype=jnp.bfloat16)
            s = jnp.ones((128,), dtype=jnp.float32)
            o = jnp.zeros((128,), dtype=jnp.float32)
            y_empty = pallas_ln_cuda.pallas_layernorm_bf16(empty_x, s, o, interpret=True)
            self.assertEqual(y_empty.shape, (0, 128))
            self.assertEqual(y_empty.dtype, jnp.bfloat16)
            val_e, grads_e = jax.value_and_grad(
                lambda a, sc, of: jnp.sum(pallas_ln_cuda.pallas_layernorm_bf16(a, sc, of, interpret=True).astype(jnp.float32)),
                argnums=(0, 1, 2),
            )(empty_x, s, o)
            self.assertEqual(float(val_e), 0.0)
            self.assertEqual(grads_e[0].shape, (0, 128))
            self.assertTrue(bool(jnp.all(grads_e[1] == 0.0)))
            self.assertTrue(bool(jnp.all(grads_e[2] == 0.0)))

            # Signed int32 element ceiling guard (> 2^31 - 1)
            dummy_ln = SimpleNamespace(
                axis=[-1], _temp_create_scale=True, _temp_create_offset=True, param_axis=(-1,), eps=1e-5
            )
            huge = jax.ShapeDtypeStruct((4096, 4096, 512), jnp.bfloat16)  # 8.59e9 > 2^31 - 1
            self.assertIsNone(cuda_utils.cuda_layernorm_forward(dummy_ln, huge, interpret=True))
            with self.assertRaises(ValueError):
                jax.eval_shape(lambda a: pallas_ln_cuda.pallas_layernorm_bf16(a, interpret=False), huge)

            # Env disable toggles: FREEBINDCRAFT_CUDA_FUSED_LN=0, FAST_KERNELS=0, pruned impls
            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FUSED_LN": "0"}, clear=False):
                self.assertEqual(cuda_utils.active_cuda_layernorm_mode(), "stock")
                self.assertFalse(cuda_utils.enable_cuda_fused_layernorm())
                self.assertFalse(_run_direct(jnp.ones((4, 128), jnp.bfloat16)))

            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "0"}, clear=False):
                self.assertEqual(cuda_utils.active_cuda_layernorm_mode(), "stock")
                self.assertFalse(cuda_utils.enable_cuda_fused_layernorm())

            for pruned_impl in ("stock", "jax_fast", "bwd_jax", "unknown"):
                with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_LN_IMPL": pruned_impl}, clear=False):
                    self.assertEqual(cuda_utils.active_cuda_layernorm_mode(), "stock")

            # enable_cuda_fast_kernels() wires fused_ln=pallas by default and omits it when FREEBINDCRAFT_CUDA_FUSED_LN=0
            with patch.object(cuda_utils, "enable_cuda_compilation_cache", return_value=None), \
                 patch.object(cuda_utils, "enable_cuda_flash_attention", return_value=None), \
                 patch.object(cuda_utils, "enable_cuda_tri_mul", return_value=False), \
                 patch.object(cuda_utils, "enable_cuda_fast_opm", return_value=False), \
                 patch.object(cuda_utils, "enable_cuda_unchunked_prep", return_value=384):
                enabled_on = cuda_utils.enable_cuda_fast_kernels()
                self.assertEqual(enabled_on.get("fused_ln"), "pallas")
                with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FUSED_LN": "0"}, clear=False):
                    enabled_off = cuda_utils.enable_cuda_fast_kernels()
                    self.assertNotIn("fused_ln", enabled_off)

    def test_haiku_param_tree_and_all_affine_parity_aligned_and_odd(self):
        """Pallas interpreter matches centered FP32 ref across all 4 affine combos on aligned & odd shapes."""
        shapes = [
            (256, 128),
            (17, 128),
            (3, 512),
            (32, 64),
            (3, 7, 256),
            (2, 3, 5, 512),
            (1, 128),
        ]
        clean_env = {
            "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
            "FREEBINDCRAFT_CUDA_FUSED_LN": "1",
            "FREEBINDCRAFT_CUDA_LN_IMPL": "pallas",
        }
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_is_cuda_device_eligible_for_pallas_ln", return_value=True), \
             patch.dict(os.environ, clean_env, clear=False), \
             cuda_utils.cuda_layernorm_val_context(True):
            dispatched: list[bool] = []
            orig_fwd = cuda_utils.cuda_layernorm_forward

            def _spy_fwd(mod, inp, **kw):
                out = orig_fwd(mod, inp, **kw)
                dispatched.append(out is not None)
                return out

            self.assertTrue(cuda_utils.enable_cuda_fused_layernorm(interpret=True))

            with patch.object(cuda_utils, "cuda_layernorm_forward", side_effect=_spy_fwd):
                for shape in shapes:
                    c = shape[-1]
                    for create_scale, create_offset in (
                        (True, True),
                        (True, False),
                        (False, True),
                        (False, False),
                    ):
                        rng = np.random.default_rng(
                            2000 + c + len(shape) * 19 + int(create_scale) * 2 + int(create_offset)
                        )
                        x_j = jnp.asarray(rng.standard_normal(shape) * 1.5 + 0.3, dtype=jnp.bfloat16)
                        cot_j = jnp.asarray(rng.standard_normal(shape) * 0.5, dtype=jnp.float32)

                        def _fn(inp):
                            return common_modules.LayerNorm(
                                axis=[-1],
                                create_scale=create_scale,
                                create_offset=create_offset,
                                eps=1e-5,
                                name="ln",
                            )(inp)

                        t = hk.without_apply_rng(hk.transform(_fn))

                        # Compare Haiku param tree bit-for-bit against stock (FUSED_LN=0)
                        with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FUSED_LN": "0"}, clear=False):
                            params_stock = t.init(jax.random.PRNGKey(0), x_j)
                        params_fused = t.init(jax.random.PRNGKey(0), x_j)
                        self.assertEqual(
                            jax.tree_util.tree_structure(params_fused),
                            jax.tree_util.tree_structure(params_stock),
                        )
                        if create_scale or create_offset:
                            for k in params_stock["ln"]:
                                self.assertEqual(params_fused["ln"][k].dtype, jnp.float32)
                                self.assertEqual(params_fused["ln"][k].shape, (c,))
                                np.testing.assert_array_equal(
                                    np.asarray(params_fused["ln"][k]), np.asarray(params_stock["ln"][k])
                                )

                        # Non-trivial weights matching real AF2 checkpoints
                        params = {k: dict(v) for k, v in params_stock.items()}
                        if create_scale:
                            params["ln"]["scale"] = jnp.asarray(
                                rng.standard_normal((c,)) * 0.7 + 1.0, dtype=jnp.float32
                            )
                        if create_offset:
                            params["ln"]["offset"] = jnp.asarray(
                                rng.standard_normal((c,)) * 0.4, dtype=jnp.float32
                            )

                        def _loss_stock(inp, p):
                            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FUSED_LN": "0"}, clear=False):
                                y = t.apply(p, inp)
                            return jnp.sum(y.astype(jnp.float32) * cot_j), y

                        def _loss_fused(inp, p):
                            y = t.apply(p, inp)
                            return jnp.sum(y.astype(jnp.float32) * cot_j), y

                        dispatched.clear()
                        (v_ref, y_ref), (gx_ref, gp_ref) = jax.jit(
                            jax.value_and_grad(_loss_stock, argnums=(0, 1), has_aux=True)
                        )(x_j, params)
                        self.assertTrue(all(d is False for d in dispatched))

                        dispatched.clear()
                        (v_fast, y_fast), (gx_fast, gp_fast) = jax.jit(
                            jax.value_and_grad(_loss_fused, argnums=(0, 1), has_aux=True)
                        )(x_j, params)
                        self.assertTrue(any(dispatched), f"Pallas LN did not dispatch for {shape}")

                        self.assertEqual(y_fast.shape, shape)
                        self.assertEqual(y_fast.dtype, jnp.bfloat16)
                        self.assertEqual(gx_fast.shape, shape)
                        self.assertEqual(gx_fast.dtype, jnp.bfloat16)
                        self.assertTrue(bool(jnp.all(jnp.isfinite(y_fast))))
                        self.assertTrue(bool(jnp.all(jnp.isfinite(gx_fast))))

                        y_diff = float(np.max(np.abs(np.asarray(y_fast, np.float32) - np.asarray(y_ref, np.float32))))
                        gx_diff = float(np.max(np.abs(np.asarray(gx_fast, np.float32) - np.asarray(gx_ref, np.float32))))
                        self.assertLessEqual(y_diff, 2e-2, f"fwd max_abs={y_diff:.4e} shape={shape}")
                        self.assertGreater(_cos_sim(y_fast, y_ref), 0.9999)
                        self.assertLessEqual(gx_diff, 5e-2, f"dx max_abs={gx_diff:.4e} shape={shape}")
                        self.assertGreater(_cos_sim(gx_fast, gx_ref), 0.9999)
                        self.assertLessEqual(
                            abs(float(v_fast) - float(v_ref)),
                            max(2e-2, 1e-3 * abs(float(v_ref)), 3e-3 * math.sqrt(x_j.size)),
                        )

                        if create_scale:
                            gs_f = gp_fast["ln"]["scale"]
                            gs_r = gp_ref["ln"]["scale"]
                            self.assertEqual(gs_f.dtype, jnp.float32)
                            self.assertGreater(_cos_sim(gs_f, gs_r), 0.99999)
                            self.assertLessEqual(
                                float(np.max(np.abs(np.asarray(gs_f) - np.asarray(gs_r)))), 2e-4
                            )
                        if create_offset:
                            go_f = gp_fast["ln"]["offset"]
                            go_r = gp_ref["ln"]["offset"]
                            self.assertEqual(go_f.dtype, jnp.float32)
                            self.assertGreater(_cos_sim(go_f, go_r), 0.99999)
                            self.assertLessEqual(
                                float(np.max(np.abs(np.asarray(go_f) - np.asarray(go_r)))), 2e-4
                            )

    def test_bf16_checkpoint_params(self):
        """Pallas LayerNorm handles bf16 scale/offset params without pointer-type error."""
        rng = np.random.default_rng(77)
        x_j = jnp.asarray(rng.standard_normal((16, 128)), dtype=jnp.bfloat16)
        cot_j = jnp.asarray(rng.standard_normal((16, 128)) * 0.4, dtype=jnp.float32)
        t = hk.without_apply_rng(hk.transform(lambda inp: modules._layer_norm(axis=-1, name="ln")(inp)))

        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_is_cuda_device_eligible_for_pallas_ln", return_value=True), \
             patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1", "FREEBINDCRAFT_CUDA_FUSED_LN": "1"}), \
             cuda_utils.cuda_layernorm_val_context(True):
            self.assertTrue(cuda_utils.enable_cuda_fused_layernorm(interpret=True))
            params = {
                "ln": {
                    "scale": jnp.asarray(rng.standard_normal((128,)) * 0.5 + 1.0, dtype=jnp.float32),
                    "offset": jnp.asarray(rng.standard_normal((128,)) * 0.3, dtype=jnp.float32),
                }
            }
            params_bf16 = {
                "ln": {
                    "scale": params["ln"]["scale"].astype(jnp.bfloat16),
                    "offset": params["ln"]["offset"].astype(jnp.bfloat16),
                }
            }

            def _loss(inp, p, fused: bool):
                if fused:
                    y = t.apply(p, inp)
                else:
                    with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FUSED_LN": "0"}, clear=False):
                        y = t.apply(p, inp)
                return jnp.sum(y.astype(jnp.float32) * cot_j), y

            (_, y_ref), (gx_ref, gp_ref) = jax.jit(
                jax.value_and_grad(lambda a, p: _loss(a, p, False), argnums=(0, 1), has_aux=True)
            )(x_j, params)
            (_, y_bf), (gx_bf, gp_bf) = jax.jit(
                jax.value_and_grad(lambda a, p: _loss(a, p, True), argnums=(0, 1), has_aux=True)
            )(x_j, params_bf16)

            self.assertEqual(gp_bf["ln"]["scale"].dtype, jnp.bfloat16)
            self.assertEqual(gp_bf["ln"]["offset"].dtype, jnp.bfloat16)
            self.assertGreater(_cos_sim(y_bf, y_ref), 0.999)
            self.assertGreater(_cos_sim(gx_bf, gx_ref), 0.999)
            self.assertGreater(_cos_sim(gp_bf["ln"]["scale"], gp_ref["ln"]["scale"]), 0.999)
            self.assertGreater(_cos_sim(gp_bf["ln"]["offset"], gp_ref["ln"]["offset"]), 0.999)

    def test_af2_fast_variance_adverse_row_centered_contract(self):
        """AF2 modules._layer_norm (use_fast_variance=True) gets accurate centered variance under Pallas."""
        row = np.full((1, 512), 1024.0, dtype=np.float32)
        row[0, 0] = 1020.0
        x_j = jnp.asarray(row, dtype=jnp.bfloat16)

        t = hk.without_apply_rng(hk.transform(lambda inp: modules._layer_norm(axis=-1, name="ln")(inp)))
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_is_cuda_device_eligible_for_pallas_ln", return_value=True), \
             patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1", "FREEBINDCRAFT_CUDA_FUSED_LN": "1"}), \
             cuda_utils.cuda_layernorm_val_context(True):
            self.assertTrue(cuda_utils.enable_cuda_fused_layernorm(interpret=True))
            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FUSED_LN": "0"}, clear=False):
                params = t.init(jax.random.PRNGKey(0), x_j)
                y_stock_fast_var = t.apply(params, x_j)
            y_pallas_centered = t.apply(params, x_j)

        # Exact centered variance for 511 x 1024 + 1 x 1020 gives -511/sqrt(511) ~= -22.605 (bf16 -22.625),
        # whereas stock fast variance suffers catastrophic cancellation (~ -1264).
        self.assertLess(abs(float(y_pallas_centered[0, 0]) - (-22.625)), 0.25)
        self.assertGreater(abs(float(y_stock_fast_var[0, 0])), 100.0)
        self.assertTrue(bool(jnp.all(jnp.isfinite(y_pallas_centered))))

        # Also verify high-magnitude near-constant random rows across widths 64, 128, 256
        rng = np.random.default_rng(123)
        for c in (64, 128, 256):
            x_hi = jnp.asarray(1e4 + rng.standard_normal((12, c)) * 1e-1, dtype=jnp.bfloat16)
            s = jnp.ones((c,), dtype=jnp.float32)
            o = jnp.zeros((c,), dtype=jnp.float32)
            y_p = pallas_ln_cuda.pallas_layernorm_bf16(x_hi, s, o, interpret=True)
            y_r = _centered_ln_ref(x_hi, s, o)
            self.assertTrue(bool(jnp.all(jnp.isfinite(y_p))))
            self.assertGreater(_cos_sim(y_p, y_r), 0.999)

    def test_scan_layer_stack_remat_vmap_and_dce(self):
        """Verify scan, layer_stack, jax.checkpoint remat, vmap variants, and affine-grad DCE."""
        rng = np.random.default_rng(42)

        # 1. jax.lax.scan + jax.checkpoint (remat) + value_and_grad
        x = jnp.asarray(rng.standard_normal((17, 128)), dtype=jnp.bfloat16)
        scales = jnp.asarray(rng.standard_normal((4, 128)) * 0.4 + 1.0, dtype=jnp.float32)
        offsets = jnp.asarray(rng.standard_normal((4, 128)) * 0.2, dtype=jnp.float32)
        cot = jnp.asarray(rng.standard_normal((17, 128)) * 0.5, dtype=jnp.float32)

        def _scan_loss(inp, scs, ofs, use_pallas: bool):
            @jax.checkpoint
            def _body(carry, param_slice):
                sc, of = param_slice
                if use_pallas:
                    nxt = pallas_ln_cuda.pallas_layernorm_bf16(carry, sc, of, interpret=True)
                else:
                    nxt = _centered_ln_ref(carry, sc, of)
                return (carry + nxt * jnp.bfloat16(0.25)).astype(jnp.bfloat16), None

            out, _ = jax.lax.scan(_body, inp, (scs, ofs))
            return jnp.sum(out.astype(jnp.float32) * cot)

        vp, (gxp, gsp, gop) = jax.jit(
            jax.value_and_grad(lambda a, sc, of: _scan_loss(a, sc, of, True), argnums=(0, 1, 2))
        )(x, scales, offsets)
        vr, (gxr, gsr, gor) = jax.jit(
            jax.value_and_grad(lambda a, sc, of: _scan_loss(a, sc, of, False), argnums=(0, 1, 2))
        )(x, scales, offsets)
        self.assertLessEqual(abs(float(vp) - float(vr)), 5e-2)
        self.assertGreater(_cos_sim(gxp, gxr), 0.999)
        self.assertGreater(_cos_sim(gsp, gsr), 0.9999)
        self.assertGreater(_cos_sim(gop, gor), 0.9999)

        # 2. Haiku layer_stack + hk.remat through patched common_modules.LayerNorm
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_is_cuda_device_eligible_for_pallas_ln", return_value=True), \
             patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1", "FREEBINDCRAFT_CUDA_FUSED_LN": "1"}), \
             cuda_utils.cuda_layernorm_val_context(True):
            self.assertTrue(cuda_utils.enable_cuda_fused_layernorm(interpret=True))

            def _stacked_fn(inp):
                @layer_stack.layer_stack(3)
                def _block(h):
                    h2 = hk.remat(lambda z: common_modules.LayerNorm([-1], True, True, name="ln")(z))(h)
                    return (h + h2 * jnp.bfloat16(0.1)).astype(jnp.bfloat16)

                return _block(inp)

            t_stack = hk.without_apply_rng(hk.transform(_stacked_fn))
            p_stack = t_stack.init(jax.random.PRNGKey(0), x)

            def _stack_loss(inp, p, fused: bool):
                if fused:
                    y = t_stack.apply(p, inp)
                else:
                    with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FUSED_LN": "0"}, clear=False):
                        y = t_stack.apply(p, inp)
                return jnp.sum(y.astype(jnp.float32) * cot)

            gx_sf = jax.jit(jax.grad(lambda a: _stack_loss(a, p_stack, True)))(x)
            gx_sr = jax.jit(jax.grad(lambda a: _stack_loss(a, p_stack, False)))(x)
            self.assertGreater(_cos_sim(gx_sf, gx_sr), 0.999)

        # 3. vmap variants (batched params, unbatched params, in_axes=1, nested vmap, vmap(grad))
        for m_len, c in ((16, 128), (17, 128)):
            xv = jnp.asarray(rng.standard_normal((3, m_len, c)), dtype=jnp.bfloat16)
            s1 = jnp.asarray(rng.standard_normal((c,)) * 0.5 + 1.0, dtype=jnp.float32)
            o1 = jnp.asarray(rng.standard_normal((c,)) * 0.2, dtype=jnp.float32)
            sb = jnp.asarray(rng.standard_normal((3, c)) * 0.5 + 1.0, dtype=jnp.float32)
            ob = jnp.asarray(rng.standard_normal((3, c)) * 0.2, dtype=jnp.float32)
            cot_v = jnp.asarray(rng.standard_normal((3, m_len, c)), dtype=jnp.float32)

            def _single_loss(a, sc, of, w, use_pallas: bool):
                out = (
                    pallas_ln_cuda.pallas_layernorm_bf16(a, sc, of, interpret=True)
                    if use_pallas
                    else _centered_ln_ref(a, sc, of)
                )
                return jnp.sum(out.astype(jnp.float32) * w)

            vg_p = jax.jit(jax.vmap(jax.grad(lambda a, sc, of, w: _single_loss(a, sc, of, w, True), argnums=(0, 1, 2))))(
                xv, sb, ob, cot_v
            )
            vg_r = jax.jit(jax.vmap(jax.grad(lambda a, sc, of, w: _single_loss(a, sc, of, w, False), argnums=(0, 1, 2))))(
                xv, sb, ob, cot_v
            )
            for gp, gr in zip(vg_p, vg_r):
                self.assertGreater(_cos_sim(gp, gr), 0.9999)

            xv1 = jnp.swapaxes(xv, 0, 1)
            y1_p = jax.jit(
                jax.vmap(lambda t: pallas_ln_cuda.pallas_layernorm_bf16(t, s1, o1, interpret=True), in_axes=1, out_axes=1)
            )(xv1)
            y1_r = jax.vmap(lambda t: _centered_ln_ref(t, s1, o1), in_axes=1, out_axes=1)(xv1)
            self.assertGreater(_cos_sim(y1_p, y1_r), 0.9999)

            xvv = jnp.asarray(rng.standard_normal((2, 3, m_len, c)), dtype=jnp.bfloat16)
            yvv_p = jax.jit(jax.vmap(jax.vmap(lambda t: pallas_ln_cuda.pallas_layernorm_bf16(t, s1, o1, interpret=True))))(xvv)
            yvv_r = jax.vmap(jax.vmap(lambda t: _centered_ln_ref(t, s1, o1)))(xvv)
            self.assertGreater(_cos_sim(yvv_p, yvv_r), 0.9999)

        # 4. Output-only primal + exact jaxpr/HLO DCE of dscale/doffset when argnums=0
        x32 = jnp.asarray(rng.standard_normal((32, 128)), dtype=jnp.bfloat16)
        s32 = jnp.asarray(rng.standard_normal((128,)) + 1.0, dtype=jnp.float32)
        o32 = jnp.asarray(rng.standard_normal((128,)), dtype=jnp.float32)
        cot32 = jnp.asarray(rng.standard_normal((32, 128)), dtype=jnp.float32)

        fwd_jaxpr = jax.make_jaxpr(
            lambda a, sc, of: pallas_ln_cuda.pallas_layernorm_bf16(a, sc, of, interpret=False)
        )(x32, s32, o32)
        fwd_pallas = list(_walk_pallas_eqns(fwd_jaxpr.jaxpr))
        self.assertEqual(len(fwd_pallas), 1)
        self.assertEqual(len(fwd_pallas[0].outvars), 1)
        self.assertEqual(fwd_pallas[0].outvars[0].aval.dtype, jnp.bfloat16)

        vg_x_jaxpr = jax.make_jaxpr(
            jax.value_and_grad(
                lambda a: jnp.sum(
                    pallas_ln_cuda.pallas_layernorm_bf16(a, s32, o32, interpret=False).astype(jnp.float32) * cot32
                ),
                argnums=0,
            )
        )(x32)
        vg_x_dce, _ = pe.dce_jaxpr(vg_x_jaxpr.jaxpr, [True] * len(vg_x_jaxpr.jaxpr.outvars))
        vg_pallas = list(_walk_pallas_eqns(vg_x_dce))
        self.assertEqual(len(vg_pallas), 2)
        self.assertEqual(len(vg_pallas[0].outvars), 3)  # (y_bf16, mean_f32, rstd_f32)
        self.assertEqual(len(vg_pallas[1].outvars), 1)  # (dx_bf16,)
        top_reduces_x = [e.params["axes"] for e in vg_x_dce.eqns if e.primitive.name == "reduce_sum"]
        self.assertNotIn((0,), top_reduces_x)

        vg_all_jaxpr = jax.make_jaxpr(
            jax.value_and_grad(
                lambda a, sc, of: jnp.sum(
                    pallas_ln_cuda.pallas_layernorm_bf16(a, sc, of, interpret=False).astype(jnp.float32) * cot32
                ),
                argnums=(0, 1, 2),
            )
        )(x32, s32, o32)
        vg_all_dce, _ = pe.dce_jaxpr(vg_all_jaxpr.jaxpr, [True] * len(vg_all_jaxpr.jaxpr.outvars))
        top_reduces_all = [e.params["axes"] for e in vg_all_dce.eqns if e.primitive.name == "reduce_sum"]
        self.assertEqual(top_reduces_all.count((0,)), 2)

        reduce_m_pat = re.compile(r"\breduce\([^)]*\),\s*dimensions=\{0\}")
        hlo_x_only = jax.jit(
            jax.value_and_grad(
                lambda a: jnp.sum(
                    pallas_ln_cuda.pallas_layernorm_bf16(a, s32, o32, interpret=True).astype(jnp.float32) * cot32
                ),
                argnums=0,
            )
        ).lower(x32).as_text("hlo")
        hlo_all = jax.jit(
            jax.value_and_grad(
                lambda a, sc, of: jnp.sum(
                    pallas_ln_cuda.pallas_layernorm_bf16(a, sc, of, interpret=True).astype(jnp.float32) * cot32
                ),
                argnums=(0, 1, 2),
            )
        ).lower(x32, s32, o32).as_text("hlo")
        self.assertEqual(len(reduce_m_pat.findall(hlo_x_only)), 0)
        self.assertEqual(len(reduce_m_pat.findall(hlo_all)), 2)

    def test_triton_mlir_lowering_widths_odd_large_and_flags(self):
        """Direct Pallas Triton MLIR lowering succeeds with 0 constvars across widths, odd M, and grid>65535."""
        def _lower_and_check(fn, *args, expected_kernels: int, expected_stores: list[int]):
            closed = jax.make_jaxpr(fn)(*args)
            eqns = list(_walk_pallas_eqns(closed.jaxpr))
            self.assertEqual(len(eqns), expected_kernels)
            for eqn, exp_stores in zip(eqns, expected_stores):
                self.assertEqual(len(eqn.params["jaxpr"].constvars), 0)
                ctx = mlir.ModuleContext(
                    backend=None,
                    platforms=("cuda",),
                    axis_context=sharding_impls.ShardingContext(0),
                    keepalives=[],
                    channel_iterator=iter(range(1000)),
                    host_callbacks=[],
                    lowering_parameters=mlir.LoweringParameters(),
                )
                res = triton_lowering.lower_jaxpr_to_triton_module(
                    eqn.params["jaxpr"], eqn.params["grid_mapping"], "cuda", 90, mlir_ctx=ctx
                )
                asm = res.module.operation.get_asm()
                self.assertEqual(asm.count("tt.store"), exp_stores)
                self.assertGreaterEqual(asm.count("tt.reduce"), 2)

        for m, c in ((32, 64), (32, 128), (32, 256), (32, 512), (17, 128), (617, 128), (3, 512)):
            x = jnp.ones((m, c), dtype=jnp.bfloat16)
            s = jnp.ones((c,), dtype=jnp.float32)
            o = jnp.zeros((c,), dtype=jnp.float32)
            _lower_and_check(
                lambda a, sc, of: pallas_ln_cuda.pallas_layernorm_bf16(a, sc, of, interpret=False),
                x, s, o, expected_kernels=1, expected_stores=[1],
            )
            _lower_and_check(
                jax.value_and_grad(
                    lambda a, sc, of: jnp.sum(
                        pallas_ln_cuda.pallas_layernorm_bf16(a, sc, of, interpret=False).astype(jnp.float32)
                    ),
                    argnums=(0, 1, 2),
                ),
                x, s, o, expected_kernels=2, expected_stores=[3, 1],
            )

        # Large AF2 complex shapes (N=640, 1024, 1280 -> grid x up to 102,400)
        for shape in ((640, 640, 128), (1024, 1024, 128), (1280, 1280, 128)):
            x_sds = jax.ShapeDtypeStruct(shape, jnp.bfloat16)
            s_sds = jax.ShapeDtypeStruct((shape[-1],), jnp.float32)
            o_sds = jax.ShapeDtypeStruct((shape[-1],), jnp.float32)
            _lower_and_check(
                jax.value_and_grad(
                    lambda a, sc, of: jnp.sum(
                        pallas_ln_cuda.pallas_layernorm_bf16(a, sc, of, interpret=False).astype(jnp.float32)
                    ),
                    argnums=0,
                ),
                x_sds, s_sds, o_sds, expected_kernels=2, expected_stores=[3, 1],
            )

    def test_disk_cache_shape_marker_tracks_layernorm_mode(self):
        """Disk-cache readiness marker tracks role-specific Pallas LN mode & scope without returning None on probe error."""
        with tempfile.TemporaryDirectory() as tmpdir, \
             patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_is_cuda_device_eligible_for_pallas_ln", return_value=True):
            cdu = SimpleNamespace(
                jax=SimpleNamespace(
                    default_backend=lambda: "gpu",
                    __version__="0.11.2",
                    devices=lambda: [SimpleNamespace(device_kind="NVIDIA RTX PRO 6000", compute_capability="12.0")],
                    config=SimpleNamespace(jax_threefry_gpu_kernel_lowering=True),
                )
            )
            m_grad_pallas = runtime_lifecycle.disk_cache_shape_marker_path(
                ("design", 146), cache_dir=tmpdir, env={}, cdu_mod=cdu
            )
            m_grad_pallas_explicit = runtime_lifecycle.disk_cache_shape_marker_path(
                ("design", 146), cache_dir=tmpdir, env={"FREEBINDCRAFT_CUDA_FUSED_LN": "1", "FREEBINDCRAFT_CUDA_LN_SCOPE": "val"}, cdu_mod=cdu
            )
            m_grad_scope_all = runtime_lifecycle.disk_cache_shape_marker_path(
                ("design", 146), cache_dir=tmpdir, env={"FREEBINDCRAFT_CUDA_LN_SCOPE": "all"}, cdu_mod=cdu
            )
            m_grad_stock = runtime_lifecycle.disk_cache_shape_marker_path(
                ("design", 146), cache_dir=tmpdir, env={"FREEBINDCRAFT_CUDA_FUSED_LN": "0"}, cdu_mod=cdu
            )
            m_val_pallas = runtime_lifecycle.disk_cache_shape_marker_path(
                ("val", 146), cache_dir=tmpdir, env={}, cdu_mod=cdu
            )
            m_val_stock = runtime_lifecycle.disk_cache_shape_marker_path(
                ("val", 146), cache_dir=tmpdir, env={"FREEBINDCRAFT_CUDA_FUSED_LN": "0"}, cdu_mod=cdu
            )
            self.assertIsNotNone(m_grad_pallas)
            self.assertEqual(m_grad_pallas, m_grad_pallas_explicit)
            self.assertNotEqual(m_grad_pallas, m_grad_scope_all)
            self.assertNotEqual(m_grad_pallas, m_grad_stock)
            self.assertNotEqual(m_val_pallas, m_val_stock)

            # Safe fallback to 'stock' if LN mode resolution raises (NEVER disables markers by returning None!)
            with patch.object(cuda_utils, "active_cuda_layernorm_mode", side_effect=RuntimeError("boom")):
                m_fallback = runtime_lifecycle.disk_cache_shape_marker_path(
                    ("design", 146), cache_dir=tmpdir, env={}, cdu_mod=cdu
                )
                self.assertIsNotNone(m_fallback)
                self.assertEqual(
                    m_fallback,
                    runtime_lifecycle.disk_cache_shape_marker_path(
                        ("design", 146), cache_dir=tmpdir, env={"FREEBINDCRAFT_CUDA_FUSED_LN": "0", "FREEBINDCRAFT_CUDA_LN_SCOPE": "off"}, cdu_mod=cdu
                    ),
                )


if __name__ == "__main__":
    unittest.main()
