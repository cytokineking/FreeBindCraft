"""Unit and GPU regression tests for functions/cuda_utils.py.

Portable tests run on any backend (CPU, Metal, CUDA) without leaking global
monkeypatches or mutating ColabDesign's config singletons. CUDA-specific tests
verify real cuEquivariance and cuDNN forward+backward parity (including odd
sequence lengths N=147 and D=16 TemplatePairStack) on NVIDIA GPUs.
"""
from __future__ import annotations

import ast
import copy
import os
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

import jax
import jax.numpy as jnp
import numpy as np

from functions import cuda_utils

ROOT = Path(__file__).resolve().parents[1]


def _cos_sim(a, b) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    return float(np.dot(af, bf) / (np.linalg.norm(af) * np.linalg.norm(bf) + 1e-12))


def _snapshot_cuda_patch_state():
    """Capture all mutable global state touched by functions/cuda_utils.py."""
    from colabdesign.af import prep as af_prep
    from colabdesign.af.alphafold.model import common_modules, modules
    from functions import af2_kernels_pallas, val_scan
    from functions.af2_graph_patches import snapshot_af2_graph_patch_state

    return {
        "attn_call": modules.Attention.__call__,
        "attn_flag": getattr(modules.Attention, "_fbc_cuda_attn_patched", None),
        "ta_call": modules.TriangleAttention.__call__,
        "ta_flag": getattr(modules.TriangleAttention, "_fbc_cuda_tri_attn_ctx_patched", None),
        "tm_call": modules.TriangleMultiplication.__call__,
        "tm_flag": getattr(modules.TriangleMultiplication, "_fbc_cuda_tm_patched", None),
        "ln_call": common_modules.LayerNorm.__call__,
        "ln_flag": getattr(common_modules.LayerNorm, "_fbc_cuda_ln_patched", None),
        "af2_graph_snap": snapshot_af2_graph_patch_state(),
        "val_scan_snap": val_scan.snapshot_val_scan_state(),
        "val_pallas_snap": af2_kernels_pallas.snapshot_pallas_validation_state(),
        "prep_fn": af_prep._af_prep._prep_model,
        "prep_flag": getattr(af_prep._af_prep, "_fbc_cuda_unchunked_patched", None),
        "unchunked_max": cuda_utils._CUDA_UNCHUNKED_MAX_LEN,
        "val_unchunked_max": cuda_utils._CUDA_VAL_UNCHUNKED_MAX_LEN,
        "grad_unchunked_explicit": cuda_utils._CUDA_GRAD_UNCHUNKED_EXPLICIT,
        "val_unchunked_explicit": cuda_utils._CUDA_VAL_UNCHUNKED_EXPLICIT,
        "active_flash": cuda_utils._CUDA_ACTIVE_FLASH_BACKEND,
        "cueq_ok": cuda_utils._CUEQ_SELFTEST_OK,
        "cudnn_ok": cuda_utils._CUDNN_SELFTEST_OK,
        "cache_enabled": getattr(jax.config, "jax_enable_compilation_cache", True),
        "cache_dir": getattr(jax.config, "jax_compilation_cache_dir", ""),
        "cache_max_size": getattr(jax.config, "jax_compilation_cache_max_size", -1),
        "cache_min_secs": getattr(jax.config, "jax_persistent_cache_min_compile_time_secs", 1.0),
        "cache_min_bytes": getattr(jax.config, "jax_persistent_cache_min_entry_size_bytes", 0),
    }


def _restore_cuda_patch_state(snap):
    """Restore all mutable global state captured by _snapshot_cuda_patch_state."""
    from colabdesign.af import prep as af_prep
    from colabdesign.af.alphafold.model import common_modules, modules
    from functions import af2_kernels_pallas, val_scan
    from functions.af2_graph_patches import restore_af2_graph_patch_state

    modules.Attention.__call__ = snap["attn_call"]
    if snap["attn_flag"] is None:
        if hasattr(modules.Attention, "_fbc_cuda_attn_patched"):
            delattr(modules.Attention, "_fbc_cuda_attn_patched")
    else:
        modules.Attention._fbc_cuda_attn_patched = snap["attn_flag"]

    modules.TriangleAttention.__call__ = snap["ta_call"]
    if snap["ta_flag"] is None:
        if hasattr(modules.TriangleAttention, "_fbc_cuda_tri_attn_ctx_patched"):
            delattr(modules.TriangleAttention, "_fbc_cuda_tri_attn_ctx_patched")
    else:
        modules.TriangleAttention._fbc_cuda_tri_attn_ctx_patched = snap["ta_flag"]

    modules.TriangleMultiplication.__call__ = snap["tm_call"]
    if snap["tm_flag"] is None:
        if hasattr(modules.TriangleMultiplication, "_fbc_cuda_tm_patched"):
            delattr(modules.TriangleMultiplication, "_fbc_cuda_tm_patched")
    else:
        modules.TriangleMultiplication._fbc_cuda_tm_patched = snap["tm_flag"]

    if "ln_call" in snap:
        common_modules.LayerNorm.__call__ = snap["ln_call"]
        if snap["ln_flag"] is None:
            if hasattr(common_modules.LayerNorm, "_fbc_cuda_ln_patched"):
                delattr(common_modules.LayerNorm, "_fbc_cuda_ln_patched")
        else:
            common_modules.LayerNorm._fbc_cuda_ln_patched = snap["ln_flag"]

    restore_af2_graph_patch_state(snap["af2_graph_snap"])
    if "val_scan_snap" in snap:
        val_scan.restore_val_scan_state(snap["val_scan_snap"])
    if "val_pallas_snap" in snap:
        af2_kernels_pallas.restore_pallas_validation_state(snap["val_pallas_snap"])

    af_prep._af_prep._prep_model = snap["prep_fn"]
    if snap["prep_flag"] is None:
        if hasattr(af_prep._af_prep, "_fbc_cuda_unchunked_patched"):
            delattr(af_prep._af_prep, "_fbc_cuda_unchunked_patched")
    else:
        af_prep._af_prep._fbc_cuda_unchunked_patched = snap["prep_flag"]

    cuda_utils._CUDA_UNCHUNKED_MAX_LEN = snap["unchunked_max"]
    cuda_utils._CUDA_VAL_UNCHUNKED_MAX_LEN = snap["val_unchunked_max"]
    cuda_utils._CUDA_GRAD_UNCHUNKED_EXPLICIT = snap["grad_unchunked_explicit"]
    cuda_utils._CUDA_VAL_UNCHUNKED_EXPLICIT = snap["val_unchunked_explicit"]
    cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = snap["active_flash"]
    cuda_utils._CUEQ_SELFTEST_OK = snap["cueq_ok"]
    cuda_utils._CUDNN_SELFTEST_OK = snap["cudnn_ok"]
    try:
        from jax._src import compilation_cache as _cc
        _cc.reset_cache()
    except Exception:
        pass
    jax.config.update("jax_enable_compilation_cache", snap["cache_enabled"])
    jax.config.update("jax_compilation_cache_dir", snap["cache_dir"])
    jax.config.update("jax_compilation_cache_max_size", snap["cache_max_size"])
    jax.config.update("jax_persistent_cache_min_compile_time_secs", snap["cache_min_secs"])
    jax.config.update("jax_persistent_cache_min_entry_size_bytes", snap["cache_min_bytes"])


class CudaUtilsPortableTest(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()

    def tearDown(self):
        _restore_cuda_patch_state(self._snap)

    def test_lazy_imports_no_cuda_packages_at_top_level(self):
        tree = ast.parse((ROOT / "functions" / "cuda_utils.py").read_text(encoding="utf-8"))
        top_roots = set()
        for node in tree.body:
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top_roots.add(alias.name.split(".", 1)[0])
            elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
                top_roots.add(node.module.split(".", 1)[0])
        forbidden = {"cuequivariance_jax", "cuequivariance_ops_jax", "haiku", "colabdesign", "torch", "triton"}
        self.assertEqual(top_roots & forbidden, set())

    def test_noop_on_non_cuda_backend(self):
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=False):
            self.assertEqual(cuda_utils.enable_cuda_fast_kernels(), {})
            self.assertIsNone(cuda_utils.enable_cuda_flash_attention())
            self.assertFalse(cuda_utils.enable_cuda_tri_mul())
            self.assertFalse(cuda_utils.enable_cuda_fast_opm())
            self.assertEqual(cuda_utils.enable_cuda_unchunked_prep(max_len=1024), 384)

    def test_kill_switch_disables_fast_kernels_but_decouples_xla_cache(self):
        with tempfile.TemporaryDirectory() as tmpdir, \
             patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "0",
                     "JAX_ENABLE_COMPILATION_CACHE": "false",
                 },
                 clear=False,
             ):
            self.assertEqual(cuda_utils.enable_cuda_fast_kernels(), {})

        # With XLA cache enabled and fast kernels disabled, only xla_cache activates (no kernel patches)
        old_en = getattr(jax.config, "jax_enable_compilation_cache", True)
        old_dir = getattr(jax.config, "jax_compilation_cache_dir", "")
        try:
            with tempfile.TemporaryDirectory() as tmpdir, \
                 patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
                 patch.dict(
                     os.environ,
                     {
                         "FREEBINDCRAFT_CUDA_FAST_KERNELS": "0",
                         "JAX_ENABLE_COMPILATION_CACHE": "true",
                         "XDG_CACHE_HOME": tmpdir,
                     },
                     clear=False,
                 ):
                os.environ.pop("JAX_COMPILATION_CACHE_DIR", None)
                jax.config.update("jax_enable_compilation_cache", True)
                jax.config.update("jax_compilation_cache_dir", "")
                res = cuda_utils.enable_cuda_fast_kernels()
                self.assertEqual(res, {"xla_cache": True})
                self.assertEqual(cuda_utils.cuda_subbatch_threshold(), 384)
                cdir = jax.config.jax_compilation_cache_dir
                self.assertTrue(os.path.isdir(cdir))
                self.assertIn("jaxlib-", cdir)
                self.assertIn("_cueq-", cdir)
                self.assertEqual(os.stat(cdir).st_mode & 0o777, 0o700)
        finally:
            jax.config.update("jax_enable_compilation_cache", old_en)
            jax.config.update("jax_compilation_cache_dir", old_dir)

    def test_compilation_cache_honors_env_and_programmatic_disable(self):
        with patch.dict(os.environ, {"JAX_ENABLE_COMPILATION_CACHE": "false"}, clear=False):
            self.assertIsNone(cuda_utils.enable_cuda_compilation_cache())
        with patch.dict(
            os.environ,
            {"JAX_ENABLE_COMPILATION_CACHE": "true", "FREEBINDCRAFT_CUDA_COMPILATION_CACHE": "0"},
            clear=False,
        ):
            self.assertIsNone(cuda_utils.enable_cuda_compilation_cache())

        old_en = getattr(jax.config, "jax_enable_compilation_cache", True)
        try:
            jax.config.update("jax_enable_compilation_cache", False)
            with patch.dict(os.environ, {"JAX_ENABLE_COMPILATION_CACHE": "true"}, clear=False):
                self.assertIsNone(cuda_utils.enable_cuda_compilation_cache())
        finally:
            jax.config.update("jax_enable_compilation_cache", old_en)

    def test_vram_gated_unchunked_thresholds_and_cudnn_keeps_384(self):
        # Empirically calibrated allocator-capped GiB tiers:
        # <10.5 -> 384, 16 GB (10.5-14.4) -> 448, 24 GB tight (14.5-16.9) -> 512,
        # 24 GB (17.0-21.9) -> 640, 32 GB (22.0-34.4) -> 768,
        # 48 GB (34.5-41.9) -> 960, 64-80 GB (42.0-67.9) -> 1024, 96 GB+ (>=68.0) -> 1280
        self.assertEqual(cuda_utils._recommended_unchunked_max_len(0.0), 384)
        self.assertEqual(cuda_utils._recommended_unchunked_max_len(10.0), 384)
        self.assertEqual(cuda_utils._recommended_unchunked_max_len(12.0), 448)
        self.assertEqual(cuda_utils._recommended_unchunked_max_len(16.5), 512)
        self.assertEqual(cuda_utils._recommended_unchunked_max_len(18.0), 640)
        self.assertEqual(cuda_utils._recommended_unchunked_max_len(22.5), 768)
        self.assertEqual(cuda_utils._recommended_unchunked_max_len(30.5), 768)
        self.assertEqual(cuda_utils._recommended_unchunked_max_len(41.5), 960)
        self.assertEqual(cuda_utils._recommended_unchunked_max_len(42.5), 1024)
        self.assertEqual(cuda_utils._recommended_unchunked_max_len(68.0), 1280)

        # Pre-Ampere (sm_75) skips FlashAttention probes cleanly
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_cuda_compute_capability", return_value=(7, 5)):
            self.assertIsNone(cuda_utils.enable_cuda_flash_attention())

        # Tier-2 cudnn_tri_attn MUST NOT raise unchunked prep above 384
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "enable_cuda_compilation_cache", return_value=None), \
             patch.object(cuda_utils, "enable_cuda_flash_attention", return_value="cudnn_tri_attn"), \
             patch.object(cuda_utils, "enable_cuda_tri_mul", return_value=True), \
             patch.object(cuda_utils, "enable_cuda_fast_opm", return_value=True), \
             patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1"}, clear=False):
            enabled = cuda_utils.enable_cuda_fast_kernels()
            self.assertEqual(enabled.get("flash_attn"), "cudnn_tri_attn")
            self.assertNotIn("unchunked_prep", enabled)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(), 384)

    def test_numpy_ref_matches_jax_autodiff_on_odd_length_and_masked_row(self):
        rng = np.random.default_rng(7)
        s_len, d_head = 19, 16
        scale = float(d_head) ** (-0.5)
        q = rng.standard_normal((3, 4, s_len, d_head)).astype(np.float32) * 0.2
        k = rng.standard_normal((3, 4, s_len, d_head)).astype(np.float32) * 0.2
        v = rng.standard_normal((3, 4, s_len, d_head)).astype(np.float32) * 0.2
        b = rng.standard_normal((1, 4, s_len, s_len)).astype(np.float32) * 0.1
        mask = np.ones((3, 1, 1, s_len), dtype=bool)
        mask[1, :, :, 15:] = False  # mixed valid/masked keys
        mask[2:, :, :, :] = False   # all-masked row
        w_loss = rng.standard_normal((3, 4, s_len, d_head)).astype(np.float32) * 0.5
        w_loss[2:] = 0.0

        np_loss, np_out, np_grads = cuda_utils._numpy_tri_attn_ref(q, k, v, b, mask, scale=scale, w_loss=w_loss)

        def _jax_loss(qq, kk, vv, bb):
            lg = jnp.einsum("nhqd,nhkd->nhqk", qq * scale, kk, precision=jax.lax.Precision.HIGHEST) + bb
            lg = jnp.where(jnp.asarray(mask), lg, -1e9)
            w = jax.nn.softmax(lg, axis=-1)
            out = jnp.einsum("nhqk,nhkd->nhqd", w, vv, precision=jax.lax.Precision.HIGHEST)
            return jnp.sum(out * jnp.asarray(w_loss))

        j_loss, j_grads = jax.value_and_grad(_jax_loss, argnums=(0, 1, 2, 3))(
            jnp.asarray(q), jnp.asarray(k), jnp.asarray(v), jnp.asarray(b),
        )
        self.assertAlmostEqual(float(j_loss), np_loss, places=4)
        for jg, ng in zip(j_grads, np_grads):
            np.testing.assert_allclose(np.asarray(jg), ng, rtol=1e-4, atol=1e-4)

    def test_cudnn_padded_attention_exact_on_all_masked_odd_row(self):
        """All-masked odd-length row must match unpadded uniform mean(V)=1.00 and dv=1/19 (not 0.95 / 1/20)."""
        s_len, d_head = 19, 16
        scale = float(d_head) ** (-0.5)
        q = jnp.zeros((2, s_len, 4, d_head), jnp.float32)
        k = jnp.zeros((2, s_len, 4, d_head), jnp.float32)
        v = jnp.ones((2, s_len, 4, d_head), jnp.float32)
        b = jnp.zeros((4, s_len, s_len), jnp.float32)
        mask = jnp.ones((2, 1, 1, s_len), jnp.bool_).at[1:, :, :, :].set(False)

        def _fake_dpa(qq, kk, vv, bias=None, mask=None, scale=1.0, implementation=None):
            assert qq.shape[1] % 2 == 0 and kk.shape[1] % 2 == 0
            lg = jnp.einsum("bqhd,bkhd->bhqk", qq * scale, kk) + bias
            lg = jnp.where(mask, lg, -1e9)
            w = jax.nn.softmax(lg, axis=-1)
            return jnp.einsum("bhqk,bkhd->bqhd", w, vv)

        with patch.object(jax.nn, "dot_product_attention", side_effect=_fake_dpa):
            def _loss(vv):
                out = cuda_utils._cudnn_padded_attention(q, k, vv, mask, b, scale)
                return jnp.sum(out[1, 0, 0, 0]), out

            (val, out), dv = jax.value_and_grad(_loss, has_aux=True)(v)
            self.assertAlmostEqual(float(val), 1.0, places=5)
            np.testing.assert_allclose(np.asarray(out[1]), 1.0, atol=1e-5)
            np.testing.assert_allclose(np.asarray(dv[1, :, 0, 0]), 1.0 / s_len, atol=1e-5)

    def test_pad_kv_multiple8_and_pad_odd_for_cudnn_preserve_exact_attention(self):
        s_len, d_head = 19, 32
        scale = float(d_head) ** (-0.5)
        q = jax.random.normal(jax.random.PRNGKey(0), (1, 4, 2, s_len, d_head), jnp.float32) * 0.2
        k = jax.random.normal(jax.random.PRNGKey(1), (1, 4, 2, s_len, d_head), jnp.float32) * 0.2
        v = jax.random.normal(jax.random.PRNGKey(2), (1, 4, 2, s_len, d_head), jnp.float32) * 0.2
        b = jax.random.normal(jax.random.PRNGKey(3), (1, 1, 2, s_len, s_len), jnp.float32) * 0.1
        mask = jnp.ones((1, 4, 1, 1, s_len), jnp.bool_).at[:, 3:, :, :, 10:].set(False)

        kp, vp, mp, bp = cuda_utils._pad_kv_multiple8(k, v, mask, b)
        self.assertEqual(kp.shape[3], 24)
        self.assertFalse(bool(jnp.any(mp[..., s_len:])))

        def _attn(qq, kk, vv, mm, bb):
            lg = jnp.einsum("bnhqd,bnhkd->bnhqk", qq * scale, kk, precision=jax.lax.Precision.HIGHEST) + bb
            lg = jnp.where(mm, lg, -1e9)
            w = jax.nn.softmax(lg, axis=-1)
            return jnp.einsum("bnhqk,bnhkd->bnhqd", w, vv, precision=jax.lax.Precision.HIGHEST)

        ref = _attn(q, k, v, mask, b)
        got = _attn(q, kp, vp, mp, bp)
        np.testing.assert_allclose(np.asarray(got), np.asarray(ref), rtol=1e-5, atol=1e-5)

        # Verify _pad_odd_for_cudnn exact fwd+bwd on odd S=19
        q4 = jnp.transpose(q[0], (0, 2, 1, 3))
        k4 = jnp.transpose(k[0], (0, 2, 1, 3))
        v4 = jnp.transpose(v[0], (0, 2, 1, 3))
        m4 = mask[0]
        b3 = b[0, 0]

        def _ref4(qq, kk, vv, bb):
            lg = jnp.einsum("bqhd,bkhd->bhqk", qq * scale, kk, precision=jax.lax.Precision.HIGHEST) + bb[None, ...]
            lg = jnp.where(m4, lg, -1e9)
            w = jax.nn.softmax(lg, axis=-1)
            out = jnp.einsum("bhqk,bkhd->bqhd", w, vv, precision=jax.lax.Precision.HIGHEST)
            return jnp.sum(out ** 2)

        def _pad4(qq, kk, vv, bb):
            qp, kp_, vp_, mp_, bp_, orig_qo = cuda_utils._pad_odd_for_cudnn(qq, kk, vv, m4, bb)
            assert qp.shape[1] == 20 and kp_.shape[1] == 20
            lg = jnp.einsum("bqhd,bkhd->bhqk", qp * scale, kp_, precision=jax.lax.Precision.HIGHEST) + bp_[None, ...]
            lg = jnp.where(mp_, lg, -1e9)
            w = jax.nn.softmax(lg, axis=-1)
            out = jnp.einsum("bhqk,bkhd->bqhd", w, vp_, precision=jax.lax.Precision.HIGHEST)[:, :orig_qo]
            return jnp.sum(out ** 2)

        vr, gr = jax.value_and_grad(_ref4, argnums=(0, 1, 2, 3))(q4, k4, v4, b3)
        vp_val, gp = jax.value_and_grad(_pad4, argnums=(0, 1, 2, 3))(q4, k4, v4, b3)
        self.assertAlmostEqual(float(vp_val), float(vr), places=5)
        for a, c in zip(gp, gr):
            np.testing.assert_allclose(np.asarray(a), np.asarray(c), rtol=1e-4, atol=1e-4)

    def test_attention_patch_plumbing_on_cpu_cueq_and_cudnn_standins(self):
        """Exercise _patched_cuda_attn_call directly on CPU (odd S=19, D=16/32, gated/ungated, broadcast mask)."""
        import haiku as hk
        from colabdesign.af.alphafold.model import config, modules

        def _fake_cueq_tri_attn(q, k, v, bias, mask, scale, precision=None):
            lg = jnp.einsum("bnhqd,bnhkd->bnhqk", q.astype(jnp.float32) * scale, k.astype(jnp.float32)) + bias.astype(jnp.float32)
            if mask is not None:
                lg = jnp.where(mask, lg, -1e9)
            w = jax.nn.softmax(lg, axis=-1)
            out = jnp.einsum("bnhqk,bnhkd->bnhqd", w, v.astype(jnp.float32)).astype(q.dtype)
            return out, jnp.zeros(q.shape[:-1] + (1,), jnp.float32), jnp.zeros(q.shape[:-1] + (1,), jnp.float32)

        def _fake_cudnn_dpa(q, k, v, bias=None, mask=None, scale=1.0, implementation=None):
            # Enforce the real JAX 0.11.2 odd-length constraint so our padding fix is verified!
            if bias is not None and (q.shape[1] % 2 != 0 or k.shape[1] % 2 != 0):
                raise NotImplementedError("odd sequence length rejected")
            lg = jnp.einsum("bqhd,bkhd->bhqk", q.astype(jnp.float32) * scale, k.astype(jnp.float32))
            if bias is not None:
                lg = lg + bias.astype(jnp.float32)
            if mask is not None:
                lg = jnp.where(mask, lg, -1e9)
            w = jax.nn.softmax(lg, axis=-1)
            return jnp.einsum("bhqk,bkhd->bqhd", w, v.astype(jnp.float32)).astype(q.dtype)

        fake_cuex = types.SimpleNamespace(triangle_attention=_fake_cueq_tri_attn)
        orig_call = modules.Attention.__call__

        for backend_pref in ("cueq", "cudnn"):
            for d_head, gating, b_mask_batch in ((32, True, 32), (16, True, 1), (16, False, 32)):
                _restore_cuda_patch_state(self._snap)
                cfg = copy.deepcopy(config.model_config("model_1_multimer"))
                gc = cfg.model.global_config
                gc.bfloat16 = True
                gc.zero_init = False
                attn_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node)
                attn_cfg.num_head = 4
                attn_cfg.gating = gating
                c_in = 4 * d_head
                attn_cfg.key_dim = c_in
                attn_cfg.value_dim = c_in

                bsz, s_len = 32, 19  # odd length S=19!
                x = jax.random.normal(jax.random.PRNGKey(50), (bsz, s_len, c_in), jnp.bfloat16) * 0.2
                bias_m = jnp.zeros((b_mask_batch, 1, 1, s_len), jnp.float32).at[:, :, :, 17:].set(-1e9)
                nb_bias = jax.random.normal(jax.random.PRNGKey(51), (4, s_len, s_len), jnp.bfloat16) * 0.1

                def _run(xx, nb):
                    return modules.Attention(attn_cfg, gc, output_dim=c_in, name="attn")(xx, xx, bias_m, nonbatched_bias=nb)

                # Reference unpatched
                modules.Attention.__call__ = orig_call
                fn_ref = hk.without_apply_rng(hk.transform(_run))
                params = fn_ref.init(jax.random.PRNGKey(52), x, nb_bias)
                v_ref, g_ref = jax.value_and_grad(
                    lambda xx, nb, pp: jnp.sum(fn_ref.apply(pp, xx, nb).astype(jnp.float32) ** 2),
                    argnums=(0, 1, 2),
                )(x, nb_bias, params)

                with patch.dict(sys.modules, {"cuequivariance_jax": fake_cuex}), \
                     patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_ATTN": backend_pref}, clear=False), \
                     patch.object(cuda_utils, "_verify_cueq_tri_attn", return_value=(backend_pref == "cueq")), \
                     patch.object(cuda_utils, "_verify_cudnn_dpa", return_value=(backend_pref == "cudnn")), \
                     patch.object(cuda_utils, "_cuda_compute_capability", return_value=(10, 0) if backend_pref == "cueq" else (9, 0)), \
                     patch.object(jax.nn, "dot_product_attention", side_effect=_fake_cudnn_dpa):
                    chosen = cuda_utils.enable_cuda_flash_attention(min_batch=32, min_seq_len=16, require_cuda=False)
                    self.assertEqual(chosen, f"{backend_pref}_tri_attn")
                    fn_got = hk.without_apply_rng(hk.transform(_run))
                    params_got = fn_got.init(jax.random.PRNGKey(52), x, nb_bias)
                    self.assertEqual(
                        {k: sorted(v.keys()) for k, v in params.items()},
                        {k: sorted(v.keys()) for k, v in params_got.items()},
                    )
                    v_got, g_got = jax.value_and_grad(
                        lambda xx, nb, pp: jnp.sum(fn_got.apply(pp, xx, nb).astype(jnp.float32) ** 2),
                        argnums=(0, 1, 2),
                    )(x, nb_bias, params)
                    self.assertAlmostEqual(float(v_got), float(v_ref), delta=max(0.05, 0.02 * abs(float(v_ref))))
                    self.assertGreater(_cos_sim(g_got[0], g_ref[0]), 0.999)
                    self.assertGreater(_cos_sim(g_got[1], g_ref[1]), 0.999)

    def test_tri_mul_pg4_matches_reference_fused_and_unfused(self):
        import haiku as hk
        from colabdesign.af.alphafold.model import config, modules

        orig_call = modules.TriangleMultiplication.__call__
        n, c_dim = 17, 32
        x = jax.random.normal(jax.random.PRNGKey(10), (n, n, c_dim), jnp.bfloat16) * 0.25
        mask = jnp.ones((n, n), jnp.float32).at[15:, :].set(0.0).at[:, 15:].set(0.0)

        for fuse_flag in (True, False):
            for zero_init in (False, True):
                for eq_attr in ("triangle_multiplication_outgoing", "triangle_multiplication_incoming"):
                    _restore_cuda_patch_state(self._snap)
                    cfg = copy.deepcopy(config.model_config("model_1_multimer"))
                    gc = cfg.model.global_config
                    gc.bfloat16 = True
                    gc.subbatch_size = None
                    gc.use_remat = False
                    gc.zero_init = zero_init
                    tm_cfg = copy.deepcopy(getattr(cfg.model.embeddings_and_evoformer.evoformer, eq_attr))
                    tm_cfg.num_intermediate_channel = c_dim
                    tm_cfg.fuse_projection_weights = fuse_flag

                    def _run(xx):
                        return modules.TriangleMultiplication(tm_cfg, gc, name="tm")(xx, mask)

                    modules.TriangleMultiplication.__call__ = orig_call
                    fn_ref = hk.without_apply_rng(hk.transform(_run))
                    params_ref = fn_ref.init(jax.random.PRNGKey(21), x)
                    # Replace zero-init weights with non-constant random weights (constant weights
                    # annihilate LayerNorm outputs!) while separately checking init zero-ness below.
                    leaves_ref, treedef = jax.tree_util.tree_flatten(params_ref)
                    keys = jax.random.split(jax.random.PRNGKey(99), len(leaves_ref))
                    leaves_eval = [
                        p if float(jnp.linalg.norm(p.astype(jnp.float32))) > 0
                        else jax.random.normal(k, p.shape, p.dtype) * 0.1
                        for p, k in zip(leaves_ref, keys)
                    ]
                    params_eval = jax.tree_util.tree_unflatten(treedef, leaves_eval)
                    val_ref, grad_ref = jax.value_and_grad(
                        lambda xx, pp: jnp.sum(fn_ref.apply(pp, xx).astype(jnp.float32) ** 2),
                        argnums=(0, 1),
                    )(x, params_eval)

                    self.assertTrue(cuda_utils.enable_cuda_tri_mul(require_cuda=False))
                    fn_got = hk.without_apply_rng(hk.transform(_run))
                    params_got = fn_got.init(jax.random.PRNGKey(21), x)
                    self.assertEqual(
                        {k: sorted(v.keys()) for k, v in params_ref.items()},
                        {k: sorted(v.keys()) for k, v in params_got.items()},
                        f"Param layout mismatch for fuse={fuse_flag} eq={eq_attr}",
                    )
                    # Verify zero_init vs non-zero init parity across every parameter leaf
                    for mod_name, sub_ref in params_ref.items():
                        for p_name, arr_ref in sub_ref.items():
                            arr_got = params_got[mod_name][p_name]
                            self.assertEqual(arr_got.shape, arr_ref.shape)
                            self.assertEqual(
                                float(jnp.linalg.norm(arr_got.astype(jnp.float32))) == 0.0,
                                float(jnp.linalg.norm(arr_ref.astype(jnp.float32))) == 0.0,
                                f"Zero-init mismatch on {mod_name}/{p_name} (zero_init={zero_init})",
                            )
                    val_got, grad_got = jax.value_and_grad(
                        lambda xx, pp: jnp.sum(fn_got.apply(pp, xx).astype(jnp.float32) ** 2),
                        argnums=(0, 1),
                    )(x, params_eval)
                    self.assertAlmostEqual(float(val_got), float(val_ref), delta=max(0.05, 0.02 * abs(float(val_ref))))
                    self.assertGreater(_cos_sim(grad_got[0], grad_ref[0]), 0.999)
                    for leaf_g, leaf_r in zip(
                        jax.tree_util.tree_leaves(grad_got[1]),
                        jax.tree_util.tree_leaves(grad_ref[1]),
                    ):
                        self.assertGreater(_cos_sim(leaf_g, leaf_r), 0.999)

    def test_fast_opm_matches_reference_bool_mask_and_deep_msa_fallback(self):
        import haiku as hk
        from colabdesign.af.alphafold.model import config, modules

        cfg = copy.deepcopy(config.model_config("model_1_multimer"))
        gc = cfg.model.global_config
        gc.bfloat16 = True
        gc.subbatch_size = None
        gc.use_remat = False
        gc.zero_init = False
        opm_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.outer_product_mean)
        opm_cfg.num_outer_channel = 16

        n_seq, n_res, c_m, c_z = 2, 19, 32, 32
        act = jax.random.normal(jax.random.PRNGKey(30), (n_seq, n_res, c_m), jnp.bfloat16) * 0.2
        mask = jnp.ones((n_seq, n_res), jnp.float32).at[:, 17:].set(0.0)

        def _run(xx, mm):
            return modules.OuterProductMean(opm_cfg, gc, num_output_channel=c_z, name="opm")(xx, mm)

        fn_ref = hk.without_apply_rng(hk.transform(_run))
        params_ref = fn_ref.init(jax.random.PRNGKey(31), act, mask)
        val_ref, grad_ref = jax.value_and_grad(
            lambda xx, pp: jnp.sum(fn_ref.apply(pp, xx, mask).astype(jnp.float32) ** 2),
            argnums=(0, 1),
        )(act, params_ref)

        self.assertTrue(cuda_utils.enable_cuda_fast_opm(max_nseq=8, require_cuda=False))
        fn_got = hk.without_apply_rng(hk.transform(_run))
        val_got, grad_got = jax.value_and_grad(
            lambda xx, pp: jnp.sum(fn_got.apply(pp, xx, mask).astype(jnp.float32) ** 2),
            argnums=(0, 1),
        )(act, params_ref)
        self.assertAlmostEqual(float(val_got), float(val_ref), delta=max(0.05, 0.02 * abs(float(val_ref))))
        self.assertGreater(_cos_sim(grad_got[0], grad_ref[0]), 0.999)

        # Boolean mask must compute integer overlap counts (not boolean OR-AND), including N_seq=1
        out_f = fn_got.apply(params_ref, act, mask)
        out_b = fn_got.apply(params_ref, act, mask > 0.5)
        np.testing.assert_allclose(np.asarray(out_b, dtype=np.float32), np.asarray(out_f, dtype=np.float32), rtol=1e-4, atol=1e-4)

        out1_ref = fn_ref.apply(params_ref, act[:1], mask[:1])
        out1_got = fn_got.apply(params_ref, act[:1], mask[:1])
        np.testing.assert_allclose(np.asarray(out1_got, dtype=np.float32), np.asarray(out1_ref, dtype=np.float32), rtol=2e-2, atol=2e-2)

        # Deep MSA (N_seq = 12 > max_nseq=8) must fall back cleanly and match float vs bool mask
        deep_act = jax.random.normal(jax.random.PRNGKey(32), (12, n_res, c_m), jnp.bfloat16) * 0.2
        deep_mask = jnp.ones((12, n_res), jnp.float32)
        deep_out_f = fn_got.apply(params_ref, deep_act, deep_mask)
        deep_out_b = fn_got.apply(params_ref, deep_act, deep_mask > 0.5)
        self.assertEqual(deep_out_f.shape, (n_res, n_res, c_z))
        self.assertTrue(bool(jnp.all(jnp.isfinite(deep_out_f))))
        np.testing.assert_allclose(np.asarray(deep_out_b, dtype=np.float32), np.asarray(deep_out_f, dtype=np.float32), rtol=1e-4, atol=1e-4)

    def test_unchunked_prep_raises_subbatch_threshold_and_isolates_shared_config(self):
        from colabdesign.af import prep as af_prep

        cls = af_prep._af_prep
        got = cuda_utils.enable_cuda_unchunked_prep(max_len=512, require_cuda=False)
        self.assertEqual(got, 512)
        # Without an active cuEq backend, prep enforces stock 384 so lookup must match.
        self.assertEqual(cuda_utils.cuda_subbatch_threshold(), 384)
        cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
        self.assertEqual(cuda_utils.cuda_subbatch_threshold(), 512)

        class _GC:
            def __init__(self, bf16=True):
                self.subbatch_size = 4
                self.bfloat16 = bf16

        class _ModelCfg:
            def __init__(self, bf16=True):
                self.global_config = _GC(bf16=bf16)

        class _Cfg:
            def __init__(self, bf16=True):
                self.model = _ModelCfg(bf16=bf16)

        class _Runner:
            config = None

        shared_cfg = _Cfg(bf16=True)

        class _Dummy(cls):
            def __init__(self, lengths, cfg_obj):
                self._cfg = cfg_obj
                self._lengths = lengths
                self.opt = {"a": 1}
                self.restarted = False

            def _get_model(self, cfg):
                r = _Runner()
                r.config = cfg
                return {"runner": r, "fn": ("fn", cfg.model.global_config.subbatch_size)}

            def restart(self, **kwargs):
                self.restarted = True

        # Preparing 513 then 511 from the SAME shared config object must NOT mutate the first runner!
        # With default flash chunks ON (eff VRAM 18 GiB), N=513 selects flash-safe chunk 64.
        with patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=18.0):
            d513 = _Dummy([313, 200], shared_cfg)
            d513._prep_model()
            self.assertEqual(d513._cfg.model.global_config.subbatch_size, 64)
            self.assertEqual(d513._model["fn"], ("fn", 64))

        d511 = _Dummy([311, 200], shared_cfg)
        d511._prep_model()
        self.assertIsNone(d511._cfg.model.global_config.subbatch_size)
        self.assertEqual(d511._model["fn"], ("fn", None))
        # First runner's config stayed 64 and shared_cfg was untouched!
        self.assertEqual(d513._model["runner"].config.model.global_config.subbatch_size, 64)
        self.assertEqual(shared_cfg.model.global_config.subbatch_size, 4)

        # With FREEBINDCRAFT_CUDA_FLASH_CHUNKS=0, N=513 reverts cleanly to stock subbatch_size=4
        with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "0"}, clear=False):
            d513_stock = _Dummy([313, 200], shared_cfg)
            d513_stock._prep_model()
            self.assertEqual(d513_stock._cfg.model.global_config.subbatch_size, 4)
            self.assertEqual(d513_stock._model["fn"], ("fn", 4))

        # FP32 model (bfloat16=False) must stay at stock 384 cutoff and subbatch_size=4 even when cueq is active
        d406_fp32 = _Dummy([256, 150], _Cfg(bf16=False))
        d406_fp32._prep_model()
        self.assertEqual(d406_fp32._cfg.model.global_config.subbatch_size, 4)

    def test_effective_vram_does_not_double_discount_jax_bytes_limit_and_respects_cotenants(self):
        class _FakeDev:
            @staticmethod
            def memory_stats():
                return {"bytes_limit": int(24 * (1024 ** 3))}

        # JAX bytes_limit already reflects XLA_PYTHON_CLIENT_MEM_FRACTION -> do NOT multiply twice
        with (
            patch.object(cuda_utils, "_is_cuda_backend", return_value=True),
            patch.object(cuda_utils.jax, "devices", return_value=[_FakeDev()]),
            patch.dict(os.environ, {"XLA_PYTHON_CLIENT_MEM_FRACTION": "0.5"}, clear=False),
        ):
            self.assertAlmostEqual(cuda_utils._effective_gpu_vram_gib(), 24.0, places=3)

        # Fallback to nvidia-smi passes -i from CUDA_VISIBLE_DEVICES and applies fraction once
        seen_cmds = []

        def _fake_smi(cmd, **_kw):
            seen_cmds.append(cmd)
            return "49152\n"

        with (
            patch.object(cuda_utils, "_is_cuda_backend", return_value=False),
            patch.object(cuda_utils.subprocess, "check_output", side_effect=_fake_smi),
            patch.dict(
                os.environ,
                {"CUDA_VISIBLE_DEVICES": "1,2", "XLA_PYTHON_CLIENT_MEM_FRACTION": "0.5"},
                clear=False,
            ),
        ):
            self.assertAlmostEqual(cuda_utils._effective_gpu_vram_gib(), 24.0, places=3)
            self.assertIn("-i", seen_cmds[-1])
            self.assertIn("1", seen_cmds[-1])

        # With PREALLOCATE=false and 2 co-tenants (no fraction set), divides budget by 2
        with (
            patch.object(cuda_utils, "_is_cuda_backend", return_value=True),
            patch.object(cuda_utils.jax, "devices", return_value=[_FakeDev()]),
            patch.dict(
                os.environ,
                {
                    "XLA_PYTHON_CLIENT_MEM_FRACTION": "",
                    "XLA_CLIENT_MEM_FRACTION": "",
                    "XLA_PYTHON_CLIENT_PREALLOCATE": "false",
                    "BINDCRAFT_GPU_CO_TENANTS": "2",
                },
                clear=False,
            ),
        ):
            self.assertAlmostEqual(cuda_utils._effective_gpu_vram_gib(), 12.0, places=3)

    def test_user_specified_compilation_cache_dir_keeps_permissions_and_remote_uri(self):
        # Explicitly enable jax.config so this test passes even if parent env set JAX_ENABLE_COMPILATION_CACHE=false
        jax.config.update("jax_enable_compilation_cache", True)
        jax.config.update("jax_compilation_cache_max_size", -1)
        with tempfile.TemporaryDirectory() as tmp:
            shared = os.path.join(tmp, "shared_xla")
            os.makedirs(shared, mode=0o755)
            os.chmod(shared, 0o755)
            with patch.dict(
                os.environ,
                {
                    "JAX_ENABLE_COMPILATION_CACHE": "true",
                    "JAX_COMPILATION_CACHE_DIR": shared,
                    "FREEBINDCRAFT_CUDA_COMPILATION_CACHE": "1",
                },
                clear=False,
            ):
                got = cuda_utils.enable_cuda_compilation_cache()
                self.assertEqual(got, shared)
                self.assertEqual(os.stat(shared).st_mode & 0o777, 0o755)
                # User-managed directory must NOT have its max_size overwritten
                self.assertEqual(getattr(jax.config, "jax_compilation_cache_max_size", -1), -1)

            # Remote cache URI delegates to JAX without local os.makedirs/os.access
            with patch.dict(
                os.environ,
                {
                    "JAX_ENABLE_COMPILATION_CACHE": "true",
                    "JAX_COMPILATION_CACHE_DIR": "gs://example-bucket/xla-cache",
                    "FREEBINDCRAFT_CUDA_COMPILATION_CACHE": "1",
                },
                clear=False,
            ):
                got_uri = cuda_utils.enable_cuda_compilation_cache()
                self.assertEqual(got_uri, "gs://example-bucket/xla-cache")

            # FREEBINDCRAFT_CUDA_COMPILATION_CACHE=0 disables JAX cache even when JAX_COMPILATION_CACHE_DIR is inherited
            with patch.dict(
                os.environ,
                {
                    "JAX_ENABLE_COMPILATION_CACHE": "true",
                    "JAX_COMPILATION_CACHE_DIR": shared,
                    "FREEBINDCRAFT_CUDA_COMPILATION_CACHE": "0",
                },
                clear=False,
            ):
                self.assertIsNone(cuda_utils.enable_cuda_compilation_cache())
                self.assertFalse(getattr(jax.config, "jax_enable_compilation_cache", True))


@unittest.skipUnless(cuda_utils._is_cuda_backend(), "requires NVIDIA CUDA GPU")
class CudaGpuKernelsTest(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()
        self._tmp_cache = tempfile.TemporaryDirectory()
        self._env_patch = patch.dict(
            os.environ,
            {"XDG_CACHE_HOME": self._tmp_cache.name, "JAX_COMPILATION_CACHE_DIR": ""},
            clear=False,
        )
        self._env_patch.start()

    def tearDown(self):
        self._env_patch.stop()
        self._tmp_cache.cleanup()
        _restore_cuda_patch_state(self._snap)

    def test_enable_cuda_fast_kernels_on_gpu_without_leaking_state(self):
        enabled = cuda_utils.enable_cuda_fast_kernels()
        self.assertIn("tri_mul", enabled)
        self.assertIn("fast_opm", enabled)
        cc = cuda_utils._cuda_compute_capability()
        info = cuda_utils.cuda_device_info()
        if cc >= (8, 0):
            if info.get("cueq_ops_version"):
                self.assertEqual(enabled.get("flash_attn"), "cueq_tri_attn")
            else:
                self.assertIn(enabled.get("flash_attn"), ("cueq_tri_attn", "cudnn_tri_attn"))
            if enabled.get("flash_attn") == "cueq_tri_attn":
                self.assertGreaterEqual(cuda_utils.cuda_subbatch_threshold(), 384)

    def test_odd_length_and_d16_attention_parity_on_real_gpu(self):
        """Verify BOTH cueq_tri_attn and cudnn_tri_attn on odd N=147 (D=32 & D=16) vs stock."""
        import haiku as hk
        from colabdesign.af.alphafold.model import config, modules

        cc = cuda_utils._cuda_compute_capability()
        if cc < (8, 0):
            self.skipTest("FlashAttention requires sm_80+")
        has_cueq_ops = bool(cuda_utils.cuda_device_info().get("cueq_ops_version"))

        orig_call = modules.Attention.__call__
        for backend_pref in ("cueq", "cudnn"):
            if backend_pref == "cueq" and not has_cueq_ops:
                continue
            for s_len, d_head in ((147, 32), (65, 16)):
                _restore_cuda_patch_state(self._snap)
                cfg = copy.deepcopy(config.model_config("model_1_multimer"))
                gc = cfg.model.global_config
                gc.bfloat16 = True
                gc.zero_init = False
                attn_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node)
                attn_cfg.num_head = 4
                attn_cfg.gating = True
                c_in = 4 * d_head
                attn_cfg.key_dim = c_in
                attn_cfg.value_dim = c_in

                x = jax.random.normal(jax.random.PRNGKey(70), (s_len, s_len, c_in), jnp.bfloat16) * 0.2
                bias_m = (
                    jnp.zeros((s_len, 1, 1, s_len), jnp.float32)
                    .at[:, :, :, s_len - 2 :].set(-1e9)
                    .at[s_len - 1 :, :, :, :].set(-1e9)
                )
                nb_bias = jax.random.normal(jax.random.PRNGKey(71), (4, s_len, s_len), jnp.bfloat16) * 0.1

                def _run(xx, nb):
                    return modules.Attention(attn_cfg, gc, output_dim=c_in, name="attn")(xx, xx, bias_m, nonbatched_bias=nb)

                modules.Attention.__call__ = orig_call
                fn_ref = hk.without_apply_rng(hk.transform(_run))
                params = fn_ref.init(jax.random.PRNGKey(72), x, nb_bias)
                v_ref, g_ref = jax.jit(
                    jax.value_and_grad(
                        lambda xx, nb, pp: jnp.sum(fn_ref.apply(pp, xx, nb)[: s_len - 1].astype(jnp.float32) ** 2),
                        argnums=(0, 1),
                    )
                )(x, nb_bias, params)

                with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_ATTN": backend_pref}, clear=False):
                    chosen = cuda_utils.enable_cuda_flash_attention()
                    self.assertEqual(chosen, f"{backend_pref}_tri_attn")
                    fn_got = hk.without_apply_rng(hk.transform(_run))

                    def _loss_and_out(xx, nb, pp):
                        out = fn_got.apply(pp, xx, nb)
                        return jnp.sum(out[: s_len - 1].astype(jnp.float32) ** 2), out

                    (v_got, out_got), g_got = jax.jit(
                        jax.value_and_grad(_loss_and_out, argnums=(0, 1), has_aux=True)
                    )(x, nb_bias, params)
                    self.assertTrue(bool(jnp.all(jnp.isfinite(out_got))))
                    self.assertTrue(bool(jnp.all(jnp.isfinite(g_got[0]))))
                    self.assertTrue(bool(jnp.all(jnp.isfinite(g_got[1]))))
                    self.assertAlmostEqual(float(v_got), float(v_ref), delta=max(0.1, 0.03 * abs(float(v_ref))))
                    self.assertGreater(_cos_sim(g_got[0][: s_len - 1], g_ref[0][: s_len - 1]), 0.995)
                    self.assertGreater(_cos_sim(g_got[1], g_ref[1]), 0.995)


if __name__ == "__main__":
    unittest.main()
