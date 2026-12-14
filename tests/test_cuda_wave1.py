"""CPU-runnable unit tests for curated Track A Wave 1 CUDA optimizations.

Covers the surviving Wave 1 deliverables strictly on CPU (`JAX_PLATFORMS=cpu`):
  1. Persistent XLA compilation cache thresholds (`MIN_COMPILE_TIME_SECS=0`,
     `MIN_ENTRY_SIZE_BYTES=-1`, env override preservation, Metal/disable/worker guards).
  2. Flash-safe cliff chunks (`subbatch_size in {32, 64, 128}` across VRAM tiers,
     declared-set override validation, cap-384 `_cuda_prep_model` installation,
     model-reuse rebuilds across cliff transitions, narrowed remainder-shard dispatch
     on `cueq_tri_attn`, FP32/cuDNN fallback, and `prev_fn`/`grad_fn` sync).
"""
from __future__ import annotations

import copy
import importlib.util
import os
import sys
import tempfile
import types
import unittest
import warnings
from unittest.mock import patch

import haiku as hk
import jax
from jax.extend import core as jcore
from jax.interpreters import mlir
import jax.numpy as jnp
import numpy as np

from functions import contracts, cuda_utils
from tests.test_cuda_kernels import _restore_cuda_patch_state, _snapshot_cuda_patch_state


def _cos_sim(a, b) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    return float(np.dot(af, bf) / (np.linalg.norm(af) * np.linalg.norm(bf) + 1e-12))


def _make_mock_cueq_primitives(prefix: str):
    """Build custom forward/backward JAX primitives mimicking cuex.triangle_attention."""

    def _fwd_impl(q, k, v, b, m, scale):
        qf = q.astype(jnp.float32) * scale
        kf = k.astype(jnp.float32)
        vf = v.astype(jnp.float32)
        bf = b.astype(jnp.float32)
        lg = jnp.einsum("bnhqd,bnhkd->bnhqk", qf, kf) + bf
        lg = jnp.where(m, lg, -1e9)
        mx = jnp.max(lg, axis=-1, keepdims=True)
        lse = mx + jnp.log(jnp.sum(jnp.exp(lg - mx), axis=-1, keepdims=True))
        p = jnp.exp(lg - lse)
        out = jnp.einsum("bnhqk,bnhkd->bnhqd", p, vf).astype(q.dtype)
        return out, lse, mx

    def _bwd_impl(dout, q, k, v, b, m, out, lse, scale):
        qf = q.astype(jnp.float32)
        kf = k.astype(jnp.float32)
        vf = v.astype(jnp.float32)
        bf = b.astype(jnp.float32)
        df = dout.astype(jnp.float32)
        of = out.astype(jnp.float32)
        lg = jnp.einsum("bnhqd,bnhkd->bnhqk", qf * scale, kf) + bf
        lg = jnp.where(m, lg, -1e9)
        p = jnp.exp(lg - lse)
        dv = jnp.einsum("bnhqk,bnhqd->bnhkd", p, df)
        dp = jnp.einsum("bnhqd,bnhkd->bnhqk", df, vf)
        d_dot = jnp.sum(of * df, axis=-1, keepdims=True)
        ds = jnp.where(m, p * (dp - d_dot), 0.0)
        dq = jnp.einsum("bnhqk,bnhkd->bnhqd", ds, kf) * scale
        dk = jnp.einsum("bnhqk,bnhqd->bnhkd", ds, qf) * scale
        db = jnp.sum(ds, axis=1, keepdims=True)
        return dq.astype(q.dtype), dk.astype(k.dtype), dv.astype(v.dtype), db.astype(b.dtype)

    fwd_p = jcore.Primitive(f"{prefix}_fwd")
    fwd_p.multiple_results = True
    fwd_p.def_impl(lambda q, k, v, b, m, *, scale: _fwd_impl(q, k, v, b, m, scale))
    fwd_p.def_abstract_eval(
        lambda q, k, v, b, m, *, scale: (
            jax.core.ShapedArray(q.shape, q.dtype),
            jax.core.ShapedArray(q.shape[:-1] + (1,), jnp.float32),
            jax.core.ShapedArray(q.shape[:-1] + (1,), jnp.float32),
        )
    )
    mlir.register_lowering(
        fwd_p,
        mlir.lower_fun(
            lambda q, k, v, b, m, *, scale: jax.lax.optimization_barrier(_fwd_impl(q, k, v, b, m, scale)),
            multiple_results=True,
        ),
    )

    bwd_p = jcore.Primitive(f"{prefix}_bwd")
    bwd_p.multiple_results = True
    bwd_p.def_impl(lambda dout, q, k, v, b, m, out, lse, *, scale: _bwd_impl(dout, q, k, v, b, m, out, lse, scale))
    bwd_p.def_abstract_eval(
        lambda dout, q, k, v, b, m, out, lse, *, scale: (
            jax.core.ShapedArray(q.shape, q.dtype),
            jax.core.ShapedArray(k.shape, k.dtype),
            jax.core.ShapedArray(v.shape, v.dtype),
            jax.core.ShapedArray(b.shape, b.dtype),
        )
    )
    mlir.register_lowering(
        bwd_p,
        mlir.lower_fun(
            lambda dout, q, k, v, b, m, out, lse, *, scale: jax.lax.optimization_barrier(
                _bwd_impl(dout, q, k, v, b, m, out, lse, scale)
            ),
            multiple_results=True,
        ),
    )

    def _triangle_attention(q, k, v, bias, mask, scale=1.0, precision=None):
        del precision

        @jax.custom_vjp
        def _inner(qq, kk, vv, bb, mm):
            return tuple(fwd_p.bind(qq, kk, vv, bb, mm, scale=float(scale)))

        def _inner_fwd(qq, kk, vv, bb, mm):
            out, lse, mx = fwd_p.bind(qq, kk, vv, bb, mm, scale=float(scale))
            return (out, lse, mx), (qq, kk, vv, bb, mm, out, lse)

        def _inner_bwd(res, g):
            qq, kk, vv, bb, mm, out, lse = res
            dout = g[0]
            dq, dk, dv, db = bwd_p.bind(dout, qq, kk, vv, bb, mm, out, lse, scale=float(scale))
            return dq, dk, dv, db, None

        _inner.defvjp(_inner_fwd, _inner_bwd)
        # Cast bias to f32 internally (mirroring cuEquivariance non-SM100f kernels)
        return _inner(q, k, v, bias.astype(jnp.float32), mask)

    return fwd_p, bwd_p, _triangle_attention


class TestWave1CacheThresholds(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()

    def tearDown(self):
        _restore_cuda_patch_state(self._snap)

    def test_lowers_default_thresholds_and_preserves_managed_4gib_cap(self):
        jax.config.update("jax_enable_compilation_cache", True)
        jax.config.update("jax_compilation_cache_dir", "")
        jax.config.update("jax_compilation_cache_max_size", -1)
        jax.config.update("jax_persistent_cache_min_compile_time_secs", 1.0)
        jax.config.update("jax_persistent_cache_min_entry_size_bytes", 0)

        with tempfile.TemporaryDirectory() as tmp, patch.dict(
            os.environ,
            {
                "JAX_ENABLE_COMPILATION_CACHE": "true",
                "FREEBINDCRAFT_CUDA_COMPILATION_CACHE": "1",
                "XDG_CACHE_HOME": tmp,
            },
            clear=False,
        ):
            for k in (
                "JAX_COMPILATION_CACHE_DIR",
                "JAX_COMPILATION_CACHE_MAX_SIZE",
                "JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS",
                "JAX_PERSISTENT_CACHE_MIN_ENTRY_SIZE_BYTES",
                "FREEBINDCRAFT_CUDA_CACHE_THRESHOLDS",
                "FREEBINDCRAFT_CUDA_CACHE_MIN_COMPILE_SECS",
                "FREEBINDCRAFT_CUDA_CACHE_MIN_ENTRY_SIZE_BYTES",
                "BINDCRAFT_WORKER_ID",
            ):
                os.environ.pop(k, None)

            cache_dir = cuda_utils.enable_cuda_compilation_cache()
            self.assertIsNotNone(cache_dir)
            self.assertTrue(os.path.isdir(cache_dir))
            self.assertEqual(jax.config.jax_persistent_cache_min_compile_time_secs, 0)
            self.assertEqual(jax.config.jax_persistent_cache_min_entry_size_bytes, -1)
            if importlib.util.find_spec("filelock") is not None:
                self.assertEqual(jax.config.jax_compilation_cache_max_size, cuda_utils._DEFAULT_XLA_CACHE_MAX_BYTES)

    def test_preserves_explicit_jax_env_overrides_and_supports_fbc_overrides(self):
        jax.config.update("jax_enable_compilation_cache", True)
        jax.config.update("jax_compilation_cache_dir", "")
        jax.config.update("jax_persistent_cache_min_compile_time_secs", 5.0)
        jax.config.update("jax_persistent_cache_min_entry_size_bytes", 65536)

        with tempfile.TemporaryDirectory() as tmp:
            # Explicit JAX_* env vars MUST NOT be overwritten (even if FREEBINDCRAFT_* is also set)
            with patch.dict(
                os.environ,
                {
                    "JAX_ENABLE_COMPILATION_CACHE": "true",
                    "FREEBINDCRAFT_CUDA_COMPILATION_CACHE": "1",
                    "XDG_CACHE_HOME": tmp,
                    "JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS": "5.0",
                    "JAX_PERSISTENT_CACHE_MIN_ENTRY_SIZE_BYTES": "65536",
                    "FREEBINDCRAFT_CUDA_CACHE_MIN_COMPILE_SECS": "0.25",
                    "FREEBINDCRAFT_CUDA_CACHE_MIN_ENTRY_SIZE_BYTES": "1024",
                },
                clear=False,
            ):
                os.environ.pop("JAX_COMPILATION_CACHE_DIR", None)
                self.assertIsNotNone(cuda_utils.enable_cuda_compilation_cache())
                self.assertEqual(jax.config.jax_persistent_cache_min_compile_time_secs, 5.0)
                self.assertEqual(jax.config.jax_persistent_cache_min_entry_size_bytes, 65536)

            # Without JAX_* overrides, FREEBINDCRAFT_CUDA_CACHE_MIN_* overrides are honored
            with patch.dict(
                os.environ,
                {
                    "JAX_ENABLE_COMPILATION_CACHE": "true",
                    "FREEBINDCRAFT_CUDA_COMPILATION_CACHE": "1",
                    "XDG_CACHE_HOME": tmp,
                    "FREEBINDCRAFT_CUDA_CACHE_MIN_COMPILE_SECS": "0.25",
                    "FREEBINDCRAFT_CUDA_CACHE_MIN_ENTRY_SIZE_BYTES": "4096",
                },
                clear=False,
            ):
                os.environ.pop("JAX_COMPILATION_CACHE_DIR", None)
                os.environ.pop("JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS", None)
                os.environ.pop("JAX_PERSISTENT_CACHE_MIN_ENTRY_SIZE_BYTES", None)
                self.assertIsNotNone(cuda_utils.enable_cuda_compilation_cache())
                self.assertAlmostEqual(jax.config.jax_persistent_cache_min_compile_time_secs, 0.25, places=6)
                self.assertEqual(jax.config.jax_persistent_cache_min_entry_size_bytes, 4096)

            # FREEBINDCRAFT_CUDA_CACHE_THRESHOLDS=0 leaves jax.config thresholds untouched (A/B off-switch)
            jax.config.update("jax_persistent_cache_min_compile_time_secs", 1.0)
            jax.config.update("jax_persistent_cache_min_entry_size_bytes", 0)
            with patch.dict(
                os.environ,
                {
                    "JAX_ENABLE_COMPILATION_CACHE": "true",
                    "FREEBINDCRAFT_CUDA_COMPILATION_CACHE": "1",
                    "FREEBINDCRAFT_CUDA_CACHE_THRESHOLDS": "0",
                    "XDG_CACHE_HOME": tmp,
                },
                clear=False,
            ):
                os.environ.pop("JAX_COMPILATION_CACHE_DIR", None)
                os.environ.pop("JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS", None)
                os.environ.pop("JAX_PERSISTENT_CACHE_MIN_ENTRY_SIZE_BYTES", None)
                self.assertIsNotNone(cuda_utils.enable_cuda_compilation_cache())
                self.assertEqual(jax.config.jax_persistent_cache_min_compile_time_secs, 1.0)
                self.assertEqual(jax.config.jax_persistent_cache_min_entry_size_bytes, 0)

    def test_preserves_disabled_cache_metal_guard_and_no_filelock_secondary_worker_guard(self):
        jax.config.update("jax_enable_compilation_cache", True)
        jax.config.update("jax_persistent_cache_min_compile_time_secs", 1.0)
        jax.config.update("jax_persistent_cache_min_entry_size_bytes", 0)

        # Metal backend must strictly no-op
        with patch.object(cuda_utils.jax, "default_backend", return_value="metal"):
            self.assertIsNone(cuda_utils.enable_cuda_compilation_cache())
            self.assertEqual(jax.config.jax_persistent_cache_min_compile_time_secs, 1.0)
            self.assertEqual(jax.config.jax_persistent_cache_min_entry_size_bytes, 0)

        # FREEBINDCRAFT_CUDA_COMPILATION_CACHE=0 disables cache and never lowers thresholds
        with patch.dict(
            os.environ,
            {"JAX_ENABLE_COMPILATION_CACHE": "true", "FREEBINDCRAFT_CUDA_COMPILATION_CACHE": "0"},
            clear=False,
        ):
            self.assertIsNone(cuda_utils.enable_cuda_compilation_cache())
            self.assertFalse(jax.config.jax_enable_compilation_cache)
            self.assertEqual(jax.config.jax_persistent_cache_min_compile_time_secs, 1.0)
            self.assertEqual(jax.config.jax_persistent_cache_min_entry_size_bytes, 0)

        # Secondary worker without filelock must disable cache and skip thresholds
        jax.config.update("jax_enable_compilation_cache", True)
        with tempfile.TemporaryDirectory() as tmp, patch.object(
            importlib.util, "find_spec", return_value=None
        ), patch.dict(
            os.environ,
            {
                "JAX_ENABLE_COMPILATION_CACHE": "true",
                "FREEBINDCRAFT_CUDA_COMPILATION_CACHE": "1",
                "BINDCRAFT_WORKER_ID": "1",
                "XDG_CACHE_HOME": tmp,
            },
            clear=False,
        ):
            self.assertIsNone(cuda_utils.enable_cuda_compilation_cache())
            self.assertFalse(jax.config.jax_enable_compilation_cache)
            self.assertEqual(jax.config.jax_persistent_cache_min_compile_time_secs, 1.0)


class TestWave1FlashSafeCliffChunks(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()

    def tearDown(self):
        _restore_cuda_patch_state(self._snap)

    def test_vram_tier_chunk_selection_matrix_and_monotonicity(self):
        tiers_vram = (0.0, 12.0, 14.5, 22.0, 40.0, 80.0, 96.0)
        lengths = (146, 384, 385, 512, 513, 1024, 1025)

        for vram in tiers_vram:
            prev_chunk = 128
            for n in lengths:
                chunk = contracts.recommended_cuda_flash_chunk_size(n, vram)
                self.assertIn(chunk, contracts.CUDA_FLASH_CHUNK_SIZES)
                self.assertLessEqual(chunk, prev_chunk, f"Non-monotonic in N at vram={vram}, n={n}")
                prev_chunk = chunk
                self.assertEqual(cuda_utils._recommended_flash_chunk_size(n, vram), chunk)

        for n in lengths:
            prev_chunk = 32
            for vram in tiers_vram:
                chunk = contracts.recommended_cuda_flash_chunk_size(n, vram)
                self.assertGreaterEqual(chunk, prev_chunk, f"Non-monotonic in VRAM at n={n}, vram={vram}")
                prev_chunk = chunk

        # Spot-check key physical cliffs:
        # 8-12 GB / tight slice (< 10.5 GiB): cap=384; N=385 -> 32
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(10.0), 384)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(10.4), 384)
        # 16 GB (~10.5-14.4 GiB; measured RTX A4000 prod 0.85+tmol = 10.64 GiB): cap=448; N=449 -> 64, N=513 -> 32
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(10.5), 448)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(12.0), 448)
        self.assertEqual(contracts.recommended_cuda_flash_chunk_size(449, 12.0), 64)
        self.assertEqual(contracts.recommended_cuda_flash_chunk_size(513, 12.0), 32)
        # 24 GB tight (14.5..16.9 GiB): cap=512; N=513 -> 64, N=640@16.5 -> 32 (guards sb=64 inversion), N=1025 -> 32
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(14.5), 512)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(16.5), 512)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(16.9), 512)
        self.assertEqual(contracts.recommended_cuda_flash_chunk_size(513, 14.5), 64)
        self.assertEqual(contracts.recommended_cuda_flash_chunk_size(640, 16.5), 32)
        self.assertEqual(contracts.recommended_cuda_flash_chunk_size(1025, 14.5), 32)
        # 24 GB (17.0..21.9 GiB; measured RTX 4090 prod 0.85+tmol = 17.31 GiB): cap=640; N=641 -> 64
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(17.0), 640)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(18.0), 640)
        self.assertEqual(contracts.recommended_cuda_flash_chunk_size(641, 18.0), 64)
        # 32 GB (22.0..34.4 GiB; measured RTX 5090 prod 0.85+tmol = 24.02 GiB; 30 GiB/896 held): cap=768
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(22.0), 768)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(27.2), 768)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(30.0), 768)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(33.6), 768)
        self.assertEqual(contracts.recommended_cuda_flash_chunk_size(1025, 22.0), 32)
        # 48 GB (34.5..41.9 GiB; measured 45 GiB ECC L40S prod 0.85+tmol = 34.89 GiB): cap=960; N=1025 -> 128
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(34.5), 960)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(40.0), 960)
        self.assertEqual(contracts.recommended_cuda_flash_chunk_size(1025, 40.0), 128)
        # 80 GB (effective BFC 55-67.7 GiB): cap=1024; N=1025 -> 128
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(60.0), 1024)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(67.5), 1024)
        self.assertEqual(contracts.recommended_cuda_flash_chunk_size(1025, 60.0), 128)
        # 96 GB+ (effective BFC >= 68 GiB): cap=1280 (fixes N=1280 inversion); N=1281 -> 128
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(68.0), 1280)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(80.0), 1280)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(96.0), 1280)
        self.assertEqual(contracts.recommended_cuda_flash_chunk_size(1281, 80.0), 128)
        self.assertEqual(contracts.recommended_cuda_flash_chunk_size(1281, 96.0), 128)

    def test_cap384_installs_cuda_prep_model_selects_flash_chunks_and_syncs_prev_fn(self):
        from colabdesign.af import prep as af_prep

        cls = af_prep._af_prep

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

        class _Dummy(cls):
            def __init__(self, lengths, cfg_obj):
                self._cfg = cfg_obj
                self._lengths = lengths
                self.opt = {"a": 1}
                self.build_calls = []

            def _get_model(self, cfg):
                r = _Runner()
                r.config = cfg
                sb = cfg.model.global_config.subbatch_size
                self.build_calls.append(sb)
                return {
                    "runner": r,
                    "fn": ("fn", sb),
                    "grad_fn": ("grad_fn", sb),
                    "prev_fn": ("prev_fn", sb),
                    "_fbc_prev_fn_compiled": True,
                    "_fbc_fori_predict_cache": {"stale": True},
                }

            def restart(self, **kwargs):
                pass

        # Even at cap=384 (eff VRAM = 10.0 GiB -> grad_cap = 384, val_cap = 640), _cuda_prep_model MUST install!
        with patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=10.0):
            got = cuda_utils.enable_cuda_unchunked_prep(require_cuda=False)
            self.assertEqual(got, 384)
            self.assertTrue(getattr(cls, "_fbc_cuda_unchunked_patched", False))
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"

            d384 = _Dummy([234, 150], _Cfg(bf16=True))
            d384._prep_model()
            self.assertIsNone(d384._cfg.model.global_config.subbatch_size)
            self.assertEqual(d384._model["fn"], ("fn", None))
            self.assertEqual(d384._model["grad_fn"], ("grad_fn", None))
            self.assertEqual(d384._model["prev_fn"], ("prev_fn", None))
            self.assertEqual(d384.build_calls, [None])

            # N=385 is in the 10.0 GiB split band (grad_cap=384 < 385 <= val_cap=640):
            # grad_fn uses Flash chunk 32 while forward fn/prev_fn stay unchunked (None).
            d385 = _Dummy([235, 150], _Cfg(bf16=True))
            d385._prep_model()
            self.assertEqual(d385._cfg.model.global_config.subbatch_size, 32)
            self.assertEqual(d385._model["grad_fn"], ("grad_fn", 32))
            self.assertEqual(d385._model["fn"], ("fn", None))
            self.assertEqual(d385._model["prev_fn"], ("prev_fn", None))
            self.assertIs(d385._model["_fbc_prev_fn_compiled"], False)
            self.assertNotIn("_fbc_fori_predict_cache", d385._model)
            self.assertEqual(d385.build_calls, [32, None])

            # Above val_cap=640 (N=641): single clean build chunks grad_fn, fn, and prev_fn together
            d641 = _Dummy([441, 200], _Cfg(bf16=True))
            d641._prep_model()
            self.assertEqual(d641._cfg.model.global_config.subbatch_size, 32)
            self.assertEqual(d641._model["fn"], ("fn", 32))
            self.assertEqual(d641._model["grad_fn"], ("grad_fn", 32))
            self.assertEqual(d641._model["prev_fn"], ("prev_fn", 32))
            self.assertIs(d641._model["_fbc_prev_fn_compiled"], False)
            self.assertNotIn("_fbc_fori_predict_cache", d641._model)
            self.assertEqual(d641.build_calls, [32])

            # Explicit FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE override (declared {32, 64, 128} only)
            for override in (32, 64, 128):
                with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE": str(override)}, clear=False):
                    d_ov = _Dummy([235, 150], _Cfg(bf16=True))
                    d_ov._prep_model()
                    self.assertEqual(d_ov._cfg.model.global_config.subbatch_size, override)
                    self.assertEqual(d_ov._model["grad_fn"], ("grad_fn", override))
                    self.assertEqual(d_ov._model["prev_fn"], ("prev_fn", None))
                    d_ov_hi = _Dummy([441, 200], _Cfg(bf16=True))
                    d_ov_hi._prep_model()
                    self.assertEqual(d_ov_hi._model["grad_fn"], ("grad_fn", override))
                    self.assertEqual(d_ov_hi._model["prev_fn"], ("prev_fn", override))

            # Invalid overrides outside {32, 64, 128} warn and fall back to VRAM-tiered chunk size
            for bad_val in ("16", "48", "256", "1000", "abc"):
                with self.subTest(bad_override=bad_val):
                    with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE": bad_val}, clear=False):
                        with warnings.catch_warnings(record=True) as caught:
                            warnings.simplefilter("always")
                            d_bad = _Dummy([235, 150], _Cfg(bf16=True))
                            d_bad._prep_model()
                        self.assertEqual(d_bad._cfg.model.global_config.subbatch_size, 32)
                        self.assertTrue(
                            any("FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE" in str(w.message) for w in caught),
                            f"Expected warning for invalid chunk size {bad_val!r}",
                        )

            # Tier-2 cudnn_tri_attn and FP32 MUST stay conservative at subbatch_size=4
            d385_fp32 = _Dummy([235, 150], _Cfg(bf16=False))
            d385_fp32._prep_model()
            self.assertEqual(d385_fp32._cfg.model.global_config.subbatch_size, 4)

            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cudnn_tri_attn"
            d385_cudnn = _Dummy([235, 150], _Cfg(bf16=True))
            d385_cudnn._prep_model()
            self.assertEqual(d385_cudnn._cfg.model.global_config.subbatch_size, 4)

        # With FREEBINDCRAFT_CUDA_FLASH_CHUNKS=0 and both grad+val caps at 384 (<10 GiB or explicit 384),
        # enable_cuda_unchunked_prep returns early without installing; at 12 GiB (val_cap=640 > 384), it installs.
        _restore_cuda_patch_state(self._snap)
        with patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=8.0), patch.dict(
            os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "0"}, clear=False
        ):
            self.assertEqual(cuda_utils.enable_cuda_unchunked_prep(require_cuda=False), 384)
            self.assertFalse(getattr(cls, "_fbc_cuda_unchunked_patched", False))

        _restore_cuda_patch_state(self._snap)
        with patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=12.0), patch.dict(
            os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "0"}, clear=False
        ):
            self.assertEqual(cuda_utils.enable_cuda_unchunked_prep(max_len=384, require_cuda=False), 384)
            self.assertFalse(getattr(cls, "_fbc_cuda_unchunked_patched", False))

    def test_reused_model_object_rebuilds_cleanly_across_below_above_below_cliff(self):
        from colabdesign.af import prep as af_prep

        cls = af_prep._af_prep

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

        class _ReusableDummy(cls):
            def __init__(self, lengths, cfg_obj):
                self._cfg = cfg_obj
                self._lengths = list(lengths)
                self.opt = {"a": 1}
                self.build_history = []

            def _get_model(self, cfg):
                r = _Runner()
                r.config = cfg
                sb = cfg.model.global_config.subbatch_size
                self.build_history.append(sb)
                return {
                    "runner": r,
                    "fn": ("fn", sb, len(self.build_history)),
                    "grad_fn": ("grad_fn", sb, len(self.build_history)),
                    "prev_fn": ("prev_fn", sb, len(self.build_history)),
                    "_fbc_prev_fn_compiled": True,
                    "_fbc_fori_predict_cache": {"stale": len(self.build_history)},
                }

            def restart(self, **kwargs):
                pass

        with patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=12.0):
            cuda_utils.enable_cuda_unchunked_prep(require_cuda=False)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"

            shared_cfg = _Cfg(bf16=True)
            obj = _ReusableDummy([230, 150], shared_cfg)

            # 1. Below cliff (N=380 <= 384) -> unchunked (None)
            obj._prep_model()
            self.assertIsNone(obj._cfg.model.global_config.subbatch_size)
            self.assertEqual(obj._model["fn"], ("fn", None, 1))
            self.assertEqual(obj._model["grad_fn"], ("grad_fn", None, 1))
            self.assertEqual(obj._model["prev_fn"], ("prev_fn", None, 1))
            self.assertIs(obj._model["_fbc_prev_fn_compiled"], False)
            self.assertNotIn("_fbc_fori_predict_cache", obj._model)
            self.assertEqual(obj._fbc_cuda_subbatch_size, None)
            self.assertEqual(shared_cfg.model.global_config.subbatch_size, 4)

            # Same side / same policy (N=448 <= 448 on 12.0 GiB) must NOT needlessly rebuild
            obj._model["_fbc_fori_predict_cache"] = {"warm": True}
            obj._lengths = [298, 150]
            obj._prep_model()
            self.assertEqual(obj.build_history, [None])
            self.assertIn("_fbc_fori_predict_cache", obj._model)

            # 2. Cross into split band (448 < N=449 <= 640) -> grad chunk 64, fwd unchunked None on 12 GiB
            obj._lengths = [299, 150]
            obj._prep_model()
            self.assertEqual(obj._cfg.model.global_config.subbatch_size, 64)
            self.assertEqual(obj._model["runner"].config.model.global_config.subbatch_size, 64)
            self.assertEqual(obj._model["grad_fn"], ("grad_fn", 64, 2))
            self.assertEqual(obj._model["fn"], ("fn", None, 3))
            self.assertEqual(obj._model["prev_fn"], ("prev_fn", None, 3))
            self.assertIs(obj._model["_fbc_prev_fn_compiled"], False)
            self.assertNotIn("_fbc_fori_predict_cache", obj._model)
            self.assertEqual(obj._fbc_cuda_subbatch_size, 64)
            self.assertIsNone(obj._fbc_cuda_fwd_subbatch_size)

            # 3. Step down grad chunk size within split band (N=513 on 12 GiB -> grad 32, fwd None)
            obj._lengths = [313, 200]
            obj._prep_model()
            self.assertEqual(obj._cfg.model.global_config.subbatch_size, 32)
            self.assertEqual(obj._model["grad_fn"], ("grad_fn", 32, 4))
            self.assertEqual(obj._model["fn"], ("fn", None, 5))
            self.assertEqual(obj._model["prev_fn"], ("prev_fn", None, 5))
            self.assertEqual(obj._fbc_cuda_subbatch_size, 32)
            self.assertIsNone(obj._fbc_cuda_fwd_subbatch_size)

            # 4. Cross above val_cap (N=641 > 640) -> both grad and fwd chunked (32) in one build
            obj._lengths = [441, 200]
            obj._prep_model()
            self.assertEqual(obj._cfg.model.global_config.subbatch_size, 32)
            self.assertEqual(obj._model["grad_fn"], ("grad_fn", 32, 6))
            self.assertEqual(obj._model["fn"], ("fn", 32, 6))
            self.assertEqual(obj._model["prev_fn"], ("prev_fn", 32, 6))
            self.assertEqual(obj._fbc_cuda_subbatch_size, 32)
            self.assertEqual(obj._fbc_cuda_fwd_subbatch_size, 32)

            # 5. Cross back below cliff (N=360 <= 384) -> back to unchunked (None)
            obj._lengths = [210, 150]
            obj._prep_model()
            self.assertIsNone(obj._cfg.model.global_config.subbatch_size)
            self.assertEqual(obj._model["runner"].config.model.global_config.subbatch_size, None)
            self.assertEqual(obj._model["fn"], ("fn", None, 7))
            self.assertEqual(obj._model["grad_fn"], ("grad_fn", None, 7))
            self.assertEqual(obj._model["prev_fn"], ("prev_fn", None, 7))
            self.assertIs(obj._model["_fbc_prev_fn_compiled"], False)
            self.assertNotIn("_fbc_fori_predict_cache", obj._model)
            self.assertEqual(obj._fbc_cuda_subbatch_size, None)
            self.assertEqual(obj._fbc_cuda_fwd_subbatch_size, None)
            self.assertEqual(obj.build_history, [None, 64, None, 32, None, 32, None])

    def test_remainder_shard_dispatch_and_parity_on_odd_lengths_and_msa_exclusion(self):
        from colabdesign.af.alphafold.model import config, modules

        seen_cueq_shapes: list[tuple[int, int, int, int, int]] = []
        _, _, mock_tri_attn = _make_mock_cueq_primitives("wave1_chunk")

        def _spy_cueq_tri_attn(q, k, v, bias, mask, scale=1.0, precision=None):
            seen_cueq_shapes.append(tuple(int(d) for d in q.shape))
            # Verify full key/bias axes are preserved on every shard (including remainder!)
            assert bias.shape[3] == q.shape[3] and bias.shape[4] == k.shape[3]
            return mock_tri_attn(q, k, v, bias, mask, scale=scale, precision=precision)

        fake_cuex = types.SimpleNamespace(triangle_attention=_spy_cueq_tri_attn)

        with patch.dict(sys.modules, {"cuequivariance_jax": fake_cuex}), \
             patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_ATTN": "cueq", "FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "1"}, clear=False), \
             patch.object(cuda_utils, "_verify_cueq_tri_attn", return_value=True), \
             patch.object(cuda_utils, "_cuda_compute_capability", return_value=(9, 0)):
            chosen = cuda_utils.enable_cuda_flash_attention(min_batch=32, min_seq_len=16, require_cuda=False)
            self.assertEqual(chosen, "cueq_tri_attn")

            # 1. Trace-verify exact remainder shard dispatch on cliff lengths N=385 (r=1), N=513 (r=1), N=147 (r=19)
            for n_len, chunk_sz, exp_rem, d_head in ((385, 64, 1, 32), (513, 128, 1, 32), (147, 32, 19, 16)):
                cfg = copy.deepcopy(config.model_config("model_1_multimer"))
                gc = cfg.model.global_config
                gc.bfloat16 = True
                gc.subbatch_size = chunk_sz
                gc.zero_init = False
                ta_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node)
                ta_cfg.num_head = 4
                c_z = 4 * d_head
                ta_cfg.key_dim = c_z
                ta_cfg.value_dim = c_z

                fn = hk.without_apply_rng(
                    hk.transform(
                        lambda x, m: modules.TriangleAttention(ta_cfg, gc, name="triangle_attention_starting_node")(x, m)
                    )
                )
                x_s = jax.ShapeDtypeStruct((n_len, n_len, c_z), jnp.bfloat16)
                m_s = jax.ShapeDtypeStruct((n_len, n_len), jnp.float32)
                params_s = jax.eval_shape(fn.init, jax.random.PRNGKey(0), x_s, m_s)
                seen_cueq_shapes.clear()
                jax.eval_shape(fn.apply, params_s, x_s, m_s)
                dispatched_batches = {s[1] for s in seen_cueq_shapes}
                self.assertIn(chunk_sz, dispatched_batches, f"Missing regular shard {chunk_sz} for N={n_len}")
                self.assertIn(exp_rem, dispatched_batches, f"Missing remainder shard {exp_rem} for N={n_len}")
                self.assertTrue(all(s[3] == n_len and s[4] == d_head for s in seen_cueq_shapes))

            # 2. Numeric forward + VJP gradient parity on odd N=65 (r=1, D=32) and N=51 (r=19, D=16), both orientations
            orig_attn = self._snap["attn_call"]
            orig_ta = self._snap["ta_call"]
            for n_len, chunk_sz, d_head, attr_name in (
                (65, 32, 32, "triangle_attention_starting_node"),
                (51, 32, 16, "triangle_attention_ending_node"),
            ):
                cfg = copy.deepcopy(config.model_config("model_1_multimer"))
                gc_ref = copy.deepcopy(cfg.model.global_config)
                gc_ref.bfloat16 = True
                gc_ref.subbatch_size = None
                gc_ref.zero_init = False
                gc_chk = copy.deepcopy(gc_ref)
                gc_chk.subbatch_size = chunk_sz
                ta_cfg = copy.deepcopy(getattr(cfg.model.embeddings_and_evoformer.evoformer, attr_name))
                ta_cfg.num_head = 4
                c_z = 4 * d_head
                ta_cfg.key_dim = c_z
                ta_cfg.value_dim = c_z

                x = jax.random.normal(jax.random.PRNGKey(101), (n_len, n_len, c_z), jnp.bfloat16) * 0.2
                mask = jnp.ones((n_len, n_len), jnp.float32).at[n_len - 2 :, :].set(0.0).at[:, n_len - 2 :].set(0.0)

                # Reference unpatched unchunked stock
                patched_attn = modules.Attention.__call__
                patched_ta = modules.TriangleAttention.__call__
                modules.Attention.__call__ = orig_attn
                modules.TriangleAttention.__call__ = orig_ta
                fn_ref = hk.without_apply_rng(
                    hk.transform(lambda xx: modules.TriangleAttention(ta_cfg, gc_ref, name=attr_name)(xx, mask))
                )
                params = fn_ref.init(jax.random.PRNGKey(102), x)
                v_ref, g_ref = jax.value_and_grad(
                    lambda xx, pp: jnp.sum(fn_ref.apply(pp, xx)[: n_len - 2, : n_len - 2].astype(jnp.float32) ** 2),
                    argnums=(0, 1),
                )(x, params)

                # Patched flash-chunked with remainder shard
                modules.Attention.__call__ = patched_attn
                modules.TriangleAttention.__call__ = patched_ta
                fn_got = hk.without_apply_rng(
                    hk.transform(lambda xx: modules.TriangleAttention(ta_cfg, gc_chk, name=attr_name)(xx, mask))
                )
                seen_cueq_shapes.clear()
                v_got, g_got = jax.value_and_grad(
                    lambda xx, pp: jnp.sum(fn_got.apply(pp, xx)[: n_len - 2, : n_len - 2].astype(jnp.float32) ** 2),
                    argnums=(0, 1),
                )(x, params)
                self.assertIn(chunk_sz, {s[1] for s in seen_cueq_shapes})
                self.assertIn(n_len % chunk_sz, {s[1] for s in seen_cueq_shapes})
                self.assertAlmostEqual(float(v_got), float(v_ref), delta=max(0.05, 0.02 * abs(float(v_ref))))
                self.assertGreater(_cos_sim(g_got[0][: n_len - 2, : n_len - 2], g_ref[0][: n_len - 2, : n_len - 2]), 0.998)

            # 3. MSARowAttentionWithPairBias (S=2, N=65, subbatch_size=32) MUST NOT hijack cueq_tri_attn,
            #    even when wrapped in a misleading parent name containing "triangle_attention"!
            cfg = copy.deepcopy(config.model_config("model_1_multimer"))
            gc = cfg.model.global_config
            gc.bfloat16 = True
            gc.subbatch_size = 32
            gc.zero_init = False
            msa_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.msa_row_attention_with_pair_bias)
            msa_cfg.num_head = 4
            msa_cfg.key_dim = 128
            msa_cfg.value_dim = 128
            for mod_name in ("msa_row_attention_with_pair_bias", "fake_triangle_attention_wrapper"):
                with self.subTest(msa_parent_name=mod_name):
                    fn_msa = hk.without_apply_rng(
                        hk.transform(
                            lambda ma, mm, pa, _n=mod_name: modules.MSARowAttentionWithPairBias(
                                msa_cfg, gc, name=_n
                            )(ma, mm, pa)
                        )
                    )
                    ma_s = jax.ShapeDtypeStruct((2, 65, 128), jnp.bfloat16)
                    mm_s = jax.ShapeDtypeStruct((2, 65), jnp.float32)
                    pa_s = jax.ShapeDtypeStruct((65, 65, 64), jnp.bfloat16)
                    params_msa = jax.eval_shape(fn_msa.init, jax.random.PRNGKey(3), ma_s, mm_s, pa_s)
                    seen_cueq_shapes.clear()
                    jax.eval_shape(fn_msa.apply, params_msa, ma_s, mm_s, pa_s)
                    self.assertEqual(
                        seen_cueq_shapes,
                        [],
                        f"MSARowAttentionWithPairBias ({mod_name}) S=2 should not dispatch to cueq_tri_attn",
                    )

            # 3b. Direct Attention call with misleading module name containing "triangle_attention"
            #     outside _CTX_IN_TRIANGLE_ATTENTION must NOT relax min_batch.
            attn_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node)
            attn_cfg.num_head = 4
            attn_cfg.key_dim = 128
            attn_cfg.value_dim = 128
            attn_cfg.gating = True
            q_small = jax.ShapeDtypeStruct((4, 65, 128), jnp.bfloat16)
            bias_small = jax.ShapeDtypeStruct((4, 1, 1, 65), jnp.float32)
            nb_small = jax.ShapeDtypeStruct((4, 65, 65), jnp.bfloat16)
            fn_misleading = hk.without_apply_rng(
                hk.transform(
                    lambda q, b, nb: modules.Attention(attn_cfg, gc, 128, name="triangle_attention_impostor")(
                        q, q, b, nonbatched_bias=nb
                    )
                )
            )
            params_mis = jax.eval_shape(fn_misleading.init, jax.random.PRNGKey(5), q_small, bias_small, nb_small)
            seen_cueq_shapes.clear()
            jax.eval_shape(fn_misleading.apply, params_mis, q_small, bias_small, nb_small)
            self.assertEqual(
                seen_cueq_shapes,
                [],
                "Misleading module_name outside _CTX_IN_TRIANGLE_ATTENTION must not relax min_batch",
            )

            # 3c. Unchunked gc_subbatch=None inside _CTX_IN_TRIANGLE_ATTENTION must NOT relax min_batch!
            gc_none = copy.deepcopy(cfg.model.global_config)
            gc_none.bfloat16 = True
            gc_none.subbatch_size = None
            gc_none.zero_init = False
            fn_unchunked_small = hk.without_apply_rng(
                hk.transform(
                    lambda q, b, nb: modules.Attention(attn_cfg, gc_none, 128, name="attention")(
                        q, q, b, nonbatched_bias=nb
                    )
                )
            )
            params_us = jax.eval_shape(fn_unchunked_small.init, jax.random.PRNGKey(6), q_small, bias_small, nb_small)
            seen_cueq_shapes.clear()
            tok = cuda_utils._CTX_IN_TRIANGLE_ATTENTION.set(True)
            try:
                jax.eval_shape(fn_unchunked_small.apply, params_us, q_small, bias_small, nb_small)
            finally:
                cuda_utils._CTX_IN_TRIANGLE_ATTENTION.reset(tok)
            self.assertEqual(
                seen_cueq_shapes,
                [],
                "Unchunked gc_subbatch=None inside _CTX_IN_TRIANGLE_ATTENTION must not relax min_batch",
            )

            # Also verify a genuine unchunked small TriangleAttention (N=24, subbatch_size=None) stays off cueq
            ta_small_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node)
            ta_small_cfg.num_head = 4
            ta_small_cfg.key_dim = 128
            ta_small_cfg.value_dim = 128
            fn_ta_small = hk.without_apply_rng(
                hk.transform(lambda x, m: modules.TriangleAttention(ta_small_cfg, gc_none)(x, m))
            )
            xs_small = jax.ShapeDtypeStruct((24, 24, 128), jnp.bfloat16)
            ms_small = jax.ShapeDtypeStruct((24, 24), jnp.float32)
            ps_small = jax.eval_shape(fn_ta_small.init, jax.random.PRNGKey(7), xs_small, ms_small)
            seen_cueq_shapes.clear()
            jax.eval_shape(fn_ta_small.apply, ps_small, xs_small, ms_small)
            self.assertEqual(seen_cueq_shapes, [])

            # 4. With FREEBINDCRAFT_CUDA_FLASH_CHUNKS=0 and subbatch_size=4, cueq MUST NOT run (stock A/B)
            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "0"}, clear=False):
                gc_s4 = copy.deepcopy(cfg.model.global_config)
                gc_s4.bfloat16 = True
                gc_s4.subbatch_size = 4
                ta_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node)
                ta_cfg.num_head = 4
                ta_cfg.key_dim = 128
                ta_cfg.value_dim = 128
                fn_s4 = hk.without_apply_rng(
                    hk.transform(lambda x, m: modules.TriangleAttention(ta_cfg, gc_s4)(x, m))
                )
                xs = jax.ShapeDtypeStruct((65, 65, 128), jnp.bfloat16)
                ms = jax.ShapeDtypeStruct((65, 65), jnp.float32)
                ps = jax.eval_shape(fn_s4.init, jax.random.PRNGKey(4), xs, ms)
                seen_cueq_shapes.clear()
                jax.eval_shape(fn_s4.apply, ps, xs, ms)
                self.assertEqual(seen_cueq_shapes, [])

    def test_enable_cuda_fast_kernels_reports_wave1_toggles_cleanly(self):
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "enable_cuda_compilation_cache", return_value="/tmp/cache"), \
             patch.object(cuda_utils, "enable_cuda_flash_attention", return_value="cueq_tri_attn"), \
             patch.object(cuda_utils, "enable_cuda_tri_mul", return_value=True), \
             patch.object(cuda_utils, "enable_cuda_fast_opm", return_value=True), \
             patch.object(cuda_utils, "enable_cuda_unchunked_prep", return_value=384), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "1",
                 },
                 clear=False,
             ):
            enabled = cuda_utils.enable_cuda_fast_kernels()
            self.assertEqual(enabled.get("flash_attn"), "cueq_tri_attn")
            self.assertTrue(enabled.get("tri_mul"))
            self.assertTrue(enabled.get("flash_chunks"))
            self.assertNotIn("unchunked_prep", enabled)
            self.assertTrue(
                set(enabled.keys()).issubset({"xla_cache", "flash_attn", "tri_mul", "fused_ln", "fast_opm", "extra_msa_skip", "skip_dead_dropout", "flash_chunks", "val_scan"}),
                f"Unexpected extra kernel flags reported: {sorted(enabled.keys())}",
            )

        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "enable_cuda_compilation_cache", return_value="/tmp/cache"), \
             patch.object(cuda_utils, "enable_cuda_flash_attention", return_value="cueq_tri_attn"), \
             patch.object(cuda_utils, "enable_cuda_tri_mul", return_value=True), \
             patch.object(cuda_utils, "enable_cuda_fast_opm", return_value=True), \
             patch.object(cuda_utils, "enable_cuda_unchunked_prep", return_value=1024), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "0",
                 },
                 clear=False,
             ):
            enabled = cuda_utils.enable_cuda_fast_kernels()
            self.assertEqual(enabled.get("unchunked_prep"), 1024)
            self.assertNotIn("flash_chunks", enabled)
            self.assertTrue(
                set(enabled.keys()).issubset({"xla_cache", "flash_attn", "tri_mul", "fused_ln", "fast_opm", "extra_msa_skip", "skip_dead_dropout", "unchunked_prep", "val_scan"}),
                f"Unexpected extra kernel flags reported: {sorted(enabled.keys())}",
            )


if __name__ == "__main__":
    unittest.main()
