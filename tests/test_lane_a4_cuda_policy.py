# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Unit tests for Lane A4 Epoch 1a (Item 1.2): split forward/gradient CUDA caps.

Covers:
  - Gradient and forward unchunked VRAM tier tables across physical 16 / 24 / 48 /
    80 / 96 / 141 / 180 GB SKUs under 0.70-0.85 BFC fractions.
  - 96 GB N=1280 unchunked gradient fix (effective_vram_gib >= 68.0 -> 1280) while
    preserving 80 GB at 1024, 48 GB at 768, 24 GB at 512 (never raised), and 16 GB at 384.
  - Per-callable split subbatching in ``_cuda_prep_model`` (chunked Flash ``grad_fn``
    + unchunked Flash ``fn``/``prev_fn`` in ``grad_cap < N <= val_cap``) across
    24 GB (N=512/513/768/1024/1025), 16 GB (N=384/385/640/641), and 96 GB (N=1280/1536).
  - ``ValidationModelRuntime`` propagation of ``validation_only=True`` to the forward
    unchunked tier and ``fbc_val_only=True`` config stamping.
  - Explicit programmatic ``max_len`` / ``val_max_len`` overrides, env-var overrides
    (``FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN`` and ``BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN``),
    invalid env warnings, FP32 / cuDNN / kill-switch conservative 384 guards, and
    multi-worker coordinator parity.
"""
from __future__ import annotations

import ast
import contextlib
import copy
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch
import warnings

import haiku as hk
import jax
import jax.numpy as jnp
import numpy as np

from functions import colabdesign_utils, contracts, cuda_policy, cuda_utils
import bindcraft_stdlib
from tests.test_cuda_kernels import _cos_sim, _restore_cuda_patch_state, _snapshot_cuda_patch_state
from tests.test_cuda_wave1 import _make_mock_cueq_primitives

ROOT = Path(__file__).resolve().parents[1]


def _rel_l2(a, b) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    return float(np.linalg.norm(af - bf) / (np.linalg.norm(bf) + 1e-12))


def _make_dummy_prep_cls():
    from colabdesign.af import prep as af_prep

    class _GC:
        def __init__(self, bf16: bool = True):
            self.subbatch_size = 4
            self.bfloat16 = bf16

    class _ModelCfg:
        def __init__(self, bf16: bool = True):
            self.global_config = _GC(bf16=bf16)

    class _Cfg:
        def __init__(self, bf16: bool = True):
            self.model = _ModelCfg(bf16=bf16)

    class _Runner:
        def __init__(self, cfg):
            self.config = cfg

    class _Dummy(af_prep._af_prep):
        def __init__(self, lengths, cfg_obj=None, *, bf16: bool = True):
            self._cfg = _Cfg(bf16=bf16) if cfg_obj is None else cfg_obj
            self._lengths = list(lengths)
            self.opt = {"a": 1}
            self.build_calls: list[tuple[int | None, bool]] = []
            self.restart_kwargs: list[dict] = []

        def _get_model(self, cfg):
            gc = cfg.model.global_config
            sb = gc.subbatch_size
            val_only = bool(getattr(gc, "fbc_val_only", False))
            self.build_calls.append((sb, val_only))
            return {
                "runner": _Runner(cfg),
                "fn": ("fn", sb, val_only, len(self.build_calls)),
                "grad_fn": ("grad_fn", sb, val_only, len(self.build_calls)),
                "prev_fn": ("prev_fn", sb, val_only, len(self.build_calls)),
                "_fbc_prev_fn_compiled": True,
                "_fbc_fori_predict_cache": {"stale": len(self.build_calls)},
            }

        def restart(self, **kwargs):
            self.restart_kwargs.append(dict(kwargs))

    return _Cfg, _Dummy


class TestLaneA4VramTierTables(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()

    def tearDown(self):
        _restore_cuda_patch_state(self._snap)

    def test_all_sku_vram_tiers_gradient_and_forward_caps(self):
        # (sku_label, effective_vram_gib, expected_grad_cap, expected_val_cap)
        sku_cases = (
            ("unknown_zero", 0.0, 384, 384),
            ("negative", -4.0, 384, 384),
            ("nan", float("nan"), 384, 384),
            ("tiny_8gib", 8.0, 384, 384),
            # 16 GB RTX A4000 (0.68-0.85 BFC -> ~10.6-13.6 GiB; 10.5..14.5 -> 448 grad, 640 val)
            ("below_16gb_threshold", 10.4, 384, 640),
            ("a4000_16gb_prod_tmol_085", 10.64, 448, 640),
            ("a4000_16gb_070", 10.9, 448, 640),
            ("a4000_16gb_075", 12.0, 448, 640),
            ("a4000_16gb_085", 13.6, 448, 640),
            # 24 GB tight (14.5..16.9 GiB -> 512 grad) & 24 GB RTX 4090 (17.0..21.9 GiB -> 640 grad, 1024 val)
            ("rtx4090_24gb_tight_edge", 14.5, 512, 640),
            ("rtx4090_24gb_tight_16", 16.0, 512, 1024),
            ("rtx4090_24gb_070", 16.5, 512, 1024),
            ("rtx4090_24gb_floor_17", 17.0, 640, 1024),
            ("rtx4090_24gb_prod_tmol_085", 17.31, 640, 1024),
            ("rtx4090_24gb_075", 18.0, 640, 1024),
            ("rtx4090_24gb_085", 20.4, 640, 1024),
            ("rtx4090_24gb_upper_edge", 21.9, 640, 1024),
            # 32 GB RTX 5090 (22.0..34.4 GiB -> 768 grad; 30 GiB/896 tier held pending floor qualification)
            ("gpu_32gb_070", 22.4, 768, 1024),
            ("rtx5090_32gb_prod_tmol_085", 24.02, 768, 1024),
            ("rtx5090_32gb_085_raw", 27.1, 768, 1024),
            ("gpu_32gb_upper_edge", 29.9, 768, 1280),
            # 48 GB L40 / L40S / RTX 6000 Ada (34.5..41.9 -> 960 grad, 1280 val; <34.5 stays 768)
            ("l40s_48gb_ecc_070", 31.5, 768, 1280),
            ("l40_48gb_070", 33.6, 768, 1280),
            ("l40s_48gb_ecc_prod_tmol_085", 34.89, 960, 1280),
            ("l40_48gb_075", 36.0, 960, 1280),
            ("l40_48gb_085", 40.8, 960, 1280),
            ("l40_48gb_upper_edge", 41.9, 960, 1280),
            # 80 GB H100 / A100 (0.70-0.85 BFC -> ~55.4-67.7 GiB; stays at 1024 grad!)
            ("gpu_64gb_edge", 42.0, 1024, 1280),
            ("h100_80gb_070", 55.4, 1024, 1536),
            ("h100_80gb_075", 60.0, 1024, 1536),
            ("h100_80gb_085_tmol", 65.4, 1024, 1536),
            ("h100_80gb_085_raw_phys", 67.7, 1024, 1536),
            ("below_96gb_threshold", 67.99, 1024, 1536),
            # 96 GB RTX PRO 6000 / 141 GB H200 / 180 GB B200 (>= 68.0 GiB -> 1280 grad, 2048 val!)
            ("rtx6000pro_96gb_threshold", 68.0, 1280, 2048),
            ("rtx6000pro_96gb_075", 72.0, 1280, 2048),
            ("rtx6000pro_96gb_085_tmol", 78.3, 1280, 2048),
            ("rtx6000pro_96gb_085_raw", 81.6, 1280, 2048),
            ("h200_141gb_075", 105.75, 1280, 2048),
            ("b200_180gb_085", 153.0, 1280, 2048),
        )
        clean_env: dict[str, str] = {}
        for label, vram, exp_grad, exp_val in sku_cases:
            with self.subTest(sku=label, vram=vram):
                self.assertEqual(cuda_policy.recommended_unchunked_max_len(vram, validation_only=False), exp_grad)
                self.assertEqual(cuda_policy.recommended_unchunked_max_len(vram, validation_only=True), exp_val)
                self.assertEqual(cuda_utils._recommended_unchunked_max_len(vram, validation_only=False), exp_grad)
                self.assertEqual(cuda_utils._recommended_unchunked_max_len(vram, validation_only=True), exp_val)
                self.assertEqual(
                    cuda_policy.cuda_subbatch_threshold(effective_vram_gib=vram, validation_only=False, environ=clean_env),
                    exp_grad,
                )
                self.assertEqual(
                    cuda_policy.cuda_subbatch_threshold(effective_vram_gib=vram, validation_only=True, environ=clean_env),
                    exp_val,
                )
                if vram == vram:  # not NaN
                    self.assertEqual(contracts.recommended_cuda_unchunked_max_len(vram), exp_grad)

    def test_tier_monotonicity_and_val_never_below_grad(self):
        vram_ladder = (
            0.0, 5.0, 9.9, 10.0, 10.4, 10.5, 12.0, 14.4, 14.5, 14.9, 15.0,
            16.4, 16.5, 18.0, 21.9, 22.0, 24.0, 27.9, 28.0, 29.9, 30.0,
            34.4, 34.5, 41.9, 42.0, 47.9, 48.0, 67.9, 68.0, 81.6, 153.0,
        )
        prev_grad = 0
        prev_val = 0
        for vram in vram_ladder:
            g = cuda_policy.recommended_unchunked_max_len(vram, validation_only=False)
            v = cuda_policy.recommended_unchunked_max_len(vram, validation_only=True)
            self.assertGreaterEqual(g, prev_grad, f"grad cap decreased at {vram}")
            self.assertGreaterEqual(v, prev_val, f"val cap decreased at {vram}")
            self.assertGreaterEqual(v, g, f"val cap {v} < grad cap {g} at {vram}")
            prev_grad, prev_val = g, v

    def test_design_workers_coordinator_agrees_with_96gb_1280_tier(self):
        dw = bindcraft_stdlib.load_design_workers(repo_root=ROOT)
        self.assertEqual(tuple(dw.CUDA_UNCHUNKED_TIERS_GIB), tuple(contracts.CUDA_UNCHUNKED_TIERS_GIB))
        self.assertEqual(dw.recommended_cuda_unchunked_max_len(67.5), 1024)
        self.assertEqual(dw.recommended_cuda_unchunked_max_len(68.0), 1280)
        self.assertEqual(dw.recommended_cuda_unchunked_max_len(78.3), 1280)

        # Solo 96 GB RTX PRO 6000 under default 0.85 cap + tmol must plan unchunked_max_len=1280
        # so design_workers never exports a stale 1024 env cap that clobbers N=1280!
        self.assertEqual(
            dw._effective_unchunked_cap_for_slice(78.3, kernel_mode="cueq_o2", worker_count=1, environ={}),
            1280,
        )
        # Solo 80 GB H100 under default 0.85 cap + tmol (~65.4 GiB) stays at 1024
        self.assertEqual(
            dw._effective_unchunked_cap_for_slice(65.4, kernel_mode="cueq_o2", worker_count=1, environ={}),
            1024,
        )
        # Solo 48 GB ECC L40S under default 0.85 cap + tmol (~34.9 GiB) plans 960
        self.assertEqual(
            dw._effective_unchunked_cap_for_slice(34.9, kernel_mode="cueq_o2", worker_count=1, environ={}),
            960,
        )
        # Solo 32 GB RTX 5090 under default 0.85 cap + tmol (~24.0 GiB) stays at 768
        self.assertEqual(
            dw._effective_unchunked_cap_for_slice(24.0, kernel_mode="cueq_o2", worker_count=1, environ={}),
            768,
        )
        # Solo 24 GB 4090 (~17.9 GiB) plans 640
        self.assertEqual(
            dw._effective_unchunked_cap_for_slice(17.9, kernel_mode="cueq_o2", worker_count=1, environ={}),
            640,
        )
        # Solo 16 GB A4000 (~10.64 GiB) plans 448
        self.assertEqual(
            dw._effective_unchunked_cap_for_slice(10.64, kernel_mode="cueq_o2", worker_count=1, environ={}),
            448,
        )

    def test_policy_module_has_zero_heavy_imports_and_zero_mutable_runtime_globals(self):
        src = (ROOT / "functions" / "cuda_policy.py").read_text(encoding="utf-8")
        tree = ast.parse(src)
        top_roots = set()
        for node in tree.body:
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top_roots.add(alias.name.split(".", 1)[0])
            elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
                top_roots.add(node.module.split(".", 1)[0])
        self.assertEqual(top_roots & {"jax", "haiku", "colabdesign", "numpy", "torch", "cuequivariance_jax"}, set())
        # All mutable CUDA runtime globals live in cuda_utils, never cuda_policy
        for name in (
            "_CUDA_UNCHUNKED_MAX_LEN",
            "_CUDA_VAL_UNCHUNKED_MAX_LEN",
            "_CUDA_GRAD_UNCHUNKED_EXPLICIT",
            "_CUDA_VAL_UNCHUNKED_EXPLICIT",
            "_CUDA_ACTIVE_FLASH_BACKEND",
            "_CUEQ_SELFTEST_OK",
            "_CUDNN_SELFTEST_OK",
        ):
            self.assertTrue(hasattr(cuda_utils, name), f"Missing runtime global {name} on cuda_utils")
            self.assertFalse(hasattr(cuda_policy, name), f"Mutable runtime global {name} leaked to cuda_policy")


class TestLaneA4PrepSplitAndOverrides(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()

    def tearDown(self):
        _restore_cuda_patch_state(self._snap)

    def test_96gb_n1280_unchunked_and_n1536_split(self):
        _Cfg, _Dummy = _make_dummy_prep_cls()
        with (
            patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=78.3),
            patch.dict(os.environ, {}, clear=False),
        ):
            os.environ.pop("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN", None)
            os.environ.pop("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            os.environ.pop("FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE", None)
            got = cuda_utils.enable_cuda_unchunked_prep(require_cuda=False)
            self.assertEqual(got, 1280)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 1280)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 2048)

            # N=1280 design: BOTH grad_fn and fn unchunked (fixes 17.968 -> 15.327 s, 59.61 -> 46.21 GiB inversion!)
            d1280 = _Dummy([1080, 200])
            d1280._prep_model()
            self.assertIsNone(d1280._cfg.model.global_config.subbatch_size)
            self.assertIs(d1280._cfg.model.global_config.fbc_val_only, False)
            self.assertEqual(d1280._model["grad_fn"][:3], ("grad_fn", None, False))
            self.assertEqual(d1280._model["fn"][:3], ("fn", None, False))
            self.assertEqual(d1280._model["prev_fn"][:3], ("prev_fn", None, False))
            self.assertEqual(d1280.build_calls, [(None, False)])

            # N=1536 design: grad_fn chunked (128), forward fn/prev_fn unchunked (None)
            d1536 = _Dummy([1336, 200])
            d1536._prep_model()
            self.assertEqual(d1536._cfg.model.global_config.subbatch_size, 128)
            self.assertEqual(d1536._model["grad_fn"][:3], ("grad_fn", 128, False))
            self.assertEqual(d1536._model["fn"][:3], ("fn", None, False))
            self.assertEqual(d1536._model["prev_fn"][:3], ("prev_fn", None, False))
            self.assertIsNone(d1536._model["_fbc_fwd_runner"].config.model.global_config.subbatch_size)
            self.assertEqual(d1536.build_calls, [(128, False), (None, False)])

            # N=2048 validation_only=True: single unchunked build with fbc_val_only=True
            v2048 = _Dummy([1848, 200])
            v2048._prep_model(validation_only=True)
            self.assertIsNone(v2048._cfg.model.global_config.subbatch_size)
            self.assertIs(v2048._cfg.model.global_config.fbc_val_only, True)
            self.assertEqual(v2048._model["fn"][:3], ("fn", None, True))
            self.assertEqual(v2048.build_calls, [(None, True)])

            # N=2049 validation_only=True: single chunked build with fbc_val_only=True
            v2049 = _Dummy([1849, 200])
            v2049._prep_model(validation_only=True)
            self.assertEqual(v2049._cfg.model.global_config.subbatch_size, 32)
            self.assertIs(v2049._cfg.model.global_config.fbc_val_only, True)
            self.assertEqual(v2049._model["fn"][:3], ("fn", 32, True))
            self.assertEqual(v2049.build_calls, [(32, True)])

    def test_24gb_rtx4090_n512_n513_n768_n1024_n1025_split_and_config_isolation(self):
        _Cfg, _Dummy = _make_dummy_prep_cls()
        with (
            patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=18.0),
            patch.dict(os.environ, {}, clear=False),
        ):
            os.environ.pop("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN", None)
            os.environ.pop("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            os.environ.pop("FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE", None)
            got = cuda_utils.enable_cuda_unchunked_prep(require_cuda=False)
            self.assertEqual(got, 640)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 640)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 1024)

            shared_cfg = _Cfg(bf16=True)

            # N=640: both unchunked (single build)
            d640 = _Dummy([440, 200], shared_cfg)
            d640._prep_model()
            self.assertIsNone(d640._cfg.model.global_config.subbatch_size)
            self.assertEqual(d640._model["grad_fn"][:3], ("grad_fn", None, False))
            self.assertEqual(d640._model["fn"][:3], ("fn", None, False))
            self.assertEqual(d640.build_calls, [(None, False)])

            # N=641: split grad chunked (64) + forward fn/prev_fn unchunked (None)
            d641 = _Dummy([441, 200], shared_cfg)
            d641._prep_model()
            self.assertEqual(d641._cfg.model.global_config.subbatch_size, 64)
            self.assertEqual(d641._model["grad_fn"][:3], ("grad_fn", 64, False))
            self.assertEqual(d641._model["fn"][:3], ("fn", None, False))
            self.assertEqual(d641._model["prev_fn"][:3], ("prev_fn", None, False))
            self.assertIs(d641._model["_fbc_prev_fn_compiled"], False)
            self.assertNotIn("_fbc_fori_predict_cache", d641._model)
            self.assertEqual(d641.build_calls, [(64, False), (None, False)])
            self.assertEqual(d641._fbc_cuda_subbatch_size, 64)
            self.assertIsNone(d641._fbc_cuda_fwd_subbatch_size)
            # Runner configs are completely isolated and shared_cfg is never mutated!
            self.assertEqual(d641._model["runner"].config.model.global_config.subbatch_size, 64)
            self.assertIsNone(d641._model["_fbc_fwd_runner"].config.model.global_config.subbatch_size)
            self.assertEqual(shared_cfg.model.global_config.subbatch_size, 4)

            # Re-preparing N=641 with unchanged policy MUST NOT spuriously rebuild
            d641._prep_model()
            self.assertEqual(d641.build_calls, [(64, False), (None, False)])

            # N=768: grad chunked Flash (32 at 18.0 GiB), forward fn/prev_fn unchunked (None)
            d768 = _Dummy([568, 200], shared_cfg)
            d768._prep_model()
            self.assertEqual(d768._cfg.model.global_config.subbatch_size, 32)
            self.assertEqual(d768._model["grad_fn"][:3], ("grad_fn", 32, False))
            self.assertEqual(d768._model["fn"][:3], ("fn", None, False))
            self.assertEqual(d768._model["prev_fn"][:3], ("prev_fn", None, False))
            self.assertEqual(d768.build_calls, [(32, False), (None, False)])

            # N=768 validation_only=True: single unchunked build with fbc_val_only=True
            v768 = _Dummy([568, 200], shared_cfg)
            v768._prep_model(validation_only=True)
            self.assertIsNone(v768._cfg.model.global_config.subbatch_size)
            self.assertIs(v768._cfg.model.global_config.fbc_val_only, True)
            self.assertEqual(v768._model["fn"][:3], ("fn", None, True))
            self.assertEqual(v768.build_calls, [(None, True)])

            # N=1024 design: still inside val_cap=1024 -> grad chunked (32), fwd unchunked (None)
            d1024 = _Dummy([824, 200], shared_cfg)
            d1024._prep_model()
            self.assertEqual(d1024._model["grad_fn"][:3], ("grad_fn", 32, False))
            self.assertEqual(d1024._model["fn"][:3], ("fn", None, False))

            # N=1025 design: above val_cap=1024 -> BOTH grad and fwd chunked (32), single build
            d1025 = _Dummy([825, 200], shared_cfg)
            d1025._prep_model()
            self.assertEqual(d1025._model["grad_fn"][:3], ("grad_fn", 32, False))
            self.assertEqual(d1025._model["fn"][:3], ("fn", 32, False))
            self.assertEqual(d1025._model["prev_fn"][:3], ("prev_fn", 32, False))
            self.assertEqual(d1025.build_calls, [(32, False)])

    def test_16gb_a4000_split_band_and_flash_chunks_off_still_installs_for_val(self):
        _Cfg, _Dummy = _make_dummy_prep_cls()
        with (
            patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=12.0),
            patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "0"}, clear=False),
        ):
            os.environ.pop("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN", None)
            os.environ.pop("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            # Even with FLASH_CHUNKS=0, val_cap=640 > grad_cap=448 installs _cuda_prep_model on 16 GB!
            got = cuda_utils.enable_cuda_unchunked_prep(require_cuda=False)
            self.assertEqual(got, 448)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 448)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 640)

            # N=500 design with FLASH_CHUNKS=0: stays conservatively at stock subbatch_size=4
            # for BOTH grad_fn and fn (no surprise split-band Flash dispatch when FLASH_CHUNKS=0!)
            d500 = _Dummy([350, 150])
            d500._prep_model()
            self.assertEqual(d500._model["grad_fn"][:3], ("grad_fn", 4, False))
            self.assertEqual(d500._model["fn"][:3], ("fn", 4, False))
            self.assertEqual(d500._model["prev_fn"][:3], ("prev_fn", 4, False))
            self.assertEqual(d500.build_calls, [(4, False)])

            # N=640 validation_only=True: still unchunked (<= val_cap=640), N=641 reverts to stock 4
            v640 = _Dummy([490, 150])
            v640._prep_model(validation_only=True)
            self.assertIsNone(v640._cfg.model.global_config.subbatch_size)
            self.assertIs(v640._cfg.model.global_config.fbc_val_only, True)
            v641 = _Dummy([491, 150])
            v641._prep_model(validation_only=True)
            self.assertEqual(v641._cfg.model.global_config.subbatch_size, 4)
            self.assertIs(v641._cfg.model.global_config.fbc_val_only, True)

    def test_explicit_max_len_override_preserves_single_cap_and_optional_val_max_len(self):
        _Cfg, _Dummy = _make_dummy_prep_cls()
        with patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=18.0):
            os.environ.pop("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            got = cuda_utils.enable_cuda_unchunked_prep(max_len=512, require_cuda=False)
            self.assertEqual(got, 512)
            # Without active cuEq backend, lookup agrees with prep's stock 384 cap.
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 384)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 384)
            self.assertIsNone(cuda_utils._CUDA_VAL_UNCHUNKED_MAX_LEN)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 512)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 512)

            # Explicit single-cap max_len=512 chunks both grad_fn and fn at N=513 (single build)
            d513 = _Dummy([313, 200])
            d513._prep_model()
            self.assertEqual(d513._model["grad_fn"][:3], ("grad_fn", 64, False))
            self.assertEqual(d513._model["fn"][:3], ("fn", 64, False))
            self.assertEqual(d513.build_calls, [(64, False)])

        # Explicit max_len + explicit val_max_len enables split cleanly
        _restore_cuda_patch_state(self._snap)
        with patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=18.0):
            os.environ.pop("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            got = cuda_utils.enable_cuda_unchunked_prep(max_len=512, val_max_len=896, require_cuda=False)
            self.assertEqual(got, 512)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 512)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 896)

            d768 = _Dummy([568, 200])
            d768._prep_model()
            self.assertEqual(d768._model["grad_fn"][:3], ("grad_fn", 32, False))
            self.assertEqual(d768._model["fn"][:3], ("fn", None, False))

    def test_env_var_overrides_invalid_warnings_and_dynamic_rebuilds(self):
        _Cfg, _Dummy = _make_dummy_prep_cls()
        # 1. BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN overrides val cap independently of grad cap
        with (
            patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=18.0),
            patch.dict(
                os.environ,
                {
                    "FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN": "512",
                    "BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "768",
                },
                clear=False,
            ),
        ):
            self.assertEqual(cuda_utils.enable_cuda_unchunked_prep(require_cuda=False), 512)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 512)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 768)

            obj = _Dummy([568, 200])  # N=768
            obj._prep_model()
            self.assertEqual(obj._model["grad_fn"][:3], ("grad_fn", 32, False))
            self.assertEqual(obj._model["fn"][:3], ("fn", None, False))
            self.assertEqual(len(obj.build_calls), 2)

            # Lowering BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN to 512 dynamically triggers clean rebuild
            with patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "512"}, clear=False):
                self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 512)
                obj._prep_model()
                self.assertEqual(obj._model["grad_fn"][:3], ("grad_fn", 32, False))
                self.assertEqual(obj._model["fn"][:3], ("fn", 32, False))
                self.assertEqual(len(obj.build_calls), 3)

        # 2. Backward-compatible single-knob FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN=512 (with no val override)
        #    caps BOTH gradient and forward at 512 instead of silently raising forward to 1024!
        _restore_cuda_patch_state(self._snap)
        with (
            patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=18.0),
            patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN": "512"}, clear=False),
        ):
            os.environ.pop("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            os.environ.pop("FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            self.assertEqual(cuda_utils.enable_cuda_unchunked_prep(require_cuda=False), 512)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 512)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 512)
            self.assertEqual(
                cuda_policy.cuda_subbatch_threshold(
                    effective_vram_gib=78.0,
                    validation_only=True,
                    environ={"FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN": "512"},
                ),
                512,
            )

        # 3. Single-knob FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN=1536 caps both grad and val at 1536
        _restore_cuda_patch_state(self._snap)
        with (
            patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=18.0),
            patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN": "1536"}, clear=False),
        ):
            os.environ.pop("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            os.environ.pop("FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            self.assertEqual(cuda_utils.enable_cuda_unchunked_prep(require_cuda=False), 1536)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 1536)

        # 3b. FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN works as fallback alias behind BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN
        self.assertEqual(
            cuda_policy.cuda_subbatch_threshold(
                effective_vram_gib=18.0,
                validation_only=True,
                environ={"FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "896"},
            ),
            896,
        )
        self.assertEqual(
            cuda_policy.cuda_subbatch_threshold(
                effective_vram_gib=18.0,
                validation_only=True,
                environ={
                    "BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "768",
                    "FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "896",
                },
            ),
            768,
        )

        # 3c. Explicit programmatic val_max_len=768 wins consistently at BOTH install time and lookup time
        #     even when BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN=384 is set in the environment (P2-1)
        _restore_cuda_patch_state(self._snap)
        with (
            patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=18.0),
            patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "384"}, clear=False),
        ):
            self.assertEqual(cuda_utils.enable_cuda_unchunked_prep(val_max_len=768, require_cuda=False), 640)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
            self.assertEqual(cuda_utils._CUDA_VAL_UNCHUNKED_MAX_LEN, 768)
            self.assertTrue(cuda_utils._CUDA_VAL_UNCHUNKED_EXPLICIT)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 640)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 768)

        # 4. Clamp below 384 and warn on invalid env strings
        self.assertEqual(
            cuda_policy.cuda_subbatch_threshold(
                effective_vram_gib=78.0,
                validation_only=True,
                environ={"BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "128"},
            ),
            384,
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            got_bad_val = cuda_policy.cuda_subbatch_threshold(
                effective_vram_gib=18.0,
                validation_only=True,
                environ={"BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "not-an-int"},
            )
            got_bad_grad = cuda_policy.cuda_subbatch_threshold(
                effective_vram_gib=18.0,
                validation_only=False,
                environ={"FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN": "oops"},
            )
        self.assertEqual(got_bad_val, 1024)
        self.assertEqual(got_bad_grad, 640)
        self.assertTrue(any("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN" in str(w.message) for w in caught))
        self.assertTrue(any("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN" in str(w.message) for w in caught))

    def test_conservative_384_guards_for_fp32_cudnn_and_kill_switches(self):
        _Cfg, _Dummy = _make_dummy_prep_cls()
        with (
            patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=78.0),
            patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "2048"}, clear=False),
        ):
            cuda_utils.enable_cuda_unchunked_prep(require_cuda=False)

            # Kill switches clamp threshold to 384 even with BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN=2048
            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "0"}, clear=False):
                self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 384)
                self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 384)
            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_UNCHUNKED_PREP": "0"}, clear=False):
                self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 384)
                self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 384)

            # Tier-2 cudnn_tri_attn clamps both threshold and _cuda_prep_model to 384 / subbatch_size=4
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cudnn_tri_attn"
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 384)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 384)
            d_cudnn = _Dummy([300, 150])  # N=450
            d_cudnn._prep_model(validation_only=True)
            self.assertEqual(d_cudnn._cfg.model.global_config.subbatch_size, 4)
            self.assertEqual(d_cudnn._model["fn"][:3], ("fn", 4, True))

            # FP32 (bfloat16=False) under cueq_tri_attn stays at stock 384 / subbatch_size=4
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
            d_fp32 = _Dummy([300, 150], bf16=False)  # N=450
            d_fp32._prep_model(validation_only=True)
            self.assertEqual(d_fp32._cfg.model.global_config.subbatch_size, 4)
            self.assertEqual(d_fp32._model["fn"][:3], ("fn", 4, True))
            d_fp32_grad = _Dummy([300, 150], bf16=False)
            d_fp32_grad._prep_model(validation_only=False)
            self.assertEqual(d_fp32_grad._cfg.model.global_config.subbatch_size, 4)
            self.assertEqual(d_fp32_grad._model["fn"][:3], ("fn", 4, False))
            self.assertEqual(d_fp32_grad.build_calls, [(4, False)])

    def test_validation_model_runtime_gets_forward_unchunked_cap_end_to_end(self):
        from colabdesign import mk_afdesign_model

        settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text(encoding="utf-8"))
        pdb = str(ROOT / "example/ubiquitin_1ubq.pdb")

        with (
            patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=18.0),
            patch.dict(os.environ, {}, clear=False),
        ):
            os.environ.pop("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN", None)
            os.environ.pop("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            self.assertEqual(cuda_utils.enable_cuda_unchunked_prep(require_cuda=False), 640)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"

            rt = colabdesign_utils.ValidationModelRuntime()
            with (
                patch.object(colabdesign_utils.jax, "default_backend", return_value="gpu"),
                patch.object(
                    colabdesign_utils,
                    "mk_afdesign_model",
                    side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw),
                ),
            ):
                # Ubiquitin (76 aa) + 600 aa binder = 676 aa > grad_cap (640) yet <= val_cap (1024)!
                c_model = rt.get_complex_model(pdb, "A", pdb, 600, settings, True)
                b_model = rt.get_binder_model(600, settings, True)

            # Both validation models must stay unchunked (None) and carry fbc_val_only=True
            self.assertEqual(sum(c_model._lengths), 676)
            self.assertIsNone(c_model._cfg.model.global_config.subbatch_size)
            self.assertIs(c_model._cfg.model.global_config.fbc_val_only, True)
            self.assertIsNone(b_model._cfg.model.global_config.subbatch_size)
            self.assertIs(b_model._cfg.model.global_config.fbc_val_only, True)
            # Signature reflects the forward cap (1024), NOT the gradient cap (640)
            self.assertEqual(rt.complex_signature[1], 1024)
            self.assertEqual(rt.binder_signature[1], 1024)

    def test_real_colabdesign_model_split_band_isolates_grad_and_fwd_runners(self):
        from colabdesign import mk_afdesign_model

        pdb = str(ROOT / "example/ubiquitin_1ubq.pdb")
        colabdesign_utils._install_colabdesign_runtime_optimizations()
        with (
            patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=18.0),
            patch.dict(os.environ, {}, clear=False),
        ):
            os.environ.pop("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN", None)
            os.environ.pop("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            os.environ.pop("FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE", None)
            self.assertEqual(cuda_utils.enable_cuda_unchunked_prep(require_cuda=False), 640)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"

            m = mk_afdesign_model(protocol="binder", model_names=[], use_multimer=True)
            # N = 76 + 600 = 676 aa: inside 24 GB split band (grad_cap=640 < 676 <= val_cap=1024)
            m.prep_inputs(pdb_filename=pdb, chain="A", binder_len=600)

            self.assertEqual(sum(m._lengths), 676)
            self.assertEqual(m._cfg.model.global_config.subbatch_size, 64)
            self.assertIs(m._cfg.model.global_config.fbc_val_only, False)
            self.assertEqual(m._model["runner"].config.model.global_config.subbatch_size, 64)
            self.assertIn("_fbc_fwd_runner", m._model)
            self.assertIsNone(m._model["_fbc_fwd_runner"].config.model.global_config.subbatch_size)
            self.assertIs(m._model["_fbc_fwd_runner"].config.model.global_config.fbc_val_only, False)
            self.assertIsNot(m._model["runner"], m._model["_fbc_fwd_runner"])
            self.assertIn("grad_fn", m._model)
            self.assertIn("fn", m._model)
            self.assertIn("prev_fn", m._model)
            self.assertIs(m._model["_fbc_prev_fn_compiled"], False)


class TestLaneA4Iteration2CouncilFixes(unittest.TestCase):
    """Regression tests for all 5 Gate 2 Seat 1 council findings."""

    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()

    def tearDown(self):
        _restore_cuda_patch_state(self._snap)

    def test_p1_1_design_fn_respects_lower_val_cap_when_n_fits_grad_cap(self):
        """At N=700 with grad_cap=1024 and val_cap=384, grad_fn is unchunked while fn/prev_fn ARE chunked."""
        _Cfg, _Dummy = _make_dummy_prep_cls()
        with patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=60.0):
            cuda_utils.enable_cuda_unchunked_prep(max_len=1024, val_max_len=384, require_cuda=False)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"

            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "1"}, clear=False):
                os.environ.pop("FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE", None)
                d700 = _Dummy([500, 200])
                d700._prep_model(validation_only=False)
                self.assertIsNone(d700._cfg.model.global_config.subbatch_size)
                self.assertEqual(d700._model["grad_fn"][:3], ("grad_fn", None, False))
                self.assertEqual(d700._model["fn"][:3], ("fn", 128, False))
                self.assertEqual(d700._model["prev_fn"][:3], ("prev_fn", 128, False))
                self.assertEqual(d700._model["_fbc_fwd_runner"].config.model.global_config.subbatch_size, 128)
                self.assertEqual(d700.build_calls, [(None, False), (128, False)])

            # Even with FLASH_CHUNKS=0, N=700 <= grad_cap=1024 still chunks fn to 4 when val_cap=384!
            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "0"}, clear=False):
                d700_stock = _Dummy([500, 200])
                d700_stock._prep_model(validation_only=False)
                self.assertEqual(d700_stock._model["grad_fn"][:3], ("grad_fn", None, False))
                self.assertEqual(d700_stock._model["fn"][:3], ("fn", 4, False))
                self.assertEqual(d700_stock._model["prev_fn"][:3], ("prev_fn", 4, False))

    def test_p1_1_trajectory_design_runtime_invalidates_warm_cache_when_val_cap_lowers(self):
        """Lowering val_cap in-process (1024 -> 640) at N=676 must invalidate TrajectoryDesignRuntime cache."""
        from colabdesign import mk_afdesign_model

        settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text(encoding="utf-8"))
        pdb = str(ROOT / "example/ubiquitin_1ubq.pdb")

        with (
            patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=18.0),
            patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "1"}, clear=False),
        ):
            os.environ.pop("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN", None)
            os.environ.pop("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            os.environ.pop("FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", None)
            os.environ.pop("FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE", None)
            self.assertEqual(cuda_utils.enable_cuda_unchunked_prep(require_cuda=False), 640)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"

            rt = colabdesign_utils.TrajectoryDesignRuntime()
            with (
                patch.object(colabdesign_utils.jax, "default_backend", return_value="gpu"),
                patch.object(
                    colabdesign_utils,
                    "mk_afdesign_model",
                    side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw),
                ),
            ):
                # 1. N = 76 + 600 = 676 with val_cap=1024 -> split: grad chunked (64), fn unchunked (None)
                m1 = rt.prepare(pdb, "A", None, 600, 1, 0.0, settings)
                self.assertTrue(rt.last_prepare_fresh)
                self.assertEqual(m1._cfg.model.global_config.subbatch_size, 64)
                self.assertIn("_fbc_fwd_runner", m1._model)
                self.assertIsNone(m1._model["_fbc_fwd_runner"].config.model.global_config.subbatch_size)

                # Same val_cap=1024 -> fast warm reuse (no rebuild)
                m1_reuse = rt.prepare(pdb, "A", None, 600, 2, 0.0, settings)
                self.assertIs(m1_reuse, m1)
                self.assertFalse(rt.last_prepare_fresh)

                # 2. Lower val_cap 1024 -> 640 in-process -> MUST invalidate cache and chunk fn to 64!
                with patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "640"}, clear=False):
                    m2 = rt.prepare(pdb, "A", None, 600, 3, 0.0, settings)
                    self.assertTrue(rt.last_prepare_fresh)
                    self.assertIsNot(m2, m1)
                    self.assertEqual(m2._cfg.model.global_config.subbatch_size, 64)
                    self.assertNotIn("_fbc_fwd_runner", m2._model)
                    self.assertEqual(m2._fbc_cuda_subbatch_size, 64)
                    self.assertEqual(m2._fbc_cuda_fwd_subbatch_size, 64)

    def test_p1_4_invalid_xla_fraction_and_low_memory_free_never_fail_open(self):
        """Reject NaN/Inf/out-of-range XLA_PYTHON_CLIENT_MEM_FRACTION and bound fallback by live memory.free."""
        # 1. Mocked 96 GiB card + XLA_PYTHON_CLIENT_MEM_FRACTION=nan + 4 co-tenants ->
        #    MUST apply default 0.75 discount AND /4 co-tenant division -> 18.0 GiB (caps 512/1024, NEVER 1280/2048!)
        for bad_frac in ("nan", "NaN", "inf", "-inf", "0", "-0.5", "1.5", "bogus"):
            with self.subTest(bad_frac=bad_frac):
                with (
                    patch.object(cuda_utils, "_is_cuda_backend", return_value=False),
                    patch.object(cuda_utils.subprocess, "check_output", return_value="98304, 98304\n"),
                    patch.dict(
                        os.environ,
                        {
                            "XLA_PYTHON_CLIENT_MEM_FRACTION": bad_frac,
                            "XLA_CLIENT_MEM_FRACTION": "",
                            "XLA_PYTHON_CLIENT_PREALLOCATE": "true",
                            "XLA_PYTHON_CLIENT_ALLOCATOR": "",
                            "BINDCRAFT_GPU_CO_TENANTS": "4",
                        },
                        clear=False,
                    ),
                ):
                    eff = cuda_utils._effective_gpu_vram_gib()
                    self.assertAlmostEqual(eff, 18.0, places=3)
                    # Multi-worker packing (BINDCRAFT_GPU_CO_TENANTS=4) suppresses expanded tiers to legacy 512
                    self.assertEqual(cuda_policy.recommended_unchunked_max_len(eff, validation_only=False), 512)
                    self.assertEqual(cuda_policy.recommended_unchunked_max_len(eff, validation_only=True), 1024)

        # 2. Foreign process occupies 76 GiB of a 96 GiB card (only 20 GiB free = 20480 MiB):
        #    even under valid 0.85 fraction, platform allocator, or PREALLOCATE=false, fallback MUST bound to 20.0 GiB!
        for mode_label, extra_env in (
            ("explicit_085", {"XLA_PYTHON_CLIENT_MEM_FRACTION": "0.85", "XLA_PYTHON_CLIENT_PREALLOCATE": "true", "XLA_PYTHON_CLIENT_ALLOCATOR": ""}),
            ("platform_alloc", {"XLA_PYTHON_CLIENT_MEM_FRACTION": "", "XLA_PYTHON_CLIENT_PREALLOCATE": "true", "XLA_PYTHON_CLIENT_ALLOCATOR": "platform"}),
            ("prealloc_false", {"XLA_PYTHON_CLIENT_MEM_FRACTION": "", "XLA_PYTHON_CLIENT_PREALLOCATE": "false", "XLA_PYTHON_CLIENT_ALLOCATOR": ""}),
        ):
            with self.subTest(mode=mode_label):
                seen_cmds: list[list[str]] = []

                def _fake_smi(cmd, **_kw):
                    seen_cmds.append(cmd)
                    return "98304, 20480\n"

                with (
                    patch.object(cuda_utils, "_is_cuda_backend", return_value=False),
                    patch.object(cuda_utils.subprocess, "check_output", side_effect=_fake_smi),
                    patch.dict(
                        os.environ,
                        {
                            **extra_env,
                            "XLA_CLIENT_MEM_FRACTION": "",
                            "BINDCRAFT_GPU_CO_TENANTS": "",
                            "BINDCRAFT_WORKERS_PER_GPU": "",
                        },
                        clear=False,
                    ),
                ):
                    eff = cuda_utils._effective_gpu_vram_gib()
                    self.assertIn("--query-gpu=memory.total,memory.free", seen_cmds[-1])
                    self.assertAlmostEqual(eff, 20.0, places=3)
                    self.assertEqual(cuda_policy.recommended_unchunked_max_len(eff, validation_only=False), 640)
                    self.assertEqual(cuda_policy.recommended_unchunked_max_len(eff, validation_only=True), 1024)

    def test_p2_1_design_workers_managed_env_preserves_split_and_respects_single_knob_user_override(self):
        dw = bindcraft_stdlib.load_design_workers(repo_root=ROOT)
        self.assertEqual(tuple(dw.CUDA_VAL_UNCHUNKED_TIERS_GIB), tuple(contracts.CUDA_VAL_UNCHUNKED_TIERS_GIB))
        self.assertEqual(dw.recommended_cuda_val_unchunked_max_len(18.0), 1024)
        self.assertEqual(dw.recommended_cuda_val_unchunked_max_len(78.3), 2048)

        # Managed single-worker env with NO user overrides exports BOTH grad and val caps
        env_managed: dict[str, str] = {}
        dw.apply_single_worker_memory_env(
            {"gpu_memory_cap": "auto"},
            backend="tmol",
            planned_worker={"platform": "cuda", "memory_fraction": 0.75, "unchunked_max_len": 512, "val_unchunked_max_len": 1024},
            environ=env_managed,
        )
        self.assertEqual(env_managed["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"], "512")
        self.assertEqual(env_managed["BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"], "1024")

        # User pinning ONLY FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN=384 must NOT get BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN injected
        env_single_knob = {"FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN": "384"}
        dw.apply_single_worker_memory_env(
            {"gpu_memory_cap": "auto"},
            backend="tmol",
            planned_worker={"platform": "cuda", "memory_fraction": 0.75, "unchunked_max_len": 512, "val_unchunked_max_len": 1024},
            environ=env_single_knob,
        )
        self.assertEqual(env_single_knob["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"], "384")
        self.assertNotIn("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", env_single_knob)

    def test_p2_2_cpu_and_flash_attn_disabled_never_leak_cuda_val_cap(self):
        """With no active CUDA cuEq backend (CPU/Metal) or FLASH_ATTN=0, BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN=2048 must return 384."""
        cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = None
        cuda_utils._CUDA_UNCHUNKED_MAX_LEN = 384
        cuda_utils._CUDA_VAL_UNCHUNKED_MAX_LEN = None
        cuda_utils._CUDA_VAL_UNCHUNKED_EXPLICIT = False

        with (
            patch.object(cuda_utils, "_is_cuda_backend", return_value=False),
            patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "2048"}, clear=False),
        ):
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 384)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 384)
            self.assertEqual(colabdesign_utils._cuda_subbatch_threshold(validation_only=True), 384)
            self.assertEqual(colabdesign_utils._cuda_subbatch_threshold(validation_only=False), 384)

        # Even if cueq was previously recorded, FREEBINDCRAFT_CUDA_FLASH_ATTN=0 clamps both thresholds to 384
        cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
        cuda_utils._CUDA_UNCHUNKED_MAX_LEN = 1280
        cuda_utils._CUDA_VAL_UNCHUNKED_MAX_LEN = 2048
        with patch.dict(
            os.environ,
            {"FREEBINDCRAFT_CUDA_FLASH_ATTN": "0", "BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "2048"},
            clear=False,
        ):
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 384)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 384)

    def test_p1_2_split_band_dispatch_and_numerical_equivalence_on_triangle_attention(self):
        """Verify matched-input/param/key forward & gradient equivalence and Flash dispatch on split-band _cuda_prep_model."""
        from colabdesign.af import prep as af_prep
        from colabdesign.af.alphafold.model import config as af_config, modules

        seen_cueq_batches: list[int] = []
        _, _, mock_tri_attn = _make_mock_cueq_primitives("lane_a4_split")

        def _spy_cueq(q, k, v, bias, mask, scale=1.0, precision=None):
            seen_cueq_batches.append(int(q.shape[1]))
            return mock_tri_attn(q, k, v, bias, mask, scale=scale, precision=precision)

        fake_cuex = types.SimpleNamespace(triangle_attention=_spy_cueq)
        n_len, d_head = 65, 32  # odd length exercises remainder shard (65 = 2*32 + 1)
        c_z = 4 * d_head

        cfg_base = copy.deepcopy(af_config.model_config("model_1_multimer"))
        cfg_base.model.global_config.bfloat16 = True
        cfg_base.model.global_config.zero_init = False
        cfg_base.model.global_config.subbatch_size = None
        ta_cfg = copy.deepcopy(cfg_base.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node)
        ta_cfg.num_head = 4
        ta_cfg.key_dim = c_z
        ta_cfg.value_dim = c_z

        x = jax.random.normal(jax.random.PRNGKey(201), (n_len, n_len, c_z), jnp.bfloat16) * 0.2
        mask = jnp.ones((n_len, n_len), jnp.float32).at[n_len - 2 :, :].set(0.0).at[:, n_len - 2 :].set(0.0)

        # Unpatched stock reference (unchunked)
        fn_ref = hk.without_apply_rng(
            hk.transform(
                lambda xx: modules.TriangleAttention(ta_cfg, cfg_base.model.global_config, name="ta")(xx, mask)
            )
        )
        params = fn_ref.init(jax.random.PRNGKey(202), x)
        ref_out = fn_ref.apply(params, x)
        ref_loss, ref_grads = jax.value_and_grad(
            lambda xx, pp: jnp.sum(fn_ref.apply(pp, xx)[: n_len - 2, : n_len - 2].astype(jnp.float32) ** 2),
            argnums=(0, 1),
        )(x, params)

        class _Runner:
            def __init__(self, cfg):
                self.config = cfg

        class _SplitHarness(af_prep._af_prep):
            def __init__(self, cfg, lengths):
                self._cfg = cfg
                self._lengths = list(lengths)
                self.opt = {"a": 1}

            def _get_model(self, cfg):
                gc = cfg.model.global_config
                transformed = hk.without_apply_rng(
                    hk.transform(lambda xx: modules.TriangleAttention(ta_cfg, gc, name="ta")(xx, mask))
                )

                def _loss_fn(xx, pp):
                    out = transformed.apply(pp, xx)
                    loss = jnp.sum(out[: n_len - 2, : n_len - 2].astype(jnp.float32) ** 2)
                    return loss, out

                return {
                    "runner": _Runner(cfg),
                    "fn": jax.jit(_loss_fn),
                    "grad_fn": jax.jit(jax.value_and_grad(_loss_fn, argnums=(0, 1), has_aux=True)),
                }

            def restart(self, **kwargs):
                pass

        with (
            patch.dict(sys.modules, {"cuequivariance_jax": fake_cuex}),
            patch.dict(
                os.environ,
                {
                    "FREEBINDCRAFT_CUDA_FLASH_ATTN": "cueq",
                    "FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "1",
                    "FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE": "32",
                },
                clear=False,
            ),
            patch.object(cuda_utils, "_verify_cueq_tri_attn", return_value=True),
            patch.object(cuda_utils, "_cuda_compute_capability", return_value=(9, 0)),
        ):
            self.assertEqual(cuda_utils.enable_cuda_flash_attention(min_batch=32, min_seq_len=16, require_cuda=False), "cueq_tri_attn")
            self.assertEqual(cuda_utils.enable_cuda_unchunked_prep(max_len=512, val_max_len=1024, require_cuda=False), 512)

            # Prepare split-band model (N_prep=576 -> grad_sb=32, fwd_sb=None)
            harness = _SplitHarness(cfg_base, [376, 200])
            harness._prep_model(validation_only=False)
            self.assertEqual(harness._fbc_cuda_subbatch_size, 32)
            self.assertIsNone(harness._fbc_cuda_fwd_subbatch_size)

            # 1. Forward callable dispatches UNCHUNKED Flash (batch=65) and matches stock output & loss
            seen_cueq_batches.clear()
            fwd_loss, fwd_out = harness._model["fn"](x, params)
            self.assertEqual(set(seen_cueq_batches), {n_len})
            self.assertAlmostEqual(float(fwd_loss), float(ref_loss), delta=max(0.05, 0.02 * abs(float(ref_loss))))
            self.assertGreater(_cos_sim(fwd_out[: n_len - 2, : n_len - 2], ref_out[: n_len - 2, : n_len - 2]), 0.999)
            self.assertLessEqual(_rel_l2(fwd_out[: n_len - 2, : n_len - 2], ref_out[: n_len - 2, : n_len - 2]), 0.05)

            # 2. Gradient callable dispatches CHUNKED Flash (batches={32, 1}) and matches BOTH direction and magnitude
            seen_cueq_batches.clear()
            (grad_loss, grad_out), split_grads = harness._model["grad_fn"](x, params)
            self.assertEqual(set(seen_cueq_batches), {32, 1})
            self.assertAlmostEqual(float(grad_loss), float(fwd_loss), delta=max(0.05, 0.02 * abs(float(fwd_loss))))
            self.assertGreater(_cos_sim(grad_out[: n_len - 2, : n_len - 2], fwd_out[: n_len - 2, : n_len - 2]), 0.999)
            self.assertLessEqual(_rel_l2(grad_out[: n_len - 2, : n_len - 2], fwd_out[: n_len - 2, : n_len - 2]), 0.05)
            self.assertGreater(_cos_sim(split_grads[0][: n_len - 2, : n_len - 2], ref_grads[0][: n_len - 2, : n_len - 2]), 0.999)
            self.assertLessEqual(_rel_l2(split_grads[0][: n_len - 2, : n_len - 2], ref_grads[0][: n_len - 2, : n_len - 2]), 0.05)
            for g_got, g_ref in zip(jax.tree_util.tree_leaves(split_grads[1]), jax.tree_util.tree_leaves(ref_grads[1])):
                self.assertGreater(_cos_sim(g_got, g_ref), 0.999)
                self.assertLessEqual(_rel_l2(g_got, g_ref), 0.05)


class TestLaneA4Iteration3CouncilFixes(unittest.TestCase):
    """Regression tests for all Gate 2 Iteration #2 -> #3 council findings."""

    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()

    def tearDown(self):
        _restore_cuda_patch_state(self._snap)

    def test_iter3_p1_coordinator_bounds_planned_and_launched_caps_by_free_vram_under_explicit_xla_fraction(self):
        """2 mocked 96 GiB GPUs with 20 GiB free each + XLA_PYTHON_CLIENT_MEM_FRACTION=0.85 -> 512/1024 caps."""
        dw = bindcraft_stdlib.load_design_workers(repo_root=ROOT)
        cs = bindcraft_stdlib.load_campaign_state(repo_root=ROOT)
        g0, g1 = "GPU-rtx6000-0", "GPU-rtx6000-1"
        gpu_mem = {g0: (20.0, 96.0), g1: (20.0, 96.0)}
        gpu_meta = {
            g0: {"cc_major": 12, "cc_minor": 0, "sm_count": 188, "compute_mode": 0, "total_gb": 96.0, "has_cueq_pkg": True},
            g1: {"cc_major": 12, "cc_minor": 0, "sm_count": 188, "compute_mode": 0, "total_gb": 96.0, "has_cueq_pkg": True},
        }
        cfg = {
            "auto_multi_gpu": True,
            "gpu_ids": "all",
            "design_workers": None,
            "workers_per_gpu": 1,
            "max_workers_per_gpu": 8,
            "worker_launch_stagger": 0.0,
            "gpu_memory_cap": "auto",
        }
        base_env = {
            "PATH": os.environ.get("PATH", ""),
            "XLA_PYTHON_CLIENT_MEM_FRACTION": "0.85",
        }
        with (
            patch.dict(os.environ, base_env, clear=True),
            patch.object(dw, "visible_design_gpus", return_value=[g0, g1]),
            patch.object(dw, "design_gpu_memory_gb", return_value=gpu_mem),
            patch.object(dw, "design_gpu_capabilities", return_value=gpu_meta),
            patch.object(dw, "available_host_memory_gb", return_value=256.0),
            patch.object(dw, "available_cpu_cores", return_value=32),
        ):
            plan = dw.plan_design_workers(cfg, residue_count=560, backend="tmol")
            self.assertEqual(len(plan), 2)
            for w in plan:
                self.assertEqual(w["unchunked_max_len"], 640)
                self.assertEqual(w["val_unchunked_max_len"], 1024)

            with tempfile.TemporaryDirectory() as td:
                td_p = Path(td)
                paths = cs.generate_directories(td_p)
                cstate = cs.CampaignState(td_p)
                cstate.start_invocation(
                    invocation_id="inv-iter3-p1",
                    target_designs=2,
                    max_trajectories=None,
                    max_attempts=None,
                    rank_by="Average_i_pTM",
                    workers_planned=2,
                    design_paths=paths,
                )
                dumper = td_p / "dump_env.py"
                dumper.write_text(
                    "import json, os, pathlib, sys\n"
                    "wid = os.environ['BINDCRAFT_WORKER_ID']\n"
                    "pathlib.Path(sys.argv[1], f'env_{wid}.json').write_text(json.dumps(dict(os.environ)))\n",
                    encoding="utf-8",
                )
                with contextlib.redirect_stdout(io.StringIO()):
                    rc = dw.launch_design_workers(
                        plan,
                        worker_command=[sys.executable, str(dumper), str(td_p)],
                        log_directory=str(td_p / "workers"),
                        launch_stagger_seconds=0.0,
                        campaign_state=cstate,
                        design_paths=paths,
                        finalize_campaign_fn=lambda check_cancelled=None: (0, None),
                        invocation_id="inv-iter3-p1",
                    )
                self.assertEqual(rc, 0)
                for wid in ("0", "1"):
                    cenv = json.loads((td_p / f"env_{wid}.json").read_text(encoding="utf-8"))
                    self.assertEqual(cenv["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"], "640")
                    self.assertEqual(cenv["BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"], "1024")
                    self.assertEqual(cuda_policy.resolve_unchunked_caps(96.0, environ=cenv), (640, 1024))

    def test_iter3_p2_threshold_accessor_matches_prep_on_cpu_without_cueq_and_early_return_flash_chunks_off(self):
        """Accessor agrees with _cuda_prep_model on CPU require_cuda=False (no cuEq) AND early-return FLASH_CHUNKS=0."""
        from colabdesign.af import prep as af_prep

        # 1. CPU require_cuda=False with auto tiers and NO active cuEq backend -> accessor MUST return 384
        with (
            patch.object(cuda_utils, "_is_cuda_backend", return_value=False),
            patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=78.3),
            patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "2048"}, clear=False),
        ):
            os.environ.pop("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN", None)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = None
            got = cuda_utils.enable_cuda_unchunked_prep(require_cuda=False)
            self.assertEqual(got, 1280)
            self.assertTrue(getattr(af_prep._af_prep, "_fbc_cuda_unchunked_patched", False))
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 384)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 384)

        # 2. cuEq active + FLASH_CHUNKS=0 + programmatic caps 384/384 + BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN=2048
        #    -> enable_cuda_unchunked_prep returns early without patching -> accessor MUST return 384 (NOT 2048!)
        _restore_cuda_patch_state(self._snap)
        cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"
        with patch.dict(
            os.environ,
            {
                "FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "0",
                "BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "2048",
            },
            clear=False,
        ):
            got = cuda_utils.enable_cuda_unchunked_prep(max_len=384, val_max_len=384, require_cuda=False)
            self.assertEqual(got, 384)
            self.assertFalse(getattr(af_prep._af_prep, "_fbc_cuda_unchunked_patched", False))
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 384)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 384)

    def test_iter3_p2_empty_string_override_env_vars_treated_as_unset_in_design_workers(self):
        """Empty/whitespace BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN='' must not suppress planned 512/1024 caps."""
        dw = bindcraft_stdlib.load_design_workers(repo_root=ROOT)
        cs = bindcraft_stdlib.load_campaign_state(repo_root=ROOT)

        # 1. Single-worker env exporter
        env_single = {
            "FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN": "   ",
            "BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "",
            "FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "",
        }
        dw.apply_single_worker_memory_env(
            {"gpu_memory_cap": "auto"},
            backend="tmol",
            planned_worker={
                "platform": "cuda",
                "memory_fraction": 0.75,
                "unchunked_max_len": 512,
                "val_unchunked_max_len": 1024,
            },
            environ=env_single,
        )
        self.assertEqual(env_single["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"], "512")
        self.assertEqual(env_single["BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"], "1024")
        self.assertEqual(cuda_policy.resolve_unchunked_caps(18.0, environ=env_single), (512, 1024))

        # 2. Multi-worker launch exporter with BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN="" in parent env
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            paths = cs.generate_directories(td_p)
            cstate = cs.CampaignState(td_p)
            cstate.start_invocation(
                invocation_id="inv-empty-env",
                target_designs=1,
                max_trajectories=None,
                max_attempts=None,
                rank_by="Average_i_pTM",
                workers_planned=1,
                design_paths=paths,
            )
            dumper = td_p / "dump_empty.py"
            dumper.write_text(
                "import json, os, pathlib, sys\n"
                "pathlib.Path(sys.argv[1], 'env.json').write_text(json.dumps(dict(os.environ)))\n",
                encoding="utf-8",
            )
            parent_env = {
                "PATH": os.environ.get("PATH", ""),
                "BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "",
                "FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN": "",
            }
            worker_plan = [{
                "gpu": "GPU-4090-0",
                "card": 0,
                "rung": 0,
                "platform": "cuda",
                "memory_fraction": 0.75,
                "unchunked_max_len": 512,
                "val_unchunked_max_len": 1024,
            }]
            with (
                patch.dict(os.environ, parent_env, clear=True),
                patch.object(dw, "available_cpu_cores", return_value=16),
                contextlib.redirect_stdout(io.StringIO()),
            ):
                rc = dw.launch_design_workers(
                    worker_plan,
                    worker_command=[sys.executable, str(dumper), str(td_p)],
                    log_directory=str(td_p / "workers"),
                    launch_stagger_seconds=0.0,
                    campaign_state=cstate,
                    design_paths=paths,
                    finalize_campaign_fn=lambda check_cancelled=None: (0, None),
                    invocation_id="inv-empty-env",
                )
            self.assertEqual(rc, 0)
            cenv = json.loads((td_p / "env.json").read_text(encoding="utf-8"))
            self.assertEqual(cenv["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"], "512")
            self.assertEqual(cenv["BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"], "1024")
            self.assertEqual(cuda_policy.resolve_unchunked_caps(18.0, environ=cenv), (512, 1024))

    def test_iter3_p2_bench_af2_scaling_plan_worker_envs_forwards_planned_val_cap(self):
        """scripts/bench_af2_scaling.py:_plan_worker_envs forwards both 512/1024 caps at N=560."""
        bench = bindcraft_stdlib.load_stdlib_module(
            "_test_bench_af2_scaling", "scripts/bench_af2_scaling.py", repo_root=ROOT
        )
        g0 = "GPU-4090-0"
        fake_plan = [{
            "gpu": g0,
            "card": 0,
            "rung": 0,
            "platform": "cuda",
            "memory_fraction": 0.75,
            "unchunked_max_len": 512,
            "val_unchunked_max_len": 1024,
        }]
        clean_env = {
            "PATH": os.environ.get("PATH", ""),
            "BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN": "",
        }
        with (
            patch.dict(os.environ, clean_env, clear=True),
            patch.object(bench, "_select_pinned_gpu", return_value=g0),
            patch.object(bench._dw, "plan_design_workers", return_value=(fake_plan, 1)),
            patch.object(bench._dw, "format_plan_summary", return_value=[]),
            patch.object(bench._dw, "available_cpu_cores", return_value=16),
        ):
            admitted, envs, _meta = bench._plan_worker_envs(
                platform_mode="cuda",
                k=1,
                L_t=400,
                L_b=160,  # N=560
                memory_cap=0.85,
                backend="tmol",
            )
            self.assertTrue(admitted)
            self.assertEqual(len(envs), 1)
            self.assertEqual(envs[0]["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"], "512")
            self.assertEqual(envs[0]["BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"], "1024")
            self.assertEqual(cuda_policy.resolve_unchunked_caps(18.0, environ=envs[0]), (512, 1024))

            # Explicit override_unchunked_cap=384 honors single-knob ceiling (384, 384)
            admitted_ov, envs_ov, _ = bench._plan_worker_envs(
                platform_mode="cuda",
                k=1,
                L_t=400,
                L_b=160,
                memory_cap=0.85,
                backend="tmol",
                override_unchunked_cap=384,
            )
            self.assertTrue(admitted_ov)
            self.assertEqual(cuda_policy.resolve_unchunked_caps(18.0, environ=envs_ov[0]), (384, 384))

        # Single-knob user FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN=384 stays capped at (384, 384)
        with (
            patch.dict(os.environ, {"PATH": os.environ.get("PATH", ""), "FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN": "384"}, clear=True),
            patch.object(bench, "_select_pinned_gpu", return_value=g0),
            patch.object(bench._dw, "plan_design_workers", return_value=(fake_plan, 1)),
            patch.object(bench._dw, "format_plan_summary", return_value=[]),
            patch.object(bench._dw, "available_cpu_cores", return_value=16),
        ):
            admitted_sk, envs_sk, _ = bench._plan_worker_envs(
                platform_mode="cuda",
                k=1,
                L_t=400,
                L_b=160,
                memory_cap=0.85,
                backend="tmol",
            )
            self.assertTrue(admitted_sk)
            self.assertNotIn("BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN", envs_sk[0])
            self.assertEqual(cuda_policy.resolve_unchunked_caps(18.0, environ=envs_sk[0]), (384, 384))

    def test_iter4_p1_single_worker_launcher_forwards_planned_caps_under_explicit_xla_fraction_and_unenforceable_allocator(self):
        """Single-worker CUDA launch forwards planned 512/1024 caps even on explicit_xla_fraction / unenforceable_allocator."""
        dw = bindcraft_stdlib.load_design_workers(repo_root=ROOT)
        card = "GPU-audit-single-0"
        meta = {"cc_major": 12, "cc_minor": 0, "sm_count": 188, "compute_mode": 0, "total_gb": 96.0, "has_cueq_pkg": True}
        cfg = dict(
            auto_multi_gpu=True,
            gpu_ids="all",
            design_workers=None,
            workers_per_gpu=1,
            max_workers_per_gpu=8,
            worker_launch_stagger=0.0,
            gpu_memory_cap="auto",
        )
        # 1. Explicit XLA_PYTHON_CLIENT_MEM_FRACTION=0.85 on 96 GiB card with 20 GiB free
        env_frac = {
            "XLA_PYTHON_CLIENT_MEM_FRACTION": "0.85",
            "XLA_PYTHON_CLIENT_PREALLOCATE": "false",
        }
        with (
            patch.dict(os.environ, env_frac, clear=True),
            patch.object(dw, "visible_design_gpus", return_value=[card]),
            patch.object(dw, "design_gpu_memory_gb", return_value={card: (20.0, 96.0)}),
            patch.object(dw, "design_gpu_capabilities", return_value={card: meta}),
        ):
            plan = dw.plan_design_workers(cfg, residue_count=560, backend="tmol")
            w = plan[0]
            self.assertEqual((w["unchunked_max_len"], w["val_unchunked_max_len"]), (640, 1024))
            res = dw.apply_single_worker_memory_env(cfg, backend="tmol", gpu_id=card, planned_worker=w)
            self.assertEqual(res["reason"], "explicit_xla_fraction")
            self.assertEqual(os.environ["XLA_PYTHON_CLIENT_MEM_FRACTION"], "0.85")
            self.assertEqual(os.environ["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"], "640")
            self.assertEqual(os.environ["BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"], "1024")
            self.assertEqual(cuda_policy.resolve_unchunked_caps(81.6, environ=os.environ), (640, 1024))

        # 2. Unenforceable allocator (XLA_PYTHON_CLIENT_ALLOCATOR=platform) still exports planned caps
        env_plat = {"XLA_PYTHON_CLIENT_ALLOCATOR": "platform"}
        with (
            patch.dict(os.environ, env_plat, clear=True),
            patch.object(dw, "visible_design_gpus", return_value=[card]),
            patch.object(dw, "design_gpu_memory_gb", return_value={card: (20.0, 96.0)}),
            patch.object(dw, "design_gpu_capabilities", return_value={card: meta}),
        ):
            res2 = dw.apply_single_worker_memory_env(cfg, backend="tmol", gpu_id=card, planned_worker=w)
            self.assertEqual(res2["reason"], "unenforceable_allocator")
            self.assertEqual(os.environ["FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"], "640")
            self.assertEqual(os.environ["BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN"], "1024")

    def test_iter4_p2_cpu_programmatic_cap_without_cueq_matches_prep_stock_384(self):
        """With max_len=512, require_cuda=False, and no active cuEq backend, lookup AND prep agree on 384."""
        with patch.object(cuda_utils, "_CUDA_ACTIVE_FLASH_BACKEND", None):
            _, Dummy = _make_dummy_prep_cls()
            cuda_utils.enable_cuda_unchunked_prep(max_len=512, require_cuda=False)
            for validation in (False, True):
                model = Dummy([450])
                model._prep_model(validation_only=validation)
                self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=validation), 384)
                self.assertEqual(model._cfg.model.global_config.subbatch_size, 4)


if __name__ == "__main__":
    unittest.main()
