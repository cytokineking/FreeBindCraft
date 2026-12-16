# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Targeted regression tests for every Wave 1 Gate 1 Council P0 & P1 remediation."""
from __future__ import annotations

import ast
import importlib.util
import os
from pathlib import Path
import random
import sys
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import MagicMock, patch

import haiku as hk
import jax
import jax.numpy as jnp
import ml_collections
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from functions import (
    af2_graph_patches as gp,
    af2_padding,
    colabdesign_utils as cdu,
    contracts,
    cuda_policy,
    cuda_utils,
    design_workers,
    mpnn_patches,
    pallas_ln_cuda,
    runtime_lifecycle,
    tmol_utils,
    val_scan,
)


class TestLane1ERemediation(unittest.TestCase):
    """Council P1 fixes for Lane 1E: tightened tiers, fallback parity, MPS/multi-worker guard, residency cap."""

    def test_tier_table_tightened_17gb_and_30gb_held(self):
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(10.4), 384)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(10.5), 448)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(14.5), 512)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(16.5), 512)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(16.99), 512)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(17.0), 640)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(22.0), 768)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(30.0), 768)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(34.49), 768)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(34.5), 960)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(42.0), 1024)
        self.assertEqual(contracts.recommended_cuda_unchunked_max_len(68.0), 1280)
        # Tight <17 GiB slice at N=640 drops to chunk=32 (no sb=64 VRAM inversion)
        self.assertEqual(contracts.recommended_cuda_flash_chunk_size(640, 16.5), 32)
        # Fallback tier table in design_workers matches contracts.py
        self.assertEqual(tuple(design_workers.CUDA_UNCHUNKED_TIERS_GIB), tuple(contracts.CUDA_UNCHUNKED_TIERS_GIB))

    def test_multi_worker_and_nvidia_mps_suppress_expanded_tiers(self):
        # Single-worker non-MPS allows expanded tiers
        clean = {"BINDCRAFT_CUDA_MPS_ACTIVE": "0"}
        self.assertEqual(cuda_policy.recommended_unchunked_max_len(12.0, environ=clean), 448)
        self.assertEqual(cuda_policy.recommended_unchunked_max_len(18.0, environ=clean), 640)
        self.assertEqual(cuda_policy.recommended_unchunked_max_len(36.0, environ=clean), 960)

        # Multi-worker packing keeps legacy caps 384/512/768
        mw = {"BINDCRAFT_GPU_CO_TENANTS": "2", "BINDCRAFT_CUDA_MPS_ACTIVE": "0"}
        self.assertEqual(cuda_policy.recommended_unchunked_max_len(12.0, environ=mw), 384)
        self.assertEqual(cuda_policy.recommended_unchunked_max_len(18.0, environ=mw), 512)
        self.assertEqual(cuda_policy.recommended_unchunked_max_len(36.0, environ=mw), 768)

        # NVIDIA MPS packing suppresses expanded tiers (simulate Linux)
        with patch.object(contracts.sys, "platform", "linux"):
            mps_env = {"CUDA_MPS_PIPE_DIRECTORY": "/tmp/nvidia-mps"}
            self.assertTrue(contracts.is_nvidia_mps_active(mps_env, probe_nvidia_smi=False))
            self.assertEqual(cuda_policy.recommended_unchunked_max_len(12.0, environ=mps_env), 384)
            self.assertEqual(cuda_policy.recommended_unchunked_max_len(18.0, environ=mps_env), 512)
            self.assertEqual(cuda_policy.recommended_unchunked_max_len(36.0, environ=mps_env), 768)

    def test_design_runtime_residency_capped_to_1_in_expanded_tier(self):
        self.assertTrue(contracts.is_expanded_cuda_unchunked_tier(400, 12.0))
        self.assertFalse(contracts.is_expanded_cuda_unchunked_tier(384, 12.0))
        self.assertTrue(contracts.is_expanded_cuda_unchunked_tier(640, 17.31))
        self.assertFalse(contracts.is_expanded_cuda_unchunked_tier(512, 17.31))
        self.assertTrue(contracts.is_expanded_cuda_unchunked_tier(960, 34.89))
        self.assertFalse(contracts.is_expanded_cuda_unchunked_tier(768, 34.89))
        self.assertFalse(contracts.is_expanded_cuda_unchunked_tier(1024, 42.0))

        rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=2)
        with patch.object(cuda_utils, "_effective_gpu_vram_gib", return_value=17.31), \
             patch.object(af2_padding, "count_target_residues", return_value=500):
            # 500 + 140 = 640 (> legacy 512 on 17.31 GiB) -> capped to 1 slot
            self.assertEqual(rt._effective_design_max_slots("t.pdb", "A", 140, backend="gpu"), 1)
            # 500 + 12 = 512 (<= legacy 512) -> keeps 2 slots
            self.assertEqual(rt._effective_design_max_slots("t.pdb", "A", 12, backend="gpu"), 2)


class TestLane1ARemediation(unittest.TestCase):
    """Council P1 fixes for Lane 1A: deterministic=True removal, fail-closed rate/opt/callbacks, precompile parity, cache keys."""

    def setUp(self):
        self._gp_snap = gp.snapshot_af2_graph_patch_state()

    def tearDown(self):
        gp.restore_af2_graph_patch_state(self._gp_snap)

    def test_deterministic_true_does_not_skip_and_missing_rate_fails_closed(self):
        self.assertTrue(gp.enable_dead_dropout_skip())
        # deterministic=True with active use_dropout MUST NOT skip
        self.assertFalse(gp.should_skip_dropout(0.15, SimpleNamespace(deterministic=True), True))
        self.assertFalse(gp.should_skip_dropout(0.15, {"deterministic": True}, jnp.asarray(True)))
        # Missing rate (None) fails closed even inside static_dropout_off_context
        with gp.static_dropout_off_context(True):
            self.assertFalse(gp.should_skip_dropout(None, SimpleNamespace(deterministic=False), False))

    def test_fold_context_does_not_suppress_unrelated_nested_dropout(self):
        from colabdesign.af.alphafold.model import modules, prng

        self.assertTrue(gp.enable_dead_dropout_skip())
        x = jnp.ones((8, 16), dtype=jnp.float32)
        sk = prng.SafeKey(jax.random.PRNGKey(0))
        tok = gp._CTX_FOLD_SKIP_DROPOUT.set(True)
        try:
            # Unrelated caller (not folding.safe_dropout_fn) must NOT be suppressed when rate > 0
            out = modules.apply_dropout(tensor=x, safe_key=sk, rate=jnp.asarray(0.5))
            self.assertFalse(bool(jnp.allclose(out, x)))
        finally:
            gp._CTX_FOLD_SKIP_DROPOUT.reset(tok)

    def test_val_scan_static_no_dropout_fails_closed_on_missing_opt_and_pre_callbacks(self):
        self.assertTrue(gp.enable_dead_dropout_skip())
        val_model = SimpleNamespace(
            _fbc_cuda_validation_only=True,
            _cfg=SimpleNamespace(model=SimpleNamespace(global_config=SimpleNamespace(fbc_val_only=True))),
            _callbacks={"model": {"pre": [], "post": [], "loss": []}},
        )
        # Missing opt in inputs -> fail closed (False)
        self.assertFalse(val_scan.resolve_validation_static_no_dropout(val_model, {}))
        self.assertFalse(val_scan.resolve_validation_static_no_dropout(val_model, {"opt": {}}))
        # Explicit opt.dropout=False -> True
        self.assertTrue(val_scan.resolve_validation_static_no_dropout(val_model, {"opt": {"dropout": False}}))
        # Registered pre-callback -> fail closed (False)
        val_model._callbacks["model"]["pre"] = [lambda **_kw: None]
        self.assertFalse(val_scan.resolve_validation_static_no_dropout(val_model, {"opt": {"dropout": False}}))

    def test_precompile_single_pass_matches_live_static_dropout_pytree_and_context(self):
        self.assertTrue(gp.enable_dead_dropout_skip())
        seen_calls = []

        class _FakeLowered:
            def compile(self):
                return self

        class _FakeFn:
            def lower(self, params, mp, inputs, key):
                seen_calls.append(
                    (
                        "_fbc_static_dropout_off" in inputs,
                        gp._CTX_STATIC_DROPOUT_OFF.get(),
                        cuda_utils._CTX_CUDA_PALLAS_LN_VAL_ACTIVE.get(),
                    )
                )
                return _FakeLowered()

        fake_model = SimpleNamespace(
            _model={"fn": _FakeFn()},
            _model_params=[{"w": jnp.zeros((1,))}],
            _params={"seq": np.zeros((1, 4, 20), dtype=np.float32)},
            _inputs={
                "residue_index": np.arange(4, dtype=np.int32),
                "extra_msa_mask": np.zeros((1, 4), dtype=np.float32),
            },
            _args={"use_initial_atom_pos": False, "recycle_mode": "last", "use_dgram": False},
            opt={"num_recycles": 0, "dropout": False},
            _fbc_cuda_validation_only=True,
            _cfg=SimpleNamespace(model=SimpleNamespace(global_config=SimpleNamespace(fbc_val_only=True))),
            _callbacks={"model": {"pre": [], "post": [], "loss": []}},
        )
        ok = runtime_lifecycle.precompile_af_model_fn(
            fake_model, role="fn", shape_key=("val", 4), record_marker=False
        )
        self.assertTrue(ok)
        self.assertEqual(seen_calls, [(True, True, True)])

    def test_disk_marker_and_val_policy_include_a1_a2_and_ln_flags(self):
        with tempfile.TemporaryDirectory() as tmpdir, \
             patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_is_cuda_device_eligible_for_pallas_ln", return_value=True):
            fake_cdu = SimpleNamespace(
                jax=SimpleNamespace(
                    default_backend=lambda: "gpu",
                    __version__="0.11.2",
                    devices=lambda: [SimpleNamespace(device_kind="NVIDIA H100", compute_capability="9.0")],
                    config=SimpleNamespace(jax_threefry_gpu_kernel_lowering=True),
                )
            )
            m_base = runtime_lifecycle.disk_cache_shape_marker_path(
                ("design", "grad_fn", 146), cache_dir=tmpdir, env={}, cdu_mod=fake_cdu
            )
            m_no_a1 = runtime_lifecycle.disk_cache_shape_marker_path(
                ("design", "grad_fn", 146),
                cache_dir=tmpdir,
                env={"FREEBINDCRAFT_SKIP_DEAD_DROPOUT": "0"},
                cdu_mod=fake_cdu,
            )
            m_no_a2 = runtime_lifecycle.disk_cache_shape_marker_path(
                ("design", "grad_fn", 146),
                cache_dir=tmpdir,
                env={"FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS": "0"},
                cdu_mod=fake_cdu,
            )
            self.assertNotEqual(m_base, m_no_a1)
            self.assertNotEqual(m_base, m_no_a2)
            sig_val = val_scan.resolve_validation_policy_signature(
                backend="gpu", environ={"FREEBINDCRAFT_CUDA_LN_SCOPE": "val"}
            )
            sig_off = val_scan.resolve_validation_policy_signature(
                backend="gpu", environ={"FREEBINDCRAFT_CUDA_LN_SCOPE": "off"}
            )
            self.assertNotEqual(sig_val, sig_off)


class TestLane1BRemediation(unittest.TestCase):
    """Council P0/P1 fixes for Lane 1B: validation-only default scope, sm_80+ guard, strict contracts."""

    def test_default_scope_is_val_only_and_design_stays_stock(self):
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_is_cuda_device_eligible_for_pallas_ln", return_value=True), \
             patch.dict(os.environ, {}, clear=False):
            os.environ.pop("FREEBINDCRAFT_CUDA_LN_SCOPE", None)
            self.assertEqual(cuda_utils.active_cuda_layernorm_scope(), "val")
            self.assertEqual(cuda_utils.active_cuda_layernorm_mode(role="val"), "pallas")
            self.assertEqual(cuda_utils.active_cuda_layernorm_mode(role="design"), "stock")
            self.assertEqual(cuda_utils.active_cuda_layernorm_mode(role="grad_fn"), "stock")

            dummy_ln = SimpleNamespace(
                axis=[-1], _temp_create_scale=False, _temp_create_offset=False, param_axis=(-1,), eps=1e-5
            )
            x = jnp.ones((8, 128), dtype=jnp.bfloat16)
            # Outside val context (design grad / design forward) -> MUST return None (stock XLA!)
            self.assertIsNone(cuda_utils.cuda_layernorm_forward(dummy_ln, x, interpret=True))
            # Inside explicit val context -> dispatches Pallas LN!
            with cuda_utils.cuda_layernorm_val_context(True):
                y = cuda_utils.cuda_layernorm_forward(dummy_ln, x, interpret=True)
                self.assertIsNotNone(y)
                self.assertEqual(y.dtype, jnp.bfloat16)

    def test_pallas_ln_input_contracts_and_bounded_cache(self):
        x_f32 = jnp.ones((4, 128), dtype=jnp.float32)
        with self.assertRaises(TypeError):
            pallas_ln_cuda.pallas_layernorm_bf16(x_f32, interpret=True)
        x_bf16 = jnp.ones((4, 128), dtype=jnp.bfloat16)
        with self.assertRaises(ValueError):
            pallas_ln_cuda.pallas_layernorm_bf16(x_bf16, eps=0.0, interpret=True)
        with self.assertRaises(ValueError):
            pallas_ln_cuda.pallas_layernorm_bf16(x_bf16, eps=float("nan"), interpret=True)
        with self.assertRaises(ValueError):
            pallas_ln_cuda.pallas_layernorm_bf16(x_bf16, scale=jnp.ones((64,), jnp.float32), interpret=True)
        self.assertEqual(pallas_ln_cuda._get_pallas_ln_op.cache_info().maxsize, 64)


class TestLane1CRemediation(unittest.TestCase):
    """Council P1 fixes for Lane 1C: cuda_limit match, fori_loop remasking, NaN-safe where, device scalars, MPNN hold."""

    def test_validation_runtime_default_cuda_limit_matches_clamped_capacity(self):
        rt = cdu.ValidationModelRuntime(max_cached_lengths=1, length_range=(65, 160))
        with patch.object(rt, "_get_target_len", return_value=500), \
             patch.object(cdu.jax, "default_backend", return_value="gpu"), \
             patch.object(cdu, "_cuda_subbatch_threshold", return_value=640), \
             patch.dict(os.environ, {"FREEBINDCRAFT_PAD_VALIDATION": "auto"}, clear=False):
            # Target 500 + binder 100 = 600; range [565..660] straddles cuda_limit=640!
            _, cap_default, active_default = rt.resolve_complex_capacity("t.pdb", "A", 100)
            _, cap_explicit, active_explicit = rt.resolve_complex_capacity("t.pdb", "A", 100, cuda_limit=640)
            self.assertEqual((cap_default, active_default), (cap_explicit, active_explicit))
            self.assertEqual(cap_default, 640)
            rt._complex_cache[("pad", 640)] = (object(), None)
            self.assertTrue(rt.has_warm_complex("t.pdb", "A", 100))

    def test_nan_safe_masking_and_stale_buffer_reset(self):
        seq_mask = jnp.array([1.0, 1.0, 0.0, 0.0], dtype=jnp.float32)
        poison_prev = {
            "prev_pos": jnp.array(np.where(np.arange(4)[:, None, None] < 2, 1.0, np.nan), dtype=jnp.float32),
            "prev_msa_first_row": jnp.array(np.where(np.arange(4)[:, None] < 2, 1.0, np.nan), dtype=jnp.float32),
            "prev_pair": jnp.array(np.where((np.arange(4)[:, None] < 2) & (np.arange(4)[None, :] < 2), 1.0, np.nan)[..., None], dtype=jnp.float32),
        }
        cleaned = af2_padding.mask_padded_prev(poison_prev, seq_mask)
        for key, arr in cleaned.items():
            self.assertTrue(bool(jnp.all(jnp.isfinite(arr))), f"{key} leaked NaN")
            self.assertEqual(float(jnp.max(jnp.abs(arr[2:]))), 0.0)

        inp = {
            "seq_mask": seq_mask,
            "target_feat": jnp.array(np.where(np.arange(4)[:, None] < 2, 1.0, np.nan), dtype=jnp.float32),
            "msa_feat": jnp.array(np.where(np.arange(4)[None, :, None] < 2, 1.0, np.nan), dtype=jnp.float32),
            "aatype": jnp.array([1, 2, 3, 4], dtype=jnp.int32),
        }
        af2_padding.mask_padded_pass_inputs(inp)
        self.assertTrue(bool(jnp.all(jnp.isfinite(inp["target_feat"]))))
        self.assertTrue(bool(jnp.all(jnp.isfinite(inp["msa_feat"]))))
        self.assertEqual(inp["aatype"].tolist(), [1, 2, 0, 0])

    def test_fori_loop_remasks_padded_prev_across_recycles(self):
        def _fake_prev_fn(_p, _mp, inp, _k):
            # Amplify any leaked padded tail so an unmasked carry explodes across recycles
            prev_tail = jnp.max(jnp.abs(inp["prev"]["prev_msa_first_row"][2:]))
            return {
                "prev_pos": jnp.ones((4, 37, 3), dtype=jnp.float32) * (9.0 + prev_tail * 100.0),
                "prev_msa_first_row": jnp.ones((4, 8), dtype=jnp.float32) * (9.0 + prev_tail * 100.0),
                "prev_pair": jnp.ones((4, 4, 8), dtype=jnp.float32) * (9.0 + prev_tail * 100.0),
            }

        def _fake_full_fn(_p, _mp, inp, _k):
            return jnp.float32(0.0), {
                "prev": inp["prev"],
                "tail_max": jnp.max(jnp.abs(inp["prev"]["prev_msa_first_row"][2:])),
                "head_val": inp["prev"]["prev_msa_first_row"][0, 0],
            }

        fake_model = SimpleNamespace(
            _model={"fn": _fake_full_fn, "prev_fn": _fake_prev_fn},
            _args={"use_initial_atom_pos": False},
            _fbc_padded_validation=True,
        )
        fori_fn = cdu.build_validation_fori_fn(fake_model, use_lean_prev=True)
        init_prev = {
            "prev_pos": jnp.zeros((4, 37, 3), dtype=jnp.float32),
            "prev_msa_first_row": jnp.zeros((4, 8), dtype=jnp.float32),
            "prev_pair": jnp.zeros((4, 4, 8), dtype=jnp.float32),
        }
        shared = {"seq_mask": jnp.array([1.0, 1.0, 0.0, 0.0], dtype=jnp.float32)}
        keys = jnp.stack([jax.random.PRNGKey(i) for i in range(3)], axis=0)
        _, aux = fori_fn({}, {}, shared, init_prev, keys)
        self.assertEqual(float(aux["tail_max"]), 0.0)
        # Real rows stay at 9.0 (never amplified by leaked padded tail!)
        self.assertAlmostEqual(float(aux["head_val"]), 9.0, places=5)

    def test_device_scalars_plddt_averages_only_real_residues_under_padding(self):
        aux = {"plddt": jnp.array([0.8, 0.9, 0.0, 0.0], dtype=jnp.float32)}
        seq_mask = jnp.array([1.0, 1.0, 0.0, 0.0], dtype=jnp.float32)
        binder_mask = jnp.array([0.0, 1.0, 0.0, 0.0], dtype=jnp.float32)
        sc_mono = val_scan.compute_device_confidence_scalars(aux, seq_mask=seq_mask)
        self.assertAlmostEqual(float(sc_mono["pLDDT"]), 0.85, places=5)
        sc_complex = val_scan.compute_device_confidence_scalars(aux, seq_mask=seq_mask, binder_mask=binder_mask)
        self.assertAlmostEqual(float(sc_complex["pLDDT"]), 0.90, places=5)
        # Padded PAE (cap > target_len + binder_len) computes exact masked ipSAE matching unpadded slice!
        rng = np.random.default_rng(7)
        pae_real = rng.uniform(1.0, 20.0, size=(2, 2)).astype(np.float32)
        pae_pad = np.zeros((4, 4), dtype=np.float32)
        pae_pad[:2, :2] = pae_real
        ref_ipsae = val_scan.compute_device_ipsae(jnp.asarray(pae_real), 1, 1, pae_cutoff=10.0)
        pad_sc = val_scan.compute_device_confidence_scalars(
            {"plddt": aux["plddt"], "pae": jnp.asarray(pae_pad)},
            target_len=1,
            binder_len=1,
            seq_mask=seq_mask,
            binder_mask=binder_mask,
        )
        for k in ("ipSAE", "ipSAE_binder", "ipSAE_target", "n0dom"):
            self.assertAlmostEqual(float(pad_sc[k]), float(ref_ipsae[k]), places=5)

    def test_mpnn_padding_default_auto_masked_fallback_and_decoding_order_filter(self):
        # Default FREEBINDCRAFT_PAD_MPNN=auto activates for variable-length ranges, stays exact for fixed-length
        cap, act = mpnn_patches.resolve_mpnn_capacity(80, k_neighbors=64, length_range=(70, 150), environ={})
        self.assertTrue(act)
        self.assertGreaterEqual(cap, 80)
        _, fixed_act = mpnn_patches.resolve_mpnn_capacity(80, k_neighbors=64, length_range=(80, 80), environ={})
        self.assertFalse(fixed_act)
        _, off_act = mpnn_patches.resolve_mpnn_capacity(
            80, k_neighbors=64, length_range=(70, 150), environ={"FREEBINDCRAFT_PAD_MPNN": "off"}
        )
        self.assertFalse(off_act)
        # Missing real residue (mask==0) falls back unpadded (returns None)
        base_inp = {
            "X": np.zeros((70, 4, 3), dtype=np.float32),
            "mask": np.concatenate([np.ones(69, dtype=np.float32), np.zeros(1, dtype=np.float32)]),
            "residue_idx": np.arange(70, dtype=np.int32),
            "chain_idx": np.zeros(70, dtype=np.int32),
        }
        self.assertIsNone(mpnn_patches._pad_mpnn_jit_inputs(base_inp, real_len=70, capacity=80, k_neighbors=64))
        # _crop_mpnn_outputs filters out-of-bounds decoding_order >= n
        cropped = mpnn_patches._crop_mpnn_outputs(
            {"decoding_order": np.array([[0, 5, 1, 4, 2, 3]], dtype=np.int32)}, real_len=4
        )
        self.assertEqual(cropped["decoding_order"].tolist(), [[0, 1, 2, 3]])


class TestLane1DRemediation(unittest.TestCase):
    """Council P0/P1 fixes for Lane 1D: public toggle, MPS exclusion, timeout/token fence, small-VRAM empty_cache, bindcraft hygiene."""

    def test_public_tmol_fused_toggle_exported_and_honored(self):
        import functions as fns

        self.assertTrue(hasattr(fns, "tmol_fused_relax_score_enabled"))
        with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_FUSED_RELAX_SCORE": "0"}, clear=False):
            self.assertFalse(tmol_utils.tmol_fused_relax_score_enabled())
        with patch.dict(os.environ, {"FREEBINDCRAFT_TMOL_FUSED_RELAX_SCORE": "1"}, clear=False):
            self.assertTrue(tmol_utils.tmol_fused_relax_score_enabled())

    def test_nvidia_mps_positively_disables_async_and_cross_traj(self):
        with patch.object(tmol_utils, "_is_apple_silicon", return_value=False), \
             patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_TMOL": "1", "FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ": "1"}, clear=False):
            self.assertFalse(
                tmol_utils.async_tmol_enabled(workers_per_gpu=1, cuda_vram_gib=96.0, mps_active=True)
            )
            self.assertFalse(
                tmol_utils.async_tmol_cross_traj_enabled(
                    workers_per_gpu=1, cuda_vram_gib=96.0, cuda_free_vram_gib=40.0, mps_active=True
                )
            )
            # Even with CROSS_TRAJ=1 explicit, <40 GiB or tight free VRAM is blocked on CUDA!
            self.assertFalse(
                tmol_utils.async_tmol_cross_traj_enabled(
                    workers_per_gpu=1, cuda_vram_gib=24.0, cuda_free_vram_gib=12.0, mps_active=False
                )
            )
            self.assertFalse(
                tmol_utils.async_tmol_cross_traj_enabled(
                    workers_per_gpu=1, cuda_vram_gib=96.0, cuda_free_vram_gib=1.0, mps_active=False
                )
            )

    def test_bounded_default_timeout_and_generation_qualified_terminate(self):
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("BINDCRAFT_TMOL_TIMEOUT_SECONDS", None)
            self.assertEqual(tmol_utils._resolve_tmol_timeout(None), tmol_utils.DEFAULT_TMOL_TIMEOUT_SECONDS)
            self.assertGreater(tmol_utils.DEFAULT_TMOL_TIMEOUT_SECONDS, 0.0)

        w = tmol_utils._PersistentTmolWorker(sys.executable)
        fake_proc = MagicMock()
        fake_proc.poll.return_value = None
        tok_active = object()
        tok_queued = object()
        w._proc = fake_proc
        w._active_job_token = tok_active
        # Aborting a queued job MUST NOT kill another job's active RPC
        w.terminate_now(expected_token=tok_queued)
        fake_proc.terminate.assert_not_called()
        # Aborting the owning active job terminates cleanly
        w.terminate_now(expected_token=tok_active)
        fake_proc.terminate.assert_called_once()

    def test_small_vram_tmol_worker_calls_empty_cache_without_gc(self):
        spec = importlib.util.spec_from_file_location("test_tw_rem", ROOT / "functions" / "tmol_worker.py")
        tw = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(tw)
        tw._SERVE_REQUEST_COUNT = 0
        with patch.dict(
            os.environ,
            {
                "FREEBINDCRAFT_TMOL_CACHE_POLICY": "pressure",
                "FREEBINDCRAFT_TMOL_CUDA_CACHE_MAX_RESERVED_MIB": "768",
                "FREEBINDCRAFT_TMOL_GC_INTERVAL": "16",
            },
            clear=False,
        ), patch.object(tw.torch.cuda, "is_available", return_value=True), \
             patch.object(tw, "_query_cuda_device_vram_gib", return_value=24.0), \
             patch.object(tw.torch.cuda, "memory_reserved", return_value=200 * 1024 * 1024), \
             patch.object(tw.torch.cuda, "empty_cache") as mock_empty, \
             patch.object(tw.gc, "collect") as mock_gc:
            info = tw._maybe_release_device_cache(device="cuda")
            self.assertTrue(info["released"])
            self.assertFalse(info["gc_ran"])
            self.assertEqual(info["reason"], "small_vram_empty_cache")
            mock_empty.assert_called_once()
            mock_gc.assert_not_called()

    def test_deferred_reject_abort_callback_runs_on_drain_failure_and_abort(self):
        slot = tmol_utils.AsyncTmolDrainSlot()
        events = []
        slot.defer(
            SimpleNamespace(done=False),
            None,
            lambda: (_ for _ in ()).throw(RuntimeError("fail")),
            abort_fn=lambda: events.append("cand_abort"),
        )
        slot.append_deferred_reject(
            lambda: events.append("rej_write"),
            abort_callback=lambda: events.append("rej_res_release"),
        )
        with self.assertRaises(RuntimeError):
            slot.drain()
        self.assertEqual(events, ["rej_res_release", "cand_abort"])

    def test_bindcraft_source_guards_for_ownership_and_non_sigint_drain(self):
        src = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
        # Public fused toggle explicitly imported (never underscore wildcard lookup)
        self.assertIn("from functions.tmol_utils import tmol_fused_relax_score_enabled", src)
        self.assertNotIn("_tmol_fused_relax_score_enabled", src)
        # Explicit ownership transfer flag for _async_tmol_scope
        self.assertIn("_scope_adopted = False", src)
        self.assertIn("if _async_tmol_scope is not None and not _scope_adopted:", src)
        # Non-SIGINT exception drains deferred trajectory rather than aborting it
        self.assertIn("if isinstance(_loop_exc, Exception) and _tmol_drain_slot.has_trajectory_finalizer:", src)
        # Valid Python AST
        ast.parse(src)

    def test_tmol_relax_batch_handles_reconcat_spec_without_fused_bypass(self):
        import inspect
        # Regression: tmol_relax_batch itself must NOT recurse into fused reconcat bypass
        src_relax = inspect.getsource(tmol_utils.tmol_relax_batch)
        self.assertNotIn("allow_relax_fallback", src_relax)
        self.assertNotIn("tmol_score_interface_batch(", src_relax)
        # Whereas tmol_relax_and_score_batch DOES bypass fused scoring when reconcat_spec is present
        src_fused = inspect.getsource(tmol_utils.tmol_relax_and_score_batch)
        self.assertIn("reconcat_spec", src_fused)


if __name__ == "__main__":
    unittest.main()
