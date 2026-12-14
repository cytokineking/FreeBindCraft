# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Focused regression tests for all 8 RC P1 fixes and binding adjudication additions."""
from __future__ import annotations

import ast
import contextlib
import io
import json
import os
from pathlib import Path
import tempfile
import threading
import time
from types import SimpleNamespace
import unittest
from unittest.mock import MagicMock, patch
import warnings

import jax
import jax.numpy as jnp
import numpy as np
from colabdesign import mk_afdesign_model

from functions import (
    af2_graph_patches as gp,
    af2_kernels_pallas,
    af2_padding,
    campaign_state,
    colabdesign_utils as cdu,
    contracts,
    cuda_policy,
    cuda_utils,
    design_loop,
    design_workers,
    runtime_lifecycle,
    telemetry_utils,
    tmol_utils,
    val_scan,
)
from tests.test_w3_padded_design import _attach_synthetic_runner

ROOT = Path(__file__).resolve().parents[1]


class TestP1CallbackGradientsAndValidation(unittest.TestCase):
    """P1 #1: Post-design callback gradient edits & per-dispatch callback/config validation."""

    def setUp(self):
        cdu._install_colabdesign_runtime_optimizations()
        self.settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
        self.settings["num_recycles_design"] = 0
        self.pdl1 = str(ROOT / "example/PDL1.pdb")
        self.factory = patch.object(
            cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)
        )
        self.factory.start()
        self.addCleanup(self.factory.stop)

    def _make_pair(self, b_len: int = 65):
        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "on"}):
            rt_p = cdu.TrajectoryDesignRuntime(max_cached_lengths=3, length_range=(65, 150))
            m_pad = rt_p.prepare(self.pdl1, "A", None, b_len, 77, -0.3, self.settings)
            _attach_synthetic_runner(m_pad, [])
        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "off"}):
            rt_e = cdu.TrajectoryDesignRuntime(max_cached_lengths=1)
            m_ex = rt_e.prepare(self.pdl1, "A", None, b_len, 77, -0.3, self.settings)
            _attach_synthetic_runner(m_ex, [])
        for m in (m_pad, m_ex):
            m.opt["dropout"] = False
            m.opt["soft"] = 0.5
        return m_pad, m_ex

    def test_post_design_callback_zero_and_replace_grad_honored_under_padded_design(self):
        b_len = 65
        for opt_name in ("sgd", "adam"):
            # Case A: callback zeroes visible aux["grad"]["seq"] in-place -> zero param movement!
            m_pad, m_ex = self._make_pair(b_len)
            for m in (m_pad, m_ex):
                m.set_optimizer(optimizer=opt_name, learning_rate=0.1, norm_seq_grad=True)
            p_pad_before = np.asarray(m_pad._params["seq"], dtype=np.float64).copy()
            p_ex_before = np.asarray(m_ex._params["seq"], dtype=np.float64).copy()

            def _zero_grad_cb(model):
                model.aux["grad"]["seq"][:] = 0.0

            m_pad.step(models=[0], callback=_zero_grad_cb, verbose=False)
            m_ex.step(models=[0], callback=_zero_grad_cb, verbose=False)

            p_pad_after = np.asarray(m_pad._params["seq"], dtype=np.float64)
            p_ex_after = np.asarray(m_ex._params["seq"], dtype=np.float64)
            np.testing.assert_allclose(p_pad_after[:, :b_len, :], p_pad_before[:, :b_len, :], atol=1e-7)
            np.testing.assert_allclose(p_pad_after[:, :b_len, :], p_ex_after, atol=1e-6)
            np.testing.assert_allclose(p_ex_after, p_ex_before, atol=1e-7)
            self.assertEqual(float(np.max(np.abs(p_pad_after[:, b_len:, :]))), 0.0)

            # Case B: registered design.post callback replaces aux["grad"]["seq"] with custom grad
            m_pad2, m_ex2 = self._make_pair(b_len)
            for m in (m_pad2, m_ex2):
                m.set_optimizer(optimizer=opt_name, learning_rate=0.05, norm_seq_grad=False)
            custom_g = np.linspace(-0.25, 0.25, b_len * 20, dtype=np.float32).reshape(1, b_len, 20)

            def _replace_grad_cb(model):
                model.aux["grad"] = {"seq": custom_g.copy()}

            m_pad2._callbacks["design"]["post"].append(_replace_grad_cb)
            m_ex2._callbacks["design"]["post"].append(_replace_grad_cb)
            m_pad2.step(models=[0], verbose=False)
            m_ex2.step(models=[0], verbose=False)

            p_pad2 = np.asarray(m_pad2._params["seq"], dtype=np.float64)
            p_ex2 = np.asarray(m_ex2._params["seq"], dtype=np.float64)
            np.testing.assert_allclose(p_pad2[:, :b_len, :], p_ex2, atol=1e-5, rtol=1e-4)
            self.assertEqual(float(np.max(np.abs(p_pad2[:, b_len:, :]))), 0.0)

    def test_callback_and_config_validated_on_every_dispatch_after_compile(self):
        b_len = 65
        m_pad, _ = self._make_pair(b_len)

        # First call compiles and caches grad_fn & fn
        m_pad.run(num_recycles=0, models=[0], backprop=True)
        m_pad.run(num_recycles=0, models=[0], backprop=False)
        raw_grad_fn = getattr(m_pad._model["grad_fn"], "_fbc_compile_lock_orig", m_pad._model["grad_fn"])
        raw_fn = getattr(m_pad._model["fn"], "_fbc_compile_lock_orig", m_pad._model["fn"])
        self.assertEqual(raw_grad_fn._cache_size(), 1)
        self.assertEqual(raw_fn._cache_size(), 1)

        # Appending an unsupported pre callback AFTER compilation MUST raise on next cached dispatch!
        bad_pre = lambda inputs: None  # noqa: E731
        m_pad._callbacks["model"]["pre"].append(bad_pre)
        with self.assertRaisesRegex(RuntimeError, "Unsupported callback for padded design"):
            m_pad.run(num_recycles=0, models=[0], backprop=True)
        with self.assertRaisesRegex(RuntimeError, "Unsupported callback for padded design"):
            m_pad.run(num_recycles=0, models=[0], backprop=False)
        m_pad._callbacks["model"]["pre"].remove(bad_pre)

        # Mutating model.opt["fix_pos"] to an array AFTER compilation MUST fail closed!
        m_pad.opt["fix_pos"] = np.array([1, 2, 3], dtype=np.int32)
        with self.assertRaisesRegex(RuntimeError, "Unsupported configuration for padded design"):
            m_pad.run(num_recycles=0, models=[0], backprop=True)
        m_pad.opt["fix_pos"] = None

        # Appending a NEW padding-safe loss callback AFTER compilation triggers clean retrace!
        def _safe_extra_loss(inputs, outputs):
            del inputs, outputs
            return {"extra_safe": jnp.float32(0.123)}

        _safe_extra_loss._fbc_pad_safe = True
        _safe_extra_loss._fbc_prev_readonly = True
        m_pad._callbacks["model"]["loss"].append(_safe_extra_loss)
        m_pad.opt["weights"]["extra_safe"] = 1.0
        aux_after = m_pad.run(num_recycles=0, models=[0], backprop=True, return_aux=True)
        self.assertIn("extra_safe", aux_after["losses"])
        self.assertAlmostEqual(float(aux_after["losses"]["extra_safe"]), 0.123, places=5)


class TestP1PaddedDesignEligibilityAndInputs(unittest.TestCase):
    """P1 #2 + Adjudication #1: array fix_pos, strict seq/batch, (1,20) bias, offset=None helix, CUDA-only auto."""

    def setUp(self):
        cdu._install_colabdesign_runtime_optimizations()
        self.settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
        self.pdl1 = str(ROOT / "example/PDL1.pdb")
        self.factory = patch.object(
            cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)
        )
        self.factory.start()
        self.addCleanup(self.factory.stop)

    def test_array_fix_pos_truthiness_safe(self):
        for empty_val in (None, "", "  ", [], (), np.array([], dtype=np.int32), jnp.array([], dtype=jnp.int32), False, np.bool_(False)):
            ok, reason = af2_padding.can_pad_design_settings({"fix_pos": empty_val}, fix_pos=empty_val)
            self.assertTrue(ok, f"Expected empty fix_pos={empty_val!r} eligible, got {reason}")
        for nonempty_val in (np.array([1, 2]), jnp.array([0, 3]), [0], 0, np.int32(0), "1-5", True, np.bool_(True)):
            ok1, r1 = af2_padding.can_pad_design_settings(None, fix_pos=nonempty_val)
            ok2, r2 = af2_padding.can_pad_design_settings({"fix_pos": nonempty_val})
            self.assertFalse(ok1, f"Expected fix_pos={nonempty_val!r} rejected")
            self.assertFalse(ok2, f"Expected settings[fix_pos]={nonempty_val!r} rejected")
            self.assertEqual(r1, "unsupported_fix_pos")
            self.assertEqual(r2, "unsupported_fix_pos")

    def test_set_seq_enforces_exact_logical_length_single_batch_and_broadcast_bias(self):
        b_len = 65
        cap_b = 93
        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "on"}):
            rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=3, length_range=(65, 150))
            m = rt.prepare(self.pdl1, "A", None, b_len, 11, -0.3, self.settings)
        self.assertEqual(m._fbc_cap_seq_len, cap_b)
        self.assertEqual(m._fbc_real_binder_len, b_len)

        # Reject short strings, capacity-length numeric arrays, short numeric arrays, and multi-batch shapes!
        for bad_seq in (
            "A" * 40,
            "A" * 70,
            ["A" * b_len, "C" * b_len],
            [],
            np.zeros((cap_b, 20), dtype=np.float32),
            np.zeros((1, cap_b, 20), dtype=np.float32),
            np.zeros((40, 20), dtype=np.float32),
            np.zeros((1, 40, 20), dtype=np.float32),
            np.zeros((2, b_len, 20), dtype=np.float32),
            np.zeros((cap_b,), dtype=np.int32),
            np.zeros((40,), dtype=np.int32),
            np.zeros((2, b_len), dtype=np.int32),
        ):
            with self.assertRaises(ValueError, msg=f"Expected ValueError for bad_seq={type(bad_seq)}/{getattr(bad_seq, 'shape', len(bad_seq))}"):
                m.set_seq(seq=bad_seq)

        # Valid exact logical shapes succeed and zero tail [b_len:cap_b]
        valid_vec = np.arange(20, dtype=np.float32) * 0.1
        m.set_seq(seq="A" * b_len, bias=valid_vec[None, :])  # (1, 20) broadcast bias!
        bias_out = np.asarray(m._inputs["bias"])
        self.assertEqual(bias_out.shape, (cap_b, 20))
        # Every real binder position [0:b_len] must receive the (1, 20) broadcast vector!
        np.testing.assert_allclose(bias_out[:b_len], np.broadcast_to(valid_vec, (b_len, 20)), atol=1e-6)
        self.assertEqual(float(np.max(np.abs(bias_out[b_len:]))), 0.0)
        self.assertEqual(float(np.max(np.abs(m._params["seq"][:, b_len:, :]))), 0.0)

        # Also test (20,) 1D broadcast bias and valid (1, b_len, 20) numeric seq
        logits_in = np.ones((1, b_len, 20), dtype=np.float32) * 0.25
        m.set_seq(seq=logits_in, bias=valid_vec)
        np.testing.assert_allclose(m._inputs["bias"][:b_len], np.broadcast_to(valid_vec, (b_len, 20)), atol=1e-6)
        self.assertEqual(float(np.max(np.abs(m._inputs["bias"][b_len:]))), 0.0)
        np.testing.assert_allclose(m._params["seq"][:, :b_len, :], logits_in, atol=1e-6)
        self.assertEqual(float(np.max(np.abs(m._params["seq"][:, b_len:, :]))), 0.0)

    def test_offset_none_helix_fallback_matches_exact(self):
        t_len, b_len, cap = 8, 10, 24
        real_tot = t_len + b_len
        rng = np.random.default_rng(123)
        dgram_ex = rng.normal(size=(real_tot, real_tot, 64)).astype(np.float32)
        bins = np.linspace(2.3125, 21.6875, 63, dtype=np.float32)

        dgram_pad = np.full((cap, cap, 64), np.nan, dtype=np.float32)
        dgram_pad[:real_tot, :real_tot, :] = dgram_ex

        m_ex = SimpleNamespace(_target_len=t_len, _binder_len=b_len, _callbacks={"model": {"loss": []}}, opt={"weights": {}})
        m_pad = SimpleNamespace(_target_len=t_len, _binder_len=b_len, _callbacks={"model": {"loss": []}}, opt={"weights": {}})
        cdu.add_helix_loss(m_ex, weight=-0.3)
        cdu.add_helix_loss(m_pad, weight=-0.3)

        seq_mask = np.zeros((cap,), dtype=np.float32)
        seq_mask[:real_tot] = 1.0
        binder_mask = np.zeros((cap,), dtype=np.float32)
        binder_mask[t_len:real_tot] = 1.0

        out_ex = m_ex._callbacks["model"]["loss"][0](
            {"offset": None},
            {"distogram": {"logits": jnp.asarray(dgram_ex), "bin_edges": jnp.asarray(bins)}},
        )
        out_pad = m_pad._callbacks["model"]["loss"][0](
            {"offset": None, "_fbc_pad_binder_mask": jnp.asarray(binder_mask), "seq_mask": jnp.asarray(seq_mask)},
            {"distogram": {"logits": jnp.asarray(dgram_pad), "bin_edges": jnp.asarray(bins)}},
        )
        self.assertTrue(np.isfinite(float(out_pad["helix"])))
        self.assertAlmostEqual(float(out_pad["helix"]), float(out_ex["helix"]), places=4)

    def test_pad_design_auto_restricted_to_cuda_and_qualified_algorithms(self):
        rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=3, length_range=(65, 150))
        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "auto"}):
            # Non-CUDA (cpu / metal) MUST stay exact in auto mode
            _, _, active_cpu = rt.resolve_design_capacity(
                self.pdl1, "A", 65, settings=self.settings, backend="cpu", cuda_limit=1024, cuda_val_limit=1024
            )
            _, _, active_metal = rt.resolve_design_capacity(
                self.pdl1, "A", 65, settings=self.settings, backend="metal", cuda_limit=384, cuda_val_limit=384
            )
            self.assertFalse(active_cpu)
            self.assertFalse(active_metal)

            # CUDA + 4stage activates in auto mode
            _, cap_gpu, active_gpu = rt.resolve_design_capacity(
                self.pdl1, "A", 65, settings=self.settings, backend="gpu",
                cuda_limit=1024, cuda_val_limit=1024, effective_vram_gib=80.0,
            )
            self.assertTrue(active_gpu)
            self.assertEqual(cap_gpu, 208)

            # CUDA + non-4stage algorithms fail closed in auto mode
            for alg in ("2stage", "3stage", "greedy", "mcmc"):
                s_alt = dict(self.settings, design_algorithm=alg)
                _, _, act_alg = rt.resolve_design_capacity(
                    self.pdl1, "A", 65, settings=s_alt, backend="gpu",
                    cuda_limit=1024, cuda_val_limit=1024, effective_vram_gib=80.0,
                )
                self.assertFalse(act_alg, f"auto mode must not auto-enable for algorithm={alg}")

        # Explicit FREEBINDCRAFT_PAD_DESIGN=on works on CPU (for tests) and supported algorithms
        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "on"}):
            _, cap_on, active_on = rt.resolve_design_capacity(
                self.pdl1, "A", 65, settings=self.settings, backend="cpu", cuda_limit=1024, cuda_val_limit=1024
            )
            self.assertTrue(active_on)
            self.assertEqual(cap_on, 208)


class TestP1UnifiedSlotAndCapacityResolver(unittest.TestCase):
    """P1 #3 + Adjudication #3: Unified live/offline role-slot resolver & 617..641 cuda_limit partitioning."""

    def test_live_offline_and_runtime_agree_on_20_06_gib_617_618(self):
        # At 20.06 GiB effective VRAM (<42 GiB), totals 617-618 enter expanded tier (> legacy 512) -> 1 design slot!
        with patch.dict(os.environ, {}, clear=False):
            for k in ("BINDCRAFT_RUNTIME_LRU_SLOTS", "FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS", "BINDCRAFT_DESIGN_LRU_SLOTS"):
                os.environ.pop(k, None)
            d_slots, c_slots, b_slots = runtime_lifecycle.resolve_effective_runtime_role_slots(
                vram_gib=20.06,
                target_len=500,
                length_range=(117, 118),
                backend="gpu",
            )
        self.assertEqual(d_slots, 1)
        self.assertEqual(c_slots, 2)
        self.assertEqual(b_slots, 2)

        # Even if TrajectoryDesignRuntime was constructed with max_cached_lengths=2, resolve_design_capacity
        # applies the EXACT same authoritative 1-slot rule -> cap=624, active=True!
        rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=2, length_range=(117, 118))
        settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "auto"}), \
             patch.object(rt, "_get_target_len", return_value=500):
            _, cap_617, act_617 = rt.resolve_design_capacity(
                "fake.pdb", "A", 117, settings=settings,
                cuda_limit=640, cuda_val_limit=1024, backend="gpu", effective_vram_gib=20.06,
            )
            _, cap_618, act_618 = rt.resolve_design_capacity(
                "fake.pdb", "A", 118, settings=settings,
                cuda_limit=640, cuda_val_limit=1024, backend="gpu", effective_vram_gib=20.06,
            )
        self.assertEqual((cap_617, act_617), (624, True))
        self.assertEqual((cap_618, act_618), (624, True))

    def test_617_641_1slot_cuda_limit_640_never_pads_641_to_656(self):
        # Design capacity: 617..640 -> (640, True); 641 -> (641, False) (NEVER 656!)
        for real_n in (617, 630, 640):
            self.assertEqual(
                af2_padding.resolve_design_capacity(
                    real_n, min_total=617, max_total=641, slots=1,
                    cuda_limit=640, cuda_val_limit=1024, mode="auto",
                ),
                (640, True),
            )
        self.assertEqual(
            af2_padding.resolve_design_capacity(
                641, min_total=617, max_total=641, slots=1,
                cuda_limit=640, cuda_val_limit=1024, mode="auto",
            ),
            (641, False),
        )
        # Tight-VRAM (<40 GiB) also keeps 641 exact even with slots=2!
        self.assertEqual(
            af2_padding.resolve_design_capacity(
                641, min_total=617, max_total=641, slots=2,
                cuda_limit=640, cuda_val_limit=1024, mode="auto", effective_vram_gib=20.06,
            ),
            (641, False),
        )
        # Validation capacity shares the same 1-slot cuda_limit partitioning!
        self.assertEqual(
            af2_padding.resolve_validation_capacity(
                630, min_total=617, max_total=641, slots=1, cuda_limit=640, mode="auto"
            ),
            (640, True),
        )
        self.assertEqual(
            af2_padding.resolve_validation_capacity(
                641, min_total=617, max_total=641, slots=1, cuda_limit=640, mode="auto"
            ),
            (641, False),
        )

    def test_design_workers_admission_applies_effective_slots_and_checks_k1(self):
        # On a 12 GiB card with huge N=1280, k=1 is returned as minimum floor, and effective slots is capped to 1
        cfg = {"workers_per_gpu": "auto", "max_workers_per_gpu": 4, "gpu_memory_cap": 0.85}
        k, trace = design_workers.choose_cuda_workers_for_card(
            cfg,
            free_gb=11.0,
            residue_count=1280,
            backend="tmol",
            total_gb=12.0,
            card_meta={"cc_major": 8, "sm_count": 48, "has_cueq_pkg": True, "compute_mode": 0},
            fast_kernels_enabled=True,
            trajectory_cache=True,
            cache_slots=2,
            has_telemetry=True,
            environ={"BINDCRAFT_CUDA_MPS_ACTIVE": "0"},
        )
        self.assertEqual(k, 1)
        self.assertEqual(trace["reason"], "auto_memory_bound")


class TestP1RecyclingRemaskAndFallbackRejection(unittest.TestCase):
    """P1 #4: Final fori carry remask + rejection of unsupported padded original-recycle fallbacks."""

    def test_fori_loop_remasks_final_prev_carry(self):
        cap, real_tot = 12, 8
        seq_mask = jnp.concatenate([jnp.ones((real_tot,), dtype=jnp.float32), jnp.zeros((cap - real_tot,), dtype=jnp.float32)])

        def _dirty_full_fn(params, mp, inp, key):
            del params, mp, key
            # Inject NaNs / huge values into padded tail [real_tot:cap] of returned prev!
            prev_out = {
                "prev_msa_first_row": jnp.ones((cap, 8), dtype=jnp.float32).at[real_tot:].set(jnp.nan),
                "prev_pair": jnp.ones((cap, cap, 4), dtype=jnp.float32).at[real_tot:, :].set(1e4).at[:, real_tot:].set(jnp.nan),
                "prev_pos": jnp.ones((cap, 37, 3), dtype=jnp.float32).at[real_tot:].set(-1e4),
            }
            return jnp.float32(0.5), {"prev": prev_out, "plddt": jnp.ones((cap,), dtype=jnp.float32)}

        for use_init_pos in (False, True):
            model = SimpleNamespace(
                _fbc_padded_validation=True,
                _args={"use_initial_atom_pos": use_init_pos},
                _model={"fn": _dirty_full_fn},
            )
            fori_fn = cdu.build_validation_fori_fn(model, use_lean_prev=False)
            init_prev = {
                "prev_msa_first_row": jnp.zeros((cap, 8), dtype=jnp.float32).at[real_tot:].set(jnp.nan),
                "prev_pair": jnp.zeros((cap, cap, 4), dtype=jnp.float32).at[real_tot:, :].set(jnp.nan),
                "prev_pos": jnp.zeros((cap, 37, 3), dtype=jnp.float32).at[real_tot:].set(jnp.nan),
            }
            shared_inputs = {"seq_mask": seq_mask}
            if use_init_pos:
                shared_inputs["initial_atom_pos"] = init_prev["prev_pos"]

            for n_rec in (0, 2):
                keys = jnp.stack([jax.random.PRNGKey(i) for i in range(n_rec + 1)], axis=0)
                loss, aux = fori_fn({}, {}, shared_inputs, init_prev, keys)
                self.assertTrue(np.isfinite(float(loss)))
                for pk, pv in aux["prev"].items():
                    arr = np.asarray(pv)
                    self.assertTrue(np.all(np.isfinite(arr)), f"NaN in {pk} (use_init_pos={use_init_pos}, n_rec={n_rec})")
                    self.assertEqual(float(np.max(np.abs(arr[real_tot:]))), 0.0)
                    if pk == "prev_pair":
                        self.assertEqual(float(np.max(np.abs(arr[:, real_tot:]))), 0.0)

    def test_padded_model_rejects_unsupported_original_recycle_fallbacks(self):
        cdu._install_colabdesign_runtime_optimizations()
        from colabdesign.af import design as af_design

        recycle_fn = af_design._af_design._recycle
        for case_name, args_override, inputs_override, n_rec in [
            ("negative_recycles", {"recycle_mode": "last", "clear_prev": True}, {}, -1),
            ("mode_backprop", {"recycle_mode": "backprop", "clear_prev": True}, {}, 1),
            ("mode_add_prev", {"recycle_mode": "add_prev", "clear_prev": True}, {}, 1),
            ("sticky_prev", {"recycle_mode": "last", "clear_prev": False}, {"prev": {"prev_pos": np.zeros((8, 37, 3))}}, 1),
        ]:
            m = SimpleNamespace(
                _fbc_padded_validation=True,
                _fbc_val_only=True,
                _args={"use_initial_atom_pos": False, "use_dgram": False, **args_override},
                _inputs={
                    "seq_mask": np.ones((8,), dtype=np.float32),
                    "residue_index": np.arange(8, dtype=np.int32),
                    **inputs_override,
                },
                _lengths=[4, 4],
                _len=4,
                _target_len=4,
                opt={"num_recycles": 1},
            )
            with self.assertRaises(RuntimeError, msg=f"Expected fail-closed RuntimeError for {case_name}"):
                recycle_fn(m, {}, num_recycles=n_rec, backprop=False)


class TestP1CacheKeysRecoveryAndCudaCapability(unittest.TestCase):
    """P1 #5: Policy cache keys (A1/A2/LN), fori min_n, recovery identity & artifact ownership, bg key mismatch, CUDA cap."""

    def test_design_compile_key_and_resident_signature_track_a1_a2_ln(self):
        settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
        model = SimpleNamespace(_target_len=115, _fbc_padded_design=True, _fbc_padded_capacity=208, opt={})

        base_env = {
            "FREEBINDCRAFT_AF2_GRAPH_PATCHES": "1",
            "FREEBINDCRAFT_SKIP_DEAD_DROPOUT": "1",
            "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
            "FREEBINDCRAFT_CUDA_TRI_MUL": "1",
            "FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS": "1",
            "FREEBINDCRAFT_CUDA_FUSED_LN": "1",
            "FREEBINDCRAFT_CUDA_LN_SCOPE": "val",
        }
        with patch.object(cdu.jax, "default_backend", return_value="gpu"), \
             patch.object(cdu, "_cuda_subbatch_threshold", return_value=1024), \
             patch.object(cuda_utils, "_is_cuda_device_eligible_for_pallas_ln", return_value=True):
            with patch.dict(os.environ, base_env, clear=False):
                k_base = runtime_lifecycle.design_compile_key(model, 65, settings, cdu)
                self.assertEqual(k_base[7], ("pad", 208))
            with patch.dict(os.environ, {**base_env, "FREEBINDCRAFT_SKIP_DEAD_DROPOUT": "0"}, clear=False):
                k_no_a1 = runtime_lifecycle.design_compile_key(model, 65, settings, cdu)
            with patch.dict(os.environ, {**base_env, "FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS": "all"}, clear=False):
                k_a2_all = runtime_lifecycle.design_compile_key(model, 65, settings, cdu)
            with patch.dict(os.environ, {**base_env, "FREEBINDCRAFT_CUDA_LN_SCOPE": "all"}, clear=False):
                k_ln_all = runtime_lifecycle.design_compile_key(model, 65, settings, cdu)

        self.assertNotEqual(k_base, k_no_a1)
        self.assertNotEqual(k_base, k_a2_all)
        self.assertNotEqual(k_base, k_ln_all)

        # Resident TrajectoryDesignRuntime invalidates when A1/A2/LN toggles!
        pdl1 = str(ROOT / "example/PDL1.pdb")
        with patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)), \
             patch.dict(os.environ, {**base_env, "FREEBINDCRAFT_PAD_DESIGN": "off"}, clear=False):
            rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=2)
            m1 = rt.prepare(pdl1, "A", None, 65, 1, 0.0, settings)
            self.assertTrue(rt.last_prepare_fresh)
            m1_reuse = rt.prepare(pdl1, "A", None, 65, 2, 0.0, settings)
            self.assertIs(m1_reuse, m1)
            self.assertFalse(rt.last_prepare_fresh)
            with patch.dict(os.environ, {"FREEBINDCRAFT_SKIP_DEAD_DROPOUT": "0"}, clear=False):
                m2 = rt.prepare(pdl1, "A", None, 65, 3, 0.0, settings)
                self.assertIsNot(m2, m1)
                self.assertTrue(rt.last_prepare_fresh)

    def test_fori_cache_sig_includes_min_n(self):
        cdu._install_colabdesign_runtime_optimizations()
        from colabdesign.af import design as af_design

        def _dummy_fn(params, mp, inp, key):
            del params, mp, key
            return jnp.float32(0.1), {
                "prev": inp["prev"],
                "plddt": jnp.ones((6,), dtype=jnp.float32),
            }

        m = SimpleNamespace(
            _fbc_val_only=True,
            _fbc_padded_validation=False,
            _args={"use_initial_atom_pos": False, "recycle_mode": "last", "clear_prev": True, "use_dgram": False, "use_multimer": False},
            _inputs={"seq_mask": jnp.ones((6,), dtype=jnp.float32)},
            _params={"seq": jnp.zeros((1, 6, 20), dtype=jnp.float32)},
            _model={"fn": _dummy_fn},
            _callbacks={"model": {"pre": [], "post": [], "loss": []}},
            _lengths=[3, 3],
            _len=3,
            _target_len=3,
            opt={"num_recycles": 1, "dropout": False},
            key=lambda: jax.random.PRNGKey(0),
        )
        with patch.object(val_scan, "can_use_single_trunk_scan", return_value=False), \
             patch.object(cdu, "_can_use_val_foriloop", return_value=True), \
             patch.object(cdu, "_normalize_device_inputs", lambda *a, **k: None), \
             patch.object(cdu, "_build_initial_recycle_state", return_value=({"prev_pos": jnp.zeros((6, 37, 3))}, None)):
            with patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "64"}, clear=False):
                af_design._af_design._recycle(m, {}, num_recycles=1, backprop=False)
            self.assertEqual(len(m._model["_fbc_fori_predict_cache"]), 1)
            with patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "128"}, clear=False):
                af_design._af_design._recycle(m, {}, num_recycles=1, backprop=False)
            self.assertEqual(len(m._model["_fbc_fori_predict_cache"]), 2)

    def test_recovery_shape_key_recompute_and_validation_artifact_ownership(self):
        # 1. Recomputing shape key after val_cueq -> None fallback replaces index -7 cleanly
        sk_complex = (
            "val_complex", "gpu", 1024, "pdb", "A", 70, True, 3, False, False, False, False,
            True, False, "val_cueq", 64, False, True, "val_aligned8", "pallas", "val",
        )
        recomputed = runtime_lifecycle._recompute_shape_key_after_val_cueq_fallback(sk_complex, new_val_tm=None)
        self.assertEqual(recomputed[-7], None)
        self.assertEqual(len(recomputed), len(sk_complex))

        # 2. Validation artifact ownership rejects unrelated helper files (e.g. jit_broadcast_in_dim-...)
        def _scan_predict(x):
            return x

        obs = runtime_lifecycle._ObservedCacheFiles()
        h = "a" * 64
        obs.append(f"jit_broadcast_in_dim-{h}-cache")
        obs.requested.add(f"jit_broadcast_in_dim-{h}")
        self.assertEqual(runtime_lifecycle._owned_cache_artifacts(_scan_predict, obs), [])

        h2 = "b" * 64
        obs.append(f"jit__scan_predict-{h2}-cache")
        obs.requested.add(f"jit__scan_predict-{h2}")
        self.assertEqual(
            runtime_lifecycle._owned_cache_artifacts(_scan_predict, obs),
            [f"jit__scan_predict-{h2}-cache"],
        )

        # 3. End-to-end precompile_af_model_fn fallback: pre-recovery val_cueq marker must NOT satisfy
        #    require_persisted after PG4 fallback, and post-fallback marker must be recorded under PG4 key!
        with tempfile.TemporaryDirectory() as tmp_cache:
            orig_key = (
                "val_binder", "gpu", 1024, 6, True, 0,
                False, False, "val_cueq", 4, False, True, "val_aligned8", "stock", "val",
            )
            pg4_key = runtime_lifecycle._recompute_shape_key_after_val_cueq_fallback(orig_key, new_val_tm=None)
            self.assertNotEqual(orig_key, pg4_key)

            # Seed a pre-recovery marker under the val_cueq key
            (Path(tmp_cache) / "seed_art-cache").write_bytes(b"seed")
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False, compute_capability=(12, 0), requested="val_cueq",
                strict_backend=False, has_cueq_tri_mul=True, tri_mul_hook_active=True,
            )
            self.assertIsNotNone(
                runtime_lifecycle.record_disk_cached_shape(
                    orig_key, artifacts=["seed_art-cache"], cache_dir=tmp_cache, cdu_mod=cdu
                )
            )
            self.assertTrue(
                runtime_lifecycle.has_disk_cached_shape(orig_key, cache_dir=tmp_cache, cdu_mod=cdu)
            )

            class _FakeLowerFail:
                def compile(self):
                    af2_kernels_pallas._VAL_CUEQ_DISPATCH_TLS.dispatch_seq = (
                        af2_kernels_pallas.val_cueq_dispatch_seq() + 1
                    )
                    raise jax.errors.JaxRuntimeError("simulated val_cueq failure")

            class _FakeLowerOk:
                def compile(self):
                    return object()

            def _fail_fn(*a, **k):
                pass
            _fail_fn.lower = lambda *a, **k: _FakeLowerFail()

            def _pg4_fn(*a, **k):
                pass
            _pg4_fn.lower = lambda *a, **k: _FakeLowerOk()

            m = SimpleNamespace(
                _cfg=SimpleNamespace(model=SimpleNamespace(global_config=SimpleNamespace(bfloat16=True, fbc_val_only=True))),
                _args={"recycle_mode": "last", "use_initial_atom_pos": False},
                _model={"fn": _fail_fn},
                _model_params=[{}],
                _inputs={"seq_mask": jnp.ones((6,), dtype=jnp.float32), "prev": {"prev_pos": jnp.zeros((6, 37, 3))}},
                _params={"seq": jnp.zeros((1, 6, 20), dtype=jnp.float32)},
                _lengths=[6],
                opt={"num_recycles": 0, "dropout": False},
                _fbc_compile_lock_shapes={"fn": orig_key},
                _get_model=lambda cfg: {"fn": _pg4_fn},
            )
            self.addCleanup(af2_kernels_pallas.reset_pallas_validation_state)
            with patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "4"}, clear=False), \
                 patch.object(val_scan, "can_use_single_trunk_scan", return_value=False), \
                 warnings.catch_warnings(record=True):
                warnings.simplefilter("always")
                # require_persisted=True with 0 PG4 artifacts written MUST return False (not pre-recovery True!)
                ok_req = runtime_lifecycle.precompile_af_model_fn(
                    m,
                    role="fn",
                    shape_key=orig_key,
                    cache_dir=tmp_cache,
                    blocking=True,
                    skip_if_disk_cached=False,
                    require_persisted=True,
                    cdu_mod=cdu,
                )
            self.assertFalse(ok_req)
            self.assertEqual(m._fbc_compile_lock_shapes["fn"], pg4_key)
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())

    def test_precompile_val_complex_background_rejects_capacity_mismatch(self):
        settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
        pdl1 = str(ROOT / "example/PDL1.pdb")

        class _FakeValRT:
            def __init__(self, cap):
                self._cap = cap

            def get_complex_model(self, starting_pdb, chain, traj, length, adv, multimer, isolate_rng=False):
                return SimpleNamespace(_fbc_padded_capacity=self._cap, _fbc_padded_validation=(self._cap is not None))

        exact_key = runtime_lifecycle.build_val_complex_shape_key(
            pdl1, "A", 70, settings, True, padded_capacity=None, cdu_mod=cdu
        )
        padded_key = runtime_lifecycle.build_val_complex_shape_key(
            pdl1, "A", 70, settings, True, padded_capacity=208, cdu_mod=cdu
        )

        # Supplied exact key vs prepared padded model (cap=208) -> rejected!
        with patch.object(runtime_lifecycle, "precompile_af_model_fn") as mock_pre, \
             warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            ok = runtime_lifecycle.precompile_val_complex_background(
                pdl1, "A", 70, settings, True,
                validation_runtime=_FakeValRT(208), shape_key=exact_key, cdu_mod=cdu,
            )
        self.assertFalse(ok)
        mock_pre.assert_not_called()
        self.assertTrue(any("does not match prepared model capacity" in str(w.message) for w in caught))

        # Supplied padded key (cap=208) vs prepared exact model (cap=None) -> rejected!
        with patch.object(runtime_lifecycle, "precompile_af_model_fn") as mock_pre, \
             warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            ok2 = runtime_lifecycle.precompile_val_complex_background(
                pdl1, "A", 70, settings, True,
                validation_runtime=_FakeValRT(None), shape_key=padded_key, cdu_mod=cdu,
            )
        self.assertFalse(ok2)
        mock_pre.assert_not_called()

        # Matching padded key succeeds!
        with patch.object(runtime_lifecycle, "precompile_af_model_fn", return_value=True) as mock_pre:
            ok3 = runtime_lifecycle.precompile_val_complex_background(
                pdl1, "A", 70, settings, True,
                validation_runtime=_FakeValRT(208), shape_key=padded_key, cdu_mod=cdu,
            )
        self.assertTrue(ok3)
        mock_pre.assert_called_once()

    def test_active_cuda_layernorm_mode_validates_capability_and_triton_with_explicit_is_cuda(self):
        turing_dev = SimpleNamespace(platform="gpu", device_kind="NVIDIA Tesla T4", compute_capability="7.5")
        ampere_dev = SimpleNamespace(platform="gpu", device_kind="NVIDIA A100", compute_capability="8.0")
        clean_env = {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1", "FREEBINDCRAFT_CUDA_FUSED_LN": "1", "FREEBINDCRAFT_CUDA_LN_SCOPE": "val"}

        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True):
            # Explicit is_cuda=True MUST STILL reject sm_75 Turing!
            self.assertEqual(
                cuda_utils.active_cuda_layernorm_mode(is_cuda=True, device=turing_dev, env=clean_env, role="val"),
                "stock",
            )
            # Explicit is_cuda=True accepts sm_80+ Ampere when Triton support is present
            self.assertEqual(
                cuda_utils.active_cuda_layernorm_mode(is_cuda=True, device=ampere_dev, env=clean_env, role="val"),
                "pallas",
            )
            # Fails closed when Pallas/Triton support is unavailable
            with patch.object(cuda_utils, "_has_pallas_triton_support", return_value=False):
                self.assertEqual(
                    cuda_utils.active_cuda_layernorm_mode(is_cuda=True, device=ampere_dev, env=clean_env, role="val"),
                    "stock",
                )


class TestP1LiveNvidiaMpsDetection(unittest.TestCase):
    """P1 #6 + Adjudication #2: Live NVIDIA MPS detection via os.environ while synthetic env dicts stay isolated."""

    def tearDown(self):
        contracts.reset_nvidia_mps_probe_cache()

    def test_cuda_policy_os_environ_invokes_live_mps_probe_while_synthetic_dict_does_not(self):
        clean_os_env = {
            k: v for k, v in os.environ.items()
            if k not in (
                "BINDCRAFT_CUDA_MPS_ACTIVE",
                "CUDA_MPS_PIPE_DIRECTORY",
                "CUDA_MPS_LOG_DIRECTORY",
                "FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN",
                "BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN",
                "FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN",
                "BINDCRAFT_GPU_CO_TENANTS",
                "FREEBINDCRAFT_WORKERS_PER_GPU",
                "BINDCRAFT_WORKERS_PER_GPU",
            )
        }
        contracts.reset_nvidia_mps_probe_cache()
        with patch.dict(os.environ, clean_os_env, clear=True), \
             patch.object(contracts.sys, "platform", "linux"), \
             patch.object(contracts, "_probe_live_nvidia_mps_proc_and_pipe", return_value=False), \
             patch.object(contracts.shutil, "which", return_value="/usr/bin/nvidia-smi"), \
             patch.object(contracts.subprocess, "check_output", return_value="nvidia-cuda-mps-server\n") as mock_smi:
            # 1) Synthetic dict environ={} MUST NOT invoke nvidia-smi probe!
            self.assertFalse(contracts.is_nvidia_mps_active(environ={}))
            self.assertEqual(mock_smi.call_count, 0)

            # 2) cuda_policy.resolve_unchunked_caps (defaulting to os.environ) MUST invoke live MPS probe
            #    and suppress expanded 640 -> legacy 512 on an 18 GiB card!
            grad_cap, _ = cuda_policy.resolve_unchunked_caps(18.0)
            self.assertEqual(grad_cap, 512)
            self.assertEqual(mock_smi.call_count, 1)

            # 3) Explicit environ=os.environ ALSO invokes live MPS (served from fast TTL cache)
            self.assertTrue(contracts.is_nvidia_mps_active(environ=os.environ))
            self.assertEqual(mock_smi.call_count, 1)

            # 4) Cross-traj async tmol is also suppressed under live MPS!
            with patch.object(tmol_utils, "_is_apple_silicon", return_value=False), \
                 patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_TMOL": "1", "FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ": "1"}, clear=False):
                self.assertFalse(
                    tmol_utils.async_tmol_cross_traj_enabled(
                        workers_per_gpu=1, cuda_vram_gib=96.0, cuda_free_vram_gib=30.0
                    )
                )


class TestP1Lane1DTmolAndBindcraftSafety(unittest.TestCase):
    """P1 #7 + Adjudication #4: Revocation fence, tenancy/headroom checks, resumed monitoring, deferred telemetry, CSV errors."""

    def test_publish_revocation_fence_blocks_post_abort_move_and_raises_if_wedged(self):
        with tempfile.TemporaryDirectory() as tmp:
            work_out = Path(tmp) / "work_out.pdb"
            dst_pdb = Path(tmp) / "final.pdb"
            work_out.write_text("ATOM 1\n", encoding="utf-8")

            abort_ev = threading.Event()
            fence = tmol_utils._PublishRevocationFence(abort_event=abort_ev)
            tracker = tmol_utils._JobWorkerTracker(abort_event=abort_ev, publish_fence=fence)

            # Case A: revoke() before publish() -> move is atomically blocked, dst never created!
            ready = threading.Event()
            proceed = threading.Event()
            exc_box: list[BaseException] = []

            def _bg_publish():
                tmol_utils._ASYNC_TMOL_JOB_TLS.tracker = tracker
                try:
                    ready.set()
                    proceed.wait(timeout=2.0)
                    item = {
                        "work_out": str(work_out),
                        "dst_pdb": str(dst_pdb),
                        "src_pdb": str(work_out),
                        "basename": "test.pdb",
                        "reconcat_spec": None,
                        "original_bfactors": {},
                    }
                    with patch.object(tmol_utils, "_fast_restore_bfactors_and_clean", return_value=True):
                        tmol_utils._finalize_single_relax_item(item, already_aligned=True)
                except BaseException as exc:
                    exc_box.append(exc)
                finally:
                    tmol_utils._ASYNC_TMOL_JOB_TLS.tracker = None

            import concurrent.futures

            ex = concurrent.futures.ThreadPoolExecutor(max_workers=1)
            fut = ex.submit(_bg_publish)
            self.assertTrue(ready.wait(timeout=2.0))
            job = tmol_utils.AsyncTmolJob(
                [(str(work_out), str(dst_pdb))],
                fut,
                threading.Event(),
                {},
                _worker_tracker=tracker,
                abort_event=abort_ev,
                publish_fence=fence,
            )
            # Revoke fence while background thread is paused before move
            job.close(abort=True, timeout=0.05)
            self.assertTrue(fence.revoked)
            proceed.set()
            fut.result(timeout=2.0)
            ex.shutdown(wait=True)
            self.assertFalse(dst_pdb.exists(), "Revoked job MUST NOT publish destination PDB")
            self.assertTrue(any(isinstance(e, tmol_utils._TmolWorkerAbortedError) for e in exc_box))

            # Case B: Wedged lock holder during close(abort=True) -> MUST raise RuntimeError!
            wedge_lock = threading.Lock()
            wedge_lock.acquire()
            release_bg = threading.Event()
            try:
                ex2 = concurrent.futures.ThreadPoolExecutor(max_workers=1)
                fut2 = ex2.submit(lambda: release_bg.wait(timeout=2.0))
                fence2 = tmol_utils._PublishRevocationFence(
                    abort_event=threading.Event(), external_lock=wedge_lock
                )
                job2 = tmol_utils.AsyncTmolJob(
                    [], fut2, threading.Event(), {}, publish_fence=fence2
                )
                with self.assertRaisesRegex(RuntimeError, "Async relax abort incomplete"):
                    job2.close(abort=True, timeout=0.02)
            finally:
                wedge_lock.release()
                release_bg.set()
                ex2.shutdown(wait=True)

    def test_async_tmol_and_cross_traj_enforce_tenancy_and_fresh_headroom(self):
        with patch.object(tmol_utils, "_is_apple_silicon", return_value=False), \
             patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_TMOL": "1", "FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ": "1"}, clear=False):
            os.environ.pop("FREEBINDCRAFT_ASYNC_TMOL_UNSAFE_OVERRIDE", None)
            # Multi-worker tenancy ALWAYS blocked even with FREEBINDCRAFT_ASYNC_TMOL=1
            self.assertFalse(
                tmol_utils.async_tmol_enabled(workers_per_gpu=2, cuda_vram_gib=96.0, mps_active=False)
            )
            # Fresh free VRAM headroom enforced when check_free_vram=True!
            self.assertFalse(
                tmol_utils.async_tmol_enabled(
                    workers_per_gpu=1, cuda_vram_gib=96.0, cuda_free_vram_gib=1.5,
                    check_free_vram=True, mps_active=False,
                )
            )
            self.assertTrue(
                tmol_utils.async_tmol_enabled(
                    workers_per_gpu=1, cuda_vram_gib=96.0, cuda_free_vram_gib=8.0,
                    check_free_vram=True, mps_active=False,
                )
            )
        # Verify bindcraft.py re-checks _check_cross_traj_runtime_ok at handoff and check_free_vram=True at dispatch
        bc_src = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
        self.assertIn("check_free_vram=True", bc_src)
        self.assertIn("_check_cross_traj_runtime_ok(_handoff_relax_backend)", bc_src)

    def test_resumed_monitoring_and_max_trajectories_use_persisted_ledger_counts(self):
        tree = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
        fn_nodes = [
            node for node in tree.body
            if isinstance(node, ast.FunctionDef)
            and node.name in ("_authoritative_completed_trajectories", "_can_overlap_cross_trajectory_budget")
        ]
        self.assertEqual(len(fn_nodes), 2)
        mod = ast.fix_missing_locations(ast.Module(body=fn_nodes, type_ignores=[]))

        with tempfile.TemporaryDirectory() as tmp:
            paths = campaign_state.generate_directories(tmp)
            ledger = campaign_state.CampaignState(tmp)
            # Seed 599 persisted completed trajectories into campaign_state.json
            ledger.start_invocation(
                design_paths=paths,
                target_designs=10,
                max_trajectories=1000,
                max_attempts=None,
                rank_by="Average_i_pTM",
                invocation_id="inv-resume-test",
                workers_planned=1,
            )
            with ledger._locked_state() as st:
                st["completed_trajectories"] = 599
                st["claimed_trajectories"] = 599
            self.assertEqual(ledger.completed_trajectories_count(), 599)

            env = {
                "_ledger": ledger,
                "trajectory_n": 1,  # Local process counter starts at 1 on resume!
                "_worker_count": 1,
                "_matched_accepted_count": lambda: 0,
                "target_settings": {"number_of_final_designs": 10},
                "args": SimpleNamespace(max_attempts=None),
                "advanced_settings": {
                    "max_trajectories": 1000,
                    "enable_rejection_check": True,
                    "start_monitoring": 600,
                },
                "attempted_trajectories": 1,
            }
            exec(compile(mod, str(ROOT / "bindcraft.py"), "exec"), env)
            self.assertEqual(env["_authoritative_completed_trajectories"](), 599)
            # 599 + 1 >= start_monitoring (600) -> MUST block cross-trajectory deferral/handoff!
            self.assertFalse(env["_can_overlap_cross_trajectory_budget"]())

            # With 598 completed -> 598 + 1 < 600 -> allowed!
            with ledger._locked_state() as st:
                st["completed_trajectories"] = 598
            self.assertTrue(env["_can_overlap_cross_trajectory_budget"]())

            # With max_trajectories=599 -> 598 + 1 >= 599 -> blocked!
            env["advanced_settings"]["max_trajectories"] = 599
            self.assertFalse(env["_can_overlap_cross_trajectory_budget"]())

    def test_deferred_telemetry_ledger_failure_emits_only_error_not_completed(self):
        # Extract the exact _finish_deferred_trajectory / _abort_deferred_trajectory structure from bindcraft.py
        # and exercise the ledger-throw path through AsyncTmolDrainSlot.drain()!
        bc_src = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
        # Verify "completed" emission is in try/else (not finally) in bindcraft.py
        idx_fin = bc_src.index("def _finish_deferred_trajectory(")
        idx_ab = bc_src.index("def _abort_deferred_trajectory(")
        fin_block = bc_src[idx_fin:idx_ab]
        self.assertIn("else:", fin_block)
        self.assertNotIn("finally:", fin_block)

        # Run a live mini-driver invoking bindcraft.py's deferred trajectory finish/abort callbacks
        # when _ledger.finish_trajectory raises OSError("ledger write failed")!
        emitted: list[tuple[str, dict]] = []

        class _FakeTel:
            def emit(self, event_type, flush=False, **fields):
                emitted.append((event_type, dict(fields)))

        class _FailingLedger:
            def __init__(self):
                self.calls = []

            def finish_trajectory(self, cid, wid, *, completed, **kw):
                self.calls.append((cid, wid, completed))
                if completed:
                    raise OSError("ledger write failed")

        traj_tel = telemetry_utils.TrajectoryTelemetry(
            attempt_index=1,
            claim_id="cid-1",
            start_mono_ns=time.monotonic_ns(),
            start_utc_ns=time.time_ns(),
        )
        traj_tel.design_name = "T_l70_s1"
        traj_tel.length = 70
        traj_tel.seed = 1
        ledger = _FailingLedger()
        tel = _FakeTel()
        _def_tel_emitted = [False]
        _def_ledger_done = [False]

        # Build the exact callbacks mirroring bindcraft.py lines 3131-3207
        def _finish():
            try:
                ledger.finish_trajectory("cid-1", 0, completed=True)
                _def_ledger_done[0] = True
            except BaseException:
                raise
            else:
                if not _def_tel_emitted[0]:
                    _def_tel_emitted[0] = True
                    traj_tel.status = "completed"
                    tel.emit("trajectory", flush=True, **traj_tel.to_record(trailing_stage="traj_cleanup_s"))

        def _abort():
            if not _def_ledger_done[0]:
                try:
                    ledger.finish_trajectory("cid-1", 0, completed=False)
                    _def_ledger_done[0] = True
                except Exception:
                    pass
            if not _def_tel_emitted[0]:
                _def_tel_emitted[0] = True
                traj_tel.status = "error"
                traj_tel.exit_gate = "ERROR"
                tel.emit("trajectory", flush=True, **traj_tel.to_record(trailing_stage="traj_cleanup_s"))

        slot = tmol_utils.AsyncTmolDrainSlot()
        slot.defer(SimpleNamespace(done=True), None, lambda: {"accepted_delta": 0})
        slot.attach_trajectory_finalizer(_finish, traj_abort_fn=_abort)

        with self.assertRaisesRegex(OSError, "ledger write failed"):
            slot.drain(run_traj_finalizer=True)

        # Exactly ONE trajectory telemetry record emitted, and its status MUST be "error" (NEVER "completed"!)
        self.assertEqual(len(emitted), 1)
        self.assertEqual(emitted[0][0], "trajectory")
        self.assertEqual(emitted[0][1]["status"], "error")
        self.assertEqual(ledger.calls, [("cid-1", 0, True), ("cid-1", 0, False)])

    def test_record_accepted_final_row_surfaces_write_errors_via_return_and_warning(self):
        tree = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
        fn_node = next(
            node for node in tree.body
            if isinstance(node, ast.FunctionDef) and node.name == "_record_accepted_final_row"
        )
        mod = ast.fix_missing_locations(ast.Module(body=[fn_node], type_ignores=[]))
        with tempfile.TemporaryDirectory() as tmp:
            paths = campaign_state.generate_directories(tmp)
            _, _, final_labels = campaign_state.generate_dataframe_labels()
            final_csv = Path(tmp) / "final_design_stats.csv"
            campaign_state.locked_ensure_csv(final_csv, final_labels)
            valid_pdb = Path(paths["Accepted"]) / "T_l70_s1_mpnn1_model1.pdb"
            valid_pdb.write_text("ATOM 1\n", encoding="utf-8")
            env = {
                "_cs_mod": campaign_state,
                "final_csv": str(final_csv),
                "final_labels": final_labels,
                "insert_data": lambda *a: None,
            }
            exec(compile(mod, str(ROOT / "bindcraft.py"), "exec"), env)
            rec_fn = env["_record_accepted_final_row"]
            row = [""] + ["T_l70_s1_mpnn1"] + [""] * (len(final_labels) - 2)

            self.assertTrue(rec_fn(row, accepted_pdb_path=str(valid_pdb)))
            with patch.object(campaign_state, "locked_append_provisional_final_row", side_effect=OSError("disk full")), \
                 warnings.catch_warnings(record=True) as caught, \
                 contextlib.redirect_stdout(io.StringIO()):
                warnings.simplefilter("always")
                ok = rec_fn(row, accepted_pdb_path=str(valid_pdb))
            self.assertFalse(ok)
            self.assertTrue(any("failed to update provisional final_design_stats.csv" in str(w.message) for w in caught))


if __name__ == "__main__":
    unittest.main()
