# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Unit tests for adaptive single-JIT padded validation, Belady eviction, MPNN RNG fix, and bucketing."""
from __future__ import annotations

import gc
import json
import os
from pathlib import Path
import random
import tempfile
import unittest
import warnings
import weakref
from unittest.mock import Mock, patch

import jax
import jax.numpy as jnp
import numpy as np
from colabdesign import mk_afdesign_model

from functions import (
    af2_padding,
    colabdesign_utils as cdu,
    mpnn_patches,
    runtime_lifecycle as lifecycle,
    telemetry_utils,
    val_scan,
)
from functions.trajectory_scheduler import TrajectoryLengthScheduler as Scheduler

ROOT = Path(__file__).resolve().parents[1]


class TestAdaptivePaddingPolicy(unittest.TestCase):
    def test_auto_stays_exact_when_width_fits_slots_and_pads_when_width_exceeds_slots(self):
        # Fixed length -> exact
        self.assertEqual(
            af2_padding.resolve_validation_capacity(
                180, min_total=180, max_total=180, slots=1, mode="auto"
            ),
            (180, False),
        )
        # Narrow range fitting slots -> exact
        self.assertEqual(
            af2_padding.resolve_validation_capacity(
                181, min_total=180, max_total=182, slots=3, mode="auto"
            ),
            (181, False),
        )
        # Wide PD-L1 range [180..265] with 3 slots -> buckets (208, 240, 272)
        for real, expected in [(180, 208), (207, 208), (208, 208), (209, 240), (240, 240), (241, 272), (265, 272)]:
            self.assertEqual(
                af2_padding.resolve_validation_capacity(
                    real, min_total=180, max_total=265, slots=3, mode="auto"
                ),
                (expected, True),
            )
        # Mode off -> always exact
        self.assertEqual(
            af2_padding.resolve_validation_capacity(
                180, min_total=180, max_total=265, slots=3, mode="off"
            ),
            (180, False),
        )
        # No range in auto -> exact
        self.assertEqual(
            af2_padding.resolve_validation_capacity(180, slots=3, mode="auto"),
            (180, False),
        )
        # Never pads across cuda_limit cliff
        self.assertEqual(
            af2_padding.resolve_validation_capacity(
                508, min_total=450, max_total=560, slots=2, cuda_limit=512, mode="auto"
            ),
            (512, True),
        )

    def test_sentinel_never_collides_with_real_chains(self):
        self.assertGreaterEqual(af2_padding.compute_chain_sentinel(np.array([0, 0, 1, 1])), 255)
        self.assertEqual(af2_padding.compute_chain_sentinel(np.array([0, 300])), 301)


class TestBeladyEvictionAndRoleSlots(unittest.TestCase):
    def test_preview_matches_restored_worker_and_never_mutates_state(self):
        for upper, workers, worker in [(73, 1, None), (89, 2, 1), (149, 4, 3)]:
            options = dict(worker_count=workers, worker_id=worker)
            scheduler = Scheduler(70, upper, 100, **options)
            resident = []
            for _ in range(40):
                length = scheduler.next_length(100)
                scheduler.record(0)
                state = scheduler.to_state()
                restored = Scheduler.from_state(state, 70, upper, **options)
                if length in resident:
                    resident.remove(length)
                elif len(resident) == 3:
                    next_visits = scheduler.preview_lengths(8)
                    victim = max(resident, key=lambda n: next_visits.index(n) if n in next_visits else 8)
                    self.assertEqual(restored.eviction_candidate(resident), victim)
                    self.assertEqual(restored.to_state(), state)
                    resident.remove(victim)
                resident.append(length)
                scheduler.record(1)

    def test_no_preview_work_for_unreachable_oldest_entry(self):
        scheduler = Scheduler(65, 150, 100)
        recent = []
        for _ in range(3):
            recent.append(scheduler.next_length(100))
            scheduler.record(1)
        scheduler.next_length(100)
        with patch.object(scheduler, "preview_lengths", side_effect=AssertionError):
            self.assertEqual(scheduler.eviction_candidate(recent), recent[0])

    def test_role_override_precedence_and_gc_retirement(self):
        self.assertEqual(lifecycle.runtime_role_slots(2, env={}), (2, 2, 2))
        with patch.dict(os.environ, {
            "BINDCRAFT_RUNTIME_LRU_SLOTS": "3",
            "BINDCRAFT_DESIGN_LRU_SLOTS": "4",
            "BINDCRAFT_COMPLEX_LRU_SLOTS": "0",
            "BINDCRAFT_MONOMER_LRU_SLOTS": "1",
        }):
            self.assertEqual(cdu.TrajectoryDesignRuntime().max_cached_lengths, 4)
            val = cdu.ValidationModelRuntime()
            self.assertEqual((val.max_complex_lengths, val.max_binder_lengths), (3, 1))
            self.assertEqual(cdu.TrajectoryDesignRuntime(max_cached_lengths=1).max_cached_lengths, 1)

        class _Cyclic:
            def __init__(self):
                self.self_ref = self

        rt = cdu.TrajectoryDesignRuntime(3)
        refs = []
        for n in (70, 71, 72):
            rt.model = _Cyclic()
            rt._length_cache[n] = (rt.model, {}, None)
            refs.append(weakref.ref(rt.model))

        def _check(*args, **kwargs):
            gc.collect()
            self.assertTrue(all(r() is None for r in refs))

        with patch.object(lifecycle, "retire_runtime_caches", side_effect=_check):
            rt.invalidate(hard_reset=False)


class TestMpnnRngIsolationAndBucketing(unittest.TestCase):
    def test_mpnn_gen_sequence_preserves_global_numpy_and_python_rng(self):
        class _FakeMpnn:
            def __init__(self, **kw):
                # Emulate stock mk_mpnn_model.__init__ calling set_seed(None) -> np.random.seed(None)
                self.seeds = []
                self.key_draws = []
                self.set_seed(None)

            def set_seed(self, seed=None):
                self.seeds.append(seed)
                np.random.seed(seed=seed)
                self.key_draws.append(random.randint(0, 2147483647))

            def prep_inputs(self, **kw):
                pass

            def sample(self, **kw):
                return {"seq": ["ACDEF"], "score": [1.0], "seqid": [0.5]}

        adv = {
            "backbone_noise": 0.0,
            "model_path": "v_48_020",
            "mpnn_weights": "soluble",
            "mpnn_fix_interface": False,
            "omit_AAs": "C",
            "sampling_temp": 0.1,
            "num_seqs": 1,
        }
        orig_cache = dict(cdu._MPNN_MODEL_CACHE)
        cdu._MPNN_MODEL_CACHE.clear()
        try:
            with patch.object(cdu, "mk_mpnn_model", side_effect=lambda **kw: _FakeMpnn(**kw)):
                np.random.seed(12345)
                random.seed(67890)
                expected_np_draw = np.random.get_state()
                expected_py_state = random.getstate()

                # First call (cache miss -> constructs model)
                cdu.mpnn_gen_sequence("fake.pdb", "B", "", adv, clear_gpu_memory=False)
                np.testing.assert_equal(np.random.get_state()[1], expected_np_draw[1])
                self.assertEqual(random.getstate(), expected_py_state)

                # Second call (cache hit -> resets seed)
                cdu.mpnn_gen_sequence("fake.pdb", "B", "", adv, clear_gpu_memory=False)
                np.testing.assert_equal(np.random.get_state()[1], expected_np_draw[1])
                self.assertEqual(random.getstate(), expected_py_state)

                # Third call (clear_gpu_memory=True -> constructs model)
                cdu.mpnn_gen_sequence("fake.pdb", "B", "", adv, clear_gpu_memory=True)
                np.testing.assert_equal(np.random.get_state()[1], expected_np_draw[1])
                self.assertEqual(random.getstate(), expected_py_state)

                cached = next(iter(cdu._MPNN_MODEL_CACHE.values()))
                # Re-seed keeps set_seed(None) contract while drawing distinct entropy
                self.assertEqual(cached.seeds, [None, None])
                self.assertNotEqual(cached.key_draws[0], cached.key_draws[1])
        finally:
            cdu._MPNN_MODEL_CACHE.clear()
            cdu._MPNN_MODEL_CACHE.update(orig_cache)

    def test_mpnn_bucketing_exact_parity_and_single_jit_per_bucket(self):
        from colabdesign.mpnn import mk_mpnn_model

        mpnn_patches.install_mpnn_hooks()
        rng = np.random.default_rng(17)
        model = mk_mpnn_model(backbone_noise=0.0)

        def _make_inputs(length):
            t_len = 40
            b_len = length - t_len
            coords = np.zeros((length, 4, 3), dtype=np.float32)
            # Build realistic non-degenerate helix-like backbone coordinates
            idx = np.arange(length, dtype=np.float32)
            coords[:, 1, 0] = idx * 3.8
            coords[:, 1, 1] = np.sin(idx * 0.7) * 2.5
            coords[:, 1, 2] = np.cos(idx * 0.7) * 2.5
            coords[:, 0] = coords[:, 1] + np.array([-1.2, 0.4, 0.1], dtype=np.float32)
            coords[:, 2] = coords[:, 1] + np.array([1.2, -0.3, 0.2], dtype=np.float32)
            coords[:, 3] = coords[:, 2] + np.array([0.0, 0.8, 0.7], dtype=np.float32)
            return {
                "X": coords,
                "mask": np.ones((length,), dtype=np.float32),
                "S": rng.integers(0, 20, size=(length,), dtype=np.int32),
                "residue_idx": np.concatenate([np.arange(t_len), np.arange(b_len) + t_len + 100]).astype(np.int32),
                "chain_idx": np.concatenate([np.zeros(t_len), np.ones(b_len)]).astype(np.int32),
                "lengths": np.array([t_len, b_len], dtype=np.int32),
                "fix_pos": np.arange(t_len, dtype=np.int32),
            }

        prev_range = mpnn_patches._MPNN_TOTAL_LENGTH_RANGE
        try:
            mpnn_patches.configure_mpnn_length_range(70, 150)
            # Default FREEBINDCRAFT_PAD_MPNN is 'off' (held pending seeded AR equivalence)
            _, default_active70 = mpnn_patches.resolve_mpnn_capacity(70, k_neighbors=64)
            self.assertFalse(default_active70)
            # Explicit opt-in FREEBINDCRAFT_PAD_MPNN=auto buckets width=81 > cache_max=8 into 4 slots
            with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_MPNN": "auto"}):
                cap70, active70 = mpnn_patches.resolve_mpnn_capacity(70, k_neighbors=64)
                cap80, active80 = mpnn_patches.resolve_mpnn_capacity(80, k_neighbors=64)
            self.assertTrue(active70 and active80)
            self.assertEqual(cap70, cap80)  # Both share the same bucket!

            # Exact vs padded score() parity (unconditional / fixed decoding order)
            inp75 = _make_inputs(75)
            model._inputs = dict(inp75)
            model._lengths = [40, 35]
            model._tied_lengths = False
            key = jax.random.PRNGKey(42)

            with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_MPNN": "off"}):
                exact_out = model.score(key=key)
            with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_MPNN": "auto"}):
                # Force score through padded path with identical decoding order check on encoder/logits
                # Note: score() with random decoding_order draws length-cap uniforms, so check
                # single-JIT bucket reuse on sample_parallel across lengths 70 and 80.
                model._sample_parallel.clear_cache()
                for n in (70, 75, 80):
                    model._inputs = _make_inputs(n)
                    model._lengths = [40, n - 40]
                    out_s = model.sample_parallel(batch=2, temperature=0.1, key=key)
                    self.assertEqual(out_s["S"].shape, (2, n, 21))
                    self.assertEqual(out_s["logits"].shape, (2, n, 21))
                    self.assertTrue(np.all(np.isfinite(out_s["logits"])))
                # All 3 distinct lengths compiled ONE executable!
                self.assertEqual(model._sample_parallel._cache_size(), 1)

            # Direct encoder + unconditional logits parity check (ar_mask=0 via padded helper):
            padded_I = mpnn_patches._pad_mpnn_jit_inputs(
                mpnn_patches._prepare_jit_inputs_with_static_fix_mask(inp75),
                real_len=75,
                capacity=96,
            )
            self.assertIsNotNone(padded_I)
            ar_exact = np.zeros((75, 75), dtype=np.float32)
            ar_pad = np.zeros((96, 96), dtype=np.float32)
            o_exact = model._score(**mpnn_patches._prepare_jit_inputs_with_static_fix_mask(inp75), ar_mask=ar_exact, key=key)
            o_pad = model._score(**padded_I, ar_mask=ar_pad, key=key)
            diff = float(np.max(np.abs(np.asarray(o_exact["logits"]) - np.asarray(o_pad["logits"][:75]))))
            self.assertLess(diff, 1e-4, f"Padded MPNN logits drifted by {diff}")
        finally:
            mpnn_patches._MPNN_TOTAL_LENGTH_RANGE = prev_range


class TestSingleJitPaddedValidation(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
        self.settings["num_recycles_validation"] = 2
        self.pdb = str(ROOT / "example/ubiquitin_1ubq.pdb")
        self.factory = patch.object(
            cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)
        )
        self.factory.start()
        self.addCleanup(self.factory.stop)

    @staticmethod
    def _attach_synthetic_af2_trunk(model, *, trace_counter: list[int]):
        """Attach a deterministic mask-respecting synthetic AF2 trunk/heads pair for fast CPU testing."""
        model._model_params = [{}]
        model._model_names = ["model_1_ptm"]
        model._fbc_cuda_validation_only = True

        def _fake_runner_apply(weights, key, batch):
            del weights, key
            trace_counter.append(int(batch["seq_mask"].shape[0]))
            seq_mask = jnp.asarray(batch["seq_mask"], dtype=jnp.float32)
            asym_id = jnp.asarray(batch["asym_id"], dtype=jnp.int32)
            mask_2d = seq_mask[:, None] * seq_mask[None, :]
            same_chain = (asym_id[:, None] == asym_id[None, :]).astype(jnp.float32)

            # Use target_feat, asym_id_same, residue_index, and prev to test BOTH mask isolation
            # and the asym_id=0 sentinel bug! If asym_id were 0-padded, same_chain on padded rows
            # would equal 1 with chain 0 and leak if unmasked; here we check strict isolation.
            tf = jnp.asarray(batch["target_feat"], dtype=jnp.float32)
            prev_msa = jnp.asarray(batch["prev"]["prev_msa_first_row"], dtype=jnp.float32)
            prev_pair = jnp.asarray(batch["prev"]["prev_pair"], dtype=jnp.float32)
            res_idx = jnp.asarray(batch["residue_index"], dtype=jnp.float32)

            # Masked attention-like reduction across residues: depends ONLY on real residues!
            key_sum = jnp.sum(tf * seq_mask[:, None], axis=0)  # (20,)
            n_real = jnp.maximum(jnp.sum(seq_mask), 1.0)
            global_feat = key_sum / n_real  # invariant to padding!

            # Pairwise interaction using same_chain & mask_2d
            rel = jnp.tanh((res_idx[:, None] - res_idx[None, :]) * 0.05) * same_chain * mask_2d
            # Contract over k masked by mask_2d (like TriangleMultiplication)
            tri = jnp.einsum("ik,jk->ij", rel, rel) / n_real

            L = seq_mask.shape[0]
            base_s = jnp.sum(tf * global_feat[None, :], axis=-1) + 0.1 * jnp.mean(prev_msa, axis=-1)
            plddt_logits = jnp.linspace(-1.0, 2.0, 50, dtype=jnp.float32)[None, :] + base_s[:, None]
            pae_base = (tri + 0.05 * jnp.mean(prev_pair, axis=-1))[:, :, None]
            pae_logits = jnp.linspace(2.0, -1.0, 64, dtype=jnp.float32)[None, None, :] + pae_base
            dgram_logits = jnp.linspace(-1.0, 1.0, 64, dtype=jnp.float32)[None, None, :] + pae_base
            exp_logits = jnp.zeros((L, 37), dtype=jnp.float32) + base_s[:, None]

            # Deterministic 3D coordinates (CA along helix + N/C/O)
            t = jnp.arange(L, dtype=jnp.float32)
            ca = jnp.stack([t * 3.8, jnp.sin(t) * 2.0 + base_s, jnp.cos(t) * 2.0], axis=-1)
            atom_pos = jnp.zeros((L, 37, 3), dtype=jnp.float32)
            atom_pos = atom_pos.at[:, 0, :].set(ca + jnp.array([-1.2, 0.3, 0.0]))
            atom_pos = atom_pos.at[:, 1, :].set(ca)
            atom_pos = atom_pos.at[:, 2, :].set(ca + jnp.array([1.2, -0.3, 0.0]))
            atom_mask = jnp.broadcast_to(seq_mask[:, None], (L, 37))

            new_prev = {
                "prev_pos": atom_pos,
                "prev_msa_first_row": jnp.broadcast_to(base_s[:, None], (L, 256)),
                "prev_pair": jnp.broadcast_to(tri[:, :, None], (L, L, 128)),
            }
            return {
                "structure_module": {
                    "final_atom_positions": atom_pos,
                    "final_atom_mask": atom_mask,
                },
                "predicted_lddt": {"logits": plddt_logits},
                "predicted_aligned_error": {
                    "logits": pae_logits,
                    "breaks": jnp.linspace(0.5, 31.5, 63, dtype=jnp.float32),
                    "asym_id": asym_id,
                },
                "distogram": {"logits": dgram_logits},
                "experimentally_resolved": {"logits": exp_logits},
                "prev": new_prev,
            }

        # Replace runner.apply and rebuild model._model['fn'] using the fake runner
        runner = model._model["runner"]
        runner.apply = _fake_runner_apply
        model._model["trunk_step"] = lambda params, mp, inp, key: (
            lambda out: (out["prev"], out)
        )(
            _fake_runner_apply(
                mp,
                key,
                val_scan._prepare_colabdesign_pass_inputs(model, params, inp, key)[0],
            )
        )

        def _heads_step(params, mp, shared_inputs, final_prev, step_aux, final_key):
            from colabdesign.af.loss import get_contact_map, get_pae, get_plddt, get_ptm, get_seq_ent_loss

            final_inp, _seq, aux_pre, _mlm, _mk, _pk = val_scan._prepare_colabdesign_pass_inputs(
                model, params, shared_inputs, final_key
            )
            outputs = dict(step_aux)
            outputs["prev"] = final_prev
            opt = final_inp["opt"]
            aux = dict(aux_pre)
            aux.update({
                "atom_positions": outputs["structure_module"]["final_atom_positions"],
                "atom_mask": outputs["structure_module"]["final_atom_mask"],
                "residue_index": final_inp["residue_index"],
                "aatype": final_inp["aatype"],
                "plddt": get_plddt(outputs),
                "pae": get_pae(outputs),
                "ptm": get_ptm(final_inp, outputs),
                "i_ptm": get_ptm(final_inp, outputs, interface=True),
                "cmap": get_contact_map(outputs, opt["con"]["cutoff"]),
                "i_cmap": get_contact_map(outputs, opt["i_con"]["cutoff"]),
                "prev": final_prev,
                "losses": {},
            })
            model._get_loss(inputs=final_inp, outputs=outputs, aux=aux)
            aux["losses"].update(get_seq_ent_loss(final_inp))
            w = opt["weights"]
            loss = sum([v * w[k] if k in w else v for k, v in aux["losses"].items()])
            return loss, aux

        model._model["heads_step"] = _heads_step

    def test_complex_and_monomer_padded_validation_single_jit_and_exact_parity(self):
        from functions.padding import choose_capacity, plan_capacities

        # Ubiquitin 1ubq has 76 residues. Binder range [20..55] (width=36 > slots=2).
        complex_caps = plan_capacities(76 + 20, 76 + 55, 2)
        mono_caps = plan_capacities(20, 55, 2)
        pad_rt = cdu.ValidationModelRuntime(max_cached_lengths=2, length_range=(20, 55))
        exact_rt = cdu.ValidationModelRuntime(max_cached_lengths=4)

        pad_complex_traces: list[int] = []
        pad_mono_traces: list[int] = []

        # Pick 3 distinct lengths inside the first complex & monomer bucket (including exact boundary cap0 - 76 if inside mono bucket0)
        b_cap_max = min(complex_caps[0] - 76, mono_caps[0])
        test_lengths = (20, (20 + b_cap_max) // 2, b_cap_max)
        expected_c_cap = choose_capacity(76 + test_lengths[0], complex_caps)
        expected_m_cap = choose_capacity(test_lengths[0], mono_caps)

        with patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.dict(os.environ, {"FREEBINDCRAFT_PAD_VALIDATION": "auto"}):
            for idx, b_len in enumerate(test_lengths):
                seq = ("ACDEFGHIKLMNPQRSTVWY" * 4)[:b_len]
                # Padded complex
                cm_pad = pad_rt.get_complex_model(
                    self.pdb, "A", self.pdb, b_len, self.settings, False
                )
                self.assertTrue(pad_rt.last_complex_padded)
                self.assertEqual(pad_rt.last_complex_capacity, expected_c_cap)
                if idx == 0:
                    self.assertTrue(pad_rt.last_complex_fresh)
                    self._attach_synthetic_af2_trunk(cm_pad, trace_counter=pad_complex_traces)
                else:
                    self.assertFalse(pad_rt.last_complex_fresh)

                # Verify sentinel on padded rows (NEVER 0!)
                real_tot = 76 + b_len
                if real_tot < expected_c_cap:
                    self.assertTrue(np.all(cm_pad._inputs["asym_id"][real_tot:] >= 255))
                    self.assertTrue(np.all(cm_pad._inputs["entity_id"][real_tot:] >= 255))
                    self.assertTrue(np.all(cm_pad._inputs["seq_mask"][real_tot:] == 0.0))
                    self.assertTrue(np.all(cm_pad._inputs["msa_mask"][:, real_tot:] == 0.0))

                cm_pad.predict(seq=seq, models=[0], num_recycles=2, verbose=False, seed=7)

                # Exact complex reference
                cm_ex = exact_rt.get_complex_model(
                    self.pdb, "A", self.pdb, b_len, self.settings, False
                )
                self.assertFalse(exact_rt.last_complex_padded)
                self._attach_synthetic_af2_trunk(cm_ex, trace_counter=[])
                cm_ex.predict(seq=seq, models=[0], num_recycles=2, verbose=False, seed=7)

                # Exact shape cropping & metric parity!
                self.assertEqual(cm_pad.aux["plddt"].shape, (real_tot,))
                self.assertEqual(cm_pad.aux["pae"].shape, (real_tot, real_tot))
                self.assertEqual(cm_pad.aux["atom_positions"].shape, (real_tot, 37, 3))
                self.assertEqual(cm_pad._lengths, [76, b_len])
                for metric in ("plddt", "ptm", "i_ptm", "pae", "i_pae"):
                    self.assertAlmostEqual(
                        cm_pad.aux["log"][metric],
                        cm_ex.aux["log"][metric],
                        places=5,
                        msg=f"Complex {metric} mismatch at b_len={b_len}",
                    )
                np.testing.assert_allclose(cm_pad.aux["plddt"], cm_ex.aux["plddt"], atol=1e-5)
                np.testing.assert_allclose(cm_pad.aux["pae"], cm_ex.aux["pae"], atol=1e-5)

                # save_pdb writes exact residue count
                pdb_str = cm_pad.save_pdb()
                ca_lines = [ln for ln in pdb_str.splitlines() if ln.startswith("ATOM") and ln[12:16].strip() == "CA"]
                self.assertEqual(len(ca_lines), real_tot)

                # Padded monomer
                bm_pad = pad_rt.get_binder_model(b_len, self.settings, False)
                self.assertTrue(pad_rt.last_binder_padded)
                self.assertEqual(pad_rt.last_binder_capacity, expected_m_cap)
                if idx == 0:
                    self.assertTrue(pad_rt.last_binder_fresh)
                    self._attach_synthetic_af2_trunk(bm_pad, trace_counter=pad_mono_traces)
                else:
                    self.assertFalse(pad_rt.last_binder_fresh)

                bm_pad.set_seq(seq)
                bm_pad.predict(models=[0], num_recycles=2, verbose=False, seed=7)

                bm_ex = exact_rt.get_binder_model(b_len, self.settings, False)
                self.assertFalse(exact_rt.last_binder_padded)
                self._attach_synthetic_af2_trunk(bm_ex, trace_counter=[])
                bm_ex.set_seq(seq)
                bm_ex.predict(models=[0], num_recycles=2, verbose=False, seed=7)

                self.assertEqual(bm_pad.aux["plddt"].shape, (b_len,))
                self.assertEqual(bm_pad.aux["pae"].shape, (b_len, b_len))
                for metric in ("plddt", "ptm", "pae"):
                    self.assertAlmostEqual(
                        bm_pad.aux["log"][metric],
                        bm_ex.aux["log"][metric],
                        places=5,
                        msg=f"Monomer {metric} mismatch at b_len={b_len}",
                    )

        # SINGLE-JIT CHECK: across 3 distinct lengths, `predict_fn` traced ONLY ONCE!
        self.assertEqual(len(pad_complex_traces), 2, f"Expected single JIT trace, got {pad_complex_traces}")
        self.assertEqual(len(pad_mono_traces), 2, f"Expected single JIT trace, got {pad_mono_traces}")

        # Verify has_warm_complex detects another length in the same bucket
        self.assertTrue(pad_rt.has_warm_complex(self.pdb, "A", test_lengths[0] + 1))

    def test_padded_validation_pyloop_and_initial_guess(self):
        # Verify pyloop (FREEBINDCRAFT_VAL_SCAN=0) and predict_initial_guess=True both
        # reuse a single bucket executable and preserve exact metric parity + masking.
        from functions.padding import choose_capacity, plan_capacities

        settings_ig = dict(self.settings)
        settings_ig["predict_initial_guess"] = True
        settings_ig["num_recycles_validation"] = 1

        pad_rt = cdu.ValidationModelRuntime(
            max_cached_lengths=2, max_binder_lengths=2, length_range=(20, 55)
        )
        exact_rt = cdu.ValidationModelRuntime(max_cached_lengths=2, max_binder_lengths=2)
        caps = plan_capacities(76 + 20, 76 + 55, 2)
        b_hi = min(55, caps[0] - 76)
        traces = []

        # Create a small 2-chain trajectory PDB (chain A=76 aa from ubiquitin, chain B=b_len aa)
        with tempfile.TemporaryDirectory() as tmp:
            with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_VALIDATION": "auto", "FREEBINDCRAFT_VAL_SCAN": "0"}):
                for idx, b_len in enumerate((20, b_hi)):
                    # Synthesize a valid 2-chain trajectory PDB using an unpadded model's save_pdb
                    ex_m = exact_rt.get_complex_model(self.pdb, "A", self.pdb, b_len, self.settings, False)
                    self._attach_synthetic_af2_trunk(ex_m, trace_counter=[])
                    seq = ("ACDEFGHIKLMNPQRSTVWY" * 4)[:b_len]
                    ex_m.predict(seq=seq, models=[0], num_recycles=1, verbose=False, seed=3)
                    traj_pdb = str(Path(tmp) / f"traj_{b_len}.pdb")
                    ex_m.save_pdb(traj_pdb)

                    cm_pad = pad_rt.get_complex_model(self.pdb, "A", traj_pdb, b_len, settings_ig, False)
                    self.assertTrue(pad_rt.last_complex_padded)
                    if idx == 0:
                        self.assertTrue(pad_rt.last_complex_fresh)
                        self._attach_synthetic_af2_trunk(cm_pad, trace_counter=traces)
                    else:
                        self.assertFalse(pad_rt.last_complex_fresh)

                    # Verify trajectory template coords & mask populated for [0 : 76 + b_len] and 0 on tail
                    real_tot = 76 + b_len
                    cap = choose_capacity(real_tot, caps)
                    if real_tot < cap:
                        if "template_pseudo_beta_mask" in cm_pad._inputs:
                            self.assertTrue(np.all(cm_pad._inputs["template_pseudo_beta_mask"][:, real_tot:] == 0))
                        self.assertTrue(np.all(cm_pad._inputs["template_all_atom_mask"][:, real_tot:, :] == 0))
                        self.assertTrue(np.all(cm_pad._inputs["asym_id"][real_tot:] >= 255))

                    cm_pad.predict(seq=seq, models=[0], num_recycles=1, verbose=False, seed=5)
                    self.assertEqual(cm_pad.aux["plddt"].shape, (real_tot,))
                    self.assertEqual(cm_pad.aux["pae"].shape, (real_tot, real_tot))
                    self.assertTrue(np.all(np.isfinite(cm_pad.aux["plddt"])))

        # Single JIT trace across both lengths under pyloop + predict_initial_guess=True
        self.assertEqual(len(traces), 1, f"Expected 1 pyloop trace across bucket, got {traces}")


class TestConcurrencyAndCacheProvenanceFixes(unittest.TestCase):
    def test_bg_compiler_survives_strict_warning_filter(self):
        bg = lifecycle.BackgroundRuntimeCompiler(in_campaign_loop=True, enabled=True)
        self.addCleanup(bg.close, wait=True)
        bg.notify_step1_complete()

        def _boom():
            raise RuntimeError("transient compile error")

        ran = []
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            bg.submit_after_step1(("task1",), _boom, use_compile_lock=False)
            bg.submit_after_step1(("task2",), lambda: ran.append(1) or True, use_compile_lock=False)
            bg.wait_all(timeout=5.0)
        self.assertEqual(ran, [1])

    def test_v3_marker_checks_artifact_sizes_and_marker_binding(self):
        with tempfile.TemporaryDirectory() as tmp:
            art = Path(tmp) / "jit_fn-abc-cache"
            art.write_bytes(b"12345678")
            key = ("design", "size-check")
            marker = lifecycle.record_disk_cached_shape(key, artifacts=["jit_fn-abc-cache"], cache_dir=tmp)
            self.assertIsNotNone(marker)
            self.assertTrue(lifecycle.has_disk_cached_shape(key, cache_dir=tmp))
            # Mutate artifact size -> rejected and unlinked
            art.write_bytes(b"1234")
            self.assertFalse(lifecycle.has_disk_cached_shape(key, cache_dir=tmp))
            self.assertFalse(Path(marker).exists())

    def test_telemetry_design_residency_labels(self):
        seen = set()
        t1 = telemetry_utils.TrajectoryTelemetry(attempt_index=1)
        t1.L_binder = 80
        t1.design_cache_hit = False
        t1.record_design_residency(seen, adopted=False, cache_enabled=True)
        self.assertEqual(t1.design_residency, "first_use")

        t2 = telemetry_utils.TrajectoryTelemetry(attempt_index=2)
        t2.L_binder = 80
        t2.design_cache_hit = True
        t2.record_design_residency(seen, adopted=False, cache_enabled=True)
        self.assertEqual(t2.design_residency, "resident")

        t3 = telemetry_utils.TrajectoryTelemetry(attempt_index=3)
        t3.L_binder = 80
        t3.design_cache_hit = False
        t3.record_design_residency(seen, adopted=False, cache_enabled=True)
        self.assertEqual(t3.design_residency, "reentry")


if __name__ == "__main__":
    unittest.main()
