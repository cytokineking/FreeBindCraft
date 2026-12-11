# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Unit, RNG-parity, bounded-LRU, Jaxpr, and Gate 2 parity tests for Lane A3.

Covers ``functions/mpnn_patches.py`` (the proven 4.9x-6.7x ProteinMPNN win)
and Epoch-0 ``functions/af2_loss_patches.py`` seam wiring:
  - Exact Haiku encoder RNG advance count (13 = 1 ProteinFeatures + 3*4 EncLayer).
  - Static ``fix_mask[L]`` with zero extra JIT recompiles across distinct
    ``fix_pos`` lengths (K=5, K=11, K=0) and 100% bit-identical parity vs stock
    ColabDesign for both hoisted (``backbone_noise=0.0``) and fallback
    (``backbone_noise=0.1``, ``dropout=0.1``) paths.
  - Global RNG (``np.random.get_state()``, ``random.getstate()``) and per-model
    ``self.key()`` consumption parity vs unpatched ``mk_mpnn_model`` for both
    fixed-seed and default ``seed=None`` calls.
  - Bounded per-method LRU JIT executable cache across 25 distinct protein
    lengths (``L = 36..60``) with clean eviction and post-eviction parity.
  - Gate 2 cache-key completeness and exact numerical parity across ``mask``,
    ``bias``, ``omit_AAs`` (``rm_aa``), ``tied_lengths`` (homooligomer),
    multi-chain + chain-break ``residue_idx`` jumps, explicit ``offset`` matrices,
    ``temperature``, ``batch`` size, model weight swaps, and negative/duplicate
    ``fix_pos`` edge cases.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import random
import threading
import unittest
from unittest.mock import patch

import haiku as hk
import jax
import jax.numpy as jnp
import numpy as np

from functions import af2_loss_patches, colabdesign_utils, mpnn_patches

ROOT = Path(__file__).resolve().parents[1]
UBQ_PDB = str(ROOT / "example" / "ubiquitin_1ubq.pdb")


def _np_state_equal(s1, s2) -> bool:
    return (
        s1[0] == s2[0]
        and np.array_equal(s1[1], s2[1])
        and s1[2:] == s2[2:]
    )


def _slice_ubq_inputs(base_inputs: dict, length: int) -> dict:
    """Slice real ubiquitin MPNN inputs to length ``length`` (<= 76)."""
    return {
        "X": np.array(base_inputs["X"][:length], copy=True),
        "mask": np.array(base_inputs["mask"][:length], copy=True),
        "S": np.array(base_inputs["S"][:length], copy=True),
        "residue_idx": np.array(base_inputs["residue_idx"][:length], copy=True),
        "chain_idx": np.zeros((length,), dtype=np.int64),
        "lengths": np.array([length], dtype=np.int64),
        "bias": np.zeros((length, 20), dtype=np.float64),
    }


def _make_dimer_inputs(base_inputs: dict, half_len: int = 30) -> dict:
    """Build a 2-chain symmetric homodimer input (2 * half_len) from ubiquitin coords."""
    X1 = np.array(base_inputs["X"][:half_len], copy=True)
    X2 = X1 + np.array([[[25.0, 0.0, 0.0]]], dtype=X1.dtype)
    mask1 = np.array(base_inputs["mask"][:half_len], copy=True)
    S1 = np.array(base_inputs["S"][:half_len], copy=True)
    res1 = np.arange(half_len, dtype=np.int32)
    res2 = np.arange(half_len, dtype=np.int32)
    L = 2 * half_len
    return {
        "X": np.concatenate([X1, X2], axis=0),
        "mask": np.concatenate([mask1, mask1], axis=0),
        "S": np.concatenate([S1, S1], axis=0),
        "residue_idx": np.concatenate([res1, res2], axis=0),
        "chain_idx": np.concatenate([np.zeros(half_len, dtype=np.int64), np.ones(half_len, dtype=np.int64)]),
        "lengths": np.array([half_len, half_len], dtype=np.int64),
        "bias": np.zeros((L, 20), dtype=np.float64),
    }


class TestLaneA3MpnnPatches(unittest.TestCase):
    def setUp(self):
        self._mpnn_snap = mpnn_patches.snapshot_mpnn_patch_state()
        if self._mpnn_snap.get("installed") and self._mpnn_snap.get("orig_setup") is not None:
            mpnn_patches.restore_mpnn_patch_state({
                "setup": self._mpnn_snap["orig_setup"],
                "sample_parallel": self._mpnn_snap["orig_sample_parallel"],
                "score": self._mpnn_snap["orig_score"],
                "installed": None,
                "orig_setup": None,
                "orig_sample_parallel": None,
                "orig_score": None,
            })

    def tearDown(self):
        mpnn_patches.restore_mpnn_patch_state(self._mpnn_snap)

    def test_exact_haiku_encoder_rng_count_is_13(self):
        """Verify live Haiku next_rng_key() count in stock ProteinMPNN matches constant 13."""
        from colabdesign.mpnn import mk_mpnn_model

        stock_model = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        stock_model.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5")
        inp = jax.tree_util.tree_map(jnp.asarray, dict(stock_model._inputs))
        length = inp["X"].shape[0]
        inp["decoding_order"] = jnp.arange(length)[:, None]
        inp["S"] = jax.nn.one_hot(inp["S"], 21)
        inp["bias"] = jnp.pad(inp["bias"], [[0, 0], [0, 1]])

        stock_keys: list[np.ndarray] = []
        orig_next = hk.next_rng_key

        def _capture_stock():
            k = orig_next()
            stock_keys.append(np.asarray(k))
            return k

        with patch.object(hk, "next_rng_key", side_effect=_capture_stock):
            stock_model._model.sample(stock_model._model.params, jax.random.PRNGKey(42), dict(inp))

        # 1 (ProteinFeatures) + 3 * 4 (EncLayer) = 13 encoder keys,
        # 3 * 2 (DecLayer) = 6 decoder keys, 1 (sample()) = 20 total keys.
        self.assertEqual(mpnn_patches.mpnn_encoder_rng_advance_count(3), 13)
        self.assertEqual(len(stock_keys), 20)

        encode_apply, decode_apply, advances = mpnn_patches._build_hoisted_mpnn_transforms(
            stock_model._model.config
        )
        self.assertEqual(advances, 13)
        encoded = encode_apply(stock_model._model.params, jax.random.PRNGKey(0), dict(inp))

        hoisted_keys: list[np.ndarray] = []

        def _capture_hoisted():
            k = orig_next()
            hoisted_keys.append(np.asarray(k))
            return k

        with patch.object(hk, "next_rng_key", side_effect=_capture_hoisted):
            decode_apply(stock_model._model.params, jax.random.PRNGKey(42), dict(inp), encoded)

        self.assertEqual(len(hoisted_keys), len(stock_keys))
        for idx, (sk, hk_val) in enumerate(zip(stock_keys, hoisted_keys)):
            np.testing.assert_array_equal(
                hk_val, sk, err_msg=f"Haiku RNG key mismatch at draw index {idx}"
            )

    def test_global_rng_and_model_key_stream_parity_fixed_and_default_seed(self):
        """Verify identical np.random.get_state(), random.getstate(), and self.key() vs stock."""
        from colabdesign.mpnn import mk_mpnn_model

        def _run_sequence(*, patched: bool, init_seed):
            snap = mpnn_patches.snapshot_mpnn_patch_state()
            np_seed_calls: list[object] = []
            py_randint_calls: list[tuple[int, int]] = []
            orig_np_seed = np.random.seed
            orig_py_randint = random.randint

            def _record_np_seed(seed=None):
                np_seed_calls.append(seed)
                # Keep OS entropy deterministic only when tracing seed=None parity.
                return orig_np_seed(9001 if seed is None else seed)

            def _record_py_randint(a, b):
                py_randint_calls.append((a, b))
                return orig_py_randint(a, b)

            try:
                if patched:
                    mpnn_patches.install_mpnn_hooks()
                orig_np_seed(202604)
                random.seed(202604)
                with patch.object(np.random, "seed", side_effect=_record_np_seed), \
                     patch.object(random, "randint", side_effect=_record_py_randint):
                    m = mk_mpnn_model(
                        backbone_noise=0.0,
                        dropout=0.0,
                        model_name="v_48_020",
                        weights="original",
                        seed=init_seed,
                    )
                    np_after_init = np.random.get_state()
                    py_after_init = random.getstate()

                    if patched:
                        mpnn_patches.prepare_mpnn_inputs(
                            m, pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5", rm_aa="C"
                        )
                    else:
                        m.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5", rm_aa="C")

                    # Default self.key() consumption in sample_parallel, sample, score, unconditional
                    o_par = m.sample_parallel(batch=3, temperature=0.1)
                    o_par_explicit = m.sample_parallel(
                        batch=2, temperature=0.1, key=jax.random.PRNGKey(99)
                    )
                    o_samp = m.sample(num=1, batch=2, temperature=0.1)
                    o_score = m.score()
                    o_uncond = m.get_unconditional_logits()

                    np_before_reseed = np.random.get_state()
                    py_before_reseed = random.getstate()
                    # Zero global np.random / random draws during prep_inputs/sample_parallel/sample/score!
                    self.assertTrue(_np_state_equal(np_after_init, np_before_reseed))
                    self.assertEqual(py_after_init, py_before_reseed)

                    # Simulate cached model reuse reseed path (mpnn_model.set_seed(None))
                    m.set_seed(None)
                    if patched:
                        mpnn_patches.prepare_mpnn_inputs(
                            m, pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-11", rm_aa="C"
                        )
                    else:
                        m.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-11", rm_aa="C")
                    o_reuse = m.sample_parallel(batch=2, temperature=0.1)

                    return {
                        "np_seed_calls": np_seed_calls,
                        "py_randint_calls": py_randint_calls,
                        "np_end": np.random.get_state(),
                        "py_end": random.getstate(),
                        "next_key": np.asarray(m.key()),
                        "o_par": o_par,
                        "o_par_explicit": o_par_explicit,
                        "o_samp": o_samp,
                        "o_score": o_score,
                        "o_uncond": o_uncond,
                        "o_reuse": o_reuse,
                    }
            finally:
                mpnn_patches.restore_mpnn_patch_state(snap)

        for init_seed in (42, None):
            with self.subTest(init_seed=init_seed):
                ref = _run_sequence(patched=False, init_seed=init_seed)
                got = _run_sequence(patched=True, init_seed=init_seed)

                self.assertEqual(got["np_seed_calls"], ref["np_seed_calls"])
                self.assertEqual(got["py_randint_calls"], ref["py_randint_calls"])
                self.assertTrue(_np_state_equal(got["np_end"], ref["np_end"]))
                self.assertEqual(got["py_end"], ref["py_end"])
                np.testing.assert_array_equal(got["next_key"], ref["next_key"])

                for field in ("o_par", "o_par_explicit", "o_samp", "o_reuse"):
                    np.testing.assert_array_equal(got[field]["seq"], ref[field]["seq"])
                    np.testing.assert_array_equal(got[field]["S"], ref[field]["S"])
                    np.testing.assert_array_equal(
                        got[field]["decoding_order"], ref[field]["decoding_order"]
                    )
                    np.testing.assert_allclose(
                        got[field]["score"], ref[field]["score"], rtol=0.0, atol=1e-6
                    )
                np.testing.assert_allclose(
                    got["o_score"]["logits"], ref["o_score"]["logits"], rtol=1e-5, atol=1e-5
                )
                np.testing.assert_allclose(
                    got["o_uncond"], ref["o_uncond"], rtol=1e-5, atol=1e-5
                )

    def test_static_fix_mask_zero_extra_recompiles_and_bit_identical_parity(self):
        """Verify K=5 vs K=11 vs K=0 triggers 0 extra JIT recompiles and bit-exact parity."""
        from colabdesign.mpnn import mk_mpnn_model

        test_keys = [jax.random.PRNGKey(seed) for seed in (0, 7, 42, 1337)]
        fix_cases = [
            ("k5", "A1-5", 5),
            ("k11", "A1-11", 11),
            ("k0", None, 0),
        ]
        modes = [
            (0.0, 0.0, True),
            (0.1, 0.0, False),
            (0.0, 0.1, False),
        ]

        # 1. Capture stock ColabDesign ground truth for hoisted & fallback configs
        stock_refs: dict[tuple[float, float, str, int], dict] = {}
        for noise, drop, _ in modes:
            stock = mk_mpnn_model(backbone_noise=noise, dropout=drop)
            for label, fix_pos, expected_k in fix_cases:
                stock.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos=fix_pos, rm_aa="C")
                if expected_k > 0:
                    self.assertEqual(int(stock._inputs["fix_pos"].shape[0]), expected_k)
                else:
                    self.assertNotIn("fix_pos", stock._inputs)
                for key_idx, key in enumerate(test_keys):
                    stock_refs[(noise, drop, label, key_idx)] = stock.sample_parallel(
                        batch=4, temperature=0.1, key=key
                    )

        # 2. Install hooks (and verify strict idempotence)
        self.assertTrue(mpnn_patches.install_mpnn_hooks())
        fn_setup_1 = mk_mpnn_model._setup
        fn_sample_1 = mk_mpnn_model.sample_parallel
        self.assertTrue(mpnn_patches.install_mpnn_hooks())
        self.assertIs(mk_mpnn_model._setup, fn_setup_1)
        self.assertIs(mk_mpnn_model.sample_parallel, fn_sample_1)

        # 3. Verify hoisted (noise=0, drop=0) AND fallback (noise=0.1; drop=0.1)
        for noise, drop, expect_hoisted in modes:
            with self.subTest(backbone_noise=noise, dropout=drop, expect_hoisted=expect_hoisted):
                patched = mk_mpnn_model(backbone_noise=noise, dropout=drop)
                self.assertEqual(patched._fbc_mpnn_encoder_hoisted, expect_hoisted)
                if expect_hoisted:
                    self.assertEqual(patched._fbc_mpnn_encoder_rng_advances, 13)

                for label, fix_pos, expected_k in fix_cases:
                    mpnn_patches.prepare_mpnn_inputs(
                        patched,
                        pdb_filename=UBQ_PDB,
                        chain="A",
                        fix_pos=fix_pos,
                        rm_aa="C",
                    )
                    if expected_k > 0:
                        self.assertIn("fix_pos", patched._inputs)
                        self.assertEqual(int(patched._inputs["fix_pos"].shape[0]), expected_k)
                    else:
                        self.assertNotIn("fix_pos", patched._inputs)

                    for key_idx, key in enumerate(test_keys):
                        out = patched.sample_parallel(batch=4, temperature=0.1, key=key)
                        ref = stock_refs[(noise, drop, label, key_idx)]

                        np.testing.assert_array_equal(out["seq"], ref["seq"])
                        np.testing.assert_array_equal(out["S"], ref["S"])
                        np.testing.assert_array_equal(out["decoding_order"], ref["decoding_order"])
                        np.testing.assert_allclose(out["score"], ref["score"], rtol=0.0, atol=1e-6)
                        np.testing.assert_allclose(out["seqid"], ref["seqid"], rtol=0.0, atol=1e-6)
                        np.testing.assert_allclose(out["logits"], ref["logits"], rtol=1e-5, atol=1e-5)

                        self.assertNotIn("fix_mask", patched._inputs)
                        if expected_k > 0:
                            self.assertIn("fix_pos", patched._inputs)

                    self.assertEqual(patched._sample_parallel._cache_size(), 1)
                    self.assertEqual(patched._sample_parallel.misses, 1)

    def test_bounded_lru_cache_across_25_distinct_lengths_and_eviction_correctness(self):
        """Verify per-method LRU cache stays bounded across 25 lengths and evicts cleanly."""
        from colabdesign.mpnn import mk_mpnn_model

        # Default cap sanity check
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("FREEBINDCRAFT_MPNN_JIT_CACHE_MAX_SIZE", None)
            self.assertEqual(
                mpnn_patches.mpnn_jit_cache_max_size(),
                mpnn_patches.DEFAULT_MPNN_JIT_CACHE_MAX_SIZE,
            )

        # Reference stock output for L=36 (evicted), L=55 & L=59 (surviving non-MRU), and L=60 (MRU)
        stock = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        stock.prep_inputs(pdb_filename=UBQ_PDB, chain="A")
        base_inputs = dict(stock._inputs)
        key = jax.random.PRNGKey(314)

        ref_by_len: dict[int, dict] = {}
        for L in (36, 55, 59, 60):
            stock._inputs = _slice_ubq_inputs(base_inputs, L)
            stock._lengths = [L]
            stock._len = L
            stock._tied_lengths = False
            ref_by_len[L] = stock.sample_parallel(batch=2, temperature=0.1, key=key)

        unrelated_fn = jax.jit(lambda x: x * 2.0 + 1.0)
        _ = unrelated_fn(jnp.ones((4,), dtype=jnp.float32))

        self.assertTrue(mpnn_patches.install_mpnn_hooks())
        max_entries = 6
        with patch.dict(
            os.environ, {"FREEBINDCRAFT_MPNN_JIT_CACHE_MAX_SIZE": str(max_entries)}, clear=False
        ):
            patched = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
            self.assertEqual(patched._sample_parallel.max_size, max_entries)

            lengths = list(range(36, 61))  # 25 distinct lengths
            self.assertEqual(len(lengths), 25)
            for idx, L in enumerate(lengths, start=1):
                patched._inputs = _slice_ubq_inputs(base_inputs, L)
                patched._lengths = [L]
                patched._len = L
                patched._tied_lengths = False
                out = patched.sample_parallel(batch=2, temperature=0.1, key=key)
                self.assertEqual(len(out["seq"][0]), L)
                self.assertLessEqual(patched._sample_parallel._cache_size(), max_entries)
                if L in ref_by_len:
                    np.testing.assert_array_equal(out["seq"], ref_by_len[L]["seq"])
                    np.testing.assert_array_equal(out["S"], ref_by_len[L]["S"])

            self.assertEqual(patched._sample_parallel._cache_size(), max_entries)
            self.assertEqual(patched._sample_parallel.misses, 25)
            self.assertEqual(patched._sample_parallel.evictions, 25 - max_entries)
            self.assertEqual(patched._sample_parallel.hits, 0)

            # Surviving NON-MRU lengths (L=55, L=59), MRU (L=60), AND unrelated jax.jit
            # must execute under jax.no_tracing() with ZERO retracing after 19 evictions!
            with jax.no_tracing():
                for L in (55, 59, 60):
                    patched._inputs = _slice_ubq_inputs(base_inputs, L)
                    patched._lengths = [L]
                    patched._len = L
                    out_hit = patched.sample_parallel(batch=2, temperature=0.1, key=key)
                    np.testing.assert_array_equal(out_hit["seq"], ref_by_len[L]["seq"])
                    np.testing.assert_array_equal(out_hit["S"], ref_by_len[L]["S"])
                np.testing.assert_allclose(
                    np.asarray(unrelated_fn(jnp.ones((4,), dtype=jnp.float32))),
                    np.full((4,), 3.0, dtype=np.float32),
                )

            self.assertEqual(patched._sample_parallel.hits, 3)
            self.assertEqual(patched._sample_parallel.misses, 25)

            # Evicted length (L=36) recompiles cleanly, stays bounded, and matches stock bit-for-bit
            patched._inputs = _slice_ubq_inputs(base_inputs, 36)
            patched._lengths = [36]
            patched._len = 36
            out_evicted = patched.sample_parallel(batch=2, temperature=0.1, key=key)
            self.assertEqual(patched._sample_parallel._cache_size(), max_entries)
            self.assertEqual(patched._sample_parallel.misses, 26)
            self.assertEqual(patched._sample_parallel.evictions, 25 - max_entries + 1)
            np.testing.assert_array_equal(out_evicted["seq"], ref_by_len[36]["seq"])
            np.testing.assert_array_equal(out_evicted["S"], ref_by_len[36]["S"])

            # Even after evicting L=56 (the oldest remaining slot), L=59 and L=60 STILL do not retrace
            with jax.no_tracing():
                for L in (59, 60):
                    patched._inputs = _slice_ubq_inputs(base_inputs, L)
                    patched._lengths = [L]
                    patched._len = L
                    out_hit2 = patched.sample_parallel(batch=2, temperature=0.1, key=key)
                    np.testing.assert_array_equal(out_hit2["seq"], ref_by_len[L]["seq"])

            # Explicit clear_cache() empties the LRU cleanly
            patched._sample_parallel.clear_cache()
            self.assertEqual(patched._sample_parallel._cache_size(), 0)

    def test_gate2_invalidation_and_parity_mask_bias_omit_tied_chainbreak_offset_temp_batch_weights(self):
        """Verify cache key completeness and bit-identical parity across all Gate 2 input axes."""
        from colabdesign.mpnn import mk_mpnn_model

        key = jax.random.PRNGKey(2026)

        # Build stock reference models BEFORE installing hooks
        stock_020 = mk_mpnn_model(backbone_noise=0.0, dropout=0.0, model_name="v_48_020")
        stock_002 = mk_mpnn_model(backbone_noise=0.0, dropout=0.0, model_name="v_48_002")
        stock_020.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5", rm_aa="C")
        ubq_base = dict(stock_020._inputs)
        L_ubq = int(ubq_base["X"].shape[0])

        def _run_stock(model, inputs, *, lengths, tied=False, batch=3, temp=0.1):
            model._inputs = {k: np.array(v, copy=True) for k, v in inputs.items()}
            model._lengths = list(lengths)
            model._len = lengths[0] if tied else sum(lengths)
            model._tied_lengths = tied
            return model.sample_parallel(batch=batch, temperature=temp, key=key)

        # Prepare test scenarios
        # 1. Baseline UBQ (L=76, rm_aa="C", fix_pos=0..4)
        inp_base = {k: np.array(v, copy=True) for k, v in ubq_base.items()}
        ref_base = _run_stock(stock_020, inp_base, lengths=[L_ubq])

        # 2. Partial coordinate mask change (zero out residues 15:25)
        inp_masked = {k: np.array(v, copy=True) for k, v in inp_base.items()}
        inp_masked["mask"][15:25] = 0.0
        ref_masked = _run_stock(stock_020, inp_masked, lengths=[L_ubq])

        # 3. Different omit_AAs + custom per-residue bias
        stock_020.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5", rm_aa="C,W,Y,M")
        inp_bias = {k: np.array(v, copy=True) for k, v in stock_020._inputs.items()}
        inp_bias["bias"][10:20, 0] += 3.5  # strong Ala preference on 10..19
        ref_bias = _run_stock(stock_020, inp_bias, lengths=[L_ubq])

        # 4. Multi-chain + chain-break residue_idx jump at L=76 (two chains 38 + 38)
        inp_multichain = {k: np.array(v, copy=True) for k, v in inp_base.items()}
        inp_multichain["chain_idx"] = np.concatenate(
            [np.zeros(38, dtype=np.int64), np.ones(L_ubq - 38, dtype=np.int64)]
        )
        inp_multichain["lengths"] = np.array([38, L_ubq - 38], dtype=np.int64)
        inp_multichain["residue_idx"] = np.concatenate(
            [np.arange(38, dtype=np.int32), np.arange(38, dtype=np.int32) + 200]
        )
        ref_multichain = _run_stock(stock_020, inp_multichain, lengths=[38, L_ubq - 38])

        # 5. Chain-break shift in residue_idx (same 2-chain shape, different jump +500)
        inp_chainbreak2 = {k: np.array(v, copy=True) for k, v in inp_multichain.items()}
        inp_chainbreak2["residue_idx"][20:38] += 500
        ref_chainbreak2 = _run_stock(stock_020, inp_chainbreak2, lengths=[38, L_ubq - 38])

        # 6. Explicit custom offset matrix (added, then modified)
        inp_offset_a = {k: np.array(v, copy=True) for k, v in inp_base.items()}
        idx = np.arange(L_ubq, dtype=np.int32)
        inp_offset_a["offset"] = (idx[:, None] - idx[None, :])
        ref_offset_a = _run_stock(stock_020, inp_offset_a, lengths=[L_ubq])

        inp_offset_b = {k: np.array(v, copy=True) for k, v in inp_base.items()}
        inp_offset_b["offset"] = np.clip(idx[:, None] - idx[None, :], -8, 8)
        ref_offset_b = _run_stock(stock_020, inp_offset_b, lengths=[L_ubq])

        # 7. Tied homooligomer (2x30 = 60, tied_lengths=True vs False)
        inp_dimer = _make_dimer_inputs(ubq_base, half_len=30)
        inp_dimer["fix_pos"] = np.array([0, 1, 2, 30, 31, 32], dtype=np.int64)
        inp_dimer["bias"][inp_dimer["fix_pos"]] = (
            1e7 * np.eye(21)[inp_dimer["S"]][inp_dimer["fix_pos"], :20]
        )
        ref_dimer_tied = _run_stock(stock_020, inp_dimer, lengths=[30, 30], tied=True)
        ref_dimer_untied = _run_stock(stock_020, inp_dimer, lengths=[30, 30], tied=False)

        # 8. Temperature change (1.0) & batch size change (batch=5)
        ref_temp = _run_stock(stock_020, inp_base, lengths=[L_ubq], temp=1.0)
        ref_batch5 = _run_stock(stock_020, inp_base, lengths=[L_ubq], batch=5)

        # 9. Different model weights (v_48_002)
        ref_002 = _run_stock(stock_002, inp_base, lengths=[L_ubq])

        # 10. Negative unique fix_pos and duplicate fix_pos fallback
        inp_neg_fix = {k: np.array(v, copy=True) for k, v in inp_base.items()}
        inp_neg_fix["fix_pos"] = np.array([-3, -2, -1], dtype=np.int64)
        ref_neg_fix = _run_stock(stock_020, inp_neg_fix, lengths=[L_ubq])

        inp_dup_fix = {k: np.array(v, copy=True) for k, v in inp_base.items()}
        inp_dup_fix["fix_pos"] = np.array([0, 0, 1], dtype=np.int64)
        ref_dup_fix = _run_stock(stock_020, inp_dup_fix, lengths=[L_ubq])

        # Now install hooks and run ALL scenarios through ONE patched mk_mpnn_model
        self.assertTrue(mpnn_patches.install_mpnn_hooks())
        with patch.dict(os.environ, {"FREEBINDCRAFT_MPNN_JIT_CACHE_MAX_SIZE": "16"}, clear=False):
            patched = mk_mpnn_model(backbone_noise=0.0, dropout=0.0, model_name="v_48_020")

        def _assert_matches(got, ref, label):
            np.testing.assert_array_equal(got["seq"], ref["seq"], err_msg=f"seq mismatch: {label}")
            np.testing.assert_array_equal(got["S"], ref["S"], err_msg=f"S mismatch: {label}")
            np.testing.assert_array_equal(
                got["decoding_order"], ref["decoding_order"], err_msg=f"order mismatch: {label}"
            )
            np.testing.assert_allclose(got["score"], ref["score"], rtol=0.0, atol=1e-6)
            np.testing.assert_allclose(got["logits"], ref["logits"], rtol=1e-5, atol=1e-5)

        # 1. Base -> miss #1
        got_base = _run_stock(patched, inp_base, lengths=[L_ubq])
        _assert_matches(got_base, ref_base, "base")
        misses_after_base = patched._sample_parallel.misses
        self.assertEqual(misses_after_base, 1)

        # 2. Mask change -> 0 extra compiles, outputs actually differ from base and match stock
        got_masked = _run_stock(patched, inp_masked, lengths=[L_ubq])
        _assert_matches(got_masked, ref_masked, "masked")
        self.assertEqual(patched._sample_parallel.misses, misses_after_base)
        self.assertFalse(np.array_equal(got_masked["seq"], got_base["seq"]))

        # 3. Bias + omit_AAs change -> 0 extra compiles, omitted AAs absent, exact parity
        got_bias = _run_stock(patched, inp_bias, lengths=[L_ubq])
        _assert_matches(got_bias, ref_bias, "bias+omit")
        self.assertEqual(patched._sample_parallel.misses, misses_after_base)
        for seq in got_bias["seq"]:
            # Unfixed tail must not contain omitted C/W/Y/M
            for aa in ("C", "W", "Y", "M"):
                self.assertNotIn(aa, seq[5:])

        # 4. Temperature change -> 0 extra compiles, outputs differ and match stock
        got_temp = _run_stock(patched, inp_base, lengths=[L_ubq], temp=1.0)
        _assert_matches(got_temp, ref_temp, "temp=1.0")
        self.assertEqual(patched._sample_parallel.misses, misses_after_base)
        self.assertFalse(np.array_equal(got_temp["seq"], got_base["seq"]))

        # 5. Negative unique fix_pos -> 0 extra compiles, exact parity
        got_neg_fix = _run_stock(patched, inp_neg_fix, lengths=[L_ubq])
        _assert_matches(got_neg_fix, ref_neg_fix, "neg_fix_pos")
        self.assertEqual(patched._sample_parallel.misses, misses_after_base)

        # 6. Swapping model weights on same instance -> 0 extra compiles, NO stale weights!
        orig_params = patched._model.params
        patched._model.params = stock_002._model.params
        got_002 = _run_stock(patched, inp_base, lengths=[L_ubq])
        _assert_matches(got_002, ref_002, "weight_swap_v_48_002")
        self.assertEqual(patched._sample_parallel.misses, misses_after_base)
        self.assertFalse(np.array_equal(got_002["seq"], got_base["seq"]))
        patched._model.params = orig_params

        # 7. Multi-chain (n_chains 1 -> 2) compiles cleanly; chain-break shift hits same entry!
        got_mc = _run_stock(patched, inp_multichain, lengths=[38, L_ubq - 38])
        _assert_matches(got_mc, ref_multichain, "multichain")
        misses_after_mc = patched._sample_parallel.misses
        self.assertEqual(misses_after_mc, misses_after_base + 1)

        got_cb2 = _run_stock(patched, inp_chainbreak2, lengths=[38, L_ubq - 38])
        _assert_matches(got_cb2, ref_chainbreak2, "chainbreak_shift")
        self.assertEqual(patched._sample_parallel.misses, misses_after_mc)
        self.assertFalse(np.array_equal(got_cb2["seq"], got_mc["seq"]))

        # 8. Explicit offset added (new cache key) then modified (0 extra compiles, values reflected!)
        got_off_a = _run_stock(patched, inp_offset_a, lengths=[L_ubq])
        _assert_matches(got_off_a, ref_offset_a, "offset_a")
        misses_after_off = patched._sample_parallel.misses
        self.assertEqual(misses_after_off, misses_after_mc + 1)

        got_off_b = _run_stock(patched, inp_offset_b, lengths=[L_ubq])
        _assert_matches(got_off_b, ref_offset_b, "offset_b")
        self.assertEqual(patched._sample_parallel.misses, misses_after_off)
        self.assertFalse(np.array_equal(got_off_b["seq"], got_off_a["seq"]))

        # 9. Tied homooligomer (tied=True vs tied=False -> distinct cache entries, exact parity)
        got_dimer_tied = _run_stock(patched, inp_dimer, lengths=[30, 30], tied=True)
        _assert_matches(got_dimer_tied, ref_dimer_tied, "dimer_tied")
        misses_after_tied = patched._sample_parallel.misses
        got_dimer_untied = _run_stock(patched, inp_dimer, lengths=[30, 30], tied=False)
        _assert_matches(got_dimer_untied, ref_dimer_untied, "dimer_untied")
        self.assertEqual(patched._sample_parallel.misses, misses_after_tied + 1)
        # Tied homooligomer produces identical sequence for chain 1 and chain 2
        np.testing.assert_array_equal(got_dimer_tied["S"][:, :30], got_dimer_tied["S"][:, 30:])

        # 10. Batch size change (3 -> 5) -> distinct cache entry, exact parity
        got_batch5 = _run_stock(patched, inp_base, lengths=[L_ubq], batch=5)
        _assert_matches(got_batch5, ref_batch5, "batch=5")

        # 11. Duplicate fix_pos indices -> safe dynamic fallback, exact parity
        got_dup_fix = _run_stock(patched, inp_dup_fix, lengths=[L_ubq])
        _assert_matches(got_dup_fix, ref_dup_fix, "dup_fix_pos")

    def test_hoisted_encoder_runs_once_per_batch_and_gates_on_noise_dropout_and_env(self):
        """Verify hoisted encoder executes once per batch (outside vmap) and honors all gates."""
        from colabdesign.mpnn import mk_mpnn_model

        self.assertTrue(mpnn_patches.install_mpnn_hooks())

        m_hoisted = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        self.assertTrue(m_hoisted._fbc_mpnn_encoder_hoisted)
        m_hoisted.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5")

        with patch.dict(os.environ, {"FREEBINDCRAFT_MPNN_HOIST_ENCODER": "0"}, clear=False):
            m_env_off = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
            self.assertFalse(m_env_off._fbc_mpnn_encoder_hoisted)

        m_drop = mk_mpnn_model(backbone_noise=0.0, dropout=0.1)
        self.assertFalse(m_drop._fbc_mpnn_encoder_hoisted)

        m_noisy = mk_mpnn_model(backbone_noise=0.1, dropout=0.0)
        self.assertFalse(m_noisy._fbc_mpnn_encoder_hoisted)
        m_noisy.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5")
        keys = jax.random.split(jax.random.PRNGKey(9), 6)
        jit_I = mpnn_patches._prepare_jit_inputs_with_static_fix_mask(m_hoisted._inputs)
        L = int(jit_I["X"].shape[0])

        def _find_approx_top_k_shapes(jaxpr_obj):
            jaxpr = getattr(jaxpr_obj, "jaxpr", jaxpr_obj)
            shapes = []
            for eqn in jaxpr.eqns:
                if "approx_top_k" in eqn.primitive.name:
                    shapes.append(tuple(eqn.invars[0].aval.shape))
                for v in eqn.params.values():
                    if hasattr(v, "jaxpr") and hasattr(v.jaxpr, "eqns"):
                        shapes.extend(_find_approx_top_k_shapes(v.jaxpr))
                    elif hasattr(v, "eqns"):
                        shapes.extend(_find_approx_top_k_shapes(v))
            return shapes

        hoisted_jaxpr = jax.make_jaxpr(
            lambda ks, inp: m_hoisted._sample_parallel(ks, inp, 0.1, False)
        )(keys, jit_I)
        noisy_jaxpr = jax.make_jaxpr(
            lambda ks, inp: m_noisy._sample_parallel(ks, inp, 0.1, False)
        )(keys, jit_I)

        self.assertEqual(_find_approx_top_k_shapes(hoisted_jaxpr), [(L, L)])
        self.assertEqual(_find_approx_top_k_shapes(noisy_jaxpr), [(6, L, L)])

        # Also confirm .lower() works cleanly through _BoundedJitCache without mutating LRU state
        lowered = m_hoisted._sample_parallel.lower(keys, jit_I, 0.1, False)
        self.assertIn("main", lowered.as_text())

    def test_preexisting_mpnn_instance_upgraded_via_prepare_mpnn_inputs_and_score_parity(self):
        """Verify pre-hook model upgrades cleanly via prepare_mpnn_inputs and rescore/score match."""
        from colabdesign.mpnn import mk_mpnn_model

        stock_ref = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        stock_ref.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5")
        ref_rescore = stock_ref.sample_parallel(
            batch=2, temperature=0.1, rescore=True, key=jax.random.PRNGKey(19)
        )
        ref_score = stock_ref.score(key=jax.random.PRNGKey(23))
        ref_uncond = stock_ref.get_unconditional_logits(key=jax.random.PRNGKey(29))

        upgraded = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        self.assertFalse(getattr(upgraded, "_fbc_mpnn_setup_applied", False))
        mpnn_patches.prepare_mpnn_inputs(upgraded, pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5")
        self.assertTrue(getattr(upgraded, "_fbc_mpnn_setup_applied", False))
        self.assertTrue(upgraded._fbc_mpnn_encoder_hoisted)

        got_rescore = upgraded.sample_parallel(
            batch=2, temperature=0.1, rescore=True, key=jax.random.PRNGKey(19)
        )
        got_score = upgraded.score(key=jax.random.PRNGKey(23))
        got_uncond = upgraded.get_unconditional_logits(key=jax.random.PRNGKey(29))
        np.testing.assert_array_equal(got_rescore["seq"], ref_rescore["seq"])
        np.testing.assert_allclose(got_rescore["score"], ref_rescore["score"], rtol=0.0, atol=1e-6)
        np.testing.assert_allclose(got_score["score"], ref_score["score"], rtol=0.0, atol=1e-6)
        np.testing.assert_allclose(got_score["logits"], ref_score["logits"], rtol=1e-5, atol=1e-5)
        np.testing.assert_allclose(got_uncond, ref_uncond, rtol=1e-5, atol=1e-5)

        # Switching fix_pos length on score() triggers 0 extra recompiles too
        mpnn_patches.prepare_mpnn_inputs(upgraded, pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-11")
        upgraded.score(key=jax.random.PRNGKey(23))
        self.assertEqual(upgraded._score._cache_size(), 2)  # 1 conditional + 1 ar_mask unconditional
        self.assertEqual(upgraded._score.misses, 2)

    def test_p0_1_preexisting_instance_upgraded_at_sample_parallel_and_score_entry(self):
        """Installing hooks between identical calls on a pre-hook model preserves exact parity."""
        from colabdesign.mpnn import mk_mpnn_model

        key_sp = jax.random.PRNGKey(42)
        key_sc = jax.random.PRNGKey(43)

        # Two instances created and prepped via stock prep_inputs() BEFORE install_mpnn_hooks()
        m_sp = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        m_sp.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-10", rm_aa="C")
        before_sp = m_sp.sample_parallel(batch=2, temperature=0.1, key=key_sp)
        before_sc = m_sp.score(key=key_sc)

        m_sc_only = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        m_sc_only.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-10", rm_aa="C")

        # Install hooks BETWEEN identical calls without touching prepare_mpnn_inputs()
        self.assertTrue(mpnn_patches.install_mpnn_hooks())
        self.assertFalse(getattr(m_sp, "_fbc_mpnn_setup_applied", False))
        self.assertFalse(getattr(m_sc_only, "_fbc_mpnn_setup_applied", False))

        after_sp = m_sp.sample_parallel(batch=2, temperature=0.1, key=key_sp)
        self.assertTrue(getattr(m_sp, "_fbc_mpnn_setup_applied", False))
        np.testing.assert_array_equal(after_sp["decoding_order"], before_sp["decoding_order"])
        np.testing.assert_array_equal(after_sp["seq"], before_sp["seq"])
        np.testing.assert_array_equal(after_sp["S"], before_sp["S"])
        np.testing.assert_array_equal(after_sp["score"], before_sp["score"])
        np.testing.assert_array_equal(after_sp["seqid"], before_sp["seqid"])
        np.testing.assert_array_equal(after_sp["logits"], before_sp["logits"])
        # Verify fixed positions 0..9 are decoded strictly first on every batch element
        for b in range(2):
            self.assertEqual(set(after_sp["decoding_order"][b, :10, 0].tolist()), set(range(10)))

        # Direct score() on a pre-hook instance also upgrades cleanly before dispatching fix_mask
        after_sc = m_sc_only.score(key=key_sc)
        self.assertTrue(getattr(m_sc_only, "_fbc_mpnn_setup_applied", False))
        np.testing.assert_array_equal(after_sc["decoding_order"], before_sc["decoding_order"])
        np.testing.assert_array_equal(after_sc["score"], before_sc["score"])
        np.testing.assert_array_equal(after_sc["logits"], before_sc["logits"])

    def test_p0_2_clear_mem_deleted_device_params_recovery(self):
        """Verify clear_mem() deleting live JAX arrays never breaks cached _get_device_params."""
        from colabdesign.mpnn import mk_mpnn_model

        self.assertTrue(mpnn_patches.install_mpnn_hooks())
        m = mk_mpnn_model(backbone_noise=0.0, dropout=0.0, seed=42)
        m.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5", rm_aa="C")

        out1 = m.sample_parallel(batch=2, temperature=0.1, key=jax.random.PRNGKey(7))
        self.assertIsNotNone(getattr(m, "_fbc_device_params_cache", None))

        # Delete every live JAX array (exact clear_mem() behavior in FreeBindCraft)
        colabdesign_utils.clear_mem()
        m.set_seed(42)

        # Subsequent calls must detect deleted leaves, re-place params cleanly, and match bit-for-bit
        out2 = m.sample_parallel(batch=2, temperature=0.1, key=jax.random.PRNGKey(7))
        np.testing.assert_array_equal(out2["seq"], out1["seq"])
        np.testing.assert_array_equal(out2["S"], out1["S"])
        np.testing.assert_array_equal(out2["decoding_order"], out1["decoding_order"])
        np.testing.assert_array_equal(out2["score"], out1["score"])
        np.testing.assert_array_equal(out2["logits"], out1["logits"])

        # Default model key call after set_seed(42) also works cleanly
        out3 = m.sample_parallel(batch=2, temperature=0.1)
        self.assertEqual(len(out3["seq"]), 2)

    def test_p1_2_make_jaxpr_on_fresh_model_never_caches_tracers(self):
        """Verify jax.make_jaxpr() on a fresh model does not poison subsequent sample_parallel()."""
        from colabdesign.mpnn import mk_mpnn_model

        stock = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        stock.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5")
        ref = stock.sample_parallel(batch=2, temperature=0.1, key=jax.random.PRNGKey(11))

        self.assertTrue(mpnn_patches.install_mpnn_hooks())
        fresh = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        fresh.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5")
        keys = jax.random.split(jax.random.PRNGKey(11), 2)
        jit_I = mpnn_patches._prepare_jit_inputs_with_static_fix_mask(fresh._inputs)

        # Trace BEFORE any concrete execution on `fresh`
        _ = jax.make_jaxpr(lambda ks, inp: fresh._sample_parallel(ks, inp, 0.1, False))(keys, jit_I)
        self.assertIsNone(fresh._fbc_device_params_cache)

        # Concrete public call immediately afterwards must NOT raise UnexpectedTracerError
        got = fresh.sample_parallel(batch=2, temperature=0.1, key=jax.random.PRNGKey(11))
        np.testing.assert_array_equal(got["seq"], ref["seq"])
        np.testing.assert_array_equal(got["S"], ref["S"])
        np.testing.assert_array_equal(got["decoding_order"], ref["decoding_order"])
        np.testing.assert_array_equal(got["logits"], ref["logits"])
        self.assertIsNotNone(fresh._fbc_device_params_cache)

        # Tracing AFTER concrete execution and running concretely again also succeeds
        _ = jax.make_jaxpr(lambda ks, inp: fresh._sample_parallel(ks, inp, 0.1, False))(keys, jit_I)
        got2 = fresh.sample_parallel(batch=2, temperature=0.1, key=jax.random.PRNGKey(11))
        np.testing.assert_array_equal(got2["seq"], ref["seq"])

    def test_p1_3_inplace_weight_edit_default_device_augment_eps_weak_strong_and_x64(self):
        """Verify in-place weight edits, default_device switch, augment_eps mutation, weak/strong scalars, x64."""
        from colabdesign.mpnn import mk_mpnn_model

        key = jax.random.PRNGKey(77)

        # Stock references BEFORE hooks
        stock_base = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        stock_base.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5")
        ref_base = stock_base.sample_parallel(batch=2, temperature=0.1, key=key)

        # Stock reference for post-construction augment_eps mutation (before first sample!)
        stock_mut_aug = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        stock_mut_aug.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5")
        stock_mut_aug._model.config["augment_eps"] = 0.2
        ref_mut_aug = stock_mut_aug.sample_parallel(batch=2, temperature=0.1, key=key)

        # Stock reference for in-place weight edit
        stock_edited = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        stock_edited.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5")
        stock_edited._model.params["protein_mpnn/~/W_out"]["b"][0] += 8.0
        ref_edited = stock_edited.sample_parallel(batch=2, temperature=0.1, key=key)

        self.assertTrue(mpnn_patches.install_mpnn_hooks())

        # 1. Post-construction augment_eps mutation BEFORE first sampling must disable hoisting & match stock
        m_aug = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        m_aug.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5")
        m_aug._model.config["augment_eps"] = 0.2
        got_mut_aug = m_aug.sample_parallel(batch=2, temperature=0.1, key=key)
        self.assertFalse(m_aug._fbc_mpnn_encoder_hoisted)
        np.testing.assert_array_equal(got_mut_aug["seq"], ref_mut_aug["seq"])
        np.testing.assert_array_equal(got_mut_aug["S"], ref_mut_aug["S"])
        np.testing.assert_array_equal(got_mut_aug["logits"], ref_mut_aug["logits"])
        self.assertFalse(np.array_equal(got_mut_aug["seq"], ref_base["seq"]))

        # 2. In-place NumPy weight edit (same object id!) invalidates dev_params immediately via CRC32
        m = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        m.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5")
        got_base = m.sample_parallel(batch=2, temperature=0.1, key=key)
        np.testing.assert_array_equal(got_base["seq"], ref_base["seq"])
        misses_before_edit = m._sample_parallel.misses

        m._model.params["protein_mpnn/~/W_out"]["b"][0] += 8.0
        got_edited = m.sample_parallel(batch=2, temperature=0.1, key=key)
        np.testing.assert_array_equal(got_edited["seq"], ref_edited["seq"])
        np.testing.assert_array_equal(got_edited["logits"], ref_edited["logits"])
        self.assertFalse(np.array_equal(got_edited["seq"], got_base["seq"]))
        self.assertEqual(m._sample_parallel.misses, misses_before_edit)  # 0 recompiles!

        # Restore original weights for subsequent checks
        m._model.params["protein_mpnn/~/W_out"]["b"][0] -= 8.0

        # 3. Weak vs strong scalar temperature get distinct outer LRU entries (each inner jit cache_size == 1)
        m._sample_parallel.clear_cache()
        _ = m.sample_parallel(batch=2, temperature=0.1, key=key)
        _ = m.sample_parallel(batch=2, temperature=jnp.array(0.1), key=key)
        _ = m.sample_parallel(batch=2, temperature=jnp.float32(0.1), key=key)
        self.assertEqual(m._sample_parallel._cache_size(), 3)
        for inner_jit in m._sample_parallel._entries.values():
            self.assertEqual(inner_jit._cache_size(), 1)

        # 4. Active target device switching via with jax.default_device(cpu_dev):
        try:
            cpu_devs = jax.devices("cpu")
        except RuntimeError:
            cpu_devs = []
        primary_dev = jax.devices()[0]
        if cpu_devs:
            cpu_dev = cpu_devs[0]
            with jax.default_device(cpu_dev):
                got_cpu = m.sample_parallel(batch=2, temperature=0.1, key=jax.random.PRNGKey(77))
                cached_cpu_devs = jax.tree_util.tree_leaves(m._fbc_device_params_cache[1])[0].devices()
                self.assertTrue(all(d.platform == "cpu" for d in cached_cpu_devs))
                np.testing.assert_array_equal(got_cpu["seq"], ref_base["seq"])
            with jax.default_device(primary_dev):
                got_primary = m.sample_parallel(batch=2, temperature=0.1, key=jax.random.PRNGKey(77))
                cached_prim_devs = jax.tree_util.tree_leaves(m._fbc_device_params_cache[1])[0].devices()
                self.assertTrue(all(d.platform == primary_dev.platform for d in cached_prim_devs))
                np.testing.assert_array_equal(got_primary["seq"], ref_base["seq"])

        # 5. Cache key includes x64 flag cleanly
        _, _, x64_before = mpnn_patches._resolve_target_device(jax)
        with jax.enable_x64():
            _, _, x64_on = mpnn_patches._resolve_target_device(jax)
            self.assertTrue(x64_on)
        _, _, x64_after = mpnn_patches._resolve_target_device(jax)
        self.assertEqual(x64_before, x64_after)

    def test_p2_1_explicit_fix_mask_and_combined_fix_pos_host_score_parity(self):
        """Verify explicit fix_mask (alone or combined with fix_pos) gives exact host scores."""
        from colabdesign.mpnn import mk_mpnn_model

        key = jax.random.PRNGKey(42)
        self.assertTrue(mpnn_patches.install_mpnn_hooks())

        m = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        m.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5", rm_aa="C")
        ref_sp = m.sample_parallel(batch=2, temperature=0.1, key=key)
        ref_sc = m.score(key=key)

        L = int(m._inputs["X"].shape[0])
        full_mask = np.zeros((L,), dtype=np.bool_)
        full_mask[:5] = True

        # Case 1: explicit fix_mask ONLY (no fix_pos) -> identical sequences AND identical host score!
        m_mask = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        m_mask.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5", rm_aa="C")
        m_mask._inputs.pop("fix_pos")
        got_mask_sp = m_mask.sample_parallel(batch=2, temperature=0.1, key=key, fix_mask=full_mask)
        got_mask_sc = m_mask.score(key=key, fix_mask=full_mask)
        np.testing.assert_array_equal(got_mask_sp["seq"], ref_sp["seq"])
        np.testing.assert_array_equal(got_mask_sp["decoding_order"], ref_sp["decoding_order"])
        np.testing.assert_array_equal(got_mask_sp["score"], ref_sp["score"])
        np.testing.assert_array_equal(got_mask_sp["seqid"], ref_sp["seqid"])
        np.testing.assert_array_equal(got_mask_sc["score"], ref_sc["score"])

        # Case 2: BOTH fix_pos=[0, 1, 2] AND fix_mask=[3, 4] -> union [0..4] in decoder AND scorer!
        m_both = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        m_both.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5", rm_aa="C")
        m_both._inputs["fix_pos"] = np.array([0, 1, 2], dtype=np.int64)
        extra_mask = np.zeros((L,), dtype=np.bool_)
        extra_mask[3:5] = True
        got_both_sp = m_both.sample_parallel(batch=2, temperature=0.1, key=key, fix_mask=extra_mask)
        got_both_sc = m_both.score(key=key, fix_mask=extra_mask)
        np.testing.assert_array_equal(got_both_sp["seq"], ref_sp["seq"])
        np.testing.assert_array_equal(got_both_sp["decoding_order"], ref_sp["decoding_order"])
        np.testing.assert_array_equal(got_both_sp["score"], ref_sp["score"])
        np.testing.assert_array_equal(got_both_sp["seqid"], ref_sp["seqid"])
        np.testing.assert_array_equal(got_both_sc["score"], ref_sc["score"])

        # Case 3: score(seq=<71-res>, fix_mask=<5 True of 76>) places seq cleanly & matches fix_pos
        short_seq = "A" * (L - 5)
        ref_short_sc = m.score(seq=short_seq, key=key)
        got_mask_short_sc = m_mask.score(seq=short_seq, key=key, fix_mask=full_mask)
        np.testing.assert_array_equal(got_mask_short_sc["S"], ref_short_sc["S"])
        np.testing.assert_array_equal(got_mask_short_sc["decoding_order"], ref_short_sc["decoding_order"])
        np.testing.assert_array_equal(got_mask_short_sc["score"], ref_short_sc["score"])
        np.testing.assert_array_equal(got_mask_short_sc["seqid"], ref_short_sc["seqid"])
        np.testing.assert_array_equal(got_mask_short_sc["logits"], ref_short_sc["logits"])

        # Case 4: overlapping fix_mask + duplicate fix_pos (and STATIC_FIX_MASK=0) NEVER double-shifts
        dup_pos = np.array([0, 0, 1, 2, 3, 4], dtype=np.int64)
        dup_pos_plus_10 = np.array([0, 0, 1, 2, 3, 4, 10], dtype=np.int64)
        overlap_mask = np.zeros((L,), dtype=np.bool_)
        overlap_mask[[1, 3]] = True
        overlap_plus_10 = overlap_mask.copy()
        overlap_plus_10[10] = True

        m_dup = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        m_dup.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5", rm_aa="C")
        m_dup._inputs["fix_pos"] = dup_pos
        ref_dup_sp = m_dup.sample_parallel(batch=2, temperature=0.1, key=key)
        ref_dup_sc = m_dup.score(key=key)

        m_dup_10 = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
        m_dup_10.prep_inputs(pdb_filename=UBQ_PDB, chain="A", fix_pos="A1-5", rm_aa="C")
        m_dup_10._inputs["fix_pos"] = dup_pos_plus_10
        ref_dup_10_sp = m_dup_10.sample_parallel(batch=2, temperature=0.1, key=key)
        ref_dup_10_sc = m_dup_10.score(key=key)

        for static_flag in ("1", "0"):
            with self.subTest(static_fix_mask=static_flag):
                with patch.dict(
                    os.environ, {"FREEBINDCRAFT_MPNN_STATIC_FIX_MASK": static_flag}, clear=False
                ):
                    got_dup_ov_sp = m_dup.sample_parallel(
                        batch=2, temperature=0.1, key=key, fix_mask=overlap_mask
                    )
                    got_dup_ov_sc = m_dup.score(key=key, fix_mask=overlap_mask)
                    np.testing.assert_array_equal(got_dup_ov_sp["seq"], ref_dup_sp["seq"])
                    np.testing.assert_array_equal(
                        got_dup_ov_sp["decoding_order"], ref_dup_sp["decoding_order"]
                    )
                    np.testing.assert_array_equal(got_dup_ov_sp["score"], ref_dup_sp["score"])
                    np.testing.assert_array_equal(got_dup_ov_sc["score"], ref_dup_sc["score"])

                    got_dup_10_sp = m_dup.sample_parallel(
                        batch=2, temperature=0.1, key=key, fix_mask=overlap_plus_10
                    )
                    got_dup_10_sc = m_dup.score(key=key, fix_mask=overlap_plus_10)
                    np.testing.assert_array_equal(got_dup_10_sp["seq"], ref_dup_10_sp["seq"])
                    np.testing.assert_array_equal(
                        got_dup_10_sp["decoding_order"], ref_dup_10_sp["decoding_order"]
                    )
                    np.testing.assert_array_equal(got_dup_10_sp["score"], ref_dup_10_sp["score"])
                    np.testing.assert_array_equal(got_dup_10_sc["score"], ref_dup_10_sc["score"])

                    # Also unique fix_pos + overlapping fix_mask under STATIC_FIX_MASK=0
                    got_uniq_ov_sp = m.sample_parallel(
                        batch=2, temperature=0.1, key=key, fix_mask=overlap_mask
                    )
                    np.testing.assert_array_equal(got_uniq_ov_sp["seq"], ref_sp["seq"])
                    np.testing.assert_array_equal(
                        got_uniq_ov_sp["decoding_order"], ref_sp["decoding_order"]
                    )
                    np.testing.assert_array_equal(got_uniq_ov_sp["score"], ref_sp["score"])

    def test_p2_2_multithreaded_lru_cache_stress_and_zero_d2h_length_inference(self):
        """Verify concurrent multithreaded LRU hits/evictions raise zero races and avoid D2H sync."""
        from colabdesign.mpnn import mk_mpnn_model

        self.assertTrue(mpnn_patches.install_mpnn_hooks())

        # 1. _infer_length reads .shape[0] directly without calling np.asarray(X)
        class _DeviceXStub:
            shape = (42, 4, 3)

            def __array__(self, *args, **kwargs):
                raise AssertionError("Unexpected host conversion / D2H sync on X!")

        jit_out = mpnn_patches._prepare_jit_inputs_with_static_fix_mask(
            {"X": _DeviceXStub(), "fix_pos": np.array([0, 5], dtype=np.int64)}
        )
        self.assertEqual(jit_out["fix_mask"].shape, (42,))
        self.assertTrue(bool(jit_out["fix_mask"][0] and jit_out["fix_mask"][5]))

        # 2. Concurrent multithreaded LRU hit/eviction stress test on a shared model instance
        with patch.dict(os.environ, {"FREEBINDCRAFT_MPNN_JIT_CACHE_MAX_SIZE": "3"}, clear=False):
            m = mk_mpnn_model(backbone_noise=0.0, dropout=0.0)
            m.prep_inputs(pdb_filename=UBQ_PDB, chain="A")
            base = dict(m._inputs)

            test_lengths = [24, 25, 26, 27, 28, 29]
            per_len_inputs = {}
            per_len_ref = {}
            keys = jax.random.split(jax.random.PRNGKey(123), 2)
            for L in test_lengths:
                raw = _slice_ubq_inputs(base, L)
                jit_in = mpnn_patches._prepare_jit_inputs_with_static_fix_mask(raw)
                per_len_inputs[L] = jit_in
                per_len_ref[L] = np.asarray(m._sample_parallel(keys, jit_in, 0.1, False)["S"])

            barrier = threading.Barrier(4)

            def _worker(tid: int):
                barrier.wait()
                for step in range(12):
                    L = test_lengths[(tid + step) % len(test_lengths)]
                    out = m._sample_parallel(keys, per_len_inputs[L], 0.1, False)
                    np.testing.assert_array_equal(np.asarray(out["S"]), per_len_ref[L])

            with ThreadPoolExecutor(max_workers=4) as pool:
                futs = [pool.submit(_worker, tid) for tid in range(4)]
                for fut in futs:
                    fut.result()

            self.assertLessEqual(m._sample_parallel._cache_size(), 3)
            self.assertGreater(m._sample_parallel.evictions, 0)

    def test_epoch0_af2_loss_seam_wires_mpnn_hooks_and_respects_loc_budget(self):
        """Verify reverted Epoch-0 af2_loss_patches.py wires MPNN hooks cleanly and keeps LOC budgets."""
        from colabdesign.mpnn import mk_mpnn_model

        self.assertTrue(af2_loss_patches.install_model_loss_hooks(colabdesign_utils))
        self.assertTrue(getattr(mk_mpnn_model, "_fbc_mpnn_hooks_installed", False))

        gp_loc = len((ROOT / "functions" / "af2_graph_patches.py").read_text(encoding="utf-8").splitlines())
        self.assertLessEqual(gp_loc, 350)


if __name__ == "__main__":
    unittest.main()
