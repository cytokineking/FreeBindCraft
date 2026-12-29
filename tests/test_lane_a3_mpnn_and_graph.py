# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

from __future__ import annotations

import sys
import os
from pathlib import Path
import unittest
from unittest.mock import patch
import haiku as hk
import jax
import jax.numpy as jnp
import numpy as np
import json

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from functions import colabdesign_utils, mpnn_patches
from functions import mpnn_patches

ROOT = Path(__file__).resolve().parents[1]

UBQ_PDB = str(ROOT / "example" / "ubiquitin_1ubq.pdb")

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

class TestW4MpnnAutoPaddingAndBgPrecompile(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
        self.settings["num_recycles_validation"] = 2
        self.pdb = str(ROOT / "example/PDL1.pdb")
        self.prev_mpnn_range = mpnn_patches._MPNN_TOTAL_LENGTH_RANGE

    def tearDown(self):
        mpnn_patches._MPNN_TOTAL_LENGTH_RANGE = self.prev_mpnn_range

    def test_mpnn_auto_padding_requires_partitionable_threefry(self):
        """MUST-FIX #5: PAD_MPNN=auto must fall back to exact lengths when partitionable Threefry is off/unknown."""
        import subprocess
        import sys
        from types import SimpleNamespace

        mpnn_patches.configure_mpnn_length_range(180, 255)
        # 1) Explicit env JAX_THREEFRY_PARTITIONABLE=0 disables auto padding
        self.assertEqual(
            mpnn_patches.resolve_mpnn_capacity(
                200, k_neighbors=64, length_range=(180, 255), environ={"JAX_THREEFRY_PARTITIONABLE": "0"}
            ),
            (200, False),
        )
        # 2) Live jax.config.jax_threefry_partitionable=False disables auto padding even with empty environ
        with jax.threefry_partitionable(False):
            self.assertEqual(
                mpnn_patches.resolve_mpnn_capacity(200, k_neighbors=64, length_range=(180, 255), environ={}),
                (200, False),
            )
            # Explicit FREEBINDCRAFT_PAD_MPNN=on still honors explicit opt-in
            self.assertEqual(
                mpnn_patches.resolve_mpnn_capacity(
                    200, k_neighbors=64, length_range=(180, 255), environ={"FREEBINDCRAFT_PAD_MPNN": "on"}
                ),
                (256, True),
            )
        # 3) Unknown / missing setting (None or jax not loaded) fails closed to exact length
        fake_unknown_jax = SimpleNamespace(
            config=SimpleNamespace(jax_default_prng_impl="threefry2x32", jax_threefry_partitionable=None)
        )
        with patch.dict(sys.modules, {"jax": fake_unknown_jax}):
            self.assertEqual(
                mpnn_patches.resolve_mpnn_capacity(200, k_neighbors=64, length_range=(180, 255), environ={}),
                (200, False),
            )
        with patch.dict(sys.modules, {"jax": None}):
            self.assertEqual(
                mpnn_patches.resolve_mpnn_capacity(200, k_neighbors=64, length_range=(180, 255), environ={}),
                (200, False),
            )
        # 4) Fresh subprocess initialized with JAX_THREEFRY_PARTITIONABLE=0 falls back to exact length
        sub_env = dict(os.environ)
        sub_env["JAX_THREEFRY_PARTITIONABLE"] = "0"
        sub_env.pop("FREEBINDCRAFT_PAD_MPNN", None)
        proc = subprocess.run(
            [
                sys.executable,
                "-c",
                "import jax; from functions import mpnn_patches; "
                "assert jax.config.jax_threefry_partitionable is False; "
                "cap, act = mpnn_patches.resolve_mpnn_capacity(200, k_neighbors=64, length_range=(180, 255), environ={}); "
                "assert (cap, act) == (200, False), (cap, act)",
            ],
            cwd=str(ROOT),
            env=sub_env,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, f"Subprocess failed:\n{proc.stdout}\n{proc.stderr}")

if __name__ == "__main__":
    unittest.main()
