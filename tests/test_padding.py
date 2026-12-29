# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

from __future__ import annotations

from collections import Counter
import importlib.util
from itertools import combinations
from pathlib import Path
import unittest
import json
import os
from unittest.mock import patch
import jax
import jax.numpy as jnp
import numpy as np
import sys

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from colabdesign import mk_afdesign_model
from functions import af2_padding, colabdesign_utils as cdu, mpnn_patches, val_scan

path = Path(__file__).resolve().parents[1] / "functions" / "padding.py"

spec = importlib.util.spec_from_file_location("padding", path)

padding = importlib.util.module_from_spec(spec)

spec.loader.exec_module(padding)

ROOT = Path(__file__).resolve().parents[1]

def _make_synthetic_design_runner(trace_counter: list[int], *, inject_padded_nan_outputs: bool = False):
    """Differentiable mask-respecting synthetic AF2 trunk exercising all 11 BindCraft design losses."""

    class _FakeRunner:
        def __init__(self):
            self.config = None

        def apply(self, weights, key, batch):
            del weights
            L = int(batch["seq_mask"].shape[0])
            trace_counter.append(L)
            seq_mask = jnp.asarray(batch["seq_mask"], dtype=jnp.float32)
            valid_1d = seq_mask > 0
            valid_2d = valid_1d[:, None] & valid_1d[None, :]
            asym_id = jnp.asarray(batch["asym_id"], dtype=jnp.int32)
            same_chain = (asym_id[:, None] == asym_id[None, :]).astype(jnp.float32)

            tf = jnp.where(valid_1d[:, None], jnp.asarray(batch["target_feat"], dtype=jnp.float32), 0.0)
            mf = jnp.where(valid_1d[None, :, None], jnp.asarray(batch["msa_feat"], dtype=jnp.float32), 0.0)
            prev_msa = jnp.where(
                valid_1d[:, None],
                jnp.asarray(batch["prev"]["prev_msa_first_row"], dtype=jnp.float32),
                0.0,
            )
            prev_pair = jnp.where(
                valid_2d[..., None],
                jnp.asarray(batch["prev"]["prev_pair"], dtype=jnp.float32),
                0.0,
            )
            prev_pos = jnp.where(
                valid_1d[:, None, None],
                jnp.asarray(batch["prev"]["prev_pos"], dtype=jnp.float32),
                0.0,
            )
            res_idx = jnp.asarray(batch["residue_index"], dtype=jnp.float32)
            use_dropout = jnp.asarray(batch["use_dropout"], dtype=jnp.bool_)

            # Real-only global summary (strictly invariant to padded slots)
            n_real = jnp.maximum(jnp.where(valid_1d, seq_mask, 0.0).sum(), 1.0)
            aa_weights = jnp.linspace(0.2, 1.5, 20, dtype=jnp.float32)
            per_res_seq = jnp.sum(tf * aa_weights[None, :], axis=-1) + 0.25 * jnp.sum(mf[0, :, :20] * aa_weights[None, :], axis=-1)
            global_s = jnp.where(valid_1d, per_res_seq, 0.0).sum() / n_real

            # Dropout-dependent deterministic perturbation (exercises dynamic bool tracer dropout=True/False)
            drop_noise = jax.random.normal(key, (L,), dtype=jnp.float32) * 0.01
            drop_term = jnp.where(use_dropout, drop_noise, jnp.zeros_like(drop_noise))

            base_s = (
                per_res_seq
                + 0.3 * global_s
                + 0.1 * jnp.mean(prev_msa, axis=-1)
                + 0.02 * jnp.mean(prev_pos[:, 1, :], axis=-1)
                + drop_term
            )
            base_s = jnp.where(valid_1d, base_s, 0.0)

            rel = jnp.tanh((res_idx[:, None] - res_idx[None, :]) * 0.03) * same_chain
            pair_signal = (
                0.2 * (base_s[:, None] + base_s[None, :])
                + 0.15 * rel
                + 0.05 * jnp.mean(prev_pair, axis=-1)
            )
            pair_signal = jnp.where(valid_2d, pair_signal, 0.0)

            # Distogram logits (64 bins)
            bin_grid = jnp.linspace(-1.2, 1.2, 64, dtype=jnp.float32)
            dgram_logits = bin_grid[None, None, :] + pair_signal[:, :, None]
            # PAE logits (64 bins, breaks length 63)
            pae_logits = jnp.linspace(1.5, -1.0, 64, dtype=jnp.float32)[None, None, :] + 0.5 * pair_signal[:, :, None]
            pae_breaks = jnp.linspace(0.5, 31.5, 63, dtype=jnp.float32)
            # pLDDT logits (50 bins)
            plddt_logits = jnp.linspace(-0.5, 2.2, 50, dtype=jnp.float32)[None, :] + 0.4 * base_s[:, None]
            # Experimentally resolved logits (37 atoms)
            exp_logits = jnp.ones((L, 37), dtype=jnp.float32) * 1.2 + 0.2 * base_s[:, None]

            # Differentiable 3D coordinates depending on sequence features (exercises rg & NC losses!)
            t = jnp.arange(L, dtype=jnp.float32)
            ca = jnp.stack(
                [
                    t * 3.8 + 0.35 * base_s,
                    jnp.sin(t * 0.6) * 4.0 + 0.5 * base_s,
                    jnp.cos(t * 0.6) * 4.0 - 0.3 * base_s,
                ],
                axis=-1,
            )
            atom_pos = jnp.zeros((L, 37, 3), dtype=jnp.float32)
            atom_pos = atom_pos.at[:, 0, :].set(ca + jnp.array([-1.2, 0.3, 0.0], dtype=jnp.float32))
            atom_pos = atom_pos.at[:, 1, :].set(ca)
            atom_pos = atom_pos.at[:, 2, :].set(ca + jnp.array([1.2, -0.3, 0.1], dtype=jnp.float32))
            atom_pos = atom_pos.at[:, 4, :].set(ca + jnp.array([0.1, 0.8, 0.7], dtype=jnp.float32))
            atom_mask = jnp.zeros((L, 37), dtype=jnp.float32).at[:, :5].set(1.0)
            atom_mask = jnp.where(valid_1d[:, None], atom_mask, 0.0)

            next_prev_msa = jnp.broadcast_to(base_s[:, None], (L, 256)).astype(jnp.bfloat16)
            next_prev_pair = jnp.broadcast_to(pair_signal[:, :, None], (L, L, 128)).astype(jnp.bfloat16)
            next_prev_pos = atom_pos.astype(jnp.float32)

            if inject_padded_nan_outputs:
                nan_f = jnp.float32(jnp.nan)
                dgram_logits = jnp.where(valid_2d[..., None], dgram_logits, nan_f)
                pae_logits = jnp.where(valid_2d[..., None], pae_logits, nan_f)
                plddt_logits = jnp.where(valid_1d[:, None], plddt_logits, nan_f)
                exp_logits = jnp.where(valid_1d[:, None], exp_logits, nan_f)
                atom_pos = jnp.where(valid_1d[:, None, None], atom_pos, nan_f)
                next_prev_msa = jnp.where(valid_1d[:, None], next_prev_msa, jnp.bfloat16(jnp.nan))
                next_prev_pair = jnp.where(valid_2d[..., None], next_prev_pair, jnp.bfloat16(jnp.nan))
                next_prev_pos = jnp.where(valid_1d[:, None, None], next_prev_pos, nan_f)

            return {
                "distogram": {"logits": dgram_logits, "bin_edges": jnp.linspace(2.3125, 21.6875, 63, dtype=jnp.float32)},
                "predicted_aligned_error": {"logits": pae_logits, "breaks": pae_breaks},
                "predicted_lddt": {"logits": plddt_logits},
                "experimentally_resolved": {"logits": exp_logits},
                "structure_module": {
                    "final_atom_positions": atom_pos,
                    "final_atom_mask": atom_mask,
                },
                "prev": {
                    "prev_msa_first_row": next_prev_msa,
                    "prev_pair": next_prev_pair,
                    "prev_pos": next_prev_pos,
                },
            }

    return _FakeRunner()

def _attach_synthetic_runner(model, trace_counter: list[int], *, inject_padded_nan_outputs: bool = False):
    """Install synthetic differentiable runner onto a prepared model (exact or padded)."""
    runner = _make_synthetic_design_runner(trace_counter, inject_padded_nan_outputs=inject_padded_nan_outputs)
    runner.config = model._cfg
    model._model_params = [{}]
    model._model_names = ["model_1_multimer_v3"]
    if af2_padding.is_padded_design_model(model):
        model._model["runner"] = runner
        model._model.pop("_fbc_fwd_runner", None)
        model._model = af2_padding._build_padded_design_callables(model)
    else:
        orig_get_model = model._get_model

        def _fake_model(params, model_params, inputs, key):
            from inspect import signature
            from colabdesign.af.inputs import update_aatype, update_seq
            from colabdesign.af.loss import (
                get_contact_map,
                get_pae,
                get_plddt,
                get_ptm,
                get_seq_ent_loss,
            )
            from colabdesign.shared.utils import Key

            inputs = dict(inputs)
            inputs["params"] = params
            opt = inputs["opt"]
            aux = {}
            key_fn = Key(key=key).get
            seq = model._get_seq(inputs, aux, key_fn())
            pssm = jnp.where(opt["pssm_hard"], seq["hard"], seq["pseudo"])
            update_seq(seq["pseudo"], inputs, seq_pssm=pssm)
            update_aatype(seq["pseudo"][0].argmax(-1), inputs)
            inputs["msa_mask"] = jnp.where(inputs["seq_mask"], inputs["msa_mask"], 0)
            inputs["seq"] = aux["seq"]
            inputs["mask_template_interchain"] = opt["template"]["rm_ic"]
            if model._args["use_templates"]:
                model._update_template(inputs, key_fn())
            inputs["use_dropout"] = opt["dropout"]
            if "batch" not in inputs:
                inputs["batch"] = None
            outputs = runner.apply(model_params, key_fn(), inputs)
            aux.update({
                "atom_positions": outputs["structure_module"]["final_atom_positions"],
                "atom_mask": outputs["structure_module"]["final_atom_mask"],
                "residue_index": inputs["residue_index"],
                "aatype": inputs["aatype"],
                "plddt": get_plddt(outputs),
                "pae": get_pae(outputs),
                "ptm": get_ptm(inputs, outputs),
                "i_ptm": get_ptm(inputs, outputs, interface=True),
                "cmap": get_contact_map(outputs, opt["con"]["cutoff"]),
                "i_cmap": get_contact_map(outputs, opt["i_con"]["cutoff"]),
                "prev": outputs["prev"],
            })
            aux["losses"] = {}
            model._get_loss(inputs=inputs, outputs=outputs, aux=aux)
            aux["losses"].update(get_seq_ent_loss(inputs))
            for c in ("loss", "post"):
                for fn in model._callbacks["model"][c]:
                    fn_args = {
                        "inputs": inputs,
                        "outputs": outputs,
                        "opt": opt,
                        "aux": aux,
                        "seq": seq,
                        "key": key_fn(),
                        "params": params,
                    }
                    sub_args = {k: fn_args.get(k, None) for k in signature(fn).parameters}
                    if c == "loss":
                        aux["losses"].update(fn(**sub_args))
                    else:
                        fn(**sub_args)
            w = opt["weights"]
            loss = sum([v * w[k] if k in w else v for k, v in aux["losses"].items()])
            return loss, aux

        del orig_get_model
        model._model = {
            "grad_fn": jax.jit(jax.value_and_grad(_fake_model, has_aux=True, argnums=0)),
            "fn": jax.jit(_fake_model),
            "runner": runner,
        }

class CapacityTests(unittest.TestCase):
    def test_against_exhaustive_grid_search(self):
        for step in (1, 3, 8):
            for low in range(1, 2 * step + 1):
                for width in range(2, 12):
                    totals = range(low, low + width)
                    grid = sorted({n + (-n % step) for n in totals})

                    def score(caps):
                        return sum(next(q for q in caps if q >= n) ** 2 for n in totals), caps

                    for slots in range(1, min(width, 5)):
                        choices = combinations(grid[:-1], min(slots, len(grid)) - 1)
                        expected = min(score((*prefix, grid[-1])) for prefix in choices)[1]
                        caps = padding.plan_capacities(low, totals[-1], slots, alignment=step)
                        self.assertEqual(caps, expected, (low, width, slots, step))

    def test_invalid_parameters_and_bounded_fallback(self):
        for args in [(0, 12, 2), (12, 11, 2), (1, 10, 0), (1, 10, True), (1.5, 10, 2)]:
            with self.assertRaises(ValueError):
                padding.plan_capacities(*args)
        with self.assertRaises(ValueError):
            padding.plan_capacities(1, 10, 2, alignment=0)
        for slots in (3, 10**12):
            caps = padding.plan_capacities(1, 10**12, slots)
            self.assertEqual(caps, ())
            self.assertEqual(padding.choose_capacity(43, caps), 43)

@unittest.skipUnless(importlib.util.find_spec("jax"), "requires JAX")
class MaskTests(unittest.TestCase):
    def test_dynamic_lengths_share_traces_and_preserve_compact_gradients(self):
        import jax
        import jax.numpy as jnp
        import numpy as np

        traces = Counter()

        @jax.jit
        @jax.value_and_grad
        def pair_sum(x, target, binder):
            traces[x.shape[0]] += 1
            real, designed = padding.residue_masks(x.shape[0], target, binder)
            pairs = (x[:, None] - x[None, :]) ** 2
            return jnp.where(designed[:, None] & real[None, :], pairs, 0).sum()

        caps = padding.plan_capacities(180, 265, 3)
        rng = np.random.default_rng(7)
        samples = [rng.integers(-3, 4, n).astype(np.float32) for n in range(180, 266)]
        for order, fill in [(samples, 31), (reversed(samples), -23)]:
            for x in order:
                capacity = padding.choose_capacity(len(x), caps)
                padded = np.pad(x, (0, capacity - len(x)), constant_values=fill)
                value, grad = pair_sum(padded, 115, len(x) - 115)

                delta = x[115:, None] - x[None, :]
                expected = np.zeros_like(padded)
                expected[: len(x)] = -2 * delta.sum(axis=0)
                expected[115 : len(x)] += 2 * delta.sum(axis=1)
                self.assertEqual(float(value), (delta**2).sum())
                np.testing.assert_array_equal(grad, expected)
        if not jax.config.jax_disable_jit:
            self.assertEqual(traces, Counter(caps))

class TestMpnnRngIsolationAndBucketing(unittest.TestCase):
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
            # Default FREEBINDCRAFT_PAD_MPNN is 'auto': activates for variable-length ranges
            # and can be disabled explicitly via FREEBINDCRAFT_PAD_MPNN=off.
            default_cap70, default_active70 = mpnn_patches.resolve_mpnn_capacity(70, k_neighbors=64)
            self.assertTrue(default_active70)
            with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_MPNN": "off"}):
                _, off_active70 = mpnn_patches.resolve_mpnn_capacity(70, k_neighbors=64)
                self.assertFalse(off_active70)
            # Explicit FREEBINDCRAFT_PAD_MPNN=auto buckets width=81 into shared aligned slots
            with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_MPNN": "auto"}):
                cap70, active70 = mpnn_patches.resolve_mpnn_capacity(70, k_neighbors=64)
                cap80, active80 = mpnn_patches.resolve_mpnn_capacity(80, k_neighbors=64)
            self.assertEqual(default_cap70, cap70)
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

class TestPaddedDesignLossesAndPoison(unittest.TestCase):
    def setUp(self):
        cdu._install_colabdesign_runtime_optimizations()
        self.settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
        self.settings["use_rg_loss"] = True
        self.settings["use_i_ptm_loss"] = True
        self.settings["use_termini_distance_loss"] = True
        self.settings["weights_rg"] = 0.3
        self.settings["weights_iptm"] = 0.2
        self.settings["weights_termini_loss"] = 0.25
        self.settings["num_recycles_design"] = 1
        self.pdl1 = str(ROOT / "example/PDL1.pdb")
        self.factory = patch.object(
            cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)
        )
        self.factory.start()
        self.addCleanup(self.factory.stop)

    def _build_pair(self, b_len: int, cap: int, hotspot: str | None, *, inject_nan_outputs: bool = False):
        traces_pad: list[int] = []
        traces_ex: list[int] = []

        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "on"}):
            rt_pad = cdu.TrajectoryDesignRuntime(max_cached_lengths=3, length_range=(65, 150))
            m_pad = rt_pad.prepare(self.pdl1, "A", hotspot, b_len, 19, -0.3, self.settings)
            self.assertTrue(af2_padding.is_padded_design_model(m_pad))
            self.assertEqual(m_pad._fbc_padded_capacity, cap)
            _attach_synthetic_runner(m_pad, traces_pad, inject_padded_nan_outputs=inject_nan_outputs)

        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "off"}):
            rt_ex = cdu.TrajectoryDesignRuntime(max_cached_lengths=1)
            m_ex = rt_ex.prepare(self.pdl1, "A", hotspot, b_len, 19, -0.3, self.settings)
            self.assertFalse(af2_padding.is_padded_design_model(m_ex))
            _attach_synthetic_runner(m_ex, traces_ex, inject_padded_nan_outputs=False)

        # Enable non-zero seq_ent AND exp_res so EVERY loss term is exercised!
        for m in (m_pad, m_ex):
            m.opt["weights"]["seq_ent"] = 0.2
            m.opt["weights"]["exp_res"] = 0.15
            m.opt["soft"] = 0.5
            m.opt["hard"] = 0.0
            m.opt["temp"] = 0.8
            m.opt["dropout"] = False
            af2_padding.normalize_design_opt_scalars(m.opt)
        return m_pad, m_ex, traces_pad, traces_ex

    def test_poisoned_padding_and_nan_in_padded_slots_invariant(self):
        b_len = 65
        cap = 208
        real_tot = 115 + b_len
        m_pad, m_ex, _, _ = self._build_pair(b_len, cap=cap, hotspot="56", inject_nan_outputs=True)

        # Clean baseline via direct grad_fn
        key = jax.random.PRNGKey(123)
        dev = jax.devices()[0]
        m_pad._inputs["opt"] = m_pad.opt
        m_ex._inputs["opt"] = m_ex.opt
        prev_pad, _ = cdu._build_initial_recycle_state(m_pad, dev)
        prev_ex, _ = cdu._build_initial_recycle_state(m_ex, dev)
        m_pad._inputs["prev"] = prev_pad
        m_ex._inputs["prev"] = prev_ex
        cdu._normalize_device_inputs(m_pad, dev)
        cdu._normalize_device_inputs(m_ex, dev)

        (l_ex, a_ex), g_ex = m_ex._model["grad_fn"](m_ex._params, m_ex._model_params[0], m_ex._inputs, key)

        # Poison ALL padded input tensors with adversarial 1e4 / -1e4 / NaN!
        poison_params = {"seq": np.array(m_pad._params["seq"], dtype=np.float32, copy=True)}
        poison_params["seq"][:, b_len : b_len + 10, :] = np.float32(1e4)
        poison_params["seq"][:, b_len + 10 : b_len + 20, :] = np.float32(-1e4)
        poison_params["seq"][:, b_len + 20 :, :] = np.float32(np.nan)
        poison_params["seq"] = jax.device_put(jnp.asarray(poison_params["seq"], dtype=jnp.float32), dev)

        poison_inputs = dict(m_pad._inputs)
        p_bias = np.array(poison_inputs["bias"], dtype=np.float32, copy=True)
        p_bias[b_len : b_len + 14, :] = np.float32(1e4)
        p_bias[b_len + 14 :, :] = np.float32(np.nan)
        poison_inputs["bias"] = p_bias

        p_aatype = np.array(poison_inputs["aatype"], dtype=np.int32, copy=True)
        p_aatype[real_tot:] = 19
        poison_inputs["aatype"] = p_aatype

        p_mf = np.array(poison_inputs["msa_feat"], dtype=np.float32, copy=True)
        p_mf[:, real_tot:, :] = np.float32(np.nan)
        poison_inputs["msa_feat"] = p_mf

        p_tf = np.array(poison_inputs["target_feat"], dtype=np.float32, copy=True)
        p_tf[real_tot:, :] = np.float32(1e4)
        poison_inputs["target_feat"] = p_tf

        p_prev = {
            "prev_msa_first_row": jnp.zeros((cap, 256), dtype=jnp.float32).at[real_tot:].set(jnp.nan),
            "prev_pair": jnp.zeros((cap, cap, 128), dtype=jnp.float32).at[real_tot:, :].set(1e4).at[:, real_tot:].set(jnp.nan),
            "prev_pos": jnp.zeros((cap, 37, 3), dtype=jnp.float32).at[real_tot:].set(-1e4),
        }
        poison_inputs["prev"] = p_prev

        (l_pad, a_pad), g_pad = m_pad._model["grad_fn"](poison_params, m_pad._model_params[0], poison_inputs, key)
        g_pad_np = np.asarray(g_pad["seq"], dtype=np.float64)
        g_ex_np = np.asarray(g_ex["seq"], dtype=np.float64)

        self.assertTrue(np.isfinite(float(l_pad)))
        self.assertTrue(np.all(np.isfinite(g_pad_np)))
        self.assertLess(abs(float(l_pad) - float(l_ex)), 1e-5)
        np.testing.assert_allclose(g_pad_np[:, :b_len, :], g_ex_np, atol=1e-5, rtol=1e-4)
        self.assertEqual(float(np.max(np.abs(g_pad_np[:, b_len:, :]))), 0.0)
        # Verify returned prev is ALSO completely scrubbed of NaNs and zeroed on padded rows!
        for pk, pv in a_pad["prev"].items():
            pv_np = np.asarray(pv)
            self.assertTrue(np.all(np.isfinite(pv_np)), f"Non-finite prev leaf {pk}")
            self.assertEqual(pv_np.dtype, np.float32, f"prev leaf {pk} not float32")
            self.assertEqual(float(np.max(np.abs(pv_np[real_tot:]))), 0.0, f"Dead prev tail non-zero in {pk}")

class TestPaddedDesignOptimizerIsolation(unittest.TestCase):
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

    def test_sgd_and_adam_step_invariance_and_dead_state_zeroing(self):
        b_len = 65
        cap_b = 93
        for optimizer_name in ("sgd", "adam"):
            for norm_seq_grad in (True, False):
                with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "on"}):
                    rt_p = cdu.TrajectoryDesignRuntime(max_cached_lengths=3, length_range=(65, 150))
                    m_pad = rt_p.prepare(self.pdl1, "A", None, b_len, 42, -0.3, self.settings)
                    _attach_synthetic_runner(m_pad, [])
                with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "off"}):
                    rt_e = cdu.TrajectoryDesignRuntime(max_cached_lengths=1)
                    m_ex = rt_e.prepare(self.pdl1, "A", None, b_len, 42, -0.3, self.settings)
                    _attach_synthetic_runner(m_ex, [])

                for m in (m_pad, m_ex):
                    m.set_optimizer(optimizer=optimizer_name, learning_rate=0.08, norm_seq_grad=norm_seq_grad)
                    m.opt["dropout"] = False
                    m.opt["soft"] = 0.5

                # Poison dead rows of Adam state (mu, nu) before stepping!
                if optimizer_name == "adam":
                    def _poison_dead(leaf):
                        if getattr(leaf, "shape", None) == (1, cap_b, 20):
                            return jnp.asarray(leaf, dtype=jnp.float32).at[:, b_len:, :].set(1e4)
                        return leaf

                    m_pad._state = jax.tree_util.tree_map(_poison_dead, m_pad._state)

                for _ in range(4):
                    m_pad.step(models=[0], save_best=True, verbose=False)
                    m_ex.step(models=[0], save_best=True, verbose=False)

                p_pad = np.asarray(m_pad._params["seq"], dtype=np.float64)
                p_ex = np.asarray(m_ex._params["seq"], dtype=np.float64)
                np.testing.assert_allclose(
                    p_pad[:, :b_len, :],
                    p_ex,
                    atol=1e-5,
                    rtol=1e-4,
                    err_msg=f"Optimizer {optimizer_name} (norm={norm_seq_grad}) drifted",
                )
                self.assertEqual(float(np.max(np.abs(p_pad[:, b_len:, :]))), 0.0)
                for leaf in jax.tree_util.tree_leaves(m_pad._state):
                    if getattr(leaf, "shape", None) == (1, cap_b, 20):
                        self.assertEqual(float(np.max(np.abs(np.asarray(leaf)[:, b_len:, :]))), 0.0)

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

if __name__ == "__main__":
    unittest.main()
