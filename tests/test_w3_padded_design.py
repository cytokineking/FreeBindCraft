# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Comprehensive CPU unit tests for Wave 2A single-JIT adaptive padded AF2 design."""
from __future__ import annotations

import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import jax
import jax.numpy as jnp
import numpy as np
from colabdesign import mk_afdesign_model

from functions import (
    af2_padding,
    colabdesign_utils as cdu,
    design_loop,
    runtime_lifecycle as lifecycle,
)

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


class TestPaddedDesignPolicy(unittest.TestCase):
    def test_auto_on_off_alignment16_and_cuda_clamps(self):
        # Fixed length in auto -> stays exact
        self.assertEqual(
            af2_padding.resolve_design_capacity(146, min_total=146, max_total=146, slots=3, mode="auto"),
            (146, False),
        )
        # Narrow range fitting slots -> stays exact
        self.assertEqual(
            af2_padding.resolve_design_capacity(181, min_total=180, max_total=182, slots=3, mode="auto"),
            (181, False),
        )
        # PD-L1 [115+65..115+150] = [180..265] with 3 slots -> alignment=16 buckets (208, 240, 272)
        for real, expected in [
            (180, 208),
            (207, 208),
            (208, 208),
            (209, 240),
            (239, 240),
            (240, 240),
            (241, 272),
            (265, 272),
        ]:
            cap, active = af2_padding.resolve_design_capacity(
                real, min_total=180, max_total=265, slots=3, mode="auto"
            )
            self.assertEqual((cap, active), (expected, True))
            self.assertEqual(cap % 16, 0)

        # Mode off -> always exact
        self.assertEqual(
            af2_padding.resolve_design_capacity(180, min_total=180, max_total=265, slots=3, mode="off"),
            (180, False),
        )
        # No range in auto -> exact
        self.assertEqual(
            af2_padding.resolve_design_capacity(180, slots=3, mode="auto"),
            (180, False),
        )
        # Clamps against BOTH grad cuda_limit AND fwd cuda_val_limit
        self.assertEqual(
            af2_padding.resolve_design_capacity(
                508, min_total=450, max_total=560, slots=2, cuda_limit=512, cuda_val_limit=768, mode="auto"
            ),
            (512, True),
        )
        self.assertEqual(
            af2_padding.resolve_design_capacity(
                380, min_total=350, max_total=420, slots=2, cuda_limit=512, cuda_val_limit=384, mode="auto"
            ),
            (384, True),
        )

    def test_fail_closed_on_unsupported_protocols_and_callbacks(self):
        self.assertTrue(af2_padding.can_pad_design_settings({"design_algorithm": "4stage"})[0])
        self.assertTrue(af2_padding.can_pad_design_settings({"design_algorithm": "2stage"})[0])
        self.assertTrue(af2_padding.can_pad_design_settings({"design_algorithm": "3stage"})[0])
        self.assertTrue(af2_padding.can_pad_design_settings({"design_algorithm": "greedy"})[0])

        # Fail-closed unsupported protocols/modes
        self.assertFalse(af2_padding.can_pad_design_settings(None, protocol="hallucination")[0])
        self.assertFalse(af2_padding.can_pad_design_settings(None, protocol="fixbb")[0])
        self.assertFalse(af2_padding.can_pad_design_settings(None, protocol="partial")[0])
        self.assertFalse(af2_padding.can_pad_design_settings(None, redesign=True)[0])
        self.assertFalse(af2_padding.can_pad_design_settings(None, use_mlm=True)[0])
        self.assertFalse(af2_padding.can_pad_design_settings(None, fix_pos="1-5")[0])
        self.assertFalse(af2_padding.can_pad_design_settings(None, num_seq=2)[0])
        self.assertFalse(af2_padding.can_pad_design_settings(None, debug=True)[0])
        self.assertFalse(af2_padding.can_pad_design_settings({"design_algorithm": "mcmc"})[0])
        self.assertFalse(af2_padding.can_pad_design_settings({"use_mlm": True})[0])
        self.assertFalse(af2_padding.can_pad_design_settings({"fix_pos": [1, 2]})[0])
        self.assertFalse(af2_padding.can_pad_design_settings({"redesign": True})[0])

        # Runtime falls back cleanly to exact when design_algorithm="mcmc"
        settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
        settings["design_algorithm"] = "mcmc"
        pdl1 = str(ROOT / "example/PDL1.pdb")
        with patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)):
            rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=3, length_range=(65, 150))
            m = rt.prepare(pdl1, "A", None, 65, 7, -0.3, settings)
            self.assertFalse(af2_padding.is_padded_design_model(m))
            self.assertFalse(rt.last_prepare_padded)
            self.assertIsNone(rt.last_prepare_capacity)

        # Custom unknown loss callback raises cleanly at trace time
        class _DummyModel:
            _callbacks = {"model": {"pre": [], "post": [], "loss": [lambda inputs, outputs: {"custom": 0.0}]}}

        ok_cb, reason_cb = af2_padding.validate_padded_design_callbacks(_DummyModel())
        self.assertFalse(ok_cb)
        self.assertIn("unsupported_loss_callback", reason_cb)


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

    def test_exact_vs_padded_parity_all_losses_with_and_without_hotspot(self):
        for hotspot in (None, "56"):
            for b_len in (65, 92, 93):
                m_pad, m_ex, _, _ = self._build_pair(b_len, cap=208, hotspot=hotspot)
                # Confirm RNG-matched initial params['seq'] and rm_aa bias!
                np.testing.assert_allclose(
                    m_pad._params["seq"][:, :b_len, :],
                    m_ex._params["seq"],
                    atol=1e-6,
                )
                if b_len < 93:
                    self.assertEqual(float(np.max(np.abs(m_pad._params["seq"][:, b_len:, :]))), 0.0)
                    self.assertEqual(float(np.max(np.abs(m_pad._inputs["bias"][b_len:, :]))), 0.0)
                    self.assertTrue(np.all(m_pad._inputs["asym_id"][115 + b_len :] >= 255))
                    self.assertTrue(np.all(m_pad._inputs["entity_id"][115 + b_len :] >= 255))

                # Evaluate with 1 recycle (exercises prev carry + grad_fn)
                aux_pad = m_pad.run(num_recycles=1, models=[0], backprop=True, return_aux=True)
                aux_ex = m_ex.run(num_recycles=1, models=[0], backprop=True, return_aux=True)

                # Every single loss term must match exact
                expected_loss_keys = {
                    "plddt", "exp_res", "pae", "i_pae", "con", "i_con",
                    "seq_ent", "rg", "i_ptm", "helix", "NC",
                }
                self.assertTrue(expected_loss_keys.issubset(aux_pad["losses"].keys()))
                for k in expected_loss_keys:
                    diff = abs(float(aux_pad["losses"][k]) - float(aux_ex["losses"][k]))
                    self.assertLess(
                        diff, 1e-5, f"Loss {k} drifted by {diff} (hotspot={hotspot}, b={b_len})"
                    )
                self.assertLess(abs(float(aux_pad["loss"]) - float(aux_ex["loss"])), 1e-5)

                # Real gradient parity + dead gradient identically 0.0
                g_pad_full = np.asarray(aux_pad._fbc_padded_grad["seq"], dtype=np.float64)
                g_pad_real = np.asarray(aux_pad["grad"]["seq"], dtype=np.float64)
                g_ex = np.asarray(aux_ex["grad"]["seq"], dtype=np.float64)
                self.assertEqual(g_pad_real.shape, (1, b_len, 20))
                np.testing.assert_allclose(g_pad_real, g_ex, atol=1e-5, rtol=1e-4)
                cos = float(
                    np.dot(g_pad_real.ravel(), g_ex.ravel())
                    / (np.linalg.norm(g_pad_real.ravel()) * np.linalg.norm(g_ex.ravel()) + 1e-12)
                )
                self.assertGreaterEqual(cos, 0.999999)
                if b_len < 93:
                    self.assertEqual(float(np.max(np.abs(g_pad_full[:, b_len:, :]))), 0.0)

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

    def test_padded_opt_step_single_jit_across_lengths_in_bucket(self):
        step_fn = design_loop.get_jitted_padded_opt_step("adam", norm_seq_grad=True, cdu_mod=cdu)
        step_fn.clear_cache()
        opt_tx, _ = design_loop._get_or_create_optax_pair("adam", cdu)
        params = {"seq": jnp.zeros((1, 93, 20), dtype=jnp.float32)}
        state = opt_tx.init(params)
        grad = {"seq": jnp.ones((1, 93, 20), dtype=jnp.float32) * 0.1}
        for b_len in (65, 80, 92, 93):
            mask = np.zeros((93,), dtype=np.float32)
            mask[:b_len] = 1.0
            state, _, params = step_fn(state, grad, params, np.float32(0.05), mask)
        self.assertEqual(step_fn._cache_size(), 1)


class TestSingleJitFourStageAndReuse(unittest.TestCase):
    def setUp(self):
        cdu._install_colabdesign_runtime_optimizations()
        self.settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
        self.settings["use_rg_loss"] = True
        self.settings["use_i_ptm_loss"] = True
        self.settings["use_termini_distance_loss"] = True
        self.settings["num_recycles_design"] = 1
        self.pdl1 = str(ROOT / "example/PDL1.pdb")
        self.factory = patch.object(
            cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)
        )
        self.factory.start()
        self.addCleanup(self.factory.stop)

    def test_single_jit_cache_size_one_across_4_stages_recycles_lengths_and_warmup(self):
        traces: list[int] = []
        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "on"}):
            rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=3, length_range=(65, 150))
            m = rt.prepare(self.pdl1, "A", "56", 93, 101, 0, self.settings)
            self.assertTrue(af2_padding.is_padded_design_model(m))
            self.assertEqual(m._fbc_padded_capacity, 208)
            _attach_synthetic_runner(m, traces)

            # Warmup precompile BEFORE foreground execution (must share the SAME executable!)
            shape_key = lifecycle.design_compile_key(m, 93, self.settings, cdu)
            self.assertEqual(shape_key[7], ("pad", 208))
            self.assertTrue(lifecycle.precompile_af_model_fn(m, role="grad_fn", shape_key=shape_key, record_marker=False, cdu_mod=cdu))
            self.assertTrue(lifecycle.precompile_af_model_fn(m, role="fn", shape_key=shape_key, record_marker=False, cdu_mod=cdu))

            # Shrink/grow sequence inside bucket 208: 93 -> 65 -> 92 -> 93 (totals 208 -> 180 -> 207 -> 208)
            seq_results = {}
            for run_idx, (b_len, seed, helicity) in enumerate([
                (93, 101, 0),       # int helicity
                (65, 202, -0.3),    # float helicity
                (92, 303, 0.2),
                (93, 101, 0),       # exact repeat of first run after shrink/grow!
            ]):
                m_cur = rt.prepare(self.pdl1, "A", "56", b_len, seed, helicity, self.settings)
                self.assertIs(m_cur, m)
                self.assertEqual(m_cur._binder_len, b_len)
                self.assertEqual(m_cur._lengths, [115, b_len])

                # Stage 1a: logits (dropout=True, 1 recycle)
                m_cur.design_logits(iters=2, e_soft=0.9, models=[0], num_models=1, sample_models=False, save_best=True, verbose=False)
                self.assertEqual(m_cur.aux["plddt"].shape, (115 + b_len,))
                self.assertEqual(m_cur.aux["pae"].shape, (115 + b_len, 115 + b_len))
                self.assertEqual(m_cur.aux["seq"]["logits"].shape, (1, b_len, 20))
                self.assertGreater(cdu.get_best_plddt(m_cur, b_len), 0.0)

                # Stage 1b: 2 recycles + e_soft=1 (tests beta-optimise recycle transition!)
                m_cur.set_opt(num_recycles=2)
                m_cur.design_logits(iters=2, e_soft=1, models=[0], num_models=1, sample_models=False, ramp_recycles=False, save_best=True, verbose=False)

                # Stage 2: softmax (dropout=True, e_temp=1e-2)
                m_cur.design_soft(iters=2, e_temp=1e-2, models=[0], num_models=1, sample_models=False, ramp_recycles=False, save_best=True, verbose=False)

                # Stage 3: hard one-hot (dropout=False, 0 recycles)
                m_cur.design_hard(iters=2, temp=1e-2, models=[0], num_models=1, sample_models=False, dropout=False, num_recycles=0, ramp_recycles=False, save_best=True, verbose=False)

                # Stage 4: PSSM semigreedy (predict backprop=False, dropout=False)
                m_cur.design_pssm_semigreedy(
                    soft_iters=0, hard_iters=2, tries=2, models=[0], num_models=1,
                    sample_models=False, ramp_models=False, save_best=True, verbose=False,
                )

                # Verify exact cropped outputs & saved PDB atom/residue counts!
                seqs = m_cur.get_seqs()
                self.assertEqual(len(seqs), 1)
                self.assertEqual(len(seqs[0]), b_len)
                with tempfile.TemporaryDirectory() as td:
                    pdb_out = Path(td) / f"traj_{b_len}.pdb"
                    m_cur.save_pdb(str(pdb_out))
                    ca_a = [
                        ln for ln in pdb_out.read_text().splitlines()
                        if ln.startswith("ATOM") and ln[12:16].strip() == "CA" and ln[21] == "A"
                    ]
                    ca_b = [
                        ln for ln in pdb_out.read_text().splitlines()
                        if ln.startswith("ATOM") and ln[12:16].strip() == "CA" and ln[21] == "B"
                    ]
                    self.assertEqual(len(ca_a), 115)
                    self.assertEqual(len(ca_b), b_len)

                seq_results[run_idx] = (
                    seqs[0],
                    float(m_cur.aux["loss"]),
                    np.asarray(m_cur.aux["plddt"]).copy(),
                )

            # Assert ZERO recompiles: single compiled grad_fn & fn per bucket!
            raw_grad_fn = getattr(m._model["grad_fn"], "_fbc_compile_lock_orig", m._model["grad_fn"])
            raw_fn = getattr(m._model["fn"], "_fbc_compile_lock_orig", m._model["fn"])
            raw_prev_fn = getattr(m._model["prev_fn"], "_fbc_compile_lock_orig", m._model["prev_fn"])
            self.assertEqual(raw_grad_fn._cache_size(), 1, "grad_fn recompiled across lengths/stages/warmup!")
            self.assertEqual(raw_fn._cache_size(), 1, "fn recompiled across lengths/stages/warmup!")
            self.assertLessEqual(raw_prev_fn._cache_size(), 1, "prev_fn recompiled!")

            # Assert shrink/grow 93 -> 65 -> 92 -> 93 has ZERO state leakage!
            self.assertEqual(seq_results[0][0], seq_results[3][0])
            self.assertAlmostEqual(seq_results[0][1], seq_results[3][1], places=6)
            np.testing.assert_allclose(seq_results[0][2], seq_results[3][2], atol=1e-6)

    def test_non_fused_optimizer_sync_pipeline_and_custom_callback_rejection(self):
        b_len = 65
        cap_b = 93
        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "on", "FREEBINDCRAFT_ASYNC_STEP_PIPELINE": "0"}):
            rt_p = cdu.TrajectoryDesignRuntime(max_cached_lengths=3, length_range=(65, 150))
            m_pad = rt_p.prepare(self.pdl1, "A", None, b_len, 55, -0.3, self.settings)
            _attach_synthetic_runner(m_pad, [])
            self.assertTrue(rt_p.has_warm_design(self.pdl1, "A", 92, settings=self.settings))
            self.assertFalse(rt_p.has_warm_design(self.pdl1, "A", 125, settings=self.settings))
        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "off", "FREEBINDCRAFT_ASYNC_STEP_PIPELINE": "0"}):
            rt_e = cdu.TrajectoryDesignRuntime(max_cached_lengths=1)
            m_ex = rt_e.prepare(self.pdl1, "A", None, b_len, 55, -0.3, self.settings)
            _attach_synthetic_runner(m_ex, [])

        # Custom optimizer kwargs trigger the non-fused fallback branch in step()
        for m in (m_pad, m_ex):
            m.set_optimizer(optimizer="adam", learning_rate=0.05, norm_seq_grad=True, b1=0.85)
            m.opt["dropout"] = False
            m.design_logits(iters=3, e_soft=0.8, models=[0], num_models=1, sample_models=False, save_best=True, verbose=False)

        np.testing.assert_allclose(
            np.asarray(m_pad._params["seq"])[:, :b_len, :],
            np.asarray(m_ex._params["seq"]),
            atol=1e-5,
            rtol=1e-4,
        )
        self.assertEqual(float(np.max(np.abs(np.asarray(m_pad._params["seq"])[:, b_len:, :]))), 0.0)
        for leaf in jax.tree_util.tree_leaves(m_pad._state):
            if getattr(leaf, "shape", None) == (1, cap_b, 20):
                self.assertEqual(float(np.max(np.abs(np.asarray(leaf)[:, b_len:, :]))), 0.0)

        # Injecting an unannotated custom loss callback after install must fail closed at dispatch/trace time!
        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "on"}):
            m_pad_bad = rt_p.prepare(self.pdl1, "A", None, b_len, 55, -0.3, self.settings)
        _attach_synthetic_runner(m_pad_bad, [])
        m_pad_bad._callbacks["model"]["loss"].append(lambda inputs, outputs: {"evil": jnp.float32(1.0)})
        with self.assertRaisesRegex(RuntimeError, "Unsupported callback for padded design"):
            m_pad_bad.run(num_recycles=0, models=[0], backprop=True)

    def test_fixed_length_and_off_env_stay_exact(self):
        ubq = str(ROOT / "example/ubiquitin_1ubq.pdb")
        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "auto"}):
            rt_fixed = cdu.TrajectoryDesignRuntime(max_cached_lengths=3, length_range=(70, 70))
            m_fixed = rt_fixed.prepare(ubq, "A", None, 70, 11, -0.3, self.settings)
            self.assertFalse(af2_padding.is_padded_design_model(m_fixed))
            self.assertFalse(rt_fixed.last_prepare_padded)
            self.assertEqual(lifecycle.design_compile_key(m_fixed, 70, self.settings, cdu)[7], 70)

        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "off"}):
            rt_off = cdu.TrajectoryDesignRuntime(max_cached_lengths=3, length_range=(65, 150))
            m_off = rt_off.prepare(self.pdl1, "A", None, 65, 11, -0.3, self.settings)
            self.assertFalse(af2_padding.is_padded_design_model(m_off))
            self.assertFalse(rt_off.last_prepare_padded)
            self.assertEqual(lifecycle.design_compile_key(m_off, 65, self.settings, cdu)[7], 65)

    def test_peptide_3stage_2stage_greedy_single_jit_bucket_reuse(self):
        ubq = str(ROOT / "example/ubiquitin_1ubq.pdb")
        pep_settings = json.loads((ROOT / "settings_advanced/peptide_3stage_multimer.json").read_text())
        pep_settings["num_recycles_design"] = 1

        # 3stage peptide sweep across [8..25]: 8, 12, 16 all share bucket 96 with 2 models in Stage 3!
        with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "on"}):
            rt_3s = cdu.TrajectoryDesignRuntime(max_cached_lengths=3, length_range=(8, 25))
            traces: list[int] = []
            for idx, b_len in enumerate((8, 12, 16)):
                m = rt_3s.prepare(ubq, "A", None, b_len, 40 + idx, 0.95, pep_settings)
                self.assertTrue(af2_padding.is_padded_design_model(m))
                self.assertEqual(m._fbc_padded_capacity, 96)
                self.assertEqual(rt_3s.last_prepare_fresh, idx == 0)
                if idx == 0:
                    _attach_synthetic_runner(m, traces)
                    m._model_params = [{}, {}]
                    m._model_names = ["model_1_multimer_v3", "model_2_multimer_v3"]
                m.design_3stage(
                    soft_iters=2,
                    temp_iters=2,
                    hard_iters=1,
                    num_models=1,
                    models=[0, 1],
                    sample_models=False,
                    save_best=True,
                    verbose=False,
                )
                self.assertEqual(len(m.get_seq(get_best=True)[0]), b_len)
                self.assertEqual(m._lengths, [76, b_len])
                self.assertEqual(
                    float(np.max(np.abs(np.asarray(m._params["seq"])[:, b_len:, :]))), 0.0
                )
            raw_grad = getattr(m._model["grad_fn"], "_fbc_compile_lock_orig", m._model["grad_fn"])
            self.assertEqual(raw_grad._cache_size(), 1, "3stage grad_fn recompiled across peptide lengths/stages!")

        # 2stage & greedy single-JIT reuse across two lengths in one bucket
        for alg in ("2stage", "greedy"):
            s_alg = dict(pep_settings, design_algorithm=alg)
            with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_DESIGN": "on"}):
                rt_a = cdu.TrajectoryDesignRuntime(max_cached_lengths=3, length_range=(8, 25))
                for idx, b_len in enumerate((10, 18)):
                    m = rt_a.prepare(ubq, "A", None, b_len, 80 + idx, 0.95, s_alg)
                    self.assertTrue(af2_padding.is_padded_design_model(m))
                    self.assertEqual(m._fbc_padded_capacity, 96)
                    self.assertEqual(rt_a.last_prepare_fresh, idx == 0)
                    if idx == 0:
                        _attach_synthetic_runner(m, [])
                    if alg == "2stage":
                        m.design_pssm_semigreedy(
                            soft_iters=2, hard_iters=1, tries=2, models=[0], num_models=1,
                            sample_models=False, ramp_models=False, save_best=True, verbose=False,
                        )
                    else:
                        m.design_semigreedy(
                            iters=2, tries=2, models=[0], num_models=1,
                            sample_models=False, save_best=True, verbose=False,
                        )
                    self.assertEqual(len(m.get_seq(get_best=True)[0]), b_len)
                raw_fn = getattr(m._model["fn"], "_fbc_compile_lock_orig", m._model["fn"])
                self.assertEqual(raw_fn._cache_size(), 1, f"{alg} fn recompiled across lengths!")


if __name__ == "__main__":
    unittest.main()
