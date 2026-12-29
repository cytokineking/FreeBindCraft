# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

from __future__ import annotations

import copy
import unittest
import jax
import jax.numpy as jnp
import numpy as np
import os
from pathlib import Path
import sys

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from functions import metal_batched_design as mbd
from functions import colabdesign_utils as cdu
from functions import metal_batched_val as mbv

def _is_metal_backend() -> bool:
    try:
        return jax.default_backend().lower() == "metal"
    except Exception:
        return False

def _make_base_settings(**overrides) -> dict:
    cfg = {
        "design_algorithm": "4stage",
        "soft_iterations": 4,
        "temporary_iterations": 2,
        "hard_iterations": 2,
        "greedy_iterations": 2,
        "greedy_percentage": 25,
        "num_recycles_design": 1,
        "optimise_beta": False,
        "optimise_beta_extra_soft": 0,
        "optimise_beta_extra_temp": 0,
        "optimise_beta_recycles_design": 3,
        "save_design_animations": False,
        "save_design_trajectory_plots": False,
        "save_trajectory_pickle": False,
        "omit_AAs": "C",
    }
    cfg.update(overrides)
    return cfg

class _FakeColabDesignAFModel:
    """Synthetic ColabDesign-compatible model honoring ``(params, model_params, inputs, key)``."""

    def __init__(
        self,
        *,
        target_len: int = 5,
        binder_len: int = 6,
        num_models: int = 2,
        num_recycles: int = 1,
        optimizer: str = "sgd",
        learning_rate: float = 0.1,
        norm_seq_grad: bool = True,
        with_prev_fn: bool = True,
        loss_hook=None,
        grad_hook=None,
    ) -> None:
        self.protocol = "binder"
        self._num = 1
        self._target_len = target_len
        self._binder_len = binder_len
        self._len = binder_len
        self._lengths = [target_len, binder_len]
        total_len = target_len + binder_len
        self._total_len = total_len
        self._args = {
            "optimizer": optimizer,
            "best_metric": "loss",
            "alphabet_size": 20,
            "use_dgram": False,
            "use_initial_guess": False,
            "use_initial_atom_pos": False,
            "recycle_mode": "last",
            "debug": False,
        }
        self.opt = {
            "soft": 0.0,
            "hard": 0.0,
            "temp": 1.0,
            "alpha": 2.0,
            "dropout": True,
            "pssm_hard": True,
            "learning_rate": learning_rate,
            "norm_seq_grad": norm_seq_grad,
            "num_recycles": num_recycles,
            "fape_cutoff": 10.0,
            "weights": {"plddt": 0.5, "pae": 0.25, "i_pae": 0.25, "i_con": 0.1},
        }
        bias = np.zeros((binder_len, 20), dtype=np.float32)
        bias[:, 4] = -1e4  # Omit Cys.
        self._inputs = {
            "residue_index": np.arange(total_len, dtype=np.int32),
            "aatype_target": np.arange(target_len, dtype=np.int32) % 20,
            "bias": bias,
            "opt": copy.deepcopy(self.opt),
            "prev": {
                "prev_msa": np.zeros((total_len, 4), dtype=np.float32),
                "prev_pos": np.zeros((total_len, 3), dtype=np.float32),
            },
        }
        self._params = {"seq": np.zeros((1, binder_len, 20), dtype=np.float32)}
        self._model_names = [f"model_{i + 1}_multimer_v3" for i in range(num_models)]
        self._model_params = [
            {
                "w": jnp.linspace(-0.4, 0.9, 20, dtype=jnp.float32) + 0.15 * i,
                "b": jnp.asarray(0.2 + 0.05 * i, dtype=jnp.float32),
            }
            for i in range(num_models)
        ]
        self.loss_hook = loss_hook
        self.grad_hook = grad_hook
        self.grad_trace_calls = 0
        self.fn_trace_calls = 0
        self.prev_trace_calls = 0
        self._model = self._build_model_dict(with_prev_fn=with_prev_fn)

    def _core_forward(self, params, model_params, inputs, key):
        opt = inputs["opt"]
        k_noise, _k_rest = jax.random.split(key)
        seq_in = params["seq"]
        logits = seq_in * opt["alpha"] + inputs["bias"][None, :, :]
        soft = jax.nn.softmax(logits / jnp.maximum(opt["temp"], jnp.float32(1e-4)), axis=-1)
        hard_idx = jnp.argmax(soft, axis=-1)
        hard = jax.nn.one_hot(hard_idx, 20, dtype=jnp.float32)
        hard = jax.lax.stop_gradient(hard - soft) + soft
        pseudo = opt["soft"] * soft + (1.0 - opt["soft"]) * seq_in
        pseudo = opt["hard"] * hard + (1.0 - opt["hard"]) * pseudo

        # Combine sequence signal with recycled prev state and per-slot RNG dropout noise.
        noise = jax.random.normal(k_noise, pseudo.shape, dtype=jnp.float32) * 0.02
        eff = pseudo + jnp.where(opt["dropout"], noise, jnp.float32(0.0))
        prev_msa = inputs["prev"]["prev_msa"]
        prev_pos = inputs["prev"]["prev_pos"]
        prev_bonus = jnp.mean(prev_msa) * 0.05 + jnp.mean(prev_pos) * 0.02

        binder_score = jnp.sum(eff[0] * model_params["w"][None, :], axis=-1) + model_params["b"] + prev_bonus
        target_score = jnp.full((self._target_len,), 0.85, dtype=jnp.float32)
        all_scores = jnp.concatenate([target_score, binder_score], axis=0)
        plddt = jax.nn.sigmoid(all_scores)
        binder_plddt = jnp.mean(plddt[self._target_len :])
        i_ptm = jax.nn.sigmoid(jnp.mean(binder_score) + 0.1)
        ptm = 0.5 * (i_ptm + jnp.mean(plddt))
        pae = (1.0 - jnp.outer(plddt, plddt)) * 10.0
        i_pae = jnp.mean(pae[: self._target_len, self._target_len :]) / 31.0
        i_con = jnp.float32(2.5) - i_ptm

        losses = {
            "plddt": jnp.float32(1.0) - binder_plddt,
            "pae": jnp.mean(pae) / 31.0,
            "i_pae": i_pae,
            "i_con": i_con,
        }
        w = opt["weights"]
        loss = sum(losses[k] * w.get(k, 1.0) for k in losses)
        if self.loss_hook is not None:
            loss, plddt, i_ptm, losses = self.loss_hook(params, inputs, key, loss, plddt, i_ptm, losses)

        next_prev = {
            "prev_msa": jnp.broadcast_to(all_scores[:, None], (self._total_len, 4)),
            "prev_pos": jnp.broadcast_to(all_scores[:, None], (self._total_len, 3)),
        }
        aux = {
            "seq": {"input": seq_in, "logits": logits, "soft": soft, "hard": hard, "pseudo": pseudo},
            "plddt": plddt,
            "ptm": ptm,
            "i_ptm": i_ptm,
            "pae": pae,
            "atom_positions": jnp.zeros((self._total_len, 37, 3), dtype=jnp.float32),
            "atom_mask": jnp.ones((self._total_len, 37), dtype=jnp.float32),
            "aatype": jnp.zeros((self._total_len,), dtype=jnp.int32),
            "residue_index": inputs["residue_index"],
            "losses": losses,
            "prev": next_prev,
            "cmap": jnp.zeros((self._total_len, self._total_len), dtype=jnp.float32),
            "i_cmap": jnp.zeros((self._total_len, self._total_len), dtype=jnp.float32),
        }
        return loss, aux

    def _build_model_dict(self, *, with_prev_fn: bool) -> dict:
        outer = self

        def _model_fn(params, model_params, inputs, key):
            outer.fn_trace_calls += 1
            return outer._core_forward(params, model_params, inputs, key)

        vg_raw = jax.value_and_grad(_model_fn, has_aux=True, argnums=0)

        def _grad_fn(params, model_params, inputs, key):
            outer.grad_trace_calls += 1
            (loss, aux), grad = vg_raw(params, model_params, inputs, key)
            if outer.grad_hook is not None:
                loss, grad = outer.grad_hook(params, inputs, key, loss, grad)
            return (loss, aux), grad

        d = {
            "grad_fn": jax.jit(_grad_fn),
            "fn": jax.jit(_model_fn),
        }
        if with_prev_fn:
            def _prev_fn(params, model_params, inputs, key):
                outer.prev_trace_calls += 1
                _, aux = outer._core_forward(params, model_params, inputs, key)
                return aux["prev"]

            d["prev_fn"] = jax.jit(_prev_fn)
        return d

def _make_synthetic_af2_model(
    *,
    target_len: int = 8,
    binder_len: int = 6,
    capacity: int | None = None,
    protocol: str = "binder",
    num_recycles: int = 2,
    use_multimer: bool = False,
    use_initial_atom_pos: bool = False,
    stochastic_key_term: float = 0.0,
    with_prev_fn: bool = False,
    subbatch_size: int | None = None,
    trace_counter: list[int] | None = None,
    score_by_first_aa: dict[int, dict[str, float]] | None = None,
):
    """Build a ColabDesign-compatible fake model exercising real JAX jit/vmap/fori_loop."""
    is_padded = capacity is not None
    real_total = binder_len if protocol == "hallucination" else (target_len + binder_len)
    total_len = int(capacity) if is_padded else real_total
    cap_seq_len = (total_len - target_len) if (is_padded and protocol == "binder") else (total_len if is_padded else binder_len)

    seq_mask = np.zeros((total_len,), dtype=np.float32)
    seq_mask[:real_total] = 1.0
    res_idx = np.arange(total_len, dtype=np.int32)
    asym_id = np.full((total_len,), 255 if is_padded else 0, dtype=np.int32)
    if protocol == "binder":
        asym_id[:target_len] = 0
        asym_id[target_len:real_total] = 1
    else:
        asym_id[:real_total] = 0

    def _compute_forward(params, model_params, inputs, key):
        if trace_counter is not None:
            trace_counter.append(1)
        seq = jnp.asarray(params["seq"], dtype=jnp.float32)[0]  # (cap_seq_len, 20)
        aa_ids = jnp.arange(20, dtype=jnp.float32)
        seq_idx = jnp.sum(seq * aa_ids[None, :], axis=-1)  # (cap_seq_len,)
        if protocol == "binder":
            full_idx = jnp.concatenate([jnp.zeros((target_len,), dtype=jnp.float32), seq_idx], axis=0)
        else:
            full_idx = seq_idx
        prev = inputs["prev"]
        prev_pos = jnp.asarray(prev["prev_pos"], dtype=jnp.float32)
        prev_msa = jnp.asarray(prev["prev_msa_first_row"], dtype=jnp.float32)
        prev_pair = jnp.asarray(prev["prev_pair"], dtype=jnp.float32)
        smask = jnp.asarray(inputs["seq_mask"], dtype=jnp.float32)

        key_noise = jax.random.normal(key, (total_len,), dtype=jnp.float32) * jnp.float32(stochastic_key_term)
        scale = jnp.asarray(model_params["scale"], dtype=jnp.float32)
        bias = jnp.asarray(model_params["bias"], dtype=jnp.float32)
        prev_contrib = jnp.mean(prev_msa, axis=-1) * jnp.float32(0.05)
        raw_feat = (full_idx * jnp.float32(0.04) + prev_contrib + key_noise) * scale + bias
        plddt = jax.nn.sigmoid(raw_feat * jnp.float32(1.5)) * smask
        b_mask = jnp.asarray(inputs.get("_fbc_pad_binder_mask", smask), dtype=jnp.float32) * smask
        plddt_loss = jnp.float32(1.0) - jnp.sum(plddt * b_mask) / jnp.maximum(jnp.sum(b_mask), jnp.float32(1.0))
        ptm = jnp.clip(jnp.sum(plddt * smask) / jnp.maximum(jnp.sum(smask), jnp.float32(1.0)), 0.0, 1.0)
        i_ptm = jnp.clip(ptm * jnp.float32(0.92), 0.0, 1.0)
        pae = (jnp.float32(5.0) + jnp.abs(raw_feat[:, None] - raw_feat[None, :]) * jnp.float32(3.0)) * (smask[:, None] * smask[None, :])
        loss_pae = jnp.sum(pae) / jnp.maximum(jnp.sum(smask) ** 2, jnp.float32(1.0))
        loss_ipae = loss_pae * jnp.float32(1.1)

        if use_initial_atom_pos and "initial_atom_pos" in inputs:
            pos_seed = jnp.asarray(inputs["initial_atom_pos"], dtype=jnp.float32)
        else:
            pos_seed = prev_pos
        delta = raw_feat[:, None, None] * jnp.float32(0.1)
        atom_positions = (pos_seed + delta) * smask[:, None, None]
        atom_mask = jnp.broadcast_to(smask[:, None], (total_len, 37))
        next_prev = {
            "prev_msa_first_row": (prev_msa + raw_feat[:, None] * jnp.float32(0.2)) * smask[:, None],
            "prev_pair": (prev_pair + jnp.float32(0.01) * (raw_feat[:, None, None] + raw_feat[None, :, None])) * (smask[:, None, None] * smask[None, :, None]),
            "prev_pos": atom_positions,
        }
        aatype = jnp.round(full_idx).astype(jnp.int32) * (smask > 0).astype(jnp.int32)
        losses = {"plddt": plddt_loss, "pae": loss_pae}
        if protocol == "binder":
            losses["i_pae"] = loss_ipae
        aux = {
            "atom_positions": atom_positions,
            "atom_mask": atom_mask,
            "residue_index": jnp.asarray(inputs["residue_index"], dtype=jnp.int32),
            "aatype": aatype,
            "plddt": plddt,
            "pae": pae,
            "ptm": ptm,
            "i_ptm": i_ptm,
            "prev": next_prev,
            "losses": losses,
        }
        return plddt_loss, aux

    jitted_fn = jax.jit(_compute_forward)
    jitted_prev = jax.jit(lambda p, mp, inp, k: _compute_forward(p, mp, inp, k)[1]["prev"])

    class _FakeAF2:
        def __init__(self):
            self.protocol = protocol
            self._num = 1
            self._target_len = target_len if protocol == "binder" else 0
            self._binder_len = binder_len
            self._len = binder_len
            self._lengths = [target_len, binder_len] if protocol == "binder" else [binder_len]
            self._cfg = {"model": {"global_config": {"subbatch_size": subbatch_size}}}
            self._args = {
                "recycle_mode": "last",
                "clear_prev": True,
                "debug": False,
                "use_multimer": use_multimer,
                "use_dgram": False,
                "use_initial_guess": False,
                "use_initial_atom_pos": use_initial_atom_pos,
                "use_templates": protocol == "binder",
                "alphabet_size": 20,
                "shuffle_first": False,
            }
            self.opt = {"num_recycles": num_recycles, "hard": True, "soft": False, "temp": 1, "dropout": False, "pssm_hard": True}
            self._params = {"seq": np.zeros((1, cap_seq_len, 20), dtype=np.float32)}
            self._inputs = {
                "residue_index": res_idx,
                "seq_mask": seq_mask,
                "asym_id": asym_id,
                "bias": np.zeros((cap_seq_len, 20), dtype=np.float32),
            }
            if is_padded:
                self._fbc_padded_validation = True
                self._fbc_padded_capacity = total_len
                self._fbc_cap_seq_len = cap_seq_len
                self._fbc_real_total_len = real_total
                self._fbc_real_binder_len = binder_len
                self._fbc_real_target_len = target_len if protocol == "binder" else 0
                bmask = np.zeros((total_len,), dtype=np.float32)
                if protocol == "binder":
                    bmask[target_len:real_total] = 1.0
                else:
                    bmask[:real_total] = 1.0
                self._inputs["_fbc_pad_binder_mask"] = bmask
            self._model_params = [
                {"scale": jnp.float32(1.0), "bias": jnp.float32(0.1)},
                {"scale": jnp.float32(1.2), "bias": jnp.float32(-0.05)},
            ]
            self._model = {"fn": jitted_fn}
            if with_prev_fn:
                self._model["prev_fn"] = jitted_prev
            self._callbacks = {"model": {"pre": [], "post": [], "loss": []}}
            self._rng = jax.random.PRNGKey(0)
            self.key = self._next_key
            self.aux = {}
            self.saved_pdbs = []
            self.predict_calls = []

        def _next_key(self):
            self._rng, sub = jax.random.split(self._rng)
            return sub

        def set_seq(self, seq=None, **kwargs):
            if seq is not None:
                clean = seq.upper()
                self._params["seq"] = mbv.encode_binder_sequence_one_hot(
                    clean,
                    cap_seq_len=cap_seq_len,
                    num_seq=1,
                    alphabet_size=20,
                    real_binder_len=binder_len if is_padded else None,
                )

        def predict(self, seq=None, models=None, num_recycles=None, verbose=False, **kwargs):
            if seq is not None:
                self.set_seq(seq)
            mnum = int(models[0]) if models else 0
            n_rec = int(self.opt["num_recycles"] if num_recycles is None else num_recycles)
            self.predict_calls.append((mnum, n_rec))
            dev = jax.devices()[0]
            prev, init_pos = cdu._build_initial_recycle_state(self, dev)
            inp = dict(self._inputs)
            inp["opt"] = dict(self.opt, hard=True, soft=False, temp=1, dropout=False, pssm_hard=True)
            inp["prev"] = prev
            if use_initial_atom_pos and init_pos is not None:
                inp["initial_atom_pos"] = init_pos
            loss, aux = None, None
            for _ in range(n_rec + 1):
                k = self.key()
                loss, aux = self._model["fn"](self._params, self._model_params[mnum], inp, k)
                inp["prev"] = aux["prev"]
                if use_initial_atom_pos:
                    inp["initial_atom_pos"] = aux["prev"]["prev_pos"]
            if is_padded:
                from functions.af2_padding import crop_validation_aux

                aux = crop_validation_aux(aux, real_total=real_total, real_binder_len=binder_len)
            log = {k: float(v) for k, v in aux["losses"].items()}
            log["plddt"] = float(1.0 - log["plddt"])
            log["ptm"] = float(aux["ptm"])
            log["i_ptm"] = float(aux["i_ptm"])
            log["loss"] = float(loss)
            aux["log"] = log
            self.aux = aux

        def save_pdb(self, filename, aux=None, **kwargs):
            data = aux["all"] if aux is not None else {k: np.expand_dims(np.asarray(self.aux[k]), 0) for k in ("aatype", "residue_index", "atom_positions", "atom_mask", "plddt")}
            self.saved_pdbs.append((filename, copy.deepcopy({k: np.asarray(v) for k, v in data.items()})))
            Path(filename).write_text(f"MOCK_PDB {data['atom_positions'].shape[1]}\n", encoding="utf-8")

    return _FakeAF2()

class TestMetalBatchedDesignParity(unittest.TestCase):
    def _run_parity_case(self, batch_size: int, optimizer: str) -> None:
        settings = _make_base_settings()
        specs = [
            mbd.BatchedTrajectorySpec(
                design_name=f"b_{i}",
                length=6,
                seed=100 + i,
                helicity_value=-0.3,
            )
            for i in range(batch_size)
        ]
        batched_model = _FakeColabDesignAFModel(optimizer=optimizer, learning_rate=0.15, num_recycles=1)
        engine = mbd.MetalBatchedDesignEngine(batched_model, batch_size=batch_size, keep_heavy_aux=False)
        batched_outcomes = mbd.run_batched_design_wave(
            batched_model,
            specs,
            settings,
            engine=engine,
            design_models=[0, 1],
            bypass_gates=True,
            seed=42,
        )
        self.assertEqual(len(batched_outcomes), batch_size)
        # Heavy unread aux tensors must be stripped inside jit(vmap) when keep_heavy_aux=False.
        for out in batched_outcomes:
            for hk in ("prev", "cmap", "i_cmap"):
                self.assertNotIn(hk, out.best_aux)
            self.assertEqual(len(out.sequence), 6)
            # Adapter matches bindcraft.py expectations.
            self.assertEqual(out.trajectory.get_seq(get_best=True)[0], out.sequence)
            self.assertIn("terminate", out.trajectory.aux["log"])
            self.assertIn("exit_gate", out.trajectory.aux["log"])

        # Independent T=1 scalar reference runs using identical seed & wave schedule.
        for i, spec in enumerate(specs):
            ref_model = _FakeColabDesignAFModel(optimizer=optimizer, learning_rate=0.15, num_recycles=1)
            ref_out = mbd.run_batched_design_wave(
                ref_model,
                [spec],
                settings,
                batch_size=1,
                design_models=[0, 1],
                bypass_gates=True,
                seed=42,
            )[0]
            np.testing.assert_allclose(
                batched_outcomes[i].best_params["seq"],
                ref_out.best_params["seq"],
                rtol=0.0,
                atol=1e-5,
            )
            self.assertEqual(batched_outcomes[i].sequence, ref_out.sequence)
            self.assertEqual(len(batched_outcomes[i].log_history), len(ref_out.log_history))
            for b_log, r_log in zip(batched_outcomes[i].log_history, ref_out.log_history):
                self.assertAlmostEqual(b_log["loss"], r_log["loss"], places=5)
                self.assertAlmostEqual(b_log["plddt"], r_log["plddt"], places=5)

    def test_nan_and_inf_slot_isolation_in_t4_wave(self):
        settings = _make_base_settings(soft_iterations=3, temporary_iterations=2, hard_iterations=1, greedy_iterations=0)
        specs = [mbd.BatchedTrajectorySpec(f"iso_{i}", 6, 200 + i) for i in range(4)]
        # Deterministic markers on initial seq[0, 0, 0] to poison slot 0 (NaN grad) and slot 2 (Inf loss).
        init_seqs = []
        for i in range(4):
            arr = np.zeros((1, 6, 20), dtype=np.float32)
            arr[0, 0, 0] = float(i + 1) * 0.1
            init_seqs.append({"seq": arr})
        specs = [
            mbd.BatchedTrajectorySpec(f"iso_{i}", 6, 200 + i, initial_params=init_seqs[i])
            for i in range(4)
        ]
        slot0_marker = init_seqs[0]["seq"][0, 0, 0]
        slot2_marker = init_seqs[2]["seq"][0, 0, 0]

        def _poison_grad(params, _inputs, _key, loss, grad):
            is_s0 = jnp.isclose(params["seq"][0, 0, 0], slot0_marker, atol=1e-4)
            is_s2 = jnp.isclose(params["seq"][0, 0, 0], slot2_marker, atol=1e-4)
            bad_loss = jnp.where(is_s2, jnp.asarray(jnp.inf, dtype=jnp.float32), loss)
            bad_grad = jax.tree_util.tree_map(
                lambda g: jnp.where(is_s0, jnp.full_like(g, jnp.nan), g),
                grad,
            )
            return bad_loss, bad_grad

        poisoned_model = _FakeColabDesignAFModel(grad_hook=_poison_grad, num_recycles=1)
        out_b = mbd.run_batched_design_wave(
            poisoned_model, specs, settings, batch_size=4, design_models=[0], bypass_gates=True, seed=12
        )
        self.assertEqual(out_b[0].failed_reason, "nonfinite_gradient")
        self.assertEqual(out_b[0].exit_gate, "NONFINITE")
        self.assertEqual(out_b[0].terminated, "LowConfidence")
        self.assertEqual(out_b[0].nonfinite_skips, 1)

        self.assertEqual(out_b[2].failed_reason, "nonfinite_gradient")
        self.assertEqual(out_b[2].exit_gate, "NONFINITE")
        self.assertEqual(out_b[2].terminated, "LowConfidence")
        self.assertEqual(out_b[2].nonfinite_skips, 1)

        # Healthy slots 1 and 3 match clean isolated scalar runs.
        for healthy_idx in (1, 3):
            self.assertIsNone(out_b[healthy_idx].failed_reason)
            self.assertEqual(out_b[healthy_idx].terminated, "")
            self.assertEqual(out_b[healthy_idx].nonfinite_skips, 0)
            clean_model = _FakeColabDesignAFModel(num_recycles=1)
            ref = mbd.run_batched_design_wave(
                clean_model,
                [specs[healthy_idx]],
                settings,
                batch_size=1,
                design_models=[0],
                bypass_gates=True,
                seed=12,
            )[0]
            np.testing.assert_allclose(
                out_b[healthy_idx].best_params["seq"], ref.best_params["seq"], atol=1e-5
            )

    def test_partial_wave_padding_zero_recompilation_and_clear_cache(self):
        settings = _make_base_settings(soft_iterations=2, temporary_iterations=1, hard_iterations=1, greedy_iterations=1)
        full_specs = [mbd.BatchedTrajectorySpec(f"w1_{i}", 6, 400 + i) for i in range(4)]
        partial_specs = [mbd.BatchedTrajectorySpec(f"w2_{i}", 6, 500 + i) for i in range(2)]
        single_spec = [mbd.BatchedTrajectorySpec("w3_0", 6, 600)]

        model = _FakeColabDesignAFModel(num_recycles=1)
        engine = mbd.MetalBatchedDesignEngine(model, batch_size=4)
        out1 = mbd.run_batched_design_wave(
            model, full_specs, settings, engine=engine, design_models=[0, 1], bypass_gates=True, seed=9
        )
        grad_traces_1 = model.grad_trace_calls
        fn_traces_1 = model.fn_trace_calls
        prev_traces_1 = model.prev_trace_calls
        self.assertEqual(len(out1), 4)
        self.assertGreater(engine.cache_info()["entries"], 0)

        out2 = mbd.run_batched_design_wave(
            model, partial_specs, settings, engine=engine, design_models=[0, 1], bypass_gates=True, seed=9
        )
        out3 = mbd.run_batched_design_wave(
            model, single_spec, settings, engine=engine, design_models=[0, 1], bypass_gates=True, seed=9
        )
        self.assertEqual(len(out2), 2)
        self.assertEqual(len(out3), 1)
        self.assertEqual(model.grad_trace_calls, grad_traces_1)
        self.assertEqual(model.fn_trace_calls, fn_traces_1)
        self.assertEqual(model.prev_trace_calls, prev_traces_1)

        # Partial wave outputs must match isolated T=1 scalar runs.
        for sp, got in zip(partial_specs, out2):
            ref_m = _FakeColabDesignAFModel(num_recycles=1)
            ref = mbd.run_batched_design_wave(
                ref_m, [sp], settings, batch_size=1, design_models=[0, 1], bypass_gates=True, seed=9
            )[0]
            np.testing.assert_allclose(got.best_params["seq"], ref.best_params["seq"], atol=1e-5)
            self.assertEqual(got.sequence, ref.sequence)

        engine.clear_cache()
        self.assertEqual(engine.cache_info()["entries"], 0)

    @unittest.skipUnless(_is_metal_backend(), "requires Metal GPU")
    def test_live_metal_t2_t4_parity(self):
        from functions import metal_utils

        caps = metal_utils.metal_plugin_capabilities()
        if not (caps & 0x80):
            self.skipTest(f"Metal plugin lacks native batched FFI cap 0x80 (caps={hex(caps)})")
        for bs in (2, 4):
            self._run_parity_case(bs, "adam")

class MetalBatchedValUnitTests(unittest.TestCase):
    def test_vmap_vs_scalar_parity_unpadded_padded_and_key_isolation(self):
        for capacity, use_init_pos, with_prev in ((None, False, False), (None, True, True), (20, False, True)):
            with self.subTest(capacity=capacity, use_init_pos=use_init_pos, with_prev=with_prev):
                model = _make_synthetic_af2_model(
                    target_len=7,
                    binder_len=5,
                    capacity=capacity,
                    num_recycles=2,
                    use_initial_atom_pos=use_init_pos,
                    stochastic_key_term=0.25,
                    with_prev_fn=with_prev,
                )
                seqs = ["ACDEF", "GHIKL", "MNPQR", "STVWY", "KLMNP"]
                names = [f"d_mpnn{i}" for i in range(1, 6)]
                scalar_refs = []
                keys_per_cand = []
                for s, nm in zip(seqs, names):
                    kg_ref = mbv.make_candidate_validation_key_gen(77, nm, "complex")
                    model.key = kg_ref
                    model.predict(seq=s, models=[0], num_recycles=2, verbose=False)
                    scalar_refs.append((copy.deepcopy(model.aux["log"]), {k: np.asarray(model.aux[k]) for k in ("atom_positions", "atom_mask", "plddt", "pae", "ptm", "i_ptm")}))
                    kg_bat = mbv.make_candidate_validation_key_gen(77, nm, "complex")
                    keys_per_cand.append(jnp.stack([kg_bat() for _ in range(3)]))

                got = mbv.run_batched_validation_model(
                    model, seqs, model_num=0, num_recycles=2, keys_per_candidate=keys_per_cand, batch_size=4
                )
                for (ref_log, ref_arrs), (got_log, got_aux) in zip(scalar_refs, got):
                    for k in ("plddt", "ptm", "i_ptm", "pae", "i_pae"):
                        self.assertAlmostEqual(got_log[k], ref_log[k], places=5)
                    expected_len = 12
                    self.assertEqual(got_aux["atom_positions"].shape[0], expected_len)
                    self.assertEqual(got_aux["pae"].shape, (expected_len, expected_len))
                    np.testing.assert_allclose(got_aux["atom_positions"], ref_arrs["atom_positions"], atol=1e-5, rtol=0.0)
                    np.testing.assert_allclose(got_aux["plddt"], ref_arrs["plddt"], atol=1e-5, rtol=0.0)
                    np.testing.assert_allclose(got_aux["pae"], ref_arrs["pae"], atol=1e-5, rtol=0.0)

                # Perturb slot 2 sequence & key: slots 0, 1, 3 must remain strictly identical.
                pert_seqs = list(seqs[:4])
                pert_seqs[2] = "YYYYY"
                pert_keys = list(keys_per_cand[:4])
                pert_keys[2] = jnp.stack([jax.random.PRNGKey(999 + i) for i in range(3)])
                got_pert = mbv.run_batched_validation_model(
                    model, pert_seqs, model_num=0, num_recycles=2, keys_per_candidate=pert_keys, batch_size=4
                )
                for slot in (0, 1, 3):
                    np.testing.assert_allclose(got_pert[slot][1]["atom_positions"], got[slot][1]["atom_positions"], atol=0.0, rtol=0.0)
                self.assertGreater(float(np.max(np.abs(got_pert[2][1]["atom_positions"] - got[2][1]["atom_positions"]))), 1e-4)

@unittest.skipUnless(jax.default_backend().lower() == "metal", "requires Metal GPU")
class MetalBatchedValLiveParityTests(unittest.TestCase):
    def test_live_metal_complex_b2_and_monomer_b4_b10_parity(self):
        from functions import metal_utils

        caps = metal_utils.metal_plugin_capabilities()
        if not (caps & mbv.CAP_NATIVE_BATCHED_FFI):
            self.skipTest(f"Metal plugin caps={hex(caps)} lacks native batched FFI (0x80)")

        for protocol, batch_w, t_len, b_len in (("binder", 2, 16, 12), ("hallucination", 4, 0, 12), ("hallucination", 10, 0, 12)):
            with self.subTest(protocol=protocol, batch_w=batch_w):
                model = _make_synthetic_af2_model(
                    target_len=t_len,
                    binder_len=b_len,
                    protocol=protocol,
                    num_recycles=1,
                    stochastic_key_term=0.1,
                )
                alphabet = "ARNDCQEGHILKMFPSTWYV"
                seqs = ["".join(alphabet[(i + j) % 20] for j in range(b_len)) for i in range(batch_w)]
                refs = []
                keys = []
                for i, s in enumerate(seqs):
                    kg_r = mbv.make_candidate_validation_key_gen(2026, f"live_{i}", protocol)
                    model.key = kg_r
                    model.predict(seq=s, models=[0], num_recycles=1, verbose=False)
                    refs.append(copy.deepcopy(model.aux["log"]))
                    kg_b = mbv.make_candidate_validation_key_gen(2026, f"live_{i}", protocol)
                    keys.append(jnp.stack([kg_b() for _ in range(2)]))

                got = mbv.run_batched_validation_model(
                    model, seqs, model_num=0, num_recycles=1, keys_per_candidate=keys, batch_size=batch_w
                )
                for ref_log, (got_log, _aux) in zip(refs, got):
                    for k in ("plddt", "ptm", "i_ptm", "pae"):
                        self.assertAlmostEqual(got_log[k], ref_log[k], places=4)

if __name__ == "__main__":
    unittest.main()
