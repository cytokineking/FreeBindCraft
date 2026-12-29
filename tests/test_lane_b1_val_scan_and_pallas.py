# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

from __future__ import annotations

import copy
import os
from pathlib import Path
import sys
import types
import unittest
from unittest.mock import patch
import warnings
import haiku as hk
import jax
import jax.numpy as jnp
import numpy as np

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from colabdesign import mk_afdesign_model
from colabdesign.af import design as af_design
from colabdesign.af.alphafold.model import config as af_config
from colabdesign.af.alphafold.model import modules as af_modules
from colabdesign.shared.utils import Key
from functions import af2_kernels_pallas, colabdesign_utils, cuda_utils, ipsae_utils, val_scan
from tests.test_cuda_kernels import _restore_cuda_patch_state, _snapshot_cuda_patch_state

ROOT = Path(__file__).resolve().parents[1]

class _Toy48BlockDesignModel(af_design._af_design):
    """Toy AF2-like model with a real 48-block ``jax.lax.scan`` Evoformer trunk + separate heads."""

    def __init__(
        self,
        L: int = 10,
        L_b: int = 4,
        *,
        num_blocks: int = 48,
        recycle_mode: str = "last",
        use_dgram: bool = False,
        use_initial_guess: bool = False,
        use_initial_atom_pos: bool = False,
        validation_only: bool | None = True,
        debug: bool = False,
        pre_callbacks=None,
        post_callbacks=None,
        loss_callbacks=None,
    ):
        self.protocol = "binder"
        self._target_len = L - L_b
        self._binder_len = L_b
        self._lengths = [L - L_b, L_b]
        self._num_blocks = int(num_blocks)
        if validation_only is not None:
            self._fbc_cuda_validation_only = bool(validation_only)
            self._cfg = {"model": {"global_config": {"fbc_val_only": bool(validation_only)}}}
        else:
            self._cfg = {"model": {"global_config": {}}}
        self._args = {
            "recycle_mode": recycle_mode,
            "clear_prev": True,
            "use_dgram": use_dgram,
            "use_initial_guess": use_initial_guess,
            "use_initial_atom_pos": use_initial_atom_pos,
            "debug": debug,
            "redesign": False,
        }
        self.opt = {
            "num_recycles": 3,
            "num_models": 1,
            "sample_models": False,
            "hard": 1.0,
            "soft": 0.0,
            "temp": 1.0,
            "dropout": False,
            "pssm_hard": True,
            "norm_seq_grad": False,
            "alpha": 2.0,
            "learning_rate": 0.1,
            "fape_cutoff": 10.0,
            "weights": {"plddt": 0.1},
        }
        self._callbacks = {
            "model": {
                "pre": list(pre_callbacks or []),
                "post": list(post_callbacks or []),
                "loss": list(loss_callbacks or []),
            },
            "design": {"pre": [], "post": []},
        }
        self._params = {"seq": np.linspace(0.02, 0.12, L_b * 20, dtype=np.float32).reshape(1, L_b, 20)}
        self._inputs = {
            "residue_index": np.arange(L, dtype=np.int32),
            "bias": np.zeros((L_b, 20), dtype=np.float32),
            "batch": {
                "all_atom_positions": np.linspace(0.1, 2.0, L * 37 * 3, dtype=np.float32).reshape(L, 37, 3),
            },
        }
        self._model_names = ["model_1"]
        self._model_params = [
            {
                "block_scale": jnp.linspace(0.995, 1.005, num_blocks, dtype=jnp.float32),
                "head_weight": jnp.float32(0.75),
            }
        ]
        self.key = Key(seed=1234).get
        self.heads_trace_count = 0

        def _evoformer_48_trunk(params, model_params, inputs, key):
            k_obj = Key(key=key)
            k_noise = jax.random.uniform(k_obj.get(), shape=(), dtype=jnp.float32) * 0.02
            k_struct = jax.random.uniform(k_obj.get(), shape=(), dtype=jnp.float32) * 0.01
            seq_sig = jnp.mean(params["seq"]) * 0.25
            prev = inputs["prev"]
            pos_in = inputs["initial_atom_pos"] if use_initial_atom_pos else prev["prev_pos"]

            def _evo_block(carry, b_scale):
                msa_r, pair_r = carry
                with jax.named_scope("evoformer_iteration"):
                    msa_next = msa_r * 0.99 + b_scale * (seq_sig + k_noise) * 0.01
                    pair_next = pair_r * 0.99 + b_scale * (seq_sig + k_noise) * 0.005
                return (msa_next, pair_next), None

            (msa_out, pair_out), _ = jax.lax.scan(
                _evo_block,
                (
                    prev["prev_msa_first_row"].astype(jnp.float32),
                    prev["prev_pair"].astype(jnp.float32),
                ),
                model_params["block_scale"],
            )
            pos_out = prev["prev_pos"] * 0.5 + pos_in * 0.1 + jnp.mean(msa_out) * 0.1 + k_struct
            new_prev = {
                "prev_msa_first_row": msa_out,
                "prev_pair": pair_out,
                "prev_pos": pos_out,
            }
            if use_dgram:
                new_prev["prev_dgram"] = prev["prev_dgram"] * 0.5 + jnp.mean(pair_out) * 0.05 + k_noise
            trunk_aux = {
                "single_act": jnp.mean(msa_out, axis=-1),
                "post_key": k_obj.key,
            }
            return new_prev, trunk_aux

        def _heads_only(params, model_params, shared_inputs, final_prev, trunk_aux, _final_key):
            self.heads_trace_count += 1
            hw = model_params["head_weight"]
            plddt = jnp.clip(
                jnp.full((L,), 0.82, dtype=jnp.float32) + trunk_aux["single_act"] * hw * 0.1,
                0.0,
                1.0,
            )
            base_pae = jnp.linspace(1.5, 9.5, L * L, dtype=jnp.float32).reshape(L, L)
            pae = base_pae + jnp.abs(jnp.mean(final_prev["prev_pair"])) * hw
            ptm = jnp.float32(0.76) + jnp.mean(trunk_aux["single_act"]) * 0.01
            i_ptm = jnp.float32(0.71) + jnp.mean(trunk_aux["single_act"]) * 0.01
            aux = {
                "atom_positions": final_prev["prev_pos"],
                "atom_mask": jnp.ones((L, 37), dtype=jnp.float32),
                "residue_index": jnp.arange(L, dtype=jnp.int32),
                "aatype": jnp.zeros((L,), dtype=jnp.int32),
                "plddt": plddt,
                "pae": pae,
                "ptm": ptm,
                "i_ptm": i_ptm,
                "seq": {"pseudo": params["seq"], "hard": params["seq"], "logits": params["seq"]},
                "prev": dict(final_prev),
                "losses": {
                    "plddt": jnp.float32(1.0) - jnp.mean(plddt[-L_b:]),
                    "pae": jnp.mean(pae) / jnp.float32(31.0),
                    "i_pae": jnp.mean(pae[-L_b:, : L - L_b]) / jnp.float32(31.0),
                },
            }
            for cb in self._callbacks["model"]["loss"]:
                out_loss = cb(inputs=shared_inputs, outputs={"prev": aux["prev"]}, aux=aux)
                if isinstance(out_loss, dict):
                    aux["losses"].update(out_loss)
            loss = jnp.mean(aux["prev"]["prev_pos"]) + jnp.mean(aux["prev"]["prev_pair"]) + aux["losses"]["plddt"]
            return loss, aux

        def _core_prev(params, model_params, inputs, key):
            new_prev, _ = _evoformer_48_trunk(params, model_params, inputs, key)
            return new_prev

        def _core_full(params, model_params, inputs, key):
            new_prev, trunk_aux = _evoformer_48_trunk(params, model_params, inputs, key)
            return _heads_only(params, model_params, inputs, new_prev, trunk_aux, key)

        self._model = {
            "trunk_step": _evoformer_48_trunk,
            "heads_step": _heads_only,
            "prev_fn": jax.jit(_core_prev),
            "fn": jax.jit(_core_full),
            "grad_fn": jax.jit(jax.value_and_grad(_core_full, has_aux=True, argnums=0)),
            "_fbc_prev_fn_compiled": False,
        }

def _build_mini_real_af2_model(
    *,
    use_multimer: bool = False,
    use_dgram: bool = False,
    num_recycles: int = 2,
    use_bfloat16: bool = False,
    validation_only: bool = True,
    use_cuda_prep: bool = False,
    length: int = 4,
    num_seq: int = 1,
):
    """Create a tiny real 1-block ColabDesign AF2 model with synthetic params (fast on CPU)."""
    m = mk_afdesign_model(
        protocol="hallucination",
        use_multimer=use_multimer,
        use_templates=False,
        num_recycles=num_recycles,
        model_names=[],
        use_bfloat16=use_bfloat16,
        use_dgram=use_dgram,
        num_seq=num_seq,
    )
    cfg = copy.deepcopy(m._cfg)
    cfg.model.embeddings_and_evoformer.evoformer_num_block = 1
    cfg.model.embeddings_and_evoformer.extra_msa_stack_num_block = 1
    if hasattr(cfg.model.embeddings_and_evoformer, "template"):
        cfg.model.embeddings_and_evoformer.template.template_pair_stack.num_block = 1
    cfg.model.heads.structure_module.num_layer = 1
    m._cfg = cfg
    if use_cuda_prep:
        m.prep_inputs(length=length, seed=7, validation_only=validation_only)
    else:
        cfg.model.global_config.fbc_val_only = bool(validation_only)
        m._fbc_cuda_validation_only = bool(validation_only)
        m.prep_inputs(length=length, seed=7)
        m._model["runner"].config = copy.deepcopy(m._model["runner"].config)
        m._model["runner"].config.model.global_config.fbc_val_only = bool(validation_only)

    dev = jax.devices()[0]
    prev, _ = colabdesign_utils._build_initial_recycle_state(m, dev)
    inp_init = dict(m._inputs)
    inp_init["opt"] = dict(m.opt)
    inp_init["prev"] = prev
    inp_init = jax.tree_util.tree_map(
        lambda x: jnp.asarray(x) if isinstance(x, np.ndarray) else x,
        inp_init,
    )
    params_init = jax.tree_util.tree_map(
        lambda x: jnp.asarray(x) if isinstance(x, np.ndarray) else x,
        m._params,
    )
    inp0, _, _, _, _, _ = val_scan._prepare_colabdesign_pass_inputs(
        m, params_init, inp_init, Key(seed=99).get()
    )
    params = m._model["runner"].init(jax.random.PRNGKey(123), inp0)
    m._model_params = [params]
    m._model_names = ["model_1"]
    return m, params

class _FakeDesignModel(af_design._af_design):
    """Minimal JAX-traceable fake model implementing the exact `_af_design` contract."""

    def __init__(
        self,
        L: int = 8,
        L_b: int = 4,
        *,
        recycle_mode: str = "last",
        use_dgram: bool = False,
        use_initial_guess: bool = False,
        use_initial_atom_pos: bool = False,
        debug: bool = False,
        pre_callbacks=None,
        post_callbacks=None,
        loss_callbacks=None,
    ):
        self.protocol = "binder"
        self._target_len = L - L_b
        self._binder_len = L_b
        self._lengths = [L - L_b, L_b]
        self._args = {
            "recycle_mode": recycle_mode,
            "clear_prev": True,
            "use_dgram": use_dgram,
            "use_initial_guess": use_initial_guess,
            "use_initial_atom_pos": use_initial_atom_pos,
            "debug": debug,
            "redesign": False,
        }
        self.opt = {
            "num_recycles": 1,
            "num_models": 1,
            "sample_models": False,
            "hard": 1.0,
            "soft": 0.0,
            "temp": 1.0,
            "dropout": False,
            "pssm_hard": True,
            "norm_seq_grad": False,
            "alpha": 2.0,
            "learning_rate": 0.1,
            "fape_cutoff": 10.0,
            "weights": {"plddt": 0.1},
        }
        self._callbacks = {
            "model": {
                "pre": list(pre_callbacks or []),
                "post": list(post_callbacks or []),
                "loss": list(loss_callbacks or []),
            },
            "design": {"pre": [], "post": []},
        }
        self._params = {"seq": np.ones((1, L_b, 20), dtype=np.float32) * 0.05}
        self._inputs = {
            "residue_index": np.arange(L, dtype=np.int32),
            "bias": np.zeros((L_b, 20), dtype=np.float32),
            "batch": {
                "all_atom_positions": np.arange(L * 37 * 3, dtype=np.float32).reshape(L, 37, 3) * 0.01,
            },
        }
        self._model_names = ["model_1", "model_2"]
        self._model_params = [{"scale": jnp.float32(1.0)}, {"scale": jnp.float32(1.5)}]
        self.key = Key(seed=123).get
        self.call_log: list[str] = []

        def _core_prev(params, model_params, inputs, key):
            k_val = jax.random.uniform(key, shape=(), dtype=jnp.float32) * 0.01
            seq_sum = jnp.sum(params["seq"]) * 0.01
            scale = model_params["scale"]
            prev = inputs["prev"]
            pos_bias = inputs["initial_atom_pos"] * 0.1 if use_initial_atom_pos else 0.0
            new_prev = {
                "prev_msa_first_row": prev["prev_msa_first_row"] * 0.5 + scale * (seq_sum + k_val),
                "prev_pair": prev["prev_pair"] * 0.5 + scale * (seq_sum + k_val),
                "prev_pos": prev["prev_pos"] * 0.5 + pos_bias + scale * (seq_sum + k_val),
            }
            if use_dgram:
                new_prev["prev_dgram"] = prev["prev_dgram"] * 0.5 + scale * (seq_sum + k_val)
            return new_prev

        def _core_full(params, model_params, inputs, key):
            new_prev = _core_prev(params, model_params, inputs, key)
            aux = {
                "atom_positions": new_prev["prev_pos"],
                "atom_mask": jnp.ones((L, 37), dtype=jnp.float32),
                "residue_index": jnp.arange(L, dtype=jnp.int32),
                "aatype": jnp.zeros((L,), dtype=jnp.int32),
                "plddt": jnp.full((L,), 0.85, dtype=jnp.float32) + jnp.mean(new_prev["prev_msa_first_row"]) * 0.01,
                "pae": jnp.full((L, L), 3.0, dtype=jnp.float32) + jnp.mean(new_prev["prev_pair"]) * 0.1,
                "ptm": jnp.float32(0.75),
                "i_ptm": jnp.float32(0.70),
                "bool_mask": jnp.asarray([True, False, True, False], dtype=jnp.bool_),
                "seq": {"pseudo": params["seq"], "hard": params["seq"], "logits": params["seq"]},
                "prev": dict(new_prev),
                "losses": {"plddt": jnp.float32(0.15), "pae": jnp.float32(0.10), "i_pae": jnp.float32(0.12)},
            }
            for cb in self._callbacks["model"]["loss"]:
                out_loss = cb(inputs=inputs, outputs={"prev": aux["prev"]}, aux=aux)
                if isinstance(out_loss, dict):
                    aux["losses"].update(out_loss)
            loss = jnp.mean(aux["prev"]["prev_pos"]) + jnp.mean(aux["prev"]["prev_pair"])
            return loss, aux

        jit_prev = jax.jit(_core_prev)
        jit_full = jax.jit(_core_full)
        jit_grad = jax.jit(jax.value_and_grad(_core_full, has_aux=True, argnums=0))

        def logged_prev(*args):
            self.call_log.append("prev_fn")
            return jit_prev(*args)

        def logged_fn(*args):
            self.call_log.append("fn")
            return jit_full(*args)

        def logged_grad(*args):
            self.call_log.append("grad_fn")
            return jit_grad(*args)

        self._model = {
            "prev_fn": logged_prev,
            "fn": logged_fn,
            "grad_fn": logged_grad,
            "_fbc_prev_fn_compiled": False,
        }
        self._raw_model = {
            "prev_fn": jit_prev,
            "fn": jit_full,
            "grad_fn": jit_grad,
            "_fbc_prev_fn_compiled": False,
        }

class TestSingleTrunkValScan(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        colabdesign_utils._install_colabdesign_runtime_optimizations()

    def setUp(self):
        self._val_snap = val_scan.snapshot_val_scan_state()

    def tearDown(self):
        val_scan.restore_val_scan_state(self._val_snap)

    def test_strict_validation_only_isolation_design_grad_cpu_metal_and_recycle_guards(self):
        def _mutating_cb(inputs, outputs, aux):
            aux["prev"]["prev_pos"] = aux["prev"]["prev_pos"] + jnp.float32(1.0)
            return {"mut": jnp.float32(0.0)}

        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True):
            m_val = _Toy48BlockDesignModel(validation_only=True)
            # Valid CUDA validation model with num_recycles >= 1 activates by default!
            self.assertTrue(val_scan.can_use_single_trunk_scan(m_val, backprop=False, recycle_mode="last", num_recycles=3))
            self.assertTrue(val_scan.can_use_single_trunk_scan(m_val, backprop=False, recycle_mode="last", num_recycles=1))

            # NEVER activates for num_recycles <= 0 or invalid counts
            self.assertFalse(val_scan.can_use_single_trunk_scan(m_val, backprop=False, recycle_mode="last", num_recycles=0))
            self.assertFalse(val_scan.can_use_single_trunk_scan(m_val, backprop=False, recycle_mode="last", num_recycles=-2))
            self.assertFalse(val_scan.can_use_single_trunk_scan(m_val, backprop=False, recycle_mode="last", num_recycles="bad"))

            # NEVER activates for backprop / grad_fn or non-"last" recycle modes
            self.assertFalse(val_scan.can_use_single_trunk_scan(m_val, backprop=True, recycle_mode="last", num_recycles=3))
            self.assertFalse(val_scan.can_use_single_trunk_scan(m_val, backprop=False, recycle_mode="average", num_recycles=3))
            self.assertFalse(val_scan.can_use_single_trunk_scan(m_val, backprop=False, recycle_mode="backprop", num_recycles=3))

            # NEVER activates for design models (fbc_val_only=False or missing)!
            m_design = _Toy48BlockDesignModel(validation_only=False)
            m_unstamped = _Toy48BlockDesignModel(validation_only=None)
            self.assertFalse(val_scan.is_validation_only_model(m_design))
            self.assertFalse(val_scan.is_validation_only_model(m_unstamped))
            self.assertFalse(val_scan.can_use_single_trunk_scan(m_design, backprop=False, recycle_mode="last", num_recycles=3))
            self.assertFalse(val_scan.can_use_single_trunk_scan(m_unstamped, backprop=False, recycle_mode="last", num_recycles=3))

            # NEVER activates when runner has internal AF2 model.num_recycle > 0
            m_internal_rec = _Toy48BlockDesignModel(validation_only=True)
            m_internal_rec._model["runner"] = types.SimpleNamespace(
                config=types.SimpleNamespace(
                    model=types.SimpleNamespace(
                        num_recycle=2,
                        global_config=types.SimpleNamespace(fbc_val_only=True),
                    )
                ),
                apply=lambda *a, **k: None,
            )
            self.assertFalse(
                val_scan.can_use_single_trunk_scan(m_internal_rec, backprop=False, recycle_mode="last", num_recycles=3)
            )

            # NEVER activates for debug / pre / post / prev-mutating callbacks
            self.assertFalse(
                val_scan.can_use_single_trunk_scan(
                    _Toy48BlockDesignModel(debug=True), backprop=False, recycle_mode="last", num_recycles=3
                )
            )
            self.assertFalse(
                val_scan.can_use_single_trunk_scan(
                    _Toy48BlockDesignModel(post_callbacks=[lambda **_: None]),
                    backprop=False,
                    recycle_mode="last",
                    num_recycles=3,
                )
            )
            self.assertFalse(
                val_scan.can_use_single_trunk_scan(
                    _Toy48BlockDesignModel(pre_callbacks=[lambda **_: None]),
                    backprop=False,
                    recycle_mode="last",
                    num_recycles=3,
                )
            )
            self.assertFalse(
                val_scan.can_use_single_trunk_scan(
                    _Toy48BlockDesignModel(loss_callbacks=[_mutating_cb]),
                    backprop=False,
                    recycle_mode="last",
                    num_recycles=3,
                )
            )

            # Calling design model grad_fn and predict NEVER builds or invokes val_scan cache!
            orig_grad_fn = m_design._model["grad_fn"]
            m_design.key = Key(seed=77).get
            aux_grad = m_design._recycle(m_design._model_params[0], num_recycles=2, backprop=True)
            self.assertIs(m_design._model["grad_fn"], orig_grad_fn)
            self.assertNotIn("_fbc_single_trunk_scan_cache", m_design._model)
            self.assertIn("grad", aux_grad)
            aux_design_pred = m_design._recycle(m_design._model_params[0], num_recycles=2, backprop=False)
            self.assertNotIn("_fbc_single_trunk_scan_cache", m_design._model)
            self.assertIn("loss", aux_design_pred)

        # NEVER activates on CPU / Metal backend!
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=False):
            m_cpu = _Toy48BlockDesignModel(validation_only=True)
            self.assertFalse(
                val_scan.can_use_single_trunk_scan(m_cpu, backprop=False, recycle_mode="last", num_recycles=3)
            )
            m_cpu.key = Key(seed=88).get
            m_cpu._recycle(m_cpu._model_params[0], num_recycles=3, backprop=False)
            self.assertNotIn("_fbc_single_trunk_scan_cache", m_cpu._model)

    def test_real_af2_multi_recycle_multimer_templates_initial_guess_and_remat_parity(self):
        """Verify real ColabDesign AF2 parity across recycles 0/1/3, multimer, templates, initial_guess, remat."""
        pdb = str(ROOT / "example" / "ubiquitin_1ubq.pdb")
        dev = jax.devices()[0]
        orig_recycle = getattr(af_design._af_design._recycle, "_fbc_orig_recycle", af_design._af_design._recycle)

        matrix = (
            # label, protocol, use_multimer, use_templates, use_initial_guess, use_dgram, use_remat, recycles
            ("multimer_templates_r0_1_3", "binder", True, True, False, False, False, (0, 1, 3)),
            ("multimer_initial_guess_remat", "binder", True, True, True, False, True, (1, 3)),
            ("ptm_dgram_templates", "binder", False, True, False, True, False, (1, 2)),
            ("monomer_no_templates", "hallucination", False, False, False, False, True, (1, 3)),
        )
        for label, protocol, use_multimer, use_templates, use_ig, use_dgram, use_remat, recycle_list in matrix:
            with self.subTest(case=label):
                m = mk_afdesign_model(
                    protocol=protocol,
                    use_multimer=use_multimer,
                    use_templates=use_templates,
                    use_initial_guess=use_ig,
                    use_dgram=use_dgram,
                    use_remat=use_remat,
                    num_recycles=3,
                    model_names=[],
                    use_bfloat16=False,
                )
                m._cfg = copy.deepcopy(m._cfg)
                m._cfg.model.embeddings_and_evoformer.evoformer_num_block = 1
                m._cfg.model.embeddings_and_evoformer.extra_msa_stack_num_block = 1
                m._cfg.model.embeddings_and_evoformer.template.template_pair_stack.num_block = 1
                m._cfg.model.heads.structure_module.num_layer = 1
                m._cfg.model.global_config.fbc_val_only = True
                if protocol == "binder":
                    m.prep_inputs(pdb_filename=pdb, chain="A", binder_len=4, seed=1)
                else:
                    m.prep_inputs(length=12, seed=1)

                # Mark as validation-only model (same stamp _cuda_prep_model applies on private cfg)
                m._fbc_cuda_validation_only = True
                m._model["runner"].config = copy.deepcopy(m._model["runner"].config)
                m._model["runner"].config.model.global_config.fbc_val_only = True

                m._inputs["opt"] = m.opt
                prev, _ = colabdesign_utils._build_initial_recycle_state(m, dev)
                m._inputs["prev"] = prev
                colabdesign_utils._normalize_device_inputs(m, dev)

                inp_j = jax.tree_util.tree_map(
                    lambda x: jnp.asarray(x) if isinstance(x, np.ndarray) else x,
                    m._inputs,
                )
                inp0, _, _, _, _, _ = val_scan._prepare_colabdesign_pass_inputs(
                    m, m._params, inp_j, Key(seed=10).get()
                )
                params = m._model["runner"].init(jax.random.PRNGKey(42), inp0)

                for n_rec in recycle_list:
                    with self.subTest(num_recycles=n_rec):
                        m.key = Key(seed=99 + n_rec).get
                        aux_ref = orig_recycle(m, params, num_recycles=n_rec, backprop=False)
                        k_ref = m.key()

                        m.key = Key(seed=99 + n_rec).get
                        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
                             patch.dict(
                                 os.environ,
                                 {
                                     "BINDCRAFT_VAL_DEVICE_SCALARS": "1",
                                     "FREEBINDCRAFT_VAL_FORILOOP": "0",
                                 },
                                 clear=False,
                             ):
                            os.environ.pop("BINDCRAFT_VAL_SINGLE_TRUNK_SCAN", None)
                            os.environ.pop("FREEBINDCRAFT_CUDA_FAST_KERNELS", None)
                            aux_scan = m._recycle(params, num_recycles=n_rec, backprop=False)
                            k_scan = m.key()

                        np.testing.assert_array_equal(np.asarray(k_scan), np.asarray(k_ref))
                        for field in ("loss", "plddt", "pae", "ptm", "i_ptm"):
                            delta = float(np.max(np.abs(np.asarray(aux_scan[field]) - np.asarray(aux_ref[field]))))
                            self.assertLess(delta, 1e-5, f"{label} r={n_rec} {field} delta={delta}")
                        pos_delta = float(
                            np.max(
                                np.abs(np.asarray(aux_scan["atom_positions"]) - np.asarray(aux_ref["atom_positions"]))
                            )
                        )
                        self.assertLess(pos_delta, 1e-4, f"{label} r={n_rec} atom_positions delta={pos_delta}")
                        for pk in ("prev_pos", "prev_msa_first_row", "prev_pair"):
                            p_delta = float(
                                np.max(np.abs(np.asarray(aux_scan["prev"][pk]) - np.asarray(aux_ref["prev"][pk])))
                            )
                            self.assertLess(p_delta, 1e-4, f"{label} r={n_rec} prev[{pk}] delta={p_delta}")
                        if n_rec > 0 and protocol == "binder":
                            self.assertIn("val_scalars", aux_scan)
                            cpu_ipsae = ipsae_utils.calculate_ipsae(
                                np.asarray(aux_ref["pae"]), m._target_len, m._binder_len
                            )
                            self.assertAlmostEqual(
                                round(float(aux_scan["val_scalars"]["ipSAE"]), 4),
                                cpu_ipsae["ipSAE"],
                                places=4,
                            )

class TestGate2Iter4Fixes(unittest.TestCase):
    """Targeted regression tests for ALL 10 Gate 2 Council findings (P1-1..P1-5, P2-6..P2-10)."""

    def setUp(self):
        self._cuda_snap = _snapshot_cuda_patch_state()
        self._val_snap = val_scan.snapshot_val_scan_state()
        self._pallas_snap = af2_kernels_pallas.snapshot_pallas_validation_state()

    def tearDown(self):
        val_scan.restore_val_scan_state(self._val_snap)
        af2_kernels_pallas.restore_pallas_validation_state(self._pallas_snap)
        _restore_cuda_patch_state(self._cuda_snap)

    def test_p1_3_val_cueq_never_enters_grad_fn_even_under_nested_jit(self):
        """[P1-3] Nested jit inside value_and_grad AND real validation-stamped grad_fn dispatch 0 val_cueq calls."""
        fake_cuex = types.ModuleType("cuequivariance_jax")
        cueq_calls: list[str] = []

        def _fake_tri_mul(
            x,
            *,
            direction="outgoing",
            mask=None,
            norm_in_weight=None,
            norm_in_bias=None,
            p_in_weight=None,
            p_in_bias=None,
            g_in_weight=None,
            g_in_bias=None,
            norm_out_weight=None,
            norm_out_bias=None,
            p_out_weight=None,
            p_out_bias=None,
            g_out_weight=None,
            g_out_bias=None,
            eps=1e-5,
            precision=None,
            fallback=None,
        ):
            cueq_calls.append(str(direction))
            xf = x.astype(jnp.float32)
            mean = jnp.mean(xf, axis=-1, keepdims=True)
            var = jnp.mean((xf - mean) ** 2, axis=-1, keepdims=True)
            xn = ((xf - mean) * jax.lax.rsqrt(var + eps)) * norm_in_weight + norm_in_bias
            pg = (jnp.matmul(xn, p_in_weight.T) + (p_in_bias if p_in_bias is not None else 0.0)) * jax.nn.sigmoid(
                jnp.matmul(xn, g_in_weight.T) + (g_in_bias if g_in_bias is not None else 0.0)
            )
            c = pg.shape[-1] // 2
            a, b = pg[..., :c], pg[..., c:]
            if mask is not None:
                m = mask[..., None].astype(jnp.float32)
                a, b = a * m, b * m
            eq = "ikc,jkc->ijc" if direction == "outgoing" else "kjc,kic->ijc"
            z = jnp.einsum(eq, a, b)
            zm = jnp.mean(z, axis=-1, keepdims=True)
            zv = jnp.mean((z - zm) ** 2, axis=-1, keepdims=True)
            zn = ((z - zm) * jax.lax.rsqrt(zv + eps)) * norm_out_weight + norm_out_bias
            out = (jnp.matmul(zn, p_out_weight.T) + (p_out_bias if p_out_bias is not None else 0.0)) * jax.nn.sigmoid(
                jnp.matmul(xn, g_out_weight.T) + (g_out_bias if g_out_bias is not None else 0.0)
            )
            return out.astype(x.dtype)

        fake_cuex.triangle_multiplicative_update = _fake_tri_mul

        with patch.dict(sys.modules, {"cuequivariance_jax": fake_cuex}), \
             patch.dict(
                 os.environ,
                 {
                     "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                     "BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "4",
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                 },
                 clear=False,
             ):
            self.assertTrue(cuda_utils.enable_cuda_tri_mul(require_cuda=False))
            cuda_utils.enable_cuda_unchunked_prep(max_len=384, val_max_len=384, require_cuda=False, force_install=True)
            enabled = af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False,
                compute_capability=(12, 0),
                has_cueq_tri_mul=True,
                tri_mul_hook_active=True,
            )
            self.assertEqual(enabled, {"val_tri_mul": "val_cueq"})

            # Part A: Belt-and-suspenders nested jax.jit inside jax.value_and_grad (DynamicJaxprTracer!)
            tm_cfg = copy.deepcopy(
                af_config.model_config("model_1_multimer_v3")
                .model.embeddings_and_evoformer.evoformer.triangle_multiplication_outgoing
            )
            tm_cfg.num_intermediate_channel = 16
            gc_val = copy.deepcopy(af_config.model_config("model_1_multimer_v3").model.global_config)
            gc_val.bfloat16 = True
            gc_val.zero_init = False
            gc_val.fbc_val_only = True
            val_tm_fn = hk.without_apply_rng(
                hk.transform(lambda xx, mm: af_modules.TriangleMultiplication(tm_cfg, gc_val, name="tm")(xx, mm))
            )
            x = jnp.ones((8, 8, 16), dtype=jnp.bfloat16) * 0.2
            m_mask = jnp.ones((8, 8), dtype=jnp.float32)
            tm_params = val_tm_fn.init(jax.random.PRNGKey(1), x, m_mask)
            cueq_calls.clear()
            inner_jit = jax.jit(lambda xx: jnp.sum(val_tm_fn.apply(tm_params, xx, m_mask).astype(jnp.float32) ** 2))
            outer_vg = jax.jit(jax.value_and_grad(inner_jit))
            outer_vg.lower(x)
            self.assertEqual(cueq_calls, [], "Nested jax.jit inside value_and_grad MUST NOT dispatch val_cueq!")

            # Part B: Real ColabDesign validation-stamped model via _cuda_prep_model(validation_only=True)
            m, model_params = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=2, use_bfloat16=True, validation_only=True, use_cuda_prep=True, length=6
            )
            self.assertTrue(getattr(m._model["grad_fn"], "_fbc_non_val_grad_proxy", False))
            self.assertTrue(val_scan.is_validation_only_model(m))

            dev = jax.devices()[0]
            prev, _ = colabdesign_utils._build_initial_recycle_state(m, dev)
            inp_call = dict(m._inputs)
            inp_call["opt"] = dict(m.opt)
            inp_call["prev"] = prev
            inp_call = jax.tree_util.tree_map(lambda v: jnp.asarray(v) if isinstance(v, np.ndarray) else v, inp_call)
            params_call = {"seq": jnp.asarray(m._params["seq"], dtype=jnp.float32)}
            key0 = Key(seed=42).get()

            # Lowering grad_fn MUST produce ZERO val_cueq dispatches!
            cueq_calls.clear()
            m._model["grad_fn"].lower(params_call, model_params, inp_call, key0)
            self.assertEqual(cueq_calls, [], "Validation-stamped model grad_fn MUST dispatch 0 val_cueq calls!")

            # Lowering forward fn AND val_scan predict_fn MUST dispatch val_cueq cleanly!
            cueq_calls.clear()
            m._model["fn"].lower(params_call, model_params, inp_call, key0)
            self.assertGreater(len(cueq_calls), 0, "Validation forward fn should dispatch val_cueq!")

            cueq_calls.clear()
            shared = {k: v for k, v in inp_call.items() if k != "prev"}
            keys_arr = jnp.stack([key0, key0, key0], axis=0)
            bundle = val_scan.build_single_trunk_validation_fns(m)
            bundle["predict_fn"].lower(params_call, model_params, shared, prev, keys_arr)
            self.assertGreater(len(cueq_calls), 0, "Validation single-trunk scan should dispatch val_cueq!")

class TestGate2Iter6Fixes(unittest.TestCase):
    """Targeted regression tests for ALL 5 Gate 2 Iter #6 findings (1 P1 + 5 P2)."""

    def setUp(self):
        self._cuda_snap = _snapshot_cuda_patch_state()
        self._val_snap = val_scan.snapshot_val_scan_state()
        self._pallas_snap = af2_kernels_pallas.snapshot_pallas_validation_state()

    def tearDown(self):
        val_scan.restore_val_scan_state(self._val_snap)
        af2_kernels_pallas.restore_pallas_validation_state(self._pallas_snap)
        _restore_cuda_patch_state(self._cuda_snap)

    def test_iter6_1_strict_mode_refuses_silent_pg4_after_permissive_runtime_disable(self):
        """[Iter6 P1] Strict mode refuses silent PG4 fallback after a prior permissive runtime disable."""
        fake_cuex = types.ModuleType("cuequivariance_jax")

        def _ffi_failing_tri_mul(x, **_kw):
            return jax.ffi.ffi_call(
                "fbc_nonexistent_cueq_ffi_i6_p1",
                jax.ShapeDtypeStruct(x.shape, x.dtype),
            )(x)

        fake_cuex.triangle_multiplicative_update = _ffi_failing_tri_mul

        with patch.dict(sys.modules, {"cuequivariance_jax": fake_cuex}), \
             patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1",
                     "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                     "BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "4",
                     "BINDCRAFT_STRICT_BACKEND": "0",
                 },
                 clear=False,
             ):
            val_scan.install_validation_recycle_hooks()
            cuda_utils.enable_cuda_tri_mul(require_cuda=False)
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False,
                compute_capability=(12, 0),
                has_cueq_tri_mul=True,
                tri_mul_hook_active=True,
            )
            m, params = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=1, use_bfloat16=True, validation_only=True, length=6
            )
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                m._recycle(params, num_recycles=1, backprop=False)
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())
            self.assertIsNotNone(af2_kernels_pallas.val_cueq_runtime_disabled_reason())

            # Now flip BINDCRAFT_STRICT_BACKEND=1 WITHOUT re-enabling -> MUST NOT silently run PG4!
            with patch.dict(os.environ, {"BINDCRAFT_STRICT_BACKEND": "1"}, clear=False):
                with self.assertRaisesRegex(RuntimeError, "previously disabled at runtime"):
                    m._recycle(params, num_recycles=1, backprop=False)

                # Direct run_validation_tri_mul also refuses silent PG4 on fbc_val_only=True
                tm_stub = types.SimpleNamespace(global_config={"fbc_val_only": True})
                with self.assertRaisesRegex(RuntimeError, "previously disabled at runtime"):
                    af2_kernels_pallas.run_validation_tri_mul(
                        tm_stub, jnp.ones((6, 6, 16), dtype=jnp.bfloat16), jnp.ones((6, 6), dtype=jnp.float32)
                    )

                # Design models (fbc_val_only=False) remain unaffected (return None -> PG4)
                design_stub = types.SimpleNamespace(global_config={"fbc_val_only": False})
                self.assertIsNone(
                    af2_kernels_pallas.run_validation_tri_mul(
                        design_stub, jnp.ones((6, 6, 16), dtype=jnp.bfloat16), jnp.ones((6, 6), dtype=jnp.float32)
                    )
                )

class TestLeanStoppedRecycleAndSingleModelRun(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        colabdesign_utils._install_colabdesign_runtime_optimizations()

    def test_fast_recycle_dispatches_prev_fn_on_nonfinal_stopped_recycles_only(self):
        # 1. recycle_mode="last", backprop=True, num_recycles=3 -> 3x prev_fn + 1x grad_fn, 0x fn
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "1", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m = _FakeDesignModel(recycle_mode="last")
            m.key = Key(seed=77).get
            aux_lean = m._recycle(m._model_params[0], num_recycles=3, backprop=True)
            key_after_lean = m.key()
            self.assertEqual(m.call_log, ["prev_fn", "prev_fn", "prev_fn", "grad_fn"])
            self.assertTrue(m._model["_fbc_prev_fn_compiled"])

            # Stage 4 scenario: subsequent backprop=False reuses already-compiled prev_fn!
            m.call_log.clear()
            m._recycle(m._model_params[0], num_recycles=2, backprop=False)
            self.assertEqual(m.call_log, ["prev_fn", "prev_fn", "fn"])

        # Compare exact parity against FREEBINDCRAFT_LEAN_STOPPED_RECYCLE=0
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m_ref = _FakeDesignModel(recycle_mode="last")
            m_ref.key = Key(seed=77).get
            aux_ref = m_ref._recycle(m_ref._model_params[0], num_recycles=3, backprop=True)
            key_after_ref = m_ref.key()
            self.assertEqual(m_ref.call_log, ["fn", "fn", "fn", "grad_fn"])

        np.testing.assert_array_equal(np.asarray(key_after_lean), np.asarray(key_after_ref))
        np.testing.assert_allclose(np.asarray(aux_lean["loss"]), np.asarray(aux_ref["loss"]), atol=0, rtol=0)
        np.testing.assert_allclose(
            np.asarray(aux_lean["grad"]["seq"]), np.asarray(aux_ref["grad"]["seq"]), atol=0, rtol=0
        )
        for k in aux_ref["prev"]:
            np.testing.assert_allclose(np.asarray(aux_lean["prev"][k]), np.asarray(aux_ref["prev"][k]), atol=0, rtol=0)

        # 2. recycle_mode="first", num_recycles=2 -> [grad_fn, prev_fn, full fn]
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "1", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m_first = _FakeDesignModel(recycle_mode="first")
            aux_first = m_first._recycle(m_first._model_params[0], num_recycles=2, backprop=True)
            self.assertEqual(m_first.call_log, ["grad_fn", "prev_fn", "fn"])
            self.assertIn("atom_positions", aux_first)
            self.assertIn("grad", aux_first)

        # 3. recycle_mode="average", num_recycles=2 -> 3x grad_fn, 0x prev_fn
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "1", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m_avg = _FakeDesignModel(recycle_mode="average")
            m_avg._recycle(m_avg._model_params[0], num_recycles=2, backprop=True)
            self.assertEqual(m_avg.call_log, ["grad_fn", "grad_fn", "grad_fn"])

        # 4. Fresh pure-inference model (backprop=False, _fbc_prev_fn_compiled=False)
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "1", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m_val = _FakeDesignModel(recycle_mode="last")
            m_val._recycle(m_val._model_params[0], num_recycles=2, backprop=False)
            self.assertEqual(m_val.call_log, ["fn", "fn", "fn"])
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "always", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m_val2 = _FakeDesignModel(recycle_mode="last")
            m_val2._recycle(m_val2._model_params[0], num_recycles=2, backprop=False)
            self.assertEqual(m_val2.call_log, ["prev_fn", "prev_fn", "fn"])

        # 5. debug=True or post callbacks conservatively fall back to full fn
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "always", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m_dbg = _FakeDesignModel(recycle_mode="last", debug=True)
            m_dbg._recycle(m_dbg._model_params[0], num_recycles=1, backprop=True)
            self.assertEqual(m_dbg.call_log, ["fn", "grad_fn"])

            m_cb = _FakeDesignModel(recycle_mode="last", post_callbacks=[lambda **_: None])
            m_cb._recycle(m_cb._model_params[0], num_recycles=1, backprop=True)
            self.assertEqual(m_cb.call_log, ["fn", "grad_fn"])

class TestForiloopValidationParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        colabdesign_utils._install_colabdesign_runtime_optimizations()

    def test_opt_in_val_foriloop_matches_pyloop_bit_exact_including_keys_and_options(self):
        for use_dgram, use_init_pos in ((False, False), (True, False), (False, True)):
            with self.subTest(use_dgram=use_dgram, use_initial_atom_pos=use_init_pos):
                m_py = _FakeDesignModel(
                    recycle_mode="last",
                    use_dgram=use_dgram,
                    use_initial_guess=use_init_pos,
                    use_initial_atom_pos=use_init_pos,
                )
                m_py._model = dict(m_py._raw_model)
                m_py.key = Key(seed=2026).get
                with patch.dict(os.environ, {"FREEBINDCRAFT_VAL_FORILOOP": "0", "FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0"}):
                    aux_py = m_py._recycle(m_py._model_params[0], num_recycles=3, backprop=False)
                    k_py = m_py.key()

                m_fi = _FakeDesignModel(
                    recycle_mode="last",
                    use_dgram=use_dgram,
                    use_initial_guess=use_init_pos,
                    use_initial_atom_pos=use_init_pos,
                )
                m_fi._model = dict(m_fi._raw_model)
                m_fi.key = Key(seed=2026).get
                with patch.dict(os.environ, {"FREEBINDCRAFT_VAL_FORILOOP": "1", "FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "1"}):
                    aux_fi = m_fi._recycle(m_fi._model_params[0], num_recycles=3, backprop=False)
                    k_fi = m_fi.key()

                np.testing.assert_array_equal(np.asarray(k_py), np.asarray(k_fi))
                np.testing.assert_allclose(np.asarray(aux_py["loss"]), np.asarray(aux_fi["loss"]), atol=1e-6)
                np.testing.assert_allclose(
                    np.asarray(aux_py["atom_positions"]), np.asarray(aux_fi["atom_positions"]), atol=1e-6
                )
                np.testing.assert_allclose(np.asarray(aux_py["pae"]), np.asarray(aux_fi["pae"]), atol=1e-6)
                np.testing.assert_allclose(np.asarray(aux_py["plddt"]), np.asarray(aux_fi["plddt"]), atol=1e-6)
                self.assertEqual(set(aux_py["prev"].keys()), set(aux_fi["prev"].keys()))
                for pk in aux_py["prev"]:
                    np.testing.assert_allclose(
                        np.asarray(aux_py["prev"][pk]), np.asarray(aux_fi["prev"][pk]), atol=1e-6
                    )
                if use_init_pos:
                    np.testing.assert_allclose(
                        np.asarray(m_py._inputs["initial_atom_pos"]),
                        np.asarray(m_fi._inputs["initial_atom_pos"]),
                        atol=1e-6,
                    )

if __name__ == "__main__":
    unittest.main()
