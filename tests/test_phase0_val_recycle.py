# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0

"""Unit and parity tests for Phase 0 Workstream B:
1. Lean `prev`-only stopped-recycle forward, callback guards, & writable single-model `run()`
2. Filter-before-PDB/ipSAE for rejected candidates in `predict_binder_complex`
3. `1_foriloop` validation parity, Kabsch/target-aligned RMSD metrics, and opt-in helper
4. Static empty-extra-MSA per-call verification & `_cuda_prep_model` `prev_fn` sync
"""
from __future__ import annotations

import gc
import json
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import jax
import jax.numpy as jnp
import numpy as np

from colabdesign import mk_afdesign_model
from colabdesign.af import design as af_design
from colabdesign.af import prep as af_prep
from colabdesign.shared.utils import Key
from functions import af2_graph_patches as gp
from functions import campaign_state, colabdesign_utils, cuda_utils, generic_utils
from scripts import bench_af2_val_batch

ROOT = Path(__file__).resolve().parents[1]


def _resolve_af2_params_dir() -> Path | None:
    for cand in (
        os.environ.get("AF2_PARAMS_DIR"),
        ROOT / "params",
        ROOT.parent.parent / "params",
    ):
        if cand:
            p = Path(cand)
            if (p / "params" / "params_model_1_ptm.npz").is_file() or (p / "params_model_1_ptm.npz").is_file():
                return p
    return None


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


class TestLeanStoppedRecycleAndSingleModelRun(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        colabdesign_utils._install_colabdesign_runtime_optimizations()

    def test_env_toggle_parsing_and_platform_defaults(self):
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("FREEBINDCRAFT_LEAN_STOPPED_RECYCLE", None)
            os.environ.pop("FREEBINDCRAFT_VAL_FORILOOP", None)
            with patch.object(jax, "default_backend", return_value="metal"):
                self.assertEqual(colabdesign_utils._lean_stopped_recycle_mode(), "on")
            with patch.object(jax, "default_backend", return_value="gpu"):
                self.assertEqual(colabdesign_utils._lean_stopped_recycle_mode(), "off")
            with patch.object(jax, "default_backend", return_value="cuda"):
                self.assertEqual(colabdesign_utils._lean_stopped_recycle_mode(), "off")
            with patch.object(jax, "default_backend", return_value="cpu"):
                self.assertEqual(colabdesign_utils._lean_stopped_recycle_mode(), "off")
            self.assertFalse(colabdesign_utils._val_foriloop_enabled())

        # Explicit env overrides work regardless of backend
        with patch.object(jax, "default_backend", return_value="gpu"):
            with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "1"}):
                self.assertEqual(colabdesign_utils._lean_stopped_recycle_mode(), "on")
        with patch.object(jax, "default_backend", return_value="metal"):
            for off_val in ("0", "false", "OFF", "no"):
                with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": off_val}):
                    self.assertEqual(colabdesign_utils._lean_stopped_recycle_mode(), "off")
        for always_val in ("always", "ALL", "2"):
            with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": always_val}):
                self.assertEqual(colabdesign_utils._lean_stopped_recycle_mode(), "always")
        with patch.dict(os.environ, {"FREEBINDCRAFT_VAL_FORILOOP": "1"}):
            self.assertTrue(colabdesign_utils._val_foriloop_enabled())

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

    def test_loss_callback_mutating_prev_disables_prev_fn_and_matches_stock(self):
        # 1. Built-in FreeBindCraft losses are tagged `_fbc_prev_readonly = True` so prev_fn remains enabled
        m_builtin = _FakeDesignModel(recycle_mode="last")
        colabdesign_utils.add_rg_loss(m_builtin, 0.1)
        colabdesign_utils.add_i_ptm_loss(m_builtin, 0.1)
        colabdesign_utils.add_helix_loss(m_builtin, -0.3)
        colabdesign_utils.add_termini_distance_loss(m_builtin, 0.1)
        self.assertEqual(len(m_builtin._callbacks["model"]["loss"]), 4)
        self.assertTrue(all(getattr(cb, "_fbc_prev_readonly", False) for cb in m_builtin._callbacks["model"]["loss"]))
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "1", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            self.assertTrue(colabdesign_utils._should_use_lean_prev(m_builtin, backprop=True))

        # 2. Custom loss callback that mutates aux["prev"] MUST disable prev_fn and match stock bit-exact!
        def _mutating_loss_cb(inputs, outputs, aux):
            aux["prev"]["prev_pos"] = aux["prev"]["prev_pos"] + jnp.float32(2.5)
            return {"custom_mut": jnp.float32(0.0)}

        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m_stock = _FakeDesignModel(recycle_mode="last", loss_callbacks=[_mutating_loss_cb])
            m_stock.key = Key(seed=91).get
            aux_stock = m_stock._recycle(m_stock._model_params[0], num_recycles=2, backprop=True)
            self.assertEqual(m_stock.call_log, ["fn", "fn", "grad_fn"])

        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "always", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m_guarded = _FakeDesignModel(recycle_mode="last", loss_callbacks=[_mutating_loss_cb])
            m_guarded.key = Key(seed=91).get
            self.assertFalse(colabdesign_utils._should_use_lean_prev(m_guarded, backprop=True))
            aux_guarded = m_guarded._recycle(m_guarded._model_params[0], num_recycles=2, backprop=True)
            self.assertEqual(m_guarded.call_log, ["fn", "fn", "grad_fn"])

        np.testing.assert_allclose(np.asarray(aux_guarded["loss"]), np.asarray(aux_stock["loss"]), atol=0, rtol=0)
        np.testing.assert_allclose(
            np.asarray(aux_guarded["prev"]["prev_pos"]),
            np.asarray(aux_stock["prev"]["prev_pos"]),
            atol=0,
            rtol=0,
        )
        np.testing.assert_allclose(
            np.asarray(aux_guarded["grad"]["seq"]),
            np.asarray(aux_stock["grad"]["seq"]),
            atol=0,
            rtol=0,
        )

        # 3. Opt-in fori_loop also falls back to full_fn when an untagged mutating loss callback is present!
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m_val_ref = _FakeDesignModel(recycle_mode="last", loss_callbacks=[_mutating_loss_cb])
            m_val_ref._model = dict(m_val_ref._raw_model)
            m_val_ref.key = Key(seed=92).get
            aux_val_ref = m_val_ref._recycle(m_val_ref._model_params[0], num_recycles=2, backprop=False)

        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "1", "FREEBINDCRAFT_VAL_FORILOOP": "1"}):
            m_val_fi = _FakeDesignModel(recycle_mode="last", loss_callbacks=[_mutating_loss_cb])
            m_val_fi._model = dict(m_val_fi._raw_model)
            m_val_fi.key = Key(seed=92).get
            aux_val_fi = m_val_fi._recycle(m_val_fi._model_params[0], num_recycles=2, backprop=False)

        np.testing.assert_allclose(np.asarray(aux_val_fi["loss"]), np.asarray(aux_val_ref["loss"]), atol=1e-6)
        np.testing.assert_allclose(
            np.asarray(aux_val_fi["prev"]["prev_pos"]),
            np.asarray(aux_val_ref["prev"]["prev_pos"]),
            atol=1e-6,
        )

    def test_single_model_run_matches_stock_with_writable_non_aliased_arrays(self):
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "1", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m1 = _FakeDesignModel(recycle_mode="last", use_dgram=True)
            m1.key = Key(seed=5).get
            m1.run(num_recycles=1, models=[0], backprop=True)

            # Verify EVERY array leaf in self.aux and self.aux["all"] is writable and non-aliased!
            aux_core = {k: v for k, v in m1.aux.items() if k not in ("all", "log")}
            all_core = m1.aux["all"]
            for (path, leaf_aux), (_, leaf_all) in zip(
                jax.tree_util.tree_flatten_with_path(aux_core)[0],
                jax.tree_util.tree_flatten_with_path(all_core)[0],
            ):
                self.assertIsInstance(leaf_aux, np.ndarray, f"aux leaf {path} not ndarray")
                self.assertIsInstance(leaf_all, np.ndarray, f"all leaf {path} not ndarray")
                self.assertTrue(leaf_aux.flags.writeable, f"aux leaf {path} is read-only")
                self.assertTrue(leaf_all.flags.writeable, f"all leaf {path} is read-only")
                self.assertFalse(
                    np.shares_memory(leaf_aux, leaf_all),
                    f"aux and aux['all'] must not alias memory for {path}",
                )

            self.assertEqual(m1.aux["all"]["prev"]["prev_pair"].shape, (1, 8, 8, 128))
            self.assertEqual(m1.aux["all"]["prev"]["prev_dgram"].shape, (1, 8, 8, 64))
            # Exact bool -> float64 semantics on self.aux, bool preserved on self.aux["all"]
            self.assertEqual(m1.aux["bool_mask"].dtype, np.float64)
            self.assertEqual(m1.aux["all"]["bool_mask"].dtype, np.bool_)
            self.assertEqual(m1.aux["all"]["bool_mask"].shape, (1, 4))
            np.testing.assert_array_equal(m1.aux["bool_mask"], np.array([1.0, 0.0, 1.0, 0.0], dtype=np.float64))
            self.assertEqual(m1.aux["log"]["recycles"], 1)
            self.assertEqual(m1.aux["log"]["models"], [0])

            # In-place mutation of self.aux must succeed AND NOT corrupt self.aux["all"]!
            orig_all_pair = m1.aux["all"]["prev"]["prev_pair"].copy()
            orig_all_grad = m1.aux["all"]["grad"]["seq"].copy()
            m1.aux["prev"]["prev_pair"][0, 0, 0] = 999.0
            m1.aux["grad"]["seq"][0, 0, 0] = -123.0
            np.testing.assert_array_equal(m1.aux["all"]["prev"]["prev_pair"], orig_all_pair)
            np.testing.assert_array_equal(m1.aux["all"]["grad"]["seq"], orig_all_grad)

            # Multi-model run still stacks and averages across models
            m2 = _FakeDesignModel(recycle_mode="last")
            m2.run(num_recycles=1, num_models=2, models=[0, 1], backprop=False)
            self.assertEqual(m2.aux["all"]["atom_positions"].shape[0], 2)
            np.testing.assert_array_equal(m2.aux["atom_positions"], m2.aux["all"]["atom_positions"][0])

    def test_cuda_prep_model_syncs_prev_fn_when_rebuilding_fn(self):
        orig_prep = af_prep._af_prep._prep_model
        orig_flag = getattr(af_prep._af_prep, "_fbc_cuda_unchunked_patched", None)
        orig_max = cuda_utils._CUDA_UNCHUNKED_MAX_LEN
        orig_flash = cuda_utils._CUDA_ACTIVE_FLASH_BACKEND
        try:
            got = cuda_utils.enable_cuda_unchunked_prep(max_len=512, require_cuda=False)
            self.assertEqual(got, 512)
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = "cueq_tri_attn"

            class _GC:
                def __init__(self):
                    self.subbatch_size = 4
                    self.bfloat16 = True

            class _ModelCfg:
                def __init__(self):
                    self.global_config = _GC()

            class _Cfg:
                def __init__(self):
                    self.model = _ModelCfg()

            class _Runner:
                config = None

            class _DummyWithPrev(af_prep._af_prep):
                def __init__(self, lengths):
                    self._cfg = _Cfg()
                    self._lengths = lengths
                    self.opt = {"a": 1}

                def _get_model(self, cfg):
                    r = _Runner()
                    r.config = cfg
                    sb = cfg.model.global_config.subbatch_size
                    return {
                        "runner": r,
                        "fn": ("fn", sb),
                        "prev_fn": ("prev_fn", sb),
                        "_fbc_prev_fn_compiled": True,
                    }

                def restart(self, **kwargs):
                    pass

            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "0"}):
                d_over = _DummyWithPrev([313, 200])
                d_over._prep_model()
                self.assertEqual(d_over._cfg.model.global_config.subbatch_size, 4)
                self.assertEqual(d_over._model["fn"], ("fn", 4))
                self.assertEqual(d_over._model["prev_fn"], ("prev_fn", 4))
                self.assertIs(d_over._model["_fbc_prev_fn_compiled"], False)

            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "1"}):
                d_over_flash = _DummyWithPrev([313, 200])
                d_over_flash._prep_model()
                sb_flash = d_over_flash._cfg.model.global_config.subbatch_size
                self.assertIn(sb_flash, (32, 64, 128))
                self.assertEqual(d_over_flash._model["fn"], ("fn", sb_flash))
                self.assertEqual(d_over_flash._model["prev_fn"], ("prev_fn", sb_flash))
                self.assertIs(d_over_flash._model["_fbc_prev_fn_compiled"], False)
        finally:
            af_prep._af_prep._prep_model = orig_prep
            if orig_flag is None:
                if hasattr(af_prep._af_prep, "_fbc_cuda_unchunked_patched"):
                    delattr(af_prep._af_prep, "_fbc_cuda_unchunked_patched")
            else:
                af_prep._af_prep._fbc_cuda_unchunked_patched = orig_flag
            cuda_utils._CUDA_UNCHUNKED_MAX_LEN = orig_max
            cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = orig_flash

    def test_static_empty_extra_msa_dynamic_recheck_and_nested_jit_isolation(self):
        snap = gp.snapshot_af2_graph_patch_state()
        try:
            self.assertTrue(gp.enable_extra_msa_skip())
            m = _FakeDesignModel(recycle_mode="last")
            m._inputs["extra_msa_mask"] = np.zeros((1, 8), dtype=np.float32)

            # Nested jax.jit mirrors RunModel.apply / RunModel.apply_fn reading _CTX_STATIC_EMPTY_EXTRA_MSA
            inner_runner = jax.jit(
                lambda inp: jnp.float32(10.0) if gp._CTX_STATIC_EMPTY_EXTRA_MSA.get() else jnp.float32(1.0)
            )

            def _prev_with_runner(params, model_params, inputs, key):
                marker = inner_runner(inputs)
                prev = inputs["prev"]
                return {
                    "prev_msa_first_row": prev["prev_msa_first_row"] + marker,
                    "prev_pair": prev["prev_pair"] + marker,
                    "prev_pos": prev["prev_pos"] + marker,
                }

            def _full_with_runner(params, model_params, inputs, key):
                new_prev = _prev_with_runner(params, model_params, inputs, key)
                loss = jnp.mean(new_prev["prev_pos"])
                return loss, {"prev": new_prev, "grad": {"seq": jnp.zeros_like(params["seq"])}}

            m._model = {
                "prev_fn": jax.jit(_prev_with_runner),
                "fn": jax.jit(_full_with_runner),
                "grad_fn": jax.jit(jax.value_and_grad(_full_with_runner, has_aux=True, argnums=0)),
                "_fbc_prev_fn_compiled": False,
            }

            with patch.dict(
                os.environ,
                {
                    "FREEBINDCRAFT_AF2_GRAPH_PATCHES": "1",
                    "FREEBINDCRAFT_EXTRA_MSA_SKIP": "1",
                    "FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "1",
                    "FREEBINDCRAFT_VAL_FORILOOP": "0",
                },
                clear=False,
            ):
                # 1. All-zero concrete extra_msa_mask -> static_empty=True (marker=10.0 per recycle -> 20.0 total)
                aux_zero = m._recycle(m._model_params[0], num_recycles=1, backprop=True)
                self.assertAlmostEqual(float(aux_zero["loss"]), 20.0, places=5)
                self.assertNotIn("_fbc_static_empty_extra_msa", m._inputs)

                # 2. Mutate extra_msa_mask IN PLACE on the SAME model (same shape/dtype!) -> MUST NOT reuse skipped trace!
                m._inputs["extra_msa_mask"][0, 0] = 1.0
                aux_nz = m._recycle(m._model_params[0], num_recycles=1, backprop=True)
                self.assertAlmostEqual(float(aux_nz["loss"]), 2.0, places=5)

                # 3. Reset back to all-zero with a custom `pre` callback -> MUST fall back to static_empty=False!
                m._inputs["extra_msa_mask"][0, 0] = 0.0
                m._callbacks["model"]["pre"].append(lambda **_: None)
                aux_pre = m._recycle(m._model_params[0], num_recycles=1, backprop=True)
                self.assertAlmostEqual(float(aux_pre["loss"]), 2.0, places=5)
        finally:
            gp.restore_af2_graph_patch_state(snap)

    def test_real_colabdesign_get_model_attaches_prev_fn_across_model_types(self):
        pdb_path = str(ROOT / "example" / "ubiquitin_1ubq.pdb")
        for label, kw, prep_kw in (
            (
                "multimer_binder",
                dict(protocol="binder", use_multimer=True, num_recycles=1, model_names=[]),
                dict(pdb_filename=pdb_path, chain="A", binder_len=30, seed=1),
            ),
            (
                "ptm_binder",
                dict(protocol="binder", use_multimer=False, num_recycles=3, model_names=[]),
                dict(pdb_filename=pdb_path, chain="A", binder_len=30, seed=1),
            ),
            (
                "ptm_binder_dgram",
                dict(protocol="binder", use_multimer=False, use_dgram=True, num_recycles=1, model_names=[]),
                dict(pdb_filename=pdb_path, chain="A", binder_len=30, seed=1),
            ),
            (
                "ptm_monomer",
                dict(protocol="hallucination", use_templates=False, use_multimer=False, num_recycles=3, model_names=[]),
                dict(length=30),
            ),
        ):
            with self.subTest(model_type=label):
                m = mk_afdesign_model(**kw)
                m.prep_inputs(**prep_kw)
                self.assertIn("prev_fn", m._model)
                self.assertTrue(callable(m._model["prev_fn"]))
                self.assertIs(m._model["_fbc_prev_fn_compiled"], False)


class TestFilterBeforePdbIpsae(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tmp_path = Path(self.tmp.name)
        self.filters = {
            "1_pLDDT": {"threshold": 0.80, "higher": True},
            "1_pTM": {"threshold": 0.55, "higher": True},
            "1_i_pTM": {"threshold": 0.50, "higher": True},
            "1_pAE": {"threshold": 0.40, "higher": False},
            "1_i_pAE": {"threshold": 0.35, "higher": False},
            "2_pLDDT": {"threshold": 0.80, "higher": True},
            "2_pTM": {"threshold": 0.55, "higher": True},
            "2_i_pTM": {"threshold": 0.50, "higher": True},
            "2_pAE": {"threshold": 0.40, "higher": False},
            "2_i_pAE": {"threshold": 0.35, "higher": False},
        }

    def _make_fake_model(self, metrics_by_model, pae_by_model=None):
        class _FakePred:
            _target_len = 5
            _binder_len = 5

            def __init__(self):
                self.predict_calls = []
                self.save_pdb_calls = []
                self.aux = {}

            def predict(self, seq=None, models=None, num_recycles=None, verbose=False):
                m_idx = models[0]
                self.predict_calls.append(m_idx)
                pae = (pae_by_model or {}).get(m_idx, np.full((10, 10), 2.0, dtype=np.float32))
                self.aux = {"log": dict(metrics_by_model[m_idx]), "pae": pae}

            def save_pdb(self, path):
                self.save_pdb_calls.append(str(path))
                Path(path).write_text("ATOM\n", encoding="utf-8")

        return _FakePred()

    def test_cheap_filter_fail_model1_skips_save_pdb_and_calculate_ipsae(self):
        paths = campaign_state.generate_directories(self.tmp_path / "m1_fail")
        fake_model = self._make_fake_model({
            0: {"plddt": 0.62, "ptm": 0.45, "i_ptm": 0.12, "pae": 0.50, "i_pae": 0.80},
            1: {"plddt": 0.90, "ptm": 0.80, "i_ptm": 0.80, "pae": 0.10, "i_pae": 0.10},
        })
        adv = {"num_recycles_validation": 3}
        failure_updates = []
        tel = SimpleNamespace(
            counts={"n_mpnn_m1_passed": 0, "n_mpnn_af2_passed": 0},
            step_stats={},
            subs={},
            add_sub=lambda k, v: tel.subs.__setitem__(k, tel.subs.get(k, 0.0) + v),
        )

        with patch.object(colabdesign_utils, "calculate_ipsae", side_effect=AssertionError("must skip ipSAE")) as ipsae_mock, \
             patch.object(colabdesign_utils, "pr_relax_batch", side_effect=AssertionError("must skip relax")), \
             patch.object(colabdesign_utils, "update_failures", side_effect=lambda _f, d: failure_updates.append(dict(d))):
            stats, passed, failures = colabdesign_utils.predict_binder_complex(
                fake_model, "AAAAA", "D1_mpnn1", "t.pdb", "A", 5, "traj.pdb",
                [0, 1], adv, self.filters, paths, "fail.csv", use_pyrosetta=False, backend="tmol", telemetry=tel,
            )

        self.assertFalse(passed)
        self.assertEqual(fake_model.predict_calls, [0])
        self.assertEqual(fake_model.save_pdb_calls, [])
        self.assertEqual(ipsae_mock.call_count, 0)
        self.assertEqual(list(Path(paths["MPNN"]).glob("*.pdb")), [])
        self.assertEqual(stats[1], {"pLDDT": 0.62, "pTM": 0.45, "i_pTM": 0.12, "pAE": 0.5, "i_pAE": 0.8, "ipSAE": None})
        self.assertEqual(failures, {"1_pLDDT": 1, "1_pTM": 1, "1_i_pTM": 1, "1_pAE": 1, "1_i_pAE": 1})
        self.assertEqual(failure_updates, [failures])
        self.assertEqual(tel.counts["n_mpnn_m1_passed"], 0)
        self.assertEqual(tel.counts["n_mpnn_af2_passed"], 0)
        self.assertNotIn("ipsae_val_s", tel.subs)

    def test_cheap_filter_fail_model2_skips_model2_pdb_ipsae_and_deletes_model1_pdb(self):
        paths = campaign_state.generate_directories(self.tmp_path / "m2_fail")
        fake_model = self._make_fake_model({
            0: {"plddt": 0.88, "ptm": 0.72, "i_ptm": 0.68, "pae": 0.15, "i_pae": 0.20},
            1: {"plddt": 0.85, "ptm": 0.70, "i_ptm": 0.65, "pae": 0.18, "i_pae": 0.42},
        })
        adv = {"num_recycles_validation": 3}
        ipsae_calls = []

        with patch.object(colabdesign_utils, "calculate_ipsae", side_effect=lambda *a: (ipsae_calls.append(a), {"ipSAE": 0.71})[1]), \
             patch.object(colabdesign_utils, "pr_relax_batch", side_effect=AssertionError("must skip relax")), \
             patch.object(colabdesign_utils, "update_failures", return_value=None):
            stats, passed, failures = colabdesign_utils.predict_binder_complex(
                fake_model, "AAAAA", "D2_mpnn1", "t.pdb", "A", 5, "traj.pdb",
                [0, 1], adv, self.filters, paths, "fail.csv", use_pyrosetta=False, backend="tmol",
            )

        self.assertFalse(passed)
        self.assertEqual(fake_model.predict_calls, [0, 1])
        self.assertEqual(len(fake_model.save_pdb_calls), 1)
        self.assertTrue(fake_model.save_pdb_calls[0].endswith("_model1.pdb"))
        self.assertEqual(len(ipsae_calls), 1)
        self.assertEqual(list(Path(paths["MPNN"]).glob("*.pdb")), [])
        self.assertEqual(stats[1]["ipSAE"], 0.71)
        self.assertIsNone(stats[2]["ipSAE"])
        self.assertEqual(failures, {"2_i_pAE": 1})

    def test_passing_and_ipsae_only_fail_preserve_pdb_ipsae_and_downstream_check_filters(self):
        paths = campaign_state.generate_directories(self.tmp_path / "ipsae_only_fail")
        fake_model = self._make_fake_model(
            {
                0: {"plddt": 0.796, "ptm": 0.70, "i_ptm": 0.65, "pae": 0.15, "i_pae": 0.25},
                1: {"plddt": 0.85, "ptm": 0.72, "i_ptm": 0.68, "pae": 0.14, "i_pae": 0.22},
            },
            pae_by_model={
                0: np.full((10, 10), 20.0, dtype=np.float32),
                1: np.full((10, 10), 20.0, dtype=np.float32),
            },
        )
        filters_with_ipsae = dict(
            self.filters,
            **{
                "1_ipSAE": {"threshold": 0.50, "higher": True},
                "2_ipSAE": {"threshold": 0.50, "higher": True},
                "Average_ipSAE": {"threshold": 0.50, "higher": True},
            },
        )
        adv = {"num_recycles_validation": 3}
        relax_calls = []

        with patch.object(colabdesign_utils, "pr_relax_batch", side_effect=lambda pairs, **kw: relax_calls.append(pairs)), \
             patch.object(colabdesign_utils, "update_failures", side_effect=AssertionError("no early failures")):
            stats, passed, failures = colabdesign_utils.predict_binder_complex(
                fake_model, "AAAAA", "D3_mpnn1", "t.pdb", "A", 5, "traj.pdb",
                [0, 1], adv, filters_with_ipsae, paths, "fail.csv", use_pyrosetta=False, backend="tmol",
            )

        self.assertTrue(passed)
        self.assertEqual(failures, {})
        self.assertEqual(len(fake_model.save_pdb_calls), 2)
        self.assertEqual(len(relax_calls), 1)
        self.assertEqual(stats[1]["pLDDT"], 0.80)
        self.assertEqual(stats[1]["ipSAE"], 0.0)
        self.assertEqual(stats[2]["ipSAE"], 0.0)

        avgs = generic_utils.calculate_averages(stats)
        labels = ["Average_ipSAE", "1_ipSAE", "2_ipSAE", "1_pLDDT", "2_pLDDT"]
        row = [avgs["ipSAE"], stats[1]["ipSAE"], stats[2]["ipSAE"], stats[1]["pLDDT"], stats[2]["pLDDT"]]
        unmet = generic_utils.check_filters(row, labels, filters_with_ipsae)
        self.assertEqual(set(unmet), {"1_ipSAE", "2_ipSAE", "Average_ipSAE"})

    def test_save_all_keeps_pdb_and_ipsae_on_cheap_filter_fail(self):
        paths = campaign_state.generate_directories(self.tmp_path / "save_all")
        fake_model = self._make_fake_model({
            0: {"plddt": 0.50, "ptm": 0.40, "i_ptm": 0.10, "pae": 0.60, "i_pae": 0.85},
        })
        adv = {"num_recycles_validation": 3, "save_all": True}
        with patch.object(colabdesign_utils, "pr_relax_batch", side_effect=AssertionError("must not relax rejected")), \
             patch.object(colabdesign_utils, "update_failures", return_value=None):
            stats, passed, failures = colabdesign_utils.predict_binder_complex(
                fake_model, "AAAAA", "D4_mpnn1", "t.pdb", "A", 5, "traj.pdb",
                [0], adv, self.filters, paths, "fail.csv", use_pyrosetta=False, backend="tmol",
            )

        self.assertFalse(passed)
        self.assertIn("1_pLDDT", failures)
        self.assertEqual(len(fake_model.save_pdb_calls), 1)
        self.assertTrue((Path(paths["MPNN"]) / "D4_mpnn1_model1.pdb").is_file())
        self.assertIsNotNone(stats[1]["ipSAE"])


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

    def test_compare_parity_kabsch_monomer_and_target_aligned_binder_rmsd(self):
        filters = json.loads((ROOT / "settings_filters" / "default_filters.json").read_text(encoding="utf-8"))
        rng = np.random.default_rng(7)
        pts = rng.normal(size=(20, 3)) * 10.0

        rot90 = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
        pts_rot = pts @ rot90.T + np.array([25.0, -12.0, 8.0])
        mono_ref = [{"cand_id": 0, "model_idx": 0, "N": 20, "pLDDT": 0.90, "pTM": 0.75, "pAE": 0.15, "ca_xyz": pts.tolist()}]
        mono_tst = [{"cand_id": 0, "model_idx": 0, "N": 20, "pLDDT": 0.90, "pTM": 0.75, "pAE": 0.15, "ca_xyz": pts_rot.tolist()}]
        res_mono = bench_af2_val_batch._compare_parity(mono_ref, mono_tst, mode="monomer", expected_N=20, filters=filters)
        self.assertTrue(res_mono["passed"], res_mono)
        self.assertGreater(res_mono["max_abs_d_ca_rmsd"], 10.0)
        self.assertLess(res_mono["max_abs_d_kabsch_ca_rmsd"], 1e-5)

        pts_shifted = pts.copy()
        pts_shifted[12:] += np.array([2.0, 0.0, 0.0])
        cplx_ref = [{
            "cand_id": 0, "model_idx": 0, "N": 20,
            "pLDDT": 0.92, "pTM": 0.82, "i_pTM": 0.80, "pAE": 0.12, "i_pAE": 0.18, "ipSAE": 0.72,
            "ca_xyz": pts.tolist(),
        }]
        cplx_tst = [{
            "cand_id": 0, "model_idx": 0, "N": 20,
            "pLDDT": 0.92, "pTM": 0.82, "i_pTM": 0.80, "pAE": 0.12, "i_pAE": 0.18, "ipSAE": 0.72,
            "ca_xyz": pts_shifted.tolist(),
        }]
        res_shift = bench_af2_val_batch._compare_parity(
            cplx_ref, cplx_tst, mode="complex", expected_N=20, filters=filters, target_len=12
        )
        self.assertFalse(res_shift["passed"])
        self.assertEqual(res_shift["determined_checked"], 1)
        self.assertAlmostEqual(res_shift["max_abs_d_target_aligned_binder_rmsd"], 2.0, places=4)
        self.assertTrue(any("target_aligned_binder_rmsd" in f for f in res_shift["failures"]), res_shift["failures"])

        pts_ok = pts + 0.005
        cplx_ok = [dict(cplx_ref[0], ca_xyz=pts_ok.tolist())]
        res_ok = bench_af2_val_batch._compare_parity(
            cplx_ref, cplx_ok, mode="complex", expected_N=20, filters=filters, target_len=12
        )
        self.assertTrue(res_ok["passed"], res_ok)
        self.assertLess(res_ok["max_abs_d_determined_target_aligned_binder_rmsd"], 0.02)

    def test_real_pdl1_fixture_loader(self):
        pdb_path, seqs = bench_af2_val_batch._load_real_pdl1_fixture(103)
        self.assertTrue(Path(pdb_path).is_file())
        self.assertGreaterEqual(len(seqs), 4)
        self.assertTrue(all(len(s) == 103 for s in seqs))


class TestRealAF2ParityOnAccelerator(unittest.TestCase):
    """End-to-end parity tests with real AF2 weights when running on Metal/CUDA GPU."""

    @classmethod
    def setUpClass(cls):
        cls.params_dir = _resolve_af2_params_dir()
        cls.backend = jax.default_backend().lower()
        if cls.params_dir is None or cls.backend not in ("metal", "gpu", "cuda"):
            raise unittest.SkipTest(
                f"Requires real AF2 params and Metal/CUDA accelerator (backend={cls.backend}, params={cls.params_dir})"
            )
        from functions import check_jax_gpu, perform_advanced_settings_check

        check_jax_gpu()
        cls.adv = perform_advanced_settings_check(
            json.loads((ROOT / "settings_advanced" / "default_4stage_multimer.json").read_text(encoding="utf-8")),
            str(ROOT),
        )
        cls.adv["af_params_dir"] = str(cls.params_dir)

    def test_real_af2_lean_stopped_recycle_parity_multimer_1rec_and_3rec(self):
        # Test deterministic (`dropout=False`) folded PDL1 binder sequence in both
        # production BF16 (1 and 3 recycles) and exact FP32 (`default_matmul_precision("highest")`).
        pdb_path, seqs = bench_af2_val_batch._load_real_pdl1_fixture(103)
        rt = colabdesign_utils.TrajectoryDesignRuntime()
        m = rt.prepare(pdb_path, "A", None, 103, 42, -0.3, self.adv)
        m.set_seq(seq=seqs[0])
        m.set_opt(dropout=False, hard=True, soft=False, temp=1.0)
        mp = m._model_params[0]
        try:
            for num_rec in (1, 3):
                with self.subTest(precision="bf16", num_recycles=num_rec):
                    m.key = Key(seed=101 + num_rec).get
                    with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
                        aux_ref = m._recycle(mp, num_recycles=num_rec, backprop=True)
                        k_ref = m.key()

                    m.key = Key(seed=101 + num_rec).get
                    with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "1", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
                        aux_lean = m._recycle(mp, num_recycles=num_rec, backprop=True)
                        k_lean = m.key()
                    self.assertTrue(m._model["_fbc_prev_fn_compiled"])

                    np.testing.assert_array_equal(np.asarray(k_ref), np.asarray(k_lean))
                    self.assertGreaterEqual(float(np.mean(np.asarray(aux_ref["plddt"]))), 0.70)

                    ca_ref = np.asarray(aux_ref["prev"]["prev_pos"])[:, 1, :]
                    ca_lean = np.asarray(aux_lean["prev"]["prev_pos"])[:, 1, :]
                    ca_rmsd = float(np.sqrt(np.mean(np.sum((ca_ref - ca_lean) ** 2, axis=-1))))
                    bf16_ca_rmsd_ceil = 0.10 if self.backend == "metal" else 0.20
                    self.assertLessEqual(
                        ca_rmsd,
                        bf16_ca_rmsd_ceil,
                        msg=f"bf16 CA RMSD={ca_rmsd} > {bf16_ca_rmsd_ceil} at num_rec={num_rec} (backend={self.backend})",
                    )

                    loss_d = abs(float(aux_ref["loss"]) - float(aux_lean["loss"]))
                    self.assertLessEqual(loss_d, 1e-2, msg=f"bf16 loss_d={loss_d} at num_rec={num_rec}")

                    g_ref = np.asarray(aux_ref["grad"]["seq"], dtype=np.float64).ravel()
                    g_lean = np.asarray(aux_lean["grad"]["seq"], dtype=np.float64).ravel()
                    cos = float(np.dot(g_ref, g_lean) / (np.linalg.norm(g_ref) * np.linalg.norm(g_lean) + 1e-12))
                    # Deterministic Metal hits ~1.0 in BF16; on CUDA (e.g. Blackwell sm_120)
                    # non-associative parallel BF16 reductions + DCE'd prev_fn fusion yield ~0.988-0.993
                    # even with autotune=0 (matching stock-vs-stock BF16 ~0.986-0.988), while FP32 highest
                    # below enforces exact >= 0.9999 parity on both R1 and R3.
                    bf16_cos_floor = 0.9995 if self.backend == "metal" else 0.985
                    self.assertGreaterEqual(
                        cos,
                        bf16_cos_floor,
                        msg=f"bf16 grad_cos={cos} < {bf16_cos_floor} at num_rec={num_rec} (backend={self.backend})",
                    )
        finally:
            rt.invalidate()

        # FP32 exactness check (true 23-bit FP32 via default_matmul_precision("highest"), dropout=False)
        # Verify BOTH R1 and R3 match exactly between LEAN=0 (fn) and LEAN=1 (prev_fn).
        with jax.default_matmul_precision("highest"):
            m_fp32 = mk_afdesign_model(
                protocol="binder",
                use_multimer=True,
                use_bfloat16=False,
                num_recycles=3,
                data_dir=str(self.params_dir),
                model_names=["model_1_multimer_v3"],
            )
            try:
                m_fp32.prep_inputs(pdb_filename=pdb_path, chain="A", binder_len=103, seed=42)
                colabdesign_utils.add_rg_loss(m_fp32, 0.3)
                colabdesign_utils.add_i_ptm_loss(m_fp32, 0.05)
                m_fp32.set_seq(seq=seqs[0])
                m_fp32.set_opt(dropout=False, hard=True, soft=False, temp=1.0)
                mp32 = m_fp32._model_params[0]

                for num_rec32 in (1, 3):
                    with self.subTest(precision="fp32", num_recycles=num_rec32):
                        m_fp32.key = Key(seed=201 + num_rec32).get
                        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
                            aux_ref32 = m_fp32._recycle(mp32, num_recycles=num_rec32, backprop=True)
                            k_ref32 = m_fp32.key()

                        m_fp32.key = Key(seed=201 + num_rec32).get
                        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "1", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
                            aux_lean32 = m_fp32._recycle(mp32, num_recycles=num_rec32, backprop=True)
                            k_lean32 = m_fp32.key()
                        self.assertTrue(m_fp32._model["_fbc_prev_fn_compiled"])

                        np.testing.assert_array_equal(np.asarray(k_ref32), np.asarray(k_lean32))
                        pos_d = float(
                            np.max(np.abs(np.asarray(aux_ref32["prev"]["prev_pos"]) - np.asarray(aux_lean32["prev"]["prev_pos"])))
                        )
                        self.assertLessEqual(pos_d, 1e-3, msg=f"fp32 prev_pos max_diff={pos_d} at num_rec={num_rec32}")
                        loss_d32 = abs(float(aux_ref32["loss"]) - float(aux_lean32["loss"]))
                        self.assertLessEqual(loss_d32, 1e-4, msg=f"fp32 loss_d={loss_d32} at num_rec={num_rec32}")
                        g_ref32 = np.asarray(aux_ref32["grad"]["seq"], dtype=np.float64).ravel()
                        g_lean32 = np.asarray(aux_lean32["grad"]["seq"], dtype=np.float64).ravel()
                        cos32 = float(np.dot(g_ref32, g_lean32) / (np.linalg.norm(g_ref32) * np.linalg.norm(g_lean32) + 1e-12))
                        self.assertGreaterEqual(cos32, 0.9999, msg=f"fp32 grad_cos={cos32} at num_rec={num_rec32}")
            finally:
                del m_fp32
                gc.collect()
                jax.clear_caches()
                colabdesign_utils._clear_metal_cache()

    def test_real_af2_opt_in_val_foriloop_parity_on_determined_pdl1_complex(self):
        pdb_path, seqs = bench_af2_val_batch._load_real_pdl1_fixture(103)
        adv_val = dict(self.adv, num_recycles_validation=3)
        val_rt = colabdesign_utils.ValidationModelRuntime()
        m = val_rt.get_complex_model(pdb_path, "A", pdb_path, 103, adv_val, False)
        try:
            with patch.dict(os.environ, {"FREEBINDCRAFT_VAL_FORILOOP": "0"}):
                m.predict(seq=seqs[0], models=[0], num_recycles=3, seed=42, verbose=False)
                ref_log = dict(m.aux["log"])
                ref_pae = np.asarray(m.aux["pae"]).copy()
                ref_ca = np.asarray(m.aux["atom_positions"])[:, 1, :].copy()
                k_ref = np.asarray(m.key())

            with patch.dict(os.environ, {"FREEBINDCRAFT_VAL_FORILOOP": "1"}):
                m.predict(seq=seqs[0], models=[0], num_recycles=3, seed=42, verbose=False)
                fi_log = dict(m.aux["log"])
                fi_pae = np.asarray(m.aux["pae"]).copy()
                fi_ca = np.asarray(m.aux["atom_positions"])[:, 1, :].copy()
                k_fi = np.asarray(m.key())

            np.testing.assert_array_equal(k_ref, k_fi)
            self.assertGreaterEqual(ref_log["plddt"], 0.80)
            for mk in ("plddt", "ptm", "i_ptm", "pae", "i_pae"):
                self.assertLessEqual(abs(ref_log[mk] - fi_log[mk]), 0.01, msg=mk)
            ipsae_ref = colabdesign_utils.calculate_ipsae(ref_pae, m._target_len, m._binder_len)["ipSAE"]
            ipsae_fi = colabdesign_utils.calculate_ipsae(fi_pae, m._target_len, m._binder_len)["ipSAE"]
            self.assertLessEqual(abs(ipsae_ref - ipsae_fi), 0.02)
            raw_rmsd = float(np.sqrt(np.mean(np.sum((ref_ca - fi_ca) ** 2, axis=-1))))
            tb_rmsd = bench_af2_val_batch._target_aligned_binder_rmsd(ref_ca, fi_ca, m._target_len)
            self.assertLessEqual(raw_rmsd, 0.05)
            self.assertLessEqual(tb_rmsd, 0.05)
        finally:
            val_rt.invalidate()


if __name__ == "__main__":
    unittest.main()
