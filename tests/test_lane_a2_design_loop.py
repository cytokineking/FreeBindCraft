# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Unit and numerical parity tests for Lane A2 (opt/design-loop-host)."""
from __future__ import annotations

import argparse
import ast
import contextlib
import copy
import io
import json
import os
from pathlib import Path
import pickle
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import weakref

import jax
import jax.numpy as jnp
import numpy as np

from colabdesign.af import design as af_design
from colabdesign.af import utils as af_utils
from colabdesign.shared import model as shared_model
from colabdesign.shared.utils import Key
from functions import colabdesign_utils, design_loop, generic_utils

ROOT = Path(__file__).resolve().parents[1]


class _TrackedDeviceArray:
    """Minimal wrapper around a real JAX array that counts every D2H host conversion."""

    def __init__(self, jax_arr, name: str, transfer_log: list[str]):
        self._arr = jax_arr
        self.name = name
        self._log = transfer_log
        self.shape = jax_arr.shape
        self.dtype = jax_arr.dtype

    def __array__(self, dtype=None, copy=None):
        self._log.append(self.name)
        arr = np.asarray(self._arr)
        if dtype is not None:
            arr = arr.astype(dtype)
        return arr


class _MiniDesignModel(shared_model.design_model, af_design._af_design, af_utils._af_utils):
    """Minimal self-contained model exercising _single, _recycle, run, step, design, and semigreedy."""

    def __init__(
        self,
        L_target: int = 6,
        L_binder: int = 4,
        *,
        loss_sequence: list[float] | None = None,
        track_transfers: bool = False,
        post_callbacks=None,
        seed: int = 42,
    ):
        L = L_target + L_binder
        self.protocol = "binder"
        self._num = 1
        self._len = L_binder
        self._target_len = L_target
        self._binder_len = L_binder
        self._lengths = [L_target, L_binder]
        self._args = {
            "recycle_mode": "last",
            "clear_prev": True,
            "use_dgram": False,
            "use_initial_guess": False,
            "use_initial_atom_pos": False,
            "debug": False,
            "redesign": False,
            "optimizer": "sgd",
            "best_metric": "loss",
            "traj_iter": 1,
            "traj_max": 10000,
            "alphabet_size": 20,
            "shuffle_first": True,
        }
        self.opt = {
            "num_recycles": 1,
            "num_models": 1,
            "sample_models": False,
            "hard": 0.0,
            "soft": 0.0,
            "temp": 1.0,
            "dropout": False,
            "pssm_hard": True,
            "norm_seq_grad": True,
            "alpha": 2.0,
            "learning_rate": 0.1,
            "fape_cutoff": 10.0,
            "weights": {"plddt": 0.1, "pae": 0.1},
        }
        self._opt = copy.deepcopy(self.opt)
        self._callbacks = {
            "model": {"pre": [], "post": [], "loss": []},
            "design": {"pre": [], "post": list(post_callbacks or [])},
        }
        self._params = {"seq": np.ones((1, L_binder, 20), dtype=np.float32) * 0.05}
        self._inputs = {
            "residue_index": np.arange(L, dtype=np.int32),
            "bias": np.zeros((L_binder, 20), dtype=np.float32),
            "batch": {
                "all_atom_positions": np.arange(L * 37 * 3, dtype=np.float32).reshape(L, 37, 3) * 0.01,
            },
        }
        self._tmp = {
            "traj": {"seq": [], "xyz": [], "plddt": [], "pae": []},
            "log": [],
            "best": {},
        }
        self._k = 0
        self._model_names = ["model_1", "model_2"]
        self._model_params = [{"scale": jnp.float32(1.0)}, {"scale": jnp.float32(1.5)}]
        self.key = Key(seed=seed).get
        self.transfer_log: list[str] = []
        self._loss_seq = list(loss_sequence) if loss_sequence is not None else []
        self._call_idx = 0
        self._track_transfers = track_transfers

        def _wrap(val, name):
            if track_transfers:
                return _TrackedDeviceArray(val, name, self.transfer_log)
            return val

        def _forward_core(params, model_params, inputs, key):
            scale = model_params["scale"]
            prev = inputs["prev"]
            seq_val = params["seq"]
            opt = inputs["opt"]
            k_noise = jax.random.uniform(key, shape=(), dtype=jnp.float32) * jnp.float32(1e-3)
            seq_sum = jnp.sum(seq_val) * jnp.float32(1e-3)
            soft_mix = jnp.float32(opt["soft"]) * jnp.float32(0.1) + jnp.float32(opt["temp"]) * jnp.float32(0.01)
            new_prev = {
                "prev_msa_first_row": prev["prev_msa_first_row"] * 0.5 + scale + seq_sum + k_noise,
                "prev_pair": prev["prev_pair"] * 0.5 + scale + seq_sum + k_noise,
                "prev_pos": prev["prev_pos"] * 0.5 + scale + seq_sum + k_noise,
            }
            loss_override = None
            if self._loss_seq:
                idx = min(self._call_idx, len(self._loss_seq) - 1)
                loss_override = jnp.float32(self._loss_seq[idx])
            loss_val = (
                loss_override + seq_sum * jnp.float32(0.0)
                if loss_override is not None
                else jnp.mean(jnp.square(seq_val - jnp.float32(0.25))) + soft_mix + jnp.mean(new_prev["prev_pos"]) * jnp.float32(1e-3)
            )
            aux = {
                "atom_positions": new_prev["prev_pos"],
                "atom_mask": jnp.ones((L, 37), dtype=jnp.float32),
                "residue_index": jnp.arange(L, dtype=jnp.int32),
                "aatype": jnp.zeros((L,), dtype=jnp.int32),
                "plddt": jnp.full((L,), 0.85, dtype=jnp.float32) + seq_sum,
                "pae": jnp.full((L, L), 2.5, dtype=jnp.float32) + seq_sum,
                "ptm": jnp.float32(0.75) + soft_mix * jnp.float32(0.01),
                "i_ptm": jnp.float32(0.70) + soft_mix * jnp.float32(0.01),
                "cmap": jnp.full((L, L), 0.3, dtype=jnp.float32),
                "i_cmap": jnp.full((L, L), 0.2, dtype=jnp.float32),
                "bool_mask": jnp.asarray([True, False, True, False], dtype=jnp.bool_),
                "seq": {
                    "pseudo": seq_val,
                    "hard": seq_val,
                    "logits": seq_val * jnp.float32(2.0),
                },
                "prev": new_prev,
                "losses": {"plddt": jnp.float32(0.15) + soft_mix * jnp.float32(0.01), "pae": jnp.float32(0.10)},
            }
            return loss_val, aux

        def _fn(params, model_params, inputs, key):
            loss_val, aux = _forward_core(params, model_params, inputs, key)
            if self._loss_seq:
                self._call_idx += 1
            if track_transfers:
                aux["cmap"] = _wrap(aux["cmap"], "cmap")
                aux["i_cmap"] = _wrap(aux["i_cmap"], "i_cmap")
                aux["prev"] = {
                    "prev_msa_first_row": _wrap(aux["prev"]["prev_msa_first_row"], "prev_msa_first_row"),
                    "prev_pair": _wrap(aux["prev"]["prev_pair"], "prev_pair"),
                    "prev_pos": _wrap(aux["prev"]["prev_pos"], "prev_pos"),
                }
            return loss_val, aux

        def _grad_fn(params, model_params, inputs, key):
            (loss_val, aux), grad = jax.value_and_grad(_forward_core, has_aux=True, argnums=0)(
                params, model_params, inputs, key
            )
            self._call_idx += 1
            if track_transfers:
                aux["cmap"] = _wrap(aux["cmap"], "cmap")
                aux["i_cmap"] = _wrap(aux["i_cmap"], "i_cmap")
                aux["prev"] = {
                    "prev_msa_first_row": _wrap(aux["prev"]["prev_msa_first_row"], "prev_msa_first_row"),
                    "prev_pair": _wrap(aux["prev"]["prev_pair"], "prev_pair"),
                    "prev_pos": _wrap(aux["prev"]["prev_pos"], "prev_pos"),
                }
            return (loss_val, aux), grad

        self._model = {
            "fn": _fn,
            "grad_fn": _grad_fn,
        }
        self.set_optimizer()


class TestCommit1LazyAuxAndD2HSlimming(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        colabdesign_utils._install_colabdesign_runtime_optimizations()

    def test_isinstance_dict_writable_non_aliasing_aux_all_and_save_best(self):
        m = _MiniDesignModel(loss_sequence=[0.9, 0.5, 0.5, 0.7])
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            # Step 0: loss = 0.9 -> becomes best (step 0)
            m.step(num_recycles=0, models=[0], save_best=True, verbose=False)
            self.assertIsInstance(m.aux, dict)
            self.assertIsInstance(m.aux["all"], dict)
            self.assertIsInstance(m._tmp["best"]["aux"], dict)
            self.assertIsInstance(m._tmp["best"]["aux"]["all"], dict)
            self.assertAlmostEqual(m._tmp["best"]["metric"], 0.9, places=6)

            # Step 1: loss = 0.5 -> becomes new best, tag its plddt to test first-winner tie-breaking
            m.step(num_recycles=0, models=[0], save_best=True, verbose=False)
            self.assertAlmostEqual(m._tmp["best"]["metric"], 0.5, places=6)
            winner_step1_plddt = m._tmp["best"]["aux"]["plddt"].copy()
            self.assertEqual(len(m._tmp["log"]), 2)

            # Mutate self.aux AND self.aux["all"] in place -> MUST NOT corrupt _tmp["best"]["aux"] or each other!
            m.aux["plddt"][0] = -999.0
            m.aux["all"]["plddt"][0, 0] = -888.0
            np.testing.assert_array_equal(m._tmp["best"]["aux"]["plddt"], winner_step1_plddt)
            np.testing.assert_array_equal(m._tmp["best"]["aux"]["all"]["plddt"][0], winner_step1_plddt)
            self.assertFalse(np.shares_memory(m.aux["plddt"], m.aux["all"]["plddt"]))
            self.assertFalse(np.shares_memory(m.aux["plddt"], m._tmp["best"]["aux"]["plddt"]))
            self.assertFalse(
                np.shares_memory(m._tmp["best"]["aux"]["plddt"], m._tmp["best"]["aux"]["all"]["plddt"])
            )

            # Mutating best["aux"] BEFORE reading best["aux"]["all"] must not alias
            m._tmp["best"]["aux"]["atom_positions"][0, 0, 0] = 12345.0
            self.assertNotEqual(float(m._tmp["best"]["aux"]["all"]["atom_positions"][0, 0, 0, 0]), 12345.0)

            # Step 2: EXACT TIE (loss = 0.5) -> first-winner tie-breaking keeps step 1's best!
            m._params["seq"] = m._params["seq"] + 10.0
            m.step(num_recycles=0, models=[0], save_best=True, verbose=False)
            self.assertAlmostEqual(m._tmp["best"]["metric"], 0.5, places=6)
            self.assertEqual(float(m._tmp["best"]["aux"]["atom_positions"][0, 0, 0]), 12345.0)

    def test_d2h_slimming_lazy_best_and_skip_traj_capture(self):
        m = _MiniDesignModel(loss_sequence=[0.8, 0.4, 0.3], track_transfers=True)
        m._fbc_skip_traj_capture = True
        dget_calls = []
        orig_dget = colabdesign_utils.jax.device_get

        def _spy_dget(x):
            dget_calls.append(x)
            return orig_dget(x)

        with (
            patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}),
            patch.object(colabdesign_utils.jax, "device_get", side_effect=_spy_dget),
        ):
            for _ in range(3):
                m.step(num_recycles=0, models=[0], save_best=True, verbose=False)

        # 1. ZERO D2H transfers of prev/cmap/i_cmap across all 3 improving steps!
        self.assertEqual(m.transfer_log, [])
        # 2. Exactly ONE batched device_get call per step (for the tiny scalar log bundle only)!
        self.assertEqual(len(dget_calls), 3)
        # 3. _tmp["traj"] capture skipped completely when animations are off!
        self.assertEqual(m._tmp["traj"], {"seq": [], "xyz": [], "plddt": [], "pae": []})
        # 4. Lazy best_aux kept non-heavy tensors deferred on-device (0 eager D2H on all 3 save_best hits)!
        self.assertTrue(m._tmp["best"]["aux"]._has_deferred("atom_positions"))
        self.assertTrue(m._tmp["best"]["aux"]._has_deferred("pae"))
        self.assertTrue(m._tmp["best"]["aux"]._has_deferred("plddt"))
        self.assertNotIn("prev", m._tmp["best"]["aux"])
        self.assertNotIn("cmap", m._tmp["best"]["aux"])
        self.assertNotIn("i_cmap", m._tmp["best"]["aux"])

        # Explicit on-demand access STILL materializes writable non-aliased arrays!
        cmap_host = m.aux["cmap"]
        self.assertIsInstance(cmap_host, np.ndarray)
        self.assertTrue(cmap_host.flags.writeable)
        self.assertIn("cmap", m.transfer_log)
        self.assertNotIn("prev_pair", m.transfer_log)

    def test_traj_capture_batches_on_device_ca_slice_when_animations_enabled(self):
        m = _MiniDesignModel(loss_sequence=[0.5])
        m._fbc_skip_traj_capture = False
        dget_calls = []
        orig_dget = colabdesign_utils.jax.device_get

        def _spy_dget(x):
            dget_calls.append(x)
            return orig_dget(x)

        with (
            patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}),
            patch.object(colabdesign_utils.jax, "device_get", side_effect=_spy_dget),
        ):
            m.step(num_recycles=0, models=[0], save_best=False, verbose=False)

        # 2 batched device_get calls total: 1 for scalar log bundle + 1 for (seq_pseudo, ca_xyz[L,3], plddt, pae)
        self.assertEqual(len(dget_calls), 2)
        self.assertEqual(len(m._tmp["traj"]["xyz"]), 1)
        self.assertEqual(m._tmp["traj"]["xyz"][0].shape, (10, 3))
        # Full [L, 37, 3] atom_positions and full seq dict stayed deferred (never materialized!)
        self.assertTrue(m.aux._has_deferred("atom_positions"))
        self.assertTrue(m.aux._has_deferred("seq"))

    def test_intermediate_recycles_keep_prev_on_device_without_d2h(self):
        m = _MiniDesignModel(loss_sequence=[0.7, 0.4])
        seen_large_transfers: list[tuple[int, ...]] = []
        orig_asarray = colabdesign_utils.np.asarray

        def _spy_asarray(a, *args, **kwargs):
            if isinstance(a, jax.Array):
                shape = getattr(a, "shape", ())
                if len(shape) == 3 and shape[-1] == 128:
                    seen_large_transfers.append(tuple(shape))
            return orig_asarray(a, *args, **kwargs)

        with (
            patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}),
            patch.object(colabdesign_utils.np, "asarray", side_effect=_spy_asarray),
        ):
            m.step(num_recycles=2, models=[0], save_best=True, verbose=False)
            m.step(num_recycles=2, models=[0], save_best=True, verbose=False)
            self.assertIsInstance(m._inputs["prev"]["prev_pair"], jax.Array)
            self.assertEqual(seen_large_transfers, [])
            pair = m.aux["prev"]["prev_pair"]
            self.assertEqual(pair.shape, (10, 10, 128))
            self.assertTrue(pair.flags.writeable)
            self.assertEqual(seen_large_transfers, [(10, 10, 128)])

    def test_save_trajectory_pickle_and_custom_callback_compatibility(self):
        seen_in_callback: list[tuple[bool, tuple[int, ...]]] = []

        def _custom_cb(model):
            self.assertIsInstance(model.aux, dict)
            pair = model.aux["prev"]["prev_pair"]
            cmap = model.aux["cmap"]
            pair[0, 0, 0] = 7.5
            seen_in_callback.append((pair.flags.writeable, cmap.shape))

        m = _MiniDesignModel(loss_sequence=[0.6, 0.2], track_transfers=True, post_callbacks=[_custom_cb])
        m._fbc_keep_heavy_aux = True
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m.step(num_recycles=0, models=[0], save_best=True, verbose=False)
            m.step(num_recycles=0, models=[0], save_best=True, verbose=False)

        self.assertEqual(seen_in_callback, [(True, (10, 10)), (True, (10, 10))])
        blob = pickle.dumps(m.aux["all"], protocol=pickle.HIGHEST_PROTOCOL)
        loaded = pickle.loads(blob)
        self.assertIs(type(loaded), dict)
        self.assertIn("prev", loaded)
        self.assertIn("prev_pair", loaded["prev"])
        self.assertIn("cmap", loaded)
        self.assertIn("i_cmap", loaded)
        self.assertEqual(loaded["prev"]["prev_pair"].shape, (1, 10, 10, 128))
        self.assertNotEqual(float(loaded["prev"]["prev_pair"][0, 0, 0, 0]), 7.5)

    def test_multi_model_run_preserves_exact_stack_and_average_without_unread_d2h(self):
        m = _MiniDesignModel(track_transfers=True)
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m.run(num_recycles=0, num_models=2, models=[0, 1], backprop=False)
            self.assertIsInstance(m.aux, dict)
            self.assertEqual(m.transfer_log, [])
            self.assertEqual(m.aux["all"]["atom_positions"].shape[0], 2)
            np.testing.assert_array_equal(m.aux["atom_positions"], m.aux["all"]["atom_positions"][0])
            self.assertFalse(np.shares_memory(m.aux["atom_positions"], m.aux["all"]["atom_positions"]))
            self.assertEqual(m.transfer_log, [])
            self.assertEqual(m.aux["all"]["prev"]["prev_pair"].shape, (2, 10, 10, 128))
            self.assertIn("prev_pair", m.transfer_log)

    def test_design_3stage_multimodel_stage3_save_best_and_save_pdb_no_keyerror(self):
        # P0-1: design_3stage() Stage 3 runs design_hard(..., num_models=2, save_best=True)
        # where fused_step replaces self.aux["grad"] on a multi-model _LazyHostAuxDict.
        # Losses strictly drop through Stage 3 so save_best triggers on multi-model steps.
        m = _MiniDesignModel(
            L_target=6,
            L_binder=4,
            loss_sequence=[0.95, 0.85, 0.75, 0.65, 0.45, 0.43, 0.30, 0.28],
            seed=23,
        )
        m._fbc_skip_traj_capture = True
        with patch.dict(
            os.environ,
            {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"},
        ):
            m.design_3stage(
                soft_iters=2,
                temp_iters=2,
                hard_iters=2,
                ramp_recycles=False,
                num_recycles=0,
                models=[0, 1],
                num_models=1,
                sample_models=False,
                save_best=True,
                verbose=False,
            )

        # Must not raise KeyError: 0 on m.aux["grad"], best["aux"]["grad"], best["aux"]["all"], or save_pdb()!
        self.assertIsInstance(m.aux, dict)
        self.assertIsInstance(m._tmp["best"]["aux"], dict)
        self.assertEqual(m.aux["grad"]["seq"].shape, (1, 4, 20))
        self.assertTrue(m.aux["grad"]["seq"].flags.writeable)
        self.assertEqual(m._tmp["best"]["aux"]["grad"]["seq"].shape, (1, 4, 20))
        self.assertEqual(m._tmp["best"]["aux"]["all"]["grad"]["seq"].shape, (2, 1, 4, 20))
        self.assertEqual(m._tmp["best"]["aux"]["all"]["atom_positions"].shape, (2, 10, 37, 3))

        pdb_str = m.save_pdb()
        self.assertIn("MODEL       1", pdb_str)
        self.assertIn("MODEL       2", pdb_str)

        # Non-aliasing between m.aux, best["aux"], and best["aux"]["all"]
        orig_best_plddt = m._tmp["best"]["aux"]["plddt"].copy()
        orig_best_all_plddt = m._tmp["best"]["aux"]["all"]["plddt"].copy()
        m.aux["plddt"][0] = -77.0
        np.testing.assert_array_equal(m._tmp["best"]["aux"]["plddt"], orig_best_plddt)
        m._tmp["best"]["aux"]["plddt"][0] = -88.0
        np.testing.assert_array_equal(m._tmp["best"]["aux"]["all"]["plddt"], orig_best_all_plddt)

    def test_single_model_best_aux_all_preserves_callback_edits_and_raw_vs_updated_grad(self):
        # P1-2: Callback edits to aux["all"]["plddt"] and distinct raw per-model grad (2.0)
        # vs optimizer-updated aggregate grad (1.0) must both survive into best["aux"]["all"].
        for use_cb in (True, False):
            with self.subTest(use_cb=use_cb):
                def _edit_all_cb(model):
                    model.aux["all"]["plddt"][0, 0] = 0.7
                    model.aux["all"]["all"] = {"nested": np.array([42.0], dtype=np.float32)}

                m = _MiniDesignModel(
                    loss_sequence=[0.5],
                    post_callbacks=[_edit_all_cb] if use_cb else None,
                    seed=31,
                )
                # Inject exact raw grad = 2.0 from _grad_fn and updated grad = 1.0 from fused_step
                orig_grad_fn = m._model["grad_fn"]

                def _const_raw_grad(params, model_params, inputs, key):
                    (loss_v, aux), _ = orig_grad_fn(params, model_params, inputs, key)
                    raw_grad = {"seq": jnp.full_like(params["seq"], 2.0)}
                    return (loss_v, aux), raw_grad

                m._model["grad_fn"] = _const_raw_grad

                def _fake_fused(state, grad, params, lr):
                    upd_grad = {"seq": jnp.full_like(params["seq"], 1.0)}
                    return state, upd_grad, params

                with (
                    patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}),
                    patch.object(design_loop, "get_jitted_opt_step", return_value=_fake_fused),
                ):
                    m.step(num_recycles=0, models=[0], save_best=True, verbose=False)

                best_aux = m._tmp["best"]["aux"]
                np.testing.assert_allclose(best_aux["grad"]["seq"], 1.0, atol=1e-6)
                np.testing.assert_allclose(best_aux["all"]["grad"]["seq"], 2.0, atol=1e-6)
                self.assertEqual(best_aux["all"]["grad"]["seq"].shape, (1, 1, 4, 20))
                self.assertEqual(best_aux["bool_mask"].dtype, np.float64)
                self.assertEqual(best_aux["all"]["bool_mask"].dtype, np.bool_)
                if use_cb:
                    self.assertAlmostEqual(float(best_aux["all"]["plddt"][0, 0]), 0.7, places=6)
                    self.assertNotAlmostEqual(float(best_aux["plddt"][0]), 0.7, places=2)
                    # Callback-added aux["all"]["all"] must survive in best_aux["all"] without aliasing
                    self.assertIn("all", best_aux["all"])
                    np.testing.assert_allclose(best_aux["all"]["all"]["nested"], [42.0])
                    m.aux["all"]["all"]["nested"][0] = -1.0
                    np.testing.assert_allclose(best_aux["all"]["all"]["nested"], [42.0])
                    # Mutating m.aux["all"] afterward must not mutate best_aux["all"]
                    m.aux["all"]["plddt"][0, 0] = -123.0
                    self.assertAlmostEqual(float(best_aux["all"]["plddt"][0, 0]), 0.7, places=6)

        # P2-3b: With heavy retention enabled, each underlying unread heavy device leaf must
        # convert to host ONCE across top-level + nested `all` — whether `all` is untouched or
        # opened by a callback, and for both 1-model and 2-model saves!
        for n_models, touch_all_cb in ((1, False), (1, True), (2, False), (2, True)):
            with self.subTest(n_models=n_models, touch_all_cb=touch_all_cb):
                cbs = [lambda mod: mod.aux["all"].__setitem__("all", {"tag": np.array([7.0])})] if touch_all_cb else None
                m_heavy = _MiniDesignModel(
                    loss_sequence=[0.5] * n_models,
                    track_transfers=True,
                    post_callbacks=cbs,
                    seed=37,
                )
                m_heavy._fbc_keep_heavy_aux = True
                m_heavy._fbc_skip_traj_capture = True
                with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
                    m_heavy.step(
                        num_recycles=0,
                        models=list(range(n_models)),
                        num_models=n_models,
                        save_best=True,
                        verbose=False,
                    )
                for leaf_name in ("prev_pair", "prev_msa_first_row", "prev_pos", "cmap", "i_cmap"):
                    self.assertEqual(
                        m_heavy.transfer_log.count(leaf_name),
                        n_models,
                        f"{leaf_name} converted {m_heavy.transfer_log.count(leaf_name)}x != {n_models}x",
                    )
                best_h = m_heavy._tmp["best"]["aux"]
                self.assertEqual(best_h["cmap"].shape, (10, 10))
                self.assertEqual(best_h["all"]["cmap"].shape, (n_models, 10, 10))
                best_h["cmap"][0, 0] = -99.0
                self.assertNotEqual(float(best_h["all"]["cmap"][0, 0, 0]), -99.0)
                if touch_all_cb:
                    np.testing.assert_allclose(best_h["all"]["all"]["tag"], [7.0])

    def test_lazy_aux_clear_releases_device_refs_and_returned_aux_preserves_heavy_keys(self):
        # P2-6a: aux.clear() drops _deferred, _shared_raw, and _shared_multi_raw immediately.
        class _Token:
            pass

        tok = _Token()
        tok_ref = weakref.ref(tok)
        raw = {"x": tok, "prev": {"prev_pair": tok}}
        lazy = design_loop._LazyHostAuxDict.from_device_tree(raw, expand_dims=False, np_mod=np)
        del raw, tok
        self.assertIsNotNone(tok_ref())
        lazy.clear()
        self.assertEqual(len(lazy), 0)
        self.assertIsNone(lazy._shared_raw)
        self.assertIsNone(lazy._shared_multi_raw)
        self.assertIsNone(tok_ref())

        # P2-6b: Caller-retained aux returned via return_aux=True keeps heavy keys intact across later run() calls.
        m = _MiniDesignModel(loss_sequence=[0.8, 0.4], seed=41)
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            aux1 = m.run(num_recycles=0, models=[0], backprop=False, return_aux=True)
            aux2 = m.run(num_recycles=0, models=[0], backprop=False, return_aux=True)
        self.assertIn("cmap", aux1)
        self.assertIn("prev", aux1)
        self.assertIsInstance(aux1["cmap"], np.ndarray)
        self.assertTrue(aux1["cmap"].flags.writeable)
        self.assertIn("cmap", aux2)
        self.assertEqual(aux1["cmap"].shape, (10, 10))

        # P2-6c: Post-callback retaining model.aux (even with return_aux=False) preserves heavy keys across later run() calls.
        saved_cb_aux: list[dict] = []
        m_cb = _MiniDesignModel(
            loss_sequence=[0.8, 0.4],
            post_callbacks=[lambda mod: saved_cb_aux.append(mod.aux)],
            seed=43,
        )
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m_cb.run(num_recycles=0, models=[0], backprop=False, return_aux=False)
            m_cb.run(num_recycles=0, models=[0], backprop=False, return_aux=False)
        self.assertEqual(len(saved_cb_aux), 2)
        for heavy in ("prev", "cmap", "i_cmap"):
            self.assertIn(heavy, saved_cb_aux[0])
        self.assertEqual(saved_cb_aux[0]["cmap"].shape, (10, 10))
        self.assertEqual(saved_cb_aux[0]["prev"]["prev_pair"].shape, (10, 10, 128))


class TestCommit2GpuNormSeqGradAndOptaxStep(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        colabdesign_utils._install_colabdesign_runtime_optimizations()

    @staticmethod
    def _cpu_ref_norm_seq_grad(g_np: np.ndarray) -> np.ndarray:
        eff_l = (np.square(g_np).sum(-1, keepdims=True) > 0).sum(-2, keepdims=True)
        gn = np.linalg.norm(g_np, axis=(-1, -2), keepdims=True)
        return g_np * np.sqrt(eff_l) / (gn + 1e-7)

    def test_gpu_jit_norm_seq_grad_and_sgd_matches_cpu_numpy_reference(self):
        import optax

        rng = np.random.default_rng(2026)
        cases = [
            ("standard_65", rng.normal(scale=0.1, size=(1, 65, 20)).astype(np.float32), True, 0.1 * 0.73),
            ("long_150", rng.normal(scale=0.25, size=(1, 150, 20)).astype(np.float32), True, 0.05),
            ("multi_seq", rng.normal(scale=0.05, size=(4, 40, 20)).astype(np.float32), True, 0.2),
            ("zero_grad", np.zeros((1, 65, 20), dtype=np.float32), True, 0.1),
            (
                "partial_zero_rows",
                np.concatenate(
                    [
                        np.zeros((1, 25, 20), dtype=np.float32),
                        rng.normal(scale=0.3, size=(1, 40, 20)).astype(np.float32),
                    ],
                    axis=1,
                ),
                True,
                0.15,
            ),
            ("unnorm_sgd", rng.normal(scale=0.1, size=(1, 50, 20)).astype(np.float32), False, 0.12),
        ]

        norm_fn = design_loop.get_jitted_norm_seq_grad(colabdesign_utils)
        for label, g_np, do_norm, lr in cases:
            with self.subTest(case=label):
                p_np = rng.normal(scale=0.02, size=g_np.shape).astype(np.float32)
                g_ref = self._cpu_ref_norm_seq_grad(g_np) if do_norm else g_np.copy()
                if do_norm:
                    g_jax = np.asarray(norm_fn(jnp.asarray(g_np)))
                    self.assertTrue(np.all(np.isfinite(g_jax)))
                    self.assertLess(float(np.max(np.abs(g_jax - g_ref))), 1e-6)

                tx_ref = optax.sgd(1.0)
                st_ref = tx_ref.init({"seq": jnp.asarray(p_np)})
                upd_ref, st_ref = tx_ref.update({"seq": jnp.asarray(g_ref)}, st_ref, {"seq": jnp.asarray(p_np)})
                grad_out_ref = jax.tree_util.tree_map(lambda x: -x, upd_ref)
                params_ref = jax.tree_util.tree_map(lambda x, g: x - lr * g, {"seq": jnp.asarray(p_np)}, grad_out_ref)

                fused = design_loop.get_jitted_opt_step("sgd", norm_seq_grad=do_norm, cdu_mod=colabdesign_utils)
                st_opt = tx_ref.init({"seq": jnp.asarray(p_np)})
                _, grad_out_opt, params_opt = fused(
                    st_opt,
                    {"seq": jnp.asarray(g_np)},
                    {"seq": jnp.asarray(p_np)},
                    jnp.asarray(lr, dtype=jnp.float32),
                )

                self.assertTrue(np.all(np.isfinite(np.asarray(grad_out_opt["seq"]))))
                self.assertTrue(np.all(np.isfinite(np.asarray(params_opt["seq"]))))
                self.assertLess(float(np.max(np.abs(np.asarray(grad_out_opt["seq"]) - np.asarray(grad_out_ref["seq"])))), 1e-6)
                self.assertLess(float(np.max(np.abs(np.asarray(params_opt["seq"]) - np.asarray(params_ref["seq"])))), 1e-6)

    def test_step_keeps_grad_and_params_on_device_preserves_cache_identity_and_callback_mutations(self):
        cache_before = colabdesign_utils._SHARED_OPT_CACHE
        m = _MiniDesignModel(L_target=6, L_binder=5)
        self.assertIs(colabdesign_utils._SHARED_OPT_CACHE, cache_before)
        self.assertIn(("sgd", jax.default_backend()), colabdesign_utils._SHARED_OPT_CACHE)

        grad_transfers = []
        orig_asarray = colabdesign_utils.np.asarray

        def _spy(a, *args, **kwargs):
            if getattr(a, "shape", ()) == (1, 5, 20) and isinstance(a, jax.Array):
                grad_transfers.append(a)
            return orig_asarray(a, *args, **kwargs)

        m._fbc_skip_traj_capture = True
        with (
            patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}),
            patch.object(colabdesign_utils.np, "asarray", side_effect=_spy),
        ):
            m.step(lr_scale=0.5, num_recycles=0, models=[0], save_best=False, verbose=False)
            self.assertEqual(grad_transfers, [], "Fused GPU step must not round-trip grad/params to CPU")
            self.assertIsInstance(m._params["seq"], jax.Array)
            self.assertTrue(m.aux._has_deferred("grad"))

        g_post = m.aux["grad"]["seq"]
        g_raw = m.aux["all"]["grad"]["seq"][0]
        expected_post = self._cpu_ref_norm_seq_grad(g_raw)
        self.assertLess(float(np.max(np.abs(g_post - expected_post))), 1e-6)
        self.assertFalse(np.shares_memory(g_post, m.aux["all"]["grad"]["seq"]))
        self.assertIs(colabdesign_utils._SHARED_OPT_CACHE, cache_before)

        def _zero_grad_cb(model):
            model.aux["grad"]["seq"][:] = 0.0

        m_cb = _MiniDesignModel(L_target=6, L_binder=5, post_callbacks=[_zero_grad_cb])
        params_before = np.array(m_cb._params["seq"], copy=True)
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m_cb.step(lr_scale=1.0, num_recycles=0, models=[0], save_best=False, verbose=False)
        np.testing.assert_allclose(np.asarray(m_cb._params["seq"]), params_before, atol=0.0, rtol=0.0)

        m_mom = _MiniDesignModel(L_target=6, L_binder=5)
        m_mom.set_optimizer(optimizer="sgd", momentum=0.9)
        self.assertIsNone(m_mom._fbc_opt_name)
        with patch.dict(os.environ, {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0"}):
            m_mom.step(lr_scale=1.0, num_recycles=0, models=[0], save_best=False, verbose=False)
        self.assertTrue(np.all(np.isfinite(np.asarray(m_mom._params["seq"]))))


class TestIteration2AsyncPipelineAndStreamingSemigreedy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        colabdesign_utils._install_colabdesign_runtime_optimizations()

    def test_async_design_pipeline_overlaps_dispatch_and_matches_sync_bit_exact(self):
        # 1. Verify exact parity across linear e_soft + quadratic e_temp + hard schedules & s1_durs telemetry
        m_sync = _MiniDesignModel(L_target=6, L_binder=5, seed=99)
        m_pipe = _MiniDesignModel(L_target=6, L_binder=5, seed=99)
        m_sync._fbc_skip_traj_capture = True
        m_pipe._fbc_skip_traj_capture = True

        sync_durs: list[float] = []
        pipe_durs: list[float] = []
        with patch.dict(
            os.environ,
            {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0", "FREEBINDCRAFT_ASYNC_STEP_PIPELINE": "0"},
        ):
            with colabdesign_utils._observe_method_durations(m_sync, "step", sync_durs):
                m_sync.design_logits(iters=6, e_soft=0.9, models=[0, 1], num_models=1, sample_models=False, save_best=True, verbose=False)
                m_sync.design_soft(iters=5, e_temp=1e-2, models=[0, 1], num_models=1, sample_models=False, save_best=True, verbose=False)

        with patch.dict(
            os.environ,
            {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0", "FREEBINDCRAFT_ASYNC_STEP_PIPELINE": "1"},
        ):
            with colabdesign_utils._observe_method_durations(m_pipe, "step", pipe_durs):
                m_pipe.design_logits(iters=6, e_soft=0.9, models=[0, 1], num_models=1, sample_models=False, save_best=True, verbose=False)
                m_pipe.design_soft(iters=5, e_temp=1e-2, models=[0, 1], num_models=1, sample_models=False, save_best=True, verbose=False)

        self.assertEqual(len(pipe_durs), 11)
        self.assertEqual(len(sync_durs), 11)
        self.assertEqual(m_pipe._k, m_sync._k)
        self.assertEqual(len(m_pipe._tmp["log"]), len(m_sync._tmp["log"]))
        np.testing.assert_allclose(np.asarray(m_pipe._params["seq"]), np.asarray(m_sync._params["seq"]), atol=1e-6)
        np.testing.assert_allclose(m_pipe.aux["seq"]["logits"], m_sync.aux["seq"]["logits"], atol=1e-6)
        self.assertAlmostEqual(m_pipe._tmp["best"]["metric"], m_sync._tmp["best"]["metric"], places=6)
        for row_p, row_s in zip(m_pipe._tmp["log"], m_sync._tmp["log"]):
            for k in ("loss", "plddt", "ptm", "i_ptm", "hard", "soft", "temp"):
                self.assertAlmostEqual(row_p[k], row_s[k], places=6, msg=f"mismatch on {k}")

        # 2. Verify step i+1's `_recycle` is dispatched BEFORE step i's `device_get` drains!
        events: list[str] = []
        m_ord = _MiniDesignModel(L_target=6, L_binder=5, seed=7)
        m_ord._fbc_skip_traj_capture = True
        orig_recycle = m_ord._recycle
        orig_dget = colabdesign_utils.jax.device_get

        def _trace_recycle(*a, **kw):
            events.append("dispatch")
            return orig_recycle(*a, **kw)

        def _trace_dget(x):
            events.append("dget")
            return orig_dget(x)

        with (
            patch.dict(
                os.environ,
                {"FREEBINDCRAFT_LEAN_STOPPED_RECYCLE": "0", "FREEBINDCRAFT_VAL_FORILOOP": "0", "FREEBINDCRAFT_ASYNC_STEP_PIPELINE": "1"},
            ),
            patch.object(m_ord, "_recycle", side_effect=_trace_recycle),
            patch.object(colabdesign_utils.jax, "device_get", side_effect=_trace_dget),
        ):
            m_ord.design_logits(iters=4, e_soft=0.9, models=[0], num_models=1, save_best=True, verbose=False)

        # True 1-step async overlap: step 0 dispatch -> step 1 dispatch -> step 0 dget -> step 2 dispatch -> step 1 dget -> ...
        self.assertEqual(events, ["dispatch", "dispatch", "dget", "dispatch", "dget", "dispatch", "dget", "dget"])
        # Final step still has full lazy aux (including prev/all) for post-stage inspection / pickle
        self.assertIsInstance(m_ord.aux, dict)
        self.assertIn("prev", m_ord.aux)
        self.assertIn("all", m_ord.aux)
        self.assertIsNone(m_ord._fbc_pipeline)

    def test_streaming_semigreedy_matches_first_winner_ties_nan_safety_and_o1_retention(self):
        # 3 trials per iter, 2 iters:
        # Iter 0 trial losses: [0.6, 0.4, 0.4] -> trial 1 MUST win (first-winner tie-breaking!)
        # Iter 1 trial losses: [0.5, nan, 0.3] -> trial 2 MUST win (finite beats NaN!)
        m = _MiniDesignModel(L_target=6, L_binder=4, seed=11)
        m._fbc_skip_traj_capture = True
        trial_losses = iter([
            0.9,  # initial predict
            0.6, 0.4, 0.4,  # iter 0 (3 tries)
            0.5, float("nan"), 0.3,  # iter 1 (3 tries)
        ])
        mut_counter = {"n": 0}
        aux_refs: list[weakref.ref] = []

        def _det_mutate(seq, plddt=None, logits=None, mutation_rate=1):
            mut_counter["n"] += 1
            out = np.zeros_like(np.asarray(seq))
            out[0, 0] = mut_counter["n"] % 20
            return out

        def _det_predict(seq=None, return_aux=False, **kw):
            lv = next(trial_losses)
            aux = design_loop._LazyHostAuxDict(np_mod=np)
            aux["loss"] = np.array(lv, dtype=np.float32)
            aux["plddt"] = np.full((10,), 0.85, dtype=np.float32)
            aux["log"] = {"loss": lv, "plddt": 0.85, "ptm": 0.7, "i_ptm": 0.7}
            aux["tag"] = mut_counter["n"]
            m.aux = aux
            if mut_counter["n"] > 0:
                aux_refs.append(weakref.ref(aux))
            if return_aux:
                return aux

        s4_durs: list[float] = []
        with (
            patch.object(m, "_mutate", side_effect=_det_mutate),
            patch.object(m, "predict", side_effect=_det_predict),
            colabdesign_utils._observe_method_durations(m, "predict", s4_durs),
        ):
            m.design_semigreedy(iters=2, tries=3, models=[0], num_models=1, save_best=True, verbose=False)

        # 1 initial predict + 2 iters * 3 tries = 7 predict calls recorded by telemetry wrapper
        self.assertEqual(len(s4_durs), 7)
        # Exact np.argmin parity: iter 0 winner is tag=2 (0.4, beat tie tag=3);
        # iter 1 winner is tag=5 (first NaN, matching np.argmin([0.5, nan, 0.3]) == 1).
        self.assertEqual(m._tmp["log"][0]["loss"], 0.4)
        self.assertTrue(np.isnan(m._tmp["log"][1]["loss"]))
        self.assertEqual(m.aux["tag"], 5)
        self.assertAlmostEqual(m._tmp["best"]["metric"], 0.4, places=6)
        # Losing trials (tags 1, 3, 4, 6) were released immediately (O(1) retention, not kept in buff!)
        self.assertIsNone(aux_refs[0]())  # tag 1 (losing)
        self.assertIsNone(aux_refs[2]())  # tag 3 (tie loser)
        self.assertIsNone(aux_refs[3]())  # tag 4 (losing)
        self.assertIsNone(aux_refs[5]())  # tag 6 (post-NaN loser)

    def test_pipelined_semigreedy_overlaps_dispatch_skips_losing_logs_and_matches_sync(self):
        # 1 initial predict + 2 iters * 3 tries (with tie in iter 0 and NaN in iter 1)
        losses = [0.9, 0.6, 0.4, 0.4, 0.5, float("nan"), 0.3]

        def _run_mode(pipe_env: str):
            m = _MiniDesignModel(loss_sequence=list(losses), track_transfers=True, seed=19)
            m._fbc_skip_traj_capture = True
            events: list[tuple[str, int]] = []
            dispatch_idx = {"n": 0}
            orig_recycle = m._recycle
            orig_consume = design_loop._consume_sg_trial_token
            orig_batch_fetch = design_loop._batch_fetch_log_scalars
            batch_fetch_calls = {"n": 0}

            def _rec_recycle(*a, **kw):
                dispatch_idx["n"] += 1
                events.append(("dispatch", dispatch_idx["n"]))
                return orig_recycle(*a, **kw)

            def _rec_consume(sg_pipe, tok):
                events.append(("drain_loss", dispatch_idx["n"]))
                return orig_consume(sg_pipe, tok)

            def _rec_batch_fetch(*a, **kw):
                batch_fetch_calls["n"] += 1
                return orig_batch_fetch(*a, **kw)

            mut_idx = {"n": 0}

            def _det_mutate(seq, plddt=None, logits=None, mutation_rate=1):
                mut_idx["n"] += 1
                out = np.zeros_like(np.asarray(seq))
                out[0, 0] = mut_idx["n"] % 20
                return out

            s4_durs: list[float] = []
            with (
                patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_STEP_PIPELINE": pipe_env}),
                patch.object(m, "_recycle", side_effect=_rec_recycle),
                patch.object(m, "_mutate", side_effect=_det_mutate),
                patch.object(design_loop, "_consume_sg_trial_token", side_effect=_rec_consume),
                patch.object(design_loop, "_batch_fetch_log_scalars", side_effect=_rec_batch_fetch),
                colabdesign_utils._observe_method_durations(m, "predict", s4_durs),
            ):
                m.design_semigreedy(
                    iters=2,
                    tries=3,
                    models=[0],
                    num_models=1,
                    num_recycles=0,
                    save_best=True,
                    verbose=False,
                )
            return m, events, batch_fetch_calls["n"], s4_durs

        m_sync, _, sync_fetches, sync_durs = _run_mode("0")
        m_pipe, pipe_events, pipe_fetches, pipe_durs = _run_mode("1")

        # Telemetry records exact 1 initial + 2*3 = 7 predict calls in both modes
        self.assertEqual(len(sync_durs), 7)
        self.assertEqual(len(pipe_durs), 7)

        # Dispatch overlap inside each iter: trial 2 dispatches BEFORE trial 1 loss drains!
        # (dispatch #1 is initial predict; iter 0 trials are dispatches #2, #3, #4)
        self.assertEqual(
            pipe_events[:6],
            [
                ("dispatch", 1),
                ("dispatch", 2),
                ("dispatch", 3),
                ("drain_loss", 3),
                ("dispatch", 4),
                ("drain_loss", 4),
            ],
        )

        # Only 3 batched log fetches in pipelined mode (1 initial + 1 per iter winner)
        # vs 7 in sync mode (skips all losing trials' 13-scalar log fetches!).
        self.assertEqual(sync_fetches, 7)
        self.assertEqual(pipe_fetches, 3)

        # Zero heavy unread transfers in BOTH pipelined AND synchronous Stage 4 modes!
        for heavy in ("prev_pair", "prev_msa_first_row", "prev_pos", "cmap", "i_cmap"):
            self.assertNotIn(heavy, m_pipe.transfer_log)
            self.assertNotIn(heavy, m_sync.transfer_log)

        # Bit-exact np.argmin parity with synchronous mode (iter 0: 0.4 tie; iter 1: first NaN!)
        self.assertEqual(m_pipe._k, m_sync._k)
        self.assertAlmostEqual(m_pipe._tmp["log"][0]["loss"], 0.4, places=6)
        self.assertAlmostEqual(m_sync._tmp["log"][0]["loss"], 0.4, places=6)
        self.assertTrue(np.isnan(m_pipe._tmp["log"][1]["loss"]))
        self.assertTrue(np.isnan(m_sync._tmp["log"][1]["loss"]))
        self.assertAlmostEqual(m_pipe._tmp["best"]["metric"], 0.4, places=6)
        self.assertAlmostEqual(m_pipe._tmp["best"]["metric"], m_sync._tmp["best"]["metric"], places=6)
        np.testing.assert_allclose(np.asarray(m_pipe._params["seq"]), np.asarray(m_sync._params["seq"]), atol=0.0)
        self.assertIsInstance(m_pipe.aux, dict)
        self.assertIn("log", m_pipe.aux)
        self.assertIn("all", m_pipe.aux)
        # Final iteration retains deferred heavy keys lazily for parity with _fast_design
        self.assertTrue(m_pipe.aux._has_deferred("prev"))
        self.assertTrue(m_pipe.aux._has_deferred("cmap"))
        self.assertEqual(m_pipe.aux["cmap"].shape, (10, 10))

        # P2-6d: Sync Stage 4 with [0.5, 0.3, 0.4] (trial 2 wins, trial 3 loses) must perform
        # ZERO unread heavy-leaf conversions AND keep prev/cmap/i_cmap deferred on final model.aux!
        m_sync_win = _MiniDesignModel(loss_sequence=[0.9, 0.5, 0.3, 0.4], track_transfers=True, seed=29)
        m_sync_win._fbc_skip_traj_capture = True
        with patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_STEP_PIPELINE": "0"}):
            m_sync_win.design_semigreedy(
                iters=1, tries=3, models=[0], num_models=1, num_recycles=0, save_best=True, verbose=False
            )
        self.assertEqual(m_sync_win.transfer_log, [])
        self.assertAlmostEqual(m_sync_win._tmp["log"][0]["loss"], 0.3, places=6)
        for heavy_key in ("prev", "cmap", "i_cmap"):
            self.assertIn(heavy_key, m_sync_win.aux)
            self.assertTrue(m_sync_win.aux._has_deferred(heavy_key))
        self.assertEqual(m_sync_win.aux["cmap"].shape, (10, 10))
        self.assertEqual(m_sync_win.aux["prev"]["prev_pair"].shape, (10, 10, 128))

    def test_semigreedy_rejects_zero_tries_and_handles_nan_inf_and_ties(self):
        # P1-4: tries == 0 must raise ValueError matching baseline np.argmin([])
        for pipe_env in ("0", "1"):
            with self.subTest(zero_tries_pipe=pipe_env):
                m0 = _MiniDesignModel(loss_sequence=[0.5], seed=12)
                with (
                    patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_STEP_PIPELINE": pipe_env}),
                    self.assertRaises(ValueError),
                ):
                    m0.design_semigreedy(
                        iters=1, tries=0, models=[0], num_models=1, num_recycles=0, save_best=True, verbose=False
                    )

        # Exact pinned np.argmin parity across finite ties, mixed/leading/all NaN, +inf, -inf
        cases = [
            ("finite_ties", [0.6, 0.4, 0.4], 0.4, 2),
            ("mixed_nan", [0.5, float("nan"), 0.3], float("nan"), 2),
            ("leading_nan", [float("nan"), 0.5, 0.3], float("nan"), 1),
            ("neg_inf_then_nan", [float("-inf"), float("nan"), 0.1], float("nan"), 2),
            ("all_nan", [float("nan"), float("nan"), float("nan")], float("nan"), 1),
            ("pos_inf_with_finite", [float("inf"), float("inf"), 0.5], 0.5, 3),
            ("all_pos_inf_tie", [float("inf"), float("inf"), float("inf")], float("inf"), 1),
            ("neg_inf_tie", [0.5, float("-inf"), float("-inf")], float("-inf"), 2),
        ]
        for label, trial_losses, exp_loss, exp_winner_mut in cases:
            self.assertEqual(int(np.argmin(trial_losses)) + 1, exp_winner_mut)
            for pipe_env in ("0", "1"):
                with self.subTest(case=label, pipe=pipe_env):
                    m = _MiniDesignModel(loss_sequence=[0.9, *trial_losses], seed=13)
                    m._fbc_skip_traj_capture = True
                    mut_idx = {"n": 0}

                    def _det_mut(seq, plddt=None, logits=None, mutation_rate=1):
                        mut_idx["n"] += 1
                        out = np.zeros_like(np.asarray(seq))
                        out[0, 0] = mut_idx["n"]
                        return out

                    with (
                        patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_STEP_PIPELINE": pipe_env}),
                        patch.object(m, "_mutate", side_effect=_det_mut),
                    ):
                        m.design_semigreedy(
                            iters=1, tries=3, models=[0], num_models=1, num_recycles=0, save_best=True, verbose=False
                        )
                    got_loss = m._tmp["log"][0]["loss"]
                    if np.isnan(exp_loss):
                        self.assertTrue(np.isnan(got_loss))
                    elif np.isinf(exp_loss):
                        self.assertEqual(got_loss, exp_loss)
                    else:
                        self.assertAlmostEqual(got_loss, exp_loss, places=6)
                    winning_aa = int(np.asarray(m._params["seq"])[0, 0].argmax(-1))
                    self.assertEqual(winning_aa, exp_winner_mut)

        # Randomized fuzz: _is_better_argmin_loss matches int(np.argmin(vals)) on 200 permutations
        pool = [float("-inf"), -1.0, 0.0, 0.3, 0.5, float("inf"), float("nan")]
        rng = np.random.default_rng(77)
        for _ in range(200):
            vals = [pool[int(i)] for i in rng.integers(0, len(pool), size=int(rng.integers(1, 8)))]
            best_l = None
            winner = -1
            for idx, v in enumerate(vals):
                if design_loop._is_better_argmin_loss(v, best_l):
                    best_l = v
                    winner = idx
            self.assertEqual(winner, int(np.argmin(vals)))

    def test_pipelined_design_exception_reconciles_pending_step_and_final_drain_in_step(self):
        # P2-7a: Final step's drain completes inside the final step() call (accurate s1_durs)
        m_ok = _MiniDesignModel(L_target=6, L_binder=4, seed=55)
        m_ok._fbc_skip_traj_capture = True
        k_after_each_step: list[int] = []
        orig_step = m_ok.step

        def _spy_step(*a, **kw):
            out = orig_step(*a, **kw)
            k_after_each_step.append(m_ok._k)
            return out

        with (
            patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_STEP_PIPELINE": "1"}),
            patch.object(m_ok, "step", side_effect=_spy_step),
        ):
            m_ok.design_logits(iters=4, e_soft=0.9, models=[0], num_models=1, num_recycles=0, save_best=True, verbose=False)
        # Step 0 dispatches (k=0), step 1 drains 0 (k=1), step 2 drains 1 (k=2), step 3 drains 2 & 3 (k=4)!
        self.assertEqual(k_after_each_step, [0, 1, 2, 4])

        # P2-7b: Mid-stage exception in step 2 reconciles already-applied step 1 (params & _k & log & best match!)
        m_err = _MiniDesignModel(L_target=6, L_binder=4, loss_sequence=[0.9, 0.4, 0.2], seed=55)
        m_err._fbc_skip_traj_capture = True
        orig_recycle = m_err._recycle
        calls = {"n": 0}

        def _boom_on_third(*a, **kw):
            calls["n"] += 1
            if calls["n"] == 3:
                raise RuntimeError("simulated device failure on step 2")
            return orig_recycle(*a, **kw)

        with (
            patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_STEP_PIPELINE": "1"}),
            patch.object(m_err, "_recycle", side_effect=_boom_on_third),
            self.assertRaisesRegex(RuntimeError, "simulated device failure on step 2"),
        ):
            m_err.design_logits(iters=4, e_soft=0.9, models=[0], num_models=1, num_recycles=0, save_best=True, verbose=False)

        # Steps 0 and 1 both applied optimizer updates before step 2 threw -> both are reconciled!
        self.assertEqual(m_err._k, 2)
        self.assertEqual(len(m_err._tmp["log"]), 2)
        self.assertAlmostEqual(m_err._tmp["best"]["metric"], 0.4, places=6)
        self.assertIsNone(m_err._fbc_pipeline)

        # P2-7c: One-shot BrokenPipeError during print inside drain must keep _k synchronized with _params & _tmp["log"]!
        m_pipe_err = _MiniDesignModel(L_target=6, L_binder=4, loss_sequence=[0.9, 0.4, 0.2], seed=55)
        m_pipe_err._fbc_skip_traj_capture = True
        print_calls: list[str] = []

        def _one_shot_broken_pipe(print_str=None, aux=None):
            print_calls.append(str(print_str))
            if len(print_calls) == 1:
                raise BrokenPipeError("simulated broken stdout pipe on step 1 print")

        with (
            patch.dict(os.environ, {"FREEBINDCRAFT_ASYNC_STEP_PIPELINE": "1"}),
            patch.object(m_pipe_err, "_print_log", side_effect=_one_shot_broken_pipe),
            self.assertRaises(BrokenPipeError),
        ):
            m_pipe_err.design_logits(iters=4, e_soft=0.9, models=[0], num_models=1, num_recycles=0, save_best=True, verbose=1)

        # Both step 0 (which raised during print) and step 1 (already dispatched) are accounted for:
        # _k == 2, len(_tmp["log"]) == 2, print labels ["1", "2"], best == 0.4, pipeline cleared!
        self.assertEqual(m_pipe_err._k, 2)
        self.assertEqual(len(m_pipe_err._tmp["log"]), 2)
        self.assertEqual(print_calls, ["1", "2"])
        self.assertAlmostEqual(m_pipe_err._tmp["best"]["metric"], 0.4, places=6)
        self.assertIsNone(m_pipe_err._fbc_pipeline)

    def test_fixed_seed_multistep_fused_optimizer_parity_sgd_and_adam(self):
        # P1-4: Multi-step fixed-seed parity between fused GPU step and CPU NumPy reference
        # (documents bounded <= 1e-6 FP32 1-ULP fusion tolerance across 10 steps).
        import optax

        rng = np.random.default_rng(2026)
        grads = [rng.standard_normal((1, 32, 20), dtype=np.float32) for _ in range(10)]
        init_seq = rng.standard_normal((1, 32, 20), dtype=np.float32) * 0.1
        lr = 0.08

        for opt_name in ("sgd", "adam"):
            with self.subTest(optimizer=opt_name):
                tx = getattr(optax, opt_name)(1.0)
                p_ref = {"seq": init_seq.copy()}
                s_ref = tx.init(p_ref)

                p_gpu = {"seq": jax.device_put(jnp.asarray(init_seq, dtype=jnp.float32))}
                s_gpu = tx.init(p_gpu)
                fused = design_loop.get_jitted_opt_step(opt_name, norm_seq_grad=True, cdu_mod=colabdesign_utils)

                for g_np in grads:
                    eff_l = (np.square(g_np).sum(-1, keepdims=True) > 0).sum(-2, keepdims=True)
                    gn = np.linalg.norm(g_np, axis=(-1, -2), keepdims=True)
                    g_norm_ref = (g_np * np.sqrt(eff_l) / (gn + 1e-7)).astype(np.float32)
                    updates, s_ref = tx.update({"seq": g_norm_ref}, s_ref, p_ref)
                    p_ref = {"seq": np.asarray(p_ref["seq"]) + lr * np.asarray(updates["seq"])}

                    s_gpu, _, p_gpu = fused(
                        s_gpu,
                        {"seq": jax.device_put(jnp.asarray(g_np, dtype=jnp.float32))},
                        p_gpu,
                        np.float32(lr),
                    )

                max_diff = float(np.max(np.abs(np.asarray(p_gpu["seq"]) - np.asarray(p_ref["seq"]))))
                self.assertLess(max_diff, 1e-6)


class TestVectorizedIpsaeAndDefaultOffMediaContracts(unittest.TestCase):
    @staticmethod
    def _reference_calculate_ipsae_raw(pae_matrix, target_len, binder_len, pae_cutoff=10.0):
        from functions.ipsae_utils import calc_d0, ptm_func

        interface_pae = pae_matrix[target_len:, :target_len]
        valid_mask = interface_pae < pae_cutoff
        n0dom = int(np.any(valid_mask, axis=1).sum() + np.any(valid_mask, axis=0).sum())

        ipsae_byres = []
        for i in range(binder_len):
            valid = valid_mask[i]
            if valid.any():
                d0res = calc_d0(valid.sum())
                ipsae_byres.append(ptm_func(interface_pae[i][valid], d0res).mean())
            else:
                ipsae_byres.append(0.0)
        b_max = float(np.array(ipsae_byres).max()) if len(ipsae_byres) > 0 else 0.0

        interface_pae_rev = pae_matrix[:target_len, target_len:]
        valid_mask_rev = interface_pae_rev < pae_cutoff
        ipsae_byres_rev = []
        for i in range(target_len):
            valid = valid_mask_rev[i]
            if valid.any():
                d0res = calc_d0(valid.sum())
                ipsae_byres_rev.append(ptm_func(interface_pae_rev[i][valid], d0res).mean())
            else:
                ipsae_byres_rev.append(0.0)
        t_max = float(np.array(ipsae_byres_rev).max()) if len(ipsae_byres_rev) > 0 else 0.0
        return b_max, t_max, max(b_max, t_max), n0dom

    def test_vectorized_calculate_ipsae_matches_reference_across_random_and_edge_cases(self):
        from functions import ipsae_utils

        rng = np.random.default_rng(1337)
        for dtype in (np.float32, np.float64):
            for tlen, blen, cutoff in (
                (100, 65, 10.0),
                (217, 73, 10.0),
                (300, 106, 12.0),
                (15, 12, 8.0),
                (1, 1, 10.0),
            ):
                pae = rng.uniform(0.0, 28.0, size=(tlen + blen, tlen + blen)).astype(dtype)
                pae[tlen:, :tlen] *= dtype(0.45)
                ref_b, ref_t, ref_max, ref_n0 = self._reference_calculate_ipsae_raw(pae, tlen, blen, cutoff)

                vec_b = ipsae_utils._max_directional_ipsae(pae[tlen:, :tlen], pae[tlen:, :tlen] < cutoff)
                vec_t = ipsae_utils._max_directional_ipsae(pae[:tlen, tlen:], pae[:tlen, tlen:] < cutoff)
                self.assertEqual(vec_b, ref_b)
                self.assertEqual(vec_t, ref_t)

                got = ipsae_utils.calculate_ipsae(pae, tlen, blen, pae_cutoff=cutoff)
                self.assertEqual(got["n0dom"], ref_n0)
                self.assertAlmostEqual(got["ipSAE"], round(ref_max, 4), places=7)
                self.assertAlmostEqual(got["ipSAE_binder"], round(ref_b, 4), places=7)
                self.assertAlmostEqual(got["ipSAE_target"], round(ref_t, 4), places=7)

        pae_asym = np.full((30, 30), 25.0, dtype=np.float64)
        pae_asym[:20, 20:] = 2.0
        _, _, ref_max, _ = self._reference_calculate_ipsae_raw(pae_asym, 20, 10, 10.0)
        got_asym = ipsae_utils.calculate_ipsae(pae_asym, 20, 10, pae_cutoff=10.0)
        self.assertEqual(got_asym["n0dom"], 0)
        self.assertEqual(got_asym["ipSAE_binder"], 0.0)
        self.assertGreater(got_asym["ipSAE_target"], 0.1)
        self.assertEqual(got_asym["ipSAE"], round(ref_max, 4))

        self.assertEqual(
            ipsae_utils.calculate_ipsae(np.full((25, 25), 15.0, dtype=np.float32), 15, 10),
            {"ipSAE": 0.0, "ipSAE_binder": 0.0, "ipSAE_target": 0.0, "n0dom": 0},
        )
        self.assertEqual(
            ipsae_utils.calculate_ipsae(np.zeros((10, 10), dtype=np.float32), 10, 0),
            {"ipSAE": 0.0, "ipSAE_binder": 0.0, "ipSAE_target": 0.0, "n0dom": 0},
        )
        self.assertEqual(
            ipsae_utils.calculate_ipsae(np.zeros((10, 10), dtype=np.float32), 0, 10),
            {"ipSAE": 0.0, "ipSAE_binder": 0.0, "ipSAE_target": 0.0, "n0dom": 0},
        )

        pae_nan = np.full((12, 12), np.nan, dtype=np.float64)
        pae_nan[7, 0:4] = 3.0
        pae_nan[0, 7:10] = np.inf
        got_nan = ipsae_utils.calculate_ipsae(pae_nan, 7, 5, pae_cutoff=10.0)
        self.assertTrue(np.isfinite(got_nan["ipSAE"]))
        self.assertGreater(got_nan["ipSAE_binder"], 0.0)
        self.assertEqual(got_nan["ipSAE_target"], 0.0)

        # P2-8: Exact float32 rounding-boundary & reduction-order parity with baseline ptm_func
        pae_f32_edge = np.array([[0.0, 12.0], [1.99844253, 0.0]], dtype=np.float32)
        got_edge = ipsae_utils.calculate_ipsae(pae_f32_edge, 1, 1)
        self.assertEqual(got_edge["ipSAE"], 0.2127)
        self.assertEqual(got_edge["ipSAE_binder"], 0.2127)

        pae_f32_9x9 = np.full((9, 9), 12.0, dtype=np.float32)
        pae_f32_9x9[8, :8] = np.array([1.8, 6.4, 12.0, 3.3, 3.9, 7.4, 0.9, 3.5], dtype=np.float32)
        got_9x9 = ipsae_utils.calculate_ipsae(pae_f32_9x9, 8, 1)
        self.assertEqual(got_9x9["ipSAE"], 0.1576)
        self.assertEqual(got_9x9["ipSAE_binder"], 0.1576)

        with self.assertRaises(ValueError):
            ipsae_utils.calculate_ipsae(np.zeros((10, 10)), 6, 5)

    def test_plots_and_animations_default_off_across_presets_utils_and_cli(self):
        # 1. All settings_advanced/*.json presets default plots & animations OFF
        adv_files = sorted((ROOT / "settings_advanced").glob("*.json"))
        self.assertGreater(len(adv_files), 0)
        for p in adv_files:
            data = json.loads(p.read_text(encoding="utf-8"))
            self.assertIs(data.get("save_design_animations"), False, f"{p.name} must default save_design_animations=false")
            self.assertIs(data.get("save_design_trajectory_plots"), False, f"{p.name} must default save_design_trajectory_plots=false")

        # 2. generic_utils.perform_advanced_settings_check defaults missing keys to False
        adv = {"af_params_dir": "/tmp", "dssp_path": "/tmp/dssp", "dalphaball_path": "/tmp/dab", "omit_AAs": None}
        checked = generic_utils.perform_advanced_settings_check(adv, str(ROOT))
        self.assertIs(checked["save_design_trajectory_plots"], False)
        self.assertIs(checked["save_design_animations"], False)

        # 3. bindcraft.py CLI parser supports --plots/--no-plots and --animations/--no-animations & rejects conflicts
        source = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
        start = next(
            i for i, node in enumerate(source.body)
            if isinstance(node, ast.Assign)
            and any(isinstance(t, ast.Name) and t.id == "parser" for t in node.targets)
        )
        end = next(
            i for i, node in enumerate(source.body[start:], start)
            if isinstance(node, ast.If)
            and isinstance(node.test, ast.Compare)
            and isinstance(node.test.left, ast.Attribute)
            and node.test.left.attr == "seed"
        )
        parser_code = compile(
            ast.fix_missing_locations(ast.Module(body=source.body[start:end], type_ignores=[])),
            str(ROOT / "bindcraft.py"),
            "exec",
        )

        def _parse(*cli_args):
            env = {"argparse": argparse, "DEFAULT_TRAJECTORY_REPEATS": 5, "DEFAULT_TRAJECTORY_ACCEPTED_DESIGNS": 1}
            with patch.object(sys, "argv", ["bindcraft.py", *cli_args]), contextlib.redirect_stderr(io.StringIO()):
                exec(parser_code, env)
            return env["args"]

        default_args = _parse()
        self.assertFalse(default_args.plots)
        self.assertFalse(default_args.no_plots)
        self.assertFalse(default_args.animations)
        self.assertFalse(default_args.no_animations)

        opt_in = _parse("--plots", "--animations")
        self.assertTrue(opt_in.plots)
        self.assertTrue(opt_in.animations)

        opt_out = _parse("--no-plots", "--no-animations")
        self.assertTrue(opt_out.no_plots)
        self.assertTrue(opt_out.no_animations)

        for conflict in (("--plots", "--no-plots"), ("--animations", "--no-animations")):
            with self.assertRaises(SystemExit) as ctx:
                _parse(*conflict)
            self.assertEqual(ctx.exception.code, 2)

        # 4. _build_worker_command forwards --plots/--animations and --no-plots/--no-animations cleanly
        bwc_node = next(
            n for n in source.body if isinstance(n, ast.FunctionDef) and n.name == "_build_worker_command"
        )
        bwc_env = {"sys": sys, "os": os, "__file__": str(ROOT / "bindcraft.py")}
        exec(compile(ast.fix_missing_locations(ast.Module(body=[bwc_node], type_ignores=[])), "bindcraft.py", "exec"), bwc_env)
        build_cmd = bwc_env["_build_worker_command"]

        cmd_on = build_cmd(opt_in, "s.json", "f.json", "a.json")
        self.assertIn("--plots", cmd_on)
        self.assertIn("--animations", cmd_on)
        self.assertNotIn("--no-plots", cmd_on)
        self.assertNotIn("--no-animations", cmd_on)

        cmd_off = build_cmd(opt_out, "s.json", "f.json", "a.json")
        self.assertIn("--no-plots", cmd_off)
        self.assertIn("--no-animations", cmd_off)
        self.assertNotIn("--plots", cmd_off)
        self.assertNotIn("--animations", cmd_off)

    def test_sync_oo_plot_trajectory_writes_png_without_pyplot(self):
        import matplotlib.pyplot as plt

        class _PlotModel:
            aux = {"log": {"loss": 0.25, "plddt": 0.90}}

            def get_loss(self, metric):
                return np.array([0.8, 0.5, 0.25]) if metric == "loss" else np.array([0.6, 0.8, 0.9])

        with tempfile.TemporaryDirectory() as tmp:
            paths = {"Trajectory/Plots": tmp}
            with (
                patch.object(plt, "figure", side_effect=AssertionError("OO plot_trajectory must not touch plt")),
                patch.object(plt, "savefig", side_effect=AssertionError("OO plot_trajectory must not touch plt")),
            ):
                colabdesign_utils.plot_trajectory(_PlotModel(), "D1_l65_s1", paths)
            for metric in ("loss", "plddt"):
                png = Path(tmp) / f"D1_l65_s1_{metric}.png"
                self.assertTrue(png.is_file())
                self.assertEqual(png.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

    def test_binder_hallucination_defaults_plots_animations_off_and_skips_traj_capture(self):
        class _StubModel:
            def __init__(self):
                self._target_len = 6
                self._binder_len = 4
                self.aux = {"log": {"loss": 0.2, "plddt": 0.9}, "all": {"loss": 0.2}}
                self._tmp = {
                    "best": {
                        "aux": {
                            "plddt": np.full((10,), 0.9, dtype=np.float32),
                            "pae": np.full((10, 10), 4.0, dtype=np.float32),
                            "log": {"loss": 0.2, "plddt": 0.9},
                        }
                    }
                }

            def design_semigreedy(self, *a, **kw):
                pass

            def save_pdb(self, path):
                Path(path).write_text("END\n", encoding="utf-8")

            def get_seqs(self):
                return ["AAAA"]

        class _StubRuntime:
            last_prepare_fresh = False

            def __init__(self, model):
                self._m = model

            def prepare(self, *a, **kw):
                return self._m

        with tempfile.TemporaryDirectory() as tmp:
            paths = {
                "Trajectory": tmp,
                "Trajectory/Plots": os.path.join(tmp, "Plots"),
                "Trajectory/Animation": os.path.join(tmp, "Animation"),
                "Trajectory/Pickle": os.path.join(tmp, "Pickle"),
                "Trajectory/LowConfidence": os.path.join(tmp, "LowConfidence"),
                "Trajectory/Clashing": os.path.join(tmp, "Clashing"),
            }
            for d in paths.values():
                os.makedirs(d, exist_ok=True)
            base_adv = {
                "design_algorithm": "greedy",
                "greedy_iterations": 0,
                "greedy_percentage": 5,
                "sample_models": False,
                "save_trajectory_pickle": False,
            }
            for opt_in in (False, True):
                adv = dict(base_adv)
                if opt_in:
                    adv["save_design_trajectory_plots"] = True
                    adv["save_design_animations"] = True
                stub = _StubModel()
                with (
                    patch.object(colabdesign_utils, "calculate_clash_score", return_value=0),
                    patch.object(colabdesign_utils, "hotspot_residues", return_value={1: "A", 2: "A", 3: "A"}),
                    patch.object(colabdesign_utils, "plot_trajectory") as mock_plot,
                    patch.object(colabdesign_utils, "save_design_animation") as mock_anim,
                ):
                    colabdesign_utils.binder_hallucination(
                        f"D_{int(opt_in)}",
                        "target.pdb",
                        "A",
                        None,
                        4,
                        1,
                        0.0,
                        [0],
                        adv,
                        paths,
                        os.path.join(tmp, "fail.csv"),
                        runtime=_StubRuntime(stub),
                    )
                self.assertEqual(stub._fbc_skip_traj_capture, not opt_in)
                self.assertEqual(mock_plot.call_count, 1 if opt_in else 0)
                self.assertEqual(mock_anim.call_count, 1 if opt_in else 0)


if __name__ == "__main__":
    unittest.main()
