# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Unit tests for Lane B1 (``functions/val_scan.py`` and ``functions/af2_kernels_pallas.py``).

Covers:
  - Single-trunk ``jax.lax.scan`` validation (``trunk_fn`` + ``heads_fn``):
    - Default-ON on CUDA when ``FREEBINDCRAFT_CUDA_FAST_KERNELS`` is not disabled;
      opt-out via ``BINDCRAFT_VAL_SINGLE_TRUNK_SCAN=0|false|off`` and
      ``FREEBINDCRAFT_CUDA_FAST_KERNELS=0``; always OFF on CPU/Metal.
    - Strict validation-only isolation: never modifies ``grad_fn``, design models
      (``fbc_val_only`` False/missing), Metal/CPU models, or ``num_recycles <= 0``
      / unsupported configs.
    - Safe idempotent patching via ``enable_val_single_trunk_scan()``, clean
      restore helper, and zero global state leak when disabled.
    - Multi-recycle (``0, 1, 3``) numerical & RNG parity against unpatched stock
      ``_recycle`` across ``use_multimer=True/False``, ``use_templates=True/False``,
      ``initial_guess=True/False``, ``use_initial_atom_pos=True/False``,
      ``use_remat=True/False``, ``use_dgram=True/False``, and mixed carry dtypes.
    - Lowered-HLO/StableHLO 1-trunk vs Phase 0 2-trunk structural assertions
      and device-side ``pLDDT``/``i_pTM``/``ipSAE`` scalar reductions.
  - Strictly opt-in ``val_cueq`` validation-only ``TriangleMultiplication``:
    - Default ``off``; valid values ``off``, ``val_cueq``; unknown values reject
      with ``ValueError`` under ``BINDCRAFT_STRICT_BACKEND=1`` and warn + fall
      back to ``off`` otherwise.
    - Fail-closed ``RuntimeError`` when ``triton``/cuEq unavailable under
      ``BINDCRAFT_STRICT_BACKEND=1``, graceful fallback otherwise, and
      ``RuntimeWarning`` on ``cc_major < 12`` (Hopper/Ampere).
    - Strict ``fbc_val_only`` + JAX AD gating proving zero ``grad_fn``/design
      dispatch and exact fused/unfused outgoing/incoming parity.
    - Clean ``cuda_utils.enable_cuda_fast_kernels()`` reporting and Epoch 0
      backward-compatible public symbols.
"""
from __future__ import annotations

import ast
import copy
import os
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch
import warnings

import haiku as hk
import jax
import jax.numpy as jnp
import numpy as np

from colabdesign import mk_afdesign_model
from colabdesign.af import design as af_design
from colabdesign.af import prep as af_prep
from colabdesign.af.alphafold.model import config as af_config
from colabdesign.af.alphafold.model import modules as af_modules
from colabdesign.shared.utils import Key
from functions import af2_kernels_pallas, colabdesign_utils, cuda_utils, ipsae_utils, runtime_lifecycle, val_scan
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


class TestSingleTrunkValScan(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        colabdesign_utils._install_colabdesign_runtime_optimizations()

    def setUp(self):
        self._val_snap = val_scan.snapshot_val_scan_state()

    def tearDown(self):
        val_scan.restore_val_scan_state(self._val_snap)

    def test_lazy_imports_zero_forbidden_top_level_in_val_scan(self):
        tree = ast.parse((ROOT / "functions" / "val_scan.py").read_text(encoding="utf-8"))
        top_roots = set()
        for node in tree.body:
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top_roots.add(alias.name.split(".", 1)[0])
            elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
                top_roots.add(node.module.split(".", 1)[0])
        forbidden = {
            "jax", "haiku", "colabdesign", "cuequivariance_jax", "cuequivariance_ops_jax",
            "torch", "tmol", "triton", "colabfold_kernels",
        }
        self.assertEqual(top_roots & forbidden, set())

    def test_default_on_cuda_opt_out_kill_switch_and_cpu_metal_isolation(self):
        # 1. Default ON on CUDA when FREEBINDCRAFT_CUDA_FAST_KERNELS is not disabled
        self.assertTrue(val_scan.val_single_trunk_scan_enabled(environ={}, is_cuda=True))
        self.assertTrue(
            val_scan.val_single_trunk_scan_enabled(
                environ={"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1"}, is_cuda=True
            )
        )

        # 2. Explicit opt-out via BINDCRAFT_VAL_SINGLE_TRUNK_SCAN=0|false|off
        for off_val in ("0", "false", "off", "no"):
            self.assertFalse(
                val_scan.val_single_trunk_scan_enabled(
                    environ={"BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": off_val}, is_cuda=True
                ),
                f"expected opt-out for {off_val!r}",
            )

        # 3. Master kill switch FREEBINDCRAFT_CUDA_FAST_KERNELS=0 disables val_scan unconditionally
        for off_fk in ("0", "false", "off"):
            self.assertFalse(
                val_scan.val_single_trunk_scan_enabled(
                    environ={"FREEBINDCRAFT_CUDA_FAST_KERNELS": off_fk}, is_cuda=True
                )
            )
            self.assertFalse(
                val_scan.val_single_trunk_scan_enabled(
                    environ={
                        "FREEBINDCRAFT_CUDA_FAST_KERNELS": off_fk,
                        "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1",
                    },
                    is_cuda=True,
                )
            )

        # 4. Always OFF on CPU / Metal (never modifies non-CUDA models!)
        self.assertFalse(val_scan.val_single_trunk_scan_enabled(environ={}, is_cuda=False))
        self.assertFalse(
            val_scan.val_single_trunk_scan_enabled(
                environ={"BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1"}, is_cuda=False
            )
        )

        # 5. advanced_settings precedence (env overrides advanced_settings)
        self.assertFalse(
            val_scan.val_single_trunk_scan_enabled(
                advanced_settings={"val_single_trunk_scan": False}, environ={}, is_cuda=True
            )
        )
        self.assertTrue(
            val_scan.val_single_trunk_scan_enabled(
                advanced_settings={"val_single_trunk_scan": False},
                environ={"BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1"},
                is_cuda=True,
            )
        )

        # 6. Strict type/value validation even on non-CUDA hosts
        with self.assertRaises(ValueError):
            val_scan.val_single_trunk_scan_enabled(
                environ={"BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "invalid_bool"}, is_cuda=False
            )
        with self.assertRaises(TypeError):
            val_scan.val_single_trunk_scan_enabled(
                advanced_settings={"val_single_trunk_scan": "yes"}, environ={}, is_cuda=False
            )

        self.assertFalse(val_scan.val_device_scalars_enabled(environ={}))
        self.assertTrue(val_scan.val_device_scalars_enabled(environ={"BINDCRAFT_VAL_DEVICE_SCALARS": "true"}))
        self.assertTrue(
            val_scan.val_device_scalars_enabled(advanced_settings={"val_device_scalars": True}, environ={})
        )

    def test_enable_idempotence_restore_and_zero_state_leak(self):
        # Non-CUDA must return False and clear active flag
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=False):
            self.assertFalse(val_scan.enable_val_single_trunk_scan(require_cuda=True))
            self.assertFalse(val_scan.is_val_single_trunk_scan_active())

        # Calling enable_val_single_trunk_scan() twice on CUDA is strictly idempotent (no double-wrap)
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.dict(os.environ, {}, clear=False):
            os.environ.pop("BINDCRAFT_VAL_SINGLE_TRUNK_SCAN", None)
            os.environ.pop("FREEBINDCRAFT_CUDA_FAST_KERNELS", None)
            self.assertTrue(val_scan.enable_val_single_trunk_scan(require_cuda=True))
            fn_after_first = af_design._af_design._recycle
            prev_after_first = af_design._af_design._single_prev
            self.assertTrue(val_scan.is_val_single_trunk_scan_active())

            self.assertTrue(val_scan.enable_val_single_trunk_scan(require_cuda=True))
            self.assertIs(af_design._af_design._recycle, fn_after_first)
            self.assertIs(af_design._af_design._single_prev, prev_after_first)

            # Disabling via env or kill switch clears active state cleanly (zero leak!)
            self.assertFalse(
                val_scan.enable_val_single_trunk_scan(
                    require_cuda=True, environ={"BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "0"}
                )
            )
            self.assertFalse(val_scan.is_val_single_trunk_scan_active())

            self.assertTrue(val_scan.enable_val_single_trunk_scan(require_cuda=True, environ={}))
            self.assertTrue(val_scan.is_val_single_trunk_scan_active())
            self.assertFalse(
                val_scan.enable_val_single_trunk_scan(
                    require_cuda=True, environ={"FREEBINDCRAFT_CUDA_FAST_KERNELS": "0"}
                )
            )
            self.assertFalse(val_scan.is_val_single_trunk_scan_active())

        # Clean restore puts original hooks and active flag back exactly
        snap = val_scan.snapshot_val_scan_state()
        val_scan.set_val_single_trunk_scan_active(True)
        val_scan.restore_val_scan_state(snap)
        self.assertEqual(val_scan.is_val_single_trunk_scan_active(), snap["active"])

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

    def test_toy_48_block_single_trunk_scan_numerical_identity_vs_unpatched_recycle(self):
        orig_recycle = getattr(af_design._af_design._recycle, "_fbc_orig_recycle", af_design._af_design._recycle)
        configs = (
            (False, False, False, 0),
            (False, False, False, 1),
            (False, False, False, 3),
            (True, False, False, 3),
            (False, True, False, 2),
            (False, True, True, 3),
        )
        for use_dgram, use_init_guess, use_init_pos, num_recycles in configs:
            with self.subTest(
                use_dgram=use_dgram,
                use_initial_guess=use_init_guess,
                use_initial_atom_pos=use_init_pos,
                num_recycles=num_recycles,
            ):
                m_ref = _Toy48BlockDesignModel(
                    use_dgram=use_dgram,
                    use_initial_guess=use_init_guess,
                    use_initial_atom_pos=use_init_pos,
                    validation_only=True,
                )
                m_ref.key = Key(seed=2026).get
                aux_ref = orig_recycle(m_ref, m_ref._model_params[0], num_recycles=num_recycles, backprop=False)
                key_ref = m_ref.key()

                m_scan = _Toy48BlockDesignModel(
                    use_dgram=use_dgram,
                    use_initial_guess=use_init_guess,
                    use_initial_atom_pos=use_init_pos,
                    validation_only=True,
                )
                m_scan.key = Key(seed=2026).get
                with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
                     patch.dict(
                         os.environ,
                         {
                             "BINDCRAFT_VAL_DEVICE_SCALARS": "0",
                             "FREEBINDCRAFT_VAL_FORILOOP": "0",
                         },
                         clear=False,
                     ):
                    os.environ.pop("BINDCRAFT_VAL_SINGLE_TRUNK_SCAN", None)
                    os.environ.pop("FREEBINDCRAFT_CUDA_FAST_KERNELS", None)
                    aux_scan = m_scan._recycle(m_scan._model_params[0], num_recycles=num_recycles, backprop=False)
                    key_scan = m_scan.key()

                # Exact per-pass key progression
                np.testing.assert_array_equal(np.asarray(key_scan), np.asarray(key_ref))
                # Strict numerical identity (< 1e-6) across all outputs and carries
                for field in ("loss", "atom_positions", "plddt", "pae", "ptm", "i_ptm"):
                    delta = float(np.max(np.abs(np.asarray(aux_scan[field]) - np.asarray(aux_ref[field]))))
                    self.assertLess(delta, 1e-6, f"field={field} delta={delta}")
                self.assertEqual(set(aux_scan["prev"].keys()), set(aux_ref["prev"].keys()))
                for pk in aux_ref["prev"]:
                    self.assertEqual(aux_scan["prev"][pk].dtype, aux_ref["prev"][pk].dtype)
                    delta_p = float(np.max(np.abs(np.asarray(aux_scan["prev"][pk]) - np.asarray(aux_ref["prev"][pk]))))
                    self.assertLess(delta_p, 1e-6, f"prev[{pk}] delta={delta_p}")
                if use_init_pos:
                    delta_ip = float(
                        np.max(
                            np.abs(
                                np.asarray(m_scan._inputs["initial_atom_pos"])
                                - np.asarray(m_ref._inputs["initial_atom_pos"])
                            )
                        )
                    )
                    self.assertLess(delta_ip, 1e-6)
                if num_recycles == 0:
                    # num_recycles=0 must fall back to single-pass without building scan cache!
                    self.assertNotIn("_fbc_single_trunk_scan_cache", m_scan._model)
                else:
                    # heads_step must be traced exactly ONCE (not per recycle!)
                    self.assertIn("_fbc_single_trunk_scan_cache", m_scan._model)
                    self.assertEqual(m_scan.heads_trace_count, 1)

    def test_single_trunk_scan_preserves_mixed_carry_dtypes(self):
        m = _Toy48BlockDesignModel(use_dgram=False, validation_only=True)
        dev = jax.devices()[0]
        m._inputs["opt"] = m.opt
        init_prev = {
            "prev_msa_first_row": jax.device_put(jnp.zeros((10, 256), dtype=jnp.bfloat16), dev),
            "prev_pair": jax.device_put(jnp.zeros((10, 10, 128), dtype=jnp.bfloat16), dev),
            "prev_pos": jax.device_put(jnp.zeros((10, 37, 3), dtype=jnp.float32), dev),
        }
        shared_inputs = {k: v for k, v in m._inputs.items() if k != "prev"}
        keys_arr = jnp.stack([Key(seed=55).get() for _ in range(4)], axis=0)
        bundle = val_scan.build_single_trunk_validation_fns(m, include_device_scalars=True)
        trunk_res = jax.jit(bundle["trunk_fn"])(m._params, m._model_params[0], shared_inputs, init_prev, keys_arr)
        self.assertEqual(trunk_res["final_prev"]["prev_msa_first_row"].dtype, jnp.bfloat16)
        self.assertEqual(trunk_res["final_prev"]["prev_pair"].dtype, jnp.bfloat16)
        self.assertEqual(trunk_res["final_prev"]["prev_pos"].dtype, jnp.float32)

        loss, aux = bundle["predict_fn"](m._params, m._model_params[0], shared_inputs, init_prev, keys_arr)
        self.assertTrue(bool(jnp.isfinite(loss)))
        self.assertIn("val_scalars", aux)
        for key_name in ("pLDDT", "pTM", "i_pTM", "ipSAE", "ipSAE_binder", "ipSAE_target", "n0dom"):
            self.assertIn(key_name, aux["val_scalars"])

    def test_lowered_hlo_single_trunk_body_assertion_toy_and_real_af2_48_blocks(self):
        # 1. Toy 48-block model: Phase 0 fori_loop has 2 trunk bodies; Lane B1 scan has exactly 1!
        m_toy = _Toy48BlockDesignModel(num_blocks=48, validation_only=True)
        dev = jax.devices()[0]
        prev, _ = colabdesign_utils._build_initial_recycle_state(m_toy, dev)
        m_toy._inputs["opt"] = m_toy.opt
        shared = {k: v for k, v in m_toy._inputs.items() if k != "prev"}
        keys_arr = jnp.stack([Key(seed=7).get() for _ in range(4)], axis=0)

        bundle_toy = val_scan.build_single_trunk_validation_fns(m_toy, include_device_scalars=True)
        low_single = bundle_toy["predict_fn"].lower(m_toy._params, m_toy._model_params[0], shared, prev, keys_arr)
        self.assertEqual(val_scan.count_lowered_trunk_bodies(low_single.as_text("hlo", debug_info=True), num_blocks=48), 1)
        self.assertEqual(val_scan.count_lowered_trunk_bodies(low_single.as_text(debug_info=True), num_blocks=48), 1)
        self.assertEqual(val_scan.assert_single_lowered_trunk(low_single, num_blocks=48), 1)

        fori_toy = colabdesign_utils.build_validation_fori_fn(m_toy, use_lean_prev=True)
        low_fori = fori_toy.lower(m_toy._params, m_toy._model_params[0], shared, prev, keys_arr)
        self.assertEqual(val_scan.count_lowered_trunk_bodies(low_fori.as_text("hlo", debug_info=True), num_blocks=48), 2)
        self.assertEqual(val_scan.count_lowered_trunk_bodies(low_fori.as_text(debug_info=True), num_blocks=48), 2)
        with self.assertRaises(AssertionError):
            val_scan.assert_single_lowered_trunk(low_fori.as_text("hlo", debug_info=True), num_blocks=48)

        # 2. Real 48-block AlphaFold2-Multimer lowered with eval_shape params (no weights needed!)
        pdb = str(ROOT / "example" / "ubiquitin_1ubq.pdb")
        m_af2 = mk_afdesign_model(
            protocol="binder",
            use_multimer=True,
            num_recycles=3,
            model_names=[],
            use_bfloat16=True,
        )
        m_af2.prep_inputs(pdb_filename=pdb, chain="A", binder_len=4, seed=1)
        m_af2._inputs["opt"] = m_af2.opt
        prev_af2, _ = colabdesign_utils._build_initial_recycle_state(m_af2, dev)
        m_af2._inputs["prev"] = prev_af2
        colabdesign_utils._normalize_device_inputs(m_af2, dev)
        inp_j = jax.tree_util.tree_map(
            lambda x: jnp.asarray(x) if isinstance(x, np.ndarray) else x,
            m_af2._inputs,
        )
        inp0, _, _, _, _, _ = val_scan._prepare_colabdesign_pass_inputs(
            m_af2, m_af2._params, inp_j, Key(seed=10).get()
        )
        params_sds = jax.eval_shape(m_af2._model["runner"].init, jax.random.PRNGKey(0), inp0)
        shared_af2 = {k: v for k, v in inp_j.items() if k != "prev"}
        keys_sds = jax.ShapeDtypeStruct((4, 2), jnp.uint32)

        bundle_af2 = val_scan.build_single_trunk_validation_fns(m_af2, include_device_scalars=True)
        self.assertEqual(bundle_af2["mode"], "af2_split")
        low_af2_single = bundle_af2["predict_fn"].lower(m_af2._params, params_sds, shared_af2, prev_af2, keys_sds)
        self.assertEqual(val_scan.assert_single_lowered_trunk(low_af2_single, num_blocks=48), 1)
        self.assertEqual(val_scan.assert_single_lowered_trunk(low_af2_single.as_text("hlo", debug_info=True), num_blocks=48), 1)
        self.assertEqual(val_scan.assert_single_lowered_trunk(low_af2_single.as_text(debug_info=True), num_blocks=48), 1)

        fori_af2 = colabdesign_utils.build_validation_fori_fn(m_af2, use_lean_prev=True)
        low_af2_fori = fori_af2.lower(m_af2._params, params_sds, shared_af2, prev_af2, keys_sds)
        self.assertEqual(val_scan.count_lowered_trunk_bodies(low_af2_fori, num_blocks=48), 2)
        self.assertEqual(val_scan.count_lowered_trunk_bodies(low_af2_fori.as_text("hlo", debug_info=True), num_blocks=48), 2)
        self.assertEqual(val_scan.count_lowered_trunk_bodies(low_af2_fori.as_text(debug_info=True), num_blocks=48), 2)

    def test_device_ipsae_matches_cpu_reference_across_regimes(self):
        rng = np.random.default_rng(42)
        cases = (
            ("good_interface", rng.uniform(0.5, 8.0, size=(30, 30)).astype(np.float32), 18, 12),
            ("mixed_interface", rng.uniform(2.0, 22.0, size=(25, 25)).astype(np.float32), 15, 10),
            ("unbound_zero", rng.uniform(15.0, 30.0, size=(20, 20)).astype(np.float32), 12, 8),
        )
        for label, pae_np, t_len, b_len in cases:
            with self.subTest(case=label):
                cpu_res = ipsae_utils.calculate_ipsae(pae_np, t_len, b_len)
                dev_res = jax.jit(
                    lambda p: val_scan.compute_device_ipsae(p, t_len, b_len)
                )(jnp.asarray(pae_np))
                self.assertEqual(int(dev_res["n0dom"]), cpu_res["n0dom"])
                for k in ("ipSAE", "ipSAE_binder", "ipSAE_target"):
                    self.assertAlmostEqual(round(float(dev_res[k]), 4), cpu_res[k], places=4)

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


def _cos_sim(a, b) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    return float(np.dot(af, bf) / (np.linalg.norm(af) * np.linalg.norm(bf) + 1e-12))


def _ref_cueq_tri_mul(
    x,
    *,
    direction,
    mask,
    norm_in_weight,
    norm_in_bias,
    p_in_weight,
    p_in_bias,
    g_in_weight,
    g_in_bias,
    norm_out_weight,
    norm_out_bias,
    p_out_weight,
    p_out_bias,
    g_out_weight,
    g_out_bias,
):
    """Reference cuEquivariance triangle_multiplicative_update math for CPU unit tests."""
    def _ln(a, w, b):
        af = a.astype(jnp.float32)
        mean = jnp.mean(af, axis=-1, keepdims=True)
        var = jnp.mean(jnp.square(af - mean), axis=-1, keepdims=True)
        return ((af - mean) * jax.lax.rsqrt(var + 1e-5) * w.astype(jnp.float32) + b.astype(jnp.float32)).astype(a.dtype)

    h = _ln(x, norm_in_weight, norm_in_bias)
    p = jnp.matmul(h, p_in_weight.T) + p_in_bias
    g = jax.nn.sigmoid(jnp.matmul(h, g_in_weight.T) + g_in_bias)
    ab = p * g * mask[..., None].astype(x.dtype)
    c_mid = ab.shape[-1] // 2
    a_t, b_t = ab[..., :c_mid], ab[..., c_mid:]
    if direction == "outgoing":
        out = jnp.einsum("ikc,jkc->ijc", a_t.astype(jnp.float32), b_t.astype(jnp.float32)).astype(x.dtype)
    elif direction == "incoming":
        out = jnp.einsum("kic,kjc->ijc", a_t.astype(jnp.float32), b_t.astype(jnp.float32)).astype(x.dtype)
    else:
        raise ValueError(direction)
    out = _ln(out, norm_out_weight, norm_out_bias)
    out = jnp.matmul(out, p_out_weight.T) + p_out_bias
    gate_out = jax.nn.sigmoid(jnp.matmul(h, g_out_weight.T) + g_out_bias)
    return (out * gate_out).astype(x.dtype)


class TestValCueqDispatch(unittest.TestCase):
    def setUp(self):
        self._cuda_snap = _snapshot_cuda_patch_state()
        self._pallas_snap = af2_kernels_pallas.snapshot_pallas_validation_state()
        self._val_snap = val_scan.snapshot_val_scan_state()

    def tearDown(self):
        af2_kernels_pallas.restore_pallas_validation_state(self._pallas_snap)
        _restore_cuda_patch_state(self._cuda_snap)
        val_scan.restore_val_scan_state(self._val_snap)

    def test_lazy_imports_and_no_dead_colabfold_kernels_references(self):
        src = (ROOT / "functions" / "af2_kernels_pallas.py").read_text(encoding="utf-8")
        tree = ast.parse(src)
        top_roots = set()
        for node in tree.body:
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top_roots.add(alias.name.split(".", 1)[0])
            elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
                top_roots.add(node.module.split(".", 1)[0])
        forbidden = {
            "jax", "haiku", "colabdesign", "cuequivariance_jax", "cuequivariance_ops_jax",
            "torch", "tmol", "triton", "colabfold_kernels",
        }
        self.assertEqual(top_roots & forbidden, set())
        # Dead/broken colabfold-kernels adapters must be fully stripped
        for dead_tok in ("colabfold_kernels", "packed_attn", "mgpu_attn", "pallas_tri_attn", "mosaic_sm120", "qk8"):
            self.assertNotIn(dead_tok, src, f"dead token {dead_tok!r} still present in af2_kernels_pallas.py")

    def test_epoch0_public_symbols_and_strictly_opt_in_val_cueq_policy(self):
        # 1. Epoch 0 compatibility: default off -> {} and None
        self.assertEqual(af2_kernels_pallas.VALID_VAL_KERNEL_MODES, ("off", "val_cueq"))
        self.assertIsNone(af2_kernels_pallas.parse_val_kernel_mode(environ={}))
        self.assertIsNone(af2_kernels_pallas.parse_val_kernel_mode("off"))
        self.assertEqual(af2_kernels_pallas.parse_val_kernel_mode("val_cueq"), "val_cueq")
        self.assertEqual(af2_kernels_pallas.enable_pallas_validation_kernels(require_cuda=False, environ={}), {})
        self.assertIsNone(
            af2_kernels_pallas.select_validation_attention_kernel(
                compute_capability=(12, 0), validation_only=True
            )
        )
        self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())

        # 2. validation_only=False ALWAYS returns None even when val_cueq requested
        self.assertIsNone(
            af2_kernels_pallas.select_validation_tri_mul_kernel(
                validation_only=False, requested="val_cueq", has_cueq_tri_mul=True
            )
        )

        # 3. Unknown values: reject clearly with ValueError under BINDCRAFT_STRICT_BACKEND=1,
        #    warn + fall back to off when non-strict!
        for bad_mode in ("pallas", "mosaic_sm120", "bogus"):
            with self.assertRaisesRegex(ValueError, "BINDCRAFT_STRICT_BACKEND=1"):
                af2_kernels_pallas.parse_val_kernel_mode(bad_mode, strict_backend=True)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                self.assertIsNone(af2_kernels_pallas.parse_val_kernel_mode(bad_mode, strict_backend=False))
            self.assertTrue(
                any(bad_mode in str(w.message) for w in caught),
                f"expected warning for unknown mode {bad_mode!r}",
            )

        # 4. Missing triton/cuEq: fail-closed RuntimeError under strict mode, graceful fallback otherwise!
        with patch.object(af2_kernels_pallas.importlib.util, "find_spec", return_value=None):
            ok_triton, reason_triton = af2_kernels_pallas.probe_cueq_tri_mul()
            self.assertFalse(ok_triton)
            self.assertIn("triton", reason_triton)

            with self.assertRaisesRegex(RuntimeError, "triton.*BINDCRAFT_STRICT_BACKEND=1"):
                af2_kernels_pallas.enable_pallas_validation_kernels(
                    require_cuda=False,
                    compute_capability=(12, 0),
                    requested="val_cueq",
                    strict_backend=True,
                )

            with warnings.catch_warnings(record=True) as caught_fb:
                warnings.simplefilter("always")
                res_fb = af2_kernels_pallas.enable_pallas_validation_kernels(
                    require_cuda=False,
                    compute_capability=(12, 0),
                    requested="val_cueq",
                    strict_backend=False,
                )
            self.assertEqual(res_fb, {})
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())
            self.assertTrue(any("PG4" in str(w.message) for w in caught_fb))

        # 5. Pre-Blackwell (cc_major < 12, e.g. Hopper sm_90 / Ampere sm_80) emits warning when explicitly enabled;
        #    Blackwell sm_120 emits NO architecture regression warning!
        for pre_cc, tag in (((9, 0), "sm_90"), ((8, 0), "sm_80")):
            with warnings.catch_warnings(record=True) as caught_cc:
                warnings.simplefilter("always")
                res_cc = af2_kernels_pallas.enable_pallas_validation_kernels(
                    require_cuda=False,
                    compute_capability=pre_cc,
                    requested="val_cueq",
                    has_cueq_tri_mul=True,
                )
            self.assertEqual(res_cc, {"val_tri_mul": "val_cueq"})
            self.assertTrue(
                any(tag in str(w.message) and "sm_12x" in str(w.message) for w in caught_cc),
                f"expected pre-sm12 warning on {tag}",
            )

        with warnings.catch_warnings(record=True) as caught_120:
            warnings.simplefilter("always")
            res_120 = af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False,
                compute_capability=(12, 0),
                requested="val_cueq",
                has_cueq_tri_mul=True,
            )
        self.assertEqual(res_120, {"val_tri_mul": "val_cueq"})
        self.assertEqual(caught_120, [])

    def test_val_cueq_tri_mul_dispatch_and_grad_fn_stays_pg4(self):
        cueq_tm_calls: list[str] = []

        def _counting_tri_mul(x, **kw):
            cueq_tm_calls.append(kw["direction"])
            return _ref_cueq_tri_mul(x, **kw)

        fake_cuex = types.SimpleNamespace(triangle_multiplicative_update=_counting_tri_mul)
        orig_tm_call = af_modules.TriangleMultiplication.__call__

        n, c_dim = 18, 32
        x = jax.random.normal(jax.random.PRNGKey(201), (n, n, c_dim), jnp.bfloat16) * 0.25
        mask = jnp.ones((n, n), jnp.float32).at[16:, :].set(0.0).at[:, 16:].set(0.0)

        for fuse_flag in (True, False):
            for eq_attr, expected_dir in (
                ("triangle_multiplication_outgoing", "outgoing"),
                ("triangle_multiplication_incoming", "incoming"),
            ):
                with self.subTest(fuse=fuse_flag, eq=eq_attr):
                    af2_kernels_pallas.restore_pallas_validation_state(self._pallas_snap)
                    _restore_cuda_patch_state(self._cuda_snap)
                    cueq_tm_calls.clear()

                    cfg = copy.deepcopy(af_config.model_config("model_1_multimer"))
                    tm_cfg = copy.deepcopy(getattr(cfg.model.embeddings_and_evoformer.evoformer, eq_attr))
                    tm_cfg.num_intermediate_channel = c_dim
                    tm_cfg.fuse_projection_weights = fuse_flag

                    gc_design = copy.deepcopy(cfg.model.global_config)
                    gc_design.bfloat16 = True
                    gc_design.subbatch_size = None
                    gc_design.use_remat = False
                    gc_design.zero_init = False
                    gc_design.fbc_val_only = False

                    gc_val = copy.deepcopy(gc_design)
                    gc_val.fbc_val_only = True

                    # Stock reference
                    af_modules.TriangleMultiplication.__call__ = orig_tm_call
                    ref_fn = hk.without_apply_rng(
                        hk.transform(lambda xx: af_modules.TriangleMultiplication(tm_cfg, gc_val, name="tm")(xx, mask))
                    )
                    params = ref_fn.init(jax.random.PRNGKey(202), x)
                    ref_out = ref_fn.apply(params, x)

                    with patch.dict(sys.modules, {"cuequivariance_jax": fake_cuex}), \
                         patch.dict(
                             os.environ,
                             {
                                 "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                                 "BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "16",
                             },
                             clear=False,
                         ):
                        self.assertTrue(cuda_utils.enable_cuda_tri_mul(require_cuda=False))
                        val_enabled = af2_kernels_pallas.enable_pallas_validation_kernels(
                            require_cuda=False,
                            compute_capability=(12, 0),
                            has_cueq_tri_mul=True,
                        )
                        self.assertEqual(val_enabled, {"val_tri_mul": "val_cueq"})
                        self.assertEqual(af2_kernels_pallas.active_validation_tri_mul_backend(), "val_cueq")

                        # 1. Design grad_fn AND design forward (fbc_val_only=False) stay on PG4 -> 0 val_cueq calls!
                        design_fn = hk.without_apply_rng(
                            hk.transform(
                                lambda xx: af_modules.TriangleMultiplication(tm_cfg, gc_design, name="tm")(xx, mask)
                            )
                        )
                        _vd, _gd = jax.value_and_grad(
                            lambda xx: jnp.sum(design_fn.apply(params, xx).astype(jnp.float32) ** 2)
                        )(x)
                        _ = design_fn.apply(params, x)
                        self.assertEqual(cueq_tm_calls, [])

                        # 2. Validation fn (fbc_val_only=True) dispatches val_cueq and matches stock!
                        val_fn = hk.without_apply_rng(
                            hk.transform(
                                lambda xx: af_modules.TriangleMultiplication(tm_cfg, gc_val, name="tm")(xx, mask)
                            )
                        )
                        params_val = val_fn.init(jax.random.PRNGKey(202), x)
                        self.assertEqual(
                            {k: sorted(v.keys()) for k, v in params.items()},
                            {k: sorted(v.keys()) for k, v in params_val.items()},
                        )
                        self.assertEqual(cueq_tm_calls, [expected_dir])
                        cueq_tm_calls.clear()

                        got_val = val_fn.apply(params, x)
                        self.assertEqual(cueq_tm_calls, [expected_dir])
                        self.assertGreater(_cos_sim(got_val, ref_out), 0.999)
                        max_diff = float(
                            np.max(np.abs(np.asarray(got_val, np.float32) - np.asarray(ref_out, np.float32)))
                        )
                        self.assertLess(max_diff, 3e-2, f"val_cueq fuse={fuse_flag} eq={eq_attr} max_diff={max_diff}")

                        # 2b. Checkpoint float32 params with bf16 activations also match cleanly!
                        cueq_tm_calls.clear()
                        params_f32 = jax.tree_util.tree_map(lambda a: a.astype(jnp.float32), params)
                        got_f32p = val_fn.apply(params_f32, x)
                        self.assertEqual(cueq_tm_calls, [expected_dir])
                        self.assertGreater(_cos_sim(got_f32p, ref_out), 0.999)

                        # 2c. Belt-and-suspenders AD guard: forged fbc_val_only=True under jax.value_and_grad
                        # MUST stay on PG4 (0 val_cueq TriMul calls)!
                        cueq_tm_calls.clear()
                        _vf, _gf = jax.value_and_grad(
                            lambda xx: jnp.sum(val_fn.apply(params, xx).astype(jnp.float32) ** 2)
                        )(x)
                        self.assertEqual(cueq_tm_calls, [])

                        # 3. Below min_n threshold falls back to PG4 cleanly!
                        cueq_tm_calls.clear()
                        with patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "128"}, clear=False):
                            got_pg4 = val_fn.apply(params, x)
                            self.assertEqual(cueq_tm_calls, [])
                            self.assertGreater(_cos_sim(got_pg4, ref_out), 0.999)

    def test_cuda_fast_kernels_reports_val_scan_default_and_val_cueq_opt_in(self):
        common_patches = (
            patch.object(cuda_utils, "_is_cuda_backend", return_value=True),
            patch.object(cuda_utils, "_cuda_compute_capability", return_value=(12, 0)),
            patch.object(cuda_utils, "enable_cuda_compilation_cache", return_value="/tmp/cache"),
            patch.object(cuda_utils, "enable_cuda_flash_attention", return_value="cueq_tri_attn"),
            patch.object(cuda_utils, "enable_cuda_tri_mul", return_value=True),
            patch.object(cuda_utils, "enable_cuda_fast_opm", return_value=True),
            patch.object(cuda_utils, "enable_cuda_unchunked_prep", return_value=1024),
        )
        # 1. Default CUDA run: val_scan ON, val_tri_mul OFF
        with common_patches[0], common_patches[1], common_patches[2], common_patches[3], \
             common_patches[4], common_patches[5], common_patches[6], \
             patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1"}, clear=False):
            os.environ.pop("BINDCRAFT_VAL_SINGLE_TRUNK_SCAN", None)
            os.environ.pop("BINDCRAFT_CUDA_VAL_KERNEL", None)
            enabled = cuda_utils.enable_cuda_fast_kernels()
            self.assertTrue(enabled.get("val_scan"))
            self.assertNotIn("val_tri_mul", enabled)
            self.assertTrue(val_scan.is_val_single_trunk_scan_active())
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())

        # 2. Opt-out val_scan + opt-in val_cueq
        with common_patches[0], common_patches[1], common_patches[2], common_patches[3], \
             common_patches[4], common_patches[5], common_patches[6], \
             patch.object(af2_kernels_pallas, "probe_cueq_tri_mul", return_value=(True, "ok")), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "0",
                     "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                 },
                 clear=False,
             ):
            enabled = cuda_utils.enable_cuda_fast_kernels()
            self.assertNotIn("val_scan", enabled)
            self.assertFalse(val_scan.is_val_single_trunk_scan_active())
            self.assertEqual(enabled.get("val_tri_mul"), "val_cueq")
            self.assertEqual(af2_kernels_pallas.active_validation_tri_mul_backend(), "val_cueq")

        # 3. Master kill switch FREEBINDCRAFT_CUDA_FAST_KERNELS=0 resets both cleanly (zero leak!)
        with common_patches[0], common_patches[2], \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "0",
                     "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                 },
                 clear=False,
             ):
            enabled = cuda_utils.enable_cuda_fast_kernels()
            self.assertEqual(enabled, {"xla_cache": True})
            self.assertFalse(val_scan.is_val_single_trunk_scan_active())
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())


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

    def test_p1_1_readonly_loss_callback_inputs_seq_pseudo_and_nan_safe_ipsae(self):
        """[P1-1] Loss callback sees final pass's input prev/target_feat + aux['seq_pseudo']; ipSAE masks NaNs."""
        def _readonly_cb(inputs, outputs, aux):
            prev_in_pair = inputs["prev"]["prev_pair"]
            prev_out_pair = outputs["prev"]["prev_pair"]
            target_feat = inputs["target_feat"]
            seq_pseudo = aux["seq_pseudo"]
            return {
                "cb_in_prev": jnp.mean(prev_in_pair.astype(jnp.float32)),
                "cb_delta_prev": jnp.mean(jnp.abs(prev_out_pair.astype(jnp.float32) - prev_in_pair.astype(jnp.float32))),
                "cb_target_feat": jnp.mean(target_feat.astype(jnp.float32)),
                "cb_seq_pseudo": jnp.mean(seq_pseudo.astype(jnp.float32)),
            }

        _readonly_cb._fbc_prev_readonly = True

        m_ref, params = _build_mini_real_af2_model(use_multimer=False, num_recycles=2, validation_only=True)
        m_scan, _ = _build_mini_real_af2_model(use_multimer=False, num_recycles=2, validation_only=True)
        m_ref._callbacks["model"]["loss"].append(_readonly_cb)
        m_scan._callbacks["model"]["loss"].append(_readonly_cb)
        # Rebuild model fns so stock _model closes over the newly registered callback
        m_ref._model = m_ref._get_model(m_ref._cfg)
        m_scan._model = m_scan._get_model(m_scan._cfg)

        orig_recycle = getattr(af_design._af_design._recycle, "_fbc_orig_recycle", af_design._af_design._recycle)
        m_ref.key = Key(seed=31415).get
        aux_ref = orig_recycle(m_ref, params, num_recycles=2, backprop=False)

        with patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1", "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1"}, clear=False):
            val_scan.install_validation_recycle_hooks()
            m_scan.key = Key(seed=31415).get
            aux_scan = m_scan._recycle(params, num_recycles=2, backprop=False)

        self.assertIn("_fbc_single_trunk_scan_cache", m_scan._model)
        self.assertIn("seq_pseudo", aux_scan)
        # Non-vacuous check: input prev_pair on final pass differs from post-step output prev_pair
        self.assertGreater(float(aux_ref["losses"]["cb_delta_prev"]), 1e-4)
        for k in ("cb_in_prev", "cb_delta_prev", "cb_target_feat", "cb_seq_pseudo"):
            self.assertAlmostEqual(
                float(aux_scan["losses"][k]),
                float(aux_ref["losses"][k]),
                places=4,
                msg=f"Mismatch on callback loss key {k}",
            )
        np.testing.assert_allclose(
            np.asarray(aux_scan["seq_pseudo"], dtype=np.float32),
            np.asarray(aux_ref["seq_pseudo"], dtype=np.float32),
            atol=1e-5,
            rtol=1e-5,
        )
        self.assertAlmostEqual(float(aux_scan["loss"]), float(aux_ref["loss"]), places=4)

        # NaN-safe ipSAE: NaN entries outside valid mask must NEVER poison denominator/score
        pae = np.full((10, 10), 4.0, dtype=np.float32)
        pae[0, 7] = np.nan
        pae[8, 2] = np.nan
        pae[1, 8] = 25.0
        dev_res = val_scan.compute_device_ipsae(jnp.asarray(pae), target_len=6, binder_len=4, pae_cutoff=10.0)
        ref_res = ipsae_utils.calculate_ipsae(pae, 6, 4, pae_cutoff=10.0)
        self.assertTrue(np.isfinite(float(dev_res["ipSAE"])))
        self.assertAlmostEqual(round(float(dev_res["ipSAE"]), 4), float(ref_res["ipSAE"]), places=4)
        self.assertAlmostEqual(round(float(dev_res["ipSAE_binder"]), 4), float(ref_res["ipSAE_binder"]), places=4)
        self.assertAlmostEqual(round(float(dev_res["ipSAE_target"]), 4), float(ref_res["ipSAE_target"]), places=4)

    def test_p1_2_multimer_use_dgram_rejected_cleanly_before_rng_draw(self):
        """[P1-2] use_multimer=True, use_dgram=True falls back cleanly without crashing or drifting RNG."""
        m_ref, params = _build_mini_real_af2_model(
            use_multimer=True, use_dgram=True, num_recycles=2, validation_only=True
        )
        m_scan, _ = _build_mini_real_af2_model(
            use_multimer=True, use_dgram=True, num_recycles=2, validation_only=True
        )
        self.assertFalse(
            val_scan.can_use_single_trunk_scan(m_scan, False, "last", 2, is_cuda=True)
        )
        orig_recycle = getattr(af_design._af_design._recycle, "_fbc_orig_recycle", af_design._af_design._recycle)
        m_ref.key = Key(seed=27182).get
        aux_ref = orig_recycle(m_ref, params, num_recycles=2, backprop=False)
        next_key_ref = np.asarray(m_ref.key())

        with patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1", "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1"}, clear=False):
            val_scan.install_validation_recycle_hooks()
            m_scan.key = Key(seed=27182).get
            aux_scan = m_scan._recycle(params, num_recycles=2, backprop=False)
            next_key_scan = np.asarray(m_scan.key())

        self.assertNotIn("_fbc_single_trunk_scan_cache", m_scan._model)
        np.testing.assert_array_equal(next_key_scan, next_key_ref)
        self.assertAlmostEqual(float(aux_scan["loss"]), float(aux_ref["loss"]), places=5)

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

    def test_p1_4_precompile_af_model_fn_wires_val_scan_bundle_promotion_and_zero_recompile(self):
        """[P1-4] precompile_af_model_fn warms bundle['predict_fn'], tracks promotion, and foreground hits 0 recompiles."""
        with tempfile.TemporaryDirectory(prefix="fbc_b1_p14_") as tmp_dir, \
             patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1",
                     "BINDCRAFT_FORCE_COMPILE_LOCK": "1",
                 },
                 clear=False,
             ):
            val_scan.install_validation_recycle_hooks()
            m, params = _build_mini_real_af2_model(
                use_multimer=False, num_recycles=2, use_bfloat16=False, validation_only=True, length=4
            )
            shape_key = ("val_binder", "gpu", 384, 4, False, 2, True, False, None, 64)
            runtime_lifecycle.wrap_model_first_compile_lock(
                m, role="fn", shape_key=shape_key, cache_dir=tmp_dir
            )

            ok = runtime_lifecycle.precompile_af_model_fn(
                m,
                role="fn",
                shape_key=shape_key,
                cache_dir=tmp_dir,
                blocking=True,
                record_marker=False,
            )
            self.assertTrue(ok)
            scan_cache = m._model.get("_fbc_single_trunk_scan_cache")
            self.assertIsInstance(scan_cache, dict)
            self.assertEqual(len(scan_cache), 1)
            bundle = next(iter(scan_cache.values()))
            raw_scan_fn = getattr(bundle["predict_fn"], "_fbc_compile_lock_orig", bundle["predict_fn"])
            self.assertTrue(getattr(bundle["predict_fn"], "_fbc_unpromoted_wrapper", False))
            self.assertTrue(runtime_lifecycle.has_unpromoted_precompiled_models(m))
            # Staging-cache pruning MUST be suppressed while unpromoted
            self.assertFalse(runtime_lifecycle.clear_jax_staging_caches(protected_runtimes=(m,)))
            # Dead model._model["fn"] was NOT compiled!
            raw_stock_fn = getattr(m._model["fn"], "_fbc_compile_lock_orig", m._model["fn"])
            self.assertEqual(raw_stock_fn._cache_size(), 0)

            # One foreground predict() call promotes bundle["predict_fn"] cleanly!
            m.predict(seq="AAAA", num_recycles=2, num_models=1, verbose=False, seed=11)
            self.assertFalse(
                runtime_lifecycle.has_unpromoted_precompiled_models(m),
                "Unpromoted flag MUST clear after one foreground predict()!",
            )
            self.assertEqual(raw_scan_fn._cache_size(), 1)
            self.assertEqual(raw_stock_fn._cache_size(), 0)

            # Second foreground predict() hits the exact same compiled executable (0 recompiles!)
            m.predict(seq="ACDE", num_recycles=2, num_models=1, verbose=False, seed=12)
            self.assertEqual(raw_scan_fn._cache_size(), 1)
            self.assertEqual(len(m._model["_fbc_single_trunk_scan_cache"]), 1)

    def test_p1_5_resident_model_and_disk_marker_invalidate_on_val_policy_change(self):
        """[P1-5] Toggling val_cueq / val_scan invalidates scan cache_sig, ValidationModelRuntime, and disk markers."""
        # Part A: Resident model scan cache invalidates immediately when val_cueq is turned off
        fake_cuex = types.ModuleType("cuequivariance_jax")
        cueq_calls: list[str] = []

        def _fake_tri_mul(x, *, direction="outgoing", **_kw):
            cueq_calls.append(str(direction))
            return jnp.zeros_like(x)

        fake_cuex.triangle_multiplicative_update = _fake_tri_mul

        with patch.dict(sys.modules, {"cuequivariance_jax": fake_cuex}), \
             patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1",
                     "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                     "BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "4",
                 },
                 clear=False,
             ):
            val_scan.install_validation_recycle_hooks()
            cuda_utils.enable_cuda_tri_mul(require_cuda=False)
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False, compute_capability=(12, 0), has_cueq_tri_mul=True, tri_mul_hook_active=True
            )
            m, params = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=1, use_bfloat16=True, validation_only=True, length=6
            )
            cueq_calls.clear()
            m._recycle(params, num_recycles=1, backprop=False)
            self.assertGreater(len(cueq_calls), 0)
            self.assertEqual(len(m._model["_fbc_single_trunk_scan_cache"]), 1)

            # Turn val_cueq OFF on the SAME resident model -> MUST re-key scan cache and emit 0 val_cueq calls!
            af2_kernels_pallas.reset_pallas_validation_state()
            cueq_calls.clear()
            m._recycle(params, num_recycles=1, backprop=False)
            self.assertEqual(cueq_calls, [])
            self.assertEqual(len(m._model["_fbc_single_trunk_scan_cache"]), 2)

        # Part B: ValidationModelRuntime invalidates on val_single_trunk_scan / val_cueq policy change
        created: list[object] = []

        class _FakeValModel:
            def __init__(self, **_kw):
                self._target_len = 10
                self._lengths = [10, 4]
                self._model = {"fn": lambda *a, **k: None}
                self._model_params = [{}]
                self._args = {"recycle_mode": "last"}
                self.opt = {"num_recycles": 3}
                created.append(self)

            def prep_inputs(self, **_kw):
                pass

        pdb = str(ROOT / "example" / "ubiquitin_1ubq.pdb")
        base_settings = {
            "af_params_dir": "/tmp/params",
            "num_recycles_validation": 3,
            "predict_initial_guess": False,
            "predict_bigbang": False,
            "rm_template_seq_predict": False,
            "rm_template_sc_predict": False,
            "val_single_trunk_scan": True,
        }
        rt = colabdesign_utils.ValidationModelRuntime(max_cached_lengths=2)
        with patch.object(colabdesign_utils, "mk_afdesign_model", side_effect=lambda **kw: _FakeValModel(**kw)), \
             patch.object(colabdesign_utils.jax, "default_backend", return_value="gpu"), \
             patch.object(colabdesign_utils, "_cuda_subbatch_threshold", return_value=1024), \
             patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1"}, clear=False):
            os.environ.pop("BINDCRAFT_VAL_SINGLE_TRUNK_SCAN", None)
            m1 = rt.get_complex_model(pdb, "A", pdb, 60, base_settings, True)
            self.assertTrue(rt.last_complex_fresh)
            m1_reuse = rt.get_complex_model(pdb, "A", pdb, 60, base_settings, True)
            self.assertFalse(rt.last_complex_fresh)
            self.assertIs(m1_reuse, m1)

            # Flip val_single_trunk_scan=False -> MUST rebuild resident model!
            off_settings = dict(base_settings, val_single_trunk_scan=False)
            m2 = rt.get_complex_model(pdb, "A", pdb, 60, off_settings, True)
            self.assertTrue(rt.last_complex_fresh)
            self.assertIsNot(m2, m1)

            # Binder model also invalidates when val_single_trunk_scan flips
            b1 = rt.get_binder_model(60, base_settings, True)
            self.assertTrue(rt.last_binder_fresh)
            b2 = rt.get_binder_model(60, off_settings, True)
            self.assertTrue(rt.last_binder_fresh)
            self.assertIsNot(b2, b1)

        # Part C: Disk marker invalidation via has_disk_cached_shape across B1 policy env vars
        with tempfile.TemporaryDirectory(prefix="fbc_b1_p15_") as tmp_dir:
            (Path(tmp_dir) / "art.xla").write_bytes(b"ok")
            base_env = {"BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1", "BINDCRAFT_CUDA_VAL_KERNEL": "off"}
            sk = runtime_lifecycle.build_val_complex_shape_key(pdb, "A", 60, base_settings, True, cuda_limit=1024)
            self.assertIsNotNone(
                runtime_lifecycle.record_disk_cached_shape(sk, cache_dir=tmp_dir, artifacts=["art.xla"], env=base_env)
            )
            self.assertTrue(runtime_lifecycle.has_disk_cached_shape(sk, cache_dir=tmp_dir, env=base_env))
            for k, v in (
                ("BINDCRAFT_VAL_SINGLE_TRUNK_SCAN", "0"),
                ("BINDCRAFT_VAL_DEVICE_SCALARS", "1"),
                ("BINDCRAFT_CUDA_VAL_KERNEL", "val_cueq"),
                ("BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N", "128"),
                ("FREEBINDCRAFT_CUDA_TRI_MUL_MIN_LEN", "256"),
            ):
                alt_env = dict(base_env)
                alt_env[k] = v
                self.assertFalse(
                    runtime_lifecycle.has_disk_cached_shape(sk, cache_dir=tmp_dir, env=alt_env),
                    f"has_disk_cached_shape must invalidate when {k}={v}",
                )

    def test_p2_6_fbc_val_only_decoupled_from_flash_attn_and_tri_mul_reconciled(self):
        """[P2-6] FLASH_ATTN=0 still installs fbc_val_only stamping; TRI_MUL=0 + val_cueq fails closed or warns."""
        # Part A: FREEBINDCRAFT_CUDA_FLASH_ATTN=0 still stamps fbc_val_only=True while keeping threshold=384
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "enable_cuda_compilation_cache", return_value=None), \
             patch.object(cuda_utils, "enable_cuda_tri_mul", return_value=True), \
             patch.object(cuda_utils, "enable_cuda_fast_opm", return_value=True), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "FREEBINDCRAFT_CUDA_FLASH_ATTN": "0",
                 },
                 clear=False,
             ):
            os.environ.pop("BINDCRAFT_CUDA_VAL_KERNEL", None)
            enabled = cuda_utils.enable_cuda_fast_kernels()
            self.assertNotIn("flash_attn", enabled)
            self.assertNotIn("unchunked_prep", enabled)
            self.assertNotIn("flash_chunks", enabled)
            self.assertTrue(enabled.get("val_scan"))
            self.assertTrue(getattr(af_prep._af_prep, "_fbc_cuda_unchunked_patched", False))
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=False), 384)
            self.assertEqual(cuda_utils.cuda_subbatch_threshold(validation_only=True), 384)

            class _StampDummy(af_prep._af_prep):
                def __init__(self):
                    self._lengths = [100, 50]
                    self._cfg = {"model": {"global_config": {"bfloat16": True, "subbatch_size": 4}}}
                    self.opt = {}

                def _get_model(self, cfg):
                    return {"runner": types.SimpleNamespace(config=cfg), "fn": "fn", "grad_fn": "grad"}

                def restart(self, **_kw):
                    pass

            dm = _StampDummy()
            dm._prep_model(validation_only=True)
            self.assertTrue(val_scan.is_validation_only_model(dm))
            self.assertTrue(dm._cfg["model"]["global_config"]["fbc_val_only"])

        # Part B: FREEBINDCRAFT_CUDA_TRI_MUL=0 + BINDCRAFT_CUDA_VAL_KERNEL=val_cueq
        _restore_cuda_patch_state(self._cuda_snap)
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_cuda_compute_capability", return_value=(12, 0)), \
             patch.object(cuda_utils, "enable_cuda_compilation_cache", return_value=None), \
             patch.object(cuda_utils, "enable_cuda_flash_attention", return_value="cueq_tri_attn"), \
             patch.object(cuda_utils, "enable_cuda_fast_opm", return_value=True), \
             patch.object(af2_kernels_pallas, "probe_cueq_tri_mul", return_value=(True, "ok")), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "FREEBINDCRAFT_CUDA_TRI_MUL": "0",
                     "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                     "BINDCRAFT_STRICT_BACKEND": "1",
                 },
                 clear=False,
             ):
            with self.assertRaises(RuntimeError):
                cuda_utils.enable_cuda_fast_kernels()
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())

        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_cuda_compute_capability", return_value=(12, 0)), \
             patch.object(cuda_utils, "enable_cuda_compilation_cache", return_value=None), \
             patch.object(cuda_utils, "enable_cuda_flash_attention", return_value="cueq_tri_attn"), \
             patch.object(cuda_utils, "enable_cuda_fast_opm", return_value=True), \
             patch.object(af2_kernels_pallas, "probe_cueq_tri_mul", return_value=(True, "ok")), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "FREEBINDCRAFT_CUDA_TRI_MUL": "0",
                     "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                     "BINDCRAFT_STRICT_BACKEND": "0",
                 },
                 clear=False,
             ):
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                enabled = cuda_utils.enable_cuda_fast_kernels()
            self.assertNotIn("val_tri_mul", enabled)
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())
            self.assertTrue(any("FREEBINDCRAFT_CUDA_TRI_MUL" in str(w.message) for w in caught))

    def test_p2_7_configure_validation_scan_wired_in_runtime_and_bindcraft_uncached(self):
        """[P2-7] advanced_settings['val_single_trunk_scan']=False propagates to complex/binder runtime & bindcraft.py."""
        class _FakeModel:
            def __init__(self, **_kw):
                self._target_len = 10
                self._lengths = [10, 4]
                self._fbc_cuda_validation_only = True
                self._cfg = {"model": {"global_config": {"fbc_val_only": True}}}
                self._model = {"fn": lambda *a, **k: None}
                self._model_params = [{}]
                self._args = {"recycle_mode": "last"}
                self.opt = {"num_recycles": 3}

            def prep_inputs(self, **_kw):
                pass

        pdb = str(ROOT / "example" / "ubiquitin_1ubq.pdb")
        settings_off = {
            "af_params_dir": "/tmp/params",
            "num_recycles_validation": 3,
            "predict_initial_guess": False,
            "predict_bigbang": False,
            "rm_template_seq_predict": False,
            "rm_template_sc_predict": False,
            "val_single_trunk_scan": False,
        }
        rt = colabdesign_utils.ValidationModelRuntime(max_cached_lengths=1)
        with patch.object(colabdesign_utils, "mk_afdesign_model", side_effect=lambda **kw: _FakeModel(**kw)), \
             patch.object(colabdesign_utils.jax, "default_backend", return_value="gpu"), \
             patch.object(colabdesign_utils, "_cuda_subbatch_threshold", return_value=1024), \
             patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1"}, clear=False):
            os.environ.pop("BINDCRAFT_VAL_SINGLE_TRUNK_SCAN", None)
            cm = rt.get_complex_model(pdb, "A", pdb, 40, settings_off, True)
            self.assertFalse(cm._fbc_advanced_settings["val_single_trunk_scan"])
            self.assertFalse(val_scan.can_use_single_trunk_scan(cm, False, "last", 3, is_cuda=True))
            # Reused complex model still has val_single_trunk_scan=False wired
            cm_reuse = rt.get_complex_model(pdb, "A", pdb, 40, settings_off, True)
            self.assertIs(cm_reuse, cm)
            self.assertFalse(val_scan.can_use_single_trunk_scan(cm_reuse, False, "last", 3, is_cuda=True))

            bm = rt.get_binder_model(40, settings_off, True)
            self.assertFalse(bm._fbc_advanced_settings["val_single_trunk_scan"])
            self.assertFalse(val_scan.can_use_single_trunk_scan(bm, False, "last", 3, is_cuda=True))

        # Uncached bindcraft.py validation blocks both wire configure_validation_scan
        bc_src = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
        self.assertIn("configure_validation_scan(complex_prediction_model, prediction_settings)", bc_src)
        self.assertIn("configure_validation_scan(binder_prediction_model, prediction_settings)", bc_src)

    def test_p2_8_strict_reconfig_resets_state_and_run_validation_tri_mul_error_handling(self):
        """[P2-8] Failed strict reconfig clears active state; run_validation_tri_mul handles missing/failing backend cleanly."""
        # 1. Activate val_cueq, then fail strict reconfig -> active backend MUST reset to None!
        with patch.dict(
            os.environ,
            {"BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq", "BINDCRAFT_STRICT_BACKEND": "1"},
            clear=False,
        ):
            enabled = af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False, compute_capability=(12, 0), has_cueq_tri_mul=True, tri_mul_hook_active=True
            )
            self.assertEqual(enabled, {"val_tri_mul": "val_cueq"})
            self.assertEqual(af2_kernels_pallas.active_validation_tri_mul_backend(), "val_cueq")

            with self.assertRaises(RuntimeError):
                af2_kernels_pallas.enable_pallas_validation_kernels(
                    require_cuda=False, compute_capability=(12, 0), has_cueq_tri_mul=False, tri_mul_hook_active=True
                )
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())

        # 2. Missing cuequivariance_jax at trace time: strict raises RuntimeError, permissive warns & returns None
        tm_cfg = copy.deepcopy(
            af_config.model_config("model_1_multimer_v3")
            .model.embeddings_and_evoformer.evoformer.triangle_multiplication_outgoing
        )
        tm_cfg.num_intermediate_channel = 16
        gc_val = copy.deepcopy(af_config.model_config("model_1_multimer_v3").model.global_config)
        gc_val.bfloat16 = True
        gc_val.zero_init = False
        gc_val.fbc_val_only = True
        rng = np.random.default_rng(7)
        x = jnp.asarray(rng.standard_normal((8, 8, 16)) * 0.5, dtype=jnp.bfloat16)
        mask = jnp.ones((8, 8), dtype=jnp.float32)

        orig_tm_call = af_modules.TriangleMultiplication.__call__
        ref_fn = hk.without_apply_rng(
            hk.transform(lambda xx: af_modules.TriangleMultiplication(tm_cfg, gc_val, name="tm")(xx, mask))
        )
        ref_params = ref_fn.init(jax.random.PRNGKey(7), x)
        ref_out = ref_fn.apply(ref_params, x)

        broken_mod = types.ModuleType("cuequivariance_jax")
        # Deliberately omit triangle_multiplicative_update to simulate import/symbol failure
        with patch.dict(sys.modules, {"cuequivariance_jax": broken_mod}), \
             patch.dict(
                 os.environ,
                 {
                     "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                     "BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "4",
                     "BINDCRAFT_STRICT_BACKEND": "1",
                 },
                 clear=False,
             ):
            cuda_utils.enable_cuda_tri_mul(require_cuda=False)
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False, compute_capability=(12, 0), has_cueq_tri_mul=True, tri_mul_hook_active=True
            )
            strict_fn = hk.without_apply_rng(
                hk.transform(lambda xx: af_modules.TriangleMultiplication(tm_cfg, gc_val, name="tm")(xx, mask))
            )
            with self.assertRaises(RuntimeError):
                strict_fn.apply(ref_params, x)

        # 3. Runtime exception inside cuex.triangle_multiplicative_update:
        #    permissive mode warns & executes exact PG4 fallback using the SAME Haiku scope (no duplicate params!)
        failing_mod = types.ModuleType("cuequivariance_jax")

        def _boom(*_a, **_kw):
            raise RuntimeError("simulated cuEq Triton launch failure")

        failing_mod.triangle_multiplicative_update = _boom
        with patch.dict(sys.modules, {"cuequivariance_jax": failing_mod}), \
             patch.dict(
                 os.environ,
                 {
                     "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                     "BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "4",
                     "BINDCRAFT_STRICT_BACKEND": "0",
                 },
                 clear=False,
             ):
            cuda_utils.enable_cuda_tri_mul(require_cuda=False)
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False, compute_capability=(12, 0), has_cueq_tri_mul=True, tri_mul_hook_active=True
            )
            perm_fn = hk.without_apply_rng(
                hk.transform(lambda xx: af_modules.TriangleMultiplication(tm_cfg, gc_val, name="tm")(xx, mask))
            )
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                got = perm_fn.apply(ref_params, x)
            self.assertTrue(any("falling back to PG4" in str(w.message) for w in caught))
            self.assertGreater(_cos_sim(got, ref_out), 0.999)

            # Strict mode propagates runtime failure
            with patch.dict(os.environ, {"BINDCRAFT_STRICT_BACKEND": "1"}, clear=False):
                with self.assertRaises(RuntimeError):
                    perm_fn.apply(ref_params, x)

    def test_p2_9_scalar_48_iter_scan_rejected_by_lowered_trunk_verifier(self):
        """[P2-9] An arbitrary 48-iteration scalar lax.scan without Evoformer markers MUST NOT pass assert_single_lowered_trunk."""
        @jax.jit
        def _scalar_48_scan(x, xs):
            def _step(carry, elem):
                return carry * 0.99 + elem * 0.01, None
            out, _ = jax.lax.scan(_step, x, xs)
            return out

        lowered = _scalar_48_scan.lower(jnp.float32(1.0), jnp.arange(48, dtype=jnp.float32))
        self.assertEqual(val_scan.count_lowered_trunk_bodies(lowered, num_blocks=48), 0)
        self.assertEqual(val_scan.count_lowered_trunk_bodies(lowered.as_text("hlo", debug_info=True), num_blocks=48), 0)
        self.assertEqual(val_scan.count_lowered_trunk_bodies(lowered.as_text(debug_info=True), num_blocks=48), 0)
        with self.assertRaises(AssertionError):
            val_scan.assert_single_lowered_trunk(lowered, num_blocks=48)

    def test_p2_10_cuda_test_snapshot_restore_cleans_b1_state(self):
        """[P2-10] _snapshot_cuda_patch_state / _restore_cuda_patch_state leaves zero leaked val_scan / pallas state."""
        val_scan.set_val_single_trunk_scan_active(False)
        af2_kernels_pallas.reset_pallas_validation_state()
        snap = _snapshot_cuda_patch_state()

        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_cuda_compute_capability", return_value=(12, 0)), \
             patch.object(cuda_utils, "enable_cuda_compilation_cache", return_value=None), \
             patch.object(cuda_utils, "enable_cuda_flash_attention", return_value="cueq_tri_attn"), \
             patch.object(cuda_utils, "enable_cuda_tri_mul", return_value=True), \
             patch.object(cuda_utils, "enable_cuda_fast_opm", return_value=True), \
             patch.object(af2_kernels_pallas, "probe_cueq_tri_mul", return_value=(True, "ok")), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1",
                     "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                 },
                 clear=False,
             ):
            enabled = cuda_utils.enable_cuda_fast_kernels()
            self.assertTrue(enabled.get("val_scan"))
            self.assertEqual(enabled.get("val_tri_mul"), "val_cueq")
            self.assertTrue(val_scan.is_val_single_trunk_scan_active())
            self.assertEqual(af2_kernels_pallas.active_validation_tri_mul_backend(), "val_cueq")

        _restore_cuda_patch_state(snap)
        self.assertFalse(val_scan.is_val_single_trunk_scan_active())
        self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())


class TestGate2Iter5Fixes(unittest.TestCase):
    """Targeted regression tests for ALL 8 Gate 2 Iter #5 findings."""

    def setUp(self):
        self._cuda_snap = _snapshot_cuda_patch_state()
        self._val_snap = val_scan.snapshot_val_scan_state()
        self._pallas_snap = af2_kernels_pallas.snapshot_pallas_validation_state()

    def tearDown(self):
        val_scan.restore_val_scan_state(self._val_snap)
        af2_kernels_pallas.restore_pallas_validation_state(self._pallas_snap)
        _restore_cuda_patch_state(self._cuda_snap)

    def test_iter5_1_shuffle_first_warmup_matches_cold_predict(self):
        """[Iter5 #1] precompile_af_model_fn traces shuffle_first=False, preserves caller args, and matches cold predict()."""
        m_cold, params = _build_mini_real_af2_model(
            use_multimer=False, num_recycles=1, use_bfloat16=False, validation_only=True, length=4, num_seq=2
        )
        m_warm, _ = _build_mini_real_af2_model(
            use_multimer=False, num_recycles=1, use_bfloat16=False, validation_only=True, length=4, num_seq=2
        )
        m_warm._model_params = [params]
        self.assertTrue(m_warm._args.get("shuffle_first"))

        # Cold stock predict() validates sequence 0 ("AAAA") with shuffle_first=False
        aux_cold = m_cold.predict(
            seq=["AAAA", "CCCC"], num_recycles=1, num_models=1, verbose=False, seed=1, return_aux=True
        )
        np.testing.assert_array_equal(np.asarray(aux_cold["aatype"]), np.zeros((4,), dtype=np.int32))

        with tempfile.TemporaryDirectory(prefix="fbc_b1_i5_1_") as tmp_dir, \
             patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.dict(
                 os.environ,
                 {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1", "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1"},
                 clear=False,
             ):
            val_scan.install_validation_recycle_hooks()
            sk = ("val_binder", "gpu", 384, 4, False, 1, True, False, None, 64, False)
            ok = runtime_lifecycle.precompile_af_model_fn(
                m_warm, role="fn", shape_key=sk, cache_dir=tmp_dir, blocking=True, record_marker=False
            )
            self.assertTrue(ok)
            # Caller state must be preserved intact after precompile!
            self.assertTrue(m_warm._args.get("shuffle_first"))

            bundle = next(iter(m_warm._model["_fbc_single_trunk_scan_cache"].values()))
            raw_scan_fn = getattr(bundle["predict_fn"], "_fbc_compile_lock_orig", bundle["predict_fn"])

            aux_warm = m_warm.predict(
                seq=["AAAA", "CCCC"], num_recycles=1, num_models=1, verbose=False, seed=1, return_aux=True
            )
            # Must hit the exact precompiled bundle (0 extra cache entries, 1 compile) and match "AAAA"!
            self.assertEqual(len(m_warm._model["_fbc_single_trunk_scan_cache"]), 1)
            self.assertEqual(raw_scan_fn._cache_size(), 1)
            np.testing.assert_array_equal(np.asarray(aux_warm["aatype"]), np.asarray(aux_cold["aatype"]))
            self.assertAlmostEqual(float(aux_warm["loss"]), float(aux_cold["loss"]), places=4)

            # Distinct shuffle_first values produce distinct cache_sig entries
            sig_true = val_scan.build_validation_scan_cache_sig(m_warm, is_static_empty=False)
            m_warm._args["shuffle_first"] = False
            sig_false = val_scan.build_validation_scan_cache_sig(m_warm, is_static_empty=False)
            self.assertNotEqual(sig_true, sig_false)

    def test_iter5_2_structure_module_traj_preserved_for_readonly_loss_callback(self):
        """[Iter5 #2] Read-only loss callback reading outputs['structure_module']['traj'] matches stock _recycle."""
        def _traj_cb(outputs):
            sm = outputs["structure_module"]
            return {
                "cb_traj": jnp.mean(sm["traj"].astype(jnp.float32)),
                "cb_atom14": jnp.mean(sm["final_atom14_positions"].astype(jnp.float32)),
                "cb_atom14_mask": jnp.mean(sm["final_atom14_mask"].astype(jnp.float32)),
            }

        _traj_cb._fbc_prev_readonly = True

        orig_recycle = getattr(af_design._af_design._recycle, "_fbc_orig_recycle", af_design._af_design._recycle)
        for use_multimer in (False, True):
            with self.subTest(use_multimer=use_multimer):
                m_ref, params = _build_mini_real_af2_model(
                    use_multimer=use_multimer, num_recycles=2, use_bfloat16=False, validation_only=True
                )
                m_scan, _ = _build_mini_real_af2_model(
                    use_multimer=use_multimer, num_recycles=2, use_bfloat16=False, validation_only=True
                )
                m_ref._callbacks["model"]["loss"].append(_traj_cb)
                m_scan._callbacks["model"]["loss"].append(_traj_cb)
                m_ref._model = m_ref._get_model(m_ref._cfg)
                m_scan._model = m_scan._get_model(m_scan._cfg)

                m_ref.key = Key(seed=555).get
                aux_ref = orig_recycle(m_ref, params, num_recycles=2, backprop=False)

                with patch.object(val_scan, "_is_cuda_backend", return_value=True), \
                     patch.dict(
                         os.environ,
                         {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1", "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1"},
                         clear=False,
                     ):
                    val_scan.install_validation_recycle_hooks()
                    m_scan.key = Key(seed=555).get
                    aux_scan = m_scan._recycle(params, num_recycles=2, backprop=False)

                self.assertIn("_fbc_single_trunk_scan_cache", m_scan._model)
                for k in ("cb_traj", "cb_atom14", "cb_atom14_mask"):
                    self.assertAlmostEqual(
                        float(aux_scan["losses"][k]),
                        float(aux_ref["losses"][k]),
                        places=4,
                        msg=f"Mismatch on {k} (use_multimer={use_multimer})",
                    )
                self.assertAlmostEqual(float(aux_scan["loss"]), float(aux_ref["loss"]), places=4)

    def test_iter5_3_explicit_strict_backend_and_cache_invalidation(self):
        """[Iter5 #3] Programmatic strict_backend=True overrides permissive env; switching to strict invalidates cached fallback."""
        # Part A: Programmatic strict_backend=True with BINDCRAFT_STRICT_BACKEND=0 raises on missing cuEq symbol!
        tm_cfg = copy.deepcopy(
            af_config.model_config("model_1_multimer_v3")
            .model.embeddings_and_evoformer.evoformer.triangle_multiplication_outgoing
        )
        tm_cfg.num_intermediate_channel = 16
        gc_val = copy.deepcopy(af_config.model_config("model_1_multimer_v3").model.global_config)
        gc_val.bfloat16 = True
        gc_val.zero_init = False
        gc_val.fbc_val_only = True
        rng = np.random.default_rng(19)
        x = jnp.asarray(rng.standard_normal((8, 8, 16)) * 0.4, dtype=jnp.bfloat16)
        mask = jnp.ones((8, 8), dtype=jnp.float32)

        ref_fn = hk.without_apply_rng(
            hk.transform(lambda xx: af_modules.TriangleMultiplication(tm_cfg, gc_val, name="tm")(xx, mask))
        )
        ref_params = ref_fn.init(jax.random.PRNGKey(9), x)

        broken_mod = types.ModuleType("cuequivariance_jax")
        with patch.dict(sys.modules, {"cuequivariance_jax": broken_mod}), \
             patch.dict(
                 os.environ,
                 {
                     "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                     "BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "4",
                     "BINDCRAFT_STRICT_BACKEND": "0",
                 },
                 clear=False,
             ):
            cuda_utils.enable_cuda_tri_mul(require_cuda=False)
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False,
                compute_capability=(12, 0),
                strict_backend=True,
                has_cueq_tri_mul=True,
                tri_mul_hook_active=True,
            )
            self.assertTrue(af2_kernels_pallas.active_validation_strict_backend())
            strict_fn = hk.without_apply_rng(
                hk.transform(lambda xx: af_modules.TriangleMultiplication(tm_cfg, gc_val, name="tm")(xx, mask))
            )
            with self.assertRaises(RuntimeError):
                strict_fn.apply(ref_params, x)

        # Part B: Switching BINDCRAFT_STRICT_BACKEND 0 -> 1 invalidates cached permissive-fallback scan bundle!
        _restore_cuda_patch_state(self._cuda_snap)
        failing_mod = types.ModuleType("cuequivariance_jax")

        def _boom(*_a, **_kw):
            raise RuntimeError("simulated cuEq trace error")

        failing_mod.triangle_multiplicative_update = _boom
        with patch.dict(sys.modules, {"cuequivariance_jax": failing_mod}), \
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
            self.assertEqual(len(m._model["_fbc_single_trunk_scan_cache"]), 1)
            sig_perm = val_scan.build_validation_scan_cache_sig(m, is_static_empty=False)

            with patch.dict(os.environ, {"BINDCRAFT_STRICT_BACKEND": "1"}, clear=False):
                sig_strict = val_scan.build_validation_scan_cache_sig(m, is_static_empty=False)
                self.assertNotEqual(sig_perm, sig_strict)
                with self.assertRaises(RuntimeError):
                    m._recycle(params, num_recycles=1, backprop=False)

        # Part C: Disk marker invalidates on BINDCRAFT_STRICT_BACKEND flip
        with tempfile.TemporaryDirectory(prefix="fbc_b1_i5_3_") as tmp_dir:
            (Path(tmp_dir) / "art.xla").write_bytes(b"ok")
            sk = ("val_binder", "gpu", 384, 4, False, 1)
            self.assertIsNotNone(
                runtime_lifecycle.record_disk_cached_shape(
                    sk, cache_dir=tmp_dir, artifacts=["art.xla"], env={"BINDCRAFT_STRICT_BACKEND": "0"}
                )
            )
            self.assertTrue(
                runtime_lifecycle.has_disk_cached_shape(sk, cache_dir=tmp_dir, env={"BINDCRAFT_STRICT_BACKEND": "0"})
            )
            self.assertFalse(
                runtime_lifecycle.has_disk_cached_shape(sk, cache_dir=tmp_dir, env={"BINDCRAFT_STRICT_BACKEND": "1"})
            )

    def test_iter5_4_foriloop_multimer_use_dgram_falls_back_cleanly(self):
        """[Iter5 #4] FREEBINDCRAFT_VAL_FORILOOP=1 + use_multimer=True, use_dgram=True falls back cleanly."""
        m_ref, params = _build_mini_real_af2_model(
            use_multimer=True, use_dgram=True, num_recycles=2, validation_only=True
        )
        m_fori, _ = _build_mini_real_af2_model(
            use_multimer=True, use_dgram=True, num_recycles=2, validation_only=True
        )
        orig_recycle = getattr(af_design._af_design._recycle, "_fbc_orig_recycle", af_design._af_design._recycle)
        m_ref.key = Key(seed=404).get
        aux_ref = orig_recycle(m_ref, params, num_recycles=2, backprop=False)
        k_ref = np.asarray(m_ref.key())

        with patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "0",
                     "FREEBINDCRAFT_VAL_FORILOOP": "1",
                 },
                 clear=False,
             ):
            val_scan.install_validation_recycle_hooks()
            self.assertFalse(colabdesign_utils._can_use_val_foriloop(m_fori, False, "last", 2))
            m_fori.key = Key(seed=404).get
            aux_fori = m_fori._recycle(params, num_recycles=2, backprop=False)
            k_fori = np.asarray(m_fori.key())

        self.assertNotIn("_fbc_fori_predict_cache", m_fori._model)
        np.testing.assert_array_equal(k_fori, k_ref)
        self.assertAlmostEqual(float(aux_fori["loss"]), float(aux_ref["loss"]), places=5)

    def test_iter5_5_warm_predictions_never_reacquire_compile_shape_lock(self):
        """[Iter5 #5] 4 same-shape predict() calls under BINDCRAFT_WORKER_COUNT=2 acquire compile_shape_lock ONCE."""
        lock_calls: list[object] = []
        orig_compile_shape_lock = runtime_lifecycle.compile_shape_lock

        def _spy_lock(shape_key, *args, **kwargs):
            lock_calls.append(shape_key)
            return orig_compile_shape_lock(shape_key, *args, **kwargs)

        with tempfile.TemporaryDirectory(prefix="fbc_b1_i5_5_") as tmp_dir, \
             patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.object(runtime_lifecycle, "compile_shape_lock", side_effect=_spy_lock), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1",
                     "BINDCRAFT_WORKER_COUNT": "2",
                 },
                 clear=False,
             ):
            val_scan.install_validation_recycle_hooks()
            m, _ = _build_mini_real_af2_model(
                use_multimer=False, num_recycles=2, use_bfloat16=False, validation_only=True, length=4
            )
            sk = ("val_binder", "gpu", 384, 4, False, 2, True, False, None, 64, False)
            runtime_lifecycle.wrap_model_first_compile_lock(m, role="fn", shape_key=sk, cache_dir=tmp_dir)

            for idx, seq in enumerate(("AAAA", "ACDE", "GGGG", "LLLL")):
                m.predict(seq=seq, num_recycles=2, num_models=1, verbose=False, seed=10 + idx)

            self.assertEqual(
                len(lock_calls),
                1,
                f"Warm same-shape predictions must NOT re-acquire compile_shape_lock (got {len(lock_calls)} calls)",
            )
            bundle = next(iter(m._model["_fbc_single_trunk_scan_cache"].values()))
            raw_scan_fn = getattr(bundle["predict_fn"], "_fbc_compile_lock_orig", bundle["predict_fn"])
            self.assertEqual(raw_scan_fn._cache_size(), 1)

    def test_iter5_6_per_bundle_unpromoted_tracking_two_distinct_bundles(self):
        """[Iter5 #6] Precompiling two bundles on one model keeps unpromoted=True until BOTH are promoted."""
        with tempfile.TemporaryDirectory(prefix="fbc_b1_i5_6_") as tmp_dir, \
             patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.dict(
                 os.environ,
                 {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1", "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1"},
                 clear=False,
             ):
            val_scan.install_validation_recycle_hooks()
            m, _ = _build_mini_real_af2_model(
                use_multimer=False, num_recycles=1, use_bfloat16=False, validation_only=True, length=4
            )
            with patch.dict(os.environ, {"BINDCRAFT_VAL_DEVICE_SCALARS": "0"}, clear=False):
                self.assertTrue(
                    runtime_lifecycle.precompile_af_model_fn(
                        m, role="fn", shape_key=("bA",), cache_dir=tmp_dir, blocking=True, record_marker=False
                    )
                )
            with patch.dict(os.environ, {"BINDCRAFT_VAL_DEVICE_SCALARS": "1"}, clear=False):
                self.assertTrue(
                    runtime_lifecycle.precompile_af_model_fn(
                        m, role="fn", shape_key=("bB",), cache_dir=tmp_dir, blocking=True, record_marker=False
                    )
                )
            self.assertEqual(len(m._model["_fbc_single_trunk_scan_cache"]), 2)
            self.assertTrue(runtime_lifecycle.has_unpromoted_precompiled_models(m))

            # Promote ONLY bundle A (val_device_scalars=0) -> bundle B must STILL keep unpromoted=True!
            with patch.dict(os.environ, {"BINDCRAFT_VAL_DEVICE_SCALARS": "0"}, clear=False):
                m.predict(seq="AAAA", num_recycles=1, num_models=1, verbose=False, seed=1)
            self.assertTrue(
                runtime_lifecycle.has_unpromoted_precompiled_models(m),
                "Second precompiled bundle must remain unpromoted until it is also dispatched!",
            )

            # Promote bundle B (val_device_scalars=1) -> NOW unpromoted clears to False!
            with patch.dict(os.environ, {"BINDCRAFT_VAL_DEVICE_SCALARS": "1"}, clear=False):
                m.predict(seq="AAAA", num_recycles=1, num_models=1, verbose=False, seed=2)
            self.assertFalse(runtime_lifecycle.has_unpromoted_precompiled_models(m))

    def test_iter5_7_permissive_xla_ffi_runtime_error_fallback_to_pg4(self):
        """[Iter5 #7] Post-tracing JaxRuntimeError (unavailable FFI) falls back to PG4 in permissive mode with exact RNG."""
        fake_cuex = types.ModuleType("cuequivariance_jax")

        def _ffi_failing_tri_mul(x, **_kw):
            return jax.ffi.ffi_call(
                "fbc_nonexistent_cueq_ffi_target",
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
            m_pg4, params = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=1, use_bfloat16=True, validation_only=True, length=6
            )
            m_fb, _ = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=1, use_bfloat16=True, validation_only=True, length=6
            )

            # Reference clean PG4 run (val_cueq OFF)
            af2_kernels_pallas.reset_pallas_validation_state()
            m_pg4.key = Key(seed=777).get
            aux_pg4 = m_pg4._recycle(params, num_recycles=1, backprop=False)
            k_pg4 = np.asarray(m_pg4.key())

            # Enable val_cueq permissively -> XLA fails on missing FFI -> falls back to PG4 cleanly!
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False,
                compute_capability=(12, 0),
                has_cueq_tri_mul=True,
                tri_mul_hook_active=True,
            )
            self.assertEqual(af2_kernels_pallas.active_validation_tri_mul_backend(), "val_cueq")
            m_fb.key = Key(seed=777).get
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                aux_fb = m_fb._recycle(params, num_recycles=1, backprop=False)
            k_fb = np.asarray(m_fb.key())

            self.assertTrue(any("disabling val_cueq" in str(w.message) for w in caught))
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())
            events = af2_kernels_pallas.validation_kernel_telemetry()["events"]
            self.assertTrue(any(e.get("kind") == "val_trimul_xla_runtime_fallback" for e in events))
            np.testing.assert_array_equal(k_fb, k_pg4)
            self.assertAlmostEqual(float(aux_fb["loss"]), float(aux_pg4["loss"]), places=5)
            np.testing.assert_allclose(
                np.asarray(aux_fb["atom_positions"], dtype=np.float32),
                np.asarray(aux_pg4["atom_positions"], dtype=np.float32),
                atol=1e-5,
                rtol=1e-5,
            )

            # Strict mode MUST NOT swallow JaxRuntimeError!
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False,
                compute_capability=(12, 0),
                strict_backend=True,
                has_cueq_tri_mul=True,
                tri_mul_hook_active=True,
            )
            with self.assertRaises((jax.errors.JaxRuntimeError, RuntimeError)):
                m_fb._recycle(params, num_recycles=1, backprop=False)

    def test_iter5_8_reprepped_model_geometry_and_dynamic_device_scalars(self):
        """[Iter5 #8] Re-prepping one validation model across binder_len=4 -> 6 re-keys cache_sig & updates ipSAE dims."""
        pdb = str(ROOT / "example" / "ubiquitin_1ubq.pdb")
        m = mk_afdesign_model(
            protocol="binder",
            use_multimer=True,
            use_templates=True,
            num_recycles=1,
            model_names=[],
            use_bfloat16=False,
        )
        m._cfg = copy.deepcopy(m._cfg)
        m._cfg.model.embeddings_and_evoformer.evoformer_num_block = 1
        m._cfg.model.embeddings_and_evoformer.extra_msa_stack_num_block = 1
        m._cfg.model.embeddings_and_evoformer.template.template_pair_stack.num_block = 1
        m._cfg.model.heads.structure_module.num_layer = 1
        m._cfg.model.global_config.fbc_val_only = True
        m._fbc_cuda_validation_only = True

        dev = jax.devices()[0]
        params = None
        seen_sigs = []

        with patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1",
                     "BINDCRAFT_VAL_DEVICE_SCALARS": "1",
                 },
                 clear=False,
             ):
            val_scan.install_validation_recycle_hooks()
            for b_len in (4, 6):
                m.prep_inputs(pdb_filename=pdb, chain="A", binder_len=b_len, seed=1)
                m._model["runner"].config = copy.deepcopy(m._model["runner"].config)
                m._model["runner"].config.model.global_config.fbc_val_only = True
                if params is None:
                    prev, _ = colabdesign_utils._build_initial_recycle_state(m, dev)
                    inp_init = dict(m._inputs)
                    inp_init["opt"] = dict(m.opt)
                    inp_init["prev"] = prev
                    inp_init = jax.tree_util.tree_map(
                        lambda x: jnp.asarray(x) if isinstance(x, np.ndarray) else x, inp_init
                    )
                    inp0, _, _, _, _, _ = val_scan._prepare_colabdesign_pass_inputs(
                        m, m._params, inp_init, Key(seed=9).get()
                    )
                    params = m._model["runner"].init(jax.random.PRNGKey(321), inp0)
                    m._model_params = [params]
                    m._model_names = ["model_1"]

                seen_sigs.append(val_scan.build_validation_scan_cache_sig(m, is_static_empty=False))
                aux = m._recycle(params, num_recycles=1, backprop=False)
                self.assertIn("val_scalars", aux)
                t_len = int(m._target_len)
                self.assertEqual(int(m._binder_len), b_len)
                self.assertEqual(tuple(aux["pae"].shape), (t_len + b_len, t_len + b_len))
                cpu_ref = ipsae_utils.calculate_ipsae(np.asarray(aux["pae"], dtype=np.float32), t_len, b_len)
                self.assertAlmostEqual(
                    round(float(aux["val_scalars"]["ipSAE"]), 4),
                    float(cpu_ref["ipSAE"]),
                    places=4,
                )

        # Geometry change + redesign/realign mode toggles MUST all change cache_sig!
        self.assertNotEqual(seen_sigs[0], seen_sigs[1])
        base_sig = val_scan.build_validation_scan_cache_sig(m, is_static_empty=False)
        for key_name in ("redesign", "realign"):
            old_val = m._args.get(key_name)
            m._args[key_name] = not bool(old_val)
            self.assertNotEqual(base_sig, val_scan.build_validation_scan_cache_sig(m, is_static_empty=False))
            m._args[key_name] = old_val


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

    def test_iter6_2_deferred_async_jax_runtime_error_triggers_permissive_retry(self):
        """[Iter6 P2-1] Deferred async JaxRuntimeError raised at block_until_ready triggers clean PG4 retry."""
        orig_block = jax.block_until_ready
        async_calls = {"count": 0}

        def _deferred_async_block(tree):
            async_calls["count"] += 1
            if async_calls["count"] == 1:
                raise jax.errors.JaxRuntimeError("simulated deferred async cuEq kernel fault")
            return orig_block(tree)

        fake_cuex = types.ModuleType("cuequivariance_jax")
        fake_cuex.triangle_multiplicative_update = lambda x, **_kw: jnp.zeros_like(x)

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
            m_ref, params = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=1, use_bfloat16=True, validation_only=True, length=6
            )
            m_async, _ = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=1, use_bfloat16=True, validation_only=True, length=6
            )

            af2_kernels_pallas.reset_pallas_validation_state()
            m_ref.key = Key(seed=620).get
            aux_ref = m_ref._recycle(params, num_recycles=1, backprop=False)
            k_ref = np.asarray(m_ref.key())

            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False,
                compute_capability=(12, 0),
                has_cueq_tri_mul=True,
                tri_mul_hook_active=True,
            )
            m_async.key = Key(seed=620).get
            with patch.object(colabdesign_utils.jax, "block_until_ready", side_effect=_deferred_async_block), \
                 warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                aux_async = m_async._recycle(params, num_recycles=1, backprop=False)
            k_async = np.asarray(m_async.key())

            self.assertEqual(async_calls["count"], 1)
            self.assertTrue(any("disabling val_cueq" in str(w.message) for w in caught))
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())
            np.testing.assert_array_equal(k_async, k_ref)
            self.assertAlmostEqual(float(aux_async["loss"]), float(aux_ref["loss"]), places=5)

    def test_iter6_3_bare_runtime_error_never_caught_and_recovery_covers_warmup_fori_single(self):
        """[Iter6 P2-2 & P2-3] Bare callback RuntimeError propagates; permissive recovery covers warmup, fori, 0-recycle."""
        # Part A: Plain RuntimeError from a read-only loss callback MUST propagate untouched (val_cueq stays active!)
        fake_ok_cuex = types.ModuleType("cuequivariance_jax")
        fake_ok_cuex.triangle_multiplicative_update = lambda x, **_kw: jnp.zeros_like(x)

        def _bad_callback(aux):
            raise RuntimeError("user loss callback bug")

        _bad_callback._fbc_prev_readonly = True

        with patch.dict(sys.modules, {"cuequivariance_jax": fake_ok_cuex}), \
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
            m_cb, params_cb = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=1, use_bfloat16=True, validation_only=True, length=6
            )
            m_cb._callbacks["model"]["loss"].append(_bad_callback)
            with self.assertRaisesRegex(RuntimeError, "user loss callback bug"):
                m_cb._recycle(params_cb, num_recycles=1, backprop=False)
            self.assertEqual(af2_kernels_pallas.active_validation_tri_mul_backend(), "val_cueq")

        # Part B: Permissive JaxRuntimeError recovery across warmup (precompile), fori_loop, and 0-recycle single-pass
        fake_ffi_cuex = types.ModuleType("cuequivariance_jax")

        def _ffi_fail(x, **_kw):
            return jax.ffi.ffi_call(
                "fbc_nonexistent_cueq_ffi_i6_p23",
                jax.ShapeDtypeStruct(x.shape, x.dtype),
            )(x)

        fake_ffi_cuex.triangle_multiplicative_update = _ffi_fail

        with tempfile.TemporaryDirectory(prefix="fbc_b1_i6_p23_") as tmp_dir, \
             patch.dict(sys.modules, {"cuequivariance_jax": fake_ffi_cuex}), \
             patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq",
                     "BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "4",
                     "BINDCRAFT_STRICT_BACKEND": "0",
                 },
                 clear=False,
             ):
            val_scan.install_validation_recycle_hooks()
            cuda_utils.enable_cuda_tri_mul(require_cuda=False)

            # B1: precompile_af_model_fn (val_scan warmup) recovers cleanly to PG4
            with patch.dict(os.environ, {"BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1"}, clear=False):
                af2_kernels_pallas.enable_pallas_validation_kernels(
                    require_cuda=False, compute_capability=(12, 0), has_cueq_tri_mul=True, tri_mul_hook_active=True
                )
                m_warm, _ = _build_mini_real_af2_model(
                    use_multimer=True, num_recycles=1, use_bfloat16=True, validation_only=True, length=6
                )
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    ok = runtime_lifecycle.precompile_af_model_fn(
                        m_warm, role="fn", shape_key=("warm_fb",), cache_dir=tmp_dir, blocking=True, record_marker=False
                    )
                self.assertTrue(ok)
                self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())
                self.assertTrue(any("disabling val_cueq" in str(w.message) for w in caught))

            # B2: fori_loop fallback (val_scan=0, foriloop=1) recovers cleanly to PG4 with exact RNG
            with patch.dict(
                os.environ,
                {"BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "0", "FREEBINDCRAFT_VAL_FORILOOP": "1"},
                clear=False,
            ):
                m_ref_f, params_f = _build_mini_real_af2_model(
                    use_multimer=True, num_recycles=1, use_bfloat16=True, validation_only=True, length=6
                )
                m_fori, _ = _build_mini_real_af2_model(
                    use_multimer=True, num_recycles=1, use_bfloat16=True, validation_only=True, length=6
                )
                af2_kernels_pallas.reset_pallas_validation_state()
                m_ref_f.key = Key(seed=631).get
                aux_ref_f = m_ref_f._recycle(params_f, num_recycles=1, backprop=False)
                k_ref_f = np.asarray(m_ref_f.key())

                af2_kernels_pallas.enable_pallas_validation_kernels(
                    require_cuda=False, compute_capability=(12, 0), has_cueq_tri_mul=True, tri_mul_hook_active=True
                )
                m_fori.key = Key(seed=631).get
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    aux_fori = m_fori._recycle(params_f, num_recycles=1, backprop=False)
                k_fori = np.asarray(m_fori.key())
                self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())
                self.assertTrue(any("disabling val_cueq" in str(w.message) for w in caught))
                np.testing.assert_array_equal(k_fori, k_ref_f)
                self.assertAlmostEqual(float(aux_fori["loss"]), float(aux_ref_f["loss"]), places=5)

            # B3: 0-recycle single-pass recovers cleanly to PG4 with exact RNG
            with patch.dict(
                os.environ,
                {"BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1", "FREEBINDCRAFT_VAL_FORILOOP": "0"},
                clear=False,
            ):
                m_ref_0, params_0 = _build_mini_real_af2_model(
                    use_multimer=True, num_recycles=0, use_bfloat16=True, validation_only=True, length=6
                )
                m_single, _ = _build_mini_real_af2_model(
                    use_multimer=True, num_recycles=0, use_bfloat16=True, validation_only=True, length=6
                )
                af2_kernels_pallas.reset_pallas_validation_state()
                m_ref_0.key = Key(seed=632).get
                aux_ref_0 = m_ref_0._recycle(params_0, num_recycles=0, backprop=False)
                k_ref_0 = np.asarray(m_ref_0.key())

                af2_kernels_pallas.enable_pallas_validation_kernels(
                    require_cuda=False, compute_capability=(12, 0), has_cueq_tri_mul=True, tri_mul_hook_active=True
                )
                m_single.key = Key(seed=632).get
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    aux_single = m_single._recycle(params_0, num_recycles=0, backprop=False)
                k_single = np.asarray(m_single.key())
                self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())
                self.assertTrue(any("disabling val_cueq" in str(w.message) for w in caught))
                np.testing.assert_array_equal(k_single, k_ref_0)
                self.assertAlmostEqual(float(aux_single["loss"]), float(aux_ref_0["loss"]), places=5)

    def test_iter6_4_disk_marker_invalidates_on_explicit_strict_backend_override(self):
        """[Iter6 P2-4] Changing enable_pallas_validation_kernels(strict_backend=False -> True) invalidates disk marker even with unchanged env."""
        with tempfile.TemporaryDirectory(prefix="fbc_b1_i6_p24_") as tmp_dir:
            (Path(tmp_dir) / "art.xla").write_bytes(b"ok")
            sk = ("val_binder", "gpu", 384, 6, True, 3)
            env_fixed = {}

            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False,
                compute_capability=(12, 0),
                requested="val_cueq",
                strict_backend=False,
                has_cueq_tri_mul=True,
                tri_mul_hook_active=True,
                environ=env_fixed,
            )
            self.assertIsNotNone(
                runtime_lifecycle.record_disk_cached_shape(
                    sk, cache_dir=tmp_dir, artifacts=["art.xla"], env=env_fixed
                )
            )
            self.assertTrue(
                runtime_lifecycle.has_disk_cached_shape(sk, cache_dir=tmp_dir, env=env_fixed)
            )

            # Flip ONLY programmatic strict_backend=True with the EXACT same env={} -> marker MUST invalidate!
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False,
                compute_capability=(12, 0),
                requested="val_cueq",
                strict_backend=True,
                has_cueq_tri_mul=True,
                tri_mul_hook_active=True,
                environ=env_fixed,
            )
            self.assertFalse(
                runtime_lifecycle.has_disk_cached_shape(sk, cache_dir=tmp_dir, env=env_fixed)
            )

    def test_iter7_1_strict_zero_recycle_invalidates_pg4_callable_and_raises(self):
        """[Iter7 P1] After permissive 0-recycle PG4 fallback, re-enabling val_cueq strict_backend=True retraces and raises instead of reusing PG4."""
        import jax
        from colabdesign.shared.utils import Key

        cuda_utils.enable_cuda_tri_mul(require_cuda=False)
        val_scan.enable_val_single_trunk_scan(require_cuda=False)
        fake_cuex = types.ModuleType("cuequivariance_jax")

        def _missing_ffi_tri_mul(x, **kwargs):
            return jax.ffi.ffi_call("__fbc_missing_ffi_iter7__", jax.ShapeDtypeStruct(x.shape, x.dtype))(x)

        fake_cuex.triangle_multiplicative_update = _missing_ffi_tri_mul

        with (
            patch.dict(sys.modules, {"cuequivariance_jax": fake_cuex}),
            patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq", "BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "4"}, clear=False),
            patch.object(val_scan, "_is_cuda_backend", return_value=True),
        ):
            m, params = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=0, use_bfloat16=True, validation_only=True, length=6
            )
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False, compute_capability=(12, 0), requested="val_cueq",
                has_cueq_tri_mul=True, tri_mul_hook_active=True,
            )
            m.key = Key(seed=701).get
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("always")
                aux_pg4 = m._recycle(params, num_recycles=0, backprop=False)
            self.assertIsNotNone(aux_pg4)
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())

            # Re-enable val_cueq with strict_backend=True on the EXACT SAME model -> MUST retrace & raise!
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False, compute_capability=(12, 0), requested="val_cueq",
                strict_backend=True, has_cueq_tri_mul=True, tri_mul_hook_active=True,
            )
            m.key = Key(seed=701).get
            with self.assertRaises(jax.errors.JaxRuntimeError):
                m._recycle(params, num_recycles=0, backprop=False)

    def test_iter7_2_disk_cache_hit_enforces_strict_after_runtime_disable(self):
        """[Iter7 P2-1] Disk-cache marker hit in precompile_af_model_fn and uncached background warmup still enforces strict runtime-disable guard."""
        with tempfile.TemporaryDirectory(prefix="fbc_b1_i7_p21_") as tmp_dir:
            (Path(tmp_dir) / "art.xla").write_bytes(b"ok")
            sk = ("val_binder", "gpu", 384, 6, True, 1)
            m, params = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=1, use_bfloat16=True, validation_only=True, length=6
            )
            m._model_params = [params]
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False, compute_capability=(12, 0), requested="val_cueq",
                has_cueq_tri_mul=True, tri_mul_hook_active=True,
            )
            af2_kernels_pallas.disable_val_cueq_on_runtime_error("simulated_xla_failure")
            with patch.dict(os.environ, {"BINDCRAFT_STRICT_BACKEND": "1"}, clear=False):
                # Write a verified marker matching current strict env
                self.assertIsNotNone(
                    runtime_lifecycle.record_disk_cached_shape(sk, cache_dir=tmp_dir, artifacts=["art.xla"])
                )
                self.assertTrue(runtime_lifecycle.has_disk_cached_shape(sk, cache_dir=tmp_dir))
                # Even with skip_if_disk_cached=True and a live disk marker, strict guard MUST raise!
                with self.assertRaises(RuntimeError) as ctx:
                    runtime_lifecycle.precompile_af_model_fn(
                        m, role="fn", shape_key=sk, cache_dir=tmp_dir, skip_if_disk_cached=True
                    )
                self.assertIn("previously disabled at runtime", str(ctx.exception))

    def test_iter7_3_concurrent_thread_cueq_dispatch_isolated_from_ineligible_ffi_error(self):
        """[Iter7 P2-2] Thread-local dispatch counter prevents concurrent BF16 warmup from misattributing an unrelated FFI error on an FP32 model."""
        import threading
        import jax
        from colabdesign.shared.utils import Key

        af2_kernels_pallas.enable_pallas_validation_kernels(
            require_cuda=False, compute_capability=(12, 0), requested="val_cueq",
            strict_backend=False, has_cueq_tri_mul=True, tri_mul_hook_active=True,
        )
        # Simulate another thread incrementing its own thread-local dispatch_seq
        other_seq = []

        def _worker():
            af2_kernels_pallas._VAL_CUEQ_DISPATCH_TLS.dispatch_seq = 12
            other_seq.append(af2_kernels_pallas.val_cueq_dispatch_seq())

        t = threading.Thread(target=_worker)
        t.start()
        t.join()
        self.assertEqual(other_seq, [12])
        # Current thread's dispatch_seq MUST remain unaffected (0)
        self.assertEqual(af2_kernels_pallas.val_cueq_dispatch_seq(), 0)

        # An FP32 (cuEq-ineligible) model failing with an unrelated JaxRuntimeError MUST NOT disable val_cueq!
        with patch.object(val_scan, "_is_cuda_backend", return_value=True):
            m_fp32, params_fp32 = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=1, use_bfloat16=False, validation_only=True, length=6
            )

            def _bad_loss_cb(inputs, outputs, opt):
                x = outputs["structure_module"]["final_atom_positions"]
                return {"bad": jax.ffi.ffi_call("__fbc_unrelated_loss_ffi__", jax.ShapeDtypeStruct((), jax.numpy.float32))(x)}

            m_fp32._callbacks["model"]["loss"].append(_bad_loss_cb)
            m_fp32.key = Key(seed=703).get
            with self.assertRaises(jax.errors.JaxRuntimeError):
                m_fp32._recycle(params_fp32, num_recycles=1, backprop=False)
            self.assertEqual(af2_kernels_pallas.active_validation_tri_mul_backend(), "val_cueq")
            self.assertIsNone(af2_kernels_pallas.val_cueq_runtime_disabled_reason())

    def test_iter8_zero_recycle_warmup_policy_invalidation_and_staged_recovery(self):
        """[Iter8 P1 & P2] Zero-recycle warmup tracks policy (invalidating PG4 on strict re-enable) and preserves _fbc_single_staged_val_cueq for execution-time recovery."""
        import jax
        import jax.numpy as jnp
        from colabdesign.shared.utils import Key

        cuda_utils.enable_cuda_tri_mul(require_cuda=False)
        val_scan.enable_val_single_trunk_scan(require_cuda=False)
        fake_cuex = types.ModuleType("cuequivariance_jax")

        def _missing_ffi_tri_mul(x, **kwargs):
            return jax.ffi.ffi_call("__fbc_missing_ffi_iter8__", jax.ShapeDtypeStruct(x.shape, x.dtype))(x)

        fake_cuex.triangle_multiplicative_update = _missing_ffi_tri_mul

        # Part A (P1): permissive 0-recycle warmup falls back to PG4 -> re-enabling strict val_cueq retraces & raises on warmup and predict!
        with (
            patch.dict(sys.modules, {"cuequivariance_jax": fake_cuex}),
            patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq", "BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "4"}, clear=False),
            patch.object(val_scan, "_is_cuda_backend", return_value=True),
        ):
            m, params = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=0, use_bfloat16=True, validation_only=True, length=6
            )
            m._model_params = [params]
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False, compute_capability=(12, 0), requested="val_cueq",
                strict_backend=False, has_cueq_tri_mul=True, tri_mul_hook_active=True,
            )
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("always")
                ok_warm = runtime_lifecycle.precompile_af_model_fn(m, role="fn", skip_if_disk_cached=False)
            self.assertTrue(ok_warm)
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())
            self.assertEqual(m._fbc_single_pass_val_policy[0], None)

            # Re-enable strict val_cueq -> BOTH warmup AND foreground _recycle MUST retrace & raise!
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False, compute_capability=(12, 0), requested="val_cueq",
                strict_backend=True, has_cueq_tri_mul=True, tri_mul_hook_active=True,
            )
            with self.assertRaises(jax.errors.JaxRuntimeError):
                runtime_lifecycle.precompile_af_model_fn(m, role="fn", skip_if_disk_cached=False)
            m.key = Key(seed=801).get
            with self.assertRaises(jax.errors.JaxRuntimeError):
                m._recycle(params, num_recycles=0, backprop=False)

        # Part B (P2): 0-recycle warmup stages cuEq cleanly -> simulated execution-time JaxRuntimeError on cached fn recovers to PG4!
        def _ok_tri_mul(x, **kwargs):
            return jnp.zeros_like(x)

        fake_cuex_ok = types.ModuleType("cuequivariance_jax")
        fake_cuex_ok.triangle_multiplicative_update = _ok_tri_mul
        with (
            patch.dict(sys.modules, {"cuequivariance_jax": fake_cuex_ok}),
            patch.dict(os.environ, {"BINDCRAFT_CUDA_VAL_KERNEL": "val_cueq", "BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N": "4"}, clear=False),
            patch.object(val_scan, "_is_cuda_backend", return_value=True),
        ):
            m2, params2 = _build_mini_real_af2_model(
                use_multimer=True, num_recycles=0, use_bfloat16=True, validation_only=True, length=6
            )
            m2._model_params = [params2]
            af2_kernels_pallas.enable_pallas_validation_kernels(
                require_cuda=False, compute_capability=(12, 0), requested="val_cueq",
                strict_backend=False, has_cueq_tri_mul=True, tri_mul_hook_active=True,
            )
            self.assertTrue(runtime_lifecycle.precompile_af_model_fn(m2, role="fn", skip_if_disk_cached=False))
            self.assertTrue(getattr(m2, "_fbc_single_staged_val_cueq", False))

            # Inject an execution-time JaxRuntimeError on the cached fn (0 new traces!) -> MUST recover cleanly to PG4!
            orig_fn = m2._model["fn"]
            def _boom_exec(*args, **kwargs):
                raise jax.errors.JaxRuntimeError("simulated execution-time cuEq kernel fault")
            m2._model["fn"] = _boom_exec
            m2.key = Key(seed=802).get
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                aux_rec = m2._recycle(params2, num_recycles=0, backprop=False)
            self.assertIsNotNone(aux_rec)
            self.assertIsNone(af2_kernels_pallas.active_validation_tri_mul_backend())
            self.assertTrue(any("disabling val_cueq" in str(w.message) for w in caught))


if __name__ == "__main__":
    unittest.main()
