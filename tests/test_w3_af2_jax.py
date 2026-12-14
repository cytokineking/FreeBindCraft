# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Unit tests for FreeBindCraft Wave 3 Lane 1A (W2-A1 + W2-A2):

  1. W2-A1: Static dead-dropout bypass (`FREEBINDCRAFT_SKIP_DEAD_DROPOUT`, default 1)
     across `dropout_wrapper`, `apply_dropout`, `safe_dropout`, monomer/multimer
     `FoldIteration`, `EvoformerIteration` (normal + empty extra-MSA), and
     validation-only static-off specialization in `functions/val_scan.py` (with zero
     design-stage recompiles on `dropout: True -> False` and separate cache entries
     for validation `dropout=True`).
  2. W2-A2: TriMul PG4 post-transpose projection bias (`FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS`,
     default 1) in `functions/cuda_utils.py` eliminating `[N*N, 4*C]` pre-transpose
     broadcast+add and backward `pad(` ops, with forward + activation/param VJP parity
     across fused/unfused, outgoing/incoming, and BF16/FP16 on asymmetric inputs.
"""
from __future__ import annotations

import copy
import os
import re
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import haiku as hk
import jax
import jax.numpy as jnp
import ml_collections
import numpy as np

from functions import (
    af2_graph_patches as gp,
    af2_kernels_pallas,
    colabdesign_utils as cdu,
    cuda_utils,
    design_loop,
    runtime_lifecycle,
    val_scan,
)


def _has_rng_ops(hlo_text: str) -> bool:
    low = hlo_text.lower()
    return ("threefry" in low) or ("bernoulli" in low) or ("rng-bit-generator" in low)


def _count_bernoulli_calls(hlo_text: str) -> int:
    return sum("to_apply=_bernoulli" in line or "bernoulli" in line.lower() for line in hlo_text.splitlines())


def _cos_sim(a, b) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    denom = np.linalg.norm(af) * np.linalg.norm(bf)
    if denom == 0.0:
        return 1.0 if np.allclose(af, bf) else 0.0
    return float(np.dot(af, bf) / denom)


def _find_packed_pg4_dot_name(hlo_text: str, n2: int, four_c: int) -> str | None:
    pat = re.compile(rf"^\s*([\w.\-]+)\s*=\s*(?:bf16|f16|f32)\[{n2},{four_c}\]\{{[^}}]+\}}\s+dot\(")
    for line in hlo_text.splitlines():
        m = pat.match(line)
        if m:
            return m.group(1)
    return None


def _randomize_zero_leaves(params, seed: int = 99):
    leaves, treedef = jax.tree_util.tree_flatten(params)
    keys = jax.random.split(jax.random.PRNGKey(seed), len(leaves))
    out = [
        jax.random.normal(k, leaf.shape, leaf.dtype) * 0.08
        if float(jnp.linalg.norm(leaf.astype(jnp.float32))) == 0.0
        else leaf
        for leaf, k in zip(leaves, keys)
    ]
    return jax.tree_util.tree_unflatten(treedef, out)


def _tiny_evoformer_config(*, opm_first: bool = False) -> ml_collections.ConfigDict:
    from colabdesign.af.alphafold.model import config as af_config

    cfg = copy.deepcopy(
        af_config.model_config("model_1_multimer").model.embeddings_and_evoformer.evoformer
        if opm_first
        else af_config.model_config("model_1_ptm").model.embeddings_and_evoformer.evoformer
    )
    cfg.msa_row_attention_with_pair_bias.num_head = 2
    cfg.msa_column_attention.num_head = 2
    cfg.msa_transition.num_intermediate_factor = 2
    cfg.outer_product_mean.num_outer_channel = 4
    cfg.outer_product_mean.chunk_size = 8
    cfg.pair_transition.num_intermediate_factor = 2
    cfg.triangle_attention_starting_node.num_head = 2
    cfg.triangle_attention_ending_node.num_head = 2
    cfg.triangle_multiplication_outgoing.num_intermediate_channel = 8
    cfg.triangle_multiplication_incoming.num_intermediate_channel = 8
    cfg.outer_product_mean.first = opm_first
    return cfg


def _tiny_global_config(*, deterministic: bool = False, bfloat16: bool = False) -> ml_collections.ConfigDict:
    return ml_collections.ConfigDict({
        "bfloat16": bfloat16,
        "bfloat16_output": False,
        "multimer_mode": False,
        "subbatch_size": None,
        "use_remat": False,
        "zero_init": False,
        "deterministic": deterministic,
        "use_dgram": False,
    })


def _build_mini_real_af2_model(
    *,
    use_multimer: bool,
    num_recycles: int,
    validation_only: bool,
    length: int = 4,
):
    """Build a real ColabDesign mk_afdesign_model with 1-block AF2 dimensions for fast CPU tests."""
    from colabdesign import mk_afdesign_model

    m = mk_afdesign_model(
        protocol="hallucination",
        use_multimer=use_multimer,
        use_templates=False,
        num_recycles=num_recycles,
        model_names=[],
        use_bfloat16=False,
        use_dgram=False,
    )
    cfg = copy.deepcopy(m._cfg)
    cfg.model.embeddings_and_evoformer.evoformer_num_block = 1
    cfg.model.embeddings_and_evoformer.extra_msa_stack_num_block = 1
    if hasattr(cfg.model.embeddings_and_evoformer, "template"):
        cfg.model.embeddings_and_evoformer.template.template_pair_stack.num_block = 1
    cfg.model.heads.structure_module.num_layer = 1
    cfg.model.global_config.fbc_val_only = bool(validation_only)
    m._cfg = cfg
    m._fbc_cuda_validation_only = bool(validation_only)
    m.prep_inputs(length=length, seed=7)
    m._model["runner"].config = copy.deepcopy(m._model["runner"].config)
    m._model["runner"].config.model.global_config.fbc_val_only = bool(validation_only)
    m.opt["num_recycles"] = int(num_recycles)

    dev = jax.devices()[0]
    prev, _ = cdu._build_initial_recycle_state(m, dev)
    inp_init = dict(m._inputs)
    inp_init["opt"] = dict(m.opt)
    inp_init["prev"] = prev
    inp_init = jax.tree_util.tree_map(
        lambda x: jnp.asarray(x) if isinstance(x, np.ndarray) else x, inp_init
    )
    params_init = jax.tree_util.tree_map(
        lambda x: jnp.asarray(x) if isinstance(x, np.ndarray) else x, m._params
    )
    pass_inp, _, _, _, model_key, _ = val_scan._prepare_colabdesign_pass_inputs(
        m, params_init, inp_init, jax.random.PRNGKey(0)
    )
    params = _randomize_zero_leaves(
        m._model["runner"].init(model_key, pass_inp), seed=7
    )
    m._model_params = [params]
    m._model_names = ["model_1"]
    return m, params


class TestW3A1DeadDropoutBypass(unittest.TestCase):
    def setUp(self):
        self._gp_snap = gp.snapshot_af2_graph_patch_state()
        self._val_snap = val_scan.snapshot_val_scan_state()
        self._pallas_snap = af2_kernels_pallas.snapshot_pallas_validation_state()

    def tearDown(self):
        gp.restore_af2_graph_patch_state(self._gp_snap)
        val_scan.restore_val_scan_state(self._val_snap)
        af2_kernels_pallas.restore_pallas_validation_state(self._pallas_snap)

    def test_tight_static_zero_predicate_and_escape_hatches(self):
        """Audit 3 predicate: only static scalar 0.0 / static bools skip; negative/None/bool/traced never skip."""
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("FREEBINDCRAFT_SKIP_DEAD_DROPOUT", None)
            os.environ.pop("FREEBINDCRAFT_AF2_GRAPH_PATCHES", None)
            # Disabled until patch installed
            gc_dyn = SimpleNamespace(deterministic=False)
            self.assertFalse(gp.should_skip_dropout(0.0, gc_dyn, jnp.asarray(True)))

            self.assertTrue(gp.enable_dead_dropout_skip())
            self.assertTrue(gp.is_dead_dropout_skip_active())

            # Known static scalar zeros skip even with traced use_dropout=True
            for zero_rate in (0.0, np.float32(0.0), np.float64(0.0), 0, np.int32(0)):
                self.assertTrue(gp.should_skip_dropout(zero_rate, gc_dyn, jnp.asarray(True)))

            # Negative, None, bool, NaN, positive rates must NOT skip when use_dropout is traced True
            for bad_rate in (-0.1, None, False, True, float("nan"), 0.15):
                self.assertFalse(gp.should_skip_dropout(bad_rate, gc_dyn, jnp.asarray(True)), f"rate={bad_rate!r}")

            # Static deterministic=True MUST NOT skip when use_dropout is active (ColabDesign ignores deterministic)
            self.assertFalse(gp.should_skip_dropout(0.15, SimpleNamespace(deterministic=True), jnp.asarray(True)))
            self.assertFalse(gp.should_skip_dropout(0.15, {"deterministic": np.bool_(True)}, jnp.asarray(True)))
            self.assertTrue(gp.should_skip_dropout(0.15, gc_dyn, False))
            self.assertTrue(gp.should_skip_dropout(0.15, gc_dyn, np.bool_(False)))
            self.assertFalse(gp.should_skip_dropout(0.15, gc_dyn, True))

            # static_dropout_off_context skips traced use_dropout, never overrides explicit Python True
            with gp.static_dropout_off_context(True):
                self.assertFalse(gp.should_skip_dropout(0.15, gc_dyn, True))

            @jax.jit
            def _traced_checks(r, det, ud):
                gc_tr = SimpleNamespace(deterministic=det)
                assert gp.should_skip_dropout(r, gc_tr, ud) is False
                with gp.static_dropout_off_context(True):
                    assert gp.should_skip_dropout(0.15, gc_tr, ud) is True
                return r

            _ = _traced_checks(jnp.asarray(0.0), jnp.asarray(True), jnp.asarray(False))

            # Escape hatches disable bypass immediately
            for env_off in ({"FREEBINDCRAFT_SKIP_DEAD_DROPOUT": "0"}, {"FREEBINDCRAFT_AF2_GRAPH_PATCHES": "0"}):
                with patch.dict(os.environ, env_off, clear=False):
                    self.assertFalse(gp.is_dead_dropout_skip_active())
                    self.assertFalse(gp.should_skip_dropout(0.0, gc_dyn, False))

    def test_dropout_wrapper_hlo_zero_rate_negative_rate_and_active_rng_preservation(self):
        from colabdesign.af.alphafold.model import modules, prng

        class _ScaleMod:
            def __init__(self, rate):
                self.config = ml_collections.ConfigDict({
                    "dropout_rate": rate,
                    "shared_dropout": True,
                    "orientation": "per_row",
                })

            def __call__(self, act, mask):
                return act * 0.5 + mask[..., None] * 0.1

        x = jax.random.normal(jax.random.PRNGKey(1), (6, 6, 8), jnp.float32)
        m = jnp.ones((6, 6), jnp.float32)
        gc_dyn = _tiny_global_config(deterministic=False)

        # Stock reference outputs for active dropout (0.25) and negative rate (-0.25)
        def _run_two(rate_a, rate_b, ud):
            k = prng.SafeKey(jax.random.PRNGKey(42))
            k, k1, k2 = k.split(3)
            y1 = modules.dropout_wrapper(_ScaleMod(rate_a), x, m, k1, gc_dyn, ud)
            y2 = modules.dropout_wrapper(_ScaleMod(rate_b), y1, m, k2, gc_dyn, ud)
            tail = jax.random.uniform(k.get(), (4,))
            return y2, tail

        ref_active, ref_tail = jax.jit(_run_two, static_argnums=(0, 1))(0.0, 0.25, jnp.asarray(True))
        ref_neg, _ = jax.jit(_run_two, static_argnums=(0, 1))(-0.25, 0.0, jnp.asarray(True))

        # Enable dead-dropout bypass
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("FREEBINDCRAFT_SKIP_DEAD_DROPOUT", None)
            os.environ.pop("FREEBINDCRAFT_AF2_GRAPH_PATCHES", None)
            self.assertTrue(gp.enable_dead_dropout_skip())

            # 1. rate=0.0 emits zero RNG ops even with traced use_dropout=True
            hlo_zero = jax.jit(
                lambda act, ud: modules.dropout_wrapper(
                    _ScaleMod(0.0), act, m, prng.SafeKey(jax.random.PRNGKey(7)), gc_dyn, ud
                )
            ).lower(x, jnp.asarray(True)).as_text("hlo")
            self.assertFalse(_has_rng_ops(hlo_zero), f"Unexpected RNG ops on rate=0.0:\n{hlo_zero}")

            # 2. Escape hatch restores RNG ops on rate=0.0
            with patch.dict(os.environ, {"FREEBINDCRAFT_SKIP_DEAD_DROPOUT": "0"}, clear=False):
                hlo_off = jax.jit(
                    lambda act, ud: modules.dropout_wrapper(
                        _ScaleMod(0.0), act, m, prng.SafeKey(jax.random.PRNGKey(7)), gc_dyn, ud
                    )
                ).lower(x, jnp.asarray(True)).as_text("hlo")
                self.assertTrue(_has_rng_ops(hlo_off), "Escape hatch FREEBINDCRAFT_SKIP_DEAD_DROPOUT=0 must restore RNG ops")

            # 3. Skipping child k1 (rate=0.0) leaves sibling k2 (rate=0.25) and parent k BITWISE-IDENTICAL
            got_active, got_tail = jax.jit(_run_two, static_argnums=(0, 1))(0.0, 0.25, jnp.asarray(True))
            np.testing.assert_array_equal(np.asarray(got_active), np.asarray(ref_active))
            np.testing.assert_array_equal(np.asarray(got_tail), np.asarray(ref_tail))

            # 4. Negative rate (-0.25) is NOT bypassed (preserves 1 / (1 - (-0.25)) scaling)
            got_neg, _ = jax.jit(_run_two, static_argnums=(0, 1))(-0.25, 0.0, jnp.asarray(True))
            np.testing.assert_array_equal(np.asarray(got_neg), np.asarray(ref_neg))

    def test_evoformer_and_fold_iteration_monomer_multimer_hlo_and_prng_parity(self):
        from colabdesign.af.alphafold.model import (
            config as af_config,
            folding,
            folding_multimer,
            geometry,
            layer_stack,
            modules,
            prng,
            quat_affine,
        )

        L = 8
        msa0 = jax.random.normal(jax.random.PRNGKey(1), (2, L, 16), jnp.float32) * 0.2
        pair0 = jax.random.normal(jax.random.PRNGKey(2), (L, L, 16), jnp.float32) * 0.2
        mmask = jnp.ones((2, L), jnp.float32)
        pmask = jnp.ones((L, L), jnp.float32)

        with jax.default_matmul_precision("highest"):
            for opm_first in (False, True):
                with self.subTest(evoformer_opm_first=opm_first):
                    gp.restore_af2_graph_patch_state(self._gp_snap)
                    ec = _tiny_evoformer_config(opm_first=opm_first)
                    gc = _tiny_global_config()

                    def _evo_stack(m_in, p_in, ud):
                        it = modules.EvoformerIteration(ec, gc, is_extra_msa=False, name="evo")
                        sk = prng.SafeKey(hk.next_rng_key())

                        def step(carry):
                            act, s = carry
                            s, sub = s.split()
                            return it(act, {"msa": mmask, "pair": pmask}, use_dropout=ud, safe_key=sub), s

                        out, sk_end = layer_stack.layer_stack(2)(step)(({"msa": m_in, "pair": p_in}, sk))
                        return out["pair"], jax.random.uniform(sk_end.get(), (4,)), jax.random.uniform(hk.next_rng_key(), (4,))

                    t_stock = hk.transform(_evo_stack)
                    p = _randomize_zero_leaves(t_stock.init(jax.random.PRNGKey(10), msa0, pair0, True), seed=11)

                    hlo_stock_on = jax.jit(lambda m, pr, ud: t_stock.apply(p, jax.random.PRNGKey(20), m, pr, ud)).lower(
                        msa0, pair0, jnp.asarray(True)
                    ).as_text("hlo")
                    y_stock_on, sk_stock_on, hk_stock_on = jax.jit(
                        lambda m, pr, ud: t_stock.apply(p, jax.random.PRNGKey(20), m, pr, ud)
                    )(msa0, pair0, jnp.asarray(True))
                    y_stock_off, _, _ = jax.jit(
                        lambda m, pr, ud: t_stock.apply(p, jax.random.PRNGKey(20), m, pr, ud)
                    )(msa0, pair0, jnp.asarray(False))

                    self.assertTrue(gp.enable_dead_dropout_skip())
                    t_fast = hk.transform(_evo_stack)

                    # Active dropout (grad/design): fewer bernoulli calls (zero-rate skipped), exact active dropout masks & RNG!
                    hlo_fast_on = jax.jit(lambda m, pr, ud: t_fast.apply(p, jax.random.PRNGKey(20), m, pr, ud)).lower(
                        msa0, pair0, jnp.asarray(True)
                    ).as_text("hlo")
                    self.assertLess(_count_bernoulli_calls(hlo_fast_on), _count_bernoulli_calls(hlo_stock_on))
                    y_fast_on, sk_fast_on, hk_fast_on = jax.jit(
                        lambda m, pr, ud: t_fast.apply(p, jax.random.PRNGKey(20), m, pr, ud)
                    )(msa0, pair0, jnp.asarray(True))
                    np.testing.assert_allclose(np.asarray(y_fast_on), np.asarray(y_stock_on), rtol=1e-5, atol=1e-5)
                    np.testing.assert_array_equal(np.asarray(sk_fast_on), np.asarray(sk_stock_on))
                    np.testing.assert_array_equal(np.asarray(hk_fast_on), np.asarray(hk_stock_on))

                    # Static use_dropout=False (val): ZERO RNG ops in entire HLO + exact parity!
                    hlo_fast_off = jax.jit(lambda m, pr: t_fast.apply(p, jax.random.PRNGKey(20), m, pr, False)[0]).lower(
                        msa0, pair0
                    ).as_text("hlo")
                    self.assertFalse(_has_rng_ops(hlo_fast_off), f"Unexpected RNG ops in static-off Evoformer:\n{hlo_fast_off}")
                    y_fast_off = jax.jit(lambda m, pr: t_fast.apply(p, jax.random.PRNGKey(20), m, pr, False)[0])(msa0, pair0)
                    np.testing.assert_allclose(np.asarray(y_fast_off), np.asarray(y_stock_off), rtol=1e-5, atol=1e-5)

            # Monomer & Multimer FoldIteration tests
            for multimer in (False, True):
                with self.subTest(fold_iteration_multimer=multimer):
                    gp.restore_af2_graph_patch_state(self._gp_snap)
                    cfg = copy.deepcopy(
                        af_config.model_config("model_1_multimer" if multimer else "model_1_ptm").model.heads.structure_module
                    )
                    cfg.num_channel = 16
                    cfg.num_head = 2
                    cfg.num_point_qk = 2
                    cfg.num_point_v = 2
                    cfg.num_scalar_qk = 4
                    cfg.num_scalar_v = 4
                    cfg.sidechain.num_channel = 16
                    gc = _tiny_global_config()

                    act0 = jax.random.normal(jax.random.PRNGKey(30), (L, 16), jnp.float32) * 0.2
                    feat2d = jax.random.normal(jax.random.PRNGKey(31), (L, L, 16), jnp.float32) * 0.2
                    seq_mask = jnp.ones((L, 1), jnp.float32)
                    aatype = jnp.zeros((L,), jnp.int32)

                    def _fold_fn(act_in, ud):
                        sk = prng.SafeKey(hk.next_rng_key())
                        if multimer:
                            rigid = geometry.Rigid3Array.identity((L,))
                            fi = folding_multimer.FoldIteration(cfg, gc, name="fold_iteration")
                            new_act, _ = fi(
                                {"act": act_in, "rigid": rigid},
                                aatype=aatype,
                                sequence_mask=seq_mask,
                                update_rigid=True,
                                initial_act=act_in,
                                use_dropout=ud,
                                safe_key=sk,
                                static_feat_2d=feat2d,
                            )
                        else:
                            aff = quat_affine.QuatAffine(
                                quaternion=jnp.broadcast_to(jnp.array([1.0, 0.0, 0.0, 0.0]), (L, 4)),
                                translation=jnp.zeros((L, 3)),
                                rotation=jnp.broadcast_to(jnp.eye(3), (L, 3, 3)),
                                unstack_inputs=True,
                            ).to_tensor()
                            fi = folding.FoldIteration(cfg, gc, name="fold_iteration")
                            new_act, _ = fi(
                                {"act": act_in, "affine": aff},
                                sequence_mask=seq_mask,
                                update_affine=True,
                                initial_act=act_in,
                                use_dropout=ud,
                                safe_key=sk,
                                static_feat_2d=feat2d,
                                aatype=aatype,
                            )
                        return new_act["act"]

                    t_stock = hk.transform(_fold_fn)
                    pf = _randomize_zero_leaves(t_stock.init(jax.random.PRNGKey(32), act0, True), seed=33)
                    y_ref_on = jax.jit(lambda a, ud: t_stock.apply(pf, jax.random.PRNGKey(34), a, ud))(act0, jnp.asarray(True))
                    y_ref_off = jax.jit(lambda a, ud: t_stock.apply(pf, jax.random.PRNGKey(34), a, ud))(act0, jnp.asarray(False))

                    self.assertTrue(gp.enable_dead_dropout_skip())
                    t_fast = hk.transform(_fold_fn)

                    # Active dropout: exact parity vs stock!
                    y_got_on = jax.jit(lambda a, ud: t_fast.apply(pf, jax.random.PRNGKey(34), a, ud))(act0, jnp.asarray(True))
                    np.testing.assert_allclose(np.asarray(y_got_on), np.asarray(y_ref_on), rtol=1e-5, atol=1e-5)

                    # Static use_dropout=False: ZERO RNG ops + exact parity!
                    hlo_off = jax.jit(lambda a: t_fast.apply(pf, jax.random.PRNGKey(34), a, False)).lower(act0).as_text("hlo")
                    self.assertFalse(_has_rng_ops(hlo_off), f"Unexpected RNG ops in FoldIteration(multimer={multimer}):\n{hlo_off}")
                    y_got_off = jax.jit(lambda a: t_fast.apply(pf, jax.random.PRNGKey(34), a, False))(act0)
                    np.testing.assert_allclose(np.asarray(y_got_off), np.asarray(y_ref_off), rtol=1e-5, atol=1e-5)

    def test_val_scan_static_dropout_off_zero_rng_warmup_reuse_and_design_zero_recompile(self):
        """val_scan specializes dropout=False to 0 RNG ops, keeps dropout=True separate, reuses warmup, and never recompiles design."""
        with tempfile.TemporaryDirectory(prefix="fbc_w3_1a_") as tmp_dir, \
             patch.object(val_scan, "_is_cuda_backend", return_value=True), \
             patch.dict(
                 os.environ,
                 {
                     "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
                     "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1",
                     "FREEBINDCRAFT_AF2_GRAPH_PATCHES": "1",
                     "FREEBINDCRAFT_SKIP_DEAD_DROPOUT": "1",
                 },
                 clear=False,
             ):
            self.assertTrue(gp.enable_dead_dropout_skip())
            val_scan.install_validation_recycle_hooks()
            design_loop.install_design_loop_hooks(cdu)

            # 1. Validation-only model (multimer): warmup -> predict(dropout=False) = 0 recompiles & 0 RNG ops;
            #    predict(dropout=True) = separate dynamic executable with active dropout!
            m_val, _ = _build_mini_real_af2_model(use_multimer=True, num_recycles=1, validation_only=True, length=4)
            self.assertTrue(val_scan.resolve_validation_static_no_dropout(m_val, {"opt": {"dropout": False}}))
            self.assertFalse(val_scan.resolve_validation_static_no_dropout(m_val, {"opt": {"dropout": True}}))

            sk = runtime_lifecycle.build_val_binder_shape_key(4, {"num_recycles_validation": 1}, True, cuda_limit=384)
            self.assertTrue(
                runtime_lifecycle.precompile_af_model_fn(
                    m_val, role="fn", shape_key=sk, cache_dir=tmp_dir, blocking=True, record_marker=False
                )
            )
            scan_cache = m_val._model["_fbc_single_trunk_scan_cache"]
            self.assertEqual(len(scan_cache), 1)
            bundle_off = next(iter(scan_cache.values()))
            raw_off = getattr(bundle_off["predict_fn"], "_fbc_compile_lock_orig", bundle_off["predict_fn"])

            # Lowered HLO of static-off validation scan has ZERO ThreeFry / Bernoulli ops!
            p_c, mp0, sh_in, init_prev, dummy_keys, is_se, extra_ctx = val_scan.build_validation_scan_precompile_args(m_val)
            with extra_ctx:
                hlo_val_off = raw_off.lower(p_c, mp0, sh_in, init_prev, dummy_keys).as_text("hlo")
            self.assertFalse(_has_rng_ops(hlo_val_off), f"val_scan static-off emitted RNG ops:\n{hlo_val_off[:2000]}")

            # Foreground predict(dropout=False) hits exact precompiled bundle (0 recompiles)
            aux_off = m_val.predict(seq="AAAA", dropout=False, num_recycles=1, num_models=1, verbose=False, seed=3, return_aux=True)
            self.assertEqual(len(scan_cache), 1)
            self.assertEqual(raw_off._cache_size(), 1)
            self.assertTrue(bool(np.isfinite(float(aux_off["loss"]))))

            # Explicit validation predict(dropout=True) compiles a SEPARATE dynamic bundle with active dropout
            aux_on = m_val.predict(seq="AAAA", dropout=True, num_recycles=1, num_models=1, verbose=False, seed=3, return_aux=True)
            self.assertEqual(len(scan_cache), 2)
            self.assertTrue(bool(np.all(np.isfinite(np.asarray(aux_on["atom_positions"])))))
            self.assertFalse(
                np.allclose(np.asarray(aux_on["atom_positions"]), np.asarray(aux_off["atom_positions"]), atol=1e-4),
                "dropout=True validation must apply active dropout and differ from dropout=False",
            )
            # Lowered HLO of the dropout=True bundle must contain active RNG ops
            bundle_on = [b for b in scan_cache.values() if b is not bundle_off][0]
            raw_on = getattr(bundle_on["predict_fn"], "_fbc_compile_lock_orig", bundle_on["predict_fn"])
            sh_on = dict(sh_in)
            sh_on["opt"] = dict(sh_in["opt"], dropout=True)
            with gp.static_empty_extra_msa_context(is_se):
                hlo_val_on = raw_on.lower(p_c, mp0, sh_on, init_prev, dummy_keys).as_text("hlo")
            self.assertTrue(_has_rng_ops(hlo_val_on), "dropout=True validation bundle must emit active RNG ops")

            # 2. Single-pass (num_recycles=0) validation-only model also specializes dropout=False and isolates dropout=True!
            m_val0, _ = _build_mini_real_af2_model(use_multimer=False, num_recycles=0, validation_only=True, length=4)
            aux0_off = m_val0.predict(seq="AAAA", dropout=False, num_recycles=0, num_models=1, verbose=False, seed=5, return_aux=True)
            aux0_on = m_val0.predict(seq="AAAA", dropout=True, num_recycles=0, num_models=1, verbose=False, seed=5, return_aux=True)
            self.assertFalse(
                np.allclose(np.asarray(aux0_on["atom_positions"]), np.asarray(aux0_off["atom_positions"]), atol=1e-4),
                "Single-pass dropout=True validation must apply active dropout",
            )

            # 3. Design model (fbc_val_only=False): dropout=True -> dropout=False causes ZERO recompiles!
            m_des, _ = _build_mini_real_af2_model(use_multimer=True, num_recycles=0, validation_only=False, length=4)
            self.assertFalse(val_scan.resolve_validation_static_no_dropout(m_des, {"opt": {"dropout": False}}))
            m_des.set_opt(dropout=True)
            m_des._recycle(m_des._model_params[0], num_recycles=0, backprop=True)
            grad_fn = m_des._model["grad_fn"]
            cache_after_true = grad_fn._cache_size()
            m_des.set_opt(dropout=False)
            m_des._recycle(m_des._model_params[0], num_recycles=0, backprop=True)
            self.assertEqual(grad_fn._cache_size(), cache_after_true, "Design grad_fn must NOT recompile on dropout True->False")

    def test_policy_signatures_and_disk_markers_track_w3_1a_flags(self):
        """Validation policy signature, scan cache sig, and disk cache markers track W2-A1 & W2-A2 env toggles."""
        base_env = {
            "FREEBINDCRAFT_CUDA_FAST_KERNELS": "1",
            "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN": "1",
            "FREEBINDCRAFT_AF2_GRAPH_PATCHES": "1",
            "FREEBINDCRAFT_SKIP_DEAD_DROPOUT": "1",
            "FREEBINDCRAFT_CUDA_TRI_MUL": "1",
            "FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS": "1",
        }
        sig_base = val_scan.resolve_validation_policy_signature({}, backend="gpu", environ=base_env)
        sig_no_drop = val_scan.resolve_validation_policy_signature(
            {}, backend="gpu", environ={**base_env, "FREEBINDCRAFT_SKIP_DEAD_DROPOUT": "0"}
        )
        sig_pre_bias = val_scan.resolve_validation_policy_signature(
            {}, backend="gpu", environ={**base_env, "FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS": "0"}
        )
        self.assertNotEqual(sig_base, sig_no_drop)
        self.assertNotEqual(sig_base, sig_pre_bias)

        with tempfile.TemporaryDirectory(prefix="fbc_w3_marker_") as tmp_dir, \
             patch.object(jax, "default_backend", return_value="gpu"):
            with patch.dict(os.environ, base_env, clear=False):
                sk_base = runtime_lifecycle.build_val_binder_shape_key(70, {"num_recycles_validation": 3}, True, cuda_limit=1024)
                m_base = runtime_lifecycle.disk_cache_shape_marker_path(sk_base, cache_dir=tmp_dir, env=base_env)
            with patch.dict(os.environ, {**base_env, "FREEBINDCRAFT_SKIP_DEAD_DROPOUT": "0"}, clear=False):
                sk_nd = runtime_lifecycle.build_val_binder_shape_key(70, {"num_recycles_validation": 3}, True, cuda_limit=1024)
                m_nd = runtime_lifecycle.disk_cache_shape_marker_path(sk_nd, cache_dir=tmp_dir, env={**base_env, "FREEBINDCRAFT_SKIP_DEAD_DROPOUT": "0"})
            with patch.dict(os.environ, {**base_env, "FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS": "0"}, clear=False):
                sk_pb = runtime_lifecycle.build_val_binder_shape_key(70, {"num_recycles_validation": 3}, True, cuda_limit=1024)
                m_pb = runtime_lifecycle.disk_cache_shape_marker_path(sk_pb, cache_dir=tmp_dir, env={**base_env, "FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS": "0"})
            self.assertIsNotNone(m_base)
            self.assertNotEqual(m_base, m_nd)
            self.assertNotEqual(m_base, m_pb)


class TestW3A2TriMulPostBias(unittest.TestCase):
    def setUp(self):
        from colabdesign.af.alphafold.model import modules

        self._orig_tm_call = modules.TriangleMultiplication.__call__
        self._orig_tm_flag = getattr(modules.TriangleMultiplication, "_fbc_cuda_tm_patched", None)

    def tearDown(self):
        from colabdesign.af.alphafold.model import modules

        modules.TriangleMultiplication.__call__ = self._orig_tm_call
        if self._orig_tm_flag is None:
            if hasattr(modules.TriangleMultiplication, "_fbc_cuda_tm_patched"):
                delattr(modules.TriangleMultiplication, "_fbc_cuda_tm_patched")
        else:
            modules.TriangleMultiplication._fbc_cuda_tm_patched = self._orig_tm_flag

    def test_trimul_post_bias_hlo_zero_pad_escape_hatch_and_vjp_parity(self):
        """Post-transpose bias removes [N*N, 4*C] pre-transpose broadcast+add, keeps 0 bwd pad(, and matches stock+pre-bias VJP."""
        from colabdesign.af.alphafold.model import modules, utils as af_utils

        n, c_in, c_mid = 16, 32, 24
        n2, four_c = n * n, 4 * c_mid

        for fuse_projection_weights in (True, False):
            for equation in ("ikc,jkc->ijc", "kjc,kic->ijc"):
                for dtype in (jnp.bfloat16, jnp.float16):
                    with self.subTest(fused=fuse_projection_weights, eq=equation, dtype=str(dtype)):
                        # Restore stock TriangleMultiplication to build reference
                        self.tearDown()

                        rng = np.random.default_rng(
                            500 + int(fuse_projection_weights) * 31
                            + (17 if equation.startswith("ikc") else 29)
                            + (0 if dtype == jnp.bfloat16 else 7)
                        )
                        # Strictly asymmetric pair input
                        x_np = rng.standard_normal((n, n, c_in)).astype(np.float32) * 0.25
                        x_np += np.linspace(-0.4, 0.4, n, dtype=np.float32)[:, None, None]
                        x_np -= np.linspace(-0.2, 0.5, n, dtype=np.float32)[None, :, None]
                        self.assertFalse(np.allclose(x_np, np.transpose(x_np, (1, 0, 2))))

                        mask_np = np.ones((n, n), dtype=np.float32)
                        if dtype == jnp.bfloat16:
                            mask_np[-3:, :] = 0.0
                            mask_np[:, -3:] = 0.0
                        else:
                            mask_np[-3:, 4:10] = 0.0
                            mask_np[4:10, -3:] = 0.0
                        mask_np[2, 5:8] = 0.0
                        cot_np = rng.standard_normal((n, n, c_in)).astype(np.float32) * 0.3

                        cfg = ml_collections.ConfigDict({
                            "equation": equation,
                            "fuse_projection_weights": fuse_projection_weights,
                            "num_intermediate_channel": c_mid,
                        })
                        gc = ml_collections.ConfigDict({"zero_init": False, "fbc_val_only": False})

                        def _fwd(act, mask):
                            if dtype == jnp.bfloat16:
                                with af_utils.bfloat16_context():
                                    return modules.TriangleMultiplication(cfg, gc)(act, mask)
                            return modules.TriangleMultiplication(cfg, gc)(act, mask)

                        x_j = jnp.asarray(x_np, dtype=dtype)
                        m_j = jnp.asarray(mask_np, dtype=dtype)
                        cot_j = jnp.asarray(cot_np, dtype=jnp.float32)

                        t_ref = hk.without_apply_rng(hk.transform(_fwd))
                        params = copy.deepcopy(t_ref.init(jax.random.PRNGKey(13), x_j, m_j))
                        # Distinct nonzero biases on every projection/gate linear
                        for mod_name, mod_params in params.items():
                            if "bias" in mod_params and any(
                                tok in mod_name
                                for tok in ("projection", "gate", "left_projection", "right_projection", "left_gate", "right_gate")
                            ):
                                b_arr = mod_params["bias"]
                                mod_params["bias"] = jnp.asarray(rng.standard_normal(b_arr.shape) * 0.35, dtype=b_arr.dtype)

                        def _loss(fn, a, p):
                            y = fn.apply(p, a, m_j)
                            return jnp.sum(y.astype(jnp.float32) * cot_j), y

                        (_, out_ref), (gx_ref, gp_ref) = jax.jit(
                            jax.value_and_grad(lambda a, p: _loss(t_ref, a, p), argnums=(0, 1), has_aux=True)
                        )(x_j, params)

                        # Enable CUDA TriMul PG4 patch (on CPU via require_cuda=False)
                        self.assertTrue(cuda_utils.enable_cuda_tri_mul(require_cuda=False))
                        t_fast = hk.without_apply_rng(hk.transform(_fwd))
                        dt_str = "bf16" if dtype == jnp.bfloat16 else "f16"

                        # 0. Gate C default policy ('val_aligned8'): design (fbc_val_only=False) MUST stay on stock pre-bias!
                        with patch.dict(os.environ, {}, clear=False):
                            os.environ.pop("FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS", None)
                            self.assertEqual(cuda_utils.cuda_trimul_post_bias_mode(), "val_aligned8")
                            self.assertFalse(cuda_utils.is_cuda_trimul_post_bias_enabled(validation_only=False, length=n))
                            self.assertTrue(cuda_utils.is_cuda_trimul_post_bias_enabled(validation_only=True, length=n))
                            self.assertFalse(cuda_utils.is_cuda_trimul_post_bias_enabled(validation_only=True, length=n + 1))
                            hlo_def_design = jax.jit(lambda a, p: t_fast.apply(p, a, m_j)).lower(x_j, params).as_text("hlo")
                            dot_def = _find_packed_pg4_dot_name(hlo_def_design, n2, four_c)
                            self.assertIsNotNone(dot_def)
                            self.assertIn(f"add({dot_def},", hlo_def_design)

                        # 1. Post-bias HLO (explicit 'all' or validation-only N%8==0): NO [N*N, 4*C] broadcast+add before reshape->transpose!
                        with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS": "all"}, clear=False):
                            self.assertTrue(cuda_utils.is_cuda_trimul_post_bias_enabled(validation_only=False, length=n))
                            hlo_post = jax.jit(lambda a, p: t_fast.apply(p, a, m_j)).lower(x_j, params).as_text("hlo")
                            dot_post = _find_packed_pg4_dot_name(hlo_post, n2, four_c)
                            self.assertIsNotNone(dot_post, f"Missing packed [{n2},{four_c}] dot in HLO:\n{hlo_post}")
                            self.assertNotIn(f"{dt_str}[{n2},{four_c}]" + "{1,0} broadcast(", hlo_post)
                            self.assertNotIn(f"add({dot_post},", hlo_post)
                            reshape_m = re.search(
                                rf"^\s*([\w.\-]+)\s*=\s*{dt_str}\[{n},{n},{four_c}\]\{{[^}}]+\}}\s+reshape\({re.escape(dot_post)}\)",
                                hlo_post,
                                re.MULTILINE,
                            )
                            self.assertIsNotNone(reshape_m, f"Expected direct reshape({dot_post}) in post-bias HLO")
                            transpose_m = re.search(
                                rf"^\s*[\w.\-]+\s*=\s*{dt_str}\[{four_c},{n},{n}\]\{{[^}}]+\}}\s+transpose\({re.escape(reshape_m.group(1))}\),\s*dimensions=\{{2,0,1\}}",
                                hlo_post,
                                re.MULTILINE,
                            )
                            self.assertIsNotNone(transpose_m, "Expected direct transpose((2,0,1)) after reshape")

                            grad_post_jit = jax.jit(
                                jax.value_and_grad(lambda a, p: _loss(t_fast, a, p), argnums=(0, 1), has_aux=True)
                            )
                            hlo_bwd_post = grad_post_jit.lower(x_j, params).as_text("hlo")
                            self.assertEqual(hlo_bwd_post.count("pad("), 0, "Unexpected pad( in post-bias TriMul bwd HLO")
                            (_, out_post), (gx_post, gp_post) = grad_post_jit(x_j, params)

                        # 2. Escape hatch FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS=0 restores pre-bias broadcast+add
                        with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS": "0"}, clear=False):
                            self.assertFalse(cuda_utils.is_cuda_trimul_post_bias_enabled())
                            hlo_pre = jax.jit(lambda a, p: t_fast.apply(p, a, m_j)).lower(x_j, params).as_text("hlo")
                            dot_pre = _find_packed_pg4_dot_name(hlo_pre, n2, four_c)
                            self.assertIsNotNone(dot_pre)
                            self.assertIn(f"{dt_str}[{n2},{four_c}]" + "{1,0} broadcast(", hlo_pre)
                            self.assertIn(f"add({dot_pre},", hlo_pre)
                            (_, out_pre), (gx_pre, gp_pre) = jax.jit(
                                jax.value_and_grad(lambda a, p: _loss(t_fast, a, p), argnums=(0, 1), has_aux=True)
                            )(x_j, params)

                        # 3. Numerical parity: post-bias matches BOTH stock and pre-bias PG4 on fwd + act VJP + param VJPs!
                        self.assertEqual(out_post.dtype, dtype)
                        self.assertEqual(out_pre.dtype, dtype)
                        self.assertTrue(bool(jnp.all(jnp.isfinite(out_post))))
                        self.assertTrue(bool(jnp.all(jnp.isfinite(gx_post))))

                        tol = 2.5e-2 if dtype == jnp.bfloat16 else 5e-3
                        max_diff = float(np.max(np.abs(np.asarray(out_post, np.float32) - np.asarray(out_ref, np.float32))))
                        self.assertLess(max_diff, tol, f"post-bias vs stock max_diff={max_diff:.4e}")
                        self.assertGreater(_cos_sim(gx_post, gx_ref), 0.999)
                        self.assertGreater(_cos_sim(gx_post, gx_pre), 0.9999)
                        np.testing.assert_allclose(
                            np.asarray(out_post, np.float32),
                            np.asarray(out_pre, np.float32),
                            rtol=1e-2 if dtype == jnp.bfloat16 else 1e-3,
                            atol=1e-2 if dtype == jnp.bfloat16 else 1e-3,
                        )

                        ref_leaves = jax.tree_util.tree_leaves(gp_ref)
                        post_leaves = jax.tree_util.tree_leaves(gp_post)
                        pre_leaves = jax.tree_util.tree_leaves(gp_pre)
                        self.assertEqual(len(ref_leaves), len(post_leaves))
                        self.assertEqual(len(ref_leaves), len(pre_leaves))
                        pre_cos_floor = 0.999 if dtype == jnp.bfloat16 else 0.9995
                        for rl, pl, prel in zip(ref_leaves, post_leaves, pre_leaves):
                            self.assertTrue(bool(jnp.all(jnp.isfinite(pl))))
                            self.assertGreater(_cos_sim(pl, rl), 0.998)
                            self.assertGreater(_cos_sim(pl, prel), pre_cos_floor)


if __name__ == "__main__":
    unittest.main()
