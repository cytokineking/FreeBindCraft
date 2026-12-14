"""Unit, edge-case, Jaxpr, and real-AF2-weight parity tests for functions/af2_graph_patches.py.

Tests the two retained shared pure-JAX AF2 graph patches individually and combined:
  1. Shared shallow-MSA bilinear `OuterProductMean` (`FREEBINDCRAFT_FAST_OPM`, default max_nseq=8)
  2. Static-only zero-mask `extra_msa_stack` fast path (`FREEBINDCRAFT_EXTRA_MSA_SKIP`, zero `hk.cond`)
"""
from __future__ import annotations

import ast
import copy
import os
from pathlib import Path
import unittest
from unittest.mock import patch

import jax
import jax.numpy as jnp
import numpy as np

from functions import af2_graph_patches as gp
from functions import cuda_utils, metal_utils

ROOT = Path(__file__).resolve().parents[1]


def _resolve_af2_params_dir() -> Path | None:
    for cand in (
        os.environ.get("AF2_PARAMS_DIR"),
        ROOT / "params",
        ROOT.parent.parent / "params",
    ):
        if not cand:
            continue
        p = Path(cand)
        for base in (p, p / "params"):
            if (
                (base / "params_model_1_multimer_v3.npz").is_file()
                and (base / "params_model_1_ptm.npz").is_file()
                and (base / "params_model_3_ptm.npz").is_file()
            ):
                return p
    return None


PARAMS_DIR = _resolve_af2_params_dir()
HAS_REAL_AF2_PARAMS = PARAMS_DIR is not None


def _cos_sim(a, b) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    denom = np.linalg.norm(af) * np.linalg.norm(bf)
    if denom == 0.0:
        return 1.0 if np.allclose(af, bf) else 0.0
    return float(np.dot(af, bf) / denom)


def _max_abs(a, b) -> float:
    return float(np.max(np.abs(np.asarray(a, dtype=np.float64) - np.asarray(b, dtype=np.float64))))


def _param_schema(params) -> dict[str, dict[str, tuple[tuple[int, ...], str]]]:
    return {
        scope: {name: (tuple(arr.shape), str(arr.dtype)) for name, arr in sub.items()}
        for scope, sub in params.items()
    }


def _randomize_zero_leaves(params, seed: int = 99):
    leaves, treedef = jax.tree_util.tree_flatten(params)
    keys = jax.random.split(jax.random.PRNGKey(seed), len(leaves))
    out = []
    for leaf, key in zip(leaves, keys):
        if float(jnp.linalg.norm(leaf.astype(jnp.float32))) == 0.0:
            out.append(jax.random.normal(key, leaf.shape, leaf.dtype) * 0.08)
        else:
            out.append(leaf)
    return jax.tree_util.tree_unflatten(treedef, out)


def _collect_jaxpr_primitives(jaxpr_obj) -> list[str]:
    """Recursively collect every JAX primitive name across a ClosedJaxpr/Jaxpr and all sub-jaxprs."""
    jaxpr = getattr(jaxpr_obj, "jaxpr", jaxpr_obj)
    prims: list[str] = []

    def _visit(val):
        if hasattr(val, "jaxpr") and hasattr(val.jaxpr, "eqns"):
            prims.extend(_collect_jaxpr_primitives(val.jaxpr))
        elif hasattr(val, "eqns"):
            prims.extend(_collect_jaxpr_primitives(val))
        elif isinstance(val, (tuple, list)):
            for item in val:
                _visit(item)

    for eqn in jaxpr.eqns:
        prims.append(eqn.primitive.name)
        for v in eqn.params.values():
            _visit(v)
    return prims


def _make_synthetic_af2_batch(
    L: int,
    *,
    multimer: bool,
    with_template: bool,
    extra_msa_nonzero: bool = False,
    use_dropout: bool = True,
    seed: int = 123,
):
    from colabdesign.af.alphafold.common import residue_constants
    from colabdesign.af.prep import get_multi_id, prep_input_features

    rng = np.random.default_rng(seed)
    inputs = prep_input_features(L=L, N=1, T=1, eN=1)
    aatype = rng.integers(0, 20, size=(L,), dtype=np.int32)
    inputs["aatype"] = aatype
    inputs["target_feat"] = jax.nn.one_hot(aatype, 20).astype(np.float32)
    msa_oh = np.asarray(jax.nn.one_hot(aatype, 23), dtype=np.float32)
    msa_feat = np.zeros((1, L, 49), dtype=np.float32)
    msa_feat[0, :, :23] = msa_oh
    msa_feat[0, :, 25:48] = msa_oh
    inputs["msa_feat"] = msa_feat
    inputs["seq_mask"] = np.ones((L,), dtype=np.float32)
    inputs["seq_mask"][-1] = 0.0  # exercise masked tail residue
    inputs["msa_mask"] = np.ones((1, L), dtype=np.float32)
    inputs["msa_mask"][:, -1] = 0.0
    inputs["msa_row_mask"] = np.ones((1,), dtype=np.float32)

    if extra_msa_nonzero:
        inputs["extra_msa"] = rng.integers(0, 20, size=(1, L), dtype=np.int32)
        inputs["extra_msa_mask"] = np.ones((1, L), dtype=np.float32)
        inputs["extra_msa_mask"][:, -1] = 0.0
        inputs["extra_msa_row_mask"] = np.ones((1,), dtype=np.float32)

    a14_mask = np.asarray(residue_constants.restype_atom14_mask, dtype=np.float32)[aatype]
    a37_mask = np.asarray(residue_constants.restype_atom37_mask, dtype=np.float32)[aatype]
    a14_to_37 = np.asarray(residue_constants.restype_atom14_to_atom37, dtype=np.int32)[aatype]
    a37_to_14 = np.asarray(residue_constants.restype_atom37_to_atom14, dtype=np.int32)[aatype]
    inputs["atom14_atom_exists"] = a14_mask * inputs["seq_mask"][:, None]
    inputs["atom37_atom_exists"] = a37_mask * inputs["seq_mask"][:, None]
    inputs["residx_atom14_to_atom37"] = a14_to_37
    inputs["residx_atom37_to_atom14"] = a37_to_14

    if multimer:
        t_len = L // 2
        b_len = L - t_len
        inputs.update(get_multi_id([t_len, b_len]))
        inputs["residue_index"] = np.concatenate([np.arange(t_len), np.arange(b_len) + t_len + 50]).astype(np.int32)
    else:
        t_len = L // 2
        inputs.update(get_multi_id([L]))
        inputs["residue_index"] = np.arange(L, dtype=np.int32)

    if with_template:
        pos = np.zeros((1, L, 37, 3), dtype=np.float32)
        mask = np.zeros((1, L, 37), dtype=np.float32)
        for i in range(t_len):
            base = np.array([3.8 * i, 0.5 * np.sin(i), 0.5 * np.cos(i)], dtype=np.float32)
            pos[0, i, 0] = base + np.array([-1.2, 0.4, 0.0], dtype=np.float32)
            pos[0, i, 1] = base
            pos[0, i, 2] = base + np.array([1.2, 0.5, 0.2], dtype=np.float32)
            pos[0, i, 3] = base + np.array([0.0, -1.2, 0.6], dtype=np.float32)
            mask[0, i, :4] = 1.0
        inputs["template_aatype"] = np.zeros((1, L), dtype=np.int32)
        inputs["template_aatype"][0, :t_len] = aatype[:t_len]
        inputs["template_all_atom_positions"] = pos
        inputs["template_all_atom_mask"] = mask
        inputs["template_mask"] = np.ones((1,), dtype=np.float32)
        inputs["template_pseudo_beta"] = pos[:, :, 3, :]
        inputs["template_pseudo_beta_mask"] = mask[:, :, 3]

    inputs["mask_template_interchain"] = np.asarray(False)
    inputs["use_dropout"] = np.asarray(bool(use_dropout))
    inputs["prev"] = {
        "prev_msa_first_row": np.zeros((L, 256), dtype=np.float32),
        "prev_pair": np.zeros((L, L, 128), dtype=np.float32),
        "prev_pos": np.zeros((L, 37, 3), dtype=np.float32),
    }
    inputs["all_atom_positions"] = np.zeros((L, 37, 3), dtype=np.float32)
    return jax.tree_util.tree_map(jnp.asarray, inputs)


class Af2GraphPatchesUnitTests(unittest.TestCase):
    def setUp(self):
        self._snap = gp.snapshot_af2_graph_patch_state()

    def tearDown(self):
        gp.restore_af2_graph_patch_state(self._snap)
        metal_utils.clear_metal_cache()

    def test_pruned_loc_budget_lazy_imports_env_switches_and_no_unwanted_patches(self):
        src_path = ROOT / "functions" / "af2_graph_patches.py"
        lines = src_path.read_text(encoding="utf-8").splitlines()
        self.assertLessEqual(len(lines), 350, f"af2_graph_patches.py must stay <= 350 LOC (got {len(lines)})")

        tree = ast.parse("\n".join(lines))
        top_roots = set()
        for node in tree.body:
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top_roots.add(alias.name.split(".", 1)[0])
            elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
                top_roots.add(node.module.split(".", 1)[0])
        forbidden = {"haiku", "colabdesign", "torch", "triton", "cuequivariance_jax"}
        self.assertEqual(top_roots & forbidden, set())

        # Verify ripped-out APIs are completely absent
        for removed in (
            "enable_evoformer_checkpointing",
            "get_evoformer_keep_blocks",
            "evoformer_keep_blocks_context",
            "evoformer_force_remat_off_for_forward",
            "enable_col_attn_fast",
            "enable_sm_final_sidechain",
            "require_intermediate_sidechains",
        ):
            self.assertFalse(hasattr(gp, removed), f"removed symbol still exposed: {removed}")

        # Default fast_opm max_nseq must be 8 (v2.0.0 proven limit)
        self.assertEqual(gp._DEFAULT_FAST_OPM_MAX_NSEQ, 8)

        # Master kill switch disables everything
        with patch.dict(os.environ, {"FREEBINDCRAFT_AF2_GRAPH_PATCHES": "0"}, clear=False):
            self.assertEqual(gp.enable_af2_graph_patches(), {})

        # `--no-fast-kernels` sets both CUDA and Metal fast kernel env vars to '0'
        env_no_fk = {k: v for k, v in os.environ.items() if k != "FREEBINDCRAFT_AF2_GRAPH_PATCHES"}
        env_no_fk["FREEBINDCRAFT_CUDA_FAST_KERNELS"] = "0"
        env_no_fk["FREEBINDCRAFT_METAL_FAST_KERNELS"] = "0"
        with patch.dict(os.environ, env_no_fk, clear=True):
            self.assertEqual(gp.enable_af2_graph_patches(), {})

        # Explicit master=1 overrides --no-fast-kernels for standalone A/B benchmarking
        with patch.dict(
            os.environ,
            {
                "FREEBINDCRAFT_AF2_GRAPH_PATCHES": "1",
                "FREEBINDCRAFT_CUDA_FAST_KERNELS": "0",
                "FREEBINDCRAFT_METAL_FAST_KERNELS": "0",
                "FREEBINDCRAFT_EXTRA_MSA_SKIP": "1",
                "FREEBINDCRAFT_FAST_OPM": "0",
                "FREEBINDCRAFT_SKIP_DEAD_DROPOUT": "0",
            },
            clear=False,
        ):
            self.assertEqual(gp.enable_af2_graph_patches(), {"extra_msa_skip": True})

        gp.restore_af2_graph_patch_state(self._snap)

        # Full enable + idempotence check + prove EmbeddingsAndEvoformer / ColAttn / SM remain untouched!
        from colabdesign.af.alphafold.model import folding, folding_multimer, modules, modules_multimer

        orig_mono_evo = modules.EmbeddingsAndEvoformer.__call__
        orig_multi_evo = modules_multimer.EmbeddingsAndEvoformer.__call__
        orig_col_attn = modules.MSAColumnAttention.__call__
        orig_mono_sm = folding.StructureModule.__call__
        orig_multi_sm = folding_multimer.StructureModule.__call__
        orig_mono_ipa = folding.InvariantPointAttention.__call__
        orig_multi_ipa = folding_multimer.InvariantPointAttention.__call__

        with patch.dict(
            os.environ,
            {
                "FREEBINDCRAFT_AF2_GRAPH_PATCHES": "1",
                "FREEBINDCRAFT_EXTRA_MSA_SKIP": "1",
                "FREEBINDCRAFT_FAST_OPM": "1",
            },
            clear=False,
        ):
            os.environ.pop("FREEBINDCRAFT_FAST_OPM_MAX_NSEQ", None)
            first = gp.enable_af2_graph_patches()
            second = gp.enable_af2_graph_patches()
            self.assertEqual(first, second)
            self.assertEqual(first, {"skip_dead_dropout": True, "extra_msa_skip": True, "fast_opm": True})
            self.assertEqual(gp._FAST_OPM_MAX_NSEQ, 8)

        self.assertIs(modules.EmbeddingsAndEvoformer.__call__, orig_mono_evo)
        self.assertIs(modules_multimer.EmbeddingsAndEvoformer.__call__, orig_multi_evo)
        self.assertIs(modules.MSAColumnAttention.__call__, orig_col_attn)
        self.assertIs(folding.StructureModule.__call__, orig_mono_sm)
        self.assertIs(folding_multimer.StructureModule.__call__, orig_multi_sm)
        self.assertIs(folding.InvariantPointAttention.__call__, orig_mono_ipa)
        self.assertIs(folding_multimer.InvariantPointAttention.__call__, orig_multi_ipa)

    def test_extra_msa_skip_static_zero_cond_free_jaxpr_and_exact_fallback(self):
        import haiku as hk
        from colabdesign.af.alphafold.model import config, layer_stack, modules, prng

        L = 19  # odd length
        for opm_first in (True, False):
            for dtype in (jnp.float32, jnp.bfloat16):
                for opm_dropout in (0.0, 0.15):
                    gp.restore_af2_graph_patch_state(self._snap)
                    cfg = copy.deepcopy(config.model_config("model_1_multimer"))
                    gc = cfg.model.global_config
                    gc.bfloat16 = (dtype == jnp.bfloat16)
                    gc.subbatch_size = None
                    gc.use_remat = True
                    gc.zero_init = False
                    ec = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer)
                    ec.outer_product_mean.first = opm_first
                    ec.outer_product_mean.dropout_rate = opm_dropout
                    ec.outer_product_mean.num_outer_channel = 16
                    ec.triangle_multiplication_outgoing.num_intermediate_channel = 32
                    ec.triangle_multiplication_incoming.num_intermediate_channel = 32
                    ec.triangle_attention_starting_node.num_head = 2
                    ec.triangle_attention_ending_node.num_head = 2
                    ec.msa_row_attention_with_pair_bias.num_head = 2
                    ec.msa_column_attention.num_head = 2

                    msa0 = jax.random.normal(jax.random.PRNGKey(1), (1, L, 32), dtype) * 0.2
                    pair0 = jax.random.normal(jax.random.PRNGKey(2), (L, L, 32), dtype) * 0.2
                    pmask = jnp.ones((L, L), dtype).at[:, -2:].set(0.0).at[-2:, :].set(0.0)
                    emask_zero = jnp.zeros((1, L), dtype)
                    emask_mix = jnp.ones((1, L), dtype).at[:, -3:].set(0.0)
                    cot = jax.random.normal(jax.random.PRNGKey(3), (L, L, 32), jnp.float32)

                    def _stack_fn(m_in, p_in, em_in, use_do):
                        ctx = modules.utils.bfloat16_context() if gc.bfloat16 else gp.contextlib.nullcontext()
                        with ctx:
                            it = modules.EvoformerIteration(ec, gc, is_extra_msa=True, name="extra_msa_stack")
                            sk = prng.SafeKey(hk.next_rng_key())

                            def step(x):
                                act, s = x
                                s, sub = s.split()
                                out = it(act, {"msa": em_in, "pair": pmask}, use_dropout=use_do, safe_key=sub)
                                return out, s

                            step = hk.remat(step)
                            out, sk_end = layer_stack.layer_stack(2)(step)(({"msa": m_in, "pair": p_in}, sk))
                            post_hk_draw = jax.random.uniform(hk.next_rng_key(), (4,))
                            post_sk_draw = jax.random.uniform(sk_end.get(), (4,))
                            return out["pair"], post_hk_draw, post_sk_draw

                    prec_ctx = (
                        jax.default_matmul_precision("highest")
                        if dtype == jnp.float32
                        else gp.contextlib.nullcontext()
                    )
                    with prec_ctx:
                        t_ref = hk.transform(_stack_fn)
                        p_ref = _randomize_zero_leaves(
                            t_ref.init(jax.random.PRNGKey(10), msa0, pair0, emask_mix, True), seed=11,
                        )

                        def _eval_traced(t_mod, em_in, *, static_ctx: bool):
                            def _loss(m_in, p_in, em_arg):
                                y, hk_d, sk_d = t_mod.apply(p_ref, jax.random.PRNGKey(77), m_in, p_in, em_arg, True)
                                return jnp.sum(y.astype(jnp.float32) * cot), (y, hk_d, sk_d)

                            with gp.static_empty_extra_msa_context(static_ctx):
                                return jax.jit(
                                    jax.value_and_grad(_loss, argnums=(0, 1), has_aux=True)
                                )(msa0, pair0, em_in)

                        def _eval_concrete(t_mod, em_in, *, static_ctx: bool = False):
                            def _loss(m_in, p_in):
                                y, hk_d, sk_d = t_mod.apply(p_ref, jax.random.PRNGKey(77), m_in, p_in, em_in, True)
                                return jnp.sum(y.astype(jnp.float32) * cot), (y, hk_d, sk_d)

                            with gp.static_empty_extra_msa_context(static_ctx):
                                return jax.jit(
                                    jax.value_and_grad(_loss, argnums=(0, 1), has_aux=True)
                                )(msa0, pair0)

                        (v_z_ref, (y_z_ref, hk_z_ref, sk_z_ref)), (_, gp_z_ref) = _eval_traced(t_ref, emask_zero, static_ctx=False)
                        (v_m_ref, (y_m_ref, hk_m_ref, sk_m_ref)), (gm_m_ref, gp_m_ref) = _eval_traced(t_ref, emask_mix, static_ctx=False)

                        self.assertTrue(gp.enable_extra_msa_skip())
                        t_got = hk.transform(_stack_fn)
                        p_got = t_got.init(jax.random.PRNGKey(10), msa0, pair0, emask_zero, True)
                        self.assertEqual(_param_schema(p_got), _param_schema(p_ref))

                        # 1. Static empty path via static_empty_extra_msa_context(True) on traced mask
                        #    AND via concrete all-zero mask without context!
                        for mode_name, res in (
                            ("traced_static_ctx", _eval_traced(t_got, emask_zero, static_ctx=True)),
                            ("concrete_zero", _eval_concrete(t_got, emask_zero, static_ctx=False)),
                        ):
                            (v_z, (y_z, hk_z, sk_z)), (gm_z, gp_z) = res
                            np.testing.assert_array_equal(np.asarray(hk_z), np.asarray(hk_z_ref))
                            np.testing.assert_array_equal(np.asarray(sk_z), np.asarray(sk_z_ref))
                            # Extra-MSA activation is skipped -> zero VJP w.r.t. extra msa0!
                            np.testing.assert_array_equal(np.asarray(gm_z), np.zeros_like(np.asarray(gm_z)))
                            if dtype == jnp.float32:
                                self.assertLessEqual(_max_abs(y_z, y_z_ref), 1e-4, f"{mode_name} y_z diff")
                                self.assertGreater(_cos_sim(gp_z, gp_z_ref), 0.99995, f"{mode_name} gp_z cos")
                            else:
                                self.assertGreater(_cos_sim(y_z, y_z_ref), 0.99995, f"{mode_name} bf16 y_z cos")
                                self.assertGreater(_cos_sim(gp_z, gp_z_ref), 0.9999, f"{mode_name} bf16 gp_z cos")

                        # 2. Traced dynamic nonzero mask without static context -> exact stock fallback!
                        (v_m, (y_m, hk_m, sk_m)), (gm_m, gp_m) = _eval_traced(t_got, emask_mix, static_ctx=False)
                        np.testing.assert_array_equal(np.asarray(hk_m), np.asarray(hk_m_ref))
                        np.testing.assert_array_equal(np.asarray(sk_m), np.asarray(sk_m_ref))
                        np.testing.assert_array_equal(np.asarray(y_m), np.asarray(y_m_ref))
                        np.testing.assert_array_equal(np.asarray(gm_m), np.asarray(gm_m_ref))
                        np.testing.assert_array_equal(np.asarray(gp_m), np.asarray(gp_m_ref))

                        # 3. Concrete non-zero mask ALWAYS runs stock even if static_empty_extra_msa_context(True)!
                        (_, (y_mc, _, _)), (gm_mc, gp_mc) = _eval_concrete(t_got, emask_mix, static_ctx=True)
                        np.testing.assert_array_equal(np.asarray(y_mc), np.asarray(y_m_ref))
                        np.testing.assert_array_equal(np.asarray(gm_mc), np.asarray(gm_m_ref))
                        np.testing.assert_array_equal(np.asarray(gp_mc), np.asarray(gp_m_ref))

        # 4. Strict Jaxpr check: ZERO `cond` primitives in static skip AND in dynamic fallback,
        #    and strictly fewer `dot_general` ops when static skip is active!
        stock_jaxpr = jax.make_jaxpr(
            lambda m, p, em: t_ref.apply(p_ref, jax.random.PRNGKey(77), m, p, em, True)[0]
        )(msa0, pair0, emask_zero)
        stock_prims = _collect_jaxpr_primitives(stock_jaxpr)
        self.assertNotIn("cond", stock_prims)

        with gp.static_empty_extra_msa_context(True):
            skip_traced_jaxpr = jax.make_jaxpr(
                lambda m, p, em: t_got.apply(p_ref, jax.random.PRNGKey(77), m, p, em, True)[0]
            )(msa0, pair0, emask_zero)
        skip_traced_prims = _collect_jaxpr_primitives(skip_traced_jaxpr)
        self.assertNotIn("cond", skip_traced_prims, "static extra_msa_skip must emit ZERO lax.cond primitives")
        self.assertLess(
            skip_traced_prims.count("dot_general"),
            stock_prims.count("dot_general"),
            "static extra_msa_skip must eliminate extra-MSA dot_general ops from jaxpr",
        )

        # Concrete all-zero mask also emits ZERO cond and fewer dot_general ops
        skip_concrete_jaxpr = jax.make_jaxpr(
            lambda m, p: t_got.apply(p_ref, jax.random.PRNGKey(77), m, p, emask_zero, True)[0]
        )(msa0, pair0)
        skip_concrete_prims = _collect_jaxpr_primitives(skip_concrete_jaxpr)
        self.assertNotIn("cond", skip_concrete_prims)
        self.assertEqual(skip_concrete_prims.count("dot_general"), skip_traced_prims.count("dot_general"))

        # Dynamic fallback (context=False) emits ZERO cond and exact stock dot_general count
        fallback_jaxpr = jax.make_jaxpr(
            lambda m, p, em: t_got.apply(p_ref, jax.random.PRNGKey(77), m, p, em, True)[0]
        )(msa0, pair0, emask_mix)
        fallback_prims = _collect_jaxpr_primitives(fallback_jaxpr)
        self.assertNotIn("cond", fallback_prims)
        self.assertEqual(fallback_prims.count("dot_general"), stock_prims.count("dot_general"))

        # Runtime env kill switches disable skip even when patch is installed
        for env_off in ({"FREEBINDCRAFT_EXTRA_MSA_SKIP": "0"}, {"FREEBINDCRAFT_AF2_GRAPH_PATCHES": "0"}):
            with patch.dict(os.environ, env_off, clear=False), gp.static_empty_extra_msa_context(True):
                off_jaxpr = jax.make_jaxpr(
                    lambda m, p, em: t_got.apply(p_ref, jax.random.PRNGKey(77), m, p, em, True)[0]
                )(msa0, pair0, emask_zero)
                self.assertEqual(_collect_jaxpr_primitives(off_jaxpr).count("dot_general"), stock_prims.count("dot_general"))

        # 5. Verify zero-mask OPM bias term (`output_b / 1e-3`) is genuinely applied (not dropped!)
        gp.restore_af2_graph_patch_state(self._snap)
        cfg = copy.deepcopy(config.model_config("model_1_multimer"))
        gc = cfg.model.global_config
        gc.bfloat16 = False
        gc.zero_init = True
        ec = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer)
        ec.outer_product_mean.dropout_rate = 0.0
        ec.outer_product_mean.num_outer_channel = 8
        ec.triangle_multiplication_outgoing.num_intermediate_channel = 16
        ec.triangle_multiplication_incoming.num_intermediate_channel = 16
        ec.triangle_attention_starting_node.num_head = 2
        ec.triangle_attention_ending_node.num_head = 2
        ec.msa_row_attention_with_pair_bias.num_head = 2
        ec.msa_column_attention.num_head = 2
        msa1 = jnp.zeros((1, 5, 16), jnp.float32)
        pair1 = jnp.zeros((5, 5, 16), jnp.float32)
        em0 = jnp.zeros((1, 5), jnp.float32)
        pm1 = jnp.ones((5, 5), jnp.float32)

        def _one_block(m, p, em):
            return modules.EvoformerIteration(ec, gc, is_extra_msa=True, name="extra_msa_stack")(
                {"msa": m, "pair": p}, {"msa": em, "pair": pm1}, use_dropout=False,
            )["pair"]

        with jax.default_matmul_precision("highest"):
            t1 = hk.transform(_one_block)
            p1 = t1.init(jax.random.PRNGKey(0), msa1, pair1, em0)
            p1["extra_msa_stack/outer_product_mean"]["output_b"] = jnp.full((16,), 0.002, jnp.float32)
            y_stock_b = t1.apply(p1, jax.random.PRNGKey(1), msa1, pair1, em0)
            self.assertTrue(gp.enable_extra_msa_skip())
            y_fast_b = hk.transform(_one_block).apply(p1, jax.random.PRNGKey(1), msa1, pair1, em0)
            np.testing.assert_allclose(np.asarray(y_fast_b), 2.0, atol=1e-5)
            np.testing.assert_allclose(np.asarray(y_fast_b), np.asarray(y_stock_b), atol=1e-5)

    def test_fast_opm_default_max_nseq_8_bool_masks_zero_mask_and_delegation(self):
        import haiku as hk
        from colabdesign.af.alphafold.model import config, modules

        cfg = copy.deepcopy(config.model_config("model_1_multimer"))
        gc = cfg.model.global_config
        gc.subbatch_size = None
        gc.use_remat = False
        gc.zero_init = False
        opm_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.outer_product_mean)
        opm_cfg.num_outer_channel = 16

        n_res, c_m, c_z = 19, 32, 32
        for dtype in (jnp.float32, jnp.bfloat16):
            prec_ctx = (
                jax.default_matmul_precision("highest")
                if dtype == jnp.float32
                else gp.contextlib.nullcontext()
            )
            with prec_ctx:
                for s_len in (1, 2, 8, 9, 16):  # 1..8 fast path (default), 9 & 16 stock fallback
                    gp.restore_af2_graph_patch_state(self._snap)
                    gc.bfloat16 = (dtype == jnp.bfloat16)
                    act = jax.random.normal(jax.random.PRNGKey(30 + s_len), (s_len, n_res, c_m), dtype) * 0.2
                    mask = jnp.ones((s_len, n_res), jnp.float32).at[:, -2:].set(0.0)
                    if s_len >= 2:
                        mask = mask.at[1, :5].set(0.0)
                    cot = jax.random.normal(jax.random.PRNGKey(40), (n_res, n_res, c_z), jnp.float32)

                    def _run(xx, mm):
                        return modules.OuterProductMean(opm_cfg, gc, num_output_channel=c_z, name="opm")(xx, mm)

                    fn_ref = hk.without_apply_rng(hk.transform(_run))
                    params = _randomize_zero_leaves(fn_ref.init(jax.random.PRNGKey(31), act, mask), seed=32)

                    def _loss(fn, xx, mm):
                        y = fn.apply(params, xx, mm)
                        return jnp.sum(y.astype(jnp.float32) * cot), y

                    (vr, yr), gr = jax.value_and_grad(lambda x: _loss(fn_ref, x, mask), has_aux=True)(act)

                    with patch.dict(os.environ, {}, clear=False):
                        os.environ.pop("FREEBINDCRAFT_FAST_OPM_MAX_NSEQ", None)
                        self.assertTrue(gp.enable_fast_opm())
                    self.assertEqual(gp._FAST_OPM_MAX_NSEQ, 8)
                    fn_got = hk.without_apply_rng(hk.transform(_run))
                    (vg, yg), gg = jax.value_and_grad(lambda x: _loss(fn_got, x, mask), has_aux=True)(act)
                    self.assertEqual(yg.dtype, yr.dtype)
                    if dtype == jnp.float32:
                        self.assertLessEqual(_max_abs(yg, yr), 1e-4)
                        self.assertGreater(_cos_sim(gg, gr), 0.99995)
                    else:
                        self.assertGreater(_cos_sim(yg, yr), 0.9995)
                        self.assertGreater(_cos_sim(gg, gr), 0.9995)

                    # Bool mask parity (both fast path <=8 and fallback >8)
                    yb = fn_got.apply(params, act, mask > 0.5)
                    np.testing.assert_allclose(
                        np.asarray(yb, dtype=np.float32),
                        np.asarray(yg, dtype=np.float32),
                        rtol=1e-4,
                        atol=1e-4,
                    )

        # All-zero mask: finite output == output_b / 1e-3 and finite zero VJP!
        gp.restore_af2_graph_patch_state(self._snap)
        gc.bfloat16 = False
        act_z = jax.random.normal(jax.random.PRNGKey(50), (2, 7, c_m), jnp.float32)
        mask_z = jnp.zeros((2, 7), jnp.float32)
        self.assertTrue(gp.enable_fast_opm())
        with jax.default_matmul_precision("highest"):
            fn_z = hk.without_apply_rng(
                hk.transform(lambda x, m: modules.OuterProductMean(opm_cfg, gc, num_output_channel=c_z, name="opm")(x, m))
            )
            pz = _randomize_zero_leaves(fn_z.init(jax.random.PRNGKey(51), act_z, mask_z), seed=52)
            (vz, yz), gz = jax.value_and_grad(
                lambda x: (jnp.sum(fn_z.apply(pz, x, mask_z) ** 2), fn_z.apply(pz, x, mask_z)),
                has_aux=True,
            )(act_z)
            self.assertTrue(bool(jnp.all(jnp.isfinite(yz))))
            self.assertTrue(bool(jnp.all(jnp.isfinite(gz))))
            expected_yz = np.broadcast_to(np.asarray(pz["opm"]["output_b"]) / 1e-3, yz.shape)
            np.testing.assert_allclose(np.asarray(yz), expected_yz, rtol=1e-5, atol=1e-4)
            np.testing.assert_allclose(np.asarray(gz), 0.0, atol=1e-6)

        # Verify CUDA & Metal wrappers delegate cleanly
        gp.restore_af2_graph_patch_state(self._snap)
        self.assertTrue(cuda_utils.enable_cuda_fast_opm(max_nseq=6, require_cuda=False))
        self.assertEqual(gp._FAST_OPM_MAX_NSEQ, 6)
        self.assertTrue(metal_utils.enable_metal_fast_opm(max_nseq=8))
        self.assertEqual(gp._FAST_OPM_MAX_NSEQ, 8)


@unittest.skipUnless(HAS_REAL_AF2_PARAMS, f"requires real AF2 weights (AF2_PARAMS_DIR or {ROOT / 'params'})")
class Af2GraphPatchesRealWeightsParityTests(unittest.TestCase):
    """End-to-end forward + backward VJP parity on real pretrained AF2 multimer & monomer weights."""

    def setUp(self):
        self._snap = gp.snapshot_af2_graph_patch_state()

    def tearDown(self):
        gp.restore_af2_graph_patch_state(self._snap)
        metal_utils.clear_metal_cache()

    def _run_real_af2_model(
        self,
        model_name: str,
        *,
        multimer: bool,
        with_template: bool,
        extra_msa_nonzero: bool = False,
        L: int = 27,
        use_dropout: bool = True,
        bfloat16: bool = True,
    ):
        from colabdesign.af.alphafold.model import config, data, model

        cfg = copy.deepcopy(config.model_config("model_1_multimer" if multimer else model_name))
        cfg.model.num_recycle = 0
        cfg.model.global_config.bfloat16 = bfloat16
        cfg.model.global_config.subbatch_size = None
        cfg.model.global_config.use_remat = True
        cfg.model.global_config.use_dgram = False
        if not multimer and not with_template:
            cfg.model.embeddings_and_evoformer.template.enabled = False

        params = data.get_model_haiku_params(
            model_name=model_name, data_dir=str(PARAMS_DIR), fuse=True,
        )
        if not multimer and not with_template:
            params = {k: v for k, v in params.items() if "template" not in k}

        batch = _make_synthetic_af2_batch(
            L,
            multimer=multimer,
            with_template=with_template,
            extra_msa_nonzero=extra_msa_nonzero,
            use_dropout=use_dropout,
            seed=2026,
        )
        cot_a37 = jax.random.normal(jax.random.PRNGKey(301), (L, 37, 3), jnp.float32) * 0.1
        cot_dg = jax.random.normal(jax.random.PRNGKey(302), (L, L, 64), jnp.float32) * 0.01
        cot_pl = jax.random.normal(jax.random.PRNGKey(303), (L, 50), jnp.float32) * 0.05

        def _eval_once(*, static_empty_extra_msa: bool = False):
            runner = model.RunModel(cfg, return_representations=True, use_multimer=multimer)

            def _loss(tf_in, mf_in):
                feat = dict(batch, target_feat=tf_in, msa_feat=mf_in)
                feat["prev"] = dict(batch["prev"])
                out = runner.apply_fn(params, jax.random.PRNGKey(404), feat)
                a37 = out["structure_module"]["final_atom_positions"]
                dg = out["distogram"]["logits"]
                pl = out["predicted_lddt"]["logits"]
                pae = out["predicted_aligned_error"]["logits"]
                loss = (
                    jnp.sum(a37.astype(jnp.float32) * cot_a37)
                    + jnp.sum(dg.astype(jnp.float32) * cot_dg)
                    + jnp.sum(pl.astype(jnp.float32) * cot_pl)
                    + 0.001 * jnp.sum(pae.astype(jnp.float32) ** 2)
                )
                return loss, {
                    "a37": a37,
                    "dg": dg,
                    "pl": pl,
                    "pae": pae,
                    "prev_pair": out["prev"]["prev_pair"],
                    "prev_msa": out["prev"]["prev_msa_first_row"],
                }

            prec_ctx = (
                jax.default_matmul_precision("highest")
                if not bfloat16
                else gp.contextlib.nullcontext()
            )
            with prec_ctx, gp.static_empty_extra_msa_context(static_empty_extra_msa):
                return jax.jit(
                    jax.value_and_grad(_loss, argnums=(0, 1), has_aux=True)
                )(batch["target_feat"], batch["msa_feat"])

        return _eval_once

    def test_real_multimer_v3_pruned_patches_fp32_bf16_and_nonzero_fallback(self):
        # 1. FP32 exact parity (true 23-bit FP32 via default_matmul_precision="highest")
        eval_fp32 = self._run_real_af2_model(
            "model_1_multimer_v3",
            multimer=True,
            with_template=True,
            extra_msa_nonzero=False,
            L=27,
            bfloat16=False,
        )
        (v_ref32, aux_ref32), (gt_ref32, gm_ref32) = eval_fp32(static_empty_extra_msa=False)

        fp32_arms = [
            ("extra_msa_skip", lambda: gp.enable_extra_msa_skip(), True),
            ("fast_opm", lambda: gp.enable_fast_opm(), False),
            ("combined", lambda: (gp.enable_extra_msa_skip(), gp.enable_fast_opm()), True),
        ]
        for arm_name, enabler, use_static in fp32_arms:
            with self.subTest(precision="fp32", arm=arm_name):
                gp.restore_af2_graph_patch_state(self._snap)
                enabler()
                (v_got, aux_got), (gt_got, gm_got) = eval_fp32(static_empty_extra_msa=use_static)
                self.assertTrue(bool(jnp.isfinite(v_got)))
                a37_diff = _max_abs(aux_got["a37"], aux_ref32["a37"])
                dg_diff = _max_abs(aux_got["dg"], aux_ref32["dg"])
                gt_cos = _cos_sim(gt_got, gt_ref32)
                gm_cos = _cos_sim(gm_got, gm_ref32)
                self.assertLessEqual(a37_diff, 5e-3, f"fp32 {arm_name} a37_diff={a37_diff}")
                self.assertLessEqual(dg_diff, 5e-3, f"fp32 {arm_name} dg_diff={dg_diff}")
                self.assertGreater(gt_cos, 0.9999, f"fp32 {arm_name} gt_cos={gt_cos}")
                self.assertGreater(gm_cos, 0.9999, f"fp32 {arm_name} gm_cos={gm_cos}")

        # 2. BF16 parity on real model_1_multimer_v3 (production precision):
        #    - On deterministic Metal/CPU, `extra_msa_skip` alone matches stock BF16 at
        #      a37_diff <= 1e-3 & grad_cos > 0.9995, and `combined` matches `fast_opm` at
        #      a37_diff <= 1e-3 & grad_cos > 0.9999.
        #    - On XLA:GPU/CUDA (where independent BF16 compiles on unstructured random L=27
        #      inputs pick different autotuner tactics and can shift coordinates by ~10 A even
        #      in Stock-vs-Stock), and for `fast_opm` (which reorders the bilinear BF16
        #      contraction over 48 blocks), verify against the true FP32 `highest` oracle
        #      relative floor (>= stock_bf16_vs_fp32 - 0.005).
        gp.restore_af2_graph_patch_state(self._snap)
        eval_bf16 = self._run_real_af2_model(
            "model_1_multimer_v3",
            multimer=True,
            with_template=True,
            extra_msa_nonzero=False,
            L=27,
            bfloat16=True,
        )
        (v_ref16, aux_ref16), (gt_ref16, gm_ref16) = eval_bf16(static_empty_extra_msa=False)
        stock_bf16_vs_fp32_gt = _cos_sim(gt_ref16, gt_ref32)
        stock_bf16_vs_fp32_gm = _cos_sim(gm_ref16, gm_ref32)

        bf16_results = {}
        for arm_name, enabler, use_static in (
            ("extra_msa_skip", lambda: gp.enable_extra_msa_skip(), True),
            ("fast_opm", lambda: gp.enable_fast_opm(), False),
            ("combined", lambda: (gp.enable_extra_msa_skip(), gp.enable_fast_opm()), True),
        ):
            with self.subTest(precision="bf16", arm=arm_name):
                gp.restore_af2_graph_patch_state(self._snap)
                enabler()
                (v_got, aux_got), (gt_got, gm_got) = eval_bf16(static_empty_extra_msa=use_static)
                self.assertTrue(bool(jnp.isfinite(v_got)))
                bf16_results[arm_name] = (aux_got, gt_got, gm_got)
                if arm_name == "extra_msa_skip" and jax.default_backend() not in ("gpu", "cuda"):
                    a37_diff = _max_abs(aux_got["a37"], aux_ref16["a37"])
                    dg_diff = _max_abs(aux_got["dg"], aux_ref16["dg"])
                    gt_cos = _cos_sim(gt_got, gt_ref16)
                    gm_cos = _cos_sim(gm_got, gm_ref16)
                    self.assertLessEqual(a37_diff, 1e-3, f"bf16 {arm_name} a37_diff={a37_diff}")
                    self.assertLessEqual(dg_diff, 1e-3, f"bf16 {arm_name} dg_diff={dg_diff}")
                    self.assertGreater(gt_cos, 0.9995, f"bf16 {arm_name} gt_cos={gt_cos}")
                    self.assertGreater(gm_cos, 0.9995, f"bf16 {arm_name} gm_cos={gm_cos}")
                else:
                    gt_vs_32 = _cos_sim(gt_got, gt_ref32)
                    gm_vs_32 = _cos_sim(gm_got, gm_ref32)
                    self.assertGreaterEqual(
                        gt_vs_32,
                        stock_bf16_vs_fp32_gt - 0.005,
                        f"bf16 {arm_name} gt_vs_fp32={gt_vs_32} < stock {stock_bf16_vs_fp32_gt} - 0.005",
                    )
                    self.assertGreaterEqual(
                        gm_vs_32,
                        stock_bf16_vs_fp32_gm - 0.005,
                        f"bf16 {arm_name} gm_vs_fp32={gm_vs_32} < stock {stock_bf16_vs_fp32_gm} - 0.005",
                    )

        # Static extra_msa_skip stacked on fast_opm must preserve exact BF16 outputs & gradients
        # on deterministic Metal/CPU, and satisfy the FP32-oracle relative floor on CUDA.
        aux_opm, gt_opm, gm_opm = bf16_results["fast_opm"]
        aux_comb, gt_comb, gm_comb = bf16_results["combined"]
        if jax.default_backend() in ("gpu", "cuda"):
            gt_vs_32 = _cos_sim(gt_comb, gt_ref32)
            gm_vs_32 = _cos_sim(gm_comb, gm_ref32)
            self.assertGreaterEqual(
                gt_vs_32,
                stock_bf16_vs_fp32_gt - 0.005,
                f"bf16 combined gt_vs_fp32={gt_vs_32} < stock {stock_bf16_vs_fp32_gt} - 0.005",
            )
            self.assertGreaterEqual(
                gm_vs_32,
                stock_bf16_vs_fp32_gm - 0.005,
                f"bf16 combined gm_vs_fp32={gm_vs_32} < stock {stock_bf16_vs_fp32_gm} - 0.005",
            )
        else:
            self.assertLessEqual(_max_abs(aux_comb["a37"], aux_opm["a37"]), 1e-3)
            self.assertGreater(_cos_sim(gt_comb, gt_opm), 0.9999)
            self.assertGreater(_cos_sim(gm_comb, gm_opm), 0.9999)

        # 3. Nonzero extra_msa_mask fallback on real multimer_v3 (FP32 exact check)
        gp.restore_af2_graph_patch_state(self._snap)
        eval_nz = self._run_real_af2_model(
            "model_1_multimer_v3",
            multimer=True,
            with_template=True,
            extra_msa_nonzero=True,
            L=27,
            bfloat16=False,
        )
        (v_nz_ref, aux_nz_ref), (gt_nz_ref, gm_nz_ref) = eval_nz(static_empty_extra_msa=False)
        gp.enable_extra_msa_skip()
        gp.enable_fast_opm()
        (v_nz_got, aux_nz_got), (gt_nz_got, gm_nz_got) = eval_nz(static_empty_extra_msa=False)
        self.assertLessEqual(_max_abs(aux_nz_got["a37"], aux_nz_ref["a37"]), 5e-3)
        self.assertGreater(_cos_sim(gt_nz_got, gt_nz_ref), 0.9999)
        self.assertGreater(_cos_sim(gm_nz_got, gm_nz_ref), 0.9999)

    def test_real_monomer_ptm_s1_and_s2_template_pruned_patches(self):
        for model_name, with_tmpl in (("model_1_ptm", True), ("model_3_ptm", False)):
            gt_ref32 = gm_ref32 = None
            with self.subTest(model=model_name, with_template=with_tmpl, precision="fp32"):
                gp.restore_af2_graph_patch_state(self._snap)
                eval_fp32 = self._run_real_af2_model(
                    model_name,
                    multimer=False,
                    with_template=with_tmpl,
                    extra_msa_nonzero=False,
                    L=27,
                    bfloat16=False,
                )
                (v_ref32, aux_ref32), (gt_ref32, gm_ref32) = eval_fp32(static_empty_extra_msa=False)

                gp.enable_extra_msa_skip()
                gp.enable_fast_opm()
                (v_got, aux_got), (gt_got, gm_got) = eval_fp32(static_empty_extra_msa=True)

                self.assertLessEqual(_max_abs(aux_got["a37"], aux_ref32["a37"]), 1e-2)
                self.assertLessEqual(_max_abs(aux_got["dg"], aux_ref32["dg"]), 5e-3)
                self.assertGreater(_cos_sim(gt_got, gt_ref32), 0.9999)
                self.assertGreater(_cos_sim(gm_got, gm_ref32), 0.9999)

            with self.subTest(model=model_name, with_template=with_tmpl, precision="bf16"):
                gp.restore_af2_graph_patch_state(self._snap)
                eval_bf16 = self._run_real_af2_model(
                    model_name,
                    multimer=False,
                    with_template=with_tmpl,
                    extra_msa_nonzero=False,
                    L=27,
                    bfloat16=True,
                )
                (v_ref16, aux_ref16), (gt_ref16, gm_ref16) = eval_bf16(static_empty_extra_msa=False)

                gp.enable_extra_msa_skip()
                (v_got16, aux_got16), (gt_got16, gm_got16) = eval_bf16(static_empty_extra_msa=True)
                self.assertTrue(bool(jnp.isfinite(v_got16)))
                if jax.default_backend() in ("gpu", "cuda"):
                    stock_bf16_vs_fp32_gt = _cos_sim(gt_ref16, gt_ref32)
                    stock_bf16_vs_fp32_gm = _cos_sim(gm_ref16, gm_ref32)
                    gt_vs_32 = _cos_sim(gt_got16, gt_ref32)
                    gm_vs_32 = _cos_sim(gm_got16, gm_ref32)
                    self.assertGreaterEqual(
                        gt_vs_32,
                        stock_bf16_vs_fp32_gt - 0.005,
                        f"bf16 {model_name} gt_vs_fp32={gt_vs_32} < stock {stock_bf16_vs_fp32_gt} - 0.005",
                    )
                    self.assertGreaterEqual(
                        gm_vs_32,
                        stock_bf16_vs_fp32_gm - 0.005,
                        f"bf16 {model_name} gm_vs_fp32={gm_vs_32} < stock {stock_bf16_vs_fp32_gm} - 0.005",
                    )
                else:
                    self.assertLessEqual(_max_abs(aux_got16["a37"], aux_ref16["a37"]), 1e-2)
                    self.assertGreater(_cos_sim(gt_got16, gt_ref16), 0.9995)
                    self.assertGreater(_cos_sim(gm_got16, gm_ref16), 0.9995)


if __name__ == "__main__":
    unittest.main()
