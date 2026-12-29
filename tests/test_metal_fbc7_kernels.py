# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

from __future__ import annotations

from pathlib import Path
import copy
import os
import sys
import unittest
from unittest.mock import patch
import haiku as hk
import jax
import jax.numpy as jnp
import numpy as np

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from colabdesign.af.alphafold.model import common_modules, config, modules, modules_multimer
from functions import af2_graph_patches, metal_utils
from colabdesign.af.alphafold.model import common_modules, modules
from functions.metal_utils import enable_metal_alignment
from colabdesign.shared import protein

def _cos_sim(a, b) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    denom = float(np.linalg.norm(af) * np.linalg.norm(bf))
    if denom == 0.0:
        return 1.0 if np.allclose(af, bf) else 0.0
    return float(np.dot(af, bf) / denom)

def _random_params_like(params, seed: int = 100, scale: float = 0.08):
    leaves, treedef = jax.tree_util.tree_flatten(params)
    new_leaves = [
        jax.random.normal(jax.random.PRNGKey(seed + i), leaf.shape, leaf.dtype) * scale
        for i, leaf in enumerate(leaves)
    ]
    return jax.tree_util.tree_unflatten(treedef, new_leaves)

def _clean_metal_env(extra: dict | None = None) -> dict:
    env = {
        k: v
        for k, v in os.environ.items()
        if not k.startswith((
            "FREEBINDCRAFT_METAL_",
            "FREEBINDCRAFT_EXTRA_MSA_SKIP",
            "FREEBINDCRAFT_AF2_GRAPH_PATCHES",
            "FREEBINDCRAFT_SKIP_DEAD_DROPOUT",
            "METALJAX_FORCE_SIMDGROUP_FLASH",
            "METALJAX_SIMDGROUP_FLASH_DTYPE",
            "METALJAX_FLASH_",
            "METALJAX_TRIMUL_",
            "METALJAX_HAIKU_LN_",
            "MLX_METAL_GPU_ARCH",
        ))
    }
    # Never hit or pollute ~/.cache/freebindcraft/metal_selftest during unit tests.
    env["FREEBINDCRAFT_METAL_NO_SELFTEST_CACHE"] = "1"
    if extra:
        env.update(extra)
    return env

def _ref_flash_attn(q, k, v, m, b):
    logits = jnp.clip(
        jnp.einsum("...qhc,...khc->...hqk", q.astype(jnp.float32), k.astype(jnp.float32))
        + jnp.expand_dims(b.astype(jnp.float32), axis=-4)
        + m.astype(jnp.float32),
        -1e8,
        1e8,
    )
    w = jax.nn.softmax(logits, axis=-1)
    return jnp.einsum("...hqk,...khc->...qhc", w, v.astype(jnp.float32)).astype(q.dtype)

def _ref_flash_qkvg(qkvg, gb, m, b):
    q, k, v, g = qkvg[..., 0, :, :], qkvg[..., 1, :, :], qkvg[..., 2, :, :], qkvg[..., 3, :, :]
    ao = _ref_flash_attn(q, k, v, m, b)
    gbf = gb.astype(jnp.float32)
    if gbf.ndim == g.ndim - 2:
        gbf = gbf[..., None, None, :, :]
    return (ao.astype(jnp.float32) * jax.nn.sigmoid(g.astype(jnp.float32) + gbf)).astype(qkvg.dtype)

def _ref_ln(x, scale, offset, eps):
    xf = x.astype(jnp.float32)
    sf = scale.astype(jnp.float32)
    of = offset.astype(jnp.float32)
    ef = eps.astype(jnp.float32)
    while sf.ndim > 1 and sf.ndim < xf.ndim:
        sf = jnp.expand_dims(sf, axis=-2)
    while of.ndim > 1 and of.ndim < xf.ndim:
        of = jnp.expand_dims(of, axis=-2)
    while ef.ndim > 1 and ef.ndim < xf.ndim:
        ef = jnp.expand_dims(ef, axis=-2)
    mean = jnp.mean(xf, axis=-1, keepdims=True)
    var = jnp.var(xf, axis=-1, keepdims=True)
    rstd = jax.lax.rsqrt(var + ef)
    y = ((xf - mean) * rstd * sf + of).astype(x.dtype)
    stats = jnp.concatenate([mean, rstd], axis=-1).astype(jnp.float32)
    return y, stats

def _ref_tri_mul_pg4(pg, bias, mask, *, incoming: bool):
    n = pg.shape[-3]
    c = pg.shape[-1] // 4
    bf = bias.astype(jnp.float32)
    if bf.ndim == pg.ndim - 2:
        bf = bf[..., None, None, :]
    pgf = pg.astype(jnp.float32) + bf
    lp, rp, lg, rg = jnp.split(pgf, 4, axis=-1)
    mf = mask.astype(jnp.float32)
    if mf.ndim == pg.ndim - 1:
        mf = mf[..., None]
    a = lp * jax.nn.sigmoid(lg) * mf
    b = rp * jax.nn.sigmoid(rg) * mf
    eq = "...kjc,...kic->...ijc" if incoming else "...ikc,...jkc->...ijc"
    y = jnp.einsum(eq, a, b).astype(jnp.bfloat16)
    at = jnp.swapaxes(jnp.swapaxes(a, -1, -2), -2, -3).astype(jnp.bfloat16)  # [..., C, N, N]
    bt = jnp.swapaxes(jnp.swapaxes(b, -1, -2), -2, -3).astype(jnp.bfloat16)
    assert y.shape[-3:] == (n, n, c)
    return y, at, bt

def _ref_tri_mul_pg4_ln(pg, bias, mask, ln_scale, ln_offset, eps, *, incoming: bool):
    y, at, bt = _ref_tri_mul_pg4(pg, bias, mask, incoming=incoming)
    y_ln, stats = _ref_ln(y, ln_scale, ln_offset, eps)
    yt = jnp.swapaxes(jnp.swapaxes(y, -1, -2), -2, -3).astype(jnp.bfloat16)
    return y_ln, at, bt, yt, stats

def _ref_pair_trans(x, w1, b1, w2, b2):
    xf = x.astype(jnp.float32)
    pre = jnp.matmul(xf, w1.astype(jnp.float32)) + b1.astype(jnp.float32)
    active = pre > 0
    h = jnp.where(active, pre, 0.0)
    out = (jnp.matmul(h, w2.astype(jnp.float32)) + b2.astype(jnp.float32)).astype(x.dtype)
    return out, active

def _ref_drop_mask(shape, rng_key, drop_rate, bcast_mode: int):
    dr = jnp.reshape(drop_rate.astype(jnp.float32), ())
    mshape = list(shape)
    if bcast_mode == 1:
        mshape[-2] = 1
    elif bcast_mode == 2:
        mshape[-3] = 1
    keep_prob = 1.0 - dr
    key = jax.random.wrap_key_data(rng_key) if rng_key.ndim == 1 else jax.vmap(jax.random.wrap_key_data)(rng_key)
    if rng_key.ndim == 1:
        keep = jax.random.bernoulli(key, keep_prob, tuple(mshape)).astype(jnp.float32)
    else:
        keep = jax.vmap(lambda k: jax.random.bernoulli(k, keep_prob, tuple(mshape[1:])))(key).astype(jnp.float32)
    return keep / keep_prob

def _snapshot_patched_state():
    return {
        "graph": af2_graph_patches.snapshot_af2_graph_patch_state(),
        "caps": metal_utils._PLUGIN_FBC_CAPS,
        "selftest_ok": metal_utils._NAX_SELFTEST_OK,
        "selftest_cache": dict(metal_utils._METAL_FLASH_SELFTEST_CACHE),
        "classes": [
            (common_modules.LayerNorm, common_modules.LayerNorm.__call__, "_fbc_ln_patched"),
            (modules.Attention, modules.Attention.__call__, "_fbc_flash_patched"),
            (modules.TriangleMultiplication, modules.TriangleMultiplication.__call__, "_fbc_tm_patched"),
            (modules.TriangleAttention, modules.TriangleAttention.__call__, "_fbc_evo_post_patched"),
            (modules.Transition, modules.Transition.__call__, "_fbc_trans_patched"),
            (modules.EvoformerIteration, modules.EvoformerIteration.__call__, "_fbc_evo_post_patched"),
            (modules_multimer.TemplateEmbeddingIteration, modules_multimer.TemplateEmbeddingIteration.__call__, "_fbc_evo_post_patched"),
        ],
    }

def _restore_patched_state(snap):
    for cls, orig_fn, flag in snap["classes"]:
        cls.__call__ = orig_fn
        if hasattr(cls, flag):
            delattr(cls, flag)
    af2_graph_patches.restore_af2_graph_patch_state(snap["graph"])
    metal_utils._PLUGIN_FBC_CAPS = snap["caps"]
    metal_utils._NAX_SELFTEST_OK = snap["selftest_ok"]
    metal_utils._METAL_FLASH_SELFTEST_CACHE.clear()
    metal_utils._METAL_FLASH_SELFTEST_CACHE.update(snap["selftest_cache"])

def _ref_flash_tri_attn(q, k, v, mask, nonbatched_bias):
    """Exact pure-JAX equivalent of metaljax_flash_tri_attn_{fwd,bwd}."""
    logits = jnp.clip(
        jnp.einsum("bqhc,bkhc->bhqk", q.astype(jnp.float32), k.astype(jnp.float32))
        + nonbatched_bias.astype(jnp.float32)[None, ...]
        + mask.astype(jnp.float32),
        -1e8,
        1e8,
    )
    weights = jax.nn.softmax(logits, axis=-1)
    out = jnp.einsum("bhqk,bkhc->bqhc", weights, v.astype(jnp.float32))
    return out.astype(q.dtype)

def _ref_flash_tri_attn_qkvg(qkvg, gb, mask, nonbatched_bias):
    """Exact pure-JAX equivalent of metaljax_flash_tri_attn_qkvg_{fwd,bwd}."""
    q, k, v, g = qkvg[:, :, 0], qkvg[:, :, 1], qkvg[:, :, 2], qkvg[:, :, 3]
    attn_out = _ref_flash_tri_attn(q, k, v, mask, nonbatched_bias)
    gate = jax.nn.sigmoid(g.astype(jnp.float32) + gb.astype(jnp.float32))
    return (attn_out.astype(jnp.float32) * gate).astype(qkvg.dtype)

def _make_fake_flash_ffi(*, corrupt_kind: str | None = None):
    """Pure-JAX drop-in for `jax.ffi.ffi_call` implementing all 4 Metal Flash FFI targets."""

    def _sep_fwd_math(q, k, v, m, b):
        logits = jnp.clip(
            jnp.einsum("bqhc,bkhc->bhqk", q.astype(jnp.float32), k.astype(jnp.float32))
            + b.astype(jnp.float32)[None, ...]
            + m.astype(jnp.float32),
            -1e8,
            1e8,
        )
        mx = jnp.max(logits, axis=-1, keepdims=True)
        ex = jnp.exp(logits - mx)
        sm = jnp.sum(ex, axis=-1, keepdims=True)
        y = jnp.einsum("bhqk,bkhc->bqhc", ex / sm, v.astype(jnp.float32)).astype(q.dtype)
        l_stat = jnp.concatenate([mx, 1.0 / sm], axis=-1).astype(jnp.float32)
        return y, l_stat

    def _sep_bwd_math(q, k, v, y, l_stat, g_out, m, b):
        del y, l_stat
        _, vjp_fn = jax.vjp(
            lambda qq, kk, vv, bb: _ref_flash_tri_attn(qq, kk, vv, m, bb).astype(jnp.float32),
            q.astype(jnp.float32),
            k.astype(jnp.float32),
            v.astype(jnp.float32),
            b.astype(jnp.float32),
        )
        dq, dk, dv, db = vjp_fn(g_out.astype(jnp.float32))
        if corrupt_kind == "zero_db":
            db = jnp.zeros_like(db)
        elif corrupt_kind == "scale_dq":
            dq = dq * 2.0
        elif corrupt_kind == "corrupt_sep_d16" and int(q.shape[-1]) == 16:
            dv = dv * 0.25
        return dq.astype(q.dtype), dk.astype(k.dtype), dv.astype(v.dtype), db.astype(b.dtype)

    def _qkvg_fwd_math(qkvg, gb, m, b):
        q, k, v, g = qkvg[:, :, 0], qkvg[:, :, 1], qkvg[:, :, 2], qkvg[:, :, 3]
        ao, l_stat = _sep_fwd_math(q, k, v, m, b)
        y = (ao.astype(jnp.float32) * jax.nn.sigmoid(g.astype(jnp.float32) + gb.astype(jnp.float32))).astype(qkvg.dtype)
        return y, l_stat

    def _qkvg_bwd_math(qkvg, gb, y, l_stat, g_out, m, b):
        del y, l_stat
        _, vjp_fn = jax.vjp(
            lambda x, bb: _ref_flash_tri_attn_qkvg(x, gb, m, bb).astype(jnp.float32),
            qkvg.astype(jnp.float32),
            b.astype(jnp.float32),
        )
        dqkvg, db = vjp_fn(g_out.astype(jnp.float32))
        if corrupt_kind == "zero_gate_grad":
            dqkvg = dqkvg.at[:, :, 3, :, :].set(0.0)
        elif corrupt_kind == "zero_db_qkvg":
            db = jnp.zeros_like(db)
        return dqkvg.astype(qkvg.dtype), db.astype(b.dtype)

    def _fake_ffi_call(target_name, result_shape_dtypes, **kwargs):
        del result_shape_dtypes, kwargs
        if target_name == "metaljax_flash_tri_attn_fwd":
            return _sep_fwd_math
        if target_name == "metaljax_flash_tri_attn_bwd":
            return _sep_bwd_math
        if target_name == "metaljax_flash_tri_attn_qkvg_fwd":
            return _qkvg_fwd_math
        if target_name == "metaljax_flash_tri_attn_qkvg_bwd":
            return _qkvg_bwd_math
        raise AssertionError(f"Unexpected FFI target in test: {target_name!r}")

    return _fake_ffi_call

class MetalFbc7FlashTests(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_patched_state()
        self.addCleanup(lambda: _restore_patched_state(self._snap))

    def test_all_masked_row_guard_prevents_nan_and_dbias_leakage(self):
        cfg = copy.deepcopy(config.model_config("model_1_multimer"))
        gc = cfg.model.global_config
        gc.bfloat16 = True
        gc.zero_init = False
        ac = cfg.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node

        b, n, c = 4, 17, 128
        x = jax.random.normal(jax.random.PRNGKey(1), (b, n, c), jnp.bfloat16) * 0.3
        # Row 3 completely masked!
        bias = jnp.zeros((b, 1, 1, n), jnp.bfloat16).at[3, :, :, :].set(-1e9)
        nb_bias = jax.random.normal(jax.random.PRNGKey(2), (ac.num_head, n, n), jnp.bfloat16) * 0.2
        cot = jax.random.normal(jax.random.PRNGKey(3), (b, n, c), jnp.float32) * 0.5
        # Strong cotangent strictly on dead row 3: guarded Attention must leak ZERO gradient!
        cot_dead_only = jnp.zeros_like(cot).at[3].set(10.0)

        t = hk.transform(lambda q, bi, nb: modules.Attention(ac, gc, c)(q, q, bi, nonbatched_bias=nb))
        params = _random_params_like(t.init(jax.random.PRNGKey(0), x, bias, nb_bias), seed=10)

        metal_utils._PLUGIN_FBC_CAPS = 0x3FF
        metal_utils._METAL_FLASH_SELFTEST_CACHE.clear()
        def _mock_qkvg(qkvg, gb, m, nb):
            # In-graph assertion: dead row 3 must have col 0 unmasked (0.0) and col 1 still masked (<-1e4).
            ok = (m[3, 0, 0, 0] == 0.0) & (m[3, 0, 0, 1] < -1e4)
            y = _ref_flash_qkvg(qkvg, gb, m, nb)
            return jnp.where(ok, y, jnp.nan)

        with (
            patch.object(metal_utils, "_verify_metal_flash_attn", return_value=True),
            patch.object(metal_utils, "_metal_flash_tri_attn_qkvg_batched", side_effect=_mock_qkvg),
            patch.dict(os.environ, _clean_metal_env(), clear=True),
        ):
            self.assertTrue(metal_utils.enable_metal_flash_attention())
            out = jax.jit(lambda p, q: t.apply(p, jax.random.PRNGKey(9), q, bias, nb_bias))(params, x)
            self.assertTrue(bool(jnp.all(jnp.isfinite(out))))
            expected_dead = jnp.broadcast_to(params["attention"]["output_b"].astype(jnp.float32), out[3].shape)
            np.testing.assert_allclose(np.asarray(out[3], dtype=np.float32), np.asarray(expected_dead), atol=1e-6)

            dx_dead, dnb_dead = jax.jit(
                jax.grad(
                    lambda q, nb: jnp.sum(
                        t.apply(params, jax.random.PRNGKey(9), q, bias, nb).astype(jnp.float32) * cot_dead_only
                    ),
                    argnums=(0, 1),
                )
            )(x, nb_bias)
            np.testing.assert_array_equal(np.asarray(dx_dead, dtype=np.float32), 0.0)
            np.testing.assert_array_equal(np.asarray(dnb_dead, dtype=np.float32), 0.0)

class MetalFbc7BatchedAndSuperKernelTests(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_patched_state()
        self.addCleanup(lambda: _restore_patched_state(self._snap))

    def test_batched_flash_and_qkvg_custom_vmap_vjp_parity(self):
        t_dim, b, n, h, d = 3, 2, 8, 2, 16
        q = jax.random.normal(jax.random.PRNGKey(1), (t_dim, b, n, h, d), jnp.bfloat16) * 0.3
        k = jax.random.normal(jax.random.PRNGKey(2), (t_dim, b, n, h, d), jnp.bfloat16) * 0.3
        v = jax.random.normal(jax.random.PRNGKey(3), (t_dim, b, n, h, d), jnp.bfloat16) * 0.3
        g = jax.random.normal(jax.random.PRNGKey(4), (t_dim, b, n, h, d), jnp.bfloat16) * 0.3
        gb = jax.random.normal(jax.random.PRNGKey(5), (h, d), jnp.bfloat16) * 0.2
        m = jnp.zeros((b, 1, 1, n), jnp.bfloat16).at[:, :, :, -1:].set(-1e9)
        nb = jax.random.normal(jax.random.PRNGKey(6), (h, n, n), jnp.bfloat16) * 0.2

        call_counts = {"bfwd": 0, "bbwd": 0}

        def _sep_fwd(qq, kk, vv, mm, bb):
            logits = jnp.clip(
                jnp.einsum("...qhc,...khc->...hqk", qq.astype(jnp.float32), kk.astype(jnp.float32))
                + jnp.expand_dims(bb.astype(jnp.float32), axis=-4)
                + mm.astype(jnp.float32),
                -1e8,
                1e8,
            )
            mx = jnp.max(logits, axis=-1, keepdims=True)
            ex = jnp.exp(logits - mx)
            sm = jnp.sum(ex, axis=-1, keepdims=True)
            y = jnp.einsum("...hqk,...khc->...qhc", ex / sm, vv.astype(jnp.float32)).astype(qq.dtype)
            lse = jnp.concatenate([mx, 1.0 / sm], axis=-1).astype(jnp.float32)
            return y, lse

        def _sep_bfwd(qq, kk, vv, mm, bb):
            call_counts["bfwd"] += 1
            return _sep_fwd(qq, kk, vv, mm, bb)

        def _sep_bwd(qq, kk, vv, y, lse, dy, mm, bb):
            del y, lse
            _, vjp = jax.vjp(lambda a, c, e, f: _ref_flash_attn(a, c, e, mm, f).astype(jnp.float32), qq.astype(jnp.float32), kk.astype(jnp.float32), vv.astype(jnp.float32), bb.astype(jnp.float32))
            dq, dk, dv, db = vjp(dy.astype(jnp.float32))
            return dq.astype(qq.dtype), dk.astype(kk.dtype), dv.astype(vv.dtype), db.astype(bb.dtype)

        def _sep_bbwd(qq, kk, vv, y, lse, dy, mm, bb):
            call_counts["bbwd"] += 1
            return _sep_bwd(qq, kk, vv, y, lse, dy, mm, bb)

        op = metal_utils.make_batched_flash_tri_attn_op(
            fwd_fn=_sep_fwd, bwd_fn=_sep_bwd, batched_fwd_fn=_sep_bfwd, batched_bwd_fn=_sep_bbwd,
        )
        got_y, (got_dq, got_dnb) = jax.jit(
            jax.vmap(
                jax.value_and_grad(lambda qq, kk, vv, bb: jnp.sum(op(qq, kk, vv, m, bb).astype(jnp.float32) ** 2), argnums=(0, 3)),
                in_axes=(0, 0, 0, None),
            )
        )(q, k, v, nb)
        ref_y, (ref_dq, ref_dnb) = jax.jit(
            jax.vmap(
                jax.value_and_grad(lambda qq, kk, vv, bb: jnp.sum(_ref_flash_attn(qq, kk, vv, m, bb).astype(jnp.float32) ** 2), argnums=(0, 3)),
                in_axes=(0, 0, 0, None),
            )
        )(q, k, v, nb)
        self.assertEqual(call_counts["bfwd"], 1)
        self.assertEqual(call_counts["bbwd"], 1)
        self.assertGreater(_cos_sim(got_dq, ref_dq), 0.999)
        self.assertGreater(_cos_sim(got_dnb, ref_dnb), 0.999)
        np.testing.assert_allclose(np.asarray(got_y), np.asarray(ref_y), rtol=2e-2, atol=2e-2)

        # QKVG batched op (layout [T, B, N, 4, H, D])
        qkvg = jnp.stack([q, k, v, g], axis=3)

        def _qkvg_fwd(x, gbb, mm, bb):
            ao, lse = _sep_fwd(x[..., 0, :, :], x[..., 1, :, :], x[..., 2, :, :], mm, bb)
            gbf = gbb.astype(jnp.float32)
            if gbf.ndim == ao.ndim - 2:
                gbf = gbf[..., None, None, :, :]
            y = (ao.astype(jnp.float32) * jax.nn.sigmoid(x[..., 3, :, :].astype(jnp.float32) + gbf)).astype(x.dtype)
            return y, lse

        def _qkvg_bwd(x, gbb, y, lse, dy, mm, bb):
            del y, lse
            _, vjp = jax.vjp(lambda xx, ff: _ref_flash_qkvg(xx, gbb, mm, ff).astype(jnp.float32), x.astype(jnp.float32), bb.astype(jnp.float32))
            dx, db = vjp(dy.astype(jnp.float32))
            return dx.astype(x.dtype), db.astype(bb.dtype)

        qop = metal_utils.make_batched_flash_tri_attn_qkvg_op(
            fwd_fn=_qkvg_fwd, bwd_fn=_qkvg_bwd, batched_fwd_fn=_qkvg_fwd, batched_bwd_fn=_qkvg_bwd,
        )
        got_qx, got_qgb, got_qnb = jax.jit(
            jax.grad(lambda xx, gbb, bb: jnp.sum(jax.vmap(lambda x1: qop(x1, gbb, m, bb))(xx).astype(jnp.float32) ** 2), argnums=(0, 1, 2))
        )(qkvg, gb, nb)
        ref_qx, ref_qgb, ref_qnb = jax.jit(
            jax.grad(lambda xx, gbb, bb: jnp.sum(jax.vmap(lambda x1: _ref_flash_qkvg(x1, gbb, m, bb))(xx).astype(jnp.float32) ** 2), argnums=(0, 1, 2))
        )(qkvg, gb, nb)
        self.assertGreater(_cos_sim(got_qx, ref_qx), 0.999)
        self.assertGreater(_cos_sim(got_qgb, ref_qgb), 0.999)
        self.assertGreater(_cos_sim(got_qnb, ref_qnb), 0.999)

class MetalFbc7EvoPostOpTests(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_patched_state()
        self.addCleanup(lambda: _restore_patched_state(self._snap))

    def test_evo_post_op_helpers_and_primitive_vmap_vjp_parity(self):
        self.assertEqual(metal_utils.dropout_bcast_mode(None), 0)
        self.assertEqual(metal_utils.dropout_bcast_mode(1), 1)
        self.assertEqual(metal_utils.dropout_bcast_mode(0), 2)
        with self.assertRaises(ValueError):
            metal_utils.dropout_bcast_mode(2)

        typed_key = jax.random.key(7)
        self.assertEqual(metal_utils.raw_rng_key_u32(typed_key).dtype, jnp.uint32)
        self.assertEqual(metal_utils.raw_rng_key_u32(typed_key).shape, (2,))

        t_dim, n, c = 2, 4, 8
        res = jax.random.normal(jax.random.PRNGKey(1), (t_dim, n, n, c), jnp.bfloat16) * 0.3
        x = jax.random.normal(jax.random.PRNGKey(2), (t_dim, n, n, c), jnp.bfloat16) * 0.3
        gate = jax.random.normal(jax.random.PRNGKey(3), (t_dim, n, n, c), jnp.bfloat16) * 0.3
        bias = jax.random.normal(jax.random.PRNGKey(4), (c,), jnp.bfloat16) * 0.1
        gbias = jax.random.normal(jax.random.PRNGKey(5), (c,), jnp.bfloat16) * 0.1
        keys = jnp.stack([metal_utils.raw_rng_key_u32(jax.random.key(10 + i)) for i in range(t_dim)], axis=0)
        dr = jnp.asarray([0.25], dtype=jnp.float32)

        # drop_res_add
        def _drop_ref(rr, xx, bb, kk, dd, bm, hb):
            xf = xx.astype(jnp.float32) + (bb.astype(jnp.float32) if hb else 0.0)
            m = _ref_drop_mask(xf.shape, kk, dd, bm)
            return (rr.astype(jnp.float32) + xf * m).astype(rr.dtype)

        def _drop_bwd(dy, kk, dd, bm, hb):
            del hb
            m = _ref_drop_mask(dy.shape, kk, dd, bm)
            return (dy.astype(jnp.float32) * m).astype(dy.dtype)

        drop_op = metal_utils.make_fused_drop_res_add_op(fwd_fn=_drop_ref, bwd_fn=_drop_bwd)
        got_dr, got_dx = jax.jit(
            jax.grad(lambda r, a: jnp.sum(jax.vmap(lambda r1, a1, k1: drop_op(r1, a1, bias, k1, dr, 1, 1))(r, a, keys).astype(jnp.float32) ** 2), argnums=(0, 1))
        )(res, x)
        ref_dr, ref_dx = jax.jit(
            jax.grad(lambda r, a: jnp.sum(jax.vmap(lambda r1, a1, k1: _drop_ref(r1, a1, bias, k1, dr, 1, 1))(r, a, keys).astype(jnp.float32) ** 2), argnums=(0, 1))
        )(res, x)
        self.assertGreater(_cos_sim(got_dr, ref_dr), 0.999)
        self.assertGreater(_cos_sim(got_dx, ref_dx), 0.999)

        # gate_drop_res_add
        def _gdrop_ref(rr, xx, bb, gg, gbb, kk, dd, bm, hb, hgb):
            xf = xx.astype(jnp.float32) + (bb.astype(jnp.float32) if hb else 0.0)
            gf = gg.astype(jnp.float32) + (gbb.astype(jnp.float32) if hgb else 0.0)
            m = _ref_drop_mask(xf.shape, kk, dd, bm)
            return (rr.astype(jnp.float32) + jax.nn.sigmoid(gf) * xf * m).astype(rr.dtype)

        def _gdrop_bwd(dy, xx, bb, gg, gbb, kk, dd, bm, hb, hgb):
            _, vjp = jax.vjp(lambda a, g: _gdrop_ref(jnp.zeros_like(a), a, bb, g, gbb, kk, dd, bm, hb, hgb).astype(jnp.float32), xx.astype(jnp.float32), gg.astype(jnp.float32))
            dx, dg = vjp(dy.astype(jnp.float32))
            return dx.astype(xx.dtype), dg.astype(gg.dtype)

        gdrop_op = metal_utils.make_fused_gate_drop_res_add_op(fwd_fn=_gdrop_ref, bwd_fn=_gdrop_bwd)
        got_g = jax.jit(
            jax.grad(lambda r, a, b, g, gb: jnp.sum(jax.vmap(lambda r1, a1, g1, k1: gdrop_op(r1, a1, b, g1, gb, k1, dr, 2, 1, 1))(r, a, g, keys).astype(jnp.float32) ** 2), argnums=(0, 1, 2, 3, 4))
        )(res, x, bias, gate, gbias)
        ref_g = jax.jit(
            jax.grad(lambda r, a, b, g, gb: jnp.sum(jax.vmap(lambda r1, a1, g1, k1: _gdrop_ref(r1, a1, b, g1, gb, k1, dr, 2, 1, 1))(r, a, g, keys).astype(jnp.float32) ** 2), argnums=(0, 1, 2, 3, 4))
        )(res, x, bias, gate, gbias)
        for gt, rt in zip(got_g, ref_g):
            self.assertGreater(_cos_sim(gt, rt), 0.999)

        # fused_res_ln
        gamma = jnp.ones((c,), jnp.float32) + 0.1
        beta = jnp.zeros((c,), jnp.float32) - 0.05
        eps = jnp.asarray([1e-5], dtype=jnp.float32)

        def _rln_fwd(r, d, g, b, e):
            s = (r.astype(jnp.float32) + d.astype(jnp.float32)).astype(r.dtype)
            ln, _ = _ref_ln(s, g, b, e)
            return s, ln

        def _rln_bwd(dr_out, dl_out, s, g, e):
            _, vjp = jax.vjp(lambda ss: _ref_ln(ss.astype(jnp.float32), g, beta, e)[0], s.astype(jnp.float32))
            (dx,) = vjp(dl_out.astype(jnp.float32))
            return (dr_out.astype(jnp.float32) + dx).astype(s.dtype)

        rln_op = metal_utils.make_fused_res_ln_op(fwd_fn=_rln_fwd, bwd_fn=_rln_bwd)
        got_rl = jax.jit(
            jax.grad(
                lambda r, d, g, b: sum(
                    jnp.sum(t.astype(jnp.float32) ** 2)
                    for t in jax.vmap(lambda r1, d1: rln_op(r1, d1, g, b, eps))(r, d)
                ),
                argnums=(0, 1, 2, 3),
            )
        )(res, x, gamma, beta)
        ref_rl = jax.jit(
            jax.grad(
                lambda r, d, g, b: sum(
                    jnp.sum(t.astype(jnp.float32) ** 2)
                    for t in jax.vmap(lambda r1, d1: _rln_fwd(r1, d1, g, b, eps))(r, d)
                ),
                argnums=(0, 1, 2, 3),
            )
        )(res, x, gamma, beta)
        for gt, rt in zip(got_rl, ref_rl):
            self.assertGreater(_cos_sim(gt, rt), 0.999)

@unittest.skipUnless(jax.default_backend().lower() == "metal", "requires Metal GPU")
class MetalFbc7LiveGpuTests(unittest.TestCase):
    """Real-Metal parity tests for orchestrator execution on M5 Max (caps=0x3ff)."""

    def test_live_fbc7_caps_and_batched_kernels_parity(self):
        caps = metal_utils.metal_plugin_capabilities()
        if not (caps & metal_utils.CAP_NATIVE_BATCHED_FFI):
            self.skipTest(f"Metal plugin caps={hex(caps)} lacks 0x80 native batched FFI")

        t_dim, b, n, h, d = 2, 4, 17, 2, 32
        q = jax.random.normal(jax.random.PRNGKey(1), (t_dim, b, n, h, d), jnp.bfloat16) * 0.25
        k = jax.random.normal(jax.random.PRNGKey(2), (t_dim, b, n, h, d), jnp.bfloat16) * 0.25
        v = jax.random.normal(jax.random.PRNGKey(3), (t_dim, b, n, h, d), jnp.bfloat16) * 0.25
        m = jnp.zeros((b, 1, 1, n), jnp.bfloat16).at[:, :, :, -2:].set(-1e9)
        nb = jax.random.normal(jax.random.PRNGKey(4), (h, n, n), jnp.bfloat16) * 0.2
        got_y, got_dq = jax.jit(
            jax.vmap(
                lambda qq, kk, vv: (
                    metal_utils._metal_flash_tri_attn_batched(qq, kk, vv, m, nb),
                    jax.grad(lambda a: jnp.sum(metal_utils._metal_flash_tri_attn_batched(a, kk, vv, m, nb).astype(jnp.float32) ** 2))(qq),
                )
            )
        )(q, k, v)
        ref_y, ref_dq = jax.jit(
            jax.vmap(
                lambda qq, kk, vv: (
                    _ref_flash_attn(qq, kk, vv, m, nb),
                    jax.grad(lambda a: jnp.sum(_ref_flash_attn(a, kk, vv, m, nb).astype(jnp.float32) ** 2))(qq),
                )
            )
        )(q, k, v)
        self.assertGreater(_cos_sim(got_y, ref_y), 0.999)
        self.assertGreater(_cos_sim(got_dq, ref_dq), 0.995)

        if caps & metal_utils.CAP_O2_DBIAS:
            with patch.dict(os.environ, {"FREEBINDCRAFT_METAL_NO_SELFTEST_CACHE": "1"}):
                self.assertTrue(metal_utils._verify_metal_flash_attn(True, check_d16=True, check_n132=True))

        if caps & metal_utils.CAP_SUPER_KERNELS:
            pg = jax.random.normal(jax.random.PRNGKey(10), (t_dim, 16, 16, 512), jnp.bfloat16) * 0.2
            bias = jax.random.normal(jax.random.PRNGKey(11), (512,), jnp.bfloat16) * 0.1
            mask = jnp.ones((16, 16), jnp.bfloat16)
            sc = jnp.ones((128,), jnp.float32)
            of = jnp.zeros((128,), jnp.float32)
            ep = jnp.asarray([1e-5], jnp.float32)
            got_tm = jax.jit(jax.vmap(lambda p: metal_utils._metal_tri_mul_pg4_ln_out_batched(p, bias, mask, sc, of, ep)))(pg)
            ref_tm = jax.jit(jax.vmap(lambda p: _ref_tri_mul_pg4_ln(p, bias, mask, sc, of, ep, incoming=False)[0]))(pg)
            self.assertGreater(_cos_sim(got_tm, ref_tm), 0.999)

            xp = jax.random.normal(jax.random.PRNGKey(20), (t_dim, 16, 128), jnp.bfloat16) * 0.2
            w1 = jax.random.normal(jax.random.PRNGKey(21), (128, 512), jnp.bfloat16) * 0.1
            b1 = jnp.zeros((512,), jnp.bfloat16)
            w2 = jax.random.normal(jax.random.PRNGKey(22), (512, 128), jnp.bfloat16) * 0.1
            b2 = jnp.zeros((128,), jnp.bfloat16)
            got_pt, got_pt_g = jax.jit(
                jax.vmap(
                    lambda xx: (
                        metal_utils._metal_pair_transition_batched(xx, w1, b1, w2, b2),
                        jax.grad(lambda a: jnp.sum(metal_utils._metal_pair_transition_batched(a, w1, b1, w2, b2).astype(jnp.float32) ** 2))(xx),
                    )
                )
            )(xp)
            ref_pt, ref_pt_g = jax.jit(
                jax.vmap(
                    lambda xx: (
                        _ref_pair_trans(xx, w1, b1, w2, b2)[0],
                        jax.grad(lambda a: jnp.sum(_ref_pair_trans(a, w1, b1, w2, b2)[0].astype(jnp.float32) ** 2))(xx),
                    )
                )
            )(xp)
            self.assertGreater(_cos_sim(got_pt, ref_pt), 0.999)
            self.assertGreater(_cos_sim(got_pt_g, ref_pt_g), 0.995)

        if caps & metal_utils.CAP_WAVE5_KERNELS:
            r = jax.random.normal(jax.random.PRNGKey(30), (t_dim, 8, 8, 64), jnp.bfloat16) * 0.2
            dx_in = jax.random.normal(jax.random.PRNGKey(31), (t_dim, 8, 8, 64), jnp.bfloat16) * 0.2
            g = jnp.ones((64,), jnp.float32)
            bt = jnp.zeros((64,), jnp.float32)
            s_out, ln_out = jax.jit(jax.vmap(lambda r1, d1: metal_utils.metal_fused_res_ln(r1, d1, g, bt, 1e-5)))(r, dx_in)
            rs, rln = jax.jit(jax.vmap(lambda r1, d1: ((r1.astype(jnp.float32) + d1.astype(jnp.float32)).astype(r1.dtype), _ref_ln((r1.astype(jnp.float32) + d1.astype(jnp.float32)).astype(r1.dtype), g, bt, jnp.asarray([1e-5], jnp.float32))[0])))(r, dx_in)
            self.assertGreater(_cos_sim(s_out, rs), 0.9999)
            self.assertGreater(_cos_sim(ln_out, rln), 0.999)

class MetalWave1Fbc5CapabilitiesTests(unittest.TestCase):
    def setUp(self):
        self._orig_caps = metal_utils._PLUGIN_FBC_CAPS
        self._orig_selftest_ok = metal_utils._NAX_SELFTEST_OK
        self._orig_selftest_cache = dict(metal_utils._METAL_FLASH_SELFTEST_CACHE)
        self._orig_attn_call = modules.Attention.__call__
        self._orig_attn_flag = getattr(modules.Attention, "_fbc_flash_patched", None)
        self._graph_snap = af2_graph_patches.snapshot_af2_graph_patch_state()
        self._orig_other = [
            (common_modules.LayerNorm, common_modules.LayerNorm.__call__, "_fbc_ln_patched"),
            (modules.TriangleMultiplication, modules.TriangleMultiplication.__call__, "_fbc_tm_patched"),
            (modules.Transition, modules.Transition.__call__, "_fbc_trans_patched"),
        ]
        self.addCleanup(self._restore)

    def _restore(self):
        metal_utils._PLUGIN_FBC_CAPS = self._orig_caps
        metal_utils._NAX_SELFTEST_OK = self._orig_selftest_ok
        metal_utils._METAL_FLASH_SELFTEST_CACHE.clear()
        metal_utils._METAL_FLASH_SELFTEST_CACHE.update(self._orig_selftest_cache)
        modules.Attention.__call__ = self._orig_attn_call
        if self._orig_attn_flag is None:
            if hasattr(modules.Attention, "_fbc_flash_patched"):
                delattr(modules.Attention, "_fbc_flash_patched")
        else:
            modules.Attention._fbc_flash_patched = self._orig_attn_flag
        for cls, orig_fn, flag in self._orig_other:
            cls.__call__ = orig_fn
            if hasattr(cls, flag):
                delattr(cls, flag)
        af2_graph_patches.restore_af2_graph_patch_state(self._graph_snap)

    def test_flash_attention_custom_vjps_preserve_nonzero_db_and_all_gradients(self):
        """Real nonzero-bias gradient test through `_metal_flash_tri_attn` & `_metal_flash_tri_attn_qkvg` VJPs."""
        b, n, h = 5, 17, 2
        bias_f32 = jax.random.normal(jax.random.PRNGKey(70), (h, n, n), jnp.float32) * 0.3
        mask_full = (
            jnp.zeros((b, 1, 1, n), jnp.bfloat16)
            .at[0, :, :, :].set(-1e9)
            .at[1:, :, :, -2:].set(-1e9)
        )

        with patch.object(jax.ffi, "ffi_call", side_effect=_make_fake_flash_ffi()):
            for head_dim in (16, 32):
                with self.subTest(head_dim=head_dim):
                    q = jax.random.normal(jax.random.PRNGKey(71 + head_dim), (b, n, h, head_dim), jnp.bfloat16) * 0.4
                    k = jax.random.normal(jax.random.PRNGKey(72 + head_dim), (b, n, h, head_dim), jnp.bfloat16) * 0.4
                    v = jax.random.normal(jax.random.PRNGKey(73 + head_dim), (b, n, h, head_dim), jnp.bfloat16) * 0.4
                    g = jax.random.normal(jax.random.PRNGKey(74 + head_dim), (b, n, h, head_dim), jnp.bfloat16) * 0.4
                    gb = jax.random.normal(jax.random.PRNGKey(75 + head_dim), (h, head_dim), jnp.bfloat16) * 0.3 + 0.5
                    g_out = jax.random.normal(jax.random.PRNGKey(76 + head_dim), (b, n, h, head_dim), jnp.bfloat16) * 0.5
                    qkvg = jnp.stack([q, k, v, g], axis=2)

                    # 1. Separate QKV VJP (with FP32 bias to verify dtype preservation & nonzero db)
                    dq, dk, dv, dm, db = jax.jit(
                        jax.grad(
                            lambda qq, kk, vv, mm, bb: jnp.sum(
                                metal_utils._metal_flash_tri_attn(qq, kk, vv, mm, bb).astype(jnp.float32)
                                * g_out.astype(jnp.float32)
                            ),
                            argnums=(0, 1, 2, 3, 4),
                        )
                    )(q, k, v, mask_full, bias_f32)
                    ref_dq, ref_dk, ref_dv, ref_db = jax.jit(
                        jax.grad(
                            lambda qq, kk, vv, bb: jnp.sum(
                                _ref_flash_tri_attn(qq, kk, vv, mask_full, bb).astype(jnp.float32)
                                * g_out.astype(jnp.float32)
                            ),
                            argnums=(0, 1, 2, 3),
                        )
                    )(q, k, v, bias_f32)

                    self.assertEqual(db.dtype, jnp.float32)
                    self.assertGreater(float(jnp.linalg.norm(db)), 1e-2, "dBias must be strictly nonzero")
                    np.testing.assert_array_equal(np.asarray(dm, dtype=np.float32), 0.0)
                    for label, got_t, ref_t in (("dQ", dq, ref_dq), ("dK", dk, ref_dk), ("dV", dv, ref_dv), ("dBias", db, ref_db)):
                        self.assertTrue(
                            metal_utils._tensor_parity_ok(got_t, ref_t),
                            f"Separate QKV D={head_dim} {label} parity failed",
                        )

                    # 2. Fused QKVG VJP (verifying dQ, dK, dV, dGate, dGateBias, dBias, zero dMask)
                    dqkvg, dgb, dm2, db2 = jax.jit(
                        jax.grad(
                            lambda x, gate_b, mm, bb: jnp.sum(
                                metal_utils._metal_flash_tri_attn_qkvg(x, gate_b, mm, bb).astype(jnp.float32)
                                * g_out.astype(jnp.float32)
                            ),
                            argnums=(0, 1, 2, 3),
                        )
                    )(qkvg, gb, mask_full, bias_f32)
                    ref_dqkvg, ref_dgb, ref_db2 = jax.jit(
                        jax.grad(
                            lambda x, gate_b, bb: jnp.sum(
                                _ref_flash_tri_attn_qkvg(x, gate_b, mask_full, bb).astype(jnp.float32)
                                * g_out.astype(jnp.float32)
                            ),
                            argnums=(0, 1, 2),
                        )
                    )(qkvg, gb, bias_f32)

                    self.assertEqual(db2.dtype, jnp.float32)
                    self.assertGreater(float(jnp.linalg.norm(db2)), 1e-2, "QKVG dBias must be strictly nonzero")
                    self.assertGreater(float(jnp.linalg.norm(dgb)), 1e-2, "QKVG dGateBias must be strictly nonzero")
                    np.testing.assert_array_equal(np.asarray(dm2, dtype=np.float32), 0.0)
                    for label, got_t, ref_t in (
                        ("dQ", dqkvg[:, :, 0], ref_dqkvg[:, :, 0]),
                        ("dK", dqkvg[:, :, 1], ref_dqkvg[:, :, 1]),
                        ("dV", dqkvg[:, :, 2], ref_dqkvg[:, :, 2]),
                        ("dGate", dqkvg[:, :, 3], ref_dqkvg[:, :, 3]),
                        ("dGateBias", dgb, ref_dgb),
                        ("dBias", db2, ref_db2),
                    ):
                        self.assertTrue(
                            metal_utils._tensor_parity_ok(got_t, ref_t),
                            f"Fused QKVG D={head_dim} {label} parity failed",
                        )

@unittest.skipUnless(jax.default_backend().lower() == 'metal', 'requires Metal GPU')
class MetalAlignmentTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        enable_metal_alignment()

    def test_alignment_matches_optimal_svd(self):
        rng = np.random.default_rng(42)
        a = rng.normal(size=(20, 30, 3)).astype(np.float32)
        b = rng.normal(size=a.shape).astype(np.float32)
        # Rank-deficient, reflected, and isotropic inputs exercise ambiguous axes.
        a[0] = 0
        a[1, :, 2] = 0
        a[2, :, 1:] = 0
        b[3] = a[3] * np.array([-1, 1, 1])
        a[4] = b[4] = np.tile(np.eye(3), (10, 1))
        got = np.asarray(jax.jit(protein._np_kabsch)(jnp.array(a), jnp.array(b)))
        u, _, vh = np.linalg.svd(a.swapaxes(-1, -2) @ b)
        u[:, :, -1] *= np.linalg.det(u @ vh)[:, None]
        reference = u @ vh
        np.testing.assert_allclose(got.swapaxes(-1, -2) @ got,
                                   np.broadcast_to(np.eye(3), got.shape), atol=3e-5)
        np.testing.assert_allclose(np.linalg.det(got), 1, atol=3e-5)
        np.testing.assert_allclose(np.sum((a @ got-b)**2, axis=(1,2)),
                                   np.sum((a @ reference-b)**2, axis=(1,2)), rtol=2e-5, atol=2e-5)

    def test_alignment_gradient_matches_finite_difference(self):
        rng = np.random.default_rng(3)
        a = rng.normal(size=(20,3)).astype(np.float32)
        b = rng.normal(size=a.shape).astype(np.float32)
        direction = rng.normal(size=a.shape).astype(np.float32)
        weight = rng.normal(size=(3,3)).astype(np.float32)
        def loss(x):
            return jnp.sum(protein._np_kabsch(x, jnp.array(b)) * jnp.array(weight))
        grad = np.asarray(jax.jit(jax.grad(loss))(jnp.array(a)))
        def reference(x):
            u, _, vh = np.linalg.svd(x.T @ b)
            u[:, -1] *= np.linalg.det(u @ vh)
            return np.sum((u @ vh)*weight)
        eps = 0.002
        finite_difference = (reference(a+eps*direction)-reference(a-eps*direction))/(2*eps)
        self.assertTrue(np.isfinite(grad).all())
        np.testing.assert_allclose(np.sum(grad*direction), finite_difference, atol=2e-3, rtol=2e-3)

if __name__ == "__main__":
    unittest.main()
