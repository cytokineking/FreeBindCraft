from __future__ import annotations

from pathlib import Path
import copy
import os
import sys
import tempfile
import unittest
from unittest.mock import patch
import jax
import jax.numpy as jnp
import numpy as np
import types
import haiku as hk
from jax.extend import core as jcore
from jax.interpreters import mlir
import re
import ml_collections
import math

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from colabdesign.af.alphafold.model import common_modules, modules
from functions import cuda_utils, pallas_ln_cuda, colabdesign_utils, design_loop, cuda_triattn_sm90
from functions import pallas_transition_cuda as pt

def _cos_sim(a, b) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    na, nb = float(np.linalg.norm(af)), float(np.linalg.norm(bf))
    if na == 0.0 and nb == 0.0:
        return 1.0
    return float(np.dot(af, bf) / (na * nb + 1e-12))

def _snapshot_cuda_patch_state():
    """Capture all mutable global state touched by functions/cuda_utils.py."""
    from colabdesign.af import prep as af_prep
    from colabdesign.af.alphafold.model import common_modules, modules
    from functions import af2_kernels_pallas, val_scan
    from functions.af2_graph_patches import snapshot_af2_graph_patch_state

    return {
        "attn_call": modules.Attention.__call__,
        "attn_flag": getattr(modules.Attention, "_fbc_cuda_attn_patched", None),
        "ta_call": modules.TriangleAttention.__call__,
        "ta_flag": getattr(modules.TriangleAttention, "_fbc_cuda_tri_attn_ctx_patched", None),
        "tm_call": modules.TriangleMultiplication.__call__,
        "tm_flag": getattr(modules.TriangleMultiplication, "_fbc_cuda_tm_patched", None),
        "trans_call": modules.Transition.__call__,
        "trans_flag": getattr(modules.Transition, "_fbc_cuda_trans_patched", None),
        "ln_call": common_modules.LayerNorm.__call__,
        "ln_flag": getattr(common_modules.LayerNorm, "_fbc_cuda_ln_patched", None),
        "af2_graph_snap": snapshot_af2_graph_patch_state(),
        "val_scan_snap": val_scan.snapshot_val_scan_state(),
        "val_pallas_snap": af2_kernels_pallas.snapshot_pallas_validation_state(),
        "prep_fn": af_prep._af_prep._prep_model,
        "prep_flag": getattr(af_prep._af_prep, "_fbc_cuda_unchunked_patched", None),
        "unchunked_max": cuda_utils._CUDA_UNCHUNKED_MAX_LEN,
        "val_unchunked_max": cuda_utils._CUDA_VAL_UNCHUNKED_MAX_LEN,
        "grad_unchunked_explicit": cuda_utils._CUDA_GRAD_UNCHUNKED_EXPLICIT,
        "val_unchunked_explicit": cuda_utils._CUDA_VAL_UNCHUNKED_EXPLICIT,
        "active_flash": cuda_utils._CUDA_ACTIVE_FLASH_BACKEND,
        "cueq_ok": cuda_utils._CUEQ_SELFTEST_OK,
        "cudnn_ok": cuda_utils._CUDNN_SELFTEST_OK,
        "cache_enabled": getattr(jax.config, "jax_enable_compilation_cache", True),
        "cache_dir": getattr(jax.config, "jax_compilation_cache_dir", ""),
        "cache_max_size": getattr(jax.config, "jax_compilation_cache_max_size", -1),
        "cache_min_secs": getattr(jax.config, "jax_persistent_cache_min_compile_time_secs", 1.0),
        "cache_min_bytes": getattr(jax.config, "jax_persistent_cache_min_entry_size_bytes", 0),
    }

def _restore_cuda_patch_state(snap):
    """Restore all mutable global state captured by _snapshot_cuda_patch_state."""
    from colabdesign.af import prep as af_prep
    from colabdesign.af.alphafold.model import common_modules, modules
    from functions import af2_kernels_pallas, val_scan
    from functions.af2_graph_patches import restore_af2_graph_patch_state

    modules.Attention.__call__ = snap["attn_call"]
    if snap["attn_flag"] is None:
        if hasattr(modules.Attention, "_fbc_cuda_attn_patched"):
            delattr(modules.Attention, "_fbc_cuda_attn_patched")
    else:
        modules.Attention._fbc_cuda_attn_patched = snap["attn_flag"]

    modules.TriangleAttention.__call__ = snap["ta_call"]
    if snap["ta_flag"] is None:
        if hasattr(modules.TriangleAttention, "_fbc_cuda_tri_attn_ctx_patched"):
            delattr(modules.TriangleAttention, "_fbc_cuda_tri_attn_ctx_patched")
    else:
        modules.TriangleAttention._fbc_cuda_tri_attn_ctx_patched = snap["ta_flag"]

    modules.TriangleMultiplication.__call__ = snap["tm_call"]
    if snap["tm_flag"] is None:
        if hasattr(modules.TriangleMultiplication, "_fbc_cuda_tm_patched"):
            delattr(modules.TriangleMultiplication, "_fbc_cuda_tm_patched")
    else:
        modules.TriangleMultiplication._fbc_cuda_tm_patched = snap["tm_flag"]

    if "trans_call" in snap:
        modules.Transition.__call__ = snap["trans_call"]
        if snap["trans_flag"] is None:
            if hasattr(modules.Transition, "_fbc_cuda_trans_patched"):
                delattr(modules.Transition, "_fbc_cuda_trans_patched")
        else:
            modules.Transition._fbc_cuda_trans_patched = snap["trans_flag"]

    if "ln_call" in snap:
        common_modules.LayerNorm.__call__ = snap["ln_call"]
        if snap["ln_flag"] is None:
            if hasattr(common_modules.LayerNorm, "_fbc_cuda_ln_patched"):
                delattr(common_modules.LayerNorm, "_fbc_cuda_ln_patched")
        else:
            common_modules.LayerNorm._fbc_cuda_ln_patched = snap["ln_flag"]

    restore_af2_graph_patch_state(snap["af2_graph_snap"])
    if "val_scan_snap" in snap:
        val_scan.restore_val_scan_state(snap["val_scan_snap"])
    if "val_pallas_snap" in snap:
        af2_kernels_pallas.restore_pallas_validation_state(snap["val_pallas_snap"])

    af_prep._af_prep._prep_model = snap["prep_fn"]
    if snap["prep_flag"] is None:
        if hasattr(af_prep._af_prep, "_fbc_cuda_unchunked_patched"):
            delattr(af_prep._af_prep, "_fbc_cuda_unchunked_patched")
    else:
        af_prep._af_prep._fbc_cuda_unchunked_patched = snap["prep_flag"]

    cuda_utils._CUDA_UNCHUNKED_MAX_LEN = snap["unchunked_max"]
    cuda_utils._CUDA_VAL_UNCHUNKED_MAX_LEN = snap["val_unchunked_max"]
    cuda_utils._CUDA_GRAD_UNCHUNKED_EXPLICIT = snap["grad_unchunked_explicit"]
    cuda_utils._CUDA_VAL_UNCHUNKED_EXPLICIT = snap["val_unchunked_explicit"]
    cuda_utils._CUDA_ACTIVE_FLASH_BACKEND = snap["active_flash"]
    cuda_utils._CUEQ_SELFTEST_OK = snap["cueq_ok"]
    cuda_utils._CUDNN_SELFTEST_OK = snap["cudnn_ok"]
    try:
        from jax._src import compilation_cache as _cc
        _cc.reset_cache()
    except Exception:
        pass
    jax.config.update("jax_enable_compilation_cache", snap["cache_enabled"])
    jax.config.update("jax_compilation_cache_dir", snap["cache_dir"])
    jax.config.update("jax_compilation_cache_max_size", snap["cache_max_size"])
    jax.config.update("jax_persistent_cache_min_compile_time_secs", snap["cache_min_secs"])
    jax.config.update("jax_persistent_cache_min_entry_size_bytes", snap["cache_min_bytes"])

def _make_mock_cueq_primitives(prefix: str):
    """Build custom forward/backward JAX primitives mimicking cuex.triangle_attention."""

    def _fwd_impl(q, k, v, b, m, scale):
        qf = q.astype(jnp.float32) * scale
        kf = k.astype(jnp.float32)
        vf = v.astype(jnp.float32)
        bf = b.astype(jnp.float32)
        lg = jnp.einsum("bnhqd,bnhkd->bnhqk", qf, kf) + bf
        lg = jnp.where(m, lg, -1e9)
        mx = jnp.max(lg, axis=-1, keepdims=True)
        lse = mx + jnp.log(jnp.sum(jnp.exp(lg - mx), axis=-1, keepdims=True))
        p = jnp.exp(lg - lse)
        out = jnp.einsum("bnhqk,bnhkd->bnhqd", p, vf).astype(q.dtype)
        return out, lse, mx

    def _bwd_impl(dout, q, k, v, b, m, out, lse, scale):
        qf = q.astype(jnp.float32)
        kf = k.astype(jnp.float32)
        vf = v.astype(jnp.float32)
        bf = b.astype(jnp.float32)
        df = dout.astype(jnp.float32)
        of = out.astype(jnp.float32)
        lg = jnp.einsum("bnhqd,bnhkd->bnhqk", qf * scale, kf) + bf
        lg = jnp.where(m, lg, -1e9)
        p = jnp.exp(lg - lse)
        dv = jnp.einsum("bnhqk,bnhqd->bnhkd", p, df)
        dp = jnp.einsum("bnhqd,bnhkd->bnhqk", df, vf)
        d_dot = jnp.sum(of * df, axis=-1, keepdims=True)
        ds = jnp.where(m, p * (dp - d_dot), 0.0)
        dq = jnp.einsum("bnhqk,bnhkd->bnhqd", ds, kf) * scale
        dk = jnp.einsum("bnhqk,bnhqd->bnhkd", ds, qf) * scale
        db = jnp.sum(ds, axis=1, keepdims=True)
        return dq.astype(q.dtype), dk.astype(k.dtype), dv.astype(v.dtype), db.astype(b.dtype)

    fwd_p = jcore.Primitive(f"{prefix}_fwd")
    fwd_p.multiple_results = True
    fwd_p.def_impl(lambda q, k, v, b, m, *, scale: _fwd_impl(q, k, v, b, m, scale))
    fwd_p.def_abstract_eval(
        lambda q, k, v, b, m, *, scale: (
            jax.core.ShapedArray(q.shape, q.dtype),
            jax.core.ShapedArray(q.shape[:-1] + (1,), jnp.float32),
            jax.core.ShapedArray(q.shape[:-1] + (1,), jnp.float32),
        )
    )
    mlir.register_lowering(
        fwd_p,
        mlir.lower_fun(
            lambda q, k, v, b, m, *, scale: jax.lax.optimization_barrier(_fwd_impl(q, k, v, b, m, scale)),
            multiple_results=True,
        ),
    )

    bwd_p = jcore.Primitive(f"{prefix}_bwd")
    bwd_p.multiple_results = True
    bwd_p.def_impl(lambda dout, q, k, v, b, m, out, lse, *, scale: _bwd_impl(dout, q, k, v, b, m, out, lse, scale))
    bwd_p.def_abstract_eval(
        lambda dout, q, k, v, b, m, out, lse, *, scale: (
            jax.core.ShapedArray(q.shape, q.dtype),
            jax.core.ShapedArray(k.shape, k.dtype),
            jax.core.ShapedArray(v.shape, v.dtype),
            jax.core.ShapedArray(b.shape, b.dtype),
        )
    )
    mlir.register_lowering(
        bwd_p,
        mlir.lower_fun(
            lambda dout, q, k, v, b, m, out, lse, *, scale: jax.lax.optimization_barrier(
                _bwd_impl(dout, q, k, v, b, m, out, lse, scale)
            ),
            multiple_results=True,
        ),
    )

    def _triangle_attention(q, k, v, bias, mask, scale=1.0, precision=None):
        del precision

        @jax.custom_vjp
        def _inner(qq, kk, vv, bb, mm):
            return tuple(fwd_p.bind(qq, kk, vv, bb, mm, scale=float(scale)))

        def _inner_fwd(qq, kk, vv, bb, mm):
            out, lse, mx = fwd_p.bind(qq, kk, vv, bb, mm, scale=float(scale))
            return (out, lse, mx), (qq, kk, vv, bb, mm, out, lse)

        def _inner_bwd(res, g):
            qq, kk, vv, bb, mm, out, lse = res
            dout = g[0]
            dq, dk, dv, db = bwd_p.bind(dout, qq, kk, vv, bb, mm, out, lse, scale=float(scale))
            return dq, dk, dv, db, None

        _inner.defvjp(_inner_fwd, _inner_bwd)
        # Cast bias to f32 internally (mirroring cuEquivariance non-SM100f kernels)
        return _inner(q, k, v, bias.astype(jnp.float32), mask)

    return fwd_p, bwd_p, _triangle_attention

def _find_packed_pg4_dot_name(hlo_text: str, n2: int, four_c: int) -> str | None:
    pat = re.compile(rf"^\s*([\w.\-]+)\s*=\s*(?:bf16|f16|f32)\[{n2},{four_c}\]\{{[^}}]+\}}\s+dot\(")
    for line in hlo_text.splitlines():
        m = pat.match(line)
        if m:
            return m.group(1)
    return None

def _centered_ln_ref(x, scale, offset, eps: float = 1e-5):
    xf = x.astype(jnp.float32)
    mean = jnp.mean(xf, axis=-1, keepdims=True)
    var = jnp.mean((xf - mean) ** 2, axis=-1, keepdims=True)
    y = (xf - mean) * jax.lax.rsqrt(var + np.float32(eps))
    bcast = (1,) * (x.ndim - 1) + (int(x.shape[-1]),)
    if scale is not None:
        y = y * scale.astype(jnp.float32).reshape(bcast)
    if offset is not None:
        y = y + offset.astype(jnp.float32).reshape(bcast)
    return y.astype(jnp.bfloat16)

def _snapshot_ln_patch():
    from functions.af2_graph_patches import snapshot_af2_graph_patch_state

    return (
        common_modules.LayerNorm.__call__,
        getattr(common_modules.LayerNorm, "_fbc_cuda_ln_patched", None),
        getattr(common_modules.LayerNorm, "_fbc_ln_patched", None),
        modules.Transition.__call__,
        getattr(modules.Transition, "_fbc_cuda_trans_patched", None),
        snapshot_af2_graph_patch_state(),
    )

def _restore_ln_patch(snap):
    from functions.af2_graph_patches import restore_af2_graph_patch_state

    orig_call, cuda_flag, metal_flag, trans_call, trans_flag, af2_snap = snap
    common_modules.LayerNorm.__call__ = orig_call
    if cuda_flag is None:
        if hasattr(common_modules.LayerNorm, "_fbc_cuda_ln_patched"):
            delattr(common_modules.LayerNorm, "_fbc_cuda_ln_patched")
    else:
        common_modules.LayerNorm._fbc_cuda_ln_patched = cuda_flag
    if metal_flag is None:
        if hasattr(common_modules.LayerNorm, "_fbc_ln_patched"):
            delattr(common_modules.LayerNorm, "_fbc_ln_patched")
    else:
        common_modules.LayerNorm._fbc_ln_patched = metal_flag
    modules.Transition.__call__ = trans_call
    if trans_flag is None:
        if hasattr(modules.Transition, "_fbc_cuda_trans_patched"):
            delattr(modules.Transition, "_fbc_cuda_trans_patched")
    else:
        modules.Transition._fbc_cuda_trans_patched = trans_flag
    restore_af2_graph_patch_state(af2_snap)

def _use_pallas_interpret() -> bool:
    """Use Pallas interpret mode only on CPU; exercise native Triton kernels on CUDA GPUs."""
    try:
        return jax.default_backend().lower() not in ("gpu", "cuda")
    except Exception:
        return True

def _make_pt_inputs(m: int, c: int, h: int, seed: int = 0, *, ln_dtype=jnp.float32):
    rng = np.random.default_rng(seed)
    x = jnp.asarray(rng.standard_normal((m, c)) * 0.5, dtype=jnp.bfloat16)
    s = jnp.asarray(1.0 + rng.standard_normal((c,)) * 0.1, dtype=ln_dtype)
    o = jnp.asarray(rng.standard_normal((c,)) * 0.05, dtype=ln_dtype)
    w1 = jnp.asarray(rng.standard_normal((c, h)) * (1.0 / math.sqrt(c)), dtype=jnp.bfloat16)
    b1 = jnp.asarray(rng.standard_normal((h,)) * 0.05, dtype=jnp.bfloat16)
    w2 = jnp.asarray(rng.standard_normal((h, c)) * (1.0 / math.sqrt(h)), dtype=jnp.bfloat16)
    b2 = jnp.asarray(rng.standard_normal((c,)) * 0.05, dtype=jnp.bfloat16)
    cot = jnp.asarray(rng.standard_normal((m, c)) * 0.5, dtype=jnp.float32)
    return x, s, o, w1, b1, w2, b2, cot

def _numpy_tri_attn_ref(q_np, k_np, v_np, b_np, mask_np, scale: float, w_loss):
    """Independent float64 NumPy reference forward + analytic backward with exact dead-row zeroing.

    Shapes:
      q_np, k_np, v_np: [N, H, S, D]
      b_np: [1, H, S, S]
      mask_np: [N, 1, 1, S] bool
      w_loss: [N, H, S, D] float64
    """
    qf = np.asarray(q_np, dtype=np.float64)
    kf = np.asarray(k_np, dtype=np.float64)
    vf = np.asarray(v_np, dtype=np.float64)
    bf = np.asarray(b_np, dtype=np.float64)
    mf = np.asarray(mask_np, dtype=bool)
    wf = np.asarray(w_loss, dtype=np.float64)

    has_valid = np.any(mf, axis=-1, keepdims=True)
    logits = np.einsum("nhqd,nhkd->nhqk", qf * scale, kf) + bf
    logits = np.where(mf, logits, -1e9)
    m = np.max(logits, axis=-1, keepdims=True)
    e = np.exp(logits - m)
    p = e / np.sum(e, axis=-1, keepdims=True)
    out = np.where(has_valid, np.einsum("nhqk,nhkd->nhqd", p, vf), 0.0)

    dout = np.where(has_valid, wf, 0.0)
    loss = float(np.sum(out * wf))
    dv = np.einsum("nhqk,nhqd->nhkd", p, dout)
    dp = np.einsum("nhqd,nhkd->nhqk", dout, vf)
    ds = p * (dp - np.sum(p * dp, axis=-1, keepdims=True))
    ds = np.where(mf, ds, 0.0)
    dq = np.einsum("nhqk,nhkd->nhqd", ds, kf) * scale
    dk = np.einsum("nhqk,nhqd->nhkd", ds, qf) * scale
    db = np.sum(ds, axis=0, keepdims=True)
    return loss, out, (dq, dk, dv, db)

@unittest.skipUnless(cuda_utils._is_cuda_backend(), "requires NVIDIA CUDA GPU")
class CudaGpuKernelsTest(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()
        self._tmp_cache = tempfile.TemporaryDirectory()
        self._env_patch = patch.dict(
            os.environ,
            {"XDG_CACHE_HOME": self._tmp_cache.name, "JAX_COMPILATION_CACHE_DIR": ""},
            clear=False,
        )
        self._env_patch.start()

    def tearDown(self):
        self._env_patch.stop()
        self._tmp_cache.cleanup()
        _restore_cuda_patch_state(self._snap)

    def test_odd_length_and_d16_attention_parity_on_real_gpu(self):
        """Verify BOTH cueq_tri_attn and cudnn_tri_attn on odd N=147 (D=32 & D=16) vs stock."""
        import haiku as hk
        from colabdesign.af.alphafold.model import config, modules

        cc = cuda_utils._cuda_compute_capability()
        if cc < (8, 0):
            self.skipTest("FlashAttention requires sm_80+")
        has_cueq_ops = bool(cuda_utils.cuda_device_info().get("cueq_ops_version"))

        orig_call = modules.Attention.__call__
        for backend_pref in ("cueq", "cudnn"):
            if backend_pref == "cueq" and not has_cueq_ops:
                continue
            for s_len, d_head in ((147, 32), (65, 16)):
                _restore_cuda_patch_state(self._snap)
                cfg = copy.deepcopy(config.model_config("model_1_multimer"))
                gc = cfg.model.global_config
                gc.bfloat16 = True
                gc.zero_init = False
                attn_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node)
                attn_cfg.num_head = 4
                attn_cfg.gating = True
                c_in = 4 * d_head
                attn_cfg.key_dim = c_in
                attn_cfg.value_dim = c_in

                x = jax.random.normal(jax.random.PRNGKey(70), (s_len, s_len, c_in), jnp.bfloat16) * 0.2
                bias_m = (
                    jnp.zeros((s_len, 1, 1, s_len), jnp.float32)
                    .at[:, :, :, s_len - 2 :].set(-1e9)
                    .at[s_len - 1 :, :, :, :].set(-1e9)
                )
                nb_bias = jax.random.normal(jax.random.PRNGKey(71), (4, s_len, s_len), jnp.bfloat16) * 0.1

                def _run(xx, nb):
                    return modules.Attention(attn_cfg, gc, output_dim=c_in, name="attn")(xx, xx, bias_m, nonbatched_bias=nb)

                modules.Attention.__call__ = orig_call
                fn_ref = hk.without_apply_rng(hk.transform(_run))
                params = fn_ref.init(jax.random.PRNGKey(72), x, nb_bias)
                v_ref, g_ref = jax.jit(
                    jax.value_and_grad(
                        lambda xx, nb, pp: jnp.sum(fn_ref.apply(pp, xx, nb)[: s_len - 1].astype(jnp.float32) ** 2),
                        argnums=(0, 1),
                    )
                )(x, nb_bias, params)

                with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_ATTN": backend_pref}, clear=False):
                    chosen = cuda_utils.enable_cuda_flash_attention()
                    self.assertEqual(chosen, f"{backend_pref}_tri_attn")
                    fn_got = hk.without_apply_rng(hk.transform(_run))

                    def _loss_and_out(xx, nb, pp):
                        out = fn_got.apply(pp, xx, nb)
                        return jnp.sum(out[: s_len - 1].astype(jnp.float32) ** 2), out

                    (v_got, out_got), g_got = jax.jit(
                        jax.value_and_grad(_loss_and_out, argnums=(0, 1), has_aux=True)
                    )(x, nb_bias, params)
                    self.assertTrue(bool(jnp.all(jnp.isfinite(out_got))))
                    self.assertTrue(bool(jnp.all(jnp.isfinite(g_got[0]))))
                    self.assertTrue(bool(jnp.all(jnp.isfinite(g_got[1]))))
                    self.assertAlmostEqual(float(v_got), float(v_ref), delta=max(0.1, 0.03 * abs(float(v_ref))))
                    self.assertGreater(_cos_sim(g_got[0][: s_len - 1], g_ref[0][: s_len - 1]), 0.995)
                    self.assertGreater(_cos_sim(g_got[1], g_ref[1]), 0.995)

class TestWave1FlashSafeCliffChunks(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()

    def tearDown(self):
        _restore_cuda_patch_state(self._snap)

    def test_remainder_shard_dispatch_and_parity_on_odd_lengths_and_msa_exclusion(self):
        from colabdesign.af.alphafold.model import config, modules

        seen_cueq_shapes: list[tuple[int, int, int, int, int]] = []
        _, _, mock_tri_attn = _make_mock_cueq_primitives("wave1_chunk")

        def _spy_cueq_tri_attn(q, k, v, bias, mask, scale=1.0, precision=None):
            seen_cueq_shapes.append(tuple(int(d) for d in q.shape))
            # Verify full key/bias axes are preserved on every shard (including remainder!)
            assert bias.shape[3] == q.shape[3] and bias.shape[4] == k.shape[3]
            return mock_tri_attn(q, k, v, bias, mask, scale=scale, precision=precision)

        fake_cuex = types.SimpleNamespace(triangle_attention=_spy_cueq_tri_attn)

        with patch.dict(sys.modules, {"cuequivariance_jax": fake_cuex}), \
             patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_ATTN": "cueq", "FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "1"}, clear=False), \
             patch.object(cuda_utils, "_verify_cueq_tri_attn", return_value=True), \
             patch.object(cuda_utils, "_cuda_compute_capability", return_value=(9, 0)):
            chosen = cuda_utils.enable_cuda_flash_attention(min_batch=32, min_seq_len=16, require_cuda=False)
            self.assertEqual(chosen, "cueq_tri_attn")

            # 1. Trace-verify exact remainder shard dispatch on cliff lengths N=385 (r=1), N=513 (r=1), N=147 (r=19)
            for n_len, chunk_sz, exp_rem, d_head in ((385, 64, 1, 32), (513, 128, 1, 32), (147, 32, 19, 16)):
                cfg = copy.deepcopy(config.model_config("model_1_multimer"))
                gc = cfg.model.global_config
                gc.bfloat16 = True
                gc.subbatch_size = chunk_sz
                gc.zero_init = False
                ta_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node)
                ta_cfg.num_head = 4
                c_z = 4 * d_head
                ta_cfg.key_dim = c_z
                ta_cfg.value_dim = c_z

                fn = hk.without_apply_rng(
                    hk.transform(
                        lambda x, m: modules.TriangleAttention(ta_cfg, gc, name="triangle_attention_starting_node")(x, m)
                    )
                )
                x_s = jax.ShapeDtypeStruct((n_len, n_len, c_z), jnp.bfloat16)
                m_s = jax.ShapeDtypeStruct((n_len, n_len), jnp.float32)
                params_s = jax.eval_shape(fn.init, jax.random.PRNGKey(0), x_s, m_s)
                seen_cueq_shapes.clear()
                jax.eval_shape(fn.apply, params_s, x_s, m_s)
                dispatched_batches = {s[1] for s in seen_cueq_shapes}
                self.assertIn(chunk_sz, dispatched_batches, f"Missing regular shard {chunk_sz} for N={n_len}")
                self.assertIn(exp_rem, dispatched_batches, f"Missing remainder shard {exp_rem} for N={n_len}")
                self.assertTrue(all(s[3] == n_len and s[4] == d_head for s in seen_cueq_shapes))

            # 2. Numeric forward + VJP gradient parity on odd N=65 (r=1, D=32) and N=51 (r=19, D=16), both orientations
            orig_attn = self._snap["attn_call"]
            orig_ta = self._snap["ta_call"]
            for n_len, chunk_sz, d_head, attr_name in (
                (65, 32, 32, "triangle_attention_starting_node"),
                (51, 32, 16, "triangle_attention_ending_node"),
            ):
                cfg = copy.deepcopy(config.model_config("model_1_multimer"))
                gc_ref = copy.deepcopy(cfg.model.global_config)
                gc_ref.bfloat16 = True
                gc_ref.subbatch_size = None
                gc_ref.zero_init = False
                gc_chk = copy.deepcopy(gc_ref)
                gc_chk.subbatch_size = chunk_sz
                ta_cfg = copy.deepcopy(getattr(cfg.model.embeddings_and_evoformer.evoformer, attr_name))
                ta_cfg.num_head = 4
                c_z = 4 * d_head
                ta_cfg.key_dim = c_z
                ta_cfg.value_dim = c_z

                x = jax.random.normal(jax.random.PRNGKey(101), (n_len, n_len, c_z), jnp.bfloat16) * 0.2
                mask = jnp.ones((n_len, n_len), jnp.float32).at[n_len - 2 :, :].set(0.0).at[:, n_len - 2 :].set(0.0)

                # Reference unpatched unchunked stock
                patched_attn = modules.Attention.__call__
                patched_ta = modules.TriangleAttention.__call__
                modules.Attention.__call__ = orig_attn
                modules.TriangleAttention.__call__ = orig_ta
                fn_ref = hk.without_apply_rng(
                    hk.transform(lambda xx: modules.TriangleAttention(ta_cfg, gc_ref, name=attr_name)(xx, mask))
                )
                params = fn_ref.init(jax.random.PRNGKey(102), x)
                v_ref, g_ref = jax.value_and_grad(
                    lambda xx, pp: jnp.sum(fn_ref.apply(pp, xx)[: n_len - 2, : n_len - 2].astype(jnp.float32) ** 2),
                    argnums=(0, 1),
                )(x, params)

                # Patched flash-chunked with remainder shard
                modules.Attention.__call__ = patched_attn
                modules.TriangleAttention.__call__ = patched_ta
                fn_got = hk.without_apply_rng(
                    hk.transform(lambda xx: modules.TriangleAttention(ta_cfg, gc_chk, name=attr_name)(xx, mask))
                )
                seen_cueq_shapes.clear()
                v_got, g_got = jax.value_and_grad(
                    lambda xx, pp: jnp.sum(fn_got.apply(pp, xx)[: n_len - 2, : n_len - 2].astype(jnp.float32) ** 2),
                    argnums=(0, 1),
                )(x, params)
                self.assertIn(chunk_sz, {s[1] for s in seen_cueq_shapes})
                self.assertIn(n_len % chunk_sz, {s[1] for s in seen_cueq_shapes})
                self.assertAlmostEqual(float(v_got), float(v_ref), delta=max(0.05, 0.02 * abs(float(v_ref))))
                self.assertGreater(_cos_sim(g_got[0][: n_len - 2, : n_len - 2], g_ref[0][: n_len - 2, : n_len - 2]), 0.998)

            # 3. MSARowAttentionWithPairBias (S=2, N=65, subbatch_size=32) MUST NOT hijack cueq_tri_attn,
            #    even when wrapped in a misleading parent name containing "triangle_attention"!
            cfg = copy.deepcopy(config.model_config("model_1_multimer"))
            gc = cfg.model.global_config
            gc.bfloat16 = True
            gc.subbatch_size = 32
            gc.zero_init = False
            msa_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.msa_row_attention_with_pair_bias)
            msa_cfg.num_head = 4
            msa_cfg.key_dim = 128
            msa_cfg.value_dim = 128
            for mod_name in ("msa_row_attention_with_pair_bias", "fake_triangle_attention_wrapper"):
                with self.subTest(msa_parent_name=mod_name):
                    fn_msa = hk.without_apply_rng(
                        hk.transform(
                            lambda ma, mm, pa, _n=mod_name: modules.MSARowAttentionWithPairBias(
                                msa_cfg, gc, name=_n
                            )(ma, mm, pa)
                        )
                    )
                    ma_s = jax.ShapeDtypeStruct((2, 65, 128), jnp.bfloat16)
                    mm_s = jax.ShapeDtypeStruct((2, 65), jnp.float32)
                    pa_s = jax.ShapeDtypeStruct((65, 65, 64), jnp.bfloat16)
                    params_msa = jax.eval_shape(fn_msa.init, jax.random.PRNGKey(3), ma_s, mm_s, pa_s)
                    seen_cueq_shapes.clear()
                    jax.eval_shape(fn_msa.apply, params_msa, ma_s, mm_s, pa_s)
                    self.assertEqual(
                        seen_cueq_shapes,
                        [],
                        f"MSARowAttentionWithPairBias ({mod_name}) S=2 should not dispatch to cueq_tri_attn",
                    )

            # 4. With FREEBINDCRAFT_CUDA_FLASH_CHUNKS=0 and subbatch_size=4, cueq MUST NOT run (stock A/B)
            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "0"}, clear=False):
                gc_s4 = copy.deepcopy(cfg.model.global_config)
                gc_s4.bfloat16 = True
                gc_s4.subbatch_size = 4
                ta_cfg = copy.deepcopy(cfg.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node)
                ta_cfg.num_head = 4
                ta_cfg.key_dim = 128
                ta_cfg.value_dim = 128
                fn_s4 = hk.without_apply_rng(
                    hk.transform(lambda x, m: modules.TriangleAttention(ta_cfg, gc_s4)(x, m))
                )
                xs = jax.ShapeDtypeStruct((65, 65, 128), jnp.bfloat16)
                ms = jax.ShapeDtypeStruct((65, 65), jnp.float32)
                ps = jax.eval_shape(fn_s4.init, jax.random.PRNGKey(4), xs, ms)
                seen_cueq_shapes.clear()
                jax.eval_shape(fn_s4.apply, ps, xs, ms)
                self.assertEqual(seen_cueq_shapes, [])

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

        for fuse_projection_weights, equation, dtype in (
            (True, "ikc,jkc->ijc", jnp.bfloat16),
            (False, "kjc,kic->ijc", jnp.float16),
        ):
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

class TestW3PallasLayerNorm(unittest.TestCase):
    def setUp(self):
        self._ln_snap = _snapshot_ln_patch()

    def tearDown(self):
        _restore_ln_patch(self._ln_snap)

    def test_af2_fast_variance_adverse_row_centered_contract(self):
        """AF2 modules._layer_norm (use_fast_variance=True) gets accurate centered variance under Pallas."""
        row = np.full((1, 512), 1024.0, dtype=np.float32)
        row[0, 0] = 1020.0
        x_j = jnp.asarray(row, dtype=jnp.bfloat16)

        t = hk.without_apply_rng(hk.transform(lambda inp: modules._layer_norm(axis=-1, name="ln")(inp)))
        with patch.object(cuda_utils, "_is_cuda_backend", return_value=True), \
             patch.object(cuda_utils, "_is_cuda_device_eligible_for_pallas_ln", return_value=True), \
             patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FAST_KERNELS": "1", "FREEBINDCRAFT_CUDA_FUSED_LN": "1"}), \
             cuda_utils.cuda_layernorm_val_context(True):
            self.assertTrue(cuda_utils.enable_cuda_fused_layernorm(interpret=True))
            with patch.dict(os.environ, {"FREEBINDCRAFT_CUDA_FUSED_LN": "0"}, clear=False):
                params = t.init(jax.random.PRNGKey(0), x_j)
                y_stock_fast_var = t.apply(params, x_j)
            y_pallas_centered = t.apply(params, x_j)

        # Exact centered variance for 511 x 1024 + 1 x 1020 gives -511/sqrt(511) ~= -22.605 (bf16 -22.625),
        # whereas stock fast variance suffers catastrophic cancellation (~ -1264).
        self.assertLess(abs(float(y_pallas_centered[0, 0]) - (-22.625)), 0.25)
        self.assertGreater(abs(float(y_stock_fast_var[0, 0])), 100.0)
        self.assertTrue(bool(jnp.all(jnp.isfinite(y_pallas_centered))))

        # Also verify high-magnitude near-constant random rows across widths 64, 128, 256
        rng = np.random.default_rng(123)
        for c in (64, 128, 256):
            x_hi = jnp.asarray(1e4 + rng.standard_normal((12, c)) * 1e-1, dtype=jnp.bfloat16)
            s = jnp.ones((c,), dtype=jnp.float32)
            o = jnp.zeros((c,), dtype=jnp.float32)
            y_p = pallas_ln_cuda.pallas_layernorm_bf16(x_hi, s, o, interpret=True)
            y_r = _centered_ln_ref(x_hi, s, o)
            self.assertTrue(bool(jnp.all(jnp.isfinite(y_p))))
            self.assertGreater(_cos_sim(y_p, y_r), 0.999)

class Test1DPallasPairTransition(unittest.TestCase):
    """1D: Mode-A fused Pallas Triton BF16 PairTransition with 1-bit ReLU mask."""

    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()
        pt._PT_SELFTEST_CACHE.clear()

    def tearDown(self):
        pt._PT_SELFTEST_CACHE.clear()
        _restore_cuda_patch_state(self._snap)

    def test_fwd_save_mask_split_and_full_vjp_grad_parity(self):
        """Forward (save_mask=False/True) and all 7 VJP grads match reference across shapes & tiles."""
        cases = (
            (1, 64, 128, None, None),
            (17, 128, 512, 32, 64),
            (32, 64, 128, 32, 64),
            (64, 128, 512, 64, 64),
            (64, 128, 512, 64, 128),
            (73, 128, 512, 64, 64),
            (128, 128, 512, 128, 128),
        )
        interp = _use_pallas_interpret()
        for m, c, h, bm, bh in cases:
            with self.subTest(m=m, c=c, h=h, bm=bm, bh=bh):
                x, s, o, w1, b1, w2, b2, cot = _make_pt_inputs(m, c, h, seed=m + c + h)

                # Forward-only (save_mask=False)
                y_nomask = pt.pallas_transition_bf16(
                    x, s, o, w1, b1, w2, b2, block_m=bm, block_h=bh, interpret=interp
                )
                y_ref, mask_ref = pt.reference_pair_transition_bf16(x, s, o, w1, b1, w2, b2)
                self.assertEqual(y_nomask.shape, (m, c))
                self.assertEqual(y_nomask.dtype, jnp.bfloat16)
                self.assertGreater(_cos_sim(y_nomask, y_ref), 0.9999)

                # Direct fwd with save_mask=True matches both y and packed bitmask
                cfg = pt.resolve_transition_config(m, c, h)
                if bm is not None:
                    cfg = pt.TransitionKernelConfig(
                        block_m=bm,
                        block_h=bh or cfg.block_h,
                        num_warps=cfg.num_warps,
                        num_stages=pt._cap_num_stages_for_smem(bh or cfg.block_h, cfg.num_stages),
                        masked=(m % bm) != 0,
                    )
                y_mask, mask_k = pt._pallas_transition_fwd_impl(
                    x, s, o, w1, b1, w2, b2, eps=1e-5, save_mask=True, cfg=cfg, interpret=interp
                )
                np.testing.assert_array_equal(np.asarray(y_mask), np.asarray(y_nomask))
                self.assertEqual(mask_k.dtype, jnp.uint32)
                self.assertEqual(mask_k.shape, (m, h // 32))
                self.assertEqual(mask_k.shape, mask_ref.shape)

                # Differentiable value_and_grad across all 7 inputs
                def _loss_got(a, sc, of, _w1, _b1, _w2, _b2):
                    y = pt.pallas_transition_bf16(
                        a, sc, of, _w1, _b1, _w2, _b2, block_m=bm, block_h=bh, interpret=interp
                    )
                    return jnp.sum(y.astype(jnp.float32) * cot), y

                def _loss_ref(a, sc, of, _w1, _b1, _w2, _b2):
                    y, _ = pt.reference_pair_transition_bf16(a, sc, of, _w1, _b1, _w2, _b2)
                    return jnp.sum(y.astype(jnp.float32) * cot), y

                (val_g, y_g), grads_g = jax.value_and_grad(
                    _loss_got, argnums=tuple(range(7)), has_aux=True
                )(x, s, o, w1, b1, w2, b2)
                (val_r, y_r), grads_r = jax.value_and_grad(
                    _loss_ref, argnums=tuple(range(7)), has_aux=True
                )(x, s, o, w1, b1, w2, b2)

                loss_rtol = 5e-3 if not interp else 1e-3
                loss_atol = 5e-2 if not interp else 1e-2
                self.assertTrue(
                    np.isclose(float(val_g), float(val_r), rtol=loss_rtol, atol=loss_atol),
                    f"val_g={float(val_g)} vs val_r={float(val_r)}",
                )
                self.assertGreater(_cos_sim(y_g, y_r), 0.9999)
                names = ("dx", "dscale", "doffset", "dw1", "db1", "dw2", "db2")
                dtypes = (jnp.bfloat16, s.dtype, o.dtype, w1.dtype, b1.dtype, w2.dtype, b2.dtype)
                for name, gg, gr, dt in zip(names, grads_g, grads_r, dtypes):
                    self.assertEqual(gg.dtype, dt, name)
                    self.assertEqual(gg.shape, gr.shape, name)
                    self.assertTrue(bool(jnp.all(jnp.isfinite(gg))), f"{name} non-finite")
                    self.assertGreater(_cos_sim(gg, gr), 0.999, f"{name} cos_sim low")

        # High-magnitude near-constant row centered-variance stability
        m, c, h = 32, 128, 512
        row = np.full((m, c), 1024.0, dtype=np.float32)
        row[:, 0] = 1020.0
        x_hi = jnp.asarray(row, dtype=jnp.bfloat16)
        _, s, o, w1, b1, w2, b2, cot = _make_pt_inputs(m, c, h, seed=99)
        y_hi = pt.pallas_transition_bf16(x_hi, s, o, w1, b1, w2, b2, interpret=interp)
        y_hi_ref, _ = pt.reference_pair_transition_bf16(x_hi, s, o, w1, b1, w2, b2)
        self.assertTrue(bool(jnp.all(jnp.isfinite(y_hi))))
        self.assertGreater(_cos_sim(y_hi, y_hi_ref), 0.9999)
        dx_hi = jax.grad(
            lambda a: jnp.sum(pt.pallas_transition_bf16(a, s, o, w1, b1, w2, b2, interpret=interp).astype(jnp.float32) * cot)
        )(x_hi)
        self.assertTrue(bool(jnp.all(jnp.isfinite(dx_hi))))

class Test0ACueqDeadRowGuard(unittest.TestCase):
    def setUp(self):
        self._orig_selftest_ok = cuda_utils._CUEQ_SELFTEST_OK

    def tearDown(self):
        cuda_utils._CUEQ_SELFTEST_OK = self._orig_selftest_ok

    @staticmethod
    def _make_nan_on_all_false_cuex(seen_masks: list | None = None):
        """Stand-in cuex.triangle_attention that returns NaN on any all-False row (like real cuEq)."""
        def _tri_attn(q, k, v, bias, mask, scale=1.0):
            if seen_masks is not None:
                seen_masks.append(mask)
            qf = q.astype(jnp.float32)
            kf = k.astype(jnp.float32)
            vf = v.astype(jnp.float32)
            bf = bias.astype(jnp.float32)
            lg = jnp.einsum("bnhqd,bnhkd->bnhqk", qf * scale, kf) + bf
            lg = jnp.where(mask, lg, -jnp.inf)
            # Standard softmax on an all-(-inf) row yields NaN in both forward & backward!
            w = jax.nn.softmax(lg, axis=-1)
            out = jnp.einsum("bnhqk,bnhkd->bnhqd", w, vf).astype(q.dtype)
            lse = jnp.zeros(q.shape[:-1] + (1,), dtype=jnp.float32)
            max_v = jnp.zeros(q.shape[:-1] + (1,), dtype=jnp.float32)
            return out, lse, max_v

        return types.SimpleNamespace(triangle_attention=_tri_attn)

    def test_dead_row_guard_blocks_nan_and_nonzero_cotangent_leakage(self):
        self.assertEqual(cuda_utils._SELFTEST_SCHEMA_VERSION, "v4")
        rng = np.random.default_rng(42)
        s_len, n_rows, n_valid, n_heads = 19, 3, 2, 4
        mask_np = np.ones((1, n_rows, 1, 1, s_len), dtype=bool)
        mask_np[:, 1, :, :, s_len - 4 :] = False  # partially masked row
        mask_np[:, n_valid:, :, :, :] = False     # completely dead all-False row
        mask_j = jnp.asarray(mask_np)

        for d_head in (32, 16):
            for pad_kv8 in (False, True):
                with self.subTest(d_head=d_head, pad_kv8=pad_kv8):
                    scale = float(d_head) ** (-0.5)
                    q_j = jnp.asarray(rng.standard_normal((1, n_rows, n_heads, s_len, d_head)) * 0.2, jnp.bfloat16)
                    k_j = jnp.asarray(rng.standard_normal((1, n_rows, n_heads, s_len, d_head)) * 0.2, jnp.bfloat16)
                    v_j = jnp.asarray(rng.standard_normal((1, n_rows, n_heads, s_len, d_head)) * 0.2, jnp.bfloat16)
                    b_j = jnp.asarray(rng.standard_normal((1, 1, n_heads, s_len, s_len)) * 0.1, jnp.bfloat16)
                    # Deliberately NONZERO cotangent on BOTH live and dead rows!
                    w_np = rng.standard_normal((n_rows, n_heads, s_len, d_head)).astype(np.float32) * 2.5
                    w_np[n_valid:] = 10.0  # strong nonzero dead-row cotangent
                    w_j = jnp.asarray(w_np[None, ...], dtype=jnp.float32)

                    seen_masks: list = []
                    fake_cuex_eager = self._make_nan_on_all_false_cuex(seen_masks)
                    fake_cuex = self._make_nan_on_all_false_cuex(None)

                    # Confirm unguarded kernel DOES fail with NaN on this exact input!
                    raw_out, _, _ = fake_cuex.triangle_attention(q_j, k_j, v_j, b_j, mask_j, scale=scale)
                    self.assertTrue(bool(jnp.any(jnp.isnan(raw_out[0, n_valid:]))))

                    # Verify every row passed to cuex has >= 1 valid key (eager check avoids leaking JIT tracer)
                    _ = cuda_utils._cueq_triangle_attention_guarded(
                        q_j, k_j, v_j, b_j, mask_j, scale=scale, pad_kv8=pad_kv8, cuex_mod=fake_cuex_eager
                    )
                    self.assertTrue(bool(jnp.all(jnp.any(seen_masks[-1], axis=-1))))

                    def _guarded_loss(qq, kk, vv, bb):
                        out = cuda_utils._cueq_triangle_attention_guarded(
                            qq, kk, vv, bb, mask_j, scale=scale, pad_kv8=pad_kv8, cuex_mod=fake_cuex
                        )
                        return jnp.sum(out.astype(jnp.float32) * w_j), out

                    (y, full_out), grads = jax.jit(
                        jax.value_and_grad(_guarded_loss, argnums=(0, 1, 2, 3), has_aux=True)
                    )(q_j, k_j, v_j, b_j)

                    ref_y, ref_out, ref_grads = cuda_utils._numpy_tri_attn_ref(
                        np.asarray(q_j[0], dtype=np.float32),
                        np.asarray(k_j[0], dtype=np.float32),
                        np.asarray(v_j[0], dtype=np.float32),
                        np.asarray(b_j[0], dtype=np.float32),
                        mask_np[0],
                        scale=scale,
                        w_loss=w_np,
                    )
                    self.assertTrue(bool(jnp.isfinite(y)))
                    self.assertTrue(bool(jnp.all(jnp.isfinite(full_out))))
                    for g in grads:
                        self.assertTrue(bool(jnp.all(jnp.isfinite(g))))
                    # Dead-row output and dead-row Q/K/V grads must be identically 0.0
                    self.assertEqual(float(np.max(np.abs(np.asarray(full_out[0, n_valid:], dtype=np.float32)))), 0.0)
                    for g_arr in grads[:3]:
                        self.assertEqual(float(np.max(np.abs(np.asarray(g_arr[0, n_valid:], dtype=np.float32)))), 0.0)
                    # Live-only dBias check: zeroing w_np[n_valid:] produces bit-identical dBias!
                    w_zero_dead = w_j.at[:, n_valid:].set(0.0)
                    _, grads_zero_dead = jax.jit(
                        jax.value_and_grad(
                            lambda qq, kk, vv, bb: jnp.sum(
                                cuda_utils._cueq_triangle_attention_guarded(
                                    qq, kk, vv, bb, mask_j, scale=scale, pad_kv8=pad_kv8, cuex_mod=fake_cuex
                                ).astype(jnp.float32)
                                * w_zero_dead
                            ),
                            argnums=(0, 1, 2, 3),
                        )
                    )(q_j, k_j, v_j, b_j)
                    np.testing.assert_array_equal(np.asarray(grads[3]), np.asarray(grads_zero_dead[3]))
                    # Reference parity across all rows (including dead rows == 0)
                    self.assertLessEqual(float(np.max(np.abs(np.asarray(full_out[0], dtype=np.float32) - ref_out))), 5e-2)
                    self.assertAlmostEqual(float(y), ref_y, delta=max(2e-2, 5e-2 * abs(ref_y)))
                    for g, rg in zip(grads, ref_grads):
                        self.assertGreater(_cos_sim(np.asarray(g[0], dtype=np.float32), rg), 0.995)

class Test0BFiniteGradGuardAndRollback(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        colabdesign_utils._install_colabdesign_runtime_optimizations()

    def test_guarded_opt_step_and_padded_step_freeze_on_nan_inf_and_overflow(self):
        import optax

        rng = np.random.default_rng(7)
        for opt_name in ("sgd", "adam"):
            for bad_val in (float("nan"), float("inf"), float("-inf")):
                with self.subTest(opt=opt_name, bad_val=bad_val):
                    tx = getattr(optax, opt_name)(1.0)
                    p0 = {"seq": jnp.asarray(rng.standard_normal((1, 8, 20)).astype(np.float32) * 0.2)}
                    s0 = tx.init(p0)
                    g_ok = {"seq": jnp.asarray(rng.standard_normal((1, 8, 20)).astype(np.float32) * 0.1)}

                    # Legacy 3-tuple signature remains intact
                    legacy_fn = design_loop.get_jitted_opt_step(opt_name, norm_seq_grad=True, cdu_mod=colabdesign_utils)
                    out_legacy = legacy_fn(s0, g_ok, p0, np.float32(0.05))
                    self.assertEqual(len(out_legacy), 3)

                    guarded_fn = design_loop.get_jitted_opt_step(
                        opt_name, norm_seq_grad=True, return_valid=True, cdu_mod=colabdesign_utils
                    )
                    s1, g1_out, p1, v1 = guarded_fn(s0, g_ok, p0, np.float32(0.05))
                    self.assertIsInstance(v1, jax.Array)
                    self.assertEqual(v1.dtype, jnp.bool_)
                    self.assertTrue(bool(v1))
                    np.testing.assert_allclose(np.asarray(p1["seq"]), np.asarray(out_legacy[2]["seq"]), atol=1e-7)

                    # Inject bad grad -> freezes (p1, s1) bit-for-bit on device & zeroes out_grad
                    g_bad = {"seq": g_ok["seq"].at[0, 3, 5].set(bad_val)}
                    s2, g2_out, p2, v2 = guarded_fn(s1, g_bad, p1, np.float32(0.05))
                    self.assertFalse(bool(v2))
                    np.testing.assert_array_equal(np.asarray(p2["seq"]), np.asarray(p1["seq"]))
                    np.testing.assert_array_equal(np.asarray(g2_out["seq"]), np.zeros_like(np.asarray(g2_out["seq"])))
                    for a, e in zip(jax.tree_util.tree_leaves(s2), jax.tree_util.tree_leaves(s1)):
                        np.testing.assert_array_equal(np.asarray(a), np.asarray(e))

                    # Post-update overflow (finite grad & finite params near FLT_MAX, huge lr -> inf) caught and frozen!
                    p_near_max = {
                        "seq": jnp.where(
                            g_ok["seq"] >= 0,
                            jnp.asarray(-3.0e38, dtype=jnp.float32),
                            jnp.asarray(3.0e38, dtype=jnp.float32),
                        )
                    }
                    s3, g3_out, p3, v3 = guarded_fn(s1, g_ok, p_near_max, np.float32(3.0e38))
                    self.assertFalse(bool(v3))
                    np.testing.assert_array_equal(np.asarray(p3["seq"]), np.asarray(p_near_max["seq"]))
                    for a, e in zip(jax.tree_util.tree_leaves(s3), jax.tree_util.tree_leaves(s1)):
                        np.testing.assert_array_equal(np.asarray(a), np.asarray(e))

        # Padded guarded step ignores NaN on dead slots (> real_b) and rejects NaN on live slots!
        tx_adam = optax.adam(1.0)
        p_pad = {"seq": jnp.zeros((1, 10, 20), dtype=jnp.float32)}
        s_pad = tx_adam.init(p_pad)
        mask = jnp.asarray([1, 1, 1, 1, 1, 1, 0, 0, 0, 0], dtype=jnp.float32)
        pad_fn = design_loop.get_jitted_padded_opt_step(
            "adam", norm_seq_grad=True, return_valid=True, cdu_mod=colabdesign_utils
        )
        g_dead_nan = {"seq": jnp.full((1, 10, 20), 0.1, dtype=jnp.float32).at[0, 8, 1].set(jnp.nan)}
        s_a, _, p_a, v_a = pad_fn(s_pad, g_dead_nan, p_pad, np.float32(0.05), mask)
        self.assertTrue(bool(v_a))
        self.assertEqual(float(np.max(np.abs(np.asarray(p_a["seq"])[:, 6:, :]))), 0.0)
        self.assertTrue(bool(jnp.all(jnp.isfinite(p_a["seq"]))))

        g_live_nan = {"seq": jnp.full((1, 10, 20), 0.1, dtype=jnp.float32).at[0, 2, 1].set(jnp.nan)}
        s_b, g_b, p_b, v_b = pad_fn(s_a, g_live_nan, p_a, np.float32(0.05), mask)
        self.assertFalse(bool(v_b))
        np.testing.assert_array_equal(np.asarray(p_b["seq"]), np.asarray(p_a["seq"]))
        for a, e in zip(jax.tree_util.tree_leaves(s_b), jax.tree_util.tree_leaves(s_a)):
            np.testing.assert_array_equal(np.asarray(a), np.asarray(e))

class TestSM90TriAttnMasksParityChunkBAndVmap(unittest.TestCase):
    """Forward + VJP parity, dead-row isolation, kv_perm, chunk_b scan, sequential_vmap, and cuda_utils wiring."""

    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()
        cuda_triattn_sm90._make_sm90_cudnn_tri_attn_op.cache_clear()

    def tearDown(self):
        _restore_cuda_patch_state(self._snap)
        cuda_triattn_sm90._make_sm90_cudnn_tri_attn_op.cache_clear()

    def test_kv_perm_interior_gap_fwd_bwd_parity_and_zero_gather_on_prefix(self):
        rng = np.random.default_rng(707)
        s_len, n_heads, d_head = 24, 4, 16
        scale = float(d_head) ** (-0.5)

        # Multi-chain interior gaps: [1]*6 + [0]*4 + [1]*8 + [0]*2 + [1]*2 + [0]*2
        seq_mask_np = np.array([1] * 6 + [0] * 4 + [1] * 8 + [0] * 2 + [1] * 2 + [0] * 2, dtype=bool)
        is_prefix, needs_perm, perm_np = cuda_triattn_sm90.analyze_prefix_or_kv_perm(seq_mask_np)
        self.assertEqual((is_prefix, needs_perm), (False, True))
        pair_mask_np = seq_mask_np[:, None] & seq_mask_np[None, :]
        dead_rows = np.flatnonzero(~seq_mask_np)

        q_j = jnp.asarray(rng.standard_normal((s_len, s_len, n_heads, d_head)) * 0.25, dtype=jnp.bfloat16)
        k_j = jnp.asarray(rng.standard_normal((s_len, s_len, n_heads, d_head)) * 0.25, dtype=jnp.bfloat16)
        v_j = jnp.asarray(rng.standard_normal((s_len, s_len, n_heads, d_head)) * 0.25, dtype=jnp.bfloat16)
        b_j = jnp.asarray(rng.standard_normal((1, n_heads, s_len, s_len)) * 0.15, dtype=jnp.bfloat16)
        w_np = rng.standard_normal((s_len, s_len, n_heads, d_head)).astype(np.float32) * 0.4
        w_j = jnp.asarray(w_np, dtype=jnp.float32)
        mask_j = jnp.asarray(pair_mask_np)
        perm_j = jnp.asarray(perm_np, dtype=jnp.int32)

        def _loss(qq, kk, vv, bb):
            out = cuda_triattn_sm90.cudnn_sm90_triangle_attention_guarded(
                qq, kk, vv, bb, mask_j, scale=scale, kv_perm=perm_j, attn_fn=cuda_triattn_sm90.pure_jax_sdpa_ref
            )
            return jnp.sum(out.astype(jnp.float32) * w_j), out

        (loss_val, out), (dq, dk, dv, db) = jax.jit(
            jax.value_and_grad(_loss, argnums=(0, 1, 2, 3), has_aux=True)
        )(q_j, k_j, v_j, b_j)

        ref_y, ref_out, (ref_dq, ref_dk, ref_dv, ref_db) = _numpy_tri_attn_ref(
            np.transpose(np.asarray(q_j, np.float32), (0, 2, 1, 3)),
            np.transpose(np.asarray(k_j, np.float32), (0, 2, 1, 3)),
            np.transpose(np.asarray(v_j, np.float32), (0, 2, 1, 3)),
            np.asarray(b_j, np.float32),
            pair_mask_np[:, None, None, :],
            scale=scale,
            w_loss=np.transpose(w_np, (0, 2, 1, 3)),
        )
        self.assertLessEqual(abs(float(loss_val) - ref_y), max(2e-2, 5e-2 * abs(ref_y)))
        self.assertGreater(_cos_sim(np.transpose(np.asarray(out, np.float32), (0, 2, 1, 3)), ref_out), 0.999)
        self.assertGreater(_cos_sim(np.transpose(np.asarray(dq, np.float32), (0, 2, 1, 3)), ref_dq), 0.998)
        self.assertGreater(_cos_sim(np.transpose(np.asarray(dk, np.float32), (0, 2, 1, 3)), ref_dk), 0.998)
        self.assertGreater(_cos_sim(np.transpose(np.asarray(dv, np.float32), (0, 2, 1, 3)), ref_dv), 0.998)
        self.assertGreater(_cos_sim(np.asarray(db, np.float32), ref_db), 0.998)
        # Dead rows are strictly zero in output and dq/dk/dv
        self.assertEqual(float(np.max(np.abs(np.asarray(out[dead_rows], np.float32)))), 0.0)
        self.assertEqual(float(np.max(np.abs(np.asarray(dq[dead_rows], np.float32)))), 0.0)
        self.assertEqual(float(np.max(np.abs(np.asarray(dk[dead_rows], np.float32)))), 0.0)
        self.assertEqual(float(np.max(np.abs(np.asarray(dv[dead_rows], np.float32)))), 0.0)

        # Prefix path (kv_perm=None) takes ZERO jnp.take calls!
        prefix_mask = jnp.ones((s_len, s_len), dtype=jnp.bool_)
        take_calls = []
        orig_take = jnp.take

        def _spy_take(*args, **kwargs):
            take_calls.append(True)
            return orig_take(*args, **kwargs)

        with patch.object(jnp, "take", side_effect=_spy_take):
            _ = cuda_triattn_sm90.cudnn_sm90_triangle_attention_guarded(
                q_j, k_j, v_j, b_j, prefix_mask, scale=scale, kv_perm=None, attn_fn=cuda_triattn_sm90.pure_jax_sdpa_ref
            )
        self.assertEqual(take_calls, [], "Contiguous prefix path must perform zero jnp.take gathers!")

if __name__ == "__main__":
    unittest.main()
