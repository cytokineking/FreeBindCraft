"""GPU regression checks for the Metal alignment implementation.

These small numerical tests cover degenerate/reflected/batched structures and
derivatives that one end-to-end design cannot reliably exercise. Run with:
JAX_PLATFORMS=metal .venv-metaljax/bin/python -m unittest discover -s tests
"""
import os
import unittest
import numpy as np
import jax
import jax.numpy as jnp
from functions.metal_utils import (
    clear_metal_cache,
    enable_metal_alignment,
    enable_metal_fast_kernels,
    enable_metal_threefry,
    metal_effective_flash_info,
    metal_plugin_capabilities,
    metal_plugin_capability_flags,
    metal_plugin_has_fbc_kernels,
    metal_plugin_has_flash_attn,
    metal_plugin_has_flash_qkvg,
    metal_plugin_has_nax,
    metal_plugin_has_r2_nax,
    metal_plugin_has_r2_portable,
    metal_plugin_has_simdgroup_flash,
    metal_rot_to_quat,
    metal_simdgroup_flash_opt_in,
)
from colabdesign.shared import protein
from colabdesign.af.alphafold.model import quat_affine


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

    def test_rotation_quaternion_roundtrip(self):
        rng = np.random.default_rng(7)
        q = rng.normal(size=(40, 4)).astype(np.float32)
        q[:4] = np.eye(4)
        q /= np.linalg.norm(q, axis=-1, keepdims=True)
        def roundtrip(q):
            rot = quat_affine.quat_to_rot(q)
            return metal_rot_to_quat(rot)
        got = np.asarray(jax.jit(roundtrip)(jnp.array(q)))
        np.testing.assert_allclose(np.abs(np.sum(got*q, axis=-1)), 1., atol=2e-5)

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

    def test_frame_conversion_gradient(self):
        # Identity and 180-degree rotations have degenerate *lower* eigenvalues.
        # The selected eigenvector still has a unique derivative in these cases.
        rng = np.random.default_rng(31)
        rotations = np.stack([np.eye(3), np.diag([1., -1., -1.])]).astype(np.float32)
        directions = rng.normal(size=rotations.shape).astype(np.float32)
        weight = rng.normal(size=(3,3)).astype(np.float32)
        def loss(matrices):
            q = metal_rot_to_quat(matrices, unstack_inputs=True)
            rot = quat_affine.quat_to_rot(q)
            rot = jnp.stack([jnp.stack(row, axis=-1) for row in rot], axis=-2)
            return jnp.sum(rot * weight)
        grad = np.asarray(jax.jit(jax.grad(loss))(jnp.array(rotations)))
        # A central difference checks the derivative of the full frame conversion.
        eps = 0.002
        fd = (float(loss(rotations+eps*directions)) - float(loss(rotations-eps*directions)))/(2*eps)
        np.testing.assert_allclose(np.sum(grad*directions), fd, atol=2e-3, rtol=2e-3)

    def test_host_decomposition_is_rejected(self):
        with self.assertRaisesRegex(NotImplementedError, 'Host linear algebra'):
            jax.jit(jnp.linalg.eigh)(jnp.eye(3))

    def test_clear_metal_cache_preserves_live_arrays(self):
        live = jnp.arange(128, dtype=jnp.float32) * 2.5
        jax.block_until_ready(live)
        clear_metal_cache()
        np.testing.assert_array_equal(np.asarray(live), np.arange(128, dtype=np.float32) * 2.5)

    def test_threefry_bit_exact_when_plugin_supported(self):
        if not metal_plugin_has_fbc_kernels():
            self.skipTest('requires MetalJAX plugin with metal_threefry2x32_ffi')
        from jax._src.random import threefry2x32 as tf
        k1 = jnp.asarray([12345, 67890, 0xDEADBEEF], dtype=jnp.uint32)
        k2 = jnp.asarray([54321, 98765, 0xCAFEBABE], dtype=jnp.uint32)
        x1 = jnp.asarray([0, 1, 42], dtype=jnp.uint32)
        x2 = jnp.asarray([7, 8, 99], dtype=jnp.uint32)
        ref = jax.jit(lambda a, b, c, d: tf._threefry2x32_lowering(a, b, c, d, use_rolled_loops=False))(k1, k2, x1, x2)
        self.assertTrue(enable_metal_threefry())
        got = jax.jit(tf.threefry2x32_p.bind)(k1, k2, x1, x2)
        np.testing.assert_array_equal(np.asarray(got[0]), np.asarray(ref[0]))
        np.testing.assert_array_equal(np.asarray(got[1]), np.asarray(ref[1]))
        # Also verify scalar key + broadcast counter + split/fold_in
        sk1 = jnp.asarray(0x12345678, dtype=jnp.uint32)
        sk2 = jnp.asarray(0x9ABCDEF0, dtype=jnp.uint32)
        ref_b = jax.jit(lambda a, b, c, d: tf._threefry2x32_lowering(a, b, c, d, use_rolled_loops=False))(sk1, sk2, x1, x2)
        got_b = jax.jit(tf.threefry2x32_p.bind)(sk1, sk2, x1, x2)
        np.testing.assert_array_equal(np.asarray(got_b[0]), np.asarray(ref_b[0]))
        np.testing.assert_array_equal(np.asarray(got_b[1]), np.asarray(ref_b[1]))
        skeys = jax.jit(lambda k: jax.random.split(jax.random.fold_in(k, 7), 4))(jax.random.PRNGKey(99))
        self.assertEqual(skeys.shape[0], 4)

    def test_plugin_capabilities_and_nax_gating(self):
        caps = metal_plugin_capabilities()
        flags = metal_plugin_capability_flags(caps)
        info = metal_effective_flash_info(caps=caps)
        self.assertGreaterEqual(caps, 0)
        self.assertEqual(metal_plugin_has_fbc_kernels(), bool(caps & 0x1))
        self.assertEqual(metal_plugin_has_nax(), (caps & 0x12) == 0x12)
        self.assertEqual(metal_plugin_has_r2_portable(), bool(caps & 0x4))
        self.assertEqual(metal_plugin_has_r2_nax(), (caps & 0x1a) == 0x1a)
        self.assertEqual(metal_plugin_has_simdgroup_flash(), (caps & 0x30) == 0x30)
        expected_flash = metal_plugin_has_nax() or (
            metal_plugin_has_simdgroup_flash() and metal_simdgroup_flash_opt_in()
        )
        expected_qkvg = metal_plugin_has_r2_nax() or (
            metal_plugin_has_simdgroup_flash() and metal_simdgroup_flash_opt_in()
        )
        self.assertEqual(metal_plugin_has_flash_attn(), expected_flash)
        self.assertEqual(metal_plugin_has_flash_qkvg(), expected_qkvg)
        self.assertEqual(flags['simdgroup_flash'], (caps & 0x30) == 0x30)
        self.assertEqual(flags['flash_attn'], expected_flash)
        self.assertEqual(info['eligible'], expected_flash)
        if os.environ.get('MLX_METAL_GPU_ARCH', '').startswith('applegpu_g16'):
            self.assertFalse(metal_plugin_has_nax())
            self.assertFalse(metal_plugin_has_r2_nax())

    def test_fast_kernels_enable_and_match_reference(self):
        import haiku as hk
        from colabdesign.af.alphafold.model import common_modules, config, modules
        from functions.metal_utils import _metal_flash_tri_attn, _metal_flash_tri_attn_qkvg

        cfg = config.model_config('model_1_multimer')
        gc = cfg.model.global_config
        gc.bfloat16 = True
        gc.subbatch_size = None
        gc.use_remat = False
        gc.zero_init = False
        ec = cfg.model.embeddings_and_evoformer.evoformer
        tc = cfg.model.embeddings_and_evoformer.template.template_pair_stack

        # Odd N=17 tests ragged partial tiles across every module!
        n = 17
        pair = jax.random.normal(jax.random.PRNGKey(10), (n, n, 128), jnp.bfloat16)
        pmask = jnp.ones((n, n), jnp.float32).at[:, -2:].set(0.0)
        tpair = jax.random.normal(jax.random.PRNGKey(12), (n, n, 64), jnp.bfloat16)
        msa = jax.random.normal(jax.random.PRNGKey(13), (2, n, 256), jnp.bfloat16)
        mmask = jnp.ones((2, n), jnp.float32).at[:, -2:].set(0.0)
        cot = jax.random.normal(jax.random.PRNGKey(11), (n, n, 128), jnp.bfloat16)
        tcot = jax.random.normal(jax.random.PRNGKey(14), (n, n, 64), jnp.bfloat16)

        specs = [
            ('layernorm', lambda p, pm: common_modules.LayerNorm(axis=[-1], create_scale=True, create_offset=True)(p), (pair, pmask), cot),
            ('transition', lambda p, pm: modules.Transition(ec.pair_transition, gc)(p, pm), (pair, pmask), cot),
            ('tri_mul_out', lambda p, pm: modules.TriangleMultiplication(ec.triangle_multiplication_outgoing, gc)(p, pm), (pair, pmask), cot),
            ('tri_mul_in', lambda p, pm: modules.TriangleMultiplication(ec.triangle_multiplication_incoming, gc)(p, pm), (pair, pmask), cot),
            ('tri_attn_start', lambda p, pm: modules.TriangleAttention(ec.triangle_attention_starting_node, gc)(p, pm), (pair, pmask), cot),
            ('tri_attn_end', lambda p, pm: modules.TriangleAttention(ec.triangle_attention_ending_node, gc)(p, pm), (pair, pmask), cot),
            ('template_attn_d16', lambda p, pm: modules.TriangleAttention(tc.triangle_attention_starting_node, gc)(p, pm), (tpair, pmask), tcot),
            ('opm', lambda m, mm: modules.OuterProductMean(ec.outer_product_mean, gc, num_output_channel=128)(m, mm), (msa, mmask), cot),
        ]

        # Capture unpatched reference outputs & gradients before enabling patches.
        refs = {}
        for name, fn, args_in, g_out in specs:
            t = hk.transform(fn)
            params = t.init(jax.random.PRNGKey(0), *args_in)
            params = jax.tree_util.tree_map(
                lambda a, i: jax.random.normal(jax.random.PRNGKey(100 + i), a.shape, a.dtype) * 0.08,
                params,
                jax.tree_util.tree_unflatten(
                    jax.tree_util.tree_structure(params),
                    list(range(len(jax.tree_util.tree_leaves(params)))),
                ),
            )
            y_ref = np.asarray(jax.jit(t.apply)(params, jax.random.PRNGKey(1), *args_in), dtype=np.float64)
            dx_ref = np.asarray(
                jax.jit(jax.grad(lambda x: jnp.sum(t.apply(params, jax.random.PRNGKey(1), x, args_in[1]).astype(jnp.float32) * g_out.astype(jnp.float32))))(args_in[0]),
                dtype=np.float64,
            )
            refs[name] = (params, y_ref, dx_ref)

        # Save originals so monkey-patches do not leak across test methods.
        from functions.af2_graph_patches import (
            restore_af2_graph_patch_state,
            snapshot_af2_graph_patch_state,
        )

        graph_snap = snapshot_af2_graph_patch_state()
        orig_methods = [
            (common_modules.LayerNorm, common_modules.LayerNorm.__call__, '_fbc_ln_patched'),
            (modules.Attention, modules.Attention.__call__, '_fbc_flash_patched'),
            (modules.TriangleMultiplication, modules.TriangleMultiplication.__call__, '_fbc_tm_patched'),
            (modules.Transition, modules.Transition.__call__, '_fbc_trans_patched'),
        ]
        def _restore_patched():
            for cls, orig_fn, flag in orig_methods:
                cls.__call__ = orig_fn
                if hasattr(cls, flag):
                    delattr(cls, flag)
            restore_af2_graph_patch_state(graph_snap)
        self.addCleanup(_restore_patched)

        enabled = enable_metal_fast_kernels()
        self.assertTrue(enabled.get('fast_opm'))
        self.assertTrue(enabled.get('transition'))
        if metal_plugin_has_fbc_kernels():
            self.assertTrue(enabled.get('threefry'))
            self.assertTrue(enabled.get('haiku_ln'))
            self.assertTrue(enabled.get('tri_mul'))
        self.assertEqual(bool(enabled.get('flash_attn')), metal_plugin_has_flash_attn())

        for name, fn, args_in, g_out in specs:
            params, y_ref, dx_ref = refs[name]
            t = hk.transform(fn)
            y_got = np.asarray(jax.jit(t.apply)(params, jax.random.PRNGKey(1), *args_in), dtype=np.float64)
            dx_got = np.asarray(
                jax.jit(jax.grad(lambda x: jnp.sum(t.apply(params, jax.random.PRNGKey(1), x, args_in[1]).astype(jnp.float32) * g_out.astype(jnp.float32))))(args_in[0]),
                dtype=np.float64,
            )
            y_cos = float(np.dot(y_ref.ravel(), y_got.ravel()) / (np.linalg.norm(y_ref) * np.linalg.norm(y_got)))
            dx_cos = float(np.dot(dx_ref.ravel(), dx_got.ravel()) / (np.linalg.norm(dx_ref) * np.linalg.norm(dx_got)))
            self.assertGreater(y_cos, 0.9995, f'{name} fwd cos={y_cos}')
            self.assertGreater(dx_cos, 0.9990, f'{name} bwd cos={dx_cos}')

        # Verify N < 16 fallback and subbatch_size=4 (chunked hk.scan) fallback fwd+bwd run cleanly and stay finite.
        p12 = jax.random.normal(jax.random.PRNGKey(20), (12, 12, 128), jnp.bfloat16)
        m12 = jnp.ones((12, 12), jnp.float32)
        t12 = hk.transform(lambda p, pm: modules.TriangleAttention(ec.triangle_attention_starting_node, gc)(p, pm))
        pr12 = t12.init(jax.random.PRNGKey(21), p12, m12)
        self.assertTrue(bool(jnp.all(jnp.isfinite(jax.jit(t12.apply)(pr12, jax.random.PRNGKey(22), p12, m12)))))

        gc_chunk = config.model_config('model_1_multimer').model.global_config
        gc_chunk.bfloat16 = True
        gc_chunk.subbatch_size = 4
        gc_chunk.use_remat = False
        gc_chunk.zero_init = False
        p17_c = jax.random.normal(jax.random.PRNGKey(23), (17, 17, 128), jnp.bfloat16)
        m17_c = jnp.ones((17, 17), jnp.float32)
        def _chunked_block(p, pm):
            p = modules.TriangleAttention(ec.triangle_attention_starting_node, gc_chunk)(p, pm)
            p = modules.Transition(ec.pair_transition, gc_chunk)(p, pm)
            return jnp.sum(p.astype(jnp.float32) ** 2)
        t_chunk = hk.transform(_chunked_block)
        pr_chunk = t_chunk.init(jax.random.PRNGKey(24), p17_c, m17_c)
        c_loss, c_grad = jax.jit(
            jax.value_and_grad(lambda x: t_chunk.apply(pr_chunk, jax.random.PRNGKey(25), x, m17_c))
        )(p17_c)
        self.assertTrue(bool(jnp.isfinite(c_loss)) and float(c_loss) > 0.0)
        self.assertTrue(bool(jnp.all(jnp.isfinite(c_grad))) and float(jnp.max(jnp.abs(c_grad))) > 0.0)

        if metal_plugin_has_flash_attn():
            # B3 regression: all-masked row must produce exact uniform 1/N dV, NOT 1.0!
            nm = 32
            q0 = jnp.zeros((1, nm, 1, 32), jnp.bfloat16)
            k0 = jnp.zeros((1, nm, 1, 32), jnp.bfloat16)
            v0 = jax.random.normal(jax.random.PRNGKey(30), (1, nm, 1, 32), jnp.bfloat16)
            all_masked = jnp.full((1, 1, 1, nm), -1e9, jnp.bfloat16)
            bias0 = jnp.zeros((1, nm, nm), jnp.bfloat16)
            g_one = jnp.zeros((1, nm, 1, 32), jnp.bfloat16).at[0, 0, 0, :].set(1.0)
            _, _, dv_got, db_got = jax.jit(
                jax.grad(lambda q, k, v, b: jnp.sum(_metal_flash_tri_attn(q, k, v, all_masked, b).astype(jnp.float32) * g_one.astype(jnp.float32)), argnums=(0, 1, 2, 3))
            )(q0, k0, v0, bias0)
            np.testing.assert_allclose(np.asarray(dv_got, dtype=np.float32), 1.0 / nm, rtol=2e-2, atol=2e-3)
            np.testing.assert_allclose(np.asarray(db_got, dtype=np.float32), 0.0, atol=1e-5)

            # B2 regression: large (>65504) and tiny (<1e-6) dBias partials must neither overflow nor underflow to 0!
            q2 = jax.random.normal(jax.random.PRNGKey(31), (8, 16, 1, 32), jnp.bfloat16) * 0.2
            k2 = jax.random.normal(jax.random.PRNGKey(32), (8, 16, 1, 32), jnp.bfloat16) * 0.2
            v2 = jax.random.normal(jax.random.PRNGKey(33), (8, 16, 1, 32), jnp.bfloat16) * 0.2
            m2 = jnp.zeros((8, 1, 1, 16), jnp.bfloat16)
            b2 = jnp.zeros((1, 16, 16), jnp.bfloat16)
            g_big = jax.random.normal(jax.random.PRNGKey(34), (8, 16, 1, 32), jnp.bfloat16) * 1e6
            db_big = jax.jit(jax.grad(lambda b: jnp.sum(_metal_flash_tri_attn(q2, k2, v2, m2, b).astype(jnp.float32) * g_big.astype(jnp.float32))))(b2)
            self.assertTrue(bool(jnp.all(jnp.isfinite(db_big))))
            self.assertGreater(float(jnp.max(jnp.abs(db_big))), 65504.0)
            g_tiny = jax.random.normal(jax.random.PRNGKey(35), (8, 16, 1, 32), jnp.bfloat16) * 1e-10
            db_tiny = jax.jit(jax.grad(lambda b: jnp.sum(_metal_flash_tri_attn(q2, k2, v2, m2, b).astype(jnp.float32) * g_tiny.astype(jnp.float32))))(b2)
            self.assertTrue(bool(jnp.all(jnp.isfinite(db_tiny))))
            self.assertGreater(float(jnp.max(jnp.abs(db_tiny))), 0.0)

            # Verify QKVG D=16 on all-masked row too when QKVG Flash supported
            if metal_plugin_has_flash_qkvg():
                qkvg0 = jnp.zeros((1, nm, 4, 1, 16), jnp.bfloat16)
                gb0 = jnp.zeros((1, 16), jnp.bfloat16)  # sigmoid(0) = 0.5
                g16 = jnp.zeros((1, nm, 1, 16), jnp.bfloat16).at[0, 0, 0, :].set(1.0)
                dqkvg0, db0 = jax.jit(
                    jax.grad(lambda x, b: jnp.sum(_metal_flash_tri_attn_qkvg(x, gb0, all_masked, b).astype(jnp.float32) * g16.astype(jnp.float32)), argnums=(0, 1))
                )(qkvg0, bias0)
                # Gated with sigmoid(0)=0.5 -> dV = 0.5 / nm
                np.testing.assert_allclose(np.asarray(dqkvg0[:, :, 2, :, :], dtype=np.float32), 0.5 / nm, rtol=2e-2, atol=2e-3)
                np.testing.assert_allclose(np.asarray(db0, dtype=np.float32), 0.0, atol=1e-5)


if __name__ == '__main__':
    unittest.main()
