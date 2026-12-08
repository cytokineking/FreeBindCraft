# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Small-matrix alignment operations and accelerated Metal kernels for JAX Metal.

Apple's jax-metal lacks eigh/SVD; metaljax otherwise uses host LAPACK for them.
Use cyclic Jacobi rotations for the 4x4 symmetric quaternion problem instead;
all arithmetic stays on the GPU. When running on a MetalJAX plugin that exports
FreeBindCraft's custom Metal kernels, this module also wires bit-exact 1-dispatch
Threefry2x32, M5 NAX Flash Triangle Attention, 1-dispatch Haiku LayerNorm
fwd+bwd, fused Triangle Multiplication core, and shallow-MSA bilinear OPM, plus
safe MLX allocator cache release (`clear_metal_cache`).
"""
import ctypes
from functools import partial
import os
import jax
import jax.numpy as jnp

_CLEAR_CACHE_FN = None
_PLUGIN_FBC_CAPS = None


def _jacobi4(matrix):
    """Diagonalize a batch of symmetric 4x4 matrices using eight sweeps."""
    eye = jnp.broadcast_to(jnp.eye(4, dtype=matrix.dtype), matrix.shape)

    def sweep(_, state):
        a, vectors = state
        for p, q in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
            off = a[..., p, q]
            theta = 0.5 * jnp.arctan2(2 * off, a[..., q, q] - a[..., p, p])
            theta = jnp.where(off == 0, 0, theta)
            c, s = jnp.cos(theta), jnp.sin(theta)
            rotation = eye.at[..., p, p].set(c).at[..., q, q].set(c)
            rotation = rotation.at[..., p, q].set(s).at[..., q, p].set(-s)
            a = rotation.swapaxes(-1, -2) @ a @ rotation
            vectors = vectors @ rotation
        return a, vectors

    diagonal, vectors = jax.lax.fori_loop(0, 8, sweep, (matrix, eye))
    return jnp.diagonal(diagonal, axis1=-2, axis2=-1), vectors


@jax.custom_jvp
def _largest_eigenvector(matrix):
    values, vectors = _jacobi4(matrix)
    index = jnp.argmax(values, axis=-1)
    return jnp.take_along_axis(vectors, index[..., None, None], axis=-1)[..., 0]


@_largest_eigenvector.defjvp
def _largest_eigenvector_jvp(primals, tangents):
    (matrix,), (tangent,) = primals, tangents
    values, vectors = _jacobi4(matrix)
    index = jnp.argmax(values, axis=-1)
    vector = jnp.take_along_axis(vectors, index[..., None, None], axis=-1)[..., 0]
    value = jnp.take_along_axis(values, index[..., None], axis=-1)
    gap = value - values
    # Analytic eigenvector derivative; do not differentiate the Jacobi sweeps
    # or truncate small, nonzero eigenvalue gaps. A repeated eigenvalue has no
    # unique derivative; take zero within its exactly degenerate eigenspace.
    valid = gap != 0
    inverse_gap = jnp.where(valid, 1 / jnp.where(valid, gap, 1), 0)
    projected = (vectors.swapaxes(-1, -2) @ tangent @ vector[..., None])[..., 0]
    derivative = (vectors @ (inverse_gap * projected)[..., None])[..., 0]
    return vector, derivative


def _quaternion_matrix(matrix):
    xx, xy, xz = matrix[..., 0, 0], matrix[..., 0, 1], matrix[..., 0, 2]
    yx, yy, yz = matrix[..., 1, 0], matrix[..., 1, 1], matrix[..., 1, 2]
    zx, zy, zz = matrix[..., 2, 0], matrix[..., 2, 1], matrix[..., 2, 2]
    rows = ((xx+yy+zz, zy-yz, xz-zx, yx-xy),
            (zy-yz, xx-yy-zz, xy+yx, xz+zx),
            (xz-zx, xy+yx, yy-xx-zz, yz+zy),
            (yx-xy, xz+zx, yz+zy, zz-xx-yy))
    return jnp.stack([jnp.stack(row, axis=-1) for row in rows], axis=-2)


def metal_rot_to_quat(rot, unstack_inputs=False):
    if not unstack_inputs:
        rot = jnp.stack([jnp.stack(row, axis=-1) for row in rot], axis=-2)
    return _largest_eigenvector(_quaternion_matrix(rot) / 3.)


def enable_metal_alignment():
    """Patch only ColabDesign's alignment helpers, only on the Metal backend."""
    from colabdesign.shared import protein
    from colabdesign.af import loss, utils
    from colabdesign.af.alphafold.model import quat_affine

    if getattr(protein._np_kabsch, '_freebindcraft_metal', False):
        return
    original = protein._np_kabsch

    def kabsch(a, b, return_v=False, use_jax=True):
        if not use_jax:
            return original(a, b, return_v=return_v, use_jax=False)
        if return_v:
            raise NotImplementedError('Metal alignment supports rotations, not SVD principal axes')
        covariance = a.swapaxes(-1, -2) @ b
        quat = _largest_eigenvector(_quaternion_matrix(covariance))
        rot = quat_affine.quat_to_rot(quat)
        return jnp.stack([jnp.stack(row, axis=-1) for row in rot], axis=-2)

    kabsch._freebindcraft_metal = True
    protein._np_kabsch = loss._np_kabsch = utils._np_kabsch = kabsch
    quat_affine.rot_to_quat = metal_rot_to_quat

    # Some Metal plugins silently implement decompositions through host LAPACK.
    # This port must fail rather than move a model operation back to the CPU.
    from jax._src.interpreters import mlir
    from jax._src.lax import linalg
    def gpu_only(ctx, *args, **kwargs):
        raise NotImplementedError('Host linear algebra is disabled for GPU-only FreeBindCraft')
    for name in ('eigh_p', 'svd_p', 'eig_p', 'qr_p', 'cholesky_p',
                 'triangular_solve_p', 'tridiagonal_solve_p', 'schur_p',
                 'hessenberg_p', 'tridiagonal_p', 'lu_p'):
        primitive = getattr(linalg, name, None)
        if primitive is not None:
            mlir.register_lowering(primitive, gpu_only, platform=jax.default_backend())


def _find_loaded_dylib(substring: bytes, env_override: str = None):
    """Return the path of a dyld-loaded library matching `env_override` or `substring`."""
    override_real = None
    if env_override:
        override = os.environ.get(env_override, '').strip()
        if override and os.path.isfile(override):
            override_real = os.path.realpath(override)
    try:
        proc = ctypes.CDLL(None)
        img_count = proc._dyld_image_count
        img_count.restype = ctypes.c_uint32
        img_name = proc._dyld_get_image_name
        img_name.argtypes = [ctypes.c_uint32]
        img_name.restype = ctypes.c_char_p
        fallback = None
        for i in range(img_count()):
            raw = img_name(i)
            if not raw:
                continue
            decoded = os.fsdecode(raw)
            if override_real is not None and os.path.realpath(decoded) == override_real:
                return decoded
            if fallback is None and substring in raw:
                fallback = decoded
        return fallback
    except (AttributeError, OSError):
        return None


def metal_plugin_capabilities() -> int:
    """Return FreeBindCraft kernel capability bitmask from the loaded MetalJAX plugin.

    Bit 0 (0x1): portable Apple Silicon kernels (threefry, haiku_ln, tri_mul, clear_cache).
    Bit 0 (0x01): portable Apple Silicon kernels (threefry, haiku_ln, tri_mul, clear_cache).
    Bit 1 (0x02): Metal 4 / M5 NAX Flash Triangle Attention.
    Bit 2 (0x04): Round 2 portable kernels (zero-copy tri_mul_pg4).
    Bit 3 (0x08): Round 2 Metal 4 / M5 NAX kernels (fused flash_tri_attn_qkvg + D=16).
    Bit 4 (0x10): Flash Attention v2 ABI (L[B,H,N,2] natural-unit float2 normalizer, bf16 dBpart).
    """
    global _PLUGIN_FBC_CAPS
    if _PLUGIN_FBC_CAPS is not None:
        return _PLUGIN_FBC_CAPS
    if jax.default_backend().lower() != 'metal':
        _PLUGIN_FBC_CAPS = 0
        return 0
    plugin_path = _find_loaded_dylib(b'libmetal_pjrt_native.dylib', env_override='METALJAX_PLUGIN_PATH')
    if plugin_path and os.path.isfile(plugin_path):
        try:
            lib = ctypes.CDLL(plugin_path)
            abi_fn = getattr(lib, 'metaljax_fbc_kernels_abi', None)
            if abi_fn is not None:
                abi_fn.argtypes = []
                abi_fn.restype = ctypes.c_uint32
                _PLUGIN_FBC_CAPS = int(abi_fn())
                return _PLUGIN_FBC_CAPS
        except OSError:
            pass
    _PLUGIN_FBC_CAPS = 0
    return 0


def metal_plugin_identity() -> dict:
    """Return provenance metadata for the active MetalJAX native plugin."""
    import hashlib
    import importlib.metadata

    try:
        version = importlib.metadata.version('metaljax')
    except Exception:
        version = 'unknown'
    path = _find_loaded_dylib(b'libmetal_pjrt_native.dylib', env_override='METALJAX_PLUGIN_PATH')
    digest = None
    if path and os.path.isfile(path):
        try:
            with open(path, 'rb') as fh:
                digest = hashlib.file_digest(fh, 'sha256').hexdigest()
        except OSError:
            pass
    return {
        'version': version,
        'path': path,
        'sha256': digest,
        'caps': hex(metal_plugin_capabilities()),
    }


def metal_plugin_has_fbc_kernels() -> bool:
    """Return True if the active MetalJAX native plugin exports portable FBC kernels."""
    return bool(metal_plugin_capabilities() & 0x1)


def metal_plugin_has_nax() -> bool:
    """Return True if the active MetalJAX plugin & GPU support Flash Attention v2 NAX ABI."""
    return (metal_plugin_capabilities() & 0x12) == 0x12


def metal_plugin_has_r2_portable() -> bool:
    """Return True if the active MetalJAX plugin exports Round 2 portable kernels."""
    return bool(metal_plugin_capabilities() & 0x4)


def metal_plugin_has_r2_nax() -> bool:
    """Return True if the active MetalJAX plugin & GPU support Round 2 Flash v2 NAX ABI."""
    return (metal_plugin_capabilities() & 0x1a) == 0x1a


def clear_metal_cache() -> None:
    """Release unreferenced freed MLX allocator pool buffers without touching live arrays."""
    global _CLEAR_CACHE_FN
    if jax.default_backend().lower() != 'metal':
        return
    if _CLEAR_CACHE_FN is None:
        fn = None
        for substr, env_ov, sym in (
            (b'libmetal_pjrt_native.dylib', 'METALJAX_PLUGIN_PATH', 'metaljax_clear_cache'),
            (b'libmlx_metaljax.dylib', None, '_ZN3mlx4core11clear_cacheEv'),
        ):
            path = _find_loaded_dylib(substr, env_override=env_ov)
            if path and os.path.isfile(path):
                try:
                    lib = ctypes.CDLL(path)
                    cand = getattr(lib, sym, None)
                    if cand is not None:
                        cand.argtypes = []
                        cand.restype = None
                        fn = cand
                        break
                except OSError:
                    continue
        _CLEAR_CACHE_FN = fn if fn is not None else (lambda: None)
    _CLEAR_CACHE_FN()


def enable_metal_threefry() -> bool:
    """Register bit-exact 1-dispatch metal_threefry2x32_ffi lowering on Metal."""
    if not metal_plugin_has_fbc_kernels():
        return False
    from jax._src.interpreters import mlir
    from jax._src.random import threefry2x32 as tf

    if getattr(tf, '_fbc_metal_threefry_registered', False):
        return True
    jax.config.update('jax_threefry_gpu_kernel_lowering', True)
    mlir.register_lowering(
        tf.threefry2x32_p,
        partial(tf._threefry2x32_gpu_lowering_rule, target_name_prefix='metal'),
        platform='metal',
        inline=False,
    )
    tf._fbc_metal_threefry_registered = True
    return True


@jax.custom_vjp
def _metal_flash_tri_attn(q, k, v, mask, nonbatched_bias):
    m = mask.astype(q.dtype)
    b = nonbatched_bias.astype(q.dtype)
    y, _ = jax.ffi.ffi_call(
        'metaljax_flash_tri_attn_fwd',
        (
            jax.ShapeDtypeStruct(q.shape, q.dtype),
            jax.ShapeDtypeStruct((q.shape[0], q.shape[2], q.shape[1], 2), jnp.float32),
        ),
        vmap_method='sequential',
    )(q, k, v, m, b)
    return y


def _flash_tri_attn_fwd(q, k, v, mask, nonbatched_bias):
    m = mask.astype(q.dtype)
    b = nonbatched_bias.astype(q.dtype)
    y, l = jax.ffi.ffi_call(
        'metaljax_flash_tri_attn_fwd',
        (
            jax.ShapeDtypeStruct(q.shape, q.dtype),
            jax.ShapeDtypeStruct((q.shape[0], q.shape[2], q.shape[1], 2), jnp.float32),
        ),
        vmap_method='sequential',
    )(q, k, v, m, b)
    return y, (q, k, v, y, l, mask, nonbatched_bias)


def _flash_tri_attn_bwd(res, g):
    q, k, v, y, l, mask, nonbatched_bias = res
    m = mask.astype(q.dtype)
    b = nonbatched_bias.astype(q.dtype)
    dq, dk, dv, db = jax.ffi.ffi_call(
        'metaljax_flash_tri_attn_bwd',
        (
            jax.ShapeDtypeStruct(q.shape, q.dtype),
            jax.ShapeDtypeStruct(k.shape, k.dtype),
            jax.ShapeDtypeStruct(v.shape, v.dtype),
            jax.ShapeDtypeStruct(b.shape, b.dtype),
        ),
        vmap_method='sequential',
    )(q, k, v, y, l, g.astype(q.dtype), m, b)
    return dq, dk, dv, jnp.zeros_like(mask), db.astype(nonbatched_bias.dtype)


_metal_flash_tri_attn.defvjp(_flash_tri_attn_fwd, _flash_tri_attn_bwd)


@jax.custom_vjp
def _metal_flash_tri_attn_qkvg(qkvg, gb, mask, nonbatched_bias):
    m = mask.astype(qkvg.dtype)
    b = nonbatched_bias.astype(qkvg.dtype)
    gb_b = gb.astype(qkvg.dtype)
    bsz, nlen, _, nhead, hd = qkvg.shape
    y, _ = jax.ffi.ffi_call(
        'metaljax_flash_tri_attn_qkvg_fwd',
        (
            jax.ShapeDtypeStruct((bsz, nlen, nhead, hd), qkvg.dtype),
            jax.ShapeDtypeStruct((bsz, nhead, nlen, 2), jnp.float32),
        ),
        vmap_method='sequential',
    )(qkvg, gb_b, m, b)
    return y


def _flash_tri_attn_qkvg_fwd(qkvg, gb, mask, nonbatched_bias):
    m = mask.astype(qkvg.dtype)
    b = nonbatched_bias.astype(qkvg.dtype)
    gb_b = gb.astype(qkvg.dtype)
    bsz, nlen, _, nhead, hd = qkvg.shape
    y, l = jax.ffi.ffi_call(
        'metaljax_flash_tri_attn_qkvg_fwd',
        (
            jax.ShapeDtypeStruct((bsz, nlen, nhead, hd), qkvg.dtype),
            jax.ShapeDtypeStruct((bsz, nhead, nlen, 2), jnp.float32),
        ),
        vmap_method='sequential',
    )(qkvg, gb_b, m, b)
    return y, (qkvg, gb, gb_b, y, l, mask, nonbatched_bias)


def _flash_tri_attn_qkvg_bwd(res, g_out):
    qkvg, gb, gb_b, y, l, mask, nonbatched_bias = res
    m = mask.astype(qkvg.dtype)
    b = nonbatched_bias.astype(qkvg.dtype)
    dqkvg, db = jax.ffi.ffi_call(
        'metaljax_flash_tri_attn_qkvg_bwd',
        (
            jax.ShapeDtypeStruct(qkvg.shape, qkvg.dtype),
            jax.ShapeDtypeStruct(b.shape, b.dtype),
        ),
        vmap_method='sequential',
    )(qkvg, gb_b, y, l, g_out.astype(qkvg.dtype), m, b)
    dgb = jnp.sum(dqkvg[:, :, 3, :, :], axis=(0, 1), dtype=jnp.float32).astype(gb.dtype)
    return dqkvg, dgb, jnp.zeros_like(mask), db.astype(nonbatched_bias.dtype)


_metal_flash_tri_attn_qkvg.defvjp(_flash_tri_attn_qkvg_fwd, _flash_tri_attn_qkvg_bwd)

_NAX_SELFTEST_OK = None


def _verify_nax_flash_attn(use_r2_nax: bool) -> bool:
    """Run a tiny synchronous NAX Flash Attention self-test so incompatible hosts disable it cleanly."""
    global _NAX_SELFTEST_OK
    if _NAX_SELFTEST_OK is not None:
        return _NAX_SELFTEST_OK
    try:
        key = jax.random.PRNGKey(0)
        q = jax.random.normal(key, (1, 16, 1, 32), jnp.bfloat16) * 0.2
        k = jax.random.normal(jax.random.PRNGKey(1), (1, 16, 1, 32), jnp.bfloat16) * 0.2
        v = jax.random.normal(jax.random.PRNGKey(2), (1, 16, 1, 32), jnp.bfloat16) * 0.2
        mask = jnp.zeros((1, 1, 1, 16), jnp.bfloat16)
        bias = jax.random.normal(jax.random.PRNGKey(3), (1, 16, 16), jnp.bfloat16) * 0.1
        y, gq = jax.jit(
            jax.value_and_grad(lambda qq: jnp.sum(_metal_flash_tri_attn(qq, k, v, mask, bias) ** 2))
        )(q)
        y_val = float(y)
        gq_fin = bool(jnp.all(jnp.isfinite(gq)))
        logits = jnp.clip(jnp.einsum('bqhc,bkhc->bhqk', q.astype(jnp.float32), k.astype(jnp.float32)) + bias.astype(jnp.float32), -1e8, 1e8)
        ref_y = jnp.einsum('bhqk,bkhc->bqhc', jax.nn.softmax(logits, axis=-1), v.astype(jnp.float32))
        ref_val = float(jnp.sum(ref_y ** 2))
        ok = gq_fin and (abs(y_val - ref_val) <= max(1e-2, 5e-2 * abs(ref_val)))
        if ok and use_r2_nax:
            qkvg = jax.random.normal(jax.random.PRNGKey(4), (1, 16, 4, 1, 16), jnp.bfloat16) * 0.2
            gb = jnp.ones((1, 16), jnp.bfloat16)
            y2, g2 = jax.jit(
                jax.value_and_grad(lambda x: jnp.sum(_metal_flash_tri_attn_qkvg(x, gb, mask, bias) ** 2))
            )(qkvg)
            def _ref_qkvg_loss(x):
                xf = x.astype(jnp.float32)
                qf, kf, vf, gf = xf[:, :, 0], xf[:, :, 1], xf[:, :, 2], xf[:, :, 3]
                lg = jnp.clip(jnp.einsum('bqhc,bkhc->bhqk', qf, kf) + bias.astype(jnp.float32), -1e8, 1e8)
                ao = jnp.einsum('bhqk,bkhc->bqhc', jax.nn.softmax(lg, axis=-1), vf)
                yg = ao * jax.nn.sigmoid(gf + gb.astype(jnp.float32))
                return jnp.sum(yg ** 2)
            ref_y2, ref_g2 = jax.jit(jax.value_and_grad(_ref_qkvg_loss))(qkvg)
            y2_val, ref_y2_val = float(y2), float(ref_y2)
            g2_f = g2.astype(jnp.float32).ravel()
            rg2_f = ref_g2.astype(jnp.float32).ravel()
            g2_cos = float(jnp.dot(g2_f, rg2_f) / (jnp.linalg.norm(g2_f) * jnp.linalg.norm(rg2_f) + 1e-12))
            ok = (
                bool(jnp.isfinite(y2))
                and bool(jnp.all(jnp.isfinite(g2)))
                and abs(y2_val - ref_y2_val) <= max(1e-2, 5e-2 * abs(ref_y2_val))
                and g2_cos > 0.995
            )
        _NAX_SELFTEST_OK = bool(ok)
        if not _NAX_SELFTEST_OK:
            import warnings
            warnings.warn('Metal 4 NAX Flash Attention self-test failed; falling back to portable Metal attention.', RuntimeWarning)
    except Exception as exc:
        import warnings
        warnings.warn(f'Metal 4 NAX Flash Attention self-test raised {exc!r}; falling back to portable Metal attention.', RuntimeWarning)
        _NAX_SELFTEST_OK = False
    return _NAX_SELFTEST_OK


def enable_metal_flash_attention(min_seq_len: int = 16) -> bool:
    """Route AF2 Attention.__call__ (kd=vd in {16, 32}, bf16) to M5 NAX Flash Triangle Attention."""
    if not metal_plugin_has_nax():
        return False
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules
    from colabdesign.af.alphafold.model.modules import glorot_uniform

    cls = getattr(modules, 'Attention', None)
    if cls is None:
        return False
    if getattr(cls, '_fbc_flash_patched', False):
        return True
    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, '__wrapped__', orig_call)
    use_r2_nax = metal_plugin_has_r2_nax() and os.environ.get('FREEBINDCRAFT_METAL_FLASH_QKVG', '1') != '0'
    if not _verify_nax_flash_attn(use_r2_nax):
        return False

    def _patched_call(self, q_data, m_data, bias, nonbatched_bias=None):
        key_dim = self.config.get('key_dim', int(q_data.shape[-1]))
        value_dim = self.config.get('value_dim', int(m_data.shape[-1]))
        num_head = self.config.num_head
        if key_dim % num_head != 0 or value_dim % num_head != 0:
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)
        kd = key_dim // num_head
        vd = value_dim // num_head
        allowed_d = (16, 32) if use_r2_nax else (32,)
        use_flash = (
            nonbatched_bias is not None
            and q_data.dtype == jnp.bfloat16
            and m_data.dtype == jnp.bfloat16
            and kd == vd
            and kd in allowed_d
            and q_data.ndim == 3
            and m_data.ndim == 3
            and q_data.shape[0] > 0
            and q_data.shape[0] == m_data.shape[0]
            and q_data.shape[1] == m_data.shape[1]
            and q_data.shape[1] >= min_seq_len
            and bias.ndim == 4
            and bias.shape[1] == 1
            and bias.shape[2] == 1
            and bias.shape[3] == m_data.shape[1]
            and (bias.shape[0] == q_data.shape[0] or bias.shape[0] == 1)
            and nonbatched_bias.ndim == 3
            and nonbatched_bias.shape == (num_head, q_data.shape[1], m_data.shape[1])
        )
        if not use_flash:
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)

        c_in = int(q_data.shape[-1])
        q_weights = hk.get_parameter(
            'query_w', shape=(c_in, num_head, kd),
            dtype=q_data.dtype, init=glorot_uniform(),
        )
        k_weights = hk.get_parameter(
            'key_w', shape=(int(m_data.shape[-1]), num_head, kd),
            dtype=q_data.dtype, init=glorot_uniform(),
        )
        v_weights = hk.get_parameter(
            'value_w', shape=(int(m_data.shape[-1]), num_head, vd),
            dtype=q_data.dtype, init=glorot_uniform(),
        )
        init = (
            hk.initializers.Constant(0.0)
            if self.global_config.zero_init
            else glorot_uniform()
        )
        q_scale = jnp.asarray(kd ** (-0.5), dtype=q_data.dtype)

        bsz, nlen = int(q_data.shape[0]), int(q_data.shape[1])
        if use_r2_nax and self.config.gating and (q_data is m_data):
            gating_weights = hk.get_parameter(
                'gating_w', shape=(c_in, num_head, vd),
                dtype=q_data.dtype, init=hk.initializers.Constant(0.0),
            )
            gating_bias = hk.get_parameter(
                'gating_b', shape=(num_head, vd),
                dtype=q_data.dtype, init=hk.initializers.Constant(1.0),
            )
            w_qkvg = jnp.concatenate(
                [q_weights * q_scale, k_weights, v_weights, gating_weights], axis=1,
            ).reshape((c_in, 4 * num_head * kd))
            qkvg = jnp.matmul(
                q_data.reshape((bsz * nlen, c_in)), w_qkvg,
            ).reshape((bsz, nlen, 4, num_head, kd))
            weighted_avg = _metal_flash_tri_attn_qkvg(qkvg, gating_bias, bias, nonbatched_bias)
        else:
            q = jnp.einsum('bqa,ahc->bqhc', q_data, q_weights * q_scale)
            k = jnp.einsum('bka,ahc->bkhc', m_data, k_weights)
            v = jnp.einsum('bka,ahc->bkhc', m_data, v_weights)
            weighted_avg = _metal_flash_tri_attn(q, k, v, bias, nonbatched_bias)
            if self.config.gating:
                gating_weights = hk.get_parameter(
                    'gating_w', shape=(c_in, num_head, vd),
                    dtype=q_data.dtype, init=hk.initializers.Constant(0.0),
                )
                gating_bias = hk.get_parameter(
                    'gating_b', shape=(num_head, vd),
                    dtype=q_data.dtype, init=hk.initializers.Constant(1.0),
                )
                gate_values = jax.nn.sigmoid(
                    jnp.einsum('bqc,chv->bqhv', q_data, gating_weights) + gating_bias
                )
                weighted_avg = weighted_avg * gate_values

        o_weights = hk.get_parameter(
            'output_w', shape=(num_head, vd, self.output_dim),
            dtype=q_data.dtype, init=init,
        )
        o_bias = hk.get_parameter(
            'output_b', shape=(self.output_dim,),
            dtype=q_data.dtype, init=hk.initializers.Constant(0.0),
        )
        return (
            jnp.matmul(
                weighted_avg.reshape((bsz * nlen, num_head * vd)),
                o_weights.reshape((num_head * vd, self.output_dim)),
            )
            + o_bias
        ).reshape((bsz, nlen, self.output_dim))

    cls.__call__ = hk_module.wrap_method('__call__', _patched_call, lambda c=cls: c)
    cls._fbc_flash_patched = True
    return True


@jax.custom_vjp
def _metal_haiku_layernorm(x, scale, offset, eps):
    y, _ = jax.ffi.ffi_call(
        'metaljax_haiku_ln_fwd',
        (
            jax.ShapeDtypeStruct(x.shape, x.dtype),
            jax.ShapeDtypeStruct(x.shape[:-1] + (2,), jnp.float32),
        ),
        vmap_method='sequential',
    )(x, scale.astype(jnp.float32), offset.astype(jnp.float32), eps.astype(jnp.float32))
    return y


def _haiku_ln_fwd(x, scale, offset, eps):
    sf = scale.astype(jnp.float32)
    of = offset.astype(jnp.float32)
    ef = eps.astype(jnp.float32)
    y, stats = jax.ffi.ffi_call(
        'metaljax_haiku_ln_fwd',
        (
            jax.ShapeDtypeStruct(x.shape, x.dtype),
            jax.ShapeDtypeStruct(x.shape[:-1] + (2,), jnp.float32),
        ),
        vmap_method='sequential',
    )(x, sf, of, ef)
    return y, (x, sf, scale, offset, eps, stats)


def _haiku_ln_bwd(res, dy):
    x, sf, scale, offset, eps, stats = res
    dx, dscale, doffset = jax.ffi.ffi_call(
        'metaljax_haiku_ln_bwd',
        (
            jax.ShapeDtypeStruct(x.shape, x.dtype),
            jax.ShapeDtypeStruct(sf.shape, jnp.float32),
            jax.ShapeDtypeStruct(sf.shape, jnp.float32),
        ),
        vmap_method='sequential',
    )(x, sf, stats, dy.astype(x.dtype))
    return dx, dscale.astype(scale.dtype), doffset.astype(offset.dtype), jnp.zeros_like(eps)


_metal_haiku_layernorm.defvjp(_haiku_ln_fwd, _haiku_ln_bwd)


def enable_metal_haiku_layernorm() -> bool:
    """Route AF2 common_modules.LayerNorm to 1-dispatch Metal LayerNorm fwd+bwd."""
    if not metal_plugin_has_fbc_kernels():
        return False
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import common_modules

    cls = getattr(common_modules, 'LayerNorm', None)
    if cls is None:
        return False
    if getattr(cls, '_fbc_ln_patched', False):
        return True
    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, '__wrapped__', orig_call)

    def _patched_ln_call(self, x):
        axis = self.axis
        if isinstance(axis, int):
            axis_ok = (axis == -1 or axis == x.ndim - 1)
        elif isinstance(axis, (tuple, list)):
            axis_ok = (len(axis) == 1 and (axis[0] == -1 or axis[0] == x.ndim - 1))
        else:
            axis_ok = False
        param_axis = self.param_axis
        if isinstance(param_axis, int):
            param_axis_ok = (param_axis == -1 or param_axis == x.ndim - 1)
        elif isinstance(param_axis, (tuple, list)):
            param_axis_ok = (
                len(param_axis) == 0
                or (len(param_axis) == 1 and (param_axis[0] == -1 or param_axis[0] == x.ndim - 1))
            )
        else:
            param_axis_ok = False
        use_fast = (
            axis_ok
            and param_axis_ok
            and self._temp_create_scale
            and self._temp_create_offset
            and x.ndim >= 1
            and x.dtype in (jnp.bfloat16, jnp.float32)
        )
        if not use_fast:
            return orig_unbound(self, x)

        param_dtype = jnp.float32 if x.dtype == jnp.bfloat16 else x.dtype
        param_shape = (x.shape[-1],)
        scale = hk.get_parameter('scale', param_shape, param_dtype, init=self.scale_init)
        offset = hk.get_parameter('offset', param_shape, param_dtype, init=self.offset_init)
        eps = jnp.asarray([self.eps], dtype=jnp.float32)
        return _metal_haiku_layernorm(x, scale, offset, eps)

    cls.__call__ = hk_module.wrap_method('__call__', _patched_ln_call, lambda c=cls: c)
    cls._fbc_ln_patched = True
    return True


def _make_tri_mul_op(incoming: bool):
    fwd_name = 'metaljax_tri_mul_in_fwd' if incoming else 'metaljax_tri_mul_out_fwd'
    bwd_name = 'metaljax_tri_mul_in_bwd' if incoming else 'metaljax_tri_mul_out_bwd'

    @jax.custom_vjp
    def _op(proj, gate, mask):
        n, _, c2 = proj.shape
        c = c2 // 2
        y, _, _ = jax.ffi.ffi_call(
            fwd_name,
            (
                jax.ShapeDtypeStruct((n, n, c), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
            ),
            vmap_method='sequential',
        )(proj, gate, mask.astype(jnp.bfloat16))
        return y

    def _fwd(proj, gate, mask):
        n, _, c2 = proj.shape
        c = c2 // 2
        mb = mask.astype(jnp.bfloat16)
        y, at, bt = jax.ffi.ffi_call(
            fwd_name,
            (
                jax.ShapeDtypeStruct((n, n, c), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
            ),
            vmap_method='sequential',
        )(proj, gate, mb)
        return y, (proj, gate, mask, at, bt)

    def _bwd(res, dy):
        proj, gate, mask, at, bt = res
        dproj, dgate = jax.ffi.ffi_call(
            bwd_name,
            (
                jax.ShapeDtypeStruct(proj.shape, jnp.bfloat16),
                jax.ShapeDtypeStruct(gate.shape, jnp.bfloat16),
            ),
            vmap_method='sequential',
        )(proj, gate, mask.astype(jnp.bfloat16), at, bt, dy.astype(jnp.bfloat16))
        return dproj, dgate, jnp.zeros_like(mask)

    _op.defvjp(_fwd, _bwd)
    return _op


_metal_tri_mul_out = _make_tri_mul_op(incoming=False)
_metal_tri_mul_in = _make_tri_mul_op(incoming=True)


def _make_tri_mul_pg4_op(incoming: bool):
    fwd_name = 'metaljax_tri_mul_pg4_in_fwd' if incoming else 'metaljax_tri_mul_pg4_out_fwd'
    bwd_name = 'metaljax_tri_mul_pg4_in_bwd' if incoming else 'metaljax_tri_mul_pg4_out_bwd'

    @jax.custom_vjp
    def _op(pg, bias, mask):
        n, _, c4 = pg.shape
        c = c4 // 4
        y, _, _ = jax.ffi.ffi_call(
            fwd_name,
            (
                jax.ShapeDtypeStruct((n, n, c), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
            ),
            vmap_method='sequential',
        )(pg, bias.astype(jnp.bfloat16), mask.astype(jnp.bfloat16))
        return y

    def _fwd(pg, bias, mask):
        n, _, c4 = pg.shape
        c = c4 // 4
        bb = bias.astype(jnp.bfloat16)
        mb = mask.astype(jnp.bfloat16)
        y, at, bt = jax.ffi.ffi_call(
            fwd_name,
            (
                jax.ShapeDtypeStruct((n, n, c), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
            ),
            vmap_method='sequential',
        )(pg, bb, mb)
        return y, (pg, bias, bb, mask, at, bt)

    def _bwd(res, dy):
        pg, bias, bb, mask, at, bt = res
        dpg = jax.ffi.ffi_call(
            bwd_name,
            jax.ShapeDtypeStruct(pg.shape, jnp.bfloat16),
            vmap_method='sequential',
        )(pg, bb, mask.astype(jnp.bfloat16), at, bt, dy.astype(jnp.bfloat16))
        db = jnp.sum(dpg, axis=(0, 1), dtype=jnp.float32).astype(bias.dtype)
        return dpg, db, jnp.zeros_like(mask)

    _op.defvjp(_fwd, _bwd)
    return _op


_metal_tri_mul_pg4_out = _make_tri_mul_pg4_op(incoming=False)
_metal_tri_mul_pg4_in = _make_tri_mul_pg4_op(incoming=True)


def _make_linear_param_getter():
    import haiku as hk
    from colabdesign.af.alphafold.model import common_modules

    class _LinearParams(hk.Module):
        def __call__(self, in_dim, out_dim, dtype, initializer='linear', bias_init=0.0):
            w_init = common_modules.get_initializer_scale(initializer, (in_dim,))
            w = hk.get_parameter('weights', (in_dim, out_dim), dtype, w_init)
            b = hk.get_parameter('bias', (out_dim,), dtype, hk.initializers.Constant(bias_init))
            return w, b

    return _LinearParams


def enable_metal_tri_mul() -> bool:
    """Route fused AF2 TriangleMultiplication to zero-copy PG4 + flat-2D addmm Metal kernels."""
    if not metal_plugin_has_fbc_kernels():
        return False
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules, common_modules, utils

    cls = getattr(modules, 'TriangleMultiplication', None)
    if cls is None:
        return False
    if getattr(cls, '_fbc_tm_patched', False):
        return True
    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, '__wrapped__', orig_call)
    use_r2 = metal_plugin_has_r2_portable() and os.environ.get('FREEBINDCRAFT_METAL_TRI_MUL_PG4', '1') != '0'
    LinearParams = _make_linear_param_getter()

    def _patched_tm_call(self, left_act, left_mask):
        c = self.config
        gc = self.global_config
        eq = str(c.equation).replace(' ', '')
        use_fast = (
            c.fuse_projection_weights
            and left_act.dtype == jnp.bfloat16
            and left_act.ndim == 3
            and left_act.shape[0] == left_act.shape[1]
            and left_mask.ndim == 2
            and left_mask.shape == left_act.shape[:2]
            and eq in ('ikc,jkc->ijc', 'kjc,kic->ijc')
        )
        if not use_fast:
            return orig_unbound(self, left_act, left_mask)

        left_act = modules._layer_norm(axis=-1, name='left_norm_input')(left_act)
        n = int(left_act.shape[0])
        c_in = int(left_act.shape[-1])
        c_mid = int(c.num_intermediate_channel)
        incoming = (eq == 'kjc,kic->ijc')

        if use_r2:
            w_proj, b_proj = LinearParams(name='projection')(
                c_in, 2 * c_mid, left_act.dtype, initializer='linear', bias_init=0.0,
            )
            w_gate, b_gate = LinearParams(name='gate')(
                c_in, 2 * c_mid, left_act.dtype, initializer=utils.final_init(gc), bias_init=1.0,
            )
            w_pg4 = jnp.concatenate([w_proj, w_gate], axis=1)
            b_pg4 = jnp.concatenate([b_proj, b_gate], axis=0)
            left_2d = left_act.reshape((n * n, c_in))
            pg4 = jnp.matmul(left_2d, w_pg4).reshape((n, n, 4 * c_mid))
            op4 = _metal_tri_mul_pg4_in if incoming else _metal_tri_mul_pg4_out
            act = op4(pg4, b_pg4, left_mask.astype(jnp.float32))
            act = modules._layer_norm(axis=-1, name='center_norm')(act)
            w_out, b_out = LinearParams(name='output_projection')(
                c_mid, c_in, act.dtype, initializer=utils.final_init(gc), bias_init=0.0,
            )
            w_go, b_go = LinearParams(name='gating_linear')(
                c_in, c_in, left_act.dtype, initializer=utils.final_init(gc), bias_init=1.0,
            )
            out_2d = jnp.matmul(act.reshape((n * n, c_mid)), w_out) + b_out
            gate_2d = jnp.matmul(left_2d, w_go) + b_go
            return (out_2d * jax.nn.sigmoid(gate_2d)).reshape((n, n, c_in))

        proj = common_modules.Linear(2 * c_mid, name='projection')(left_act)
        gate = common_modules.Linear(
            2 * c_mid, name='gate', bias_init=1.0, initializer=utils.final_init(gc),
        )(left_act)

        op = _metal_tri_mul_in if incoming else _metal_tri_mul_out
        act = op(proj, gate, left_mask.astype(jnp.float32))

        act = modules._layer_norm(axis=-1, name='center_norm')(act)
        act = common_modules.Linear(
            c_in, initializer=utils.final_init(gc), name='output_projection',
        )(act)
        gate_out = common_modules.Linear(
            c_in, bias_init=1.0, initializer=utils.final_init(gc), name='gating_linear',
        )(left_act)
        return act * jax.nn.sigmoid(gate_out)

    cls.__call__ = hk_module.wrap_method('__call__', _patched_tm_call, lambda c=cls: c)
    cls._fbc_tm_patched = True
    return True


def enable_metal_fast_transition() -> bool:
    """Use flat 2D addmm GEMMs for AF2 Transition (PairTransition/MSATransition) on Metal."""
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules, common_modules, utils

    cls = getattr(modules, 'Transition', None)
    if cls is None:
        return False
    if getattr(cls, '_fbc_trans_patched', False):
        return True
    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, '__wrapped__', orig_call)
    LinearParams = _make_linear_param_getter()

    def _patched_trans_call(self, act, mask):
        if (
            self.global_config.subbatch_size is not None
            or act.dtype != jnp.bfloat16
            or act.ndim != 3
        ):
            return orig_unbound(self, act, mask)
        b, n, nc = int(act.shape[0]), int(act.shape[1]), int(act.shape[2])
        num_intermediate = int(nc * self.config.num_intermediate_factor)
        act = common_modules.LayerNorm(
            axis=[-1], create_scale=True, create_offset=True, name='input_layer_norm',
        )(act)
        w1, b1 = LinearParams(name='transition1')(
            nc, num_intermediate, act.dtype, initializer='relu', bias_init=0.0,
        )
        w2, b2 = LinearParams(name='transition2')(
            num_intermediate, nc, act.dtype, initializer=utils.final_init(self.global_config), bias_init=0.0,
        )
        h = jax.nn.relu(jnp.matmul(act.reshape((b * n, nc)), w1) + b1)
        return (jnp.matmul(h, w2) + b2).reshape((b, n, nc))

    cls.__call__ = hk_module.wrap_method('__call__', _patched_trans_call, lambda c=cls: c)
    cls._fbc_trans_patched = True
    return True


def enable_metal_fast_opm(max_nseq: int = 8) -> bool:
    """Use exact bilinear factorization for shallow-MSA OuterProductMean (N_seq <= max_nseq)."""
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules, common_modules

    cls = getattr(modules, 'OuterProductMean', None)
    if cls is None:
        return False
    if getattr(cls, '_fbc_opm_patched', False):
        return True
    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, '__wrapped__', orig_call)

    def _patched_opm_call(self, act, mask):
        if act.ndim != 3 or int(act.shape[0]) > max_nseq or mask.ndim != 2 or mask.shape != act.shape[:2]:
            return orig_unbound(self, act, mask)
        gc = self.global_config
        c = self.config
        s, n, _ = act.shape
        co = int(c.num_outer_channel)
        out_c = int(self.num_output_channel)

        mask3 = mask[..., None].astype(act.dtype)
        act = common_modules.LayerNorm([-1], True, True, name='layer_norm_input')(act)
        left_act = mask3 * common_modules.Linear(
            co, initializer='linear', name='left_projection'
        )(act)
        right_act = mask3 * common_modules.Linear(
            co, initializer='linear', name='right_projection'
        )(act)

        init_w = (
            hk.initializers.Constant(0.0)
            if gc.zero_init
            else hk.initializers.VarianceScaling(scale=2.0, mode='fan_in')
        )
        output_w = hk.get_parameter(
            'output_w', shape=(co, co, out_c), dtype=act.dtype, init=init_w
        )
        output_b = hk.get_parameter(
            'output_b', shape=(out_c,), dtype=act.dtype, init=hk.initializers.Constant(0.0),
        )

        w_ecf = jnp.transpose(output_w, (1, 0, 2)).reshape((co, co * out_c))
        tmp = jnp.matmul(right_act.reshape((s * n, co)), w_ecf).reshape((s, n, co, out_c))
        tmp_2d = jnp.transpose(tmp, (0, 2, 1, 3)).reshape((s * co, n * out_c))
        left_2d = jnp.transpose(left_act, (1, 0, 2)).reshape((n, s * co))
        out = jnp.matmul(left_2d, tmp_2d).reshape((n, n, out_c)) + output_b

        norm = jnp.einsum('abc,adc->bdc', mask[..., None], mask[..., None])
        return out / (1e-3 + norm)

    cls.__call__ = hk_module.wrap_method('__call__', _patched_opm_call, lambda c=cls: c)
    cls._fbc_opm_patched = True
    return True


def enable_metal_fast_kernels() -> dict:
    """Enable supported Apple Silicon Metal kernels automatically based on GPU & plugin capability.

    All portable optimizations (including shallow-MSA bilinear OPM) are enabled by
    default on Metal. Metal 4 NAX Flash Triangle Attention is gated dynamically on
    GPU + OS capability so M1-M4 Macs transparently fall back to portable kernels.
    Set FREEBINDCRAFT_METAL_FAST_KERNELS=0 to disable all non-bit-exact kernels.
    """
    enabled = {}
    if jax.default_backend().lower() != 'metal':
        return enabled
    has_plugin = metal_plugin_has_fbc_kernels()
    has_nax = metal_plugin_has_nax()
    if has_plugin and os.environ.get('FREEBINDCRAFT_METAL_THREEFRY', '1') != '0':
        enabled['threefry'] = enable_metal_threefry()
    if os.environ.get('FREEBINDCRAFT_METAL_FAST_KERNELS', '1') != '0':
        if has_nax and os.environ.get('FREEBINDCRAFT_METAL_FLASH_ATTN', '1') != '0':
            enabled['flash_attn'] = enable_metal_flash_attention()
        if has_plugin and os.environ.get('FREEBINDCRAFT_METAL_HAIKU_LN', '1') != '0':
            enabled['haiku_ln'] = enable_metal_haiku_layernorm()
        if has_plugin and os.environ.get('FREEBINDCRAFT_METAL_TRI_MUL', '1') != '0':
            enabled['tri_mul'] = enable_metal_tri_mul()
        if os.environ.get('FREEBINDCRAFT_METAL_TRANSITION', '1') != '0':
            enabled['transition'] = enable_metal_fast_transition()
        if os.environ.get('FREEBINDCRAFT_METAL_FAST_OPM', '1') != '0':
            enabled['fast_opm'] = enable_metal_fast_opm()
    return {k: v for k, v in enabled.items() if v}
