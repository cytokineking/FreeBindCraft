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
import sys
import warnings
import jax
import jax.numpy as jnp

_CLEAR_CACHE_FN = None
_PLUGIN_FBC_CAPS = None
_PLUGIN_SHA256_CACHE: dict[tuple[str, int, int], str] = {}
_METAL_POLICY_MOD = None
_TRUE_ENV_VALUES = frozenset({'1', 'true', 'yes', 'on'})
_FALSE_ENV_VALUES = frozenset({'0', 'false', 'no', 'off'})
_LEGACY_FALSE_ENV_VALUES = frozenset({'0', 'false', 'f', 'no', 'n', 'off'})


def _env_opt_in(name: str, environ=None) -> bool:
    """Strict opt-in env boolean parser: only 1/true/yes/on enables; typos never enable."""
    env = os.environ if environ is None else environ
    raw = env.get(name)
    if raw is None:
        return False
    return str(raw).strip().lower() in _TRUE_ENV_VALUES


def _env_enabled(name: str, default: str = '1', environ=None) -> bool:
    """Parse an on/off env flag with explicit true/false sets, falling back to default."""
    env = os.environ if environ is None else environ
    raw = env.get(name)
    if raw is None or str(raw).strip() == '':
        return str(default).strip().lower() in _TRUE_ENV_VALUES
    norm = str(raw).strip().lower()
    if norm in _TRUE_ENV_VALUES:
        return True
    if norm in _FALSE_ENV_VALUES:
        return False
    return str(default).strip().lower() in _TRUE_ENV_VALUES


def _parse_tri_state_env(name: str, environ=None) -> tuple[bool | None, bool]:
    """Parse an optional override env var -> (value_or_none, is_invalid)."""
    env = os.environ if environ is None else environ
    raw = env.get(name)
    if raw is None or str(raw).strip() == '':
        return None, False
    norm = str(raw).strip().lower()
    if norm in _TRUE_ENV_VALUES:
        return True, False
    if norm in _FALSE_ENV_VALUES:
        return False, False
    return None, True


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

    Bit 0 (0x01): portable Apple Silicon kernels (threefry, haiku_ln, tri_mul, clear_cache).
    Bit 1 (0x02): Metal 4 / M5 NAX Flash Triangle Attention.
    Bit 2 (0x04): Round 2 portable kernels (zero-copy tri_mul_pg4).
    Bit 3 (0x08): Round 2 Metal 4 / M5 NAX kernels (fused flash_tri_attn_qkvg + D=16).
    Bit 4 (0x10): Flash Attention v2 ABI (L[B,H,N,2] natural-unit float2 normalizer, bf16 dBpart).
    Bit 5 (0x20): Portable Apple7+ (M1-M5) simdgroup_matrix Flash Triangle Attention
                  (requires v2 ABI bit 0x10 -> (caps & 0x30) == 0x30; opt-in on M1-M4).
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


def metal_simdgroup_flash_opt_in(environ=None) -> bool:
    """Return True only when portable simdgroup_matrix Flash Attention is explicitly opted in.

    Matches native C++ (`flash_tri_attn.cc:EnvFlagDefault`) grammar verbatim for
    `METALJAX_FORCE_SIMDGROUP_FLASH` (only literal ``"1"`` forces simdgroup_matrix).
    """
    env = os.environ if environ is None else environ
    return (
        _env_opt_in('FREEBINDCRAFT_METAL_SIMDGROUP_FLASH', env)
        or env.get('METALJAX_FORCE_SIMDGROUP_FLASH') == '1'
    )


def metal_plugin_capability_flags(caps: int | None = None, *, environ=None) -> dict:
    """Decode a MetalJAX FreeBindCraft capability bitmask into named boolean flags."""
    c = metal_plugin_capabilities() if caps is None else int(caps)
    nax_flash = (c & 0x12) == 0x12
    r2_nax = (c & 0x1a) == 0x1a
    simdgroup_flash = (c & 0x30) == 0x30
    sg_opt_in = metal_simdgroup_flash_opt_in(environ)
    sg_effective = simdgroup_flash and sg_opt_in
    return {
        'caps': c,
        'fbc_kernels': bool(c & 0x1),
        'r2_portable': bool(c & 0x4),
        'nax_flash': nax_flash,
        'r2_nax': r2_nax,
        'simdgroup_flash': simdgroup_flash,
        'simdgroup_opt_in': sg_opt_in,
        'flash_attn': nax_flash or sg_effective,
        'flash_qkvg': r2_nax or sg_effective,
    }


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
            st = os.stat(path)
            cache_k = (path, st.st_mtime_ns, st.st_size)
            digest = _PLUGIN_SHA256_CACHE.get(cache_k)
            if digest is None:
                with open(path, 'rb') as fh:
                    digest = hashlib.file_digest(fh, 'sha256').hexdigest()
                _PLUGIN_SHA256_CACHE[cache_k] = digest
        except OSError:
            pass
    caps = metal_plugin_capabilities()
    flags = metal_plugin_capability_flags(caps)
    return {
        'version': version,
        'path': path,
        'sha256': digest,
        'caps': hex(caps),
        'nax_flash': flags['nax_flash'],
        'simdgroup_flash': flags['simdgroup_flash'],
        'simdgroup_opt_in': flags['simdgroup_opt_in'],
        'flash_attn': flags['flash_attn'],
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


def metal_plugin_has_simdgroup_flash() -> bool:
    """Return True if the active MetalJAX plugin supports M1-M5 simdgroup_matrix Flash v2 ABI (0x30)."""
    return (metal_plugin_capabilities() & 0x30) == 0x30


def metal_plugin_has_flash_attn() -> bool:
    """Return True if M5 NAX is available or portable simdgroup_matrix Flash is available & opted in."""
    return metal_plugin_has_nax() or (
        metal_plugin_has_simdgroup_flash() and metal_simdgroup_flash_opt_in()
    )


def metal_plugin_has_flash_qkvg() -> bool:
    """Return True if fused QKVG Flash Attention is eligible (M5 R2 NAX or opted-in fbc5 0x30)."""
    return metal_plugin_has_r2_nax() or (
        metal_plugin_has_simdgroup_flash() and metal_simdgroup_flash_opt_in()
    )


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
_METAL_FLASH_SELFTEST_CACHE: dict[tuple, bool] = {}


def _flash_selftest_dtype_key(environ=None) -> str:
    env = os.environ if environ is None else environ
    sg_dtype = str(env.get('METALJAX_SIMDGROUP_FLASH_DTYPE', '')).strip().lower()
    arch = str(env.get('MLX_METAL_GPU_ARCH', '')).strip().lower()
    return f'{sg_dtype}|{arch}' if arch else sg_dtype


def _flash_selftest_plugin_key(caps: int | None = None) -> tuple:
    ident = metal_plugin_identity()
    c = metal_plugin_capabilities() if caps is None else int(caps)
    return (ident.get('version'), ident.get('path'), ident.get('sha256'), hex(c))


def _resolve_flash_eligibility(*, caps: int | None = None, environ=None) -> dict:
    env = os.environ if environ is None else environ
    c = metal_plugin_capabilities() if caps is None else int(caps)
    policy_mod = _load_metal_execution_policy()
    if policy_mod is not None and hasattr(policy_mod, 'resolve_metal_flash_selection'):
        return policy_mod.resolve_metal_flash_selection(c, env)
    nax_available = (c & 0x12) == 0x12
    r2_nax_available = (c & 0x1A) == 0x1A
    simdgroup_available = (c & 0x30) == 0x30
    force_sg = env.get('METALJAX_FORCE_SIMDGROUP_FLASH') == '1'
    simdgroup_opt_in = _env_opt_in('FREEBINDCRAFT_METAL_SIMDGROUP_FLASH', env) or force_sg
    fast_k_val, _ = _parse_tri_state_env('FREEBINDCRAFT_METAL_FAST_KERNELS', env)
    flash_attn_val, _ = _parse_tri_state_env('FREEBINDCRAFT_METAL_FLASH_ATTN', env)
    qkvg_val, _ = _parse_tri_state_env('FREEBINDCRAFT_METAL_FLASH_QKVG', env)
    enabled_by_env = (fast_k_val is not False) and (flash_attn_val is not False)
    qkvg_enabled = (qkvg_val is not False)

    if not enabled_by_env:
        backend = 'none'
    elif force_sg and simdgroup_available:
        backend = 'simdgroup'
    elif nax_available:
        backend = 'nax'
    elif simdgroup_available and simdgroup_opt_in:
        backend = 'simdgroup'
    else:
        backend = 'none'

    eligible = backend != 'none'
    r2_qkvg_eligible = bool(
        eligible
        and qkvg_enabled
        and ((backend == 'nax' and r2_nax_available) or (backend == 'simdgroup' and simdgroup_available))
    )
    nax_qualified = bool(backend == 'nax' and r2_nax_available and qkvg_enabled)
    support_d16 = bool(eligible and (r2_qkvg_eligible or backend == 'simdgroup'))
    return {
        'caps': c,
        'backend': backend,
        'eligible': eligible,
        'has_flash': eligible,
        'flash_memory_credit': bool(eligible and support_d16),
        'nax_available': nax_available,
        'r2_nax_available': r2_nax_available,
        'simdgroup_available': simdgroup_available,
        'simdgroup_opt_in': simdgroup_opt_in,
        'force_simdgroup': force_sg,
        'qkvg_enabled': qkvg_enabled,
        'r2_qkvg_eligible': r2_qkvg_eligible,
        'support_d16': support_d16,
        'nax_qualified': nax_qualified,
    }


def _metal_flash_selftest_cache_key(
    use_r2: bool,
    *,
    backend: str | None = None,
    check_d16: bool | None = None,
    caps: int | None = None,
    environ=None,
) -> tuple:
    env = os.environ if environ is None else environ
    if backend is None:
        backend = _resolve_flash_eligibility(caps=caps, environ=env)['backend']
    verify_d16 = bool(use_r2 or backend == 'simdgroup') if check_d16 is None else bool(check_d16)
    return (
        str(backend),
        _flash_selftest_dtype_key(env),
        bool(use_r2),
        bool(verify_d16),
        _flash_selftest_plugin_key(caps),
    )


def metal_effective_flash_info(*, caps: int | None = None, environ=None) -> dict:
    """Return structured effective Metal Flash Attention state shared by runtime, planner, and prep."""
    env = os.environ if environ is None else environ
    resolved = _resolve_flash_eligibility(caps=caps, environ=env)
    backend = resolved['backend']
    eligible = resolved['eligible']
    r2_qkvg_eligible = resolved['r2_qkvg_eligible']
    support_d16 = resolved['support_d16']

    if eligible:
        cache_key = _metal_flash_selftest_cache_key(
            r2_qkvg_eligible,
            backend=backend,
            check_d16=support_d16,
            caps=resolved['caps'],
            environ=env,
        )
        verified = _METAL_FLASH_SELFTEST_CACHE.get(cache_key)
    else:
        verified = None

    af_modules = sys.modules.get('colabdesign.af.alphafold.model.modules')
    attn_patched = bool(
        af_modules is not None
        and getattr(getattr(af_modules, 'Attention', None), '_fbc_flash_patched', False)
    )
    active = bool(eligible and verified is True and attn_patched)
    return {
        'caps': resolved['caps'],
        'backend': backend,
        'eligible': eligible,
        'has_flash': resolved['has_flash'],
        'flash_memory_credit': resolved['flash_memory_credit'],
        'nax_available': resolved['nax_available'],
        'r2_nax_available': resolved['r2_nax_available'],
        'simdgroup_available': resolved['simdgroup_available'],
        'simdgroup_opt_in': resolved['simdgroup_opt_in'],
        'r2_qkvg_eligible': r2_qkvg_eligible,
        'support_d16': support_d16,
        'nax_qualified': resolved['nax_qualified'],
        'verified': verified,
        'active': active,
    }


def _tensor_parity_ok(got, ref, *, min_cos: float = 0.995, max_rel_norm_err: float = 0.08) -> bool:
    """Verify finiteness, directional cosine similarity, and relative-norm magnitude sanity."""
    g = jnp.asarray(got, dtype=jnp.float32).ravel()
    r = jnp.asarray(ref, dtype=jnp.float32).ravel()
    if not (bool(jnp.all(jnp.isfinite(g))) and bool(jnp.all(jnp.isfinite(r)))):
        return False
    gn = float(jnp.linalg.norm(g))
    rn = float(jnp.linalg.norm(r))
    if rn <= 1e-7:
        return gn <= 1e-4
    if gn <= 1e-12:
        return False
    cos = float(jnp.dot(g, r) / (gn * rn))
    rel_norm_err = abs(gn - rn) / rn
    return (cos >= min_cos) and (rel_norm_err <= max_rel_norm_err)


def _verify_metal_flash_attn(
    use_r2: bool,
    *,
    check_d16: bool | None = None,
    backend: str | None = None,
) -> bool:
    """Run a synchronous Metal Flash Attention self-test on B=5, N=17, H=2 across enabled paths.

    Exercises:
      - `B=5, N=17, H=2` (`nbg=2`: all 4 simdgroups in `bg=0`, ragged `b_ok` in `bg=1`,
        and multi-group `dBias` reduction).
      - Both a broadcast mask `(1, 1, 1, N)` and a per-batch mask `(B, 1, 1, N)` with a
        fully masked row (all keys `-1e9`), plus nonzero pair bias `(H, N, N)`.
      - Independent verification of `Y`, `dQ`, `dK`, `dV`, `dGate`, `dGateBias`, and `dBias`
        (cosine similarity AND finite/relative-norm magnitude sanity) against FP32 reference.
      - Every enabled path & head-dim: separate QKV `D=32`, separate QKV `D=16` whenever
        `D=16` is enabled (including when `use_r2=True`), and fused QKVG `D=32`/`D=16` when
        `use_r2=True`.
    """
    global _NAX_SELFTEST_OK
    resolved_backend = (
        _resolve_flash_eligibility()['backend'] if backend is None else str(backend)
    )
    verify_d16 = bool(use_r2 or resolved_backend == 'simdgroup') if check_d16 is None else bool(check_d16)
    cache_key = _metal_flash_selftest_cache_key(
        use_r2,
        backend=resolved_backend,
        check_d16=verify_d16,
    )
    if cache_key in _METAL_FLASH_SELFTEST_CACHE:
        _NAX_SELFTEST_OK = _METAL_FLASH_SELFTEST_CACHE[cache_key]
        return _NAX_SELFTEST_OK

    try:
        # B=5, N=17, H=2 -> nbg=2 (full 4-simdgroup bg=0 + ragged bg=1) & partial 1-row tail tile.
        b, n, h = 5, 17, 2
        bias = jax.random.normal(jax.random.PRNGKey(3), (h, n, n), jnp.bfloat16) * 0.3
        # Per-batch mask with batch 0 fully masked (all keys -1e9), batches 1..3 tail-masked, batch 4 ragged.
        mask_full = (
            jnp.zeros((b, 1, 1, n), jnp.bfloat16)
            .at[0, :, :, :].set(-1e9)
            .at[1:4, :, :, -2:].set(-1e9)
            .at[4, :, :, -3:].set(-1e9)
        )
        # Broadcast mask (1, 1, 1, N) across all B=5 batches.
        mask_bcast = jnp.zeros((1, 1, 1, n), jnp.bfloat16).at[:, :, :, -2:].set(-1e9)
        masks = (mask_full, mask_bcast)

        def _check_sep(head_dim: int, seed_base: int) -> bool:
            q = jax.random.normal(jax.random.PRNGKey(seed_base), (b, n, h, head_dim), jnp.bfloat16) * 0.4
            k = jax.random.normal(jax.random.PRNGKey(seed_base + 1), (b, n, h, head_dim), jnp.bfloat16) * 0.4
            v = jax.random.normal(jax.random.PRNGKey(seed_base + 2), (b, n, h, head_dim), jnp.bfloat16) * 0.4
            g_out = jax.random.normal(jax.random.PRNGKey(seed_base + 3), (b, n, h, head_dim), jnp.bfloat16) * 0.5

            for m_in in masks:
                def _got_sep(qq, kk, vv, bb):
                    y = _metal_flash_tri_attn(qq, kk, vv, m_in, bb)
                    loss = jnp.sum(y.astype(jnp.float32) * g_out.astype(jnp.float32))
                    return loss, y

                def _ref_sep(qq, kk, vv, bb):
                    logits = jnp.clip(
                        jnp.einsum('bqhc,bkhc->bhqk', qq.astype(jnp.float32), kk.astype(jnp.float32))
                        + bb.astype(jnp.float32)[None, ...]
                        + m_in.astype(jnp.float32),
                        -1e8,
                        1e8,
                    )
                    y = jnp.einsum('bhqk,bkhc->bqhc', jax.nn.softmax(logits, axis=-1), vv.astype(jnp.float32))
                    loss = jnp.sum(y * g_out.astype(jnp.float32))
                    return loss, y

                (loss_got, y_got), (dq, dk, dv, db) = jax.jit(
                    jax.value_and_grad(_got_sep, argnums=(0, 1, 2, 3), has_aux=True)
                )(q, k, v, bias)
                (loss_ref, y_ref), (ref_dq, ref_dk, ref_dv, ref_db) = jax.jit(
                    jax.value_and_grad(_ref_sep, argnums=(0, 1, 2, 3), has_aux=True)
                )(q, k, v, bias)

                if not (
                    bool(jnp.isfinite(loss_got))
                    and _tensor_parity_ok(y_got, y_ref)
                    and _tensor_parity_ok(dq, ref_dq)
                    and _tensor_parity_ok(dk, ref_dk)
                    and _tensor_parity_ok(dv, ref_dv)
                    and _tensor_parity_ok(db, ref_db)
                ):
                    return False
            return True

        def _check_qkvg(head_dim: int, seed_base: int) -> bool:
            qkvg = jax.random.normal(jax.random.PRNGKey(seed_base), (b, n, 4, h, head_dim), jnp.bfloat16) * 0.4
            gb = jax.random.normal(jax.random.PRNGKey(seed_base + 1), (h, head_dim), jnp.bfloat16) * 0.3 + 0.5
            g_out = jax.random.normal(jax.random.PRNGKey(seed_base + 2), (b, n, h, head_dim), jnp.bfloat16) * 0.5

            for m_in in masks:
                def _got_qkvg(x, gate_b, bb):
                    y = _metal_flash_tri_attn_qkvg(x, gate_b, m_in, bb)
                    loss = jnp.sum(y.astype(jnp.float32) * g_out.astype(jnp.float32))
                    return loss, y

                def _ref_qkvg(x, gate_b, bb):
                    xf = x.astype(jnp.float32)
                    qf, kf, vf, gf = xf[:, :, 0], xf[:, :, 1], xf[:, :, 2], xf[:, :, 3]
                    logits = jnp.clip(
                        jnp.einsum('bqhc,bkhc->bhqk', qf, kf)
                        + bb.astype(jnp.float32)[None, ...]
                        + m_in.astype(jnp.float32),
                        -1e8,
                        1e8,
                    )
                    ao = jnp.einsum('bhqk,bkhc->bqhc', jax.nn.softmax(logits, axis=-1), vf)
                    y = ao * jax.nn.sigmoid(gf + gate_b.astype(jnp.float32))
                    loss = jnp.sum(y * g_out.astype(jnp.float32))
                    return loss, y

                (loss_got, y_got), (dqkvg, dgb, db) = jax.jit(
                    jax.value_and_grad(_got_qkvg, argnums=(0, 1, 2), has_aux=True)
                )(qkvg, gb, bias)
                (loss_ref, y_ref), (ref_dqkvg, ref_dgb, ref_db) = jax.jit(
                    jax.value_and_grad(_ref_qkvg, argnums=(0, 1, 2), has_aux=True)
                )(qkvg, gb, bias)

                if not (
                    bool(jnp.isfinite(loss_got))
                    and _tensor_parity_ok(y_got, y_ref)
                    and _tensor_parity_ok(dqkvg[:, :, 0], ref_dqkvg[:, :, 0])  # dQ
                    and _tensor_parity_ok(dqkvg[:, :, 1], ref_dqkvg[:, :, 1])  # dK
                    and _tensor_parity_ok(dqkvg[:, :, 2], ref_dqkvg[:, :, 2])  # dV
                    and _tensor_parity_ok(dqkvg[:, :, 3], ref_dqkvg[:, :, 3])  # dGate
                    and _tensor_parity_ok(dgb, ref_dgb)                         # dGateBias
                    and _tensor_parity_ok(db, ref_db)                           # dBias
                ):
                    return False
            return True

        ok = _check_sep(32, 10)
        if ok and verify_d16:
            # Always check separate D=16 even when use_r2=True because dispatch can select separate D=16!
            ok = _check_sep(16, 20)
        if ok and use_r2:
            ok = _check_qkvg(32, 30) and (not verify_d16 or _check_qkvg(16, 40))

        _METAL_FLASH_SELFTEST_CACHE[cache_key] = bool(ok)
        _NAX_SELFTEST_OK = bool(ok)
        if not ok:
            warnings.warn(
                'Metal Flash Attention self-test failed; falling back to portable Metal attention.',
                RuntimeWarning,
            )
    except Exception as exc:
        warnings.warn(
            f'Metal Flash Attention self-test raised {exc!r}; falling back to portable Metal attention.',
            RuntimeWarning,
        )
        _METAL_FLASH_SELFTEST_CACHE[cache_key] = False
        _NAX_SELFTEST_OK = False
    return bool(_METAL_FLASH_SELFTEST_CACHE[cache_key])


def _verify_nax_flash_attn(use_r2_nax: bool) -> bool:
    """Backward-compatible alias for `_verify_metal_flash_attn`."""
    return _verify_metal_flash_attn(use_r2_nax)


def enable_metal_flash_attention(min_seq_len: int = 16) -> bool:
    """Route AF2 Attention.__call__ (kd=vd in {16, 32}, bf16) to Metal Flash Triangle Attention.

    Supports M5 Metal 4 NAX (`caps & 0x12 == 0x12`, default-on) and portable M1-M5
    `simdgroup_matrix` Flash Attention (`caps & 0x30 == 0x30`, opt-in via
    `FREEBINDCRAFT_METAL_SIMDGROUP_FLASH=1` or `METALJAX_FORCE_SIMDGROUP_FLASH=1`).
    """
    info = _resolve_flash_eligibility()
    if not info['eligible']:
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
    use_flash_qkvg = info['r2_qkvg_eligible']
    support_d16 = info['support_d16']
    if not _verify_metal_flash_attn(use_flash_qkvg, check_d16=support_d16, backend=info['backend']):
        return False

    def _patched_call(self, q_data, m_data, bias, nonbatched_bias=None):
        key_dim = self.config.get('key_dim', int(q_data.shape[-1]))
        value_dim = self.config.get('value_dim', int(m_data.shape[-1]))
        num_head = self.config.num_head
        if key_dim % num_head != 0 or value_dim % num_head != 0:
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)
        kd = key_dim // num_head
        vd = value_dim // num_head
        allowed_d = (16, 32) if support_d16 else (32,)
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
        if use_flash_qkvg and self.config.gating and (q_data is m_data):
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


def enable_metal_fast_opm(max_nseq=None) -> bool:
    """Use exact bilinear factorization for shallow-MSA OuterProductMean (N_seq <= max_nseq).

    Delegates to the shared implementation in ``functions/af2_graph_patches.py``.
    """
    from .af2_graph_patches import enable_fast_opm

    return enable_fast_opm(max_nseq=max_nseq)


def _load_metal_execution_policy():
    """Load metal_execution_policy with small-Mac extra_msa_skip guard helpers."""
    global _METAL_POLICY_MOD
    if _METAL_POLICY_MOD is not None:
        return _METAL_POLICY_MOD
    try:
        from colabdesign.af import metal_execution_policy as installed_mod
        if (
            hasattr(installed_mod, 'current_metal_extra_msa_skip_policy')
            and hasattr(installed_mod, 'resolve_metal_flash_selection')
        ):
            _METAL_POLICY_MOD = installed_mod
            return _METAL_POLICY_MOD
    except Exception:
        pass
    try:
        import importlib.util
        from pathlib import Path
        asset_path = (
            Path(__file__).resolve().parents[1]
            / 'installation'
            / 'colabdesign-metal'
            / 'metal_execution_policy.py'
        )
        if asset_path.is_file():
            spec = importlib.util.spec_from_file_location('_fbc_metal_execution_policy', asset_path)
            if spec is not None and spec.loader is not None:
                mod = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(mod)
                if (
                    hasattr(mod, 'current_metal_extra_msa_skip_policy')
                    and hasattr(mod, 'resolve_metal_flash_selection')
                ):
                    _METAL_POLICY_MOD = mod
                    return _METAL_POLICY_MOD
    except Exception:
        pass
    return None


def metal_extra_msa_skip_policy(*, environ=None) -> tuple[bool, dict]:
    """Return ``(allowed, details)`` for enabling static extra_msa_skip on Metal.

    Protects memory-constrained Macs (<= 36 GiB unified memory or low available
    headroom) from the +3.5 GiB transient MLX validation peak unless explicitly
    forced by ``FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP=1`` or
    ``FREEBINDCRAFT_EXTRA_MSA_SKIP=1`` (misspelled values warn and fall back to policy).
    """
    policy_mod = _load_metal_execution_policy()
    if policy_mod is not None and hasattr(policy_mod, 'current_metal_extra_msa_skip_policy'):
        return policy_mod.current_metal_extra_msa_skip_policy(environ=environ)
    env = os.environ if environ is None else environ
    raw_master = env.get('FREEBINDCRAFT_AF2_GRAPH_PATCHES')
    if raw_master is not None and str(raw_master).strip().lower() in _LEGACY_FALSE_ENV_VALUES:
        return False, {
            'allowed': False,
            'reason': 'af2_graph_patches_disabled',
            'source': 'FREEBINDCRAFT_AF2_GRAPH_PATCHES',
        }
    for env_name in ('FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP', 'FREEBINDCRAFT_EXTRA_MSA_SKIP'):
        parsed, invalid = _parse_tri_state_env(env_name, env)
        if invalid:
            warnings.warn(
                f"Ignoring unrecognized {env_name}={env.get(env_name)!r}; expected one of "
                "1/true/yes/on or 0/false/no/off. Falling back to automatic Metal memory policy.",
                RuntimeWarning,
            )
            continue
        if parsed is not None:
            return parsed, {
                'allowed': parsed,
                'reason': 'explicit_env_forced' if parsed else 'explicit_env_disabled',
                'source': env_name,
            }
    return False, {
        'allowed': False,
        'reason': 'policy_unavailable',
        'source': 'metal_memory_guard',
    }


def enable_metal_fast_kernels() -> dict:
    """Enable supported Apple Silicon Metal kernels automatically based on GPU & plugin capability.

    All portable optimizations (including shallow-MSA bilinear OPM and shared AF2
    graph patches) are enabled by default on Metal, subject to the small-Mac
    unified-memory guard on static extra_msa_skip. Flash Triangle Attention is
    default-on for M5 NAX (`caps & 0x12 == 0x12`) and opt-in for portable M1-M4
    `simdgroup_matrix` (`caps & 0x30 == 0x30`, requiring
    `FREEBINDCRAFT_METAL_SIMDGROUP_FLASH=1` or `METALJAX_FORCE_SIMDGROUP_FLASH=1`).
    Set FREEBINDCRAFT_METAL_FAST_KERNELS=0 to disable all non-bit-exact kernels.
    """
    enabled = {}
    if jax.default_backend().lower() != 'metal':
        return enabled
    has_plugin = metal_plugin_has_fbc_kernels()
    flash_info = _resolve_flash_eligibility()
    if has_plugin and _env_enabled('FREEBINDCRAFT_METAL_THREEFRY', '1'):
        enabled['threefry'] = enable_metal_threefry()
    if _env_enabled('FREEBINDCRAFT_METAL_FAST_KERNELS', '1'):
        if flash_info['eligible']:
            enabled['flash_attn'] = enable_metal_flash_attention()
        if has_plugin and _env_enabled('FREEBINDCRAFT_METAL_HAIKU_LN', '1'):
            enabled['haiku_ln'] = enable_metal_haiku_layernorm()
        if has_plugin and _env_enabled('FREEBINDCRAFT_METAL_TRI_MUL', '1'):
            enabled['tri_mul'] = enable_metal_tri_mul()
        if _env_enabled('FREEBINDCRAFT_METAL_TRANSITION', '1'):
            enabled['transition'] = enable_metal_fast_transition()
        if (
            _env_enabled('FREEBINDCRAFT_AF2_GRAPH_PATCHES', '1')
            and _env_enabled('FREEBINDCRAFT_METAL_FAST_OPM', '1')
            and _env_enabled('FREEBINDCRAFT_FAST_OPM', '1')
        ):
            enabled['fast_opm'] = enable_metal_fast_opm()
        allow_extra_msa_skip, skip_policy = metal_extra_msa_skip_policy()
        if allow_extra_msa_skip:
            from .af2_graph_patches import enable_af2_graph_patches

            graph_enabled = enable_af2_graph_patches(include_fast_opm=False)
            if graph_enabled:
                enabled.update(graph_enabled)
        elif skip_policy.get('source') == 'metal_memory_guard':
            total_b = skip_policy.get('total_bytes')
            avail_b = skip_policy.get('available_bytes')
            total_str = f'{total_b / (1024 ** 3):.1f} GiB' if total_b else 'unknown'
            avail_str = f'{avail_b / (1024 ** 3):.1f} GiB' if avail_b is not None else 'unknown'
            warnings.warn(
                f"Disabling static extra_msa_skip on Metal ({skip_policy.get('reason')}: "
                f"total={total_str}, available={avail_str}) to avoid the +3.5 GiB transient "
                "validation peak on memory-constrained Macs. Set FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP=1 "
                "or FREEBINDCRAFT_EXTRA_MSA_SKIP=1 to force-enable.",
                RuntimeWarning,
            )
    return {k: v for k, v in enabled.items() if v}
