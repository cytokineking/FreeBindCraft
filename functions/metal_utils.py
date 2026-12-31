# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Small-matrix alignment operations and accelerated Metal kernels for JAX Metal.

Apple's jax-metal lacks eigh/SVD; metaljax otherwise uses host LAPACK for them.
Use cyclic Jacobi rotations for the 4x4 symmetric quaternion problem by default
(or opt-in ``FREEBINDCRAFT_METAL_ALIGN_IMPL=eigh`` for A/B benchmarking); all
default arithmetic stays on the GPU. When running on a MetalJAX plugin that
exports FreeBindCraft's custom Metal kernels, this module also wires bit-exact
1-dispatch Threefry2x32, M5 NAX / opt-in M1-M4 simdgroup Flash Triangle
Attention (with all-masked row guard and N=132 V3 tile self-test), 1-dispatch
Haiku LayerNorm fwd+bwd, fused Triangle Multiplication PG4 / PG4-CenterLN,
native T-batched FFI lowering (`caps & 0x80`), SRAM tile-fused BF16 NAX
PairTransition (`caps & 0x100`, with Wave 5.1 `need_mask=0/1` hints on
`caps & 0x200`), Wave 5.1 fused EvoPostOp (`drop_res_add`, `gate_drop_res_add`,
`fused_res_ln`), shallow-MSA bilinear OPM, and safe MLX allocator cache release
(`clear_metal_cache` / `maybe_clear_metal_cache`).
"""
from collections.abc import Mapping
import ctypes
from functools import partial
import math
import os
import sys
import warnings
import jax
import jax.numpy as jnp

CAP_FBC_KERNELS = 0x01
CAP_NAX_BIT = 0x02
CAP_R2_PORTABLE = 0x04
CAP_R2_NAX_BIT = 0x08
CAP_FLASH_V2_BIT = 0x10
CAP_SIMDGROUP_BIT = 0x20
CAP_O2_DBIAS = 0x40
CAP_NATIVE_BATCHED_FFI = 0x80
CAP_SUPER_KERNELS = 0x100
CAP_WAVE5_KERNELS = 0x200
CAP_M7_LOWERCACHE = 1 << 33
CAP_M8_POOL_RNG = 1 << 34

_ALIGN_GAP_EPS = 1e-6
_BYTES_PER_GIB = 1 << 30
_SUBBATCH_RESIDUE_THRESHOLD = 384

_SELFTEST_SCHEMA_TAG = 'v3_n132'
_SELFTEST_KERNEL_ENV_VARS: tuple[str, ...] = (
    'METALJAX_FLASH_DB_MODE',
    'METALJAX_FLASH_DB_SLABS',
    'METALJAX_FLASH_TILE_VARIANT',
    'METALJAX_FLASH_DIRECT_PACK4',
    'METALJAX_FLASH_V3_TILE',
    'METALJAX_TRIMUL_VEC4',
    'METALJAX_HAIKU_LN_VEC4',
)

# Unified-memory unchunked residue tiers (calibrated on Apple Silicon unified-memory Macs).
METAL_GRAD_UNCHUNKED_TIERS_GIB: tuple[tuple[float, int], ...] = (
    (28.0, 448),
    (40.0, 512),
    (48.0, 640),
    (68.0, 768),
    (96.0, 1024),
    (144.0, 1280),
)
# fbc6+ (caps & 0x40, O(N^2) dBias) live-budget grad tiers.
METAL_GRAD_UNCHUNKED_TIERS_FBC6_GIB: tuple[tuple[float, int], ...] = (
    (0.0, 384),
    (18.0, 448),
    (24.0, 512),
    (32.0, 640),
    (40.0, 768),
    (48.0, 896),
    (52.0, 1024),
    (72.0, 1280),
)
METAL_VAL_UNCHUNKED_TIERS_GIB: tuple[tuple[float, int], ...] = (
    (16.0, 512),
    (24.0, 640),
    (40.0, 768),
    (48.0, 1024),
    (72.0, 1152),
    (96.0, 1280),
)
METAL_VAL_UNCHUNKED_TIERS_FBC6_GIB: tuple[tuple[float, int], ...] = (
    (0.0, 512),
    (12.0, 640),
    (16.0, 896),
    (20.0, 1024),
    (24.0, 1280),
)

_CLEAR_CACHE_FN = None
_PLUGIN_FBC_CAPS = None
_PLUGIN_FBC_CAPS_V2 = None
_PLUGIN_SHA256_CACHE: dict[tuple[str, int, int], str] = {}
_METAL_POLICY_MOD = None
_TRUE_ENV_VALUES = frozenset({'1', 'true', 'yes', 'on'})
_FALSE_ENV_VALUES = frozenset({'0', 'false', 'no', 'off'})
_LEGACY_TRUE_ENV_VALUES = frozenset({'1', 'true', 't', 'yes', 'y', 'on'})
_LEGACY_FALSE_ENV_VALUES = frozenset({'0', 'false', 'f', 'no', 'n', 'off'})


def metal_fast_kernels_enabled(
    *,
    cli_no_fast_kernels: bool = False,
    environ: Mapping[str, str] | None = None,
) -> bool:
    """Return False when fast Metal kernels are disabled via CLI or env escape hatches."""
    if cli_no_fast_kernels:
        return False
    env = os.environ if environ is None else environ
    raw_fk = env.get('FREEBINDCRAFT_METAL_FAST_KERNELS')
    if raw_fk is not None and str(raw_fk).strip().lower() in _LEGACY_FALSE_ENV_VALUES:
        return False
    raw_no_fk = env.get('FREEBINDCRAFT_NO_FAST_KERNELS')
    if raw_no_fk is not None and str(raw_no_fk).strip().lower() in _LEGACY_TRUE_ENV_VALUES:
        return False
    raw_kb = env.get('FREEBINDCRAFT_KERNEL_BACKEND')
    if raw_kb is not None and str(raw_kb).strip().lower() in ('off', 'none', 'disabled', '0', 'false'):
        return False
    return True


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


def _parse_mode_env(name: str, *, default: str = 'auto', environ=None) -> str:
    """Parse a tri-state kernel mode env var returning 'auto', '1', or '0'."""
    env = os.environ if environ is None else environ
    raw = str(env.get(name, '')).strip().lower()
    if not raw:
        return default
    if raw == 'auto':
        return 'auto'
    if raw in _TRUE_ENV_VALUES:
        return '1'
    if raw in _FALSE_ENV_VALUES:
        return '0'
    raise ValueError(f"Invalid {name}={raw!r}; expected 'auto', '1', or '0'.")


def _load_metal_memory_policy():
    """Lazily import `functions.metal_memory_policy` if present in this checkout."""
    import importlib

    for mod_name in (
        f'{__package__}.metal_memory_policy' if __package__ else '',
        'functions.metal_memory_policy',
    ):
        if not mod_name:
            continue
        try:
            return importlib.import_module(mod_name)
        except Exception:
            continue
    return None


def metal_align_impl(environ=None) -> str:
    """Return active 4x4 symmetric eigensolver backend ('jacobi' default, or opt-in 'eigh')."""
    env = os.environ if environ is None else environ
    raw = str(env.get('FREEBINDCRAFT_METAL_ALIGN_IMPL', 'jacobi')).strip().lower() or 'jacobi'
    if raw not in ('jacobi', 'eigh'):
        raise ValueError(
            f"Unsupported FREEBINDCRAFT_METAL_ALIGN_IMPL={raw!r}; expected 'jacobi' or 'eigh'."
        )
    return raw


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


def _leading_eig(matrix):
    """Return eigenvalues, eigenvectors, leading value, and leading unit vector."""
    if metal_align_impl() == 'eigh':
        orig_dtype = matrix.dtype
        work = matrix.astype(jnp.float32) if orig_dtype in (jnp.bfloat16, jnp.float16) else matrix
        values, vectors = jnp.linalg.eigh(work)
        if work.dtype != orig_dtype:
            values = values.astype(orig_dtype)
            vectors = vectors.astype(orig_dtype)
        return values, vectors, values[..., -1:], vectors[..., -1]

    values, vectors = _jacobi4(matrix)
    index = jnp.argmax(values, axis=-1)
    leading_vec = jnp.take_along_axis(vectors, index[..., None, None], axis=-1)[..., 0]
    leading_val = jnp.take_along_axis(values, index[..., None], axis=-1)
    return values, vectors, leading_val, leading_vec


@jax.custom_jvp
def _largest_eigenvector(matrix):
    _, _, _, vector = _leading_eig(matrix)
    return vector


@_largest_eigenvector.defjvp
def _largest_eigenvector_jvp(primals, tangents):
    (matrix,), (tangent,) = primals, tangents
    values, vectors, value, vector = _leading_eig(matrix)
    gap = value - values
    # Analytic eigenvector derivative; do not differentiate the Jacobi sweeps
    # or divide by near-zero eigenvalue gaps. Mask |gap| > 1e-6 to avoid blow-up
    # on degenerate/near-degenerate Davenport K-matrix eigenspaces.
    valid = jnp.abs(gap) > _ALIGN_GAP_EPS
    safe_gap = jnp.where(valid, gap, jnp.ones_like(gap))
    inverse_gap = jnp.where(valid, 1.0 / safe_gap, jnp.zeros_like(gap))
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
    use_eigh = metal_align_impl() == 'eigh'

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
    # Block them by default so arithmetic stays on the GPU; skip blocking eigh_p
    # only when FREEBINDCRAFT_METAL_ALIGN_IMPL=eigh is explicitly opted in.
    from jax._src.interpreters import mlir
    from jax._src.lax import linalg

    def gpu_only(ctx, *args, **kwargs):
        raise NotImplementedError('Host linear algebra is disabled for GPU-only FreeBindCraft')

    blocked = (
        'svd_p', 'eig_p', 'qr_p', 'cholesky_p',
        'triangular_solve_p', 'tridiagonal_solve_p', 'schur_p',
        'hessenberg_p', 'tridiagonal_p', 'lu_p',
    )
    if not use_eigh:
        blocked = ('eigh_p',) + blocked
    for name in blocked:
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


def _file_sha256_cached(path: str | None) -> str | None:
    """Return cached SHA-256 hex digest keyed by (path, mtime_ns, size)."""
    if not path or not os.path.isfile(path):
        return None
    import hashlib

    try:
        st = os.stat(path)
        cache_k = (path, st.st_mtime_ns, st.st_size)
        digest = _PLUGIN_SHA256_CACHE.get(cache_k)
        if digest is None:
            with open(path, 'rb') as fh:
                digest = hashlib.file_digest(fh, 'sha256').hexdigest()
            _PLUGIN_SHA256_CACHE[cache_k] = digest
        return digest
    except OSError:
        return None


def _find_mlx_dylib_path() -> str | None:
    """Locate vendored libmlx_metaljax.dylib (loaded or relative to libmetal_pjrt_native.dylib)."""
    loaded = _find_loaded_dylib(b'libmlx_metaljax.dylib')
    if loaded and os.path.isfile(loaded):
        return loaded
    plugin_path = _find_loaded_dylib(b'libmetal_pjrt_native.dylib', env_override='METALJAX_PLUGIN_PATH')
    if not plugin_path:
        mem_policy = _load_metal_memory_policy()
        finder = getattr(mem_policy, 'find_metal_plugin_dylib', None) if mem_policy is not None else None
        if callable(finder):
            try:
                plugin_path = finder()
            except Exception:
                plugin_path = None
    if plugin_path:
        plugin_dir = os.path.dirname(plugin_path)
        parent_dir = os.path.dirname(plugin_dir)
        for cand in (
            os.path.join(plugin_dir, 'libmlx_metaljax.dylib'),
            os.path.join(plugin_dir, 'lib', 'libmlx_metaljax.dylib'),
            os.path.join(plugin_dir, 'lib', 'mlx', 'lib', 'libmlx_metaljax.dylib'),
            os.path.join(parent_dir, 'libmlx_metaljax.dylib'),
            os.path.join(parent_dir, 'lib', 'mlx', 'lib', 'libmlx_metaljax.dylib'),
        ):
            if os.path.isfile(cand):
                return cand
    return None


def _mlx_dylib_sha256() -> str | None:
    """Return SHA-256 hex digest for libmlx_metaljax.dylib, or None if absent."""
    return _file_sha256_cached(_find_mlx_dylib_path())


def metal_plugin_capabilities() -> int:
    """Return FreeBindCraft kernel capability bitmask from the loaded MetalJAX plugin.

    Bit 0 (0x01): portable Apple Silicon kernels (threefry, haiku_ln, tri_mul, clear_cache).
    Bit 1 (0x02): Metal 4 / M5 NAX Flash Triangle Attention.
    Bit 2 (0x04): Round 2 portable kernels (zero-copy tri_mul_pg4).
    Bit 3 (0x08): Round 2 Metal 4 / M5 NAX kernels (fused flash_tri_attn_qkvg + D=16).
    Bit 4 (0x10): Flash Attention v2 ABI (L[B,H,N,2] natural-unit float2 normalizer, bf16 dBpart).
    Bit 5 (0x20): Portable Apple7+ (M1-M5) simdgroup_matrix Flash Triangle Attention
                  (requires v2 ABI bit 0x10 -> (caps & 0x30) == 0x30; opt-in on M1-M4).
    Bit 6 (0x40): fbc6 deterministic O(N^2) FP32 dBslab Flash backward.
    Bit 7 (0x80): fbc7 native T-batched FFI lowering.
    Bit 8 (0x100): fbc7 super-kernels (fused TriMul-PG4-CenterLN, NAX PairTransition).
    Bit 9 (0x200): fbc7.2 Wave 5.1 EvoPostOp & PairTransition need_mask hint.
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


def metal_plugin_capabilities_v2() -> int:
    """Return 64-bit capability bitmask from ``metaljax_fbc_kernels_abi_v2()`` (or v1 fallback)."""
    global _PLUGIN_FBC_CAPS_V2
    if _PLUGIN_FBC_CAPS_V2 is not None:
        return _PLUGIN_FBC_CAPS_V2
    if jax.default_backend().lower() != 'metal':
        _PLUGIN_FBC_CAPS_V2 = 0
        return 0
    plugin_path = _find_loaded_dylib(b'libmetal_pjrt_native.dylib', env_override='METALJAX_PLUGIN_PATH')
    if plugin_path and os.path.isfile(plugin_path):
        try:
            lib = ctypes.CDLL(plugin_path)
            abi_v2_fn = getattr(lib, 'metaljax_fbc_kernels_abi_v2', None)
            if abi_v2_fn is not None:
                abi_v2_fn.argtypes = []
                abi_v2_fn.restype = ctypes.c_uint64
                _PLUGIN_FBC_CAPS_V2 = int(abi_v2_fn())
                return _PLUGIN_FBC_CAPS_V2
        except OSError:
            pass
    _PLUGIN_FBC_CAPS_V2 = int(metal_plugin_capabilities())
    return _PLUGIN_FBC_CAPS_V2


def enable_metal_persistent_cache() -> str | None:
    """Configure ABI-namespaced JAX persistent compilation cache when Metal lower-cache is supported."""
    if jax.default_backend().lower() != 'metal':
        return None
    if not _env_enabled('FREEBINDCRAFT_METAL_LOWERCACHE', '1'):
        return None
    caps_v2 = metal_plugin_capabilities_v2()
    if not (caps_v2 & CAP_M7_LOWERCACHE):
        return None
    cache_dir = os.environ.get('JAX_COMPILATION_CACHE_DIR', '').strip()
    if not cache_dir:
        base_dir = os.path.join(os.path.expanduser('~'), '.cache', 'freebindcraft', 'jax_metal_cache')
        plugin_path = _find_loaded_dylib(b'libmetal_pjrt_native.dylib', env_override='METALJAX_PLUGIN_PATH')
        sha_tag = (_file_sha256_cached(plugin_path) or 'unknown')[:12]
        cache_dir = os.path.join(base_dir, f'jax{jax.__version__}_v2_{caps_v2:x}_{sha_tag}')
        try:
            os.makedirs(cache_dir, exist_ok=True)
            os.environ['JAX_COMPILATION_CACHE_DIR'] = cache_dir
            jax.config.update('jax_compilation_cache_dir', cache_dir)
        except Exception:
            return None
    try:
        from ariax_formers.metal import metal_ops

        if not metal_ops.enable_metal_jax_persistent_cache():
            return None
    except Exception:
        return None
    return cache_dir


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
        'fbc_kernels': bool(c & CAP_FBC_KERNELS),
        'r2_portable': bool(c & CAP_R2_PORTABLE),
        'nax_flash': nax_flash,
        'r2_nax': r2_nax,
        'simdgroup_flash': simdgroup_flash,
        'simdgroup_opt_in': sg_opt_in,
        'flash_attn': nax_flash or sg_effective,
        'flash_qkvg': r2_nax or sg_effective,
        'o2_dbias': bool(c & CAP_O2_DBIAS),
        'native_batched_ffi': bool(c & CAP_NATIVE_BATCHED_FFI),
        'super_kernels': bool(c & CAP_SUPER_KERNELS),
        'wave5_kernels': bool(c & CAP_WAVE5_KERNELS),
    }


def metal_plugin_identity() -> dict:
    """Return provenance metadata for the active MetalJAX native plugin."""
    import importlib.metadata

    try:
        version = importlib.metadata.version('metaljax')
    except Exception:
        version = 'unknown'
    path = _find_loaded_dylib(b'libmetal_pjrt_native.dylib', env_override='METALJAX_PLUGIN_PATH')
    digest = _file_sha256_cached(path)
    mlx_path = _find_mlx_dylib_path()
    mlx_digest = _file_sha256_cached(mlx_path)
    caps = metal_plugin_capabilities()
    caps_v2 = metal_plugin_capabilities_v2()
    flags = metal_plugin_capability_flags(caps)
    return {
        'version': version,
        'path': path,
        'sha256': digest,
        'mlx_path': mlx_path,
        'mlx_sha256': mlx_digest,
        'caps': hex(caps),
        'caps_v2': hex(caps_v2),
        'nax_flash': flags['nax_flash'],
        'simdgroup_flash': flags['simdgroup_flash'],
        'simdgroup_opt_in': flags['simdgroup_opt_in'],
        'flash_attn': flags['flash_attn'],
        'o2_dbias': flags['o2_dbias'],
        'native_batched_ffi': flags['native_batched_ffi'],
        'super_kernels': flags['super_kernels'],
        'wave5_kernels': flags['wave5_kernels'],
    }


def metal_plugin_has_fbc_kernels() -> bool:
    """Return True if the active MetalJAX native plugin exports portable FBC kernels."""
    return bool(metal_plugin_capabilities() & CAP_FBC_KERNELS)


def metal_plugin_has_nax() -> bool:
    """Return True if the active MetalJAX plugin & GPU support Flash Attention v2 NAX ABI."""
    return (metal_plugin_capabilities() & 0x12) == 0x12


def metal_plugin_has_r2_portable() -> bool:
    """Return True if the active MetalJAX plugin exports Round 2 portable kernels."""
    return bool(metal_plugin_capabilities() & CAP_R2_PORTABLE)


def metal_plugin_has_r2_nax() -> bool:
    """Return True if the active MetalJAX plugin & GPU support Round 2 Flash v2 NAX ABI."""
    return (metal_plugin_capabilities() & 0x1a) == 0x1a


def metal_plugin_has_simdgroup_flash() -> bool:
    """Return True if the active MetalJAX plugin supports M1-M5 simdgroup_matrix Flash v2 ABI (0x30)."""
    return (metal_plugin_capabilities() & 0x30) == 0x30


def metal_plugin_has_o2_dbias() -> bool:
    """Return True if the active MetalJAX plugin supports fbc6+ O(N^2) FP32 dBslab backward (0x40)."""
    return bool(metal_plugin_capabilities() & CAP_O2_DBIAS)


def metal_plugin_has_native_batched_ffi() -> bool:
    """Return True if the active MetalJAX plugin supports fbc7+ native T-batched FFI lowering (0x80)."""
    return bool(metal_plugin_capabilities() & CAP_NATIVE_BATCHED_FFI)


def metal_plugin_has_super_kernels() -> bool:
    """Return True if the active MetalJAX plugin supports fbc7+ super-kernels (0x100)."""
    return bool(metal_plugin_capabilities() & CAP_SUPER_KERNELS)


def metal_plugin_has_wave5_kernels() -> bool:
    """Return True if the active MetalJAX plugin supports Wave 5.1 EvoPostOp & mask hints (0x200)."""
    return bool(metal_plugin_capabilities() & CAP_WAVE5_KERNELS)


def metal_plugin_has_flash_attn() -> bool:
    """Return True if M5 NAX is available or portable simdgroup_matrix Flash is available & opted in."""
    return metal_plugin_has_nax() or (
        metal_plugin_has_simdgroup_flash() and metal_simdgroup_flash_opt_in()
    )


def metal_plugin_has_flash_qkvg() -> bool:
    """Return True if fused QKVG Flash Attention is eligible (M5 R2 NAX or opted-in fbc5+ 0x30)."""
    return metal_plugin_has_r2_nax() or (
        metal_plugin_has_simdgroup_flash() and metal_simdgroup_flash_opt_in()
    )


def _live_memory_ceiling_bytes() -> int | None:
    """Return conservative live unified-memory ceiling bytes via metal_memory_policy if available."""
    mem_policy = _load_metal_memory_policy()
    if mem_policy is not None:
        candidates = []
        for fn_name in ('system_memory_ceiling_bytes', 'memory_budget_bytes'):
            fn = getattr(mem_policy, fn_name, None)
            if callable(fn):
                try:
                    val = fn()
                    if val:
                        candidates.append(int(val))
                except Exception:
                    continue
        if candidates:
            return min(candidates)
    return None


def metal_unchunked_max_len(
    fast_kernels: bool = True,
    *,
    is_inference: bool = False,
    ceiling_gib: float | None = None,
    caps: int | None = None,
    environ=None,
) -> int:
    """Return unchunked residue ceiling on Metal (fbc6+ O(N^2) vs legacy grad/val tiers)."""
    env = os.environ if environ is None else environ
    role_env = 'FREEBINDCRAFT_METAL_UNCHUNKED_VAL_MAX' if is_inference else 'FREEBINDCRAFT_METAL_UNCHUNKED_GRAD_MAX'
    for env_name in (role_env, 'FREEBINDCRAFT_METAL_MAX_UNCHUNKED_LEN'):
        override = str(env.get(env_name, '')).strip()
        if override:
            try:
                return max(_SUBBATCH_RESIDUE_THRESHOLD, int(override))
            except ValueError:
                pass
    eff_caps = metal_plugin_capabilities() if caps is None else int(caps)
    resolved = _resolve_flash_eligibility(caps=eff_caps, environ=env)
    if not (fast_kernels and resolved['eligible']):
        return _SUBBATCH_RESIDUE_THRESHOLD
    if ceiling_gib is None:
        ceil_bytes = _live_memory_ceiling_bytes()
        if not ceil_bytes:
            return _SUBBATCH_RESIDUE_THRESHOLD
        budget_gib = float(ceil_bytes) / float(_BYTES_PER_GIB)
    else:
        budget_gib = float(ceiling_gib)
    if budget_gib <= 0.0:
        return _SUBBATCH_RESIDUE_THRESHOLD
    has_o2 = bool(eff_caps & CAP_O2_DBIAS)
    if is_inference:
        tiers = METAL_VAL_UNCHUNKED_TIERS_FBC6_GIB if has_o2 else METAL_VAL_UNCHUNKED_TIERS_GIB
    elif has_o2:
        tiers = METAL_GRAD_UNCHUNKED_TIERS_FBC6_GIB
    else:
        tiers = METAL_GRAD_UNCHUNKED_TIERS_GIB
    cap = _SUBBATCH_RESIDUE_THRESHOLD
    for min_gib, max_len in tiers:
        if budget_gib >= min_gib:
            cap = max_len
    return cap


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


def maybe_clear_metal_cache(force: bool = False, **kwargs) -> bool:
    """Delegate pressure-gated MLX cache clearing to `functions.metal_memory_policy` when available."""
    mem_policy = _load_metal_memory_policy()
    fn = getattr(mem_policy, 'maybe_clear_metal_cache', None) if mem_policy is not None else None
    if callable(fn):
        return bool(fn(force=force, **kwargs))
    if force:
        clear_metal_cache()
        return True
    return False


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


def _expand_batch_dim(arr: jnp.ndarray, batched: bool, axis_size: int) -> jnp.ndarray:
    if batched:
        return arr
    return jnp.broadcast_to(jnp.expand_dims(arr, 0), (axis_size,) + arr.shape)


# ---------------------------------------------------------------------------
# Flash Triangle Attention FFI primitives (unbatched & native T-batched)
# ---------------------------------------------------------------------------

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

NATIVE_BATCHED_FFI_TARGETS: dict[str, tuple[str, str]] = {
    'flash_tri_attn': (
        'metaljax_flash_tri_attn_batched_fwd',
        'metaljax_flash_tri_attn_batched_bwd',
    ),
    'flash_tri_attn_qkvg': (
        'metaljax_flash_tri_attn_qkvg_batched_fwd',
        'metaljax_flash_tri_attn_qkvg_batched_bwd',
    ),
    'tri_mul_pg4_out': (
        'metaljax_tri_mul_pg4_out_fwd',
        'metaljax_tri_mul_pg4_out_bwd',
    ),
    'tri_mul_pg4_in': (
        'metaljax_tri_mul_pg4_in_fwd',
        'metaljax_tri_mul_pg4_in_bwd',
    ),
    'tri_mul_pg4_ln_out': (
        'metaljax_tri_mul_pg4_ln_out_fwd',
        'metaljax_tri_mul_pg4_ln_out_bwd',
    ),
    'tri_mul_pg4_ln_in': (
        'metaljax_tri_mul_pg4_ln_in_fwd',
        'metaljax_tri_mul_pg4_ln_in_bwd',
    ),
    'haiku_ln': (
        'metaljax_haiku_ln_fwd',
        'metaljax_haiku_ln_bwd',
    ),
    'pair_transition': (
        'metaljax_pair_transition_fwd',
        'metaljax_pair_transition_bwd',
    ),
}


def native_batched_ffi_mode(environ=None) -> str:
    """Return tri-state FREEBINDCRAFT_METAL_NATIVE_BATCHED_FFI setting: 'auto', '1', or '0'."""
    return _parse_mode_env('FREEBINDCRAFT_METAL_NATIVE_BATCHED_FFI', default='auto', environ=environ)


def native_batched_ffi_available(op_name: str | None = None, *, caps: int | None = None, environ=None) -> bool:
    """Return True iff native T-batched Metal FFI dispatch is enabled AND supported by plugin caps.

    Always requires ``caps & 0x80`` (and ``caps & 0x100`` for super-kernel ops),
    even when ``FREEBINDCRAFT_METAL_NATIVE_BATCHED_FFI=1``. Honors
    ``metal_fast_kernels_enabled()`` unless explicitly forced via
    ``FREEBINDCRAFT_METAL_NATIVE_BATCHED_FFI=1``.
    """
    env = os.environ if environ is None else environ
    mode = native_batched_ffi_mode(env)
    if mode == '0':
        return False
    if not metal_fast_kernels_enabled(environ=env):
        return False
    c = metal_plugin_capabilities() if caps is None else int(caps)
    if not (c & CAP_NATIVE_BATCHED_FFI):
        return False
    if op_name is None:
        return True
    if op_name in ('tri_mul_pg4_ln_out', 'tri_mul_pg4_ln_in', 'pair_transition'):
        return bool(c & CAP_SUPER_KERNELS)
    return op_name in NATIVE_BATCHED_FFI_TARGETS


def evo_post_op_mode(environ=None) -> str:
    """Return tri-state FREEBINDCRAFT_METAL_EVO_POST_OP setting: 'auto', '1', or '0'."""
    return _parse_mode_env('FREEBINDCRAFT_METAL_EVO_POST_OP', default='auto', environ=environ)


def evo_post_op_enabled(*, caps: int | None = None, environ=None) -> bool:
    """Return True when Wave 5.1 EvoPostOp is enabled and supported by plugin caps (0x200).

    Honors ``metal_fast_kernels_enabled()`` unless explicitly forced via
    ``FREEBINDCRAFT_METAL_EVO_POST_OP=1``/``true``.
    """
    env = os.environ if environ is None else environ
    mode = evo_post_op_mode(env)
    if mode == '0':
        return False
    if not metal_fast_kernels_enabled(environ=env):
        return False
    c = metal_plugin_capabilities() if caps is None else int(caps)
    return bool(c & CAP_WAVE5_KERNELS)


def make_batched_flash_tri_attn_op(
    *,
    fwd_name: str = 'metaljax_flash_tri_attn_fwd',
    bwd_name: str = 'metaljax_flash_tri_attn_bwd',
    batched_fwd_name: str = 'metaljax_flash_tri_attn_batched_fwd',
    batched_bwd_name: str = 'metaljax_flash_tri_attn_batched_bwd',
    fwd_fn=None,
    bwd_fn=None,
    batched_fwd_fn=None,
    batched_bwd_fn=None,
):
    """Build a custom_vjp + custom_vmap Flash Triangle Attention op for T-batched vmap."""

    def _call_unbatched_fwd(q, k, v, m, b):
        if fwd_fn is not None:
            return fwd_fn(q, k, v, m, b)
        return jax.ffi.ffi_call(
            fwd_name,
            (
                jax.ShapeDtypeStruct(q.shape, q.dtype),
                jax.ShapeDtypeStruct((q.shape[0], q.shape[2], q.shape[1], 2), jnp.float32),
            ),
            vmap_method='sequential',
        )(q, k, v, m, b)

    def _call_batched_fwd(q, k, v, m, b):
        if batched_fwd_fn is not None:
            return batched_fwd_fn(q, k, v, m, b)
        t, bsz, nlen, nhead, hd = q.shape
        return jax.ffi.ffi_call(
            batched_fwd_name,
            (
                jax.ShapeDtypeStruct(q.shape, q.dtype),
                jax.ShapeDtypeStruct((t, bsz, nhead, nlen, 2), jnp.float32),
            ),
            vmap_method='sequential',
        )(q, k, v, m, b)

    def _call_unbatched_bwd(q, k, v, y, lse, dy, m, b):
        if bwd_fn is not None:
            return bwd_fn(q, k, v, y, lse, dy, m, b)
        return jax.ffi.ffi_call(
            bwd_name,
            (
                jax.ShapeDtypeStruct(q.shape, q.dtype),
                jax.ShapeDtypeStruct(k.shape, k.dtype),
                jax.ShapeDtypeStruct(v.shape, v.dtype),
                jax.ShapeDtypeStruct(b.shape, b.dtype),
            ),
            vmap_method='sequential',
        )(q, k, v, y, lse, dy, m, b)

    def _call_batched_bwd(q, k, v, y, lse, dy, m, b):
        if batched_bwd_fn is not None:
            return batched_bwd_fn(q, k, v, y, lse, dy, m, b)
        t = q.shape[0]
        db_shape = (t,) + b.shape if b.ndim == 3 else (t,) + b.shape[1:]
        return jax.ffi.ffi_call(
            batched_bwd_name,
            (
                jax.ShapeDtypeStruct(q.shape, q.dtype),
                jax.ShapeDtypeStruct(k.shape, k.dtype),
                jax.ShapeDtypeStruct(v.shape, v.dtype),
                jax.ShapeDtypeStruct(db_shape, b.dtype),
            ),
            vmap_method='sequential',
        )(q, k, v, y, lse, dy, m, b)

    @jax.custom_batching.custom_vmap
    def _fwd_prim(q, k, v, m, b):
        return _call_unbatched_fwd(q, k, v, m, b)

    @_fwd_prim.def_vmap
    def _fwd_prim_vmap(axis_size, in_batched, q, k, v, m, b):
        if batched_fwd_fn is None and in_batched[0]:
            qb = q
            kb = _expand_batch_dim(k, in_batched[1], axis_size)
            vb = _expand_batch_dim(v, in_batched[2], axis_size)
            mb, bb = m, b
        else:
            qb, kb, vb, mb, bb = (
                _expand_batch_dim(a, flg, axis_size)
                for a, flg in zip((q, k, v, m, b), in_batched)
            )
        return _call_batched_fwd(qb, kb, vb, mb, bb), (True, True)

    @jax.custom_batching.custom_vmap
    def _bwd_prim(q, k, v, y, lse, dy, m, b):
        return _call_unbatched_bwd(q, k, v, y, lse, dy, m, b)

    @_bwd_prim.def_vmap
    def _bwd_prim_vmap(axis_size, in_batched, q, k, v, y, lse, dy, m, b):
        if batched_bwd_fn is None and in_batched[0]:
            args = (
                q,
                _expand_batch_dim(k, in_batched[1], axis_size),
                _expand_batch_dim(v, in_batched[2], axis_size),
                _expand_batch_dim(y, in_batched[3], axis_size),
                _expand_batch_dim(lse, in_batched[4], axis_size),
                _expand_batch_dim(dy, in_batched[5], axis_size),
                m,
                b,
            )
        else:
            args = tuple(
                _expand_batch_dim(a, flg, axis_size)
                for a, flg in zip((q, k, v, y, lse, dy, m, b), in_batched)
            )
        return _call_batched_bwd(*args), (True, True, True, True)

    @jax.custom_vjp
    def _op(q, k, v, mask, nonbatched_bias):
        y, _ = _fwd_prim(q, k, v, mask.astype(q.dtype), nonbatched_bias.astype(q.dtype))
        return y

    def _op_fwd(q, k, v, mask, nonbatched_bias):
        m = mask.astype(q.dtype)
        b = nonbatched_bias.astype(q.dtype)
        y, lse = _fwd_prim(q, k, v, m, b)
        return y, (q, k, v, y, lse, mask, nonbatched_bias)

    def _op_bwd(res, g):
        q, k, v, y, lse, mask, nonbatched_bias = res
        dq, dk, dv, db = _bwd_prim(
            q, k, v, y, lse, g.astype(q.dtype), mask.astype(q.dtype), nonbatched_bias.astype(q.dtype)
        )
        return dq, dk, dv, jnp.zeros_like(mask), db.astype(nonbatched_bias.dtype)

    _op.defvjp(_op_fwd, _op_bwd)
    return _op


def make_batched_flash_tri_attn_qkvg_op(
    *,
    fwd_name: str = 'metaljax_flash_tri_attn_qkvg_fwd',
    bwd_name: str = 'metaljax_flash_tri_attn_qkvg_bwd',
    batched_fwd_name: str = 'metaljax_flash_tri_attn_qkvg_batched_fwd',
    batched_bwd_name: str = 'metaljax_flash_tri_attn_qkvg_batched_bwd',
    fwd_fn=None,
    bwd_fn=None,
    batched_fwd_fn=None,
    batched_bwd_fn=None,
):
    """Build a custom_vjp + custom_vmap Flash QKVG Triangle Attention op for T-batched vmap."""

    def _call_unbatched_fwd(qkvg, gb_b, m, b):
        if fwd_fn is not None:
            return fwd_fn(qkvg, gb_b, m, b)
        bsz, nlen, _, nhead, hd = qkvg.shape
        return jax.ffi.ffi_call(
            fwd_name,
            (
                jax.ShapeDtypeStruct((bsz, nlen, nhead, hd), qkvg.dtype),
                jax.ShapeDtypeStruct((bsz, nhead, nlen, 2), jnp.float32),
            ),
            vmap_method='sequential',
        )(qkvg, gb_b, m, b)

    def _call_batched_fwd(qkvg, gb_b, m, b):
        if batched_fwd_fn is not None:
            return batched_fwd_fn(qkvg, gb_b, m, b)
        t, bsz, nlen, _, nhead, hd = qkvg.shape
        return jax.ffi.ffi_call(
            batched_fwd_name,
            (
                jax.ShapeDtypeStruct((t, bsz, nlen, nhead, hd), qkvg.dtype),
                jax.ShapeDtypeStruct((t, bsz, nhead, nlen, 2), jnp.float32),
            ),
            vmap_method='sequential',
        )(qkvg, gb_b, m, b)

    def _call_unbatched_bwd(qkvg, gb_b, y, lse, dy, m, b):
        if bwd_fn is not None:
            return bwd_fn(qkvg, gb_b, y, lse, dy, m, b)
        return jax.ffi.ffi_call(
            bwd_name,
            (
                jax.ShapeDtypeStruct(qkvg.shape, qkvg.dtype),
                jax.ShapeDtypeStruct(b.shape, b.dtype),
            ),
            vmap_method='sequential',
        )(qkvg, gb_b, y, lse, dy, m, b)

    def _call_batched_bwd(qkvg, gb_b, y, lse, dy, m, b):
        if batched_bwd_fn is not None:
            return batched_bwd_fn(qkvg, gb_b, y, lse, dy, m, b)
        t = qkvg.shape[0]
        db_shape = (t,) + b.shape if b.ndim == 3 else (t,) + b.shape[1:]
        return jax.ffi.ffi_call(
            batched_bwd_name,
            (
                jax.ShapeDtypeStruct(qkvg.shape, qkvg.dtype),
                jax.ShapeDtypeStruct(db_shape, b.dtype),
            ),
            vmap_method='sequential',
        )(qkvg, gb_b, y, lse, dy, m, b)

    @jax.custom_batching.custom_vmap
    def _fwd_prim(qkvg, gb_b, m, b):
        return _call_unbatched_fwd(qkvg, gb_b, m, b)

    @_fwd_prim.def_vmap
    def _fwd_prim_vmap(axis_size, in_batched, qkvg, gb_b, m, b):
        if batched_fwd_fn is None and in_batched[0]:
            args = (qkvg, gb_b, m, b)
        else:
            args = tuple(
                _expand_batch_dim(a, flg, axis_size)
                for a, flg in zip((qkvg, gb_b, m, b), in_batched)
            )
        return _call_batched_fwd(*args), (True, True)

    @jax.custom_batching.custom_vmap
    def _bwd_prim(qkvg, gb_b, y, lse, dy, m, b):
        return _call_unbatched_bwd(qkvg, gb_b, y, lse, dy, m, b)

    @_bwd_prim.def_vmap
    def _bwd_prim_vmap(axis_size, in_batched, qkvg, gb_b, y, lse, dy, m, b):
        if batched_bwd_fn is None and in_batched[0]:
            args = (
                qkvg,
                gb_b,
                _expand_batch_dim(y, in_batched[2], axis_size),
                _expand_batch_dim(lse, in_batched[3], axis_size),
                _expand_batch_dim(dy, in_batched[4], axis_size),
                m,
                b,
            )
        else:
            args = tuple(
                _expand_batch_dim(a, flg, axis_size)
                for a, flg in zip((qkvg, gb_b, y, lse, dy, m, b), in_batched)
            )
        return _call_batched_bwd(*args), (True, True)

    @jax.custom_vjp
    def _op(qkvg, gb, mask, nonbatched_bias):
        y, _ = _fwd_prim(
            qkvg, gb.astype(qkvg.dtype), mask.astype(qkvg.dtype), nonbatched_bias.astype(qkvg.dtype)
        )
        return y

    def _op_fwd(qkvg, gb, mask, nonbatched_bias):
        gb_b = gb.astype(qkvg.dtype)
        m = mask.astype(qkvg.dtype)
        b = nonbatched_bias.astype(qkvg.dtype)
        y, lse = _fwd_prim(qkvg, gb_b, m, b)
        return y, (qkvg, gb, gb_b, y, lse, mask, nonbatched_bias)

    def _op_bwd(res, g_out):
        qkvg, gb, gb_b, y, lse, mask, nonbatched_bias = res
        dqkvg, db = _bwd_prim(
            qkvg, gb_b, y, lse, g_out.astype(qkvg.dtype), mask.astype(qkvg.dtype), nonbatched_bias.astype(qkvg.dtype)
        )
        dgb = jnp.sum(dqkvg[:, :, 3, :, :], axis=(0, 1), dtype=jnp.float32).astype(gb.dtype)
        return dqkvg, dgb, jnp.zeros_like(mask), db.astype(nonbatched_bias.dtype)

    _op.defvjp(_op_fwd, _op_bwd)
    return _op


# ---------------------------------------------------------------------------
# Flash Attention self-test (B=5,N=17,H=2 + fbc6+ production N=132 V3 tile)
# ---------------------------------------------------------------------------

_NAX_SELFTEST_OK = None
_METAL_FLASH_SELFTEST_CACHE: dict[tuple, bool] = {}


def _flash_selftest_dtype_key(environ=None) -> str:
    env = os.environ if environ is None else environ
    sg_dtype = str(env.get('METALJAX_SIMDGROUP_FLASH_DTYPE', '')).strip().lower()
    arch = str(env.get('MLX_METAL_GPU_ARCH', '')).strip().lower()
    return f'{sg_dtype}|{arch}' if arch else sg_dtype


def _selftest_kernel_env_fingerprint(environ=None) -> str:
    env = os.environ if environ is None else environ
    return '|'.join(
        f'{name}={str(env.get(name, "")).strip().lower()}'
        for name in _SELFTEST_KERNEL_ENV_VARS
    )


def _flash_selftest_plugin_key(caps: int | None = None) -> tuple:
    ident = metal_plugin_identity()
    c = metal_plugin_capabilities() if caps is None else int(caps)
    return (
        ident.get('version'),
        ident.get('path'),
        ident.get('sha256'),
        ident.get('mlx_sha256'),
        hex(c),
    )


def _resolve_flash_eligibility(*, caps: int | None = None, environ=None) -> dict:
    env = os.environ if environ is None else environ
    c = metal_plugin_capabilities() if caps is None else int(caps)
    fast_k_enabled = metal_fast_kernels_enabled(environ=env)
    policy_mod = _load_metal_execution_policy()
    if policy_mod is not None and hasattr(policy_mod, 'resolve_metal_flash_selection'):
        policy_env = env if fast_k_enabled else {**env, 'FREEBINDCRAFT_METAL_FAST_KERNELS': '0'}
        return policy_mod.resolve_metal_flash_selection(c, policy_env)
    nax_available = (c & 0x12) == 0x12
    r2_nax_available = (c & 0x1A) == 0x1A
    simdgroup_available = (c & 0x30) == 0x30
    force_sg = env.get('METALJAX_FORCE_SIMDGROUP_FLASH') == '1'
    simdgroup_opt_in = _env_opt_in('FREEBINDCRAFT_METAL_SIMDGROUP_FLASH', env) or force_sg
    flash_attn_val, _ = _parse_tri_state_env('FREEBINDCRAFT_METAL_FLASH_ATTN', env)
    qkvg_val, _ = _parse_tri_state_env('FREEBINDCRAFT_METAL_FLASH_QKVG', env)
    enabled_by_env = fast_k_enabled and (flash_attn_val is not False)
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
    check_n132: bool | None = None,
    caps: int | None = None,
    environ=None,
) -> tuple:
    env = os.environ if environ is None else environ
    eff_caps = metal_plugin_capabilities() if caps is None else int(caps)
    if backend is None:
        backend = _resolve_flash_eligibility(caps=eff_caps, environ=env)['backend']
    verify_d16 = bool(use_r2 or backend == 'simdgroup') if check_d16 is None else bool(check_d16)
    verify_n132 = bool(eff_caps & CAP_O2_DBIAS) if check_n132 is None else bool(check_n132)
    return (
        str(backend),
        _flash_selftest_dtype_key(env),
        _selftest_kernel_env_fingerprint(env),
        bool(use_r2),
        bool(verify_d16),
        bool(verify_n132),
        _SELFTEST_SCHEMA_TAG,
        _flash_selftest_plugin_key(eff_caps),
    )


def _selftest_disk_key(
    use_r2: bool,
    *,
    backend: str,
    verify_d16: bool,
    verify_n132: bool,
    caps: int | None = None,
    environ=None,
):
    """Build disk cache key via `functions.metal_memory_policy.make_metal_selftest_cache_key`."""
    mem_policy = _load_metal_memory_policy()
    make_key = getattr(mem_policy, 'make_metal_selftest_cache_key', None) if mem_policy is not None else None
    if not callable(make_key):
        return None, None
    env = os.environ if environ is None else environ
    ident = metal_plugin_identity()
    pol_ident_fn = getattr(mem_policy, 'metal_plugin_identity', None)
    pol_ident = {}
    if callable(pol_ident_fn):
        try:
            pol_ident = pol_ident_fn(caps=ident.get('caps')) or {}
        except Exception:
            pol_ident = {}
    eff_caps = metal_plugin_capabilities() if caps is None else int(caps)
    plugin_sha = ident.get('sha256') or pol_ident.get('dylib_sha256') or ''
    mlx_sha = ident.get('mlx_sha256') or ''
    chip = ident.get('device_kind') or pol_ident.get('chip') or ''
    macos_version = pol_ident.get('macos_version') or ''
    env_fp = _selftest_kernel_env_fingerprint(env)
    dtype_key = _flash_selftest_dtype_key(env)
    variant = (
        f'{backend}:r2={int(bool(use_r2))}:d16={int(bool(verify_d16))}'
        f':n132={int(bool(verify_n132))}:st={_SELFTEST_SCHEMA_TAG}'
        f':dtype={dtype_key}:mlx={mlx_sha}:{env_fp}'
    )
    try:
        key = make_key(
            plugin_sha256=plugin_sha,
            mlx_sha256=mlx_sha,
            caps=hex(eff_caps),
            chip=chip,
            macos_version=macos_version,
            kernel_env_vars=env_fp,
            variant=variant,
        )
    except TypeError:
        try:
            key = make_key(
                plugin_dylib_sha256=plugin_sha,
                caps_hex=hex(eff_caps),
                chip_name=chip,
                macos_version=macos_version,
                variant=variant,
                env=env,
            )
        except TypeError:
            try:
                key = make_key(
                    plugin_dylib_sha256=plugin_sha,
                    caps_hex=hex(eff_caps),
                    chip_name=chip,
                    macos_version=macos_version,
                    variant=variant,
                )
            except Exception:
                return mem_policy, None
        except Exception:
            return mem_policy, None
    except Exception:
        return mem_policy, None
    return mem_policy, key


def metal_effective_flash_info(*, caps: int | None = None, environ=None) -> dict:
    """Return structured effective Metal Flash Attention state shared by runtime, planner, and prep."""
    env = os.environ if environ is None else environ
    resolved = _resolve_flash_eligibility(caps=caps, environ=env)
    eff_caps = resolved['caps']
    backend = resolved['backend']
    eligible = resolved['eligible']
    r2_qkvg_eligible = resolved['r2_qkvg_eligible']
    support_d16 = resolved['support_d16']

    if eligible:
        cache_key = _metal_flash_selftest_cache_key(
            r2_qkvg_eligible,
            backend=backend,
            check_d16=support_d16,
            caps=eff_caps,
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
        'caps': eff_caps,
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
        'o2_dbias': bool(eff_caps & CAP_O2_DBIAS),
        'native_batched_ffi': bool(eff_caps & CAP_NATIVE_BATCHED_FFI),
        'super_kernels': bool(eff_caps & CAP_SUPER_KERNELS),
        'wave5_kernels': bool(eff_caps & CAP_WAVE5_KERNELS),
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


def _apply_all_masked_row_guard(bias, nlen: int):
    """Unmask col 0 on all-masked rows so LSE stays finite and return (safe_bias, row_valid_out)."""
    has_valid = jnp.any(bias > -1e4, axis=-1, keepdims=True)
    fallback_col0 = jnp.full((1, 1, 1, nlen), -1e9, dtype=bias.dtype).at[..., 0].set(0.0)
    safe_bias = jnp.where(has_valid, bias, fallback_col0)
    row_valid_out = has_valid.reshape((-1, 1, 1, 1))
    return safe_bias, row_valid_out


def _verify_metal_flash_attn(
    use_r2: bool,
    *,
    check_d16: bool | None = None,
    check_n132: bool | None = None,
    backend: str | None = None,
) -> bool:
    """Run a synchronous Metal Flash Attention self-test on B=5,N=17,H=2 (+ B=4,N=132,H=2 on fbc6+).

    Exercises:
      - `B=5, N=17, H=2` (`nbg=2`: all 4 simdgroups in `bg=0`, ragged `b_ok` in `bg=1`,
        and multi-group `dBias` reduction), broadcast + all-masked row, nonzero bias.
      - On fbc6+ (`caps & 0x40`) or when `check_n132=True`, also exercises `B=4, N=132, H=2`
        (production V3 forward tile `N > 128, N % 4 == 0` + multi-slab `dBslab` backward)
        with the all-masked row guard verifying exact zero dead-row gradient leakage.
      - Independent verification of `Y`, `dQ`, `dK`, `dV`, `dGate`, `dGateBias`, and `dBias`
        against FP32 reference across separate `D=32`, separate `D=16` (whenever `D=16`
        is enabled), and fused QKVG `D=32`/`D=16` (when `use_r2=True`).
      - Integrates optional disk cache via `functions.metal_memory_policy`.
    """
    global _NAX_SELFTEST_OK
    resolved_backend = (
        _resolve_flash_eligibility()['backend'] if backend is None else str(backend)
    )
    verify_d16 = bool(use_r2 or resolved_backend == 'simdgroup') if check_d16 is None else bool(check_d16)
    verify_n132 = bool(metal_plugin_has_o2_dbias() if check_n132 is None else check_n132)
    cache_key = _metal_flash_selftest_cache_key(
        use_r2,
        backend=resolved_backend,
        check_d16=verify_d16,
        check_n132=verify_n132,
    )
    if cache_key in _METAL_FLASH_SELFTEST_CACHE:
        _NAX_SELFTEST_OK = _METAL_FLASH_SELFTEST_CACHE[cache_key]
        return _NAX_SELFTEST_OK

    mem_policy, disk_key = _selftest_disk_key(
        use_r2,
        backend=resolved_backend,
        verify_d16=verify_d16,
        verify_n132=verify_n132,
    )
    if mem_policy is not None and disk_key is not None:
        loader = getattr(mem_policy, 'load_cached_metal_selftest', None)
        if callable(loader):
            try:
                if loader(disk_key) is True:
                    _METAL_FLASH_SELFTEST_CACHE[cache_key] = True
                    _NAX_SELFTEST_OK = True
                    return True
            except Exception:
                pass

    try:
        # B=5, N=17, H=2 -> nbg=2 (full 4-simdgroup bg=0 + ragged bg=1) & partial 1-row tail tile.
        b, n, h = 5, 17, 2
        bias = jax.random.normal(jax.random.PRNGKey(3), (h, n, n), jnp.bfloat16) * 0.3
        mask_full = (
            jnp.zeros((b, 1, 1, n), jnp.bfloat16)
            .at[0, :, :, :].set(-1e9)
            .at[1:4, :, :, -2:].set(-1e9)
            .at[4, :, :, -3:].set(-1e9)
        )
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
                    and _tensor_parity_ok(dqkvg[:, :, 0], ref_dqkvg[:, :, 0])
                    and _tensor_parity_ok(dqkvg[:, :, 1], ref_dqkvg[:, :, 1])
                    and _tensor_parity_ok(dqkvg[:, :, 2], ref_dqkvg[:, :, 2])
                    and _tensor_parity_ok(dqkvg[:, :, 3], ref_dqkvg[:, :, 3])
                    and _tensor_parity_ok(dgb, ref_dgb)
                    and _tensor_parity_ok(db, ref_db)
                ):
                    return False
            return True

        def _check_n132_case(head_dim: int, is_qkvg: bool, seed_base: int) -> bool:
            """Production V3 tile check (B=4, N=132, H=2) with dead-row leakage guard."""
            b2, n2, h2 = 4, 132, 2
            live = b2 - 1
            mask2 = jnp.zeros((b2, 1, 1, n2), jnp.float32).at[live, :, :, :].set(-1e9)
            safe_mask2, row_valid2 = _apply_all_masked_row_guard(mask2, n2)
            bias2 = jax.random.normal(jax.random.PRNGKey(seed_base + 50), (h2, n2, n2), jnp.bfloat16) * 0.1
            if not is_qkvg:
                q2 = jax.random.normal(jax.random.PRNGKey(seed_base), (b2, n2, h2, head_dim), jnp.bfloat16) * 0.2
                k2 = jax.random.normal(jax.random.PRNGKey(seed_base + 1), (b2, n2, h2, head_dim), jnp.bfloat16) * 0.2
                v2 = jax.random.normal(jax.random.PRNGKey(seed_base + 2), (b2, n2, h2, head_dim), jnp.bfloat16) * 0.2
                cot2 = jax.random.normal(jax.random.PRNGKey(seed_base + 9), (b2, n2, h2, head_dim), jnp.float32) * 0.5

                def _got2(qq, bb):
                    out = _metal_flash_tri_attn(qq, k2, v2, safe_mask2, bb)
                    out = jnp.where(row_valid2, out, jnp.zeros((), dtype=out.dtype))
                    return jnp.sum(out.astype(jnp.float32) * cot2)

                def _ref2(qq, bb):
                    logits = jnp.clip(
                        jnp.einsum('bqhc,bkhc->bhqk', qq[:live].astype(jnp.float32), k2[:live].astype(jnp.float32))
                        + bb.astype(jnp.float32),
                        -1e8,
                        1e8,
                    )
                    out = jnp.einsum('bhqk,bkhc->bqhc', jax.nn.softmax(logits, axis=-1), v2[:live].astype(jnp.float32))
                    return jnp.sum(out * cot2[:live])

                y2, (gq2, db2) = jax.jit(jax.value_and_grad(_got2, argnums=(0, 1)))(q2, bias2)
                ry2, (rgq2, rdb2) = jax.jit(jax.value_and_grad(_ref2, argnums=(0, 1)))(q2, bias2)
                return (
                    bool(jnp.isfinite(y2))
                    and bool(jnp.all(jnp.isfinite(gq2)))
                    and bool(jnp.all(jnp.isfinite(db2)))
                    and float(jnp.max(jnp.abs(gq2[live:]))) == 0.0
                    and abs(float(y2) - float(ry2)) <= max(1e-2, 5e-2 * abs(float(ry2)))
                    and _tensor_parity_ok(gq2[:live], rgq2[:live])
                    and _tensor_parity_ok(db2, rdb2)
                )

            qkvg2 = jax.random.normal(jax.random.PRNGKey(seed_base), (b2, n2, 4, h2, head_dim), jnp.bfloat16) * 0.2
            gb2 = jnp.ones((h2, head_dim), jnp.bfloat16)
            cot2 = jax.random.normal(jax.random.PRNGKey(seed_base + 20), (b2, n2, h2, head_dim), jnp.float32) * 0.5

            def _got_q2(x, bb):
                out = _metal_flash_tri_attn_qkvg(x, gb2, safe_mask2, bb)
                out = jnp.where(row_valid2, out, jnp.zeros((), dtype=out.dtype))
                return jnp.sum(out.astype(jnp.float32) * cot2)

            def _ref_q2(x, bb):
                xf = x[:live].astype(jnp.float32)
                qf, kf, vf, gf = xf[:, :, 0], xf[:, :, 1], xf[:, :, 2], xf[:, :, 3]
                logits = jnp.clip(
                    jnp.einsum('bqhc,bkhc->bhqk', qf, kf) + bb.astype(jnp.float32),
                    -1e8,
                    1e8,
                )
                ao = jnp.einsum('bhqk,bkhc->bqhc', jax.nn.softmax(logits, axis=-1), vf)
                out = ao * jax.nn.sigmoid(gf + gb2.astype(jnp.float32))
                return jnp.sum(out * cot2[:live])

            y2, (gq2, db2) = jax.jit(jax.value_and_grad(_got_q2, argnums=(0, 1)))(qkvg2, bias2)
            ry2, (rgq2, rdb2) = jax.jit(jax.value_and_grad(_ref_q2, argnums=(0, 1)))(qkvg2, bias2)
            return (
                bool(jnp.isfinite(y2))
                and bool(jnp.all(jnp.isfinite(gq2)))
                and bool(jnp.all(jnp.isfinite(db2)))
                and float(jnp.max(jnp.abs(gq2[live:]))) == 0.0
                and abs(float(y2) - float(ry2)) <= max(1e-2, 5e-2 * abs(float(ry2)))
                and _tensor_parity_ok(gq2[:live], rgq2[:live])
                and _tensor_parity_ok(db2, rdb2)
            )

        ok = _check_sep(32, 10)
        if ok and verify_d16:
            ok = _check_sep(16, 20)
        if ok and use_r2:
            ok = _check_qkvg(32, 30) and (not verify_d16 or _check_qkvg(16, 40))
        if ok and verify_n132:
            ok = _check_n132_case(32, False, 132)
            if ok and verify_d16:
                ok = _check_n132_case(16, False, 148)
            if ok and use_r2:
                ok = _check_n132_case(32, True, 164) and (
                    not verify_d16 or _check_n132_case(16, True, 180)
                )

        _METAL_FLASH_SELFTEST_CACHE[cache_key] = bool(ok)
        _NAX_SELFTEST_OK = bool(ok)
        if ok and mem_policy is not None and disk_key is not None:
            saver = getattr(mem_policy, 'save_cached_metal_selftest', None)
            if callable(saver):
                try:
                    saver(disk_key, True)
                except Exception:
                    pass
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
    Routes through native T-batched FFI ops when `caps & 0x80` is enabled.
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

        # Guard all-masked rows (e.g. padded rows) so LSE is finite and dead rows cannot leak dBias.
        safe_bias, row_valid_out = _apply_all_masked_row_guard(bias, nlen)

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
            qkvg_op = (
                _metal_flash_tri_attn_qkvg_batched
                if native_batched_ffi_available('flash_tri_attn_qkvg')
                else _metal_flash_tri_attn_qkvg
            )
            weighted_avg = qkvg_op(qkvg, gating_bias, safe_bias, nonbatched_bias)
            weighted_avg = jnp.where(row_valid_out, weighted_avg, jnp.zeros((), dtype=weighted_avg.dtype))
        else:
            q = jnp.einsum('bqa,ahc->bqhc', q_data, q_weights * q_scale)
            k = jnp.einsum('bka,ahc->bkhc', m_data, k_weights)
            v = jnp.einsum('bka,ahc->bkhc', m_data, v_weights)
            flash_op = (
                _metal_flash_tri_attn_batched
                if native_batched_ffi_available('flash_tri_attn')
                else _metal_flash_tri_attn
            )
            weighted_avg = flash_op(q, k, v, safe_bias, nonbatched_bias)
            weighted_avg = jnp.where(row_valid_out, weighted_avg, jnp.zeros((), dtype=weighted_avg.dtype))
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
        # Preserve matmul + o_bias fusion (do NOT split o_bias out of addmm).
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


# ---------------------------------------------------------------------------
# Haiku LayerNorm FFI primitives (unbatched & native T-batched)
# ---------------------------------------------------------------------------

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


def make_batched_haiku_layernorm_op(*, fwd_fn=None, bwd_fn=None):
    """Build a custom_vjp + custom_vmap Haiku LayerNorm op expanding leading dims to 1 dispatch."""

    def _call_fwd(x, sf, of, ef):
        if fwd_fn is not None:
            return fwd_fn(x, sf, of, ef)
        return jax.ffi.ffi_call(
            'metaljax_haiku_ln_fwd',
            (
                jax.ShapeDtypeStruct(x.shape, x.dtype),
                jax.ShapeDtypeStruct(x.shape[:-1] + (2,), jnp.float32),
            ),
            vmap_method='sequential',
        )(x, sf, of, ef)

    def _call_dx_bwd(x, sf, stats, dy):
        if bwd_fn is not None:
            return bwd_fn(x, sf, stats, dy)[0]
        dx, _, _ = jax.ffi.ffi_call(
            'metaljax_haiku_ln_bwd',
            (
                jax.ShapeDtypeStruct(x.shape, x.dtype),
                jax.ShapeDtypeStruct(sf.shape, jnp.float32),
                jax.ShapeDtypeStruct(sf.shape, jnp.float32),
            ),
            vmap_method='sequential',
        )(x, sf, stats, dy)
        return dx

    @jax.custom_batching.custom_vmap
    def _fwd_prim(x, sf, of, ef):
        return _call_fwd(x, sf, of, ef)

    @_fwd_prim.def_vmap
    def _fwd_prim_vmap(axis_size, in_batched, x, sf, of, ef):
        x_b, sf_b, of_b, ef_b = in_batched
        if not sf_b and not of_b and not ef_b:
            xe = _expand_batch_dim(x, x_b, axis_size)
            return _call_fwd(xe, sf, of, ef), (True, True)
        y, stats = jax.vmap(_call_fwd, in_axes=tuple(0 if b else None for b in in_batched))(x, sf, of, ef)
        return (y, stats), (True, True)

    @jax.custom_batching.custom_vmap
    def _bwd_dx_prim(x, sf, stats, dy):
        return _call_dx_bwd(x, sf, stats, dy)

    @_bwd_dx_prim.def_vmap
    def _bwd_dx_prim_vmap(axis_size, in_batched, x, sf, stats, dy):
        x_b, sf_b, st_b, dy_b = in_batched
        if not sf_b:
            dx = _call_dx_bwd(
                _expand_batch_dim(x, x_b, axis_size),
                sf,
                _expand_batch_dim(stats, st_b, axis_size),
                _expand_batch_dim(dy, dy_b, axis_size),
            )
            return dx, True
        out = jax.vmap(_call_dx_bwd, in_axes=tuple(0 if b else None for b in in_batched))(x, sf, stats, dy)
        return out, True

    @jax.custom_vjp
    def _op(x, scale, offset, eps):
        y, _ = _fwd_prim(x, scale.astype(jnp.float32), offset.astype(jnp.float32), eps.astype(jnp.float32))
        return y

    def _op_fwd(x, scale, offset, eps):
        sf = scale.astype(jnp.float32)
        of = offset.astype(jnp.float32)
        ef = eps.astype(jnp.float32)
        y, stats = _fwd_prim(x, sf, of, ef)
        return y, (x, sf, scale, offset, eps, stats)

    def _op_bwd(res, dy):
        x, sf, scale, offset, eps, stats = res
        dy_c = dy.astype(x.dtype)
        dx = _bwd_dx_prim(x, sf, stats, dy_c)
        # Python-side param grads so XLA DCE drops them when AF2 weights are frozen.
        dy_f = dy_c.astype(jnp.float32)
        xhat = (x.astype(jnp.float32) - stats[..., 0:1]) * stats[..., 1:2]
        reduce_axes = tuple(range(x.ndim - 1))
        dscale = jnp.sum(dy_f * xhat, axis=reduce_axes, dtype=jnp.float32).astype(scale.dtype)
        doffset = jnp.sum(dy_f, axis=reduce_axes, dtype=jnp.float32).astype(offset.dtype)
        return dx, dscale, doffset, jnp.zeros_like(eps)

    _op.defvjp(_op_fwd, _op_bwd)
    return _op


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
        ln_op = (
            _metal_haiku_layernorm_batched
            if native_batched_ffi_available('haiku_ln')
            else _metal_haiku_layernorm
        )
        return ln_op(x, scale, offset, eps)

    cls.__call__ = hk_module.wrap_method('__call__', _patched_ln_call, lambda c=cls: c)
    cls._fbc_ln_patched = True
    return True


# ---------------------------------------------------------------------------
# TriangleMultiplication FFI primitives (v1, PG4, PG4-CenterLN, batched)
# ---------------------------------------------------------------------------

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


def make_batched_tri_mul_pg4_op(
    incoming: bool,
    *,
    fwd_fn=None,
    bwd_fn=None,
    batched_fwd_fn=None,
    batched_bwd_fn=None,
):
    """Build a custom_vjp + custom_vmap rank-polymorphic TriMul PG4 op for T-batched vmap."""
    suffix = 'in' if incoming else 'out'
    fwd_name = f'metaljax_tri_mul_pg4_{suffix}_fwd'
    bwd_name = f'metaljax_tri_mul_pg4_{suffix}_bwd'

    def _call_unbatched_fwd(pg, bb, mb):
        if fwd_fn is not None:
            return fwd_fn(pg, bb, mb)
        n, _, c4 = pg.shape
        c = c4 // 4
        return jax.ffi.ffi_call(
            fwd_name,
            (
                jax.ShapeDtypeStruct((n, n, c), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
            ),
            vmap_method='sequential',
        )(pg, bb, mb)

    def _call_batched_fwd(pg, bb, mb):
        if batched_fwd_fn is not None:
            return batched_fwd_fn(pg, bb, mb)
        t, n, _, c4 = pg.shape
        c = c4 // 4
        return jax.ffi.ffi_call(
            fwd_name,
            (
                jax.ShapeDtypeStruct((t, n, n, c), jnp.bfloat16),
                jax.ShapeDtypeStruct((t, c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((t, c, n, n), jnp.bfloat16),
            ),
            vmap_method='sequential',
        )(pg, bb, mb)

    def _call_unbatched_bwd(pg, bb, mb, at, bt, dy):
        if bwd_fn is not None:
            return bwd_fn(pg, bb, mb, at, bt, dy)
        return jax.ffi.ffi_call(
            bwd_name,
            jax.ShapeDtypeStruct(pg.shape, jnp.bfloat16),
            vmap_method='sequential',
        )(pg, bb, mb, at, bt, dy)

    def _call_batched_bwd(pg, bb, mb, at, bt, dy):
        if batched_bwd_fn is not None:
            return batched_bwd_fn(pg, bb, mb, at, bt, dy)
        return jax.ffi.ffi_call(
            bwd_name,
            jax.ShapeDtypeStruct(pg.shape, jnp.bfloat16),
            vmap_method='sequential',
        )(pg, bb, mb, at, bt, dy)

    @jax.custom_batching.custom_vmap
    def _fwd_prim(pg, bb, mb):
        return _call_unbatched_fwd(pg, bb, mb)

    @_fwd_prim.def_vmap
    def _fwd_prim_vmap(axis_size, in_batched, pg, bb, mb):
        if batched_fwd_fn is None and not in_batched[1]:
            pg_b = _expand_batch_dim(pg, in_batched[0], axis_size)
            return _call_batched_fwd(pg_b, bb, mb), (True, True, True)
        if batched_fwd_fn is not None:
            args = tuple(_expand_batch_dim(a, flg, axis_size) for a, flg in zip((pg, bb, mb), in_batched))
            return _call_batched_fwd(*args), (True, True, True)
        out = jax.vmap(_call_unbatched_fwd, in_axes=tuple(0 if b else None for b in in_batched))(pg, bb, mb)
        return out, (True, True, True)

    @jax.custom_batching.custom_vmap
    def _bwd_prim(pg, bb, mb, at, bt, dy):
        return _call_unbatched_bwd(pg, bb, mb, at, bt, dy)

    @_bwd_prim.def_vmap
    def _bwd_prim_vmap(axis_size, in_batched, pg, bb, mb, at, bt, dy):
        if batched_bwd_fn is None and not in_batched[1]:
            args = (
                _expand_batch_dim(pg, in_batched[0], axis_size),
                bb,
                mb,
                _expand_batch_dim(at, in_batched[3], axis_size),
                _expand_batch_dim(bt, in_batched[4], axis_size),
                _expand_batch_dim(dy, in_batched[5], axis_size),
            )
            return _call_batched_bwd(*args), True
        if batched_bwd_fn is not None:
            args = tuple(
                _expand_batch_dim(a, flg, axis_size)
                for a, flg in zip((pg, bb, mb, at, bt, dy), in_batched)
            )
            return _call_batched_bwd(*args), True
        out = jax.vmap(_call_unbatched_bwd, in_axes=tuple(0 if b else None for b in in_batched))(
            pg, bb, mb, at, bt, dy
        )
        return out, True

    @jax.custom_vjp
    def _op(pg, bias, mask):
        y, _, _ = _fwd_prim(pg, bias.astype(jnp.bfloat16), mask.astype(jnp.bfloat16))
        return y

    def _op_fwd(pg, bias, mask):
        bb = bias.astype(jnp.bfloat16)
        mb = mask.astype(jnp.bfloat16)
        y, at, bt = _fwd_prim(pg, bb, mb)
        return y, (pg, bias, bb, mask, at, bt)

    def _op_bwd(res, dy):
        pg, bias, bb, mask, at, bt = res
        dpg = _bwd_prim(pg, bb, mask.astype(jnp.bfloat16), at, bt, dy.astype(jnp.bfloat16))
        db = jnp.sum(dpg, axis=(0, 1), dtype=jnp.float32).astype(bias.dtype)
        return dpg, db, jnp.zeros_like(mask)

    _op.defvjp(_op_fwd, _op_bwd)
    return _op


def _make_tri_mul_pg4_ln_op(incoming: bool):
    suffix = 'in' if incoming else 'out'
    fwd_name = f'metaljax_tri_mul_pg4_ln_{suffix}_fwd'
    bwd_name = f'metaljax_tri_mul_pg4_ln_{suffix}_bwd'

    @jax.custom_vjp
    def _op(pg, bias, mask, ln_scale, ln_offset, eps):
        n, _, c4 = pg.shape
        c = c4 // 4
        y_ln, _, _, _, _ = jax.ffi.ffi_call(
            fwd_name,
            (
                jax.ShapeDtypeStruct((n, n, c), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((n, n, 2), jnp.float32),
            ),
            vmap_method='sequential',
        )(
            pg,
            bias.astype(jnp.bfloat16),
            mask.astype(jnp.bfloat16),
            ln_scale.astype(jnp.float32),
            ln_offset.astype(jnp.float32),
            eps.astype(jnp.float32),
        )
        return y_ln

    def _fwd(pg, bias, mask, ln_scale, ln_offset, eps):
        n, _, c4 = pg.shape
        c = c4 // 4
        bb = bias.astype(jnp.bfloat16)
        mb = mask.astype(jnp.bfloat16)
        sf = ln_scale.astype(jnp.float32)
        of = ln_offset.astype(jnp.float32)
        ef = eps.astype(jnp.float32)
        y_ln, at, bt, yt, stats = jax.ffi.ffi_call(
            fwd_name,
            (
                jax.ShapeDtypeStruct((n, n, c), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((n, n, 2), jnp.float32),
            ),
            vmap_method='sequential',
        )(pg, bb, mb, sf, of, ef)
        return y_ln, (pg, bias, bb, mask, ln_scale, sf, ln_offset, eps, at, bt, yt, stats)

    def _bwd(res, dy_ln):
        pg, bias, bb, mask, ln_scale, sf, ln_offset, eps, at, bt, yt, stats = res
        dy_b = dy_ln.astype(jnp.bfloat16)
        dpg = jax.ffi.ffi_call(
            bwd_name,
            jax.ShapeDtypeStruct(pg.shape, jnp.bfloat16),
            vmap_method='sequential',
        )(pg, bb, mask.astype(jnp.bfloat16), at, bt, yt, stats, sf, dy_b)
        db = jnp.sum(dpg, axis=(0, 1), dtype=jnp.float32).astype(bias.dtype)
        y_mc = jnp.transpose(yt, (1, 2, 0)).astype(jnp.float32)
        xhat = (y_mc - stats[..., 0:1]) * stats[..., 1:2]
        dy_f = dy_b.astype(jnp.float32)
        d_scale = jnp.sum(dy_f * xhat, axis=(0, 1), dtype=jnp.float32).astype(ln_scale.dtype)
        d_offset = jnp.sum(dy_f, axis=(0, 1), dtype=jnp.float32).astype(ln_offset.dtype)
        return dpg, db, jnp.zeros_like(mask), d_scale, d_offset, jnp.zeros_like(eps)

    _op.defvjp(_fwd, _bwd)
    return _op


def make_batched_tri_mul_pg4_ln_op(
    incoming: bool,
    *,
    fwd_fn=None,
    bwd_fn=None,
    batched_fwd_fn=None,
    batched_bwd_fn=None,
):
    """Build a custom_vjp + custom_vmap fused TriMul-PG4-CenterLN op (fbc7 caps & 0x100)."""
    suffix = 'in' if incoming else 'out'
    fwd_name = f'metaljax_tri_mul_pg4_ln_{suffix}_fwd'
    bwd_name = f'metaljax_tri_mul_pg4_ln_{suffix}_bwd'

    def _call_unbatched_fwd(pg, bb, mb, sf, of, ef):
        if fwd_fn is not None:
            return fwd_fn(pg, bb, mb, sf, of, ef)
        n, _, c4 = pg.shape
        c = c4 // 4
        return jax.ffi.ffi_call(
            fwd_name,
            (
                jax.ShapeDtypeStruct((n, n, c), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((n, n, 2), jnp.float32),
            ),
            vmap_method='sequential',
        )(pg, bb, mb, sf, of, ef)

    def _call_batched_fwd(pg, bb, mb, sf, of, ef):
        if batched_fwd_fn is not None:
            return batched_fwd_fn(pg, bb, mb, sf, of, ef)
        t, n, _, c4 = pg.shape
        c = c4 // 4
        return jax.ffi.ffi_call(
            fwd_name,
            (
                jax.ShapeDtypeStruct((t, n, n, c), jnp.bfloat16),
                jax.ShapeDtypeStruct((t, c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((t, c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((t, c, n, n), jnp.bfloat16),
                jax.ShapeDtypeStruct((t, n, n, 2), jnp.float32),
            ),
            vmap_method='sequential',
        )(pg, bb, mb, sf, of, ef)

    def _call_unbatched_bwd(pg, bb, mb, at, bt, yt, stats, sf, dy_ln):
        if bwd_fn is not None:
            return bwd_fn(pg, bb, mb, at, bt, yt, stats, sf, dy_ln)
        return jax.ffi.ffi_call(
            bwd_name,
            jax.ShapeDtypeStruct(pg.shape, jnp.bfloat16),
            vmap_method='sequential',
        )(pg, bb, mb, at, bt, yt, stats, sf, dy_ln)

    def _call_batched_bwd(pg, bb, mb, at, bt, yt, stats, sf, dy_ln):
        if batched_bwd_fn is not None:
            return batched_bwd_fn(pg, bb, mb, at, bt, yt, stats, sf, dy_ln)
        return jax.ffi.ffi_call(
            bwd_name,
            jax.ShapeDtypeStruct(pg.shape, jnp.bfloat16),
            vmap_method='sequential',
        )(pg, bb, mb, at, bt, yt, stats, sf, dy_ln)

    @jax.custom_batching.custom_vmap
    def _fwd_prim(pg, bb, mb, sf, of, ef):
        return _call_unbatched_fwd(pg, bb, mb, sf, of, ef)

    @_fwd_prim.def_vmap
    def _fwd_prim_vmap(axis_size, in_batched, pg, bb, mb, sf, of, ef):
        if batched_fwd_fn is None and not any((in_batched[1], in_batched[3], in_batched[4], in_batched[5])):
            pg_b = _expand_batch_dim(pg, in_batched[0], axis_size)
            return _call_batched_fwd(pg_b, bb, mb, sf, of, ef), (True, True, True, True, True)
        if batched_fwd_fn is not None:
            args = tuple(
                _expand_batch_dim(a, flg, axis_size)
                for a, flg in zip((pg, bb, mb, sf, of, ef), in_batched)
            )
            return _call_batched_fwd(*args), (True, True, True, True, True)
        out = jax.vmap(_call_unbatched_fwd, in_axes=tuple(0 if b else None for b in in_batched))(
            pg, bb, mb, sf, of, ef
        )
        return out, (True, True, True, True, True)

    @jax.custom_batching.custom_vmap
    def _bwd_prim(pg, bb, mb, at, bt, yt, stats, sf, dy_ln):
        return _call_unbatched_bwd(pg, bb, mb, at, bt, yt, stats, sf, dy_ln)

    @_bwd_prim.def_vmap
    def _bwd_prim_vmap(axis_size, in_batched, pg, bb, mb, at, bt, yt, stats, sf, dy_ln):
        if batched_bwd_fn is None and not in_batched[1] and not in_batched[7]:
            args = (
                _expand_batch_dim(pg, in_batched[0], axis_size),
                bb,
                mb,
                _expand_batch_dim(at, in_batched[3], axis_size),
                _expand_batch_dim(bt, in_batched[4], axis_size),
                _expand_batch_dim(yt, in_batched[5], axis_size),
                _expand_batch_dim(stats, in_batched[6], axis_size),
                sf,
                _expand_batch_dim(dy_ln, in_batched[8], axis_size),
            )
            return _call_batched_bwd(*args), True
        if batched_bwd_fn is not None:
            args = tuple(
                _expand_batch_dim(a, flg, axis_size)
                for a, flg in zip((pg, bb, mb, at, bt, yt, stats, sf, dy_ln), in_batched)
            )
            return _call_batched_bwd(*args), True
        out = jax.vmap(_call_unbatched_bwd, in_axes=tuple(0 if b else None for b in in_batched))(
            pg, bb, mb, at, bt, yt, stats, sf, dy_ln
        )
        return out, True

    @jax.custom_vjp
    def _op(pg, bias, mask, ln_scale, ln_offset, eps):
        y_ln, _, _, _, _ = _fwd_prim(
            pg,
            bias.astype(jnp.bfloat16),
            mask.astype(jnp.bfloat16),
            ln_scale.astype(jnp.float32),
            ln_offset.astype(jnp.float32),
            eps.astype(jnp.float32),
        )
        return y_ln

    def _op_fwd(pg, bias, mask, ln_scale, ln_offset, eps):
        bb = bias.astype(jnp.bfloat16)
        mb = mask.astype(jnp.bfloat16)
        sf = ln_scale.astype(jnp.float32)
        of = ln_offset.astype(jnp.float32)
        ef = eps.astype(jnp.float32)
        y_ln, at, bt, yt, stats = _fwd_prim(pg, bb, mb, sf, of, ef)
        return y_ln, (pg, bias, bb, mask, ln_scale, sf, ln_offset, eps, at, bt, yt, stats)

    def _op_bwd(res, dy_ln):
        pg, bias, bb, mask, ln_scale, sf, ln_offset, eps, at, bt, yt, stats = res
        dy_b = dy_ln.astype(jnp.bfloat16)
        dpg = _bwd_prim(pg, bb, mask.astype(jnp.bfloat16), at, bt, yt, stats, sf, dy_b)
        db = jnp.sum(dpg, axis=(0, 1), dtype=jnp.float32).astype(bias.dtype)
        y_mc = jnp.transpose(yt, (1, 2, 0)).astype(jnp.float32)
        xhat = (y_mc - stats[..., 0:1]) * stats[..., 1:2]
        dy_f = dy_b.astype(jnp.float32)
        d_scale = jnp.sum(dy_f * xhat, axis=(0, 1), dtype=jnp.float32).astype(ln_scale.dtype)
        d_offset = jnp.sum(dy_f, axis=(0, 1), dtype=jnp.float32).astype(ln_offset.dtype)
        return dpg, db, jnp.zeros_like(mask), d_scale, d_offset, jnp.zeros_like(eps)

    _op.defvjp(_op_fwd, _op_bwd)
    return _op


# ---------------------------------------------------------------------------
# SRAM tile-fused BF16 NAX PairTransition FFI (caps & 0x100, need_mask 0x200)
# ---------------------------------------------------------------------------

def _unpack_relu_mask_lsb(relu_mask: jnp.ndarray, hidden_dim: int) -> jnp.ndarray:
    """Unpack uint32 LSB-first bitmask [..., ceil(H/32)] to bool [..., H]."""
    shifts = jnp.arange(32, dtype=jnp.uint32)
    bits = ((relu_mask[..., None] >> shifts) & jnp.uint32(1)).astype(jnp.bool_)
    return bits.reshape(relu_mask.shape[:-1] + (relu_mask.shape[-1] * 32,))[..., :hidden_dim]


def _pair_trans_ffi_kwargs(need_mask: int | None) -> dict:
    """Attach Wave 5.1 legacy backend_config need_mask hint only on caps & 0x200 (or explicit)."""
    if need_mask is None:
        return {}
    return {
        'custom_call_api_version': 2,
        'legacy_backend_config': f'need_mask={int(bool(need_mask))}',
    }


@jax.custom_vjp
def _metal_pair_transition_seq(x, w1, b1, w2, b2):
    hidden = w1.shape[1]
    mask_shape = x.shape[:-1] + ((hidden + 31) // 32,)
    extra = _pair_trans_ffi_kwargs(0 if metal_plugin_has_wave5_kernels() else None)
    out, _ = jax.ffi.ffi_call(
        'metaljax_pair_transition_fwd',
        (
            jax.ShapeDtypeStruct(x.shape, x.dtype),
            jax.ShapeDtypeStruct(mask_shape, jnp.uint32),
        ),
        vmap_method='sequential',
        **extra,
    )(x, w1.astype(x.dtype), b1.astype(x.dtype), w2.astype(x.dtype), b2.astype(x.dtype))
    return out


def _pair_trans_seq_fwd(x, w1, b1, w2, b2):
    hidden = w1.shape[1]
    mask_shape = x.shape[:-1] + ((hidden + 31) // 32,)
    w1_c, b1_c, w2_c, b2_c = (
        w1.astype(x.dtype), b1.astype(x.dtype), w2.astype(x.dtype), b2.astype(x.dtype),
    )
    extra = _pair_trans_ffi_kwargs(1 if metal_plugin_has_wave5_kernels() else None)
    out, relu_mask = jax.ffi.ffi_call(
        'metaljax_pair_transition_fwd',
        (
            jax.ShapeDtypeStruct(x.shape, x.dtype),
            jax.ShapeDtypeStruct(mask_shape, jnp.uint32),
        ),
        vmap_method='sequential',
        **extra,
    )(x, w1_c, b1_c, w2_c, b2_c)
    return out, (x, w1, b1, w2, b2, w1_c, b1_c, w2_c, b2_c, relu_mask)


def _pair_trans_seq_bwd(res, dy):
    x, w1, b1, w2, b2, w1_c, b1_c, w2_c, b2_c, relu_mask = res
    dx, dw1, db1, dw2, db2 = jax.ffi.ffi_call(
        'metaljax_pair_transition_bwd',
        (
            jax.ShapeDtypeStruct(x.shape, x.dtype),
            jax.ShapeDtypeStruct(w1_c.shape, w1_c.dtype),
            jax.ShapeDtypeStruct(b1_c.shape, b1_c.dtype),
            jax.ShapeDtypeStruct(w2_c.shape, w2_c.dtype),
            jax.ShapeDtypeStruct(b2_c.shape, b2_c.dtype),
        ),
        vmap_method='sequential',
    )(x, w1_c, b1_c, w2_c, b2_c, relu_mask, dy.astype(x.dtype))
    return dx, dw1.astype(w1.dtype), db1.astype(b1.dtype), dw2.astype(w2.dtype), db2.astype(b2.dtype)


_metal_pair_transition_seq.defvjp(_pair_trans_seq_fwd, _pair_trans_seq_bwd)


def make_batched_pair_transition_op(*, fwd_fn=None, bwd_fn=None, need_mask: int | None = None):
    """Build a rank-polymorphic custom_vjp + custom_vmap NAX PairTransition op (fbc7 caps & 0x100).

    On Wave 5.1 (`caps & 0x200`), primal inference calls (`_op`) emit `need_mask=0`
    while differentiated calls (`_op_fwd`) emit `need_mask=1`.
    """

    def _call_fwd(x, w1, b1, w2, b2, *, req_mask: bool):
        if fwd_fn is not None:
            return fwd_fn(x, w1, b1, w2, b2)
        hidden = w1.shape[1]
        mask_shape = x.shape[:-1] + ((hidden + 31) // 32,)
        eff_mask = (1 if req_mask else 0) if need_mask is None else int(bool(need_mask))
        extra = _pair_trans_ffi_kwargs(
            eff_mask if (need_mask is not None or metal_plugin_has_wave5_kernels()) else None
        )
        return jax.ffi.ffi_call(
            'metaljax_pair_transition_fwd',
            (
                jax.ShapeDtypeStruct(x.shape, x.dtype),
                jax.ShapeDtypeStruct(mask_shape, jnp.uint32),
            ),
            vmap_method='sequential',
            **extra,
        )(x, w1, b1, w2, b2)

    def _call_dx_bwd(x, w1, b1, w2, b2, relu_mask, dy):
        if bwd_fn is not None:
            return bwd_fn(x, w1, b1, w2, b2, relu_mask, dy)[0]
        dx, _, _, _, _ = jax.ffi.ffi_call(
            'metaljax_pair_transition_bwd',
            (
                jax.ShapeDtypeStruct(x.shape, x.dtype),
                jax.ShapeDtypeStruct(w1.shape, w1.dtype),
                jax.ShapeDtypeStruct(b1.shape, b1.dtype),
                jax.ShapeDtypeStruct(w2.shape, w2.dtype),
                jax.ShapeDtypeStruct(b2.shape, b2.dtype),
            ),
            vmap_method='sequential',
        )(x, w1, b1, w2, b2, relu_mask, dy)
        return dx

    def _make_fwd_prim(*, req_mask: bool):
        @jax.custom_batching.custom_vmap
        def _prim(x, w1, b1, w2, b2):
            return _call_fwd(x, w1, b1, w2, b2, req_mask=req_mask)

        @_prim.def_vmap
        def _prim_vmap(axis_size, in_batched, x, w1, b1, w2, b2):
            x_b, w1_b, b1_b, w2_b, b2_b = in_batched
            if not any((w1_b, b1_b, w2_b, b2_b)):
                xe = _expand_batch_dim(x, x_b, axis_size)
                return _call_fwd(xe, w1, b1, w2, b2, req_mask=req_mask), (True, True)
            out = jax.vmap(
                lambda xx, a, b, c, d: _call_fwd(xx, a, b, c, d, req_mask=req_mask),
                in_axes=tuple(0 if flg else None for flg in in_batched),
            )(x, w1, b1, w2, b2)
            return out, (True, True)

        return _prim

    _fwd_prim_nomask = _make_fwd_prim(req_mask=False)
    _fwd_prim_mask = _make_fwd_prim(req_mask=True)

    @jax.custom_batching.custom_vmap
    def _bwd_dx_prim(x, w1, b1, w2, b2, relu_mask, dy):
        return _call_dx_bwd(x, w1, b1, w2, b2, relu_mask, dy)

    @_bwd_dx_prim.def_vmap
    def _bwd_dx_prim_vmap(axis_size, in_batched, x, w1, b1, w2, b2, relu_mask, dy):
        x_b, w1_b, b1_b, w2_b, b2_b, m_b, dy_b = in_batched
        if not any((w1_b, b1_b, w2_b, b2_b)):
            dx = _call_dx_bwd(
                _expand_batch_dim(x, x_b, axis_size),
                w1,
                b1,
                w2,
                b2,
                _expand_batch_dim(relu_mask, m_b, axis_size),
                _expand_batch_dim(dy, dy_b, axis_size),
            )
            return dx, True
        out = jax.vmap(_call_dx_bwd, in_axes=tuple(0 if flg else None for flg in in_batched))(
            x, w1, b1, w2, b2, relu_mask, dy
        )
        return out, True

    @jax.custom_vjp
    def _op(x, w1, b1, w2, b2):
        out, _ = _fwd_prim_nomask(
            x, w1.astype(x.dtype), b1.astype(x.dtype), w2.astype(x.dtype), b2.astype(x.dtype)
        )
        return out

    def _op_fwd(x, w1, b1, w2, b2):
        w1_c = w1.astype(x.dtype)
        b1_c = b1.astype(x.dtype)
        w2_c = w2.astype(x.dtype)
        b2_c = b2.astype(x.dtype)
        out, relu_mask = _fwd_prim_mask(x, w1_c, b1_c, w2_c, b2_c)
        return out, (x, w1, b1, w2, b2, w1_c, b1_c, w2_c, b2_c, relu_mask)

    def _op_bwd(res, dy):
        x, w1, b1, w2, b2, w1_c, b1_c, w2_c, b2_c, relu_mask = res
        dy_c = dy.astype(x.dtype)
        dx = _bwd_dx_prim(x, w1_c, b1_c, w2_c, b2_c, relu_mask, dy_c)
        # Weight/bias grads computed in Python on logical unbatched shapes for 100% frozen-param DCE.
        c_in = x.shape[-1]
        c_hid = w1_c.shape[1]
        x_2d = x.reshape((-1, c_in)).astype(jnp.float32)
        dy_2d = dy_c.reshape((-1, c_in)).astype(jnp.float32)
        active = _unpack_relu_mask_lsb(relu_mask, c_hid).reshape((-1, c_hid))
        h_2d = jnp.where(active, jnp.matmul(x_2d, w1_c.astype(jnp.float32)) + b1_c.astype(jnp.float32), 0.0)
        dw2 = jnp.matmul(h_2d.T, dy_2d).astype(w2.dtype)
        db2 = jnp.sum(dy_2d, axis=0, dtype=jnp.float32).astype(b2.dtype)
        dh_2d = jnp.where(active, jnp.matmul(dy_2d, w2_c.astype(jnp.float32).T), 0.0)
        dw1 = jnp.matmul(x_2d.T, dh_2d).astype(w1.dtype)
        db1 = jnp.sum(dh_2d, axis=0, dtype=jnp.float32).astype(b1.dtype)
        return dx, dw1, db1, dw2, db2

    _op.defvjp(_op_fwd, _op_bwd)
    return _op


_metal_tri_mul_out = _make_tri_mul_op(incoming=False)
_metal_tri_mul_in = _make_tri_mul_op(incoming=True)
_metal_tri_mul_pg4_out = _make_tri_mul_pg4_op(incoming=False)
_metal_tri_mul_pg4_in = _make_tri_mul_pg4_op(incoming=True)
_metal_tri_mul_pg4_ln_out = _make_tri_mul_pg4_ln_op(incoming=False)
_metal_tri_mul_pg4_ln_in = _make_tri_mul_pg4_ln_op(incoming=True)
_metal_flash_tri_attn_batched = make_batched_flash_tri_attn_op()
_metal_flash_tri_attn_qkvg_batched = make_batched_flash_tri_attn_qkvg_op()
_metal_tri_mul_pg4_out_batched = make_batched_tri_mul_pg4_op(incoming=False)
_metal_tri_mul_pg4_in_batched = make_batched_tri_mul_pg4_op(incoming=True)
_metal_tri_mul_pg4_ln_out_batched = make_batched_tri_mul_pg4_ln_op(incoming=False)
_metal_tri_mul_pg4_ln_in_batched = make_batched_tri_mul_pg4_ln_op(incoming=True)
_metal_haiku_layernorm_batched = make_batched_haiku_layernorm_op()
_metal_pair_transition_batched = make_batched_pair_transition_op()


# ---------------------------------------------------------------------------
# Wave 5.1 EvoPostOp FFI custom-VJP + custom-vmap primitives (caps & 0x200)
# ---------------------------------------------------------------------------

def dropout_bcast_mode(broadcast_dim: int | None) -> int:
    """Map AF2 apply_dropout broadcast_dim to Wave 5.1 EvoPostOp bcast_mode."""
    if broadcast_dim is None:
        return 0
    if int(broadcast_dim) == 1:
        return 1
    if int(broadcast_dim) == 0:
        return 2
    raise ValueError(f'Unsupported EvoPostOp dropout broadcast_dim={broadcast_dim!r}; expected None, 0, or 1.')


def raw_rng_key_u32(rng_key) -> jnp.ndarray:
    """Unwrap a typed or legacy JAX PRNG key into raw uint32[2] (or [T, 2]) key bits."""
    if hasattr(rng_key, 'dtype') and jax.dtypes.issubdtype(rng_key.dtype, jax.dtypes.prng_key):
        return jax.random.key_data(rng_key).astype(jnp.uint32)
    return jnp.asarray(rng_key, dtype=jnp.uint32)


def _normalize_drop_rate(drop_rate) -> jnp.ndarray:
    arr = jnp.asarray(drop_rate, dtype=jnp.float32)
    if arr.ndim == 0:
        return arr.reshape((1,))
    return arr


def make_fused_drop_res_add_op(*, fwd_fn=None, bwd_fn=None):
    """Build custom_vjp + custom_vmap wrapper for metaljax_fused_drop_res_add_{fwd,bwd}.

    Canonical fbc7.2 FFI ABI (trailing float32[1] drop_rate):
      - fwd(residual, x, bias, rng_key[uint32], drop_rate[f32,1], *, bcast_mode, has_bias) -> y
      - bwd(dy, rng_key[uint32], drop_rate[f32,1], *, bcast_mode, has_bias) -> dx
    """
    prims_cache: dict[tuple[int, int], tuple] = {}

    def _call_fwd(residual, x, bias, rng_key, drop_rate, bcast_mode: int, has_bias: int):
        if fwd_fn is not None:
            return fwd_fn(residual, x, bias, rng_key, drop_rate, bcast_mode, has_bias)
        return jax.ffi.ffi_call(
            'metaljax_fused_drop_res_add_fwd',
            jax.ShapeDtypeStruct(residual.shape, residual.dtype),
            vmap_method='sequential',
        )(
            residual,
            x,
            bias,
            rng_key,
            drop_rate,
            bcast_mode=int(bcast_mode),
            has_bias=int(bool(has_bias)),
        )

    def _call_bwd(dy, rng_key, drop_rate, bcast_mode: int, has_bias: int):
        if bwd_fn is not None:
            return bwd_fn(dy, rng_key, drop_rate, bcast_mode, has_bias)
        return jax.ffi.ffi_call(
            'metaljax_fused_drop_res_add_bwd',
            jax.ShapeDtypeStruct(dy.shape, dy.dtype),
            vmap_method='sequential',
        )(
            dy,
            rng_key,
            drop_rate,
            bcast_mode=int(bcast_mode),
            has_bias=int(bool(has_bias)),
        )

    def _get_prims(bcast_mode: int, has_bias: int):
        key = (int(bcast_mode), int(bool(has_bias)))
        cached = prims_cache.get(key)
        if cached is not None:
            return cached
        bm, hb = key

        @jax.custom_batching.custom_vmap
        def _fwd_prim(residual, x, bias, rng_key, drop_rate):
            return _call_fwd(residual, x, bias, rng_key, drop_rate, bm, hb)

        @_fwd_prim.def_vmap
        def _fwd_prim_vmap(axis_size, in_batched, residual, x, bias, rng_key, drop_rate):
            r_b, x_b, b_b, k_b, dr_b = in_batched
            if not b_b and not dr_b:
                return (
                    _call_fwd(
                        _expand_batch_dim(residual, r_b, axis_size),
                        _expand_batch_dim(x, x_b, axis_size),
                        bias,
                        _expand_batch_dim(rng_key, k_b, axis_size),
                        drop_rate,
                        bm,
                        hb,
                    ),
                    True,
                )
            out = jax.vmap(
                lambda rr, xx, bb, kk, dd: _call_fwd(rr, xx, bb, kk, dd, bm, hb),
                in_axes=tuple(0 if flg else None for flg in in_batched),
            )(residual, x, bias, rng_key, drop_rate)
            return out, True

        @jax.custom_batching.custom_vmap
        def _bwd_prim(dy, rng_key, drop_rate):
            return _call_bwd(dy, rng_key, drop_rate, bm, hb)

        @_bwd_prim.def_vmap
        def _bwd_prim_vmap(axis_size, in_batched, dy, rng_key, drop_rate):
            dy_b, k_b, dr_b = in_batched
            if not dr_b:
                return (
                    _call_bwd(
                        _expand_batch_dim(dy, dy_b, axis_size),
                        _expand_batch_dim(rng_key, k_b, axis_size),
                        drop_rate,
                        bm,
                        hb,
                    ),
                    True,
                )
            out = jax.vmap(
                lambda dd, kk, dr: _call_bwd(dd, kk, dr, bm, hb),
                in_axes=tuple(0 if flg else None for flg in in_batched),
            )(dy, rng_key, drop_rate)
            return out, True

        prims_cache[key] = (_fwd_prim, _bwd_prim)
        return prims_cache[key]

    @partial(jax.custom_vjp, nondiff_argnums=(5, 6))
    def _op(residual, x, bias, rng_key, drop_rate, bcast_mode, has_bias):
        fwd_prim, _ = _get_prims(bcast_mode, has_bias)
        return fwd_prim(residual, x, bias, rng_key, drop_rate)

    def _op_fwd(residual, x, bias, rng_key, drop_rate, bcast_mode, has_bias):
        fwd_prim, _ = _get_prims(bcast_mode, has_bias)
        y = fwd_prim(residual, x, bias, rng_key, drop_rate)
        return y, (rng_key, drop_rate)

    def _op_bwd(bcast_mode, has_bias, res, dy):
        rng_key, drop_rate = res
        _, bwd_prim = _get_prims(bcast_mode, has_bias)
        dx = bwd_prim(dy, rng_key, drop_rate)
        return dy, dx, None, None, None

    _op.defvjp(_op_fwd, _op_bwd)
    return _op


_fused_drop_res_add_op = make_fused_drop_res_add_op()


def metal_fused_drop_res_add(
    residual: jnp.ndarray,
    x: jnp.ndarray,
    bias: jnp.ndarray | None,
    rng_key,
    drop_rate,
    bcast_mode: int = 0,
    has_bias: bool | int = True,
) -> jnp.ndarray:
    """Fused bias + broadcast dropout + residual add (fbc7.2 caps & 0x200)."""
    eff_has_bias = int(bool(has_bias) and bias is not None)
    b_arr = (
        jnp.zeros((int(x.shape[-1]),), dtype=x.dtype)
        if bias is None
        else bias.astype(x.dtype)
    )
    key_u32 = raw_rng_key_u32(rng_key)
    dr_arr = _normalize_drop_rate(drop_rate)
    return _fused_drop_res_add_op(
        residual, x.astype(residual.dtype), b_arr, key_u32, dr_arr, int(bcast_mode), eff_has_bias
    )


def make_fused_gate_drop_res_add_op(*, fwd_fn=None, bwd_fn=None):
    """Build custom_vjp + custom_vmap wrapper for metaljax_fused_gate_drop_res_add_{fwd,bwd}.

    Canonical fbc7.2 FFI ABI (trailing float32[1] drop_rate):
      - fwd(residual, x, bias, gate, gate_bias, rng_key[uint32], drop_rate[f32,1],
            *, bcast_mode, has_bias, has_gate_bias) -> y
      - bwd(dy, x, bias, gate, gate_bias, rng_key[uint32], drop_rate[f32,1],
            *, bcast_mode, has_bias, has_gate_bias) -> (dx, dgate)
    """
    prims_cache: dict[tuple[int, int, int], tuple] = {}

    def _call_fwd(
        residual, x, bias, gate, gate_bias, rng_key, drop_rate,
        bcast_mode: int, has_bias: int, has_gate_bias: int,
    ):
        if fwd_fn is not None:
            return fwd_fn(
                residual, x, bias, gate, gate_bias, rng_key, drop_rate,
                bcast_mode, has_bias, has_gate_bias,
            )
        return jax.ffi.ffi_call(
            'metaljax_fused_gate_drop_res_add_fwd',
            jax.ShapeDtypeStruct(residual.shape, residual.dtype),
            vmap_method='sequential',
        )(
            residual,
            x,
            bias,
            gate,
            gate_bias,
            rng_key,
            drop_rate,
            bcast_mode=int(bcast_mode),
            has_bias=int(bool(has_bias)),
            has_gate_bias=int(bool(has_gate_bias)),
        )

    def _call_bwd(
        dy, x, bias, gate, gate_bias, rng_key, drop_rate,
        bcast_mode: int, has_bias: int, has_gate_bias: int,
    ):
        if bwd_fn is not None:
            return bwd_fn(
                dy, x, bias, gate, gate_bias, rng_key, drop_rate,
                bcast_mode, has_bias, has_gate_bias,
            )
        return jax.ffi.ffi_call(
            'metaljax_fused_gate_drop_res_add_bwd',
            (
                jax.ShapeDtypeStruct(x.shape, x.dtype),
                jax.ShapeDtypeStruct(gate.shape, gate.dtype),
            ),
            vmap_method='sequential',
        )(
            dy,
            x,
            bias,
            gate,
            gate_bias,
            rng_key,
            drop_rate,
            bcast_mode=int(bcast_mode),
            has_bias=int(bool(has_bias)),
            has_gate_bias=int(bool(has_gate_bias)),
        )

    def _get_prims(bcast_mode: int, has_bias: int, has_gate_bias: int):
        key = (int(bcast_mode), int(bool(has_bias)), int(bool(has_gate_bias)))
        cached = prims_cache.get(key)
        if cached is not None:
            return cached
        bm, hb, hgb = key

        @jax.custom_batching.custom_vmap
        def _fwd_prim(residual, x, bias, gate, gate_bias, rng_key, drop_rate):
            return _call_fwd(residual, x, bias, gate, gate_bias, rng_key, drop_rate, bm, hb, hgb)

        @_fwd_prim.def_vmap
        def _fwd_prim_vmap(axis_size, in_batched, residual, x, bias, gate, gate_bias, rng_key, drop_rate):
            r_b, x_b, b_b, g_b, gb_b, k_b, dr_b = in_batched
            if not b_b and not gb_b and not dr_b:
                return (
                    _call_fwd(
                        _expand_batch_dim(residual, r_b, axis_size),
                        _expand_batch_dim(x, x_b, axis_size),
                        bias,
                        _expand_batch_dim(gate, g_b, axis_size),
                        gate_bias,
                        _expand_batch_dim(rng_key, k_b, axis_size),
                        drop_rate,
                        bm,
                        hb,
                        hgb,
                    ),
                    True,
                )
            out = jax.vmap(
                lambda rr, xx, bb, gg, gbb, kk, dr: _call_fwd(
                    rr, xx, bb, gg, gbb, kk, dr, bm, hb, hgb
                ),
                in_axes=tuple(0 if flg else None for flg in in_batched),
            )(residual, x, bias, gate, gate_bias, rng_key, drop_rate)
            return out, True

        @jax.custom_batching.custom_vmap
        def _bwd_prim(dy, x, bias, gate, gate_bias, rng_key, drop_rate):
            return _call_bwd(dy, x, bias, gate, gate_bias, rng_key, drop_rate, bm, hb, hgb)

        @_bwd_prim.def_vmap
        def _bwd_prim_vmap(axis_size, in_batched, dy, x, bias, gate, gate_bias, rng_key, drop_rate):
            dy_b, x_b, b_b, g_b, gb_b, k_b, dr_b = in_batched
            if not b_b and not gb_b and not dr_b:
                return (
                    _call_bwd(
                        _expand_batch_dim(dy, dy_b, axis_size),
                        _expand_batch_dim(x, x_b, axis_size),
                        bias,
                        _expand_batch_dim(gate, g_b, axis_size),
                        gate_bias,
                        _expand_batch_dim(rng_key, k_b, axis_size),
                        drop_rate,
                        bm,
                        hb,
                        hgb,
                    ),
                    (True, True),
                )
            out = jax.vmap(
                lambda dd, xx, bb, gg, gbb, kk, dr: _call_bwd(
                    dd, xx, bb, gg, gbb, kk, dr, bm, hb, hgb
                ),
                in_axes=tuple(0 if flg else None for flg in in_batched),
            )(dy, x, bias, gate, gate_bias, rng_key, drop_rate)
            return out, (True, True)

        prims_cache[key] = (_fwd_prim, _bwd_prim)
        return prims_cache[key]

    @partial(jax.custom_vjp, nondiff_argnums=(7, 8, 9))
    def _op(residual, x, bias, gate, gate_bias, rng_key, drop_rate, bcast_mode, has_bias, has_gate_bias):
        fwd_prim, _ = _get_prims(bcast_mode, has_bias, has_gate_bias)
        return fwd_prim(residual, x, bias, gate, gate_bias, rng_key, drop_rate)

    def _op_fwd(residual, x, bias, gate, gate_bias, rng_key, drop_rate, bcast_mode, has_bias, has_gate_bias):
        fwd_prim, _ = _get_prims(bcast_mode, has_bias, has_gate_bias)
        y = fwd_prim(residual, x, bias, gate, gate_bias, rng_key, drop_rate)
        return y, (x, bias, gate, gate_bias, rng_key, drop_rate)

    def _op_bwd(bcast_mode, has_bias, has_gate_bias, res, dy):
        x, bias, gate, gate_bias, rng_key, drop_rate = res
        _, bwd_prim = _get_prims(bcast_mode, has_bias, has_gate_bias)
        dy_c = dy.astype(x.dtype)
        dx, dgate = bwd_prim(dy_c, x, bias, gate, gate_bias, rng_key, drop_rate)
        reduce_axes = tuple(range(x.ndim - 1))
        dbias = (
            jnp.sum(dx, axis=reduce_axes, dtype=jnp.float32).astype(bias.dtype) if has_bias else None
        )
        dgate_bias = (
            jnp.sum(dgate, axis=reduce_axes, dtype=jnp.float32).astype(gate_bias.dtype)
            if has_gate_bias
            else None
        )
        return dy, dx, dbias, dgate, dgate_bias, None, None

    _op.defvjp(_op_fwd, _op_bwd)
    return _op


_fused_gate_drop_res_add_op = make_fused_gate_drop_res_add_op()


def metal_fused_gate_drop_res_add(
    residual: jnp.ndarray,
    x: jnp.ndarray,
    bias: jnp.ndarray | None,
    gate: jnp.ndarray,
    gate_bias: jnp.ndarray | None,
    rng_key,
    drop_rate,
    bcast_mode: int = 0,
    has_bias: bool | int = True,
    has_gate_bias: bool | int = True,
) -> jnp.ndarray:
    """Fused sigmoid(gate + gate_bias) * (x + bias) + dropout + residual add (fbc7.2)."""
    eff_has_bias = int(bool(has_bias) and bias is not None)
    eff_has_gate_bias = int(bool(has_gate_bias) and gate_bias is not None)
    b_arr = (
        jnp.zeros((int(x.shape[-1]),), dtype=x.dtype)
        if bias is None
        else bias.astype(x.dtype)
    )
    gb_arr = (
        jnp.zeros((int(gate.shape[-1]),), dtype=gate.dtype)
        if gate_bias is None
        else gate_bias.astype(gate.dtype)
    )
    key_u32 = raw_rng_key_u32(rng_key)
    dr_arr = _normalize_drop_rate(drop_rate)
    return _fused_gate_drop_res_add_op(
        residual,
        x.astype(residual.dtype),
        b_arr,
        gate.astype(residual.dtype),
        gb_arr,
        key_u32,
        dr_arr,
        int(bcast_mode),
        eff_has_bias,
        eff_has_gate_bias,
    )


def make_fused_res_ln_op(*, fwd_fn=None, bwd_fn=None):
    """Build custom_vjp + custom_vmap wrapper for metaljax_fused_res_ln_{fwd,bwd}.

    Canonical fbc7.2 FFI ABI (trailing float32[1] eps):
      - fwd(residual, delta, gamma, beta, eps[f32,1]) -> (res_out, ln_out)
      - bwd(d_res_out, d_ln_out, res_out, gamma, eps[f32,1]) -> d_in
    """

    def _call_fwd(residual, delta, gamma, beta, eps):
        if fwd_fn is not None:
            return fwd_fn(residual, delta, gamma, beta, eps)
        return jax.ffi.ffi_call(
            'metaljax_fused_res_ln_fwd',
            (
                jax.ShapeDtypeStruct(residual.shape, residual.dtype),
                jax.ShapeDtypeStruct(residual.shape, residual.dtype),
            ),
            vmap_method='sequential',
        )(residual, delta, gamma, beta, eps)

    def _call_bwd(d_res_out, d_ln_out, res_out, gamma, eps):
        if bwd_fn is not None:
            return bwd_fn(d_res_out, d_ln_out, res_out, gamma, eps)
        return jax.ffi.ffi_call(
            'metaljax_fused_res_ln_bwd',
            jax.ShapeDtypeStruct(res_out.shape, res_out.dtype),
            vmap_method='sequential',
        )(d_res_out, d_ln_out, res_out, gamma, eps)

    @jax.custom_batching.custom_vmap
    def _fwd_prim(residual, delta, gamma, beta, eps):
        return _call_fwd(residual, delta, gamma, beta, eps)

    @_fwd_prim.def_vmap
    def _fwd_prim_vmap(axis_size, in_batched, residual, delta, gamma, beta, eps):
        r_b, d_b, g_b, b_b, e_b = in_batched
        if not g_b and not b_b and not e_b:
            return (
                _call_fwd(
                    _expand_batch_dim(residual, r_b, axis_size),
                    _expand_batch_dim(delta, d_b, axis_size),
                    gamma,
                    beta,
                    eps,
                ),
                (True, True),
            )
        out = jax.vmap(_call_fwd, in_axes=tuple(0 if flg else None for flg in in_batched))(
            residual, delta, gamma, beta, eps
        )
        return out, (True, True)

    @jax.custom_batching.custom_vmap
    def _bwd_prim(d_res_out, d_ln_out, res_out, gamma, eps):
        return _call_bwd(d_res_out, d_ln_out, res_out, gamma, eps)

    @_bwd_prim.def_vmap
    def _bwd_prim_vmap(axis_size, in_batched, d_res_out, d_ln_out, res_out, gamma, eps):
        dr_b, dl_b, s_b, g_b, e_b = in_batched
        if not g_b and not e_b:
            return (
                _call_bwd(
                    _expand_batch_dim(d_res_out, dr_b, axis_size),
                    _expand_batch_dim(d_ln_out, dl_b, axis_size),
                    _expand_batch_dim(res_out, s_b, axis_size),
                    gamma,
                    eps,
                ),
                True,
            )
        out = jax.vmap(_call_bwd, in_axes=tuple(0 if flg else None for flg in in_batched))(
            d_res_out, d_ln_out, res_out, gamma, eps
        )
        return out, True

    @jax.custom_vjp
    def _op(residual, delta, gamma, beta, eps):
        res_out, ln_out = _fwd_prim(
            residual,
            delta.astype(residual.dtype),
            gamma.astype(jnp.float32),
            beta.astype(jnp.float32),
            eps.astype(jnp.float32),
        )
        return res_out, ln_out

    def _op_fwd(residual, delta, gamma, beta, eps):
        gf = gamma.astype(jnp.float32)
        bf = beta.astype(jnp.float32)
        ef = eps.astype(jnp.float32)
        res_out, ln_out = _fwd_prim(residual, delta.astype(residual.dtype), gf, bf, ef)
        return (res_out, ln_out), (res_out, gf, gamma, beta, ef, eps)

    def _op_bwd(res, cot):
        res_out, gf, gamma, beta, ef, eps = res
        d_res_out, d_ln_out = cot
        d_res_c = d_res_out.astype(res_out.dtype)
        d_ln_c = d_ln_out.astype(res_out.dtype)
        d_in = _bwd_prim(d_res_c, d_ln_c, res_out, gf, ef)
        # Python-side param grads so XLA DCE drops them completely when AF2 weights are frozen.
        s_f = res_out.astype(jnp.float32)
        mean = jnp.mean(s_f, axis=-1, keepdims=True)
        rstd = jax.lax.rsqrt(jnp.var(s_f, axis=-1, keepdims=True) + ef)
        xhat = (s_f - mean) * rstd
        d_ln_f = d_ln_c.astype(jnp.float32)
        reduce_axes = tuple(range(res_out.ndim - 1))
        d_gamma = jnp.sum(d_ln_f * xhat, axis=reduce_axes, dtype=jnp.float32).astype(gamma.dtype)
        d_beta = jnp.sum(d_ln_f, axis=reduce_axes, dtype=jnp.float32).astype(beta.dtype)
        return d_in, d_in, d_gamma, d_beta, jnp.zeros_like(eps)

    _op.defvjp(_op_fwd, _op_bwd)
    return _op


_fused_res_ln_op = make_fused_res_ln_op()


def metal_fused_res_ln(
    residual: jnp.ndarray,
    delta: jnp.ndarray,
    gamma: jnp.ndarray,
    beta: jnp.ndarray,
    eps: float | jnp.ndarray = 1e-5,
) -> tuple[jnp.ndarray, jnp.ndarray]:
    """Fused residual add + Haiku LayerNorm returning ``(residual + delta, ln(residual + delta))``."""
    eps_arr = jnp.asarray(eps, dtype=jnp.float32).reshape((1,))
    return _fused_res_ln_op(residual, delta, gamma, beta, eps_arr)


# ---------------------------------------------------------------------------
# AF2 module patchers (TriMul, Transition, EvoPostOp)
# ---------------------------------------------------------------------------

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
    """Route fused & unfused AF2 TriangleMultiplication to PG4 / PG4-CenterLN Metal kernels."""
    if not metal_plugin_has_fbc_kernels():
        return False
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules, common_modules, utils

    cls = getattr(modules, 'TriangleMultiplication', None)
    if cls is None:
        return False
    if getattr(cls, '_fbc_tm_patched', False):
        return True
    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, '__wrapped__', orig_call)
    LinearParams = _make_linear_param_getter()

    def _patched_tm_call(
        self,
        left_act,
        left_mask,
        *,
        pre_delta=None,
        return_updated_act: bool = False,
        fused_gate_post_op=None,
    ):
        c = self.config
        gc = self.global_config
        eq = str(c.equation).replace(' ', '')
        use_fast = (
            left_act.dtype == jnp.bfloat16
            and left_act.ndim == 3
            and left_act.shape[0] == left_act.shape[1]
            and left_mask.ndim == 2
            and left_mask.shape == left_act.shape[:2]
            and eq in ('ikc,jkc->ijc', 'kjc,kic->ijc')
        )
        if not use_fast:
            updated = left_act + pre_delta if pre_delta is not None else left_act
            delta = orig_unbound(self, updated, left_mask)
            return (updated, delta) if return_updated_act else delta

        caps = metal_plugin_capabilities()
        use_r2 = bool(caps & CAP_R2_PORTABLE) and _env_enabled('FREEBINDCRAFT_METAL_TRI_MUL_PG4', '1')
        if not c.fuse_projection_weights and not use_r2:
            # Unfused PG4 concatenation requires R2 PG4 kernel; otherwise defer to stock.
            updated = left_act + pre_delta if pre_delta is not None else left_act
            delta = orig_unbound(self, updated, left_mask)
            return (updated, delta) if return_updated_act else delta

        n = int(left_act.shape[0])
        c_in = int(left_act.shape[-1])
        c_mid = int(c.num_intermediate_channel)
        incoming = (eq == 'kjc,kic->ijc')
        use_pg4_ln = (
            use_r2
            and bool(caps & CAP_SUPER_KERNELS)
            and c_mid == 128
            and metal_fast_kernels_enabled()
            and _env_enabled('FREEBINDCRAFT_METAL_TRIMUL_FUSED_LN', '1')
        )
        use_evo_post = evo_post_op_enabled(caps=caps)
        norm_name = 'left_norm_input' if c.fuse_projection_weights else 'layer_norm_input'
        center_name = 'center_norm' if c.fuse_projection_weights else 'center_layer_norm'
        eps = jnp.asarray([1e-5], dtype=jnp.float32)

        updated_left_act = left_act
        if pre_delta is not None and use_evo_post:
            with hk.experimental.name_scope(norm_name):
                in_scale = hk.get_parameter('scale', (c_in,), jnp.float32, init=hk.initializers.Constant(1.0))
                in_offset = hk.get_parameter('offset', (c_in,), jnp.float32, init=hk.initializers.Constant(0.0))
            updated_left_act, norm_act = metal_fused_res_ln(left_act, pre_delta, in_scale, in_offset, eps)
        else:
            if pre_delta is not None:
                updated_left_act = left_act + pre_delta
            if c.fuse_projection_weights:
                norm_act = modules._layer_norm(axis=-1, name='left_norm_input')(updated_left_act)
            else:
                norm_act = common_modules.LayerNorm(
                    axis=[-1], create_scale=True, create_offset=True, name='layer_norm_input',
                )(updated_left_act)

        if use_r2:
            if c.fuse_projection_weights:
                w_proj, b_proj = LinearParams(name='projection')(
                    c_in, 2 * c_mid, norm_act.dtype, initializer='linear', bias_init=0.0,
                )
                w_gate, b_gate = LinearParams(name='gate')(
                    c_in, 2 * c_mid, norm_act.dtype, initializer=utils.final_init(gc), bias_init=1.0,
                )
                w_pg4 = jnp.concatenate([w_proj, w_gate], axis=1)
                b_pg4 = jnp.concatenate([b_proj, b_gate], axis=0)
            else:
                w_lp, b_lp = LinearParams(name='left_projection')(
                    c_in, c_mid, norm_act.dtype, initializer='linear', bias_init=0.0,
                )
                w_rp, b_rp = LinearParams(name='right_projection')(
                    c_in, c_mid, norm_act.dtype, initializer='linear', bias_init=0.0,
                )
                w_lg, b_lg = LinearParams(name='left_gate')(
                    c_in, c_mid, norm_act.dtype, initializer=utils.final_init(gc), bias_init=1.0,
                )
                w_rg, b_rg = LinearParams(name='right_gate')(
                    c_in, c_mid, norm_act.dtype, initializer=utils.final_init(gc), bias_init=1.0,
                )
                w_pg4 = jnp.concatenate([w_lp, w_rp, w_lg, w_rg], axis=1)
                b_pg4 = jnp.concatenate([b_lp, b_rp, b_lg, b_rg], axis=0)

            left_2d = norm_act.reshape((n * n, c_in))
            pg4 = jnp.matmul(left_2d, w_pg4).reshape((n, n, 4 * c_mid))

            if use_pg4_ln:
                with hk.experimental.name_scope(center_name):
                    ln_scale = hk.get_parameter('scale', (c_mid,), jnp.float32, init=hk.initializers.Constant(1.0))
                    ln_offset = hk.get_parameter('offset', (c_mid,), jnp.float32, init=hk.initializers.Constant(0.0))
                op_key = 'tri_mul_pg4_ln_in' if incoming else 'tri_mul_pg4_ln_out'
                if native_batched_ffi_available(op_key, caps=caps):
                    op_ln = _metal_tri_mul_pg4_ln_in_batched if incoming else _metal_tri_mul_pg4_ln_out_batched
                else:
                    op_ln = _metal_tri_mul_pg4_ln_in if incoming else _metal_tri_mul_pg4_ln_out
                act = op_ln(pg4, b_pg4, left_mask.astype(jnp.bfloat16), ln_scale, ln_offset, eps)
            else:
                op_key = 'tri_mul_pg4_in' if incoming else 'tri_mul_pg4_out'
                if native_batched_ffi_available(op_key, caps=caps):
                    op4 = _metal_tri_mul_pg4_in_batched if incoming else _metal_tri_mul_pg4_out_batched
                else:
                    op4 = _metal_tri_mul_pg4_in if incoming else _metal_tri_mul_pg4_out
                act = op4(pg4, b_pg4, left_mask.astype(jnp.float32))
                if c.fuse_projection_weights:
                    act = modules._layer_norm(axis=-1, name='center_norm')(act)
                else:
                    act = common_modules.LayerNorm(
                        axis=[-1], create_scale=True, create_offset=True, name='center_layer_norm',
                    )(act)

            w_out, b_out = LinearParams(name='output_projection')(
                c_mid, c_in, act.dtype, initializer=utils.final_init(gc), bias_init=0.0,
            )
            w_go, b_go = LinearParams(name='gating_linear')(
                c_in, c_in, norm_act.dtype, initializer=utils.final_init(gc), bias_init=1.0,
            )
            gate_pre_2d = jnp.matmul(left_2d, w_go)
            if fused_gate_post_op is not None and use_evo_post:
                residual, safe_key, drop_rate, bcast_mode = fused_gate_post_op
                out_pre = jnp.matmul(act.reshape((n * n, c_mid)), w_out).reshape((n, n, c_in))
                raw_key = raw_rng_key_u32(safe_key.get())
                return metal_fused_gate_drop_res_add(
                    residual,
                    out_pre,
                    b_out,
                    gate_pre_2d.reshape((n, n, c_in)),
                    b_go,
                    raw_key,
                    drop_rate,
                    bcast_mode=bcast_mode,
                    has_bias=True,
                    has_gate_bias=True,
                )
            out_2d = jnp.matmul(act.reshape((n * n, c_mid)), w_out) + b_out
            gate_2d = gate_pre_2d + b_go
            delta = (out_2d * jax.nn.sigmoid(gate_2d)).reshape((n, n, c_in))
            return (updated_left_act, delta) if return_updated_act else delta

        proj = common_modules.Linear(2 * c_mid, name='projection')(norm_act)
        gate = common_modules.Linear(
            2 * c_mid, name='gate', bias_init=1.0, initializer=utils.final_init(gc),
        )(norm_act)
        op = _metal_tri_mul_in if incoming else _metal_tri_mul_out
        act = op(proj, gate, left_mask.astype(jnp.float32))
        act = modules._layer_norm(axis=-1, name='center_norm')(act)
        act = common_modules.Linear(
            c_in, initializer=utils.final_init(gc), name='output_projection',
        )(act)
        gate_out = common_modules.Linear(
            c_in, bias_init=1.0, initializer=utils.final_init(gc), name='gating_linear',
        )(norm_act)
        delta = act * jax.nn.sigmoid(gate_out)
        return (updated_left_act, delta) if return_updated_act else delta

    cls.__call__ = hk_module.wrap_method('__call__', _patched_tm_call, lambda c=cls: c)
    cls._fbc_tm_patched = True
    return True


def enable_metal_fast_transition() -> bool:
    """Use NAX PairTransition (`caps & 0x100`) or flat 2D addmm GEMMs for AF2 Transition on Metal."""
    import haiku as hk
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

    def _patched_trans_call(self, act, mask, *, pre_delta=None, return_updated_act: bool = False):
        if (
            self.global_config.subbatch_size is not None
            or act.dtype != jnp.bfloat16
            or act.ndim < 2
        ):
            updated = act + pre_delta if pre_delta is not None else act
            out = orig_unbound(self, updated, mask)
            return (updated, out) if return_updated_act else out

        caps = metal_plugin_capabilities()
        c_in = int(act.shape[-1])
        c_hidden = int(c_in * self.config.num_intermediate_factor)
        num_rows = math.prod(int(d) for d in act.shape[:-1])
        use_nax_pt = (
            bool(caps & CAP_SUPER_KERNELS)
            and metal_fast_kernels_enabled()
            and _env_enabled('FREEBINDCRAFT_METAL_PAIR_TRANS_NAX', '1')
            and c_in >= 64
            and c_hidden >= 64
            and (c_in % 64) == 0
            and (c_hidden % 64) == 0
            and num_rows >= 16
        )
        if not use_nax_pt and act.ndim != 3:
            updated = act + pre_delta if pre_delta is not None else act
            out = orig_unbound(self, updated, mask)
            return (updated, out) if return_updated_act else out

        updated_act = act
        if pre_delta is not None and evo_post_op_enabled(caps=caps):
            with hk.experimental.name_scope('input_layer_norm'):
                ln_scale = hk.get_parameter('scale', (c_in,), jnp.float32, init=hk.initializers.Constant(1.0))
                ln_offset = hk.get_parameter('offset', (c_in,), jnp.float32, init=hk.initializers.Constant(0.0))
            updated_act, normed = metal_fused_res_ln(
                act, pre_delta, ln_scale, ln_offset, jnp.asarray([1e-5], dtype=jnp.float32),
            )
        else:
            if pre_delta is not None:
                updated_act = act + pre_delta
            normed = common_modules.LayerNorm(
                axis=[-1], create_scale=True, create_offset=True, name='input_layer_norm',
            )(updated_act)

        w1, b1 = LinearParams(name='transition1')(
            c_in, c_hidden, normed.dtype, initializer='relu', bias_init=0.0,
        )
        w2, b2 = LinearParams(name='transition2')(
            c_hidden, c_in, normed.dtype, initializer=utils.final_init(self.global_config), bias_init=0.0,
        )
        if use_nax_pt:
            pt_op = (
                _metal_pair_transition_batched
                if native_batched_ffi_available('pair_transition', caps=caps)
                else _metal_pair_transition_seq
            )
            out = pt_op(normed, w1, b1, w2, b2)
        else:
            h = jax.nn.relu(jnp.matmul(normed.reshape((num_rows, c_in)), w1) + b1)
            out = (jnp.matmul(h, w2) + b2).reshape(normed.shape)
        return (updated_act, out) if return_updated_act else out

    cls.__call__ = hk_module.wrap_method('__call__', _patched_trans_call, lambda c=cls: c)
    cls._fbc_trans_patched = True
    return True


def _pair_subblocks_skip_dropout(cfg, gc, use_dropout) -> bool:
    """Return True iff every pair sub-block in an Evoformer/Template iteration skips dropout."""
    import numpy as np

    if isinstance(use_dropout, (bool, np.bool_)):
        return not bool(use_dropout)
    try:
        from . import af2_graph_patches

        return all(
            af2_graph_patches.should_skip_dropout(
                getattr(getattr(cfg, name, None), 'dropout_rate', None), gc, use_dropout,
            )
            for name in (
                'triangle_multiplication_outgoing',
                'triangle_multiplication_incoming',
                'triangle_attention_starting_node',
                'triangle_attention_ending_node',
                'pair_transition',
            )
        )
    except Exception:
        return False


def _dropout_is_skipped(module, gc, use_dropout) -> bool:
    import numpy as np

    rate = getattr(module.config, 'dropout_rate', None)
    if isinstance(rate, (int, float, np.integer, np.floating)) and not isinstance(rate, bool) and float(rate) == 0.0:
        return True
    if isinstance(use_dropout, (bool, np.bool_)) and not bool(use_dropout):
        return True
    try:
        from . import af2_graph_patches

        if af2_graph_patches.is_dead_dropout_skip_active():
            return af2_graph_patches.should_skip_dropout(rate, gc, use_dropout)
    except Exception:
        pass
    return False


def enable_metal_evo_post_op() -> bool:
    """Wire Wave 5.1 EvoPostOp (`drop_res_add`, `gate_drop_res_add`, `fused_res_ln` chaining).

    Interoperates cleanly with `functions/af2_graph_patches.py` regardless of patch order:
    preserves dead-dropout skip flags/checks and static zero-mask `extra_msa_skip` behavior.
    """
    if not evo_post_op_enabled():
        return False
    import functools
    import haiku as hk
    from haiku._src import module as hk_module
    import numpy as np
    from colabdesign.af.alphafold.model import mapping, modules, modules_multimer, prng

    # 1. Patch TriangleAttention to accept optional `pre_delta` & `return_updated_act`.
    ta_cls = getattr(modules, 'TriangleAttention', None)
    if ta_cls is not None and not getattr(ta_cls, '_fbc_evo_post_patched', False):
        orig_ta_unbound = getattr(ta_cls.__call__, '__wrapped__', ta_cls.__call__)

        def _patched_ta_call(self, pair_act, pair_mask, *, pre_delta=None, return_updated_act: bool = False):
            if pre_delta is None and not return_updated_act:
                return orig_ta_unbound(self, pair_act, pair_mask)
            c = self.config
            updated_pair_act = pair_act
            normed_pair_act = None
            if pre_delta is not None and evo_post_op_enabled() and pair_act.dtype == jnp.bfloat16 and pair_act.ndim == 3:
                with hk.experimental.name_scope('query_norm'):
                    ln_scale = hk.get_parameter(
                        'scale', (int(pair_act.shape[-1]),), jnp.float32,
                        init=hk.initializers.Constant(1.0),
                    )
                    ln_offset = hk.get_parameter(
                        'offset', (int(pair_act.shape[-1]),), jnp.float32,
                        init=hk.initializers.Constant(0.0),
                    )
                updated_pair_act, normed_pair_act = metal_fused_res_ln(
                    pair_act, pre_delta, ln_scale, ln_offset, jnp.asarray([1e-5], dtype=jnp.float32),
                )
            if normed_pair_act is None:
                if pre_delta is not None:
                    updated_pair_act = pair_act + pre_delta
                delta = orig_ta_unbound(self, updated_pair_act, pair_mask)
                return (updated_pair_act, delta) if return_updated_act else delta

            act = normed_pair_act
            mask = pair_mask
            if c.orientation == 'per_column':
                act = jnp.swapaxes(act, -2, -3)
                mask = jnp.swapaxes(mask, -1, -2)
            bias = (1e9 * (mask - 1.0))[:, None, None, :]
            init_factor = 1.0 / jnp.sqrt(int(act.shape[-1]))
            weights = hk.get_parameter(
                'feat_2d_weights',
                shape=(act.shape[-1], c.num_head),
                dtype=act.dtype,
                init=hk.initializers.RandomNormal(stddev=init_factor),
            )
            nonbatched_bias = jnp.einsum('qkc,ch->hqk', act, weights)
            attn_mod = modules.Attention(c, self.global_config, act.shape[-1])
            out = mapping.inference_subbatch(
                attn_mod,
                self.global_config.subbatch_size,
                batched_args=[act, act, bias],
                nonbatched_args=[nonbatched_bias],
                low_memory=self.global_config.subbatch_size is not None,
            )
            if c.orientation == 'per_column':
                out = jnp.swapaxes(out, -2, -3)
            return (updated_pair_act, out) if return_updated_act else out

        ta_cls.__call__ = hk_module.wrap_method('__call__', _patched_ta_call, lambda c=ta_cls: c)
        ta_cls._fbc_evo_post_patched = True

    # 2. Wrap modules.dropout_wrapper (covers both EvoformerIteration & TemplateEmbeddingIteration).
    orig_dw = getattr(modules, 'dropout_wrapper', None)
    if orig_dw is not None and not getattr(orig_dw, '_fbc_evo_post_patched', False):
        was_dead_drop_patched = bool(getattr(orig_dw, '_fbc_dead_dropout_patched', False))

        def _evo_dropout_wrapper(
            module, input_act, mask, safe_key, global_config, use_dropout, output_act=None, **kwargs
        ):
            eff_out = input_act if output_act is None else output_act
            if (
                not _dropout_is_skipped(module, global_config, use_dropout)
                and evo_post_op_enabled()
                and input_act.ndim == 3
                and input_act.dtype == jnp.bfloat16
            ):
                if module.config.shared_dropout:
                    broadcast_dim = 0 if module.config.orientation == 'per_row' else 1
                else:
                    broadcast_dim = None
                bcast_mode = dropout_bcast_mode(broadcast_dim)
                eff_rate = jnp.where(
                    use_dropout, module.config.dropout_rate, 0.0,
                ).astype(jnp.float32).reshape((1,))
                if (
                    isinstance(module, modules.TriangleMultiplication)
                    and not kwargs
                    and getattr(modules.TriangleMultiplication, '_fbc_tm_patched', False)
                ):
                    fused_out = module(
                        input_act,
                        mask,
                        fused_gate_post_op=(eff_out, safe_key, eff_rate, bcast_mode),
                    )
                    if getattr(safe_key, '_used', False):
                        return fused_out
                    residual = fused_out
                else:
                    residual = module(input_act, mask, **kwargs)
                if (
                    residual.ndim == 3
                    and residual.shape == eff_out.shape
                    and residual.dtype == eff_out.dtype
                ):
                    raw_key = raw_rng_key_u32(
                        safe_key.get() if hasattr(safe_key, 'get') else safe_key
                    )
                    zeros_bias = jnp.zeros((int(residual.shape[-1]),), dtype=residual.dtype)
                    return metal_fused_drop_res_add(
                        eff_out,
                        residual,
                        zeros_bias,
                        raw_key,
                        eff_rate,
                        bcast_mode=bcast_mode,
                        has_bias=False,
                    )
                return eff_out + modules.apply_dropout(
                    tensor=residual,
                    safe_key=safe_key,
                    rate=jnp.where(use_dropout, module.config.dropout_rate, 0),
                    broadcast_dim=broadcast_dim,
                )
            return orig_dw(
                module, input_act, mask, safe_key, global_config, use_dropout, output_act=output_act, **kwargs
            )

        _evo_dropout_wrapper._fbc_evo_post_patched = True
        if was_dead_drop_patched:
            _evo_dropout_wrapper._fbc_dead_dropout_patched = True
        modules.dropout_wrapper = _evo_dropout_wrapper

    def _pair_mods_chain_ready() -> bool:
        return bool(
            getattr(modules.TriangleMultiplication, '_fbc_tm_patched', False)
            and getattr(modules.TriangleAttention, '_fbc_evo_post_patched', False)
            and getattr(modules.Transition, '_fbc_trans_patched', False)
        )

    # 3. Wrap modules.EvoformerIteration for fused_res_ln pair-block chaining when dropout is skipped.
    evo_cls = getattr(modules, 'EvoformerIteration', None)
    if evo_cls is not None and not getattr(evo_cls, '_fbc_evo_post_patched', False):
        was_extra_skip_patched = bool(getattr(evo_cls, '_fbc_extra_skip_patched', False))
        orig_evo_unbound = getattr(evo_cls.__call__, '__wrapped__', evo_cls.__call__)

        def _evo_iter_call(self, activations, masks, use_dropout, safe_key=None):
            c = self.config
            gc = self.global_config
            msa_act, pair_act = activations['msa'], activations['pair']
            use_res_ln = (
                not hk.running_init()
                and evo_post_op_enabled()
                and _pair_mods_chain_ready()
                and pair_act.ndim == 3
                and pair_act.dtype == jnp.bfloat16
                and _pair_subblocks_skip_dropout(c, gc, use_dropout)
            )
            if not use_res_ln:
                return orig_evo_unbound(self, activations, masks, use_dropout, safe_key=safe_key)

            msa_mask, pair_mask = masks['msa'], masks['pair']
            skip_extra = False
            if self.is_extra_msa:
                try:
                    from . import af2_graph_patches

                    if af2_graph_patches.is_extra_msa_skip_active():
                        if isinstance(msa_mask, jax.core.Tracer):
                            skip_extra = bool(af2_graph_patches._CTX_STATIC_EMPTY_EXTRA_MSA.get())
                        else:
                            skip_extra = bool(np.all(np.asarray(msa_mask) == 0))
                except Exception:
                    skip_extra = False

            safe_key = prng.SafeKey(hk.next_rng_key()) if safe_key is None else safe_key
            dropout_wrapper_fn = functools.partial(
                modules.dropout_wrapper, global_config=gc, use_dropout=use_dropout,
            )
            safe_key, *sub_keys = safe_key.split(10)
            sub_keys = iter(sub_keys)
            outer_module = modules.OuterProductMean(
                config=c.outer_product_mean,
                global_config=gc,
                num_output_channel=int(pair_act.shape[-1]),
                name='outer_product_mean',
            )
            pending_pair_delta = None
            if skip_extra and hasattr(outer_module, '_fbc_zero_mask_bias'):
                next(sub_keys)  # opm or row attn slot
                next(sub_keys)
                next(sub_keys)
                next(sub_keys)
                output_b = outer_module._fbc_zero_mask_bias(msa_act.dtype)
                mask_dtype = jnp.float32 if msa_mask.dtype == jnp.bool_ else msa_mask.dtype
                upd = output_b / jnp.asarray(1e-3, dtype=jnp.result_type(output_b.dtype, mask_dtype))
                pending_pair_delta = jnp.broadcast_to(upd.astype(pair_act.dtype), pair_act.shape)
            else:
                if c.outer_product_mean.first:
                    next(sub_keys)
                    pending_pair_delta = outer_module(msa_act, msa_mask)
                msa_act = dropout_wrapper_fn(
                    modules.MSARowAttentionWithPairBias(
                        c.msa_row_attention_with_pair_bias, gc,
                        name='msa_row_attention_with_pair_bias',
                    ),
                    msa_act,
                    msa_mask,
                    safe_key=next(sub_keys),
                    pair_act=pair_act if pending_pair_delta is None else (pair_act + pending_pair_delta),
                )
                if not self.is_extra_msa:
                    attn_mod = modules.MSAColumnAttention(
                        c.msa_column_attention, gc, name='msa_column_attention',
                    )
                else:
                    attn_mod = modules.MSAColumnGlobalAttention(
                        c.msa_column_attention, gc, name='msa_column_global_attention',
                    )
                msa_act = dropout_wrapper_fn(
                    attn_mod, msa_act, msa_mask, safe_key=next(sub_keys),
                )
                msa_act = dropout_wrapper_fn(
                    modules.Transition(c.msa_transition, gc, name='msa_transition'),
                    msa_act, msa_mask, safe_key=next(sub_keys),
                )
                if not c.outer_product_mean.first:
                    next(sub_keys)
                    pending_pair_delta = outer_module(msa_act, msa_mask)

            next(sub_keys)
            pair_act, pending_pair_delta = modules.TriangleMultiplication(
                c.triangle_multiplication_outgoing, gc, name='triangle_multiplication_outgoing',
            )(pair_act, pair_mask, pre_delta=pending_pair_delta, return_updated_act=True)
            next(sub_keys)
            pair_act, pending_pair_delta = modules.TriangleMultiplication(
                c.triangle_multiplication_incoming, gc, name='triangle_multiplication_incoming',
            )(pair_act, pair_mask, pre_delta=pending_pair_delta, return_updated_act=True)
            next(sub_keys)
            pair_act, pending_pair_delta = modules.TriangleAttention(
                c.triangle_attention_starting_node, gc, name='triangle_attention_starting_node',
            )(pair_act, pair_mask, pre_delta=pending_pair_delta, return_updated_act=True)
            next(sub_keys)
            pair_act, pending_pair_delta = modules.TriangleAttention(
                c.triangle_attention_ending_node, gc, name='triangle_attention_ending_node',
            )(pair_act, pair_mask, pre_delta=pending_pair_delta, return_updated_act=True)
            next(sub_keys)
            pair_act, pt_delta = modules.Transition(
                c.pair_transition, gc, name='pair_transition',
            )(pair_act, pair_mask, pre_delta=pending_pair_delta, return_updated_act=True)
            pair_act = pair_act + pt_delta
            return {'msa': msa_act, 'pair': pair_act}

        evo_cls.__call__ = hk_module.wrap_method('__call__', _evo_iter_call, lambda c=evo_cls: c)
        evo_cls._fbc_evo_post_patched = True
        if was_extra_skip_patched:
            evo_cls._fbc_extra_skip_patched = True

    # 4. Wrap modules_multimer.TemplateEmbeddingIteration for fused_res_ln pair-block chaining.
    tpl_cls = getattr(modules_multimer, 'TemplateEmbeddingIteration', None)
    if tpl_cls is not None and not getattr(tpl_cls, '_fbc_evo_post_patched', False):
        orig_tpl_unbound = getattr(tpl_cls.__call__, '__wrapped__', tpl_cls.__call__)

        def _tpl_iter_call(self, act, pair_mask, use_dropout, safe_key=None):
            c = self.config
            gc = self.global_config
            use_res_ln = (
                not hk.running_init()
                and evo_post_op_enabled()
                and _pair_mods_chain_ready()
                and act.ndim == 3
                and act.dtype == jnp.bfloat16
                and _pair_subblocks_skip_dropout(c, gc, use_dropout)
            )
            if not use_res_ln:
                return orig_tpl_unbound(self, act, pair_mask, use_dropout, safe_key=safe_key)
            safe_key = prng.SafeKey(hk.next_rng_key()) if safe_key is None else safe_key
            safe_key, *_sub_keys = safe_key.split(20)
            pending_delta = modules.TriangleMultiplication(
                c.triangle_multiplication_outgoing, gc, name='triangle_multiplication_outgoing',
            )(act, pair_mask)
            act, pending_delta = modules.TriangleMultiplication(
                c.triangle_multiplication_incoming, gc, name='triangle_multiplication_incoming',
            )(act, pair_mask, pre_delta=pending_delta, return_updated_act=True)
            act, pending_delta = modules.TriangleAttention(
                c.triangle_attention_starting_node, gc, name='triangle_attention_starting_node',
            )(act, pair_mask, pre_delta=pending_delta, return_updated_act=True)
            act, pending_delta = modules.TriangleAttention(
                c.triangle_attention_ending_node, gc, name='triangle_attention_ending_node',
            )(act, pair_mask, pre_delta=pending_delta, return_updated_act=True)
            act, pt_delta = modules.Transition(
                c.pair_transition, gc, name='pair_transition',
            )(act, pair_mask, pre_delta=pending_delta, return_updated_act=True)
            return act + pt_delta

        tpl_cls.__call__ = hk_module.wrap_method('__call__', _tpl_iter_call, lambda c=tpl_cls: c)
        tpl_cls._fbc_evo_post_patched = True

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
    """Return ``(allowed, details)`` for enabling static extra_msa_skip on Metal."""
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
    # Defensively unpatch any pre-existing ariax-formers colabdesign .pth hook
    # BEFORE applying FreeBindCraft's own Metal/graph patches so unpatch() never
    # clobbers patches layered on top of ColabDesignPlugin.
    from . import ariax_formers_bridge

    ariax_formers_bridge.unpatch_colabdesign_plugin_if_active()
    has_plugin = metal_plugin_has_fbc_kernels()
    flash_info = _resolve_flash_eligibility()
    if has_plugin and _env_enabled('FREEBINDCRAFT_METAL_THREEFRY', '1'):
        enabled['threefry'] = enable_metal_threefry()
    if metal_fast_kernels_enabled():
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
        # Capability-gated ariax-formers M7/M8 native full-trunk hook: stays inactive on
        # metaljax fbc7 (caps=0x3ff) so FreeBindCraft keeps its legacy EvoPostOp + T=4 stack,
        # and activates automatically once metaljax advertises caps >= 0x4000.
        afm_metal_active = False
        try:
            lower_cache_dir = enable_metal_persistent_cache()
            if lower_cache_dir:
                enabled['metal_lowercache'] = True
        except Exception as exc:
            warnings.warn(
                f"Failed to configure Metal persistent LowerCache ({exc!r}); continuing without disk cache.",
                RuntimeWarning,
            )
        try:
            from . import ariax_formers_bridge

            afm_metal = ariax_formers_bridge.activate_metal_ariax_formers(
                caps=metal_plugin_capabilities(),
                strict=False,
            )
            if afm_metal.get('active'):
                afm_metal_active = True
                enabled['ariax_formers_metal'] = afm_metal.get('version') or True
                enabled['kernel_backend'] = 'ariax'
                ops = afm_metal.get('ops') or ()
                if ops:
                    enabled['ariax_metal_ops'] = ','.join(str(op) for op in ops)
        except Exception as exc:
            warnings.warn(
                f"Failed to activate ariax-formers Metal M7/M8 hooks ({exc!r}); falling back to legacy Metal kernels.",
                RuntimeWarning,
            )
        # Apply legacy EvoPostOp only when M7/M8 native full-trunk is inactive so fallback
        # paths (non-empty extra_msa or monomer templates) never mix EvoPostOp with native trunk.
        if not afm_metal_active and evo_post_op_enabled():
            enabled['evo_post_op'] = enable_metal_evo_post_op()
    else:
        from . import ariax_formers_bridge

        ariax_formers_bridge.set_metal_ariax_active(False, "fast_kernels_disabled")
        ariax_formers_bridge.unpatch_colabdesign_plugin_if_active()
    return {k: v for k, v in enabled.items() if v}
