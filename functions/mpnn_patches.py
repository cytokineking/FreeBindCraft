# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Lane A3 ProteinMPNN compilation & input-preparation optimizations.

Three exact-parity safeguards/optimizations for pinned ColabDesign ``mk_mpnn_model``:

  1. Static ``fix_mask: bool[L]`` (``FREEBINDCRAFT_MPNN_STATIC_FIX_MASK``,
     default ``1``): replaces dynamic-length ``fix_pos: int32[K]`` in the dict
     passed to JITted ``_sample_parallel`` / ``_rescore_parallel`` / ``_score``
     using ColabDesign's exact additive decoding-order formula
     ``jnp.where(fix_mask, randn - 1.0, randn)`` while retaining normalized
     host ``fix_pos`` for CPU ``_get_score(I, O)``. Eliminates per-trajectory
     MPNN recompiles whenever the number of fixed interface residues changes at
     a fixed protein length ``L``.
  2. Hoisted backbone encoder out of ``jax.vmap``
     (``FREEBINDCRAFT_MPNN_HOIST_ENCODER``, default ``1``): when live
     ``augment_eps == 0.0`` and ``dropout == 0.0``, runs ``ProteinFeatures``
     + ``W_e`` + ``num_encoder_layers`` ``EncLayer``s + encoder neighbor gathers
     once per batch instead of ``batch`` times, advancing ``hk.next_rng_key()``
     the exact ``1 + 4 * num_encoder_layers`` (13 for 3 encoder layers) times
     inside the decoder transform so sampled sequences match stock ColabDesign
     100% bit-for-bit under any fixed PRNGKey.
  3. Thread-safe bounded per-method LRU JIT executable cache with per-slot
     closure isolation and explicit device-cached ``params``
     (``FREEBINDCRAFT_MPNN_JIT_CACHE_MAX_SIZE``, default ``8``): prevents
     unbounded executable growth across 20+ variable binder lengths, evicts only
     the least-recently-used slot without disturbing surviving LRU executables,
     keys strictly on all static shape/dtype/weak-type/x64/device/config axes,
     re-places deleted buffers after ``clear_mem()``, never caches JAX tracers,
     and invalidates immediately on in-place or replaced weight updates.

Global RNG parity: this module performs zero ``np.random.*`` or ``random.*``
calls and consumes ``self.key()`` identically to stock ``colabdesign.mpnn.model``.
Zero heavy top-level imports (enforced by ``scripts/lint_repo.py``).
"""
from __future__ import annotations

from collections import OrderedDict
import os
import sys
import threading
import zlib

_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})
_SETUP_UPGRADE_LOCK = threading.RLock()

# Exact Haiku RNG call counts in pinned ColabDesign `colabdesign/mpnn/modules.py`:
#   - `ProteinFeatures.__init__` (line 195): 1 call (`SafeKey(hk.next_rng_key())`)
#   - Each `EncLayer.__init__` (lines 36, 38-40 -> line 19): 1 + 3 = 4 calls
# Total for standard 3-layer ProteinMPNN encoder = 1 + 4 * 3 = 13 calls.
MPNN_FEATURES_RNG_KEYS = 1
MPNN_ENCODER_RNG_KEYS_PER_LAYER = 4
DEFAULT_MPNN_JIT_CACHE_MAX_SIZE = 8
PAD_MPNN_ENV = "FREEBINDCRAFT_PAD_MPNN"
MPNN_LENGTH_RANGE_ENV = "BINDCRAFT_MPNN_TOTAL_LENGTH_RANGE"
DEFAULT_MPNN_PAD_ALIGNMENT = 16
DEFAULT_MPNN_PAD_SLOTS = 4
_MPNN_TOTAL_LENGTH_RANGE: tuple[int, int] | None = None


def configure_mpnn_length_range(min_total: int | None, max_total: int | None = None) -> tuple[int, int] | None:
    """Configure inclusive total complex length range ``(min_total, max_total)`` for adaptive MPNN bucketing."""
    global _MPNN_TOTAL_LENGTH_RANGE
    if min_total is None:
        _MPNN_TOTAL_LENGTH_RANGE = None
        return None
    if max_total is None:
        from . import af2_padding

        _MPNN_TOTAL_LENGTH_RANGE = af2_padding.normalize_length_range(min_total)
    else:
        lo, hi = int(min_total), int(max_total)
        if lo < 1 or hi < 1:
            _MPNN_TOTAL_LENGTH_RANGE = None
        else:
            _MPNN_TOTAL_LENGTH_RANGE = (min(lo, hi), max(lo, hi))
    return _MPNN_TOTAL_LENGTH_RANGE


def _is_threefry_prng_active(environ=None) -> bool:
    """Return True iff JAX uses partitionable prefix-invariant ``threefry2x32``.

    Fails closed (returns False) when ``jax_threefry_partitionable`` is disabled,
    unavailable, or JAX has not been initialized yet so ``PAD_MPNN=auto`` never
    silently alters seeded decoding order or Gumbel noise.
    """
    env = os.environ if environ is None else environ
    raw_part = str(env.get("JAX_THREEFRY_PARTITIONABLE", "")).strip().lower()
    if raw_part in _FALSE_VALUES:
        return False
    raw_impl = str(env.get("JAX_DEFAULT_PRNG_IMPL", "")).strip().lower()
    if raw_impl and raw_impl != "threefry2x32":
        return False

    jax_mod = sys.modules.get("jax")
    if jax_mod is None:
        return False
    try:
        cfg = jax_mod.config
        impl = getattr(cfg, "jax_default_prng_impl", None)
        partitionable = getattr(cfg, "jax_threefry_partitionable", None)
    except Exception:
        return False
    return str(impl) == "threefry2x32" and (partitionable is True)


def resolve_mpnn_capacity(
    real_len: int,
    *,
    k_neighbors: int = 64,
    length_range: tuple[int, int] | None = None,
    environ=None,
) -> tuple[int, bool]:
    """Resolve ``(capacity, padded_active)`` for ProteinMPNN under ``FREEBINDCRAFT_PAD_MPNN=auto|on|off``.

    Defaults to ``auto``: stays strictly exact for fixed-length campaigns (``lo == hi``) or
    unconfigured ranges, and collapses variable-length campaigns (``lo < hi``) into 1–4 aligned
    buckets (1 bucket whenever the aligned span is moderate, avoiding ~4.8s foreground compiles
    per length for ~10ms warm padding cost) with exact seeded Threefry AR parity.
    """
    from . import af2_padding
    from .padding import choose_capacity, plan_capacities

    n = int(real_len)
    if n <= int(k_neighbors):
        return n, False
    mode = af2_padding.parse_pad_mode(PAD_MPNN_ENV, default="auto", environ=environ)
    if mode == "off":
        return n, False
    if mode == "auto" and not _is_threefry_prng_active(environ=environ):
        return n, False

    lrange = length_range
    if lrange is None:
        lrange = af2_padding.parse_length_range_env(MPNN_LENGTH_RANGE_ENV, environ=environ)
    if lrange is None:
        lrange = _MPNN_TOTAL_LENGTH_RANGE

    max_cache = mpnn_jit_cache_max_size()
    if lrange is not None:
        lo, hi = int(lrange[0]), int(lrange[1])
        if lo > hi:
            lo, hi = hi, lo
        if n < lo or n > hi:
            if mode == "auto":
                return n, False
            lo, hi = min(lo, n), max(hi, n)
        width = hi - lo + 1
        if mode == "auto" and width <= 1:
            return n, False
        align = DEFAULT_MPNN_PAD_ALIGNMENT
        cap_hi = -(-hi // align) * align
        if cap_hi - lo <= 160 and cap_hi <= 2 * lo:
            return cap_hi, True
        if cap_hi - lo <= 320:
            slots = min(2, max_cache)
        else:
            slots = min(DEFAULT_MPNN_PAD_SLOTS, max_cache)
        if width <= slots:
            cap = -(-n // align) * align
            return cap, True
        caps = plan_capacities(lo, hi, slots, alignment=align)
        if not caps:
            return n, False
        return choose_capacity(n, caps), True

    if mode == "auto":
        return n, False
    step = 32
    return -(-n // step) * step, True


def _pad_mpnn_jit_inputs(
    jit_inputs: dict, *, real_len: int, capacity: int, k_neighbors: int = 64
) -> dict | None:
    """Right-pad MPNN JIT inputs from ``real_len`` to ``capacity`` with zero mask and sentinel chain."""
    import numpy as np

    n = int(real_len)
    cap = int(capacity)
    if cap <= n:
        return jit_inputs
    if any(k in jit_inputs for k in ("fix_pos", "decoding_order", "ar_mask", "offset", "S_true")):
        return None
    pad = cap - n
    out = dict(jit_inputs)

    x_arr = np.asarray(out["X"])
    if x_arr.ndim < 2 or int(x_arr.shape[0]) != n:
        return None
    x_pad = np.broadcast_to(x_arr[:1], (pad,) + x_arr.shape[1:])
    out["X"] = np.concatenate([x_arr, x_pad], axis=0)

    mask_arr = np.asarray(out["mask"])
    if mask_arr.shape != (n,):
        return None
    valid_count = int(np.count_nonzero(mask_arr > 0))
    if valid_count <= int(k_neighbors) or valid_count < n:
        return None
    out["mask"] = np.pad(mask_arr, (0, pad), mode="constant", constant_values=0)

    res_arr = np.asarray(out["residue_idx"])
    if res_arr.shape != (n,):
        return None
    res_start = int(np.max(res_arr)) + 1 if res_arr.size > 0 else 0
    res_tail = np.arange(res_start, res_start + pad, dtype=res_arr.dtype)
    out["residue_idx"] = np.concatenate([res_arr, res_tail], axis=0)

    chain_arr = np.asarray(out["chain_idx"])
    if chain_arr.shape != (n,):
        return None
    chain_sentinel = int(np.max(chain_arr)) + 1 if chain_arr.size > 0 else 1
    out["chain_idx"] = np.pad(chain_arr, (0, pad), mode="constant", constant_values=chain_sentinel)

    if "fix_mask" in out and out["fix_mask"] is not None:
        fm = np.asarray(out["fix_mask"], dtype=np.bool_)
        if fm.shape != (n,):
            return None
        out["fix_mask"] = np.pad(fm, (0, pad), mode="constant", constant_values=False)

    if "S" in out and out["S"] is not None:
        s_arr = np.asarray(out["S"])
        if s_arr.ndim < 1 or int(s_arr.shape[0]) != n:
            return None
        widths = [(0, pad)] + [(0, 0)] * (s_arr.ndim - 1)
        out["S"] = np.pad(s_arr, widths, mode="constant", constant_values=0)

    if "bias" in out and out["bias"] is not None:
        b_arr = np.asarray(out["bias"])
        if b_arr.ndim < 1 or int(b_arr.shape[0]) != n:
            return None
        widths = [(0, pad)] + [(0, 0)] * (b_arr.ndim - 1)
        out["bias"] = np.pad(b_arr, widths, mode="constant", constant_values=0)

    handled = {"X", "mask", "residue_idx", "chain_idx", "fix_mask", "S", "bias", "lengths", "temperature"}
    for key, val in out.items():
        if key in handled or val is None:
            continue
        shape = getattr(val, "shape", None)
        if shape is not None and len(shape) >= 1 and int(shape[0]) == n:
            return None
    return out


def _crop_mpnn_outputs(O: dict, *, real_len: int) -> dict:
    """Crop padded MPNN outputs back to ``real_len`` (filtering out-of-bounds decoding indices)."""
    import numpy as np

    n = int(real_len)
    out = dict(O)
    for key in ("S", "logits"):
        if key in out and out[key] is not None:
            arr = out[key]
            if getattr(arr, "ndim", 0) >= 2 and int(arr.shape[-2]) > n:
                out[key] = arr[..., :n, :]
    if "decoding_order" in out and out["decoding_order"] is not None:
        do = np.asarray(out["decoding_order"])
        if do.ndim == 1 and int(do.shape[0]) > n:
            out["decoding_order"] = do[do < n][:n]
        elif do.ndim == 2 and int(do.shape[-1]) > n:
            out["decoding_order"] = np.stack([row[row < n][:n] for row in do], axis=0)
        elif do.ndim == 2 and int(do.shape[0]) > n and int(do.shape[1]) == 1:
            flat = do[:, 0]
            out["decoding_order"] = flat[flat < n][:n, None]
        elif do.ndim == 3 and int(do.shape[1]) > n:
            out["decoding_order"] = np.stack(
                [row[row[:, 0] < n][:n] for row in do], axis=0
            )
    return out


def mpnn_encoder_rng_advance_count(num_encoder_layers: int = 3) -> int:
    """Return exact ``hk.next_rng_key()`` calls consumed by ProteinFeatures + EncLayers."""
    return MPNN_FEATURES_RNG_KEYS + MPNN_ENCODER_RNG_KEYS_PER_LAYER * int(num_encoder_layers)


def _env_disabled(name: str, *, default: str = "1") -> bool:
    return os.environ.get(name, default).strip().lower() in _FALSE_VALUES


def _static_fix_mask_enabled() -> bool:
    return not _env_disabled("FREEBINDCRAFT_MPNN_STATIC_FIX_MASK", default="1")


def _hoist_encoder_enabled() -> bool:
    return not _env_disabled("FREEBINDCRAFT_MPNN_HOIST_ENCODER", default="1")


def mpnn_jit_cache_max_size() -> int:
    """Return configured max compiled executables retained per MPNN JIT method."""
    raw = os.environ.get("FREEBINDCRAFT_MPNN_JIT_CACHE_MAX_SIZE", "").strip()
    if not raw:
        return DEFAULT_MPNN_JIT_CACHE_MAX_SIZE
    try:
        val = int(raw)
    except ValueError:
        return DEFAULT_MPNN_JIT_CACHE_MAX_SIZE
    return max(1, val)


def _get_model_lock(model_self) -> threading.RLock:
    lock = getattr(model_self, "_fbc_mpnn_lock", None)
    if lock is not None:
        return lock
    with _SETUP_UPGRADE_LOCK:
        lock = getattr(model_self, "_fbc_mpnn_lock", None)
        if lock is None:
            lock = threading.RLock()
            model_self._fbc_mpnn_lock = lock
        return lock


def _ensure_instance_upgraded(model_self) -> None:
    """Upgrade a pre-hook ``mk_mpnn_model`` instance before dispatching patched inputs."""
    if getattr(model_self, "_fbc_mpnn_setup_applied", False):
        return
    with _SETUP_UPGRADE_LOCK:
        if not getattr(model_self, "_fbc_mpnn_setup_applied", False):
            model_self._setup()


def _resolve_target_device(jax_mod):
    """Resolve the active JAX target device honoring ``with jax.default_device(...)``."""
    dev = getattr(jax_mod.config, "jax_default_device", None)
    if dev is None:
        dev = jax_mod.devices()[0]
    elif isinstance(dev, str):
        dev = jax_mod.devices(dev)[0]
    device_key = (str(dev.platform), int(dev.id))
    x64_flag = bool(getattr(jax_mod.config, "jax_enable_x64", False))
    return dev, device_key, x64_flag


def _value_spec(val):
    """Build a hashable static shape/dtype/weak-type spec without capturing array values."""
    if val is None:
        return ("None",)
    shape = getattr(val, "shape", None)
    dtype = getattr(val, "dtype", None)
    if shape is not None and dtype is not None:
        weak = bool(getattr(val, "weak_type", False))
        return ("arr", tuple(int(d) for d in shape), str(dtype), weak)
    if isinstance(val, bool):
        return ("bool", val)
    if isinstance(val, (int, float)):
        return ("num", type(val).__name__)
    if isinstance(val, str):
        return ("str", val)
    if isinstance(val, dict):
        return ("dict", tuple((k, _value_spec(v)) for k, v in sorted(val.items())))
    if isinstance(val, (list, tuple)):
        return (type(val).__name__, tuple(_value_spec(v) for v in val))
    return ("other", type(val).__qualname__)


def _inputs_spec(inputs: dict) -> tuple:
    return tuple((str(k), _value_spec(v)) for k, v in sorted(inputs.items()))


def _leaf_crc32(arr, np_mod) -> int:
    buf = arr if arr.flags.c_contiguous else np_mod.ascontiguousarray(arr)
    try:
        mv = memoryview(buf)
        if buf.ndim > 0:
            mv = memoryview(buf.reshape(-1))
        return zlib.crc32(mv.cast("B"))
    except (TypeError, ValueError):
        return zlib.crc32(buf.tobytes())


def _leaf_identity_token(leaf, np_mod):
    if isinstance(leaf, np_mod.ndarray):
        return (
            "np",
            id(leaf),
            leaf.shape,
            str(leaf.dtype),
            _leaf_crc32(leaf, np_mod),
        )
    return (
        type(leaf).__qualname__,
        id(leaf),
        getattr(leaf, "shape", None),
        str(getattr(leaf, "dtype", type(leaf).__name__)),
        bool(getattr(leaf, "weak_type", False)),
    )


def _tree_has_deleted_or_tracer(tree, jax_mod) -> bool:
    tracer_cls = jax_mod.core.Tracer
    for leaf in jax_mod.tree_util.tree_leaves(tree):
        if isinstance(leaf, tracer_cls):
            return True
        is_deleted = getattr(leaf, "is_deleted", None)
        if callable(is_deleted) and is_deleted():
            return True
    return False


def _get_device_params(model_self, *, params_mode: str = "device"):
    """Return ``(params_or_spec, params_struct_sig, device_key, x64_flag)``.

    ``params_mode`` separates static signature inspection from device materialization:
      - ``"sig_only"``: CPU metadata only (returns ``None`` for params; zero ``device_put`` or CRC32).
      - ``"abstract"``: returns ``ShapeDtypeStruct`` tree targeting ``dev`` (zero ``device_put`` for
        background ``lower().compile()``).
      - ``"device"`` (default): returns live device-resident params with CRC32/deletion validation.

    Invalidates on weight replacement, in-place NumPy edits (via CRC32), active
    device changes (``jax.default_device``), ``x64`` toggles, or deleted device
    buffers (``clear_mem()``). Never stores ``jax.core.Tracer`` leaves in cache.
    """
    import jax
    import numpy as np

    params = model_self._model.params
    leaves, treedef = jax.tree_util.tree_flatten(params)
    dev, device_key, x64_flag = _resolve_target_device(jax)

    tracer_cls = jax.core.Tracer
    params_has_tracer = any(isinstance(x, tracer_cls) for x in leaves)
    struct_sig = (
        treedef,
        tuple(
            (
                getattr(x, "shape", None),
                str(getattr(x, "dtype", type(x).__name__)),
                bool(getattr(x, "weak_type", False)),
            )
            for x in leaves
        ),
    )

    if params_mode == "sig_only":
        return None, struct_sig, device_key, x64_flag

    if params_has_tracer:
        return params, struct_sig, device_key, x64_flag

    if params_mode == "abstract":
        sharding_mod = getattr(jax, "sharding", None)
        sds_sharding = (
            sharding_mod.SingleDeviceSharding(dev)
            if sharding_mod is not None and hasattr(sharding_mod, "SingleDeviceSharding")
            else None
        )

        def _to_sds(leaf):
            shape = getattr(leaf, "shape", None)
            dtype = getattr(leaf, "dtype", None)
            if shape is None or dtype is None:
                return leaf
            if sds_sharding is not None:
                return jax.ShapeDtypeStruct(shape, dtype, sharding=sds_sharding)
            return jax.ShapeDtypeStruct(shape, dtype)

        abstract_params = jax.tree_util.tree_map(_to_sds, params)
        return abstract_params, struct_sig, device_key, x64_flag

    leaf_identity = tuple(_leaf_identity_token(x, np) for x in leaves)
    cache_id = (id(params), treedef, leaf_identity, device_key, x64_flag)
    lock = _get_model_lock(model_self)

    with lock:
        cached = getattr(model_self, "_fbc_device_params_cache", None)
        if (
            cached is not None
            and cached[0] == cache_id
            and not _tree_has_deleted_or_tracer(cached[1], jax)
        ):
            return cached[1], cached[2], device_key, x64_flag

    dev_params = jax.device_put(params, dev)
    if _tree_has_deleted_or_tracer(dev_params, jax):
        return dev_params, struct_sig, device_key, x64_flag

    with lock:
        model_self._fbc_device_params_cache = (cache_id, dev_params, struct_sig)
    return dev_params, struct_sig, device_key, x64_flag


def _live_model_config(model_self):
    """Evaluate live model config & hoisting eligibility dynamically."""
    cfg = dict(getattr(model_self._model, "config", None) or {})
    live_aug = getattr(model_self._model, "augment_eps", None)
    if live_aug is not None:
        cfg["augment_eps"] = float(live_aug)
    live_drop = getattr(model_self._model, "dropout", None)
    if live_drop is not None:
        cfg["dropout"] = float(live_drop)
    backbone_noise = float(cfg.get("augment_eps", 0.0))
    dropout = float(cfg.get("dropout", 0.0))
    can_hoist = backbone_noise == 0.0 and dropout == 0.0 and _hoist_encoder_enabled()
    config_sig = (
        int(cfg.get("num_letters", 21)),
        int(cfg.get("node_features", 128)),
        int(cfg.get("edge_features", 128)),
        int(cfg.get("hidden_dim", 128)),
        int(cfg.get("num_encoder_layers", 3)),
        int(cfg.get("num_decoder_layers", 3)),
        int(cfg.get("vocab", 21)),
        int(cfg.get("k_neighbors", 64)),
        backbone_noise,
        dropout,
        can_hoist,
    )
    return cfg, config_sig, can_hoist


class _BoundedJitCache:
    """Thread-safe per-method LRU-bounded JAX JIT executable cache.

    Each distinct static compilation signature owns a distinct per-slot Python
    closure wrapped in ``jax.jit`` so evicting the least-recently-used signature
    via ``evicted.clear_cache()`` releases ONLY that slot's compiled XLA
    executable without wiping surviving LRU entries or unrelated JIT caches.
    """

    def __init__(self, *, compile_factory, key_builder, max_size: int, sig_builder=None):
        self._compile_factory = compile_factory
        self._key_builder = key_builder
        self._sig_builder = sig_builder
        self._max_size = max(1, int(max_size))
        self._entries: OrderedDict = OrderedDict()
        self._lock = threading.RLock()
        self.hits = 0
        self.misses = 0
        self.evictions = 0

    @property
    def max_size(self) -> int:
        return self._max_size

    def _cache_size(self) -> int:
        with self._lock:
            return len(self._entries)

    def clear_cache(self) -> None:
        with self._lock:
            to_clear = list(self._entries.values())
            self._entries.clear()
        for fn in to_clear:
            clear = getattr(fn, "clear_cache", None)
            if callable(clear):
                clear()

    def _get_or_create(self, cache_key, factory_ctx=None):
        evicted_fns = []
        with self._lock:
            fn = self._entries.get(cache_key)
            if fn is not None:
                self._entries.move_to_end(cache_key)
                self.hits += 1
                return fn
            self.misses += 1
            fn = self._compile_factory(factory_ctx)
            self._entries[cache_key] = fn
            while len(self._entries) > self._max_size:
                _, evicted = self._entries.popitem(last=False)
                evicted_fns.append(evicted)
                self.evictions += 1
        for evicted in evicted_fns:
            clear = getattr(evicted, "clear_cache", None)
            if callable(clear):
                clear()
        return fn

    @staticmethod
    def _unpack_built(built):
        if len(built) == 4:
            return built
        cache_key, call_args, call_kwargs = built
        return cache_key, call_args, call_kwargs, None

    def _build_request(self, args, kwargs, *, params_mode: str = "device"):
        if self._sig_builder is not None and params_mode != "device":
            built = self._sig_builder(params_mode, *args, **kwargs)
        else:
            built = self._key_builder(*args, **kwargs)
        return self._unpack_built(built)

    def __call__(self, *args, **kwargs):
        cache_key, call_args, call_kwargs, factory_ctx = self._build_request(args, kwargs)
        fn = self._get_or_create(cache_key, factory_ctx)
        return fn(*call_args, **call_kwargs)

    def has_cached_key(self, *args, **kwargs) -> bool:
        """Return True iff the static signature for ``(args, kwargs)`` is already resident."""
        cache_key, _, _, _ = self._build_request(args, kwargs, params_mode="sig_only")
        with self._lock:
            return cache_key in self._entries

    def precompile(self, *args, **kwargs) -> bool:
        """Register the JIT slot in LRU and CPU-compile via ``lower().compile()`` without GPU dispatch."""
        cache_key, call_args, call_kwargs, factory_ctx = self._build_request(
            args, kwargs, params_mode="abstract"
        )
        with self._lock:
            if cache_key in self._entries:
                return True
        fn = self._get_or_create(cache_key, factory_ctx)
        fn.lower(*call_args, **call_kwargs).compile()
        return True

    def lower(self, *args, **kwargs):
        cache_key, call_args, call_kwargs, factory_ctx = self._build_request(args, kwargs)
        with self._lock:
            fn = self._entries.get(cache_key)
        if fn is None:
            fn = self._compile_factory(factory_ctx)
        return fn.lower(*call_args, **call_kwargs)


def _infer_length(inputs: dict) -> int | None:
    """Return sequence length ``L`` from ``inputs['X']`` without forcing D2H sync."""
    if "X" not in inputs or inputs["X"] is None:
        return None
    x_val = inputs["X"]
    shape = getattr(x_val, "shape", None)
    if shape is not None and len(shape) > 0:
        return int(shape[0])
    import numpy as np

    return int(np.asarray(x_val).shape[0])


def _prepare_jit_inputs_with_static_fix_mask(host_inputs: dict) -> dict:
    """Build a shallow copy of ``host_inputs`` using fixed-shape ``fix_mask: bool[L]``.

    Never mutates ``host_inputs`` so host ``fix_pos`` / ``fix_mask`` remain intact
    for CPU ``_get_score(I, O)``. If both ``fix_mask`` and ``fix_pos`` are
    provided, combines them consistently so decoder and scorer always agree.
    """
    import numpy as np

    jit_inputs = dict(host_inputs)
    length = _infer_length(jit_inputs)
    if not _static_fix_mask_enabled() or length is None:
        return jit_inputs

    has_explicit_mask = "fix_mask" in jit_inputs and jit_inputs["fix_mask"] is not None
    if has_explicit_mask:
        fix_mask = np.asarray(jit_inputs["fix_mask"], dtype=np.bool_).reshape((length,)).copy()
    else:
        fix_mask = np.zeros((length,), dtype=np.bool_)

    if "fix_pos" in jit_inputs:
        raw_fix_pos = jit_inputs["fix_pos"]
        if raw_fix_pos is None:
            jit_inputs.pop("fix_pos", None)
            jit_inputs["fix_mask"] = fix_mask
            return jit_inputs
        raw_arr = np.asarray(raw_fix_pos)
        if raw_arr.dtype == np.bool_:
            if has_explicit_mask:
                jit_inputs["fix_mask"] = fix_mask
            return jit_inputs
        pos = raw_arr.astype(np.int64, copy=False).reshape((-1,))
        if pos.size > 0:
            # Out-of-bounds or duplicate indices in stock `randn.at[fix_pos].add(-1)`
            # differ from a single boolean mask; fall back to dynamic `fix_pos` only then.
            if np.any((pos < -length) | (pos >= length)):
                if has_explicit_mask:
                    jit_inputs["fix_mask"] = fix_mask
                return jit_inputs
            norm_pos = np.where(pos < 0, pos + length, pos)
            if np.unique(norm_pos).size != norm_pos.size:
                if has_explicit_mask:
                    extra_mask = fix_mask.copy()
                    extra_mask[norm_pos] = False
                    if np.any(extra_mask):
                        jit_inputs["fix_mask"] = extra_mask
                    else:
                        jit_inputs.pop("fix_mask", None)
                return jit_inputs
            fix_mask[norm_pos] = True
        jit_inputs.pop("fix_pos", None)
    jit_inputs["fix_mask"] = fix_mask
    return jit_inputs


def _prepare_score_inputs(host_inputs: dict) -> dict:
    """Return host scoring inputs with ``fix_mask`` and ``fix_pos`` normalized into ``fix_pos``."""
    import numpy as np

    if "fix_mask" not in host_inputs or host_inputs["fix_mask"] is None:
        return host_inputs
    length = _infer_length(host_inputs)
    if length is None:
        return host_inputs

    combined = np.asarray(host_inputs["fix_mask"], dtype=np.bool_).reshape((length,)).copy()
    raw_fix_pos = host_inputs.get("fix_pos")
    if raw_fix_pos is not None:
        raw_arr = np.asarray(raw_fix_pos)
        if raw_arr.dtype == np.bool_:
            combined |= raw_arr.reshape((length,))
        else:
            pos = raw_arr.astype(np.int64, copy=False).reshape((-1,))
            if pos.size > 0:
                if np.any((pos < -length) | (pos >= length)):
                    return host_inputs
                norm_pos = np.where(pos < 0, pos + length, pos)
                combined[norm_pos] = True

    score_inputs = dict(host_inputs)
    score_inputs["fix_pos"] = np.flatnonzero(combined)
    return score_inputs


def _compute_decoding_order(I: dict, key, *, tied_lengths: bool, expand_last_dim: bool):
    """Compute decoding order with exact ColabDesign additive ``fix_mask`` math."""
    import jax
    import jax.numpy as jnp

    if "decoding_order" in I:
        order = I["decoding_order"]
        if expand_last_dim and order.ndim == 1:
            order = order[:, None]
        return key, order

    key, sub_key = jax.random.split(key)
    length = I["X"].shape[0]
    randn = jax.random.uniform(sub_key, (length,))
    randn = jnp.where(I["mask"], randn, randn + 1)
    has_fix_mask = "fix_mask" in I and I["fix_mask"] is not None
    has_fix_pos = "fix_pos" in I and I["fix_pos"] is not None
    if has_fix_mask and has_fix_pos:
        # Preserve stock duplicate-index semantics for fix_pos while applying
        # fix_mask ONLY to newly fixed positions not already covered by fix_pos.
        covered = jnp.zeros((length,), dtype=jnp.bool_).at[I["fix_pos"]].set(True)
        extra_mask = jnp.logical_and(
            jnp.asarray(I["fix_mask"], dtype=jnp.bool_), jnp.logical_not(covered)
        )
        randn = jnp.where(extra_mask, randn - 1.0, randn)
        randn = randn.at[I["fix_pos"]].add(-1)
    elif has_fix_mask:
        randn = jnp.where(I["fix_mask"], randn - 1.0, randn)
    elif has_fix_pos:
        randn = randn.at[I["fix_pos"]].add(-1)

    if expand_last_dim:
        if tied_lengths:
            copies = I["lengths"].shape[0]
            decoding_order_tied = randn.reshape(copies, -1).mean(0).argsort()
            order = jnp.arange(length).reshape(copies, -1).T[decoding_order_tied]
        else:
            order = randn.argsort()[:, None]
    else:
        order = randn.argsort()
    return key, order


def _build_hoisted_mpnn_transforms(config: dict):
    """Build split Haiku encoder/decoder transforms matching ``ProteinMPNN`` params & RNG."""
    import haiku as hk
    import jax
    import jax.numpy as jnp
    from colabdesign.mpnn import modules as mpnn_modules
    from colabdesign.mpnn.utils import cat_neighbors_nodes, get_ar_mask

    num_letters = config["num_letters"]
    node_features = config["node_features"]
    edge_features = config["edge_features"]
    hidden_dim = config["hidden_dim"]
    num_encoder_layers = int(config.get("num_encoder_layers", 3))
    num_decoder_layers = int(config.get("num_decoder_layers", 3))
    vocab = int(config.get("vocab", 21))
    k_neighbors = int(config.get("k_neighbors", 64))
    augment_eps = float(config.get("augment_eps", 0.0))
    dropout = float(config.get("dropout", 0.0))
    encoder_rng_advances = mpnn_encoder_rng_advance_count(num_encoder_layers)

    class _MPNNEncoderOnly(hk.Module):
        def __init__(self):
            super().__init__(name="protein_mpnn")
            self.features = mpnn_modules.ProteinFeatures(
                edge_features,
                node_features,
                top_k=k_neighbors,
                augment_eps=augment_eps,
            )
            self.W_e = hk.Linear(hidden_dim, with_bias=True, name="W_e")
            self.encoder_layers = [
                mpnn_modules.EncLayer(
                    hidden_dim,
                    hidden_dim * 2,
                    dropout=dropout,
                    name="enc" + str(i),
                )
                for i in range(num_encoder_layers)
            ]

        def __call__(self, I):
            I_enc = dict(I)
            E, E_idx = self.features(I_enc)
            h_V = jnp.zeros((E.shape[0], E.shape[-1]))
            h_E = self.W_e(E)
            mask_attend = jnp.take_along_axis(
                I_enc["mask"][:, None] * I_enc["mask"][None, :], E_idx, 1
            )
            for layer in self.encoder_layers:
                h_V, h_E = layer(h_V, h_E, E_idx, I_enc["mask"], mask_attend)
            h_EX_encoder = cat_neighbors_nodes(jnp.zeros_like(h_V), h_E, E_idx)
            h_EXV_encoder = cat_neighbors_nodes(h_V, h_EX_encoder, E_idx)
            return E_idx, h_V, h_E, h_EXV_encoder

    class _MPNNDecoderOnly(hk.Module):
        def __init__(self):
            super().__init__(name="protein_mpnn")
            for _ in range(encoder_rng_advances):
                hk.next_rng_key()
            self.W_s = mpnn_modules.EmbedToken(vocab_size=vocab, embed_dim=hidden_dim)
            self.decoder_layers = [
                mpnn_modules.DecLayer(
                    hidden_dim,
                    hidden_dim * 3,
                    dropout=dropout,
                    name="dec" + str(i),
                )
                for i in range(num_decoder_layers)
            ]
            self.W_out = hk.Linear(num_letters, with_bias=True, name="W_out")

        def __call__(self, I, encoded):
            key = hk.next_rng_key()
            E_idx, h_V, h_E, h_EXV_encoder_base = encoded
            L = I["X"].shape[0]
            temperature = I.get("temperature", 1.0)

            ar_mask = I.get("ar_mask", get_ar_mask(I["decoding_order"]))
            mask_attend = jnp.take_along_axis(ar_mask, E_idx, 1)
            mask_1D = I["mask"][:, None]
            mask_bw = mask_1D * mask_attend
            mask_fw = mask_1D * (1 - mask_attend)
            h_EXV_encoder = mask_fw[..., None] * h_EXV_encoder_base

            def fwd(x, t, step_key):
                h_EXV_encoder_t = h_EXV_encoder[t]
                E_idx_t = E_idx[t]
                mask_t = I["mask"][t]
                mask_bw_t = mask_bw[t]
                h_ES_t = cat_neighbors_nodes(x["h_S"], h_E[t], E_idx_t)

                for l, layer in enumerate(self.decoder_layers):
                    h_V_l = x["h_V"][l]
                    h_ESV_decoder_t = cat_neighbors_nodes(h_V_l, h_ES_t, E_idx_t)
                    h_ESV_t = mask_bw_t[..., None] * h_ESV_decoder_t + h_EXV_encoder_t
                    h_V_t = layer(h_V_l[t], h_ESV_t, mask_V=mask_t)
                    x["h_V"] = x["h_V"].at[l + 1, t].set(h_V_t)

                logits_t = self.W_out(h_V_t)
                x["logits"] = x["logits"].at[t].set(logits_t)

                if "bias" in I:
                    logits_t += I["bias"][t]

                logits_t = logits_t / temperature + jax.random.gumbel(step_key, logits_t.shape)
                logits_t = logits_t.mean(0, keepdims=True)
                S_t = jax.nn.one_hot(logits_t[..., :20].argmax(-1), 21)

                x["h_S"] = x["h_S"].at[t].set(self.W_s(S_t))
                x["S"] = x["S"].at[t].set(S_t)
                return x, None

            X = {
                "h_S": jnp.zeros_like(h_V),
                "h_V": jnp.array([h_V] + [jnp.zeros_like(h_V)] * len(self.decoder_layers)),
                "S": jnp.zeros((L, 21)),
                "logits": jnp.zeros((L, 21)),
            }
            t = I["decoding_order"]
            if t.ndim == 1:
                t = t[:, None]
            XS = {"t": t, "key": jax.random.split(key, t.shape[0])}
            X = hk.scan(lambda x, xs: fwd(x, xs["t"], xs["key"]), X, XS)[0]
            return {"S": X["S"], "logits": X["logits"], "decoding_order": t}

    encode_apply = hk.transform(lambda inputs: _MPNNEncoderOnly()(inputs)).apply
    decode_apply = hk.transform(lambda inputs, encoded: _MPNNDecoderOnly()(inputs, encoded)).apply
    return encode_apply, decode_apply, encoder_rng_advances


def install_mpnn_hooks(cdu_mod=None) -> bool:
    """Install idempotent static ``fix_mask``, hoisted-encoder, and LRU-bounded JIT hooks."""
    del cdu_mod
    from colabdesign.mpnn import model as mpnn_model_mod

    cls = getattr(mpnn_model_mod, "mk_mpnn_model", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_mpnn_hooks_installed", False):
        return True

    _aa_convert = mpnn_model_mod._aa_convert
    copy_dict = mpnn_model_mod.copy_dict

    def _patched_setup(self):
        import jax

        cache_max = mpnn_jit_cache_max_size()
        self._fbc_mpnn_lock = _get_model_lock(self)
        self._fbc_device_params_cache = None
        hoisted_transforms_cache: dict[tuple, tuple] = {}

        init_cfg, init_sig, init_can_hoist = _live_model_config(self)
        if init_can_hoist:
            hoisted_transforms_cache[init_sig] = _build_hoisted_mpnn_transforms(init_cfg)
            self._fbc_mpnn_encoder_hoisted = True
            self._fbc_mpnn_encoder_rng_advances = hoisted_transforms_cache[init_sig][2]
        else:
            self._fbc_mpnn_encoder_hoisted = False
            self._fbc_mpnn_encoder_rng_advances = 0

        def _score_impl(params, X, mask, residue_idx, chain_idx, key, **kwargs):
            I = {
                "X": X,
                "mask": mask,
                "residue_idx": residue_idx,
                "chain_idx": chain_idx,
            }
            I.update(kwargs)

            key, I["decoding_order"] = _compute_decoding_order(
                I, key, tied_lengths=False, expand_last_dim=False
            )
            I.pop("fix_mask", None)
            I.pop("fix_pos", None)

            for k in ("S", "bias"):
                if k in I:
                    I[k] = _aa_convert(I[k])

            O = self._model.score(params, key, I)
            O["S"] = _aa_convert(O["S"], rev=True)
            O["logits"] = _aa_convert(O["logits"], rev=True)
            return O

        def _sample_impl(
            params, X, mask, residue_idx, chain_idx, key, temperature=0.1, tied_lengths=False, **kwargs
        ):
            I = {
                "X": X,
                "mask": mask,
                "residue_idx": residue_idx,
                "chain_idx": chain_idx,
                "temperature": temperature,
            }
            I.update(kwargs)

            key, I["decoding_order"] = _compute_decoding_order(
                I, key, tied_lengths=tied_lengths, expand_last_dim=True
            )
            I.pop("fix_mask", None)
            I.pop("fix_pos", None)

            for k in ("S", "bias"):
                if k in I:
                    I[k] = _aa_convert(I[k])

            O = self._model.sample(params, key, I)
            O["S"] = _aa_convert(O["S"], rev=True)
            O["logits"] = _aa_convert(O["logits"], rev=True)
            return O

        def _make_score_slot(_ctx):
            def _slot(params, X, mask, residue_idx, chain_idx, key, **kwargs):
                return _score_impl(params, X, mask, residue_idx, chain_idx, key, **kwargs)

            return jax.jit(_slot)

        def _build_score_request(params_mode, X, mask, residue_idx, chain_idx, key, **kwargs):
            dev_params, params_sig, device_key, x64_flag = _get_device_params(
                self, params_mode=params_mode
            )
            _, config_sig, _ = _live_model_config(self)
            cache_key = (
                "score",
                device_key,
                x64_flag,
                config_sig,
                params_sig,
                _value_spec(X),
                _value_spec(mask),
                _value_spec(residue_idx),
                _value_spec(chain_idx),
                _value_spec(key),
                _inputs_spec(kwargs),
            )
            return cache_key, (dev_params, X, mask, residue_idx, chain_idx, key), kwargs

        def _score_key_builder(X, mask, residue_idx, chain_idx, key, **kwargs):
            return _build_score_request("device", X, mask, residue_idx, chain_idx, key, **kwargs)

        self._score = _BoundedJitCache(
            compile_factory=_make_score_slot,
            key_builder=_score_key_builder,
            sig_builder=_build_score_request,
            max_size=cache_max,
        )

        def _make_sample_slot(_ctx):
            def _slot(
                params, X, mask, residue_idx, chain_idx, key, temperature=0.1, tied_lengths=False, **kwargs
            ):
                return _sample_impl(
                    params,
                    X,
                    mask,
                    residue_idx,
                    chain_idx,
                    key,
                    temperature=temperature,
                    tied_lengths=tied_lengths,
                    **kwargs,
                )

            return jax.jit(_slot, static_argnames=["tied_lengths"])

        def _build_sample_request(
            params_mode, X, mask, residue_idx, chain_idx, key, temperature=0.1, tied_lengths=False, **kwargs
        ):
            dev_params, params_sig, device_key, x64_flag = _get_device_params(
                self, params_mode=params_mode
            )
            _, config_sig, _ = _live_model_config(self)
            temp_val = float(temperature) if type(temperature) in (int, float) else temperature
            tied_flag = bool(tied_lengths)
            cache_key = (
                "sample",
                device_key,
                x64_flag,
                config_sig,
                params_sig,
                _value_spec(X),
                _value_spec(mask),
                _value_spec(residue_idx),
                _value_spec(chain_idx),
                _value_spec(key),
                _value_spec(temp_val),
                tied_flag,
                _inputs_spec(kwargs),
            )
            call_kwargs = dict(kwargs)
            call_kwargs["temperature"] = temp_val
            call_kwargs["tied_lengths"] = tied_flag
            return cache_key, (dev_params, X, mask, residue_idx, chain_idx, key), call_kwargs

        def _sample_key_builder(
            X, mask, residue_idx, chain_idx, key, temperature=0.1, tied_lengths=False, **kwargs
        ):
            return _build_sample_request(
                "device",
                X,
                mask,
                residue_idx,
                chain_idx,
                key,
                temperature=temperature,
                tied_lengths=tied_lengths,
                **kwargs,
            )

        self._sample = _BoundedJitCache(
            compile_factory=_make_sample_slot,
            key_builder=_sample_key_builder,
            sig_builder=_build_sample_request,
            max_size=cache_max,
        )

        def _sample_parallel_unhoisted_one(params, key, inputs, temperature, tied_lengths=False):
            local_inputs = dict(inputs)
            local_inputs.pop("temperature", None)
            local_inputs.pop("key", None)
            return _sample_impl(
                params, **local_inputs, key=key, temperature=temperature, tied_lengths=tied_lengths
            )

        _sample_parallel_unhoisted = jax.vmap(
            _sample_parallel_unhoisted_one, in_axes=[None, 0, None, None, None]
        )

        def _make_sample_parallel_slot(ctx):
            cfg, config_sig, can_hoist = ctx
            if can_hoist:
                with self._fbc_mpnn_lock:
                    transforms = hoisted_transforms_cache.get(config_sig)
                    if transforms is None:
                        transforms = _build_hoisted_mpnn_transforms(cfg)
                        hoisted_transforms_cache[config_sig] = transforms
                encode_apply, decode_apply, _ = transforms

                def _hoisted_slot(params, keys, inputs, temperature, tied_lengths=False):
                    base_inputs = dict(inputs)
                    base_inputs.pop("temperature", None)
                    base_inputs.pop("key", None)
                    for k in ("S", "bias"):
                        if k in base_inputs:
                            base_inputs[k] = _aa_convert(base_inputs[k])

                    # Backbone encoder is deterministic when augment_eps == 0 and dropout == 0,
                    # so run it once outside vmap with a constant dummy key rather than `batch` times.
                    encoded = encode_apply(params, jax.random.PRNGKey(0), base_inputs)

                    def _decode_one(sample_key):
                        I = dict(base_inputs)
                        I["temperature"] = temperature
                        sample_key, I["decoding_order"] = _compute_decoding_order(
                            I, sample_key, tied_lengths=tied_lengths, expand_last_dim=True
                        )
                        I.pop("fix_mask", None)
                        I.pop("fix_pos", None)
                        O = decode_apply(params, sample_key, I, encoded)
                        O["S"] = _aa_convert(O["S"], rev=True)
                        O["logits"] = _aa_convert(O["logits"], rev=True)
                        return O

                    return jax.vmap(_decode_one)(keys)

                return jax.jit(_hoisted_slot, static_argnames=["tied_lengths"])

            def _unhoisted_slot(params, keys, inputs, temperature, tied_lengths=False):
                return _sample_parallel_unhoisted(
                    params, keys, inputs, temperature, tied_lengths
                )

            return jax.jit(_unhoisted_slot, static_argnames=["tied_lengths"])

        def _build_sample_parallel_request(params_mode, keys, inputs, temperature, tied_lengths=False):
            dev_params, params_sig, device_key, x64_flag = _get_device_params(
                self, params_mode=params_mode
            )
            cfg, config_sig, can_hoist = _live_model_config(self)
            if params_mode != "sig_only":
                self._fbc_mpnn_encoder_hoisted = can_hoist
                self._fbc_mpnn_encoder_rng_advances = (
                    mpnn_encoder_rng_advance_count(int(cfg.get("num_encoder_layers", 3)))
                    if can_hoist
                    else 0
                )
            clean_inputs = dict(inputs)
            clean_inputs.pop("temperature", None)
            clean_inputs.pop("key", None)
            temp_val = float(temperature) if type(temperature) in (int, float) else temperature
            tied_flag = bool(tied_lengths)
            cache_key = (
                "sample_parallel",
                device_key,
                x64_flag,
                config_sig,
                params_sig,
                _value_spec(keys),
                _inputs_spec(clean_inputs),
                _value_spec(temp_val),
                tied_flag,
            )
            return (
                cache_key,
                (dev_params, keys, clean_inputs, temp_val, tied_flag),
                {},
                (cfg, config_sig, can_hoist),
            )

        def _sample_parallel_key_builder(keys, inputs, temperature, tied_lengths=False):
            return _build_sample_parallel_request("device", keys, inputs, temperature, tied_lengths)

        self._sample_parallel = _BoundedJitCache(
            compile_factory=_make_sample_parallel_slot,
            key_builder=_sample_parallel_key_builder,
            sig_builder=_build_sample_parallel_request,
            max_size=cache_max,
        )

        def _rescore_parallel_one(params, key, inputs, S, decoding_order):
            local_inputs = dict(inputs)
            local_inputs.pop("S", None)
            local_inputs.pop("decoding_order", None)
            local_inputs.pop("key", None)
            local_inputs.pop("temperature", None)
            return _score_impl(params, **local_inputs, key=key, S=S, decoding_order=decoding_order)

        _rescore_parallel_core = jax.vmap(_rescore_parallel_one, in_axes=[None, 0, None, 0, 0])

        def _make_rescore_parallel_slot(_ctx):
            def _slot(params, keys, inputs, S, decoding_order):
                return _rescore_parallel_core(params, keys, inputs, S, decoding_order)

            return jax.jit(_slot)

        def _build_rescore_parallel_request(params_mode, keys, inputs, S, decoding_order):
            dev_params, params_sig, device_key, x64_flag = _get_device_params(
                self, params_mode=params_mode
            )
            _, config_sig, _ = _live_model_config(self)
            clean_inputs = dict(inputs)
            clean_inputs.pop("S", None)
            clean_inputs.pop("decoding_order", None)
            clean_inputs.pop("key", None)
            clean_inputs.pop("temperature", None)
            cache_key = (
                "rescore_parallel",
                device_key,
                x64_flag,
                config_sig,
                params_sig,
                _value_spec(keys),
                _inputs_spec(clean_inputs),
                _value_spec(S),
                _value_spec(decoding_order),
            )
            return cache_key, (dev_params, keys, clean_inputs, S, decoding_order), {}

        def _rescore_parallel_key_builder(keys, inputs, S, decoding_order):
            return _build_rescore_parallel_request("device", keys, inputs, S, decoding_order)

        self._rescore_parallel = _BoundedJitCache(
            compile_factory=_make_rescore_parallel_slot,
            key_builder=_rescore_parallel_key_builder,
            sig_builder=_build_rescore_parallel_request,
            max_size=cache_max,
        )
        self._fbc_mpnn_setup_applied = True

    def _patched_sample_parallel(self, batch=10, temperature=0.1, rescore=False, **kwargs):
        import jax
        import numpy as np

        _ensure_instance_upgraded(self)
        I = copy_dict(self._inputs)
        I.update(kwargs)
        key = I.pop("key", self.key())
        keys = jax.random.split(key, batch)
        jit_I = _prepare_jit_inputs_with_static_fix_mask(I)
        score_I = _prepare_score_inputs(I)
        real_len = _infer_length(jit_I)
        padded_len = None
        if real_len is not None and not self._tied_lengths:
            cfg, _, _ = _live_model_config(self)
            k_nbrs = int(cfg.get("k_neighbors", 64))
            cap, pad_active = resolve_mpnn_capacity(
                real_len, k_neighbors=k_nbrs
            )
            if pad_active and cap > real_len:
                padded_I = _pad_mpnn_jit_inputs(
                    jit_I, real_len=real_len, capacity=cap, k_neighbors=k_nbrs
                )
                if padded_I is not None:
                    jit_I = padded_I
                    padded_len = real_len
        temp_val = float(temperature) if type(temperature) in (int, float) else temperature
        O = self._sample_parallel(keys, jit_I, temp_val, self._tied_lengths)
        if rescore:
            O = self._rescore_parallel(keys, jit_I, O["S"], O["decoding_order"])
        O = jax.tree_util.tree_map(np.array, O)
        if padded_len is not None:
            O = _crop_mpnn_outputs(O, real_len=padded_len)
        O.update(self._get_seq(O))
        O.update(self._get_score(score_I, O))
        return O

    def _patched_score(self, seq=None, **kwargs):
        import jax
        import numpy as np

        _ensure_instance_upgraded(self)
        aa_order = mpnn_model_mod.aa_order
        I = copy_dict(self._inputs)
        if seq is not None:
            p = np.arange(I["S"].shape[0])
            if self._tied_lengths and len(seq) == self._lengths[0]:
                seq = seq * len(self._lengths)
            seq_ctx = dict(I)
            for fk in ("fix_pos", "fix_mask"):
                if fk in kwargs:
                    seq_ctx[fk] = kwargs[fk]
            seq_ctx = _prepare_score_inputs(seq_ctx)
            seq_fix_pos = seq_ctx.get("fix_pos")
            if seq_fix_pos is not None:
                seq_fix_pos_arr = np.asarray(seq_fix_pos)
                if len(seq) == (I["S"].shape[0] - seq_fix_pos_arr.shape[0]):
                    p = np.delete(p, seq_fix_pos_arr)
            I["S"][p] = np.array([aa_order.get(aa, -1) for aa in seq])
        I.update(kwargs)
        key = I.pop("key", self.key())
        jit_I = _prepare_jit_inputs_with_static_fix_mask(I)
        score_I = _prepare_score_inputs(I)
        real_len = _infer_length(jit_I)
        padded_len = None
        if real_len is not None and not self._tied_lengths:
            cfg, _, _ = _live_model_config(self)
            k_nbrs = int(cfg.get("k_neighbors", 64))
            cap, pad_active = resolve_mpnn_capacity(
                real_len, k_neighbors=k_nbrs
            )
            if pad_active and cap > real_len:
                padded_I = _pad_mpnn_jit_inputs(
                    jit_I, real_len=real_len, capacity=cap, k_neighbors=k_nbrs
                )
                if padded_I is not None:
                    jit_I = padded_I
                    padded_len = real_len
        O = jax.tree_util.tree_map(np.array, self._score(**jit_I, key=key))
        if padded_len is not None:
            O = _crop_mpnn_outputs(O, real_len=padded_len)
        O.update(self._get_score(score_I, O))
        return O

    _patched_setup._fbc_mpnn_patched = True
    _patched_sample_parallel._fbc_mpnn_patched = True
    _patched_score._fbc_mpnn_patched = True

    cls._fbc_orig_setup = cls._setup
    cls._fbc_orig_sample_parallel = cls.sample_parallel
    cls._fbc_orig_score = cls.score
    cls._setup = _patched_setup
    cls.sample_parallel = _patched_sample_parallel
    cls.score = _patched_score
    cls._fbc_mpnn_hooks_installed = True
    return True


def snapshot_mpnn_patch_state() -> dict:
    """Capture mutable ``colabdesign.mpnn.model.mk_mpnn_model`` patch state for tests."""
    from colabdesign.mpnn import model as mpnn_model_mod

    cls = mpnn_model_mod.mk_mpnn_model
    return {
        "setup": cls._setup,
        "sample_parallel": cls.sample_parallel,
        "score": cls.score,
        "installed": getattr(cls, "_fbc_mpnn_hooks_installed", None),
        "orig_setup": getattr(cls, "_fbc_orig_setup", None),
        "orig_sample_parallel": getattr(cls, "_fbc_orig_sample_parallel", None),
        "orig_score": getattr(cls, "_fbc_orig_score", None),
    }


def restore_mpnn_patch_state(snap: dict) -> None:
    """Restore ``colabdesign.mpnn.model.mk_mpnn_model`` patch state from ``snap``."""
    from colabdesign.mpnn import model as mpnn_model_mod

    cls = mpnn_model_mod.mk_mpnn_model
    cls._setup = snap["setup"]
    cls.sample_parallel = snap["sample_parallel"]
    cls.score = snap["score"]
    for attr, key in (
        ("_fbc_mpnn_hooks_installed", "installed"),
        ("_fbc_orig_setup", "orig_setup"),
        ("_fbc_orig_sample_parallel", "orig_sample_parallel"),
        ("_fbc_orig_score", "orig_score"),
    ):
        val = snap[key]
        if val is None:
            if hasattr(cls, attr):
                delattr(cls, attr)
        else:
            setattr(cls, attr, val)


def prepare_mpnn_inputs(
    mpnn_model,
    *,
    pdb_filename,
    chain,
    fix_pos=None,
    rm_aa=None,
    **kwargs,
):
    """Ensure MPNN hooks are active on real models and delegate to ``mpnn_model.prep_inputs``."""
    try:
        from colabdesign.mpnn import model as mpnn_model_mod

        mk_cls = getattr(mpnn_model_mod, "mk_mpnn_model", None)
    except Exception:
        mk_cls = None

    if mk_cls is not None and isinstance(mpnn_model, mk_cls):
        install_mpnn_hooks()
        _ensure_instance_upgraded(mpnn_model)

    return mpnn_model.prep_inputs(
        pdb_filename=pdb_filename,
        chain=chain,
        fix_pos=fix_pos,
        rm_aa=rm_aa,
        **kwargs,
    )
