# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""BF16 Evoformer weight residency and direct-``.npz`` CPU preparation for AF2 checkpoints.

Downcasts a strict allowlist of Evoformer, Extra-MSA, and Template-Pair weight matrices
(``ndim >= 2`` only) to ``ml_dtypes.bfloat16`` on CPU NumPy *before* host-to-device
transfer so VRAM weight residency drops by ~172.4 MiB per model (~1.18 GiB across
5 multimer + 2 monomer cached checkpoints) with bit-exact parity against stock
``bfloat16_getter``.

Strictly excluded (always kept FP32):
  - All LayerNorm ``scale`` / ``offset`` tensors
  - All biases (``bias``, ``output_b``, ``gating_b``)
  - ``extra_msa_activations`` and all input / single / template embeddings
  - StructureModule / InvariantPointAttention
  - All output heads (distogram, pLDDT, PAE, experiment/masked MSA)

Controlled by ``FREEBINDCRAFT_CUDA_BF16_WEIGHTS=auto|1|0`` (default ``auto``: enabled
on CUDA when ``use_bfloat16=True``; disabled on Metal/CPU unless explicitly set to ``1``).

Zero heavy top-level imports: NumPy, ``ml_dtypes``, JAX, and ColabDesign are imported
lazily inside functions.
"""
from __future__ import annotations

import contextlib
import contextvars
import logging
import os
import threading
from typing import Iterator, Mapping
import warnings

logger = logging.getLogger(__name__)

BF16_WEIGHTS_ENV = "FREEBINDCRAFT_CUDA_BF16_WEIGHTS"

# Exact 4-stack BF16-resident matrix savings verified against full AF2 parameter trees:
# 48 Evoformer blocks + 4 Extra-MSA blocks + 2 Template-Pair blocks (fused or unfused).
EXPECTED_PER_MODEL_SAVED_BYTES = 180_774_912  # 172.40 MiB
EXPECTED_SEVEN_MODEL_SAVED_BYTES = 7 * EXPECTED_PER_MODEL_SAVED_BYTES  # 1,265,424,384 B (1.1785 GiB)

_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})
_TRUE_VALUES = frozenset({"1", "true", "t", "yes", "y", "on"})
_AUTO_VALUES = frozenset({"", "auto"})

_TRIMUL_FUSE_SCOPES = (
    "evoformer_iteration",
    "extra_msa_stack",
    "template_embedding/single_template_embedding/template_embedding_iteration",
    "template_embedding/single_template_embedding/template_pair_stack/__layer_stack_no_state",
)
_TRIMUL_DIRS = (
    "triangle_multiplication_incoming",
    "triangle_multiplication_outgoing",
)

_PAIR_STACK_BF16_LEAVES = frozenset({
    ("pair_transition/transition1", "weights"),
    ("pair_transition/transition2", "weights"),
    ("triangle_attention_starting_node", "feat_2d_weights"),
    ("triangle_attention_starting_node/attention", "query_w"),
    ("triangle_attention_starting_node/attention", "key_w"),
    ("triangle_attention_starting_node/attention", "value_w"),
    ("triangle_attention_starting_node/attention", "gating_w"),
    ("triangle_attention_starting_node/attention", "output_w"),
    ("triangle_attention_ending_node", "feat_2d_weights"),
    ("triangle_attention_ending_node/attention", "query_w"),
    ("triangle_attention_ending_node/attention", "key_w"),
    ("triangle_attention_ending_node/attention", "value_w"),
    ("triangle_attention_ending_node/attention", "gating_w"),
    ("triangle_attention_ending_node/attention", "output_w"),
    ("triangle_multiplication_incoming/projection", "weights"),
    ("triangle_multiplication_incoming/gate", "weights"),
    ("triangle_multiplication_incoming/left_projection", "weights"),
    ("triangle_multiplication_incoming/right_projection", "weights"),
    ("triangle_multiplication_incoming/left_gate", "weights"),
    ("triangle_multiplication_incoming/right_gate", "weights"),
    ("triangle_multiplication_incoming/output_projection", "weights"),
    ("triangle_multiplication_incoming/gating_linear", "weights"),
    ("triangle_multiplication_outgoing/projection", "weights"),
    ("triangle_multiplication_outgoing/gate", "weights"),
    ("triangle_multiplication_outgoing/left_projection", "weights"),
    ("triangle_multiplication_outgoing/right_projection", "weights"),
    ("triangle_multiplication_outgoing/left_gate", "weights"),
    ("triangle_multiplication_outgoing/right_gate", "weights"),
    ("triangle_multiplication_outgoing/output_projection", "weights"),
    ("triangle_multiplication_outgoing/gating_linear", "weights"),
})

_COMMON_MSA_BF16_LEAVES = frozenset({
    ("msa_row_attention_with_pair_bias", "feat_2d_weights"),
    ("msa_row_attention_with_pair_bias/attention", "query_w"),
    ("msa_row_attention_with_pair_bias/attention", "key_w"),
    ("msa_row_attention_with_pair_bias/attention", "value_w"),
    ("msa_row_attention_with_pair_bias/attention", "gating_w"),
    ("msa_row_attention_with_pair_bias/attention", "output_w"),
    ("msa_transition/transition1", "weights"),
    ("msa_transition/transition2", "weights"),
    ("outer_product_mean", "output_w"),
    ("outer_product_mean/left_projection", "weights"),
    ("outer_product_mean/right_projection", "weights"),
})

_EVOFORMER_BF16_LEAVES = _PAIR_STACK_BF16_LEAVES | _COMMON_MSA_BF16_LEAVES | frozenset({
    ("msa_column_attention/attention", "query_w"),
    ("msa_column_attention/attention", "key_w"),
    ("msa_column_attention/attention", "value_w"),
    ("msa_column_attention/attention", "gating_w"),
    ("msa_column_attention/attention", "output_w"),
})

_EXTRA_MSA_BF16_LEAVES = _PAIR_STACK_BF16_LEAVES | _COMMON_MSA_BF16_LEAVES | frozenset({
    ("msa_column_global_attention/attention", "query_w"),
    ("msa_column_global_attention/attention", "key_w"),
    ("msa_column_global_attention/attention", "value_w"),
    ("msa_column_global_attention/attention", "gating_w"),
    ("msa_column_global_attention/attention", "output_w"),
})

# Exact allowlist of Evoformer/extra-MSA/template stack scopes whose weight matrices
# are exclusively consumed under ``bfloat16_context()`` when ``global_config.bfloat16=True``.
# LayerNorm scale/offset, all biases, ``extra_msa_activations``, input/single/template
# embeddings, StructureModule/IPA, and all output heads are intentionally excluded.
_BF16_RESIDENT_ALLOWED_BY_STACK = (
    ("alphafold/alphafold_iteration/evoformer/evoformer_iteration/", _EVOFORMER_BF16_LEAVES),
    ("alphafold/alphafold_iteration/evoformer/extra_msa_stack/", _EXTRA_MSA_BF16_LEAVES),
    (
        "alphafold/alphafold_iteration/evoformer/template_embedding/single_template_embedding/template_embedding_iteration/",
        _PAIR_STACK_BF16_LEAVES,
    ),
    (
        "alphafold/alphafold_iteration/evoformer/template_embedding/single_template_embedding/template_pair_stack/__layer_stack_no_state/",
        _PAIR_STACK_BF16_LEAVES,
    ),
)

_PATCH_LOCK = threading.RLock()
_CTX_USE_BFLOAT16: contextvars.ContextVar[bool | None] = contextvars.ContextVar(
    "_fbc_af2_use_bfloat16", default=None,
)


@contextlib.contextmanager
def af2_use_bfloat16_context(use_bfloat16: bool | None) -> Iterator[None]:
    """Propagate ``mk_af_model(..., use_bfloat16=...)`` into nested parameter loads."""
    tok = _CTX_USE_BFLOAT16.set(None if use_bfloat16 is None else bool(use_bfloat16))
    try:
        yield
    finally:
        _CTX_USE_BFLOAT16.reset(tok)


def current_use_bfloat16_hint() -> bool | None:
    """Return the active ``use_bfloat16`` hint from ``mk_af_model.__init__``, or ``None``."""
    return _CTX_USE_BFLOAT16.get()


def _is_cuda_backend() -> bool:
    """Return True iff JAX's active backend positively identifies an NVIDIA CUDA GPU."""
    try:
        from . import cuda_utils
        return bool(cuda_utils._is_cuda_backend())
    except Exception:
        return False


def _bf16_dtype():
    """Return ``ml_dtypes.bfloat16`` (matching ``jax.numpy.bfloat16`` bit-for-bit)."""
    try:
        import ml_dtypes
        return ml_dtypes.bfloat16
    except Exception:
        import jax.numpy as jnp
        return jnp.bfloat16


def _dtype_name(dtype) -> str:
    if dtype is None:
        return ""
    name = getattr(dtype, "name", None)
    if isinstance(name, str):
        return name
    return str(dtype)


def bf16_weights_mode(env: Mapping[str, str] | None = None) -> str:
    """Parse ``FREEBINDCRAFT_CUDA_BF16_WEIGHTS`` into ``'auto'``, ``'1'``, or ``'0'``."""
    environ = os.environ if env is None else env
    raw = str(environ.get(BF16_WEIGHTS_ENV, "auto")).strip().lower()
    if raw in _AUTO_VALUES:
        return "auto"
    if raw in _TRUE_VALUES:
        return "1"
    if raw in _FALSE_VALUES:
        return "0"
    warnings.warn(
        f"Invalid {BF16_WEIGHTS_ENV}={raw!r}; expected 'auto', '1', or '0'. Disabling BF16 weight residency.",
        RuntimeWarning,
    )
    return "0"


def bf16_weights_enabled(
    *,
    use_bfloat16: bool | None = None,
    env: Mapping[str, str] | None = None,
    is_cuda: bool | None = None,
) -> bool:
    """Return True when CPU BF16 Evoformer weight residency should be applied.

    - Strictly returns ``False`` whenever ``use_bfloat16`` (explicit or active
      ``mk_af_model`` context) is ``False``, preserving exact FP32 execution.
    - ``FREEBINDCRAFT_CUDA_BF16_WEIGHTS=0`` disables BF16 weight residency everywhere.
    - ``FREEBINDCRAFT_CUDA_BF16_WEIGHTS=1`` enables it (when ``use_bfloat16`` is not
      ``False``), allowing explicit opt-in or CPU/unit-test verification.
    - ``FREEBINDCRAFT_CUDA_BF16_WEIGHTS=auto`` (default) enables it strictly on
      NVIDIA CUDA backends (disabled on Apple Metal and CPU).
    """
    eff_use_bf16 = current_use_bfloat16_hint() if use_bfloat16 is None else bool(use_bfloat16)
    if eff_use_bf16 is False:
        return False

    mode = bf16_weights_mode(env=env)
    if mode == "0":
        return False
    if mode == "1":
        return True
    return _is_cuda_backend() if is_cuda is None else bool(is_cuda)


def is_bf16_resident_param(scope: str, name: str, value=None) -> bool:
    """Return True iff ``(scope, name)`` is a verified BF16-only Evoformer stack weight matrix."""
    for prefix, allowed in _BF16_RESIDENT_ALLOWED_BY_STACK:
        if scope.startswith(prefix):
            rel_scope = scope[len(prefix):]
            if (rel_scope, name) not in allowed:
                return False
            if value is not None:
                if _dtype_name(getattr(value, "dtype", None)) != "float32" or getattr(value, "ndim", 0) < 2:
                    return False
            return True
    return False


def cast_cpu_array_to_bf16(array, *, np_mod=None, x64_enabled: bool = False):
    """Cast an eligible CPU array to ``ml_dtypes.bfloat16`` matching ``jnp.asarray(x).astype(jnp.bfloat16)``."""
    if np_mod is None:
        import numpy as np_mod
    arr = np_mod.asarray(array)
    if arr.dtype == np_mod.float64 and not x64_enabled:
        arr = arr.astype(np_mod.float32)
    if arr.dtype != np_mod.float32 or arr.ndim < 2:
        return None, 0
    val_f32_nbytes = int(arr.nbytes)
    converted = np_mod.asarray(arr, dtype=_bf16_dtype())
    return converted, val_f32_nbytes - int(converted.nbytes)


def convert_evoformer_weights_to_bfloat16(params, *, np_mod=None, x64_enabled: bool = False):
    """Downcast verified BF16-only Evoformer stack FP32 weight matrices in ``params`` in place.

    Supports both JAX Array trees and CPU NumPy trees. Returns ``(params, bytes_saved)``.
    """
    bf16_dt = _bf16_dtype()
    bytes_saved = 0
    for scope, leaf_map in params.items():
        if not isinstance(leaf_map, dict):
            continue
        for name, value in leaf_map.items():
            if not is_bf16_resident_param(scope, name):
                continue
            if getattr(value, "ndim", 0) < 2:
                continue
            dt_name = _dtype_name(getattr(value, "dtype", None))
            if dt_name == "float32":
                converted = value.astype(bf16_dt)
                bytes_saved += int(value.nbytes) - int(converted.nbytes)
                leaf_map[name] = converted
            elif dt_name == "float64" and not x64_enabled:
                converted, saved = cast_cpu_array_to_bf16(value, np_mod=np_mod, x64_enabled=False)
                if converted is not None:
                    bytes_saved += saved
                    leaf_map[name] = converted
    return params, bytes_saved


def bf16_resident_bfloat16_bytes(params) -> int:
    """Return total bytes currently held by BF16-resident Evoformer stack weight matrices."""
    total = 0
    for scope, leaf_map in params.items():
        if not isinstance(leaf_map, dict):
            continue
        for name, value in leaf_map.items():
            if (
                _dtype_name(getattr(value, "dtype", None)) == "bfloat16"
                and getattr(value, "ndim", 0) >= 2
                and is_bf16_resident_param(scope, name)
            ):
                total += int(value.nbytes)
    return total


def _is_jax_array(value) -> bool:
    return type(value).__module__.startswith("jax")


def _concat_last_axis(left, right, *, np_mod):
    if _is_jax_array(left) or _is_jax_array(right):
        import jax.numpy as jnp
        return jnp.concatenate([left, right], axis=-1)
    return np_mod.concatenate([np_mod.asarray(left), np_mod.asarray(right)], axis=-1)


def prepare_haiku_params_cpu(
    params,
    *,
    fuse: bool | None = None,
    bf16_residency: bool = False,
    consume_input: bool = False,
    np_mod=None,
    x64_enabled: bool | None = None,
):
    """Group flat AF2 params into Haiku scopes, fuse/unfuse TriMul, and downcast on CPU pre-H2D.

    Performs ``left_``/``right_`` concatenation/splitting and eligible Evoformer
    ``float32 -> ml_dtypes.bfloat16`` casting using NumPy before any device upload so
    GPU VRAM never spikes with discarded FP32 staging buffers. Concatenation/slicing
    performs no arithmetic, so downcasting eligible matrices before TriMul concat is
    bit-exact with fusing in FP32 first while halving host peak memory for fused tensors.

    Returns ``(param_tree, bytes_saved)``.
    """
    if np_mod is None:
        import numpy as np_mod
    use_bf16 = bool(bf16_residency)
    if x64_enabled is None:
        if use_bf16:
            import jax
            x64_flag = bool(jax.config.jax_enable_x64)
        else:
            x64_flag = False
    else:
        x64_flag = bool(x64_enabled)

    bytes_saved = 0
    tree: dict[str, dict[str, object]] = {}
    if consume_input and isinstance(params, dict):
        items = ((path, params.pop(path)) for path in list(params.keys()))
    else:
        items = params.items()

    bf16_dt = _bf16_dtype() if use_bf16 else None
    for path, array in items:
        scope, name = path.split("//")
        bucket = tree.get(scope)
        if bucket is None:
            bucket = {}
            tree[scope] = bucket
        if use_bf16 and is_bf16_resident_param(scope, name):
            if _is_jax_array(array):
                if _dtype_name(getattr(array, "dtype", None)) == "float32" and getattr(array, "ndim", 0) >= 2:
                    converted = array.astype(bf16_dt)
                    bytes_saved += int(array.nbytes) - int(converted.nbytes)
                    array = converted
            else:
                converted, saved = cast_cpu_array_to_bf16(array, np_mod=np_mod, x64_enabled=x64_flag)
                if converted is not None:
                    bytes_saved += saved
                    array = converted
                else:
                    array = np_mod.asarray(array)
        elif not _is_jax_array(array):
            array = np_mod.asarray(array)
        bucket[name] = array

    if fuse is not None:
        for block_scope in _TRIMUL_FUSE_SCOPES:
            for trimul_dir in _TRIMUL_DIRS:
                base = f"alphafold/alphafold_iteration/evoformer/{block_scope}/{trimul_dir}"
                if fuse and f"{base}/center_layer_norm" in tree:
                    for part in ("gate", "projection"):
                        left = tree.pop(f"{base}/left_{part}")
                        right = tree.pop(f"{base}/right_{part}")
                        tree[f"{base}/{part}"] = {
                            field: _concat_last_axis(left[field], right[field], np_mod=np_mod)
                            for field in ("bias", "weights")
                        }
                    tree[f"{base}/center_norm"] = tree.pop(f"{base}/center_layer_norm")
                    tree[f"{base}/left_norm_input"] = tree.pop(f"{base}/layer_norm_input")

                if (not fuse) and f"{base}/center_norm" in tree:
                    for part in ("gate", "projection"):
                        fused = tree.pop(f"{base}/{part}")
                        left_out: dict[str, object] = {}
                        right_out: dict[str, object] = {}
                        for field in ("bias", "weights"):
                            arr = fused[field]
                            half = arr.shape[-1] // 2
                            if _is_jax_array(arr):
                                left_out[field] = arr[..., :half]
                                right_out[field] = arr[..., half:]
                            else:
                                np_arr = np_mod.asarray(arr)
                                left_out[field] = np_mod.ascontiguousarray(np_arr[..., :half])
                                right_out[field] = np_mod.ascontiguousarray(np_arr[..., half:])
                        tree[f"{base}/left_{part}"] = left_out
                        tree[f"{base}/right_{part}"] = right_out
                    tree[f"{base}/center_layer_norm"] = tree.pop(f"{base}/center_norm")
                    tree[f"{base}/layer_norm_input"] = tree.pop(f"{base}/left_norm_input")

    return tree, bytes_saved


def haiku_params_to_device(
    params,
    bytes_saved: int = 0,
    *,
    model_name: str | None = None,
    jax_mod=None,
    dev=None,
):
    """Transfer prepared CPU Haiku parameter tree to device cleanly on the calling thread."""
    if jax_mod is None:
        import jax as jax_mod
    target_dev = dev if dev is not None else jax_mod.devices()[0]
    loaded = jax_mod.device_put(params, target_dev)
    if hasattr(jax_mod, "block_until_ready"):
        jax_mod.block_until_ready(loaded)
    if bytes_saved:
        logger.info(
            "FreeBindCraft: BF16 weight residency [%s] saved %.2f MiB (%d bytes)",
            model_name or "model",
            bytes_saved / (1024.0 ** 2),
            bytes_saved,
        )
    return loaded


def resolve_af_params_npz_path(model_name: str, data_dir: str) -> str | None:
    """Resolve AF2 ``.npz`` checkpoint path matching ColabDesign ``get_model_haiku_params``."""
    candidates = (
        os.path.join(data_dir, "params", f"params_{model_name}.npz"),
        os.path.join(data_dir, f"params_{model_name}.npz"),
        os.path.join(data_dir, "params", f"{model_name}.npz"),
        os.path.join(data_dir, f"{model_name}.npz"),
    )
    for path in candidates:
        if os.path.isfile(path):
            return path
    return None


def load_npz_direct_cpu_params(
    npz_path: str,
    *,
    fuse: bool | None = None,
    bf16_residency: bool = False,
    np_mod=None,
    x64_enabled: bool | None = None,
):
    """Read ``npz_path`` directly via ``np.load(path)`` (no ``io.BytesIO`` copy) and prepare CPU tree."""
    if np_mod is None:
        import numpy as np_mod
    with np_mod.load(npz_path, allow_pickle=False) as archive:
        return prepare_haiku_params_cpu(
            archive,
            fuse=fuse,
            bf16_residency=bf16_residency,
            consume_input=False,
            np_mod=np_mod,
            x64_enabled=x64_enabled,
        )


def relaxed_bfloat16_getter(next_getter, value, context):
    """Cast float32 to bfloat16, or pass through preconverted bfloat16 leaves directly.

    Preserves exact stock behavior when ``context.original_dtype != jnp.bfloat16``
    (e.g. ``use_bfloat16=False``) and rejects unexpected dtypes with ``AssertionError``.
    """
    import jax.numpy as jnp

    if context.original_dtype == jnp.bfloat16:
        if value.dtype == jnp.float32:
            value = value.astype(jnp.bfloat16)
        elif value.dtype != jnp.bfloat16:
            raise AssertionError(
                f"Expected float32 or bfloat16 parameter for "
                f"{getattr(context, 'full_name', '<unknown>')}, got {value.dtype}"
            )
    return next_getter(value)


def _patch_bfloat16_getter() -> bool:
    from colabdesign.af.alphafold.model import utils as af_utils

    if getattr(af_utils.bfloat16_getter, "_fbc_bf16_residency_patched", False):
        return True
    if not hasattr(af_utils, "_fbc_orig_bfloat16_getter"):
        af_utils._fbc_orig_bfloat16_getter = af_utils.bfloat16_getter

    def _patched_bfloat16_getter(next_getter, value, context):
        return relaxed_bfloat16_getter(next_getter, value, context)

    _patched_bfloat16_getter._fbc_bf16_residency_patched = True
    af_utils.bfloat16_getter = _patched_bfloat16_getter
    return True


def _patch_mk_af_model_bfloat16_context() -> bool:
    from colabdesign.af import model as af_model_mod

    cls = getattr(af_model_mod, "mk_af_model", None)
    if cls is None:
        return False
    if getattr(cls.__init__, "_fbc_bf16_ctx_patched", False):
        return True
    orig_init = cls.__init__

    def _wrapped_init(self, *args, **kwargs):
        use_bf16 = bool(kwargs.get("use_bfloat16", True))
        with af2_use_bfloat16_context(use_bf16):
            return orig_init(self, *args, **kwargs)

    _wrapped_init._fbc_bf16_ctx_patched = True
    _wrapped_init._fbc_orig_init = orig_init
    cls.__init__ = _wrapped_init
    return True


def _patch_get_model_haiku_params() -> bool:
    from colabdesign.af.alphafold.model import data as af_data

    cur = af_data.get_model_haiku_params
    if getattr(cur, "_fbc_shared_cached", False) or getattr(cur, "_fbc_direct_npz_patched", False):
        return True
    # Only wrap stock ColabDesign loader; never clobber custom/test replacements.
    if not (
        getattr(cur, "__module__", "") == af_data.__name__
        and getattr(cur, "__qualname__", "") == "get_model_haiku_params"
        and not hasattr(cur, "__wrapped__")
    ):
        return False

    def _direct_get_model_haiku_params(
        model_name: str,
        data_dir: str = ".",
        fuse: bool | None = None,
        bf16_residency: bool | None = None,
    ):
        npz_path = resolve_af_params_npz_path(str(model_name), str(data_dir))
        if npz_path is None:
            return None
        use_bf16 = bf16_weights_enabled() if bf16_residency is None else bool(bf16_residency)
        if use_bf16:
            _patch_bfloat16_getter()
        import jax
        import numpy as np

        x64_enabled = bool(jax.config.jax_enable_x64)
        cpu_tree, bytes_saved = load_npz_direct_cpu_params(
            npz_path,
            fuse=fuse,
            bf16_residency=use_bf16,
            np_mod=np,
            x64_enabled=x64_enabled,
        )
        return haiku_params_to_device(
            cpu_tree,
            bytes_saved,
            model_name=str(model_name),
            jax_mod=jax,
            dev=jax.devices()[0],
        )

    _direct_get_model_haiku_params._fbc_direct_npz_patched = True
    _direct_get_model_haiku_params._fbc_stock_equivalent = True
    _direct_get_model_haiku_params._fbc_orig_get_model_haiku_params = cur
    af_data.get_model_haiku_params = _direct_get_model_haiku_params
    return True


def install_bf16_weight_residency_patches(*, patch_data_loader: bool = True) -> bool:
    """Idempotently install ColabDesign BF16 weight residency & direct-``.npz`` runtime patches.

    1. Relaxes ``colabdesign.af.alphafold.model.utils.bfloat16_getter`` to accept
       already-BF16 leaves directly while preserving exact FP32 behavior when
       ``use_bfloat16=False``.
    2. Propagates ``mk_af_model(..., use_bfloat16=...)`` via a context variable so
       ``use_bfloat16=False`` models never receive BF16-resident weights.
    3. When ``patch_data_loader=True`` and ``af_data.get_model_haiku_params`` is still
       the stock ColabDesign loader, replaces ``np.load(io.BytesIO(f.read()))`` with
       direct ``np.load(path)`` and CPU TriMul fusion + optional CPU BF16 prep.
    """
    with _PATCH_LOCK:
        ok = _patch_bfloat16_getter()
        _patch_mk_af_model_bfloat16_context()
        if patch_data_loader:
            _patch_get_model_haiku_params()
        return ok
