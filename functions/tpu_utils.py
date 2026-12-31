# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Accelerated Google Cloud TPU kernels, policy, and ColabDesign hooks for FreeBindCraft.

Supports Cloud TPU ``v5e`` (16 GiB, 128x128 MXU), ``v6e`` Trillium (32 GiB,
256x256 MXU), and ``v5p`` Megacore (96 GiB per 2-core logical device, 128x128 MXU)
on the qualified ``jax[tpu]==0.11.2`` / ``libtpu==0.0.48.1`` stack.

Key promoted optimizations:
  1. Strict-O(N^2)-HBM, zero-atomic Pallas Mosaic Flash Triangle Attention
     (``functions/pallas_tpu.py``) with chip-aware ``bchunk`` / ``all_h_1pass`` /
     ``per_head_1pass`` (``v5p`` Megacore) / ``tiled_3pass`` (``block_size=256``
     on ``v6e``) routing and ``v6e`` ``N<=256`` validation stock routing.
  2. Mandatory ``v5p`` Megacore ``jax.lax.optimization_barrier`` on recycling
     ``prev_*`` LayerNorm inputs (prevents ``fusion_emitter.cc:431`` crash).
  3. Selective ``save_pallas`` Evoformer remat policy (matching ``pallas_call``
     directly on JAX 0.11.2) for ``v6e`` ``N<=512`` and ``v5p`` ``N<=768``.
  4. HBM-tiered unchunked ColabDesign preparation (``subbatch_size=None`` up to
     640/1024/1280) with private deep-copied configs and ``fbc_val_only`` tagging.
  5. Persistent ABI-namespaced XLA compilation cache (local or ``gs://``).
  6. Single-trunk ``jax.lax.scan`` validation (``val_scan.py``) + shallow-MSA
     bilinear OuterProductMean (``af2_graph_patches.py``).

Intentionally NOT enabled on TPU in the legacy path (empirically regressed on TPU):
  - PG4 TriangleMultiplication and fused QKVG Attention projections.
  - Default Mosaic BF16 LayerNorm (stock XLA VPU LayerNorm stays the sole path).
"""
from __future__ import annotations

from collections.abc import Mapping
import contextlib
import contextvars
import copy
import importlib.metadata
import importlib.util
import os
import re
import warnings

import jax
import jax.numpy as jnp
import numpy as np

from . import pallas_tpu
from .tpu_env import tpu_accelerator_name
from .tpu_policy import (
    is_v5p_chip,
    recommended_tpu_attention_route,
    recommended_tpu_unchunked_max_len,
    resolve_tpu_remat_policy,
)

_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})
_DEFAULT_XLA_CACHE_MAX_BYTES = 4 * 1024 ** 3  # 4 GiB bounded LRU (with filelock)
_TPU_INFO_CACHE: dict[str, object] = {}
_TPU_UNCHUNKED_MAX_LEN: int = 384
_TPU_VAL_UNCHUNKED_MAX_LEN: int | None = None
_TPU_ACTIVE_FLASH: bool = False


_TPU_REMAT_POLICY_CTX: contextvars.ContextVar[str] = contextvars.ContextVar(
    "fbc_tpu_remat_policy", default="block"
)


@contextlib.contextmanager
def tpu_remat_policy_context(policy: str):
    """Bind effective TPU remat policy (``'block'`` or ``'save_pallas'``) during tracing."""
    token = _TPU_REMAT_POLICY_CTX.set(str(policy or "block").strip().lower())
    try:
        yield
    finally:
        _TPU_REMAT_POLICY_CTX.reset(token)


def _get_env(env: Mapping[str, str] | None, name: str, default: str = "") -> str:
    src = os.environ if env is None else env
    val = src.get(name)
    return default if val is None else str(val)


def _env_disabled(name: str, env: Mapping[str, str] | None = None) -> bool:
    return _get_env(env, name, "1").strip().lower() in _FALSE_VALUES


def _env_enabled(name: str, default: str = "0", env: Mapping[str, str] | None = None) -> bool:
    return _get_env(env, name, default).strip().lower() not in _FALSE_VALUES


def _parse_opt_int(env: Mapping[str, str] | None, name: str, *, min_val: int = 0) -> int | None:
    raw = _get_env(env, name, "").strip()
    if not raw:
        return None
    try:
        val = int(raw)
        return val if val >= min_val else None
    except ValueError:
        return None


def _pkg_version(pkg: str) -> str | None:
    try:
        return importlib.metadata.version(pkg)
    except Exception:
        return None


def _ensure_private_dir(path: str) -> None:
    os.makedirs(path, exist_ok=True)
    try:
        os.chmod(path, 0o700)
    except OSError:
        pass


def is_tpu_backend() -> bool:
    """Return True when JAX's active default backend is Cloud TPU."""
    return pallas_tpu._is_tpu()


def tpu_info():
    """Return cached ``jax.experimental.pallas.tpu.TpuInfo`` or ``None``."""
    if not is_tpu_backend():
        return None
    if "info" not in _TPU_INFO_CACHE:
        try:
            from jax.experimental.pallas import tpu as pltpu

            _TPU_INFO_CACHE["info"] = pltpu.get_tpu_info()
        except Exception:
            _TPU_INFO_CACHE["info"] = None
    return _TPU_INFO_CACHE["info"]


def tpu_device_info() -> dict:
    """Return structured metadata for the active Cloud TPU device and runtime."""
    info = {
        "is_tpu": is_tpu_backend(),
        "device_kind": None,
        "chip_version": None,
        "generation": None,
        "mxu_column_size": None,
        "vmem_mib": None,
        "hbm_gib": None,
        "jax_version": _pkg_version("jax"),
        "jaxlib_version": _pkg_version("jaxlib"),
        "libtpu_version": _pkg_version("libtpu"),
        "accelerator_type_env": os.environ.get("TPU_ACCELERATOR_TYPE") or None,
        "libtpu_init_args": os.environ.get("LIBTPU_INIT_ARGS", "").strip() or None,
    }
    if not info["is_tpu"]:
        return info
    try:
        info["device_kind"] = getattr(jax.devices()[0], "device_kind", None)
    except Exception:
        pass
    ti = tpu_info()
    if ti is not None:
        cv = getattr(ti, "chip_version", None)
        info["chip_version"] = getattr(cv, "value", str(cv)) if cv is not None else None
        info["generation"] = getattr(ti, "generation", None)
        info["mxu_column_size"] = getattr(ti, "mxu_column_size", None)
        vmem_b = getattr(ti, "vmem_capacity_bytes", None)
        if vmem_b:
            info["vmem_mib"] = round(float(vmem_b) / (1024.0 ** 2), 1)
        hbm_b = getattr(ti, "hbm_capacity_bytes", None)
        if hbm_b:
            info["hbm_gib"] = round(float(hbm_b) / (1024.0 ** 3), 2)
    return info


def is_tpu_v5p() -> bool:
    """Return True when running on Cloud TPU v5p (Megacore dual-TensorCore)."""
    if not is_tpu_backend():
        return False
    ti = tpu_info()
    if ti is not None:
        cv = getattr(ti, "chip_version", None)
        label = str(getattr(cv, "value", cv) or "").strip()
        if is_v5p_chip(label):
            return True
    try:
        dk = str(getattr(jax.devices()[0], "device_kind", "") or "").strip()
        if is_v5p_chip(dk):
            return True
    except Exception:
        pass
    return is_v5p_chip(pallas_tpu._device_identity())


def tpu_needs_prev_layernorm_barrier() -> bool:
    """Return True on TPU v5p Megacore where ``prev_*`` LayerNorm needs an input barrier.

    On libtpu 0.0.40..0.0.48.1 (TPU v5p Megacore), fusing recycle ``prev_pair``
    directly into ``prev_pair_norm`` triggers a fatal ``fusion_emitter.cc:431``
    ``MegacoreTransformWindow`` check failure. A zero-cost
    ``jax.lax.optimization_barrier`` on the input of ``prev_*`` recycling LayerNorms
    prevents the cross-recycle fusion without altering numerics or non-v5p graphs.
    """
    if not is_tpu_v5p():
        return False
    return not _env_disabled("FREEBINDCRAFT_TPU_V5P_PREV_LN_BARRIER")


def effective_tpu_hbm_gib() -> float:
    """Return usable per-device TPU HBM budget in GiB (0.0 if unknown)."""
    if not is_tpu_backend():
        return 0.0
    try:
        stats = jax.devices()[0].memory_stats() or {}
        b_lim = stats.get("bytes_limit")
        if b_lim and int(b_lim) > 0:
            return float(b_lim) / (1024.0 ** 3)
    except Exception:
        pass
    ti = tpu_info()
    if ti is not None:
        hbm_b = getattr(ti, "hbm_capacity_bytes", None)
        if hbm_b and int(hbm_b) > 0:
            est_gib = float(hbm_b) * 0.92 / (1024.0 ** 3)
            # On v5p Megacore, hbm_capacity_bytes reports per-core HBM (~47.96 GiB)
            # while each logical JAX device spans 2 TensorCores (~95.73 GiB).
            num_cores = getattr(ti, "num_cores", None)
            is_mc = bool(getattr(ti, "is_megacore", False))
            if (is_mc or (isinstance(num_cores, int) and num_cores >= 2) or is_tpu_v5p()) and est_gib < 64.0:
                est_gib *= float(num_cores if isinstance(num_cores, int) and num_cores >= 2 else 2)
            return est_gib
    return 0.0


def tpu_unchunked_max_len(*, validation_only: bool = False) -> int:
    """Return active TPU unchunked length ceiling for grad or forward-only validation."""
    if not is_tpu_backend():
        return 384
    if not _TPU_ACTIVE_FLASH:
        return 512 if validation_only else 384
    if validation_only and _TPU_VAL_UNCHUNKED_MAX_LEN is not None:
        return int(_TPU_VAL_UNCHUNKED_MAX_LEN)
    if _TPU_UNCHUNKED_MAX_LEN > 384:
        return int(_TPU_UNCHUNKED_MAX_LEN)
    return recommended_tpu_unchunked_max_len(
        effective_tpu_hbm_gib(),
        is_inference=validation_only,
        flash_attn=_TPU_ACTIVE_FLASH,
    )


def _tpu_tri_attn_impl_env() -> str:
    return os.environ.get("FREEBINDCRAFT_TPU_TRI_ATTN_IMPL", "auto").strip().lower() or "auto"


def tpu_tri_attn_available(plan=None, *, bias_dtype=None, require_all: bool = True) -> bool:
    """Return True if Pallas Mosaic TPU Flash Triangle Attention is present and qualified."""
    if _env_disabled("FREEBINDCRAFT_TPU_FAST_KERNELS") or _env_disabled("FREEBINDCRAFT_TPU_FLASH_ATTN"):
        return False
    if not is_tpu_backend():
        return False
    if _tpu_tri_attn_impl_env() in ("xla", "chunked", "stock"):
        return False
    if plan is not None:
        tb_dt = jnp.bfloat16 if bias_dtype is None else jnp.dtype(bias_dtype)
        return bool(pallas_tpu.qualify_tpu_tri_attn_for_plan(plan, bias_dtype=tb_dt))
    if not require_all:
        return bool(pallas_tpu.qualify_tpu_tri_attn(require_all=False))
    return bool(pallas_tpu.tpu_tri_attn_selftest_ok())


def _classify_tpu_attention_op(attn_module) -> str:
    parts: list[str] = []
    mod_name = str(getattr(attn_module, "name", "") or "")
    if mod_name:
        parts.append(mod_name)
    try:
        import haiku as hk

        cur = hk.experimental.current_name()
        if cur:
            parts.append(str(cur))
    except Exception:
        pass
    joined = "/".join(parts).lower()
    if "triangle_attention" in joined:
        return "triangle_attention"
    if "msa_row_attention" in joined:
        return "msa_row_attention"
    return "generic_attention"


def _bias_is_hard_mask(bias, op_kind: str, attn_module) -> bool:
    bias_dtype = getattr(bias, "dtype", None)
    if bias_dtype is not None and jnp.issubdtype(bias_dtype, jnp.bool_):
        return True
    if not isinstance(bias, jax.core.Tracer):
        try:
            return bool(jnp.all((bias == 0.0) | (bias <= -1e4)))
        except Exception:
            return False
    return op_kind in ("triangle_attention", "msa_row_attention") or bool(
        getattr(attn_module, "_tpu_hard_mask_bias", False)
    )


def _get_global_config(cfg):
    try:
        return cfg["model"]["global_config"]
    except Exception:
        try:
            return cfg.model.global_config
        except Exception:
            return None


def _stamp_tpu_global_config(
    cfg,
    *,
    subbatch_size,
    fbc_val_only: bool,
    remat_policy: str = "block",
    ariax_mosaic: bool = False,
) -> None:
    gc = _get_global_config(cfg)
    if gc is None:
        return
    pol = str(remat_policy or "block").strip().lower()
    extra_fields: tuple[tuple[str, object], ...] = (
        ("fbc_val_only", bool(fbc_val_only)),
        ("fbc_tpu_remat_policy", pol),
        *(
            (
                ("attention_backend", "pallas"),
                ("fast_kernels", True),
                ("validation_mode", bool(fbc_val_only)),
            )
            if ariax_mosaic
            else ()
        ),
    )
    if isinstance(gc, dict):
        gc["subbatch_size"] = subbatch_size
        for attr, val in extra_fields:
            gc[attr] = val
    else:
        gc.subbatch_size = subbatch_size
        for attr, val in extra_fields:
            try:
                setattr(gc, attr, val)
            except Exception:
                try:
                    with gc.unlocked():
                        setattr(gc, attr, val)
                except Exception:
                    pass


def _get_tpu_remat_policy_from_gc(gc) -> str:
    if gc is None:
        return "block"
    if isinstance(gc, dict):
        return str(gc.get("fbc_tpu_remat_policy", "block") or "block").strip().lower()
    try:
        return str(getattr(gc, "fbc_tpu_remat_policy", "block") or "block").strip().lower()
    except Exception:
        return "block"


def _is_val_only_global_config(gc) -> bool:
    if gc is None:
        return False
    if isinstance(gc, dict):
        return bool(gc.get("fbc_val_only", False))
    try:
        return bool(getattr(gc, "fbc_val_only", False))
    except Exception:
        return False


# ---------------------------------------------------------------------------
# 1. Persistent ABI-namespaced TPU XLA compilation cache
# ---------------------------------------------------------------------------


def _disable_jax_compilation_cache() -> None:
    try:
        from jax._src import compilation_cache as _cc

        _cc.reset_cache()
    except Exception:
        pass
    try:
        jax.config.update("jax_enable_compilation_cache", False)
    except Exception:
        pass


def enable_tpu_compilation_cache() -> str | None:
    """Enable JAX's persistent, TPU-ABI-namespaced XLA compilation cache.

    Supports both local directories and remote ``gs://`` URIs (emitting a clear
    warning if ``gs://`` is configured without ``etils``/``gcsfs``).
    """
    if _env_disabled("JAX_ENABLE_COMPILATION_CACHE"):
        return None
    if getattr(jax.config, "jax_enable_compilation_cache", True) is False:
        return None
    if _env_disabled("FREEBINDCRAFT_TPU_COMPILATION_CACHE"):
        _disable_jax_compilation_cache()
        return None

    has_filelock = importlib.util.find_spec("filelock") is not None
    worker_id = os.environ.get("BINDCRAFT_WORKER_ID", "").strip()
    if not has_filelock and worker_id and worker_id != "0":
        _disable_jax_compilation_cache()
        return None

    existing = (
        os.environ.get("JAX_COMPILATION_CACHE_DIR", "").strip()
        or str(getattr(jax.config, "jax_compilation_cache_dir", "") or "").strip()
    )
    if existing:
        cache_dir = existing
    else:
        xdg = os.environ.get("XDG_CACHE_HOME", "").strip()
        base = xdg if xdg else os.path.join(os.path.expanduser("~"), ".cache")
        accel = tpu_accelerator_name() or pallas_tpu._device_identity()
        accel_clean = re.sub(r"[^a-zA-Z0-9._-]+", "_", str(accel or "tpu")).strip("_") or "tpu"
        jaxlib_v = (_pkg_version("jaxlib") or "unknown").replace("/", "_")
        libtpu_v = (_pkg_version("libtpu") or "unknown").replace("/", "_")
        from . import ariax_formers_bridge

        afm_choice, _ = ariax_formers_bridge.resolve_tpu_kernel_backend()
        afm_suffix = (
            f"_{ariax_formers_bridge.ariax_formers_cache_tag(platform='tpu')}"
            if afm_choice == "ariax"
            else ""
        )
        cache_dir = os.path.join(
            base,
            "freebindcraft",
            "jax_xla_cache",
            f"tpu_{accel_clean}_jaxlib-{jaxlib_v}_libtpu-{libtpu_v}{afm_suffix}",
        )

    is_remote_uri = "://" in cache_dir
    if is_remote_uri and cache_dir.lower().startswith("gs://"):
        missing_gcs = [
            mod for mod in ("etils", "gcsfs") if importlib.util.find_spec(mod) is None
        ]
        if missing_gcs:
            warnings.warn(
                f"JAX_COMPILATION_CACHE_DIR={cache_dir!r} uses gs:// but missing "
                f"{', '.join(missing_gcs)}; remote XLA cache reads/writes may fail.",
                RuntimeWarning,
            )

    try:
        if not is_remote_uri:
            if existing:
                os.makedirs(cache_dir, exist_ok=True)
            else:
                _ensure_private_dir(os.path.dirname(os.path.dirname(cache_dir)))
                _ensure_private_dir(os.path.dirname(cache_dir))
                _ensure_private_dir(cache_dir)
            if not os.access(cache_dir, os.W_OK):
                return None
        try:
            from jax._src import compilation_cache as _cc

            _cc.reset_cache()
        except Exception:
            pass
        jax.config.update("jax_enable_compilation_cache", True)
        jax.config.update("jax_compilation_cache_dir", cache_dir)
        if not _env_disabled("FREEBINDCRAFT_TPU_CACHE_THRESHOLDS"):
            if not os.environ.get("JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS", "").strip():
                jax.config.update("jax_persistent_cache_min_compile_time_secs", 0)
            if not os.environ.get("JAX_PERSISTENT_CACHE_MIN_ENTRY_SIZE_BYTES", "").strip():
                jax.config.update("jax_persistent_cache_min_entry_size_bytes", -1)
        if not existing and has_filelock and "JAX_COMPILATION_CACHE_MAX_SIZE" not in os.environ:
            cur_max = getattr(jax.config, "jax_compilation_cache_max_size", -1)
            if cur_max == -1:
                jax.config.update("jax_compilation_cache_max_size", _DEFAULT_XLA_CACHE_MAX_BYTES)
        return cache_dir
    except Exception:
        return None


# ---------------------------------------------------------------------------
# 2. Mandatory v5p Megacore prev_* LayerNorm optimization barrier
# ---------------------------------------------------------------------------


def enable_tpu_prev_layernorm_barrier(*, force: bool = False) -> bool:
    """Patch ``common_modules.LayerNorm.__call__`` with ``v5p`` ``prev_*`` barrier.

    Prevents ``fusion_emitter.cc:431 MegacoreTransformWindow`` fatal crash on
    Cloud TPU v5p Megacore during recycled Evoformer compilation.
    """
    if not force and not tpu_needs_prev_layernorm_barrier():
        return False
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import common_modules

    cls = getattr(common_modules, "LayerNorm", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_tpu_prev_barrier_patched", False):
        return True

    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, "__wrapped__", orig_call)

    def _patched_tpu_ln_call(self, x):
        name = str(getattr(self, "name", "") or "").lower()
        if "prev" in name and tpu_needs_prev_layernorm_barrier():
            x = jax.lax.optimization_barrier(x)
        return orig_unbound(self, x)

    cls.__call__ = hk_module.wrap_method("__call__", _patched_tpu_ln_call, lambda c=cls: c)
    cls._fbc_tpu_prev_barrier_patched = True
    return True


# ---------------------------------------------------------------------------
# 3. Selective save_pallas remat policy (matches pallas_call directly)
# ---------------------------------------------------------------------------


def _tpu_save_pallas_policy(prim, *args, **params) -> bool:
    """Save forward triangle-attention ``pallas_call`` outputs directly on JAX 0.11.2."""
    _ = args
    if getattr(prim, "name", None) != "pallas_call":
        return False
    kname = str(params.get("name", ""))
    if "_bwd" in kname:
        return False
    if kname.startswith("fbc_tpu_tri_") and "_fwd" in kname:
        return True
    from . import ariax_formers_bridge

    return ariax_formers_bridge.tpu_save_pallas_matches_ariax(kname)


def enable_tpu_selective_remat() -> bool:
    """Patch ``haiku.remat`` and Evoformer tracing so ``save_pallas`` binds during JAX trace.

    Because ColabDesign's ``_get_model()`` returns lazy JIT callables, binding the
    remat policy inside ``EmbeddingsAndEvoformer.__call__`` (monomer & multimer)
    ensures ``hk.remat`` sees the active ``fbc_tpu_remat_policy`` at actual trace
    time across ``grad_fn``, ``af2_padding``, ``val_scan``, and ``lower().compile()``.
    """
    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules, modules_multimer

    if not getattr(hk.remat, "_fbc_tpu_remat_patched", False):
        orig_remat = hk.remat

        def _tpu_remat(fun, *, prevent_cse=True, policy=None, static_argnums=()):
            from . import ariax_formers_bridge

            if (
                policy is None
                and is_tpu_backend()
                and _TPU_REMAT_POLICY_CTX.get() == "save_pallas"
                and not ariax_formers_bridge.is_tpu_ariax_active()
            ):
                policy = _tpu_save_pallas_policy
            return orig_remat(
                fun,
                prevent_cse=prevent_cse,
                policy=policy,
                static_argnums=static_argnums,
            )

        _tpu_remat._fbc_tpu_remat_patched = True  # type: ignore[attr-defined]
        _tpu_remat._fbc_orig_remat = orig_remat  # type: ignore[attr-defined]
        hk.remat = _tpu_remat

    for mod in (modules, modules_multimer):
        cls = getattr(mod, "EmbeddingsAndEvoformer", None)
        if cls is None or getattr(cls, "_fbc_tpu_remat_scope_patched", False):
            continue
        orig_call = cls.__call__
        orig_unbound = getattr(orig_call, "__wrapped__", orig_call)

        def _make_scoped(orig_fn):
            def _scoped_evo_call(self, *args, **kwargs):
                gc_cur = getattr(self, "global_config", None)
                pol = _get_tpu_remat_policy_from_gc(gc_cur)
                role = "val" if _is_val_only_global_config(gc_cur) else "grad"
                from . import ariax_formers_bridge

                afm_scope = (
                    ariax_formers_bridge.tpu_ariax_runtime_policy_scope(role=role)
                    if is_tpu_backend()
                    else contextlib.nullcontext()
                )
                with afm_scope:
                    if pol == "save_pallas" and is_tpu_backend():
                        with tpu_remat_policy_context("save_pallas"):
                            return orig_fn(self, *args, **kwargs)
                    return orig_fn(self, *args, **kwargs)

            return _scoped_evo_call

        cls.__call__ = hk_module.wrap_method("__call__", _make_scoped(orig_unbound), lambda c=cls: c)
        cls._fbc_tpu_remat_scope_patched = True
    return True


# ---------------------------------------------------------------------------
# 4. Pallas Mosaic Flash Triangle Attention dispatch in ColabDesign Attention
# ---------------------------------------------------------------------------


def enable_tpu_flash_attention(*, require_tpu: bool = True) -> bool:
    """Route eligible AF2 ``modules.Attention.__call__`` calls to Pallas Mosaic TPU."""
    global _TPU_ACTIVE_FLASH
    if require_tpu and not is_tpu_backend():
        return False
    if _env_disabled("FREEBINDCRAFT_TPU_FLASH_ATTN"):
        return False
    if _tpu_tri_attn_impl_env() in ("xla", "chunked", "stock"):
        return False

    import haiku as hk
    from haiku._src import module as hk_module
    from colabdesign.af.alphafold.model import modules
    from colabdesign.af.alphafold.model.modules import glorot_uniform

    cls = getattr(modules, "Attention", None)
    if cls is None:
        return False
    if getattr(cls, "_fbc_tpu_attn_patched", False):
        return _TPU_ACTIVE_FLASH

    # Eager startup check (require_all=False: any passing mode keeps per-plan Pallas active)
    if require_tpu and not pallas_tpu.qualify_tpu_tri_attn(require_all=False):
        warnings.warn(
            "Pallas Mosaic TPU triangle attention qualification failed across all modes; "
            "falling back to stock XLA attention.",
            RuntimeWarning,
        )
        return False

    orig_call = cls.__call__
    orig_unbound = getattr(orig_call, "__wrapped__", orig_call)

    def _patched_tpu_attn_call(self, q_data, m_data, bias, nonbatched_bias=None):
        if not is_tpu_backend() or not (q_data is m_data and self.config.gating):
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)
        if q_data.ndim != 3 or q_data.dtype != jnp.bfloat16 or nonbatched_bias is None:
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)

        key_dim = self.config.get("key_dim", int(q_data.shape[-1]))
        value_dim = self.config.get("value_dim", int(m_data.shape[-1]))
        num_head = int(self.config.num_head)
        if key_dim % num_head != 0 or value_dim % num_head != 0:
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)
        kd, vd = key_dim // num_head, value_dim // num_head
        if kd != vd or kd not in (16, 32):
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)

        bsz, n_qo, c_in = int(q_data.shape[0]), int(q_data.shape[1]), int(q_data.shape[2])
        n_kv = int(m_data.shape[1])
        if (
            bsz < 16
            or n_qo != n_kv
            or n_qo < 16
            or bias.ndim != 4
            or bias.shape[1] != 1
            or bias.shape[2] != 1
            or bias.shape[3] != n_kv
            or (bias.shape[0] != bsz and bias.shape[0] != 1)
            or nonbatched_bias.ndim != 3
            or nonbatched_bias.shape != (num_head, n_qo, n_kv)
        ):
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)

        impl_env = _tpu_tri_attn_impl_env()
        if impl_env in ("xla", "chunked", "stock") or _env_disabled("FREEBINDCRAFT_TPU_FAST_KERNELS") or _env_disabled("FREEBINDCRAFT_TPU_FLASH_ATTN"):
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)

        role = "val" if _is_val_only_global_config(self.global_config) else "grad"
        override_mode = pallas_tpu._active_mode_override()
        role_policy_on = _env_enabled("FREEBINDCRAFT_TPU_ROLE_POLICY", default="1")
        if impl_env == "auto" and override_mode is None and role_policy_on:
            ti = tpu_info()
            chip_version = pallas_tpu._device_identity()
            mxu_size = getattr(ti, "mxu_column_size", None) if ti is not None else None
            route = recommended_tpu_attention_route(
                chip_kind=chip_version,
                mxu_column_size=mxu_size,
                role=role,
                seq_len=n_qo,
                heads=num_head,
                head_dim=kd,
            )
            if route in ("stock", "chunked", "xla"):
                return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)

        op_kind = _classify_tpu_attention_op(self)
        if not _bias_is_hard_mask(bias, op_kind, self):
            return orig_unbound(self, q_data, m_data, bias, nonbatched_bias=nonbatched_bias)

        override_impl = (
            pallas_tpu._MODE_TO_IMPL.get(override_mode, override_mode)
            if override_mode is not None
            else None
        )
        eff_impl = override_impl or impl_env
        bb = _parse_opt_int(None, "FREEBINDCRAFT_TPU_TRI_ATTN_BCHUNK_BLOCK_B", min_val=1)
        resolved_plan = pallas_tpu.select_tpu_tri_attn_plan(
            bsz,
            num_head,
            kd,
            n_qo,
            bias_dtype_bytes=int(jnp.dtype(nonbatched_bias.dtype).itemsize),
            impl=eff_impl,
            block_size=None,
            bchunk_block_b=bb,
        )
        plan_mode = str(resolved_plan["mode"])
        if plan_mode != "bchunk" and not tpu_tri_attn_available(resolved_plan, bias_dtype=nonbatched_bias.dtype):
            # Step down through bounded-HBM ladder (never cubic O(N^3) stock attention under unchunked ceilings).
            plan_mode = "bchunk"
            for cand_mode in pallas_tpu.tri_attn_fallback_ladder(str(resolved_plan["mode"])):
                cand_plan = pallas_tpu.select_tpu_tri_attn_plan(
                    bsz,
                    num_head,
                    kd,
                    n_qo,
                    bias_dtype_bytes=int(jnp.dtype(nonbatched_bias.dtype).itemsize),
                    impl=pallas_tpu._MODE_TO_IMPL.get(cand_mode, cand_mode),
                    bchunk_block_b=bb,
                )
                if cand_mode == "bchunk" or tpu_tri_attn_available(cand_plan, bias_dtype=nonbatched_bias.dtype):
                    resolved_plan = cand_plan
                    plan_mode = str(cand_plan["mode"])
                    break

        # Standard separate Q/K/V/Gate projections (NO QKVG fusion — regressed on TPU!)
        q_weights = hk.get_parameter("query_w", shape=(c_in, num_head, kd), dtype=q_data.dtype, init=glorot_uniform())
        k_weights = hk.get_parameter("key_w", shape=(c_in, num_head, kd), dtype=q_data.dtype, init=glorot_uniform())
        v_weights = hk.get_parameter("value_w", shape=(c_in, num_head, vd), dtype=q_data.dtype, init=glorot_uniform())
        gating_weights = hk.get_parameter(
            "gating_w", shape=(c_in, num_head, vd), dtype=q_data.dtype, init=hk.initializers.Constant(0.0)
        )
        gating_bias = hk.get_parameter(
            "gating_b", shape=(num_head, vd), dtype=q_data.dtype, init=hk.initializers.Constant(1.0)
        )

        q_raw = jnp.einsum("bqa,ahc->bqhc", q_data, q_weights)
        k_raw = jnp.einsum("bka,ahc->bkhc", m_data, k_weights)
        v_raw = jnp.einsum("bka,ahc->bkhc", m_data, v_weights)
        gate_pre = jnp.einsum("bqc,chv->bqhv", q_data, gating_weights) + gating_bias
        scale = float(kd) ** (-0.5)

        tri_mask = bias[:, 0, 0, :] if jnp.issubdtype(bias.dtype, jnp.bool_) else (bias[:, 0, 0, :] > -1e4)
        if tri_mask.shape[0] == 1 and bsz > 1:
            tri_mask = jnp.broadcast_to(tri_mask, (bsz, n_kv))

        block_size = int(resolved_plan["block_q"]) if plan_mode == "tiled_3pass" else None
        bchunk_block_b = int(resolved_plan["block_b"]) if plan_mode == "bchunk" else bb
        out = pallas_tpu.tpu_triangle_attention_bhds(
            jnp.transpose(q_raw, (0, 2, 3, 1)),
            jnp.transpose(k_raw, (0, 2, 3, 1)),
            jnp.transpose(v_raw, (0, 2, 3, 1)),
            nonbatched_bias,
            tri_mask,
            scale=scale,
            impl=str(plan_mode),
            block_size=block_size,
            bchunk_block_b=bchunk_block_b,
        )
        weighted_avg = jnp.transpose(out, (0, 3, 1, 2)) * jax.nn.sigmoid(gate_pre)

        init = hk.initializers.Constant(0.0) if self.global_config.zero_init else glorot_uniform()
        o_weights = hk.get_parameter(
            "output_w", shape=(num_head, vd, self.output_dim), dtype=q_data.dtype, init=init
        )
        o_bias = hk.get_parameter(
            "output_b", shape=(self.output_dim,), dtype=q_data.dtype, init=hk.initializers.Constant(0.0)
        )
        return jnp.einsum("bqhc,hco->bqo", weighted_avg, o_weights) + o_bias

    cls.__call__ = hk_module.wrap_method("__call__", _patched_tpu_attn_call, lambda c=cls: c)
    cls._fbc_tpu_attn_patched = True
    _TPU_ACTIVE_FLASH = True
    return True


# ---------------------------------------------------------------------------
# 5. HBM-tiered unchunked ColabDesign prep + selective remat scoping
# ---------------------------------------------------------------------------


def enable_tpu_unchunked_prep(
    max_len: int | None = None,
    *,
    val_max_len: int | None = None,
    require_tpu: bool = True,
) -> int:
    """Keep ColabDesign ``subbatch_size=None`` up to calibrated TPU HBM ceilings."""
    global _TPU_UNCHUNKED_MAX_LEN, _TPU_VAL_UNCHUNKED_MAX_LEN
    if require_tpu and not is_tpu_backend():
        return _TPU_UNCHUNKED_MAX_LEN

    from colabdesign.af import prep as af_prep

    cls = getattr(af_prep, "_af_prep", None)
    if cls is None:
        return 384
    if getattr(cls, "_fbc_tpu_unchunked_patched", False):
        return _TPU_UNCHUNKED_MAX_LEN

    hbm_gib = effective_tpu_hbm_gib() if (max_len is None or val_max_len is None) else 0.0
    grad_cap = (
        int(max_len)
        if max_len is not None
        else recommended_tpu_unchunked_max_len(hbm_gib, is_inference=False, flash_attn=_TPU_ACTIVE_FLASH)
    )
    val_cap = (
        int(val_max_len)
        if val_max_len is not None
        else recommended_tpu_unchunked_max_len(hbm_gib, is_inference=True, flash_attn=_TPU_ACTIVE_FLASH)
    )

    def _tpu_prep_model(self, **kwargs):
        validation_only = bool(kwargs.pop("validation_only", False))
        gc_cur = _get_global_config(self._cfg)
        is_bf16 = (
            bool(gc_cur.get("bfloat16", False))
            if isinstance(gc_cur, dict)
            else bool(getattr(gc_cur, "bfloat16", False))
        )
        use_flash_bf16 = _TPU_ACTIVE_FLASH and is_bf16
        total_len = int(sum(self._lengths))
        eff_grad_cap = grad_cap if use_flash_bf16 else min(grad_cap, 384)
        eff_val_cap = val_cap if use_flash_bf16 else min(val_cap, 512)

        if validation_only:
            grad_sb: int | None = None if total_len <= eff_val_cap else 4
            fwd_sb: int | None = grad_sb
        else:
            grad_sb = None if total_len <= eff_grad_cap else 4
            fwd_sb = None if total_len <= eff_val_cap else 4

        info = tpu_device_info()
        remat_pol = (
            "block"
            if (validation_only or not use_flash_bf16)
            else resolve_tpu_remat_policy(
                total_len,
                chip_version=info.get("chip_version") or info.get("device_kind"),
                mxu_column_size=info.get("mxu_column_size"),
                effective_hbm_gib=effective_tpu_hbm_gib(),
            )
        )

        needs_rebuild = (
            not hasattr(self, "_model")
            or self._cfg != self._model["runner"].config
            or getattr(self, "_fbc_tpu_subbatch_size", "unset") != grad_sb
            or getattr(self, "_fbc_tpu_fwd_subbatch_size", "unset") != fwd_sb
            or getattr(self, "_fbc_tpu_validation_only", "unset") != validation_only
            or getattr(self, "_fbc_tpu_remat_policy", "unset") != remat_pol
        )
        if needs_rebuild:
            from . import ariax_formers_bridge

            tpu_afm_on = ariax_formers_bridge.is_tpu_ariax_active()
            base_cfg = self._cfg
            cfg_grad = copy.deepcopy(base_cfg)
            _stamp_tpu_global_config(
                cfg_grad,
                subbatch_size=grad_sb,
                fbc_val_only=validation_only,
                remat_policy=remat_pol,
                ariax_mosaic=tpu_afm_on,
            )
            prepared = self._get_model(cfg_grad)
            if fwd_sb != grad_sb:
                cfg_fwd = copy.deepcopy(base_cfg)
                _stamp_tpu_global_config(
                    cfg_fwd,
                    subbatch_size=fwd_sb,
                    fbc_val_only=validation_only,
                    remat_policy="block",
                    ariax_mosaic=tpu_afm_on,
                )
                prepared_fwd = self._get_model(cfg_fwd)
                if "fn" in prepared_fwd:
                    prepared["fn"] = prepared_fwd["fn"]
                if "prev_fn" in prepared_fwd:
                    prepared["prev_fn"] = prepared_fwd["prev_fn"]
                if "runner" in prepared_fwd:
                    prepared["_fbc_fwd_runner"] = prepared_fwd["runner"]
            if "prev_fn" in prepared:
                prepared["_fbc_prev_fn_compiled"] = False
            prepared.pop("_fbc_fori_predict_cache", None)
            prepared.pop("_fbc_single_trunk_scan_cache", None)
            self._cfg = cfg_grad
            self._model = prepared
            self._fbc_tpu_subbatch_size = grad_sb
            self._fbc_tpu_fwd_subbatch_size = fwd_sb
            self._fbc_tpu_validation_only = validation_only
            self._fbc_tpu_remat_policy = remat_pol
        self._opt = af_prep.copy_dict(self.opt)
        self.restart(**kwargs)

    cls._prep_model = _tpu_prep_model
    cls._fbc_tpu_unchunked_patched = True
    _TPU_UNCHUNKED_MAX_LEN = grad_cap
    _TPU_VAL_UNCHUNKED_MAX_LEN = val_cap
    return grad_cap


# ---------------------------------------------------------------------------
# 6. Unified startup entrypoint
# ---------------------------------------------------------------------------


def enable_tpu_fast_kernels() -> dict:
    """Enable accelerated Cloud TPU AF2 kernels and safety barriers."""
    enabled: dict = {}
    if not is_tpu_backend():
        return enabled

    # Defensively unpatch any pre-existing ariax-formers colabdesign .pth hook
    # BEFORE applying FreeBindCraft's own TPU/graph patches so unpatch() never
    # clobbers patches layered on top of ColabDesignPlugin.
    from . import ariax_formers_bridge

    ariax_formers_bridge.unpatch_colabdesign_plugin_if_active()

    # Always configure persistent XLA disk cache BEFORE any qualification JITs
    cache_dir = enable_tpu_compilation_cache()
    if cache_dir:
        enabled["xla_cache"] = True

    # Mandatory v5p Megacore crash fix (always applied regardless of fast-kernel kill switch)
    if enable_tpu_prev_layernorm_barrier():
        enabled["v5p_prev_ln_barrier"] = True

    if _env_disabled("FREEBINDCRAFT_TPU_FAST_KERNELS"):
        from . import ariax_formers_bridge, val_scan

        ariax_formers_bridge.set_tpu_ariax_active(False, "fast_kernels_disabled")
        ariax_formers_bridge.unpatch_colabdesign_plugin_if_active()
        val_scan.set_val_single_trunk_scan_active(False)
        enable_tpu_unchunked_prep(max_len=384, val_max_len=512)
        return enabled

    if enable_tpu_selective_remat():
        enabled["selective_remat"] = os.environ.get("FREEBINDCRAFT_TPU_REMAT_POLICY", "auto").strip().lower() or "auto"

    # Keep pallas_tpu Flash Triangle Attention active as the seamless fallback underneath
    # ariax-formers Mosaic (handles shapes where FusedV2 declines, e.g. v6e N < 192).
    if enable_tpu_flash_attention():
        enabled["flash_attn"] = "pallas_tpu_tri_attn"

    from .af2_graph_patches import enable_af2_graph_patches

    graph_enabled = enable_af2_graph_patches(include_fast_opm=True)
    if graph_enabled:
        enabled.update(graph_enabled)

    # Layer ariax-formers Pallas Mosaic ops ON TOP of stock/pallas_tpu so eligible
    # shapes hit 3-stage TriMul, FusedV2 TriAttn, PairTransition, and OPM Mosaic
    # while ineligible shapes fall through cleanly without silent crashes.
    from . import ariax_formers_bridge

    tpu_chip = str(tpu_device_info().get("chip_version") or "").strip().lower() or None
    ariax_tpu = ariax_formers_bridge.activate_tpu_ariax_formers(chip_version=tpu_chip)
    if ariax_tpu.get("active"):
        enabled["ariax_formers_tpu"] = ariax_tpu.get("version") or True
        enabled["kernel_backend"] = "ariax"
        ops = ariax_tpu.get("ops") or ()
        if ops:
            enabled["ariax_tpu_ops"] = ",".join(str(op) for op in ops)
        enabled["flash_attn"] = "ariax_tpu_mosaic"

    max_len = enable_tpu_unchunked_prep()
    if max_len > 384:
        enabled["unchunked_prep"] = max_len

    from . import val_scan

    if val_scan.enable_val_single_trunk_scan(require_cuda=False):
        enabled["val_scan"] = True

    return enabled
