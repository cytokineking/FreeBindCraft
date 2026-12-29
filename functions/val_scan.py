# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Lane B1 validation recycle & single-trunk ``jax.lax.scan`` hooks.

Provides:
  1. Single-trunk ``jax.lax.scan`` validation split cleanly into:
     - ``trunk_fn``: runs ``jax.lax.scan`` over all ``R + 1`` recycle passes
       carrying exact ``(prev_pos, prev_msa_first_row, prev_pair[, prev_dgram])``
       dtypes, optional ``initial_atom_pos``, per-pass RNG key splits, and only
       compact final-pass trunk tensors (``ys=None`` — zero ``(R+1)`` stacking).
     - ``heads_fn``: runs ONCE post-scan on the final trunk output to evaluate
       confidence/distogram/PAE heads, ColabDesign losses/aux, and optional
       device-side ``pLDDT``/``i_pTM``/``ipSAE`` scalar reductions.
     Enabled **by default on CUDA** validation models (``fbc_val_only=True``,
     ``num_recycles >= 1``) when ``FREEBINDCRAFT_CUDA_FAST_KERNELS`` is not
     disabled; opt out via ``BINDCRAFT_VAL_SINGLE_TRUNK_SCAN=0|false|off`` or
     ``advanced_settings["val_single_trunk_scan"] = False``. Always off for
     ``grad_fn``/design models and CPU/Metal backends.
  2. Lowered-HLO / StableHLO structural verifier ``count_lowered_trunk_bodies``
     (and ``assert_single_lowered_trunk``) asserting exactly 1 48-block
     Evoformer trunk body exists in the lowered executable.
  3. Idempotent ``_single_prev`` and ``_recycle`` hooks preserving full dynamic
     lookup compatibility with ``colabdesign_utils`` monkeypatches and Phase 0's
     opt-in ``fori_loop`` / stock ``pyloop`` paths.

Zero heavy top-level imports (enforced by ``scripts/lint_repo.py``).
"""
from __future__ import annotations

from inspect import signature
import os
import re
import sys
from typing import Any, Mapping

_TRUE_ENV_VALUES = frozenset({"1", "true", "t", "yes", "y", "on"})
_FALSE_ENV_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})

CUDA_FAST_KERNELS_ENV = "FREEBINDCRAFT_CUDA_FAST_KERNELS"
VAL_SINGLE_TRUNK_SCAN_ENV = "BINDCRAFT_VAL_SINGLE_TRUNK_SCAN"
VAL_DEVICE_SCALARS_ENV = "BINDCRAFT_VAL_DEVICE_SCALARS"

_VAL_SINGLE_TRUNK_SCAN_ACTIVE: bool = False

_EVOFORMER_HLO_MARKERS = (
    "evoformer_iteration",
    "triangle_attention",
    "triangle_multiplication",
    "outer_product_mean",
    "fbc_evoformer_trunk",
)


def _resolve_cdu(cdu_mod):
    if cdu_mod is not None:
        return cdu_mod
    from . import colabdesign_utils
    return colabdesign_utils


def _is_cuda_backend() -> bool:
    try:
        from . import cuda_utils
        return bool(cuda_utils._is_cuda_backend())
    except Exception:
        return False


def _is_metal_backend() -> bool:
    jax_mod = sys.modules.get("jax")
    if jax_mod is None:
        return False
    try:
        return str(jax_mod.default_backend()).lower() == "metal"
    except Exception:
        return False


def _cuda_fast_kernels_disabled(*, environ: Mapping[str, str] | None = None) -> bool:
    env = os.environ if environ is None else environ
    raw = env.get(CUDA_FAST_KERNELS_ENV)
    if raw is None:
        return False
    return str(raw).strip().lower() in _FALSE_ENV_VALUES


def _extract_global_config(cfg):
    if cfg is None:
        return None
    if isinstance(cfg, Mapping):
        model_cfg = cfg.get("model")
        if isinstance(model_cfg, Mapping):
            return model_cfg.get("global_config")
        return getattr(model_cfg, "global_config", None) if model_cfg is not None else None
    model_cfg = getattr(cfg, "model", None)
    if model_cfg is None:
        return None
    if isinstance(model_cfg, Mapping):
        return model_cfg.get("global_config")
    return getattr(model_cfg, "global_config", None)


def _has_fbc_val_only_flag(gc) -> bool:
    if gc is None:
        return False
    if isinstance(gc, Mapping):
        return "fbc_val_only" in gc
    return hasattr(gc, "fbc_val_only")


def is_validation_only_model(model) -> bool:
    """Return True iff ``model`` is explicitly marked validation-only (``fbc_val_only=True``).

    Design models (``fbc_val_only=False`` or unset) ALWAYS return ``False``.
    """
    if model is None:
        return False
    if getattr(model, "_fbc_cuda_validation_only", None) is False:
        return False

    from . import af2_kernels_pallas

    model_dict = getattr(model, "_model", None)
    if isinstance(model_dict, Mapping):
        for runner_key in ("_fbc_fwd_runner", "runner"):
            runner = model_dict.get(runner_key)
            gc = _extract_global_config(getattr(runner, "config", None))
            if gc is not None and _has_fbc_val_only_flag(gc):
                return af2_kernels_pallas.is_validation_only_config(gc)

    gc = _extract_global_config(getattr(model, "_cfg", None))
    if gc is not None and _has_fbc_val_only_flag(gc):
        return af2_kernels_pallas.is_validation_only_config(gc)

    return bool(
        getattr(model, "_fbc_cuda_validation_only", False)
        or getattr(model, "_fbc_tpu_validation_only", False)
    )


def _resolve_active_runner(model_dict: Mapping[str, Any]):
    """Prefer Lane A4's forward-subbatch runner (``_fbc_fwd_runner``) when present."""
    for key in ("_fbc_fwd_runner", "runner"):
        runner = model_dict.get(key)
        if runner is not None and hasattr(runner, "config") and callable(getattr(runner, "apply", None)):
            return runner
    return None


def _parse_bool_toggle(
    env_var: str,
    setting_key: str,
    *,
    advanced_settings: Mapping[str, Any] | None = None,
    model=None,
    environ: Mapping[str, str] | None = None,
    default: bool = False,
) -> bool:
    """Resolve an explicit typed boolean toggle (env overrides settings overrides default)."""
    env = os.environ if environ is None else environ
    raw_env = env.get(env_var)
    if raw_env is not None and str(raw_env).strip() != "":
        norm = str(raw_env).strip().lower()
        if norm in _TRUE_ENV_VALUES:
            return True
        if norm in _FALSE_ENV_VALUES:
            return False
        raise ValueError(
            f"Invalid boolean value for {env_var}={raw_env!r}; expected one of "
            f"{sorted(_TRUE_ENV_VALUES | _FALSE_ENV_VALUES)}"
        )

    if advanced_settings is not None and setting_key in advanced_settings:
        val = advanced_settings[setting_key]
        if not isinstance(val, bool):
            raise TypeError(
                f"advanced_settings[{setting_key!r}] must be a bool, got {type(val).__name__}: {val!r}"
            )
        return val

    if model is not None:
        model_adv = getattr(model, "_fbc_advanced_settings", None)
        if isinstance(model_adv, Mapping) and setting_key in model_adv:
            val = model_adv[setting_key]
            if not isinstance(val, bool):
                raise TypeError(
                    f"model._fbc_advanced_settings[{setting_key!r}] must be a bool, got {type(val).__name__}"
                )
            return val
        model_args = getattr(model, "_args", None)
        if isinstance(model_args, Mapping) and setting_key in model_args:
            val = model_args[setting_key]
            if not isinstance(val, bool):
                raise TypeError(
                    f"model._args[{setting_key!r}] must be a bool, got {type(val).__name__}"
                )
            return val
        model_opt = getattr(model, "opt", None)
        if isinstance(model_opt, Mapping) and setting_key in model_opt:
            val = model_opt[setting_key]
            if not isinstance(val, bool):
                raise TypeError(
                    f"model.opt[{setting_key!r}] must be a bool, got {type(val).__name__}"
                )
            return val

    return bool(default)


def _is_tpu_backend() -> bool:
    try:
        import jax

        return str(jax.default_backend()).lower() == "tpu"
    except Exception:
        return False


def _tpu_fast_kernels_disabled(environ: Mapping[str, str] | None = None) -> bool:
    env = os.environ if environ is None else environ
    return str(env.get("FREEBINDCRAFT_TPU_FAST_KERNELS", "1")).strip().lower() in _FALSE_ENV_VALUES


def val_single_trunk_scan_enabled(
    advanced_settings: Mapping[str, Any] | None = None,
    *,
    model=None,
    environ: Mapping[str, str] | None = None,
    is_cuda: bool | None = None,
    is_tpu: bool | None = None,
) -> bool:
    """Return True when single-trunk ``jax.lax.scan`` validation is enabled.

    Enabled **by default on CUDA and Cloud TPU** when backend fast kernels are
    not disabled; opt out via ``BINDCRAFT_VAL_SINGLE_TRUNK_SCAN=0|false|off`` or
    ``advanced_settings["val_single_trunk_scan"] = False``. Always ``False`` on CPU/Metal.
    """
    # Validate explicit env/settings types eagerly even on non-CUDA/TPU hosts.
    cuda_active = _is_cuda_backend() if is_cuda is None else bool(is_cuda)
    tpu_active = (
        False
        if (is_cuda is True and is_tpu is None)
        else (_is_tpu_backend() if is_tpu is None else bool(is_tpu))
    )
    toggled = _parse_bool_toggle(
        VAL_SINGLE_TRUNK_SCAN_ENV,
        "val_single_trunk_scan",
        advanced_settings=advanced_settings,
        model=model,
        environ=environ,
        default=True,
    )
    if cuda_active:
        if _cuda_fast_kernels_disabled(environ=environ):
            return False
        return bool(toggled)
    if tpu_active:
        if _tpu_fast_kernels_disabled(environ=environ):
            return False
        return bool(toggled)
    return False


def val_device_scalars_enabled(
    advanced_settings: Mapping[str, Any] | None = None,
    *,
    model=None,
    environ: Mapping[str, str] | None = None,
) -> bool:
    """Return True when device-side ``pLDDT``/``i_pTM``/``ipSAE`` scalar reductions are enabled."""
    return _parse_bool_toggle(
        VAL_DEVICE_SCALARS_ENV,
        "val_device_scalars",
        advanced_settings=advanced_settings,
        model=model,
        environ=environ,
        default=False,
    )


def can_use_single_trunk_scan(
    model,
    backprop: bool,
    recycle_mode: str,
    num_recycles: int,
    *,
    advanced_settings: Mapping[str, Any] | None = None,
    cdu_mod=None,
    environ: Mapping[str, str] | None = None,
    is_cuda: bool | None = None,
) -> bool:
    """Return True when single-trunk ``jax.lax.scan`` validation should handle ``_recycle``.

    Enforces strict validation-only isolation:
      - Never runs on ``backprop=True`` / ``grad_fn`` or ``recycle_mode != "last"``.
      - Never runs for ``num_recycles <= 0`` (single pass or invalid negative counts).
      - Never runs on non-CUDA (Metal/CPU) or when ``FREEBINDCRAFT_CUDA_FAST_KERNELS=0``.
      - Never runs on design models (``fbc_val_only`` False/missing).
      - Never runs when internal AF2 ``model.num_recycle`` is non-zero, ``debug=True``,
        or pre/post/prev-mutating callbacks are registered.
    """
    if backprop or recycle_mode != "last":
        return False
    try:
        n_rec = int(num_recycles)
    except (TypeError, ValueError):
        return False
    if n_rec <= 0:
        return False
    # Keep single-trunk model scan strictly CUDA-only on Metal so it never
    # interferes with sequence-batched Metal validation (functions/metal_batched_val.py).
    if is_cuda is None and _is_metal_backend():
        return False
    if not val_single_trunk_scan_enabled(
        advanced_settings=advanced_settings,
        model=model,
        environ=environ,
        is_cuda=is_cuda,
    ):
        return False
    if not is_validation_only_model(model):
        return False
    model_dict = getattr(model, "_model", None)
    if not isinstance(model_dict, dict):
        return False
    has_split = callable(model_dict.get("trunk_step")) and callable(model_dict.get("heads_step"))
    runner = _resolve_active_runner(model_dict)
    has_runner = runner is not None
    if has_runner:
        internal_rec = getattr(getattr(getattr(runner, "config", None), "model", None), "num_recycle", 0)
        if internal_rec:
            return False
    has_fn = callable(model_dict.get("fn"))
    if not (has_split or has_runner or has_fn):
        return False
    args = getattr(model, "_args", None) or {}
    if args.get("debug", False):
        return False
    # Multimer trunk returns 3 prev keys (no prev_dgram) while _build_initial_recycle_state
    # seeds 4 keys when use_dgram=True; fall back cleanly before consuming any PRNG keys.
    if bool(args.get("use_multimer", False)) and bool(args.get("use_dgram", False)):
        return False
    callbacks = getattr(model, "_callbacks", None) or {}
    model_cbs = callbacks.get("model") or {}
    if model_cbs.get("pre") or model_cbs.get("post"):
        return False
    cdu = _resolve_cdu(cdu_mod)
    if not cdu._all_loss_callbacks_prev_readonly(model):
        return False
    return True


def _resolve_cuda_ln_policy(
    *,
    environ: Mapping[str, str] | None = None,
    is_cuda: bool | None = None,
    role: str = "val",
) -> tuple[str, str, tuple[object, ...] | None]:
    """Return ``(cuda_ln_mode, cuda_ln_scope, cuda_ln_tuning_sig)`` safely for cache and policy signatures."""
    eff_cuda = _is_cuda_backend() if is_cuda is None else bool(is_cuda)
    if not eff_cuda:
        return "stock", "off", None
    env = os.environ if environ is None else environ
    try:
        cuda_mod = sys.modules.get("functions.cuda_utils")
        if cuda_mod is None:
            from . import cuda_utils as cuda_mod
        if cuda_mod is not None:
            scope = cuda_mod.active_cuda_layernorm_scope(env=env)
            mode = cuda_mod.active_cuda_layernorm_mode(
                env=env, is_cuda=True, role=role
            )
            tuning_sig = None
            if mode == "pallas":
                ln_mod = sys.modules.get("functions.pallas_ln_cuda")
                if ln_mod is None:
                    from . import pallas_ln_cuda as ln_mod
                if ln_mod is not None:
                    tuning_sig = ln_mod.resolve_ln_policy_signature(env=env, is_cuda=True)
            return mode, scope, tuning_sig
    except Exception:
        pass
    return "stock", "off", None


def _resolve_cuda_transition_policy(
    *,
    environ: Mapping[str, str] | None = None,
    is_cuda: bool | None = None,
) -> tuple[object, ...]:
    """Return canonical hashable CUDA Transition policy tuple for cache/policy signatures."""
    eff_cuda = _is_cuda_backend() if is_cuda is None else bool(is_cuda)
    if not eff_cuda:
        return ("stock",)
    env = os.environ if environ is None else environ
    try:
        pt_mod = sys.modules.get("functions.pallas_transition_cuda")
        if pt_mod is None:
            from . import pallas_transition_cuda as pt_mod
        if pt_mod is not None:
            return pt_mod.resolve_transition_policy_signature(env=env, is_cuda=True)
    except Exception:
        pass
    return ("stock",)


def _resolve_tpu_policy_sig_tokens(
    *,
    environ: Mapping[str, str] | None = None,
) -> tuple[str, str]:
    """Return canonical TPU attention/remat policy tokens for compile signatures."""
    env = os.environ if environ is None else environ
    tpu_attn = (
        "off"
        if (
            _tpu_fast_kernels_disabled(environ=env)
            or str(env.get("FREEBINDCRAFT_TPU_FLASH_ATTN", "1")).strip().lower() in _FALSE_ENV_VALUES
        )
        else str(env.get("FREEBINDCRAFT_TPU_TRI_ATTN_IMPL", "auto")).strip().lower()
    )
    tpu_remat = str(env.get("FREEBINDCRAFT_TPU_REMAT_POLICY", "auto")).strip().lower()
    return f"tpu_attn:{tpu_attn}", f"tpu_remat:{tpu_remat}"


def _cuda_ln_val_ctx(active: bool):
    """Return ``cuda_utils.cuda_layernorm_val_context(active)`` or a zero-overhead nullcontext."""
    from contextlib import nullcontext

    cuda_mod = sys.modules.get("functions.cuda_utils")
    if cuda_mod is None:
        if not active or not _is_cuda_backend():
            return nullcontext()
        try:
            from . import cuda_utils as cuda_mod
        except Exception:
            return nullcontext()
    ctx_fn = getattr(cuda_mod, "cuda_layernorm_val_context", None)
    return ctx_fn(bool(active)) if callable(ctx_fn) else nullcontext()


def resolve_validation_static_no_dropout(
    model,
    inputs: Mapping[str, Any] | None = None,
    *,
    environ: Mapping[str, str] | None = None,
    allow_missing_opt: bool = False,
) -> bool:
    """Return True iff validation-only ``model`` should specialize ``use_dropout=False`` statically.

    Design models (``fbc_val_only=False`` or unset) ALWAYS return ``False`` so Stage 1-4
    transitions (``dropout: True -> False``) reuse their compiled executable with zero recompiles.
    Fails closed when ``model`` registers ``model.pre`` callbacks (which may mutate
    ``use_dropout``/``opt['dropout']``) or when ``opt['dropout']`` is absent (unless
    ``allow_missing_opt=True`` is explicitly set by a normalized precompile path).
    """
    if not is_validation_only_model(model):
        return False
    callbacks = getattr(model, "_callbacks", None) or {}
    model_cbs = callbacks.get("model") if isinstance(callbacks, Mapping) else None
    if isinstance(model_cbs, Mapping) and model_cbs.get("pre"):
        return False
    from . import af2_graph_patches

    if not af2_graph_patches.is_dead_dropout_skip_active():
        return False
    if environ is not None:
        if str(environ.get("FREEBINDCRAFT_AF2_GRAPH_PATCHES", "1")).strip().lower() in _FALSE_ENV_VALUES:
            return False
        if not af2_graph_patches.skip_dead_dropout_enabled(environ=environ):
            return False
    if inputs is not None:
        opt = inputs.get("opt") if isinstance(inputs, Mapping) else None
        if not isinstance(opt, Mapping) or "dropout" not in opt:
            return False
        val = opt["dropout"]
        jax_mod = sys.modules.get("jax")
        if jax_mod is not None and isinstance(val, jax_mod.core.Tracer):
            return False
        return not bool(val)
    model_opt = getattr(model, "opt", None)
    if isinstance(model_opt, Mapping) and "dropout" in model_opt:
        val = model_opt["dropout"]
        jax_mod = sys.modules.get("jax")
        if jax_mod is not None and isinstance(val, jax_mod.core.Tracer):
            return False
        return not bool(val)
    return bool(allow_missing_opt)


def _resolve_cuda_tri_attn_policy_sig(
    *,
    environ: Mapping[str, str] | None = None,
    is_cuda: bool,
) -> tuple[str, int, str | int]:
    """Return canonical TriAttn policy signature without importing JAX/CUDA runtime."""
    from . import cuda_triattn_sm90

    return cuda_triattn_sm90.resolve_tri_attn_policy_signature(
        is_cuda=bool(is_cuda), environ=environ
    )


def _resolve_cuda_remat_policy_sig(
    *,
    environ: Mapping[str, str] | None = None,
    is_cuda: bool,
    validation_mode: bool = False,
) -> tuple[str, int | None]:
    """Return canonical Evoformer remat policy signature without importing JAX/Haiku."""
    from . import af2_remat_policy

    return af2_remat_policy.resolve_remat_policy_signature(
        is_cuda=bool(is_cuda),
        validation_mode=bool(validation_mode),
        environ=environ,
    )


def _metal_fast_kernels_disabled(*, environ: Mapping[str, str] | None = None) -> bool:
    env = os.environ if environ is None else environ
    raw = env.get("FREEBINDCRAFT_METAL_FAST_KERNELS")
    if raw is None:
        return False
    return str(raw).strip().lower() in _FALSE_ENV_VALUES


def _resolve_graph_pruning_and_metal_policy_tokens(
    *,
    environ: Mapping[str, str],
    is_cuda: bool,
    is_tpu: bool,
    is_metal: bool,
) -> tuple[object, ...]:
    """Capture shared 6f91e3c AF2 graph-pruning and Metal fbc7 kernel policy knobs."""
    no_fk = str(environ.get("FREEBINDCRAFT_NO_FAST_KERNELS", "")).strip().lower() in _TRUE_ENV_VALUES
    gp_on = (
        str(environ.get("FREEBINDCRAFT_AF2_GRAPH_PATCHES", "1")).strip().lower() not in _FALSE_ENV_VALUES
        and not no_fk
        and not (is_cuda and _cuda_fast_kernels_disabled(environ=environ))
        and not (is_tpu and _tpu_fast_kernels_disabled(environ=environ))
        and not (is_metal and _metal_fast_kernels_disabled(environ=environ))
    )
    msacol = gp_on and str(environ.get("FREEBINDCRAFT_MSACOL_NSEQ1_COLLAPSE", "1")).strip().lower() not in _FALSE_ENV_VALUES
    dead_prng = gp_on and str(environ.get("FREEBINDCRAFT_SKIP_DEAD_PRNG", "1")).strip().lower() not in _FALSE_ENV_VALUES
    tmpl_skip = gp_on and str(environ.get("FREEBINDCRAFT_TEMPLATE_ZERO_SKIP", "1")).strip().lower() not in _FALSE_ENV_VALUES
    if not is_metal:
        return (msacol, dead_prng, tmpl_skip, None)
    metal_fk = (not no_fk) and (not _metal_fast_kernels_disabled(environ=environ))
    sm_hoist = gp_on and str(environ.get("FREEBINDCRAFT_SM_HOIST_IPA_BIAS", "1")).strip().lower() not in _FALSE_ENV_VALUES
    sm_sc = gp_on and str(environ.get("FREEBINDCRAFT_SM_FINAL_ITER_SC", "1")).strip().lower() not in _FALSE_ENV_VALUES
    trimul_ln = metal_fk and str(environ.get("FREEBINDCRAFT_METAL_TRIMUL_FUSED_LN", "1")).strip().lower() not in _FALSE_ENV_VALUES
    pair_nax = metal_fk and str(environ.get("FREEBINDCRAFT_METAL_PAIR_TRANS_NAX", "1")).strip().lower() not in _FALSE_ENV_VALUES
    evo_post = (
        "off"
        if (not metal_fk or str(environ.get("FREEBINDCRAFT_METAL_EVO_POST_OP", "auto")).strip().lower() in _FALSE_ENV_VALUES)
        else (str(environ.get("FREEBINDCRAFT_METAL_EVO_POST_OP", "auto")).strip().lower() or "auto")
    )
    return (msacol, dead_prng, tmpl_skip, (metal_fk, sm_hoist, sm_sc, trimul_ln, pair_nax, evo_post))


def resolve_validation_policy_signature(
    advanced_settings: Mapping[str, Any] | None = None,
    *,
    backend: str | None = None,
    environ: Mapping[str, str] | None = None,
) -> tuple[object, ...]:
    """Return canonical validation-policy tuple for resident models and disk shape keys."""
    from . import af2_kernels_pallas

    env = os.environ if environ is None else environ
    is_cuda = (
        str(backend).lower() in ("gpu", "cuda")
        if backend is not None
        else _is_cuda_backend()
    )
    is_tpu = (
        str(backend).lower() == "tpu"
        if backend is not None
        else _is_tpu_backend()
    )
    is_metal = (
        str(backend).lower() == "metal"
        if backend is not None
        else _is_metal_backend()
    )
    use_scan = val_single_trunk_scan_enabled(
        advanced_settings=advanced_settings, environ=env, is_cuda=is_cuda, is_tpu=is_tpu
    )
    use_scalars = val_device_scalars_enabled(
        advanced_settings=advanced_settings, environ=env
    )
    val_tm = af2_kernels_pallas.active_validation_tri_mul_backend()
    val_tm_min_n = af2_kernels_pallas._val_trimul_min_n(environ=env)
    val_strict = af2_kernels_pallas.active_validation_strict_backend(environ=env)
    skip_dead_dropout = (
        str(env.get("FREEBINDCRAFT_AF2_GRAPH_PATCHES", "1")).strip().lower() not in _FALSE_ENV_VALUES
        and str(env.get("FREEBINDCRAFT_SKIP_DEAD_DROPOUT", "1")).strip().lower() not in _FALSE_ENV_VALUES
        and not (is_cuda and _cuda_fast_kernels_disabled(environ=env))
        and not (is_tpu and _tpu_fast_kernels_disabled(environ=env))
    )
    sm_opt = (
        str(env.get("FREEBINDCRAFT_AF2_GRAPH_PATCHES", "1")).strip().lower() not in _FALSE_ENV_VALUES
        and str(env.get("FREEBINDCRAFT_AF2_SM_OPT", "1")).strip().lower() not in _FALSE_ENV_VALUES
        and not (is_cuda and _cuda_fast_kernels_disabled(environ=env))
        and not (is_tpu and _tpu_fast_kernels_disabled(environ=env))
    )
    sm_final_sc = str(env.get("FREEBINDCRAFT_AF2_SM_FINAL_ONLY_SC", "auto")).strip().lower() or "auto"
    raw_tm_pb = str(env.get("FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS", "1")).strip().lower()
    trimul_post_bias = (
        "off"
        if (
            not is_cuda
            or _cuda_fast_kernels_disabled(environ=env)
            or str(env.get("FREEBINDCRAFT_CUDA_TRI_MUL", "1")).strip().lower() in _FALSE_ENV_VALUES
            or raw_tm_pb in _FALSE_ENV_VALUES
        )
        else ("all" if raw_tm_pb in ("all", "force", "grad") else "val_aligned8")
    )
    tri_attn_sig = _resolve_cuda_tri_attn_policy_sig(environ=env, is_cuda=is_cuda)
    if is_tpu:
        cuda_ln_mode, cuda_ln_scope = _resolve_tpu_policy_sig_tokens(environ=env)
        cuda_ln_tuning = None
    else:
        cuda_ln_mode, cuda_ln_scope, cuda_ln_tuning = _resolve_cuda_ln_policy(
            environ=env, is_cuda=is_cuda, role="val"
        )
    cuda_trans_policy = _resolve_cuda_transition_policy(
        environ=env, is_cuda=is_cuda
    )
    from . import af2_weights_bf16

    bf16_weights = bool(
        af2_weights_bf16.bf16_weights_enabled(env=env, is_cuda=is_cuda)
    )
    gp_metal_tokens = _resolve_graph_pruning_and_metal_policy_tokens(
        environ=env, is_cuda=is_cuda, is_tpu=is_tpu, is_metal=is_metal
    )
    from . import ariax_formers_bridge

    ariax_token = ariax_formers_bridge.resolve_policy_signature_token(
        is_cuda=is_cuda, is_tpu=is_tpu, is_metal=is_metal, environ=env
    )
    return (
        use_scan,
        use_scalars,
        val_tm,
        val_tm_min_n,
        val_strict,
        skip_dead_dropout,
        sm_opt,
        sm_final_sc,
        trimul_post_bias,
        cuda_ln_tuning,
        cuda_trans_policy,
        tri_attn_sig,
        bf16_weights,
        gp_metal_tokens,
        cuda_ln_mode,
        cuda_ln_scope,
        ariax_token,
    )


# Canonical length & index of `val_tm` inside `resolve_validation_policy_signature()`.
# Shared with `runtime_lifecycle._recompute_shape_key_after_val_cueq_fallback()` so
# adding fields to the signature can never silently shift the fallback mutation offset.
VAL_POLICY_SIG_LEN: int = 17
VAL_POLICY_SIG_VAL_TM_IDX: int = 2


def resolve_design_graph_policy_signature(
    *,
    backend: str | None = None,
    environ: Mapping[str, str] | None = None,
) -> tuple[object, ...]:
    """Return canonical design graph-policy tuple for resident models and compile keys.

    Ensures resident ``TrajectoryDesignRuntime`` models and disk/compile keys invalidate
    immediately whenever A1 (dead-dropout skip), 1A (StructureModule IPA/sidechain opt),
    A2 (tri-mul post-bias), CUDA Pallas LayerNorm scope/tuning knobs, CUDA fused
    Transition, SM90 TriAttn backend/min-len/chunk_b knobs, Evoformer remat policies,
    shared AF2 graph-pruning toggles, or Metal fbc7 kernel toggles change.
    """
    env = os.environ if environ is None else environ
    is_cuda = (
        str(backend).lower() in ("gpu", "cuda")
        if backend is not None
        else _is_cuda_backend()
    )
    is_tpu = (
        str(backend).lower() == "tpu"
        if backend is not None
        else _is_tpu_backend()
    )
    is_metal = (
        str(backend).lower() == "metal"
        if backend is not None
        else _is_metal_backend()
    )
    a1_env = (
        str(env.get("FREEBINDCRAFT_AF2_GRAPH_PATCHES", "1")).strip().lower() not in _FALSE_ENV_VALUES
        and str(env.get("FREEBINDCRAFT_SKIP_DEAD_DROPOUT", "1")).strip().lower() not in _FALSE_ENV_VALUES
        and not (is_cuda and _cuda_fast_kernels_disabled(environ=env))
        and not (is_tpu and _tpu_fast_kernels_disabled(environ=env))
    )
    sm_opt_env = (
        str(env.get("FREEBINDCRAFT_AF2_GRAPH_PATCHES", "1")).strip().lower() not in _FALSE_ENV_VALUES
        and str(env.get("FREEBINDCRAFT_AF2_SM_OPT", "1")).strip().lower() not in _FALSE_ENV_VALUES
        and not (is_cuda and _cuda_fast_kernels_disabled(environ=env))
        and not (is_tpu and _tpu_fast_kernels_disabled(environ=env))
    )
    a1_active = False
    sm_opt_active = False
    try:
        gp_mod = sys.modules.get("functions.af2_graph_patches")
        if gp_mod is None:
            from . import af2_graph_patches as gp_mod
        a1_active = (
            bool(gp_mod.is_dead_dropout_skip_active())
            if environ is None
            else bool(getattr(gp_mod, "_SKIP_DEAD_DROPOUT_ENABLED", False) and a1_env)
        )
        sm_opt_active = (
            bool(gp_mod.is_af2_sm_opt_active())
            if environ is None
            else bool(getattr(gp_mod, "_AF2_SM_OPT_ENABLED", False) and sm_opt_env)
        )
    except Exception:
        a1_active = False
        sm_opt_active = False
    raw_tm_pb = str(env.get("FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS", "1")).strip().lower()
    a2_post_bias = (
        "off"
        if (
            not is_cuda
            or _cuda_fast_kernels_disabled(environ=env)
            or str(env.get("FREEBINDCRAFT_CUDA_TRI_MUL", "1")).strip().lower() in _FALSE_ENV_VALUES
            or raw_tm_pb in _FALSE_ENV_VALUES
        )
        else ("all" if raw_tm_pb in ("all", "force", "grad") else "val_aligned8")
    )
    tri_attn_sig = _resolve_cuda_tri_attn_policy_sig(environ=env, is_cuda=is_cuda)
    remat_sig = _resolve_cuda_remat_policy_sig(
        environ=env, is_cuda=is_cuda, validation_mode=False
    )
    if is_tpu:
        cuda_ln_mode, cuda_ln_scope = _resolve_tpu_policy_sig_tokens(environ=env)
        cuda_ln_tuning = None
    else:
        cuda_ln_mode, cuda_ln_scope, cuda_ln_tuning = _resolve_cuda_ln_policy(
            environ=env, is_cuda=is_cuda, role="design"
        )
    cuda_trans_policy = _resolve_cuda_transition_policy(
        environ=env, is_cuda=is_cuda
    )
    from . import af2_weights_bf16

    bf16_weights = bool(
        af2_weights_bf16.bf16_weights_enabled(env=env, is_cuda=is_cuda)
    )
    sm_final_sc = str(env.get("FREEBINDCRAFT_AF2_SM_FINAL_ONLY_SC", "auto")).strip().lower() or "auto"
    gp_metal_tokens = _resolve_graph_pruning_and_metal_policy_tokens(
        environ=env, is_cuda=is_cuda, is_tpu=is_tpu, is_metal=is_metal
    )
    from . import ariax_formers_bridge

    ariax_token = ariax_formers_bridge.resolve_policy_signature_token(
        is_cuda=is_cuda, is_tpu=is_tpu, is_metal=is_metal, environ=env
    )
    return (
        a1_env,
        a1_active,
        sm_opt_env,
        sm_opt_active,
        sm_final_sc,
        a2_post_bias,
        cuda_ln_tuning,
        cuda_trans_policy,
        tri_attn_sig,
        remat_sig,
        bf16_weights,
        gp_metal_tokens,
        cuda_ln_mode,
        cuda_ln_scope,
        ariax_token,
    )


def is_val_single_trunk_scan_active() -> bool:
    """Return True when ``enable_val_single_trunk_scan()`` has activated CUDA validation scan."""
    return _VAL_SINGLE_TRUNK_SCAN_ACTIVE


def set_val_single_trunk_scan_active(active: bool) -> None:
    """Explicitly set the active telemetry flag for ``val_scan`` (used on kill-switch disable/reset)."""
    global _VAL_SINGLE_TRUNK_SCAN_ACTIVE
    _VAL_SINGLE_TRUNK_SCAN_ACTIVE = bool(active)


def enable_val_single_trunk_scan(
    *,
    require_cuda: bool = True,
    cdu_mod=None,
    environ: Mapping[str, str] | None = None,
) -> bool:
    """Enable single-trunk ``jax.lax.scan`` validation hooks idempotently on CUDA.

    Returns ``False`` (and clears active state) when disabled via
    ``BINDCRAFT_VAL_SINGLE_TRUNK_SCAN=0`` or ``FREEBINDCRAFT_CUDA_FAST_KERNELS=0``,
    or when ``require_cuda=True`` on a non-CUDA (CPU/Metal) backend.
    """
    global _VAL_SINGLE_TRUNK_SCAN_ACTIVE

    cuda_active = _is_cuda_backend()
    tpu_active = _is_tpu_backend()
    if require_cuda and not cuda_active:
        _VAL_SINGLE_TRUNK_SCAN_ACTIVE = False
        return False

    if not val_single_trunk_scan_enabled(
        environ=environ,
        is_cuda=False if tpu_active else (cuda_active if require_cuda else True),
        is_tpu=tpu_active,
    ):
        _VAL_SINGLE_TRUNK_SCAN_ACTIVE = False
        return False

    install_validation_recycle_hooks(cdu_mod=cdu_mod)
    _VAL_SINGLE_TRUNK_SCAN_ACTIVE = True
    return True


def snapshot_val_scan_state() -> dict[str, Any]:
    """Capture ``val_scan`` global state and ``_af_design`` hooks for clean test restoration."""
    snap: dict[str, Any] = {"active": _VAL_SINGLE_TRUNK_SCAN_ACTIVE, "has_af_design": False}
    cdu = sys.modules.get("functions.colabdesign_utils")
    if cdu is not None and hasattr(cdu, "_RUNTIME_OPTS_INSTALLED"):
        snap["has_cdu_runtime_opts"] = True
        snap["cdu_runtime_opts_installed"] = bool(cdu._RUNTIME_OPTS_INSTALLED)
    try:
        from colabdesign.af import design as af_design

        snap["has_af_design"] = True
        snap["recycle"] = af_design._af_design._recycle
        snap["single_prev"] = getattr(af_design._af_design, "_single_prev", None)
    except Exception:
        pass
    return snap


def restore_val_scan_state(snap: Mapping[str, Any]) -> None:
    """Restore ``val_scan`` global state and ``_af_design`` hooks captured by ``snapshot_val_scan_state``."""
    global _VAL_SINGLE_TRUNK_SCAN_ACTIVE

    _VAL_SINGLE_TRUNK_SCAN_ACTIVE = bool(snap.get("active", False))
    if snap.get("has_cdu_runtime_opts"):
        cdu = sys.modules.get("functions.colabdesign_utils")
        if cdu is not None and hasattr(cdu, "_RUNTIME_OPTS_INSTALLED"):
            cdu._RUNTIME_OPTS_INSTALLED = bool(snap["cdu_runtime_opts_installed"])
    if snap.get("has_af_design"):
        from colabdesign.af import design as af_design

        af_design._af_design._recycle = snap["recycle"]
        if snap.get("single_prev") is None:
            if hasattr(af_design._af_design, "_single_prev"):
                delattr(af_design._af_design, "_single_prev")
        else:
            af_design._af_design._single_prev = snap["single_prev"]


def configure_validation_scan(model, advanced_settings: Mapping[str, Any] | None = None) -> dict[str, bool]:
    """Attach typed ``advanced_settings`` validation scan toggles onto ``model``."""
    if advanced_settings is not None and model is not None:
        model._fbc_advanced_settings = dict(advanced_settings)
    return {
        "val_single_trunk_scan": val_single_trunk_scan_enabled(
            advanced_settings=advanced_settings, model=model
        ),
        "val_device_scalars": val_device_scalars_enabled(
            advanced_settings=advanced_settings, model=model
        ),
    }


def compute_device_ipsae(
    pae_matrix,
    target_len: int | None = None,
    binder_len: int | None = None,
    pae_cutoff: float = 10.0,
    *,
    seq_mask=None,
    binder_mask=None,
) -> dict[str, Any]:
    """Pure-JAX device-side ``ipSAE_d0res`` reduction matching ``functions/ipsae_utils.py``."""
    import jax.numpy as jnp

    pae = jnp.asarray(pae_matrix, dtype=jnp.float32)
    cutoff = jnp.asarray(pae_cutoff, dtype=jnp.float32)

    if seq_mask is not None and binder_mask is not None:
        if pae.ndim != 2 or int(pae.shape[0]) != int(pae.shape[1]):
            raise ValueError(f"PAE matrix must be square 2D, got {pae.shape}")
        s_mask = jnp.asarray(seq_mask, dtype=jnp.float32) > jnp.float32(0.0)
        b_mask = (jnp.asarray(binder_mask, dtype=jnp.float32) > jnp.float32(0.0)) & s_mask
        t_mask = s_mask & (~b_mask)

        def _direction_max_masked(row_m, col_m):
            pair_m = row_m[:, None] & col_m[None, :]
            valid = pair_m & (pae < cutoff)
            safe_pae = jnp.where(valid, pae, jnp.float32(0.0))
            n0res = jnp.sum(valid, axis=1).astype(jnp.float32)
            l_eff = jnp.maximum(jnp.float32(27.0), n0res)
            d0res = jnp.maximum(
                jnp.float32(1.0),
                jnp.float32(1.24) * jnp.power(l_eff - jnp.float32(15.0), jnp.float32(1.0 / 3.0)) - jnp.float32(1.8),
            )
            ptm_vals = jnp.float32(1.0) / (jnp.float32(1.0) + jnp.square(safe_pae / d0res[:, None]))
            row_sum = jnp.sum(jnp.where(valid, ptm_vals, jnp.float32(0.0)), axis=1)
            row_mean = jnp.where(
                row_m & (n0res > jnp.float32(0.0)),
                row_sum / jnp.maximum(n0res, jnp.float32(1.0)),
                jnp.float32(0.0),
            )
            return jnp.max(row_mean), valid

        ipsae_binder, valid_bt = _direction_max_masked(b_mask, t_mask)
        ipsae_target, _ = _direction_max_masked(t_mask, b_mask)
        ipsae = jnp.maximum(ipsae_binder, ipsae_target)
        n0dom = (
            jnp.sum(jnp.any(valid_bt, axis=1)).astype(jnp.int32)
            + jnp.sum(jnp.any(valid_bt, axis=0)).astype(jnp.int32)
        )
        return {
            "ipSAE": ipsae,
            "ipSAE_binder": ipsae_binder,
            "ipSAE_target": ipsae_target,
            "n0dom": n0dom,
        }

    t_len = int(target_len)
    b_len = int(binder_len)
    total_len = t_len + b_len
    if pae.ndim != 2 or int(pae.shape[0]) != total_len or int(pae.shape[1]) != total_len:
        raise ValueError(
            f"PAE matrix shape {pae.shape} does not match target_len ({t_len}) + binder_len ({b_len}) = {total_len}"
        )

    def _direction_max(sub_pae):
        if int(sub_pae.shape[0]) == 0 or int(sub_pae.shape[1]) == 0:
            return jnp.float32(0.0), jnp.zeros(sub_pae.shape, dtype=jnp.bool_)
        valid = sub_pae < cutoff
        safe_pae = jnp.where(valid, sub_pae, jnp.float32(0.0))
        n0res = jnp.sum(valid, axis=1).astype(jnp.float32)
        l_eff = jnp.maximum(jnp.float32(27.0), n0res)
        d0res = jnp.maximum(
            jnp.float32(1.0),
            jnp.float32(1.24) * jnp.power(l_eff - jnp.float32(15.0), jnp.float32(1.0 / 3.0)) - jnp.float32(1.8),
        )
        ptm_vals = jnp.float32(1.0) / (jnp.float32(1.0) + jnp.square(safe_pae / d0res[:, None]))
        row_sum = jnp.sum(jnp.where(valid, ptm_vals, jnp.float32(0.0)), axis=1)
        row_mean = jnp.where(n0res > jnp.float32(0.0), row_sum / jnp.maximum(n0res, jnp.float32(1.0)), jnp.float32(0.0))
        return jnp.max(row_mean), valid

    sub_bt = pae[t_len:total_len, :t_len]
    sub_tb = pae[:t_len, t_len:total_len]
    ipsae_binder, valid_bt = _direction_max(sub_bt)
    ipsae_target, _ = _direction_max(sub_tb)
    ipsae = jnp.maximum(ipsae_binder, ipsae_target)
    n0dom = (
        jnp.sum(jnp.any(valid_bt, axis=1)).astype(jnp.int32)
        + jnp.sum(jnp.any(valid_bt, axis=0)).astype(jnp.int32)
    )
    return {
        "ipSAE": ipsae,
        "ipSAE_binder": ipsae_binder,
        "ipSAE_target": ipsae_target,
        "n0dom": n0dom,
    }


def compute_device_confidence_scalars(
    aux: Mapping[str, Any],
    *,
    target_len: int | None = None,
    binder_len: int | None = None,
    pae_cutoff: float = 10.0,
    seq_mask=None,
    binder_mask=None,
) -> dict[str, Any]:
    """Compute device-side validation scalar reductions (``pLDDT``, ``pTM``, ``i_pTM``, ``ipSAE``)."""
    import jax.numpy as jnp

    scalars: dict[str, Any] = {}
    losses = aux.get("losses") if isinstance(aux, Mapping) else None
    if isinstance(losses, Mapping) and "plddt" in losses:
        scalars["pLDDT"] = jnp.float32(1.0) - jnp.asarray(losses["plddt"], dtype=jnp.float32)
    elif "plddt" in aux:
        plddt_arr = jnp.asarray(aux["plddt"], dtype=jnp.float32)
        if binder_mask is not None or seq_mask is not None:
            s_mask = (
                jnp.asarray(seq_mask, dtype=jnp.float32)
                if seq_mask is not None
                else jnp.ones_like(plddt_arr, dtype=jnp.float32)
            )
            if binder_mask is not None:
                b_mask = jnp.asarray(binder_mask, dtype=jnp.float32) * s_mask
                use_mask = jnp.where(jnp.sum(b_mask) > jnp.float32(0.0), b_mask, s_mask)
            else:
                use_mask = s_mask
            denom = jnp.maximum(jnp.sum(use_mask), jnp.float32(1.0))
            scalars["pLDDT"] = jnp.sum(
                jnp.where(use_mask > jnp.float32(0.0), plddt_arr, jnp.float32(0.0))
            ) / denom
        elif binder_len is not None and int(binder_len) > 0 and int(plddt_arr.shape[0]) >= int(binder_len):
            scalars["pLDDT"] = jnp.mean(plddt_arr[-int(binder_len):])
        else:
            scalars["pLDDT"] = jnp.mean(plddt_arr)

    if "ptm" in aux:
        scalars["pTM"] = jnp.asarray(aux["ptm"], dtype=jnp.float32)
    if "i_ptm" in aux:
        scalars["i_pTM"] = jnp.asarray(aux["i_ptm"], dtype=jnp.float32)
    if isinstance(losses, Mapping):
        if "pae" in losses:
            scalars["pAE"] = jnp.asarray(losses["pae"], dtype=jnp.float32)
        if "i_pae" in losses:
            scalars["i_pAE"] = jnp.asarray(losses["i_pae"], dtype=jnp.float32)

    if "pae" in aux:
        if seq_mask is not None and binder_mask is not None:
            scalars.update(
                compute_device_ipsae(
                    aux["pae"],
                    pae_cutoff=pae_cutoff,
                    seq_mask=seq_mask,
                    binder_mask=binder_mask,
                )
            )
        elif (
            target_len is not None
            and binder_len is not None
            and int(target_len) > 0
            and int(binder_len) > 0
        ):
            scalars.update(compute_device_ipsae(aux["pae"], int(target_len), int(binder_len), pae_cutoff=pae_cutoff))
    return scalars


def _normalize_carry_prev(next_prev, ref_prev, jax_mod):
    """Match carry dtypes to ``ref_prev`` with zero cast when dtypes already match."""
    return jax_mod.tree_util.tree_map(
        lambda a, ref: a if a.dtype == ref.dtype else a.astype(ref.dtype),
        next_prev,
        ref_prev,
    )


def _prepare_colabdesign_pass_inputs(model, params, inputs, key, *, static_no_dropout: bool = False):
    """Run exact ColabDesign per-pass sequence/template/pre-callback prep and RNG progression."""
    import jax
    import jax.numpy as jnp
    from colabdesign.af.inputs import update_aatype, update_seq
    from colabdesign.shared.utils import Key

    a = model._args
    inp = dict(inputs)
    inp["params"] = params
    opt = inp["opt"]

    aux: dict[str, Any] = {}
    key_obj = Key(key=key)
    key_get = key_obj.get

    seq = model._get_seq(inp, aux, key_get())
    pssm = jnp.where(opt["pssm_hard"], seq["hard"], seq["pseudo"])
    mlm = None
    if a["use_mlm"]:
        shape = seq["pseudo"].shape[:2]
        mlm = jax.random.bernoulli(key_get(), opt["mlm_dropout"], shape)
        update_seq(seq["pseudo"], inp, seq_pssm=pssm, mlm=mlm)
    else:
        update_seq(seq["pseudo"], inp, seq_pssm=pssm)

    update_aatype(seq["pseudo"][0].argmax(-1), inp)
    inp["msa_mask"] = jnp.where(inp["seq_mask"], inp["msa_mask"], 0)
    if getattr(model, "_fbc_padded_validation", False):
        from .af2_padding import mask_padded_pass_inputs

        mask_padded_pass_inputs(inp)
    inp["seq"] = aux["seq"]

    inp["mask_template_interchain"] = opt["template"]["rm_ic"]
    if a["use_templates"]:
        model._update_template(inp, key_get())

    inp["use_dropout"] = False if static_no_dropout else opt["dropout"]
    if "batch" not in inp:
        inp["batch"] = None

    for fn in model._callbacks["model"]["pre"]:
        fn_args = {
            "inputs": inp,
            "opt": opt,
            "aux": aux,
            "seq": seq,
            "key": key_get(),
            "params": params,
        }
        sub_args = {k: fn_args.get(k, None) for k in signature(fn).parameters}
        fn(**sub_args)

    model_key = key_get()
    post_key = key_obj.key
    return inp, seq, aux, mlm, model_key, post_key


def _build_real_af2_trunk_and_heads(model, runner, *, static_no_dropout: bool = False):
    """Build Haiku-path-identical split ``(trunk_step, heads_step)`` from ColabDesign ``RunModel``.

    ``trunk_step`` executes ``EmbeddingsAndEvoformer`` + ``StructureModule`` (+
    ``DistogramHead`` only when ``global_config.use_dgram`` is True) inside
    ``alphafold/alphafold_iteration`` using the exact same Haiku parameter paths
    and RNG order as stock ``modules.AlphaFold`` / ``modules_multimer.AlphaFold``.

    ``heads_step`` executes ONLY the final-pass heads (``DistogramHead`` if not
    already run in trunk, ``PredictedLDDTHead``, ``PredictedAlignedErrorHead``,
    ``ExperimentallyResolvedHead``, and optional ``MaskedMsaHead``) + ColabDesign
    ``aux`` and losses ONCE after ``jax.lax.scan`` finishes.
    """
    import haiku as hk
    import jax
    import jax.numpy as jnp
    from colabdesign.af.alphafold.model import folding, folding_multimer, modules, modules_multimer, prng
    from colabdesign.af.loss import get_contact_map, get_mlm_loss, get_pae, get_plddt, get_ptm, get_seq_ent_loss
    from colabdesign.shared.utils import Key

    cfg = runner.config.model
    gc = cfg.global_config
    use_multimer = bool(model._args.get("use_multimer", getattr(gc, "multimer_mode", False)))
    use_dgram = bool(getattr(gc, "use_dgram", False))
    keep_sidechains = bool(model.protocol == "partial" and model._args.get("use_sidechains", False))

    def _trunk_haiku_fn(batch):
        with hk.experimental.name_scope("alphafold"):
            with hk.experimental.name_scope("alphafold_iteration"):
                batch_in = dict(batch)
                prev = batch_in.pop("prev")
                recycled_batch = {**batch_in, **prev}

                if use_multimer:
                    safe_key = prng.SafeKey(hk.next_rng_key())
                    safe_key, safe_subkey = safe_key.split()
                    with jax.named_scope("fbc_evoformer_trunk"):
                        emb = modules_multimer.EmbeddingsAndEvoformer(cfg.embeddings_and_evoformer, gc)
                        reps = emb(recycled_batch, safe_key=safe_subkey)
                    fold_mod = folding_multimer.StructureModule(cfg.heads.structure_module, gc)
                    from . import af2_graph_patches as _af2_gp_sm
                    with _af2_gp_sm.sm_all_sidechains_context(keep_sidechains):
                        sm_out = dict(fold_mod(reps, recycled_batch))
                    sm_act = sm_out.pop("act")
                    prev_pos = sm_out.pop("final_atom_positions")
                    new_prev = {
                        "prev_pos": prev_pos,
                        "prev_msa_first_row": reps["msa_first_row"],
                        "prev_pair": reps["pair"],
                    }
                    trunk_aux: dict[str, Any] = {
                        "single": reps["single"],
                        "msa": reps["msa"],
                        "structure_module_act": sm_act,
                        "structure_module": sm_out,
                    }
                    return new_prev, trunk_aux

                with jax.named_scope("fbc_evoformer_trunk"):
                    emb = modules.EmbeddingsAndEvoformer(cfg.embeddings_and_evoformer, gc)
                    reps = emb(recycled_batch)
                fold_mod = folding.StructureModule(cfg.heads.structure_module, gc)
                from . import af2_graph_patches as _af2_gp_sm
                with _af2_gp_sm.sm_all_sidechains_context(keep_sidechains):
                    sm_out = dict(fold_mod(reps, recycled_batch))
                sm_reps = sm_out.pop("representations")
                sm_act = sm_reps["structure_module"]
                prev_pos = sm_out.pop("final_atom_positions")
                new_prev = {
                    "prev_msa_first_row": reps["msa_first_row"],
                    "prev_pair": reps["pair"],
                    "prev_pos": prev_pos,
                }
                trunk_aux = {
                    "single": reps["single"],
                    "msa": reps["msa"],
                    "structure_module_act": sm_act,
                    "structure_module": sm_out,
                }
                if use_dgram and cfg.heads.distogram.weight:
                    dgram_out = modules.DistogramHead(cfg.heads.distogram, gc)(reps, recycled_batch)
                    new_prev["prev_dgram"] = dgram_out["logits"]
                    trunk_aux["dgram_bin_edges"] = dgram_out["bin_edges"]
                return new_prev, trunk_aux

    def _heads_haiku_fn(reps, sm_out, batch, precomputed_dgram=None):
        with hk.experimental.name_scope("alphafold"):
            with hk.experimental.name_scope("alphafold_iteration"):
                ret: dict[str, Any] = {
                    "representations": reps,
                    "structure_module": sm_out,
                }
                head_factory = {
                    "masked_msa": modules.MaskedMsaHead,
                    "distogram": modules.DistogramHead,
                    "predicted_lddt": modules.PredictedLDDTHead,
                    "predicted_aligned_error": modules.PredictedAlignedErrorHead,
                    "experimentally_resolved": modules.ExperimentallyResolvedHead,
                }
                for name, head_cfg in sorted(cfg.heads.items()):
                    if name == "structure_module" or not head_cfg.weight:
                        continue
                    if name == "distogram" and precomputed_dgram is not None:
                        ret["distogram"] = precomputed_dgram
                        continue
                    head_cls = head_factory.get(name)
                    if head_cls is None:
                        continue
                    ret[name] = head_cls(head_cfg, gc)(reps, batch)
                    if use_multimer and name == "predicted_aligned_error":
                        ret[name]["asym_id"] = batch["asym_id"]
                return ret

    trunk_apply = hk.transform(_trunk_haiku_fn).apply
    heads_apply = hk.without_apply_rng(hk.transform(_heads_haiku_fn)).apply
    rep_pair_dtype = jnp.bfloat16 if (bool(getattr(gc, "bfloat16", False)) and bool(getattr(gc, "bfloat16_output", False))) else jnp.float32

    def _trunk_step(params, model_params, inp, key):
        pass_inp, _seq, _aux_pre, _mlm, model_key, _post_key = _prepare_colabdesign_pass_inputs(
            model, params, inp, key, static_no_dropout=static_no_dropout
        )
        new_prev, trunk_aux = trunk_apply(model_params, model_key, pass_inp)
        return new_prev, trunk_aux

    def _heads_step(
        params,
        model_params,
        shared_inputs,
        final_prev,
        step_aux,
        final_key,
        *,
        prev_before_final=None,
        atom_pos_before_final=None,
    ):
        a = model._args
        opt = shared_inputs["opt"]
        final_pre_inp = dict(shared_inputs)
        final_pre_inp["prev"] = final_prev if prev_before_final is None else prev_before_final
        if a.get("use_initial_atom_pos", False) and atom_pos_before_final is not None:
            final_pre_inp["initial_atom_pos"] = atom_pos_before_final

        # Re-run cheap deterministic final-pass input prep with the exact final pass's
        # input prev & PRNG key so final_inp (target_feat, msa_feat, template_*, aatype,
        # atom14/37 masks, prev=prev_before_final) and aux_pre (seq + seq_pseudo) match
        # stock ColabDesign _model byte-for-byte for heads, losses, and read-only callbacks.
        final_inp, seq_full, aux_pre, mlm, _model_key, post_key = _prepare_colabdesign_pass_inputs(
            model, params, final_pre_inp, final_key, static_no_dropout=static_no_dropout
        )

        reps = {
            "single": step_aux["single"],
            "pair": final_prev["prev_pair"].astype(rep_pair_dtype),
            "msa": step_aux["msa"],
            "msa_first_row": final_prev["prev_msa_first_row"].astype(rep_pair_dtype),
            "structure_module": step_aux["structure_module_act"],
        }
        sm_out: dict[str, Any] = dict(step_aux["structure_module"])
        sm_out["final_atom_positions"] = final_prev["prev_pos"]

        precomputed_dgram = None
        if use_dgram and "prev_dgram" in final_prev and "dgram_bin_edges" in step_aux:
            precomputed_dgram = {
                "logits": final_prev["prev_dgram"],
                "bin_edges": step_aux["dgram_bin_edges"],
            }

        outputs = heads_apply(model_params, reps, sm_out, final_inp, precomputed_dgram)
        outputs["prev"] = final_prev

        aux: dict[str, Any] = dict(aux_pre)
        if "seq_pseudo" not in aux and isinstance(aux.get("seq"), Mapping) and "pseudo" in aux["seq"]:
            aux["seq_pseudo"] = aux["seq"]["pseudo"]
        aux.update({
            "atom_positions": outputs["structure_module"]["final_atom_positions"],
            "atom_mask": outputs["structure_module"]["final_atom_mask"],
            "residue_index": final_inp["residue_index"],
            "aatype": final_inp["aatype"],
            "plddt": get_plddt(outputs),
            "pae": get_pae(outputs),
            "ptm": get_ptm(final_inp, outputs),
            "i_ptm": get_ptm(final_inp, outputs, interface=True),
            "cmap": get_contact_map(outputs, opt["con"]["cutoff"]),
            "i_cmap": get_contact_map(outputs, opt["i_con"]["cutoff"]),
            "prev": outputs["prev"],
        })

        aux["losses"] = {}
        model._get_loss(inputs=final_inp, outputs=outputs, aux=aux)
        aux["losses"].update(get_seq_ent_loss(final_inp))

        if a["use_mlm"]:
            aux["mlm"] = outputs["masked_msa"]["logits"]
            mask = jnp.where(final_inp["seq_mask"], mlm, 0)
            aux["losses"].update(get_mlm_loss(outputs, mask=mask, truth=seq_full["pssm"]))

        key_get = Key(key=post_key).get
        for cb in model._callbacks["model"]["loss"]:
            fn_args = {
                "inputs": final_inp,
                "outputs": outputs,
                "opt": opt,
                "aux": aux,
                "seq": seq_full,
                "key": key_get(),
                "params": params,
            }
            sub_args = {k: fn_args.get(k, None) for k in signature(cb).parameters}
            aux["losses"].update(cb(**sub_args))

        w = opt["weights"]
        loss = sum([v * w[k] if k in w else v for k, v in aux["losses"].items()])
        return loss, aux

    return _trunk_step, _heads_step


def build_single_trunk_validation_fns(
    model,
    *,
    include_device_scalars: bool = False,
    pae_cutoff: float = 10.0,
    static_no_dropout: bool = False,
    cdu_mod=None,
) -> dict[str, Any]:
    """Build single-trunk ``trunk_fn`` + ``heads_fn`` + JITted ``predict_fn`` for validation.

    Guarantees that the 48-block Evoformer trunk is traced **exactly once** inside
    ``jax.lax.scan`` over all ``R + 1`` recycle passes (``keys_arr.shape[0]``),
    followed by a single post-scan ``heads_fn`` call on the final trunk state.
    """
    cdu = _resolve_cdu(cdu_mod)
    jax_mod = cdu.jax
    jnp_mod = cdu.jnp

    model_dict = model._model
    use_initial_atom_pos = bool((getattr(model, "_args", None) or {}).get("use_initial_atom_pos", False))

    active_runner = _resolve_active_runner(model_dict)
    if callable(model_dict.get("trunk_step")) and callable(model_dict.get("heads_step")):
        trunk_step = model_dict["trunk_step"]
        heads_step = model_dict["heads_step"]
        split_mode = "custom_split"
    elif active_runner is not None:
        trunk_step, heads_step = _build_real_af2_trunk_and_heads(
            model, active_runner, static_no_dropout=static_no_dropout
        )
        split_mode = "af2_split"
    else:
        full_fn = model_dict["fn"]
        split_mode = "single_body_fn_scan"

        def trunk_step(params, model_params, inp, key):
            loss_i, aux_i = full_fn(params, model_params, inp, key)
            return aux_i["prev"], {"loss": loss_i, "aux": aux_i}

        def heads_step(_params, _model_params, _shared_inputs, final_prev, step_aux, _key):
            aux_out = dict(step_aux["aux"])
            aux_out["prev"] = final_prev
            return step_aux["loss"], aux_out

    def trunk_fn(params, model_params, shared_inputs, init_prev, keys_arr):
        init_atom_pos = (
            shared_inputs.get("initial_atom_pos", init_prev["prev_pos"])
            if use_initial_atom_pos
            else None
        )

        val_ln_active = is_validation_only_model(model)

        def _invoke_one(prev_state, atom_pos_state, pass_key):
            inp = dict(shared_inputs)
            inp["prev"] = prev_state
            if use_initial_atom_pos:
                inp["initial_atom_pos"] = atom_pos_state
            with _cuda_ln_val_ctx(val_ln_active):
                if static_no_dropout:
                    from . import af2_graph_patches

                    with af2_graph_patches.static_dropout_off_context(True):
                        return trunk_step(params, model_params, inp, pass_key)
                return trunk_step(params, model_params, inp, pass_key)

        _, sample_aux = jax_mod.eval_shape(_invoke_one, init_prev, init_atom_pos, keys_arr[0])
        init_aux = jax_mod.tree_util.tree_map(
            lambda leaf: jnp_mod.zeros(leaf.shape, dtype=leaf.dtype),
            sample_aux,
        )

        def _scan_body(carry, pass_key):
            prev_carry, atom_pos_carry, _prev_aux, _prev_in_prev, _prev_in_atom_pos = carry
            next_prev, step_aux = _invoke_one(prev_carry, atom_pos_carry, pass_key)
            next_prev = jax_mod.lax.stop_gradient(_normalize_carry_prev(next_prev, prev_carry, jax_mod))
            if getattr(model, "_fbc_padded_validation", False):
                from .af2_padding import mask_padded_prev

                next_prev = mask_padded_prev(next_prev, shared_inputs["seq_mask"])
            if use_initial_atom_pos:
                next_atom_pos = next_prev["prev_pos"]
                if next_atom_pos.dtype != atom_pos_carry.dtype:
                    next_atom_pos = next_atom_pos.astype(atom_pos_carry.dtype)
                next_atom_pos = jax_mod.lax.stop_gradient(next_atom_pos)
            else:
                next_atom_pos = atom_pos_carry
            return (next_prev, next_atom_pos, step_aux, prev_carry, atom_pos_carry), None

        (
            final_prev,
            final_atom_pos,
            final_step_aux,
            prev_before_final,
            atom_pos_before_final,
        ), _ = jax_mod.lax.scan(
            _scan_body,
            (init_prev, init_atom_pos, init_aux, init_prev, init_atom_pos),
            keys_arr,
        )
        return {
            "final_prev": final_prev,
            "final_atom_pos": final_atom_pos,
            "prev_before_final": prev_before_final,
            "atom_pos_before_final": atom_pos_before_final,
            "step_aux": final_step_aux,
            "final_key": keys_arr[-1],
        }

    def heads_fn(params, model_params, shared_inputs, trunk_result):
        if split_mode == "af2_split":
            loss, aux = heads_step(
                params,
                model_params,
                shared_inputs,
                trunk_result["final_prev"],
                trunk_result["step_aux"],
                trunk_result["final_key"],
                prev_before_final=trunk_result["prev_before_final"],
                atom_pos_before_final=trunk_result["atom_pos_before_final"],
            )
        else:
            heads_inputs = dict(shared_inputs)
            heads_inputs["prev"] = trunk_result["prev_before_final"]
            if use_initial_atom_pos and trunk_result["atom_pos_before_final"] is not None:
                heads_inputs["initial_atom_pos"] = trunk_result["atom_pos_before_final"]
            loss, aux = heads_step(
                params,
                model_params,
                heads_inputs,
                trunk_result["final_prev"],
                trunk_result["step_aux"],
                trunk_result["final_key"],
            )
        if include_device_scalars:
            aux = dict(aux)
            is_padded = bool(getattr(model, "_fbc_padded_validation", False))
            aux["val_scalars"] = compute_device_confidence_scalars(
                aux,
                target_len=None if is_padded else getattr(model, "_target_len", None),
                binder_len=None if is_padded else getattr(model, "_binder_len", None),
                pae_cutoff=pae_cutoff,
                seq_mask=shared_inputs.get("seq_mask") if is_padded else None,
                binder_mask=shared_inputs.get("_fbc_pad_binder_mask") if is_padded else None,
            )
        return loss, aux

    val_ln_active_outer = is_validation_only_model(model)

    def _predict_single_trunk(params, model_params, shared_inputs, init_prev, keys_arr):
        with _cuda_ln_val_ctx(val_ln_active_outer):
            trunk_res = trunk_fn(params, model_params, shared_inputs, init_prev, keys_arr)
            return heads_fn(params, model_params, shared_inputs, trunk_res)

    from . import ariax_formers_bridge

    scan_cfg = getattr(active_runner, "config", None) if active_runner is not None else getattr(model, "_cfg", None)
    predict_jitted = ariax_formers_bridge.wrap_af2_jitted_callable(
        _predict_single_trunk,
        cfg=scan_cfg,
        stopped_recycle=False,
        model_params_idx=1,
        inputs_idx=2,
        jax_mod=jax_mod,
    )

    return {
        "mode": split_mode,
        "trunk_fn": trunk_fn,
        "heads_fn": heads_fn,
        "predict_fn": predict_jitted,
    }


def _extract_balanced_brace_block(text: str, open_brace_idx: int) -> tuple[str, int]:
    """Return ``(inner_text, close_brace_idx)`` for a ``{ ... }`` block starting at ``open_brace_idx``."""
    depth = 0
    for idx in range(open_brace_idx, len(text)):
        ch = text[idx]
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return text[open_brace_idx + 1 : idx], idx
    return text[open_brace_idx + 1 :], len(text) - 1


def _has_evoformer_marker(snippet: str) -> bool:
    low = snippet.lower()
    return any(marker in low for marker in _EVOFORMER_HLO_MARKERS)


def _hlo_cond_matches_trip_count(cond_body: str, num_blocks: int) -> bool:
    """Return True when an XLA HLO while-condition computation compares against ``constant(num_blocks)``."""
    const_pat = re.compile(
        rf"^\s*([A-Za-z0-9_.$%-]+)\s*=\s*(?:s|u)(?:32|64)\[\]\s*constant\(\s*{int(num_blocks)}\s*\)",
        re.M,
    )
    const_names = [m.group(1) for m in const_pat.finditer(cond_body)]
    if not const_names:
        return False
    for name in const_names:
        cmp_pat = re.compile(
            rf"compare\([^)]*\b{re.escape(name)}\b[^)]*\).*direction=(?:LT|LE|NE)\b"
        )
        if cmp_pat.search(cond_body):
            return True
    return False


def _count_xla_hlo_trunk_bodies(hlo_text: str, *, num_blocks: int = 48) -> int:
    comp_header_re = re.compile(r"^(?:ENTRY\s+)?([A-Za-z0-9_.$%-]+)(?:\s*\([^)]*\))?\s*\{", re.M)
    computations: dict[str, str] = {}
    pos = 0
    while True:
        m = comp_header_re.search(hlo_text, pos)
        if not m:
            break
        open_idx = hlo_text.find("{", m.start())
        if open_idx < 0:
            break
        body, close_idx = _extract_balanced_brace_block(hlo_text, open_idx)
        computations[m.group(1)] = body
        pos = close_idx + 1

    while_re = re.compile(
        r"\bwhile\([^)]*\)\s*,\s*condition=([A-Za-z0-9_.$%-]+)\s*,\s*body=([A-Za-z0-9_.$%-]+)"
    )
    matched: list[tuple[str, str]] = []
    for comp_body in computations.values():
        for wm in while_re.finditer(comp_body):
            cond_name, body_name = wm.group(1), wm.group(2)
            cond_body = computations.get(cond_name, "")
            if _hlo_cond_matches_trip_count(cond_body, num_blocks):
                matched.append((cond_name, body_name))

    if not matched:
        return 0

    def _body_has_marker(body_name: str) -> bool:
        visited: set[str] = set()
        stack = [body_name]
        while stack:
            cur = stack.pop()
            if cur in visited:
                continue
            visited.add(cur)
            text = computations.get(cur, "")
            if _has_evoformer_marker(text):
                return True
            for ref in re.findall(r"(?:to_apply|body|condition)=([A-Za-z0-9_.$%-]+)", text):
                if ref not in visited:
                    stack.append(ref)
        return False

    marked = [pair for pair in matched if _body_has_marker(pair[1])]
    return len(marked)


def _extract_marked_mlir_locs(mlir_text: str) -> set[str]:
    """Return all MLIR ``#loc<N>`` aliases that transitively carry an Evoformer marker."""
    loc_defs: dict[str, str] = {}
    for m in re.finditer(r"^(#loc\d+)\s*=\s*(.+)$", mlir_text, re.M):
        loc_defs[m.group(1)] = m.group(2)
    if not loc_defs:
        return set()

    marked: set[str] = {
        loc_id for loc_id, rhs in loc_defs.items() if _has_evoformer_marker(rhs)
    }
    if not marked:
        return set()

    loc_ref_re = re.compile(r"#loc\d+")
    refs_by_loc = {
        loc_id: set(loc_ref_re.findall(rhs))
        for loc_id, rhs in loc_defs.items()
        if loc_id not in marked
    }
    changed = True
    while changed:
        changed = False
        for loc_id in list(refs_by_loc.keys()):
            if refs_by_loc[loc_id] & marked:
                marked.add(loc_id)
                del refs_by_loc[loc_id]
                changed = True
    return marked


def _count_stablehlo_trunk_bodies(mlir_text: str, *, num_blocks: int = 48) -> int:
    cond_const_re = re.compile(rf"stablehlo\.constant\s+dense<\s*{int(num_blocks)}\s*>\s*:\s*tensor<i(?:32|64)>")
    cond_cmp_re = re.compile(r"stablehlo\.compare\s+(?:LT|LE|NE)\b")
    marked_locs = _extract_marked_mlir_locs(mlir_text)
    loc_ref_re = re.compile(r"#loc\d+")

    # Also index private helper functions so `call @helper(...)` inside `do { ... }` is traversed.
    func_bodies: dict[str, str] = {}
    func_re = re.compile(r"func\.func\s+(?:private\s+)?@([A-Za-z0-9_.$%-]+)\s*\(")
    for fm in func_re.finditer(mlir_text):
        open_idx = mlir_text.find("{", fm.end())
        if open_idx >= 0:
            body, _ = _extract_balanced_brace_block(mlir_text, open_idx)
            func_bodies[fm.group(1)] = body

    call_re = re.compile(r"\bcall\s+@([A-Za-z0-9_.$%-]+)\s*\(")

    def _snippet_has_marker(snippet: str) -> bool:
        visited_funcs: set[str] = set()
        stack = [snippet]
        while stack:
            cur = stack.pop()
            if _has_evoformer_marker(cur):
                return True
            if marked_locs and any(loc in marked_locs for loc in loc_ref_re.findall(cur)):
                return True
            for fn_name in call_re.findall(cur):
                if fn_name not in visited_funcs and fn_name in func_bodies:
                    visited_funcs.add(fn_name)
                    stack.append(func_bodies[fn_name])
        return False

    matched_do_blocks: list[str] = []
    search_pos = 0
    while True:
        w_idx = mlir_text.find("stablehlo.while", search_pos)
        if w_idx < 0:
            break
        cond_idx = mlir_text.find("cond", w_idx)
        if cond_idx < 0:
            break
        cond_open = mlir_text.find("{", cond_idx)
        if cond_open < 0:
            break
        cond_body, cond_close = _extract_balanced_brace_block(mlir_text, cond_open)
        do_idx = mlir_text.find("do", cond_close)
        do_body = ""
        if do_idx >= 0:
            do_open = mlir_text.find("{", do_idx)
            if do_open >= 0:
                do_body, _ = _extract_balanced_brace_block(mlir_text, do_open)
        if cond_const_re.search(cond_body) and cond_cmp_re.search(cond_body):
            matched_do_blocks.append(do_body)
        # Advance past `stablehlo.while` header (NOT past `do_close`) so nested
        # `stablehlo.while` loops inside an outer recycle `scan` are still visited!
        search_pos = cond_close + 1

    if not matched_do_blocks:
        return 0
    marked = [b for b in matched_do_blocks if _snippet_has_marker(b)]
    return len(marked)


def count_lowered_trunk_bodies(hlo_text: Any, *, num_blocks: int = 48) -> int:
    """Count the number of lowered ``num_blocks``-layer Evoformer trunk loop bodies.

    Accepts XLA HLO text with op metadata (``lowered.as_text("hlo", debug_info=True)``),
    StableHLO/MLIR text with debug locations (``lowered.as_text(debug_info=True)``),
    or a JAX ``Lowered`` object directly (which automatically requests ``debug_info=True``).
    Requires positive Evoformer/AlphaFold trunk identification inside the loop body so
    unrelated ``num_blocks``-iteration scalar loops are never miscounted as trunks.
    """
    if not isinstance(hlo_text, str):
        as_text = getattr(hlo_text, "as_text", None)
        if callable(as_text):
            try:
                hlo_text = as_text("hlo", debug_info=True)
            except TypeError:
                try:
                    hlo_text = as_text("hlo")
                except TypeError:
                    try:
                        hlo_text = as_text(debug_info=True)
                    except TypeError:
                        hlo_text = as_text()
        else:
            raise TypeError(f"Expected HLO/StableHLO str or JAX Lowered object, got {type(hlo_text).__name__}")

    if "HloModule" in hlo_text or "ROOT " in hlo_text:
        return _count_xla_hlo_trunk_bodies(hlo_text, num_blocks=num_blocks)
    if "stablehlo.while" in hlo_text:
        return _count_stablehlo_trunk_bodies(hlo_text, num_blocks=num_blocks)
    return 0


def assert_single_lowered_trunk(hlo_text: Any, *, num_blocks: int = 48) -> int:
    """Assert that lowered HLO/StableHLO contains exactly ONE ``num_blocks``-block trunk body."""
    count = count_lowered_trunk_bodies(hlo_text, num_blocks=num_blocks)
    if count != 1:
        raise AssertionError(
            f"Expected exactly 1 lowered {num_blocks}-block Evoformer trunk body, found {count}."
        )
    return count


def build_validation_scan_cache_sig(
    model,
    *,
    is_static_empty: bool,
    include_scalars: bool | None = None,
    static_no_dropout: bool | None = None,
) -> tuple:
    """Return canonical in-memory cache key for ``model._model['_fbc_single_trunk_scan_cache']``."""
    from . import af2_graph_patches, af2_kernels_pallas

    model_dict = getattr(model, "_model", None) or {}
    a = getattr(model, "_args", None) or {}
    resolved_scalars = (
        val_device_scalars_enabled(model=model)
        if include_scalars is None
        else bool(include_scalars)
    )
    resolved_static_no_dropout = (
        resolve_validation_static_no_dropout(model, None)
        if static_no_dropout is None
        else bool(static_no_dropout)
    )
    raw_fn = getattr(model_dict.get("fn"), "_fbc_compile_lock_orig", model_dict.get("fn"))
    active_runner = _resolve_active_runner(model_dict)
    keep_sidechains = bool(getattr(model, "protocol", "") == "partial" and a.get("use_sidechains", False))
    raw_tm_pb = str(os.environ.get("FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS", "1")).strip().lower()
    trimul_post_bias = "off" if raw_tm_pb in _FALSE_ENV_VALUES else ("all" if raw_tm_pb in ("all", "force", "grad") else "val_aligned8")
    cuda_ln_mode, cuda_ln_scope, cuda_ln_tuning = _resolve_cuda_ln_policy(
        role="val" if is_validation_only_model(model) else "design"
    )
    cuda_trans_policy = _resolve_cuda_transition_policy()
    tri_attn_sig = _resolve_cuda_tri_attn_policy_sig(is_cuda=_is_cuda_backend())
    if getattr(model, "_fbc_padded_validation", False):
        len_sig = (
            "padded",
            getattr(model, "_fbc_pad_target_len", None),
            getattr(model, "_fbc_padded_capacity", None),
            getattr(model, "_fbc_cap_seq_len", None),
        )
    else:
        len_sig = (
            getattr(model, "_target_len", None),
            getattr(model, "_binder_len", None),
            tuple(getattr(model, "_lengths", ()) or ()),
        )
    from . import ariax_formers_bridge

    ariax_token = ariax_formers_bridge.resolve_policy_signature_token(
        is_cuda=_is_cuda_backend(), is_tpu=_is_tpu_backend(), is_metal=_is_metal_backend()
    )
    return (
        id(active_runner),
        id(raw_fn),
        id(model_dict.get("trunk_step")),
        id(model_dict.get("heads_step")),
        *len_sig,
        bool(a.get("use_initial_atom_pos", False)),
        bool(a.get("use_dgram", False)),
        bool(a.get("use_templates", False)),
        bool(a.get("use_mlm", False)),
        bool(a.get("use_multimer", False)),
        bool(a.get("redesign", False)),
        bool(a.get("realign", True)),
        bool(a.get("shuffle_first", False)),
        keep_sidechains,
        bool(is_static_empty),
        resolved_scalars,
        af2_kernels_pallas.active_validation_tri_mul_backend(),
        int(af2_kernels_pallas._val_trimul_min_n()),
        af2_kernels_pallas.active_validation_strict_backend(),
        resolved_static_no_dropout,
        af2_graph_patches.is_dead_dropout_skip_active(),
        af2_graph_patches.is_af2_sm_opt_active(),
        trimul_post_bias,
        cuda_ln_tuning,
        cuda_trans_policy,
        tri_attn_sig,
        cuda_ln_mode,
        cuda_ln_scope,
        ariax_token,
    )


def get_or_build_validation_scan_bundle(
    model,
    *,
    is_static_empty: bool,
    include_scalars: bool | None = None,
    static_no_dropout: bool | None = None,
    shape_key: object = None,
    cache_dir: str | None = None,
    cdu_mod=None,
) -> tuple[dict[str, Any], tuple]:
    """Return cached (or freshly built & lock-wrapped) single-trunk validation scan bundle.

    Shared by foreground ``_fast_recycle`` and Lane A1's ``precompile_af_model_fn``
    so warmup, first-compile locking, promotion, and foreground execution all hit
    the exact same ``bundle["predict_fn"]`` executable with zero recompiles.
    """
    cdu = _resolve_cdu(cdu_mod)
    resolved_scalars = (
        val_device_scalars_enabled(model=model)
        if include_scalars is None
        else bool(include_scalars)
    )
    resolved_static_no_dropout = (
        resolve_validation_static_no_dropout(model, None)
        if static_no_dropout is None
        else bool(static_no_dropout)
    )
    cache_sig = build_validation_scan_cache_sig(
        model,
        is_static_empty=is_static_empty,
        include_scalars=resolved_scalars,
        static_no_dropout=resolved_static_no_dropout,
    )
    scan_cache = model._model.setdefault("_fbc_single_trunk_scan_cache", {})
    bundle = scan_cache.get(cache_sig)
    if bundle is None:
        bundle = build_single_trunk_validation_fns(
            model,
            include_device_scalars=resolved_scalars,
            static_no_dropout=resolved_static_no_dropout,
            cdu_mod=cdu,
        )
        scan_cache[cache_sig] = bundle

    fn_shape_key = (
        shape_key
        if shape_key is not None
        else (
            (getattr(model, "_fbc_compile_lock_shapes", None) or {}).get("fn")
            or getattr(model._model.get("fn"), "_fbc_compile_lock_shape", None)
        )
    )
    done_shapes = bundle.setdefault("_fbc_compile_lock_done_shapes", set())
    shape_token = None
    if fn_shape_key is not None:
        try:
            hash(fn_shape_key)
            shape_token = fn_shape_key
        except TypeError:
            shape_token = repr(fn_shape_key)
    if (
        fn_shape_key is not None
        and shape_token not in done_shapes
        and not getattr(bundle["predict_fn"], "_fbc_compile_lock_wrapper", False)
        and not getattr(bundle["predict_fn"], "_fbc_unpromoted_wrapper", False)
    ):
        from . import runtime_lifecycle

        wrap_lock = getattr(runtime_lifecycle, "wrap_callable_first_compile_lock", None)
        if callable(wrap_lock):
            fn_cache_dir = (
                cache_dir
                if cache_dir is not None
                else (getattr(model, "_fbc_compile_lock_cache_dirs", None) or {}).get("fn")
            )

            def _on_unwrap(orig, _b=bundle, _ds=done_shapes, _tok=shape_token):
                _ds.add(_tok)
                _b["predict_fn"] = orig

            bundle["predict_fn"] = wrap_lock(
                bundle["predict_fn"],
                role="fn",
                shape_key=fn_shape_key,
                on_unwrap=_on_unwrap,
                cache_dir=fn_cache_dir,
                cdu_mod=cdu,
            )
    return bundle, cache_sig


def build_validation_scan_precompile_args(
    model,
    *,
    num_recycles: int | None = None,
    cdu_mod=None,
) -> tuple[dict[str, Any], Any, dict[str, Any], dict[str, Any], Any, bool, Any]:
    """Build non-mutating precompile arguments matching ``_fast_recycle`` byte-for-byte.

    Returns ``(params_copy, model_params_0, shared_inputs, init_prev, dummy_keys_arr, is_static_empty, extra_msa_ctx)``.
    """
    cdu = _resolve_cdu(cdu_mod)
    from .af2_loss_patches import prepare_static_empty_extra_msa_call
    from .runtime_lifecycle import (
        _abstract_prng_key_spec,
        _build_abstract_initial_recycle_state,
        _make_abstract_sds,
        _normalize_precompile_opt,
    )

    jax_mod = cdu.jax
    jnp_mod = cdu.jnp
    dev = jax_mod.devices()[0]
    a = getattr(model, "_args", None) or {}
    model_params_list = getattr(model, "_model_params", None) or ()
    model_params_0 = model_params_list[0]

    inputs_copy = dict(getattr(model, "_inputs", {}) or {})
    inputs_copy["opt"] = _normalize_precompile_opt(getattr(model, "opt", {}) or {}, role="fn", cdu=cdu)
    prev, init_atom_pos = _build_abstract_initial_recycle_state(model, cdu, dev)
    if a.get("use_initial_atom_pos") and init_atom_pos is not None:
        inputs_copy["initial_atom_pos"] = init_atom_pos
    shared_raw = {k: v for k, v in inputs_copy.items() if k != "prev"}
    shared_inputs, is_static_empty, extra_msa_ctx = prepare_static_empty_extra_msa_call(
        cdu, model, shared_raw
    )

    params_copy = dict(getattr(model, "_params", {}) or {})
    if "seq" in params_copy:
        seq_val = params_copy["seq"]
        seq_shape = tuple(
            int(d) for d in getattr(seq_val, "shape", cdu.np.asarray(seq_val).shape)
        )
        params_copy["seq"] = _make_abstract_sds(jax_mod, seq_shape, jnp_mod.float32, dev=dev)

    n_rec = int(num_recycles if num_recycles is not None else (getattr(model, "opt", {}) or {}).get("num_recycles", 0))
    cycles = max(1, n_rec + 1)
    dummy_keys_arr = _abstract_prng_key_spec(jax_mod, stacked=cycles, dev=dev)
    return params_copy, model_params_0, shared_inputs, prev, dummy_keys_arr, is_static_empty, extra_msa_ctx


def _model_can_stage_val_cueq(model) -> bool:
    """Return True when ``model`` is validation-only, BF16, and meets ``val_cueq`` min length."""
    if not is_validation_only_model(model):
        return False
    gc = _extract_global_config(getattr(model, "_cfg", None))
    if gc is None:
        runner = _resolve_active_runner(getattr(model, "_model", None) or {})
        gc = _extract_global_config(getattr(runner, "config", None))
    if gc is None:
        return False
    is_bf16 = bool(gc.get("bfloat16", False) if isinstance(gc, Mapping) else getattr(gc, "bfloat16", False))
    if not is_bf16:
        return False
    from . import af2_kernels_pallas

    min_n = af2_kernels_pallas._val_trimul_min_n()
    lengths = getattr(model, "_lengths", None)
    if lengths:
        try:
            if int(sum(lengths)) < min_n:
                return False
        except Exception:
            pass
    else:
        inputs = getattr(model, "_inputs", None)
        if isinstance(inputs, Mapping) and "residue_index" in inputs:
            try:
                if int(inputs["residue_index"].shape[0]) < min_n:
                    return False
            except Exception:
                pass
    return True


def _sync_single_pass_val_policy(model) -> tuple:
    """Ensure single-pass validation callables (``fn``/``prev_fn``) match active val kernel policy."""
    from . import af2_graph_patches, af2_kernels_pallas

    raw_tm_pb = str(os.environ.get("FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS", "1")).strip().lower()
    trimul_post_bias = "off" if raw_tm_pb in _FALSE_ENV_VALUES else ("all" if raw_tm_pb in ("all", "force", "grad") else "val_aligned8")
    cuda_ln_mode, cuda_ln_scope, cuda_ln_tuning = _resolve_cuda_ln_policy(
        role="val" if is_validation_only_model(model) else "design"
    )
    cuda_trans_policy = _resolve_cuda_transition_policy()
    tri_attn_sig = _resolve_cuda_tri_attn_policy_sig(is_cuda=_is_cuda_backend())
    cur_policy = (
        af2_kernels_pallas.active_validation_tri_mul_backend(),
        af2_kernels_pallas.active_validation_strict_backend(),
        af2_kernels_pallas._val_trimul_min_n(),
        af2_graph_patches.is_dead_dropout_skip_active(),
        af2_graph_patches.is_af2_sm_opt_active(),
        trimul_post_bias,
        cuda_ln_tuning,
        cuda_trans_policy,
        tri_attn_sig,
        cuda_ln_mode,
        cuda_ln_scope,
    )
    prev_policy = getattr(model, "_fbc_single_pass_val_policy", None)
    if prev_policy is not None and prev_policy != cur_policy:
        _refresh_model_fwd_callables_for_pg4(model)
        model._fbc_single_staged_val_cueq = False
    model._fbc_single_pass_val_policy = cur_policy
    return cur_policy


def _refresh_model_fwd_callables_for_pg4(model) -> None:
    """Rebuild ``model._model['fn']`` / ``'prev_fn'`` after disabling ``val_cueq`` so XLA retraces PG4."""
    model_dict = getattr(model, "_model", None)
    get_model = getattr(model, "_get_model", None)
    cfg = getattr(model, "_cfg", None)
    if not isinstance(model_dict, dict) or not callable(get_model) or cfg is None:
        return
    fresh = get_model(cfg)
    if isinstance(fresh, Mapping):
        if "fn" in fresh:
            model_dict["fn"] = fresh["fn"]
        if "prev_fn" in fresh:
            model_dict["prev_fn"] = fresh["prev_fn"]
        if "runner" in fresh:
            model_dict["runner"] = fresh["runner"]
            if "_fbc_fwd_runner" in model_dict:
                model_dict["_fbc_fwd_runner"] = fresh["runner"]
        model_dict["_fbc_prev_fn_compiled"] = False


def _finalize_validation_aux(model, aux):
    """Crop padded validation outputs back to exact logical lengths before returning."""
    if getattr(model, "_fbc_padded_validation", False):
        from .af2_padding import crop_validation_aux

        return crop_validation_aux(
            aux,
            real_total=int(model._fbc_real_total_len),
            real_binder_len=int(model._fbc_real_binder_len),
        )
    return aux


def install_validation_recycle_hooks(cdu_mod=None) -> bool:
    """Install idempotent ``_single_prev`` and ``_recycle`` validation fast-path hooks."""
    cdu = _resolve_cdu(cdu_mod)
    from colabdesign.af import design as af_design
    from .af2_loss_patches import prepare_static_empty_extra_msa_call

    if not getattr(getattr(af_design._af_design, "_single_prev", None), "_fbc_prev_single", False):
        def _single_prev(self, model_params):
            jax_mod = cdu.jax
            dev = jax_mod.devices()[0]
            self._inputs["opt"] = self.opt
            cdu._normalize_device_inputs(self, dev)
            call_inputs, _, extra_msa_ctx = prepare_static_empty_extra_msa_call(
                cdu, self, self._inputs
            )
            flags = [self._params, model_params, call_inputs, self.key()]
            with extra_msa_ctx:
                prev = self._model["prev_fn"](*flags)
            self._model["_fbc_prev_fn_compiled"] = True
            return prev

        _single_prev._fbc_prev_single = True
        af_design._af_design._single_prev = _single_prev

    if not getattr(af_design._af_design._recycle, "_fbc_cached_prev", False):
        orig_recycle = af_design._af_design._recycle

        def _fast_recycle(self, model_params, num_recycles=None, backprop=True):
            jax_mod = cdu.jax
            jnp_mod = cdu.jnp
            np_mod = cdu.np
            from . import af2_kernels_pallas

            if not backprop:
                af2_kernels_pallas.raise_if_strict_after_runtime_disable(
                    validation_only=is_validation_only_model(self)
                )

            a = self._args
            mode = a["recycle_mode"]
            if mode not in ("backprop", "add_prev") and ("prev" not in self._inputs or a["clear_prev"]):
                dev = jax_mod.devices()[0]
                prev, init_atom_pos = cdu._build_initial_recycle_state(self, dev)
                self._inputs["prev"] = prev
                if a["use_initial_atom_pos"]:
                    self._inputs["initial_atom_pos"] = init_atom_pos

                if num_recycles is None:
                    num_recycles = self.opt["num_recycles"]
                num_recycles = int(num_recycles)
                if num_recycles < 0:
                    from . import af2_padding

                    if af2_padding.is_padded_model(self):
                        raise RuntimeError(
                            f"Unsupported negative num_recycles={num_recycles} on padded AF2 model; "
                            "original recycle fallback cannot enforce per-recycle padding masks."
                        )
                    out_orig = orig_recycle(self, model_params, num_recycles=num_recycles, backprop=backprop)
                    return _finalize_validation_aux(self, out_orig)
                cycles = num_recycles + 1

                jax_runtime_err = getattr(getattr(jax_mod, "errors", None), "JaxRuntimeError", None)
                val_cueq_permissive = (
                    not backprop
                    and jax_runtime_err is not None
                    and af2_kernels_pallas.active_validation_tri_mul_backend() == "val_cueq"
                    and not af2_kernels_pallas.active_validation_strict_backend()
                )

                if can_use_single_trunk_scan(self, backprop, mode, num_recycles, cdu_mod=cdu):
                    self._inputs["opt"] = self.opt
                    cdu._normalize_device_inputs(self, dev)
                    shared_raw = {k: v for k, v in self._inputs.items() if k != "prev"}
                    shared_inputs, is_static_empty, extra_msa_ctx = prepare_static_empty_extra_msa_call(
                        cdu, self, shared_raw
                    )
                    static_no_dropout = resolve_validation_static_no_dropout(self, shared_inputs)
                    bundle, bundle_cache_sig = get_or_build_validation_scan_bundle(
                        self,
                        is_static_empty=is_static_empty,
                        static_no_dropout=static_no_dropout,
                        cdu_mod=cdu,
                    )
                    keys_arr = jax_mod.device_put(
                        jnp_mod.stack([self.key() for _ in range(cycles)], axis=0), dev
                    )
                    seq_before = af2_kernels_pallas.val_cueq_dispatch_seq()
                    with extra_msa_ctx:
                        if val_cueq_permissive:
                            try:
                                loss, aux = bundle["predict_fn"](
                                    self._params,
                                    model_params,
                                    shared_inputs,
                                    self._inputs["prev"],
                                    keys_arr,
                                )
                                jax_mod.block_until_ready((loss, aux))
                                if af2_kernels_pallas.val_cueq_dispatch_seq() > seq_before:
                                    bundle["_fbc_staged_val_cueq"] = True
                            except jax_runtime_err as exc:
                                staged = _model_can_stage_val_cueq(self) and (
                                    bool(bundle.get("_fbc_staged_val_cueq"))
                                    or af2_kernels_pallas.val_cueq_dispatch_seq() > seq_before
                                )
                                if not staged:
                                    raise
                                import warnings

                                reason = f"val_cueq XLA compile/execution failed ({exc!r})"
                                warnings.warn(
                                    f"{reason}; disabling val_cueq and retrying validation scan with PG4.",
                                    RuntimeWarning,
                                )
                                af2_kernels_pallas.disable_val_cueq_on_runtime_error(reason)
                                scan_cache = self._model.get("_fbc_single_trunk_scan_cache")
                                if isinstance(scan_cache, dict):
                                    scan_cache.pop(bundle_cache_sig, None)
                                unpromoted_roles = getattr(self, "_fbc_unpromoted_roles", None)
                                unpromoted_targets = getattr(self, "_fbc_unpromoted_targets", None)
                                failed_key = ("fn", id(bundle), "predict_fn")
                                if isinstance(unpromoted_roles, set):
                                    unpromoted_roles.discard(failed_key)
                                if isinstance(unpromoted_targets, dict):
                                    unpromoted_targets.pop(failed_key, None)
                                pg4_bundle, _ = get_or_build_validation_scan_bundle(
                                    self,
                                    is_static_empty=is_static_empty,
                                    static_no_dropout=static_no_dropout,
                                    cdu_mod=cdu,
                                )
                                loss, aux = pg4_bundle["predict_fn"](
                                    self._params,
                                    model_params,
                                    shared_inputs,
                                    self._inputs["prev"],
                                    keys_arr,
                                )
                        else:
                            loss, aux = bundle["predict_fn"](
                                self._params,
                                model_params,
                                shared_inputs,
                                self._inputs["prev"],
                                keys_arr,
                            )
                    grad_zeros = jax_mod.tree_util.tree_map(np_mod.zeros_like, self._params)
                    aux = dict(aux)
                    aux.update({"loss": loss, "grad": grad_zeros, "num_recycles": num_recycles})
                    self._inputs["prev"] = aux["prev"]
                    if a["use_initial_atom_pos"]:
                        self._inputs["initial_atom_pos"] = aux["prev"]["prev_pos"]
                    return _finalize_validation_aux(self, aux)

                if (
                    not (bool(a.get("use_multimer", False)) and bool(a.get("use_dgram", False)))
                    and cdu._can_use_val_foriloop(self, backprop, mode, num_recycles)
                ):
                    self._inputs["opt"] = self.opt
                    cdu._normalize_device_inputs(self, dev)
                    use_lean = (
                        cdu._lean_stopped_recycle_mode() != "off"
                        and cdu._all_loss_callbacks_prev_readonly(self)
                    )
                    shared_raw = {k: v for k, v in self._inputs.items() if k != "prev"}
                    shared_inputs, is_static_empty, extra_msa_ctx = prepare_static_empty_extra_msa_call(
                        cdu, self, shared_raw
                    )
                    static_no_dropout = resolve_validation_static_no_dropout(self, shared_inputs)
                    if static_no_dropout:
                        shared_inputs = dict(shared_inputs)
                        shared_inputs["_fbc_static_dropout_off"] = None
                    from . import af2_graph_patches as _af2_gp

                    def _get_fori_fn():
                        raw_fn = getattr(self._model["fn"], "_fbc_compile_lock_orig", self._model["fn"])
                        raw_prev_fn = self._model.get("prev_fn") if use_lean else None
                        if raw_prev_fn is not None:
                            raw_prev_fn = getattr(raw_prev_fn, "_fbc_compile_lock_orig", raw_prev_fn)
                        raw_tm_pb_f = str(os.environ.get("FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS", "1")).strip().lower()
                        trimul_post_bias_f = "off" if raw_tm_pb_f in _FALSE_ENV_VALUES else ("all" if raw_tm_pb_f in ("all", "force", "grad") else "val_aligned8")
                        cuda_ln_mode_f, cuda_ln_scope_f, cuda_ln_tuning_f = _resolve_cuda_ln_policy(
                            role="val" if is_validation_only_model(self) else "design"
                        )
                        cuda_trans_policy_f = _resolve_cuda_transition_policy()
                        tri_attn_sig_f = _resolve_cuda_tri_attn_policy_sig(is_cuda=_is_cuda_backend())
                        c_sig = (
                            id(raw_fn),
                            id(raw_prev_fn) if raw_prev_fn is not None else None,
                            bool(a.get("use_initial_atom_pos", False)),
                            is_static_empty,
                            static_no_dropout,
                            _af2_gp.is_dead_dropout_skip_active(),
                            _af2_gp.is_af2_sm_opt_active(),
                            trimul_post_bias_f,
                            af2_kernels_pallas.active_validation_tri_mul_backend(),
                            int(af2_kernels_pallas._val_trimul_min_n()),
                            af2_kernels_pallas.active_validation_strict_backend(),
                            cuda_ln_tuning_f,
                            cuda_trans_policy_f,
                            tri_attn_sig_f,
                            cuda_ln_mode_f,
                            cuda_ln_scope_f,
                            bool(getattr(self, "_fbc_padded_validation", False)),
                        )
                        f_cache = self._model.setdefault("_fbc_fori_predict_cache", {})
                        f_fn = f_cache.get(c_sig)
                        if f_fn is None:
                            f_fn = cdu.build_validation_fori_fn(self, use_lean_prev=use_lean)
                            fn_shape_key = (
                                (getattr(self, "_fbc_compile_lock_shapes", None) or {}).get("fn")
                                or getattr(self._model["fn"], "_fbc_compile_lock_shape", None)
                            )
                            if fn_shape_key is not None:
                                from . import runtime_lifecycle
                                fn_cache_dir = (getattr(self, "_fbc_compile_lock_cache_dirs", None) or {}).get("fn")
                                f_fn = runtime_lifecycle.wrap_callable_first_compile_lock(
                                    f_fn,
                                    role="fn",
                                    shape_key=fn_shape_key,
                                    on_unwrap=lambda orig, _c=f_cache, _k=c_sig: _c.__setitem__(_k, orig),
                                    cache_dir=fn_cache_dir,
                                    cdu_mod=cdu,
                                )
                            f_cache[c_sig] = f_fn
                        return f_fn, c_sig, f_cache

                    fori_fn, cache_sig, fori_cache = _get_fori_fn()
                    keys_arr = jax_mod.device_put(
                        jnp_mod.stack([self.key() for _ in range(cycles)], axis=0), dev
                    )
                    seq_before = af2_kernels_pallas.val_cueq_dispatch_seq()
                    with extra_msa_ctx, _af2_gp.static_dropout_off_context(static_no_dropout), _cuda_ln_val_ctx((not backprop) and is_validation_only_model(self)):
                        if val_cueq_permissive:
                            try:
                                loss, aux = fori_fn(
                                    self._params,
                                    model_params,
                                    shared_inputs,
                                    self._inputs["prev"],
                                    keys_arr,
                                )
                                jax_mod.block_until_ready((loss, aux))
                                if af2_kernels_pallas.val_cueq_dispatch_seq() > seq_before:
                                    self._model.setdefault("_fbc_fori_staged_val_cueq", set()).add(cache_sig)
                            except jax_runtime_err as exc:
                                prior_fori_staged = cache_sig in (
                                    self._model.get("_fbc_fori_staged_val_cueq") or ()
                                )
                                staged = _model_can_stage_val_cueq(self) and (
                                    prior_fori_staged
                                    or af2_kernels_pallas.val_cueq_dispatch_seq() > seq_before
                                )
                                if not staged:
                                    raise
                                import warnings

                                reason = f"val_cueq XLA compile/execution failed in fori_loop ({exc!r})"
                                warnings.warn(
                                    f"{reason}; disabling val_cueq and retrying fori_loop with PG4.",
                                    RuntimeWarning,
                                )
                                af2_kernels_pallas.disable_val_cueq_on_runtime_error(reason)
                                fori_cache.pop(cache_sig, None)
                                _refresh_model_fwd_callables_for_pg4(self)
                                pg4_fori_fn, _, _ = _get_fori_fn()
                                loss, aux = pg4_fori_fn(
                                    self._params,
                                    model_params,
                                    shared_inputs,
                                    self._inputs["prev"],
                                    keys_arr,
                                )
                        else:
                            loss, aux = fori_fn(
                                self._params,
                                model_params,
                                shared_inputs,
                                self._inputs["prev"],
                                keys_arr,
                            )
                    aux = dict(aux)
                    if getattr(self, "_fbc_padded_validation", False) and "prev" in aux:
                        from . import af2_padding as _af2_pad_fori

                        aux["prev"] = _af2_pad_fori.mask_padded_prev(
                            aux["prev"], self._inputs["seq_mask"]
                        )
                    grad_zeros = jax_mod.tree_util.tree_map(np_mod.zeros_like, self._params)
                    aux.update({"loss": loss, "grad": grad_zeros, "num_recycles": num_recycles})
                    self._inputs["prev"] = aux["prev"]
                    if a["use_initial_atom_pos"]:
                        self._inputs["initial_atom_pos"] = aux["prev"]["prev_pos"]
                    return _finalize_validation_aux(self, aux)

                mask = [0] * cycles
                if mode == "sample":
                    mask[np_mod.random.randint(0, cycles)] = 1
                if mode == "average":
                    mask = [1 / cycles] * cycles
                if mode == "last":
                    mask[-1] = 1
                if mode == "first":
                    mask[0] = 1

                def _call_single_with_val_cueq_recovery(use_prev_only: bool, call_backprop: bool):
                    if not call_backprop and is_validation_only_model(self):
                        _sync_single_pass_val_policy(self)
                    static_no_dropout = (
                        not call_backprop
                        and resolve_validation_static_no_dropout(self, {"opt": self.opt})
                    )

                    def _invoke_single(prev_only: bool, bp: bool):
                        val_ln_here = (not bp) and is_validation_only_model(self)
                        if not static_no_dropout:
                            with _cuda_ln_val_ctx(val_ln_here):
                                return self._single_prev(model_params) if prev_only else self._single(model_params, backprop=bp)
                        from . import af2_graph_patches as _af2_gp

                        had_tag = "_fbc_static_dropout_off" in self._inputs
                        prev_tag = self._inputs.get("_fbc_static_dropout_off")
                        self._inputs["_fbc_static_dropout_off"] = None
                        try:
                            with _af2_gp.static_dropout_off_context(True), _cuda_ln_val_ctx(val_ln_here):
                                return self._single_prev(model_params) if prev_only else self._single(model_params, backprop=bp)
                        finally:
                            if had_tag:
                                self._inputs["_fbc_static_dropout_off"] = prev_tag
                            else:
                                self._inputs.pop("_fbc_static_dropout_off", None)

                    if not (val_cueq_permissive and not call_backprop and _model_can_stage_val_cueq(self)):
                        return _invoke_single(use_prev_only, call_backprop)
                    pass_key = self.key()
                    orig_key_fn = self.key
                    self.key = lambda _k=pass_key: _k
                    seq_b = af2_kernels_pallas.val_cueq_dispatch_seq()
                    try:
                        try:
                            out_val = _invoke_single(use_prev_only, False)
                            jax_mod.block_until_ready(out_val)
                            if af2_kernels_pallas.val_cueq_dispatch_seq() > seq_b:
                                self._fbc_single_staged_val_cueq = True
                            return out_val
                        except jax_runtime_err as exc:
                            staged = _model_can_stage_val_cueq(self) and (
                                bool(getattr(self, "_fbc_single_staged_val_cueq", False))
                                or af2_kernels_pallas.val_cueq_dispatch_seq() > seq_b
                            )
                            if not staged:
                                raise
                            import warnings

                            reason = f"val_cueq XLA compile/execution failed in single-pass ({exc!r})"
                            warnings.warn(
                                f"{reason}; disabling val_cueq and retrying single-pass with PG4.",
                                RuntimeWarning,
                            )
                            af2_kernels_pallas.disable_val_cueq_on_runtime_error(reason)
                            _refresh_model_fwd_callables_for_pg4(self)
                            self._fbc_single_staged_val_cueq = False
                            _sync_single_pass_val_policy(self)
                            return _invoke_single(use_prev_only, False)
                    finally:
                        self.key = orig_key_fn

                from . import af2_padding as _af2_pad_rec

                is_padded_here = _af2_pad_rec.is_padded_model(self)
                grad = []
                for idx_c, m in enumerate(mask):
                    is_stopped_nonfinal = (m == 0 and idx_c < cycles - 1)
                    if is_stopped_nonfinal and cdu._should_use_lean_prev(self, backprop):
                        prev_out = _call_single_with_val_cueq_recovery(True, False)
                        if is_padded_here:
                            prev_out = _af2_pad_rec.mask_padded_prev(prev_out, self._inputs["seq_mask"])
                        self._inputs["prev"] = prev_out
                        if a["use_initial_atom_pos"]:
                            self._inputs["initial_atom_pos"] = prev_out["prev_pos"]
                        continue
                    if m == 0:
                        aux = _call_single_with_val_cueq_recovery(False, False)
                    else:
                        aux = _call_single_with_val_cueq_recovery(False, backprop)
                        if m == 1:
                            grad.append(aux["grad"])
                        else:
                            grad.append(jax_mod.tree_util.tree_map(lambda x, w=m: x * w, aux["grad"]))
                    next_prev_py = aux["prev"]
                    if is_padded_here:
                        next_prev_py = _af2_pad_rec.mask_padded_prev(next_prev_py, self._inputs["seq_mask"])
                        aux["prev"] = next_prev_py
                    self._inputs["prev"] = next_prev_py
                    if a["use_initial_atom_pos"]:
                        self._inputs["initial_atom_pos"] = next_prev_py["prev_pos"]

                if len(grad) == 1:
                    aux["grad"] = grad[0]
                else:
                    aux["grad"] = jax_mod.tree_util.tree_map(lambda *x: np_mod.stack(x).sum(0), *grad)
                aux["num_recycles"] = num_recycles
                return _finalize_validation_aux(self, aux)
            from . import af2_padding as _af2_pad_fb

            if _af2_pad_fb.is_padded_model(self):
                raise RuntimeError(
                    f"Unsupported padded original-recycle fallback "
                    f"(recycle_mode={mode!r}, clear_prev={bool(a.get('clear_prev', True))}); "
                    "padded AF2 models require per-recycle remasking."
                )
            return orig_recycle(self, model_params, num_recycles=num_recycles, backprop=backprop)

        _fast_recycle._fbc_cached_prev = True
        _fast_recycle._fbc_orig_recycle = orig_recycle
        af_design._af_design._recycle = _fast_recycle

    return True
