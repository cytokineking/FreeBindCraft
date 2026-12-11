# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Lane B1 validation-only cuEquivariance Triton ``TriangleMultiplication`` (``val_cueq``) seam.

Empirically verified across RTX PRO 6000 (``sm_120``, Blackwell) and H200 SXM
(``sm_90``, Hopper):
  - ``BINDCRAFT_CUDA_VAL_KERNEL=val_cueq`` accelerates Blackwell ``sm_120``
    validation by ``+6.7%`` to ``+17.2%`` (up to ``+22.7%`` stacked with
    ``val_scan``), while regressing ``-6%`` to ``-13%`` on Hopper ``sm_90`` and
    requiring ``triton`` + ``+8-10 s`` cold compilation.
  - Therefore ``val_cueq`` is **strictly opt-in** (default ``off``) and emits a
    clear ``RuntimeWarning`` if explicitly requested on ``cc_major < 12``.

Strict invariants:
  1. **Zero heavy top-level imports** (enforced by ``scripts/lint_repo.py``):
     no top-level ``jax``, ``haiku``, ``colabdesign``, ``triton``, or
     ``cuequivariance_*`` imports.
  2. **Strict ``fbc_val_only`` + AD gating:** ``run_validation_tri_mul`` runs
     ONLY when ``is_validation_only_config(global_config)`` is ``True`` AND no
     JAX AD tracer (``JVPTracer``/``LinearizeTracer``) is present. ``grad_fn``
     and design models (``fbc_val_only=False`` or unset) ALWAYS stay on PG4.
  3. **Fail-closed strict mode / graceful fallback:** under
     ``BINDCRAFT_STRICT_BACKEND=1``, unknown modes raise ``ValueError`` and
     missing ``triton``/cuEquivariance raises ``RuntimeError``; otherwise warns
     and falls back cleanly to PG4 / ``off``.
  4. **Epoch 0 compatibility:** preserves ``is_validation_only_config``,
     ``select_validation_attention_kernel``, and
     ``enable_pallas_validation_kernels``.
"""
from __future__ import annotations

import importlib.util
import os
import stat
import tempfile
import threading
import time
from typing import Any, Mapping
import warnings

VAL_KERNEL_ENV = "BINDCRAFT_CUDA_VAL_KERNEL"
STRICT_BACKEND_ENV = "BINDCRAFT_STRICT_BACKEND"
VAL_TRIMUL_MIN_N_ENV = "BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N"

VALID_VAL_KERNEL_MODES: tuple[str, ...] = ("off", "val_cueq")

_TRUE_VALUES = frozenset({"1", "true", "t", "yes", "y", "on"})
_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off", "none"})
_DEFAULT_VAL_TRIMUL_MIN_N = 128

_ACTIVE_VAL_TRI_MUL_BACKEND: str | None = None
_ACTIVE_VAL_REQUESTED_MODE: str | None = None
_ACTIVE_VAL_COMPUTE_CAPABILITY: tuple[int, int] = (0, 0)
_ACTIVE_VAL_STRICT_BACKEND: bool | None = None
_ACTIVE_VAL_RUNTIME_DISABLED_REASON: str | None = None
_VAL_CUEQ_DISPATCH_TLS = threading.local()
_VAL_TELEMETRY_LOCK = threading.Lock()
_VAL_TELEMETRY_EVENTS: list[dict[str, Any]] = []
_CUEQ_TRIMUL_SELFTEST_CACHE: dict[tuple[str, str], tuple[bool, str]] = {}


def is_validation_only_config(global_config) -> bool:
    """Return True when ``global_config`` carries ``fbc_val_only=True``."""
    if global_config is None:
        return False
    if isinstance(global_config, dict):
        return bool(global_config.get("fbc_val_only", False))
    return bool(getattr(global_config, "fbc_val_only", False))


def is_strict_backend_enabled(*, environ: Mapping[str, str] | None = None) -> bool:
    """Return True when ``BINDCRAFT_STRICT_BACKEND=1`` is active."""
    env = os.environ if environ is None else environ
    return str(env.get(STRICT_BACKEND_ENV, "")).strip().lower() in _TRUE_VALUES


def _record_event(kind: str, **fields: Any) -> dict[str, Any]:
    event = {"kind": str(kind), "ts_mono_ns": time.monotonic_ns(), **fields}
    with _VAL_TELEMETRY_LOCK:
        _VAL_TELEMETRY_EVENTS.append(event)
        if len(_VAL_TELEMETRY_EVENTS) > 128:
            del _VAL_TELEMETRY_EVENTS[:-128]
    return event


def _format_cc(cc: tuple[int, int]) -> str:
    return f"sm_{int(cc[0])}{int(cc[1])}" if cc and int(cc[0]) > 0 else "unknown"


def _has_ad_tracer(*values: Any) -> bool:
    """Return True if any value is a JAX AD tracer OR an enclosing JAX AD trace is active.

    Walks ``jax._src.core.trace_ctx.trace`` via ``parent_trace`` so nested ``jax.jit``
    inside ``jax.value_and_grad`` (where inputs are ``DynamicJaxprTracer``) is ALSO
    reliably detected as an AD trace.
    """
    try:
        from jax._src import core as jax_core
        from jax._src.interpreters import ad as jax_ad
    except Exception:
        return False

    ad_tracer_types = tuple(
        t for name in ("JVPTracer", "LinearizeTracer")
        if (t := getattr(jax_ad, name, None)) is not None
    )
    if ad_tracer_types:
        for val in values:
            if val is not None and isinstance(val, ad_tracer_types):
                return True

    ad_trace_types = tuple(
        t for name in ("JVPTrace", "LinearizeTrace")
        if (t := getattr(jax_ad, name, None)) is not None
    )
    if ad_trace_types:
        trace_ctx = getattr(jax_core, "trace_ctx", None)
        cur = getattr(trace_ctx, "trace", None)
        while cur is not None:
            if isinstance(cur, ad_trace_types):
                return True
            cur = getattr(cur, "parent_trace", None)
    return False


def parse_val_kernel_mode(
    requested: str | None = None,
    *,
    strict_backend: bool | None = None,
    environ: Mapping[str, str] | None = None,
) -> str | None:
    """Parse ``BINDCRAFT_CUDA_VAL_KERNEL`` into ``'val_cueq'`` or ``None`` (``off``).

    Valid values are ``'off'`` (or unset/falsey) and ``'val_cueq'``. Unknown
    values raise ``ValueError`` when ``BINDCRAFT_STRICT_BACKEND=1`` and warn +
    fall back to ``None`` (``off``) otherwise.
    """
    raw = requested
    if raw is None:
        env = os.environ if environ is None else environ
        raw = env.get(VAL_KERNEL_ENV)
    if raw is None:
        return None
    norm = str(raw).strip().lower()
    if not norm or norm in _FALSE_VALUES:
        return None
    if norm == "val_cueq":
        return "val_cueq"

    strict = is_strict_backend_enabled(environ=environ) if strict_backend is None else bool(strict_backend)
    msg = (
        f"Unknown {VAL_KERNEL_ENV}={raw!r}; valid values are {VALID_VAL_KERNEL_MODES}"
    )
    _record_event("val_kernel_mode_rejected", requested=str(raw), strict=strict, reason=msg)
    if strict:
        raise ValueError(f"{msg} ({STRICT_BACKEND_ENV}=1).")
    warnings.warn(f"{msg}; falling back to 'off'.", RuntimeWarning)
    return None


def select_validation_attention_kernel(
    *,
    compute_capability: tuple[int, int] = (0, 0),
    validation_only: bool = False,
) -> str | None:
    """Epoch 0 validation attention hook (always returns ``None``; Wave 1 cuEq/cuDNN stays active)."""
    del compute_capability, validation_only
    return None


def _secure_writable_dir(path: str, *, require_private: bool = False) -> bool:
    try:
        os.makedirs(path, mode=0o700 if require_private else 0o755, exist_ok=True)
        st = os.lstat(path)
        if not stat.S_ISDIR(st.st_mode):
            return False
        if hasattr(os, "getuid"):
            if st.st_uid != os.getuid():
                return False
            if require_private and (st.st_mode & 0o077):
                os.chmod(path, 0o700)
        return os.access(path, os.W_OK)
    except OSError:
        return False


def _ensure_writable_triton_cache_dir() -> str | None:
    """Ensure ``TRITON_CACHE_DIR`` points to a writable directory when unset."""
    existing = os.environ.get("TRITON_CACHE_DIR", "").strip()
    if existing:
        return existing
    candidates: list[tuple[str, bool]] = []
    jax_cache = os.environ.get("JAX_COMPILATION_CACHE_DIR", "").strip()
    if jax_cache and "://" not in jax_cache:
        candidates.append((os.path.join(jax_cache, "triton"), False))
    xdg = os.environ.get("XDG_CACHE_HOME", "").strip()
    base = xdg if xdg else os.path.join(os.path.expanduser("~"), ".cache")
    candidates.append((os.path.join(base, "freebindcraft", "triton"), True))
    uid = os.getuid() if hasattr(os, "getuid") else None
    tmp_root = os.environ.get("TMPDIR") or tempfile.gettempdir()
    tmp_name = f"freebindcraft_triton_{uid}" if uid is not None else "freebindcraft_triton"
    candidates.append((os.path.join(tmp_root, tmp_name), True))
    for cand, require_private in candidates:
        if _secure_writable_dir(cand, require_private=require_private):
            os.environ["TRITON_CACHE_DIR"] = cand
            return cand
    return None


def probe_cueq_tri_mul(*, run_selftest: bool | None = None) -> tuple[bool, str]:
    """Verify cuEquivariance Triton ``triangle_multiplicative_update`` forward availability."""
    from . import cuda_utils

    if importlib.util.find_spec("triton") is None and run_selftest is not False:
        reason = "triton is not installed (required for cuEquivariance Triton TriMul)"
        _record_event("val_cueq_trimul_probe", status="unavailable", reason=reason)
        return False, reason

    _ensure_writable_triton_cache_dir()
    triton_ver = cuda_utils._pkg_version("triton") or "unknown"
    dev_key = str(cuda_utils.cuda_device_info().get("device_kind") or "cpu")
    cache_key = (dev_key, triton_ver)
    if cache_key in _CUEQ_TRIMUL_SELFTEST_CACHE and run_selftest is None:
        return _CUEQ_TRIMUL_SELFTEST_CACHE[cache_key]

    try:
        cuda_utils._preload_nvidia_pip_libs()
        import cuequivariance_jax as cuex

        if not callable(getattr(cuex, "triangle_multiplicative_update", None)):
            reason = "cuequivariance_jax.triangle_multiplicative_update missing"
            _record_event("val_cueq_trimul_probe", status="unavailable", reason=reason)
            _CUEQ_TRIMUL_SELFTEST_CACHE[cache_key] = (False, reason)
            return False, reason

        should_run = run_selftest if run_selftest is not None else bool(cuda_utils._is_cuda_backend())
        if should_run:
            import jax
            import jax.numpy as jnp
            import numpy as np

            rng = np.random.default_rng(7)
            n, c = 16, 32
            x = jnp.asarray(rng.standard_normal((n, n, c)) * 0.2, dtype=jnp.bfloat16)
            mask = jnp.ones((n, n), dtype=jnp.bfloat16)
            ones = jnp.ones((c,), dtype=jnp.bfloat16)
            zeros = jnp.zeros((c,), dtype=jnp.bfloat16)
            w_in = jnp.asarray(rng.standard_normal((2 * c, c)) * 0.1, dtype=jnp.bfloat16)
            b_in = jnp.zeros((2 * c,), dtype=jnp.bfloat16)
            w_g = jnp.asarray(rng.standard_normal((2 * c, c)) * 0.1, dtype=jnp.bfloat16)
            b_g = jnp.ones((2 * c,), dtype=jnp.bfloat16)
            w_out = jnp.asarray(rng.standard_normal((c, c)) * 0.1, dtype=jnp.bfloat16)
            w_go = jnp.asarray(rng.standard_normal((c, c)) * 0.1, dtype=jnp.bfloat16)
            b_go = jnp.ones((c,), dtype=jnp.bfloat16)
            for direction in ("outgoing", "incoming"):
                with jax.ensure_compile_time_eval():
                    out = jax.jit(
                        lambda a, d=direction: cuex.triangle_multiplicative_update(
                            a,
                            direction=d,
                            mask=mask,
                            norm_in_weight=ones,
                            norm_in_bias=zeros,
                            p_in_weight=w_in,
                            p_in_bias=b_in,
                            g_in_weight=w_g,
                            g_in_bias=b_g,
                            norm_out_weight=ones,
                            norm_out_bias=zeros,
                            p_out_weight=w_out,
                            p_out_bias=zeros,
                            g_out_weight=w_go,
                            g_out_bias=b_go,
                        )
                    )(x)
                out_np = np.asarray(out, dtype=np.float32)
                if out_np.shape != (n, n, c) or not np.all(np.isfinite(out_np)):
                    reason = f"direction={direction} non-finite or bad shape {out_np.shape}"
                    _record_event("val_cueq_trimul_probe", status="failed", reason=reason)
                    _CUEQ_TRIMUL_SELFTEST_CACHE[cache_key] = (False, reason)
                    return False, reason

        _record_event("val_cueq_trimul_probe", status="available", triton=triton_ver)
        _CUEQ_TRIMUL_SELFTEST_CACHE[cache_key] = (True, "ok")
        return True, "ok"
    except Exception as exc:
        reason = f"cuequivariance_jax TriMul probe failed: {exc!r}"
        _record_event("val_cueq_trimul_probe", status="failed", reason=reason)
        _CUEQ_TRIMUL_SELFTEST_CACHE[cache_key] = (False, reason)
        return False, reason


def select_validation_tri_mul_kernel(
    *,
    validation_only: bool = False,
    requested: str | None = None,
    strict_backend: bool | None = None,
    has_cueq_tri_mul: bool | None = None,
    environ: Mapping[str, str] | None = None,
) -> str | None:
    """Select validation-only ``TriangleMultiplication`` kernel (``'val_cueq'`` or ``None`` for PG4)."""
    if not validation_only:
        return None
    mode = parse_val_kernel_mode(
        requested=requested,
        strict_backend=strict_backend,
        environ=environ,
    )
    if mode != "val_cueq":
        return None
    strict = is_strict_backend_enabled(environ=environ) if strict_backend is None else bool(strict_backend)
    if has_cueq_tri_mul is not None:
        ok, reason = bool(has_cueq_tri_mul), "injected" if has_cueq_tri_mul else "unavailable"
    else:
        ok, reason = probe_cueq_tri_mul()
    if ok:
        _record_event("val_trimul_select", mode=mode, selected="val_cueq")
        return "val_cueq"
    msg = f"Explicit {VAL_KERNEL_ENV}=val_cueq cuEquivariance Triton TriMul unavailable: {reason}"
    _record_event("val_trimul_select", mode=mode, selected=None, reason=reason, strict=strict)
    if strict:
        raise RuntimeError(f"{msg} ({STRICT_BACKEND_ENV}=1).")
    warnings.warn(f"{msg}; keeping PG4 TriangleMultiplication.", RuntimeWarning)
    return None


def enable_pallas_validation_kernels(
    *,
    require_cuda: bool = True,
    compute_capability: tuple[int, int] | None = None,
    requested: str | None = None,
    strict_backend: bool | None = None,
    has_cueq_tri_mul: bool | None = None,
    tri_mul_hook_active: bool = True,
    environ: Mapping[str, str] | None = None,
) -> dict[str, object]:
    """Configure strictly opt-in validation-only ``val_cueq`` TriMul kernel.

    Always resets active validation state before validating so a failed strict
    reconfiguration never leaves stale ``val_cueq`` active. Returns ``{}`` when
    ``BINDCRAFT_CUDA_VAL_KERNEL`` is unset/``off`` (preserving Epoch 0 / Wave 1
    defaults). When ``BINDCRAFT_CUDA_VAL_KERNEL=val_cueq`` is active, verified,
    and the TriMul dispatch hook is installed, returns ``{"val_tri_mul": "val_cueq"}``.
    """
    global _ACTIVE_VAL_TRI_MUL_BACKEND, _ACTIVE_VAL_REQUESTED_MODE, _ACTIVE_VAL_COMPUTE_CAPABILITY
    global _ACTIVE_VAL_STRICT_BACKEND, _ACTIVE_VAL_RUNTIME_DISABLED_REASON

    # Reset BEFORE parsing/probing/raising so failed strict reconfiguration never leaks stale state.
    _ACTIVE_VAL_TRI_MUL_BACKEND = None
    _ACTIVE_VAL_REQUESTED_MODE = None
    _ACTIVE_VAL_STRICT_BACKEND = None
    _ACTIVE_VAL_RUNTIME_DISABLED_REASON = None

    mode = parse_val_kernel_mode(
        requested=requested,
        strict_backend=strict_backend,
        environ=environ,
    )
    if mode is None:
        return {}

    strict = is_strict_backend_enabled(environ=environ) if strict_backend is None else bool(strict_backend)

    if not tri_mul_hook_active:
        msg = (
            f"{VAL_KERNEL_ENV}={mode} requested while TriangleMultiplication dispatch hook is disabled "
            "(FREEBINDCRAFT_CUDA_TRI_MUL=0)"
        )
        _record_event("val_trimul_hook_missing", mode=mode, strict=strict, reason=msg)
        if strict:
            raise RuntimeError(f"{msg} ({STRICT_BACKEND_ENV}=1).")
        warnings.warn(f"{msg}; leaving val_tri_mul off.", RuntimeWarning)
        return {}

    if require_cuda:
        from . import cuda_utils

        if not cuda_utils._is_cuda_backend():
            if strict:
                raise RuntimeError(
                    f"{VAL_KERNEL_ENV}={mode} requested without active NVIDIA CUDA backend ({STRICT_BACKEND_ENV}=1)."
                )
            return {}

    if compute_capability is None:
        from . import cuda_utils

        cc = cuda_utils._cuda_compute_capability()
    else:
        cc = (int(compute_capability[0]), int(compute_capability[1]))

    if cc[0] > 0 and cc[0] < 12:
        cc_str = _format_cc(cc)
        _record_event("val_cueq_pre_sm12_warning", cc=cc_str)
        warnings.warn(
            f"{VAL_KERNEL_ENV}=val_cueq enabled on {cc_str} (cc_major < 12): "
            "2-SKU benchmarks showed -6% to -13% regression on Hopper sm_90; "
            "val_cueq is recommended for Blackwell sm_12x only.",
            RuntimeWarning,
        )

    val_tm = select_validation_tri_mul_kernel(
        validation_only=True,
        requested=mode,
        strict_backend=strict_backend,
        has_cueq_tri_mul=has_cueq_tri_mul,
        environ=environ,
    )

    _ACTIVE_VAL_REQUESTED_MODE = mode
    _ACTIVE_VAL_COMPUTE_CAPABILITY = cc
    _ACTIVE_VAL_TRI_MUL_BACKEND = val_tm
    _ACTIVE_VAL_STRICT_BACKEND = None if strict_backend is None else bool(strict_backend)

    if val_tm is not None:
        return {"val_tri_mul": val_tm}
    return {}


def active_validation_tri_mul_backend() -> str | None:
    """Return active validation TriMul backend (``'val_cueq'`` or ``None``)."""
    return _ACTIVE_VAL_TRI_MUL_BACKEND


def active_validation_strict_backend(*, environ: Mapping[str, str] | None = None) -> bool:
    """Return effective strict-backend flag (explicit ``enable_pallas_validation_kernels`` override if set, else env)."""
    if _ACTIVE_VAL_STRICT_BACKEND is not None:
        return bool(_ACTIVE_VAL_STRICT_BACKEND)
    return is_strict_backend_enabled(environ=environ)


def disable_val_cueq_on_runtime_error(reason: str) -> None:
    """Record a post-trace XLA/runtime fallback event and disable ``val_cueq`` back to PG4."""
    global _ACTIVE_VAL_TRI_MUL_BACKEND, _ACTIVE_VAL_RUNTIME_DISABLED_REASON

    _ACTIVE_VAL_RUNTIME_DISABLED_REASON = str(reason)
    _record_event("val_trimul_xla_runtime_fallback", strict=False, reason=str(reason))
    _ACTIVE_VAL_TRI_MUL_BACKEND = None


def val_cueq_runtime_disabled_reason() -> str | None:
    """Return the runtime error reason if ``val_cueq`` was disabled after a permissive fallback."""
    return _ACTIVE_VAL_RUNTIME_DISABLED_REASON


def val_cueq_dispatch_seq() -> int:
    """Return per-thread monotonic count of ``val_cueq`` TriMul dispatches staged during JAX tracing."""
    return int(getattr(_VAL_CUEQ_DISPATCH_TLS, "dispatch_seq", 0))


def raise_if_strict_after_runtime_disable(*, validation_only: bool = True) -> None:
    """Raise ``RuntimeError`` when strict mode is entered after a prior permissive ``val_cueq`` disable."""
    if (
        validation_only
        and _ACTIVE_VAL_TRI_MUL_BACKEND != "val_cueq"
        and _ACTIVE_VAL_REQUESTED_MODE == "val_cueq"
        and _ACTIVE_VAL_RUNTIME_DISABLED_REASON is not None
        and active_validation_strict_backend()
    ):
        raise RuntimeError(
            f"val_cueq was previously disabled at runtime ({_ACTIVE_VAL_RUNTIME_DISABLED_REASON}); "
            f"refusing silent PG4 fallback under {STRICT_BACKEND_ENV}=1."
        )


def validation_kernel_telemetry() -> dict[str, object]:
    """Return structured validation-kernel dispatch telemetry."""
    with _VAL_TELEMETRY_LOCK:
        events = list(_VAL_TELEMETRY_EVENTS)
    return {
        "requested_mode": _ACTIVE_VAL_REQUESTED_MODE,
        "val_tri_mul": _ACTIVE_VAL_TRI_MUL_BACKEND,
        "compute_capability": _format_cc(_ACTIVE_VAL_COMPUTE_CAPABILITY),
        "strict_backend": active_validation_strict_backend(),
        "runtime_disabled_reason": _ACTIVE_VAL_RUNTIME_DISABLED_REASON,
        "events": events,
    }


def _val_trimul_min_n(*, environ: Mapping[str, str] | None = None) -> int:
    env = os.environ if environ is None else environ
    raw = str(env.get(VAL_TRIMUL_MIN_N_ENV, "")).strip()
    if not raw:
        return _DEFAULT_VAL_TRIMUL_MIN_N
    try:
        return max(1, int(raw))
    except ValueError:
        return _DEFAULT_VAL_TRIMUL_MIN_N


def _get_hk_params_in_scope(
    scope_name: str,
    specs: tuple[tuple[str, tuple[int, ...], Any, Any], ...],
) -> dict[str, Any]:
    import haiku as hk

    class _ScopedParams(hk.Module):
        def __call__(self):
            return {
                field: hk.get_parameter(field, shape, dtype, init=init)
                for field, shape, dtype, init in specs
            }

    return _ScopedParams(name=scope_name)()


def run_validation_tri_mul(tm_module, left_act, left_mask):
    """Run validation-only cuEquivariance Triton ``TriangleMultiplication`` (``val_cueq``).

    Returns ``None`` whenever ``fbc_val_only`` is ``False``/unset, when inside
    JAX AD, when ``val_cueq`` is not active, or when the tensor shape/dtype does
    not qualify (keeping PG4 for ``grad_fn``, design models, and small ``N``).
    """
    gc = getattr(tm_module, "global_config", None)
    if not is_validation_only_config(gc):
        return None
    if _has_ad_tracer(left_act, left_mask):
        if _ACTIVE_VAL_TRI_MUL_BACKEND == "val_cueq":
            _record_event(
                "val_trimul_ad_guard",
                status="blocked_ad_tracer",
                reason="Refused val_cueq TriMul dispatch inside JAX AD trace; keeping PG4",
            )
        return None
    if _ACTIVE_VAL_TRI_MUL_BACKEND != "val_cueq":
        raise_if_strict_after_runtime_disable(validation_only=True)
        return None

    import haiku as hk
    import jax.numpy as jnp
    from colabdesign.af.alphafold.model import common_modules, utils

    c = tm_module.config
    eq = str(c.equation).replace(" ", "")
    if (
        left_act.dtype not in (jnp.bfloat16, jnp.float16)
        or left_act.ndim != 3
        or int(left_act.shape[0]) != int(left_act.shape[1])
        or left_mask.ndim != 2
        or tuple(left_mask.shape) != tuple(left_act.shape[:2])
        or eq not in ("ikc,jkc->ijc", "kjc,kic->ijc")
    ):
        return None

    n = int(left_act.shape[0])
    c_in = int(left_act.shape[-1])
    c_mid = int(c.num_intermediate_channel)
    if n < _val_trimul_min_n() or c_mid != c_in:
        return None

    from . import cuda_utils

    strict = active_validation_strict_backend()
    cuda_utils._preload_nvidia_pip_libs()
    try:
        import cuequivariance_jax as cuex
    except Exception as exc:
        reason = f"import cuequivariance_jax failed during val_cueq TriMul dispatch: {exc!r}"
        _record_event("val_trimul_runtime_unavailable", strict=strict, reason=reason)
        if strict:
            raise RuntimeError(f"{reason} ({STRICT_BACKEND_ENV}=1).") from exc
        warnings.warn(f"{reason}; falling back to PG4.", RuntimeWarning)
        return None
    if not callable(getattr(cuex, "triangle_multiplicative_update", None)):
        reason = "cuequivariance_jax.triangle_multiplicative_update missing during val_cueq TriMul dispatch"
        _record_event("val_trimul_runtime_unavailable", strict=strict, reason=reason)
        if strict:
            raise RuntimeError(f"{reason} ({STRICT_BACKEND_ENV}=1).")
        warnings.warn(f"{reason}; falling back to PG4.", RuntimeWarning)
        return None

    dtype = left_act.dtype
    norm_dtype = jnp.float32 if dtype == jnp.bfloat16 else dtype
    ones = hk.initializers.Constant(1.0)
    zeros = hk.initializers.Constant(0.0)
    lin_init = common_modules.get_initializer_scale("linear", (c_in,))
    fin_in_init = common_modules.get_initializer_scale(utils.final_init(gc), (c_in,))
    fin_mid_init = common_modules.get_initializer_scale(utils.final_init(gc), (c_mid,))

    if c.fuse_projection_weights:
        norm_in = _get_hk_params_in_scope(
            "left_norm_input",
            (("scale", (c_in,), norm_dtype, ones), ("offset", (c_in,), norm_dtype, zeros)),
        )
        proj = _get_hk_params_in_scope(
            "projection",
            (("weights", (c_in, 2 * c_mid), dtype, lin_init), ("bias", (2 * c_mid,), dtype, zeros)),
        )
        gate = _get_hk_params_in_scope(
            "gate",
            (("weights", (c_in, 2 * c_mid), dtype, fin_in_init), ("bias", (2 * c_mid,), dtype, ones)),
        )
        center_norm = _get_hk_params_in_scope(
            "center_norm",
            (("scale", (c_mid,), norm_dtype, ones), ("offset", (c_mid,), norm_dtype, zeros)),
        )
        p_in_weight, p_in_bias = proj["weights"].T, proj["bias"]
        g_in_weight, g_in_bias = gate["weights"].T, gate["bias"]
    else:
        norm_in = _get_hk_params_in_scope(
            "layer_norm_input",
            (("scale", (c_in,), norm_dtype, ones), ("offset", (c_in,), norm_dtype, zeros)),
        )
        lp = _get_hk_params_in_scope(
            "left_projection",
            (("weights", (c_in, c_mid), dtype, lin_init), ("bias", (c_mid,), dtype, zeros)),
        )
        rp = _get_hk_params_in_scope(
            "right_projection",
            (("weights", (c_in, c_mid), dtype, lin_init), ("bias", (c_mid,), dtype, zeros)),
        )
        lg = _get_hk_params_in_scope(
            "left_gate",
            (("weights", (c_in, c_mid), dtype, fin_in_init), ("bias", (c_mid,), dtype, ones)),
        )
        rg = _get_hk_params_in_scope(
            "right_gate",
            (("weights", (c_in, c_mid), dtype, fin_in_init), ("bias", (c_mid,), dtype, ones)),
        )
        center_norm = _get_hk_params_in_scope(
            "center_layer_norm",
            (("scale", (c_mid,), norm_dtype, ones), ("offset", (c_mid,), norm_dtype, zeros)),
        )
        p_in_weight = jnp.concatenate([lp["weights"], rp["weights"]], axis=1).T
        p_in_bias = jnp.concatenate([lp["bias"], rp["bias"]], axis=0)
        g_in_weight = jnp.concatenate([lg["weights"], rg["weights"]], axis=1).T
        g_in_bias = jnp.concatenate([lg["bias"], rg["bias"]], axis=0)

    out_proj = _get_hk_params_in_scope(
        "output_projection",
        (("weights", (c_mid, c_in), dtype, fin_mid_init), ("bias", (c_in,), dtype, zeros)),
    )
    gating = _get_hk_params_in_scope(
        "gating_linear",
        (("weights", (c_in, c_in), dtype, fin_in_init), ("bias", (c_in,), dtype, ones)),
    )

    outgoing = eq == "ikc,jkc->ijc"
    p_in_weight_orig, p_in_bias_orig = p_in_weight, p_in_bias
    g_in_weight_orig, g_in_bias_orig = g_in_weight, g_in_bias
    if not outgoing:
        # AF2 incoming equation 'kjc,kic->ijc' assigns left->[k,j,c], right->[k,i,c],
        # opposite cuEquivariance's incoming operand order; swap projection/gate halves.
        def _swap_halves(tensor):
            half = tensor.shape[0] // 2
            return jnp.concatenate([tensor[half:], tensor[:half]], axis=0)

        p_in_weight, p_in_bias = _swap_halves(p_in_weight), _swap_halves(p_in_bias)
        g_in_weight, g_in_bias = _swap_halves(g_in_weight), _swap_halves(g_in_bias)

    try:
        updated = cuex.triangle_multiplicative_update(
            left_act,
            direction="outgoing" if outgoing else "incoming",
            mask=left_mask.astype(dtype),
            norm_in_weight=norm_in["scale"].astype(dtype),
            norm_in_bias=norm_in["offset"].astype(dtype),
            p_in_weight=p_in_weight.astype(dtype),
            p_in_bias=p_in_bias.astype(dtype),
            g_in_weight=g_in_weight.astype(dtype),
            g_in_bias=g_in_bias.astype(dtype),
            norm_out_weight=center_norm["scale"].astype(dtype),
            norm_out_bias=center_norm["offset"].astype(dtype),
            p_out_weight=out_proj["weights"].T.astype(dtype),
            p_out_bias=out_proj["bias"].astype(dtype),
            g_out_weight=gating["weights"].T.astype(dtype),
            g_out_bias=gating["bias"].astype(dtype),
        )
        _VAL_CUEQ_DISPATCH_TLS.dispatch_seq = int(getattr(_VAL_CUEQ_DISPATCH_TLS, "dispatch_seq", 0)) + 1
        return jnp.asarray(updated).astype(dtype)
    except Exception as exc:
        if strict:
            raise
        import jax

        reason = f"val_cueq TriMul backend call failed ({exc!r})"
        _record_event("val_trimul_runtime_fallback", strict=False, reason=reason)
        warnings.warn(f"{reason}; falling back to PG4 math.", RuntimeWarning)

        # Execute exact PG4 math using the already-fetched Haiku parameters so we never
        # re-enter Haiku module scopes on fallback.
        def _ln_pg4(arr, scale, offset):
            af = arr.astype(jnp.float32)
            mean = jnp.mean(af, axis=-1, keepdims=True)
            var = jnp.mean(jnp.square(af - mean), axis=-1, keepdims=True)
            return (
                (af - mean) * jax.lax.rsqrt(var + jnp.float32(1e-5)) * scale.astype(jnp.float32)
                + offset.astype(jnp.float32)
            ).astype(dtype)

        norm_act = _ln_pg4(left_act, norm_in["scale"], norm_in["offset"])
        norm_2d = norm_act.reshape((n * n, c_in))
        w_pg = jnp.concatenate([p_in_weight_orig.T, g_in_weight_orig.T], axis=1).astype(dtype)
        b_pg = jnp.concatenate([p_in_bias_orig, g_in_bias_orig], axis=0).astype(dtype)
        pg = (jnp.matmul(norm_2d, w_pg) + b_pg).reshape((n, n, 4 * c_mid))
        p_t, g_t = jnp.split(pg, 2, axis=-1)
        ab = p_t * jax.nn.sigmoid(g_t) * left_mask[..., None].astype(dtype)
        ab_t = jnp.transpose(ab, (2, 0, 1))
        a_t, b_t = ab_t[:c_mid], ab_t[c_mid:]
        if not outgoing:
            act_t = jnp.matmul(jnp.swapaxes(b_t, -1, -2), a_t)
        else:
            act_t = jnp.matmul(a_t, jnp.swapaxes(b_t, -1, -2))
        act = _ln_pg4(jnp.transpose(act_t, (1, 2, 0)), center_norm["scale"], center_norm["offset"])
        out_2d = jnp.matmul(act.reshape((n * n, c_mid)), out_proj["weights"].astype(dtype)) + out_proj["bias"].astype(dtype)
        go_2d = jax.nn.sigmoid(
            jnp.matmul(norm_2d, gating["weights"].astype(dtype)) + gating["bias"].astype(dtype)
        )
        return (out_2d * go_2d).reshape((n, n, c_in))


def reset_pallas_validation_state() -> None:
    """Clear active validation TriMul state without leaving stale flags behind."""
    global _ACTIVE_VAL_TRI_MUL_BACKEND, _ACTIVE_VAL_REQUESTED_MODE, _ACTIVE_VAL_COMPUTE_CAPABILITY
    global _ACTIVE_VAL_STRICT_BACKEND, _ACTIVE_VAL_RUNTIME_DISABLED_REASON

    _ACTIVE_VAL_TRI_MUL_BACKEND = None
    _ACTIVE_VAL_REQUESTED_MODE = None
    _ACTIVE_VAL_COMPUTE_CAPABILITY = (0, 0)
    _ACTIVE_VAL_STRICT_BACKEND = None
    _ACTIVE_VAL_RUNTIME_DISABLED_REASON = None


def snapshot_pallas_validation_state() -> dict[str, Any]:
    """Capture all mutable global state in ``af2_kernels_pallas`` for clean test isolation."""
    with _VAL_TELEMETRY_LOCK:
        events = list(_VAL_TELEMETRY_EVENTS)
    return {
        "val_tm": _ACTIVE_VAL_TRI_MUL_BACKEND,
        "req_mode": _ACTIVE_VAL_REQUESTED_MODE,
        "cc": _ACTIVE_VAL_COMPUTE_CAPABILITY,
        "strict": _ACTIVE_VAL_STRICT_BACKEND,
        "runtime_disabled_reason": _ACTIVE_VAL_RUNTIME_DISABLED_REASON,
        "dispatch_seq": int(getattr(_VAL_CUEQ_DISPATCH_TLS, "dispatch_seq", 0)),
        "events": events,
        "tm_cache": dict(_CUEQ_TRIMUL_SELFTEST_CACHE),
    }


def restore_pallas_validation_state(snap: Mapping[str, Any]) -> None:
    """Restore mutable global state captured by ``snapshot_pallas_validation_state``."""
    global _ACTIVE_VAL_TRI_MUL_BACKEND, _ACTIVE_VAL_REQUESTED_MODE, _ACTIVE_VAL_COMPUTE_CAPABILITY
    global _ACTIVE_VAL_STRICT_BACKEND, _ACTIVE_VAL_RUNTIME_DISABLED_REASON

    _ACTIVE_VAL_TRI_MUL_BACKEND = snap["val_tm"]
    _ACTIVE_VAL_REQUESTED_MODE = snap["req_mode"]
    _ACTIVE_VAL_COMPUTE_CAPABILITY = snap["cc"]
    _ACTIVE_VAL_STRICT_BACKEND = snap.get("strict", None)
    _ACTIVE_VAL_RUNTIME_DISABLED_REASON = snap.get("runtime_disabled_reason", None)
    _VAL_CUEQ_DISPATCH_TLS.dispatch_seq = int(snap.get("dispatch_seq", 0))
    with _VAL_TELEMETRY_LOCK:
        _VAL_TELEMETRY_EVENTS[:] = list(snap["events"])
    _CUEQ_TRIMUL_SELFTEST_CACHE.clear()
    _CUEQ_TRIMUL_SELFTEST_CACHE.update(snap["tm_cache"])
