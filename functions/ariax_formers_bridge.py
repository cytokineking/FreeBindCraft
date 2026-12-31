# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Lazy, fail-open bridge between FreeBindCraft v3.0.0 and standalone ``ariax-formers``.

Zero heavy top-level imports (pure Python standard library at import time) so
coordinators, CLI parsers, and repo seam checks can import this module without
initializing JAX, CUDA, TPU, Metal, or PyTorch.

Responsibilities:
  1. Unified kernel-backend selection policy (``--kernel-backend`` /
     ``FREEBINDCRAFT_KERNEL_BACKEND`` in ``{'auto', 'ariax', 'legacy', 'off'}``)
     across NVIDIA CUDA (``sm_80, sm_86, sm_89, sm_90a, sm_120a`` with automatic
     legacy cuEquivariance fallback on unsupported architectures such as B200
     ``sm_100a``), Cloud TPU (10-op Pallas Mosaic), and Apple
     Silicon Metal (preserving FreeBindCraft's ``fbc7`` + batched ``T=4`` stack
     until ``metaljax`` exports native full-trunk ``caps >= 0x4000``).
  2. Native CUDA activation via ``ariax_formers``'s ``colabdesign`` plugin without
     recursively re-wrapping ``enable_cuda_fast_kernels``.
  3. Host-side Tier-1 ``PackedModelSlabs`` injection wrapper
     (``wrap_af2_jitted_callable`` / ``wrap_af2_vmapped_callable``) closing all
     FreeBindCraft call paths that bypass stock ``AlphaFold.__call__``:
       - ``val_scan.py`` single-trunk ``jax.lax.scan`` validation (complex & monomer)
       - ``af2_loss_patches.py`` lean stopped-recycle ``prev_fn``
       - ``af2_padding.py`` rebuilt padded ``grad_fn`` / ``fn`` / ``prev_fn``
       - ``colabdesign_utils.py`` ``build_validation_fori_fn``
       - ``cuda_batched_val.py`` explicit ``jax.vmap`` validation
  4. External CUDA VMM activation tape lifecycle management
     (``release_cuda_external_tape`` before ``cf-af3``, ``tmol``, or ``omm-cuda``
     subprocesses).
"""
from __future__ import annotations

from collections.abc import Callable, Mapping
import contextlib
import functools
import importlib
import importlib.metadata
import importlib.util
import os
import sys
import warnings
from typing import Any

KERNEL_BACKEND_ENV = "FREEBINDCRAFT_KERNEL_BACKEND"
VALID_KERNEL_BACKENDS: tuple[str, ...] = ("auto", "ariax", "legacy", "off")

# CUDA compute capabilities supported by ariax-formers native Evoformer/SM engine.
# Note: Blackwell datacenter sm_100a (B200) is intentionally excluded until upstream
# adds dedicated tcgen05 kernels; FreeBindCraft auto-falls back to legacy cuEq.
SUPPORTED_CUDA_ARCHES: frozenset[tuple[int, int]] = frozenset({
    (8, 0),   # A100
    (8, 6),   # RTX A4000 / A6000 / 3090
    (8, 9),   # L40 / L40S / RTX 4090
    (9, 0),   # H100 / H200 (sm_90a)
    (12, 0),  # RTX 5090 / RTX PRO 6000 Blackwell (sm_120a)
})

# MetalJAX capability bit for M7/M8 native full-trunk Evoformer (not in fbc7 0x3ff).
CAP_METAL_NATIVE_TRUNK_T0 = 0x4000
CAP_METAL_NATIVE_TRUNK_GRAD = 0x8000

_FALSE_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})
_TRUE_VALUES = frozenset({"1", "true", "t", "yes", "y", "on"})
_LEGACY_ONLY_FLASH_PREFS = frozenset({"cueq", "cuequivariance", "cudnn"})

_ACTIVE_CUDA_ARIAX: bool = False
_ACTIVE_TPU_ARIAX: bool = False
_ACTIVE_METAL_ARIAX: bool = False
_ACTIVE_CUDA_REASON: str | None = None
_ACTIVE_TPU_REASON: str | None = None
_ACTIVE_METAL_REASON: str | None = None


def _env_map(environ: Mapping[str, str] | None) -> Mapping[str, str]:
    return os.environ if environ is None else environ


def _is_env_false(name: str, environ: Mapping[str, str] | None = None, *, default: str = "1") -> bool:
    return str(_env_map(environ).get(name, default) or "").strip().lower() in _FALSE_VALUES


def _is_env_true(name: str, environ: Mapping[str, str] | None = None, *, default: str = "0") -> bool:
    return str(_env_map(environ).get(name, default) or "").strip().lower() in _TRUE_VALUES


def parse_kernel_backend(
    raw: str | None = None,
    *,
    environ: Mapping[str, str] | None = None,
    strict: bool = False,
) -> str:
    """Parse ``--kernel-backend`` / ``FREEBINDCRAFT_KERNEL_BACKEND`` into canonical token."""
    env = _env_map(environ)
    val = raw if raw is not None else env.get(KERNEL_BACKEND_ENV)
    if val is None or str(val).strip() == "":
        return "auto"
    norm = str(val).strip().lower()
    if norm in VALID_KERNEL_BACKENDS:
        return norm
    if norm in ("ariax-formers", "ariax_formers", "afm", "native"):
        return "ariax"
    if norm in ("cueq", "v2", "v28", "v2.8", "stock_fast"):
        return "legacy"
    if norm in ("none", "disabled", "0", "false"):
        return "off"
    if strict:
        raise ValueError(
            f"Unsupported kernel backend {val!r}; expected one of {VALID_KERNEL_BACKENDS}."
        )
    warnings.warn(
        f"Unrecognized {KERNEL_BACKEND_ENV}={val!r}; falling back to 'auto'.",
        RuntimeWarning,
    )
    return "auto"


def is_ariax_formers_installed() -> bool:
    """Return True when the ``ariax_formers`` Python package can be found without importing it."""
    if "ariax_formers" in sys.modules:
        return sys.modules["ariax_formers"] is not None
    try:
        return importlib.util.find_spec("ariax_formers") is not None
    except Exception:
        return False


def is_ariax_tpu_installed() -> bool:
    """Return True when ``ariax_formers.tpu`` subpackage can be found without importing JAX."""
    if not is_ariax_formers_installed():
        return False
    if "ariax_formers.tpu" in sys.modules:
        return sys.modules["ariax_formers.tpu"] is not None
    try:
        return importlib.util.find_spec("ariax_formers.tpu") is not None
    except Exception:
        return False


def is_ariax_metal_installed() -> bool:
    """Return True when ``ariax_formers.metal`` subpackage can be found without importing JAX."""
    if not is_ariax_formers_installed():
        return False
    if "ariax_formers.metal" in sys.modules:
        return sys.modules["ariax_formers.metal"] is not None
    try:
        return importlib.util.find_spec("ariax_formers.metal") is not None
    except Exception:
        return False


def ariax_formers_version() -> str | None:
    """Return installed ``ariax-formers`` package version string, or ``None``."""
    try:
        return importlib.metadata.version("ariax-formers")
    except Exception:
        pass
    mod = sys.modules.get("ariax_formers")
    if mod is not None:
        ver = getattr(mod, "__version__", None)
        if ver:
            return str(ver)
    return None


def is_cuda_arch_supported(cc: tuple[int, int] | None) -> bool:
    """Return True iff CUDA compute capability ``(major, minor)`` is supported by ``ariax-formers``."""
    if cc is None or len(cc) < 2:
        return False
    try:
        pair = (int(cc[0]), int(cc[1]))
    except (TypeError, ValueError):
        return False
    return pair in SUPPORTED_CUDA_ARCHES


def afm_env_disabled(environ: Mapping[str, str] | None = None) -> bool:
    """Return True when ``AFM_DISABLE=1`` or ``AFM_NATIVE_TRUNK=0`` disables ``ariax-formers``."""
    env = _env_map(environ)
    if _is_env_true("AFM_DISABLE", env, default="0"):
        return True
    raw_nt = env.get("AFM_NATIVE_TRUNK")
    if raw_nt is not None and str(raw_nt).strip().lower() in _FALSE_VALUES:
        return True
    return False


def resolve_cuda_kernel_backend(
    *,
    cc: tuple[int, int] | None = None,
    has_ariax_pkg: bool | None = None,
    environ: Mapping[str, str] | None = None,
    fast_kernels_enabled: bool = True,
) -> tuple[str, str]:
    """Resolve effective CUDA kernel backend ``('ariax' | 'legacy' | 'off', reason)``.

    Pure stdlib (no JAX/CUDA init). Honors:
      - ``--no-fast-kernels`` / ``FREEBINDCRAFT_CUDA_FAST_KERNELS=0`` / ``--kernel-backend off``
      - explicit ``FREEBINDCRAFT_KERNEL_BACKEND=legacy`` or ``ariax``
      - explicit legacy ``FREEBINDCRAFT_CUDA_FLASH_ATTN=cueq|cudnn|0`` under ``auto``
      - ``AFM_DISABLE=1`` / ``AFM_NATIVE_TRUNK=0`` / ``AFM_BACKEND`` mismatch
      - CUDA compute capability membership in ``SUPPORTED_CUDA_ARCHES`` (auto-fallback to
        ``legacy`` on ``sm_100a`` B200 or Volta/Turing).
    """
    env = _env_map(environ)
    req = parse_kernel_backend(environ=env)
    if (
        not fast_kernels_enabled
        or req == "off"
        or _is_env_true("FREEBINDCRAFT_NO_FAST_KERNELS", env, default="0")
        or _is_env_false("FREEBINDCRAFT_CUDA_FAST_KERNELS", env, default="1")
    ):
        return "off", "fast_kernels_disabled"

    if req == "legacy":
        return "legacy", "explicit_legacy"

    installed = is_ariax_formers_installed() if has_ariax_pkg is None else bool(has_ariax_pkg)

    if req == "ariax":
        if not installed:
            return "ariax", "missing_ariax_formers_package"
        if afm_env_disabled(env):
            return "ariax", "afm_disabled_by_env"
        if cc is not None and cc != (0, 0) and not is_cuda_arch_supported(cc):
            return "ariax", f"unsupported_cuda_arch_sm_{cc[0]}{cc[1]}"
        return "ariax", "explicit_ariax"

    # req == "auto"
    if not installed:
        return "legacy", "ariax_formers_not_installed"
    if afm_env_disabled(env):
        return "legacy", "afm_disabled_by_env"
    afm_be = str(env.get("AFM_BACKEND") or "").strip().lower()
    if afm_be and afm_be not in ("auto", "cuda"):
        return "legacy", f"afm_backend_{afm_be}"
    flash_pref = str(env.get("FREEBINDCRAFT_CUDA_FLASH_ATTN") or "").strip().lower()
    if flash_pref in _LEGACY_ONLY_FLASH_PREFS or flash_pref in _FALSE_VALUES:
        return "legacy", f"explicit_flash_pref_{flash_pref}"
    if cc is not None and cc != (0, 0) and not is_cuda_arch_supported(cc):
        return "legacy", f"unsupported_cuda_arch_sm_{cc[0]}{cc[1]}"
    return "ariax", "auto_ariax_cuda"


# Cloud TPU generations that auto-select ariax-formers Pallas Mosaic in ``auto`` mode.
# With full ariax-formers (10 fused TPU ops, ceil32/ceil8 tpu_align32 padding, and
# remat tiers), all three Cloud TPU generations (v5e, v5p, and Trillium v6e) eliminate
# cold-compile blowup (~58-87s) and deliver 1.23x-1.62x faster AF2 steps plus
# end-to-end C406/P218 speedups (+9.6% to +14.4% C406) with exact parity
# (ΔpLDDT <= 0.00018, padded tail grad = 0.0).
AUTO_TPU_ARIAX_PREFIXES: tuple[str, ...] = ("v5", "v6", "v7")


def is_tpu_chip_auto_ariax(chip_version: str | None) -> bool:
    """Return True when a Cloud TPU chip version should auto-enable ``ariax-formers`` Mosaic."""
    if chip_version is None:
        return True
    norm = str(chip_version).strip().lower()
    if not norm:
        return True
    return norm.startswith(AUTO_TPU_ARIAX_PREFIXES)


def resolve_tpu_kernel_backend(
    *,
    chip_version: str | None = None,
    has_ariax_tpu: bool | None = None,
    environ: Mapping[str, str] | None = None,
    fast_kernels_enabled: bool = True,
) -> tuple[str, str]:
    """Resolve effective Cloud TPU kernel backend ``('ariax' | 'legacy' | 'off', reason)``."""
    env = _env_map(environ)
    req = parse_kernel_backend(environ=env)
    if (
        not fast_kernels_enabled
        or req == "off"
        or _is_env_true("FREEBINDCRAFT_NO_FAST_KERNELS", env, default="0")
        or _is_env_false("FREEBINDCRAFT_TPU_FAST_KERNELS", env, default="1")
    ):
        return "off", "fast_kernels_disabled"

    if req == "legacy":
        return "legacy", "explicit_legacy"

    installed = is_ariax_tpu_installed() if has_ariax_tpu is None else bool(has_ariax_tpu)
    if req == "ariax":
        if not installed:
            return "ariax", "missing_ariax_formers_tpu"
        if _is_env_true("AFM_DISABLE", env, default="0"):
            return "ariax", "afm_disabled_by_env"
        return "ariax", "explicit_ariax"

    # req == "auto"
    if not installed:
        return "legacy", "ariax_formers_tpu_not_installed"
    if _is_env_true("AFM_DISABLE", env, default="0"):
        return "legacy", "afm_disabled_by_env"
    afm_be = str(env.get("AFM_BACKEND") or "").strip().lower()
    if afm_be and afm_be not in ("auto", "tpu"):
        return "legacy", f"afm_backend_{afm_be}"
    if not is_tpu_chip_auto_ariax(chip_version):
        norm_chip = str(chip_version or "").strip().lower()
        return "legacy", f"tpu_chip_{norm_chip}_prefers_legacy_pallas"
    return "ariax", "auto_ariax_tpu"


def resolve_metal_kernel_backend(
    *,
    caps: int = 0,
    has_ariax_metal: bool | None = None,
    environ: Mapping[str, str] | None = None,
    fast_kernels_enabled: bool = True,
) -> tuple[str, str]:
    """Resolve effective Apple Silicon Metal kernel backend ``('ariax' | 'legacy' | 'off', reason)``.

    FreeBindCraft's ``fbc7`` Metal stack (``caps=0x3ff``) includes exclusive batched
    ``T=4`` design/validation and unified-memory guards; ``ariax-formers`` M7/M8
    native full-trunk hooks only activate when ``metaljax`` advertises native trunk
    capability bits (``caps & (0x4000 | 0x8000)``).
    """
    env = _env_map(environ)
    req = parse_kernel_backend(environ=env)
    if (
        not fast_kernels_enabled
        or req == "off"
        or _is_env_true("FREEBINDCRAFT_NO_FAST_KERNELS", env, default="0")
        or _is_env_false("FREEBINDCRAFT_METAL_FAST_KERNELS", env, default="1")
    ):
        return "off", "fast_kernels_disabled"

    if req == "legacy":
        return "legacy", "explicit_legacy"

    has_m7_m8 = bool(int(caps) & (CAP_METAL_NATIVE_TRUNK_T0 | CAP_METAL_NATIVE_TRUNK_GRAD))
    installed = is_ariax_metal_installed() if has_ariax_metal is None else bool(has_ariax_metal)
    if not installed:
        return "legacy", "ariax_formers_metal_not_installed"
    if _is_env_true("AFM_DISABLE", env, default="0"):
        return "legacy", "afm_disabled_by_env"
    if not has_m7_m8:
        return "legacy", f"metaljax_caps_0x{int(caps):x}_below_m7_m8_trunk"
    return "ariax", "metal_m7_m8_native_trunk"


def ariax_formers_cache_tag(*, platform: str = "cuda", environ: Mapping[str, str] | None = None) -> str:
    """Return a compact XLA cache-namespace tag capturing version, package digest, and tape mode."""
    ver = str(ariax_formers_version() or "dev").replace("/", "_")
    digest = ""
    try:
        spec = importlib.util.find_spec("ariax_formers")
        origin = getattr(spec, "origin", None) if spec is not None else None
        if origin and os.path.isfile(origin):
            import hashlib

            pkg_dir = os.path.dirname(origin)
            h = hashlib.sha256()
            for rel in (
                "__init__.py",
                os.path.join("af2", "__init__.py"),
                os.path.join("cuda", "backend.py"),
                os.path.join("tpu", "backend.py"),
                os.path.join("tpu", "_accel_tpu.py"),
                os.path.join("metal", "backend.py"),
            ):
                p = os.path.join(pkg_dir, rel)
                if os.path.isfile(p):
                    with open(p, "rb") as fh:
                        h.update(fh.read(65536))
            digest = f"-{h.hexdigest()[:8]}"
    except Exception:
        digest = ""
    suffix = ""
    if platform == "cuda":
        env = _env_map(environ)
        raw_tape = str(env.get("AFM_EXTERNAL_TAPE") or "1").strip().lower()
        tape_tag = "tape0" if raw_tape in _FALSE_VALUES else "tape1"
        suffix = f"_{tape_tag}"
    return f"afm-{ver}{digest}{suffix}"


def should_disable_sm90_extra_fast(
    cc: tuple[int, int] | None,
    *,
    environ: Mapping[str, str] | None = None,
) -> bool:
    """Return True on Hopper ``sm_90a`` when user has not overridden ``AFM_SM90_EXTRA_FAST``.

    On Hopper (``sm_90a``), ``AFM_SM90_EXTRA_FAST=1`` triggers an upstream invalid-argument
    failure in Extra-MSA during monomer validation (``opm_first=0``) for intermediate
    complex lengths ``256 < L < 512`` (for example, CA2 ``C406``). Disabling only
    ``AFM_SM90_EXTRA_FAST`` keeps native CUDA Extra-MSA active across all lengths.
    """
    if cc is None or len(cc) < 2:
        return False
    try:
        if (int(cc[0]), int(cc[1])) != (9, 0):
            return False
    except (TypeError, ValueError):
        return False
    env = _env_map(environ)
    return not bool(str(env.get("AFM_SM90_EXTRA_FAST") or "").strip())


def should_disable_xla_preallocate_for_ariax_cuda(
    *,
    kernel_mode: str | None = None,
    cc: tuple[int, int] | None = None,
    has_ariax_pkg: bool | None = None,
    environ: Mapping[str, str] | None = None,
) -> bool:
    """Return True when CUDA worker env should set ``XLA_PYTHON_CLIENT_PREALLOCATE=false``.

    ``ariax-formers``'s CUDA VMM external activation tape (``AFM_EXTERNAL_TAPE=1``,
    saving ~18.2 GiB VRAM on long complexes) requires free physical VRAM outside XLA's
    upfront BFC preallocation. Never overrides an explicit user
    ``XLA_PYTHON_CLIENT_PREALLOCATE`` or ``XLA_CLIENT_PREALLOCATE`` setting, or an
    explicit ``AFM_EXTERNAL_TAPE=0`` disable.
    """
    env = _env_map(environ)
    for key in ("XLA_PYTHON_CLIENT_PREALLOCATE", "XLA_CLIENT_PREALLOCATE"):
        if str(env.get(key) or "").strip():
            return False
    raw_tape = env.get("AFM_EXTERNAL_TAPE")
    if raw_tape is not None and str(raw_tape).strip().lower() in _FALSE_VALUES:
        return False
    if kernel_mode is not None:
        return str(kernel_mode) == "ariax_o2"
    choice, reason = resolve_cuda_kernel_backend(
        cc=cc,
        has_ariax_pkg=has_ariax_pkg,
        environ=env,
    )
    return choice == "ariax" and reason in ("auto_ariax_cuda", "explicit_ariax")


# ---------------------------------------------------------------------------
# Active runtime state queries & policy signature tokens
# ---------------------------------------------------------------------------


def is_cuda_ariax_active() -> bool:
    return bool(_ACTIVE_CUDA_ARIAX)


def is_tpu_ariax_active() -> bool:
    return bool(_ACTIVE_TPU_ARIAX)


def is_metal_ariax_active() -> bool:
    return bool(_ACTIVE_METAL_ARIAX)


def set_cuda_ariax_active(active: bool, reason: str | None = None) -> None:
    global _ACTIVE_CUDA_ARIAX, _ACTIVE_CUDA_REASON
    _ACTIVE_CUDA_ARIAX = bool(active)
    _ACTIVE_CUDA_REASON = reason


def set_tpu_ariax_active(active: bool, reason: str | None = None) -> None:
    global _ACTIVE_TPU_ARIAX, _ACTIVE_TPU_REASON
    _ACTIVE_TPU_ARIAX = bool(active)
    _ACTIVE_TPU_REASON = reason


def set_metal_ariax_active(active: bool, reason: str | None = None) -> None:
    global _ACTIVE_METAL_ARIAX, _ACTIVE_METAL_REASON
    _ACTIVE_METAL_ARIAX = bool(active)
    _ACTIVE_METAL_REASON = reason


def resolve_policy_signature_token(
    *,
    is_cuda: bool = False,
    is_tpu: bool = False,
    is_metal: bool = False,
    environ: Mapping[str, str] | None = None,
) -> tuple[str, str | None, str, str]:
    """Return canonical cache-invalidation token for ``val_scan`` policy signatures."""
    env = _env_map(environ)
    if is_cuda:
        choice, _ = resolve_cuda_kernel_backend(environ=env)
        active = choice == "ariax" if environ is not None else (choice == "ariax" and _ACTIVE_CUDA_ARIAX)
        mode_tag = "ariax_cuda" if active else choice
        fp8_tok = "fp8" if str(env.get("AFM_FP8", "0")) == "1" else "bf16"
        tape_tok = "exttape" if not _is_env_false("AFM_EXTERNAL_TAPE", env, default="1") else "notape"
        return (mode_tag, ariax_formers_version() if active else None, fp8_tok, tape_tok)
    if is_tpu:
        choice, _ = resolve_tpu_kernel_backend(environ=env)
        active = choice == "ariax" if environ is not None else (choice == "ariax" and _ACTIVE_TPU_ARIAX)
        mode_tag = "ariax_tpu" if active else choice
        return (mode_tag, ariax_formers_version() if active else None, "bf16", "tpu")
    if is_metal:
        req = parse_kernel_backend(environ=env)
        if req == "off":
            mode_tag = "off"
        elif req == "legacy":
            mode_tag = "legacy"
        elif _ACTIVE_METAL_ARIAX or (environ is not None and req == "ariax"):
            mode_tag = "ariax_metal"
        else:
            mode_tag = "legacy"
        return (mode_tag, ariax_formers_version() if mode_tag == "ariax_metal" else None, "bf16", "metal")
    return ("none", None, "none", "none")


# ---------------------------------------------------------------------------
# CUDA Activation & External Tape Lifecycle
# ---------------------------------------------------------------------------


def unpatch_colabdesign_plugin_if_active() -> bool:
    """Defensively unpatch ``ariax-formers``'s ``colabdesign`` plugin if already loaded and active.

    Pure ``sys.modules`` check (zero eager imports of ``ariax_formers`` or JAX).
    Handles pre-1.1.0 ``ariax-formers`` ``.pth`` autoloaders or scripts that import
    ``colabdesign`` before ``functions``.
    """
    plugins_mod = sys.modules.get("ariax_formers.plugins")
    if plugins_mod is None:
        return False
    try:
        cd_plugin = plugins_mod.get_plugin("colabdesign")
        if getattr(cd_plugin, "active", False):
            cd_plugin.unpatch()
            return True
    except Exception:
        pass
    return False


def activate_cuda_ariax_formers(
    *,
    cc: tuple[int, int] | None = None,
    strict: bool = False,
    environ: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """Activate ``ariax-formers`` native CUDA Evoformer + StructureModule on ColabDesign.

    Patches ``colabdesign`` directly (NOT ``freebindcraft`` plugin) so
    ``enable_cuda_fast_kernels()`` owns orchestration without recursive wrapping.
    Returns a structured status dict with ``active: bool``.
    """
    env = _env_map(environ)
    choice, reason = resolve_cuda_kernel_backend(cc=cc, environ=env)
    explicit_ariax = parse_kernel_backend(environ=env) == "ariax"
    eff_strict = bool(strict or explicit_ariax)

    if choice != "ariax" or reason not in ("auto_ariax_cuda", "explicit_ariax"):
        set_cuda_ariax_active(False, reason)
        if choice != "ariax":
            unpatch_colabdesign_plugin_if_active()
        if explicit_ariax and choice == "ariax":
            raise RuntimeError(
                f"--kernel-backend ariax requested on CUDA, but ariax-formers is unavailable ({reason}). "
                "Install ariax-formers or pass --kernel-backend legacy (or auto)."
            )
        return {"active": False, "backend": choice, "reason": reason}

    # Enable external VMM activation tape by default unless user explicitly opted out.
    # Default AFM_CMDBUF=0 unless user explicitly opts in via AFM_CMDBUF:
    # FreeBindCraft's pipelined design_loop + multi-model switching + AFM_EXTERNAL_TAPE=1 hits
    # CUDA_ERROR_GRAPH_EXEC_UPDATE_FAILURE inside XLA's CUDA graph command buffer replay on
    # both w=1 and co-tenant w>=2 workers when AFM_CMDBUF=1, whereas eager FFI dispatch
    # (AFM_CMDBUF=0) eliminates the crash and improves MPS/co-tenant kernel interleaving.
    if environ is None:
        os.environ.setdefault("AFM_BACKEND", "cuda")
        os.environ.setdefault("AFM_EXTERNAL_TAPE", "1")
        if not str(os.environ.get("AFM_CMDBUF") or "").strip():
            os.environ["AFM_CMDBUF"] = "0"
        if should_disable_sm90_extra_fast(cc, environ=os.environ):
            os.environ["AFM_SM90_EXTRA_FAST"] = "0"

    try:
        plugins_mod = importlib.import_module("ariax_formers.plugins")
        cd_plugin = plugins_mod.get_plugin("colabdesign")
        if cd_plugin.active and hasattr(cd_plugin, "reapply_on_top"):
            patch_res = cd_plugin.reapply_on_top(strict=eff_strict)
        else:
            patch_res = cd_plugin.patch(strict=eff_strict)
    except Exception as exc:
        set_cuda_ariax_active(False, f"patch_error:{type(exc).__name__}")
        if eff_strict:
            raise RuntimeError(f"Failed to activate ariax-formers CUDA engine: {exc}") from exc
        warnings.warn(
            f"ariax-formers CUDA activation failed ({exc!r}); falling back to FreeBindCraft legacy CUDA kernels.",
            RuntimeWarning,
        )
        return {"active": False, "backend": "legacy", "reason": f"patch_error:{type(exc).__name__}"}

    if not getattr(patch_res, "active", False):
        pr_reason = str(getattr(patch_res, "reason", "inactive"))
        set_cuda_ariax_active(False, pr_reason)
        if eff_strict:
            raise RuntimeError(
                f"ariax-formers CUDA plugin did not activate ({pr_reason}). "
                "Verify CUDA driver/toolkit and ariax-formers installation, or pass --kernel-backend legacy."
            )
        warnings.warn(
            f"ariax-formers CUDA plugin inactive ({pr_reason}); falling back to FreeBindCraft legacy CUDA kernels.",
            RuntimeWarning,
        )
        return {"active": False, "backend": "legacy", "reason": pr_reason}

    # Verify native CUDA FFI library loads/compiles cleanly before advertising active.
    arch_tag = None
    try:
        af2_mod = importlib.import_module("ariax_formers.af2")
        _lib, arch_tag, _dev_ord = af2_mod.ensure_trunk_registered(cc=cc)
    except Exception as exc:
        try:
            cd_plugin.unpatch()
        except Exception:
            pass
        set_cuda_ariax_active(False, f"native_load_error:{type(exc).__name__}")
        if eff_strict:
            raise RuntimeError(
                f"ariax-formers native CUDA trunk library failed to load/compile: {exc}"
            ) from exc
        warnings.warn(
            f"ariax-formers native CUDA library unavailable ({exc!r}); falling back to legacy CUDA kernels.",
            RuntimeWarning,
        )
        return {"active": False, "backend": "legacy", "reason": f"native_load_error:{type(exc).__name__}"}

    set_cuda_ariax_active(True, "active")
    return {
        "active": True,
        "backend": "ariax",
        "reason": "active",
        "version": ariax_formers_version(),
        "arch": str(arch_tag) if arch_tag else None,
        "external_tape": not _is_env_false("AFM_EXTERNAL_TAPE", env, default="1"),
        "patched_symbols": tuple(getattr(patch_res, "patched_symbols", ()) or ()),
    }


def release_cuda_external_tape() -> bool:
    """Release ``ariax-formers``'s CUDA VMM external tape pool before external GPU subprocesses.

    Safe no-op when ``ariax-formers`` is inactive or not loaded. Never imports JAX/CUDA
    eagerly if ``ariax_formers.af2`` / ``ariax_formers.jax.trunk_ops`` have not been loaded.
    """
    af2_mod = sys.modules.get("ariax_formers.af2")
    trunk_mod = sys.modules.get("ariax_formers.jax.trunk_ops")
    if not _ACTIVE_CUDA_ARIAX and af2_mod is None and trunk_mod is None:
        return False
    if af2_mod is None and _ACTIVE_CUDA_ARIAX:
        try:
            af2_mod = importlib.import_module("ariax_formers.af2")
        except Exception:
            af2_mod = None
    release_fn = getattr(af2_mod, "release_external_tape_pool", None) if af2_mod is not None else None
    if not callable(release_fn) and trunk_mod is not None:
        release_fn = getattr(trunk_mod, "release_external_tape_pool", None)
    if not callable(release_fn):
        return False
    try:
        release_fn()
        return True
    except Exception:
        return False


def create_af2_runtime(
    *,
    backend: str | None = None,
    precision: str | None = None,
    bindings: Any = None,
    reference: bool = False,
    options: Mapping[str, Any] | None = None,
) -> Any:
    """Resolve an ``ariax_formers.af2.Af2Runtime`` via the public direct AF2 API."""
    af2_mod = importlib.import_module("ariax_formers.af2")
    return af2_mod.create_runtime(
        backend=backend,
        precision=precision,
        bindings=bindings,
        reference=reference,
        options=options,
    )


# ---------------------------------------------------------------------------
# Host-side Tier-1 Slab Injection for val_scan / prev_fn / af2_padding / fori / vmap
# ---------------------------------------------------------------------------


def host_prepare_af2_slabs(
    model_params: Any,
    inputs: Any = None,
    *,
    cfg: Any = None,
    gc: Any = None,
    strict: bool = False,
) -> tuple[bool, Any, Any, Any]:
    """Host-side Tier-1 slab prepacking for CUDA and Metal native full-trunk engines.

    Returns ``(ok, slabs, pair_steps, extra_empty)``. Returns ``(False, None, None, None)``
    whenever neither CUDA nor Metal ``ariax-formers`` native trunk is active,
    ``model_params`` is already traced, or an outer slab scope is already active.
    """
    if not (_ACTIVE_CUDA_ARIAX or _ACTIVE_METAL_ARIAX):
        return False, None, None, None
    if not isinstance(model_params, Mapping) or not model_params:
        return False, None, None, None
    if _ACTIVE_METAL_ARIAX and not _ACTIVE_CUDA_ARIAX:
        from . import ariax_metal_bridge

        return ariax_metal_bridge.host_prepare_metal_slabs(
            model_params, inputs, cfg=cfg, gc=gc
        )
    try:
        af2_mod = importlib.import_module("ariax_formers.af2")
    except Exception:
        return False, None, None, None
    return af2_mod.prepare_host_slabs(
        model_params,
        inputs,
        cfg=cfg,
        gc=gc,
        strict=strict,
        plugin_name="freebindcraft",
    )


@contextlib.contextmanager
def enter_af2_slab_trace_scope(
    slabs: Any,
    pair_steps: Any = None,
    extra_empty: Any = None,
    *,
    stopped_recycle: bool = False,
):
    """Bind CUDA or Metal ``ariax-formers`` slab scope inside a JITted/vmapped AF2 trace."""
    if slabs is None:
        yield
        return
    if _ACTIVE_METAL_ARIAX and (type(slabs).__name__ == "MetalModelSlabs" or not _ACTIVE_CUDA_ARIAX):
        from . import ariax_metal_bridge

        with ariax_metal_bridge.enter_metal_slab_trace_scope(
            slabs, extra_empty, stopped_recycle=stopped_recycle
        ):
            yield
        return
    try:
        af2_mod = importlib.import_module("ariax_formers.af2")
    except Exception:
        yield
        return
    with af2_mod.slab_trace_scope(
        slabs,
        pair_steps,
        extra_empty,
        stopped_recycle=bool(stopped_recycle),
    ):
        yield


class _SlabAwareCompiled:
    """Wrap an AOT-compiled slab-scoped JAX executable so callers keep the original arity."""

    def __init__(self, compiled: Any, parent: "_SlabAwareJitWrapper") -> None:
        self._compiled = compiled
        self._parent = parent

    def __call__(self, *args: Any) -> Any:
        ok, slabs, pair_steps, extra_empty = self._parent._prepare(args)
        if not ok:
            raise RuntimeError(
                "Slab-scoped AOT compiled executable invoked without preparable AF2 slabs."
            )
        return self._compiled(*args, slabs, pair_steps, extra_empty)

    def __getattr__(self, name: str) -> Any:
        return getattr(self._compiled, name)


class _SlabAwareLowered:
    """Wrap a lowered slab-scoped JAX computation so .compile() preserves original call arity."""

    def __init__(self, lowered: Any, parent: "_SlabAwareJitWrapper") -> None:
        self._lowered = lowered
        self._parent = parent

    def compile(self, *args: Any, **kwargs: Any) -> _SlabAwareCompiled:
        return _SlabAwareCompiled(self._lowered.compile(*args, **kwargs), self._parent)

    def __getattr__(self, name: str) -> Any:
        return getattr(self._lowered, name)


class _SlabAwareJitWrapper:
    """Host-level wrapper injecting Tier-1 ``PackedModelSlabs`` into a JITted AF2 callable.

    Supports both direct invocation ``wrapper(*args)`` and ``wrapper.lower(*args)``
    (required by ``runtime_lifecycle.precompile_af_model_fn`` and
    ``af2_padding._wrap_validated_jit``), plus ``clear_cache()`` and ``_cache_size()``.
    """

    def __init__(
        self,
        raw_fn: Callable[..., Any],
        *,
        cfg: Any = None,
        gc: Any = None,
        stopped_recycle: bool = False,
        model_params_idx: int = 1,
        inputs_idx: int = 2,
        jax_mod: Any = None,
    ) -> None:
        self._raw_fn = raw_fn
        self._cfg = cfg
        self._gc = gc
        self._stopped_recycle = bool(stopped_recycle)
        self._model_params_idx = int(model_params_idx)
        self._inputs_idx = int(inputs_idx)
        self._jax_mod = jax_mod
        self._scoped_jit: Any = None
        self._fallback_jit: Any = None
        self.__wrapped__ = raw_fn
        self.__name__ = getattr(raw_fn, "__name__", "_slab_aware_af2_fn")
        self.__qualname__ = getattr(raw_fn, "__qualname__", self.__name__)
        self._fbc_slab_aware_jit = True

    def _get_jax(self):
        if self._jax_mod is not None:
            return self._jax_mod
        import jax

        self._jax_mod = jax
        return jax

    def _get_scoped_jit(self):
        if self._scoped_jit is None:
            raw_fn = self._raw_fn
            stopped = self._stopped_recycle

            def _scoped(*call_args_and_slabs):
                call_args = call_args_and_slabs[:-3]
                slabs, pair_steps, extra_empty = call_args_and_slabs[-3:]
                with enter_af2_slab_trace_scope(
                    slabs, pair_steps, extra_empty, stopped_recycle=stopped
                ):
                    return raw_fn(*call_args)

            self._scoped_jit = self._get_jax().jit(_scoped)
        return self._scoped_jit

    def _get_fallback_jit(self):
        if self._fallback_jit is None:
            self._fallback_jit = self._get_jax().jit(self._raw_fn)
        return self._fallback_jit

    def _prepare(self, args: tuple[Any, ...]) -> tuple[bool, Any, Any, Any]:
        if len(args) <= self._model_params_idx:
            return False, None, None, None
        mp = args[self._model_params_idx]
        inp = args[self._inputs_idx] if len(args) > self._inputs_idx else None
        return host_prepare_af2_slabs(mp, inp, cfg=self._cfg, gc=self._gc)

    def __call__(self, *args: Any) -> Any:
        ok, slabs, pair_steps, extra_empty = self._prepare(args)
        if not ok:
            return self._get_fallback_jit()(*args)
        return self._get_scoped_jit()(*args, slabs, pair_steps, extra_empty)

    def lower(self, *args: Any):
        ok, slabs, pair_steps, extra_empty = self._prepare(args)
        if not ok:
            return self._get_fallback_jit().lower(*args)
        lowered = self._get_scoped_jit().lower(*args, slabs, pair_steps, extra_empty)
        return _SlabAwareLowered(lowered, self)

    def clear_cache(self) -> None:
        for fn in (self._scoped_jit, self._fallback_jit):
            if fn is not None and callable(getattr(fn, "clear_cache", None)):
                fn.clear_cache()

    def _cache_size(self) -> int:
        total = 0
        for fn in (self._scoped_jit, self._fallback_jit):
            if fn is not None and callable(getattr(fn, "_cache_size", None)):
                total += int(fn._cache_size())
        return total


def wrap_af2_jitted_callable(
    raw_fn: Callable[..., Any],
    *,
    cfg: Any = None,
    gc: Any = None,
    stopped_recycle: bool = False,
    model_params_idx: int = 1,
    inputs_idx: int = 2,
    jax_mod: Any = None,
) -> Callable[..., Any]:
    """Return a JITted AF2 callable that injects ``ariax-formers`` slabs when active.

    When ``ariax-formers`` CUDA is inactive, returns plain ``jax.jit(raw_fn)`` with
    zero wrapper overhead.
    """
    if not (_ACTIVE_CUDA_ARIAX or _ACTIVE_METAL_ARIAX):
        if jax_mod is None:
            import jax as jax_mod
        return jax_mod.jit(raw_fn)
    return _SlabAwareJitWrapper(
        raw_fn,
        cfg=cfg,
        gc=gc,
        stopped_recycle=stopped_recycle,
        model_params_idx=model_params_idx,
        inputs_idx=inputs_idx,
        jax_mod=jax_mod,
    )


def wrap_af2_vmapped_callable(
    single_fn: Callable[..., Any],
    *,
    cfg: Any = None,
    gc: Any = None,
    in_axes: tuple[Any, ...] = (0, None, None, None, 0),
    stopped_recycle: bool = False,
    jax_mod: Any = None,
) -> Callable[..., Any]:
    """Return ``jax.jit(jax.vmap(single_fn, in_axes=...))`` with slab injection when active.

    Preserves exact 5-arg call & ``.lower(...)`` signature
    ``(params_b, model_params, shared_inputs, init_prev, keys_b)`` while threading
    unbatched ``(slabs, pair_steps, extra_empty)`` with ``in_axes=None`` into the
    vmapped body when ``ariax-formers`` CUDA or Metal M7/M8 is active.
    """
    if jax_mod is None:
        import jax as jax_mod

    if not (_ACTIVE_CUDA_ARIAX or _ACTIVE_METAL_ARIAX):
        return jax_mod.jit(jax_mod.vmap(single_fn, in_axes=in_axes))

    def _scoped_single(params, model_params, shared_inputs, init_prev, keys_arr, slabs, pair_steps, extra_empty):
        with enter_af2_slab_trace_scope(
            slabs, pair_steps, extra_empty, stopped_recycle=stopped_recycle
        ):
            return single_fn(params, model_params, shared_inputs, init_prev, keys_arr)

    vmapped_scoped = jax_mod.jit(jax_mod.vmap(_scoped_single, in_axes=(*in_axes, None, None, None)))
    vmapped_fallback = jax_mod.jit(jax_mod.vmap(single_fn, in_axes=in_axes))

    class _SlabAwareVmap:
        __wrapped__ = single_fn
        _fbc_slab_aware_vmap = True

        def _prepare(self, args: tuple[Any, ...]) -> tuple[bool, Any, Any, Any]:
            if len(args) < 3:
                return False, None, None, None
            return host_prepare_af2_slabs(args[1], args[2], cfg=cfg, gc=gc)

        def __call__(self, params_b, model_params, shared_inputs, init_prev, keys_b):
            ok, slabs, pair_steps, extra_empty = self._prepare(
                (params_b, model_params, shared_inputs, init_prev, keys_b)
            )
            if not ok:
                return vmapped_fallback(params_b, model_params, shared_inputs, init_prev, keys_b)
            return vmapped_scoped(
                params_b, model_params, shared_inputs, init_prev, keys_b, slabs, pair_steps, extra_empty
            )

        def lower(self, params_b, model_params, shared_inputs, init_prev, keys_b):
            ok, slabs, pair_steps, extra_empty = self._prepare(
                (params_b, model_params, shared_inputs, init_prev, keys_b)
            )
            if not ok:
                return vmapped_fallback.lower(params_b, model_params, shared_inputs, init_prev, keys_b)
            lowered = vmapped_scoped.lower(
                params_b, model_params, shared_inputs, init_prev, keys_b, slabs, pair_steps, extra_empty
            )
            return _SlabAwareLowered(lowered, self)

    return _SlabAwareVmap()


def wrap_af2_batched_design_callable(
    raw_fn: Callable[..., Any],
    *,
    in_axes: tuple[Any, ...],
    cfg: Any = None,
    gc: Any = None,
    stopped_recycle: bool = False,
    jax_mod: Any = None,
) -> Callable[..., Any]:
    """Return ``jax.jit(jax.vmap(raw_fn, in_axes=...))`` for 4-arg batched design with slabs.

    Preserves exact 4-arg call & ``.lower(...)`` signature
    ``(params, model_params, inputs, key)`` for ``metal_batched_design.py`` while
    threading unbatched ``(slabs, pair_steps, extra_empty)`` with ``in_axes=None``.
    """
    if jax_mod is None:
        import jax as jax_mod

    if not (_ACTIVE_CUDA_ARIAX or _ACTIVE_METAL_ARIAX):
        return jax_mod.jit(jax_mod.vmap(raw_fn, in_axes=in_axes))

    def _scoped_step(params, model_params, inputs, key, slabs, pair_steps, extra_empty):
        with enter_af2_slab_trace_scope(
            slabs, pair_steps, extra_empty, stopped_recycle=stopped_recycle
        ):
            return raw_fn(params, model_params, inputs, key)

    vmapped_scoped = jax_mod.jit(jax_mod.vmap(_scoped_step, in_axes=(*in_axes, None, None, None)))
    vmapped_fallback = jax_mod.jit(jax_mod.vmap(raw_fn, in_axes=in_axes))

    class _SlabAwareBatchedDesign:
        __wrapped__ = raw_fn
        _fbc_slab_aware_vmap = True

        def _prepare(self, args: tuple[Any, ...]) -> tuple[bool, Any, Any, Any]:
            if len(args) < 3:
                return False, None, None, None
            return host_prepare_af2_slabs(args[1], args[2], cfg=cfg, gc=gc)

        def __call__(self, params, model_params, inputs, key):
            ok, slabs, pair_steps, extra_empty = self._prepare(
                (params, model_params, inputs, key)
            )
            if not ok:
                return vmapped_fallback(params, model_params, inputs, key)
            return vmapped_scoped(
                params, model_params, inputs, key, slabs, pair_steps, extra_empty
            )

        def lower(self, params, model_params, inputs, key):
            ok, slabs, pair_steps, extra_empty = self._prepare(
                (params, model_params, inputs, key)
            )
            if not ok:
                return vmapped_fallback.lower(params, model_params, inputs, key)
            lowered = vmapped_scoped.lower(
                params, model_params, inputs, key, slabs, pair_steps, extra_empty
            )
            return _SlabAwareLowered(lowered, self)

        def clear_cache(self) -> None:
            for fn in (vmapped_scoped, vmapped_fallback):
                if callable(getattr(fn, "clear_cache", None)):
                    fn.clear_cache()

    return _SlabAwareBatchedDesign()


# ---------------------------------------------------------------------------
# Cloud TPU Mosaic Activation (10-op Pallas Mosaic + shape gates)
# ---------------------------------------------------------------------------


def activate_tpu_ariax_formers(
    *,
    chip_version: str | None = None,
    strict: bool = False,
    environ: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """Activate ``ariax-formers`` 10-op Pallas Mosaic TPU kernels on ColabDesign AF2 modules.

    Installs the full Cloud TPU Mosaic stack (BF16 LayerNorm, fused pair residual,
    OuterProductMean, MSA row-attention projection/bias, resident TriAttn v2, 3-stage
    resident TriMul, PairTransition, pair-boundary resident fusion, FP32 IPA, and
    selective rematerialization tiers) fail-open on top of ColabDesign so ineligible
    shapes fall through cleanly to FreeBindCraft's stock/``pallas_tpu`` paths. In
    ``auto`` mode, activates across Cloud TPU ``v5e``, ``v5p``, and ``v6e``+ (``v5``/
    ``v6``/``v7``).
    """
    env = _env_map(environ)
    choice, reason = resolve_tpu_kernel_backend(chip_version=chip_version, environ=env)
    explicit_ariax = parse_kernel_backend(environ=env) == "ariax"
    eff_strict = bool(strict or explicit_ariax)

    if choice != "ariax" or reason not in ("auto_ariax_tpu", "explicit_ariax"):
        set_tpu_ariax_active(False, reason)
        if choice != "ariax":
            unpatch_colabdesign_plugin_if_active()
        if explicit_ariax and choice == "ariax":
            raise RuntimeError(
                f"--kernel-backend ariax requested on Cloud TPU, but ariax-formers[tpu] is unavailable ({reason})."
            )
        return {"active": False, "backend": choice, "reason": reason}

    if environ is None:
        os.environ.setdefault("AFM_BACKEND", "tpu")

    try:
        af2_mod = importlib.import_module("ariax_formers.af2")
        tpu_backend = af2_mod.get_tpu_af2_backend()
        ok_dev, dev_reason = tpu_backend.is_device_supported()
        if not ok_dev:
            set_tpu_ariax_active(False, dev_reason)
            if eff_strict:
                raise RuntimeError(f"ariax-formers TPU backend unsupported on this host: {dev_reason}")
            return {"active": False, "backend": "legacy", "reason": dev_reason}
    except Exception as exc:
        set_tpu_ariax_active(False, f"tpu_import_error:{type(exc).__name__}")
        if eff_strict:
            raise RuntimeError(f"Failed to load ariax-formers TPU Mosaic backend: {exc}") from exc
        warnings.warn(
            f"ariax-formers TPU Mosaic unavailable ({exc!r}); falling back to legacy pallas_tpu.",
            RuntimeWarning,
        )
        return {"active": False, "backend": "legacy", "reason": f"tpu_import_error:{type(exc).__name__}"}

    try:
        from . import ariax_tpu_bridge

        hook_res = ariax_tpu_bridge.install_tpu_ariax_hooks()
    except Exception as exc:
        set_tpu_ariax_active(False, f"tpu_hook_error:{type(exc).__name__}")
        if eff_strict:
            raise RuntimeError(f"Failed to install ariax-formers TPU Mosaic hooks: {exc}") from exc
        warnings.warn(
            f"ariax-formers TPU Mosaic hook installation failed ({exc!r}); falling back to legacy pallas_tpu.",
            RuntimeWarning,
        )
        return {"active": False, "backend": "legacy", "reason": f"tpu_hook_error:{type(exc).__name__}"}

    if not hook_res.get("active", False):
        h_reason = str(hook_res.get("reason", "tpu_hooks_inactive"))
        set_tpu_ariax_active(False, h_reason)
        if eff_strict:
            raise RuntimeError(f"ariax-formers TPU hooks did not activate ({h_reason}).")
        return {"active": False, "backend": "legacy", "reason": h_reason}

    set_tpu_ariax_active(True, "active")
    return {
        "active": True,
        "backend": "ariax",
        "reason": "active",
        "version": ariax_formers_version(),
        "ops": tuple(hook_res.get("ops") or ()),
    }


@contextlib.contextmanager
def tpu_ariax_runtime_policy_scope(role: str = "grad"):
    """Bind ``ariax_formers.tpu`` runtime policy during Evoformer tracing via public AF2 API."""
    if not _ACTIVE_TPU_ARIAX:
        yield
        return
    try:
        af2_mod = importlib.import_module("ariax_formers.af2")
        tpu_backend = af2_mod.get_tpu_af2_backend()
        pol = tpu_backend.resolve_policy(
            fast_kernels=True,
            attention_backend="pallas",
            role=role,
        )
        with af2_mod.tpu_runtime_policy_context(pol):
            yield
    except Exception:
        yield


def tpu_save_pallas_matches_ariax(kname: str) -> bool:
    """Return True when a ``pallas_call`` kernel name belongs to ``ariax-formers`` forward Mosaic ops."""
    if not kname or "_bwd" in kname:
        return False
    return (
        kname.startswith("fbc_tpu_tri_")
        or kname.startswith("tpu_triattn_")
        or kname.startswith("triattn_fused_v2")
        or kname.startswith("pallas_triattn_")
        or kname.startswith("afm_tpu_tri_")
        or kname.startswith("afm_trimul_")
        or kname.startswith("tc2_tpu_tri_")
        or kname.startswith("tc2_trimul_")
        or kname.startswith("tpu_trimul_")
    )


# ---------------------------------------------------------------------------
# Apple Silicon Metal Capability-Gated M7/M8 Hook
# ---------------------------------------------------------------------------


def activate_metal_ariax_formers(
    *,
    caps: int,
    strict: bool = False,
    environ: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """Activate ``ariax-formers`` M7/M8 native Metal full-trunk hooks ONLY when ``caps >= 0x4000``.

    On ``metaljax 0.11.9+fbc7`` (``caps=0x3ff``), cleanly returns ``active=False`` so
    FreeBindCraft keeps its complete ``fbc7`` + batched ``T=4`` Metal stack.
    """
    env = _env_map(environ)
    choice, reason = resolve_metal_kernel_backend(caps=caps, environ=env)
    if choice != "ariax":
        set_metal_ariax_active(False, reason)
        unpatch_colabdesign_plugin_if_active()
        if strict and parse_kernel_backend(environ=env) == "ariax":
            warnings.warn(
                f"ariax-formers Metal M7/M8 full-trunk requires metaljax caps >= 0x4000 "
                f"(current caps=0x{int(caps):x}: {reason}); using FreeBindCraft Metal fbc7 stack.",
                RuntimeWarning,
            )
        return {"active": False, "backend": choice, "reason": reason}

    if environ is None:
        os.environ.setdefault("AFM_BACKEND", "metal")
    try:
        from . import ariax_metal_bridge

        hook_res = ariax_metal_bridge.install_metal_ariax_hooks(caps=int(caps))
        if hook_res.get("active", False):
            set_metal_ariax_active(True, "active_m7_m8")
            return {
                "active": True,
                "backend": "ariax",
                "reason": "active_m7_m8",
                "version": ariax_formers_version(),
                "ops": tuple(hook_res.get("ops") or ()),
                "caps_v1": hook_res.get("caps_v1"),
                "caps_v2": hook_res.get("caps_v2"),
            }
        pr_reason = str(hook_res.get("reason", "inactive"))
        set_metal_ariax_active(False, pr_reason)
        return {"active": False, "backend": "legacy", "reason": pr_reason}
    except Exception as exc:
        set_metal_ariax_active(False, f"metal_patch_error:{type(exc).__name__}")
        if strict:
            raise RuntimeError(f"Failed to activate ariax-formers Metal M7/M8 hooks: {exc}") from exc
        warnings.warn(
            f"ariax-formers Metal M7/M8 activation failed ({exc!r}); falling back to FreeBindCraft Metal fbc7 stack.",
            RuntimeWarning,
        )
        return {"active": False, "backend": "legacy", "reason": f"metal_patch_error:{type(exc).__name__}"}
