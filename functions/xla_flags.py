# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Pure-stdlib XLA_FLAGS preservation helper for ColabDesign imports.

Pinned ColabDesign's package ``__init__.py`` files unconditionally execute
``os.environ["XLA_FLAGS"] = "--xla_gpu_enable_triton_gemm=false"`` on import,
clobbering any caller-supplied ``XLA_FLAGS`` (such as autotune, HLO dump, or
explicit Triton GEMM overrides) before JAX initializes PJRT.

Import this module strictly before ``import colabdesign`` and before any
``jax.devices()`` call. It has zero non-stdlib dependencies.
"""
from __future__ import annotations

import contextlib
import os
import shlex
from typing import Iterator, MutableMapping

TRITON_GEMM_FLAG_NAME = "--xla_gpu_enable_triton_gemm"
DEFAULT_COLABDESIGN_XLA_FLAG = "--xla_gpu_enable_triton_gemm=false"


def _split_xla_flags(raw_flags: str) -> list[str]:
    try:
        return shlex.split(raw_flags)
    except ValueError:
        return raw_flags.split()


def has_xla_flag(flags: str | None, flag_name: str = TRITON_GEMM_FLAG_NAME) -> bool:
    """Return True if ``flags`` explicitly supplies ``flag_name`` (including ``--no<flag>``)."""
    if not flags:
        return False
    canonical = flag_name.lstrip("-")
    if not canonical:
        return False
    accepted = {
        f"--{canonical}",
        f"-{canonical}",
        f"--no{canonical}",
        f"-no{canonical}",
    }
    for token in _split_xla_flags(flags):
        name = token.split("=", 1)[0]
        if name in accepted:
            return True
    return False


def merge_colabdesign_xla_flags(
    pre_existing: str | None,
    *,
    default_flag: str = DEFAULT_COLABDESIGN_XLA_FLAG,
) -> str:
    """Merge pre-existing caller ``XLA_FLAGS`` with ColabDesign's default Triton GEMM flag.

    Restores all caller-supplied flags verbatim and appends
    ``--xla_gpu_enable_triton_gemm=false`` only when the caller did not
    explicitly specify ``--xla_gpu_enable_triton_gemm``.
    """
    if pre_existing is None or not pre_existing.strip():
        return default_flag
    if has_xla_flag(pre_existing, TRITON_GEMM_FLAG_NAME):
        return pre_existing
    return f"{pre_existing.strip()} {default_flag}"


def _strip_gpu_xla_flags(flags: str | None) -> str | None:
    """Remove GPU-only ``--xla_gpu_*`` flags inherited from mixed shell environments on TPU."""
    if not flags or not flags.strip():
        return None
    kept = []
    for token in _split_xla_flags(flags):
        name = token.split("=", 1)[0].lstrip("-").lower()
        if name.startswith("xla_gpu_") or name.startswith("noxla_gpu_"):
            continue
        kept.append(token)
    return " ".join(kept) if kept else None


@contextlib.contextmanager
def preserve_xla_flags_for_colabdesign(
    environ: MutableMapping[str, str] | None = None,
) -> Iterator[str | None]:
    """Snapshot ``XLA_FLAGS`` across a ColabDesign import and restore caller flags afterward.

    On normal exit on GPU hosts, restores any caller-supplied flags and appends
    ``--xla_gpu_enable_triton_gemm=false`` only if ``--xla_gpu_enable_triton_gemm``
    was not already provided by the caller. On Cloud TPU hosts, strips GPU-only
    ``--xla_gpu_*`` flags (which can break PJRT/libtpu startup) and preserves all
    non-GPU caller flags verbatim. On exception, restores the exact pre-existing state.
    """
    env = os.environ if environ is None else environ
    had_key = "XLA_FLAGS" in env
    pre_existing = env.get("XLA_FLAGS")
    try:
        import importlib.util as _ilu
        import sys as _sys

        mod = _sys.modules.get("_bindcraft_tpu_env")
        if mod is None:
            tp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tpu_env.py")
            if os.path.isfile(tp):
                spec = _ilu.spec_from_file_location("_bindcraft_tpu_env", tp)
                if spec is not None and spec.loader is not None:
                    mod = _ilu.module_from_spec(spec)
                    _sys.modules["_bindcraft_tpu_env"] = mod
                    spec.loader.exec_module(mod)
        is_tpu = bool(mod is not None and mod.tpu_requested(env if environ is not None else None))
    except Exception:
        is_tpu = False
    succeeded = False
    try:
        yield pre_existing
        succeeded = True
    finally:
        if succeeded and not is_tpu:
            env["XLA_FLAGS"] = merge_colabdesign_xla_flags(pre_existing)
        elif succeeded and is_tpu:
            cleaned = _strip_gpu_xla_flags(pre_existing)
            if cleaned is not None:
                env["XLA_FLAGS"] = cleaned
            else:
                env.pop("XLA_FLAGS", None)
        elif had_key and pre_existing is not None:
            env["XLA_FLAGS"] = pre_existing
        else:
            env.pop("XLA_FLAGS", None)
