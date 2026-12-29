# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Pure-stdlib pre-JAX Cloud TPU detection and chip-visibility helpers.

Intentionally stdlib-only and NEVER imports JAX so CLI startup, ``XLA_FLAGS``
sanitization, compile-cache namespacing, preflight backend guards, and
multi-chip worker launchers can inspect TPU environments without initializing
PJRT / libtpu or acquiring exclusive ``/dev/vfio/<n>`` locks.
"""
from __future__ import annotations

from collections.abc import Mapping, MutableMapping
import glob
import os
import re

_ACCEL_TYPE_RE = re.compile(r"^v(\d+)([a-z]*)-(\d+)$", re.IGNORECASE)
_TPU_EXPLICIT_ENV_KEYS = ("TPU_ACCELERATOR_TYPE", "TPU_VISIBLE_CHIPS")
_TPU_PCI_VENDOR = "0x1ae0"
_TPU_PCI_CLASS_PREFIXES = ("0x12", "0xff")
_TPU_STRIP_ENV_KEYS = (
    "CUDA_VISIBLE_DEVICES",
    "XLA_PYTHON_CLIENT_MEM_FRACTION",
    "XLA_CLIENT_MEM_FRACTION",
    "OPENMM_PLATFORM_ORDER",
    "TPU_PROCESS_BOUNDS",
    "TPU_CHIPS_PER_PROCESS_BOUNDS",
)


def _platform_selector_tokens(mapping: Mapping[str, str]) -> list[str]:
    for key in ("JAX_PLATFORMS", "JAX_PLATFORM_NAME"):
        raw = str(mapping.get(key, "") or "").strip().lower()
        if not raw:
            continue
        tokens = [tok.strip() for tok in raw.split(",") if tok.strip()]
        if tokens:
            return tokens
    return []


def _canonical_chip_id(raw: str | int) -> str:
    tok = str(raw).strip()
    if tok.isdigit():
        return str(int(tok))
    return tok


def _vfio_tpu_chip_indices() -> list[str]:
    """Enumerate Google TPU chips exposed via Linux VFIO sysfs without importing JAX."""
    indices: list[int] = []
    try:
        entries = glob.glob("/sys/class/vfio-dev/vfio*")
    except OSError:
        return []
    for entry in entries:
        base = os.path.basename(entry)
        suffix = base[4:]
        if not suffix.isdigit():
            continue
        try:
            with open(os.path.join(entry, "device", "vendor"), encoding="utf-8") as fh:
                vendor = fh.read().strip().lower()
        except OSError:
            continue
        if vendor != _TPU_PCI_VENDOR:
            continue
        class_path = os.path.join(entry, "device", "class")
        try:
            with open(class_path, encoding="utf-8") as fh:
                pci_class = fh.read().strip().lower()
        except OSError:
            pci_class = ""
        if pci_class and not pci_class.startswith(_TPU_PCI_CLASS_PREFIXES):
            continue
        indices.append(int(suffix))
    return [str(idx) for idx in sorted(set(indices))[:8]]


def _local_tpu_chip_indices() -> list[str]:
    """Enumerate local host TPU device files (``/dev/accel*`` or Google VFIO TPUs)."""
    accel_indices: list[int] = []
    try:
        for path in glob.glob("/dev/accel*"):
            suffix = os.path.basename(path)[5:]
            if suffix.isdigit():
                accel_indices.append(int(suffix))
    except OSError:
        pass
    if accel_indices:
        return [str(idx) for idx in sorted(set(accel_indices))[:8]]
    return _vfio_tpu_chip_indices()


def _has_tpu_device_files() -> bool:
    return bool(os.path.exists("/dev/accel0") or _vfio_tpu_chip_indices())


def tpu_requested(env: Mapping[str, str] | None = None) -> bool:
    """Return True when Cloud TPU is the selected default platform or present locally.

    Respects JAX's first-platform precedence: ``JAX_PLATFORMS=cuda,tpu`` selects CUDA,
    not TPU. Never imports JAX.
    """
    mapping = os.environ if env is None else env
    tokens = _platform_selector_tokens(mapping)
    if tokens:
        return tokens[0] == "tpu"
    if any(str(mapping.get(k, "") or "").strip() for k in _TPU_EXPLICIT_ENV_KEYS):
        return True
    if env is None:
        return _has_tpu_device_files()
    return False


def tpu_accelerator_name(env: Mapping[str, str] | None = None) -> str | None:
    """Return normalized TPU accelerator type (e.g. ``'v5e-1'``, ``'v6e-8'``) or ``'tpu'``."""
    mapping = os.environ if env is None else env
    raw = str(mapping.get("TPU_ACCELERATOR_TYPE", "") or "").strip().lower()
    if raw:
        return re.sub(r"[^a-z0-9._-]+", "-", raw).strip("-") or "tpu"
    if tpu_requested(env):
        return "tpu"
    return None


def _chip_count_from_accelerator_type(raw_type: str) -> int | None:
    """Parse local host chip count from ``TPU_ACCELERATOR_TYPE``.

    Notes:
      - ``v5e`` / ``v6e`` (1 TensorCore per chip): ``v5e-1 -> 1``, ``v5e-4 -> 4``,
        ``v5e-8 -> 8``, ``v6e-1 -> 1``, ``v6e-4 -> 4``, ``v6e-8 -> 8`` (capped at 8).
      - ``v4`` / ``v5p`` (2 TensorCores per chip in slice naming): ``v4-8 -> 4``,
        ``v5p-8 -> 4`` (capped at 4 chips/host).
    """
    m = _ACCEL_TYPE_RE.match(raw_type.strip().lower())
    if not m:
        return None
    gen = int(m.group(1))
    suffix_kind = m.group(2)
    count = int(m.group(3))
    if count <= 0:
        return None
    if gen >= 5 and suffix_kind == "e":
        return min(count, 8)
    if (gen == 4 and suffix_kind == "") or (gen == 5 and suffix_kind == "p"):
        return max(1, min(count // 2 if count >= 2 else 1, 4))
    return min(count, 8)


def _chip_count_from_host_bounds(bounds: str) -> int | None:
    if not bounds:
        return None
    try:
        parts = [int(p.strip()) for p in bounds.split(",") if p.strip()]
    except ValueError:
        return None
    if not parts or any(p <= 0 for p in parts):
        return None
    prod = 1
    for p in parts:
        prod *= p
    return prod if 1 <= prod <= 8 else None


def _reconcile_chip_count(expected_count: int, local_chips: list[str]) -> list[str]:
    """Reconcile env-derived chip count against locally observed device files."""
    if expected_count <= 0:
        return []
    if local_chips:
        return local_chips[:expected_count] if len(local_chips) > expected_count else local_chips
    return [str(i) for i in range(expected_count)]


def resolve_tpu_chip_selection(
    chips: list[str],
    selector: str | int | list | tuple | None,
) -> tuple[list[str], list[str]]:
    """Resolve user TPU chip selector against visible physical chips.

    Explicitly tagged tokens (``tpu:<N>``) ALWAYS address physical chip ``<N>``.
    Bare tokens (``<N>``) prefer visible logical ordinals ``0..len(chips)-1`` (matching
    ``CUDA_VISIBLE_DEVICES`` semantics), falling back to physical chip IDs when all
    bare tokens match physical IDs and at least one is not a valid logical ordinal.

    Returns ``(selected_physical_chips, missing_tokens)``.
    """
    canon_chips = list(dict.fromkeys(_canonical_chip_id(c) for c in chips if str(c).strip()))
    if selector in (None, "", "all"):
        return canon_chips, []
    named = (
        selector.split(",")
        if isinstance(selector, str)
        else selector
        if isinstance(selector, (list, tuple))
        else [selector]
    )
    raw_tokens = [str(device).strip() for device in named if str(device).strip()]
    if not raw_tokens:
        return canon_chips, []

    ordinal_map = {str(i): chip for i, chip in enumerate(canon_chips)}
    physical_map = {chip: chip for chip in canon_chips}

    parsed: list[tuple[bool, str, str]] = []  # (is_explicit_physical, canonical_val, orig_tok)
    bare_vals: list[str] = []
    for tok in raw_tokens:
        if tok.lower().startswith("tpu:"):
            val = _canonical_chip_id(tok.split(":", 1)[1])
            parsed.append((True, val, tok))
        else:
            val = _canonical_chip_id(tok)
            parsed.append((False, val, tok))
            bare_vals.append(val)

    bare_all_physical = bool(bare_vals) and all(v in physical_map for v in bare_vals)
    bare_all_ordinal = bool(bare_vals) and all(v in ordinal_map for v in bare_vals)
    bare_aliases = (ordinal_map | physical_map) if (bare_all_physical and not bare_all_ordinal) else (physical_map | ordinal_map)

    selected: list[str] = []
    missing: list[str] = []
    for is_explicit_phys, val, orig in parsed:
        resolved = physical_map.get(val) if is_explicit_phys else bare_aliases.get(val)
        if resolved is None:
            missing.append(orig)
        elif resolved not in selected:
            selected.append(resolved)
    return selected, missing


def visible_tpu_chips(env: Mapping[str, str] | None = None) -> list[str]:
    """Return list of visible local TPU chip indices as canonical strings (stdlib-only).

    Raises ``ValueError`` if ``TPU_VISIBLE_CHIPS`` is explicitly set to a malformed
    or empty mask (e.g. ``","`` or ``"abc"``).
    """
    mapping = os.environ if env is None else env
    if not tpu_requested(env):
        return []
    raw_vis = str(mapping.get("TPU_VISIBLE_CHIPS", "") or "").strip()
    if raw_vis:
        chips: list[str] = []
        for tok in raw_vis.split(","):
            t = tok.strip()
            if not t:
                continue
            if not t.isdigit():
                raise ValueError(
                    f"Invalid TPU_VISIBLE_CHIPS={raw_vis!r}; expected comma-separated non-negative integer chip indices."
                )
            cid = _canonical_chip_id(t)
            if cid not in chips:
                chips.append(cid)
        if not chips:
            raise ValueError(
                f"Invalid TPU_VISIBLE_CHIPS={raw_vis!r}; mask specifies no valid chip indices."
            )
        return chips

    local_chips = _local_tpu_chip_indices() if env is None else []
    accel_n = _chip_count_from_accelerator_type(str(mapping.get("TPU_ACCELERATOR_TYPE", "") or "").strip())
    bounds_n = _chip_count_from_host_bounds(str(mapping.get("TPU_CHIPS_PER_HOST_BOUNDS", "") or "").strip())
    if accel_n is not None and bounds_n is not None:
        # min() preserves Colab v5e-1 (accel=1, bounds=2,2,1 -> 1) AND caps multi-host
        # slices such as 2x4-chip v6e-8 (accel=8, bounds=2,2,1 -> 4 local chips).
        return _reconcile_chip_count(min(accel_n, bounds_n), local_chips)
    if accel_n is not None:
        return _reconcile_chip_count(accel_n, local_chips)
    if bounds_n is not None:
        return _reconcile_chip_count(bounds_n, local_chips)
    if local_chips:
        return local_chips
    return ["0"]


def single_chip_tpu_env(chip_id: str | int) -> dict[str, str]:
    """Return mandatory single-chip PJRT visibility env vars for one TPU worker process."""
    cid = _canonical_chip_id(parse_tpu_chip_id(str(chip_id)))
    if not cid or not cid.isdigit():
        raise ValueError(f"Invalid TPU chip id {chip_id!r}; expected a non-negative integer chip index.")
    return {
        "TPU_VISIBLE_CHIPS": cid,
        "TPU_CHIPS_PER_HOST_BOUNDS": "1,1,1",
        "TPU_HOST_BOUNDS": "1,1,1",
    }


def apply_single_chip_tpu_env(
    env: MutableMapping[str, str],
    chip_id: str | int,
) -> MutableMapping[str, str]:
    """Pin ``env`` in place to one local TPU chip and sanitize conflicting CUDA/distributed vars."""
    tokens = _platform_selector_tokens(env)
    if not (tokens and tokens[0] == "tpu"):
        env["JAX_PLATFORMS"] = "tpu"
    env.update(single_chip_tpu_env(chip_id))
    for key in _TPU_STRIP_ENV_KEYS:
        env.pop(key, None)
    return env


def is_tpu_device_id(dev_id: str | None) -> bool:
    """Return True when ``dev_id`` carries the ``tpu:<chip>`` worker tag."""
    return bool(dev_id and str(dev_id).strip().lower().startswith("tpu:"))


def parse_tpu_chip_id(dev_id: str) -> str:
    """Extract canonical physical chip index from ``'tpu:0'`` or raw ``'0'``."""
    raw = str(dev_id).strip()
    if raw.lower().startswith("tpu:"):
        return _canonical_chip_id(raw.split(":", 1)[1])
    return _canonical_chip_id(raw)
