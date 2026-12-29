# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).
#
# Upstream notices preserved per THIRD_PARTY_LICENSES.md (Sections 5 & 8):
# - Ported/transcribed from sokrypton/colabfold-cuda (Sergey Ovchinnikov,
#   "THE BEER-WARE LICENSE" Revision 42) and pairs with sokrypton/colabfold-cpp.
# - Implements the Mol-1 architecture by Molence Bio / Molence Research Team
#   (Apache-2.0; https://github.com/molence/Mol-1).

"""Weight loader for ``af3-any-model`` ``mol1.int8.bin.zst`` and ``af3-featurise`` inputs.

Matches ``sokrypton/colabfold-cuda`` (``af3/src/common.cuh:blobRecords``, ``bundleDecodeK``,
and ``cpp/featurise/af3_weights.h``) bit-for-bit without requiring PyTorch or DeepMind's
AF3 repository.
"""
from __future__ import annotations

import os
from pathlib import Path
import struct
import subprocess
from typing import Any

import jax
import jax.numpy as jnp
import numpy as np


def default_weights_dir() -> Path:
    env_dir = os.environ.get("LOCALFOLD_WEIGHTS_DIR", "").strip()
    base = Path(os.path.expanduser(env_dir)) if env_dir else (Path.home() / ".cache" / "localfold")
    return base / "af3am-mol1"


def find_mol1_blob(weights_dir: str | os.PathLike | None = None) -> Path:
    """Locate ``mol1.int8.bin.zst`` (or uncompressed ``mol1*.bin``) in ``weights_dir``."""
    base = Path(os.path.expanduser(str(weights_dir))) if weights_dir else default_weights_dir()
    if base.is_file():
        return base
    candidates = [
        base / "mol1.int8.bin.zst",
        base / "af3am-mol1" / "mol1.int8.bin.zst",
        base / "mol1.bin.zst",
        base / "af3am-mol1" / "mol1.bin.zst",
    ]
    for cand in candidates:
        if cand.is_file():
            return cand
    for sub in (base, base / "af3am-mol1"):
        if sub.is_dir():
            for match in sorted(sub.glob("mol1*.bin*")):
                if (
                    match.is_file()
                    and match.suffix.lower() in (".bin", ".zst")
                    and not match.name.startswith(".")
                ):
                    return match
    raise FileNotFoundError(
        f"Mol-1 weight bundle not found under {base}. "
        "Run `bash extras/install_colabfold_af3.sh --tpu` (or `fetch-weights mol1`) first."
    )


def _iter_blob_stream(blob_path: Path):
    """Yield ``(full_name, dtype_str, shape_tuple, raw_bytes)`` from a ``.bin.zst`` or ``.bin`` blob."""
    is_zst = blob_path.suffix.lower() == ".zst"
    if is_zst:
        try:
            import zstandard as zstd

            dctx = zstd.ZstdDecompressor()
            with blob_path.open("rb") as fh, dctx.stream_reader(fh) as reader:
                yield from _read_records_from_stream(reader)
            return
        except ImportError:
            proc = subprocess.Popen(
                ["zstd", "-dc", str(blob_path)],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            assert proc.stdout is not None
            try:
                yield from _read_records_from_stream(proc.stdout)
            finally:
                proc.stdout.close()
                rc = proc.wait()
                if rc != 0:
                    err = proc.stderr.read().decode("utf-8", errors="replace") if proc.stderr else ""
                    raise RuntimeError(f"zstd decompression of {blob_path} failed (rc={rc}): {err}")
                if proc.stderr:
                    proc.stderr.close()
            return
    with blob_path.open("rb") as fh:
        yield from _read_records_from_stream(fh)


def _read_exact(stream, n: int) -> bytes:
    if n == 0:
        return b""
    chunks: list[bytes] = []
    rem = n
    while rem > 0:
        chunk = stream.read(rem)
        if not chunk:
            break
        chunks.append(chunk)
        rem -= len(chunk)
    return b"".join(chunks)


def _read_records_from_stream(stream):
    while True:
        hdr = _read_exact(stream, 20)
        if len(hdr) == 0:
            break
        if len(hdr) < 20:
            raise EOFError("Truncated record header in af3-any-model weight blob")
        s_len, n_len, d_len, rank, nbytes = struct.unpack("<4iI", hdr)
        scope = _read_exact(stream, s_len).decode("utf-8")
        name = _read_exact(stream, n_len).decode("utf-8")
        dtype = _read_exact(stream, d_len).decode("utf-8")
        shape_raw = _read_exact(stream, 4 * rank)
        shape = struct.unpack(f"<{rank}i", shape_raw) if rank > 0 else ()
        payload = _read_exact(stream, nbytes)
        if len(payload) != nbytes:
            raise EOFError(f"Truncated payload for {scope}/{name}: got {len(payload)}/{nbytes} bytes")
        yield f"{scope}/{name}", dtype, shape, payload


def _dequantize_int8(codes_raw: bytes, shape: tuple[int, ...], scales: np.ndarray) -> np.ndarray:
    """Exact bit-parity dequantization matching ``common.cuh:bundleDecodeK`` (kind == 6)."""
    arr = np.frombuffer(codes_raw, dtype=np.int8).reshape(shape)
    block = int(shape[-1])
    rows = int(arr.size // block)
    arr2d = arr.reshape((rows, block))
    sc = np.asarray(scales, dtype=np.float32)
    if sc.ndim == 1:
        if int(sc.shape[0]) != block:
            raise ValueError(
                f"Mismatched 1D __q_scale width {sc.shape} for int8 tensor shape {shape} (expected ({block},))"
            )
        row_blocks = 1
        sc2d = sc.reshape((1, block))
    elif sc.ndim == 2:
        if int(sc.shape[1]) != block or int(sc.shape[0]) < 1:
            raise ValueError(
                f"Mismatched 2D __q_scale shape {sc.shape} for int8 tensor shape {shape} (expected (*, {block}))"
            )
        row_blocks = int(sc.shape[0])
        sc2d = sc
    else:
        raise ValueError(f"Unsupported __q_scale shape {sc.shape} for int8 tensor shape {shape}")
    g = (rows + row_blocks - 1) // row_blocks
    row_groups = np.arange(rows, dtype=np.int64) // g
    out = (arr2d.astype(np.float32) * sc2d[row_groups]).reshape(shape)
    return out


def load_mol1_raw_tensors(
    weights_dir: str | os.PathLike | None = None,
    *,
    compute_dtype: jnp.dtype = jnp.bfloat16,
    keep_norms_f32: bool = True,
    keep_diffusion_f32: bool = True,
) -> dict[str, jax.Array]:
    """Load and dequantize all Mol-1 weights from ``mol1.int8.bin.zst`` onto the active JAX device.

    Returns a flat dict mapping raw Haiku/af3-any-model keys (e.g.
    ``'diffuser/evoformer/__layer_stack_no_per_layer_1/trunk_pairmixer/...'``)
    to JAX arrays. LayerNorm scales/offsets, small biases, and Fourier constants
    are kept in float32 when ``keep_norms_f32=True``; diffusion head projections
    are kept in float32 when ``keep_diffusion_f32=True`` so TPU MXUs execute
    diffusion at 14-bit ``Precision.HIGH`` mantissa (eliminating 7-bit BF16
    bond-length jitter at <1s cost); large trunk matrices use ``compute_dtype``
    (default ``bfloat16`` for TPU MXUs, or ``float32`` for exact parity checks).
    """
    blob_path = find_mol1_blob(weights_dir)
    int8_pending: dict[str, tuple[tuple[int, ...], bytes]] = {}
    q_scales: dict[str, np.ndarray] = {}
    np_tensors: dict[str, np.ndarray] = {}

    seen_records: set[str] = set()
    for full_name, dtype, shape, payload in _iter_blob_stream(blob_path):
        if full_name.startswith("__meta__/"):
            continue
        if full_name in seen_records:
            raise ValueError(f"Duplicate record {full_name!r} in Mol-1 weight blob {blob_path}")
        seen_records.add(full_name)
        if full_name.endswith("__q_scale"):
            if dtype != "float32":
                raise ValueError(
                    f"Expected float32 dtype for __q_scale record {full_name!r}, got {dtype!r}"
                )
            base_name = full_name[:-9]
            q_scales[base_name] = np.frombuffer(payload, dtype=np.float32).reshape(shape).copy()
            continue
        if dtype == "int8":
            int8_pending[full_name] = (shape, payload)
        elif dtype == "float32":
            np_tensors[full_name] = np.frombuffer(payload, dtype=np.float32).reshape(shape).copy()
        elif dtype == "float16":
            np_tensors[full_name] = np.frombuffer(payload, dtype=np.float16).reshape(shape).astype(np.float32)
        elif dtype in ("bfloat16", "uint16"):
            u16 = np.frombuffer(payload, dtype=np.uint16).reshape(shape)
            u32 = u16.astype(np.uint32) << 16
            np_tensors[full_name] = u32.view(np.float32).copy()
        else:
            raise ValueError(f"Unsupported Mol-1 blob dtype {dtype!r} for {full_name}")

    for name, (shape, payload) in int8_pending.items():
        if name not in q_scales:
            raise KeyError(f"Missing __q_scale companion record for int8 tensor {name}")
        np_tensors[name] = _dequantize_int8(payload, shape, q_scales[name])

    out: dict[str, jax.Array] = {}
    target_dt = jnp.dtype(compute_dtype)
    for name, arr in np_tensors.items():
        use_f32 = (
            target_dt == jnp.float32
            or (keep_diffusion_f32 and "/diffusion_head/" in name)
            or (
                keep_norms_f32
                and (
                    name.endswith("/scale")
                    or name.endswith("/offset")
                    or name.endswith("/bias")
                    or "fourier_embedding" in name
                    or arr.ndim <= 1
                )
            )
        )
        out[name] = jnp.asarray(arr, dtype=jnp.float32 if use_f32 else target_dt)
    return out


def load_featurised_dir(data_dir: str | os.PathLike) -> tuple[dict[str, float], dict[str, np.ndarray]]:
    """Read ``model.idx`` + ``model.bin`` emitted by ``af3-featurise --family=mol1``.

    Returns ``(meta, tensors)`` where ``meta`` maps metadata keys (``'m'`` lines)
    to floats and ``tensors`` maps tensor keys (``'t'`` float32, ``'i'`` int32)
    to 1D NumPy arrays ready for reshaping into model inputs.
    """
    d = Path(data_dir)
    idx_path = d / "model.idx"
    bin_path = d / "model.bin"
    if not idx_path.is_file() or not bin_path.is_file():
        raise FileNotFoundError(f"Expected model.idx and model.bin in {d}")

    raw_bytes = bin_path.read_bytes()
    f32_buf = np.frombuffer(raw_bytes, dtype=np.float32)
    i32_buf = np.frombuffer(raw_bytes, dtype=np.int32)

    meta: dict[str, float] = {}
    tensors: dict[str, np.ndarray] = {}
    for line in idx_path.read_text(encoding="utf-8").splitlines():
        parts = line.strip().split()
        if not parts:
            continue
        kind, name = parts[0], parts[1]
        if kind == "m":
            meta[name] = float(parts[2])
        elif kind == "t":
            off, length = int(parts[2]), int(parts[3])
            tensors[name] = f32_buf[off : off + length].copy()
        elif kind == "i":
            off, length = int(parts[2]), int(parts[3])
            tensors[name] = i32_buf[off : off + length].copy()
    return meta, tensors
