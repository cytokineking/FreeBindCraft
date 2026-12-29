#!/usr/bin/env python3
# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Verify FreeBindCraft Cloud TPU installation (v5e, v6e Trillium, v5p Megacore)."""
from __future__ import annotations

import argparse
import os
import subprocess
import sys

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify FreeBindCraft Cloud TPU installation.")
    parser.add_argument("--no-pyrosetta", action="store_true")
    parser.add_argument("--no-tmol", action="store_true")
    parser.add_argument("--skip-gpu-check", action="store_true")
    parser.add_argument(
        "--require-fast-kernels",
        action="store_true",
        help="Exit non-zero if Pallas Mosaic TPU Flash Triangle Attention does not qualify.",
    )
    args = parser.parse_args()

    import bindcraft_stdlib

    # Pure-stdlib pre-JAX TPU discovery & single-chip pinning (must run BEFORE importing functions/JAX).
    tpu_env = bindcraft_stdlib.load_tpu_env(repo_root=REPO_ROOT)

    chips = tpu_env.visible_tpu_chips()
    accel = tpu_env.tpu_accelerator_name() or "unknown"
    print(f"Pre-JAX TPU detection: requested={tpu_env.tpu_requested()} accel={accel} chips={chips}")

    if not args.skip_gpu_check:
        if len(chips) > 1 and not os.environ.get("TPU_VISIBLE_CHIPS"):
            tpu_env.apply_single_chip_tpu_env(os.environ, chips[0])
        import jax
        import jax.numpy as jnp

        backend = jax.default_backend().lower()
        devices = jax.devices()
        print(f"JAX {jax.__version__} backend={backend} devices={devices}")
        if backend != "tpu":
            print(f"Error: expected JAX backend 'tpu', got {backend!r}.", file=sys.stderr)
            return 1
        probe = float(jax.block_until_ready((jnp.ones((8, 128), jnp.bfloat16) @ jnp.ones((128, 8), jnp.bfloat16))[0, 0]))
        if probe != 128.0:
            print(f"Error: TPU MXU matmul smoke probe returned {probe!r} (expected 128.0).", file=sys.stderr)
            return 1

        from functions import ariax_formers_bridge, tpu_utils

        info = tpu_utils.tpu_device_info()
        hbm = tpu_utils.effective_tpu_hbm_gib()
        print(
            f"TPU info: chip={info.get('chip_version') or info.get('device_kind')} "
            f"mxu={info.get('mxu_column_size')} vmem={info.get('vmem_mib')} MiB "
            f"usable_hbm={hbm:.2f} GiB libtpu={info.get('libtpu_version')} "
            f"v5p_barrier={tpu_utils.tpu_needs_prev_layernorm_barrier()} "
            f"ariax_formers={ariax_formers_bridge.ariax_formers_version() or 'not_installed'}"
        )
        enabled = tpu_utils.enable_tpu_fast_kernels()
        print(f"TPU fast kernels enabled: {enabled}")
        if not enabled.get("flash_attn"):
            msg = "Pallas Mosaic TPU Flash Triangle Attention did not qualify."
            if args.require_fast_kernels:
                print(f"Error: {msg}", file=sys.stderr)
                return 1
            print(f"Warning: {msg}", file=sys.stderr)

    if not args.no_pyrosetta:
        try:
            import pyrosetta  # noqa: F401
            print("PyRosetta import check: OK")
        except Exception as exc:
            print(f"Error: PyRosetta check failed ({exc}); pass --no-pyrosetta if omitted.", file=sys.stderr)
            return 1

    if not args.no_tmol:
        from functions import tmol_utils

        py = tmol_utils.resolve_tmol_python()
        if not py:
            print("Error: --backend tmol requested in install, but no tmol Python interpreter found.", file=sys.stderr)
            return 1
        probe = subprocess.run(
            [py, "-c", "import torch, tmol; print(torch.__version__, tmol.__version__)"],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        if probe.returncode != 0:
            detail = (probe.stderr or probe.stdout or f"rc={probe.returncode}").strip()
            print(f"Error: CPU tmol native import smoke test failed ({py}): {detail[-400:]}", file=sys.stderr)
            return 1
        print(f"CPU tmol worker check: OK ({py} -> {probe.stdout.strip()})")

    # Report optional Mol-1 TPU readiness without failing when not installed.
    try:
        from functions.mol1_tpu import cli as _mol1_cli, weights as _mol1_w

        feat_bin = _mol1_cli._resolve_af3_featurise()
        blob = _mol1_w.find_mol1_blob()
        print(f"Optional Mol-1 TPU ready: featurise={feat_bin} weights={blob}")
    except Exception:
        print("Optional Mol-1 TPU: not installed (run `bash extras/install_colabfold_af3.sh --tpu`).")

    print("Cloud TPU installation check passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
