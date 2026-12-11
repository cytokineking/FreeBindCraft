# Vendored `omm-relax` CUDA Amber99SB Relaxation Engine

This directory vendors the native CUDA AlphaFold2 Amber99SB relaxation engine (`omm/relax/`) from [`sokrypton/colabfold-cuda`](https://github.com/sokrypton/colabfold-cuda) for FreeBindCraft's orthogonal `--relax-backend omm-cuda` and `--trajectory-relax-backend omm-cuda` modes.

## What Is Included

- Core CUDA Amber99SB force-field, hydrogen placement, GPU L-BFGS minimizer, and structural violation loop (`pipeline.h`, `cleanup.h`, `minimize.h`, `violations.h`, `lbfgs_gpu.cuh`, `relax_gpu.cuh`, `relax.h`, `relax_lib.cu`).
- Pre-generated Amber99SB and AlphaFold2 violation lookup tables (`amber99sb.inc`, `af2_violations.inc`) and their upstream generator scripts (`gen_amber99sb.py`, `gen_af2_violations.py`).
- Bundled `liblbfgs` (`lbfgs/lbfgs.h`, `lbfgs/lbfgs.cpp`, `lbfgs/arithmetic_ansi.h`).
- FreeBindCraft extensions:
  - `relax.h`: optional `#ifdef OMM_RELAX_THROW_ON_FAIL` guard so `fail()` throws `std::runtime_error` in persistent daemon mode.
  - `relax_main.cu`: preserves the upstream single-shot CLI (`--pdb=<in> --out=<out> ...`) and adds `--serve` JSON-line persistent daemon mode (`ping`, `relax`, `shutdown`) to amortize CUDA context initialization across relax jobs.
  - `build_omm_relax.sh`: reproducible `nvcc` build script with GPU architecture auto-detection and SHA-256 stamp caching.

## Building

On a CUDA host with `nvcc` installed:

```bash
bash third_party/omm_relax/build_omm_relax.sh
```

Target specific CUDA architectures or output path:

```bash
bash third_party/omm_relax/build_omm_relax.sh --archs="80,86,89,90"
bash third_party/omm_relax/build_omm_relax.sh --arch=sm_89 --out=/path/to/omm-relax
```

The default output location is `third_party/omm_relax/bin/omm-relax`, which FreeBindCraft discovers automatically (or override via `BINDCRAFT_OMM_RELAX_BIN`).

## Usage in FreeBindCraft

`--relax-backend` and `--trajectory-relax-backend` are completely orthogonal to `--backend`:

```bash
python -u bindcraft.py --backend tmol --relax-backend omm-cuda ...
python -u bindcraft.py --backend openmm --relax-backend omm-cuda --trajectory-relax-backend omm-cuda ...
```

## Licensing

- `colabfold-cuda` `omm/relax/` sources: **THE BEER-WARE LICENSE (Revision 42)** by Sergey Ovchinnikov — see [LICENSE](LICENSE).
- `lbfgs/`: **MIT License** (Copyright (c) 1990 Jorge Nocedal; Copyright (c) 2007-2010 Naoaki Okazaki) — see [lbfgs/lbfgs.h](lbfgs/lbfgs.h).
- Full attribution is also recorded in [THIRD_PARTY_LICENSES.md](../../THIRD_PARTY_LICENSES.md).
