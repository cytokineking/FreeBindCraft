<!-- SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2 -->
# Third-Party Licenses and Upstream Notices for `FreeBindCraft`

FreeBindCraft incorporates, builds upon, or downloads upstream software, bundled tools,
data files, and runtime libraries under their respective original licenses, preserved
below (with standalone upstream license texts alongside this file under `LICENSES/` and
mirrored at [THIRD_PARTY_LICENSES.md](../THIRD_PARTY_LICENSES.md)). Ariax Bio, LLC's
original material designated in this release is governed by
[LICENSE](../LICENSE) (`LicenseRef-AriaxBio-SAL-1.2`, including [AGENTS.md](../AGENTS.md)
and [CLAUDE.md](../CLAUDE.md) under Section 9); earlier grants continue on their own
terms for the material they covered, and third-party and upstream components retain
their original licenses regardless of whether they are bundled, downloaded at install
time, or invoked at runtime.

---

## 1. BindCraft (Upstream Repository)

Source: https://github.com/martinpacesa/BindCraft  
Includes contributions from upstream BindCraft authors and pre-`v1.0.8` MIT contributors
prior to commit `c1fcd0e5`. Full license text also saved at [BindCraft-MIT.txt](BindCraft-MIT.txt):

```text
MIT License

Copyright (c) 2024 Martin Pacesa

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

---

## 2. ipSAE (`functions/ipsae_utils.py`)

Adapted from Roland Dunbrack (Fox Chase Cancer Center):  
https://www.biorxiv.org/content/10.1101/2025.02.10.637595v1

Original upstream notice (also saved at [ipSAE-MIT.txt](ipSAE-MIT.txt); `functions/ipsae_utils.py`
retains its MIT license):

```text
Roland Dunbrack
Fox Chase Cancer Center
version 3
April 6, 2025
MIT license: script can be modified and redistributed for non-commercial and commercial use, as long as this information is reproduced.
```

---

## 3. FASPR and Rotamer Library (`functions/FASPR`, `functions/dun2010bbdep.bin`)

Source: https://github.com/tommyhuangthu/FASPR  
Verbatim notice from the upstream FASPR license (also saved at [FASPR-MIT.txt](FASPR-MIT.txt)):

```text
MIT License

Copyright (c) 2020 Xiaoqiang Huang

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

`functions/dun2010bbdep.bin` is the bundled FASPR binary conversion of the 2010
Backbone-Dependent Rotamer Library (Shapovalov & Dunbrack, Fox Chase Cancer Center;
used only by the optional `openmm` / FASPR packing path). See the Dunbrack lab BBDEP2010
overview (https://dunbrack.fccc.edu/lab/bbdep2010) and operative BBDEP2010 terms
(https://dunbrack.fccc.edu/lab/bbdep2010_lic) for attribution and redistribution
requirements applicable to that rotamer dataset.

---

## 4. ColabDesign, AlphaFold2, and ProteinMPNN

Source: https://github.com/sokrypton/ColabDesign  
Verbatim notice from the upstream ColabDesign license (also saved at
[ColabDesign-Beerware.txt](ColabDesign-Beerware.txt)):

```text
/*
 * ----------------------------------------------------------------------------
 * "THE BEER-WARE LICENSE" (Revision 42):
 * <so3@mit.edu> wrote this file.  As long as you retain this notice you
 * can do whatever you want with this stuff. If we meet some day, and you think
 * this stuff is worth it, you can buy me a beer in return.  Sergey Ovchinnikov
 * ----------------------------------------------------------------------------
 */
```

- **Ariax Bio Apple Silicon patches (`installation/colabdesign-metal/`):** The patch
  metadata and `metal_execution_policy.py` authored by Ariax Bio, LLC are governed by
  [LICENSE](../LICENSE); unmodified ColabDesign source files retain their upstream terms.
- **AlphaFold2 code (inside ColabDesign):** Derived from Google DeepMind AlphaFold under
  **Apache-2.0** (`Copyright 2021 DeepMind Technologies Limited`).
- **AlphaFold2 model parameters (`params/`, downloaded by installers and `Dockerfile`):**
  Google DeepMind `alphafold_params_2022-12-06.tar` under **CC-BY-4.0**
  (`Copyright 2021 DeepMind Technologies Limited`; see `params/LICENSE` after download and
  https://github.com/google-deepmind/alphafold#model-parameters). These downloaded
  third-party parameters are governed solely by `CC-BY-4.0` and are not claimed as
  Licensor weights under [LICENSE](../LICENSE).
- **ProteinMPNN (model code and weights bundled in ColabDesign):**
  https://github.com/dauparas/ProteinMPNN under **MIT** (`Copyright (c) 2022 Justas Dauparas`).

---

## 5. `colabfold-cuda` `omm/relax` and Bundled `liblbfgs` (`third_party/omm_relax/`)

Source: https://github.com/sokrypton/colabfold-cuda (`omm/relax/`)  
FreeBindCraft vendors the native CUDA Amber99SB relaxation engine from `colabfold-cuda`
under `third_party/omm_relax/` (with optional `--serve` JSON-line daemon mode and
`build_omm_relax.sh` added for FreeBindCraft's orthogonal `--relax-backend omm-cuda` path).
Verbatim notice from upstream `LICENSE` (also preserved in
[third_party/omm_relax/LICENSE](../third_party/omm_relax/LICENSE) and
[ColabDesign-Beerware.txt](ColabDesign-Beerware.txt)):

```text
----------------------------------------------------------------------------
"THE BEER-WARE LICENSE" (Revision 42):

Sergey Ovchinnikov <https://github.com/sokrypton> wrote this. As long as you
retain this notice you can do whatever you want with this stuff. If we meet
some day, and you think this stuff is worth it, you can buy me a beer in
return.
----------------------------------------------------------------------------
```

- **Generated Amber99SB and AlphaFold2 stereochemical violation tables (`third_party/omm_relax/amber99sb.inc`, `third_party/omm_relax/af2_violations.inc`, `third_party/omm_relax/gen_amber99sb.py`, `third_party/omm_relax/gen_af2_violations.py`):**
  - `amber99sb.inc` is a pre-generated parameter table emitted by `gen_amber99sb.py` from OpenMM's `amber99sb.xml` force-field definition (OpenMM, **MIT/LGPL**; Amber99SB parameters published by Hornak et al., *Proteins* 2006).
  - `af2_violations.inc` is a pre-generated numerical bounds table vendored from `colabfold-cuda` (Beerware License) and produced by `gen_af2_violations.py` from Google DeepMind AlphaFold2's `alphafold.common.residue_constants` (**Apache-2.0**, `Copyright 2021 DeepMind Technologies Limited`). AlphaFold2's `residue_constants` in turn loads Engh & Huber stereochemical bond/angle reference values from **OpenStructure**'s `stereo_chemical_props.txt` pinned by AlphaFold2 at revision `7102c63615b64735c4941278d92b554ec94415f8` (`https://git.scicore.unibas.ch/schwede/openstructure/-/raw/7102c63615b64735c4941278d92b554ec94415f8/modules/mol/alg/src/stereo_chemical_props.txt`). The OpenStructure project is licensed under **LGPL-3.0** (`https://openstructure.org/install/#license`). FreeBindCraft does not redistribute OpenStructure source code or `stereo_chemical_props.txt` itself; downstream redistributors regenerating or bundling `stereo_chemical_props.txt` directly should independently verify applicable LGPL-3.0 / upstream data redistribution requirements.

- **Bundled `liblbfgs` (`third_party/omm_relax/lbfgs/`):** Retained under the **MIT License**
  (copied verbatim from `third_party/omm_relax/lbfgs/lbfgs.h`, also saved at
  [liblbfgs-MIT.txt](liblbfgs-MIT.txt)):

```text
Copyright (c) 1990, Jorge Nocedal
Copyright (c) 2007-2010 Naoaki Okazaki
All rights reserved.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
```

- **Generated parameter tables (`amber99sb.inc`, `af2_violations.inc`):** Generated from
  OpenMM's Amber99SB / hydrogen parameter XMLs (MIT) and AlphaFold2's `residue_constants`
  stereochemical bounds (Apache-2.0) via `gen_amber99sb.py` and `gen_af2_violations.py`.

---

## 6. Additional External Tools and Runtime Dependencies

| Component | Repository / Source | License |
| --- | --- | --- |
| `ariax-formers` (`>=0.1.0`) *(CUDA, Cloud TPU, Apple Silicon)* | https://github.com/cytokineking/ariax-formers | Ariax Bio Source-Available License 1.2 (`LicenseRef-AriaxBio-SAL-1.2`, `Copyright (c) 2026 Ariax Bio, LLC`; free for academic research, internal commercial R&D/production, and non-hosted contracted design; commercial license required for third-party hosted/API services) |
| `tmol` & `tmol-ops-cu12` (`1.0.0`) | https://github.com/RosettaCommons/tmol | BSD-3-Clause (`Copyright (c) 2026, Institute for Protein Design, University of Washington`; retain full copyright notice, conditions, and disclaimer when redistributing) |
| `sc-rs` (`functions/sc`) | https://github.com/cytokineking/sc-rs | MIT (`installation/sc-rs-Cargo.lock` lists statically linked Rust crate dependencies and their upstream notices) |
| `FreeSASA` | https://github.com/mittinatten/freesasa | MIT |
| `PDBFixer` | https://github.com/openmm/pdbfixer | MIT |
| `PyTorch` | https://pytorch.org | BSD-3-Clause |
| `JAX` | https://github.com/jax-ml/jax | Apache-2.0 |
| `MetalJAX` (`metaljax 0.11.9+fbc8`) *(Apple Silicon)* | https://github.com/cytokineking/metaljax (upstream: https://github.com/eterevsky/metaljax) | Apache-2.0 (`Copyright (c) Oleg Eterevsky`; includes OpenXLA/PJRT under Apache-2.0 and vendored Apple `MLX` under MIT; preserve wheel `LICENSE`, `LICENSES/MLX-MIT.txt`, and `THIRD_PARTY_NOTICES` when redistributing) |
| `MLX` (vendored in `metaljax`) *(Apple Silicon)* | https://github.com/ml-explore/mlx | MIT (`Copyright (c) 2023 Apple Inc.`) |
| `libtpu` (`0.0.48.1`) *(Linux Cloud TPU)* | https://storage.googleapis.com/jax-releases/libtpu_releases.html | Google Cloud TPU runtime binary wheel (downloaded via `installation/linux-tpu-requirements.txt`; not bundled in FreeBindCraft; subject to Google Cloud TPU runtime terms) |
| `cuEquivariance` (`cuequivariance`, `cuequivariance-jax`) | https://github.com/NVIDIA/cuEquivariance | Apache-2.0 (`Copyright (c) NVIDIA CORPORATION & AFFILIATES`) |
| `cuEquivariance Ops` (`cuequivariance-ops-cu12`, `cuequivariance-ops-jax-cu12`, `0.14.0`) *(Linux CUDA)* | https://pypi.org/project/cuequivariance-ops-cu12/ | License Agreement for NVIDIA Math Libraries Software Development Kits (`LicenseRef-NvidiaProprietary`; proprietary binary wheels with package `Third_party_attr.txt` notices and redistribution conditions; automatic Tier-2 cuDNN/stock runtime fallback if omitted) |
| NVIDIA CUDA runtime wheels (`nvidia-*-cu12`, `cuda-bindings`) & base container image *(Linux CUDA)* | https://developer.nvidia.com/cuda-toolkit | NVIDIA CUDA Toolkit / Math Libraries End User License Agreements (`LicenseRef-NvidiaProprietary`) |
| `OpenMM` | https://openmm.org | MIT (core library and CPU platform) and LGPL-3.0 (CUDA and OpenCL plugins) |
| `Biopython` | https://biopython.org | Biopython License Agreement |
| `DSSP` (`functions/dssp`, bundled Linux x86_64 `mkdssp 2.0.4`) | https://swift.cmbi.umcn.nl/gv/dssp/ | Boost Software License 1.0 (CMBI `dssp` 2.0.4) |
| `DSSP` (`dssp 4.6.1`, Apple Silicon via `installation/dssp-osx-arm64.txt`) | https://github.com/PDB-REDO/dssp | BSD-2-Clause (PDB-REDO `dssp` 4.6.1) |
| `ffmpeg` *(installed via conda-forge on Linux)* | https://ffmpeg.org | LGPL-2.1-or-later or GPL-2.0-or-later depending on the installed conda-forge build variant (inspect installed package metadata when redistributing container images) |
| `DAlphaBall` (`functions/DAlphaBall.gcc`, optional helper used only by `pyrosetta`) | https://github.com/RosettaCommons/rosetta/tree/369e400415dd5c585f80dcf7b647147ee520e8ba/source/external/DAlpahBall | LGPL-2.1-or-later (`Copyright (C) 2002-2008 Patrice Koehl`; exact pinned source fetcher and build recipe in `installation/build_dalphaball_apple.py`; dynamically links `libgmp` / `libgfortran`; omitted from all layers of default `WITH_PYROSETTA=false` final Docker images via multi-stage copy) |
| `PyRosetta` *(optional, omitted with `--no-pyrosetta` and default `Dockerfile`)* | https://www.pyrosetta.org | PyRosetta / Rosetta Commons License (separate commercial license required for non-academic use; never installed when `--no-pyrosetta` is passed) |

---

## 7. Container Image Redistribution Notice

Locally built Docker images ([Dockerfile](../Dockerfile)) install pinned third-party
runtime packages (including Conda/Ubuntu OS packages, `tmol`, `OpenMM`, `ffmpeg`, and
NVIDIA CUDA / `cuequivariance-ops` wheels) and download DeepMind AlphaFold2 parameters
(`CC-BY-4.0`) into `/app/params/`. If you redistribute a built container image (as
permitted under Section 4 of [LICENSE](../LICENSE)):

1. **PyRosetta builds (`WITH_PYROSETTA=true`):** Redistribute an image containing
   PyRosetta only if your applicable PyRosetta agreement expressly permits that
   distribution.
2. **Verify NVIDIA redistribution compliance:** NVIDIA `cuequivariance-ops-*-cu12` and
   CUDA runtime wheels carry specific SDK redistribution terms and `Third_party_attr.txt`
   attribution obligations; either verify compliance for your distribution or omit
   proprietary NVIDIA wheels and let recipients install them directly.
3. **Preserve upstream notices:** Retain `/app/LICENSE`, `/app/AGENTS.md`, `/app/CLAUDE.md`,
   `/app/LICENSES/`, `/app/THIRD_PARTY_LICENSES.md`, DeepMind's `/app/params/LICENSE`
   (`CC-BY-4.0`), and full BSD-3-Clause / MIT / LGPL / GPL notices for installed runtime
   packages.

---

## 8. Optional Mol-1 Co-Folding Runtime (`cf-af3`, Vendored TPU Engine) and Model Weights

FreeBindCraft's optional Mol-1 validation and ranking path (`--mol1`, `--rank-by mol1`) supports:
1. On **Linux NVIDIA CUDA** and **Apple Silicon Metal**, an external user-installed native `cf-af3` executable built from upstream `colabfold-cuda` or `colabfold-metal` (optionally set up via `extras/install_colabfold_af3.sh`).
2. On **Google Cloud TPU** (`v5e`, `v6e`, `v5p`), a vendored pure-JAX + Pallas Mosaic Cloud TPU inference backend (`functions/mol1_tpu/`) paired with an external user-installed pure-CPU `af3-featurise` / `fetch-weights` front-end built from `sokrypton/colabfold-cpp` via `extras/install_colabfold_af3.sh --tpu`.

Neither the native `cf-af3` / `af3-featurise` binaries nor Mol-1 model weights are bundled in FreeBindCraft or installed by default; upstream components and derived algorithms retain their own original licenses and notices:

- **`sokrypton/colabfold-cuda`, `sokrypton/colabfold-metal`, and `sokrypton/colabfold-cpp`:**
  - Sources: https://github.com/sokrypton/colabfold-cuda (Linux NVIDIA CUDA),
    https://github.com/sokrypton/colabfold-metal (Apple Silicon Metal), and
    https://github.com/sokrypton/colabfold-cpp (CPU `af3-featurise` / `fetch-weights` used on Cloud TPU).
  - License: **Beerware License (Revision 42)** (`Sergey Ovchinnikov`; verbatim notice preserved in Section 5 above and [ColabDesign-Beerware.txt](ColabDesign-Beerware.txt)).
  - **Vendored Cloud TPU port (`functions/mol1_tpu/`):** `functions/mol1_tpu/model.py`, `functions/mol1_tpu/scoring.py`, `functions/mol1_tpu/weights.py`, and `functions/mol1_tpu/cli.py` port and transcribe the `cf-af3 --model=mol1` execution graph, confidence scoring, OXT/mmCIF formatting, and `af3-any-model` weight decoding logic from `sokrypton/colabfold-cuda` (retaining Sergey Ovchinnikov's Beerware License notice in Section 5 above) and implement Molence Bio's Apache-2.0 Mol-1 model architecture. Ariax Bio, LLC's original Cloud TPU JAX/Pallas Mosaic port and orchestration layer are governed by [LICENSE](../LICENSE), without restricting upstream rights in derived upstream code or architecture.
- **Mol-1 model code and checkpoint weights (Molence Bio):**
  - Source: https://github.com/molence/Mol-1
  - Technical report: https://arxiv.org/abs/2612.08103 (*Mol-1: Open Frontier Biomolecular Intelligence*, Molence Research Team, 2026).
  - Source code license: **Apache-2.0** (Molence Bio / Molence Research Team).
  - Hosted converted weights: https://huggingface.co/sokrypton/af3-any-model
  - Model weights: Separately hosted converted checkpoint files
    (https://huggingface.co/sokrypton/af3-any-model) fetched on demand by `cf-af3` /
    `fetch-weights` into the user's local cache (default `~/.cache/localfold`, or
    `LOCALFOLD_WEIGHTS_DIR`). These third-party weights are never bundled in FreeBindCraft,
    are not claimed as Licensor weights under [LICENSE](../LICENSE), and remain subject to
    their upstream Molence Bio / hosting license terms; users and redistributors should
    review and comply with those upstream terms before downloading or redistributing
    checkpoint files.
