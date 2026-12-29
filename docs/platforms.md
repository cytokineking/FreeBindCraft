# Platform setup and operation

## Linux NVIDIA

The Linux installer creates a Conda environment for the main workflow and an isolated
PyTorch/tmol interpreter under its prefix. Activate the environment in the shell that starts the job.

```bash
python extras/check_linux_driver.py
bash install_linux.sh --pkg_manager conda --env-name BindCraft --no-pyrosetta
conda activate BindCraft
python extras/check_linux_installation.py --no-pyrosetta
```

Use `--pkg_manager mamba` for Mamba. Pass `--no-tmol` to omit the isolated worker.
The shipped Linux NVIDIA profile and Docker base pin **CUDA 12.9** (with host-driver preload compatibility for CUDA 13 drivers); pass `--cuda-profile` to force the NVIDIA profile explicitly on hosts where auto-detection is unwanted. The legacy `--cuda` flag is accepted for compatibility. Pip installs the pinned runtime.
For an image build without a visible GPU, `--skip-gpu-check` skips the hardware check.
Run the full verifier on a GPU host after deployment.

When `nvcc` is available—either from a system CUDA toolkit or from the compiler-only
`cuda-nvcc-tools=12.9.86` package that `install_linux.sh` installs automatically on plain-driver
hosts (paired with the pinned pip `nvidia-cuda-*-cu12` headers/libraries, with zero Conda CUDA
runtime `.so` libraries)—the Linux installer also compiles the native CUDA Amber
relax helper (`third_party/omm_relax/bin/omm-relax`). Paired with mandatory `FASPR`
side-chain repacking (`functions/FASPR` + `functions/dun2010bbdep.bin`), `--backend openmm`
now uses this `omm-cuda` pathway automatically on supported `x86_64` Linux NVIDIA GPUs (with
`--relax-backend legacy` to force the previous Python OpenMM `ff14SB + OBC2 + FASPR`
protocol), and it can also be requested explicitly via `--relax-backend omm-cuda` or
`--trajectory-relax-backend omm-cuda`. A prebuilt `omm-relax` binary works without `nvcc`;
if neither a compatible `omm-relax` binary (or `nvcc` to build it) nor a host-compatible
`FASPR` binary is available, `--backend openmm` falls back automatically to legacy Python
OpenMM, and FreeBindCraft will compile `omm-relax` automatically on first use whenever `nvcc`
becomes available (set `BINDCRAFT_OMM_RELAX_AUTO_BUILD=0` to disable on-demand compilation). The
Docker image pre-builds a portable multi-architecture `omm-relax` binary during image build.

### Kernels and the compilation cache

In `v3.0.0`, accelerated AlphaFold2 execution on Ampere through Blackwell consumer/workstation
NVIDIA GPUs (`sm_80`, `sm_86`, `sm_89`, `sm_90a`, `sm_120a`) activates the standalone
**`ariax-formers`** native CUDA engine automatically (`--kernel-backend auto`, prebuilt during
`install_linux.sh` and Docker builds using system or pip-installed `nvcc`; skip with `--no-ariax-formers`), replacing the full
48-block Evoformer, 4-block Extra-MSA stack, 2-block Template-Pair stack, and 8-layer IEEE-FP32
StructureModule with fused native CUDA kernels while keeping FreeBindCraft's `val_scan`,
padded-length design, and `prev_fn` paths natively slab-injected. Note that the one-time native
CUDA library compile for `ariax-formers` typically takes **~2–10 minutes** per GPU architecture
(cached on disk afterward; Docker `--skip-gpu-check` builds pre-compile all 5 supported arches).
On plain-driver Linux GPU hosts without a system `/usr/local/cuda` toolkit (including `Dockerfile`
builds on `nvidia/cuda:12.9.1-base-ubuntu22.04`), `install_linux.sh` automatically installs the
compiler-only `conda-forge` `cuda-nvcc-tools=12.9.86` package (leaving pip CUDA 12.9 runtime
isolation completely intact), and `ariax-formers`, `extras/install_colabfold_af3.sh`, and
`third_party/omm_relax/build_omm_relax.sh` automatically pair it with the pinned pip
`nvidia-cuda-*-cu12` headers and libraries in the active Conda environment. On unsupported CUDA
architectures (such as Blackwell datacenter B200 `sm_100a`), when `ariax-formers` is not
installed, or when `--kernel-backend legacy` is passed, FreeBindCraft automatically falls back
to its `v2.8.0` **`cuEquivariance==0.14.0` + Pallas Triton** stack (BF16 Evoformer weight
residency, fused LayerNorm, Mode-A `PairTransition`, Hopper SM90 WGMMA triangle attention, and
`jax.vmap` batched validation).

When `ariax-formers` CUDA is active, FreeBindCraft automatically pairs its **CUDA VMM external
activation tape** (`AFM_EXTERNAL_TAPE=1`) with **`XLA_PYTHON_CLIENT_PREALLOCATE=false`**,
**`XLA_PYTHON_CLIENT_ALLOCATOR=cuda_async`** (with pre-subprocess mempool trimming and VMM
external-tape VRAM accounting across trajectories), eager FFI dispatch (`AFM_CMDBUF=0`), an
auto-sized **`AFM_EXTERNAL_TAPE_RESERVE_GIB`** headroom budget (scaled to card VRAM, complex
length, scoring backend, and staggered multi-worker rungs so `tmol` / `omm-cuda` and peer workers
never OOM), automatic two-tier CUDA compile-OOM recovery (Tier 1 stops idle helper subprocesses
and trims the async mempool; Tier 2 releases VMM tape and resets runtime compile caches before
retrying), and on Hopper (`sm_90a`) **`AFM_SM90_EXTRA_FAST=0`** (protecting `256 < L < 512`
monomer validation while keeping native CUDA Extra-MSA active). Every toggle remains overridable via
[CUDA environment options](reference.md#cuda-environment).

Count the residues in your **target and binder together** when estimating GPU memory
requirements. The table below reports the verified single-worker unchunked AF2 multimer
design-step ceilings measured with `v3.0.0` (`ariax-formers` + `cuda_async` + auto reserve)
alongside `v2.8.0` (`cuEquivariance` legacy):

| Illustrative NVIDIA GPU tier | `v2.8.0` unchunked ceiling (`legacy`) | `v3.0.0` verified unchunked ceiling (`ariax`) | `v3.0.0` warm step @ max `L` (vs. `v2.8.0` across shared `L`) |
| --- | ---: | ---: | ---: |
| **16 GB** (e.g. RTX A4000) | `448–512` residues | **`512 residues`** | `6.23 s` (`10.2 GiB` NVML; **`1.70–1.86×`** faster) |
| **24 GB** (e.g. RTX 4090) | `640` residues | **`768 residues`** *(up from 640)* | `4.21 s` (`17.3 GiB` NVML; **`2.20–2.46×`** faster) |
| **32 GB** (e.g. RTX 5090) | `768` residues | **`768 residues`** | `2.43 s` (`20.8 GiB` NVML; **`1.88–2.36×`** faster) |
| **48 GB** (e.g. L40S) | `768–960` residues | **`1,024 residues`** *(up from 768/960)* | `9.20 s` (`29.6 GiB` NVML; **`2.42–2.79×`** faster) |
| **80 GB Ampere** (e.g. A100 PCIe) | `1,024–1,280` residues | **`1,536 residues`** *(up from 1,280)* | `40.9 s` (`60.2 GiB` NVML; **`1.47–2.10×`** faster) |
| **80 GB Hopper** (e.g. H100 SXM) | `1,024` *(1,280 SM90 `chunk_b`)* | **`1,536 residues`** *(up from 1,024/1,280)* | `9.63 s` (`57.0 GiB` NVML; **`2.36–2.68×`** faster) |
| **96+ GB** (e.g. RTX PRO 6000) | `1,280` residues | **`1,536 residues`** *(up from 1,280)* | `11.59 s` (`61.4 GiB` NVML; **`2.01–2.92×`** faster) |

Actual tier selection is based on each worker's usable JAX memory budget rather than
nominal card VRAM alone (exact allocator thresholds and chunk-size overrides are listed in
[CUDA environment options](reference.md#cuda-environment)). Multi-worker GPU packing,
cuDNN fallback, and **any run while an NVIDIA MPS daemon is active (even with 1 worker)**
retain conservative unchunked limits (`384 / 512 / 768 / 1,024 / 1,280`) to protect
shared GPU memory. Above the unchunked limit, FreeBindCraft switches to memory-saving
chunked attention so larger complexes may still run when GPU memory permits, though
automatic chunking cannot prevent every out-of-memory failure. Use `--kernel-backend legacy`
for `v2.8.0` `cuEquivariance` kernels or `--no-fast-kernels` (`--kernel-backend off`) for a
stock-kernel comparison.

The persistent CUDA compilation cache is on by default (stored under
`~/.cache/freebindcraft/jax_xla_cache/` or `$XDG_CACHE_HOME`, bounded to 4 GiB, with
`FREEBINDCRAFT_CUDA_CACHE_THRESHOLDS=1` so fast-compiling stages are also saved).
Restarted campaigns, resumed jobs, and parallel workers reuse cached compiled models
automatically instead of waiting through cold compilations; set
`FREEBINDCRAFT_CUDA_COMPILATION_CACHE=0` to opt out.

## Google Cloud TPU

FreeBindCraft runs natively on **Google Cloud TPU VMs (`v5e`, `v6e` Trillium, and `v5p` Megacore)**
with pinned `jax[tpu]==0.11.2`, `libtpu==0.0.48.1`, strict-O(N²)-HBM Pallas Mosaic Flash
Triangle Attention, and **asynchronous CPU `tmol`** (or parallel CPU `pyrosetta`) scoring.

```bash
bash install_linux.sh --tpu --no-pyrosetta --env-name BindCraft-tpu
conda activate BindCraft-tpu
python extras/check_tpu_installation.py --no-pyrosetta --require-fast-kernels
python bindcraft.py --backend tmol --max-attempts 1 \
  --settings settings_target/ubiquitin_apple_small.json \
  --advanced settings_advanced/apple_silicon_ubiquitin_small.json
```

- **Auto-detection and environment isolation:** `install_linux.sh` automatically detects Cloud
  TPU hosts via `/dev/accel*` or Google PCI VFIO (`0x1ae0`) and installs
  `installation/linux-tpu-requirements.txt` plus CPU PyTorch/`tmol`
  (`installation/tmol-linux-cpu-requirements.txt`). It refuses to install the TPU profile
  into an existing CUDA Conda environment (or CUDA into a TPU environment); use a separate
  `--env-name` if both profiles share a filesystem.
- **Scoring backend contract (no OpenMM):** Cloud TPU VMs do not expose a CUDA/OpenCL OpenMM
  device, so **`--backend openmm` is explicitly refused on TPU** and `install_linux.sh --tpu`
  requires at least one of `--with-tmol` (default) or `--with-pyrosetta`. Under `--backend tmol`,
  FreeBindCraft automatically overlaps CPU `tmol` relaxation and interface scoring asynchronously
  behind TPU AlphaFold2 design and validation.
- **Kernels, `ariax-formers` 10-op TPU Mosaic, selective remat, and complex-size limits:**
  In `v3.0.0`, FreeBindCraft automatically activates **`ariax-formers` 10-op Pallas Mosaic**
  (`pallas_ln_bf16`, `fused_pair_residual`, `opm_mosaic`, `msa_row_ln_proj_bias`,
  `triattn_fused_v2_resident`, `trimul_3stage_resident`, `pair_transition_mosaic`,
  `evo_pair_boundary_resident`, `fast_ipa_fp32`, and graded selective rematerialization tiers)
  paired with 32-aligned length padding (`FREEBINDCRAFT_TPU_ALIGN32=1`) across **all three
  Cloud TPU generations (`v5e`, `v5p`, and `v6e`)** with no cold-compile penalty
  (`58.5–86.7 s`). Across equal-work `C406` (`406 aa`) campaigns, this speeds up AlphaFold2
  **`1.52–1.62×`** and end-to-end throughput **`+9.6%` to `+14.4%`** (`v5p-8` `31.0 /hr`,
  `v6e-4` `28.3 /hr`, `v6e-1` `8.8 /hr`, `v5e-1` `6.2 /hr`), with **`0.00000`** padded-tail
  gradient leakage and `C406 ΔpLDDT = 0.00009–0.00018`. Pass `--kernel-backend legacy` to force
  FreeBindCraft's `v2.8.0` `pallas_tpu` Flash Triangle Attention path.
  FreeBindCraft's underlying Pallas Mosaic Flash Triangle Attention eliminates O(N³) attention
  HBM materialization with zero HBM atomics in backward and chip-aware dispatch (`bchunk` for
  `S < 320`, `all_h_1pass` for `320 <= S <= ~1,280`, `per_head_1pass`, and `tiled_3pass`),
  paired with automatic graded / `save_pallas` selective rematerialization (`N <= 512` on
  `v6e`, `N <= 768` on `v5p`) and the `v5p` Megacore previous-LayerNorm XLA barrier:

| Cloud TPU generation | Usable HBM / chip | MXU | Unchunked design & val ceiling (Flash) | Selective `save_pallas` auto cap |
| --- | ---: | ---: | ---: | ---: |
| **TPU `v5e`** (`v5litepod-1 / 4 / 8`) | `15.75 GiB` | `128×128` | **`640 residues`** | Off (`block` remat) |
| **TPU `v6e` Trillium** (`v6e-1 / 4 / 8`) | `31.24 GiB` | `256×256` | **`1,024 residues`** | `N <= 512` |
| **TPU `v5p` Megacore** (`v5p-8`) | `95.73 GiB` / logical chip | `128×128` | **`1,280 residues`** | `N <= 768` *(+ prev-LN barrier)* |

- **Multi-chip VFIO isolation:** On multi-chip TPU VMs (`v5litepod-4`, `v6e-4`, `v5p-8`),
  `--auto-multi-gpu` (default) spawns one independent worker per visible chip, pinning
  `TPU_VISIBLE_CHIPS` strictly before JAX/libtpu initialization so workers never contend for
  exclusive `/dev/vfio/<n>` locks. Single-worker runs (`--no-auto-multi-gpu`) automatically pin
  chip `0` before JAX import.
- **Persistent GCS compilation cache:** Local disk caching is enabled by default. On spot or
  ephemeral TPU VMs, point `JAX_COMPILATION_CACHE_DIR` at a Cloud Storage bucket in the same
  region to skip cold XLA compilation across restarts:

```bash
export JAX_COMPILATION_CACHE_DIR="gs://my-bucket/freebindcraft-xla-cache"
```

- **Optional Mol-1 on Cloud TPU:** Run `bash extras/install_colabfold_af3.sh --tpu` to build the
  pinned `colabfold-cpp` featurizer, pre-fetch Mol-1 weights, and install the `.local/bin/cf-af3`
  shim backed by the vendored JAX/Pallas `functions/mol1_tpu/` backend. Full Cloud TPU env knobs
  are listed in [Cloud TPU environment](reference.md#cloud-tpu-environment).

## Apple Silicon

Use an arm64 shell on macOS 26.6.2+ with Command Line Tools installed.
The installer keeps Python, the MetalJAX wheel and native helper binaries in the checkout.

```bash
bash install_apple_silicon.sh
JAX_PLATFORMS=metal .venv-metaljax/bin/python extras/check_apple_installation.py
./run_apple_silicon.sh --help
```

The Apple installation includes tmol by default. Add `--with-pyrosetta` when that engine is required.
When upgrading an existing `.venv-metaljax` checkout, re-run
`.venv-metaljax/bin/python installation/apply_colabdesign_metal.py` (or `bash install_apple_silicon.sh`)
to update the installed ColabDesign Metal preparation policy.
Launch with `./run_apple_silicon.sh` to configure JAX Metal, OpenMM and the native helpers.
Runtime capability probing enables Metal 4 NAX flash attention by default on supported M5+ devices.
The pinned `MetalJAX 0.11.9+fbc8` runtime exposes capability bitmask `caps=0xdffffbff` (`caps_v2=0xfffedffffbff` on M5+), encompassing the `0x3ff` `fbc7` stack plus native full-trunk acceleration (`0x4000 | 0x8000`):

- `0x40` (`o2_dbias`): O(N²) FP32 dBias backward scaling unchunked design up to `N <= 1,280` on quiet 128 GiB Macs.
- `0x80` (`native_batched_ffi`): native T-batched FFI lowering for batched validation and batched design.
- `0x100` (`super_kernels`): fused `TriMul-PG4-CenterLN` and BF16 SRAM tile-fused `PairTransition` NAX.
- `0x200` (`wave5_kernels`): Wave 5.1 `EvoPostOp` (`drop_res_add`, `gate_drop_res_add`, `fused_res_ln`) and `PairTransition` `need_mask=0/1` hints.
- `0x4000 | 0x8000` (`native_full_trunk`, new in `0.11.9+fbc8`): full native Metal AlphaFold2 Evoformer trunk, Extra-MSA, `TemplatePairStack`, IEEE-FP32 Flash IPA / StructureModule, direct lowering cache, and high-memory flush-threshold scaling.

In `v3.0.0`, [`ariax-formers`](https://github.com/cytokineking/ariax-formers) Metal native full-trunk acceleration (`functions/ariax_metal_bridge.py`,
covering `metal_slab_injector`, `evo_trunk_grad`, `extra_msa_pair_only`, `template_stack`,
`flash_ipa_fp32`, `lowercache`, and native RNG packing, plus high-memory flush scaling via
`FREEBINDCRAFT_METAL_M6_FLUSH_UNLOCK` on `≥ 96 GiB` Macs) activates automatically on the pinned
`MetalJAX 0.11.9+fbc8` runtime (`caps & (0x4000 | 0x8000)`). On a 128 GiB
Apple M5 Max, this accelerates end-to-end campaigns **`1.19×`** on
Ubiquitin (`30.6 → 36.3 /hr`, paired `seed=1`), **`1.49×`** on PD-L1 (`13.5 → 20.2 /hr`), and
**`1.53×`** on CA2 (`4.7 → 7.1 /hr`), and speeds up unchunked `512–1,280 aa` design steps
**`1.45–1.81×`** with **`0` swap pageouts** (verified through **`1,280 aa`** unchunked).
Existing `MetalJAX 0.11.9+fbc7` (`caps=0x3ff`) installs remain gracefully capability-gated on
FreeBindCraft's `fbc7` + `T=4` batched stack with verified **0.0% regression** (and emit a
graceful upgrade warning in `extras/check_apple_installation.py`).

Legacy `MetalJAX 0.11.9+fbc5` (`caps=0x3f`) remains backward compatible (with a warning in
`extras/check_apple_installation.py` and automatic fallback when `0x40`/`0x80`/`0x100`/`0x200` bits
are absent). On solo (`k=1`) 128 GiB+ M5 NAX hosts with live memory telemetry, the unchunked design
preflight scales up to `N <= 1,024` (`29 / 44 / 66 GiB` estimates at `N = 512 / 768 / 1024` plus a
`4 GiB` drift cushion) and up to `N <= 1,280` with `fbc6+` O(N²) dBias (`0x40`) when sufficient free
unified memory is available under the default `0.75` cap (or an explicit `--gpu-memory-cap` up to
`0.90`, or `FREEBINDCRAFT_METAL_CHUNKING=1` when other applications occupy unified memory). Smaller
unified-memory tiers (`<= 96 GiB`), packed multi-worker runs (`k >= 2`), and non-NAX backends retain
conservative preflight bounds until physically qualified. M1–M4 machines use the portable kernels
supported by the device by default; experimental `simdgroup_matrix` Flash Attention remains strictly
opt-in (`FREEBINDCRAFT_METAL_SIMDGROUP_FLASH=1`) pending physical M1–M4 hardware qualification.

Shared pure-JAX AF2 graph pruning switches (`FREEBINDCRAFT_MSACOL_NSEQ1_COLLAPSE`,
`FREEBINDCRAFT_SM_HOIST_IPA_BIAS`, `FREEBINDCRAFT_SM_FINAL_ITER_SC`, `FREEBINDCRAFT_SKIP_DEAD_PRNG`,
and `FREEBINDCRAFT_TEMPLATE_ZERO_SKIP`), MLX command-buffer cadence (`100/128` `low_mem` default on
`fbc6+` / `150/256` `balanced` on legacy `fbc4`/`fbc5` for `N >= 384`), pressure-gated
`maybe_clear_metal_cache`, disk self-test caching, alignment options (`FREEBINDCRAFT_METAL_ALIGN4`
and `FREEBINDCRAFT_METAL_ALIGN_IMPL=eigh`), and batched validation/design sizing are documented in
[Apple environment options](reference.md#apple-environment) and
[Runtime environment](reference.md#runtime-environment). Inline Mol-1 scoring uses reclaim-aware
unified-memory headroom (`pressure_level >= 4` fails closed; `pressure_level == 2` scales by
`0.80×`) with deferred refolds drained through `Mol1CatchUpQueue`. Use `scripts/bench_metal_ab.py`
for hermetic interleaved A/B, ablation, capacity, and campaign benchmarking.

| Launcher control | Effect |
| --- | --- |
| `--no-attention-epilogues` | Disables the attention epilogues and flash attention. |
| `--no-fast-kernels` | Disables non-bit-exact accelerated kernels. |
| `FREEBINDCRAFT_METAL_CHUNKING=1` | Allows chunking for complexes above 384 total residues to reduce memory demand. |
| `FREEBINDCRAFT_METAL_SIMDGROUP_FLASH=1` | Opts into experimental portable `simdgroup_matrix` Flash Attention on M1–M4 (`MetalJAX 0.11.9+fbc8` and legacy `0.11.9+fbc7`/`fbc5`). |

## Docker on NVIDIA Linux

Install Docker and the NVIDIA Container Toolkit and configure the NVIDIA runtime.
The default image includes tmol. For a build with PyRosetta use
`--build-arg WITH_PYROSETTA=true`. To omit tmol use `--build-arg WITH_TMOL=false`.

```bash
docker build -t freebindcraft:gpu .
python docker_cli.py
```

The wizard mounts the working directory, PDB parent and output directory at their host paths.
For a manual run, put the PDB and target settings in `inputs/`. Set `starting_pdb`
to `/inputs/target.pdb` and `design_path` to `/outputs` inside the JSON.

```bash
mkdir -p bindcraft_out
docker run --rm --gpus all --ulimit nofile=65536:65536 \
  -v "$PWD/inputs:/inputs:ro" -v "$PWD/bindcraft_out:/outputs" freebindcraft:gpu \
  python bindcraft.py --settings /inputs/target.json --backend tmol
```

## SLURM

Submit from the checkout so the wrapper can find the program if SLURM spools the script.
Adjust the partition and GPU request for the cluster. The wrapper activates BindCraft,
accepts settings, advanced and filter paths and forwards additional CLI flags.
On clusters with NFS or a quota-limited home, uncomment the cache export in the batch script
so the variable expands on the allocated node:

```bash
export JAX_COMPILATION_CACHE_DIR="${SLURM_TMPDIR:-/tmp/$USER/jax_xla_cache}"
```

From the submission shell:

```bash
sbatch bindcraft.slurm --settings settings_target/my_target.json --backend tmol
```

## Multiple GPUs and workers

Automatic multi-GPU coordination is enabled by default. Use `--gpu-ids` to select visible
indices or UUIDs, and `--design-workers` to cap concurrent workers across the allocation.
Use `--no-auto-multi-gpu` for a single process. `--auto-multi-gpu` enables coordination explicitly.

The default is one worker per card. `--workers-per-gpu auto` considers target-plus-binder
length, scoring backend and memory headroom. An explicit positive count requests packing.
Two workers can overlap CPU relaxation and GPU design, but sharing a saturated GPU can slow both.
[Measured campaign throughput](../performance_data/figures/multi-worker-throughput-scaling.png)

`--gpu-memory-cap` accepts `auto` or a fraction in (0, 1]. The automatic ceiling is 0.85
on CUDA and 0.75 on Metal. Metal clamps explicit caps to 0.90. The cap covers all workers
on the device. On unified-memory Macs, other applications also consume that budget.

### NVIDIA CUDA MPS

On dedicated flagship Hopper and Blackwell GPUs (`>= 70 GiB` usable VRAM, compute
capability `>= 9.0`, `>= 120` SMs — e.g., RTX PRO 6000, H200, B200), starting NVIDIA
Multi-Process Service (MPS) lets multiple workers share the GPU efficiently when running
`--workers-per-gpu auto` with default `tmol` and `cuEquivariance` kernels. When MPS is
active on an eligible GPU, `auto` packs **`k=3` workers for `N <= 160` total residues**
and **`k=2` workers for `161–224` residues** (`+44.5%` to `+112.2%` steady-state
throughput over a single worker on the same card), while keeping saturated large targets
(`N >= 400`) at `k=1` and withholding automatic MPS packing from opt-in `omm-cuda` relax
overrides (which can still request explicit `--workers-per-gpu N`).

> **Important for single-worker runs:** Whenever an NVIDIA MPS daemon is detected,
> FreeBindCraft conservatively disables both expanded `v2.3.0` unchunked length limits and
> background async `tmol` overlap—even when running only 1 worker (`--workers-per-gpu 1`).
> Stop the MPS daemon (`echo quit | nvidia-cuda-mps-control`) or set
> `BINDCRAFT_CUDA_MPS_ACTIVE=0` (if MPS is not serving your GPU) before running solo
> single-worker campaigns.

On native Linux (same user as `bindcraft.py`):

```bash
export CUDA_MPS_PIPE_DIRECTORY=/tmp/nvidia-mps
export CUDA_MPS_LOG_DIRECTORY=/tmp/nvidia-mps-log
nvidia-cuda-mps-control -d
python bindcraft.py --settings settings_target/my_target.json --backend tmol --workers-per-gpu auto
# When finished:
echo quit | nvidia-cuda-mps-control
```

Inside Docker, start the MPS daemon on the host first and share host IPC plus the MPS pipe directory:

```bash
docker run --rm --gpus all --ipc=host --ulimit nofile=65536:65536 \
  -v /tmp/nvidia-mps:/tmp/nvidia-mps \
  -v "$PWD/inputs:/inputs:ro" -v "$PWD/bindcraft_out:/outputs" freebindcraft:gpu \
  python bindcraft.py --settings /inputs/target.json --backend tmol --workers-per-gpu auto
```

FreeBindCraft checks each GPU for an already-running NVIDIA MPS daemon (it never starts
one automatically) and only packs multiple workers onto GPUs whose compute mode and
`nvidia-smi` server attachment allow shared access; uncovered or Exclusive-mode GPUs fall
back cleanly to the standard non-MPS policy.

## Troubleshooting

| Symptom | Check or action |
| --- | --- |
| Too many open files | Inspect `ulimit -n` and `bash extras/check_ulimit.sh`. Raise the launching shell's soft limit to 65536 if the hard limit allows it. |
| Metal `RESOURCE_EXHAUSTED` | Free unified memory, reduce concurrent workers or enable chunking for large complexes. |
| `PermissionError` at `/root/software/pdl1` | For native runs change the target's output path to a writable directory. For the bundled Docker preset mount the host output there. |
| tmol unavailable | Check the selected interpreter with the installation verifier. The Linux worker must have both torch and tmol installed. |
