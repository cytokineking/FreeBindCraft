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
The legacy CUDA selection flag is accepted for compatibility. Pip installs the pinned runtime.
For an image build without a visible GPU, `--skip-gpu-check` skips the hardware check.
Run the full verifier on a GPU host after deployment.

When `nvcc` is present on the host, the Linux installer also compiles the native CUDA Amber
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

Accelerated AlphaFold2 kernels activate automatically on Ampere and newer NVIDIA GPUs
(`sm_80+`), using `cuEquivariance` when installed and falling back to cuDNN when needed.
Count the residues in your **target and binder together** when estimating GPU memory
requirements. On single-worker runs using `cuEquivariance` (without an active NVIDIA MPS
daemon), FreeBindCraft selects the largest combined length that runs without splitting
attention into memory-saving chunks:

| Illustrative NVIDIA GPU tier | Single-worker unchunked ceiling (`v2.3.0`) | Verified production-cap max (`0.85 + tmol`) |
| --- | ---: | ---: |
| **16 GB** (e.g. RTX A4000) | **448 residues** *(up from 384)* | **448 residues** *(staged calibration)* |
| **24 GB** (e.g. RTX 4090) | **640 residues** *(up from 512)* | **640 residues\*** *(unchunked; `768` OOMs)* |
| **32 GB** (e.g. RTX 5090) | **768 residues** | **768 residues** *(staged calibration)* |
| **48 GB** (e.g. L40 / L40S) | **960 residues** *(up from 768)* | **1,024 residues** *(Flash-chunked; `960` unchunked)* |
| **64–80 GB** (e.g. A100 / H100) | **1,024 residues** *(policy tier)* | — |
| **96+ GB** (e.g. RTX PRO 6000 / H200 / B200) | **1,280 residues** | **1,280 residues** *(unchunked; highest tested)* |

*\*Under shipping `0.85 + tmol` memory budgets on a 24 GB RTX 4090, `640` residues runs
unchunked (`13.6 GiB`, `6.2 s/step`) with zero OOMs while `768` residues hits a cuSOLVER
workspace OOM (`768` only succeeded in an earlier `v2.1.0` isolated JAX-only probe).*

Actual tier selection is based on each worker's usable JAX memory budget rather than
nominal card VRAM alone (exact allocator thresholds and chunk-size overrides are listed in
[CUDA environment options](reference.md#cuda-environment)). Multi-worker GPU packing,
cuDNN fallback, and **any run while an NVIDIA MPS daemon is active (even with 1 worker)**
retain conservative unchunked limits (`384 / 512 / 768 / 1,024 / 1,280`) to protect
shared GPU memory. Above the unchunked limit, FreeBindCraft switches to memory-saving
chunked attention so larger complexes may still run when GPU memory permits, though
automatic chunking cannot prevent every out-of-memory failure. Use `--no-fast-kernels`
for a stock-kernel comparison.

The persistent CUDA compilation cache is on by default (stored under
`~/.cache/freebindcraft/jax_xla_cache/` or `$XDG_CACHE_HOME`, bounded to 4 GiB, with
`FREEBINDCRAFT_CUDA_CACHE_THRESHOLDS=1` so fast-compiling stages are also saved).
Restarted campaigns, resumed jobs, and parallel workers reuse cached compiled models
automatically instead of waiting through cold compilations; set
`FREEBINDCRAFT_CUDA_COMPILATION_CACHE=0` to opt out.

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
On solo (`k=1`) 128 GiB+ M5 NAX hosts with live memory telemetry, the unchunked design preflight
scales up to `N <= 1024` (`29 / 44 / 66 GiB` estimates at `N = 512 / 768 / 1024` plus a `4 GiB`
drift cushion); `N = 768–1024` require a quiet 128 GiB host with sufficient free unified memory
under the default `0.75` cap, or an explicit `--gpu-memory-cap` (up to `0.90`) or
`FREEBINDCRAFT_METAL_CHUNKING=1` when other applications occupy unified memory. Smaller unified-memory
tiers (`<= 96 GiB`), packed multi-worker runs (`k >= 2`), and non-NAX backends retain the
conservative cubic preflight above 406 residues until physically qualified.
M1–M4 machines use the portable kernels supported by the device by default; experimental
Flash Attention (`FREEBINDCRAFT_METAL_SIMDGROUP_FLASH=1`, see
[Apple environment options](reference.md#apple-environment)) remains opt-in pending
physical M1–M4 hardware qualification.

| Launcher control | Effect |
| --- | --- |
| `--no-attention-epilogues` | Disables the attention epilogues and flash attention. |
| `--no-fast-kernels` | Disables non-bit-exact accelerated kernels. |
| `FREEBINDCRAFT_METAL_CHUNKING=1` | Allows chunking for complexes above 384 total residues to reduce memory demand. |
| `FREEBINDCRAFT_METAL_SIMDGROUP_FLASH=1` | Opts into experimental portable `simdgroup_matrix` Flash Attention on M1–M4 (`MetalJAX 0.11.9+fbc5`). |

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
