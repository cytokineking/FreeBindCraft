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

### Kernels and the compilation cache

Fast kernels activate automatically on supported NVIDIA GPUs with compute capability `sm_80+`.
The attention path uses cuEquivariance when available and falls back to cuDNN when needed.
The planner considers per-worker effective BFC VRAM before selecting unchunked execution:
`< 14.5 / 14.5 / 22 / 42 GiB` select unchunked length caps of `384 / 512 / 768 / 1024`.
Above the unchunked cap under BF16 `cueq_tri_attn`, Flash-safe cliff chunking selects a
VRAM-tiered `subbatch_size` in `{32, 64, 128}` (overrideable via
`FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE` or disabled via `FREEBINDCRAFT_CUDA_FLASH_CHUNKS=0`)
so `cueq_tri_attn` stays active across full chunks and remainder shards instead of dropping
to non-Flash `subbatch_size=4`; FP32 and non-cuEquivariance paths retain `subbatch_size=4`.
Use `--no-fast-kernels` for a stock-kernel comparison.

The CUDA XLA compilation cache is on by default, with persistence thresholds lowered to
`0` s / `-1` B (`FREEBINDCRAFT_CUDA_CACHE_THRESHOLDS=1`) and a 4 GiB LRU size bound when
managed. Compiled executables are keyed by shape and compilation configuration. Compatible
trajectories, workers and resumed jobs can load them after `clear_mem()` releases in-memory
compilations. A new length can require a new compile. The default private cache lives below
`~/.cache/freebindcraft/jax_xla_cache/` (or XDG cache home), with a namespace for the runtime
versions. Set `FREEBINDCRAFT_CUDA_COMPILATION_CACHE=0` to opt out.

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
M1–M4 machines use the portable kernels supported by the device by default; portable
`simdgroup_matrix` Flash Attention (`FREEBINDCRAFT_METAL_SIMDGROUP_FLASH=1`, requiring
`MetalJAX 0.11.9+fbc5` / `caps & 0x30 == 0x30`) remains experimental opt-in pending physical
M1–M4 hardware qualification.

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

On dedicated flagship Hopper and Blackwell GPUs (`>= 70 GiB` effective VRAM, compute capability
`>= 9.0`, `>= 120` SMs — e.g. RTX PRO 6000, H200, B200), starting NVIDIA Multi-Process Service
(MPS) removes multi-context switching overhead when running `--workers-per-gpu auto` with default
`tmol` and `cuEquivariance` fast kernels. When verified MPS coverage is active, `auto` expands
packing to **`k=3` for `N <= 160`** and **`k=2` for `N <= 224`**, adding `+44%` to `+112%`
steady-state throughput over a single worker on the same card (while keeping `N >= 400` saturated
targets at `k=1` and withholding `auto` MPS uplift from opt-in `omm-cuda` relax overrides, which
can still request explicit `--workers-per-gpu N`).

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

MPS detection is strictly fail-closed per GPU: FreeBindCraft requires a responsive
`nvidia-cuda-mps-control` daemon (`CUDA_MPS_PIPE_DIRECTORY`, default `/tmp/nvidia-mps`) and
verifies per-GPU `nvidia-cuda-mps-server` attachment via `nvidia-smi` on multi-GPU or
Exclusive-mode hosts (allowing lazy server startup only on a single-GPU Default-mode host).
Unverified or uncovered cards fall back cleanly to the non-MPS policy (`k=1` on Exclusive cards).

## Troubleshooting

| Symptom | Check or action |
| --- | --- |
| Too many open files | Inspect `ulimit -n` and `bash extras/check_ulimit.sh`. Raise the launching shell's soft limit to 65536 if the hard limit allows it. |
| Metal `RESOURCE_EXHAUSTED` | Free unified memory, reduce concurrent workers or enable chunking for large complexes. |
| `PermissionError` at `/root/software/pdl1` | For native runs change the target's output path to a writable directory. For the bundled Docker preset mount the host output there. |
| tmol unavailable | Check the selected interpreter with the installation verifier. The Linux worker must have both torch and tmol installed. |
