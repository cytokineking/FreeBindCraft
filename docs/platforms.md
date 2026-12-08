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
The planner considers per-worker VRAM before selecting unchunked execution.
Use `--no-fast-kernels` for a stock-kernel comparison.

The CUDA XLA compilation cache is on by default. Compiled executables are keyed by shape
and compilation configuration. Compatible trajectories, workers and resumed jobs can load
them after `clear_mem()` releases in-memory compilations. A new length can require a new compile.
The default private cache lives below `~/.cache/freebindcraft/jax_xla_cache/` (or XDG cache home),
with a namespace for the runtime versions. Set `FREEBINDCRAFT_CUDA_COMPILATION_CACHE=0` to opt out.

## Apple Silicon

Use an arm64 shell on macOS 26.6.2+ with Command Line Tools installed.
The installer keeps Python, the MetalJAX wheel and native helper binaries in the checkout.

```bash
bash install_apple_silicon.sh
JAX_PLATFORMS=metal .venv-metaljax/bin/python extras/check_apple_installation.py
./run_apple_silicon.sh --help
```

The Apple installation includes tmol by default. Add `--with-pyrosetta` when that engine is required.
Launch with `./run_apple_silicon.sh` to configure JAX Metal, OpenMM and the native helpers.
Runtime capability probing enables Metal 4 flash attention on supported M5+ devices.
M1–M4 machines use the portable kernels supported by the device.

| Launcher control | Effect |
| --- | --- |
| `--no-attention-epilogues` | Disables the attention epilogues and flash attention. |
| `--no-fast-kernels` | Disables non-bit-exact accelerated kernels. |
| `FREEBINDCRAFT_METAL_CHUNKING=1` | Allows chunking for complexes above 384 total residues to reduce memory demand. |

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

## Troubleshooting

| Symptom | Check or action |
| --- | --- |
| Too many open files | Inspect `ulimit -n` and `bash extras/check_ulimit.sh`. Raise the launching shell's soft limit to 65536 if the hard limit allows it. |
| Metal `RESOURCE_EXHAUSTED` | Free unified memory, reduce concurrent workers or enable chunking for large complexes. |
| `PermissionError` at `/root/software/pdl1` | For native runs change the target's output path to a writable directory. For the bundled Docker preset mount the host output there. |
| tmol unavailable | Check the selected interpreter with the installation verifier. The Linux worker must have both torch and tmol installed. |
