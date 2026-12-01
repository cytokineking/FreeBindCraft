# FreeBindCraft on Apple Silicon

FreeBindCraft runs natively on Apple Silicon Macs. AlphaFold and ProteinMPNN use the Apple GPU via MetalJAX. Relaxation and scoring support all three backends: **`tmol` (`beta2016` on PyTorch + Metal/MPS offload)**, **`openmm`/`FASPR` (`OpenCL` GPU)**, and **CPU `pyrosetta`**.

**Apple performance optimizations are enabled by default.** The installer handles the backend setup; no extra performance flags or manual patches are needed.

## Install

From the repository directory, install the native dependencies and model weights for the PyRosetta-free quick start.

```bash
xcode-select --install  # If Apple Command Line Tools are not installed
bash install_bindcraft.sh --no-pyrosetta
```

Finish the Command Line Tools installation before running the second command. The installer sets up MetalJAX, OpenMM/FASPR, and PyTorch/`tmol` inside the checkout and manages its own Python environment.

For an install that also includes PyRosetta, use `bash install_bindcraft.sh` with no flags. The platform-specific `install_apple_silicon.sh` defaults to omitting PyRosetta and accepts `--with-pyrosetta` to include it. Both installers accept `--no-tmol` to skip PyTorch/`tmol`.

To update an existing installation, pull the latest code and rerun the installer.

## Run

This command runs a single attempt with the small ubiquitin example.

```bash
./run_apple_silicon.sh \
  --settings settings_target/ubiquitin_apple_small.json \
  --advanced settings_advanced/apple_silicon_ubiquitin_small.json \
  --backend tmol \
  --max-attempts 1 --seed 42 --no-plots --no-animations
```

This designs a 70-residue binder against ubiquitin. Results go to `runs/ubiquitin-apple-example/output`. The command runs one design attempt; it may produce no designs that pass the filters.

Use your own target and advanced settings for other jobs. Change `design_path` in the target settings to choose a new output directory. No environment activation is needed.

Choose the engine with `--backend pyrosetta`, `--backend tmol`, or `--backend openmm`. When PyRosetta is absent, the launcher defaults to OpenMM. Pass `--backend tmol` explicitly to use the PyTorch worker. [Engine comparison](../technical_overview/FreeBindCraft_Technical_Overview.md#engine-comparison)

## Performance and memory

On the M5 Max, the small benchmark takes about four minutes and uses about 8 GiB of memory. The larger CA2 benchmark takes about 33 minutes and uses about 29 GiB. See the [NVIDIA comparison and time breakdowns](benchmarks/README.md).

For repeated attempts at the same binder length, the launcher accepts `--trajectory-cache`. [Cache settings and scheduling](../docs/campaigns.md#exact-length-trajectory-cache) · [Design-only cache timings](../performance_data/trajectory_cache.md)

The default favors speed by running without chunking. For lower memory use on targets plus binders exceeding 384 residues, set `FREEBINDCRAFT_METAL_CHUNKING=1` before your run command. This processes smaller batches and runs more slowly. Leave memory available for macOS and other applications.

<details>
<summary>Troubleshooting</summary>

If MetalJAX reports `RESOURCE_EXHAUSTED` during model loading and names `METALJAX_MEM_SYS_MB`, the limit applies to memory across the Mac. Retry when other workloads have released memory.

To check the GPU and native tools, run the installation check from the checkout.

```bash
JAX_PLATFORMS=metal .venv-metaljax/bin/python extras/check_apple_installation.py
```

These switches disable individual optimizations for troubleshooting.

| Optimization | How to disable it |
|---|---|
| Attention kernels | Add `--no-attention-epilogues` to the run command |
| Conversion optimization | Set `METALJAX_SLICE_BEFORE_CONVERT=0` before the run command |

Remove these overrides to restore the defaults.

</details>
