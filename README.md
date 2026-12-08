# FreeBindCraft

<p align="center">
  <img src="free-bindcraft.png" alt="FreeBindCraft" width="220" />
</p>

FreeBindCraft runs Martin Pacesa’s BindCraft v1.5.2 protein binder design workflow on
Linux NVIDIA GPUs and Apple Silicon. It adds two PyRosetta-free scoring engines (`tmol`
and OpenMM), ipSAE ranking, and multi-worker execution. Hardware-specific CUDA and
Apple Silicon optimizations deliver up to 4× faster trajectories and cut peak memory
usage by up to 47%, enabling faster campaigns and larger targets.
[Upstream BindCraft](https://github.com/martinpacesa/BindCraft)

FreeBindCraft is source-available and free for academic research, internal commercial
use (including biotech and pharmaceutical drug discovery on your own hardware or private
cloud), and non-hosted contracted design work — with no Rosetta license needed and no
Ariax Bio claims or royalties on the sequences, structures, or therapeutics you design.
Offering third-party hosted, API, or commercial platform execution requires a commercial
license ([license summary](#citations-and-license) · [full license](LICENSE)).

## Quick start

Use x86_64 Linux with Conda and NVIDIA driver ≥ 575.57.08, or an arm64 Mac with
macOS 26.6.2+ and Apple Command Line Tools (`xcode-select --install`).
Allow about 5.5 GB for AlphaFold weights in `params/`, in addition to the environment and outputs.

```bash
git clone https://github.com/cytokineking/FreeBindCraft
cd FreeBindCraft
bash install_bindcraft.sh --no-pyrosetta
```

### Linux

```bash
conda activate BindCraft
python extras/check_linux_installation.py --no-pyrosetta
python bindcraft.py --backend tmol --max-attempts 1 \
  --settings settings_target/ubiquitin_apple_small.json \
  --advanced settings_advanced/apple_silicon_ubiquitin_small.json
```

### Apple Silicon

```bash
JAX_PLATFORMS=metal .venv-metaljax/bin/python extras/check_apple_installation.py
./run_apple_silicon.sh --backend tmol --max-attempts 1 \
  --settings settings_target/ubiquitin_apple_small.json \
  --advanced settings_advanced/apple_silicon_ubiquitin_small.json
```

Both examples write to `runs/ubiquitin-apple-example/output/`. The Ubiquitin smoke
preset sets `max_trajectories: 1`. A completed attempt can yield zero accepted designs.

### Docker and SLURM

For NVIDIA Docker, build with `docker build -t freebindcraft:gpu .`, then run `python docker_cli.py`.
On a cluster, submit `sbatch bindcraft.slurm --settings settings_target/ubiquitin_apple_small.json --advanced settings_advanced/apple_silicon_ubiquitin_small.json --backend tmol`.
[Platform setup and volume mounts](docs/platforms.md)

## Scoring backends

Automatic selection follows **pyrosetta → tmol → openmm**.
With `--no-pyrosetta`, it follows **tmol → openmm**.

| Engine | Relaxation and scoring | Filter implications |
| --- | --- | --- |
| `tmol` | PyTorch/tmol FastRelax, energy and H-bond scoring | Omits PackStat. Filters skip the missing value. |
| `pyrosetta` | Rosetta FastRelax and InterfaceAnalyzer | Includes PackStat and Rosetta energy terms. |
| `openmm` | OpenMM relaxation, FASPR packing and geometric scoring | Five fixed energy/H-bond placeholders can bypass the intended physical filters. Thresholds evaluate the constants. |

## Benchmarks

Single-worker fixed-work trajectory time (140 design iterations, MPNN, AF2 validation, three relaxations
and three scorings; NVIDIA CUDA: steady-state median of trajectories 2–4 with default persistent XLA disk cache
and warm workers; Apple M5 Max: archived `MetalJAX 0.11.9+fbc4` median of three independent fresh processes):

![Workflow time by hardware and backend](performance_data/figures/timing-3mode-overview.png)

For empty-cache first-trajectory times, numeric tables, and multi-worker GPU packing
(`+26–84%` Ubiquitin throughput on 48 GB L40 with `--workers-per-gpu auto`; `+36–40%` on 128 GB M5 Max with `k=2`),
see [benchmark methods and campaign data](performance_data/README.md).

## Documentation

- [Run and resume a campaign](docs/running.md)
- [Install, scale and troubleshoot](docs/platforms.md)
- [Look up options, metrics and output files](docs/reference.md)
- [Inspect benchmark methods and campaign data](performance_data/README.md)

## Recent performance updates

December 2026 (`9af62280` → `v2.0.0`, measured on internal pre-release revision `f7caa8c8` for NVIDIA CUDA; archived `74462806`/`fbc3` → `fbc4` on Apple M5 Max):

- **NVIDIA CUDA (`sm_80+`):** Enabled `cuEquivariance` Flash Triangle Attention, PG4 `TriangleMultiplication`,
  fast `OuterProductMean`, VRAM-gated unchunked preparation, compile deduplication, and default persistent XLA
  disk caching (`2.35–3.09×` faster steady-state Ubiquitin and `2.97–4.30×` faster CA2 with `−22%` to `−47%` peak VRAM on `tmol`).
- **Apple Silicon:** Upgraded to `MetalJAX 0.11.9+fbc4` (`1.96–2.01×` faster Ubiquitin,
  `2.30–2.39×` faster CA2, and `−31%` to `−34%` lower peak process footprint vs. archived `fbc3`).
- **Multi-worker packing:** Added empirically calibrated `--workers-per-gpu auto` scheduling bounded by VRAM caps,
  unchunking cliffs, and GPU saturation ([multi-worker scaling](performance_data/README.md#packing-workers-on-one-gpu)).

![Performance gains from baseline to current](performance_data/figures/optimization-speedup-overview.png)

[Paired measurements, fixed-chunking controls and CSV data](performance_data/README.md#optimization-attribution-and-memory-reduction).

## Citations and license

Cite Pacesa et al., *One-shot design of functional protein binders with BindCraft*
(*Nature*, 2025), and Dunbrack for ipSAE ranking. [BindCraft paper](https://www.nature.com/articles/s41586-025-09429-6) · [ipSAE preprint](https://www.biorxiv.org/content/10.1101/2025.02.10.637595v1)

FreeBindCraft is an independent fork maintained by Ariax Bio, LLC (not affiliated with
or endorsed by the upstream BindCraft authors; "Free" refers to running without
PyRosetta—no Rosetta license needed). Ariax Bio's contributions are source-available
under the [Ariax Bio Source-Available License 1.0](LICENSE): free for academic research
and teaching, internal commercial R&D and production, and internally operated
contracted design/CRO work. Ariax Bio claims no rights or royalties in designed
proteins, sequences, structures, or therapeutics generated using FreeBindCraft.
Except for institutional academic access permitted by Section 3(iii), providing third
parties with hosted, API, agentic, or on-demand execution of covered functionality
(whether free or paid), or embedding it into a commercial product, platform, or BYOC
service offered to third parties, requires a commercial license (`licensing@ariax.bio`).
This summary does not replace the full license text. Versions published prior to commit
`c1fcd0e5` remain under MIT, and commits `c1fcd0e5` through `9af62280` (including
`v1.0.8`–`v1.0.9`) remain under Elastic License 2.0.
Upstream software, data, and model weights retain their own licenses.
[License](LICENSE) · [Third-party notices](THIRD_PARTY_LICENSES.md)
