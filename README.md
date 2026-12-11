# FreeBindCraft

<p align="center">
  <img src="free-bindcraft.png" alt="FreeBindCraft" width="220" />
</p>

FreeBindCraft runs Martin Pacesa’s BindCraft v1.5.2 protein binder design workflow on
Linux NVIDIA GPUs and Apple Silicon. It adds PyRosetta-free scoring (`tmol` and OpenMM),
ipSAE ranking, and automatic multi-worker GPU packing.

Compared to `v1.0.7`, FreeBindCraft `v2.1.0` runs campaigns up to **4.56× faster**
(**78% fewer GPU-hours**), cuts peak GPU memory by up to **47%**, and fits much larger
target–binder complexes: up to **768 residues on a 24 GB RTX 4090, 1,024 on a 48 GB L40,
and 1,280 on a 96 GB RTX PRO 6000**. On a 128 GB Apple M5 Max, it runs AlphaFold2 design
steps up to **2.76× faster** and handles complexes up to **617 residues**.
[Upstream BindCraft](https://github.com/martinpacesa/BindCraft) · [Quick start](#quick-start)

FreeBindCraft is source-available and free for academic research, internal commercial
use (including biotech and pharmaceutical drug discovery on your own hardware or private
cloud), and non-hosted contracted design work — with no Rosetta license needed and no
Ariax Bio claims or royalties on the sequences, structures, or therapeutics you design.
Offering third-party hosted, API, or commercial platform execution requires a commercial
license ([license summary](#citations-and-license) · [full license](LICENSE)).

## Benchmarks

End-to-end binder design throughput (`v1.0.7 → v2.0.0 → v2.1.0`) and maximum complex
size across 24, 48, and 96 GB NVIDIA GPUs:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="performance_data/figures/freebindcraft_hero_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="performance_data/figures/freebindcraft_hero_light.svg" />
  <img src="performance_data/figures/freebindcraft_hero_light.svg" width="1120" alt="Ubiquitin throughput rose from 14.2 to 57.4 to 65.0 trajectories per hour across FreeBindCraft v1.0.7, v2.0.0, and v2.1.0 on RTX PRO 6000. v2.1.0 kept Flash attention active through 768, 1,024, and 1,280 residues on 24, 48, and 96 GB NVIDIA GPUs." />
</picture>

On a single RTX PRO 6000, `v2.1.0` completed a 6-trajectory Ubiquitin campaign in
**5 min 33 s** (down from **25 min 16 s** in `v1.0.7` — **4.56× faster**) and ran
406-residue CA2 campaigns **3.84× faster**. On larger targets, custom attention kernels
cut peak GPU memory by up to **47%** (25.5 → 13.4 GiB on an A100 80 GB for CA2) and
keep fast-path design running cleanly up to **1,280 residues** without running out of
memory. Full tables, Apple Silicon results, and cross-GPU comparisons (`RTX PRO 6000`,
`H100`, `A100`, `L40`, `RTX 4090`, `M5 Max`) are in
[benchmark methods and campaign data](performance_data/README.md).

## What's new in v2.1.0

Improvements over `v2.0.0`:

- **Design binders for much larger targets on NVIDIA GPUs.** Memory-aware Flash
  attention chunking eliminates the sudden slowdown and out-of-memory wall on larger
  complexes, extending fast-path design to **768 residues on 24 GB GPUs** (RTX 4090),
  **1,024 on 48 GB** (L40), and **1,280 on 96 GB** (RTX PRO 6000). On a 24 GB RTX 4090
  at 513 residues, each design step uses **34% less memory** (16.7 → 11.1 GiB) and runs
  **2.29× faster** (10.6 → 4.6 s/step), speeding up 16 GB and 24 GB memory-constrained
  campaigns **2.56–2.57×**.
- **Faster restarts and overlapped relaxation/scoring.** Expanded compilation caching
  cuts cold-restart startup time by **11%** (133/134 cached hits on restart vs. 4/135 in
  `v2.0.0`), while running `tmol` relaxation and interface scoring in the background
  alongside AlphaFold2 validation boosts campaign throughput another **11–14%** and
  speeds up 20-sequence design validation by **11–18%**.
- **Bigger targets and lower memory on Apple Silicon.** Bundled `MetalJAX 0.11.9+fbc5`
  cuts `tmol` relaxation memory by **42%** (8.25 → 4.79 GiB), unlocks **617-residue**
  complexes on a 128 GB M5 Max (13.2 s/step, 26.0 GiB, zero swap), and accelerates
  AlphaFold2 design steps **2.16–2.76×** over stock Metal. Experimental Flash attention
  support is also available as an opt-in for M1–M4 Macs
  ([platform setup](docs/platforms.md)).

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

## Documentation

- [Run and resume a campaign](docs/running.md)
- [Install, scale and troubleshoot](docs/platforms.md)
- [Look up options, metrics and output files](docs/reference.md)
- [Inspect benchmark methods and campaign data](performance_data/README.md)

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
