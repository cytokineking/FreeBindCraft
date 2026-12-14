# FreeBindCraft

<p align="center">
  <img src="free-bindcraft.png" alt="FreeBindCraft" width="100%" />
</p>

FreeBindCraft runs Martin Pacesa’s BindCraft protein binder design workflow on
Linux NVIDIA GPUs and Apple Silicon. It adds PyRosetta-free scoring (`tmol` and OpenMM),
ipSAE ranking, and optional automatic multi-worker GPU packing (default: 1 worker per GPU;
enable with `--workers-per-gpu auto`).

In same-GPU benchmarks on an RTX PRO 6000, FreeBindCraft `v2.3.0` runs fixed-workload
campaigns up to **6.12× faster** than `v1.0.7` with three NVIDIA MPS workers (**84% fewer
GPU-hours**; **4.79× faster** with two non-MPS workers), cuts single-worker 10-sequence
Ubiquitin wall time by **15–17%** over `v2.2.0` (**+20.1% to +25.7%** steady-state
throughput), reduces peak GPU memory by up to **58%** compared to stock `v1.0.7` kernels
at 768 residues, and fits substantially larger target–binder complexes under shipping
memory limits: **448 residues on 16 GB (RTX A4000)**, **640 on 24 GB (RTX 4090)**,
**1,024 on 48 GB (L40S; 960 unchunked)**, and **1,280 unchunked on 96 GB (RTX PRO 6000)**.
On a 128 GB Apple M5 Max, it runs AlphaFold2 design steps up to **2.76× faster** than
stock Metal and handles complexes up to **617 residues**.
[Upstream BindCraft](https://github.com/martinpacesa/BindCraft) · [Quick start](#quick-start) · [Changelog](CHANGELOG.md)

FreeBindCraft is source-available and free for academic research, internal commercial
use (including biotech and pharmaceutical drug discovery on your own hardware or private
cloud), and non-hosted contracted design work — with no Rosetta license needed and no
Ariax Bio claims or royalties on the sequences, structures, or therapeutics you design.
Offering third-party hosted, API, or commercial platform execution requires a commercial
license ([license summary](#citations-and-license) · [full license](LICENSE)).

## Benchmarks

Fixed-workload trajectory throughput (`v1.0.7 → v2.3.0`) on RTX PRO 6000 and live
`v1.0.7` (stock AF2) vs. `v2.3.0` complex-size limits across 16–96 GB NVIDIA GPUs:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="performance_data/figures/freebindcraft_hero_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="performance_data/figures/freebindcraft_hero_light.svg" />
  <img src="performance_data/figures/freebindcraft_hero_light.svg" width="100%" alt="Ubiquitin trajectory throughput rose from 14.2 to 87.2 trajectories per hour with 3 NVIDIA MPS workers (6.12x vs. v1.0.7, +6.0% paired same-host vs. v2.2.0; 68.2/hr non-MPS, 4.79x), while v2.3.0 sped up all seven same-host benchmarks by 4.4% to 20.1% (up to +25.7% warm) and ran complexes up to 448, 640, 1,024 (960 unchunked), and 1,280 (unchunked) residues on 16, 24, 48, and 96 GB GPUs." />
</picture>

On one RTX PRO 6000 in a paired same-host comparison against `v2.2.0`, `v2.3.0` improved
every tested fixed-workload benchmark (**+4.4% to +20.1%** external throughput; **+1.6%
to +25.7%** warm steady-state): six Ubiquitin trajectories finished in **4 min 08 s** with
three NVIDIA MPS workers (`87.2 /hr` — **+6.0%** over `v2.2.0` on the same machine and
**6.12×** faster than `v1.0.7`'s **25 min 16 s** OpenMM run) and **5 min 17 s** without
MPS (`68.2 /hr`, **4.79×** vs. `v1.0.7`, `+4.4%` vs. `v2.2.0`); single-worker 10-sequence
Ubiquitin campaigns reached **60.5 /hr** warm (**+25.7%**, cutting total wall time from
`327.6 → 272.9 s`, **−16.7%**); fresh-restart time to first trajectory dropped **14.9%**
(`109 → 93 s`, **4.23×** vs. `v1.0.7`, reusing all `24/24` cached models); four-length
PD-L1 sweeps (`65–150` residues) ran **6.1% faster** overall (**+11.4%** warm, **−45.6%**
validation/scoring wait); and 406-residue CA2 campaigns reached **4.33×** `v1.0.7`
(`14.8 /hr` external, `18.1 /hr` warm, `+4.5%` over `v2.2.0`). These benchmarks disable
acceptance filters (`no_filters.json`) to measure fixed computational work per trajectory;
the number of accepted or experimentally active binders depends on the target and filter
thresholds. Full paired tables, hardware caveats, multi-GPU ladders, and Apple Silicon
data are in [benchmark methods and campaign data](performance_data/README.md).

## What's new in v2.3.0

Improvements over `v2.2.0` on NVIDIA GPUs (focused on faster everyday single-worker runs,
fewer variable-length compilation pauses, and larger complexes on 16–48 GB GPUs):

- **Faster out-of-the-box single-worker campaigns through overlapped relaxation and
  in-memory scoring (`+4.4%` to `+20.1%` end-to-end; up to `+25.7%` warm steady-state).**
  FreeBindCraft can now start designing the next binder candidate while finishing `tmol`
  structural relaxation and scoring for the previous one, reuses each relaxed structure in
  memory for interface scoring (still writing the requested PDBs while avoiding an
  intermediate reload), and relaxes up to 8 candidates per batch on 80+ GB GPUs. On the
  3-trajectory × 10-sequence Ubiquitin benchmark, foreground waiting time for validation
  and scoring dropped from `156.1` to `102.5 s` (**−34.3%**, lifting warm throughput from
  `48.2 → 60.5 /hr` and cutting total time **4.33×** vs. `v1.0.7`), and in-memory scoring
  matched standalone rescoring of the same relaxed structures within **≤ 0.01 REU**
  (**≤ 0.04 REU** after `Bio.PDB` re-alignment across 20 tested complexes).
- **Fewer compilation pauses across variable-length binder sweeps.** When exploring a
  binder length range (such as `65–150` residues on PD-L1) with 4-stage design on NVIDIA
  GPUs, FreeBindCraft automatically groups nearby lengths into shared padded shapes so
  AlphaFold2 compiles only a few times instead of recompiling for every new length, while
  still writing exact-length binder structures. In a separate 8-length PD-L1 ablation
  (`65–150` residues, padding off vs. auto), cold runtime shape misses dropped from **8
  to 3** (**−19.2%** AlphaFold2 design time, **−11.3%** total cold wall time,
  **122/122** padded-run PDBs verified exact length), with a **+2.8%** warm replay
  trade-off ([details](performance_data/README.md#improvements-in-v230)).
- **Larger target–binder complexes without chunking on 16–48 GB GPUs (`2.0–3.3×` vs.
  `v1.0.7`).** Recalibrated memory tiers raise single-worker (non-MPS) unchunked limits
  from **384 → 448 residues on 16 GB** (RTX A4000, **1.25×** faster step and **−1.35 GiB**
  peak memory at `448 aa`), **512 → 640 residues on 24 GB** (RTX 4090, **1.13×** faster
  and **−2.78 GiB** at `640 aa` vs. `v2.2.0`; **2.61×** faster and **−43%** memory at
  `512 aa` vs. stock `v1.0.7`, which OOMs at `617 aa`), and **768 → 960 residues on 48 GB**
  (L40S, **1.16×** faster and **−6.39 GiB** at `960 aa` vs. `v2.2.0`; **2.81×** faster and
  **−51%** memory at `617 aa` vs. stock `v1.0.7`, which OOMs at `768 aa`, with Flash
  chunking extending to **1,024 residues**)—while 96 GB RTX PRO 6000 runs **1,280
  residues** unchunked (**3.91×** faster and **−58%** memory at `768 aa` vs. stock
  `v1.0.7`). AlphaFold2 validation passes also ran **7.8–16.7% faster** on L40S
  (**0.9–17.0%** across four tested lengths on RTX PRO 6000; **4.3–17.0%** on 8-aligned
  lengths).

<a id="whats-new-in-v220"></a>
<details>
<summary>Previous release: What's new in v2.2.0</summary>

Improvements over `v2.1.0`:

- **1.07–1.24× faster single-worker campaigns (`1.12–1.27×` with opt-in `omm-cuda` trajectory relaxation).**
  Enabled `--trajectory-cache` by default with bounded memory eviction (`3.74 GiB` live /
  `4.93 GiB` peak JAX memory across a 20-trajectory soak), added background validation
  compilation (**17.1–21.5×** lower aggregate first-model complex validation time on
  variable-length PD-L1), consolidated AlphaFold2 validation graphs (`24/24` fresh-process
  cache hits), sped up ProteinMPNN sequence generation **4.9–6.7×**, turned off trajectory
  plots/animations by default (`--plots` / `--animations` opt-in), and cut 3-trajectory
  Ubiquitin wall time by **20.4%** (**+33.2%** warm throughput vs. `v2.1.0`).
- **Flagship NVIDIA MPS auto-packing.** Automatic per-GPU MPS detection unlocks
  `auto k=3` (`N ≤ 160`, **+77%** on RTX PRO 6000 / **+112%** on H200) and `auto k=2`
  (`161–224` residues, **+44.5%** / **+55.6%**) for default `tmol` on dedicated `≥ 70 GiB`
  Hopper/Blackwell GPUs ([NVIDIA CUDA MPS setup](docs/platforms.md#nvidia-cuda-mps)).
- **Opt-in GPU AMBER trajectory relaxation & multi-worker hardening.** Optional
  `--trajectory-relax-backend omm-cuda` runs **27–58×** faster GPU AMBER pre-MPNN
  trajectory relaxation (`70/70` exact clash concordance) while preserving default `tmol`
  MPNN scoring, and fixes a multi-worker AlphaFold2 parameter-loading race (`0/240`
  corrupted MPNN rows across 24 worker runs executed in 3-worker MPS waves on RTX PRO
  6000 and H200).

</details>

<details>
<summary>Previous release: What's new in v2.1.0</summary>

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

</details>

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
- [Release history and changelog](CHANGELOG.md)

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
