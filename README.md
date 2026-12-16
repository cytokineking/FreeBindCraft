# FreeBindCraft

<p align="center">
  <img src="free-bindcraft.png" alt="FreeBindCraft" width="100%" />
</p>

FreeBindCraft is an independent accelerated fork maintained by
[Ariax Bio, LLC](https://www.ariax.bio) and derived from Martin Pacesa’s
[BindCraft](https://github.com/martinpacesa/BindCraft). It runs protein binder design
on Linux NVIDIA GPUs and Apple Silicon with PyRosetta-free scoring (`tmol` and OpenMM),
ipSAE ranking, and accelerated AlphaFold2 kernels. For orthogonal post-AF2 validation,
it also supports opt-in [Mol-1](https://github.com/molence/Mol-1) co-folding and
pose-gated ranking (`--mol1`, `--rank-by mol1`) via Sergey Ovchinnikov’s native
C++/CUDA/Metal `cf-af3` ([`colabfold-cuda`](https://github.com/sokrypton/colabfold-cuda) /
[`colabfold-metal`](https://github.com/sokrypton/colabfold-metal)) with zero added
PyTorch dependency.

Compared to stock `v1.0.7`, FreeBindCraft runs up to **7.49× faster** on an RTX PRO 6000
(**5.69×** without MPS; **6.33× / 5.02×** normalized to our earlier workstation baseline)
with up to **58% lower peak memory**, scaling to **448–1,280 residues** across 16–96 GB
GPUs—and up to **2.76× faster** design steps on Apple Silicon (up to **617 residues** on a
128 GB M5 Max).
[Quick start](#quick-start) · [Mol-1 validation](docs/running.md#optional-mol-1-validation-and-ranking) · [Changelog](CHANGELOG.md) · [Hosted on Ariax Bio](https://www.ariax.bio/resources/faster-bindcraft-and-bindcraft2)

FreeBindCraft is source-available and free for academic research, internal commercial
use (including biotech and pharmaceutical drug discovery on your own hardware or private
cloud), and non-hosted contracted design work—with no Rosetta license needed and no
Ariax Bio claims or royalties on designed sequences, structures, or therapeutics.
Offering third-party hosted, API, or commercial platform execution requires a commercial
license ([license summary](#citations-and-license) · [full license](LICENSE)).

## Benchmarks

Fixed-workload throughput (`v1.0.7 → v2.6.0`) on an RTX PRO 6000 and live complex-size
limits across 16–96 GB NVIDIA GPUs:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="performance_data/figures/freebindcraft_hero_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="performance_data/figures/freebindcraft_hero_light.svg" />
  <img src="performance_data/figures/freebindcraft_hero_light.svg" width="100%" alt="Ubiquitin trajectory throughput rose from 14.2 to 106.7 trajectories per hour with 3 NVIDIA MPS workers on an RTX PRO 6000 (7.49x vs. v1.0.7, 6.33x bridged to our earlier v2.3.0 host; 81.1/hr non-MPS, 5.69x), while v2.6.0 sped up same-machine benchmarks by 2.7% to 26.9% over v2.3.0 and supports complexes up to 448, 640, 1,024 (960 unchunked), and 1,280 (unchunked) residues on 16, 24, 48, and 96 GB GPUs." />
</picture>

On one RTX PRO 6000, six Ubiquitin trajectories finish in **3 min 23 s** with three NVIDIA
MPS workers (`106.7 /hr`, **7.49×** faster than `v1.0.7`'s **25 min 16 s**) or **4 min 26 s**
without MPS (`81.1 /hr`, **5.69×**). Single-worker 10-sequence Ubiquitin campaigns run
**18.5–26.9% faster** than `v2.3.0` (`57.0 /hr`, `74.4 /hr` warm, **6.23×** vs. `v1.0.7`),
and 406-residue CA2 campaigns reach **4.68×**. Across 16, 24, 48, and 96 GB NVIDIA GPUs,
default memory settings support **448**, **640**, **1,024** (`960` unchunked), and **1,280**
residues respectively. Benchmarks disable acceptance filters (`no_filters.json`) to measure
fixed work per trajectory; full paired tables, host/driver notes, multi-GPU ladders, and
Apple Silicon data are in [benchmark methods and campaign data](performance_data/README.md).

## What's new in v2.6.0

Faster post-design candidate scoring, deeper overlapped `tmol` relaxation, and background
validation precompilation—speeding up single-worker Ubiquitin campaigns by **14.4–26.9%**
over `v2.3.0` and cutting the validation & scoring loop nearly in half (**1.96×**, `−49%`)
while preserving scoring parity and GPU memory limits:

- **6–13× faster CPU structure scoring and DSSP analysis.**
  Caches parsed PDB coordinates and `mkdssp` lookups and removes redundant garbage-collection
  pauses, cutting foreground candidate scoring by **84–92%** (`18.6 → 1.4 s` on `3×10`
  Ubiquitin, **13.0×** with `tmol`; shared code also benefits `pyrosetta` and `openmm`) while
  matching stock BioPython DSSP and RMSD filter thresholds.
- **Deeper overlapped `tmol` relaxation with automatic multi-candidate batching.**
  Queues more background `tmol` relaxations across trajectories and batches candidates
  together on `≥ 40–80 GiB` NVIDIA GPUs, cutting foreground `tmol` wait time by **36–43%**
  while preserving FIFO CSV output ordering, rescore energy parity, and clean `Ctrl-C`
  shutdown.
- **Background MPNN & monomer validation precompilation plus adaptive MPNN padding (`FREEBINDCRAFT_PAD_MPNN=auto`).**
  Precompiles ProteinMPNN and monomer AlphaFold2 validation in the background during design
  and automatically pads variable-length MPNN inputs to reduce recompiles—cutting
  ProteinMPNN time **13–54×** and monomer validation **1.7–5.4×** (`100%` warm cache hits)
  while lowering peak host RAM on Ubiquitin and PD-L1 campaigns.

<a id="whats-new-in-v250"></a>
<details>
<summary>Previous release: What's new in v2.5.0</summary>

Adaptive length padding across Apple Silicon Metal and peptide/multi-stage protocols, plus
simpler always-on resident runtimes with uniform length sampling:

- **Adaptive single-JIT length padding on Apple Silicon Metal and peptide / multi-stage protocols (`FREEBINDCRAFT_PAD_DESIGN=auto`).**
  Extends automatic padded design beyond CUDA `4stage` to Apple Silicon Metal and
  `3stage` (peptide), `2stage`, and `greedy` protocols. Automatically respects Metal's
  unchunked (`406` aa, or `1,024` aa on verified solo `≥ 128 GB` M5 NAX) and chunked
  (`384` aa) boundaries without inflating buckets past the target's configured max length,
  while writing saved structures with exact requested residue counts.
- **Always-on resident runtimes, uniform length sampling, and unconditional cross-trajectory `tmol` overlap.**
  Removes the obsolete length-block scheduler (`.trajectory-schedule*.json`, worker bin
  partitioning, and predictive eviction) in favor of always-on bounded-LRU design and
  validation runtimes with uniform per-trajectory binder length sampling and unconditional
  cross-trajectory `tmol` overlap across variable-length sweeps (legacy `--trajectory-cache`,
  `--attempts-per-length`, and `--accepted-per-length` flags are ignored with a
  brief note for script compatibility).
- **Metal & multi-slot cache hardening.** Fixes a Metal LayerNorm policy signature drift
  that caused validation/design cache misses after trajectory 1, keeps padded and exact
  entries resident together in multi-slot LRU caches when ranges straddle unpadded limits,
  and fixes a backend-hint mismatch in CUDA expanded-tier slot resolution.

</details>

<a id="whats-new-in-v240"></a>
<details>
<summary>Previous release: What's new in v2.4.0</summary>

Optional orthogonal structure validation and pose-gated ranking with
[Mol-1](https://github.com/molence/Mol-1) (core BindCraft behavior and benchmarks are
unchanged when `--mol1` is off):

- **Native C++/CUDA/Metal Mol-1 co-folding (`--mol1`, `--rank-by mol1`).** Runs
  `cf-af3 --model=mol1` from [`colabfold-cuda`](https://github.com/sokrypton/colabfold-cuda)
  (Linux `x86_64`/`aarch64`) or [`colabfold-metal`](https://github.com/sokrypton/colabfold-metal)
  (Apple Silicon) with zero PyTorch dependency, conditioning target chains on a normalized
  structural template plus one batched, cached target-only ColabFold MSA per campaign
  (`--mol1-no-msa` for offline runs; `--mol1-msa-server URL` for custom servers).
- **Pose-agreement gating and reversible 3-tier ranking.** Evaluates 5-sample mean
  symmetrized `Mol1_Interface_ipTM`, steric clashes, and target-aligned binder Cα RMSD
  against each accepted AF2 complex (`--mol1-max-rmsd 2.5` Å default) to disqualify
  shifted or off-target poses even when ipTM is high. Scores live in a separate
  `Mol1/mol1_scores.csv` ledger so `Accepted/` stays untouched and
  `--finalize-only --rank-by i_pTM|ipSAE|mol1` can switch rankings or re-gate RMSD
  cutoffs strictly offline.
- **Inline scoring, post-worker catch-up, and standalone rescoring.** Scores designs
  immediately after acceptance when GPU/unified memory headroom allows, and guarantees
  post-worker catch-up across remaining accepted designs once design workers exit (with
  dynamic multi-GPU scheduling). Completed or interrupted runs can be rescored anytime
  with `extras/rescore_accepted_with_mol1.py` (including `--top N`).

```bash
bash extras/install_colabfold_af3.sh                # one-time build of cf-af3 + Mol-1 weights
python bindcraft.py -s settings_target/my_target.json --mol1
python3 extras/rescore_accepted_with_mol1.py runs/my_run --settings settings_target/my_target.json --top 20
```

</details>

<a id="whats-new-in-v230"></a>
<details>
<summary>Previous release: What's new in v2.3.0</summary>

Improvements over `v2.2.0` on NVIDIA GPUs (focused on faster everyday single-worker runs,
fewer variable-length compilation pauses, and larger complexes on 16–48 GB GPUs):

- **Faster single-worker campaigns through overlapped relaxation and in-memory scoring (`+4.4%` to `+20.1%` end-to-end; up to `+25.7%` warm).**
  Overlaps `tmol` relaxation/scoring across trajectories, reuses relaxed structures in
  memory for interface scoring (matching standalone rescoring within **≤ 0.01 REU**), and
  relaxes up to 8 candidates per batch on 80+ GB GPUs.
- **Fewer compilation pauses across variable-length binder sweeps.** Automatically groups
  nearby binder lengths into shared padded shapes on CUDA 4-stage design while writing
  exact-length structures (cutting cold shape misses from **8 to 3** on an 8-length PD-L1
  ablation; [details](performance_data/README.md#improvements-in-v230)).
- **Larger unchunked complexes on 16–48 GB GPUs (`2.0–3.3×` vs. `v1.0.7`).** Raised
  single-worker unchunked limits to **448 aa on 16 GB**, **640 aa on 24 GB**, **960 aa on
  48 GB** (**1,024** chunked), and **1,280 aa on 96 GB**, alongside **7.8–16.7%** faster
  AF2 validation passes on L40S (**0.9–17.0%** on RTX PRO 6000).

</details>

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

For NVIDIA Docker, build with `docker build -t freebindcraft:gpu .`, then run `python docker_cli.py` (Docker images do not pre-bundle optional `cf-af3`; run Mol-1 natively or bind-mount `cf-af3` and its weights cache).
On a cluster, submit `sbatch bindcraft.slurm --settings settings_target/ubiquitin_apple_small.json --advanced settings_advanced/apple_silicon_ubiquitin_small.json --backend tmol`.
Managed cloud runs are also available on [Ariax Bio](https://www.ariax.bio/resources/faster-bindcraft-and-bindcraft2) ([project setup docs](https://www.ariax.bio/docs/bindcraft-project-setup)).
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
(*Nature*, 2025), and Dunbrack for ipSAE ranking. When using optional Mol-1 co-folding
validation (`--mol1`, `--rank-by mol1`), also cite the Molence Research Team for Mol-1
(*Mol-1: Open Frontier Biomolecular Intelligence*, 2026) and acknowledge Sergey
Ovchinnikov’s `colabfold-cuda` / `colabfold-metal` (which also provides the vendored
`omm/relax` CUDA relaxation engine).
[BindCraft paper](https://www.nature.com/articles/s41586-025-09429-6) · [ipSAE preprint](https://www.biorxiv.org/content/10.1101/2025.02.10.637595v1) · [Mol-1 repo](https://github.com/molence/Mol-1) · [Mol-1 report](https://arxiv.org/abs/2612.08103) · [colabfold-cuda](https://github.com/sokrypton/colabfold-cuda) · [colabfold-metal](https://github.com/sokrypton/colabfold-metal)

FreeBindCraft is an independent fork maintained by Ariax Bio, LLC ([project overview](https://www.ariax.bio/resources/freebindcraft-open-source-unleashed); not affiliated with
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
