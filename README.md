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

Compared to stock `v1.0.7` on the same RTX PRO 6000, FreeBindCraft delivers up to
**10× projected productive-hit throughput** (**7.22×** measured same-host engine speedup
with GPU-accelerated OpenMM `FASPR + omm-cuda` and 3 MPS workers—**6.00×** without MPS,
**5.89×** with `--backend tmol`—combined with empirical early exit for **7.6–9.0×** in
default `safe` and **8.1–10.4×** in `balanced` across miniprotein and peptide campaigns,
noting OpenMM's five placeholder filter constants). Early exit also lifts **elite
(`i_pTM ≥ 0.80`) hits per GPU-hour** by **+6–25%** (`safe`) to **+15–42%** (`balanced`),
while memory optimizations cut peak GPU memory up to **58%** and scale to
**448–1,280 residues** across 16–96 GB GPUs. On Apple Silicon, design steps run up to
**2.76× faster** (up to **617 residues** on a 128 GB M5 Max).
[Quick start](#quick-start) · [Early exit](docs/early_exit.md) · [Mol-1 validation](docs/running.md#optional-mol-1-validation-and-ranking) · [Changelog](CHANGELOG.md) · [Hosted on Ariax Bio](https://www.ariax.bio/resources/faster-bindcraft-and-bindcraft2)

FreeBindCraft is source-available and free for academic research, internal commercial
use (including biotech and pharmaceutical drug discovery on your own hardware or private
cloud), and non-hosted contracted design work—with no Rosetta license needed and no
Ariax Bio claims or royalties on designed sequences, structures, or therapeutics.
Offering third-party hosted, API, or commercial platform execution requires a commercial
license ([license summary](#citations-and-license) · [full license](LICENSE)).

## Benchmarks

Fixed-workload throughput (same-host `v1.0.7 → v2.7.0` and `v1.0.7 → v2.6.0` `tmol` progression) on an RTX PRO 6000 and live complex-size limits across 16–96 GB NVIDIA GPUs:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="performance_data/figures/freebindcraft_hero_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="performance_data/figures/freebindcraft_hero_light.svg" />
  <img src="performance_data/figures/freebindcraft_hero_light.svg" width="100%" alt="Up to 10x projected binder throughput on an RTX PRO 6000: same-host Ubiquitin 6x4 engine throughput rose from 15.3 trajectories per hour in v1.0.7 to 90.2/hr with v2.7.0 tmol (5.89x; 69.7/hr non-MPS) and 110.6/hr with v2.7.0 openmm FASPR plus omm-cuda (7.22x; 91.9/hr non-MPS, +22.6% over tmol with MPS and +31.7% without MPS), projecting to 7.6-9.0x (safe) and 8.1-10.4x (balanced) when combined with empirical early exit, alongside v1.0.7 to v2.6.0 single-worker tmol progression and complex-size scaling up to 448, 640, 1,024 (960 unchunked), and 1,280 (unchunked) residues on 16, 24, 48, and 96 GB GPUs." />
</picture>

- **Same-host per-trajectory speed (`7.22×` measured, `v1.0.7 → v2.7.0`):** On the exact
  same RTX PRO 6000 (filter-disabled Ubiquitin `6×4`, replicated ABBA), six trajectories
  drop from **23 min 30 s** (`15.3 /hr`, `v1.0.7` `w=1`) to **3 min 15 s** (**`110.6 /hr`**,
  **`7.22×`**) with `--backend openmm` (`FASPR + omm-cuda`, `--workers-per-gpu 3` under
  MPS; `auto` picks `w=2` at **`106.2 /hr`** / **`6.93×`**) and **4 min 00 s**
  (**`90.2 /hr`**, **`5.89×`**) with `--backend tmol` (`auto` `w=3` under MPS). Without
  MPS (`w=2`), `openmm` reaches **`91.9 /hr`** (**`6.00×`**, **`+31.7%`** over `tmol`'s
  `69.7 /hr`, even outpacing `tmol` with MPS; note OpenMM's five placeholder filter
  constants). Single-worker `tmol` campaigns reach **6.23×** on Ubiquitin (`3×10`,
  `74.4 /hr` warm) and **4.68×** on 406-residue CA2.
- **Filtered campaigns with early exit (`7.6–10.4×` projected vs. `v1.0.7`):** Across
  149,995 historical filtered trajectories, empirical early exit adds another
  **+5.2–24.7%** (`safe`, default) to **+12.5–43.4%** (`balanced`) productive trajectories
  per GPU-hour—projecting **`7.6–9.0×`** (`safe`) and **`8.1–10.4×`** (`balanced`)
  combined productive-hit throughput over `v1.0.7` (`6.2–7.3×` / `6.6–8.4×` with `tmol`)
  across miniproteins and peptides, while lifting **elite (`i_pTM ≥ 0.80`) hits per
  GPU-hour** by **+6.0–24.7%** (`safe`) to **+14.6–41.8%** (`balanced`).
- **Complex size limits:** Default memory settings support **448**, **640**, **1,024**
  (`960` unchunked), and **1,280** residues across 16, 24, 48, and 96 GB NVIDIA GPUs.

Full paired tables, campaign-level early-exit replay, parallel PyRosetta results, multi-GPU
ladders, and Apple Silicon numbers are in
[benchmark methods and campaign data](performance_data/README.md).

## What's new in v2.7.0

- **Empirical trajectory early exit (`--early-exit safe`, now default).**
  Calibrated on 149,995 historical filtered trajectories (`640` campaigns) and validated
  across 3,562 prospective trajectories, `safe` checks trajectories at Step 75 (protecting
  β-sheet-flagged 4-stage runs) to stop **30–40%** of trajectories early while keeping
  **> 99%** of productive trajectories, **0 / 507** wiped campaigns, and the **#1 `i_pTM`
  hit in every campaign** (`507/507`). On miniproteins, pruned trajectories score
  **−0.060** lower `i_pTM` within the same campaign, lifting **elite (`i_pTM ≥ 0.80`) hits
  per GPU-hour** by **+6.0%** in `safe` and **+14.6%** in `--early-exit balanced` (5
  checkpoints, stopping **40–46%** of trajectories while keeping **96.5–97.5%** of
  productive ones); on peptides, reinvesting saved GPU time yields **+24.7%** (`safe`) to
  **+41.8%** (`balanced`) more elite hits per GPU-hour. Guardrails automatically step down
  or disable pruning on flexible, 4-stage interface-redesign, β-sheet, peptide-MPNN, and
  filterless presets; pass `--early-exit shadow` to audit or `--early-exit off` for stock
  behavior ([methodology, calibration figures, and guardrails](docs/early_exit.md)).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="performance_data/figures/freebindcraft_v27_early_exit_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="performance_data/figures/freebindcraft_v27_early_exit_light.svg" />
  <img src="performance_data/figures/freebindcraft_v27_early_exit_light.svg" width="100%" alt="Empirical trajectory early-exit summary: Panel A shows strict 5-fold cross-validation across 149,995 historical filtered trajectories (507 productive campaigns), where safe keeps 99.2% of miniprotein and 99.6% of peptide productive trajectories with 0/507 wiped and 100% of campaign #1 hits for +5.2% and +24.7% projected throughput (+6.0% elite i_pTM >= 0.80 hits on miniproteins), while balanced keeps 96.5% and 97.5% for +12.5% and +43.4% projected throughput. Panel B summarizes prospective validation across 298 five-target live shadow trajectories (25/25 safe, 24/25 balanced) and the 3,264-trajectory Wave 1 ten-target sweep." />
</picture>
- **Parallel PyRosetta relaxation & scoring (`--pyrosetta-workers auto`).**
  On Linux, `--backend pyrosetta` now runs FastRelax and InterfaceAnalyzer across a parallel
  CPU worker pool sized automatically to available cores and RAM while preserving stock
  ProteinMPNN selection order. On 20 identical PD-L1 structures (RTX PRO 6000), wall time
  dropped **8.9×** (`253.8 → 28.6 s` at 14 workers, ahead of `tmol`'s `33.3 s`), and a
  20-attempt filtered PD-L1 campaign on L40S sped up **2.25×** (`99.3 → 44.2 min`). Pass
  `--pyrosetta-workers 0` to run sequentially.
- **Per-backbone Mol-1 selection (`--mol1`) & full-pool MPNN screening (`--screen-all-mpnn`).**
  - **With `--mol1`:** Full-pool screening defaults on for filtered campaigns—every
    AF2-passing ProteinMPNN variant on a backbone is relaxed, filtered, and evaluated in one
    post-worker `cf-af3 --model=mol1 --batch` pass (`~3.1 s/design` on RTX PRO 6000) to keep
    the top `max_mpnn_sequences` (default `2`) pose-consistent (`≤ 2.5 Å`, clash-free)
    winners. Across 10 multi-passer backbones (PD-L1, IL-13, IL-7Rα), this lifted Mol-1
    pose-consistent selections from **9/20** (stock order) and **6/20** (AF2 `i_pTM`) to
    **15/20** (**14/20** strong). Pass `--no-screen-all-mpnn` to validate only stock kept
    designs.
  - **Without `--mol1` (`--screen-all-mpnn`, opt-in):** Screens all ProteinMPNN variants with
    AF2 (`~0.32 s` per extra AF2 screen on RTX PRO 6000) and relaxes in descending `--rank-by`
    order (`i_pTM` or `ipSAE`) until `max_mpnn_sequences` pass filters. In a 20-attempt PD-L1
    study, wall time changed by **−3.5%** on `openmm` and **+4.6%** on `tmol` while lifting
    accepted AF2 `i_pTM` (`+0.04–0.05`) and `ipSAE` (`+0.05–0.08`). Note: prioritizing AF2
    `i_pTM` alone improves AF2 metrics without improving cross-model Mol-1 pose agreement; use
    `--mol1` when selecting for orthogonal agreement
    ([selection trade-offs](docs/running.md#interpret-the-filters-and-rank) ·
    [MPNN/Mol-1 benchmarks](performance_data/README.md#full-pool-mpnn-screening---screen-all-mpnn-and-per-backbone-mol-1-selection)).
- **GPU Amber99SB + FASPR default for OpenMM (`--backend openmm`).**
  On supported Linux NVIDIA GPUs, `--backend openmm` now runs mandatory `FASPR` side-chain
  repacking + native CUDA Amber99SB minimization (`omm-cuda`), cutting 20-structure PD-L1
  relaxation **47.4×** (`211.1 → 4.5 s`; **30.0×** total at `7.1 s`) with `0.00` interchain
  clashes and matching shape complementarity (`0.485` vs. `0.486` legacy). On same-host
  replicated Ubiquitin `6×4` benchmarks (RTX PRO 6000), it runs **+22.6% faster** than
  `tmol` under MPS (`110.6` vs. `90.2 /hr`, **7.22×** vs. `v1.0.7`) and **+31.7% faster**
  without MPS (`91.9` vs. `69.7 /hr`, **6.00×** vs. `v1.0.7`; note OpenMM's five placeholder
  filter constants). Pass `--relax-backend legacy` for legacy `ff14SB + OBC2 + FASPR`
  ([v2.7.0 benchmarks](performance_data/README.md#improvements-in-v270)).

<a id="whats-new-in-v260"></a>
<details>
<summary>Previous release: What's new in v2.6.0</summary>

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

</details>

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
| `pyrosetta` | Rosetta FastRelax and InterfaceAnalyzer (parallel CPU pool by default on Linux) | Includes PackStat and Rosetta energy terms. |
| `openmm` | Mandatory `FASPR` side-chain repacking + GPU Amber99SB (`omm-cuda`) relaxation on Linux NVIDIA GPUs (or legacy `ff14SB + OBC2 + FASPR` via `--relax-backend legacy`) and geometric scoring | Five fixed energy/H-bond placeholders can bypass the intended physical filters. Thresholds evaluate the constants. |

## Documentation

- [Run and resume a campaign](docs/running.md)
- [Empirical trajectory early exit](docs/early_exit.md)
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
