# FreeBindCraft

[![License: AriaxBio-SAL-1.2](https://img.shields.io/badge/License-LicenseRef--AriaxBio--SAL--1.2-blue.svg)](LICENSE)

<p align="center">
  <img src="free-bindcraft.png" alt="FreeBindCraft" width="100%" />
</p>

FreeBindCraft is an independent accelerated fork maintained by
[Ariax Bio, LLC](https://www.ariax.bio) and derived from Martin Pacesa’s
[BindCraft](https://github.com/martinpacesa/BindCraft). It runs protein binder design
across **Linux NVIDIA GPUs (Ampere → Blackwell)**, **Google Cloud TPUs (`v5e` / `v6e` /
`v5p`)**, and **Apple Silicon (`MetalJAX`)** with PyRosetta-free scoring
(`tmol` and OpenMM), ipSAE ranking, and hardware-specialized AlphaFold2 kernels powered by
[`ariax-formers`](https://github.com/cytokineking/ariax-formers). For
orthogonal post-AF2 validation, it also supports opt-in
[Mol-1](https://github.com/molence/Mol-1) co-folding and epitope-aligned interface pose
gating (`--mol1`, `--rank-by mol1`) via Sergey Ovchinnikov’s native C++/CUDA/Metal
`cf-af3` ([`colabfold-cuda`](https://github.com/sokrypton/colabfold-cuda) /
[`colabfold-metal`](https://github.com/sokrypton/colabfold-metal)) and a vendored
JAX/Pallas TPU backend (`mol1_tpu`), with zero added PyTorch dependency.

Compared to FreeBindCraft `v1.0.7` (stock AF2 kernels, legacy OpenMM) on the same RTX PRO
6000, FreeBindCraft `v3.0.0` delivers up to **20–27× projected productive-hit throughput**
(**18.95×** measured same-host equal-work speedup at **`285.7 /hr`** with `--backend openmm`
and explicit `--workers-per-gpu 3` under MPS—**14.38×** / **`216.9 /hr`** with full Rosetta
`beta_nov16` `--backend tmol` energies and `--workers-per-gpu auto`—and **17.12×** on H100 SXM
at **`268.9 /hr`**, combined with empirical early exit for **19.9–23.6×** in default `safe`
and **21.3–27.2×** in `balanced`, projecting 4-stage engine speedup with 4-stage miniprotein
through 3-stage peptide early-exit replay, and noting OpenMM's five placeholder filter
constants). It extends FreeBindCraft far beyond datacenter NVIDIA GPUs to **Google Cloud
TPUs** and **Apple Silicon Macs**—platforms FreeBindCraft `v1.0.7` could not run at all—so
even an **Apple M5 Max laptop (`36.3 /hr` small `seed=1`, `20.2 /hr` PD-L1, `7.1 /hr` 406-aa
enzyme with `MetalJAX 0.11.9+fbc8`) runs 2.2–2.3× faster than an enterprise
H100 running FreeBindCraft `v1.0.7`**. At the same time, memory reductions of up to **70%**
unlock **4× larger protein complexes** (**up to 1,536 residues** on 80–96 GB GPUs, **1,280** on
Cloud TPU `v5p` and 128 GB Apple M5 Max, **1,024** on 48 GB L40S and TPU `v6e`, and **768** on
24 GB RTX 4090)—powered by [`ariax-formers`](https://github.com/cytokineking/ariax-formers)
while staying **numerically faithful to stock upstream AlphaFold2** (unmodified DeepMind
weights, exact `BF16 → FP32` tensor cores with zero FP8/INT8 quantization,
`ΔpLDDT = 0.00001–0.00051` vs. stock JAX on complex validation, and one-flag verification via
`--no-fast-kernels`).
[Quick start](#quick-start) · [Fleet benchmarks](#benchmarks) · [Numerical parity](#numerically-faithful-to-stock-upstream-alphafold2) · [AriaxFormers](https://github.com/cytokineking/ariax-formers) · [Cloud TPU](docs/platforms.md#google-cloud-tpu) · [Early exit](docs/early_exit.md) · [Mol-1 validation](docs/running.md#optional-mol-1-validation-and-ranking) · [Changelog](CHANGELOG.md) · [Hosted on Ariax Bio](https://www.ariax.bio/resources/faster-bindcraft-and-bindcraft2)

FreeBindCraft is source-available and free for academic research, internal commercial
use (including biotech and pharmaceutical drug discovery on your own hardware or private
cloud), and non-hosted contracted design work—with no Rosetta license needed and no
Ariax Bio claims or royalties on designed sequences, structures, or therapeutics.
Offering third-party hosted, API, or commercial platform execution requires a commercial
license ([license summary](#citations-and-license) · [full license](LICENSE)).

## Benchmarks

Measured strictly equal-work throughput (`mpnn_rows == 4 × attempts`, `--early-exit off`,
empty disk cache) tracking the progression from FreeBindCraft `v1.0.7` (stock AF2 kernels,
legacy OpenMM) → `v2.8.0` → `v3.0.0` across **7 NVIDIA GPUs**, **5 Google Cloud TPU
configurations**, and **Apple M5 Max** (`⊘` marks hardware `v1.0.7` could not run), alongside
maximum complex sizes unlocked and same-host numerical parity against stock upstream AlphaFold2:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="performance_data/figures/freebindcraft_hero_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="performance_data/figures/freebindcraft_hero_light.svg" />
  <img src="performance_data/figures/freebindcraft_hero_light.svg" width="100%" alt="FreeBindCraft v3.0.0 hero summary: Panel A compares FreeBindCraft v1.0.7 (or unsupported symbol on TPU and Apple Silicon) to v2.8.0 to v3.0.0 across all 13 tested hardware platforms, showing up to 19.0x speedup on RTX PRO 6000 (285.7/h) and 17.1x on H100 SXM (268.9/h) and proving every v3.0.0 platform including an Apple M5 Max laptop (36.3/h, 2.3x) beats an enterprise H100 on FreeBindCraft v1.0.7 (15.7/h); Panel B shows unchunked complex size unlocks from v1.0.7 384 aa up to 1,536 aa (4.0x) on 80-96 GB GPUs and 1,280 aa verified unchunked on Apple M5 Max; Panel C summarizes numerical parity against stock upstream AlphaFold2 across CUDA, Cloud TPU, and Apple Silicon." />
</picture>

- **Every device in `v3.0.0` beats an enterprise H100 on FreeBindCraft `v1.0.7`:** FreeBindCraft
  `v1.0.7` (stock AF2 kernels, legacy OpenMM) delivered **`15.7 /hr`** on Ubiquitin (`146 aa`)
  and **`3.3 /hr`** on CA2 (`406 aa`) on an 80 GB H100 SXM—and could not run on Cloud TPUs or
  Apple Silicon (`⊘`). With `v3.0.0`, an **Apple M5 Max laptop** (`MetalJAX 0.11.9+fbc8`)
  reaches **`36.3 /hr`** (`seed=1`, `2.3×` `v1.0.7` H100, ahead of a 16 GB
  RTX A4000 running `tmol` at `33.0 /hr`) and **`7.1 /hr`** on 406-aa CA2 (`2.2×` `v1.0.7`
  H100), a **16 GB RTX A4000** reaches **`43.5* /hr`** (`33.0 /hr` `tmol`, `2.8×` `v1.0.7`
  H100), a **24 GB RTX 4090** reaches **`153.1* /hr`** (`90.7 /hr` `tmol`, `9.7×` `v1.0.7`
  H100), and **4-chip Cloud TPUs** reach **`76.2 /hr`** small and **`31.0 /hr`** on 406-aa CA2
  (`9.5×` `v1.0.7` H100 on `v5p-8`; `28.3 /hr` / `8.7×` on `v6e-4`).
- **Up to `18.95×` faster on flagship GPUs (`1.39–2.41×` over `v2.8.0`):** On the exact
  same physical hosts, RTX PRO 6000 climbs from **`15.1 /hr`** (`v1.0.7`) → **`150.4 /hr`**
  (same-host `v2.8.0` legacy re-run) → **`285.7* /hr`** (`v3.0.0` with explicit
  `--workers-per-gpu 3`, **`18.95×`**; **`216.9 /hr`** / **`14.38×`** with full Rosetta
  `beta_nov16` `tmol` under `--workers-per-gpu auto`, and **`44.0* / 34.6 /hr`** on 406-aa
  CA2). H100 SXM climbs from **`15.7 /hr`** → **`135.3 /hr`** (same-host `v2.8.0` legacy) →
  **`268.9* /hr`** (**`17.12×`**; **`43.6* / 32.2 /hr`** on 406-aa CA2, **`13.39×`** vs.
  `v1.0.7`). Every NVIDIA GPU tier from 16 GB Ampere to 96 GB Blackwell speeds up
  **`1.39–2.41×`** over `v2.8.0` alone.
- **Design binders for `4×` larger protein complexes (`512 → 1,536 residues`):** FreeBindCraft
  `v1.0.7` hits a `384 aa` fast-path cliff and runs out of memory above `617–768 aa` on
  24–48 GB cards. `v3.0.0` cuts peak GPU memory up to **`70%`** (`80.0 → 24.4 GiB` on
  PD-L1) and unlocks unchunked design up to **`512 aa`** (16 GB RTX A4000), **`768 aa`**
  (24 GB RTX 4090 / 32 GB RTX 5090), **`1,024 aa`** (48 GB L40S and Cloud TPU `v6e`),
  **`1,280 aa`** (Cloud TPU `v5p` and **128 GB Apple M5 Max** verified with `0` swap), and
  **`1,536 aa`** (80–96 GB H100 SXM, A100 PCIe, and RTX PRO 6000)—running `1.5–2.9×` faster
  per design step across every length.
- **Filtered production campaigns with early exit (`20–27×` projected vs. `v1.0.7`):**
  Combining RTX PRO 6000's **`18.95×`** equal-work 4-stage engine speedup (`14.38×` with
  `tmol`) with empirical early exit (`+5.2–24.7%` default `safe`, `+12.5–43.4%` `balanced`,
  4-stage miniprotein through 3-stage peptide 5-fold CV replay retaining **`>99%`** of
  productive trajectories and **`507/507`** #1 campaign hits) projects **`19.9–23.6×`**
  (`safe`) and **`21.3–27.2×`** (`balanced`) productive-hit throughput (`15.1–17.9×` /
  `16.2–20.6×` with `tmol`).

<details>
<summary>Full all-version fleet charts (Ubiquitin 146 aa &amp; CA2 406 aa), v3.0.0 vs. v2.8.0 scaling &amp; raw CSV</summary>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="performance_data/figures/freebindcraft_fleet_throughput_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="performance_data/figures/freebindcraft_fleet_throughput_light.svg" />
  <img src="performance_data/figures/freebindcraft_fleet_throughput_light.svg" width="100%" alt="Full FreeBindCraft fleet throughput across v1.0.7 (or unsupported symbol on Cloud TPU and Apple Silicon), v2.8.0, and v3.0.0 for both Ubiquitin 146 aa and CA2 406 aa across all 13 tested hardware configurations, showing every v3.0.0 device exceeding stock H100 v1.0.7 on both targets." />
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="performance_data/figures/freebindcraft_v30_ariax_speedup_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="performance_data/figures/freebindcraft_v30_ariax_speedup_light.svg" />
  <img src="performance_data/figures/freebindcraft_v30_ariax_speedup_light.svg" width="100%" alt="Same-host FreeBindCraft v3.0.0 vs. v2.8.0 speedups across all 7 NVIDIA GPUs (1.39x to 1.68x on U146 tmol, 1.55x to 2.41x on C406 openmm*, up to -61% U146 VRAM), Apple M5 Max (1.19x U146, 1.49x P218, 1.53x C406), and Cloud TPUs v5p-8, v6e-4, v6e-1, and v5e-1 (1.10x to 1.14x end-to-end C406, 1.52x to 1.62x AF2), plus unchunked design scaling up to 1,536 aa on RTX PRO 6000 and 1,280 aa on Apple M5 Max." />
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="performance_data/figures/freebindcraft_v107_speedup_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="performance_data/figures/freebindcraft_v107_speedup_light.svg" />
  <img src="performance_data/figures/freebindcraft_v107_speedup_light.svg" width="100%" alt="FreeBindCraft v3.0.0 same-SKU NVIDIA speedups versus v1.0.7 on Ubiquitin 146 aa (3.58x to 18.95x) and CA2 406 aa (6.40x to 13.39x), plus Cloud TPU and Apple M5 Max cross-hardware index versus RTX PRO 6000 v1.0.7 and v3.0.0 vs. v2.8.0 C406 speedups (+9.6% to +53.2%)." />
</picture>

[Download raw v3.0.0 equal-work fleet CSV (`119` measured arms)](performance_data/figures/fleet_throughput_v30.csv) · [Full tables, ceiling probes &amp; parity audit](performance_data/README.md#improvements-in-v300)

</details>

Full paired tables, complex-size ceilings across all 7 NVIDIA GPUs, Cloud TPU and Apple
Silicon tables, deterministic parity audits, early-exit replay, and parallel PyRosetta
results are in [benchmark methods and campaign data](performance_data/README.md).

## What's new in v3.0.0

- **Nearly 2× faster than `v2.8.0` and up to 19× faster than FreeBindCraft `v1.0.7`—out of the box.**
  Replacing legacy attention and trunk bottlenecks with our standalone
  [`ariax-formers`](https://github.com/cytokineking/ariax-formers) engine speeds up real binder
  campaigns **`1.39–2.41×`** over `v2.8.0` across every supported NVIDIA GPU (RTX A4000, A100,
  RTX 4090, L40S, H100, RTX 5090, and RTX PRO 6000). A 406-residue enzyme target now runs at
  **`44 /hr`** on RTX PRO 6000 and H100 (`24 /hr` on an RTX 4090, `36 /hr` on an RTX 5090),
  while small targets reach **`286 /hr`** (`217 /hr` with full Rosetta `beta_nov16` `tmol`
  energies)—turning overnight runs into coffee-break iterations.
- **4× larger target complexes (`up to 1,536 residues`) and up to 70% lower GPU memory.**
  Rebuilt activation memory management cuts peak campaign VRAM by up to **70%** (`80.0 → 24.4 GiB`
  on PD-L1) and raises unchunked complex limits across every GPU class: **`768 aa`** on a
  24 GB RTX 4090 (up from `640`), **`1,024 aa`** on a 48 GB L40S (up from `768`), and
  **`1,536 aa`** on 80–96 GB H100, A100, and RTX PRO 6000 (up from `1,024–1,280`)—all with
  zero out-of-memory failures and `1.5–2.9×` faster steps at every residue count.
- **Major speedups on Apple Silicon Macs (`+19–53%` over `v2.8.0`, verified `1,280 aa` unchunked) and all three Cloud TPU generations (`+10–14%` end-to-end `C406`, `1.5–1.6×` faster AF2).**
  On a 128 GB Apple M5 Max with bundled **`MetalJAX 0.11.9+fbc8`** (`caps=0xdffffbff`) and
  [`ariax-formers`](https://github.com/cytokineking/ariax-formers), full campaigns
  speed up **`1.19×`** on Ubiquitin (`30.6 → 36.3 /hr`, paired `seed=1`, **`2.3×` `v1.0.7`
  H100**), **`1.49×`** on PD-L1 (`13.5 → 20.2 /hr`), and **`1.53×`** on 406-aa CA2
  (`4.7 → 7.1 /hr`, **`2.2×` `v1.0.7` H100**), while unchunked design scales up to **`1,280
  residues`** (`1.45–1.81×` faster per step, `0` swap pageouts; existing `0.11.9+fbc7` installs
  automatically stay on the `v2.8.0` path with `0.0%` regression). Across Google Cloud TPUs
  (`v5e`, `v5p`, and `v6e` all enabled automatically with no startup compile blowup), 406-aa
  campaigns speed up **`+9.6%` to `+14.4%`** end-to-end (**`1.52–1.62×`** faster AlphaFold2),
  lifting 4-chip `v5p-8` to **`76.2 /hr`** small and **`31.0 /hr`** on CA2 (**`9.5×`** `v1.0.7`
  H100) and `v6e-4` to **`75.7 /hr`** / **`28.3 /hr`** (**`8.7×`** `v1.0.7` H100; note
  single-chip `U146` is `−1.9%` to `−3.4%` cold-compile dominated while `P218` and `C406` gain
  `+2.8%` to `+14.4%`).
- **Numerically faithful to stock upstream AlphaFold2 with one-flag verification.**
  See the verification summary below—every acceleration runs the unmodified model weights and
  4-stage optimization schedule, with one-flag rollback (`--no-fast-kernels`, `--kernel-backend
  legacy`, `--early-exit off`, `--backend pyrosetta`) to audit parity on any target
  ([CLI options](docs/reference.md#campaign-cli) · [platform guide](docs/platforms.md)).

### Numerically faithful to stock upstream AlphaFold2

FreeBindCraft's speedups come from **hardware-specialized exact-math kernels** in
[`ariax-formers`](https://github.com/cytokineking/ariax-formers), never from
quantized weights, distilled surrogate networks, or skipped recycles:

- **Unmodified AlphaFold2 weights and precision:** Runs the exact DeepMind AF2-multimer and
  AF2-ptm weights and the exact 4-stage BindCraft hallucination schedule in `BF16 × BF16 → FP32`
  tensor-core accumulation with FP32 LayerNorm, FP32 online softmax, and IEEE-FP32
  StructureModule/IPA—**zero FP8/INT8 quantization**.
- **Verified against stock upstream JAX on the same GPU:** On RTX PRO 6000, 3-helix PD-L1
  complex AF2 validation matches stock upstream JAX (`--no-fast-kernels`) to **`ΔpLDDT = 0.00001`**
  and **`Δi_pTM = 0.00003`** (`r=0`), and **`ΔpLDDT = 0.00051` / `Δi_pTM = 0.00029`** across 3
  recycles (**3.4× closer `i_pTM`** than `v2.8.0`'s `0.00099`; `v2.8.0` `ΔpLDDT = 0.00030`).
  End-to-end design gradients match at **`cos = 0.924–0.950`** across CUDA, Cloud TPU, and
  Apple Silicon Metal, with **`0.00000`** padded-tail gradient leakage and **`0.00000`**
  graph-patch drift (`C406 ΔpLDDT = 0.00009–0.00018` across Cloud TPU `v5p`/`v6e`/`v5e`;
  Apple Silicon Metal `model_2 ΔpLDDT = 0.00011`, `Δloss = 0.00098`, and `19/19` live Metal
  tests passing).
- **Full Rosetta physics & instant auditability:** Default PyRosetta-free `--backend tmol`
  evaluates the **Rosetta `beta_nov16` energy function** (`< 0.01 REU` in-memory vs. standalone
  `tmol` rescore; `0.12–3.66 REU` `|ΔdG|` vs. PyRosetta; bit-exact DSSP; `16/16` exact MPNN
  sequence parity). Labs with a Rosetta license can pass `--backend pyrosetta` to keep 100%
  stock PyRosetta scoring while keeping every AF2 speedup (plus `8.9×` parallel PyRosetta
  relaxation), and any run can be compared directly against stock upstream JAX with
  `--no-fast-kernels --early-exit off`
  ([full parity ledger](performance_data/README.md#deterministic-parity-filtered-pd-l1-smoke-and-cross-platform-equivalence-checks)).

<a id="whats-new-in-v280"></a>
<details>
<summary>Previous release: What's new in v2.8.0</summary>

- **Multi-architecture NVIDIA CUDA kernel stack (`Ampere` / `Ada` / `Hopper` / `Blackwell`).**
  Adds BF16 Evoformer/ExtraMSA weight casting (`functions/af2_weights_bf16.py`), custom
  Triton/Pallas fused LayerNorm and Mode-A `PairTransition` kernels
  (`functions/af2_kernels_pallas.py`), Hopper SM90 WGMMA `TriangleAttention`
  (`functions/cuda_triattn_sm90.py`, unlocking **1,280-residue** design on 80 GB H100 via
  `chunk_b=256`), in-process `jax.vmap` batched validation (`functions/cuda_batched_val.py`),
  and non-blocking `cuda_async` memory pooling (`functions/cuda_mempool.py`). Lifts same-host
  RTX PRO 6000 MPS throughput **`+13.7%`** over `v2.7.0` (`125.8 → 143.0 /hr`, **`9.48×`**
  vs. `v1.0.7`) and H100 SXM **`+5.4%`** (`130.1 → 137.1 /hr`, **`8.73×`** vs. `v1.0.7`,
  with **`18.9 /hr`** CA2 at **`5.79×`**).
- **First-class Google Cloud TPU support (`v5e`, `v6e`, `v5p`) + JAX/Pallas `mol1_tpu`.**
  Adds end-to-end Cloud TPU execution (`functions/tpu_policy.py`, `functions/tpu_env.py`,
  Pallas TPU `TriangleAttention` with **`1.45–1.67×`** CA2 speedup vs. `--no-fast-kernels`),
  automatic per-chip multi-worker campaign dispatch (`--gpus`), and overlapped async CPU
  `tmol` relaxation (up to **`74.3 /hr`** U146 on `v6e-4` and **`27.4 /hr`** C406 on
  `v5p-8`). Also adds a vendored JAX/Pallas `cf-af3 --model=mol1` backend
  (`functions/mol1_tpu/`, installed via `extras/install_colabfold_af3.sh --tpu`), verified
  live on `v6e-1` at **`30.1 s/design`** on PD-L1
  ([Cloud TPU setup](docs/platforms.md#google-cloud-tpu)).
- **Apple Silicon `MetalJAX 0.11.9+fbc7` acceleration stack.**
  Upgrades the bundled Metal runtime to `MetalJAX 0.11.9+fbc7` (`caps=0x3ff`), adding
  native `T=4` solo-worker batched design (`functions/metal_batched_design.py`, `N <= 256`
  on `≥ 64 GiB` Macs), native batched validation (`functions/metal_batched_val.py`, `B=2`
  complex / `B=10` monomer), and fused NAX/Metal kernels. On a 128 GiB M5 Max, Ubiquitin
  throughput doubles to **`31.2 /hr`** external (`31.9 /hr` warm scalar, **`2.07×`** fast
  kernels vs. `--no-fast-kernels`, **`~1.97×`** vs. `v2.1.0 fbc5`), PD-L1 reaches
  **`13.5 /hr`**, and CA2 reaches **`4.7 /hr`** (**`>3×`** vs. `--no-fast-kernels`) with
  zero swap pageouts ([Apple Silicon setup](docs/platforms.md#apple-silicon)).
- **Mol-1 epitope-aligned interface pose gate & 18-column 4-tier ranking.**
  Replaces global target-aligned binder RMSD gating with a strict interface pose gate
  (`functions/mol1_utils.py`): predictions are superimposed on the target epitope backbone
  (`N, CA, C, O`) and must satisfy **`Mol1_iB_RMSD <= 2.5` Å** (`--mol1-max-rmsd`),
  **`Mol1_Fnat >= 0.50`**, and **`Mol1_Epitope_RMSD <= 2.5` Å** while remaining clash-free.
  Expands `Mol1/mol1_scores.csv` to 18 columns with strict 4-tier ranking (`ok` →
  `unverified_pose` → `pose_mismatch` → `clash` → `failed`), adds `--no-mol1-pose-gate`,
  and supports zero-refold offline re-gating via `--finalize-only --rank-by mol1`
  ([Mol-1 pose gating](docs/running.md#pose-gating-4-tier-ranking-and-switching-metrics)).
- **Lean, high-signal test suite & CI hardening.**
  Pruned redundant and brittle unit tests by **84%** (`66 → 21` files, `887 → 141` tests,
  `−45.8k` lines of test code) while tightening CI coverage over real contracts, CPU-JAX
  seam parity, live Metal GPU parity, and `tmol` physics.

</details>

<a id="whats-new-in-v270"></a>
<details>
<summary>Previous release: What's new in v2.7.0</summary>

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

</details>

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

Use x86_64 Linux with Conda and NVIDIA driver ≥ 575.57.08, a Google Cloud TPU VM
(`v5e` / `v6e` / `v5p`; see [Cloud TPU setup](docs/platforms.md#google-cloud-tpu)), or an
arm64 Mac with macOS 26.6.2+ and Apple Command Line Tools (`xcode-select --install`).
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
- [AriaxFormers standalone AlphaFold2 kernel engine](https://github.com/cytokineking/ariax-formers)
- [Release history and changelog](CHANGELOG.md)

## Citations and license

Cite Pacesa et al., *One-shot design of functional protein binders with BindCraft*
(*Nature*, 2025), and Dunbrack for ipSAE ranking. When using optional Mol-1 co-folding
validation (`--mol1`, `--rank-by mol1`), also cite the Molence Research Team for Mol-1
(*Mol-1: Open Frontier Biomolecular Intelligence*, 2026) and acknowledge Sergey
Ovchinnikov’s `colabfold-cuda` / `colabfold-metal` (which also provides the vendored
`omm/relax` CUDA relaxation engine).
[BindCraft paper](https://www.nature.com/articles/s41586-025-09429-6) · [ipSAE preprint](https://www.biorxiv.org/content/10.1101/2025.02.10.637595v1) · [ariax-formers](https://github.com/cytokineking/ariax-formers) · [Mol-1 repo](https://github.com/molence/Mol-1) · [Mol-1 report](https://arxiv.org/abs/2612.08103) · [colabfold-cuda](https://github.com/sokrypton/colabfold-cuda) · [colabfold-metal](https://github.com/sokrypton/colabfold-metal)

FreeBindCraft is an independent fork maintained by Ariax Bio, LLC ([project overview](https://www.ariax.bio/resources/freebindcraft-open-source-unleashed); not affiliated with
or endorsed by the upstream BindCraft authors; "Free" refers to running without
PyRosetta—no Rosetta license needed). Ariax Bio's contributions are source-available
under the [Ariax Bio Source-Available License 1.2](LICENSE) (`LicenseRef-AriaxBio-SAL-1.2`,
including Section 9 / [AGENTS.md](AGENTS.md) and [CLAUDE.md](CLAUDE.md)): free for academic research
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
[License](LICENSE) · [AI Agent Policy](AGENTS.md) · [Claude Notice](CLAUDE.md) · [AI Policy Rationale](docs/AI_POLICY_RATIONALE.md) · [Third-party notices](LICENSES/THIRD_PARTY_NOTICES.md) · [Third-party licenses](THIRD_PARTY_LICENSES.md)
