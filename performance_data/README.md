# Benchmark results

These measurements describe computational runtime, peak memory footprint, agreement
between scoring methods, and filter outcomes. Experimental affinity and binding activity
require separate measurements.

## Hardware coverage and measurement protocols

Two distinct, non-mixed datasets cover six hardware platforms:

| Hardware | Frozen Stack-Epoch releases (`v1.0.7` / `v2.0.0` / `v2.1.0`) | Archived Dec 2026 baseline study (`v2.0.0` / `f7caa8c8`) |
| --- | --- | --- |
| **RTX PRO 6000 Server · 96 GB** | CUDA E1 release campaigns, physical capacity (`146–1,280 aa`), Bridge replays, simulated 16/24 GB caps | 4-GPU × 3-backend (`tmol` / OpenMM / PyRosetta) & NVML VRAM attribution |
| **NVIDIA L40 · 48 GB** | CUDA E1 physical capacity (`146–1,152 aa`) | 4-GPU × 3-backend study & multi-worker packing |
| **RTX 4090 · 24 GB** | CUDA E1 physical capacity (`146–896 aa`) & step timings | — |
| **H100 PCIe · 80 GB** | — | 4-GPU × 3-backend study & NVML VRAM attribution |
| **A100 PCIe · 80 GB** | — | 4-GPU × 3-backend study & NVML VRAM attribution |
| **Apple M5 Max · 128 GiB** | Metal E2 (`MetalJAX 0.11.9+fbc5`) steps, capacity (`146–768 aa`), `tmol` batch footprint, & campaigns | Fresh-process 3-backend timings, `fbc3 → fbc4`, & multi-worker packing |

**Memory instruments (never mixed across tables):**
- **JAX live peak (`GiB`):** Isolated fresh subprocess per length in the physical GPU capacity ladders (avoids XLA's flat `75–85%` BFC preallocation arena).
- **NVML device / PID peak VRAM (`GiB`):** Whole-campaign GPU allocation (`XLA_PYTHON_CLIENT_PREALLOCATE=false` in the archived 4-GPU study; PID-scoped main + `tmol` worker peak in Epoch 1).
- **Simultaneous process-tree physical footprint `ri_phys` (`GiB`):** Unified-memory measurement on Apple Silicon with verified `pageouts_delta = 0` and `gov_stalls = 0`.

## Release progression and `v2.1.0` Stack-Epoch benchmarks

**Protocol (`cuda12-jax0.11.2-cueq0.14.0-tmol1.0.0-e1`, RTX PRO 6000 Server 96 GB):**
All three releases ran on the identical locked JAX `0.11.2` / CUDA 12.9 / ColabDesign stack
with hermetic 4-cache isolation (`XDG_CACHE_HOME`, `JAX_COMPILATION_CACHE_DIR`,
`TRITON_CACHE_DIR`, `CUDA_CACHE_PATH`), host Canary gate `green`, and zero linear
rescaling. `v1.0.7` (`8a10b93a`, prior to `tmol`, custom attention/triangle kernels,
persistent XLA disk caching, `--trajectory-cache`, and worker auto-packing) ran its
shipping PyRosetta-free configuration (`--no-pyrosetta`, OpenMM CUDA, `w=1`, uncached).
`v2.0.0` (`72484519`) and `v2.1.0` (`70ee8d90`) ran shipping `--backend tmol` with
default fast kernels and persistent XLA disk caching (`w=2` via `--workers-per-gpu auto`
on Ubiquitin auto-pack; `w=1` elsewhere).

*Clock definitions:* External throughput counts completed trajectories from process launch
to exit (`3600 × N / wall_s`); warm throughput covers completions after trajectory 1;
TTFD measures launch to completion of trajectory 1. Work columns list `trajectories ×
MPNN sequences per trajectory` (workload size, not replicate count).

| Campaign (work) | `v1.0.7` ext (warm / TTFD) | `v2.0.0` ext (warm / TTFD) | `v2.1.0` ext (warm / TTFD) | Gain vs. `v1.0.7` |
| --- | ---: | ---: | ---: | --- |
| **Ubiquitin, auto-pack** (`6×4`, `146 aa`) | `14.24 /hr` (`1516.5 s` wall, `w=1`) | `57.37 /hr` (`376.5 s` wall, `w=2`) | **`64.96 /hr`** (`332.5 s` wall, `w=2`) | **`4.56×`** ext (**−78% GPU-hrs**) · `+13.2%` vs. `v2.0.0` |
| **CA2 Medium** (`2×4`, `406 aa`, `w=1`) | `3.42 /hr` (`4.09 /hr` · `1224.8 s`) | `12.16 /hr` (`14.83 /hr` · `345.8 s`) | **`13.11 /hr`** (`15.76 /hr` · `317.1 s`) | **`3.84×`** ext · **`3.86×`** warm · **`3.86×`** TTFD |
| **Ubiquitin, empty cache** (`3×10`, `146 aa`, `w=1`) | `9.14 /hr` (`10.06 /hr` · `464.0 s`) | `26.97 /hr` (`34.52 /hr` · `188.8 s`) | **`30.21 /hr`** (`39.00 /hr` · `170.5 s`) | **`3.30×`** ext · **`3.88×`** warm · **`2.72×`** TTFD |
| **Ubiquitin, fresh process** (`1×10`, `146 aa`, `w=1`) | `9.14 /hr` (`392.8 s` TTFD) | `30.79 /hr` (`114.8 s` · `4/135` hits) | **`34.30 /hr`** (`102.2 s` · `133/134` hits) | **`3.75×`** ext · **`3.84×`** TTFD (`−11.0%` vs. `v2.0.0`) |
| **Ubiquitin, traj-cache** (`3×10`, `146 aa`, `w=1`) | — *(mode absent)* | `26.84 /hr` (`35.87 /hr` · `402.4 s` wall) | **`30.32 /hr`** (`40.95 /hr` · `356.2 s` wall) | **`+14.1%`** warm · **`−11.5%`** wall vs. `v2.0.0` |
| **PD-L1, variable length‡** (`4×2`, `[65, 150]`, `w=1`) | `13.68 /hr` (`15.32 /hr` · `345.9 s`) | `20.91 /hr` (`20.82 /hr` · `165.7 s`) | **`23.78 /hr`** (`23.62 /hr` · `144.5 s`) | **`1.74×`** ext · **`2.39×`** observed TTFD (`−12.8%` vs. `v2.0.0`) |

*‡ Changing-length note (`seed=0`): `v1.0.7` drew binder lengths `[112, 127, 95, 85]`
(mean `104.8 aa`), whereas `v2.0.0` and `v2.1.0`'s stratified scheduler visited
`[76, 98, 119, 140]` (mean `108.3 aa`). Whole-campaign throughput (`1.74×`) covers
slightly longer average binders in `v2.0.0`/`v2.1.0`; observed `v1.0.7 → v2.1.0` TTFD
(`2.39×`) also reflects Trajectory 1 starting at `76` vs. `112 aa`, while `v2.0.0 →
v2.1.0` (`165.7 → 144.5 s`, `−12.8%`) is exact-length matched.*

## Physical GPU capacity and cliff behavior

Each tested complex length ran in an isolated fresh subprocess measuring warm 48-layer
AF2 multimer gradient step latency (`warm_grad_ms`) and live JAX peak memory
(`jax_peak_gib`). Legacy `384 aa†` unchunked cutoffs were measured with `v2.0.0
--no-fast-kernels`, executing the identical stock ColabDesign AF2 graph and `subbatch_size=4`
chunking cutoff as `v1.0.7`.

| Physical GPU | Legacy cutoff† | `v2.0.0` max fast path | `v2.1.0` max fast path | Gain vs. `v2.0.0` (vs. legacy) | Key `v2.1.0` cliff / endpoint measurement (`JAX live peak` · `step`) |
| --- | ---: | ---: | ---: | --- | --- |
| **RTX 4090 · 24 GB** | `384 aa` | `512 aa` (`sb=4` @ `513`, OOM @ `617`) | **`768 aa`** (OOM @ `896`) | **`+50%`** (`2.00×`) | `513 aa`: `16.70 → 11.07 GiB` (`−34%`), `10.59 → 4.62 s` (`2.29×`); `768 aa` (`sb=32`): `17.35 GiB`, `11.10 s` |
| **NVIDIA L40 · 48 GB** | `384 aa` | `768 aa` (OOM @ `896`) | **`1,024 aa`** (OOM @ `1,152`) | **`+33%`** (`2.67×`) | `896 aa` (`sb=128`): `30.12 GiB`, `19.21 s`; `1,024 aa` (`sb=64`): `29.46 GiB`, `25.78 s` |
| **RTX PRO 6000 · 96 GB** | `384 aa` | `1,024 aa` (OOM @ `1,152`) | **`1,280 aa`** *(highest tested)* | **`+25%`** (`3.33×`) | `1,152 aa` (`sb=128`): `48.62 GiB`, `13.90 s`; `1,280 aa` (`sb=128`): `59.61 GiB`, `17.97 s` |

<details>
<summary>Full capacity curves and stock-policy control (146–1,280 residues)</summary>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_capacity_reference_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_capacity_reference_light.svg" />
  <img src="figures/freebindcraft_capacity_reference_light.svg" width="1120" alt="Full physical GPU capacity ladders across RTX 4090, L40, and RTX PRO 6000 from 146 to 1,280 residues comparing stock kernels, v2.0.0, and v2.1.0." />
</picture>

</details>

## Runtime changes in `v2.1.0`

Isolating the `v2.0.0 → v2.1.0` changes on RTX PRO 6000 (`cuda12-jax0.11.2-cueq0.14.0-tmol1.0.0-e1`):

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_v21_optimizations_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_v21_optimizations_light.svg" />
  <img src="figures/freebindcraft_v21_optimizations_light.svg" width="1220" alt="FreeBindCraft v2.1.0 vs v2.0.0 stage breakdown with background tmol lane, simulated 16 and 24 GB cliff campaigns, persistent XLA disk cache hits, and 20-sequence Bridge replay times." />
</picture>

| Optimization area | Workload (RTX PRO 6000) | `v2.0.0` | `v2.1.0` | Observed delta |
| --- | --- | ---: | ---: | --- |
| **Async `tmol` & scoring overlap** | Ubiquitin traj-cache (`3×10`) | `402.4 s` wall (`AF2 144.6 s`, `MPNN 214.4 s`) | **`356.2 s`** wall (`AF2 135.5 s`, `MPNN 179.9 s`) | **`−46.2 s` (`−11.5%`)** · `83.2 s` relax + `14.0 s` score in background lane |
| **Simulated VRAM-capped cliffs** | `16 GB` cap (`385 aa`, `15.3 GiB` peak) / `24 GB` cap (`513 aa`, `23.0 GiB` peak) | `846.1 s` / `1,319.3 s` (`sb=4`) | **`330.8 s`** / **`512.9 s`** (Flash-chunked) | **`2.56×`** / **`2.57×`** end-to-end campaign speedup |
| **Fresh-process XLA disk cache** | Ubiquitin fresh process (`1×10`) | `4 / 135` hits (`1` miss) · `114.8 s` TTFD | **`133 / 134`** hits (`1` miss) · **`102.2 s`** TTFD | **`−11.0%`** fresh-process TTFD |
| **20-sequence Bridge replays** | UBQ passing / reject-heavy · CA2 passing / reject-heavy | `110.6 / 20.2 s` · `231.1 / 53.2 s` | **`92.2 / 17.5 s`** · **`190.4 / 47.3 s`** | **`−16.6% / −13.3%`** (UBQ) · **`−17.6% / −10.9%`** (CA2) |

## Apple Silicon performance (`MetalJAX 0.11.9+fbc5`)

Measured on a 128 GiB Apple M5 Max (`metal-jax0.11.2-metaljax0.11.9fbc5-tmol1.0.0-e2`,
`0` swap pageouts and `0` governor stalls across every recorded run). Both `v2.0.0` and
`v2.1.0` release code ran on `MetalJAX 0.11.9+fbc5` to isolate `v2.1.0` memory/capacity
improvements; the right panel isolates Metal 4 NAX kernels on the exact `v2.1.0` commit
against `--no-fast-kernels`. On M1–M4 Macs without Metal 4 NAX hardware, portable
`simdgroup_matrix` Flash Attention is available as an experimental opt-in
(`FREEBINDCRAFT_METAL_SIMDGROUP_FLASH=1`; see [platform setup](../docs/platforms.md)).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_apple_silicon_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_apple_silicon_light.svg" />
  <img src="figures/freebindcraft_apple_silicon_light.svg" width="1140" alt="Apple M5 Max MetalJAX 0.11.9+fbc5 benchmarks: 42% lower tmol batch footprint, 617-residue unchunked capacity unlock with zero pageouts, and 2.16 to 2.76x matched-SHA Metal 4 NAX gradient step speedups." />
</picture>

| Apple M5 Max (`128 GiB`, `fbc5`) metric | `v2.0.0` (`fbc5`) | `v2.1.0 --no-fast-kernels` | `v2.1.0` (`fbc5`) | Highlight |
| --- | ---: | ---: | ---: | --- |
| **`tmol` 1/4/20-pose batch `ri_phys`** | `8.25 GiB` | `5.60 GiB` | **`4.79 GiB`** | **`−42%`** vs. `v2.0.0` (`0` pageouts) |
| **Unchunked capacity (`N = 617 aa`)** | Guard refused (`max 513 aa`) | Guard refused (`max 385 aa`) | **`13.23 s/step · 26.02 GiB`** | **Unlocked** (`0` pageouts; `768 aa` guarded under desktop load) |
| **AF2 grad step: UBQ 146 / PD-L1 218 / CA2 406** | `0.60 / 1.16 / 4.73 s` | `1.25 / 2.90 / 12.65 s` | **`0.58 / 1.16 / 4.59 s`** | **`2.16× / 2.50× / 2.76×`** vs. same-build stock (`CA2 ri_phys −34%`: `28.2 → 18.6 GiB`) |
| **`tmol` warm campaigns (UBQ / PD-L1 / CA2)** | — | `11.33 /hr` (UBQ) | **`16.21 / 13.32 / 3.97 /hr`** | **`1.43×`** same-build UBQ warm (`16.26 /hr` cold-cache warm; `0` pageouts) |

## Cross-hardware and 3-backend reference matrix (archived Dec 2026)

**Protocol difference vs. Epoch 1 above:** The five-device × three-backend matrix below
(revision `f7caa8c8`, Dec 2026) executed a **1-MPNN fixed-replay diagnostic** (`3`
relaxations per attempt, `XLA_PYTHON_CLIENT_PREALLOCATE=false`) to compare `tmol`,
OpenMM, and PyRosetta across **RTX PRO 6000, H100 PCIe, A100 PCIe, L40, and M5 Max**.
Because each attempt replays one MPNN sequence rather than live 4–10-sequence campaigns
(`9–21` relaxations/attempt in the Epoch-1 tables above), per-trajectory times here are
shorter and should not be mixed directly with the Epoch-1 campaign rates.

Each NVIDIA entry runs a single-worker four-attempt campaign (`--trajectory-cache` off,
private empty XLA/CUDA caches before attempt 1, default persistent XLA disk cache and
persistent `tmol` worker warm across attempts 2–4, `BINDCRAFT_STRICT_BACKEND=1`).
Ubiquitin contains `76 + 70 = 146` residues and carbonic anhydrase II (CA2) contains
`256 + 150 = 406` residues. Each NVIDIA cell lists the **steady-state median in seconds**
across attempts 2–4 (`n=3`), followed in parentheses by the **empty-cache first-trajectory
launch-to-completion time** (attempt 1).

![Workflow time by hardware and backend (Dec 2026 archived 1-MPNN fixed-work protocol)](figures/timing-3mode-overview.png)

| System | Ubq `tmol` (s) | Ubq OpenMM (s) | Ubq PyRosetta (s) | CA2 `tmol` (s) | CA2 OpenMM (s) | CA2 PyRosetta (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| RTX PRO 6000 Server | 46.9 (139.1) | 71.2 (159.4) | 69.4 (156.6) | 211.7 (306.7) | 232.3 (325.1) | 348.0 (447.6) |
| H100 PCIe | 63.2 (152.1) | 75.2 (157.0) | 99.0 (181.4) | 274.4 (366.4) | 288.4 (375.2) | 495.8 (583.0) |
| A100 PCIe | 73.2 (161.6) | 86.0 (169.1) | 108.8 (191.4) | 344.1 (432.7) | 360.1 (446.7) | 556.8 (661.6) |
| L40 | 68.3 (194.5) | 81.9 (199.9) | 113.3 (233.3) | 406.6 (545.0) | 421.8 (551.6) | 663.3 (820.0) |
| Apple M5 Max* | 122.1 | 132.5 | 123.2 | 829.1 | 830.3 | 869.8 |

*\*Apple M5 Max (`metaljax 0.11.9+fbc4`, 128 GB unified): archived Dec 2026 medians across `n=3` independent fresh processes (including startup).*

[Download steady-state and cold-start CSV](figures/steady_state_medians.csv) · [Reproduce the archived timing and optimization figures from tracked CSVs](../scripts/plot_benchmark_figures.py)

## Optimization attribution and memory reduction

In the archived Dec 2026 four-GPU study, all arms ran back-to-back on the exact same
physical GPU, host CPU, and driver: pre-optimization `9af62280`, `f7caa8c8 --no-fast-kernels`
with persistent XLA disk cache warm (`Warm stock`), a CA2 fixed-chunking control
(`FREEBINDCRAFT_CUDA_UNCHUNKED_PREP=0`, holding `subbatch_size=4`), and shipping `f7caa8c8`
(`v2.0.0` baseline). Apple M5 Max compares archived `n=3` independent fresh runs on the
same Mac (`fbc3` commit `74462806` vs. `fbc4`).

Memory columns report median per-attempt peak **NVML device VRAM** on NVIDIA
(`XLA_PYTHON_CLIENT_PREALLOCATE=false`) and archived median peak **process physical
footprint** on Apple M5 Max (`0` swap pageouts).

| Target | System (backend) | Baseline (s) | Warm stock (s) | Chunked fast (s) | `f7caa8c8` / `fbc4` (s) | Total speedup | Fast path | Peak memory (GiB, Δ%) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ubiquitin | RTX PRO 6000 Server (`tmol`) | 144.7 | 63.4 | — | 46.9 | 3.09× | 1.35× | 5.71 → 5.71 (+0.1%) |
| Ubiquitin | H100 PCIe (`tmol`) | 148.5 | 79.4 | — | 63.2 | 2.35× | 1.26× | 5.83 → 5.83 (0.0%) |
| Ubiquitin | A100 PCIe (`tmol`) | 174.9 | 97.6 | — | 73.2 | 2.39× | 1.33× | 5.31 → 5.31 (0.0%) |
| Ubiquitin | L40 (`tmol`) | 198.1 | 88.3 | — | 68.3 | 2.90× | 1.29× | 5.32 → 5.32 (0.0%) |
| Ubiquitin | Apple M5 Max (`openmm`) | 259.2 | — | — | 132.5 | 1.96× | — | 7.89 → 5.42 (−31.3%) |
| Ubiquitin | Apple M5 Max (`pyrosetta`) | 247.5 | — | — | 123.2 | 2.01× | — | 8.09 → 5.55 (−31.3%) |
| CA2 | RTX PRO 6000 Server (`tmol`) | 909.6 | 816.8 | 703.4 (1.16×) | 211.7 | 4.30× | 3.86× | 25.87 → 13.85 (−46.5%) |
| CA2 | H100 PCIe (`tmol`) | 1107.5 | 1026.2 | 950.0 (1.08×) | 274.4 | 4.04× | 3.74× | 17.94 → 13.92 (−22.4%) |
| CA2 | A100 PCIe (`tmol`) | 1396.0 | 1309.8 | 1193.4 (1.10×) | 344.1 | 4.06× | 3.81× | 25.46 → 13.44 (−47.2%) |
| CA2 | L40 (`tmol`) | 1209.0 | 1094.1 | 979.4 (1.12×) | 406.6 | 2.97× | 2.69× | 26.16 → 14.14 (−45.9%) |
| CA2 | Apple M5 Max (`openmm`) | 1985.3 | — | — | 830.3 | 2.39× | — | 29.00 → 19.22 (−33.7%) |
| CA2 | Apple M5 Max (`pyrosetta`) | 2001.2 | — | — | 869.8 | 2.30× | — | 29.19 → 19.42 (−33.5%) |

[Download optimization attribution CSV](figures/optimization_medians.csv) · [Archived `v2.0.0` optimization overview figure](figures/optimization-speedup-overview.png)

## Packing workers on one GPU

On L40, two Ubiquitin workers increased campaign throughput by 26% with `tmol` (`67.4 → 85.1 /hr`, median trajectory `48 → 80 s`) and 84% with PyRosetta (`29.0 → 53.3 /hr`).
On M5 Max, the same comparison gained 36% and 40%, respectively. For CA2 `tmol` on both systems,
a second worker nearly doubled individual trajectory latency with little change in completed trajectories per hour.

![Worker throughput and individual trajectory latency](figures/multi-worker-throughput-scaling.png)

## PDL1 miniprotein campaign

Both workflows used the bundled PDL1 target, default multimer schedule and default filters on one B200-class GPU.
Accepted-design counts, mean `Average_i_pTM` and Rosetta rescoring derive from the bundled artifacts below; trajectory counts and wall times are previously reported campaign figures.

| Metric | Traditional BindCraft (PyRosetta) | FreeBindCraft (OpenMM/FASPR) |
| --- | ---: | ---: |
| Accepted designs | 101 | 101 |
| Trajectories needed | 144 | 91 |
| End-to-end runtime (B200) | 33.19 h | 12.25 h |
| Mean `Average_i_pTM` | 0.785 | 0.792 |

After PyRosetta FastRelax and rescoring, 58 of the 101 OpenMM designs passed all Rosetta filters.
Of the remaining 43, 29 failed H-bond-network thresholds, 10 failed only surface hydrophobicity,
two failed only shape complementarity and two failed only the interface methionine filter.

| Campaign artifact | PyRosetta | OpenMM/FASPR |
| --- | --- | --- |
| Final statistics | [CSV](pdl1_miniprotein/pdl1_final_design_stats_pyrosetta.csv) | [CSV](pdl1_miniprotein/pdl1_final_design_stats_freebindcraft.csv) |
| Accepted structures | [PDB archive](pdl1_miniprotein/PDL1-pyrosetta.zip) | [PDB archive](pdl1_miniprotein/PDL1-freebindcraft.zip) |
| Rosetta follow-up | — | [Rescoring workbook](pdl1_miniprotein/freebindcraft_rosetta_rescore-relax.xlsx) |

## Paired scoring

In a previously reported `v1.0.9` paired check on five identical relaxed PDL1 complexes, `tmol` matched PyRosetta's interface residue
and H-bond counts in all five. Buried unsatisfied H-bond counts differed by one on two structures.
Absolute dG differences ranged from 0.12 to 3.66 REU.
Surface hydrophobicity uses exposed area in `tmol` and OpenMM, and surface residue counts in PyRosetta.

The archived record includes the same-host hardware provenance and fixed-chunking design/VRAM breakdowns,
historical cold-only (`JAX_ENABLE_COMPILATION_CACHE=false`) baselines, same-wheel controls,
Track A synchronized design scaling and Stage B2 validation batching results.
[Read the benchmark record](internal/benchmark-record.md).
