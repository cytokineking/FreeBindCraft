# Benchmark results

These measurements describe computational runtime, agreement between scoring methods and filter outcomes.
Experimental affinity and binding activity require separate measurements.

## Steady-state and cold-start workflow timings

**Protocol:** Each NVIDIA entry runs a single-worker four-attempt campaign (`--trajectory-cache` off, private empty XLA/CUDA caches before attempt 1, default persistent XLA disk cache and persistent `tmol` worker warm across attempts 2–4, `XLA_PYTHON_CLIENT_PREALLOCATE=false`, `BINDCRAFT_STRICT_BACKEND=1`) at revision `f7caa8c8`.
Ubiquitin contains `76 + 70 = 146` residues and carbonic anhydrase II (CA2) contains `256 + 150 = 406` residues.
Every attempt executes identical fixed work: 140 design iterations (`125` backpropagations + `16`/`31` forward evaluations on Ubq/CA2), one MPNN sample, two complex predictions, two binder predictions, three relaxations, three scorings and filter selection (replaying an archived structure and sequence downstream; figure hourly labels report `3600 / median s` for this fixed workload).
Each NVIDIA cell lists the **steady-state median in seconds** across attempts 2–4 (`n=3`), followed in parentheses by the **empty-cache first-trajectory launch-to-completion time** (attempt 1, which adds `+82–157 s` over the warm median across the 24 shipping cells).

| System | Ubq `tmol` (s) | Ubq OpenMM (s) | Ubq PyRosetta (s) | CA2 `tmol` (s) | CA2 OpenMM (s) | CA2 PyRosetta (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| RTX PRO 6000 Server | 46.9 (139.1) | 71.2 (159.4) | 69.4 (156.6) | 211.7 (306.7) | 232.3 (325.1) | 348.0 (447.6) |
| H100 PCIe | 63.2 (152.1) | 75.2 (157.0) | 99.0 (181.4) | 274.4 (366.4) | 288.4 (375.2) | 495.8 (583.0) |
| A100 PCIe | 73.2 (161.6) | 86.0 (169.1) | 108.8 (191.4) | 344.1 (432.7) | 360.1 (446.7) | 556.8 (661.6) |
| L40 | 68.3 (194.5) | 81.9 (199.9) | 113.3 (233.3) | 406.6 (545.0) | 421.8 (551.6) | 663.3 (820.0) |
| Apple M5 Max* | 122.1 | 132.5 | 123.2 | 829.1 | 830.3 | 869.8 |

*\*Apple M5 Max (`metaljax 0.11.9+fbc4`, 128 GB unified): archived Dec 2026 medians across `n=3` independent fresh processes (including startup).*

[Download steady-state and cold-start CSV](figures/steady_state_medians.csv) · [Reproduce both README figures from tracked CSVs](../scripts/plot_benchmark_figures.py) (CSVs extracted from gitignored `runs/steady-state-benchmark-20261207/` and `runs/fbc4-benchmark-20261205/` archives)

## Optimization attribution and memory reduction

On each NVIDIA GPU tier, all arms ran back-to-back on the exact same physical GPU UUID, host CPU and driver:
the pre-optimization `origin/master` worktree (`9af62280`), `f7caa8c8 --no-fast-kernels` with the default persistent XLA disk cache warm (`Warm stock`), a CA2 fixed-chunking control (`FREEBINDCRAFT_CUDA_UNCHUNKED_PREP=0`, holding `subbatch_size=4`), and shipping `f7caa8c8` (`Current`).
At 406 residues, holding `subbatch_size=4` keeps PG4 `TriangleMultiplication` and fast `OuterProductMean` active while FreeBindCraft's `cuda_utils.py` dispatch guard (`min_batch=32` default) selects stock triangle attention, yielding a `1.08–1.16×` workflow ratio over warm stock (`−15%` to `−46%` VRAM); enabling VRAM-gated unchunking + `cuEquivariance` Flash TriAttn yields the full `2.69–3.86×` fast-path speedup.
Apple M5 Max compares archived `n=3` independent fresh runs on the same Mac (`fbc3` commit `74462806` vs. `fbc4`, a full release comparison; `Fast path` is left blank because same-commit kernel controls are separate).

Memory columns report median per-attempt peak **NVML device VRAM** on NVIDIA (`XLA_PYTHON_CLIENT_PREALLOCATE=false`) and archived median peak **process physical footprint** on Apple M5 Max (`0` swap pageouts).

| Target | System (backend) | Baseline (s) | Warm stock (s) | Chunked fast (s) | Current (s) | Total speedup | Fast path | Peak memory (GiB, Δ%) |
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

[Download optimization attribution CSV](figures/optimization_medians.csv)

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

In a previously reported v1.0.9 paired check on five identical relaxed PDL1 complexes, `tmol` matched PyRosetta's interface residue
and H-bond counts in all five. Buried unsatisfied H-bond counts differed by one on two structures.
Absolute dG differences ranged from 0.12 to 3.66 REU.
Surface hydrophobicity uses exposed area in `tmol` and OpenMM, and surface residue counts in PyRosetta.

The archived record includes the same-host hardware provenance and fixed-chunking design/VRAM breakdowns,
historical cold-only (`JAX_ENABLE_COMPILATION_CACHE=false`) baselines, same-wheel controls,
Track A synchronized design scaling and Stage B2 validation batching results.
[Read the benchmark record](internal/benchmark-record.md).
