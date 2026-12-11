# Benchmark record

## Identical-coordinate geometry checks

FreeBindCraft v1.0.9 scored the first five relaxed complexes from [PDL1-pyrosetta.zip](../pdl1_miniprotein/PDL1-pyrosetta.zip) (`1_PDL1_l123_s784666_mpnn3_model2`, `2_PDL1_l66_s627125_mpnn19_model2`, `3_PDL1_l66_s627125_mpnn8_model1`, `4_PDL1_l123_s784666_mpnn2_model2`, `5_PDL1_l139_s836274_mpnn19_model1`) on identical coordinates on Apple Silicon (`tmol` pose containers on CPU with Metal/MPS scoring offload; PyRosetta seed 42 vs `tmol` seed 0):

| PDL1 structure | Interface residues (both) | Interface H-bonds (both) | Buried unsats (PyRosetta / `tmol`) |
| --- | ---: | ---: | ---: |
| 1 | 25 | 10 | 3 / 2 |
| 2 | 19 | 7 | 4 / 4 |
| 3 | 18 | 5 | 4 / 4 |
| 4 | 29 | 12 | 4 / 3 |
| 5 | 22 | 11 | 1 / 1 |

Across these five complexes, `|ΔdG|` was 0.12–3.66 REU, while `tmol` reported 1.2–2.1% smaller `dSASA` and 12–22% less negative binder energies (attributed in earlier paired checks to `beta2016` reference-energy and terminal-residue handling differences).

- **Comparison plots:** [dSASA: Biopython & FreeSASA vs PyRosetta](figures/Biopython-FreeSasa-vs-PyRosetta.png) · [Surface hydrophobicity comparison](figures/surface-hydrophobicity-comparison.png) · [Shape complementarity: sc-rs vs PyRosetta](figures/scrs-vs-pyrosetta.png)
- **Hydrophobicity definition difference:** PyRosetta computes the fraction of **residues** in its surface layer (`LayerSelector`) that are hydrophobic. The PyRosetta-free backends (`tmol`, `openmm`) compute **area-weighted** surface hydrophobicity: exposed SASA of hydrophobic residues (`ACFGILMPVWY`) divided by total isolated binder SASA, so partially buried residues contribute proportionally to exposed area.
- **Historical rejection breakdown (~20,000 trajectories / ~400,000 MPNN variants):** >90% failed AlphaFold metrics alone (~88.65% base + ~1.63% additional), followed by surface hydrophobicity (~3.89%), H-bond network quality (~3.23%), structural RMSDs (~1.66%), shape complementarity (~0.74%), `InterfaceAAs` (~0.20%), and negligible `dG`/`dSASA` rejections. Reproduce on any run directory with `extras/analyze_bindcraft_rejections.py`.

## Same-host steady-state 44-campaign matrix (Dec 2026)

- **Protocol (`fixed_work_repeated_length_default_lifecycle_v2`):** 11 four-attempt single-worker campaigns per NVIDIA GPU (`44` campaigns / `176` trajectories total across `RTX PRO 6000 Server`, `H100 PCIe`, `A100 PCIe 80GB`, and `L40`), paired back-to-back on identical GPU UUID, host CPU, and NVIDIA driver (`JAX 0.11.2`, `cuEquivariance 0.14.0`, `OpenMM 8.6.1`, `filelock 4.2.12`, `XLA_PYTHON_CLIENT_PREALLOCATE=false`, `BINDCRAFT_STRICT_BACKEND=1`, `BINDCRAFT_TMOL_NO_FALLBACK=1`). Each campaign starts with private empty `XDG_CACHE_HOME`/`CUDA_CACHE_PATH`/`OPENMM_CACHE_DIR` directories, leaves `JAX_ENABLE_COMPILATION_CACHE` and `JAX_COMPILATION_CACHE_DIR` unset so each checkout applies its own shipping policy (`9af62280` uncached vs. `f7caa8c8` persistent XLA disk cache), uses `--trajectory-cache` off (`clear_mem()` active between attempts), gives each attempt a unique downstream trajectory PDB path to defeat DSSP path caching, asserts exact per-attempt work counts (`125` design backprop + `16`/`31` forward on Ubq/CA2, `1` MPNN, `2` complex + `2` binder predictions, `3` relaxations, `3` scorings, `0` `tmol` worker restarts across attempts 1–4), and samples NVML VRAM at 250 ms aligned 1:1 with attempt windows. Harness SHA-256: `f40fb1ae` on RTX PRO 6000/L40 vs. `8a1d2068` on H100/A100 (differing only in relaxing a non-None `ShapeComplementarity` assertion on non-contacting complexes for `openmm`/`tmol`, matching shipping `bindcraft.py`; H100 `ca2_tmol_9af62280` attempt 2 recorded an empty model-2 `ShapeComplementarity`).
- **Per-GPU provenance and CA2 (`406 aa`, `tmol`) stage/VRAM decomposition** (`9af62280` → `f7caa8c8 --no-fast-kernels` warm → `f7caa8c8` fixed-chunked `subbatch_size=4` → `f7caa8c8` shipping unchunked):

| System | Driver | Pairing | Power limit | Unchunked cap | CA2 steady design (`9af → warm → chk → head`) | CA2 peak VRAM (`warm → chk → head`) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| RTX PRO 6000 Server | `580.105.08` | Same single GPU | `600.00 W` | `1024` | `852.8 → 791.1 → 679.2 → 191.1 s` | `25.87 → 13.86 → 13.85 GiB` |
| H100 PCIe | `580.178.04` | Same single GPU | `350.00 W` | `1024` | `1052.7 → 994.9 → 919.0 → 247.4 s` | `17.94 → 13.93 → 13.92 GiB` |
| A100 PCIe | `580.178.04` | Same single GPU | `300.00 W` | `1024` | `1332.9 → 1275.3 → 1158.5 → 314.8 s` | `25.46 → 21.45 → 13.44 GiB` |
| L40 | `580.178.04` | Same single GPU | `300.00 W` | `768` | `1135.8 → 1059.0 → 943.7 → 373.8 s` | `26.16 → 22.13 → 14.14 GiB` |

- **Fixed-chunking control note (`FREEBINDCRAFT_CUDA_UNCHUNKED_PREP=0`):** Forcing `subbatch_size=4` on CA2 triggers `chunked_tri_attn_fallback=True` because FreeBindCraft's `functions/cuda_utils.py` dispatch guard (`min_batch=32` default) selects stock triangle attention at subbatch size `4`, leaving PG4 `TriangleMultiplication` and fast `OuterProductMean` active (measured fixed-chunk vs. warm-stock workflow ratio `1.08–1.16×`, `−4.0` to `−12.0 GiB` peak VRAM, design stage `679–1158 s`). Enabling VRAM-gated unchunked preparation (`subbatch_size=None`) activates `cuEquivariance` Flash Triangle Attention, cutting CA2 design time a further `2.52–3.71×` (`191–374 s`) and reducing A100/L40 peak VRAM another `8.0 GiB` down to `13.4–14.1 GiB`.
- **Disk-cache and baseline → warm-stock diagnostics:** Across the 8 `9af62280` baseline cells, `0` XLA disk-cache files were written; across all 36 `f7caa8c8` cells, `1,489–2,112` cache files were populated after attempt 1 with `0` additional files written on attempts 2–4 (`steady_f2f_median_s` within `0.03–0.13 s` of `steady_median_s` across every cell). No separate per-attempt compiler counter was logged; the `baseline → warm stock` reduction reflects persistent XLA disk caching together with commit `5ae86230`'s compile deduplication and any other revision differences between `9af62280` and `f7caa8c8 --no-fast-kernels`. Full summary CSVs: [steady_state_medians.csv](../figures/steady_state_medians.csv) and [optimization_medians.csv](../figures/optimization_medians.csv).

## Cold baselines and same-host controls (archived Dec 5–6, `JAX_ENABLE_COMPILATION_CACHE=false`)

**Protocol:** Median of `n=3` independent fresh cold processes per system × workload × backend (`JAX 0.11.2`, `OpenMM 8.6.1`, `PyRosetta 2026.29`, `tmol 1.0.0`, `PyTorch 2.11.0`, `JAX_ENABLE_COMPILATION_CACHE=false`, `BINDCRAFT_STRICT_BACKEND=1`, NumPy seed `42` → trajectory seed `121958`, 140 design iterations + 1 MPNN sample + 2 complex predictions + 2 binder predictions + 3 relaxations + 3 scorings on identical archived Ubiquitin `76+70=146` aa and CA2 `256+150=406` aa fixtures). On NVIDIA CUDA GPUs (`sm_80+`), FreeBindCraft automatically enables Tier-1 `cuEquivariance` `0.14.0` Flash Triangle Attention (with automatic odd-length-safe Tier-2 cuDNN fallback), fused QKVG Attention projections, pure-JAX/cuBLAS PG4 `TriangleMultiplication`, shallow-MSA bilinear `OuterProductMean`, and VRAM-gated unchunked preparation (`functions/cuda_utils.py`). On Apple M5 Max (`128 GB`, macOS 27.0.1), `metaljax 0.11.9+fbc4` (`caps=0x1f`) enables all 6 Metal 4 fast kernels. `tmol` ran with verified CUDA 12.9 GPU kernels on NVIDIA (batched 2-complex relaxation) and Metal/MPS GPU offload on Apple Silicon, with zero silent fallbacks.

| System | Ubiquitin `tmol` | Ubiquitin OpenMM | Ubiquitin PyRosetta | CA2 `tmol` | CA2 OpenMM | CA2 PyRosetta | CA2 Peak Mem |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| NVIDIA RTX PRO 6000 Server · Stock CUDA | 2:39 (`158.9 s`) | 2:45 (`164.6 s`) | 2:54 (`173.7 s`) | 15:22 (`922.4 s`) | 15:41 (`941.1 s`) | 17:39 (`1059.4 s`) | 24.7–25.8 GiB (VRAM) |
| NVIDIA H100 PCIe · Stock CUDA | 2:45 (`164.6 s`) | 2:50 (`169.8 s`) | 3:17 (`196.7 s`) | 18:45 (`1125.3 s`) | 18:56 (`1135.5 s`) | 22:22 (`1342.3 s`) | 16.9–17.9 GiB (VRAM) |
| NVIDIA A100 PCIe · Stock CUDA | 3:11 (`190.5 s`) | 3:13 (`193.3 s`) | 3:38 (`218.1 s`) | 23:32 (`1411.5 s`) | 23:37 (`1416.9 s`) | 27:02 (`1622.0 s`) | 24.5–25.4 GiB (VRAM) |
| NVIDIA L40 · Stock CUDA | 3:38 (`217.9 s`) | 3:44 (`224.2 s`) | 4:12 (`252.3 s`) | 20:44 (`1243.5 s`) | 20:48 (`1248.3 s`) | 24:40 (`1480.4 s`) | 25.2–26.1 GiB (VRAM) |
| Apple M5 Max (`fbc3`, Oct 2026) | — | 4:19 (`259.2 s`) | 4:08 (`247.5 s`) | — | 33:05 (`1985.3 s`) | 33:21 (`2001.2 s`) | 29.0–29.2 GiB (footprint) |

### Same-host attribution and cross-day comparisons

- In the 72-run cross-day cold benchmark (`JAX_ENABLE_COMPILATION_CACHE=false`), `RTX PRO 6000` Ubiquitin `tmol` moved from `158.9 s` to `170.7 s` due to a `+16.6 s` first-call `tmol` PTX JIT difference on driver `620.70.10` vs. `580.105.08` (under wiped `CUDA_CACHE_PATH`) plus `6.9 s` initial self-test overhead (since reduced to `1.86 s` cold / `0.58 s` cached via the pure-NumPy reference oracle), while `A100` Ubiquitin ran on a ~1.3× slower spot host CPU (design compute still improved on every GPU: RTX `106.4 → 98.4 s`, A100 `129.0 → 125.2 s`).
- **Same-host RTX PRO 6000 (`driver 620.70.10`, identical host CPU) Ubiquitin `tmol` 4-arm A/B:** Cold `stock` **`193.9 s`** (`design 123.4 s`) → cold `fast` **`171.2 s`** (`design 104.2 s`, **`1.13×`**); with FreeBindCraft's default persistent XLA compilation cache enabled, warm `stock` **`90.4 s`** (`design 50.7 s`) → warm `fast` **`74.9 s` (`1:15`)** (`design 34.7 s`, **`1.21×` warm-vs-warm**, **`2.59×` vs. cold stock**).
- **Same-host RTX PRO 6000 CA2 (`N=406`, 48-layer `model_1_multimer` `grad_fn`) 5-way attribution:** Stock chunked (`subbatch_size=4`, ColabDesign's shared-config default above 384 residues) **`4.44 s/step`** (`9.94 GiB`, cold compile `69.0 s` / warm `13.0 s`) → stock unchunked (`subbatch_size=None`) **`2.48 s/step`** (`1.79×` from unchunking alone, `9.14 GiB`) → fast `cueq_tri_attn` **`1.06–1.08 s/step`** (**`4.18×`** vs. stock chunked, **`2.33×`** kernel speedup beyond unchunking, **`6.16 GiB`** `-38%` VRAM, cold compile `59.0 s` → warm **`6.87 s` (`8.6×`)**, `3.38 MB` on disk, warm-vs-cold deserialized forward `pLDDT MAE = 0.0`, `grad_cos = 0.99993`).
- **Empirical VRAM tier probes (`RTX PRO 6000`, `cueq_tri_attn` unchunked `multimer` `grad_fn` / `ptm` `fn`):** `N=512` peaks at **`8.75 GiB` / `1.62 GiB`** (`1.66 s/step`), `N=768` at **`17.49 GiB` / `2.64 GiB`** (`3.88 s/step`), and `N=1024` at **`29.63 GiB` / `4.06 GiB`** (`7.36 s/step`). `functions/contracts.py` (`recommended_cuda_unchunked_max_len`, shared by `functions/cuda_utils.py` and `functions/design_workers.py`) gates unchunking dynamically against JAX's allocator-capped VRAM budget (`<14.5 GiB → 384`, `<22.0 GiB → 512`, `<42.0 GiB → 768`, `>=42.0 GiB → 1024`) and keeps stock `384` under Tier-2 `cudnn_tri_attn`.
- **Numerical & licensing notes:** Neither `cuEquivariance` backward (GPU `atomicAdd`) nor stock CUDA XLA reductions are bitwise deterministic across runs; full 48-layer parity on odd lengths `N=147` and `N=407` (`multimer` and `ptm` `hk.vmap` `D=16` templates) matches stock within `pLDDT MAE = 0.0008–0.0064` (comparable to stock-vs-stock repeat variance on `N=147`), and selected model plus overall filter decision agreed `36/36` runs (individual per-model float metrics differed within expected non-deterministic tolerances, e.g. pLDDT `0.86` vs. `0.85`). `cuequivariance-ops-cu12` / `cuequivariance-ops-jax-cu12` are proprietary NVIDIA binary wheels (see [THIRD_PARTY_LICENSES.md](../../THIRD_PARTY_LICENSES.md)); omitting them automatically activates Tier-2 cuDNN FlashAttention.
- **Same-wheel `--no-fast-kernels` Apple M5 Max control (single-run per target):** Disabling `fbc4` fast kernels on the identical `v0.11.9-fbc4` wheel (OpenMM mode) increased Ubiquitin wall time from `132.5 s` (`5.42 GiB`) to `219.6 s` (`7.81 GiB`), and CA2 from `830.3 s` (`19.22 GiB`) to `2689.7 s` (`28.59 GiB`, throttled under the default system memory governor).
- **Exact-length trajectory-cache timing protocol:** Averages two opposite-order pairs of 5-call blocks (4 blocks total) on ubiquitin with a 100-residue binder and repeated seed using a shortened 20/10/3 design schedule (design stage only; CUDA JAX 0.6.0 with autotuning disabled, Metal JAX 0.11.2 / MetalJAX 0.11.9+fbc3, persistent compilation cache disabled). Call 1 includes setup and JIT compilation (cached cold: 89.21 s on RTX 6000 Pro, 93.18 s on M5 Max); calls 2–5 compare uncached warm versus cached warm reuse (RTX 6000 Pro 89.15 s → 11.96 s, 7.46×; M5 Max 92.60 s → 88.13 s, 1.05×). Pre-v1.0.9 relaxation/scoring timings used the first five PDL1 structures with input hydrogens removed (call 1 cold vs calls 2–5 warm).

### CA2 kernel attribution arms

| Mode and cache | First call (s) | Steady step (s) | Peak VRAM (GiB) |
| --- | ---: | ---: | ---: |
| stock chunked cold | 69.043 | 4.4372 | 9.942 |
| stock chunked warm | 13.043 | 4.4349 | 9.942 |
| stock unchunked cold | 62.72 | 2.4761 | 9.142 |
| fast cueq cold | 59.007 | 1.082 | 6.164 |
| fast cueq warm | 6.871 | 1.0615 | 6.164 |

## Multi-worker GPU packing throughput & latency tradeoff (Dec 2026)

- **Protocol:** Real end-to-end `bindcraft.py` (NVIDIA L40 `48 GB`, `driver 580+`, warm persistent XLA disk cache, `5 s` stagger, `--gpu-memory-cap 0.85`) and `./run_apple_silicon.sh` (Apple M5 Max `128 GB` unified memory, `10–20 s` stagger, `--gpu-memory-cap 0.88–0.90`, `metaljax 0.11.9+fbc4`) campaigns running the 4-stage `75/45/5/15` schedule with `--trajectory-cache`, `no_filters.json`, `num_seqs=2`, and `max_mpnn_sequences=2` on Ubiquitin (`76+70=146 aa`, `N=6` trajectories) and CA2 (`256+150=406 aa`, `N=4` on L40; `N=2–4` on M5 Max). Every arm completed with `rc=0`, strictly within the configured memory cap (`75.0–82.2%` peak VRAM on L40; `0` swap pageouts and `0` `[metaljax-gov]` stalls on M5 Max).

### NVIDIA L40 (48 GB) single- vs. multi-worker scaling (`--gpu-memory-cap 0.85`)

| Target & backend | Mode / `k` | Wall time | Throughput | Net speedup | Med E2E / traj (slowdown) | Peak VRAM | Mean GPU util | Planner note |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Ubiquitin (`146 aa`) · `pyrosetta` | `k=1` | `745.5 s` | `29.0 /hr` | `1.00×` | `110.0 s` (`1.00×`) | `39.5 GiB` (82.2%) | `23.9%` | `default_single` |
| Ubiquitin (`146 aa`) · `pyrosetta` | **`auto` (`k=2`)** | **`405.0 s`** | **`53.3 /hr`** | **`1.84×`** | `111.5 s` (`1.01×`) | `39.2 GiB` (81.6%) | `46.7%` | `auto_throughput_optimal` |
| Ubiquitin (`146 aa`) · `pyrosetta` | `k=3` (explicit) | `376.1 s` | `57.4 /hr` | `1.98×` | `157.0 s` (`1.43×`) | `39.0 GiB` (81.2%) | `47.2%` | PS convoy caps util at 47% |
| Ubiquitin (`146 aa`) · `openmm` | `k=1` | `561.5 s` | `38.5 /hr` | `1.00×` | `74.0 s` (`1.00×`) | `39.1 GiB` (81.5%) | `37.5%` | `default_single` |
| Ubiquitin (`146 aa`) · `openmm` | **`auto` (`k=2`)** | **`389.4 s`** | **`55.5 /hr`** | **`1.44×`** | `103.5 s` (`1.40×`) | `38.1 GiB` (79.4%) | `61.0%` | `auto_throughput_optimal` |
| Ubiquitin (`146 aa`) · `tmol` | `k=1` | `320.3 s` | `67.4 /hr` | `1.00×` | `48.0 s` (`1.00×`) | `38.8 GiB` (80.8%) | `57.9%` | `default_single` |
| Ubiquitin (`146 aa`) · `tmol` | **`auto` (`k=2`)** | **`253.8 s`** | **`85.1 /hr`** | **`1.26×`** | `80.0 s` (`1.67×`) | `37.1 GiB` (77.2%) | `72.4%` | `auto_throughput_optimal` |
| Ubiquitin (`146 aa`) · `tmol` | `k=3` (explicit) | `282.6 s` | `76.4 /hr` | `1.13×` (**-10% vs `k=2`**) | `109.0 s` (`2.27×`) | `36.0 GiB` (75.0%) | `78.2%` | `2k=6` contexts + L2 thrash |
| CA2 (`406 aa`) · `pyrosetta` | `k=1` | `2326.6 s` | `6.2 /hr` | `1.00×` | `727.0 s` (`1.00×`) | `39.4 GiB` (82.2%) | `54.7%` | `default_single` (`<=768`) |
| CA2 (`406 aa`) · `pyrosetta` | **`auto` (`k=2`)** | **`1943.8 s`** | **`7.4 /hr`** | **`1.20×`** (`1.39×` steady) | `1048.0 s` (`1.44×`) | `39.1 GiB` (81.5%) | `73.3%` | `auto_throughput_optimal` (`<=512`) |
| CA2 (`406 aa`) · `pyrosetta` | `k=2` chunked cliff* | `2626.1 s` (`N=2`) | **`2.7 /hr`** | **`0.44×`** (**-63% vs `k=2`**) | `2485.5 s` (`3.42×`) | `39.2 GiB` (81.6%) | `75.9%` | Simulated `subbatch_size=4` cliff |
| CA2 (`406 aa`) · `openmm` | `k=1` | `1714.3 s` | `8.4 /hr` | `1.00×` | `423.0 s` (`1.00×`) | `39.1 GiB` (81.5%) | `79.8%` | `default_single` |
| CA2 (`406 aa`) · `openmm` | `k=2` (explicit) | `1800.6 s` | `8.0 /hr` | `0.95×` (**regressed**) | `780.0 s` (`1.84×`) | `37.6 GiB` (78.4%) | `94.2%` | GPU already saturated |
| CA2 (`406 aa`) · `tmol` | `k=1` | `1635.1 s` | `8.8 /hr` | `1.00×` | `386.5 s` (`1.00×`) | `38.9 GiB` (81.1%) | `84.6%` | `default_single` |
| CA2 (`406 aa`) · `tmol` | **`auto` (`k=1`)** | **`1542.5 s`** | **`9.3 /hr`** | **`1.06×`** (`k=1` kept) | `387.0 s` (`1.00×`) | `39.0 GiB` (81.2%) | `86.9%` | **`auto_gpu_saturated`** |
| CA2 (`406 aa`) · `tmol` | `k=2` (explicit) | `1578.5 s` | `9.1 /hr` | `1.04×` (flat) | `733.0 s` (`1.90×`) | `37.8 GiB` (78.8%) | `96.2%` | +11% util canceled by L2 tax |

*\*Chunked cliff control forced `FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN=384` on `N=406` (`N=2` trajectories), demonstrating the `2.7×` collapse (`7.4 → 2.7 /hr`) prevented by `design_workers.py`'s hard unchunking-cliff veto.*

### Apple Silicon M5 Max (128 GB unified) single- vs. multi-worker scaling (`0` pageouts)

| Target & backend | Mode / `k` | `N` | Wall time | Throughput | Net speedup (raw / steady*) | Med E2E / traj (slowdown) | Peak claimed RAM |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ubiquitin (`146 aa`) · `openmm` (`cap=0.88`) | `k=1 → k=2` | 6 | `814.5 → 528.4 s` | `26.5 → 40.9 /hr` | **`1.54×`** / `1.40×` | `129.0 → 184.5 s` (`1.43×`) | `92.2 → 100.2 GiB` |
| Ubiquitin (`146 aa`) · `pyrosetta` (`cap=0.88`) | `k=1 → k=2` | 6 | `711.1 → 507.6 s` | `30.4 → 42.5 /hr` | **`1.40×`** / `1.45×` | `113.0 → 155.5 s` (`1.38×`) | `92.6 → 101.2 GiB` |
| Ubiquitin (`146 aa`) · `tmol` (`cap=0.88`) | `k=1 → k=2` | 6 | `678.1 → 498.7 s` | `31.9 → 43.3 /hr` | **`1.36×`** / `1.34×` | `107.0 → 160.0 s` (`1.50×`) | `95.0 → 105.5 GiB` |
| CA2 (`406 aa`) · `pyrosetta` (`cap=0.90`) | `k=1 → k=2` | 2 / 4 | `1677.9 → 3135.0 s` | `4.3 → 4.6 /hr` | `1.07×` / `1.19×` | `898.0 → 1515.0 s` (`1.69×`) | `106.7 → 103.8 GiB`† |
| CA2 (`406 aa`) · `tmol` (`cap=0.90`) | `k=1 → k=2` | 2 / 2 | `1457.4 → 1469.6 s` | `4.9 → 4.9 /hr` | `0.99×` / `1.11×` | `786.0 → 1419.0 s` (`1.81×`) | `84.4 → 97.2 GiB` |

*\*Steady-state speedup is `k / (med_E2E(k) / med_E2E(1))`, removing variance from early-terminated trajectories that skip MPNN. †On M5 Max with `83.9 GiB` desktop RAM already claimed, requesting `--workers-per-gpu 2` on CA2 safely clamped to `granted=1` (`metal_explicit_memory_capped`, `1854.7 s`, `0` pageouts); freeing `24.6 GiB` of desktop apps (`59.2 GiB` baseline) allowed `granted=2` cleanly (`103.8 GiB` peak, `0` pageouts).*

- **Key scaling takeaways:**
  - **Per-trajectory latency vs. net throughput:** Across both silicon families, `k=2` follows the conservation curve `Speedup ≈ 2 / (per-traj latency ratio)`. High-CPU-gap workloads (`PyRosetta`, small-`N` `OpenMM`/`tmol`, and small-`N` Metal spatial core-filling on M5 Max) pay `1.01–1.67×` slower individual trajectories to win **`+20%` to `+84%`** net campaign throughput.
  - **Why naive VRAM packing fails:** On GPU-saturated large targets (`CA2 tmol` at `85–87%` solo util, `CA2 openmm` at `80%` solo util, and M5 Max `CA2`), `k=2` nearly doubles per-trajectory latency (`1.81–1.90×`) for **`-5%` to `+4%`** net change because L2/context-switch work inflation cancels utilization gains. Pushing `ubq_tmol` to `k=3` (`2k=6` JAX+PyTorch CUDA contexts) regresses throughput by **`-10%`** (`85.1 → 76.4 /hr`) even as NVML GPU utilization rises (`72.4% → 78.2%`), and slicing below the `14.5 GiB` unchunking tier triggers a **`2.7×` collapse** (`7.4 → 2.7 /hr`). `--workers-per-gpu auto` avoids all three traps by combining total-device memory caps (`--gpu-memory-cap`), kernel-aware VRAM reserves, hard unchunking-cliff protection, and saturation gating.

## Path-independent multi-worker scaling (Track A), sidecar telemetry (Phase 0), and batched AF2 validation gate (Stage B2) (Dec 2026)

[Track A design scaling and cliff](figures/track-a-design-scaling-and-cliff.png)

Phase 0 sidecars recorded non-overlapping monotonic spans (unaccounted time 0.0 s), early-exit gates,
managed-worker configuration and device samples from `nvidia-smi` or `vm_stat`.

- **Track A protocol (`scripts/bench_af2_scaling.py`):** Removes trajectory filter/pass-rate path dependence using a synchronized **Keep-Hot Barrier Window** (workers warm up both `grad_fn` and `fn`, wait at a file barrier, execute timed fixed-iteration design blocks concurrently, and keep running in a drain phase until the slowest worker finishes; worst barrier skew ratio = `0.962` across all `97` successful cells). Covers 5 hardware/VRAM regimes across `N = 100–740 aa`, paired single-residue CUDA unchunking cliff probes (`384→385`, `512→513`, matched `xla_frac`, `cueq_tri_attn`), and a deterministic 3-recycle frozen MPNN/validation/relax/score bridge (Part B).

### Track A Part A: Pure AF2 design scaling (`k=2 / k=3 / k=4` vs. `k=1` barrier throughput)

| Point (`L_t + L_b = N`) | Apple M5 Max (`128 GB`) | RTX A6000 (`48 GB`) | RTX A6000 (`24 GB` cap `0.44`) | L40 (`48 GB` Ada) | H100 PCIe (`80 GB`) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `P1_100` (`76+24=100`) | `1.38× / 1.47× / 1.45×` | `1.00× / 1.04× / 1.04×` | `1.00× / 1.05× / clamped` | `1.18× / 1.12× / 1.16×` | `1.09× / 1.16× / 1.18×` |
| `P2_146` (`76+70=146`) | **`1.23×`** `/ 1.21× / 1.15×` | `0.97× / 0.99× / 0.97×` | `0.95× / 0.95× / clamped` | `1.02× / 0.99× / 0.98×` | **`1.10×`** `/ 1.10× / 1.10×` |
| `P3a_224_s50` (`174+50=224`) | `1.06× / 1.08×` | `0.96× / 0.96×` | `0.96× / clamped` | **`0.90× / 0.89×`** | `1.02× / 1.03×` |
| `P3b_224_l150` (`74+150=224`) | `1.07× / 1.07×` | `0.98× / 0.98×` | `0.96× / clamped` | **`0.90× / 0.89×`** | `1.01× / 1.01×` |
| `P4_320` (`224+96=320`) | `1.01× / clamped` | `0.96× / 0.96×` | `clamped` | **`0.81× / 0.79×`** | `0.98× / 1.01×` |
| `P5_406` (`256+150=406`) | `clamped` | `0.94×` | `clamped` | **`0.76×`** | `0.98×` |
| `P6_512 / P7_560 / P8_740` | `guard / — / —` | `clamped` (`k=1` only) | — | `clamped` (`k=1` only) | `0.96× / 0.98× / clamped` |

- **`N = L_t + L_b` governs design saturation:** At `N=224`, shifting binder length from `50` (`P3a`) to `150` (`P3b`) left solo update throughput within `-1.1%` to `+3.2%` and `k=2` scaling within `≤0.015×` across every regime (`1.06× vs. 1.07×` M5 Max, `0.96× vs. 0.98×` A6000, `0.90× vs. 0.90×` L40, `1.02× vs. 1.01×` H100), while projected full-design throughput dropped `1.6–6.2%` because longer binders run more Stage-4 greedy evaluations (`31` vs. `16`).
- **Single-residue CUDA unchunking cliff (18/18 probes `status=ok`, `cueq_tri_attn`, matched `xla_frac`):** Crossing `384→385 aa` (`cap=384`, `subbatch_size: None → 4`) collapsed projected throughput **`4.73×` on H100** (`20.7 → 4.4 /hr`), **`3.46×` on RTX A6000** (`8.8 → 2.5 /hr`), and **`3.09×` on L40** (`13.2 → 4.3 /hr`); crossing `512→513 aa` (`cap=512`) collapsed **`4.08×` (H100)**, **`3.68×` (A6000)**, and **`2.60×` (L40)**. Raising the unchunked cap at identical residue length recovered **`2.38×–4.11×`**.
- **Deterministic 3-recycle bridge (Part B, 2 MPNN variants/replay) & pass-rate tradeoff:**
  - **PyRosetta** left NVIDIA GPUs **98–99% idle** (`0.7–1.9%` solo GPU util across `86–471 s`), scaling **`1.97–2.10×`** at `k=2` on L40 and H100.
  - **`tmol`** ran `4.7–10.1×` faster (`18–47 s`, `15–43%` solo GPU util), scaling **`1.44–1.61×`** on CUDA (`L40 ubq_146_tmol` raw `2.09×` included a `6.16 s` cold MPNN spike on `k=1`; warm steady-state = **`1.59×`**) and **`1.76×`** on M5 Max (`36 s`, `0` pageouts).
  - Combining measured Part A + Part B stage times at `N=406`: for `tmol`, `k=2` is flat/regressive at all pass rates (`0.98–1.03×` H100, `0.76–0.81×` L40). For `pyrosetta` (2 relaxed MPNN variants), break-even bridge pass rate is **`2.2%` on H100** (`1.16–1.45×` for `p = 25–100%`) vs. **`46%` on L40** (`0.82× / 0.93× / 1.19×` at `p = 10% / 30% / 100%` due to L40's `-24%` L2 co-tenancy tax; default `num_seqs=20` filtered campaigns spend more time in PyRosetta per passing trajectory, lowering break-even further).
- **Empirically calibrated `--workers-per-gpu auto` update (`functions/design_workers.py`):**
  - **CUDA `tmol` & default GPU `openmm`:** `k=2` for `N ≤ 160` on `≥ 40 GiB` cards (`47.99+ GiB` real VRAM); **`k=1`** for `N > 160` and on `< 40 GiB` cards (eliminating `-4%` to `-24%` medium/large-`N` regressions).
  - **CUDA `pyrosetta` & explicitly CPU-forced `openmm` (`OPENMM_PLATFORM_ORDER=CPU`):** `k=2` for `N ≤ 420` when unchunked + VRAM permit (never speculative `k ≥ 3` in `auto`); `k=1` above `420`.
  - **Apple Silicon Metal:** Unlocks `k=2` strictly on flash-enabled `≥ 96 GiB` unified hosts (verified on `128 GB` M5 Max, `0` pageouts) for `N ≤ 160` when live headroom, host RAM, and CPU ceilings safely admit both workers; stays `k=1` for `N > 160`, busy desktops, non-flash Macs, or `< 96 GiB` hosts.

### Stage B2: Batched AF2 validation microbenchmark (`scripts/bench_af2_val_batch.py`)

Evaluated `154` isolated fresh-subprocess cells (`1_pyloop`, `1_foriloop`, `B2/B4/B8_vmap`, `M2_models`, and `tail_2to1`; `111/154` cells — `37/43` per CUDA GPU and `0/25` on Mac — also included a warm XLA disk-cache pass) across Apple M5 Max (`25` cells), RTX A6000 (`43` cells), L40 (`43` cells), and H100 PCIe (`43` cells):

| Variant | H100 (`cplx 146–768`) | L40 (`cplx 146–768`) | A6000 (`cplx 146–768`) | M5 Max (`cplx 146–406`) | Isolated Peak Mem (all listed shapes) | Parity Pass (`≤0.01 / ≤0.02 ipSAE / ≤0.25 Å`) | Verdict |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `B=1 1_foriloop` | `1.07–1.23×` | `1.06–1.26×` | `1.04–1.12×` | `1.01–1.02×` | `0.91–1.00×` | Metal `5/5` (`0.000 Å`); CUDA `3/24`* | **Conditional future PR*** |
| `B=2 vmap` | `1.12–1.31×` | `0.98–1.20×` | `1.04–1.24×` | `0.76–0.88×` | `1.03–2.44×` | CUDA `0/24`; Metal `2/5` (`0.74–0.76×`) | **DECISIVE NO-GO** |
| `B=4 / B=8 vmap` | `1.18–1.56×` | `0.78–1.15×` | `1.04–1.26×` | `0.71–0.89×` | `1.14–4.51×` | CUDA `0/33`; Metal `0/5` | **DECISIVE NO-GO** |
| `M=2` models (`mono`) | `1.10–1.57×` | `0.89–1.72×` | `0.96–1.32×` | `0.53–0.59×` | `1.39–1.90×` | CUDA `0/6`; Metal `0/2` | **DECISIVE NO-GO** |
| `tail_2to1` padded ratio | `1.87–2.02×` | `2.01–2.24×` | `1.80–2.01×` | `2.26–2.62×` | `= B=2` | — | Wasted tail work |

*\*Production gate agreement was `1.00` across all cells, but all synthetic reference complexes failed and all reference monomers passed production thresholds, so metric/coordinate parity governs the gate. On CUDA `B=1 1_foriloop`, Kabsch rigid alignment reduced A6000's `mono_150_M2_models` `128.62 Å` unaligned outlier to `1.08 Å`, while `cplx_146_1_foriloop` retained an `18.59 Å` target-aligned binder shift; `1_foriloop` therefore remains out of production pending a dedicated RNG-key/dtype diagnostic PR.*

## FreeBindCraft `v2.2.0` Campaign 1 & Option 1 provenance (Dec 2026)

- **Commit lineage (`cuda12-jax0.11.2-cueq0.14.0-tmol1.0.0-e1`):**
  - Pre-Campaign-1 baseline: `5b4d2055` (and `v2.1.0` tag `019c4250` merged cleanly into `opt/ratchet` at `331d753f`).
  - Full 30-cell 2-SKU paired stacked qualification (Lanes `A1+A2+A3+A4+B1+B2`): `6ea94442` on physical **RTX PRO 6000 Server (`sm_120`, 188 SMs, 96 GB)** and **NVIDIA H200 SXM (`sm_90`, 132 SMs, 141 GB)** — `30/30` cells `ok=True`, `pairing_ok=True`, `0` silent OpenMM fallbacks, `0/1,110` byte-identical relax fallbacks.
  - Post-Gate-3 P0 AF2 multi-worker parameter-loading race fix (`_flat_params_to_haiku_numpy` pure-NumPy CPU fusion verified `30/30` across all 10 stock AF2 checkpoints × 3 `fuse` modes + `RLock` + synchronous main-thread `preload_validation_af_params()`): `e041bd78` / `a51065f0`. Verified across `24/24` `k=3` CUDA MPS stress workers (`12` H200 + `12` RTX PRO 6000, `240` MPNN rows × `2` AF2 models, `0/240` strict-bad folds, `0` FOLD FOREST, `0` OOMs).
  - Fail-closed per-GPU CUDA MPS flagship packing policy (`functions/design_workers.py`) & RTX PRO 6000 `v2.2.0` hero campaign runs: `9447417b`; final Option 1 MPS docs, globally capped multi-GPU startup hints, and explicit relax-backend precedence hardening: `59b80559` (`13/13` lint, `122/122` unit tests, signed off `APPROVE_FOR_V220_RELEASE`).
- **RTX PRO 6000 `v2.2.0` hero campaign provenance (`9447417b`, EcoHash `ecohash_8222`):**
  - Ran as diagnostic replicates (`promotion_eligible=false`, no host canary attached):
    - Paired same-host `ubq_auto_workers` (`6×4`, non-MPS `w=2`, candidate-first): `v2.1.0` (`019c4250`) `349.52 s` (`61.80 /hr`) → `v2.2.0` (`9447417b`) `323.73 s` (`66.72 /hr`, `+7.96%`, `4.68×` vs. `v1.0.7` `14.24 /hr`).
    - Separate CUDA MPS `ubq_auto_workers` (`6×4`): `_nvidia_mps_active_gpus()` auto-selected `w=3` → `245.69 s` (`87.92 /hr`, `6.17×` vs. historical `v1.0.7` `14.24 /hr`, `+42.3%` vs. same-host `v2.1.0`).
    - All 5 single-worker canonical campaigns (`ok=True`): `ca2_medium` `499.80 s` (`14.41 /hr` ext, `17.46 /hr` warm, `290.23 s` TTFD), `ubq_fixed_cold` `305.75 s` (`35.32 /hr` ext, `47.77 /hr` warm, `152.18 s` TTFD), `ubq_fixed_prewarmed` `88.04 s` (`40.89 /hr` ext, `85.87 s` TTFD, `24/24` XLA cache hits, `0` misses), `ubq_fixed_trajcache` `283.44 s` (`38.10 /hr` ext, `54.53 /hr` warm, `147.88 s` TTFD; `af2_design_total_s=130.20`, `traj_relax_s=13.97`, `traj_score_s=2.52`, `mpnn_gen_s=4.78`, `val_prep_complex_s=0.52`, `mpnn_loop_total_s=124.49`, bg `tmol_relax=80.53`, `tmol_score=12.77`), `pdl1_varlen` `554.84 s` (`25.95 /hr` ext, `25.72 /hr` warm, `130.65 s` TTFD).
- **H200 SXM (`141 GB`, `driver 580.196.07`) Option 1 calibration & re-bracketing (`9447417b`):**
  - Frozen `v2.0.0` canary anchor calibrated on warm OS page cache (`tmol_2pose_cold_s=16.792 s`, `ubq_146_grad_gpu_ms=196.14 ms`, `ubq_146_val_gpu_ms=167.71 ms`, `ca2_406_grad_gpu_ms=1149.34 ms`, `tmol_2pose_warm_ms=5393.52 ms`) and independently verified **`status=green`** (`tmol_2pose_cold_s=16.82 s`, `0.2%` drift across all 8 metrics).
  - Post-P0 `--trajectory-relax-backend omm-cuda` MPS re-bracketing (`9447417b`): `ubq146_omm_traj_mps` `k=2` `+66.06%` (`1.188×` lat), `k=3` `+112.80%` (`+28.14%` marg., `1.401×` lat); `pdl1_220_omm_traj_mps` `k=2` `+52.83%` (`1.307×` lat); `ok=True`, `0` OOM, `0` cliff regressions, `0` FOLD FOREST. Because raw per-design CSVs were inspected inline before teardown rather than archived locally, `v2.2.0` conservatively withholds MPS `auto` uplift whenever `--relax-backend omm-cuda` or `--trajectory-relax-backend omm-cuda` is active (explicit `--workers-per-gpu N` remains supported).
- **Memory soak & scientific concordance:**
  - **20-trajectory multi-length soak (`RTX PRO 6000`, `65–115 aa`):** Max sampled `jax_bytes_in_use` across trajectories 16–20 plateaued at `3.74 GiB` (`4,014,644,736` bytes), `jax_peak_bytes_in_use` flat at `4.93 GiB`, `0` OOMs.
  - **70-complex `omm-cuda` vs. `tmol` concordance (`H200`, `35` Ubiquitin + `35` PD-L1):** `117.1 ms` vs. `3,130.8 ms` (`26.74×`), `70/70` (`100.0%`) exact `relaxed_clashes == 0` agreement, `surface_hydrophobicity` `r=0.9884`, `dSASA` `r=0.9816`, `interface_hbonds` `r=0.9083`; Rosetta `beta_nov16` `interface_dG` bias `+49.0 REU` (`TP=0, FN=16, TN=54, FP=0`, Cohen's `κ=0.00`), confirming `--trajectory-relax-backend omm-cuda` is safe while `--relax-backend omm-cuda` must remain opt-in.
- **Standalone exploratory spikes excluded from `v2.2.0`:**
  - *Spike 1 (`omm-cuda` + `tmol` Cartesian micro-polish)* and *Spike 2 (cross-step `prev` carry)* alter numerical scoring or design-search dynamics and remain strictly excluded from `v2.2.0`. *Lane C1 (`CUDA 13` + `--cuda-graphs safe`, `+2.1–4.7%` warm on `sm_120`, `0.0` `tmol` energy diff)* is deferred until the container base upgrades from CUDA 12 to CUDA 13.
