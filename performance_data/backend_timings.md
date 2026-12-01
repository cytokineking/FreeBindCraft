# Relaxation and scoring timings

These measurements predate the v1.0.9 updates to scoring and relaxation. Each engine processed the first five PDL1 complexes (`1_PDL1` through `5_PDL1`) with input hydrogens removed. The timed work begins at relaxation and ends after interface scoring. [Input structures](pdl1_miniprotein/PDL1-pyrosetta.zip) · [Full-workflow timings](../apple_silicon/benchmarks/README.md)

## Cold and warm calls

Times are in seconds. Parentheses split the total into relaxation and scoring. The first call is cold, and the warm column averages calls 2–5. PyRosetta ran on the host CPU in both systems.

### NVIDIA RTX PRO 6000 Blackwell

| Engine | First call (relax / score) | Warm mean (relax / score) | Five-call mean |
| --- | ---: | ---: | ---: |
| `tmol`, persistent worker | 10.56 (9.49 / 1.07) | 3.47 (2.38 / 1.09) | 4.89 |
| OpenMM CUDA + FASPR | 12.05 (11.55 / 0.51) | 11.07 (10.65 / 0.42) | 11.27 |
| PyRosetta + DAlphaBall | 20.69 (18.16 / 2.53) | 18.24 (16.15 / 2.09) | 18.73 |
| `tmol`, new worker per call | 18.76 (10.27 / 8.49) | 18.51 (10.34 / 8.17) | 18.56 |

### Apple M5 Max

| Engine | First call (relax / score) | Warm mean (relax / score) | Five-call mean |
| --- | ---: | ---: | ---: |
| `tmol`, persistent worker | 16.21 (15.27 / 0.93) | 10.25 (9.37 / 0.88) | 11.44 |
| OpenMM OpenCL + FASPR | 15.18 (14.84 / 0.34) | 13.83 (13.53 / 0.29) | 14.10 |
| Native arm64 PyRosetta + DAlphaBall | 14.31 (12.22 / 2.09) | 11.70 (9.92 / 1.78) | 12.22 |
| `tmol`, new worker per call | 20.08 (15.20 / 4.88) | 18.66 (13.91 / 4.75) | 18.94 |

On the RTX PRO 6000, persistent `tmol` completed the warm work 5.26× as fast as PyRosetta and 3.19× as fast as OpenMM. On the M5 Max, those ratios were 1.14× and 1.35×. OpenMM started a subprocess per call. PyRosetta ran in the host process. The one-shot `tmol` comparison used `BINDCRAFT_TMOL_PERSISTENT=0`.

## Startup, scoring, and memory

- In a separate cold-start measurement, PyRosetta import and initialization took 0.80 s on the RTX host and 0.53 s on the M5 Max, with additional lazy loading on the first structure. The CUDA `tmol` process took 6.56 s to start (PyTorch import 0.72 s, `tmol` import 0.01 s, first score-function setup 2.77 s, first I/O 2.70 s, first evaluation 0.18 s).
- For scoring alone, calls 2–5 took a mean of 1.04 s with persistent `tmol` (range 0.90–1.30 s) and 2.08 s with PyRosetta on the RTX host. On the M5 Max, the respective means were 0.92 s (range 0.80–1.05 s) and 1.74 s.
- With AF2 resident, JAX used 73,610 of 97,887 MiB on the RTX card. The persistent `tmol` worker used 824–912 MiB of GPU memory and 3,895 MB of host memory (RSS). On the M5 Max, its RSS was 2.7–2.9 GB.

## Batched relaxation

A separate warm, in-process test stacked copies of `3_PDL1_l66_s627125_mpnn8_model1.pdb` in a `PoseStack`. Times include relaxation and scoring/repacking. CUDA measurements used `torch.cuda.synchronize`. The Apple worker used MPS offload.

| Poses per batch | RTX PRO 6000, s/pose | CUDA speedup | Peak CUDA memory | M5 Max, s/pose | M5 Max speedup |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1.81 | 1.00× | 207 MB | 7.93 | 1.00× |
| 2 | 1.31 | 1.38× | 290 MB | 5.50 | 1.44× |
| 4 | 0.85 | 2.14× | 353 MB | 4.07 | 1.95× |
| 8 | 0.73 | 2.46× | 492 MB | — | — |

In a design run, `tmol` can batch the validation models of a candidate that passes the early AF2 checks. [Engine behavior](../technical_overview/FreeBindCraft_Technical_Overview.md#tmol-relaxation-and-scoring)
