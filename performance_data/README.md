# Benchmarks and performance data

Choose the comparison that matches your question.

| Question | Measurement |
| --- | --- |
| How closely do `tmol` and PyRosetta score the same structures? | Paired scores on five relaxed PDL1 complexes, including the v1.0.9 hydrogen-bond and energy comparison. [PDL1 score agreement](pdl1_miniprotein/README.md#score-agreement-on-five-complexes) |
| How long do relaxation and scoring take? | Cold and warm calls for three engines on an RTX PRO 6000 and M5 Max, plus batched `tmol` relaxation. These timings predate v1.0.9. [Backend timings](backend_timings.md) |
| How does the Mac compare with NVIDIA GPUs on a complete workflow? | Median of three runs at two target sizes, including compilation, design, prediction, relaxation, and scoring. [Apple Silicon and NVIDIA workflow timings](../apple_silicon/benchmarks/README.md) |
| How much time does the exact-length cache save? | Design calls at a repeated binder length on three NVIDIA GPUs and the M5 Max, with separate measurements of validation compilation. [Trajectory-cache timings](trajectory_cache.md) |
| What happened in a full PDL1 design campaign? | End-to-end time, trajectories, accepted designs, and subsequent PyRosetta rescoring for classic OpenMM/FASPR and PyRosetta runs on a B200. [Campaign results and downloadable PDBs, CSVs, and workbook](pdl1_miniprotein/README.md) |

For the historical rejection analysis across targets and plots comparing surface and shape scores, see the [technical overview](../technical_overview/FreeBindCraft_Technical_Overview.md#which-filters-rejected-candidates).


