# PDL1 Miniprotein: Head-to-Head Performance Comparison

This folder contains artifacts for a direct comparison between:

- Traditional BindCraft (with PyRosetta; CPU FastRelax and Rosetta metrics)
- FreeBindCraft (PyRosetta bypass; OpenMM relax and open-source metrics)

## Files

- Accepted-design statistics from the two campaigns. [PyRosetta CSV](pdl1_final_design_stats_pyrosetta.csv) · [OpenMM CSV](pdl1_final_design_stats_freebindcraft.csv)
- Ranked accepted structures. [PyRosetta PDBs](PDL1-pyrosetta.zip) · [OpenMM PDBs](PDL1-freebindcraft.zip)
- PyRosetta FastRelax, interface scores, and filter outcomes for the OpenMM designs. [Rescoring workbook](freebindcraft_rosetta_rescore-relax.xlsx)

## Methods (abridged)

- Target: PDL1 example from the original BindCraft repository.
- Traditional pipeline: Traditional pipeline run with default filters and default_4stage_multimer advanced settings.
- FreeBindCraft pipeline: FreeBindCraft, run with --no-pyrosetta flag with default filters and default_4stage_multimer advanced settings.
- Hardware: Single B200-class GPU. Wall-clock times are end-to-end pipeline runtimes, including relax and filtering.
- Rescoring: FreeBindCraft accepted designs were optionally relaxed with PyRosetta FastRelax, then evaluated with Rosetta-native metrics to assess compliance with traditional filter thresholds.

## Results

| Metric | Traditional BindCraft (with PyRosetta) | FreeBindCraft (OpenMM/FASPR) | Comparison |
|--------|----------------------------------------|------------------------------|------------|
| Accepted designs | 101 | 101 | Equivalent |
| Trajectories needed | 144 | 91 | 37% fewer |
| Runtime (B200 GPU) | 33.19 h | 12.25 h | 63% less time |
| Average ipTM | 0.785 | 0.792 | Equivalent |

## Interpretation

- Throughput: FreeBindCraft required fewer trajectories to reach the target number of accepted designs and reduced wall-clock runtime. The difference is attributable to GPU-accelerated OpenMM relaxation and trajectory count.
- Acceptance quality: Mean ipTM values are comparable, indicating similar AlphaFold confidence among accepted designs across both pipelines.
- Rosetta rescoring of FreeBindCraft designs: Approximately 58% satisfied all traditional Rosetta-based filters. Among the ~42% that did not, roughly two-thirds failed hydrogen-bond network assessments and the remainder were marginally below thresholds for surface hydrophobicity or shape complementarity. Differences primarily reflect methodological variance (e.g., area-weighted SASA and sc-rs vs Rosetta implementations) and subtle changes with Rosetta's FastRelax rather than large changes in interface geometry.

## Score agreement on five complexes

FreeBindCraft v1.0.9 scored the first five structures from the [PyRosetta PDL1 archive](PDL1-pyrosetta.zip) on macOS, using CPU poses, PyRosetta seed 42, and `tmol` seed 0. Both engines received the same coordinates. Interface residue and H-bond counts matched on all five. The buried unsatisfied polar-atom counts differed by one on two structures.

| PDL1 structure | Interface residues (both) | Interface H-bonds (both) | Buried unsats, PyRosetta | Buried unsats, `tmol` |
| --- | ---: | ---: | ---: | ---: |
| 1 | 25 | 10 | 3 | 2 |
| 2 | 19 | 7 | 4 | 4 |
| 3 | 18 | 5 | 4 | 4 |
| 4 | 29 | 12 | 4 | 3 |
| 5 | 22 | 11 | 1 | 1 |

Absolute `dG` differences were 0.12–3.66 Rosetta energy units. Compared with PyRosetta, `tmol` reported 1.2–2.1% smaller `dSASA` and 12–22% less negative binder energies.

### Earlier paired scores

The original `tmol` comparison recorded the following values on the same five relaxed structures before v1.0.9. Each pair lists PyRosetta first and `tmol` second. M5 and CUDA label the host where the values were measured. `E` is binder energy, `SC` is shape complementarity, and `nres` counts interface residues.

| Complex | `pyrosetta` `E` / `tmol` `E` | `pyrosetta` `dG` / `tmol` `dG` | `pyrosetta` `dSASA` / `tmol` `dSASA` | `hbonds` (`PR` / `tmol`) | `SC` (`PR` / `tmol`) | `nres` (`PR` / `tmol`) |
|---|---:|---:|---:|---:|---:|---:|
| `1_PDL1_l123_s784666_mpnn3_model2` | -354.10 / -285.42 | -60.09 / -59.89 *(M5)* · -62.13 / -59.89 *(CUDA)* | 2360.20 / 2326.34 | 10 / 10 | 0.59 / 0.58 | 25 / 25 |
| `2_PDL1_l66_s627125_mpnn19_model2` | -179.04 / -148.71 | -55.42 / -55.87 | 1811.86 / 1782.70 | 7 / 7 | 0.73 / 0.71 | 19 / 19 |
| `3_PDL1_l66_s627125_mpnn8_model1` | -174.35 / -152.81 | -48.65 / -48.77 *(M5)* · -48.50 / -48.77 *(CUDA)* | 1742.82 / 1721.09 | 5 / 5 | 0.73 / 0.70 | 18 / 18 |
| `4_PDL1_l123_s784666_mpnn2_model2` | -337.12 / -264.14 | -69.51 / -67.58 *(M5)* · -67.74 / -67.59 *(CUDA)* | 2426.54 / 2375.21 | 12 / 12 | 0.67 / 0.67 | 29 / 29 |
| `5_PDL1_l139_s836274_mpnn19_model1` | -410.01 / -350.81 | -60.47 / -56.81 *(M5)* · -60.27 / -56.81 *(CUDA)* | 2245.44 / 2210.07 | 11 / 11 | 0.66 / 0.64 | 22 / 22 |

The original comparison attributed the binder-energy offset to differences in `beta2016` reference energies and handling of terminal residues such as `ALA:nterm` and `SER:nterm`.

## Notes

- The archived CSVs reflect the pipeline versions used for these campaigns. For current definitions and missing or fixed values, see the [engine comparison](../../technical_overview/FreeBindCraft_Technical_Overview.md#engine-comparison).
- Runtime and trajectory counts can vary with hardware, software stack, and stochastic elements (e.g., MPNN proposals).
