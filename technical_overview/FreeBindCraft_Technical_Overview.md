# FreeBindCraft technical overview

FreeBindCraft uses the BindCraft design and prediction pipeline with three choices for relaxation and interface scoring. The engine determines which measurements are available to filters and what a value in the design CSV means. [Choosing a backend](../README.md#choose-a-backend) · [Benchmark data and methods](../performance_data/README.md)

## Engine comparison

| Metric or capability | PyRosetta | `tmol` | OpenMM (`--no-pyrosetta`) |
| --- | --- | --- | --- |
| PyRosetta license for commercial use | Required | Runs without PyRosetta | Runs without PyRosetta |
| Structure relaxation | Rosetta CPU FastRelax, `beta_nov16` | `beta2016` FastRelax with `KinematicRelaxMinimizer`, supports batches | OpenMM Amber14 + OBC2, followed by FASPR repacking |
| `Binder_Energy_Score` | Rosetta `TotalEnergyMetric` on binder residues in the complex | Sum of binder residue energies in the complex | Fixed at `-1.0` |
| `dG`, `dG/dSASA` | `InterfaceAnalyzerMover` with separated-state repacking | Bound minus separated energy with interface repacking, normalized by area for the ratio | Fixed at `-10.0` and `0.0` |
| `n_InterfaceHbonds`, `InterfaceHbondsPercentage` | `InterfaceAnalyzerMover` | Cross-interface H-bonds scored by pair energy and donor–H···acceptor geometry | Fixed at 5 and 60.0% |
| `ShapeComplementarity` | Rosetta SC | `sc-rs` | `sc-rs` |
| `dSASA`, `Interface_SASA_%`, `Surface_Hydrophobicity` | Rosetta SASA and `LayerSelector` | FreeSASA or Biopython, area-weighted hydrophobicity | Same as `tmol` |
| `n_InterfaceResidues`, `InterfaceAAs`, `Interface_Hydrophobicity` | Biopython binder contacts within 4.0 Å | Same as PyRosetta | Same as PyRosetta |
| `PackStat` | Rosetta `InterfaceAnalyzerMover` | Missing | Missing |
| `n_InterfaceUnsatHbonds`, `InterfaceUnsatHbondsPercentage` | Rosetta `BuriedUnsatHbonds` with DAlphaBall | Unsatisfied polar heavy atoms buried in the complex and exposed upon separation | Both missing |
| Alignment and binder RMSDs | Rosetta `AlignChainMover` and `RMSDMetric` | Biopython Cα superposition and unaligned RMSD | Same as `tmol` |

FreeBindCraft and its dependencies carry separate licenses. [FreeBindCraft license](../LICENSE) · [Third-party notices](../THIRD_PARTY_LICENSES.md)

## Reading scores and filters

- A missing measurement is `None` in scoring results and blank in the CSV. Final filters skip missing values and disabled thresholds. An active threshold rejects NaN or infinity. Model averages use finite values and stay blank when none are available. OpenMM’s five fixed numbers are evaluated against active thresholds like other numeric values.
- Early AF2 filters use rounded per-model scores and the configured threshold direction. For PyRosetta and `tmol`, each interface H-bond percentage is `100 × count / n_InterfaceResidues`. An empty interface gives a missing percentage.
- The default filters cap `n_InterfaceUnsatHbonds` at four for model 1, model 2, and the model average. The default and relaxed miniprotein and peptide presets leave `5_InterfaceUnsatHbondsPercentage` disabled and use an upper bound if it is enabled. [Filter presets](../settings_filters/)
- All three backends report `Interface_SASA_%` as `100 × total interface dSASA / binder SASA in the complex`. Interface secondary structure and `i_pLDDT` use contacts identified on the relaxed model to select residues on the corresponding unrelaxed structure.

## tmol relaxation and scoring

A persistent worker runs PyTorch and `tmol` in a separate process from JAX. Linux CUDA uses `$CONDA_PREFIX/tmol-venv`. Apple Silicon uses CPU poses with MPS offload in `.venv-metaljax`. The worker communicates over JSON lines on stdin/stdout and sends diagnostics to stderr. It retries a disconnected process once and clears temporary allocations between requests. [tmol](https://github.com/RosettaCommons/tmol) · [Worker implementation](../functions/tmol_worker.py) · [Worker interface](../functions/tmol_utils.py)

FastRelax applies mainchain coordinate constraints, then restores the original `beta2016` repulsion and constraint weights before scoring. Two or more passing AF2 validation models for one candidate can relax in a single `PoseStack`. The worker handles concatenated target chains when the starting PDB and target chains are supplied, aligns Cα atoms to the input, and restores the B-factors.

The energy calculation includes every non-binder chain on the target side. For a covalent bond across the interface, the worker scores the separated target and binder independently. If that calculation fails, `dG` and `dG/dSASA` are missing. The ratio is `100 × dG / dSASA`. A missing area leaves the ratio blank. A measured zero area gives zero when `dG` is available. Cross-interface H-bonds must pass the residue-pair energy cutoff (default −0.1) and the donor–H···acceptor geometry check. [Score agreement on five PDL1 complexes](../performance_data/pdl1_miniprotein/README.md#score-agreement-on-five-complexes)

### Worker settings and fallbacks

Selecting `--backend tmol` requires an available installation. By default, a failed batch retries one pose at a time. A failed single-pose relaxation falls back to OpenMM. If the scoring worker fails, the run keeps the geometry scores and OpenMM values in the comparison table.

| Setting | Effect |
| --- | --- |
| `BINDCRAFT_TMOL_PERSISTENT=0` | Start a worker for each call. The default reuses the worker across calls. |
| `BINDCRAFT_TMOL_DEVICE` | Select `auto`, `cpu`, or `cuda`. |
| `BINDCRAFT_TMOL_TIMEOUT_SECONDS` | Set a positive finite worker request timeout in seconds. The default is unset. |
| `BINDCRAFT_TMOL_NO_FALLBACK=1` | Propagate batch, single-pose, and scoring worker errors. |
| `BINDCRAFT_STRICT_BACKEND=1` | Propagate those errors and also fail if PyRosetta is selected and cannot start. |

On CUDA, selecting `tmol` defaults `XLA_PYTHON_CLIENT_MEM_FRACTION` to `0.70` unless an explicit XLA memory fraction or preallocation setting is present. The coordinator can assign a separate fraction to each packed worker. [Multi-GPU settings](../docs/campaigns.md#multi-gpu-execution)

## OpenMM relaxation

PDBFixer prepares the structure. OpenMM minimizes it with Amber14, OBC2 implicit solvent, and progressively weaker backbone restraints. The first two stages use short MD shakes. Extra clash repulsion is opt-in. The pipeline keeps the latest finite minimized stage, attempts FASPR side-chain repacking, adds hydrogens, and performs a short final minimization. It aligns the result to the input and restores the B-factors. [OpenMM implementation](../functions/pr_alternative_utils.py) · [FASPR](https://github.com/tommyhuangthu/FASPR)

OpenMM starts a fresh subprocess per relaxation. The Linux installer and Docker image select CUDA. The Apple launcher defaults to OpenCL. A child process that crashes or copies the input as a fallback can trigger up to three attempts in total. A final nonzero exit raises an error. A final input-copy fallback leaves the unrelaxed structure at the output path. [OpenMM logging and debug files](../docs/campaigns.md#openmm-logs)

## PyRosetta startup

In noninteractive runs, selecting `--backend pyrosetta` or omitting the backend flag loads PyRosetta on demand. By default, an unavailable package or an initialization failure falls back to OpenMM. Use `BINDCRAFT_STRICT_BACKEND=1` to stop on that failure. Bare Linux containers need system `libgfortran5` for DAlphaBall. [Linux installation](../installation/README.md)

## Geometry and structure comparisons

### Surface area and hydrophobicity

The two PyRosetta-free engines sum the solvent-accessible area buried on the target and binder upon complex formation. FreeSASA uses the bundled NACCESS-style classifier when available, with a Biopython Shrake–Rupley fallback. When both calculations fail, the SASA metrics are missing. [FreeSASA](https://github.com/mittinatten/freesasa) · [Biopython](https://biopython.org)

PyRosetta counts the fraction of residues in its surface layer that are hydrophobic. The PyRosetta-free backends divide the exposed area of hydrophobic residues (`ACFGILMPVWY`) by the total SASA of the isolated binder. A partially buried residue contributes in proportion to its exposed area. In the comparison below, FreeSASA agreed closely with PyRosetta on buried area, and the Biopython estimates were slightly higher on average.

<p align="center">
  <img src="./Biopython-FreeSasa-vs-PyRosetta.png" alt="dSASA: Biopython and FreeSASA vs PyRosetta" width="900" />
</p>
<p align="center"><em>dSASA comparisons: Biopython (left) and FreeSASA (right) versus PyRosetta.</em></p>

<p align="center">
  <img src="./surface-hydrophobicity-comparison.png" alt="Surface hydrophobicity: FreeBindCraft vs PyRosetta" width="700" />
</p>
<p align="center"><em>Surface hydrophobicity: area-weighted SASA (FreeBindCraft) vs Rosetta layer‑based exposure.</em></p>

### Shape complementarity

The `sc-rs` executable computes the Lawrence–Colman shape-complementarity statistic on a scale of 0–1. The backends check `SC_RS_BIN` and `SC_BIN` first, then bundled executables, then `PATH`. They warn and leave the score missing if the binary is unavailable, times out, exits with an error, or returns no finite score in range. The comparison below shows agreement with Rosetta on the measured structures. [sc-rs](https://github.com/cytokineking/sc-rs)

<p align="center">
  <img src="./scrs-vs-pyrosetta.png" alt="Shape Complementarity: sc-rs vs PyRosetta" width="700" />
</p>
<p align="center"><em>Shape complementarity comparison: sc-rs versus PyRosetta.</em></p>

### Binder contacts and structural checks

A KD-tree search identifies binder residues with atoms within 4.0 Å of a target atom. These contacts determine the interface residue count and amino acid composition. The PyRosetta-free backends use Biopython for Cα alignment and unaligned RMSDs. [Contact and RMSD implementation](../functions/biopython_utils.py)

## Which filters rejected candidates

The historical analysis covered roughly 20,000 trajectories and 400,000 MPNN sequence variants. It informed the choice of geometry measurements for the classic OpenMM workflow.

- ~88.65% of MPNN variants fail base AlphaFold metrics and are rejected before any PyRosetta scoring is involved.
- An additional ~1.63% of MPNN variants violate additional AlphaFold metrics, yielding a total of >90% of rejections being driven by AlphaFold metrics alone.
- Structural agreement checks (e.g., hotspot/binder RMSDs): ~1.66% of rejections.
- Interface amino acid composition (e.g., excessive Lys or Met residues) accounted for ~0.20 of rejections.
- Surface hydrophobicity: ~3.89% of rejections.
- Shape complementarity (SC): ~0.74% of rejections.
- Hydrogen-bond network quality (mostly “unsatisfied H-bonds”): ~3.23% of rejections.
- Interface energetic/size thresholds (e.g., dG, dSASA) were negligible drivers (only one observed rejection across these runs).

These comparisons concern computational scores and filter outcomes. The analysis did not measure experimental binding or the wet-lab impact of changing backends. [PDL1 campaign results and rescoring](../performance_data/pdl1_miniprotein/README.md)

To reproduce the rejection breakdown, run the analysis from the repository root against a run directory. The first command uses the bundled default filters. The second reads the filter recorded in each design’s `Filters` column.

```bash
python extras/analyze_bindcraft_rejections.py --input-dir /path/to/run \
  --filter-mode custom --filters-path settings_filters/default_filters.json
python extras/analyze_bindcraft_rejections.py --input-dir /path/to/run --filter-mode design
```

The script writes `rejection_breakdown.csv` with fractions by filter family and `annotated_rejections.csv` with row-level flags. [Rejection-analysis specification](../extras/bindcraft_rejection_analysis_spec.md)
