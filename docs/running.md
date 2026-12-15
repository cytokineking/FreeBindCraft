# Running a campaign

## Prepare the target

Start with a target PDB and retain the chains and structural context relevant to the interface.
Removing distant domains reduces the target-plus-binder length processed by AlphaFold.
Inspect the resulting chain IDs and residue numbers before specifying hotspots.
Run commands from the checkout root so that the bundled relative paths resolve.

Create a target JSON using the seven keys in [the Ubiquitin example](../settings_target/ubiquitin_apple_small.json).

| Key | Value |
| --- | --- |
| `starting_pdb` | Path to the prepared target PDB, visible inside the execution environment. |
| `chains` | Target chain IDs, e.g. `"A"` or `"A,B"`. |
| `target_hotspot_residues` | A residue, range or chain-qualified list such as `"A44,B20-25"`. Use `null` for an unrestricted site. |
| `lengths` | Inclusive minimum and maximum binder lengths. Equal values fix the length. |
| `binder_name` | Prefix for trajectory and sequence identifiers. |
| `number_of_final_designs` | Campaign goal in accepted designs. Multiple MPNN variants can pass from one trajectory. |
| `design_path` | Writable output directory. Use a fresh directory for a different target or protocol. |

The bundled PDL1 settings use the container path `/root/software/pdl1/`.
Copy that JSON and change `design_path` for a native run.

## Select the design and filter presets

The advanced JSON selects the design schedule, model settings, MPNN sampling and output retention.
The filters JSON selects thresholds for trajectory and sequence assessment.
The interactive wizard groups binders of 8–30 residues as peptides and lengths of 31 or more as miniproteins.

| Design | Advanced family in `settings_advanced/` | Filter family in `settings_filters/` |
| --- | --- | --- |
| Miniprotein | `default_4stage_multimer*` or `betasheet_4stage_multimer*` | `default_filters.json` or `relaxed_filters.json` |
| Peptide | `peptide_3stage_multimer*` | `peptide_filters.json` or `peptide_relaxed_filters.json` |

Use the flexible, hard-target and MPNN variants where available for the selected family.
Inspect the actual JSON before changing loss weights or enabling optional outputs.
The upstream BindCraft v1.5.2 guide defines the full advanced settings and weight glossary.
[Advanced settings](https://github.com/martinpacesa/BindCraft/tree/v1.5.2#advanced-settings)

### Preset differences from upstream

- The 16 four-stage presets set `greedy_percentage` to 1. Upstream uses 5.
- Four filter presets set `5_InterfaceUnsatHbondsPercentage.higher` to `false`.
  Its threshold is `null`, so that particular test is inactive.
- The two `*_apple_small.json` target files pair with `apple_silicon_small.json`
  (PDL1) or `apple_silicon_ubiquitin_small.json`. These four files form two single-trajectory smoke runs.

## Start the job

For guided setup, run `python bindcraft.py --interactive` on Linux or `./run_apple_silicon.sh --interactive` on Apple Silicon. Select the PDB, output path,
chains, lengths and presets. Review the backend and ranking choices before confirming.
For batch use, pass the target JSON explicitly (use `./run_apple_silicon.sh` in place of `python -u bindcraft.py` on Apple Silicon so the virtualenv and native DSSP/FASPR binaries are wired automatically):

```bash
python -u bindcraft.py --settings settings_target/my_target.json \
  --advanced settings_advanced/default_4stage_multimer.json \
  --filters settings_filters/default_filters.json --backend tmol
```

Use `--max-attempts N` to bound **new** trajectories in this invocation, including rejections.
The advanced preset's `max_trajectories` applies across the campaign.
Trajectory length-block caching (`--trajectory-cache`) is enabled by default so campaigns reuse compiled AlphaFold2 models across trajectories of similar length.
When you explore a range of binder lengths (for example, `65–150` residues), FreeBindCraft can also group nearby lengths into shared padded shapes to reduce startup compilation delays while writing saved structures with the exact requested residue counts; the amount of reuse depends on your hardware, design protocol, and length range.
On eligible Apple Silicon hosts and single-worker NVIDIA GPUs with `≥ 40 GiB` total VRAM (and `≥ 3 GiB` free headroom, without an active NVIDIA MPS daemon), `tmol` relaxation and interface scoring run in the background alongside validation and the start of the next trajectory.
Set `--attempts-per-length` and `--accepted-per-length` to control when to visit another length (the accepted count is checked after each trajectory).
Pass `--no-trajectory-cache` to sample binder lengths randomly on every trajectory while shared model caches remain active, or run `--warmup-only` once with persistent disk caching enabled to pre-compile configured design, validation, and base target-fixed ProteinMPNN shapes before launching workers (when `mpnn_fix_interface=true` without static-mask MPNN, trajectories with distinct interface-residue counts still compile lazily).

## Interpret the filters and rank

A filter with `higher: true` requires a value at or above its threshold.
With `higher: false` the threshold is an upper bound. A null threshold disables that check.
Average and numbered fields refer to the aggregate and individual prediction models.

PyRosetta measures surface hydrophobicity by counting hydrophobic surface-layer residues.
The two PyRosetta-free engines weight by exposed binder surface area.
With tmol, a missing PackStat skips that check; if a tmol scoring call errors without
`BINDCRAFT_TMOL_NO_FALLBACK=1`, fallback returns the five OpenMM placeholders and omits buried
unsatisfied H-bond metrics. With OpenMM, some fields are missing and five fixed placeholders
can satisfy thresholds without measuring the intended property.
Read the exact values before comparing pass rates across engines. [Metric contract](reference.md#backend-metrics)

By default final designs are ranked by `Average_i_pTM`. Pass `--rank-by ipSAE` to sort by
`Average_ipSAE`, or `--mol1` / `--rank-by mol1` to validate accepted complexes with Mol-1
and rank by `Mol1_Interface_ipTM` ([Optional Mol-1 validation and ranking](#optional-mol-1-validation-and-ranking)).
The fork records trajectory ipSAE, per-model ipSAE and the model average.
When opening older CSVs it migrates headers and preserves existing data.
A newly added column can be empty for a historical row.

## Read the outputs

| Under `design_path` | Contents |
| --- | --- |
| `Trajectory/` | Designed backbones, relaxed structures, clashing and low-confidence trajectories, optional plots, animations and pickles. |
| `MPNN/` | Sequence variants, binder predictions and relaxed complexes. |
| `Accepted/`, `Accepted/Ranked/` | Passing complexes and final rank-prefixed PDBs. |
| `Mol1/` | Optional Mol-1 validation outputs (`mol1_scores.csv`, `predictions/`, `target_manifest.json`, `templates/`, `msas/`). |
| `Rejected/` | Rejected structures retained by the run. |
| `trajectory_stats.csv`, `mpnn_design_stats.csv` | Trajectory and sequence/model measurements. |
| `final_design_stats.csv` | Accepted designs updated incrementally during the run (blank `Rank` until finalization rewrites it sorted with `Rank` `1..N` matching `Accepted/Ranked/`; includes 13 left-joined `Mol1_*` columns when `Mol1/mol1_scores.csv` exists; check `.campaign_state.json` `finalized` for completion). |
| `failure_csv.csv`, `rejected_mpnn_full_stats.csv` | Failure counts and rejected-sequence statistics. |

## Resume or finalize

Read `.campaign_state.json` for the invocation status, stop reason, goal and finalization state.
After interruption, repeat the command with the same settings and output path.
The campaign ledger reconciles stale in-flight claims with persisted outputs.
For CPU-only ranking of an existing run, invoke (or use `./run_apple_silicon.sh` on Apple Silicon):

```bash
python bindcraft.py --settings settings_target/my_target.json --finalize-only --rank-by ipSAE
```

`--finalize-only` (including `--finalize-only --rank-by mol1`) is **strictly CPU-only and network-free**: it only re-gates and ranks existing `Mol1/mol1_scores.csv` rows and never calls `cf-af3` or the MSA server. Use `python3 extras/rescore_accepted_with_mol1.py` to generate or replace Mol-1 predictions.

Sidecar telemetry is on by default for active campaign runs (`--finalize-only` exits before
recorder initialization). Active invocations write process and device events to
`<design_path>/telemetry/<invocation_id>/*.jsonl`. Set `BINDCRAFT_TELEMETRY=0` to disable it.

## Optional Mol-1 validation and ranking

FreeBindCraft supports opt-in orthogonal structure validation of accepted designs with
[Mol-1](https://github.com/molence/Mol-1) (Molence Bio; [arXiv:2612.08103](https://arxiv.org/abs/2612.08103)) via Sergey Ovchinnikov’s native C++/CUDA/Metal `cf-af3` executable ([`colabfold-cuda`](https://github.com/sokrypton/colabfold-cuda) on Linux
NVIDIA CUDA or [`colabfold-metal`](https://github.com/sokrypton/colabfold-metal) on Apple Silicon Metal), adding **zero PyTorch
dependency** to FreeBindCraft. Docker images do not pre-bundle `cf-af3` (run Mol-1
natively or bind-mount `cf-af3` and its weights cache into the container).

### One-time setup

Build `cf-af3` from a pinned tested upstream revision and pre-fetch Mol-1 weights
(cached in `~/.cache/localfold` by default, or pass `--weights-dir DIR` and set
`LOCALFOLD_WEIGHTS_DIR` or `--mol1-weights-dir DIR`):

```bash
bash extras/install_colabfold_af3.sh
```

On GPU-less HPC login/build nodes where `nvidia-smi` reports no GPU, pass target CUDA SM
architectures explicitly (for example, `--archs "80 89 90 120"`). Use `--ref REF` to
override the pinned upstream commit/branch/tag, `--skip-weights` to skip downloading
weights during the build, or `--force` to overwrite an unmanaged pre-existing `cf-af3`
in `--bin-dir`.

### Run a campaign with Mol-1

Enable Mol-1 co-folding with `--mol1` (which also defaults `--rank-by` to `mol1` unless
another metric is explicitly chosen; use `./run_apple_silicon.sh` on Apple Silicon):

```bash
python bindcraft.py -s settings_target/my_target.json --mol1
```

Use `--mol1-bin PATH` (or `CF_AF3_BIN` / `BINDCRAFT_MOL1_BIN`) to point to an explicit
`cf-af3` binary, `--mol1-weights-dir DIR` (or `LOCALFOLD_WEIGHTS_DIR`) to select the
weights cache, and `--mol1-force` to recompute cached `Mol1/` predictions.

By default, FreeBindCraft builds a normalized target structural template
(`Mol1/templates/target_template.pdb`) and runs a **single cached target-only MSA search**
(`Mol1/msas/target_<chain>.a3m`): at most one API request per unique target chain with
`>= 15` residues (identical homomeric chains reuse one search; short peptide chains
`< 15` residues remain single-sequence). **De novo binder sequences are never sent** to an
MSA server in either mode.

- **Sequence privacy (`--no-msa` / `--mol1-no-msa`):** Disables the target-only MSA
  search so **zero target sequences** (and zero binder sequences) are ever sent to any
  MSA server, using target template conditioning instead. Alternatively, pass
  `--mol1-msa-server URL` (or `BINDCRAFT_MOL1_MSA_SERVER`) to query a private MMseqs2
  server.
- **Air-gapped compute nodes:** Truly air-gapped execution requires both
  `--no-msa` / `--mol1-no-msa` **and** pre-fetched Mol-1 weights staged ahead of time via
  `bash extras/install_colabfold_af3.sh` (in `LOCALFOLD_WEIGHTS_DIR` /
  `--mol1-weights-dir` or `~/.cache/localfold`).

### Pose gating, 3-tier ranking, and switching metrics

Mol-1 scores each accepted complex across `--mol1-samples` diffusion samples (default `5`,
with `--mol1-recycles 19` = 20 trunk passes):

- **`Mol1_Interface_ipTM`** is mean-averaged across all `N` samples (each sample's
  `max_{t<K} 0.5 * (chain_pair_iptm[K][t] + chain_pair_iptm[t][K])` across the `K` target chains), and
  **`Mol1_Best_Interface_ipTM`** records the maximum across samples.
- **`Mol1_Binder_RMSD`** (target-aligned binder Cα RMSD against the accepted AF2 complex;
  default cutoff `--mol1-max-rmsd 2.5` Å, `<= 0` disables pose gating) and
  **`Mol1_has_clash`** are evaluated on the top-ranked Mol-1 structure (`<design>.cif`).

Designs are ordered in three strict tiers:

1. **Tier 0 (`ok`):** Clash-free (`Mol1_has_clash == 0`) designs passing the pose gate,
   sorted by mean `Mol1_Interface_ipTM` descending.
2. **Tier 1 (`pose_mismatch`, then `clash`):** Valid predictions disqualified by binder
   RMSD or steric clash.
3. **Tier 2 (`failed` / unscored):** Designs missing a valid Mol-1 score, ordered by AF2
   `Average_i_pTM` descending.

`Accepted/` AF2 PDBs and `mpnn_design_stats.csv` remain untouched. You can switch the
active ranking non-destructively at any time, or re-gate cached Mol-1 predictions under a
new `--mol1-max-rmsd` cutoff without re-folding on GPU (`--finalize-only --rank-by mol1`
is strictly CPU-only and network-free: it re-gates and ranks existing
`Mol1/mol1_scores.csv` rows and never calls `cf-af3` or the MSA server; use
`extras/rescore_accepted_with_mol1.py` to generate or replace predictions):

```bash
python bindcraft.py -s settings_target/my_target.json --finalize-only --rank-by i_pTM
python bindcraft.py -s settings_target/my_target.json --finalize-only --rank-by ipSAE
python bindcraft.py -s settings_target/my_target.json --finalize-only --rank-by mol1 --mol1-max-rmsd 3.0
```

### Inline scoring, catch-up, and post-hoc rescoring

During design runs, opportunistic **inline** Mol-1 scoring runs immediately after a design
is accepted when memory headroom is sufficient (VRAM-gated and fail-open on high-VRAM
single-worker non-MPS NVIDIA GPUs and `>= 64 GiB` Apple Silicon hosts; override via
`BINDCRAFT_MOL1_INLINE=auto|0|1`). If a worker defers inline scoring—including under
multi-worker GPU packing or active NVIDIA MPS—guaranteed **post-worker catch-up** scores
all remaining accepted designs once design workers exit and release GPU memory.
Budget-exhausted incomplete campaigns (`max_attempts`, `max_trajectories`,
`low_acceptance_rate`) run post-worker Mol-1 catch-up automatically. Runs aborted via
`Ctrl-C` / `SIGINT` / SLURM `SIGTERM` or a worker crash preserve any already-completed
inline scores in `Mol1/mol1_scores.csv` and can be finished anytime with
`python3 extras/rescore_accepted_with_mol1.py`.

To score or re-score accepted designs from an already-completed or interrupted campaign,
run `python3 extras/rescore_accepted_with_mol1.py` ([Utilities](reference.md#utilities)).

## Inspect campaign outcomes

Use `extras/analyze_bindcraft_rejections.py` to count which thresholds removed candidates.
Use `extras/rescore_accepted_with_rosetta.py` in a PyRosetta environment to score
accepted structures and optionally apply FastRelax before comparison.
Use `extras/rescore_accepted_with_mol1.py` to run post-hoc Mol-1 co-folding validation and
re-ranking on an existing campaign directory.
[Post-run commands](reference.md#utilities)
