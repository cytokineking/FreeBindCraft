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
`Average_ipSAE`. The fork records trajectory ipSAE, per-model ipSAE and the model average.
When opening older CSVs it migrates headers and preserves existing data.
A newly added column can be empty for a historical row.

## Read the outputs

| Under `design_path` | Contents |
| --- | --- |
| `Trajectory/` | Designed backbones, relaxed structures, clashing and low-confidence trajectories, optional plots, animations and pickles. |
| `MPNN/` | Sequence variants, binder predictions and relaxed complexes. |
| `Accepted/`, `Accepted/Ranked/` | Passing complexes and final rank-prefixed PDBs. |
| `Rejected/` | Rejected structures retained by the run. |
| `trajectory_stats.csv`, `mpnn_design_stats.csv` | Trajectory and sequence/model measurements. |
| `final_design_stats.csv` | Accepted designs updated incrementally during the run (blank `Rank` until finalization rewrites it sorted with `Rank` `1..N` matching `Accepted/Ranked/`; check `.campaign_state.json` `finalized` for completion). |
| `failure_csv.csv`, `rejected_mpnn_full_stats.csv` | Failure counts and rejected-sequence statistics. |

## Resume or finalize

Read `.campaign_state.json` for the invocation status, stop reason, goal and finalization state.
After interruption, repeat the command with the same settings and output path.
The campaign ledger reconciles stale in-flight claims with persisted outputs.
For CPU-only ranking of an existing run, invoke (or use `./run_apple_silicon.sh` on Apple Silicon):

```bash
python bindcraft.py --settings settings_target/my_target.json --finalize-only --rank-by ipSAE
```

Sidecar telemetry is on by default for active campaign runs (`--finalize-only` exits before
recorder initialization). Active invocations write process and device events to
`<design_path>/telemetry/<invocation_id>/*.jsonl`. Set `BINDCRAFT_TELEMETRY=0` to disable it.

## Inspect campaign outcomes

Use `extras/analyze_bindcraft_rejections.py` to count which thresholds removed candidates.
Use `extras/rescore_accepted_with_rosetta.py` in a PyRosetta environment to score
accepted structures and optionally apply FastRelax before comparison.
[Post-run commands](reference.md#utilities)
