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

For guided setup, run `python bindcraft.py --interactive` on Linux / Cloud TPU or `./run_apple_silicon.sh --interactive` on Apple Silicon. Select the PDB, output path,
chains, lengths and presets. Review the backend and ranking choices before confirming.
For batch use, pass the target JSON explicitly (use `./run_apple_silicon.sh` in place of `python -u bindcraft.py` on Apple Silicon so the virtualenv and native DSSP/FASPR binaries are wired automatically; on Google Cloud TPU, select `--backend tmol` or `--backend pyrosetta`, as OpenMM is not supported on TPU):

```bash
python -u bindcraft.py --settings settings_target/my_target.json \
  --advanced settings_advanced/default_4stage_multimer.json \
  --filters settings_filters/default_filters.json --backend tmol
```

Use `--max-attempts N` to bound **new** trajectories in this invocation, including rejections.
The advanced preset's `max_trajectories` applies across the campaign.
Binder lengths are sampled uniformly from the configured target range on every trajectory, while resident AlphaFold2 design/validation runtimes and shared parameter, optimizer, and ProteinMPNN caches stay active automatically.
When exploring a range of binder lengths (for example, `65–150` residues), adaptive length padding (`FREEBINDCRAFT_PAD_DESIGN=auto`, `FREEBINDCRAFT_PAD_VALIDATION=auto`) groups nearby lengths into a small set of shared padded shapes on CUDA, Cloud TPU, and Apple Silicon Metal (`4stage`, `3stage`, `2stage`, and `greedy` protocols) to avoid repeated recompilation while writing saved structures with the exact requested residue counts.
On eligible NVIDIA GPUs, in-process `jax.vmap` batched validation automatically evaluates small complexes and monomer folds (`N <= 128`) in batches (`B=10` on `>= 48 GiB`, `B=5` on `< 48 GiB`); on solo-worker Apple Silicon Macs (`MetalJAX 0.11.9+fbc8` / `fbc7`, `>= 64 GiB` unified memory), native T-batched validation (`B=2` complex / `B=10` monomer) and solo-worker batched design (`T=4` for `N <= 256`; set `FREEBINDCRAFT_METAL_DESIGN_BATCH=0` to run scalar `T=1`) activate automatically.
On eligible Apple Silicon hosts, Cloud TPU VMs (async CPU `tmol`), and single-worker NVIDIA GPUs with `≥ 40 GiB` total VRAM (and `≥ 3 GiB` free headroom, without an active NVIDIA MPS daemon), `tmol` relaxation and interface scoring run in the background alongside validation and the start of the next trajectory.
On Linux with `--backend pyrosetta`, FreeBindCraft automatically runs PyRosetta relaxation and scoring across a parallel CPU worker pool (`--pyrosetta-workers auto`, scaling with available CPUs/cgroup quota and RAM; pass `--pyrosetta-workers 0` to run sequentially), launching parallel waves in stock ProteinMPNN order so selection matches sequential BindCraft without AF2 proxy bias. On Linux NVIDIA GPUs with `--backend openmm`, relaxation defaults to `FASPR` side-chain repacking followed by native CUDA Amber99SB minimization (`omm-cuda`) when available and falls back automatically to legacy Python OpenMM otherwise (pass `--relax-backend legacy` to force legacy `ff14SB + OBC2 + FASPR`).
Empirical trajectory early exit (`--early-exit safe` by default) stops near-zero-probability trajectories at Step 75 while protecting β-sheet-flagged 4-stage trajectories and automatically stepping down or disabling itself on flexible, 4-stage interface-redesign, β-sheet, peptide-MPNN, and filterless presets; pass `--early-exit balanced` for faster 5-checkpoint pruning, `--early-exit shadow` to audit decisions in `early_exit_shadow.jsonl`, or `--early-exit off` to disable it ([early-exit methodology and guardrails](early_exit.md)).
Run `--warmup-only` once with persistent disk caching enabled to pre-compile configured design, validation, and base target-fixed ProteinMPNN shapes before launching workers (when `mpnn_fix_interface=true` without static-mask MPNN, trajectories with distinct interface-residue counts still compile lazily).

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

By default (when `--mol1` is off), final designs are ranked by `Average_i_pTM` and each backbone stops once `max_mpnn_sequences` (default `2`) pass filters in ProteinMPNN order. Pass `--screen-all-mpnn` on any backend to screen all ProteinMPNN variants with AF2 first and relax in descending `--rank-by` order (`Average_i_pTM` with `ipSAE` tie-break, or `Average_ipSAE` when `--rank-by ipSAE` is set) until `max_mpnn_sequences` pass filters.

**Choosing `--screen-all-mpnn` (time vs. quality trade-offs):**

| Workflow | Default | Time impact | Design-quality trade-off |
| --- | --- | --- | --- |
| **Stock order** *(no `--mol1`)* | Default | Baseline | Stops at the first `max_mpnn_sequences` filter-passing clones in ProteinMPNN order without biasing toward AF2-only `i_pTM`. |
| **`--screen-all-mpnn`** *(no `--mol1`)* | Opt-in | Small overhead (`~0.32 s` per extra AF2 screen on RTX PRO 6000; observed `−3.5%` wall on `openmm` and `+4.6%` on `tmol` in a 20-attempt PD-L1 run; `pyrosetta` not yet measured head-to-head; see [MPNN/Mol-1 benchmarks](../performance_data/README.md#full-pool-mpnn-screening---screen-all-mpnn-and-per-backbone-mol-1-selection)) | Lifts accepted AF2 `i_pTM` (`+0.04–0.05`) and `ipSAE` (`+0.05–0.08`) by relaxing the strongest AF2 variants per backbone first. Does **not** improve orthogonal Mol-1 pose agreement on its own. |
| **`--mol1`** *(pool selection)* | `--screen-all-mpnn` **on** | Relaxes/filters all AF2-passing variants + `~3.1 s/design` batched Mol-1 (`RTX PRO 6000`) | Compares every filter-passing variant per backbone with Mol-1 (`≤ 2.5 Å`, clash-free first, then `Mol1_Interface_ipTM`); lifted pose-consistent hits from `9/20` (stock) and `6/20` (AF2 `i_pTM`) to `15/20` across 10 multi-passer backbones (cross-model agreement, not wet-lab binding). Pass `--no-screen-all-mpnn` for fast validate-only scoring of kept stock designs. |

Pass `--rank-by ipSAE` to sort by `Average_ipSAE`, or `--mol1` / `--rank-by mol1` to compare all filter-passing variants per backbone with Mol-1 and rank by `Mol1_Interface_ipTM` ([Optional Mol-1 selection, validation and ranking](#optional-mol-1-validation-and-ranking)).
The fork records trajectory ipSAE, per-model ipSAE and the model average.
When opening older CSVs it migrates headers and preserves existing data.
A newly added column can be empty for a historical row.

## Read the outputs

| Under `design_path` | Contents |
| --- | --- |
| `Trajectory/` | Designed backbones, relaxed structures, clashing and low-confidence trajectories, optional plots, animations and pickles. |
| `MPNN/` | Sequence variants, binder predictions and relaxed complexes. |
| `Accepted/`, `Accepted/Ranked/` | Passing complexes and final rank-prefixed PDBs. |
| `Mol1/` | Optional Mol-1 outputs (`mol1_scores.csv`, `predictions/`, `Pool/` per-backbone staging, `target_manifest.json`, `templates/`, `msas/`). |
| `Rejected/` | Rejected structures retained by the run. |
| `trajectory_stats.csv`, `mpnn_design_stats.csv` | Trajectory and sequence/model measurements. |
| `final_design_stats.csv` | Accepted designs updated incrementally during the run (blank `Rank` until finalization rewrites it sorted with `Rank` `1..N` matching `Accepted/Ranked/`; includes 18 left-joined `Mol1_*` columns when `Mol1/mol1_scores.csv` exists; check `.campaign_state.json` `finalized` for completion). |
| `failure_csv.csv`, `rejected_mpnn_full_stats.csv` | Failure counts and rejected-sequence statistics. |
| `early_exit_shadow.jsonl` | Read-only early-exit audit log written when running `--early-exit shadow`. |

## Resume or finalize

Read `.campaign_state.json` for the invocation status, stop reason, goal and finalization state.
After interruption, repeat the command with the same settings and output path.
The campaign ledger reconciles stale in-flight claims with persisted outputs.
For CPU-only ranking of an existing run, invoke (or use `./run_apple_silicon.sh` on Apple Silicon):

```bash
python bindcraft.py --settings settings_target/my_target.json --finalize-only --rank-by ipSAE
```

`--finalize-only` (including `--finalize-only --rank-by mol1`) is **strictly CPU-only and network-free**: it only re-gates and ranks existing `Mol1/mol1_scores.csv` rows and never calls `cf-af3` or the MSA server (if a `--mol1` run stopped with pending per-backbone pools, `--finalize-only` warns, ranks currently accepted designs, and leaves the pending pools resumable). Use `python3 extras/rescore_accepted_with_mol1.py` to generate or replace Mol-1 predictions on accepted designs.

Sidecar telemetry is on by default for active campaign runs (`--finalize-only` exits before
recorder initialization). Active invocations write process and device events to
`<design_path>/telemetry/<invocation_id>/*.jsonl`. Set `BINDCRAFT_TELEMETRY=0` to disable it.

## Optional Mol-1 validation and ranking

FreeBindCraft supports opt-in orthogonal structure validation of accepted designs with
[Mol-1](https://github.com/molence/Mol-1) (Molence Bio; [arXiv:2612.08103](https://arxiv.org/abs/2612.08103)) via Sergey Ovchinnikov’s native C++/CUDA/Metal `cf-af3` executable ([`colabfold-cuda`](https://github.com/sokrypton/colabfold-cuda) on Linux
NVIDIA CUDA or [`colabfold-metal`](https://github.com/sokrypton/colabfold-metal) on Apple Silicon Metal), and on Google Cloud TPU via the vendored JAX/Pallas `functions/mol1_tpu/` backend paired with [`colabfold-cpp`](https://github.com/sokrypton/colabfold-cpp) featurization (`--tpu`), adding **zero PyTorch
dependency** to FreeBindCraft. Docker images do not pre-bundle `cf-af3` (run Mol-1
natively or bind-mount `cf-af3` and its weights cache into the container).

### One-time setup

Build `cf-af3` from a pinned tested upstream revision and pre-fetch Mol-1 weights
(cached in `~/.cache/localfold` by default, or pass `--weights-dir DIR` and set
`LOCALFOLD_WEIGHTS_DIR` or `--mol1-weights-dir DIR`):

```bash
bash extras/install_colabfold_af3.sh                # Linux NVIDIA CUDA or Apple Silicon Metal
bash extras/install_colabfold_af3.sh --tpu          # Google Cloud TPU (colabfold-cpp + mol1_tpu)
```

On GPU-less HPC login/build nodes where `nvidia-smi` reports no GPU, pass target CUDA SM
architectures explicitly (for example, `--archs "80 89 90 120"`). On Cloud TPU VMs, `--tpu`
is auto-detected (or pass `--tpu --python PATH` to target a specific Conda environment's
Python interpreter). Use `--ref REF` to override the pinned upstream commit/branch/tag,
`--skip-weights` to skip downloading weights during the build, or `--force` to overwrite
an unmanaged pre-existing `cf-af3` in `--bin-dir`.

### Run a campaign with Mol-1

Enable Mol-1 orthogonal selection and validation with `--mol1` (which also defaults `--rank-by` to `mol1` and `--screen-all-mpnn` on; use `./run_apple_silicon.sh` on Apple Silicon):

```bash
python bindcraft.py -s settings_target/my_target.json --mol1
```

On filtered campaigns (`num_seqs > max_mpnn_sequences`), `--mol1` evaluates all AF2-passing variants on each backbone through relaxation and filters, stages filter-passing variants privately under `Mol1/Pool/<trajectory>/`, and reserves up to `max_mpnn_sequences` (default `2`) campaign slots per productive backbone. Because `Accepted/` is populated once design workers exit and the single post-worker `cf-af3 --model=mol1 --batch` pass promotes the best Mol-1 winners per backbone (100% free GPU VRAM across CUDA, MPS, multi-GPU, and Apple Silicon), `Accepted/` stays empty while pools are accumulating and live logs report reserved slots toward `number_of_final_designs`.

- **Faster validate-only mode (`--mol1 --no-screen-all-mpnn`):** Keeps stock stop-at-`max_mpnn_sequences` selection and runs Mol-1 only on the kept designs (also used automatically when filters are inactive or `max_mpnn_sequences >= num_seqs`). On very large targets where you want a bounded per-backbone Mol-1 comparison budget, see `--mol1-pool` in [Campaign CLI](reference.md#campaign-cli).
- Check the pose status as well as the score: a high `Mol1_Interface_ipTM` can accompany a shifted pose (`pose_mismatch`), which is strictly demoted to Tier 2. Use `--rank-by ipSAE` alongside `--mol1` to select winners per backbone with Mol-1 and sort the final shortlist by AF2 `ipSAE`.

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

### Pose gating, 4-tier ranking, and switching metrics

Mol-1 scores each accepted complex across `--mol1-samples` diffusion samples (default `5`,
with `--mol1-recycles 19` = 20 trunk passes):

- **`Mol1_Interface_ipTM`** is mean-averaged across all `N` samples (each sample's
  `max_{t<K} 0.5 * (chain_pair_iptm[K][t] + chain_pair_iptm[t][K])` across the `K` target chains), and
  **`Mol1_Best_Interface_ipTM`** records the maximum across samples.
- **Epitope-aligned interface pose gate** and **`Mol1_has_clash`** are evaluated on the
  top-ranked Mol-1 structure (`<design>.cif`) against the accepted AF2 complex:
  reference heavy-atom distances freeze the target epitope (`< 10 Å`), binder interface
  (`< 8 Å` from target), and native residue-pair contacts (`< 5 Å`). The predicted complex
  is superimposed strictly on the target epitope backbone (`N, CA, C, O`) and passes when
  **`Mol1_iB_RMSD <= 2.5` Å** (`--mol1-max-rmsd`, `<= 0` or `--no-mol1-pose-gate` disables
  pose gating while keeping the steric clash veto active), **`Mol1_Fnat >= 0.50`**, and
  **`Mol1_Epitope_RMSD <= 2.5` Å**. **`Mol1_Contact_Precision`**, **`Mol1_Ref_Contacts`**,
  and global target-aligned **`Mol1_Binder_RMSD`** are recorded as diagnostics.

Designs are ordered in four strict tiers:

1. **Tier 0 (`ok`):** Clash-free (`Mol1_has_clash == 0`) designs passing the interface pose
   gate, sorted by mean `Mol1_Interface_ipTM` descending.
2. **Tier 1 (`unverified_pose`):** Clash-free designs whose reference interface lacks minimum
   contact/backbone support (`< 6` contacts, `< 3` residues per side, `< 9` backbone atoms, or
   collinear/degenerate epitope) or exceeds the large-homomer symmetry budget without a passing
   match.
3. **Tier 2 (`pose_mismatch`, then `clash`):** Valid predictions disqualified by the interface
   pose gate or steric clash.
4. **Tier 3 (`failed` / unscored):** Designs missing a valid Mol-1 score, ordered by AF2
   `Average_i_pTM` descending.

`Accepted/` AF2 PDBs and `mpnn_design_stats.csv` remain untouched. You can switch the
active ranking non-destructively at any time, or re-gate cached Mol-1 predictions under a
new `--mol1-max-rmsd` cutoff or `--no-mol1-pose-gate` without re-folding on GPU (`--finalize-only --rank-by mol1`
is strictly CPU-only and network-free: it re-gates and ranks existing
`Mol1/mol1_scores.csv` rows—recomputing epitope-aligned interface geometry locally from
cached CIFs for pre-`v2.8.0` rows, while preserving historical `ok` verdicts if cached
CIF files are no longer present on disk—and never calls `cf-af3` or the MSA server; use
`extras/rescore_accepted_with_mol1.py` to generate or replace predictions):

```bash
python bindcraft.py -s settings_target/my_target.json --finalize-only --rank-by i_pTM
python bindcraft.py -s settings_target/my_target.json --finalize-only --rank-by ipSAE
python bindcraft.py -s settings_target/my_target.json --finalize-only --rank-by mol1 --mol1-max-rmsd 3.0
python bindcraft.py -s settings_target/my_target.json --finalize-only --rank-by mol1 --no-mol1-pose-gate
```

### Pool selection, inline validation, and crash recovery

- **Default `--mol1` (per-backbone pool selection):** Design workers never run inline Mol-1; after workers exit and release GPU memory, the coordinator runs one batched `cf-af3 --model=mol1 --batch` pass per distinct GPU (retrying any unfinished item individually at unchanged depth) and promotes the top `max_mpnn_sequences` winners per backbone atomically into `Accepted/` and `Mol1/mol1_scores.csv`. If a run is interrupted (`Ctrl-C` / `SIGINT` / SLURM `SIGTERM`) or a prediction fails, completed pool predictions stay cached under `Mol1/Pool/`. You can resume cleanly with the same command, tweak Mol-1 settings (`--mol1-samples`, `--mol1-max-rmsd`, etc.), lower `number_of_final_designs`, move the campaign folder, or resume without `--mol1` (which warns and releases pending reservations while keeping staged files intact).
- **Validate-only mode (`--mol1 --no-screen-all-mpnn`):** Opportunistic **inline** Mol-1 scoring runs immediately after a design is accepted when memory headroom is sufficient (VRAM-gated and fail-open on high-VRAM single-worker non-MPS NVIDIA GPUs and `>= 48 GiB` total / `>= 16 GiB` available Apple Silicon hosts; override via `BINDCRAFT_MOL1_INLINE=auto|0|1`). If a worker defers inline scoring—including under multi-worker GPU packing or active NVIDIA MPS—post-worker catch-up scores remaining accepted designs once workers exit and release GPU memory.

To score or re-score accepted designs from an existing campaign,
run `python3 extras/rescore_accepted_with_mol1.py` ([Utilities](reference.md#utilities)) — if pending pools remain, it warns, scores and ranks currently `Accepted/` designs, and leaves the pending pools resumable.

## Inspect campaign outcomes

Use `extras/analyze_bindcraft_rejections.py` to count which thresholds removed candidates.
Use `extras/rescore_accepted_with_rosetta.py` in a PyRosetta environment to score
accepted structures and optionally apply FastRelax before comparison.
Use `extras/rescore_accepted_with_mol1.py` to run post-hoc Mol-1 co-folding validation and
re-ranking on an existing campaign directory.
[Post-run commands](reference.md#utilities)
