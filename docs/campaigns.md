# Running campaigns

Run commands from the checkout with the Linux Conda environment active. On Apple Silicon, use `./run_apple_silicon.sh` in place of `python bindcraft.py`. For a first run with a bundled target, see the [quick start](../README.md#quick-start).

## Configure a target

Run `python bindcraft.py --interactive` to create target settings and start a run. In a terminal, omitting `--settings` also opens the wizard. It asks for the project name, input PDB, output directory, chains, hotspots, binder lengths, backend, and ranking method. You can also select filters, an advanced profile, logging, plots, and animations. It validates the PDB path, creates the output directory, and saves the resulting target JSON there.

The wizard offers peptide profiles for binders of 8–30 residues (default range 8–25) and miniprotein profiles from 31 residues (default range 65–150). For peptides it offers the peptide, relaxed peptide, and no-filter presets. For miniproteins it offers the standard, relaxed, and no-filter presets. The local wizard prefers PyRosetta when installed, then `tmol`, then OpenMM. The [Docker wizard](../installation/docker.md#start-a-run) also maps the host files into the container.

For a manually configured run, start with a copy of the bundled target settings.

```bash
cp settings_target/ubiquitin_apple_small.json settings_target/my_target.json
```

Edit `starting_pdb`, `design_path`, the chains, binder lengths, and accepted-design goal in your copy. Give each independent campaign its own writable `design_path`, then pass your settings to FreeBindCraft.

```bash
python bindcraft.py --settings settings_target/my_target.json --backend tmol
```

The default profiles are `settings_filters/default_filters.json` and `settings_advanced/default_4stage_multimer.json`. Override them with `--filters FILE` and `--advanced FILE`. [Bundled filters](../settings_filters/) · [Advanced profiles](../settings_advanced/) · [Upstream BindCraft settings](https://github.com/martinpacesa/BindCraft)

## Runtime options

| Option | Effect |
| --- | --- |
| `--backend {pyrosetta,tmol,openmm}` | Select the relaxation and scoring engine. Used alone at runtime, `--no-pyrosetta` selects OpenMM. Explicit `--backend tmol` takes precedence over the alias. Combining the alias with `--backend pyrosetta` is an error. |
| `--max-attempts N` | Limit new trajectory attempts for this invocation, including rejections, across all lengths and workers. The default is unlimited. Attempts finish downstream processing and the run ranks accepted designs even below goal. Resuming starts a fresh invocation budget. |
| `--seed N` | Seed NumPy trajectory and model sampling. Workers use deterministic offsets. OpenMM dynamics and different GPU backends can still produce different results. |
| `--no-plots`, `--no-animations` | Override the advanced profile and skip saving those trajectory outputs. |
| `--verbose` | Show detailed timing and progress logs. |
| `--debug-pdbs` | Save intermediate structures from OpenMM relaxation. See [OpenMM logs](#openmm-logs). |

Use `python bindcraft.py --help` for the full command-line interface. [Scoring methods and fallbacks](../technical_overview/FreeBindCraft_Technical_Overview.md#engine-comparison)

## Ranking and ipSAE

Accepted designs are ranked by descending `Average_i_pTM` by default. Pass `--rank-by ipSAE` to use `Average_ipSAE`. Both the local and Docker wizards offer this choice. Missing and non-finite ranking values sort last. For each accepted design, the relaxed PDB and `InterfaceResidues` come from the validation model with the highest finite pLDDT among the models run (1–5).

ipSAE uses AlphaFold’s predicted aligned error (PAE) across the interface. It applies a pTM-style score with per-residue normalization based on the number of partner residues with PAE below 10 Å and takes the maximum across the two directions. Higher values on the 0–1 scale indicate greater predicted interface confidence. [Dunbrack’s ipSAE preprint](https://www.biorxiv.org/content/10.1101/2025.02.10.637595v1)

Completed, non-terminated trajectories record ipSAE from the best trajectory PAE in `trajectory_stats.csv`, rounded to four decimals. Failed calculations leave a blank field. MPNN complex predictions record each model’s ipSAE and the design average. Final scores go in `final_design_stats.csv` and ranked PDBs in `Accepted/Ranked/`, both under `design_path`.

## Exact-length trajectory cache

Add `--trajectory-cache` to reuse compiled design and validation calculations across trajectories of the same binder length on CUDA or Apple Silicon. Caching is off by default. The advanced setting `"trajectory_cache": true` enables it for a profile. The CLI flag `--no-trajectory-cache` disables it for one run. [Cache benchmarks](../performance_data/trajectory_cache.md) · [BindCraft2 scheduling reference](https://github.com/PacesaLab/BindCraft2/blob/8c1a858fdc1bfc94c60846ff11a0d01c9aa44136/bindcraft/af2.py#L461-L469)

| Limit | Default | What ends a visit to one length |
| --- | ---: | --- |
| `--attempts-per-length N` | 5 | The visit reaches N attempts, counting the first and including rejected attempts. |
| `--accepted-per-length N` | 1 | The visit reaches N designs that pass the final filters. |

Both limits take positive integers and apply only with caching enabled. The first limit reached ends the visit. For example, `--trajectory-cache --attempts-per-length 5 --accepted-per-length 3` targets three acceptances within five attempts. A trajectory finishes before the acceptance count is checked and can contribute several designs. The per-trajectory MPNN limit and overall design goal still apply.

The scheduler divides the length range into up to four bins and alternates visits between them. It starts at each midpoint, then visits the length furthest from previously visited lengths in that bin. For lengths 65–200 and a goal of 20 designs, the first visits are 82, 116, 150, 184, 65, 99, 133, and 167. With default limits, the first visit ends after five attempts or after a trajectory produces at least one accepted design. With caching off, each trajectory samples its length independently.

The first trajectory at a length compiles the design model. Later attempts reuse it with fresh seeds and optimizer state. Complex validation models are reusable at that length. The monomer model is built only once a variant passes the complex checks. Changing length releases the design and validation runtimes and clears JAX compilation caches. Caching can increase peak validation memory, and allocators may retain freed memory.

### Resuming a cached run

Resume with the same settings and output directory to preserve bins, visited lengths, and partial visits. The checkpoint identifies the starting PDB by filename and contents. Paths to model weights, DSSP, and DAlphaBall can change. Older single-process checkpoints can resume at their original paths. Changing a visit limit re-evaluates the current visit and can extend or immediately end it. Older checkpoints migrate to the selected limits.

With multiple workers, the length range, design goal, and worker count determine the shared bin count. Bins are assigned round-robin and workers beyond the number of bins share them. Each worker saves `.trajectory-schedule.worker{K}.json` and tolerates accepted designs added by its siblings. Changing the worker count invalidates mismatched worker checkpoints and preserves accepted PDBs.

## Multi-GPU execution

On Linux CUDA the default is one worker per visible GPU, subject to the worker limit and remaining trajectory budget. Plans with two or more workers use a coordinator that stays free of JAX and GPU allocations. A single worker runs in-process, including on Apple Silicon. Packing multiple workers on one CUDA card also uses the coordinator.

```bash
python bindcraft.py --settings settings_target/my_target.json \
  --backend tmol --trajectory-cache --gpu-ids all
```

The following controls use BindCraft2 naming. A CLI flag takes precedence over the environment variable, followed by the advanced JSON setting, then the default.

| CLI Flag | `advanced_settings` Key | Environment Variable | Default | Purpose |
|---|---|---|---|---|
| `--auto-multi-gpu` / `--no-auto-multi-gpu` | `auto_multi_gpu` | `BINDCRAFT_AUTO_MULTI_GPU` | `true` | Use visible GPUs automatically. Set to `false` for a single process. |
| `--gpu-ids` | `gpu_ids` | `BINDCRAFT_GPU_IDS` | All visible | Select a subset of visible GPUs by index (`0,1`) or UUID (`all` for all). |
| `--design-workers` | `design_workers` | `BINDCRAFT_DESIGN_WORKERS` | Unset | Cap total concurrent design workers across the allocation. |
| `--workers-per-gpu` | `workers_per_gpu` | `BINDCRAFT_WORKERS_PER_GPU` | `1` | Set a worker count per card or use `auto` to fit workers to available memory. |
| `--max-workers-per-gpu` | `max_workers_per_gpu` | `BINDCRAFT_MAX_WORKERS_PER_GPU` | `8` | Upper bound on workers packed onto one GPU. |
| `--worker-launch-stagger` | `worker_launch_stagger` | `BINDCRAFT_WORKER_LAUNCH_STAGGER` | `0` s | Delay between launch rungs sharing a GPU card. |

### Logs and shared state

- The top-level process holds `.campaign_owner.lock` under `design_path`. Workers share the trajectory budget and stop conditions through the locked `.campaign_state.json`. The campaign-wide `max_trajectories` counts canonical PDBs across the four trajectory folders, excluding debug and temporary files. `--max-attempts` counts new attempts in the current invocation.
- Each worker reserves trajectory names and MPNN sequences before evaluation. Sequence reservations in `.mpnn_sequences.json` cover candidates as they are evaluated. Accepted PDBs are copied atomically. Failure and final CSVs use locked replacement. Trajectory, MPNN, and rejection logs use locked, synced appends with torn-tail recovery. On resume, rows align to the on-disk header by name. Migration backs up older files with wider rows and preserves the extra values.
- Worker logs are written to `workers/<coordinator_pid>_worker_<id>_gpu_<card>.log` and relayed with worker and GPU prefixes. The launch message includes the local card index and device identifier. The coordinator sets `BINDCRAFT_WORKER_ID`, `BINDCRAFT_WORKER_COUNT`, `BINDCRAFT_WORKER_GPU`, `BINDCRAFT_COORDINATOR_PID`, and `BINDCRAFT_INVOCATION_ID`. Leave these unset in standalone runs.
- The coordinator publishes the ranking once every worker exits successfully with a valid stop reason. It checks for nonempty PDBs matching the MPNN CSV, consecutive ranks, and byte-identical ranked copies. It stages the complete generation, marks publication in progress, swaps the ranked directory and CSV under the finalization lock with rollback backups, then writes `finalized: true`. A worker crash or invalid exit stops finalization and the coordinator exits nonzero.

## Completion and recovery

Read `.campaign_state.json` in the output directory for single- and multi-GPU runs. A completed ranking has `status: "completed"` and `finalized: true`. Check `goal_reached` to see whether the requested design count was met.

| Stop reason | State and outputs |
| --- | --- |
| `goal_reached` | All matched accepted designs are ranked. `goal_reached` is true and `exhausted` is false. |
| `max_trajectories_reached`, `max_attempts_reached`, or `low_acceptance_rate` | The campaign ranks its partial results. `goal_reached` is false and `exhausted` is true. With zero accepted designs the final CSV contains only the header. |
| `manual_finalization` | Explicit finalization below goal with no exhaustion condition ranks the available results. Both `goal_reached` and `exhausted` are false. |
| Interrupted publication | The state can remain `finalizing` with the previous stop reason and flags, and `finalized` false. Resume or rerun finalization to publish a complete ranking. |
| Worker crash, interruption, or invalid inventory | A reported failure sets `status` to `failed`. A hard kill can leave the last state as `running`. Stop reasons include `worker_failed`, `interrupted`, `unexpected_exit`, `inventory_invalid`, `error`, or null. The ranking is unfinished. Resume reconciles in-flight claims against canonical PDBs and records interrupted downstream work in `incomplete_downstream_designs`. |

To resume design, rerun the original command against its output directory. A campaign that has already met its goal, trajectory cap, or enabled low-acceptance stop can finalize on CPU before GPU discovery. To publish rankings for a stopped campaign on CPU, supply its target settings and the intended ranking method.

```bash
python bindcraft.py --settings settings_target/my_target.json --finalize-only --rank-by ipSAE
```

## OpenMM logs

With `--debug-pdbs`, OpenMM can write intermediate structures with the suffixes `.debug_deconcat.pdb`, `.debug_pdbfixer.pdb`, `.debug_post_initial_relax.pdb`, and `.debug_post_faspr.pdb`.

Some OpenCL runtimes print repeated `Failed to read file: /tmp/dep-….d` lines during kernel builds. If these appear in a run log, this Bash pipeline uses GNU `stdbuf` to filter the matching lines while preserving line-buffered progress.

```bash
set -o pipefail
python -u bindcraft.py --settings settings_target/my_target.json --backend openmm 2>&1 \
  | stdbuf -oL -eL grep -v -E 'Failed to read file: .*/dep-[0-9a-fA-F]+\.d([[:space:]]*)?$' \
  | stdbuf -oL tee -a openmm.log
```

In Bash, process substitution can filter stderr alone and send the remaining errors back to stderr.

```bash
python -u bindcraft.py --settings settings_target/my_target.json --backend openmm \
  2> >(stdbuf -oL -eL grep -v -E 'Failed to read file: .*/dep-[0-9a-fA-F]+\.d([[:space:]]*)?$' >&2)
```

For open-file limits on long runs, see the [file descriptor notes](../extras/BUGFIX_FILE_DESCRIPTORS.md).
