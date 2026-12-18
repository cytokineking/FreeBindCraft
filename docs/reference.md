# Options, metrics and files

## Campaign CLI

| `python bindcraft.py` option | Default | Setting or effect |
| --- | --- | --- |
| `--help`, `-h` | — | Print usage. |
| `--settings FILE`, `-s` | Wizard on a TTY | Target JSON. Required for batch execution. |
| `--advanced FILE`, `-a` | `settings_advanced/default_4stage_multimer.json` | Design schedule and runtime settings. |
| `--filters FILE`, `-f` | `settings_filters/default_filters.json` | Thresholds for acceptance. |
| `--interactive` | Off | Prompt for campaign settings. |
| `--backend ENGINE` | pyrosetta → tmol → openmm | Explicit tmol requires tmol. Unavailable PyRosetta falls back unless strict. |
| `--relax-backend ENGINE` | `auto` (`omm-cuda` for `--backend openmm` on Linux NVIDIA GPUs, native relaxation for `pyrosetta`/`tmol`) | Relaxation engine (`auto`, `omm-cuda`, `legacy`, or `backend`). The `omm-cuda` pathway runs mandatory `FASPR` side-chain repacking (`functions/FASPR` + `dun2010bbdep.bin`) followed by GPU Amber99SB (`omm-relax`). On Linux NVIDIA GPUs, `--backend openmm` uses `omm-cuda` when available and falls back to legacy Python OpenMM otherwise; pass `legacy` (or `backend`) to force legacy `ff14SB + OBC2 + FASPR`. Explicit `omm-cuda` fails fast if `FASPR` or `omm-relax` is unavailable and shifts Rosetta `beta_nov16` MPNN energies; env: `BINDCRAFT_RELAX_BACKEND`. |
| `--trajectory-relax-backend ENGINE` | Inherits resolved `--relax-backend` | Optional trajectory-stage-only relaxation override (`backend`, `legacy`, or `omm-cuda`; `omm-cuda` runs GPU Amber99SB + FASPR trajectory clash relaxation while preserving `tmol` `beta_nov16` MPNN scoring; env: `BINDCRAFT_TRAJECTORY_RELAX_BACKEND`). |
| `--no-pyrosetta` | Off | Exclude PyRosetta. Conflicts with explicit pyrosetta. |
| `--pyrosetta-workers N\|auto` | `auto` on Linux CUDA, `0` on macOS | Persistent spawned CPU worker pool for parallel PyRosetta relax/scoring (`0` = synchronous; `auto` scales by effective CPUs/cgroup quota and RAM up to 40 workers / a full MPNN wave on high-core servers; env: `BINDCRAFT_PYROSETTA_WORKERS`). |
| `--screen-all-mpnn`, `--no-screen-all-mpnn` | On with `--mol1`, off otherwise | Screen all eligible ProteinMPNN variants on each backbone instead of stopping at the first `max_mpnn_sequences` passers. Without `--mol1`, AF2 screens all sequences first and relaxes in descending `--rank-by` order (unrounded `i_pTM` with `ipSAE` tie-break, or `ipSAE` when `--rank-by ipSAE`) until `max_mpnn_sequences` pass. With `--mol1`, evaluates all filter-passers per backbone and lets post-worker batched Mol-1 choose the top `max_mpnn_sequences` (pass `--no-screen-all-mpnn` with `--mol1` for validate-only mode; env: `BINDCRAFT_SCREEN_ALL_MPNN`). |
| `--early-exit MODE` | `safe` | Empirical trajectory early-exit policy (`safe`, `balanced`, `shadow`, or `off`; `safe` checks Step 75 with β-sheet protection, `balanced` checks Steps 35/50/75/90 and pre-MPNN, `shadow` logs decisions without stopping; see [early-exit methodology](early_exit.md); env: `BINDCRAFT_EARLY_EXIT`). |
| `--max-attempts N` | Unbounded per invocation | Positive number of new trajectories, subject to campaign limits. |
| `--seed N` | Unset | Seed trajectory sampling. |
| `--verbose` | Off | Detailed timing and progress. |
| `--debug-pdbs` | Off | Save OpenMM intermediate structures. |
| `--plots`, `--no-plots` | Off (preset default false) | Enable or disable `save_design_trajectory_plots`. |
| `--animations`, `--no-animations` | Off (preset default false) | Enable or disable `save_design_animations`. |
| `--rank-by METRIC` | `i_pTM` (or `mol1` when `--mol1` is passed) | Alternatives: `ipSAE` (`Average_ipSAE`) or `mol1` (`Mol1_Interface_ipTM`; implies `--mol1` and applies 3-tier Mol-1 ranking). |
| `--mol1` | Off | Enable optional Mol-1 co-folding via native C++/CUDA/Metal `cf-af3 --model=mol1` (zero added PyTorch dependency): defaults `--rank-by` to `mol1` and `--screen-all-mpnn` on so all filter-passing variants per backbone are compared in a single post-worker batched Mol-1 pass to keep the top `max_mpnn_sequences` (pass `--no-screen-all-mpnn` for validate-only mode). |
| `--mol1-pool all\|N\|off` | `all` when `--mol1` and `--screen-all-mpnn` are active | Optional per-backbone cap on filter-passing variants compared with Mol-1 (`all`, `off`, or integer `max_mpnn_sequences <= N <= num_seqs`). Requires `--mol1` (or `--rank-by mol1`); use e.g. `--mol1-pool 6` on large targets or slow CPUs to bound Mol-1 comparisons, or `off` for validate-only mode (env: `BINDCRAFT_MOL1_POOL`). |
| `--mol1-recycles N` | `19` (`20` trunk passes) | Trunk recycles forwarded to `cf-af3 --recycles=N` (`N >= 0`; `N+1` trunk passes). |
| `--mol1-samples N` | `5` | Diffusion samples per design (`cf-af3 --samples=N`, `N >= 1`). `Mol1_Interface_ipTM` is mean-averaged across all `N` samples (`max_{t<K} 0.5*(chain_pair_iptm[K][t] + chain_pair_iptm[t][K])`), `Mol1_Best_Interface_ipTM` is the max across samples, and `Mol1_Binder_RMSD` / `Mol1_has_clash` are evaluated on the top-ranked `<design>.cif`. |
| `--mol1-max-rmsd A` | `2.5` | Target-aligned binder Cα RMSD disqualification cutoff in Å on the top-ranked `<design>.cif` (`<= 0` disables pose gating). |
| `--mol1-no-msa`, `--no-msa` | Off | Disable the single cached target-only MSA search so zero target sequences are sent to any MSA server (de novo binder sequences are never sent in either mode); truly air-gapped nodes also require pre-fetched weights via `extras/install_colabfold_af3.sh` (`LOCALFOLD_WEIGHTS_DIR` or `~/.cache/localfold`). |
| `--mol1-msa-server URL` | `cf-af3` standard (`https://api.colabfold.com`) | Custom MMseqs2 / ColabFold server URL forwarded to `cf-af3 --msa-server=URL`. |
| `--mol1-bin PATH` | Auto-discovered (`CF_AF3_BIN` / `BINDCRAFT_MOL1_BIN`) | Explicit path to the native `cf-af3` binary (strict override; no silent fallback if non-executable). |
| `--mol1-weights-dir DIR` | `LOCALFOLD_WEIGHTS_DIR` or `~/.cache/localfold` | Directory containing Mol-1 model weights forwarded to `cf-af3 --weights-dir=DIR`. |
| `--mol1-force` | Off | Recompute cached Mol-1 predictions instead of reusing valid `Mol1/` outputs (use when replacing weights in place). |
| `--finalize-only` | Off | Rank existing accepted designs strictly on CPU and network-free; with `--rank-by mol1`, re-gates and ranks existing `Mol1/mol1_scores.csv` rows without calling `cf-af3` or the MSA server (warns and leaves any pending `Mol1/Pool/` selections resumable for a normal `--mol1` run; use `extras/rescore_accepted_with_mol1.py` to generate or replace predictions on accepted designs). |
| `--warmup-only` | Off | Single-process persistent XLA cache warmup for configured design, validation, and base target-fixed MPNN shapes; requires persistent caching enabled and exits non-zero if any requested role fails to persist (when `mpnn_fix_interface=true` without static-mask MPNN, trajectories with distinct interface-residue counts still compile lazily). |
| `--no-fast-kernels` | Off | Select stock CUDA/Metal operations. |

Deprecated flags `--trajectory-cache`, `--no-trajectory-cache`, `--attempts-per-length`, `--accepted-per-length`, and `advanced.trajectory_cache` are ignored (resident runtimes are always on and lengths are sampled uniformly per trajectory).

## Worker options

| CLI (highest priority) | Environment | Advanced JSON key | Default |
| --- | --- | --- | --- |
| `--auto-multi-gpu`, `--no-auto-multi-gpu` | `BINDCRAFT_AUTO_MULTI_GPU` | `auto_multi_gpu` | true |
| `--gpu-ids LIST` | `BINDCRAFT_GPU_IDS` | `gpu_ids` | All visible, indices or UUIDs |
| `--design-workers N` | `BINDCRAFT_DESIGN_WORKERS` | `design_workers` | No explicit total cap |
| `--workers-per-gpu N/auto` | `BINDCRAFT_WORKERS_PER_GPU` | `workers_per_gpu` | 1 |
| `--max-workers-per-gpu N` | `BINDCRAFT_MAX_WORKERS_PER_GPU` | `max_workers_per_gpu` | 8 |
| `--worker-launch-stagger SEC` | `BINDCRAFT_WORKER_LAUNCH_STAGGER` | `worker_launch_stagger` | 20 s for shared cards, otherwise 0 |
| `--gpu-memory-cap F/auto` | `BINDCRAFT_GPU_MEMORY_CAP` | `gpu_memory_cap` | auto (CUDA 0.85, Metal 0.75) |

## Launchers, installers and image build

| Entry point | Flag | Default or action |
| --- | --- | --- |
| Apple launcher | `--no-attention-epilogues` | Disable attention epilogues and flash attention. |
| Apple launcher | `--no-fast-kernels` | Disable non-bit-exact fast kernels. |
| Apple launcher | `-h`, `--help` | Print launcher and campaign options. Other campaign arguments are forwarded. |
| Linux and Apple installers | `--with-pyrosetta`, `--no-pyrosetta`, `-n` | Included by the top-level installer and direct Linux installer. Direct Apple installer omits it by default. |
| Linux and Apple installers | `--no-tmol` | Skip tmol, included by default. |
| Linux installer | `--with-tmol` | Enable tmol explicitly. |
| Linux installer | `--pkg_manager NAME`, `-p` | conda (or mamba). |
| Linux installer | `--env-name NAME` | BindCraft. |
| Linux installer | `--skip-gpu-check` | Skip hardware check for image builds. |
| Linux installer | `--cuda VERSION`, `-c` | Legacy compatibility flag. CUDA packages are pinned. |
| Linux installer | `--fix-channels`, `-f` | Legacy compatibility flag. Uses conda-forge. |
| Installers | `--help`, `-h` | Show options. |
| Docker build | `--build-arg WITH_PYROSETTA=true` | false |
| Docker build | `--build-arg WITH_TMOL=false` | true |

## Runtime environment

| Variable | Default | Effect |
| --- | --- | --- |
| `BINDCRAFT_TELEMETRY` | On | Per-process sidecar events. |
| `BINDCRAFT_STRICT_BACKEND` | Off | Treat missing PyRosetta or backend fallback as an error. |
| `BINDCRAFT_TMOL_NO_FALLBACK` | Off | Fail on tmol errors requiring a fallback. |
| `BINDCRAFT_TMOL_PERSISTENT` | 1 | Reuse a tmol worker process. |
| `BINDCRAFT_TMOL_TIMEOUT_SECONDS` | No timeout | Positive finite worker request timeout. |
| `BINDCRAFT_TMOL_DEVICE` | Automatic | Worker device policy (auto, cuda or cpu). |
| `BINDCRAFT_TMOL_MPS_MEMORY_FRACTION` | Unset | Override PyTorch MPS memory fraction. |
| `FREEBINDCRAFT_ASYNC_TMOL` | Auto (on for Apple Silicon and single-worker non-MPS CUDA `>= 40 GiB` total & `>= 3.0 GiB` live free VRAM, `+0.5 GiB` with GPU OpenMM; off on packed, active MPS, or `< 40 GiB` CUDA) | Overlap background `tmol` relax and interface scoring with monomer AF2 validation (`1`/`0`; ordinary `1` does not bypass multi-worker or MPS exclusions). |
| `FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ` | Auto (on for eligible Apple Silicon and single-worker non-MPS CUDA `>= 40 GiB` & `>= 3.0 GiB` free VRAM when `FREEBINDCRAFT_ASYNC_TMOL` is active) | Overlap `tmol` relaxation/scoring across intra-trajectory candidates and across the start of the next trajectory's AF2 design (`1`/`0`). |
| `FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH` | Auto (default `8`, accepts positive integers capped at `32`; clamps to `1` unless persistent native `tmol` coalescing is active and batch capacity admits two candidate requests) | Bounded FIFO depth for overlapped cross-trajectory `tmol` drain jobs; automatically clamps to `1` when coalescing is off or incompatible. |
| `FREEBINDCRAFT_TMOL_COALESCE` | `1` (on for persistent native `tmol` worker) | Coalesce queued async `tmol` relax jobs into leader/follower PoseStack micro-batches (`1`/`0`). |
| `FREEBINDCRAFT_TMOL_FUSED_RELAX_SCORE` | 1 | Reuse relaxed poses in memory for `tmol` interface energy scoring while still writing requested PDBs, avoiding an intermediate disk reload (`1`/`0`). |
| `FREEBINDCRAFT_TMOL_RELEASE_BETWEEN_STAGES` | `auto` (resolves on) | Release cached `tmol` worker memory between major workflow stages (`auto`/`1`/`0`). |
| `FREEBINDCRAFT_TMOL_CACHE_POLICY` | `auto` (`pressure` on CUDA, `always` otherwise) | Control PyTorch CUDA cache clearing policy inside the persistent `tmol` worker (`auto`, `pressure`, `periodic`, or `always`). |
| `FREEBINDCRAFT_TMOL_CUDA_CACHE_MAX_RESERVED_MIB` | `1536` on `>= 40 GiB` CUDA; `768` otherwise | Reserved PyTorch CUDA memory threshold (MiB) triggering cache release under `pressure` policy. |
| `FREEBINDCRAFT_TMOL_GC_INTERVAL` | 16 | Request interval for periodic `tmol` worker garbage collection (`periodic` policy / worker hygiene). |
| `FREEBINDCRAFT_ASYNC_TMOL_MPS_OFFLOAD` | `auto` | Control `tmol` MPS offload during Apple Silicon async overlap (`auto`, `1`, or `0` for CPU-only). |
| `FREEBINDCRAFT_TMOL_RELAX_BATCH_SIZE` | 8 on >= 80 GiB CUDA; 4 on Apple Silicon or 40–<80 GiB CUDA; 2 on < 40 GiB CUDA | Bounded PoseStack chunk size for batched `tmol` relaxation. |
| `FREEBINDCRAFT_SCORE_ALT_THREADS` | Auto | Parallel FreeSASA/DSSP/SC thread count during batched interface scoring. |
| `FREEBINDCRAFT_PAD_DESIGN` | `auto` (CUDA and Apple Silicon Metal, `4stage`/`3stage`/`2stage`/`greedy` protocols, when `distinct_lengths > slots`; off for fixed lengths and incompatible modes such as `mcmc`, `fix_pos`, `redesign`, `use_mlm`, `num_seq != 1`, `debug`, or `backprop`/`add_prev`) | Adaptive length padding during AF2 design to reuse compiled shapes across nearby binder lengths (`auto`, `on`, or `off`). |
| `FREEBINDCRAFT_PAD_VALIDATION` | `auto` (independently planned when `distinct_lengths > slots`; off for fixed lengths) | Adaptive length padding during AF2 complex/binder validation (`auto`, `on`, or `off`). |
| `FREEBINDCRAFT_PAD_MPNN` | `auto` (on when partitionable Threefry PRNG is active and `distinct_lengths > 1`; fails closed to exact length otherwise) | Adaptive multi-bucket (`1–4` buckets) length padding for ProteinMPNN sequence generation (`auto`, `on`, or `off`). |
| `FREEBINDCRAFT_AF2_GRAPH_PATCHES` | 1 (off under `--no-fast-kernels`) | Master toggle for shared pure-JAX AF2 graph patches (`extra_msa_skip`, `fast_opm`, and `skip_dead_dropout`). |
| `FREEBINDCRAFT_SKIP_DEAD_DROPOUT` | 1 (off under `--no-fast-kernels`) | Omit zero-rate inference dropout ops inside AlphaFold2 graphs (`1`/`0`). |
| `FREEBINDCRAFT_EXTRA_MSA_SKIP` | 1 on CUDA; memory-guarded on Metal (> 36 GiB with live headroom) | Static zero-mask `extra_msa_stack` fast path. |
| `FREEBINDCRAFT_FAST_OPM`, `FREEBINDCRAFT_FAST_OPM_MAX_NSEQ` | 1, 8 | Shared shallow-MSA bilinear outer product mean and sequence-count cap. |
| `FREEBINDCRAFT_LEAN_STOPPED_RECYCLE` | `on` on Metal, `off` on CUDA | Lean `prev`-only non-final stopped recycles (`0`/`off`, `1`/`on`, or `always`). |
| `FREEBINDCRAFT_VAL_FORILOOP` | 0 (opt-in) | Single-XLA `fori_loop` validation recycles for long same-length campaigns (`1` to enable). |
| `FREEBINDCRAFT_ASYNC_STEP_PIPELINE` | 1 | Overlap single-model AF2 design and semigreedy GPU steps with host scalar log drains (`1`/`0`). |
| `TMOL_PYTHON` | Conda worker if present, else running Python | Interpreter override. |
| `OPENMM_PLATFORM_ORDER` | Activated Linux/Docker: CUDA. Apple launcher: OpenCL | Ordered platforms. Unconfigured GPU path tries Metal/OpenCL/CUDA on Darwin and OpenCL/CUDA elsewhere. |
| `BINDCRAFT_RUNTIME_LRU_SLOTS` | `3` on `>= 44 GiB` effective GPU VRAM, `2` otherwise (AF2 design clamped to `1` slot on `< 42 GiB` effective VRAM when crossing into expanded `v2.3.0` unchunked tiers) | Bounded LRU slot count for cached AF2 design/validation runtimes (`FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS` accepted as legacy alias). |
| `BINDCRAFT_DISABLE_BG_COMPILE` | Off | Set to `1` to disable post-Step-1 background validation precompilation. |
| `BINDCRAFT_MOL1_BIN` | Auto-discovered (`CF_AF3_BIN`, `COLABFOLD_AF3_BIN` aliases) | Explicit path to the native `cf-af3` executable (strict override; no silent fallback if non-executable). |
| `LOCALFOLD_WEIGHTS_DIR` | `cf-af3` default (`~/.cache/localfold`) | Optional cache directory forwarded to `cf-af3 --weights-dir=...` for Mol-1 model weights. |
| `BINDCRAFT_MOL1_INLINE` | `auto` | Control opportunistic post-acceptance inline Mol-1 scoring (`auto`, `0`, or `1`; deferred under multi-worker packing, active NVIDIA MPS, or insufficient VRAM/unified memory). |
| `BINDCRAFT_MOL1_NO_FP8` | Off | Set to `1` (or `true`) to forward `--no-fp8` to `cf-af3`. |
| `BINDCRAFT_MOL1_MSA_SERVER` | `cf-af3` standard (`https://api.colabfold.com`; `COLABFOLD_MSA_SERVER` alias) | Fallback MMseqs2 / ColabFold server URL when `--mol1-msa-server` is unset. |

## CUDA environment

| Variable | Effective default | Control |
| --- | --- | --- |
| `FREEBINDCRAFT_CUDA_FAST_KERNELS` | On when supported | Master fast-kernel switch. |
| `FREEBINDCRAFT_CUDA_FLASH_ATTN` | Automatic | cuEquivariance, then cuDNN. Overrides include cueq, cudnn and 0. |
| `FREEBINDCRAFT_CUDA_FLASH_QKVG` | On | Fused attention projections. |
| `FREEBINDCRAFT_CUDA_TRI_MUL` | On | Triangle multiplication. |
| `FREEBINDCRAFT_CUDA_TRIMUL_POST_BIAS` | On (`val_aligned8`) | Fused triangle-multiplication post-projection bias on aligned validation shapes (`val_aligned8`, `all`, or `off`). |
| `FREEBINDCRAFT_CUDA_FUSED_LN` | On (`sm_80+` BF16 CUDA with Pallas Triton) | Master switch for fused CUDA LayerNorm (`1`/`0`). |
| `FREEBINDCRAFT_CUDA_LN_SCOPE` | `val` | Dispatch scope for fused CUDA LayerNorm (`val` for validation only, `all`, or `off`). |
| `FREEBINDCRAFT_CUDA_LN_IMPL` | `pallas` | Fused CUDA LayerNorm backend (`pallas` or `stock`). |
| `FREEBINDCRAFT_CUDA_FAST_OPM` | On | Shallow-MSA outer product mean. |
| `FREEBINDCRAFT_CUDA_UNCHUNKED_PREP` | On when eligible | VRAM-gated unchunked preparation. |
| `FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN` | Tier-dependent: 384/448/512/640/768/960/1024/1280 | Override maximum gradient unchunked length (clamped `>= 384`; single-worker non-MPS `cuEquivariance` effective BFC tiers `< 10.5 / 10.5 / 14.5 / 17.0 / 22.0 / 34.5 / 42.0 / 68.0 GiB`; multi-worker packing, cuDNN fallback, and active NVIDIA MPS even at `w=1` retain conservative `384/512/768/1024/1280`). Also caps forward when set alone without a forward override. |
| `BINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN` | Tier-dependent: 384/640/1024/1280/1536/2048 | Override maximum forward/validation-only unchunked length (effective BFC tiers `< 10 / 10 / 15 / 28 / 48 / 68 GiB`; also accepts `FREEBINDCRAFT_CUDA_VAL_UNCHUNKED_MAX_LEN` as fallback alias). |
| `FREEBINDCRAFT_CUDA_FLASH_CHUNKS` | On (`cuEquivariance` BF16) | Keep `cueq_tri_attn` Flash active above the unchunked cap using `{32, 64, 128}` chunks instead of `subbatch_size=4`. |
| `FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE` | VRAM-tiered auto in `{32, 64, 128}` | Explicit Flash-safe chunk override (`32`, `64`, or `128`; invalid values warn and fall back to auto). |
| `BINDCRAFT_CUDA_VAL_KERNEL` | `off` | Optional validation kernel override (`val_cueq` opts into cuEquivariance Triton triangle multiplication on Blackwell `sm_120+`; default `val_scan` stays on across all CUDA GPUs, controllable via `BINDCRAFT_VAL_SINGLE_TRUNK_SCAN`). |
| `CUDA_MPS_PIPE_DIRECTORY` | `/tmp/nvidia-mps` | Control pipe directory probed fail-closed for NVIDIA CUDA MPS flagship worker packing (`docs/platforms.md#nvidia-cuda-mps`). |
| `BINDCRAFT_CUDA_MPS_ACTIVE` | Auto-probed | Explicit override (`1`/`0`) for NVIDIA MPS detection (setting `0` restores single-worker expanded unchunked tiers and async `tmol` when an unrelated MPS daemon is present on another GPU). |
| `BINDCRAFT_OMM_RELAX_BIN` | `third_party/omm_relax/bin/omm-relax` | Explicit path override for the optional `omm-cuda` relaxation binary (no fallthrough or auto-build when set). |
| `BINDCRAFT_OMM_RELAX_AUTO_BUILD` | `1` (enabled) | Automatically compile or refresh the vendored `omm-relax` binary on first `omm-cuda` use when missing, stale, or mismatched to the host GPU architecture (`0` to require a pre-built binary). |
| `FREEBINDCRAFT_CUDA_COMPILATION_CACHE` | On | Persistent XLA cache (4 GiB LRU bounded when managed). |
| `FREEBINDCRAFT_CUDA_CACHE_THRESHOLDS` | On (`0` s / `-1` B) | Persist fast-compiling and small XLA executables (`FREEBINDCRAFT_CUDA_CACHE_MIN_COMPILE_SECS`, `FREEBINDCRAFT_CUDA_CACHE_MIN_ENTRY_SIZE_BYTES`). |
| `FREEBINDCRAFT_CUDA_SELFTEST_CACHE` | On when caches enabled | Reuse self-test results. |
| `JAX_COMPILATION_CACHE_DIR` | ABI-specific directory below `$XDG_CACHE_HOME/freebindcraft/jax_xla_cache` | Override location. XDG default is `~/.cache`. |
| `JAX_ENABLE_COMPILATION_CACHE` | Enabled | false disables persistent compilation caching. |

## Apple environment

| Variable | Default | Control |
| --- | --- | --- |
| `FREEBINDCRAFT_METAL_FAST_KERNELS` | 1 | Master non-bit-exact acceleration switch. |
| `FREEBINDCRAFT_METAL_FLASH_ATTN`, `FREEBINDCRAFT_METAL_FLASH_QKVG` | 1 each | Capability-gated flash attention and fused projections. |
| `FREEBINDCRAFT_METAL_SIMDGROUP_FLASH` | 0 (opt-in) | Experimental portable `simdgroup_matrix` Flash Attention on M1–M4 with `MetalJAX 0.11.9+fbc5` (`caps & 0x30 == 0x30`); M5 NAX stays default-on. |
| `FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP` | Auto (> 36 GiB with live headroom) | Override static `extra_msa_skip` on Metal (`1`/`0`); takes precedence over `FREEBINDCRAFT_EXTRA_MSA_SKIP` on Metal. |
| `FREEBINDCRAFT_METAL_HAIKU_LN` | 1 | Haiku layer normalization. |
| `FREEBINDCRAFT_METAL_TRI_MUL`, `FREEBINDCRAFT_METAL_TRI_MUL_PG4` | 1 each | Triangle multiplication and portable PG4 path. |
| `FREEBINDCRAFT_METAL_TRANSITION`, `FREEBINDCRAFT_METAL_FAST_OPM` | 1 each | Transition and outer product mean. |
| `FREEBINDCRAFT_METAL_THREEFRY` | 1 | Bit-exact random number kernel. |
| `FREEBINDCRAFT_METAL_CHUNKING` | Off | Enable chunking on large complexes (required when unchunked preflight refuses or live headroom is unavailable above 406 residues). |
| `FREEBINDCRAFT_METALJAX`, `FREEBINDCRAFT_METALJAX_WHEEL` | frozen, no override | Wheel selection and optional local wheel path. |
| `FREEBINDCRAFT_SKIP_MACOS_VERSION_CHECK` | 0 | Installer version-check override. |
| `FREEBINDCRAFT_INSTALL_PYROSETTA` | Installer selection | Internal dependency-check input. |

## Process context

| Variable | Default or origin |
| --- | --- |
| `BINDCRAFT_COORDINATOR_PID`, `BINDCRAFT_INVOCATION_ID` | Unset for unmanaged processes. Coordinator supplies ownership and invocation ID. |
| `BINDCRAFT_WORKER_ID`, `BINDCRAFT_WORKER_COUNT` | No managed ID, count fallback 1. |
| `BINDCRAFT_WORKER_GPU`, `BINDCRAFT_WORKER_GPU_UUID` | Unset until assigned. |
| `BINDCRAFT_GPU_CO_TENANTS`, `BINDCRAFT_WORKER_MEMORY_CAP` | Assigned from the worker plan. Standalone co-tenant count defaults to 1. |
| `BINDCRAFT_STARTING_PDB`, `BINDCRAFT_TARGET_CHAINS` | Target's absolute starting PDB path and selected chains (fallback A). |
| `BINDCRAFT_DEBUG_PDBS` | 0, set to 1 by the CLI debug flag. |
| `FREEBINDCRAFT_BENCH_BYPASS_DESIGN_GATES` | Off. Benchmark fixture control. |

## Backend metrics

| Engine | Missing fields (None, skipped) | Fixed fields (evaluated by filters) | Binder surface hydrophobicity |
| --- | --- | --- | --- |
| pyrosetta | None omitted by contract | None | Fraction of surface-layer residues that are hydrophobic |
| tmol | PackStat (and buried unsats on scoring error fallback) | None on successful scoring; on error without `BINDCRAFT_TMOL_NO_FALLBACK=1`, falls back to the 5 OpenMM placeholders | Exposed SASA of ACFGILMPVWY / total isolated binder SASA |
| openmm | PackStat, n_InterfaceUnsatHbonds, InterfaceUnsatHbondsPercentage | Binder_Energy_Score = −1, dG = −10, dG/dSASA = 0, n_InterfaceHbonds = 5, InterfaceHbondsPercentage = 60 | Same area-weighted definition as tmol |

## Files under design_path

| Relative path | Content |
| --- | --- |
| `trajectory_stats.csv` | 45 columns, one row per scored trajectory |
| `mpnn_design_stats.csv` | 237 columns, includes average and per-model ipSAE |
| `final_design_stats.csv` | 238 canonical columns, including `Rank` (provisional blank `Rank` rows written atomically as designs pass; rewritten sorted `1..N` on finalization); 13 `Mol1_*` columns are left-joined when `Mol1/mol1_scores.csv` exists |
| `rejected_mpnn_full_stats.csv` | Design, Sequence and failure-filter columns |
| `failure_csv.csv` | Counts by failed criterion |
| `early_exit_shadow.jsonl` | Per-trajectory counterfactual checkpoint features, logits, and `safe`/`balanced` decisions written when running with `--early-exit shadow` |
| `Mol1/mol1_scores.csv` | Durable, file-locked (`.mol1_scores.csv.lock`) Mol-1 validation ledger (`Mol1_Rank`, `Design`, `Sequence`, AF2 scores, 13 `Mol1_*` metrics, prediction hash, RMSD cutoff, and structure paths) |
| `Mol1/predictions/` | Mol-1 predicted complex `.cif` structures and top-ranked / per-sample `*_summary_confidences.json` files |
| `Mol1/target_manifest.json` | Target provenance, normalized template specification, cached target-only MSA paths, and `prediction_hash` |
| `Mol1/templates/` | Altloc-free, standard-AA normalized target structural template (`target_template.pdb`) |
| `Mol1/msas/` | Cached target-only `.a3m` alignments (one batched API ticket across unique target chains `>= 15 aa`; chains `< 15 aa` stored single-sequence) |
| `.campaign_state.json`, `.mpnn_sequences.json` | Campaign ledger and in-flight sequence claims |
| `.campaign_state.lock`, `.campaign_owner.lock`, `.finalize.lock`, `.mpnn_sequences.lock` | State, owner, ranking and sequence synchronization |
| `telemetry/<invocation_id>/*.jsonl` | Per-process coordinator, worker and device telemetry. Under `trajectory` events, `sub_stages.mpnn_tmol_async_wait_s` records foreground critical-path wait on async `tmol` joins (disjoint from `mpnn_relax_s` / `mpnn_score_s`), while `async_work.tmol_relax_bg_s` and `async_work.tmol_score_bg_s` report overlapped background durations separately so foreground wall time is never double-counted. |

## Utilities

| Command | Main arguments |
| --- | --- |
| `python extras/analyze_bindcraft_rejections.py` | `--input-dir DIR --filter-mode MODE [--filters-path FILE] [--recursive] [--output-dir DIR]` |
| `python extras/rescore_accepted_with_rosetta.py` | `--design-path DIR [--filter-mode MODE] [--filters-path FILE] [--fast-relax] [-w N] [--output CSV]` |
| `python3 extras/rescore_accepted_with_mol1.py` | `--design-path DIR [--settings FILE] [--top N] [--recycles N] [--samples N] [--steps N] [--seed N] [--max-rmsd A] [--no-template] [--no-msa] [--msa-server URL] [--no-fp8] [--bin PATH] [--weights-dir DIR] [--gpus LIST] [--rank-by MODE] [--force]` (also accepts `--mol1-*` aliases for Mol-1 flags and `--gpu-ids` for `--gpus`) |
| `bash extras/install_colabfold_af3.sh` | `[--prefix DIR] [--bin-dir DIR] [--weights-dir DIR] [--ref REF] [--archs "80 86 ..."] [--skip-weights] [--force]` |
| `python extras/compare_interface_metrics_all.py` | `--pdb-dir DIR [--binder-chain B] [--recursive] [--no-pyrosetta] [-w N] [--output CSV]` |
| `python extras/compare_pyrosetta_bypass_scores.py` | `--pdb-dir DIR [--binder-chain B] [--recursive] [--no-pyrosetta] [-w N] [--output CSV]` |
| `python extras/check_linux_installation.py` | `[--no-pyrosetta] [--no-tmol] [--skip-gpu-check]` |
| `JAX_PLATFORMS=metal .venv-metaljax/bin/python extras/check_apple_installation.py` | No arguments |
