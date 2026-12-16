# Changelog

Notable release changes for FreeBindCraft, summarized for protein binder design workflows.
For detailed hardware benchmarks, methodology, caveats, and raw provenance, see
[benchmark methods and campaign data](performance_data/README.md) and the
[benchmark record](performance_data/internal/benchmark-record.md).

## v2.6.0 (2026-12-16)

Cuts post-design candidate scoring, `tmol` relaxation wait time, and variable-length
ProteinMPNN / monomer validation compilation pauses—speeding up all six workload-matched
same-host paired RTX PRO 6000 Server (`driver 580.178.04`) benchmarks by **+2.7% to +26.9%**
over `v2.3.0` (plus **+26.3%** on an unmatched uniform-length PD-L1 sweep; reaching
**106.7 /hr** with 3 MPS workers, **7.49×** direct / **6.33×** bridged vs. `v1.0.7`, and
**57.0 /hr** / **74.4 /hr** warm on single-worker `3×10` Ubiquitin) while preserving
verified scoring parity and unchanged GPU memory limits (peak NVML VRAM within `+0.33 GiB`).

- **6–13× faster CPU structure scoring and DSSP analysis (measured with `tmol`; shared code also benefits `pyrosetta` and `openmm`):**
  - Adds a stat-keyed bounded coordinate and DSSP cache (`functions/scoring_cache.py`) with
    fast NumPy PDB parsing and safe BioPython fallback, caches `mkdssp` version/binary
    identity checks, and removes redundant inner-loop `gc.collect()` calls from
    `functions/biopython_utils.py`.
  - Cuts foreground candidate scoring (`mpnn_score_s`) by **84–92%** (`18.6 → 1.4 s` on
    `3×10` Ubiquitin, **13.0×**), trajectory scoring (`traj_score_s`) by **92%**, and
    monomer alignment (`monomer_align_rmsd_s`) by **59%**.
  - Verified bit-exact against stock BioPython DSSP (`0/41` mismatches on live Linux
    `mkdssp`) and preserves exact legacy `float32` sequential RMSD accumulation (avoiding
    boundary shifts where legacy `3.51` and `6.01` Å rounded to `3.50` and `6.00` Å;
    `0/10,000` diffs).
- **Deeper overlapped `tmol` relaxation with automatic PoseStack micro-batch coalescing:**
  - Replaces the single-slot asynchronous drain with a budget-bounded FIFO drain queue
    (`AsyncTmolDrainQueue`, default depth `8`, capped at `32` via
    `FREEBINDCRAFT_ASYNC_TMOL_QUEUE_DEPTH`) coupled to leader/follower `tmol` PoseStack
    micro-batch coalescing (`FREEBINDCRAFT_TMOL_COALESCE`) inside the persistent `tmol`
    worker (`functions/tmol_utils.py`, `bindcraft.py`).
  - Cuts foreground `tmol` async wait time by **36–43%** (`43.8 → 24.9 s` on `3×10`
    Ubiquitin with `6.13` / `5.59 s` non-terminal waits; `0.00 s` wait on CA2 `T1`),
    lifting single-worker `3×10` Ubiquitin throughput **+18.5% to +26.9%** over `v2.3.0`
    (**+23.1%** wall / **+27.5%** steady `T2` over `v2.5.0`) with identical `tmol`
    energies when rescoring identical structures (`max |ΔdG| = 0.000000`; normal batched
    FP32 relaxation variance `0.233 REU` mean / `3.16 REU` max per-pose) and strict FIFO
    CSV ordering.
  - Automatically clamps effective queue depth to `1` whenever persistent native `tmol`
    coalescing is disabled, unsupported, lacks batch capacity for two candidate requests,
    or uses `--relax-backend omm-cuda` (preventing PyTorch–JAX SM contention), and
    pre-signals queued jobs on `Ctrl-C` / interruption for clean teardown without spurious
    worker respawns.
- **Faster variable-length ProteinMPNN and monomer validation (`FREEBINDCRAFT_PAD_MPNN=auto`):**
  - Enables adaptive multi-bucket (`1–4` buckets) MPNN length padding by default
    (`functions/mpnn_patches.py`), failing closed to exact length whenever partitionable
    Threefry PRNG is unavailable so generated sequences remain exact.
  - Preloads ProteinMPNN on the main thread (preventing RNG races) and lowers both MPNN and
    AlphaFold2 monomer validation shapes purely abstractly via `jax.eval_shape` /
    `ShapeDtypeStruct` in the background during design (`functions/runtime_lifecycle.py`,
    `functions/val_scan.py`)—working cleanly even under `JAX_PLATFORMS=cuda` with no CPU
    backend.
  - Cuts `mpnn_gen_s` by **13.2×** on fixed-length Ubiquitin (via background MPNN
    precompilation) and **38.8–53.7×** on variable-length PD-L1 (via padding + background
    precompilation), cuts `af2_monomer_s` **1.7–5.4×** (`100%` warm hits), converges the
    legacy empty-cache (`189.7 s`) and traj-cache (`189.6 s`) Ubiquitin presets, and saves
    **−46.8 s** cold (`−6.0%`) and **−6.28 s** warm-disk (`−1.2%`) on equal-work 8-attempt
    variable-length PD-L1 sweeps with **0** LRU evictions and **−232 MiB** (cold PD-L1) /
    **−308 MiB** (Ubiquitin ABBA mean) lower peak host RSS (CA2 `2×4` RSS `+1,012 MiB`).

## v2.5.0 (2026-12-15)

Unlocks adaptive single-JIT length padding on Apple Silicon Metal and peptide / multi-stage
protocols (`3stage`, `2stage`, `greedy`), and removes the obsolete exact-length block
scheduler in favor of simpler always-on resident runtimes with uniform length sampling.

- **Adaptive length padding on Apple Silicon Metal and peptide / multi-stage protocols:**
  - Widens `FREEBINDCRAFT_PAD_DESIGN=auto` to cover Apple Silicon Metal (`metal`) and
    `4stage`, `3stage` (peptide), `2stage`, and `greedy` protocols (`mcmc` remains exact).
  - Adds Metal-aware padding ceilings (`resolve_metal_pad_limits()` in
    `functions/af2_padding.py`): `384` aa when `FREEBINDCRAFT_METAL_CHUNKING=1`,
    `406` / `1,024` aa on verified active-Flash solo `≥ 128 GiB` M5 NAX hosts, and
    `406` aa (no padding above `406`) on `≤ 96 GiB`, non-NAX, packed, or dense-fallback
    Macs. Automatic Metal buckets clamp to the target's configured max total length so
    worker admission budgets stay exact upper bounds while saved PDBs keep exact residue
    counts.
  - Fixes a Metal LayerNorm policy signature drift (`functions/val_scan.py`,
    `functions/runtime_lifecycle.py`) where lazily importing `functions.cuda_utils` during
    validation invalidated cached design/validation runtimes on trajectory 2.
  - Removes `padded_active` from `TrajectoryDesignRuntime.signature`
    (`functions/colabdesign_utils.py`) so multi-slot LRU caches retain both padded and
    exact entries cleanly when random length sampling crosses an unpadded boundary.
- **Removed obsolete length-block scheduler & simplified runtime residency:**
  - Deletes `functions/trajectory_scheduler.py`, `.trajectory-schedule*.json` checkpoints,
    worker bin partitioning (`compute_scheduler_bin_count`), Belady `eviction_candidate`,
    and `predict_scheduler_next_length_if_invariant`.
  - Makes bounded-LRU `TrajectoryDesignRuntime` and `ValidationModelRuntime` always-on,
    restores uniform per-trajectory binder length sampling across `[min_len, max_len]`,
    and enables cross-trajectory async `tmol` overlap unconditionally across variable
    binder lengths (subject to existing campaign budget and hardware headroom guards).
  - Keeps legacy `--trajectory-cache`, `--no-trajectory-cache`, `--attempts-per-length`,
    `--accepted-per-length`, and `advanced.trajectory_cache` as hidden deprecated no-ops
    (emitting a brief coordinator-only note if passed).
  - Simplifies worker VRAM planning (`functions/design_workers.py` keys multi-slot VRAM
    directly on `cache_slots > 1`), fixes scoring-backend vs. JAX-backend hint resolution
    in `bindcraft.py`, keys `TrajectoryTelemetry.record_design_residency` on padded bucket
    capacity, and skips `grad_fn` warmup when `design_algorithm == "greedy"`.

## v2.4.0 (2026-12-14)

Adds optional orthogonal post-AF2 structure validation and pose-gated ranking powered by
[Mol-1](https://github.com/molence/Mol-1) (Molence Bio; [arXiv:2612.08103](https://arxiv.org/abs/2612.08103))
via Sergey Ovchinnikov’s native C++/CUDA/Metal `cf-af3` runtime
([`colabfold-cuda`](https://github.com/sokrypton/colabfold-cuda) /
[`colabfold-metal`](https://github.com/sokrypton/colabfold-metal)). The core BindCraft
design algorithm, scoring backends, and runtime benchmarks are unchanged from `v2.3.0`
when `--mol1` is disabled.

- **Native Mol-1 co-folding validation (`--mol1`, `--rank-by mol1`):**
  - Invokes external `cf-af3 --model=mol1` with zero added PyTorch dependency and
    pure-stdlib coordinator isolation (`functions/mol1_utils.py`).
  - Uses full-depth Mol-1 defaults (`--mol1-recycles 19` = 20 trunk passes,
    `--mol1-samples 5`, `--mol1-steps 200`), conditioning target chains on an altloc-free
    normalized structural template (`Mol1/templates/target_template.pdb`) plus one batched,
    cached target-only ColabFold MMseqs2 MSA per campaign (`Mol1/msas/`). Short chains
    (`< 15 aa`) and de novo binders remain single-sequence; `--mol1-no-msa` enables
    offline template-only mode and `--mol1-msa-server URL` supports custom MMseqs2
    servers (including UniRef-only servers).
- **Pose-agreement RMSD gating and reversible 3-tier ranking:**
  - Computes target-aligned binder Cα RMSD between each accepted AF2 complex and the
    top-ranked Mol-1 `.cif` (preserving `HETATM MSE` / protonation aliases and bounded
    lazy homomer chain permutations) with an adjustable cutoff (`--mol1-max-rmsd 2.5` Å
    default; `<= 0` disables).
  - Ranks designs into strict tiers (`ok` -> `pose_mismatch` -> `clash` ->
    `failed`/unscored) by 5-sample mean symmetrized `Mol1_Interface_ipTM`, persisting
    durable results to file-locked `Mol1/mol1_scores.csv` without mutating `Accepted/` or
    `mpnn_design_stats.csv`.
  - `--finalize-only --rank-by i_pTM|ipSAE|mol1` (optionally with a new
    `--mol1-max-rmsd`) switches rankings and re-gates existing Mol-1 predictions strictly
    on CPU and offline without re-folding or network calls.
- **Inline scoring, post-worker catch-up, standalone rescorer, and installer:**
  - Scores accepted designs immediately inline when VRAM or unified-RAM headroom permits
    (fail-open and memory-capped via `--memory`), falling back to guaranteed post-worker
    catch-up after design workers release GPU memory (routing single-worker `--mol1`
    campaigns through the coordinator for 100% VRAM handoff, with single-flight weight
    warmup and dynamic multi-GPU queue scheduling).
  - Adds standalone pure-stdlib rescorer `extras/rescore_accepted_with_mol1.py`
    (supporting `--top N`, `--gpus`, `--max-rmsd`, `--force`, and provenance-hashed cache
    reuse) and optional installer `extras/install_colabfold_af3.sh` (also wired via
    `--with-mol1` in `install_linux.sh` / `install_apple_silicon.sh`, supporting Linux
    `x86_64`/`aarch64` CUDA toolkits with `libcublas.so` verification, `--rpath`,
    `--archs`, and Apple Silicon Metal).

## v2.3.0 (2026-12-14)

Focused on faster out-of-the-box NVIDIA single-worker campaigns, fewer compilation pauses
during variable-length binder sweeps, and larger target–binder complexes without chunking
on 16–48 GB workstation GPUs.

- **In-memory `tmol` pose reuse and cross-trajectory overlap (`+4.4%` to `+20.1%` faster
  external throughput and `+1.6%` to `+25.7%` faster warm steady-state across all seven
  paired RTX PRO 6000 workloads; `6.12×` MPS / `4.79×` non-MPS vs. `v1.0.7`):**
  - `tmol` now reuses each relaxed structure in memory for interface scoring (still
    writing the requested output PDBs while avoiding an intermediate reload from disk),
    and 80+ GB NVIDIA GPUs relax up to 8 candidates per batch by default
    (`FREEBINDCRAFT_TMOL_RELAX_BATCH_SIZE`).
  - On eligible Apple Silicon hosts and single-worker `>= 40 GiB` NVIDIA GPUs without an
    active NVIDIA MPS daemon, FreeBindCraft can now start designing the next trajectory
    while finishing `tmol` relaxation and scoring for the previous one
    (`FREEBINDCRAFT_ASYNC_TMOL_CROSS_TRAJ`).
  - On the 3-trajectory × 10-sequence Ubiquitin benchmark, foreground waiting time for
    validation and scoring fell from `156.1` to `102.5 s` (**−34.3%**, lifting warm
    throughput from `48.2 → 60.5 /hr` and cutting wall time `327.6 → 272.9 s`, **−16.7%**;
    **4.33×** faster than `v1.0.7`'s `1,181.3 s` OpenMM run), and on 4-length PD-L1 from
    `86.9` to `47.3 s` (**−45.6%**). A separate confirmatory paired run on a second RTX
    PRO 6000 Server host also showed `7/7` faster `v2.3.0` external throughput (`+1.7%`
    to `+10.9%`; full host/driver provenance in the [benchmark record](performance_data/internal/benchmark-record.md)).
    In a 20-complex check, in-memory scoring matched standalone
    rescoring of the same relaxed PDBs within **≤ 0.01 REU** (**≤ 0.04 REU** after
    `Bio.PDB` re-alignment).
- **Adaptive length padding for variable-length binder sweeps:**
  - When a target JSON specifies a binder length range (e.g., `65–150` residues) with
    more distinct lengths than resident cache slots, FreeBindCraft automatically groups
    nearby lengths into shared padded shapes on CUDA 4-stage design
    (`FREEBINDCRAFT_PAD_DESIGN=auto`) and validation (`FREEBINDCRAFT_PAD_VALIDATION=auto`).
    Fixed-length campaigns remain unpadded by default.
  - In a separate 8-length PD-L1 ablation (`[65–150 aa]`, padding off vs. auto on commit
    `b2adc320`), cold design runtime misses dropped from **8 to 3**, reducing AlphaFold2
    design time by **19.2%** and total cold runtime by **11.3%** (`1,101.0 → 977.0 s`),
    while warm cached replay was **+2.8%** slower (`574.9 → 591.0 s`; below the script's
    strict `−15% cold / ≤+1% warm` internal gate). All **122/122** padded-run output PDBs
    (`238/238` across all four padded and unpadded runs) kept exact requested chain lengths.
  - Scoped FP32 parity checks verified minimum gradient cosine `0.999817` for padded vs.
    unpadded design across 8 PD-L1 boundary lengths, `0.99999989` for unpadded
    dead-dropout pruning (`146` & `406 aa`), and `Cα RMSD ≤ 3.2×10⁻⁵ Å` across 3-recycle
    padded validation modes (`617 → 640 aa`).
- **Higher unchunked complex limits on 16–48 GB NVIDIA GPUs (live `v1.0.7` vs. `v2.3.0`
  production-cap ladders verified):**
  - Staged in-process memory calibration and live production-budget (`0.85 + tmol`)
    sweeps raise single-worker non-MPS unchunked ceilings from **384 → 448 residues on
    16 GB** (RTX A4000, `1.25×` faster step and `−1.35 GiB` peak memory at `448 aa`),
    **512 → 640 residues on 24 GB** (RTX 4090, `1.13×` faster and `−2.78 GiB` at `640 aa`
    vs. `v2.2.0`; `2.61×` faster and `−43%` memory at `512 aa` vs. stock `v1.0.7`, which
    OOMs at `617 aa`), and **768 → 960 residues on 48 GB** (L40S, `1.16×` faster and
    `−6.39 GiB` at `960 aa` vs. `v2.2.0`; `2.81×` faster and `−51%` memory at `617 aa` vs.
    stock `v1.0.7`, which OOMs at `768 aa`, with Flash chunking extending to **1,024
    residues**); RTX 5090 (32 GB) stays at `768 aa` for safety margin, and RTX PRO 6000
    (96 GB) runs **1,280 residues** unchunked (`3.91×` faster and `−58%` memory at `768 aa`
    vs. stock `v1.0.7`). Multi-worker GPU packing and active NVIDIA MPS sessions retain
    conservative limits (`384 / 512 / 768 / 1,024 / 1,280`).
- **Faster AlphaFold2 validation passes on NVIDIA GPUs:**
  - Streamlined validation layers and removal of unused inference dropout steps sped up
    paired AlphaFold2 validation passes by **7.8–16.7%** on L40S (`146`, `406`, and
    `617 aa`) and **0.9–17.0%** on RTX PRO 6000 (`146`, `406`, `617`, and `640 aa`;
    **4.3–17.0%** on 8-aligned lengths).
- **Automatic `omm-cuda` setup, Docker pre-build, and B200 (`sm_100`) coverage:**
  - `install_linux.sh` now compiles the optional native CUDA Amber relax helper
    (`third_party/omm_relax/bin/omm-relax`) automatically when a usable `nvcc` (verified
    to have `cuda_runtime.h` headers) is installed, `Dockerfile` pre-builds a portable
    multi-architecture binary (`sm_80,86,89,90,100,120` + PTX, including NVIDIA B200) in
    a separate build stage with zero runtime image bloat, and `bindcraft.py` automatically
    compiles or refreshes `omm-relax` on first `omm-cuda` use under a process-safe lock
    (once in the coordinator before spawning multi-worker runs; set
    `BINDCRAFT_OMM_RELAX_AUTO_BUILD=0` to require a pre-built binary).

## v2.2.0 (2026-12-11)

- **Faster single-worker campaigns (`1.07–1.24×` default `tmol`; `1.12–1.27×` with opt-in
  `omm-cuda` trajectory relaxation):** Enabled `--trajectory-cache` by default with
  bounded memory eviction (`3.74 GiB` live / `4.93 GiB` peak across a 20-trajectory
  soak), added background validation compilation (**17.1–21.5×** lower aggregate
  first-model complex validation time on PD-L1), consolidated validation graphs (`24/24`
  fresh-process cache hits), sped up ProteinMPNN **4.9–6.7×**, disabled trajectory
  plots/animations by default (`--plots` / `--animations` opt-in), and added
  `--warmup-only`.
- **Flagship NVIDIA MPS auto-packing:** Automatic per-GPU MPS detection unlocks
  `auto k=3` (`N ≤ 160`) and `auto k=2` (`161–224` residues) on dedicated `≥ 70 GiB`
  Hopper/Blackwell GPUs (`+44.5%` to `+112.2%` steady-state throughput vs. single-worker).
- **Opt-in GPU AMBER trajectory relaxation & multi-worker fix:** Added
  `--trajectory-relax-backend omm-cuda` (**27–58×** faster clash relaxation with `70/70`
  exact clash agreement while preserving `tmol` MPNN scoring) and resolved a multi-worker
  AlphaFold2 parameter-loading race (`0/240` corrupted MPNN rows across 24 worker runs
  executed in 3-worker MPS waves).

## v2.1.0 (2026-12-10)

- **Larger target–binder complexes on NVIDIA GPUs:** Memory-aware Flash attention chunking
  extended isolated fast-path design to **768 residues on 24 GB** (RTX 4090), **1,024 on
  48 GB** (L40), and **1,280 on 96 GB** (RTX PRO 6000), speeding up 16 GB and 24 GB
  memory-constrained campaigns **2.56–2.57×**.
- **Background `tmol` overlap and full disk-cache persistence:** Overlapped `tmol`
  relaxation/scoring with monomer AlphaFold2 validation (**−11.5%** Ubiquitin campaign
  wall time) and lowered compilation cache thresholds for faster campaign restarts.
- **Apple Silicon `MetalJAX 0.11.9+fbc5`:** Cut `tmol` relaxation memory **42%**,
  unlocked **617-residue** unchunked complexes on 128 GB M5 Max with zero swap, and
  added experimental opt-in Flash attention for M1–M4 Macs.

## v2.0.0 (2026-12-08)

- **Accelerated CUDA & Apple Silicon kernels:** Up to **4.3×** faster CA2 (`406 aa`)
  and **3.1×** faster Ubiquitin (`146 aa`) workflows on NVIDIA GPUs (with up to **47%**
  lower peak VRAM), and up to **2.4×** faster workflows on Apple M5 Max.
- **Automatic multi-GPU / multi-worker coordination & live results:** Added
  `--workers-per-gpu auto`, persistent XLA compilation caching, atomic incremental
  `final_design_stats.csv` updates during active campaigns, and sidecar telemetry.
- **Licensing:** Contributions from `v2.0.0` onward are governed by the
  [Ariax Bio Source-Available License 1.0](LICENSE) (free for academic research,
  internal commercial drug discovery, and non-hosted contracted design work).

## v1.0.9 (2026-11-29)

- Hardened `tmol` interface scoring, buried unsatisfied H-bond counts, CSV header
  migration, and filter reliability (matching PyRosetta interface residue and H-bond
  counts on 5/5 identical PD-L1 complexes).

## v1.0.8 (2026-11-19)

- Added the PyTorch/`tmol` PyRosetta-free relaxation and Rosetta `beta_nov16` scoring
  backend (`--backend tmol`).

## v1.0.7 (2026-10-29)

- Optimized native Apple Silicon execution and OpenMM/FASPR PyRosetta-free workflows
  with ipSAE ranking (`--rank-by ipSAE`).
