# Changelog

Notable release changes for FreeBindCraft, summarized for protein binder design workflows.
For detailed hardware benchmarks, methodology, caveats, and raw provenance, see
[benchmark methods and campaign data](performance_data/README.md) and the
[benchmark record](performance_data/provenance/benchmark-record.md).

## v3.0.1 (2026-12-31)

Prevents `ariax-formers` `.pth` autoloader (`ariax-formers activate`) double-patching when
running FreeBindCraft inside an activated virtualenv across Apple Silicon Metal, Cloud TPU,
and NVIDIA CUDA:

- **Explicit-API `.pth` autoloader target declaration (`functions/__init__.py`):**
  - Declares `__ariax_formers_explicit_api_targets__ = ("colabdesign", "custom_design")`
    immediately after `__ariax_formers_explicit_api__ = 1` (before importing `colabdesign`),
    allowing `ariax-formers >= 1.1.0` `sitecustomize.py` to yield cleanly on `colabdesign`
    while preserving pre-PJRT Metal setup and FreeBindCraft's explicit CUDA
    `get_plugin("colabdesign").patch()` call.
- **Pure-`sys.modules` defensive `ColabDesignPlugin` unpatch (`functions/ariax_formers_bridge.py`, `functions/ariax_metal_bridge.py`, `functions/ariax_tpu_bridge.py`, `functions/metal_utils.py`, `functions/tpu_utils.py`, `functions/cuda_utils.py`):**
  - Adds zero-eager-import `unpatch_colabdesign_plugin_if_active()` to protect users on
    pre-`1.1.0` `ariax-formers` `.pth` hooks or scripts that import `colabdesign` before
    `functions`, running before Metal/TPU/graph patches are installed so `unpatch()` never
    clobbers `af2_graph_patches` (`InvariantPointAttention`), as well as on non-`ariax`
    (`--kernel-backend legacy|off`, `--no-fast-kernels`) early returns.
- **Verification (`tests/test_ariax_formers_bridge.py`):**
  - Verified live on Apple Silicon M5 Max (`MetalJAX 0.11.9+fbc8`, PyPI `ariax-formers==1.1.0`)
    with `ariax-formers activate` enabled across normal import, adversarial `colabdesign`-first
    import, `--no-fast-kernels`, and full `extras/check_apple_installation.py` (`0` NaNs, `0`
    `UnexpectedTracerError`), plus expanded unit and AST hygiene tests.

## v3.0.0 (2026-12-29)

Integrates the standalone [**`ariax-formers`**](https://github.com/cytokineking/ariax-formers) AlphaFold2 engine across all three
accelerator families—**NVIDIA CUDA GPUs** (`sm_80`, `sm_86`, `sm_89`, `sm_90a`, `sm_120a`),
**Google Cloud TPUs** (all three generations `v5e`, `v5p`, and `v6e` auto-enabled with the
10-op Mosaic stack), and **Apple Silicon** (bundled `MetalJAX 0.11.9+fbc8` full native Metal
trunk + high-memory flush-threshold unlock, with zero-regression `MetalJAX 0.11.9+fbc7`
fallback)—delivering up to **`2.41×`** over same-host `v2.8.0` on CUDA (**`18.95×`** over
FreeBindCraft `v1.0.7` with stock AF2 kernels and OpenMM; **`20–27×`** projected with early exit),
**`1.19–1.53×`** over `v2.8.0` on Apple M5 Max (`1.45–1.81×` across `512–1,280 aa` unchunked with
`0` swap), **`+9.6%` to `+14.4%`** end-to-end `C406` (`1.52–1.62×` AF2) across all Cloud TPU
generations, up to **`70%`** lower peak campaign VRAM, and **`1,536-residue`** unchunked design on
80–96 GB GPUs (`1,280 aa` verified on M5 Max).

- **Unified `ariax-formers` bridge & `--kernel-backend` control (`functions/ariax_formers_bridge.py`):**
  - Adds `--kernel-backend auto|ariax|legacy|off` (and `FREEBINDCRAFT_KERNEL_BACKEND`) across
    CLI, multi-worker coordinators (`functions/design_workers.py`), CUDA, Cloud TPU, and Metal
    with zero heavy top-level imports.
  - Integrates exclusively through `ariax-formers`'s public `ariax_formers.af2`, `metal`,
    and `tpu` APIs with explicit Tier-1 ownership (`__ariax_formers_explicit_api__ = 1` in
    `functions/__init__.py`) and activates native CUDA 48-block Evoformer, 4-block Extra-MSA,
    2-block Template-Pair, and 8-layer IEEE-FP32 StructureModule via host-side Tier-1
    `PackedModelSlabs` injection covering all FreeBindCraft call paths (`val_scan.py`,
    `af2_padding.py`, `af2_loss_patches.py`, `colabdesign_utils.py`, `cuda_batched_val.py`).
  - Automatically falls back to `cuEquivariance==0.14.0` + Pallas legacy kernels on unsupported
    CUDA architectures (e.g., Blackwell datacenter B200 `sm_100a`), when `ariax-formers` is not
    installed, or when `--kernel-backend legacy` / `AFM_DISABLE=1` is set.
- **Elastic `cuda_async`, VMM external activation tape, headroom budgeting & Hopper guard:**
  - Automatically pairs `AFM_EXTERNAL_TAPE=1` with `XLA_PYTHON_CLIENT_PREALLOCATE=false`,
    `XLA_PYTHON_CLIENT_ALLOCATOR=cuda_async`, eager FFI dispatch (`AFM_CMDBUF=0`), and
    `AFM_EXTERNAL_TAPE_RESERVE_GIB` computed from total GPU VRAM, complex length, scoring
    backend (`tmol` / `openmm`), and staggered multi-worker rungs so external GPU helpers and
    co-tenant MPS workers run cleanly down to 16 GB cards (`RTX A4000`).
  - Automatically sets `AFM_SM90_EXTRA_FAST=0` on Hopper (`cc == (9, 0)`) unless explicitly
    overridden, avoiding upstream SM90 invalid-argument failures during `256 < L < 512` monomer
    validation while keeping native CUDA Extra-MSA active across all lengths.
  - Cuts peak campaign VRAM up to **`−70%`** (`80.0 → 24.4 GiB` on RTX PRO 6000 `P218`,
    `66.7 → 23.3 GiB` on H100 SXM `P218`, `25.7 → 15.3 GiB` on RTX 5090 `U146`) and lifts
    verified unchunked AF2 multimer design ceilings to **`512 aa`** (16 GB), **`768 aa`**
    (24 GB RTX 4090 & 32 GB RTX 5090), **`1,024 aa`** (48 GB L40S), and **`1,536 aa`** on
    80–96 GB (A100 PCIe, H100 SXM `9.6 s/step`, RTX PRO 6000 `11.6 s/step`).
- **Strictly equal-work 13-platform fleet results (`119` arms, `0` audit issues):**
  - **RTX PRO 6000 (`96 GB · sm_120a`):** `U146` **`285.7 /hr`** (`openmm*` MPS `w=3`,
    **`1.90×`** vs. same-host `v2.8.0`'s `150.4 /hr`, **`18.95×`** vs. `v1.0.7`'s `15.1 /hr`),
    **`216.9 /hr`** (`tmol` MPS `w=3`, **`14.38×`**), **`192.0 /hr`** (`openmm*` non-MPS,
    **`1.87×`**), **`128.2 /hr`** (`tmol` non-MPS, **`1.68×`**); `P218` **`88.9 / 115.1* /hr`**
    (**`1.69–1.89×`**); `C406` **`34.6 / 44.0* /hr`** (**`2.07–2.41×`** vs. `v2.8.0`,
    **`9.65–12.25×`** vs. `v1.0.7`).
  - **H100 SXM (`80 GB · sm_90a`):** `U146` **`268.9 /hr`** (`openmm*` MPS `w=3`,
    **`1.99×`** vs. `v2.8.0`, **`17.12×`** vs. `v1.0.7`), **`180.4 /hr`** (`tmol` MPS `w=3`),
    **`193.5 /hr`** (`openmm*` non-MPS, **`2.11×`**); `P218` **`69.7 / 120.2* /hr`**
    (**`1.65–2.17×`**); `C406` **`32.2 / 43.6* /hr`** (**`1.98–2.31×`** vs. `v2.8.0`,
    **`9.87–13.39×`** vs. `v1.0.7`).
  - **RTX 5090 / RTX 4090 / L40S / A100 PCIe / RTX A4000:** Consistent **`1.39–2.33×`** gains
    over same-host `v2.8.0` across all 5 architectures (`RTX 5090` `182.3* /hr` U146 &
    `36.3* /hr` C406; `RTX 4090` `153.1* /hr` U146 & `24.2* /hr` C406; `L40S` `101.0* /hr` U146
    & `19.7* /hr` C406; `A100 PCIe` `108.1* /hr` U146 & `15.2* /hr` C406; `RTX A4000`
    `43.5* /hr` U146 & `5.5* /hr` C406;
    [v3.0.0 equal-work fleet CSV](performance_data/figures/fleet_throughput_v30.csv) ·
    [v3.0.0 benchmarks](performance_data/README.md#improvements-in-v300)).
- **Full 10-op Cloud TPU Mosaic (`functions/ariax_tpu_bridge.py`, all 3 TPU gens auto-enabled):**
  - Wires all 10 `ariax-formers` Cloud TPU Mosaic kernels (`pallas_ln_bf16`, `fused_pair_residual`,
    `opm_mosaic`, `msa_row_ln_proj_bias`, `triattn_fused_v2_resident`, `trimul_3stage_resident`,
    `pair_transition_mosaic`, `evo_pair_boundary_resident`, `fast_ipa_fp32`, and
    `w3_remat_tiers`) plus `FREEBINDCRAFT_TPU_ALIGN32=1`, eliminating Gen-5 cold-compile blowup
    (`58.5–86.7 s`) and promoting `v5e`, `v5p`, and `v6e` to automatic `ariax` dispatch.
  - Same-host equal-work results: **`TPU v5p-8`** `U146` `72.4 → 76.2 /hr` (`+5.2%`),
    `P218` `44.5 → 48.4 /hr` (`+8.8%`), `C406` `27.3 → 31.0 /hr` (**`+13.6%`**, AF2 **`1.52×`**,
    **`9.5×`** FreeBindCraft `v1.0.7` H100); **`TPU v6e-4`** `U146` `74.2 → 75.7 /hr` (`+2.0%`, AF2 `1.47×`),
    `C406` `24.9 → 28.3 /hr` (**`+13.9%`**, AF2 **`1.60×`**, **`8.7×`** FreeBindCraft `v1.0.7` H100);
    **`TPU v6e-1`** `P218` `15.7 → 16.4 /hr` (`+4.7%`), `C406` `8.04 → 8.81 /hr` (**`+9.6%`**);
    **`TPU v5e-1`** `P218` `13.5 → 13.8 /hr` (`+2.8%`), `C406` `5.43 → 6.21 /hr` (**`+14.4%`**,
    AF2 **`1.62×`**); `C406 ΔpLDDT = 0.00009–0.00018`, `padded_tail_grad = 0.00000`.
- **Full Apple Silicon `MetalJAX 0.11.9+fbc8` native trunk & high-memory flush-threshold unlock (`functions/ariax_metal_bridge.py`, `functions/metal_memory_policy.py`):**
  - Upgrades pinned Apple Silicon runtime (`installation/metaljax/release.json`,
    `installation/apple-silicon-requirements.txt`, `extras/check_apple_installation.py`) to
    **`MetalJAX 0.11.9+fbc8`** (`caps=0xdffffbff`, `caps_v2=0xfffedffffbff`), activating all 7
    native Metal full-trunk hooks (`metal_slab_injector`, `evo_trunk_grad_m8`,
    `extra_msa_pair_only`, `template_stack_m7`, `flash_ipa_fp32`, `lowercache_m7`, `pool_rng_m8`)
    automatically when `MetalJAX` exposes `caps & (0x4000 | 0x8000)`, paired with
    `resolve_m6_flush_env()` (`FREEBINDCRAFT_METAL_M6_FLUSH_UNLOCK`, 84/70 GiB flush thresholds
    on 128 GiB Macs). Existing `MetalJAX 0.11.9+fbc7` (`caps=0x3ff`) installs stay cleanly gated
    on `v2.8.0`'s `fbc7` `T=4` stack (`0.0%` regression, with a graceful upgrade warning in
    `extras/check_apple_installation.py`).
  - Same-host Apple M5 Max (`128 GiB`, `MetalJAX 0.11.9+fbc8`) results: `U146` `30.6 → 36.3 /hr`
    (**`1.19×`**, **`2.3×`** FreeBindCraft `v1.0.7` H100, paired `seed=1`), `P218` `13.5 → 20.2 /hr` (**`1.49×`**),
    `C406` `4.66 → 7.14 /hr` (**`1.53×`**, **`2.2×`** FreeBindCraft `v1.0.7` H100), and verified unchunked
    `512–1,280 aa` design scaling **`1.45–1.81×`** (`50.2 s/step` at **`1,280 aa`**, `0` swap).
    Parity: `design_p218 1.82×` (`Δloss 0.00098`), `val_p218 1.61×` (`model_2 ΔpLDDT 0.00011`),
    `t4_u146 1.87×`, `19/19` live Metal unit tests passing.
- **Installer/Docker packaging, 3-way parity & smoke verification:**
  - `install_linux.sh`, `install_apple_silicon.sh`, and `Dockerfile` install
    [`ariax-formers`](https://github.com/cytokineking/ariax-formers) (`ariax-formers>=0.1.0`)
    from PyPI automatically (`--no-ariax-formers` opt-out, `--ariax-formers SPEC` /
    `FREEBINDCRAFT_ARIAX_FORMERS_SPEC` override), prebuilding CUDA kernels on Linux while
    keeping `cuequivariance*==0.14.0` as fallback.
  - Harmonizes `LICENSE` (`Ariax Bio Source-Available License 1.2`, `LicenseRef-AriaxBio-SAL-1.2`,
    Section 9), `AGENTS.md`, `CLAUDE.md`, `.claude/settings.json`, `docs/AI_POLICY_RATIONALE.md`,
    and `LICENSES/` across repository, container, and source SPDX headers.
  - Verified via 3-way CUDA parity vs. stock `--no-fast-kernels` (`0.00001–0.00051` pLDDT and
    `0.00003–0.00029` `i_pTM` on 3-helix PD-L1 complex validation—`3.4×` closer `i_pTM` at `r=3`
    than legacy kernels—`0.00043` pLDDT on `r=0` Ubiquitin monomer, `0.00000` graph-patch
    isolation delta), Cloud TPU parity (`C406 ΔpLDDT = 0.00009–0.00018`,
    `padded_tail_grad = 0.00000`), Apple Silicon native Metal parity (`model_2 ΔpLDDT = 0.00011`,
    `Δloss = 0.00098`), and live filtered PD-L1 acceptance smoke testing.

## v2.8.0 (2026-12-23)

Delivers multi-architecture NVIDIA CUDA kernel acceleration (Ampere through Blackwell),
first-class Google Cloud TPU support (`v5e` / `v6e` / `v5p`) with a vendored JAX/Pallas
Mol-1 backend (`mol1_tpu`), the Apple Silicon `MetalJAX 0.11.9+fbc7` batched design and
validation stack, an epitope-aligned Mol-1 interface pose gate with 18-column 4-tier
ranking, and an 84% reduction in redundant unit tests alongside full 14-SKU fleet
throughput benchmarks.

- **Multi-architecture NVIDIA CUDA optimizations (Ampere → Blackwell):**
  - Adds BF16 Evoformer/ExtraMSA parameter casting (`functions/af2_weights_bf16.py`),
    custom Pallas/Triton fused LayerNorm and Mode-A `PairTransition` kernels
    (`functions/af2_kernels_pallas.py`), Hopper SM90 WGMMA `TriangleAttention`
    (`functions/cuda_triattn_sm90.py`, unlocking **1,280-residue** unchunked/chunked
    design on 80 GB H100 via `chunk_b=256`), in-process `jax.vmap` batched complex/monomer
    validation (`functions/cuda_batched_val.py`), CUDA policy dispatch
    (`functions/cuda_policy.py`), and `cuda_async` memory pool support
    (`functions/cuda_mempool.py`).
  - Lifts same-host **RTX PRO 6000** Ubiquitin `146 aa` throughput to **`143.0 /hr`**
    (`openmm*` MPS `w=3`, **`9.48×`** vs. `v1.0.7`'s `15.1 /hr`, **`+13.7%`** over
    same-host `v2.7.0`'s `125.8 /hr`), **`112.5 /hr`** (`tmol` MPS `w=3`, **`7.46×`**),
    **`102.5 /hr`** (`openmm*` non-MPS, **`6.80×`**), and **`72.8 /hr`** (`tmol` non-MPS,
    **`4.83×`**, **`+5.5%`** over `v2.7.0`).
  - Lifts same-host **H100 SXM** to **`137.1 /hr`** (`openmm*` MPS `w=3`, **`8.73×`** vs.
    `v1.0.7`'s `15.7 /hr`, **`+5.4%`** over `v2.7.0`) and **`18.9 /hr`** (`openmm*`,
    **`5.79×`**) / **`16.5 /hr`** (`tmol`, **`5.07×`**) on 406-residue CA2—the fastest
    single-GPU CA2 throughput in the fleet.
  - Benchmarked with direct same-SKU `v1.0.7` baselines across **8 NVIDIA GPUs**
    (`RTX PRO 6000`, `H100 SXM`, `RTX 5090`, `L40S`, `L40`, `RTX 4090`, `A100 PCIe`,
    `RTX A4000`): **`2.83–9.48×`** on U146 and **`3.29–5.79×`** on C406
    ([fleet ledger CSV](performance_data/figures/fleet_throughput_v28.csv) ·
    [v2.8.0 fleet benchmarks](performance_data/README.md#improvements-in-v280)).
- **Google Cloud TPU support (`v5e`, `v6e`, `v5p`) & vendored `mol1_tpu`:**
  - Adds end-to-end Cloud TPU execution (`functions/tpu_policy.py`, `functions/tpu_env.py`,
    Pallas TPU `TriangleAttention`, automatic per-chip worker scheduling via `--gpus`, and
    async CPU `tmol` relaxation; OpenMM is cleanly blocked on TPU).
  - Measured across 5 Cloud TPU configurations (6 slice layouts, async CPU `tmol`):
    - Single chip: **`19.5 /hr`** U146 / **`5.5 /hr`** C406 on `v5e-1` (`1.45×` C406 fast
      kernels), **`25.3 /hr`** / **`8.0 /hr`** on `v6e-1` (`1.52×` C406 fast kernels), and
      **`24.8 /hr`** / **`8.8 /hr`** on `v5p` 1-chip (`1.67×` C406 fast kernels).
    - 4-chip slices: **`54.2 /hr`** U146 (`62.9 /hr` warm) / **`16.9 /hr`** C406 on
      `v5e-4`, **`74.3 /hr`** U146 (`87.7 /hr` warm) / **`24.9 /hr`** C406 on `v6e-4`, and
      **`72.1 /hr`** U146 / **`27.4 /hr`** C406 (`28.6 /hr` warm) on `v5p-8`—the fastest
      CA2 throughput across all tested hardware.
  - Vendors JAX/Pallas `functions/mol1_tpu/` and wires `extras/install_colabfold_af3.sh --tpu`
    for `cf-af3 --model=mol1` on Cloud TPU VMs—including 128-row chunked MSA embedding &
    MSA stack, compact `uint8`/`bool` 20-pass MSA buffers, deterministic XLA depth
    bucketing, optional `FREEBINDCRAFT_MOL1_TPU_MAX_MSA` cap, and `--job` `modelSeeds`
    support so deep MSAs fit cleanly on 16 GiB `v5e-1` without XLA cache thrashing;
    verified live on `v6e-1` scoring PD-L1 at **`30.1 s/design`**, catching a real
    `pose_mismatch` (`iB-RMSD = 16.83 Å`, `Fnat = 0.14`) alongside a passing `ok` design
    (`iB-RMSD = 1.59 Å`, `Fnat = 0.93`, `ipTM = 0.9411`), plus zero-refold
    `--finalize-only --no-mol1-pose-gate` re-gating.
- **Apple Silicon `MetalJAX 0.11.9+fbc7` acceleration stack:**
  - Upgrades default Apple Silicon setup (`install_apple_silicon.sh`,
    `extras/check_apple_installation.py`) to `MetalJAX 0.11.9+fbc7` (`caps=0x3ff`), adds
    native solo-worker `T=4` batched design (`functions/metal_batched_design.py`, `N <= 256`
    on `≥ 64 GiB` Macs; disable via `FREEBINDCRAFT_METAL_DESIGN_BATCH=0`), and native
    batched validation (`functions/metal_batched_val.py`, `B=2` complex / `B=10` monomer).
  - On a 128 GiB Apple M5 Max (`macOS 27.0.1`, `0` swap pageouts), reaches **`31.2 /hr`**
    external U146 (`30.3 /hr` batch-2 warm; `31.9 /hr` warm scalar, **`2.07×`** vs.
    `--no-fast-kernels`'s `15.4 /hr` and **`~1.97×`** vs. `v2.1.0 fbc5`'s `16.2 /hr`),
    **`13.5 /hr`** PD-L1 (`218 aa`), and **`4.7 /hr`** CA2 (`406 aa`, **`>3×`** vs.
    `--no-fast-kernels` which timed out at `3,600 s` after 1/2 trajectories).
- **Mol-1 epitope-aligned interface pose gate & 18-column 4-tier ranking:**
  - Replaces global target-aligned binder Cα RMSD gating with a strict epitope-aligned
    interface pose gate (`functions/mol1_utils.py`): freezes target epitope (`< 10 Å`),
    binder interface (`< 8 Å`), and native residue contacts (`< 5 Å`) on the reference AF2
    complex, superimposes on target epitope backbone (`N, CA, C, O`), and requires
    **`Mol1_iB_RMSD <= 2.5` Å** (`--mol1-max-rmsd`), **`Mol1_Fnat >= 0.50`**, and
    **`Mol1_Epitope_RMSD <= 2.5` Å** alongside `Mol1_has_clash == 0`.
  - Upgrades `Mol1/mol1_scores.csv` from 12 to 18 columns (migrating legacy rows
    automatically and recomputing interface metrics offline from cached CIFs while
    preserving legacy `ok` verdicts when cached CIFs are absent), enforces strict 4-tier
    ranking (`ok` → `unverified_pose` → `pose_mismatch` → `clash` → `failed`), and adds
    `--no-mol1-pose-gate` for clash-only ranking.
- **Release hardening, license notices, and test-suite overhaul:**
  - Resolved RC P0/P1 seams (D2H sync regression in design loops, CI coverage gaps, and
    updated `THIRD_PARTY_LICENSES.md` notices for vendored TPU/CUDA/Metal components).
  - Streamlined redundant unit tests by **84.1%** (`66 → 21` test
    files, `887 → 141` tests, `−45,808` lines removed) while preserving and tightening
    repository contract linting (`13/13`), pure-stdlib tests (`34/34`), CPU-JAX seam and
    5.3 GB real-weight AF2 parity tests (`99/99`), live Apple Silicon Metal GPU parity
    (`5/5`), and `tmol` physics/FreeSASA tests (`8/8`).

## v2.7.0 (2026-12-18)

Adds empirical trajectory early exit (now enabled by default in `safe` mode), parallel CPU
PyRosetta relaxation and scoring, per-backbone Mol-1 selection (`--mol1`) with unified
`--screen-all-mpnn` screening across all backends, and mandatory `FASPR` side-chain repacking +
native CUDA Amber99SB (`omm-cuda`) default relaxation for `--backend openmm`.

- **Empirical trajectory early exit (`--early-exit safe` default; `balanced` / `shadow` / `off`):**
  - Implements zero-dependency 8-scalar linear checkpoint models (`functions/early_exit.py`)
    derived from 149,995 historical filtered BindCraft trajectories across 640 campaigns
    (strict 5-fold cross-validation; [methodology](docs/early_exit.md)).
  - **`safe` (default):** Evaluates Step 75 with automatic protection for Step-50 β-sheet-flagged
    4-stage trajectories, stopping **30.0%** (miniprotein) / **39.9%** (peptide) of all
    trajectories (including stock Step-50 exits) while retaining **99.17%** / **99.58%** of
    productive trajectories, **0 / 507** wiped campaigns, and the best `i_pTM` score in all
    **507 / 507** productive campaigns (**+5.2%** to **+24.7%** projected productive
    trajectories/GPU-hr; **+6.0%** to **+24.7%** elite `i_pTM ≥ 0.80` hits/GPU-hr; pruned
    miniprotein trajectories average **−0.060** lower `i_pTM`).
  - **`balanced` (opt-in):** Evaluates 5 checkpoints (steps 35, 50, 75, 90, and causal
    pre-MPNN), stopping **40.2%** / **45.9%** of all trajectories while retaining **96.47%** /
    **97.46%** of productive trajectories and the best `i_pTM` score in **97.4% / 100%** of
    productive campaigns (**+12.5%** to **+43.4%** projected productive trajectories/GPU-hr;
    **+14.6%** to **+41.8%** elite `i_pTM ≥ 0.80` hits/GPU-hr; pruned miniprotein
    trajectories average **−0.032** lower `i_pTM`; `2 / 469` β-rich miniprotein campaigns
    wiped at Step 35).
  - Automatic guardrails step down thresholds on flexible and 4-stage interface-redesign
    presets and auto-disable early exit on β-sheet, `peptide_3stage_multimer_mpnn*` (kept in
    `bypass` for `v2.7.0` to protect hard low-hit-rate peptide targets despite `137/137`
    offline replay on higher-hit-rate Wave 1 targets; revisiting in `v2.8`), filterless
    (`no_filters.json` / `{}`), 4-stage `optimise_beta=false`, and uncalibrated custom
    schedules (`--early-exit off` disables empirical early exit while retaining stock
    rejection checks).
  - `--early-exit shadow` writes per-trajectory exit gates, checkpoint features, logits,
    cutoffs, and `safe`/`balanced` decisions to `<design_path>/early_exit_shadow.jsonl`
    without stopping any trajectory.
- **Parallel PyRosetta CPU worker pool (`--pyrosetta-workers auto` on Linux):**
  - Adds persistent spawned CPU workers (`functions/pyrosetta_async.py`,
    `functions/pyrosetta_worker.py`) sized automatically to available cores, container CPU/RAM
    limits, and host memory (scaling up to 40 workers to relax an entire MPNN candidate wave
    in parallel), with warm worker reuse, atomic accepted-design publication under campaign
    caps, and clean interruption teardown.
  - Cuts 20 identical PD-L1 structures on RTX PRO 6000 from **253.8 s** (sync) to **66.4 s**
    (`w=4`, **3.82×**) and **28.6 s** (`w=14` auto, **8.88×**), cuts a fixed 40-pose L40S
    workload **4.53×** (`934.5 → 206.3 s`), cuts a 20-attempt filtered PD-L1 campaign on L40S
    from **99.3 to 44.2 min** (**2.25×**, scoring 180 vs. 140 poses), and matches synchronous
    PyRosetta with `0.0` diff across 14/14 metrics under fixed Rosetta seeds (2 tested poses).
    Pass `--pyrosetta-workers 0` to run sequentially.
- **Per-backbone Mol-1 selection (`--mol1`) and unified full-pool MPNN screening (`--screen-all-mpnn` / `--no-screen-all-mpnn`):**
  - Makes `--mol1` opinionated on filtered campaigns (`--screen-all-mpnn` defaults on): all
    backends (`openmm`, `tmol`, `pyrosetta`) relax and filter every AF2-passing variant on each
    backbone, stage filter-passers privately under `Mol1/Pool/<trajectory>/`, reserve winner
    slots atomically (`pool_ready` worker stop reason when `accepted + reserved >= target`),
    and run one post-worker `cf-af3 --model=mol1 --batch` pass per distinct GPU (with per-item
    retry at unchanged depth on partial failure or unsupported `--batch`) to freeze and
    atomically promote the top `max_mpnn_sequences` winners per backbone (`mol1_rank_sort_key`:
    clash-free & `≤ 2.5 Å` RMSD first, then mean `Mol1_Interface_ipTM`).
  - Effortless resume across interruptions, moved campaign directories, and changed settings:
    incomplete pool directories are cleaned up before claims, `mpnn_design_stats.csv` rows are
    never duplicated, resuming with updated Mol-1 settings or a lower `number_of_final_designs`
    re-ranks unpublished candidates and trims quotas cleanly without refusing, resuming without
    `--mol1` warns and releases pending reservations, and `--finalize-only` /
    `extras/rescore_accepted_with_mol1.py` warn and rank currently `Accepted/` designs while
    leaving pending pools resumable. Symlinked campaign directories, CSVs, and PDBs are
    supported cleanly.
  - Pass `--no-screen-all-mpnn` with `--mol1` for fast validate-only mode on kept stock designs
    (also used automatically when filters are inactive or `max_mpnn_sequences >= num_seqs`), or
    `--mol1-pool N` (`max_mpnn_sequences <= N <= num_seqs`) to cap per-backbone Mol-1
    comparisons on large targets.
  - Without `--mol1`, `--screen-all-mpnn` defaults off (stock stop-at-`max_mpnn_sequences`,
    with stock-order parallel CPU waves on wide PyRosetta). Pass `--screen-all-mpnn` on any
    backend to screen all ProteinMPNN variants with AF2 (`~0.32 s` per extra AF2 screen on
    RTX PRO 6000) and relax in descending unrounded `--rank-by` order (`Average_i_pTM` with
    `ipSAE` tie-break, or `Average_ipSAE` when `--rank-by ipSAE`) until `max_mpnn_sequences`
    pass filters (observed 20-attempt PD-L1 campaign timing: `−3.5%` wall on `openmm`, `+4.6%`
    on `tmol`, lifting accepted AF2 `i_pTM` `+0.04–0.05` and `ipSAE` `+0.05–0.08`; fixed-pool
    control on identical candidates adds AF2 screens with unchanged minimum relaxations).
  - In a three-target pilot across 10 multi-passer backbones (PD-L1, IL-13, IL-7Rα; `176–281 aa`),
    comparing all filter-passing variants with Mol-1 lifted pose-consistent selections from
    **9/20** (stock order) and **6/20** (AF2 `i_pTM` alone) to **15/20** (**14/20** strong;
    `~3.1 s/design` for full 19-recycle / 5-sample Mol-1 on an RTX PRO 6000; cross-model
    agreement check rather than experimental binding).
- **Mandatory `FASPR` + native GPU Amber99SB (`omm-cuda`) default relaxation for `--backend openmm`:**
  - Makes `FASPR` side-chain repacking (`functions/FASPR` + `dun2010bbdep.bin`) a required
    first stage of every `omm-cuda` relaxation (`FASPR → omm-relax`), achieving zero measured
    interchain heavy-atom clashes, matching mean shape complementarity (`0.485` vs. `0.486`
    across 17 commonly scored poses), and consistent overall filter verdicts with legacy OpenMM
    while adding only `~0.07 s/pose`.
  - On supported `x86_64` Linux NVIDIA GPUs, `--backend openmm` now automatically resolves
    `--relax-backend auto` to `omm-cuda` (with one-time graceful fallback to legacy Python
    OpenMM if either `FASPR` or `omm-relax` is unavailable, while explicit `--relax-backend
    omm-cuda` remains strict fail-fast; `--backend tmol` and `--backend pyrosetta` retain
    native Rosetta relaxation).
  - Adds `--relax-backend legacy` (and `--trajectory-relax-backend legacy`) as a clear
    opt-out to force the previous `ff14SB + OBC2 + FASPR` protocol.
  - Across 20 identical PD-L1 structures on RTX PRO 6000 (paired protocol replay), relaxation
    dropped from **211.1 s** to **4.5 s** (**47.4×** faster relaxation; **30.0×** faster total
    relax + score at **7.1 s**; independent integrated verification completed in **9.1 s**).
    On a same-host replicated Ubiquitin `6×4` ABBA benchmark (RTX PRO 6000), `--backend openmm`
    reached **110.6 /hr** (`195.4 s`, **7.22×** vs. `v1.0.7`'s `15.3 /hr`, **+22.6%** over
    `tmol`'s `90.2 /hr` / `5.89×`) with `--workers-per-gpu 3` under MPS (`106.2 /hr` /
    `6.93×` at `auto → w=2`), and **91.9 /hr** (**6.00×** vs. `v1.0.7`, **+31.7%** over
    `tmol`'s `69.7 /hr`) without MPS (note OpenMM's five placeholder filter constants);
    combining `7.22×` with empirical early exit projects **7.6–9.0×** (`safe`) to
    **8.1–10.4×** (`balanced`) productive-hit throughput over `v1.0.7` across miniproteins
    and peptides.
- **Documentation & figures:** Added matching light/dark SVGs for early-exit calibration,
  quality enrichment, and guardrails in [docs/early_exit.md](docs/early_exit.md), plus a
  dedicated `--screen-all-mpnn` and Mol-1 selection benchmark figure and tables in
  [performance_data/README.md](performance_data/README.md).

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
    to `+10.9%`; full host/driver provenance in the [benchmark record](performance_data/provenance/benchmark-record.md)).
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
