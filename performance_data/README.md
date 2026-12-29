# Benchmark results

These measurements describe computational runtime, peak memory footprint, agreement
between scoring methods, and filter outcomes. Experimental affinity and binding activity
require separate measurements.

## Hardware coverage and measurement protocols

Four non-mixed datasets cover **16 hardware configurations** across NVIDIA CUDA GPUs,
Google Cloud TPUs, and Apple Silicon:

| Hardware | `v3.0.0` Equal-Work Fleet (`13` configs) | `v2.8.0` Multi-Platform Fleet (`15` configs) | Frozen Stack-Epoch (`v1.0.7`–`v2.7.0`) |
| --- | --- | --- | --- |
| **RTX PRO 6000 Server · 96 GB** | Same-host `v2.8.0 → v3.0.0` (`tmol`, `openmm*`, MPS `w=3`, `U146`/`P218`/`C406`, `256–1,536 aa` ceiling, 3-way parity & filtered PD-L1 smoke) | Same-host `v1.0.7 → v2.7.0 → v2.8.0` (`tmol`, `openmm*`, MPS `w=3`) | `v1.0.7 → v2.7.0` ABBA hero, 20-pose replay, MPS packing, `146–1,280 aa` |
| **NVIDIA H100 SXM · 80 GB** | Same-host `v2.8.0 → v3.0.0` (`tmol`, `openmm*`, MPS `w=3`, `U146`/`P218`/`C406`, `256–1,536 aa` ceiling, Hopper guard) | Same-host `v1.0.7 → v2.7.0 → v2.8.0` (`tmol`, `openmm*`, MPS `w=3`, SM90 `1,280 aa`) | — |
| **RTX 5090 · 32 GB** | Same-host `v2.8.0 → v3.0.0` (`tmol` & `openmm*`, `U146`/`P218`/`C406`, `256–768 aa` ceiling) | Same-host `v1.0.7 → v2.8.0` (`tmol` & `openmm*`, `U146` & `C406`) | `v2.3.0` unchunked capacity (`768 aa`) |
| **NVIDIA L40S · 48 GB** | Same-host `v2.8.0 → v3.0.0` (`tmol` & `openmm*`, `U146`/`P218`/`C406`, `256–1,024 aa` ceiling) | Same-host `v1.0.7 → v2.8.0` (`tmol` & `openmm*`, `U146` & `C406`) | `v2.3.0` unchunked (`960 aa`), `v2.7.0` parallel PyRosetta |
| **NVIDIA L40 · 48 GB** | — | Same-host `v1.0.7 → v2.8.0` (`tmol` & `openmm*`, `U146` & `C406`) | CUDA E1 capacity (`146–1,152 aa`) |
| **RTX 4090 · 24 GB** | Same-host `v2.8.0 → v3.0.0` (`tmol` & `openmm*`, `U146`/`P218`/`C406`, `256–768 aa` ceiling) | Same-host `v1.0.7 → v2.8.0` (`tmol` & `openmm*`, `U146` & `C406`) | CUDA E1 & `v2.3.0` capacity (`640 aa`) |
| **A100 PCIe · 80 GB** | Same-host `v2.8.0 → v3.0.0` (`tmol` & `openmm*`, `U146`/`P218`/`C406`, `256–1,536 aa` ceiling) | Same-host `v1.0.7 → v2.8.0` (`tmol` & `openmm*`, `U146` & `C406`) | 4-GPU × 3-backend & VRAM attribution (`v2.0.0`) |
| **RTX A4000 · 16 GB** | Same-host `v2.8.0 → v3.0.0` (`tmol` & `openmm*`, `U146` & `C406`, `256–512 aa` ceiling) | Same-host `v1.0.7 → v2.8.0` (`tmol` & `openmm*`, `U146` & `C406`) | `v2.3.0` unchunked capacity (`448 aa`) |
| **NVIDIA H200 SXM · 141 GB** | — | — | `v2.2.0` 5-regime paired stack, MPS packing, `omm-cuda` concordance |
| **Cloud TPU `v6e-4` · 4×32 GiB** | Same-host `legacy` vs. `ariax` 10-op Mosaic (`U146`/`C406` + `P218`/`C406` parity; auto `ariax`) | `v2.8.0` 4-chip async CPU `tmol` (`U146`/`P218`/`C406`) | — *(v1.0.7 unsupported on TPU)* |
| **Cloud TPU `v5p-8` · 4×96 GiB** | Same-host `legacy` vs. `ariax` 10-op Mosaic (`U146`/`P218`/`C406` + parity; auto `ariax`) | `v2.8.0` 1-chip & 4-chip async CPU `tmol` + `--no-fast-kernels` controls | — |
| **Cloud TPU `v5e-4` · 4×16 GiB** | `v2.8.0` baseline (`v5litepod-4` Spot globally exhausted during `v3.0.0` re-run; `v5e-1` verified) | `v2.8.0` 4-chip async CPU `tmol` (`U146`/`P218`/`C406`) | — |
| **Cloud TPU `v6e-1` · 32 GiB** | Same-host `legacy` vs. `ariax` 10-op Mosaic (`U146`/`P218`/`C406`; auto `ariax`) | `v2.8.0` 1-chip async CPU `tmol`, `--no-fast-kernels`, & live `mol1_tpu` | — |
| **Cloud TPU `v5e-1` · 16 GiB** | Same-host `legacy` vs. `ariax` 10-op Mosaic (`U146`/`P218`/`C406` + parity; auto `ariax`) | `v2.8.0` 1-chip async CPU `tmol` + `--no-fast-kernels` controls | — |
| **Apple M5 Max · 128 GiB** | Same-host `fbc7` vs. `MetalJAX 0.11.9+fbc8` + `ariax` (`U146`/`P218`/`C406`, `512–1,280 aa` `0` swap, parity) | `v2.8.0` `MetalJAX 0.11.9+fbc7` (`T=4` batched & scalar `U146`/`P218`/`C406`) | Metal E2 (`fbc5`) steps, `617 aa` capacity, `tmol` footprint |

**Memory instruments (never mixed across tables):**
- **JAX live peak (`GiB`):** Peak live memory inside JAX's GPU memory pool (`BFC`) measured in isolated fresh subprocesses (avoids reporting JAX's flat preallocated memory reserve).
- **Physical GPU memory (`NVML` / `nvidia-smi` peak, `GiB`):** Whole-campaign GPU allocation reported by NVIDIA Management Library (`NVML`), including both main AlphaFold2 and `tmol` worker processes.
- **Simultaneous process-tree physical footprint `ri_phys` (`GiB`):** Unified-memory measurement on Apple Silicon with verified zero swap pageouts (`pageouts_delta = 0`) and zero memory-governor stalls (`gov_stalls = 0`).

## Improvements in `v3.0.0`

`v3.0.0` integrates the standalone **[`ariax-formers`](https://github.com/cytokineking/ariax-formers)** engine (`0.1.0`, `--kernel-backend auto|ariax|legacy|off`) across all three accelerator families:
- **NVIDIA CUDA GPUs (`sm_80`, `sm_86`, `sm_89`, `sm_90a`, `sm_120a`):** Native CUDA 48-block
  Evoformer, 4-block Extra-MSA, 2-block Template-Pair, and 8-layer IEEE-FP32 StructureModule
  paired with FreeBindCraft's automatic `XLA_PYTHON_CLIENT_ALLOCATOR=cuda_async`, CUDA VMM
  external activation tape (`AFM_EXTERNAL_TAPE=1`), reserve-guided headroom budgeting
  (`AFM_EXTERNAL_TAPE_RESERVE_GIB`), eager FFI dispatch (`AFM_CMDBUF=0`), and Hopper
  `AFM_SM90_EXTRA_FAST=0` monomer-validation guard.
- **Google Cloud TPUs (`v5e`, `v5p`, `v6e` — all three generations auto-enabled):** Full 10-op
  Pallas Mosaic stack (`pallas_ln_bf16`, `fused_pair_residual`, `opm_mosaic`,
  `msa_row_ln_proj_bias`, `triattn_fused_v2_resident`, `trimul_3stage_resident`,
  `pair_transition_mosaic`, `evo_pair_boundary_resident`, `fast_ipa_fp32`, and graded selective
  rematerialization tiers) paired with 32-aligned length bucketing
  (`FREEBINDCRAFT_TPU_ALIGN32=1`), eliminating the earlier Gen-5 compile blowup and accelerating
  every TPU generation from cold start.
- **Apple Silicon Metal (`MetalJAX 0.11.9+fbc8`, `caps=0xdffffbff`):** Full native Metal trunk
  (`metal_slab_injector`, `evo_trunk_grad`, `extra_msa_pair_only`, `template_stack`,
  `flash_ipa_fp32`, `lowercache`, and native RNG packing) plus high-memory flush scaling
  (`FREEBINDCRAFT_METAL_M6_FLUSH_UNLOCK`, `METALJAX_FLUSH_FOOTPRINT_MB` = 84 GiB /
  `METALJAX_FLUSH_CLEAR_MB` = 70 GiB on 128 GiB Macs). Existing `MetalJAX 0.11.9+fbc7`
  (`caps=0x3ff`) installs stay cleanly capability-gated on the `v2.8.0` `fbc7` `T=4` path with
  verified `0.0%` regression.

**Strictly equal-work fleet protocol (`119` recorded arms across `7` NVIDIA GPUs spanning all
`5` supported CUDA arches, `5` Cloud TPU topologies, and Apple M5 Max, `0` audit issues):**
Every campaign arm ran filterless fixed-work campaigns (`no_filters.json`, `--early-exit off`,
`FREEBINDCRAFT_BENCH_BYPASS_DESIGN_GATES=1`, `num_seqs=4`, verified `mpnn_rows == 4 × attempts`)
from an empty private XLA disk cache, comparing `--kernel-backend legacy` (`v2.8.0`) directly
against `--kernel-backend ariax` (`v3.0.0`) on the **exact same physical host**. Same-SKU
`v1.0.7` speedups anchor against the `v2.8.0` same-SKU FreeBindCraft `v1.0.7` (`8a10b93a`,
stock AF2 kernels, legacy OpenMM, `w=1`, uncached) baselines (`0` cross-SKU extrapolation).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_v30_ariax_speedup_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_v30_ariax_speedup_light.svg" />
  <img src="figures/freebindcraft_v30_ariax_speedup_light.svg" width="100%" alt="Same-host FreeBindCraft v3.0.0 (ariax-formers) vs. v2.8.0 speedups across all 7 NVIDIA GPUs (1.39x to 1.68x on U146 tmol, 1.55x to 2.41x on C406 openmm*, up to -61% U146 VRAM), Apple M5 Max (1.19x U146, 1.49x P218, 1.53x C406), and Cloud TPUs v5p-8, v6e-4, v6e-1, and v5e-1 (1.10x to 1.14x C406, 1.52x to 1.62x AF2), plus unchunked design scaling on RTX PRO 6000 (256 to 1,536 aa) and Apple M5 Max (512 to 1,280 aa, 0 swap)." />
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_fleet_throughput_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_fleet_throughput_light.svg" />
  <img src="figures/freebindcraft_fleet_throughput_light.svg" width="100%" alt="Full FreeBindCraft fleet throughput across FreeBindCraft v1.0.7 (or unsupported symbol on Cloud TPU and Apple Silicon), v2.8.0, and v3.0.0 for both Ubiquitin 146 aa and CA2 406 aa across all 13 tested hardware configurations, showing every v3.0.0 device exceeding FreeBindCraft v1.0.7 H100 on both targets." />
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_v107_speedup_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_v107_speedup_light.svg" />
  <img src="figures/freebindcraft_v107_speedup_light.svg" width="100%" alt="FreeBindCraft v3.0.0 same-SKU NVIDIA speedups versus FreeBindCraft v1.0.7 on Ubiquitin 146 aa (3.6x to 19.0x) and CA2 406 aa (6.4x to 13.4x), plus Cloud TPU and Apple M5 Max cross-hardware index versus RTX PRO 6000 v1.0.7 and v3.0.0 vs. v2.8.0 C406 speedups (+9.6% to +53.2%)." />
</picture>

[Download raw v3.0.0 equal-work fleet CSV (`119` arms)](figures/fleet_throughput_v30.csv)

### Table 1 (`v3.0.0`) — NVIDIA CUDA 7-GPU equal-work throughput (`external traj/hr`), same-host `v2.8.0` speedup & `v1.0.7` speedup

| NVIDIA GPU (VRAM · Arch) | `U146` `tmol` `v2.8 → v3.0` (`vs v2.8` / `vs v1.0.7`) | `U146` `openmm*` `v2.8 → v3.0` (`vs v2.8` / `vs v1.0.7`) | `U146` MPS `w=3` `tmol` / `openmm*` (`vs v1.0.7`) | `P218` `tmol` / `openmm*` (`vs v2.8`) | `C406` `tmol` `v2.8 → v3.0` (`vs v2.8` / `vs v1.0.7`) | `C406` `openmm*` `v2.8 → v3.0` (`vs v2.8` / `vs v1.0.7`) | Peak VRAM delta (`U146` / `P218`) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **RTX PRO 6000** (`96 GB · sm_120a`) | `76.2 → 128.2` (**`1.68×`** / `8.50×`) | `102.9 → 192.0` (**`1.87×`** / `12.73×`) | `216.9` (`14.38×`) / **`285.7`** (**`18.95×`**) | `88.9` (`1.69×`) / `115.1` (`1.89×`) | `16.7 → 34.6` (**`2.07×`** / `9.65×`) | `18.3 → 44.0` (**`2.41×`** / `12.25×`) | `−61%` / **`−70%`** |
| **H100 SXM** (`80 GB · sm_90a`) | `70.6 → 114.5` (**`1.62×`** / `7.29×`) | `91.6 → 193.5` (**`2.11×`** / `12.32×`) | `180.4` (`11.49×`) / **`268.9`** (**`17.12×`**) | `69.7` (`1.65×`) / `120.2` (`2.17×`) | `16.2 → 32.2` (**`1.98×`** / `9.87×`) | `18.9 → 43.6` (**`2.31×`** / **`13.39×`**) | `−58%` / `−65%` |
| **RTX 5090** (`32 GB · sm_120a`) | `84.5 → 117.9` (**`1.39×`** / `5.67×`) | `115.8 → 182.3` (**`1.58×`** / `8.76×`) | — | `82.1` (`1.67×`) / `121.6` (`1.92×`) | `16.0 → 30.2` (**`1.90×`** / `7.69×`) | `17.8 → 36.3` (**`2.04×`** / `9.23×`) | `−41%` / `−13%` |
| **RTX 4090** (`24 GB · sm_89`) | `62.8 → 90.7` (**`1.44×`** / `7.15×`) | `83.0 → 153.1` (**`1.85×`** / `12.07×`) | — | `61.7` (`1.65×`) / `88.8` (`2.01×`) | `10.0 → 20.2` (**`2.01×`** / `7.30×`) | `10.9 → 24.2` (**`2.22×`** / `8.75×`) | `−24%` / `+16%` |
| **NVIDIA L40S** (`48 GB · sm_89`) | `50.9 → 70.6` (**`1.39×`** / `4.15×`) | `58.4 → 101.0` (**`1.73×`** / `5.95×`) | — | `54.2` (`1.80×`) / `62.3` (`1.86×`) | `8.3 → 17.1` (**`2.06×`** / `6.40×`) | `8.4 → 19.7` (**`2.33×`** / `7.33×`) | `−16%` / `−35%` |
| **A100 PCIe** (`80 GB · sm_80`) | `46.6 → 72.1` (**`1.55×`** / `6.11×`) | `55.7 → 108.1` (**`1.94×`** / `9.17×`) | — | `47.2` (`1.77×`) / `57.2` (`1.85×`) | `9.0 → 14.9` (**`1.66×`** / `6.54×`) | `9.8 → 15.2` (**`1.55×`** / `6.65×`) | `−54%` / `−64%` |
| **RTX A4000** (`16 GB · sm_86`) | `20.9 → 33.0` (**`1.57×`** / `3.58×`) | `24.5 → 43.5` (**`1.78×`** / `4.72×`) | — | — | `2.7 → 5.1` (**`1.85×`** / `>4.4×`) | `3.3 → 5.5` (**`1.69×`** / `>4.8×`) | `+27%` *(14.6 G)* |

*\*OpenMM & early-exit note:* NVIDIA `openmm` runs mandatory `FASPR` + `omm-cuda` (noting five placeholder filter constants); `tmol` evaluates full Rosetta `beta_nov16` energies. Combining RTX PRO 6000's **`18.95×`** equal-work engine speedup (`14.38×` with `tmol`) with empirical early exit (`+5.2–24.7%` `safe` / `+12.5–43.4%` `balanced`) projects **`19.9–23.6×`** (`safe`) and **`21.3–27.2×`** (`balanced`) productive-hit throughput over `v1.0.7` (`15.1–17.9×` / `16.2–20.6×` with `tmol`). On 16 GB RTX A4000, the external VMM tape pool raises NVML peak modestly (`11.5 → 14.6 GiB`) while staying cleanly inside 16 GB and accelerating `C406` warm AF2 `1,104 → 554 s` (`1.99×`).

### Table 2 (`v3.0.0`) — Unchunked AF2 multimer design-step scaling & ceilings across all 7 NVIDIA GPUs

Isolated fresh-subprocess multimer `grad_fn` warm step medians (`ms`, lower is faster) and
maximum passing unchunked complex length (`aa`) comparing `--kernel-backend legacy` (`v2.8.0`)
against `--kernel-backend ariax` (`v3.0.0`, `cuda_async` + auto `AFM_EXTERNAL_TAPE_RESERVE_GIB`).
Parenthetical GiB values at the new ceiling report total physical **NVML peak** (for example,
RTX PRO 6000 at `1,536 aa` uses `57.8 GiB` JAX live peak and `61.4 GiB` total NVML peak):

| NVIDIA GPU (VRAM) | `L=256` (`v2.8 → v3.0`) | `L=512` (`v2.8 → v3.0`) | `L=768` (`v2.8 → v3.0`) | `L=1,024` (`v2.8 → v3.0`) | `L=1,280` (`v2.8 → v3.0`) | `L=1,536` (`v2.8 → v3.0`) | Max Unchunked (`v2.8 → v3.0`) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **RTX PRO 6000** (`96 GB`) | `348 → 140 ms` (`2.48×`) | `1,766 → 605 ms` (`2.92×`) | `4,324 → 1,731 ms` (`2.50×`) | `8,411 → 3,571 ms` (`2.36×`) | `14,252 → 7,084 ms` (`2.01×`) | `OOM → 11,585 ms` (`61.4 G`) | `1,280 →` **`1,536 aa`** |
| **H100 SXM** (`80 GB`) | `359 → 136 ms` (`2.64×`) | `1,403 → 524 ms` (`2.68×`) | `3,590 → 1,395 ms` (`2.57×`) | `7,282 → 3,080 ms` (`2.36×`) | `OOM → 5,850 ms` (`51.8 G`) | `OOM → 9,626 ms` (`57.0 G`) | `1,024 →` **`1,536 aa`** |
| **A100 PCIe** (`80 GB`) | `694 → 331 ms` (`2.10×`) | `3,217 → 1,775 ms` (`1.81×`) | `8,770 → 5,696 ms` (`1.54×`) | `18,841 → 12,831 ms` (`1.47×`) | `36,763 → 24,313 ms` (`1.51×`) | `OOM → 40,920 ms` (`60.2 G`) | `1,280 →` **`1,536 aa`** |
| **NVIDIA L40S** (`48 GB`) | `660 → 261 ms` (`2.53×`) | `3,953 → 1,417 ms` (`2.79×`) | `10,382 → 4,296 ms` (`2.42×`) | `OOM → 9,198 ms` (`29.6 G`) | `OOM` | — | `768 →` **`1,024 aa`** |
| **RTX 5090** (`32 GB`) | `367 → 155 ms` (`2.36×`) | `1,852 → 848 ms` (`2.18×`) | `4,553 → 2,426 ms` (`1.88×`) | `OOM` | — | — | `768 → 768 aa` |
| **RTX 4090** (`24 GB`) | `570 → 231 ms` (`2.46×`) | `3,223 → 1,374 ms` (`2.35×`) | `OOM → 4,205 ms` (`17.3 G`) | — *(L=640: `5,463 → 2,486 ms`, `2.20×`)* | — | — | `640 →` **`768 aa`** |
| **RTX A4000** (`16 GB`) | `1,983 → 1,067 ms` (`1.86×`) | `10,585 → 6,232 ms` (`1.70×`) | — *(L=640: OOM)* | — | — | — | `512 → 512 aa` |

### Table 3 (`v3.0.0`) — Google Cloud TPU equal-work fleet (`ariax-formers 0.1.0`, 10-op Mosaic + `tpu_align32` + selective remat)

Integrating the full 10-op Pallas Mosaic stack, 32-aligned length bucketing
(`FREEBINDCRAFT_TPU_ALIGN32=1`), and graded selective rematerialization tiers eliminated the
earlier Gen-5 cold-compile blowup (`58.5–86.7 s` across all generations) and delivered
end-to-end `C406` and `P218` speedups across **every Cloud TPU generation (`v5p`, `v6e`,
`v5e`)**, promoting all three to automatic `ariax` dispatch (`AUTO_TPU_ARIAX_PREFIXES = ("v5", "v6", "v7")`):

| Cloud TPU config | `v3.0.0` `auto` engine | `U146` `v2.8 → v3.0` (warm AF2) | `P218` `v2.8 → v3.0` (warm AF2) | `C406` `v2.8 → v3.0` (warm AF2) | Parity step speedup (`P218` / `C406`) & cold compile |
| --- | --- | ---: | ---: | ---: | --- |
| **TPU `v5p-8`** (`4×96 GiB`) | **`ariax` 10-op Mosaic** | `72.4 →` **`76.2 /hr`** (`+5.2%`; `31 → 24 s`, **`1.29×`**) | `44.5 →` **`48.4 /hr`** (`+8.8%`; `52 → 38 s`, **`1.37×`**) | `27.3 →` **`31.0 /hr`** (**`+13.6%`**; `149 → 98 s`, **`1.52×`**) | Design **`1.40×` / `1.52×`** · Val `1.24×` / `1.42×` · cold `58.5–61.8 s` |
| **TPU `v6e-4`** (`4×32 GiB`) | **`ariax` 10-op Mosaic** | `74.2 →` **`75.7 /hr`** (`+2.0%`; `25 → 17 s`, **`1.47×`**) | *(parity step `1.23×`; Spot preempted before P218 arm)* | `24.9 →` **`28.3 /hr`** (**`+13.9%`**; `190 → 118.5 s`, **`1.60×`**) | Design **`1.23×` / `1.61×`** · Val `1.10×` / `1.53×` · cold `60.4–81.3 s` |
| **TPU `v6e-1`** (`32 GiB`) | **`ariax` 10-op Mosaic** | `23.9 → 23.4 /hr` *(warm `33.3 → 33.8`; AF2 `103 → 104 s`)* | `15.7 →` **`16.4 /hr`** (`+4.7%`; `178 → 165 s`) | `8.04 →` **`8.81 /hr`** (**`+9.6%`**; AF2 `250 → 252 s`, wall `895 → 817 s`) | Same `v6e` chip architecture as `v6e-4`; **`2.7×` `v1.0.7` H100** on `C406` |
| **TPU `v5e-1`** (`16 GiB`) | **`ariax` 10-op Mosaic** | `19.5 → 18.9 /hr` *(AF2 `126 → 125 s`)* | `13.5 →` **`13.8 /hr`** (`+2.8%`; `196 → 193 s`) | `5.43 →` **`6.21 /hr`** (**`+14.4%`**; `354 → 302 s`) | Design **`1.35×` / `1.62×`** · Val `1.36×` / `1.40×` · cold `75.4–86.7 s` |
| **TPU `v5e-4`** (`4×16 GiB`)† | **`ariax` 10-op Mosaic** | `52.8 /hr` *(v2.8 legacy†)* | `35.2 /hr` *(v2.8 legacy†)* | `16.9 /hr` *(v2.8.0 CSV†)* | †`v5litepod-4` Spot sold out globally during `v3.0.0` re-run (`U146`/`P218` from `5f436a8` legacy arm; `C406` from `v2.8.0` `1a873c8d`; `v5e-1` verified `+14.4%` C406) |

### Table 4 (`v3.0.0`) — Apple Silicon M5 Max (`128 GiB`, `MetalJAX 0.11.9+fbc8` + `ariax`)

Paired equal-work campaigns and unchunked complex-size scaling (`512–1,280 aa`) comparing
`v2.8.0` (`MetalJAX 0.11.9+fbc7`, `caps=0x3ff`) against `v3.0.0` (`MetalJAX 0.11.9+fbc8`,
`caps=0xdffffbff`, with high-memory flush scaling
`METALJAX_FLUSH_FOOTPRINT_MB` = 84 GiB / `METALJAX_FLUSH_CLEAR_MB` = 70 GiB, `0` swap pageouts):

| Workload (`Apple M5 Max 128 GiB`, `tmol`) | `v2.8.0` (`fbc7`) | `v3.0.0` (`fbc8` + `ariax`) | Same-host `v3.0 / v2.8` | vs. `v1.0.7` H100 | Notes (`0` swap pageouts across all runs) |
| --- | ---: | ---: | :---: | :---: | --- |
| **Ubiquitin (`146 aa`, `8×4` `T=4`, `seed=1`)** | `30.56 /hr` (`942.4 s`) | **`36.28 /hr`** (`793.9 s`, warm `42.26 /hr`) | **`1.19×`** (`+18.7%`) | **`2.31×`** | Faster than 16 GB RTX A4000 `v3.0.0` `tmol` (`33.0 /hr`); peak `29.3 GiB`* |
| **PD-L1 (`218 aa`, `8×4` `T=4`, `seed=0`)** | `13.53 /hr` (`2,128.5 s`) | **`20.16 /hr`** (`1,428.5 s`, warm `19.21 /hr`) | **`1.49×`** (`+49.0%`) | — | Peak `47.0 GiB`, `0` swap; `design_p218` warm step **`1.82×`**, `val_p218` **`1.61×`** |
| **CA2 (`406 aa`, `2×4` scalar, `seed=0`)** | `4.66 /hr` (`1,546.6 s`) | **`7.14 /hr`** (`1,008.0 s`, warm `7.03 /hr`) | **`1.53×`** (`+53.2%`) | **`2.19×`** | Peak `42.7 GiB` (flush scaling eliminated 21% Traj-2 stall); warm AF2 `409 s` |
| **Unchunked `512 aa` grad step** | `6,075.8 ms` (`cold 10.3 s`) | **`3,357.3 ms`** (`cold 6.7 s`) | **`1.81×`** | — | `55.0 GiB` phys footprint, `0` pageouts, all 7 native-trunk ops dispatched |
| **Unchunked `768 aa` grad step** | `16,838.9 ms` (`cold 20.5 s`) | **`10,788.0 ms`** (`cold 12.1 s`) | **`1.56×`** | — | `65.7 GiB` phys footprint, `0` pageouts |
| **Unchunked `1,024 aa` grad step** | `37,140.3 ms` (`cold 39.4 s`) | **`25,554.8 ms`** (`cold 27.3 s`) | **`1.45×`** | — | `66.5 GiB` phys footprint, `0` pageouts |
| **Unchunked `1,280 aa` grad step** | `88,731.2 ms` (`cold 92.1 s`) | **`50,224.7 ms`** (`cold 50.1 s`) | **`1.77×`** | — | **Verified `1,280 aa` unchunked on a laptop** (`15.9 GiB` post-flush, `0` pageouts) |

* *Seed-0 note:* On Ubiquitin `seed=0`, Wave 1 AF2 sped up `1.45×` (`296.0 → 204.6 s`), while Wave 2 slot 4 happened to fold a 20% β-sheet triggering an extra `optimise_beta` 3-recycle rerun (`+175 s`) absent in `v2.8.0` (`29.33 /hr` vs. `30.22 /hr`); the paired `seed=1` run above (`30.56 → 36.28 /hr`, `1.19×`) provides an equal-recycle comparison. Older `MetalJAX 0.11.9+fbc7` (`caps=0x3ff`) installs remain capability-gated off native-trunk hooks with verified `0.0%` regression (`P218` A/B: `grad −1.21%`, `val +0.28%`).

### Deterministic parity, filtered PD-L1 smoke, and cross-platform equivalence checks

- **3-way CUDA parity (`RTX PRO 6000`, `stock --no-fast-kernels` vs. `legacy` vs. `ariax` vs. `ariax` with `FREEBINDCRAFT_AF2_GRAPH_PATCHES=0`):**
  - 3-helix PD-L1 complex validation (`val_scan`): `ariax` vs. `stock` **`0.00001`** pLDDT / **`0.00003`** i_pTM at `r=0` (vs. `legacy` `0.00016` / `0.00039`), and **`0.00051`** pLDDT / **`0.00029`** i_pTM at `r=3` (`3.4×` closer `i_pTM` to stock JAX than `legacy` `0.00099`; `legacy` `ΔpLDDT = 0.00030`).
  - Monomer Ubiquitin (`model_1_ptm`) `r=0`: `ariax` vs. `stock` **`0.00043`** pLDDT / **`0.00021`** pTM (at `r=3`, single-sequence Ubiquitin sits on a known BF16 folding bifurcation: `0.769` CUDA `ariax` vs. `0.784` stock pure-JAX Metal BF16 vs. `0.491` FP32).
  - `ariax` vs. `ariax` without graph patches matched to **`0.00000`** across all validation metrics; `design_helix_r1` (`dropout=False`, `mlm_dropout=0.0`) matched `legacy` at **`cos_sim = 0.9365`** (`r=0` forward pLDDT diff **`0.00005`**).
- **Cloud TPU parity (`v6e-4`, `v5p-8`, `v5e-1`):** `val_c406` pLDDT abs diff **`0.00009`** (`v5p-8`), **`0.00013`** (`v6e-4`), **`0.00018`** (`v5e-1`); `val_p218` `i_pTM` abs diff **`0.00025–0.00173`** (`pLDDT` `0.00123–0.00372`); `design_grad_seq_cos_sim = 0.934–0.950`; **`ariax_padded_tail_grad_max_abs = 0.00000`** across all three generations.
- **Apple Silicon Metal native-trunk parity (`M5 Max 128 GiB`, `MetalJAX 0.11.9+fbc8`):** `design_p218` **`1.82×`** (`Δloss = 0.00098`, `grad_cos_sim = 0.9242`), `val_p218` **`1.61×`** (`ΔpLDDT = 0.00296`, `model_2` weight-switch **`ΔpLDDT = 0.00011` / `Δi_pTM = 0.00018`**), `val_mono_103` **`1.38×`** (`ΔpLDDT = 0.00213`), `t4_batched_u146` **`1.87×`** (`Δloss = 0.00219`), and `19/19` live Metal unit tests passing.
- **Live filtered PD-L1 acceptance smoke (`RTX PRO 6000`, default production filters + `--early-exit safe`):** Confirmed end-to-end production acceptance under `ariax` (accepted designs passing full AF2 + MPNN + relaxation + interface filters with `pLDDT` up to `0.95` and clean trajectory termination).

## Improvements in `v2.8.0`

`v2.8.0` expands FreeBindCraft across three accelerator families—**multi-arch NVIDIA CUDA**
(BF16 Evoformer weights, Pallas fused LayerNorm & Mode-A `PairTransition`, Hopper SM90 WGMMA
`TriangleAttention` unlocking `1,280 aa` on 80 GB H100, `jax.vmap` batched validation, and
`cuda_async` pooling), **Google Cloud TPU (`v5e` / `v6e` / `v5p`)** with Pallas TPU
`TriangleAttention`, async CPU `tmol`, and vendored JAX/Pallas `mol1_tpu`, and **Apple Silicon
`MetalJAX 0.11.9+fbc7`** with native `T=4` batched design & `B=2/10` validation—while
upgrading `--mol1` to an epitope-aligned interface pose gate (`iB-RMSD`, `Fnat`,
`Epitope_RMSD`) and 18-column 4-tier ranking.

**Fleet benchmark protocol (`91` recorded arms across `14` physical SKUs / `15` display
configs, `RC 1a873c8d`):** Every arm ran filterless fixed-work campaigns
(`no_filters.json`, `--early-exit off`, `seed=0`, `num_seqs=4`) from a clean private XLA
disk cache: Ubiquitin `U146` (`76 + 70 = 146 aa`, `6×4` solo/auto, `9×4` MPS `w=3`, `8×4`
Metal `T=4`, `12×4` 4-chip TPU), PD-L1 `P218` (`115 + 103 = 218 aa`, `6×4` or `8×4`), and
CA2 `C406` (`256 + 150 = 406 aa`, `2×4` single-device or `8×4` 4-chip TPU). Every NVIDIA
GPU ran stock `v1.0.7` (`8a10b93a`, legacy OpenMM, `w=1`, uncached) on the **exact same
physical GPU** (`0` cross-SKU extrapolation). External rates report `3600 × N / wall_s`
including cold compilation; warm steady-state rates exclude the cold first trajectory (or
cold first `T=4` batch on Metal).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_fleet_throughput_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_fleet_throughput_light.svg" />
  <img src="figures/freebindcraft_fleet_throughput_light.svg" width="100%" alt="FreeBindCraft v2.8.0 fleet throughput in external trajectories per hour across 8 NVIDIA GPUs, 6 Cloud TPU 1-chip and 4-chip configurations, and Apple M5 Max for Ubiquitin 146 aa and CA2 406 aa." />
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_v107_speedup_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_v107_speedup_light.svg" />
  <img src="figures/freebindcraft_v107_speedup_light.svg" width="100%" alt="Same-SKU NVIDIA speedups versus v1.0.7 on Ubiquitin 146 aa (2.83x to 9.48x) and CA2 406 aa (3.29x to 5.79x), plus Cloud TPU and Apple M5 Max cross-hardware index versus RTX PRO 6000 v1.0.7 and intra-device fast-kernel speedups." />
</picture>

[Download raw v2.8.0 fleet CSV (`91` arms)](figures/fleet_throughput_v28.csv)

### Table 1 — NVIDIA CUDA 8-GPU fleet throughput & same-SKU `v1.0.7` speedup (`external traj/hr`)

| NVIDIA GPU (VRAM · Arch) | `U146` `v1.0.7` (`w=1`) | `U146` `v2.8.0` `tmol` (vs. `v1.0.7`) | `U146` `v2.8.0` `openmm*` (vs. `v1.0.7`) | `U146` MPS `w=3` `tmol` / `openmm*` | `P218` `tmol` / `openmm*` | `C406` `v1.0.7` (`w=1`) | `C406` `v2.8.0` `tmol` / `openmm*` (vs. `v1.0.7`) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **RTX PRO 6000** (`96 GB · SM120`) | `15.08` | `72.80` (**`4.83×`**) | `102.53` (**`6.80×`**) | `112.48` (`7.46×`) / **`142.99`** (**`9.48×`**)† | `48.94` / `60.34` | `3.59` | `15.70` (`4.37×`) / **`17.91`** (**`4.99×`**) *(warm `18.2 / 21.3`)* |
| **H100 SXM** (`80 GB · SM90`) | `15.71` | `71.13` (**`4.53×`**) | `91.94` (**`5.85×`**) | `110.83` (`7.05×`) / **`137.12`** (**`8.73×`**)† | `47.66` / `57.46` | `3.26` | **`16.54`** (**`5.07×`**) / **`18.88`** (**`5.79×`**) *(warm `18.1 / 22.1`)* |
| **RTX 5090** (`32 GB · SM120`) | `20.80` | **`81.77`** (`3.93×`) *(warm `106.0`)* | **`114.02`** (**`5.48×`**) *(warm `150.7`)* | — | — | `3.93` | `15.97` (`4.06×`) / `17.89` (**`4.55×`**) *(warm `18.1 / 20.1`)* |
| **NVIDIA L40S** (`48 GB · SM89`)‡ | `16.98` | `60.71` (`3.58×`) *(warm `88.2`)* | `89.75` (**`5.29×`**) *(warm `115.4`)* | — | — | `2.68` | `9.10` (`3.40×`) / `9.66` (**`3.60×`**) *(warm `9.4 / 10.3`)* |
| **NVIDIA L40** (`48 GB · SM89`) | `11.78` | `59.34` (**`5.04×`**) | `71.83` (**`6.10×`**) | — | — | `2.38` | `8.57` (`3.60×`) / `9.07` (**`3.81×`**) *(warm `9.2 / 10.0`)* |
| **RTX 4090** (`24 GB · SM89`) | `12.69` | `54.82` (`4.32×`) *(warm `82.0`)* | `69.68` (**`5.49×`**) *(warm `108.4`)* | — | — | `2.76` | `9.09` (`3.29×`) / `9.77` (**`3.54×`**) *(warm `11.3 / 12.1`)* |
| **A100 PCIe** (`80 GB · SM80`) | `11.79` | `47.87` (`4.06×`) | `61.01` (**`5.17×`**) | — | — | `2.28` | `8.88` (`3.89×`) / `11.54` (**`5.06×`**) *(warm `9.3 / 12.8`)* |
| **RTX A4000** (`16 GB · SM86`)§ | `9.20` | `26.00` (`2.83×`) | `30.21` (**`3.28×`**) | — | — | *T1 `3,114 s`*§ | `3.68` / `3.87` *(warm `3.9 / 4.1`; `>3.2×` vs. T1)* |

*\*OpenMM note:* NVIDIA `openmm` runs mandatory `FASPR` + `omm-cuda` (noting five placeholder filter constants); `tmol` evaluates full Rosetta `beta_nov16` energies.
*†Same-host `v2.7.0 → v2.8.0` delta:* On **RTX PRO 6000**, `v2.8.0` gained **`+5.5%`** on non-MPS `tmol` (`69.02 → 72.80 /hr`) and **`+13.7%`** on MPS `w=3` `openmm*` (`125.78 → 142.99 /hr`). On **H100 SXM**, `v2.8.0` gained **`+2.6%`** on non-MPS `tmol` (`69.30 → 71.13 /hr`) and **`+5.4%`** on MPS `w=3` `openmm*` (`130.06 → 137.12 /hr`), while Hopper SM90 WGMMA `chunk_b=256` lifted H100's maximum complex size to `1,280 aa`. Combining RTX PRO 6000's `9.48×` engine speedup (`7.46×` `tmol`) with empirical early exit (`+5.2–24.7%` `safe` / `+12.5–43.4%` `balanced`) projects **`10.0–11.8×`** (`safe`) and **`10.7–13.6×`** (`balanced`) productive-hit throughput over `v1.0.7` (`7.8–9.3×` / `8.4–10.7×` with `tmol`).
*‡L40S host note:* Measured on a dedicated AMD EPYC host (`results_l40s_clean.json`); an earlier 12-vCPU Xeon Silver host severely CPU-starved `tmol` (`31.96 /hr`) and was discarded in favor of the unthrottled host.
*§RTX A4000 `v1.0.7` CA2 note:* Stock `v1.0.7` completed `1/2` CA2 trajectories in `3,114 s` (`51m 54s`, `1.16 /hr` T1 rate) before hitting the `4,500 s` arm timeout mid-trajectory 2; the exact paired speedup is therefore left blank in the CSV (`>3.2×` lower bound vs. T1).

### Table 2 — Google Cloud TPU fleet (`v5e` / `v6e` / `v5p`, async CPU `tmol`)

Stock `v1.0.7` could not run on Cloud TPU; every Cloud TPU arm runs `v2.8.0` with
overlapped async CPU `tmol` relaxation (never `openmm`) and reports both intra-TPU Pallas
fast-kernel speedups (`vs. --no-fast-kernels`) and a Cross-Hardware Index relative to the
RTX PRO 6000 `v1.0.7` anchor (`15.08 /hr` U146, `3.59 /hr` C406).

| Cloud TPU config (HBM) | `U146` ext (`warm`) | `P218` ext (`warm`) | `C406` ext (`warm`) | Intra-TPU Fast Kernels (`U146` / `C406`) | Cross-HW Index vs. RTX 6000 `v1.0.7` (`U146` / `C406`) |
| --- | ---: | ---: | ---: | :---: | :---: |
| **TPU `v6e-4`** (`4×32 GiB`, 4 chips) | **`74.25`** (`87.71`) | `44.88` (`52.27`) | `24.87` (`26.49`) | *(4-chip scale: `2.93×` / `3.10×` vs. `v6e-1`)* | **`4.92×`** / **`6.93×`** |
| **TPU `v5p-8`** (`4×96 GiB`, 4 chips) | `72.12` | **`47.15`** | **`27.35`** (`28.62`) | *(4-chip scale: `2.90×` / `3.09×` vs. 1-chip)* | **`4.78×`** / **`7.62×`** |
| **TPU `v5e-4`** (`4×16 GiB`, 4 chips) | `54.17` (`62.93`) | `35.13` (`40.21`) | `16.94` (`17.89`) | *(4-chip scale: `2.78×` / `3.10×` vs. `v5e-1`)* | **`3.59×`** / **`4.72×`** |
| **TPU `v6e-1`** (`32 GiB`, 1 chip) | `25.34` (`25.65`) | `16.37` (`15.97`) | `8.02` (`6.45`*) | **`1.23×`** (`20.65`) / **`1.52×`** (`5.26`) | `1.68×` / `2.23×` |
| **TPU `v5p`** (`96 GiB`, 1 chip) | `24.83` (`29.22`) | `16.36` (`18.34`) | `8.84` (`6.73`*) | **`1.22×`** (`20.32`) / **`1.67×`** (`5.30`) | `1.65×` / `2.46×` |
| **TPU `v5e-1`** (`16 GiB`, 1 chip) | `19.52` (`20.33`) | `13.24` (`13.20`) | `5.46` (`4.80`*) | **`1.19×`** (`16.47`) / **`1.45×`** (`3.77`) | `1.29×` / `1.52×` |

*\*1-chip TPU `C406` (`2×4`) drain note:* Trajectory 1's async CPU `tmol` relaxation overlaps completely with Trajectory 2's AF2 design, so Trajectory 2 drains both trajectories' CPU `tmol` work at campaign end; external `traj/hr` (`3600 × 2 / wall_s`) is therefore higher than the single-trajectory T2 duration.
*Live Cloud TPU `mol1_tpu` & epitope pose-gate check (`v6e-1`):* Installing via `extras/install_colabfold_af3.sh --tpu` and running a live PD-L1 campaign (`2` kept designs) scored Mol-1 in **`30.1 s/design`** on `v6e-1`, passed `PDL1_TPU_l65_s985772_mpnn1` (`status=ok`, `Mol1_Interface_ipTM=0.9411`, `Mol1_iB_RMSD=1.59 Å`, `Mol1_Fnat=0.93`), caught a genuine shifted pose on `mpnn2` (`status=pose_mismatch`, `ipTM=0.8303`, `iB-RMSD=16.83 Å`, `Fnat=0.14`), and verified zero-refold offline re-gating via `--finalize-only --rank-by mol1 --no-mol1-pose-gate` (`re_gated=2 ok=2`).

### Table 3 — Apple Silicon M5 Max (`128 GiB`, `MetalJAX 0.11.9+fbc7`, `caps=0x3ff`)

Measured on a 128 GiB Apple M5 Max (`macOS 27.0.1`, `MetalJAX 0.11.9+fbc7`, `0` swap
pageouts across all arms; `T=4` batched warm throughput computed honestly over warm batch 2
trajectories `durs[4:]`):

| Workload (`Apple M5 Max`, `tmol`) | Mode | External (`traj/hr`) | Warm (`traj/hr`) | Peak `ri_phys` (`GiB`) | Speedup vs. `--no-fast-kernels` / `v2.1.0 fbc5` |
| --- | --- | ---: | ---: | ---: | --- |
| **Ubiquitin (`146 aa`, `8×4`)** | Default `T=4` batched | **`31.24`** | `30.26` *(batch 2)* | `12.45` | **`2.04×`** ext vs. `--no-fast-kernels` (`15.32 /hr`) |
| **Ubiquitin (`146 aa`, `6×4`)** | Default `T=4` batched | `30.10` | `29.12` *(batch 2)* | `9.71` | Consistent across partial-tail `T=4` batches |
| **Ubiquitin (`146 aa`, `4×4`)** | Scalar `T=1` (`DESIGN_BATCH=0`) | `29.88` | **`31.91`** | `9.10` | **`2.07×`** warm vs. `--no-fast-kernels` (`15.42 /hr`) · **`1.97×`** vs. `v2.1.0 fbc5` (`16.21 /hr`) |
| **Ubiquitin (`146 aa`, `3×4`)** | `--no-fast-kernels` control | `15.32` | `15.42` | `8.77` | `1.00×` same-build baseline |
| **PD-L1 (`218 aa`, `8×4`)** | Default `T=4` batched | **`13.53`** | `12.90` | `17.78` | Zero pageouts (`+1.6%` ext vs. `v2.1.0` `13.32 /hr` warm) |
| **CA2 (`406 aa`, `2×4`)** | Scalar `T=1` (`N > 256`) | **`4.66`** | `4.55` | `16.26` | **`>3×`** vs. `--no-fast-kernels` (timed out at `3,600 s` after `1/2` trajs; `21.00 GiB`) · **`+14.6%`** warm vs. `v2.1.0` (`3.97 /hr`) |

## Improvements in `v2.7.0`

`v2.7.0` targets four campaign improvements: (1) stopping dead-end AlphaFold2
trajectories early (`--early-exit safe` default, `--early-exit balanced` opt-in), (2)
parallelizing CPU PyRosetta FastRelax & InterfaceAnalyzer (`--pyrosetta-workers auto`) with
stock-order parallel waves, (3) per-backbone Mol-1 selection (`--mol1`) and opt-in
full-pool AF2 screening (`--screen-all-mpnn`), and (4) accelerating `--backend openmm`
relaxation on Linux NVIDIA GPUs via mandatory `FASPR` side-chain repacking + native CUDA
Amber99SB (`omm-cuda`, with `--relax-backend legacy` to keep `ff14SB + OBC2 + FASPR`).

### Same-machine 20-structure relaxation & scoring replay (RTX PRO 6000)

To avoid attempt-count confounding across filtered campaigns, all nine relaxation/scoring
paths processed the **exact same 20 unrelaxed AF2-predicted PD-L1 complex structures**
(10 distinct MPNN sequences × 2 models, all `181 aa` = `115` target + `66` binder; mean
`2.00` unrelaxed interchain heavy-atom clashes, max `14`) on one RTX PRO 6000 Server host
(`driver 620.70.10`, 16-vCPU quota where `--pyrosetta-workers auto` selects `14` workers;
the figure plots the seven primary comparison paths). OpenMM arms ran in replicated mirror
order (`A-B-C-D-D-C-B-A`) after warmup; every path was timed through completion of the final
interface score.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_v27_pyrosetta_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_v27_pyrosetta_light.svg" />
  <img src="figures/freebindcraft_v27_pyrosetta_light.svg" width="100%" alt="Time to relax and score 20 identical unrelaxed PD-L1 structures on an RTX PRO 6000: synchronous PyRosetta took 253.8 s, legacy OpenMM 213.9 s, parallel PyRosetta 66.4 s with 4 workers (3.82x) and 28.6 s with 14 workers (8.88x), tmol 33.3 s in 2-pose batches (20.5 s batch-20), OpenMM default FASPR plus omm-cuda 7.1 s (4.5 s relax, 47.4x faster relaxation and 30.0x faster total than legacy OpenMM with zero measured interchain clashes and mean SC 0.485 vs. 0.486 across 17 commonly scored poses), and bare omm-cuda ablation without FASPR 5.7 s (where SC drops to 0.424). Panel B shows parallel PyRosetta CPU scaling and fixed-seed parity (0.0 diff across 14/14 metrics) on NVIDIA L40S: 1.00x to 6.19x across 8 identical poses (w=0 to w=8), 3.24x and 4.53x on 40-pose saturation, and 2.25x on a 20-attempt filtered PD-L1 campaign." />
</picture>

| Path (20 identical PD-L1 complexes) | Total wall (s) | Relax (s) | Score (s) | Speedup | Relaxed clashes | Mean positional Cα RMSD (Å) | Common OpenMM `SC` *(n=17)* | Rosetta rescore `dG` (REU) | Rosetta H-bonds / unsat | 4-metric OpenMM replay pass (`0/10` legacy) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **PyRosetta sync (`w=0`)** | `253.8` | `229.6` | `24.2` | `1.00×` *(vs. w=0)* | `0.05` | `2.57` | — | `−22.28` | `2.30 / 1.30` | — |
| **OpenMM legacy (`ff14SB + OBC2 + FASPR`)** | `213.9` | `211.1` | `2.8` | `1.00×` *(vs. legacy)* | `0.00` | `0.35` | `0.486` *(med `0.550`)* | `−8.32` | `1.85 / 1.70` | `0/10` *(reference)* |
| **PyRosetta parallel (`w=4`)** | `66.4` | — | — | **`3.82×`** *(vs. w=0)* | `0.00` | `2.56` | — | `−22.59` | `2.35 / 1.05` | — |
| **`tmol` GPU (`beta_nov16`, 2-pose batches)** | `33.3` | — | — | `1.66 s/pose` | `0.05` | `1.74` | — | `−20.01` | `1.90 / 0.90` | — |
| **PyRosetta `auto` (`w=14`, new Linux default)** | **`28.6`** | — | — | **`8.88×`** *(vs. w=0)* | `0.05` | `2.56` | — | `−22.78` | `2.50 / 1.05` | — |
| **`tmol` GPU (`beta_nov16`, coalesced batch-20)** | `20.5` | — | — | `1.03 s/pose` | `0.00` | `1.84` | — | — | — | — |
| `omm-cuda → FASPR → omm-cuda` *(ablation)* | `10.0` | `7.3` | `2.7` | `21.3×` *(28.8× rel)* | `0.00` | `0.14` | `0.474` *(med `0.570`)* | `−7.77` | `2.65 / 1.65` | `1/10` *(1 false pass)* |
| **OpenMM default (`FASPR + omm-cuda`)** | **`7.1`** | **`4.5`** | `2.7` | **`30.0×`** *(**`47.4×`** rel)* | `0.00` | `0.10` | **`0.485`** *(med `0.550`)* | `−6.19` | `2.05 / 1.90` | **`0/10`** *(matches legacy)* |
| `Bare omm-cuda` *(ablation, no FASPR)* | `5.7` | `3.0` | `2.7` | `37.7×` *(71.5× rel)* | `0.00` | `0.09` | `0.424` *(med `0.520`)* | `−2.07` | `2.30 / 1.25` | `2/10` *(2 false passes)* |

*(Note: Cα RMSD above is direct positional RMSD without additional rigid-body superposition,
so FastRelax and `tmol` include global rigid-body drift whereas OpenMM/omm-cuda re-align
output coordinates to the input pose. Coalesced `tmol` batch-20 structures were discarded
before Rosetta rescoring, so Rosetta rescore columns are blank for that arm.)*

*Why FASPR is mandatory in `omm-cuda`:* All four OpenMM protocols eliminate 100% of measured
interchain heavy-atom clashes (`2.00 → 0.00` clashes/pose). However, bare `omm-cuda` runs
gradient minimization in vacuum without discrete side-chain repacking, causing common-subset
`sc-rs` shape complementarity to drop (`0.486 → 0.424`, median `0.550 → 0.520`), Rosetta
rescoring to degrade (`−2.07` vs. `−8.32 REU`, max `+43.63 REU`), and two designs to
falsely pass the 4-metric replay check (`2/10` vs. `0/10` for legacy). Running `FASPR`
before `omm-cuda`—now mandatory everywhere `omm-cuda` executes—adds only `~0.07 s/pose`
(`+1.45 s` over 20 structures in the paired protocol replay, still **`47.4×`** faster
relaxation and **`30.0×`** faster total than legacy OpenMM) while achieving similar mean
`SC` (**`0.485`** vs. **`0.486`** across 17 commonly scored poses; median `0.550` vs.
`0.550`), improved Rosetta rescore `dG` (`−6.19 REU`, max `+5.28 REU`), and matching overall
4-metric replay rejections (`0/10` passed, with `9/10` individual `SC >= 0.60` agreement).
An independent live verification of the integrated `omm_relax_single` pipeline on a second
RTX PRO 6000 host (`9.1 s` total, `5.3 s` relax incl. `1.1 s` FASPR) confirmed `20/20`
structures with `0` clashes and identical mean `SC = 0.485` (`n = 17`). Use
`--relax-backend legacy` whenever exact `ff14SB + OBC2 + FASPR` relaxation is required.

### Same-host `v1.0.7 → v2.7.0` hero benchmark (`Ubiquitin 6×4`, RTX PRO 6000 Server, replicated ABBA)

To measure `v1.0.7` (`8a10b93a`), `v2.7.0 --backend tmol`, and `v2.7.0 --backend openmm`
(`FASPR + omm-cuda`) directly on the **exact same machine with zero cross-host bridging**,
all 10 runs executed sequentially on one RTX PRO 6000 Server 600 W (`driver 620.70.10`,
`AMD EPYC 9575F`, `no_filters.json`, `seed=0`, `146 aa`, completely empty private XLA cache
per `v2.7.0` run, `0` thermal throttle samples across 1 Hz GPU telemetry, `54/54` verified
non-identical relaxed structures per run):

| Arm (`Ubiquitin 6×4`, same host) | Mode / workers | Reps | Mean wall (min–max) | Mean throughput (min–max) | Direct vs. `v1.0.7` | Same-host `openmm / tmol` |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| **`v2.7.0 openmm`** (`FASPR + omm-cuda`)* | MPS, `w=3` (`--workers-per-gpu 3`) | 2 | **`195.4 s`** *(193.4–197.4)* | **`110.6 /hr`** *(109.4–111.7)* | **`7.22×`** | **`1.226×`** *(+22.6%)* |
| `v2.7.0 openmm` (`FASPR + omm-cuda`)* | MPS, `auto → w=2`† | 1 | `203.4 s` | `106.2 /hr` | **`6.93×`** | `1.178×` *(vs. tmol w=3)* |
| **`v2.7.0 openmm`** (`FASPR + omm-cuda`)* | Non-MPS, `auto → w=2` | 2 | **`235.1 s`** *(234.6–235.6)* | **`91.9 /hr`** *(91.7–92.1)* | **`6.00×`** | **`1.317×`** *(+31.7%)* |
| **`v2.7.0 tmol`** | MPS, `auto → w=3` | 2 | **`239.6 s`** *(236.5–242.7)* | **`90.2 /hr`** *(89.0–91.4)* | **`5.89×`** | `1.000×` |
| **`v2.7.0 tmol`** | Non-MPS, `auto → w=2` | 2 | **`309.7 s`** *(307.7–311.8)* | **`69.7 /hr`** *(69.3–70.2)* | **`4.55×`** | `1.000×` |
| **`v1.0.7`** (`8a10b93a`, legacy OpenMM) | Non-MPS, `w=1`, no XLA cache | 1 | **`1,409.8 s`** *(23m 30s)* | **`15.3 /hr`** | `1.00×` | — |

*\*Backend scoring note:* `--backend openmm` uses geometric interface scoring with five
fixed energy/H-bond placeholder constants (see [metric contract](../docs/reference.md#backend-metrics)),
whereas `--backend tmol` evaluates full `beta_nov16` energies and H-bond metrics (omitting
PackStat). Notably, `v2.7.0 openmm` **without MPS (`w=2`, `91.9 /hr`, `6.00×`)** runs faster
than `v2.7.0 tmol` **with MPS (`w=3`, `90.2 /hr`, `5.89×`)**, because the post-design
MPNN + validation + relaxation + scoring loop drops from `123.2 s` (`v1.0.7`) → `17.5 s`
(`tmol` MPS) / `23.0 s` (`tmol` non-MPS) → **`7.6 s`** (`openmm` MPS) / **`8.3 s`** (`openmm`
non-MPS) and avoids per-worker PyTorch/`tmol` subprocess cold start.

*†Auto-packing & projected combined throughput note:* Under CUDA MPS, `--workers-per-gpu auto`
currently unlocks `w=3` for `tmol` (`90.2 /hr`) while keeping `openmm` at `w=2` (`106.2 /hr`,
`6.93×`); explicit `--workers-per-gpu 3` unlocks the full `110.6 /hr` (`7.22×`, `77.8 GiB`
peak VRAM). An earlier single-rep check on a smaller 16-vCPU `driver 620.70.10` host measured
`209.6 s` (`103.1 /hr`) vs. `tmol`'s `241.4 s` (`89.5 /hr`, `+15.2%`), consistent with the
replicated ABBA table above. Combining the measured `7.22×` same-host engine speedup
(`5.89×` with `tmol`) with the 5-fold cross-validated empirical early-exit multipliers below
(`+5.2%` / `+12.5%` on 4-stage miniproteins; `+24.7%` / `+43.4%` on 3-stage peptides)
projects **`7.60×`–`9.00×`** (`safe`, default) and **`8.12×`–`10.35×`** (`balanced`)
effective productive-hit throughput over `v1.0.7` (`6.20×`–`7.34×` / `6.62×`–`8.44×` with
`tmol`; projection combining the 4-stage fixed-workload engine anchor with filtered-campaign
early-exit replay).

### Additional PyRosetta scaling and parity measurements

| Experiment | Measured result | Scope & memory |
| --- | --- | --- |
| **8 identical saved poses** (`NVIDIA L40S`, 23 vCPUs, `w=0 / 1 / 2 / 4 / 8`) | `138.8 → 137.4 → 68.9 → 39.6 → 22.4 s` (`1.00× / 1.01× / 2.01× / 3.51× / 6.19×`) | `~570–650 MiB` marginal PSS per additional worker (`1.21 → 3.17 → 5.15 GiB` tree PSS for `w=1 / 4 / 8`) |
| **40-pose fixed-count saturation** (`L40S`, `no_filters.json`, `w=0 / 4 / 8`) | `934.5 → 288.3 → 206.3 s` (**`3.24×`** at `w=4`, **`4.53×`** at `w=8`) | Foreground PyRosetta stall cut `801.2 → 149.2 → 76.8 s` (`−81% / −90%`) |
| **20-attempt filtered PD-L1 campaign** (`L40S`, `w=0` vs. `w=4` vs. `tmol`) | `99.3 → 44.2 min` (**`2.25×`** raw / `2.22×` compile-adj; `tmol` `30.4 min`) | Arms scored differing counts (`180`, `140`, and `80` poses); `w=4` PSS (`7.69 GiB`) matched `tmol` (`7.66 GiB`) |
| **Fixed-seed equal-state parity** (`L40S`, `-constant_seed -jran 123`, 2 poses) | `0.0` max abs diff across 14/14 metrics, `0.0 Å` Cα RMSD | Unseeded FastRelax exhibits normal Rosetta stochasticity (`≤ 11.52 REU` across the 8-pose sweep) |

### Full-pool MPNN screening (`--screen-all-mpnn`) and per-backbone Mol-1 selection

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_v27_mpnn_mol1_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_v27_mpnn_mol1_light.svg" />
  <img src="figures/freebindcraft_v27_mpnn_mol1_light.svg" width="100%" alt="Panel A shows observed 20-attempt PD-L1 MPNN loop timings per FULL trajectory on RTX PRO 6000 for openmm (11.0 s stock vs. 8.8 s screen-all, wall 792 s vs. 764 s) and tmol (19.1 s stock vs. 17.6 s screen-all, wall 981 s vs. 1026 s), alongside a fixed-pool control note showing 546 to 700 AF2 screens and 113 to 112 minimum relaxations on identical candidates. Panel B plots Mol-1 pose-consistent selections out of 20 versus amortized GPU time per backbone across 3 targets and 10 backbones: AF2 i_pTM top-2 selects 6/20, AF2 ipSAE top-2 selects 8/20, stock MPNN order selects 9/20, fast 3/1 gated selects 9/20, AF2 top-4 to 19/5 selects 12/20, and both AF2 top-6 and all-passers 19/5 Mol-1 select 15/20 (p = 0.0156 vs. AF2 i_pTM)." />
</picture>

#### Table A — Observed 20-attempt PD-L1 MPNN screening timing (`RTX PRO 6000`, `185 aa`, `num_seqs=20`, `cap=2`, `--early-exit safe`)

| Backend & mode | Wall (s) | FULL trajs | MPNN loop / FULL traj (s) | AF2 complex + monomer / traj (s) | Relax + wait + score / traj (s) | Relaxed poses / accepted | Accepted AF2 `i_pTM` / `ipSAE` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `openmm` · stock order | `792.2` | `15` | `11.04` | `5.79` | `4.54` | `71` / `10` (`14.1%`) | `0.758` / `0.588` |
| `openmm` · `--screen-all-mpnn` | `764.4` *(`−3.5%`)* | `17` | `8.80` *(`−20.3%`)* | `6.43` | `1.75` | `30` / `13` (`43.3%`) | `0.808` / `0.673` |
| `tmol` · stock order | `980.8` | `15` | `19.14` | `6.53` | `12.03` | `64` / `5` (`7.8%`) | `0.778` / `0.643` |
| `tmol` · `--screen-all-mpnn` | `1,026.3` *(`+4.6%`)* | `17` | `17.56` *(`−8.3%`)* | `7.17` | `9.91` | `59` / `16` (`27.1%`) | `0.817` / `0.696` |
| `pyrosetta` · `--screen-all-mpnn` vs. stock waves | *Not yet measured head-to-head* | — | — | — | — | — | — |

*Fixed-pool control note:* Because non-deterministic CUDA runs diverged numerically at Step 2 (`0` shared trajectory sequences; `15` vs. `17` FULL trajectories between arms), the lower relaxation count in the live `openmm` `--screen-all-mpnn` run should **not** be read as a guaranteed causal reduction in relaxations. Replaying `--screen-all-mpnn` vs. stock order on the exact same uncensored candidate pools (`35` trajectories) increased AF2 screens from `546 → 700` (`+154`, costing `~0.32 s` per extra AF2 screen on RTX PRO 6000) while keeping minimum relaxations essentially unchanged (`113 → 112`).

#### Table B — Three-target per-backbone Mol-1 selection replay (`PD-L1`, `IL-13`, `IL-7Rα`; `10` multi-passer backbones, `82` filter-passers → `20` selected, `cap=2/backbone`)

| Selection strategy | Mol-1 pose matches (`≤ 2.5 Å`) | Strong (`≤ 2.5 Å` & `Mol1 i_pTM ≥ 0.70`) | Viable backbones recovered | Amortized Mol-1 GPU time / backbone | Notes |
| --- | ---: | ---: | ---: | ---: | --- |
| **AF2 `i_pTM` top-2** | `6 / 20` (`30%`) | `4 / 20` | `5 / 10` | `0.0 s` | Historical replay used 2-decimal CSV rounding (shipping `--screen-all-mpnn` uses unrounded `i_pTM` + `ipSAE` tie-break) |
| **AF2 `ipSAE` top-2** | `8 / 20` (`40%`) | `7 / 20` | `6 / 10` | `0.0 s` | Better than AF2 `i_pTM` alone, still misses half of Mol-1 pose-consistent hits |
| **Stock MPNN order** *(first 2 passers)* | `9 / 20` (`45%`) | `9 / 20` | `7 / 10` | `0.0 s` | Default when `--mol1` is off (avoids AF2 proxy bias) |
| **Fast `3/1` Mol-1 gated** | `9 / 20` (`45%`) | — | — | `7.1 s` | `56%` pose false-negative rate vs. full `19/5`; not shipped |
| **AF2 top-4 → `19/5` Mol-1** | `12 / 20` (`60%`) | — | `8 / 8` | `12.3 s` | Recoverable via `--mol1-pool 4` |
| **AF2 top-6 → `19/5` Mol-1** | `15 / 20` (`75%`) | `14 / 20` | `8 / 8` | `17.3 s` | Matches full pool on this 3-target set (`--mol1-pool 6`) |
| **All filter-passers → `19/5` Mol-1** *(default `--mol1`)* | **`15 / 20`** (`75%`) | **`14 / 20`** | **`8 / 8`** | `25.6 s` | Exact McNemar `p = 0.0156` vs. AF2 `i_pTM`; `~3.09 s/design` batched on RTX PRO 6000 (`2.33 s` IL-13, `3.28 s` PD-L1, `5.90 s` IL-7Rα) |

*Scope note:* Table B is a historical `v2.7.0` replay evaluated under `v2.7.0`'s global target-aligned binder Cα RMSD gate (`≤ 2.5 Å`, prior to `v2.8.0`'s stricter epitope-aligned `iB-RMSD` + `Fnat` interface pose gate) and measures orthogonal cross-model pose agreement (`cf-af3 --model=mol1` `19` recycles / `5` samples with cached target MSA + template) rather than experimental wet-lab binding.

### Empirical trajectory early exit (`--early-exit safe` default / `balanced` opt-in)

Full derivation, 22,966 GPU-hour funnel, threshold calibration curves, paired `i_pTM` quality analysis, 8-feature linear model specification, marginal-return stopping rule, and automatic preset guardrails are documented with matching light/dark figures in [early-exit methodology](../docs/early_exit.md).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_v27_early_exit_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_v27_early_exit_light.svg" />
  <img src="figures/freebindcraft_v27_early_exit_light.svg" width="100%" alt="Empirical trajectory early-exit benchmark: Panel A plots strict 5-fold cross-validation across 149,995 historical filtered trajectories (507 hit-producing campaigns), showing safe default retains 99.17% of miniprotein and 99.58% of peptide hit trajectories with 0/507 campaigns wiped and 100% of campaign #1 hits kept for +5.2% and +24.7% more hits per GPU-hour (+6.0% elite i_pTM >= 0.80 hits on miniproteins), while balanced retains 96.47% and 97.46% for +12.5% and +43.4% more hits per GPU-hour (+14.6% elite hits on miniproteins), with pruned miniprotein hits scoring 0.060 (safe) and 0.032 (balanced) lower i_pTM within campaigns. Panel B summarizes prospective validation across 298 live shadow trajectories on five targets (25/25 safe, 24/25 balanced) and the 3,264-trajectory Wave 1 ten-target sweep." />
</picture>

| Historical replay (`149,995` trajectories, `640` filtered campaigns ≥ 50 trajs; `507` productive) | All trajs stopped | Productive trajs kept | Campaigns wiped | Best campaign `i_pTM` kept | Pruned vs. kept paired `i_pTM` | Projected productive trajs / GPU-hr (95% CI) | Elite (`i_pTM ≥ 0.80`) hits / GPU-hr |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Miniprotein (4-stage) · `safe`** *(default, Step 75 + β-protect)* | `30.0%` | `11,098 / 11,191` (**`99.17%`**) | **`0 / 469`** | **`469 / 469` (`100%`)** | **`−0.060`** *(−0.075 to −0.045)* | **`+5.2%`** *(4.3–6.1%)* | **`+6.0%`** |
| **Miniprotein (4-stage) · `balanced`** *(5 checkpoints)* | `40.2%` | `10,796 / 11,191` (**`96.47%`**) | `2 / 469` (`0.4%`) | `457 / 469` (`97.4%`) | **`−0.032`** *(−0.041 to −0.023)* | **`+12.5%`** *(9.8–15.1%)* | **`+14.6%`** |
| **Peptide (3-stage) · `safe`** *(default, Step 75)* | `39.9%` | `705 / 708` (**`99.58%`**) | **`0 / 38`** | **`38 / 38` (`100%`)** | `−0.004` *(n=4, NS)* | **`+24.7%`** *(13.4–38.6%)* | **`+24.7%`** |
| **Peptide (3-stage) · `balanced`** *(5 checkpoints)* | `45.9%` | `690 / 708` (**`97.46%`**) | **`0 / 38`** | **`38 / 38` (`100%`)** | `−0.015` *(n=26, NS)* | **`+43.4%`** *(22.0–71.8%)* | **`+41.8%`** |

## Release progression and `v2.6.0` Stack-Epoch benchmarks

**Measurement protocol (RTX PRO 6000 Server 96 GB 600 W, locked JAX `0.11.2` / CUDA 12.9 / `cuEquivariance 0.14.0` / `tmol 1.0.0`, NVIDIA driver `580.x` across all five columns):**
All five releases ran fixed filter-bypassed workloads (`no_filters.json`, measuring
completed trajectories per hour rather than accepted or experimentally active binders)
with private per-run caches and zero synthetic rescaling. Earlier releases (`v1.0.7`
`8a10b93a`, `v2.0.0` `72484519` [amber canary], and `v2.1.0` `70ee8d90`) were recorded on
an RTX PRO 6000 Server host (`driver 580.105.08`, `AMD EPYC 9575F`). To compare `v2.3.0`
(`b2adc320`) and `v2.6.0` (`3e51aa63`) cleanly on NVIDIA driver `580.x` without
driver-branch skew, both ran **same-host back-to-back** on a 600 W RTX PRO 6000 Server
host (`AMD EPYC 9B45`, `driver 580.178.04`, single paired block `diagnostic_only=true`):
**six** campaigns passed full workload-matching pairing verification (`paired=true`),
while `pdl1_varlen` completed with `returncode=0` and `0` runtime/relax errors as an
unmatched same-host observation (`paired=false`, harness exit `6` because `v2.5.0+`
uniform length sampling changed both realized lengths and greedy tries). All five GPU
execution and `tmol` canary probes matched the Epoch-1 reference within `1.4–6.7%`, while
the host measured `38.0–40.8%` lower estimated net XLA compilation time (`37.5` vs.
`62.3 s`, triggering a fast-side `red` compile canary); the rightmost column therefore
reports **both** direct unrescaled ratios against `v1.0.7` and conservative **bridged**
ratios anchored via the earlier `v2.3.0` Workstation Edition `driver 580.126.09` run
(`v2.3.0_WS × (v2.6.0 / v2.3.0) / v1.0.7`). A separate equal-work `v2.5.0 → v2.6.0` paired
verification on a second RTX PRO 6000 Server host (`driver 620.70.10`) also confirmed
`1.23×` wall / `1.28×` steady `T2` speedup on `3×10` Ubiquitin and `−46.8 s` cold
(`−6.0%`) on equal-length 8-attempt PD-L1 (details below and in the
[benchmark record](provenance/benchmark-record.md)). `v1.0.7` ran its shipping PyRosetta-free
OpenMM CUDA configuration (`w=1`, uncached); `v2.0.0`–`v2.6.0` ran `--backend tmol` with
default fast kernels and persistent disk caching (`--workers-per-gpu auto` on Ubiquitin
auto-pack; `w=1` elsewhere).

*Clock definitions:* External throughput counts completed trajectories from process launch
to exit (`3600 × N / wall_s`); warm throughput covers completions after trajectory 1;
TTFD measures launch to completion of trajectory 1. Work columns list `trajectories ×
MPNN sequences per trajectory` (workload size, not replicate count).

| Campaign (work) | `v1.0.7` *(Server 580.105)* | `v2.0.0` *(Server 580.105)* | `v2.1.0` *(Server 580.105)* | `v2.3.0§` *(paired 580.178)* | `v2.6.0§` *(paired 580.178)* | Same-host `v2.3 → v2.6` (vs. `v1.0.7` direct / bridged§) |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| **Ubiquitin, auto-pack** (`6×4`, `146 aa`) | `14.24 /hr` *(wall `1516.5 s`, `w=1`)* | `57.37 /hr` *(wall `376.5 s`, `w=2`)* | `64.96 /hr` *(wall `332.5 s`, `w=2`)* | `103.19 /hr` *(wall `209.3 s`, `w=3` MPS)* · `77.29 /hr` *(wall `279.5 s`, `w=2` non-MPS)* | **`106.67 /hr`** *(wall `202.5 s`, `w=3` MPS)* · **`81.06 /hr`** *(wall `266.5 s`, `w=2` non-MPS)* | **`+3.4%`** MPS (**`7.49×`** direct / **`6.33×`** bridged, **−87% GPU-hrs**) · **`+4.9%`** non-MPS (**`5.69×`** / **`5.02×`**) |
| **CA2 Medium** (`2×4`, `406 aa`, `w=1`) | `3.42 /hr` *(warm `4.09 /hr` · TTFD `1224.8 s`)* | `12.16 /hr` *(warm `14.83 /hr` · TTFD `345.8 s`)* | `13.11 /hr` *(warm `15.76 /hr` · TTFD `317.1 s`)* | `15.56 /hr` *(warm `17.38 /hr` · TTFD `252.8 s`)* | **`15.98 /hr`** *(warm `16.99 /hr`\* · TTFD **`236.2 s`**)* | **`+2.7%`** ext · **`−6.6%`** TTFD (**`4.68×`** direct / **`4.45×`** bridged) |
| **Ubiquitin, empty cache** (`3×10`, `146 aa`, `w=1`) | `9.14 /hr` *(warm `10.06 /hr` · TTFD `464.0 s`)* | `26.97 /hr` *(warm `34.52 /hr` · TTFD `188.8 s`)* | `30.21 /hr` *(warm `39.00 /hr` · TTFD `170.5 s`)* | `44.87 /hr` *(warm `57.38 /hr` · TTFD `112.4 s`)* | **`56.92 /hr`** *(warm **`73.80 /hr`** · TTFD **`89.1 s`**)* | **`+26.9%`** ext · **`+28.6%`** warm · **`−20.8%`** TTFD (**`6.23×`** / **`4.93×`**) |
| **Ubiquitin, fresh restart** (`1×10`, `146 aa`, `w=1`) | `9.14 /hr` *(TTFD `392.8 s`)* | `30.79 /hr` *(TTFD `114.8 s` · `4/135` hits)* | `34.30 /hr` *(TTFD `102.2 s` · `133/134` hits)* | `45.18 /hr` *(TTFD `77.0 s` · `24/24` hits)* | **`51.68 /hr`** *(TTFD **`66.9 s`** · **`24/24` hits**)* | **`+14.4%`** ext · **`−13.1%`** TTFD (**`5.87×`** TTFD vs. `v1.0.7`; **`5.66×`** / **`4.64×`** ext) |
| **Ubiquitin, traj-cache** (`3×10`, `146 aa`, `w=1`) | — *(mode absent; cold `1181.3 s`)* | `26.84 /hr` *(warm `35.87 /hr` · wall `402.4 s`)* | `30.32 /hr` *(warm `40.95 /hr` · wall `356.2 s`)* | `48.09 /hr` *(warm `63.73 /hr` · wall `224.6 s`)* | **`56.97 /hr`** *(warm **`74.40 /hr`** · wall **`189.6 s`**)* | **`+18.5%`** ext · **`+16.7%`** warm · **`−15.6%`** wall (**`6.23×`** wall / **`5.13×`** bridged) |
| **PD-L1, variable length‡** (`4×2`, `[65, 150]`, `w=1`) | `13.68 /hr` *(warm `15.32 /hr` · TTFD `345.9 s`)* | `20.91 /hr` *(warm `20.82 /hr` · TTFD `165.7 s`)* | `23.78 /hr` *(warm `23.62 /hr` · TTFD `144.5 s`)* | `32.52 /hr` *(warm `33.07 /hr` · TTFD `113.2 s`)* | **`41.07 /hr`** *(warm **`48.62 /hr`** · TTFD `125.7 s`)* | **`+26.3%`** ext · **`+47.0%`** warm‡ (**`3.00×`** direct / **`2.31×`** bridged) |

*\*CA2 `2×4` warm note: In `v2.6.0`, Trajectory 1's `tmol` relaxation drained completely in the background (`0.00 s` T1 wait vs. `6.21 s` in `v2.3.0`), cutting T1 from `250.1 → 233.4 s` (`−16.6 s` TTFD) and total 2-trajectory wall time by `−12.0 s` (`462.7 → 450.7 s`), while the overlapped drain slightly lengthened T2 (`207.2 → 211.9 s`, shifting the 1-trajectory warm rate from `17.38 → 16.99 /hr`).*

*‡ Changing-length note (`seed=0`, unmatched `paired=false`): `v1.0.7` drew binder lengths
`[112, 127, 95, 85]` (mean `104.8 aa`), `v2.0.0`–`v2.3.0`'s stratified scheduler visited
`[76, 98, 119, 140]` (mean `108.3 aa`, greedy tries `[1, 1, 2, 2]`), and `v2.5.0`–`v2.6.0`'s
uniform sampling drew `[112, 67, 110, 123]` (mean `103.0 aa`, `−4.85%` shorter mean length,
greedy tries `[2, 1, 2, 2]`), causing the frozen harness to mark `pdl1_varlen` unmatched
(`rc=6`) even though both processes exited `0` with `0` errors. Alongside that workload
difference, non-design stages dropped sharply (`mpnn_gen` `53.7×`, `af2_monomer` `5.35×`,
`mpnn_score` `14.4×`, `mpnn_loop` `1.99×`), and the exact equal-length 8-attempt
`v2.5.0 → v2.6.0` sweep below confirmed `−46.8 s` (`−6.0%`) cold and `−6.28 s` (`−1.2%`)
warm-disk speedup.*

*§ Host & driver provenance note: `v2.3.0` (`b2adc320`) and `v2.6.0` (`3e51aa63`) ran
same-host on an RTX PRO 6000 Server 600 W host (`driver 580.178.04`, `AMD EPYC 9B45`).
Phase 0 canary GPU and `tmol` probes matched the Epoch-1 `driver 580.105.08` reference
within `1.4–6.7%`, while estimated net XLA compilation time was `38.0–40.8%` lower
(`37.5` vs. `62.3 s`, triggering a fast-side `red` compile canary) without isolating
driver vs. CPU contributions. That faster host lifted both arms relative to the earlier
`driver 580.126.09` Workstation Edition anchor (`v2.3.0` MPS `87.22 /hr`, non-MPS
`68.18 /hr`). The "bridged" column multiplies the earlier `v2.3.0` WS rates by each
campaign's same-host `v2.6.0 / v2.3.0` ratio so `v2.3.0 → v2.6.0` progress is directly
comparable to prior releases.*

## Improvements in `v2.6.0`

Wave 4 focused on the remaining post-design bottlenecks—foreground CPU scoring & DSSP,
`tmol` relaxation wait time, and variable-length ProteinMPNN / monomer validation
compilation—while respecting every user-selected relaxation backend and keeping GPU
memory limits unchanged (peak NVML VRAM within `+0.33 GiB` across all paired campaigns,
`0` OOMs; peak host RSS fell `−232 MiB` on cold PD-L1 and `−308 MiB` on Ubiquitin ABBA
mean, while CA2 `2×4` rose `+1,012 MiB`). Verification confirmed strong numerical and
operational parity across all promoted changes: bit-exact DSSP agreement against stock
BioPython (`0/41` mismatches on live Linux `mkdssp`), exact `float32` sequential RMSD
threshold rounding (`0/10,000` mismatches including boundary fixtures `3.51` and `6.01` Å),
identical `tmol` energies when rescoring the same structure (`max |ΔdG| = 0.000000`;
coalesced batched relaxation showed normal FP32 relaxation variance of `0.233 REU` mean /
`3.16 REU` max per-pose), `16/16` exact autoregressive MPNN sequence parity under
partitionable Threefry PRNG, and `100%` strict FIFO CSV ordering and exact design names
across all E2E runs.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_v26_optimizations_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_v26_optimizations_light.svg" />
  <img src="figures/freebindcraft_v26_optimizations_light.svg" width="100%" alt="FreeBindCraft v2.6.0 breakdown: Ubiquitin 3x10 foreground stage timings including broken-axis v1.0.7 baseline showing a 49.0% drop in validation and scoring wait time (88.7 to 45.3 s, 1.96x), six workload-matched paired v2.3.0 to v2.6.0 campaigns plus an unmatched PD-L1 observation on driver 580.178.04 alongside an equal-work v2.5.0 to v2.6.0 verification inset, and sub-stage breakdown showing 13.0x faster CPU scoring, 13.2x faster MPNN generation, and 43.1% lower async tmol wait." />
</picture>

### Same-host `v2.3.0 → v2.6.0` campaigns (6 matched paired + 1 PD-L1‡; RTX PRO 6000 Server 600 W, driver `580.178.04`)

| Campaign (work) | `v2.3.0` wall / warm | `v2.6.0` wall / warm | Speedup (ext / warm) | Observed timing shift |
| --- | ---: | ---: | :---: | :--- |
| **Ubiquitin, empty cache** (`3×10`) | `240.7 s` / `57.4 /hr` | **`189.7 s`** / **`73.8 /hr`** | **`+26.9%`** / **`+28.6%`** | Legacy empty-cache (`189.7 s`) and traj-cache (`189.6 s`) presets converge (both always-on resident); `mpnn_score` **`−92.9%`**, `af2_monomer` **`−55.7%`**, `tmol` wait **`−38.3%`** |
| **PD-L1, 4-length sweep‡** (`4×2`, unmatched) | `442.8 s` / `33.1 /hr` | **`350.6 s`** / **`48.6 /hr`** | **`+26.3%`** / **`+47.0%`** | Unmatched uniform lengths/tries‡; `mpnn_gen` **`53.7×`**, `af2_monomer` **`5.35×`**, `mpnn_score` **`14.4×`**, `mpnn_loop` **`−49.6%`** |
| **Ubiquitin, traj-cache** (`3×10`) | `224.6 s` / `63.7 /hr` | **`189.6 s`** / **`74.4 /hr`** | **`+18.5%`** / **`+16.7%`** | `mpnn_loop` `88.7 → 45.3 s` (**`−49.0%`**, **`1.96×`**): `tmol` wait `43.8 → 24.9 s` (`−43.1%`), `mpnn_score` `18.6 → 1.4 s` (**`13.0×`**), `mpnn_gen` **`13.2×`** |
| **Ubiquitin, fresh restart** (`1×10`) | `79.7 s` *(TTFD `77.0 s`)* | **`69.7 s`** *(TTFD **`66.9 s`**)* | **`+14.4%`** *(`−13.1%` TTFD)* | `mpnn_loop` `32.1 → 20.0 s` (`−37.8%`), `mpnn_score` **`−92.6%`** (`24/24` XLA cache hits) |
| **Ubiquitin, non-MPS `w=2`** (`6×4`) | `279.5 s` (`77.3 /hr`) | **`266.5 s`** (**`81.1 /hr`**) | **`+4.9%`** | Solo `w=1` non-MPS jumped `284.6 → 258.6 s` (**`83.5 /hr`** ext, **`102.0 /hr`** warm — faster than `w=2` on short runs!) |
| **Ubiquitin, CUDA MPS `w=3`** (`6×4`) | `209.3 s` (`103.2 /hr`) | **`202.5 s`** (**`106.7 /hr`**) | **`+3.4%`** | **`7.49×`** direct / **`6.33×`** bridged vs. `v1.0.7`; solo `w=1` under MPS `327.5 → 300.4 s` (`+9.0%` from faster CPU scoring & MPNN) |
| **CA2 Medium** (`2×4`, `406 aa`) | `462.7 s` / `17.38 /hr` | **`450.7 s`** / `16.99 /hr`\* | **`+2.7%`** *(`−6.6%` TTFD)* | `mpnn_loop` `−31.9%` (`mpnn_score` `−91.5%`, T1 `tmol` wait **`0.00 s`**); AF2 design dominates (`86.2%`) at `406 aa` |

### Equal-work `v2.5.0 → v2.6.0` paired verification (RTX PRO 6000 Server 600 W, exact matched lengths & seeds)

To isolate Wave 4 cleanly from `v2.5.0`'s uniform length-sampling change and verify
`JAX_PLATFORMS=cuda` (zero CPU backend) residency, `v2.5.0` (`1b3278b7`) and `v2.6.0`
(`3e51aa63` / `ea51ccf`) were compared back-to-back on identical seeds and binder lengths:

| Workload (exact matched lengths & seeds) | `v2.5.0` (`1b3278b7`) | `v2.6.0` | Observed delta | Notes & parity |
| --- | ---: | ---: | :---: | :--- |
| **Ubiquitin `3×10` ABBA** (warm XLA, 2 reps) | `201.8 s` *(warm `62.2 /hr`, T2 `57.2 s`)* | **`163.9 s`** *(warm **`74.5 /hr`**, T2 **`44.8 s`**)* | **`1.23×`** wall · **`+19.8%`** warm · **`1.28×`** T2 | `mpnn_score` **`8.7×`**, `tmol` wait `−38.0%`, RSS **`−308 MiB`**; `COALESCE=0` clamp: `188.2 s` (**`1.07×`**, `0` regression) |
| **PD-L1 8-attempt varlen** (`[65–140]`, cold, `JAX_PLATFORMS=cuda`) | `776.9 s` *(warm `41.7 /hr`, `5/8` mono hits)* | **`730.1 s`** *(warm **`44.3 /hr`**, **`8/8`** mono hits)* | **`−46.8 s`** (`1.064×`) · **`+6.3%`** warm | `mpnn_gen` **`38.8×`**, `af2_monomer` **`3.01×`**, `mpnn_score` **`8.0×`**, RSS **`−232 MiB`**, `0` LRU evictions |
| **PD-L1 8-attempt varlen** (warm-disk restart, `JAX_PLATFORMS=cuda`) | `509.3 s` | **`503.0 s`** | **`−6.3 s`** (`−1.2%`) | `221 → 221` XLA cache files (`0` net new files), `0` LRU evictions, RSS `−218 MiB` |
| **CA2 `2×4`** (`406 aa`, warm XLA) | `423.2 s` *(T1 `214.2 s`)* | **`417.2 s`** *(T1 **`203.3 s`**)* | **`−6.0 s`** (`1.014×`) · T1 **`1.053×`** | T1 `tmol` wait **`0.00 s`** (was `7.00 s`), `mpnn_score` **`6.3×`**, `100%` FIFO CSV & exact design names (RSS `+1,012 MiB`) |

<a id="improvements-in-v230"></a>
<details>
<summary>Previous release: Improvements in v2.3.0 (v2.2.0 → v2.3.0 paired WS driver 580.126.09 & 16–48 GB capacity calibration)</summary>

Scoped verification checks on commit `b2adc320` (and in-memory `tmol` parity checks) confirmed
tight numerical agreement within each tested mode: unpadded FP32 dead-dropout pruning
gradients matched with minimum cosine `0.99999989` (`146` & `406 aa`), padded vs. unpadded
FP32 design gradients matched with minimum cosine `0.999817` across 8 PD-L1 boundary
lengths (with BF16 gate passing `0` non-finite and `0.0` dead gradients), 3-recycle padded
validation modes (`617 → 640 aa`, FP32) agreed within `Cα RMSD ≤ 3.2×10⁻⁵ Å` (unpadded
`146 aa` validation `Cα RMSD = 0.0067 Å`), and in-memory `tmol` scoring matched standalone
rescoring of the same relaxed structures within `≤ 0.01 REU` (`≤ 0.04 REU` after `Bio.PDB`
re-alignment across 20 complexes).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_v23_optimizations_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_v23_optimizations_light.svg" />
  <img src="figures/freebindcraft_v23_optimizations_light.svg" width="100%" alt="FreeBindCraft v2.3.0 breakdown: Ubiquitin 3x10 foreground stage timings including broken-axis v1.0.7 baseline and aggregate background tmol busy time, all 7 same-host paired v2.2.0 to v2.3.0 campaigns on driver 580 plus a separate 8-length PD-L1 padding ablation inset, and staged 4-GPU unchunked memory calibration." />
</picture>

### Same-host paired `v2.2.0 → v2.3.0` campaigns (RTX PRO 6000 WS 600 W, driver `580.126.09`)

| Campaign (work) | `v2.2.0` wall / warm | `v2.3.0` wall / warm | Speedup (ext / warm) | Observed timing shift |
| --- | ---: | ---: | :---: | :--- |
| **Ubiquitin, traj-cache** (`3×10`) | `327.6 s` / `48.2 /hr` | **`272.9 s`** / **`60.5 /hr`** | **`+20.1%`** / **`+25.7%`** | Foreground validation/scoring wait `156.1 → 102.5 s` (**`−34.3%`**); aggregate bg `tmol` `116.0 → 113.1 s` |
| **Ubiquitin, empty cache** (`3×10`) | `358.4 s` / `40.5 /hr` | **`304.0 s`** / **`49.8 /hr`** | **`+17.9%`** / **`+22.7%`** | Lower foreground validation/scoring wait + cross-traj overlap (`−12.7%` TTFD) |
| **Ubiquitin, fresh restart** (`1×10`) | `113.0 s` *(TTFD `109.2 s`)* | **`97.1 s`** *(TTFD **`92.9 s`**)* | **`+16.4%`** *(`−14.9%` TTFD)* | Faster validation + in-memory `tmol` (`24/24` cache hits) |
| **PD-L1, 4-length sweep** (`4×2`, `[65–150]`) | `611.0 s` / `23.6 /hr` | **`576.0 s`** / **`26.3 /hr`** | **`+6.1%`** / **`+11.4%`** | Foreground validation/scoring wait `86.9 → 47.3 s` (**`−45.6%`**); T3 `l119` `151.8 → 66.0 s` |
| **Ubiquitin, CUDA MPS `w=3`** (`6×4`) | `262.5 s` (`82.3 /hr`) | **`247.6 s`** (**`87.2 /hr`**) | **`+6.0%`** | Faster `w=3` MPS campaign (`6.12×` vs. `v1.0.7`); solo `w=1` under active MPS `383.0 → 379.0 s` (`+1.0%`; stop MPS for `w=1` to unlock async `tmol`) |
| **CA2 Medium** (`2×4`, `406 aa`) | `508.6 s` / `17.82 /hr` | **`486.7 s`** / **`18.11 /hr`** | **`+4.5%`** / **`+1.6%`** | Faster TTFD `301.5 → 283.1 s` (`−6.1%`) and faster warm steady-state (`4.33×` vs. `v1.0.7`) |
| **Ubiquitin, non-MPS `w=2`** (`6×4`) | `330.7 s` (`65.3 /hr`) | **`316.8 s`** (**`68.2 /hr`**) | **`+4.4%`** | Non-MPS solo `w=1` jumped `375.5 → 329.6 s` (**`+13.9%`** ext, **`91.8 /hr`** warm) |

### Separate `v2.3.0` adaptive length-padding ablation (8-length PD-L1 `[65–150 aa]`, commit `b2adc320`)

To isolate adaptive design padding (`FREEBINDCRAFT_PAD_DESIGN=off` vs. default `auto`,
keeping all other `v2.3.0` features active in both arms), an 8-length PD-L1 sweep
(`76, 98, 119, 140, 65, 87, 109, 130` residues, mapped into `208 / 240 / 272` padded
capacities) was run cold and warm on RTX PRO 6000:

| Condition (same `v2.3.0` `b2adc320`) | `pad_off` | `pad_auto` | Observed delta | Notes |
| --- | ---: | ---: | :---: | :--- |
| **Cold 8-length sweep** (empty cache) | `1,101.0 s` *(AF2 design `791.1 s`, `8` misses)* | **`977.0 s`** *(AF2 design **`639.0 s`**, **`3`** misses)* | **`−11.3%`** wall (`+12.7%` rate) · **`−19.2%`** AF2 design | Peak NVML `82,334 → 82,170 MiB`; `92/92` cold padded PDBs exact length |
| **Warm 8-length replay** (cached) | `574.9 s` *(AF2 design `405.2 s`)* | `591.0 s` *(AF2 design `434.2 s`)* | **`+2.8%`** wall · `+7.1%` AF2 design | `30/30` warm padded PDBs exact (`122/122` padded PDBs exact; `238/238` total across all 4 arms) |

*Acceptance-gate note:* This ablation did not meet the script's strict internal
`−15% cold / ≤+1% warm` gate (`summary.passed=false`), reflecting the modest `+2.8%`
warm compute overhead of padded buckets alongside the `−124 s` (`−11.3%`) cold savings
when exploring wide length ranges. Fixed-length campaigns remain unpadded by default.

### Larger unchunked complexes on 16–48 GB GPUs (`v2.3.0` staged 4-GPU calibration)

Each GPU tier was evaluated using isolated length sweeps (existing chunked policy vs.
unchunked) and **staged in-process memory calibration** exercising design, validation,
persistent `tmol`, and subsequent design residency under the default `0.85` memory cap
(`0` OOMs across promoted tiers; multi-worker packing and active NVIDIA MPS sessions
retain conservative `384 / 512 / 768 / 1,024 / 1,280` limits):

| Physical GPU | `v2.2.0` unchunked cap | `v2.3.0` unchunked cap | Isolated step speedup & peak JAX memory at new cap | Staged memory calibration headroom (`0` OOMs) |
| --- | ---: | ---: | --- | --- |
| **RTX A4000 · 16 GB** | `384 aa` | **`448 aa`** *(+17%)* | `448 aa`: `8.97 → 7.19 s` (**`1.25×`**), `8.85 → 7.50 GiB` (**`−1.35 GiB`**) | `9.48 / 10.64 GiB` JAX pool (`10.9%`), `11.96 / 15.99 GiB` NVML (`25.2%`) |
| **RTX 4090 · 24 GB** | `512 aa` | **`640 aa`** *(+25%)* | `640 aa`: `7.01 → 6.23 s` (**`1.13×`**), `16.23 → 13.45 GiB` (**`−2.78 GiB`**) | `15.62 / 17.31 GiB` JAX pool (`9.8%`); `617→640→641` soak `22.16 GiB` NVML (`768 aa` OOMed under `17.31 GiB` budget) |
| **RTX 5090 · 32 GB** | `768 aa` | **`768 aa`** *(retained)* | `768 aa` unchunked verified (`832 aa` held for safety margin) | `20.12 / 24.02 GiB` JAX pool (`16.2%`), `26.89 / 31.84 GiB` NVML (`15.5%`) |
| **NVIDIA L40S · 48 GB** | `768 aa` | **`960 aa`** *(+25%)* | `960 aa`: `21.60 → 18.62 s` (**`1.16×`**), `34.30 → 27.91 GiB` (**`−6.39 GiB`**) | `30.54 / 34.89 GiB` JAX pool (`12.5%`); `896→960→896` soak `42.07 GiB` NVML |

In paired validation microbenchmarks, **NVIDIA L40S** improved **`−11.4%`**
(`192.8 → 170.7 ms` at `146 aa`), **`−16.7%`** (`1,980.2 → 1,649.4 ms` at `406 aa`), and
**`−7.8%`** (`5,359.2 → 4,940.4 ms` at `617 aa`); **RTX PRO 6000** improved **`−17.0%`**
(`146 aa`), **`−4.3%`** (`406 aa`), **`−0.9%`** (`617 aa`, unaligned), and **`−15.8%`**
(`640 aa`) — **`0.9–17.0%`** across all four tested lengths (**`4.3–17.0%`** on
8-aligned lengths).

</details>

## Live GPU capacity and cliff behavior (`v1.0.7` stock AF2 vs. `v2.3–v2.6`)

GPU memory and unchunked complex-size limits are unchanged in `v2.6.0` (verified within
`+0.33 GiB` NVML peak VRAM across all paired RTX PRO 6000 campaigns). Each complex length
below ran in an isolated fresh subprocess under `v2.3.0`'s shipping production
`--gpu-memory-cap 0.85` + `tmol` JAX memory budget (`0.739` on RTX 4090, `0.786` on L40S,
`0.819` on RTX PRO 6000), comparing stock `v1.0.7` AlphaFold2 kernels
(`v2.0.0 --no-fast-kernels`, executing the identical stock ColabDesign AF2 graph and
`subbatch_size=4` cliff above `384 aa`) directly against `v2.3.0` (`b2adc320`) on the
same physical GPU:

| Physical GPU | `v1.0.7` fast cap† (stock OOM) | `v2.3–v2.6` unchunked cap | `v2.3–v2.6` production max | Gain vs. `v1.0.7` fast cap | Same-GPU `v1.0.7` vs. `v2.3–v2.6` comparison (`JAX live peak` · `warm grad step`) |
| --- | ---: | ---: | ---: | :---: | :--- |
| **RTX A4000 · 16 GB** | `384 aa` | **`448 aa`** | **`448 aa`** *(staged)* | **`+17%`** | `448 aa` staged calibration: `7.50 GiB` isolated / `9.48 GiB` full-process (`0` OOMs) |
| **RTX 4090 · 24 GB** | `384 aa` (`OOM @ 617`) | **`640 aa`** | **`640 aa`** (`OOM @ 768`) | **`+67%`** | `512 aa`: `16.62 → 9.39 GiB` (**`−43%`**), `9.80 → 3.76 s` (**`2.61×`**); `640 aa`: `13.59 GiB`, `6.16 s` (unchunked) |
| **NVIDIA L40S · 48 GB** | `384 aa` (`OOM @ 768`) | **`960 aa`** | **`1,024 aa`** (`OOM @ 1,152`) | **`2.67×`** | `617 aa`: `25.71 → 12.67 GiB` (**`−51%`**), `20.69 → 7.36 s` (**`2.81×`**); `960 aa`: `28.36 GiB`, `18.99 s`; `1,024 aa` (`sb=128`): `30.15 GiB`, `25.30 s` |
| **RTX PRO 6000 · 96 GB** | `384 aa` (`sb=4 @ 385–768`) | **`1,280 aa`** | **`1,280 aa`** *(highest tested)* | **`3.33×`** | `768 aa`: `43.37 → 18.07 GiB` (**`−58%`**), `17.58 → 4.50 s` (**`3.91×`**); `1,280 aa` (unchunked): `46.95 GiB`, `14.81 s` |

<details>
<summary>Archived Epoch-1 reference curves (stock vs. v2.0.0 vs. v2.1.0, 146–1,280 residues)</summary>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_capacity_reference_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_capacity_reference_light.svg" />
  <img src="figures/freebindcraft_capacity_reference_light.svg" width="100%" alt="Archived Epoch-1 physical GPU capacity ladders across RTX 4090, L40, and RTX PRO 6000 from 146 to 1,280 residues comparing stock kernels, v2.0.0, and v2.1.0." />
</picture>

</details>

<a id="runtime--flagship-cuda-mps-gains-in-v220"></a>
<details>
<summary>Previous release: Runtime & flagship CUDA MPS gains in v2.2.0</summary>

Paired same-GPU qualification across **RTX PRO 6000 Server (`sm_120`, 188 SMs, 96 GB)**
and **NVIDIA H200 SXM (`sm_90`, 132 SMs, 141 GB)** on locked CUDA 12 / JAX `0.11.2`
(`30/30` paired cells `ok=True`, `0` silent OpenMM fallbacks, `0/1,110` relax-fallback
errors):

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_v22_optimizations_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_v22_optimizations_light.svg" />
  <img src="figures/freebindcraft_v22_optimizations_light.svg" width="100%" alt="FreeBindCraft v2.2.0 engineering breakdown across RTX PRO 6000 and H200: v2.0.0 to v2.2.0 stage breakdown with background tmol lane, paired 2-SKU 5-regime speedups for default tmol and opt-in omm-cuda trajectory relaxation, and flagship CUDA MPS auto-packing gains." />
</picture>

### Paired 2-SKU single-worker speedups (`5b4d2055 → 6ea94442`, `k=1`)

| Regime | RTX PRO 6000 default `tmol` (wall / warm) | RTX PRO 6000 opt-in `omm-cuda` traj (wall / warm) | H200 SXM default `tmol` (wall / warm) | H200 SXM opt-in `omm-cuda` traj (wall / warm) |
| --- | :---: | :---: | :---: | :---: |
| **Ubiquitin, traj-cache** (`3×10`) | **`1.24×`** / **`1.28×`** (`352.7 → 285.3 s`) | **`1.27×`** / **`1.32×`** (`277.8 s`) | **`1.21×`** / **`1.29×`** (`403.7 → 332.9 s`) | **`1.26×`** / **`1.32×`** (`319.9 s`) |
| **Ubiquitin, empty cache** (`3×10`) | **`1.17×`** / **`1.22×`** (`362.8 → 309.5 s`) | **`1.24×`** / **`1.28×`** (`293.0 s`) | **`1.14×`** / **`1.20×`** (`420.0 → 367.2 s`) | **`1.21×`** / **`1.24×`** (`347.0 s`) |
| **Ubiquitin, fresh process** (`1×10`) | **`1.10×`** (`102.3 → 93.2 s`) | **`1.23×`** (`83.1 s`) | **`1.16×`** (`132.6 → 114.3 s`) | **`1.27×`** (`104.2 s`) |
| **CA2 Medium** (`2×4`, `406 aa`) | **`1.10×`** / **`1.11×`** (`552.6 → 504.7 s`) | **`1.13×`** / **`1.12×`** (`488.8 s`) | **`1.14×`** / **`1.17×`** (`532.8 → 466.8 s`) | **`1.18×`** / **`1.18×`** (`451.0 s`) |
| **PD-L1, variable length** (`4×2`) | **`1.07×`** / **`1.07×`** (`600.7 → 559.9 s`) | **`1.12×`** / **`1.08×`** (`538.0 s`) | **`1.09×`** / **`1.09×`** (`644.9 → 592.3 s`) | **`1.19×`** / **`1.17×`** (`543.1 s`) |

- **Key single-worker attribution:** `PD-L1` aggregate complex model-1 validation (`af2_complex_m1_s`) fell
  `47.04 → 2.74 s` (**`17.1×`**) on RTX PRO 6000 and `53.31 → 2.47 s` (**`21.5×`**) on
  H200 via background compilation + `val_scan`; `ubq_fixed_prewarmed` achieved **`24/24`
  (100%)** XLA cache hits (`0` misses) vs. `133/134` in `v2.1.0`; and a 20-trajectory
  multi-length soak (`65–115 aa`) plateaued at **`3.74 GiB` live / `4.93 GiB` peak** JAX
  memory (`0` OOMs).
- **Opt-in `omm-cuda` concordance (70 complexes on H200):** `omm-cuda` runs **`26.7×`**
  faster than `tmol` FastRelax (`117.1 ms` vs. `3,130.8 ms`) with **`70/70` (100%)**
  exact `relaxed_clashes == 0` agreement (safe for `--trajectory-relax-backend omm-cuda`),
  but introduces a `+49.0 REU` Rosetta `beta_nov16` `interface_dG` shift, so full MPNN
  `--relax-backend omm-cuda` remains strictly opt-in.

### Flagship CUDA MPS auto-packing recalibration (`≥ 70 GiB`, `cc ≥ 9.0`, `≥ 120` SMs)

Promotion hurdles for `--workers-per-gpu auto`: `≥ +15%` net steady throughput for
`k=1 → k=2`, `≥ +10%` marginal over `k=2` for `k=2 → k=3`, `≤ 1.75×` per-trajectory
latency slowdown, `0` OOMs, and `0` unchunking-cliff regressions across both flagship SKUs.

| Workload (`default tmol`) | `k` & Mode | RTX PRO 6000 steady gain (lat ratio) | H200 SXM steady gain (lat ratio) | `v2.2.0` `--workers-per-gpu auto` policy |
| --- | --- | :---: | :---: | :--- |
| **Ubiquitin** (`146 aa`) | `k=2` (no MPS) | `+39.7%` (`1.43×`) | `+26.4%` (`1.58×`) | Unchanged (`auto k=2` for `N ≤ 160`) |
| **Ubiquitin** (`146 aa`) | `k=2` (CUDA MPS) | **`+54.3%`** (`1.29×`) | **`+70.9%`** (`1.16×`) | Passes hurdles |
| **Ubiquitin** (`146 aa`) | **`k=3` (CUDA MPS)** | **`+76.9%`** (`+14.7%` marg. · `1.65×`) | **`+112.2%`** (`+24.2%` marg. · `1.39×`) | **Promoted (`auto k=3` with verified MPS)** |
| **PD-L1** (`220 aa`) | **`k=2` (CUDA MPS)** | **`+44.5%`** (`1.38×`) | **`+55.6%`** (`1.28×`) | **Promoted (`auto k=2` with verified MPS)** |
| **CA2** (`406 aa`, control) | `k=2` (no MPS) | **`−2.1%`** (`2.04×`, `95.4%` util) | — | Confirmed **`k=1`** (SM/L2 saturated) |

- **Opt-in `omm-cuda` MPS note:** Post-fix H200 re-bracketing of `--trajectory-relax-backend
  omm-cuda` under CUDA MPS also measured `+66.1%` / `+112.8%` (`+28.1%` marg.) on Ubiquitin
  and `+52.8%` on PD-L1 (`1.19–1.40×` latency, `0` OOMs/cliff/FOLD FOREST), but `v2.2.0`
  conservatively restricts automatic MPS uplift to default `tmol`; users running `omm-cuda`
  under MPS can request explicit `--workers-per-gpu 2` or `3`. See
  [NVIDIA CUDA MPS setup](../docs/platforms.md#nvidia-cuda-mps).

</details>

<details>
<summary>Previous release: Runtime changes in v2.1.0 (v2.0.0 → v2.1.0)</summary>

Isolating the `v2.0.0 → v2.1.0` changes on RTX PRO 6000 (`cuda12-jax0.11.2-cueq0.14.0-tmol1.0.0-e1`):

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_v21_optimizations_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_v21_optimizations_light.svg" />
  <img src="figures/freebindcraft_v21_optimizations_light.svg" width="100%" alt="FreeBindCraft v2.1.0 vs v2.0.0 stage breakdown with background tmol lane, simulated 16 and 24 GB cliff campaigns, persistent XLA disk cache hits, and 20-sequence Bridge replay times." />
</picture>

| Optimization area | Workload (RTX PRO 6000) | `v2.0.0` | `v2.1.0` | Observed delta |
| --- | --- | ---: | ---: | --- |
| **Async `tmol` & scoring overlap** | Ubiquitin traj-cache (`3×10`) | `402.4 s` wall (`AF2 144.6 s`, `MPNN 214.4 s`) | **`356.2 s`** wall (`AF2 135.5 s`, `MPNN 179.9 s`) | **`−46.2 s` (`−11.5%`)** · `83.2 s` relax + `14.0 s` score in background lane |
| **Simulated VRAM-capped cliffs** | `16 GB` cap (`385 aa`, `15.3 GiB` peak) / `24 GB` cap (`513 aa`, `23.0 GiB` peak) | `846.1 s` / `1,319.3 s` (`sb=4`) | **`330.8 s`** / **`512.9 s`** (Flash-chunked) | **`2.56×`** / **`2.57×`** end-to-end campaign speedup |
| **Fresh-process XLA disk cache** | Ubiquitin fresh process (`1×10`) | `4 / 135` hits (`1` miss) · `114.8 s` TTFD | **`133 / 134`** hits (`1` miss) · **`102.2 s`** TTFD | **`−11.0%`** fresh-process TTFD |
| **20-sequence Bridge replays** | UBQ passing / reject-heavy · CA2 passing / reject-heavy | `110.6 / 20.2 s` · `231.1 / 53.2 s` | **`92.2 / 17.5 s`** · **`190.4 / 47.3 s`** | **`−16.6% / −13.3%`** (UBQ) · **`−17.6% / −10.9%`** (CA2) |

</details>

## Apple Silicon performance (`MetalJAX 0.11.9+fbc5`)

Measured on a 128 GiB Apple M5 Max (`metal-jax0.11.2-metaljax0.11.9fbc5-tmol1.0.0-e2`,
`0` swap pageouts and `0` governor stalls across every recorded run). Both `v2.0.0` and
`v2.1.0` release code ran on `MetalJAX 0.11.9+fbc5` to isolate `v2.1.0` memory/capacity
improvements; the right panel isolates Metal 4 NAX kernels on the exact `v2.1.0` commit
against `--no-fast-kernels`. On M1–M4 Macs without Metal 4 NAX hardware, portable
`simdgroup_matrix` Flash Attention is available as an experimental opt-in
(`FREEBINDCRAFT_METAL_SIMDGROUP_FLASH=1`; see [platform setup](../docs/platforms.md)).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/freebindcraft_apple_silicon_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="figures/freebindcraft_apple_silicon_light.svg" />
  <img src="figures/freebindcraft_apple_silicon_light.svg" width="100%" alt="Apple M5 Max MetalJAX 0.11.9+fbc5 benchmarks: 42% lower tmol batch footprint, 617-residue unchunked capacity unlock with zero pageouts, and 2.16 to 2.76x matched-SHA Metal 4 NAX gradient step speedups." />
</picture>

| Apple M5 Max (`128 GiB`, `fbc5`) metric | `v2.0.0` (`fbc5`) | `v2.1.0 --no-fast-kernels` | `v2.1.0` (`fbc5`) | Highlight |
| --- | ---: | ---: | ---: | --- |
| **`tmol` 1/4/20-pose batch `ri_phys`** | `8.25 GiB` | `5.60 GiB` | **`4.79 GiB`** | **`−42%`** vs. `v2.0.0` (`0` pageouts) |
| **Unchunked capacity (`N = 617 aa`)** | Guard refused (`max 513 aa`) | Guard refused (`max 385 aa`) | **`13.23 s/step · 26.02 GiB`** | **Unlocked** (`0` pageouts; `768 aa` guarded under desktop load) |
| **AF2 grad step: UBQ 146 / PD-L1 218 / CA2 406** | `0.60 / 1.16 / 4.73 s` | `1.25 / 2.90 / 12.65 s` | **`0.58 / 1.16 / 4.59 s`** | **`2.16× / 2.50× / 2.76×`** vs. same-build stock (`CA2 ri_phys −34%`: `28.2 → 18.6 GiB`) |
| **`tmol` warm campaigns (UBQ / PD-L1 / CA2)** | — | `11.33 /hr` (UBQ) | **`16.21 / 13.32 / 3.97 /hr`** | **`1.43×`** same-build UBQ warm (`16.26 /hr` cold-cache warm; `0` pageouts) |

## Cross-hardware and 3-backend reference matrix (archived Dec 2026)

**Protocol difference vs. Epoch 1 above:** The five-device × three-backend matrix below
(revision `f7caa8c8`, Dec 2026) executed a **1-MPNN fixed-replay diagnostic** (`3`
relaxations per attempt, `XLA_PYTHON_CLIENT_PREALLOCATE=false`) to compare `tmol`,
OpenMM, and PyRosetta across **RTX PRO 6000, H100 PCIe, A100 PCIe, L40, and M5 Max**.
Because each attempt replays one MPNN sequence rather than live 2–10-sequence campaigns
(`5–21` relaxations/attempt in the Epoch-1 tables above), per-trajectory times here are
shorter and should not be mixed directly with the Epoch-1 campaign rates.

Each NVIDIA entry runs a single-worker four-attempt campaign (`--trajectory-cache` off,
private empty XLA/CUDA caches before attempt 1, default persistent XLA disk cache and
persistent `tmol` worker warm across attempts 2–4, `BINDCRAFT_STRICT_BACKEND=1`).
Ubiquitin contains `76 + 70 = 146` residues and carbonic anhydrase II (CA2) contains
`256 + 150 = 406` residues. Each NVIDIA cell lists the **steady-state median in seconds**
across attempts 2–4 (`n=3`), followed in parentheses by the **empty-cache first-trajectory
launch-to-completion time** (attempt 1).

![Workflow time by hardware and backend (Dec 2026 archived 1-MPNN fixed-work protocol)](figures/timing-3mode-overview.png)

| System | Ubq `tmol` (s) | Ubq OpenMM (s) | Ubq PyRosetta (s) | CA2 `tmol` (s) | CA2 OpenMM (s) | CA2 PyRosetta (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| RTX PRO 6000 Server | 46.9 (139.1) | 71.2 (159.4) | 69.4 (156.6) | 211.7 (306.7) | 232.3 (325.1) | 348.0 (447.6) |
| H100 PCIe | 63.2 (152.1) | 75.2 (157.0) | 99.0 (181.4) | 274.4 (366.4) | 288.4 (375.2) | 495.8 (583.0) |
| A100 PCIe | 73.2 (161.6) | 86.0 (169.1) | 108.8 (191.4) | 344.1 (432.7) | 360.1 (446.7) | 556.8 (661.6) |
| L40 | 68.3 (194.5) | 81.9 (199.9) | 113.3 (233.3) | 406.6 (545.0) | 421.8 (551.6) | 663.3 (820.0) |
| Apple M5 Max* | 122.1 | 132.5 | 123.2 | 829.1 | 830.3 | 869.8 |

*\*Apple M5 Max (`metaljax 0.11.9+fbc4`, 128 GB unified): archived Dec 2026 medians across `n=3` independent fresh processes (including startup).*

[Download steady-state and cold-start CSV](figures/steady_state_medians.csv) · [Reproduce the archived timing and optimization figures from tracked CSVs](../scripts/plot_benchmark_figures.py)

## Optimization attribution and memory reduction

In the archived Dec 2026 four-GPU study, all arms ran back-to-back on the exact same
physical GPU, host CPU, and driver: pre-optimization `9af62280`, `f7caa8c8 --no-fast-kernels`
with persistent XLA disk cache warm (`Warm stock`), a CA2 fixed-chunking control
(`FREEBINDCRAFT_CUDA_UNCHUNKED_PREP=0`, holding `subbatch_size=4`), and shipping `f7caa8c8`
(`v2.0.0` baseline). Apple M5 Max compares archived `n=3` independent fresh runs on the
same Mac (`fbc3` commit `74462806` vs. `fbc4`).

Memory columns report median per-attempt peak **NVML device VRAM** on NVIDIA
(`XLA_PYTHON_CLIENT_PREALLOCATE=false`) and archived median peak **process physical
footprint** on Apple M5 Max (`0` swap pageouts).

| Target | System (backend) | Baseline (s) | Warm stock (s) | Chunked fast (s) | `f7caa8c8` / `fbc4` (s) | Total speedup | Fast path | Peak memory (GiB, Δ%) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ubiquitin | RTX PRO 6000 Server (`tmol`) | 144.7 | 63.4 | — | 46.9 | 3.09× | 1.35× | 5.71 → 5.71 (+0.1%) |
| Ubiquitin | H100 PCIe (`tmol`) | 148.5 | 79.4 | — | 63.2 | 2.35× | 1.26× | 5.83 → 5.83 (0.0%) |
| Ubiquitin | A100 PCIe (`tmol`) | 174.9 | 97.6 | — | 73.2 | 2.39× | 1.33× | 5.31 → 5.31 (0.0%) |
| Ubiquitin | L40 (`tmol`) | 198.1 | 88.3 | — | 68.3 | 2.90× | 1.29× | 5.32 → 5.32 (0.0%) |
| Ubiquitin | Apple M5 Max (`openmm`) | 259.2 | — | — | 132.5 | 1.96× | — | 7.89 → 5.42 (−31.3%) |
| Ubiquitin | Apple M5 Max (`pyrosetta`) | 247.5 | — | — | 123.2 | 2.01× | — | 8.09 → 5.55 (−31.3%) |
| CA2 | RTX PRO 6000 Server (`tmol`) | 909.6 | 816.8 | 703.4 (1.16×) | 211.7 | 4.30× | 3.86× | 25.87 → 13.85 (−46.5%) |
| CA2 | H100 PCIe (`tmol`) | 1107.5 | 1026.2 | 950.0 (1.08×) | 274.4 | 4.04× | 3.74× | 17.94 → 13.92 (−22.4%) |
| CA2 | A100 PCIe (`tmol`) | 1396.0 | 1309.8 | 1193.4 (1.10×) | 344.1 | 4.06× | 3.81× | 25.46 → 13.44 (−47.2%) |
| CA2 | L40 (`tmol`) | 1209.0 | 1094.1 | 979.4 (1.12×) | 406.6 | 2.97× | 2.69× | 26.16 → 14.14 (−45.9%) |
| CA2 | Apple M5 Max (`openmm`) | 1985.3 | — | — | 830.3 | 2.39× | — | 29.00 → 19.22 (−33.7%) |
| CA2 | Apple M5 Max (`pyrosetta`) | 2001.2 | — | — | 869.8 | 2.30× | — | 29.19 → 19.42 (−33.5%) |

[Download optimization attribution CSV](figures/optimization_medians.csv) · [Archived `v2.0.0` optimization overview figure](figures/optimization-speedup-overview.png)

## Packing workers on one GPU

On L40, two Ubiquitin workers increased campaign throughput by 26% with `tmol` (`67.4 → 85.1 /hr`, median trajectory `48 → 80 s`) and 84% with PyRosetta (`29.0 → 53.3 /hr`).
On M5 Max, the same comparison gained 36% and 40%, respectively. For CA2 `tmol` on both systems,
a second worker nearly doubled individual trajectory latency with little change in completed trajectories per hour.

![Worker throughput and individual trajectory latency](figures/multi-worker-throughput-scaling.png)

## PDL1 miniprotein campaign

Both workflows used the bundled PDL1 target, default multimer schedule and default filters on one B200-class GPU.
Accepted-design counts, mean `Average_i_pTM` and Rosetta rescoring derive from the bundled artifacts below; trajectory counts and wall times are previously reported campaign figures.

| Metric | Traditional BindCraft (PyRosetta) | FreeBindCraft (OpenMM/FASPR) |
| --- | ---: | ---: |
| Accepted designs | 101 | 101 |
| Trajectories needed | 144 | 91 |
| End-to-end runtime (B200) | 33.19 h | 12.25 h |
| Mean `Average_i_pTM` | 0.785 | 0.792 |

After PyRosetta FastRelax and rescoring, 58 of the 101 OpenMM designs passed all Rosetta filters.
Of the remaining 43, 29 failed H-bond-network thresholds, 10 failed only surface hydrophobicity,
two failed only shape complementarity and two failed only the interface methionine filter.

| Campaign artifact | PyRosetta | OpenMM/FASPR |
| --- | --- | --- |
| Final statistics | [CSV](pdl1_miniprotein/pdl1_final_design_stats_pyrosetta.csv) | [CSV](pdl1_miniprotein/pdl1_final_design_stats_freebindcraft.csv) |
| Accepted structures | [PDB archive](pdl1_miniprotein/PDL1-pyrosetta.zip) | [PDB archive](pdl1_miniprotein/PDL1-freebindcraft.zip) |
| Rosetta follow-up | — | [Rescoring workbook](pdl1_miniprotein/freebindcraft_rosetta_rescore-relax.xlsx) |

## Paired scoring

In a previously reported `v1.0.9` paired check on five identical relaxed PDL1 complexes, `tmol` matched PyRosetta's interface residue
and H-bond counts in all five. Buried unsatisfied H-bond counts differed by one on two structures.
Absolute dG differences ranged from 0.12 to 3.66 REU.
Surface hydrophobicity uses exposed area in `tmol` and OpenMM, and surface residue counts in PyRosetta.

The archived record includes the same-host hardware provenance and fixed-chunking design/VRAM breakdowns,
historical cold-only (`JAX_ENABLE_COMPILATION_CACHE=false`) baselines, same-wheel controls,
Track A synchronized design scaling and Stage B2 validation batching results.
[Read the benchmark record](provenance/benchmark-record.md).
