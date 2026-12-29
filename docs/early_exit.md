# Empirical trajectory early exit

In a typical BindCraft campaign, most trajectories fail to fold into a high-confidence binder or fail downstream ProteinMPNN validation and interface filtering. Empirical early exit (`--early-exit`) detects trajectories with near-zero probability of producing an accepted design and stops them early so GPU time goes immediately to fresh starting seeds.

FreeBindCraft runs with **`--early-exit safe`** by default. Use **`--early-exit balanced`** for more aggressive 5-gate pruning, **`--early-exit shadow`** to log what `safe` and `balanced` would have stopped without terminating any trajectory, or **`--early-exit off`** to disable empirical early exit while retaining BindCraft's stock rejection checks.

## Quick mode guide

| Mode | Checkpoints | Trajectories stopped (4-stage / peptide) | Productive trajectories kept | Best campaign `i_pTM` kept | Projected productive trajs / GPU-hr | Elite (`i_pTM ≥ 0.80`) hits / GPU-hr |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `off` | None (stock BindCraft) | `18.3%` / `0.0%` *(stock step-50 only)* | `100%` / `100%` | `507 / 507` (`100%`) | baseline | baseline |
| `shadow` | Evaluates all gates, never stops | `0%` additional (read-only log) | `100%` / `100%` | `507 / 507` (`100%`) | baseline | baseline |
| **`safe`** *(default)* | Step 75 (protects β-sheet flagged 4-stage trajectories) | **`30.0%`** / **`39.9%`** *(+11.8 / +39.9 pp above stock)* | **`99.17%`** / **`99.58%`** | **`507 / 507` (`100%`)** | **`+5.2%`** / **`+24.7%`** | **`+6.0%`** / **`+24.7%`** |
| **`balanced`** | Steps 35, 50, 75, 90, and before MPNN | **`40.2%`** / **`45.9%`** *(+21.9 / +45.9 pp above stock)* | **`96.47%`** / **`97.46%`** | **`495 / 507` (`97.6%`)** *(457/469 4S; 38/38 pep)* | **`+12.5%`** / **`+43.4%`** | **`+14.6%`** / **`+41.8%`** |

*Table values come from strict 5-fold held-out cross-validation across 149,995 historical filtered trajectories (640 evaluated campaigns with ≥ 50 trajectories; 507 productive campaigns: 469 miniprotein and 38 peptide). Stop rates list total early exits across all trajectories including stock BindCraft's built-in step-50 pLDDT check (`18.3%` on 4-stage miniproteins; `0%` on 3-stage peptides).*

> **Multi-platform & batched-design notes:**
> - **Apple Silicon `T=4` batched design (`MetalJAX`):** Early exit evaluates each lane independently against its own step features (`early_exit_shadow.jsonl` logs every lane cleanly), and early-stopped lanes mask out downstream MPNN/relaxation work without disturbing sibling lanes in the same batch.
> - **Projection scope across CUDA, Cloud TPU, and Apple Silicon:** Because the projected GPU-hour throughput gains (`+5.2–24.7%` `safe`, `+12.5–43.4%` `balanced`) were calibrated on historical CUDA design-vs-MPNN time ratios, actual wall-time savings on Cloud TPU (async CPU `tmol`) and Apple Silicon (`T=4` batched design) scale with each device's ratio of AF2 design time to downstream validation/relaxation time.
> - **`peptide_3stage_multimer_mpnn*`:** Kept in `bypass` pending dedicated low-hit-rate calibration.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../performance_data/figures/freebindcraft_v27_early_exit_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="../performance_data/figures/freebindcraft_v27_early_exit_light.svg" />
  <img src="../performance_data/figures/freebindcraft_v27_early_exit_light.svg" width="100%" alt="Empirical trajectory early-exit summary: Panel A shows strict 5-fold held-out cross-validation across 149,995 trajectories (507 productive campaigns), where safe keeps 99.2% of miniprotein and 99.6% of peptide productive trajectories with 0/507 wiped and 100% of campaign #1 hits for +5.2% and +24.7% projected throughput (+6.0% elite i_pTM >= 0.80 hits on miniproteins), while balanced keeps 96.5% and 97.5% for +12.5% and +43.4% projected throughput. Panel B summarizes prospective validation across 298 five-target live shadow trajectories (25/25 safe, 24/25 balanced) and the 3,264-trajectory Wave 1 ten-target sweep." />
</picture>

## Why early exit works

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../performance_data/figures/early_exit_funnel_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="../performance_data/figures/early_exit_funnel_light.svg" />
  <img src="../performance_data/figures/early_exit_funnel_light.svg" width="100%" alt="Breakdown of 22,966 logged BindCraft design and validation GPU-hours across 164,789 filtered trajectories (1,307 campaigns): only 16.5% of 4-stage miniprotein GPU-hours and 5.8% of 3-stage peptide GPU-hours go to trajectories that produce an accepted binder, while 52.2% of peptide GPU-hours are spent on trajectories that fail after the design phase." />
</picture>

Across **1,307** historical filtered BindCraft campaigns (**164,789 trajectories**, **22,966 logged GPU hours** of design and validation), only **16.5%** of 4-stage miniprotein time (`3,515 / 21,244` hours) and **5.8%** of 3-stage peptide time (`99 / 1,722` hours) went to trajectories that produced at least one accepted design.

- **Miniprotein campaigns (4-stage):** `18.3%` of trajectories exited at stock BindCraft's built-in step-50 pLDDT check, `25.6%` completed design but failed trajectory clash/confidence gates, `38.6%` reached MPNN with zero passing sequences, and `8.9%` failed downstream filters. Only `8.7%` of trajectories yielded an accepted binder.
- **Peptide campaigns (3-stage):** Stock 3-stage peptide protocols have no built-in mid-trajectory exit. `61.8%` of trajectories failed late design gates (consuming `52.2%` of total GPU hours), `31.0%` produced zero passing MPNN sequences (`32.1%` of GPU hours), and `4.1%` failed downstream filters. Only `3.0%` of trajectories yielded an accepted peptide.

Even when a struggling trajectory does manage to pass acceptance filters, its accepted designs are typically weak compared to other hits from the same campaign.

## How the models and thresholds were derived

### Historical dataset

To avoid small-campaign noise and filterless benchmark artifacts, model fitting and threshold calibration used **149,995 trajectories** from **640 filtered campaigns** that ran at least 50 trajectories with active acceptance filters:

- **4-stage miniproteins:** `126,148` trajectories across `574` campaigns (`469` hit-producing campaigns; `11,191` productive trajectories; `19,388` accepted designs).
- **3-stage peptides:** `23,847` trajectories across `66` campaigns (`38` hit-producing campaigns; `708` productive trajectories; `1,213` accepted designs).

Campaigns with disabled filters (`no_filters.json`) were excluded from training and evaluation.

### Features (strictly causal, zero runtime ML dependencies)

At each mid-trajectory checkpoint (steps 35, 50, 75, and 90), the model evaluates **8 AlphaFold2 scalars** already logged during gradient design (quantized to 2 decimal places to match logged trajectory history):

1. `cum_max_plddt` — best binder pLDDT reached up to the checkpoint
2. `cum_max_i_ptm` — best interface pTM (`i_pTM`) reached up to the checkpoint
3. `cum_min_i_pae` — lowest (best) interface pAE (`i_pAE`) reached up to the checkpoint
4. `r5_med_plddt` — 5-step rolling median pLDDT
5. `r5_med_i_ptm` — 5-step rolling median `i_pTM`
6. `r5_med_i_pae` — 5-step rolling median `i_pAE`
7. `r5_med_i_con` — 5-step rolling median interface contact loss
8. `r5_med_loss` — 5-step rolling median total design loss

At the `pre_mpnn` checkpoint (used only in `balanced` and `shadow`), the model uses **3 strictly causal pre-relax AlphaFold2 trajectory scalars** (`traj_plddt`, `traj_i_ptm`, `traj_i_pae`). Post-relaxation interface metrics are intentionally excluded so the check fires cleanly before MPNN validation without information leakage.

Separate logistic regression models were fit for 4-stage miniproteins and 3-stage peptides. At runtime, feature scaling and probability cutoffs are algebraically folded into a single linear dot product (`w · x < z_cut`) in `functions/early_exit.py`—adding zero runtime ML library dependencies (`sklearn`, `scipy`, and `numpy` are not required) and matching the reference `LogisticRegression` decisions on `149,995 / 149,995` historical trajectories (`0` mismatches).

### Held-out validation and marginal-return cutoff rule

All performance figures come from **strict 5-fold cross-validation grouped by campaign submitter**, so no user's campaign series appeared in both training and validation within a fold (though distinct submitters can target similar proteins). Feature scalers, imputation medians, logistic weights, remaining-compute estimates $\bar{T}_{\text{rem}}(t)$, and baseline hit rates $\lambda_0$ were all fit strictly inside each training fold.

Rather than choosing arbitrary per-step probability thresholds by hand, cutoffs follow a single **marginal-return stopping rule**: a trajectory is stopped at checkpoint $t$ when its predicted probability $p(t)$ of yielding at least one accepted design drops below a fixed fraction $\gamma$ of the expected hits achievable by restarting fresh with the remaining compute:

$$p_{\text{cut}}(t) = \gamma \cdot \lambda_0 \cdot \bar{T}_{\text{rem}}(t)$$

- **4-stage miniproteins:** $\gamma = 0.28$ (`standard` tier) and $\gamma = 0.13$ (`step_down` tier).
- **3-stage peptides:** $\gamma = 0.13$ (`standard` tier) and $\gamma = 0.07$ (`step_down` tier).

Because $\bar{T}_{\text{rem}}(t)$ shrinks as a trajectory nears completion, early checkpoints require a slightly higher probability floor than late checkpoints—preventing premature exits on nearly finished trajectories while cutting hopeless ones early.

### Why `safe` is the default and when to use `balanced`

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../performance_data/figures/early_exit_sweet_spot_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="../performance_data/figures/early_exit_sweet_spot_light.svg" />
  <img src="../performance_data/figures/early_exit_sweet_spot_light.svg" width="100%" alt="5-fold cross-validated threshold calibration curves comparing total early-exit stop rate against projected throughput gain for productive trajectories, elite i_pTM >= 0.80 hits, and fixed-budget accepted designs on 4-stage miniproteins (126,148 trajectories) and 3-stage peptides (23,847 trajectories), marking the shipping safe and balanced operating points." />
</picture>

**`safe` (default)** evaluates only the single **Step-75** checkpoint (sitting naturally on the existing `50 + 25` stage boundary in 4-stage design and the 75-step boundary in 3-stage peptide design) and explicitly **protects 4-stage trajectories flagged by BindCraft's built-in Step-50 β-sheet detector**:

- **Zero campaign wipeouts (`0 / 507`):** Every single productive campaign in the historical replay kept accepted binders.
- **100% best campaign `i_pTM` retention (`507 / 507`):** Every productive campaign retained its best accepted `i_pTM` score (tie-aware) across both miniproteins (`469 / 469`) and peptides (`38 / 38`).
- **99.85% β-sheet recall:** Protecting Step-50 β-flagged trajectories preserves slow-folding β-sheet binders that often dip mid-trajectory before snapping into place.
- **Low hit loss:** Only `93 / 11,191` (`0.83%`) miniprotein and `3 / 708` (`0.42%`) peptide productive trajectories were stopped—stopping **30.0%** (miniprotein) and **39.9%** (peptide) of all trajectories for a projected **`+5.2%`** (95% CI `4.3–6.1%`) and **`+24.7%`** (95% CI `13.4–38.6%`) more productive trajectories per GPU-hour.

**`balanced` (opt-in)** activates all five checkpoints (**steps 35, 50, 75, 90, and pre-MPNN**) for larger throughput gains:

- Stops **40.2%** of miniprotein trajectories and **45.9%** of peptide trajectories, projecting **`+12.5%`** (95% CI `9.8–15.1%`) more productive miniprotein trajectories and **`+43.4%`** (95% CI `22.0–71.8%`) more productive peptide trajectories per GPU-hour (**`+7.3%`** and **`+13.5%`** more accepted designs under a fixed compute budget; under a fixed attempt count without reinvesting saved GPU time, `637 / 19,388` miniprotein and `26 / 1,213` peptide designs are pruned).
- Retains **96.47%** (`10,796 / 11,191`) of miniprotein and **97.46%** (`690 / 708`) of peptide productive trajectories, preserving the best campaign `i_pTM` score in **`457 / 469` (`97.4%`)** miniprotein campaigns (`367 / 373` = `98.4%` in campaigns with ≥ 5 hits) and **`38 / 38` (`100%`)** peptide campaigns.
- Trade-off: `2 / 469` (`0.43%`) miniprotein productive campaigns were wiped (`0 / 38` peptide campaigns), both involving β-rich binders stopped at Step 35 before the Step-50 β-sheet flag exists, and β-sheet recall on 4-stage runs drops to `88.16%`. Use `safe` when exploring β-sheet-prone or very low-hit-rate targets where losing any individual trajectory is costly; use `balanced` for high-throughput screening and peptide campaigns.

### Pruned trajectories score lower and elite (`i_pTM ≥ 0.80`) hit rates rise

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../performance_data/figures/early_exit_quality_safety_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="../performance_data/figures/early_exit_quality_safety_light.svg" />
  <img src="../performance_data/figures/early_exit_quality_safety_light.svg" width="100%" alt="Within-campaign paired AF2 i_pTM differences (pruned minus kept with cluster-bootstrap 95% confidence intervals) showing pruned miniprotein trajectories score 0.060 lower in safe and 0.032 lower in balanced while peptide differences cross zero, alongside the 4-stage safety sweep across all 469 productive campaigns for campaign #1 retention, beta-sheet recall, and campaign wipeout rate." />
</picture>

Within the same miniprotein campaign, trajectories that early exit would have stopped—yet eventually slipped past filters—consistently scored lower on their best accepted `Average_i_pTM` than kept productive trajectories from the exact same campaign. On miniproteins, reinvesting saved GPU time therefore lifts the rate of **elite (`i_pTM ≥ 0.80`) hits per GPU-hour** even faster than overall hit throughput (**`+6.0%`** vs. `+5.2%` in `safe`; **`+14.6%`** vs. `+12.5%` in `balanced`). On peptides, the projected elite-hit throughput gains (**`+24.7%`** in `safe`, **`+41.8%`** in `balanced`) come from **reinvesting saved GPU time into more fresh seeds** rather than quality enrichment, because very few productive peptide trajectories are pruned (`3` in `safe`, `18` in `balanced`):

| Mode | Historical miniprotein pruned vs. kept paired `i_pTM` gap | Campaigns where kept > pruned | Pruned productive trajs with best `i_pTM ≥ 0.80` | Kept productive trajs with best `i_pTM ≥ 0.80` | Elite (`i_pTM ≥ 0.80`) hits / GPU-hr |
| --- | ---: | ---: | ---: | ---: | ---: |
| **`safe`** *(default)* | **`−0.060`** (95% CI `−0.075` to `−0.045`) | `57 / 71` (`80.3%`) | `7.5%` | `52.8%` | **`+6.0%`** *(pep: `+24.7%`)* |
| **`balanced`** | **`−0.032`** (95% CI `−0.041` to `−0.023`) | `120 / 175` (`68.6%`) | `25.8%` | `53.4%` | **`+14.6%`** *(pep: `+41.8%`)* |

Because only `0.8–3.5%` of productive trajectories are removed, the shift in overall campaign-wide mean accepted `i_pTM` is small (`0.7819 → 0.7826` in `safe`, `0.7836` in `balanced`), while mean starting-trajectory `i_pTM` rises sharply (`0.673 → 0.708` in `safe`, `0.744` in `balanced`). On peptides, too few productive trajectories were pruned (`3` in `safe`, `18` in `balanced`; `4` / `26` designs) to establish a statistically significant quality gap (`−0.015` paired in `balanced`, 95% CI `−0.037` to `+0.001`).

## Automatic protocol guardrails

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../performance_data/figures/early_exit_guardrails_dark.svg" />
  <source media="(prefers-color-scheme: light)" srcset="../performance_data/figures/early_exit_guardrails_light.svg" />
  <img src="../performance_data/figures/early_exit_guardrails_light.svg" width="100%" alt="Horizontal bar chart comparing unguarded versus config-guarded pooled hit loss under 5-gate balanced across BindCraft presets: flexible and 4-stage interface-redesign presets step down to 2.1% and 3.0% loss, while beta-sheet and peptide-MPNN presets automatically bypass early exit to 0.0% loss." />
</picture>

Different BindCraft presets follow different folding trajectories (for example, flexible targets and interface-redesign runs converge later than rigid-target helical binders). FreeBindCraft inspects your advanced and filter settings automatically and assigns one of three guardrail tiers:

| Preset / configuration | Tier applied | Behavior |
| --- | --- | --- |
| Standard `default_4stage_multimer`, `*_hardtarget`, `peptide_3stage_multimer`, `relaxed_filters` | `standard` | Uses standard $\gamma$ thresholds (`0.28` 4-stage / `0.13` peptide). |
| `*_flexible*` (`rm_template_seq_design: true`, excluding peptide interface redesign) or 4-stage `*_mpnn*` (`mpnn_fix_interface: false`) | `step_down` | Automatically uses tighter, more conservative $\gamma$ (`0.13` 4-stage / `0.07` peptide), cutting flexible-preset loss from `9.0% → 2.1%` and 4-stage MPNN loss from `8.1% → 3.0%` in historical replay. |
| `betasheet_4stage_multimer*` (`weights_helicity <= -1.0`), `peptide_3stage_multimer_mpnn*` (`3stage` + `mpnn_fix_interface: false`), `no_filters.json` / `{}` (no active filter thresholds), 4-stage `optimise_beta: false`, non-standard stage schedules (`apple_silicon_*small`), or `FREEBINDCRAFT_BENCH_BYPASS_DESIGN_GATES=1` | `bypass` | Early exit automatically disables itself and logs the explicit bypass reason so unsupported or uncalibrated protocols are never pruned. |

## Live verification across five targets and Wave 1 sweep

Before enabling `safe` by default, FreeBindCraft was verified across **298 live shadow trajectories** on five independent targets (rigid, flexible, and peptide), **510 paired live trajectories**, **five negative bypass controls** (`betasheet`, `peptide_mpnn`, `no_filters.json`, `optimise_beta=false`, and benchmark gate bypass), and a held-out 10-target **Wave 1 sweep** (`3,264` trajectories: `1,920` live shadow records plus offline trace replay on uncensored/control arms):

| Target & protocol | Tier | Attempts | Hit trajs | `safe` exits / retained / est. time saved | `balanced` exits / retained / est. time saved |
| --- | --- | ---: | ---: | --- | --- |
| PD-L1 (`4stage`, easy) | `standard` | 62 | 16 | `1.6%` / `16/16` / `0.8%` | `6.5%` / `15/16` / `3.3%` |
| TrkA (`4stage`, medium) | `standard` | 21 | 2 | `14.3%` / `2/2` / `6.3%` | `23.8%` / `2/2` / `9.8%` |
| BHRF1 (`4stage flexible`) | `step_down` | 15 | 1 | `0.0%` / `1/1` / `0.0%` | `0.0%` / `1/1` / `0.0%` |
| MDM2 (`3stage peptide`) | `standard` | 100 | 6 | `1.0%` / `6/6` / `0.3%` | `4.0%` / `6/6` / `2.0%` |
| PDZ3 (`3stage pep flexible`, hard) | `step_down` | 100 | 0 | `55.0%` / N/A / `19.0%` (`1.24×`) | `62.0%` / N/A / `28.7%` (`1.40×`) |
| **Total (5 targets)** | — | **298** | **25** | **`20.1%` / `25/25` (`100%`)** | **`25.2%` / `24/25` (`96.0%`)** |

- All negative bypass controls logged explicit reasons and triggered zero exits.
- An additional held-out 10-target Wave 1 validation sweep (`3,264` full-precision trajectories across `36` cells—`1,920` live shadow records plus offline trace replay on uncensored and control arms—yielding `406` productive trajectories and `732` accepted designs) further verified the frozen models and guardrails:
  - `peptide_3stage_multimer` (`960` trajs, `10` targets): `safe` retained `122/124` (`98.4%`, `24.1%` cut) and `balanced` retained `121/124` (`97.6%`, `30.5%` cut, `+14.3%` throughput), keeping `10/10` top campaign hits.
  - `peptide_3stage_multimer_mpnn` (`576` trajs, `6` targets; offline trace replay): although the standard tier retained **`137/137` (`100.0%`)** positive trajectories (`250/250` accepted designs, `6/6` top hits) on these higher-hit-rate (`23.8%`) benchmark targets, the three ≥ 50-trajectory historical `peptide_3stage_multimer_mpnn` campaigns included hard `~1.1%` hit-rate targets where interface redesign rescued weak trajectories (`2/20` hits lost and `1` campaign wiped under `safe`; `12/20` lost under 5-fold `balanced`). To preserve `0 / 507` historical wipeouts and `100%` `#1` retention, FreeBindCraft keeps `peptide_3stage_multimer_mpnn*` in `bypass` pending dedicated low-hit-rate calibration.
  - `peptide_3stage_multimer_flexible` (`576` trajs, `6` targets) and `default_4stage_multimer_flexible` (`384` trajs, `6` targets): live `step_down` guardrails retained `74/74` (`100%`) / `74/74` (`100%`) and `70/70` (`100%`) / `69/70` (`98.6%`) across `safe` and `balanced`, keeping `11/11` top hits.
  - `betasheet_4stage_multimer` (`768` trajs, `8` targets): unguarded `balanced` would have pruned `750/768` (`97.7%`, `733` at Step 35), confirming the `betasheet` bypass guardrail is essential.
  - Across `69` 4-stage trajectories that failed the stock Step-50 `pLDDT <= 0.65` gate and were randomly uncensored to run to completion, `0/69` (`0.0%`) produced an accepted design.
- In a 2-attempt deterministic parity check (`XLA_FLAGS=--xla_gpu_deterministic_ops=true` with `--no-fast-kernels`, `0` accepted designs), `--early-exit off` and `--early-exit shadow` produced `0.0` absolute difference across `i_pTM`, `pLDDT`, `i_pAE`, `ipSAE`, and sequences.
- In live matched-attempt execution checks (`170` attempts × 3 policies = `510` runs across PD-L1, TrkA, and MDM2), `balanced` finished a 60-attempt PD-L1 run **1.25× faster** raw (`3,745 → 3,006 s`; **1.20×** excluding initial compilation) with `32` accepted designs vs. `24` with `off` (best `i_pTM = 0.87`), while `safe` triggered `0` stops across those easy/medium attempts and MDM2 `balanced` accepted `5` vs. `16` designs despite triggering only `1` stop. Because non-deterministic CUDA runs diverged numerically at Step 2 before any empirical exit (`0/24` identical accepted PD-L1 designs between arms), those live runs verify real execution speed and stability rather than causal yield; the **298-trajectory shadow study above** is the exact matched prospective evidence.

## Auditing decisions with `--early-exit shadow`

To inspect early-exit behavior on a new target without stopping any trajectory, run with `--early-exit shadow`. FreeBindCraft writes one JSON line per trajectory to `<design_path>/early_exit_shadow.jsonl`, recording the resolved protocol tier, actual trajectory exit gate, every evaluated checkpoint's features, linear logit score, and cutoff, and whether `safe` or `balanced` would have exited at each gate.
