# Exact-length trajectory-cache timings

## Design at one repeated length

Caching had its largest effect after the first CUDA call at the same length. The M5 Max showed a smaller difference on this workload. Times below are seconds per call with the cache off and on.

| Backend | First call, off → on | Later calls, off → on | Five-call mean, off → on |
|---|---:|---:|---:|
| NVIDIA RTX 6000 Pro | 89.65 → 89.21 s (1.00×) | 89.15 → 11.96 s (7.46×) | 89.25 → 27.41 s (3.26×) |
| NVIDIA RTX 5090 | 89.18 → 88.85 s (1.00×) | 88.68 → 13.68 s (6.48×) | 88.78 → 28.72 s (3.09×) |
| NVIDIA L40S | 173.58 → 179.50 s (0.97×) | 174.32 → 24.59 s (7.09×) | 174.18 → 55.57 s (3.13×) |
| Apple M5 Max | 91.16 → 93.18 s (0.98×) | 92.60 → 88.13 s (1.05×) | 92.31 → 89.14 s (1.04×) |

Each result averages two opposite-order pairs of five-call blocks on ubiquitin with a 100-residue binder and one repeated seed. The test used the production three-stage design function with a shortened 20/10/3-iteration schedule. The first call includes setup and compilation. The later-call mean covers the other four calls. Timings include design output and exclude MPNN, validation, and relaxation. Outputs matched within each backend.

CUDA used JAX 0.6.0 with autotuning disabled. Metal used JAX 0.11.2 and MetalJAX 0.11.9+fbc3. Persistent compilation caching was disabled. [Using the trajectory cache](../docs/campaigns.md#exact-length-trajectory-cache)

## Validation compilation and reuse

A separate profiling run used `3_PDL1_l66_s627125_mpnn8_model1`, a 66-residue binder, three recycles, and models 0 and 1. The last row measured the baseline cost of building validation models again across trajectories.

| Stage | RTX PRO 6000 Blackwell (`CUDA`) | Apple M5 Max (`MetalJAX`) |
|---|---:|---:|
| **MPNN load + prep** | 0.38 s + 0.02 s | 0.06 s + 0.02 s |
| **MPNN sample (`batch=4` / `batch=20`, 1st → 2nd)** | `4.20 → 0.02 s` / `4.36 → 0.03 s` | `1.25 → 0.15 s` (`batch=4`) |
| **AF2 validation load+prep (once/trajectory)** | `3.13 s` (complex 1.83 s + monomer 1.30 s) | `4.05 s` (complex 2.19 s + monomer 1.87 s) |
| **Variant 1 (`COLD_JIT`, complex + monomer)** | **31.86 s** (complex `16.70 + 0.41 s`, monomer `14.60 + 0.16 s`) | **6.77 s** (complex `3.14 + 1.77 s`, monomer `1.42 + 0.45 s`) |
| **Variants 2–4 (`WARM_JIT`, per variant)** | **1.12 s** (complex `0.80–0.82 s`, monomer `0.32 s`) | **4.43–4.49 s** (complex `3.49–3.51 s`, monomer `0.93–0.98 s`) |
| **Cross-trajectory rebuild (`clear_mem()`, baseline before cache)** | **32.25 s** (same len 66) · **35.14 s** (new len 74) | **4.47 s** (complex rebuild `mk+prep 1.92 s + 2.55 s`) |

On CUDA, reusing the validation models at a repeated length saved about 29–32 s of compilation per trajectory in the measured workload. Building the monomer model only after a variant passes the complex filters avoided about 14–15 s of compilation on trajectories with zero passing candidates.

Within one trajectory, a candidate could exit after the first AF2 model (0.40 s on CUDA, about 1.75 s on the M5 Max). Candidates continuing past this check incurred the second model, relaxation and scoring, and monomer prediction (0.32 s on CUDA or 0.95 s on the M5 Max for the warm monomer call). Sequential validation preserves early stopping at the configured MPNN sequence limit. [Relaxation and scoring timings](backend_timings.md)
