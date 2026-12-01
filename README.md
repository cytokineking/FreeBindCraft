# FreeBindCraft

<p align="center">
  <img src="free-bindcraft.png" alt="FreeBindCraft" width="260" />
</p>

FreeBindCraft is a fork of Martin Pacesa’s BindCraft v1.52 for designing protein binders with or without PyRosetta. It runs on Linux with NVIDIA GPUs and natively on Apple Silicon. It adds ipSAE ranking, multi-GPU runs on CUDA, and an optional AF2 runtime cache for repeat design calls (up to 7.5× faster). [Original BindCraft](https://github.com/martinpacesa/BindCraft) · [Cache benchmark](performance_data/trajectory_cache.md#design-at-one-repeated-length)

<a name="installation"></a>

## Quick start

Try one design attempt against the bundled ubiquitin structure. On Linux x86_64, you need Conda and an NVIDIA driver at least as recent as 575.57.08. On an Apple Silicon Mac, install the Apple Command Line Tools first. For a container install, see the [Docker guide](installation/docker.md).

```bash
git clone https://github.com/cytokineking/FreeBindCraft
cd FreeBindCraft
bash install_bindcraft.sh --no-pyrosetta
```

### Linux with NVIDIA GPUs

```bash
conda activate BindCraft
python bindcraft.py --backend tmol --max-attempts 1 \
  --settings settings_target/ubiquitin_apple_small.json \
  --advanced settings_advanced/apple_silicon_ubiquitin_small.json
```

### Apple Silicon

```bash
./run_apple_silicon.sh --backend tmol --max-attempts 1 \
  --settings settings_target/ubiquitin_apple_small.json \
  --advanced settings_advanced/apple_silicon_ubiquitin_small.json
```

Both commands use the same small example and write to `runs/ubiquitin-apple-example/output/`. Accepted structures appear in `Accepted/Ranked/` under that directory, with scores in `final_design_stats.csv`. A single attempt can finish with zero accepted designs.

<a name="scoring--relaxation-engines-pyrosetta-tmol-openmm"></a>
<a name="feature--metric-comparison-across-engines"></a>

## Choose a backend

- **`--backend tmol`** runs PyRosetta-free FastRelax and calculates binder energies, interface energies, and hydrogen-bond counts.
- **`--backend openmm`** uses OpenMM and FASPR for relaxation and reports interface geometry. Five energy and hydrogen-bond fields use fixed placeholders that still count in filtering. At runtime, `--no-pyrosetta` alone selects this backend.
- **`--backend pyrosetta`** uses the original Rosetta relaxation and scoring workflow, including `PackStat`. Commercial use requires a separate PyRosetta license.

Installers use `--no-pyrosetta` to skip the optional package. The examples above then select `tmol` explicitly. For individual CSV fields and what happens if a backend fails, see the [scoring reference](technical_overview/FreeBindCraft_Technical_Overview.md#engine-comparison).

## Benchmark highlights

In the pre-v1.0.9 benchmark, persistent `tmol` was fastest for repeated relaxation and scoring on the RTX PRO 6000 and M5 Max. In a separate full-workflow benchmark, the M5 Max was competitive on the small example, and the tested NVIDIA GPUs finished the larger one faster. [Benchmarks, hardware, and methods](performance_data/README.md)

## Guides

- Install and check your environment on [Linux with NVIDIA GPUs](installation/README.md), [Apple Silicon](apple_silicon/README.md), or [Docker](installation/docker.md).
- <a name="exact-length-trajectory-cache"></a>Configure your target, rank by ipSAE, use multiple GPUs, or resume a run. [Running campaigns](docs/campaigns.md) · [Trajectory caching](docs/campaigns.md#exact-length-trajectory-cache)
- Analyze rejected designs or rescore accepted structures. [Analysis and utility scripts](extras/README.md)

## Credits and license

FreeBindCraft builds on BindCraft by Martin Pacesa and colleagues and includes Roland Dunbrack’s ipSAE scoring method. [One-shot design of functional protein binders with BindCraft (*Nature*, 2025)](https://www.nature.com/articles/s41586-025-09429-6)

The PyRosetta-free backends use [tmol](https://github.com/RosettaCommons/tmol) for FastRelax and interface scoring, [OpenMM](https://github.com/openmm/openmm) for molecular mechanics relaxation, [FreeSASA](https://github.com/mittinatten/freesasa) for solvent-accessible surface area, and [sc-rs](https://github.com/cytokineking/sc-rs) for shape complementarity.

FreeBindCraft is source-available under the Elastic License 2.0. It permits internal commercial use and restricts hosted or managed services that give third parties access to a substantial set of its features. [License](LICENSE) · [Third-party notices](THIRD_PARTY_LICENSES.md)

Contributions are welcome.
