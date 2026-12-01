# Linux installation

Use a Linux x86_64 host with an NVIDIA GPU, driver **575.57.08 or newer**, Conda, Git, curl, tar, and a C compiler (`cc`). The installer can use Mamba for environment creation. Run the commands from the root of the checkout. [Apple Silicon setup](../apple_silicon/README.md) · [Docker setup](docker.md)

## Install

The PyRosetta-free installation includes both `tmol` and OpenMM.

```bash
bash install_bindcraft.sh --no-pyrosetta
conda activate BindCraft
```

For all three backends, run `bash install_bindcraft.sh` and activate the same environment. Commercial use of PyRosetta requires a separate license. On a bare Debian or Ubuntu container, install the system `libgfortran5` package so the bundled `functions/DAlphaBall.gcc` can run. The project Docker image includes it. [Third-party notices](../THIRD_PARTY_LICENSES.md)

| Installer option | When to use it |
| --- | --- |
| `--env-name NAME` | Pick a named Conda environment. The default is `BindCraft`. Use a new name when migrating from a Python 3.10 environment. |
| `--pkg_manager mamba` | Create the environment with Mamba. The default is Conda. |
| `--no-pyrosetta` | Skip installing PyRosetta. An existing installation of the package stays available. |
| `--no-tmol` | Skip installing the isolated PyTorch/`tmol` worker. |
| `--skip-gpu-check` | Build on a host without GPU access, then run the installation check on the GPU host. |

The legacy `--cuda` and `--fix-channels` options are still accepted. The installer selects conda-forge for environment creation and installs the pinned CUDA libraries with pip. Rerunning the installer reuses complete model weights.

## Environment and checks

Conda provides Python 3.12 and the native tools. The CUDA 12.9 profile pins JAX 0.11.2, NumPy 2.5.4, Flax 0.12.10, and OpenMM 8.6.1. A separate worker environment at `$CONDA_PREFIX/tmol-venv` contains PyTorch 2.11.0+cu129 and `tmol` 1.0.0 so that PyTorch and JAX load their own CUDA libraries. [Linux dependencies](linux-cuda12-requirements.txt) · [tmol worker dependencies](tmol-linux-cuda12-requirements.txt)

Activation selects CUDA for JAX and OpenMM and sets `TMOL_PYTHON` when the worker exists. It removes ambient CUDA toolkit paths from `LD_LIBRARY_PATH` while retaining host-driver-only directories. Deactivation restores the previous settings.

The installer checks GPU gradients in JAX, CUDA execution in OpenMM, and the installed optional components (`tmol` CUDA scoring and PyRosetta with DAlphaBall). You can repeat the check in an activated environment.

```bash
conda activate BindCraft
python extras/check_linux_installation.py --no-pyrosetta
```

Omit `--no-pyrosetta` for a full installation. Add `--no-tmol` if you skipped the worker. After the checks pass, try the [bundled example](../README.md#quick-start).
