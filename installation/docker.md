# Running FreeBindCraft in Docker

Build the image from the repository root. The default image includes `tmol` and OpenMM/FASPR. It downloads the model weights during the build and uses the GPU at runtime. Local environments, model weights in `params/`, and generated `runs/` are excluded from the build context. [Dockerfile](../Dockerfile)

## Prepare the host

Use Linux x86_64, an NVIDIA driver at least as recent as 575.57.08, Docker CE, and the NVIDIA Container Toolkit. Check the driver with `nvidia-smi`. The following Ubuntu commands configure Docker GPU access after the NVIDIA toolkit package repository is available.

```bash
sudo apt-get install -y nvidia-container-toolkit
sudo nvidia-ctk runtime configure --runtime=docker
sudo systemctl restart docker
docker run --rm --gpus all nvidia/cuda:12.9.1-base-ubuntu22.04 nvidia-smi
```

## Build and check the image

```bash
docker build -t freebindcraft:gpu .
docker run --rm --gpus all freebindcraft:gpu \
  python extras/check_linux_installation.py --no-pyrosetta
```

To include PyRosetta, build with `docker build --build-arg WITH_PYROSETTA=true -t freebindcraft:pyrosetta .` and run the installation check in that image without `--no-pyrosetta`. Use `--build-arg WITH_TMOL=false` to skip the `tmol` worker and add `--no-tmol` to the check. [Backend choices and licensing](../README.md#choose-a-backend)

The OpenMM smoke test relaxes a bundled structure and writes the result to a host directory.

```bash
mkdir -p "$PWD/bindcraft_out"
docker run --rm --gpus all --ulimit nofile=65536:65536 \
  -v "$PWD/bindcraft_out:/work/out" freebindcraft:gpu \
  python extras/test_openmm_relax.py example/PDL1.pdb /work/out/relax_test
```

## Start a run

For interactive setup, run `python docker_cli.py` on the host. Choose the image and GPU, then enter the input PDB, output directory, chains, hotspots, filter and advanced profiles, backend, and ranking method. The wizard also lets you control logging, plots, and animations. It writes the target JSON into the output directory and mounts host paths at the same paths inside the container. The wizard offers `pyrosetta` first. Choose `tmol` or `openmm` with the default image.

For a command-line run, mount a host output directory at the container path set by `design_path` in the target JSON. The bundled PDL1 settings use `/root/software/pdl1`. This command runs one trajectory attempt with the classic OpenMM backend.

```bash
mkdir -p "$PWD/bindcraft_out"
docker run --rm --gpus all --ulimit nofile=65536:65536 \
  -v "$PWD/bindcraft_out:/root/software/pdl1" freebindcraft:gpu \
  python bindcraft.py --settings settings_target/PDL1.json --backend openmm --max-attempts 1
```

For your own target, put `target.json` and the input PDB in a host directory named `inputs`. Set `starting_pdb` in the JSON to the path inside the container (for example, `/inputs/target.pdb`) and `design_path` to `/outputs`. Start the container from the directory containing `inputs/`.

```bash
mkdir -p "$PWD/bindcraft_out"
docker run --rm --gpus all --ulimit nofile=65536:65536 \
  -v "$PWD/inputs:/inputs:ro" -v "$PWD/bindcraft_out:/outputs" freebindcraft:gpu \
  python bindcraft.py --settings /inputs/target.json --backend tmol
```

The command uses the standard filters and advanced profile. To customize them, place your files in the same mounted directory and add `--filters /inputs/filters.json --advanced /inputs/advanced.json`. The output mount preserves your results when the container exits. The `--ulimit` setting raises the file descriptor limit for long runs. [Campaign options and outputs](../docs/campaigns.md)
