#!/usr/bin/env bash
# Conda supplies Python and native tools; pip supplies the tested CUDA runtime.
set -eo pipefail
cd "$(dirname "$0")"
repo_dir="$PWD"
pkg_manager=conda
env_name=BindCraft
install_pyrosetta=true
install_tmol=true
skip_gpu_check=false
tpu_mode=auto
install_ariax_formers=true
ariax_formers_spec="${FREEBINDCRAFT_ARIAX_FORMERS_SPEC:-ariax-formers>=0.1.0}"

detect_tpu_host() {
  if [[ -e /dev/accel0 || -n "${TPU_ACCELERATOR_TYPE:-}" || -n "${TPU_VISIBLE_CHIPS:-}" ]]; then
    return 0
  fi
  local dev
  for dev in /sys/class/vfio-dev/vfio*/device/vendor; do
    [[ -f "$dev" ]] || continue
    if [[ "$(tr '[:upper:]' '[:lower:]' < "$dev" 2>/dev/null || true)" == "0x1ae0" ]]; then
      return 0
    fi
  done
  return 1
}

usage() {
  cat <<'EOF'
Usage: bash install_bindcraft.sh [options]
  --tpu                    Install the Cloud TPU profile (jax[tpu]==0.11.2, libtpu==0.0.48.1, CPU tmol; auto-detected on TPU VMs)
  --cuda-profile           Force the NVIDIA CUDA 12 profile
  --no-pyrosetta, -n       Omit the optional PyRosetta package
  --no-tmol                Omit the isolated PyTorch + tmol worker environment
  --pkg_manager, -p NAME   conda or mamba (default: conda)
  --env-name NAME          Conda environment name (default: BindCraft)
  --ariax-formers SPEC     Override pip/wheel/path/git spec for ariax-formers (default: ariax-formers>=0.1.0 from PyPI; env: FREEBINDCRAFT_ARIAX_FORMERS_SPEC)
  --no-ariax-formers       Skip installing ariax-formers (fall back to legacy cuEquivariance / Pallas kernels)
  --skip-gpu-check        Install without probing a GPU/TPU, for container builds
  --cuda, -c VERSION      Legacy option; pip supplies its pinned CUDA 12 runtime
  --fix-channels, -f      Legacy option; installation uses conda-forge explicitly
  --help, -h              Show this help
EOF
}
while [[ $# -gt 0 ]]; do
  case "$1" in
    --pkg_manager=*|--env-name=*|--cuda=*|--ariax-formers=*)
      set -- "${1%%=*}" "${1#*=}" "${@:2}"
      continue ;;
    --tpu) tpu_mode=true; shift ;;
    --cuda-profile) tpu_mode=false; shift ;;
    --no-pyrosetta|-n) install_pyrosetta=false; shift ;;
    --with-pyrosetta) install_pyrosetta=true; shift ;;
    --no-tmol) install_tmol=false; shift ;;
    --with-tmol) install_tmol=true; shift ;;
    --no-ariax-formers) install_ariax_formers=false; shift ;;
    --pkg_manager|-p|--env-name|--cuda|-c|--ariax-formers)
      [[ $# -ge 2 && -n "$2" && "$2" != -* ]] || { echo "Missing value for $1" >&2; exit 2; }
      case "$1" in
        --pkg_manager|-p) pkg_manager="$2" ;;
        --env-name) env_name="$2" ;;
        --ariax-formers) install_ariax_formers=true; ariax_formers_spec="$2" ;;
        --cuda|-c)
          case "$2" in
            12|12.*|13|13.*) ;;
            *) echo 'This profile requires an NVIDIA driver compatible with CUDA 12.' >&2; exit 2 ;;
          esac
          printf 'The pip profile supplies CUDA 12.9; --cuda %s does not select a local toolkit.\n' "$2" ;;
      esac
      shift 2 ;;
    --fix-channels|-f)
      echo 'Using conda-forge explicitly; your Conda channel configuration is unchanged.'
      shift ;;
    --skip-gpu-check) skip_gpu_check=true; shift ;;
    --help|-h) usage; exit 0 ;;
    *) echo "Unknown Linux installation option: $1" >&2; usage >&2; exit 2 ;;
  esac
done
[[ "$(uname -s)" == Linux && "$(uname -m)" == x86_64 ]] || {
  echo 'This Linux profile requires x86_64 (including its bundled native executables).' >&2; exit 1;
}
[[ "$pkg_manager" == conda || "$pkg_manager" == mamba ]] || {
  echo '--pkg_manager must be conda or mamba.' >&2; exit 2;
}
[[ "$env_name" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ && "$env_name" != base ]] || {
  echo 'Choose a named Conda environment other than base.' >&2; exit 2;
}
for tool in conda "$pkg_manager" git curl tar cc; do
  command -v "$tool" >/dev/null || { echo "Missing prerequisite: $tool" >&2; exit 1; }
done
SECONDS=0
conda_base="$(conda info --base)"
source "$conda_base/etc/profile.d/conda.sh"
if [[ "$tpu_mode" == auto ]]; then
  if detect_tpu_host; then
    tpu_mode=true
  else
    tpu_mode=false
  fi
fi
if [[ "$tpu_mode" == true && "$install_pyrosetta" == false && "$install_tmol" == false ]]; then
  echo 'Cloud TPU profile requires at least one supported scoring backend (--with-tmol or --with-pyrosetta); OpenMM is not supported on TPU.' >&2
  exit 2
fi
if [[ "$tpu_mode" == false && "$skip_gpu_check" == false ]]; then
  "$conda_base/bin/python" extras/check_linux_driver.py
fi

# Resolve environments by name: envs_dirs need not be beneath the Conda base.
if ! conda env list --json | "$conda_base/bin/python" -c \
  'import json,pathlib,sys; sys.exit(not any(pathlib.Path(p).name == sys.argv[1] for p in json.load(sys.stdin)["envs"]))' "$env_name"; then
  "$pkg_manager" create --name "$env_name" --override-channels -c conda-forge \
    python=3.12 pip ffmpeg libgfortran5 -y
fi
conda activate "$env_name"
python - <<'PY'
import sys
if sys.version_info[:2] != (3, 12):
    raise SystemExit('This Linux profile requires Python 3.12. Preserve this environment and rerun with --env-name <new-name>.')
PY
if [[ "$tpu_mode" == true ]]; then
  if [[ -f "$CONDA_PREFIX/etc/conda/activate.d/freebindcraft-cuda.sh" ]] || python -c 'import importlib.util, sys; sys.exit(0 if importlib.util.find_spec("jax_cuda12_plugin") else 1)' 2>/dev/null; then
    echo "Refusing to install the Cloud TPU profile into existing CUDA environment '$env_name' ($CONDA_PREFIX). Rerun with a fresh environment name (e.g. --env-name BindCraft-tpu)." >&2
    exit 1
  fi
  printf 'Installing the pinned Cloud TPU profile (jax[tpu]==0.11.2, libtpu==0.0.48.1) into %s\n' "$CONDA_PREFIX"
  python -m pip install --requirement installation/linux-tpu-requirements.txt
else
  if python -c 'import importlib.util, sys; sys.exit(0 if importlib.util.find_spec("libtpu") else 1)' 2>/dev/null; then
    echo "Refusing to install the CUDA profile into existing Cloud TPU environment '$env_name' ($CONDA_PREFIX). Rerun with a fresh environment name (e.g. --env-name BindCraft-cuda)." >&2
    exit 1
  fi
  printf 'Installing the pinned pip CUDA profile into %s\n' "$CONDA_PREFIX"
  # Scope CUDA library isolation to this environment and restore it on deactivation.
  mkdir -p "$CONDA_PREFIX/etc/conda/activate.d" "$CONDA_PREFIX/etc/conda/deactivate.d"
  cp installation/linux-activate.sh "$CONDA_PREFIX/etc/conda/activate.d/freebindcraft-cuda.sh"
  cp installation/linux-deactivate.sh "$CONDA_PREFIX/etc/conda/deactivate.d/freebindcraft-cuda.sh"
  source "$CONDA_PREFIX/etc/conda/activate.d/freebindcraft-cuda.sh"
  python -m pip install --requirement installation/linux-cuda12-requirements.txt
  # PyPI's nvidia-cuda-nvcc-cu12 wheel ships ptxas/libdevice/crt headers without the nvcc
  # compiler driver. On plain-driver hosts (and base Docker images) lacking a system CUDA
  # toolkit, install compiler-only cuda-nvcc-tools=12.9.86 (zero CUDA runtime .so libs, so
  # pip CUDA 12.9 runtime isolation stays intact) so ariax-formers, omm-relax, and cf-af3
  # can compile natively out of the box.
  if ! command -v nvcc >/dev/null 2>&1 \
     && [[ ! -x /usr/local/cuda/bin/nvcc && ! -x /usr/local/cuda-13/bin/nvcc && ! -x /usr/local/cuda-12/bin/nvcc ]]; then
    printf 'No system nvcc detected; installing compiler-only conda-forge cuda-nvcc-tools=12.9.86 into %s\n' "$CONDA_PREFIX"
    "$pkg_manager" install --name "$env_name" --override-channels -c conda-forge \
      cuda-nvcc-tools=12.9.86 -y || \
      echo "Warning: unable to install conda-forge cuda-nvcc-tools=12.9.86; native CUDA prebuilds require a system CUDA toolkit." >&2
  fi
fi
if [[ "$install_ariax_formers" == true && -n "$ariax_formers_spec" ]]; then
  printf 'Installing ariax-formers (%s) into %s\n' "$ariax_formers_spec" "$CONDA_PREFIX"
  python -m pip install --no-deps "$ariax_formers_spec"
  if [[ "$tpu_mode" == false ]]; then
    _afm_nvcc="$(python - <<'PY' 2>/dev/null || true
import os, shutil
from pathlib import Path
env_nvcc = os.environ.get("NVCC", "").strip()
if env_nvcc and os.path.isfile(env_nvcc) and os.access(env_nvcc, os.X_OK):
    print(env_nvcc)
    raise SystemExit(0)
found = shutil.which("nvcc")
if found:
    print(found)
    raise SystemExit(0)
for cand in ("/usr/local/cuda/bin/nvcc", "/usr/local/cuda-13/bin/nvcc", "/usr/local/cuda-12/bin/nvcc"):
    if os.path.isfile(cand) and os.access(cand, os.X_OK):
        print(cand)
        raise SystemExit(0)
try:
    import nvidia
    for root in getattr(nvidia, "__path__", ()):
        for p in sorted(Path(root).glob("**/bin/nvcc")):
            if p.is_file() and os.access(p, os.X_OK):
                print(str(p))
                raise SystemExit(0)
except Exception:
    pass
PY
)"
    if [[ -n "$_afm_nvcc" ]]; then
      if [[ "$skip_gpu_check" == true ]]; then
        printf 'Pre-building ariax-formers native CUDA libraries with %s (sm_80, sm_86, sm_89, sm_90a, sm_120a)...\n' "$_afm_nvcc"
        printf 'Note: this one-time multi-architecture native CUDA compile may take ~10-30 minutes depending on CPU cores (cached afterward).\n'
        for _afm_arch in sm_80 sm_86 sm_89 sm_90a sm_120a; do
          python -c "import sys; from ariax_formers.cli import main; raise SystemExit(main(sys.argv[1:]))" prebuild --arch "$_afm_arch" || \
            echo "Warning: ariax-formers prebuild for ${_afm_arch} failed; runtime JIT build or legacy cuEquivariance fallback will be used." >&2
        done
      else
        printf 'Pre-building ariax-formers native CUDA library for detected GPU with %s...\n' "$_afm_nvcc"
        printf 'Note: this one-time native CUDA compile typically takes ~2-10 minutes depending on CPU cores (cached afterward).\n'
        python -c "import sys; from ariax_formers.cli import main; raise SystemExit(main(sys.argv[1:]))" prebuild || \
          echo "Warning: ariax-formers prebuild failed; runtime build or legacy cuEquivariance fallback will be used." >&2
      fi
    else
      printf 'Note: nvcc not found (checked NVCC, PATH, /usr/local/cuda*, and pip nvidia-cuda-nvcc-cu12); skipping ariax-formers prebuild (runtime build or legacy cuEquivariance fallback will be used).\n'
    fi
  fi
fi
if [[ "$install_pyrosetta" == true ]]; then
  python -m pip install --no-deps --requirement installation/pyrosetta-linux-requirements.txt
fi
python -m pip check
if [[ "$install_tmol" == true ]]; then
  if [[ "$tpu_mode" == true ]]; then
    tmol_req=installation/tmol-linux-cpu-requirements.txt
    printf 'Installing isolated CPU PyTorch/tmol worker environment into %s/tmol-venv\n' "$CONDA_PREFIX"
  else
    tmol_req=installation/tmol-linux-cuda12-requirements.txt
    printf 'Installing isolated PyTorch/tmol[cu12] worker environment into %s/tmol-venv\n' "$CONDA_PREFIX"
  fi
  if [[ ! -x "$CONDA_PREFIX/tmol-venv/bin/python" ]]; then
    python -m venv "$CONDA_PREFIX/tmol-venv"
  fi
  "$CONDA_PREFIX/tmol-venv/bin/python" -m pip install --upgrade pip
  "$CONDA_PREFIX/tmol-venv/bin/python" -m pip install --requirement "$tmol_req"
  "$CONDA_PREFIX/tmol-venv/bin/python" -m pip check
  export TMOL_PYTHON="$CONDA_PREFIX/tmol-venv/bin/python"
fi

for binary in dssp sc FASPR; do
  [[ -s "functions/$binary" ]] || { echo "Missing native helper: functions/$binary" >&2; exit 1; }
  chmod +x "functions/$binary"
done
if [[ "$install_pyrosetta" == true ]]; then
  chmod +x functions/DAlphaBall.gcc
fi

# Build the optional vendored CUDA Amber99SB relax binary (omm-relax) on CUDA hosts only.
if [[ "$tpu_mode" == false && -f "third_party/omm_relax/build_omm_relax.sh" ]]; then
  chmod +x third_party/omm_relax/build_omm_relax.sh
  omm_nvcc="$(bash third_party/omm_relax/build_omm_relax.sh --print-nvcc 2>/dev/null || true)"
  if [[ -n "${omm_nvcc}" ]]; then
    omm_build_args=(--nvcc="${omm_nvcc}")
    if [[ "$skip_gpu_check" == true && -z "${OMM_RELAX_ARCHS:-}" ]]; then
      omm_build_args+=(--archs=portable)
    fi
    printf 'Building optional omm-cuda relax binary with %s\n' "${omm_nvcc}"
    if ! bash third_party/omm_relax/build_omm_relax.sh "${omm_build_args[@]}"; then
      echo "Warning: optional omm-cuda relax binary build failed; default tmol/openmm backends are unaffected. Re-run 'bash third_party/omm_relax/build_omm_relax.sh' to use --relax-backend omm-cuda." >&2
    fi
  elif [[ -x "third_party/omm_relax/bin/omm-relax" ]]; then
    printf 'Using pre-built optional omm-cuda relax binary: third_party/omm_relax/bin/omm-relax\n'
  else
    printf 'Note: usable nvcc (with cuda_runtime.h headers) not found; skipping optional omm-cuda relax binary build (install CUDA toolkit / nvcc or run "bash third_party/omm_relax/build_omm_relax.sh" if using --relax-backend omm-cuda).\n'
  fi
fi

# Retain complete weights on a repeated install and resume interrupted downloads.
download_alphafold_params() {
  local url="$1" archive="$2" max_attempts=8 attempt=1 rc=0 delay=3
  while (( attempt <= max_attempts )); do
    rc=0
    curl -fL --continue-at - \
      --connect-timeout 30 \
      --speed-time 30 \
      --speed-limit 10240 \
      --retry 3 \
      --retry-delay 2 \
      -o "$archive" "$url" || rc=$?
    if (( rc == 0 )); then
      return 0
    fi
    # Handle HTTP 416 when a complete archive is already present on disk.
    if [[ -s "$archive" ]] && tar -tf "$archive" >/dev/null 2>&1; then
      return 0
    fi
    # Reset corrupt/oversized partial on HTTP 4xx (22) or range error (33).
    if (( rc == 22 || rc == 33 )); then
      rm -f "$archive"
    fi
    if (( attempt == max_attempts )); then
      echo "Failed to download AlphaFold parameters from $url after ${max_attempts} attempts (last curl exit: ${rc})." >&2
      return "$rc"
    fi
    delay=$(( attempt < 5 ? attempt * 3 : 15 ))
    echo "AlphaFold parameter download interrupted (curl exit ${rc}; attempt ${attempt}/${max_attempts}); resuming in ${delay}s..." >&2
    sleep "$delay"
    attempt=$(( attempt + 1 ))
  done
}

mkdir -p params
need_params=false
for model in 1 2 3 4 5; do
  for variant in '' _ptm _multimer_v3; do
    [[ -s "params/params_model_${model}${variant}.npz" ]] || need_params=true
  done
done
if [[ "$need_params" == true ]]; then
  archive=params/alphafold_params_2022-12-06.tar
  download_alphafold_params \
    https://storage.googleapis.com/alphafold/alphafold_params_2022-12-06.tar \
    "$archive"
  tar -tf "$archive" >/dev/null
  tar -xf "$archive" -C params --no-same-owner
  for model in 1 2 3 4 5; do
    for variant in '' _ptm _multimer_v3; do
      [[ -s "params/params_model_${model}${variant}.npz" ]] || {
        echo "Missing AlphaFold parameter file for model ${model}${variant}" >&2; exit 1;
      }
    done
  done
  rm "$archive"
fi

check_args=()
[[ "$install_pyrosetta" == true ]] || check_args+=(--no-pyrosetta)
[[ "$install_tmol" == true ]] || check_args+=(--no-tmol)
[[ "$skip_gpu_check" == false ]] || check_args+=(--skip-gpu-check)
if [[ "$tpu_mode" == true ]]; then
  python extras/check_tpu_installation.py "${check_args[@]}"
else
  python extras/check_linux_installation.py "${check_args[@]}"
fi
printf '\nInstalled in %s in %s seconds.\n' "$CONDA_PREFIX" "$SECONDS"
printf 'Activate with: conda activate %s\n' "$env_name"
printf 'Optional Mol-1 co-folding validation: bash extras/install_colabfold_af3.sh\n'
if [[ "$skip_gpu_check" == true ]]; then
  if [[ "$tpu_mode" == true ]]; then
    printf 'TPU execution has not been checked; run extras/check_tpu_installation.py on the TPU host.\n'
  else
    printf 'GPU execution has not been checked; run extras/check_linux_installation.py on the GPU host.\n'
  fi
fi
