#!/usr/bin/env bash
# GPU-only native launcher. All paths are relative to this installation.
set -euo pipefail
cd "$(dirname "$0")"
repo_dir="$PWD"
forwarded=()
for arg in "$@"; do
  case "$arg" in
    --no-attention-epilogues)
      export METALJAX_EVO_ATTN=0
      export FREEBINDCRAFT_METAL_FLASH_ATTN=0 ;;
    --no-fast-kernels)
      export FREEBINDCRAFT_METAL_FAST_KERNELS=0 ;;
    --help|-h)
      echo 'Apple launcher options: --no-attention-epilogues disables Metal attention kernels; --no-fast-kernels disables non-bit-exact fast Metal kernels; --gpu-memory-cap sets unified memory ceiling (default 0.75, max 0.90); --workers-per-gpu sets concurrent Metal workers (default 1).'
      forwarded+=("$arg") ;;
    *) forwarded+=("$arg") ;;
  esac
done
# The conditional expansion also handles an empty array on macOS Bash 3.2.
set -- ${forwarded[@]+"${forwarded[@]}"}
export JAX_PLATFORMS=metal
export JAX_DISABLE_JIT=0
export OPENMM_PLATFORM_ORDER="${OPENMM_PLATFORM_ORDER:-OpenCL}"
export OPENMM_PLATFORM_ORDER="${OPENMM_PLATFORM_ORDER//[[:space:]]/}"
IFS=',' read -r -a openmm_platforms <<< "$OPENMM_PLATFORM_ORDER"
for platform in "${openmm_platforms[@]}"; do
  case "$platform" in
    OpenCL|Metal) ;;
    *) echo 'This launcher permits only the OpenCL and Metal GPU platforms.' >&2; exit 1 ;;
  esac
done
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-$repo_dir/.local/cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-$repo_dir/.local/matplotlib}"
export FASPR_BIN="$repo_dir/.local/src/FASPR/FASPR"
export SC_RS_BIN="$repo_dir/.local/src/sc-rs/target/release/sc"
export DSSP_BIN="$repo_dir/.local/dssp/bin/mkdssp"
export DALPHABALL_BIN="$repo_dir/.local/src/DAlphaBall/DAlphaBall.gcc"
export LIBCIFPP_DATA_DIR="$repo_dir/.local/dssp/share/libcifpp"
export PATH="$repo_dir/.local/dssp/bin:$PATH"
python="$repo_dir/.venv-metaljax/bin/python"
if [[ ! -x "$python" ]]; then
  echo 'Run ./install_bindcraft.sh before starting an Apple Silicon job.' >&2
  exit 1
fi
exec "$python" -u bindcraft.py "$@"
