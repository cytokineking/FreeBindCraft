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
      export FREEBINDCRAFT_METAL_FAST_KERNELS=0
      forwarded+=("$arg") ;;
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
# Set MLX command-buffer cadence defaults (overwrite=0 semantics) when unset by user.
# Mark auto-injected keys so design_workers.py can re-evaluate per target/plugin without
# clobbering explicit user-exported MLX_MAX_* overrides.
_fbc_cbuf_profile="$(printf '%s' "${FREEBINDCRAFT_METAL_CBUF_PROFILE:-low_mem}" | tr '[:upper:]' '[:lower:]')"
case "$_fbc_cbuf_profile" in
  low_mem|"")  _fbc_cbuf_ops=100; _fbc_cbuf_mb=128 ;;
  balanced)    _fbc_cbuf_ops=150; _fbc_cbuf_mb=256 ;;
  high_n)      _fbc_cbuf_ops=200; _fbc_cbuf_mb=512 ;;
  legacy)      _fbc_cbuf_ops=800; _fbc_cbuf_mb=512 ;;
  *)
    echo "Unknown FREEBINDCRAFT_METAL_CBUF_PROFILE='${FREEBINDCRAFT_METAL_CBUF_PROFILE}'; expected low_mem, balanced, high_n, or legacy." >&2
    exit 1
    ;;
esac
_fbc_auto_cbuf_keys=""
_fbc_ops_cur="${MLX_MAX_OPS_PER_BUFFER:-}"
if [[ -z "${_fbc_ops_cur//[[:space:]]/}" ]]; then
  export MLX_MAX_OPS_PER_BUFFER="$_fbc_cbuf_ops"
  _fbc_auto_cbuf_keys="MLX_MAX_OPS_PER_BUFFER"
fi
_fbc_mb_cur="${MLX_MAX_MB_PER_BUFFER:-}"
if [[ -z "${_fbc_mb_cur//[[:space:]]/}" ]]; then
  export MLX_MAX_MB_PER_BUFFER="$_fbc_cbuf_mb"
  if [[ -n "$_fbc_auto_cbuf_keys" ]]; then
    _fbc_auto_cbuf_keys="${_fbc_auto_cbuf_keys},MLX_MAX_MB_PER_BUFFER"
  else
    _fbc_auto_cbuf_keys="MLX_MAX_MB_PER_BUFFER"
  fi
fi
if [[ -n "$_fbc_auto_cbuf_keys" ]]; then
  export _FBC_AUTO_MLX_CBUF=1
  export _FBC_AUTO_MLX_CBUF_KEYS="$_fbc_auto_cbuf_keys"
fi
unset _fbc_cbuf_profile _fbc_cbuf_ops _fbc_cbuf_mb _fbc_auto_cbuf_keys _fbc_ops_cur _fbc_mb_cur
exec "$python" -u bindcraft.py "$@"
