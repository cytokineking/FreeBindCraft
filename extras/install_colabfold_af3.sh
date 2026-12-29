#!/usr/bin/env bash
# Optional setup helper for native cf-af3 (Mol-1 co-folding validation).
# Builds sokrypton/colabfold-cuda (Linux CUDA) or sokrypton/colabfold-metal (macOS Metal)
# locally without adding PyTorch to FreeBindCraft.
set -euo pipefail

caller_cwd="$PWD"
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEFAULT_CUDA_REF="${COLABFOLD_CUDA_REF:-704870d21d4a3d0269f1f48f2109ad1bc4242e1d}"
DEFAULT_METAL_REF="${COLABFOLD_METAL_REF:-f44d58d127ff5003c3dadc706557e71746b5b34e}"
DEFAULT_TPU_CPP_REF="${COLABFOLD_CPP_REF:-5a877db0958acea2c772b3fdf732509ae58a88b1}"
prefix="$repo_root/.local/colabfold-af3"
bin_dir="$repo_root/.local/bin"
weights_dir="" ref_override="" cuda_archs="" tpu_mode="auto" tpu_python=""
skip_weights=false force=false

die() { printf '%s\n' "$@" >&2; exit 1; }

usage() {
  cat <<EOF
Usage: bash extras/install_colabfold_af3.sh [options]

Build and install optional native cf-af3 for Mol-1 validation (--mol1 / --rank-by mol1)
on Linux x86_64 (NVIDIA CUDA) or macOS arm64 (Apple Silicon Metal).

Options:
  --prefix DIR       Clone/build directory (default: $repo_root/.local/colabfold-af3)
  --bin-dir DIR      Install destination for cf-af3 (default: $repo_root/.local/bin)
  --weights-dir DIR  Weights cache dir for pre-fetching mol1 (default: ~/.cache/localfold)
  --ref REF          Override pinned commit/branch/tag (CUDA ${DEFAULT_CUDA_REF:0:12}, Metal ${DEFAULT_METAL_REF:0:12})
  --archs LIST       Linux CUDA SM arch list (e.g. "80 86 89 90 100 120"; required without a GPU)
  --tpu              Install Cloud TPU Mol-1 runner (colabfold-cpp featurise + vendored functions/mol1_tpu)
  --python PATH      Python interpreter for TPU cf-af3 shim (default: current python/python3)
  --skip-weights     Build cf-af3 without downloading mol1 weights
  --force            Overwrite a pre-existing unmanaged cf-af3 in --bin-dir
  --help, -h         Show this help and exit

Licenses: colabfold-cuda/metal is Beerware; Mol-1 code is Apache-2.0; hosted weights
(https://huggingface.co/sokrypton/af3-any-model) carry upstream terms (THIRD_PARTY_LICENSES.md).
EOF
}

to_abs_path() {
  local raw="$1" abs
  case "$raw" in "~") raw="$HOME" ;; "~/"*) raw="$HOME/${raw#~/}" ;; esac
  case "$raw" in /*) abs="$raw" ;; *) abs="$caller_cwd/$raw" ;; esac
  while [[ "$abs" != "/" && "$abs" == */ ]]; do abs="${abs%/}"; done
  printf '%s\n' "$abs"
}

resolve_realpath() {
  readlink -f "$1" 2>/dev/null \
    || python3 -c 'import os,sys; print(os.path.realpath(sys.argv[1]))' "$1" 2>/dev/null \
    || printf '%s/%s\n' "$(cd "$(dirname "$1")" 2>/dev/null && pwd -P)" "$(basename "$1")"
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --prefix=*|--bin-dir=*|--weights-dir=*|--ref=*|--archs=*|--python=*)
      set -- "${1%%=*}" "${1#*=}" "${@:2}"; continue ;;
    --prefix|--bin-dir|--weights-dir|--ref|--archs|--python)
      [[ $# -ge 2 && -n "$2" && "$2" != -* ]] || { echo "Missing value for $1" >&2; exit 2; }
      case "$1" in
        --prefix) prefix="$(to_abs_path "$2")" ;;
        --bin-dir) bin_dir="$(to_abs_path "$2")" ;;
        --weights-dir) weights_dir="$(to_abs_path "$2")" ;;
        --ref) ref_override="$2" ;;
        --archs) cuda_archs="${2//,/ }" ;;
        --python) tpu_python="$(to_abs_path "$2")" ;;
      esac
      shift 2 ;;
    --tpu) tpu_mode=true; shift ;;
    --skip-weights) skip_weights=true; shift ;;
    --force) force=true; shift ;;
    --help|-h) usage; exit 0 ;;
    *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
  esac
done

cuda_has_headers() {
  [[ -f "$1/include/cuda_runtime.h" || -f "$1/targets/x86_64-linux/include/cuda_runtime.h" || -f "$1/targets/sbsa-linux/include/cuda_runtime.h" ]] &&
  [[ -f "$1/include/cublas_v2.h" || -f "$1/targets/x86_64-linux/include/cublas_v2.h" || -f "$1/targets/sbsa-linux/include/cublas_v2.h" ]]
}

cuda_has_cublas_link_lib() {
  local d
  for d in "$1/lib64" "$1/targets/x86_64-linux/lib" "$1/targets/sbsa-linux/lib" "$1/lib" "$1/lib/x86_64-linux-gnu" "$1/lib/aarch64-linux-gnu"; do
    [[ -e "$d/libcublas.so" ]] && return 0
  done
  return 1
}

find_cuda_lib_dir() {
  local d runtime_match="" fallback=""
  for d in "$1/lib64" "$1/targets/x86_64-linux/lib" "$1/targets/sbsa-linux/lib" "$1/lib" "$1/lib/x86_64-linux-gnu" "$1/lib/aarch64-linux-gnu"; do
    [[ -d "$d" ]] || continue
    [[ -z "$fallback" ]] && fallback="$d"
    if [[ -e "$d/libcublas.so" ]]; then printf '%s\n' "$d"; return 0; fi
    if [[ -z "$runtime_match" ]] && compgen -G "$d/libcublas.so*" >/dev/null 2>&1; then runtime_match="$d"; fi
  done
  [[ -n "$runtime_match" ]] && { printf '%s\n' "$runtime_match"; return 0; }
  [[ -n "$fallback" ]] && { printf '%s\n' "$fallback"; return 0; }
  return 1
}

discover_nvcc() {
  local candidates=() versioned=() cand real_cand try_cand root path_nvcc first_hdr="" first_any=""
  [[ -n "${CUDA_HOME:-}" ]] && candidates+=("$CUDA_HOME/bin/nvcc")
  [[ -n "${CUDA_PATH:-}" ]] && candidates+=("$CUDA_PATH/bin/nvcc")
  [[ -n "${CONDA_PREFIX:-}" ]] && candidates+=("$CONDA_PREFIX/bin/nvcc")
  if path_nvcc="$(command -v nvcc 2>/dev/null)"; then candidates+=("$path_nvcc"); fi
  candidates+=("/usr/local/cuda/bin/nvcc")
  for cand in /usr/local/cuda-*/bin/nvcc; do [[ -x "$cand" ]] && versioned+=("$cand"); done
  if [[ "${#versioned[@]}" -gt 0 ]]; then
    while IFS= read -r cand; do [[ -n "$cand" ]] && candidates+=("$cand"); done < <(printf '%s\n' "${versioned[@]}" | sort -V -r)
  fi
  for cand in "${candidates[@]}"; do
    [[ -n "$cand" && -f "$cand" && -x "$cand" ]] || continue
    real_cand="$(resolve_realpath "$cand" || printf '%s\n' "$cand")"
    [[ -z "$first_any" ]] && first_any="$real_cand"
    for try_cand in "$real_cand" "$cand"; do
      [[ -x "$try_cand" ]] || continue
      root="$(dirname "$(dirname "$try_cand")")"
      if cuda_has_headers "$root"; then
        if cuda_has_cublas_link_lib "$root"; then printf '%s\n' "$try_cand"; return 0; fi
        [[ -z "$first_hdr" ]] && first_hdr="$try_cand"
      fi
    done
  done
  [[ -n "$first_hdr" ]] && { printf '%s\n' "$first_hdr"; return 0; }
  [[ -n "$first_any" ]] && { printf '%s\n' "$first_any"; return 0; }
  return 1
}

discover_pip_nvidia_root() {
  local py_bin="" cand="" roots=()
  if [[ -n "${_CF_AF3_PIP_NVIDIA_ROOT:-}" ]]; then
    IFS=':' read -r -a roots <<< "${_CF_AF3_PIP_NVIDIA_ROOT}"
  else
    if [[ -n "${CONDA_PREFIX:-}" ]]; then
      for cand in "$CONDA_PREFIX"/lib/python*/site-packages/nvidia; do
        [[ -d "$cand" ]] && roots+=("$cand")
      done
    fi
    for py_bin in "${CONDA_PREFIX:+$CONDA_PREFIX/bin/python}" "$(command -v python 2>/dev/null || true)" "$(command -v python3 2>/dev/null || true)"; do
      [[ -n "$py_bin" && -x "$py_bin" ]] || continue
      while IFS= read -r cand; do
        [[ -n "$cand" && -d "$cand" ]] && roots+=("$cand")
      done < <("$py_bin" - <<'PY' 2>/dev/null || true
import importlib.util, os
spec = importlib.util.find_spec("nvidia")
for loc in (getattr(spec, "submodule_search_locations", None) or ()):
    if os.path.isdir(loc):
        print(os.path.realpath(loc))
PY
)
    done
  fi
  local root="" inc_dir="" lib_dir="" has_rt_h=0 has_cb_h=0 has_rt_lib=0 has_cb_lib=0 has_cblt_lib=0
  for root in "${roots[@]}"; do
    [[ -n "$root" && -d "$root" ]] || continue
    has_rt_h=0; has_cb_h=0; has_rt_lib=0; has_cb_lib=0; has_cblt_lib=0
    for inc_dir in "$root"/*/include; do
      [[ -d "$inc_dir" ]] || continue
      [[ -f "$inc_dir/cuda_runtime.h" ]] && has_rt_h=1
      [[ -f "$inc_dir/cublas_v2.h" ]] && has_cb_h=1
    done
    for lib_dir in "$root"/*/lib; do
      [[ -d "$lib_dir" ]] || continue
      if [[ -e "$lib_dir/libcudart_static.a" || -e "$lib_dir/libcudart.so" || -e "$lib_dir/libcudart.so.12" || -e "$lib_dir/libcudart.so.13" ]]; then
        has_rt_lib=1
      fi
      if [[ -e "$lib_dir/libcublas.so" || -e "$lib_dir/libcublas.so.12" || -e "$lib_dir/libcublas.so.13" ]]; then
        has_cb_lib=1
      fi
      if [[ -e "$lib_dir/libcublasLt.so" || -e "$lib_dir/libcublasLt.so.12" || -e "$lib_dir/libcublasLt.so.13" ]]; then
        has_cblt_lib=1
      fi
    done
    if [[ "$has_rt_h" -eq 1 && "$has_cb_h" -eq 1 && "$has_rt_lib" -eq 1 && "$has_cb_lib" -eq 1 && "$has_cblt_lib" -eq 1 ]]; then
      resolve_realpath "$root" || printf '%s\n' "$root"
      return 0
    fi
  done
  return 1
}

materialize_pip_cuda_overlay() {
  local nv_root="$1" overlay="$2" base_nvcc="${3:-}" real_nvcc="" pkg="" inc_dir="" lib_dir="" entry="" base="" soname=""
  if [[ -n "$base_nvcc" && -x "$base_nvcc" ]]; then
    real_nvcc="$(resolve_realpath "$base_nvcc" || printf '%s\n' "$base_nvcc")"
  else
    real_nvcc="$(resolve_realpath "$nv_root/cuda_nvcc/bin/nvcc" || printf '%s\n' "$nv_root/cuda_nvcc/bin/nvcc")"
  fi
  rm -rf "$overlay"
  mkdir -p "$overlay/bin" "$overlay/include" "$overlay/lib64"

  for pkg in cuda_nvcc cuda_runtime cublas cuda_cccl; do
    inc_dir="$nv_root/$pkg/include"
    [[ -d "$inc_dir" ]] || continue
    for entry in "$inc_dir"/*; do
      [[ -e "$entry" ]] || continue
      base="$(basename "$entry")"
      [[ -e "$overlay/include/$base" || -L "$overlay/include/$base" ]] || ln -s "$entry" "$overlay/include/$base"
    done
  done
  for inc_dir in "$nv_root"/*/include; do
    [[ -d "$inc_dir" ]] || continue
    for entry in "$inc_dir"/*; do
      [[ -e "$entry" ]] || continue
      base="$(basename "$entry")"
      [[ -e "$overlay/include/$base" || -L "$overlay/include/$base" ]] || ln -s "$entry" "$overlay/include/$base"
    done
  done
  if [[ -d "$nv_root/cuda_cupti/include" ]]; then
    mkdir -p "$overlay/extras/CUPTI/include"
    for entry in "$nv_root/cuda_cupti/include"/*; do
      [[ -e "$entry" ]] || continue
      base="$(basename "$entry")"
      [[ -e "$overlay/extras/CUPTI/include/$base" || -L "$overlay/extras/CUPTI/include/$base" ]] || ln -s "$entry" "$overlay/extras/CUPTI/include/$base"
    done
  fi
  for pkg in cuda_runtime cublas cuda_nvcc cuda_cupti; do
    lib_dir="$nv_root/$pkg/lib"
    [[ -d "$lib_dir" ]] || continue
    for entry in "$lib_dir"/*.so* "$lib_dir"/*.a; do
      [[ -e "$entry" ]] || continue
      base="$(basename "$entry")"
      [[ -e "$overlay/lib64/$base" || -L "$overlay/lib64/$base" ]] || ln -s "$entry" "$overlay/lib64/$base"
    done
  done
  for lib_dir in "$nv_root"/*/lib; do
    [[ -d "$lib_dir" ]] || continue
    for entry in "$lib_dir"/*.so* "$lib_dir"/*.a; do
      [[ -e "$entry" ]] || continue
      base="$(basename "$entry")"
      [[ -e "$overlay/lib64/$base" || -L "$overlay/lib64/$base" ]] || ln -s "$entry" "$overlay/lib64/$base"
    done
  done
  for base in libcudart libcublas libcublasLt; do
    if [[ ! -e "$overlay/lib64/${base}.so" ]]; then
      for soname in "${base}.so.13" "${base}.so.12"; do
        if [[ -e "$overlay/lib64/$soname" ]]; then
          ln -s "$soname" "$overlay/lib64/${base}.so"
          break
        fi
      done
    fi
  done

  {
    printf '#!/usr/bin/env bash\n'
    printf 'real_nvcc=%q\n' "$real_nvcc"
    printf 'overlay=%q\n' "$overlay"
    cat <<'WRAP'
for arg in "$@"; do
  case "$arg" in
    --version|-V|--help|-h) exec "$real_nvcc" "$@" ;;
  esac
done
extra_args=(-I"$overlay/include")
[[ -d "$overlay/include/cccl" ]] && extra_args+=(-I"$overlay/include/cccl")
has_cudart=0
compile_only=0
for arg in "$@"; do
  case "$arg" in
    -cudart|--cudart|-cudart=*|--cudart=*) has_cudart=1 ;;
    -c|-E|--compile|--preprocess|-ptx|--ptx|-cubin|--cubin|-fatbin|--fatbin) compile_only=1 ;;
  esac
done
if [[ "$has_cudart" -eq 0 && ! -e "$overlay/lib64/libcudart_static.a" ]]; then
  extra_args+=(-cudart shared)
fi
if [[ "$compile_only" -eq 0 ]]; then
  extra_args+=(-L"$overlay/lib64")
fi
exec "$real_nvcc" "${extra_args[@]}" "$@"
WRAP
  } > "$overlay/bin/nvcc"
  chmod +x "$overlay/bin/nvcc"
}

check_dest_safe() {
  local dest="$1" src="$2" pfx="$3" owned=false hdr=""
  [[ -e "$dest" || -L "$dest" ]] || return 0
  [[ -d "$dest" && ! -L "$dest" ]] && die "Destination $dest is a directory; choose another --bin-dir DIR."
  [[ "$dest" == "$src" ]] && return 0
  if [[ -L "$dest" ]]; then
    case "$(readlink "$dest" || true)" in "$pfx"/*) owned=true ;; esac
    case "$(resolve_realpath "$dest" || true)" in "$(resolve_realpath "$pfx" || printf '%s' "$pfx")"/*) owned=true ;; esac
  elif [[ -f "$dest" ]]; then
    hdr="$(head -c 256 "$dest" 2>/dev/null | tr -d '\0' || true)"
    [[ "$hdr" == *'# freebindcraft-cf-af3-wrapper'* ]] && owned=true
  fi
  [[ "$owned" == true || "$force" == true ]] || die \
    "Refusing to overwrite pre-existing $dest (not managed by this installer)." \
    "Pass --force to overwrite it, or specify another --bin-dir DIR."
}

verify_cf_af3() {
  local out=""
  out="$(env -u LD_LIBRARY_PATH "$1" --help 2>&1 || true)"
  grep -q -- '--model' <<< "$out"
}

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

os_name="$(uname -s)" arch_name="$(uname -m)" cuda_home="" cuda_lib_dir="" pip_nvidia_root="" pip_overlay_nvcc="" use_pip_cuda_overlay=false
if [[ "$tpu_mode" == auto && "$os_name" == "Linux" ]]; then
  if detect_tpu_host; then tpu_mode=true; else tpu_mode=false; fi
fi

if [[ "$tpu_mode" == true ]]; then
  platform_label="Linux ${arch_name} (Google Cloud TPU)" repo_name="colabfold-cpp"
  repo_url="https://github.com/sokrypton/colabfold-cpp.git" target_ref="${ref_override:-$DEFAULT_TPU_CPP_REF}"
  for tool in git curl gzip g++; do command -v "$tool" >/dev/null 2>&1 || die "Missing prerequisite: $tool."; done
  if [[ -z "$tpu_python" ]]; then
    tpu_python="$(command -v python 2>/dev/null || command -v python3 2>/dev/null || true)"
  fi
  [[ -n "$tpu_python" && -x "$tpu_python" ]] || die "Missing Python interpreter for TPU cf-af3 shim (pass --python PATH)."
  printf 'Detected %s (python: %s)\n' "$platform_label" "$tpu_python"
elif [[ "$os_name" == "Linux" && ( "$arch_name" == "x86_64" || "$arch_name" == "aarch64" ) ]]; then
  platform_label="Linux ${arch_name} (NVIDIA CUDA)" repo_name="colabfold-cuda"
  repo_url="https://github.com/sokrypton/colabfold-cuda.git" target_ref="${ref_override:-$DEFAULT_CUDA_REF}"
  for tool in git curl gzip g++; do command -v "$tool" >/dev/null 2>&1 || die "Missing prerequisite: $tool."; done
  nvcc_bin="$(discover_nvcc || true)"
  if [[ -n "$nvcc_bin" ]]; then
    cuda_home="$(dirname "$(dirname "$nvcc_bin")")"
  fi
  if [[ -z "$nvcc_bin" ]] || ! cuda_has_headers "$cuda_home" || ! cuda_has_cublas_link_lib "$cuda_home"; then
    pip_nvidia_root="$(discover_pip_nvidia_root || true)"
    if [[ -n "$pip_nvidia_root" ]]; then
      if [[ -n "$nvcc_bin" && -x "$nvcc_bin" ]]; then
        pip_overlay_nvcc="$nvcc_bin"
      elif [[ -x "$pip_nvidia_root/cuda_nvcc/bin/nvcc" ]]; then
        pip_overlay_nvcc="$pip_nvidia_root/cuda_nvcc/bin/nvcc"
      fi
      if [[ -n "$pip_overlay_nvcc" ]]; then
        use_pip_cuda_overlay=true
        cuda_home="$prefix/.pip-cuda-home"
        cuda_lib_dir="$cuda_home/lib64"
        nvcc_bin="$cuda_home/bin/nvcc"
      fi
    fi
  fi
  if [[ "$use_pip_cuda_overlay" == false ]]; then
    [[ -n "$nvcc_bin" ]] || die "Missing prerequisite: nvcc (checked CUDA_HOME, CUDA_PATH, CONDA_PREFIX, PATH, /usr/local/cuda*/bin/nvcc, and pip nvidia-cuda-nvcc-cu12)."
    cuda_home="$(dirname "$(dirname "$nvcc_bin")")"
    cuda_has_headers "$cuda_home" || die \
      "Found nvcc at $nvcc_bin, but cuda_runtime.h and cublas_v2.h were missing under $cuda_home/{include,targets/*/include}." \
      "Install the full NVIDIA CUDA Toolkit (including cuBLAS dev headers), activate the FreeBindCraft Conda env (pip nvidia-cuda-*-cu12 wheels), or set CUDA_HOME."
    cuda_has_cublas_link_lib "$cuda_home" || echo "Warning: libcublas.so linker symlink not found under $cuda_home; linking may fail if libcublas-dev is missing." >&2
    cuda_lib_dir="$(find_cuda_lib_dir "$cuda_home" || true)"
  fi
  if [[ -z "$cuda_archs" ]]; then
    gpu_caps=""
    if ! command -v nvidia-smi >/dev/null 2>&1 || ! gpu_caps="$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null)" || [[ -z "${gpu_caps//[[:space:]]/}" ]]; then
      die "No NVIDIA GPU detected via nvidia-smi and --archs was not specified." \
        'On a GPU-less login/build node, pass target SM architectures explicitly, e.g.: bash extras/install_colabfold_af3.sh --archs="80 89 90 120"'
    fi
  fi
  if [[ "$use_pip_cuda_overlay" == false ]]; then
    nvcc_dir="$(dirname "$nvcc_bin")"
    case ":$PATH:" in *":$nvcc_dir:"*) ;; *) export PATH="$nvcc_dir:$PATH" ;; esac
  fi
  build_args=(af3 "--cuda-home=$cuda_home")
  [[ -n "$cuda_lib_dir" ]] && build_args+=("--rpath=$cuda_lib_dir")
  [[ -n "$cuda_archs" ]] && build_args+=("--archs=$cuda_archs")
  if [[ "$use_pip_cuda_overlay" == true ]]; then
    printf 'Detected %s (pip CUDA wheels: %s, overlay: %s)\n' "$platform_label" "$pip_nvidia_root" "$cuda_home"
  else
    printf 'Detected %s (nvcc: %s, cuda_home: %s)\n' "$platform_label" "$nvcc_bin" "$cuda_home"
  fi
elif [[ "$os_name" == "Darwin" && "$arch_name" == "arm64" ]]; then
  platform_label="macOS arm64 (Apple Silicon Metal)" repo_name="colabfold-metal"
  repo_url="https://github.com/sokrypton/colabfold-metal.git" target_ref="${ref_override:-$DEFAULT_METAL_REF}"
  build_args=(featurise af3)
  { xcrun --find clang++ >/dev/null 2>&1 && sdk_path="$(xcrun --show-sdk-path 2>/dev/null)" && [[ -d "$sdk_path" ]]; } || die \
    "Apple Command Line Tools or macOS SDK missing (xcrun clang++/SDK check failed). Run 'xcode-select --install' and rerun."
  for tool in git curl gzip; do command -v "$tool" >/dev/null 2>&1 || die "Missing prerequisite: $tool."; done
  [[ -n "$cuda_archs" ]] && echo "Note: --archs is Linux CUDA-only; ignoring on macOS." >&2
  printf 'Detected %s (SDK: %s)\n' "$platform_label" "$sdk_path"
else
  die "Unsupported platform: ${os_name} ${arch_name}. Supports Linux x86_64/aarch64 (CUDA) and macOS arm64 (Metal)."
fi

cf_af3_src="$prefix/cf-af3" cf_af3_dest="$bin_dir/cf-af3"
check_dest_safe "$cf_af3_dest" "$cf_af3_src" "$prefix"

if [[ -d "$prefix/.git" ]]; then
  existing_remote="$(git -C "$prefix" remote get-url origin 2>/dev/null || true)"
  [[ -z "$existing_remote" || "$existing_remote" == "$repo_url" || "$existing_remote" == "${repo_url%.git}" ]] \
    || die "Existing git checkout at $prefix points to '$existing_remote' (expected '$repo_url')."
  git -C "$prefix" fetch --tags origin
else
  if [[ -e "$prefix" ]]; then
    [[ -d "$prefix" && -z "$(ls -A "$prefix")" ]] || die "Destination $prefix exists and is not a git checkout."
    rmdir "$prefix"
  fi
  mkdir -p "$(dirname "$prefix")"
  git clone --no-checkout "$repo_url" "$prefix"
fi

printf 'Checking out %s@%s...\n' "$repo_name" "$target_ref"
if git -C "$prefix" rev-parse --verify --quiet "refs/remotes/origin/${target_ref}^{commit}" >/dev/null; then
  git -C "$prefix" checkout --detach "refs/remotes/origin/${target_ref}"
else
  git -C "$prefix" rev-parse --verify --quiet "${target_ref}^{commit}" >/dev/null || git -C "$prefix" fetch origin "$target_ref"
  git -C "$prefix" checkout --detach "$target_ref"
fi
git -C "$prefix" submodule update --init --recursive

if [[ "$tpu_mode" == true ]]; then
  printf 'Building colabfold-cpp featurise binary (g++ -std=c++17 -O2)...\n'
  (
    cd "$prefix/featurise" \
      && g++ -std=c++17 -O2 -ffp-contract=off -pthread featurise.cpp -ldl -o featurise.building \
      && mv -f featurise.building featurise \
      && for _tool in af3-featurise fetch-weights resolve-templates msa-search; do
        ln -sfn featurise "$_tool" || exit 1
      done
  ) || die "colabfold-cpp featurise build failed."
  [[ -x "$prefix/featurise/af3-featurise" ]] || die "Expected executable $prefix/featurise/af3-featurise after build."
  _feat_help="$("$prefix/featurise/af3-featurise" --help 2>&1 || true)"
  grep -q -- '--family' <<< "$_feat_help" || die "Built af3-featurise binary failed smoke check (unexpected output: $_feat_help)."
  mkdir -p "$bin_dir"
  check_dest_safe "$cf_af3_dest" "$cf_af3_dest" "$prefix"
  tmp_shim="$cf_af3_dest.tmp.$$"
  {
    printf '#!/usr/bin/env bash\n# freebindcraft-cf-af3-wrapper\n'
    printf 'export FREEBINDCRAFT_COLABFOLD_CPP_DIR=%q\n' "$prefix"
    if [[ -n "$weights_dir" ]]; then
      printf 'if [[ -z "${LOCALFOLD_WEIGHTS_DIR:-}" ]]; then export LOCALFOLD_WEIGHTS_DIR=%q; fi\n' "$weights_dir"
    fi
    printf 'export PYTHONPATH=%q"${PYTHONPATH:+:$PYTHONPATH}"\n' "$repo_root"
    printf 'exec %q -m functions.mol1_tpu.cli "$@"\n' "$tpu_python"
  } > "$tmp_shim"
  chmod +x "$tmp_shim"
  mv -f "$tmp_shim" "$cf_af3_dest"
  if [[ "$skip_weights" == false ]]; then
    fetch_weights_bin="$prefix/featurise/fetch-weights"
    fetch_cmd=("$fetch_weights_bin")
    [[ -n "$weights_dir" ]] && { mkdir -p "$weights_dir"; fetch_cmd+=("--weights-dir=$weights_dir"); }
    fetch_cmd+=(mol1)
    printf 'Pre-fetching Mol-1 weights via %s...\n' "$fetch_weights_bin"
    "${fetch_cmd[@]}"
  fi
  if [[ ! -x "$cf_af3_dest" ]] || ! verify_cf_af3 "$cf_af3_dest"; then
    env -u LD_LIBRARY_PATH "$cf_af3_dest" --help >&2 || true
    die "Verification failed: '$cf_af3_dest --help' did not report '--model'."
  fi
  printf '\nInstalled cf-af3 (%s, %s@%s + vendored functions/mol1_tpu)\n' \
    "$platform_label" "$repo_name" "$(git -C "$prefix" rev-parse --short HEAD)"
  printf '  Binary:  %s (TPU JAX/Pallas shim)\n' "$cf_af3_dest"
  exit 0
fi

if [[ "$use_pip_cuda_overlay" == true ]]; then
  materialize_pip_cuda_overlay "$pip_nvidia_root" "$cuda_home" "$pip_overlay_nvcc"
  nvcc_dir="$(dirname "$nvcc_bin")"
  case ":$PATH:" in *":$nvcc_dir:"*) ;; *) export PATH="$nvcc_dir:$PATH" ;; esac
fi

printf 'Building cf-af3 (%s: bash build.sh %s)...\n' "$repo_name" "${build_args[*]}"
if ! (cd "$prefix" && bash build.sh "${build_args[@]}"); then
  if [[ -s /tmp/localfold-cuda-build.log ]]; then
    echo "---- /tmp/localfold-cuda-build.log (diagnostics) ----" >&2
    err_lines="$(grep -E 'error:|fatal error:|undefined reference|cannot find|No such file' /tmp/localfold-cuda-build.log | tail -n 50 || true)"
    if [[ -n "$err_lines" ]]; then
      printf '%s\n' "$err_lines" >&2
    else
      tail -n 50 /tmp/localfold-cuda-build.log >&2
    fi
  fi
  die "cf-af3 build failed."
fi
[[ -x "$cf_af3_src" ]] || die "Build finished, but expected executable was not found at $cf_af3_src"

[[ -n "$weights_dir" ]] && mkdir -p "$weights_dir"
if [[ "$skip_weights" == false ]]; then
  fetch_weights_bin="$prefix/cpp/featurise/fetch-weights"
  [[ -x "$fetch_weights_bin" ]] || die "Expected weight fetcher was not built at $fetch_weights_bin (rerun with --skip-weights or inspect the build)."
  fetch_cmd=("$fetch_weights_bin")
  [[ -n "$weights_dir" ]] && fetch_cmd+=("--weights-dir=$weights_dir")
  fetch_cmd+=(mol1)
  printf 'Pre-fetching Mol-1 weights via %s...\n' "$fetch_weights_bin"
  "${fetch_cmd[@]}"
fi

mkdir -p "$bin_dir"
check_dest_safe "$cf_af3_dest" "$cf_af3_src" "$prefix"
install_kind="binary"
if [[ "$cf_af3_src" != "$cf_af3_dest" ]]; then
  if verify_cf_af3 "$cf_af3_src"; then
    rm -f "$cf_af3_dest"; ln -sfn "$cf_af3_src" "$cf_af3_dest"; install_kind="symlink"
  elif [[ "$os_name" == "Linux" && -n "$cuda_lib_dir" ]]; then
    tmp_wrapper="$cf_af3_dest.tmp.$$"
    { printf '#!/usr/bin/env bash\n# freebindcraft-cf-af3-wrapper\n'
      printf 'LD_LIBRARY_PATH=%q"${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" exec %q "$@"\n' "$cuda_lib_dir" "$cf_af3_src"
    } > "$tmp_wrapper"
    chmod +x "$tmp_wrapper"; mv -f "$tmp_wrapper" "$cf_af3_dest"; install_kind="wrapper"
  else
    env -u LD_LIBRARY_PATH "$cf_af3_src" --help >&2 || true
    die "Built cf-af3 failed isolated check ('env -u LD_LIBRARY_PATH $cf_af3_src --help')."
  fi
fi
if [[ ! -x "$cf_af3_dest" ]] || ! verify_cf_af3 "$cf_af3_dest"; then
  env -u LD_LIBRARY_PATH "$cf_af3_dest" --help >&2 || true
  die "Verification failed: '$cf_af3_dest --help' did not report '--model' without LD_LIBRARY_PATH."
fi

printf '\nInstalled cf-af3 (%s, %s@%s)\n' "$platform_label" "$repo_name" "$(git -C "$prefix" rev-parse --short HEAD)"
printf '  Binary:  %s (%s -> %s)\n' "$cf_af3_dest" "$install_kind" "$cf_af3_src"
if [[ "$skip_weights" == true ]]; then
  printf '  Weights: skipped (--skip-weights; %s)\n' "${weights_dir:-~/.cache/localfold on first use}"
elif [[ -n "$weights_dir" ]]; then
  printf '  Weights: %s (export LOCALFOLD_WEIGHTS_DIR="%s")\n' "$weights_dir" "$weights_dir"
else
  printf '  Weights: cached in ~/.cache/localfold (default)\n'
fi
[[ "$bin_dir" == "$repo_root/.local/bin" ]] \
  && printf '  Path:    auto-detected under .local/bin/cf-af3 (or set CF_AF3_BIN="%s")\n' "$cf_af3_dest" \
  || printf '  Path:    export CF_AF3_BIN="%s" (or add "%s" to PATH)\n' "$cf_af3_dest" "$bin_dir"
printf '  Example: %s --settings settings_target/my_target.json --mol1\n' \
  "$([[ "$os_name" == "Darwin" ]] && echo "./run_apple_silicon.sh" || echo "python bindcraft.py")"
printf '  Notice:  colabfold-cuda/metal is Beerware; Mol-1 code is Apache-2.0; weights carry upstream terms (THIRD_PARTY_LICENSES.md).\n'
