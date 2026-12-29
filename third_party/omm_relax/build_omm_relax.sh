#!/usr/bin/env bash
# Build the vendored CUDA Amber99SB relax binary (`omm-relax`) from third_party/omm_relax/.
#
# Usage:
#   bash third_party/omm_relax/build_omm_relax.sh
#   bash third_party/omm_relax/build_omm_relax.sh --arch=sm_89
#   bash third_party/omm_relax/build_omm_relax.sh --archs="80,86,89,90" --out=/path/to/omm-relax
#
# Environment overrides:
#   OMM_RELAX_NVCC   Path to nvcc compiler (default: nvcc)
#   OMM_RELAX_ARCHS  Architecture spec: "native" or list like "80,86,89,90" / "sm_89"
#   OMM_RELAX_OUT    Output binary path (default: third_party/omm_relax/bin/omm-relax)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_BIN="${OMM_RELAX_OUT:-${SCRIPT_DIR}/bin/omm-relax}"
EXPLICIT_NVCC="${OMM_RELAX_NVCC:-}"
NVCC_BIN=""
ARCH_SPEC="${OMM_RELAX_ARCHS:-}"
CUDA_SEARCH_ROOT="${_OMM_RELAX_CUDA_SEARCH_ROOT:-/usr/local}"
FORCE=0
PRINT_NVCC=0

usage() {
    cat <<'EOF'
Usage: build_omm_relax.sh [OPTIONS]

Options:
  --out=<path>     Output binary path (default: third_party/omm_relax/bin/omm-relax)
  --nvcc=<path>    Path to nvcc (default: auto-discover PATH, CONDA_PREFIX, CUDA_HOME, /usr/local/cuda*)
  --arch=<arch>    Single CUDA arch (e.g., native, portable, sm_80, sm_89, sm_90, sm_100, sm_120, 89)
  --archs=<list>   Comma/space-separated SM list or "portable" (e.g., "portable", "portable,103", "80,86,89,90,100,120")
  --print-nvcc     Print the resolved nvcc path and exit (no compilation)
  --force          Rebuild even if cached SHA-256 stamp matches
  -h, --help       Show this help text
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --out=*) OUT_BIN="${1#*=}"; shift ;;
        --out) OUT_BIN="$2"; shift 2 ;;
        --nvcc=*) EXPLICIT_NVCC="${1#*=}"; shift ;;
        --nvcc) EXPLICIT_NVCC="$2"; shift 2 ;;
        --arch=*) ARCH_SPEC="${1#*=}"; shift ;;
        --arch) ARCH_SPEC="$2"; shift 2 ;;
        --archs=*) ARCH_SPEC="${1#*=}"; shift ;;
        --archs) ARCH_SPEC="$2"; shift 2 ;;
        --print-nvcc) PRINT_NVCC=1; shift ;;
        --force) FORCE=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *)
            echo "Error: unknown argument '$1' (use --help)" >&2
            exit 2
            ;;
    esac
done

resolve_realpath() {
    local p="$1"
    if readlink -f "${p}" >/dev/null 2>&1; then
        readlink -f "${p}"
    elif command -v python3 >/dev/null 2>&1; then
        python3 -c 'import os, sys; print(os.path.realpath(sys.argv[1]))' "${p}"
    else
        local dir base
        dir="$(cd "$(dirname "${p}")" 2>/dev/null && pwd -P)" || return 1
        base="$(basename "${p}")"
        printf '%s/%s\n' "${dir}" "${base}"
    fi
}

nvcc_has_headers() {
    local real_nvcc="$1"
    local bin_dir cuda_root h
    bin_dir="$(dirname "${real_nvcc}")"
    cuda_root="$(dirname "${bin_dir}")"
    if [[ -f "${cuda_root}/include/cuda_runtime.h" ]]; then
        return 0
    fi
    if [[ "${cuda_root}" == "/usr" && -f "/usr/include/cuda_runtime.h" ]]; then
        return 0
    fi
    for h in "${cuda_root}"/targets/*/include/cuda_runtime.h; do
        if [[ -f "${h}" ]]; then
            return 0
        fi
    done
    return 1
}

try_auto_nvcc() {
    local cand="$1"
    [[ -n "${cand}" && -f "${cand}" && -x "${cand}" ]] || return 1
    local real_nvcc
    real_nvcc="$(resolve_realpath "${cand}")" || return 1
    [[ -f "${real_nvcc}" && -x "${real_nvcc}" ]] || return 1
    if nvcc_has_headers "${real_nvcc}"; then
        printf '%s\n' "${real_nvcc}"
        return 0
    fi
    return 1
}

PIP_NVIDIA_ROOT=""

discover_pip_nvidia_root_for_omm() {
    local roots=() cand="" py_bin="" root="" inc_dir="" lib_dir=""
    local has_rt_h=0 has_cg_h=0 has_rt_lib=0
    if [[ -n "${_OMM_RELAX_PIP_NVIDIA_ROOT:-}" ]]; then
        IFS=':' read -r -a roots <<< "${_OMM_RELAX_PIP_NVIDIA_ROOT}"
    else
        if [[ -n "${CONDA_PREFIX:-}" ]]; then
            for cand in "${CONDA_PREFIX}"/lib/python*/site-packages/nvidia; do
                [[ -d "${cand}" ]] && roots+=("${cand}")
            done
        fi
        for py_bin in "${CONDA_PREFIX:+${CONDA_PREFIX}/bin/python}" "$(command -v python 2>/dev/null || true)" "$(command -v python3 2>/dev/null || true)"; do
            [[ -n "${py_bin}" && -x "${py_bin}" ]] || continue
            while IFS= read -r cand; do
                [[ -n "${cand}" && -d "${cand}" ]] && roots+=("${cand}")
            done < <("${py_bin}" - <<'PY' 2>/dev/null || true
import importlib.util, os
spec = importlib.util.find_spec("nvidia")
for loc in (getattr(spec, "submodule_search_locations", None) or ()):
    if os.path.isdir(loc):
        print(os.path.realpath(loc))
PY
)
        done
    fi
    for root in "${roots[@]}"; do
        [[ -n "${root}" && -d "${root}" ]] || continue
        has_rt_h=0; has_cg_h=0; has_rt_lib=0
        for inc_dir in "${root}"/*/include; do
            [[ -d "${inc_dir}" ]] || continue
            [[ -f "${inc_dir}/cuda_runtime.h" ]] && has_rt_h=1
            [[ -f "${inc_dir}/cooperative_groups.h" ]] && has_cg_h=1
        done
        for lib_dir in "${root}"/*/lib; do
            [[ -d "${lib_dir}" ]] || continue
            if [[ -f "${lib_dir}/libcudart_static.a" || -f "${lib_dir}/libcudart.so" || -f "${lib_dir}/libcudart.so.12" || -f "${lib_dir}/libcudart.so.13" ]]; then
                has_rt_lib=1
            fi
        done
        if [[ "${has_rt_h}" -eq 1 && "${has_cg_h}" -eq 1 && "${has_rt_lib}" -eq 1 ]]; then
            resolve_realpath "${root}" || printf '%s\n' "${root}"
            return 0
        fi
    done
    return 1
}

discover_pip_cuda_nvcc() {
    local nv_root="" path_rest="" dir="" cand=""
    nv_root="$(discover_pip_nvidia_root_for_omm)" || return 1
    # Pair pip nvidia headers/libs with any executable nvcc (e.g. conda-forge cuda-nvcc-tools)
    path_rest="${PATH:-}"
    while [[ -n "${path_rest}" ]]; do
        if [[ "${path_rest}" == *:* ]]; then
            dir="${path_rest%%:*}"
            path_rest="${path_rest#*:}"
        else
            dir="${path_rest}"
            path_rest=""
        fi
        [[ -n "${dir}" ]] || continue
        if [[ -f "${dir}/nvcc" && -x "${dir}/nvcc" ]]; then
            resolve_realpath "${dir}/nvcc"
            return 0
        fi
    done
    for cand in \
        "${CONDA_PREFIX:+${CONDA_PREFIX}/bin/nvcc}" \
        "${CUDA_HOME:+${CUDA_HOME}/bin/nvcc}" \
        "${CUDA_PATH:+${CUDA_PATH}/bin/nvcc}" \
        "${CUDA_SEARCH_ROOT}/cuda/bin/nvcc" \
        "${nv_root}/cuda_nvcc/bin/nvcc"
    do
        if [[ -n "${cand}" && -f "${cand}" && -x "${cand}" ]]; then
            resolve_realpath "${cand}"
            return 0
        fi
    done
    return 1
}

discover_nvcc() {
    if [[ -n "${EXPLICIT_NVCC}" ]]; then
        if [[ -f "${EXPLICIT_NVCC}" && -x "${EXPLICIT_NVCC}" ]]; then
            printf '%s\n' "${EXPLICIT_NVCC}"
            return 0
        fi
        if command -v "${EXPLICIT_NVCC}" >/dev/null 2>&1; then
            command -v "${EXPLICIT_NVCC}"
            return 0
        fi
        return 1
    fi

    local resolved="" path_rest dir cand
    path_rest="${PATH:-}"
    while [[ -n "${path_rest}" ]]; do
        if [[ "${path_rest}" == *:* ]]; then
            dir="${path_rest%%:*}"
            path_rest="${path_rest#*:}"
        else
            dir="${path_rest}"
            path_rest=""
        fi
        [[ -n "${dir}" ]] || continue
        if resolved="$(try_auto_nvcc "${dir}/nvcc")"; then
            printf '%s\n' "${resolved}"
            return 0
        fi
    done

    for cand in \
        "${CONDA_PREFIX:+${CONDA_PREFIX}/bin/nvcc}" \
        "${CUDA_HOME:+${CUDA_HOME}/bin/nvcc}" \
        "${CUDA_PATH:+${CUDA_PATH}/bin/nvcc}" \
        "${CUDA_SEARCH_ROOT}/cuda/bin/nvcc"
    do
        if resolved="$(try_auto_nvcc "${cand}")"; then
            printf '%s\n' "${resolved}"
            return 0
        fi
    done

    local best_nvcc=""
    local best_maj=-1 best_min=-1 best_patch=-1
    local base ver_part maj min patch
    for dir in "${CUDA_SEARCH_ROOT}"/cuda-*; do
        [[ -d "${dir}" ]] || continue
        resolved="$(try_auto_nvcc "${dir}/bin/nvcc" || true)"
        [[ -n "${resolved}" ]] || continue
        base="${dir##*/}"
        ver_part="${base#cuda-}"
        if [[ "${ver_part}" =~ ^([0-9]+)(\.([0-9]+))?(\.([0-9]+))? ]]; then
            maj=$((10#${BASH_REMATCH[1]}))
            min=$((10#${BASH_REMATCH[3]:-0}))
            patch=$((10#${BASH_REMATCH[5]:-0}))
        else
            maj=0
            min=0
            patch=0
        fi
        if (( maj > best_maj || (maj == best_maj && min > best_min) || (maj == best_maj && min == best_min && patch > best_patch) )); then
            best_maj="${maj}"
            best_min="${min}"
            best_patch="${patch}"
            best_nvcc="${resolved}"
        fi
    done
    if [[ -n "${best_nvcc}" ]]; then
        printf '%s\n' "${best_nvcc}"
        return 0
    fi
    if resolved="$(discover_pip_cuda_nvcc)"; then
        printf '%s\n' "${resolved}"
        return 0
    fi
    return 1
}

if ! NVCC_BIN="$(discover_nvcc)"; then
    if [[ -n "${EXPLICIT_NVCC}" ]]; then
        echo "Error: CUDA compiler '${EXPLICIT_NVCC}' not found or not executable." >&2
    else
        echo "Error: usable CUDA compiler 'nvcc' (with cuda_runtime.h headers) not found on PATH, CONDA_PREFIX, CUDA_HOME, ${CUDA_SEARCH_ROOT}/cuda*, or pip nvidia-cuda-nvcc-cu12." >&2
    fi
    echo "Install the CUDA toolkit (nvcc) or set OMM_RELAX_NVCC=/path/to/nvcc." >&2
    exit 1
fi

if [[ "${PRINT_NVCC}" -eq 1 ]]; then
    printf '%s\n' "${NVCC_BIN}"
    exit 0
fi

PIP_INC_FLAGS=()
PIP_LINK_FLAGS=()
REAL_NVCC_BIN="$(resolve_realpath "${NVCC_BIN}" || printf '%s\n' "${NVCC_BIN}")"
if ! nvcc_has_headers "${REAL_NVCC_BIN}"; then
    # Headerless nvcc (e.g. conda-forge cuda-nvcc-tools) paired with pip nvidia/*/include and nvidia/*/lib.
    CAND_NV_ROOT="$(discover_pip_nvidia_root_for_omm 2>/dev/null || true)"
    if [[ -z "${CAND_NV_ROOT}" ]]; then
        _maybe_root="$(dirname "$(dirname "$(dirname "${REAL_NVCC_BIN}")")")"
        if [[ -d "${_maybe_root}/cuda_runtime/include" ]]; then
            CAND_NV_ROOT="${_maybe_root}"
        fi
    fi
    if [[ -n "${CAND_NV_ROOT}" && -d "${CAND_NV_ROOT}" ]]; then
        PIP_NVIDIA_ROOT="${CAND_NV_ROOT}"
        for inc_dir in "${PIP_NVIDIA_ROOT}"/*/include; do
            [[ -d "${inc_dir}" ]] || continue
            PIP_INC_FLAGS+=("-I${inc_dir}")
            [[ -d "${inc_dir}/cccl" ]] && PIP_INC_FLAGS+=("-I${inc_dir}/cccl")
        done
        RT_LIB_DIR=""
        RT_MODE=""
        RT_SONAME=""
        for lib_dir in "${PIP_NVIDIA_ROOT}/cuda_runtime/lib" "${PIP_NVIDIA_ROOT}"/*/lib; do
            [[ -d "${lib_dir}" ]] || continue
            if [[ -f "${lib_dir}/libcudart_static.a" ]]; then
                RT_LIB_DIR="${lib_dir}"; RT_MODE="static"; break
            elif [[ -f "${lib_dir}/libcudart.so" ]]; then
                RT_LIB_DIR="${lib_dir}"; RT_MODE="shared"; break
            elif [[ -f "${lib_dir}/libcudart.so.13" ]]; then
                RT_LIB_DIR="${lib_dir}"; RT_MODE="soname"; RT_SONAME="libcudart.so.13"; break
            elif [[ -f "${lib_dir}/libcudart.so.12" ]]; then
                RT_LIB_DIR="${lib_dir}"; RT_MODE="soname"; RT_SONAME="libcudart.so.12"; break
            fi
        done
        if [[ "${RT_MODE}" == "static" ]]; then
            PIP_LINK_FLAGS+=("-L${RT_LIB_DIR}")
        elif [[ "${RT_MODE}" == "shared" ]]; then
            PIP_LINK_FLAGS+=("-cudart" "shared" "-L${RT_LIB_DIR}" "-Xlinker" "-rpath,${RT_LIB_DIR}")
        elif [[ "${RT_MODE}" == "soname" ]]; then
            PIP_LINK_FLAGS+=("-cudart" "none" "-L${RT_LIB_DIR}" "-Xlinker" "-rpath,${RT_LIB_DIR}" "-l:${RT_SONAME}")
        fi
    fi
fi

NVCC_VER="$("${NVCC_BIN}" --version 2>&1 | tr '\n' ' ')"

resolve_portable_archs() {
    local maj=0 min=0
    if [[ "${NVCC_VER}" =~ release[[:space:]]+([0-9]+)\.([0-9]+) ]]; then
        maj="${BASH_REMATCH[1]}"
        min="${BASH_REMATCH[2]}"
    fi
    if (( maj > 12 || (maj == 12 && min >= 8) )); then
        printf '%s\n' "80,86,89,90,100,120"
    else
        printf '%s\n' "80,86,89,90"
    fi
}

# Resolve target CUDA architecture flags.
GENCODE_FLAGS=()
META_ARCHS=""
META_PTX_ARCH=""
if [[ -z "${ARCH_SPEC}" ]]; then
    if command -v nvidia-smi >/dev/null 2>&1; then
        DETECTED_CAPS="$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | tr -d ' \r' | sort -u | tr '\n' ' ' || true)"
        if [[ -n "${DETECTED_CAPS// /}" ]]; then
            ARCH_SPEC="${DETECTED_CAPS}"
        fi
    fi
    if [[ -z "${ARCH_SPEC}" ]]; then
        ARCH_SPEC="portable"
    fi
fi

if [[ "${ARCH_SPEC}" == "native" ]]; then
    GENCODE_FLAGS=("-arch=native")
    META_ARCHS="native"
    META_PTX_ARCH="native"
else
    RAW_LIST="$(printf '%s' "${ARCH_SPEC}" | tr ',;' '  ')"
    EXPANDED_LIST=""
    PORTABLE_CACHE=""
    for raw in ${RAW_LIST}; do
        if [[ "${raw}" == "portable" ]]; then
            if [[ -z "${PORTABLE_CACHE}" ]]; then
                PORTABLE_CACHE="$(resolve_portable_archs | tr ',;' '  ')"
            fi
            EXPANDED_LIST="${EXPANDED_LIST} ${PORTABLE_CACHE}"
        else
            EXPANDED_LIST="${EXPANDED_LIST} ${raw}"
        fi
    done

    MAX_SM=0
    SEEN_SMS=""
    ARCH_CSV=""
    for raw in ${EXPANDED_LIST}; do
        token="${raw#sm_}"
        token="${token#compute_}"
        token="${token/./}"
        if ! [[ "${token}" =~ ^[0-9]{2,3}$ ]]; then
            echo "Error: invalid CUDA arch token '${raw}' in '${ARCH_SPEC}'" >&2
            exit 2
        fi
        case " ${SEEN_SMS} " in
            *" ${token} "*) continue ;;
        esac
        SEEN_SMS="${SEEN_SMS} ${token}"
        ARCH_CSV="${ARCH_CSV:+${ARCH_CSV},}${token}"
        GENCODE_FLAGS+=("-gencode" "arch=compute_${token},code=sm_${token}")
        if (( 10#${token} > MAX_SM )); then
            MAX_SM=$((10#${token}))
        fi
    done
    if [[ ${#GENCODE_FLAGS[@]} -eq 0 ]]; then
        GENCODE_FLAGS=("-arch=native")
        META_ARCHS="native"
        META_PTX_ARCH="native"
    elif (( MAX_SM > 0 )); then
        GENCODE_FLAGS+=("-gencode" "arch=compute_${MAX_SM},code=compute_${MAX_SM}")
        META_ARCHS="${ARCH_CSV}"
        META_PTX_ARCH="${MAX_SM}"
    fi
fi

REL_SOURCE_FILES=(
    "relax_main.cu"
    "pipeline.h"
    "cleanup.h"
    "minimize.h"
    "violations.h"
    "lbfgs_gpu.cuh"
    "relax_gpu.cuh"
    "relax.h"
    "amber99sb.inc"
    "af2_violations.inc"
    "lbfgs/lbfgs.h"
    "lbfgs/lbfgs.cpp"
    "lbfgs/arithmetic_ansi.h"
)

for rel in "${REL_SOURCE_FILES[@]}"; do
    if [[ ! -f "${SCRIPT_DIR}/${rel}" ]]; then
        echo "Error: missing required source file: ${SCRIPT_DIR}/${rel}" >&2
        exit 1
    fi
done

hash_cmd() {
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum "$@"
    elif command -v shasum >/dev/null 2>&1; then
        shasum -a 256 "$@"
    else
        cat "$@" | cksum
    fi
}

SOURCES_SHA256="$({
    for rel in "${REL_SOURCE_FILES[@]}"; do
        h="$(hash_cmd "${SCRIPT_DIR}/${rel}" | awk '{print $1}')"
        printf '%s %s\n' "${rel}" "${h}"
    done
} | hash_cmd | awk '{print $1}')"

BUILD_STAMP="$({
    printf 'nvcc=%s\nflags=%s\npip_inc=%s\npip_link=%s\nsources=%s\n' \
        "${NVCC_VER}" "${GENCODE_FLAGS[*]}" "${PIP_INC_FLAGS[*]:-}" "${PIP_LINK_FLAGS[*]:-}" "${SOURCES_SHA256}"
} | hash_cmd | awk '{print $1}')"

STAMP_FILE="${OUT_BIN}.sha256"
META_FILE="${OUT_BIN}.meta"
write_meta() {
    local dst="$1"
    printf 'sources_sha256=%s\narchs=%s\nptx_arch=%s\n' \
        "${SOURCES_SHA256}" "${META_ARCHS}" "${META_PTX_ARCH}" > "${dst}"
}

if [[ "${FORCE}" -eq 0 && -x "${OUT_BIN}" && -f "${STAMP_FILE}" ]]; then
    EXISTING_STAMP="$(cat "${STAMP_FILE}" 2>/dev/null || true)"
    if [[ "${EXISTING_STAMP}" == "${BUILD_STAMP}" ]]; then
        if [[ ! -f "${META_FILE}" && -w "$(dirname "${OUT_BIN}")" ]]; then
            TMP_META="${META_FILE}.tmp.$$"
            write_meta "${TMP_META}" && mv -f "${TMP_META}" "${META_FILE}" || rm -f "${TMP_META}"
        fi
        echo "omm-relax is up to date: ${OUT_BIN}"
        exit 0
    fi
fi

mkdir -p "$(dirname "${OUT_BIN}")"
TMP_BIN="${OUT_BIN}.tmp.$$"
TMP_STAMP="${STAMP_FILE}.tmp.$$"
TMP_META="${META_FILE}.tmp.$$"
cleanup() {
    rm -f "${TMP_BIN}" "${TMP_STAMP}" "${TMP_META}"
}
trap cleanup EXIT

echo "Building omm-relax -> ${OUT_BIN} (${GENCODE_FLAGS[*]})"
"${NVCC_BIN}" \
    -O3 \
    -std=c++17 \
    "${GENCODE_FLAGS[@]}" \
    "${PIP_INC_FLAGS[@]}" \
    -I"${SCRIPT_DIR}" \
    -o "${TMP_BIN}" \
    "${SCRIPT_DIR}/relax_main.cu" \
    "${SCRIPT_DIR}/lbfgs/lbfgs.cpp" \
    "${PIP_LINK_FLAGS[@]}"

chmod +x "${TMP_BIN}"
env -u LD_LIBRARY_PATH "${TMP_BIN}" --help >/dev/null
printf '%s\n' "${BUILD_STAMP}" > "${TMP_STAMP}"
write_meta "${TMP_META}"
mv -f "${TMP_BIN}" "${OUT_BIN}"
mv -f "${TMP_STAMP}" "${STAMP_FILE}"
mv -f "${TMP_META}" "${META_FILE}"
echo "Built omm-relax successfully: ${OUT_BIN}"
