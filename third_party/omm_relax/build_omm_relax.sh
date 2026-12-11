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
NVCC_BIN="${OMM_RELAX_NVCC:-nvcc}"
ARCH_SPEC="${OMM_RELAX_ARCHS:-}"
FORCE=0

usage() {
    cat <<'EOF'
Usage: build_omm_relax.sh [OPTIONS]

Options:
  --out=<path>     Output binary path (default: third_party/omm_relax/bin/omm-relax)
  --nvcc=<path>    Path to nvcc (default: nvcc)
  --arch=<arch>    Single CUDA arch (e.g., native, sm_80, sm_89, sm_90, 89)
  --archs=<list>   Comma/space-separated SM list (e.g., "80,86,89,90")
  --force          Rebuild even if cached SHA-256 stamp matches
  -h, --help       Show this help text
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --out=*) OUT_BIN="${1#*=}"; shift ;;
        --out) OUT_BIN="$2"; shift 2 ;;
        --nvcc=*) NVCC_BIN="${1#*=}"; shift ;;
        --nvcc) NVCC_BIN="$2"; shift 2 ;;
        --arch=*) ARCH_SPEC="${1#*=}"; shift ;;
        --arch) ARCH_SPEC="$2"; shift 2 ;;
        --archs=*) ARCH_SPEC="${1#*=}"; shift ;;
        --archs) ARCH_SPEC="$2"; shift 2 ;;
        --force) FORCE=1; shift ;;
        -h|--help) usage; exit 0 ;;
        *)
            echo "Error: unknown argument '$1' (use --help)" >&2
            exit 2
            ;;
    esac
done

if ! command -v "${NVCC_BIN}" >/dev/null 2>&1; then
    echo "Error: CUDA compiler '${NVCC_BIN}' not found on PATH." >&2
    echo "Install the CUDA toolkit (nvcc) or set OMM_RELAX_NVCC=/path/to/nvcc." >&2
    exit 1
fi

# Resolve target CUDA architecture flags.
GENCODE_FLAGS=()
if [[ -z "${ARCH_SPEC}" ]]; then
    if command -v nvidia-smi >/dev/null 2>&1; then
        DETECTED_CAPS="$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | tr -d ' \r' | sort -u | tr '\n' ' ' || true)"
        if [[ -n "${DETECTED_CAPS// /}" ]]; then
            ARCH_SPEC="${DETECTED_CAPS}"
        fi
    fi
fi

if [[ -z "${ARCH_SPEC}" || "${ARCH_SPEC}" == "native" ]]; then
    GENCODE_FLAGS=("-arch=native")
else
    NORMALIZED_LIST="$(printf '%s' "${ARCH_SPEC}" | tr ',;' '  ')"
    MAX_SM=0
    SEEN_SMS=""
    for raw in ${NORMALIZED_LIST}; do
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
        GENCODE_FLAGS+=("-gencode" "arch=compute_${token},code=sm_${token}")
        if (( 10#${token} > MAX_SM )); then
            MAX_SM=$((10#${token}))
        fi
    done
    if [[ ${#GENCODE_FLAGS[@]} -eq 0 ]]; then
        GENCODE_FLAGS=("-arch=native")
    elif (( MAX_SM > 0 )); then
        GENCODE_FLAGS+=("-gencode" "arch=compute_${MAX_SM},code=compute_${MAX_SM}")
    fi
fi

SOURCE_FILES=(
    "${SCRIPT_DIR}/relax_main.cu"
    "${SCRIPT_DIR}/pipeline.h"
    "${SCRIPT_DIR}/cleanup.h"
    "${SCRIPT_DIR}/minimize.h"
    "${SCRIPT_DIR}/violations.h"
    "${SCRIPT_DIR}/lbfgs_gpu.cuh"
    "${SCRIPT_DIR}/relax_gpu.cuh"
    "${SCRIPT_DIR}/relax.h"
    "${SCRIPT_DIR}/amber99sb.inc"
    "${SCRIPT_DIR}/af2_violations.inc"
    "${SCRIPT_DIR}/lbfgs/lbfgs.h"
    "${SCRIPT_DIR}/lbfgs/lbfgs.cpp"
    "${SCRIPT_DIR}/lbfgs/arithmetic_ansi.h"
)

for f in "${SOURCE_FILES[@]}"; do
    if [[ ! -f "${f}" ]]; then
        echo "Error: missing required source file: ${f}" >&2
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

NVCC_VER="$("${NVCC_BIN}" --version 2>&1 | tr '\n' ' ')"
BUILD_STAMP="$({
    printf 'nvcc=%s\nflags=%s\n' "${NVCC_VER}" "${GENCODE_FLAGS[*]}"
    hash_cmd "${SOURCE_FILES[@]}"
} | hash_cmd | awk '{print $1}')"

STAMP_FILE="${OUT_BIN}.sha256"
if [[ "${FORCE}" -eq 0 && -x "${OUT_BIN}" && -f "${STAMP_FILE}" ]]; then
    EXISTING_STAMP="$(cat "${STAMP_FILE}" 2>/dev/null || true)"
    if [[ "${EXISTING_STAMP}" == "${BUILD_STAMP}" ]]; then
        echo "omm-relax is up to date: ${OUT_BIN}"
        exit 0
    fi
fi

mkdir -p "$(dirname "${OUT_BIN}")"
TMP_BIN="${OUT_BIN}.tmp.$$"
cleanup() {
    rm -f "${TMP_BIN}"
}
trap cleanup EXIT

echo "Building omm-relax -> ${OUT_BIN} (${GENCODE_FLAGS[*]})"
"${NVCC_BIN}" \
    -O3 \
    -std=c++17 \
    "${GENCODE_FLAGS[@]}" \
    -I"${SCRIPT_DIR}" \
    -o "${TMP_BIN}" \
    "${SCRIPT_DIR}/relax_main.cu" \
    "${SCRIPT_DIR}/lbfgs/lbfgs.cpp"

chmod +x "${TMP_BIN}"
"${TMP_BIN}" --help >/dev/null
mv -f "${TMP_BIN}" "${OUT_BIN}"
printf '%s\n' "${BUILD_STAMP}" > "${STAMP_FILE}"
echo "Built omm-relax successfully: ${OUT_BIN}"
