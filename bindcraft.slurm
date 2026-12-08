#!/bin/bash
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 4
#SBATCH --partition=gpu
#SBATCH --qos=gpu
#SBATCH --gres=gpu:1
#SBATCH --mem 42gb
#SBATCH --time 72:00:00
#SBATCH --output=bindcraft_%A.log

# Initialise environment and modules (activation script manages pip CUDA library isolation)
CONDA_BASE=$(conda info --base)
source "${CONDA_BASE}/bin/activate" "${CONDA_BASE}/envs/BindCraft"

# For quota-limited home directories or NFS, place the XLA cache on node-local scratch.
# export JAX_COMPILATION_CACHE_DIR="${SLURM_TMPDIR:-/tmp/$USER/jax_xla_cache}"

# alternatively you can source the environment directly
#source /path/to/mambaforge/bin/activate /path/to/mambaforge/envs/BindCraft

# Resolve repository directory (Slurm may spool $0 to /var/spool/slurmd)
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
if [[ ! -f "${SCRIPT_DIR}/bindcraft.py" && -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/bindcraft.py" ]]; then
    SCRIPT_DIR="${SLURM_SUBMIT_DIR}"
fi

# Parsing command line options (forward extra flags such as --backend or --no-fast-kernels)
SETTINGS=""
FILTERS=""
ADVANCED=""
EXTRA_ARGS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        -s|--settings) [[ $# -ge 2 ]] || { echo "Error: missing value for $1" >&2; exit 2; } ; SETTINGS="$2" ; shift 2 ;;
        --settings=*) SETTINGS="${1#*=}" ; shift ;;
        -f|--filters) [[ $# -ge 2 ]] || { echo "Error: missing value for $1" >&2; exit 2; } ; FILTERS="$2" ; shift 2 ;;
        --filters=*) FILTERS="${1#*=}" ; shift ;;
        -a|--advanced) [[ $# -ge 2 ]] || { echo "Error: missing value for $1" >&2; exit 2; } ; ADVANCED="$2" ; shift 2 ;;
        --advanced=*) ADVANCED="${1#*=}" ; shift ;;
        *) EXTRA_ARGS+=("$1") ; shift ;;
    esac
done

# Ensure that SETTINGS is not empty
if [ -z "$SETTINGS" ]; then
    echo "Error: The -s or --settings option is required."
    exit 1
fi

echo "Running the BindCraft pipeline"
CMD=(python -u "${SCRIPT_DIR}/bindcraft.py" --settings "${SETTINGS}")
if [ -n "${FILTERS}" ]; then CMD+=(--filters "${FILTERS}"); fi
if [ -n "${ADVANCED}" ]; then CMD+=(--advanced "${ADVANCED}"); fi
CMD+=("${EXTRA_ARGS[@]}")
"${CMD[@]}"
