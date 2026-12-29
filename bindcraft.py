# Portions Copyright (c) 2024 Martin Pacesa (MIT License; see THIRD_PARTY_LICENSES.md).
# Modifications and additions Copyright (c) 2026 Ariax Bio, LLC.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2

####################################
###################### BindCraft Run
####################################
### Import lightweight stdlib dependencies first (coordinator avoids importing JAX/GPU)
import argparse
import atexit
import gc
import importlib.util
import json
import logging
import math
import os
import signal
import subprocess
import sys
import threading
import time
_PROCESS_START_MONO_NS = time.monotonic_ns()
import warnings
try:
    import resource  # POSIX-only; used to raise RLIMIT_NOFILE (ulimit -n)
except Exception:
    resource = None

_BINDCRAFT_ROOT = os.path.dirname(os.path.realpath(__file__))
if _BINDCRAFT_ROOT not in sys.path:
    sys.path.insert(0, _BINDCRAFT_ROOT)

import bindcraft_stdlib as _bindcraft_stdlib


def _load_stdlib_module(module_name, relative_path):
    """Load a pure-stdlib helper module without triggering functions/__init__.py."""
    return _bindcraft_stdlib.load_stdlib_module(module_name, relative_path, repo_root=_BINDCRAFT_ROOT)


_campaign_state_mod = _load_stdlib_module(
    "_bindcraft_campaign_state", os.path.join("functions", "campaign_state.py")
)
_contracts_mod = _load_stdlib_module(
    "_bindcraft_contracts", os.path.join("functions", "contracts.py")
)
_mol1_mod = _bindcraft_stdlib.load_mol1_utils(repo_root=_BINDCRAFT_ROOT)
_design_workers_mod = _load_stdlib_module(
    "_bindcraft_design_workers", os.path.join("functions", "design_workers.py")
)
_telemetry_mod = _load_stdlib_module(
    "_bindcraft_telemetry_utils", os.path.join("functions", "telemetry_utils.py")
)

def _bump_open_files_limit(min_soft=65536):
    """Attempt to raise the soft RLIMIT_NOFILE up to min_soft (not above hard)."""
    if resource is None:
        print("Warning: 'resource' module not available; cannot adjust open files limit.")
        return
    try:
        soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
        desired_soft = min(max(soft, int(min_soft)), hard if hard != resource.RLIM_INFINITY else max(soft, int(min_soft)))
        if desired_soft > soft:
            resource.setrlimit(resource.RLIMIT_NOFILE, (desired_soft, hard))
            print(f"Adjusted open files soft limit: {soft} -> {desired_soft} (hard={hard})")
        else:
            print(f"Open files limits OK (soft={soft}, hard={hard})")
    except Exception as e:
        print(f"Warning: Unable to adjust open files limit: {e}")

# Raise file descriptor soft limit early to avoid 'Too many open files'
_bump_open_files_limit(min_soft=65536)

# Defer GPU availability check until after CLI/interactive handling

def ensure_binaries_executable(use_pyrosetta=True):
    """Ensure all required binaries in functions/ are executable."""
    bindcraft_folder = os.path.dirname(os.path.realpath(__file__))
    functions_dir = os.path.join(bindcraft_folder, "functions")
    
    # Always needed binaries
    binaries = ["dssp", "sc", "FASPR"]
    
    # Only add DAlphaBall.gcc if using PyRosetta
    if use_pyrosetta:
        binaries.append("DAlphaBall.gcc")
    
    for binary in binaries:
        binary_path = os.path.join(functions_dir, binary)
        if os.path.isfile(binary_path):
            try:
                # Check if already executable
                if not os.access(binary_path, os.X_OK):
                    # Make executable
                    current_mode = os.stat(binary_path).st_mode
                    os.chmod(binary_path, current_mode | 0o755)
                    print(f"Made {binary} executable")
            except Exception as e:
                print(f"Warning: Failed to make {binary} executable: {e}")

# Defer binary chmod until scientific execution (skip in --finalize-only and coordinator)

######################################
### parse input paths and interactive mode
parser = argparse.ArgumentParser(description='Script to run BindCraft binder design.')

parser.add_argument('--settings', '-s', type=str, required=False,
                    help='Path to the basic settings.json file. If omitted in a TTY, interactive mode is used.')
parser.add_argument('--filters', '-f', type=str, default='./settings_filters/default_filters.json',
                    help='Path to the filters.json file used to filter design. If not provided, default will be used.')
parser.add_argument('--advanced', '-a', type=str, default='./settings_advanced/default_4stage_multimer.json',
                    help='Path to the advanced.json file with additional design settings. If not provided, default will be used.')
parser.add_argument('--no-pyrosetta', action='store_true',
                    help='Exclude PyRosetta; prefer tmol when available, then OpenMM/FASPR')
parser.add_argument('--backend', type=str, default=None,
                    choices=['pyrosetta', 'openmm', 'tmol'],
                    help='Relaxation and scoring backend (pyrosetta, openmm, or tmol; default: pyrosetta if installed, else tmol if installed, else openmm)')
parser.add_argument('--relax-backend', type=str, default=None,
                    choices=['auto', 'backend', 'legacy', 'omm-cuda'],
                    help='Relaxation engine (auto, omm-cuda, legacy, or backend; default: auto -> omm-cuda on Linux NVIDIA GPUs for --backend openmm, native relaxation for pyrosetta/tmol; env: BINDCRAFT_RELAX_BACKEND)')
parser.add_argument('--trajectory-relax-backend', type=str, default=None,
                    choices=['backend', 'legacy', 'omm-cuda'],
                    help='Pre-MPNN trajectory relaxation override (legacy, backend, or omm-cuda; inherits resolved --relax-backend when omitted; env: BINDCRAFT_TRAJECTORY_RELAX_BACKEND)')
parser.add_argument('--early-filter-prune', action='store_true',
                    help='Opt in to mathematically provable early pruning of unreachable multi-model validation averages (env: BINDCRAFT_EARLY_FILTER_PRUNE=1; default off to preserve full CSV rows)')
parser.add_argument('--early-exit', type=str, default=None,
                    choices=['off', 'shadow', 'safe', 'balanced'],
                    help='Empirical trajectory early-exit mode: safe (default; single Step-75 + beta protect), balanced (5-gate guarded), shadow (log-only), or off; env: BINDCRAFT_EARLY_EXIT')
parser.add_argument('--pyrosetta-workers', type=str, default=None,
                    help='Persistent spawned CPU worker count for async PyRosetta relax/scoring: "auto" (default on Linux CUDA; scales up to a full MPNN wave on high-CPU/RAM hosts), 0 (synchronous), or positive integer (env: BINDCRAFT_PYROSETTA_WORKERS)')
parser.add_argument('--screen-all-mpnn', action=argparse.BooleanOptionalAction, default=None,
                    help='Screen all ProteinMPNN variants on each backbone instead of stopping at the first max_mpnn_sequences passers (default: on with --mol1, off otherwise; pass --no-screen-all-mpnn with --mol1 for validate-only mode; env: BINDCRAFT_SCREEN_ALL_MPNN)')
parser.add_argument('--max-attempts', type=int, default=None,
                    help='Stop after this many new trajectories, including rejected ones')
parser.add_argument('--trajectory-cache', action=argparse.BooleanOptionalAction, default=None,
                    help=argparse.SUPPRESS)
parser.add_argument('--attempts-per-length', type=int, default=None,
                    help=argparse.SUPPRESS)
parser.add_argument('--accepted-per-length', type=int, default=None,
                    help=argparse.SUPPRESS)
parser.add_argument('--seed', type=int, default=None,
                    help='Seed trajectory length/model sampling for reproducible local checks')
parser.add_argument('--verbose', action='store_true',
                    help='Enable detailed timing/progress logs')
parser.add_argument('--debug-pdbs', action='store_true',
                    help='Write intermediate debug PDBs during OpenMM relax (deconcat, PDBFixer, post-initial-relax, post-FASPR)')
parser.add_argument('--plots', action='store_true',
                    help='Enable saving design trajectory plots (default: off; overrides advanced settings)')
parser.add_argument('--no-plots', action='store_true',
                    help='Disable saving design trajectory plots (default; overrides advanced settings)')
parser.add_argument('--animations', action='store_true',
                    help='Enable saving design animations (default: off; overrides advanced settings)')
parser.add_argument('--no-animations', action='store_true',
                    help='Disable saving design animations (default; overrides advanced settings)')
parser.add_argument('--interactive', action='store_true',
                    help='Force interactive mode to collect target settings and options')
parser.add_argument('--rank-by', type=str, default=None,
                    choices=['i_pTM', 'ipSAE', 'mol1'],
                    help='Metric to rank final designs by (default: i_pTM, or mol1 when --mol1 is enabled)')
parser.add_argument('--mol1', action='store_true', default=False,
                    help='Opt-in Mol-1 orthogonal co-folding via native cf-af3 --model=mol1: compares all filter-passing variants per backbone and keeps the best max_mpnn_sequences (defaults --rank-by to mol1 and --screen-all-mpnn on)')
parser.add_argument('--mol1-pool', type=str, default=None,
                    help='Optional per-backbone cap on filter-passing variants compared with Mol-1 ("all", "off", or integer between max_mpnn_sequences and num_seqs; default: "all" when --mol1 is active; env: BINDCRAFT_MOL1_POOL)')
parser.add_argument('--mol1-recycles', type=int, default=19,
                    help='Trunk recycles passed to cf-af3 --recycles (N+1 passes; default: 19 = 20 passes)')
parser.add_argument('--mol1-samples', type=int, default=5,
                    help='Diffusion samples per design for Mol-1 validation (default: 5)')
parser.add_argument('--mol1-max-rmsd', type=float, default=None,
                    help='Epitope-aligned binder interface backbone RMSD (iB-RMSD) ceiling in Angstroms for Mol-1 pose agreement (<= 0 disables pose gate; default: 2.5)')
parser.add_argument('--mol1-pose-gate', dest='mol1_pose_gate', action=argparse.BooleanOptionalAction, default=None,
                    help='Enable or disable the Mol-1 epitope-aligned interface pose gate (default: on; steric clash veto remains active)')
parser.add_argument('--mol1-no-msa', '--no-msa', dest='mol1_no_msa', action='store_true', default=False,
                    help='Disable target-only ColabFold MSA search for Mol-1 (no target sequences sent; uses target template)')
parser.add_argument('--mol1-msa-server', type=str, default=None,
                    help='Custom MMseqs2 / ColabFold MSA server URL (env: BINDCRAFT_MOL1_MSA_SERVER, COLABFOLD_MSA_SERVER)')
parser.add_argument('--mol1-bin', type=str, default=None,
                    help='Explicit path to native cf-af3 binary (env: CF_AF3_BIN)')
parser.add_argument('--mol1-weights-dir', type=str, default=None,
                    help='Directory containing Mol-1 weights passed to cf-af3 --weights-dir (env: LOCALFOLD_WEIGHTS_DIR)')
parser.add_argument('--mol1-force', action='store_true', default=False,
                    help='Recompute cached Mol-1 predictions instead of reusing valid Mol1/ outputs')
parser.add_argument('--auto-multi-gpu', action=argparse.BooleanOptionalAction, default=None,
                    help='Automatically fan out design workers across visible GPUs (default: on; --no-auto-multi-gpu keeps one process)')
parser.add_argument('--gpu-ids', type=str, default=None,
                    help='Comma-separated visible GPU indices or UUIDs to use, or "all" (env: BINDCRAFT_GPU_IDS)')
parser.add_argument('--design-workers', type=int, default=None,
                    help='Cap total concurrent design workers across the allocation (env: BINDCRAFT_DESIGN_WORKERS)')
parser.add_argument('--workers-per-gpu', type=str, default=None,
                    help='Concurrent design workers per GPU card: positive integer or "auto" (default: 1; env: BINDCRAFT_WORKERS_PER_GPU)')
parser.add_argument('--max-workers-per-gpu', type=int, default=None,
                    help='Maximum concurrent design workers per GPU card when packing (default: 8; env: BINDCRAFT_MAX_WORKERS_PER_GPU)')
parser.add_argument('--worker-launch-stagger', type=float, default=None,
                    help='Seconds to stagger launches sharing a GPU card (default: 20 when sharing a GPU, 0 otherwise; env: BINDCRAFT_WORKER_LAUNCH_STAGGER)')
parser.add_argument('--gpu-memory-cap', type=str, default=None,
                    help='Total device memory occupancy cap per GPU: "auto" (0.85 CUDA, 0.75 Apple Silicon) or float in (0, 1] (env: BINDCRAFT_GPU_MEMORY_CAP)')
parser.add_argument('--finalize-only', action='store_true',
                    help='Run single-owner ranking and update .campaign_state.json for an existing output directory without launching GPU design')
parser.add_argument('--warmup-only', action='store_true',
                    help='Pre-compile design, validation, and base MPNN XLA shapes into the persistent compilation cache and exit without running a campaign')
parser.add_argument('--no-fast-kernels', action='store_true',
                    help='Disable accelerated CUDA/TPU/Metal AF2 kernels and use stock ColabDesign ops')
parser.add_argument('--kernel-backend', type=str, default=None,
                    choices=['auto', 'ariax', 'legacy', 'off'],
                    help='Accelerated AF2 kernel backend: auto (default; ariax-formers native CUDA/TPU engine when supported with automatic legacy fallback on B200/sm_100a or Metal fbc7), ariax (require ariax-formers), legacy (v2.8 cuEquivariance/Pallas/Metal stack), or off (env: FREEBINDCRAFT_KERNEL_BACKEND)')

args = parser.parse_args()
if args.backend == 'pyrosetta' and args.no_pyrosetta:
    parser.error('--backend pyrosetta cannot be combined with --no-pyrosetta')
if args.plots and args.no_plots:
    parser.error('--plots cannot be combined with --no-plots')
if args.animations and args.no_animations:
    parser.error('--animations cannot be combined with --no-animations')
if args.finalize_only and args.warmup_only:
    parser.error('--finalize-only cannot be combined with --warmup-only')
if args.max_attempts is not None and args.max_attempts < 1:
    parser.error('--max-attempts must be positive')
if args.attempts_per_length is not None and args.attempts_per_length < 1:
    parser.error('--attempts-per-length must be positive')
if args.accepted_per_length is not None and args.accepted_per_length < 1:
    parser.error('--accepted-per-length must be positive')
if args.design_workers is not None and args.design_workers < 1:
    parser.error('--design-workers must be positive')
if args.max_workers_per_gpu is not None and args.max_workers_per_gpu < 1:
    parser.error('--max-workers-per-gpu must be positive')
if args.worker_launch_stagger is not None and (
    args.worker_launch_stagger != args.worker_launch_stagger
    or args.worker_launch_stagger in (float('inf'), float('-inf'))
    or args.worker_launch_stagger < 0
):
    parser.error('--worker-launch-stagger must be a finite non-negative number')
if args.workers_per_gpu is not None:
    if str(args.workers_per_gpu).strip().lower() != 'auto':
        try:
            _wpg_val = int(args.workers_per_gpu)
        except ValueError:
            parser.error("--workers-per-gpu must be a positive integer or 'auto'")
        if _wpg_val < 1:
            parser.error("--workers-per-gpu must be a positive integer or 'auto'")
if args.gpu_memory_cap is not None:
    if str(args.gpu_memory_cap).strip().lower() != 'auto':
        try:
            _gmc_val = float(args.gpu_memory_cap)
        except ValueError:
            parser.error("--gpu-memory-cap must be 'auto' or a finite number in (0, 1]")
        if (
            _gmc_val != _gmc_val
            or _gmc_val in (float('inf'), float('-inf'))
            or _gmc_val <= 0.0
            or _gmc_val > 1.0
        ):
            parser.error("--gpu-memory-cap must be 'auto' or a finite number in (0, 1]")
if args.pyrosetta_workers is not None:
    if str(args.pyrosetta_workers).strip().lower() != 'auto':
        try:
            _pw_val = int(args.pyrosetta_workers)
        except ValueError:
            parser.error("--pyrosetta-workers must be 'auto' or a non-negative integer")
        if _pw_val < 0:
            parser.error("--pyrosetta-workers must be 'auto' or a non-negative integer")
if args.mol1_recycles < 0:
    parser.error('--mol1-recycles must be non-negative')
if args.mol1_samples < 1:
    parser.error('--mol1-samples must be positive')
if args.mol1_max_rmsd is not None and (
    args.mol1_max_rmsd != args.mol1_max_rmsd
    or args.mol1_max_rmsd in (float('inf'), float('-inf'))
):
    parser.error('--mol1-max-rmsd must be a finite number')
if args.mol1_pose_gate is False and args.mol1_max_rmsd is not None and args.mol1_max_rmsd > 0.0:
    parser.error('--no-mol1-pose-gate cannot be combined with a positive --mol1-max-rmsd')
if args.rank_by is None:
    args.rank_by = 'mol1' if args.mol1 else 'i_pTM'
elif args.rank_by == 'mol1':
    args.mol1 = True
if args.seed is not None:
    _requested_seed = args.seed
else:
    _requested_seed = None
if args.no_fast_kernels and args.kernel_backend in ('ariax', 'legacy'):
    parser.error(f'--no-fast-kernels cannot be combined with --kernel-backend {args.kernel_backend}')
if args.kernel_backend:
    os.environ['FREEBINDCRAFT_KERNEL_BACKEND'] = args.kernel_backend
if args.no_fast_kernels or args.kernel_backend == 'off':
    os.environ['FREEBINDCRAFT_CUDA_FAST_KERNELS'] = '0'
    os.environ['FREEBINDCRAFT_METAL_FAST_KERNELS'] = '0'
    os.environ['FREEBINDCRAFT_TPU_FAST_KERNELS'] = '0'
    if args.no_fast_kernels and not args.kernel_backend:
        os.environ['FREEBINDCRAFT_KERNEL_BACKEND'] = 'off'

def _isatty_stdin():
    try:
        return sys.stdin.isatty()
    except Exception:
        return False

def _input_with_default(prompt_text, default_value=None):
    if default_value is None:
        return input(prompt_text).strip()
    resp = input(f"{prompt_text} ").strip()
    return resp if resp else default_value

def _yes_no(prompt_text, default_yes=False):
    default_hint = 'Y/n' if default_yes else 'y/N'
    resp = input(f"{prompt_text} ({default_hint}): ").strip().lower()
    if resp == '':
        return default_yes
    return resp in ('y', 'yes')

def _list_json_choices(folder_path):
    try:
        entries = [f for f in os.listdir(folder_path) if f.endswith('.json') and not f.startswith('.')]
    except Exception:
        entries = []
    entries.sort()
    # return list of (display_name_without_ext, abspath)
    return [(os.path.splitext(f)[0], os.path.join(folder_path, f)) for f in entries]

def _probe_pyrosetta_available():
    """Lightweight stdlib probe for interactive default backend selection."""
    try:
        return importlib.util.find_spec("pyrosetta") is not None
    except Exception:
        return False


def _resolve_tmol_python_cli():
    """Match functions/tmol_utils.py:resolve_tmol_python() using stdlib only."""
    env_py = os.environ.get("TMOL_PYTHON", "").strip()
    if env_py and os.path.isfile(env_py) and os.access(env_py, os.X_OK):
        return env_py
    prefix = os.environ.get("CONDA_PREFIX", "").strip()
    if prefix:
        cand = os.path.join(prefix, "tmol-venv", "bin", "python")
        if os.path.isfile(cand) and os.access(cand, os.X_OK):
            return cand
    return sys.executable


def _probe_tmol_available():
    """Lightweight stdlib probe matching functions/tmol_utils.py:is_tmol_available()."""
    py_exe = _resolve_tmol_python_cli()
    try:
        # Compare abspath (not realpath): venv symlinks share realpath with their
        # base interpreter while loading distinct site-packages via pyvenv.cfg.
        if os.path.abspath(py_exe) == os.path.abspath(sys.executable):
            return (
                importlib.util.find_spec("tmol") is not None
                and importlib.util.find_spec("torch") is not None
            )
        proc = subprocess.run(
            [py_exe, "-c", "import importlib.util, sys; sys.exit(0 if (importlib.util.find_spec('tmol') and importlib.util.find_spec('torch')) else 1)"],
            capture_output=True,
            timeout=10.0,
            check=False,
        )
        return proc.returncode == 0
    except Exception:
        return False


def _resolve_cli_backend(requested_backend, no_pyrosetta, *, pyrosetta_avail, tmol_avail):
    if requested_backend in ("tmol", "openmm"):
        return requested_backend
    if pyrosetta_avail and not no_pyrosetta:
        return "pyrosetta"
    return "tmol" if tmol_avail else "openmm"


def _prompt_interactive_and_prepare_args(args):
    base_dir = os.path.dirname(os.path.realpath(__file__))
    filters_dir = os.path.join(base_dir, 'settings_filters')
    advanced_dir = os.path.join(base_dir, 'settings_advanced')

    print("\nBindCraft Interactive Setup\n")

    while True:
        # Design type selection
        print("Design type:")
        print("1. Miniprotein (31+ aa)")
        print("2. Peptide (8-30 aa)")
        dtype_choice = _input_with_default("Choose design type (press Enter for Miniprotein):", "")
        is_peptide = (dtype_choice.strip() == '2')

        # Required inputs
        project_name = _input_with_default("Enter project/binder name:", None)
        while not project_name:
            print("Project name is required.")
            project_name = _input_with_default("Enter project/binder name:", None)

        # Require a valid existing PDB file path; re-prompt until valid
        while True:
            pdb_raw = _input_with_default("Enter path to PDB file:", None)
            if not pdb_raw:
                print("PDB path is required.")
                continue
            candidate = os.path.abspath(os.path.expanduser(pdb_raw))
            if os.path.isfile(candidate):
                pdb_path = candidate
                break
            print(f"Error: No PDB file found at '{candidate}'. Please re-enter.")

        output_dir = _input_with_default("Enter output directory:", os.path.join(os.getcwd(), f"{project_name}_bindcraft_out"))
        output_dir = os.path.abspath(os.path.expanduser(output_dir))
        os.makedirs(output_dir, exist_ok=True)

        chains = _input_with_default("Enter target chains (e.g., A or A,B):", "A")
        hotspots = _input_with_default("Enter hotspot residue(s) for BindCraft to target. Use format: chain letter + residue numbers (e.g., 'A1,B20-25'). Leave empty for no preference:", "")

        if is_peptide:
            lengths_prompt_default = "8 25"
            lengths_input = _input_with_default("Enter peptide min and max lengths (8-30) separated by space or comma (default 8 25):", lengths_prompt_default)
        else:
            lengths_prompt_default = "65 150"
            lengths_input = _input_with_default("Enter miniprotein min and max lengths separated by space or comma (min>=31, default 65 150):", lengths_prompt_default)
        try:
            normalized = lengths_input.replace(',', ' ').split()
            min_len_val, max_len_val = int(normalized[0]), int(normalized[1])
        except Exception:
            if is_peptide:
                min_len_val, max_len_val = 8, 25
            else:
                min_len_val, max_len_val = 65, 150
        if is_peptide:
            # Clamp within [8,30]
            min_len_val = max(8, min(min_len_val, 30))
            max_len_val = max(8, min(max_len_val, 30))
            if min_len_val > max_len_val:
                min_len_val, max_len_val = max_len_val, min_len_val
        else:
            # Enforce min >= 31; ensure order
            if min_len_val < 31:
                min_len_val = 31
            if max_len_val < min_len_val:
                max_len_val = min_len_val
        lengths = [min_len_val, max_len_val]

        num_designs_str = _input_with_default("Enter number of final designs (default 100):", "100")
        try:
            num_designs = int(num_designs_str)
        except Exception:
            num_designs = 100

        # List choices
        print("\nAvailable filter settings:")
        filter_choices_all = _list_json_choices(filters_dir)
        name_to_filter = {name: path for name, path in filter_choices_all}
        if is_peptide:
            filter_order = ['peptide_filters', 'peptide_relaxed_filters', 'no_filters']
            default_filter_name = 'peptide_filters'
        else:
            filter_order = ['default_filters', 'relaxed_filters', 'no_filters']
            default_filter_name = 'default_filters'
        ordered_filters = [(name, name_to_filter[name]) for name in filter_order if name in name_to_filter]
        for i, (name, _) in enumerate(ordered_filters, 1):
            print(f"{i}. {name}")
        filter_idx = _input_with_default(f"Choose filter (press Enter for {default_filter_name}):", "")
        if filter_idx:
            try:
                filter_idx_int = int(filter_idx)
                selected_filter = ordered_filters[filter_idx_int - 1][1]
            except Exception:
                selected_filter = name_to_filter.get(default_filter_name, os.path.join(filters_dir, f"{default_filter_name}.json"))
        else:
            selected_filter = name_to_filter.get(default_filter_name, os.path.join(filters_dir, f"{default_filter_name}.json"))

        print("\nAvailable advanced settings:")
        advanced_choices_all = _list_json_choices(advanced_dir)
        name_to_adv = {name: path for name, path in advanced_choices_all}
        if is_peptide:
            adv_order = [
                'peptide_3stage_multimer',
                'peptide_3stage_multimer_mpnn',
                'peptide_3stage_multimer_flexible',
                'peptide_3stage_multimer_mpnn_flexible'
            ]
            default_adv_name = 'peptide_3stage_multimer'
        else:
            adv_order = [
                'default_4stage_multimer',
                'default_4stage_multimer_mpnn',
                'default_4stage_multimer_flexible',
                'default_4stage_multimer_hardtarget',
                'default_4stage_multimer_flexible_hardtarget',
                'default_4stage_multimer_mpnn_flexible',
                'default_4stage_multimer_mpnn_hardtarget',
                'default_4stage_multimer_mpnn_flexible_hardtarget',
                'betasheet_4stage_multimer',
                'betasheet_4stage_multimer_mpnn',
                'betasheet_4stage_multimer_flexible',
                'betasheet_4stage_multimer_hardtarget',
                'betasheet_4stage_multimer_flexible_hardtarget',
                'betasheet_4stage_multimer_mpnn_flexible',
                'betasheet_4stage_multimer_mpnn_hardtarget',
                'betasheet_4stage_multimer_mpnn_flexible_hardtarget'
            ]
            default_adv_name = 'default_4stage_multimer'
        ordered_adv = [(name, name_to_adv[name]) for name in adv_order if name in name_to_adv]
        for i, (name, _) in enumerate(ordered_adv, 1):
            print(f"{i}. {name}")
        advanced_idx = _input_with_default(f"Choose advanced (press Enter for {default_adv_name}):", "")
        if advanced_idx:
            try:
                advanced_idx_int = int(advanced_idx)
                selected_advanced = ordered_adv[advanced_idx_int - 1][1]
            except Exception:
                selected_advanced = name_to_adv.get(default_adv_name, os.path.join(advanced_dir, f"{default_adv_name}.json"))
        else:
            selected_advanced = name_to_adv.get(default_adv_name, os.path.join(advanced_dir, f"{default_adv_name}.json"))

        # Toggles
        verbose = _yes_no("Enable verbose output?", default_yes=False)
        plots_on = _yes_no("Enable saving plots?", default_yes=False)
        animations_on = _yes_no("Enable saving animations?", default_yes=False)
        print("\nScoring/relaxation backend:")
        if not args.no_pyrosetta:
            print("1. pyrosetta (Rosetta FastRelax & InterfaceAnalyzer)")
        print("2. openmm (FASPR + GPU Amber99SB omm-cuda on Linux NVIDIA GPUs, or legacy OpenMM + FASPR; Biopython/FreeSASA/sc-rs scoring)")
        print("3. tmol (PyTorch/tmol FastRelax & scoring + OpenMM/Biopython/sc-rs fallbacks)")
        if args.backend:
            default_engine = args.backend
        else:
            _pyro_avail = False if args.no_pyrosetta else _probe_pyrosetta_available()
            _tmol_avail_wiz = False if _pyro_avail else _probe_tmol_available()
            default_engine = _resolve_cli_backend(
                None, args.no_pyrosetta,
                pyrosetta_avail=_pyro_avail, tmol_avail=_tmol_avail_wiz,
            )
        backend_default = {"pyrosetta": "1", "openmm": "2", "tmol": "3"}[default_engine]
        backend_choice = _input_with_default(f"Choose backend (press Enter for {backend_default}):", backend_default).strip().lower()
        backend_map = {'2': 'openmm', 'openmm': 'openmm',
                       '3': 'tmol', 'tmol': 'tmol'}
        if not args.no_pyrosetta:
            backend_map.update({'1': 'pyrosetta', 'pyrosetta': 'pyrosetta'})
        selected_backend = backend_map.get(backend_choice, backend_map[backend_default])
        run_with_pyrosetta = (selected_backend == 'pyrosetta')

        # Only ask about debug PDbs when using OpenMM relax
        debug_pdbs = False
        if selected_backend == 'openmm':
            debug_pdbs = _yes_no("Write intermediate debug PDBs during OpenMM relax?", default_yes=False)

        # Ranking method selection
        print("\nRanking method for final designs:")
        print("1. i_pTM (interface predicted TM-score)")
        print("2. ipSAE (interface predicted Structural Alignment Error)")
        print("3. mol1 (Mol-1 co-folding: compares all filter-passing variants per backbone and keeps top designs; fetches target-only MSA unless --no-msa)")
        _rank_default_name = args.rank_by if args.rank_by in ('i_pTM', 'ipSAE', 'mol1') else ('mol1' if args.mol1 else 'i_pTM')
        _rank_default_num = {'i_pTM': '1', 'ipSAE': '2', 'mol1': '3'}[_rank_default_name]
        rank_choice = _input_with_default(
            f"Choose ranking method (press Enter for {_rank_default_name}):", _rank_default_num
        ).strip().lower()
        rank_by_metric = {
            '1': 'i_pTM', 'i_ptm': 'i_pTM',
            '2': 'ipSAE', 'ipsae': 'ipSAE',
            '3': 'mol1', 'mol1': 'mol1',
        }.get(rank_choice, _rank_default_name)
        if rank_by_metric == 'mol1' and _mol1_mod.resolve_cf_af3_binary(getattr(args, "mol1_bin", None)) is None:
            print(
                "Warning: native `cf-af3` was not found on this machine. "
                "Install it first with `bash extras/install_colabfold_af3.sh` (or set CF_AF3_BIN)."
            )

        # Summary for confirmation
        print("\nConfiguration Summary:")
        print(f"Project Name: {project_name}")
        print(f"PDB File: {pdb_path}")
        print(f"Output Directory: {output_dir}")
        print(f"Chains: {chains}")
        print(f"Hotspots: {hotspots if hotspots else 'None'}")
        print(f"Length Range: {lengths}")
        print(f"Design Type: {'Peptide' if is_peptide else 'Miniprotein'}")
        print(f"Number of Final Designs: {num_designs}")
        print(f"Filter Setting: {os.path.splitext(os.path.basename(selected_filter))[0]}")
        print(f"Advanced Setting: {os.path.splitext(os.path.basename(selected_advanced))[0]}")
        print(f"Verbose: {'Yes' if verbose else 'No'}")
        if selected_backend == 'openmm':
            print(f"Debug PDbs: {'Yes' if debug_pdbs else 'No'}")
        print(f"Plots: {'On' if plots_on else 'Off'}")
        print(f"Animations: {'On' if animations_on else 'Off'}")
        print(f"Backend: {selected_backend}")
        print(f"Ranking Method: {rank_by_metric}")
        if rank_by_metric == 'mol1':
            _wiz_pool_txt = (
                "validate kept designs only (--no-screen-all-mpnn)"
                if getattr(args, "screen_all_mpnn", None) is False
                else (
                    f"compare up to {args.mol1_pool} filter-passing variants per backbone"
                    if getattr(args, "mol1_pool", None)
                    else "compare all filter-passing variants per backbone and keep top designs"
                )
            )
            print(f"Mol-1 Selection: {_wiz_pool_txt}")
        elif getattr(args, "screen_all_mpnn", None) is True:
            print(f"MPNN Screening: all variants (prioritized by {rank_by_metric})")

        if _yes_no("Proceed with these settings?", default_yes=True):
            break
        else:
            print("Let's re-enter the details.\n")

    # Prepare target settings JSON
    target_settings = {
        "design_path": output_dir,
        "binder_name": project_name,
        "starting_pdb": pdb_path,
        "chains": chains,
        "target_hotspot_residues": hotspots,
        "lengths": lengths,
        "number_of_final_designs": num_designs
    }

    timestamp = time.strftime('%Y%m%d_%H%M%S')
    settings_filename = f"interactive_{project_name}_{timestamp}.json"
    settings_path_out = os.path.join(output_dir, settings_filename)
    try:
        with open(settings_path_out, 'w') as f:
            json.dump(target_settings, f, indent=2)
    except Exception as e:
        print(f"Error writing settings JSON: {e}")
        sys.exit(1)

    # Map to args
    args.settings = settings_path_out
    args.filters = selected_filter
    args.advanced = selected_advanced
    args.verbose = verbose
    args.debug_pdbs = debug_pdbs
    args.plots = bool(plots_on)
    args.no_plots = (not plots_on)
    args.animations = bool(animations_on)
    args.no_animations = (not animations_on)
    args.no_pyrosetta = (not run_with_pyrosetta)
    args.backend = selected_backend
    args.rank_by = rank_by_metric
    if rank_by_metric == 'mol1':
        args.mol1 = True

    return args

# Enter interactive mode if requested or if no settings were provided in a TTY
if args.interactive or (not args.settings and _isatty_stdin()):
    args = _prompt_interactive_and_prepare_args(args)
elif not args.settings and not _isatty_stdin():
    # No TTY and no settings -> cannot prompt
    print("Error: --settings is required in non-interactive environments.")
    sys.exit(1)

# Resolve input paths and load JSONs before importing JAX/GPU runtimes
def _resolve_input_paths(cli_args):
    if not cli_args.settings:
        print("Error: --settings is required.")
        sys.exit(1)
    default_filters_rel = './settings_filters/default_filters.json'
    default_advanced_rel = './settings_advanced/default_4stage_multimer.json'
    filters_p = cli_args.filters or os.path.join(_BINDCRAFT_ROOT, 'settings_filters', 'default_filters.json')
    if filters_p == default_filters_rel and not os.path.isfile(filters_p):
        repo_filters = os.path.join(_BINDCRAFT_ROOT, 'settings_filters', 'default_filters.json')
        if os.path.isfile(repo_filters):
            filters_p = repo_filters
    advanced_p = cli_args.advanced or os.path.join(_BINDCRAFT_ROOT, 'settings_advanced', 'default_4stage_multimer.json')
    if advanced_p == default_advanced_rel and not os.path.isfile(advanced_p):
        repo_advanced = os.path.join(_BINDCRAFT_ROOT, 'settings_advanced', 'default_4stage_multimer.json')
        if os.path.isfile(repo_advanced):
            advanced_p = repo_advanced
    return cli_args.settings, filters_p, advanced_p


settings_path, filters_path, advanced_path = _resolve_input_paths(args)

with open(settings_path, 'r') as _f:
    target_settings = json.load(_f)
with open(advanced_path, 'r') as _f:
    advanced_settings = json.load(_f)
filters = None
if not args.finalize_only and not args.warmup_only:
    with open(filters_path, 'r') as _f:
        filters = json.load(_f)

_legacy_tc_json = advanced_settings.get("trajectory_cache")
if _legacy_tc_json is not None and type(_legacy_tc_json) is not bool:
    parser.error('trajectory_cache must be true or false')
_deprecated_length_flags = []
if getattr(args, "trajectory_cache", None) is not None:
    _deprecated_length_flags.append("--trajectory-cache" if args.trajectory_cache else "--no-trajectory-cache")
if getattr(args, "attempts_per_length", None) is not None:
    _deprecated_length_flags.append("--attempts-per-length")
if getattr(args, "accepted_per_length", None) is not None:
    _deprecated_length_flags.append("--accepted-per-length")
if _legacy_tc_json is not None:
    _deprecated_length_flags.append("advanced.trajectory_cache")
if _deprecated_length_flags and not _design_workers_mod.running_as_design_worker():
    print(
        f"Note: ignoring deprecated {', '.join(_deprecated_length_flags)}.",
        file=sys.stderr,
        flush=True,
    )

if getattr(args, "plots", False):
    advanced_settings["save_design_trajectory_plots"] = True
elif getattr(args, "no_plots", False):
    advanced_settings["save_design_trajectory_plots"] = False
if getattr(args, "animations", False):
    advanced_settings["save_design_animations"] = True
elif getattr(args, "no_animations", False):
    advanced_settings["save_design_animations"] = False

rank_by_column = _contracts_mod.resolve_rank_by_column(args.rank_by)
try:
    _mol1_config = _mol1_mod.resolve_mol1_config(args)
except ValueError as _mol1_cfg_err:
    parser.error(str(_mol1_cfg_err))

_ee_bypass_gates_early = os.environ.get("FREEBINDCRAFT_BENCH_BYPASS_DESIGN_GATES", "").strip() == "1"
_mpnn_selection_policy = None
if not args.finalize_only and not args.warmup_only:
    try:
        _mpnn_selection_policy = _contracts_mod.resolve_mpnn_selection_policy(
            screen_all_mpnn=getattr(args, "screen_all_mpnn", None),
            mol1_enabled=bool(_mol1_config.enabled),
            mol1_pool=getattr(args, "mol1_pool", None),
            rank_by=args.rank_by,
            filters=filters,
            advanced_settings=advanced_settings,
            bypass_gates=_ee_bypass_gates_early,
        )
    except ValueError as _mpnn_sel_err:
        parser.error(str(_mpnn_sel_err))

try:
    _target_designs = _campaign_state_mod.validate_target_designs(
        target_settings.get("number_of_final_designs")
    )
    _max_traj_cap = _campaign_state_mod.normalize_max_trajectories(
        advanced_settings.get("max_trajectories", False)
    )
except ValueError as _limit_err:
    parser.error(str(_limit_err))

# Normalize integer goal once so all downstream comparisons use int (not str).
target_settings["number_of_final_designs"] = _target_designs
_out_root = target_settings["design_path"]
trajectory_labels, design_labels, final_labels = _campaign_state_mod.generate_dataframe_labels()
trajectory_csv = os.path.join(_out_root, 'trajectory_stats.csv')
mpnn_csv = os.path.join(_out_root, 'mpnn_design_stats.csv')
final_csv = os.path.join(_out_root, 'final_design_stats.csv')
failure_csv = os.path.join(_out_root, 'failure_csv.csv')
rejected_mpnn_full_stats_csv = os.path.join(_out_root, 'rejected_mpnn_full_stats.csv')

_stop_reason_kwargs = dict(
    enable_rejection_check=bool(advanced_settings.get("enable_rejection_check", False)),
    start_monitoring=int(advanced_settings.get("start_monitoring", 600)),
    acceptance_rate=float(advanced_settings.get("acceptance_rate", 0.01)),
)


def _prepare_owner_outputs():
    """Owner-only one-time directory creation, CSV migration, and header initialization."""
    paths = _campaign_state_mod.generate_directories(_out_root)
    _campaign_state_mod.locked_migrate_csv_columns(trajectory_csv, trajectory_labels)
    _campaign_state_mod.locked_migrate_csv_columns(mpnn_csv, design_labels)
    _campaign_state_mod.locked_ensure_csv(trajectory_csv, trajectory_labels)
    _campaign_state_mod.locked_ensure_csv(mpnn_csv, design_labels)
    if not os.path.lexists(final_csv):
        _campaign_state_mod.locked_ensure_csv(final_csv, final_labels)
    fcols = _campaign_state_mod.locked_init_failure_csv(failure_csv, filters_path)
    _campaign_state_mod.locked_ensure_csv(rejected_mpnn_full_stats_csv, ['Design', 'Sequence'] + fcols)
    return paths


def _resolve_mol1_starting_pdb():
    raw_pdb = target_settings.get("starting_pdb")
    if raw_pdb:
        expanded = os.path.expanduser(str(raw_pdb))
        if os.path.isfile(expanded):
            return expanded
        manifest_path = os.path.join(_out_root, _mol1_mod.MOL1_DIRNAME, _mol1_mod.MOL1_MANIFEST_FILENAME)
        template_path = os.path.join(_out_root, _mol1_mod.MOL1_DIRNAME, _mol1_mod.MOL1_TEMPLATE_RELPATH)
        if os.path.isfile(manifest_path) and os.path.isfile(template_path):
            return None
        return expanded
    return None


def _resolve_mol1_gpu_ids(mgc=None, worker_plan=None):
    if worker_plan:
        return list(dict.fromkeys(
            str(w["gpu"]) for w in worker_plan
            if w.get("gpu") is not None and not _design_workers_mod._is_metal_gpu_id(str(w["gpu"]))
        ))
    raw_ids = (mgc or {}).get("gpu_ids") if isinstance(mgc, dict) else getattr(args, "gpu_ids", None)
    try:
        selected = _design_workers_mod.selected_design_gpus(raw_ids)
    except ValueError:
        if raw_ids is not None and str(raw_ids).strip().lower() not in ("", "all"):
            raise
        selected = []
    return list(dict.fromkeys(
        str(g) for g in selected if g and not _design_workers_mod._is_metal_gpu_id(str(g))
    ))


def _print_mol1_top_summary(limit=5):
    if rank_by_column != "Mol1_Interface_ipTM" or not os.path.isfile(final_csv):
        return
    import csv as _csv
    try:
        with open(final_csv, "r", encoding="utf-8-sig", newline="") as _fh:
            _rows = list(_csv.DictReader(_fh))
        if _rows:
            print(_mol1_mod.format_mol1_summary_table(_rows, rank_by="mol1", limit=limit), flush=True)
    except OSError:
        pass


def _run_mol1_pool_selection_for_owner(
    *,
    ledger,
    design_paths,
    cf_af3_bin=None,
    gpu_ids=None,
    expected_invocation_id=None,
    check_cancelled=None,
):
    res = _mol1_mod.run_mol1_pool_selection(
        _out_root,
        ledger=ledger,
        config=_mol1_config,
        design_paths=design_paths,
        mpnn_csv=mpnn_csv,
        final_labels=final_labels,
        final_csv=final_csv,
        design_labels=design_labels,
        rank_by=rank_by_column,
        starting_pdb=_resolve_mol1_starting_pdb(),
        chains=target_settings.get("chains"),
        advanced_settings=advanced_settings,
        cf_af3_bin=cf_af3_bin,
        gpu_ids=gpu_ids or None,
        expected_invocation_id=expected_invocation_id,
        check_cancelled=check_cancelled,
    )
    if res.get("pools_processed", 0) > 0:
        print(
            f"Mol-1 pool selection complete: pools={res['pools_processed']} "
            f"candidates={res['candidates_total']} (scored={res['candidates_scored']}, cached={res['candidates_cached']}) "
            f"promoted={res['winners_promoted']} (ok={res['qualified_winners']}, lower_tier={res['lower_tier_winners']})",
            flush=True,
        )
    return res


def _run_mol1_catchup_for_finalize(
    *,
    design_paths,
    cf_af3_bin=None,
    gpu_ids=None,
    strict=False,
    skip_force_designs=None,
    check_cancelled=None,
):
    try:
        res = _mol1_mod.run_mol1_catchup(
            _out_root,
            config=_mol1_config,
            starting_pdb=_resolve_mol1_starting_pdb(),
            chains=target_settings.get("chains"),
            mpnn_csv=mpnn_csv,
            design_paths=design_paths,
            cf_af3_bin=cf_af3_bin,
            gpu_ids=gpu_ids or None,
            skip_force_designs=skip_force_designs,
            check_cancelled=check_cancelled,
        )
        if res.get("total", 0) > 0:
            print(
                f"Mol-1 catch-up: total={res['total']} attempted={res['attempted']} "
                f"scored={res['scored']} cached={res['cached']} re_gated={res['re_gated']} "
                f"ok={res['ok']} unverified_pose={res.get('unverified_pose', 0)} "
                f"pose_mismatch={res['pose_mismatch']} clash={res['clash']} failed={res['failed']}",
                flush=True,
            )
        return res
    except InterruptedError:
        raise
    except _mol1_mod.Mol1UnavailableError:
        if strict:
            raise
        print(
            "Warning: Mol-1 catch-up skipped because cf-af3 is unavailable; "
            "finalizing with existing scores.",
            file=sys.stderr,
            flush=True,
        )
        return None
    except Exception as _mol1_err:
        if strict:
            raise
        print(
            f"Warning: Mol-1 post-worker catch-up failed ({_mol1_err}); "
            f"continuing to finalize accepted designs ranked by {rank_by_column}.",
            file=sys.stderr,
            flush=True,
        )
        return None


# Standalone single-owner finalization (strictly CPU-only and network-free; no JAX/GPU/cf-af3)
if args.finalize_only:
    if not os.path.isdir(_out_root):
        print(
            f"Error: --finalize-only requires an existing output directory, not found: {_out_root}",
            file=sys.stderr,
        )
        sys.exit(2)
    try:
        with _campaign_state_mod.CampaignOwnerLock(_out_root):
            design_paths = _campaign_state_mod.generate_directories(_out_root)
            _fin_ledger = _campaign_state_mod.CampaignState(_out_root)
            _pending_fin_pools = _fin_ledger.pending_mol1_pools(design_paths=design_paths)
            if _pending_fin_pools:
                print(
                    f"Warning: campaign has {len(_pending_fin_pools)} pending Mol-1 selection pool(s) "
                    "not yet scored/promoted; ranking currently Accepted/ designs and leaving "
                    "pending pools resumable for a normal `bindcraft.py --mol1` run.",
                    file=sys.stderr,
                    flush=True,
                )
            _campaign_state_mod.locked_migrate_csv_columns(trajectory_csv, trajectory_labels)
            _campaign_state_mod.locked_migrate_csv_columns(mpnn_csv, design_labels)
            if _mol1_config.enabled:
                _explicit_rmsd = args.mol1_max_rmsd is not None
                _explicit_pose_gate = args.mol1_pose_gate is not None
                if _explicit_rmsd or _explicit_pose_gate:
                    _reg = _mol1_mod.regate_mol1_scores_offline(
                        _out_root,
                        max_rmsd=_mol1_mod._effective_max_rmsd(_mol1_config) if _explicit_rmsd else None,
                        pose_gate=_mol1_config.pose_gate,
                    )
                    if _reg["total"] > 0:
                        print(
                            f"Mol-1 offline re-gate (pose_gate={_mol1_config.pose_gate}, max_rmsd={_mol1_config.max_rmsd}): "
                            f"re_gated={_reg['re_gated']} ok={_reg['ok']} "
                            f"unverified_pose={_reg.get('unverified_pose', 0)} "
                            f"pose_mismatch={_reg['pose_mismatch']} clash={_reg['clash']} failed={_reg['failed']}",
                            flush=True,
                        )
                else:
                    _reg = _mol1_mod.regate_mol1_scores_offline(
                        _out_root,
                        migrate_legacy=True,
                    )
                    if _reg["re_gated"] > 0:
                        print(
                            f"Mol-1 offline pose refresh: re_gated={_reg['re_gated']} ok={_reg['ok']} "
                            f"unverified_pose={_reg.get('unverified_pose', 0)} "
                            f"pose_mismatch={_reg['pose_mismatch']} clash={_reg['clash']} failed={_reg['failed']}",
                            flush=True,
                        )
                _accepted_map = _campaign_state_mod.valid_accepted_pdb_map(design_paths)
                _scored_map = _campaign_state_mod.load_mol1_scores_by_design(_out_root)
                _missing_mol1 = sum(1 for d in _accepted_map if d not in _scored_map)
                if _missing_mol1 > 0:
                    print(
                        f"Note: {_missing_mol1}/{len(_accepted_map)} accepted design(s) have no Mol-1 scores yet "
                        "(placed in Tier 3). Run `python3 extras/rescore_accepted_with_mol1.py --design-path "
                        f"{_out_root} --settings {settings_path}` to score them.",
                        flush=True,
                    )
            _rc, _ = _fin_ledger.finalize_campaign(
                design_paths=design_paths,
                mpnn_csv=mpnn_csv,
                final_labels=final_labels,
                final_csv=final_csv,
                advanced_settings=advanced_settings,
                target_settings=target_settings,
                design_labels=design_labels,
                rank_by=rank_by_column,
                stop_reason_kwargs=_stop_reason_kwargs,
                preferred_reason="manual_finalization",
                allow_manual_fallback=True,
                target_designs=_target_designs,
                max_trajectories=_max_traj_cap,
            )
            if _rc == 0:
                _print_mol1_top_summary()
        sys.exit(_rc)
    except (_mol1_mod.Mol1UnavailableError, FileNotFoundError, ValueError, RuntimeError) as _mol1_fin_err:
        print(f"Error: {_mol1_fin_err}", file=sys.stderr)
        sys.exit(2)
    except _campaign_state_mod.CampaignOwnerLockError as _lock_err:
        print(f"Error: {_lock_err}", file=sys.stderr)
        sys.exit(1)


def _build_worker_command(cli_args, s_path, f_path, a_path):
    cmd = [
        sys.executable, "-u", os.path.realpath(__file__),
        "--settings", os.path.abspath(s_path),
        "--filters", os.path.abspath(f_path),
        "--advanced", os.path.abspath(a_path),
        "--rank-by", str(cli_args.rank_by),
        "--no-auto-multi-gpu",
    ]
    if cli_args.no_pyrosetta:
        cmd.append("--no-pyrosetta")
    if cli_args.backend:
        cmd.extend(["--backend", cli_args.backend])
    _relax_backend_arg = getattr(cli_args, "relax_backend", None)
    if _relax_backend_arg:
        cmd.extend(["--relax-backend", _relax_backend_arg])
    _traj_relax_backend_arg = getattr(cli_args, "trajectory_relax_backend", None)
    if _traj_relax_backend_arg:
        cmd.extend(["--trajectory-relax-backend", _traj_relax_backend_arg])
    if getattr(cli_args, "early_filter_prune", False):
        cmd.append("--early-filter-prune")
    _early_exit_arg = getattr(cli_args, "early_exit", None)
    if _early_exit_arg:
        cmd.extend(["--early-exit", str(_early_exit_arg)])
    _pyro_workers_arg = getattr(cli_args, "pyrosetta_workers", None)
    if _pyro_workers_arg is not None:
        cmd.extend(["--pyrosetta-workers", str(_pyro_workers_arg)])
    _screen_all_arg = getattr(cli_args, "screen_all_mpnn", None)
    if _screen_all_arg is True:
        cmd.append("--screen-all-mpnn")
    elif _screen_all_arg is False:
        cmd.append("--no-screen-all-mpnn")
    _mol1_pool_arg = getattr(cli_args, "mol1_pool", None)
    if _mol1_pool_arg is not None:
        cmd.extend(["--mol1-pool", str(_mol1_pool_arg)])
    if cli_args.max_attempts is not None:
        cmd.extend(["--max-attempts", str(cli_args.max_attempts)])
    if cli_args.seed is not None:
        cmd.extend(["--seed", str(cli_args.seed)])
    if cli_args.verbose:
        cmd.append("--verbose")
    if cli_args.debug_pdbs:
        cmd.append("--debug-pdbs")
    if getattr(cli_args, "plots", False):
        cmd.append("--plots")
    elif getattr(cli_args, "no_plots", False):
        cmd.append("--no-plots")
    if getattr(cli_args, "animations", False):
        cmd.append("--animations")
    elif getattr(cli_args, "no_animations", False):
        cmd.append("--no-animations")
    if getattr(cli_args, "no_fast_kernels", False):
        cmd.append("--no-fast-kernels")
    _kernel_backend_arg = getattr(cli_args, "kernel_backend", None)
    if _kernel_backend_arg:
        cmd.extend(["--kernel-backend", str(_kernel_backend_arg)])
    if getattr(cli_args, "mol1", False):
        cmd.append("--mol1")
        cmd.extend(["--mol1-recycles", str(cli_args.mol1_recycles)])
        cmd.extend(["--mol1-samples", str(cli_args.mol1_samples)])
        if getattr(cli_args, "mol1_pose_gate", True) is False:
            cmd.append("--no-mol1-pose-gate")
        elif getattr(cli_args, "mol1_max_rmsd", None) is not None:
            cmd.extend(["--mol1-max-rmsd", str(cli_args.mol1_max_rmsd)])
        else:
            cmd.extend(["--mol1-max-rmsd", str(_mol1_mod.DEFAULT_MOL1_MAX_RMSD)])
        if getattr(cli_args, "mol1_no_msa", False):
            cmd.append("--mol1-no-msa")
        if getattr(cli_args, "mol1_bin", None):
            cmd.extend(["--mol1-bin", str(cli_args.mol1_bin)])
        if getattr(cli_args, "mol1_weights_dir", None):
            cmd.extend(["--mol1-weights-dir", str(cli_args.mol1_weights_dir)])
    return cmd


# Named _campaign_ledger (NOT campaign_state) so `from functions import *`
# cannot shadow it with the `functions.campaign_state` submodule!
_campaign_owner_lock = None
_campaign_ledger = None
invocation_id = None
worker_id = None
worker_count = 1
is_coordinator_worker = False
multi_gpu_config = None
_single_worker_gpu = None
_planned_single_worker = None
_single_worker_mem_info = None

def _pin_single_worker_device(gpu_id):
    """Pin one device before JAX import (CUDA card or single Cloud TPU chip)."""
    if not gpu_id:
        return
    gid = str(gpu_id)
    if _design_workers_mod._is_tpu_gpu_id(gid):
        _tpu_env_mod = _bindcraft_stdlib.load_tpu_env(repo_root=_BINDCRAFT_ROOT)
        _tpu_env_mod.apply_single_chip_tpu_env(os.environ, gid)
    elif not _design_workers_mod._is_metal_gpu_id(gid):
        os.environ["CUDA_VISIBLE_DEVICES"] = gid


if args.warmup_only:
    try:
        multi_gpu_config = _design_workers_mod.resolve_multi_gpu_config(args, advanced_settings)
    except ValueError as _cfg_err:
        parser.error(str(_cfg_err))
    # Warmup runs strictly single-process (never coordinator fan-out or ledger mutation).
    multi_gpu_config["auto_multi_gpu"] = False
    multi_gpu_config["workers_per_gpu"] = 1
    if multi_gpu_config.get("gpu_ids") is not None:
        try:
            _selected = _design_workers_mod.selected_design_gpus(multi_gpu_config["gpu_ids"])
        except ValueError as _gpu_err:
            print(f"Error: {_gpu_err}", file=sys.stderr)
            sys.exit(2)
        if _selected:
            _single_worker_gpu = str(_selected[0])
            _pin_single_worker_device(_single_worker_gpu)
    if _single_worker_gpu is None:
        try:
            _vis_gpus = _design_workers_mod.visible_design_gpus()
        except ValueError as _gpu_err:
            print(f"Error: {_gpu_err}", file=sys.stderr)
            sys.exit(2)
        if _vis_gpus:
            _single_worker_gpu = str(_vis_gpus[0])
            _pin_single_worker_device(_single_worker_gpu)
    _backend_hint = "tmol" if _design_workers_mod._tpu_active() else "openmm"
elif _design_workers_mod.running_as_design_worker():
    _campaign_ledger = _campaign_state_mod.CampaignState(_out_root, create_dir=False)
    try:
        worker_id, worker_count, invocation_id = _design_workers_mod.validate_managed_worker_env(_campaign_ledger)
    except RuntimeError as _worker_err:
        print(f"Error: {_worker_err}", file=sys.stderr)
        sys.exit(2)
    is_coordinator_worker = True
    design_paths = _campaign_state_mod.generate_directories(_out_root)
else:
    try:
        multi_gpu_config = _design_workers_mod.resolve_multi_gpu_config(args, advanced_settings)
    except ValueError as _cfg_err:
        parser.error(str(_cfg_err))

    os.makedirs(_out_root, exist_ok=True)
    _campaign_owner_lock = _campaign_state_mod.CampaignOwnerLock(_out_root)
    try:
        invocation_id = _campaign_owner_lock.acquire()
    except _campaign_state_mod.CampaignOwnerLockError as _lock_err:
        print(f"Error: {_lock_err}", file=sys.stderr)
        sys.exit(1)
    atexit.register(_campaign_owner_lock.release)

    design_paths = _prepare_owner_outputs()
    _campaign_ledger = _campaign_state_mod.CampaignState(_out_root)
    try:
        _campaign_ledger.start_invocation(
            invocation_id=invocation_id,
            target_designs=_target_designs,
            max_trajectories=_max_traj_cap,
            max_attempts=args.max_attempts,
            rank_by=rank_by_column,
            workers_planned=1,
            design_paths=design_paths,
        )
    except ValueError as _start_err:
        print(f"Error: {_start_err}", file=sys.stderr)
        sys.exit(2)

    from contextlib import contextmanager as _cm_sig
    import signal as _sig_mod
    import threading as _thr_mod

    @_cm_sig
    def _cancellable_signal_scope():
        cancel_ev = _thr_mod.Event()
        if _thr_mod.current_thread() is not _thr_mod.main_thread():
            yield cancel_ev
            return
        prev_handlers = {}
        sigs = [_sig_mod.SIGINT]
        if hasattr(_sig_mod, "SIGTERM"):
            sigs.append(_sig_mod.SIGTERM)

        def _on_sig(_signum, _frame):
            cancel_ev.set()

        for _s in sigs:
            try:
                prev_handlers[_s] = _sig_mod.getsignal(_s)
                _sig_mod.signal(_s, _on_sig)
            except (OSError, ValueError):
                pass
        try:
            yield cancel_ev
        finally:
            for _s, _h in prev_handlers.items():
                try:
                    _sig_mod.signal(_s, _h)
                except (OSError, ValueError):
                    pass

    # Crash-safe recovery of Mol-1 selection pools under the owner lock BEFORE
    # fast-path early-stop checks or new trajectory claims.
    _removed_incomplete_pools = _campaign_ledger.cleanup_incomplete_mol1_pools(
        expected_invocation_id=invocation_id,
    )
    if _removed_incomplete_pools:
        print(
            f"Cleaned up {len(_removed_incomplete_pools)} incomplete Mol-1 pool staging dir(s) from prior run.",
            flush=True,
        )
    _promoted_mol1_in_invocation = set()
    if _campaign_ledger.has_pending_mol1_pools(design_paths=design_paths):
        if not _mol1_config.enabled:
            _cleared_pools = _campaign_ledger.clear_pending_mol1_pools(
                expected_invocation_id=invocation_id,
            )
            print(
                f"Warning: resuming without --mol1; released {_cleared_pools} pending Mol-1 pool "
                "reservation(s) (staged files under Mol1/Pool/ and mpnn_design_stats.csv kept intact).",
                file=sys.stderr,
                flush=True,
            )
        else:
            try:
                _recover_mol1_gpus = _resolve_mol1_gpu_ids(multi_gpu_config)
                with _cancellable_signal_scope() as _rec_cancel_ev:
                    _rec_pool_res = _run_mol1_pool_selection_for_owner(
                        ledger=_campaign_ledger,
                        design_paths=design_paths,
                        cf_af3_bin=None,
                        gpu_ids=_recover_mol1_gpus,
                        expected_invocation_id=invocation_id,
                        check_cancelled=_rec_cancel_ev.is_set,
                    )
                _promoted_mol1_in_invocation.update(_rec_pool_res.get("promoted_designs") or ())
            except (_mol1_mod.Mol1UnavailableError, FileNotFoundError, ValueError) as _rec_err:
                _campaign_ledger.mark_failed(
                    stop_reason="error", workers_failed=0,
                    design_paths=design_paths, expected_invocation_id=invocation_id,
                )
                print(f"Error: {_rec_err}", file=sys.stderr)
                sys.exit(2)
            except (_mol1_mod.Mol1PoolSelectionError, _campaign_state_mod.InventoryValidationError) as _pool_err:
                _campaign_ledger.mark_failed(
                    stop_reason="mol1_pool_failed", workers_failed=0,
                    design_paths=design_paths, expected_invocation_id=invocation_id,
                )
                print(f"Error: {_pool_err}", file=sys.stderr)
                sys.exit(1)
            except (InterruptedError, KeyboardInterrupt):
                _campaign_ledger.mark_failed(
                    stop_reason="interrupted", workers_failed=0,
                    design_paths=design_paths, expected_invocation_id=invocation_id,
                )
                sys.exit(130)

    # Fast-path finalization when already complete or exhausted (checked before preflight so
    # fully cached completed campaigns never fail if cf-af3 was later removed).
    _early_stop = _campaign_ledger.determine_stop_reason(
        design_paths=design_paths,
        allow_manual_fallback=False,
        **_stop_reason_kwargs,
    )
    if _early_stop in ("goal_reached", "max_trajectories_reached", "low_acceptance_rate"):
        if _mol1_config.enabled:
            try:
                _fast_mol1_gpus = _resolve_mol1_gpu_ids(multi_gpu_config)
            except ValueError as _gpu_err:
                _campaign_ledger.mark_failed(
                    stop_reason="error", workers_failed=0,
                    design_paths=design_paths, expected_invocation_id=invocation_id,
                )
                print(f"Error: {_gpu_err}", file=sys.stderr)
                sys.exit(2)
            try:
                with _cancellable_signal_scope() as _fast_cancel_ev:
                    _run_mol1_catchup_for_finalize(
                        design_paths=design_paths,
                        gpu_ids=_fast_mol1_gpus,
                        strict=False,
                        skip_force_designs=_promoted_mol1_in_invocation or None,
                        check_cancelled=_fast_cancel_ev.is_set,
                    )
            except (InterruptedError, KeyboardInterrupt):
                _campaign_ledger.mark_failed(
                    stop_reason="interrupted", workers_failed=0,
                    design_paths=design_paths, expected_invocation_id=invocation_id,
                )
                sys.exit(130)
        _rc, _ = _campaign_ledger.finalize_campaign(
            design_paths=design_paths,
            mpnn_csv=mpnn_csv,
            final_labels=final_labels,
            final_csv=final_csv,
            advanced_settings=advanced_settings,
            target_settings=target_settings,
            design_labels=design_labels,
            rank_by=rank_by_column,
            stop_reason_kwargs=_stop_reason_kwargs,
            expected_invocation_id=invocation_id,
        )
        if _rc == 0:
            _print_mol1_top_summary()
        sys.exit(_rc)

    _mol1_cf_bin = None
    if _mol1_config.enabled:
        try:
            _mol1_cf_bin = _mol1_mod.preflight_mol1(
                _mol1_config,
                starting_pdb=_resolve_mol1_starting_pdb(),
                chains=target_settings.get("chains"),
            )
        except (_mol1_mod.Mol1UnavailableError, FileNotFoundError, ValueError) as _mol1_err:
            _campaign_ledger.mark_failed(
                stop_reason="error", workers_failed=0,
                design_paths=design_paths, expected_invocation_id=invocation_id,
            )
            print(f"Error: {_mol1_err}", file=sys.stderr)
            sys.exit(2)

    # Reconcile provisional final_design_stats.csv from Accepted/ + mpnn_design_stats.csv
    # before launching workers so live monitors see all previously accepted designs cleanly
    # (blank Rank until finalization) without stale/mixed ranks or torn preview rows.
    try:
        _campaign_state_mod.locked_reconcile_provisional_final_csv(
            design_paths=design_paths,
            mpnn_csv=mpnn_csv,
            final_labels=final_labels,
            final_csv=final_csv,
            design_labels=design_labels,
            rank_by=rank_by_column,
        )
    except (_campaign_state_mod.InventoryValidationError, OSError) as _final_csv_err:
        _campaign_ledger.mark_failed(
            stop_reason="inventory_invalid", workers_failed=0,
            design_paths=design_paths, expected_invocation_id=invocation_id,
        )
        print(f"Error: {_final_csv_err}", file=sys.stderr)
        sys.exit(1)

    if args.backend in ("tmol", "openmm"):
        _backend_hint = args.backend
    else:
        _pyro_avail_hint = False if args.no_pyrosetta else _probe_pyrosetta_available()
        _tmol_avail_hint = False if _pyro_avail_hint else _probe_tmol_available()
        _backend_hint = _resolve_cli_backend(
            args.backend, args.no_pyrosetta,
            pyrosetta_avail=_pyro_avail_hint, tmol_avail=_tmol_avail_hint,
        )
    _target_res = _design_workers_mod.estimate_target_residue_count(
        target_settings.get("starting_pdb"), target_settings.get("chains")
    )
    _lengths_cfg = target_settings.get("lengths") or [0]
    _min_binder_len = int(min(_lengths_cfg))
    _max_binder_len = int(max(_lengths_cfg))
    _total_res = (_target_res + _max_binder_len) if _target_res else None
    _min_total_res = (_target_res + _min_binder_len) if _target_res else None
    _coord_rl_mod = None
    try:
        _coord_rl_mod = _load_stdlib_module(
            "_bindcraft_runtime_lifecycle_coord", os.path.join("functions", "runtime_lifecycle.py")
        )
    except Exception:
        _coord_rl_mod = None
    _coord_platform = (
        "tpu" if _design_workers_mod._tpu_active()
        else ("metal" if sys.platform == "darwin" else "cuda")
    )
    _coord_mem_cap = _design_workers_mod.resolve_effective_gpu_memory_cap(
        multi_gpu_config.get("gpu_memory_cap", "auto"), platform_name=_coord_platform
    )
    _coord_env = dict(os.environ)
    _coord_wpg = multi_gpu_config.get("workers_per_gpu")
    if isinstance(_coord_wpg, int) and _coord_wpg > 1 and not _coord_env.get("BINDCRAFT_GPU_CO_TENANTS"):
        _coord_env["BINDCRAFT_GPU_CO_TENANTS"] = str(_coord_wpg)
    if _coord_rl_mod is not None and hasattr(_coord_rl_mod, "recommended_runtime_lru_slots"):
        _cache_slots = int(
            _coord_rl_mod.recommended_runtime_lru_slots(memory_cap=_coord_mem_cap, env=_coord_env)
        )
    else:
        _cache_slots_raw = (
            os.environ.get("BINDCRAFT_RUNTIME_LRU_SLOTS")
            or os.environ.get("FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS")
            or ""
        ).strip()
        _cache_slots = int(_cache_slots_raw) if (_cache_slots_raw.isdigit() and int(_cache_slots_raw) >= 1) else 2
    _trajectory_budget = _campaign_ledger.remaining_trajectory_budget()
    _single_worker_gpu = None
    _planned_single_worker = None
    _worker_plan = []
    _unbounded_count = 0

    if multi_gpu_config["auto_multi_gpu"] or _mol1_config.enabled:
        _plan_cfg = multi_gpu_config
        if not multi_gpu_config["auto_multi_gpu"]:
            # Route even 1-worker --mol1 runs through launch_design_workers so JAX/tmol release
            # 100% of VRAM before post-worker Mol-1 catch-up runs.
            _plan_cfg = dict(multi_gpu_config, workers_per_gpu=1, design_workers=1)
        try:
            _worker_plan, _unbounded_count = _design_workers_mod.plan_design_workers(
                _plan_cfg,
                residue_count=_total_res,
                min_residue_count=_min_total_res,
                target_residue_count=_target_res or None,
                binder_length_min=_min_binder_len or None,
                binder_length_max=_max_binder_len or None,
                trajectory_budget=_trajectory_budget,
                backend=_backend_hint,
                fast_kernels_enabled=not getattr(args, "no_fast_kernels", False),
                cache_slots=_cache_slots,
                return_unbounded_count=True,
                relax_backend=getattr(args, "relax_backend", None),
                trajectory_relax_backend=getattr(args, "trajectory_relax_backend", None),
            )
        except ValueError as _gpu_err:
            _campaign_ledger.mark_failed(
                stop_reason="error", workers_failed=0,
                design_paths=design_paths, expected_invocation_id=invocation_id,
            )
            print(f"Error: {_gpu_err}", file=sys.stderr)
            sys.exit(2)

        for _plan_line in _design_workers_mod.format_plan_summary(_worker_plan):
            print(_plan_line, flush=True)
        if multi_gpu_config["auto_multi_gpu"]:
            for _hint_line in _design_workers_mod.format_mps_packing_hints(_worker_plan):
                print(_hint_line, flush=True)

    if len(_worker_plan) >= 2 or (_mol1_config.enabled and len(_worker_plan) >= 1):
        _coord_relax_mod = _load_stdlib_module(
            "_bindcraft_relax_backends_coord", os.path.join("functions", "relax_backends.py")
        )
        try:
            (
                _coord_relax_backend,
                _coord_traj_relax_backend,
                _coord_omm_bin,
                _coord_relax_notice,
            ) = _coord_relax_mod.resolve_runtime_relax_backends(
                getattr(args, "relax_backend", None),
                getattr(args, "trajectory_relax_backend", None),
                scoring_backend=_backend_hint,
            )
            if _coord_relax_notice:
                print(_coord_relax_notice, flush=True)
                # Forward explicit legacy to spawned workers so they don't retry a failed auto-build.
                if getattr(args, "relax_backend", None) in (None, "", "auto"):
                    args.relax_backend = "legacy"
        except (ValueError, _coord_relax_mod.OmmRelaxUnavailableError) as _coord_relax_err:
            _campaign_ledger.mark_failed(
                stop_reason="error", workers_failed=0,
                design_paths=design_paths, expected_invocation_id=invocation_id,
            )
            print(f"Error: {_coord_relax_err}", file=sys.stderr)
            sys.exit(1)
        _mol1_plan_cuda_gpus = []
        if _mol1_config.enabled:
            _mol1_plan_cuda_gpus = _resolve_mol1_gpu_ids(worker_plan=_worker_plan)
            try:
                _mol1_mod.prepare_mol1_target(
                    _out_root,
                    _resolve_mol1_starting_pdb(),
                    target_settings.get("chains"),
                    _mol1_config,
                    cf_af3_bin=_mol1_cf_bin,
                    fetch_msa=False,
                )
            except (FileNotFoundError, ValueError) as _mol1_prep_err:
                _campaign_ledger.mark_failed(
                    stop_reason="error", workers_failed=0,
                    design_paths=design_paths, expected_invocation_id=invocation_id,
                )
                print(f"Error: Mol-1 target preparation failed: {_mol1_prep_err}", file=sys.stderr)
                sys.exit(2)
            if _mol1_config.use_msa:
                try:
                    _mol1_mod.prepare_mol1_target(
                        _out_root,
                        _resolve_mol1_starting_pdb(),
                        target_settings.get("chains"),
                        _mol1_config,
                        cf_af3_bin=_mol1_cf_bin,
                        fetch_msa=True,
                    )
                except Exception as _mol1_msa_err:
                    print(
                        f"Warning: Mol-1 target MSA fetch failed ({_mol1_msa_err}); "
                        "continuing AF2 design workers and deferring Mol-1 MSA fetch to post-worker catch-up "
                        "(or pass --no-msa for template-only mode).",
                        file=sys.stderr,
                        flush=True,
                    )
        _campaign_ledger.set_workers_planned(len(_worker_plan), expected_invocation_id=invocation_id)
        if _trajectory_budget and len(_worker_plan) < _unbounded_count:
            print(
                f"campaign fan-out held to {len(_worker_plan)} design worker(s) by a budget "
                f"of {_trajectory_budget} trajectories: a worker beyond the budget claims none",
                flush=True,
            )
        if len(_worker_plan) >= 2:
            print(
                f"campaign fan-out: {len(_worker_plan)} design workers on GPUs "
                f"{','.join(str(w['card']) for w in _worker_plan)}",
                flush=True,
            )
        else:
            print(
                f"campaign coordinator (Mol-1 VRAM handoff): 1 design worker on GPU {_worker_plan[0]['card']}",
                flush=True,
            )
        _worker_cmd = _build_worker_command(args, settings_path, filters_path, advanced_path)
        _launch_stagger = _design_workers_mod.effective_launch_stagger_seconds(
            args, advanced_settings, multi_gpu_config, _worker_plan
        )

        def _coordinator_finalize(check_cancelled=None):
            _skip_force_for_catchup = set(_promoted_mol1_in_invocation)
            if _campaign_ledger.has_pending_mol1_pools(design_paths=design_paths):
                if check_cancelled is not None and check_cancelled():
                    raise InterruptedError("Finalization cancelled before Mol-1 pool selection")
                try:
                    _coord_pool_res = _run_mol1_pool_selection_for_owner(
                        ledger=_campaign_ledger,
                        design_paths=design_paths,
                        cf_af3_bin=_mol1_cf_bin,
                        gpu_ids=_mol1_plan_cuda_gpus,
                        expected_invocation_id=invocation_id,
                        check_cancelled=check_cancelled,
                    )
                    _skip_force_for_catchup.update(_coord_pool_res.get("promoted_designs") or ())
                except (_mol1_mod.Mol1PoolSelectionError, _campaign_state_mod.InventoryValidationError, ValueError) as _pool_fin_err:
                    _campaign_ledger.mark_failed(
                        stop_reason="mol1_pool_failed",
                        workers_failed=0,
                        design_paths=design_paths,
                        expected_invocation_id=invocation_id,
                    )
                    print(f"Error: {_pool_fin_err}", file=sys.stderr, flush=True)
                    return 1, None
                if check_cancelled is not None and check_cancelled():
                    raise InterruptedError("Finalization cancelled after Mol-1 pool selection")
            if _mol1_config.enabled:
                if check_cancelled is not None and check_cancelled():
                    raise InterruptedError("Finalization cancelled before Mol-1 catch-up")
                _run_mol1_catchup_for_finalize(
                    design_paths=design_paths,
                    cf_af3_bin=_mol1_cf_bin,
                    gpu_ids=_mol1_plan_cuda_gpus,
                    strict=False,
                    skip_force_designs=_skip_force_for_catchup or None,
                    check_cancelled=check_cancelled,
                )
                if check_cancelled is not None and check_cancelled():
                    raise InterruptedError("Finalization cancelled after Mol-1 catch-up")
            _rc_fin, _st_fin = _campaign_ledger.finalize_campaign(
                design_paths=design_paths,
                mpnn_csv=mpnn_csv,
                final_labels=final_labels,
                final_csv=final_csv,
                advanced_settings=advanced_settings,
                target_settings=target_settings,
                design_labels=design_labels,
                rank_by=rank_by_column,
                stop_reason_kwargs=_stop_reason_kwargs,
                expected_invocation_id=invocation_id,
                require_worker_reasons=True,
                check_cancelled=check_cancelled,
            )
            if _rc_fin == 0:
                _print_mol1_top_summary()
            return _rc_fin, _st_fin

        _exit_code = _design_workers_mod.launch_design_workers(
            _worker_plan,
            worker_command=_worker_cmd,
            log_directory=os.path.join(_out_root, "workers"),
            launch_stagger_seconds=_launch_stagger,
            campaign_state=_campaign_ledger,
            design_paths=design_paths,
            finalize_campaign_fn=_coordinator_finalize,
            invocation_id=invocation_id,
            owner_lock_fd=_campaign_owner_lock.fileno(),
        )
        sys.exit(_exit_code)
    elif multi_gpu_config["auto_multi_gpu"] and len(_worker_plan) == 1:
        _planned_single_worker = _worker_plan[0]
        _single_worker_gpu = str(_planned_single_worker["gpu"])
        # Pin exact planned device before JAX import (parent never called cuInit / PJRT init).
        _pin_single_worker_device(_single_worker_gpu)
    elif (not multi_gpu_config["auto_multi_gpu"]) and (not _mol1_config.enabled) and multi_gpu_config.get("gpu_ids") is not None:
        try:
            _selected = _design_workers_mod.selected_design_gpus(multi_gpu_config["gpu_ids"])
        except ValueError as _gpu_err:
            _campaign_ledger.mark_failed(
                stop_reason="error", workers_failed=0,
                design_paths=design_paths, expected_invocation_id=invocation_id,
            )
            print(f"Error: {_gpu_err}", file=sys.stderr)
            sys.exit(2)
        if _selected:
            _single_worker_gpu = str(_selected[0])
            _pin_single_worker_device(_single_worker_gpu)
    if _single_worker_gpu is None:
        try:
            _vis_gpus = _design_workers_mod.visible_design_gpus()
        except ValueError as _gpu_err:
            _campaign_ledger.mark_failed(
                stop_reason="error", workers_failed=0,
                design_paths=design_paths, expected_invocation_id=invocation_id,
            )
            print(f"Error: {_gpu_err}", file=sys.stderr)
            sys.exit(2)
        if _vis_gpus:
            _single_worker_gpu = str(_vis_gpus[0])
            _pin_single_worker_device(_single_worker_gpu)
        elif _design_workers_mod._tpu_active():
            _campaign_ledger.mark_failed(
                stop_reason="error", workers_failed=0,
                design_paths=design_paths, expected_invocation_id=invocation_id,
            )
            print("Error: Cloud TPU selected, but no visible TPU chips were resolved.", file=sys.stderr)
            sys.exit(2)

# Configure standard logging based on --verbose
logging.basicConfig(
    level=logging.WARNING,
    format='%(asctime)s %(levelname)s %(name)s: %(message)s'
)

# Reduce noise from third-party libraries regardless of verbosity
for noisy_logger in (
    "jax", "jaxlib", "jax._src", "absl", "flax", "colabdesign", "tensorflow", "xla"):
    logging.getLogger(noisy_logger).setLevel(logging.WARNING)

# Enable detailed logs only for our modules when --verbose is set
if args.verbose:
    logging.getLogger("functions").setLevel(logging.DEBUG)
    logging.getLogger("bindcraft").setLevel(logging.DEBUG)

# Apply unified --gpu-memory-cap (default 0.85 CUDA, 0.75 Apple Silicon) before importing JAX.
if not is_coordinator_worker:
    _explicit_cap_req = _design_workers_mod._has_explicit_setting(
        args, advanced_settings, "gpu_memory_cap", "BINDCRAFT_GPU_MEMORY_CAP"
    )
    try:
        _single_worker_mem_info = _design_workers_mod.apply_single_worker_memory_env(
            multi_gpu_config,
            backend=_backend_hint,
            gpu_id=_single_worker_gpu,
            planned_worker=_planned_single_worker,
            explicit_cap_requested=_explicit_cap_req,
            relax_backend=getattr(args, "relax_backend", None),
            trajectory_relax_backend=getattr(args, "trajectory_relax_backend", None),
            residue_count=_total_res,
        )
    except ValueError as _mem_err:
        if _campaign_ledger is not None:
            _campaign_ledger.mark_failed(
                stop_reason="error", workers_failed=0,
                design_paths=design_paths, expected_invocation_id=invocation_id,
            )
        print(f"Error: {_mem_err}", file=sys.stderr)
        sys.exit(2)

# Now import GPU/scientific runtime dependencies (only in worker or single-process mode)
from functions import *
from functions.generic_utils import insert_data
from functions.biopython_utils import clear_dssp_cache
try:
    from functions.tmol_utils import tmol_fused_relax_score_enabled
except Exception:
    pass
try:
    from functions import runtime_lifecycle as _runtime_lifecycle_mod
except Exception:
    _runtime_lifecycle_mod = None

if _requested_seed is not None:
    if worker_id is not None:
        np.random.seed((int(_requested_seed) + int(worker_id) * 1000003) % (2**32 - 1))
    else:
        np.random.seed(_requested_seed)

# Check if JAX-capable GPU is available, otherwise exit (after interactive/container handling)
_active_fast_kernels = check_jax_gpu()
_AFTER_JAX_INIT_MONO_NS = time.monotonic_ns()

settings_file = os.path.basename(settings_path).split('.')[0]
filters_file = os.path.basename(filters_path).split('.')[0]
advanced_file = os.path.basename(advanced_path).split('.')[0]

# Provide context to OpenMM relax for de-concatenation/re-concatenation and debug PDBs
try:
    os.environ['BINDCRAFT_STARTING_PDB'] = os.path.abspath(os.path.expanduser(target_settings["starting_pdb"]))
    os.environ['BINDCRAFT_TARGET_CHAINS'] = str(target_settings.get("chains", "A"))
    os.environ['BINDCRAFT_DEBUG_PDBS'] = '1' if args.debug_pdbs else '0'
except Exception:
    pass

### load AF2 model settings
design_models, prediction_models, multimer_validation = load_af2_models(advanced_settings["use_multimer_design"])

### perform checks on advanced_settings (preserves CLI --no-plots/--no-animations already applied)
bindcraft_folder = os.path.dirname(os.path.realpath(__file__))
advanced_settings = perform_advanced_settings_check(advanced_settings, bindcraft_folder)

if args.warmup_only:
    if _runtime_lifecycle_mod is None or not hasattr(_runtime_lifecycle_mod, "warmup_campaign_shapes"):
        print("Error: warmup_campaign_shapes helper is unavailable.", file=sys.stderr)
        sys.exit(1)
    _warmup_summary = _runtime_lifecycle_mod.warmup_campaign_shapes(
        target_settings=target_settings,
        advanced_settings=advanced_settings,
        design_models=design_models,
        prediction_models=prediction_models,
        multimer_validation=multimer_validation,
    )
    if isinstance(_warmup_summary, dict) and _warmup_summary.get("ok") is False:
        _missing_roles = ", ".join(_warmup_summary.get("incomplete_roles") or ["unknown"])
        print(
            f"Error: --warmup-only did not complete all requested roles ({_missing_roles}).",
            file=sys.stderr,
        )
        sys.exit(1)
    sys.exit(0)

### Read failure_csv headers under lock for rejected_mpnn_full_stats.csv
filter_column_names_for_rejected_log = _campaign_state_mod.locked_read_csv_header(failure_csv)
rejected_stats_columns = ['Design', 'Sequence'] + filter_column_names_for_rejected_log
####################################
####################################
####################################
### initialise scoring and relaxation backend
use_pyrosetta = False
requested_backend = getattr(args, "backend", None)

def _runtime_tmol_available():
    return 'is_tmol_available' in globals() and callable(is_tmol_available) and bool(is_tmol_available())


_tmol_avail = False
_pyrosetta_init_flags = ""
if requested_backend == "tmol":
    _tmol_avail = _runtime_tmol_available()
    if not _tmol_avail:
        _tmol_py = resolve_tmol_python() if callable(globals().get("resolve_tmol_python")) else None
        _where = f" in {_tmol_py}" if _tmol_py else ""
        print(
            f"Error: --backend tmol requested, but tmol/PyTorch are not available{_where}. "
            "Re-run install_apple_silicon.sh or install_linux.sh without --no-tmol "
            "(or set TMOL_PYTHON)."
        )
        sys.exit(1)
elif requested_backend != "openmm":
    if requested_backend in (None, "pyrosetta") and not args.no_pyrosetta:
        _strict_backend = os.environ.get("BINDCRAFT_STRICT_BACKEND", "").strip().lower() in ("1", "true", "yes", "on")
        try:
            pr = load_pyrosetta() if callable(globals().get("load_pyrosetta")) else globals().get("pr")
            if pr is None:
                if _strict_backend:
                    print("Error: PyRosetta backend requested but not installed (BINDCRAFT_STRICT_BACKEND=1).", file=sys.stderr)
                    sys.exit(1)
                print("PyRosetta unavailable.")
            else:
                _dalphaball_abs = os.path.abspath(str(advanced_settings["dalphaball_path"]))
                _pyrosetta_init_flags = f'-ignore_unrecognized_res -ignore_zero_occupancy -mute all -holes:dalphaball {_dalphaball_abs} -corrections::beta_nov16 true -relax:default_repeats 1'
                pr.init(_pyrosetta_init_flags)
                use_pyrosetta = True
        except Exception as e:
            if _strict_backend:
                print(f"Error: PyRosetta failed to initialize under BINDCRAFT_STRICT_BACKEND=1: {e}", file=sys.stderr)
                sys.exit(1)
            print(f"PyRosetta failed to initialize: {e}")
    if not use_pyrosetta:
        _tmol_avail = _runtime_tmol_available()

scoring_backend = _resolve_cli_backend(
    requested_backend, args.no_pyrosetta, pyrosetta_avail=use_pyrosetta, tmol_avail=_tmol_avail,
)
print(f"Running with {scoring_backend} relaxation/scoring backend.")

from functions import early_exit as _early_exit_mod
from functions import pyrosetta_async as _pyrosetta_async_mod
from functions import relax_backends as _relax_backends_mod
from functions import val_scan as _val_scan_mod
_early_exit_policy = None
_pyrosetta_async_pool = None
_pyrosetta_async_q_depth = 0
try:
    (
        relax_backend,
        trajectory_relax_backend,
        _omm_relax_bin,
        _relax_fallback_notice,
    ) = _relax_backends_mod.resolve_runtime_relax_backends(
        getattr(args, "relax_backend", None),
        getattr(args, "trajectory_relax_backend", None),
        scoring_backend=scoring_backend,
    )
    if _relax_fallback_notice:
        print(_relax_fallback_notice, flush=True)
    if relax_backend == "omm-cuda" or trajectory_relax_backend == "omm-cuda":
        _faspr_bin_disp, _ = _relax_backends_mod.require_faspr_binary()
        print(
            f"Running with relax_backend={relax_backend}, "
            f"trajectory_relax_backend={trajectory_relax_backend} "
            f"(FASPR: {_faspr_bin_disp}, omm-relax: {_omm_relax_bin})."
        )
    if getattr(args, "early_filter_prune", False):
        os.environ["BINDCRAFT_EARLY_FILTER_PRUNE"] = "1"
    _ee_bypass_gates = os.environ.get("FREEBINDCRAFT_BENCH_BYPASS_DESIGN_GATES", "").strip() == "1"
    _early_exit_policy = _early_exit_mod.resolve_early_exit_policy(
        getattr(args, "early_exit", None),
        advanced_settings,
        bypass_gates=_ee_bypass_gates,
        filters=filters,
    )
    if _early_exit_policy.mode != "off":
        print(_early_exit_policy.describe())

    _p_val_models = max(1, len(prediction_models))
    _adv_num_seqs = int(advanced_settings.get("num_seqs", 20) or 20)
    _adv_max_mpnn = int(advanced_settings.get("max_mpnn_sequences", 2) or 2)
    _pyro_default_auto = bool(sys.platform.startswith("linux"))

    _pyro_n_workers = 0
    if scoring_backend == "pyrosetta" and relax_backend != "omm-cuda":
        _pyro_n_workers = _pyrosetta_async_mod.resolve_pyrosetta_worker_count(
            getattr(args, "pyrosetta_workers", None),
            gpu_workers=worker_count,
            wide_mode=(int(worker_count) <= 1),
            poses_per_candidate=_p_val_models,
            max_mpnn_sequences=_adv_max_mpnn,
            num_seqs=_adv_num_seqs,
            default_to_auto=_pyro_default_auto,
        )
        if _pyro_n_workers >= 1:
            _pyrosetta_async_pool = _pyrosetta_async_mod.get_pyrosetta_pool(
                _pyro_n_workers,
                init_flags=_pyrosetta_init_flags,
            )
            _pyrosetta_async_q_depth = _pyrosetta_async_mod.resolve_async_pyrosetta_queue_depth(
                _pyro_n_workers,
                poses_per_candidate=_p_val_models,
                num_seqs=_adv_num_seqs,
            )
            _wave_cands = max(1, _pyro_n_workers // _p_val_models)
            print(
                f"Async PyRosetta CPU worker pool enabled ({_pyro_n_workers} lazy-spawned CPU worker(s), "
                f"wave_candidates={_wave_cands}, queue_depth={_pyrosetta_async_q_depth})."
            )

    _mpnn_selection_policy = _contracts_mod.resolve_mpnn_selection_policy(
        screen_all_mpnn=getattr(args, "screen_all_mpnn", None),
        mol1_enabled=bool(_mol1_config.enabled),
        mol1_pool=getattr(args, "mol1_pool", None),
        rank_by=args.rank_by,
        scoring_backend=scoring_backend,
        relax_backend=relax_backend,
        async_pyrosetta_workers=_pyro_n_workers,
        async_queue_depth=_pyrosetta_async_q_depth if _pyro_n_workers >= 1 else None,
        gpu_workers=worker_count,
        filters=filters,
        advanced_settings=advanced_settings,
        poses_per_candidate=_p_val_models,
        bypass_gates=_ee_bypass_gates,
    )
    if _mpnn_selection_policy.mol1_pool_active:
        _pool_lbl = (
            "all"
            if _mpnn_selection_policy.mol1_pool_cap >= _mpnn_selection_policy.num_seqs
            else str(_mpnn_selection_policy.mol1_pool_cap)
        )
        print(
            f"MPNN selection: Mol-1 per-backbone pool active (pool={_pool_lbl}, "
            f"keep={_mpnn_selection_policy.max_mpnn_sequences}, reason={_mpnn_selection_policy.reason})."
        )
    elif _mpnn_selection_policy.screen_all_mpnn:
        print(
            f"MPNN selection: screen all variants, prioritize by AF2 {_mpnn_selection_policy.af2_rank_metric} "
            f"({_mpnn_selection_policy.reason})."
        )
    elif _mol1_config.enabled:
        print(f"MPNN selection: Mol-1 validate-only on kept designs ({_mpnn_selection_policy.reason}).")
except (ValueError, _relax_backends_mod.OmmRelaxUnavailableError) as _relax_cfg_err:
    if _campaign_ledger is not None and not is_coordinator_worker:
        _campaign_ledger.mark_failed(
            stop_reason="error", workers_failed=0,
            design_paths=design_paths, expected_invocation_id=invocation_id,
        )
    print(f"Error: {_relax_cfg_err}", file=sys.stderr)
    sys.exit(1)

# Ensure binaries are executable with correct PyRosetta mode
ensure_binaries_executable(use_pyrosetta=use_pyrosetta)
_AFTER_BACKEND_INIT_MONO_NS = time.monotonic_ns()

_telemetry = None
_device_sampler = None
if _telemetry_mod is not None and _telemetry_mod.telemetry_enabled():
    try:
        _cvd_first = ((os.environ.get("CUDA_VISIBLE_DEVICES") or "").split(",")[0].strip() or None)
        _tel_device_id = (
            os.environ.get("BINDCRAFT_WORKER_GPU_UUID")
            or os.environ.get("BINDCRAFT_WORKER_GPU")
            or _single_worker_gpu
            or _cvd_first
            or ("metal:0" if sys.platform == "darwin" else "0")
        )
        _is_tpu_dev = bool(_design_workers_mod._is_tpu_gpu_id(str(_tel_device_id)) or _design_workers_mod._tpu_active())
        _is_metal_dev = (not _is_tpu_dev) and bool(_design_workers_mod._is_metal_gpu_id(str(_tel_device_id)) or sys.platform == "darwin")
        _tel_platform = "tpu" if _is_tpu_dev else ("metal" if _is_metal_dev else "cuda")
        _tel_memory_cap = None
        _env_worker_cap = os.environ.get("BINDCRAFT_WORKER_MEMORY_CAP")
        if _env_worker_cap:
            try:
                _tel_memory_cap = float(_env_worker_cap)
            except ValueError:
                _tel_memory_cap = None
        if _tel_memory_cap is None and isinstance(_single_worker_mem_info, dict) and _single_worker_mem_info.get("cap") is not None:
            _tel_memory_cap = float(_single_worker_mem_info["cap"])
        if _tel_memory_cap is None:
            _raw_cap_cfg = (multi_gpu_config or {}).get("gpu_memory_cap", "auto")
            _tel_memory_cap = _design_workers_mod.resolve_effective_gpu_memory_cap(
                _raw_cap_cfg, platform_name=_tel_platform
            )
        if isinstance(_active_fast_kernels, dict):
            _activated_kernels = {
                k: v for k, v in _active_fast_kernels.items() if k != "xla_cache" and v
            }
            _fast_kernels_active = bool(_activated_kernels)
        else:
            _activated_kernels = None
            _fk_env = (
                "FREEBINDCRAFT_TPU_FAST_KERNELS" if _is_tpu_dev
                else ("FREEBINDCRAFT_METAL_FAST_KERNELS" if _is_metal_dev else "FREEBINDCRAFT_CUDA_FAST_KERNELS")
            )
            _fk_env_disabled = os.environ.get(_fk_env, "1").strip().lower() in ("0", "false", "f", "no", "n", "off")
            _fast_kernels_active = (not getattr(args, "no_fast_kernels", False)) and (not _fk_env_disabled)

        _telemetry = _telemetry_mod.TelemetryRecorder(
            target_settings["design_path"],
            invocation_id=invocation_id,
            role="worker",
            worker_id=0 if worker_id is None else int(worker_id),
            device_id=str(_tel_device_id),
        )
        _telemetry.emit(
            "manifest",
            **_telemetry_mod.collect_host_manifest(
                design_path=target_settings["design_path"],
                worker_count=int(worker_count or 1),
                scoring_backend=scoring_backend,
                cache_enabled=True,
                memory_cap=_tel_memory_cap,
                fast_kernels_enabled=_fast_kernels_active,
                extra={
                    "settings_file": settings_file,
                    "filters_file": filters_file,
                    "advanced_file": advanced_file,
                    "target_lengths": list(target_settings.get("lengths") or []),
                    "number_of_final_designs": int(target_settings.get("number_of_final_designs", 0)),
                    "co_tenants": int(os.environ.get("BINDCRAFT_GPU_CO_TENANTS") or 1),
                    "is_coordinator_worker": bool(is_coordinator_worker),
                    "worker_gpu_card": os.environ.get("BINDCRAFT_WORKER_GPU"),
                    "kernel_backend": os.environ.get("FREEBINDCRAFT_KERNEL_BACKEND", "auto"),
                    "active_fast_kernels": _activated_kernels,
                    "early_exit_policy": (
                        {
                            "mode": _early_exit_policy.mode,
                            "active": _early_exit_policy.active,
                            "enforcing": _early_exit_policy.enforcing,
                            "protocol_family": _early_exit_policy.protocol_family,
                            "tier": _early_exit_policy.tier,
                            "reason": _early_exit_policy.reason,
                            "model_version": _early_exit_policy.model_version,
                        }
                        if _early_exit_policy is not None
                        else None
                    ),
                    "pyrosetta_async_workers": (
                        int(_pyrosetta_async_pool.num_workers)
                        if _pyrosetta_async_pool is not None
                        else 0
                    ),
                    "pyrosetta_async_queue_depth": int(_pyrosetta_async_q_depth or 0),
                    "screen_all_mpnn": bool(_mpnn_selection_policy.screen_all_mpnn),
                    "af2_rank_metric": _mpnn_selection_policy.af2_rank_metric,
                    "mol1_pool_active": bool(_mpnn_selection_policy.mol1_pool_active),
                    "mol1_pool_cap": int(_mpnn_selection_policy.mol1_pool_cap),
                    "mpnn_selection_reason": _mpnn_selection_policy.reason,
                    "relax_backend": relax_backend,
                    "trajectory_relax_backend": trajectory_relax_backend,
                },
            ),
        )
        _telemetry.emit(
            "worker_init",
            flush=True,
            t_import_jax_s=round((_AFTER_JAX_INIT_MONO_NS - _PROCESS_START_MONO_NS) / 1e9, 6),
            t_backend_init_s=round((_AFTER_BACKEND_INIT_MONO_NS - _AFTER_JAX_INIT_MONO_NS) / 1e9, 6),
            mem_init=_telemetry_mod.sample_worker_memory(),
        )
        if not is_coordinator_worker and not _is_tpu_dev:
            _single_uuids = None if _is_metal_dev else ([str(_tel_device_id)] if _tel_device_id else None)
            _device_sampler = _telemetry_mod.DeviceTelemetrySampler(
                target_settings["design_path"],
                invocation_id=invocation_id,
                platform_mode=_tel_platform,
                gpu_uuids=_single_uuids,
                interval_seconds=2.0 if _is_metal_dev else 1.0,
            )
            _device_sampler.start()

        _tel_cleaned = {"done": False}

        def _cleanup_telemetry():
            if _tel_cleaned["done"]:
                return
            _tel_cleaned["done"] = True
            if _device_sampler is not None:
                try:
                    _device_sampler.stop()
                except Exception:
                    pass
            if _telemetry is not None:
                try:
                    _telemetry.close()
                except Exception:
                    pass

        atexit.register(_cleanup_telemetry)
    except Exception as _tel_err:
        warnings.warn(f"Telemetry initialization failed ({_tel_err}); disabling telemetry.", RuntimeWarning)
        _telemetry = None
        _device_sampler = None

# Register standalone SIGTERM unwinding unconditionally (not gated on telemetry)
# so driver finally:/atexit cleanup tears down persistent worker pools (e.g.
# async PyRosetta / tmol) cleanly even when BINDCRAFT_TELEMETRY=0.
if (
    not is_coordinator_worker
    and threading.current_thread() is threading.main_thread()
    and signal.getsignal(signal.SIGTERM) == signal.SIG_DFL
):
    def _handle_standalone_sigterm(signum, _frame):
        # Do NOT acquire recorder locks or close pools inside the signal handler:
        # raising SystemExit unwinds active locks and driver finally:/atexit blocks.
        raise SystemExit(128 + int(signum))
    signal.signal(signal.SIGTERM, _handle_standalone_sigterm)

print(f"Running binder design for target {settings_file}")
print(f"Design settings used: {advanced_file}")
print(f"Filtering designs based on {filters_file}")

####################################
# initialise counters
script_start_time = time.time()
scoring_backend = globals().get("scoring_backend")
_ledger = globals().get("_campaign_ledger")
_cs_mod = globals().get("_campaign_state_mod")
_dw_mod = globals().get("_design_workers_mod")
_tel = globals().get("_telemetry")
_tel_mod = globals().get("_telemetry_mod")
_worker_id = globals().get("worker_id")
_worker_count = int(globals().get("worker_count", 1) or 1)
_state_worker_id = 0 if _worker_id is None else int(_worker_id)
_coordinator_worker = bool(globals().get("is_coordinator_worker", False))
_invocation_id = globals().get("invocation_id")
_driver_stop_reason = None
_tmol_prewarm_triggered = False
_mol1_inline_state = {"deferred": False, "manifest": None, "cf_bin": None}
trajectory_n = 1
accepted_designs = 0
attempted_trajectories = 0
_rl_mod = globals().get("_runtime_lifecycle_mod")
_vs_mod = globals().get("_val_scan_mod")

class _NoopCtx:
    def __enter__(self):
        return None
    def __exit__(self, *args):
        return False
_worker_mem_cap = globals().get("_tel_memory_cap")
if _worker_mem_cap is None:
    _env_wcap = os.environ.get("BINDCRAFT_WORKER_MEMORY_CAP")
    if _env_wcap:
        try:
            _worker_mem_cap = float(_env_wcap)
        except ValueError:
            _worker_mem_cap = None
if _worker_mem_cap is None:
    _sw_info = globals().get("_single_worker_mem_info")
    if isinstance(_sw_info, dict) and _sw_info.get("cap") is not None:
        _worker_mem_cap = float(_sw_info["cap"])
if _worker_mem_cap is None and _dw_mod is not None and hasattr(_dw_mod, "resolve_effective_gpu_memory_cap"):
    _mgc = globals().get("multi_gpu_config")
    if isinstance(_mgc, dict):
        _wplat = "metal" if sys.platform == "darwin" else "cuda"
        _worker_mem_cap = _dw_mod.resolve_effective_gpu_memory_cap(
            _mgc.get("gpu_memory_cap", "auto"), platform_name=_wplat
        )

_val_length_range = None
if isinstance(target_settings.get("lengths"), (list, tuple)) and target_settings["lengths"]:
    _val_length_range = (int(min(target_settings["lengths"])), int(max(target_settings["lengths"])))

if _rl_mod is not None and hasattr(_rl_mod, "resolve_effective_runtime_role_slots"):
    _design_slots, _complex_slots, _binder_slots = _rl_mod.resolve_effective_runtime_role_slots(
        memory_cap=_worker_mem_cap,
        target_len=globals().get("_target_res"),
        length_range=_val_length_range,
        max_total_len=globals().get("_total_res"),
        starting_pdb=target_settings.get("starting_pdb"),
        chain=target_settings.get("chains"),
    )
else:
    _design_slots = _complex_slots = _binder_slots = None

try:
    from functions import mpnn_patches as _mpnn_patches_mod
    if (
        _val_length_range is not None
        and globals().get("_target_res")
        and hasattr(_mpnn_patches_mod, "configure_mpnn_length_range")
    ):
        _mpnn_patches_mod.configure_mpnn_length_range(
            int(globals()["_target_res"]) + _val_length_range[0],
            int(globals()["_target_res"]) + _val_length_range[1],
        )
except Exception:
    pass

trajectory_runtime = TrajectoryDesignRuntime(
    max_cached_lengths=_design_slots,
    length_range=_val_length_range,
)
validation_runtime = (
    ValidationModelRuntime(
        max_cached_lengths=_complex_slots,
        max_binder_lengths=_binder_slots,
        length_range=_val_length_range,
    )
    if ("ValidationModelRuntime" in globals())
    else None
)
_seen_design_lengths = set()
if _rl_mod is not None and hasattr(_rl_mod, "BackgroundRuntimeCompiler"):
    try:
        _bg_compiler = _rl_mod.BackgroundRuntimeCompiler(
            in_campaign_loop=True, memory_cap=_worker_mem_cap
        )
    except TypeError:
        _bg_compiler = _rl_mod.BackgroundRuntimeCompiler(in_campaign_loop=True)
else:
    _bg_compiler = None

def accepted_output_names():
    return {name for name in os.listdir(design_paths["Accepted"])
            if name.endswith('.pdb') and not name.startswith('.') and '.debug_' not in name}

def _matched_accepted_count():
    if _ledger is not None and _cs_mod is not None:
        return len(_cs_mod.matched_accepted_designs(design_paths, mpnn_csv))
    return len(accepted_output_names())

def _effective_design_slot_count():
    if _ledger is not None and hasattr(_ledger, "effective_design_slots"):
        _a_cnt, _r_cnt = _ledger.effective_design_slots(design_paths)
        return int(_a_cnt) + int(_r_cnt)
    return _matched_accepted_count()

def _authoritative_completed_trajectories():
    """Return persisted completed trajectory count from campaign_state (fallback to local counter)."""
    if _ledger is not None:
        try:
            if hasattr(_ledger, "completed_trajectories_count"):
                return int(_ledger.completed_trajectories_count())
            if hasattr(_ledger, "snapshot"):
                snap = _ledger.snapshot()
                if isinstance(snap, dict):
                    return int(snap.get("completed_trajectories", 0))
        except Exception:
            pass
    return max(0, int(trajectory_n) - 1)

def _can_overlap_cross_trajectory_budget(pending_candidates=1):
    """Check whether campaign limits and resumed monitoring allow starting trajectory N+1 while N drains."""
    _sel_pol_cross = globals().get("_mpnn_selection_policy")
    if _sel_pol_cross is not None and getattr(_sel_pol_cross, "mol1_pool_active", False):
        return False
    _pending_n = max(1, int(pending_candidates))
    _completed_after_pending = _authoritative_completed_trajectories() + 1
    if int(globals().get("_worker_count", 1)) > 1:
        return False
    _slot_count_fn = globals().get("_effective_design_slot_count") or _matched_accepted_count
    if (_slot_count_fn() + _pending_n) >= int(target_settings["number_of_final_designs"]):
        return False
    if args.max_attempts is not None and attempted_trajectories >= int(args.max_attempts):
        return False
    _max_traj = advanced_settings.get("max_trajectories")
    if _max_traj and _completed_after_pending >= int(_max_traj):
        return False
    if advanced_settings.get("enable_rejection_check"):
        _start_mon = int(advanced_settings.get("start_monitoring", 600))
        if _completed_after_pending >= _start_mon:
            return False
    return True

def _check_cross_traj_runtime_ok(relax_backend_arg=None):
    _pyro_pool = globals().get("_pyrosetta_async_pool")
    if globals().get("scoring_backend") == "pyrosetta":
        rb = str(relax_backend_arg or "").strip().lower()
        return bool(_pyro_pool is not None and rb != "omm-cuda")
    if not callable(_cross_traj_enabled_fn):
        return False
    try:
        return bool(_cross_traj_enabled_fn(relax_backend=relax_backend_arg))
    except TypeError:
        return bool(_cross_traj_enabled_fn())

def _copy_output_file(src, dst):
    return _cs_mod.atomic_copy_file(src, dst) if _cs_mod is not None else shutil.copy(src, dst)


def _record_accepted_final_row(row_values, accepted_pdb_path=None):
    if _cs_mod is not None:
        if accepted_pdb_path is not None and not _cs_mod.is_valid_accepted_pdb_path(accepted_pdb_path):
            print(
                f"Warning: skipping provisional final_design_stats.csv update because accepted PDB is invalid or empty: {accepted_pdb_path}",
                flush=True,
            )
            return False
        _design_id = row_values[1] if len(row_values) > 1 else "design"
        _dp = globals().get("design_paths")
        _expected_min = len(_cs_mod.valid_accepted_pdb_map(_dp)) if _dp else None
        try:
            _cs_mod.locked_append_provisional_final_row(
                final_csv,
                row_values,
                final_labels or None,
                expected_min_rows=_expected_min,
            )
            return True
        except _cs_mod.InventoryValidationError as _corrupt_err:
            # If provisional final_design_stats.csv is corrupted, truncated, or missing prior
            # accepted rows, reconstitute it live from authoritative Accepted/ + mpnn_design_stats.csv.
            _mcsv = globals().get("mpnn_csv")
            _dlabels = globals().get("design_labels")
            if _dp and _mcsv and _dlabels and final_labels:
                try:
                    _rebuilt = _cs_mod.locked_reconcile_provisional_final_csv(
                        design_paths=_dp,
                        mpnn_csv=_mcsv,
                        final_labels=final_labels,
                        final_csv=final_csv,
                        design_labels=_dlabels,
                        rank_by=globals().get("rank_by_column"),
                        preserve_existing_valid=True,
                    )
                    print(
                        f"Warning: rebuilt corrupted provisional final_design_stats.csv ({_rebuilt} design(s)) "
                        f"from Accepted/ and mpnn_design_stats.csv after: {_corrupt_err}",
                        flush=True,
                    )
                    return True
                except (OSError, _cs_mod.InventoryValidationError) as _rebuild_err:
                    _corrupt_err = _rebuild_err
            _msg = f"Warning: failed to update provisional final_design_stats.csv for {_design_id}: {_corrupt_err}"
            print(_msg, flush=True)
            import warnings as _prov_warnings
            _prov_warnings.warn(_msg, RuntimeWarning)
            return False
        except (OSError, ValueError) as _final_err:
            _msg = f"Warning: failed to update provisional final_design_stats.csv for {_design_id}: {_final_err}"
            print(_msg, flush=True)
            import warnings as _prov_warnings
            _prov_warnings.warn(_msg, RuntimeWarning)
            return False
    else:
        insert_data(final_csv, row_values, final_labels or None)
        return True

def _log_rejected_mpnn(mpnn_name, sequence, failed_cols):
    if _cs_mod is not None:
        row = {'Design': mpnn_name, 'Sequence': sequence, **{col: 1 for col in failed_cols}}
        _cs_mod.locked_append_dict_csv_row(
            rejected_mpnn_full_stats_csv,
            row,
            default_columns=globals().get("rejected_stats_columns"),
            missing_fill=0,
        )
    else:
        row_list = [mpnn_name, sequence] + [
            1 if col in failed_cols else 0 for col in filter_column_names_for_rejected_log
        ]
        insert_data(rejected_mpnn_full_stats_csv, row_list)

### start design loop
_pyro_pool_init = globals().get("_pyrosetta_async_pool")
_pyro_mod_init = globals().get("_pyrosetta_async_mod")
if scoring_backend == "tmol" and "AsyncTmolDrainQueue" in globals():
    _tmol_drain_slot = AsyncTmolDrainQueue(
        max_depth=resolve_async_tmol_queue_depth(
            relax_backend=globals().get("relax_backend"),
            poses_per_candidate=len(prediction_models),
        )
    )
elif (
    scoring_backend == "pyrosetta"
    and _pyro_pool_init is not None
    and _pyro_mod_init is not None
    and "AsyncTmolDrainQueue" in globals()
):
    _pyro_q_init = int(globals().get("_pyrosetta_async_q_depth") or 0)
    if _pyro_q_init < 1:
        _pyro_q_init = _pyro_mod_init.resolve_async_pyrosetta_queue_depth(
            _pyro_pool_init.num_workers,
            poses_per_candidate=len(prediction_models),
            num_seqs=int(advanced_settings.get("num_seqs", 20) or 20),
        )
    _tmol_drain_slot = AsyncTmolDrainQueue(max_depth=_pyro_q_init)
else:
    _tmol_drain_slot = None
_active_unadopted_tmol_scope = None


def _apply_tmol_drain_result(_res):
    global accepted_designs, trajectory_n
    if isinstance(_res, dict):
        accepted_designs += int(_res.get("accepted_delta", 0))
        if _res.get("trajectory_done"):
            trajectory_n += 1


def _pre_signal_async_tmol_abort(_current_scope=None):
    _pyro_pool_ab = globals().get("_pyrosetta_async_pool")
    if _pyro_pool_ab is not None and hasattr(_pyro_pool_ab, "halt_dispatch"):
        try:
            _pyro_pool_ab.halt_dispatch()
        except Exception:
            pass
    for _sc in (_current_scope, _active_unadopted_tmol_scope):
        if _sc is not None:
            _sc_job = getattr(_sc, "job", None)
            if _sc_job is not None:
                _req_ab = getattr(_sc_job, "request_abort", None)
                if callable(_req_ab):
                    try:
                        _req_ab()
                    except Exception:
                        pass
    if _tmol_drain_slot is not None and hasattr(_tmol_drain_slot, "pre_signal_abort"):
        _tmol_drain_slot.pre_signal_abort()


_cross_traj_enabled_fn = globals().get("async_tmol_cross_traj_enabled")
_tmol_relax_and_score_fn = globals().get("tmol_relax_and_score_subprocess")
_tmol_fused_enabled_fn = globals().get("tmol_fused_relax_score_enabled")


def _load_attempt_manifest_from_env():
    """Optional immutable CRN benchmark manifest from FREEBINDCRAFT_ATTEMPT_MANIFEST."""
    manifest_path = os.environ.get("FREEBINDCRAFT_ATTEMPT_MANIFEST", "").strip()
    if not manifest_path:
        return None
    with open(manifest_path, "r", encoding="utf-8") as _mf:
        payload = json.load(_mf)
    entries = payload.get("attempts") if isinstance(payload, dict) else payload
    if not isinstance(entries, list) or not entries:
        raise ValueError(f"FREEBINDCRAFT_ATTEMPT_MANIFEST must contain a non-empty attempts list: {manifest_path}")
    normalized = []
    for idx, item in enumerate(entries):
        if not isinstance(item, dict) or "length" not in item or "seed" not in item:
            raise ValueError(f"Invalid manifest entry at index {idx}: {item!r}")
        _seed_i = int(item["seed"])
        _len_i = int(item["length"])
        _mpnn_seed_i = (
            int(item["mpnn_seed"])
            if item.get("mpnn_seed") is not None
            else (((_seed_i * 2654435761) ^ ((idx + 1) * 0x5A17C3E1)) & 0x7FFFFFFF)
        )
        normalized.append({
            "attempt_id": int(item.get("attempt_id", idx)),
            "length": _len_i,
            "seed": _seed_i,
            "helicity": float(item["helicity"]) if item.get("helicity") is not None else None,
            "mpnn_seed": _mpnn_seed_i,
        })
    print(f"Loaded {len(normalized)} immutable CRN attempts from FREEBINDCRAFT_ATTEMPT_MANIFEST={manifest_path}")
    return normalized


_attempt_manifest = _load_attempt_manifest_from_env()
if _attempt_manifest is not None and (int(globals().get("_worker_count", 1) or 1) > 1 or bool(globals().get("_coordinator_worker", False))):
    raise RuntimeError(
        "FREEBINDCRAFT_ATTEMPT_MANIFEST requires a single design driver "
        "(use 1 GPU and --workers-per-gpu 1 so attempt order and seeds stay immutable)."
    )
_manifest_cursor = 0
_metal_batched_design_queue = []
_metal_batched_design_engines = {}


def _resolve_metal_fast_kernels_ok():
    """Return True iff Metal fast kernels are enabled by CLI flags, env, and metal_utils."""
    if bool(getattr(args, "no_fast_kernels", False)):
        return False
    _fk_raw = os.environ.get("FREEBINDCRAFT_METAL_FAST_KERNELS", "").strip().lower()
    if _fk_raw in ("0", "false", "f", "no", "n", "off"):
        return False
    _nfk_raw = os.environ.get("FREEBINDCRAFT_NO_FAST_KERNELS", "").strip().lower()
    if _nfk_raw in ("1", "true", "t", "yes", "y", "on"):
        return False
    _sys_fk = globals().get("sys") or __import__("sys")
    _mu_fk = globals().get("metal_utils") or _sys_fk.modules.get("functions.metal_utils")
    _fn_fk = getattr(_mu_fk, "metal_fast_kernels_enabled", None) if _mu_fk is not None else None
    if callable(_fn_fk):
        try:
            return bool(_fn_fk())
        except Exception:
            return False
    return True


def _discard_metal_batched_design_queue():
    """Discard staged sibling outputs and release buffered Metal batched-design claims."""
    while _metal_batched_design_queue:
        _b_cid, _, _b_outcome = _metal_batched_design_queue.pop(0)
        _discard_fn = getattr(_b_outcome, "discard_staged", None)
        if callable(_discard_fn):
            try:
                _discard_fn()
            except Exception:
                pass
        if _ledger is not None and _b_cid is not None:
            try:
                _ledger.finish_trajectory(
                    _b_cid,
                    _state_worker_id,
                    completed=False,
                    design_paths=design_paths,
                    expected_invocation_id=_invocation_id,
                )
            except Exception:
                pass


_bg_wait_on_close = True
try:
    while True:
        _attempt_start_mono_ns = time.monotonic_ns()
        _attempt_start_utc_ns = time.time_ns()
        if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
            _dr_ok, _dr_res = _tmol_drain_slot.drain_if_ready()
            if _dr_ok:
                _apply_tmol_drain_result(_dr_res)
        _cross_traj_active_here = bool(
            _tmol_drain_slot is not None and _tmol_drain_slot.has_pending
        )
        if _cross_traj_active_here:
            _top_max_mpnn = max(1, int(advanced_settings.get("max_mpnn_sequences", 2) or 2))
            _top_eff_pend = min(int(getattr(_tmol_drain_slot, "pending_count", 1)), _top_max_mpnn)
            _can_keep_cross = (
                _can_overlap_cross_trajectory_budget(
                    pending_candidates=_top_eff_pend
                )
                and _check_cross_traj_runtime_ok(globals().get("relax_backend"))
                and not (
                    globals().get("_attempt_manifest") is not None
                    and int(globals().get("_manifest_cursor", 0)) >= len(globals().get("_attempt_manifest"))
                )
            )
            if not _can_keep_cross:
                _apply_tmol_drain_result(_tmol_drain_slot.drain())
                _cross_traj_active_here = False

        if (
            globals().get("_attempt_manifest") is not None
            and int(globals().get("_manifest_cursor", 0)) >= len(globals().get("_attempt_manifest"))
        ):
            if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                _apply_tmol_drain_result(_tmol_drain_slot.drain())
            _driver_stop_reason = "manifest_exhausted"
            print(f"Attempt manifest exhausted ({len(globals().get('_attempt_manifest'))} attempts), stopping execution.")
            check_accepted_designs(design_paths, mpnn_csv, final_labels, final_csv,
                                   advanced_settings, target_settings, design_labels,
                                   rank_by=rank_by_column, finalize=True)
            break

        _c_mod_loop = globals().get("_contracts_mod")
        rank_by_column = (
            _c_mod_loop.resolve_rank_by_column(args.rank_by)
            if _c_mod_loop is not None
            else ("Mol1_Interface_ipTM" if getattr(args, "rank_by", "i_pTM") == "mol1" else f"Average_{args.rank_by}")
        )
        active_claim_id = None
        _precomputed_batched_spec = None
        _precomputed_batched_outcome = None

        if _metal_batched_design_queue:
            _stop_buffered = False
            if _ledger is not None:
                if _coordinator_worker and _dw_mod is not None and not _dw_mod.coordinator_pid_alive():
                    _stop_buffered = True
                elif (
                    hasattr(_ledger, "check_stop_before_queued_claim")
                    and _ledger.check_stop_before_queued_claim(
                        design_paths=design_paths,
                        enable_rejection_check=bool(advanced_settings.get("enable_rejection_check", False)),
                        start_monitoring=int(advanced_settings.get("start_monitoring", 600)),
                        acceptance_rate=float(advanced_settings.get("acceptance_rate", 0.01)),
                        expected_invocation_id=_invocation_id,
                    )
                    is not None
                ):
                    _stop_buffered = True
                elif check_accepted_designs(
                    design_paths, mpnn_csv, final_labels, final_csv,
                    advanced_settings, target_settings, design_labels, rank_by=rank_by_column,
                ):
                    _stop_buffered = True
            else:
                if (
                    check_accepted_designs(
                        design_paths, mpnn_csv, final_labels, final_csv,
                        advanced_settings, target_settings, design_labels, rank_by=rank_by_column,
                    )
                    or (args.max_attempts is not None and attempted_trajectories >= args.max_attempts)
                    or check_n_trajectories(design_paths, advanced_settings)
                ):
                    _stop_buffered = True
            if _stop_buffered:
                _discard_metal_batched_design_queue()
            else:
                active_claim_id, _precomputed_batched_spec, _precomputed_batched_outcome = (
                    _metal_batched_design_queue.pop(0)
                )
                _pub_fn = getattr(_precomputed_batched_outcome, "publish_to_canonical", None)
                if callable(_pub_fn):
                    try:
                        _pub_fn(design_paths, failure_csv)
                    except BaseException:
                        _disc_pub_fn = getattr(_precomputed_batched_outcome, "discard_staged", None)
                        if callable(_disc_pub_fn):
                            try:
                                _disc_pub_fn()
                            except Exception:
                                pass
                        if _ledger is not None and active_claim_id is not None:
                            try:
                                _ledger.finish_trajectory(
                                    active_claim_id,
                                    _state_worker_id,
                                    completed=False,
                                    design_paths=design_paths,
                                    expected_invocation_id=_invocation_id,
                                )
                            except Exception:
                                pass
                        raise

        if _precomputed_batched_outcome is not None:
            pass
        elif _ledger is not None:
            if _coordinator_worker and _dw_mod is not None and not _dw_mod.coordinator_pid_alive():
                if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                    _apply_tmol_drain_result(_tmol_drain_slot.drain())
                print("Coordinator process is no longer alive; stopping worker cleanly.")
                break
            active_claim_id, _stop_reason, _ = _ledger.claim_trajectory(
                _state_worker_id,
                design_paths=design_paths,
                enable_rejection_check=bool(advanced_settings.get("enable_rejection_check", False)),
                start_monitoring=int(advanced_settings.get("start_monitoring", 600)),
                acceptance_rate=float(advanced_settings.get("acceptance_rate", 0.01)),
                expected_invocation_id=_invocation_id,
            )
            if active_claim_id is None:
                if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                    _apply_tmol_drain_result(_tmol_drain_slot.drain())
                _driver_stop_reason = _stop_reason
                if _stop_reason == "pool_ready":
                    print("Campaign design slots reserved in Mol-1 pools; stopping design worker for batched Mol-1 selection.", flush=True)
                elif _stop_reason == "max_attempts_reached":
                    print(f"Attempt limit of {args.max_attempts} reached, stopping execution.")
                elif _stop_reason == "max_trajectories_reached":
                    print(f"Target number of {advanced_settings.get('max_trajectories')} trajectories reached, stopping execution...")
                elif _stop_reason == "low_acceptance_rate":
                    print("The ratio of successful designs is lower than defined acceptance rate! Consider changing your design settings!")
                    print("Script execution stopping...")
                elif _stop_reason == "worker_failed":
                    print("Sibling worker failed; stopping new trajectory claims cleanly.")
                if _coordinator_worker and _stop_reason:
                    _ledger.record_worker_stop_reason(
                        _state_worker_id,
                        _stop_reason,
                        expected_invocation_id=_invocation_id,
                    )
                break
        else:
            # Compatibility path for standalone / non-coordinator driver tests (tests/test_multi_gpu_campaign.py).
            final_designs_reached = check_accepted_designs(design_paths, mpnn_csv, final_labels, final_csv, advanced_settings, target_settings, design_labels, rank_by=rank_by_column)
            if final_designs_reached:
                _driver_stop_reason = "goal_reached"
                break
            if args.max_attempts is not None and attempted_trajectories >= args.max_attempts:
                _driver_stop_reason = "max_attempts_reached"
                print(f"Attempt limit of {args.max_attempts} reached, stopping execution.")
                check_accepted_designs(design_paths, mpnn_csv, final_labels, final_csv,
                                       advanced_settings, target_settings, design_labels,
                                       rank_by=rank_by_column, finalize=True)
                break
            if check_n_trajectories(design_paths, advanced_settings):
                _driver_stop_reason = "max_trajectories_reached"
                check_accepted_designs(design_paths, mpnn_csv, final_labels, final_csv,
                                       advanced_settings, target_settings, design_labels,
                                       rank_by=rank_by_column, finalize=True)
                break

        attempt_completed = False
        _traj_deferred = False
        _traj_tel = (
            _tel_mod.TrajectoryTelemetry(
                attempt_index=attempted_trajectories + 1,
                claim_id=active_claim_id,
                start_mono_ns=_attempt_start_mono_ns,
                start_utc_ns=_attempt_start_utc_ns,
            )
            if (_tel is not None and _tel.enabled and _tel_mod is not None)
            else None
        )
        _traj_tel_started = False
        _traj_skip_reason = None
        try:
            trajectory_start_time = time.time()
            _manifest_list = globals().get("_attempt_manifest")
            _manifest_mpnn_seed = None
            if _precomputed_batched_spec is not None:
                seed = int(_precomputed_batched_spec.seed)
                length = int(_precomputed_batched_spec.length)
                helicity_value = float(_precomputed_batched_spec.helicity_value)
                design_name = str(_precomputed_batched_spec.design_name)
                trajectory_exists = False
                trajectory_dirs = ["Trajectory", "Trajectory/Relaxed", "Trajectory/LowConfidence", "Trajectory/Clashing"]
            elif _manifest_list is not None:
                _manifest_entry = _manifest_list[_manifest_cursor]
                _manifest_cursor += 1
                seed = int(_manifest_entry["seed"])
                length = int(_manifest_entry["length"])
                _manifest_mpnn_seed = int(_manifest_entry["mpnn_seed"])
                if _manifest_entry.get("helicity") is not None:
                    helicity_value = float(_manifest_entry["helicity"])
                else:
                    np.random.seed((seed ^ 0x1B873593) & 0x7FFFFFFF)
                    helicity_value = load_helicity(advanced_settings)
                np.random.seed(seed)
            else:
                seed = int(np.random.randint(0, high=999999, size=1, dtype=int)[0])

                samples = np.arange(min(target_settings["lengths"]), max(target_settings["lengths"]) + 1)
                length = int(np.random.choice(samples))

                helicity_value = load_helicity(advanced_settings)

            trajectory_dirs = ["Trajectory", "Trajectory/Relaxed", "Trajectory/LowConfidence", "Trajectory/Clashing"]
            if _precomputed_batched_spec is not None:
                pass
            elif _manifest_list is not None:
                design_name = target_settings["binder_name"] + "_l" + str(length) + "_s" + str(seed)
                if _ledger is not None:
                    if not _ledger.reserve_design_name(
                        active_claim_id, design_name, design_paths, expected_invocation_id=_invocation_id
                    ):
                        raise RuntimeError(
                            f"Immutable attempt manifest collision for {design_name!r}; "
                            "run against a fresh output directory with unique manifest entries."
                        )
                    trajectory_exists = False
                else:
                    trajectory_exists = any(
                        os.path.exists(os.path.join(design_paths[trajectory_dir], design_name + ".pdb"))
                        for trajectory_dir in trajectory_dirs
                    )
                    if trajectory_exists:
                        raise RuntimeError(
                            f"Immutable attempt manifest collision for {design_name!r}; "
                            "run against a fresh output directory with unique manifest entries."
                        )
            elif _ledger is not None:
                trajectory_exists = True
                for _seed_try in range(64):
                    design_name = target_settings["binder_name"] + "_l" + str(length) + "_s" + str(seed)
                    if _ledger.reserve_design_name(
                        active_claim_id, design_name, design_paths, expected_invocation_id=_invocation_id
                    ):
                        trajectory_exists = False
                        break
                    seed = int(np.random.randint(0, high=999999, size=1, dtype=int)[0])
            else:
                design_name = target_settings["binder_name"] + "_l" + str(length) + "_s"+ str(seed)
                trajectory_exists = any(os.path.exists(os.path.join(design_paths[trajectory_dir], design_name + ".pdb")) for trajectory_dir in trajectory_dirs)

            if not trajectory_exists:
                attempted_trajectories += 1
                complex_prediction_model = None
                binder_prediction_model = None
                print("Starting trajectory: "+design_name)
                # Ensure any background task left over from a prior early-exit trajectory
                # finishes/cancels before touching validation_runtime or entering Step-1 compile.
                if _bg_compiler is not None:
                    if hasattr(_bg_compiler, "drain_and_cancel"):
                        _bg_compiler.drain_and_cancel()
                    elif hasattr(_bg_compiler, "wait_all"):
                        _bg_compiler.wait_all()
                if validation_runtime is not None and validation_runtime.length not in (None, length):
                    _vr_warm_same_bucket = bool(
                        hasattr(validation_runtime, "has_warm_complex")
                        and validation_runtime.has_warm_complex(
                            target_settings["starting_pdb"], target_settings["chains"], length
                        )
                    )
                    if getattr(validation_runtime, "max_cached_lengths", 1) <= 1 and not _vr_warm_same_bucket:
                        validation_runtime.invalidate()
                    else:
                        validation_runtime.release_outputs()

                if _traj_tel is not None:
                    _traj_tel_started = True
                    _traj_tel.design_name = design_name
                    _traj_tel.L_binder = int(length)
                    _traj_tel.seed = int(seed)
                    _traj_tel.design_algorithm = str(advanced_settings.get("design_algorithm", ""))
                    _traj_tel.mark_stage("claim_sched_s", next_stage="af2_design_total_s")

                ### Begin binder hallucination
                # When tmol handles interface scoring while an orthogonal relax backend
                # (e.g. omm-cuda) handles trajectory relaxation, pre-warm the singleton
                # persistent tmol worker asynchronously during Trajectory 1 AF2 design so
                # traj_score_s does not pay a synchronous cold worker startup.
                if (
                    not _tmol_prewarm_triggered
                    and scoring_backend == "tmol"
                    and globals().get("trajectory_relax_backend") not in (None, "backend", "auto")
                ):
                    _tmol_prewarm_triggered = True
                    _prewarm_tmol_fn = globals().get("start_tmol_worker_prewarm_async")
                    if callable(_prewarm_tmol_fn):
                        try:
                            _prewarm_tmol_fn(relax_backend=globals().get("trajectory_relax_backend"))
                        except TypeError:
                            _prewarm_tmol_fn()

                _bh_kwargs = {"runtime": trajectory_runtime}
                if _traj_tel is not None:
                    _bh_kwargs["telemetry"] = _traj_tel
                _val_bg_key = None
                if (
                    _bg_compiler is not None
                    and _bg_compiler.enabled
                    and _rl_mod is not None
                    and advanced_settings.get("enable_mpnn", True)
                    and not (advanced_settings.get("predict_initial_guess") or advanced_settings.get("predict_bigbang"))
                ):
                    _val_bg_len = int(length)
                    _val_bg_pad_cap = None
                    if validation_runtime is not None and hasattr(validation_runtime, "resolve_complex_capacity"):
                        try:
                            _, _bg_cap, _bg_pad_active = validation_runtime.resolve_complex_capacity(
                                target_settings["starting_pdb"],
                                target_settings["chains"],
                                _val_bg_len,
                            )
                            if _bg_pad_active:
                                _val_bg_pad_cap = int(_bg_cap)
                        except Exception:
                            _val_bg_pad_cap = None
                    try:
                        _val_bg_key = _rl_mod.build_val_complex_shape_key(
                            target_settings["starting_pdb"],
                            target_settings["chains"],
                            _val_bg_len,
                            advanced_settings,
                            bool(multimer_validation),
                            padded_capacity=_val_bg_pad_cap,
                        )
                    except TypeError:
                        _val_bg_key = _rl_mod.build_val_complex_shape_key(
                            target_settings["starting_pdb"],
                            target_settings["chains"],
                            _val_bg_len,
                            advanced_settings,
                            bool(multimer_validation),
                        )
                    _can_bg_val = validation_runtime is not None
                    _bg_inflight = (
                        _bg_compiler.is_inflight(_val_bg_key)
                        if hasattr(_bg_compiler, "is_inflight")
                        else _bg_compiler.is_known(_val_bg_key)
                    )
                    if validation_runtime is not None:
                        # With resident validation_runtime, still overlap in-memory prep + XLA cache
                        # deserialization whenever the shape/bucket is not resident.
                        _vr_has_warm = (
                            validation_runtime.has_warm_complex(
                                target_settings["starting_pdb"],
                                target_settings["chains"],
                                _val_bg_len,
                            )
                            if hasattr(validation_runtime, "has_warm_complex")
                            else (_val_bg_len in getattr(validation_runtime, "complex_lengths", set()))
                        )
                        _already_warm = _bg_inflight or _vr_has_warm
                    else:
                        _already_warm = True
                    if _can_bg_val and not _already_warm:
                        if hasattr(_rl_mod, "preload_validation_af_params"):
                            _rl_mod.preload_validation_af_params(
                                advanced_settings, bool(multimer_validation)
                            )
                        if hasattr(_rl_mod, "preload_mpnn_model"):
                            _rl_mod.preload_mpnn_model(advanced_settings)
                        _tr_has_warm = (
                            trajectory_runtime.has_warm_design(
                                target_settings["starting_pdb"],
                                target_settings["chains"],
                                _val_bg_len,
                                settings=advanced_settings,
                            )
                            if (trajectory_runtime is not None and hasattr(trajectory_runtime, "has_warm_design"))
                            else (
                                trajectory_runtime is not None
                                and _val_bg_len in getattr(trajectory_runtime, "lengths", set())
                            )
                        )
                        if not _tr_has_warm:
                            _bg_compiler.reset_step1_gate()
                        _val_bg_adv = dict(advanced_settings)
                        _val_bg_pdb = target_settings["starting_pdb"]
                        _val_bg_chains = target_settings["chains"]
                        _val_bg_multimer = bool(multimer_validation)

                        def _bg_precompile_val_complex(
                            _vr=validation_runtime,
                            _pdb=_val_bg_pdb,
                            _ch=_val_bg_chains,
                            _ln=_val_bg_len,
                            _adv=_val_bg_adv,
                            _mv=_val_bg_multimer,
                            _key=_val_bg_key,
                        ):
                            return _rl_mod.precompile_val_complex_background(
                                _pdb,
                                _ch,
                                _ln,
                                _adv,
                                _mv,
                                validation_runtime=_vr,
                                shape_key=_key,
                            )

                        try:
                            _bg_submitted = _bg_compiler.submit_after_step1(
                                _val_bg_key,
                                _bg_precompile_val_complex,
                                use_compile_lock=False,
                                force_resubmit=True,
                            )
                        except TypeError:
                            try:
                                _bg_submitted = _bg_compiler.submit_after_step1(
                                    _val_bg_key, _bg_precompile_val_complex, use_compile_lock=False
                                )
                            except TypeError:
                                _bg_submitted = _bg_compiler.submit_after_step1(
                                    _val_bg_key, _bg_precompile_val_complex
                                )
                        if _bg_submitted:
                            _bh_kwargs["bg_compiler"] = _bg_compiler
                _traj_accepted_mpnn_box = [0]
                _traj_best_iptm_box = [None]
                _pyro_pool_loop = globals().get("_pyrosetta_async_pool")
                if _pyro_pool_loop is not None:
                    _pyro_pool_loop.prewarm_async()
                _ee_mod_loop = globals().get("_early_exit_mod")
                _ee_pol_loop = globals().get("_early_exit_policy")
                if _precomputed_batched_spec is not None:
                    _traj_ee_ctrl = getattr(_precomputed_batched_spec, "early_exit_controller", None)
                else:
                    _traj_ee_ctrl = (
                        _ee_mod_loop.EarlyExitController(_ee_pol_loop, design_name=design_name)
                        if (_ee_mod_loop is not None and _ee_pol_loop is not None and _ee_pol_loop.active)
                        else None
                    )
                if _traj_ee_ctrl is not None:
                    _bh_kwargs["early_exit_controller"] = _traj_ee_ctrl
                _metal_fast_kernels_ok = _resolve_metal_fast_kernels_ok()
                if _precomputed_batched_outcome is not None:
                    trajectory = _precomputed_batched_outcome.trajectory
                else:
                    _used_batched_design = False
                    _alg_wave = str(advanced_settings.get("design_algorithm", "4stage")).strip().lower()
                    _s1a_parity_ok = not (
                        _alg_wave == "4stage"
                        and int(advanced_settings.get("soft_iterations", 75)) < 50
                    )
                    _rem_attempts = None
                    if args.max_attempts is not None:
                        _rem_attempts = max(1, int(args.max_attempts) - (attempted_trajectories - 1))
                    if (
                        _metal_fast_kernels_ok
                        and not _coordinator_worker
                        and int(globals().get("_worker_count", 1) or 1) <= 1
                        and _manifest_list is None
                        and trajectory_runtime is not None
                        and getattr(binder_hallucination, "__module__", "") == "functions.colabdesign_utils"
                        and min(target_settings["lengths"]) == max(target_settings["lengths"])
                        and not bool(advanced_settings.get("random_helicity", False))
                        and not bool(advanced_settings.get("save_trajectory_pickle", False))
                        and not bool(
                            getattr(trajectory_runtime, "padded_design_enabled", False)
                            or getattr(getattr(trajectory_runtime, "model", None), "_fbc_padded_design", False)
                        )
                        and _s1a_parity_ok
                        and (_rem_attempts is None or _rem_attempts > 1)
                    ):
                        _wave_claims = [active_claim_id]
                        _transferred_indices = set()
                        _wave_outcomes = None
                        _wave_stage_dir = os.path.join(design_paths["Trajectory"], ".metal_wave_stage")
                        try:
                            _sys_mbd = globals().get("sys") or __import__("sys")
                            _mbd = _sys_mbd.modules.get("functions.metal_batched_design")
                            if _mbd is None:
                                from functions import metal_batched_design as _mbd
                            _mbd_is_metal_fn = getattr(_mbd, "_is_metal_backend", None)
                            if callable(_mbd_is_metal_fn):
                                _mbd_is_metal = bool(_mbd_is_metal_fn())
                            else:
                                _jax_mbd = _sys_mbd.modules.get("jax")
                                _mbd_is_metal = (
                                    _jax_mbd is not None
                                    and str(_jax_mbd.default_backend()).lower() == "metal"
                                )
                            _mbd_ffi_ok = False
                            if _mbd_is_metal:
                                _mu_mbd = globals().get("metal_utils") or _sys_mbd.modules.get("functions.metal_utils")
                                if _mu_mbd is not None and callable(getattr(_mu_mbd, "native_batched_ffi_available", None)):
                                    _mbd_ffi_ok = bool(_mu_mbd.native_batched_ffi_available())
                                elif callable(getattr(_mbd, "_native_batched_ffi_available", None)):
                                    _mbd_ffi_ok = bool(_mbd._native_batched_ffi_available())
                            _mbd_kill_fn = getattr(_mbd, "_parse_kill_switch_enabled", None)
                            _mbd_env_fn = getattr(_mbd, "parse_metal_design_batch_size_env", None)
                            _mbd_env_ok = (
                                (not callable(_mbd_kill_fn) or bool(_mbd_kill_fn()))
                                and (not callable(_mbd_env_fn) or _mbd_env_fn() != 1)
                            )
                            if (
                                _mbd_is_metal
                                and _mbd_ffi_ok
                                and _mbd_env_ok
                                and _mbd.can_batch_design_settings(
                                    advanced_settings, lengths=[length], helicity_values=[helicity_value],
                                )[0]
                            ):
                                _target_len_est = int(
                                    getattr(getattr(trajectory_runtime, "model", None), "_target_len", 0) or 0
                                )
                                _af_preview = None
                                if _target_len_est <= 0:
                                    _af_preview = trajectory_runtime.prepare(
                                        target_settings["starting_pdb"], target_settings["chains"],
                                        target_settings["target_hotspot_residues"] or None,
                                        length, seed, helicity_value, advanced_settings,
                                    )
                                    _target_len_est = int(getattr(_af_preview, "_target_len", 0) or 0)
                                _af_is_padded = bool(
                                    (_af_preview is not None and getattr(_af_preview, "_fbc_padded_design", False))
                                    or getattr(getattr(trajectory_runtime, "model", None), "_fbc_padded_design", False)
                                )
                                _wave_T = (
                                    1
                                    if _af_is_padded
                                    else _mbd.resolve_metal_design_batch_size(
                                        (_target_len_est + int(length)) if _target_len_est > 0 else None,
                                        co_tenants=int(globals().get("_worker_count", 1) or 1),
                                        fast_kernels=_metal_fast_kernels_ok,
                                        remaining_trajectories=_rem_attempts,
                                    )
                                )
                                if _wave_T >= 2:
                                    _wave_specs = [
                                        _mbd.BatchedTrajectorySpec(
                                            design_name=design_name,
                                            length=int(length),
                                            seed=int(seed),
                                            helicity_value=float(helicity_value),
                                            early_exit_controller=_traj_ee_ctrl,
                                        )
                                    ]
                                    _max_siblings = _wave_T - 1
                                    if _rem_attempts is not None:
                                        _max_siblings = min(_max_siblings, max(0, _rem_attempts - 1))
                                    for _sib_i in range(_max_siblings):
                                        _sib_cid = None
                                        if _ledger is not None:
                                            _sib_cid, _, _ = _ledger.claim_trajectory(
                                                _state_worker_id,
                                                design_paths=design_paths,
                                                enable_rejection_check=bool(advanced_settings.get("enable_rejection_check", False)),
                                                start_monitoring=int(advanced_settings.get("start_monitoring", 600)),
                                                acceptance_rate=float(advanced_settings.get("acceptance_rate", 0.01)),
                                                expected_invocation_id=_invocation_id,
                                            )
                                            if _sib_cid is None:
                                                break
                                            _wave_claims.append(_sib_cid)
                                        _sib_seed = int(np.random.randint(0, high=999999, size=1, dtype=int)[0])
                                        _sib_name = None
                                        for _stry in range(64):
                                            _cand_name = target_settings["binder_name"] + "_l" + str(length) + "_s" + str(_sib_seed)
                                            if _cand_name in {sp.design_name for sp in _wave_specs}:
                                                _sib_seed = int(np.random.randint(0, high=999999, size=1, dtype=int)[0])
                                                continue
                                            if _ledger is not None:
                                                if _ledger.reserve_design_name(
                                                    _sib_cid, _cand_name, design_paths, expected_invocation_id=_invocation_id,
                                                ):
                                                    _sib_name = _cand_name
                                                    break
                                            elif not any(
                                                os.path.exists(os.path.join(design_paths[_td], _cand_name + ".pdb"))
                                                for _td in trajectory_dirs
                                            ):
                                                _sib_name = _cand_name
                                                break
                                            _sib_seed = int(np.random.randint(0, high=999999, size=1, dtype=int)[0])
                                        if _sib_name is None:
                                            break
                                        _sib_ee = (
                                            _ee_mod_loop.EarlyExitController(_ee_pol_loop, design_name=_sib_name)
                                            if (_ee_mod_loop is not None and _ee_pol_loop is not None and _ee_pol_loop.active)
                                            else None
                                        )
                                        _wave_specs.append(
                                            _mbd.BatchedTrajectorySpec(
                                                design_name=_sib_name,
                                                length=int(length),
                                                seed=int(_sib_seed),
                                                helicity_value=float(helicity_value),
                                                early_exit_controller=_sib_ee,
                                            )
                                        )
                                        if _ledger is None:
                                            _wave_claims.append(None)
                                    if len(_wave_specs) >= 2:
                                        _af_wave = (
                                            _af_preview
                                            if _af_preview is not None
                                            else trajectory_runtime.prepare(
                                                target_settings["starting_pdb"], target_settings["chains"],
                                                target_settings["target_hotspot_residues"] or None,
                                                length, seed, helicity_value, advanced_settings,
                                            )
                                        )
                                        if not bool(getattr(_af_wave, "_fbc_padded_design", False)):
                                            _eng_key = (id(_af_wave), int(_wave_T))
                                            _wave_engine = _metal_batched_design_engines.get(_eng_key)
                                            if _wave_engine is None:
                                                _wave_engine = _mbd.MetalBatchedDesignEngine(
                                                    _af_wave,
                                                    int(_wave_T),
                                                    keep_heavy_aux=bool(advanced_settings.get("save_trajectory_pickle", False)),
                                                )
                                                _metal_batched_design_engines[_eng_key] = _wave_engine
                                            _wave_kwargs = dict(
                                                batch_size=int(_wave_T),
                                                design_models=design_models,
                                                design_paths=design_paths,
                                                failure_csv=failure_csv,
                                                engine=_wave_engine,
                                                seed=int(_requested_seed or 0),
                                            )
                                            _inspect_mbd = globals().get("inspect") or __import__("inspect")
                                            try:
                                                _wave_params = _inspect_mbd.signature(_mbd.run_batched_design_wave).parameters
                                            except Exception:
                                                _wave_params = {}
                                            if "defer_sibling_publication" in _wave_params:
                                                _wave_kwargs["defer_sibling_publication"] = True
                                            if "stage_dir" in _wave_params:
                                                _wave_kwargs["stage_dir"] = _wave_stage_dir
                                            print(f"Running Metal T={_wave_T} batched design wave ({len(_wave_specs)} trajectories at L={length})")
                                            _wave_outcomes = _mbd.run_batched_design_wave(
                                                _af_wave,
                                                _wave_specs,
                                                advanced_settings,
                                                **_wave_kwargs,
                                            )
                                            trajectory = _wave_outcomes[0].trajectory
                                            for _qi in range(1, len(_wave_specs)):
                                                _metal_batched_design_queue.append(
                                                    (_wave_claims[_qi], _wave_specs[_qi], _wave_outcomes[_qi])
                                                )
                                                _transferred_indices.add(_qi)
                                            _used_batched_design = True
                        except Exception as _mbd_err:
                            _pub_err_cls = getattr(_mbd, "BatchedWavePublicationError", None)
                            if _pub_err_cls is not None and isinstance(_mbd_err, _pub_err_cls):
                                raise
                            if _ee_mod_loop is not None and _ee_pol_loop is not None and _ee_pol_loop.active:
                                _traj_ee_ctrl = _ee_mod_loop.EarlyExitController(_ee_pol_loop, design_name=design_name)
                                _bh_kwargs["early_exit_controller"] = _traj_ee_ctrl
                            warnings.warn(
                                f"Metal batched design wave fell back to single-trajectory design: {_mbd_err}",
                                RuntimeWarning,
                            )
                            _used_batched_design = False
                        finally:
                            if _wave_outcomes is not None:
                                for _oi in range(1, len(_wave_outcomes)):
                                    if _oi not in _transferred_indices:
                                        _disc_oi = getattr(_wave_outcomes[_oi], "discard_staged", None)
                                        if callable(_disc_oi):
                                            try:
                                                _disc_oi()
                                            except Exception:
                                                pass
                            for _ci in range(1, len(_wave_claims)):
                                _orph_cid = _wave_claims[_ci]
                                if _ci not in _transferred_indices and _ledger is not None and _orph_cid is not None:
                                    try:
                                        _ledger.finish_trajectory(
                                            _orph_cid,
                                            _state_worker_id,
                                            completed=False,
                                            design_paths=design_paths,
                                            expected_invocation_id=_invocation_id,
                                        )
                                    except Exception:
                                        pass
                    if not _used_batched_design:
                        def _run_design_traj():
                            return binder_hallucination(
                                design_name, target_settings["starting_pdb"], target_settings["chains"],
                                target_settings["target_hotspot_residues"], length, seed, helicity_value,
                                design_models, advanced_settings, design_paths, failure_csv, **_bh_kwargs
                            )
                        if _rl_mod is not None and hasattr(_rl_mod, "run_with_cuda_oom_recovery"):
                            def _design_oom_tier1():
                                if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                    _apply_tmol_drain_result(_tmol_drain_slot.drain())
                            def _design_oom_tier2():
                                global _traj_ee_ctrl
                                _design_oom_tier1()
                                if _ee_mod_loop is not None and _ee_pol_loop is not None and _ee_pol_loop.active:
                                    _traj_ee_ctrl = _ee_mod_loop.EarlyExitController(_ee_pol_loop, design_name=design_name)
                                    _bh_kwargs["early_exit_controller"] = _traj_ee_ctrl
                            trajectory = _rl_mod.run_with_cuda_oom_recovery(
                                _run_design_traj,
                                stage=f"design(L={length})",
                                on_tier1=_design_oom_tier1,
                                on_tier2=_design_oom_tier2,
                                bg_compiler=_bg_compiler,
                                runtimes=(validation_runtime, trajectory_runtime),
                            )
                        else:
                            trajectory = _run_design_traj()
                if _traj_tel is not None and hasattr(_traj_tel, "record_design_residency"):
                    _traj_tel.record_design_residency(_seen_design_lengths)
                if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                    # Drain trajectory N's deferred tmol scoring now that trajectory N+1's
                    # AF2 design overlapped it cleanly, before N+1 touches tmol or CSVs.
                    _apply_tmol_drain_result(_tmol_drain_slot.drain())
                _best_aux_log = (((getattr(trajectory, "_tmp", None) or {}).get("best") or {}).get("aux") or {}).get("log")
                _cur_aux_log = (getattr(trajectory, "aux", None) or {}).get("log") or {}
                trajectory_metrics = copy_dict(_best_aux_log if isinstance(_best_aux_log, dict) else _cur_aux_log) # contains plddt, ptm, i_ptm, pae, i_pae, ipSAE
                if trajectory_metrics.get("ipSAE") is None and _cur_aux_log.get("ipSAE") is not None:
                    trajectory_metrics["ipSAE"] = _cur_aux_log["ipSAE"]
                trajectory_pdb = os.path.join(design_paths["Trajectory"], design_name + ".pdb")

                # round the metrics to two decimal places (preserve 4 decimals for ipSAE)
                trajectory_metrics = {k: (round(v, 4) if k == 'ipSAE' else round(v, 2)) if isinstance(v, float) else v for k, v in trajectory_metrics.items()}

                # time trajectory
                trajectory_time = time.time() - trajectory_start_time
                trajectory_time_text = f"{'%d hours, %d minutes, %d seconds' % (int(trajectory_time // 3600), int((trajectory_time % 3600) // 60), int(trajectory_time % 60))}"
                print("Starting trajectory took: "+trajectory_time_text)
                print("")

                # Proceed if there is no trajectory termination signal
                terminated = _cur_aux_log.get("terminate", "LowConfidence" if not isinstance(_best_aux_log, dict) else "")
                _traj_actual_exit_gate = (
                    _cur_aux_log.get("exit_gate")
                    or ("CLASH" if terminated == "Clashing" else ("LOW_CONF" if terminated else "FULL"))
                )
                if _traj_tel is not None and (
                    _traj_tel.exit_gate in (None, "", "UNKNOWN")
                    or _precomputed_batched_outcome is not None
                    or locals().get("_used_batched_design", False)
                ):
                    _traj_tel.exit_gate = _traj_actual_exit_gate
                    if _traj_tel.natural_exit_gate is None:
                        _traj_tel.natural_exit_gate = _traj_actual_exit_gate
                if not terminated and _traj_ee_ctrl is not None:
                    _pre_ee_hit = _traj_ee_ctrl.check_pre_mpnn(trajectory_metrics)
                    if _pre_ee_hit is not None:
                        terminated = "LowConfidence"
                        _traj_actual_exit_gate = "EARLY_EXIT_PRE_MPNN"
                        if os.path.exists(trajectory_pdb):
                            shutil.move(trajectory_pdb, design_paths["Trajectory/LowConfidence"])
                        update_failures(failure_csv, 'Trajectory_early_exit')
                        print(
                            f"[EarlyExit] Triggered at EARLY_EXIT_PRE_MPNN "
                            f"(mode={_traj_ee_ctrl.policy.mode}, tier={_traj_ee_ctrl.policy.tier}, "
                            f"logit={_pre_ee_hit['logit']} < cutoff={_pre_ee_hit['cutoff']}) — "
                            f"skipping relaxation and MPNN"
                        )
                        if _traj_tel is not None:
                            _traj_tel.exit_gate = "EARLY_EXIT_PRE_MPNN"
                            _traj_tel.natural_exit_gate = "EARLY_EXIT_PRE_MPNN"
                            _traj_tel.early_exit = _traj_ee_ctrl.summary_dict()
                    elif _traj_tel is not None:
                        _traj_tel.early_exit = _traj_ee_ctrl.summary_dict()
                if not terminated:
                    trajectory_sequence = trajectory.get_seq(get_best=True)[0]
                elif _bg_compiler is not None and _val_bg_key is not None:
                    _bg_compiler.cancel_pending(_val_bg_key)
                _protected_val_runtimes = (validation_runtime,) if validation_runtime is not None else ()
                _has_unpromoted_val = bool(
                    _rl_mod is not None
                    and _protected_val_runtimes
                    and hasattr(_rl_mod, "has_unpromoted_precompiled_models")
                    and _rl_mod.has_unpromoted_precompiled_models(*_protected_val_runtimes)
                )
                _prune_after_design = (
                    bool(terminated)
                    and (_bg_compiler is None or not _bg_compiler.has_active_or_pending())
                    and not _has_unpromoted_val
                )
                if trajectory_runtime is not None:
                    try:
                        trajectory_runtime.release_outputs(
                            prune_staging_caches=_prune_after_design,
                            protected_runtimes=_protected_val_runtimes,
                        )
                    except TypeError:
                        try:
                            trajectory_runtime.release_outputs(prune_staging_caches=_prune_after_design)
                        except TypeError:
                            trajectory_runtime.release_outputs()
                elif _rl_mod is not None:
                    _rl_mod.release_transient_buffers(
                        trajectory,
                        prune_staging_caches=_prune_after_design,
                        protected_runtimes=_protected_val_runtimes,
                    )
                del trajectory
                if _traj_tel is not None:
                    _traj_tel.mark_stage(
                        "af2_design_total_s",
                        next_stage=("traj_relax_s" if not terminated else "traj_cleanup_s"),
                    )
                    _traj_tel.memory["after_design"] = _tel_mod.sample_worker_memory()

                if not terminated:
                    # Relax binder to calculate statistics
                    trajectory_relaxed = os.path.join(design_paths["Trajectory/Relaxed"], design_name + ".pdb")
                    binder_chain = "B"
                    _traj_relax_backend = globals().get("trajectory_relax_backend")
                    _traj_pyro_mod = globals().get("pyrosetta_utils")
                    if _traj_pyro_mod is None:
                        _sys_mod_t = globals().get("sys")
                        if _sys_mod_t is not None:
                            _traj_pyro_mod = _sys_mod_t.modules.get("functions.pyrosetta_utils")
                    _can_fuse_traj_tmol = (
                        scoring_backend == "tmol"
                        and _traj_relax_backend in (None, "backend", "auto")
                        and callable(_tmol_relax_and_score_fn)
                        and callable(_tmol_fused_enabled_fn)
                        and bool(_tmol_fused_enabled_fn())
                        and _traj_pyro_mod is not None
                        and pr_relax is getattr(_traj_pyro_mod, "pr_relax", None)
                        and score_interface is getattr(_traj_pyro_mod, "score_interface", None)
                    )
                    if _can_fuse_traj_tmol:
                        _traj_relax_meta, (
                            trajectory_interface_scores,
                            trajectory_interface_AA,
                            trajectory_interface_residues,
                        ) = _tmol_relax_and_score_fn(
                            trajectory_pdb,
                            trajectory_relaxed,
                            binder_chain=binder_chain,
                        )
                        if _traj_tel is not None:
                            _traj_tel.mark_stage("traj_relax_s", next_stage="traj_score_s")
                        num_clashes_trajectory = calculate_clash_score(trajectory_pdb)
                        num_clashes_relaxed = calculate_clash_score(trajectory_relaxed)
                    else:
                        _traj_pr_kwargs = {"use_pyrosetta": use_pyrosetta, "backend": scoring_backend}
                        if _traj_relax_backend is not None:
                            _traj_pr_kwargs["relax_backend"] = _traj_relax_backend
                        pr_relax(trajectory_pdb, trajectory_relaxed, **_traj_pr_kwargs)
                        if _traj_tel is not None:
                            _traj_tel.mark_stage("traj_relax_s", next_stage="traj_score_s")

                        # Calculate clashes before and after relaxation
                        num_clashes_trajectory = calculate_clash_score(trajectory_pdb)
                        num_clashes_relaxed = calculate_clash_score(trajectory_relaxed)

                        # analyze interface scores for relaxed af2 trajectory first so secondary structure uses matching interface residues
                        trajectory_interface_scores, trajectory_interface_AA, trajectory_interface_residues = score_interface(trajectory_relaxed, binder_chain, use_pyrosetta=use_pyrosetta, backend=scoring_backend)

                    # secondary structure content of starting trajectory binder and interface
                    trajectory_alpha, trajectory_beta, trajectory_loops, trajectory_alpha_interface, trajectory_beta_interface, trajectory_loops_interface, trajectory_i_plddt, trajectory_ss_plddt = calc_ss_percentage(trajectory_pdb, advanced_settings, binder_chain, interface_residues=trajectory_interface_residues)

                    # analyze sequence
                    traj_seq_notes = validate_design_sequence(trajectory_sequence, num_clashes_relaxed, advanced_settings)

                    # target structure RMSD compared to input PDB
                    trajectory_target_rmsd = target_pdb_rmsd(trajectory_pdb, target_settings["starting_pdb"], target_settings["chains"])

                    # save trajectory statistics into CSV
                    trajectory_data = [design_name, advanced_settings["design_algorithm"], length, seed, helicity_value, target_settings["target_hotspot_residues"], trajectory_sequence, trajectory_interface_residues, 
                                        trajectory_metrics['plddt'], trajectory_metrics['ptm'], trajectory_metrics['i_ptm'], trajectory_metrics['pae'], trajectory_metrics['i_pae'],
                                        trajectory_metrics.get('ipSAE', None),
                                        trajectory_i_plddt, trajectory_ss_plddt, num_clashes_trajectory, num_clashes_relaxed, trajectory_interface_scores['binder_score'],
                                        trajectory_interface_scores['surface_hydrophobicity'], trajectory_interface_scores['interface_sc'], trajectory_interface_scores['interface_packstat'],
                                        trajectory_interface_scores['interface_dG'], trajectory_interface_scores['interface_dSASA'], trajectory_interface_scores['interface_dG_SASA_ratio'],
                                        trajectory_interface_scores['interface_fraction'], trajectory_interface_scores['interface_hydrophobicity'], trajectory_interface_scores['interface_nres'], trajectory_interface_scores['interface_interface_hbonds'],
                                        trajectory_interface_scores['interface_hbond_percentage'], trajectory_interface_scores['interface_delta_unsat_hbonds'], trajectory_interface_scores['interface_delta_unsat_hbonds_percentage'],
                                        trajectory_alpha_interface, trajectory_beta_interface, trajectory_loops_interface, trajectory_alpha, trajectory_beta, trajectory_loops, trajectory_interface_AA, trajectory_target_rmsd, 
                                        trajectory_time_text, traj_seq_notes, settings_file, filters_file, advanced_file]
                    insert_data(trajectory_csv, trajectory_data, globals().get("trajectory_labels"))
                    if _traj_tel is not None:
                        _traj_tel.mark_stage(
                            "traj_score_s",
                            next_stage=(
                                "mpnn_gen_s"
                                if (trajectory_interface_residues and advanced_settings["enable_mpnn"])
                                else "traj_cleanup_s"
                            ),
                        )

                    # Skip MPNN optimization if no interface residues (no hotspot contact)
                    if not trajectory_interface_residues:
                        if _bg_compiler is not None and _val_bg_key is not None:
                            _bg_compiler.cancel_pending(_val_bg_key)
                        print(f"No interface residues found for {design_name}, skipping MPNN optimization")
                        _traj_actual_exit_gate = "NO_INTERFACE"
                        if _traj_tel is not None:
                            _traj_tel.exit_gate = "NO_INTERFACE"
                        attempt_completed = True
                        continue
                    
                    if advanced_settings["enable_mpnn"]:
                        # initialise MPNN counters
                        mpnn_n = 1
                        _traj_accepted_mpnn_box = [0]
                        design_start_time = time.time()

                        ### MPNN redesign of starting binder
                        _mpnn_gen_kwargs = {"clear_gpu_memory": False}
                        if _manifest_mpnn_seed is not None:
                            _mpnn_gen_kwargs["mpnn_seed"] = _manifest_mpnn_seed
                        mpnn_trajectories = mpnn_gen_sequence(trajectory_pdb, binder_chain, trajectory_interface_residues, advanced_settings,
                                                              **_mpnn_gen_kwargs)

                        # create set of MPNN sequences with allowed amino acid composition
                        restricted_AAs = set(aa.strip().upper() for aa in advanced_settings["omit_AAs"].split(',')) if advanced_settings["force_reject_AA"] else set()

                        candidate_mpnn = sorted({
                            mpnn_trajectories['seq'][n][-length:]: {
                                'seq': mpnn_trajectories['seq'][n][-length:],
                                'score': mpnn_trajectories['score'][n],
                                'seqid': mpnn_trajectories['seqid'][n]
                            } for n in range(advanced_settings["num_seqs"])
                            if (not restricted_AAs or not any(aa in mpnn_trajectories['seq'][n][-length:].upper() for aa in restricted_AAs))
                        }.values(), key=lambda x: x['score'])

                        if _cs_mod is not None:
                            mpnn_sequences = _cs_mod.locked_filter_unseen_mpnn_sequences(
                                target_settings["design_path"],
                                mpnn_csv,
                                candidate_mpnn,
                                rejected_csv=rejected_mpnn_full_stats_csv,
                            )
                        else:
                            existing_mpnn_sequences = set()
                            if os.path.exists(mpnn_csv) and os.path.getsize(mpnn_csv) > 0:
                                try:
                                    df_mpnn = pd.read_csv(mpnn_csv, usecols=['Sequence'])
                                    if not df_mpnn.empty:
                                        existing_mpnn_sequences = set(df_mpnn['Sequence'].dropna().astype(str).values)
                                except Exception:
                                    pass
                            mpnn_sequences = [item for item in candidate_mpnn if item['seq'] not in existing_mpnn_sequences]
          
                        if _traj_tel is not None:
                            _traj_tel.counts["n_mpnn_raw"] = len(mpnn_trajectories.get("seq", []))
                            _traj_tel.counts["n_mpnn_eligible"] = len(candidate_mpnn)
                            _traj_tel.counts["n_mpnn_unseen"] = len(mpnn_sequences)
                            _traj_tel.mark_stage(
                                "mpnn_gen_s",
                                next_stage=("val_prep_complex_s" if mpnn_sequences else "traj_cleanup_s"),
                            )

                        # check whether any sequences are left after amino acid rejection and duplication check, and if yes proceed with prediction
                        if mpnn_sequences:
                            # add optimisation for increasing recycles if trajectory is beta sheeted
                            prediction_settings = advanced_settings
                            if advanced_settings["optimise_beta"] and float(trajectory_beta) > 15:
                                prediction_settings = dict(advanced_settings, num_recycles_validation=advanced_settings["optimise_beta_recycles_valid"])

                            ### Compile prediction models once per length for faster prediction of MPNN sequences
                            # Join any in-flight background val_complex compile before validation/MPNN scoring
                            # so XLA cache writes finish cleanly and zero bg CPU threads overlap mpnn_loop.
                            if _bg_compiler is not None and _val_bg_key is not None:
                                _bg_compiler.wait_for_task(_val_bg_key)
                            def _build_complex_prediction_model_once():
                                if validation_runtime is not None:
                                    gc.collect()
                                    return validation_runtime.get_complex_model(
                                        target_settings["starting_pdb"],
                                        target_settings["chains"],
                                        trajectory_pdb,
                                        length,
                                        prediction_settings,
                                        multimer_validation,
                                    )
                                # Release transient buffers from trajectory/MPNN without evicting
                                # shared AF2/MPNN/optimizer caches or wiping JAX executables.
                                if _rl_mod is not None:
                                    _rl_mod.release_transient_buffers()
                                else:
                                    gc.collect()
                                # compile complex prediction model
                                _cm = mk_afdesign_model(protocol="binder", num_recycles=prediction_settings["num_recycles_validation"], data_dir=advanced_settings["af_params_dir"],
                                                        use_multimer=multimer_validation, use_initial_guess=advanced_settings["predict_initial_guess"], use_initial_atom_pos=advanced_settings["predict_bigbang"])
                                _uncached_prep_ctx = (
                                    _rl_mod.isolated_model_prep_rng(_cm)
                                    if (_rl_mod is not None and hasattr(_rl_mod, "isolated_model_prep_rng"))
                                    else _NoopCtx()
                                )
                                with _uncached_prep_ctx:
                                    if advanced_settings["predict_initial_guess"] or advanced_settings["predict_bigbang"]:
                                        _cm.prep_inputs(pdb_filename=trajectory_pdb, chain='A', binder_chain='B', binder_len=length, use_binder_template=True, rm_target_seq=advanced_settings["rm_template_seq_predict"],
                                                        rm_target_sc=advanced_settings["rm_template_sc_predict"], rm_template_ic=True, validation_only=True)
                                    else:
                                        _cm.prep_inputs(pdb_filename=target_settings["starting_pdb"], chain=target_settings["chains"], binder_len=length, rm_target_seq=advanced_settings["rm_template_seq_predict"],
                                                        rm_target_sc=advanced_settings["rm_template_sc_predict"], validation_only=True)
                                if _vs_mod is not None and hasattr(_vs_mod, "configure_validation_scan"):
                                    _vs_mod.configure_validation_scan(_cm, prediction_settings)
                                if _rl_mod is not None and hasattr(_rl_mod, "wrap_model_first_compile_lock"):
                                    _uncached_complex_shape = _rl_mod.build_val_complex_shape_key(
                                        target_settings["starting_pdb"],
                                        target_settings["chains"],
                                        int(length),
                                        prediction_settings,
                                        bool(multimer_validation),
                                    )
                                    _rl_mod.wrap_model_first_compile_lock(
                                        _cm, role="fn", shape_key=_uncached_complex_shape
                                    )
                                return _cm

                            def _acquire_complex_prediction_model():
                                if _rl_mod is not None and hasattr(_rl_mod, "run_with_cuda_oom_recovery"):
                                    def _cm_oom_tier1():
                                        if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                            _apply_tmol_drain_result(_tmol_drain_slot.drain(run_traj_finalizer=False))
                                    def _cm_oom_tier2():
                                        global complex_prediction_model, binder_prediction_model
                                        complex_prediction_model = None
                                        binder_prediction_model = None
                                        _cm_oom_tier1()
                                    return _rl_mod.run_with_cuda_oom_recovery(
                                        _build_complex_prediction_model_once,
                                        stage=f"val_complex_prep(L={length})",
                                        on_tier1=_cm_oom_tier1,
                                        on_tier2=_cm_oom_tier2,
                                        bg_compiler=_bg_compiler,
                                        runtimes=(trajectory_runtime, validation_runtime),
                                    )
                                return _build_complex_prediction_model_once()

                            complex_prediction_model = _acquire_complex_prediction_model()

                            if _traj_tel is not None:
                                _traj_tel.val_complex_cache_hit = bool(
                                    validation_runtime is not None
                                    and not getattr(validation_runtime, "last_complex_fresh", True)
                                )
                                if validation_runtime is not None:
                                    _traj_tel.val_complex_padded_capacity = getattr(
                                        validation_runtime, "last_complex_capacity", None
                                    )
                                _traj_tel.mark_stage("val_prep_complex_s", next_stage="mpnn_loop_total_s")

                            # Instantiate binder monomer prediction model lazily only when an MPNN sequence passes complex AF2 filters
                            binder_prediction_model = None
                            _staging_pruned_this_traj = False

                            _max_mpnn_lim = int(advanced_settings["max_mpnn_sequences"])
                            _final_designs_lim = int(target_settings["number_of_final_designs"])
                            _mpnn_sel_pol = globals().get("_mpnn_selection_policy")
                            _mol1_pool_active = bool(getattr(_mpnn_sel_pol, "mol1_pool_active", False))
                            _screen_all_first = bool(getattr(_mpnn_sel_pol, "screen_all_first", False))
                            _af2_rank_metric = getattr(_mpnn_sel_pol, "af2_rank_metric", None)
                            _local_pass_lim = (
                                int(getattr(_mpnn_sel_pol, "local_pass_limit", _max_mpnn_lim))
                                if _mol1_pool_active
                                else _max_mpnn_lim
                            )
                            _traj_pool_staged = []
                            _save_all_mpnn = bool(advanced_settings.get("save_all", False))
                            _rm_unrel_mpnn = bool(advanced_settings.get("remove_unrelaxed_complex", False))
                            _rm_mono_mpnn = bool(advanced_settings.get("remove_binder_monomer", False))
                            _math_mpnn = globals().get("math") or __import__("math")
                            _inspect_mpnn = globals().get("inspect") or __import__("inspect")

                            _relax_complex_fn = globals().get("relax_binder_complex")
                            _pbc_supports_run_relax = False
                            if callable(_relax_complex_fn):
                                try:
                                    _pbc_supports_run_relax = "run_relax" in _inspect_mpnn.signature(predict_binder_complex).parameters
                                except Exception:
                                    _pbc_supports_run_relax = False
                            _use_extracted_relax = bool(callable(_relax_complex_fn) and _pbc_supports_run_relax)

                            _cdu_mod_mpnn = globals().get("colabdesign_utils")
                            if _cdu_mod_mpnn is None:
                                _sys_mod_mpnn = globals().get("sys")
                                if _sys_mod_mpnn is not None:
                                    _cdu_mod_mpnn = _sys_mod_mpnn.modules.get("functions.colabdesign_utils")
                            _mbv_mod_mpnn = globals().get("metal_batched_val")
                            if _mbv_mod_mpnn is None:
                                _sys_mod_mbv = globals().get("sys")
                                if _sys_mod_mbv is not None:
                                    _mbv_mod_mpnn = _sys_mod_mbv.modules.get("functions.metal_batched_val")
                            if _mbv_mod_mpnn is None and _cdu_mod_mpnn is not None:
                                try:
                                    from functions import metal_batched_val as _mbv_mod_mpnn
                                except Exception:
                                    _mbv_mod_mpnn = None
                            _canonical_pbc = getattr(_cdu_mod_mpnn, "predict_binder_complex", None)
                            _canonical_pba = getattr(_cdu_mod_mpnn, "predict_binder_alone", None)
                            _canonical_pbc_batch = getattr(_cdu_mod_mpnn, "predict_binder_complex_batch", None)
                            _canonical_metal_pba_batch = getattr(_cdu_mod_mpnn, "predict_binder_alone_batch", None)
                            _canonical_cuda_pba_batch = getattr(_cdu_mod_mpnn, "predict_binders_alone_batch", None)
                            _metal_pbc_batch_fn = globals().get("predict_binder_complex_batch") or _canonical_pbc_batch
                            _metal_pba_batch_fn = globals().get("predict_binder_alone_batch") or _canonical_metal_pba_batch
                            _pbc_unpatched = (_canonical_pbc is not None and predict_binder_complex is _canonical_pbc)
                            _pba_unpatched = (
                                _canonical_pba is not None
                                and globals().get("predict_binder_alone") is _canonical_pba
                            )
                            _val_bs_params = {}
                            if _mbv_mod_mpnn is not None:
                                try:
                                    _val_bs_params = _inspect_mpnn.signature(
                                        _mbv_mod_mpnn.resolve_metal_val_batch_size
                                    ).parameters
                                except Exception:
                                    _val_bs_params = {}
                            _val_bs_extra = {}
                            if "fast_kernels" in _val_bs_params:
                                _val_bs_extra["fast_kernels"] = bool(_metal_fast_kernels_ok)
                            if "co_tenants" in _val_bs_params:
                                _val_bs_extra["co_tenants"] = int(globals().get("_worker_count", 1) or 1)
                            if "memory_cap" in _val_bs_params and _worker_mem_cap is not None:
                                _val_bs_extra["memory_cap"] = float(_worker_mem_cap)
                            _val_complex_bs = 1
                            if (
                                _use_extracted_relax
                                and _pbc_unpatched
                                and callable(_metal_pbc_batch_fn)
                                and _mbv_mod_mpnn is not None
                                and _mbv_mod_mpnn.supports_batched_af2_validation(complex_prediction_model)
                            ):
                                _val_complex_bs = int(
                                    _mbv_mod_mpnn.resolve_metal_val_batch_size(
                                        _mbv_mod_mpnn.get_model_total_len(complex_prediction_model, fallback_len=length),
                                        is_monomer=False,
                                        subbatch_size=_mbv_mod_mpnn.get_model_subbatch_size(complex_prediction_model),
                                        **_val_bs_extra,
                                    )
                                )
                            _pending_mono_passers = []
                            _precomputed_monomers = {}

                            def _resolve_val_mono_bs(_bpm):
                                if (
                                    _pba_unpatched
                                    and callable(_metal_pba_batch_fn)
                                    and _mbv_mod_mpnn is not None
                                    and _mbv_mod_mpnn.supports_batched_af2_validation(_bpm)
                                ):
                                    return int(
                                        _mbv_mod_mpnn.resolve_metal_val_batch_size(
                                            _mbv_mod_mpnn.get_model_total_len(_bpm, fallback_len=length),
                                            is_monomer=True,
                                            subbatch_size=_mbv_mod_mpnn.get_model_subbatch_size(_bpm),
                                            **_val_bs_extra,
                                        )
                                    )
                                return 1

                            _mpnn_relax_backend = globals().get("relax_backend")
                            _async_scope_fn = globals().get("async_tmol_relax_scope")
                            _async_enabled_fn = globals().get("async_tmol_enabled")
                            _tmol_score_batch_fn = globals().get("tmol_score_interface_batch_subprocess")
                            _pyrosetta_mod = globals().get("pyrosetta_utils")
                            if _pyrosetta_mod is None:
                                _sys_mod = globals().get("sys")
                                if _sys_mod is not None:
                                    _pyrosetta_mod = _sys_mod.modules.get("functions.pyrosetta_utils")
                            _canonical_score_interface = getattr(_pyrosetta_mod, "score_interface", None)
                            _use_tmol_batch_score = (
                                scoring_backend == "tmol"
                                and callable(_tmol_score_batch_fn)
                                and _canonical_score_interface is not None
                                and score_interface is _canonical_score_interface
                            )
                            _pyro_pool_mpnn = globals().get("_pyrosetta_async_pool")
                            _pyro_mod_mpnn = globals().get("_pyrosetta_async_mod")
                            _use_async_pyro = (
                                scoring_backend == "pyrosetta"
                                and _pyro_pool_mpnn is not None
                                and str(_mpnn_relax_backend or "").strip().lower() != "omm-cuda"
                            )
                            _use_pyro_async_score = (
                                _use_async_pyro
                                and _canonical_score_interface is not None
                                and score_interface is _canonical_score_interface
                            )

                            # CUDA vmap batched validation gating:
                            # - Primary win: --screen-all-mpnn & --mol1 pool mode (_screen_all_first or _mol1_pool_active),
                            #   where complex-passing candidates are known in advance and monomer binders are 55-128 aa.
                            # - Standard single-candidate streaming mode (not _screen_all_first and not _mol1_pool_active)
                            #   stays strictly serial (B=1) on CUDA so lazy max_mpnn_sequences early stopping and 1:1
                            #   async relax overlap remain 100% intact with zero wasted validation compute past
                            #   max_mpnn_sequences.
                            # - Mutually exclusive with Metal batched validation (_val_complex_bs > 1).
                            _cuda_pba_batch_fn = globals().get("predict_binders_alone_batch") or _canonical_cuda_pba_batch
                            _cuda_pbc_batch_fn = globals().get("predict_binder_complex_batch") or _canonical_pbc_batch
                            _allow_pba_batch = bool(
                                callable(_cuda_pba_batch_fn)
                                and (
                                    (_canonical_pba is not None and predict_binder_alone is _canonical_pba)
                                    or ("predict_binders_alone_batch" in globals() and _cuda_pba_batch_fn is not _canonical_cuda_pba_batch)
                                )
                            )
                            _allow_pbc_batch = bool(
                                callable(_cuda_pbc_batch_fn)
                                and (
                                    (_canonical_pbc is not None and predict_binder_complex is _canonical_pbc)
                                    or ("predict_binder_complex_batch" in globals() and _cuda_pbc_batch_fn is not _canonical_pbc_batch)
                                )
                            )
                            _cbv_mod = None
                            if _val_complex_bs <= 1 and (_screen_all_first or _mol1_pool_active):
                                try:
                                    from functions import cuda_batched_val as _cbv_mod
                                except Exception:
                                    _cbv_mod = None
                            _complex_batch_cap = max(1, len(mpnn_sequences))
                            _mono_batch_cap = min(_complex_batch_cap, max(1, int(_local_pass_lim)))
                            _mono_batch_width = 1
                            _batch_complex_active = False
                            _batch_monomer_active = False
                            if _cbv_mod is not None and _val_complex_bs <= 1 and (_screen_all_first or _mol1_pool_active):
                                if (
                                    _allow_pbc_batch
                                    and _use_extracted_relax
                                    and not advanced_settings.get("predict_initial_guess", False)
                                    and not advanced_settings.get("predict_bigbang", False)
                                    and _complex_batch_cap >= 2
                                ):
                                    _cplx_pad_len = _cbv_mod.model_padded_length(complex_prediction_model)
                                    _cplx_w = _cbv_mod.cuda_val_batch_size(
                                        _complex_batch_cap, padded_len=_cplx_pad_len
                                    )
                                    _cplx_w = min(_cplx_w, _complex_batch_cap)
                                    _custom_pbc_batch = (
                                        "predict_binder_complex_batch" in globals()
                                        and _cuda_pbc_batch_fn is not _canonical_pbc_batch
                                    )
                                    if _cplx_w > 1 and (
                                        _custom_pbc_batch
                                        or _cbv_mod.supports_batched_validation(
                                            complex_prediction_model,
                                            num_recycles=int(prediction_settings["num_recycles_validation"]),
                                            require_io_methods=True,
                                        )[0]
                                    ):
                                        _batch_complex_active = True
                                if _allow_pba_batch and _mono_batch_cap >= 2:
                                    _mono_pad_len = int(length)
                                    if validation_runtime is not None and hasattr(validation_runtime, "resolve_binder_capacity"):
                                        try:
                                            _mono_pad_len = int(validation_runtime.resolve_binder_capacity(length)[0])
                                        except Exception:
                                            _mono_pad_len = int(length)
                                    _mono_w = _cbv_mod.cuda_val_batch_size(
                                        _mono_batch_cap, padded_len=_mono_pad_len
                                    )
                                    _mono_w = min(_mono_w, _mono_batch_cap)
                                    if _mono_w > 1:
                                        _mono_batch_width = int(_mono_w)
                                        _batch_monomer_active = True

                            def _cleanup_surplus_candidate_files(_c_name, *, include_relaxed_and_monomer=True):
                                _was_prefetched_mono = _c_name in _precomputed_monomers
                                _precomputed_monomers.pop(_c_name, None)
                                if _save_all_mpnn:
                                    return
                                _dirs_to_clean = ["MPNN"]
                                if include_relaxed_and_monomer:
                                    _dirs_to_clean.extend(["MPNN/Relaxed", "MPNN/Binder"])
                                elif _was_prefetched_mono:
                                    _dirs_to_clean.append("MPNN/Binder")
                                for _m_num in prediction_models:
                                    for _dkey in _dirs_to_clean:
                                        _dpath = design_paths.get(_dkey)
                                        if _dpath:
                                            _fp = os.path.join(_dpath, f"{_c_name}_model{_m_num+1}.pdb")
                                            try:
                                                os.remove(_fp)
                                            except FileNotFoundError:
                                                pass

                            def _make_async_relax_scope():
                                if scoring_backend == "tmol" and callable(_async_scope_fn):
                                    if callable(_async_enabled_fn):
                                        try:
                                            _async_tmol_ok = bool(
                                                _async_enabled_fn(
                                                    relax_backend=_mpnn_relax_backend,
                                                    check_free_vram=True,
                                                )
                                            )
                                        except TypeError:
                                            try:
                                                _async_tmol_ok = bool(_async_enabled_fn(relax_backend=_mpnn_relax_backend))
                                            except TypeError:
                                                _async_tmol_ok = bool(_async_enabled_fn())
                                    else:
                                        _async_tmol_ok = True
                                    if _async_tmol_ok:
                                        return _async_scope_fn(
                                            enabled=True,
                                            score_after_relax=(
                                                {"binder_chain": binder_chain}
                                                if _use_tmol_batch_score
                                                else None
                                            ),
                                        )
                                elif _use_async_pyro and _pyro_mod_mpnn is not None:
                                    return _pyro_mod_mpnn.AsyncPyRosettaRelaxScope(
                                        _pyro_pool_mpnn,
                                        enabled=True,
                                        score_after_relax=(
                                            {"binder_chain": binder_chain}
                                            if _use_pyro_async_score
                                            else None
                                        ),
                                    )
                                return None

                            def _ensure_binder_prediction_model(_bpm):
                                ### Lazily instantiate monomer prediction model once when needed
                                if _bpm is None:
                                    _t_mono_prep = time.monotonic() if _traj_tel is not None else 0.0
                                    def _build_binder_model_once():
                                        if validation_runtime is not None:
                                            return validation_runtime.get_binder_model(
                                                length,
                                                prediction_settings,
                                                multimer_validation,
                                            )
                                        _bm = mk_afdesign_model(protocol="hallucination", use_templates=False, initial_guess=False,
                                                                use_initial_atom_pos=False, num_recycles=prediction_settings["num_recycles_validation"],
                                                                data_dir=advanced_settings["af_params_dir"], use_multimer=multimer_validation)
                                        _uncached_mono_ctx = (
                                            _rl_mod.isolated_model_prep_rng(_bm)
                                            if (_rl_mod is not None and hasattr(_rl_mod, "isolated_model_prep_rng"))
                                            else _NoopCtx()
                                        )
                                        with _uncached_mono_ctx:
                                            _bm.prep_inputs(length=length, validation_only=True)
                                        if _vs_mod is not None and hasattr(_vs_mod, "configure_validation_scan"):
                                            _vs_mod.configure_validation_scan(_bm, prediction_settings)
                                        if _rl_mod is not None and hasattr(_rl_mod, "wrap_model_first_compile_lock"):
                                            _uncached_binder_shape = _rl_mod.build_val_binder_shape_key(
                                                int(length),
                                                prediction_settings,
                                                bool(multimer_validation),
                                            )
                                            _rl_mod.wrap_model_first_compile_lock(
                                                _bm, role="fn", shape_key=_uncached_binder_shape
                                            )
                                        return _bm
                                    if _rl_mod is not None and hasattr(_rl_mod, "run_with_cuda_oom_recovery"):
                                        def _bm_oom_tier1():
                                            if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                                _apply_tmol_drain_result(_tmol_drain_slot.drain(run_traj_finalizer=False))
                                        def _bm_oom_tier2():
                                            global complex_prediction_model, binder_prediction_model
                                            complex_prediction_model = None
                                            binder_prediction_model = None
                                            _bm_oom_tier1()
                                        _bpm = _rl_mod.run_with_cuda_oom_recovery(
                                            _build_binder_model_once,
                                            stage=f"val_binder_prep(L={length})",
                                            on_tier1=_bm_oom_tier1,
                                            on_tier2=_bm_oom_tier2,
                                            bg_compiler=_bg_compiler,
                                            runtimes=(trajectory_runtime, validation_runtime),
                                        )
                                    else:
                                        _bpm = _build_binder_model_once()
                                    if _traj_tel is not None:
                                        _traj_tel.add_sub("val_prep_monomer_s", time.monotonic() - _t_mono_prep)
                                        _traj_tel.val_monomer_cache_hit = bool(
                                            validation_runtime is not None
                                            and not getattr(validation_runtime, "last_binder_fresh", True)
                                        )
                                        if validation_runtime is not None:
                                            _traj_tel.val_monomer_padded_capacity = getattr(
                                                validation_runtime, "last_binder_capacity", None
                                            )
                                return _bpm

                            def _finalize_monomer_rmsd_and_avgs(_b_stats, _design_cand_name):
                                # extract RMSDs of binder to the original trajectory
                                _t_mono_rmsd = time.monotonic() if _traj_tel is not None else 0.0
                                for model_num in prediction_models:
                                    mpnn_binder_pdb = os.path.join(design_paths["MPNN/Binder"], f"{_design_cand_name}_model{model_num+1}.pdb")
                                    rmsd_binder = None

                                    if os.path.exists(mpnn_binder_pdb):
                                        rmsd_binder = unaligned_rmsd(trajectory_pdb, mpnn_binder_pdb, binder_chain, "A", use_pyrosetta=use_pyrosetta, backend=scoring_backend)

                                    # append to statistics
                                    _b_stats.setdefault(model_num + 1, {}).update({
                                            'Binder_RMSD': rmsd_binder
                                        })

                                    # save space by removing binder monomer models?
                                    if advanced_settings["remove_binder_monomer"] and os.path.exists(mpnn_binder_pdb):
                                        os.remove(mpnn_binder_pdb)

                                # calculate binder averages
                                _b_avgs = calculate_averages(_b_stats)
                                if _traj_tel is not None:
                                    _traj_tel.add_sub("monomer_align_rmsd_s", time.monotonic() - _t_mono_rmsd)
                                return _b_stats, _b_avgs

                            def _run_phase0_binder_alone(_bpm, _seq_str, _design_cand_name, *, _batch_candidates=None):
                                ### Predict binder alone in single sequence mode (lazy model instantiation)
                                _cached_mono = _precomputed_monomers.pop(_design_cand_name, None)
                                if _cached_mono is not None:
                                    return _bpm, _cached_mono[0], _cached_mono[1]
                                _bpm = _ensure_binder_prediction_model(_bpm)
                                _pba_kwargs = {"seed": int(seed), "use_pyrosetta": use_pyrosetta, "backend": scoring_backend, "filters": filters}
                                if _traj_tel is not None:
                                    _pba_kwargs["telemetry"] = _traj_tel
                                _mono_bs = _resolve_val_mono_bs(_bpm)
                                if _mono_bs > 1 and _batch_candidates and len(_batch_candidates) >= 2:
                                    _mono_slice = list(_batch_candidates[:_mono_bs])
                                    _batch_stats = _metal_pba_batch_fn(
                                        _bpm,
                                        _mono_slice,
                                        length,
                                        trajectory_pdb,
                                        binder_chain,
                                        prediction_models,
                                        prediction_settings,
                                        design_paths,
                                        batch_size=_mono_bs,
                                        **_pba_kwargs,
                                    )
                                    _first_pair = None
                                    for _m_item, _b_stats in zip(_mono_slice, _batch_stats):
                                        _m_name = _m_item["name"] if isinstance(_m_item, dict) else _m_item[1]
                                        _pair = _finalize_monomer_rmsd_and_avgs(_b_stats, _m_name)
                                        if _m_name == _design_cand_name and _first_pair is None:
                                            _first_pair = _pair
                                        else:
                                            _precomputed_monomers[_m_name] = _pair
                                    if _first_pair is not None:
                                        return _bpm, _first_pair[0], _first_pair[1]
                                _bpm_box = [_bpm]
                                def _run_serial_pba():
                                    _bpm_box[0] = _ensure_binder_prediction_model(_bpm_box[0])
                                    return predict_binder_alone(
                                        _bpm_box[0], _seq_str, _design_cand_name, length,
                                        trajectory_pdb, binder_chain, prediction_models, prediction_settings, design_paths,
                                        **_pba_kwargs
                                    )
                                if _rl_mod is not None and hasattr(_rl_mod, "run_with_cuda_oom_recovery"):
                                    def _pba_oom_tier1():
                                        if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                            _apply_tmol_drain_result(_tmol_drain_slot.drain(run_traj_finalizer=False))
                                    def _pba_oom_tier2():
                                        global complex_prediction_model, binder_prediction_model
                                        complex_prediction_model = None
                                        binder_prediction_model = None
                                        _bpm_box[0] = None
                                        _pba_oom_tier1()
                                    _b_stats = _rl_mod.run_with_cuda_oom_recovery(
                                        _run_serial_pba,
                                        stage=f"val_binder(L={length})",
                                        on_tier1=_pba_oom_tier1,
                                        on_tier2=_pba_oom_tier2,
                                        bg_compiler=_bg_compiler,
                                        runtimes=(trajectory_runtime, validation_runtime),
                                    )
                                else:
                                    _b_stats = _run_serial_pba()
                                _bpm = _bpm_box[0]
                                _b_stats, _b_avgs = _finalize_monomer_rmsd_and_avgs(_b_stats, _design_cand_name)
                                return _bpm, _b_stats, _b_avgs

                            def _run_phase0_binder_alone_batch(_bpm, _wave_cands):
                                ### Predict binder alone for a budget-bounded wave via jax.vmap (CUDA)
                                _bpm = _ensure_binder_prediction_model(_bpm)
                                _pba_b_kwargs = {
                                    "seed": int(seed),
                                    "use_pyrosetta": use_pyrosetta,
                                    "backend": scoring_backend,
                                    "filters": filters,
                                    "max_batch_cap": _mono_batch_cap,
                                }
                                if _traj_tel is not None:
                                    _pba_b_kwargs["telemetry"] = _traj_tel
                                _batch_stats_list = _cuda_pba_batch_fn(
                                    _bpm,
                                    [(c["seq"], c["name"]) for c in _wave_cands],
                                    length,
                                    trajectory_pdb,
                                    binder_chain,
                                    prediction_models,
                                    prediction_settings,
                                    design_paths,
                                    **_pba_b_kwargs,
                                )
                                _wave_out = {}
                                for _wc, _ws in zip(_wave_cands, _batch_stats_list):
                                    _ws_fin, _wa_fin = _finalize_monomer_rmsd_and_avgs(_ws, _wc["name"])
                                    _wave_out[_wc["name"]] = (_ws_fin, _wa_fin)
                                return _bpm, _wave_out

                            def _local_pass_count():
                                return len(_traj_pool_staged) if _mol1_pool_active else _traj_accepted_mpnn_box[0]

                            def _make_candidate_finalizer(
                                *,
                                _c_scope,
                                _c_job,
                                _c_name,
                                _c_ordinal,
                                _c_seq,
                                _c_score,
                                _c_seqid,
                                _c_time,
                                _c_complex_stats,
                                _c_binder_stats_box,
                                _c_binder_avgs_box,
                                _c_precomputed,
                                _c_pre_s,
                                _c_use_batch_score,
                                _c_traj_pdb,
                                _c_design_name,
                                _c_length,
                                _c_seed,
                                _c_helicity,
                                _c_tel,
                                _c_claim_id,
                                _c_owns_seq_reservation,
                                _c_acc_mpnn_box,
                                _c_best_iptm_box=None,
                                _c_pool_active=False,
                                _c_pool_staged=None,
                                _c_pass_lim=None,
                            ):
                                _res_released = [False]
                                _c_eff_pass_lim = _max_mpnn_lim if _c_pass_lim is None else int(_c_pass_lim)

                                def _c_local_pass_count():
                                    if _c_pool_active and _c_pool_staged is not None:
                                        return len(_c_pool_staged)
                                    return _c_acc_mpnn_box[0]

                                def _release_res():
                                    if _c_owns_seq_reservation and not _res_released[0] and _cs_mod is not None:
                                        _res_released[0] = True
                                        _cs_mod.locked_release_mpnn_sequence(
                                            target_settings["design_path"],
                                            _c_seq,
                                            invocation_id=_invocation_id,
                                            claim_id=_c_claim_id,
                                        )

                                def _finalize_score_and_commit():
                                    try:
                                        # Check surplus BEFORE awaiting _c_job.result() so a failed
                                        # speculative loser NEVER kills an already-successful trajectory
                                        # or campaign. Still join the worker before deleting files so
                                        # cleanup never races active writers (never swallowing interrupts).
                                        _already_surplus = (
                                            _c_local_pass_count() >= _c_eff_pass_lim
                                            or _effective_design_slot_count() >= _final_designs_lim
                                        )
                                        _c_async_scores = None
                                        if _c_job is not None:
                                            if _already_surplus:
                                                try:
                                                    _c_job.result()
                                                except Exception as _surp_exc:
                                                    print(
                                                        f"Ignoring worker error on already-surplus candidate {_c_name}: {_surp_exc}",
                                                        flush=True,
                                                    )
                                                finally:
                                                    if _c_tel is not None:
                                                        _wait_key = (
                                                            "mpnn_pyrosetta_async_wait_s"
                                                            if scoring_backend == "pyrosetta"
                                                            else "mpnn_tmol_async_wait_s"
                                                        )
                                                        _c_tel.add_sub(_wait_key, _c_job.wait_seconds)
                                                        _add_aw = getattr(_c_tel, "add_async_work", None)
                                                        if callable(_add_aw):
                                                            _bg_prefix = "pyrosetta" if scoring_backend == "pyrosetta" else "tmol"
                                                            _add_aw(f"{_bg_prefix}_relax_bg_s", _c_job.relax_seconds)
                                                            _add_aw(f"{_bg_prefix}_score_bg_s", _c_job.score_seconds)
                                            else:
                                                _c_async_res = _c_job.result()
                                                _c_async_scores = _c_async_res.get("score_results") if isinstance(_c_async_res, dict) else None
                                                if _c_tel is not None:
                                                    _wait_key = (
                                                        "mpnn_pyrosetta_async_wait_s"
                                                        if scoring_backend == "pyrosetta"
                                                        else "mpnn_tmol_async_wait_s"
                                                    )
                                                    _c_tel.add_sub(_wait_key, _c_job.wait_seconds)
                                                    _add_aw = getattr(_c_tel, "add_async_work", None)
                                                    if callable(_add_aw):
                                                        _bg_prefix = "pyrosetta" if scoring_backend == "pyrosetta" else "tmol"
                                                        _add_aw(f"{_bg_prefix}_relax_bg_s", _c_job.relax_seconds)
                                                        _add_aw(f"{_bg_prefix}_score_bg_s", _c_job.score_seconds)

                                        # Enforce local trajectory & global campaign caps INSIDE the ordered
                                        # commit callback BEFORE expensive scoring or any durable CSV writes
                                        # so wide speculative batches never overshoot max_mpnn_sequences or
                                        # number_of_final_designs and never trigger Mol-1 on surplus work.
                                        if (
                                            _already_surplus
                                            or _c_local_pass_count() >= _c_eff_pass_lim
                                            or _effective_design_slot_count() >= _final_designs_lim
                                        ):
                                            _cleanup_surplus_candidate_files(_c_name, include_relaxed_and_monomer=True)
                                            if _c_tel is not None:
                                                _c_tel.counts["n_mpnn_skipped_cap"] = (
                                                    _c_tel.counts.get("n_mpnn_skipped_cap", 0) + 1
                                                )
                                            _release_res()
                                            return {"accepted_delta": 0, "skipped_cap": True}

                                        _t_score_mono = time.monotonic() if _c_tel is not None else 0.0
                                        _existing_models = [
                                            (
                                                model_num,
                                                os.path.join(design_paths["MPNN"], f"{_c_name}_model{model_num+1}.pdb"),
                                                os.path.join(design_paths["MPNN/Relaxed"], f"{_c_name}_model{model_num+1}.pdb"),
                                            )
                                            for model_num in prediction_models
                                            if os.path.exists(os.path.join(design_paths["MPNN"], f"{_c_name}_model{model_num+1}.pdb"))
                                        ]

                                        _batched_scores_by_model = {}
                                        if _c_async_scores:
                                            for model_num, _mpnn_pdb, mpnn_rel in _existing_models:
                                                hit = _c_async_scores.get(os.path.abspath(mpnn_rel))
                                                if hit is not None:
                                                    _batched_scores_by_model[model_num] = hit
                                        if _c_use_batch_score and len(_existing_models) >= 2:
                                            _missing_for_batch = [
                                                (model_num, mpnn_rel)
                                                for model_num, _mpnn_pdb, mpnn_rel in _existing_models
                                                if model_num not in _batched_scores_by_model
                                            ]
                                            if len(_missing_for_batch) >= 2:
                                                _batch_out = _tmol_score_batch_fn(
                                                    [p for _m, p in _missing_for_batch],
                                                    binder_chain=binder_chain,
                                                )
                                                for (model_num, _p), score_tuple in zip(_missing_for_batch, _batch_out):
                                                    _batched_scores_by_model[model_num] = score_tuple

                                        mpnn_interface_residues_by_model = {}
                                        for model_num, mpnn_design_pdb, mpnn_design_relaxed in _existing_models:
                                            if model_num in _c_precomputed:
                                                num_clashes_mpnn, rmsd_site, target_rmsd = _c_precomputed[model_num]
                                            else:
                                                num_clashes_mpnn = calculate_clash_score(mpnn_design_pdb)
                                                rmsd_site = None
                                                target_rmsd = None
                                            num_clashes_mpnn_relaxed = calculate_clash_score(mpnn_design_relaxed)

                                            if model_num in _batched_scores_by_model:
                                                mpnn_interface_scores, mpnn_interface_AA, mpnn_interface_residues = _batched_scores_by_model[model_num]
                                            else:
                                                mpnn_interface_scores, mpnn_interface_AA, mpnn_interface_residues = score_interface(mpnn_design_relaxed, binder_chain, use_pyrosetta=use_pyrosetta, backend=scoring_backend)
                                            mpnn_interface_residues_by_model[model_num + 1] = mpnn_interface_residues

                                            mpnn_alpha, mpnn_beta, mpnn_loops, mpnn_alpha_interface, mpnn_beta_interface, mpnn_loops_interface, mpnn_i_plddt, mpnn_ss_plddt = calc_ss_percentage(mpnn_design_pdb, advanced_settings, binder_chain, interface_residues=mpnn_interface_residues)

                                            if rmsd_site is None:
                                                rmsd_site = unaligned_rmsd(_c_traj_pdb, mpnn_design_pdb, binder_chain, binder_chain, use_pyrosetta=use_pyrosetta, backend=scoring_backend)
                                            if target_rmsd is None:
                                                target_rmsd = target_pdb_rmsd(mpnn_design_pdb, target_settings["starting_pdb"], target_settings["chains"])

                                            _c_complex_stats.setdefault(model_num + 1, {}).update({
                                                'i_pLDDT': mpnn_i_plddt,
                                                'ss_pLDDT': mpnn_ss_plddt,
                                                'Unrelaxed_Clashes': num_clashes_mpnn,
                                                'Relaxed_Clashes': num_clashes_mpnn_relaxed,
                                                'Binder_Energy_Score': mpnn_interface_scores['binder_score'],
                                                'Surface_Hydrophobicity': mpnn_interface_scores['surface_hydrophobicity'],
                                                'ShapeComplementarity': mpnn_interface_scores['interface_sc'],
                                                'PackStat': mpnn_interface_scores['interface_packstat'],
                                                'dG': mpnn_interface_scores['interface_dG'],
                                                'dSASA': mpnn_interface_scores['interface_dSASA'],
                                                'dG/dSASA': mpnn_interface_scores['interface_dG_SASA_ratio'],
                                                'Interface_SASA_%': mpnn_interface_scores['interface_fraction'],
                                                'Interface_Hydrophobicity': mpnn_interface_scores['interface_hydrophobicity'],
                                                'n_InterfaceResidues': mpnn_interface_scores['interface_nres'],
                                                'n_InterfaceHbonds': mpnn_interface_scores['interface_interface_hbonds'],
                                                'InterfaceHbondsPercentage': mpnn_interface_scores['interface_hbond_percentage'],
                                                'n_InterfaceUnsatHbonds': mpnn_interface_scores['interface_delta_unsat_hbonds'],
                                                'InterfaceUnsatHbondsPercentage': mpnn_interface_scores['interface_delta_unsat_hbonds_percentage'],
                                                'InterfaceAAs': mpnn_interface_AA,
                                                'Interface_Helix%': mpnn_alpha_interface,
                                                'Interface_BetaSheet%': mpnn_beta_interface,
                                                'Interface_Loop%': mpnn_loops_interface,
                                                'Binder_Helix%': mpnn_alpha,
                                                'Binder_BetaSheet%': mpnn_beta,
                                                'Binder_Loop%': mpnn_loops,
                                                'Hotspot_RMSD': rmsd_site,
                                                'Target_RMSD': target_rmsd
                                            })

                                            if advanced_settings["remove_unrelaxed_complex"]:
                                                os.remove(mpnn_design_pdb)

                                        mpnn_complex_averages = calculate_averages(_c_complex_stats, handle_aa=True)
                                        if _c_tel is not None:
                                            _c_tel.add_sub("mpnn_score_s", (time.monotonic() - _t_score_mono) + _c_pre_s)
                                    except BaseException as _fin_exc:
                                        if not isinstance(_fin_exc, Exception):
                                            _pre_signal_async_tmol_abort(_c_scope)
                                        raise
                                    finally:
                                        if _c_scope is not None:
                                            _c_scope.cleanup()

                                    if _c_binder_stats_box[0] is None:
                                        return {
                                            "needs_phase0": True,
                                            "mpnn_complex_averages": mpnn_complex_averages,
                                            "mpnn_interface_residues_by_model": mpnn_interface_residues_by_model,
                                        }
                                    return _commit_csv_and_filters(
                                        mpnn_complex_averages,
                                        mpnn_interface_residues_by_model,
                                    )

                                def _commit_csv_and_filters(mpnn_complex_averages, mpnn_interface_residues_by_model):
                                    _accepted_delta = 0
                                    try:
                                        _t_csv_io = time.monotonic() if _c_tel is not None else 0.0
                                        seq_notes = validate_design_sequence(_c_seq, mpnn_complex_averages.get('Relaxed_Clashes', None), advanced_settings)
                                        mpnn_end_time = time.time() - _c_time
                                        elapsed_mpnn_text = f"{'%d hours, %d minutes, %d seconds' % (int(mpnn_end_time // 3600), int((mpnn_end_time % 3600) // 60), int(mpnn_end_time % 60))}"

                                        model_numbers = range(1, 6)
                                        statistics_labels = ['pLDDT', 'pTM', 'i_pTM', 'pAE', 'i_pAE', 'ipSAE', 'i_pLDDT', 'ss_pLDDT', 'Unrelaxed_Clashes', 'Relaxed_Clashes', 'Binder_Energy_Score', 'Surface_Hydrophobicity',
                                                            'ShapeComplementarity', 'PackStat', 'dG', 'dSASA', 'dG/dSASA', 'Interface_SASA_%', 'Interface_Hydrophobicity', 'n_InterfaceResidues', 'n_InterfaceHbonds', 'InterfaceHbondsPercentage',
                                                            'n_InterfaceUnsatHbonds', 'InterfaceUnsatHbondsPercentage', 'Interface_Helix%', 'Interface_BetaSheet%', 'Interface_Loop%', 'Binder_Helix%',
                                                            'Binder_BetaSheet%', 'Binder_Loop%', 'InterfaceAAs', 'Hotspot_RMSD', 'Target_RMSD']

                                        plddt_by_model = {}
                                        for model in model_numbers:
                                            raw_plddt = _c_complex_stats.get(model, {}).get('pLDDT')
                                            if isinstance(raw_plddt, (int, float)) and not isinstance(raw_plddt, bool):
                                                val = float(raw_plddt)
                                                if _math_mpnn.isfinite(val):
                                                    plddt_by_model[model] = val
                                        if not plddt_by_model:
                                            warnings.warn(
                                                f"No model produced a finite pLDDT for {_c_name}; skipping corrupted candidate without committing.",
                                                RuntimeWarning,
                                            )
                                            print(f"Warning: No model produced a finite pLDDT for {_c_name}; skipping candidate.")
                                            if _c_tel is not None:
                                                _c_tel.counts["n_mpnn_nonfinite_skipped"] += 1
                                            return {"accepted_delta": 0, "skipped_nonfinite": True}
                                        best_model_number = max(plddt_by_model, key=plddt_by_model.get)
                                        best_model_pdb = os.path.join(design_paths["MPNN/Relaxed"], f"{_c_name}_model{best_model_number}.pdb")
                                        best_mpnn_interface_residues = mpnn_interface_residues_by_model.get(best_model_number, "")

                                        mpnn_data = [_c_name, advanced_settings["design_algorithm"], _c_length, _c_seed, _c_helicity, target_settings["target_hotspot_residues"], _c_seq, best_mpnn_interface_residues, _c_score, _c_seqid]
                                        for label in statistics_labels:
                                            mpnn_data.append(mpnn_complex_averages.get(label, None))
                                            for model in model_numbers:
                                                mpnn_data.append(_c_complex_stats.get(model, {}).get(label, None))
                                        _b_stats_fin = _c_binder_stats_box[0]
                                        _b_avgs_fin = _c_binder_avgs_box[0]
                                        for label in ['pLDDT', 'pTM', 'pAE', 'Binder_RMSD']:
                                            mpnn_data.append(_b_avgs_fin.get(label, None))
                                            for model in model_numbers:
                                                mpnn_data.append(_b_stats_fin.get(model, {}).get(label, None))
                                        mpnn_data.extend([elapsed_mpnn_text, seq_notes, settings_file, filters_file, advanced_file])

                                        # Evaluate filters in memory BEFORE publishing so multi-driver final-slot
                                        # contenders that lose the campaign goal race never write surplus rows.
                                        filter_conditions = check_filters(mpnn_data, design_labels, filters)
                                        if filter_conditions == True:
                                            if _c_local_pass_count() >= _c_eff_pass_lim:
                                                _cleanup_surplus_candidate_files(_c_name, include_relaxed_and_monomer=True)
                                                if _c_tel is not None:
                                                    _c_tel.counts["n_mpnn_skipped_cap"] = (
                                                        _c_tel.counts.get("n_mpnn_skipped_cap", 0) + 1
                                                    )
                                                return {"accepted_delta": 0, "skipped_cap": True}

                                            if _c_pool_active:
                                                if _effective_design_slot_count() >= _final_designs_lim:
                                                    print(f"Skipping {_c_name}: campaign goal of {_final_designs_lim} design slots already reserved.")
                                                    _cleanup_surplus_candidate_files(_c_name, include_relaxed_and_monomer=True)
                                                    if _c_tel is not None:
                                                        _c_tel.counts["n_mpnn_skipped_cap"] = (
                                                            _c_tel.counts.get("n_mpnn_skipped_cap", 0) + 1
                                                        )
                                                    return {"accepted_delta": 0, "skipped_cap": True}
                                                _m1_pool_mod = globals().get("_mol1_mod")
                                                if _m1_pool_mod is None:
                                                    raise RuntimeError("Mol-1 module unavailable while Mol-1 pool mode is active")
                                                _staged_entry = _m1_pool_mod.stage_mol1_pool_candidate(
                                                    target_settings["design_path"],
                                                    trajectory_name=_c_design_name,
                                                    design_name=_c_name,
                                                    sequence=_c_seq,
                                                    ordinal=_c_ordinal,
                                                    relaxed_pdb=best_model_pdb,
                                                    af2_iptm=mpnn_complex_averages.get("i_pTM"),
                                                    af2_ipsae=mpnn_complex_averages.get("ipSAE"),
                                                    best_model_number=best_model_number,
                                                )
                                                # Record evaluated MPNN row exactly once before releasing sequence reservation.
                                                insert_data(mpnn_csv, mpnn_data, design_labels or None)
                                                if _c_pool_staged is not None:
                                                    _c_pool_staged.append(_staged_entry)
                                                print(
                                                    f"{_c_name} passed all filters "
                                                    f"(staged in Mol-1 pool: {_c_local_pass_count()}/{_c_eff_pass_lim})"
                                                )
                                                if _c_tel is not None:
                                                    _c_tel.counts["n_mpnn_pool_staged"] = (
                                                        _c_tel.counts.get("n_mpnn_pool_staged", 0) + 1
                                                    )
                                                return {"accepted_delta": 0, "pool_staged": 1}

                                            if _ledger is not None and hasattr(_ledger, "try_publish_accepted_design"):
                                                _pub_ok, _accepted_pdb_path = _ledger.try_publish_accepted_design(
                                                    _c_claim_id,
                                                    design_paths=design_paths,
                                                    mpnn_csv=mpnn_csv,
                                                    mpnn_row=mpnn_data,
                                                    design_labels=design_labels or None,
                                                    best_model_pdb=best_model_pdb,
                                                    expected_invocation_id=_invocation_id,
                                                    target_designs_override=_final_designs_lim,
                                                )
                                                if not _pub_ok:
                                                    print(f"Skipping {_c_name}: campaign goal of {_final_designs_lim} accepted designs already reached.")
                                                    _cleanup_surplus_candidate_files(_c_name, include_relaxed_and_monomer=True)
                                                    if _c_tel is not None:
                                                        _c_tel.counts["n_mpnn_skipped_cap"] = (
                                                            _c_tel.counts.get("n_mpnn_skipped_cap", 0) + 1
                                                        )
                                                    return {"accepted_delta": 0, "skipped_cap": True}
                                            else:
                                                if _matched_accepted_count() >= _final_designs_lim:
                                                    _cleanup_surplus_candidate_files(_c_name, include_relaxed_and_monomer=True)
                                                    if _c_tel is not None:
                                                        _c_tel.counts["n_mpnn_skipped_cap"] = (
                                                            _c_tel.counts.get("n_mpnn_skipped_cap", 0) + 1
                                                        )
                                                    return {"accepted_delta": 0, "skipped_cap": True}
                                                insert_data(mpnn_csv, mpnn_data, design_labels or None)
                                                _accepted_pdb_path = _copy_output_file(best_model_pdb, design_paths["Accepted"])
                                                if _cs_mod is not None and not _cs_mod.is_valid_accepted_pdb_path(_accepted_pdb_path):
                                                    raise OSError(
                                                        f"Accepted PDB copy produced invalid or empty file: {_accepted_pdb_path}"
                                                    )

                                            print(_c_name+" passed all filters")
                                            final_data = [''] + mpnn_data
                                            _final_rec_fn = globals().get("_record_accepted_final_row")
                                            if _final_rec_fn is not None:
                                                _prov_ok = _final_rec_fn(final_data, accepted_pdb_path=_accepted_pdb_path)
                                                if _prov_ok is False and _c_tel is not None:
                                                    _c_tel.counts["n_provisional_csv_errors"] = (
                                                        _c_tel.counts.get("n_provisional_csv_errors", 0) + 1
                                                    )
                                            else:
                                                insert_data(final_csv, final_data, final_labels or None)
                                            _accepted_delta = 1
                                            _c_acc_mpnn_box[0] += 1
                                            _cand_iptm = mpnn_complex_averages.get("i_pTM")
                                            if isinstance(_cand_iptm, (int, float)) and not isinstance(_cand_iptm, bool):
                                                if _c_best_iptm_box is not None and (_c_best_iptm_box[0] is None or float(_cand_iptm) > float(_c_best_iptm_box[0])):
                                                    _c_best_iptm_box[0] = float(_cand_iptm)
                                            if _c_tel is not None:
                                                _c_tel.counts["n_mpnn_accepted"] += 1

                                            _m1_mod_inline = globals().get("_mol1_mod")
                                            if _m1_mod_inline is not None:
                                                _m1_mod_inline.maybe_score_design_inline(
                                                    design_path=target_settings["design_path"],
                                                    design_name=_c_name,
                                                    sequence=_c_seq,
                                                    accepted_pdb=_accepted_pdb_path,
                                                    config=globals().get("_mol1_config"),
                                                    inline_state=globals().get("_mol1_inline_state"),
                                                    starting_pdb=target_settings.get("starting_pdb"),
                                                    chains=target_settings.get("chains"),
                                                    design_labels=design_labels,
                                                    mpnn_data=mpnn_data,
                                                    final_csv=final_csv,
                                                    design_paths=design_paths,
                                                    mpnn_csv=mpnn_csv,
                                                    final_labels=final_labels,
                                                    rank_by=rank_by_column,
                                                    single_worker_gpu=globals().get("_single_worker_gpu"),
                                                )

                                            if advanced_settings["save_design_animations"]:
                                                accepted_animation = os.path.join(design_paths["Accepted/Animation"], f"{_c_design_name}.html")
                                                if not os.path.exists(accepted_animation):
                                                    _copy_output_file(os.path.join(design_paths["Trajectory/Animation"], f"{_c_design_name}.html"), accepted_animation)

                                            if advanced_settings.get("save_design_trajectory_plots", False):
                                                plot_files = os.listdir(design_paths["Trajectory/Plots"])
                                                plots_to_copy = [f for f in plot_files if f.startswith(_c_design_name) and f.endswith('.png')]
                                                for accepted_plot in plots_to_copy:
                                                    source_plot = os.path.join(design_paths["Trajectory/Plots"], accepted_plot)
                                                    target_plot = os.path.join(design_paths["Accepted/Plots"], accepted_plot)
                                                    if not os.path.exists(target_plot):
                                                        _copy_output_file(source_plot, target_plot)
                                        else:
                                            insert_data(mpnn_csv, mpnn_data, design_labels or None)
                                            print(f"Unmet filter conditions for {_c_name}")
                                            special_prefixes = ('Average_', '1_', '2_', '3_', '4_', '5_')
                                            incremented_columns = set()
                                            for column in filter_conditions:
                                                base_column = column
                                                for prefix in special_prefixes:
                                                    if column.startswith(prefix):
                                                        base_column = column.split('_', 1)[1]
                                                        break
                                                incremented_columns.add(base_column)

                                            if incremented_columns:
                                                _ufn = globals().get("update_failures")
                                                if _ufn is not None:
                                                    _ufn(failure_csv, {col: 1 for col in incremented_columns})
                                                else:
                                                    failure_df = pd.read_csv(failure_csv)
                                                    for base_column in incremented_columns:
                                                        if base_column in failure_df.columns:
                                                            failure_df[base_column] = failure_df[base_column] + 1
                                                    failure_df.to_csv(failure_csv, index=False)

                                            _log_rejected_mpnn(_c_name, _c_seq, incremented_columns)
                                            _copy_output_file(best_model_pdb, design_paths["Rejected"])
                                            if _c_tel is not None:
                                                _c_tel.counts["n_mpnn_rejected"] += 1

                                        if _c_tel is not None:
                                            _c_tel.add_sub("mpnn_csv_filter_io_s", time.monotonic() - _t_csv_io)
                                        return {"accepted_delta": _accepted_delta}
                                    finally:
                                        _release_res()

                                return _finalize_score_and_commit, _commit_csv_and_filters, _release_res

                            # Track uncommitted per-trajectory sequence reservations & screened unrelaxed
                            # candidate names so any cap-skip or interrupt cleans up cleanly.
                            _traj_reserved_seqs = set()
                            _traj_uncommitted_screened = {}

                            def _release_traj_seq_now(_seq_s):
                                if _seq_s in _traj_reserved_seqs:
                                    _traj_reserved_seqs.discard(_seq_s)
                                    if _cs_mod is not None:
                                        _cs_mod.locked_release_mpnn_sequence(
                                            target_settings["design_path"],
                                            _seq_s,
                                            invocation_id=_invocation_id,
                                            claim_id=active_claim_id,
                                        )

                            def _prepare_screen_candidate(_mpnn_idx, mpnn_sequence):
                                global mpnn_n
                                _seq_str = mpnn_sequence["seq"]
                                if _cs_mod is not None:
                                    if not _cs_mod.locked_reserve_mpnn_sequence(
                                        target_settings["design_path"],
                                        mpnn_csv,
                                        _seq_str,
                                        invocation_id=_invocation_id,
                                        claim_id=active_claim_id,
                                        rejected_csv=rejected_mpnn_full_stats_csv,
                                    ):
                                        return None
                                    _traj_reserved_seqs.add(_seq_str)

                                _cand_ordinal = int(mpnn_n)
                                mpnn_n += 1
                                mpnn_time = time.time()
                                mpnn_design_name = design_name + "_mpnn" + str(_cand_ordinal)
                                mpnn_score = round(mpnn_sequence['score'], 2)
                                mpnn_seqid = round(mpnn_sequence['seqid'], 2)

                                if advanced_settings["save_mpnn_fasta"] is True:
                                    save_fasta(mpnn_design_name, _seq_str, design_paths)

                                # Remove stale partial PDBs ONCE before screening (never again before relax).
                                for model_num in prediction_models:
                                    for stale_dir_key in ("MPNN", "MPNN/Relaxed", "MPNN/Binder"):
                                        stale_dir = design_paths.get(stale_dir_key)
                                        if stale_dir:
                                            stale_pdb = os.path.join(stale_dir, f"{mpnn_design_name}_model{model_num+1}.pdb")
                                            try:
                                                os.remove(stale_pdb)
                                            except FileNotFoundError:
                                                pass

                                if _traj_tel is not None:
                                    _traj_tel.counts["n_mpnn_attempted"] += 1
                                return {
                                    "ordinal": _cand_ordinal,
                                    "src_idx": _mpnn_idx,
                                    "name": mpnn_design_name,
                                    "seq": _seq_str,
                                    "score": mpnn_score,
                                    "seqid": mpnn_seqid,
                                    "start_time": mpnn_time,
                                }

                            def _handle_screen_rejection(_entry, early_filter_details):
                                mpnn_design_name = _entry["name"]
                                _seq_str = _entry["seq"]
                                print(f"Base AF2 filters not passed for {mpnn_design_name}, skipping full interface scoring.")
                                failed_base = set()
                                for key in (early_filter_details or {}).keys():
                                    if key.startswith("Average_") and len(key) > len("Average_"):
                                        failed_base.add(key[len("Average_"):])
                                    else:
                                        parts = key.split('_')
                                        failed_base.add('_'.join(parts[1:]) if (len(parts) > 1 and parts[0].isdigit()) else key)
                                if (not _screen_all_first) and _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                    _dr_ok, _dr_res = _tmol_drain_slot.drain_if_ready(run_traj_finalizer=False)
                                    if _dr_ok:
                                        _apply_tmol_drain_result(_dr_res)
                                if (not _screen_all_first) and _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                    _defer_rej_owns_res = bool(_seq_str in _traj_reserved_seqs and _cs_mod is not None)
                                    _rej_res_released = [False]

                                    def _release_deferred_rej_res(
                                        _owns=_defer_rej_owns_res,
                                        _rel=_rej_res_released,
                                        _s=_seq_str,
                                        _cid=active_claim_id,
                                    ):
                                        if _owns and not _rel[0] and _cs_mod is not None:
                                            _rel[0] = True
                                            _cs_mod.locked_release_mpnn_sequence(
                                                target_settings["design_path"],
                                                _s,
                                                invocation_id=_invocation_id,
                                                claim_id=_cid,
                                            )

                                    def _flush_deferred_rej_and_release(
                                        _n=mpnn_design_name,
                                        _s=_seq_str,
                                        _f=set(failed_base),
                                        _rel_fn=_release_deferred_rej_res,
                                        _acc_box=_traj_accepted_mpnn_box,
                                        _pool_staged=_traj_pool_staged,
                                        _pool_active=_mol1_pool_active,
                                        _pass_lim=_local_pass_lim,
                                        _tel_ref=_traj_tel,
                                    ):
                                        try:
                                            _cur_local = (
                                                len(_pool_staged)
                                                if _pool_active
                                                else _acc_box[0]
                                            )
                                            if (
                                                _cur_local < _pass_lim
                                                and _effective_design_slot_count() < _final_designs_lim
                                            ):
                                                _log_rejected_mpnn(_n, _s, _f)
                                                if _tel_ref is not None:
                                                    _tel_ref.counts["n_mpnn_rejected"] += 1
                                        finally:
                                            _rel_fn()

                                    _tmol_drain_slot.append_deferred_reject(
                                        _flush_deferred_rej_and_release,
                                        abort_callback=_release_deferred_rej_res,
                                    )
                                    _traj_reserved_seqs.discard(_seq_str)
                                else:
                                    _log_rejected_mpnn(mpnn_design_name, _seq_str, failed_base)
                                    _release_traj_seq_now(_seq_str)
                                    if _traj_tel is not None:
                                        _traj_tel.counts["n_mpnn_rejected"] += 1

                            def _build_passer_dict(_entry, mpnn_complex_statistics, _inline_scope):
                                def _unrounded_stat_mean(_stats_by_model, _raw_key, _fallback_key):
                                    _raw_vals = []
                                    _fb_vals = []
                                    if isinstance(_stats_by_model, dict):
                                        for _m_dict in _stats_by_model.values():
                                            if not isinstance(_m_dict, dict):
                                                continue
                                            _rv = _m_dict.get(_raw_key)
                                            if isinstance(_rv, (int, float)) and not isinstance(_rv, bool) and _math_mpnn.isfinite(float(_rv)):
                                                _raw_vals.append(float(_rv))
                                            _fv = _m_dict.get(_fallback_key)
                                            if isinstance(_fv, (int, float)) and not isinstance(_fv, bool) and _math_mpnn.isfinite(float(_fv)):
                                                _fb_vals.append(float(_fv))
                                    if _raw_vals:
                                        return sum(_raw_vals) / len(_raw_vals)
                                    if _fb_vals:
                                        return sum(_fb_vals) / len(_fb_vals)
                                    return None

                                _iptm_avg = _unrounded_stat_mean(mpnn_complex_statistics, "_raw_i_ptm", "i_pTM")
                                _ipsae_avg = _unrounded_stat_mean(mpnn_complex_statistics, "_raw_ipSAE", "ipSAE")
                                if _iptm_avg is None:
                                    try:
                                        _iptm_avg = calculate_averages(mpnn_complex_statistics).get("i_pTM")
                                    except Exception:
                                        _iptm_avg = None
                                if _ipsae_avg is None:
                                    try:
                                        _ipsae_avg = calculate_averages(mpnn_complex_statistics).get("ipSAE")
                                    except Exception:
                                        _ipsae_avg = None

                                _traj_uncommitted_screened[_entry["name"]] = _entry["seq"]
                                return {
                                    "ordinal": _entry["ordinal"],
                                    "src_idx": _entry["src_idx"],
                                    "name": _entry["name"],
                                    "seq": _entry["seq"],
                                    "score": _entry["score"],
                                    "seqid": _entry["seqid"],
                                    "start_time": _entry["start_time"],
                                    "complex_stats": mpnn_complex_statistics,
                                    "iptm_avg": _iptm_avg,
                                    "ipsae_avg": _ipsae_avg,
                                    "inline_scope": _inline_scope,
                                }

                            def _screen_mpnn_candidates():
                                global _active_unadopted_tmol_scope, complex_prediction_model, binder_prediction_model
                                _pbc_base_kwargs = {"seed": int(seed), "use_pyrosetta": use_pyrosetta, "backend": scoring_backend}
                                if _mpnn_relax_backend is not None:
                                    _pbc_base_kwargs["relax_backend"] = _mpnn_relax_backend
                                if _traj_tel is not None:
                                    _pbc_base_kwargs["telemetry"] = _traj_tel

                                if _val_complex_bs > 1:
                                    _metal_pbc_extra = {}
                                    try:
                                        if "val_backend" in _inspect_mpnn.signature(_metal_pbc_batch_fn).parameters:
                                            _metal_pbc_extra["val_backend"] = "metal"
                                    except Exception:
                                        pass
                                    _mpnn_cursor = 0
                                    _total_mpnn = len(mpnn_sequences)
                                    while _mpnn_cursor < _total_mpnn:
                                        if not _screen_all_first:
                                            if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                                _dr_ok, _dr_res = _tmol_drain_slot.drain_if_ready(run_traj_finalizer=False)
                                                if _dr_ok:
                                                    _apply_tmol_drain_result(_dr_res)
                                            if (
                                                _local_pass_count() >= _local_pass_lim
                                                or _effective_design_slot_count() >= _final_designs_lim
                                            ):
                                                return
                                        _wave_entries = []
                                        while _mpnn_cursor < _total_mpnn and len(_wave_entries) < _val_complex_bs:
                                            _w_idx = _mpnn_cursor
                                            _mpnn_cursor += 1
                                            _prepared = _prepare_screen_candidate(_w_idx, mpnn_sequences[_w_idx])
                                            if _prepared is not None:
                                                _wave_entries.append(_prepared)
                                        if not _wave_entries:
                                            continue
                                        _wave_results = _metal_pbc_batch_fn(
                                            complex_prediction_model,
                                            [{"seq": e["seq"], "name": e["name"]} for e in _wave_entries],
                                            target_settings["starting_pdb"],
                                            target_settings["chains"],
                                            length,
                                            trajectory_pdb,
                                            prediction_models,
                                            prediction_settings,
                                            filters,
                                            design_paths,
                                            failure_csv,
                                            run_relax=False,
                                            batch_size=_val_complex_bs,
                                            **_metal_pbc_extra,
                                            **_pbc_base_kwargs,
                                        )
                                        _wave_passers = []
                                        for _w_entry, (_w_stats, _w_passed, _w_details) in zip(_wave_entries, _wave_results):
                                            if _w_passed:
                                                _wave_passers.append(_build_passer_dict(_w_entry, _w_stats, None))
                                        if _wave_passers and not _screen_all_first:
                                            _pending_mono_passers.clear()
                                            _pending_mono_passers.extend(_wave_passers)
                                        _wave_emitted_names = set()
                                        try:
                                            for _w_entry, (_w_stats, _w_passed, _w_details) in zip(_wave_entries, _wave_results):
                                                if not _w_passed:
                                                    _handle_screen_rejection(_w_entry, _w_details)
                                                    if (not _screen_all_first) and (
                                                        _local_pass_count() >= _local_pass_lim
                                                        or _effective_design_slot_count() >= _final_designs_lim
                                                    ):
                                                        return
                                                    continue
                                                _pass_rec = next(p for p in _wave_passers if p["name"] == _w_entry["name"])
                                                _wave_emitted_names.add(_pass_rec["name"])
                                                yield _pass_rec
                                        finally:
                                            if not _screen_all_first:
                                                for _p in _wave_passers:
                                                    if _p["name"] not in _wave_emitted_names:
                                                        _traj_uncommitted_screened.pop(_p["name"], None)
                                                        _cleanup_surplus_candidate_files(_p["name"], include_relaxed_and_monomer=True)
                                                        _release_traj_seq_now(_p["seq"])
                                    return

                                if _batch_complex_active:
                                    _reserved_batch = [
                                        _rec
                                        for _mpnn_idx, mpnn_sequence in enumerate(mpnn_sequences)
                                        if (_rec := _prepare_screen_candidate(_mpnn_idx, mpnn_sequence)) is not None
                                    ]
                                    if not _reserved_batch:
                                        return
                                    _pbc_b_kwargs = {
                                        **_pbc_base_kwargs,
                                        "run_relax": False,
                                        "max_batch_cap": _complex_batch_cap,
                                    }
                                    _cplx_batch_out = _cuda_pbc_batch_fn(
                                        complex_prediction_model,
                                        [(r["seq"], r["name"]) for r in _reserved_batch],
                                        target_settings["starting_pdb"],
                                        target_settings["chains"],
                                        length,
                                        trajectory_pdb,
                                        prediction_models,
                                        prediction_settings,
                                        filters,
                                        design_paths,
                                        failure_csv,
                                        **_pbc_b_kwargs,
                                    )
                                    for _rec_b, (mpnn_complex_statistics, pass_af2_filters, early_filter_details) in zip(
                                        _reserved_batch, _cplx_batch_out
                                    ):
                                        if not pass_af2_filters:
                                            _handle_screen_rejection(_rec_b, early_filter_details)
                                            continue
                                        yield _build_passer_dict(_rec_b, mpnn_complex_statistics, None)
                                    return

                                for _mpnn_idx, mpnn_sequence in enumerate(mpnn_sequences):
                                    if not _screen_all_first:
                                        if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                            _dr_ok, _dr_res = _tmol_drain_slot.drain_if_ready(run_traj_finalizer=False)
                                            if _dr_ok:
                                                _apply_tmol_drain_result(_dr_res)
                                        if (
                                            _local_pass_count() >= _local_pass_lim
                                            or _effective_design_slot_count() >= _final_designs_lim
                                        ):
                                            return

                                    _entry = _prepare_screen_candidate(_mpnn_idx, mpnn_sequence)
                                    if _entry is None:
                                        continue
                                    _seq_str = _entry["seq"]
                                    mpnn_design_name = _entry["name"]
                                    _pbc_kwargs = dict(_pbc_base_kwargs)

                                    _inline_scope = None
                                    if _use_extracted_relax:
                                        _pbc_kwargs["run_relax"] = False
                                        def _run_serial_pbc():
                                            global complex_prediction_model
                                            if complex_prediction_model is None:
                                                complex_prediction_model = _acquire_complex_prediction_model()
                                            return predict_binder_complex(
                                                complex_prediction_model,
                                                _seq_str, mpnn_design_name,
                                                target_settings["starting_pdb"], target_settings["chains"],
                                                length, trajectory_pdb, prediction_models, prediction_settings,
                                                filters, design_paths, failure_csv, **_pbc_kwargs
                                            )
                                        if _rl_mod is not None and hasattr(_rl_mod, "run_with_cuda_oom_recovery"):
                                            def _pbc_oom_tier1():
                                                if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                                    _apply_tmol_drain_result(_tmol_drain_slot.drain(run_traj_finalizer=False))
                                            def _pbc_oom_tier2():
                                                global complex_prediction_model, binder_prediction_model
                                                complex_prediction_model = None
                                                binder_prediction_model = None
                                                _pbc_oom_tier1()
                                            mpnn_complex_statistics, pass_af2_filters, early_filter_details = _rl_mod.run_with_cuda_oom_recovery(
                                                _run_serial_pbc,
                                                stage=f"val_complex(L={length})",
                                                on_tier1=_pbc_oom_tier1,
                                                on_tier2=_pbc_oom_tier2,
                                                bg_compiler=_bg_compiler,
                                                runtimes=(trajectory_runtime, validation_runtime),
                                            )
                                        else:
                                            mpnn_complex_statistics, pass_af2_filters, early_filter_details = _run_serial_pbc()
                                    else:
                                        # Legacy test-double compatibility path (predict_binder_complex runs relax inline).
                                        if complex_prediction_model is None:
                                            complex_prediction_model = _acquire_complex_prediction_model()
                                        _inline_scope = _make_async_relax_scope()
                                        _active_unadopted_tmol_scope = _inline_scope
                                        if _inline_scope is not None:
                                            with _inline_scope:
                                                try:
                                                    mpnn_complex_statistics, pass_af2_filters, early_filter_details = predict_binder_complex(
                                                        complex_prediction_model,
                                                        _seq_str, mpnn_design_name,
                                                        target_settings["starting_pdb"], target_settings["chains"],
                                                        length, trajectory_pdb, prediction_models, prediction_settings,
                                                        filters, design_paths, failure_csv, **_pbc_kwargs
                                                    )
                                                except BaseException as _pbc_exc:
                                                    if not isinstance(_pbc_exc, Exception):
                                                        _pre_signal_async_tmol_abort(_inline_scope)
                                                    try:
                                                        _inline_scope.cleanup(abort=True)
                                                    except Exception:
                                                        pass
                                                    _active_unadopted_tmol_scope = None
                                                    raise
                                        else:
                                            mpnn_complex_statistics, pass_af2_filters, early_filter_details = predict_binder_complex(
                                                complex_prediction_model,
                                                _seq_str, mpnn_design_name,
                                                target_settings["starting_pdb"], target_settings["chains"],
                                                length, trajectory_pdb, prediction_models, prediction_settings,
                                                filters, design_paths, failure_csv, **_pbc_kwargs
                                            )

                                    if not pass_af2_filters:
                                        if _inline_scope is not None:
                                            _inline_scope.cleanup()
                                            _active_unadopted_tmol_scope = None
                                        _handle_screen_rejection(_entry, early_filter_details)
                                        if (not _screen_all_first) and (
                                            _local_pass_count() >= _local_pass_lim
                                            or _effective_design_slot_count() >= _final_designs_lim
                                        ):
                                            return
                                        continue

                                    yield _build_passer_dict(_entry, mpnn_complex_statistics, _inline_scope)

                            try:
                                _screen_iter = _screen_mpnn_candidates()
                                _ranked_passers_list = None
                                if _screen_all_first:
                                    _ranked_passers_list = list(_screen_iter)

                                    def _af2_sort_key(_rec):
                                        def _norm_val(_v):
                                            if isinstance(_v, (int, float)) and not isinstance(_v, bool) and _math_mpnn.isfinite(float(_v)):
                                                return (0, -float(_v))
                                            return (1, 0.0)

                                        _k_iptm = _norm_val(_rec.get("iptm_avg"))
                                        _k_ipsae = _norm_val(_rec.get("ipsae_avg"))
                                        if _af2_rank_metric == "ipSAE":
                                            return (_k_ipsae[0], _k_ipsae[1], _k_iptm[0], _k_iptm[1], int(_rec["ordinal"]))
                                        return (_k_iptm[0], _k_iptm[1], _k_ipsae[0], _k_ipsae[1], int(_rec["ordinal"]))

                                    _ranked_passers_list.sort(key=_af2_sort_key)
                                    _dispatch_candidates = _ranked_passers_list
                                elif _mol1_pool_active and _use_extracted_relax and (_batch_monomer_active or _batch_complex_active):
                                    # --mol1-pool all with CUDA batched validation active: collect complex
                                    # passers in exact stock ordinal order (zero AF2 proxy bias) so monomer
                                    # validation batches across all complex-passing candidates.
                                    _ranked_passers_list = list(_screen_iter)
                                    _dispatch_candidates = _ranked_passers_list
                                else:
                                    _dispatch_candidates = _screen_iter

                                def _resolve_phase0_binder_alone(_bpm, _cand_cur, _disp_idx_cur):
                                    _cname = _cand_cur["name"]
                                    if _cname in _precomputed_monomers:
                                        _cached_bs, _cached_ba = _precomputed_monomers.pop(_cname)
                                        _pending_mono_passers[:] = [
                                            _p for _p in _pending_mono_passers if _p["name"] != _cname
                                        ]
                                        return _bpm, _cached_bs, _cached_ba
                                    if _ranked_passers_list is not None and _batch_monomer_active:
                                        _pend_n = (
                                            int(getattr(_tmol_drain_slot, "pending_count", 0))
                                            if (_tmol_drain_slot is not None and _tmol_drain_slot.has_pending)
                                            else 0
                                        )
                                        _rem_loc = max(1, _local_pass_lim - _local_pass_count() - _pend_n)
                                        _rem_glob = (
                                            _rem_loc
                                            if _mol1_pool_active
                                            else max(1, _final_designs_lim - _effective_design_slot_count() - _pend_n)
                                        )
                                        _wave_lim = min(_rem_loc, _rem_glob, _mono_batch_width)
                                        if _wave_lim >= 2:
                                            _wave_cands = []
                                            for _wc in _ranked_passers_list[_disp_idx_cur:]:
                                                if _wc["name"] not in _precomputed_monomers:
                                                    _wave_cands.append(_wc)
                                                    if len(_wave_cands) >= _wave_lim:
                                                        break
                                            if len(_wave_cands) >= 2:
                                                _bpm, _wave_res = _run_phase0_binder_alone_batch(_bpm, _wave_cands)
                                                _precomputed_monomers.update(_wave_res)
                                                _cached_bs, _cached_ba = _precomputed_monomers.pop(_cname)
                                                return _bpm, _cached_bs, _cached_ba
                                    _mono_candidates_here = (
                                        [
                                            {"seq": _p["seq"], "name": _p["name"]}
                                            for _p in _ranked_passers_list[_disp_idx_cur:]
                                            if _p["name"] not in _precomputed_monomers
                                        ]
                                        if _ranked_passers_list is not None
                                        else [
                                            {"seq": _p["seq"], "name": _p["name"]}
                                            for _p in _pending_mono_passers
                                            if _p["name"] not in _precomputed_monomers
                                        ]
                                    )
                                    if not _mono_candidates_here or _mono_candidates_here[0]["name"] != _cname:
                                        _mono_candidates_here = None
                                    _bpm, _b_stats_val, _b_avgs_val = _run_phase0_binder_alone(
                                        _bpm,
                                        _cand_cur["seq"],
                                        _cname,
                                        _batch_candidates=_mono_candidates_here,
                                    )
                                    _pending_mono_passers[:] = [
                                        _p for _p in _pending_mono_passers if _p["name"] != _cname
                                    ]
                                    return _bpm, _b_stats_val, _b_avgs_val

                                _wide_pyro_batch = bool(
                                    _use_async_pyro
                                    and _tmol_drain_slot is not None
                                    and (
                                        bool(_mpnn_sel_pol.wide_pyro_waves)
                                        if _mpnn_sel_pol is not None
                                        else (
                                            int(globals().get("_worker_count", 1)) <= 1
                                            and (int(_pyro_pool_mpnn.num_workers) // max(1, len(prediction_models))) > 1
                                        )
                                    )
                                )
                                _stopped_before_idx = None

                                for _disp_idx, _cand in enumerate(_dispatch_candidates):
                                    if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                        _dr_ok, _dr_res = _tmol_drain_slot.drain_if_ready(run_traj_finalizer=False)
                                        if _dr_ok:
                                            _apply_tmol_drain_result(_dr_res)
                                    if (
                                        _local_pass_count() >= _local_pass_lim
                                        or _effective_design_slot_count() >= _final_designs_lim
                                    ):
                                        if _ranked_passers_list is None:
                                            # Stock mode: a peer won during screening; clean up this yielded candidate.
                                            _traj_uncommitted_screened.pop(_cand["name"], None)
                                            _cleanup_surplus_candidate_files(_cand["name"], include_relaxed_and_monomer=False)
                                            _release_traj_seq_now(_cand["seq"])
                                            if _traj_tel is not None:
                                                _traj_tel.counts["n_mpnn_skipped_cap"] = (
                                                    _traj_tel.counts.get("n_mpnn_skipped_cap", 0) + 1
                                                )
                                        _stopped_before_idx = _disp_idx
                                        break

                                    mpnn_design_name = _cand["name"]
                                    _traj_uncommitted_screened.pop(mpnn_design_name, None)
                                    _cand_seq = _cand["seq"]
                                    mpnn_score = _cand["score"]
                                    mpnn_seqid = _cand["seqid"]
                                    mpnn_time = _cand["start_time"]
                                    mpnn_complex_statistics = _cand["complex_stats"]
                                    _seq_reserved = _cand_seq in _traj_reserved_seqs
                                    _async_tmol_scope = _cand.get("inline_scope")
                                    _scope_adopted = False
                                    try:
                                        if _use_extracted_relax:
                                            _async_tmol_scope = _make_async_relax_scope()
                                            _active_unadopted_tmol_scope = _async_tmol_scope
                                            _rel_kwargs = {
                                                "use_pyrosetta": use_pyrosetta,
                                                "backend": scoring_backend,
                                            }
                                            if _mpnn_relax_backend is not None:
                                                _rel_kwargs["relax_backend"] = _mpnn_relax_backend
                                            if _traj_tel is not None:
                                                _rel_kwargs["telemetry"] = _traj_tel
                                            if _async_tmol_scope is not None:
                                                with _async_tmol_scope:
                                                    try:
                                                        _relax_complex_fn(
                                                            mpnn_design_name,
                                                            prediction_models,
                                                            design_paths,
                                                            **_rel_kwargs,
                                                        )
                                                    except BaseException as _rel_exc:
                                                        if not isinstance(_rel_exc, Exception):
                                                            _pre_signal_async_tmol_abort(_async_tmol_scope)
                                                        raise
                                            else:
                                                _relax_complex_fn(
                                                    mpnn_design_name,
                                                    prediction_models,
                                                    design_paths,
                                                    **_rel_kwargs,
                                                )
                                        if _traj_tel is not None:
                                            _traj_tel.counts["n_mpnn_relax_submitted"] = (
                                                _traj_tel.counts.get("n_mpnn_relax_submitted", 0) + 1
                                            )

                                        _async_tmol_job = _async_tmol_scope.job if _async_tmol_scope is not None else None
                                        _precomputed_unrelaxed = {}
                                        _pre_elapsed_s = 0.0
                                        _b_stats_box = [None]
                                        _b_avgs_box = [None]

                                        if _async_tmol_job is not None:
                                            try:
                                                binder_prediction_model, _b_stats_val, _b_avgs_val = _resolve_phase0_binder_alone(
                                                    binder_prediction_model, _cand, _disp_idx
                                                )
                                                _b_stats_box[0] = _b_stats_val
                                                _b_avgs_box[0] = _b_avgs_val
                                                if not _staging_pruned_this_traj and _rl_mod is not None:
                                                    _rl_mod.clear_jax_staging_caches(
                                                        protected_runtimes=(validation_runtime,) if validation_runtime is not None else (),
                                                    )
                                                    _staging_pruned_this_traj = True
                                                _t_pre = time.monotonic() if _traj_tel is not None else 0.0
                                                _bio_mod = globals().get("biopython_utils")
                                                if _bio_mod is None:
                                                    _sys_mod_bp = globals().get("sys")
                                                    if _sys_mod_bp is not None:
                                                        _bio_mod = _sys_mod_bp.modules.get("functions.biopython_utils")
                                                _dssp_path_pre = advanced_settings.get("dssp_path") if isinstance(advanced_settings, dict) else None
                                                _can_prewarm_dssp = (
                                                    bool(_dssp_path_pre)
                                                    and _bio_mod is not None
                                                    and calc_ss_percentage is getattr(_bio_mod, "calc_ss_percentage", None)
                                                    and callable(getattr(_bio_mod, "safe_dssp_calculation", None))
                                                    and getattr(_bio_mod, "PDBParser", None) is not None
                                                )
                                                for model_num in prediction_models:
                                                    mpnn_design_pdb = os.path.join(design_paths["MPNN"], f"{mpnn_design_name}_model{model_num+1}.pdb")
                                                    if os.path.exists(mpnn_design_pdb):
                                                        _precomputed_unrelaxed[model_num] = (
                                                            calculate_clash_score(mpnn_design_pdb),
                                                            unaligned_rmsd(trajectory_pdb, mpnn_design_pdb, binder_chain, binder_chain, use_pyrosetta=use_pyrosetta, backend=scoring_backend),
                                                            target_pdb_rmsd(mpnn_design_pdb, target_settings["starting_pdb"], target_settings["chains"]),
                                                        )
                                                        if _can_prewarm_dssp and not _async_tmol_job.done:
                                                            try:
                                                                _bio_mod.safe_dssp_calculation(
                                                                    None,
                                                                    mpnn_design_pdb,
                                                                    _dssp_path_pre,
                                                                    max_retries=1,
                                                                    cache_failure=False,
                                                                )
                                                            except Exception:
                                                                pass
                                                _pre_elapsed_s = (time.monotonic() - _t_pre) if _traj_tel is not None else 0.0
                                            except BaseException as _p0_exc:
                                                if not isinstance(_p0_exc, Exception):
                                                    _pre_signal_async_tmol_abort(_async_tmol_scope)
                                                if _async_tmol_scope is not None:
                                                    _async_tmol_scope.cleanup(abort=True)
                                                    _scope_adopted = True
                                                    _active_unadopted_tmol_scope = None
                                                raise

                                            if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                                _dr_ok, _dr_res = _tmol_drain_slot.drain_if_ready(run_traj_finalizer=False)
                                                if _dr_ok:
                                                    _apply_tmol_drain_result(_dr_res)

                                            _cross_traj_pipe_ok = False
                                            if _tmol_drain_slot is not None:
                                                _cross_traj_pipe_ok = _check_cross_traj_runtime_ok(_mpnn_relax_backend)
                                            _eff_q_depth = 1
                                            if _tmol_drain_slot is not None:
                                                if scoring_backend == "pyrosetta" and _pyro_pool_mpnn is not None and _pyro_mod_mpnn is not None:
                                                    _target_q_depth = int(globals().get("_pyrosetta_async_q_depth") or 0)
                                                    if _target_q_depth < 1:
                                                        _target_q_depth = int(
                                                            _pyro_mod_mpnn.resolve_async_pyrosetta_queue_depth(
                                                                _pyro_pool_mpnn.num_workers,
                                                                poses_per_candidate=len(prediction_models),
                                                                num_seqs=int(advanced_settings.get("num_seqs", 20) or 20),
                                                            )
                                                        )
                                                else:
                                                    _target_q_depth = int(
                                                        resolve_async_tmol_queue_depth(
                                                            relax_backend=_mpnn_relax_backend,
                                                            poses_per_candidate=len(prediction_models),
                                                        )
                                                    )
                                                _eff_q_depth = min(
                                                    int(_tmol_drain_slot.max_depth),
                                                    _target_q_depth,
                                                )

                                            if _ranked_passers_list is not None:
                                                _has_more_mpnn = (_disp_idx + 1) < len(_ranked_passers_list)
                                            else:
                                                _has_more_mpnn = (_cand["src_idx"] + 1) < len(mpnn_sequences)

                                            _drain_wave_after_defer = False
                                            if _wide_pyro_batch and _cross_traj_pipe_ok:
                                                # Design A: Bounded wide batches (b = W // P, up to full single wave on
                                                # big CPU/RAM servers) + existing last-batch cross-trajectory handoff.
                                                _p_models = max(1, len(prediction_models))
                                                _wide_batch_b = min(
                                                    _eff_q_depth,
                                                    max(1, int(_pyro_pool_mpnn.num_workers) // _p_models),
                                                )
                                                _cur_pending_now = int(getattr(_tmol_drain_slot, "pending_count", 0))
                                                _pend_after_now = _cur_pending_now + 1
                                                _rem_traj_cap = max(1, _local_pass_lim - _local_pass_count())
                                                _eff_pend_goal = min(_pend_after_now, _rem_traj_cap)
                                                _queue_has_room = (
                                                    not bool(getattr(_tmol_drain_slot, "is_full", True))
                                                    and _cur_pending_now < _eff_q_depth
                                                )
                                                if _has_more_mpnn:
                                                    _should_defer_now = _queue_has_room
                                                    _drain_wave_after_defer = (_pend_after_now >= _wide_batch_b)
                                                else:
                                                    _can_defer_cross = _can_overlap_cross_trajectory_budget(
                                                        pending_candidates=_eff_pend_goal
                                                    )
                                                    _should_defer_now = (
                                                        _queue_has_room
                                                        and ((not _async_tmol_job.done) or _tmol_drain_slot.has_pending)
                                                        and _can_defer_cross
                                                    )
                                            else:
                                                # Stock / tmol / openmm / multi-driver scheduling (exact budget rules).
                                                if _tmol_drain_slot is not None and _cross_traj_pipe_ok:
                                                    _drain_one_fn = getattr(_tmol_drain_slot, "drain_one", _tmol_drain_slot.drain)
                                                    while _tmol_drain_slot.has_pending:
                                                        _cur_pending = int(getattr(_tmol_drain_slot, "pending_count", 1))
                                                        _pend_after = _cur_pending + 1
                                                        _queue_full = (
                                                            bool(getattr(_tmol_drain_slot, "is_full", True))
                                                            or _cur_pending >= _eff_q_depth
                                                        )
                                                        if _has_more_mpnn:
                                                            _budget_tight = (
                                                                (_local_pass_count() + _pend_after) >= _local_pass_lim
                                                                or (
                                                                    (not _mol1_pool_active)
                                                                    and (_effective_design_slot_count() + _pend_after) >= _final_designs_lim
                                                                )
                                                            )
                                                        else:
                                                            _budget_tight = (
                                                                _mol1_pool_active
                                                                or (_effective_design_slot_count() + _pend_after) >= _final_designs_lim
                                                            )
                                                        if not (_queue_full or _budget_tight):
                                                            break
                                                        _apply_tmol_drain_result(_drain_one_fn(run_traj_finalizer=False))

                                                _cur_pending_now = (
                                                    int(getattr(_tmol_drain_slot, "pending_count", 1))
                                                    if (_tmol_drain_slot is not None and _tmol_drain_slot.has_pending)
                                                    else 0
                                                )
                                                _pend_after_now = _cur_pending_now + 1
                                                _can_defer_intra = (
                                                    _has_more_mpnn
                                                    and (int(globals().get("_worker_count", 1)) <= 1 or _mol1_pool_active)
                                                    and (_local_pass_count() + _pend_after_now) < _local_pass_lim
                                                    and (
                                                        _mol1_pool_active
                                                        or (_effective_design_slot_count() + _pend_after_now) < _final_designs_lim
                                                    )
                                                )
                                                _can_defer_cross = (
                                                    (not _has_more_mpnn)
                                                    and _can_overlap_cross_trajectory_budget(pending_candidates=_pend_after_now)
                                                )
                                                _queue_has_room = (
                                                    _tmol_drain_slot is not None
                                                    and not bool(getattr(_tmol_drain_slot, "is_full", _tmol_drain_slot.has_pending))
                                                    and _cur_pending_now < _eff_q_depth
                                                )
                                                _should_defer_now = (
                                                    _tmol_drain_slot is not None
                                                    and _cross_traj_pipe_ok
                                                    and _queue_has_room
                                                    and ((not _async_tmol_job.done) or _tmol_drain_slot.has_pending)
                                                    and (_can_defer_intra or _can_defer_cross)
                                                )

                                            if not _should_defer_now and _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                                _apply_tmol_drain_result(_tmol_drain_slot.drain(run_traj_finalizer=False))
                                            _fin_fn, _commit_fn, _abort_fn = _make_candidate_finalizer(
                                                _c_scope=_async_tmol_scope,
                                                _c_job=_async_tmol_job,
                                                _c_name=mpnn_design_name,
                                                _c_ordinal=_cand["ordinal"],
                                                _c_seq=_cand_seq,
                                                _c_score=mpnn_score,
                                                _c_seqid=mpnn_seqid,
                                                _c_time=mpnn_time,
                                                _c_complex_stats=mpnn_complex_statistics,
                                                _c_binder_stats_box=_b_stats_box,
                                                _c_binder_avgs_box=_b_avgs_box,
                                                _c_precomputed=dict(_precomputed_unrelaxed),
                                                _c_pre_s=_pre_elapsed_s,
                                                _c_use_batch_score=_use_tmol_batch_score,
                                                _c_traj_pdb=trajectory_pdb,
                                                _c_design_name=design_name,
                                                _c_length=length,
                                                _c_seed=seed,
                                                _c_helicity=helicity_value,
                                                _c_tel=_traj_tel,
                                                _c_claim_id=active_claim_id,
                                                _c_owns_seq_reservation=_should_defer_now and _seq_reserved,
                                                _c_acc_mpnn_box=_traj_accepted_mpnn_box,
                                                _c_best_iptm_box=_traj_best_iptm_box,
                                                _c_pool_active=_mol1_pool_active,
                                                _c_pool_staged=_traj_pool_staged,
                                                _c_pass_lim=_local_pass_lim,
                                            )
                                            if _should_defer_now:
                                                _tmol_drain_slot.defer(
                                                    _async_tmol_job,
                                                    _async_tmol_scope,
                                                    _fin_fn,
                                                    abort_fn=_abort_fn,
                                                )
                                                _scope_adopted = True
                                                _active_unadopted_tmol_scope = None
                                                _traj_reserved_seqs.discard(_cand_seq)
                                                _seq_reserved = False
                                                if _drain_wave_after_defer:
                                                    _apply_tmol_drain_result(_tmol_drain_slot.drain(run_traj_finalizer=False))
                                                    if (
                                                        _local_pass_count() >= _local_pass_lim
                                                        or _effective_design_slot_count() >= _final_designs_lim
                                                    ):
                                                        _stopped_before_idx = _disp_idx + 1
                                                        break
                                                continue
                                            _cand_res = _fin_fn()
                                            _scope_adopted = True
                                            _active_unadopted_tmol_scope = None
                                            _apply_tmol_drain_result(_cand_res)
                                        else:
                                            if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                                _apply_tmol_drain_result(_tmol_drain_slot.drain(run_traj_finalizer=False))
                                            if not _staging_pruned_this_traj and _rl_mod is not None:
                                                _rl_mod.clear_jax_staging_caches(
                                                    protected_runtimes=(validation_runtime,) if validation_runtime is not None else (),
                                                )
                                                _staging_pruned_this_traj = True
                                            _fin_fn, _commit_fn, _abort_fn = _make_candidate_finalizer(
                                                _c_scope=_async_tmol_scope,
                                                _c_job=None,
                                                _c_name=mpnn_design_name,
                                                _c_ordinal=_cand["ordinal"],
                                                _c_seq=_cand_seq,
                                                _c_score=mpnn_score,
                                                _c_seqid=mpnn_seqid,
                                                _c_time=mpnn_time,
                                                _c_complex_stats=mpnn_complex_statistics,
                                                _c_binder_stats_box=_b_stats_box,
                                                _c_binder_avgs_box=_b_avgs_box,
                                                _c_precomputed={},
                                                _c_pre_s=0.0,
                                                _c_use_batch_score=_use_tmol_batch_score,
                                                _c_traj_pdb=trajectory_pdb,
                                                _c_design_name=design_name,
                                                _c_length=length,
                                                _c_seed=seed,
                                                _c_helicity=helicity_value,
                                                _c_tel=_traj_tel,
                                                _c_claim_id=active_claim_id,
                                                _c_owns_seq_reservation=False,
                                                _c_acc_mpnn_box=_traj_accepted_mpnn_box,
                                                _c_best_iptm_box=_traj_best_iptm_box,
                                                _c_pool_active=_mol1_pool_active,
                                                _c_pool_staged=_traj_pool_staged,
                                                _c_pass_lim=_local_pass_lim,
                                            )
                                            _phase1_res = _fin_fn()
                                            _scope_adopted = True
                                            _active_unadopted_tmol_scope = None
                                            if isinstance(_phase1_res, dict) and _phase1_res.get("needs_phase0"):
                                                binder_prediction_model, _b_stats_val, _b_avgs_val = _resolve_phase0_binder_alone(
                                                    binder_prediction_model, _cand, _disp_idx
                                                )
                                                _b_stats_box[0] = _b_stats_val
                                                _b_avgs_box[0] = _b_avgs_val
                                                _cand_res = _commit_fn(
                                                    _phase1_res["mpnn_complex_averages"],
                                                    _phase1_res["mpnn_interface_residues_by_model"],
                                                )
                                            else:
                                                _cand_res = _phase1_res
                                            _apply_tmol_drain_result(_cand_res)

                                        if (
                                            _local_pass_count() >= _local_pass_lim
                                            or _effective_design_slot_count() >= _final_designs_lim
                                        ):
                                            _stopped_before_idx = _disp_idx + 1
                                            break
                                    except BaseException:
                                        if _async_tmol_scope is not None and not _scope_adopted:
                                            _pre_signal_async_tmol_abort(_async_tmol_scope)
                                            try:
                                                _async_tmol_scope.cleanup(abort=True)
                                            except Exception:
                                                pass
                                            _scope_adopted = True
                                        raise
                                    finally:
                                        _active_unadopted_tmol_scope = None
                                        if _async_tmol_scope is not None and not _scope_adopted:
                                            try:
                                                _async_tmol_scope.cleanup(abort=False)
                                            except Exception:
                                                pass
                                        if _seq_reserved:
                                            _release_traj_seq_now(_cand_seq)

                                # Account for & clean up any ranked passers left un-dispatched after hitting cap.
                                if _ranked_passers_list is not None and _stopped_before_idx is not None:
                                    for _rem_cand in _ranked_passers_list[_stopped_before_idx:]:
                                        _traj_uncommitted_screened.pop(_rem_cand["name"], None)
                                        _had_pre_mono = _precomputed_monomers.pop(_rem_cand["name"], None) is not None
                                        _cleanup_surplus_candidate_files(_rem_cand["name"], include_relaxed_and_monomer=_had_pre_mono)
                                        _release_traj_seq_now(_rem_cand["seq"])
                                        if _traj_tel is not None:
                                            _traj_tel.counts["n_mpnn_skipped_cap"] = (
                                                _traj_tel.counts.get("n_mpnn_skipped_cap", 0) + 1
                                            )
                            finally:
                                _pending_mono_passers.clear()
                                for _leftover_name, _leftover_seq_s in list(_traj_uncommitted_screened.items()):
                                    _traj_uncommitted_screened.pop(_leftover_name, None)
                                    _had_pre_mono = _precomputed_monomers.pop(_leftover_name, None) is not None
                                    _cleanup_surplus_candidate_files(_leftover_name, include_relaxed_and_monomer=_had_pre_mono)
                                    _release_traj_seq_now(_leftover_seq_s)
                                for _leftover_mono_name in list(_precomputed_monomers.keys()):
                                    _precomputed_monomers.pop(_leftover_mono_name, None)
                                    _cleanup_surplus_candidate_files(_leftover_mono_name, include_relaxed_and_monomer=True)
                                for _leftover_seq in list(_traj_reserved_seqs):
                                    _release_traj_seq_now(_leftover_seq)

                            if validation_runtime is not None:
                                complex_prediction_model = None
                                binder_prediction_model = None
                                try:
                                    validation_runtime.release_outputs(prune_staging_caches=True)
                                except TypeError:
                                    validation_runtime.release_outputs()
                            else:
                                if _rl_mod is not None:
                                    _rl_mod.release_transient_buffers(complex_prediction_model, binder_prediction_model)
                                complex_prediction_model = None
                                binder_prediction_model = None
                                if _rl_mod is not None:
                                    _rl_mod.release_transient_buffers(prune_staging_caches=True)
                            if _traj_tel is not None:
                                _traj_tel.mark_stage("mpnn_loop_total_s", next_stage="traj_cleanup_s")
                                _traj_tel.memory["after_validation"] = _tel_mod.sample_worker_memory()

                            if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                _dr_ok, _dr_res = _tmol_drain_slot.drain_if_ready(run_traj_finalizer=False)
                                if _dr_ok:
                                    _apply_tmol_drain_result(_dr_res)
                            if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                _handoff_relax_backend = globals().get("relax_backend")
                                _handoff_rem_cap = max(
                                    1,
                                    int(advanced_settings["max_mpnn_sequences"]) - _traj_accepted_mpnn_box[0],
                                )
                                _handoff_eff_pend = min(
                                    int(getattr(_tmol_drain_slot, "pending_count", 1)),
                                    _handoff_rem_cap,
                                )
                                _can_handoff_cross = (
                                    not _tmol_drain_slot.is_ready()
                                    and not _metal_batched_design_queue
                                    and _can_overlap_cross_trajectory_budget(
                                        pending_candidates=_handoff_eff_pend
                                    )
                                    and _check_cross_traj_runtime_ok(_handoff_relax_backend)
                                )
                                if _can_handoff_cross:
                                    _traj_fg_end_ns = time.monotonic_ns()
                                    _def_traj_pdb = trajectory_pdb
                                    _def_design_name = design_name
                                    _def_design_start = design_start_time
                                    _def_claim_id = active_claim_id
                                    _def_traj_tel = _traj_tel
                                    _def_traj_tel_started = _traj_tel_started
                                    _def_acc_box = _traj_accepted_mpnn_box
                                    _def_best_iptm_box = _traj_best_iptm_box
                                    _def_traj_n_next = trajectory_n + 1
                                    _def_ee_ctrl = _traj_ee_ctrl
                                    _def_ee_mod = _ee_mod_loop
                                    _def_length = length
                                    _def_seed = seed
                                    _def_tel_emitted = [False]
                                    _def_ledger_done = [False]

                                    def _finish_deferred_trajectory(
                                        _tpdb=_def_traj_pdb,
                                        _dname=_def_design_name,
                                        _dstart=_def_design_start,
                                        _cid=_def_claim_id,
                                        _ttel=_def_traj_tel,
                                        _tstarted=_def_traj_tel_started,
                                        _abox=_def_acc_box,
                                        _bibox=_def_best_iptm_box,
                                        _end_ns=_traj_fg_end_ns,
                                        _tn_next=_def_traj_n_next,
                                        _eectrl=_def_ee_ctrl,
                                        _eemod=_def_ee_mod,
                                        _dlen=_def_length,
                                        _dseed=_def_seed,
                                        _actual_gate=locals().get("_traj_actual_exit_gate", "FULL"),
                                        _tel_done=_def_tel_emitted,
                                        _led_done=_def_ledger_done,
                                    ):
                                        if _eectrl is not None and _eemod is not None and _eectrl.policy.mode == "shadow":
                                            _eemod.append_shadow_record(
                                                target_settings["design_path"],
                                                _eectrl,
                                                actual_exit_gate=(_ttel.exit_gate if _ttel is not None else _actual_gate),
                                                n_accepted=int(_abox[0]),
                                                best_accepted_iptm=_bibox[0],
                                                length=_dlen,
                                                seed=_dseed,
                                                invocation_id=_invocation_id,
                                            )
                                        if _abox[0] >= 1:
                                            print("Found " + str(_abox[0]) + " MPNN designs passing filters")
                                            print("")
                                        else:
                                            print("No accepted MPNN designs found for this trajectory.")
                                            print("")
                                        if advanced_settings["remove_unrelaxed_trajectory"] and os.path.exists(_tpdb):
                                            os.remove(_tpdb)
                                        _dtime = time.time() - _dstart
                                        _dtext = f"{'%d hours, %d minutes, %d seconds' % (int(_dtime // 3600), int((_dtime % 3600) // 60), int(_dtime % 60))}"
                                        print("Design and validation of trajectory " + _dname + " took: " + _dtext)
                                        try:
                                            if _ledger is not None and _cid is not None:
                                                _ledger.finish_trajectory(
                                                    _cid,
                                                    _state_worker_id,
                                                    completed=True,
                                                    design_paths=design_paths,
                                                    expected_invocation_id=_invocation_id,
                                                )
                                                _led_done[0] = True
                                        except BaseException:
                                            raise
                                        else:
                                            if _ttel is not None and _tstarted and not _tel_done[0]:
                                                _tel_done[0] = True
                                                try:
                                                    _ttel.status = "completed"
                                                    _tel.emit(
                                                        "trajectory",
                                                        flush=True,
                                                        **_ttel.to_record(
                                                            end_mono_ns=_end_ns,
                                                            trailing_stage="traj_cleanup_s",
                                                        ),
                                                    )
                                                except Exception:
                                                    pass
                                        if _tn_next % 10 == 0:
                                            clear_dssp_cache()
                                            print(f"Cleared DSSP cache after {_tn_next} trajectories")

                                    def _abort_deferred_trajectory(
                                        _cid=_def_claim_id,
                                        _ttel=_def_traj_tel,
                                        _tstarted=_def_traj_tel_started,
                                        _tel_done=_def_tel_emitted,
                                        _led_done=_def_ledger_done,
                                    ):
                                        if not _led_done[0]:
                                            try:
                                                if _ledger is not None and _cid is not None:
                                                    _ledger.finish_trajectory(
                                                        _cid,
                                                        _state_worker_id,
                                                        completed=False,
                                                        design_paths=design_paths,
                                                        expected_invocation_id=_invocation_id,
                                                    )
                                                    _led_done[0] = True
                                            except Exception:
                                                pass
                                        if _ttel is not None and _tstarted and not _tel_done[0]:
                                            _tel_done[0] = True
                                            try:
                                                _ttel.status = "error"
                                                _ttel.exit_gate = "ERROR"
                                                _tel.emit(
                                                    "trajectory",
                                                    flush=True,
                                                    **_ttel.to_record(trailing_stage="traj_cleanup_s"),
                                                )
                                            except Exception:
                                                pass

                                    _tmol_drain_slot.attach_trajectory_finalizer(
                                        _finish_deferred_trajectory,
                                        traj_abort_fn=_abort_deferred_trajectory,
                                    )
                                    _traj_deferred = True
                                else:
                                    _apply_tmol_drain_result(_tmol_drain_slot.drain(run_traj_finalizer=False))

                            if not _traj_deferred:
                                if _mol1_pool_active:
                                    if _traj_pool_staged:
                                        _m1_close_mod = globals().get("_mol1_mod")
                                        _manifest_rel = _m1_close_mod.write_mol1_pool_manifest(
                                            target_settings["design_path"],
                                            trajectory_name=design_name,
                                            invocation_id=_invocation_id,
                                            candidates=_traj_pool_staged,
                                            complete=True,
                                        )
                                        if _ledger is not None and hasattr(_ledger, "commit_mol1_pool"):
                                            _q_res, _a_now, _r_now = _ledger.commit_mol1_pool(
                                                active_claim_id,
                                                trajectory_name=design_name,
                                                manifest_rel=_manifest_rel,
                                                pool_size=len(_traj_pool_staged),
                                                max_mpnn_sequences=_max_mpnn_lim,
                                                design_paths=design_paths,
                                                mpnn_csv=mpnn_csv,
                                                candidate_designs=[str(c["design"]) for c in _traj_pool_staged],
                                                expected_invocation_id=_invocation_id,
                                                target_designs_override=_final_designs_lim,
                                            )
                                            if _q_res > 0:
                                                print(
                                                    f"Mol-1 pool staged for {design_name}: {len(_traj_pool_staged)} "
                                                    f"filter-passing variant(s), reserved {_q_res} slot(s) "
                                                    f"(accepted={_a_now}, reserved={_r_now}/{_final_designs_lim})."
                                                )
                                            else:
                                                shutil.rmtree(
                                                    os.path.dirname(os.path.join(target_settings["design_path"], _manifest_rel)),
                                                    ignore_errors=True,
                                                )
                                                print(
                                                    f"Mol-1 pool for {design_name} is surplus "
                                                    f"(accepted={_a_now}, reserved={_r_now}/{_final_designs_lim}); skipping."
                                                )
                                        else:
                                            print(f"Found {len(_traj_pool_staged)} MPNN designs staged for Mol-1 pool")
                                        print("")
                                    else:
                                        print("No accepted MPNN designs found for this trajectory.")
                                        print("")
                                elif _traj_accepted_mpnn_box[0] >= 1:
                                    print("Found "+str(_traj_accepted_mpnn_box[0])+" MPNN designs passing filters")
                                    print("")
                                else:
                                    print("No accepted MPNN designs found for this trajectory.")
                                    print("")

                        else:
                            if _bg_compiler is not None and _val_bg_key is not None:
                                _bg_compiler.cancel_pending(_val_bg_key)
                            print('Duplicate MPNN designs sampled with different trajectory, skipping current trajectory optimisation')
                            print("")
                            _traj_actual_exit_gate = "DUP_MPNN"
                            if _traj_tel is not None:
                                _traj_tel.exit_gate = "DUP_MPNN"

                        if not _traj_deferred:
                            # save space by removing unrelaxed design trajectory PDB
                            if advanced_settings["remove_unrelaxed_trajectory"]:
                                os.remove(trajectory_pdb)

                            # measure time it took to generate designs for one trajectory
                            design_time = time.time() - design_start_time
                            design_time_text = f"{'%d hours, %d minutes, %d seconds' % (int(design_time // 3600), int((design_time % 3600) // 60), int(design_time % 60))}"
                            print("Design and validation of trajectory "+design_name+" took: "+design_time_text)

                    # Legacy single-process rejection check fallback when _ledger is absent (AST-sliced tests)
                    if not _traj_deferred and _ledger is None and trajectory_n >= advanced_settings["start_monitoring"] and advanced_settings["enable_rejection_check"]:
                        acceptance = accepted_designs / trajectory_n
                        if not acceptance >= advanced_settings["acceptance_rate"]:
                            _driver_stop_reason = "low_acceptance_rate"
                            print("The ratio of successful designs is lower than defined acceptance rate! Consider changing your design settings!")
                            print("Script execution stopping...")
                            check_accepted_designs(design_paths, mpnn_csv, final_labels, final_csv,
                                                   advanced_settings, target_settings, design_labels,
                                                   rank_by=rank_by_column, finalize=True)
                            attempt_completed = True
                            break

                attempt_completed = True
                if not _traj_deferred:
                    trajectory_n += 1
                    if trajectory_n % 10 == 0:
                        clear_dssp_cache()
                        print(f"Cleared DSSP cache after {trajectory_n} trajectories")
                    gc.collect()
            else:
                _traj_skip_reason = "trajectory_exists"
        finally:
            # Never retain driver-local references to validation models across trajectories
            # so ValidationModelRuntime's bounded LRU cache is the sole strong owner.
            complex_prediction_model = None
            binder_prediction_model = None
            if not _traj_deferred:
                if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending and not _tmol_drain_slot.has_trajectory_finalizer:
                    _tmol_drain_slot.abort()
                _cleanup_start_ns = time.monotonic_ns()
                if _traj_tel is not None and _traj_tel_started and not attempt_completed:
                    _traj_tel.mark_stage(
                        _traj_tel._active_stage or "traj_cleanup_s",
                        end_mono_ns=_cleanup_start_ns,
                        next_stage="traj_cleanup_s",
                    )
                try:
                    if _ledger is not None and active_claim_id is not None:
                        _ledger.finish_trajectory(
                            active_claim_id,
                            _state_worker_id,
                            completed=attempt_completed,
                            design_paths=design_paths,
                            expected_invocation_id=_invocation_id,
                        )
                finally:
                    if (
                        attempt_completed
                        and "_traj_ee_ctrl" in locals()
                        and _traj_ee_ctrl is not None
                        and "_ee_mod_loop" in locals()
                        and _ee_mod_loop is not None
                        and _traj_ee_ctrl.policy.mode == "shadow"
                    ):
                        _shadow_acc_fin = (
                            int(_traj_accepted_mpnn_box[0])
                            if "_traj_accepted_mpnn_box" in locals()
                            else 0
                        )
                        _shadow_gate_fin = (
                            _traj_tel.exit_gate
                            if _traj_tel is not None
                            else locals().get(
                                "_traj_actual_exit_gate",
                                "LOW_CONF" if locals().get("terminated") else "FULL",
                            )
                        )
                        _ee_mod_loop.append_shadow_record(
                            target_settings["design_path"],
                            _traj_ee_ctrl,
                            actual_exit_gate=_shadow_gate_fin,
                            n_accepted=_shadow_acc_fin,
                            best_accepted_iptm=(
                                _traj_best_iptm_box[0]
                                if "_traj_best_iptm_box" in locals()
                                else None
                            ),
                            length=locals().get("length"),
                            seed=locals().get("seed"),
                            invocation_id=_invocation_id,
                        )
                    if _traj_tel is not None:
                        try:
                            if _traj_tel_started:
                                _traj_tel.status = "completed" if attempt_completed else "error"
                                if not attempt_completed:
                                    _traj_tel.exit_gate = "ERROR"
                                _tel.emit(
                                    "trajectory",
                                    flush=True,
                                    **_traj_tel.to_record(trailing_stage="traj_cleanup_s"),
                                )
                            else:
                                _end_ns = time.monotonic_ns()
                                _tel.emit(
                                    "claim_skipped",
                                    flush=True,
                                    attempt_index=_traj_tel.attempt_index,
                                    claim_id=_traj_tel.claim_id,
                                    reason=_traj_skip_reason or ("error" if not attempt_completed else "skipped"),
                                    start_mono_ns=_traj_tel.start_mono_ns,
                                    end_mono_ns=_end_ns,
                                    start_utc_ns=_traj_tel.start_utc_ns,
                                    end_utc_ns=time.time_ns(),
                                    dur_total_s=round(max(0.0, (_end_ns - _traj_tel.start_mono_ns) / 1e9), 6),
                                )
                        except Exception:
                            pass
    if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
        _apply_tmol_drain_result(_tmol_drain_slot.drain())
except BaseException as _loop_exc:
    if isinstance(_loop_exc, KeyboardInterrupt) or (
        isinstance(_loop_exc, SystemExit) and _loop_exc.code == 143
    ):
        _bg_wait_on_close = False
    if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
        if isinstance(_loop_exc, Exception) and _tmol_drain_slot.has_trajectory_finalizer:
            try:
                _apply_tmol_drain_result(_tmol_drain_slot.drain())
            except BaseException:
                _tmol_drain_slot.abort()
        else:
            _tmol_drain_slot.abort()
    if _ledger is not None and not _coordinator_worker:
        _fail_reason = (
            "interrupted"
            if (isinstance(_loop_exc, KeyboardInterrupt) or (isinstance(_loop_exc, SystemExit) and _loop_exc.code == 143))
            else "error"
        )
        try:
            _ledger.mark_failed(
                stop_reason=_fail_reason,
                workers_failed=1,
                design_paths=design_paths,
                expected_invocation_id=_invocation_id,
            )
        except Exception:
            pass
    raise
finally:
    _discard_metal_batched_design_queue()
    _wave_stage_dir_fin = (
        os.path.join(design_paths["Trajectory"], ".metal_wave_stage")
        if isinstance(design_paths, dict) and design_paths.get("Trajectory")
        else None
    )
    if _wave_stage_dir_fin and os.path.isdir(_wave_stage_dir_fin):
        try:
            os.rmdir(_wave_stage_dir_fin)
        except OSError:
            pass
    for _mbd_eng in _metal_batched_design_engines.values():
        try:
            _mbd_eng.clear_cache()
        except Exception:
            pass
    _metal_batched_design_engines.clear()
    _pyro_mod_fin = globals().get("_pyrosetta_async_mod")
    if _pyro_mod_fin is not None and globals().get("_pyrosetta_async_pool") is not None:
        try:
            _pyro_mod_fin.shutdown_pyrosetta_pool(graceful=True)
        except Exception:
            pass
    _bg_still_active = False
    if _bg_compiler is not None:
        try:
            _bg_compiler.close(wait=_bg_wait_on_close, cancel_queued=True)
        except TypeError:
            _bg_compiler.close(wait=_bg_wait_on_close)
        _bg_still_active = bool(
            hasattr(_bg_compiler, "has_active_task") and _bg_compiler.has_active_task()
        )
    if trajectory_runtime is not None:
        trajectory_runtime.invalidate(hard_reset=False)
    # Keep exclusive ownership of validation_runtime while an active background daemon task
    # is still touching it during interrupt/early-exit shutdown.
    if validation_runtime is not None and not _bg_still_active:
        validation_runtime.invalidate(hard_reset=False)

if _ledger is not None and not _coordinator_worker:
    if _ledger.has_pending_mol1_pools(design_paths=design_paths):
        _sp_run_pool_fn = globals().get("_run_mol1_pool_selection_for_owner")
        if callable(_sp_run_pool_fn):
            try:
                _sp_gpu_fn = globals().get("_resolve_mol1_gpu_ids")
                _sp_mol1_gpus = _sp_gpu_fn(globals().get("multi_gpu_config")) if callable(_sp_gpu_fn) else None
                _sp_run_pool_fn(
                    ledger=_ledger,
                    design_paths=design_paths,
                    cf_af3_bin=globals().get("_mol1_cf_bin"),
                    gpu_ids=_sp_mol1_gpus,
                    expected_invocation_id=_invocation_id,
                )
            except (_mol1_mod.Mol1PoolSelectionError, _campaign_state_mod.InventoryValidationError, ValueError) as _sp_pool_err:
                _ledger.mark_failed(
                    stop_reason="mol1_pool_failed",
                    workers_failed=0,
                    design_paths=design_paths,
                    expected_invocation_id=_invocation_id,
                )
                print(f"Error: {_sp_pool_err}", file=sys.stderr)
                sys.exit(1)
    _c_mod_fin = globals().get("_contracts_mod")
    _final_rank_by = (
        _c_mod_fin.resolve_rank_by_column(args.rank_by)
        if _c_mod_fin is not None
        else ("Mol1_Interface_ipTM" if getattr(args, "rank_by", "i_pTM") == "mol1" else f"Average_{args.rank_by}")
    )
    _rc, _ = _ledger.finalize_campaign(
        design_paths=design_paths,
        mpnn_csv=mpnn_csv,
        final_labels=final_labels,
        final_csv=final_csv,
        advanced_settings=advanced_settings,
        target_settings=target_settings,
        design_labels=design_labels,
        rank_by=_final_rank_by,
        stop_reason_kwargs=dict(
            enable_rejection_check=bool(advanced_settings.get("enable_rejection_check", False)),
            start_monitoring=int(advanced_settings.get("start_monitoring", 600)),
            acceptance_rate=float(advanced_settings.get("acceptance_rate", 0.01)),
        ),
        expected_invocation_id=_invocation_id,
        preferred_reason=_driver_stop_reason,
    )
    if _rc != 0:
        sys.exit(_rc)

### Script finished
elapsed_time = time.time() - script_start_time
elapsed_text = f"{'%d hours, %d minutes, %d seconds' % (int(elapsed_time // 3600), int((elapsed_time % 3600) // 60), int(elapsed_time % 60))}"
if _telemetry is not None:
    try:
        _telemetry.emit(
            "worker_exit",
            flush=True,
            attempted_trajectories=int(attempted_trajectories),
            accepted_designs=int(accepted_designs),
            stop_reason=_driver_stop_reason,
            elapsed_s=round(float(elapsed_time), 6),
            mem_final=_telemetry_mod.sample_worker_memory() if _telemetry_mod is not None else None,
        )
    except Exception:
        pass
if _device_sampler is not None:
    try:
        _device_sampler.stop()
    except Exception:
        pass
if _telemetry is not None:
    try:
        _telemetry.close()
    except Exception:
        pass
print("Finished run. Script execution for "+str(attempted_trajectories)+" attempted trajectories took: "+elapsed_text)
