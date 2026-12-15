# Portions Copyright (c) 2024 Martin Pacesa (MIT License; see THIRD_PARTY_LICENSES.md).
# Modifications and additions Copyright (c) 2026 Ariax Bio, LLC.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0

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


_trajectory_scheduler_mod = _load_stdlib_module(
    "_bindcraft_trajectory_scheduler", os.path.join("functions", "trajectory_scheduler.py")
)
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

DEFAULT_TRAJECTORY_ACCEPTED_DESIGNS = _trajectory_scheduler_mod.DEFAULT_TRAJECTORY_ACCEPTED_DESIGNS
DEFAULT_TRAJECTORY_REPEATS = _trajectory_scheduler_mod.DEFAULT_TRAJECTORY_REPEATS
TrajectoryScheduleCheckpoint = _trajectory_scheduler_mod.TrajectoryScheduleCheckpoint
scheduling_identity = _trajectory_scheduler_mod.scheduling_identity
legacy_scheduling_identity = _trajectory_scheduler_mod.legacy_scheduling_identity
legacy_scheduling_identities = _trajectory_scheduler_mod.legacy_scheduling_identities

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
                    choices=['auto', 'backend', 'omm-cuda'],
                    help='Orthogonal relaxation engine (auto, backend, or omm-cuda; default: auto -> active scoring backend; env: BINDCRAFT_RELAX_BACKEND)')
parser.add_argument('--trajectory-relax-backend', type=str, default=None,
                    choices=['backend', 'omm-cuda'],
                    help='Orthogonal pre-MPNN trajectory relaxation engine (backend or omm-cuda; defaults to --relax-backend; env: BINDCRAFT_TRAJECTORY_RELAX_BACKEND)')
parser.add_argument('--early-filter-prune', action='store_true',
                    help='Opt in to mathematically provable early pruning of unreachable multi-model validation averages (env: BINDCRAFT_EARLY_FILTER_PRUNE=1; default off to preserve full CSV rows)')
parser.add_argument('--max-attempts', type=int, default=None,
                    help='Stop after this many new trajectories, including rejected ones')
parser.add_argument('--trajectory-cache', action=argparse.BooleanOptionalAction, default=None,
                    help='Reuse a compiled design runtime within exact-length blocks (default on; --no-trajectory-cache disables)')
parser.add_argument('--attempts-per-length', type=int, default=DEFAULT_TRAJECTORY_REPEATS,
                    help='Maximum trajectory attempts per cached length visit, including the first (default: 5)')
parser.add_argument('--accepted-per-length', type=int, default=DEFAULT_TRAJECTORY_ACCEPTED_DESIGNS,
                    help='Accepted-design target per cached length visit (default: 1; checked after each trajectory)')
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
                    help='Opt-in Mol-1 co-folding validation of accepted designs via native cf-af3 --model=mol1 (defaults --rank-by to mol1)')
parser.add_argument('--mol1-recycles', type=int, default=19,
                    help='Trunk recycles passed to cf-af3 --recycles (N+1 passes; default: 19 = 20 passes)')
parser.add_argument('--mol1-samples', type=int, default=5,
                    help='Diffusion samples per design for Mol-1 validation (default: 5)')
parser.add_argument('--mol1-max-rmsd', type=float, default=2.5,
                    help='Target-aligned binder CA RMSD cutoff in Angstroms for Mol-1 pose agreement (<= 0 disables; default: 2.5)')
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
                    help='Disable accelerated CUDA/Metal AF2 kernels and use stock ColabDesign ops')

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
if args.attempts_per_length < 1:
    parser.error('--attempts-per-length must be positive')
if args.accepted_per_length < 1:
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
if args.mol1_recycles < 0:
    parser.error('--mol1-recycles must be non-negative')
if args.mol1_samples < 1:
    parser.error('--mol1-samples must be positive')
if (
    args.mol1_max_rmsd != args.mol1_max_rmsd
    or args.mol1_max_rmsd in (float('inf'), float('-inf'))
):
    parser.error('--mol1-max-rmsd must be a finite number')
if args.rank_by is None:
    args.rank_by = 'mol1' if args.mol1 else 'i_pTM'
elif args.rank_by == 'mol1':
    args.mol1 = True
if args.seed is not None:
    _requested_seed = args.seed
else:
    _requested_seed = None
if args.no_fast_kernels:
    os.environ['FREEBINDCRAFT_CUDA_FAST_KERNELS'] = '0'
    os.environ['FREEBINDCRAFT_METAL_FAST_KERNELS'] = '0'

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
        print("2. openmm (OpenMM + FASPR + Biopython/FreeSASA/sc-rs)")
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
        print("3. mol1 (Mol-1 co-folding interface ipTM + pose-RMSD gate; fetches target-only ColabFold MSA unless --no-msa)")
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

cache_enabled = args.trajectory_cache
if cache_enabled is None:
    cache_enabled = advanced_settings.get("trajectory_cache", True)
if type(cache_enabled) is not bool:
    parser.error('trajectory_cache must be true or false')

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


def _run_mol1_catchup_for_finalize(
    *,
    design_paths,
    cf_af3_bin=None,
    gpu_ids=None,
    strict=False,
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
            check_cancelled=check_cancelled,
        )
        if res.get("total", 0) > 0:
            print(
                f"Mol-1 catch-up: total={res['total']} attempted={res['attempted']} "
                f"scored={res['scored']} cached={res['cached']} re_gated={res['re_gated']} "
                f"ok={res['ok']} pose_mismatch={res['pose_mismatch']} "
                f"clash={res['clash']} failed={res['failed']}",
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
    if not os.path.isdir(_out_root) or os.path.islink(_out_root):
        print(
            f"Error: --finalize-only requires an existing output directory, not found: {_out_root}",
            file=sys.stderr,
        )
        sys.exit(2)
    try:
        with _campaign_state_mod.CampaignOwnerLock(_out_root):
            design_paths = _campaign_state_mod.generate_directories(_out_root)
            _campaign_state_mod.locked_migrate_csv_columns(trajectory_csv, trajectory_labels)
            _campaign_state_mod.locked_migrate_csv_columns(mpnn_csv, design_labels)
            if _mol1_config.enabled:
                _explicit_rmsd = any(
                    tok == "--mol1-max-rmsd" or tok.startswith("--mol1-max-rmsd=")
                    for tok in sys.argv[1:]
                )
                if _explicit_rmsd:
                    _reg = _mol1_mod.regate_mol1_scores_offline(_out_root, max_rmsd=_mol1_config.max_rmsd)
                    if _reg["total"] > 0:
                        print(
                            f"Mol-1 offline re-gate (max_rmsd={_mol1_config.max_rmsd}): "
                            f"re_gated={_reg['re_gated']} ok={_reg['ok']} "
                            f"pose_mismatch={_reg['pose_mismatch']} clash={_reg['clash']} failed={_reg['failed']}",
                            flush=True,
                        )
                _accepted_map = _campaign_state_mod.valid_accepted_pdb_map(design_paths)
                _scored_map = _campaign_state_mod.load_mol1_scores_by_design(_out_root)
                _missing_mol1 = sum(1 for d in _accepted_map if d not in _scored_map)
                if _missing_mol1 > 0:
                    print(
                        f"Note: {_missing_mol1}/{len(_accepted_map)} accepted design(s) have no Mol-1 scores yet "
                        "(placed in Tier 2). Run `python3 extras/rescore_accepted_with_mol1.py --design-path "
                        f"{_out_root} --settings {settings_path}` to score them.",
                        flush=True,
                    )
            _fin_ledger = _campaign_state_mod.CampaignState(_out_root)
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
        "--attempts-per-length", str(cli_args.attempts_per_length),
        "--accepted-per-length", str(cli_args.accepted_per_length),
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
    if cli_args.max_attempts is not None:
        cmd.extend(["--max-attempts", str(cli_args.max_attempts)])
    if cli_args.trajectory_cache is True:
        cmd.append("--trajectory-cache")
    elif cli_args.trajectory_cache is False:
        cmd.append("--no-trajectory-cache")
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
    if getattr(cli_args, "mol1", False):
        cmd.append("--mol1")
        cmd.extend(["--mol1-recycles", str(cli_args.mol1_recycles)])
        cmd.extend(["--mol1-samples", str(cli_args.mol1_samples)])
        cmd.extend(["--mol1-max-rmsd", str(cli_args.mol1_max_rmsd)])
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
            if not _design_workers_mod._is_metal_gpu_id(_single_worker_gpu):
                os.environ["CUDA_VISIBLE_DEVICES"] = _single_worker_gpu
    if _single_worker_gpu is None:
        _vis_gpus = _design_workers_mod.visible_design_gpus()
        if _vis_gpus:
            _single_worker_gpu = str(_vis_gpus[0])
    _backend_hint = "openmm"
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
    _campaign_ledger.start_invocation(
        invocation_id=invocation_id,
        target_designs=_target_designs,
        max_trajectories=_max_traj_cap,
        max_attempts=args.max_attempts,
        rank_by=rank_by_column,
        workers_planned=1,
        design_paths=design_paths,
    )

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
            _run_mol1_catchup_for_finalize(
                design_paths=design_paths,
                gpu_ids=_fast_mol1_gpus,
                strict=False,
            )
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
    if cache_enabled:
        _coord_rl_mod = None
        try:
            _coord_rl_mod = _load_stdlib_module(
                "_bindcraft_runtime_lifecycle_coord", os.path.join("functions", "runtime_lifecycle.py")
            )
        except Exception:
            _coord_rl_mod = None
        _coord_platform = "metal" if sys.platform == "darwin" else "cuda"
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
    else:
        _cache_slots = 1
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
                trajectory_cache=bool(cache_enabled),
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
            _coord_relax_backend = _coord_relax_mod.resolve_relax_backend(getattr(args, "relax_backend", None))
            _coord_traj_relax_backend = _coord_relax_mod.resolve_trajectory_relax_backend(
                getattr(args, "trajectory_relax_backend", None),
                relax_backend=getattr(args, "relax_backend", None),
            )
            if _coord_relax_backend == "omm-cuda" or _coord_traj_relax_backend == "omm-cuda":
                _coord_relax_mod.require_omm_relax_binary()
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
            if _mol1_config.enabled:
                if check_cancelled is not None and check_cancelled():
                    raise InterruptedError("Finalization cancelled before Mol-1 catch-up")
                _run_mol1_catchup_for_finalize(
                    design_paths=design_paths,
                    cf_af3_bin=_mol1_cf_bin,
                    gpu_ids=_mol1_plan_cuda_gpus,
                    strict=False,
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
        # Pin exact planned CUDA card before JAX import (parent never called cuInit).
        if not _design_workers_mod._is_metal_gpu_id(_single_worker_gpu):
            os.environ["CUDA_VISIBLE_DEVICES"] = _single_worker_gpu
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
            if not _design_workers_mod._is_metal_gpu_id(_single_worker_gpu):
                os.environ["CUDA_VISIBLE_DEVICES"] = _single_worker_gpu
    if _single_worker_gpu is None:
        _vis_gpus = _design_workers_mod.visible_design_gpus()
        if _vis_gpus:
            _single_worker_gpu = str(_vis_gpus[0])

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
                pr.init(f'-ignore_unrecognized_res -ignore_zero_occupancy -mute all -holes:dalphaball {advanced_settings["dalphaball_path"]} -corrections::beta_nov16 true -relax:default_repeats 1')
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

from functions import relax_backends as _relax_backends_mod
from functions import val_scan as _val_scan_mod
try:
    relax_backend = _relax_backends_mod.resolve_relax_backend(getattr(args, "relax_backend", None))
    trajectory_relax_backend = _relax_backends_mod.resolve_trajectory_relax_backend(
        getattr(args, "trajectory_relax_backend", None),
        relax_backend=getattr(args, "relax_backend", None),
    )
    if relax_backend == "omm-cuda" or trajectory_relax_backend == "omm-cuda":
        _omm_relax_bin = _relax_backends_mod.require_omm_relax_binary()
        print(
            f"Running with orthogonal relax_backend={relax_backend}, "
            f"trajectory_relax_backend={trajectory_relax_backend} (omm-relax: {_omm_relax_bin})."
        )
    if getattr(args, "early_filter_prune", False):
        os.environ["BINDCRAFT_EARLY_FILTER_PRUNE"] = "1"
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
        _is_metal_dev = bool(_design_workers_mod._is_metal_gpu_id(str(_tel_device_id)) or sys.platform == "darwin")
        _tel_platform = "metal" if _is_metal_dev else "cuda"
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
            _fk_env = "FREEBINDCRAFT_METAL_FAST_KERNELS" if _is_metal_dev else "FREEBINDCRAFT_CUDA_FAST_KERNELS"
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
                cache_enabled=bool(cache_enabled),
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
                    "active_fast_kernels": _activated_kernels,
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
        if not is_coordinator_worker:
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
        if (
            not is_coordinator_worker
            and threading.current_thread() is threading.main_thread()
            and signal.getsignal(signal.SIGTERM) == signal.SIG_DFL
        ):
            def _handle_standalone_sigterm(signum, _frame):
                # Do NOT acquire recorder locks or close telemetry inside the signal
                # handler: raising SystemExit unwinds active locks and driver finally:
                # blocks so the terminal trajectory event emits before atexit cleanup.
                raise SystemExit(128 + int(signum))
            signal.signal(signal.SIGTERM, _handle_standalone_sigterm)
    except Exception as _tel_err:
        warnings.warn(f"Telemetry initialization failed ({_tel_err}); disabling telemetry.", RuntimeWarning)
        _telemetry = None
        _device_sampler = None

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
_legacy_identity_fn = globals().get("legacy_scheduling_identity")
_legacy_identities_fn = globals().get("legacy_scheduling_identities")
_scheduler_bin_count = (
    _dw_mod.compute_scheduler_bin_count(
        min(target_settings["lengths"]),
        max(target_settings["lengths"]),
        int(target_settings["number_of_final_designs"]),
        _worker_count,
    )
    if (_dw_mod is not None and _worker_count > 1)
    else None
)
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

if cache_enabled and _rl_mod is not None and hasattr(_rl_mod, "resolve_effective_runtime_role_slots"):
    _design_slots, _complex_slots, _binder_slots = _rl_mod.resolve_effective_runtime_role_slots(
        memory_cap=_worker_mem_cap,
        target_len=globals().get("_target_res"),
        length_range=_val_length_range,
        max_total_len=globals().get("_total_res"),
        starting_pdb=target_settings.get("starting_pdb"),
        chain=target_settings.get("chains"),
        backend=globals().get("_backend_hint"),
    )
    _runtime_lru_slots = max(_design_slots, _complex_slots, _binder_slots)
else:
    if cache_enabled and _rl_mod is not None and hasattr(_rl_mod, "recommended_runtime_lru_slots"):
        try:
            _runtime_lru_slots = _rl_mod.recommended_runtime_lru_slots(memory_cap=_worker_mem_cap)
        except TypeError:
            _runtime_lru_slots = _rl_mod.recommended_runtime_lru_slots()
    else:
        _runtime_lru_slots = None

    if _runtime_lru_slots is not None and _rl_mod is not None and hasattr(_rl_mod, "runtime_role_slots"):
        _design_slots, _complex_slots, _binder_slots = _rl_mod.runtime_role_slots(_runtime_lru_slots)
    else:
        _design_slots = _complex_slots = _binder_slots = _runtime_lru_slots

    if (
        cache_enabled
        and _design_slots is not None
        and int(_design_slots) > 1
        and globals().get("_backend_hint") != "metal"
        and globals().get("_total_res")
    ):
        try:
            from functions import contracts as _contracts_res_mod, cuda_utils as _cuda_res_mod

            _eff_vram_res = _cuda_res_mod._effective_gpu_vram_gib()
            _design_slots = _contracts_res_mod.effective_design_lru_slots(
                int(_design_slots),
                effective_vram_gib=float(_eff_vram_res),
                max_total_len=int(globals()["_total_res"]),
                backend=globals().get("_backend_hint") or "cuda",
            )
        except Exception:
            pass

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

def _instantiate_cached_runtime(runtime_cls, lru_slots, **extra_kwargs):
    if lru_slots is not None:
        if extra_kwargs:
            try:
                return runtime_cls(max_cached_lengths=lru_slots, **extra_kwargs)
            except TypeError:
                pass
        try:
            return runtime_cls(max_cached_lengths=lru_slots)
        except TypeError:
            return runtime_cls()
    if extra_kwargs:
        try:
            return runtime_cls(**extra_kwargs)
        except TypeError:
            pass
    return runtime_cls()

trajectory_runtime = (
    _instantiate_cached_runtime(
        TrajectoryDesignRuntime,
        _design_slots,
        length_range=_val_length_range,
    )
    if cache_enabled
    else None
)
validation_runtime = (
    _instantiate_cached_runtime(
        ValidationModelRuntime,
        _complex_slots,
        max_binder_lengths=_binder_slots,
        length_range=_val_length_range,
    )
    if (cache_enabled and "ValidationModelRuntime" in globals())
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
length_scheduler = None
schedule_checkpoint = None
_legacy_schedule_identities = None
if cache_enabled:
    if _worker_count > 1 and _worker_id is not None:
        schedule_identity = scheduling_identity(
            target_settings, advanced_settings, filters,
            worker_id=_worker_id, worker_count=_worker_count,
            bin_count=_scheduler_bin_count,
        )
        if _legacy_identities_fn is not None:
            _legacy_schedule_identities = _legacy_identities_fn(
                target_settings, advanced_settings, filters,
                worker_id=_worker_id, worker_count=_worker_count,
                bin_count=_scheduler_bin_count,
            )
        schedule_path = os.path.join(
            target_settings["design_path"], f'.trajectory-schedule.worker{_worker_id}.json'
        )
    else:
        schedule_identity = scheduling_identity(target_settings, advanced_settings, filters)
        if _legacy_identities_fn is not None:
            _legacy_schedule_identities = _legacy_identities_fn(
                target_settings, advanced_settings, filters
            )
        elif _legacy_identity_fn is not None:
            _legacy_schedule_identities = [_legacy_identity_fn(target_settings, advanced_settings, filters)]
        schedule_path = os.path.join(target_settings["design_path"], '.trajectory-schedule.json')
else:
    schedule_identity = None
    schedule_path = os.path.join(target_settings["design_path"], '.trajectory-schedule.json')

def accepted_output_names():
    return {name for name in os.listdir(design_paths["Accepted"])
            if name.endswith('.pdb') and not name.startswith('.') and '.debug_' not in name}

def _matched_accepted_count():
    if _ledger is not None and _cs_mod is not None:
        return len(_cs_mod.matched_accepted_designs(design_paths, mpnn_csv))
    return len(accepted_output_names())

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

def _can_overlap_cross_trajectory_budget():
    """Check whether campaign limits and resumed monitoring allow starting trajectory N+1 while N drains."""
    _completed_after_pending = _authoritative_completed_trajectories() + 1
    if int(globals().get("_worker_count", 1)) > 1:
        return False
    if (_matched_accepted_count() + 1) >= int(target_settings["number_of_final_designs"]):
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
            # Never overwrite a symlink; if provisional final_design_stats.csv is corrupted,
            # truncated, or missing prior accepted rows, reconstitute it live from authoritative
            # Accepted/ + mpnn_design_stats.csv.
            _mcsv = globals().get("mpnn_csv")
            _dlabels = globals().get("design_labels")
            if (not os.path.islink(final_csv) and _dp and _mcsv and _dlabels and final_labels):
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
_tmol_drain_slot_cls = globals().get("AsyncTmolDrainSlot")
_tmol_drain_slot = _tmol_drain_slot_cls() if callable(_tmol_drain_slot_cls) else None
_cross_traj_enabled_fn = globals().get("async_tmol_cross_traj_enabled")
_predict_sched_len_fn = globals().get("predict_scheduler_next_length_if_invariant")
_tmol_relax_and_score_fn = globals().get("tmol_relax_and_score_subprocess")
_tmol_fused_enabled_fn = globals().get("tmol_fused_relax_score_enabled")
try:
    while True:
        _attempt_start_mono_ns = time.monotonic_ns()
        _attempt_start_utc_ns = time.time_ns()
        _deferred_sched_length = None
        _deferred_sched_rem_designs = None
        _deferred_sched_rem_attempts = None
        if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
            _dr_ok, _dr_res = _tmol_drain_slot.drain_if_ready()
            if _dr_ok:
                if isinstance(_dr_res, dict):
                    accepted_designs += int(_dr_res.get("accepted_delta", 0))
                    if _dr_res.get("trajectory_done"):
                        trajectory_n += 1
        _cross_traj_active_here = bool(
            _tmol_drain_slot is not None and _tmol_drain_slot.has_pending
        )
        if _cross_traj_active_here:
            _can_keep_cross = (
                _can_overlap_cross_trajectory_budget()
                and _check_cross_traj_runtime_ok(globals().get("relax_backend"))
            )
            if _can_keep_cross and cache_enabled:
                if (
                    schedule_checkpoint is not None
                    and length_scheduler is not None
                    and callable(_predict_sched_len_fn)
                ):
                    _rem_d_peek = int(target_settings["number_of_final_designs"]) - _matched_accepted_count()
                    _rem_a_peek = (
                        None if args.max_attempts is None else (int(args.max_attempts) - attempted_trajectories)
                    )
                    _inv_ok, _pred_len = _predict_sched_len_fn(
                        length_scheduler,
                        _rem_d_peek,
                        _rem_a_peek,
                        traj_accepted_so_far=int(_tmol_drain_slot.get_meta("traj_accepted_so_far", 0)),
                    )
                    if _inv_ok and _pred_len is not None:
                        _deferred_sched_length = int(_pred_len)
                    else:
                        _can_keep_cross = False
                else:
                    _can_keep_cross = False
            if not _can_keep_cross:
                _dr_res = _tmol_drain_slot.drain()
                if isinstance(_dr_res, dict):
                    accepted_designs += int(_dr_res.get("accepted_delta", 0))
                    if _dr_res.get("trajectory_done"):
                        trajectory_n += 1
                _cross_traj_active_here = False
                _deferred_sched_length = None
        if not _cross_traj_active_here and schedule_checkpoint is not None and schedule_checkpoint.inflight is not None:
            if not schedule_checkpoint.finish_attempt(accepted_output_names()):
                schedule_checkpoint = length_scheduler = None

        _c_mod_loop = globals().get("_contracts_mod")
        rank_by_column = (
            _c_mod_loop.resolve_rank_by_column(args.rank_by)
            if _c_mod_loop is not None
            else ("Mol1_Interface_ipTM" if getattr(args, "rank_by", "i_pTM") == "mol1" else f"Average_{args.rank_by}")
        )
        active_claim_id = None

        if _ledger is not None:
            if _coordinator_worker and _dw_mod is not None and not _dw_mod.coordinator_pid_alive():
                if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                    _dr_res = _tmol_drain_slot.drain()
                    if isinstance(_dr_res, dict):
                        accepted_designs += int(_dr_res.get("accepted_delta", 0))
                        if _dr_res.get("trajectory_done"):
                            trajectory_n += 1
                if schedule_checkpoint is not None and schedule_checkpoint.inflight is not None:
                    if not schedule_checkpoint.finish_attempt(accepted_output_names()):
                        schedule_checkpoint = length_scheduler = None
                print("Coordinator process is no longer alive; stopping worker cleanly.")
                break
            active_claim_id, _stop_reason, _remaining_inv = _ledger.claim_trajectory(
                _state_worker_id,
                design_paths=design_paths,
                enable_rejection_check=bool(advanced_settings.get("enable_rejection_check", False)),
                start_monitoring=int(advanced_settings.get("start_monitoring", 600)),
                acceptance_rate=float(advanced_settings.get("acceptance_rate", 0.01)),
                expected_invocation_id=_invocation_id,
            )
            if active_claim_id is None:
                if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                    _dr_res = _tmol_drain_slot.drain()
                    if isinstance(_dr_res, dict):
                        accepted_designs += int(_dr_res.get("accepted_delta", 0))
                        if _dr_res.get("trajectory_done"):
                            trajectory_n += 1
                if schedule_checkpoint is not None and schedule_checkpoint.inflight is not None:
                    if not schedule_checkpoint.finish_attempt(accepted_output_names()):
                        schedule_checkpoint = length_scheduler = None
                _driver_stop_reason = _stop_reason
                if _stop_reason == "max_attempts_reached":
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
            # Compatibility path for AST-sliced tests (tests/test_trajectory_driver_state.py).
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
            seed = int(np.random.randint(0, high=999999, size=1, dtype=int)[0])

            if cache_enabled:
                if _deferred_sched_length is not None:
                    length = _deferred_sched_length
                else:
                    accepted_names = accepted_output_names()
                    remaining_designs = int(target_settings["number_of_final_designs"]) - _matched_accepted_count()
                    if remaining_designs <= 0:
                        _traj_skip_reason = "goal_already_reached"
                        continue
                    if _ledger is not None:
                        remaining_attempts = None if args.max_attempts is None else max(1, _remaining_inv + 1)
                    else:
                        remaining_attempts = None if args.max_attempts is None else args.max_attempts - attempted_trajectories
                    if schedule_checkpoint is not None:
                        external_conflict = (
                            bool(schedule_checkpoint.accepted - accepted_names)
                            if _worker_count > 1
                            else (accepted_names != schedule_checkpoint.accepted)
                        )
                        if external_conflict:
                            warnings.warn('Accepted files changed outside the current attempt; starting fresh trajectory scheduling history.', RuntimeWarning)
                            schedule_checkpoint = length_scheduler = None
                    if length_scheduler is None:
                        checkpoint_kwargs = dict(
                            attempts_per_visit=args.attempts_per_length,
                            accepted_per_visit=args.accepted_per_length,
                        )
                        if _worker_count > 1:
                            checkpoint_kwargs.update(
                                shared_output=True,
                                worker_id=_worker_id,
                                worker_count=_worker_count,
                                bin_count=_scheduler_bin_count,
                            )
                        if _legacy_schedule_identities:
                            checkpoint_kwargs["legacy_identities"] = _legacy_schedule_identities
                        schedule_checkpoint = TrajectoryScheduleCheckpoint(
                            schedule_path, schedule_identity,
                            min(target_settings["lengths"]), max(target_settings["lengths"]),
                            remaining_designs, remaining_attempts, accepted_names,
                            **checkpoint_kwargs,
                        )
                        length_scheduler = schedule_checkpoint.scheduler
                        if trajectory_runtime is not None and hasattr(trajectory_runtime, "eviction_candidate"):
                            trajectory_runtime.eviction_candidate = getattr(length_scheduler, "eviction_candidate", None)
                    previous_block = length_scheduler.current
                    length = length_scheduler.next_length(remaining_designs, remaining_attempts)
                    if length_scheduler.current is not previous_block:
                        print(f"Length block: {length} residues; up to {args.attempts_per_length} attempts, "
                              f"targeting {args.accepted_per_length} accepted designs")
            else:
                samples = np.arange(min(target_settings["lengths"]), max(target_settings["lengths"]) + 1)
                length = np.random.choice(samples)

            helicity_value = load_helicity(advanced_settings)

            trajectory_dirs = ["Trajectory", "Trajectory/Relaxed", "Trajectory/LowConfidence", "Trajectory/Clashing"]
            if _ledger is not None:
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
                if length_scheduler is not None and _deferred_sched_length is None:
                    if not schedule_checkpoint.begin_attempt(design_name, accepted_output_names()):
                        warnings.warn('Accepted files changed before the attempt; starting fresh trajectory scheduling history.', RuntimeWarning)
                        schedule_checkpoint = length_scheduler = None
                        _traj_skip_reason = "checkpoint_conflict"
                        continue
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
                    _can_bg_val = (
                        validation_runtime is not None
                        or _rl_mod.resolve_xla_cache_dir() is not None
                    )
                    _bg_inflight = (
                        _bg_compiler.is_inflight(_val_bg_key)
                        if hasattr(_bg_compiler, "is_inflight")
                        else _bg_compiler.is_known(_val_bg_key)
                    )
                    if validation_runtime is not None:
                        # Under --trajectory-cache, still overlap in-memory prep + XLA cache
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
                        _already_warm = (
                            _bg_inflight
                            or _rl_mod.has_disk_cached_shape(_val_bg_key)
                        )
                    if _can_bg_val and not _already_warm:
                        if hasattr(_rl_mod, "preload_validation_af_params"):
                            _rl_mod.preload_validation_af_params(
                                advanced_settings, bool(multimer_validation)
                            )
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
                trajectory = binder_hallucination(design_name, target_settings["starting_pdb"], target_settings["chains"],
                                                    target_settings["target_hotspot_residues"], length, seed, helicity_value,
                                                    design_models, advanced_settings, design_paths, failure_csv, **_bh_kwargs)
                if _traj_tel is not None and hasattr(_traj_tel, "record_design_residency"):
                    _traj_tel.record_design_residency(
                        _seen_design_lengths, adopted=False, cache_enabled=bool(cache_enabled)
                    )
                if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                    # Drain trajectory N's deferred tmol scoring now that trajectory N+1's
                    # AF2 design overlapped it cleanly, before N+1 touches tmol or CSVs.
                    _dr_res = _tmol_drain_slot.drain()
                    if isinstance(_dr_res, dict):
                        accepted_designs += int(_dr_res.get("accepted_delta", 0))
                        if _dr_res.get("trajectory_done"):
                            trajectory_n += 1
                    if _deferred_sched_length is not None and schedule_checkpoint is not None:
                        if schedule_checkpoint.inflight is not None:
                            if not schedule_checkpoint.finish_attempt(accepted_output_names()):
                                schedule_checkpoint = length_scheduler = None
                        if schedule_checkpoint is not None and length_scheduler is not None:
                            _rem_d_now = int(target_settings["number_of_final_designs"]) - _matched_accepted_count()
                            if _ledger is not None:
                                _rem_a_now = None if args.max_attempts is None else max(1, _remaining_inv + 1)
                            else:
                                _rem_a_now = None if args.max_attempts is None else max(1, args.max_attempts - (attempted_trajectories - 1))
                            _prev_blk_now = length_scheduler.current
                            _actual_len_now = length_scheduler.next_length(max(1, _rem_d_now), _rem_a_now)
                            if int(_actual_len_now) != int(_deferred_sched_length):
                                warnings.warn(
                                    f"Deferred scheduler length prediction mismatch ({_deferred_sched_length} vs {_actual_len_now}); resetting trajectory scheduling history.",
                                    RuntimeWarning,
                                )
                                schedule_checkpoint = length_scheduler = None
                            else:
                                if length_scheduler.current is not _prev_blk_now:
                                    print(f"Length block: {_actual_len_now} residues; up to {args.attempts_per_length} attempts, "
                                          f"targeting {args.accepted_per_length} accepted designs")
                                if not schedule_checkpoint.begin_attempt(design_name, accepted_output_names()):
                                    warnings.warn('Accepted files changed before the attempt; starting fresh trajectory scheduling history.', RuntimeWarning)
                                    schedule_checkpoint = length_scheduler = None
                        _deferred_sched_length = None
                trajectory_metrics = copy_dict(trajectory._tmp["best"]["aux"]["log"]) # contains plddt, ptm, i_ptm, pae, i_pae, ipSAE
                if trajectory_metrics.get("ipSAE") is None and trajectory.aux.get("log", {}).get("ipSAE") is not None:
                    trajectory_metrics["ipSAE"] = trajectory.aux["log"]["ipSAE"]
                trajectory_pdb = os.path.join(design_paths["Trajectory"], design_name + ".pdb")

                # round the metrics to two decimal places (preserve 4 decimals for ipSAE)
                trajectory_metrics = {k: (round(v, 4) if k == 'ipSAE' else round(v, 2)) if isinstance(v, float) else v for k, v in trajectory_metrics.items()}

                # time trajectory
                trajectory_time = time.time() - trajectory_start_time
                trajectory_time_text = f"{'%d hours, %d minutes, %d seconds' % (int(trajectory_time // 3600), int((trajectory_time % 3600) // 60), int(trajectory_time % 60))}"
                print("Starting trajectory took: "+trajectory_time_text)
                print("")

                # Proceed if there is no trajectory termination signal
                terminated = trajectory.aux["log"]["terminate"]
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
                        if _traj_tel is not None:
                            _traj_tel.exit_gate = "NO_INTERFACE"
                        attempt_completed = True
                        continue
                    
                    if advanced_settings["enable_mpnn"]:
                        # initialise MPNN counters
                        mpnn_n = 1
                        accepted_mpnn = 0
                        design_start_time = time.time()

                        ### MPNN redesign of starting binder
                        mpnn_trajectories = mpnn_gen_sequence(trajectory_pdb, binder_chain, trajectory_interface_residues, advanced_settings,
                                                              clear_gpu_memory=False)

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
                            _prev_val_complex_sig = getattr(validation_runtime, "complex_signature", None) if validation_runtime is not None else None
                            if validation_runtime is not None:
                                gc.collect()
                                complex_prediction_model = validation_runtime.get_complex_model(
                                    target_settings["starting_pdb"],
                                    target_settings["chains"],
                                    trajectory_pdb,
                                    length,
                                    prediction_settings,
                                    multimer_validation,
                                )
                            else:
                                # Release transient buffers from trajectory/MPNN without evicting
                                # shared AF2/MPNN/optimizer caches or wiping JAX executables.
                                if _rl_mod is not None:
                                    _rl_mod.release_transient_buffers()
                                else:
                                    gc.collect()
                                # compile complex prediction model
                                complex_prediction_model = mk_afdesign_model(protocol="binder", num_recycles=prediction_settings["num_recycles_validation"], data_dir=advanced_settings["af_params_dir"],
                                                                            use_multimer=multimer_validation, use_initial_guess=advanced_settings["predict_initial_guess"], use_initial_atom_pos=advanced_settings["predict_bigbang"])
                                _uncached_prep_ctx = (
                                    _rl_mod.isolated_model_prep_rng(complex_prediction_model)
                                    if (_rl_mod is not None and hasattr(_rl_mod, "isolated_model_prep_rng"))
                                    else _NoopCtx()
                                )
                                with _uncached_prep_ctx:
                                    if advanced_settings["predict_initial_guess"] or advanced_settings["predict_bigbang"]:
                                        complex_prediction_model.prep_inputs(pdb_filename=trajectory_pdb, chain='A', binder_chain='B', binder_len=length, use_binder_template=True, rm_target_seq=advanced_settings["rm_template_seq_predict"],
                                                                            rm_target_sc=advanced_settings["rm_template_sc_predict"], rm_template_ic=True, validation_only=True)
                                    else:
                                        complex_prediction_model.prep_inputs(pdb_filename=target_settings["starting_pdb"], chain=target_settings["chains"], binder_len=length, rm_target_seq=advanced_settings["rm_template_seq_predict"],
                                                                            rm_target_sc=advanced_settings["rm_template_sc_predict"], validation_only=True)
                                if _vs_mod is not None and hasattr(_vs_mod, "configure_validation_scan"):
                                    _vs_mod.configure_validation_scan(complex_prediction_model, prediction_settings)
                                if _rl_mod is not None and hasattr(_rl_mod, "wrap_model_first_compile_lock"):
                                    _uncached_complex_shape = _rl_mod.build_val_complex_shape_key(
                                        target_settings["starting_pdb"],
                                        target_settings["chains"],
                                        int(length),
                                        prediction_settings,
                                        bool(multimer_validation),
                                    )
                                    _rl_mod.wrap_model_first_compile_lock(
                                        complex_prediction_model, role="fn", shape_key=_uncached_complex_shape
                                    )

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
                            _traj_accepted_mpnn_box = [accepted_mpnn]

                            # Reserve each candidate right before evaluation and release after the CSV row is written.
                            for _mpnn_idx, mpnn_sequence in enumerate(mpnn_sequences):
                                if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                    _dr_ok, _dr_res = _tmol_drain_slot.drain_if_ready(run_traj_finalizer=False)
                                    if _dr_ok and isinstance(_dr_res, dict):
                                        _d_acc = int(_dr_res.get("accepted_delta", 0))
                                        accepted_mpnn += _d_acc
                                        _traj_accepted_mpnn_box[0] = accepted_mpnn
                                        accepted_designs += _d_acc
                                        if (accepted_mpnn >= advanced_settings["max_mpnn_sequences"] or
                                                _matched_accepted_count() >= int(target_settings["number_of_final_designs"])):
                                            break
                                _seq_reserved = False
                                if _cs_mod is not None:
                                    if not _cs_mod.locked_reserve_mpnn_sequence(
                                        target_settings["design_path"],
                                        mpnn_csv,
                                        mpnn_sequence['seq'],
                                        invocation_id=_invocation_id,
                                        claim_id=active_claim_id,
                                        rejected_csv=rejected_mpnn_full_stats_csv,
                                    ):
                                        continue
                                    _seq_reserved = True

                                _async_tmol_scope = None
                                _scope_adopted = False
                                try:
                                    mpnn_time = time.time()
                                    mpnn_design_name = design_name + "_mpnn" + str(mpnn_n)
                                    mpnn_score = round(mpnn_sequence['score'], 2)
                                    mpnn_seqid = round(mpnn_sequence['seqid'], 2)

                                    if advanced_settings["save_mpnn_fasta"] is True:
                                        save_fasta(mpnn_design_name, mpnn_sequence['seq'], design_paths)

                                    # Remove stale partial PDBs left on disk by a prior crashed attempt for this
                                    # uncommitted candidate so complex/monomer prediction populates fresh stats.
                                    # Only ignore FileNotFoundError; propagate permission/IO errors so a stale PDB
                                    # can never be silently paired with a new sequence.
                                    for model_num in prediction_models:
                                        for stale_dir_key in ("MPNN", "MPNN/Relaxed", "MPNN/Binder"):
                                            stale_dir = design_paths.get(stale_dir_key)
                                            if stale_dir:
                                                stale_pdb = os.path.join(stale_dir, f"{mpnn_design_name}_model{model_num+1}.pdb")
                                                try:
                                                    os.remove(stale_pdb)
                                                except FileNotFoundError:
                                                    pass
                                    
                                    ### Predict mpnn redesigned binder complex using masked templates
                                    if _traj_tel is not None:
                                        _traj_tel.counts["n_mpnn_attempted"] += 1
                                    _mpnn_relax_backend = globals().get("relax_backend")
                                    _pbc_kwargs = {"seed": int(seed), "use_pyrosetta": use_pyrosetta, "backend": scoring_backend}
                                    if _mpnn_relax_backend is not None:
                                        _pbc_kwargs["relax_backend"] = _mpnn_relax_backend
                                    if _traj_tel is not None:
                                        _pbc_kwargs["telemetry"] = _traj_tel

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
                                    _use_async_tmol = (
                                        scoring_backend == "tmol"
                                        and callable(_async_scope_fn)
                                        and _async_tmol_ok
                                    )
                                    _async_tmol_scope = (
                                        _async_scope_fn(
                                            enabled=True,
                                            score_after_relax=(
                                                {"binder_chain": binder_chain}
                                                if _use_tmol_batch_score
                                                else None
                                            ),
                                        )
                                        if _use_async_tmol
                                        else None
                                    )

                                    if _async_tmol_scope is not None:
                                        with _async_tmol_scope:
                                            mpnn_complex_statistics, pass_af2_filters, early_filter_details = predict_binder_complex(
                                                complex_prediction_model,
                                                mpnn_sequence['seq'], mpnn_design_name,
                                                target_settings["starting_pdb"], target_settings["chains"],
                                                length, trajectory_pdb, prediction_models, prediction_settings,
                                                filters, design_paths, failure_csv, **_pbc_kwargs
                                            )
                                    else:
                                        mpnn_complex_statistics, pass_af2_filters, early_filter_details = predict_binder_complex(
                                            complex_prediction_model,
                                            mpnn_sequence['seq'], mpnn_design_name,
                                            target_settings["starting_pdb"], target_settings["chains"],
                                            length, trajectory_pdb, prediction_models, prediction_settings,
                                            filters, design_paths, failure_csv, **_pbc_kwargs
                                        )

                                    if not pass_af2_filters:
                                        if _async_tmol_scope is not None:
                                            _async_tmol_scope.cleanup()
                                            _scope_adopted = True
                                        print(f"Base AF2 filters not passed for {mpnn_design_name}, skipping full interface scoring.")
                                        failed_base = set()
                                        for key in (early_filter_details or {}).keys():
                                            if key.startswith("Average_") and len(key) > len("Average_"):
                                                failed_base.add(key[len("Average_"):])
                                            else:
                                                parts = key.split('_')
                                                failed_base.add('_'.join(parts[1:]) if (len(parts) > 1 and parts[0].isdigit()) else key)
                                        if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                            _dr_ok, _dr_res = _tmol_drain_slot.drain_if_ready(run_traj_finalizer=False)
                                            if _dr_ok and isinstance(_dr_res, dict):
                                                _d_acc = int(_dr_res.get("accepted_delta", 0))
                                                accepted_mpnn += _d_acc
                                                _traj_accepted_mpnn_box[0] = accepted_mpnn
                                                accepted_designs += _d_acc
                                        if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                            _defer_rej_owns_res = bool(_seq_reserved and _cs_mod is not None)
                                            _rej_res_released = [False]

                                            def _release_deferred_rej_res(
                                                _owns=_defer_rej_owns_res,
                                                _rel=_rej_res_released,
                                                _s=mpnn_sequence['seq'],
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
                                                _s=mpnn_sequence['seq'],
                                                _f=set(failed_base),
                                                _rel_fn=_release_deferred_rej_res,
                                            ):
                                                try:
                                                    _log_rejected_mpnn(_n, _s, _f)
                                                finally:
                                                    _rel_fn()

                                            _tmol_drain_slot.append_deferred_reject(
                                                _flush_deferred_rej_and_release,
                                                abort_callback=_release_deferred_rej_res,
                                            )
                                            _seq_reserved = False
                                        else:
                                            _log_rejected_mpnn(mpnn_design_name, mpnn_sequence['seq'], failed_base)
                                        if _traj_tel is not None:
                                            _traj_tel.counts["n_mpnn_rejected"] += 1
                                        mpnn_n += 1
                                        if (accepted_mpnn >= advanced_settings["max_mpnn_sequences"] or
                                                _matched_accepted_count() >= int(target_settings["number_of_final_designs"])):
                                            break
                                        continue

                                    # When tmol relax (+ optional batched score) was dispatched asynchronously,
                                    # overlap the independent predict_binder_alone pass (phase 0) before joining
                                    # tmol and finalizing complex statistics (phase 1). Otherwise preserve exact
                                    # legacy sequential order (phase 1 then phase 0) for pyrosetta/openmm/sync mode.
                                    _async_tmol_job = _async_tmol_scope.job if _async_tmol_scope is not None else None
                                    _deferred_this_candidate = False
                                    _precomputed_unrelaxed = {}
                                    _pre_elapsed_s = 0.0

                                    def _run_phase0_binder_alone(_bpm):
                                        ### Predict binder alone in single sequence mode (lazy model instantiation)
                                        if _bpm is None:
                                            _t_mono_prep = time.monotonic() if _traj_tel is not None else 0.0
                                            if validation_runtime is not None:
                                                _bpm = validation_runtime.get_binder_model(
                                                    length,
                                                    prediction_settings,
                                                    multimer_validation,
                                                )
                                            else:
                                                _bpm = mk_afdesign_model(protocol="hallucination", use_templates=False, initial_guess=False,
                                                                                            use_initial_atom_pos=False, num_recycles=prediction_settings["num_recycles_validation"],
                                                                                            data_dir=advanced_settings["af_params_dir"], use_multimer=multimer_validation)
                                                _uncached_mono_ctx = (
                                                    _rl_mod.isolated_model_prep_rng(_bpm)
                                                    if (_rl_mod is not None and hasattr(_rl_mod, "isolated_model_prep_rng"))
                                                    else _NoopCtx()
                                                )
                                                with _uncached_mono_ctx:
                                                    _bpm.prep_inputs(length=length, validation_only=True)
                                                if _vs_mod is not None and hasattr(_vs_mod, "configure_validation_scan"):
                                                    _vs_mod.configure_validation_scan(_bpm, prediction_settings)
                                                if _rl_mod is not None and hasattr(_rl_mod, "wrap_model_first_compile_lock"):
                                                    _uncached_binder_shape = _rl_mod.build_val_binder_shape_key(
                                                        int(length),
                                                        prediction_settings,
                                                        bool(multimer_validation),
                                                    )
                                                    _rl_mod.wrap_model_first_compile_lock(
                                                        _bpm, role="fn", shape_key=_uncached_binder_shape
                                                    )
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
                                        _pba_kwargs = {"seed": int(seed), "use_pyrosetta": use_pyrosetta, "backend": scoring_backend, "filters": filters}
                                        if _traj_tel is not None:
                                            _pba_kwargs["telemetry"] = _traj_tel
                                        _b_stats = predict_binder_alone(_bpm, mpnn_sequence['seq'], mpnn_design_name, length,
                                                                        trajectory_pdb, binder_chain, prediction_models, prediction_settings, design_paths,
                                                                        **_pba_kwargs)

                                        # extract RMSDs of binder to the original trajectory
                                        _t_mono_rmsd = time.monotonic() if _traj_tel is not None else 0.0
                                        for model_num in prediction_models:
                                            mpnn_binder_pdb = os.path.join(design_paths["MPNN/Binder"], f"{mpnn_design_name}_model{model_num+1}.pdb")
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
                                        return _bpm, _b_stats, _b_avgs

                                    def _make_candidate_finalizer(
                                        *,
                                        _c_scope,
                                        _c_job,
                                        _c_name,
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
                                    ):
                                        _res_released = [False]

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
                                                _c_async_scores = None
                                                if _c_job is not None:
                                                    _c_async_res = _c_job.result()
                                                    _c_async_scores = _c_async_res.get("score_results") if isinstance(_c_async_res, dict) else None
                                                    if _c_tel is not None:
                                                        _c_tel.add_sub("mpnn_tmol_async_wait_s", _c_job.wait_seconds)
                                                        _add_aw = getattr(_c_tel, "add_async_work", None)
                                                        if callable(_add_aw):
                                                            _add_aw("tmol_relax_bg_s", _c_job.relax_seconds)
                                                            _add_aw("tmol_score_bg_s", _c_job.score_seconds)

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

                                                _math_mod = globals().get("math") or __import__("math")
                                                plddt_by_model = {}
                                                for model in model_numbers:
                                                    raw_plddt = _c_complex_stats.get(model, {}).get('pLDDT')
                                                    if raw_plddt is None or isinstance(raw_plddt, bool):
                                                        continue
                                                    try:
                                                        val_plddt = float(raw_plddt)
                                                    except (TypeError, ValueError):
                                                        continue
                                                    if _math_mod.isfinite(val_plddt):
                                                        plddt_by_model[model] = val_plddt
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

                                                insert_data(mpnn_csv, mpnn_data, design_labels or None)

                                                filter_conditions = check_filters(mpnn_data, design_labels, filters)
                                                if filter_conditions == True:
                                                    print(_c_name+" passed all filters")
                                                    _accepted_pdb_path = _copy_output_file(best_model_pdb, design_paths["Accepted"])
                                                    if _cs_mod is not None and not _cs_mod.is_valid_accepted_pdb_path(_accepted_pdb_path):
                                                        raise OSError(
                                                            f"Accepted PDB copy produced invalid or empty file: {_accepted_pdb_path}"
                                                        )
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
                                                gc.collect()
                                                return {"accepted_delta": _accepted_delta}
                                            finally:
                                                _release_res()

                                        return _finalize_score_and_commit, _commit_csv_and_filters, _release_res

                                    _b_stats_box = [None]
                                    _b_avgs_box = [None]
                                    if _async_tmol_job is not None:
                                        try:
                                            binder_prediction_model, _b_stats_val, _b_avgs_val = _run_phase0_binder_alone(binder_prediction_model)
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
                                                            _st_pre = _bio_mod.PDBParser(QUIET=True).get_structure("protein", mpnn_design_pdb)
                                                            _bio_mod.safe_dssp_calculation(
                                                                _st_pre[0],
                                                                mpnn_design_pdb,
                                                                _dssp_path_pre,
                                                                max_retries=1,
                                                                cache_failure=False,
                                                            )
                                                        except Exception:
                                                            pass
                                            _pre_elapsed_s = (time.monotonic() - _t_pre) if _traj_tel is not None else 0.0
                                        except BaseException:
                                            if _async_tmol_scope is not None:
                                                _async_tmol_scope.cleanup()
                                            raise

                                        # Drain any previously deferred intra-trajectory candidate BEFORE
                                        # committing or deferring this candidate so strict FIFO order holds.
                                        if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                            _dr_res = _tmol_drain_slot.drain(run_traj_finalizer=False)
                                            if isinstance(_dr_res, dict):
                                                _d_acc = int(_dr_res.get("accepted_delta", 0))
                                                accepted_mpnn += _d_acc
                                                _traj_accepted_mpnn_box[0] = accepted_mpnn
                                                accepted_designs += _d_acc

                                        _cross_traj_pipe_ok = False
                                        if _tmol_drain_slot is not None and callable(_cross_traj_enabled_fn):
                                            try:
                                                _cross_traj_pipe_ok = bool(_cross_traj_enabled_fn(relax_backend=_mpnn_relax_backend))
                                            except TypeError:
                                                _cross_traj_pipe_ok = bool(_cross_traj_enabled_fn())
                                        _has_more_mpnn = (_mpnn_idx + 1) < len(mpnn_sequences)
                                        _can_defer_intra = (
                                            _has_more_mpnn
                                            and int(globals().get("_worker_count", 1)) <= 1
                                            and (accepted_mpnn + 1) < int(advanced_settings["max_mpnn_sequences"])
                                            and (_matched_accepted_count() + 1) < int(target_settings["number_of_final_designs"])
                                        )
                                        _can_defer_cross = (
                                            (not _has_more_mpnn)
                                            and _can_overlap_cross_trajectory_budget()
                                        )
                                        if _can_defer_cross and cache_enabled:
                                            if (
                                                schedule_checkpoint is not None
                                                and length_scheduler is not None
                                                and callable(_predict_sched_len_fn)
                                            ):
                                                _rem_d_c = int(target_settings["number_of_final_designs"]) - _matched_accepted_count()
                                                _rem_a_c = (
                                                    None if args.max_attempts is None else (int(args.max_attempts) - attempted_trajectories)
                                                )
                                                _inv_c, _ = _predict_sched_len_fn(
                                                    length_scheduler,
                                                    _rem_d_c,
                                                    _rem_a_c,
                                                    traj_accepted_so_far=accepted_mpnn,
                                                )
                                                if not _inv_c:
                                                    _can_defer_cross = False
                                            else:
                                                _can_defer_cross = False

                                        _should_defer_now = (
                                            _tmol_drain_slot is not None
                                            and _cross_traj_pipe_ok
                                            and (not _async_tmol_job.done)
                                            and (_can_defer_intra or _can_defer_cross)
                                        )
                                        _fin_fn, _commit_fn, _abort_fn = _make_candidate_finalizer(
                                            _c_scope=_async_tmol_scope,
                                            _c_job=_async_tmol_job,
                                            _c_name=mpnn_design_name,
                                            _c_seq=mpnn_sequence['seq'],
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
                                        )
                                        if _should_defer_now:
                                            _tmol_drain_slot.defer(
                                                _async_tmol_job,
                                                _async_tmol_scope,
                                                _fin_fn,
                                                abort_fn=_abort_fn,
                                                meta={"traj_accepted_so_far": accepted_mpnn},
                                            )
                                            _scope_adopted = True
                                            _seq_reserved = False
                                            _deferred_this_candidate = True
                                            mpnn_n += 1
                                            continue
                                        _cand_res = _fin_fn()
                                        _scope_adopted = True
                                        _d_acc = int(_cand_res.get("accepted_delta", 0)) if isinstance(_cand_res, dict) else 0
                                        accepted_mpnn = _traj_accepted_mpnn_box[0]
                                        accepted_designs += _d_acc
                                    else:
                                        if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
                                            _dr_res = _tmol_drain_slot.drain(run_traj_finalizer=False)
                                            if isinstance(_dr_res, dict):
                                                _d_acc = int(_dr_res.get("accepted_delta", 0))
                                                accepted_mpnn += _d_acc
                                                _traj_accepted_mpnn_box[0] = accepted_mpnn
                                                accepted_designs += _d_acc
                                        if not _staging_pruned_this_traj and _rl_mod is not None:
                                            _rl_mod.clear_jax_staging_caches(
                                                protected_runtimes=(validation_runtime,) if validation_runtime is not None else (),
                                            )
                                            _staging_pruned_this_traj = True
                                        _fin_fn, _commit_fn, _abort_fn = _make_candidate_finalizer(
                                            _c_scope=_async_tmol_scope,
                                            _c_job=None,
                                            _c_name=mpnn_design_name,
                                            _c_seq=mpnn_sequence['seq'],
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
                                        )
                                        _phase1_res = _fin_fn()
                                        binder_prediction_model, _b_stats_val, _b_avgs_val = _run_phase0_binder_alone(binder_prediction_model)
                                        _b_stats_box[0] = _b_stats_val
                                        _b_avgs_box[0] = _b_avgs_val
                                        _cand_res = _commit_fn(
                                            _phase1_res["mpnn_complex_averages"],
                                            _phase1_res["mpnn_interface_residues_by_model"],
                                        )
                                        _d_acc = int(_cand_res.get("accepted_delta", 0)) if isinstance(_cand_res, dict) else 0
                                        accepted_mpnn = _traj_accepted_mpnn_box[0]
                                        accepted_designs += _d_acc

                                    mpnn_n += 1

                                    if (accepted_mpnn >= advanced_settings["max_mpnn_sequences"] or
                                            _matched_accepted_count() >= int(target_settings["number_of_final_designs"])):
                                        break
                                finally:
                                    if _async_tmol_scope is not None and not _scope_adopted:
                                        try:
                                            _async_tmol_scope.cleanup(abort=(sys.exc_info()[0] is not None))
                                        except Exception:
                                            pass
                                    if _seq_reserved and _cs_mod is not None:
                                        _cs_mod.locked_release_mpnn_sequence(
                                            target_settings["design_path"],
                                            mpnn_sequence['seq'],
                                            invocation_id=_invocation_id,
                                            claim_id=active_claim_id,
                                        )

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
                                _handoff_relax_backend = globals().get("relax_backend")
                                _can_handoff_cross = (
                                    not _tmol_drain_slot.is_ready()
                                    and _can_overlap_cross_trajectory_budget()
                                    and _check_cross_traj_runtime_ok(_handoff_relax_backend)
                                )
                                if _can_handoff_cross and cache_enabled:
                                    if (
                                        schedule_checkpoint is not None
                                        and length_scheduler is not None
                                        and callable(_predict_sched_len_fn)
                                    ):
                                        _rem_d_h = int(target_settings["number_of_final_designs"]) - _matched_accepted_count()
                                        _rem_a_h = (
                                            None if args.max_attempts is None else (int(args.max_attempts) - attempted_trajectories)
                                        )
                                        _inv_h, _ = _predict_sched_len_fn(
                                            length_scheduler,
                                            _rem_d_h,
                                            _rem_a_h,
                                            traj_accepted_so_far=_traj_accepted_mpnn_box[0],
                                        )
                                        if not _inv_h:
                                            _can_handoff_cross = False
                                    else:
                                        _can_handoff_cross = False
                                if _can_handoff_cross:
                                    _traj_fg_end_ns = time.monotonic_ns()
                                    _def_traj_pdb = trajectory_pdb
                                    _def_design_name = design_name
                                    _def_design_start = design_start_time
                                    _def_claim_id = active_claim_id
                                    _def_traj_tel = _traj_tel
                                    _def_traj_tel_started = _traj_tel_started
                                    _def_acc_box = _traj_accepted_mpnn_box
                                    _def_traj_n_next = trajectory_n + 1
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
                                        _end_ns=_traj_fg_end_ns,
                                        _tn_next=_def_traj_n_next,
                                        _tel_done=_def_tel_emitted,
                                        _led_done=_def_ledger_done,
                                    ):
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
                                        meta_updates={"traj_accepted_so_far": _traj_accepted_mpnn_box[0]},
                                    )
                                    _traj_deferred = True
                                else:
                                    _dr_res = _tmol_drain_slot.drain(run_traj_finalizer=False)
                                    if isinstance(_dr_res, dict):
                                        _d_acc = int(_dr_res.get("accepted_delta", 0))
                                        accepted_mpnn = _traj_accepted_mpnn_box[0]
                                        accepted_designs += _d_acc

                            if not _traj_deferred:
                                if accepted_mpnn >= 1:
                                    print("Found "+str(accepted_mpnn)+" MPNN designs passing filters")
                                    print("")
                                else:
                                    print("No accepted MPNN designs found for this trajectory.")
                                    print("")

                        else:
                            if _bg_compiler is not None and _val_bg_key is not None:
                                _bg_compiler.cancel_pending(_val_bg_key)
                            print('Duplicate MPNN designs sampled with different trajectory, skipping current trajectory optimisation')
                            print("")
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
        _dr_res = _tmol_drain_slot.drain()
        if isinstance(_dr_res, dict):
            accepted_designs += int(_dr_res.get("accepted_delta", 0))
            if _dr_res.get("trajectory_done"):
                trajectory_n += 1
    if schedule_checkpoint is not None and schedule_checkpoint.inflight is not None:
        if not schedule_checkpoint.finish_attempt(accepted_output_names()):
            schedule_checkpoint = length_scheduler = None
except BaseException as _loop_exc:
    if _tmol_drain_slot is not None and _tmol_drain_slot.has_pending:
        if isinstance(_loop_exc, Exception) and _tmol_drain_slot.has_trajectory_finalizer:
            try:
                _dr_res = _tmol_drain_slot.drain()
                if isinstance(_dr_res, dict):
                    accepted_designs += int(_dr_res.get("accepted_delta", 0))
                    if _dr_res.get("trajectory_done"):
                        trajectory_n += 1
                if schedule_checkpoint is not None and schedule_checkpoint.inflight is not None:
                    schedule_checkpoint.finish_attempt(accepted_output_names())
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
    _bg_still_active = False
    if _bg_compiler is not None:
        _bg_compiler.close(wait=False)
        _bg_still_active = bool(
            hasattr(_bg_compiler, "has_active_task") and _bg_compiler.has_active_task()
        )
    if trajectory_runtime is not None and trajectory_runtime.model is not None:
        try:
            trajectory_runtime.invalidate(hard_reset=False)
        except TypeError:
            trajectory_runtime.invalidate()
    # Keep exclusive ownership of validation_runtime while an active background daemon task
    # is still touching it during interrupt/early-exit shutdown.
    if validation_runtime is not None and not _bg_still_active:
        try:
            validation_runtime.invalidate(hard_reset=False)
        except TypeError:
            validation_runtime.invalidate()

if schedule_checkpoint is not None and schedule_checkpoint.inflight is not None:
    schedule_checkpoint.finish_attempt(accepted_output_names())

if _ledger is not None and not _coordinator_worker:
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
