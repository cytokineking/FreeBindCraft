# Portions Copyright (c) 2024 Martin Pacesa (MIT License; see THIRD_PARTY_LICENSES.md).
# Modifications and additions Copyright (c) 2026 Ariax Bio, LLC.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0

####################################
################## General functions
####################################
### Import dependencies
import os
import json
import jax
import shutil
import zipfile
import random
import math
import stat
import tempfile
import pandas as pd
import numpy as np
import time
from .logging_utils import vprint
from .campaign_state import (
    _zip_and_empty_folder,
    count_unique_trajectories,
    finalize_ranked_outputs,
    generate_dataframe_labels,
    generate_directories,
    locked_append_csv_row,
    locked_ensure_csv,
    locked_file,
    locked_init_failure_csv,
    locked_migrate_csv_columns,
    locked_update_failure_csv,
    normalize_max_trajectories,
)

# generate CSV file for tracking designs not passing filters
def generate_filter_pass_csv(failure_csv, filter_json):
    t0 = time.time()
    locked_init_failure_csv(failure_csv, filter_json)
    vprint(f"[GenUtils] Initialized failure CSV in {time.time()-t0:.2f}s")

# update failure rates from trajectories and early predictions
def update_failures(failure_csv, failure_column_or_dict):
    t0 = time.time()
    locked_update_failure_csv(failure_csv, failure_column_or_dict, strip_numeric_prefix=True)
    vprint(f"[GenUtils] Updated failure CSV in {time.time()-t0:.2f}s")

# Check if number of trajectories generated
def check_n_trajectories(design_paths, advanced_settings):
    max_traj = normalize_max_trajectories(advanced_settings.get("max_trajectories", False))
    if max_traj is None:
        return False
    n_trajectories = count_unique_trajectories(design_paths)
    if n_trajectories >= max_traj:
        print(f"Target number of {str(n_trajectories)} trajectories reached, stopping execution...")
        return True
    return False

# Check if we have required number of accepted targets, rank them, and analyse sequence and structure properties
def check_accepted_designs(design_paths, mpnn_csv, final_labels, final_csv, advanced_settings, target_settings, design_labels, rank_by='Average_i_pTM', *, finalize=False, on_before_publish=None, check_cancelled=None, require_all_tables=False):
    """Rank on goal completion or explicit finalization; return whether the goal is met."""
    t0 = time.time()
    _unified = globals().get("finalize_ranked_outputs")
    if _unified is not None:
        result = _unified(
            design_paths,
            mpnn_csv,
            final_labels,
            final_csv,
            advanced_settings,
            target_settings,
            design_labels,
            rank_by=rank_by,
            finalize=finalize,
            archive_fn=zip_and_empty_folder,
            on_before_publish=on_before_publish,
            check_cancelled=check_cancelled,
            require_all_tables=require_all_tables,
        )
        vprint(f"[GenUtils] Finalize check in {time.time()-t0:.2f}s (goal_reached={result['goal_reached']}, ranked={result['ranked_designs']})")
        return bool(result["goal_reached"])

    # Minimal AST-isolated fallback (used only by tests/test_partial_ranking.py,
    # which execs check_accepted_designs without module imports).
    import re as _re
    import tempfile as _tempfile

    accepted_dir, ranked_dir = design_paths["Accepted"], design_paths["Accepted/Ranked"]
    target_count = int(target_settings["number_of_final_designs"])
    pat = _re.compile(r"^(.+)_model(\d+)\.pdb$")
    binder_by_design = {}
    for fname in sorted(os.listdir(accepted_dir)):
        m = pat.fullmatch(fname)
        full_p = os.path.join(accepted_dir, fname)
        if m and not fname.startswith('.') and os.path.isfile(full_p) and os.path.getsize(full_p) > 0:
            binder_by_design.setdefault(m.group(1), (fname, m.group(2)))

    design_df = (
        pd.read_csv(mpnn_csv).sort_values(rank_by, ascending=False)
        if (binder_by_design and os.path.isfile(mpnn_csv) and os.path.getsize(mpnn_csv) > 0)
        else pd.DataFrame(columns=design_labels)
    )
    ranked_rows, staged, matched = [], [], set()
    for _, row in design_df.iterrows():
        dname = str(row['Design']).strip() if pd.notna(row['Design']) else ''
        entry = binder_by_design.get(dname)
        if entry and dname not in matched:
            matched.add(dname)
            rank = len(staged) + 1
            ranked_rows.append({'Rank': rank, **{col: row[col] for col in design_labels}})
            staged.append((os.path.join(accepted_dir, entry[0]), f"{rank}_{dname}_model{entry[1]}.pdb"))

    goal_reached = len(staged) >= target_count
    if not (goal_reached or finalize):
        return False

    staging_dir = _tempfile.mkdtemp(dir=accepted_dir, prefix=".Ranked.staging.")
    try:
        for src_p, ranked_name in staged:
            shutil.copyfile(src_p, os.path.join(staging_dir, ranked_name))
        pd.DataFrame(ranked_rows, columns=final_labels).to_csv(final_csv, index=False)
        if os.path.exists(ranked_dir):
            shutil.rmtree(ranked_dir)
        os.rename(staging_dir, ranked_dir)
    finally:
        if os.path.exists(staging_dir):
            shutil.rmtree(staging_dir, ignore_errors=True)
    if goal_reached and advanced_settings["zip_animations"]:
        zip_and_empty_folder(design_paths["Trajectory/Animation"], '.html')
    if goal_reached and advanced_settings["zip_plots"]:
        zip_and_empty_folder(design_paths["Trajectory/Plots"], '.png')
    return goal_reached

# Load required helicity value
def load_helicity(advanced_settings):
    if advanced_settings["random_helicity"] is True:
        # will sample a random bias towards helicity
        helicity_value = round(np.random.uniform(-3, 1),2)
    elif advanced_settings["weights_helicity"] != 0:
        # using a preset helicity bias
        helicity_value = advanced_settings["weights_helicity"]
    else:
        # no bias towards helicity
        helicity_value = 0
    return helicity_value

# Report JAX-capable devices
def check_jax_gpu():
    devices = jax.devices()

    has_gpu = any(device.platform.lower() in ('gpu', 'metal') for device in devices)

    if not has_gpu:
        raise RuntimeError("No supported JAX GPU device found.")
    else:
        print("Available JAX devices:")
        for i, device in enumerate(devices):
            print(f"{device.device_kind}{i + 1}: {device.platform}")
        enabled_kernels = {}
        if jax.default_backend().lower() == 'metal':
            import importlib.metadata
            from .metal_utils import (
                enable_metal_alignment,
                enable_metal_fast_kernels,
                metal_plugin_capabilities,
            )
            enable_metal_alignment()
            enabled_kernels = enable_metal_fast_kernels() or {}
            try:
                mj_ver = importlib.metadata.version('metaljax')
            except Exception:
                mj_ver = 'unknown'
            caps = metal_plugin_capabilities()
            print(f"Enabled GPU quaternion alignment for JAX Metal (metaljax={mj_ver}, caps=0x{caps:x}, no CPU fallback).")
            if enabled_kernels:
                print(f"Enabled accelerated Metal kernels: {', '.join(sorted(enabled_kernels))}")
        elif jax.default_backend().lower() in ('gpu', 'cuda'):
            from .cuda_utils import cuda_device_info, enable_cuda_fast_kernels
            enabled_kernels = enable_cuda_fast_kernels() or {}
            info = cuda_device_info()
            cc = info.get("compute_capability") or "unknown"
            cueq_ver = info.get("cueq_version") or "none"
            kernel_items = {k: v for k, v in enabled_kernels.items() if k != "xla_cache"}
            xla_cached = bool(enabled_kernels.get("xla_cache"))
            cache_note = " (xla_cache enabled)" if xla_cached else ""
            if kernel_items:
                parts = [
                    f"{k}={v}" if not isinstance(v, bool) else k
                    for k, v in sorted(kernel_items.items())
                ]
                print(
                    f"Enabled accelerated CUDA kernels (cc={cc}, cueq={cueq_ver}): {', '.join(parts)}{cache_note}"
                )
            else:
                print(
                    f"Accelerated CUDA kernels disabled or unavailable (cc={cc}, cueq={cueq_ver}); using stock ColabDesign ops{cache_note}."
                )
        return dict(enabled_kernels)

# check all input files being passed
def perform_input_check(args):
    # Get the directory of the current script
    binder_script_path = os.path.dirname(os.path.abspath(__file__))

    # Ensure settings file is provided
    if not args.settings:
        print("Error: --settings is required.")
        exit()

    # Set default filters.json path if not provided
    if not args.filters:
        args.filters = os.path.join(binder_script_path, 'settings_filters', 'default_filters.json')

    # Set a random advanced json settings file if not provided
    if not args.advanced:
        args.advanced = os.path.join(binder_script_path, 'settings_advanced', 'default_4stage_multimer.json')

    return args.settings, args.filters, args.advanced

# check specific advanced settings
def perform_advanced_settings_check(advanced_settings, bindcraft_folder):
    # set paths to model weights and executables
    if bindcraft_folder == "colab":
        advanced_settings["af_params_dir"] = '/content/bindcraft/params/'
        advanced_settings["dssp_path"] = '/content/bindcraft/functions/dssp'
        advanced_settings["dalphaball_path"] = '/content/bindcraft/functions/DAlphaBall.gcc'
    else:
        # Set paths individually if they are not already set
        if not advanced_settings["af_params_dir"]:
            advanced_settings["af_params_dir"] = bindcraft_folder
        if not advanced_settings["dssp_path"]:
            advanced_settings["dssp_path"] = os.environ.get('DSSP_BIN') or os.path.join(bindcraft_folder, 'functions', 'dssp')
        if not advanced_settings["dalphaball_path"]:
            advanced_settings["dalphaball_path"] = os.environ.get('DALPHABALL_BIN') or os.path.join(bindcraft_folder, 'functions', 'DAlphaBall.gcc')

    # check formatting of omit_AAs setting
        omit_aas = advanced_settings["omit_AAs"]
    if advanced_settings["omit_AAs"] in [None, False, '']:
        advanced_settings["omit_AAs"] = None
    elif isinstance(advanced_settings["omit_AAs"], str):
        advanced_settings["omit_AAs"] = advanced_settings["omit_AAs"].strip()

    # Ensure default toggles for plots/animations if missing (off by default)
    if "save_design_trajectory_plots" not in advanced_settings:
        advanced_settings["save_design_trajectory_plots"] = False
    if "save_design_animations" not in advanced_settings:
        advanced_settings["save_design_animations"] = False

    # Ensure required executables are present and executable (chmod +x if needed)
    _ensure_required_executables(advanced_settings, bindcraft_folder)

    return advanced_settings

def _ensure_required_executables(advanced_settings, bindcraft_folder):
    """
    Ensure bundled helper binaries have the executable bit set.
    We avoid raising if files are missing; callers decide presence.
    """
    try:
        # DSSP (bundled path)
        dssp_path = advanced_settings.get("dssp_path") or os.path.join(bindcraft_folder, 'functions', 'dssp')
        if isinstance(dssp_path, str) and os.path.isfile(dssp_path):
            st = os.stat(dssp_path)
            if not (st.st_mode & stat.S_IXUSR):
                try:
                    os.chmod(dssp_path, st.st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
                except Exception:
                    pass

        # DAlphaBall (only relevant if PyRosetta is used)
        dalphaball_path = advanced_settings.get("dalphaball_path") or os.path.join(bindcraft_folder, 'functions', 'DAlphaBall.gcc')
        if isinstance(dalphaball_path, str) and os.path.isfile(dalphaball_path):
            st = os.stat(dalphaball_path)
            if not (st.st_mode & stat.S_IXUSR):
                try:
                    os.chmod(dalphaball_path, st.st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
                except Exception:
                    pass
    except Exception:
        # Never crash on permission fix attempts
        pass

# Load settings from JSONs
def load_json_settings(settings_json, filters_json, advanced_json):
    # load settings from json files
    with open(settings_json, 'r') as file:
        target_settings = json.load(file)

    with open(advanced_json, 'r') as file:
        advanced_settings = json.load(file)

    with open(filters_json, 'r') as file:
        filters = json.load(file)

    return target_settings, advanced_settings, filters

# AF2 model settings, make sure non-overlapping models with template option are being used for design and re-prediction
def load_af2_models(af_multimer_setting):
    if af_multimer_setting:
        design_models = [0,1,2,3,4]
        prediction_models = [0,1]
        multimer_validation = False
    else:
        design_models = [0,1]
        prediction_models = [0,1,2,3,4]
        multimer_validation = True

    return design_models, prediction_models, multimer_validation

# migrate existing CSV to include new columns (backwards compatibility)
def migrate_csv_columns(csv_path, expected_columns):
    """
    Migrate existing CSV to include new columns added in later versions.
    
    Inserts missing columns at their correct positions with None values
    for existing rows, ensuring backwards compatibility when resuming jobs.
    
    Args:
        csv_path: Path to the CSV file
        expected_columns: List of column names in the expected order
    
    Returns:
        True if migration was performed, False if no migration needed
    """
    if not os.path.exists(csv_path):
        return False
    migrated = locked_migrate_csv_columns(csv_path, expected_columns)
    if migrated:
        print(f"Migrating {os.path.basename(csv_path)} to expected column schema")
    return migrated

# create csv for insertion of data
def create_dataframe(csv_file, columns):
    t0 = time.time()
    if locked_ensure_csv(csv_file, columns):
        vprint(f"[GenUtils] Created CSV {csv_file} in {time.time()-t0:.2f}s")

# insert row of statistics into csv
def insert_data(csv_file, data_array, columns=None):
    t0 = time.time()
    locked_append_csv_row(csv_file, data_array, columns=columns)
    vprint(f"[GenUtils] Appended row to {csv_file} in {time.time()-t0:.2f}s")

# save generated sequence
def save_fasta(design_name, sequence, design_paths):
    fasta_path = os.path.join(design_paths["MPNN/Sequences"], design_name+".fasta")
    with open(fasta_path,"w") as fasta:
        line = f'>{design_name}\n{sequence}'
        fasta.write(line+"\n")

# clean unnecessary rosetta information from PDB
def clean_pdb(pdb_file):
    # Read the pdb file and filter relevant lines
    with open(pdb_file, 'r') as f_in:
        relevant_lines = [
            line for line in f_in
            if line.startswith(('ATOM', 'HETATM', 'MODEL', 'TER', 'END', 'LINK', 'CONECT', 'SSBOND'))
        ]

    # Write the cleaned lines back to the original pdb file
    with open(pdb_file, 'w') as f_out:
        f_out.writelines(relevant_lines)

def zip_and_empty_folder(folder_path, extension):
    _zip_and_empty_folder(folder_path, extension)
    print(f"Files in folder '{folder_path}' have been zipped and removed.")

# calculate averages for statistics
def calculate_averages(statistics, handle_aa=False):
    # Track per-metric sums and counts of valid finite numeric values
    sums = {}
    counts = {}
    # Track amino acid sums and valid model count for InterfaceAAs
    aa_sums = {}
    aa_model_count = 0

    # Iterate over the model numbers
    for model_num in range(1, 6):  # assumes models are numbered 1 through 5
        if model_num in statistics:
            model_stats = statistics[model_num]
            if not isinstance(model_stats, dict):
                continue
            for stat, value in model_stats.items():
                if handle_aa and stat == 'InterfaceAAs':
                    if isinstance(value, dict):
                        aa_model_count += 1
                        for aa, count in value.items():
                            if (
                                isinstance(count, (int, float, np.number))
                                and not isinstance(count, bool)
                            ):
                                fval = float(count)
                                if math.isfinite(fval):
                                    aa_sums[aa] = aa_sums.get(aa, 0.0) + fval
                    continue

                if str(stat).startswith("_"):
                    continue
                sums.setdefault(stat, 0.0)
                counts.setdefault(stat, 0)
                if (
                    value is not None
                    and isinstance(value, (int, float, np.number))
                    and not isinstance(value, bool)
                ):
                    fval = float(value)
                    if math.isfinite(fval):
                        sums[stat] += fval
                        counts[stat] += 1

    averages = {}
    for stat, total in sums.items():
        cnt = counts[stat]
        if cnt == 0:
            averages[stat] = None
        else:
            digits = 4 if stat == 'ipSAE' else 2
            averages[stat] = round(total / cnt, digits)

    # If we're handling aa counts, calculate their averages across valid dict models
    if handle_aa:
        if aa_model_count > 0:
            averages['InterfaceAAs'] = {
                aa: round(total / aa_model_count, 2) for aa, total in aa_sums.items()
            }
        else:
            averages['InterfaceAAs'] = None

    return averages

# filter designs based on feature thresholds
def check_filters(mpnn_data, design_labels, filters):
    # check mpnn_data against labels
    mpnn_dict = {label: value for label, value in zip(design_labels, mpnn_data)}

    unmet_conditions = []

    # check filters against thresholds
    for label, conditions in filters.items():
        # special conditions for interface amino acid counts
        if label == 'Average_InterfaceAAs' or label == '1_InterfaceAAs' or label == '2_InterfaceAAs' or label == '3_InterfaceAAs' or label == '4_InterfaceAAs' or label == '5_InterfaceAAs':
            aa_values = mpnn_dict.get(label)
            if aa_values is None or (isinstance(aa_values, str) and not aa_values.strip()):
                continue
            if not isinstance(aa_values, dict):
                for aa, aa_conditions in conditions.items():
                    if aa_conditions["threshold"] is not None:
                        unmet_conditions.append(f"{label}_{aa}")
                continue
            for aa, aa_conditions in conditions.items():
                threshold = aa_conditions["threshold"]
                if threshold is None:
                    continue
                value = aa_values.get(aa)
                if value is None or (isinstance(value, str) and not value.strip()):
                    continue
                if isinstance(value, (float, np.floating)) and not math.isfinite(float(value)):
                    unmet_conditions.append(f"{label}_{aa}")
                    continue
                if aa_conditions["higher"]:
                    if value < threshold:
                        unmet_conditions.append(f"{label}_{aa}")
                else:
                    if value > threshold:
                        unmet_conditions.append(f"{label}_{aa}")
        else:
            # if no threshold or honest unavailable None/empty string, skip —
            # EXCEPT when an Average_<metric> is None solely because every observed
            # per-model value was non-finite (NaN/Inf), which must fail the filter.
            threshold = conditions["threshold"]
            value = mpnn_dict.get(label)
            if threshold is None:
                continue
            if value is None or (isinstance(value, str) and not value.strip()):
                if label.startswith("Average_"):
                    _metric_suffix = label[len("Average_"):]
                    _saw_nonfinite = any(
                        isinstance(mpnn_dict.get(f"{_m}_{_metric_suffix}"), (float, np.floating))
                        and not math.isfinite(float(mpnn_dict.get(f"{_m}_{_metric_suffix}")))
                        for _m in range(1, 6)
                    )
                    if _saw_nonfinite:
                        unmet_conditions.append(label)
                continue
            if isinstance(value, (float, np.floating)) and not math.isfinite(float(value)):
                unmet_conditions.append(label)
                continue
            if conditions["higher"]:
                if value < threshold:
                    unmet_conditions.append(label)
            else:
                if value > threshold:
                    unmet_conditions.append(label)

    # if all filters are passed then return True
    if len(unmet_conditions) == 0:
        return True
    # if some filters were unmet, print them out
    else:
        return unmet_conditions
