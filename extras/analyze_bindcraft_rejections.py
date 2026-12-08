import os
import sys
import argparse
import json
import ast
import math
from typing import Dict, Any, List, Tuple, Set, Optional

import pandas as pd
import numpy as np

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from bindcraft_stdlib import load_contracts

_contracts = load_contracts()
FilterSpec = _contracts.FilterSpec
key_prefix_and_base = _contracts.key_prefix_and_base
extract_active_filters = _contracts.extract_active_filters
resolve_filter_json_path = _contracts.resolve_filter_json_path
classify_filter_value = _contracts.classify_filter_value
filter_value_fails = _contracts.filter_value_fails


PYROSETTA_BASE_KEYS: Set[str] = {
    "Surface_Hydrophobicity",
    "ShapeComplementarity",
    "dG",
    "n_InterfaceHbonds",
    "n_InterfaceUnsatHbonds",
    "Binder_Energy_Score",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Analyze BindCraft MPNN rejections and PyRosetta impact")
    parser.add_argument("--input-dir", required=True, type=str, help="Directory containing one or more BindCraft run folders")
    parser.add_argument("--filter-mode", required=True, type=str, choices=["default", "relaxed", "design", "custom"], help="Which filters to apply")
    parser.add_argument("--filters-path", required=False, type=str, default=None, help="Path to filters JSON if --filter-mode custom")
    parser.add_argument("--recursive", action="store_true", help="Search recursively for mpnn_design_stats.csv")
    parser.add_argument("--output-dir", required=False, type=str, default=None, help="Output directory (defaults to --input-dir)")
    return parser.parse_args()


def abort(msg: str) -> None:
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(1)


def ensure_file_exists(path: str, label: str) -> None:
    if not os.path.isfile(path):
        abort(f"Required {label} not found at: {path}")


def discover_mpnn_csvs(input_dir: str, recursive: bool) -> List[str]:
    results: List[str] = []
    if recursive:
        for root, _dirs, files in os.walk(input_dir):
            for f in files:
                if f == "mpnn_design_stats.csv":
                    results.append(os.path.join(root, f))
    else:
        candidate = os.path.join(input_dir, "mpnn_design_stats.csv")
        if os.path.isfile(candidate):
            results.append(candidate)
        else:
            # Non-recursive: also check immediate subdirectories only
            for name in os.listdir(input_dir):
                sub = os.path.join(input_dir, name)
                if os.path.isdir(sub):
                    candidate = os.path.join(sub, "mpnn_design_stats.csv")
                    if os.path.isfile(candidate):
                        results.append(candidate)
    return sorted(results)


def load_json(path: str) -> Dict[str, Any]:
    with open(path, "r") as fh:
        return json.load(fh)


def get_cwd_filters_path(basename_without_ext: str) -> str:
    # Prefer current working directory, falling back to repo settings_filters/.
    resolved = resolve_filter_json_path(basename_without_ext, cwd=os.getcwd(), repo_root=REPO_ROOT)
    if resolved is not None:
        return str(resolved)
    return os.path.join(os.getcwd(), f"{basename_without_ext}.json")


def safe_float(val: Any) -> Optional[float]:
    kind, num = classify_filter_value(val)
    if kind == "finite":
        return num
    return None


def _safe_eval_interface_aas_literal(text: str) -> Any:
    """Safely parse a Python dict literal for InterfaceAAs, including bare nan/inf tokens."""
    tree = ast.parse(text, mode="eval")

    def _eval_node(node: ast.AST) -> Any:
        if isinstance(node, ast.Constant):
            return node.value
        if isinstance(node, ast.Name):
            lowered = node.id.lower()
            if lowered == "nan":
                return float("nan")
            if lowered == "inf":
                return float("inf")
            raise ValueError(f"Unsupported identifier {node.id!r}")
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            val = _eval_node(node.operand)
            if isinstance(val, bool) or not isinstance(val, (int, float)):
                raise ValueError(f"Unsupported unary operand {val!r}")
            return +val if isinstance(node.op, ast.UAdd) else -val
        if isinstance(node, ast.List):
            return [_eval_node(elt) for elt in node.elts]
        if isinstance(node, ast.Tuple):
            return tuple(_eval_node(elt) for elt in node.elts)
        if isinstance(node, ast.Set):
            return {_eval_node(elt) for elt in node.elts}
        if isinstance(node, ast.Dict):
            out: Dict[str, Any] = {}
            for k_node, v_node in zip(node.keys, node.values):
                if k_node is None:
                    raise ValueError("Dict unpacking not supported")
                k = _eval_node(k_node)
                if not isinstance(k, str):
                    raise ValueError(f"Non-string InterfaceAAs key {k!r}")
                out[k] = _eval_node(v_node)
            return out
        raise ValueError(f"Unsupported AST node {type(node).__name__}")

    return _eval_node(tree.body)


def parse_interface_aas_cell(cell: Any) -> Tuple[str, Optional[Dict[str, Any]]]:
    """Parse an InterfaceAAs cell into ``(status, mapping)``.

    Returns:
      - ``("missing", None)`` for honest unavailable None / empty string
      - ``("dict", {...})`` for a valid mapping (preserving nonfinite values so filters reject them)
      - ``("invalid", None)`` for non-empty non-dict values (matching check_filters() rejection)
    """
    if cell is None:
        return ("missing", None)
    if isinstance(cell, dict):
        return ("dict", {str(k): v for k, v in cell.items()})
    if isinstance(cell, str):
        stripped = cell.strip()
        if not stripped or stripped.lower() == "none":
            return ("missing", None)
        try:
            parsed = _safe_eval_interface_aas_literal(stripped)
            if isinstance(parsed, dict):
                return ("dict", {str(k): v for k, v in parsed.items()})
            return ("invalid", None)
        except Exception:
            return ("invalid", None)
    if isinstance(cell, (float, np.floating)) and math.isnan(float(cell)):
        return ("invalid", None)
    return ("invalid", None)


def evaluate_row_against_filters(row: Any, active_filters: List[FilterSpec]) -> Set[str]:
    failed: Set[str] = set()
    for fs in active_filters:
        if fs.is_interface_aas:
            cell = row.get(fs.json_key)
            status, parsed = parse_interface_aas_cell(cell)
            if status == "missing":
                continue
            if status == "invalid" or parsed is None:
                failed.add(fs.base_key)
                continue
            value = parsed.get(fs.aa) if fs.aa is not None else None
            if filter_value_fails(value, fs.threshold, fs.higher):
                failed.add(fs.base_key)
        else:
            value = row.get(fs.json_key)
            if filter_value_fails(value, fs.threshold, fs.higher):
                failed.add(fs.base_key)
    return failed


def compute_hypothetical_rank(pyro_only_row: pd.Series, final_csv: str) -> Optional[int]:
    try:
        if not os.path.isfile(final_csv):
            return None
        df_final = pd.read_csv(final_csv)
        if df_final.empty:
            return None
        if "Average_i_pTM" not in df_final.columns:
            return None
        accepted_scores = [
            float(s)
            for s in pd.to_numeric(df_final["Average_i_pTM"], errors="coerce").dropna().tolist()
            if math.isfinite(float(s))
        ]
        if len(accepted_scores) == 0:
            return None
        candidate = safe_float(pyro_only_row.get("Average_i_pTM"))
        if candidate is None:
            return None
        # Rank: 1 + number of accepted with strictly greater score (descending)
        greater = sum(1 for s in accepted_scores if s > candidate)
        return greater + 1
    except Exception:
        return None


def main() -> None:
    args = parse_args()

    input_dir = os.path.abspath(args.input_dir)
    output_dir = os.path.abspath(args.output_dir or input_dir)

    # Validate filter source(s)
    global_filters_path: Optional[str] = None
    design_mode = (args.filter_mode == "design")

    if args.filter_mode == "default":
        global_filters_path = get_cwd_filters_path("default_filters")
        ensure_file_exists(global_filters_path, "default filters JSON")
    elif args.filter_mode == "relaxed":
        global_filters_path = get_cwd_filters_path("relaxed_filters")
        ensure_file_exists(global_filters_path, "relaxed filters JSON")
    elif args.filter_mode == "custom":
        if not args.filters_path:
            abort("--filters-path is required when --filter-mode custom")
        global_filters_path = os.path.abspath(args.filters_path)
        ensure_file_exists(global_filters_path, "custom filters JSON")
    elif args.filter_mode == "design":
        # Will be validated per run by reading the CSV 'Filters' column
        pass

    # Discover mpnn files
    mpnn_csv_paths = discover_mpnn_csvs(input_dir, recursive=args.recursive)
    if not mpnn_csv_paths:
        abort("No mpnn_design_stats.csv files found. Use --recursive if needed.")

    # Pre-scan required filters JSONs in design mode
    design_filters_cache: Dict[str, Dict[str, Any]] = {}
    if design_mode:
        required_basenames: Set[str] = set()
        for mpnn_path in mpnn_csv_paths:
            try:
                df_tmp = pd.read_csv(mpnn_path, usecols=["Filters"], keep_default_na=False)  # minimal scan
                if "Filters" in df_tmp.columns:
                    vals = [v.strip() for v in df_tmp["Filters"].astype(str).unique().tolist() if v.strip()]
                    required_basenames.update(vals)
            except Exception:
                # If Filters column missing, we can't resolve per-row filters
                abort(f"Filters column missing in {mpnn_path}; required for --filter-mode design")
        # Ensure each required file exists in CWD
        for base in required_basenames:
            path = get_cwd_filters_path(base)
            ensure_file_exists(path, f"filters JSON for design mode ('{base}.json')")

    # Prepare accumulators
    all_filter_specs_by_key: Dict[str, Set[Tuple[Optional[float], Optional[bool]]]] = {}
    violation_counts: Dict[str, int] = {}
    annotated_rows: List[Dict[str, Any]] = []

    total_designs = 0
    total_rejected = 0
    total_accepted = 0
    total_trajectories_all_runs = 0

    # Process each run
    for mpnn_path in mpnn_csv_paths:
        run_dir = os.path.dirname(mpnn_path)
        rel_run_dir = os.path.relpath(run_dir, input_dir)
        final_csv_path = os.path.join(run_dir, "final_design_stats.csv")

        # Load MPNN CSV preserving empty cells ("") separately from literal "nan"/"inf"
        try:
            df = pd.read_csv(mpnn_path, keep_default_na=False)
        except Exception as e:
            print(f"WARNING: Skipping {mpnn_path} due to read error: {e}")
            continue
        if df.empty:
            continue

        # Count trajectories in this run (older BindCraft assumption)
        run_traj_csv = os.path.join(run_dir, "trajectory_stats.csv")
        if os.path.isfile(run_traj_csv):
            try:
                df_traj = pd.read_csv(run_traj_csv)
                total_trajectories_all_runs += len(df_traj.index)
            except Exception:
                pass

        # Determine filter JSON(s) to use for this run
        # - global if mode is default/relaxed/custom
        # - per-row if design
        global_active_filters: Optional[List[FilterSpec]] = None
        if global_filters_path:
            try:
                global_filters_json = load_json(global_filters_path)
            except Exception as e:
                abort(f"Failed to load filters JSON at {global_filters_path}: {e}")
            global_active_filters = extract_active_filters(global_filters_json)

        # Count accepted in run for context (from final CSV)
        accepted_in_run = 0
        if os.path.isfile(final_csv_path):
            try:
                df_final_for_count = pd.read_csv(final_csv_path)
                accepted_in_run = len(df_final_for_count.index)
            except Exception:
                accepted_in_run = 0

        # Track all base keys encountered for column layout
        encountered_base_keys: Set[str] = set()

        # Evaluate each row
        for _, row in df.iterrows():
            total_designs += 1

            # Resolve active filters for this row
            if design_mode:
                filters_base = str(row.get("Filters", "")).strip()
                if not filters_base:
                    abort(f"Row in {mpnn_path} lacks Filters value in design mode")
                if filters_base in design_filters_cache:
                    filters_json = design_filters_cache[filters_base]
                else:
                    filters_path = get_cwd_filters_path(filters_base)
                    ensure_file_exists(filters_path, f"filters JSON for design mode ('{filters_base}.json')")
                    filters_json = load_json(filters_path)
                    design_filters_cache[filters_base] = filters_json
                active_filters = extract_active_filters(filters_json)
            else:
                if global_active_filters is None:
                    abort("Active filters not initialized")
                active_filters = global_active_filters

            # Keep track of thresholds/higher per base key for breakdown
            for fs in active_filters:
                encountered_base_keys.add(fs.base_key)
                if fs.base_key not in all_filter_specs_by_key:
                    all_filter_specs_by_key[fs.base_key] = set()
                all_filter_specs_by_key[fs.base_key].add(fs.signature())

            failed_keys = evaluate_row_against_filters(row, active_filters)

            if failed_keys:
                total_rejected += 1
                for k in failed_keys:
                    violation_counts[k] = violation_counts.get(k, 0) + 1

                # pyrosetta flags
                pyro_involved = int(any(k in PYROSETTA_BASE_KEYS for k in failed_keys))
                pyro_only = int(pyro_involved == 1 and all(k in PYROSETTA_BASE_KEYS for k in failed_keys))

                # hypothetical rank if pyro-only and final CSV present
                hypothetical_rank: Optional[int] = None
                if pyro_only:
                    hypothetical_rank = compute_hypothetical_rank(row, final_csv_path)

                # Build annotated dict
                ann: Dict[str, Any] = {
                    "run_dir": rel_run_dir,
                    "design_name": row.get("Design"),
                    "sequence": row.get("Sequence"),
                    "Average_i_pTM": row.get("Average_i_pTM"),
                    "pyrosetta_involved": pyro_involved,
                    "pyrosetta_only": pyro_only,
                    "hypothetical_rank": hypothetical_rank,
                    "accepted_in_run": accepted_in_run,
                }
                # add flags per encountered key (1/0)
                for k in encountered_base_keys:
                    ann[k] = 1 if k in failed_keys else 0
                annotated_rows.append(ann)
            else:
                total_accepted += 1

    # If no rejections, still write empty outputs with headers
    # Build breakdown rows
    rejected_total = total_rejected
    breakdown_rows: List[Dict[str, Any]] = []
    all_keys_sorted = sorted(all_filter_specs_by_key.keys())

    for base_key in all_keys_sorted:
        sigs = all_filter_specs_by_key.get(base_key, set())
        thr: Optional[float] = None
        higher: Optional[bool] = None
        if len(sigs) == 1:
            only = next(iter(sigs))
            thr, higher = only
        num_viol = violation_counts.get(base_key, 0)
        percent = (num_viol / rejected_total) if rejected_total > 0 else 0.0
        breakdown_rows.append(
            {
                "filter_key": base_key,
                "is_pyrosetta": base_key in PYROSETTA_BASE_KEYS,
                "threshold": thr,
                "higher_is_better": higher,
                "num_violations": num_viol,
                "rejected_total": rejected_total,
                "percent_of_rejections": round(percent, 4),
                "total_trajectories": "",
                "estimated_total_mpnn_attempts": "",
            }
        )

    # Create DataFrames and write outputs
    os.makedirs(output_dir, exist_ok=True)

    estimated_total_mpnn_attempts = total_trajectories_all_runs * 20

    breakdown_df = pd.DataFrame(breakdown_rows)
    # Add totals row as metadata-like first row
    totals_row = pd.DataFrame([
        {
            "filter_key": "__TOTALS__",
            "is_pyrosetta": "",
            "threshold": "",
            "higher_is_better": "",
            "num_violations": "",
            "rejected_total": rejected_total,
            "percent_of_rejections": "",
            "total_trajectories": total_trajectories_all_runs,
            "estimated_total_mpnn_attempts": estimated_total_mpnn_attempts,
        }
    ])
    breakdown_df = pd.concat([totals_row, breakdown_df], ignore_index=True)

    breakdown_out = os.path.join(output_dir, "rejection_breakdown.csv")
    breakdown_df.to_csv(breakdown_out, index=False)

    # Annotated rejections
    annotated_out = os.path.join(output_dir, "annotated_rejections.csv")
    if annotated_rows:
        # Ensure consistent columns: fixed cols + sorted base keys
        fixed_cols = [
            "run_dir",
            "design_name",
            "sequence",
            "Average_i_pTM",
            "pyrosetta_involved",
            "pyrosetta_only",
            "hypothetical_rank",
            "accepted_in_run",
        ]
        # Collect all keys from annotated rows
        dynamic_keys: Set[str] = set()
        for r in annotated_rows:
            dynamic_keys.update(k for k in r.keys() if k not in fixed_cols)
        # Remove non-filter metadata keys from dynamic set (already in fixed)
        dynamic_keys -= set(fixed_cols)
        # Sort and place after fixed
        col_order = fixed_cols + sorted(dynamic_keys)
        ann_df = pd.DataFrame(annotated_rows)
        # Add missing columns with zeros
        for col in col_order:
            if col not in ann_df.columns:
                ann_df[col] = 0
        ann_df = ann_df[col_order]
        ann_df.to_csv(annotated_out, index=False)
    else:
        # Write empty with headers
        pd.DataFrame(
            columns=[
                "run_dir",
                "design_name",
                "sequence",
                "Average_i_pTM",
                "pyrosetta_involved",
                "pyrosetta_only",
                "hypothetical_rank",
                "accepted_in_run",
            ]
        ).to_csv(annotated_out, index=False)

    print(f"Wrote: {breakdown_out}")
    print(f"Wrote: {annotated_out}")
    print(f"Totals — designs: {total_designs}, rejected: {total_rejected}, accepted: {total_accepted}")
    print(f"Estimated total trajectories: {total_trajectories_all_runs}")
    print(f"Estimated total MPNN attempts (20x trajectories): {estimated_total_mpnn_attempts}")


if __name__ == "__main__":
    main()
