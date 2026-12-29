#!/usr/bin/env python3
# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Standalone pure-stdlib Mol-1 rescoring and ranking CLI for existing FreeBindCraft runs.

Scores accepted designs under ``<design_path>/Accepted/`` with native
``cf-af3 --model=mol1``, persists durable results to
``<design_path>/Mol1/mol1_scores.csv`` (without mutating ``Accepted/`` or
``mpnn_design_stats.csv``), and updates ``final_design_stats.csv``,
``Accepted/Ranked/``, and ``.campaign_state.json`` via ``CampaignState.finalize_campaign``.

Pure Python standard library only (zero JAX, PyTorch, NumPy, or pandas imports).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import bindcraft_stdlib  # noqa: E402

contracts = bindcraft_stdlib.load_contracts(repo_root=REPO_ROOT)
campaign_state = bindcraft_stdlib.load_campaign_state(repo_root=REPO_ROOT)
design_workers = bindcraft_stdlib.load_design_workers(repo_root=REPO_ROOT)
mol1_utils = bindcraft_stdlib.load_mol1_utils(repo_root=REPO_ROOT)


def _build_parser() -> argparse.ArgumentParser:
    rank_choices = ["mol1"] + [m for m in contracts.VALID_RANK_METRICS if m != "mol1"] + ["none"]
    p = argparse.ArgumentParser(
        description=(
            "Rescore accepted FreeBindCraft designs with Mol-1 (cf-af3 --model=mol1) "
            "and optionally update final_design_stats.csv, Accepted/Ranked/, and .campaign_state.json."
        )
    )
    p.add_argument("design_path_pos", nargs="?", default=None, help="Existing FreeBindCraft run directory")
    p.add_argument("--design-path", dest="design_path", type=str, default=None, help="Existing run directory containing Accepted/")
    p.add_argument("--settings", "-s", type=str, default=None, help="Target settings JSON (for runs without Mol1/target_manifest.json)")
    p.add_argument("--starting-pdb", type=str, default=None, help="Override path to target starting PDB/mmCIF")
    p.add_argument("--chains", type=str, default=None, help="Override target chain IDs (e.g. 'A' or 'A,B,C')")
    p.add_argument("--recycles", "--mol1-recycles", dest="recycles", type=int, default=mol1_utils.DEFAULT_MOL1_RECYCLES,
                   help=f"Trunk recycles passed to cf-af3 --recycles (default: {mol1_utils.DEFAULT_MOL1_RECYCLES} = 20 passes)")
    p.add_argument("--samples", "--mol1-samples", dest="samples", type=int, default=mol1_utils.DEFAULT_MOL1_SAMPLES,
                   help=f"Diffusion samples per design (default: {mol1_utils.DEFAULT_MOL1_SAMPLES})")
    p.add_argument("--steps", "--mol1-steps", dest="steps", type=int, default=mol1_utils.DEFAULT_MOL1_STEPS,
                   help=f"Diffusion steps per sample (default: {mol1_utils.DEFAULT_MOL1_STEPS})")
    p.add_argument("--seed", "--mol1-seed", dest="seed", type=int, default=mol1_utils.DEFAULT_MOL1_SEED,
                   help=f"Random seed (default: {mol1_utils.DEFAULT_MOL1_SEED})")
    p.add_argument("--max-rmsd", "--mol1-max-rmsd", dest="max_rmsd", type=float, default=None,
                   help=f"Epitope-aligned binder interface backbone RMSD (iB-RMSD) ceiling in A (<= 0 disables pose gate; default: {mol1_utils.DEFAULT_MOL1_MAX_RMSD})")
    p.add_argument("--pose-gate", "--mol1-pose-gate", dest="pose_gate", action=argparse.BooleanOptionalAction, default=None,
                   help="Enable or disable the Mol-1 epitope-aligned interface pose gate (default: on; steric clash veto remains active)")
    p.add_argument("--no-template", "--mol1-no-template", dest="no_template", action="store_true", default=False,
                   help="Disable target structural template conditioning")
    p.add_argument("--no-msa", "--mol1-no-msa", dest="no_msa", action="store_true", default=False,
                   help="Disable target-only ColabFold MSA search (no target sequences sent; uses target template)")
    p.add_argument("--msa-server", "--mol1-msa-server", dest="msa_server", type=str, default=None,
                   help="Custom ColabFold MMseqs2 MSA server URL (env: BINDCRAFT_MOL1_MSA_SERVER, COLABFOLD_MSA_SERVER)")
    p.add_argument("--no-fp8", "--mol1-no-fp8", dest="no_fp8", action="store_true", default=False,
                   help="Pass --no-fp8 to cf-af3")
    p.add_argument("--bin", "--mol1-bin", dest="bin_path", type=str, default=None,
                   help="Explicit path to cf-af3 binary (env: CF_AF3_BIN)")
    p.add_argument("--weights-dir", "--mol1-weights-dir", dest="weights_dir", type=str, default=None,
                   help="Weights directory passed to cf-af3 --weights-dir (env: LOCALFOLD_WEIGHTS_DIR)")
    p.add_argument("--gpus", "--gpu-ids", dest="gpus", type=str, default=None,
                   help="Comma-separated visible CUDA GPU indices/UUIDs or 'all' for parallel scoring")
    p.add_argument("--top", "--mol1-top", dest="top_n", type=int, default=None,
                   help="Restrict scoring to the top N accepted designs ranked by AF2 Average_i_pTM")
    p.add_argument("--force", "--mol1-force", dest="force", action="store_true", default=False,
                   help="Recompute cached Mol-1 predictions instead of reusing valid Mol1/ outputs")
    p.add_argument("--rank-by", dest="rank_by", type=str, default="mol1", choices=rank_choices,
                   help="Metric to rank final_design_stats.csv and Accepted/Ranked/ by, or 'none' (default: mol1)")
    return p


def _load_target_settings(settings_path: str | None) -> dict:
    if not settings_path:
        return {}
    p = Path(os.path.expanduser(settings_path))
    if not p.is_file():
        raise FileNotFoundError(f"Settings JSON not found: {p}")
    data = json.loads(p.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"Settings JSON must be an object: {p}")
    return data


def _resolve_target_inputs(
    design_path: Path,
    args: argparse.Namespace,
    target_settings: dict,
) -> tuple[str | None, str | None]:
    manifest = mol1_utils.load_mol1_manifest(design_path) or {}
    raw_pdb = args.starting_pdb or target_settings.get("starting_pdb") or manifest.get("starting_pdb")
    starting_pdb = None
    if raw_pdb:
        cand = Path(os.path.expanduser(str(raw_pdb)))
        if not cand.is_absolute() and args.settings:
            rel = Path(os.path.expanduser(args.settings)).resolve().parent / cand
            if rel.is_file():
                cand = rel
        starting_pdb = str(cand)

    chains = args.chains or target_settings.get("chains")
    if chains is None and isinstance(manifest.get("target_chains"), list):
        chains = ",".join(str(c) for c in manifest["target_chains"])

    template_path = design_path / mol1_utils.MOL1_DIRNAME / mol1_utils.MOL1_TEMPLATE_RELPATH
    if (not starting_pdb or not Path(starting_pdb).is_file()) and not (manifest and template_path.is_file()):
        raise FileNotFoundError(
            "Could not locate target starting PDB/mmCIF. Pass --starting-pdb <path> (and --chains) "
            "or --settings <target.json>."
        )
    if starting_pdb and not Path(starting_pdb).is_file() and manifest and template_path.is_file():
        starting_pdb = None
    return starting_pdb, str(chains) if chains is not None else None


def _resolve_cuda_gpus(raw_gpus: str | None) -> list[str]:
    selected = design_workers.selected_design_gpus(raw_gpus)
    return list(dict.fromkeys(
        str(g) for g in selected if g and not design_workers._is_metal_gpu_id(str(g))
    ))


def _read_csv_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file() or path.stat().st_size == 0:
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        return [
            {k.lstrip("\ufeff"): ("" if v is None else str(v).strip()) for k, v in row.items() if k}
            for row in csv.DictReader(stream)
            if isinstance(row, dict)
        ]


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    try:
        target_settings = _load_target_settings(args.settings)
        raw_dp = args.design_path or args.design_path_pos or target_settings.get("design_path")
        if not raw_dp:
            parser.error("A campaign directory is required via positional path, --design-path, or --settings.")
        design_path = Path(os.path.expanduser(str(raw_dp)))
        if not design_path.is_dir():
            raise FileNotFoundError(f"Campaign directory not found: {design_path}")

        if args.top_n is not None and args.top_n <= 0:
            raise ValueError(f"--top must be >= 1, got {args.top_n}")
        args.mol1 = True
        config = mol1_utils.resolve_mol1_config(args)
        starting_pdb, chains = _resolve_target_inputs(design_path, args, target_settings)
        gpu_ids = _resolve_cuda_gpus(args.gpus)
    except (FileNotFoundError, ValueError, RuntimeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    try:
        with campaign_state.CampaignOwnerLock(design_path):
            design_paths = campaign_state.generate_directories(design_path)
            _pending_ledger = campaign_state.CampaignState(design_path, create_dir=False)
            _pending_pools = _pending_ledger.pending_mol1_pools(design_paths=design_paths)
            if _pending_pools:
                print(
                    f"Warning: campaign at {design_path} has {len(_pending_pools)} pending Mol-1 "
                    "selection pool(s) awaiting scoring and winner promotion; rescoring currently "
                    "Accepted/ designs and leaving pending pools resumable for `bindcraft.py --mol1`.",
                    file=sys.stderr,
                    flush=True,
                )
            mpnn_csv = design_path / "mpnn_design_stats.csv"
            final_csv = design_path / "final_design_stats.csv"

            summary = mol1_utils.run_mol1_catchup(
                design_path,
                config=config,
                starting_pdb=starting_pdb,
                chains=chains,
                mpnn_csv=mpnn_csv,
                design_paths=design_paths,
                gpu_ids=gpu_ids or None,
                top_n=args.top_n,
            )
            print(
                f"Mol-1 rescore: total={summary['total']} attempted={summary['attempted']} "
                f"scored={summary['scored']} cached={summary['cached']} re_gated={summary['re_gated']} "
                f"ok={summary['ok']} unverified_pose={summary.get('unverified_pose', 0)} "
                f"pose_mismatch={summary['pose_mismatch']} clash={summary['clash']} failed={summary['failed']}",
                flush=True,
            )

            all_failed = (
                int(summary["attempted"]) > 0
                and int(summary["scored"]) == 0
                and int(summary["cached"]) == 0
                and int(summary["failed"]) > 0
            )
            if all_failed:
                print(
                    "Error: all attempted Mol-1 predictions failed; leaving published rankings unchanged.",
                    file=sys.stderr,
                )
                return 1

            if args.rank_by == "none":
                print(f"Wrote Mol-1 scores to {summary['scores_csv']} (skipped ranking because --rank-by none).", flush=True)
                rows = _read_csv_rows(Path(str(summary["scores_csv"])))
                print(mol1_utils.format_mol1_summary_table(rows, rank_by="mol1", limit=10), flush=True)
                return 0

            rank_col = contracts.resolve_rank_by_column(args.rank_by)
            _traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
            state_record = campaign_state.read_campaign_state(design_path) or {}
            accepted_count = max(1, len(campaign_state.valid_accepted_pdb_map(design_paths)))
            raw_target = target_settings.get("number_of_final_designs") or state_record.get("target_designs") or accepted_count
            target_designs = campaign_state.validate_target_designs(raw_target)
            fin_target_settings = dict(target_settings, number_of_final_designs=target_designs)

            ledger = campaign_state.CampaignState(design_path)
            rc, _ = ledger.finalize_campaign(
                design_paths=design_paths,
                mpnn_csv=mpnn_csv,
                final_labels=final_labels,
                final_csv=final_csv,
                advanced_settings={"zip_animations": False, "zip_plots": False},
                target_settings=fin_target_settings,
                design_labels=design_labels,
                rank_by=rank_col,
                stop_reason_kwargs={},
                preferred_reason="manual_finalization",
                allow_manual_fallback=True,
                require_all_tables=False,
                target_designs=target_designs,
            )
            if rc != 0:
                return rc

            rows = _read_csv_rows(final_csv)
            print(mol1_utils.format_mol1_summary_table(rows, rank_by=args.rank_by, limit=10), flush=True)
            return 0
    except campaign_state.CampaignOwnerLockError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    except campaign_state.InventoryValidationError as exc:
        print(
            f"Error: ranking inventory validation failed ({exc}). "
            "Mol-1 scores were saved to Mol1/mol1_scores.csv; rerun with --rank-by none to inspect them.",
            file=sys.stderr,
        )
        return 2
    except (mol1_utils.Mol1UnavailableError, FileNotFoundError, ValueError, RuntimeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
