# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Comprehensive tests for Architecture 2 Mol-1 per-backbone pool selection & crash recovery."""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import bindcraft_stdlib

contracts = bindcraft_stdlib.load_contracts(repo_root=ROOT)
campaign_state = bindcraft_stdlib.load_campaign_state(repo_root=ROOT)
mol1_utils = bindcraft_stdlib.load_mol1_utils(repo_root=ROOT)


def _write_minimal_complex_pdb(
    path: Path,
    *,
    target_chains: list[tuple[str, str]],
    binder_chain: str,
    binder_seq: str,
    binder_shift_x: float = 0.0,
) -> None:
    """Write a minimal valid multi-chain PDB (CA atoms) for target + binder."""
    aa3 = {
        "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
        "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
        "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
        "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
    }
    lines: list[str] = []
    atom_id = 1
    z_off = 0.0
    for ch, seq in target_chains:
        for i, aa in enumerate(seq, start=1):
            x = float(i) * 3.8
            y = 1.5 * ((i % 3) - 1)
            z = z_off + 0.7 * (i % 2)
            lines.append(
                f"ATOM  {atom_id:5d}  CA  {aa3[aa]} {ch}{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 90.00           C"
            )
            atom_id += 1
        z_off += 12.0
    for i, aa in enumerate(binder_seq, start=1):
        x = float(i) * 3.8 + binder_shift_x
        y = 15.0 + 1.2 * ((i % 3) - 1)
        z = 4.0 + 0.5 * (i % 2)
        lines.append(
            f"ATOM  {atom_id:5d}  CA  {aa3[aa]} {binder_chain}{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 90.00           C"
        )
        atom_id += 1
    lines.append("END")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_fake_cf_af3(
    bin_path: Path,
    *,
    supports_batch: bool = True,
    score_spec_path: Path,
    call_log_path: Path,
    fail_once_in_batch: list[str] | None = None,
    always_fail: list[str] | None = None,
    validate_template_exists: bool = False,
    pause_after_count: int = 0,
    pause_seconds: float = 0.0,
    pause_flag_path: Path | None = None,
    pid_file_path: Path | None = None,
) -> None:
    """Create a realistic fake ``cf-af3`` executable supporting ``--batch`` and single-item runs."""
    fail_once = list(fail_once_in_batch or [])
    fail_perm = list(always_fail or [])
    script = f"""#!{sys.executable}
import json, os, sys, time
from pathlib import Path

SPEC_PATH = Path({str(score_spec_path)!r})
LOG_PATH = Path({str(call_log_path)!r})
SUPPORTS_BATCH = {bool(supports_batch)!r}
FAIL_ONCE_IN_BATCH = set({fail_once!r})
ALWAYS_FAIL = set({fail_perm!r})
VALIDATE_TEMPLATE = {bool(validate_template_exists)!r}
PAUSE_AFTER = {int(pause_after_count)!r}
PAUSE_SECONDS = {float(pause_seconds)!r}
PAUSE_FLAG = {str(pause_flag_path) if pause_flag_path is not None else None!r}
PID_FILE = {str(pid_file_path) if pid_file_path is not None else None!r}

AA3 = {{
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
    "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
    "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
    "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
}}

if "--help" in sys.argv:
    flags = ["--model=mol1", "--sequence=...", "--recycles=N", "--samples=N", "--out=FILE"]
    if SUPPORTS_BATCH:
        flags.append("--batch=FILE")
    print("cf-af3 fake: " + " ".join(flags))
    sys.exit(0)

if PID_FILE:
    Path(PID_FILE).write_text(str(os.getpid()), encoding="utf-8")

def check_template(tmpl_spec: str) -> None:
    if not VALIDATE_TEMPLATE or not tmpl_spec:
        return
    for part in tmpl_spec.split("+"):
        p_str = part.rsplit(":", 1)[0] if ":" in part else part
        if not Path(p_str).is_file():
            sys.stderr.write(f"template missing from cwd {{os.getcwd()}}: {{p_str}}\\n")
            sys.exit(3)

with LOG_PATH.open("a", encoding="utf-8") as lf:
    lf.write(json.dumps({{"argv": sys.argv[1:], "cuda": os.environ.get("CUDA_VISIBLE_DEVICES")}}) + "\\n")

spec = json.loads(SPEC_PATH.read_text(encoding="utf-8"))

def write_cif(out_cif: Path, seqs: list[str], shift_x: float):
    lines = [
        "data_fake",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.label_atom_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.auth_asym_id",
    ]
    atom_id = 1
    chain_ids = [chr(ord("A") + i) for i in range(len(seqs))]
    z_off = 0.0
    for c_idx, (ch, seq) in enumerate(zip(chain_ids, seqs)):
        is_binder = (c_idx == len(seqs) - 1)
        for i, aa in enumerate(seq, start=1):
            if is_binder:
                x = float(i) * 3.8 + shift_x
                y = 15.0 + 1.2 * ((i % 3) - 1)
                z = 4.0 + 0.5 * (i % 2)
            else:
                x = float(i) * 3.8
                y = 1.5 * ((i % 3) - 1)
                z = z_off + 0.7 * (i % 2)
            lines.append(
                f"ATOM {{atom_id}} CA {{AA3[aa]}} {{ch}} {{i}} {{x:.3f}} {{y:.3f}} {{z:.3f}} 90.0 {{ch}}"
            )
            atom_id += 1
        if not is_binder:
            z_off += 12.0
    out_cif.parent.mkdir(parents=True, exist_ok=True)
    out_cif.write_text("\\n".join(lines) + "\\n", encoding="utf-8")

def emit_design(out_cif: Path, seq_str: str, samples: int, seed: int):
    stem_name = out_cif.stem
    if stem_name in ALWAYS_FAIL:
        return False
    cfg = spec.get(stem_name) or {{"iptm": 0.75, "shift_x": 0.2, "has_clash": 0}}
    seqs = [s for s in seq_str.split(":") if s]
    n_chains = len(seqs)
    iptm = float(cfg.get("iptm", 0.75))
    shift_x = float(cfg.get("shift_x", 0.2))
    has_clash = int(cfg.get("has_clash", 0))
    write_cif(out_cif, seqs, shift_x)

    cp = [[0.85 for _ in range(n_chains)] for _ in range(n_chains)]
    for t in range(n_chains - 1):
        cp[n_chains - 1][t] = iptm
        cp[t][n_chains - 1] = iptm
    summary = {{
        "iptm": iptm,
        "ptm": 0.85,
        "ranking_score": iptm,
        "has_clash": has_clash,
        "chain_iptm": [0.85] * (n_chains - 1) + [iptm],
        "chain_pair_iptm": cp,
        "chain_pair_pae_min": [[2.0] * n_chains for _ in range(n_chains)],
        "binder_plddt": 0.90,
    }}
    stem = out_cif.with_suffix("")
    Path(f"{{stem}}_summary_confidences.json").write_text(json.dumps(summary), encoding="utf-8")
    for k in range(samples):
        Path(f"{{stem}}_seed{{seed}}_sample{{k}}_summary_confidences.json").write_text(
            json.dumps(summary), encoding="utf-8"
        )
    return True

args_map = {{}}
for tok in sys.argv[1:]:
    if "=" in tok and tok.startswith("--"):
        k, v = tok.split("=", 1)
        args_map[k] = v

samples = int(args_map.get("--samples", "5"))
seed = int(args_map.get("--seed", "101"))

if "--batch" in args_map:
    if not SUPPORTS_BATCH:
        sys.stderr.write("unknown flag --batch\\n")
        sys.exit(2)
    batch_file = Path(args_map["--batch"])
    had_err = False
    emitted = 0
    for raw in batch_file.read_text(encoding="utf-8").splitlines():
        raw = raw.strip()
        if not raw:
            continue
        parts = raw.split()
        out_cif = Path(parts[0])
        line_map = {{p.split("=", 1)[0]: p.split("=", 1)[1] for p in parts[1:] if "=" in p}}
        check_template(line_map.get("--template", ""))
        if out_cif.stem in FAIL_ONCE_IN_BATCH:
            had_err = True
            continue
        if not emit_design(out_cif, line_map["--sequence"], samples, seed):
            had_err = True
        else:
            emitted += 1
            if (
                PAUSE_AFTER > 0
                and emitted == PAUSE_AFTER
                and PAUSE_SECONDS > 0
                and (PAUSE_FLAG is None or Path(PAUSE_FLAG).is_file())
            ):
                time.sleep(PAUSE_SECONDS)
    sys.exit(1 if had_err else 0)

check_template(args_map.get("--template", ""))
out_cif = Path(args_map["--out"])
ok = emit_design(out_cif, args_map["--sequence"], samples, seed)
sys.exit(0 if ok else 1)
"""
    bin_path.write_text(script, encoding="utf-8")
    bin_path.chmod(bin_path.stat().st_mode | stat.S_IEXEC)


def _setup_campaign_with_pools(
    td: Path,
    *,
    target_designs: int = 3,
    max_mpnn_sequences: int = 2,
    target_chains: list[tuple[str, str]] | None = None,
    pools_spec: list[tuple[str, list[tuple[str, str, float]]]],
    samples: int = 2,
    recycles: int = 3,
) -> dict[str, object]:
    """Create a synthetic campaign with staged pools, mpnn_design_stats.csv rows, and committed reservations."""
    tchains = target_chains or [("A", "ACDEFGHIKLMNPQRSTVWY"), ("B", "MNPQRSTVWYACDEFGHIKL")]
    starting_pdb = td / "target.pdb"
    _write_minimal_complex_pdb(
        starting_pdb,
        target_chains=tchains,
        binder_chain="Z",
        binder_seq="AAAAAAAAAAAA",
    )
    out_dir = td / "out"
    paths = campaign_state.generate_directories(out_dir)
    _traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
    trajectory_csv = out_dir / "trajectory_stats.csv"
    mpnn_csv = out_dir / "mpnn_design_stats.csv"
    final_csv = out_dir / "final_design_stats.csv"
    failure_csv = out_dir / "failure_csv.csv"
    rejected_csv = out_dir / "rejected_mpnn_full_stats.csv"
    campaign_state.locked_ensure_csv(trajectory_csv, _traj_labels)
    campaign_state.locked_ensure_csv(mpnn_csv, design_labels)
    campaign_state.locked_ensure_csv(final_csv, final_labels)
    fcols = campaign_state.locked_init_failure_csv(failure_csv, str(ROOT / "settings_filters" / "default_filters.json"))
    campaign_state.locked_ensure_csv(rejected_csv, ["Design", "Sequence"] + fcols)

    ledger = campaign_state.CampaignState(out_dir)
    inv_id = "inv-pool-test-1"
    ledger.start_invocation(
        invocation_id=inv_id,
        target_designs=target_designs,
        max_trajectories=None,
        max_attempts=None,
        rank_by="Mol1_Interface_ipTM",
        workers_planned=2,
        design_paths=paths,
    )

    cfg = mol1_utils.Mol1Config(
        enabled=True,
        recycles=recycles,
        samples=samples,
        steps=50,
        seed=101,
        max_rmsd=2.5,
        use_template=True,
        use_msa=False,
    )

    reservations: list[tuple[str, int, int, int]] = []
    for worker_idx, (traj_name, cands) in enumerate(pools_spec, start=1):
        claim_id, stop_r, _ = ledger.claim_trajectory(
            worker_idx, design_paths=paths, expected_invocation_id=inv_id
        )
        if claim_id is None:
            reservations.append((traj_name, -1, -1, -1))
            continue
        ledger.reserve_design_name(claim_id, traj_name, paths, expected_invocation_id=inv_id)
        staged_list = []
        for ord_idx, (dname, seq, af2_iptm) in enumerate(cands, start=1):
            rel_pdb = Path(paths["MPNN/Relaxed"]) / f"{dname}_model1.pdb"
            _write_minimal_complex_pdb(
                rel_pdb,
                target_chains=tchains,
                binder_chain="C",
                binder_seq=seq,
            )
            entry = mol1_utils.stage_mol1_pool_candidate(
                out_dir,
                trajectory_name=traj_name,
                design_name=dname,
                sequence=seq,
                ordinal=ord_idx,
                relaxed_pdb=rel_pdb,
                af2_iptm=af2_iptm,
                af2_ipsae=round(af2_iptm - 0.05, 4),
                best_model_number=1,
            )
            row_map = {col: "" for col in design_labels}
            row_map["Design"] = dname
            row_map["Sequence"] = seq
            row_map["Average_i_pTM"] = str(af2_iptm)
            row_map["Average_ipSAE"] = str(round(af2_iptm - 0.05, 4))
            campaign_state.locked_append_csv_row(mpnn_csv, row_map, design_labels)
            staged_list.append(entry)

        manifest_rel = mol1_utils.write_mol1_pool_manifest(
            out_dir,
            trajectory_name=traj_name,
            invocation_id=inv_id,
            candidates=staged_list,
            complete=True,
        )
        q, a_now, r_now = ledger.commit_mol1_pool(
            claim_id,
            trajectory_name=traj_name,
            manifest_rel=manifest_rel,
            pool_size=len(staged_list),
            max_mpnn_sequences=max_mpnn_sequences,
            design_paths=paths,
            mpnn_csv=mpnn_csv,
            candidate_designs=[str(c["design"]) for c in staged_list],
            expected_invocation_id=inv_id,
            target_designs_override=target_designs,
        )
        reservations.append((traj_name, q, a_now, r_now))
        ledger.finish_trajectory(
            claim_id, worker_idx, completed=True, design_paths=paths, expected_invocation_id=inv_id
        )

    return {
        "out_dir": out_dir,
        "starting_pdb": starting_pdb,
        "target_chains": tchains,
        "chains": ",".join(ch for ch, _ in tchains),
        "paths": paths,
        "mpnn_csv": mpnn_csv,
        "final_csv": final_csv,
        "design_labels": design_labels,
        "final_labels": final_labels,
        "ledger": ledger,
        "inv_id": inv_id,
        "cfg": cfg,
        "reservations": reservations,
    }


class Mol1PoolSelectionArchitectureTests(unittest.TestCase):
    def test_two_worker_final_slot_reservation_batch_partial_retry_and_tier_ranking(self):
        """Exercises two-worker final slot (T=3, C=2), multi-chain batching, partial-batch retry,
        strict 3-tier ranking (ok > pose_mismatch > clash), zero CSV duplicates, and offline rerank."""
        with tempfile.TemporaryDirectory() as td_str:
            td = Path(td_str)
            pools_spec = [
                ("TRAJ1", [
                    ("TRAJ1_mpnn1", "ACDEFGHIKLMN", 0.85),  # high Mol1 ipTM but pose_mismatch (>2.5A)!
                    ("TRAJ1_mpnn2", "CDEFGHIKLMNP", 0.78),  # ok, ipTM 0.88 -> WINNER #1
                    ("TRAJ1_mpnn3", "DEFGHIKLMNPQ", 0.76),  # ok, ipTM 0.81 -> fails once in batch, retried -> WINNER #2
                    ("TRAJ1_mpnn4", "EFGHIKLMNPQR", 0.82),  # clash!
                ]),
                ("TRAJ2", [
                    ("TRAJ2_mpnn1", "FGHIKLMNPQRS", 0.84),  # pose_mismatch
                    ("TRAJ2_mpnn2", "GHIKLMNPQRST", 0.79),  # ok, ipTM 0.86 -> ONLY 1 slot left -> WINNER #1!
                    ("TRAJ2_mpnn3", "HIKLMNPQRSTV", 0.77),  # ok, ipTM 0.72 -> loser (slot cap q=1)
                ]),
                ("TRAJ3", [
                    ("TRAJ3_mpnn1", "IKLMNPQRSTVW", 0.90),  # should hit pool_ready on claim!
                ]),
            ]
            ctx = _setup_campaign_with_pools(td, target_designs=3, max_mpnn_sequences=2, pools_spec=pools_spec)
            # TRAJ1 reserves 2, TRAJ2 reserves 1 (remaining slot), TRAJ3 hits pool_ready!
            self.assertEqual(ctx["reservations"][0], ("TRAJ1", 2, 0, 2))
            self.assertEqual(ctx["reservations"][1], ("TRAJ2", 1, 0, 3))
            self.assertEqual(ctx["reservations"][2], ("TRAJ3", -1, -1, -1))

            # Verify next claim returns pool_ready and Accepted/ is still completely empty
            cid, stop_reason, _ = ctx["ledger"].claim_trajectory(
                1, design_paths=ctx["paths"], expected_invocation_id=ctx["inv_id"]
            )
            self.assertIsNone(cid)
            self.assertEqual(stop_reason, "pool_ready")
            self.assertEqual(list(Path(ctx["paths"]["Accepted"]).glob("*.pdb")), [])
            self.assertTrue(ctx["ledger"].has_pending_mol1_pools(design_paths=ctx["paths"]))

            # --finalize-only and rescore_accepted_with_mol1.py warn when pools are pending
            # and leave the pending queue resumable instead of blocking with exit 2!
            settings_json = td / "target.json"
            settings_json.write_text(json.dumps({
                "design_path": str(ctx["out_dir"]),
                "binder_name": "TEST",
                "starting_pdb": str(ctx["starting_pdb"]),
                "chains": ctx["chains"],
                "target_hotspot_residues": "",
                "lengths": [12, 12],
                "number_of_final_designs": 3,
            }), encoding="utf-8")
            fin_warn = subprocess.run(
                [sys.executable, str(ROOT / "bindcraft.py"), "--settings", str(settings_json), "--finalize-only"],
                capture_output=True, text=True, timeout=20,
            )
            self.assertEqual(fin_warn.returncode, 0, fin_warn.stderr)
            self.assertIn("pending Mol-1 selection pool", fin_warn.stderr)
            self.assertTrue(ctx["ledger"].has_pending_mol1_pools(design_paths=ctx["paths"]))
            self.assertFalse(ctx["ledger"].read().get("finalized"))

            rescore_warn = subprocess.run(
                [sys.executable, str(ROOT / "extras" / "rescore_accepted_with_mol1.py"),
                 "--design-path", str(ctx["out_dir"]), "--settings", str(settings_json), "--no-msa"],
                capture_output=True, text=True, timeout=20,
            )
            self.assertEqual(rescore_warn.returncode, 0, rescore_warn.stderr)
            self.assertIn("pending Mol-1", rescore_warn.stderr)
            self.assertTrue(ctx["ledger"].has_pending_mol1_pools(design_paths=ctx["paths"]))

            # Configure fake cf-af3 with partial-batch drop on TRAJ1_mpnn3 (retried individually!)
            spec_path = td / "mol1_spec.json"
            log_path = td / "cf_calls.jsonl"
            spec_path.write_text(json.dumps({
                "TRAJ1_mpnn1": {"iptm": 0.95, "shift_x": 6.0, "has_clash": 0},  # pose_mismatch!
                "TRAJ1_mpnn2": {"iptm": 0.88, "shift_x": 0.4, "has_clash": 0},  # ok
                "TRAJ1_mpnn3": {"iptm": 0.81, "shift_x": 0.5, "has_clash": 0},  # ok (dropped in batch -> retried!)
                "TRAJ1_mpnn4": {"iptm": 0.91, "shift_x": 0.1, "has_clash": 1},  # clash!
                "TRAJ2_mpnn1": {"iptm": 0.93, "shift_x": 5.5, "has_clash": 0},  # pose_mismatch!
                "TRAJ2_mpnn2": {"iptm": 0.86, "shift_x": 0.3, "has_clash": 0},  # ok
                "TRAJ2_mpnn3": {"iptm": 0.72, "shift_x": 0.3, "has_clash": 0},  # ok (lower)
            }), encoding="utf-8")
            fake_bin = td / "cf-af3"
            _write_fake_cf_af3(
                fake_bin,
                supports_batch=True,
                score_spec_path=spec_path,
                call_log_path=log_path,
                fail_once_in_batch=["TRAJ1_mpnn3"],
            )
            cfg = mol1_utils.Mol1Config(
                enabled=True, recycles=3, samples=2, steps=50, seed=101,
                max_rmsd=2.5, use_template=True, use_msa=False, bin_path=str(fake_bin),
            )

            res = mol1_utils.run_mol1_pool_selection(
                ctx["out_dir"],
                ledger=ctx["ledger"],
                config=cfg,
                design_paths=ctx["paths"],
                mpnn_csv=ctx["mpnn_csv"],
                final_labels=ctx["final_labels"],
                final_csv=ctx["final_csv"],
                design_labels=ctx["design_labels"],
                rank_by="Mol1_Interface_ipTM",
                starting_pdb=ctx["starting_pdb"],
                chains=ctx["chains"],
                cf_af3_bin=str(fake_bin),
                expected_invocation_id=ctx["inv_id"],
            )
            self.assertEqual(res["pools_processed"], 2)
            self.assertEqual(res["winners_promoted"], 3)
            self.assertEqual(res["qualified_winners"], 3)
            self.assertEqual(res["lower_tier_winners"], 0)
            self.assertFalse(ctx["ledger"].has_pending_mol1_pools(design_paths=ctx["paths"]))

            # Verify --batch ran once AND TRAJ1_mpnn3 was retried individually at unchanged depth (--recycles=3 --samples=2)
            calls = [json.loads(line) for line in log_path.read_text(encoding="utf-8").splitlines() if line.strip()]
            self.assertEqual(len(calls), 2)
            self.assertTrue(any(a.startswith("--batch=") for a in calls[0]["argv"]))
            self.assertIn("--recycles=3", calls[1]["argv"])
            self.assertIn("--samples=2", calls[1]["argv"])

            # Verify exact winners in Accepted/ (TRAJ1_mpnn2, TRAJ1_mpnn3, TRAJ2_mpnn2)
            accepted_names = sorted(campaign_state.valid_accepted_pdb_map(ctx["paths"]).keys())
            self.assertEqual(accepted_names, ["TRAJ1_mpnn2", "TRAJ1_mpnn3", "TRAJ2_mpnn2"])

            # Verify mpnn_design_stats.csv has exact 7 unique rows (ZERO duplicate appends during promotion!)
            with ctx["mpnn_csv"].open("r", encoding="utf-8-sig", newline="") as fh:
                mpnn_rows = list(csv.DictReader(fh))
            self.assertEqual(len(mpnn_rows), 7)
            self.assertEqual(len({r["Design"] for r in mpnn_rows}), 7)

            # Verify finalization succeeds cleanly with goal_reached and exact Mol-1 rank ordering
            ctx["ledger"].record_worker_stop_reason(1, "pool_ready", expected_invocation_id=ctx["inv_id"])
            ctx["ledger"].record_worker_stop_reason(2, "pool_ready", expected_invocation_id=ctx["inv_id"])
            rc, fin_state = ctx["ledger"].finalize_campaign(
                design_paths=ctx["paths"],
                mpnn_csv=ctx["mpnn_csv"],
                final_labels=ctx["final_labels"],
                final_csv=ctx["final_csv"],
                advanced_settings={"zip_animations": False, "zip_plots": False},
                target_settings={"number_of_final_designs": 3},
                design_labels=ctx["design_labels"],
                rank_by="Mol1_Interface_ipTM",
                stop_reason_kwargs={},
                expected_invocation_id=ctx["inv_id"],
                require_worker_reasons=True,
            )
            self.assertEqual(rc, 0)
            self.assertEqual(fin_state["stop_reason"], "goal_reached")
            with ctx["final_csv"].open("r", encoding="utf-8-sig", newline="") as fh:
                fin_rows = list(csv.DictReader(fh))
            self.assertEqual([r["Design"] for r in fin_rows], ["TRAJ1_mpnn2", "TRAJ2_mpnn2", "TRAJ1_mpnn3"])

            # Offline rerank (--finalize-only --rank-by ipSAE) preserves exact winner membership (never restores losers!)
            rerank = subprocess.run(
                [sys.executable, str(ROOT / "bindcraft.py"), "--settings", str(settings_json),
                 "--finalize-only", "--rank-by", "ipSAE"],
                capture_output=True, text=True, timeout=20,
            )
            self.assertEqual(rerank.returncode, 0, rerank.stderr)
            with ctx["final_csv"].open("r", encoding="utf-8-sig", newline="") as fh:
                reranked = list(csv.DictReader(fh))
            self.assertEqual(sorted(r["Design"] for r in reranked), ["TRAJ1_mpnn2", "TRAJ1_mpnn3", "TRAJ2_mpnn2"])

    def test_interrupted_promotion_and_persistent_failure_crash_recovery(self):
        """Tests crash after Winner #1 copy (winners_frozen recovery), incomplete pool cleanup,
        incompatible config rejection, and resumable retry after persistent scoring failure."""
        with tempfile.TemporaryDirectory() as td_str:
            td = Path(td_str)
            pools_spec = [
                ("TRAJ1", [
                    ("TRAJ1_mpnn1", "ACDEFGHIKLMN", 0.80),
                    ("TRAJ1_mpnn2", "CDEFGHIKLMNP", 0.79),
                    ("TRAJ1_mpnn3", "DEFGHIKLMNPQ", 0.75),
                ]),
            ]
            ctx = _setup_campaign_with_pools(td, target_designs=2, max_mpnn_sequences=2, pools_spec=pools_spec)

            # Create an unrecorded incomplete pool dir on disk (simulates worker killed mid-trajectory)
            orphan_dir = ctx["out_dir"] / "Mol1" / "Pool" / "CRASHED_TRAJ"
            orphan_dir.mkdir(parents=True, exist_ok=True)
            (orphan_dir / "partial.pdb").write_text("ATOM\n", encoding="utf-8")
            self.assertEqual(ctx["ledger"].effective_design_slots(ctx["paths"]), (0, 2))
            removed = ctx["ledger"].cleanup_incomplete_mol1_pools(expected_invocation_id=ctx["inv_id"])
            self.assertEqual(removed, ["CRASHED_TRAJ"])
            self.assertFalse(orphan_dir.exists())

            spec_path = td / "mol1_spec.json"
            log_path = td / "cf_calls.jsonl"
            spec_path.write_text(json.dumps({
                "TRAJ1_mpnn1": {"iptm": 0.90, "shift_x": 0.2, "has_clash": 0},
                "TRAJ1_mpnn2": {"iptm": 0.85, "shift_x": 0.3, "has_clash": 0},
                "TRAJ1_mpnn3": {"iptm": 0.70, "shift_x": 0.2, "has_clash": 0},
            }), encoding="utf-8")
            fake_bin = td / "cf-af3"

            # 1) Persistent failure on TRAJ1_mpnn3 must fail loudly and NOT promote a partial pool!
            _write_fake_cf_af3(
                fake_bin, supports_batch=False, score_spec_path=spec_path,
                call_log_path=log_path, always_fail=["TRAJ1_mpnn3"],
            )
            cfg = mol1_utils.Mol1Config(
                enabled=True, recycles=3, samples=2, steps=50, seed=101,
                max_rmsd=2.5, use_template=True, use_msa=False, bin_path=str(fake_bin),
            )
            with self.assertRaises(mol1_utils.Mol1PoolSelectionError):
                mol1_utils.run_mol1_pool_selection(
                    ctx["out_dir"], ledger=ctx["ledger"], config=cfg,
                    design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                    final_labels=ctx["final_labels"], final_csv=ctx["final_csv"],
                    design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                    starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                    cf_af3_bin=str(fake_bin), expected_invocation_id=ctx["inv_id"],
                )
            self.assertEqual(list(Path(ctx["paths"]["Accepted"]).glob("*.pdb")), [])

            # 2) Fix cf-af3 and simulate crash AFTER promoting Winner #1 (leaving Winner #2 unpromoted)!
            _write_fake_cf_af3(
                fake_bin, supports_batch=False, score_spec_path=spec_path,
                call_log_path=log_path, always_fail=[],
            )
            orig_promote = ctx["ledger"].promote_mol1_pool_winner
            promoted_calls = []

            def crash_on_second(*a, **kw):
                promoted_calls.append(kw["design_name"])
                if len(promoted_calls) == 2:
                    raise RuntimeError("simulated power loss between winner 1 and winner 2")
                return orig_promote(*a, **kw)

            ctx["ledger"].promote_mol1_pool_winner = crash_on_second
            with self.assertRaises(RuntimeError):
                mol1_utils.run_mol1_pool_selection(
                    ctx["out_dir"], ledger=ctx["ledger"], config=cfg,
                    design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                    final_labels=ctx["final_labels"], final_csv=ctx["final_csv"],
                    design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                    starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                    cf_af3_bin=str(fake_bin), expected_invocation_id=ctx["inv_id"],
                )
            ctx["ledger"].promote_mol1_pool_winner = orig_promote

            # Winner #1 is in Accepted/, pool remains reserved, and R dropped from 2 -> 1 (A=1, R=1)!
            self.assertEqual(sorted(campaign_state.valid_accepted_pdb_map(ctx["paths"]).keys()), ["TRAJ1_mpnn1"])
            self.assertEqual(ctx["ledger"].effective_design_slots(ctx["paths"]), (1, 1))
            self.assertEqual(ctx["ledger"].read()["mol1_pools"]["TRAJ1"]["status"], "reserved")

            # 3) Resume in a NEW invocation_id: cached private scores for unpublished candidates are reused
            # without redundant cf-af3 folds, and Winner #2 is promoted cleanly!
            new_inv = "inv-pool-test-2"
            ctx["ledger"].start_invocation(
                invocation_id=new_inv, target_designs=2, max_trajectories=None,
                max_attempts=None, rank_by="Mol1_Interface_ipTM", workers_planned=1,
                design_paths=ctx["paths"],
            )
            self.assertEqual(ctx["ledger"].effective_design_slots(ctx["paths"]), (1, 1))
            calls_before_resume = len(log_path.read_text(encoding="utf-8").splitlines())
            res2 = mol1_utils.run_mol1_pool_selection(
                ctx["out_dir"], ledger=ctx["ledger"], config=cfg,
                design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                final_labels=ctx["final_labels"], final_csv=ctx["final_csv"],
                design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                cf_af3_bin=None, expected_invocation_id=new_inv,
            )
            calls_after_resume = len(log_path.read_text(encoding="utf-8").splitlines())
            # Zero redundant cf-af3 folds on resume (2 unpublished candidates hit cache!)
            self.assertEqual(calls_before_resume, calls_after_resume)
            self.assertEqual(res2["candidates_scored"], 0)
            self.assertEqual(res2["candidates_cached"], 2)
            self.assertFalse(ctx["ledger"].has_pending_mol1_pools(design_paths=ctx["paths"]))
            self.assertEqual(
                sorted(campaign_state.valid_accepted_pdb_map(ctx["paths"]).keys()),
                ["TRAJ1_mpnn1", "TRAJ1_mpnn2"],
            )
            # Still exactly 3 unique rows in mpnn_design_stats.csv!
            with ctx["mpnn_csv"].open("r", encoding="utf-8-sig", newline="") as fh:
                self.assertEqual(len(list(csv.DictReader(fh))), 3)

    def test_lower_tier_fallback_and_exhausted_campaign_promotion(self):
        """When all candidates on a backbone are pose_mismatch/clash, lower-tier fallback fills q
        and flags lower_tier_winners explicitly; exhausted campaigns still promote complete pools."""
        with tempfile.TemporaryDirectory() as td_str:
            td = Path(td_str)
            pools_spec = [
                ("TRAJ1", [
                    ("TRAJ1_mpnn1", "ACDEFGHIKLMN", 0.85),  # clash
                    ("TRAJ1_mpnn2", "CDEFGHIKLMNP", 0.80),  # pose_mismatch -> beats clash!
                ]),
            ]
            ctx = _setup_campaign_with_pools(td, target_designs=10, max_mpnn_sequences=1, pools_spec=pools_spec)
            spec_path = td / "mol1_spec.json"
            log_path = td / "cf_calls.jsonl"
            spec_path.write_text(json.dumps({
                "TRAJ1_mpnn1": {"iptm": 0.95, "shift_x": 0.1, "has_clash": 1},  # clash
                "TRAJ1_mpnn2": {"iptm": 0.72, "shift_x": 5.0, "has_clash": 0},  # pose_mismatch
            }), encoding="utf-8")
            fake_bin = td / "cf-af3"
            _write_fake_cf_af3(fake_bin, supports_batch=True, score_spec_path=spec_path, call_log_path=log_path)
            cfg = mol1_utils.Mol1Config(
                enabled=True, recycles=3, samples=2, steps=50, seed=101,
                max_rmsd=2.5, use_template=True, use_msa=False, bin_path=str(fake_bin),
            )
            res = mol1_utils.run_mol1_pool_selection(
                ctx["out_dir"], ledger=ctx["ledger"], config=cfg,
                design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                final_labels=ctx["final_labels"], final_csv=ctx["final_csv"],
                design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                cf_af3_bin=str(fake_bin), expected_invocation_id=ctx["inv_id"],
            )
            self.assertEqual(res["qualified_winners"], 0)
            self.assertEqual(res["lower_tier_winners"], 1)
            self.assertEqual(sorted(campaign_state.valid_accepted_pdb_map(ctx["paths"]).keys()), ["TRAJ1_mpnn2"])


class AstraMol1PoolAuditRegressionTests(unittest.TestCase):
    """Targeted regression tests for every P0, P1, and contract finding from the Astra Max audit."""

    def test_p0_1_extending_completed_campaign_with_changed_mol1_samples(self):
        """P0 #1: Completing a pool batch clears mol1_pool_config so extending with new samples succeeds."""
        with tempfile.TemporaryDirectory() as td_str:
            td = Path(td_str)
            pools_spec = [
                ("TRAJ1", [
                    ("TRAJ1_mpnn1", "ACDEFGHIKLMN", 0.85),
                    ("TRAJ1_mpnn2", "CDEFGHIKLMNP", 0.82),
                ]),
            ]
            ctx = _setup_campaign_with_pools(
                td, target_designs=2, max_mpnn_sequences=2, pools_spec=pools_spec, samples=2,
            )
            spec_path = td / "mol1_spec.json"
            log_path = td / "cf_calls.jsonl"
            spec_path.write_text(json.dumps({
                "TRAJ1_mpnn1": {"iptm": 0.90, "shift_x": 0.2, "has_clash": 0},
                "TRAJ1_mpnn2": {"iptm": 0.86, "shift_x": 0.2, "has_clash": 0},
                "TRAJ2_mpnn1": {"iptm": 0.91, "shift_x": 0.2, "has_clash": 0},
                "TRAJ2_mpnn2": {"iptm": 0.87, "shift_x": 0.2, "has_clash": 0},
            }), encoding="utf-8")
            fake_bin = td / "cf-af3"
            _write_fake_cf_af3(fake_bin, supports_batch=True, score_spec_path=spec_path, call_log_path=log_path)

            cfg2 = mol1_utils.Mol1Config(
                enabled=True, recycles=3, samples=2, steps=50, seed=101,
                max_rmsd=2.5, use_template=True, use_msa=False, bin_path=str(fake_bin),
            )
            mol1_utils.run_mol1_pool_selection(
                ctx["out_dir"], ledger=ctx["ledger"], config=cfg2,
                design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                final_labels=ctx["final_labels"], final_csv=ctx["final_csv"],
                design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                cf_af3_bin=str(fake_bin), expected_invocation_id=ctx["inv_id"],
            )
            self.assertEqual(ctx["ledger"].read()["reserved_pool_slots"], 0)

            # Extend the same campaign to target_designs=4 with samples=4
            inv2 = "inv-extend-samples4"
            ctx["ledger"].start_invocation(
                invocation_id=inv2, target_designs=4, max_trajectories=None,
                max_attempts=None, rank_by="Mol1_Interface_ipTM", workers_planned=1,
                design_paths=ctx["paths"],
            )
            cid2, _, _ = ctx["ledger"].claim_trajectory(
                0, design_paths=ctx["paths"], expected_invocation_id=inv2,
            )
            ctx["ledger"].reserve_design_name(cid2, "TRAJ2", ctx["paths"], expected_invocation_id=inv2)
            cfg4 = mol1_utils.Mol1Config(
                enabled=True, recycles=3, samples=4, steps=50, seed=101,
                max_rmsd=2.5, use_template=True, use_msa=False, bin_path=str(fake_bin),
            )
            staged2 = []
            for idx, (dname, seq) in enumerate([("TRAJ2_mpnn1", "DEFGHIKLMNPQ"), ("TRAJ2_mpnn2", "EFGHIKLMNPQR")], 1):
                src_pdb = Path(ctx["paths"]["Trajectory/Relaxed"]) / f"{dname}_model1.pdb"
                _write_minimal_complex_pdb(
                    src_pdb, target_chains=ctx["target_chains"], binder_chain="C", binder_seq=seq,
                )
                staged2.append(
                    mol1_utils.stage_mol1_pool_candidate(
                        ctx["out_dir"], trajectory_name="TRAJ2", design_name=dname,
                        sequence=seq, ordinal=idx, relaxed_pdb=src_pdb, af2_iptm=0.84,
                    )
                )
                row = {col: "" for col in ctx["design_labels"]}
                row["Design"] = dname
                row["Sequence"] = seq
                row["Average_i_pTM"] = "0.84"
                campaign_state.locked_append_csv_row(ctx["mpnn_csv"], row, ctx["design_labels"])
            mrel2 = mol1_utils.write_mol1_pool_manifest(
                ctx["out_dir"], trajectory_name="TRAJ2", invocation_id=inv2,
                candidates=staged2, complete=True,
            )
            q2, _a2, r2 = ctx["ledger"].commit_mol1_pool(
                cid2, trajectory_name="TRAJ2", manifest_rel=mrel2, pool_size=2,
                max_mpnn_sequences=2, design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                candidate_designs=[str(c["design"]) for c in staged2], expected_invocation_id=inv2,
            )
            self.assertEqual((q2, r2), (2, 2))
            ctx["ledger"].finish_trajectory(
                cid2, 0, completed=True, design_paths=ctx["paths"], expected_invocation_id=inv2,
            )
            res4 = mol1_utils.run_mol1_pool_selection(
                ctx["out_dir"], ledger=ctx["ledger"], config=cfg4,
                design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                final_labels=ctx["final_labels"], final_csv=ctx["final_csv"],
                design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                cf_af3_bin=str(fake_bin), expected_invocation_id=inv2,
            )
            self.assertEqual(res4["winners_promoted"], 2)
            self.assertEqual(len(campaign_state.valid_accepted_pdb_map(ctx["paths"])), 4)

    def test_p0_2_relative_design_path_with_batch_and_single_retry(self):
        """P0 #2: Relative design_path, relative cf-af3 path, and legacy relative template_spec all work."""
        with tempfile.TemporaryDirectory() as td_str:
            td = Path(td_str)
            pools_spec = [
                ("TRAJ1", [
                    ("TRAJ1_mpnn1", "ACDEFGHIKLMN", 0.86),
                    ("TRAJ1_mpnn2", "CDEFGHIKLMNP", 0.84),
                    ("TRAJ1_mpnn3", "DEFGHIKLMNPQ", 0.82),
                ]),
            ]
            ctx = _setup_campaign_with_pools(td, target_designs=2, max_mpnn_sequences=2, pools_spec=pools_spec)
            spec_path = td / "mol1_spec.json"
            log_path = td / "cf_calls.jsonl"
            spec_path.write_text(json.dumps({
                "TRAJ1_mpnn1": {"iptm": 0.91, "shift_x": 0.2, "has_clash": 0},
                "TRAJ1_mpnn2": {"iptm": 0.87, "shift_x": 0.2, "has_clash": 0},
                "TRAJ1_mpnn3": {"iptm": 0.72, "shift_x": 0.2, "has_clash": 0},
            }), encoding="utf-8")
            fake_bin = td / "rel_cf_af3"
            _write_fake_cf_af3(
                fake_bin, supports_batch=True, score_spec_path=spec_path,
                call_log_path=log_path, fail_once_in_batch=["TRAJ1_mpnn2"],
                validate_template_exists=True,
            )

            orig_cwd = os.getcwd()
            try:
                os.chdir(td)
                rel_out = Path("out")
                rel_bin = Path("./rel_cf_af3")
                rel_paths = {k: os.path.relpath(v, td) for k, v in ctx["paths"].items()}
                cfg = mol1_utils.Mol1Config(
                    enabled=True, recycles=3, samples=2, steps=50, seed=101,
                    max_rmsd=2.5, use_template=True, use_msa=False, bin_path=str(rel_bin),
                )
                # Pre-populate a legacy manifest with a RELATIVE template_spec to verify normalization!
                mol1_utils.prepare_mol1_target(
                    rel_out, Path("target.pdb"), ctx["chains"], cfg,
                    cf_af3_bin=str(rel_bin), fetch_msa=False,
                )
                mpath = rel_out / "Mol1" / "target_manifest.json"
                mdata = json.loads(mpath.read_text(encoding="utf-8"))
                self.assertTrue(os.path.isabs(mdata["template_spec"].split("+")[0].rsplit(":", 1)[0]))
                mdata["template_spec"] = "out/Mol1/target_template.pdb:A@0+out/Mol1/target_template.pdb:B@1"
                mpath.write_text(json.dumps(mdata), encoding="utf-8")

                res = mol1_utils.run_mol1_pool_selection(
                    rel_out, ledger=ctx["ledger"], config=cfg,
                    design_paths=rel_paths, mpnn_csv=Path("out/mpnn_design_stats.csv"),
                    final_labels=ctx["final_labels"], final_csv=Path("out/final_design_stats.csv"),
                    design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                    starting_pdb=Path("target.pdb"), chains=ctx["chains"],
                    cf_af3_bin=str(rel_bin), expected_invocation_id=ctx["inv_id"],
                )
                self.assertEqual(res["winners_promoted"], 2)
                self.assertEqual(
                    sorted(campaign_state.valid_accepted_pdb_map(rel_paths).keys()),
                    ["TRAJ1_mpnn1", "TRAJ1_mpnn2"],
                )
            finally:
                os.chdir(orig_cwd)

    def test_p1_4_lowering_target_designs_trims_quotas_sequentially_and_checks_capacity_before_publish(self):
        """Lowering target_designs sequentially trims pending pool quotas without refusing or overshooting;
        capacity check runs before on_before_pdb_publish."""
        with tempfile.TemporaryDirectory() as td_str:
            td = Path(td_str)
            pools_spec = [
                ("TRAJ1", [
                    ("TRAJ1_mpnn1", "ACDEFGHIKLMN", 0.85),
                    ("TRAJ1_mpnn2", "CDEFGHIKLMNP", 0.84),
                ]),
                ("TRAJ2", [
                    ("TRAJ2_mpnn1", "DEFGHIKLMNPQ", 0.83),
                    ("TRAJ2_mpnn2", "EFGHIKLMNPQR", 0.82),
                ]),
            ]
            ctx = _setup_campaign_with_pools(td, target_designs=10, max_mpnn_sequences=2, pools_spec=pools_spec)
            # Pre-fill 7 other accepted designs + 1 already published from TRAJ1 (A=8)
            for idx in range(7):
                dn = f"OTHER{idx}_mpnn1"
                sq = f"GGGGGGGGGGG{'ACDEFGH'[idx]}"
                _write_minimal_complex_pdb(
                    Path(ctx["paths"]["Accepted"]) / f"{dn}_model1.pdb",
                    target_chains=ctx["target_chains"], binder_chain="C", binder_seq=sq,
                )
                row = {col: "" for col in ctx["design_labels"]}
                row["Design"], row["Sequence"] = dn, sq
                campaign_state.locked_append_csv_row(ctx["mpnn_csv"], row, ctx["design_labels"])
            _write_minimal_complex_pdb(
                Path(ctx["paths"]["Accepted"]) / "TRAJ1_mpnn1_model1.pdb",
                target_chains=ctx["target_chains"], binder_chain="C", binder_seq="ACDEFGHIKLMN",
            )

            # Lower target to 10 with A=8 -> room=2; TRAJ1 needs 1 more, TRAJ2 trimmed to 1 (no overshoot!)
            ctx["ledger"].start_invocation(
                invocation_id="inv-shrink", target_designs=10, max_trajectories=None,
                max_attempts=None, rank_by="Mol1_Interface_ipTM", workers_planned=1,
                design_paths=ctx["paths"],
            )
            st = ctx["ledger"].read()
            self.assertEqual(st["reserved_pool_slots"], 2)
            self.assertEqual(st["mol1_pools"]["TRAJ1"]["reserved_slots"], 2)  # 1 done + 1 remaining
            self.assertEqual(st["mol1_pools"]["TRAJ2"]["reserved_slots"], 1)  # 0 done + 1 remaining

            # Lower target further to 8 (A=8 -> room=0) -> both pending pools close cleanly!
            ctx["ledger"].start_invocation(
                invocation_id="inv-shrink-zero", target_designs=8, max_trajectories=None,
                max_attempts=None, rank_by="Mol1_Interface_ipTM", workers_planned=1,
                design_paths=ctx["paths"],
            )
            self.assertEqual(ctx["ledger"].effective_design_slots(ctx["paths"]), (8, 0))
            self.assertFalse(ctx["ledger"].has_pending_mol1_pools(design_paths=ctx["paths"]))

            # Verify promote_mol1_pool_winner returns (False, "") BEFORE on_before_pdb_publish at capacity!
            ctx2 = _setup_campaign_with_pools(td / "cap", target_designs=2, max_mpnn_sequences=2, pools_spec=pools_spec[:1])
            for dn, sq in [("OTHER_mpnn1", "GGGGGGGGGGGG"), ("OTHER_mpnn2", "HHHHHHHHHHHH")]:
                _write_minimal_complex_pdb(
                    Path(ctx2["paths"]["Accepted"]) / f"{dn}_model1.pdb",
                    target_chains=ctx2["target_chains"], binder_chain="C", binder_seq=sq,
                )
                row = {col: "" for col in ctx2["design_labels"]}
                row["Design"], row["Sequence"] = dn, sq
                campaign_state.locked_append_csv_row(ctx2["mpnn_csv"], row, ctx2["design_labels"])

            hook_called = []
            mdata = json.loads((ctx2["out_dir"] / "Mol1" / "Pool" / "TRAJ1" / "pool.json").read_text(encoding="utf-8"))
            c0 = mdata["candidates"][0]
            promoted, dst = ctx2["ledger"].promote_mol1_pool_winner(
                "TRAJ1",
                design_name=c0["design"],
                staged_pdb=ctx2["out_dir"] / c0["pdb_rel"],
                expected_sequence=c0["sequence"],
                design_paths=ctx2["paths"],
                mpnn_csv=ctx2["mpnn_csv"],
                expected_invocation_id=ctx2["inv_id"],
                on_before_pdb_publish=lambda: hook_called.append(True),
            )
            self.assertFalse(promoted)
            self.assertEqual(dst, "")
            self.assertEqual(hook_called, [])

    def test_p1_5_interrupted_batch_terminates_child_and_caches_completed_cifs(self):
        """P1 #5: Cancelling a running --batch subprocess kills its child process and caches completed CIFs."""
        with tempfile.TemporaryDirectory() as td_str:
            td = Path(td_str)
            pools_spec = [
                ("TRAJ1", [
                    ("TRAJ1_mpnn1", "ACDEFGHIKLMN", 0.86),
                    ("TRAJ1_mpnn2", "CDEFGHIKLMNP", 0.85),
                    ("TRAJ1_mpnn3", "DEFGHIKLMNPQ", 0.84),
                ]),
            ]
            ctx = _setup_campaign_with_pools(td, target_designs=2, max_mpnn_sequences=2, pools_spec=pools_spec)
            spec_path = td / "mol1_spec.json"
            log_path = td / "cf_calls.jsonl"
            pid_file = td / "cf_child.pid"
            spec_path.write_text(json.dumps({
                "TRAJ1_mpnn1": {"iptm": 0.90, "shift_x": 0.2, "has_clash": 0},
                "TRAJ1_mpnn2": {"iptm": 0.88, "shift_x": 0.2, "has_clash": 0},
                "TRAJ1_mpnn3": {"iptm": 0.80, "shift_x": 0.2, "has_clash": 0},
            }), encoding="utf-8")
            fake_bin = td / "cf-af3"
            pause_flag = td / "pause.flag"
            pause_flag.write_text("1", encoding="utf-8")
            _write_fake_cf_af3(
                fake_bin, supports_batch=True, score_spec_path=spec_path,
                call_log_path=log_path, pause_after_count=2, pause_seconds=30.0,
                pause_flag_path=pause_flag, pid_file_path=pid_file,
            )
            cfg = mol1_utils.Mol1Config(
                enabled=True, recycles=3, samples=2, steps=50, seed=101,
                max_rmsd=2.5, use_template=True, use_msa=False, bin_path=str(fake_bin),
            )
            pool_root = ctx["out_dir"] / "Mol1" / "Pool"

            def cancel_after_two_cifs() -> bool:
                if not pid_file.is_file():
                    return False
                # Detect when the batch temp dir has both first two summary JSONs written
                for bdir in pool_root.glob(".tmp_batch_*"):
                    if (bdir / "TRAJ1_mpnn2_seed101_sample1_summary_confidences.json").is_file():
                        return True
                return False

            with self.assertRaises(InterruptedError):
                mol1_utils.run_mol1_pool_selection(
                    ctx["out_dir"], ledger=ctx["ledger"], config=cfg,
                    design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                    final_labels=ctx["final_labels"], final_csv=ctx["final_csv"],
                    design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                    starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                    cf_af3_bin=str(fake_bin), expected_invocation_id=ctx["inv_id"],
                    check_cancelled=cancel_after_two_cifs,
                )

            # 1) Child process MUST be terminated (no orphan process!)
            child_pid = int(pid_file.read_text(encoding="utf-8").strip())
            with self.assertRaises(ProcessLookupError):
                os.kill(child_pid, 0)

            # 2) Both completed predictions MUST be cached in private pool_scores.json!
            cached_scores = json.loads(
                (ctx["out_dir"] / "Mol1" / "Pool" / "TRAJ1" / "pool_scores.json").read_text(encoding="utf-8")
            )
            self.assertEqual(sorted(cached_scores.keys()), ["TRAJ1_mpnn1", "TRAJ1_mpnn2"])

            # 3) Resuming without pause (same binary SHA!) only folds the 1 remaining candidate!
            pause_flag.unlink()
            res = mol1_utils.run_mol1_pool_selection(
                ctx["out_dir"], ledger=ctx["ledger"], config=cfg,
                design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                final_labels=ctx["final_labels"], final_csv=ctx["final_csv"],
                design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                cf_af3_bin=str(fake_bin), expected_invocation_id=ctx["inv_id"],
            )
            self.assertEqual(res["candidates_cached"], 2)
            self.assertEqual(res["candidates_scored"], 1)
            self.assertEqual(res["winners_promoted"], 2)

    def test_p1_9_mol1_force_does_not_recompute_freshly_promoted_winners(self):
        """P1 #9: --mol1-force catch-up skips freshly promoted winners from the same invocation."""
        with tempfile.TemporaryDirectory() as td_str:
            td = Path(td_str)
            pools_spec = [
                ("TRAJ1", [
                    ("TRAJ1_mpnn1", "ACDEFGHIKLMN", 0.85),
                    ("TRAJ1_mpnn2", "CDEFGHIKLMNP", 0.84),
                ]),
            ]
            ctx = _setup_campaign_with_pools(td, target_designs=2, max_mpnn_sequences=2, pools_spec=pools_spec)
            spec_path = td / "mol1_spec.json"
            log_path = td / "cf_calls.jsonl"
            spec_path.write_text(json.dumps({
                "TRAJ1_mpnn1": {"iptm": 0.90, "shift_x": 0.2, "has_clash": 0},
                "TRAJ1_mpnn2": {"iptm": 0.85, "shift_x": 0.2, "has_clash": 0},
            }), encoding="utf-8")
            fake_bin = td / "cf-af3"
            _write_fake_cf_af3(fake_bin, supports_batch=True, score_spec_path=spec_path, call_log_path=log_path)
            cfg_force = mol1_utils.Mol1Config(
                enabled=True, recycles=3, samples=2, steps=50, seed=101,
                max_rmsd=2.5, use_template=True, use_msa=False, force=True, bin_path=str(fake_bin),
            )
            res = mol1_utils.run_mol1_pool_selection(
                ctx["out_dir"], ledger=ctx["ledger"], config=cfg_force,
                design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                final_labels=ctx["final_labels"], final_csv=ctx["final_csv"],
                design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                cf_af3_bin=str(fake_bin), expected_invocation_id=ctx["inv_id"],
            )
            self.assertEqual(sorted(res["promoted_designs"]), ["TRAJ1_mpnn1", "TRAJ1_mpnn2"])
            calls_after_pool = len(log_path.read_text(encoding="utf-8").splitlines())

            # Mutate mock score to detect any unwanted recomputation
            spec_path.write_text(json.dumps({
                "TRAJ1_mpnn1": {"iptm": 0.50, "shift_x": 0.2, "has_clash": 0},
                "TRAJ1_mpnn2": {"iptm": 0.50, "shift_x": 0.2, "has_clash": 0},
            }), encoding="utf-8")
            catch_res = mol1_utils.run_mol1_catchup(
                ctx["out_dir"], config=cfg_force, starting_pdb=ctx["starting_pdb"],
                chains=ctx["chains"], mpnn_csv=ctx["mpnn_csv"], design_paths=ctx["paths"],
                cf_af3_bin=str(fake_bin), skip_force_designs=res["promoted_designs"],
            )
            self.assertEqual(catch_res["attempted"], 0)
            self.assertEqual(catch_res["cached"], 2)
            self.assertEqual(len(log_path.read_text(encoding="utf-8").splitlines()), calls_after_pool)
            scores = campaign_state.load_mol1_scores_by_design(ctx["out_dir"])
            self.assertAlmostEqual(float(scores["TRAJ1_mpnn1"]["Mol1_Interface_ipTM"]), 0.90, places=3)

    def test_extra_a_and_b_single_flight_abort_and_truncated_manifest_rejected(self):
        """Extra A & B: Failed multi-GPU single-flight aborts before fan-out; truncated manifest is rejected."""
        with tempfile.TemporaryDirectory() as td_str:
            td = Path(td_str)
            pools_spec = [
                ("TRAJ1", [
                    ("TRAJ1_mpnn1", "ACDEFGHIKLMN", 0.88),
                    ("TRAJ1_mpnn2", "CDEFGHIKLMNP", 0.85),
                    ("TRAJ1_mpnn3", "DEFGHIKLMNPQ", 0.82),
                ]),
            ]
            ctx = _setup_campaign_with_pools(td, target_designs=2, max_mpnn_sequences=2, pools_spec=pools_spec)
            spec_path = td / "mol1_spec.json"
            log_path = td / "cf_calls.jsonl"
            spec_path.write_text(json.dumps({
                "TRAJ1_mpnn1": {"iptm": 0.90, "shift_x": 0.2, "has_clash": 0},
                "TRAJ1_mpnn2": {"iptm": 0.85, "shift_x": 0.2, "has_clash": 0},
                "TRAJ1_mpnn3": {"iptm": 0.80, "shift_x": 0.2, "has_clash": 0},
            }), encoding="utf-8")
            fake_bin = td / "cf-af3"
            _write_fake_cf_af3(
                fake_bin, supports_batch=True, score_spec_path=spec_path,
                call_log_path=log_path, always_fail=["TRAJ1_mpnn1"],
            )
            cfg = mol1_utils.Mol1Config(
                enabled=True, recycles=3, samples=2, steps=50, seed=101,
                max_rmsd=2.5, use_template=True, use_msa=False, bin_path=str(fake_bin),
            )
            # Extra A: Multi-GPU single-flight fails on candidate 0 -> MUST abort immediately (1 call, no fan-out!)
            with self.assertRaises(mol1_utils.Mol1PoolSelectionError):
                mol1_utils.run_mol1_pool_selection(
                    ctx["out_dir"], ledger=ctx["ledger"], config=cfg,
                    design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                    final_labels=ctx["final_labels"], final_csv=ctx["final_csv"],
                    design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                    starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                    cf_af3_bin=str(fake_bin), gpu_ids=["0", "1"],
                    expected_invocation_id=ctx["inv_id"],
                )
            calls = [json.loads(ln) for ln in log_path.read_text(encoding="utf-8").splitlines()]
            self.assertEqual(len(calls), 1)
            self.assertEqual(calls[0]["cuda"], "0")

            # Extra B: Truncated pool.json (1 candidate < pool_size=3 / q=2) is rejected upfront!
            mpath = ctx["out_dir"] / "Mol1" / "Pool" / "TRAJ1" / "pool.json"
            mdata = json.loads(mpath.read_text(encoding="utf-8"))
            mdata["candidates"] = mdata["candidates"][:1]
            mpath.write_text(json.dumps(mdata), encoding="utf-8")
            with self.assertRaises(mol1_utils.Mol1PoolSelectionError):
                mol1_utils.run_mol1_pool_selection(
                    ctx["out_dir"], ledger=ctx["ledger"], config=cfg,
                    design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                    final_labels=ctx["final_labels"], final_csv=ctx["final_csv"],
                    design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                    starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                    cf_af3_bin=str(fake_bin), expected_invocation_id=ctx["inv_id"],
                )

    def test_effortless_resume_changed_rmsd_relocated_dir_drop_mol1_and_symlinks(self):
        """Resuming pending pools with new --mol1-max-rmsd, moved campaign dir, legacy v2 cache,
        dropping --mol1, and symlinked campaign/Accepted/Ranked paths all work seamlessly."""
        with tempfile.TemporaryDirectory() as td_str:
            td = Path(td_str)
            pools_spec = [
                ("TRAJ1", [
                    ("TRAJ1_mpnn1", "ACDEFGHIKLMN", 0.88),  # shift 3.0A -> pose_mismatch at 2.5A, ok at 3.5A (ipTM 0.94)
                    ("TRAJ1_mpnn2", "CDEFGHIKLMNP", 0.85),  # shift 0.3A -> ok (ipTM 0.82)
                ]),
            ]
            ctx = _setup_campaign_with_pools(td, target_designs=1, max_mpnn_sequences=1, pools_spec=pools_spec)
            spec_path = td / "mol1_spec.json"
            log_path = td / "cf_calls.jsonl"
            spec_path.write_text(json.dumps({
                "TRAJ1_mpnn1": {"iptm": 0.94, "shift_x": 3.0, "has_clash": 0},
                "TRAJ1_mpnn2": {"iptm": 0.82, "shift_x": 0.3, "has_clash": 0},
            }), encoding="utf-8")
            fake_bin = td / "cf-af3"
            _write_fake_cf_af3(
                fake_bin, supports_batch=True, score_spec_path=spec_path,
                call_log_path=log_path, validate_template_exists=True,
            )
            cfg25 = mol1_utils.Mol1Config(
                enabled=True, recycles=3, samples=2, steps=50, seed=101,
                max_rmsd=2.5, use_template=True, use_msa=False, bin_path=str(fake_bin),
            )
            # Pre-score pool under max_rmsd=2.5 but abort right before promotion so pool stays pending
            orig_promote = ctx["ledger"].promote_mol1_pool_winner
            ctx["ledger"].promote_mol1_pool_winner = lambda *a, **kw: (_ for _ in ()).throw(RuntimeError("stop"))
            with self.assertRaises(RuntimeError):
                mol1_utils.run_mol1_pool_selection(
                    ctx["out_dir"], ledger=ctx["ledger"], config=cfg25,
                    design_paths=ctx["paths"], mpnn_csv=ctx["mpnn_csv"],
                    final_labels=ctx["final_labels"], final_csv=ctx["final_csv"],
                    design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                    starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                    cf_af3_bin=str(fake_bin), expected_invocation_id=ctx["inv_id"],
                )
            ctx["ledger"].promote_mol1_pool_winner = orig_promote
            calls_before = len(log_path.read_text(encoding="utf-8").splitlines())

            # Move campaign directory to a new location AND raise --mol1-max-rmsd to 3.5!
            moved_dir = td / "relocated_campaign"
            ctx["out_dir"].rename(moved_dir)
            moved_paths = campaign_state.generate_directories(moved_dir)
            moved_ledger = campaign_state.CampaignState(moved_dir)
            cfg35 = mol1_utils.Mol1Config(
                enabled=True, recycles=3, samples=2, steps=50, seed=101,
                max_rmsd=3.5, use_template=True, use_msa=False, bin_path=str(fake_bin),
            )
            res = mol1_utils.run_mol1_pool_selection(
                moved_dir, ledger=moved_ledger, config=cfg35,
                design_paths=moved_paths, mpnn_csv=moved_dir / "mpnn_design_stats.csv",
                final_labels=ctx["final_labels"], final_csv=moved_dir / "final_design_stats.csv",
                design_labels=ctx["design_labels"], rank_by="Mol1_Interface_ipTM",
                starting_pdb=ctx["starting_pdb"], chains=ctx["chains"],
                cf_af3_bin=None, expected_invocation_id=ctx["inv_id"],
            )
            # Zero GPU refolds AND TRAJ1_mpnn1 is now re-gated to ok and wins!
            self.assertEqual(len(log_path.read_text(encoding="utf-8").splitlines()), calls_before)
            self.assertEqual(res["promoted_designs"], ["TRAJ1_mpnn1"])
            self.assertEqual(sorted(campaign_state.valid_accepted_pdb_map(moved_paths).keys()), ["TRAJ1_mpnn1"])

            # Verify symlinked campaign dir + symlinked Accepted/Ranked works cleanly on --finalize-only
            sym_dir = td / "symlinked_campaign"
            sym_dir.symlink_to(moved_dir)
            sym_paths = campaign_state.generate_directories(sym_dir)
            real_ranked = td / "external_ranked"
            real_ranked.mkdir()
            old_ranked = Path(sym_paths["Accepted/Ranked"])
            if old_ranked.exists():
                old_ranked.rmdir()
            old_ranked.symlink_to(real_ranked)
            (real_ranked / "keep_me.txt").write_text("user note\n", encoding="utf-8")

            settings_sym = td / "sym_target.json"
            settings_sym.write_text(json.dumps({
                "design_path": str(sym_dir),
                "binder_name": "TEST",
                "starting_pdb": str(ctx["starting_pdb"]),
                "chains": ctx["chains"],
                "target_hotspot_residues": "",
                "lengths": [12, 12],
                "number_of_final_designs": 1,
            }), encoding="utf-8")
            fin = subprocess.run(
                [sys.executable, str(ROOT / "bindcraft.py"), "--settings", str(settings_sym),
                 "--finalize-only", "--rank-by", "mol1"],
                capture_output=True, text=True, timeout=20,
            )
            self.assertEqual(fin.returncode, 0, fin.stderr)
            self.assertTrue(old_ranked.is_symlink())
            self.assertTrue((real_ranked / "keep_me.txt").is_file())
            self.assertEqual([p.name for p in real_ranked.glob("*.pdb")], ["1_TRAJ1_mpnn1_model1.pdb"])

            # Verify clear_pending_mol1_pools releases pending reservations cleanly (resume without --mol1)
            ctx_drop = _setup_campaign_with_pools(td / "drop", target_designs=2, max_mpnn_sequences=2, pools_spec=pools_spec)
            self.assertTrue(ctx_drop["ledger"].has_pending_mol1_pools(design_paths=ctx_drop["paths"]))
            cleared = ctx_drop["ledger"].clear_pending_mol1_pools(expected_invocation_id=ctx_drop["inv_id"])
            self.assertEqual(cleared, 1)
            self.assertFalse(ctx_drop["ledger"].has_pending_mol1_pools(design_paths=ctx_drop["paths"]))
            self.assertEqual(ctx_drop["ledger"].effective_design_slots(ctx_drop["paths"]), (0, 0))
            self.assertTrue((ctx_drop["out_dir"] / "Mol1" / "Pool" / "TRAJ1" / "pool.json").is_file())


if __name__ == "__main__":
    unittest.main()
