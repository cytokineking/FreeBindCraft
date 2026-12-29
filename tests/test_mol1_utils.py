# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

from __future__ import annotations

import http.server
import io
import json
import math
import os
from pathlib import Path
import sys
import tarfile
import tempfile
import threading
import unittest
import bindcraft_stdlib
import csv
import filecmp
import stat
import subprocess

REPO_ROOT = Path(__file__).resolve().parents[1]

mol1_utils = bindcraft_stdlib.load_mol1_utils(repo_root=REPO_ROOT)

_AA1_TO_AA3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}

def make_helix_coords(n: int, *, offset: tuple[float, float, float] = (0.0, 0.0, 0.0)) -> list[tuple[float, float, float]]:
    ox, oy, oz = offset
    return [
        (ox + 2.3 * math.cos(i * 1.75), oy + 2.3 * math.sin(i * 1.75), oz + 1.5 * i)
        for i in range(n)
    ]

_BB_OFFSETS: tuple[tuple[str, str, tuple[float, float, float]], ...] = (
    ("N", "N", (-1.20, -0.40, -0.50)),
    ("CA", "C", (0.00, 0.00, 0.00)),
    ("C", "C", (1.20, 0.30, 0.50)),
    ("O", "O", (1.20, 1.40, 0.70)),
)

def write_pdb(
    path: Path,
    chains: list[tuple[str, str, list[tuple[float, float, float]]]],
    *,
    resname_overrides: dict[tuple[str, int], tuple[str, str]] | None = None,
) -> Path:
    """Write a minimal valid multi-chain PDB (N, CA, C, O backbone) with optional overrides."""
    overrides = resname_overrides or {}
    lines: list[str] = []
    serial = 1
    for cid, seq, coords in chains:
        for idx, (aa, (x, y, z)) in enumerate(zip(seq, coords), start=1):
            rec_type, resname = overrides.get((cid, idx), ("ATOM", _AA1_TO_AA3[aa]))
            for aname, elem, (dx, dy, dz) in _BB_OFFSETS:
                lines.append(
                    f"{rec_type:<6s}{serial:5d}  {aname:<3s} {resname:>3s} {cid:1s}{idx:4d}    "
                    f"{x + dx:8.3f}{y + dy:8.3f}{z + dz:8.3f}  1.00 50.00           {elem}\n"
                )
                serial += 1
        lines.append(f"TER   {serial:5d}\n")
        serial += 1
    lines.append("END\n")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(lines), encoding="utf-8")
    return path

def write_cif(
    path: Path,
    chains: list[tuple[str, str, list[tuple[float, float, float]]]],
) -> Path:
    """Write a minimal valid mmCIF (N, CA, C, O backbone) with ``_atom_site`` loop."""
    lines = [
        "data_mol1",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_asym_id",
        "_atom_site.pdbx_PDB_model_num",
    ]
    serial = 1
    for cid, seq, coords in chains:
        for idx, (aa, (x, y, z)) in enumerate(zip(seq, coords), start=1):
            r3 = _AA1_TO_AA3[aa]
            for aname, elem, (dx, dy, dz) in _BB_OFFSETS:
                lines.append(
                    f"ATOM {serial} {elem} {aname} . {r3} {cid} {idx} "
                    f"{x + dx:.3f} {y + dy:.3f} {z + dz:.3f} 1.00 85.00 {idx} {cid} 1"
                )
                serial += 1
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path

def write_summary_json(
    path: Path,
    *,
    pair_iptms: list[float],
    iptm: float = 0.80,
    ptm: float = 0.85,
    pae_min: float = 2.1,
    binder_plddt: float = 88.5,
    has_clash: object = 0,
    ranking_score: float = 0.81,
) -> Path:
    n_t = len(pair_iptms)
    n_tot = n_t + 1
    mat = [[0.9 if i == j else 0.5 for j in range(n_tot)] for i in range(n_tot)]
    pae = [[1.0 if i == j else 5.0 for j in range(n_tot)] for i in range(n_tot)]
    for t, v in enumerate(pair_iptms):
        mat[n_t][t] = v
        mat[t][n_t] = v
        pae[n_t][t] = pae_min + 0.2 * t
        pae[t][n_t] = pae_min + 0.2 * t
    payload = {
        "iptm": iptm,
        "ptm": ptm,
        "chain_iptm": [0.75] * n_t + [sum(pair_iptms) / n_t],
        "chain_pair_iptm": mat,
        "chain_pair_pae_min": pae,
        "chain_plddt": [90.0] * n_t + [binder_plddt],
        "has_clash": has_clash,
        "ranking_score": ranking_score,
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path

class _MockColabFoldHandler(http.server.BaseHTTPRequestHandler):
    requests_seen: list[tuple[str, str]] = []
    fail_mode: bool = False
    include_env: bool = True

    def log_message(self, format, *args):
        return

    def do_POST(self):
        length = int(self.headers.get("Content-Length", "0"))
        body = self.rfile.read(length).decode("utf-8", errors="replace")
        self.__class__.requests_seen.append((self.path, body))
        if self.__class__.fail_mode:
            self.send_response(503)
            self.end_headers()
            return
        import urllib.parse
        form = urllib.parse.parse_qs(body)
        q_text = (form.get("q") or [""])[0]
        queries: list[tuple[str, str]] = []
        cur_id: str | None = None
        cur_parts: list[str] = []
        for raw_ln in q_text.splitlines():
            ln = raw_ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if cur_id is not None:
                    queries.append((cur_id, "".join(cur_parts)))
                cur_id = ln[1:].strip()
                cur_parts = []
            else:
                cur_parts.append(ln)
        if cur_id is not None:
            queries.append((cur_id, "".join(cur_parts)))
        self.server.ticket_queries["tk1"] = queries
        self.send_response(200)
        self.end_headers()
        self.wfile.write(json.dumps({"id": "tk1", "status": "COMPLETE"}).encode("utf-8"))

    def do_GET(self):
        if self.path.startswith("/ticket/"):
            self.send_response(200)
            self.end_headers()
            self.wfile.write(json.dumps({"id": "tk1", "status": "COMPLETE"}).encode("utf-8"))
            return
        if self.path.startswith("/result/download/"):
            queries = self.server.ticket_queries.get("tk1") or [("101", "ACDEFGHIKLMNPQRSTVWY")]
            files = [("uniref.a3m", "UniRef100_A")]
            if self.__class__.include_env:
                files.append(("bfd.mgnify30.metaeuk30.smag30.a3m", "MGYP_B"))
            buf = io.BytesIO()
            with tarfile.open(fileobj=buf, mode="w:gz") as tf:
                for fname, hit_id in files:
                    blocks = [f">{qid}\n{seq}\n>{hit_id}_{qid}\n{seq}\n\0" for qid, seq in queries]
                    data = "".join(blocks).encode("utf-8")
                    info = tarfile.TarInfo(name=fname)
                    info.size = len(data)
                    tf.addfile(info, io.BytesIO(data))
            payload = buf.getvalue()
            self.send_response(200)
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)
            return
        self.send_response(404)
        self.end_headers()

contracts = bindcraft_stdlib.load_contracts(repo_root=REPO_ROOT)

campaign_state = bindcraft_stdlib.load_campaign_state(repo_root=REPO_ROOT)

def _seed_campaign(
    root: Path,
    designs: list[tuple[str, str, float, float]],
) -> tuple[dict[str, str], Path, Path, list[str], list[str]]:
    dpaths = campaign_state.generate_directories(root)
    _t_labels, d_labels, f_labels = campaign_state.generate_dataframe_labels()
    mpnn_csv = root / "mpnn_design_stats.csv"
    final_csv = root / "final_design_stats.csv"

    with mpnn_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(d_labels)
        for idx, (dname, seq, iptm, ipsae) in enumerate(designs, start=1):
            row = {col: "" for col in d_labels}
            row.update({
                "Design": dname,
                "Sequence": seq,
                "Length": str(len(seq)),
                "Average_i_pTM": f"{iptm:.4f}",
                "Average_ipSAE": f"{ipsae:.4f}",
            })
            w.writerow([row[c] for c in d_labels])
            pdb_path = Path(dpaths["Accepted"]) / f"{dname}_model1.pdb"
            pdb_path.write_text(f"ATOM      1  CA  ALA A   1       {idx}.000   0.000   0.000  1.00 50.00           C\nEND\n", encoding="utf-8")
    return dpaths, mpnn_csv, final_csv, d_labels, f_labels

def _write_mol1_scores(root: Path, entries: list[dict[str, str]]) -> None:
    for e in entries:
        row = {col: "" for col in mol1_utils.MOL1_LEDGER_COLUMNS}
        row.update(e)
        mol1_utils.upsert_mol1_score_row(root, row)

def _read_final_rows(final_csv: Path) -> tuple[list[str], list[dict[str, str]]]:
    with final_csv.open("r", encoding="utf-8", newline="") as fh:
        r = csv.DictReader(fh)
        return list(r.fieldnames or []), list(r)

ROOT = Path(__file__).resolve().parents[1]

def _write_minimal_complex_pdb(
    path: Path,
    *,
    target_chains: list[tuple[str, str]],
    binder_chain: str,
    binder_seq: str,
    binder_shift_x: float = 0.0,
) -> None:
    """Write a minimal valid multi-chain PDB (N, CA, C, O backbone) for target + binder."""
    aa3 = {
        "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
        "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
        "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
        "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
    }
    bb_offsets = (
        ("N", "N", -1.20, -0.40, -0.50),
        ("CA", "C", 0.00, 0.00, 0.00),
        ("C", "C", 1.20, 0.30, 0.50),
        ("O", "O", 1.20, 1.40, 0.70),
    )
    lines: list[str] = []
    atom_id = 1
    z_off = 0.0
    for ch, seq in target_chains:
        for i, aa in enumerate(seq, start=1):
            x = float(i) * 3.8
            y = 1.5 * ((i % 3) - 1)
            z = z_off + 0.7 * (i % 2)
            for aname, elem, dx, dy, dz in bb_offsets:
                lines.append(
                    f"ATOM  {atom_id:5d}  {aname:<3s} {aa3[aa]} {ch}{i:4d}    "
                    f"{x + dx:8.3f}{y + dy:8.3f}{z + dz:8.3f}  1.00 90.00           {elem}"
                )
                atom_id += 1
        z_off += 12.0
    for i, aa in enumerate(binder_seq, start=1):
        x = float(i) * 3.8 + binder_shift_x
        y = 3.5 + 1.2 * ((i % 3) - 1)
        z = 0.0 + 0.5 * (i % 2)
        for aname, elem, dx, dy, dz in bb_offsets:
            lines.append(
                f"ATOM  {atom_id:5d}  {aname:<3s} {aa3[aa]} {binder_chain}{i:4d}    "
                f"{x + dx:8.3f}{y + dy:8.3f}{z + dz:8.3f}  1.00 90.00           {elem}"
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
) -> None:
    """Create a fake ``cf-af3`` executable supporting ``--batch`` and single-item runs."""
    script = f"""#!{sys.executable}
import json, os, sys
from pathlib import Path

SPEC_PATH = Path({str(score_spec_path)!r})
LOG_PATH = Path({str(call_log_path)!r})
SUPPORTS_BATCH = {bool(supports_batch)!r}
FAIL_ONCE_IN_BATCH = set({list(fail_once_in_batch or [])!r})
ALWAYS_FAIL = set({list(always_fail or [])!r})
AA3 = {{"A":"ALA","C":"CYS","D":"ASP","E":"GLU","F":"PHE","G":"GLY","H":"HIS","I":"ILE","K":"LYS","L":"LEU","M":"MET","N":"ASN","P":"PRO","Q":"GLN","R":"ARG","S":"SER","T":"THR","V":"VAL","W":"TRP","Y":"TYR"}}

if "--help" in sys.argv:
    print("cf-af3 fake: --model=mol1 --sequence=... --recycles=N --samples=N --out=FILE" + (" --batch=FILE" if SUPPORTS_BATCH else ""))
    sys.exit(0)

with LOG_PATH.open("a", encoding="utf-8") as lf:
    lf.write(json.dumps({{"argv": sys.argv[1:], "cuda": os.environ.get("CUDA_VISIBLE_DEVICES")}}) + "\\n")

spec = json.loads(SPEC_PATH.read_text(encoding="utf-8"))

def write_cif(out_cif: Path, seqs: list[str], shift_x: float):
    lines = ["data_fake", "loop_", "_atom_site.group_PDB", "_atom_site.id", "_atom_site.type_symbol",
             "_atom_site.label_atom_id", "_atom_site.label_comp_id", "_atom_site.label_asym_id",
             "_atom_site.label_seq_id", "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z",
             "_atom_site.B_iso_or_equiv", "_atom_site.auth_asym_id"]
    bb = (("N","N",-1.2,-0.4,-0.5), ("CA","C",0.0,0.0,0.0), ("C","C",1.2,0.3,0.5), ("O","O",1.2,1.4,0.7))
    aid, z_off = 1, 0.0
    for c_idx, seq in enumerate(seqs):
        ch, is_b = chr(ord("A") + c_idx), (c_idx == len(seqs) - 1)
        for i, aa in enumerate(seq, start=1):
            x = float(i) * 3.8 + (shift_x if is_b else 0.0)
            y = (3.5 + 1.2 * ((i % 3) - 1)) if is_b else (1.5 * ((i % 3) - 1))
            z = (0.5 * (i % 2)) if is_b else (z_off + 0.7 * (i % 2))
            for an, el, dx, dy, dz in bb:
                lines.append(f"ATOM {{aid}} {{el}} {{an}} {{AA3[aa]}} {{ch}} {{i}} {{x+dx:.3f}} {{y+dy:.3f}} {{z+dz:.3f}} 90.0 {{ch}}")
                aid += 1
        if not is_b:
            z_off += 12.0
    out_cif.parent.mkdir(parents=True, exist_ok=True)
    out_cif.write_text("\\n".join(lines) + "\\n", encoding="utf-8")

def emit_design(out_cif: Path, seq_str: str, samples: int, seed: int):
    if out_cif.stem in ALWAYS_FAIL:
        return False
    cfg = spec.get(out_cif.stem) or {{"iptm": 0.75, "shift_x": 0.2, "has_clash": 0}}
    seqs = [s for s in seq_str.split(":") if s]
    n_ch, iptm = len(seqs), float(cfg.get("iptm", 0.75))
    write_cif(out_cif, seqs, float(cfg.get("shift_x", 0.2)))
    cp = [[0.85] * n_ch for _ in range(n_ch)]
    for t in range(n_ch - 1):
        cp[n_ch - 1][t] = cp[t][n_ch - 1] = iptm
    summary = {{"iptm": iptm, "ptm": 0.85, "ranking_score": iptm, "has_clash": int(cfg.get("has_clash", 0)),
               "chain_iptm": [0.85] * (n_ch - 1) + [iptm], "chain_pair_iptm": cp,
               "chain_pair_pae_min": [[2.0] * n_ch for _ in range(n_ch)], "binder_plddt": 0.90}}
    stem = out_cif.with_suffix("")
    Path(f"{{stem}}_summary_confidences.json").write_text(json.dumps(summary), encoding="utf-8")
    for k in range(samples):
        Path(f"{{stem}}_seed{{seed}}_sample{{k}}_summary_confidences.json").write_text(json.dumps(summary), encoding="utf-8")
    return True

args_map = {{t.split("=", 1)[0]: t.split("=", 1)[1] for t in sys.argv[1:] if "=" in t and t.startswith("--")}}
samples, seed = int(args_map.get("--samples", "5")), int(args_map.get("--seed", "101"))
if "--batch" in args_map:
    if not SUPPORTS_BATCH:
        sys.exit(2)
    had_err = False
    for raw in Path(args_map["--batch"]).read_text(encoding="utf-8").splitlines():
        if not raw.strip():
            continue
        parts = raw.split()
        out_cif = Path(parts[0])
        lmap = {{p.split("=", 1)[0]: p.split("=", 1)[1] for p in parts[1:] if "=" in p}}
        if out_cif.stem in FAIL_ONCE_IN_BATCH or not emit_design(out_cif, lmap["--sequence"], samples, seed):
            had_err = True
    sys.exit(1 if had_err else 0)
sys.exit(0 if emit_design(Path(args_map["--out"]), args_map["--sequence"], samples, seed) else 1)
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

def _rot_axis(
    pts: list[tuple[float, float, float]],
    *,
    angle_deg: float,
    axis: str = "z",
    pivot: tuple[float, float, float] = (0.0, 0.0, 0.0),
    shift: tuple[float, float, float] = (0.0, 0.0, 0.0),
) -> list[tuple[float, float, float]]:
    rad = math.radians(angle_deg)
    c, s = math.cos(rad), math.sin(rad)
    px, py, pz = pivot
    sx, sy, sz = shift
    out: list[tuple[float, float, float]] = []
    for x, y, z in pts:
        dx, dy, dz = x - px, y - py, z - pz
        if axis == "x":
            rx, ry, rz = dx, c * dy - s * dz, s * dy + c * dz
        elif axis == "y":
            rx, ry, rz = c * dx + s * dz, dy, -s * dx + c * dz
        else:
            rx, ry, rz = c * dx - s * dy, s * dx + c * dy, dz
        out.append((rx + px + sx, ry + py + sy, rz + pz + sz))
    return out

def _write_exact_atoms_pdb(
    path: Path,
    chains: list[tuple[str, str, list[list[tuple[str, str, tuple[float, float, float]]]]]],
) -> Path:
    lines: list[str] = []
    serial = 1
    for cid, seq, res_atoms in chains:
        for idx, (aa, atoms) in enumerate(zip(seq, res_atoms), start=1):
            r3 = _AA1_TO_AA3[aa]
            for aname, elem, (x, y, z) in atoms:
                lines.append(
                    f"ATOM  {serial:5d}  {aname:<3s} {r3:>3s} {cid:1s}{idx:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 50.00           {elem:>2s}\n"
                )
                serial += 1
        lines.append(f"TER   {serial:5d}\n")
        serial += 1
    lines.append("END\n")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(lines), encoding="utf-8")
    return path

def _write_exact_atoms_cif(
    path: Path,
    chains: list[tuple[str, str, list[list[tuple[str, str, tuple[float, float, float]]]]]],
) -> Path:
    lines = [
        "data_mol1",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_asym_id",
        "_atom_site.pdbx_PDB_model_num",
    ]
    serial = 1
    for cid, seq, res_atoms in chains:
        for idx, (aa, atoms) in enumerate(zip(seq, res_atoms), start=1):
            r3 = _AA1_TO_AA3[aa]
            for aname, elem, (x, y, z) in atoms:
                lines.append(
                    f"ATOM {serial} {elem} {aname} . {r3} {cid} {idx} "
                    f"{x:.3f} {y:.3f} {z:.3f} 1.00 85.00 {idx} {cid} 1"
                )
                serial += 1
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path

def _bb_from_ca(ca_list: list[tuple[float, float, float]]) -> list[list[tuple[str, str, tuple[float, float, float]]]]:
    return [
        [(aname, elem, (x + dx, y + dy, z + dz)) for aname, elem, (dx, dy, dz) in _BB_OFFSETS]
        for x, y, z in ca_list
    ]

def _transform_res_atoms(
    res_atoms: list[list[tuple[str, str, tuple[float, float, float]]]],
    fn,
) -> list[list[tuple[str, str, tuple[float, float, float]]]]:
    out = []
    for atoms in res_atoms:
        coords = fn([xyz for _, _, xyz in atoms])
        out.append([(aname, elem, c) for (aname, elem, _), c in zip(atoms, coords)])
    return out

class TestMol1StructureAndRmsd(unittest.TestCase):
    def test_hetatm_mse_and_protonation_aliases_align_zero_rmsd(self):
        """P0 regression: crystal PDBs with HETATM MSE and Amber HID/CYX must NOT cause pose_mismatch."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            t_seq = "MCHDEKACDEFGHIKLMNPQ"
            b_seq = "ACDEFGHIKLMNPQRSTVWY"
            t_pts = make_helix_coords(len(t_seq), offset=(0.0, 0.0, 0.0))
            b_pts = make_helix_coords(len(b_seq), offset=(15.0, 5.0, 0.0))

            # Starting crystal PDB uses HETATM MSE, ATOM HID, ATOM CYX, ATOM ASH, ATOM GLH, ATOM LYN
            start_pdb = write_pdb(
                root / "target.pdb",
                [("A", t_seq, t_pts)],
                resname_overrides={
                    ("A", 1): ("HETATM", "MSE"),
                    ("A", 2): ("ATOM", "CYX"),
                    ("A", 3): ("ATOM", "HID"),
                    ("A", 4): ("ATOM", "ASH"),
                    ("A", 5): ("ATOM", "GLH"),
                    ("A", 6): ("ATOM", "LYN"),
                },
            )
            cfg = mol1_utils.Mol1Config(enabled=True, use_msa=False)
            manifest = mol1_utils.prepare_mol1_target(root / "run", start_pdb, "A", cfg, fetch_msa=False)
            self.assertEqual(manifest["target_seqs"], [t_seq])

            # Accepted PDB has canonical MET/CYS/HIS/ASP/GLU/LYS from ColabDesign/OpenMM/tmol
            acc_pdb = write_pdb(root / "acc.pdb", [("A", t_seq, t_pts), ("B", b_seq, b_pts)])
            pred_cif = write_cif(root / "pred.cif", [("A", t_seq, t_pts), ("B", b_seq, b_pts)])
            rmsd, reason = mol1_utils.compute_target_aligned_binder_rmsd(
                acc_pdb, pred_cif, manifest["target_seqs"], b_seq, return_reason=True
            )
            self.assertIsNone(reason)
            self.assertIsNotNone(rmsd)
            self.assertAlmostEqual(rmsd, 0.0, places=3)

class TestMol1PredictionParsingAndRegate(unittest.TestCase):
    def test_null_has_clash_and_out_of_range_iptm_are_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cif = root / "d1.cif"
            cif.write_text("data_x\n", encoding="utf-8")
            write_summary_json(root / "d1_summary_confidences.json", pair_iptms=[0.85], has_clash=None)
            with self.assertRaisesRegex(ValueError, "has_clash"):
                mol1_utils.parse_mol1_prediction(cif, num_target_chains=1, n_samples=1, max_rmsd=2.5, rmsd=1.0)

            write_summary_json(root / "d1_summary_confidences.json", pair_iptms=[1.5], has_clash=0)
            with self.assertRaisesRegex(ValueError, "chain_pair_iptm"):
                mol1_utils.parse_mol1_prediction(cif, num_target_chains=1, n_samples=1, max_rmsd=2.5, rmsd=1.0)

    def test_lossless_rmsd_prevents_rounding_flip_on_regate(self):
        """P0 regression: 2.5004 A iB-RMSD at cutoff 2.5 must remain pose_mismatch after CSV round-trip."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cif = root / "d1.cif"
            cif.write_text("data_x\n", encoding="utf-8")
            write_summary_json(root / "d1_summary_confidences.json", pair_iptms=[0.91], has_clash=0)
            pm = mol1_utils.Mol1PoseMetrics(
                pose_rmsd=2.5004,
                ib_rmsd=2.5004,
                epitope_rmsd=0.45,
                fnat=0.85,
                contact_precision=0.82,
                ref_contacts=20,
                interface_supported=True,
            )
            metrics = mol1_utils.parse_mol1_prediction(
                cif, num_target_chains=1, n_samples=1, max_rmsd=2.5, pose_metrics=pm
            )
            self.assertEqual(metrics["Mol1_Status"], "pose_mismatch")
            row = {col: "" for col in mol1_utils.MOL1_LEDGER_COLUMNS}
            row.update({"Design": "d1", "Sequence": "ACDEF", "Mol1_Max_RMSD": "2.5", **metrics})
            mol1_utils.upsert_mol1_score_row(root, row)

            # Re-gating at the exact same 2.5 cutoff MUST NOT flip 2.5004 -> ok!
            st_same = mol1_utils.regate_mol1_scores_offline(root, max_rmsd=2.5)
            self.assertEqual(st_same["pose_mismatch"], 1)
            self.assertEqual(st_same["ok"], 0)
            # Loosening cutoff to 2.6 flips it cleanly to ok.
            st_loose = mol1_utils.regate_mol1_scores_offline(root, max_rmsd=2.6)
            self.assertEqual(st_loose["ok"], 1)

class TestMol1HttpMsaAndInlineGate(unittest.TestCase):
    def test_pure_stdlib_http_msa_client_batches_chains_strips_dup_query_and_handles_uniref_only(self):
        _MockColabFoldHandler.requests_seen = []
        _MockColabFoldHandler.fail_mode = False
        _MockColabFoldHandler.include_env = True
        server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _MockColabFoldHandler)
        server.ticket_queries = {}
        port = server.server_address[1]
        t = threading.Thread(target=server.serve_forever, daemon=True)
        t.start()
        try:
            with tempfile.TemporaryDirectory() as td:
                root = Path(td)
                seq_a = "ACDEFGHIKLMNPQRSTVWY"
                seq_b = "WYTPSQRNMLKIHGFEDCAK"
                short_pep = "VLDFAPPGA"  # 9 aa (< 15 aa -> single-seq, NEVER sent)
                pdb = write_pdb(
                    root / "pmhc.pdb",
                    [
                        ("A", seq_a, make_helix_coords(len(seq_a))),
                        ("B", seq_a, make_helix_coords(len(seq_a), offset=(20.0, 0.0, 0.0))),
                        ("D", seq_b, make_helix_coords(len(seq_b), offset=(40.0, 0.0, 0.0))),
                        ("C", short_pep, make_helix_coords(len(short_pep), offset=(60.0, 0.0, 0.0))),
                    ],
                )
                cfg = mol1_utils.Mol1Config(
                    enabled=True, use_msa=True, msa_server=f"http://127.0.0.1:{port}"
                )
                manifest = mol1_utils.prepare_mol1_target(root / "run", pdb, "A,B,D,C", cfg, fetch_msa=True)
                # ONE batched API ticket for both distinct long chains A and D; B deduped; C skipped!
                self.assertEqual(len(_MockColabFoldHandler.requests_seen), 1)
                self.assertEqual(manifest["msa_files"][0], manifest["msa_files"][1])
                self.assertNotEqual(manifest["msa_files"][0], manifest["msa_files"][2])
                self.assertEqual(manifest["msa_files"][3], "")
                a3m_a = (root / "run" / "Mol1" / manifest["msa_files"][0]).read_text(encoding="utf-8")
                a3m_d = (root / "run" / "Mol1" / manifest["msa_files"][2]).read_text(encoding="utf-8")
                self.assertIn("UniRef100_A_101", a3m_a)
                self.assertIn("MGYP_B_101", a3m_a)
                self.assertEqual(a3m_a.count(">101\n"), 1)  # Duplicate env query header stripped!
                self.assertIn("UniRef100_A_102", a3m_d)
                self.assertIn("MGYP_B_102", a3m_d)
                self.assertEqual(a3m_d.count(">102\n"), 1)

                # UniRef-only custom server (no environmental A3M in tarball) must succeed cleanly!
                _MockColabFoldHandler.include_env = False
                a3m_uniref_only = mol1_utils.fetch_colabfold_msa_http(
                    seq_a, msa_server=f"http://127.0.0.1:{port}"
                )
                self.assertIn("UniRef100_A_101", a3m_uniref_only)
                self.assertNotIn("MGYP_B", a3m_uniref_only)
        finally:
            _MockColabFoldHandler.include_env = True
            server.shutdown()
            server.server_close()

class TestMol1RankingAndProvenance(unittest.TestCase):
    def test_strict_4_tier_ordering_pose_disqualification_and_reversibility(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            dpaths, mpnn_csv, final_csv, d_labels, f_labels = _seed_campaign(
                root,
                [
                    ("d_ok_low", "ACDEF", 0.60, 0.55),
                    ("d_ok_high", "GHIKL", 0.70, 0.82),
                    ("d_unverified", "DEFGH", 0.75, 0.72),
                    ("d_pose_bad", "MNPQR", 0.92, 0.88),
                    ("d_clash", "STVWY", 0.95, 0.91),
                    ("d_failed", "AAAAA", 0.85, 0.70),
                    ("d_unscored", "CCCCC", 0.90, 0.75),
                ],
            )
            _write_mol1_scores(
                root,
                [
                    {"Design": "d_ok_low", "Sequence": "ACDEF", "Mol1_Status": "ok", "Mol1_Pose_Pass": "1",
                     "Mol1_Interface_ipTM": "0.8100", "Mol1_Best_Interface_ipTM": "0.8400", "Mol1_Binder_RMSD": "1.2", "Mol1_has_clash": "0"},
                    {"Design": "d_ok_high", "Sequence": "GHIKL", "Mol1_Status": "ok", "Mol1_Pose_Pass": "1",
                     "Mol1_Interface_ipTM": "0.8800", "Mol1_Best_Interface_ipTM": "0.9000", "Mol1_Binder_RMSD": "0.9", "Mol1_has_clash": "0"},
                    # High ipTM (0.96) but unverified pose -> Tier 1 strictly below ok and strictly above pose_mismatch!
                    {"Design": "d_unverified", "Sequence": "DEFGH", "Mol1_Status": "unverified_pose", "Mol1_Pose_Pass": "",
                     "Mol1_Interface_ipTM": "0.9600", "Mol1_Best_Interface_ipTM": "0.9700", "Mol1_Binder_RMSD": "0.5", "Mol1_has_clash": "0"},
                    # High ipTM (0.97) but bad pose -> strictly Tier 2 below Tier 0 ok and Tier 1 unverified_pose!
                    {"Design": "d_pose_bad", "Sequence": "MNPQR", "Mol1_Status": "pose_mismatch", "Mol1_Pose_Pass": "0",
                     "Mol1_Interface_ipTM": "0.9700", "Mol1_Best_Interface_ipTM": "0.9800", "Mol1_Binder_RMSD": "6.5", "Mol1_has_clash": "0"},
                    # Clash -> Tier 2 sub-tier 1 strictly behind pose_mismatch
                    {"Design": "d_clash", "Sequence": "STVWY", "Mol1_Status": "clash", "Mol1_Pose_Pass": "1",
                     "Mol1_Interface_ipTM": "0.9900", "Mol1_Best_Interface_ipTM": "0.9900", "Mol1_Binder_RMSD": "0.8", "Mol1_has_clash": "1"},
                    {"Design": "d_failed", "Sequence": "AAAAA", "Mol1_Status": "failed", "Mol1_Pose_Pass": ""},
                ],
            )

            res = campaign_state.finalize_ranked_outputs(
                dpaths, mpnn_csv, f_labels, final_csv,
                {"zip_animations": False, "zip_plots": False},
                {"number_of_final_designs": 7},
                d_labels, rank_by="mol1",
            )
            self.assertEqual(res["mol1_ok_designs"], 2)
            header, rows = _read_final_rows(final_csv)
            for col in contracts.MOL1_SCORE_COLUMNS:
                self.assertIn(col, header)
            self.assertEqual(
                [r["Design"] for r in rows],
                ["d_ok_high", "d_ok_low", "d_unverified", "d_pose_bad", "d_clash", "d_unscored", "d_failed"],
            )
            # Byte-identical ranked PDBs matching Accepted/
            validated = campaign_state.validate_ranked_inventory(
                output_dir=root, final_csv=final_csv, ranked_dir=Path(dpaths["Accepted/Ranked"]),
                accepted_dir=Path(dpaths["Accepted"]), target_designs=7, require_goal=True,
            )
            self.assertEqual(validated, 7)
            for rank_idx, row in enumerate(rows, start=1):
                d = row["Design"]
                self.assertTrue(
                    filecmp.cmp(
                        Path(dpaths["Accepted"]) / f"{d}_model1.pdb",
                        Path(dpaths["Accepted/Ranked"]) / f"{rank_idx}_{d}_model1.pdb",
                        shallow=False,
                    )
                )

            # Reversible switch back to AF2 i_pTM and ipSAE preserves Mol1_* columns!
            campaign_state.finalize_ranked_outputs(
                dpaths, mpnn_csv, f_labels, final_csv,
                {"zip_animations": False, "zip_plots": False},
                {"number_of_final_designs": 7},
                d_labels, rank_by="i_pTM",
            )
            _, rows_iptm = _read_final_rows(final_csv)
            self.assertEqual(rows_iptm[0]["Design"], "d_clash")
            self.assertEqual(rows_iptm[0]["Mol1_Status"], "clash")

            campaign_state.finalize_ranked_outputs(
                dpaths, mpnn_csv, f_labels, final_csv,
                {"zip_animations": False, "zip_plots": False},
                {"number_of_final_designs": 7},
                d_labels, rank_by="ipSAE",
            )
            _, rows_ipsae = _read_final_rows(final_csv)
            self.assertEqual(rows_ipsae[0]["Design"], "d_clash")

    def test_sequence_mismatch_prevents_stale_mol1_score_join(self):
        """P0 regression: historical Mol-1 row with different Sequence must NOT attach to current design."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            dpaths, mpnn_csv, final_csv, d_labels, f_labels = _seed_campaign(
                root, [("d1", "NEWSEQ", 0.80, 0.70)]
            )
            _write_mol1_scores(
                root,
                [{"Design": "d1", "Sequence": "OLDSEQ", "Mol1_Status": "ok", "Mol1_Pose_Pass": "1",
                  "Mol1_Interface_ipTM": "0.9500", "Mol1_Binder_RMSD": "0.8", "Mol1_has_clash": "0"}],
            )
            res = campaign_state.finalize_ranked_outputs(
                dpaths, mpnn_csv, f_labels, final_csv,
                {"zip_animations": False, "zip_plots": False},
                {"number_of_final_designs": 1},
                d_labels, rank_by="mol1",
            )
            self.assertEqual(res["mol1_ok_designs"], 0)
            _, rows = _read_final_rows(final_csv)
            self.assertEqual(rows[0]["Mol1_Status"], "")
            self.assertEqual(rows[0]["Mol1_Interface_ipTM"], "")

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
            empty_weights = td / "empty_weights"
            empty_weights.mkdir()
            cfg = mol1_utils.Mol1Config(
                enabled=True, recycles=3, samples=2, steps=50, seed=101,
                max_rmsd=2.5, use_template=True, use_msa=False, bin_path=str(fake_bin),
                weights_dir=str(empty_weights),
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
            empty_weights = td / "empty_weights"
            empty_weights.mkdir()
            cfg = mol1_utils.Mol1Config(
                enabled=True, recycles=3, samples=2, steps=50, seed=101,
                max_rmsd=2.5, use_template=True, use_msa=False, bin_path=str(fake_bin),
                weights_dir=str(empty_weights),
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

class TestInterfacePoseGateGeometry(unittest.TestCase):
    def test_hinge_tilt_passes_despite_large_global_rmsd_and_cdr_remodel_fails(self):
        """Core biological rationale:
        1) Distal hinge / flexible tail with global Binder_RMSD > 3.5 A still passes interface gate!
        2) Framework-anchored interface remodeling with low global Binder_RMSD < 2.0 A is REJECTED!
        """
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # 20-aa target + 40-aa binder (residues 0..11 form interface, 12..39 extend far distally along +Y)
            t_seq = "ACDEFGHIKLMNPQRSTVWY"
            b_seq = "WYTPSQRNMLKIHGFEDCAKWYTPSQRNMLKIHGFEDCAK"
            t_ca = make_helix_coords(len(t_seq), offset=(0.0, 0.0, 0.0))
            b_iface_ca = make_helix_coords(12, offset=(0.0, 7.0, 0.0))
            b_distal_ca = [
                (0.0 + 2.3 * math.cos(i * 1.75), 14.0 + 2.2 * i + 2.3 * math.sin(i * 1.75), 18.0 + 0.3 * i)
                for i in range(28)
            ]
            b_ca_ref = b_iface_ca + b_distal_ca

            t_atoms = _bb_from_ca(t_ca)
            b_atoms_ref = _bb_from_ca(b_ca_ref)
            acc_pdb = _write_exact_atoms_pdb(root / "ref.pdb", [("A", t_seq, t_atoms), ("B", b_seq, b_atoms_ref)])

            # Case 1: Rigid 12-degree hinge rotation of the binder around the interface centroid
            # -> distal tail swings > 6 A (global Binder_RMSD > 4 A), while interface stays < 2.0 A & Fnat >= 0.50!
            iface_pivot = (
                sum(p[0] for p in b_iface_ca) / len(b_iface_ca),
                sum(p[1] for p in b_iface_ca) / len(b_iface_ca),
                sum(p[2] for p in b_iface_ca) / len(b_iface_ca),
            )
            b_atoms_hinge = _transform_res_atoms(
                b_atoms_ref, lambda pts: _rot_axis(pts, angle_deg=12.0, axis="x", pivot=iface_pivot)
            )
            cif_hinge = _write_exact_atoms_cif(root / "hinge.cif", [("A", t_seq, t_atoms), ("B", b_seq, b_atoms_hinge)])
            m_hinge = mol1_utils.evaluate_mol1_pose(acc_pdb, cif_hinge, [t_seq], b_seq)
            self.assertTrue(m_hinge.interface_supported)
            self.assertGreater(m_hinge.pose_rmsd, 3.5)  # global CA RMSD would have falsely rejected!
            self.assertLessEqual(m_hinge.ib_rmsd, 2.5)
            self.assertGreaterEqual(m_hinge.fnat, 0.5)
            self.assertLessEqual(m_hinge.epitope_rmsd, 2.5)
            pp, st = mol1_utils.classify_mol1_state(has_clash=0, pose_metrics=m_hinge)
            self.assertEqual((pp, st), (1, "ok"))

            # Case 2: Framework-anchored interface remodeling: distal 28 aa stay fixed (low global RMSD),
            # while the 12 interface residues shift +4.5 A in X!
            b_atoms_remodel = (
                _transform_res_atoms(b_atoms_ref[:12], lambda pts: [(x + 4.5, y, z) for x, y, z in pts])
                + b_atoms_ref[12:]
            )
            cif_remodel = _write_exact_atoms_cif(
                root / "remodel.cif", [("A", t_seq, t_atoms), ("B", b_seq, b_atoms_remodel)]
            )
            m_remodel = mol1_utils.evaluate_mol1_pose(acc_pdb, cif_remodel, [t_seq], b_seq)
            self.assertTrue(m_remodel.interface_supported)
            self.assertLess(m_remodel.pose_rmsd, 2.5)  # global CA RMSD would have falsely accepted!
            self.assertGreater(m_remodel.ib_rmsd, 3.5)
            pp2, st2 = mol1_utils.classify_mol1_state(has_clash=0, pose_metrics=m_remodel)
            self.assertEqual((pp2, st2), (0, "pose_mismatch"))

if __name__ == "__main__":
    unittest.main()
