# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Core behavioral & P0 regression tests for ``functions/mol1_utils.py``."""
from __future__ import annotations

import gzip
import http.server
import io
import json
import math
import os
from pathlib import Path
import stat
import sys
import tarfile
import tempfile
import threading
import unittest
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import bindcraft_stdlib

mol1_utils = bindcraft_stdlib.load_mol1_utils(repo_root=REPO_ROOT)
contracts = bindcraft_stdlib.load_contracts(repo_root=REPO_ROOT)
campaign_state = bindcraft_stdlib.load_campaign_state(repo_root=REPO_ROOT)

_AA1_TO_AA3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}


# ---------------------------------------------------------------------------
# Shared lightweight fixtures (reused by test_mol1_ranking & test_mol1_integration)
# ---------------------------------------------------------------------------

def make_helix_coords(n: int, *, offset: tuple[float, float, float] = (0.0, 0.0, 0.0)) -> list[tuple[float, float, float]]:
    ox, oy, oz = offset
    return [
        (ox + 2.3 * math.cos(i * 1.75), oy + 2.3 * math.sin(i * 1.75), oz + 1.5 * i)
        for i in range(n)
    ]


def write_pdb(
    path: Path,
    chains: list[tuple[str, str, list[tuple[float, float, float]]]],
    *,
    resname_overrides: dict[tuple[str, int], tuple[str, str]] | None = None,
) -> Path:
    """Write a minimal valid multi-chain PDB with optional (record_type, resname) overrides."""
    overrides = resname_overrides or {}
    lines: list[str] = []
    serial = 1
    for cid, seq, coords in chains:
        for idx, (aa, (x, y, z)) in enumerate(zip(seq, coords), start=1):
            rec_type, resname = overrides.get((cid, idx), ("ATOM", _AA1_TO_AA3[aa]))
            lines.append(
                f"{rec_type:<6s}{serial:5d}  CA  {resname:>3s} {cid:1s}{idx:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 50.00           C\n"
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
    """Write a minimal valid mmCIF with ``_atom_site`` loop."""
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
            lines.append(
                f"ATOM {serial} C CA . {r3} {cid} {idx} {x:.3f} {y:.3f} {z:.3f} 1.00 85.00 {idx} {cid} 1"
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


def write_fake_cf_af3(
    path: Path,
    *,
    mode: str = "ok",
    binder_shift: tuple[float, float, float] = (0.0, 0.0, 0.0),
    sample_iptms: list[float] | None = None,
    has_clash: int = 0,
    log_file: Path | None = None,
    sleep_s: float = 0.0,
) -> Path:
    """Write a small fake ``cf-af3`` executable exercising real subprocess execution."""
    script = f"""#!{sys.executable}
import json, math, os, sys, time
from pathlib import Path

args = sys.argv[1:]
if "--help" in args or "-h" in args:
    print("cf-af3 usage: --model=mol1 --sequence=... --recycles=N --steps=N --samples=N --out=...")
    sys.exit(0)

log_path = {str(log_file)!r}
if log_path:
    with open(log_path, "a", encoding="utf-8") as lf:
        lf.write(json.dumps({{"argv": args, "cuda": os.environ.get("CUDA_VISIBLE_DEVICES")}}) + "\\n")

if {sleep_s!r} > 0:
    time.sleep({sleep_s!r})

mode = {mode!r}
if mode == "fail":
    sys.stderr.write("simulated cf-af3 fatal CUDA kernel error\\n")
    sys.exit(1)
if mode == "mem_refusal":
    sys.stderr.write("Error: insufficient GPU memory for requested budget\\n")
    sys.exit(1)

opts = {{}}
for a in args:
    if a.startswith("--") and "=" in a:
        k, v = a[2:].split("=", 1)
        opts[k] = v

seqs = opts["sequence"].split(":")
out_cif = Path(opts["out"])
n_samples = int(opts.get("samples", "1"))
stem = out_cif.with_suffix("")
aa3 = {{"A":"ALA","R":"ARG","N":"ASN","D":"ASP","C":"CYS","Q":"GLN","E":"GLU","G":"GLY",
        "H":"HIS","I":"ILE","L":"LEU","K":"LYS","M":"MET","F":"PHE","P":"PRO","S":"SER",
        "T":"THR","W":"TRP","Y":"TYR","V":"VAL"}}

def helix(n, ox, oy, oz):
    return [(ox + 2.3 * math.cos(i * 1.75), oy + 2.3 * math.sin(i * 1.75), oz + 1.5 * i) for i in range(n)]

lines = [
    "data_fake", "loop_",
    "_atom_site.group_PDB", "_atom_site.id", "_atom_site.type_symbol",
    "_atom_site.label_atom_id", "_atom_site.label_alt_id", "_atom_site.label_comp_id",
    "_atom_site.label_asym_id", "_atom_site.label_seq_id",
    "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z",
    "_atom_site.occupancy", "_atom_site.B_iso_or_equiv",
    "_atom_site.auth_seq_id", "_atom_site.auth_asym_id", "_atom_site.pdbx_PDB_model_num",
]
sx, sy, sz = {binder_shift!r}
serial = 1
for ci, s in enumerate(seqs):
    cid = chr(ord("A") + ci)
    if ci < len(seqs) - 1:
        pts = helix(len(s), ci * 20.0, 0.0, 0.0)
    else:
        pts = helix(len(s), 15.0 + sx, 5.0 + sy, sz)
    for ri, (aa, (x, y, z)) in enumerate(zip(s, pts), start=1):
        lines.append(f"ATOM {{serial}} C CA . {{aa3[aa]}} {{cid}} {{ri}} {{x:.3f}} {{y:.3f}} {{z:.3f}} 1.00 88.00 {{ri}} {{cid}} 1")
        serial += 1
out_cif.parent.mkdir(parents=True, exist_ok=True)
out_cif.write_text("\\n".join(lines) + "\\n", encoding="utf-8")

n_t = len(seqs) - 1
n_tot = len(seqs)
iptms = {sample_iptms!r} or [0.86] * n_samples
if len(iptms) < n_samples:
    iptms = (iptms * n_samples)[:n_samples]

def write_sum(p, val):
    mat = [[0.9 if i == j else 0.4 for j in range(n_tot)] for i in range(n_tot)]
    pae = [[1.0 if i == j else 4.0 for j in range(n_tot)] for i in range(n_tot)]
    for t in range(n_t):
        v = val if t == 0 else max(0.05, val - 0.3)
        mat[n_t][t] = mat[t][n_t] = v
        pae[n_t][t] = pae[t][n_t] = 1.8
    p.write_text(json.dumps({{
        "iptm": val, "ptm": 0.88, "chain_iptm": [0.75]*n_t + [val],
        "chain_pair_iptm": mat, "chain_pair_pae_min": pae,
        "chain_plddt": [91.0]*n_t + [89.0], "has_clash": {has_clash!r},
        "ranking_score": 0.8 * val + 0.2 * 0.88,
    }}), encoding="utf-8")

write_sum(Path(f"{{stem}}_summary_confidences.json"), max(iptms))
emit_count = 1 if mode == "partial_samples" else n_samples
for k in range(emit_count):
    write_sum(Path(f"{{stem}}_sample{{k}}_summary_confidences.json"), iptms[k])
"""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(script, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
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


# ---------------------------------------------------------------------------
# Unit & P0 regression tests
# ---------------------------------------------------------------------------

class TestMol1ConfigAndPreflight(unittest.TestCase):
    def test_disabled_config_ignores_invalid_mol1_env_vars(self):
        cfg = mol1_utils.resolve_mol1_config(
            {"mol1": False, "rank_by": "i_pTM"},
            env={"BINDCRAFT_MOL1_INLINE": "totally_invalid", "BINDCRAFT_MOL1_MSA_SERVER": "ftp://bad"},
        )
        self.assertFalse(cfg.enabled)

    def test_enabled_config_resolves_defaults_and_abs_weights_dir(self):
        with tempfile.TemporaryDirectory() as td:
            rel_w = os.path.relpath(td, os.getcwd())
            cfg = mol1_utils.resolve_mol1_config(
                {"mol1": True, "mol1_weights_dir": rel_w},
                env={},
            )
            self.assertTrue(cfg.enabled)
            self.assertEqual(cfg.recycles, 19)
            self.assertEqual(cfg.samples, 5)
            self.assertEqual(cfg.steps, 200)
            self.assertEqual(cfg.max_rmsd, 2.5)
            self.assertTrue(os.path.isabs(cfg.weights_dir))
            self.assertEqual(Path(cfg.weights_dir).resolve(), Path(td).resolve())

    def test_preflight_rejects_unrelated_zero_exit_executable(self):
        with tempfile.TemporaryDirectory() as td:
            fake_true = Path(td) / "not_cf_af3"
            fake_true.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            fake_true.chmod(0o755)
            cfg = mol1_utils.Mol1Config(enabled=True, bin_path=str(fake_true))
            with self.assertRaises(mol1_utils.Mol1UnavailableError):
                mol1_utils.preflight_mol1(cfg)

    def test_sanitize_url_strips_embedded_credentials(self):
        clean = mol1_utils.sanitize_url_for_display("https://alice:secret@msa.internal:8443/v1/")
        self.assertEqual(clean, "https://msa.internal:8443/v1")
        self.assertNotIn("secret", clean)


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

    def test_rigid_rotation_and_homomer_permutation(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            mono = "ACDEFGHIKLMNPQRSTVWY"
            binder = "WYTPSQRNMLKIHGFEDCAK"
            c0 = make_helix_coords(len(mono), offset=(0.0, 0.0, 0.0))
            c1 = make_helix_coords(len(mono), offset=(25.0, 0.0, 0.0))
            cb = make_helix_coords(len(binder), offset=(12.0, 10.0, 5.0))

            # Accepted PDB concatenates target chains into A, binder in B
            acc_pdb = write_pdb(root / "acc.pdb", [("A", mono + mono, c0 + c1), ("B", binder, cb)])
            # Predicted CIF swaps homomer target chain order (A <-> B) and translates + rotates
            def _rot90_z(pts):
                return [(-y + 10.0, x - 3.0, z + 7.0) for x, y, z in pts]
            pred_cif = write_cif(
                root / "pred.cif",
                [("A", mono, _rot90_z(c1)), ("B", mono, _rot90_z(c0)), ("C", binder, _rot90_z(cb))],
            )
            rmsd = mol1_utils.compute_target_aligned_binder_rmsd(acc_pdb, pred_cif, [mono, mono], binder)
            self.assertIsNotNone(rmsd)
            self.assertLess(rmsd, 1e-3)

    def test_five_chain_target_lazy_homomer_permutation(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            s_dup = "ACDEFGHIKLMNPQRSTVWY"
            s_u1 = "CCCCCCCCCCDDDDDDDDDD"
            s_u2 = "EEEEEEEEEEFFFFFFFFFF"
            s_u3 = "GGGGGGGGGGHHHHHHHHHH"
            binder = "WYTPSQRNMLKIHGFEDCAK"
            seqs = [s_dup, s_u1, s_u2, s_u3, s_dup]
            coords = [make_helix_coords(len(s), offset=(20.0 * i, 0.0, 0.0)) for i, s in enumerate(seqs)]
            cb = make_helix_coords(len(binder), offset=(15.0, 12.0, 4.0))
            acc_pdb = write_pdb(
                root / "acc.pdb",
                [("A", "".join(seqs), [pt for c in coords for pt in c]), ("B", binder, cb)],
            )
            # Swap chains 0 and 4 in a 5-chain target (previously skipped by n_target <= 4 cap).
            pred_cif = write_cif(
                root / "pred.cif",
                [
                    ("A", s_dup, coords[4]),
                    ("B", s_u1, coords[1]),
                    ("C", s_u2, coords[2]),
                    ("D", s_u3, coords[3]),
                    ("E", s_dup, coords[0]),
                    ("F", binder, cb),
                ],
            )
            rmsd = mol1_utils.compute_target_aligned_binder_rmsd(acc_pdb, pred_cif, seqs, binder)
            self.assertIsNotNone(rmsd)
            self.assertLess(rmsd, 1e-3)

    def test_missing_rmsd_marks_failed_even_when_gate_disabled(self):
        st, p = mol1_utils._evaluate_mol1_gate(has_clash=0, rmsd=None, max_rmsd=0.0)
        self.assertEqual((st, p), ("failed", "0"))


class TestMol1PredictionParsingAndRegate(unittest.TestCase):
    def test_incomplete_sample_set_is_rejected(self):
        """P0 regression: 1/5 sample summaries must raise instead of silently qualifying."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cif = root / "d1.cif"
            cif.write_text("data_x\n", encoding="utf-8")
            write_summary_json(root / "d1_summary_confidences.json", pair_iptms=[0.90])
            write_summary_json(root / "d1_sample0_summary_confidences.json", pair_iptms=[0.90])
            with self.assertRaisesRegex(ValueError, "Incomplete sample summaries"):
                mol1_utils.parse_mol1_prediction(cif, num_target_chains=1, n_samples=5, max_rmsd=2.5, rmsd=1.0)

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
        """P0 regression: 2.5004 A at cutoff 2.5 must remain pose_mismatch after CSV round-trip."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cif = root / "d1.cif"
            cif.write_text("data_x\n", encoding="utf-8")
            write_summary_json(root / "d1_summary_confidences.json", pair_iptms=[0.91], has_clash=0)
            metrics = mol1_utils.parse_mol1_prediction(
                cif, num_target_chains=1, n_samples=1, max_rmsd=2.5, rmsd=2.5004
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

    def test_symmetrized_chain_pair_iptm_and_seeded_sample_fallback(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            cif = root / "d1.cif"
            cif.write_text("data_x\n", encoding="utf-8")
            payload = {
                "iptm": 0.85,
                "ptm": 0.88,
                "chain_iptm": [0.75, 0.85],
                "chain_pair_iptm": [[0.90, 0.90], [0.80, 0.90]],
                "chain_pair_pae_min": [[1.0, 2.0], [2.2, 1.0]],
                "chain_plddt": [90.0, 88.0],
                "has_clash": 0,
                "ranking_score": 0.856,
            }
            (root / "d1_summary_confidences.json").write_text(json.dumps(payload), encoding="utf-8")
            (root / "d1_seed101_sample0_summary_confidences.json").write_text(json.dumps(payload), encoding="utf-8")
            (root / "d1_seed101_sample1_summary_confidences.json").write_text(json.dumps(payload), encoding="utf-8")
            metrics = mol1_utils.parse_mol1_prediction(
                cif, num_target_chains=1, n_samples=2, max_rmsd=2.5, rmsd=1.2, seed=101
            )
            self.assertEqual(metrics["Mol1_Interface_ipTM"], "0.8500")
            self.assertEqual(metrics["Mol1_Status"], "ok")
            # Cache validation must also accept seeded sample summaries.
            row = {
                "Mol1_Status": "ok",
                "Sequence": "ACDEF",
                "Mol1_Prediction_Hash": "abc123",
                "Mol1_CIF": "predictions/d1.cif",
            }
            pred_dir = root / "Mol1" / "predictions"
            pred_dir.mkdir(parents=True)
            for name in (
                "d1.cif",
                "d1_summary_confidences.json",
                "d1_seed101_sample0_summary_confidences.json",
                "d1_seed101_sample1_summary_confidences.json",
            ):
                (pred_dir / name).write_text((root / name).read_text(encoding="utf-8"), encoding="utf-8")
            self.assertTrue(
                mol1_utils._is_valid_mol1_cache_entry(
                    row,
                    cif_path=pred_dir / "d1.cif",
                    sequence="ACDEF",
                    prediction_hash="abc123",
                    n_samples=2,
                    seed=101,
                )
            )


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

    def test_inline_gate_cuda_80gb_and_force_override_and_macos_live_ram(self):
        # 80 GB A100/H100 under default 0.85 cap leaves ~11.95 GiB free -> MUST pass (min 10.0 GiB)
        cfg = mol1_utils.Mol1Config(enabled=True, use_msa=True, inline_mode="auto")
        ok, cap, _ = mol1_utils.can_score_mol1_inline(cfg, platform_name="linux", free_vram_gib=11.95)
        self.assertTrue(ok)
        self.assertEqual(cap, 10)

        # BINDCRAFT_MOL1_INLINE=1 MUST be honored on CUDA too
        cfg_force = mol1_utils.Mol1Config(enabled=True, use_msa=True, inline_mode="1")
        ok_f, _, _ = mol1_utils.can_score_mol1_inline(cfg_force, platform_name="linux", free_vram_gib=4.0)
        self.assertTrue(ok_f)

        # Apple Silicon checks LIVE available unified RAM, not just static hw.memsize
        ok_busy, _, reason = mol1_utils.can_score_mol1_inline(
            cfg, platform_name="darwin", darwin_total_gib=64.0, darwin_avail_gib=8.0
        )
        self.assertFalse(ok_busy)
        self.assertIn("available", reason)
        ok_free, cap_mac, _ = mol1_utils.can_score_mol1_inline(
            cfg, platform_name="darwin", darwin_total_gib=64.0, darwin_avail_gib=28.0
        )
        self.assertTrue(ok_free)
        self.assertGreaterEqual(cap_mac, 20)

    def test_staged_rescoring_preserves_prior_good_outputs_and_enforces_timeout(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            t_seq = "ACDEFGHIKLMNPQRSTVWY"
            b_seq = "WYTPSQRNMLKIHGFEDCAK"
            t_pts = make_helix_coords(len(t_seq))
            b_pts = make_helix_coords(len(b_seq), offset=(15.0, 5.0, 0.0))
            start_pdb = write_pdb(root / "target.pdb", [("A", t_seq, t_pts)])
            acc_pdb = write_pdb(root / "run" / "Accepted" / "d1_model1.pdb", [("A", t_seq, t_pts), ("B", b_seq, b_pts)])

            good_bin = write_fake_cf_af3(root / "cf_ok", mode="ok", sample_iptms=[0.88, 0.90])
            cfg = mol1_utils.Mol1Config(enabled=True, use_msa=False, samples=2, bin_path=str(good_bin))
            manifest = mol1_utils.prepare_mol1_target(root / "run", start_pdb, "A", cfg, cf_af3_bin=str(good_bin), fetch_msa=False)
            res1 = mol1_utils.score_design_mol1(
                root / "run", design_name="d1", sequence=b_seq, accepted_pdb=acc_pdb,
                manifest=manifest, config=cfg, cf_af3_bin=str(good_bin),
            )
            self.assertEqual(res1["status"], "ok")
            pub_cif = root / "run" / "Mol1" / "predictions" / "d1.cif"
            orig_bytes = pub_cif.read_bytes()

            # Failed forced replacement must preserve prior valid CIF AND ledger row!
            bad_bin = write_fake_cf_af3(root / "cf_fail", mode="fail")
            cfg_force = mol1_utils.Mol1Config(enabled=True, use_msa=False, samples=2, force=True, bin_path=str(bad_bin))
            res2 = mol1_utils.score_design_mol1(
                root / "run", design_name="d1", sequence=b_seq, accepted_pdb=acc_pdb,
                manifest=manifest, config=cfg_force, cf_af3_bin=str(bad_bin),
            )
            self.assertEqual(res2["status"], "failed")
            self.assertIn("CUDA kernel error", str(res2["reason"]))
            self.assertEqual(pub_cif.read_bytes(), orig_bytes)
            ledger = campaign_state.load_mol1_scores_by_design(root / "run")
            self.assertEqual(ledger["d1"]["Mol1_Status"], "ok")

            # Hung subprocess must time out cleanly via process-group cleanup
            slow_bin = write_fake_cf_af3(root / "cf_slow", mode="ok", sleep_s=10.0)
            res3 = mol1_utils.score_design_mol1(
                root / "run", design_name="d2", sequence=b_seq, accepted_pdb=acc_pdb,
                manifest=manifest, config=cfg, cf_af3_bin=str(slow_bin), timeout_seconds=0.4,
            )
            self.assertEqual(res3["status"], "failed")
            self.assertIn("timed out", str(res3["reason"]))

    def test_legacy_v2_cache_hits_and_upgrades_in_place_to_v3(self):
        """v2.4-v2.6 campaigns with schema_version=2 manifests and v2 prediction hashes hit cache
        with zero GPU refolds and upgrade in-place to portable schema v3 hashes."""
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            run_dir = root / "run"
            t_seq = "ACDEFGHIKLMNPQRSTVWY"
            b_seq = "WYTPSQRNMLKIHGFEDCAK"
            t_pts = make_helix_coords(len(t_seq))
            b_pts = make_helix_coords(len(b_seq), offset=(15.0, 5.0, 0.0))
            start_pdb = write_pdb(root / "target.pdb", [("A", t_seq, t_pts)])
            acc_pdb = write_pdb(
                run_dir / "Accepted" / "d1_model1.pdb",
                [("A", t_seq, t_pts), ("B", b_seq, b_pts)],
            )
            mpnn_csv = run_dir / "mpnn_design_stats.csv"
            mpnn_csv.write_text(
                f"Design,Sequence,Average_i_pTM\nd1,{b_seq},0.85\n",
                encoding="utf-8",
            )

            # Seed normalized template and v2 prediction artifacts on disk.
            cfg = mol1_utils.Mol1Config(enabled=True, use_msa=False, samples=2, max_rmsd=2.5)
            chains_data = mol1_utils._extract_requested_target_chains(start_pdb, "A")
            tmpl_path = run_dir / "Mol1" / "templates" / "target_template.pdb"
            tmpl_chain_ids, tmpl_sha = mol1_utils._write_clean_target_template_pdb(chains_data, tmpl_path)

            legacy_fp = "legacy_cf_af3_build_fp_999"
            v2_hash = mol1_utils._compute_legacy_v2_prediction_hash(
                target_seqs=[t_seq],
                config=cfg,
                template_sha256=tmpl_sha,
                msa_sha256=[],
                cf_af3_fingerprint=legacy_fp,
            )
            v3_hash = mol1_utils.compute_mol1_prediction_hash(
                target_seqs=[t_seq],
                config=cfg,
                template_sha256=tmpl_sha,
                template_chain_ids=tmpl_chain_ids,
                msa_sha256=[],
            )
            self.assertNotEqual(v2_hash, v3_hash)

            manifest_v2 = {
                "schema_version": 2,
                "starting_pdb": str(start_pdb),
                "target_chains": ["A"],
                "template_chain_ids": tmpl_chain_ids,
                "target_seqs": [t_seq],
                "template_relpath": "templates/target_template.pdb",
                "template_spec": f"{tmpl_path}:A@0",
                "template_sha256": tmpl_sha,
                "use_template": True,
                "use_msa": False,
                "msa_server_display": "",
                "msa_files": [""],
                "msa_sha256": [""],
                "recycles": cfg.recycles,
                "samples": cfg.samples,
                "steps": cfg.steps,
                "seed": cfg.seed,
                "no_fp8": cfg.no_fp8,
                "max_rmsd": cfg.max_rmsd,
                "cf_af3_fingerprint": legacy_fp,
                "prediction_hash": v2_hash,
            }
            (run_dir / "Mol1" / "target_manifest.json").write_text(
                json.dumps(manifest_v2), encoding="utf-8"
            )

            pred_dir = run_dir / "Mol1" / "predictions"
            write_cif(pred_dir / "d1.cif", [("A", t_seq, t_pts), ("B", b_seq, b_pts)])
            write_summary_json(pred_dir / "d1_summary_confidences.json", pair_iptms=[0.89], has_clash=0)
            write_summary_json(pred_dir / "d1_sample0_summary_confidences.json", pair_iptms=[0.88], has_clash=0)
            write_summary_json(pred_dir / "d1_sample1_summary_confidences.json", pair_iptms=[0.90], has_clash=0)

            # Write a legacy v2.4-v2.6 CSV row (with Mol1_Accepted_SHA256 instead of Mol1_Accepted_Stat).
            v2_row = {col: "" for col in mol1_utils.MOL1_LEDGER_COLUMNS}
            v2_row.update(
                {
                    "Design": "d1",
                    "Sequence": b_seq,
                    "Mol1_Status": "ok",
                    "Mol1_Pose_Pass": "1",
                    "Mol1_Interface_ipTM": "0.8900",
                    "Mol1_Binder_RMSD": "0.0",
                    "Mol1_Max_RMSD": "2.5",
                    "Mol1_has_clash": "0",
                    "Mol1_Prediction_Hash": v2_hash,
                    "Mol1_CIF": "predictions/d1.cif",
                    "Mol1_Accepted_Stat": "",
                }
            )
            mol1_utils.upsert_mol1_score_row(run_dir, v2_row)

            # Use a failing cf-af3 binary so any unexpected GPU refold fails immediately.
            fail_bin = write_fake_cf_af3(root / "cf_fail_if_called", mode="fail")
            cfg_run = mol1_utils.Mol1Config(
                enabled=True, use_msa=False, samples=2, max_rmsd=2.5, bin_path=str(fail_bin)
            )
            summary = mol1_utils.run_mol1_catchup(
                run_dir,
                config=cfg_run,
                starting_pdb=start_pdb,
                chains="A",
                mpnn_csv=mpnn_csv,
                cf_af3_bin=str(fail_bin),
            )
            self.assertEqual(summary["attempted"], 0)
            self.assertEqual(summary["cached"], 1)
            self.assertEqual(summary["ok"], 1)
            self.assertEqual(summary["failed"], 0)

            # Ledger row upgraded in-place to portable schema v3 without touching target_manifest on a pure cache hit.
            ledger = campaign_state.load_mol1_scores_by_design(run_dir, full_rows=True)
            self.assertEqual(ledger["d1"]["Mol1_Prediction_Hash"], v3_hash)
            self.assertEqual(ledger["d1"]["Mol1_Status"], "ok")
            self.assertTrue(ledger["d1"]["Mol1_Accepted_Stat"])

            # When prepare_mol1_target writes, target_manifest upgrades to schema v3 and keeps legacy_cf_af3_fingerprint.
            upgraded_manifest = mol1_utils.prepare_mol1_target(
                run_dir, start_pdb, "A", cfg_run, fetch_msa=False, allow_write=True
            )
            self.assertEqual(upgraded_manifest["schema_version"], 3)
            self.assertEqual(upgraded_manifest["prediction_hash"], v3_hash)
            self.assertEqual(upgraded_manifest["legacy_cf_af3_fingerprint"], legacy_fp)
            self.assertEqual(upgraded_manifest["legacy_v2_prediction_hash"], v2_hash)

            # Subsequent catch-up hits v3 directly with zero refolds.
            summary2 = mol1_utils.run_mol1_catchup(
                run_dir,
                config=cfg_run,
                starting_pdb=start_pdb,
                chains="A",
                mpnn_csv=mpnn_csv,
                cf_af3_bin=str(fail_bin),
            )
            self.assertEqual(summary2["attempted"], 0)
            self.assertEqual(summary2["cached"], 1)
            self.assertEqual(summary2["ok"], 1)


if __name__ == "__main__":
    unittest.main()
