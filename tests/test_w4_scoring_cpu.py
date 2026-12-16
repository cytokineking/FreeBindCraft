# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Unit tests for Wave 4 Lane 4A foreground CPU scoring cleanup and PDB scoring cache."""
from __future__ import annotations

import ast
import copy
import importlib
import math
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch
import warnings

import numpy as np
from scipy.spatial import cKDTree
from Bio.PDB import Chain, Model, PDBIO, PDBParser, Selection, Structure, Superimposer
from Bio.PDB.Polypeptide import is_aa

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE_UBQ = ROOT / "example" / "ubiquitin_1ubq.pdb"
EXAMPLE_PDL1 = ROOT / "example" / "PDL1.pdb"

from functions import biopython_utils as bpu
from functions import scoring_cache as sc


def _ref_calculate_clash_score(pdb_file, threshold=2.4, only_ca=False):
    structure = PDBParser(QUIET=True).get_structure("protein", pdb_file)
    atoms = []
    atom_info = []
    for model in structure:
        for chain in model:
            for residue in chain:
                for atom in residue:
                    if atom.element == "H":
                        continue
                    if only_ca and atom.get_name() != "CA":
                        continue
                    atoms.append(atom.coord)
                    atom_info.append((chain.id, residue.id[1], atom.get_name(), atom.coord))
    if not atoms:
        return 0
    pairs = cKDTree(atoms).query_pairs(threshold)
    valid = set()
    for i, j in pairs:
        ci, ri, _, _ = atom_info[i]
        cj, rj, _, _ = atom_info[j]
        if ci == cj and ri == rj:
            continue
        if ci == cj and abs(ri - rj) == 1:
            continue
        if not only_ca and ci == cj:
            continue
        valid.add((i, j))
    return len(valid)


def _ref_target_pdb_rmsd(trajectory_pdb, starting_pdb, chain_ids_string):
    parser = PDBParser(QUIET=True)
    st_tr = parser.get_structure("trajectory", trajectory_pdb)
    st_st = parser.get_structure("starting", starting_pdb)
    res_st = []
    for cid in chain_ids_string.split(","):
        for res in st_st[0][cid.strip()]:
            if is_aa(res, standard=True):
                res_st.append(res)
    res_tr = [res for res in st_tr[0]["A"] if is_aa(res, standard=True)]
    n = min(len(res_st), len(res_tr))
    atoms_st = [r["CA"] for r in res_st[:n] if "CA" in r]
    atoms_tr = [r["CA"] for r in res_tr[:n] if "CA" in r]
    sup = Superimposer()
    sup.set_atoms(atoms_st, atoms_tr)
    return round(sup.rms, 2)


def _ref_unaligned_rmsd(ref_pdb, aln_pdb, ref_cid, aln_cid):
    parser = PDBParser(QUIET=True)
    s_ref = parser.get_structure("ref", ref_pdb)[0][ref_cid.split(",")[0]]
    s_aln = parser.get_structure("aln", aln_pdb)[0][aln_cid.split(",")[0]]
    a_ref = [r["CA"] for r in s_ref if is_aa(r) and "CA" in r]
    a_aln = [r["CA"] for r in s_aln if is_aa(r) and "CA" in r]
    n = min(len(a_ref), len(a_aln))
    if n == 0:
        return None
    sq = 0.0
    for ra, aa in zip(a_ref[:n], a_aln[:n]):
        sq += sum((ra.coord - aa.coord) ** 2)
    return round(math.sqrt(sq / n), 2)


def _ref_hotspot_residues(pdb_file, binder_chain="B", cutoff=4.0, target_chain=None):
    model = PDBParser(QUIET=True).get_structure("complex", pdb_file)[0]
    if binder_chain not in model:
        return {}
    b_atoms = Selection.unfold_entities(model[binder_chain], "A")
    if not b_atoms:
        return {}
    t_chains = bpu.resolve_target_chains(model, binder_chain=binder_chain, target_chain=target_chain)
    t_atoms = []
    for cid in t_chains:
        t_atoms.extend(Selection.unfold_entities(model[cid], "A"))
    if not t_atoms:
        return {}
    pairs = cKDTree(np.array([a.coord for a in b_atoms])).query_ball_tree(
        cKDTree(np.array([a.coord for a in t_atoms])), cutoff
    )
    out = {}
    for bi, close in enumerate(pairs):
        res = b_atoms[bi].get_parent()
        rn = res.get_resname()
        if rn in bpu.three_to_one_map and close:
            out[res.id[1]] = bpu.three_to_one_map[rn]
    return out


def _make_complex_from_ubq(out_path: Path, shift=(6.0, 0.5, -0.5), binder_len=15, second_target=False):
    src_chain = PDBParser(QUIET=True).get_structure("u", str(EXAMPLE_UBQ))[0]["A"]
    struct = Structure.Structure("c")
    model = Model.Model(0)

    chain_a = Chain.Chain("A")
    for idx, res in enumerate(list(src_chain)[:30], start=1):
        r = copy.deepcopy(res)
        r.detach_parent()
        r.id = (" ", idx, " ")
        chain_a.add(r)
    model.add(chain_a)

    if second_target:
        chain_c = Chain.Chain("C")
        for idx, res in enumerate(list(src_chain)[30:45], start=1):
            r = copy.deepcopy(res)
            r.detach_parent()
            r.id = (" ", idx, " ")
            chain_c.add(r)
        model.add(chain_c)

    chain_b = Chain.Chain("B")
    shift_arr = np.array(shift, dtype=np.float32)
    for idx, res in enumerate(list(src_chain)[:binder_len], start=1):
        r = copy.deepcopy(res)
        r.detach_parent()
        r.id = (" ", idx, " ")
        for a in r:
            a.set_coord(a.get_coord() + shift_arr)
            a.set_bfactor(80.0 + (idx % 10))
        chain_b.add(r)
    model.add(chain_b)
    struct.add(model)
    io = PDBIO()
    io.set_structure(struct)
    io.save(str(out_path))
    return out_path


class TestW4ScoringCpuCleanup(unittest.TestCase):
    def setUp(self):
        bpu.clear_dssp_cache()
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.addCleanup(bpu.clear_dssp_cache)
        self.tmp_path = Path(self.tmp.name)

    def test_parity_real_pdbs_and_cache_hit_behavior(self):
        c1 = _make_complex_from_ubq(self.tmp_path / "c1.pdb", shift=(3.0, 0.2, -0.1), second_target=False)
        c2 = _make_complex_from_ubq(self.tmp_path / "c2.pdb", shift=(4.2, -0.3, 0.4), second_target=True)
        # Create a small binder-only monomer shifted away from trajectory
        mon = _make_complex_from_ubq(self.tmp_path / "mon.pdb", shift=(15.0, 8.0, -5.0), binder_len=15)

        sc.clear_pdb_cache()
        before_stats = sc.pdb_cache_stats()

        # Verify fast path parses real example & generated PDBs and caches them
        p_ubq = sc.get_parsed_pdb(str(EXAMPLE_UBQ))
        p_pdl1 = sc.get_parsed_pdb(str(EXAMPLE_PDL1))
        p_c1 = sc.get_parsed_pdb(str(c1))
        self.assertTrue(p_ubq.is_fast_path)
        self.assertTrue(p_pdl1.is_fast_path)
        self.assertTrue(p_c1.is_fast_path)

        # Repeated calls must hit cache without re-parsing
        stats_after_first = sc.pdb_cache_stats()
        self.assertEqual(bpu.calculate_clash_score(str(c1)), _ref_calculate_clash_score(str(c1)))
        self.assertEqual(bpu.calculate_clash_score(str(c1), 2.5, only_ca=True), _ref_calculate_clash_score(str(c1), 2.5, only_ca=True))
        self.assertEqual(bpu.calculate_clash_score(str(c2)), _ref_calculate_clash_score(str(c2)))
        self.assertEqual(bpu.calculate_clash_score(str(c2), 4.0, only_ca=True), _ref_calculate_clash_score(str(c2), 4.0, only_ca=True))

        self.assertEqual(bpu.target_pdb_rmsd(str(c1), str(EXAMPLE_UBQ), "A"), _ref_target_pdb_rmsd(str(c1), str(EXAMPLE_UBQ), "A"))
        self.assertEqual(bpu.target_pdb_rmsd(str(c2), str(c2), "A,C"), _ref_target_pdb_rmsd(str(c2), str(c2), "A,C"))
        self.assertEqual(bpu.biopython_unaligned_rmsd(str(c1), str(c2), "B", "B"), _ref_unaligned_rmsd(str(c1), str(c2), "B", "B"))
        self.assertEqual(bpu.biopython_unaligned_rmsd(str(c1), str(mon), "B", "A"), _ref_unaligned_rmsd(str(c1), str(mon), "B", "A"))

        self.assertEqual(bpu.hotspot_residues(str(c1), "B", 4.5), _ref_hotspot_residues(str(c1), "B", 4.5))
        self.assertEqual(bpu.hotspot_residues(str(c2), "B", 6.0), _ref_hotspot_residues(str(c2), "B", 6.0))
        self.assertEqual(bpu.hotspot_residues(str(c2), "B", 6.0, target_chain="C"), _ref_hotspot_residues(str(c2), "B", 6.0, target_chain="C"))

        pdl1_ref_len = sum(1 for r in PDBParser(QUIET=True).get_structure("p", str(EXAMPLE_PDL1))[0]["A"] if is_aa(r, standard=True))
        self.assertEqual(bpu.compute_target_chain_lengths(str(EXAMPLE_UBQ), "A"), [76])
        self.assertEqual(bpu.compute_target_chain_lengths(str(EXAMPLE_PDL1), "A"), [pdl1_ref_len])
        self.assertEqual(bpu.compute_target_segment_lengths(str(c2), "A,C"), [30, 15])

        stats_after_all = sc.pdb_cache_stats()
        self.assertGreater(stats_after_all["hits"], stats_after_first["hits"])
        self.assertGreaterEqual(stats_after_all["fast_parses"] - before_stats["fast_parses"], 5)

    def test_fallback_parity_edge_case_pdbs(self):
        # 1) Multi-MODEL PDB with altloc, insertion code, HETATM, blank element, and MSE non-standard AA
        edge_pdb = self.tmp_path / "edge.pdb"
        edge_pdb.write_text(
            "MODEL        1\n"
            "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 85.00           N  \n"
            "ATOM      2  CA AALA A   1       1.458   0.000   0.000  0.50 85.00           C  \n"
            "ATOM      3  CA BALA A   1       1.500   0.100   0.000  0.50 85.00           C  \n"
            "ATOM      4  H   ALA A   1       0.500   0.500   0.000  1.00 85.00              \n"
            "ATOM      5  CA  MSE A   2       4.500   0.000   0.000  1.00 90.00           C  \n"
            "ATOM      6  N   GLY A   3A      8.000   0.000   0.000  1.00 70.00           N  \n"
            "ATOM      7  CA  ALA B   1       1.500   1.000   0.000  1.00 92.00           C  \n"
            "HETATM    8  O   HOH A 101      20.000  20.000  20.000  1.00 10.00           O  \n"
            "ENDMDL\n"
            "MODEL        2\n"
            "ATOM      9  CA  ALA A   1       1.458   0.000   0.000  1.00 85.00           C  \n"
            "ATOM     10  CA  ALA B   1       1.500   1.200   0.000  1.00 92.00           C  \n"
            "ENDMDL\n"
            "END\n",
            encoding="utf-8",
        )
        parsed = sc.get_parsed_pdb(str(edge_pdb))
        self.assertFalse(parsed.is_fast_path)
        self.assertEqual(bpu.calculate_clash_score(str(edge_pdb)), _ref_calculate_clash_score(str(edge_pdb)))
        self.assertEqual(bpu.calculate_clash_score(str(edge_pdb), 2.5, only_ca=True), _ref_calculate_clash_score(str(edge_pdb), 2.5, only_ca=True))
        self.assertEqual(bpu.hotspot_residues(str(edge_pdb), "B", 3.0), _ref_hotspot_residues(str(edge_pdb), "B", 3.0))
        self.assertEqual(bpu.biopython_unaligned_rmsd(str(edge_pdb), str(edge_pdb), "A", "A"), 0.0)
        # MSE is non-standard -> excluded from std_resseqs (only ALA 1 and GLY 3A)
        self.assertEqual(bpu.compute_target_chain_lengths(str(edge_pdb), "A"), [2])

        # 2) Blank-element PDB with H atom inferred by BioPython -> must fall back and skip H
        blank_elem = self.tmp_path / "blank_elem.pdb"
        blank_elem.write_text(
            "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 80.00\n"
            "ATOM      2  H   ALA B   1       0.500   0.000   0.000  1.00 80.00\n"
            "END\n",
            encoding="utf-8",
        )
        p_blank = sc.get_parsed_pdb(str(blank_elem))
        self.assertFalse(p_blank.is_fast_path)
        self.assertEqual(bpu.calculate_clash_score(str(blank_elem)), 0)

    def test_lru_cache_bound_and_align_pdbs_invalidation(self):
        # 1) Cache remains bounded at _PDB_CACHE_MAX while keeping hot static PDB resident
        sc.clear_pdb_cache()
        src_bytes = EXAMPLE_UBQ.read_bytes()
        hot_pdb = self.tmp_path / "hot_starting.pdb"
        hot_pdb.write_bytes(src_bytes)
        sc.get_parsed_pdb(str(hot_pdb))

        for i in range(sc._PDB_CACHE_MAX + 15):
            p = self.tmp_path / f"cand_{i}.pdb"
            p.write_bytes(src_bytes)
            sc.get_parsed_pdb(str(p))
            if i % 10 == 0:
                sc.get_parsed_pdb(str(hot_pdb))  # touch hot static PDB
            self.assertLessEqual(sc.pdb_cache_stats()["size"], sc._PDB_CACHE_MAX)

        # Hot static PDB must still be cached (hit increments, miss stays same)
        before_hits = sc.pdb_cache_stats()["hits"]
        before_misses = sc.pdb_cache_stats()["misses"]
        sc.get_parsed_pdb(str(hot_pdb))
        self.assertEqual(sc.pdb_cache_stats()["hits"], before_hits + 1)
        self.assertEqual(sc.pdb_cache_stats()["misses"], before_misses)

        # 2) biopython_align_pdbs overwrites align_pdb in place -> must invalidate cache immediately!
        ref_pdb = _make_complex_from_ubq(self.tmp_path / "ref.pdb", shift=(0.0, 0.0, 0.0), binder_len=15)
        mov_pdb = _make_complex_from_ubq(self.tmp_path / "mov.pdb", shift=(25.0, -10.0, 12.0), binder_len=15)
        rmsd_before = bpu.biopython_unaligned_rmsd(str(ref_pdb), str(mov_pdb), "B", "B")
        self.assertGreater(rmsd_before, 20.0)
        bpu.biopython_align_pdbs(str(ref_pdb), str(mov_pdb), "B", "B")
        rmsd_after = bpu.biopython_unaligned_rmsd(str(ref_pdb), str(mov_pdb), "B", "B")
        self.assertLess(rmsd_after, 0.05)

    def test_dssp_binary_identity_caches_digest_and_invalidates_on_replace(self):
        fake_bin = self.tmp_path / "mkdssp_fake"
        fake_bin.write_bytes(b"#!/bin/sh\n# v1 payload 0000\nexit 0\n")
        os.chmod(fake_bin, 0o755)

        bpu.clear_dssp_cache()
        real_sha256 = bpu.hashlib.sha256
        hash_calls = {"count": 0}

        def counting_sha256(*args, **kwargs):
            hash_calls["count"] += 1
            return real_sha256(*args, **kwargs)

        with patch.object(bpu.hashlib, "sha256", side_effect=counting_sha256):
            id1 = bpu._dssp_binary_identity(str(fake_bin))
            for _ in range(10):
                self.assertEqual(bpu._dssp_binary_identity(str(fake_bin)), id1)
            # Executable must only be hashed ONCE across 11 calls!
            self.assertEqual(hash_calls["count"], 1)

            # Replace binary with identical size & preserved mtime -> inode/ctime changes -> must re-hash!
            st1 = os.stat(fake_bin)
            rep = self.tmp_path / "mkdssp_fake.new"
            rep.write_bytes(b"#!/bin/sh\n# v2 payload 1111\nexit 0\n")
            self.assertEqual(rep.stat().st_size, st1.st_size)
            os.chmod(rep, 0o755)
            os.utime(rep, ns=(st1.st_atime_ns, st1.st_mtime_ns))
            os.replace(rep, fake_bin)

            id2 = bpu._dssp_binary_identity(str(fake_bin))
            self.assertNotEqual(id1, id2)
            self.assertEqual(hash_calls["count"], 2)

    def test_fast_dssp_map_and_version_caching_skip_pdbparser(self):
        c1 = _make_complex_from_ubq(self.tmp_path / "dssp_fast.pdb", shift=(5.0, 0.0, 0.0), binder_len=5)
        fake_bin = self.tmp_path / "mkdssp_v4"
        fake_bin.write_bytes(b"#!/bin/sh\necho 'mkdssp version 4.4.0'\n")
        os.chmod(fake_bin, 0o755)

        parsed = sc.get_parsed_pdb(str(c1))
        self.assertTrue(parsed.is_fast_path)
        chain_b = parsed.chains["B"]
        # Construct synthetic dssp_dict matching chain B residues
        dssp_dict = {}
        dssp_keys = []
        for idx, (rseq, _bf) in enumerate(chain_b.res_bfactors, start=1):
            rname = chain_b.res_names_by_resseq[rseq]
            aa = bpu.protein_letters_3to1[rname]
            key = ("B", (" ", rseq, " "))
            dssp_keys.append(key)
            # dssp_dict_from_pdb_file value format: (aa, ss, acc, phi, psi, dssp_index, 8 hbond fields)
            dssp_dict[key] = (aa, "H" if idx <= 3 else "E", 50.0, -60.0, -45.0, idx, 0, 0.0, 0, 0.0, 0, 0.0, 0, 0.0)

        ver_calls = {"count": 0}

        def fake_check_output(cmd, text=True):
            ver_calls["count"] += 1
            return "mkdssp version 4.4.0\n"

        def fake_dssp_dict(in_file, dssp, dssp_version):
            # Also emit harmless PDB probe warning from Bio/PDB/DSSP.py to test suppression
            dssp_source = importlib.import_module("Bio.PDB.DSSP").__file__
            warnings.warn_explicit(
                "parse error at line 1: This file does not seem to be an mmCIF file\n",
                UserWarning,
                dssp_source,
                199,
            )
            return dssp_dict, dssp_keys

        with patch.object(bpu.subprocess, "check_output", side_effect=fake_check_output), \
             patch.object(bpu, "dssp_dict_from_pdb_file", side_effect=fake_dssp_dict), \
             patch.object(bpu, "PDBParser", side_effect=AssertionError("PDBParser should not run on fast path")), \
             warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            res1 = bpu._run_dssp(None, str(c1), str(fake_bin))
            res2 = bpu._run_dssp(None, str(c1), str(fake_bin))

        self.assertEqual(caught, [])
        self.assertEqual(ver_calls["count"], 1)  # version cached across calls!
        self.assertEqual(len(res1), 5)
        self.assertTrue(("B", 1) in res1)
        self.assertEqual(res1[("B", 1)][2], "H")
        self.assertEqual(res1[("B", 4)][2], "E")
        self.assertEqual(res2[("B", 5)][2], "E")

        # Verify calc_ss_percentage works end-to-end with zero PDBParser calls
        bpu.clear_dssp_cache()
        with patch.object(bpu.subprocess, "check_output", side_effect=fake_check_output), \
             patch.object(bpu, "dssp_dict_from_pdb_file", side_effect=fake_dssp_dict), \
             patch.object(bpu, "PDBParser", side_effect=AssertionError("PDBParser should not run")):
            h, e, l, ih, ie, il, i_plddt, ss_plddt = bpu.calc_ss_percentage(
                str(c1), {"dssp_path": str(fake_bin)}, chain_id="B", interface_residues="B1,B2,B4"
            )
        self.assertEqual((h, e, l), (60.0, 40.0, 0.0))
        self.assertEqual((ih, ie, il), (66.67, 33.33, 0.0))
        self.assertGreater(i_plddt, 0.7)
        self.assertGreater(ss_plddt, 0.7)

    def test_zero_inner_loop_gc_collect_and_retry_gc_preserved(self):
        c1 = _make_complex_from_ubq(self.tmp_path / "gc_test.pdb", shift=(5.0, 0.0, 0.0), binder_len=5)
        fake_dssp = {("B", i): (i, "A", "H", 0.5) for i in range(1, 6)}

        with patch.object(bpu, "_run_dssp", return_value=fake_dssp), \
             patch.object(bpu.gc, "collect") as mock_gc:
            # Miss + hit in safe_dssp_calculation + calc_ss_percentage + clash + rmsd -> ZERO gc.collect()!
            bpu.safe_dssp_calculation(None, str(c1), "dssp", max_retries=2)
            bpu.calc_ss_percentage(str(c1), {"dssp_path": "dssp"}, chain_id="B", interface_residues="B1,B2")
            bpu.calculate_clash_score(str(c1))
            bpu.biopython_unaligned_rmsd(str(c1), str(c1), "B", "B")
            bpu.target_pdb_rmsd(str(c1), str(EXAMPLE_UBQ), "A")
            mock_gc.assert_not_called()

        # On transient failure retry, gc.collect() is still called on the retry path
        bpu.clear_dssp_cache()
        attempts = {"n": 0}

        def fail_once(_model, _pdb, _dssp):
            attempts["n"] += 1
            if attempts["n"] == 1:
                raise RuntimeError("transient")
            return fake_dssp

        with patch.object(bpu, "_run_dssp", side_effect=fail_once), \
             patch.object(bpu.gc, "collect") as mock_gc:
            res = bpu.safe_dssp_calculation(object(), str(c1), "/nonexistent_primary_dssp_xyz", max_retries=2)
            self.assertEqual(res, fake_dssp)
            self.assertGreaterEqual(mock_gc.call_count, 1)

        # Verify bindcraft.py _commit_csv_and_filters no longer calls gc.collect(),
        # while trajectory-boundary gc.collect() remains intact.
        bc_tree = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
        commit_fns = [
            n for n in ast.walk(bc_tree)
            if isinstance(n, ast.FunctionDef) and n.name == "_commit_csv_and_filters"
        ]
        self.assertEqual(len(commit_fns), 1)
        commit_gc_calls = [
            n for n in ast.walk(commit_fns[0])
            if isinstance(n, ast.Call)
            and isinstance(n.func, ast.Attribute)
            and n.func.attr == "collect"
            and isinstance(n.func.value, ast.Name)
            and n.func.value.id == "gc"
        ]
        self.assertEqual(commit_gc_calls, [])

    def test_unaligned_rmsd_exact_threshold_rounding_parity(self):
        """MUST-FIX #4: Cached biopython_unaligned_rmsd must match stock BioPython on 3.51 / 6.01 boundaries."""
        src_chain = PDBParser(QUIET=True).get_structure("u", str(EXAMPLE_UBQ))[0]["A"]
        base_ca = np.round(
            np.array([r["CA"].coord for r in src_chain if is_aa(r) and "CA" in r][:70], dtype=np.float32),
            3,
        ).astype(np.float32)

        def _write_ca_pdb(path: Path, coords: np.ndarray) -> Path:
            lines = []
            for idx, (x, y, z) in enumerate(coords, start=1):
                lines.append(
                    f"ATOM  {idx:5d}  CA  ALA B{idx:4d}    "
                    f"{float(x):8.3f}{float(y):8.3f}{float(z):8.3f}  1.00 80.00           C  \n"
                )
            lines.append("TER\nEND\n")
            path.write_text("".join(lines), encoding="utf-8")
            return path

        ref_pdb = _write_ca_pdb(self.tmp_path / "rmsd_ref_70.pdb", base_ca)
        for target_val, expected_rmsd, broken_f64_rmsd in (
            (3.505, 3.51, 3.50),
            (6.005, 6.01, 6.00),
        ):
            rng = np.random.default_rng(12345)
            cand_coords = None
            for _ in range(5000):
                dx = rng.normal(0.0, target_val / math.sqrt(3.0), size=(70, 3))
                scale = target_val / math.sqrt(float(np.mean(np.sum(dx * dx, axis=1))))
                cand = np.round(base_ca + dx * scale, 3).astype(np.float32)
                sq_leg = 0.0
                for rc, ac in zip(base_ca, cand):
                    sq_leg += sum((rc - ac) ** 2)
                r_leg = round(math.sqrt(sq_leg / 70), 2)
                diff = base_ca - cand
                r_f64 = round(math.sqrt(float(np.sum((diff * diff).astype(np.float64))) / 70), 2)
                if r_leg == expected_rmsd and r_f64 == broken_f64_rmsd:
                    cand_coords = cand
                    break
            self.assertIsNotNone(cand_coords, f"Failed to synthesize boundary fixture for {expected_rmsd}")
            cand_pdb = _write_ca_pdb(self.tmp_path / f"rmsd_cand_{expected_rmsd}.pdb", cand_coords)
            sc.clear_pdb_cache()
            self.assertTrue(sc.get_parsed_pdb(str(cand_pdb)).is_fast_path)
            legacy_val = _ref_unaligned_rmsd(str(ref_pdb), str(cand_pdb), "B", "B")
            cached_val = bpu.biopython_unaligned_rmsd(str(ref_pdb), str(cand_pdb), "B", "B")
            self.assertEqual(legacy_val, expected_rmsd)
            self.assertEqual(cached_val, legacy_val)


if __name__ == "__main__":
    unittest.main()
