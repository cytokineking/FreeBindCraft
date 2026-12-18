# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Bounded stat-invalidated PDB parsing cache for foreground CPU scoring.

Eliminates redundant BioPython ``PDBParser`` passes across ``calculate_clash_score``,
``biopython_unaligned_rmsd``, ``target_pdb_rmsd``, ``hotspot_residues``,
``calc_ss_percentage``, ``biopython_align_pdbs``, and target-chain length helpers
while preserving exact numerical parity.

Clean single-model standard ``ATOM`` PDBs (all AF2/tmol/OpenMM/PyRosetta design
outputs and clean input PDBs) take a cycle-free single-pass parser; any PDB with
``HETATM`` records, alternate conformations, insertion codes, multiple ``MODEL``
blocks, blank element columns, or non-standard residue numbering automatically
falls back to ``Bio.PDB.PDBParser(QUIET=True)``.
"""
from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass
import os
import threading
from typing import Dict, Optional, Tuple

import numpy as np
from Bio.PDB import PDBParser, Selection
from Bio.PDB.Polypeptide import is_aa, protein_letters_3to1, protein_letters_3to1_extended

_STD_AA_SET = frozenset(protein_letters_3to1.keys())
_EXT_AA_SET = frozenset(protein_letters_3to1_extended.keys())

_PDB_CACHE_MAX = 64
_pdb_cache_lock = threading.Lock()
_pdb_cache: "OrderedDict[Tuple[str, int, int, int, int, int], ParsedPDB]" = OrderedDict()
_pdb_cache_stats = {
    "hits": 0,
    "misses": 0,
    "fast_parses": 0,
    "fallback_parses": 0,
}


@dataclass(frozen=True)
class ParsedChain:
    """Immutable per-chain coordinate and residue summary from model 0."""

    all_coords: np.ndarray        # (N_all, 3) float32, includes H (hotspot_residues)
    all_resseq: Tuple[int, ...]   # parallel residue sequence numbers
    all_resname: Tuple[str, ...]  # parallel residue names (3-letter)
    std_resseqs: Tuple[int, ...]  # is_aa(standard=True) residue sequence numbers
    std_has_ca: np.ndarray        # (N_std,) bool
    std_ca_coords: np.ndarray     # (N_std, 3) float32
    ext_ca_coords: np.ndarray     # (N_ext_ca, 3) float32 for is_aa(standard=False) with CA
    res_bfactors: Tuple[Tuple[int, float], ...]  # (resseq, mean_bfactor) for all residues
    res_names_by_resseq: Dict[int, str]          # resseq -> resname (populated on fast path)


@dataclass(frozen=True)
class ParsedPDB:
    """Immutable parsed PDB summary for scoring functions (zero reference cycles)."""

    chain_order: Tuple[str, ...]              # model 0 chain IDs in structure order
    chains: Dict[str, ParsedChain]            # model 0 chains
    heavy_coords: np.ndarray                  # (N_heavy, 3) float32 across all models
    heavy_chain_idx: np.ndarray               # (N_heavy,) int32 across all models
    heavy_resseq: np.ndarray                  # (N_heavy,) int32 across all models
    heavy_is_ca: np.ndarray                   # (N_heavy,) bool across all models
    heavy_by_chain: Dict[str, np.ndarray]     # chain_id -> (N_c, 3) float32 across all models
    is_fast_path: bool                        # True iff clean single-model standard ATOM PDB


def _pdb_stat_key(pdb_file) -> Tuple[str, int, int, int, int, int]:
    """Return stat-based cache key for ``pdb_file`` (standalone-safe; raises OSError if missing)."""
    if __package__:
        from .contracts import file_stat_key

        return file_stat_key(pdb_file)
    real = os.path.realpath(os.fspath(pdb_file))
    st = os.stat(real)
    return (
        real,
        int(st.st_dev),
        int(st.st_ino),
        int(st.st_size),
        int(st.st_mtime_ns),
        int(st.st_ctime_ns),
    )


def _fast_parse_pdb(pdb_path: str) -> Optional[ParsedPDB]:
    """Single-pass fast parser for clean single-model standard-ATOM PDB files.

    Returns ``None`` on any non-trivial PDB feature so the caller falls back to
    ``Bio.PDB.PDBParser(QUIET=True)``.
    """
    with open(pdb_path, "r") as fh:
        lines = fh.readlines()

    model_count = 0
    seen_endmdl = False

    h_coords = []
    h_chain_idx = []
    h_resseq = []
    h_is_ca = []

    chain_map: Dict[str, int] = {}
    chain_order = []
    chain_all_coords = {}
    chain_all_resseq = {}
    chain_all_resname = {}
    chain_seen_res = {}
    chain_cur_res = {}
    chain_res_bfac_sum = {}
    chain_res_bfac_cnt = {}
    chain_res_list = {}
    chain_res_ca = {}
    chain_res_seen_atoms = {}

    for ln in lines:
        rec = ln[:6]
        if rec == "ATOM  ":
            if seen_endmdl or len(ln) < 77:
                return None
            if ln[16] != " " or ln[26] != " ":
                return None
            elem = ln[76:78].strip().upper()
            if not elem:
                return None
            resname = ln[17:20].strip()
            if len(resname) != 3:
                return None
            atom_name = ln[12:16].strip()
            if not atom_name:
                return None
            cid = ln[21]
            try:
                resseq = int(ln[22:26])
                x = float(ln[30:38])
                y = float(ln[38:46])
                z = float(ln[46:54])
                bfac = float(ln[60:66])
            except ValueError:
                return None

            cidx = chain_map.get(cid)
            if cidx is None:
                cidx = len(chain_order)
                chain_map[cid] = cidx
                chain_order.append(cid)
                chain_all_coords[cid] = []
                chain_all_resseq[cid] = []
                chain_all_resname[cid] = []
                chain_seen_res[cid] = set()
                chain_cur_res[cid] = None
                chain_res_bfac_sum[cid] = []
                chain_res_bfac_cnt[cid] = []
                chain_res_list[cid] = []
                chain_res_ca[cid] = []
                chain_res_seen_atoms[cid] = set()

            if chain_cur_res[cid] != resseq:
                if resseq in chain_seen_res[cid]:
                    return None
                chain_seen_res[cid].add(resseq)
                chain_cur_res[cid] = resseq
                chain_res_list[cid].append((resseq, resname))
                chain_res_bfac_sum[cid].append(bfac)
                chain_res_bfac_cnt[cid].append(1)
                chain_res_ca[cid].append(None)
                chain_res_seen_atoms[cid] = {atom_name}
            else:
                seen_atoms = chain_res_seen_atoms[cid]
                if atom_name in seen_atoms:
                    return None
                seen_atoms.add(atom_name)
                chain_res_bfac_sum[cid][-1] += bfac
                chain_res_bfac_cnt[cid][-1] += 1

            coord = (x, y, z)
            if atom_name == "CA":
                chain_res_ca[cid][-1] = coord

            chain_all_coords[cid].append(coord)
            chain_all_resseq[cid].append(resseq)
            chain_all_resname[cid].append(resname)

            if elem != "H":
                h_coords.append(coord)
                h_chain_idx.append(cidx)
                h_resseq.append(resseq)
                h_is_ca.append(atom_name == "CA")
        elif rec == "HETATM":
            return None
        elif rec.startswith("MODEL"):
            model_count += 1
            if model_count > 1:
                return None
        elif rec.startswith("ENDMDL"):
            seen_endmdl = True

    if not chain_order:
        return None

    heavy_coords_arr = (
        np.array(h_coords, dtype=np.float32) if h_coords else np.empty((0, 3), dtype=np.float32)
    )
    heavy_chain_arr = np.array(h_chain_idx, dtype=np.int32)
    heavy_resseq_arr = np.array(h_resseq, dtype=np.int32)
    heavy_is_ca_arr = np.array(h_is_ca, dtype=bool)

    heavy_by_chain: Dict[str, np.ndarray] = {}
    for cid, cidx in chain_map.items():
        heavy_by_chain[cid] = heavy_coords_arr[heavy_chain_arr == cidx]

    chains: Dict[str, ParsedChain] = {}
    for cid in chain_order:
        rlist = chain_res_list[cid]
        cas = chain_res_ca[cid]
        bf_sums = chain_res_bfac_sum[cid]
        bf_cnts = chain_res_bfac_cnt[cid]

        std_resseqs = []
        std_has_ca = []
        std_ca = []
        ext_ca = []
        res_bfactors = []
        res_names_by_resseq: Dict[int, str] = {}

        for (rseq, rname), ca, bs, bc in zip(rlist, cas, bf_sums, bf_cnts):
            res_bfactors.append((rseq, bs / bc))
            res_names_by_resseq[rseq] = rname
            rname_upper = rname.upper()
            if rname_upper in _STD_AA_SET:
                std_resseqs.append(rseq)
                if ca is not None:
                    std_has_ca.append(True)
                    std_ca.append(ca)
                else:
                    std_has_ca.append(False)
                    std_ca.append((0.0, 0.0, 0.0))
            if rname_upper in _EXT_AA_SET and ca is not None:
                ext_ca.append(ca)

        all_c = chain_all_coords[cid]
        chains[cid] = ParsedChain(
            all_coords=np.array(all_c, dtype=np.float32) if all_c else np.empty((0, 3), dtype=np.float32),
            all_resseq=tuple(chain_all_resseq[cid]),
            all_resname=tuple(chain_all_resname[cid]),
            std_resseqs=tuple(std_resseqs),
            std_has_ca=np.array(std_has_ca, dtype=bool),
            std_ca_coords=np.array(std_ca, dtype=np.float32) if std_ca else np.empty((0, 3), dtype=np.float32),
            ext_ca_coords=np.array(ext_ca, dtype=np.float32) if ext_ca else np.empty((0, 3), dtype=np.float32),
            res_bfactors=tuple(res_bfactors),
            res_names_by_resseq=res_names_by_resseq,
        )

    return ParsedPDB(
        chain_order=tuple(chain_order),
        chains=chains,
        heavy_coords=heavy_coords_arr,
        heavy_chain_idx=heavy_chain_arr,
        heavy_resseq=heavy_resseq_arr,
        heavy_is_ca=heavy_is_ca_arr,
        heavy_by_chain=heavy_by_chain,
        is_fast_path=True,
    )


def _parse_pdb_via_biopython(pdb_path: str) -> ParsedPDB:
    """Fallback parser using ``Bio.PDB.PDBParser(QUIET=True)`` for full compatibility."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_path)

    h_coords = []
    h_chain_idx = []
    h_resseq = []
    h_is_ca = []
    all_chain_map: Dict[str, int] = {}

    for model in structure:
        for chain in model:
            cid = chain.id
            cidx = all_chain_map.get(cid)
            if cidx is None:
                cidx = len(all_chain_map)
                all_chain_map[cid] = cidx
            for residue in chain:
                rseq = residue.id[1]
                for atom in residue:
                    if atom.element == "H":
                        continue
                    h_coords.append(atom.coord)
                    h_chain_idx.append(cidx)
                    h_resseq.append(rseq)
                    h_is_ca.append(atom.get_name() == "CA")

    heavy_coords_arr = (
        np.array(h_coords, dtype=np.float32) if h_coords else np.empty((0, 3), dtype=np.float32)
    )
    heavy_chain_arr = np.array(h_chain_idx, dtype=np.int32)
    heavy_resseq_arr = np.array(h_resseq, dtype=np.int32)
    heavy_is_ca_arr = np.array(h_is_ca, dtype=bool)

    heavy_by_chain: Dict[str, np.ndarray] = {}
    for cid, cidx in all_chain_map.items():
        heavy_by_chain[cid] = heavy_coords_arr[heavy_chain_arr == cidx]

    chain_order = []
    chains: Dict[str, ParsedChain] = {}
    first_model = next(structure.get_models(), None)
    if first_model is not None:
        for chain in first_model:
            cid = chain.id
            chain_order.append(cid)
            chain_atoms = Selection.unfold_entities(chain, "A")
            all_coords = (
                np.array([atom.coord for atom in chain_atoms], dtype=np.float32)
                if chain_atoms
                else np.empty((0, 3), dtype=np.float32)
            )
            all_resseq = tuple(atom.get_parent().id[1] for atom in chain_atoms)
            all_resname = tuple(atom.get_parent().get_resname() for atom in chain_atoms)

            std_resseqs = []
            std_has_ca = []
            std_ca = []
            ext_ca = []
            res_bfactors = []

            for residue in chain:
                rseq = residue.id[1]
                n_atoms = len(residue)
                avg_bf = (sum(atom.bfactor for atom in residue) / n_atoms) if n_atoms > 0 else 0.0
                res_bfactors.append((rseq, avg_bf))
                has_ca = "CA" in residue
                if is_aa(residue, standard=True):
                    std_resseqs.append(rseq)
                    if has_ca:
                        std_has_ca.append(True)
                        std_ca.append(residue["CA"].coord)
                    else:
                        std_has_ca.append(False)
                        std_ca.append((0.0, 0.0, 0.0))
                if is_aa(residue, standard=False) and has_ca:
                    ext_ca.append(residue["CA"].coord)

            chains[cid] = ParsedChain(
                all_coords=all_coords,
                all_resseq=all_resseq,
                all_resname=all_resname,
                std_resseqs=tuple(std_resseqs),
                std_has_ca=np.array(std_has_ca, dtype=bool),
                std_ca_coords=np.array(std_ca, dtype=np.float32) if std_ca else np.empty((0, 3), dtype=np.float32),
                ext_ca_coords=np.array(ext_ca, dtype=np.float32) if ext_ca else np.empty((0, 3), dtype=np.float32),
                res_bfactors=tuple(res_bfactors),
                res_names_by_resseq={},
            )

    del structure, parser
    return ParsedPDB(
        chain_order=tuple(chain_order),
        chains=chains,
        heavy_coords=heavy_coords_arr,
        heavy_chain_idx=heavy_chain_arr,
        heavy_resseq=heavy_resseq_arr,
        heavy_is_ca=heavy_is_ca_arr,
        heavy_by_chain=heavy_by_chain,
        is_fast_path=False,
    )


def get_parsed_pdb(pdb_file) -> ParsedPDB:
    """Return a cached immutable ``ParsedPDB`` for ``pdb_file``, parsing on cache miss."""
    key = _pdb_stat_key(pdb_file)
    with _pdb_cache_lock:
        hit = _pdb_cache.get(key)
        if hit is not None:
            _pdb_cache.move_to_end(key)
            _pdb_cache_stats["hits"] += 1
            return hit

    abs_path = key[0]
    parsed = _fast_parse_pdb(abs_path)
    used_fast = parsed is not None
    if parsed is None:
        parsed = _parse_pdb_via_biopython(abs_path)

    with _pdb_cache_lock:
        _pdb_cache_stats["misses"] += 1
        if used_fast:
            _pdb_cache_stats["fast_parses"] += 1
        else:
            _pdb_cache_stats["fallback_parses"] += 1
        existing = _pdb_cache.get(key)
        if existing is not None:
            _pdb_cache.move_to_end(key)
            return existing
        _pdb_cache[key] = parsed
        while len(_pdb_cache) > _PDB_CACHE_MAX:
            _pdb_cache.popitem(last=False)
    return parsed


def invalidate_pdb_cache(pdb_file) -> None:
    """Evict all cached entries matching ``pdb_file``'s absolute path."""
    try:
        abs_path = os.path.abspath(os.fspath(pdb_file))
    except TypeError:
        return
    with _pdb_cache_lock:
        stale = [k for k in _pdb_cache if k[0] == abs_path]
        for k in stale:
            _pdb_cache.pop(k, None)


def clear_pdb_cache() -> None:
    """Clear all cached ``ParsedPDB`` entries."""
    with _pdb_cache_lock:
        _pdb_cache.clear()


def pdb_cache_stats() -> Dict[str, int]:
    """Return a snapshot of PDB cache hit/miss and parser-path counters."""
    with _pdb_cache_lock:
        return {
            **_pdb_cache_stats,
            "size": len(_pdb_cache),
        }
