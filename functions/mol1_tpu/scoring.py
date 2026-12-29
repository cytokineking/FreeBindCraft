# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).
#
# Upstream notices preserved per THIRD_PARTY_LICENSES.md (Sections 5 & 8):
# - Ported/transcribed from sokrypton/colabfold-cuda (Sergey Ovchinnikov,
#   "THE BEER-WARE LICENSE" Revision 42) and pairs with sokrypton/colabfold-cpp.
# - Implements the Mol-1 architecture by Molence Bio / Molence Research Team
#   (Apache-2.0; https://github.com/molence/Mol-1).

"""Exact Protenix/Mol-1 confidence scoring, C-terminal OXT repair, and mmCIF/PDB output.

Transcribed faithfully from ``sokrypton/colabfold-cuda`` (``cpp/af3/src/scores.cuh``,
``cpp/featurise/ptm.h``, ``cpp/structure.h``, ``af3/src/trunk.cuh``, ``af3/src/sampler.cuh``)
so ``functions/mol1_utils.py`` parses every Mol-1 TPU output identically to CUDA/Metal ``cf-af3``.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import json
import math
import os
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

_AMINO_ACIDS: dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
_RES20: tuple[str, ...] = (
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
)
_NUCLEOTIDES: frozenset[str] = frozenset({"A", "C", "G", "U", "DA", "DC", "DG", "DT"})
_DNA_RES: frozenset[str] = frozenset({"DA", "DC", "DG", "DT"})

# Contact threshold table (trunk.cuh:2675-2684)
_LIGAND_PROTEIN_DIST: tuple[float, ...] = (
    5.0, 8.0, 7.0, 7.0, 6.0, 7.0, 7.0, 5.0, 8.0, 6.0,
    7.0, 7.0, 8.0, 8.0, 6.0, 6.0, 6.0, 7.0, 8.0, 6.0,
)
_BY_KIND_DIST: tuple[tuple[float, float, float], ...] = (
    (9.0, 7.0, 10.0),
    (7.0, 5.0, 7.0),
    (10.0, 7.0, 8.0),
)


@dataclass
class ScoreAtom:
    slot: int
    chain: str
    res: str
    name: str
    element: str
    comp: str
    seq: int
    icode: str
    het: bool
    molecule: int = 0  # 0 unknown, 1 protein, 2 DNA, 3 RNA, 4 non-polymer


@dataclass
class ScoreResidue:
    atoms: list[int] = field(default_factory=list)
    aa: str = "X"
    key: str = ""


@dataclass
class ScoreChain:
    id: str
    residues: list[ScoreResidue] = field(default_factory=list)
    protein: bool = False
    polymer: bool = False


@dataclass(frozen=True)
class PtmLayout:
    ids: list[int]      # sorted distinct asym IDs
    of: np.ndarray      # [T] dense chain index (0..nc-1) or -1
    count: list[int]    # token count per chain

    @property
    def nc(self) -> int:
        return len(self.ids)


def chain_label(asym: int, chain_names: Sequence[str] = ()) -> str:
    """1-based asym ID -> input chain label or A..Z, AA..ZZ (structure.h:62)."""
    if 1 <= asym <= len(chain_names):
        return chain_names[asym - 1]
    at = asym - 1
    chars: list[str] = []
    while at >= 0:
        chars.append(chr(ord("A") + (at % 26)))
        at = at // 26 - 1
    return "".join(reversed(chars)) or "A"


def load_chain_names(data_dir: str | os.PathLike[str]) -> list[str]:
    p = Path(data_dir) / "chain_ids.txt"
    if not p.is_file():
        return []
    return [line.strip() for line in p.read_text(encoding="utf-8").splitlines() if line.strip()]


# ---------------------------------------------------------------------------
# Precomputed pTM / contact-bin tables (passed to device before JIT forward)
# ---------------------------------------------------------------------------


def tm_d0(tokens: int) -> float:
    return 1.24 * math.cbrt(max(int(tokens), 19) - 15.0) - 1.8


def build_ptm_layout(asym_ids: np.ndarray, seq_mask: np.ndarray) -> PtmLayout:
    """Build sorted chain layout matching ``ptm::layout`` (ptm.h:29)."""
    n = int(asym_ids.shape[0])
    live = seq_mask > 0.0
    ids = sorted({int(asym_ids[i]) for i in range(n) if live[i] and int(asym_ids[i]) >= 0})
    id_to_idx = {cid: idx for idx, cid in enumerate(ids)}
    count = [0] * len(ids)
    of = np.full((n,), -1, dtype=np.int32)
    for i in range(n):
        if live[i]:
            idx = id_to_idx.get(int(asym_ids[i]), -1)
            if idx >= 0:
                of[i] = idx
                count[idx] += 1
    return PtmLayout(ids=ids, of=of, count=count)


def build_tm_tables(
    asym_ids: np.ndarray,
    seq_mask: np.ndarray,
    *,
    nbins: int = 64,
) -> tuple[PtmLayout, np.ndarray, np.ndarray]:
    """Return ``(layout, tm_global_tab [64], tm_chain_tab [nc, nc, 64])`` in FP32."""
    step = 31.0 / (nbins - 2)
    centres = np.empty((nbins,), dtype=np.float64)
    for b in range(nbins - 1):
        centres[b] = b * step + step * 0.5
    centres[nbins - 1] = centres[nbins - 2] + step

    n_real = int(np.sum(seq_mask > 0.0))
    d0_g = tm_d0(n_real)
    tm_global_tab = (1.0 / (1.0 + (centres / d0_g) ** 2)).astype(np.float32)

    layout = build_ptm_layout(asym_ids, seq_mask)
    nc = max(layout.nc, 1)
    tm_chain_tab = np.zeros((nc, nc, nbins), dtype=np.float32)
    for a in range(layout.nc):
        for b in range(layout.nc):
            d = tm_d0(layout.count[a] if a == b else layout.count[a] + layout.count[b])
            tm_chain_tab[a, b, :] = (1.0 / (1.0 + (centres / d) ** 2)).astype(np.float32)
    return layout, tm_global_tab, tm_chain_tab


def build_contact_bins(contact_classes: np.ndarray | None, t_len: int, bins: int = 64) -> np.ndarray:
    """Return ``[T, T]`` int32 distogram bin count per token pair (trunk.cuh:2675-2712)."""
    if contact_classes is None:
        return np.zeros((t_len, t_len), dtype=np.int32)
    classes = contact_classes.reshape((t_len,)).astype(np.int32)
    first, last = 2.3125, 21.6875
    breaks = np.array(
        [np.float32(first + (last - first) * i / float(bins - 2)) for i in range(bins - 1)],
        dtype=np.float64,
    )
    spacing = float(breaks[bins - 2] - breaks[bins - 3])

    def _top(b: int) -> float:
        return float(breaks[b]) if b < bins - 1 else float(breaks[bins - 2]) + spacing

    def _dist(a: int, b: int) -> float:
        ka = 0 if a == 0 else (1 if a == 1 else 2)
        kb = 0 if b == 0 else (1 if b == 1 else 2)
        if ka == 1 and kb == 2 and 2 <= b < 22:
            return _LIGAND_PROTEIN_DIST[b - 2]
        if kb == 1 and ka == 2 and 2 <= a < 22:
            return _LIGAND_PROTEIN_DIST[a - 2]
        return _BY_KIND_DIST[ka][kb]

    table = np.zeros((23, 23), dtype=np.int32)
    for a in range(23):
        for b in range(23):
            ang = _dist(a, b)
            cnt = 0
            while cnt <= bins - 1 and _top(cnt) <= ang + 1e-3:
                cnt += 1
            table[a, b] = cnt

    clamped = np.clip(classes, 0, 22)
    return table[clamped[:, None], clamped[None, :]]


def build_token_frame_mask(
    meta: Mapping[str, float],
    tensors: Mapping[str, np.ndarray],
) -> np.ndarray:
    """Return ``[T]`` bool mask of tokens with valid frames (frames.cuh + ptm.h:87)."""
    n = int(meta["batch.tokens"])
    if "batch.isLigand" not in tensors or "batch.refPos" not in tensors:
        return np.ones((n,), dtype=bool)
    is_lig = tensors["batch.isLigand"].reshape((n,))
    if not np.any(is_lig):
        return np.ones((n,), dtype=bool)
    dense = int(meta["batch.dense"])
    asym = tensors["batch.asymId"].reshape((n,))
    res = tensors["batch.residueIndex"].reshape((n,))
    pos = tensors["batch.refPos"].reshape((n, dense, 3))
    rm = tensors["batch.refMask"].reshape((n, dense))

    tok_pos = np.zeros((n, 3), dtype=np.float64)
    tok_live = np.zeros((n,), dtype=bool)
    for t in range(n):
        live_slots = np.nonzero(rm[t] > 0.0)[0]
        if live_slots.size > 0:
            tok_pos[t] = pos[t, int(live_slots[0])]
            tok_live[t] = True

    ok = np.ones((n,), dtype=bool)
    for t in range(n):
        if not is_lig[t]:
            continue
        local = [u for u in range(n) if is_lig[u] and asym[u] == asym[t] and res[u] == res[t]]
        if len(local) < 3:
            ok[t] = False
            continue
        xt = tok_pos[t] if tok_live[t] else np.zeros(3, dtype=np.float64)
        costs: list[tuple[float, int]] = []
        for u in local:
            xu = tok_pos[u] if tok_live[u] else np.zeros(3, dtype=np.float64)
            d = float(np.linalg.norm(xu - xt)) if (tok_live[u] and tok_live[t]) else 0.0
            if not tok_live[u]:
                d += 1e8
            if u == t:
                d += 1e8
            costs.append((d, u))
        costs.sort(key=lambda pair: pair[0])
        u0, u1 = costs[0][1], costs[1][1]
        xa = tok_pos[u0] if tok_live[u0] else np.zeros(3, dtype=np.float64)
        xc = tok_pos[u1] if tok_live[u1] else np.zeros(3, dtype=np.float64)
        v1 = xa - xt
        v2 = xc - xt
        n1 = float(np.linalg.norm(v1))
        n2 = float(np.linalg.norm(v2))
        if n1 < 1e-8 or n2 < 1e-8:
            ok[t] = False
            continue
        cos_ang = float(np.dot(v1 / n1, v2 / n2))
        ok[t] = not (1.0 - abs(cos_ang) < 0.0937)
    return ok


# ---------------------------------------------------------------------------
# Structure atoms, chains, Protenix has_clash, Mol-1 OXT rebuild, mmCIF/PDB
# ---------------------------------------------------------------------------


def load_score_atoms(
    data_dir: str | os.PathLike[str],
    meta: Mapping[str, float],
    tensors: Mapping[str, np.ndarray],
) -> tuple[list[ScoreAtom], list[ScoreChain], list[tuple[int, int]], list[str]]:
    """Parse ``template.pdb`` + ``components.txt`` + ``chain_ids.txt`` matching ``scores.cuh:28``."""
    ddir = Path(data_dir)
    chain_names = load_chain_names(ddir)
    dense = int(meta["batch.dense"])
    asym = tensors["batch.outputAsymId" if "batch.outputAsymId" in tensors else "batch.asymId"]
    residue_of = tensors.get("batch.residueOfToken")
    is_dna = tensors.get("batch.isDna")
    is_rna = tensors.get("batch.isRna")

    tmpl_pdb = ddir / "template.pdb"
    atoms: list[ScoreAtom] = []
    links: list[tuple[int, int]] = []
    if tmpl_pdb.is_file():
        by_atom_key: dict[str, list[int]] = {}
        link_keys: list[tuple[str, str]] = []
        for line in tmpl_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
            if len(line) >= 54 and (line.startswith("ATOM") or line.startswith("HETATM")):
                if len(line) >= 27:
                    key = line[12:16] + line[21:27]
                    by_atom_key.setdefault(key, []).append(len(atoms))
                slot = int(round(float(line[30:38])))
                tok = slot // dense
                het = line.startswith("HETATM")
                name = line[12:16].strip()
                res = line[17:20].strip()
                seq = int(line[22:26])
                ic_ch = line[26] if len(line) > 26 else " "
                icode = " " if (ic_ch == " " or "0" <= ic_ch <= "9") else ic_ch
                elem = line[76:].strip() if len(line) > 76 else ""
                mol = 0
                if residue_of is not None and is_dna is not None and is_rna is not None:
                    mol = 4 if int(residue_of[tok]) < 0 else (2 if int(is_dna[tok]) else (3 if int(is_rna[tok]) else 1))
                atoms.append(
                    ScoreAtom(
                        slot=slot,
                        chain=chain_label(int(asym[tok]), chain_names),
                        res=res,
                        name=name,
                        element=elem,
                        comp=res,
                        seq=seq,
                        icode=icode,
                        het=het,
                        molecule=mol,
                    )
                )
            elif line.startswith("LINK") and len(line) >= 57:
                link_keys.append((line[12:16] + line[21:27], line[42:46] + line[51:57]))
        for k1, k2 in link_keys:
            a_list = by_atom_key.get(k1)
            b_list = by_atom_key.get(k2)
            if a_list and b_list and len(a_list) == 1 and len(b_list) == 1:
                links.append((a_list[0], b_list[0]))

        comp_path = ddir / "components.txt"
        if comp_path.is_file():
            code_of: dict[int, str] = {}
            for line in comp_path.read_text(encoding="utf-8", errors="replace").splitlines():
                parts = line.split()
                if len(parts) >= 3:
                    frm, cnt, code = int(parts[0]), int(parts[1]), parts[2]
                    for k in range(cnt):
                        code_of[frm + k] = code
            for a in atoms:
                c = code_of.get(a.slot // dense)
                if c is not None and c.startswith(a.res):
                    a.comp = c
    else:
        n = int(meta["batch.tokens"])
        aatype = tensors["batch.aatype"].reshape((n,))
        names = tensors["batch.refAtomNameChars"].reshape((n * dense, 4))
        elem = tensors["batch.refElement"].reshape((n * dense,))
        mask = tensors["batch.predDenseAtomMask"].reshape((n * dense,))
        res_idx = tensors["batch.residueIndex"].reshape((n,))
        for t in range(n):
            for k in range(dense):
                slot = t * dense + k
                if mask[slot] <= 0.0:
                    continue
                nm = "".join(chr(int(ch) + 32) for ch in names[slot] if int(ch) > 0).strip()
                res = _RES20[int(aatype[t])] if 0 <= int(aatype[t]) < 20 else "UNK"
                atoms.append(
                    ScoreAtom(
                        slot=slot,
                        chain=chain_label(int(asym[t]), chain_names),
                        res=res,
                        name=nm,
                        element="H" if int(elem[slot]) == 1 else "C",
                        comp=res,
                        seq=int(res_idx[t]),
                        icode=" ",
                        het=False,
                        molecule=1,
                    )
                )

    chains = build_score_chains(atoms)
    return atoms, chains, links, chain_names


def build_score_chains(atoms: Sequence[ScoreAtom]) -> list[ScoreChain]:
    chains: list[ScoreChain] = []
    for idx, a in enumerate(atoms):
        if not chains or chains[-1].id != a.chain:
            chains.append(ScoreChain(id=a.chain))
        c = chains[-1]
        key = f"{a.seq}{a.icode}{a.res}"
        if not c.residues or c.residues[-1].key != key:
            aa = _AMINO_ACIDS.get(a.res, "X")
            c.residues.append(ScoreResidue(atoms=[], aa=aa, key=key))
            if (a.res in _AMINO_ACIDS or a.res == "UNK") and not a.het:
                c.protein = True
                c.polymer = True
            if a.res in _NUCLEOTIDES and not a.het:
                c.polymer = True
            if a.molecule == 1:
                c.protein = True
                c.polymer = True
            if a.molecule in (2, 3):
                c.polymer = True
        c.residues[-1].atoms.append(idx)
    return chains


def has_clash_chain_pairs(
    atoms: Sequence[ScoreAtom],
    chains: Sequence[ScoreChain],
    coords_flat: np.ndarray,  # [A, 3]
) -> bool:
    """Protenix/Mol-1 polymer chain-pair clash test (scores.cuh:262-282).

    Matches native 3-decimal PDB rounding converted to FP32 before squared-distance
    comparison, with immediate early exit once the clash threshold is exceeded.
    """
    poly_pts: list[np.ndarray] = []
    for c in chains:
        if not c.polymer:
            continue
        slots = [atoms[i].slot for r in c.residues for i in r.atoms]
        if slots:
            # Round to 3 decimals as formatted in PDB/CIF, then evaluate in FP32 like scores.cuh.
            pts = np.round(coords_flat[slots].astype(np.float64), 3).astype(np.float32)
            poly_pts.append(pts)
    if len(poly_pts) < 2:
        return False

    cutoff_sq = np.float32(1.1 * 1.1)
    cutoff_margin = np.float32(1.1)
    for a_idx in range(len(poly_pts) - 1):
        pa = poly_pts[a_idx]
        for b_idx in range(a_idx + 1, len(poly_pts)):
            pb = poly_pts[b_idx]
            # Quick AABB reject before pairwise distances
            if np.any(pa.max(axis=0) + cutoff_margin < pb.min(axis=0)) or np.any(
                pb.max(axis=0) + cutoff_margin < pa.min(axis=0)
            ):
                continue
            min_len = min(pa.shape[0], pb.shape[0])
            close = 0
            chunk = 512
            for s in range(0, pa.shape[0], chunk):
                diff = pa[s : s + chunk, None, :] - pb[None, :, :]
                d2 = np.sum(diff * diff, axis=-1, dtype=np.float32)
                close += int(np.sum(d2 < cutoff_sq))
                if close > 100 or (min_len > 0 and close / float(min_len) > 0.5):
                    return True
    return False


def rebuild_cterminal_oxygens(
    atoms: Sequence[ScoreAtom],
    chains: Sequence[ScoreChain],
    coords: np.ndarray,  # [A, 3]
) -> np.ndarray:
    """Mol-1 C-terminal OXT reflection across C->CA axis (scores.cuh:379-387)."""
    y = np.array(coords, dtype=np.float32, copy=True)
    for c in chains:
        if not c.residues:
            continue
        last_atoms = c.residues[-1].atoms
        by_name: dict[str, int] = {}
        for i in last_atoms:
            by_name.setdefault(atoms[i].name, atoms[i].slot)
        if not all(k in by_name for k in ("C", "CA", "O", "OXT")):
            continue
        p_c = coords[by_name["C"]].astype(np.float64)
        p_ca = coords[by_name["CA"]].astype(np.float64)
        p_o = coords[by_name["O"]].astype(np.float64)
        p_oxt = coords[by_name["OXT"]].astype(np.float64)
        b = p_o if float(np.linalg.norm(p_o - p_c)) <= float(np.linalg.norm(p_oxt - p_c)) else p_oxt
        length = max(float(np.linalg.norm(p_ca - p_c)), 1e-8)
        u = (p_ca - p_c) / length
        v = b - p_c
        vu = float(np.dot(v, u))
        y[by_name["O"]] = b.astype(np.float32)
        y[by_name["OXT"]] = (p_c + 2.0 * vu * u - v).astype(np.float32)
    return y


def _write_cif(
    path: Path,
    coords: np.ndarray,
    bfactors: np.ndarray | None,
    atoms: Sequence[ScoreAtom],
    chains: Sequence[ScoreChain],
    links: Sequence[tuple[int, int]],
) -> list[int]:
    """Write AF3-compatible mmCIF matching ``structure.h:111-235``."""
    has_polymer = any(c.polymer for c in chains)
    has_ligand = any(not c.polymer for c in chains)

    entity_of: list[int] = []
    first_of_entity: list[int] = []
    by_content: dict[str, int] = {}
    for c_idx, c in enumerate(chains):
        key = ("P" if c.polymer else "L") + "".join(f" {atoms[r.atoms[0]].comp}" for r in c.residues)
        eid = by_content.get(key)
        if eid is None:
            eid = len(first_of_entity) + 1
            by_content[key] = eid
            first_of_entity.append(c_idx)
        entity_of.append(eid)

    def _poly_type(c: ScoreChain) -> str:
        if c.protein:
            return "polypeptide(L)"
        for r in c.residues:
            a0 = atoms[r.atoms[0]]
            if a0.molecule == 2 or a0.res in _DNA_RES:
                return "polydeoxyribonucleotide"
        return "polyribonucleotide"

    def _ins(ch: str) -> str:
        return "." if ch == " " else ch

    name = "".join(ch if ("!" <= ch <= "~") else "_" for ch in path.stem) or "model"
    out: list[str] = [
        f"data_{name}\n#\n_entry.id '{name}'\n#\nloop_\n_entity.id\n_entity.type\n"
    ]
    for e_idx, c_idx in enumerate(first_of_entity, start=1):
        out.append(f"{e_idx} {'polymer' if chains[c_idx].polymer else 'non-polymer'}\n")

    if has_polymer:
        out.append("#\nloop_\n_entity_poly.entity_id\n_entity_poly.type\n")
        for e_idx, c_idx in enumerate(first_of_entity, start=1):
            if chains[c_idx].polymer:
                out.append(f"{e_idx} {_poly_type(chains[c_idx])}\n")
        out.append("#\nloop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n_entity_poly_seq.hetero\n")
        for e_idx, c_idx in enumerate(first_of_entity, start=1):
            c = chains[c_idx]
            if not c.polymer:
                continue
            for r_idx, r in enumerate(c.residues, start=1):
                out.append(f"{e_idx} {r_idx} {atoms[r.atoms[0]].comp} n\n")

    out.append("#\nloop_\n_struct_asym.id\n_struct_asym.entity_id\n")
    for c_idx, c in enumerate(chains):
        out.append(f"{c.id} {entity_of[c_idx]}\n")

    if has_polymer:
        out.append(
            "#\nloop_\n_pdbx_poly_seq_scheme.asym_id\n_pdbx_poly_seq_scheme.entity_id\n"
            "_pdbx_poly_seq_scheme.seq_id\n_pdbx_poly_seq_scheme.mon_id\n"
            "_pdbx_poly_seq_scheme.pdb_seq_num\n_pdbx_poly_seq_scheme.auth_seq_num\n"
            "_pdbx_poly_seq_scheme.pdb_strand_id\n_pdbx_poly_seq_scheme.pdb_ins_code\n"
            "_pdbx_poly_seq_scheme.hetero\n"
        )
        for c_idx, c in enumerate(chains):
            if not c.polymer:
                continue
            for k, r in enumerate(c.residues, start=1):
                a0 = atoms[r.atoms[0]]
                out.append(f"{c.id} {entity_of[c_idx]} {k} {a0.comp} {a0.seq} {a0.seq} {c.id} {_ins(a0.icode)} n\n")

    if has_ligand:
        out.append(
            "#\nloop_\n_pdbx_nonpoly_scheme.asym_id\n_pdbx_nonpoly_scheme.entity_id\n"
            "_pdbx_nonpoly_scheme.mon_id\n_pdbx_nonpoly_scheme.pdb_seq_num\n"
            "_pdbx_nonpoly_scheme.auth_seq_num\n_pdbx_nonpoly_scheme.pdb_strand_id\n"
            "_pdbx_nonpoly_scheme.pdb_ins_code\n"
        )
        for c_idx, c in enumerate(chains):
            if c.polymer:
                continue
            for r in c.residues:
                a0 = atoms[r.atoms[0]]
                out.append(f"{c.id} {entity_of[c_idx]} {a0.comp} {a0.seq} {a0.seq} {c.id} {_ins(a0.icode)}\n")

    out.append(
        "#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n_atom_site.occupancy\n"
    )
    if bfactors is not None:
        out.append("_atom_site.B_iso_or_equiv\n")
    out.append("_atom_site.auth_seq_id\n_atom_site.auth_asym_id\n_atom_site.pdbx_PDB_model_num\n")

    label_seq = ["."] * len(atoms)
    for c in chains:
        if c.polymer:
            for k, r in enumerate(c.residues, start=1):
                s_k = str(k)
                for i in r.atoms:
                    label_seq[i] = s_k

    order: list[int] = []
    serial = 1
    for c_idx, c in enumerate(chains):
        eid = entity_of[c_idx]
        for r in c.residues:
            for i in r.atoms:
                a = atoms[i]
                order.append(a.slot)
                el = a.element or a.name[:1]
                atom_id = f'"{a.name}"' if "'" in a.name else a.name
                x, y, z = float(coords[a.slot, 0]), float(coords[a.slot, 1]), float(coords[a.slot, 2])
                rec = "HETATM" if a.het else "ATOM"
                ic = "?" if a.icode == " " else a.icode
                if bfactors is not None:
                    bf = float(bfactors[a.slot])
                    out.append(
                        f"{rec} {serial} {el} {atom_id} . {a.comp} {a.chain} {eid} {label_seq[i]} "
                        f"{ic} {x:.3f} {y:.3f} {z:.3f} 1.00 {bf:.2f} {a.seq} {a.chain} 1\n"
                    )
                else:
                    out.append(
                        f"{rec} {serial} {el} {atom_id} . {a.comp} {a.chain} {eid} {label_seq[i]} "
                        f"{ic} {x:.3f} {y:.3f} {z:.3f} 1.00 {a.seq} {a.chain} 1\n"
                    )
                serial += 1

    if links:
        out.append("#\nloop_\n_struct_conn.id\n_struct_conn.conn_type_id\n")
        for p in (1, 2):
            out.append(
                f"_struct_conn.ptnr{p}_label_asym_id\n_struct_conn.ptnr{p}_label_comp_id\n"
                f"_struct_conn.ptnr{p}_label_seq_id\n_struct_conn.ptnr{p}_auth_seq_id\n"
                f"_struct_conn.ptnr{p}_label_atom_id\n_struct_conn.ptnr{p}_auth_asym_id\n"
            )
        for k, (i1, i2) in enumerate(links, start=1):
            a1, a2 = atoms[i1], atoms[i2]
            out.append(
                f'{k} covale {a1.chain} {a1.comp} {label_seq[i1]} {a1.seq} "{a1.name}" {a1.chain} '
                f'{a2.chain} {a2.comp} {label_seq[i2]} {a2.seq} "{a2.name}" {a2.chain}\n'
            )

    out.append("#\n")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(out), encoding="utf-8")
    return order


def _write_pdb(
    path: Path,
    coords: np.ndarray,
    bfactors: np.ndarray | None,
    atoms: Sequence[ScoreAtom],
    chains: Sequence[ScoreChain],
) -> list[int]:
    """Write standard PDB output when ``--out=*.pdb`` is requested."""
    order: list[int] = []
    lines: list[str] = []
    serial = 1
    for c in chains:
        for r in c.residues:
            for i in r.atoms:
                a = atoms[i]
                order.append(a.slot)
                el = (a.element or a.name[:1])[:2]
                atom_field = f"{a.name:<4}" if len(a.name) >= 4 else f" {a.name:<3}"
                x, y, z = float(coords[a.slot, 0]), float(coords[a.slot, 1]), float(coords[a.slot, 2])
                bf = float(bfactors[a.slot]) if bfactors is not None else 0.0
                rec = "HETATM" if a.het else "ATOM  "
                ch1 = a.chain[:1] or "A"
                lines.append(
                    f"{rec}{serial % 100000:5d} {atom_field} {a.res:>3} {ch1}{a.seq % 10000:4d}{a.icode}   "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{bf:6.2f}          {el:>2}\n"
                )
                serial += 1
        lines.append("TER\n")
    lines.append("END\n")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(lines), encoding="utf-8")
    return order


def write_structure(
    path: str | os.PathLike[str],
    coords: np.ndarray,
    bfactors: np.ndarray | None,
    atoms: Sequence[ScoreAtom],
    chains: Sequence[ScoreChain],
    links: Sequence[tuple[int, int]],
) -> list[int]:
    """Apply Mol-1 C-terminal OXT repair and write ``.cif`` or ``.pdb``."""
    out_path = Path(path)
    repaired = rebuild_cterminal_oxygens(atoms, chains, coords)
    if str(out_path) == "/dev/null":
        return [atoms[i].slot for c in chains for r in c.residues for i in r.atoms]
    if out_path.suffix.lower() == ".cif":
        return _write_cif(out_path, repaired, bfactors, atoms, chains, links)
    return _write_pdb(out_path, repaired, bfactors, atoms, chains)


# ---------------------------------------------------------------------------
# Sample confidence reduction & JSON writers
# ---------------------------------------------------------------------------


def score_sample(
    *,
    coords: np.ndarray,         # [T*24, 3]
    plddt: np.ndarray,          # [T*24]
    pae: np.ndarray,            # [T, T]
    tm_global: np.ndarray,      # [T, T]
    tm_chain: np.ndarray,       # [T, T]
    contact_probs: np.ndarray,  # [T, T]
    layout: PtmLayout,
    frame_mask: np.ndarray,     # [T] bool
    seq_mask: np.ndarray,       # [T] float
    asym_global: np.ndarray,    # [T] int (batch.asymId for global ipTM)
    pred_atom_mask: np.ndarray, # [T*24] float
    atoms: Sequence[ScoreAtom],
    chains: Sequence[ScoreChain],
) -> dict[str, Any]:
    """Compute exact Protenix/Mol-1 scalar and per-chain metrics for one sample."""
    n = int(seq_mask.shape[0])
    live = seq_mask > 0.0
    anchors = live & frame_mask

    # Global pTM and ipTM (confidence.cuh:539-559)
    ptm = float("nan")
    iptm_raw = float("nan")
    live_f = live.astype(np.float64)
    n_live = float(np.sum(live_f))
    if n_live > 0.0 and np.any(anchors):
        row_means = (tm_global.astype(np.float64) @ live_f) / n_live
        anc_vals = row_means[anchors]
        if np.any(np.isnan(anc_vals)):
            ptm = float("nan")
        else:
            ptm = float(np.max(anc_vals))

        inter = live[:, None] & live[None, :] & (asym_global[:, None] != asym_global[None, :])
        inter_cnt = np.sum(inter, axis=1)
        valid_inter = anchors & (inter_cnt > 0)
        if np.any(valid_inter):
            inter_sum = np.sum(np.where(inter, tm_global.astype(np.float64), 0.0), axis=1)
            inter_vals = inter_sum[valid_inter] / inter_cnt[valid_inter]
            iptm_raw = float("nan") if np.any(np.isnan(inter_vals)) else float(np.max(inter_vals))

    # protenixScores=True: single-chain ipTM is 0.0 (scores.cuh:258)
    iptm = 0.0 if math.isnan(iptm_raw) else iptm_raw

    # Chain-level interface TM scores (ptm.h:125-169)
    nc = layout.nc
    row_sum = np.zeros((n, nc), dtype=np.float64)
    for b in range(nc):
        col_mask = layout.of == b
        if np.any(col_mask):
            row_sum[:, b] = np.sum(tm_chain[:, col_mask].astype(np.float64), axis=1)

    def _best(frm: int, to: int) -> float:
        if layout.count[to] <= 0:
            return -math.inf
        sel = (layout.of == frm) & frame_mask
        if not np.any(sel):
            return -math.inf
        vals = row_sum[sel, to] / float(layout.count[to])
        if np.any(np.isnan(vals)):
            return float("nan")
        return float(np.max(vals))

    pair_iptm = [[float("nan")] * nc for _ in range(nc)]
    for a in range(nc):
        for b in range(nc):
            x = _best(a, b)
            y = -math.inf if a == b else _best(b, a)
            if math.isnan(x) or math.isnan(y):
                pair_iptm[a][b] = float("nan")
            else:
                mx = max(x, y)
                pair_iptm[a][b] = float("nan") if mx == -math.inf else mx

    chain_ptm = [pair_iptm[a][a] for a in range(nc)]
    chain_iptm: list[float] = []
    for a in range(nc):
        vals = [pair_iptm[a][b] for b in range(nc) if b != a and math.isfinite(pair_iptm[a][b])]
        chain_iptm.append(sum(vals) / len(vals) if vals else float("nan"))

    # Validate all live outputs before publishing any sample (block NaN/Inf coords or confidences).
    am = pred_atom_mask > 0.0
    if np.any(am):
        if not np.all(np.isfinite(coords[am])):
            raise RuntimeError("Non-finite predicted atom coordinates in Mol-1 sample")
        if not np.all(np.isfinite(plddt[am])):
            raise RuntimeError("Non-finite predicted atom pLDDT in Mol-1 sample")
    sm_bool = seq_mask > 0.0
    if np.any(sm_bool):
        pair_valid = sm_bool[:, None] & sm_bool[None, :]
        if not np.all(np.isfinite(pae[pair_valid])):
            raise RuntimeError("Non-finite PAE values in Mol-1 sample")
        if not np.all(np.isfinite(contact_probs[pair_valid])):
            raise RuntimeError("Non-finite contact_probs values in Mol-1 sample")
    if not math.isfinite(ptm) or not math.isfinite(iptm):
        raise RuntimeError(f"Non-finite pTM/ipTM in Mol-1 sample (ptm={ptm}, iptm={iptm})")

    mean_plddt = float(np.sum(plddt[am]) / max(int(np.sum(am)), 1))

    # Protenix has_clash & ranking_score (scores.cuh:289-290; no disorder term in Protenix/Mol-1)
    clash = has_clash_chain_pairs(atoms, chains, coords)
    ranking_score = 0.8 * iptm + 0.2 * ptm - (100.0 if clash else 0.0)

    return {
        "ptm": ptm,
        "iptm": iptm,
        "chain_ptm": chain_ptm,
        "chain_iptm": chain_iptm,
        "chain_pair_iptm": pair_iptm,
        "mean_plddt": mean_plddt,
        "has_clash": clash,
        "fraction_disordered": None,
        "ranking_score": ranking_score,
        "pae": pae,
        "plddt": plddt,
        "contact_probs": contact_probs,
    }


def write_confidences(
    struct_path: str | os.PathLike[str],
    order: Sequence[int],
    *,
    meta: Mapping[str, float],
    tensors: Mapping[str, np.ndarray],
    layout: PtmLayout,
    frame_mask: np.ndarray,
    chain_names: Sequence[str],
    scores: Mapping[str, Any],
) -> None:
    """Write ``<stem>_confidences.json`` and ``<stem>_summary_confidences.json`` (sampler.cuh:666)."""
    sp = Path(struct_path)
    if str(sp) == "/dev/null":
        return
    stem = sp.with_suffix("") if sp.suffix.lower() in (".cif", ".pdb") else sp
    n = int(meta["batch.tokens"])
    dense = int(meta["batch.dense"])
    asym = tensors["batch.outputAsymId" if "batch.outputAsymId" in tensors else "batch.asymId"].reshape((n,))
    res = tensors["batch.residueIndex"].reshape((n,))

    plddt: np.ndarray = scores["plddt"]
    pae: np.ndarray = scores["pae"]
    contact: np.ndarray = scores["contact_probs"]
    nc = layout.nc

    # 1. <stem>_confidences.json
    atom_chain_ids = [chain_label(int(asym[slot // dense]), chain_names) for slot in order]
    atom_plddts = [round(float(plddt[slot]), 2) for slot in order]
    token_chain_ids = [chain_label(int(asym[i]), chain_names) for i in range(n)]
    token_res_ids = [int(res[i]) for i in range(n)]
    conf_payload = {
        "atom_chain_ids": atom_chain_ids,
        "atom_plddts": atom_plddts,
        "contact_probs": np.round(contact.astype(np.float64), 2).tolist(),
        "pae": np.round(pae.astype(np.float64), 2).tolist(),
        "token_chain_ids": token_chain_ids,
        "token_res_ids": token_res_ids,
    }
    Path(f"{stem}_confidences.json").write_text(
        json.dumps(conf_payload, allow_nan=False) + "\n", encoding="utf-8"
    )

    # 2. <stem>_summary_confidences.json
    def _opt(v: float, ndigits: int = 4) -> float | None:
        return round(float(v), ndigits) if math.isfinite(v) else None

    chain_ids_str = [chain_label(cid, chain_names) for cid in layout.ids]
    id_to_idx = {cid: idx for idx, cid in enumerate(layout.ids)}

    # chain_pair_max_contact (sequence neighbours |res_i - res_j| <= 6 excluded intra-chain)
    max_contact = np.full((nc, nc), -1.0, dtype=np.float64)
    for a in range(nc):
        ia = np.nonzero(layout.of == a)[0]
        if ia.size == 0:
            continue
        for b in range(a, nc):
            ib = np.nonzero(layout.of == b)[0]
            if ib.size == 0:
                continue
            sub = contact[np.ix_(ia, ib)]
            if a == b:
                valid_pair = np.abs(res[ia][:, None] - res[ib][None, :]) > 6
                if np.any(valid_pair):
                    mv = float(np.max(sub[valid_pair]))
                    max_contact[a, a] = mv
            else:
                mv = float(np.max(sub))
                max_contact[a, b] = max_contact[b, a] = mv

    # chain_plddt (mean atom pLDDT per chain over structure atoms)
    cp_sum = [0.0] * nc
    cp_cnt = [0] * nc
    for slot in order:
        ci = id_to_idx.get(int(asym[slot // dense]), -1)
        if ci >= 0:
            cp_sum[ci] += float(plddt[slot])
            cp_cnt[ci] += 1
    chain_plddt = [_opt(cp_sum[a] / cp_cnt[a], 2) if cp_cnt[a] > 0 else None for a in range(nc)]

    # chain_pair_pae_min (anchored on tokens with frames)
    pae_min = [[None] * nc for _ in range(nc)]
    for a in range(nc):
        ia = np.nonzero((layout.of == a) & frame_mask)[0]
        if ia.size == 0:
            continue
        for b in range(nc):
            ib = np.nonzero(layout.of == b)[0]
            if ib.size == 0:
                continue
            pae_min[a][b] = _opt(float(np.min(pae[np.ix_(ia, ib)])), 2)

    summary: dict[str, Any] = {
        "chain_ids": chain_ids_str,
        "chain_pair_iptm": [[_opt(v, 4) for v in row] for row in scores["chain_pair_iptm"]],
        "chain_pair_max_contact": [
            [_opt(max_contact[a, b], 2) if max_contact[a, b] >= 0.0 else None for b in range(nc)]
            for a in range(nc)
        ],
        "chain_plddt": chain_plddt,
        "chain_ptm": [_opt(v, 4) for v in scores["chain_ptm"]],
    }
    if nc > 1:
        summary["chain_iptm"] = [_opt(v, 4) for v in scores["chain_iptm"]]
    summary["chain_pair_pae_min"] = pae_min
    if math.isfinite(scores["iptm"]):
        summary["iptm"] = _opt(scores["iptm"], 4)
    summary["ptm"] = _opt(scores["ptm"], 4)
    summary["ranking_score"] = _opt(scores["ranking_score"], 4)
    summary["fraction_disordered"] = scores.get("fraction_disordered")
    summary["has_clash"] = 1.0 if scores["has_clash"] else 0.0
    summary["mean_plddt"] = _opt(scores["mean_plddt"], 2)

    Path(f"{stem}_summary_confidences.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
