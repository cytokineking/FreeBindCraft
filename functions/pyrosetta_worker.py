#!/usr/bin/env python3
# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Standalone persistent CPU worker subprocess for PyRosetta FastRelax and scoring.

Intentionally avoids importing ``functions.*`` so worker processes never pull in
JAX, CUDA, PyTorch, or ColabDesign, keeping each CPU worker lightweight and free
of GPU context contention. Communicates over line-delimited JSON on stdin/stdout
while redirecting C++ Rosetta stdout noise to stderr.
"""
from __future__ import annotations

import importlib.util
import json
import os
import pathlib
import sys
import time
import traceback
from typing import Any

_VALID_PDB_PREFIXES = ("ATOM", "HETATM", "MODEL", "TER", "END", "LINK", "CONECT", "SSBOND")
_HYDROPHOBIC_AA = frozenset("ACFGILMPVWY")
_THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def _load_scoring_cache():
    """Load functions/scoring_cache.py directly without executing functions/__init__.py."""
    cache_path = pathlib.Path(__file__).resolve().with_name("scoring_cache.py")
    if not cache_path.is_file():
        return None
    spec = importlib.util.spec_from_file_location("_fbc_pyro_worker_scoring_cache", str(cache_path))
    if spec is None or spec.loader is None:
        return None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _clean_pdb_file(pdb_file: str) -> None:
    with open(pdb_file, "r", encoding="utf-8", errors="replace") as f_in:
        relevant_lines = [line for line in f_in if line.startswith(_VALID_PDB_PREFIXES)]
    with open(pdb_file, "w", encoding="utf-8") as f_out:
        f_out.writelines(relevant_lines)


def _hotspot_residues_standalone(
    pdb_file: str,
    binder_chain: str = "B",
    atom_distance_cutoff: float = 4.0,
    scoring_cache_mod: Any = None,
) -> dict[int, str]:
    """Exact mirror of ``functions.biopython_utils.hotspot_residues`` without JAX imports."""
    import numpy as np
    from scipy.spatial import cKDTree

    if scoring_cache_mod is not None:
        parsed = scoring_cache_mod.get_parsed_pdb(pdb_file)
        binder_data = parsed.chains.get(binder_chain)
        if binder_data is None or len(binder_data.all_coords) == 0:
            return {}
        target_chains = [cid for cid in parsed.chain_order if cid != binder_chain]
        target_arrays = [
            parsed.chains[cid].all_coords
            for cid in target_chains
            if len(parsed.chains[cid].all_coords) > 0
        ]
        if not target_arrays:
            return {}
        target_coords = (
            target_arrays[0] if len(target_arrays) == 1 else np.concatenate(target_arrays, axis=0)
        )
        binder_tree = cKDTree(binder_data.all_coords)
        target_tree = cKDTree(target_coords)
        pairs = binder_tree.query_ball_tree(target_tree, atom_distance_cutoff)
        interacting: dict[int, str] = {}
        for binder_idx, close_indices in enumerate(pairs):
            if not close_indices:
                continue
            aa = _THREE_TO_ONE.get(binder_data.all_resname[binder_idx])
            if aa is not None:
                interacting[int(binder_data.all_resseq[binder_idx])] = aa
        return interacting

    # Minimal pure-BioPython fallback if scoring_cache is unavailable
    from Bio.PDB import PDBParser

    structure = PDBParser(QUIET=True).get_structure("complex", pdb_file)
    model = next(structure.get_models())
    if binder_chain not in model:
        return {}
    b_coords, b_resseq, b_resname = [], [], []
    t_coords = []
    for chain in model:
        cid = chain.id
        for res in chain:
            rname = res.get_resname().strip()
            rseq = int(res.id[1])
            for atom in res:
                coord = atom.get_coord()
                if cid == binder_chain:
                    b_coords.append(coord)
                    b_resseq.append(rseq)
                    b_resname.append(rname)
                else:
                    t_coords.append(coord)
    if not b_coords or not t_coords:
        return {}
    pairs = cKDTree(np.asarray(b_coords)).query_ball_tree(
        cKDTree(np.asarray(t_coords)), atom_distance_cutoff
    )
    interacting = {}
    for idx, close in enumerate(pairs):
        if close:
            aa = _THREE_TO_ONE.get(b_resname[idx])
            if aa is not None:
                interacting[b_resseq[idx]] = aa
    return interacting


class _PyRosettaRuntime:
    """Lazy initialized PyRosetta session inside one isolated CPU worker process."""

    def __init__(self) -> None:
        self._initialized = False
        self._init_flags: str | None = None
        self.pr = None
        self.MoveMap = None
        self.ChainSelector = None
        self.AlignChainMover = None
        self.InterfaceAnalyzerMover = None
        self.FastRelax = None
        self.XmlObjects = None
        self.scorefxn = None
        self._scoring_cache = None

    def ensure_init(self, init_flags: str) -> float:
        if self._initialized:
            return 0.0
        t0 = time.monotonic()
        import pyrosetta as pr
        from pyrosetta.rosetta.core.kinematics import MoveMap
        from pyrosetta.rosetta.core.select.residue_selector import ChainSelector
        from pyrosetta.rosetta.protocols.analysis import InterfaceAnalyzerMover
        from pyrosetta.rosetta.protocols.relax import FastRelax
        from pyrosetta.rosetta.protocols.rosetta_scripts import XmlObjects
        from pyrosetta.rosetta.protocols.simple_moves import AlignChainMover

        pr.init(str(init_flags))
        self.pr = pr
        self.MoveMap = MoveMap
        self.ChainSelector = ChainSelector
        self.AlignChainMover = AlignChainMover
        self.InterfaceAnalyzerMover = InterfaceAnalyzerMover
        self.FastRelax = FastRelax
        self.XmlObjects = XmlObjects
        self.scorefxn = pr.get_fa_scorefxn()
        self._scoring_cache = _load_scoring_cache()
        self._init_flags = str(init_flags)
        self._initialized = True
        return time.monotonic() - t0

    def relax(self, pdb_file: str, relaxed_pdb_path: str) -> float:
        """Exact mirror of ``pyrosetta_utils._pr_relax_with_scoring_backend`` with atomic write."""
        t0 = time.monotonic()
        pr = self.pr
        pose = pr.pose_from_pdb(pdb_file)
        start_pose = pose.clone()

        mmf = self.MoveMap()
        mmf.set_chi(True)
        mmf.set_bb(True)
        mmf.set_jump(False)

        fastrelax = self.FastRelax()
        scorefxn = pr.get_fa_scorefxn()
        fastrelax.set_scorefxn(scorefxn)
        fastrelax.set_movemap(mmf)
        fastrelax.max_iter(200)
        fastrelax.min_type("lbfgs_armijo_nonmonotone")
        fastrelax.constrain_relax_to_start_coords(True)
        fastrelax.apply(pose)

        align = self.AlignChainMover()
        align.source_chain(0)
        align.target_chain(0)
        align.pose(start_pose)
        align.apply(pose)

        for resid in range(1, pose.total_residue() + 1):
            if pose.residue(resid).is_protein():
                bfactor = start_pose.pdb_info().bfactor(resid, 1)
                for atom_id in range(1, pose.residue(resid).natoms() + 1):
                    pose.pdb_info().bfactor(resid, atom_id, bfactor)

        out_dir = os.path.dirname(os.path.abspath(relaxed_pdb_path))
        os.makedirs(out_dir, exist_ok=True)
        tmp_path = os.path.join(
            out_dir,
            f".{os.path.basename(relaxed_pdb_path)}.{os.getpid()}.tmp.pdb",
        )
        try:
            pose.dump_pdb(tmp_path)
            _clean_pdb_file(tmp_path)
            os.replace(tmp_path, relaxed_pdb_path)
        finally:
            if os.path.exists(tmp_path):
                try:
                    os.remove(tmp_path)
                except OSError:
                    pass
        return time.monotonic() - t0

    def score_interface(self, pdb_file: str, binder_chain: str = "B") -> tuple[dict[str, Any], dict[str, int], str, float]:
        """Exact mirror of ``pyrosetta_utils.score_interface`` on the cleaned relaxed PDB."""
        t0 = time.monotonic()
        pr = self.pr
        pose = pr.pose_from_pdb(pdb_file)

        iam = self.InterfaceAnalyzerMover()
        interface = "A_B"
        docking_partners_type = getattr(pr.rosetta.core.pose, "DockingPartners", None)
        if docking_partners_type is not None:
            interface = docking_partners_type.docking_partners_from_string(interface)
        iam.set_interface(interface)
        scorefxn = pr.get_fa_scorefxn()
        iam.set_scorefunction(scorefxn)
        iam.set_compute_packstat(True)
        iam.set_compute_interface_energy(True)
        iam.set_calc_dSASA(True)
        iam.set_calc_hbond_sasaE(True)
        iam.set_compute_interface_sc(True)
        iam.set_pack_separated(True)
        iam.apply(pose)

        interface_AA = {aa: 0 for aa in "ACDEFGHIKLMNPQRSTVWY"}
        interface_residues_set = _hotspot_residues_standalone(
            pdb_file,
            binder_chain=binder_chain,
            scoring_cache_mod=self._scoring_cache,
        )
        interface_residues_pdb_ids = []
        for pdb_res_num, aa_type in interface_residues_set.items():
            interface_AA[aa_type] += 1
            interface_residues_pdb_ids.append(f"{binder_chain}{pdb_res_num}")
        interface_nres = len(interface_residues_pdb_ids)
        interface_residues_str = ",".join(interface_residues_pdb_ids)

        hydrophobic_count = sum(interface_AA[aa] for aa in _HYDROPHOBIC_AA)
        interface_hydrophobicity = (
            (hydrophobic_count / interface_nres) * 100 if interface_nres != 0 else 0
        )

        interfacescore = iam.get_all_data()
        interface_sc = interfacescore.sc_value
        interface_interface_hbonds = interfacescore.interface_hbonds
        interface_dG = iam.get_interface_dG()
        interface_dSASA = iam.get_interface_delta_sasa()
        interface_packstat = iam.get_interface_packstat()
        interface_dG_SASA_ratio = interfacescore.dG_dSASA_ratio * 100
        buns_filter = self.XmlObjects.static_get_filter(
            '<BuriedUnsatHbonds report_all_heavy_atom_unsats="true" scorefxn="scorefxn" '
            'ignore_surface_res="false" use_ddG_style="true" dalphaball_sasa="1" '
            'probe_radius="1.1" burial_cutoff_apo="0.2" confidence="0" />'
        )
        interface_delta_unsat_hbonds = buns_filter.report_sm(pose)

        if interface_nres != 0:
            interface_hbond_percentage = (interface_interface_hbonds / interface_nres) * 100
            interface_bunsch_percentage = (interface_delta_unsat_hbonds / interface_nres) * 100
        else:
            interface_hbond_percentage = None
            interface_bunsch_percentage = None

        chain_design = self.ChainSelector(binder_chain)
        tem = pr.rosetta.core.simple_metrics.metrics.TotalEnergyMetric()
        tem.set_scorefunction(scorefxn)
        tem.set_residue_selector(chain_design)
        binder_score = tem.calculate(pose)

        bsasa = pr.rosetta.core.simple_metrics.metrics.SasaMetric()
        bsasa.set_residue_selector(chain_design)
        binder_sasa = bsasa.calculate(pose)
        interface_binder_fraction = (interface_dSASA / binder_sasa) * 100 if binder_sasa > 0 else 0

        binder_pose = {
            pose.pdb_info().chain(pose.conformation().chain_begin(i)): p
            for i, p in zip(range(1, pose.num_chains() + 1), pose.split_by_chain())
        }[binder_chain]
        layer_sel = pr.rosetta.core.select.residue_selector.LayerSelector()
        layer_sel.set_layers(pick_core=False, pick_boundary=False, pick_surface=True)
        surface_res = layer_sel.apply(binder_pose)

        exp_apol_count = 0
        total_count = 0
        for i in range(1, len(surface_res) + 1):
            if surface_res[i]:
                res = binder_pose.residue(i)
                if res.is_apolar() or res.name() in ("PHE", "TRP", "TYR"):
                    exp_apol_count += 1
                total_count += 1
        surface_hydrophobicity = exp_apol_count / total_count if total_count > 0 else 0.0

        interface_scores = {
            "binder_score": binder_score,
            "surface_hydrophobicity": surface_hydrophobicity,
            "interface_sc": interface_sc,
            "interface_packstat": interface_packstat,
            "interface_dG": interface_dG,
            "interface_dSASA": interface_dSASA,
            "interface_dG_SASA_ratio": interface_dG_SASA_ratio,
            "interface_fraction": interface_binder_fraction,
            "interface_hydrophobicity": interface_hydrophobicity,
            "interface_nres": interface_nres,
            "interface_interface_hbonds": interface_interface_hbonds,
            "interface_hbond_percentage": interface_hbond_percentage,
            "interface_delta_unsat_hbonds": interface_delta_unsat_hbonds,
            "interface_delta_unsat_hbonds_percentage": interface_bunsch_percentage,
        }
        interface_scores = {
            k: round(v, 2) if isinstance(v, float) else v
            for k, v in interface_scores.items()
        }
        return interface_scores, interface_AA, interface_residues_str, (time.monotonic() - t0)


def _install_parent_death_signal() -> None:
    """On Linux, ask the kernel to deliver SIGTERM if the parent process dies unexpectedly."""
    if not sys.platform.startswith("linux"):
        return
    try:
        import ctypes
        import signal as _sig

        parent_pid = os.getppid()
        libc = ctypes.CDLL("libc.so.6", use_errno=True)
        PR_SET_PDEATHSIG = 1
        libc.prctl(PR_SET_PDEATHSIG, int(_sig.SIGTERM), 0, 0, 0)
        if os.getppid() != parent_pid:
            os._exit(143)
    except Exception:
        pass


def _serve() -> int:
    _install_parent_death_signal()
    # Keep a private fd for JSON responses and redirect OS fd 1 -> fd 2 so Rosetta C++
    # stdout messages can never corrupt the line-delimited JSON protocol.
    proto_fd = os.dup(1)
    os.dup2(2, 1)
    proto_out = os.fdopen(proto_fd, "w", encoding="utf-8", buffering=1)
    rt = _PyRosettaRuntime()

    def _send(obj: dict[str, Any]) -> None:
        proto_out.write(json.dumps(obj) + "\n")
        proto_out.flush()

    try:
        for raw_line in sys.stdin:
            line = raw_line.strip()
            if not line:
                continue
            req_id = None
            try:
                req = json.loads(line)
                req_id = req.get("id")
                cmd = req.get("cmd")
                if cmd == "shutdown":
                    _send({"id": req_id, "ok": True, "shutdown": True})
                    return 0
                if cmd == "ping":
                    _send({"id": req_id, "ok": True, "pid": os.getpid()})
                    continue
                if cmd == "init":
                    init_s = rt.ensure_init(req.get("init_flags", ""))
                    _send({"id": req_id, "ok": True, "pid": os.getpid(), "init_seconds": init_s})
                    continue
                if not rt._initialized:
                    rt.ensure_init(req.get("init_flags", ""))
                if cmd == "relax":
                    r_s = rt.relax(req["pdb_file"], req["relaxed_pdb_path"])
                    _send({"id": req_id, "ok": True, "relax_seconds": r_s})
                elif cmd == "score":
                    sc, aa, res_str, s_s = rt.score_interface(
                        req["pdb_file"],
                        binder_chain=req.get("binder_chain", "B"),
                    )
                    _send({
                        "id": req_id,
                        "ok": True,
                        "interface_scores": sc,
                        "interface_AA": aa,
                        "interface_residues": res_str,
                        "score_seconds": s_s,
                    })
                elif cmd == "relax_and_score":
                    r_s = rt.relax(req["pdb_file"], req["relaxed_pdb_path"])
                    sc, aa, res_str, s_s = rt.score_interface(
                        req["relaxed_pdb_path"],
                        binder_chain=req.get("binder_chain", "B"),
                    )
                    _send({
                        "id": req_id,
                        "ok": True,
                        "relax_seconds": r_s,
                        "score_seconds": s_s,
                        "interface_scores": sc,
                        "interface_AA": aa,
                        "interface_residues": res_str,
                    })
                else:
                    _send({"id": req_id, "ok": False, "error": f"Unknown command: {cmd!r}"})
            except Exception as exc:
                _send({
                    "id": req_id,
                    "ok": False,
                    "error": f"{type(exc).__name__}: {exc}",
                    "traceback": traceback.format_exc(limit=8),
                })
    finally:
        try:
            proto_out.close()
        except Exception:
            pass
    return 0


if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "serve":
        sys.exit(_serve())
    print("Usage: pyrosetta_worker.py serve", file=sys.stderr)
    sys.exit(2)
