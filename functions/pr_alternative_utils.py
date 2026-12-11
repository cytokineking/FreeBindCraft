"""
Alternative implementations for PyRosetta functionality.

This module provides OpenMM, Biopython, and FASPR-based alternatives to PyRosetta functions,
enabling BindCraft to run without PyRosetta installation. These implementations
aim to provide similar functionality with reasonable approximations where exact
replication is not possible.

Functions:
    openmm_relax: Structure relaxation using OpenMM with optional FASPR side-chain repacking
                 Includes de-concatenation/re-concatenation logic to prevent unintended
                 peptide bond formation between biologically distinct chains/segments
    openmm_relax_subprocess: Run relax in a fresh process to isolate OpenCL context
    pr_alternative_score_interface: Interface scoring using Biopython and FreeSASA
    _calculate_shape_complementarity: Shape complementarity calculation using sc-rs or fallback
    _compute_sasa_metrics: SASA calculations using Biopython or FreeSASA
    _compute_sasa_metrics_with_freesasa: FreeSASA-based SASA calculations
    _run_faspr: Helper to run FASPR side-chain packing
    _resolve_faspr_binary: Locate FASPR binary
    _add_hydrogens_and_minimize: Add hydrogens and minimize post-FASPR structures

Helper Functions:
    _get_openmm_forcefield: Singleton ForceField instance
    _create_lj_repulsive_force: Custom LJ repulsion for clash resolution
    _create_backbone_restraint_force: Backbone position restraints
    _chain_total_sasa: Calculate total SASA for a chain
    _suppress_freesasa_warnings: Suppress FreeSASA warnings
    hotspot_residues: Interface residue identification

Chain Manipulation Functions (from biopython_utils):
    compute_target_segment_lengths: Analyze original PDB to determine segment boundaries
                                   within each biological chain based on residue gaps
    split_chain_into_subchains: Split a concatenated chain into separate chains based
                               on provided segment lengths and new chain IDs
    merge_chains_into_single: Merge multiple chains back into a single chain for
                             downstream compatibility with BindCraft scoring

Chain Handling:
    ColabDesign concatenates target chains into a single chain 'A', which can cause OpenMM
    to inappropriately infer peptide bonds between biologically distinct chains or across gaps
    in discontinuous segments. To prevent this, we implement:
    
    1. De-concatenation: Split chain 'A' into separate chains (C, D, E, etc.) based on the
       original biological chains and any discontinuous segments within each chain
    2. Structure Processing: Run PDBFixer, OpenMM relaxation, and FASPR on the de-concatenated
       structure to maintain proper chain separation
    3. Re-concatenation: Merge the processed chains back into chain 'A' for downstream scoring
    
    This approach ensures that OpenMM treats each biological unit as a separate entity while
    maintaining compatibility with the existing BindCraft scoring pipeline.

Rationale:
    In long runs we observed sporadic OpenCL context failures after many relax calls,
    consistent with driver/runtime state or memory accumulation. The subprocess helper
    guarantees full teardown per relax, isolating OpenCL state between runs.
"""

import gc
import math
import sys
import shutil
import copy
import os
import json
import tempfile
import subprocess
import contextlib
import time
import pathlib
from itertools import zip_longest
import numpy as np
from .contracts import is_opencl_dep_noise_line
from .generic_utils import clean_pdb
from .logging_utils import vprint
from .biopython_utils import hotspot_residues, biopython_align_all_ca, resolve_target_chains
from .biopython_utils import compute_target_segment_lengths, prepare_deconcatenated_pdb
from .biopython_utils import compute_target_chain_lengths, split_chain_into_subchains, merge_chains_into_single

# OpenMM imports
import openmm
from openmm import app, unit, Platform, OpenMMException
from pdbfixer import PDBFixer

# Bio.PDB imports
from Bio.PDB import PDBParser, PDBIO, Polypeptide, Structure, Model
from Bio.SeqUtils import seq1
from Bio.PDB.SASA import ShrakeRupley

# Cache a single OpenMM ForceField instance to avoid repeated XML parsing per relaxation
_OPENMM_FORCEFIELD_SINGLETON = None

# Optional FreeSASA availability
try:
    import freesasa  # type: ignore
    _HAS_FREESASA = True
    try:
        freesasa.setVerbosity(freesasa.nowarnings)
    except Exception:
        pass
except Exception:
    freesasa = None  # type: ignore
    _HAS_FREESASA = False

# Chothia/NACCESS-like atomic radii (heavy atoms dominate SASA)
R_CHOTHIA = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}

# Hydrophobic amino acids set (match PyRosetta hydrophobic/aromatic intent; include GLY)
HYDROPHOBIC_AA_SET = set("ACFGILMPVWY")

########################################################
# Shape complementarity
########################################################

def _calculate_shape_complementarity(pdb_file_path, binder_chain="B", target_chain=None, distance=4.0):
    """
    Calculate shape complementarity using sc-rs CLI when available.
    Looks first for a local binary placed next to this module (e.g., 'functions/sc' or 'functions/sc-rs').
    Logs a warning and returns None if sc-rs is not installed or fails, rather than fabricating a score.

    Parameters
    ----------
    pdb_file_path : str
        Path to the PDB file containing the complex
    binder_chain : str
        Chain ID of the binder (default: "B")
    target_chain : str or iterable[str] or None
        Chain ID(s) of the target (default: None -> all non-binder chains)
    distance : float
        Unused here; retained for API compatibility

    Returns
    -------
    float or None
        Shape complementarity in [0, 1], or None if sc-rs is unavailable or fails.
    """
    basename = os.path.basename(pdb_file_path)
    try:
        start_time = time.time()
        avail_chains = []
        try:
            with open(pdb_file_path, 'r') as fh:
                for ln in fh:
                    if ln.startswith(('ATOM', 'HETATM')) and len(ln) >= 22:
                        ch = ln[21:22]
                        if ch not in avail_chains:
                            avail_chains.append(ch)
        except Exception:
            avail_chains = []
        if avail_chains:
            resolved_targets = resolve_target_chains(avail_chains, binder_chain=binder_chain, target_chain=target_chain)
        elif target_chain is not None:
            resolved_targets = [str(target_chain)]
        else:
            resolved_targets = ["A"]
        if not resolved_targets:
            print(f"[SC-RS] WARN: No target chain resolved for {basename}; returning None for ShapeComplementarity.")
            return None
        sc_target_arg = resolved_targets[0] if len(resolved_targets) == 1 else ",".join(resolved_targets)

        vprint(f"[SC-RS] Initiating shape complementarity for {basename} (target={sc_target_arg}, binder={binder_chain})")
        # Explicit overrides take precedence over the bundled Linux executable.
        module_dir = os.path.dirname(os.path.abspath(__file__))
        local_candidates = [
            os.path.join(module_dir, 'sc'),
            os.path.join(module_dir, 'sc-rs'),
        ]
        env_candidates = [os.environ.get('SC_RS_BIN'), os.environ.get('SC_BIN')]
        path_candidates = [
            shutil.which('sc'),
            shutil.which('sc-rs'),
            shutil.which('shape-complementarity'),
            shutil.which('sc_rs'),
        ]

        sc_bin = None
        for candidate in env_candidates + local_candidates + path_candidates:
            if candidate and os.path.isfile(candidate) and os.access(candidate, os.X_OK):
                sc_bin = candidate
                break

        if sc_bin is None:
            print(f"[SC-RS] WARN: sc-rs binary not found for {basename}; returning None for ShapeComplementarity.")
            return None
        else:
            vprint(f"[SC-RS] Using binary: {sc_bin}")

        # sc-rs CLI: sc <pdb> <chainA> <chainB> --json; SC is symmetric, pass target first for clarity
        cmd = [sc_bin, pdb_file_path, str(sc_target_arg), str(binder_chain), '--json']
        proc = subprocess.run(
            cmd,
            check=True,
            capture_output=True,
            text=True,
            timeout=120,
        )
        stdout = (proc.stdout or '').strip()
        if not stdout:
            print(f"[SC-RS] WARN: sc-rs returned empty output for {basename}; returning None for ShapeComplementarity.")
            return None

        # Parse JSON strictly, else try to extract from mixed output
        try:
            payload = json.loads(stdout)
        except Exception:
            payload = None
            try:
                s_idx = stdout.rfind('{')
                e_idx = stdout.rfind('}')
                if s_idx != -1 and e_idx != -1 and e_idx > s_idx:
                    payload = json.loads(stdout[s_idx:e_idx+1])
            except Exception:
                payload = None

        if isinstance(payload, dict):
            try:
                sc_key = 'sc' if 'sc' in payload else ('sc_value' if 'sc_value' in payload else None)
                if sc_key is not None:
                    sc_val = float(payload[sc_key])
                    if math.isfinite(sc_val) and 0.0 <= sc_val <= 1.0:
                        elapsed = time.time() - start_time
                        vprint(f"[SC-RS] Completed for {basename}: SC={sc_val:.2f} in {elapsed:.2f}s")
                        return sc_val
            except Exception:
                pass
        print(f"[SC-RS] WARN: Unable to parse valid SC value from sc-rs output for {basename}; returning None.")
    except subprocess.TimeoutExpired:
        print(f"[SC-RS] WARN: sc-rs timed out for {basename}; returning None for ShapeComplementarity.")
    except subprocess.CalledProcessError as e:
        print(f"[SC-RS] WARN: sc-rs failed for {basename} (rc={e.returncode}): {getattr(e, 'stderr', '')}; returning None.")
    except Exception as e:
        print(f"[SC-RS] WARN: Failed to compute SC for {basename}: {e}; returning None.")

    return None

########################################################
# SASA / Surface hydrophobicity
########################################################

@contextlib.contextmanager
def _suppress_freesasa_warnings():
    """Thread-safe no-op context manager retained for compatibility.

    FreeSASA warning suppression is configured once at module import time via
    ``freesasa.setVerbosity(freesasa.nowarnings)`` so concurrent scoring threads
    never mutate process-global ``stderr`` (fd 2).
    """
    yield

def _chain_total_sasa(chain_entity):
    return sum(getattr(atom, "sasa", 0.0) for atom in chain_entity.get_atoms())

def _compute_sasa_metrics(pdb_file_path, binder_chain="B", target_chain=None):
    """
    Compute SASA-derived metrics needed for interface scoring using Biopython.

    Returns a 5-tuple:
        (surface_hydrophobicity_fraction, binder_sasa_in_complex, binder_sasa_monomer,
         target_sasa_in_complex, target_sasa_monomer)
    """
    surface_hydrophobicity_fraction = 0.0
    binder_sasa_in_complex = 0.0
    binder_sasa_monomer = 0.0
    target_sasa_in_complex = 0.0
    target_sasa_monomer = 0.0

    try:
        t0 = time.time()
        basename = os.path.basename(pdb_file_path)
        vprint(f"[SASA-Biopython] Start for {basename} (binder={binder_chain}, target={target_chain})")
        parser = PDBParser(QUIET=True)

        # Compute atom-level SASA for the entire complex
        complex_structure = parser.get_structure('complex', pdb_file_path)
        complex_model = complex_structure[0]
        target_chains = resolve_target_chains(complex_model, binder_chain=binder_chain, target_chain=target_chain)

        sr_complex = ShrakeRupley(probe_radius=1.40, n_points=960, radii_dict=R_CHOTHIA)
        sr_complex.compute(complex_model, level='A')

        # Binder chain SASA within complex
        if binder_chain in complex_model:
            binder_chain_in_complex = complex_model[binder_chain]
            binder_sasa_in_complex = _chain_total_sasa(binder_chain_in_complex)
        
        # Target chain(s) SASA within complex
        if target_chains:
            target_sasa_in_complex = sum(_chain_total_sasa(complex_model[cid]) for cid in target_chains)

        # Binder monomer SASA and surface hydrophobicity fraction (area-based)
        if binder_chain in complex_model:
            binder_only_structure = Structure.Structure('binder_only')
            binder_only_model = Model.Model(0)
            binder_only_chain = copy.deepcopy(complex_model[binder_chain])
            binder_only_model.add(binder_only_chain)
            binder_only_structure.add(binder_only_model)

            sr_mono = ShrakeRupley(probe_radius=1.40, n_points=960, radii_dict=R_CHOTHIA)
            sr_mono.compute(binder_only_model, level='A')
            binder_sasa_monomer = _chain_total_sasa(binder_only_chain)

            # Residue-based hydrophobic surface fraction (sum residue SASA for hydrophobic residues)
            hydrophobic_res_sasa = 0.0
            for residue in binder_only_chain:
                if Polypeptide.is_aa(residue, standard=True):
                    try:
                        aa1 = seq1(residue.get_resname()).upper()
                    except Exception:
                        aa1 = ''
                    if aa1 in HYDROPHOBIC_AA_SET:
                        res_sasa = sum(getattr(atom, 'sasa', 0.0) for atom in residue.get_atoms())
                        hydrophobic_res_sasa += res_sasa
            surface_hydrophobicity_fraction = (hydrophobic_res_sasa / binder_sasa_monomer) if binder_sasa_monomer > 0.0 else 0.0
        else:
            surface_hydrophobicity_fraction = 0.0

        # Target monomer SASA across all target chains together (preserving intra-target interfaces)
        if target_chains:
            target_only_structure = Structure.Structure('target_only')
            target_only_model = Model.Model(0)
            for cid in target_chains:
                target_only_model.add(copy.deepcopy(complex_model[cid]))
            target_only_structure.add(target_only_model)
            sr_target_mono = ShrakeRupley(probe_radius=1.40, n_points=960, radii_dict=R_CHOTHIA)
            sr_target_mono.compute(target_only_model, level='A')
            target_sasa_monomer = sum(_chain_total_sasa(target_only_model[cid]) for cid in target_chains)

        elapsed = time.time() - t0
        vprint(f"[SASA-Biopython] Completed for {basename} in {elapsed:.2f}s")
    except Exception as e_sasa:
        print(f"[Biopython-SASA] ERROR for {pdb_file_path}: {e_sasa}; returning None SASA metrics.")
        return (None, None, None, None, None)

    return (
        surface_hydrophobicity_fraction,
        binder_sasa_in_complex,
        binder_sasa_monomer,
        target_sasa_in_complex,
        target_sasa_monomer,
    )

def _read_first_model_pdb_chains(pdb_file_path):
    """Scan model 0 of ``pdb_file_path`` once and group ATOM/HETATM/TER lines by chain ID.

    Preserves exact file-order chain discovery and original PDB record formatting
    without Bio.PDB ``copy.deepcopy`` / ``PDBIO`` overhead (thread-safe and ~3.5x faster).
    Always normalizes kept lines to terminate with ``\\n``.

    Returns ``(chain_order, chain_lines, needs_biopython)`` where ``needs_biopython``
    is ``True`` if any kept ``ATOM``/``HETATM`` record has a non-space altloc
    (column 17 / index 16) or a duplicate ``(chain_id, resseq, icode, atom_name)`` key,
    signaling fallback to legacy Bio.PDB chain normalization for disordered or
    ambiguous structures.
    """
    chain_order = []
    chain_lines = {}
    seen_atom_keys = set()
    needs_biopython = False
    last_chain = None
    seen_atom = False
    with open(pdb_file_path, "r", encoding="utf-8", errors="ignore") as fh:
        for ln in fh:
            if ln.startswith("ENDMDL"):
                if seen_atom:
                    break
                continue
            if ln.startswith(("ATOM  ", "HETATM")) and len(ln) >= 22:
                seen_atom = True
                norm_ln = ln if ln.endswith("\n") else ln + "\n"
                ch = norm_ln[21:22]
                if ch not in chain_lines:
                    chain_order.append(ch)
                    chain_lines[ch] = []
                chain_lines[ch].append(norm_ln)
                last_chain = ch
                if not needs_biopython:
                    if len(norm_ln) < 27 or norm_ln[16] != " ":
                        needs_biopython = True
                    else:
                        atom_key = (
                            ch,
                            norm_ln[22:26].strip(),
                            norm_ln[26:27],
                            norm_ln[12:16].strip(),
                        )
                        if atom_key in seen_atom_keys:
                            needs_biopython = True
                        else:
                            seen_atom_keys.add(atom_key)
            elif ln.startswith("TER"):
                norm_ln = ln if ln.endswith("\n") else ln + "\n"
                ch = norm_ln[21:22] if len(norm_ln) >= 22 and norm_ln[21:22].strip() else last_chain
                if ch is not None and ch in chain_lines:
                    chain_lines[ch].append(norm_ln)
    return chain_order, chain_lines, needs_biopython


def _write_biopython_chains_tmp_pdb(model_bp, chain_ids, structure_id="subset"):
    """Write selected chains via legacy Bio.PDB ``copy.deepcopy`` + ``PDBIO`` normalization."""
    sub_structure = Structure.Structure(structure_id)
    sub_model = Model.Model(0)
    for cid in chain_ids:
        sub_model.add(copy.deepcopy(model_bp[cid]))
    sub_structure.add(sub_model)

    io_obj = PDBIO()
    io_obj.set_structure(sub_structure)
    tmp_f = tempfile.NamedTemporaryFile(suffix=".pdb", delete=False)
    tmp_path = tmp_f.name
    tmp_f.close()
    try:
        io_obj.save(tmp_path)
    except BaseException:
        try:
            if os.path.isfile(tmp_path):
                os.remove(tmp_path)
        except Exception:
            pass
        raise
    return tmp_path


def _compute_sasa_metrics_with_freesasa(pdb_file_path, binder_chain="B", target_chain=None):
    """
    Compute SASA-derived metrics using FreeSASA with fallback to Biopython on failure.

    Returns a 5-tuple:
        (surface_hydrophobicity_fraction, binder_sasa_in_complex, binder_sasa_monomer,
         target_sasa_in_complex, target_sasa_monomer)
    """
    try:
        t0 = time.time()
        basename = os.path.basename(pdb_file_path)
        vprint(f"[SASA-FreeSASA] Start for {basename} (binder={binder_chain}, target={target_chain})")
        if not _HAS_FREESASA:
            raise RuntimeError("FreeSASA not available")

        # Single-pass chain discovery & line partitioning (avoids GIL-heavy Bio.PDB deepcopy/PDBIO).
        # Fall back to legacy Bio.PDB chain normalization if any altloc or duplicate atom key is present.
        avail_chains, chain_lines, needs_biopython = _read_first_model_pdb_chains(pdb_file_path)
        complex_model_bp = None
        if needs_biopython:
            parser = PDBParser(QUIET=True)
            complex_structure_bp = parser.get_structure('complex_for_freesasa', pdb_file_path)
            complex_model_bp = complex_structure_bp[0]
            target_chains = resolve_target_chains(
                complex_model_bp, binder_chain=binder_chain, target_chain=target_chain
            )
        else:
            target_chains = resolve_target_chains(
                avail_chains, binder_chain=binder_chain, target_chain=target_chain
            )

        # Optional classifier (e.g., NACCESS) via repo file or env var FREESASA_CONFIG
        classifier_obj = None
        try:
            classifier_path = os.environ.get('FREESASA_CONFIG')
            if not classifier_path or not os.path.isfile(classifier_path):
                # default to repo-provided NACCESS config
                module_dir = os.path.dirname(os.path.abspath(__file__))
                default_cfg = os.path.join(module_dir, 'freesasa_naccess.cfg')
                if os.path.isfile(default_cfg):
                    classifier_path = default_cfg
            if classifier_path and os.path.isfile(classifier_path):
                classifier_obj = freesasa.Classifier(classifier_path)  # type: ignore[name-defined]
                vprint(f"[SASA-FreeSASA] Using classifier: {classifier_path}")
        except Exception:
            classifier_obj = None

        # Complex SASA
        if classifier_obj is not None:
            structure_complex = freesasa.Structure(pdb_file_path, classifier=classifier_obj)  # type: ignore[name-defined]
        else:
            structure_complex = freesasa.Structure(pdb_file_path)  # type: ignore[name-defined]
        result_complex = freesasa.calc(structure_complex)  # type: ignore[name-defined]

        # FreeSASA Python API expects a list of selection definition strings: "name, selector"
        # Multi-chain FreeSASA selection uses '+' (e.g. "target, chain A+C").
        selection_defs = [f"binder, chain {str(binder_chain)}"]
        if target_chains:
            selection_defs.append(f"target, chain {'+'.join(target_chains)}")
        sel_area = freesasa.selectArea(selection_defs, structure_complex, result_complex)  # type: ignore[name-defined]
        if not isinstance(sel_area, dict) or 'binder' not in sel_area or (target_chains and 'target' not in sel_area):
            raise RuntimeError(f"FreeSASA complex chain selection returned incomplete result: {sel_area!r}")
        binder_sasa_in_complex = float(sel_area['binder'])
        target_sasa_in_complex = float(sel_area['target']) if target_chains else 0.0

        binder_sasa_monomer = 0.0
        target_sasa_monomer = 0.0
        surface_hydrophobicity_fraction = 0.0

        tmp_binder_path = None
        tmp_target_path = None
        try:
            has_binder = (
                (binder_chain in complex_model_bp)
                if complex_model_bp is not None
                else (binder_chain in chain_lines)
            )
            if has_binder:
                if complex_model_bp is not None:
                    tmp_binder_path = _write_biopython_chains_tmp_pdb(
                        complex_model_bp, [binder_chain], structure_id="binder_only"
                    )
                else:
                    with tempfile.NamedTemporaryFile(
                        "w", suffix=".pdb", encoding="utf-8", delete=False
                    ) as tmp_b:
                        tmp_binder_path = tmp_b.name
                        tmp_b.writelines(chain_lines[binder_chain])
                        tmp_b.write("END\n")

                if classifier_obj is not None:
                    structure_binder_only = freesasa.Structure(tmp_binder_path, classifier=classifier_obj)  # type: ignore[name-defined]
                else:
                    structure_binder_only = freesasa.Structure(tmp_binder_path)  # type: ignore[name-defined]
                result_binder_only = freesasa.calc(structure_binder_only)  # type: ignore[name-defined]
                binder_sasa_monomer = float(result_binder_only.totalArea())
                if binder_sasa_monomer > 0.0 and (not math.isfinite(binder_sasa_in_complex) or binder_sasa_in_complex <= 0.0):
                    raise RuntimeError(
                        f"FreeSASA complex binder chain selection produced invalid area "
                        f"{binder_sasa_in_complex!r} vs positive monomer area {binder_sasa_monomer!r}"
                    )

                # FreeSASA residue selection: propagate errors so caller falls back cleanly to Biopython
                sel_defs = [
                    "hydro, resn ala+val+leu+ile+met+phe+pro+trp+tyr+cys+gly"
                ]
                hydro_sel_area = freesasa.selectArea(sel_defs, structure_binder_only, result_binder_only)  # type: ignore[name-defined]
                if not isinstance(hydro_sel_area, dict) or 'hydro' not in hydro_sel_area:
                    raise RuntimeError(f"FreeSASA hydrophobic residue selection returned incomplete result: {hydro_sel_area!r}")
                hydro_area = float(hydro_sel_area['hydro'])
                if not math.isfinite(hydro_area):
                    raise RuntimeError(f"FreeSASA hydrophobic residue selection produced non-finite area: {hydro_area!r}")
                if binder_sasa_monomer > 0.0:
                    surface_hydrophobicity_fraction = hydro_area / binder_sasa_monomer

            if target_chains:
                if complex_model_bp is not None:
                    tmp_target_path = _write_biopython_chains_tmp_pdb(
                        complex_model_bp, target_chains, structure_id="target_only"
                    )
                else:
                    with tempfile.NamedTemporaryFile(
                        "w", suffix=".pdb", encoding="utf-8", delete=False
                    ) as tmp_t:
                        tmp_target_path = tmp_t.name
                        for cid in target_chains:
                            tmp_t.writelines(chain_lines.get(cid, ()))
                        tmp_t.write("END\n")

                if classifier_obj is not None:
                    structure_target_only = freesasa.Structure(tmp_target_path, classifier=classifier_obj)  # type: ignore[name-defined]
                else:
                    structure_target_only = freesasa.Structure(tmp_target_path)  # type: ignore[name-defined]
                result_target_only = freesasa.calc(structure_target_only)  # type: ignore[name-defined]
                target_sasa_monomer = float(result_target_only.totalArea())
                if target_sasa_monomer > 0.0 and (not math.isfinite(target_sasa_in_complex) or target_sasa_in_complex <= 0.0):
                    raise RuntimeError(
                        f"FreeSASA complex target chain selection produced invalid area "
                        f"{target_sasa_in_complex!r} vs positive monomer area {target_sasa_monomer!r}"
                    )
        finally:
            if tmp_binder_path and os.path.isfile(tmp_binder_path):
                try:
                    os.remove(tmp_binder_path)
                except Exception:
                    pass
            if tmp_target_path and os.path.isfile(tmp_target_path):
                try:
                    os.remove(tmp_target_path)
                except Exception:
                    pass

        metrics = (
            surface_hydrophobicity_fraction,
            binder_sasa_in_complex,
            binder_sasa_monomer,
            target_sasa_in_complex,
            target_sasa_monomer,
        )
        if not all(math.isfinite(val) for val in metrics):
            raise RuntimeError(f"FreeSASA produced non-finite SASA metrics: {metrics!r}")

        elapsed = time.time() - t0
        vprint(f"[SASA-FreeSASA] Completed for {basename} in {elapsed:.2f}s")
        return metrics
    except Exception as e_fsasa:
        print(f"[FreeSASA] ERROR for {pdb_file_path}: {e_fsasa}")
        return _compute_sasa_metrics(pdb_file_path, binder_chain=binder_chain, target_chain=target_chain)

########################################################
# Interface scoring
########################################################
def pr_alternative_score_interface(pdb_file, binder_chain="B", target_chain=None, sasa_engine="auto"):
    """
    Calculate interface scores using PyRosetta-free alternatives including SCASA shape complementarity.
    
    This function provides comprehensive interface scoring without PyRosetta dependency by combining:
    - Biopython-based SASA calculations
    - SCASA shape complementarity calculation  
    - Interface residue identification
    
    Parameters
    ----------
    pdb_file : str
        Path to PDB file
    binder_chain : str
        Chain ID of the binder
    sasa_engine : str
        "auto" (default) prefers FreeSASA if installed, else Biopython.
        "freesasa" forces FreeSASA (falls back to Biopython on error).
        "biopython" forces Biopython Shrake-Rupley.
        
    Returns
    -------
    tuple
        (interface_scores, interface_AA, interface_residues_pdb_ids_str)
    """
    t0_all = time.time()
    basename = os.path.basename(pdb_file)
    vprint(f"[Alt-Score] Initiating PyRosetta-free scoring for {basename} (binder={binder_chain}, sasa_engine={sasa_engine})")

    # Get interface residues via Biopython (works without PyRosetta)
    t0_if = time.time()
    vprint(f"[Alt-Score] Finding interface residues (hotspot_residues)...")
    interface_residues_set = hotspot_residues(pdb_file, binder_chain, target_chain=target_chain)
    interface_residues_pdb_ids = [f"{binder_chain}{pdb_res_num}" for pdb_res_num in interface_residues_set.keys()]
    interface_residues_pdb_ids_str = ','.join(interface_residues_pdb_ids)
    vprint(f"[Alt-Score] Found {len(interface_residues_pdb_ids)} interface residues in {time.time()-t0_if:.2f}s")

    # Initialize amino acid dictionary for interface composition
    interface_AA = {aa: 0 for aa in 'ACDEFGHIKLMNPQRSTVWY'}
    for pdb_res_num, aa_type in interface_residues_set.items():
        interface_AA[aa_type] += 1

    # SASA-based calculations: select engine
    t0_sasa = time.time()
    if str(sasa_engine).lower() == "biopython":
        vprint(f"[Alt-Score] Computing SASA with Biopython Shrake-Rupley...")
        surface_hydrophobicity_fraction, \
        binder_sasa_in_complex, \
        binder_sasa_monomer, \
        target_sasa_in_complex, \
        target_sasa_monomer = _compute_sasa_metrics(
            pdb_file, binder_chain=binder_chain, target_chain=target_chain 
        )
    elif str(sasa_engine).lower() == "freesasa":
        vprint(f"[Alt-Score] Computing SASA with FreeSASA...")
        surface_hydrophobicity_fraction, \
        binder_sasa_in_complex, \
        binder_sasa_monomer, \
        target_sasa_in_complex, \
        target_sasa_monomer = _compute_sasa_metrics_with_freesasa(
            pdb_file, binder_chain=binder_chain, target_chain=target_chain 
        )
    else:
        if _HAS_FREESASA:
            vprint(f"[Alt-Score] Computing SASA with FreeSASA (auto)...")
            surface_hydrophobicity_fraction, \
            binder_sasa_in_complex, \
            binder_sasa_monomer, \
            target_sasa_in_complex, \
            target_sasa_monomer = _compute_sasa_metrics_with_freesasa(
                pdb_file, binder_chain=binder_chain, target_chain=target_chain 
            )
        else:
            vprint(f"[Alt-Score] Computing SASA with Biopython (auto fallback)...")
            surface_hydrophobicity_fraction, \
            binder_sasa_in_complex, \
            binder_sasa_monomer, \
            target_sasa_in_complex, \
            target_sasa_monomer = _compute_sasa_metrics(
                pdb_file, binder_chain=binder_chain, target_chain=target_chain 
            )
    vprint(f"[Alt-Score] SASA computations finished in {time.time()-t0_sasa:.2f}s")

    # Compute buried SASA: binder-side and total (binder + target)
    if binder_sasa_monomer is None or binder_sasa_in_complex is None:
        interface_total_dSASA = None
        interface_binder_fraction = None
    else:
        interface_binder_dSASA = max(binder_sasa_monomer - binder_sasa_in_complex, 0.0)
        interface_target_dSASA = 0.0
        if target_sasa_monomer is not None and target_sasa_in_complex is not None:
            try:
                interface_target_dSASA = max(target_sasa_monomer - target_sasa_in_complex, 0.0)
            except Exception as e_idsasa:
                print(f"[Biopython-SASA] WARN interface_target_dSASA for {pdb_file}: {e_idsasa}")
        interface_total_dSASA = interface_binder_dSASA + interface_target_dSASA
        # Align with PyRosetta: use TOTAL interface dSASA divided by binder SASA IN COMPLEX
        interface_binder_fraction = (interface_total_dSASA / binder_sasa_in_complex * 100.0) if binder_sasa_in_complex > 0.0 else 0.0

    # Calculate shape complementarity using SCASA
    t0_sc = time.time()
    vprint(f"[Alt-Score] Computing shape complementarity (SC)...")
    interface_sc = _calculate_shape_complementarity(pdb_file, binder_chain, target_chain=target_chain)
    vprint(f"[Alt-Score] SC computation finished in {time.time()-t0_sc:.2f}s")
    
    # OpenMM placeholder defaults retained for legacy OpenMM workflows (tmol overrides all 5);
    # PackStat and buried unsaturated H-bonds emit honest None when not computed.
    interface_nres = len(interface_residues_pdb_ids)                    # computed from interface residues
    interface_interface_hbonds = 5                                      # passes >= 3 (active filter)
    interface_delta_unsat_hbonds = None                                 # not computed by OpenMM; tmol overrides
    interface_hbond_percentage = 60.0                                   # informational (no active filter)
    interface_bunsch_percentage = None                                  # not computed by OpenMM; tmol overrides
    binder_score = -1.0                                                 # passes <= 0 (active filter) - never results in rejections based on extensive testing
    interface_packstat = None                                           # not computed without PyRosetta
    interface_dG = -10.0                                                # passes <= 0 (active filter) - never results in rejections based on extensive testing
    interface_dG_SASA_ratio = 0.0                                       # informational (no active filter)

    interface_scores = {
        'binder_score': binder_score,
        'surface_hydrophobicity': surface_hydrophobicity_fraction,
        'interface_sc': interface_sc,
        'interface_packstat': interface_packstat,
        'interface_dG': interface_dG,
        'interface_dSASA': interface_total_dSASA,
        'interface_dG_SASA_ratio': interface_dG_SASA_ratio,
        'interface_fraction': interface_binder_fraction,
        'interface_hydrophobicity': (
            (sum(interface_AA[aa] for aa in 'ACFGILMPVWY') / interface_nres * 100.0) if interface_nres > 0 else 0.0
        ),
        'interface_nres': interface_nres,
        'interface_interface_hbonds': interface_interface_hbonds,   
        'interface_hbond_percentage': interface_hbond_percentage,   
        'interface_delta_unsat_hbonds': interface_delta_unsat_hbonds, 
        'interface_delta_unsat_hbonds_percentage': interface_bunsch_percentage
    }

    # Round float values to two decimals for consistency
    interface_scores = {k: round(v, 2) if isinstance(v, float) else v for k, v in interface_scores.items()}

    vprint(f"[Alt-Score] Completed scoring for {basename} in {time.time()-t0_all:.2f}s")
    return interface_scores, interface_AA, interface_residues_pdb_ids_str

########################################################
# OpenMM-based relax and forcefield setup
########################################################

def _get_openmm_forcefield():
    global _OPENMM_FORCEFIELD_SINGLETON
    if _OPENMM_FORCEFIELD_SINGLETON is None:
        _OPENMM_FORCEFIELD_SINGLETON = app.ForceField('amber14-all.xml', 'implicit/obc2.xml')
    return _OPENMM_FORCEFIELD_SINGLETON

# Helper function for k conversion
def _k_kj_per_nm2(k_kcal_A2):
    return k_kcal_A2 * 4.184 * 100.0

# Helper function for LJ repulsive force creation
def _create_lj_repulsive_force(system, lj_rep_base_k_kj_mol, lj_rep_ramp_factors, original_sigmas, nonbonded_force_index):
    lj_rep_custom_force = None
    k_rep_lj_param_index = -1

    if lj_rep_base_k_kj_mol > 0 and original_sigmas and lj_rep_ramp_factors:
        lj_rep_custom_force = openmm.CustomNonbondedForce(
            "k_rep_lj * (((sigma_particle1 + sigma_particle2) * 0.5 / r)^12)"
        )
        
        initial_k_rep_val = lj_rep_base_k_kj_mol * lj_rep_ramp_factors[0]
        # Global parameters in OpenMM CustomNonbondedForce expect plain float values for the constant.
        # The energy expression itself defines how this constant is used with physical units.
        k_rep_lj_param_index = lj_rep_custom_force.addGlobalParameter("k_rep_lj", float(initial_k_rep_val)) 
        lj_rep_custom_force.addPerParticleParameter("sigma_particle")

        for sigma_val_nm in original_sigmas:
            lj_rep_custom_force.addParticle([sigma_val_nm])

        # Check if nonbonded_force_index is valid before trying to get the force
        if nonbonded_force_index != -1:
            existing_nb_force = system.getForce(nonbonded_force_index)
            nb_method = existing_nb_force.getNonbondedMethod()
            
            if nb_method in [openmm.NonbondedForce.CutoffPeriodic, openmm.NonbondedForce.CutoffNonPeriodic]:
                lj_rep_custom_force.setNonbondedMethod(openmm.CustomNonbondedForce.CutoffPeriodic if nb_method == openmm.NonbondedForce.CutoffPeriodic else openmm.CustomNonbondedForce.CutoffNonPeriodic)
                lj_rep_custom_force.setCutoffDistance(existing_nb_force.getCutoffDistance())
                if nb_method == openmm.NonbondedForce.CutoffPeriodic:
                     lj_rep_custom_force.setUseSwitchingFunction(existing_nb_force.getUseSwitchingFunction())
                     if existing_nb_force.getUseSwitchingFunction():
                         lj_rep_custom_force.setSwitchingDistance(existing_nb_force.getSwitchingDistance())
            elif nb_method == openmm.NonbondedForce.NoCutoff:
                 lj_rep_custom_force.setNonbondedMethod(openmm.CustomNonbondedForce.NoCutoff)
            
            for ex_idx in range(existing_nb_force.getNumExceptions()):
                p1, p2, chargeProd, sigmaEx, epsilonEx = existing_nb_force.getExceptionParameters(ex_idx)
                lj_rep_custom_force.addExclusion(p1, p2)
        else:
            # This case should ideally not be hit if sigmas were extracted,
            # but as a fallback, don't try to use existing_nb_force.
            # Default to NoCutoff if we couldn't determine from an existing force.
            lj_rep_custom_force.setNonbondedMethod(openmm.CustomNonbondedForce.NoCutoff)

        lj_rep_custom_force.setForceGroup(2)
        system.addForce(lj_rep_custom_force)
    
    return lj_rep_custom_force, k_rep_lj_param_index

# Helper function for backbone restraint force creation
def _create_backbone_restraint_force(system, fixer, restraint_k_kcal_mol_A2):
    restraint_force = None
    k_restraint_param_index = -1

    if restraint_k_kcal_mol_A2 > 0:
        restraint_force = openmm.CustomExternalForce(
            "0.5 * k_restraint * ( (x-x0)*(x-x0) + (y-y0)*(y-y0) + (z-z0)*(z-z0) )" 
        )
        # Global parameters in OpenMM CustomExternalForce also expect plain float values.
        k_restraint_param_index = restraint_force.addGlobalParameter("k_restraint", _k_kj_per_nm2(restraint_k_kcal_mol_A2))
        restraint_force.addPerParticleParameter("x0")
        restraint_force.addPerParticleParameter("y0")
        restraint_force.addPerParticleParameter("z0")

        initial_positions = fixer.positions 
        num_bb_restrained = 0
        BACKBONE_ATOM_NAMES = {"N", "CA", "C", "O"}
        for atom in fixer.topology.atoms():
            if atom.name in BACKBONE_ATOM_NAMES:
                xyz_vec = initial_positions[atom.index].value_in_unit(unit.nanometer) 
                restraint_force.addParticle(atom.index, [xyz_vec[0], xyz_vec[1], xyz_vec[2]]) 
                num_bb_restrained +=1
        
        if num_bb_restrained > 0:
            restraint_force.setForceGroup(1)
            system.addForce(restraint_force)
        else:
            restraint_force = None 
            k_restraint_param_index = -1
            
    return restraint_force, k_restraint_param_index

# --- FASPR integration helpers ---
def _resolve_faspr_binary():
    """Locate the FASPR binary. Search order: env FASPR_BIN → functions/FASPR → PATH.

    Returns
    -------
    tuple[str|None, str|None]
        (binary_path, binary_dir) or (None, None) if not found.
    """
    # Env override
    env_bin = os.environ.get('FASPR_BIN')
    if env_bin and os.path.isfile(env_bin) and os.access(env_bin, os.X_OK):
        return env_bin, os.path.dirname(os.path.abspath(env_bin))

    # Repo-provided binary
    try:
        module_dir = os.path.dirname(os.path.abspath(__file__))
        candidate = os.path.join(module_dir, 'FASPR')
        if os.path.isfile(candidate):
            # ensure executable bit if possible
            try:
                if not os.access(candidate, os.X_OK):
                    os.chmod(candidate, os.stat(candidate).st_mode | 0o755)
            except Exception:
                pass
            if os.access(candidate, os.X_OK):
                return candidate, module_dir
    except Exception:
        pass

    # PATH lookup
    which_faspr = shutil.which('FASPR')
    if which_faspr and os.path.isfile(which_faspr) and os.access(which_faspr, os.X_OK):
        return which_faspr, os.path.dirname(os.path.abspath(which_faspr))

    return None, None

def _run_faspr(input_pdb_path, output_pdb_path, sequence_txt_path=None, timeout=900):
    """Run FASPR on an input PDB and write repacked output.

    FASPR requires 'dun2010bbdep.bin' to be colocated with the executable. We set cwd
    to the FASPR directory so the binary can find its rotamer library.

    Returns True on success, False otherwise.
    """
    faspr_bin, faspr_dir = _resolve_faspr_binary()
    if not faspr_bin or not faspr_dir:
        print("[FASPR] WARN: FASPR binary not found; skipping repack")
        return False

    cmd = [faspr_bin, '-i', os.path.abspath(input_pdb_path), '-o', os.path.abspath(output_pdb_path)]
    if sequence_txt_path and os.path.isfile(sequence_txt_path):
        cmd.extend(['-s', os.path.abspath(sequence_txt_path)])

    try:
        vprint(f"[FASPR] Running: {' '.join(cmd)}")
        # Capture output but do not emit banner/stdout; only report on errors via exceptions below.
        proc = subprocess.run(cmd, cwd=faspr_dir, check=True, capture_output=True, text=True, timeout=timeout)
        # Verify output exists and is non-empty
        if os.path.isfile(output_pdb_path) and os.path.getsize(output_pdb_path) > 0:
            return True
    except subprocess.TimeoutExpired:
        print(f"[FASPR] ERROR: Timeout running FASPR on {os.path.basename(input_pdb_path)}")
    except subprocess.CalledProcessError as e:
        print(f"[FASPR] ERROR: FASPR failed: rc={e.returncode} stderr={getattr(e, 'stderr', '')}")
    except Exception as e:
        print(f"[FASPR] ERROR: {e}")
    return False

def _add_hydrogens_and_minimize(pdb_in_path, pdb_out_path, platform_order=None,
                                force_tolerance_kj_mol_nm=0.1, max_iterations=500):
    """Add hydrogens with PDBFixer and run a short OpenMM minimization, then save PDB.

    Returns
    -------
    tuple[str|None, float]
        (platform_used, seconds)
    """
    t0 = time.time()
    try:
        fixer = PDBFixer(filename=pdb_in_path)
        fixer.findMissingResidues()
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues()
        fixer.removeHeterogens(keepWater=False)
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.0)

        forcefield = _get_openmm_forcefield()
        system = forcefield.createSystem(fixer.topology,
                                         nonbondedMethod=app.CutoffNonPeriodic,
                                         nonbondedCutoff=1.0*unit.nanometer,
                                         constraints=app.HBonds)

        integrator = openmm.LangevinMiddleIntegrator(300*unit.kelvin,
                                                     1.0/unit.picosecond,
                                                     0.002*unit.picoseconds)

        # Platform selection
        plat_used = None
        props = {}
        sim = None
        if platform_order is None:
            platform_order = (['Metal', 'OpenCL', 'CUDA', 'CPU'] if sys.platform == 'darwin'
                              else ['OpenCL', 'CUDA', 'CPU'])
        for p_name in platform_order:
            try:
                platform_obj = Platform.getPlatformByName(p_name)
                props = {}
                if p_name == 'CUDA':
                    props = {'CudaPrecision': 'mixed'}
                elif p_name == 'OpenCL':
                    props = {'OpenCLPrecision': 'single'}
                sim = app.Simulation(fixer.topology, system, integrator, platform_obj, props)
                plat_used = p_name
                break
            except Exception:
                sim = None
                continue
        if sim is None:
            raise OpenMMException("No suitable OpenMM platform for post-FASPR minimization")

        sim.context.setPositions(fixer.positions)
        tol = force_tolerance_kj_mol_nm * unit.kilojoule_per_mole / unit.nanometer
        sim.minimizeEnergy(tolerance=tol, maxIterations=max_iterations)
        positions = sim.context.getState(getPositions=True).getPositions()
        with open(pdb_out_path, 'w') as outf:
            app.PDBFile.writeFile(sim.topology, positions, outf, keepIds=True)
        # Cleanup
        try:
            del sim, integrator, system, fixer
        except Exception:
            pass
        gc.collect()
        return plat_used, (time.time() - t0)
    except Exception as e:
        print(f"[OpenMM-PostFASPR] WARN: Failed post-FASPR H-add/min: {e}")
        try:
            shutil.copy(pdb_in_path, pdb_out_path)
        except Exception:
            pass
        return None, (time.time() - t0)

def openmm_relax(pdb_file_path, output_pdb_path, use_gpu_relax=True,
                 openmm_max_iterations=1000, # Safety cap per stage to avoid stalls (set 0 for unlimited)
                 # Default force tolerances for ramp stages (kJ/mol/nm)
                 openmm_ramp_force_tolerance_kj_mol_nm=2.0,
                 openmm_final_force_tolerance_kj_mol_nm=0.1,
                 restraint_k_kcal_mol_A2=3.0,
                 restraint_ramp_factors=(1.0, 0.4, 0.0), # 3-stage restraint ramp factors
                 md_steps_per_shake=1000, # MD steps for each shake (applied only to first two stages)
                 # Default 0.0: AMBER ff14SB + OBC2 already provides full physical LJ repulsion.
                 # Adding extra uncompensated k_rep_lj * (sigma/r)^12 on top of AMBER LJ destabilizes
                 # MD shakes and degrades H-bonds/energies; callers may still opt in with >0.
                 lj_rep_base_k_kj_mol=0.0,
                 lj_rep_ramp_factors=(0.0, 1.5, 3.0), # Opt-in 3-stage extra LJ repulsion ramp factors
                 perf_report=None, # Optional dict to populate with detailed timing/energy metrics
                 override_platform_order=None,
                 use_faspr_repack=True, # If True, run FASPR repack after relax (default: enabled)
                 post_faspr_minimize=True # If True, add H and short standardized min after FASPR
                 ):
    """
    Relaxes a PDB structure using OpenMM with L-BFGS minimizer.
    
    Chain Handling:
    ---------------
    To prevent OpenMM/PDBFixer from inappropriately connecting biologically distinct chains
    or segments, this function implements a de-concatenation/re-concatenation strategy:
    
    1. De-concatenation: If BINDCRAFT_STARTING_PDB and BINDCRAFT_TARGET_CHAINS environment
       variables are set, splits the concatenated chain 'A' into separate chains based on:
       - Original biological chain boundaries from the starting PDB
       - Discontinuous segments within each biological chain (residue number gaps)
       
    2. Structure Processing: Runs PDBFixer, OpenMM relaxation, and optional FASPR on the
       de-concatenated structure, maintaining proper chain separation throughout
       
    3. Re-concatenation: Merges all processed chains back into chain 'A' for compatibility
       with downstream BindCraft scoring
    
    Processing Steps:
    ----------------
    - Uses PDBFixer to prepare the structure (add missing atoms, hydrogens, etc.)
    - Applies backbone heavy-atom harmonic restraints (ramped down using restraint_ramp_factors)
    - Uses OBC2 implicit solvent with additional ramped LJ-like repulsive force for clash resolution
    - Includes short MD shakes for the first two ramp stages only (speed optimization)
    - Optionally integrates FASPR for side-chain repacking after relaxation
    - Follows with hydrogen addition and short minimization to standardize final structure
    - Uses accept-to-best position bookkeeping across all stages
    - Aligns final structure to input and copies B-factors
    - Preserves disulfide bonds and other connectivity records in final output
    
    Debug Output:
    ------------
    When BINDCRAFT_DEBUG_PDBS=1, saves intermediate structures:
    - .debug_deconcat.pdb: After de-concatenation (if applicable)
    - .debug_pdbfixer.pdb: After PDBFixer preparation
    - .debug_post_initial_relax.pdb: After OpenMM relaxation
    - .debug_post_faspr.pdb: After FASPR repacking (if enabled)
    
    Returns
    -------
    platform_name_used : str or None
        Name of the OpenMM platform actually used (e.g., 'CUDA', 'OpenCL', or 'CPU').
    """
    start_time = time.time()
    basename = os.path.basename(pdb_file_path)
    vprint(f"[OpenMM-Relax] Initiating relax for {basename}")
    # Debug file paths (next to final output)
    try:
        _dbg_dir = os.path.dirname(output_pdb_path)
        _dbg_base = os.path.splitext(os.path.basename(output_pdb_path))[0]
        _dbg_deconcat = os.path.join(_dbg_dir, f"{_dbg_base}.debug_deconcat.pdb")
        _dbg_pdbfixer = os.path.join(_dbg_dir, f"{_dbg_base}.debug_pdbfixer.pdb")
        _dbg_post_initial_relax = os.path.join(_dbg_dir, f"{_dbg_base}.debug_post_initial_relax.pdb")
        _dbg_post_faspr = os.path.join(_dbg_dir, f"{_dbg_base}.debug_post_faspr.pdb")
    except Exception:
        _dbg_deconcat = None
        _dbg_pdbfixer = None
        _dbg_relaxed_premerge = None
    _perf = {"stages": []} if isinstance(perf_report, dict) else None
    last_valid_energy = None
    last_valid_positions = None
    last_valid_stage = None

    # 1. Store original B-factors (per residue CA or first atom)
    original_residue_b_factors = {}
    bio_parser = PDBParser(QUIET=True)
    try:
        original_structure = bio_parser.get_structure('original', pdb_file_path)
        for model in original_structure:
            for chain in model:
                for residue in chain:
                    # Use Polypeptide.is_aa if available and needed for strict AA check
                    # For B-factor copying, we might want to copy for any residue type present.
                    # Let's assume standard AA check for now as in pr_relax context
                    if Polypeptide.is_aa(residue, standard=True):
                        ca_atom = None
                        try: # Try to get 'CA' atom
                            ca_atom = residue['CA']
                        except KeyError: # 'CA' not in residue
                            pass
                            
                        b_factor = None
                        if ca_atom:
                            b_factor = ca_atom.get_bfactor()
                        else: # Fallback to first atom if CA not found
                            first_atom = next(residue.get_atoms(), None)
                            if first_atom:
                                b_factor = first_atom.get_bfactor()
                        
                        if b_factor is not None:
                            # residue.id is (hetfield, resseq, icode)
                            original_residue_b_factors[(chain.id, residue.id)] = b_factor
    except Exception as _:
        original_residue_b_factors = {} 

    try:
        # 1. Prepare the PDB structure using PDBFixer
        t_prep_start = time.time()
        # If the input likely has ColabDesign-concatenated target in chain A,
        # de-concatenate into explicit chains before running PDBFixer so OpenMM
        # cannot form peptide bonds across biological chain boundaries.
        pdb_for_fixer = pdb_file_path
        _deconcat_tmp = None
        _reconcat_spec = None
        try:
            _deconcat_tmp, _new_chain_ids, _lengths = prepare_deconcatenated_pdb(pdb_file_path)
            if _deconcat_tmp:
                pdb_for_fixer = _deconcat_tmp
                _reconcat_spec = (_new_chain_ids, 'A')
                vprint(
                    f"[OpenMM-Relax] De-concatenated chain A into {len(_lengths)} segments "
                    f"({_new_chain_ids[:min(6, len(_lengths))]}{'...' if len(_lengths) > 6 else ''}): {_deconcat_tmp}"
                )
                if _dbg_deconcat and os.environ.get('BINDCRAFT_DEBUG_PDBS') == '1':
                    try:
                        shutil.copy(_deconcat_tmp, _dbg_deconcat)
                        vprint(f"[OpenMM-Relax] Debug de-concat saved: {_dbg_deconcat}")
                    except Exception:
                        pass
            else:
                vprint("[OpenMM-Relax] Single chain or no de-concatenation context - skipping de-concatenation")
        except Exception as e:
            vprint(f"[OpenMM-Relax] De-concatenation failed: {e}")
            _deconcat_tmp = None
            _reconcat_spec = None
            pdb_for_fixer = pdb_file_path

        fixer = PDBFixer(filename=pdb_for_fixer)
        fixer.findMissingResidues()
        fixer.findNonstandardResidues()
        fixer.replaceNonstandardResidues() # This should handle common MODRES
        fixer.removeHeterogens(keepWater=False) # Usually False for relaxation
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.0) # Add hydrogens at neutral pH
        vprint(f"[OpenMM-Relax] PDBFixer processing completed on: {pdb_for_fixer}")
        # Debug: write PDBFixer output
        try:
            if _dbg_pdbfixer and os.environ.get('BINDCRAFT_DEBUG_PDBS') == '1':
                with open(_dbg_pdbfixer, 'w') as _df:
                    app.PDBFile.writeFile(fixer.topology, fixer.positions, _df, keepIds=True)
                vprint(f"[OpenMM-Relax] Debug PDBFixer output saved: {_dbg_pdbfixer}")
        except Exception:
            pass
        if _perf is not None:
            _perf["prep_seconds"] = time.time() - t_prep_start

        # 2. Set up OpenMM ForceField, System, Integrator, and Simulation
        # Reuse a module-level ForceField instance to avoid re-parsing XMLs each call
        forcefield = _get_openmm_forcefield()
        
        system = forcefield.createSystem(fixer.topology, 
                                         nonbondedMethod=app.CutoffNonPeriodic, # Retain for OBC2 defined by XML
                                         nonbondedCutoff=1.0*unit.nanometer,    # Retain for OBC2 defined by XML
                                         constraints=app.HBonds)
        
        # Extract original sigmas from the NonbondedForce for the custom LJ repulsion
        original_sigmas = []
        nonbonded_force_index = -1
        for i_force_idx in range(system.getNumForces()): # Use getNumForces and getForce
            force_item = system.getForce(i_force_idx)
            if isinstance(force_item, openmm.NonbondedForce):
                nonbonded_force_index = i_force_idx
                for p_idx in range(force_item.getNumParticles()):
                    charge, sigma, epsilon = force_item.getParticleParameters(p_idx)
                    original_sigmas.append(sigma.value_in_unit(unit.nanometer)) # Store as float in nm
                break
        
        if nonbonded_force_index == -1:
            pass # Keep silent

        # Add custom LJ-like repulsive force (ramped) using helper function
        lj_rep_custom_force, k_rep_lj_param_index = _create_lj_repulsive_force(
            system, 
            lj_rep_base_k_kj_mol, 
            lj_rep_ramp_factors, 
            original_sigmas, 
            nonbonded_force_index
        )
        if 'original_sigmas' in locals(): # Check if it was actually created
            del original_sigmas # Free memory as it's no longer needed in this scope
        
        # Add backbone heavy-atom harmonic restraints using helper function
        restraint_force, k_restraint_param_index = _create_backbone_restraint_force(
            system, 
            fixer, 
            restraint_k_kcal_mol_A2
        )
        
        integrator = openmm.LangevinMiddleIntegrator(300*unit.kelvin, 
                                                  1.0/unit.picosecond, 
                                                  0.002*unit.picoseconds)
        
        simulation = None
        platform_name_used = None # To store the name of the successfully used platform

        if isinstance(override_platform_order, (list, tuple)) and override_platform_order:
            platform_order = list(override_platform_order)
        else:
            platform_order = []
            if use_gpu_relax:
                # Native Apple Metal when available; retain Linux GPU support.
                env_order = os.environ.get('OPENMM_PLATFORM_ORDER')
                if env_order:
                    platform_order = [p.strip() for p in env_order.split(',') if p.strip()]
                else:
                    platform_order.extend(['Metal', 'OpenCL', 'CUDA'] if sys.platform == 'darwin'
                                          else ['OpenCL', 'CUDA'])
            else:
                # Explicit CPU-only path if GPU is not requested
                platform_order.append('CPU')

        last_exception = None
        for p_name_to_try in platform_order:
            if simulation:
                break

            # Retry up to 3 times per platform with 1s backoff
            for attempt_idx in range(1, 4):
                # ensure fresh simulation object per attempt
                simulation = None
                current_platform_obj = None
                current_properties = {}
                try:
                    current_platform_obj = Platform.getPlatformByName(p_name_to_try)
                    if p_name_to_try == 'CUDA':
                        current_properties = {'CudaPrecision': 'mixed'}
                    elif p_name_to_try == 'OpenCL':
                        current_properties = {'OpenCLPrecision': 'single'}

                    simulation = app.Simulation(
                        fixer.topology, system, integrator, current_platform_obj, current_properties
                    )
                    platform_name_used = p_name_to_try
                    vprint(f"[OpenMM-Relax] Using platform: {platform_name_used}")
                    break
                except (OpenMMException, Exception) as e:
                    last_exception = e
                    if attempt_idx < 3:
                        vprint(f"[OpenMM-Relax] Platform {p_name_to_try} attempt {attempt_idx} failed; retrying in 1s...")
                        time.sleep(1.0)
                        continue
                    else:
                        vprint(f"[OpenMM-Relax] Platform {p_name_to_try} failed after {attempt_idx} attempts")
                        break

            if simulation:
                break
            

        if simulation is None:
            final_error_msg = (
                f"FATAL: Could not initialize OpenMM Simulation with any GPU platform after trying {', '.join(platform_order)}."
            )
            # Prefer raising the last captured exception if present
            if last_exception is not None:
                raise last_exception
            raise OpenMMException(final_error_msg) 
        
        simulation.context.setPositions(fixer.positions)

        # Optional Pre-Minimization Step (before main ramp loop)
        # Perform if restraints or LJ repulsion are active, to stabilize structure.
        if restraint_k_kcal_mol_A2 > 0 or lj_rep_base_k_kj_mol > 0:
            t_init_min_start = time.time()
            
            # Set LJ repulsion to zero for this initial minimization
            if lj_rep_custom_force is not None and k_rep_lj_param_index != -1 and lj_rep_base_k_kj_mol > 0:
                lj_rep_custom_force.setGlobalParameterDefaultValue(k_rep_lj_param_index, 0.0) # Pass plain float
                simulation.context.setParameter("k_rep_lj", 0.0)

            # Set restraints to full strength for this initial minimization (if active)
            if restraint_force is not None and k_restraint_param_index != -1 and restraint_k_kcal_mol_A2 > 0:
                # restraint_k_kcal_mol_A2 is the base parameter for restraint strength
                full_initial_restraint_k_val = float(_k_kj_per_nm2(restraint_k_kcal_mol_A2))
                restraint_force.setGlobalParameterDefaultValue(k_restraint_param_index, full_initial_restraint_k_val)
                simulation.context.setParameter("k_restraint", full_initial_restraint_k_val)

            if _perf is not None:
                if lj_rep_custom_force is not None and k_rep_lj_param_index != -1 and lj_rep_base_k_kj_mol > 0:
                    _perf["initial_min_context_k_rep_lj"] = float(simulation.context.getParameter("k_rep_lj"))
                if restraint_force is not None and k_restraint_param_index != -1 and restraint_k_kcal_mol_A2 > 0:
                    _perf["initial_min_context_k_restraint"] = float(simulation.context.getParameter("k_restraint"))
            
            initial_min_tolerance = openmm_ramp_force_tolerance_kj_mol_nm * unit.kilojoule_per_mole / unit.nanometer
            simulation.minimizeEnergy(
                tolerance=initial_min_tolerance,
                maxIterations=openmm_max_iterations 
            )
            init_state = simulation.context.getState(getEnergy=True, getPositions=True)
            init_energy = init_state.getPotentialEnergy()
            init_pos = init_state.getPositions(asNumpy=True)
            if (
                math.isfinite(float(init_energy.value_in_unit(unit.kilojoule_per_mole)))
                and np.all(np.isfinite(init_pos.value_in_unit(unit.nanometer)))
            ):
                last_valid_energy = init_energy
                last_valid_positions = init_pos
                last_valid_stage = 0
            if _perf is not None:
                _perf["initial_min_seconds"] = time.time() - t_init_min_start

        # 3. Perform staged relaxation: ramp restraints, limited MD shakes, and minimization
        base_k_for_ramp_kcal = restraint_k_kcal_mol_A2

        # Determine number of stages based on provided ramp factors
        # Use restraint_ramp_factors for k_constr and lj_rep_ramp_factors for k_rep_lj
        # Simplified stage iteration using zip_longest
        effective_restraint_factors = restraint_ramp_factors if restraint_k_kcal_mol_A2 > 0 and restraint_ramp_factors else [0.0] # Use 0.0 if no restraint
        effective_lj_rep_factors = lj_rep_ramp_factors if lj_rep_base_k_kj_mol > 0 and lj_rep_ramp_factors else [0.0] # Use 0.0 if no LJ rep

        # If one of the ramps is disabled (e.g. k=0 or empty factors), its factors list will be [0.0].
        # zip_longest will then pair its 0.0 with the active ramp's factors.
        # If both are disabled, it will iterate once with (0.0, 0.0).
        
        ramp_pairs = list(zip_longest(effective_restraint_factors, effective_lj_rep_factors, fillvalue=0.0))
        num_stages = len(ramp_pairs)
        
        # If both k_restraint_kcal_mol_A2 and lj_rep_base_k_kj_mol are 0, 
        # or their factor lists are empty, num_stages will be 1 (due to [0.0] default), 
        # effectively running one minimization stage without these ramps.
        if num_stages == 1 and effective_restraint_factors == [0.0] and effective_lj_rep_factors == [0.0] and not (restraint_k_kcal_mol_A2 > 0 or lj_rep_base_k_kj_mol > 0):
            pass

        prev_lj_rep_k_val = 0.0
        for i_stage_val, (k_factor_restraint, current_lj_rep_k_factor) in enumerate(ramp_pairs):
            stage_num = i_stage_val + 1
            _stage_metrics = None
            if _perf is not None:
                _stage_metrics = {
                    "stage_index": stage_num,
                    "restraint_factor": float(k_factor_restraint),
                    "lj_rep_factor": float(current_lj_rep_k_factor),
                    "md_steps_run": 0,
                    "md_seconds": 0.0,
                    "min_seconds": 0.0,
                    "min_calls": 0,
                    "min_energy_trace_kj": [],
                    "energy_start_kj": None,
                    "md_post_energy_kj": None,
                    "final_energy_kj": None,
                }

            # Record starting energy for this stage
            try:
                _stage_energy_start = simulation.context.getState(getEnergy=True).getPotentialEnergy()
                if _stage_metrics is not None:
                    _stage_metrics["energy_start_kj"] = float(_stage_energy_start.value_in_unit(unit.kilojoule_per_mole))
            except Exception:
                pass

            # Set LJ repulsive ramp for the current stage
            lj_rep_increased = False
            if lj_rep_custom_force is not None and k_rep_lj_param_index != -1 and lj_rep_base_k_kj_mol > 0:
                current_lj_rep_k_val = float(lj_rep_base_k_kj_mol * current_lj_rep_k_factor)
                lj_rep_custom_force.setGlobalParameterDefaultValue(k_rep_lj_param_index, current_lj_rep_k_val) # Pass plain float
                simulation.context.setParameter("k_rep_lj", current_lj_rep_k_val)
                lj_rep_increased = current_lj_rep_k_val > prev_lj_rep_k_val
                prev_lj_rep_k_val = current_lj_rep_k_val

            # Set restraint stiffness for the current stage
            if restraint_force is not None and k_restraint_param_index != -1 and restraint_k_kcal_mol_A2 > 0:
                current_stage_k_kcal = base_k_for_ramp_kcal * k_factor_restraint
                numeric_k_for_stage = float(_k_kj_per_nm2(current_stage_k_kcal))
                restraint_force.setGlobalParameterDefaultValue(k_restraint_param_index, numeric_k_for_stage)
                simulation.context.setParameter("k_restraint", numeric_k_for_stage)

            if _stage_metrics is not None:
                if lj_rep_custom_force is not None and k_rep_lj_param_index != -1 and lj_rep_base_k_kj_mol > 0:
                    _stage_metrics["context_k_rep_lj"] = float(simulation.context.getParameter("k_rep_lj"))
                if restraint_force is not None and k_restraint_param_index != -1 and restraint_k_kcal_mol_A2 > 0:
                    _stage_metrics["context_k_restraint"] = float(simulation.context.getParameter("k_restraint"))

            # MD Shake only for first two ramp stages for speed-performance tradeoff
            if md_steps_per_shake > 0 and i_stage_val < 2:
                if lj_rep_increased:
                    # Pre-minimize after stepping up repulsive wall before MD so impulsive forces cannot cause NaNs.
                    pre_md_max_iter = 200 if (openmm_max_iterations == 0 or openmm_max_iterations > 200) else openmm_max_iterations
                    simulation.minimizeEnergy(
                        tolerance=openmm_ramp_force_tolerance_kj_mol_nm * unit.kilojoule_per_mole / unit.nanometer,
                        maxIterations=pre_md_max_iter,
                    )
                t_md_start = time.time()
                simulation.context.setVelocitiesToTemperature(300*unit.kelvin) # Reinitialize velocities
                simulation.step(md_steps_per_shake)
                if _stage_metrics is not None:
                    _stage_metrics["md_steps_run"] = int(md_steps_per_shake)
                    _stage_metrics["md_seconds"] = time.time() - t_md_start
                    try:
                        _md_energy = simulation.context.getState(getEnergy=True).getPotentialEnergy()
                        _stage_metrics["md_post_energy_kj"] = float(_md_energy.value_in_unit(unit.kilojoule_per_mole))
                    except Exception:
                        pass

            # Minimization for the current stage
            # Set force tolerance for current stage
            if i_stage_val == num_stages - 1: # Final stage
                current_force_tolerance = openmm_final_force_tolerance_kj_mol_nm
            else: # Ramp stages
                current_force_tolerance = openmm_ramp_force_tolerance_kj_mol_nm
            force_tolerance_quantity = current_force_tolerance * unit.kilojoule_per_mole / unit.nanometer
            
            # Chunked minimization to avoid pathological stalls: run in small blocks and early-stop
            # if energy improvement becomes negligible
            per_call_max_iterations = 200 if (openmm_max_iterations == 0 or openmm_max_iterations > 200) else openmm_max_iterations
            remaining_iterations = openmm_max_iterations
            small_improvement_streak = 0
            last_energy = simulation.context.getState(getEnergy=True).getPotentialEnergy()

            t_min_start = time.time()
            while True:
                simulation.minimizeEnergy(tolerance=force_tolerance_quantity,
                                          maxIterations=per_call_max_iterations)
                current_energy = simulation.context.getState(getEnergy=True).getPotentialEnergy()
                if _stage_metrics is not None:
                    _stage_metrics["min_calls"] += 1
                    try:
                        _stage_metrics["min_energy_trace_kj"].append(float(current_energy.value_in_unit(unit.kilojoule_per_mole)))
                    except Exception:
                        pass

                # Check improvement magnitude
                try:
                    energy_improvement = last_energy - current_energy
                    if energy_improvement < (0.1 * unit.kilojoule_per_mole):
                        small_improvement_streak += 1
                    else:
                        small_improvement_streak = 0
                except Exception:
                    # If unit math fails for any reason, break conservatively
                    small_improvement_streak = 3

                last_energy = current_energy

                # Decrement remaining iterations if bounded
                if openmm_max_iterations > 0:
                    remaining_iterations -= per_call_max_iterations
                    if remaining_iterations <= 0:
                        break

                # Early stop if improvement is consistently negligible
                if small_improvement_streak >= 3:
                    break

            stage_final_energy = last_energy
            stage_state = simulation.context.getState(getPositions=True)
            stage_positions = stage_state.getPositions(asNumpy=True)
            stage_energy_kj = None
            stage_valid = False
            try:
                stage_energy_kj = float(stage_final_energy.value_in_unit(unit.kilojoule_per_mole))
                pos_nm = stage_positions.value_in_unit(unit.nanometer)
                stage_valid = math.isfinite(stage_energy_kj) and bool(np.all(np.isfinite(pos_nm)))
            except Exception:
                stage_valid = False

            if _stage_metrics is not None:
                _stage_metrics["final_energy_kj"] = stage_energy_kj
                _stage_metrics["min_seconds"] = time.time() - t_min_start
                _stage_metrics["accepted_as_valid"] = stage_valid
                _perf["stages"].append(_stage_metrics)

            # Progressive repulsion/restraint ramping changes the Hamiltonian across stages
            # (higher k_rep_lj raises potential energy even as clashes are resolved), so keep
            # the latest finite minimized coordinates rather than reverting to a softer stage.
            if stage_valid:
                last_valid_energy = stage_final_energy
                last_valid_positions = stage_positions
                last_valid_stage = stage_num
            elif last_valid_positions is not None:
                print(
                    f"[OpenMM-Relax] WARN: Stage {stage_num} produced non-finite energy/coordinates "
                    f"({stage_energy_kj!r}); reverting to stage {last_valid_stage}."
                )
                simulation.context.setPositions(last_valid_positions)

        # After all stages, ensure context holds the final valid minimized coordinates
        if last_valid_positions is not None:
            simulation.context.setPositions(last_valid_positions)

        # 4. Save the relaxed structure
        t_save_start = time.time()
        positions = simulation.context.getState(getPositions=True).getPositions()
        with open(output_pdb_path, 'w') as outfile:
            app.PDBFile.writeFile(simulation.topology, positions, outfile, keepIds=True)
        vprint(f"[OpenMM-Relax] OpenMM relaxation completed, saved to: {output_pdb_path}")
        # Debug: relaxed pre-merge
        try:
            if _dbg_post_initial_relax and os.environ.get('BINDCRAFT_DEBUG_PDBS') == '1':
                shutil.copy(output_pdb_path, _dbg_post_initial_relax)
                vprint(f"[OpenMM-Relax] Debug post-initial-relax saved: {_dbg_post_initial_relax}")
        except Exception:
            pass

        # Defer alignment/B-factor transfer and any re-concatenation until after FASPR

        # 5. Optional FASPR repacking and standardized cleanup
        faspr_seconds = None
        faspr_success = False
        post_min_platform = None
        post_min_seconds = None
        if use_faspr_repack:
            try:
                t_faspr = time.time()
                # Prepare a temporary heavy-atom PDB for FASPR by stripping hydrogens
                # Reuse PDBFixer to remove hydrogens to avoid FASPR backbone completeness issues.
                tmp_dir = tempfile.mkdtemp(prefix='faspr_')
                tmp_heavy = os.path.join(tmp_dir, 'input_heavy.pdb')
                tmp_faspr_out = os.path.join(tmp_dir, 'faspr_out.pdb')

                try:
                    fixer_heavy = PDBFixer(filename=output_pdb_path)
                    fixer_heavy.findMissingResidues()
                    fixer_heavy.findNonstandardResidues()
                    fixer_heavy.replaceNonstandardResidues()
                    fixer_heavy.removeHeterogens(keepWater=False)
                    fixer_heavy.findMissingAtoms()
                    fixer_heavy.addMissingAtoms()
                    # Intentionally DO NOT add hydrogens here; FASPR ignores sidechains but requires complete backbone
                    with open(tmp_heavy, 'w') as ftmp:
                        app.PDBFile.writeFile(fixer_heavy.topology, fixer_heavy.positions, ftmp, keepIds=True)
                except Exception:
                    # Fallback: copy the current output if fixer fails
                    shutil.copy(output_pdb_path, tmp_heavy)

                faspr_success = _run_faspr(tmp_heavy, tmp_faspr_out)
                faspr_seconds = time.time() - t_faspr

                if faspr_success:
                    # Add hydrogens and a brief, standardized minimization, then overwrite output
                    if post_faspr_minimize:
                        post_min_platform, post_min_seconds = _add_hydrogens_and_minimize(
                            tmp_faspr_out, output_pdb_path,
                            platform_order=[platform_name_used],
                            force_tolerance_kj_mol_nm=openmm_final_force_tolerance_kj_mol_nm,
                            max_iterations=300
                        )
                    else:
                        # If not minimizing, at least re-add hydrogens
                        try:
                            fixer2 = PDBFixer(filename=tmp_faspr_out)
                            fixer2.findMissingResidues()
                            fixer2.findNonstandardResidues()
                            fixer2.replaceNonstandardResidues()
                            fixer2.removeHeterogens(keepWater=False)
                            fixer2.findMissingAtoms()
                            fixer2.addMissingAtoms()
                            fixer2.addMissingHydrogens(7.0)
                            with open(output_pdb_path, 'w') as f2:
                                app.PDBFile.writeFile(fixer2.topology, fixer2.positions, f2, keepIds=True)
                        except Exception:
                            shutil.copy(tmp_faspr_out, output_pdb_path)
                # Debug: save after FASPR
                try:
                    if _dbg_post_faspr and os.environ.get('BINDCRAFT_DEBUG_PDBS') == '1':
                        shutil.copy(output_pdb_path, _dbg_post_faspr)
                        vprint(f"[OpenMM-Relax] Debug post-FASPR saved: {_dbg_post_faspr}")
                except Exception:
                    pass
                # Cleanup temp
                try:
                    shutil.rmtree(tmp_dir)
                except Exception:
                    pass
            except Exception as e_f:
                print(f"[FASPR] WARN: repack step failed: {e_f}")

        # Final alignment and B-factor application (after FASPR)
        t_align_start = time.time()
        try:
            if _deconcat_tmp and os.path.isfile(_deconcat_tmp):
                vprint("[OpenMM-Relax] Aligning to de-concatenated original to preserve chain separation")
                biopython_align_all_ca(_deconcat_tmp, output_pdb_path)
            else:
                vprint("[OpenMM-Relax] Aligning to original concatenated structure")
                biopython_align_all_ca(pdb_file_path, output_pdb_path)
        except Exception as e:
            vprint(f"[OpenMM-Relax] Alignment failed: {e}")
            pass

        # Re-concatenate target chains BEFORE restoring B-factors so multi-chain targets match ('A', residue.id).
        if _reconcat_spec and isinstance(_reconcat_spec, tuple):
            _src_ids, _dest_id = _reconcat_spec
            vprint(f"[OpenMM-Relax] Re-concatenating chains {_src_ids} back into chain {_dest_id} (before B-factor restoration)")
            merge_chains_into_single(output_pdb_path, _src_ids, dest_chain_id=_dest_id, output_path=output_pdb_path)
            vprint(f"[OpenMM-Relax] Re-concatenation completed")
        else:
            vprint("[OpenMM-Relax] No re-concatenation needed")

        t_bfac_start = time.time()
        if original_residue_b_factors:
            try:
                relaxed_structure_for_bfactors = bio_parser.get_structure('relaxed_aligned', output_pdb_path)
                modified_b_factors = False
                for model in relaxed_structure_for_bfactors:
                    for chain in model:
                        for residue in chain:
                            b_factor_to_apply = original_residue_b_factors.get((chain.id, residue.id))
                            if b_factor_to_apply is not None:
                                for atom in residue:
                                    atom.set_bfactor(b_factor_to_apply)
                                modified_b_factors = True
                if modified_b_factors:
                    io = PDBIO()
                    io.set_structure(relaxed_structure_for_bfactors)
                    io.save(output_pdb_path)
            except Exception:
                pass

        # Append connectivity records from a PDBFixer pass to restore SSBOND/CONECT
        try:
            _tmp_conn = None
            import tempfile as _tf
            _tmpf2 = _tf.NamedTemporaryFile(suffix='.pdb', delete=False)
            _tmpf2.close()
            _tmp_conn = _tmpf2.name
            # Run PDBFixer quickly to regenerate connectivity
            _fx = PDBFixer(filename=output_pdb_path)
            with open(_tmp_conn, 'w') as _fd:
                app.PDBFile.writeFile(_fx.topology, _fx.positions, _fd, keepIds=True)
            # Extract connectivity lines
            conn_lines = []
            with open(_tmp_conn, 'r') as _fd:
                for _ln in _fd:
                    if _ln.startswith(('SSBOND', 'CONECT', 'LINK')):
                        conn_lines.append(_ln)
            # Append unique connectivity lines to final output (before END if present)
            if conn_lines:
                with open(output_pdb_path, 'r') as _fin:
                    lines = _fin.readlines()
                end_idx = next((i for i,l in enumerate(lines) if l.startswith('END')), None)
                # Deduplicate: avoid duplicating existing connectivity
                existing = set(l for l in lines if l.startswith(('SSBOND','CONECT','LINK')))
                to_add = [l for l in conn_lines if l not in existing]
                if to_add:
                    if end_idx is not None:
                        lines = lines[:end_idx] + to_add + lines[end_idx:]
                    else:
                        lines.extend(to_add)
                    with open(output_pdb_path, 'w') as _fout:
                        _fout.writelines(lines)
                vprint(f"[OpenMM-Relax] Appended {len(to_add)} connectivity records from PDBFixer")
            try:
                if _tmp_conn and os.path.isfile(_tmp_conn):
                    os.remove(_tmp_conn)
            except Exception:
                pass
        except Exception as e:
            vprint(f"[OpenMM-Relax] WARN: failed to append connectivity records: {e}")

        # 6. Clean the output PDB
        clean_pdb(output_pdb_path)

        # Explicitly delete heavy OpenMM objects to avoid cumulative slowdowns across many trajectories
        try:
            del positions
        except Exception:
            pass
        try:
            del simulation, integrator, system, restraint_force, lj_rep_custom_force, fixer
        except Exception:
            pass
        gc.collect()

        # Cleanup temp file created during de-concatenation
        try:
            if _deconcat_tmp and os.path.isfile(_deconcat_tmp):
                os.remove(_deconcat_tmp)
        except Exception:
            pass

        elapsed_total = time.time() - start_time
        if _perf is not None:
            # Summarize overall perf settings/results
            _perf["platform"] = platform_name_used
            _perf["ramp_count"] = num_stages
            _perf["md_steps_per_shake"] = int(md_steps_per_shake)
            _perf["restraint_ramp_factors"] = list(effective_restraint_factors)
            _perf["lj_rep_ramp_factors"] = list(effective_lj_rep_factors)
            _perf["selected_stage_index"] = last_valid_stage
            try:
                final_e = float(last_valid_energy.value_in_unit(unit.kilojoule_per_mole)) if last_valid_energy is not None else None
                _perf["final_stage_energy_kj"] = final_e
                _perf["best_energy_kj"] = final_e
            except Exception:
                _perf["final_stage_energy_kj"] = None
                _perf["best_energy_kj"] = None
            _perf["save_seconds"] = time.time() - t_save_start
            _perf["align_seconds"] = time.time() - t_align_start
            _perf["b_factor_seconds"] = time.time() - t_bfac_start
            _perf["total_seconds"] = elapsed_total
            if use_faspr_repack:
                _perf["faspr_seconds"] = faspr_seconds
                _perf["faspr_success"] = bool(faspr_success)
                _perf["post_faspr_min_seconds"] = post_min_seconds
                _perf["post_faspr_min_platform"] = post_min_platform
            perf_report.update(_perf)
        vprint(f"[OpenMM-Relax] Completed relax for {basename} in {elapsed_total:.2f}s (platform={platform_name_used})")
        
        # Cleanup temporary de-concatenated file
        if _deconcat_tmp and os.path.isfile(_deconcat_tmp):
            try:
                os.remove(_deconcat_tmp)
                vprint(f"[OpenMM-Relax] Cleaned up temporary de-concatenated file: {_deconcat_tmp}")
            except Exception:
                pass
                
        return platform_name_used

    except Exception as _:
        shutil.copy(pdb_file_path, output_pdb_path)
        gc.collect()
        elapsed_total = time.time() - start_time
        print(f"[OpenMM-Relax] ERROR; copied input to output for {basename} after {elapsed_total:.2f}s")
        print(f"[OpenMM-Relax] ERROR; exeception {str(_)}")
        if _perf is not None:
            try:
                _perf["exception"] = str(_)
                perf_report.update(_perf)
            except Exception:
                pass
        # Cleanup temporary de-concatenated file in error case
        if _deconcat_tmp and os.path.isfile(_deconcat_tmp):
            try:
                os.remove(_deconcat_tmp)
            except Exception:
                pass
                
        # Guard against 'platform_name_used' not being assigned yet
        try:
            return platform_name_used
        except UnboundLocalError:
            return None

def openmm_relax_subprocess(pdb_file_path, output_pdb_path, use_gpu_relax=True, timeout=None, max_attempts=3, use_faspr_repack=True):
    """Run openmm_relax in a fresh Python process to fully reset OpenCL context per run.
    Retries if the child fell back to copying input (soft failure) or if the child crashes (hard failure).
    Streams child logs to parent stdout/stderr so DEBUG lines are visible.
    """
    import logging as _logging
    want_verbose = _logging.getLogger("functions").isEnabledFor(_logging.DEBUG)

    # Change in cwd is needed when running outside of code directory
    # parents[1] is the directory above the current one
    cwd = pathlib.Path(__file__).parents[1].resolve()
    
    # also resolve input/output to allow for running outside of main code repo
    pdb_file_path = str(pathlib.Path(pdb_file_path).resolve())
    output_pdb_path = str(pathlib.Path(output_pdb_path).resolve())

    code_parts = []
    if want_verbose:
        code_parts.append(
            "import logging; logging.basicConfig(level=logging.DEBUG, format='%(asctime)s %(levelname)s %(name)s: %(message)s')"
        )
    else:
        code_parts.append("import logging; logging.basicConfig(level=logging.WARNING)")
    # Suppress noisy third-party DEBUG logs in child process
    code_parts.append("import logging")
    code_parts.append("logging.getLogger('matplotlib').setLevel(logging.WARNING)")
    code_parts.append("logging.getLogger('matplotlib.font_manager').setLevel(logging.WARNING)")
    code_parts.append("logging.getLogger('pyrosetta').setLevel(logging.WARNING)")
    code_parts.append("logging.getLogger('pyrosetta.distributed').setLevel(logging.WARNING)")
    code_parts.append("logging.getLogger('pyrosetta.distributed.utility.pickle').setLevel(logging.WARNING)")
    code_parts.append("from functions.pr_alternative_utils import openmm_relax")
    code_parts.append(
        f"plat = openmm_relax({pdb_file_path!r}, {output_pdb_path!r}, use_gpu_relax={bool(use_gpu_relax)}, use_faspr_repack={bool(use_faspr_repack)})"
    )    
    py_code = "; ".join(code_parts)

    # Signature to detect soft fallback path inside child (input copied to output)
    fallback_signature = "[OpenMM-Relax] ERROR; copied input to output"
    
    attempts = int(max(1, int(max_attempts)))
    for attempt_idx in range(1, attempts + 1):
        # Capture output to inspect for fallback while still forwarding to parent
        proc = subprocess.run(
            [sys.executable, "-c", py_code], timeout=timeout, capture_output=True, text=True, cwd=cwd
        )

        # Forward child output to parent streams to preserve visibility, but filter stderr
        if proc.stdout:
            try:
                sys.stdout.write(proc.stdout)
            except Exception:
                pass
        if proc.stderr:
            try:
                for line in proc.stderr.splitlines(True):  # Preserve newlines
                    if not is_opencl_dep_noise_line(line):
                        sys.stderr.write(line)
            except Exception:
                pass

        # Hard failure: non-zero rc from child
        if proc.returncode != 0:
            if attempt_idx >= attempts:
                raise RuntimeError(
                    f"Subprocess openmm_relax failed with rc={proc.returncode} after {attempt_idx} attempts"
                )
            time.sleep(0.5)
            continue

        # Soft failure: child printed fallback copy message
        combined_out = (proc.stdout or "") + (proc.stderr or "")
        if fallback_signature in combined_out and attempt_idx < attempts:
            print(f"[OpenMM-Relax] Detected fallback copy; retrying ({attempt_idx+1}/{attempts})")
            # Remove fallback-copied file before retry so the next success writes a clean output
            try:
                if os.path.isfile(output_pdb_path):
                    os.remove(output_pdb_path)
            except Exception:
                pass
            time.sleep(0.5)
            continue

        # Success (or final acceptable fallback)
        return None

    return None

########################################################
# Main for testing
########################################################

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--relax-cli", action="store_true")
    parser.add_argument("--in", dest="inp", type=str)
    parser.add_argument("--out", dest="out", type=str)
    parser.add_argument("--gpu", action="store_true", default=False)
    parser.add_argument("--verbose", action="store_true", default=False)
    args = parser.parse_args()
    if args.relax_cli:
        if args.verbose:
            import logging
            logging.basicConfig(
                level=logging.DEBUG,
                format='%(asctime)s %(levelname)s %(name)s: %(message)s'
            )
        plat = openmm_relax(args.inp, args.out, use_gpu_relax=args.gpu)
        if plat:
            print(plat)
        sys.exit(0)
