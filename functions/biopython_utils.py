# Portions Copyright (c) 2024 Martin Pacesa (MIT License; see THIRD_PARTY_LICENSES.md).
# Modifications and additions Copyright (c) 2026 Ariax Bio, LLC.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0

####################################
################ BioPython functions
####################################
### Import dependencies
import hashlib
import os
import re
import shutil
import stat
import string
import subprocess
import math
import gc
import tempfile
import threading
import uuid
import warnings
import numpy as np
from collections import defaultdict
from scipy.spatial import cKDTree
from Bio import BiopythonWarning
from Bio.PDB import PDBParser, DSSP, Selection, Polypeptide, PDBIO, Superimposer
from Bio.PDB.AbstractPropertyMap import AbstractResiduePropertyMap
from Bio.PDB.DSSP import dssp_dict_from_pdb_file, residue_max_acc as _dssp_residue_max_acc
from Bio.PDB.PDBExceptions import PDBException
from Bio.PDB.Polypeptide import is_aa, protein_letters_3to1
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.SVDSuperimposer import SVDSuperimposer
from Bio.PDB.Selection import unfold_entities
from .logging_utils import vprint
from .scoring_cache import (
    clear_pdb_cache,
    get_parsed_pdb,
    invalidate_pdb_cache,
    pdb_cache_stats,
)

# Global cache for DSSP results to reduce redundant calculations
_dssp_cache = {}

# Bounded stat-keyed cache for DSSP binary SHA-256 digests and version strings
_dssp_meta_lock = threading.Lock()
_dssp_binary_digest_cache = {}
_DSSP_BINARY_DIGEST_CACHE_MAX = 64
_dssp_version_cache = {}
_DSSP_VERSION_CACHE_MAX = 64
_BIOPYTHON_DSSP = DSSP
_DSSP_CYS_RE = re.compile(r"[a-z]")


def _resolve_dssp_executable(dssp_path):
    """Resolve ``dssp_path`` to a real filesystem executable path, or ``None`` if unresolved."""
    if dssp_path is None:
        return None
    try:
        raw = os.fspath(dssp_path)
    except TypeError:
        return None
    if isinstance(raw, bytes):
        try:
            raw = os.fsdecode(raw)
        except Exception:
            return None
    text = str(raw).strip()
    if not text:
        return None
    if os.path.isfile(text):
        return os.path.realpath(text)
    resolved = shutil.which(text)
    if resolved and os.path.isfile(resolved):
        return os.path.realpath(resolved)
    return None


def _dssp_binary_identity(dssp_path):
    """Normalize ``dssp_path`` into a replacement-sensitive executable identity for ``_dssp_cache`` keys.

    Includes resolved realpath, device/inode/size/mtime/ctime, and a SHA-256 content
    digest so in-place replacement (even preserving size and mtime) invalidates the cache.
    """
    if dssp_path is None:
        return ""
    try:
        raw = os.fspath(dssp_path)
    except TypeError:
        return str(dssp_path)
    if isinstance(raw, bytes):
        try:
            raw = os.fsdecode(raw)
        except Exception:
            return repr(raw)
    text = str(raw).strip()
    if not text:
        return ""
    real = _resolve_dssp_executable(text)
    if real is not None:
        try:
            st = os.stat(real)
            stat_sig = (
                real,
                int(st.st_dev),
                int(st.st_ino),
                int(st.st_size),
                int(st.st_mtime_ns),
                int(st.st_ctime_ns),
            )
            with _dssp_meta_lock:
                digest_hex = _dssp_binary_digest_cache.get(stat_sig)
            if digest_hex is None:
                digest = hashlib.sha256()
                with open(real, "rb") as fh:
                    for chunk in iter(lambda: fh.read(65536), b""):
                        digest.update(chunk)
                digest_hex = digest.hexdigest()
                with _dssp_meta_lock:
                    if len(_dssp_binary_digest_cache) >= _DSSP_BINARY_DIGEST_CACHE_MAX:
                        _dssp_binary_digest_cache.clear()
                    _dssp_binary_digest_cache[stat_sig] = digest_hex
            return (*stat_sig, digest_hex)
        except OSError:
            return real
    return text


def _dssp_cache_key(pdb_file, dssp_path=None):
    """Build a content-addressed cache key anchored to PDB content/stat and DSSP binary identity."""
    dssp_id = _dssp_binary_identity(dssp_path) if dssp_path is not None else None
    try:
        path_str = os.fspath(pdb_file)
    except TypeError:
        return (pdb_file, dssp_id) if dssp_id is not None else pdb_file
    if isinstance(path_str, bytes):
        try:
            path_str = os.fsdecode(path_str)
        except Exception:
            return (pdb_file, dssp_id) if dssp_id is not None else pdb_file
    if isinstance(path_str, str) and os.path.isfile(path_str):
        try:
            abs_path = os.path.abspath(path_str)
            st = os.stat(abs_path)
            digest = hashlib.sha256()
            with open(abs_path, "rb") as fh:
                for chunk in iter(lambda: fh.read(65536), b""):
                    digest.update(chunk)
            if dssp_id is not None:
                return (abs_path, int(st.st_size), int(st.st_mtime_ns), digest.hexdigest(), dssp_id)
            return (abs_path, int(st.st_size), int(st.st_mtime_ns), digest.hexdigest())
        except OSError:
            return (pdb_file, dssp_id) if dssp_id is not None else pdb_file
    return (pdb_file, dssp_id) if dssp_id is not None else pdb_file

def _get_cached_dssp_version(dssp_path):
    """Return cached DSSP version string for ``dssp_path`` keyed by binary identity."""
    bin_id = _dssp_binary_identity(dssp_path)
    with _dssp_meta_lock:
        cached = _dssp_version_cache.get(bin_id)
    if cached is not None:
        return cached
    version_string = subprocess.check_output([dssp_path, "--version"], text=True)
    match = re.search(r"\s*([\d.]+)", version_string)
    if match is None:
        raise ValueError(f"Could not parse DSSP version from {version_string!r}")
    ver = match.group(1)
    with _dssp_meta_lock:
        if len(_dssp_version_cache) >= _DSSP_VERSION_CACHE_MAX:
            _dssp_version_cache.clear()
        _dssp_version_cache[bin_id] = ver
    return ver


def _build_fast_dssp_map(parsed, dssp_dict, dssp_keys):
    """Build an ``AbstractResiduePropertyMap`` matching ``Bio.PDB.DSSP`` without ``PDBParser``."""
    max_acc = _dssp_residue_max_acc["Sander"]
    dssp_map = {}
    dssp_list = []
    for key in dssp_keys:
        chain_id, res_id = key
        chain_data = parsed.chains.get(chain_id)
        if chain_data is None or res_id[0] != " " or res_id[2] != " ":
            return None
        resname = chain_data.res_names_by_resseq.get(res_id[1])
        if resname is None:
            return None
        (
            aa,
            ss,
            acc,
            phi,
            psi,
            dssp_index,
            nh_o_1_relidx,
            nh_o_1_energy,
            o_nh_1_relidx,
            o_nh_1_energy,
            nh_o_2_relidx,
            nh_o_2_energy,
            o_nh_2_relidx,
            o_nh_2_energy,
        ) = dssp_dict[key]
        try:
            rel_acc = acc / max_acc[resname]
            if rel_acc > 1.0:
                rel_acc = 1.0
        except KeyError:
            rel_acc = "NA"
        one_letter = protein_letters_3to1.get(resname, "X")
        if one_letter == "C" and _DSSP_CYS_RE.match(aa):
            aa = "C"
        if one_letter != aa:
            return None
        dssp_vals = (
            dssp_index,
            aa,
            ss,
            rel_acc,
            phi,
            psi,
            nh_o_1_relidx,
            nh_o_1_energy,
            o_nh_1_relidx,
            o_nh_1_energy,
            nh_o_2_relidx,
            nh_o_2_energy,
            o_nh_2_relidx,
            o_nh_2_energy,
        )
        dssp_map[key] = dssp_vals
        dssp_list.append(dssp_vals)
    return AbstractResiduePropertyMap(dssp_map, dssp_keys, dssp_list)


def _run_dssp(model, pdb_file, dssp_path):
    """Keep DSSP diagnostics except its harmless PDB format probe on success."""
    result = None
    notices = []
    try:
        with warnings.catch_warnings(record=True) as notices:
            use_fast = (
                model is None
                and DSSP is _BIOPYTHON_DSSP
                and isinstance(pdb_file, (str, os.PathLike))
                and os.fspath(pdb_file).lower().endswith((".pdb", ".ent"))
                and os.path.isfile(pdb_file)
            )
            if use_fast:
                parsed = get_parsed_pdb(pdb_file)
                if parsed.is_fast_path:
                    dssp_version = _get_cached_dssp_version(dssp_path)
                    dssp_dict, dssp_keys = dssp_dict_from_pdb_file(
                        os.fspath(pdb_file), dssp_path, dssp_version
                    )
                    result = _build_fast_dssp_map(parsed, dssp_dict, dssp_keys)
            if result is None:
                eff_model = model
                if eff_model is None and DSSP is _BIOPYTHON_DSSP:
                    eff_model = PDBParser(QUIET=True).get_structure("protein", pdb_file)[0]
                result = DSSP(eff_model, pdb_file, dssp=dssp_path)
        return result
    finally:
        for notice in notices:
            # Biopython warns on any stderr, including this successful fallback.
            # Do not hide failures, empty results, or additional diagnostics.
            harmless_pdb_probe = (
                result is not None and len(result) > 0
                and os.fspath(pdb_file).lower().endswith(('.pdb', '.ent'))
                and notice.category is UserWarning
                and notice.filename.replace('\\', '/').endswith('/Bio/PDB/DSSP.py')
                and str(notice.message).strip() ==
                'parse error at line 1: This file does not seem to be an mmCIF file'
            )
            if not harmless_pdb_probe:
                warnings.warn_explicit(notice.message, notice.category,
                                       notice.filename, notice.lineno)

def safe_dssp_calculation(model, pdb_file, dssp_path, max_retries=3, *, cache_failure=True):
    """
    Safely calculate DSSP with proper subprocess cleanup and retry logic.
    Uses caching to avoid redundant calculations on the same file and DSSP binary.
    Pass ``cache_failure=False`` for speculative background/prewarm calls so transient
    failures never poison foreground ``calc_ss_percentage`` retries.
    Returns DSSP object or None if all attempts fail.
    """
    # Resolve configured executable explicitly before calling Biopython DSSP so generic
    # aliases (e.g. "dssp" when only "mkdssp" is on PATH) never get silently substituted
    # inside Biopython and cached under the unresolved alias name.
    resolved_primary = _resolve_dssp_executable(dssp_path)
    if resolved_primary is not None:
        effective_primary = resolved_primary
    elif isinstance(dssp_path, str) and dssp_path.strip() in ("dssp", "mkdssp"):
        alt_resolved = _resolve_dssp_executable("mkdssp") or _resolve_dssp_executable("dssp")
        effective_primary = alt_resolved if alt_resolved is not None else dssp_path
    else:
        effective_primary = dssp_path

    # Create a cache key anchored to file content/stat and resolved DSSP binary identity
    cache_key = _dssp_cache_key(pdb_file, effective_primary)
    
    # Check if we already have this result cached
    if cache_key in _dssp_cache:
        return _dssp_cache[cache_key]
    
    for attempt in range(max_retries):
        dssp = None
        try:
            # Ensure provided executable is executable if it is a file path
            if isinstance(effective_primary, str) and os.path.isfile(effective_primary):
                try:
                    if not os.access(effective_primary, os.X_OK):
                        st = os.stat(effective_primary)
                        os.chmod(effective_primary, st.st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
                except Exception:
                    pass

            # Primary attempt with explicitly resolved executable
            executed_cmd = effective_primary
            try:
                dssp = _run_dssp(model, pdb_file, effective_primary)
            except Exception as primary_error:
                # Fallback to system-installed mkdssp/dssp if available on PATH
                last_error = primary_error
                for alt_cmd in ("mkdssp", "dssp"):
                    alt_target = _resolve_dssp_executable(alt_cmd)
                    if not alt_target or alt_target == effective_primary:
                        continue
                    alt_key = _dssp_cache_key(pdb_file, alt_target)
                    if alt_key in _dssp_cache and _dssp_cache[alt_key] is not None:
                        return _dssp_cache[alt_key]
                    try:
                        dssp = _run_dssp(model, pdb_file, alt_target)
                        executed_cmd = alt_target
                        last_error = None
                        break
                    except Exception as e_alt:
                        last_error = e_alt
                if dssp is None and last_error is not None:
                    raise last_error
            # Cache the successful result under the actually executed binary's identity
            executed_key = (
                cache_key if executed_cmd == effective_primary else _dssp_cache_key(pdb_file, executed_cmd)
            )
            _dssp_cache[executed_key] = dssp
            return dssp
        except Exception as e:
            if attempt < max_retries - 1:
                vprint(f"DSSP attempt {attempt + 1} failed for {pdb_file}: {e}. Retrying...")
                gc.collect()  # Force cleanup before retry
            else:
                vprint(f"DSSP calculation failed after {max_retries} attempts for {pdb_file}: {e}")
                # Cache the failure only for foreground calls (never speculative prewarms)
                if cache_failure:
                    _dssp_cache[cache_key] = None
                return None
        finally:
            # Ensure any partial DSSP objects are cleaned up on retries without
            # forcing a full gen-2 stop-the-world gc.collect() on every healthy call.
            if dssp is not None and attempt < max_retries - 1:
                try:
                    del dssp
                except Exception:
                    pass
    return None

def clear_dssp_cache():
    """Clear the DSSP and scoring PDB caches to free memory."""
    global _dssp_cache
    _dssp_cache.clear()
    with _dssp_meta_lock:
        _dssp_binary_digest_cache.clear()
        _dssp_version_cache.clear()
    clear_pdb_cache()
    gc.collect()

# analyze sequence composition of design
def validate_design_sequence(sequence, num_clashes, advanced_settings):
    note_array = []

    # Check if protein contains clashes after relaxation
    if (
        num_clashes is not None
        and not (isinstance(num_clashes, (float, np.floating)) and not math.isfinite(float(num_clashes)))
        and num_clashes > 0
    ):
        note_array.append('Relaxed structure contains clashes.')

    # Check if the sequence contains disallowed amino acids
    if advanced_settings["omit_AAs"]:
        restricted_AAs = advanced_settings["omit_AAs"].split(',')
        for restricted_AA in restricted_AAs:
            if restricted_AA in sequence:
                note_array.append('Contains: '+restricted_AA+'!')

    # Analyze the protein
    analysis = ProteinAnalysis(sequence)

    # Calculate the reduced extinction coefficient per 1% solution
    extinction_coefficient_reduced = analysis.molar_extinction_coefficient()[0]
    molecular_weight = round(analysis.molecular_weight() / 1000, 2)
    extinction_coefficient_reduced_1 = round(extinction_coefficient_reduced / molecular_weight * 0.01, 2)

    # Check if the absorption is high enough
    if extinction_coefficient_reduced_1 <= 2:
        note_array.append(f'Absorption value is {extinction_coefficient_reduced_1}, consider adding tryptophane to design.')

    # Join the notes into a single string
    notes = ' '.join(note_array)

    return notes

# temporary function, calculate RMSD of input PDB and trajectory target
def target_pdb_rmsd(trajectory_pdb, starting_pdb, chain_ids_string):
    parsed_trajectory = get_parsed_pdb(trajectory_pdb)
    parsed_starting = get_parsed_pdb(starting_pdb)

    # Extract chain A from trajectory_pdb
    chain_traj = parsed_trajectory.chains['A']

    # Extract the specified chains from starting_pdb
    chain_ids = [cid.strip() for cid in chain_ids_string.split(',')]
    if len(chain_ids) == 1:
        ch_start = parsed_starting.chains[chain_ids[0]]
        start_has_ca = ch_start.std_has_ca
        start_ca_coords = ch_start.std_ca_coords
    else:
        start_chains = [parsed_starting.chains[cid] for cid in chain_ids]
        start_has_ca = np.concatenate([c.std_has_ca for c in start_chains])
        start_ca_coords = np.concatenate([c.std_ca_coords for c in start_chains], axis=0)

    # Ensure that both structures have the same number of residues
    min_length = min(len(start_has_ca), len(chain_traj.std_has_ca))
    fixed_coord = start_ca_coords[:min_length][start_has_ca[:min_length]].astype(np.float64)
    moving_coord = chain_traj.std_ca_coords[:min_length][chain_traj.std_has_ca[:min_length]].astype(np.float64)

    if len(fixed_coord) != len(moving_coord):
        raise PDBException("Fixed and moving atom lists differ in size")

    # Calculate RMSD using structural alignment (matches Bio.PDB.Superimposer)
    sup = SVDSuperimposer()
    sup.set(fixed_coord, moving_coord)
    sup.run()
    rmsd = sup.get_rms()

    return round(rmsd, 2)

# detect C alpha clashes for deformed trajectories
def calculate_clash_score(pdb_file, threshold=2.4, only_ca=False):
    parsed = get_parsed_pdb(pdb_file)

    if not only_ca:
        # Sidechain/heavy-atom clashes only count pairs between different chains
        chain_arrays = [arr for arr in parsed.heavy_by_chain.values() if len(arr) > 0]
        if len(chain_arrays) < 2:
            return 0
        trees = [cKDTree(arr) for arr in chain_arrays]
        total = 0
        for a in range(len(trees)):
            for b in range(a + 1, len(trees)):
                total += int(trees[a].count_neighbors(trees[b], threshold))
        return total

    mask = parsed.heavy_is_ca
    coords = parsed.heavy_coords[mask]
    if len(coords) == 0:
        return 0
    cidx = parsed.heavy_chain_idx[mask]
    rseq = parsed.heavy_resseq[mask]

    tree = cKDTree(coords)
    pairs = tree.query_pairs(threshold, output_type="ndarray")
    if len(pairs) == 0:
        return 0
    i = pairs[:, 0]
    j = pairs[:, 1]
    same_chain = cidx[i] == cidx[j]
    res_diff = np.abs(rseq[i] - rseq[j])
    # Exclude same residue (diff == 0) and directly sequential residues (diff == 1) in same chain
    return int(np.count_nonzero((~same_chain) | (res_diff > 1)))

three_to_one_map = {
    'ALA': 'A', 'CYS': 'C', 'ASP': 'D', 'GLU': 'E', 'PHE': 'F',
    'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LYS': 'K', 'LEU': 'L',
    'MET': 'M', 'ASN': 'N', 'PRO': 'P', 'GLN': 'Q', 'ARG': 'R',
    'SER': 'S', 'THR': 'T', 'VAL': 'V', 'TRP': 'W', 'TYR': 'Y'
}

def resolve_target_chains(available_chains, binder_chain="B", target_chain=None):
    """Resolve ordered target chain IDs present in ``available_chains``.

    - If ``target_chain`` is provided (comma/+/whitespace-separated string or iterable of chain IDs),
      return matching chain IDs present in ``available_chains`` (excluding ``binder_chain``),
      preserving requested order; if none match, fall back to all non-binder chains.
    - If ``target_chain`` is ``None`` (or empty), return ALL chains in ``available_chains``
      other than ``binder_chain`` in structure order.
    """
    avail_list = []
    avail_set = set()
    for ch in available_chains:
        cid = ch.id if hasattr(ch, "id") else str(ch)
        if cid not in avail_set:
            avail_list.append(cid)
            avail_set.add(cid)

    non_binder = [cid for cid in avail_list if cid != binder_chain]

    if target_chain is None:
        return non_binder

    if isinstance(target_chain, str):
        tokens = [tok for tok in re.split(r"[,+\s]+", target_chain.strip()) if tok]
    else:
        tokens = [str(tok).strip() for tok in target_chain if str(tok).strip()]

    if not tokens:
        return non_binder

    present = []
    seen_req = set()
    for cid in tokens:
        if cid in avail_set and cid != binder_chain and cid not in seen_req:
            present.append(cid)
            seen_req.add(cid)
    return present if present else non_binder


# identify interacting residues at the binder interface
def hotspot_residues(trajectory_pdb, binder_chain="B", atom_distance_cutoff=4.0, target_chain=None):
    parsed = get_parsed_pdb(trajectory_pdb)

    # Get the specified binder chain
    binder_data = parsed.chains.get(binder_chain)
    if binder_data is None or len(binder_data.all_coords) == 0:
        return {}

    # Resolve target chain(s) consistently with multi-chain SASA and tmol scoring
    target_chains = resolve_target_chains(parsed.chain_order, binder_chain=binder_chain, target_chain=target_chain)
    target_arrays = [parsed.chains[cid].all_coords for cid in target_chains if len(parsed.chains[cid].all_coords) > 0]
    if not target_arrays:
        return {}
    target_coords = target_arrays[0] if len(target_arrays) == 1 else np.concatenate(target_arrays, axis=0)

    # Build KD trees for both chains
    binder_tree = cKDTree(binder_data.all_coords)
    target_tree = cKDTree(target_coords)

    # Query the tree for pairs of atoms within the distance cutoff
    pairs = binder_tree.query_ball_tree(target_tree, atom_distance_cutoff)

    interacting_residues = {}
    all_resseq = binder_data.all_resseq
    all_resname = binder_data.all_resname
    for binder_idx, close_indices in enumerate(pairs):
        if not close_indices:
            continue
        aa_single_letter = three_to_one_map.get(all_resname[binder_idx])
        if aa_single_letter is not None:
            interacting_residues[all_resseq[binder_idx]] = aa_single_letter

    return interacting_residues

def _parse_interface_residue_numbers(interface_residues, chain_id="B"):
    """Normalize interface residue specs (int/str iterable, dict, or CSV string) to int residue numbers.

    Only strips a leading chain prefix matching ``chain_id`` (or parses bare integers);
    residue IDs belonging to other chains (e.g. ``"A5"`` when ``chain_id="B"``) are ignored.
    """
    if isinstance(interface_residues, dict):
        raw_items = interface_residues.keys()
    elif isinstance(interface_residues, str):
        raw_items = [tok.strip() for tok in interface_residues.split(",") if tok.strip()]
    else:
        raw_items = interface_residues

    parsed = set()
    for item in raw_items:
        if isinstance(item, (int, np.integer)) and not isinstance(item, bool):
            parsed.add(int(item))
        elif isinstance(item, str):
            tok = item.strip()
            if not tok:
                continue
            if chain_id and tok.startswith(chain_id):
                try:
                    parsed.add(int(tok[len(chain_id):]))
                    continue
                except ValueError:
                    pass
            try:
                parsed.add(int(tok))
            except ValueError:
                pass
    return parsed

# calculate secondary structure percentage of design
def calc_ss_percentage(pdb_file, advanced_settings, chain_id="B", atom_distance_cutoff=4.0, interface_residues=None):
    # Reuse cached parsed PDB coordinates/B-factors (and validate file existence)
    parsed = get_parsed_pdb(pdb_file)

    # Calculate DSSP (hits _dssp_cache with zero PDBParser work when prewarmed)
    dssp = safe_dssp_calculation(None, pdb_file, advanced_settings["dssp_path"])
    if dssp is None:
        print(f"Warning: DSSP calculation failed for {pdb_file}, returning default values")
        # Return default values if DSSP fails: helix%, beta%, loop%, interface_helix%, interface_beta%, interface_loop%, i_plddt, ss_plddt
        return 0.0, 0.0, 100.0, 0.0, 0.0, 100.0, 0.0, 0.0

    # Prepare to count residues
    ss_counts = defaultdict(int)
    ss_interface_counts = defaultdict(int)
    plddts_interface = []
    plddts_ss = []

    # Get chain and interacting residues once
    chain_data = parsed.chains[chain_id]
    if interface_residues is None:
        interacting_residues = set(hotspot_residues(pdb_file, chain_id, atom_distance_cutoff).keys())
    else:
        interacting_residues = _parse_interface_residue_numbers(interface_residues, chain_id=chain_id)

    for residue_id, avg_plddt in chain_data.res_bfactors:
        if (chain_id, residue_id) in dssp:
            ss = dssp[(chain_id, residue_id)][2]  # Get the secondary structure
            ss_type = 'loop'
            if ss in ['H', 'G', 'I']:
                ss_type = 'helix'
            elif ss == 'E':
                ss_type = 'sheet'

            ss_counts[ss_type] += 1

            if ss_type != 'loop':
                # calculate secondary structure normalised pLDDT
                plddts_ss.append(avg_plddt)

            if residue_id in interacting_residues:
                ss_interface_counts[ss_type] += 1

                # calculate interface pLDDT
                plddts_interface.append(avg_plddt)

    # Calculate percentages
    total_residues = sum(ss_counts.values())
    total_interface_residues = sum(ss_interface_counts.values())

    percentages = calculate_percentages(total_residues, ss_counts['helix'], ss_counts['sheet'])
    interface_percentages = calculate_percentages(total_interface_residues, ss_interface_counts['helix'], ss_interface_counts['sheet'])

    i_plddt = round(sum(plddts_interface) / len(plddts_interface) / 100, 2) if plddts_interface else 0
    ss_plddt = round(sum(plddts_ss) / len(plddts_ss) / 100, 2) if plddts_ss else 0

    return (*percentages, *interface_percentages, i_plddt, ss_plddt)

def calculate_percentages(total, helix, sheet):
    helix_percentage = round((helix / total) * 100,2) if total > 0 else 0
    sheet_percentage = round((sheet / total) * 100,2) if total > 0 else 0
    loop_percentage = round(((total - helix - sheet) / total) * 100,2) if total > 0 else 0

    return helix_percentage, sheet_percentage, loop_percentage


# PyRosetta-free implementation of align_pdbs using Biopython
def biopython_align_pdbs(reference_pdb, align_pdb, reference_chain_id, align_chain_id):
    """
    Aligns the align_pdb to the reference_pdb using Biopython and overwrites
    the align_pdb file with the aligned structure.
    
    Args:
        reference_pdb: Path to the reference PDB file
        align_pdb: Path to the PDB file to be aligned
        reference_chain_id: Chain ID of the reference structure to use for alignment
        align_chain_id: Chain ID of the structure to be aligned
    """
    # If the chain IDs contain commas, split them and only take the first value
    reference_chain_id = reference_chain_id.split(',')[0]
    align_chain_id = align_chain_id.split(',')[0]

    # Reuse cached reference CA coordinates; parse moving structure for transform+save
    parsed_ref = get_parsed_pdb(reference_pdb)
    ref_ca = parsed_ref.chains[reference_chain_id].ext_ca_coords

    parser = PDBParser(QUIET=True)
    align_structure = parser.get_structure('align', align_pdb)
    align_chain = align_structure[0][align_chain_id]

    align_atoms = [residue['CA'] for residue in align_chain if is_aa(residue) and 'CA' in residue]

    # Use min length to ensure comparable sets
    min_length = min(len(ref_ca), len(align_atoms))
    if min_length == 0:
        print(
            f"Warning: No common C-alpha atoms found for alignment between "
            f"{reference_pdb} ({reference_chain_id}) and {align_pdb} ({align_chain_id}); skipping alignment."
        )
        return
    fixed_coord = ref_ca[:min_length].astype(np.float64)
    moving_coord = np.array([atom.get_coord() for atom in align_atoms[:min_length]], dtype=np.float64)

    # Align structures (bit-identical to Bio.PDB.Superimposer)
    sup = SVDSuperimposer()
    sup.set(fixed_coord, moving_coord)
    sup.run()
    rot, tran = sup.get_rotran()
    rot_f = rot.astype("f")
    tran_f = tran.astype("f")

    # Apply rotation/translation to all atoms in the structure
    for atom in align_structure.get_atoms():
        atom.transform(rot_f, tran_f)

    # Save the aligned structure
    io = PDBIO()
    io.set_structure(align_structure)
    io.save(align_pdb)

    # Clean the aligned PDB to maintain consistency and invalidate cached coords
    from .generic_utils import clean_pdb
    clean_pdb(align_pdb)
    invalidate_pdb_cache(align_pdb)


# PyRosetta-free implementation of unaligned_rmsd using Biopython
def biopython_unaligned_rmsd(reference_pdb, align_pdb, reference_chain_id, align_chain_id):
    """
    Calculate RMSD between two PDB structures without aligning them first.
    
    Args:
        reference_pdb: Path to the reference PDB file
        align_pdb: Path to the PDB file to compare
        reference_chain_id: Chain ID of the reference structure
        align_chain_id: Chain ID of the structure to compare

    Returns:
        float: RMSD value
    """
    # If the chain IDs contain commas, split them and only take the first value
    reference_chain_id = reference_chain_id.split(',')[0]
    align_chain_id = align_chain_id.split(',')[0]

    parsed_ref = get_parsed_pdb(reference_pdb)
    parsed_aln = get_parsed_pdb(align_pdb)

    ref_ca = parsed_ref.chains[reference_chain_id].ext_ca_coords
    aln_ca = parsed_aln.chains[align_chain_id].ext_ca_coords

    # Use min length to ensure comparable sets
    min_length = min(len(ref_ca), len(aln_ca))
    if min_length == 0:
        print(
            f"Warning: No common C-alpha atoms found for unaligned RMSD between "
            f"{reference_pdb} ({reference_chain_id}) and {align_pdb} ({align_chain_id}); returning None."
        )
        return None

    # Calculate RMSD without performing alignment, preserving exact legacy BioPython
    # per-residue float32 coordinate-difference summation and sequential accumulation order.
    diff = ref_ca[:min_length] - aln_ca[:min_length]
    sq = diff * diff
    per_res_sq = (sq[:, 0] + sq[:, 1]) + sq[:, 2]
    squared_sum = 0.0
    for val in per_res_sq:
        squared_sum += val
    rmsd = math.sqrt(squared_sum / min_length)

    return round(rmsd, 2)

def biopython_align_all_ca(reference_pdb_path: str, pdb_to_align_path: str):
    """
    Aligns the pdb_to_align_path to the reference_pdb_path using all C-alpha atoms
    and overwrites the pdb_to_align_path file with the aligned structure.

    Args:
        reference_pdb_path: Path to the reference PDB file.
        pdb_to_align_path: Path to the PDB file to be aligned. This file will be overwritten.
    """
    parser = PDBParser(QUIET=True)
    try:
        reference_structure = parser.get_structure('reference', reference_pdb_path)
        structure_to_align = parser.get_structure('to_align', pdb_to_align_path)
    except Exception as e:
        print(f"Error parsing PDB files for alignment: {e}")
        # Consider whether to raise or simply return if parsing fails
        return

    ref_atoms = []
    align_atoms = []

    # Collect CA atoms from all chains in reference structure
    for model in reference_structure:
        for chain in model:
            for residue in chain:
                if is_aa(residue, standard=True) and 'CA' in residue:
                    ref_atoms.append(residue['CA'])
    
    # Collect CA atoms from all chains in structure to align
    for model in structure_to_align:
        for chain in model:
            for residue in chain:
                if is_aa(residue, standard=True) and 'CA' in residue:
                    align_atoms.append(residue['CA'])

    if not ref_atoms or not align_atoms:
        print("Warning: No C-alpha atoms found for alignment in one or both structures. Skipping alignment.")
        return

    # Ensure an equal number of atoms are used for superimposition
    min_len = min(len(ref_atoms), len(align_atoms))
    if min_len == 0:
        print("Warning: Zero common C-alpha atoms for alignment. Skipping alignment.")
        return
        
    ref_atoms = ref_atoms[:min_len]
    align_atoms = align_atoms[:min_len]

    super_imposer = Superimposer()
    super_imposer.set_atoms(ref_atoms, align_atoms)
    
    # Apply the rotation and translation to all atoms in the structure_to_align
    super_imposer.apply(structure_to_align.get_atoms())

    # Save the aligned structure, overwriting the original file
    io = PDBIO()
    io.set_structure(structure_to_align)
    try:
        io.save(pdb_to_align_path)
        # print(f"Successfully aligned {pdb_to_align_path} to {reference_pdb_path} based on all CA atoms.")
        # Clean the PDB after alignment and invalidate cached coords
        from .generic_utils import clean_pdb # Local import to avoid circular dependency issues at module load time
        clean_pdb(pdb_to_align_path)
        invalidate_pdb_cache(pdb_to_align_path)
    except Exception as e:
        print(f"Error saving aligned PDB file {pdb_to_align_path}: {e}")


# -------------------------------
# Chain concat/de-concat helpers
# -------------------------------
def compute_target_chain_lengths(starting_pdb_path: str, chains: str):
    """
    Compute the number of standard amino acid residues in each of the original
    target chains from the starting PDB, preserving input order.

    Parameters
    ----------
    starting_pdb_path : str
        Path to the original input PDB that contains true target chains
        (e.g., "A,B" for a two-chain target).
    chains : str
        Comma-separated chain IDs string, e.g., "A,B" or "A,B,C".

    Returns
    -------
    list[int]
        List of per-chain residue counts for standard amino acids.
    """
    try:
        chain_ids = [c.strip() for c in str(chains).split(',') if c and str(c).strip()]
        if not chain_ids:
            return []

        parsed = get_parsed_pdb(starting_pdb_path)

        lengths = []
        for cid in chain_ids:
            chain_data = parsed.chains.get(cid)
            if chain_data is None:
                lengths.append(0)
                continue
            lengths.append(int(len(chain_data.std_resseqs)))
        return lengths
    except Exception:
        return []


def compute_target_segment_lengths(starting_pdb_path: str, chains: str):
    """
    Compute continuous segment lengths for each requested chain by splitting on
    residue number gaps (resseq jumps > 1). Returns a flattened list of segment
    lengths in the order of chains provided, with segments ordered as they
    appear along each chain.

    Parameters
    ----------
    starting_pdb_path : str
        Path to the original input PDB that contains true target chains
    chains : str
        Comma-separated chain IDs string, e.g., "A,B" or "A,B,C".

    Returns
    -------
    list[int]
        Flattened list of segment lengths across all requested chains.
    """
    try:
        chain_ids = [c.strip() for c in str(chains).split(',') if c and str(c).strip()]
        if not chain_ids:
            return []

        parsed = get_parsed_pdb(starting_pdb_path)

        all_segment_lengths = []
        for cid in chain_ids:
            chain_data = parsed.chains.get(cid)
            if chain_data is None:
                continue
            seg_len = 0
            last_resseq = None
            for resseq in chain_data.std_resseqs:
                if last_resseq is None:
                    seg_len = 1
                else:
                    # Start a new segment if there is a numbering gap
                    if isinstance(resseq, int) and isinstance(last_resseq, int) and (resseq - last_resseq) > 1:
                        if seg_len > 0:
                            all_segment_lengths.append(int(seg_len))
                        seg_len = 1
                    else:
                        seg_len += 1
                last_resseq = resseq
            if seg_len > 0:
                all_segment_lengths.append(int(seg_len))

        return all_segment_lengths
    except Exception:
        return []


def split_chain_into_subchains(pdb_in_path: str,
                               source_chain_id: str,
                               subchain_lengths,
                               new_chain_ids,
                               output_path: str = None):
    """
    Reassign chain IDs within a single source chain into multiple subchains
    according to provided subchain lengths, writing a new PDB.

    Counting is performed over unique residue identifiers as they appear in
    the file (resseq, icode) for ATOM records belonging to source_chain_id.

    Parameters
    ----------
    pdb_in_path : str
        Input PDB path containing the concatenated target as source_chain_id.
    source_chain_id : str
        Chain ID to split (e.g., 'A').
    subchain_lengths : iterable[int]
        Residue counts per subchain in order, e.g., [l1, l2, l3].
    new_chain_ids : iterable[str]
        New chain IDs of equal length to subchain_lengths, e.g., ['C','D','E'].
    output_path : str, optional
        If provided, write to this path; otherwise, overwrite input in-place.
    """
    try:
        lengths = [int(x) for x in subchain_lengths if int(x) > 0]
        chain_names = [str(x) for x in new_chain_ids]
        if not lengths or len(lengths) != len(chain_names):
            vprint(f"[BioPDB] split_chain_into_subchains: invalid lengths/ids (len(lengths)={len(lengths)}, len(ids)={len(chain_names)})")
            return

        with open(pdb_in_path, 'r') as fin:
            lines = fin.readlines()

        out_lines = []
        residue_counter = 0
        current_res_id = None  # (resseq, icode)
        # Precompute cumulative boundaries
        cum_bounds = []
        running = 0
        for l in lengths:
            running += l
            cum_bounds.append(running)

        def subchain_index_for(count):
            for idx, bound in enumerate(cum_bounds):
                if count <= bound:
                    return idx
            return len(cum_bounds) - 1

        for ln in lines:
            if ln.startswith(('ATOM', 'HETATM')) and len(ln) >= 26:
                ch = ln[21:22]
                if ch == source_chain_id:
                    # Parse residue id
                    try:
                        resseq = int(ln[22:26])
                    except Exception:
                        resseq = None
                    icode = ln[26:27]
                    resid = (resseq, icode)
                    if resid != current_res_id:
                        residue_counter += 1
                        current_res_id = resid
                    idx = subchain_index_for(residue_counter)
                    new_ch = chain_names[idx] if 0 <= idx < len(chain_names) else chain_names[-1]
                    ln = ln[:21] + new_ch[:1] + ln[22:]
            out_lines.append(ln)

        out_path = output_path if output_path else pdb_in_path
        tmp_path = None
        try:
            with tempfile.NamedTemporaryFile(
                mode='w', dir=os.path.dirname(os.path.abspath(out_path)) or '.',
                prefix='.split_subchains.', suffix='.pdb.tmp', delete=False
            ) as fout:
                tmp_path = fout.name
                fout.writelines(out_lines)
                fout.flush()
                os.fsync(fout.fileno())
            os.replace(tmp_path, out_path)
            tmp_path = None
            invalidate_pdb_cache(out_path)
        finally:
            if tmp_path is not None and os.path.exists(tmp_path):
                try:
                    os.remove(tmp_path)
                except OSError:
                    pass
    except Exception as e:
        vprint(f"[BioPDB] split_chain_into_subchains failed: {e}")
        raise


def _count_chain_residues(pdb_path: str, chain_ids):
    """Return ``{chain_id: residue_count}`` for requested chains in ``pdb_path``."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("chk", pdb_path)
    model = next(structure.get_models(), None)
    if model is None:
        return {}
    counts = {}
    for cid in chain_ids:
        if cid in model:
            counts[cid] = sum(
                1 for res in model[cid] if res.id[0] == " " or Polypeptide.is_aa(res, standard=False)
            )
    return counts


def prepare_deconcatenated_pdb(
    pdb_file_path,
    starting_pdb=None,
    target_chains=None,
    source_chain_id="A",
):
    """De-concatenate ColabDesign chain A into biological/segment chains if multi-segment.

    Reads BINDCRAFT_STARTING_PDB and BINDCRAFT_TARGET_CHAINS from os.environ when
    starting_pdb / target_chains are omitted. Validates that all split chains are
    present/non-empty and total split residues match source chain A, cleaning up
    the temp file on any error.

    Returns (tmp_pdb_path, new_chain_ids, segment_lengths) or (None, None, None)
    when de-concatenation is not applicable (<2 positive segments).
    """
    start_path = (
        str(starting_pdb).strip()
        if starting_pdb is not None
        else os.environ.get("BINDCRAFT_STARTING_PDB", "").strip()
    )
    if target_chains is None:
        chains_spec = os.environ.get("BINDCRAFT_TARGET_CHAINS", "").strip()
    elif isinstance(target_chains, str):
        chains_spec = target_chains.strip()
    else:
        chains_spec = ",".join(str(c).strip() for c in target_chains if str(c).strip())
    if not (start_path and os.path.isfile(start_path) and chains_spec):
        return None, None, None

    raw_lengths = compute_target_segment_lengths(start_path, chains_spec)
    lengths = [int(length) for length in (raw_lengths or []) if int(length) > 0]
    if len(lengths) < 2:
        return None, None, None

    pool = [c for c in string.ascii_uppercase if c not in ("A", "B", source_chain_id)]
    pool += list("0123456789")
    pool += list(string.ascii_lowercase)
    if len(pool) < len(lengths):
        raise RuntimeError(f"Insufficient temporary chain IDs for {len(lengths)} target segments")
    new_chain_ids = pool[: len(lengths)]

    # split_chain_into_subchains writes atomically via sibling temp + os.replace;
    # avoid allocating an unused empty NamedTemporaryFile only to overwrite it.
    tmp_pdb_path = os.path.join(
        tempfile.gettempdir(), f"bindcraft_deconcat_{os.getpid()}_{uuid.uuid4().hex}.pdb"
    )
    try:
        split_chain_into_subchains(
            pdb_file_path,
            source_chain_id=source_chain_id,
            subchain_lengths=lengths,
            new_chain_ids=new_chain_ids,
            output_path=tmp_pdb_path,
        )
        if not os.path.isfile(tmp_pdb_path) or os.path.getsize(tmp_pdb_path) == 0:
            raise RuntimeError("split_chain_into_subchains produced an empty PDB")

        src_counts = _count_chain_residues(pdb_file_path, [source_chain_id])
        split_counts = _count_chain_residues(tmp_pdb_path, new_chain_ids)
        src_nres = src_counts.get(source_chain_id, 0)
        if (
            src_nres <= 0
            or any(split_counts.get(cid, 0) <= 0 for cid in new_chain_ids)
            or sum(split_counts.get(cid, 0) for cid in new_chain_ids) != src_nres
        ):
            raise RuntimeError(
                f"De-concatenation validation failed: source {source_chain_id}={src_nres} residues "
                f"vs split chains {split_counts}"
            )
        return tmp_pdb_path, new_chain_ids, lengths
    except Exception:
        if os.path.isfile(tmp_pdb_path):
            try:
                os.remove(tmp_pdb_path)
            except OSError:
                pass
        raise


def _pdb_chain_and_residue_summary(pdb_path: str):
    """Return ``(chain_ids_set, unique_residue_count)`` from ATOM/HETATM records."""
    chains = set()
    residues = set()
    with open(pdb_path, 'r') as fh:
        for ln in fh:
            if ln.startswith(('ATOM', 'HETATM')) and len(ln) >= 27:
                ch = ln[21:22]
                chains.add(ch)
                residues.add((ch, ln[22:26], ln[26:27]))
    return chains, len(residues)


def merge_chains_into_single(pdb_in_path: str,
                             source_chain_ids,
                             dest_chain_id: str = 'A',
                             output_path: str = None):
    """
    Reassign a set of chain IDs back into a single destination chain ID,
    writing the result atomically to output_path or overwriting in-place.
    Propagates write/validation errors and verifies output existence,
    non-empty size, expected chain IDs, and residue count.

    Parameters
    ----------
    pdb_in_path : str
        Input PDB path.
    source_chain_ids : iterable[str]
        Chain IDs to merge (e.g., ['C','D','E']).
    dest_chain_id : str
        Destination chain ID (e.g., 'A').
    output_path : str, optional
        If provided, write to this path; otherwise overwrite input.
    """
    src_set = set(str(x) for x in source_chain_ids if str(x))
    if not src_set:
        return
    dest = str(dest_chain_id)[:1]
    if not dest:
        raise ValueError("dest_chain_id must be a non-empty chain identifier")

    with open(pdb_in_path, 'r') as fin:
        lines = fin.readlines()

    out_lines = []
    expected_chains = set()
    expected_residues = set()
    remapped_any = False
    for ln in lines:
        if ln.startswith(('ATOM', 'HETATM')) and len(ln) >= 22:
            ch = ln[21:22]
            if ch in src_set:
                ln = ln[:21] + dest + ln[22:]
                ch = dest
                remapped_any = True
            expected_chains.add(ch)
            if len(ln) >= 27:
                expected_residues.add((ch, ln[22:26], ln[26:27]))
        out_lines.append(ln)

    out_path = output_path if output_path else pdb_in_path
    out_dir = os.path.dirname(os.path.abspath(out_path)) or '.'
    tmp_path = None
    try:
        with tempfile.NamedTemporaryFile(
            mode='w', dir=out_dir, prefix='.merge_chains.', suffix='.pdb.tmp', delete=False
        ) as fout:
            tmp_path = fout.name
            fout.writelines(out_lines)
            fout.flush()
            os.fsync(fout.fileno())
        os.replace(tmp_path, out_path)
        tmp_path = None
    finally:
        if tmp_path is not None and os.path.exists(tmp_path):
            try:
                os.remove(tmp_path)
            except OSError:
                pass

    if not os.path.isfile(out_path) or os.path.getsize(out_path) == 0:
        raise RuntimeError(f"merge_chains_into_single wrote missing or empty PDB: {out_path}")

    actual_chains, actual_res_count = _pdb_chain_and_residue_summary(out_path)
    stale_src_chains = (src_set - {dest}) & actual_chains
    if stale_src_chains:
        raise RuntimeError(
            f"merge_chains_into_single left unmerged source chains {sorted(stale_src_chains)} in {out_path}"
        )
    if remapped_any and dest not in actual_chains:
        raise RuntimeError(
            f"merge_chains_into_single missing destination chain {dest!r} in {out_path}"
        )
    if actual_chains != expected_chains or actual_res_count != len(expected_residues):
        raise RuntimeError(
            f"merge_chains_into_single output verification failed for {out_path}: "
            f"chains={sorted(actual_chains)} (expected {sorted(expected_chains)}), "
            f"residues={actual_res_count} (expected {len(expected_residues)})"
        )
