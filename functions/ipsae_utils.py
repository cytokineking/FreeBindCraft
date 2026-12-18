"""
ipSAE scoring utilities for BindCraft

Based on: https://www.biorxiv.org/content/10.1101/2025.02.10.637595v1
Original implementation by Roland Dunbrack, Fox Chase Cancer Center

This module provides functions to calculate ipSAE (interface predicted 
Structural Alignment Error) scores from ColabDesign PAE matrices.

MIT license: script can be modified and redistributed for non-commercial 
and commercial use, as long as this information is reproduced.
"""

import numpy as np


def ptm_func(x, d0):
    """
    Calculate the PTM-style score for PAE values.
    
    This is the core transformation used in ipSAE/ipTM calculations.
    
    Args:
        x: PAE value(s) - can be scalar or numpy array
        d0: Normalization constant based on alignment length
    
    Returns:
        PTM-style score in range [0, 1]
    """
    return 1.0 / (1.0 + (x / d0) ** 2.0)


def calc_d0(L, pair_type='protein'):
    """
    Calculate d0 based on alignment length.
    
    From Yang and Skolnick, PROTEINS: Structure, Function, and 
    Bioinformatics 57:702–710 (2004)
    
    Args:
        L: Number of residues in the alignment
        pair_type: 'protein' or 'nucleic_acid'
    
    Returns:
        d0 value (minimum 1.0 for protein, 2.0 for nucleic acid)
    """
    L = float(max(L, 27))
    min_value = 2.0 if pair_type == 'nucleic_acid' else 1.0
    d0 = 1.24 * (L - 15) ** (1.0 / 3.0) - 1.8
    return max(min_value, d0)


def calc_d0_array(L_array, pair_type='protein'):
    """
    Vectorized version of calc_d0 for numpy arrays.
    
    Args:
        L_array: Array of alignment lengths
        pair_type: 'protein' or 'nucleic_acid'
    
    Returns:
        Array of d0 values
    """
    L = np.array(L_array, dtype=float)
    L = np.maximum(27, L)
    min_value = 2.0 if pair_type == 'nucleic_acid' else 1.0
    return np.maximum(min_value, 1.24 * (L - 15) ** (1.0 / 3.0) - 1.8)


def _max_directional_ipsae(sub_pae, valid_mask):
    """Vectorized max per-residue ipSAE_d0res matching baseline float32/float64 reduction bitwise."""
    if sub_pae.shape[0] == 0 or sub_pae.shape[1] == 0:
        return 0.0
    n0res = valid_mask.sum(axis=1)
    active_n0 = n0res[n0res > 0]
    if active_n0.size == 0:
        return 0.0
    work_dtype = np.dtype(np.result_type(sub_pae.dtype, 1.0))
    if work_dtype.kind != 'f':
        work_dtype = np.dtype(np.float64)
    one = work_dtype.type(1.0)
    two = work_dtype.type(2.0)
    d0res = calc_d0_array(active_n0).astype(work_dtype)
    # Compress only valid entries in row-major order so NaN/Inf outside valid_mask are excluded
    # and per-row `.mean()` reduces the exact same contiguous 1D slice as baseline `sub_pae[i][valid]`.
    valid_pae = np.asarray(sub_pae[valid_mask], dtype=work_dtype)
    d0_flat = np.repeat(d0res, active_n0)
    ptm_flat = one / (one + (valid_pae / d0_flat) ** two)
    ends = np.cumsum(active_n0)
    starts = np.empty_like(ends)
    starts[0] = 0
    starts[1:] = ends[:-1]
    best = 0.0
    for s, e in zip(starts.tolist(), ends.tolist()):
        val = float(ptm_flat[s:e].mean())
        if val > best:
            best = val
    return best


def calculate_ipsae(pae_matrix, target_len, binder_len, pae_cutoff=10.0, *, return_raw=False):
    """
    Calculate ipSAE score from ColabDesign PAE matrix.
    
    This implements the ipSAE_d0res calculation from the Dunbrack paper,
    which uses adaptive d0 based on the number of residues with good PAE
    values for each aligned residue.
    
    Args:
        pae_matrix: numpy array of shape (L, L) containing PAE values
                   where L = target_len + binder_len
                   Target residues are indices [0:target_len]
                   Binder residues are indices [target_len:target_len+binder_len]
        target_len: number of residues in target chain
        binder_len: number of residues in binder chain  
        pae_cutoff: PAE cutoff for considering residue pairs (default 10.0 Å)
    
    Returns:
        dict with ipSAE metrics:
            - 'ipSAE': max of binder and target direction scores (primary metric)
            - 'ipSAE_binder': max per-residue score from binder → target
            - 'ipSAE_target': max per-residue score from target → binder
            - 'n0dom': number of residues with good PAE values
    """
    pae_matrix = np.asarray(pae_matrix)
    total_len = target_len + binder_len
    
    # Validate input
    if pae_matrix.ndim != 2 or pae_matrix.shape[0] != total_len or pae_matrix.shape[1] != total_len:
        raise ValueError(f"PAE matrix shape {pae_matrix.shape} does not match "
                        f"target_len ({target_len}) + binder_len ({binder_len}) = {total_len}")
    
    # Interface PAE: binder rows → target columns
    interface_pae = pae_matrix[target_len:, :target_len]
    
    # Apply PAE cutoff mask
    valid_mask = interface_pae < pae_cutoff
    
    # Count residues with good PAE values (for n0dom)
    binder_good_residues = np.any(valid_mask, axis=1).sum()
    target_good_residues = np.any(valid_mask, axis=0).sum()
    n0dom = int(binder_good_residues + target_good_residues)
    
    # Vectorized per-residue ipSAE scores (binder → target and target → binder)
    ipsae_binder_max = _max_directional_ipsae(interface_pae, valid_mask)
    
    interface_pae_rev = pae_matrix[:target_len, target_len:]
    valid_mask_rev = interface_pae_rev < pae_cutoff
    ipsae_target_max = _max_directional_ipsae(interface_pae_rev, valid_mask_rev)
    
    # Take max of both directions (as in original ipSAE paper)
    ipsae = max(ipsae_binder_max, ipsae_target_max)
    
    res = {
        'ipSAE': round(ipsae, 4),
        'ipSAE_binder': round(ipsae_binder_max, 4),
        'ipSAE_target': round(ipsae_target_max, 4),
        'n0dom': n0dom,
    }
    if return_raw:
        res['ipSAE_raw'] = float(ipsae)
    return res

