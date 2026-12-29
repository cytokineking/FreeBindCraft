# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).
#
# Upstream notices preserved per THIRD_PARTY_LICENSES.md (Sections 5 & 8):
# - Ported/transcribed from sokrypton/colabfold-cuda (Sergey Ovchinnikov,
#   "THE BEER-WARE LICENSE" Revision 42) and pairs with sokrypton/colabfold-cpp.
# - Implements the Mol-1 architecture by Molence Bio / Molence Research Team
#   (Apache-2.0; https://github.com/molence/Mol-1).

"""Fast Cloud TPU JAX + Pallas Mosaic forward pass for Mol-1 (``cf-af3 --model=mol1``).

Implements the exact Mol-1 computational graph from ``sokrypton/colabfold-cuda``:
  - Input feature embedder (atom reference + 3-block local atom encoder + target_feat)
  - Fused template embedder (2 Pairformer blocks, mean over all 4 slots)
  - MSA module (4 blocks, native per-pass MSA subsampling, OPM + pair-weighted averaging)
  - Mol-1 split trunk: 8 wide C_z=448 PairMixer blocks (no TriAttn) -> trunk_pair_in (448->320)
    -> 40 narrow C_z=320 Pairformer blocks -> trunk_pair_out (320->448), scanned across
    recycles (default 20 passes for ``--recycles=19``)
  - Distogram head (64 bins, distogramBias=True)
  - EDM Diffusion (atom encoder + 24-block token transformer + atom decoder),
    ``jax.vmap``-batched across all ``samples`` inside a 200-step ``jax.lax.scan``
  - Confidence head (4 wide C_z=448 Pairformer blocks + pre-symmetrised PDE, PAE, pLDDT)

TPU optimizations:
  - Persistent BF16 pair representation (``TRUNK_PAIR16``) with FP32 SingleTransition
    (mandatory: Mol-1 single activations reach ~3e5).
  - Direct reuse of ``functions/pallas_tpu.py`` strict-O(N^2)-HBM Pallas Mosaic Flash
    Triangle Attention for all D=32 triangle attention blocks on TPU.
  - Full ``jax.lax.scan`` across block stacks, 20 recycles, and 200 diffusion steps,
    plus ``vmap`` across diffusion samples to saturate 128x128 / 256x256 MXUs.
"""
from __future__ import annotations

import math
import os
from typing import Any

import jax
import jax.numpy as jnp
import numpy as np

from functions import pallas_tpu

_SIGMA_DATA = 16.0
_SIGMA_MIN = 0.0004
_SIGMA_MAX = 160.0
_GAMMA_0 = 0.8
_GAMMA_MIN = 1.0
_NOISE_SCALE_LAMBDA = 1.003
_STEP_SCALE = 1.5
_LN_EPS = 1e-5
_MSA_CHUNK_SIZE = 128

_EVO = "diffuser/evoformer"
_MSA = f"{_EVO}/__layer_stack_no_per_layer/msa_stack"
_PAIRMIXER = f"{_EVO}/__layer_stack_no_per_layer_1/trunk_pairmixer"
_PAIRFORMER = f"{_EVO}/__layer_stack_no_per_layer_2/trunk_pairformer"
_TEMPLATE = f"{_EVO}/template_embedding"
_TMPL_STACK = f"{_TEMPLATE}/__layer_stack_no_per_layer/tmpl_pairformer"
_CONF = "diffuser/confidence_head"
_CONF_STACK = f"{_CONF}/__layer_stack_no_per_layer/confidence_pairformer"
_HEAD = "diffuser/~/diffusion_head"
_TX_STACK = f"{_HEAD}/transformer/__layer_stack_no_per_layer/__layer_stack_no_per_layer"
_ENC_STACK = f"{_HEAD}/diffusion_atom_transformer_encoder/__layer_stack_no_per_layer"
_DEC_STACK = f"{_HEAD}/diffusion_atom_transformer_decoder/__layer_stack_no_per_layer"
_TF_ROOT = "diffuser/evoformer_conditioning"
_TF_ENC_STACK = f"{_TF_ROOT}_atom_transformer_encoder/__layer_stack_no_per_layer"


# ---------------------------------------------------------------------------
# Basic math primitives (exact FP32 norms/softmax, compute_dtype MXU matmuls)
# ---------------------------------------------------------------------------


def _layer_norm(
    x: jax.Array,
    scale: jax.Array | None = None,
    offset: jax.Array | None = None,
    *,
    eps: float = _LN_EPS,
    out_dtype: jnp.dtype | None = None,
) -> jax.Array:
    xf = x.astype(jnp.float32)
    mean = jnp.mean(xf, axis=-1, keepdims=True)
    var = jnp.mean(jnp.square(xf - mean), axis=-1, keepdims=True)
    y = (xf - mean) * jax.lax.rsqrt(var + eps)
    if scale is not None:
        y = y * scale.astype(jnp.float32)
    if offset is not None:
        y = y + offset.astype(jnp.float32)
    return y.astype(x.dtype if out_dtype is None else out_dtype)


def _dot(
    x: jax.Array,
    w: jax.Array,
    *,
    out_dtype: jnp.dtype | None = None,
    precision: jax.lax.PrecisionLike = None,
) -> jax.Array:
    dt = w.dtype
    eff_prec = jax.lax.Precision.HIGH if (precision is None and dt == jnp.float32) else precision
    pref_dt = jnp.float32 if (out_dtype == jnp.float32 or dt == jnp.float32) else dt
    res = jnp.matmul(x.astype(dt), w, preferred_element_type=pref_dt, precision=eff_prec)
    target = x.dtype if out_dtype is None else out_dtype
    return res if res.dtype == target else res.astype(target)


def _swiglu_transition(
    x: jax.Array,
    ln_scale: jax.Array,
    ln_offset: jax.Array | None,
    w1: jax.Array,
    w2: jax.Array,
    *,
    force_f32: bool = False,
) -> jax.Array:
    if force_f32:
        nrm = _layer_norm(x, ln_scale, ln_offset, out_dtype=jnp.float32)
        wide = jnp.matmul(
            nrm, w1.astype(jnp.float32), preferred_element_type=jnp.float32, precision=jax.lax.Precision.HIGH
        )
        a, b = jnp.split(wide, 2, axis=-1)
        gated = jax.nn.silu(a) * b
        return jnp.matmul(
            gated, w2.astype(jnp.float32), preferred_element_type=jnp.float32, precision=jax.lax.Precision.HIGH
        )
    dt = w1.dtype
    nrm = _layer_norm(x, ln_scale, ln_offset, out_dtype=dt)
    wide = jnp.matmul(nrm, w1, preferred_element_type=dt)
    a, b = jnp.split(wide, 2, axis=-1)
    gated = (jax.nn.silu(a.astype(jnp.float32)) * b.astype(jnp.float32)).astype(dt)
    return jnp.matmul(gated, w2, preferred_element_type=x.dtype)


# ---------------------------------------------------------------------------
# Weight tree packing (stacked arrays for jax.lax.scan)
# ---------------------------------------------------------------------------


def _pack_pair_track(raw: dict[str, jax.Array], root: str, *, has_attn: bool) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for dname in ("outgoing", "incoming"):
        p = f"{root}/triangle_multiplication_{dname}"
        proj_w = raw[f"{p}/projection/weights"]  # [B, C, 2C] (interleaved a/b)
        gate_w = raw[f"{p}/gate/weights"]        # [B, C, 2C] (interleaved a/b)
        # De-interleave & fuse into one contiguous [B, C, 4C] GEMM (eliminates stride-2 slices!)
        pg_w = jnp.concatenate(
            [proj_w[..., 0::2], proj_w[..., 1::2], gate_w[..., 0::2], gate_w[..., 1::2]],
            axis=-1,
        )
        out[f"tri_{dname}"] = {
            "ln_s": raw[f"{p}/left_norm_input/scale"],
            "ln_b": raw[f"{p}/left_norm_input/offset"],
            "pg_w": pg_w,
            "cn_s": raw[f"{p}/center_norm/scale"],
            "cn_b": raw[f"{p}/center_norm/offset"],
            "out_w": raw[f"{p}/output_projection/weights"],
            "g_w": raw[f"{p}/gating_linear/weights"],
        }
    if has_attn:
        for idx in ("1", "2"):
            p = f"{root}/pair_attention{idx}"
            q_w = raw[f"{p}/q_projection/weights"]  # [B, H, D, C]
            k_w = raw[f"{p}/k_projection/weights"]  # [B, H, D, C]
            v_w = raw[f"{p}/v_projection/weights"]  # [B, C, H, D]
            g_w = raw[f"{p}/gating_query/weights"]  # [B, H*D, C] (transposedQkg=True!)
            n_blk, n_h, d_h, c_in = q_w.shape
            # Pre-transpose Q/K/G and fuse Q/K/V/G into one [B, C, 4*H*D] MXU GEMM
            q_std = jnp.swapaxes(q_w.reshape((n_blk, n_h * d_h, c_in)), -1, -2)
            k_std = jnp.swapaxes(k_w.reshape((n_blk, n_h * d_h, c_in)), -1, -2)
            v_std = v_w.reshape((n_blk, c_in, n_h * d_h))
            g_std = jnp.swapaxes(g_w.reshape((n_blk, n_h * d_h, c_in)), -1, -2)
            qkvg_w = jnp.concatenate([q_std, k_std, v_std, g_std], axis=-1)
            out[f"attn{idx}"] = {
                "ln_s": raw[f"{p}/act_norm/scale"],
                "ln_b": raw[f"{p}/act_norm/offset"],
                "bias_w": raw[f"{p}/pair_bias_projection/weights"],  # [B, C, H]
                "qkvg_w": qkvg_w,
                "out_w": raw[f"{p}/output_projection/weights"],  # [B, H*D, C]
            }
    out["pair_tr"] = {
        "ln_s": raw[f"{root}/pair_transition/input_layer_norm/scale"],
        "ln_b": raw[f"{root}/pair_transition/input_layer_norm/offset"],
        "w1": raw[f"{root}/pair_transition/transition1/weights"],
        "w2": raw[f"{root}/pair_transition/transition2/weights"],
    }
    return out


def _pack_single_track(raw: dict[str, jax.Array], root: str) -> dict[str, Any]:
    q_w = raw[f"{root}/single_attention_q_projection/weights"]  # [B, Cs, H, D]
    n_blk, cs, n_h, d_h = q_w.shape
    return {
        "pair_ln_s": raw[f"{root}/single_pair_logits_norm/scale"],
        "pair_ln_b": raw[f"{root}/single_pair_logits_norm/offset"],
        "pair_w": raw[f"{root}/single_pair_logits_projection/weights"],  # [B, Cz, H]
        "s_ln_s": raw[f"{root}/single_attention_layer_norm/scale"],
        "s_ln_b": raw[f"{root}/single_attention_layer_norm/offset"],
        "q_w": q_w.reshape((n_blk, cs, n_h * d_h)),
        "q_b": raw[f"{root}/single_attention_q_projection/bias"].reshape((n_blk, n_h * d_h)),
        "k_w": raw[f"{root}/single_attention_k_projection/weights"].reshape((n_blk, cs, n_h * d_h)),
        "v_w": raw[f"{root}/single_attention_v_projection/weights"].reshape((n_blk, cs, n_h * d_h)),
        "g_w": raw[f"{root}/single_attention_gating_query/weights"],  # [B, Cs, H*D]
        "out_w": raw[f"{root}/single_attention_transition2/weights"],  # [B, H*D, Cs]
        "tr_ln_s": raw[f"{root}/single_transition/input_layer_norm/scale"],
        "tr_ln_b": raw[f"{root}/single_transition/input_layer_norm/offset"],
        "tr_w1": raw[f"{root}/single_transition/transition1/weights"],
        "tr_w2": raw[f"{root}/single_transition/transition2/weights"],
    }


def _pack_atom_blocks(raw: dict[str, jax.Array], stack_root: str, leaf_prefix: str) -> dict[str, Any]:
    # Per-block pair LN scale folded into pair logits projection: [3, 16, 4]
    p_scale = raw[f"{stack_root}/pair_input_layer_norm/scale"].astype(jnp.float32)  # [3, 16]
    p_proj = raw[f"{stack_root}/pair_logits_projection/weights"].astype(jnp.float32)  # [3, 16, 4]
    folded_pair_w = (p_scale[:, :, None] * p_proj).astype(raw[f"{stack_root}/pair_logits_projection/weights"].dtype)

    lp = f"{stack_root}/{leaf_prefix}"
    q_w = raw[f"{lp}q_projection/weights"]  # [3, 128, 4, 32]
    n_blk, c_in, n_h, d_h = q_w.shape
    return {
        "folded_pair_w": folded_pair_w,  # [3, 16, 4]
        "q_cn_s": raw[f"{lp}qsingle_cond_layer_norm/scale"],
        "q_sc_w": raw[f"{lp}qsingle_cond_scale/weights"],
        "q_sc_b": raw[f"{lp}qsingle_cond_scale/bias"],
        "q_sh_w": raw[f"{lp}qsingle_cond_bias/weights"],
        "k_cn_s": raw[f"{lp}ksingle_cond_layer_norm/scale"],
        "k_sc_w": raw[f"{lp}ksingle_cond_scale/weights"],
        "k_sc_b": raw[f"{lp}ksingle_cond_scale/bias"],
        "k_sh_w": raw[f"{lp}ksingle_cond_bias/weights"],
        "q_w": q_w.reshape((n_blk, c_in, n_h * d_h)),
        "q_b": raw[f"{lp}q_projection/bias"].reshape((n_blk, n_h * d_h)),
        "k_w": raw[f"{lp}k_projection/weights"].reshape((n_blk, c_in, n_h * d_h)),
        "v_w": raw[f"{lp}v_projection/weights"].reshape((n_blk, c_in, n_h * d_h)),
        "g_w": raw[f"{lp}gating_query/weights"],
        "o_w": raw[f"{lp}transition2/weights"],
        "zg_w": raw[f"{lp}adaptive_zero_cond/weights"],
        "zg_b": raw[f"{lp}adaptive_zero_cond/bias"],
        "f_cn_s": raw[f"{lp}ffw_single_cond_layer_norm/scale"],
        "f_sc_w": raw[f"{lp}ffw_single_cond_scale/weights"],
        "f_sc_b": raw[f"{lp}ffw_single_cond_scale/bias"],
        "f_sh_w": raw[f"{lp}ffw_single_cond_bias/weights"],
        "f_w1": raw[f"{lp}ffw_transition1/weights"],
        "f_w2": raw[f"{lp}ffw_transition2/weights"],
        "tg_w": raw[f"{lp}ffw_adaptive_zero_cond/weights"],
        "tg_b": raw[f"{lp}ffw_adaptive_zero_cond/bias"],
    }


def pack_mol1_params(raw: dict[str, jax.Array]) -> dict[str, Any]:
    """Reorganize flat ``mol1.int8.bin.zst`` tensors into scan-ready PyTree structure."""

    def _opt(k: str) -> jax.Array | None:
        return raw.get(k)

    # Token transformer: flatten [6, 4, ...] -> [24, ...] for clean 24-step jax.lax.scan
    tx_p_scale = raw[f"{_TX_STACK}/pair_input_layer_norm/scale"].astype(jnp.float32)  # [6, 4, 448]
    tx_p_proj = raw[f"{_TX_STACK}/pair_logits_projection/weights"].astype(jnp.float32)  # [6, 4, 448, 16]
    tx_dt = raw[f"{_TX_STACK}/pair_logits_projection/weights"].dtype
    tx_folded_pair_w = (tx_p_scale[:, :, :, None] * tx_p_proj).reshape((24, tx_p_proj.shape[2], tx_p_proj.shape[3])).astype(tx_dt)

    def _tx(leaf: str) -> jax.Array:
        arr = raw[f"{_TX_STACK}/transformer{leaf}"]
        return arr.reshape((24,) + arr.shape[2:])

    q_tx = _tx("q_projection/weights")  # [24, 768, 16, 48]
    c_tx, nh_tx, dh_tx = int(q_tx.shape[1]), int(q_tx.shape[2]), int(q_tx.shape[3])

    msa_track = _pack_pair_track(raw, _MSA, has_attn=True)
    msa_track.update({
        "opm_ln_s": raw[f"{_MSA}/outer_product_mean/layer_norm_input/scale"],
        "opm_ln_b": raw[f"{_MSA}/outer_product_mean/layer_norm_input/offset"],
        "opm_lw": raw[f"{_MSA}/outer_product_mean/left_projection/weights"],
        "opm_rw": raw[f"{_MSA}/outer_product_mean/right_projection/weights"],
        "opm_ow": raw[f"{_MSA}/outer_product_mean/output_w"],
        "opm_ob": raw[f"{_MSA}/outer_product_mean/output_b"],
        "ma_s": raw[f"{_MSA}/msa_attention1/act_norm/scale"],
        "ma_b": raw[f"{_MSA}/msa_attention1/act_norm/offset"],
        "mp_s": raw[f"{_MSA}/msa_attention1/pair_norm/scale"],
        "mp_b": raw[f"{_MSA}/msa_attention1/pair_norm/offset"],
        "mp_w": raw[f"{_MSA}/msa_attention1/pair_logits/weights"],
        "mv_w": raw[f"{_MSA}/msa_attention1/v_projection/weights"],
        "mg_w": raw[f"{_MSA}/msa_attention1/gating_query/weights"],
        "mo_w": raw[f"{_MSA}/msa_attention1/output_projection/weights"],
        "mt_s": raw[f"{_MSA}/msa_transition/input_layer_norm/scale"],
        "mt_b": raw[f"{_MSA}/msa_transition/input_layer_norm/offset"],
        "mt_w1": raw[f"{_MSA}/msa_transition/transition1/weights"],
        "mt_w2": raw[f"{_MSA}/msa_transition/transition2/weights"],
    })

    pairmixer = _pack_pair_track(raw, _PAIRMIXER, has_attn=False)
    pairmixer["single"] = _pack_single_track(raw, _PAIRMIXER)

    pairformer = _pack_pair_track(raw, _PAIRFORMER, has_attn=True)
    pairformer["single"] = _pack_single_track(raw, _PAIRFORMER)

    conf_pf = _pack_pair_track(raw, _CONF_STACK, has_attn=True)
    conf_pf["single"] = _pack_single_track(raw, _CONF_STACK)

    def _opt_first(*keys: str):
        for k in keys:
            if k in raw:
                return raw[k]
        return None

    return {
        "target_feat": {
            "ref_pos": raw[f"{_TF_ROOT}_embed_ref_pos/weights"],
            "ref_mask": raw[f"{_TF_ROOT}_embed_ref_mask/weights"],
            "ref_elem": raw[f"{_TF_ROOT}_embed_ref_element/weights"],
            "ref_charge": raw[f"{_TF_ROOT}_embed_ref_charge/weights"],
            "ref_aname": raw[f"{_TF_ROOT}_embed_ref_atom_name/weights"],
            "ref_bias": _opt_first(f"{_TF_ROOT}_embed_atom_features_bias", f"{_TF_ROOT}_conformer_embedding_bias"),
            "s2p_row": raw[f"{_TF_ROOT}_single_to_pair_cond_row_1/weights"],
            "s2p_col": raw[f"{_TF_ROOT}_single_to_pair_cond_col_1/weights"],
            "p_off": raw[f"{_TF_ROOT}_embed_pair_offsets_1/weights"],
            "p_dist": raw[f"{_TF_ROOT}_embed_pair_distances_1/weights"],
            "p_val": raw[f"{_TF_ROOT}_embed_pair_offsets_valid/weights"],
            "mlp1": raw[f"{_TF_ROOT}_pair_mlp_1/weights"],
            "mlp2": raw[f"{_TF_ROOT}_pair_mlp_2/weights"],
            "mlp3": raw[f"{_TF_ROOT}_pair_mlp_3/weights"],
            "aggr": raw[f"{_TF_ROOT}_project_atom_features_for_aggr/weights"],
            "blocks": _pack_atom_blocks(raw, _TF_ENC_STACK, "evoformer_conditioning_atom_transformer_encoder"),
        },
        "embedder": {
            "left_single": raw[f"{_EVO}/left_single/weights"],
            "right_single": raw[f"{_EVO}/right_single/weights"],
            "prev_z_s": raw[f"{_EVO}/prev_embedding_layer_norm/scale"],
            "prev_z_b": raw[f"{_EVO}/prev_embedding_layer_norm/offset"],
            "prev_z_w": raw[f"{_EVO}/prev_embedding/weights"],
            "relpos_w": raw[f"{_EVO}/~_relative_encoding/position_activations/weights"],
            "bond_w": _opt(f"{_EVO}/bond_embedding/weights"),
            "msa_w": raw[f"{_EVO}/msa_activations/weights"],
            "extra_msa_tf": raw[f"{_EVO}/extra_msa_target_feat/weights"],
            "single_w": raw[f"{_EVO}/single_activations/weights"],
            "prev_s_s": raw[f"{_EVO}/prev_single_embedding_layer_norm/scale"],
            "prev_s_b": raw[f"{_EVO}/prev_single_embedding_layer_norm/offset"],
            "prev_s_w": raw[f"{_EVO}/prev_single_embedding/weights"],
        },
        "template": {
            "z_ln_s": raw[f"{_TEMPLATE}/z_norm/scale"],
            "z_ln_b": raw[f"{_TEMPLATE}/z_norm/offset"],
            "z_proj": raw[f"{_TEMPLATE}/z_proj/weights"],
            "a_proj": raw[f"{_TEMPLATE}/a_proj/weights"],
            "v_ln_s": raw[f"{_TEMPLATE}/v_norm/scale"],
            "v_ln_b": raw[f"{_TEMPLATE}/v_norm/offset"],
            "u_proj": raw[f"{_TEMPLATE}/u_proj/weights"],
            "blocks": _pack_pair_track(raw, _TMPL_STACK, has_attn=True),
        },
        "msa": msa_track,
        "pairmixer": pairmixer,
        "trunk_pair_in": raw[f"{_EVO}/trunk_pair_in/weights"],
        "trunk_pair_out": raw[f"{_EVO}/trunk_pair_out/weights"],
        "pairformer": pairformer,
        "distogram": {
            "w": raw["diffuser/distogram_head/half_logits/weights"],
            "b": raw["diffuser/distogram_head/half_logits/bias"],
        },
        "diffusion": {
            "relpe_w": raw[f"{_HEAD}/relpe_projection/weights"],
            "p_init_s": raw[f"{_HEAD}/pair_cond_initial_norm/scale"],
            "p_init_b": _opt(f"{_HEAD}/pair_cond_initial_norm/offset"),
            "p_init_w": raw[f"{_HEAD}/pair_cond_initial_projection/weights"],
            "p_tr0_s": raw[f"{_HEAD}/pair_transition_0ffw_layer_norm/scale"],
            "p_tr0_b": raw[f"{_HEAD}/pair_transition_0ffw_layer_norm/offset"],
            "p_tr0_w1": raw[f"{_HEAD}/pair_transition_0ffw_transition1/weights"],
            "p_tr0_w2": raw[f"{_HEAD}/pair_transition_0ffw_transition2/weights"],
            "p_tr1_s": raw[f"{_HEAD}/pair_transition_1ffw_layer_norm/scale"],
            "p_tr1_b": raw[f"{_HEAD}/pair_transition_1ffw_layer_norm/offset"],
            "p_tr1_w1": raw[f"{_HEAD}/pair_transition_1ffw_transition1/weights"],
            "p_tr1_w2": raw[f"{_HEAD}/pair_transition_1ffw_transition2/weights"],
            "s_init_s": raw[f"{_HEAD}/single_cond_initial_norm/scale"],
            "s_init_b": _opt(f"{_HEAD}/single_cond_initial_norm/offset"),
            "s_init_w": raw[f"{_HEAD}/single_cond_initial_projection/weights"],
            "s_init_bias": _opt(f"{_HEAD}/single_cond_initial_projection/bias"),
            "fourier_w": raw[f"{_HEAD}/fourier_embedding_weight"],
            "fourier_b": raw[f"{_HEAD}/fourier_embedding_bias"],
            "n_init_s": raw[f"{_HEAD}/noise_embedding_initial_norm/scale"],
            "n_init_b": _opt(f"{_HEAD}/noise_embedding_initial_norm/offset"),
            "n_init_w": raw[f"{_HEAD}/noise_embedding_initial_projection/weights"],
            "s_tr0_s": raw[f"{_HEAD}/single_transition_0ffw_layer_norm/scale"],
            "s_tr0_b": raw[f"{_HEAD}/single_transition_0ffw_layer_norm/offset"],
            "s_tr0_w1": raw[f"{_HEAD}/single_transition_0ffw_transition1/weights"],
            "s_tr0_w2": raw[f"{_HEAD}/single_transition_0ffw_transition2/weights"],
            "s_tr1_s": raw[f"{_HEAD}/single_transition_1ffw_layer_norm/scale"],
            "s_tr1_b": raw[f"{_HEAD}/single_transition_1ffw_layer_norm/offset"],
            "s_tr1_w1": raw[f"{_HEAD}/single_transition_1ffw_transition1/weights"],
            "s_tr1_w2": raw[f"{_HEAD}/single_transition_1ffw_transition2/weights"],
            "s_emb_s": raw[f"{_HEAD}/single_cond_embedding_norm/scale"],
            "s_emb_b": _opt(f"{_HEAD}/single_cond_embedding_norm/offset"),
            "s_emb_w": raw[f"{_HEAD}/single_cond_embedding_projection/weights"],
            "out_ln_s": raw[f"{_HEAD}/output_norm/scale"],
            "out_ln_b": _opt(f"{_HEAD}/output_norm/offset"),
            "atom_ref": {
                "ref_pos": raw[f"{_HEAD}/diffusion_embed_ref_pos/weights"],
                "ref_mask": raw[f"{_HEAD}/diffusion_embed_ref_mask/weights"],
                "ref_elem": raw[f"{_HEAD}/diffusion_embed_ref_element/weights"],
                "ref_charge": raw[f"{_HEAD}/diffusion_embed_ref_charge/weights"],
                "ref_aname": raw[f"{_HEAD}/diffusion_embed_ref_atom_name/weights"],
                "ref_bias": _opt_first(
                    f"{_HEAD}/diffusion_embed_atom_features_bias",
                    f"{_HEAD}/diffusion_conformer_embedding_bias",
                ),
            },
            "enc": {
                "s2p_row": raw[f"{_HEAD}/diffusion_single_to_pair_cond_row_1/weights"],
                "s2p_col": raw[f"{_HEAD}/diffusion_single_to_pair_cond_col_1/weights"],
                "p_off": raw[f"{_HEAD}/diffusion_embed_pair_offsets_1/weights"],
                "p_dist": raw[f"{_HEAD}/diffusion_embed_pair_distances_1/weights"],
                "p_val": raw[f"{_HEAD}/diffusion_embed_pair_offsets_valid/weights"],
                "mlp1": raw[f"{_HEAD}/diffusion_pair_mlp_1/weights"],
                "mlp2": raw[f"{_HEAD}/diffusion_pair_mlp_2/weights"],
                "mlp3": raw[f"{_HEAD}/diffusion_pair_mlp_3/weights"],
                "ts_ln_s": raw[f"{_HEAD}/diffusion_lnorm_trunk_single_cond/scale"],
                "ts_ln_b": _opt(f"{_HEAD}/diffusion_lnorm_trunk_single_cond/offset"),
                "ts_w": raw[f"{_HEAD}/diffusion_embed_trunk_single_cond/weights"],
                "tp_ln_s": raw[f"{_HEAD}/diffusion_lnorm_trunk_pair_cond/scale"],
                "tp_ln_b": _opt(f"{_HEAD}/diffusion_lnorm_trunk_pair_cond/offset"),
                "tp_w": raw[f"{_HEAD}/diffusion_embed_trunk_pair_cond/weights"],
                "pos_w": raw[f"{_HEAD}/diffusion_atom_positions_to_features/weights"],
                "aggr": raw[f"{_HEAD}/diffusion_project_atom_features_for_aggr/weights"],
                "blocks": _pack_atom_blocks(raw, _ENC_STACK, "diffusion_atom_transformer_encoder"),
            },
            "tx": {
                "folded_pair_w": tx_folded_pair_w,  # [24, 448, 16]
                "cn_s": _tx("single_cond_layer_norm/scale"),
                "sc_w": _tx("single_cond_scale/weights"),
                "sc_b": _tx("single_cond_scale/bias"),
                "sh_w": _tx("single_cond_bias/weights"),
                "q_w": q_tx.reshape((24, c_tx, nh_tx * dh_tx)),
                "q_b": _tx("q_projection/bias").reshape((24, nh_tx * dh_tx)),
                "k_w": _tx("k_projection/weights").reshape((24, c_tx, nh_tx * dh_tx)),
                "v_w": _tx("v_projection/weights").reshape((24, c_tx, nh_tx * dh_tx)),
                "g_w": _tx("gating_query/weights"),
                "o_w": _tx("transition2/weights"),
                "zg_w": _tx("adaptive_zero_cond/weights"),
                "zg_b": _tx("adaptive_zero_cond/bias"),
                "f_cn_s": _tx("ffw_single_cond_layer_norm/scale"),
                "f_sc_w": _tx("ffw_single_cond_scale/weights"),
                "f_sc_b": _tx("ffw_single_cond_scale/bias"),
                "f_sh_w": _tx("ffw_single_cond_bias/weights"),
                "f_w1": _tx("ffw_transition1/weights"),
                "f_w2": _tx("ffw_transition2/weights"),
                "tg_w": _tx("ffw_adaptive_zero_cond/weights"),
                "tg_b": _tx("ffw_adaptive_zero_cond/bias"),
            },
            "dec": {
                "bcast": raw[f"{_HEAD}/diffusion_project_token_features_for_broadcast/weights"],
                "out_ln_s": raw[f"{_HEAD}/diffusion_atom_features_layer_norm/scale"],
                "out_ln_b": _opt(f"{_HEAD}/diffusion_atom_features_layer_norm/offset"),
                "pos_w": raw[f"{_HEAD}/diffusion_atom_features_to_position_update/weights"],
                "blocks": _pack_atom_blocks(raw, _DEC_STACK, "diffusion_atom_transformer_decoder"),
            },
        },
        "confidence": {
            "left_tf": raw[f"{_CONF}/~_embed_features/left_target_feat_project/weights"],
            "right_tf": raw[f"{_CONF}/~_embed_features/right_target_feat_project/weights"],
            "dgram_w": raw[f"{_CONF}/~_embed_features/distogram_feat_project/weights"],
            "dist_w": _opt(f"{_CONF}/~_embed_features/distance_feat_project/weights"),
            "in_s_s": _opt(f"{_CONF}/input_single_norm/scale"),
            "in_s_b": _opt(f"{_CONF}/input_single_norm/offset"),
            "blocks": conf_pf,
            "pae_ln_s": _opt(f"{_CONF}/pae_logits_ln/scale"),
            "pae_ln_b": _opt(f"{_CONF}/pae_logits_ln/offset"),
            "pae_w": raw[f"{_CONF}/pae_logits/weights"],
            "plddt_ln_s": _opt(f"{_CONF}/plddt_logits_ln/scale"),
            "plddt_ln_b": _opt(f"{_CONF}/plddt_logits_ln/offset"),
            "plddt_w": raw[f"{_CONF}/plddt_logits/weights"],
        },
    }


# ---------------------------------------------------------------------------
# Feature unpacking & MSA host subsampling
# ---------------------------------------------------------------------------


def _msa_mix32(x: int) -> int:
    x &= 0xFFFFFFFF
    x ^= x >> 16
    x = (x * 0x7FEB352D) & 0xFFFFFFFF
    x ^= x >> 15
    x = (x * 0x846CA68B) & 0xFFFFFFFF
    x ^= x >> 16
    return x


def _effective_msa_cutoff(pool_size: int, num_msa_cap: int) -> int:
    """Resolve effective Mol-1 ``msaNativeRows`` draw cutoff matching ``af3/src/trunk.cuh``.

    Upstream Mol-1 (``trunk.dialect.msaNativeSample``) samples from the full MSA pool when
    ``batch.numMsa >= 1024`` (the default) and honors explicit ``--max-msa < 1024`` caps.
    An optional ``FREEBINDCRAFT_MOL1_TPU_MAX_MSA`` env override can additionally cap TPU MSA depth.
    """
    if pool_size <= 1:
        return 1
    cutoff = pool_size if num_msa_cap >= 1024 else min(pool_size, max(1, int(num_msa_cap)))
    env_raw = str(os.environ.get("FREEBINDCRAFT_MOL1_TPU_MAX_MSA") or "").strip()
    if env_raw:
        try:
            env_cap = int(env_raw)
        except ValueError:
            env_cap = 0
        if env_cap > 0:
            cutoff = min(cutoff, env_cap)
    return max(1, int(cutoff))


def _bucket_msa_depth(depth: int) -> int:
    """Round MSA depth up to a fixed XLA-cache-friendly static bucket.

    Buckets: ``1`` (target-only / ``--no-msa``), ``64`` (shallow), ``128 / 256 / 512 / 1024``
    (exact multiples of ``_MSA_CHUNK_SIZE = 128``), then multiples of ``512`` above ``1024``.
    """
    d = max(1, int(depth))
    for b in (1, 64, 128, 256, 512, 1024):
        if d <= b:
            return b
    return ((d + 511) // 512) * 512


def sample_mol1_msa_rows(seed: int, pass_idx: int, pool_size: int, num_msa_cap: int) -> np.ndarray:
    """Exact Mol-1 ``msaNativeRows`` subsampling matching ``cpp/featurise/msa_draw.h``."""
    if pool_size <= 1:
        return np.zeros((1,), dtype=np.int32)
    cutoff = _effective_msa_cutoff(pool_size, num_msa_cap)
    seed_u64 = int(seed) & 0xFFFFFFFFFFFFFFFF
    seed_key = _msa_mix32((seed_u64 & 0xFFFFFFFF) ^ _msa_mix32((seed_u64 >> 32) & 0xFFFFFFFF))
    state = _msa_mix32((seed_key + ((pass_idx + 1) * 0x9E3779B9) + 0x632BE5AB) & 0xFFFFFFFF)

    def _nxt() -> int:
        nonlocal state
        state = (state + 0x9E3779B9) & 0xFFFFFFFF
        return _msa_mix32(state)

    count = min(cutoff, 1 + ((_nxt() * pool_size) >> 32))
    rows = list(range(pool_size))
    for at in range(count):
        j = at + ((_nxt() * (pool_size - at)) >> 32)
        rows[at], rows[j] = rows[j], rows[at]
    chosen = rows[:count]
    chosen.sort()
    return np.asarray(chosen, dtype=np.int32)


def prepare_mol1_inputs(
    meta: dict[str, float],
    tensors: dict[str, np.ndarray],
    *,
    seed: int = 101,
    n_passes: int = 20,
) -> dict[str, jax.Array]:
    """Unpack ``af3-featurise`` tensors into dense JAX arrays for Mol-1 trunk + diffusion."""
    t_len = int(meta["batch.tokens"])
    d_len = int(meta["batch.dense"])  # 24
    s_len = int(meta["batch.subsets"])
    pool_rows = int(meta["batch.sequences"])
    num_msa_cap = int(meta.get("batch.numMsa", 1024))

    # Reconstruct dense fused template features [n_tmpl_passes, T, T, 108] + repeat weights
    n_tmpl_passes = int(meta.get("template.passes", 0))
    feat_w = int(meta.get("template.featureWidth", 108))
    tmpl_feats = np.zeros((max(1, n_tmpl_passes), t_len, t_len, feat_w), dtype=np.float32)
    tmpl_repeats = np.zeros((max(1, n_tmpl_passes),), dtype=np.float32)
    for k in range(n_tmpl_passes):
        rep = float(meta.get(f"template.{k}.repeat", 0.0))
        tmpl_repeats[k] = rep
        fk = int(meta.get(f"template.{k}.featuresK", 0))
        if rep > 0.0 and fk > 0:
            idxs = tensors[f"template.{k}.featuresIdx"].reshape((t_len * t_len, fk))
            vals = tensors[f"template.{k}.featuresVal"].reshape((t_len * t_len, fk))
            flat_dst = tmpl_feats[k].reshape((t_len * t_len, feat_w))
            for m in range(fk):
                col = idxs[:, m]
                live = col >= 0
                if np.any(live):
                    flat_dst[np.nonzero(live)[0], col[live]] = vals[live, m]

    # Pre-sample MSA rows for all trunk passes and pad to a deterministic static XLA bucket.
    # For multi-recycle runs (n_passes >= 4), bucket from the effective draw cutoff rather than
    # the random pass-to-pass max so all seeds/designs sharing a target MSA reuse one compiled XLA
    # executable (empty trailing chunks carry msa_mask=False and are skipped at zero compute cost).
    # Compact uint8/uint8/bool storage cuts 20-pass host/HBM input footprint by 4x losslessly.
    msa_packed_pool = tensors["batch.msaPacked"].reshape((pool_rows, t_len))
    pass_rows = [sample_mol1_msa_rows(seed, p, pool_rows, num_msa_cap) for p in range(n_passes)]
    raw_max_s = max(int(r.shape[0]) for r in pass_rows)
    eff_cutoff = _effective_msa_cutoff(pool_rows, num_msa_cap)
    max_s = _bucket_msa_depth(max(raw_max_s, eff_cutoff) if n_passes >= 4 else raw_max_s)
    msa_code = np.zeros((n_passes, max_s, t_len), dtype=np.uint8)
    msa_del = np.zeros((n_passes, max_s, t_len), dtype=np.uint8)
    msa_mask = np.zeros((n_passes, max_s, t_len), dtype=np.bool_)
    for p, ridx in enumerate(pass_rows):
        n_r = int(ridx.shape[0])
        blk = msa_packed_pool[ridx]
        msa_code[p, :n_r] = (blk & 0xFF).astype(np.uint8)
        msa_del[p, :n_r] = ((blk >> 8) & 0xFF).astype(np.uint8)
        msa_mask[p, :n_r] = ((blk >> 16) & 1) != 0

    bond_mat = (
        tensors["batch.bondMatrix"].reshape((t_len, t_len))
        if "batch.bondMatrix" in tensors
        else np.zeros((t_len, t_len), dtype=np.float32)
    )

    return {
        "aatype": jnp.asarray(tensors["batch.aatype"].reshape((t_len,)), dtype=jnp.int32),
        "profile": jnp.asarray(tensors["batch.profile"].reshape((t_len, 31)), dtype=jnp.float32),
        "deletion_mean": jnp.asarray(tensors["batch.deletionMean"].reshape((t_len,)), dtype=jnp.float32),
        "seq_mask": jnp.asarray(tensors["batch.seqMask"].reshape((t_len,)), dtype=jnp.float32),
        "feat_res_idx": jnp.asarray(tensors["batch.features.residueIndex"].reshape((t_len,)), dtype=jnp.int32),
        "feat_tok_idx": jnp.asarray(tensors["batch.features.tokenIndex"].reshape((t_len,)), dtype=jnp.int32),
        "feat_asym_id": jnp.asarray(tensors["batch.features.asymId"].reshape((t_len,)), dtype=jnp.int32),
        "feat_entity_id": jnp.asarray(tensors["batch.features.entityId"].reshape((t_len,)), dtype=jnp.int32),
        "feat_sym_id": jnp.asarray(tensors["batch.features.symId"].reshape((t_len,)), dtype=jnp.int32),
        "bond_matrix": jnp.asarray(bond_mat, dtype=jnp.float32),
        "ref_pos": jnp.asarray(tensors["batch.refPos"].reshape((t_len * d_len, 3)), dtype=jnp.float32),
        "ref_mask": jnp.asarray(tensors["batch.refMask"].reshape((t_len * d_len,)), dtype=jnp.float32),
        "ref_elem": jnp.asarray(tensors["batch.refElement"].reshape((t_len * d_len,)), dtype=jnp.int32),
        "ref_charge": jnp.asarray(tensors["batch.refCharge"].reshape((t_len * d_len,)), dtype=jnp.float32),
        "ref_aname": jnp.asarray(tensors["batch.refAtomNameChars"].reshape((t_len * d_len, 4)), dtype=jnp.int32),
        "ref_uid": jnp.asarray(tensors["batch.refSpaceUid"].reshape((t_len * d_len,)), dtype=jnp.float32),
        "pred_atom_mask": jnp.asarray(tensors["batch.predDenseAtomMask"].reshape((t_len * d_len,)), dtype=jnp.float32),
        "t2q_idx": jnp.asarray(tensors["batch.tokenAtomsToQueries.indices"].reshape((s_len, 32)), dtype=jnp.int32),
        "t2q_mask": jnp.asarray(tensors["batch.tokenAtomsToQueries.mask"].reshape((s_len, 32)), dtype=jnp.float32),
        "q2k_idx": jnp.asarray(tensors["batch.queriesToKeys.indices"].reshape((s_len, 128)), dtype=jnp.int32),
        "q2k_mask": jnp.asarray(tensors["batch.queriesToKeys.mask"].reshape((s_len, 128)), dtype=jnp.float32),
        "q2t_idx": jnp.asarray(tensors["batch.queriesToTokenAtoms.indices"].reshape((t_len, d_len)), dtype=jnp.int32),
        "q2t_mask": jnp.asarray(tensors["batch.queriesToTokenAtoms.mask"].reshape((t_len, d_len)), dtype=jnp.float32),
        "tok2q_idx": jnp.asarray(tensors["batch.tokensToQueries.indices"].reshape((s_len, 32)), dtype=jnp.int32),
        "tok2q_mask": jnp.asarray(tensors["batch.tokensToQueries.mask"].reshape((s_len, 32)), dtype=jnp.float32),
        "tok2k_idx": jnp.asarray(tensors["batch.tokensToKeys.indices"].reshape((s_len, 128)), dtype=jnp.int32),
        "tok2k_mask": jnp.asarray(tensors["batch.tokensToKeys.mask"].reshape((s_len, 128)), dtype=jnp.float32),
        "pb_idx": jnp.asarray(tensors["batch.tokenAtomsToPseudoBeta.indices"].reshape((t_len,)), dtype=jnp.int32),
        "pb_mask": jnp.asarray(tensors["batch.tokenAtomsToPseudoBeta.mask"].reshape((t_len,)), dtype=jnp.float32),
        "tmpl_feats": jnp.asarray(tmpl_feats, dtype=jnp.float32),
        "tmpl_repeats": jnp.asarray(tmpl_repeats, dtype=jnp.float32),
        "msa_code": jnp.asarray(msa_code, dtype=jnp.uint8),
        "msa_del": jnp.asarray(msa_del, dtype=jnp.uint8),
        "msa_mask": jnp.asarray(msa_mask, dtype=jnp.bool_),
    }


# ---------------------------------------------------------------------------
# Relative position encoding & Atom Transformer blocks
# ---------------------------------------------------------------------------


def _relative_encoding_139(inp: dict[str, jax.Array]) -> jax.Array:
    res = inp["feat_res_idx"]
    tok = inp["feat_tok_idx"]
    asym = inp["feat_asym_id"]
    ent = inp["feat_entity_id"]
    sym = inp["feat_sym_id"]
    same_chain = asym[:, None] == asym[None, :]
    same_ent = ent[:, None] == ent[None, :]
    same_res = same_chain & (res[:, None] == res[None, :])
    c0 = jnp.where(same_chain, jnp.clip(res[:, None] - res[None, :] + 32, 0, 64), 65)
    c1 = jnp.where(same_res, jnp.clip(tok[:, None] - tok[None, :] + 32, 0, 64), 65)
    c2 = same_ent.astype(jnp.float32)[..., None]
    c3 = jnp.where(same_ent, jnp.clip(sym[:, None] - sym[None, :] + 2, 0, 4), 5)
    return jnp.concatenate(
        [
            jax.nn.one_hot(c0, 66, dtype=jnp.float32),
            jax.nn.one_hot(c1, 66, dtype=jnp.float32),
            c2,
            jax.nn.one_hot(c3, 6, dtype=jnp.float32),
        ],
        axis=-1,
    )


def _per_atom_conditioning(ref_w: dict[str, Any], inp: dict[str, jax.Array]) -> jax.Array:
    # All reference tensors [T*24, ...]
    v = (
        jnp.matmul(inp["ref_pos"], ref_w["ref_pos"].astype(jnp.float32))
        + inp["ref_mask"][:, None] * ref_w["ref_mask"].astype(jnp.float32)
        + ref_w["ref_elem"].astype(jnp.float32)[inp["ref_elem"]]
        + jnp.arcsinh(inp["ref_charge"])[:, None] * ref_w["ref_charge"].astype(jnp.float32)
    )
    aname_w = ref_w["ref_aname"].astype(jnp.float32)
    aname = inp["ref_aname"]  # [A, 4]
    for k in range(4):
        v = v + aname_w[k * 64 + aname[:, k]]
    if ref_w["ref_bias"] is not None:
        v = v + ref_w["ref_bias"].astype(jnp.float32)
    return v * inp["ref_mask"][:, None]


def _atom_pair_logits(
    w_enc: dict[str, Any],
    q_cond: jax.Array,  # [S, 32, 128]
    k_cond: jax.Array,  # [S, 128, 128]
    k_mask: jax.Array,  # [S, 128]
    q_pos: jax.Array,   # [S, 32, 3]
    k_pos: jax.Array,   # [S, 128, 3]
    q_uid: jax.Array,   # [S, 32]
    k_uid: jax.Array,   # [S, 128]
    *,
    trunk_pair_16: jax.Array | None = None,
    inp: dict[str, jax.Array] | None = None,
) -> tuple[jax.Array, jax.Array]:
    """Return ``(atom_pair [S, 32, 128, 16], pair_logits [3, S, 4, 32, 128])``."""
    row = jnp.matmul(jax.nn.relu(q_cond), w_enc["s2p_row"].astype(jnp.float32))  # [S, 32, 16]
    col = jnp.matmul(jax.nn.relu(k_cond), w_enc["s2p_col"].astype(jnp.float32))  # [S, 128, 16]
    valid = (q_uid[:, :, None] == k_uid[:, None, :]) & (k_mask[:, None, :] != 0.0)
    d = q_pos[:, :, None, :] - k_pos[:, None, :, :]  # [S, 32, 128, 3]
    sq = jnp.sum(jnp.square(d), axis=-1, keepdims=True)
    geom = (
        jnp.matmul(d, w_enc["p_off"].astype(jnp.float32))
        + w_enc["p_dist"].astype(jnp.float32) / (1.0 + sq)
        + w_enc["p_val"].astype(jnp.float32)
    )
    pair = row[:, :, None, :] + col[:, None, :, :] + jnp.where(valid[..., None], geom, 0.0)
    if trunk_pair_16 is not None and inp is not None:
        t_q = inp["tok2q_idx"]  # [S, 32]
        t_k = inp["tok2k_idx"]  # [S, 128]
        tk_valid = (inp["tok2q_mask"][:, :, None] != 0.0) & (inp["tok2k_mask"][:, None, :] != 0.0)
        tp_g = trunk_pair_16[t_q[:, :, None], t_k[:, None, :]]  # [S, 32, 128, 16]
        pair = pair + jnp.where(tk_valid[..., None], tp_g, 0.0)
    h = jax.nn.relu(jnp.matmul(jax.nn.relu(pair), w_enc["mlp1"].astype(jnp.float32)))
    h = jax.nn.relu(jnp.matmul(h, w_enc["mlp2"].astype(jnp.float32)))
    pair = pair + jnp.matmul(h, w_enc["mlp3"].astype(jnp.float32))
    logits = _compute_atom_block_pair_logits(pair, w_enc["blocks"]["folded_pair_w"])
    return pair, logits


def _compute_atom_block_pair_logits(atom_pair: jax.Array, folded_pair_w: jax.Array) -> jax.Array:
    """Compute per-block atom pair bias ``[3, S, 4, 32, 128]`` from ``atom_pair [S, 32, 128, 16]``."""
    p_nrm = _layer_norm(atom_pair, out_dtype=jnp.float32)
    # [3, 16, 4] x [S, 32, 128, 16] -> [3, S, 4, 32, 128]
    return jnp.einsum("sqkc,bch->bshqk", p_nrm, folded_pair_w.astype(jnp.float32))


def _run_atom_blocks(
    act: jax.Array,          # [S, 32, 128]
    q_cond: jax.Array,       # [S, 32, 128]
    q_mask: jax.Array,       # [S, 32]
    k_mask: jax.Array,       # [S, 128]
    q2k_idx: jax.Array,      # [S, 128]
    q2k_mask: jax.Array,     # [S, 128]
    pair_logits: jax.Array,  # [3, S, 4, 32, 128]
    blocks: dict[str, Any],
) -> jax.Array:
    """Run 3 Mol-1 Atom Attention Blocks (``chainedAtomLayerNorm=True``, ``keyMaskedAtomAttention=True``)."""
    s_len = act.shape[0]
    attn_mask_bias = -1e9 * ((1.0 - q_mask[:, None, :, None]) + (1.0 - k_mask[:, None, None, :]))
    q_cond_nrm0 = _layer_norm(q_cond, out_dtype=jnp.float32)

    def _step(a_cur, xs):
        blk, plog = xs
        dt = blk["q_w"].dtype
        q_cn = q_cond_nrm0 * blk["q_cn_s"].astype(jnp.float32)
        q_sc = jax.nn.sigmoid(_dot(q_cn, blk["q_sc_w"], out_dtype=jnp.float32) + blk["q_sc_b"].astype(jnp.float32))
        q_sh = _dot(q_cn, blk["q_sh_w"], out_dtype=jnp.float32)
        k_cn = q_cond_nrm0 * blk["k_cn_s"].astype(jnp.float32)
        k_sc = jax.nn.sigmoid(_dot(k_cn, blk["k_sc_w"], out_dtype=jnp.float32) + blk["k_sc_b"].astype(jnp.float32))
        k_sh = _dot(k_cn, blk["k_sh_w"], out_dtype=jnp.float32)

        # CRITICAL Mol-1 chainedAtomLayerNorm: xk normalizes xq, NOT a_cur!
        xq = q_sc * _layer_norm(a_cur, out_dtype=jnp.float32) + q_sh
        xk = k_sc * _layer_norm(xq, out_dtype=jnp.float32) + k_sh

        q = (_dot(xq, blk["q_w"], out_dtype=jnp.float32) + blk["q_b"].astype(jnp.float32)).reshape((s_len, 32, 4, 32))
        g = _dot(xq, blk["g_w"], out_dtype=jnp.float32).reshape((s_len, 32, 4, 32))
        k_flat = _dot(xk, blk["k_w"], out_dtype=jnp.float32).reshape((s_len * 32, 128))
        v_flat = _dot(xk, blk["v_w"], out_dtype=jnp.float32).reshape((s_len * 32, 128))
        k = (k_flat[q2k_idx] * q2k_mask[..., None]).reshape((s_len, 128, 4, 32))
        v = (v_flat[q2k_idx] * q2k_mask[..., None]).reshape((s_len, 128, 4, 32))

        prec = jax.lax.Precision.HIGH if dt == jnp.float32 else None
        logits = (
            jnp.einsum("sqhd,skhd->shqk", q.astype(dt), k.astype(dt), preferred_element_type=jnp.float32, precision=prec)
            * (32.0 ** -0.5)
            + plog
            + attn_mask_bias
        )
        w = jax.nn.softmax(logits, axis=-1)
        o = jnp.einsum("shqk,skhd->sqhd", w.astype(dt), v.astype(dt), preferred_element_type=jnp.float32, precision=prec)
        o = (o * jax.nn.sigmoid(g)).reshape((s_len, 32, 128))
        zg = jax.nn.sigmoid(_dot(q_cond, blk["zg_w"], out_dtype=jnp.float32) + blk["zg_b"].astype(jnp.float32))
        a_cur = a_cur + _dot(o, blk["o_w"], out_dtype=jnp.float32) * zg

        # FFW AdaLN + SwiGLU
        f_cn = q_cond_nrm0 * blk["f_cn_s"].astype(jnp.float32)
        f_sc = jax.nn.sigmoid(_dot(f_cn, blk["f_sc_w"], out_dtype=jnp.float32) + blk["f_sc_b"].astype(jnp.float32))
        f_sh = _dot(f_cn, blk["f_sh_w"], out_dtype=jnp.float32)
        tn = f_sc * _layer_norm(a_cur, out_dtype=jnp.float32) + f_sh
        wide = _dot(tn, blk["f_w1"], out_dtype=jnp.float32)
        u, vv = jnp.split(wide, 2, axis=-1)
        ffw = _dot(jax.nn.silu(u) * vv, blk["f_w2"], out_dtype=jnp.float32)
        tg = jax.nn.sigmoid(_dot(q_cond, blk["tg_w"], out_dtype=jnp.float32) + blk["tg_b"].astype(jnp.float32))
        a_cur = a_cur + ffw * tg
        return a_cur, None

    scan_blocks = {k: v for k, v in blocks.items() if k != "folded_pair_w"}
    act, _ = jax.lax.scan(_step, act, (scan_blocks, pair_logits))
    return act * q_mask[..., None]


def _aggregate_atoms_to_tokens(
    act: jax.Array,  # [S, 32, 128]
    aggr_w: jax.Array,  # [128, C_tok]
    inp: dict[str, jax.Array],
) -> jax.Array:
    s_len = act.shape[0]
    proj = jax.nn.relu(_dot(act, aggr_w, out_dtype=jnp.float32)).reshape((s_len * 32, -1))
    g = proj[inp["q2t_idx"]] * inp["q2t_mask"][..., None]  # [T, 24, C_tok]
    rmask = inp["ref_mask"].reshape(inp["q2t_idx"].shape)  # [T, 24]
    num = jnp.sum(g * rmask[..., None], axis=1)
    den = jnp.sum(rmask, axis=1, keepdims=True)
    return jnp.where(den > 0.0, num / jnp.where(den > 0.0, den, 1.0), 0.0)


def _build_target_feat(params: dict[str, Any], inp: dict[str, jax.Array]) -> jax.Array:
    tf = params["target_feat"]
    cond_atom = _per_atom_conditioning(tf, inp)  # [T*24, 128]
    q_mask = inp["ref_mask"][inp["t2q_idx"]] * inp["t2q_mask"]  # [S, 32]
    q_cond = cond_atom[inp["t2q_idx"]] * q_mask[..., None]
    q_pos = inp["ref_pos"][inp["t2q_idx"]] * inp["t2q_mask"][..., None]
    q_uid = inp["ref_uid"][inp["t2q_idx"]] * inp["t2q_mask"]

    q_cond_flat = q_cond.reshape((-1, 128))
    q_mask_flat = q_mask.reshape((-1,))
    q_pos_flat = q_pos.reshape((-1, 3))
    q_uid_flat = q_uid.reshape((-1,))

    k_cond = q_cond_flat[inp["q2k_idx"]] * inp["q2k_mask"][..., None]
    k_mask = q_mask_flat[inp["q2k_idx"]] * inp["q2k_mask"]
    k_pos = q_pos_flat[inp["q2k_idx"]] * inp["q2k_mask"][..., None]
    k_uid = q_uid_flat[inp["q2k_idx"]] * inp["q2k_mask"]

    _, pair_logits = _atom_pair_logits(tf, q_cond, k_cond, k_mask, q_pos, k_pos, q_uid, k_uid)
    act = _run_atom_blocks(q_cond, q_cond, q_mask, k_mask, inp["q2k_idx"], inp["q2k_mask"], pair_logits, tf["blocks"])
    tok_act = _aggregate_atoms_to_tokens(act, tf["aggr"], inp)  # [T, 384]
    return jnp.concatenate(
        [
            jax.nn.one_hot(inp["aatype"], 31, dtype=jnp.float32),
            inp["profile"],
            inp["deletion_mean"][:, None],
            tok_act,
        ],
        axis=-1,
    )  # [T, 447]


# ---------------------------------------------------------------------------
# Pair Track & Single Track (with Pallas Mosaic TPU Flash Triangle Attention)
# ---------------------------------------------------------------------------


def _triangle_mul(pair: jax.Array, pair_mask: jax.Array, w: dict[str, Any], *, incoming: bool) -> jax.Array:
    dt = w["pg_w"].dtype
    ln = _layer_norm(pair, w["ln_s"], w["ln_b"], out_dtype=dt)
    pg = jnp.matmul(ln, w["pg_w"], preferred_element_type=dt)
    pa, pb, ga, gb = jnp.split(pg, 4, axis=-1)
    pm = pair_mask[..., None].astype(jnp.float32)
    a = (pa.astype(jnp.float32) * pm * jax.nn.sigmoid(ga.astype(jnp.float32))).astype(dt)
    b = (pb.astype(jnp.float32) * pm * jax.nn.sigmoid(gb.astype(jnp.float32))).astype(dt)
    # Transpose to channel-major [C, T, T] so TPU executes contiguous batched T x T MXU GEMMs
    a_c = jnp.transpose(a, (2, 0, 1))
    b_c = jnp.transpose(b, (2, 0, 1))
    if incoming:
        # CRITICAL: incoming is sum_k b[k, i, c] * a[k, j, c] (NOT a[k, i] * b[k, j])!
        p_c = jax.lax.dot_general(
            b_c, a_c, (((1,), (1,)), ((0,), (0,))), preferred_element_type=jnp.float32
        )
    else:
        p_c = jax.lax.dot_general(
            a_c, b_c, (((2,), (2,)), ((0,), (0,))), preferred_element_type=jnp.float32
        )
    p = jnp.transpose(p_c, (1, 2, 0))
    p_ln = _layer_norm(p, w["cn_s"], w["cn_b"], out_dtype=dt)
    out = jnp.matmul(p_ln, w["out_w"], preferred_element_type=dt)
    g = jnp.matmul(ln, w["g_w"], preferred_element_type=dt)
    return pair + (out.astype(jnp.float32) * jax.nn.sigmoid(g.astype(jnp.float32))).astype(pair.dtype)


def _triangle_attention(
    pair: jax.Array,
    pair_mask: jax.Array,
    w: dict[str, Any],
    *,
    ending: bool,
) -> jax.Array:
    dt = w["qkvg_w"].dtype
    t_len = int(pair.shape[0])
    n_head = int(w["bias_w"].shape[-1])
    head_dim = (int(w["qkvg_w"].shape[-1]) // 4) // n_head
    ln = _layer_norm(pair, w["ln_s"], w["ln_b"], out_dtype=dt)
    raw_bias = jnp.matmul(ln, w["bias_w"], preferred_element_type=dt)  # [T, T, H]
    if ending:
        # Ending node transposes pair rows/cols; Mol-1 swapTransposedBias=True transposes raw_bias too!
        x = jnp.swapaxes(ln, 0, 1)  # [r=col, i=row, C]
        mask_2d = jnp.swapaxes(pair_mask, 0, 1)  # [r, j]
        # logits[r, h, i, j] uses raw_bias[j, i, h] -> tri_bias[h, i, j] = raw_bias[j, i, h]
        tri_bias = jnp.transpose(raw_bias, (2, 1, 0))  # [H, i, j] = raw_bias[j, i, h]
    else:
        x = ln
        mask_2d = pair_mask
        tri_bias = jnp.transpose(raw_bias, (2, 0, 1))  # [H, i, j] = raw_bias[i, j, h]

    qkvg = jnp.matmul(x, w["qkvg_w"], preferred_element_type=dt)
    q_f, k_f, v_f, g_f = jnp.split(qkvg, 4, axis=-1)
    q = q_f.reshape((t_len, t_len, n_head, head_dim))
    k = k_f.reshape((t_len, t_len, n_head, head_dim))
    v = v_f.reshape((t_len, t_len, n_head, head_dim))
    g = g_f.reshape((t_len, t_len, n_head, head_dim))
    scale = float(head_dim) ** -0.5

    # Route BF16 TPU Triangle Attention through qualified Pallas Mosaic Flash or bounded bchunk
    # (never cubic O(N^3) dense logits on TPU unless explicitly requested via impl='stock').
    _false_vals = ("0", "false", "f", "no", "n", "off")
    _impl_env = os.environ.get("FREEBINDCRAFT_TPU_TRI_ATTN_IMPL", "auto").strip().lower() or "auto"
    _fast_on = (
        os.environ.get("FREEBINDCRAFT_TPU_FAST_KERNELS", "1").strip().lower() not in _false_vals
        and os.environ.get("FREEBINDCRAFT_TPU_FLASH_ATTN", "1").strip().lower() not in _false_vals
    )
    use_tpu_bounded = (
        dt == jnp.bfloat16
        and t_len >= 16
        and head_dim in (16, 32)
        and pallas_tpu._is_tpu()
        and _impl_env != "stock"
    )
    if use_tpu_bounded:
        eff_impl = (
            "bchunk"
            if (not _fast_on or _impl_env in ("xla", "chunked", "bchunk"))
            else _impl_env
        )
        plan = pallas_tpu.select_tpu_tri_attn_plan(
            t_len, n_head, head_dim, t_len, bias_dtype_bytes=2, impl=eff_impl
        )
        plan_mode = str(plan["mode"])
        if plan_mode != "bchunk" and not pallas_tpu.qualify_tpu_tri_attn_for_plan(plan, bias_dtype=jnp.bfloat16):
            plan_mode = "bchunk"
            for cand_mode in pallas_tpu.tri_attn_fallback_ladder(str(plan["mode"])):
                cand_plan = pallas_tpu.select_tpu_tri_attn_plan(
                    t_len,
                    n_head,
                    head_dim,
                    t_len,
                    bias_dtype_bytes=2,
                    impl=pallas_tpu._MODE_TO_IMPL.get(cand_mode, cand_mode),
                )
                if cand_mode == "bchunk" or pallas_tpu.qualify_tpu_tri_attn_for_plan(cand_plan, bias_dtype=jnp.bfloat16):
                    plan = cand_plan
                    plan_mode = str(cand_plan["mode"])
                    break
        out_bhds = pallas_tpu.tpu_triangle_attention_bhds(
            jnp.transpose(q, (0, 2, 3, 1)),
            jnp.transpose(k, (0, 2, 3, 1)),
            jnp.transpose(v, (0, 2, 3, 1)),
            tri_bias.astype(jnp.bfloat16),
            mask_2d > 0.5,
            scale=scale,
            impl=plan_mode,
            block_size=int(plan["block_q"]) if plan_mode == "tiled_3pass" else None,
            bchunk_block_b=int(plan["block_b"]) if plan_mode == "bchunk" else None,
        )
        o = jnp.transpose(out_bhds, (0, 3, 1, 2)).astype(jnp.float32)
    else:
        logits = (
            jnp.einsum("rihd,rjhd->rhij", q, k, preferred_element_type=jnp.float32)
            * scale
            + tri_bias.astype(jnp.float32)[None, :, :, :]
            + jnp.where(mask_2d[:, None, None, :] > 0.5, 0.0, -1e9)
        )
        attn_w = jax.nn.softmax(logits, axis=-1)
        o = jnp.einsum("rhij,rjhd->rihd", attn_w.astype(dt), v, preferred_element_type=jnp.float32)

    o = (o * jax.nn.sigmoid(g.astype(jnp.float32))).reshape((t_len, t_len, n_head * head_dim)).astype(dt)
    upd = jnp.matmul(o, w["out_w"], preferred_element_type=pair.dtype)
    if ending:
        upd = jnp.swapaxes(upd, 0, 1)
    return pair + upd


def _pair_track_step(
    pair: jax.Array,
    pair_mask: jax.Array,
    blk: dict[str, Any],
    *,
    has_attn: bool,
) -> jax.Array:
    pair = _triangle_mul(pair, pair_mask, blk["tri_outgoing"], incoming=False)
    pair = _triangle_mul(pair, pair_mask, blk["tri_incoming"], incoming=True)
    if has_attn:
        pair = _triangle_attention(pair, pair_mask, blk["attn1"], ending=False)
        pair = _triangle_attention(pair, pair_mask, blk["attn2"], ending=True)
    pt = blk["pair_tr"]
    pair = pair + _swiglu_transition(pair, pt["ln_s"], pt["ln_b"], pt["w1"], pt["w2"])
    return pair


def _single_track_step(
    single: jax.Array,
    pair: jax.Array,
    seq_mask: jax.Array,
    sw: dict[str, Any],
) -> jax.Array:
    dt = sw["q_w"].dtype
    t_len = int(single.shape[0])
    n_head = int(sw["pair_w"].shape[-1])
    head_dim = int(sw["q_w"].shape[-1]) // n_head
    p_ln = _layer_norm(pair, sw["pair_ln_s"], sw["pair_ln_b"], out_dtype=dt)
    p_bias = jnp.transpose(jnp.matmul(p_ln, sw["pair_w"], preferred_element_type=jnp.float32), (2, 0, 1))  # [H, T, T]

    s_ln = _layer_norm(single, sw["s_ln_s"], sw["s_ln_b"], out_dtype=dt)
    q = (jnp.matmul(s_ln, sw["q_w"], preferred_element_type=jnp.float32) + sw["q_b"].astype(jnp.float32)).reshape((t_len, n_head, head_dim))
    k = jnp.matmul(s_ln, sw["k_w"], preferred_element_type=jnp.float32).reshape((t_len, n_head, head_dim))
    v = jnp.matmul(s_ln, sw["v_w"], preferred_element_type=jnp.float32).reshape((t_len, n_head, head_dim))
    g = jnp.matmul(s_ln, sw["g_w"], preferred_element_type=jnp.float32).reshape((t_len, n_head, head_dim))

    logits = (
        jnp.einsum("ihd,jhd->hij", q.astype(dt), k.astype(dt), preferred_element_type=jnp.float32)
        * (float(head_dim) ** -0.5)
        + p_bias
        + 1e9 * (seq_mask[None, None, :] - 1.0)
    )
    w = jax.nn.softmax(logits, axis=-1)
    o = jnp.einsum("hij,jhd->ihd", w.astype(dt), v.astype(dt), preferred_element_type=jnp.float32)
    o = (o * jax.nn.sigmoid(g)).reshape((t_len, n_head * head_dim)).astype(dt)
    single = single.astype(jnp.float32) + jnp.matmul(o, sw["out_w"], preferred_element_type=jnp.float32)

    # CRITICAL Mol-1 singleTransitionF32=True (single activations reach ~3e5!)
    single = single + _swiglu_transition(
        single, sw["tr_ln_s"], sw["tr_ln_b"], sw["tr_w1"], sw["tr_w2"], force_f32=True
    )
    return single


# ---------------------------------------------------------------------------
# Fused Template Embedder, MSA Stack, & Split Trunk
# ---------------------------------------------------------------------------


def _fused_template_embedder(
    pair: jax.Array,
    pair_mask: jax.Array,
    tmpl_feats: jax.Array,    # [K, T, T, 108]
    tmpl_repeats: jax.Array,  # [K]
    tw: dict[str, Any],
) -> jax.Array:
    dt = tw["z_proj"].dtype
    query = _dot(_layer_norm(pair, tw["z_ln_s"], tw["z_ln_b"], out_dtype=dt), tw["z_proj"], out_dtype=pair.dtype)
    scan_blocks = tw["blocks"]

    def _one_tmpl(acc, xs):
        feat_k, rep_k = xs
        act = query + _dot(feat_k, tw["a_proj"], out_dtype=pair.dtype)

        def _blk_step(a_cur, blk):
            return _pair_track_step(a_cur, pair_mask, blk, has_attn=True), None

        act, _ = jax.lax.scan(_blk_step, act, scan_blocks)
        act = _layer_norm(act, tw["v_ln_s"], tw["v_ln_b"], out_dtype=jnp.float32)
        return acc + rep_k * act, None

    summed, _ = jax.lax.scan(_one_tmpl, jnp.zeros(query.shape, dtype=jnp.float32), (tmpl_feats, tmpl_repeats))
    # templateMeanOverAllSlots=True: always divide by 1e-7 + 4.0
    mean_act = jax.nn.relu(summed / (1e-7 + 4.0))
    return pair + _dot(mean_act, tw["u_proj"], out_dtype=pair.dtype)


def _embed_msa_slice(
    m_code: jax.Array,      # [S_msa, T] uint8/int32
    m_del: jax.Array,       # [S_msa, T] uint8/float32
    m_mask: jax.Array,      # [S_msa, T] bool/float32
    msa_w: jax.Array,       # [34, 192]
    msa_tf: jax.Array,      # [T, 192]
    pair_dtype: jnp.dtype,
    *,
    chunk_size: int = _MSA_CHUNK_SIZE,
) -> jax.Array:
    """Embed one trunk pass's MSA slice, chunking along ``S_msa`` to bound TPU HBM."""
    s_msa, t_len = int(m_code.shape[0]), int(m_code.shape[1])
    c_msa = int(msa_tf.shape[-1])

    def _embed_rows(c_rows: jax.Array, d_rows: jax.Array) -> jax.Array:
        d_f = d_rows.astype(jnp.float32)
        feat = jnp.concatenate(
            [
                jax.nn.one_hot(c_rows, 32, dtype=jnp.float32),
                jnp.clip(d_f, 0.0, 1.0)[..., None],
                (jnp.arctan(d_f / 3.0) * (2.0 / math.pi))[..., None],
            ],
            axis=-1,
        )
        return (_dot(feat, msa_w, out_dtype=jnp.float32) + msa_tf[None, :, :]).astype(pair_dtype)

    if s_msa <= chunk_size:
        return _embed_rows(m_code, m_del)

    rem = s_msa % chunk_size
    if rem != 0:
        pad = chunk_size - rem
        m_code = jnp.pad(m_code, ((0, pad), (0, 0)))
        m_del = jnp.pad(m_del, ((0, pad), (0, 0)))
        m_mask = jnp.pad(m_mask, ((0, pad), (0, 0)))
    n_chunks = int(m_code.shape[0]) // chunk_size
    c_chunks = m_code.reshape((n_chunks, chunk_size, t_len))
    d_chunks = m_del.reshape((n_chunks, chunk_size, t_len))
    k_chunks = m_mask.reshape((n_chunks, chunk_size, t_len))

    def _chunk_step(_, xs):
        cc, dc, kc = xs
        has_live = jnp.any(kc) if kc.dtype == jnp.bool_ else jnp.any(kc != 0.0)
        out = jax.lax.cond(
            has_live,
            lambda args: _embed_rows(args[0], args[1]),
            lambda _: jnp.zeros((chunk_size, t_len, c_msa), dtype=pair_dtype),
            (cc, dc),
        )
        return None, out

    _, msa_chunks = jax.lax.scan(_chunk_step, None, (c_chunks, d_chunks, k_chunks))
    msa_full = msa_chunks.reshape((n_chunks * chunk_size, t_len, c_msa))
    return msa_full[:s_msa] if rem != 0 else msa_full


def _msa_stack(
    msa: jax.Array,        # [S_msa, T, 192]
    pair: jax.Array,       # [T, T, 448]
    msa_mask: jax.Array,   # [S_msa, T] bool or float32
    pair_mask: jax.Array,  # [T, T]
    mw: dict[str, Any],
    *,
    chunk_size: int = _MSA_CHUNK_SIZE,
) -> jax.Array:
    """Run Mol-1's 4-block MSA stack with exact ``S_msa`` chunking for bounded TPU HBM."""
    scan_w = mw
    s_msa, t_len, c_msa = int(msa.shape[0]), int(msa.shape[1]), int(msa.shape[2])
    n_blocks = int(jax.tree_util.tree_leaves(scan_w)[0].shape[0])
    block_indices = jnp.arange(n_blocks, dtype=jnp.int32)

    def _opm_accum(m_rows: jax.Array, mask_rows: jax.Array, blk: dict[str, Any], dt: jnp.dtype) -> tuple[jax.Array, jax.Array]:
        mask_f = mask_rows.astype(jnp.float32)
        x = _layer_norm(m_rows, blk["opm_ln_s"], blk["opm_ln_b"], out_dtype=dt)
        l_act = (jnp.matmul(x, blk["opm_lw"], preferred_element_type=jnp.float32) * mask_f[..., None]).astype(dt)
        r_act = (jnp.matmul(x, blk["opm_rw"], preferred_element_type=jnp.float32) * mask_f[..., None]).astype(dt)
        outer = jnp.einsum("sia,sjb->ijab", l_act, r_act, preferred_element_type=jnp.float32).astype(jnp.float32)
        norm = jnp.einsum("si,sj->ij", mask_f, mask_f, preferred_element_type=jnp.float32).astype(jnp.float32)
        return outer, norm

    def _pwa_and_transition(
        m_rows: jax.Array,
        att_w_dt: jax.Array,
        mv_w_flat: jax.Array,
        blk: dict[str, Any],
        dt: jnp.dtype,
    ) -> jax.Array:
        s_r = int(m_rows.shape[0])
        m_ln = _layer_norm(m_rows, blk["ma_s"], blk["ma_b"], out_dtype=dt)
        v_raw = jnp.matmul(m_ln, mv_w_flat, preferred_element_type=jnp.float32).reshape((s_r, t_len, 8, 8))
        g_raw = jnp.matmul(m_ln, blk["mg_w"], preferred_element_type=jnp.float32).reshape((s_r, t_len, 8, 8))
        avg = jnp.einsum("hij,sjhd->sihd", att_w_dt, v_raw.astype(dt), preferred_element_type=jnp.float32)
        avg = (avg * jax.nn.sigmoid(g_raw)).reshape((s_r, t_len, 64)).astype(dt)
        m_mid = m_rows + jnp.matmul(avg, blk["mo_w"], preferred_element_type=jnp.float32).astype(m_rows.dtype)
        m_out = m_mid + _swiglu_transition(m_mid, blk["mt_s"], blk["mt_b"], blk["mt_w1"], blk["mt_w2"])
        return m_out.astype(m_rows.dtype)

    if s_msa <= chunk_size:
        key_mask = (
            jnp.any(msa_mask, axis=0).astype(jnp.float32)
            if msa_mask.dtype == jnp.bool_
            else jnp.max(msa_mask.astype(jnp.float32), axis=0)
        )

        def _step_small(carry, xs):
            m_cur, p_cur = carry
            blk_idx, blk = xs
            dt = blk["opm_lw"].dtype

            # 1. OuterProductMean (opmBiasAfterNorm=False: outputB is INSIDE /(1e-3 + norm)!)
            outer, norm = _opm_accum(m_cur, msa_mask, blk, dt)
            o_flat = outer.reshape((t_len, t_len, -1)).astype(dt)
            ow = blk["opm_ow"].reshape((-1, p_cur.shape[-1]))
            opm_upd = (jnp.matmul(o_flat, ow, preferred_element_type=jnp.float32) + blk["opm_ob"].astype(jnp.float32)) / (
                1e-3 + norm[..., None]
            )
            p_cur = p_cur + opm_upd.astype(p_cur.dtype)

            # 2 & 3. MSA Pair-Weighted Averaging + MSA Transition (skipped on final block: m_cur unused)
            def _update_msa(m_in):
                p_ln = _layer_norm(p_cur, blk["mp_s"], blk["mp_b"], out_dtype=dt)
                logits = jnp.transpose(jnp.matmul(p_ln, blk["mp_w"], preferred_element_type=jnp.float32), (2, 0, 1))
                logits = logits + 1e9 * (key_mask[None, None, :] - 1.0)
                att_w_dt = jax.nn.softmax(logits, axis=-1).astype(dt)
                mv_w_flat = blk["mv_w"].reshape((c_msa, -1))
                return _pwa_and_transition(m_in, att_w_dt, mv_w_flat, blk, dt)

            m_cur = jax.lax.cond(blk_idx < (n_blocks - 1), _update_msa, lambda m_in: m_in, m_cur)

            # 4. Pair Track
            p_cur = _pair_track_step(p_cur, pair_mask, blk, has_attn=True)
            return (m_cur, p_cur), None

        (_, pair_out), _ = jax.lax.scan(_step_small, (msa, pair), (block_indices, scan_w))
        return pair_out

    # Chunked path for deep MSAs (S_msa > chunk_size): bounds transient activations (OPM, PWA,
    # and 192->1536 SwiGLU) to O(chunk_size * T) regardless of total MSA depth.
    rem = s_msa % chunk_size
    if rem != 0:
        pad = chunk_size - rem
        msa = jnp.pad(msa, ((0, pad), (0, 0), (0, 0)))
        msa_mask = jnp.pad(msa_mask, ((0, pad), (0, 0)))
    n_chunks = int(msa.shape[0]) // chunk_size
    msa_chunks_init = msa.reshape((n_chunks, chunk_size, t_len, c_msa))
    mask_chunks = msa_mask.reshape((n_chunks, chunk_size, t_len))
    key_mask = (
        jnp.any(mask_chunks, axis=(0, 1)).astype(jnp.float32)
        if mask_chunks.dtype == jnp.bool_
        else jnp.max(mask_chunks.astype(jnp.float32), axis=(0, 1))
    )

    def _step_chunked(carry, xs):
        m_chunks, p_cur = carry
        blk_idx, blk = xs
        dt = blk["opm_lw"].dtype
        c_outer = int(blk["opm_lw"].shape[-1])

        # 1. Chunked OuterProductMean: exact sum over S_msa chunks, skipping empty padded chunks
        def _opm_chunk(acc, cxs):
            m_c, k_c = cxs
            has_live = jnp.any(k_c) if k_c.dtype == jnp.bool_ else jnp.any(k_c != 0.0)

            def _add_chunk(cur_acc):
                outer_acc, norm_acc = cur_acc
                oc, nc = _opm_accum(m_c, k_c, blk, dt)
                return outer_acc + oc, norm_acc + nc

            return jax.lax.cond(has_live, _add_chunk, lambda cur_acc: cur_acc, acc), None

        init_opm = (
            jnp.zeros((t_len, t_len, c_outer, c_outer), dtype=jnp.float32),
            jnp.zeros((t_len, t_len), dtype=jnp.float32),
        )
        (outer, norm), _ = jax.lax.scan(_opm_chunk, init_opm, (m_chunks, mask_chunks))
        o_flat = outer.reshape((t_len, t_len, -1)).astype(dt)
        ow = blk["opm_ow"].reshape((-1, p_cur.shape[-1]))
        opm_upd = (jnp.matmul(o_flat, ow, preferred_element_type=jnp.float32) + blk["opm_ob"].astype(jnp.float32)) / (
            1e-3 + norm[..., None]
        )
        p_cur = p_cur + opm_upd.astype(p_cur.dtype)

        # 2 & 3. Chunked MSA Pair-Weighted Averaging + SwiGLU Transition (skipped on final block)
        def _update_msa_chunks(m_in_chunks):
            p_ln = _layer_norm(p_cur, blk["mp_s"], blk["mp_b"], out_dtype=dt)
            logits = jnp.transpose(jnp.matmul(p_ln, blk["mp_w"], preferred_element_type=jnp.float32), (2, 0, 1))
            logits = logits + 1e9 * (key_mask[None, None, :] - 1.0)
            att_w_dt = jax.nn.softmax(logits, axis=-1).astype(dt)
            mv_w_flat = blk["mv_w"].reshape((c_msa, -1))

            def _row_chunk(_, cxs):
                m_c, k_c = cxs
                has_live = jnp.any(k_c) if k_c.dtype == jnp.bool_ else jnp.any(k_c != 0.0)
                m_next = jax.lax.cond(
                    has_live,
                    lambda mc: _pwa_and_transition(mc, att_w_dt, mv_w_flat, blk, dt),
                    lambda mc: mc,
                    m_c,
                )
                return None, m_next

            _, m_out_chunks = jax.lax.scan(_row_chunk, None, (m_in_chunks, mask_chunks))
            return m_out_chunks

        m_chunks = jax.lax.cond(blk_idx < (n_blocks - 1), _update_msa_chunks, lambda mc: mc, m_chunks)

        # 4. Pair Track
        p_cur = _pair_track_step(p_cur, pair_mask, blk, has_attn=True)
        return (m_chunks, p_cur), None

    (_, pair_out), _ = jax.lax.scan(_step_chunked, (msa_chunks_init, pair), (block_indices, scan_w))
    return pair_out


def run_mol1_trunk(
    params: dict[str, Any],
    inp: dict[str, jax.Array],
    *,
    pair_dtype: jnp.dtype = jnp.bfloat16,
) -> tuple[jax.Array, jax.Array, jax.Array, jax.Array]:
    """Run full Mol-1 trunk (recycled across ``inp['msa_code'].shape[0]`` passes).

    Returns ``(target_feat [T,447], pair [T,T,448], single [T,384], distogram_logits [T,T,64])``.
    """
    seq_mask = inp["seq_mask"]
    pair_mask = seq_mask[:, None] * seq_mask[None, :]
    target_feat = _build_target_feat(params, inp)  # [T, 447] FP32
    rel139 = _relative_encoding_139(inp)  # [T, T, 139] FP32

    emb = params["embedder"]
    dt = emb["left_single"].dtype
    t_len = int(target_feat.shape[0])
    c_pair = int(emb["left_single"].shape[1])  # 448
    c_single = int(emb["single_w"].shape[1])  # 384

    base_pair = (
        _dot(target_feat, emb["left_single"], out_dtype=jnp.float32)[:, None, :]
        + _dot(target_feat, emb["right_single"], out_dtype=jnp.float32)[None, :, :]
        + _dot(rel139, emb["relpos_w"], out_dtype=jnp.float32)
    )
    if emb["bond_w"] is not None:
        base_pair = base_pair + inp["bond_matrix"][..., None] * emb["bond_w"].astype(jnp.float32)
    base_pair = base_pair.astype(pair_dtype)
    base_single = _dot(target_feat, emb["single_w"], out_dtype=jnp.float32)
    msa_tf = _dot(target_feat, emb["extra_msa_tf"], out_dtype=jnp.float32)  # [T, 192]

    pm_scan = params["pairmixer"]
    pf_scan = params["pairformer"]

    need_v5p_barrier = pallas_tpu._is_tpu() and pallas_tpu._is_v5p_chip(pallas_tpu._device_identity())

    def _recycle_pass(carry, msa_slice):
        prev_pair, prev_single = carry
        m_code, m_del, m_mask = msa_slice

        # Prev recycle norms applied on ALL passes including pass 0!
        if need_v5p_barrier:
            prev_pair = jax.lax.optimization_barrier(prev_pair)
            prev_single = jax.lax.optimization_barrier(prev_single)
        pair = base_pair + _dot(
            _layer_norm(prev_pair, emb["prev_z_s"], emb["prev_z_b"], out_dtype=dt),
            emb["prev_z_w"],
            out_dtype=pair_dtype,
        )
        single = base_single + _dot(
            _layer_norm(prev_single, emb["prev_s_s"], emb["prev_s_b"], out_dtype=dt),
            emb["prev_s_w"],
            out_dtype=jnp.float32,
        )

        # Fused template embedder
        pair = _fused_template_embedder(pair, pair_mask, inp["tmpl_feats"], inp["tmpl_repeats"], params["template"])

        # MSA embedding & 4 MSA blocks (chunked along S_msa to bound HBM on deep MSAs)
        msa = _embed_msa_slice(m_code, m_del, m_mask, emb["msa_w"], msa_tf, pair_dtype)
        pair = _msa_stack(msa, pair, m_mask, pair_mask, params["msa"])

        # 8 wide C_z=448 PairMixer blocks (NO TriAttn)
        def _pm_step(c2, blk):
            p2, s2 = c2
            p2 = _pair_track_step(p2, pair_mask, blk, has_attn=False)
            s2 = _single_track_step(s2, p2, seq_mask, blk["single"])
            return (p2, s2), None

        (pair, single), _ = jax.lax.scan(_pm_step, (pair, single), pm_scan)

        # Width adapter in: 448 -> 320 (non-residual)
        narrow = _dot(pair, params["trunk_pair_in"], out_dtype=pair_dtype)

        # 40 narrow C_z=320 Pairformer blocks (with Pallas Flash TriAttn)
        def _pf_step(c2, blk):
            p2, s2 = c2
            p2 = _pair_track_step(p2, pair_mask, blk, has_attn=True)
            s2 = _single_track_step(s2, p2, seq_mask, blk["single"])
            return (p2, s2), None

        (narrow, single), _ = jax.lax.scan(_pf_step, (narrow, single), pf_scan)

        # Width adapter out: 320 -> 448 (replaces pair)
        pair = _dot(narrow, params["trunk_pair_out"], out_dtype=pair_dtype)
        return (pair, single), None

    init_pair = jnp.zeros((t_len, t_len, c_pair), dtype=pair_dtype)
    init_single = jnp.zeros((t_len, c_single), dtype=jnp.float32)
    (pair, single), _ = jax.lax.scan(
        _recycle_pass,
        (init_pair, init_single),
        (inp["msa_code"], inp["msa_del"], inp["msa_mask"]),
    )

    # Distogram head (distogramBias=True -> half + half^T adds bias twice!)
    dw = params["distogram"]
    half = _dot(pair, dw["w"], out_dtype=jnp.float32) + dw["b"].astype(jnp.float32)
    dgram_logits = half + jnp.swapaxes(half, 0, 1)
    return target_feat, pair, single, dgram_logits


# ---------------------------------------------------------------------------
# Mol-1 Diffusion (Fold-constant prep + Batched 5-sample 200-step EDM scan)
# ---------------------------------------------------------------------------


def _prepare_diffusion_static(
    params: dict[str, Any],
    inp: dict[str, jax.Array],
    target_feat: jax.Array,
    trunk_pair: jax.Array,
    trunk_single: jax.Array,
    *,
    pair_dtype: jnp.dtype = jnp.bfloat16,
) -> dict[str, Any]:
    dw = params["diffusion"]
    dt = dw["p_init_w"].dtype
    t_len = int(target_feat.shape[0])

    # 1. Pair conditioning (projectedRelpos=True, splitPairConditioning=False)
    rel139 = _relative_encoding_139(inp)
    rel_proj = _dot(rel139, dw["relpe_w"], out_dtype=pair_dtype)
    f2 = jnp.concatenate([trunk_pair.astype(pair_dtype), rel_proj], axis=-1)
    pair_cond = _dot(_layer_norm(f2, dw["p_init_s"], dw["p_init_b"], out_dtype=dt), dw["p_init_w"], out_dtype=pair_dtype)
    pair_cond = pair_cond + _swiglu_transition(pair_cond, dw["p_tr0_s"], dw["p_tr0_b"], dw["p_tr0_w1"], dw["p_tr0_w2"])
    pair_cond = pair_cond + _swiglu_transition(pair_cond, dw["p_tr1_s"], dw["p_tr1_b"], dw["p_tr1_w1"], dw["p_tr1_w2"])

    # 2. Single base conditioning (padSingleCondUnknownDna=True -> +2 zero cols at 31 and 63)
    zcol = jnp.zeros((t_len, 1), dtype=jnp.float32)
    f1 = jnp.concatenate(
        [trunk_single.astype(jnp.float32), target_feat[:, :31], zcol, target_feat[:, 31:62], zcol, target_feat[:, 62:]],
        axis=-1,
    )
    single_base = _dot(_layer_norm(f1, dw["s_init_s"], dw["s_init_b"], out_dtype=dt), dw["s_init_w"], out_dtype=jnp.float32)
    if dw["s_init_bias"] is not None:
        single_base = single_base + dw["s_init_bias"].astype(jnp.float32)

    # 3. Precompute all 24 Token Transformer pair logits [24, 16, T, T]
    pc_nrm0 = _layer_norm(pair_cond, out_dtype=dt)
    tx_pair_logits = jnp.einsum(
        "ijc,bch->bhij",
        pc_nrm0,
        dw["tx"]["folded_pair_w"],
        preferred_element_type=jnp.float32,
    ).astype(pair_dtype)

    # 4. Atom encoder/decoder static conditioning & pair logits
    enc = dw["enc"]
    cond_atom = _per_atom_conditioning(dw["atom_ref"], inp)  # [T*24, 128]
    q_mask = inp["ref_mask"][inp["t2q_idx"]] * inp["t2q_mask"]  # [S, 32]
    q_cond = cond_atom[inp["t2q_idx"]] * q_mask[..., None]
    ts = _dot(_layer_norm(trunk_single, enc["ts_ln_s"], enc["ts_ln_b"], out_dtype=dt), enc["ts_w"], out_dtype=jnp.float32)
    q_cond = (q_cond + ts[inp["tok2q_idx"]] * inp["tok2q_mask"][..., None]) * q_mask[..., None]

    q_pos = inp["ref_pos"][inp["t2q_idx"]] * inp["t2q_mask"][..., None]
    q_uid = inp["ref_uid"][inp["t2q_idx"]] * inp["t2q_mask"]
    k_cond = q_cond.reshape((-1, 128))[inp["q2k_idx"]] * inp["q2k_mask"][..., None]
    k_mask = q_mask.reshape((-1,))[inp["q2k_idx"]] * inp["q2k_mask"]
    k_pos = q_pos.reshape((-1, 3))[inp["q2k_idx"]] * inp["q2k_mask"][..., None]
    k_uid = q_uid.reshape((-1,))[inp["q2k_idx"]] * inp["q2k_mask"]

    tp_16 = _dot(_layer_norm(pair_cond, enc["tp_ln_s"], enc["tp_ln_b"], out_dtype=dt), enc["tp_w"], out_dtype=jnp.float32)
    atom_pair, enc_pair_logits = _atom_pair_logits(
        enc, q_cond, k_cond, k_mask, q_pos, k_pos, q_uid, k_uid, trunk_pair_16=tp_16, inp=inp
    )
    dec_pair_logits = _compute_atom_block_pair_logits(atom_pair, dw["dec"]["blocks"]["folded_pair_w"])

    return {
        "single_base": single_base,
        "tx_pair_logits": tx_pair_logits,
        "q_cond": q_cond,
        "q_mask": q_mask,
        "k_mask": k_mask,
        "enc_pair_logits": enc_pair_logits,
        "dec_pair_logits": dec_pair_logits,
    }


def _denoise_one(
    x_noisy: jax.Array,  # [T*24, 3] FP32
    sigma: jax.Array,    # scalar FP32
    params: dict[str, Any],
    inp: dict[str, jax.Array],
    static: dict[str, Any],
) -> jax.Array:
    dw = params["diffusion"]
    dt = dw["n_init_w"].dtype
    t_len = int(inp["seq_mask"].shape[0])
    s_len = int(static["q_mask"].shape[0])

    # EDM preconditioning
    d_sq = sigma * sigma + (_SIGMA_DATA * _SIGMA_DATA)
    c_skip = (_SIGMA_DATA * _SIGMA_DATA) / d_sq
    c_out = _SIGMA_DATA * sigma * jax.lax.rsqrt(d_sq)
    c_in = jax.lax.rsqrt(d_sq)
    x_scaled = x_noisy * inp["pred_atom_mask"][:, None] * c_in

    # Fourier noise conditioning (pure cosine)
    tr = 0.25 * jnp.log(sigma / _SIGMA_DATA)
    fourier = jnp.cos(
        (2.0 * math.pi) * (tr * dw["fourier_w"].astype(jnp.float32) + dw["fourier_b"].astype(jnp.float32))
    )
    noise_proj = _dot(
        _layer_norm(fourier, dw["n_init_s"], dw["n_init_b"], out_dtype=dt),
        dw["n_init_w"],
        out_dtype=jnp.float32,
    )
    cond_s = static["single_base"] + noise_proj[None, :]
    cond_s = cond_s + _swiglu_transition(cond_s, dw["s_tr0_s"], dw["s_tr0_b"], dw["s_tr0_w1"], dw["s_tr0_w2"], force_f32=True)
    cond_s = cond_s + _swiglu_transition(cond_s, dw["s_tr1_s"], dw["s_tr1_b"], dw["s_tr1_w1"], dw["s_tr1_w2"], force_f32=True)

    # Atom Encoder
    enc = dw["enc"]
    q_pos_feat = _dot(x_scaled[inp["t2q_idx"]], enc["pos_w"], out_dtype=jnp.float32) * inp["t2q_mask"][..., None]
    act_q = static["q_cond"] + q_pos_feat * static["q_mask"][..., None]
    enc_skip = _run_atom_blocks(
        act_q,
        static["q_cond"],
        static["q_mask"],
        static["k_mask"],
        inp["q2k_idx"],
        inp["q2k_mask"],
        static["enc_pair_logits"],
        enc["blocks"],
    )
    tok_act = _aggregate_atoms_to_tokens(enc_skip, enc["aggr"], inp)  # [T, 768]
    sn_proj = _dot(_layer_norm(cond_s, dw["s_emb_s"], dw["s_emb_b"], out_dtype=dt), dw["s_emb_w"], out_dtype=jnp.float32)
    act_tok = tok_act + sn_proj

    # 24-block Token Transformer
    tx = dw["tx"]
    nh = int(tx["folded_pair_w"].shape[-1])
    dh = int(tx["q_w"].shape[-1]) // nh
    cond_s_nrm0 = _layer_norm(cond_s, out_dtype=jnp.float32)
    tok_mask_bias = 1e9 * (inp["seq_mask"][None, None, :] - 1.0)
    scan_tx = {k: v for k, v in tx.items() if k != "folded_pair_w"}

    def _tx_step(a_cur, xs):
        blk, plog = xs
        bdt = blk["q_w"].dtype
        cn = cond_s_nrm0 * blk["cn_s"].astype(jnp.float32)
        sc = jax.nn.sigmoid(_dot(cn, blk["sc_w"], out_dtype=jnp.float32) + blk["sc_b"].astype(jnp.float32))
        sh = _dot(cn, blk["sh_w"], out_dtype=jnp.float32)
        x = sc * _layer_norm(a_cur, out_dtype=jnp.float32) + sh

        q = (_dot(x, blk["q_w"], out_dtype=jnp.float32) + blk["q_b"].astype(jnp.float32)).reshape((t_len, nh, dh))
        k = _dot(x, blk["k_w"], out_dtype=jnp.float32).reshape((t_len, nh, dh))
        v = _dot(x, blk["v_w"], out_dtype=jnp.float32).reshape((t_len, nh, dh))
        g = _dot(x, blk["g_w"], out_dtype=jnp.float32).reshape((t_len, nh, dh))
        bprec = jax.lax.Precision.HIGH if bdt == jnp.float32 else None
        logits = (
            jnp.einsum("ihd,jhd->hij", q.astype(bdt), k.astype(bdt), preferred_element_type=jnp.float32, precision=bprec)
            * (float(dh) ** -0.5)
            + plog.astype(jnp.float32)
            + tok_mask_bias
        )
        w = jax.nn.softmax(logits, axis=-1)
        o = jnp.einsum("hij,jhd->ihd", w.astype(bdt), v.astype(bdt), preferred_element_type=jnp.float32, precision=bprec)
        o = (o * jax.nn.sigmoid(g)).reshape((t_len, nh * dh))
        zg = jax.nn.sigmoid(_dot(cond_s, blk["zg_w"], out_dtype=jnp.float32) + blk["zg_b"].astype(jnp.float32))
        a_cur = a_cur + _dot(o, blk["o_w"], out_dtype=jnp.float32) * zg

        fcn = cond_s_nrm0 * blk["f_cn_s"].astype(jnp.float32)
        fsc = jax.nn.sigmoid(_dot(fcn, blk["f_sc_w"], out_dtype=jnp.float32) + blk["f_sc_b"].astype(jnp.float32))
        fsh = _dot(fcn, blk["f_sh_w"], out_dtype=jnp.float32)
        tn = fsc * _layer_norm(a_cur, out_dtype=jnp.float32) + fsh
        wide = _dot(tn, blk["f_w1"], out_dtype=jnp.float32)
        u, vv = jnp.split(wide, 2, axis=-1)
        ffw = _dot(jax.nn.silu(u) * vv, blk["f_w2"], out_dtype=jnp.float32)
        tg = jax.nn.sigmoid(_dot(cond_s, blk["tg_w"], out_dtype=jnp.float32) + blk["tg_b"].astype(jnp.float32))
        a_cur = a_cur + ffw * tg
        return a_cur, None

    act_tok, _ = jax.lax.scan(_tx_step, act_tok, (scan_tx, static["tx_pair_logits"]))
    actn = _layer_norm(act_tok, dw["out_ln_s"], dw["out_ln_b"], out_dtype=jnp.float32)

    # Atom Decoder
    dec = dw["dec"]
    bcast = _dot(actn, dec["bcast"], out_dtype=jnp.float32)  # [T, 128]
    tok_of_q = inp["t2q_idx"] // 24
    dec_in = (bcast[tok_of_q] * inp["t2q_mask"][..., None] + enc_skip) * static["q_mask"][..., None]
    dec_out = _run_atom_blocks(
        dec_in,
        static["q_cond"],
        static["q_mask"],
        static["k_mask"],
        inp["q2k_idx"],
        inp["q2k_mask"],
        static["dec_pair_logits"],
        dec["blocks"],
    )
    upd_q = _dot(
        _layer_norm(dec_out * static["q_mask"][..., None], dec["out_ln_s"], dec["out_ln_b"], out_dtype=dt),
        dec["pos_w"],
        out_dtype=jnp.float32,
    ).reshape((s_len * 32, 3))
    upd = (upd_q[inp["q2t_idx"]] * inp["q2t_mask"][..., None]).reshape((-1, 3))
    return (c_skip * x_noisy + c_out * upd) * inp["pred_atom_mask"][:, None]


def _random_so3(rng_key: jax.Array) -> jax.Array:
    """Gram-Schmidt proper SO(3) rotation matrix matching ``sampler.cuh``."""
    v = jax.random.normal(rng_key, (2, 3), dtype=jnp.float32)
    e0 = v[0] / jnp.maximum(jnp.linalg.norm(v[0]), 1e-8)
    u1 = v[1] - jnp.dot(v[1], e0) * e0
    e1 = u1 / jnp.maximum(jnp.linalg.norm(u1), 1e-8)
    e2 = jnp.cross(e0, e1)
    return jnp.stack([e0, e1, e2], axis=0)


def run_mol1_diffusion_samples(
    params: dict[str, Any],
    inp: dict[str, jax.Array],
    target_feat: jax.Array,
    trunk_pair: jax.Array,
    trunk_single: jax.Array,
    *,
    rng_keys: jax.Array,  # [n_samples, 2] uint32 PRNG keys
    steps: int = 200,
    pair_dtype: jnp.dtype = jnp.bfloat16,
) -> jax.Array:
    """Run ``n_samples`` EDM diffusion trajectories in parallel via ``jax.vmap`` + ``lax.scan``.

    Returns predicted dense atom coordinates ``[n_samples, T*24, 3]`` in FP32.
    """
    static = _prepare_diffusion_static(params, inp, target_feat, trunk_pair, trunk_single, pair_dtype=pair_dtype)
    # Mol-1 default geometric schedule with scheduleTail=2 (levels[steps] = 0.0)
    t_grid = jnp.arange(steps, dtype=jnp.float32) / float(steps)
    levels_main = _SIGMA_DATA * jnp.exp(math.log(_SIGMA_MAX) + t_grid * (math.log(_SIGMA_MIN) - math.log(_SIGMA_MAX)))
    levels = jnp.concatenate([levels_main, jnp.zeros((1,), dtype=jnp.float32)], axis=0)
    prev_levels = levels[:-1]
    next_levels = levels[1:]
    atom_mask = inp["pred_atom_mask"][:, None]
    n_atoms = int(inp["pred_atom_mask"].shape[0])

    def _run_one_sample(sample_key: jax.Array) -> jax.Array:
        k_init, k_loop = jax.random.split(sample_key)
        x0 = (levels[0] * jax.random.normal(k_init, (n_atoms, 3), dtype=jnp.float32)) * atom_mask
        step_keys = jax.random.split(k_loop, steps)

        def _diff_step(x, xs):
            prev_s, next_s, sk = xs
            k_rot, k_tr, k_eps = jax.random.split(sk, 3)
            gamma = jnp.where(next_s > _GAMMA_MIN, _GAMMA_0, 0.0)
            t_hat = prev_s * (1.0 + gamma)
            injected = jnp.where(
                gamma > 0.0,
                _NOISE_SCALE_LAMBDA * jnp.sqrt(jnp.maximum(0.0, t_hat * t_hat - prev_s * prev_s)),
                0.0,
            )
            centroid = jnp.sum(x * atom_mask, axis=0, keepdims=True) / (jnp.sum(atom_mask) + 1e-6)
            rot = _random_so3(k_rot)
            trans = jax.random.normal(k_tr, (1, 3), dtype=jnp.float32)
            x_aug = (jnp.matmul(x - centroid, rot) + trans) * atom_mask
            x_noisy = x_aug + (injected * jax.random.normal(k_eps, (n_atoms, 3), dtype=jnp.float32)) * atom_mask

            denoised = _denoise_one(x_noisy, t_hat, params, inp, static)
            r = next_s / t_hat
            coef = jnp.power(r, _STEP_SCALE) - 1.0
            x_next = (x_noisy + coef * (x_noisy - denoised)) * atom_mask
            return x_next, None

        x_final, _ = jax.lax.scan(_diff_step, x0, (prev_levels, next_levels, step_keys))
        return x_final

    # vmap across all samples simultaneously to saturate TPU MXUs!
    return jax.vmap(_run_one_sample)(rng_keys)


# ---------------------------------------------------------------------------
# Mol-1 Confidence Head (4 wide C_z=448 Pairformer blocks + PDE/PAE/pLDDT)
# ---------------------------------------------------------------------------


def run_mol1_confidence(
    params: dict[str, Any],
    inp: dict[str, jax.Array],
    target_feat: jax.Array,
    trunk_pair: jax.Array,
    trunk_single: jax.Array,
    coords: jax.Array,  # [T*24, 3] FP32
    *,
    pair_dtype: jnp.dtype = jnp.bfloat16,
) -> tuple[jax.Array, jax.Array, jax.Array, jax.Array]:
    """Run Mol-1 Confidence Head for one sample.

    Returns ``(pae [T,T], tm_global [T,T], tm_chain [T,T], plddt [T*24])`` in FP32.
    """
    cw = params["confidence"]
    dt = cw["left_tf"].dtype
    seq_mask = inp["seq_mask"]
    pair_mask = seq_mask[:, None] * seq_mask[None, :]
    t_len = int(seq_mask.shape[0])

    # Gather representative pseudo-beta coordinates
    pb = coords[inp["pb_idx"]] * inp["pb_mask"][:, None]  # [T, 3]
    diff = pb[:, None, :] - pb[None, :, :]
    sq = jnp.sum(jnp.square(diff), axis=-1)  # [T, T]

    # Left/right target_feat embedding: CRITICAL pair[i, j] += left[j] + right[i]!
    left = _dot(target_feat, cw["left_tf"], out_dtype=jnp.float32)    # [T, 448]
    right = _dot(target_feat, cw["right_tf"], out_dtype=jnp.float32)  # [T, 448]
    pair = trunk_pair.astype(jnp.float32) + left[None, :, :] + right[:, None, :]

    # 39 distance bins (3.25..50.75 A, step 1.25 A, strict inequalities; sq <= 10.5625 adds nothing)
    lo = 3.25 + 1.25 * jnp.arange(39, dtype=jnp.float32)
    lower = jnp.square(lo)
    upper = jnp.where(jnp.arange(39) < 38, jnp.square(lo + 1.25), 1e8)
    in_bin = (sq[..., None] > lower[None, None, :]) & (sq[..., None] < upper[None, None, :])
    dgram_emb = jnp.matmul(in_bin.astype(dt), cw["dgram_w"], preferred_element_type=jnp.float32)
    pair = pair + dgram_emb * pair_mask[..., None]

    # Continuous distance projection (present in Mol-1)
    if cw["dist_w"] is not None:
        pair = pair + jnp.sqrt(sq + 1e-10)[..., None] * cw["dist_w"].astype(jnp.float32)

    pair = pair.astype(pair_dtype)

    # CRITICAL Mol-1 input_single_norm clamps single to [-512, 512] before LN!
    single = trunk_single.astype(jnp.float32)
    if cw["in_s_s"] is not None:
        single = _layer_norm(jnp.clip(single, -512.0, 512.0), cw["in_s_s"], cw["in_s_b"], out_dtype=jnp.float32)

    scan_w = cw["blocks"]

    def _step(carry, blk):
        p_cur, s_cur = carry
        p_cur = _pair_track_step(p_cur, pair_mask, blk, has_attn=True)
        s_cur = _single_track_step(s_cur, p_cur, seq_mask, blk["single"])
        return (p_cur, s_cur), None

    (pair, single), _ = jax.lax.scan(_step, (pair, single), scan_w)

    # Readouts: compute expectations on-device in FP32 to avoid shipping [S, T, T, 64] logits D2H.
    pae_in = _layer_norm(pair, cw["pae_ln_s"], cw["pae_ln_b"], out_dtype=jnp.float32) if cw["pae_ln_s"] is not None else pair.astype(jnp.float32)
    pae_logits = jnp.matmul(pae_in, cw["pae_w"].astype(jnp.float32), preferred_element_type=jnp.float32)
    pae_probs = jax.nn.softmax(pae_logits, axis=-1)

    d_centres = (jnp.arange(64, dtype=jnp.float32) + 0.5) * (31.0 / 62.0)  # 0.25..31.75 A
    pae = jnp.sum(pae_probs * d_centres[None, None, :], axis=-1) * pair_mask
    tm_global = jnp.sum(pae_probs * inp["tm_global_tab"][None, None, :], axis=-1)

    chain_of = inp["chain_of"]  # [T] int32 (-1 for unchained/masked)
    safe_c = jnp.maximum(chain_of, 0)
    chain_valid = (chain_of[:, None] >= 0) & (chain_of[None, :] >= 0)
    pair_tm_tab = inp["tm_chain_tab"][safe_c[:, None], safe_c[None, :]]  # [T, T, 64]
    tm_chain = jnp.where(chain_valid, jnp.sum(pae_probs * pair_tm_tab, axis=-1), 0.0)

    plddt_in = _layer_norm(single, cw["plddt_ln_s"], cw["plddt_ln_b"], out_dtype=jnp.float32) if cw["plddt_ln_s"] is not None else single
    plddt_w = cw["plddt_w"].astype(jnp.float32).reshape((single.shape[-1], 24 * 50))
    plddt_logits = jnp.matmul(plddt_in, plddt_w, preferred_element_type=jnp.float32).reshape((t_len, 24, 50))
    plddt_centres = (jnp.arange(50, dtype=jnp.float32) + 0.5) / 50.0
    plddt = (jnp.sum(jax.nn.softmax(plddt_logits, axis=-1) * plddt_centres[None, None, :], axis=-1) * 100.0).reshape((t_len * 24,))
    return pae, tm_global, tm_chain, plddt


def run_mol1_full(
    params: dict[str, Any],
    inp: dict[str, jax.Array],
    *,
    rng_keys: jax.Array,
    steps: int = 200,
    pair_dtype: jnp.dtype = jnp.bfloat16,
) -> dict[str, jax.Array]:
    """End-to-end Mol-1 forward pass (trunk -> vmap diffusion -> sequential confidence)."""
    target_feat, trunk_pair, trunk_single, dgram_logits = run_mol1_trunk(params, inp, pair_dtype=pair_dtype)
    seq_mask = inp["seq_mask"]
    pair_mask = seq_mask[:, None] * seq_mask[None, :]
    dgram_probs = jax.nn.softmax(dgram_logits, axis=-1)
    bin_idx = jnp.arange(dgram_logits.shape[-1], dtype=jnp.int32)[None, None, :]
    contact_probs = jnp.sum(
        jnp.where(bin_idx < inp["contact_bins"][..., None], dgram_probs, 0.0), axis=-1
    ) * pair_mask

    coords = run_mol1_diffusion_samples(
        params,
        inp,
        target_feat,
        trunk_pair,
        trunk_single,
        rng_keys=rng_keys,
        steps=steps,
        pair_dtype=pair_dtype,
    )
    # Run confidence head sequentially across samples via lax.map so peak HBM holds
    # only 1x wide C_z=448 pair tensor instead of n_samples x C_z=448.
    pae, tm_global, tm_chain, plddt = jax.lax.map(
        lambda c: run_mol1_confidence(params, inp, target_feat, trunk_pair, trunk_single, c, pair_dtype=pair_dtype),
        coords,
    )
    return {
        "coords": coords,                # [S, T*24, 3]
        "pae": pae,                      # [S, T, T]
        "tm_global": tm_global,          # [S, T, T]
        "tm_chain": tm_chain,            # [S, T, T]
        "plddt": plddt,                  # [S, T*24]
        "contact_probs": contact_probs,  # [T, T]
    }
