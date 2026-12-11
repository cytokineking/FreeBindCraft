#!/usr/bin/env python3
"""Stage B2 Microbenchmark Gate: Batched AF2 Validation (jax.vmap + in-XLA fori_loop).

Standalone, non-invasive microbenchmark (does NOT alter production bindcraft.py or
functions/cuda_utils.py). Spawns isolated fresh-process workers per (shape, mode, B)
cell with dedicated per-cell JAX compilation cache directories so cold compile,
warm XLA disk-cache deserialization, steady-state throughput, isolated peak
allocator memory, 2->1 tail overhead, and strict numerical/filter parity are
measured cleanly.

Modes benchmarked per (shape, complex_ptm | monomer_ptm):
  - 1_pyloop   : stock ColabDesign model.predict(num_recycles=3) reference
  - 1_foriloop : single-XLA jax.lax.fori_loop over all 4 forwards (free B=1 win)
  - B2/4/8_vmap: jax.jit(jax.vmap(fori_loop)) across candidate sequences (Axis 1)
  - M2_models  : jax.jit(jax.vmap) across [params_m1, params_m2] (monomer only, Axis 2)
  - tail_2to1  : direct timing & parity of 1 surviving candidate padded B=2 vs unpadded B=1

Uses pinned cuEquivariance 0.14.0's native registered batching rule on CUDA and
MetalJAX's native sequential FFI lane batching on Apple Silicon (zero monkeypatches).
"""
from __future__ import annotations

import argparse
import csv
import datetime
import json
import math
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
import time
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import bindcraft_stdlib

_dw = bindcraft_stdlib.load_stdlib_module(
    "_bench_val_design_workers",
    os.path.join("functions", "design_workers.py"),
    repo_root=str(ROOT),
)
_tel = bindcraft_stdlib.load_stdlib_module(
    "_bench_val_telemetry_utils",
    os.path.join("functions", "telemetry_utils.py"),
    repo_root=str(ROOT),
)
_scaling = bindcraft_stdlib.load_stdlib_module(
    "_bench_val_scaling_helpers",
    os.path.join("scripts", "bench_af2_scaling.py"),
    repo_root=str(ROOT),
)

AA_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"

PARITY_TOLERANCES = {
    "pLDDT": 0.01,
    "pTM": 0.01,
    "i_pTM": 0.01,
    "pAE": 0.01,
    "i_pAE": 0.01,
    "ipSAE": 0.02,
    "ca_rmsd": 0.25,
    "kabsch_ca_rmsd": 0.25,
    "target_aligned_binder_rmsd": 0.25,
}

VAL_SHAPES_CORE: list[dict[str, Any]] = [
    {"id": "mono_70",       "mode": "monomer", "L_t": 0,   "L_b": 70,  "bs": [1, 2, 4, 8]},
    {"id": "mono_150",      "mode": "monomer", "L_t": 0,   "L_b": 150, "bs": [1, 2, 4, 8]},
    {"id": "cplx_146",      "mode": "complex", "L_t": 76,  "L_b": 70,  "bs": [1, 2, 4, 8]},
    {"id": "cplx_147_odd",  "mode": "complex", "L_t": 77,  "L_b": 70,  "bs": [1, 2, 4]},
    {"id": "pdl1_real_218", "mode": "complex", "L_t": 115, "L_b": 103, "bs": [1, 2], "real_fixture": "pdl1_103"},
    {"id": "cplx_224",      "mode": "complex", "L_t": 174, "L_b": 50,  "bs": [1, 2, 4, 8]},
    {"id": "cplx_406",      "mode": "complex", "L_t": 256, "L_b": 150, "bs": [1, 2, 4]},
    {"id": "cplx_512",      "mode": "complex", "L_t": 416, "L_b": 96,  "bs": [1, 2, 4]},
    {"id": "cplx_768",      "mode": "complex", "L_t": 672, "L_b": 96,  "bs": [1, 2]},
]

VAL_SHAPES_QUICK: list[dict[str, Any]] = [
    {"id": "mono_70",       "mode": "monomer", "L_t": 0,   "L_b": 70,  "bs": [1, 2, 4]},
    {"id": "cplx_146",      "mode": "complex", "L_t": 76,  "L_b": 70,  "bs": [1, 2, 4]},
    {"id": "pdl1_real_218", "mode": "complex", "L_t": 115, "L_b": 103, "bs": [1, 2], "real_fixture": "pdl1_103"},
    {"id": "cplx_406",      "mode": "complex", "L_t": 256, "L_b": 150, "bs": [1, 2]},
]


def _load_real_pdl1_fixture(length: int = 103) -> tuple[str, list[str]]:
    """Load real PDL1 target PDB and archived high-confidence binder sequences of `length`."""
    target_pdb = ROOT / "example" / "PDL1.pdb"
    stats_csv = ROOT / "performance_data" / "pdl1_miniprotein" / "pdl1_final_design_stats_freebindcraft.csv"
    if not target_pdb.is_file() or not stats_csv.is_file():
        raise FileNotFoundError(f"Missing real PDL1 fixture assets: {target_pdb} / {stats_csv}")
    seqs: list[str] = []
    seen: set[str] = set()
    with stats_csv.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            try:
                if int(row.get("Length", 0)) != length:
                    continue
            except (TypeError, ValueError):
                continue
            seq = (row.get("Sequence") or "").strip().upper()
            if len(seq) == length and seq not in seen:
                seen.add(seq)
                seqs.append(seq)
    if not seqs:
        raise RuntimeError(f"No real PDL1 sequences of length {length} found in {stats_csv}")
    return str(target_pdb), seqs


def _deterministic_sequences(length: int, count: int, seed: int = 12345) -> list[str]:
    """Generate deterministic helix-like realistic binder sequences of exact length."""
    motifs = ["AEAAK", "ELAAK", "DLEAK", "QKAEL", "KLEAQ", "EALKK", "DLAEK", "REAAK"]
    seqs: list[str] = []
    for idx in range(count):
        state = (seed + idx * 2654435761) & 0xFFFFFFFF
        chars = ["M"]
        while len(chars) < length:
            state = (1664525 * state + 1013904223) & 0xFFFFFFFF
            m = motifs[state % len(motifs)]
            chars.extend(list(m))
        out = chars[:length]
        pos = 1 + (idx % max(1, length - 2))
        out[pos] = AA_ALPHABET[(idx * 7 + 3) % len(AA_ALPHABET)]
        seqs.append("".join(out))
    return seqs


def _eval_production_gates(stats: dict[str, Any], model_idx_1based: int, mode: str, filters: dict[str, Any]) -> bool:
    """Evaluate production AF2 gates (complex or monomer) using exact 2-decimal rounding."""
    if mode == "complex":
        checks = [
            (f"{model_idx_1based}_pLDDT", "pLDDT", True),
            (f"{model_idx_1based}_pTM", "pTM", True),
            (f"{model_idx_1based}_i_pTM", "i_pTM", True),
            (f"{model_idx_1based}_pAE", "pAE", False),
            (f"{model_idx_1based}_i_pAE", "i_pAE", False),
        ]
    else:
        checks = [
            (f"{model_idx_1based}_Binder_pLDDT", "pLDDT", True),
            (f"{model_idx_1based}_Binder_pTM", "pTM", True),
            (f"{model_idx_1based}_Binder_pAE", "pAE", False),
        ]
    for fname, skey, default_higher in checks:
        cfg = filters.get(fname, {})
        thr = cfg.get("threshold")
        if thr is None:
            continue
        higher = cfg.get("higher", default_higher)
        raw_val = stats.get(skey)
        if raw_val is None or isinstance(raw_val, bool):
            return False
        fval = float(raw_val)
        if not math.isfinite(fval):
            return False
        val = round(fval, 2)  # Production predict_binder_complex / predict_binder_alone round to 2 decimals.
        if higher and val < float(thr):
            return False
        if (not higher) and val > float(thr):
            return False
    return True


def _is_finite_number(val: Any) -> bool:
    if val is None or isinstance(val, bool):
        return False
    try:
        return math.isfinite(float(val))
    except (TypeError, ValueError):
        return False


def _kabsch_align(p_arr, q_arr):
    """Return optimal proper rotation R (3x3) and centroids (c_p, c_q) aligning p_arr onto q_arr."""
    import numpy as np

    cp = p_arr.mean(axis=0)
    cq = q_arr.mean(axis=0)
    pc = p_arr - cp
    qc = q_arr - cq
    h_mat = pc.T @ qc
    u_mat, _, vt_mat = np.linalg.svd(h_mat)
    det_sign = 1.0 if np.linalg.det(vt_mat.T @ u_mat.T) >= 0.0 else -1.0
    rot = vt_mat.T @ np.diag([1.0, 1.0, det_sign]) @ u_mat.T
    return rot, cp, cq


def _kabsch_rmsd(p_arr, q_arr) -> float:
    import numpy as np

    rot, cp, cq = _kabsch_align(p_arr, q_arr)
    p_aln = (p_arr - cp) @ rot.T + cq
    return float(np.sqrt(np.mean(np.sum((p_aln - q_arr) ** 2, axis=-1))))


def _target_aligned_binder_rmsd(p_arr, q_arr, target_len: int) -> float:
    import numpy as np

    rot, cp, cq = _kabsch_align(p_arr[:target_len], q_arr[:target_len])
    pb_aln = (p_arr[target_len:] - cp) @ rot.T + cq
    return float(np.sqrt(np.mean(np.sum((pb_aln - q_arr[target_len:]) ** 2, axis=-1))))


def _compare_parity(
    ref_list: list[dict[str, Any]],
    test_list: list[dict[str, Any]],
    *,
    mode: str,
    expected_N: int,
    filters: dict[str, Any],
    target_len: int = 0,
    strict_undetermined_coords: bool = True,
) -> dict[str, Any]:
    """Strict parity check: equal IDs/shapes, finite metrics, explicit tolerances, production gates."""
    import numpy as np

    failures: list[str] = []
    if not ref_list or not test_list:
        return {"passed": False, "checked": 0, "failures": ["empty_reference_or_test_list"]}
    if len(ref_list) != len(test_list):
        failures.append(f"length_mismatch:ref={len(ref_list)}!=test={len(test_list)}")

    ref_by_key = {(int(r["cand_id"]), int(r["model_idx"])): r for r in ref_list if "cand_id" in r and "model_idx" in r}
    test_by_key = {(int(t["cand_id"]), int(t["model_idx"])): t for t in test_list if "cand_id" in t and "model_idx" in t}
    if len(ref_by_key) != len(ref_list) or len(test_by_key) != len(test_list):
        failures.append("missing_or_duplicate_cand_model_ids")
    if set(ref_by_key.keys()) != set(test_by_key.keys()):
        failures.append("candidate_model_id_set_mismatch")

    applicable_keys = (
        ("pLDDT", "pTM", "i_pTM", "pAE", "i_pAE", "ipSAE")
        if mode == "complex"
        else ("pLDDT", "pTM", "pAE")
    )
    has_target_split = mode == "complex" and 0 < int(target_len) < int(expected_N)
    coord_keys = ("ca_rmsd", "kabsch_ca_rmsd", "target_aligned_binder_rmsd") if has_target_split else ("ca_rmsd", "kabsch_ca_rmsd")
    max_d: dict[str, float] = {k: 0.0 for k in (*applicable_keys, *coord_keys)}
    max_d_determined: dict[str, float] = {k: 0.0 for k in coord_keys}
    determined_checked = 0
    gate_matches = 0
    checked = 0

    for key in sorted(set(ref_by_key.keys()) & set(test_by_key.keys())):
        r, t = ref_by_key[key], test_by_key[key]
        checked += 1
        for mkey in applicable_keys:
            rv, tv = r.get(mkey), t.get(mkey)
            if not (_is_finite_number(rv) and _is_finite_number(tv)):
                failures.append(f"nonfinite_metric:{key}:{mkey}:ref={rv!r},test={tv!r}")
                continue
            diff = abs(float(rv) - float(tv))
            max_d[mkey] = max(max_d[mkey], diff)

        ref_plddt = float(r["pLDDT"]) if _is_finite_number(r.get("pLDDT")) else 0.0
        ref_iptm = float(r["i_pTM"]) if (mode == "complex" and _is_finite_number(r.get("i_pTM"))) else 1.0
        is_determined = (ref_plddt >= 0.70) and (mode != "complex" or ref_iptm >= 0.50)

        rc, tc = r.get("ca_xyz"), t.get("ca_xyz")
        if (
            not isinstance(rc, list)
            or not isinstance(tc, list)
            or len(rc) != expected_N
            or len(tc) != expected_N
        ):
            failures.append(
                f"ca_xyz_shape_mismatch:{key}:ref={len(rc) if isinstance(rc, list) else None},"
                f"test={len(tc) if isinstance(tc, list) else None},expected={expected_N}"
            )
        else:
            p_arr = np.asarray(rc, dtype=np.float64)
            q_arr = np.asarray(tc, dtype=np.float64)
            if p_arr.shape != (expected_N, 3) or q_arr.shape != (expected_N, 3) or not (np.all(np.isfinite(p_arr)) and np.all(np.isfinite(q_arr))):
                failures.append(f"nonfinite_ca_xyz:{key}")
            else:
                rmsd = float(np.sqrt(np.mean(np.sum((p_arr - q_arr) ** 2, axis=-1))))
                k_rmsd = _kabsch_rmsd(p_arr, q_arr)
                max_d["ca_rmsd"] = max(max_d["ca_rmsd"], rmsd)
                max_d["kabsch_ca_rmsd"] = max(max_d["kabsch_ca_rmsd"], k_rmsd)
                if has_target_split:
                    tb_rmsd = _target_aligned_binder_rmsd(p_arr, q_arr, int(target_len))
                    max_d["target_aligned_binder_rmsd"] = max(max_d["target_aligned_binder_rmsd"], tb_rmsd)
                if is_determined:
                    determined_checked += 1
                    max_d_determined["ca_rmsd"] = max(max_d_determined["ca_rmsd"], rmsd)
                    max_d_determined["kabsch_ca_rmsd"] = max(max_d_determined["kabsch_ca_rmsd"], k_rmsd)
                    if has_target_split:
                        max_d_determined["target_aligned_binder_rmsd"] = max(
                            max_d_determined["target_aligned_binder_rmsd"], tb_rmsd
                        )

        model_1based = int(key[1]) + 1
        g_ref = _eval_production_gates(r, model_1based, mode, filters)
        g_tst = _eval_production_gates(t, model_1based, mode, filters)
        if g_ref == g_tst:
            gate_matches += 1
        else:
            failures.append(f"gate_mismatch:{key}:ref={g_ref},test={g_tst}")

    if checked == 0:
        failures.append("zero_checked_pairs")

    for mkey in applicable_keys:
        val = max_d[mkey]
        tol = PARITY_TOLERANCES.get(mkey)
        if tol is not None and val > tol:
            failures.append(f"tolerance_exceeded:{mkey}:{val:.6f}>{tol}")

    # Monomers lack a template coordinate frame, so Kabsch-aligned RMSD is the coordinate gate.
    # Complexes gate both raw Cα RMSD and target-aligned binder RMSD on determined folds
    # (and on all folds when strict_undetermined_coords=True).
    if mode == "monomer":
        tol = PARITY_TOLERANCES["kabsch_ca_rmsd"]
        if max_d["kabsch_ca_rmsd"] > tol:
            failures.append(f"tolerance_exceeded:kabsch_ca_rmsd:{max_d['kabsch_ca_rmsd']:.6f}>{tol}")
    else:
        coord_source = max_d if (strict_undetermined_coords or determined_checked == 0) else max_d_determined
        for ckey in ("ca_rmsd", "target_aligned_binder_rmsd"):
            if ckey in coord_source:
                tol = PARITY_TOLERANCES[ckey]
                if coord_source[ckey] > tol:
                    failures.append(f"tolerance_exceeded:{ckey}:{coord_source[ckey]:.6f}>{tol}")

    gate_rate = round(gate_matches / checked, 4) if checked > 0 else 0.0
    if gate_rate != 1.0:
        failures.append(f"gate_match_rate:{gate_rate}")

    out: dict[str, Any] = {
        "passed": len(failures) == 0,
        "checked": checked,
        "determined_checked": determined_checked,
        "gate_match_rate": gate_rate,
        **{f"max_abs_d_{k}": round(v, 6) for k, v in max_d.items()},
        "failures": failures[:20],
    }
    if determined_checked > 0:
        for ckey, cval in max_d_determined.items():
            out[f"max_abs_d_determined_{ckey}"] = round(cval, 6)
    return out


# =============================================================================
# ISOLATED WORKER ENTRYPOINT
# =============================================================================
def _run_val_worker(spec_path: str) -> int:
    spec = json.loads(Path(spec_path).read_text(encoding="utf-8"))
    out_json = Path(spec["out_json"])
    mode = str(spec["mode"])  # "complex" or "monomer"
    variant = str(spec["variant"])  # "pyloop", "foriloop", "vmap_seq", "vmap_models", "tail_2to1"
    B = int(spec["B"])
    L_t = int(spec["L_t"])
    L_b = int(spec["L_b"])
    num_recycles = int(spec["num_recycles"])
    sequences: list[str] = list(spec["sequences"])
    target_pdb = spec.get("target_pdb")
    passes = int(spec.get("passes", 3))
    warm_only = bool(spec.get("warm_only", False))
    model_indices = [int(m) for m in spec.get("model_indices", [0, 1])]
    val_seed = int(spec.get("seed", 0))

    try:
        import jax
        import jax.numpy as jnp
        import numpy as np
        from functions import check_jax_gpu, load_af2_models, perform_advanced_settings_check
        from functions.colabdesign_utils import (
            ValidationModelRuntime,
            _build_initial_recycle_state,
            _normalize_carry_prev,
            _normalize_device_inputs,
        )
        from functions.ipsae_utils import calculate_ipsae

        active_kernels = check_jax_gpu() or {}
        backend_name = jax.default_backend().lower()
        active_flash_backend = None
        vmap_mode = "unknown"
        if backend_name in ("gpu", "cuda"):
            try:
                from functions import cuda_utils
                active_flash_backend = getattr(cuda_utils, "_CUDA_ACTIVE_FLASH_BACKEND", None)
            except Exception:
                pass
            vmap_mode = f"cuda_native_{active_flash_backend or 'stock'}"
        elif backend_name == "metal":
            active_flash_backend = (
                "metal_flash_tri_attn"
                if (active_kernels.get("flash_attn") or active_kernels.get("flash_tri_attn"))
                else "metal_stock"
            )
            vmap_mode = "metal_ffi_sequential"

        adv = perform_advanced_settings_check(
            json.loads((ROOT / "settings_advanced" / "default_4stage_multimer.json").read_text(encoding="utf-8")),
            str(ROOT),
        )
        adv["num_recycles_validation"] = num_recycles
        params_dir = spec.get("af_params_dir") or os.environ.get("AF2_PARAMS_DIR")
        if not params_dir:
            if (ROOT / "params").is_dir():
                params_dir = str(ROOT / "params")
            elif (ROOT.parent.parent / "params").is_dir():
                params_dir = str(ROOT.parent.parent / "params")
            else:
                params_dir = str(ROOT / "params")
        adv["af_params_dir"] = str(params_dir)
        use_initial_guess = bool(adv.get("predict_initial_guess", False))
        use_bigbang = bool(adv.get("predict_bigbang", False))
        if use_initial_guess or use_bigbang:
            raise RuntimeError(
                "Stage B2 microbenchmark requires shipped zero-initialization validation settings "
                "(predict_initial_guess=False, predict_bigbang=False); initial_guess/bigbang require an A/B trajectory."
            )
        _, _, multimer_val = load_af2_models(adv["use_multimer_design"])

        val_rt = ValidationModelRuntime()
        if mode == "complex":
            model = val_rt.get_complex_model(str(target_pdb), "A", str(target_pdb), L_b, adv, multimer_val)
        else:
            model = val_rt.get_binder_model(L_b, adv, multimer_val)

        # Configure identical prediction opt/args as ColabDesign's predict().
        model.set_opt(hard=True, soft=False, temp=1.0, dropout=False, pssm_hard=True)
        model.set_args(shuffle_first=False)

        L_total = int(model._inputs["residue_index"].shape[0])
        target_len = int(getattr(model, "_target_len", 0))
        binder_len = int(getattr(model, "_binder_len", L_b))
        dev = jax.devices()[0]

        def _to_jnp(x):
            if isinstance(x, np.ndarray):
                return jax.device_put(jnp.asarray(x), dev)
            return x

        # Populate sequence params first so model._inputs["bias"] reflects exact
        # post-set_seq state matching model.predict(seq=s, bias=None).
        cand_seq_params_list = []
        for s in sequences:
            model.set_seq(s)
            _normalize_device_inputs(model, dev)
            cand_seq_params_list.append(
                jax.tree_util.tree_map(
                    lambda x: jax.device_put(jnp.asarray(x, dtype=jnp.float32), dev),
                    dict(model._params),
                )
            )

        model._inputs["opt"] = model.opt
        _normalize_device_inputs(model, dev)
        base_inputs = jax.tree_util.tree_map(_to_jnp, dict(model._inputs))
        base_inputs["opt"] = jax.tree_util.tree_map(_to_jnp, dict(model._inputs["opt"]))
        base_inputs.pop("prev", None)

        init_prev, init_atom_pos = _build_initial_recycle_state(model, dev)
        if model._args.get("use_initial_atom_pos") and init_atom_pos is not None:
            base_inputs["initial_atom_pos"] = init_atom_pos

        raw_fn = model._model["fn"]
        prev_fn = model._model.get("prev_fn")

        def _extract_from_stock_aux(aux_obj: dict[str, Any], cand_id: int, model_idx: int) -> dict[str, Any]:
            log = aux_obj["log"]
            pae_raw = np.asarray(aux_obj["pae"])
            pos_arr = np.asarray(aux_obj["atom_positions"])
            rec: dict[str, Any] = {
                "cand_id": int(cand_id),
                "model_idx": int(model_idx),
                "N": int(pos_arr.shape[0]),
                "pLDDT": float(log["plddt"]),
                "pTM": float(log["ptm"]),
                "pAE": float(log["pae"]),
                "ca_xyz": pos_arr[:, 1, :].astype(np.float32).tolist(),
            }
            if mode == "complex":
                rec["i_pTM"] = float(log["i_ptm"])
                rec["i_pAE"] = float(log["i_pae"])
                rec["ipSAE"] = float(calculate_ipsae(pae_raw, target_len, binder_len)["ipSAE"])
            return rec

        def _extract_from_compiled_out(out_obj: dict[str, Any], cand_id: int, model_idx: int) -> dict[str, Any]:
            pae_raw = np.asarray(out_obj["pae"])
            pos_arr = np.asarray(out_obj["atom_positions"])
            rec: dict[str, Any] = {
                "cand_id": int(cand_id),
                "model_idx": int(model_idx),
                "N": int(pos_arr.shape[0]),
                "pLDDT": float(np.asarray(out_obj["log_plddt"])),
                "pTM": float(np.asarray(out_obj["log_ptm"])),
                "pAE": float(np.asarray(out_obj["log_pae"])),
                "ca_xyz": pos_arr[:, 1, :].astype(np.float32).tolist(),
            }
            if mode == "complex":
                rec["i_pTM"] = float(np.asarray(out_obj["log_i_ptm"]))
                rec["i_pAE"] = float(np.asarray(out_obj["log_i_pae"]))
                rec["ipSAE"] = float(calculate_ipsae(pae_raw, target_len, binder_len)["ipSAE"])
            return rec

        def _single_fori(seq_params, model_params, shared_inp, keys_arr):
            def _step_prev(i, prev_carry):
                inp = dict(shared_inp)
                inp["prev"] = prev_carry
                if prev_fn is not None:
                    next_prev = prev_fn(seq_params, model_params, inp, keys_arr[i])
                else:
                    _, aux = raw_fn(seq_params, model_params, inp, keys_arr[i])
                    next_prev = aux["prev"]
                return _normalize_carry_prev(next_prev, prev_carry)

            final_prev = jax.lax.fori_loop(0, num_recycles, _step_prev, init_prev)
            inp_last = dict(shared_inp)
            inp_last["prev"] = final_prev
            _, aux_last = raw_fn(seq_params, model_params, inp_last, keys_arr[num_recycles])
            out = {
                "log_plddt": 1.0 - aux_last["losses"]["plddt"],
                "log_ptm": aux_last["ptm"],
                "log_pae": aux_last["losses"]["pae"],
                "pae": aux_last["pae"],
                "atom_positions": aux_last["atom_positions"],
            }
            if mode == "complex":
                out["log_i_ptm"] = aux_last["i_ptm"]
                out["log_i_pae"] = aux_last["losses"]["i_pae"]
            return out

        # Draw exact sequential model.key() streams matching stock pyloop model.predict().
        cycles = num_recycles + 1
        model.set_seed(val_seed)
        base_keys = jax.device_put(
            jnp.stack(
                [jnp.stack([model.key() for _ in range(cycles)], axis=0) for _ in range(len(sequences))],
                axis=0,
            ),
            dev,
        )
        model.set_seed(val_seed + 1000)
        m2_keys = jax.device_put(
            jnp.stack(
                [
                    jnp.stack(
                        [jnp.stack([model.key() for _ in range(cycles)], axis=0) for _ in range(2)],
                        axis=0,
                    )
                    for _ in range(len(sequences))
                ],
                axis=0,
            ),
            dev,
        )
        m0_params = model._model_params[model_indices[0]]

        def _stack_batch(idxs: list[int]):
            b_params = jax.tree_util.tree_map(
                lambda *xs: jnp.stack(xs, axis=0),
                *(cand_seq_params_list[i] for i in idxs),
            )
            b_keys = jnp.stack([base_keys[i] for i in idxs], axis=0)
            return b_params, b_keys

        env_meta = {
            "active_flash_backend": active_flash_backend,
            "vmap_mode": vmap_mode,
            "use_initial_guess": use_initial_guess,
            "use_bigbang": use_bigbang,
            "xla_mem_fraction": os.environ.get("XLA_PYTHON_CLIENT_MEM_FRACTION"),
            "cuda_max_unchunked_len": os.environ.get("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN"),
            "metal_budget_mb": os.environ.get("METALJAX_MEM_BUDGET_MB"),
            "metal_sys_mb": os.environ.get("METALJAX_MEM_SYS_MB"),
            "jax_compilation_cache_dir": os.environ.get("JAX_COMPILATION_CACHE_DIR"),
            "warm_only": warm_only,
        }

        # ---- Variant 1: Stock ColabDesign Python recycle loop (B=1) ----
        if variant == "pyloop":
            t_c0 = time.monotonic()
            model.predict(seq=sequences[0], models=[model_indices[0]], num_recycles=num_recycles, verbose=False)
            jax.block_until_ready(model.aux["plddt"])
            first_call_s = time.monotonic() - t_c0

            result: dict[str, Any] = {
                "status": "ok",
                "variant": variant,
                "mode": mode,
                "B": 1,
                "L_t": target_len,
                "L_b": binder_len,
                "N": L_total,
                "num_recycles": num_recycles,
                "first_call_s": round(first_call_s, 4),
                **env_meta,
            }
            if not warm_only:
                n_par = min(8, len(sequences))
                ref_m0 = []
                model.set_seed(val_seed)
                for idx_p in range(n_par):
                    model.predict(seq=sequences[idx_p], models=[model_indices[0]], num_recycles=num_recycles, verbose=False)
                    jax.block_until_ready(model.aux["plddt"])
                    ref_m0.append(_extract_from_stock_aux(model.aux, idx_p, model_indices[0]))

                pass_times = []
                for _ in range(passes):
                    t0 = time.monotonic()
                    for idx_e in range(n_par):
                        model.predict(seq=sequences[idx_e], models=[model_indices[0]], num_recycles=num_recycles, verbose=False)
                        jax.block_until_ready(model.aux["plddt"])
                    pass_times.append((time.monotonic() - t0) / n_par)

                per_cand_s = statistics.median(pass_times)
                result.update({
                    "median_batch_s": round(per_cand_s, 6),
                    "median_per_cand_s": round(per_cand_s, 6),
                    "cands_per_s": round(1.0 / per_cand_s, 4),
                    "pass_per_cand_s": [round(x, 6) for x in pass_times],
                    "parity_outputs": ref_m0,
                })

                # For monomer, also collect exact serial 2-model reference & timing for M=2 comparison!
                if mode == "monomer" and len(model_indices) >= 2:
                    n_m2_par = min(6, len(sequences))
                    ref_2m = []
                    model.set_seed(val_seed + 1000)
                    for idx_p in range(n_m2_par):
                        for mi in model_indices[:2]:
                            model.predict(seq=sequences[idx_p], models=[mi], num_recycles=num_recycles, verbose=False)
                            jax.block_until_ready(model.aux["plddt"])
                            ref_2m.append(_extract_from_stock_aux(model.aux, idx_p, mi))
                    pair_times = []
                    for _ in range(passes):
                        t0 = time.monotonic()
                        for idx_e in range(n_m2_par):
                            for mi in model_indices[:2]:
                                model.predict(seq=sequences[idx_e], models=[mi], num_recycles=num_recycles, verbose=False)
                                jax.block_until_ready(model.aux["plddt"])
                        pair_times.append((time.monotonic() - t0) / n_m2_par)
                    result["median_serial_2model_s"] = round(statistics.median(pair_times), 6)
                    result["parity_outputs_2model"] = ref_2m

            result["mem_post"] = _tel.sample_worker_memory()

        # ---- Variant 2: Single-XLA in-XLA fori_loop (B=1) ----
        elif variant == "foriloop":
            jit_fori = jax.jit(_single_fori)
            t_c0 = time.monotonic()
            out0 = jit_fori(cand_seq_params_list[0], m0_params, base_inputs, base_keys[0])
            jax.block_until_ready(out0["log_plddt"])
            first_call_s = time.monotonic() - t_c0

            result = {
                "status": "ok",
                "variant": variant,
                "mode": mode,
                "B": 1,
                "L_t": target_len,
                "L_b": binder_len,
                "N": L_total,
                "num_recycles": num_recycles,
                "first_call_s": round(first_call_s, 4),
                **env_meta,
            }
            if not warm_only:
                n_par = min(8, len(sequences))
                parity_outputs = []
                for idx_p in range(n_par):
                    o = jit_fori(cand_seq_params_list[idx_p], m0_params, base_inputs, base_keys[idx_p])
                    jax.block_until_ready(o["log_plddt"])
                    parity_outputs.append(_extract_from_compiled_out(o, idx_p, model_indices[0]))

                pass_times = []
                for _ in range(passes):
                    t0 = time.monotonic()
                    for idx_e in range(n_par):
                        o = jit_fori(cand_seq_params_list[idx_e], m0_params, base_inputs, base_keys[idx_e])
                        jax.block_until_ready(o["log_plddt"])
                    pass_times.append((time.monotonic() - t0) / n_par)

                per_cand_s = statistics.median(pass_times)
                result.update({
                    "median_batch_s": round(per_cand_s, 6),
                    "median_per_cand_s": round(per_cand_s, 6),
                    "cands_per_s": round(1.0 / per_cand_s, 4),
                    "pass_per_cand_s": [round(x, 6) for x in pass_times],
                    "parity_outputs": parity_outputs,
                })
            result["mem_post"] = _tel.sample_worker_memory()

        # ---- Variant 3: Axis-1 Across-Sequence jax.jit(jax.vmap(fori_loop)) ----
        elif variant == "vmap_seq":
            vmap_fn = jax.jit(jax.vmap(_single_fori, in_axes=(0, None, None, 0)))
            bp0, bk0 = _stack_batch([j % len(sequences) for j in range(B)])
            t_c0 = time.monotonic()
            out0 = vmap_fn(bp0, m0_params, base_inputs, bk0)
            jax.block_until_ready(out0["log_plddt"])
            first_call_s = time.monotonic() - t_c0

            result = {
                "status": "ok",
                "variant": variant,
                "mode": mode,
                "B": B,
                "L_t": target_len,
                "L_b": binder_len,
                "N": L_total,
                "num_recycles": num_recycles,
                "first_call_s": round(first_call_s, 4),
                **env_meta,
            }
            if not warm_only:
                parity_outputs = []
                n_par = min(8, len(sequences))
                for start in range(0, n_par, B):
                    idxs = [(start + j) % len(sequences) for j in range(B)]
                    bp, bk = _stack_batch(idxs)
                    ob = vmap_fn(bp, m0_params, base_inputs, bk)
                    jax.block_until_ready(ob["log_plddt"])
                    for lane in range(min(B, n_par - start)):
                        lane_aux = {k: v[lane] for k, v in ob.items()}
                        parity_outputs.append(_extract_from_compiled_out(lane_aux, start + lane, model_indices[0]))

                n_batches = max(2, 8 // B)
                batch_times = []
                for _ in range(passes):
                    t0 = time.monotonic()
                    for b_i in range(n_batches):
                        idxs = [(b_i * B + j) % len(sequences) for j in range(B)]
                        bp, bk = _stack_batch(idxs)
                        ob = vmap_fn(bp, m0_params, base_inputs, bk)
                        jax.block_until_ready(ob["log_plddt"])
                    batch_times.append((time.monotonic() - t0) / n_batches)

                med_batch_s = statistics.median(batch_times)
                per_cand_s = med_batch_s / B
                result.update({
                    "median_batch_s": round(med_batch_s, 6),
                    "median_per_cand_s": round(per_cand_s, 6),
                    "cands_per_s": round(1.0 / per_cand_s, 4),
                    "pass_batch_s": [round(x, 6) for x in batch_times],
                    "parity_outputs": parity_outputs,
                })
            result["mem_post"] = _tel.sample_worker_memory()

        # ---- Variant 4: Axis-2 Across-Models (Monomer only: 1 seq x 2 models) ----
        elif variant == "vmap_models":
            stacked_m_params = jax.tree_util.tree_map(
                lambda a, b: jnp.stack([a, b], axis=0),
                model._model_params[model_indices[0]],
                model._model_params[model_indices[1]],
            )
            vmap_m = jax.jit(jax.vmap(_single_fori, in_axes=(None, 0, None, 0)))
            t_c0 = time.monotonic()
            out0 = vmap_m(cand_seq_params_list[0], stacked_m_params, base_inputs, m2_keys[0])
            jax.block_until_ready(out0["log_plddt"])
            first_call_s = time.monotonic() - t_c0

            result = {
                "status": "ok",
                "variant": variant,
                "mode": mode,
                "B": 1,
                "M_models": 2,
                "L_t": target_len,
                "L_b": binder_len,
                "N": L_total,
                "num_recycles": num_recycles,
                "first_call_s": round(first_call_s, 4),
                **env_meta,
            }
            if not warm_only:
                n_eval = min(6, len(sequences))
                parity_outputs = []
                for idx_p in range(n_eval):
                    o = vmap_m(cand_seq_params_list[idx_p], stacked_m_params, base_inputs, m2_keys[idx_p])
                    jax.block_until_ready(o["log_plddt"])
                    for lane, mi in enumerate(model_indices[:2]):
                        lane_aux = {k: v[lane] for k, v in o.items()}
                        parity_outputs.append(_extract_from_compiled_out(lane_aux, idx_p, mi))

                pass_times = []
                for _ in range(passes):
                    t0 = time.monotonic()
                    for idx_e in range(n_eval):
                        o = vmap_m(cand_seq_params_list[idx_e], stacked_m_params, base_inputs, m2_keys[idx_e])
                        jax.block_until_ready(o["log_plddt"])
                    pass_times.append((time.monotonic() - t0) / n_eval)

                med_pair_s = statistics.median(pass_times)
                result.update({
                    "median_2model_s": round(med_pair_s, 6),
                    "median_per_model_s": round(med_pair_s / 2.0, 6),
                    "pass_2model_s": [round(x, 6) for x in pass_times],
                    "parity_outputs": parity_outputs,
                })
            result["mem_post"] = _tel.sample_worker_memory()

        # ---- Variant 5: 2->1 Surviving-Tail Comparison (padded B=2 vs unpadded B=1) ----
        elif variant == "tail_2to1":
            jit_b1 = jax.jit(_single_fori)
            vmap_b2 = jax.jit(jax.vmap(_single_fori, in_axes=(0, None, None, 0)))

            # Warm up both executables on the exact same surviving candidate (index 0, dummy index 1).
            t_c1 = time.monotonic()
            o1_w = jit_b1(cand_seq_params_list[0], m0_params, base_inputs, base_keys[0])
            jax.block_until_ready(o1_w["log_plddt"])
            b1_first_s = time.monotonic() - t_c1

            bp_tail, bk_tail = _stack_batch([0, 1 % len(sequences)])
            t_c2 = time.monotonic()
            o2_w = vmap_b2(bp_tail, m0_params, base_inputs, bk_tail)
            jax.block_until_ready(o2_w["log_plddt"])
            b2_first_s = time.monotonic() - t_c2

            b1_times = []
            b2_times = []
            n_reps = max(3, passes * 2)
            for _ in range(n_reps):
                t0 = time.monotonic()
                o1 = jit_b1(cand_seq_params_list[0], m0_params, base_inputs, base_keys[0])
                jax.block_until_ready(o1["log_plddt"])
                b1_times.append(time.monotonic() - t0)

                t0 = time.monotonic()
                o2 = vmap_b2(bp_tail, m0_params, base_inputs, bk_tail)
                jax.block_until_ready(o2["log_plddt"])
                b2_times.append(time.monotonic() - t0)

            b1_med = statistics.median(b1_times)
            b2_med = statistics.median(b2_times)
            lane0_aux = {k: v[0] for k, v in o2.items()}
            result = {
                "status": "ok",
                "variant": variant,
                "mode": mode,
                "B": 2,
                "L_t": target_len,
                "L_b": binder_len,
                "N": L_total,
                "num_recycles": num_recycles,
                "unpadded_b1_first_s": round(b1_first_s, 4),
                "padded_b2_first_s": round(b2_first_s, 4),
                "unpadded_b1_tail_s": round(b1_med, 6),
                "padded_b2_tail_s": round(b2_med, 6),
                "padded_vs_unpadded_ratio": round(b2_med / b1_med, 4) if b1_med > 0 else None,
                "parity_unpadded_b1": [_extract_from_compiled_out(o1, 0, model_indices[0])],
                "parity_padded_b2_lane0": [_extract_from_compiled_out(lane0_aux, 0, model_indices[0])],
                "mem_post": _tel.sample_worker_memory(),
                **env_meta,
            }
        else:
            raise ValueError(f"Unknown variant: {variant}")

        _scaling._atomic_write_json(out_json, result)
        return 0
    except Exception as exc:
        err = {"status": "error", "variant": variant, "mode": mode, "B": B, "error": f"{type(exc).__name__}: {exc}"}
        _scaling._atomic_write_json(out_json, err)
        raise


def _strip_coords(rec: dict[str, Any]) -> dict[str, Any]:
    """Drop bulky ca_xyz coordinate arrays after parity comparison so JSON summaries stay tiny."""
    clean = dict(rec)
    for k_list in ("parity_outputs", "parity_outputs_2model", "parity_unpadded_b1", "parity_padded_b2_lane0"):
        if k_list in clean and isinstance(clean[k_list], list):
            clean[k_list] = [
                {k: v for k, v in row.items() if k != "ca_xyz"}
                for row in clean[k_list]
            ]
    return clean


def _run_coordinator(args: argparse.Namespace) -> int:
    out_dir = Path(args.out).resolve()
    cells_dir = out_dir / "cells"
    fixtures_dir = out_dir / "fixtures"
    work_dir = out_dir / "work"
    for d in (cells_dir, fixtures_dir, work_dir):
        d.mkdir(parents=True, exist_ok=True)

    platform_mode = args.platform
    if platform_mode == "auto":
        platform_mode = "metal" if sys.platform == "darwin" else "cuda"
    memory_cap = (
        float(args.gpu_memory_cap)
        if args.gpu_memory_cap is not None
        else _dw.resolve_effective_gpu_memory_cap("auto", platform_name=platform_mode)
    )
    pinned_gpu = _scaling._select_pinned_gpu(platform_mode, args.gpu_id)
    if pinned_gpu is None:
        print(f"Error: no visible {platform_mode} GPU matched --gpu-id={args.gpu_id!r}.", file=sys.stderr)
        return 2

    measure_warm_cache = (platform_mode == "cuda") if args.measure_warm_cache is None else bool(args.measure_warm_cache)

    shapes = VAL_SHAPES_QUICK if args.profile == "quick" else VAL_SHAPES_CORE
    if args.shapes:
        wanted = {x.strip() for x in args.shapes.split(",") if x.strip()}
        shapes = [s for s in shapes if s["id"] in wanted]
    if args.max_n:
        shapes = [s for s in shapes if (s["L_t"] + s["L_b"]) <= args.max_n]

    default_filters = json.loads((ROOT / "settings_filters" / "default_filters.json").read_text(encoding="utf-8"))
    summary_rows: list[dict[str, Any]] = []
    any_failure = False

    print(
        f"=== Stage B2 Batched AF2 Validation Microbenchmark "
        f"({platform_mode}, gpu={pinned_gpu}, cap={memory_cap:.2f}, warm_cache={measure_warm_cache}, {len(shapes)} shapes) ===",
        flush=True,
    )
    for sh in shapes:
        sid = sh["id"]
        mode = sh["mode"]
        L_t, L_b = int(sh["L_t"]), int(sh["L_b"])
        N = L_t + L_b
        target_pdb = None
        if sh.get("real_fixture") == "pdl1_103":
            target_pdb, seqs = _load_real_pdl1_fixture(L_b)
        else:
            if mode == "complex":
                pdb_p, _ = _scaling.ensure_target_fixture(fixtures_dir, L_t)
                target_pdb = str(pdb_p)
            seqs = _deterministic_sequences(L_b, 16)

        admitted, envs, plan_meta = _scaling._plan_worker_envs(
            platform_mode=platform_mode,
            k=1,
            L_t=max(L_t, 1),
            L_b=L_b,
            memory_cap=memory_cap,
            backend="pyrosetta",
            pinned_gpu=pinned_gpu,
        )
        if not admitted or not envs:
            rec = {
                "status": "admission_clamped",
                "shape_id": sid,
                "mode": mode,
                "N": N,
                "pinned_gpu": pinned_gpu,
                "plan_summary": plan_meta.get("plan_summary", []),
            }
            _scaling._atomic_write_json(cells_dir / f"{sid}_clamped.json", rec)
            summary_rows.append(rec)
            print(f"[CLAMPED] {sid}: admission refused on {pinned_gpu}", flush=True)
            continue
        base_worker_env = envs[0]

        variants: list[tuple[str, str, int, bool]] = [
            ("1_pyloop", "pyloop", 1, True),
            ("1_foriloop", "foriloop", 1, True),
        ]
        for b in sh["bs"]:
            if int(b) > 1 and int(b) <= args.max_b:
                # B=2 is required; B=4/8 may legitimately OOM on smaller cards (still recorded!).
                variants.append((f"B{b}_vmap", "vmap_seq", int(b), int(b) <= 2))
        if mode == "monomer":
            variants.append(("M2_models", "vmap_models", 1, True))
        elif mode == "complex" and args.max_b >= 2:
            variants.append(("tail_2to1", "tail_2to1", 2, True))

        if args.variants:
            wanted_v = {x.strip() for x in args.variants.split(",") if x.strip()}
            variants = [v for v in variants if v[0] in wanted_v or v[1] in wanted_v]

        ref_raw: dict[str, Any] | None = None
        for vtag, variant, b_val, is_required in variants:
            cell_id = f"{sid}_{vtag}"
            cell_path = cells_dir / f"{cell_id}.json"
            raw_cold_path = work_dir / f"{cell_id}_cold_raw.json"
            raw_warm_path = work_dir / f"{cell_id}_warm_raw.json"
            cell_cache_dir = work_dir / "xla_cache" / cell_id
            if cell_cache_dir.exists():
                shutil.rmtree(cell_cache_dir)
            cell_cache_dir.mkdir(parents=True, exist_ok=True)

            worker_env = dict(base_worker_env)
            worker_env["JAX_COMPILATION_CACHE_DIR"] = str(cell_cache_dir)
            worker_env["JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS"] = "0"
            worker_env["FREEBINDCRAFT_VAL_FORILOOP"] = "0"

            cold_spec = {
                "out_json": str(raw_cold_path),
                "mode": mode,
                "variant": variant,
                "B": b_val,
                "L_t": L_t,
                "L_b": L_b,
                "num_recycles": int(args.num_recycles),
                "sequences": seqs,
                "target_pdb": target_pdb,
                "passes": int(args.passes),
                "warm_only": False,
                "af_params_dir": args.params_dir,
            }
            cold_spec_p = work_dir / f"{cell_id}_cold_spec.json"
            _scaling._atomic_write_json(cold_spec_p, cold_spec)

            print(f"[START] {cell_id} (mode={mode}, N={N}, B={b_val}, empty_cache)", flush=True)
            log_p = work_dir / f"{cell_id}_cold.log"
            with log_p.open("w", encoding="utf-8") as lfh:
                proc = subprocess.run(
                    [sys.executable, str(Path(__file__).resolve()), "--worker-val", str(cold_spec_p)],
                    env=worker_env,
                    stdout=lfh,
                    stderr=subprocess.STDOUT,
                    text=True,
                )
            if proc.returncode != 0 or not raw_cold_path.is_file():
                err_txt = log_p.read_text(encoding="utf-8", errors="ignore")[-800:]
                rec = {
                    "status": "error",
                    "required": is_required,
                    "cell_id": cell_id,
                    "shape_id": sid,
                    "mode": mode,
                    "N": N,
                    "B": b_val,
                    "rc": proc.returncode,
                    "tail": err_txt,
                }
                _scaling._atomic_write_json(cell_path, rec)
                summary_rows.append(rec)
                if is_required:
                    any_failure = True
                print(f"[ERROR] {cell_id}: rc={proc.returncode} (required={is_required})", flush=True)
                continue

            raw = json.loads(raw_cold_path.read_text(encoding="utf-8"))
            cache_files_after_cold = sum(1 for _ in cell_cache_dir.rglob("*") if _.is_file())
            raw["cold_first_call_s"] = raw.get("first_call_s")
            raw["cache_files_after_cold"] = cache_files_after_cold
            raw["warm_first_call_s"] = None
            raw["warm_mem_post"] = None

            # Pass 2 (Fresh process against populated cache dir) for cold vs warm disk-cache deserialization!
            warm_cache_ok = True
            if measure_warm_cache and variant != "tail_2to1":
                warm_spec = dict(cold_spec, out_json=str(raw_warm_path), warm_only=True)
                warm_spec_p = work_dir / f"{cell_id}_warm_spec.json"
                _scaling._atomic_write_json(warm_spec_p, warm_spec)
                warm_log_p = work_dir / f"{cell_id}_warm.log"
                with warm_log_p.open("w", encoding="utf-8") as lfh:
                    wproc = subprocess.run(
                        [sys.executable, str(Path(__file__).resolve()), "--worker-val", str(warm_spec_p)],
                        env=worker_env,
                        stdout=lfh,
                        stderr=subprocess.STDOUT,
                        text=True,
                    )
                if wproc.returncode == 0 and raw_warm_path.is_file():
                    wraw = json.loads(raw_warm_path.read_text(encoding="utf-8"))
                    raw["warm_first_call_s"] = wraw.get("first_call_s")
                    raw["warm_mem_post"] = wraw.get("mem_post")
                else:
                    warm_cache_ok = False
                    raw["warm_cache_error"] = {
                        "rc": wproc.returncode,
                        "tail": warm_log_p.read_text(encoding="utf-8", errors="ignore")[-600:],
                    }
                    any_failure = True

            if variant == "pyloop":
                ref_raw = raw

            parity = None
            speedup_vs_py = None
            if variant == "tail_2to1":
                parity = _compare_parity(
                    raw.get("parity_unpadded_b1", []),
                    raw.get("parity_padded_b2_lane0", []),
                    mode=mode,
                    expected_N=N,
                    filters=default_filters,
                    target_len=L_t,
                )
            elif variant == "vmap_models":
                if ref_raw is not None:
                    parity = _compare_parity(
                        ref_raw.get("parity_outputs_2model", []),
                        raw.get("parity_outputs", []),
                        mode=mode,
                        expected_N=N,
                        filters=default_filters,
                        target_len=L_t,
                    )
                    if ref_raw.get("median_serial_2model_s") and raw.get("median_2model_s"):
                        speedup_vs_py = round(ref_raw["median_serial_2model_s"] / raw["median_2model_s"], 4)
            elif variant != "pyloop":
                if ref_raw is not None:
                    parity = _compare_parity(
                        ref_raw.get("parity_outputs", []),
                        raw.get("parity_outputs", []),
                        mode=mode,
                        expected_N=N,
                        filters=default_filters,
                        target_len=L_t,
                    )
                    if ref_raw.get("median_per_cand_s") and raw.get("median_per_cand_s"):
                        speedup_vs_py = round(ref_raw["median_per_cand_s"] / raw["median_per_cand_s"], 4)

            uncompared = variant not in ("pyloop", "tail_2to1") and parity is None
            parity_ok = True if parity is None else bool(parity.get("passed", False))
            # Any completed variant that fails parity or warm-cache load fails the benchmark run!
            if not parity_ok or not warm_cache_ok:
                any_failure = True

            cell_status = "ok"
            if not parity_ok:
                cell_status = "parity_failed"
            elif not warm_cache_ok:
                cell_status = "warm_cache_failed"
            elif uncompared:
                cell_status = "uncompared"

            clean = _strip_coords(raw)
            clean.update({
                "status": cell_status,
                "required": is_required,
                "cell_id": cell_id,
                "shape_id": sid,
                "vtag": vtag,
                "pinned_gpu": pinned_gpu,
                "speedup_vs_pyloop": speedup_vs_py,
                "parity_vs_ref": parity,
            })
            _scaling._atomic_write_json(cell_path, clean)
            summary_rows.append(clean)

            pk_jax = (raw.get("mem_post") or {}).get("jax_peak_bytes_in_use")
            pk_metal = (raw.get("mem_post") or {}).get("lifetime_peak_footprint_bytes")
            pk_str = (
                f"jax_pk={pk_jax/(1024**3):.2f}GiB" if pk_jax
                else (f"phys_pk={pk_metal/(1024**3):.2f}GiB" if pk_metal else "pk=n/a")
            )
            if variant == "tail_2to1":
                print(
                    f"[DONE]  {cell_id}: b1={raw.get('unpadded_b1_tail_s', 0):.3f}s "
                    f"b2_pad={raw.get('padded_b2_tail_s', 0):.3f}s ratio={raw.get('padded_vs_unpadded_ratio')} "
                    f"parity_ok={parity_ok} {pk_str}",
                    flush=True,
                )
            else:
                per_s = raw.get("median_per_cand_s") or raw.get("median_per_model_s") or 0.0
                warm_str = f" warm={raw['warm_first_call_s']:.1f}s" if raw.get("warm_first_call_s") is not None else ""
                par_str = (
                    f"pass={parity['passed']} d_plddt={parity['max_abs_d_pLDDT']:.4f} "
                    f"d_pae={parity['max_abs_d_pAE']:.4f} d_rmsd={parity['max_abs_d_ca_rmsd']:.3f}A "
                    + (
                        f"d_tb_rmsd={parity['max_abs_d_target_aligned_binder_rmsd']:.3f}A "
                        if "max_abs_d_target_aligned_binder_rmsd" in parity
                        else f"d_k_rmsd={parity['max_abs_d_kabsch_ca_rmsd']:.3f}A "
                    )
                    + f"det={parity['determined_checked']}/{parity['checked']} gate={parity['gate_match_rate']}"
                    if parity else ("uncompared" if uncompared else "ref")
                )
                print(
                    f"[DONE]  {cell_id}: cold={raw.get('cold_first_call_s', 0):.1f}s{warm_str} "
                    f"per_cand={per_s:.3f}s speedup={speedup_vs_py or 1.0:.2f}x {pk_str} {par_str}",
                    flush=True,
                )

    summary = {
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "platform": platform_mode,
        "pinned_gpu": pinned_gpu,
        "profile": args.profile,
        "memory_cap": memory_cap,
        "measure_warm_cache": measure_warm_cache,
        "num_recycles": int(args.num_recycles),
        "any_required_failure": any_failure,
        "rows": summary_rows,
    }
    _scaling._atomic_write_json(out_dir / "val_batch_summary.json", summary)
    print(
        f"Wrote {out_dir / 'val_batch_summary.json'} "
        f"({len(summary_rows)} cells, any_required_failure={any_failure})",
        flush=True,
    )
    return 1 if any_failure else 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Stage B2 Batched AF2 Validation Microbenchmark.")
    parser.add_argument("--worker-val", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--out", default=str(ROOT / "runs" / "val-batch-bench"))
    parser.add_argument("--profile", choices=("core", "quick"), default="core")
    parser.add_argument("--platform", choices=("auto", "cuda", "metal"), default="auto")
    parser.add_argument("--gpu-id", default=None, help="Specific GPU index or UUID to pin")
    parser.add_argument("--gpu-memory-cap", type=float, default=None)
    parser.add_argument("--shapes", default="", help="Comma-separated shape IDs")
    parser.add_argument("--variants", default="", help="Optional comma-separated variant tags or names (e.g. 1_pyloop,1_foriloop)")
    parser.add_argument("--params-dir", default=None, help="Path to AlphaFold2 params directory (defaults to <repo>/params)")
    parser.add_argument("--max-n", type=int, default=None)
    parser.add_argument("--max-b", type=int, default=8)
    parser.add_argument("--num-recycles", type=int, default=3)
    parser.add_argument("--passes", type=int, default=3)
    parser.add_argument(
        "--measure-warm-cache",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="Run a second fresh worker against the populated per-cell cache dir (default: on for CUDA, off for Metal)",
    )
    args = parser.parse_args()

    if args.worker_val:
        return _run_val_worker(args.worker_val)
    return _run_coordinator(args)


if __name__ == "__main__":
    raise SystemExit(main())
