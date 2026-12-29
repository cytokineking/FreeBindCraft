# Portions Copyright (c) 2024 Martin Pacesa (MIT License; see THIRD_PARTY_LICENSES.md).
# Modifications and additions Copyright (c) 2026 Ariax Bio, LLC.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2

####################################
############## ColabDesign functions
####################################
### Import dependencies
import gc, hashlib, os, random, re, secrets, shutil, math, pickle, sys
from collections import OrderedDict
import contextlib
import threading
import time
import warnings
from .xla_flags import preserve_xla_flags_for_colabdesign
import matplotlib.cm as cm
import matplotlib.pyplot as plt
import numpy as np
import jax
import jax.numpy as jnp
from scipy.special import softmax
with preserve_xla_flags_for_colabdesign():
    from colabdesign import mk_afdesign_model, clear_mem as _colabdesign_clear_mem
    from colabdesign.mpnn import mk_mpnn_model
    from colabdesign.af.alphafold.common import residue_constants
    from colabdesign.af.loss import get_ptm, mask_loss, get_dgram_bins, _get_con_loss
    from colabdesign.shared.utils import Key, copy_dict


def clear_mem():
    """Clear ColabDesign/JAX live buffers and release freed Metal MLX pool pages."""
    _colabdesign_clear_mem()
    _clear_metal_cache()
from .biopython_utils import hotspot_residues, calculate_clash_score, calc_ss_percentage, calculate_percentages
from .contracts import (
    checks_out_of_reach,
    early_filter_prune_enabled,
    filter_value_fails,
    has_active_filters,
)
from .pyrosetta_utils import pr_relax, pr_relax_batch, align_pdbs
from .generic_utils import update_failures
from .logging_utils import vprint
from .ipsae_utils import calculate_ipsae

def save_design_animation(af_model, output_path):
    """Render optional ColabDesign output without losing a completed design."""
    try:
        # Pinned ColabDesign uses the legacy API removed in Matplotlib 3.9.
        # pyplot.get_cmap retains its name/Colormap/None and LUT semantics.
        if not hasattr(cm, "get_cmap"):
            cm.get_cmap = plt.get_cmap
        animation = af_model.animate(dpi=150)
        with open(output_path, 'w') as stream:
            stream.write(animation)
        return True
    except Exception as error:
        warnings.warn(f"Could not save design animation {output_path}: {error}. "
                      "Continuing with relaxation and scoring.", RuntimeWarning)
        return False
    finally:
        plt.close('all')

def _target_pdb_key(starting_pdb):
    """Return a fast stat-based cache key for a PDB path, or inline PDB text verbatim."""
    starting_pdb = os.fspath(starting_pdb)
    if "\n" not in starting_pdb:
        from .contracts import file_stat_key

        return file_stat_key(starting_pdb)
    return starting_pdb


def _release_af_model_state(model, *, reset_tmp_schema=False):
    """Clear per-prediction buffers without dropping compiled AF2 functions or weights."""
    if model is None:
        return
    if hasattr(model, "_tmp") and isinstance(model._tmp, dict):
        if "save" in model._tmp:
            model.opt, model._args, model._params, model._inputs = model._tmp.pop("save")
        model._tmp.clear()
        if reset_tmp_schema:
            model._tmp.update({
                "traj": {"seq": [], "xyz": [], "plddt": [], "pae": []},
                "log": [],
                "best": {},
            })
    if hasattr(model, "aux"):
        del model.aux
    if hasattr(model, "_fbc_last_lazy_aux_ref"):
        delattr(model, "_fbc_last_lazy_aux_ref")
    if hasattr(model, "_fbc_keep_heavy_aux"):
        model._fbc_keep_heavy_aux = False
    if hasattr(model, "_fbc_skip_traj_capture"):
        model._fbc_skip_traj_capture = False
    if hasattr(model, "_fbc_pipeline"):
        model._fbc_pipeline = None
    if hasattr(model, "_fbc_sg_pipe"):
        model._fbc_sg_pipe = None
    if hasattr(model, "_fbc_internal_predict"):
        model._fbc_internal_predict = False
    if hasattr(model, "_fbc_internal_best_id"):
        model._fbc_internal_best_id = None
    if hasattr(model, "_inputs") and isinstance(model._inputs, dict):
        model._inputs.pop("prev", None)


_SHARED_AF_PARAMS = {}
_SHARED_OPT_CACHE = {}
_MPNN_MODEL_CACHE = {}
_RUNTIME_OPTS_INSTALLED = False

_FALSE_ENV_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})
_TRUE_ENV_VALUES = frozenset({"1", "true", "t", "yes", "y", "on"})


def _lean_stopped_recycle_mode():
    """Return 'off', 'on', or 'always' for FREEBINDCRAFT_LEAN_STOPPED_RECYCLE.

    Default when unset: 'on' on Apple Metal (`metal`), 'off' on CUDA (`gpu`/`cuda`)
    and other non-Metal backends until re-qualified against the exact v2.0.0 baseline.
    - 'off' (0/false): always run full `fn` on stopped recycles (stock behavior).
    - 'on' (1/true): run lean `prev`-only `prev_fn` on non-final stopped recycles when
      `backprop=True` (design steps) or when `prev_fn` is already compiled on this
      model (e.g. Stage 4 reusing Stage 1's compiled `prev_fn`), avoiding a second
      48-block XLA compile on pure-inference `pyloop` validation.
    - 'always' (always/all/2): run lean `prev_fn` on all non-final stopped recycles
      including pure-inference `pyloop` validation.
    """
    raw = os.environ.get("FREEBINDCRAFT_LEAN_STOPPED_RECYCLE")
    if raw is None or not raw.strip():
        return "on" if jax.default_backend().lower() == "metal" else "off"
    val = raw.strip().lower()
    if val in _FALSE_ENV_VALUES:
        return "off"
    if val in ("always", "all", "2"):
        return "always"
    return "on"


def _val_foriloop_enabled():
    """Return True when opt-in single-XLA fori_loop validation is enabled (default False)."""
    raw = os.environ.get("FREEBINDCRAFT_VAL_FORILOOP", "0").strip().lower()
    return raw in _TRUE_ENV_VALUES


def _build_initial_recycle_state(model, dev):
    """Return (prev_dict, initial_atom_pos_or_None) matching stock _recycle with uniform float32 device arrays."""
    a = model._args
    L = model._inputs["residue_index"].shape[0]
    use_dgram = bool(a.get("use_dgram", False))
    cache_key = (L, use_dgram, dev)
    zero_prev = getattr(model, "_fbc_zero_prev_cache", None)
    if zero_prev is None or zero_prev[0] != cache_key or _tree_has_deleted_array(zero_prev[1]):
        zp = {
            "prev_msa_first_row": jax.device_put(jnp.zeros((L, 256), dtype=jnp.float32), dev),
            "prev_pair": jax.device_put(jnp.zeros((L, L, 128), dtype=jnp.float32), dev),
            "prev_pos": jax.device_put(jnp.zeros((L, 37, 3), dtype=jnp.float32), dev),
        }
        if use_dgram:
            zp["prev_dgram"] = jax.device_put(jnp.zeros((L, L, 64), dtype=jnp.float32), dev)
        model._fbc_zero_prev_cache = (cache_key, zp)
    prev = dict(model._fbc_zero_prev_cache[1])
    batch = model._inputs.get("batch")
    if a.get("use_initial_guess") and batch is not None:
        prev["prev_pos"] = jax.device_put(
            jnp.asarray(batch["all_atom_positions"], dtype=jnp.float32), dev
        )
    init_atom_pos = None
    if a.get("use_initial_atom_pos"):
        if batch is not None:
            init_atom_pos = jax.device_put(
                jnp.asarray(batch["all_atom_positions"], dtype=jnp.float32), dev
            )
        else:
            init_atom_pos = prev["prev_pos"]
    return prev, init_atom_pos


def _build_prev_only_callable(model, runner):
    """Build an exact-parity `prev`-only forward function so XLA DCEs dead heads/losses on stopped recycles."""
    from inspect import signature
    from colabdesign.shared.utils import Key
    from colabdesign.af.inputs import update_seq, update_aatype

    a = model._args

    def _prev_only(params, model_params, inputs, key):
        inputs = dict(inputs)
        inputs["params"] = params
        opt = inputs["opt"]

        aux = {}
        key = Key(key=key).get

        # Exact same sequence / template / mask / pre-callback preparation and RNG consumption as _model.
        seq = model._get_seq(inputs, aux, key())

        pssm = jnp.where(opt["pssm_hard"], seq["hard"], seq["pseudo"])
        if a["use_mlm"]:
            shape = seq["pseudo"].shape[:2]
            mlm = jax.random.bernoulli(key(), opt["mlm_dropout"], shape)
            update_seq(seq["pseudo"], inputs, seq_pssm=pssm, mlm=mlm)
        else:
            update_seq(seq["pseudo"], inputs, seq_pssm=pssm)

        update_aatype(seq["pseudo"][0].argmax(-1), inputs)
        inputs["msa_mask"] = jnp.where(inputs["seq_mask"], inputs["msa_mask"], 0)
        inputs["seq"] = aux["seq"]

        inputs["mask_template_interchain"] = opt["template"]["rm_ic"]
        if a["use_templates"]:
            model._update_template(inputs, key())

        inputs["use_dropout"] = opt["dropout"]
        if "batch" not in inputs:
            inputs["batch"] = None

        for fn in model._callbacks["model"]["pre"]:
            fn_args = {
                "inputs": inputs,
                "opt": opt,
                "aux": aux,
                "seq": seq,
                "key": key(),
                "params": params,
            }
            sub_args = {k: fn_args.get(k, None) for k in signature(fn).parameters}
            fn(**sub_args)

        outputs = runner.apply(model_params, key(), inputs)
        return outputs["prev"]

    return _prev_only


def _normalize_carry_prev(next_prev, ref_prev):
    """Match carry dtypes to `ref_prev` with zero HLO cast when dtypes already match (the default)."""
    return jax.tree_util.tree_map(
        lambda a, ref: a if a.dtype == ref.dtype else a.astype(ref.dtype),
        next_prev,
        ref_prev,
    )


def build_validation_fori_fn(model, *, use_lean_prev=True):
    """Build a single-XLA `jax.lax.fori_loop` prediction callable matching stock `model.predict()`.

    The returned function accepts `(params, model_params, shared_inputs, init_prev, keys_arr)`
    where `keys_arr` has shape `(num_recycles + 1, ...)` drawn sequentially via `model.key()`,
    runs recycles `0 .. num_recycles - 1` inside `jax.lax.fori_loop` (using `prev_fn` when
    available and `use_lean_prev=True` so dead heads/losses are never traced in the loop body),
    and executes the full `fn` on the final recycle `keys_arr[num_recycles]`.
    """
    model_dict = model._model
    raw_full = model_dict["fn"]
    full_fn = getattr(raw_full, "_fbc_compile_lock_orig", raw_full)
    raw_prev = model_dict.get("prev_fn") if use_lean_prev else None
    prev_fn = getattr(raw_prev, "_fbc_compile_lock_orig", raw_prev) if raw_prev is not None else None
    use_initial_atom_pos = bool(model._args.get("use_initial_atom_pos", False))

    def _fori_predict(params, model_params, shared_inputs, init_prev, keys_arr):
        num_recycles = keys_arr.shape[0] - 1
        is_padded_val = bool(getattr(model, "_fbc_padded_validation", False))
        if is_padded_val:
            from .af2_padding import mask_padded_prev

            init_prev = mask_padded_prev(init_prev, shared_inputs["seq_mask"])
        if use_initial_atom_pos:
            init_atom_pos = shared_inputs.get("initial_atom_pos", init_prev["prev_pos"])
            if is_padded_val:
                valid_1d = (jnp.asarray(shared_inputs["seq_mask"]) > 0)[:, None, None]
                init_atom_pos = jnp.where(valid_1d, init_atom_pos, jnp.zeros_like(init_atom_pos))

            def _step_with_pos(i, carry):
                prev_carry, atom_pos_carry = carry
                inp = dict(shared_inputs)
                inp["prev"] = prev_carry
                inp["initial_atom_pos"] = atom_pos_carry
                if prev_fn is not None:
                    next_prev = prev_fn(params, model_params, inp, keys_arr[i])
                else:
                    _, aux = full_fn(params, model_params, inp, keys_arr[i])
                    next_prev = aux["prev"]
                next_prev = _normalize_carry_prev(next_prev, prev_carry)
                if is_padded_val:
                    next_prev = mask_padded_prev(next_prev, shared_inputs["seq_mask"])
                next_pos = next_prev["prev_pos"]
                if next_pos.dtype != atom_pos_carry.dtype:
                    next_pos = next_pos.astype(atom_pos_carry.dtype)
                return (next_prev, next_pos)

            final_prev, final_atom_pos = jax.lax.fori_loop(
                0, num_recycles, _step_with_pos, (init_prev, init_atom_pos)
            )
            inp_last = dict(shared_inputs)
            inp_last["prev"] = final_prev
            inp_last["initial_atom_pos"] = final_atom_pos
            loss, aux = full_fn(params, model_params, inp_last, keys_arr[num_recycles])
            if is_padded_val and isinstance(aux, dict) and "prev" in aux:
                aux = dict(aux)
                aux["prev"] = mask_padded_prev(aux["prev"], shared_inputs["seq_mask"])
            return loss, aux

        def _step_prev(i, prev_carry):
            inp = dict(shared_inputs)
            inp["prev"] = prev_carry
            if prev_fn is not None:
                next_prev = prev_fn(params, model_params, inp, keys_arr[i])
            else:
                _, aux = full_fn(params, model_params, inp, keys_arr[i])
                next_prev = aux["prev"]
            next_prev = _normalize_carry_prev(next_prev, prev_carry)
            if is_padded_val:
                next_prev = mask_padded_prev(next_prev, shared_inputs["seq_mask"])
            return next_prev

        final_prev = jax.lax.fori_loop(0, num_recycles, _step_prev, init_prev)
        inp_last = dict(shared_inputs)
        inp_last["prev"] = final_prev
        loss, aux = full_fn(params, model_params, inp_last, keys_arr[num_recycles])
        if is_padded_val and isinstance(aux, dict) and "prev" in aux:
            aux = dict(aux)
            aux["prev"] = mask_padded_prev(aux["prev"], shared_inputs["seq_mask"])
        return loss, aux

    from . import ariax_formers_bridge

    return ariax_formers_bridge.wrap_af2_jitted_callable(
        _fori_predict,
        cfg=getattr(model, "_cfg", None),
        stopped_recycle=False,
        model_params_idx=1,
        inputs_idx=2,
        jax_mod=jax,
    )


def _all_loss_callbacks_prev_readonly(model):
    """Return True only when every registered `model['loss']` callback is known not to mutate `aux['prev']`."""
    loss_cbs = (getattr(model, "_callbacks", None) or {}).get("model", {}).get("loss") or ()
    return all(bool(getattr(cb, "_fbc_prev_readonly", False)) for cb in loss_cbs)


def _should_use_static_empty_extra_msa(model, inputs):
    """Return True only when static empty-extra-MSA specialization is concretely verified for this call.

    Re-evaluates concretely before entering `jax.jit` so a non-zero `extra_msa_mask`
    injected after model preparation is never skipped.
    """
    from .af2_graph_patches import is_extra_msa_skip_active

    if not is_extra_msa_skip_active():
        return False
    args = getattr(model, "_args", None) or {}
    if args.get("debug", False):
        return False
    model_cbs = (getattr(model, "_callbacks", None) or {}).get("model", {})
    if model_cbs.get("pre") or model_cbs.get("post"):
        return False
    if not _all_loss_callbacks_prev_readonly(model):
        return False
    if not isinstance(inputs, dict) or "extra_msa_mask" not in inputs:
        return False
    mask = inputs["extra_msa_mask"]
    if mask is None or isinstance(mask, jax.core.Tracer):
        return False
    return bool(np.all(np.asarray(mask) == 0))


def _tag_static_empty_extra_msa_inputs(inputs, is_static_empty):
    """Attach/omit a zero-leaf PyTree key so nested `jax.jit` caches stay separated by static-empty mode."""
    if is_static_empty:
        tagged = dict(inputs)
        tagged["_fbc_static_empty_extra_msa"] = None
        return tagged
    if "_fbc_static_empty_extra_msa" in inputs:
        tagged = dict(inputs)
        tagged.pop("_fbc_static_empty_extra_msa", None)
        return tagged
    return inputs


def _should_use_lean_prev(model, backprop):
    """Return True when a non-final stopped recycle should dispatch to `prev_fn`."""
    mode = _lean_stopped_recycle_mode()
    if mode == "off":
        return False
    model_dict = getattr(model, "_model", None)
    if not isinstance(model_dict, dict) or "prev_fn" not in model_dict:
        return False
    if model._args.get("debug", False):
        return False
    if bool(model._args.get("use_multimer", False)) and bool(model._args.get("use_dgram", False)):
        return False
    post_cbs = (getattr(model, "_callbacks", None) or {}).get("model", {}).get("post")
    if post_cbs:
        return False
    if not _all_loss_callbacks_prev_readonly(model):
        return False
    if mode == "always":
        return True
    return bool(backprop) or bool(model_dict.get("_fbc_prev_fn_compiled", False))


def _can_use_val_foriloop(model, backprop, recycle_mode, num_recycles):
    """Return True when opt-in single-XLA fori_loop validation should handle `_recycle`."""
    if backprop or recycle_mode != "last" or num_recycles <= 0:
        return False
    if not _val_foriloop_enabled():
        return False
    model_dict = getattr(model, "_model", None)
    if not isinstance(model_dict, dict) or "fn" not in model_dict:
        return False
    if model._args.get("debug", False):
        return False
    if bool(model._args.get("use_multimer", False)) and bool(model._args.get("use_dgram", False)):
        return False
    post_cbs = (getattr(model, "_callbacks", None) or {}).get("model", {}).get("post")
    if post_cbs:
        return False
    return True


def _cuda_subbatch_threshold(*, validation_only: bool = False):
    """Return active CUDA subbatching threshold (VRAM-gated 384-1024 with cuEquivariance, 384 stock)."""
    try:
        from .cuda_utils import cuda_subbatch_threshold
        return cuda_subbatch_threshold(validation_only=validation_only)
    except Exception:
        return 384


def _clear_metal_cache():
    """Release unreferenced MLX allocator cache pools on Metal without touching live arrays."""
    if jax.default_backend().lower() != "metal":
        return
    try:
        from .metal_utils import clear_metal_cache
        clear_metal_cache()
    except Exception:
        pass


def _clear_metal_val_cache(model=None):
    """Clear compiled batched-validation vmap caches on evicted/reset models."""
    if model is not None and "_fbc_metal_vmap_val_cache" not in getattr(model, "__dict__", {}):
        return 0
    mbv = sys.modules.get("functions.metal_batched_val")
    if mbv is not None and hasattr(mbv, "clear_metal_val_cache"):
        return mbv.clear_metal_val_cache(model)
    if model is not None:
        cache = getattr(model, "__dict__", {}).pop("_fbc_metal_vmap_val_cache", None)
        if isinstance(cache, dict):
            n = len(cache)
            cache.clear()
            return n
    return 0


def _tree_has_deleted_array(tree):
    """Return True if any JAX array leaf in `tree` has been deleted (e.g. via clear_mem)."""
    for leaf in jax.tree_util.tree_leaves(tree):
        is_deleted = getattr(leaf, "is_deleted", None)
        if callable(is_deleted) and is_deleted():
            return True
    return False


def _normalize_device_inputs(model, dev):
    """Ensure params['seq'], inputs['prev'], initial_atom_pos, and opt scalars have uniform device types."""
    from . import af2_padding

    seq = model._params.get("seq")
    if seq is not None and not (isinstance(seq, jax.Array) and seq.dtype == jnp.float32):
        model._params["seq"] = jax.device_put(jnp.asarray(seq, dtype=jnp.float32), dev)

    prev = model._inputs.get("prev")
    if isinstance(prev, dict):
        for k, v in list(prev.items()):
            if not (isinstance(v, jax.Array) and v.dtype == jnp.float32):
                prev[k] = jax.device_put(jnp.asarray(v, dtype=jnp.float32), dev)

    init_pos = model._inputs.get("initial_atom_pos")
    if init_pos is not None and not (isinstance(init_pos, jax.Array) and init_pos.dtype == jnp.float32):
        model._inputs["initial_atom_pos"] = jax.device_put(jnp.asarray(init_pos, dtype=jnp.float32), dev)

    opt = model._inputs.get("opt")
    if isinstance(opt, dict):
        af2_padding.normalize_design_opt_scalars(opt)

    if af2_padding.is_padded_design_model(model):
        bias = model._inputs.get("bias")
        if bias is not None and not (isinstance(bias, (np.ndarray, jax.Array)) and bias.dtype == np.float32):
            model._inputs["bias"] = np.asarray(bias, dtype=np.float32)
        for sk in ("_fbc_pad_target_len", "_fbc_pad_binder_len"):
            if sk in model._inputs and not (isinstance(model._inputs[sk], np.int32)):
                model._inputs[sk] = np.int32(model._inputs[sk])


def _install_colabdesign_runtime_optimizations():
    """Install idempotent exact-numerics caching & JIT deduplication hooks in ColabDesign.

    Delegates in deterministic lane order (A1 -> A3 -> A2 -> B1) to per-lane
    idempotent installers while preserving ``_RUNTIME_OPTS_INSTALLED`` and exact
    module attribute identity on ``colabdesign_utils``.
    """
    global _RUNTIME_OPTS_INSTALLED
    if _RUNTIME_OPTS_INSTALLED:
        return
    _RUNTIME_OPTS_INSTALLED = True

    try:
        from . import af2_loss_patches, design_loop, runtime_lifecycle, val_scan

        cdu_mod = sys.modules.get(__name__)
        # Deterministic lane order: A1 -> A3 -> A2 -> B1
        runtime_lifecycle.install_param_cache_hooks(cdu_mod)
        af2_loss_patches.install_model_loss_hooks(cdu_mod)
        design_loop.install_design_loop_hooks(cdu_mod)
        val_scan.install_validation_recycle_hooks(cdu_mod)
    except Exception:
        _RUNTIME_OPTS_INSTALLED = False
        raise


def _default_runtime_cache_len_slots():
    """Return runtime multi-length LRU slot count (1 by default; opt-in via env override).

    Honors ``BINDCRAFT_RUNTIME_LRU_SLOTS`` first, then legacy
    ``FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS``, defaulting to 1 for bare
    constructor compatibility. Campaign runs pass VRAM-tiered slots via
    ``runtime_lifecycle.recommended_runtime_lru_slots()``.
    """
    from . import runtime_lifecycle
    explicit = runtime_lifecycle.parse_explicit_lru_slots_env()
    return 1 if explicit is None else explicit


def _default_runtime_role_slots():
    from . import runtime_lifecycle
    return runtime_lifecycle.runtime_role_slots(_default_runtime_cache_len_slots())


def _resolve_backend_pad_limits(
    backend=None,
    *,
    validation_only: bool = False,
    cuda_limit=None,
    cuda_val_limit=None,
    upper_limit=None,
    disallow_above_limit=None,
):
    """Resolve ``(backend, grad_or_val_limit, val_limit, upper_limit, disallow_above)`` once."""
    from . import af2_padding

    if backend is None:
        try:
            eff_backend = str(jax.default_backend()).lower()
        except Exception:
            eff_backend = "cpu"
    else:
        eff_backend = str(backend).lower()

    eff_upper = upper_limit
    eff_disallow = disallow_above_limit
    if eff_backend == "metal":
        if validation_only:
            m_lim, m_up, m_disallow = af2_padding.resolve_metal_pad_limits(validation_only=True)
            lim = m_lim if cuda_limit is None else cuda_limit
            if int(lim) == m_lim:
                if eff_upper is None:
                    eff_upper = m_up
                if eff_disallow is None:
                    eff_disallow = m_disallow
            return eff_backend, lim, lim, eff_upper, eff_disallow
        m_lim, m_up, m_disallow = af2_padding.resolve_metal_pad_limits(validation_only=False)
        m_vlim = af2_padding.resolve_metal_pad_limits(validation_only=True)[0]
        lim = m_lim if cuda_limit is None else cuda_limit
        vlim = m_vlim if cuda_val_limit is None else cuda_val_limit
        if int(lim) == m_lim:
            if eff_upper is None:
                eff_upper = m_up
            if eff_disallow is None:
                eff_disallow = m_disallow
        return eff_backend, lim, vlim, eff_upper, eff_disallow

    if eff_backend == "tpu":
        from . import tpu_utils

        if validation_only:
            lim = tpu_utils.tpu_unchunked_max_len(validation_only=True) if cuda_limit is None else cuda_limit
            return eff_backend, lim, lim, eff_upper, eff_disallow
        lim = tpu_utils.tpu_unchunked_max_len(validation_only=False) if cuda_limit is None else cuda_limit
        vlim = tpu_utils.tpu_unchunked_max_len(validation_only=True) if cuda_val_limit is None else cuda_val_limit
        return eff_backend, lim, vlim, eff_upper, eff_disallow

    if validation_only:
        lim = _cuda_subbatch_threshold(validation_only=True) if cuda_limit is None else cuda_limit
        return eff_backend, lim, lim, eff_upper, eff_disallow

    lim = _cuda_subbatch_threshold(validation_only=False) if cuda_limit is None else cuda_limit
    vlim = _cuda_subbatch_threshold(validation_only=True) if cuda_val_limit is None else cuda_val_limit
    return eff_backend, lim, vlim, eff_upper, eff_disallow


class TrajectoryDesignRuntime:
    """Exact-length and adaptive padded design runtimes with bounded LRU eviction."""

    def __init__(self, max_cached_lengths=None, *, length_range=None):
        from . import af2_padding

        self.model = None
        self.signature = None
        self.lengths = set()
        self.initial_opt = None
        self._warm_snapshot = None
        self._active_cache_key = None
        self.last_prepare_fresh = True
        self.last_prepare_padded = False
        self.last_prepare_capacity = None
        if max_cached_lengths is None:
            max_cached_lengths, _, _ = _default_runtime_role_slots()
        self.max_cached_lengths = max(1, int(max_cached_lengths))
        self._length_range = (
            af2_padding.normalize_length_range(length_range)
            if length_range is not None
            else af2_padding.parse_length_range_env(af2_padding.DESIGN_LENGTH_RANGE_ENV)
        )
        self._target_len_cache = {}
        self._length_cache = OrderedDict()

    def configure_length_range(self, min_length, max_length=None):
        """Set inclusive campaign binder length range ``(min_len, max_len)`` for adaptive design padding."""
        from . import af2_padding

        if max_length is None:
            self._length_range = af2_padding.normalize_length_range(min_length)
        else:
            self._length_range = af2_padding.normalize_length_range((min_length, max_length))

    def _effective_length_range(self):
        from . import af2_padding

        if self._length_range is not None:
            return self._length_range
        return af2_padding.parse_length_range_env(af2_padding.DESIGN_LENGTH_RANGE_ENV)

    def _get_target_len(self, starting_pdb, chain, target_key=None):
        from . import af2_padding

        tkey = target_key if target_key is not None else _target_pdb_key(starting_pdb)
        cache_id = (tkey, str(chain))
        cached = self._target_len_cache.get(cache_id)
        if cached is not None:
            return cached
        n = af2_padding.count_target_residues(starting_pdb, chain)
        if n is not None and n > 0:
            self._target_len_cache[cache_id] = int(n)
            return int(n)
        return None

    def _default_cuda_limits(self):
        _, lim, vlim, _, _ = _resolve_backend_pad_limits(validation_only=False)
        return lim, vlim

    def resolve_design_capacity(
        self,
        starting_pdb,
        chain,
        length,
        *,
        settings=None,
        cuda_limit=None,
        cuda_val_limit=None,
        target_key=None,
        backend=None,
        effective_vram_gib=None,
        upper_limit=None,
        disallow_above_limit=None,
    ):
        """Return ``(target_len, capacity_or_length, padded_active)`` for AF2 binder design."""
        from . import af2_padding

        length_i = int(length)
        mode = af2_padding.parse_pad_mode(af2_padding.PAD_DESIGN_ENV, default="auto")
        if mode == "off":
            return None, length_i, False
        if backend is None:
            try:
                eff_backend = str(jax.default_backend()).lower()
            except Exception:
                eff_backend = "cpu"
        else:
            eff_backend = str(backend).lower()
        if mode == "auto" and eff_backend not in af2_padding._AUTO_PAD_DESIGN_BACKENDS:
            return None, length_i, False
        ok_cfg, _ = af2_padding.can_pad_design_settings(
            settings, mode=mode, backend=eff_backend
        )
        if not ok_cfg:
            return None, length_i, False
        lrange = self._effective_length_range()
        allow_tpu_align = eff_backend == "tpu" and af2_padding.tpu_align32_enabled()
        if mode == "auto" and lrange is None and not allow_tpu_align:
            return None, length_i, False
        t_len = self._get_target_len(starting_pdb, chain, target_key=target_key)
        if t_len is None:
            return None, length_i, False
        eff_backend, cuda_limit, cuda_val_limit, eff_upper, eff_disallow_above = _resolve_backend_pad_limits(
            eff_backend,
            validation_only=False,
            cuda_limit=cuda_limit,
            cuda_val_limit=cuda_val_limit,
            upper_limit=upper_limit,
            disallow_above_limit=disallow_above_limit,
        )
        min_tot = (t_len + lrange[0]) if lrange is not None else None
        max_tot = (t_len + lrange[1]) if lrange is not None else None
        eff_vram = effective_vram_gib
        if eff_vram is None and eff_backend in ("gpu", "cuda"):
            try:
                from . import cuda_utils

                v_val = float(cuda_utils._effective_gpu_vram_gib())
                if math.isfinite(v_val) and v_val > 0.0:
                    eff_vram = v_val
            except Exception:
                eff_vram = None
        eff_slots = self._effective_design_max_slots(
            starting_pdb,
            chain,
            length_i,
            backend=eff_backend,
            effective_total=max_tot if max_tot is not None else (t_len + length_i),
            effective_vram_gib=eff_vram,
        )
        if (
            mode == "auto"
            and lrange is not None
            and (lrange[1] - lrange[0] + 1) <= eff_slots
            and not allow_tpu_align
        ):
            return None, length_i, False
        cap, active = af2_padding.resolve_design_capacity(
            t_len + length_i,
            min_total=min_tot,
            max_total=max_tot,
            slots=eff_slots,
            cuda_limit=cuda_limit,
            cuda_val_limit=cuda_val_limit,
            mode=mode,
            backend=eff_backend,
            effective_vram_gib=eff_vram,
            upper_limit=eff_upper,
            disallow_above_limit=eff_disallow_above,
        )
        return t_len, cap, active

    def has_warm_design(self, starting_pdb, chain, length, *, settings=None):
        """Return True when the exact or padded bucket design model covering ``length`` is resident."""
        length_i = int(length)
        if length_i in self.lengths or length_i in self._length_cache:
            return True
        try:
            _, cap, active = self.resolve_design_capacity(
                starting_pdb, chain, length_i, settings=settings
            )
        except Exception:
            return False
        if not active:
            return False
        pad_key = ("pad", int(cap))
        return pad_key in self._length_cache or pad_key in self.lengths

    def _make_room(self, *, target_slots=None, keep_length=None):
        """Evict the least-recently-used cached design length/bucket when full."""
        limit = self.max_cached_lengths if target_slots is None else max(1, int(target_slots))
        while len(self._length_cache) >= limit:
            candidates = [k for k in self._length_cache if k != keep_length]
            if not candidates:
                break
            victim = candidates[0]
            model = self._length_cache.pop(victim)[0]
            self.lengths.discard(victim)
            if self.model is model:
                self.model = self.initial_opt = self._warm_snapshot = None
                self._active_cache_key = None
            _release_af_model_state(model)
            _clear_metal_val_cache(model)
            if hasattr(model, "_fbc_zero_prev_cache"):
                delattr(model, "_fbc_zero_prev_cache")

    def _effective_design_max_slots(
        self,
        starting_pdb,
        chain,
        length,
        *,
        backend,
        effective_total=None,
        effective_vram_gib=None,
    ):
        """Cap residency to 1 slot on <42 GiB CUDA when entering an expanded unchunked tier."""
        if self.max_cached_lengths <= 1 or str(backend).lower() not in ("gpu", "cuda"):
            return self.max_cached_lengths
        try:
            from . import af2_padding, contracts, cuda_utils

            eff_vram = (
                float(effective_vram_gib)
                if effective_vram_gib is not None
                else float(cuda_utils._effective_gpu_vram_gib())
            )
            if not math.isfinite(eff_vram) or eff_vram <= 0.0 or eff_vram >= 42.0:
                return self.max_cached_lengths
            check_total = int(effective_total) if effective_total is not None else None
            if check_total is None:
                t_len = None
                if self.model is not None and getattr(self.model, "_target_len", None):
                    t_len = int(self.model._target_len)
                elif self._length_cache:
                    first_m = next(iter(self._length_cache.values()))[0]
                    if getattr(first_m, "_target_len", None):
                        t_len = int(first_m._target_len)
                if t_len is None:
                    t_len = af2_padding.count_target_residues(starting_pdb, chain)
                if t_len is not None:
                    check_total = t_len + int(length)
            resolved = contracts.effective_design_lru_slots(
                self.max_cached_lengths,
                effective_vram_gib=eff_vram,
                max_total_len=check_total,
                backend=backend,
            )
            if resolved <= 1:
                return 1
            for entry_m, _, _ in self._length_cache.values():
                entry_cap = getattr(entry_m, "_fbc_padded_capacity", None)
                entry_tot = (
                    int(entry_cap)
                    if entry_cap is not None
                    else (
                        int(sum(entry_m._lengths))
                        if getattr(entry_m, "_lengths", None)
                        else None
                    )
                )
                if (
                    entry_tot is not None
                    and contracts.effective_design_lru_slots(
                        self.max_cached_lengths,
                        effective_vram_gib=eff_vram,
                        max_total_len=entry_tot,
                        backend=backend,
                    )
                    <= 1
                ):
                    return 1
        except Exception:
            pass
        return self.max_cached_lengths

    def invalidate(self, *, hard_reset=True):
        """Retire cached runners after their outputs and validators are finished.

        Never calls ColabDesign's global ``clear_mem`` (which destroys live
        ``_SHARED_AF_PARAMS``, ``_MPNN_MODEL_CACHE``, and ``_SHARED_OPT_CACHE``).
        Only clears global JAX caches when ``hard_reset=True``.
        """
        from . import runtime_lifecycle
        for model in [self.model] + [entry[0] for entry in self._length_cache.values()]:
            _clear_metal_val_cache(model)
            if hasattr(model, "_fbc_zero_prev_cache"):
                delattr(model, "_fbc_zero_prev_cache")
        del model
        self.model = self.initial_opt = self.signature = None
        self._warm_snapshot = None
        self._active_cache_key = None
        self.last_prepare_padded = False
        self.last_prepare_capacity = None
        self._length_cache.clear()
        self.lengths.clear()
        runtime_lifecycle.retire_runtime_caches(sys.modules.get(__name__), hard_reset=hard_reset)

    def release_outputs(self, *, prune_staging_caches=False, protected_runtimes=()):
        """Called after the driver has consumed the finished trajectory."""
        from . import runtime_lifecycle
        runtime_lifecycle.release_transient_buffers(
            self.model,
            prune_staging_caches=bool(prune_staging_caches),
            protected_runtimes=protected_runtimes,
            cdu_mod=sys.modules.get(__name__),
        )

    def _apply_design_weights(self, model, helicity, settings, *, fresh):
        model.opt["weights"].update(
            pae=float(settings["weights_pae_intra"]),
            plddt=float(settings["weights_plddt"]),
            i_pae=float(settings["weights_pae_inter"]),
            con=float(settings["weights_con_intra"]),
            i_con=float(settings["weights_con_inter"]),
        )
        model.opt["con"].update(
            num=int(settings["intra_contact_number"]),
            cutoff=float(settings["intra_contact_distance"]),
            binary=False,
            seqsep=9,
        )
        model.opt["i_con"].update(
            num=int(settings["inter_contact_number"]),
            cutoff=float(settings["inter_contact_distance"]),
            binary=False,
        )

        losses = []
        if settings["use_rg_loss"]:
            losses.append(("rg", add_rg_loss, float(settings["weights_rg"])))
        if settings["use_i_ptm_loss"]:
            losses.append(("i_ptm", add_i_ptm_loss, float(settings["weights_iptm"])))
        if settings["use_termini_distance_loss"]:
            losses.append(("NC", add_termini_distance_loss, float(settings["weights_termini_loss"])))
        losses.append(("helix", add_helix_loss, float(helicity)))
        for name, register, weight in losses:
            if fresh:
                register(model, weight)
            else:
                model.opt["weights"][name] = float(weight)

    def prepare(self, starting_pdb, chain, hotspot, length, seed, helicity, settings):
        from . import af2_padding, runtime_lifecycle, val_scan
        _install_colabdesign_runtime_optimizations()
        cdu_mod = sys.modules.get(__name__)
        backend = jax.default_backend()
        _, cuda_limit, cuda_val_limit, metal_upper, metal_disallow = _resolve_backend_pad_limits(
            backend, validation_only=False
        )
        target = _target_pdb_key(starting_pdb)
        length_i = int(length)
        t_len_pad, cap_total, padded_active = self.resolve_design_capacity(
            starting_pdb,
            chain,
            length_i,
            settings=settings,
            cuda_limit=cuda_limit,
            cuda_val_limit=cuda_val_limit,
            target_key=target,
            backend=backend,
            upper_limit=metal_upper,
            disallow_above_limit=metal_disallow,
        )
        design_graph_policy = val_scan.resolve_design_graph_policy_signature(backend=backend)
        cache_key = ("pad", int(cap_total)) if padded_active else length_i
        signature = (
            backend, cuda_limit, cuda_val_limit, target, chain, hotspot,
            settings["af_params_dir"], settings["use_multimer_design"],
            settings["num_recycles_design"], settings["use_rg_loss"],
            settings["use_i_ptm_loss"], settings["use_termini_distance_loss"],
            design_graph_policy,
        )
        warm_key = (
            signature, cache_key, settings["omit_AAs"],
            settings["rm_template_seq_design"], settings["rm_template_sc_design"],
            os.environ.get("FREEBINDCRAFT_METAL_CHUNKING", ""),
            os.environ.get("FREEBINDCRAFT_CUDA_FLASH_CHUNKS", ""),
            os.environ.get("FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE", ""),
        )

        eff_max_slots = self._effective_design_max_slots(
            starting_pdb,
            chain,
            length_i,
            backend=backend,
            effective_total=int(cap_total) if padded_active else None,
        )
        if self.signature is not None and signature != self.signature:
            self.invalidate(hard_reset=(eff_max_slots == 1))
        elif self.max_cached_lengths > 1 and cache_key in self._length_cache:
            if eff_max_slots <= 1 and len(self._length_cache) > 1:
                self._make_room(target_slots=1, keep_length=cache_key)
            self._length_cache.move_to_end(cache_key)
            cached_model, cached_opt, cached_snap = self._length_cache[cache_key]
            if _tree_has_deleted_array(getattr(cached_model, "_model_params", None)):
                self._length_cache.pop(cache_key, None)
                self.lengths.discard(cache_key)
                prev_model = self.model if self.model is not cached_model else None
                self.model = self.initial_opt = self._warm_snapshot = None
                self._active_cache_key = None
                _clear_metal_val_cache(cached_model)
                runtime_lifecycle.release_transient_buffers(
                    prev_model, cached_model, drop_prev_cache=True, clear_jax_caches=False, force_metal_cache_clear=True, cdu_mod=cdu_mod
                )
            else:
                if self.model is not None and self.model is not cached_model:
                    runtime_lifecycle.release_transient_buffers(
                        self.model, clear_jax_caches=False, force_metal_cache_clear=True, cdu_mod=cdu_mod
                    )
                self.model, self.initial_opt, self._warm_snapshot = cached_model, cached_opt, cached_snap
        elif self.max_cached_lengths > 1 and self._length_cache:
            self._make_room(target_slots=eff_max_slots)
            if self.model is not None:
                _release_af_model_state(self.model)
            self.model = self.initial_opt = self._warm_snapshot = None
            self._active_cache_key = None
            hard_reset = (
                not self._length_cache
                or runtime_lifecycle.should_hard_reset_on_pressure(cdu_mod)
            )
            runtime_lifecycle.release_transient_buffers(
                clear_jax_caches=hard_reset, force_metal_cache_clear=True, cdu_mod=cdu_mod
            )
        elif self.model is not None:
            # CUDA prep chooses its subbatch regime on construction across both gradient and forward caps.
            prev_total = int(
                getattr(self.model, "_fbc_padded_capacity", None) or sum(self.model._lengths)
            )
            eff_total = int(cap_total) if padded_active else (self.model._target_len + length_i)
            crosses_boundary = (
                backend != "metal"
                and (
                    (prev_total > cuda_limit) != (eff_total > cuda_limit)
                    or (prev_total > cuda_val_limit) != (eff_total > cuda_val_limit)
                )
            )
            params_deleted = _tree_has_deleted_array(getattr(self.model, "_model_params", None))
            if cache_key not in self.lengths or crosses_boundary or params_deleted:
                self.invalidate(hard_reset=True)

        fresh = self.model is None
        self.last_prepare_fresh = fresh
        self.last_prepare_padded = bool(padded_active)
        self.last_prepare_capacity = int(cap_total) if padded_active else None
        if cache_key in self.lengths and not fresh:
            if padded_active:
                vprint(
                    f"[AF2] Reusing padded design bucket cap={cap_total} for binder length {length_i}"
                )
            else:
                vprint(f"[AF2] Reusing design runtime for binder length {length_i}")
        try:
            if fresh:
                self.model = mk_afdesign_model(
                    protocol="binder",
                    debug=False,
                    data_dir=settings["af_params_dir"],
                    use_multimer=settings["use_multimer_design"],
                    num_recycles=settings["num_recycles_design"],
                    best_metric="loss",
                )
                self.initial_opt = copy_dict(self.model.opt)
            model = self.model
            snap = self._warm_snapshot
            can_fast_warm = (
                not fresh
                and snap is not None
                and snap["key"] == warm_key
                and model.prep_inputs == snap["prep_fn"]
                and not _tree_has_deleted_array(snap["inputs"])
            )
            if padded_active:
                cap_binder = int(cap_total) - int(t_len_pad)
                if can_fast_warm:
                    model._inputs = copy_dict(snap["inputs"])
                    model._opt = copy_dict(snap["opt"])
                    model.opt = copy_dict(snap["opt"])
                else:
                    model.opt = copy_dict(self.initial_opt)
                    if getattr(model, "_fbc_padded_design", False):
                        model._fbc_real_binder_len = cap_binder
                    model.prep_inputs(
                        pdb_filename=starting_pdb,
                        chain=chain,
                        binder_len=cap_binder,
                        hotspot=hotspot,
                        seed=seed,
                        rm_aa=settings["omit_AAs"],
                        rm_target_seq=settings["rm_template_seq_design"],
                        rm_target_sc=settings["rm_template_sc_design"],
                    )
                    af2_padding.install_padded_design_model(
                        model,
                        capacity=int(cap_total),
                        target_len=int(t_len_pad),
                    )
                    self._apply_design_weights(model, helicity, settings, fresh=fresh)
                    ok_cb, cb_reason = af2_padding.validate_padded_design_callbacks(model)
                    if not ok_cb:
                        raise RuntimeError(f"Unsupported callback for padded design: {cb_reason}")
                    base_inputs = copy_dict(model._inputs)
                    base_inputs.pop("prev", None)
                    base_inputs.pop("opt", None)
                    self._warm_snapshot = {
                        "key": warm_key,
                        "inputs": base_inputs,
                        "opt": copy_dict(model._opt),
                        "prep_fn": model.prep_inputs,
                    }
                af2_padding.configure_padded_design_length(
                    model,
                    target_len=int(t_len_pad),
                    binder_len=length_i,
                    capacity=int(cap_total),
                )
                model.restart(seed=seed, rm_aa=settings["omit_AAs"])
                self._apply_design_weights(model, helicity, settings, fresh=False)
                af2_padding.normalize_design_opt_scalars(model.opt)
            elif can_fast_warm:
                model._inputs = copy_dict(snap["inputs"])
                model._opt = copy_dict(snap["opt"])
                model.opt = copy_dict(snap["opt"])
                model.restart(seed=seed, rm_aa=settings["omit_AAs"])
                self._apply_design_weights(model, helicity, settings, fresh=False)
            else:
                # prep_inputs snapshots opt as restart defaults and runs Metal's memory preflight.
                model.opt = copy_dict(self.initial_opt)
                model.prep_inputs(
                    pdb_filename=starting_pdb,
                    chain=chain,
                    binder_len=length_i,
                    hotspot=hotspot,
                    seed=seed,
                    rm_aa=settings["omit_AAs"],
                    rm_target_seq=settings["rm_template_seq_design"],
                    rm_target_sc=settings["rm_template_sc_design"],
                )
                self._apply_design_weights(model, helicity, settings, fresh=fresh)
                base_inputs = copy_dict(model._inputs)
                base_inputs.pop("prev", None)
                base_inputs.pop("opt", None)
                self._warm_snapshot = {
                    "key": warm_key,
                    "inputs": base_inputs,
                    "opt": copy_dict(model._opt),
                    "prep_fn": model.prep_inputs,
                }
            design_lock_shape = runtime_lifecycle.design_compile_key(
                model,
                length_i,
                settings,
                cdu_mod,
                padded_capacity=int(cap_total) if padded_active else None,
            )
            runtime_lifecycle.wrap_model_first_compile_lock(
                model, role="grad_fn", shape_key=design_lock_shape, cdu_mod=cdu_mod
            )
            runtime_lifecycle.wrap_model_first_compile_lock(
                model, role="fn", shape_key=design_lock_shape, cdu_mod=cdu_mod
            )
        except Exception:
            # Preparation mutates the model incrementally. Retire a partially prepared runner.
            self.invalidate(hard_reset=True)
            raise

        self.signature = signature
        self._active_cache_key = cache_key
        self.lengths.add(cache_key)
        if self.max_cached_lengths > 1:
            if eff_max_slots > 1 and str(backend).lower() in ("gpu", "cuda"):
                try:
                    from . import contracts, cuda_utils

                    eff_vram = float(cuda_utils._effective_gpu_vram_gib())
                    m_cap = getattr(self.model, "_fbc_padded_capacity", None)
                    m_tot = int(m_cap) if m_cap is not None else (
                        int(sum(self.model._lengths)) if getattr(self.model, "_lengths", None) else None
                    )
                    if m_tot is not None and contracts.is_expanded_cuda_unchunked_tier(m_tot, eff_vram):
                        eff_max_slots = 1
                except Exception:
                    pass
            if eff_max_slots <= 1 and self._length_cache:
                self._make_room(target_slots=1, keep_length=cache_key)
            self._length_cache[cache_key] = (self.model, self.initial_opt, self._warm_snapshot)
            self._length_cache.move_to_end(cache_key)
        return model


class ValidationModelRuntime:
    """Cached complex and lazy monomer AF2 validation models with bounded LRU & adaptive padding."""

    def __init__(self, max_cached_lengths=None, *, max_binder_lengths=None, length_range=None):
        from . import af2_padding

        self.complex_model = None
        self.complex_signature = None
        self.binder_model = None
        self.binder_signature = None
        self.length = None
        self._active_complex_key = None
        self._active_binder_key = None
        self.last_complex_fresh = True
        self.last_binder_fresh = True
        self.last_complex_padded = False
        self.last_binder_padded = False
        self.last_complex_capacity = None
        self.last_binder_capacity = None
        if max_cached_lengths is None:
            _, max_cached_lengths, binder_default = _default_runtime_role_slots()
        else:
            binder_default = max_cached_lengths
        self.max_complex_lengths = max(1, int(max_cached_lengths))
        self.max_binder_lengths = max(1, int(binder_default if max_binder_lengths is None else max_binder_lengths))
        # Use the coupled single-length path only when both roles are singletons.
        self.max_cached_lengths = max(self.max_complex_lengths, self.max_binder_lengths)
        self._length_range = (
            af2_padding.normalize_length_range(length_range)
            if length_range is not None
            else af2_padding.parse_length_range_env()
        )
        self._target_len_cache = {}
        self._complex_cache = OrderedDict()
        self._binder_cache = OrderedDict()
        self._lock = threading.RLock()

    def configure_length_range(self, min_length, max_length=None):
        """Set inclusive campaign binder length range ``(min_len, max_len)`` for adaptive padding."""
        from . import af2_padding

        with self._lock:
            if max_length is None:
                self._length_range = af2_padding.normalize_length_range(min_length)
            else:
                self._length_range = af2_padding.normalize_length_range((min_length, max_length))

    def _effective_length_range(self):
        from . import af2_padding

        if self._length_range is not None:
            return self._length_range
        return af2_padding.parse_length_range_env()

    def _get_target_len(self, starting_pdb, chain, target_key=None):
        from . import af2_padding

        tkey = target_key if target_key is not None else _target_pdb_key(starting_pdb)
        cache_id = (tkey, str(chain))
        cached = self._target_len_cache.get(cache_id)
        if cached is not None:
            return cached
        n = af2_padding.count_target_residues(starting_pdb, chain)
        if n is not None and n > 0:
            self._target_len_cache[cache_id] = int(n)
            return int(n)
        return None

    def _default_cuda_limit(self):
        """Return canonical CUDA/Metal validation cap shared across capacity queries."""
        return _resolve_backend_pad_limits(validation_only=True)[1]

    def resolve_complex_capacity(
        self,
        starting_pdb,
        chain,
        length,
        *,
        cuda_limit=None,
        target_key=None,
        backend=None,
        upper_limit=None,
        disallow_above_limit=None,
    ):
        """Return ``(target_len, capacity_or_total, padded_active)`` for complex validation."""
        from . import af2_padding

        length_i = int(length)
        mode = af2_padding.parse_pad_mode(af2_padding.PAD_VALIDATION_ENV, default="auto")
        if mode == "off":
            return None, length_i, False
        lrange = self._effective_length_range()
        eff_backend_hint = (
            str(backend).lower()
            if backend is not None
            else (
                str(jax.default_backend()).lower()
                if hasattr(jax, "default_backend")
                else "cpu"
            )
        )
        allow_tpu_align = eff_backend_hint == "tpu" and af2_padding.tpu_align32_enabled()
        if mode == "auto" and lrange is None and not allow_tpu_align:
            return None, length_i, False
        if (
            mode == "auto"
            and lrange is not None
            and (lrange[1] - lrange[0] + 1) <= self.max_complex_lengths
            and not allow_tpu_align
        ):
            return None, length_i, False
        t_len = self._get_target_len(starting_pdb, chain, target_key=target_key)
        if t_len is None:
            return None, length_i, False
        eff_backend, resolved_cuda_limit, _, eff_upper, eff_disallow_above = _resolve_backend_pad_limits(
            backend,
            validation_only=True,
            cuda_limit=cuda_limit,
            upper_limit=upper_limit,
            disallow_above_limit=disallow_above_limit,
        )
        min_tot = (t_len + lrange[0]) if lrange is not None else None
        max_tot = (t_len + lrange[1]) if lrange is not None else None
        cap, active = af2_padding.resolve_validation_capacity(
            t_len + length_i,
            min_total=min_tot,
            max_total=max_tot,
            slots=self.max_complex_lengths,
            cuda_limit=resolved_cuda_limit,
            mode=mode,
            backend=eff_backend,
            upper_limit=eff_upper,
            disallow_above_limit=eff_disallow_above,
        )
        return t_len, cap, active

    def resolve_binder_capacity(
        self,
        length,
        *,
        cuda_limit=None,
        backend=None,
        upper_limit=None,
        disallow_above_limit=None,
    ):
        """Return ``(capacity_or_length, padded_active)`` for monomer validation."""
        from . import af2_padding

        length_i = int(length)
        mode = af2_padding.parse_pad_mode(af2_padding.PAD_VALIDATION_ENV, default="auto")
        if mode == "off":
            return length_i, False
        lrange = self._effective_length_range()
        min_b = lrange[0] if lrange is not None else None
        max_b = lrange[1] if lrange is not None else None
        eff_backend, resolved_cuda_limit, _, eff_upper, eff_disallow_above = _resolve_backend_pad_limits(
            backend,
            validation_only=True,
            cuda_limit=cuda_limit,
            upper_limit=upper_limit,
            disallow_above_limit=disallow_above_limit,
        )
        return af2_padding.resolve_validation_capacity(
            length_i,
            min_total=min_b,
            max_total=max_b,
            slots=self.max_binder_lengths,
            cuda_limit=resolved_cuda_limit,
            mode=mode,
            backend=eff_backend,
            upper_limit=eff_upper,
            disallow_above_limit=eff_disallow_above,
        )

    def has_warm_complex(self, starting_pdb, chain, length, *, cuda_limit=None):
        """Return True when the exact or padded bucket model covering ``length`` is resident."""
        with self._lock:
            length_i = int(length)
            if length_i in self._complex_cache:
                return True
            try:
                _, cap, active = self.resolve_complex_capacity(
                    starting_pdb, chain, length_i, cuda_limit=cuda_limit
                )
            except Exception:
                return False
            return bool(active and ("pad", int(cap)) in self._complex_cache)

    def has_warm_binder(self, length, *, cuda_limit=None):
        """Return True when the exact or padded monomer bucket model covering ``length`` is resident."""
        with self._lock:
            length_i = int(length)
            if length_i in self._binder_cache:
                return True
            try:
                cap, active = self.resolve_binder_capacity(length_i, cuda_limit=cuda_limit)
            except Exception:
                return False
            return bool(active and ("pad", int(cap)) in self._binder_cache)

    @property
    def complex_lengths(self):
        return set(self._complex_cache.keys()) if self._complex_cache else ({self.length} if self.complex_model is not None and self.length is not None else set())

    @property
    def binder_lengths(self):
        return set(self._binder_cache.keys()) if self._binder_cache else ({self.length} if self.binder_model is not None and self.length is not None else set())

    def invalidate(self, *, hard_reset=False):
        """Release compiled complex/monomer validation models without wiping unrelated JAX caches."""
        with self._lock:
            if (
                self.complex_model is None
                and self.binder_model is None
                and self.length is None
                and not self._complex_cache
                and not self._binder_cache
            ):
                return
            retired = []
            seen_ids = set()
            for model in (
                [self.complex_model, self.binder_model]
                + [entry[0] for entry in self._complex_cache.values()]
                + [entry[0] for entry in self._binder_cache.values()]
            ):
                if model is not None and id(model) not in seen_ids:
                    seen_ids.add(id(model))
                    retired.append(model)
            self.complex_model = self.complex_signature = None
            self.binder_model = self.binder_signature = None
            self.length = None
            self._active_complex_key = None
            self._active_binder_key = None
            self.last_complex_padded = False
            self.last_binder_padded = False
            self.last_complex_capacity = None
            self.last_binder_capacity = None
            self._complex_cache.clear()
            self._binder_cache.clear()
            for model in retired:
                _release_af_model_state(model)
                _clear_metal_val_cache(model)
                if hasattr(model, "_fbc_zero_prev_cache"):
                    delattr(model, "_fbc_zero_prev_cache")
            del retired, model
            from . import runtime_lifecycle
            runtime_lifecycle.release_transient_buffers(
                drop_prev_cache=True,
                clear_jax_caches=bool(hard_reset),
                cdu_mod=sys.modules.get(__name__),
            )

    def release_outputs(self, *, prune_staging_caches=False):
        """Clear transient prediction buffers while keeping compiled models warm."""
        with self._lock:
            models = []
            seen_ids = set()
            for model in (
                [self.complex_model, self.binder_model]
                + [entry[0] for entry in self._complex_cache.values()]
                + [entry[0] for entry in self._binder_cache.values()]
            ):
                if model is not None and id(model) not in seen_ids:
                    seen_ids.add(id(model))
                    models.append(model)
            from . import runtime_lifecycle
            runtime_lifecycle.release_transient_buffers(
                *models,
                reset_tmp_schema=True,
                clear_jax_caches=False,
                prune_staging_caches=bool(prune_staging_caches),
                protected_runtimes=(self,),
                cdu_mod=sys.modules.get(__name__),
            )

    def _sync_active_length(self, length, *, complex_key=None, binder_key=None):
        self.length = length
        c_key = length if complex_key is None else complex_key
        b_key = length if binder_key is None else binder_key
        self._active_complex_key = c_key
        self._active_binder_key = b_key
        c_entry = self._complex_cache.get(c_key)
        self.complex_model, self.complex_signature = c_entry if c_entry is not None else (None, None)
        b_entry = self._binder_cache.get(b_key)
        self.binder_model, self.binder_signature = b_entry if b_entry is not None else (None, None)

    def get_complex_model(self, starting_pdb, chain, trajectory_pdb, length, settings, multimer_validation, *, isolate_rng=True):
        """Return a prepared complex validation model, reusing weights and XLA graphs when possible."""
        from . import af2_padding, runtime_lifecycle, val_scan
        with self._lock:
            _install_colabdesign_runtime_optimizations()
            cdu_mod = sys.modules.get(__name__)
            backend = jax.default_backend()
            _, cuda_limit, _, metal_upper, metal_disallow = _resolve_backend_pad_limits(
                backend, validation_only=True
            )
            use_trajectory_template = bool(settings["predict_initial_guess"] or settings["predict_bigbang"])
            target_key = _target_pdb_key(starting_pdb)
            length_i = int(length)
            t_len, cap_total, padded_active = self.resolve_complex_capacity(
                starting_pdb,
                chain,
                length_i,
                cuda_limit=cuda_limit,
                target_key=target_key,
                backend=backend,
                upper_limit=metal_upper,
                disallow_above_limit=metal_disallow,
            )
            cache_key = ("pad", int(cap_total)) if padded_active else length_i
            cap_binder = int(cap_total) - int(t_len) if padded_active else length_i
            cap_mono_for_len, mono_padded_for_len = self.resolve_binder_capacity(
                length_i,
                cuda_limit=cuda_limit,
                backend=backend,
                upper_limit=metal_upper,
                disallow_above_limit=metal_disallow,
            )
            binder_key_for_len = ("pad", int(cap_mono_for_len)) if mono_padded_for_len else length_i
            val_policy_sig = val_scan.resolve_validation_policy_signature(settings, backend=backend)
            signature = (
                backend,
                cuda_limit,
                target_key,
                chain,
                settings["af_params_dir"],
                bool(multimer_validation),
                int(settings["num_recycles_validation"]),
                bool(settings["predict_initial_guess"]),
                bool(settings["predict_bigbang"]),
                bool(settings["rm_template_seq_predict"]),
                bool(settings["rm_template_sc_predict"]),
                cache_key,
                *val_policy_sig,
            )

            if self.max_complex_lengths == 1 and self.max_binder_lengths == 1:
                eff_total = int(cap_total) if padded_active else (
                    (self.complex_model._target_len + length_i) if self.complex_model is not None else length_i
                )
                prev_total = (
                    int(getattr(self.complex_model, "_fbc_padded_capacity", None) or sum(self.complex_model._lengths))
                    if self.complex_model is not None
                    else eff_total
                )
                crosses_boundary = (
                    self.complex_model is not None
                    and backend != "metal"
                    and (prev_total > cuda_limit) != (eff_total > cuda_limit)
                )
                params_deleted = (
                    self.complex_model is not None
                    and _tree_has_deleted_array(getattr(self.complex_model, "_model_params", None))
                )
                if self._active_complex_key not in (None, cache_key):
                    self.invalidate(hard_reset=False)
                elif self.complex_model is not None and (signature != self.complex_signature or crosses_boundary or params_deleted):
                    old_model = self.complex_model
                    self.complex_model = self.complex_signature = None
                    self._complex_cache.clear()
                    _release_af_model_state(old_model)
                    _clear_metal_val_cache(old_model)
                    if hasattr(old_model, "_fbc_zero_prev_cache"):
                        delattr(old_model, "_fbc_zero_prev_cache")
                    del old_model
                    runtime_lifecycle.release_transient_buffers(
                        drop_prev_cache=True, clear_jax_caches=False, cdu_mod=cdu_mod
                    )
            else:
                cached = self._complex_cache.get(cache_key)
                if cached is not None:
                    cached_model, cached_sig = cached
                    eff_total = int(cap_total) if padded_active else (cached_model._target_len + length_i)
                    prev_total = int(
                        getattr(cached_model, "_fbc_padded_capacity", None) or sum(cached_model._lengths)
                    )
                    crosses_boundary = (
                        backend != "metal"
                        and (prev_total > cuda_limit) != (eff_total > cuda_limit)
                    )
                    params_deleted = _tree_has_deleted_array(getattr(cached_model, "_model_params", None))
                    if cached_sig != signature or crosses_boundary or params_deleted:
                        self._complex_cache.pop(cache_key, None)
                        if self.complex_model is cached_model:
                            self.complex_model = self.complex_signature = None
                        _release_af_model_state(cached_model)
                        _clear_metal_val_cache(cached_model)
                        if hasattr(cached_model, "_fbc_zero_prev_cache"):
                            delattr(cached_model, "_fbc_zero_prev_cache")
                        del cached_model, cached_sig, cached
                        cached = None
                        runtime_lifecycle.release_transient_buffers(
                            drop_prev_cache=True, clear_jax_caches=False, force_metal_cache_clear=True, cdu_mod=cdu_mod
                        )
                    else:
                        self._complex_cache.move_to_end(cache_key)
                        if self.complex_model is not None and self.complex_model is not cached_model:
                            runtime_lifecycle.release_transient_buffers(
                                self.complex_model, reset_tmp_schema=True, clear_jax_caches=False, force_metal_cache_clear=True, cdu_mod=cdu_mod
                            )
                        self._sync_active_length(
                            length_i, complex_key=cache_key, binder_key=binder_key_for_len
                        )
                if cached is None:
                    prev_active = self.complex_model
                    evicted = []
                    while len(self._complex_cache) >= self.max_complex_lengths:
                        _, (ev_model, _) = self._complex_cache.popitem(last=False)
                        _release_af_model_state(ev_model)
                        _clear_metal_val_cache(ev_model)
                        if hasattr(ev_model, "_fbc_zero_prev_cache"):
                            delattr(ev_model, "_fbc_zero_prev_cache")
                        evicted.append(ev_model)
                        del ev_model
                    if prev_active is not None and all(prev_active is not m for m in evicted):
                        _release_af_model_state(prev_active, reset_tmp_schema=True)
                    had_eviction = bool(evicted or prev_active is not None)
                    self._sync_active_length(
                        length_i, complex_key=cache_key, binder_key=binder_key_for_len
                    )
                    # Drop strong references to evicted models BEFORE allocating the replacement.
                    del evicted, prev_active
                    if had_eviction:
                        hard_reset = runtime_lifecycle.should_hard_reset_on_pressure(cdu_mod)
                        runtime_lifecycle.release_transient_buffers(
                            drop_prev_cache=True, clear_jax_caches=hard_reset, force_metal_cache_clear=True, cdu_mod=cdu_mod
                        )

            fresh = self.complex_model is None
            self.last_complex_fresh = fresh
            self.last_complex_padded = bool(padded_active)
            self.last_complex_capacity = int(cap_total) if padded_active else None
            try:
                if fresh:
                    self.complex_model = mk_afdesign_model(
                        protocol="binder",
                        num_recycles=settings["num_recycles_validation"],
                        data_dir=settings["af_params_dir"],
                        use_multimer=multimer_validation,
                        use_initial_guess=settings["predict_initial_guess"],
                        use_initial_atom_pos=settings["predict_bigbang"],
                    )
                else:
                    if padded_active:
                        vprint(
                            f"[AF2] Reusing padded validation complex bucket cap={cap_total} "
                            f"for binder length {length_i}"
                        )
                    else:
                        vprint(f"[AF2] Reusing validation complex model for binder length {length_i}")

                if padded_active:
                    if fresh:
                        _rng_ctx = (
                            runtime_lifecycle.isolated_model_prep_rng(self.complex_model, cdu_mod=cdu_mod)
                            if isolate_rng
                            else contextlib.nullcontext()
                        )
                        with _rng_ctx:
                            self.complex_model.prep_inputs(
                                pdb_filename=starting_pdb,
                                chain=chain,
                                binder_len=cap_binder,
                                rm_target_seq=settings["rm_template_seq_predict"],
                                rm_target_sc=settings["rm_template_sc_predict"],
                                rm_template_ic=bool(use_trajectory_template),
                                validation_only=True,
                            )
                        af2_padding.install_padded_validation_model(
                            self.complex_model,
                            capacity=int(cap_total),
                            target_len=int(t_len),
                        )
                    if use_trajectory_template:
                        af2_padding.update_padded_trajectory_template(
                            self.complex_model,
                            trajectory_pdb=trajectory_pdb,
                            target_len=int(t_len),
                            binder_len=length_i,
                            capacity=int(cap_total),
                            settings=settings,
                        )
                    af2_padding.configure_padded_validation_length(
                        self.complex_model,
                        target_len=int(t_len),
                        binder_len=length_i,
                        capacity=int(cap_total),
                    )
                elif fresh or use_trajectory_template:
                    _rng_ctx = (
                        runtime_lifecycle.isolated_model_prep_rng(self.complex_model, cdu_mod=cdu_mod)
                        if isolate_rng
                        else contextlib.nullcontext()
                    )
                    with _rng_ctx:
                        if use_trajectory_template:
                            self.complex_model.prep_inputs(
                                pdb_filename=trajectory_pdb,
                                chain="A",
                                binder_chain="B",
                                binder_len=length_i,
                                use_binder_template=True,
                                rm_target_seq=settings["rm_template_seq_predict"],
                                rm_target_sc=settings["rm_template_sc_predict"],
                                rm_template_ic=True,
                                validation_only=True,
                            )
                        else:
                            self.complex_model.prep_inputs(
                                pdb_filename=starting_pdb,
                                chain=chain,
                                binder_len=length_i,
                                rm_target_seq=settings["rm_template_seq_predict"],
                                rm_target_sc=settings["rm_template_sc_predict"],
                                validation_only=True,
                            )
                val_scan.configure_validation_scan(self.complex_model, settings)
                val_complex_lock_shape = runtime_lifecycle.build_val_complex_shape_key(
                    starting_pdb,
                    chain,
                    length_i,
                    settings,
                    multimer_validation,
                    cuda_limit=cuda_limit,
                    padded_capacity=int(cap_total) if padded_active else None,
                    cdu_mod=cdu_mod,
                )
                runtime_lifecycle.wrap_model_first_compile_lock(
                    self.complex_model, role="fn", shape_key=val_complex_lock_shape, cdu_mod=cdu_mod
                )
            except Exception:
                failed = self.complex_model
                self.complex_model = self.complex_signature = None
                self._complex_cache.pop(cache_key, None)
                _release_af_model_state(failed)
                _clear_metal_val_cache(failed)
                if failed is not None and hasattr(failed, "_fbc_zero_prev_cache"):
                    delattr(failed, "_fbc_zero_prev_cache")
                del failed
                runtime_lifecycle.release_transient_buffers(
                    drop_prev_cache=True, clear_jax_caches=False, cdu_mod=cdu_mod
                )
                raise

            self.complex_signature = signature
            self.length = length_i
            self._active_complex_key = cache_key
            self._complex_cache[cache_key] = (self.complex_model, signature)
            self._complex_cache.move_to_end(cache_key)
            return self.complex_model

    def get_binder_model(self, length, settings, multimer_validation, *, isolate_rng=True):
        """Lazily create or reuse the monomer validation model for ``length``."""
        from . import af2_padding, runtime_lifecycle, val_scan
        with self._lock:
            _install_colabdesign_runtime_optimizations()
            cdu_mod = sys.modules.get(__name__)
            backend = jax.default_backend()
            _, cuda_limit, _, metal_upper, metal_disallow = _resolve_backend_pad_limits(
                backend, validation_only=True
            )
            length_i = int(length)
            cap_mono, padded_active = self.resolve_binder_capacity(
                length_i,
                cuda_limit=cuda_limit,
                backend=backend,
                upper_limit=metal_upper,
                disallow_above_limit=metal_disallow,
            )
            cache_key = ("pad", int(cap_mono)) if padded_active else length_i
            val_policy_sig = val_scan.resolve_validation_policy_signature(settings, backend=backend)
            signature = (
                backend,
                cuda_limit,
                settings["af_params_dir"],
                bool(multimer_validation),
                int(settings["num_recycles_validation"]),
                cache_key,
                *val_policy_sig,
            )

            if self.max_complex_lengths == 1 and self.max_binder_lengths == 1:
                params_deleted = (
                    self.binder_model is not None
                    and _tree_has_deleted_array(getattr(self.binder_model, "_model_params", None))
                )
                if self._active_binder_key not in (None, cache_key):
                    self.invalidate(hard_reset=False)
                elif self.binder_model is not None and (signature != self.binder_signature or params_deleted):
                    old_model = self.binder_model
                    self.binder_model = self.binder_signature = None
                    self._binder_cache.clear()
                    _release_af_model_state(old_model)
                    _clear_metal_val_cache(old_model)
                    if hasattr(old_model, "_fbc_zero_prev_cache"):
                        delattr(old_model, "_fbc_zero_prev_cache")
                    del old_model
                    runtime_lifecycle.release_transient_buffers(
                        drop_prev_cache=True, clear_jax_caches=False, cdu_mod=cdu_mod
                    )
            else:
                cached = self._binder_cache.get(cache_key)
                if cached is not None:
                    cached_model, cached_sig = cached
                    params_deleted = _tree_has_deleted_array(getattr(cached_model, "_model_params", None))
                    if cached_sig != signature or params_deleted:
                        self._binder_cache.pop(cache_key, None)
                        if self.binder_model is cached_model:
                            self.binder_model = self.binder_signature = None
                        _release_af_model_state(cached_model)
                        _clear_metal_val_cache(cached_model)
                        if hasattr(cached_model, "_fbc_zero_prev_cache"):
                            delattr(cached_model, "_fbc_zero_prev_cache")
                        del cached_model, cached_sig, cached
                        cached = None
                        runtime_lifecycle.release_transient_buffers(
                            drop_prev_cache=True, clear_jax_caches=False, force_metal_cache_clear=True, cdu_mod=cdu_mod
                        )
                    else:
                        self._binder_cache.move_to_end(cache_key)
                        if self.binder_model is not None and self.binder_model is not cached_model:
                            runtime_lifecycle.release_transient_buffers(
                                self.binder_model, reset_tmp_schema=True, clear_jax_caches=False, force_metal_cache_clear=True, cdu_mod=cdu_mod
                            )
                        self._sync_active_length(
                            length_i,
                            complex_key=self._active_complex_key if self.length == length_i else length_i,
                            binder_key=cache_key,
                        )
                if cached is None:
                    prev_active = self.binder_model
                    evicted = []
                    while len(self._binder_cache) >= self.max_binder_lengths:
                        _, (ev_model, _) = self._binder_cache.popitem(last=False)
                        _release_af_model_state(ev_model)
                        _clear_metal_val_cache(ev_model)
                        if hasattr(ev_model, "_fbc_zero_prev_cache"):
                            delattr(ev_model, "_fbc_zero_prev_cache")
                        evicted.append(ev_model)
                        del ev_model
                    if prev_active is not None and all(prev_active is not m for m in evicted):
                        _release_af_model_state(prev_active, reset_tmp_schema=True)
                    had_eviction = bool(evicted or prev_active is not None)
                    self._sync_active_length(
                        length_i,
                        complex_key=self._active_complex_key if self.length == length_i else length_i,
                        binder_key=cache_key,
                    )
                    # Drop strong references to evicted models BEFORE allocating the replacement.
                    del evicted, prev_active
                    if had_eviction:
                        hard_reset = runtime_lifecycle.should_hard_reset_on_pressure(cdu_mod)
                        runtime_lifecycle.release_transient_buffers(
                            drop_prev_cache=True, clear_jax_caches=hard_reset, force_metal_cache_clear=True, cdu_mod=cdu_mod
                        )

            fresh = self.binder_model is None
            self.last_binder_fresh = fresh
            self.last_binder_padded = bool(padded_active)
            self.last_binder_capacity = int(cap_mono) if padded_active else None
            try:
                if fresh:
                    self.binder_model = mk_afdesign_model(
                        protocol="hallucination",
                        use_templates=False,
                        initial_guess=False,
                        use_initial_atom_pos=False,
                        num_recycles=settings["num_recycles_validation"],
                        data_dir=settings["af_params_dir"],
                        use_multimer=multimer_validation,
                    )
                    _rng_ctx = (
                        runtime_lifecycle.isolated_model_prep_rng(self.binder_model, cdu_mod=cdu_mod)
                        if isolate_rng
                        else contextlib.nullcontext()
                    )
                    with _rng_ctx:
                        self.binder_model.prep_inputs(
                            length=int(cap_mono) if padded_active else length_i,
                            validation_only=True,
                        )
                    if padded_active:
                        af2_padding.install_padded_validation_model(
                            self.binder_model,
                            capacity=int(cap_mono),
                            target_len=0,
                        )
                else:
                    if padded_active:
                        vprint(
                            f"[AF2] Reusing padded validation monomer bucket cap={cap_mono} "
                            f"for binder length {length_i}"
                        )
                    else:
                        vprint(f"[AF2] Reusing validation monomer model for binder length {length_i}")

                if padded_active:
                    af2_padding.configure_padded_validation_length(
                        self.binder_model,
                        target_len=0,
                        binder_len=length_i,
                        capacity=int(cap_mono),
                    )
                val_scan.configure_validation_scan(self.binder_model, settings)
                val_binder_lock_shape = runtime_lifecycle.build_val_binder_shape_key(
                    length_i,
                    settings,
                    multimer_validation,
                    cuda_limit=cuda_limit,
                    padded_capacity=int(cap_mono) if padded_active else None,
                    cdu_mod=cdu_mod,
                )
                runtime_lifecycle.wrap_model_first_compile_lock(
                    self.binder_model, role="fn", shape_key=val_binder_lock_shape, cdu_mod=cdu_mod
                )
            except Exception:
                failed = self.binder_model
                self.binder_model = self.binder_signature = None
                self._binder_cache.pop(cache_key, None)
                _release_af_model_state(failed)
                _clear_metal_val_cache(failed)
                if failed is not None and hasattr(failed, "_fbc_zero_prev_cache"):
                    delattr(failed, "_fbc_zero_prev_cache")
                del failed
                runtime_lifecycle.release_transient_buffers(
                    drop_prev_cache=True, clear_jax_caches=False, cdu_mod=cdu_mod
                )
                raise

            self.binder_signature = signature
            self.length = length_i
            self._active_binder_key = cache_key
            self._binder_cache[cache_key] = (self.binder_model, signature)
            self._binder_cache.move_to_end(cache_key)
            return self.binder_model


@contextlib.contextmanager
def _observe_method_durations(obj, method_name, out_list):
    """Temporarily wrap an instance method to collect per-call monotonic durations."""
    if out_list is None or not hasattr(obj, method_name):
        yield
        return
    had_own = method_name in getattr(obj, "__dict__", {})
    orig_attr = obj.__dict__[method_name] if had_own else None
    orig_callable = getattr(obj, method_name)

    def _wrapped(*args, **kwargs):
        t0 = time.monotonic()
        try:
            return orig_callable(*args, **kwargs)
        finally:
            out_list.append(time.monotonic() - t0)

    setattr(obj, method_name, _wrapped)
    try:
        yield
    finally:
        if had_own:
            setattr(obj, method_name, orig_attr)
        elif method_name in getattr(obj, "__dict__", {}):
            delattr(obj, method_name)


@contextlib.contextmanager
def _early_exit_step_hook_context(af_model, controller):
    """Install pipeline-safe early-exit hook (works with both fast_design and stock ColabDesign)."""
    if controller is None or (not controller.policy.active) or (not controller.policy.enforcing):
        yield
        return

    prev_hook = getattr(af_model, "_fbc_early_exit_hook", None)
    af_model._fbc_early_exit_hook = controller
    use_fallback_step_wrap = not bool(getattr(af_model.design, "_fbc_async_design", False))
    had_own_step = False
    orig_step = None
    if use_fallback_step_wrap:
        had_own_step = "step" in getattr(af_model, "__dict__", {})
        orig_step = af_model.__dict__["step"] if had_own_step else getattr(af_model, "step")

        def _ee_wrapped_step(*args, **kwargs):
            res = orig_step(*args, **kwargs)
            cur_step = len(getattr(af_model, "_tmp", {}).get("log", ()))
            if controller.wants_checkpoint(cur_step):
                controller.check_step(af_model, cur_step)
            return res

        af_model.step = _ee_wrapped_step
    try:
        yield
    finally:
        if prev_hook is None:
            if "_fbc_early_exit_hook" in getattr(af_model, "__dict__", {}):
                delattr(af_model, "_fbc_early_exit_hook")
        else:
            af_model._fbc_early_exit_hook = prev_hook
        if use_fallback_step_wrap:
            if had_own_step:
                af_model.step = orig_step
            elif "step" in getattr(af_model, "__dict__", {}):
                delattr(af_model, "step")


# hallucinate a binder
def binder_hallucination(design_name, starting_pdb, chain, target_hotspot_residues, length, seed, helicity_value, design_models, advanced_settings, design_paths, failure_csv, runtime=None, telemetry=None, bg_compiler=None, early_exit_controller=None):
    from . import runtime_lifecycle
    from .early_exit import EarlyExitTriggered
    cdu_mod = sys.modules.get(__name__)
    model_pdb_path = os.path.join(design_paths["Trajectory"], design_name+".pdb")
    bypass_gates = os.environ.get("FREEBINDCRAFT_BENCH_BYPASS_DESIGN_GATES", "").strip() == "1"
    t0 = time.time()
    t_prep_mono = time.monotonic()
    if runtime is None:
        runtime_lifecycle.release_transient_buffers(cdu_mod=cdu_mod)
        runtime = TrajectoryDesignRuntime(max_cached_lengths=1)
    af_model = runtime.prepare(starting_pdb, chain, target_hotspot_residues or None, length, seed,
                               helicity_value, advanced_settings)
    af_model._fbc_keep_heavy_aux = bool(advanced_settings.get("save_trajectory_pickle", False))
    af_model._fbc_skip_traj_capture = not bool(advanced_settings.get("save_design_animations", False))
    prep_s = time.monotonic() - t_prep_mono
    design_cache_hit = not bool(getattr(runtime, "last_prepare_fresh", True))
    if telemetry is not None:
        telemetry.add_sub("af2_prepare_s", prep_s)
        telemetry.design_cache_hit = design_cache_hit
        telemetry.design_padded_capacity = (
            getattr(af_model, "_fbc_padded_capacity", None)
            if getattr(af_model, "_fbc_padded_design", False)
            else None
        )
        telemetry.L_target = getattr(af_model, "_target_len", None)
        telemetry.L_binder = getattr(af_model, "_binder_len", length)
        if telemetry.L_target is not None and telemetry.L_binder is not None:
            telemetry.N_total = int(telemetry.L_target) + int(telemetry.L_binder)
        telemetry.gates_bypassed = bypass_gates
    vprint(f"[AF2] Prepared binder model and inputs in {time.time()-t0:.2f}s")

    # calculate the number of mutations to do based on the length of the protein
    greedy_tries = math.ceil(length * (advanced_settings["greedy_percentage"] / 100))
    early_stage_failed = False
    natural_exit_gate = None
    stock_s1_failed = False
    _ee_ctrl = early_exit_controller if (early_exit_controller is not None and not bypass_gates) else None

    ### start design algorithm based on selection
    if advanced_settings["design_algorithm"] == '2stage':
        # uses gradient descend to get a PSSM profile and then uses PSSM to bias the sampling of random mutations to decrease loss
        t_alg = time.monotonic()
        s1_durs = [] if telemetry is not None else None
        with (
            _observe_method_durations(af_model, "step", s1_durs),
            runtime_lifecycle.step1_gate_context(af_model, bg_compiler, cdu_mod=cdu_mod),
        ):
            af_model.design_pssm_semigreedy(soft_iters=advanced_settings["soft_iterations"], hard_iters=advanced_settings["greedy_iterations"], tries=greedy_tries, models=design_models, 
                                            num_models=1, sample_models=advanced_settings["sample_models"], ramp_models=False, save_best=True)
        if telemetry is not None:
            telemetry.add_sub("af2_design_alg_s", time.monotonic() - t_alg)
            telemetry.record_step_durations("s1", s1_durs or [])

    elif advanced_settings["design_algorithm"] == '3stage':
        # 3 stage design using logits, softmax, and one hot encoding
        t_alg = time.monotonic()
        s1_durs = [] if telemetry is not None else None
        try:
            with (
                _observe_method_durations(af_model, "step", s1_durs),
                _early_exit_step_hook_context(af_model, _ee_ctrl),
                runtime_lifecycle.step1_gate_context(af_model, bg_compiler, cdu_mod=cdu_mod),
            ):
                af_model.design_3stage(soft_iters=advanced_settings["soft_iterations"], temp_iters=advanced_settings["temporary_iterations"], hard_iters=advanced_settings["hard_iterations"], 
                                        num_models=1, models=design_models, sample_models=advanced_settings["sample_models"], save_best=True)
        except EarlyExitTriggered as _ee_exc:
            early_stage_failed = True
            natural_exit_gate = _ee_exc.gate_name
            update_failures(failure_csv, 'Trajectory_early_exit')
            print(f"[EarlyExit] {_ee_exc}")
        if telemetry is not None:
            telemetry.add_sub("af2_design_alg_s", time.monotonic() - t_alg)
            telemetry.record_step_durations("s1", s1_durs or [])

    elif advanced_settings["design_algorithm"] == 'greedy':
        # design by using random mutations that decrease loss
        t_alg = time.monotonic()
        s4_durs = [] if telemetry is not None else None
        with _observe_method_durations(af_model, "predict", s4_durs):
            af_model.design_semigreedy(advanced_settings["greedy_iterations"], tries=greedy_tries, num_models=1, models=design_models,
                                    sample_models=advanced_settings["sample_models"], save_best=True)
        if telemetry is not None:
            telemetry.add_sub("af2_s4_greedy_s", time.monotonic() - t_alg)
            telemetry.record_step_durations("s4", s4_durs or [])

    elif advanced_settings["design_algorithm"] == 'mcmc':
        # design by using random mutations that decrease loss
        half_life = round(advanced_settings["greedy_iterations"] / 5, 0)
        t_mcmc = 0.01
        t_alg = time.monotonic()
        af_model._design_mcmc(advanced_settings["greedy_iterations"], half_life=half_life, T_init=t_mcmc, mutation_rate=greedy_tries, num_models=1, models=design_models,
                                sample_models=advanced_settings["sample_models"], save_best=True)
        if telemetry is not None:
            telemetry.add_sub("af2_s4_greedy_s", time.monotonic() - t_alg)

    elif advanced_settings["design_algorithm"] == '4stage':
        # initial logits to prescreen trajectory
        print("Stage 1: Test Logits")
        t_logits = time.time()
        t_s1a_mono = time.monotonic()
        s1_durs = [] if telemetry is not None else None
        _ee_aborted_4s = False
        try:
            with (
                _observe_method_durations(af_model, "step", s1_durs),
                _early_exit_step_hook_context(af_model, _ee_ctrl),
                runtime_lifecycle.step1_gate_context(af_model, bg_compiler, cdu_mod=cdu_mod),
            ):
                af_model.design_logits(iters=50, e_soft=0.9, models=design_models, num_models=1, sample_models=advanced_settings["sample_models"], save_best=True)
        except EarlyExitTriggered as _ee_exc:
            _ee_aborted_4s = True
            early_stage_failed = True
            natural_exit_gate = _ee_exc.gate_name
            update_failures(failure_csv, 'Trajectory_early_exit')
            print(f"[EarlyExit] {_ee_exc}")
        if telemetry is not None:
            telemetry.add_sub("af2_s1a_logits50_s", time.monotonic() - t_s1a_mono)
            telemetry.record_step_durations("s1", s1_durs or [])
        vprint(f"[AF2] Stage 1 logits in {time.time()-t_logits:.2f}s")

        # determine pLDDT of best iteration according to lowest 'loss' value
        if (not _ee_aborted_4s) and (not _has_valid_best_aux(af_model)):
            _ee_aborted_4s = True
            early_stage_failed = True
            natural_exit_gate = "NONFINITE_GRAD"
            update_failures(failure_csv, "Trajectory_NonFinite_Grad")
            print("[NonFiniteGrad] Stage 1 produced no finite optimization step; aborting trajectory.")
            initial_plddt = 0.0
        else:
            initial_plddt = get_best_plddt(af_model, length) if _has_valid_best_aux(af_model) else 0.0
        s1_passed = (not _ee_aborted_4s) and bool(initial_plddt > 0.65)
        if (not _ee_aborted_4s) and (not s1_passed):
            stock_s1_failed = True
            if natural_exit_gate is None:
                natural_exit_gate = "S1_50"

        # if best iteration has high enough confidence (or benchmark gate bypass enabled) then continue
        if (not _ee_aborted_4s) and (s1_passed or bypass_gates):
            if s1_passed:
                print("Initial trajectory pLDDT good, continuing: "+str(initial_plddt))
            else:
                print(f"[BENCH] Bypassing Stage 1 pLDDT gate ({initial_plddt} <= 0.65)")
            soft_iterations = advanced_settings["soft_iterations"]
            temporary_iterations = advanced_settings["temporary_iterations"]
            beta_detected_flag = False
            if advanced_settings["optimise_beta"]:
                # temporarily dump model to a hidden scratch PDB to assess secondary structure
                # so an abrupt kill cannot leave a fake canonical trajectory PDB on disk
                t_beta_mono = time.monotonic()
                beta_tmp_pdb = os.path.join(
                    os.path.dirname(model_pdb_path),
                    f".{os.path.basename(model_pdb_path)}.beta_check.pdb",
                )
                try:
                    af_model.save_pdb(beta_tmp_pdb)
                    t_dssp = time.time()
                    _, beta, *_ = calc_ss_percentage(beta_tmp_pdb, advanced_settings, 'B')
                    vprint(f"[AF2] Beta assessment via DSSP in {time.time()-t_dssp:.2f}s")
                finally:
                    if os.path.exists(beta_tmp_pdb):
                        try:
                            os.remove(beta_tmp_pdb)
                        except OSError:
                            pass
                if telemetry is not None:
                    telemetry.add_sub("af2_beta_dssp_s", time.monotonic() - t_beta_mono)
                    try:
                        telemetry.beta_pct = float(beta)
                    except (TypeError, ValueError):
                        pass

                # if beta sheeted trajectory is detected then choose to optimise
                if float(beta) > 15:
                    beta_detected_flag = True
                    soft_iterations += advanced_settings["optimise_beta_extra_soft"]
                    temporary_iterations += advanced_settings["optimise_beta_extra_temp"]
                    af_model.set_opt(num_recycles=advanced_settings["optimise_beta_recycles_design"])
                    if telemetry is not None:
                        telemetry.beta_optimised = True
                    print("Beta sheeted trajectory detected, optimising settings")

            if _ee_ctrl is not None:
                _ee_ctrl.set_beta_detected(beta_detected_flag)
                try:
                    _ee_ctrl.check_step(af_model, 50, force_allow_step50=True)
                except EarlyExitTriggered as _ee_exc:
                    _ee_aborted_4s = True
                    early_stage_failed = True
                    natural_exit_gate = _ee_exc.gate_name
                    update_failures(failure_csv, 'Trajectory_early_exit')
                    print(f"[EarlyExit] {_ee_exc}")

            if not _ee_aborted_4s:
                # how many logit iterations left
                logits_iter = soft_iterations - 50
                if logits_iter > 0:
                    print("Stage 1: Additional Logits Optimisation")
                    af_model.clear_best()
                    t_logits2 = time.time()
                    t_s1b_mono = time.monotonic()
                    try:
                        with _early_exit_step_hook_context(af_model, _ee_ctrl):
                            af_model.design_logits(iters=logits_iter, e_soft=1, models=design_models, num_models=1, sample_models=advanced_settings["sample_models"],
                                                ramp_recycles=False, save_best=True)
                        # Idempotent stage-boundary check at Step 75 (for safe/balanced when logits_iter == 25)
                        if _ee_ctrl is not None and len(getattr(af_model, "_tmp", {}).get("log", ())) >= 75:
                            _ee_ctrl.check_step(af_model, 75)
                    except EarlyExitTriggered as _ee_exc:
                        _ee_aborted_4s = True
                        early_stage_failed = True
                        natural_exit_gate = _ee_exc.gate_name
                        update_failures(failure_csv, 'Trajectory_early_exit')
                        print(f"[EarlyExit] {_ee_exc}")
                    if telemetry is not None:
                        telemetry.add_sub("af2_s1b_logits_s", time.monotonic() - t_s1b_mono)
                    vprint(f"[AF2] Additional logits in {time.time()-t_logits2:.2f}s")
                    if not _ee_aborted_4s:
                        if not _has_valid_best_aux(af_model):
                            _ee_aborted_4s = True
                            early_stage_failed = True
                            natural_exit_gate = "NONFINITE_GRAD"
                            update_failures(failure_csv, "Trajectory_NonFinite_Grad")
                            print("[NonFiniteGrad] Stage 1b produced no finite optimization step; aborting trajectory.")
                            logit_plddt = 0.0
                        else:
                            if isinstance(getattr(af_model, "aux", None), dict) and "seq" in af_model.aux:
                                af_model._tmp["seq_logits"] = af_model.aux["seq"]["logits"]
                            logit_plddt = get_best_plddt(af_model, length)
                            print("Optimised logit trajectory pLDDT: "+str(logit_plddt))
                else:
                    logit_plddt = initial_plddt

            if not _ee_aborted_4s:
                # perform softmax trajectory design
                if temporary_iterations > 0:
                    print("Stage 2: Softmax Optimisation")
                    af_model.clear_best()
                    t_soft = time.time()
                    t_s2_mono = time.monotonic()
                    try:
                        with _early_exit_step_hook_context(af_model, _ee_ctrl):
                            af_model.design_soft(temporary_iterations, e_temp=1e-2, models=design_models, num_models=1,
                                                sample_models=advanced_settings["sample_models"], ramp_recycles=False, save_best=True)
                    except EarlyExitTriggered as _ee_exc:
                        _ee_aborted_4s = True
                        early_stage_failed = True
                        natural_exit_gate = _ee_exc.gate_name
                        update_failures(failure_csv, 'Trajectory_early_exit')
                        print(f"[EarlyExit] {_ee_exc}")
                    if telemetry is not None:
                        telemetry.add_sub("af2_s2_soft_s", time.monotonic() - t_s2_mono)
                    vprint(f"[AF2] Softmax stage in {time.time()-t_soft:.2f}s")
                    if not _ee_aborted_4s:
                        if not _has_valid_best_aux(af_model):
                            _ee_aborted_4s = True
                            early_stage_failed = True
                            natural_exit_gate = "NONFINITE_GRAD"
                            update_failures(failure_csv, "Trajectory_NonFinite_Grad")
                            print("[NonFiniteGrad] Stage 2 produced no finite optimization step; aborting trajectory.")
                            softmax_plddt = 0.0
                        else:
                            softmax_plddt = get_best_plddt(af_model, length)
                else:
                    softmax_plddt = logit_plddt

            if not _ee_aborted_4s:
                s2_passed = bool(softmax_plddt > 0.65)
                if (not s2_passed) and natural_exit_gate is None:
                    natural_exit_gate = "S2_120"

                # perform one hot encoding
                if s2_passed or bypass_gates:
                    if s2_passed:
                        print("Softmax trajectory pLDDT good, continuing: "+str(softmax_plddt))
                    else:
                        print(f"[BENCH] Bypassing Stage 2 pLDDT gate ({softmax_plddt} <= 0.65)")
                    if advanced_settings["hard_iterations"] > 0:
                        af_model.clear_best()
                        print("Stage 3: One-hot Optimisation")
                        t_hard = time.time()
                        t_s3_mono = time.monotonic()
                        af_model.design_hard(advanced_settings["hard_iterations"], temp=1e-2, models=design_models, num_models=1,
                                        sample_models=advanced_settings["sample_models"], dropout=False, ramp_recycles=False, save_best=True)
                        if telemetry is not None:
                            telemetry.add_sub("af2_s3_hard_s", time.monotonic() - t_s3_mono)
                        vprint(f"[AF2] One-hot stage in {time.time()-t_hard:.2f}s")
                        if not _has_valid_best_aux(af_model):
                            early_stage_failed = True
                            natural_exit_gate = "NONFINITE_GRAD"
                            update_failures(failure_csv, "Trajectory_NonFinite_Grad")
                            print("[NonFiniteGrad] Stage 3 produced no finite optimization step; aborting trajectory.")
                            onehot_plddt = 0.0
                        else:
                            onehot_plddt = get_best_plddt(af_model, length)
                    else:
                        onehot_plddt = softmax_plddt

                    s3_passed = (not early_stage_failed) and bool(onehot_plddt > 0.65)
                    if (not s3_passed) and natural_exit_gate is None:
                        natural_exit_gate = "S3_125"

                    if (not early_stage_failed) and (s3_passed or bypass_gates):
                        # perform greedy mutation optimisation
                        if s3_passed:
                            print("One-hot trajectory pLDDT good, continuing: "+str(onehot_plddt))
                        else:
                            print(f"[BENCH] Bypassing Stage 3 pLDDT gate ({onehot_plddt} <= 0.65)")
                        if advanced_settings["greedy_iterations"] > 0:
                            print("Stage 4: PSSM Semigreedy Optimisation")
                            t_pssm = time.time()
                            t_s4_mono = time.monotonic()
                            s4_durs = [] if telemetry is not None else None
                            with _observe_method_durations(af_model, "predict", s4_durs):
                                af_model.design_pssm_semigreedy(soft_iters=0, hard_iters=advanced_settings["greedy_iterations"], tries=greedy_tries, models=design_models, 
                                                                num_models=1, sample_models=advanced_settings["sample_models"], ramp_models=False, save_best=True)
                            if telemetry is not None:
                                telemetry.add_sub("af2_s4_greedy_s", time.monotonic() - t_s4_mono)
                                telemetry.record_step_durations("s4", s4_durs or [])
                            vprint(f"[AF2] PSSM semigreedy in {time.time()-t_pssm:.2f}s")

                    elif not early_stage_failed:
                        early_stage_failed = True
                        update_failures(failure_csv, 'Trajectory_one-hot_pLDDT')
                        print("One-hot trajectory pLDDT too low to continue: "+str(onehot_plddt))

                else:
                    early_stage_failed = True
                    update_failures(failure_csv, 'Trajectory_softmax_pLDDT')
                    print("Softmax trajectory pLDDT too low to continue: "+str(softmax_plddt))

        elif not _ee_aborted_4s:
            early_stage_failed = True
            update_failures(failure_csv, 'Trajectory_logits_pLDDT')
            print("Initial trajectory pLDDT too low to continue: "+str(initial_plddt))

    else:
        raise ValueError(
            f"No valid design_algorithm selected: {advanced_settings.get('design_algorithm')!r}"
        )

    ### save trajectory PDB atomically via hidden sibling temp file so an abrupt kill
    ### mid-write never leaves a partial canonical trajectory PDB on disk
    t_post_mono = time.monotonic()
    if not _has_valid_best_aux(af_model):
        if not early_stage_failed:
            early_stage_failed = True
            natural_exit_gate = natural_exit_gate or "NONFINITE_GRAD"
            update_failures(failure_csv, "Trajectory_NonFinite_Grad")
            print("[NonFiniteGrad] Trajectory produced no finite best structure; skipping PDB save and MPNN.")
        exit_gate = natural_exit_gate or "NONFINITE_GRAD"
        if not isinstance(getattr(af_model, "aux", None), dict):
            af_model.aux = {}
        if not isinstance(af_model.aux.get("log"), dict):
            af_model.aux["log"] = {}
        af_model.aux["log"]["terminate"] = "LowConfidence"
        af_model.aux["log"]["exit_gate"] = exit_gate
        if telemetry is not None:
            telemetry.add_sub("af2_traj_post_s", time.monotonic() - t_post_mono)
            telemetry.exit_gate = exit_gate
            telemetry.natural_exit_gate = natural_exit_gate or exit_gate
        return af_model

    final_plddt = get_best_plddt(af_model, length)
    t_save = time.time()
    tmp_traj_pdb = os.path.join(
        os.path.dirname(model_pdb_path),
        f".{os.path.basename(model_pdb_path)}.{os.getpid()}.tmp.pdb",
    )
    try:
        af_model.save_pdb(tmp_traj_pdb)
        os.replace(tmp_traj_pdb, model_pdb_path)
    finally:
        if os.path.exists(tmp_traj_pdb):
            try:
                os.remove(tmp_traj_pdb)
            except OSError:
                pass
    vprint(f"[AF2] Saved trajectory PDB in {time.time()-t_save:.2f}s")
    af_model.aux["log"]["terminate"] = ""

    # let's check whether the trajectory is worth optimising by checking confidence, clashes, and contacts
    # Do not increment a second failure counter if an earlier 4stage check already terminated the trajectory.
    ca_clashes = 0 if early_stage_failed else calculate_clash_score(model_pdb_path, 2.5, only_ca=True)
    exit_gate = "FULL"

    if early_stage_failed:
        af_model.aux["log"]["terminate"] = "LowConfidence"
        exit_gate = natural_exit_gate or "S1_50"
    elif ca_clashes > 0:
        if natural_exit_gate is None:
            natural_exit_gate = "CLASH"
        if not bypass_gates:
            af_model.aux["log"]["terminate"] = "Clashing"
            exit_gate = "CLASH"
            update_failures(failure_csv, 'Trajectory_Clashes')
            print("Severe clashes detected, skipping analysis and MPNN optimisation")
            print("")
        else:
            print(f"[BENCH] Bypassing trajectory clash gate ({ca_clashes} Ca clashes)")
    else:
        # check if low quality prediction
        if not (final_plddt >= 0.7):
            if natural_exit_gate is None:
                natural_exit_gate = "FINAL_PLDDT"
            if not bypass_gates:
                af_model.aux["log"]["terminate"] = "LowConfidence"
                exit_gate = "FINAL_PLDDT"
                update_failures(failure_csv, 'Trajectory_final_pLDDT')
                print("Trajectory starting confidence low, skipping analysis and MPNN optimisation")
                print("")
            else:
                print(f"[BENCH] Bypassing final pLDDT gate ({final_plddt} < 0.7)")
        else:
            # does it have enough contacts to consider?
            binder_contacts = hotspot_residues(model_pdb_path)
            binder_contacts_n = len(binder_contacts.items())

            # if less than 3 contacts then protein is floating above and is not binder
            if binder_contacts_n < 3:
                if natural_exit_gate is None:
                    natural_exit_gate = "CONTACTS"
                if not bypass_gates:
                    af_model.aux["log"]["terminate"] = "LowConfidence"
                    exit_gate = "CONTACTS"
                    update_failures(failure_csv, 'Trajectory_Contacts')
                    print("Too few contacts at the interface, skipping analysis and MPNN optimisation")
                    print("")
                else:
                    print(f"[BENCH] Bypassing contacts gate ({binder_contacts_n} < 3)")
            else:
                # phew, trajectory is okay! We can continue
                af_model.aux["log"]["terminate"] = ""
                exit_gate = "FULL"
                print("Trajectory successful, final pLDDT: "+str(final_plddt))

    # move low quality prediction:
    if af_model.aux["log"]["terminate"] != "":
        shutil.move(model_pdb_path, design_paths[f"Trajectory/{af_model.aux['log']['terminate']}"])

    ### get the sampled sequence for plotting
    af_model.get_seqs()
    if advanced_settings.get("save_design_trajectory_plots", False):
        plot_trajectory(af_model, design_name, design_paths)

    ### save the hallucination trajectory animation
    if advanced_settings.get("save_design_animations", False):
        save_design_animation(af_model, os.path.join(
            design_paths["Trajectory/Animation"], design_name+".html"))

    if advanced_settings["save_trajectory_pickle"]:
        with open(os.path.join(design_paths["Trajectory/Pickle"], design_name+".pickle"), 'wb') as handle:
            pickle.dump(af_model.aux['all'], handle, protocol=pickle.HIGHEST_PROTOCOL)

    # Calculate and display ipSAE for completed trajectory
    best_log = (af_model._tmp.get("best") or {}).get("aux", {}).get("log")
    if af_model.aux["log"]["terminate"] == "":
        try:
            traj_pae_matrix = np.array(af_model._tmp["best"]["aux"]["pae"])
            traj_ipsae = calculate_ipsae(traj_pae_matrix, af_model._target_len, length)
            af_model.aux["log"]["ipSAE"] = traj_ipsae['ipSAE']
            if isinstance(best_log, dict):
                best_log["ipSAE"] = traj_ipsae['ipSAE']
            print(f"Trajectory ipSAE: {traj_ipsae['ipSAE']:.4f}")
        except Exception as e:
            af_model.aux["log"]["ipSAE"] = None
            if isinstance(best_log, dict):
                best_log["ipSAE"] = None
            vprint(f"[AF2] Could not calculate trajectory ipSAE: {e}")
    else:
        af_model.aux["log"]["ipSAE"] = None
        if isinstance(best_log, dict):
            best_log["ipSAE"] = None

    if isinstance(af_model.aux.get("log"), dict):
        af_model.aux["log"]["exit_gate"] = exit_gate

    if _ee_ctrl is not None and _ee_ctrl.policy.mode == "shadow":
        _ee_ctrl.evaluate_shadow_from_log(
            getattr(af_model, "_tmp", {}).get("log", []),
            stock_s1_failed=stock_s1_failed,
        )

    if telemetry is not None:
        telemetry.add_sub("traj_post_io_s", time.monotonic() - t_post_mono)
        telemetry.exit_gate = exit_gate
        telemetry.natural_exit_gate = natural_exit_gate or "FULL"
        if _ee_ctrl is not None:
            telemetry.early_exit = _ee_ctrl.summary_dict()

    return af_model

def _bind_trajectory_validation_key(prediction_model, seed, mpnn_design_name, role):
    """Install a deterministic trajectory-owned JAX PRNG key without touching global RNG."""
    if seed is None or prediction_model is None:
        return
    digest = hashlib.sha256(f"{int(seed)}:{mpnn_design_name}:{role}".encode("utf-8")).hexdigest()[:8]
    prediction_model.key = Key(seed=int(digest, 16) & 0x7FFFFFFF).get


# run prediction for binder with masked template target
def relax_binder_complex(mpnn_design_name, prediction_models, design_paths, *, use_pyrosetta=True, backend=None, telemetry=None, relax_backend=None):
    """Relax all saved AF2 complex models for a single AF2-passing MPNN candidate."""
    relax_pairs = [
        (
            os.path.join(design_paths["MPNN"], f"{mpnn_design_name}_model{model_num+1}.pdb"),
            os.path.join(design_paths["MPNN/Relaxed"], f"{mpnn_design_name}_model{model_num+1}.pdb"),
        )
        for model_num in prediction_models
    ]
    t_rel = time.monotonic()
    _relax_kwargs = {"use_pyrosetta": use_pyrosetta, "backend": backend}
    if relax_backend is not None:
        _relax_kwargs["relax_backend"] = relax_backend
    pr_relax_batch(relax_pairs, **_relax_kwargs)
    if telemetry is not None:
        telemetry.add_sub("mpnn_relax_s", time.monotonic() - t_rel)
    return relax_pairs


def _evaluate_complex_model_filters(
    prediction_metrics,
    model_num,
    idx_m,
    total_models,
    prediction_stats,
    filters,
    pass_af2_filters,
    filter_failures,
    *,
    early_prune,
    save_all,
):
    """Build rounded complex stats dict and evaluate per-model + optional early-prune filters."""
    raw_iptm_val = float(prediction_metrics['i_ptm'])
    stats = {
        'pLDDT': round(prediction_metrics['plddt'], 2),
        'pTM': round(prediction_metrics['ptm'], 2),
        'i_pTM': round(prediction_metrics['i_ptm'], 2),
        'pAE': round(prediction_metrics['pae'], 2),
        'i_pAE': round(prediction_metrics['i_pae'], 2),
        'ipSAE': None,
    }
    prediction_stats[model_num + 1] = stats

    filter_conditions = [
        (f"{model_num+1}_pLDDT", 'pLDDT', True),
        (f"{model_num+1}_pTM", 'pTM', True),
        (f"{model_num+1}_i_pTM", 'i_pTM', True),
        (f"{model_num+1}_pAE", 'pAE', False),
        (f"{model_num+1}_i_pAE", 'i_pAE', False),
    ]

    for filter_name, stats_key, default_higher in filter_conditions:
        filter_cfg = filters.get(filter_name, {})
        threshold = filter_cfg.get("threshold")
        if threshold is not None:
            higher = filter_cfg.get("higher", default_higher)
            metric_val = stats[stats_key]
            if isinstance(metric_val, (float, np.floating)) and not math.isfinite(float(metric_val)):
                pass_af2_filters = False
                filter_failures[filter_name] = filter_failures.get(filter_name, 0) + 1
            elif higher and metric_val < threshold:
                pass_af2_filters = False
                filter_failures[filter_name] = filter_failures.get(filter_name, 0) + 1
            elif (not higher) and metric_val > threshold:
                pass_af2_filters = False
                filter_failures[filter_name] = filter_failures.get(filter_name, 0) + 1

    if early_prune and pass_af2_filters and not save_all and (idx_m + 1) < total_models:
        unreachable = checks_out_of_reach(
            filters,
            prediction_stats,
            total_models=total_models,
            allowed_metrics=("pLDDT", "pTM", "i_pTM", "pAE", "i_pAE"),
            save_all=save_all,
        )
        if unreachable:
            pass_af2_filters = False
            for filter_name in unreachable:
                filter_failures[filter_name] = filter_failures.get(filter_name, 0) + 1

    return stats, raw_iptm_val, pass_af2_filters


def _record_complex_ipsae(stats, pae_matrix, target_len, binder_len, *, raw_iptm_val, telemetry=None):
    """Attach raw i_pTM and calculated ipSAE scores to a passing/saved complex stats dict."""
    if math.isfinite(raw_iptm_val):
        stats['_raw_i_ptm'] = raw_iptm_val
    t_ipsae = time.monotonic()
    try:
        try:
            ipsae_result = calculate_ipsae(pae_matrix, target_len, binder_len, return_raw=True)
        except TypeError:
            ipsae_result = calculate_ipsae(pae_matrix, target_len, binder_len)
        ipsae_score = ipsae_result['ipSAE']
        ipsae_raw_score = ipsae_result.get('ipSAE_raw', ipsae_score)
    except Exception:
        ipsae_score = None
        ipsae_raw_score = None
    if telemetry is not None:
        telemetry.add_sub("ipsae_val_s", time.monotonic() - t_ipsae)
    stats['ipSAE'] = ipsae_score
    if isinstance(ipsae_raw_score, (int, float, np.floating)) and not isinstance(ipsae_raw_score, bool):
        raw_ipsae_val = float(ipsae_raw_score)
        if math.isfinite(raw_ipsae_val):
            stats['_raw_ipSAE'] = raw_ipsae_val


def _should_prune_monomer_after_model(stats, model_num, idx_m, total_models, binder_stats, filters, *, active_filters, save_all):
    """Return True when remaining monomer models can be short-circuited safely."""
    if not (active_filters and (idx_m + 1) < total_models):
        return False
    for stat_key, default_higher in (("pLDDT", True), ("pTM", True), ("pAE", False)):
        f_cfg = filters.get(f"{model_num+1}_Binder_{stat_key}", {})
        thr = f_cfg.get("threshold") if isinstance(f_cfg, dict) else None
        if thr is not None and filter_value_fails(
            stats[stat_key], float(thr), bool(f_cfg.get("higher", default_higher))
        ):
            return True
    return bool(
        checks_out_of_reach(
            filters,
            binder_stats,
            total_models=total_models,
            metric_prefix="Binder_",
            allowed_metrics=("pLDDT", "pTM", "pAE"),
            save_all=save_all,
        )
    )


def _normalize_batch_candidates(candidates):
    """Normalize candidate dicts or ``(seq, name)`` pairs into ``[(clean_seq, name), ...]``."""
    normalized = []
    for item in candidates:
        if isinstance(item, dict):
            seq_raw = item.get("seq") if "seq" in item else item["sequence"]
            name = item.get("name") if "name" in item else item["design_name"]
        else:
            seq_raw, name = item
        normalized.append((re.sub("[^A-Z]", "", str(seq_raw).upper()), str(name)))
    return normalized


def _build_batch_model_keys(prediction_model, key_gens, indices, num_recycles):
    """Draw exact per-candidate ``(cycles, ...)`` key arrays matching scalar ``predict``."""
    cycles = max(1, int(num_recycles) + 1)
    keys_list = []
    for idx in indices:
        kgen = key_gens[idx]
        if kgen is not None:
            keys_list.append(jnp.stack([kgen() for _ in range(cycles)], axis=0))
        else:
            keys_list.append(jnp.stack([prediction_model.key() for _ in range(cycles)], axis=0))
    return keys_list


def predict_binder_complex(prediction_model, binder_sequence, mpnn_design_name, target_pdb, chain, length, trajectory_pdb, prediction_models, advanced_settings, filters, design_paths, failure_csv, seed=None, use_pyrosetta=True, backend=None, telemetry=None, relax_backend=None, *, run_relax=True):
    prediction_stats = {}

    # clean sequence
    binder_sequence = re.sub("[^A-Z]", "", binder_sequence.upper())
    _bind_trajectory_validation_key(prediction_model, seed, mpnn_design_name, "complex")

    # reset filtering conditionals
    pass_af2_filters = True
    filter_failures = {}
    save_all = bool(advanced_settings.get("save_all", False))
    early_prune = early_filter_prune_enabled(advanced_settings.get("early_filter_prune"))

    # Removed cyclize_peptide offset in v1.5.2

    # start prediction per AF2 model, 2 are used by default due to masked templates
    for idx_m, model_num in enumerate(prediction_models):
        # check to make sure prediction does not exist already
        complex_pdb = os.path.join(design_paths["MPNN"], f"{mpnn_design_name}_model{model_num+1}.pdb")
        if not os.path.exists(complex_pdb):
            # predict model
            t_pred = time.monotonic()
            prediction_model.predict(seq=binder_sequence, models=[model_num], num_recycles=advanced_settings["num_recycles_validation"], verbose=False)
            pred_s = time.monotonic() - t_pred
            if telemetry is not None:
                if idx_m == 0:
                    telemetry.add_sub("af2_complex_m1_s", pred_s)
                    if telemetry.step_stats.get("val_m1_iter0_s") is None:
                        telemetry.step_stats["val_m1_iter0_s"] = round(pred_s, 6)
                else:
                    telemetry.add_sub("af2_complex_m2plus_s", pred_s)

            pass_af2_filters = _score_and_filter_complex_model(
                prediction_model=prediction_model,
                cand_aux=prediction_model.aux,
                model_num=model_num,
                idx_m=idx_m,
                total_models=len(prediction_models),
                complex_pdb=complex_pdb,
                prediction_stats=prediction_stats,
                pass_af2_filters=pass_af2_filters,
                filter_failures=filter_failures,
                filters=filters,
                early_prune=early_prune,
                save_all=save_all,
                telemetry=telemetry,
                save_pdb_fn=lambda path: prediction_model.save_pdb(path),
            )

            if not pass_af2_filters:
                break

    # Update the CSV file with the failure counts
    if filter_failures:
        update_failures(failure_csv, filter_failures)

    # AF2 filters passed; optionally run relaxation inline (default True for direct callers).
    # Nest ``if run_relax`` INSIDE ``if pass_af2_filters`` so screen-only passes never enter
    # the ``elif not save_all`` failure cleanup branch.
    if pass_af2_filters:
        if telemetry is not None:
            telemetry.counts["n_mpnn_af2_passed"] = telemetry.counts.get("n_mpnn_af2_passed", 0) + 1
        if run_relax:
            relax_binder_complex(
                mpnn_design_name,
                prediction_models,
                design_paths,
                use_pyrosetta=use_pyrosetta,
                backend=backend,
                telemetry=telemetry,
                relax_backend=relax_backend,
            )
    elif not save_all:
        for model_num in prediction_models:
            complex_pdb = os.path.join(design_paths["MPNN"], f"{mpnn_design_name}_model{model_num+1}.pdb")
            if os.path.exists(complex_pdb):
                os.remove(complex_pdb)

    return prediction_stats, pass_af2_filters, filter_failures


def _predict_binder_complex_batch_metal(prediction_model, candidates, target_pdb, chain, length, trajectory_pdb, prediction_models, advanced_settings, filters, design_paths, failure_csv, seed=None, use_pyrosetta=True, backend=None, telemetry=None, relax_backend=None, *, run_relax=True, batch_size=None, max_batch_size=None):
    """Metal ``metal_batched_val`` implementation for :func:`predict_binder_complex_batch`."""
    from . import metal_batched_val

    norm_cands = _normalize_batch_candidates(candidates)
    n_cands = len(norm_cands)
    if n_cands == 0:
        return []

    if batch_size is None:
        total_len = metal_batched_val.get_model_total_len(prediction_model, fallback_len=length)
        eff_batch = metal_batched_val.resolve_metal_val_batch_size(
            total_len,
            is_monomer=False,
            subbatch_size=metal_batched_val.get_model_subbatch_size(prediction_model),
        )
    else:
        eff_batch = max(1, int(batch_size))
    if max_batch_size is not None:
        eff_batch = min(eff_batch, max(1, int(max_batch_size)))

    if (
        eff_batch <= 1
        or n_cands <= 1
        or not metal_batched_val.supports_batched_af2_validation(prediction_model)
    ):
        return [
            predict_binder_complex(
                prediction_model,
                seq_s,
                name_s,
                target_pdb,
                chain,
                length,
                trajectory_pdb,
                prediction_models,
                advanced_settings,
                filters,
                design_paths,
                failure_csv,
                seed=seed,
                use_pyrosetta=use_pyrosetta,
                backend=backend,
                telemetry=telemetry,
                relax_backend=relax_backend,
                run_relax=run_relax,
            )
            for seq_s, name_s in norm_cands
        ]

    save_all = bool(advanced_settings.get("save_all", False))
    early_prune = early_filter_prune_enabled(advanced_settings.get("early_filter_prune"))
    num_recycles = int(advanced_settings["num_recycles_validation"])
    total_models = len(prediction_models)

    states = [
        {
            "seq": seq_s,
            "name": name_s,
            "stats": {},
            "pass": True,
            "failures": {},
            "active": True,
            "pending_stats": None,
            "pending_raw_iptm": None,
            "key_gen": metal_batched_val.make_candidate_validation_key_gen(seed, name_s, "complex"),
        }
        for seq_s, name_s in norm_cands
    ]
    key_gens = [st["key_gen"] for st in states]

    for idx_m, model_num in enumerate(prediction_models):
        active_idxs = [
            i for i, st in enumerate(states)
            if st["active"]
            and not os.path.exists(os.path.join(design_paths["MPNN"], f"{st['name']}_model{model_num+1}.pdb"))
        ]
        if not active_idxs:
            continue
        active_seqs = [states[i]["seq"] for i in active_idxs]
        active_keys = _build_batch_model_keys(prediction_model, key_gens, active_idxs, num_recycles)

        def _want_arrays(local_i, log_i, _idx_m=idx_m, _mnum=model_num, _aidxs=active_idxs):
            st = states[_aidxs[local_i]]
            cur_stats, raw_iptm_val, passed = _evaluate_complex_model_filters(
                log_i,
                _mnum,
                _idx_m,
                total_models,
                st["stats"],
                filters,
                st["pass"],
                st["failures"],
                early_prune=early_prune,
                save_all=save_all,
            )
            st["pass"] = passed
            st["pending_stats"] = cur_stats
            st["pending_raw_iptm"] = raw_iptm_val
            if _idx_m == 0 and passed and telemetry is not None:
                telemetry.counts["n_mpnn_m1_passed"] = telemetry.counts.get("n_mpnn_m1_passed", 0) + 1
            return bool(passed or save_all)

        def _on_cand(local_i, _log_i, aux_i, _mnum=model_num, _aidxs=active_idxs):
            st = states[_aidxs[local_i]]
            if (st["pass"] or save_all) and aux_i is not None:
                complex_pdb = os.path.join(design_paths["MPNN"], f"{st['name']}_model{_mnum+1}.pdb")
                metal_batched_val.save_validation_pdb(prediction_model, complex_pdb, aux_i)
                _record_complex_ipsae(
                    st["pending_stats"],
                    np.array(aux_i["pae"]),
                    prediction_model._target_len,
                    prediction_model._binder_len,
                    raw_iptm_val=st["pending_raw_iptm"],
                    telemetry=telemetry,
                )
            st["pending_stats"] = None
            st["pending_raw_iptm"] = None
            if not st["pass"]:
                st["active"] = False

        metal_batched_val.run_batched_validation_model(
            prediction_model,
            active_seqs,
            model_num=model_num,
            num_recycles=num_recycles,
            keys_per_candidate=active_keys,
            batch_size=eff_batch,
            want_arrays_fn=_want_arrays,
            on_candidate=_on_cand,
            telemetry=telemetry,
            telemetry_sub_key=("af2_complex_m1_s" if idx_m == 0 else "af2_complex_m2plus_s"),
            telemetry_iter0_key=("val_m1_iter0_s" if idx_m == 0 else None),
        )

    results = []
    for st in states:
        if st["failures"]:
            update_failures(failure_csv, st["failures"])
        if st["pass"]:
            if telemetry is not None:
                telemetry.counts["n_mpnn_af2_passed"] = telemetry.counts.get("n_mpnn_af2_passed", 0) + 1
            if run_relax:
                relax_binder_complex(
                    st["name"],
                    prediction_models,
                    design_paths,
                    use_pyrosetta=use_pyrosetta,
                    backend=backend,
                    telemetry=telemetry,
                    relax_backend=relax_backend,
                )
        elif not save_all:
            for model_num in prediction_models:
                complex_pdb = os.path.join(design_paths["MPNN"], f"{st['name']}_model{model_num+1}.pdb")
                if os.path.exists(complex_pdb):
                    os.remove(complex_pdb)
        results.append((st["stats"], st["pass"], st["failures"]))
    return results


# run prediction for binder alone
def predict_binder_alone(prediction_model, binder_sequence, mpnn_design_name, length, trajectory_pdb, binder_chain, prediction_models, advanced_settings, design_paths, seed=None, use_pyrosetta=True, backend=None, telemetry=None, filters=None):
    binder_stats = {}

    # prepare sequence for prediction
    binder_sequence = re.sub("[^A-Z]", "", binder_sequence.upper())
    _bind_trajectory_validation_key(prediction_model, seed, mpnn_design_name, "monomer")
    prediction_model.set_seq(binder_sequence)

    save_all = bool(advanced_settings.get("save_all", False))
    early_prune = early_filter_prune_enabled(advanced_settings.get("early_filter_prune"))
    active_filters = bool(early_prune and (not save_all) and filters and has_active_filters(filters))
    total_models = len(prediction_models)

    # Removed cyclize_peptide offset in v1.5.2

    # predict each model separately
    for idx_m, model_num in enumerate(prediction_models):
        # check to make sure prediction does not exist already
        binder_alone_pdb = os.path.join(design_paths["MPNN/Binder"], f"{mpnn_design_name}_model{model_num+1}.pdb")
        if not os.path.exists(binder_alone_pdb):
            # predict model
            t_pred = time.monotonic()
            prediction_model.predict(models=[model_num], num_recycles=advanced_settings["num_recycles_validation"], verbose=False)
            pred_s = time.monotonic() - t_pred
            if telemetry is not None:
                telemetry.add_sub("af2_monomer_s", pred_s)
                if telemetry.step_stats.get("val_mono_iter0_s") is None:
                    telemetry.step_stats["val_mono_iter0_s"] = round(pred_s, 6)
            prediction_model.save_pdb(binder_alone_pdb)
            prediction_metrics = copy_dict(prediction_model.aux["log"]) # contains plddt, ptm, pae

            # align binder model to trajectory binder
            t_aln = time.monotonic()
            align_pdbs(trajectory_pdb, binder_alone_pdb, binder_chain, "A", use_pyrosetta=use_pyrosetta, backend=backend)
            if telemetry is not None:
                telemetry.add_sub("monomer_align_rmsd_s", time.monotonic() - t_aln)

            # extract the statistics for the model
            stats = {
                'pLDDT': round(prediction_metrics['plddt'], 2), 
                'pTM': round(prediction_metrics['ptm'], 2), 
                'pAE': round(prediction_metrics['pae'], 2)
            }
            binder_stats[model_num+1] = stats

            # Short-circuit remaining monomer models when a per-model or Average_Binder_*
            # filter is already guaranteed to fail (strictly disabled under save_all=True
            # or no_filters.json). Skipped later models emit None in mpnn_design_stats.csv.
            if _should_prune_monomer_after_model(
                stats, model_num, idx_m, total_models, binder_stats, filters,
                active_filters=active_filters, save_all=save_all,
            ):
                break

    return binder_stats


def _resolve_batched_validation_backend(
    *,
    val_backend: str | None = None,
    max_batch_size: int | None = None,
    max_batch_cap: int | None = None,
) -> str:
    """Resolve ``'metal'`` vs ``'cuda'`` batched validation backend deterministically."""
    if val_backend is not None:
        norm = str(val_backend).strip().lower()
        if norm in ("metal", "cuda"):
            return norm
    try:
        active_backend = str(jax.default_backend()).strip().lower()
    except Exception:
        active_backend = ""
    if active_backend == "metal":
        return "metal"
    if active_backend in ("gpu", "cuda"):
        return "cuda"
    if max_batch_size is not None and max_batch_cap is None:
        return "metal"
    if max_batch_cap is not None and max_batch_size is None:
        return "cuda"
    metal_env = bool(
        str(os.environ.get("FREEBINDCRAFT_METAL_VAL_BATCH_SIZE", "")).strip()
        or str(os.environ.get("FREEBINDCRAFT_METAL_VAL_COMPLEX_BATCH_SIZE", "")).strip()
    )
    cuda_env = bool(str(os.environ.get("FREEBINDCRAFT_CUDA_VAL_BATCH_SIZE", "")).strip())
    if metal_env and not cuda_env:
        return "metal"
    return "cuda"


def _predict_binder_complex_batch_cuda(
    prediction_model,
    candidates,
    target_pdb,
    chain,
    length,
    trajectory_pdb,
    prediction_models,
    advanced_settings,
    filters,
    design_paths,
    failure_csv,
    seed=None,
    use_pyrosetta=True,
    backend=None,
    telemetry=None,
    relax_backend=None,
    *,
    run_relax=True,
    batch_size=None,
    max_batch_cap=None,
):
    """CUDA ``cuda_batched_val`` implementation for :func:`predict_binder_complex_batch`."""
    norm_cands = _normalize_batch_candidates(candidates)
    n_cands = len(norm_cands)
    if n_cands == 0:
        return []

    from . import cuda_batched_val

    cdu_mod = sys.modules.get(__name__)
    num_recycles = int(advanced_settings["num_recycles_validation"])
    use_traj_tmpl = bool(
        advanced_settings.get("predict_initial_guess", False)
        or advanced_settings.get("predict_bigbang", False)
    )
    pad_len = cuda_batched_val.model_padded_length(prediction_model)
    if batch_size is None:
        eff_bs = cuda_batched_val.cuda_val_batch_size(n_cands, padded_len=pad_len)
    else:
        eff_bs = max(1, min(cuda_batched_val.MAX_EXPLICIT_BATCH_SIZE, int(batch_size)))
    if max_batch_cap is not None and int(max_batch_cap) >= 1:
        eff_bs = min(eff_bs, int(max_batch_cap))

    eligible = (
        (not use_traj_tmpl)
        and n_cands >= 2
        and eff_bs > 1
        and cuda_batched_val.supports_batched_validation(
            prediction_model,
            num_recycles=num_recycles,
            require_io_methods=True,
            cdu_mod=cdu_mod,
        )[0]
    )
    if not eligible:
        return [
            predict_binder_complex(
                prediction_model,
                seq_i,
                name_i,
                target_pdb,
                chain,
                length,
                trajectory_pdb,
                prediction_models,
                advanced_settings,
                filters,
                design_paths,
                failure_csv,
                seed=seed,
                use_pyrosetta=use_pyrosetta,
                backend=backend,
                telemetry=telemetry,
                relax_backend=relax_backend,
                run_relax=run_relax,
            )
            for seq_i, name_i in norm_cands
        ]

    dev = jax.devices()[0]
    seq_params_list = [
        cuda_batched_val.encode_candidate_seq_params(prediction_model, seq_i, dev=dev, cdu_mod=cdu_mod)
        for seq_i, _name_i in norm_cands
    ]
    key_fns = [
        cuda_batched_val.make_candidate_key_fn(prediction_model, seed, name_i, "complex", cdu_mod=cdu_mod)
        for _seq_i, name_i in norm_cands
    ]

    all_stats = [{} for _ in range(n_cands)]
    pass_list = [True] * n_cands
    failures_list = [{} for _ in range(n_cands)]
    save_all = bool(advanced_settings.get("save_all", False))
    early_prune = early_filter_prune_enabled(advanced_settings.get("early_filter_prune"))
    total_models = len(prediction_models)
    cycles = max(1, num_recycles + 1)

    for idx_m, model_num in enumerate(prediction_models):
        run_indices = [
            i
            for i in range(n_cands)
            if pass_list[i]
            and not os.path.exists(
                os.path.join(design_paths["MPNN"], f"{norm_cands[i][1]}_model{model_num+1}.pdb")
            )
        ]
        if not run_indices:
            continue

        keys_for_run = [
            jnp.stack([key_fns[i]() for _ in range(cycles)], axis=0)
            for i in run_indices
        ]
        t_pred = time.monotonic()
        batch_outputs = cuda_batched_val.run_batched_validation_model(
            prediction_model,
            [seq_params_list[i] for i in run_indices],
            model_num,
            keys_for_run,
            num_recycles=num_recycles,
            batch_size=eff_bs,
            max_batch_cap=max_batch_cap,
            cdu_mod=cdu_mod,
        )
        pred_s = time.monotonic() - t_pred
        if telemetry is not None:
            if idx_m == 0:
                telemetry.add_sub("af2_complex_m1_s", pred_s)
                if telemetry.step_stats.get("val_m1_iter0_s") is None:
                    telemetry.step_stats["val_m1_iter0_s"] = round(pred_s, 6)
            else:
                telemetry.add_sub("af2_complex_m2plus_s", pred_s)

        for i, (loss_i, aux_i) in zip(run_indices, batch_outputs):
            mpnn_design_name = norm_cands[i][1]
            complex_pdb = os.path.join(design_paths["MPNN"], f"{mpnn_design_name}_model{model_num+1}.pdb")
            cand_aux = cuda_batched_val.materialize_colabdesign_aux(
                prediction_model,
                loss_i,
                aux_i,
                model_num=model_num,
                num_recycles=num_recycles,
            )
            pass_list[i] = _score_and_filter_complex_model(
                prediction_model=prediction_model,
                cand_aux=cand_aux,
                model_num=model_num,
                idx_m=idx_m,
                total_models=total_models,
                complex_pdb=complex_pdb,
                prediction_stats=all_stats[i],
                pass_af2_filters=pass_list[i],
                filter_failures=failures_list[i],
                filters=filters,
                early_prune=early_prune,
                save_all=save_all,
                telemetry=telemetry,
                save_pdb_fn=lambda path, _aux=cand_aux: cuda_batched_val.save_model_pdb_from_aux(
                    prediction_model, path, _aux
                ),
            )

    results = []
    for i, (_seq_i, mpnn_design_name) in enumerate(norm_cands):
        if failures_list[i]:
            update_failures(failure_csv, failures_list[i])
        if pass_list[i]:
            if telemetry is not None:
                telemetry.counts["n_mpnn_af2_passed"] = telemetry.counts.get("n_mpnn_af2_passed", 0) + 1
            if run_relax:
                relax_binder_complex(
                    mpnn_design_name,
                    prediction_models,
                    design_paths,
                    use_pyrosetta=use_pyrosetta,
                    backend=backend,
                    telemetry=telemetry,
                    relax_backend=relax_backend,
                )
        elif not save_all:
            for model_num in prediction_models:
                complex_pdb = os.path.join(design_paths["MPNN"], f"{mpnn_design_name}_model{model_num+1}.pdb")
                if os.path.exists(complex_pdb):
                    os.remove(complex_pdb)
        results.append((all_stats[i], pass_list[i], failures_list[i]))

    return results


def predict_binder_complex_batch(
    prediction_model,
    candidates,
    target_pdb,
    chain,
    length,
    trajectory_pdb,
    prediction_models,
    advanced_settings,
    filters,
    design_paths,
    failure_csv,
    seed=None,
    use_pyrosetta=True,
    backend=None,
    telemetry=None,
    relax_backend=None,
    *,
    run_relax=True,
    batch_size=None,
    max_batch_size=None,
    max_batch_cap=None,
    val_backend=None,
):
    """Run T-batched complex AF2 validation across ``candidates`` with exact scalar fallback.

    Dispatches to ``metal_batched_val`` on Apple Metal and ``cuda_batched_val`` on NVIDIA CUDA,
    preserving per-candidate PRNG keys, PDB files, padded-length cropping, early-filter pruning
    with model-outer survivor compaction, ``save_all`` semantics, failure cleanup, and telemetry.
    """
    eff_cap = max_batch_cap
    if max_batch_size is not None:
        eff_cap = int(max_batch_size) if eff_cap is None else min(int(eff_cap), int(max_batch_size))
    target_val_backend = _resolve_batched_validation_backend(
        val_backend=val_backend,
        max_batch_size=max_batch_size,
        max_batch_cap=max_batch_cap,
    )
    if target_val_backend == "metal":
        return _predict_binder_complex_batch_metal(
            prediction_model,
            candidates,
            target_pdb,
            chain,
            length,
            trajectory_pdb,
            prediction_models,
            advanced_settings,
            filters,
            design_paths,
            failure_csv,
            seed=seed,
            use_pyrosetta=use_pyrosetta,
            backend=backend,
            telemetry=telemetry,
            relax_backend=relax_backend,
            run_relax=run_relax,
            batch_size=batch_size,
            max_batch_size=eff_cap,
        )
    return _predict_binder_complex_batch_cuda(
        prediction_model,
        candidates,
        target_pdb,
        chain,
        length,
        trajectory_pdb,
        prediction_models,
        advanced_settings,
        filters,
        design_paths,
        failure_csv,
        seed=seed,
        use_pyrosetta=use_pyrosetta,
        backend=backend,
        telemetry=telemetry,
        relax_backend=relax_backend,
        run_relax=run_relax,
        batch_size=batch_size,
        max_batch_cap=eff_cap,
    )


def predict_binders_alone_batch(
    prediction_model,
    candidates,
    length,
    trajectory_pdb,
    binder_chain,
    prediction_models,
    advanced_settings,
    design_paths,
    seed=None,
    use_pyrosetta=True,
    backend=None,
    telemetry=None,
    filters=None,
    *,
    batch_size=None,
    max_batch_cap=None,
):
    """CUDA ``jax.vmap`` counterpart to :func:`predict_binder_alone` for ``N <= 128`` monomers.

    Preserves exact per-candidate PRNG keys, PDB files (``MPNN/Binder/{name}_model{m+1}.pdb``),
    PDB alignment to ``trajectory_pdb``, rounded ``pLDDT``/``pTM``/``pAE`` stats,
    per-model and ``checks_out_of_reach`` early-filter pruning with model-outer survivor
    compaction, ``save_all``, and telemetry. Falls back cleanly to serial
    :func:`predict_binder_alone` whenever batching is disabled, ``N > 128`` in auto mode,
    or the model is ineligible.
    """
    norm_cands = _normalize_batch_candidates(candidates)
    n_cands = len(norm_cands)
    if n_cands == 0:
        return []

    from . import cuda_batched_val

    cdu_mod = sys.modules.get(__name__)
    num_recycles = int(advanced_settings["num_recycles_validation"])
    pad_len = cuda_batched_val.model_padded_length(prediction_model)
    if pad_len is None:
        pad_len = int(length)
    if batch_size is None:
        eff_bs = cuda_batched_val.cuda_val_batch_size(n_cands, padded_len=pad_len)
    else:
        eff_bs = max(1, min(cuda_batched_val.MAX_EXPLICIT_BATCH_SIZE, int(batch_size)))
    if max_batch_cap is not None and int(max_batch_cap) >= 1:
        eff_bs = min(eff_bs, int(max_batch_cap))

    eligible = (
        n_cands >= 2
        and eff_bs > 1
        and cuda_batched_val.supports_batched_validation(
            prediction_model,
            num_recycles=num_recycles,
            require_io_methods=True,
            cdu_mod=cdu_mod,
        )[0]
    )
    if not eligible:
        return [
            predict_binder_alone(
                prediction_model,
                seq_i,
                name_i,
                length,
                trajectory_pdb,
                binder_chain,
                prediction_models,
                advanced_settings,
                design_paths,
                seed=seed,
                use_pyrosetta=use_pyrosetta,
                backend=backend,
                telemetry=telemetry,
                filters=filters,
            )
            for seq_i, name_i in norm_cands
        ]

    dev = jax.devices()[0]
    seq_params_list = [
        cuda_batched_val.encode_candidate_seq_params(prediction_model, seq_i, dev=dev, cdu_mod=cdu_mod)
        for seq_i, _name_i in norm_cands
    ]
    key_fns = [
        cuda_batched_val.make_candidate_key_fn(prediction_model, seed, name_i, "monomer", cdu_mod=cdu_mod)
        for _seq_i, name_i in norm_cands
    ]

    all_stats = [{} for _ in range(n_cands)]
    active = [True] * n_cands
    save_all = bool(advanced_settings.get("save_all", False))
    early_prune = early_filter_prune_enabled(advanced_settings.get("early_filter_prune"))
    active_filters = bool(early_prune and (not save_all) and filters and has_active_filters(filters))
    total_models = len(prediction_models)
    cycles = max(1, num_recycles + 1)

    for idx_m, model_num in enumerate(prediction_models):
        run_indices = [
            i
            for i in range(n_cands)
            if active[i]
            and not os.path.exists(
                os.path.join(design_paths["MPNN/Binder"], f"{norm_cands[i][1]}_model{model_num+1}.pdb")
            )
        ]
        if not run_indices:
            continue

        keys_for_run = [
            jnp.stack([key_fns[i]() for _ in range(cycles)], axis=0)
            for i in run_indices
        ]
        t_pred = time.monotonic()
        batch_outputs = cuda_batched_val.run_batched_validation_model(
            prediction_model,
            [seq_params_list[i] for i in run_indices],
            model_num,
            keys_for_run,
            num_recycles=num_recycles,
            batch_size=eff_bs,
            max_batch_cap=max_batch_cap,
            cdu_mod=cdu_mod,
        )
        pred_s = time.monotonic() - t_pred
        if telemetry is not None:
            telemetry.add_sub("af2_monomer_s", pred_s)
            if telemetry.step_stats.get("val_mono_iter0_s") is None:
                telemetry.step_stats["val_mono_iter0_s"] = round(pred_s, 6)

        for i, (loss_i, aux_i) in zip(run_indices, batch_outputs):
            mpnn_design_name = norm_cands[i][1]
            binder_alone_pdb = os.path.join(
                design_paths["MPNN/Binder"], f"{mpnn_design_name}_model{model_num+1}.pdb"
            )
            cand_aux = cuda_batched_val.materialize_colabdesign_aux(
                prediction_model,
                loss_i,
                aux_i,
                model_num=model_num,
                num_recycles=num_recycles,
            )
            cuda_batched_val.save_model_pdb_from_aux(prediction_model, binder_alone_pdb, cand_aux)
            prediction_metrics = copy_dict(cand_aux["log"])

            t_aln = time.monotonic()
            align_pdbs(
                trajectory_pdb,
                binder_alone_pdb,
                binder_chain,
                "A",
                use_pyrosetta=use_pyrosetta,
                backend=backend,
            )
            if telemetry is not None:
                telemetry.add_sub("monomer_align_rmsd_s", time.monotonic() - t_aln)

            stats = {
                "pLDDT": round(prediction_metrics["plddt"], 2),
                "pTM": round(prediction_metrics["ptm"], 2),
                "pAE": round(prediction_metrics["pae"], 2),
            }
            all_stats[i][model_num + 1] = stats

            if _should_prune_monomer_after_model(
                stats, model_num, idx_m, total_models, all_stats[i], filters,
                active_filters=active_filters, save_all=save_all,
            ):
                active[i] = False

    return all_stats


def predict_binder_alone_batch(prediction_model, candidates, length, trajectory_pdb, binder_chain, prediction_models, advanced_settings, design_paths, seed=None, use_pyrosetta=True, backend=None, telemetry=None, filters=None, *, batch_size=None, max_batch_size=None):
    """Metal T-batched monomer AF2 validation across ``candidates`` with exact scalar fallback.

    Returns ``[binder_stats, ...]`` aligned 1:1 with ``candidates``.
    """
    from . import metal_batched_val

    norm_cands = _normalize_batch_candidates(candidates)
    n_cands = len(norm_cands)
    if n_cands == 0:
        return []

    if batch_size is None:
        total_len = metal_batched_val.get_model_total_len(prediction_model, fallback_len=length)
        eff_batch = metal_batched_val.resolve_metal_val_batch_size(
            total_len,
            is_monomer=True,
            subbatch_size=metal_batched_val.get_model_subbatch_size(prediction_model),
        )
    else:
        eff_batch = max(1, int(batch_size))
    if max_batch_size is not None:
        eff_batch = min(eff_batch, max(1, int(max_batch_size)))

    if (
        eff_batch <= 1
        or n_cands <= 1
        or not metal_batched_val.supports_batched_af2_validation(prediction_model)
    ):
        return [
            predict_binder_alone(
                prediction_model,
                seq_s,
                name_s,
                length,
                trajectory_pdb,
                binder_chain,
                prediction_models,
                advanced_settings,
                design_paths,
                seed=seed,
                use_pyrosetta=use_pyrosetta,
                backend=backend,
                telemetry=telemetry,
                filters=filters,
            )
            for seq_s, name_s in norm_cands
        ]

    save_all = bool(advanced_settings.get("save_all", False))
    early_prune = early_filter_prune_enabled(advanced_settings.get("early_filter_prune"))
    active_filters = bool(early_prune and (not save_all) and filters and has_active_filters(filters))
    num_recycles = int(advanced_settings["num_recycles_validation"])
    total_models = len(prediction_models)

    states = [
        {
            "seq": seq_s,
            "name": name_s,
            "stats": {},
            "active": True,
            "key_gen": metal_batched_val.make_candidate_validation_key_gen(seed, name_s, "monomer"),
        }
        for seq_s, name_s in norm_cands
    ]
    key_gens = [st["key_gen"] for st in states]

    for idx_m, model_num in enumerate(prediction_models):
        active_idxs = [
            i for i, st in enumerate(states)
            if st["active"]
            and not os.path.exists(os.path.join(design_paths["MPNN/Binder"], f"{st['name']}_model{model_num+1}.pdb"))
        ]
        if not active_idxs:
            continue
        active_seqs = [states[i]["seq"] for i in active_idxs]
        active_keys = _build_batch_model_keys(prediction_model, key_gens, active_idxs, num_recycles)

        def _on_cand(local_i, log_i, aux_i, _idx_m=idx_m, _mnum=model_num, _aidxs=active_idxs):
            st = states[_aidxs[local_i]]
            binder_alone_pdb = os.path.join(design_paths["MPNN/Binder"], f"{st['name']}_model{_mnum+1}.pdb")
            if aux_i is not None:
                metal_batched_val.save_validation_pdb(prediction_model, binder_alone_pdb, aux_i)
                t_aln = time.monotonic()
                align_pdbs(trajectory_pdb, binder_alone_pdb, binder_chain, "A", use_pyrosetta=use_pyrosetta, backend=backend)
                if telemetry is not None:
                    telemetry.add_sub("monomer_align_rmsd_s", time.monotonic() - t_aln)
            stats = {
                'pLDDT': round(log_i['plddt'], 2),
                'pTM': round(log_i['ptm'], 2),
                'pAE': round(log_i['pae'], 2),
            }
            st["stats"][_mnum + 1] = stats
            if _should_prune_monomer_after_model(
                stats, _mnum, _idx_m, total_models, st["stats"], filters,
                active_filters=active_filters, save_all=save_all,
            ):
                st["active"] = False

        metal_batched_val.run_batched_validation_model(
            prediction_model,
            active_seqs,
            model_num=model_num,
            num_recycles=num_recycles,
            keys_per_candidate=active_keys,
            batch_size=eff_batch,
            on_candidate=_on_cand,
            telemetry=telemetry,
            telemetry_sub_key="af2_monomer_s",
            telemetry_iter0_key="val_mono_iter0_s",
        )

    return [st["stats"] for st in states]

_MPNN_RNG_LOCK = threading.RLock()


# run MPNN to generate sequences for binders
def _construct_mpnn_model_isolated(*, backbone_noise, model_name, weights):
    """Instantiate ProteinMPNN under a lock without perturbing global ``np.random`` or ``random`` state."""
    with _MPNN_RNG_LOCK:
        np_state = np.random.get_state()
        py_state = random.getstate()
        try:
            random.seed(secrets.randbits(64))
            return mk_mpnn_model(backbone_noise=backbone_noise, model_name=model_name, weights=weights)
        finally:
            np.random.set_state(np_state)
            random.setstate(py_state)


def _reset_mpnn_seed_isolated(mpnn_model, explicit_seed=None):
    """Refresh MPNN JAX PRNG key without mutating global RNG."""
    if explicit_seed is None:
        seed_val = int(secrets.randbits(31))
    else:
        seed_val = int(explicit_seed) & 0x7FFFFFFF
    # Stock ColabDesign mk_mpnn_model.set_seed(seed) calls np.random.seed(seed) globally
    # before setting self.key = Key(seed=seed).get; update self.key directly when unmodified
    # so concurrent threads never observe global NumPy/Python RNG mutations.
    if getattr(type(mpnn_model), "set_seed", None) is mk_mpnn_model.set_seed:
        mpnn_model.key = Key(seed=seed_val).get
        return
    with _MPNN_RNG_LOCK:
        np_state = np.random.get_state()
        py_state = random.getstate()
        try:
            if explicit_seed is None:
                random.seed(secrets.randbits(64))
                mpnn_model.set_seed(None)
            else:
                random.seed(seed_val)
                mpnn_model.set_seed(seed_val)
        finally:
            np.random.set_state(np_state)
            random.setstate(py_state)


def mpnn_gen_sequence(trajectory_pdb, binder_chain, trajectory_interface_residues, advanced_settings, *, clear_gpu_memory=False, mpnn_seed=None):
    from . import runtime_lifecycle
    cdu_mod = sys.modules.get(__name__)
    if clear_gpu_memory:
        runtime_lifecycle.release_transient_buffers(cdu_mod=cdu_mod)
        mpnn_model = _construct_mpnn_model_isolated(
            backbone_noise=advanced_settings["backbone_noise"],
            model_name=advanced_settings["model_path"],
            weights=advanced_settings["mpnn_weights"],
        )
        if mpnn_seed is not None:
            _reset_mpnn_seed_isolated(mpnn_model, explicit_seed=mpnn_seed)
    else:
        cache_key = (
            float(advanced_settings["backbone_noise"]),
            str(advanced_settings["model_path"]),
            str(advanced_settings["mpnn_weights"]),
            jax.default_backend(),
        )
        with _MPNN_RNG_LOCK:
            mpnn_model = _MPNN_MODEL_CACHE.get(cache_key)
            if mpnn_model is not None and _tree_has_deleted_array(getattr(mpnn_model, "_params", None)):
                _MPNN_MODEL_CACHE.pop(cache_key, None)
                mpnn_model = None
            if mpnn_model is None:
                mpnn_model = _construct_mpnn_model_isolated(
                    backbone_noise=advanced_settings["backbone_noise"],
                    model_name=advanced_settings["model_path"],
                    weights=advanced_settings["mpnn_weights"],
                )
                _MPNN_MODEL_CACHE[cache_key] = mpnn_model
                if mpnn_seed is not None:
                    _reset_mpnn_seed_isolated(mpnn_model, explicit_seed=mpnn_seed)
            else:
                _reset_mpnn_seed_isolated(mpnn_model, explicit_seed=mpnn_seed)

    # check whether keep the interface generated by the trajectory or whether to redesign with MPNN
    design_chains = 'A,' + binder_chain

    if advanced_settings["mpnn_fix_interface"]:
        fixed_positions = 'A,' + trajectory_interface_residues
        fixed_positions = fixed_positions.rstrip(",")
        print("Fixing interface residues: "+trajectory_interface_residues)
    else:
        fixed_positions = 'A'

    # prepare inputs for MPNN
    from .mpnn_patches import prepare_mpnn_inputs
    prepare_mpnn_inputs(
        mpnn_model,
        pdb_filename=trajectory_pdb,
        chain=design_chains,
        fix_pos=fixed_positions,
        rm_aa=advanced_settings["omit_AAs"],
    )

    # sample MPNN sequences in parallel
    mpnn_sequences = mpnn_model.sample(temperature=advanced_settings["sampling_temp"], num=1, batch=advanced_settings["num_seqs"]) 

    return mpnn_sequences

def _has_valid_best_aux(af_model) -> bool:
    """Return True iff ``af_model._tmp['best']['aux']`` holds a valid optimization result."""
    tmp = getattr(af_model, "_tmp", None)
    if not isinstance(tmp, dict):
        return False
    best = tmp.get("best")
    return isinstance(best, dict) and isinstance(best.get("aux"), dict)


def _score_and_filter_complex_model(
    *,
    prediction_model,
    cand_aux,
    model_num: int,
    idx_m: int,
    total_models: int,
    complex_pdb: str,
    prediction_stats: dict,
    pass_af2_filters: bool,
    filter_failures: dict,
    filters: dict,
    early_prune: bool,
    save_all: bool,
    telemetry,
    save_pdb_fn,
) -> bool:
    """Shared per-model complex AF2 scoring, early filtering, PDB write, and ipSAE computation."""
    prediction_metrics = copy_dict(cand_aux["log"])
    _raw_iptm_val = float(prediction_metrics["i_ptm"])
    stats = {
        "pLDDT": round(prediction_metrics["plddt"], 2),
        "pTM": round(prediction_metrics["ptm"], 2),
        "i_pTM": round(prediction_metrics["i_ptm"], 2),
        "pAE": round(prediction_metrics["pae"], 2),
        "i_pAE": round(prediction_metrics["i_pae"], 2),
        "ipSAE": None,
    }
    prediction_stats[model_num + 1] = stats

    filter_conditions = (
        (f"{model_num+1}_pLDDT", "pLDDT", True),
        (f"{model_num+1}_pTM", "pTM", True),
        (f"{model_num+1}_i_pTM", "i_pTM", True),
        (f"{model_num+1}_pAE", "pAE", False),
        (f"{model_num+1}_i_pAE", "i_pAE", False),
    )
    for filter_name, stats_key, default_higher in filter_conditions:
        filter_cfg = filters.get(filter_name, {})
        threshold = filter_cfg.get("threshold")
        if threshold is not None:
            higher = filter_cfg.get("higher", default_higher)
            metric_val = stats[stats_key]
            if isinstance(metric_val, (float, np.floating)) and not math.isfinite(float(metric_val)):
                pass_af2_filters = False
                filter_failures[filter_name] = filter_failures.get(filter_name, 0) + 1
            elif higher and metric_val < threshold:
                pass_af2_filters = False
                filter_failures[filter_name] = filter_failures.get(filter_name, 0) + 1
            elif (not higher) and metric_val > threshold:
                pass_af2_filters = False
                filter_failures[filter_name] = filter_failures.get(filter_name, 0) + 1

    if early_prune and pass_af2_filters and not save_all and (idx_m + 1) < total_models:
        unreachable = checks_out_of_reach(
            filters,
            prediction_stats,
            total_models=total_models,
            allowed_metrics=("pLDDT", "pTM", "i_pTM", "pAE", "i_pAE"),
            save_all=save_all,
        )
        if unreachable:
            pass_af2_filters = False
            for filter_name in unreachable:
                filter_failures[filter_name] = filter_failures.get(filter_name, 0) + 1

    if idx_m == 0 and pass_af2_filters and telemetry is not None:
        telemetry.counts["n_mpnn_m1_passed"] = telemetry.counts.get("n_mpnn_m1_passed", 0) + 1

    if pass_af2_filters or save_all:
        if math.isfinite(_raw_iptm_val):
            stats["_raw_i_ptm"] = _raw_iptm_val
        save_pdb_fn(complex_pdb)

        t_ipsae = time.monotonic()
        try:
            pae_matrix = np.array(cand_aux["pae"])
            target_len = prediction_model._target_len
            binder_len = prediction_model._binder_len
            try:
                ipsae_result = calculate_ipsae(pae_matrix, target_len, binder_len, return_raw=True)
            except TypeError:
                ipsae_result = calculate_ipsae(pae_matrix, target_len, binder_len)
            ipsae_score = ipsae_result["ipSAE"]
            ipsae_raw_score = ipsae_result.get("ipSAE_raw", ipsae_score)
        except Exception:
            ipsae_score = None
            ipsae_raw_score = None
        if telemetry is not None:
            telemetry.add_sub("ipsae_val_s", time.monotonic() - t_ipsae)
        stats["ipSAE"] = ipsae_score
        if isinstance(ipsae_raw_score, (int, float, np.floating)) and not isinstance(ipsae_raw_score, bool):
            _raw_ipsae_val = float(ipsae_raw_score)
            if math.isfinite(_raw_ipsae_val):
                stats["_raw_ipSAE"] = _raw_ipsae_val

    return pass_af2_filters


# Get pLDDT of best model
def get_best_plddt(af_model, length):
    plddt = np.asarray(af_model._tmp["best"]["aux"]["plddt"])
    length_i = int(length)
    t_len = getattr(af_model, "_target_len", None)
    if t_len is not None and plddt.shape[0] >= int(t_len) + length_i:
        return round(float(np.mean(plddt[int(t_len) : int(t_len) + length_i])), 2)
    return round(float(np.mean(plddt[-length_i:])), 2)

# Define radius of gyration loss for colabdesign
def add_rg_loss(self, weight=0.1):
    '''add radius of gyration loss'''
    def loss_fn(inputs, outputs):
        xyz = outputs["structure_module"]
        ca = xyz["final_atom_positions"][:,residue_constants.atom_order["CA"]]
        if "_fbc_pad_binder_mask" in inputs:
            b_mask = jnp.asarray(inputs["_fbc_pad_binder_mask"], dtype=jnp.float32) * jnp.asarray(
                inputs["seq_mask"], dtype=jnp.float32
            )
            valid = b_mask > 0
            n_binder = jnp.maximum(
                jnp.where(valid, b_mask, jnp.zeros_like(b_mask)).sum(),
                jnp.float32(1.0),
            )
            ca_safe = jnp.where(valid[:, None], ca, jnp.zeros_like(ca))
            ca_mean = ca_safe.sum(axis=0) / n_binder
            sq_dist = jnp.square(ca_safe - ca_mean[None, :]).sum(axis=-1)
            rg = jnp.sqrt(jnp.where(valid, sq_dist, jnp.zeros_like(sq_dist)).sum() / n_binder + 1e-8)
            rg_th = 2.38 * (n_binder ** 0.365)
            rg = jax.nn.elu(rg - rg_th)
            return {"rg": rg}
        ca = ca[-self._binder_len:]
        rg = jnp.sqrt(jnp.square(ca - ca.mean(0)).sum(-1).mean() + 1e-8)
        rg_th = 2.38 * ca.shape[0] ** 0.365

        rg = jax.nn.elu(rg - rg_th)
        return {"rg":rg}

    loss_fn._fbc_prev_readonly = True
    loss_fn._fbc_pad_safe = True
    self._callbacks["model"]["loss"].append(loss_fn)
    self.opt["weights"]["rg"] = float(weight)

# Define interface pTM loss for colabdesign
def add_i_ptm_loss(self, weight=0.1):
    def loss_iptm(inputs, outputs):
        if "_fbc_pad_binder_mask" in inputs:
            from .af2_padding import get_padded_ptm

            p = 1.0 - get_padded_ptm(inputs, outputs, interface=True)
            return {"i_ptm": mask_loss(p)}
        p = 1 - get_ptm(inputs, outputs, interface=True)
        i_ptm = mask_loss(p)
        return {"i_ptm": i_ptm}
    
    loss_iptm._fbc_prev_readonly = True
    loss_iptm._fbc_pad_safe = True
    self._callbacks["model"]["loss"].append(loss_iptm)
    self.opt["weights"]["i_ptm"] = float(weight)

# add helicity loss
def add_helix_loss(self, weight=0):
    def binder_helicity(inputs, outputs):  
      if "offset" in inputs:
        offset = inputs["offset"]
      else:
        idx = inputs["residue_index"].flatten()
        offset = idx[:,None] - idx[None,:]

      # define distogram
      dgram = outputs["distogram"]["logits"]
      dgram_bins = get_dgram_bins(outputs)
      if "_fbc_pad_binder_mask" in inputs:
        b_valid = (jnp.asarray(inputs["_fbc_pad_binder_mask"]) > 0) & (jnp.asarray(inputs["seq_mask"]) > 0)
        mask_2d = b_valid[:, None] & b_valid[None, :]
        safe_dgram = jnp.where(mask_2d[..., None], dgram, jnp.zeros_like(dgram))
        x = _get_con_loss(safe_dgram, dgram_bins, cutoff=6.0, binary=True)
        if offset is None:
          diag_mask = jnp.diagonal(mask_2d, 3)
          diag_x = jnp.diagonal(x, 3)
          helix_loss = jnp.where(diag_mask, diag_x, jnp.zeros_like(diag_x)).sum() + (
              diag_mask.astype(jnp.float32).sum() + 1e-8
          )
        else:
          mask = mask_2d & (offset == 3)
          helix_loss = jnp.where(mask, x, jnp.zeros_like(x)).sum() / (mask.sum() + 1e-8)
        return {"helix": helix_loss}

      mask_2d = np.outer(np.append(np.zeros(self._target_len), np.ones(self._binder_len)), np.append(np.zeros(self._target_len), np.ones(self._binder_len)))

      x = _get_con_loss(dgram, dgram_bins, cutoff=6.0, binary=True)
      if offset is None:
        if mask_2d is None:
          helix_loss = jnp.diagonal(x,3).mean()
        else:
          helix_loss = jnp.diagonal(x * mask_2d,3).sum() + (jnp.diagonal(mask_2d,3).sum() + 1e-8)
      else:
        mask = offset == 3
        if mask_2d is not None:
          mask = jnp.where(mask_2d,mask,0)
        helix_loss = jnp.where(mask,x,0.0).sum() / (mask.sum() + 1e-8)

      return {"helix":helix_loss}
    binder_helicity._fbc_prev_readonly = True
    binder_helicity._fbc_pad_safe = True
    self._callbacks["model"]["loss"].append(binder_helicity)
    self.opt["weights"]["helix"] = float(weight)

# add N- and C-terminus distance loss
def add_termini_distance_loss(self, weight=0.1, threshold_distance=7.0):
    '''Add loss penalizing the distance between N and C termini'''
    def loss_fn(inputs, outputs):
        xyz = outputs["structure_module"]
        ca = xyz["final_atom_positions"][:, residue_constants.atom_order["CA"]]
        if "_fbc_pad_target_len" in inputs and "_fbc_pad_binder_len" in inputs:
            valid = (jnp.asarray(inputs["_fbc_pad_binder_mask"]) > 0) & (jnp.asarray(inputs["seq_mask"]) > 0)
            ca_safe = jnp.where(valid[:, None], ca, jnp.zeros_like(ca))
            t_idx = jnp.asarray(inputs["_fbc_pad_target_len"], dtype=jnp.int32)
            b_len = jnp.asarray(inputs["_fbc_pad_binder_len"], dtype=jnp.int32)
            n_terminus = ca_safe[t_idx]
            c_terminus = ca_safe[t_idx + b_len - jnp.int32(1)]
        else:
            ca = ca[-self._binder_len:]  # Considering only the last _binder_len residues
            # Extract N-terminus (first CA atom) and C-terminus (last CA atom)
            n_terminus = ca[0]
            c_terminus = ca[-1]

        # Compute the distance between N and C termini
        termini_distance = jnp.linalg.norm(n_terminus - c_terminus)

        # Compute the deviation from the threshold distance using ELU activation
        deviation = jax.nn.elu(termini_distance - threshold_distance)

        # Ensure the loss is never lower than 0
        termini_distance_loss = jax.nn.relu(deviation)
        return {"NC": termini_distance_loss}

    # Append the loss function to the model callbacks
    loss_fn._fbc_prev_readonly = True
    loss_fn._fbc_pad_safe = True
    self._callbacks["model"]["loss"].append(loss_fn)
    self.opt["weights"]["NC"] = float(weight)

# plot design trajectory losses
def plot_trajectory(af_model, design_name, design_paths):
    from . import design_loop

    design_loop.render_trajectory_plots_oo(af_model, design_name, design_paths)
