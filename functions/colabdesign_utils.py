# Portions Copyright (c) 2024 Martin Pacesa (MIT License; see THIRD_PARTY_LICENSES.md).
# Modifications and additions Copyright (c) 2026 Ariax Bio, LLC.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0

####################################
############## ColabDesign functions
####################################
### Import dependencies
import gc, os, re, shutil, math, pickle
from collections import OrderedDict
import contextlib
import time
import warnings
import matplotlib.cm as cm
import matplotlib.pyplot as plt
import numpy as np
import jax
import jax.numpy as jnp
from scipy.special import softmax
from colabdesign import mk_afdesign_model, clear_mem as _colabdesign_clear_mem


def clear_mem():
    """Clear ColabDesign/JAX live buffers and release freed Metal MLX pool pages."""
    _colabdesign_clear_mem()
    _clear_metal_cache()
from colabdesign.mpnn import mk_mpnn_model
from colabdesign.af.alphafold.common import residue_constants
from colabdesign.af.loss import get_ptm, mask_loss, get_dgram_bins, _get_con_loss
from colabdesign.shared.utils import copy_dict
from .biopython_utils import hotspot_residues, calculate_clash_score, calc_ss_percentage, calculate_percentages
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
    """Return a stable cache key for a PDB path or inline PDB text."""
    starting_pdb = os.fspath(starting_pdb)
    if "\n" not in starting_pdb:
        stat = os.stat(starting_pdb)
        return (os.path.realpath(starting_pdb), stat.st_size, stat.st_mtime_ns)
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
    if hasattr(model, "_inputs") and isinstance(model._inputs, dict):
        model._inputs.pop("prev", None)


_SHARED_AF_PARAMS = {}
_SHARED_OPT_CACHE = {}
_MPNN_MODEL_CACHE = {}
_RUNTIME_OPTS_INSTALLED = False


def _cuda_subbatch_threshold():
    """Return active CUDA subbatching threshold (VRAM-gated 384-1024 with cuEquivariance, 384 stock)."""
    try:
        from .cuda_utils import cuda_subbatch_threshold
        return cuda_subbatch_threshold()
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


def _tree_has_deleted_array(tree):
    """Return True if any JAX array leaf in `tree` has been deleted (e.g. via clear_mem)."""
    for leaf in jax.tree_util.tree_leaves(tree):
        is_deleted = getattr(leaf, "is_deleted", None)
        if callable(is_deleted) and is_deleted():
            return True
    return False


def _normalize_device_inputs(model, dev):
    """Ensure params['seq'], inputs['prev'], initial_atom_pos, and opt scalars have uniform device types."""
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
        for k in ("soft", "hard", "temp", "alpha", "learning_rate", "fape_cutoff"):
            if k in opt and not isinstance(opt[k], (float, np.floating, jax.Array)):
                opt[k] = float(opt[k])
        for k in ("dropout", "pssm_hard", "norm_seq_grad", "sample_models"):
            if k in opt and not isinstance(opt[k], bool):
                opt[k] = bool(opt[k])


def _install_colabdesign_runtime_optimizations():
    """Install idempotent exact-numerics caching & JIT deduplication hooks in ColabDesign."""
    global _RUNTIME_OPTS_INSTALLED
    if _RUNTIME_OPTS_INSTALLED:
        return
    _RUNTIME_OPTS_INSTALLED = True

    from colabdesign.af.alphafold.model import data as af_data
    from colabdesign.af import design as af_design
    from colabdesign.shared import model as shared_model

    # 1. Share immutable AF2 Haiku params across length switches and design/validation models,
    #    reloading transparently if clear_mem() deleted the cached device arrays.
    if not getattr(af_data.get_model_haiku_params, "_fbc_shared_cached", False):
        orig_get_params = af_data.get_model_haiku_params

        def _cached_get_params(model_name, data_dir=".", fuse=None):
            fuse_key = None if fuse is None else bool(fuse)
            dev_key = str(jax.devices()[0])
            key = (os.path.realpath(str(data_dir)), str(model_name), fuse_key, jax.default_backend(), dev_key)
            cached = _SHARED_AF_PARAMS.get(key)
            if cached is not None and _tree_has_deleted_array(cached):
                _SHARED_AF_PARAMS.pop(key, None)
                cached = None
            if cached is None:
                loaded = orig_get_params(model_name=model_name, data_dir=data_dir, fuse=fuse)
                if loaded is None:
                    return None
                _SHARED_AF_PARAMS[key] = loaded
                return loaded
            return cached

        _cached_get_params._fbc_shared_cached = True
        af_data.get_model_haiku_params = _cached_get_params

    # 2. Collapse redundant grad_fn (3 -> 1) and fn (2 -> 1) compiles by normalizing
    #    device placement & dtypes of params['seq'], inputs['prev'], and opt scalars
    if not getattr(af_design._af_design._single, "_fbc_jit_norm", False):
        def _norm_single(self, model_params, backprop=True):
            dev = jax.devices()[0]
            self._inputs["opt"] = self.opt
            _normalize_device_inputs(self, dev)
            flags = [self._params, model_params, self._inputs, self.key()]
            if backprop:
                (loss, aux), grad = self._model["grad_fn"](*flags)
            else:
                loss, aux = self._model["fn"](*flags)
                grad = jax.tree_util.tree_map(np.zeros_like, self._params)
            aux.update({"loss": loss, "grad": grad})
            return aux

        _norm_single._fbc_jit_norm = True
        af_design._af_design._single = _norm_single

    if not getattr(af_design._af_design._recycle, "_fbc_cached_prev", False):
        orig_recycle = af_design._af_design._recycle

        def _fast_recycle(self, model_params, num_recycles=None, backprop=True):
            a = self._args
            mode = a["recycle_mode"]
            if mode not in ("backprop", "add_prev") and ("prev" not in self._inputs or a["clear_prev"]):
                L = self._inputs["residue_index"].shape[0]
                dev = jax.devices()[0]
                cache_key = (L, bool(a["use_dgram"]), dev)
                zero_prev = getattr(self, "_fbc_zero_prev_cache", None)
                if zero_prev is None or zero_prev[0] != cache_key or _tree_has_deleted_array(zero_prev[1]):
                    zp = {
                        "prev_msa_first_row": jax.device_put(jnp.zeros((L, 256), dtype=jnp.float32), dev),
                        "prev_pair": jax.device_put(jnp.zeros((L, L, 128), dtype=jnp.float32), dev),
                        "prev_pos": jax.device_put(jnp.zeros((L, 37, 3), dtype=jnp.float32), dev),
                    }
                    if a["use_dgram"]:
                        zp["prev_dgram"] = jax.device_put(jnp.zeros((L, L, 64), dtype=jnp.float32), dev)
                    self._fbc_zero_prev_cache = (cache_key, zp)
                prev = dict(self._fbc_zero_prev_cache[1])
                batch = self._inputs.get("batch")
                if a["use_initial_guess"] and batch is not None:
                    prev["prev_pos"] = jax.device_put(
                        jnp.asarray(batch["all_atom_positions"], dtype=jnp.float32), dev
                    )
                self._inputs["prev"] = prev
                if a["use_initial_atom_pos"]:
                    if batch is not None:
                        self._inputs["initial_atom_pos"] = jax.device_put(
                            jnp.asarray(batch["all_atom_positions"], dtype=jnp.float32), dev
                        )
                    else:
                        self._inputs["initial_atom_pos"] = prev["prev_pos"]

                if num_recycles is None:
                    num_recycles = self.opt["num_recycles"]
                cycles = num_recycles + 1
                mask = [0] * cycles
                if mode == "sample":
                    mask[np.random.randint(0, cycles)] = 1
                if mode == "average":
                    mask = [1 / cycles] * cycles
                if mode == "last":
                    mask[-1] = 1
                if mode == "first":
                    mask[0] = 1

                grad = []
                for m in mask:
                    if m == 0:
                        aux = self._single(model_params, backprop=False)
                    else:
                        aux = self._single(model_params, backprop)
                        grad.append(jax.tree_util.tree_map(lambda x: x * m, aux["grad"]))
                    self._inputs["prev"] = aux["prev"]
                    if a["use_initial_atom_pos"]:
                        self._inputs["initial_atom_pos"] = aux["prev"]["prev_pos"]

                aux["grad"] = jax.tree_util.tree_map(lambda *x: np.stack(x).sum(0), *grad)
                aux["num_recycles"] = num_recycles
                return aux
            return orig_recycle(self, model_params, num_recycles=num_recycles, backprop=backprop)

        _fast_recycle._fbc_cached_prev = True
        af_design._af_design._recycle = _fast_recycle

    # 3. Reuse compiled optax update_grad function across trajectory restarts
    if not getattr(shared_model.design_model.set_optimizer, "_fbc_opt_cached", False):
        import optax

        orig_set_opt = shared_model.design_model.set_optimizer

        def _cached_set_optimizer(self, optimizer=None, learning_rate=None, norm_seq_grad=None, **kwargs):
            if optimizer is None:
                optimizer = self._args["optimizer"]
            if learning_rate is not None:
                self.opt["learning_rate"] = learning_rate
            if norm_seq_grad is not None:
                self.opt["norm_seq_grad"] = norm_seq_grad
            if kwargs:
                return orig_set_opt(self, optimizer=optimizer, learning_rate=learning_rate,
                                    norm_seq_grad=norm_seq_grad, **kwargs)
            key = (str(optimizer), jax.default_backend())
            if key not in _SHARED_OPT_CACHE:
                supported_opts = {
                    "adabelief", "adafactor", "adagrad", "adam", "adamw",
                    "fromage", "lamb", "lars", "noisy_sgd", "dpsgd",
                    "radam", "rmsprop", "sgd", "sm3", "yogi",
                }
                if optimizer not in supported_opts:
                    raise KeyError(optimizer)
                o = getattr(optax, optimizer)(1.0)
                def update_grad(state, grad, params):
                    updates, state = o.update(grad, state, params)
                    grad = jax.tree_util.tree_map(lambda x: -x, updates)
                    return state, grad
                _SHARED_OPT_CACHE[key] = (o, jax.jit(update_grad))
            o, jit_update = _SHARED_OPT_CACHE[key]
            if "seq" in self._params:
                self._params["seq"] = jax.device_put(
                    jnp.asarray(self._params["seq"], dtype=jnp.float32), jax.devices()[0]
                )
            self._state = o.init(self._params)
            self._optimizer = jit_update

        _cached_set_optimizer._fbc_opt_cached = True
        shared_model.design_model.set_optimizer = _cached_set_optimizer


def _default_runtime_cache_len_slots():
    """Return runtime multi-length LRU slot count (1 by default; opt-in via env override)."""
    env_slots = os.environ.get("FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS")
    if env_slots is not None and env_slots.strip() != "":
        try:
            return max(1, int(env_slots))
        except ValueError:
            return 1
    return 1


class TrajectoryDesignRuntime:
    """AF2 weights and JIT functions for one active exact binder length (or RAM-aware LRU)."""

    def __init__(self, max_cached_lengths=None):
        self.model = None
        self.signature = None
        self.lengths = set()
        self.initial_opt = None
        self._warm_snapshot = None
        if max_cached_lengths is None:
            max_cached_lengths = _default_runtime_cache_len_slots()
        self.max_cached_lengths = max(1, int(max_cached_lengths))
        self._length_cache = OrderedDict()

    def invalidate(self):
        """Retire a runner only after its outputs and validators are finished.

        Do not call ColabDesign's clear_mem here: it deletes *all* live backend
        buffers, including buffers held by unrelated callers. Dropping the
        model, clearing JAX caches, and releasing unreferenced Metal/MLX cache
        pools lets unreachable buffers and executables go without invalidating
        objects that still have owners.
        """
        if self.model is not None and hasattr(self.model, "_fbc_zero_prev_cache"):
            delattr(self.model, "_fbc_zero_prev_cache")
        for _, entry in list(self._length_cache.items()):
            if hasattr(entry[0], "_fbc_zero_prev_cache"):
                delattr(entry[0], "_fbc_zero_prev_cache")
        self.model = self.initial_opt = self.signature = None
        self._warm_snapshot = None
        self._length_cache.clear()
        self.lengths.clear()
        # ColabDesign's bound methods and callbacks form reference cycles.
        gc.collect()
        jax.clear_caches()
        gc.collect()
        _clear_metal_cache()

    def release_outputs(self):
        """Called after the driver has consumed the finished trajectory."""
        _release_af_model_state(self.model)
        _clear_metal_cache()

    def _apply_design_weights(self, model, helicity, settings, *, fresh):
        model.opt["weights"].update(pae=settings["weights_pae_intra"], plddt=settings["weights_plddt"],
                                    i_pae=settings["weights_pae_inter"], con=settings["weights_con_intra"],
                                    i_con=settings["weights_con_inter"])
        model.opt["con"].update(num=settings["intra_contact_number"], cutoff=settings["intra_contact_distance"],
                                binary=False, seqsep=9)
        model.opt["i_con"].update(num=settings["inter_contact_number"], cutoff=settings["inter_contact_distance"],
                                  binary=False)

        losses = []
        if settings["use_rg_loss"]:
            losses.append(("rg", add_rg_loss, settings["weights_rg"]))
        if settings["use_i_ptm_loss"]:
            losses.append(("i_ptm", add_i_ptm_loss, settings["weights_iptm"]))
        if settings["use_termini_distance_loss"]:
            losses.append(("NC", add_termini_distance_loss, settings["weights_termini_loss"]))
        losses.append(("helix", add_helix_loss, helicity))
        for name, register, weight in losses:
            if fresh:
                register(model, weight)
            else:
                model.opt["weights"][name] = weight

    def prepare(self, starting_pdb, chain, hotspot, length, seed, helicity, settings):
        _install_colabdesign_runtime_optimizations()
        backend = jax.default_backend()
        cuda_limit = _cuda_subbatch_threshold() if backend != "metal" else 384
        target = _target_pdb_key(starting_pdb)
        signature = (backend, cuda_limit, target, chain, hotspot, settings["af_params_dir"], settings["use_multimer_design"],
                     settings["num_recycles_design"], settings["use_rg_loss"],
                     settings["use_i_ptm_loss"], settings["use_termini_distance_loss"])
        warm_key = (signature, int(length), settings["omit_AAs"],
                    settings["rm_template_seq_design"], settings["rm_template_sc_design"],
                    os.environ.get("FREEBINDCRAFT_METAL_CHUNKING", ""))

        if self.signature is not None and signature != self.signature:
            self.invalidate()
        elif self.max_cached_lengths > 1 and length in self._length_cache:
            self._length_cache.move_to_end(length)
            cached_model, cached_opt, cached_snap = self._length_cache[length]
            if self.model is not None and self.model is not cached_model:
                _clear_metal_cache()
            self.model, self.initial_opt, self._warm_snapshot = cached_model, cached_opt, cached_snap
        elif self.model is not None:
            # CUDA prep chooses its subbatch regime only on construction (384 stock, VRAM-gated up to 1024 with cuEquivariance).
            crosses_boundary = (backend != "metal" and
                                (sum(self.model._lengths) > cuda_limit) != (self.model._target_len + length > cuda_limit))
            if self.max_cached_lengths == 1:
                if length not in self.lengths or crosses_boundary:
                    self.invalidate()
            else:
                if length not in self._length_cache:
                    while len(self._length_cache) >= self.max_cached_lengths:
                        evicted_len, evicted_entry = self._length_cache.popitem(last=False)
                        self.lengths.discard(evicted_len)
                        evicted_model = evicted_entry[0]
                        if hasattr(evicted_model, "_fbc_zero_prev_cache"):
                            delattr(evicted_model, "_fbc_zero_prev_cache")
                        del evicted_model, evicted_entry
                        gc.collect()
                    if not self._length_cache:
                        jax.clear_caches()
                        gc.collect()
                    _clear_metal_cache()
                    self.model = self.initial_opt = self._warm_snapshot = None

        fresh = self.model is None
        self.last_prepare_fresh = fresh
        if length in self.lengths and not fresh:
            vprint(f"[AF2] Reusing design runtime for binder length {length}")
        try:
            if fresh:
                self.model = mk_afdesign_model(protocol="binder", debug=False, data_dir=settings["af_params_dir"],
                    use_multimer=settings["use_multimer_design"], num_recycles=settings["num_recycles_design"],
                    best_metric="loss")
                self.initial_opt = copy_dict(self.model.opt)
            model = self.model
            snap = self._warm_snapshot
            can_fast_warm = (
                not fresh
                and snap is not None
                and snap["key"] == warm_key
                and model.prep_inputs == snap["prep_fn"]
            )
            if can_fast_warm:
                model._inputs = copy_dict(snap["inputs"])
                model._opt = copy_dict(snap["opt"])
                model.opt = copy_dict(snap["opt"])
                model.restart(seed=seed, rm_aa=settings["omit_AAs"])
                self._apply_design_weights(model, helicity, settings, fresh=False)
            else:
                # prep_inputs snapshots opt as restart defaults and runs Metal's memory preflight.
                model.opt = copy_dict(self.initial_opt)
                model.prep_inputs(pdb_filename=starting_pdb, chain=chain, binder_len=length, hotspot=hotspot,
                                  seed=seed, rm_aa=settings["omit_AAs"], rm_target_seq=settings["rm_template_seq_design"],
                                  rm_target_sc=settings["rm_template_sc_design"])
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
        except Exception:
            # Preparation mutates the model incrementally. Retire a partially prepared runner.
            self.invalidate()
            raise

        self.signature = signature
        self.lengths.add(length)
        if self.max_cached_lengths > 1:
            self._length_cache[length] = (self.model, self.initial_opt, self._warm_snapshot)
            self._length_cache.move_to_end(length)
        return model


class ValidationModelRuntime:
    """Cached complex and lazy monomer AF2 validation models for one exact binder length."""

    def __init__(self):
        self.complex_model = None
        self.complex_signature = None
        self.binder_model = None
        self.binder_signature = None
        self.length = None
        self.last_complex_fresh = True
        self.last_binder_fresh = True

    def invalidate(self):
        """Release compiled complex/monomer validation models and collect JAX caches."""
        if (
            self.complex_model is None
            and self.binder_model is None
            and self.length is None
        ):
            return
        self.complex_model = self.complex_signature = None
        self.binder_model = self.binder_signature = None
        self.length = None
        gc.collect()
        jax.clear_caches()
        gc.collect()
        _clear_metal_cache()

    def release_outputs(self):
        """Clear transient prediction buffers while keeping compiled models warm."""
        _release_af_model_state(self.complex_model, reset_tmp_schema=True)
        _release_af_model_state(self.binder_model, reset_tmp_schema=True)
        _clear_metal_cache()

    def get_complex_model(self, starting_pdb, chain, trajectory_pdb, length, settings, multimer_validation):
        """Return a prepared complex validation model, reusing weights and XLA graphs when possible."""
        _install_colabdesign_runtime_optimizations()
        backend = jax.default_backend()
        cuda_limit = _cuda_subbatch_threshold() if backend != "metal" else 384
        use_trajectory_template = bool(settings["predict_initial_guess"] or settings["predict_bigbang"])
        target_key = _target_pdb_key(starting_pdb)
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
            int(length),
        )
        crosses_boundary = (
            self.complex_model is not None
            and backend != "metal"
            and (sum(self.complex_model._lengths) > cuda_limit)
            != (self.complex_model._target_len + length > cuda_limit)
        )
        if self.length not in (None, length):
            self.invalidate()
        elif self.complex_model is not None and (signature != self.complex_signature or crosses_boundary):
            self.complex_model = self.complex_signature = None
            gc.collect()
            jax.clear_caches()
            gc.collect()

        fresh = self.complex_model is None
        self.last_complex_fresh = fresh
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
                vprint(f"[AF2] Reusing validation complex model for binder length {length}")

            if fresh or use_trajectory_template:
                if use_trajectory_template:
                    self.complex_model.prep_inputs(
                        pdb_filename=trajectory_pdb,
                        chain="A",
                        binder_chain="B",
                        binder_len=length,
                        use_binder_template=True,
                        rm_target_seq=settings["rm_template_seq_predict"],
                        rm_target_sc=settings["rm_template_sc_predict"],
                        rm_template_ic=True,
                    )
                else:
                    self.complex_model.prep_inputs(
                        pdb_filename=starting_pdb,
                        chain=chain,
                        binder_len=length,
                        rm_target_seq=settings["rm_template_seq_predict"],
                        rm_target_sc=settings["rm_template_sc_predict"],
                    )
        except Exception:
            self.complex_model = self.complex_signature = None
            gc.collect()
            raise

        self.complex_signature = signature
        self.length = length
        return self.complex_model

    def get_binder_model(self, length, settings, multimer_validation):
        """Lazily create or reuse the monomer validation model for ``length``."""
        _install_colabdesign_runtime_optimizations()
        backend = jax.default_backend()
        cuda_limit = _cuda_subbatch_threshold() if backend != "metal" else 384
        signature = (
            backend,
            cuda_limit,
            settings["af_params_dir"],
            bool(multimer_validation),
            int(settings["num_recycles_validation"]),
            int(length),
        )
        if self.length not in (None, length):
            self.invalidate()
        elif self.binder_model is not None and signature != self.binder_signature:
            self.binder_model = self.binder_signature = None
            gc.collect()
            jax.clear_caches()
            gc.collect()

        fresh = self.binder_model is None
        self.last_binder_fresh = fresh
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
                self.binder_model.prep_inputs(length=length)
            else:
                vprint(f"[AF2] Reusing validation monomer model for binder length {length}")
        except Exception:
            self.binder_model = self.binder_signature = None
            gc.collect()
            raise

        self.binder_signature = signature
        self.length = length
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


# hallucinate a binder
def binder_hallucination(design_name, starting_pdb, chain, target_hotspot_residues, length, seed, helicity_value, design_models, advanced_settings, design_paths, failure_csv, runtime=None, telemetry=None):
    model_pdb_path = os.path.join(design_paths["Trajectory"], design_name+".pdb")
    bypass_gates = os.environ.get("FREEBINDCRAFT_BENCH_BYPASS_DESIGN_GATES", "").strip() == "1"
    t0 = time.time()
    t_prep_mono = time.monotonic()
    if runtime is None:
        clear_mem()
        runtime = TrajectoryDesignRuntime()
    af_model = runtime.prepare(starting_pdb, chain, target_hotspot_residues or None, length, seed,
                               helicity_value, advanced_settings)
    prep_s = time.monotonic() - t_prep_mono
    design_cache_hit = not bool(getattr(runtime, "last_prepare_fresh", True))
    if telemetry is not None:
        telemetry.add_sub("af2_prepare_s", prep_s)
        telemetry.design_cache_hit = design_cache_hit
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

    ### start design algorithm based on selection
    if advanced_settings["design_algorithm"] == '2stage':
        # uses gradient descend to get a PSSM profile and then uses PSSM to bias the sampling of random mutations to decrease loss
        t_alg = time.monotonic()
        s1_durs = [] if telemetry is not None else None
        with _observe_method_durations(af_model, "step", s1_durs):
            af_model.design_pssm_semigreedy(soft_iters=advanced_settings["soft_iterations"], hard_iters=advanced_settings["greedy_iterations"], tries=greedy_tries, models=design_models, 
                                            num_models=1, sample_models=advanced_settings["sample_models"], ramp_models=False, save_best=True)
        if telemetry is not None:
            telemetry.add_sub("af2_design_alg_s", time.monotonic() - t_alg)
            telemetry.record_step_durations("s1", s1_durs or [])

    elif advanced_settings["design_algorithm"] == '3stage':
        # 3 stage design using logits, softmax, and one hot encoding
        t_alg = time.monotonic()
        s1_durs = [] if telemetry is not None else None
        with _observe_method_durations(af_model, "step", s1_durs):
            af_model.design_3stage(soft_iters=advanced_settings["soft_iterations"], temp_iters=advanced_settings["temporary_iterations"], hard_iters=advanced_settings["hard_iterations"], 
                                    num_models=1, models=design_models, sample_models=advanced_settings["sample_models"], save_best=True)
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
        with _observe_method_durations(af_model, "step", s1_durs):
            af_model.design_logits(iters=50, e_soft=0.9, models=design_models, num_models=1, sample_models=advanced_settings["sample_models"], save_best=True)
        if telemetry is not None:
            telemetry.add_sub("af2_s1a_logits50_s", time.monotonic() - t_s1a_mono)
            telemetry.record_step_durations("s1", s1_durs or [])
        vprint(f"[AF2] Stage 1 logits in {time.time()-t_logits:.2f}s")

        # determine pLDDT of best iteration according to lowest 'loss' value
        initial_plddt = get_best_plddt(af_model, length)
        s1_passed = bool(initial_plddt > 0.65)
        if (not s1_passed) and natural_exit_gate is None:
            natural_exit_gate = "S1_50"

        # if best iteration has high enough confidence (or benchmark gate bypass enabled) then continue
        if s1_passed or bypass_gates:
            if s1_passed:
                print("Initial trajectory pLDDT good, continuing: "+str(initial_plddt))
            else:
                print(f"[BENCH] Bypassing Stage 1 pLDDT gate ({initial_plddt} <= 0.65)")
            soft_iterations = advanced_settings["soft_iterations"]
            temporary_iterations = advanced_settings["temporary_iterations"]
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
                    soft_iterations += advanced_settings["optimise_beta_extra_soft"]
                    temporary_iterations += advanced_settings["optimise_beta_extra_temp"]
                    af_model.set_opt(num_recycles=advanced_settings["optimise_beta_recycles_design"])
                    if telemetry is not None:
                        telemetry.beta_optimised = True
                    print("Beta sheeted trajectory detected, optimising settings")

            # how many logit iterations left
            logits_iter = soft_iterations - 50
            if logits_iter > 0:
                print("Stage 1: Additional Logits Optimisation")
                af_model.clear_best()
                t_logits2 = time.time()
                t_s1b_mono = time.monotonic()
                af_model.design_logits(iters=logits_iter, e_soft=1, models=design_models, num_models=1, sample_models=advanced_settings["sample_models"],
                                    ramp_recycles=False, save_best=True)
                if telemetry is not None:
                    telemetry.add_sub("af2_s1b_logits_s", time.monotonic() - t_s1b_mono)
                vprint(f"[AF2] Additional logits in {time.time()-t_logits2:.2f}s")
                af_model._tmp["seq_logits"] = af_model.aux["seq"]["logits"]
                logit_plddt = get_best_plddt(af_model, length)
                print("Optimised logit trajectory pLDDT: "+str(logit_plddt))
            else:
                logit_plddt = initial_plddt

            # perform softmax trajectory design
            if temporary_iterations > 0:
                print("Stage 2: Softmax Optimisation")
                af_model.clear_best()
                t_soft = time.time()
                t_s2_mono = time.monotonic()
                af_model.design_soft(temporary_iterations, e_temp=1e-2, models=design_models, num_models=1,
                                    sample_models=advanced_settings["sample_models"], ramp_recycles=False, save_best=True)
                if telemetry is not None:
                    telemetry.add_sub("af2_s2_soft_s", time.monotonic() - t_s2_mono)
                vprint(f"[AF2] Softmax stage in {time.time()-t_soft:.2f}s")
                softmax_plddt = get_best_plddt(af_model, length)
            else:
                softmax_plddt = logit_plddt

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
                    onehot_plddt = get_best_plddt(af_model, length)
                else:
                    onehot_plddt = softmax_plddt

                s3_passed = bool(onehot_plddt > 0.65)
                if (not s3_passed) and natural_exit_gate is None:
                    natural_exit_gate = "S3_125"

                if s3_passed or bypass_gates:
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

                else:
                    early_stage_failed = True
                    update_failures(failure_csv, 'Trajectory_one-hot_pLDDT')
                    print("One-hot trajectory pLDDT too low to continue: "+str(onehot_plddt))

            else:
                early_stage_failed = True
                update_failures(failure_csv, 'Trajectory_softmax_pLDDT')
                print("Softmax trajectory pLDDT too low to continue: "+str(softmax_plddt))

        else:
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
    if advanced_settings.get("save_design_trajectory_plots", True):
        plot_trajectory(af_model, design_name, design_paths)

    ### save the hallucination trajectory animation
    if advanced_settings.get("save_design_animations", True):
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

    if telemetry is not None:
        telemetry.add_sub("traj_post_io_s", time.monotonic() - t_post_mono)
        telemetry.exit_gate = exit_gate
        telemetry.natural_exit_gate = natural_exit_gate or "FULL"

    return af_model

# run prediction for binder with masked template target
def predict_binder_complex(prediction_model, binder_sequence, mpnn_design_name, target_pdb, chain, length, trajectory_pdb, prediction_models, advanced_settings, filters, design_paths, failure_csv, seed=None, use_pyrosetta=True, backend=None, telemetry=None):
    prediction_stats = {}

    # clean sequence
    binder_sequence = re.sub("[^A-Z]", "", binder_sequence.upper())

    # reset filtering conditionals
    pass_af2_filters = True
    filter_failures = {}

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
            prediction_model.save_pdb(complex_pdb)
            prediction_metrics = copy_dict(prediction_model.aux["log"]) # contains plddt, ptm, i_ptm, pae, i_pae

            # Calculate ipSAE from full PAE matrix
            t_ipsae = time.monotonic()
            try:
                pae_matrix = np.array(prediction_model.aux["pae"])
                target_len = prediction_model._target_len
                binder_len = prediction_model._binder_len
                ipsae_result = calculate_ipsae(pae_matrix, target_len, binder_len)
                ipsae_score = ipsae_result['ipSAE']
            except Exception:
                ipsae_score = None
            if telemetry is not None:
                telemetry.add_sub("ipsae_val_s", time.monotonic() - t_ipsae)

            # extract the statistics for the model
            stats = {
                'pLDDT': round(prediction_metrics['plddt'], 2), 
                'pTM': round(prediction_metrics['ptm'], 2), 
                'i_pTM': round(prediction_metrics['i_ptm'], 2), 
                'pAE': round(prediction_metrics['pae'], 2), 
                'i_pAE': round(prediction_metrics['i_pae'], 2),
                'ipSAE': ipsae_score
            }
            prediction_stats[model_num+1] = stats

            # List of filter conditions and corresponding rounded stats keys (aligned with check_filters)
            filter_conditions = [
                (f"{model_num+1}_pLDDT", 'pLDDT', True),
                (f"{model_num+1}_pTM", 'pTM', True),
                (f"{model_num+1}_i_pTM", 'i_pTM', True),
                (f"{model_num+1}_pAE", 'pAE', False),
                (f"{model_num+1}_i_pAE", 'i_pAE', False),
            ]

            # perform initial AF2 values filtering to determine whether to skip relaxation and interface scoring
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

            if idx_m == 0 and pass_af2_filters and telemetry is not None:
                telemetry.counts["n_mpnn_m1_passed"] = telemetry.counts.get("n_mpnn_m1_passed", 0) + 1

            if not pass_af2_filters:
                break

    # Update the CSV file with the failure counts
    if filter_failures:
        update_failures(failure_csv, filter_failures)

    # AF2 filters passed, continuing with relaxation
    if pass_af2_filters:
        if telemetry is not None:
            telemetry.counts["n_mpnn_af2_passed"] = telemetry.counts.get("n_mpnn_af2_passed", 0) + 1
        relax_pairs = [
            (
                os.path.join(design_paths["MPNN"], f"{mpnn_design_name}_model{model_num+1}.pdb"),
                os.path.join(design_paths["MPNN/Relaxed"], f"{mpnn_design_name}_model{model_num+1}.pdb"),
            )
            for model_num in prediction_models
        ]
        t_rel = time.monotonic()
        pr_relax_batch(relax_pairs, use_pyrosetta=use_pyrosetta, backend=backend)
        if telemetry is not None:
            telemetry.add_sub("mpnn_relax_s", time.monotonic() - t_rel)
    else:
        for model_num in prediction_models:
            complex_pdb = os.path.join(design_paths["MPNN"], f"{mpnn_design_name}_model{model_num+1}.pdb")
            if os.path.exists(complex_pdb):
                os.remove(complex_pdb)

    return prediction_stats, pass_af2_filters, filter_failures

# run prediction for binder alone
def predict_binder_alone(prediction_model, binder_sequence, mpnn_design_name, length, trajectory_pdb, binder_chain, prediction_models, advanced_settings, design_paths, seed=None, use_pyrosetta=True, backend=None, telemetry=None):
    binder_stats = {}

    # prepare sequence for prediction
    binder_sequence = re.sub("[^A-Z]", "", binder_sequence.upper())
    prediction_model.set_seq(binder_sequence)

    # Removed cyclize_peptide offset in v1.5.2

    # predict each model separately
    for model_num in prediction_models:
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

    return binder_stats

# run MPNN to generate sequences for binders
def mpnn_gen_sequence(trajectory_pdb, binder_chain, trajectory_interface_residues, advanced_settings, *, clear_gpu_memory=True):
    if clear_gpu_memory:
        _MPNN_MODEL_CACHE.clear()
        clear_mem()
        mpnn_model = mk_mpnn_model(backbone_noise=advanced_settings["backbone_noise"], model_name=advanced_settings["model_path"], weights=advanced_settings["mpnn_weights"])
    else:
        cache_key = (
            float(advanced_settings["backbone_noise"]),
            str(advanced_settings["model_path"]),
            str(advanced_settings["mpnn_weights"]),
            jax.default_backend(),
        )
        mpnn_model = _MPNN_MODEL_CACHE.get(cache_key)
        if mpnn_model is None:
            mpnn_model = mk_mpnn_model(backbone_noise=advanced_settings["backbone_noise"], model_name=advanced_settings["model_path"], weights=advanced_settings["mpnn_weights"])
            _MPNN_MODEL_CACHE[cache_key] = mpnn_model
        else:
            mpnn_model.set_seed(None)

    # check whether keep the interface generated by the trajectory or whether to redesign with MPNN
    design_chains = 'A,' + binder_chain

    if advanced_settings["mpnn_fix_interface"]:
        fixed_positions = 'A,' + trajectory_interface_residues
        fixed_positions = fixed_positions.rstrip(",")
        print("Fixing interface residues: "+trajectory_interface_residues)
    else:
        fixed_positions = 'A'

    # prepare inputs for MPNN
    mpnn_model.prep_inputs(pdb_filename=trajectory_pdb, chain=design_chains, fix_pos=fixed_positions, rm_aa=advanced_settings["omit_AAs"])

    # sample MPNN sequences in parallel
    mpnn_sequences = mpnn_model.sample(temperature=advanced_settings["sampling_temp"], num=1, batch=advanced_settings["num_seqs"]) 

    return mpnn_sequences

# Get pLDDT of best model
def get_best_plddt(af_model, length):
    return round(np.mean(af_model._tmp["best"]["aux"]["plddt"][-length:]),2)

# Define radius of gyration loss for colabdesign
def add_rg_loss(self, weight=0.1):
    '''add radius of gyration loss'''
    def loss_fn(inputs, outputs):
        xyz = outputs["structure_module"]
        ca = xyz["final_atom_positions"][:,residue_constants.atom_order["CA"]]
        ca = ca[-self._binder_len:]
        rg = jnp.sqrt(jnp.square(ca - ca.mean(0)).sum(-1).mean() + 1e-8)
        rg_th = 2.38 * ca.shape[0] ** 0.365

        rg = jax.nn.elu(rg - rg_th)
        return {"rg":rg}

    self._callbacks["model"]["loss"].append(loss_fn)
    self.opt["weights"]["rg"] = weight

# Define interface pTM loss for colabdesign
def add_i_ptm_loss(self, weight=0.1):
    def loss_iptm(inputs, outputs):
        p = 1 - get_ptm(inputs, outputs, interface=True)
        i_ptm = mask_loss(p)
        return {"i_ptm": i_ptm}
    
    self._callbacks["model"]["loss"].append(loss_iptm)
    self.opt["weights"]["i_ptm"] = weight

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
    self._callbacks["model"]["loss"].append(binder_helicity)
    self.opt["weights"]["helix"] = weight

# add N- and C-terminus distance loss
def add_termini_distance_loss(self, weight=0.1, threshold_distance=7.0):
    '''Add loss penalizing the distance between N and C termini'''
    def loss_fn(inputs, outputs):
        xyz = outputs["structure_module"]
        ca = xyz["final_atom_positions"][:, residue_constants.atom_order["CA"]]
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
    self._callbacks["model"]["loss"].append(loss_fn)
    self.opt["weights"]["NC"] = weight

# plot design trajectory losses
def plot_trajectory(af_model, design_name, design_paths):
    metrics_to_plot = ['loss', 'plddt', 'ptm', 'i_ptm', 'con', 'i_con', 'pae', 'i_pae', 'rg', 'mpnn']
    colors = ['b', 'g', 'r', 'c', 'm', 'y', 'k']

    for index, metric in enumerate(metrics_to_plot):
        if metric in af_model.aux["log"]:
            # Create a new figure for each metric
            plt.figure()

            loss = af_model.get_loss(metric)
            # Create an x axis for iterations
            iterations = range(1, len(loss) + 1)

            plt.plot(iterations, loss, label=f'{metric}', color=colors[index % len(colors)])

            # Add labels and a legend
            plt.xlabel('Iterations')
            plt.ylabel(metric)
            plt.title(design_name)
            plt.legend()
            plt.grid(True)

            # Save the plot
            plt.savefig(os.path.join(design_paths["Trajectory/Plots"], design_name+"_"+metric+".png"), dpi=150)
            
            # Close the figure
            plt.close()
