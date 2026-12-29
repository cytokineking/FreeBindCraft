# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Lane A2 design-loop hooks and host-sync / GPU-pipeline optimizations.

Zero heavy top-level imports. All ColabDesign/JAX helpers and shared mutable
caches (such as ``_SHARED_OPT_CACHE``) are resolved dynamically via ``cdu_mod``
so ``patch.object(colabdesign_utils, ...)`` remains 100% effective.
"""
from __future__ import annotations

from collections.abc import KeysView
import copy
import os
import sys
import warnings
import weakref

HEAVY_UNREAD_AUX_KEYS = frozenset({"prev", "cmap", "i_cmap"})
_LAZY_AUX_PYTREE_REGISTERED = False
_FALSE_ENV_VALUES = frozenset({"0", "false", "f", "no", "n", "off"})
_SG_PIPE_HANDLED = object()


class _PendingTrialToken:
    """Internal token representing an in-flight Stage 4 semigreedy GPU trial."""

    __slots__ = ("raw_aux", "model_nums", "opt_snapshot", "mut_seq")

    def __init__(self, raw_aux, model_nums, opt_snapshot, mut_seq):
        self.raw_aux = raw_aux
        self.model_nums = model_nums
        self.opt_snapshot = opt_snapshot
        self.mut_seq = mut_seq


def _is_better_argmin_loss(cand_loss: float, best_loss: float | None) -> bool:
    """Exact streaming equivalent of ``int(np.argmin(losses))`` across finite, ±inf, and NaN."""
    if best_loss is None:
        return True
    if best_loss != best_loss:
        return False
    if cand_loss != cand_loss:
        return True
    return cand_loss < best_loss


def _consume_sg_trial_token(sg_pipe: dict, tok: _PendingTrialToken) -> None:
    """Drain one scalar ``loss`` for a completed semigreedy trial with exact ``np.argmin`` parity."""
    cand_loss = float(tok.raw_aux["loss"])
    if _is_better_argmin_loss(cand_loss, sg_pipe["best_loss"]):
        prev_best = sg_pipe["best_token"]
        if prev_best is not None:
            prev_best.raw_aux.clear()
        sg_pipe["best_loss"] = cand_loss
        sg_pipe["best_token"] = tok
    else:
        tok.raw_aux.clear()

_TRAJ_PLOT_METRICS = (
    "loss", "plddt", "ptm", "i_ptm", "con", "i_con", "pae", "i_pae", "rg", "mpnn",
)
_TRAJ_PLOT_COLORS = ("b", "g", "r", "c", "m", "y", "k")

_SUPPORTED_OPTAX_OPTIMIZERS = frozenset({
    "adabelief", "adafactor", "adagrad", "adam", "adamw",
    "fromage", "lamb", "lars", "noisy_sgd", "dpsgd",
    "radam", "rmsprop", "sgd", "sm3", "yogi",
})


def _resolve_cdu(cdu_mod):
    if cdu_mod is not None:
        return cdu_mod
    from . import colabdesign_utils
    return colabdesign_utils


def _async_step_pipeline_enabled() -> bool:
    raw = os.environ.get("FREEBINDCRAFT_ASYNC_STEP_PIPELINE", "1")
    return raw.strip().lower() not in _FALSE_ENV_VALUES


def finite_grad_guard_enabled() -> bool:
    """Return True when device-side finite-gradient guarding is enabled (default ON)."""
    raw = os.environ.get("FREEBINDCRAFT_FINITE_GRAD_GUARD", "1")
    return raw.strip().lower() not in _FALSE_ENV_VALUES


def _tree_all_isfinite(tree, jax_mod, jnp_mod):
    """Return scalar ``jnp.bool_`` True iff every inexact leaf in ``tree`` is finite."""
    checks = [
        jnp_mod.all(jnp_mod.isfinite(leaf))
        for leaf in jax_mod.tree_util.tree_leaves(tree)
        if hasattr(leaf, "dtype") and jnp_mod.issubdtype(leaf.dtype, jnp_mod.inexact)
    ]
    if not checks:
        return jnp_mod.asarray(True, dtype=jnp_mod.bool_)
    return jnp_mod.all(jnp_mod.stack(checks))


def _select_tree_if_valid(step_valid, new_tree, old_tree, jax_mod, jnp_mod):
    """Freeze ``(new_tree, old_tree)`` on device via ``jnp.where(step_valid, new, old)``."""
    return jax_mod.tree_util.tree_map(
        lambda n, o: jnp_mod.where(step_valid, n, o) if hasattr(n, "dtype") else n,
        new_tree,
        old_tree,
    )


def _zero_tree_if_invalid(step_valid, tree, jax_mod, jnp_mod):
    """Zero inexact leaves on device when ``step_valid`` is False."""
    return jax_mod.tree_util.tree_map(
        lambda x: jnp_mod.where(step_valid, x, jnp_mod.zeros_like(x))
        if (hasattr(x, "dtype") and jnp_mod.issubdtype(x.dtype, jnp_mod.inexact))
        else x,
        tree,
    )


def flush_trajectory_media(design_name: str | None = None, *, timeout: float | None = None) -> None:
    """No-op compatibility barrier seam (plots/animations are synchronous opt-in only)."""
    return None


def render_trajectory_plots_oo(af_model, design_name: str, design_paths: dict) -> None:
    """Render opt-in trajectory metric PNGs synchronously using OO ``Figure`` / ``FigureCanvasAgg``."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    aux_log = (getattr(af_model, "aux", None) or {}).get("log", {})
    plots_dir = os.fspath(design_paths["Trajectory/Plots"])
    os.makedirs(plots_dir, exist_ok=True)

    for index, metric in enumerate(_TRAJ_PLOT_METRICS):
        if metric not in aux_log:
            continue
        loss = af_model.get_loss(metric)
        iterations = range(1, len(loss) + 1)
        output_path = os.path.join(plots_dir, f"{design_name}_{metric}.png")
        tmp_path = os.path.join(plots_dir, f".{design_name}_{metric}.{os.getpid()}.tmp.png")

        fig = Figure()
        FigureCanvasAgg(fig)
        try:
            ax = fig.add_subplot(111)
            ax.plot(iterations, loss, label=f"{metric}", color=_TRAJ_PLOT_COLORS[index % len(_TRAJ_PLOT_COLORS)])
            ax.set_xlabel("Iterations")
            ax.set_ylabel(metric)
            ax.set_title(design_name)
            ax.legend()
            ax.grid(True)
            fig.savefig(tmp_path, dpi=150, format="png")
            os.replace(tmp_path, output_path)
        finally:
            fig.clear()
            if os.path.exists(tmp_path):
                try:
                    os.remove(tmp_path)
                except OSError:
                    pass


class _LazyThunk:
    """Internal sentinel distinguishing a lazy factory thunk from ordinary callables."""

    __slots__ = ("fn",)

    def __init__(self, fn):
        self.fn = fn


class _SingleDeferredValue:
    """Marks a single-tree deferred device value inside a multi-model ``_LazyHostAuxDict``."""

    __slots__ = ("val",)

    def __init__(self, val):
        self.val = val


class _LazyKeysView(KeysView):
    """Dict-like keys view over ``_LazyHostAuxDict`` that never triggers D2H materialization."""

    def __contains__(self, key):
        return key in self._mapping

    def __iter__(self):
        return iter(self._mapping)

    def __len__(self):
        return len(self._mapping)


def _materialize_tree(val, *, expand_dims: bool, np_mod):
    """Materialize a device/host leaf or nested container into fresh writable host NumPy arrays."""
    if isinstance(val, _LazyHostAuxDict):
        val = val._materialize_to_plain_dict()
    if isinstance(val, dict):
        return {
            k: _materialize_tree(v, expand_dims=expand_dims, np_mod=np_mod)
            for k, v in val.items()
        }
    if isinstance(val, list):
        return [_materialize_tree(v, expand_dims=expand_dims, np_mod=np_mod) for v in val]
    if isinstance(val, tuple):
        return tuple(_materialize_tree(v, expand_dims=expand_dims, np_mod=np_mod) for v in val)
    if val is None or isinstance(val, str):
        return val
    arr = np_mod.asarray(val)
    if expand_dims:
        return np_mod.expand_dims(arr, axis=0).copy()
    if arr.dtype == np_mod.bool_:
        return arr.astype(np_mod.float64, copy=True)
    return np_mod.array(arr, copy=True)


def _materialize_raw_host_tree(val, np_mod, host_cache: dict | None = None):
    """Materialize a device/host tree to fresh writable host copies preserving exact dtypes (incl. bool)."""
    if isinstance(val, _LazyHostAuxDict):
        val = val._materialize_to_plain_dict()
    if isinstance(val, dict):
        return {k: _materialize_raw_host_tree(v, np_mod, host_cache) for k, v in val.items()}
    if isinstance(val, list):
        return [_materialize_raw_host_tree(v, np_mod, host_cache) for v in val]
    if isinstance(val, tuple):
        return tuple(_materialize_raw_host_tree(v, np_mod, host_cache) for v in val)
    if val is None or isinstance(val, str):
        return val
    if host_cache is not None:
        key_id = id(val)
        cached = host_cache.get(key_id)
        if cached is not None and cached[0] is val:
            return np_mod.array(cached[1], copy=True)
        arr = np_mod.array(np_mod.asarray(val), copy=True)
        host_cache[key_id] = (val, arr)
        return np_mod.array(arr, copy=True)
    arr = np_mod.asarray(val)
    return np_mod.array(arr, copy=True)


def _materialize_multi_tree(vals, *, mode: str, np_mod, first_only: bool = False):
    """Stack or average a list of per-model device trees into fresh writable host NumPy arrays."""
    first = vals[0]
    if isinstance(first, dict):
        return {
            k: _materialize_multi_tree(
                [v[k] for v in vals], mode=mode, np_mod=np_mod, first_only=first_only
            )
            for k in first.keys()
        }
    if isinstance(first, list):
        return [
            _materialize_multi_tree(
                [v[i] for v in vals], mode=mode, np_mod=np_mod, first_only=first_only
            )
            for i in range(len(first))
        ]
    if isinstance(first, tuple):
        return tuple(
            _materialize_multi_tree(
                [v[i] for v in vals], mode=mode, np_mod=np_mod, first_only=first_only
            )
            for i in range(len(first))
        )
    if first is None or isinstance(first, str):
        return first
    if mode == "avg" and first_only:
        arr0 = np_mod.asarray(first)
        return np_mod.array(arr0, copy=True)
    stacked = np_mod.stack([np_mod.asarray(v) for v in vals])
    if mode == "stack":
        return stacked if stacked.flags.writeable else stacked.copy()
    if np_mod.issubdtype(stacked.dtype, np_mod.integer):
        return stacked[0].copy()
    avg = stacked.mean(0)
    return avg if (isinstance(avg, np_mod.ndarray) and avg.flags.writeable) else np_mod.array(avg, copy=True)


def _copy_host_tree(val, np_mod):
    """Deep-copy an already-host nested container of NumPy arrays with zero shared memory."""
    if isinstance(val, _LazyHostAuxDict):
        val = val._materialize_to_plain_dict()
    if isinstance(val, dict):
        return {k: _copy_host_tree(v, np_mod) for k, v in val.items()}
    if isinstance(val, list):
        return [_copy_host_tree(v, np_mod) for v in val]
    if isinstance(val, tuple):
        return tuple(_copy_host_tree(v, np_mod) for v in val)
    if isinstance(val, np_mod.ndarray):
        return np_mod.array(val, copy=True)
    return copy.deepcopy(val)


def _clone_deferred_for_best(val, np_mod):
    """Preserve immutable device arrays lazily while copying any mutable host NumPy leaves."""
    if isinstance(val, dict):
        return {k: _clone_deferred_for_best(v, np_mod) for k, v in val.items()}
    if isinstance(val, list):
        return [_clone_deferred_for_best(v, np_mod) for v in val]
    if isinstance(val, tuple):
        return tuple(_clone_deferred_for_best(v, np_mod) for v in val)
    if isinstance(val, np_mod.ndarray):
        return np_mod.array(val, copy=True)
    return val


def _batch_fetch_log_scalars(raw_aux: dict, jax_mod, np_mod, *, step_valid=None) -> dict:
    """Fetch scalar log leaves (``losses``, ``loss``, ``i_ptm``, ``ptm``) and optional ``step_valid`` in ONE ``jax.device_get``."""
    jax_arr_type = jax_mod.Array
    bundle: dict = {}
    raw_losses = raw_aux.get("losses")
    if isinstance(raw_losses, dict):
        jax_losses = {k: v for k, v in raw_losses.items() if isinstance(v, jax_arr_type)}
        if jax_losses:
            bundle["losses"] = jax_losses
    for k in ("loss", "i_ptm", "ptm"):
        v = raw_aux.get(k)
        if isinstance(v, jax_arr_type):
            bundle[k] = v
    step_valid_on_device = step_valid is not None and isinstance(step_valid, jax_arr_type)
    if step_valid_on_device:
        bundle["_fbc_step_valid"] = step_valid
    if not bundle:
        if step_valid is not None:
            return {"_fbc_step_valid": bool(step_valid)}
        return {}
    fetched = jax_mod.device_get(bundle)
    out: dict = {}
    if "losses" in fetched:
        out["losses"] = {
            k: (
                v.astype(np_mod.float64, copy=True)
                if getattr(v, "dtype", None) == np_mod.bool_
                else np_mod.array(v, copy=True)
            )
            for k, v in fetched["losses"].items()
        }
    for k in ("loss", "i_ptm", "ptm"):
        if k in fetched:
            v = fetched[k]
            out[k] = (
                v.astype(np_mod.float64, copy=True)
                if getattr(v, "dtype", None) == np_mod.bool_
                else np_mod.array(v, copy=True)
            )
    if step_valid_on_device:
        out["_fbc_step_valid"] = bool(fetched["_fbc_step_valid"])
    elif step_valid is not None:
        out["_fbc_step_valid"] = bool(step_valid)
    return out


class _LazyHostAuxDict(dict):
    """Genuine ``dict`` subclass that defers D2H transfers until a key is actually read.

    Guarantees:
    - ``isinstance(aux, dict)`` is always ``True`` (required by ColabDesign & suite contracts).
    - Every materialized array leaf is a fresh, writable, non-aliased host ``np.ndarray``.
    - Deferred keys live in ``_deferred`` (never sentinel objects in C dict storage).
    - Unread heavy keys (``prev``, ``cmap``, ``i_cmap``) stay strictly on-device until
      explicitly read (or released when superseded by the next step), avoiding 80-512 MiB/step
      PCIe D2H transfers and host ``memcpy`` overhead.
    """

    def __init__(
        self,
        *,
        np_mod,
        expand_dims: bool = False,
        multi_mode: str | None = None,
        shared_raw: dict | None = None,
        shared_multi_raw: list[dict] | None = None,
    ):
        super().__init__()
        self._np_mod = np_mod
        self._expand_dims = bool(expand_dims)
        self._multi_mode = multi_mode
        self._deferred: dict = {}
        self._key_order: list = []
        self._heavy_materialized: set[str] = set()
        self._shared_raw = shared_raw
        self._shared_multi_raw = shared_multi_raw
        self._fbc_returned_externally = False

    @classmethod
    def from_device_tree(cls, raw_dict: dict, *, expand_dims: bool, np_mod) -> "_LazyHostAuxDict":
        obj = cls(np_mod=np_mod, expand_dims=expand_dims, shared_raw=raw_dict)
        for k, v in raw_dict.items():
            obj._deferred[k] = v
            obj._key_order.append(k)
        return obj

    @classmethod
    def from_multi_device_trees(
        cls, raw_dicts: list[dict], *, mode: str, np_mod
    ) -> "_LazyHostAuxDict":
        obj = cls(np_mod=np_mod, expand_dims=False, multi_mode=mode, shared_multi_raw=raw_dicts)
        for k in raw_dicts[0].keys():
            obj._deferred[k] = [d[k] for d in raw_dicts]
            obj._key_order.append(k)
        return obj

    def _set_deferred_value(self, key, raw_val) -> None:
        is_new = key not in self
        if dict.__contains__(self, key):
            dict.__delitem__(self, key)
        if (
            self._multi_mode is not None
            and not isinstance(raw_val, (_LazyThunk, _SingleDeferredValue))
        ):
            raw_val = _SingleDeferredValue(raw_val)
        self._deferred[key] = raw_val
        if is_new:
            self._key_order.append(key)

    def _set_lazy_thunk(self, key, fn) -> None:
        self._set_deferred_value(key, _LazyThunk(fn))

    def _peek_device_value(self, key):
        if key not in self._deferred:
            return None
        raw = self._deferred[key]
        if isinstance(raw, _LazyThunk):
            return None
        if isinstance(raw, _SingleDeferredValue):
            return raw.val
        if self._multi_mode is not None:
            return None
        return raw

    def _has_deferred(self, key) -> bool:
        return key in self._deferred

    def _release_heavy_device_refs(self) -> None:
        """Drop unmaterialized heavy device refs (``prev``, ``cmap``, ``i_cmap``) to free VRAM."""
        removed_any = False
        for k in HEAVY_UNREAD_AUX_KEYS:
            if k in self._deferred:
                del self._deferred[k]
                removed_any = True
        if removed_any:
            self._key_order = [
                k for k in self._key_order
                if dict.__contains__(self, k) or k in self._deferred
            ]
        if self._shared_raw is not None:
            for k in HEAVY_UNREAD_AUX_KEYS:
                self._shared_raw.pop(k, None)
        if self._shared_multi_raw is not None:
            for raw_d in self._shared_multi_raw:
                for k in HEAVY_UNREAD_AUX_KEYS:
                    raw_d.pop(k, None)
        if dict.__contains__(self, "all"):
            all_val = dict.__getitem__(self, "all")
            if isinstance(all_val, _LazyHostAuxDict):
                all_val._release_heavy_device_refs()

    def _materialize_heavy_keys(self) -> None:
        """Move any deferred heavy keys off GPU to host RAM so VRAM stays bounded when keeping them."""
        if self._shared_raw is not None:
            for k in HEAVY_UNREAD_AUX_KEYS:
                if k in self._shared_raw:
                    self._shared_raw[k] = _materialize_raw_host_tree(self._shared_raw[k], self._np_mod)
        if self._shared_multi_raw is not None:
            for raw_d in self._shared_multi_raw:
                for k in HEAVY_UNREAD_AUX_KEYS:
                    if k in raw_d:
                        raw_d[k] = _materialize_raw_host_tree(raw_d[k], self._np_mod)
        for k in HEAVY_UNREAD_AUX_KEYS:
            if k in self._deferred:
                _ = self[k]
        if dict.__contains__(self, "all"):
            all_val = dict.__getitem__(self, "all")
            if isinstance(all_val, _LazyHostAuxDict):
                all_val._materialize_heavy_keys()

    def __missing__(self, key):
        if key not in self._deferred:
            raise KeyError(key)
        raw = self._deferred.pop(key)
        if isinstance(raw, _LazyThunk):
            val = raw.fn()
        elif isinstance(raw, _SingleDeferredValue):
            val = _materialize_tree(raw.val, expand_dims=self._expand_dims, np_mod=self._np_mod)
        elif self._multi_mode is not None:
            val = _materialize_multi_tree(
                raw,
                mode=self._multi_mode,
                np_mod=self._np_mod,
                first_only=(self._multi_mode == "avg" and key == "atom_positions"),
            )
        else:
            val = _materialize_tree(raw, expand_dims=self._expand_dims, np_mod=self._np_mod)
        if key in HEAVY_UNREAD_AUX_KEYS:
            self._heavy_materialized.add(key)
        dict.__setitem__(self, key, val)
        return val

    def __contains__(self, key) -> bool:
        return dict.__contains__(self, key) or (key in self._deferred)

    def __len__(self) -> int:
        return dict.__len__(self) + len(self._deferred)

    def __bool__(self) -> bool:
        return bool(dict.__len__(self) or self._deferred)

    def __iter__(self):
        for k in list(self._key_order):
            if dict.__contains__(self, k) or k in self._deferred:
                yield k

    def keys(self):
        return _LazyKeysView(self)

    def get(self, key, default=None):
        if key in self:
            return self[key]
        return default

    def __setitem__(self, key, value) -> None:
        is_new = key not in self
        self._deferred.pop(key, None)
        if key == "grad" and hasattr(self, "_fbc_padded_grad"):
            self._fbc_padded_grad = None
        dict.__setitem__(self, key, value)
        if is_new:
            self._key_order.append(key)

    def __delitem__(self, key) -> None:
        removed = False
        if key in self._deferred:
            del self._deferred[key]
            removed = True
        if dict.__contains__(self, key):
            dict.__delitem__(self, key)
            removed = True
        if not removed:
            raise KeyError(key)
        self._key_order = [k for k in self._key_order if k != key]

    def pop(self, key, *args):
        if len(args) > 1:
            raise TypeError(f"pop expected at most 2 arguments, got {1 + len(args)}")
        if key in self:
            val = self[key]
            del self[key]
            return val
        if args:
            return args[0]
        raise KeyError(key)

    def setdefault(self, key, default=None):
        if key in self:
            return self[key]
        self[key] = default
        return default

    def update(self, *args, **kwargs) -> None:
        if len(args) > 1:
            raise TypeError(f"update expected at most 1 arguments, got {len(args)}")
        if args:
            other = args[0]
            if hasattr(other, "keys"):
                for k in other.keys():
                    self[k] = other[k]
            else:
                for k, v in other:
                    self[k] = v
        for k, v in kwargs.items():
            self[k] = v

    def clear(self) -> None:
        self._deferred.clear()
        self._key_order.clear()
        self._heavy_materialized.clear()
        self._shared_raw = None
        self._shared_multi_raw = None
        dict.clear(self)

    def _materialize_all(self) -> None:
        if self._deferred:
            for k in list(self._key_order):
                if k in self._deferred:
                    _ = self[k]

    def values(self):
        self._materialize_all()
        return dict.values(self)

    def items(self):
        self._materialize_all()
        return dict.items(self)

    def _materialize_to_plain_dict(self) -> dict:
        self._materialize_all()
        out = {}
        for k in self._key_order:
            if dict.__contains__(self, k):
                v = dict.__getitem__(self, k)
                if isinstance(v, _LazyHostAuxDict):
                    out[k] = v._materialize_to_plain_dict()
                else:
                    out[k] = v
        return out

    def copy(self) -> dict:
        return self._materialize_to_plain_dict()

    def __eq__(self, other):
        if not isinstance(other, dict):
            return NotImplemented
        if isinstance(other, _LazyHostAuxDict):
            other._materialize_all()
        self._materialize_all()
        return dict.__eq__(self, other)

    def __ne__(self, other):
        eq = self.__eq__(other)
        return NotImplemented if eq is NotImplemented else not eq

    def __reduce__(self):
        return (dict, (self._materialize_to_plain_dict(),))

    def __reduce_ex__(self, protocol):
        return (dict, (self._materialize_to_plain_dict(),))

    def __deepcopy__(self, memo):
        return copy.deepcopy(self._materialize_to_plain_dict(), memo)

    def __repr__(self) -> str:
        if not self._deferred:
            return dict.__repr__(self)
        parts = []
        for k in self._key_order:
            if dict.__contains__(self, k):
                parts.append(f"{k!r}: {dict.__getitem__(self, k)!r}")
            elif k in self._deferred:
                parts.append(f"{k!r}: <lazy>")
        return "{" + ", ".join(parts) + "}"


def _ensure_lazy_aux_pytree_registered(jax_mod) -> None:
    global _LAZY_AUX_PYTREE_REGISTERED
    if _LAZY_AUX_PYTREE_REGISTERED:
        return

    def _flatten_with_keys(obj: _LazyHostAuxDict):
        keys = sorted(obj.keys())
        children = [(jax_mod.tree_util.DictKey(k), obj[k]) for k in keys]
        return children, keys

    def _flatten(obj: _LazyHostAuxDict):
        keys = sorted(obj.keys())
        children = [obj[k] for k in keys]
        return children, keys

    def _unflatten(keys, children):
        return dict(zip(keys, children))

    jax_mod.tree_util.register_pytree_with_keys(
        _LazyHostAuxDict,
        _flatten_with_keys,
        _unflatten,
        flatten_func=_flatten,
    )
    _LAZY_AUX_PYTREE_REGISTERED = True


def _should_keep_heavy_aux(model) -> bool:
    if bool(getattr(model, "_fbc_keep_heavy_aux", False)):
        return True
    args = getattr(model, "_args", None)
    if isinstance(args, dict) and args.get("debug", False):
        return True
    return False


def _clone_lazy_aux_view(
    src: _LazyHostAuxDict,
    *,
    keep_heavy: bool,
    np_mod,
    skip_all: bool = True,
    heavy_host_cache: dict | None = None,
) -> _LazyHostAuxDict:
    """Clone one ``_LazyHostAuxDict`` view (top-level or ``all``) without aliasing or eager D2H."""
    out = _LazyHostAuxDict(
        np_mod=np_mod,
        expand_dims=src._expand_dims,
        multi_mode=src._multi_mode,
    )
    for k in list(src._key_order):
        if skip_all and k == "all":
            continue
        if k == "log":
            out["log"] = copy.deepcopy(src["log"])
            continue
        if (
            k in HEAVY_UNREAD_AUX_KEYS
            and not keep_heavy
            and k in src._deferred
            and k not in src._heavy_materialized
        ):
            continue
        if k in src._deferred:
            raw = src._deferred[k]
            if isinstance(raw, _LazyThunk):
                continue
            if isinstance(raw, _SingleDeferredValue):
                if k in HEAVY_UNREAD_AUX_KEYS:
                    raw_host = _materialize_raw_host_tree(raw.val, np_mod, heavy_host_cache)
                    out[k] = _materialize_tree(raw_host, expand_dims=src._expand_dims, np_mod=np_mod)
                else:
                    out._set_deferred_value(
                        k, _SingleDeferredValue(_clone_deferred_for_best(raw.val, np_mod))
                    )
            elif src._multi_mode is not None:
                if k in HEAVY_UNREAD_AUX_KEYS:
                    raw_hosts = [
                        _materialize_raw_host_tree(item, np_mod, heavy_host_cache) for item in raw
                    ]
                    out[k] = _materialize_multi_tree(
                        raw_hosts,
                        mode=src._multi_mode,
                        np_mod=np_mod,
                        first_only=(src._multi_mode == "avg" and k == "atom_positions"),
                    )
                else:
                    out._deferred[k] = [_clone_deferred_for_best(item, np_mod) for item in raw]
                    out._key_order.append(k)
            else:
                if k in HEAVY_UNREAD_AUX_KEYS:
                    raw_host = _materialize_raw_host_tree(raw, np_mod, heavy_host_cache)
                    out[k] = _materialize_tree(raw_host, expand_dims=src._expand_dims, np_mod=np_mod)
                else:
                    out._set_deferred_value(k, _clone_deferred_for_best(raw, np_mod))
        elif dict.__contains__(src, k):
            out[k] = _copy_host_tree(dict.__getitem__(src, k), np_mod)
    return out


def _snapshot_best_aux(model, aux, np_mod):
    """Create a lazy, writable, non-aliasing snapshot for ``_tmp['best']['aux']``.

    Snapshots top-level and ``all`` views independently so callback edits to ``aux['all']``
    (including callback-added ``aux['all']['all']``), raw per-model gradients vs updated
    aggregate gradients, and exact dtypes (e.g. ``bool_`` in ``all`` vs promoted ``float64``
    in top-level ``aux``) are preserved verbatim while unread heavy keys (``prev``, ``cmap``,
    ``i_cmap``) are skipped unless retained (and converted at most once per underlying device
    leaf across top-level + nested ``all``, both single- and multi-model) and non-heavy
    immutable JAX arrays stay lazily device-backed across superseded best hits.
    """
    keep_heavy = _should_keep_heavy_aux(model)
    if not isinstance(aux, _LazyHostAuxDict):
        return _copy_host_tree(aux, np_mod)

    heavy_host_cache: dict | None = {} if keep_heavy else None
    best_aux = _clone_lazy_aux_view(
        aux,
        keep_heavy=keep_heavy,
        np_mod=np_mod,
        skip_all=True,
        heavy_host_cache=heavy_host_cache,
    )

    if dict.__contains__(aux, "all"):
        src_all = dict.__getitem__(aux, "all")
        if isinstance(src_all, _LazyHostAuxDict):
            best_aux["all"] = _clone_lazy_aux_view(
                src_all,
                keep_heavy=keep_heavy,
                np_mod=np_mod,
                skip_all=False,
                heavy_host_cache=heavy_host_cache,
            )
        else:
            best_aux["all"] = _copy_host_tree(src_all, np_mod)
    elif "all" in aux._deferred:
        if aux._multi_mode is None and aux._shared_raw is not None:
            all_raw_snap: dict = {}
            for k, v in aux._shared_raw.items():
                if k in HEAVY_UNREAD_AUX_KEYS and not keep_heavy:
                    continue
                if k in HEAVY_UNREAD_AUX_KEYS:
                    all_raw_snap[k] = _materialize_raw_host_tree(v, np_mod, heavy_host_cache)
                else:
                    all_raw_snap[k] = _clone_deferred_for_best(v, np_mod)
            best_aux._set_lazy_thunk(
                "all",
                lambda _src=all_raw_snap, _np=np_mod: _LazyHostAuxDict.from_device_tree(
                    _src, expand_dims=True, np_mod=_np
                ),
            )
        elif aux._multi_mode is not None and aux._shared_multi_raw is not None:
            all_multi_snap: list[dict] = []
            for raw_d in aux._shared_multi_raw:
                d_snap: dict = {}
                for k, v in raw_d.items():
                    if k in HEAVY_UNREAD_AUX_KEYS and not keep_heavy:
                        continue
                    if k in HEAVY_UNREAD_AUX_KEYS:
                        d_snap[k] = _materialize_raw_host_tree(v, np_mod, heavy_host_cache)
                    else:
                        d_snap[k] = _clone_deferred_for_best(v, np_mod)
                all_multi_snap.append(d_snap)
            best_aux._set_lazy_thunk(
                "all",
                lambda _src=all_multi_snap, _np=np_mod: _LazyHostAuxDict.from_multi_device_trees(
                    _src, mode="stack", np_mod=_np
                ),
            )
        else:
            src_all = aux["all"]
            if isinstance(src_all, _LazyHostAuxDict):
                best_aux["all"] = _clone_lazy_aux_view(
                    src_all,
                    keep_heavy=keep_heavy,
                    np_mod=np_mod,
                    skip_all=False,
                    heavy_host_cache=heavy_host_cache,
                )
            else:
                best_aux["all"] = _copy_host_tree(src_all, np_mod)

    return best_aux


def _extract_traj_frame_batched(aux, jax_mod, np_mod) -> dict:
    """Extract one ``_tmp['traj']`` frame with on-device CA slice and ONE batched ``jax.device_get``."""
    jax_arr_type = jax_mod.Array
    if isinstance(aux, _LazyHostAuxDict) and aux._multi_mode is None:
        raw_seq = aux._peek_device_value("seq")
        raw_pos = aux._peek_device_value("atom_positions")
        raw_plddt = aux._peek_device_value("plddt")
        raw_pae = aux._peek_device_value("pae")
        seq_pseudo = raw_seq.get("pseudo") if isinstance(raw_seq, dict) else None
        ca_pos = raw_pos[:, 1, :] if isinstance(raw_pos, jax_arr_type) else None
        if (
            isinstance(seq_pseudo, jax_arr_type)
            and isinstance(ca_pos, jax_arr_type)
            and isinstance(raw_plddt, jax_arr_type)
            and isinstance(raw_pae, jax_arr_type)
        ):
            host_seq, host_xyz, host_plddt, host_pae = jax_mod.device_get(
                (seq_pseudo, ca_pos, raw_plddt, raw_pae)
            )
            return {
                "seq": np_mod.array(host_seq, copy=True),
                "xyz": np_mod.array(host_xyz, copy=True),
                "plddt": np_mod.array(host_plddt, copy=True),
                "pae": np_mod.array(host_pae, copy=True),
            }
    return {
        "seq": np_mod.array(aux["seq"]["pseudo"], copy=True),
        "xyz": np_mod.array(aux["atom_positions"][:, 1, :], copy=True),
        "plddt": np_mod.array(aux["plddt"], copy=True),
        "pae": np_mod.array(aux["pae"], copy=True),
    }


def _norm_seq_grad_array(g, jnp_mod):
    """Exact JAX equivalent of ColabDesign ``design_model._norm_seq_grad``."""
    g = jnp_mod.asarray(g, dtype=jnp_mod.float32)
    eff_l = jnp_mod.sum(
        jnp_mod.sum(jnp_mod.square(g), axis=-1, keepdims=True) > 0,
        axis=-2,
        keepdims=True,
    ).astype(jnp_mod.float32)
    gn = jnp_mod.linalg.norm(g, axis=(-1, -2), keepdims=True)
    return g * jnp_mod.sqrt(eff_l) / (gn + jnp_mod.float32(1e-7))


def _masked_norm_seq_grad_array(g, binder_seq_mask, jnp_mod):
    """NaN-safe masked sequence gradient normalization restricted strictly to real binder slots."""
    valid = (jnp_mod.asarray(binder_seq_mask) > 0)[None, :, None]
    g = jnp_mod.where(valid, jnp_mod.asarray(g, dtype=jnp_mod.float32), jnp_mod.zeros_like(g, dtype=jnp_mod.float32))
    row_nz = jnp_mod.where(
        valid,
        jnp_mod.sum(jnp_mod.square(g), axis=-1, keepdims=True) > 0,
        False,
    )
    eff_l = jnp_mod.sum(row_nz, axis=-2, keepdims=True).astype(jnp_mod.float32)
    gn = jnp_mod.linalg.norm(g, axis=(-1, -2), keepdims=True)
    normed = g * jnp_mod.sqrt(eff_l) / (gn + jnp_mod.float32(1e-7))
    return jnp_mod.where(valid, normed, jnp_mod.zeros_like(normed))


def get_jitted_norm_seq_grad(cdu_mod=None):
    """Return cached device-JITted sequence gradient normalizer stored in ``cdu._SHARED_OPT_CACHE``."""
    cdu = _resolve_cdu(cdu_mod)
    jax_mod = cdu.jax
    jnp_mod = cdu.jnp
    opt_cache = cdu._SHARED_OPT_CACHE
    cache_key = ("_fbc_norm_seq_grad", jax_mod.default_backend())
    fn = opt_cache.get(cache_key)
    if fn is None:
        fn = jax_mod.jit(lambda g: _norm_seq_grad_array(g, jnp_mod))
        opt_cache[cache_key] = fn
    return fn


def get_jitted_padded_norm_seq_grad(cdu_mod=None):
    """Return cached device-JITted masked sequence gradient normalizer for padded design."""
    cdu = _resolve_cdu(cdu_mod)
    jax_mod = cdu.jax
    jnp_mod = cdu.jnp
    opt_cache = cdu._SHARED_OPT_CACHE
    cache_key = ("_fbc_padded_norm_seq_grad", jax_mod.default_backend())
    fn = opt_cache.get(cache_key)
    if fn is None:
        fn = jax_mod.jit(lambda g, m: _masked_norm_seq_grad_array(g, m, jnp_mod))
        opt_cache[cache_key] = fn
    return fn


def _get_or_create_optax_pair(optimizer: str, cdu):
    """Return cached ``(optax_tx, jit_update_grad)`` in ``cdu._SHARED_OPT_CACHE``."""
    import optax

    jax_mod = cdu.jax
    opt_cache = cdu._SHARED_OPT_CACHE
    opt_name = str(optimizer)
    key = (opt_name, jax_mod.default_backend())
    if key not in opt_cache:
        if opt_name not in _SUPPORTED_OPTAX_OPTIMIZERS:
            raise KeyError(optimizer)
        o = getattr(optax, opt_name)(1.0)

        def update_grad(state, grad, params):
            updates, state = o.update(grad, state, params)
            grad = jax_mod.tree_util.tree_map(lambda x: -x, updates)
            return state, grad

        opt_cache[key] = (o, jax_mod.jit(update_grad))
    return opt_cache[key]


def get_jitted_opt_step(
    optimizer: str,
    *,
    norm_seq_grad: bool = True,
    return_valid: bool = False,
    cdu_mod=None,
):
    """Return cached device-JITted fused ``(_norm_seq_grad + optax.update + param_update)``.

    When ``return_valid=True``, performs device-side finite-gradient and post-update
    finiteness checks, freezes ``(state, params)`` via ``jnp.where(step_valid, new, old)``,
    zeroes ``out_grad`` on invalid steps, and returns ``(new_state, out_grad, new_params, step_valid)``.
    Default ``return_valid=False`` preserves the legacy 3-tuple return signature.
    """
    cdu = _resolve_cdu(cdu_mod)
    jax_mod = cdu.jax
    jnp_mod = cdu.jnp
    opt_cache = cdu._SHARED_OPT_CACHE
    opt_name = str(optimizer)
    norm_flag = bool(norm_seq_grad)
    guard_flag = bool(return_valid)
    o, _ = _get_or_create_optax_pair(opt_name, cdu)
    step_key = (
        ("_fbc_opt_step_guarded" if guard_flag else "_fbc_opt_step"),
        opt_name,
        norm_flag,
        jax_mod.default_backend(),
    )
    step_fn = opt_cache.get(step_key)
    if step_fn is None:
        if guard_flag:
            def _fused_opt_step(state, grad, params, lr):
                grad_finite = _tree_all_isfinite(grad, jax_mod, jnp_mod)
                safe_grad = _zero_tree_if_invalid(grad_finite, grad, jax_mod, jnp_mod)
                if norm_flag and isinstance(safe_grad, dict) and "seq" in safe_grad:
                    safe_grad = dict(safe_grad)
                    safe_grad["seq"] = _norm_seq_grad_array(safe_grad["seq"], jnp_mod)
                updates, cand_state = o.update(safe_grad, state, params)
                out_grad = jax_mod.tree_util.tree_map(lambda x: -x, updates)
                lr_f32 = jnp_mod.asarray(lr, dtype=jnp_mod.float32)
                cand_params = jax_mod.tree_util.tree_map(
                    lambda x, g: x - lr_f32 * g, params, out_grad
                )
                post_finite = _tree_all_isfinite((cand_params, cand_state, out_grad), jax_mod, jnp_mod)
                step_valid = grad_finite & post_finite
                new_state = _select_tree_if_valid(step_valid, cand_state, state, jax_mod, jnp_mod)
                new_params = _select_tree_if_valid(step_valid, cand_params, params, jax_mod, jnp_mod)
                safe_out_grad = _zero_tree_if_invalid(step_valid, out_grad, jax_mod, jnp_mod)
                return new_state, safe_out_grad, new_params, step_valid
        else:
            def _fused_opt_step(state, grad, params, lr):
                if norm_flag and isinstance(grad, dict) and "seq" in grad:
                    grad = dict(grad)
                    grad["seq"] = _norm_seq_grad_array(grad["seq"], jnp_mod)
                updates, new_state = o.update(grad, state, params)
                out_grad = jax_mod.tree_util.tree_map(lambda x: -x, updates)
                lr_f32 = jnp_mod.asarray(lr, dtype=jnp_mod.float32)
                new_params = jax_mod.tree_util.tree_map(
                    lambda x, g: x - lr_f32 * g, params, out_grad
                )
                return new_state, out_grad, new_params

        step_fn = jax_mod.jit(_fused_opt_step)
        opt_cache[step_key] = step_fn
    return step_fn


def get_jitted_padded_opt_step(
    optimizer: str,
    *,
    norm_seq_grad: bool = True,
    return_valid: bool = False,
    cdu_mod=None,
):
    """Return cached device-JITted masked optimizer step isolating padded binder slots.

    Masks ``grad['seq']``, ``params['seq']``, and matching-shape optimizer state leaves
    both BEFORE and AFTER ``optax.update`` so dead binder slots stay identically zero
    with zero norm or moment contamination across all lengths in a bucket.

    When ``return_valid=True``, checks finiteness on masked gradients and post-update
    ``(params, state)`` on device, freezes ``(state, params)`` via ``jnp.where``,
    and returns ``(new_state, out_grad, new_params, step_valid)``.
    """
    cdu = _resolve_cdu(cdu_mod)
    jax_mod = cdu.jax
    jnp_mod = cdu.jnp
    opt_cache = cdu._SHARED_OPT_CACHE
    opt_name = str(optimizer)
    norm_flag = bool(norm_seq_grad)
    guard_flag = bool(return_valid)
    o, _ = _get_or_create_optax_pair(opt_name, cdu)
    step_key = (
        ("_fbc_padded_opt_step_guarded" if guard_flag else "_fbc_padded_opt_step"),
        opt_name,
        norm_flag,
        jax_mod.default_backend(),
    )
    step_fn = opt_cache.get(step_key)
    if step_fn is None:
        def _padded_fused_opt_step(state, grad, params, lr, binder_seq_mask):
            valid = (jnp_mod.asarray(binder_seq_mask) > 0)[None, :, None]
            grad_d = dict(grad) if isinstance(grad, dict) else grad
            params_d = dict(params) if isinstance(params, dict) else params
            seq_shape = None
            if isinstance(grad_d, dict) and "seq" in grad_d:
                g_seq = jnp_mod.asarray(grad_d["seq"], dtype=jnp_mod.float32)
                seq_shape = g_seq.shape
                g_seq = jnp_mod.where(valid, g_seq, jnp_mod.zeros_like(g_seq))
                grad_d["seq"] = g_seq
            if isinstance(params_d, dict) and "seq" in params_d:
                p_seq = jnp_mod.asarray(params_d["seq"], dtype=jnp_mod.float32)
                if seq_shape is None:
                    seq_shape = p_seq.shape
                params_d["seq"] = jnp_mod.where(valid, p_seq, jnp_mod.zeros_like(p_seq))

            if guard_flag:
                grad_finite = _tree_all_isfinite(grad_d, jax_mod, jnp_mod)
                grad_d = _zero_tree_if_invalid(grad_finite, grad_d, jax_mod, jnp_mod)
            if norm_flag and isinstance(grad_d, dict) and "seq" in grad_d:
                grad_d = dict(grad_d)
                grad_d["seq"] = _masked_norm_seq_grad_array(grad_d["seq"], binder_seq_mask, jnp_mod)

            def _mask_state_leaf(leaf):
                if seq_shape is not None and getattr(leaf, "shape", None) == seq_shape:
                    return jnp_mod.where(valid, leaf, jnp_mod.zeros_like(leaf))
                return leaf

            clean_state = jax_mod.tree_util.tree_map(_mask_state_leaf, state)
            updates, cand_state = o.update(grad_d, clean_state, params_d)
            out_grad = jax_mod.tree_util.tree_map(lambda x: -x, updates)
            if seq_shape is not None:
                cand_state = jax_mod.tree_util.tree_map(_mask_state_leaf, cand_state)
                if isinstance(out_grad, dict) and "seq" in out_grad:
                    out_grad = dict(out_grad)
                    out_grad["seq"] = jnp_mod.where(
                        valid, out_grad["seq"], jnp_mod.zeros_like(out_grad["seq"])
                    )
            lr_f32 = jnp_mod.asarray(lr, dtype=jnp_mod.float32)
            cand_params = jax_mod.tree_util.tree_map(
                lambda x, g: x - lr_f32 * g, params_d, out_grad
            )
            if seq_shape is not None and isinstance(cand_params, dict) and "seq" in cand_params:
                cand_params = dict(cand_params)
                cand_params["seq"] = jnp_mod.where(
                    valid, cand_params["seq"], jnp_mod.zeros_like(cand_params["seq"])
                )
            if not guard_flag:
                return cand_state, out_grad, cand_params
            post_finite = _tree_all_isfinite((cand_params, cand_state, out_grad), jax_mod, jnp_mod)
            step_valid = grad_finite & post_finite
            new_state = _select_tree_if_valid(step_valid, cand_state, clean_state, jax_mod, jnp_mod)
            new_params = _select_tree_if_valid(step_valid, cand_params, params_d, jax_mod, jnp_mod)
            safe_out_grad = _zero_tree_if_invalid(step_valid, out_grad, jax_mod, jnp_mod)
            return new_state, safe_out_grad, new_params, step_valid

        step_fn = jax_mod.jit(_padded_fused_opt_step)
        opt_cache[step_key] = step_fn
    return step_fn


def strip_heavy_aux_keys(aux: dict, *, keep_heavy: bool = False) -> dict:
    """Return a shallow dict copy with unread heavy aux tensors removed unless retained."""
    if keep_heavy or not isinstance(aux, dict):
        return aux
    if not any(k in aux for k in HEAVY_UNREAD_AUX_KEYS):
        return aux
    return {k: v for k, v in aux.items() if k not in HEAVY_UNREAD_AUX_KEYS}


def get_optax_transform(optimizer: str, *, optax_mod=None, **kwargs):
    """Validate and construct a unit-LR optax transform matching ColabDesign ``set_optimizer``."""
    opt_name = str(optimizer)
    if opt_name not in _SUPPORTED_OPTAX_OPTIMIZERS:
        raise KeyError(optimizer)
    if optax_mod is None:
        import optax as optax_mod
    return getattr(optax_mod, opt_name)(1.0, **kwargs)


def build_isolated_batched_opt_step(
    optimizer: str,
    *,
    norm_seq_grad: bool = True,
    padded: bool = False,
    jax_mod=None,
    jnp_mod=None,
    optax_mod=None,
    **opt_kwargs,
):
    """Return ``(optax_tx, jit_vmapped_step_fn)`` with per-slot active and finite isolation.

    Each slot ``t`` owns independent ``state_b[t]``, ``params_b[t]``, and ``active_b[t]``.
    A non-finite loss, gradient, candidate parameter, or inexact optimizer state leaf in
    slot ``t`` freezes ONLY slot ``t`` (leaving prior ``params_b[t]`` and ``state_b[t]``
    untouched and zeroing ``out_grad_b[t]``) without affecting healthy sibling slots.
    """
    if jax_mod is None:
        import jax as jax_mod
    if jnp_mod is None:
        import jax.numpy as jnp_mod
    tx = get_optax_transform(optimizer, optax_mod=optax_mod, **opt_kwargs)
    norm_flag = bool(norm_seq_grad)
    padded_flag = bool(padded)

    def _single_slot_update(state_t, grad_t, params_t, lr, active_t, loss_t, binder_seq_mask_t=None):
        loss_finite_t = jnp_mod.isfinite(jnp_mod.asarray(loss_t, dtype=jnp_mod.float32))
        active_flag = jnp_mod.asarray(active_t, dtype=jnp_mod.bool_)
        grad_d = dict(grad_t) if isinstance(grad_t, dict) else grad_t
        params_d = dict(params_t) if isinstance(params_t, dict) else params_t
        seq_shape = None
        valid_3d = None

        if isinstance(grad_d, dict) and "seq" in grad_d:
            g_seq = jnp_mod.asarray(grad_d["seq"], dtype=jnp_mod.float32)
            seq_shape = g_seq.shape
            if padded_flag and binder_seq_mask_t is not None:
                valid_3d = (jnp_mod.asarray(binder_seq_mask_t) > 0)[None, :, None]
                g_seq = jnp_mod.where(valid_3d, g_seq, jnp_mod.zeros_like(g_seq))
            grad_d["seq"] = g_seq
        if isinstance(params_d, dict) and "seq" in params_d:
            p_seq = jnp_mod.asarray(params_d["seq"], dtype=jnp_mod.float32)
            if seq_shape is None:
                seq_shape = p_seq.shape
            if padded_flag and binder_seq_mask_t is not None:
                if valid_3d is None:
                    valid_3d = (jnp_mod.asarray(binder_seq_mask_t) > 0)[None, :, None]
                p_seq = jnp_mod.where(valid_3d, p_seq, jnp_mod.zeros_like(p_seq))
            params_d["seq"] = p_seq

        grad_checks = [
            jnp_mod.all(jnp_mod.isfinite(leaf))
            for leaf in jax_mod.tree_util.tree_leaves(grad_d)
            if hasattr(leaf, "dtype") and jnp_mod.issubdtype(leaf.dtype, jnp_mod.inexact)
        ]
        grad_finite_t = (
            jnp_mod.all(jnp_mod.stack(grad_checks)) if grad_checks else jnp_mod.asarray(True)
        )
        safe_flag = active_flag & loss_finite_t & grad_finite_t
        safe_grad = jax_mod.tree_util.tree_map(
            lambda g: jnp_mod.where(safe_flag, g, jnp_mod.zeros_like(g)),
            grad_d,
        )
        if norm_flag and isinstance(safe_grad, dict) and "seq" in safe_grad:
            if padded_flag and binder_seq_mask_t is not None:
                safe_grad["seq"] = _masked_norm_seq_grad_array(
                    safe_grad["seq"], binder_seq_mask_t, jnp_mod
                )
            else:
                safe_grad["seq"] = _norm_seq_grad_array(safe_grad["seq"], jnp_mod)

        def _mask_state_leaf(leaf):
            if valid_3d is not None and seq_shape is not None and getattr(leaf, "shape", None) == seq_shape:
                return jnp_mod.where(valid_3d, leaf, jnp_mod.zeros_like(leaf))
            return leaf

        clean_state = jax_mod.tree_util.tree_map(_mask_state_leaf, state_t)
        updates, cand_state = tx.update(safe_grad, clean_state, params_d)
        cand_out_grad = jax_mod.tree_util.tree_map(lambda x: -x, updates)
        if valid_3d is not None and seq_shape is not None:
            cand_state = jax_mod.tree_util.tree_map(_mask_state_leaf, cand_state)
            if isinstance(cand_out_grad, dict) and "seq" in cand_out_grad:
                cand_out_grad = dict(cand_out_grad)
                cand_out_grad["seq"] = jnp_mod.where(
                    valid_3d, cand_out_grad["seq"], jnp_mod.zeros_like(cand_out_grad["seq"])
                )
        lr_f32 = jnp_mod.asarray(lr, dtype=jnp_mod.float32)
        cand_params = jax_mod.tree_util.tree_map(
            lambda x, g: x - lr_f32 * g, params_d, cand_out_grad
        )
        if valid_3d is not None and seq_shape is not None and isinstance(cand_params, dict) and "seq" in cand_params:
            cand_params = dict(cand_params)
            cand_params["seq"] = jnp_mod.where(
                valid_3d, cand_params["seq"], jnp_mod.zeros_like(cand_params["seq"])
            )

        param_checks = [
            jnp_mod.all(jnp_mod.isfinite(leaf))
            for leaf in jax_mod.tree_util.tree_leaves(cand_params)
            if hasattr(leaf, "dtype") and jnp_mod.issubdtype(leaf.dtype, jnp_mod.inexact)
        ]
        state_checks = [
            jnp_mod.all(jnp_mod.isfinite(leaf))
            for leaf in jax_mod.tree_util.tree_leaves(cand_state)
            if hasattr(leaf, "dtype") and jnp_mod.issubdtype(leaf.dtype, jnp_mod.inexact)
        ]
        all_upd_checks = param_checks + state_checks
        update_finite_t = (
            jnp_mod.all(jnp_mod.stack(all_upd_checks)) if all_upd_checks else jnp_mod.asarray(True)
        )
        slot_valid_t = safe_flag & update_finite_t

        new_params = jax_mod.tree_util.tree_map(
            lambda n, o: jnp_mod.where(slot_valid_t, n, o),
            cand_params,
            params_t,
        )
        new_state = jax_mod.tree_util.tree_map(
            lambda n, o: jnp_mod.where(slot_valid_t, n, o),
            cand_state,
            state_t,
        )
        out_grad = jax_mod.tree_util.tree_map(
            lambda g: jnp_mod.where(slot_valid_t, g, jnp_mod.zeros_like(g)),
            cand_out_grad,
        )
        return new_state, out_grad, new_params, slot_valid_t, grad_finite_t

    if padded_flag:
        vmapped = jax_mod.jit(
            jax_mod.vmap(_single_slot_update, in_axes=(0, 0, 0, None, 0, 0, 0))
        )
    else:
        vmapped = jax_mod.jit(
            jax_mod.vmap(
                lambda st, gr, pr, lr, act, ls: _single_slot_update(st, gr, pr, lr, act, ls, None),
                in_axes=(0, 0, 0, None, 0, 0),
            )
        )
    return tx, vmapped


def _build_single_lazy_aux_and_log(
    model,
    raw_aux: dict,
    *,
    model_nums,
    opt_snapshot: dict,
    cdu,
    to_float_fn,
    override_grad=None,
    step_valid=None,
) -> _LazyHostAuxDict:
    """Wrap single-model device ``raw_aux`` in ``_LazyHostAuxDict`` with ONE batched scalar D2H."""
    from . import af2_padding

    jax_mod = cdu.jax
    np_mod = cdu.np
    if af2_padding.is_padded_design_model(model):
        real_tot = int(model._fbc_real_total_len)
        real_b = int(model._fbc_real_binder_len)
        raw_aux = af2_padding.crop_design_aux(
            raw_aux, real_total=real_tot, real_binder_len=real_b, crop_grad=True
        )
        if override_grad is not None:
            override_grad = af2_padding.crop_seq_tree(override_grad, real_b)
    new_aux = _LazyHostAuxDict.from_device_tree(raw_aux, expand_dims=False, np_mod=np_mod)

    fetched = _batch_fetch_log_scalars(raw_aux, jax_mod, np_mod, step_valid=step_valid)
    if "_fbc_step_valid" in fetched:
        new_aux._fbc_step_valid = bool(fetched["_fbc_step_valid"])
    if "losses" in raw_aux:
        if "losses" in fetched and isinstance(raw_aux["losses"], dict) and len(fetched["losses"]) == len(raw_aux["losses"]):
            new_aux["losses"] = fetched["losses"]
        else:
            merged_losses = dict(fetched.get("losses", {}))
            for lk, lv in raw_aux["losses"].items():
                if lk not in merged_losses:
                    merged_losses[lk] = _materialize_tree(lv, expand_dims=False, np_mod=np_mod)
            new_aux["losses"] = merged_losses
    for k in ("loss", "i_ptm", "ptm"):
        if k in fetched:
            new_aux[k] = fetched[k]

    new_aux._set_lazy_thunk(
        "all",
        lambda _raw=raw_aux, _np=np_mod: _LazyHostAuxDict.from_device_tree(
            _raw, expand_dims=True, np_mod=_np
        ),
    )
    if override_grad is not None:
        new_aux._set_deferred_value("grad", override_grad)

    log = {**new_aux["losses"]}
    log["plddt"] = 1 - log["plddt"]
    for k in ("loss", "i_ptm", "ptm"):
        log[k] = new_aux[k]
    for k in ("hard", "soft", "temp"):
        log[k] = opt_snapshot[k]

    if model.protocol in ["fixbb", "partial"] or (model.protocol == "binder" and model._args["redesign"]):
        if model.protocol == "partial":
            aatype = new_aux["aatype"][..., model.opt["pos"]]
        else:
            aatype = new_aux["seq"]["pseudo"].argmax(-1)
        mask = model._wt_aatype != -1
        true = model._wt_aatype[mask]
        pred = aatype[..., mask]
        log["seqid"] = (true == pred).mean()

    log = to_float_fn(log)
    log.update({
        "recycles": int(new_aux["num_recycles"]),
        "models": model_nums,
    })
    new_aux["log"] = log
    return new_aux


def _finalize_pipelined_step(
    model,
    pending: dict,
    cdu,
    to_float_fn,
    *,
    set_as_current: bool = False,
    return_status: bool = False,
):
    """Drain one previously dispatched GPU step on host while the next step executes on GPU."""
    step_aux = _build_single_lazy_aux_and_log(
        model,
        pending["raw_aux"],
        model_nums=pending["model_nums"],
        opt_snapshot=pending["opt_snapshot"],
        cdu=cdu,
        to_float_fn=to_float_fn,
        override_grad=pending["new_grad"],
        step_valid=pending.get("step_valid"),
    )
    step_ok = bool(getattr(step_aux, "_fbc_step_valid", True))
    if not step_ok:
        return (step_aux, False) if return_status else step_aux
    # Always publish the latest valid step as current `model.aux` so any subsequent
    # rejected step leaves `model.aux` at the most recent valid iteration rather than
    # a stale earlier stage or rejected aux.
    del set_as_current
    model.aux = step_aux
    model._fbc_last_lazy_aux_ref = weakref.ref(step_aux)
    recorded_log_len = len(model._tmp["log"])
    try:
        model._save_results(
            aux=step_aux,
            save_best=pending["save_best"],
            verbose=pending["verbose"],
        )
    finally:
        # If `_save_results` already appended this step to `_tmp["log"]` (e.g., an error
        # occurred later in `_print_log`), still advance `_k` so `_k`, `_tmp["log"]`,
        # `_tmp["best"]`, and `_params` stay strictly synchronized.
        if len(model._tmp["log"]) > recorded_log_len:
            model._k += 1
    return (step_aux, True) if return_status else step_aux


def _rollback_pipelined_step(model, pipe: dict | None, pending: dict) -> None:
    """Warn once and restore ``(_params, _state, prev)`` to pre-step snapshot on non-finite update."""
    if pipe is None or not pipe.get("warned_nonfinite", False):
        if pipe is not None:
            pipe["warned_nonfinite"] = True
        warnings.warn(
            "Design step produced non-finite gradient or optimizer state; "
            "freezing parameters/optimizer state and rolling back speculative pipeline step.",
            RuntimeWarning,
        )
    if pending.get("pre_params") is not None:
        model._params = dict(pending["pre_params"])
    if "pre_state" in pending:
        model._state = pending["pre_state"]
    if pending.get("pre_prev") is not None and isinstance(getattr(model, "_inputs", None), dict):
        pre_prev = pending["pre_prev"]
        model._inputs["prev"] = dict(pre_prev) if isinstance(pre_prev, dict) else pre_prev
    model._fbc_last_step_valid = False


def _drain_pending_step(model, pipe: dict | None, pending: dict, cdu, to_float_fn, *, set_as_current: bool):
    """Finalize one pending async step and roll back cleanly if ``step_valid`` is False."""
    step_aux, step_ok = _finalize_pipelined_step(
        model,
        pending,
        cdu,
        to_float_fn,
        set_as_current=set_as_current,
        return_status=True,
    )
    if not step_ok:
        _rollback_pipelined_step(model, pipe, pending)
    else:
        model._fbc_last_step_valid = True
    return step_aux, step_ok


def install_design_loop_hooks(cdu_mod=None) -> bool:
    """Install idempotent design-loop, optimizer, pipeline, and streaming semigreedy hooks."""
    cdu = _resolve_cdu(cdu_mod)
    from colabdesign.af import design as af_design
    from colabdesign.shared import model as shared_model
    from colabdesign.shared.utils import copy_dict, to_float, to_list
    from .af2_loss_patches import prepare_static_empty_extra_msa_call

    _ensure_lazy_aux_pytree_registered(cdu.jax)

    # 1. Collapse redundant grad_fn (3 -> 1) and fn (2 -> 1) compiles by normalizing
    #    device placement & dtypes of params['seq'], inputs['prev'], and opt scalars.
    if not getattr(af_design._af_design._single, "_fbc_jit_norm", False):
        def _norm_single(self, model_params, backprop=True):
            jax_mod = cdu.jax
            np_mod = cdu.np
            dev = jax_mod.devices()[0]
            self._inputs["opt"] = self.opt
            cdu._normalize_device_inputs(self, dev)
            call_inputs, _, extra_msa_ctx = prepare_static_empty_extra_msa_call(
                cdu, self, self._inputs
            )
            flags = [self._params, model_params, call_inputs, self.key()]
            with extra_msa_ctx:
                if backprop:
                    (loss, aux), grad = self._model["grad_fn"](*flags)
                else:
                    loss, aux = self._model["fn"](*flags)
                    grad = jax_mod.tree_util.tree_map(
                        lambda x: np_mod.zeros(x.shape, dtype=x.dtype), self._params
                    )
            aux.update({"loss": loss, "grad": grad})
            return aux

        _norm_single._fbc_jit_norm = True
        af_design._af_design._single = _norm_single

    # 2. Lazy writable dict-subclass `self.aux` & `self.aux["all"]` with ONE batched
    #    `jax.device_get` for scalar logs; keeps `prev`, `cmap`, `i_cmap` strictly on-device.
    if not getattr(af_design._af_design.run, "_fbc_single_model_run", False):
        def _fast_run(
            self,
            num_recycles=None,
            num_models=None,
            sample_models=None,
            models=None,
            backprop=True,
            callback=None,
            model_nums=None,
            return_aux=False,
        ):
            jax_mod = cdu.jax
            np_mod = cdu.np
            _ensure_lazy_aux_pytree_registered(jax_mod)
            for fn in self._callbacks["design"]["pre"]:
                fn(self)

            if model_nums is None:
                model_nums = self._get_model_nums(num_models, sample_models, models)
            assert len(model_nums) > 0, "ERROR: no model params defined"

            auxs = []
            for n in model_nums:
                p = self._model_params[n]
                auxs.append(self._recycle(p, num_recycles=num_recycles, backprop=backprop))

            prev_ref = getattr(self, "_fbc_last_lazy_aux_ref", None)
            post_cbs = self._callbacks["design"]["post"] + to_list(callback)
            from . import af2_padding

            is_pad_design = af2_padding.is_padded_design_model(self)
            padded_grad_buf = None

            if len(auxs) == 1:
                raw_aux = dict(auxs[0])
                if is_pad_design:
                    padded_grad_buf = raw_aux.get("grad")
                    raw_aux = af2_padding.crop_design_aux(
                        raw_aux,
                        real_total=int(self._fbc_real_total_len),
                        real_binder_len=int(self._fbc_real_binder_len),
                        crop_grad=True,
                    )
                new_aux = _LazyHostAuxDict.from_device_tree(
                    raw_aux, expand_dims=False, np_mod=np_mod
                )
                fetched = _batch_fetch_log_scalars(raw_aux, jax_mod, np_mod)
                if "losses" in raw_aux:
                    if (
                        "losses" in fetched
                        and isinstance(raw_aux["losses"], dict)
                        and len(fetched["losses"]) == len(raw_aux["losses"])
                    ):
                        new_aux["losses"] = fetched["losses"]
                    else:
                        merged_losses = dict(fetched.get("losses", {}))
                        for lk, lv in raw_aux["losses"].items():
                            if lk not in merged_losses:
                                merged_losses[lk] = _materialize_tree(lv, expand_dims=False, np_mod=np_mod)
                        new_aux["losses"] = merged_losses
                for k in ("loss", "i_ptm", "ptm"):
                    if k in fetched:
                        new_aux[k] = fetched[k]
                new_aux._set_lazy_thunk(
                    "all",
                    lambda _raw=raw_aux, _np=np_mod: _LazyHostAuxDict.from_device_tree(
                        _raw, expand_dims=True, np_mod=_np
                    ),
                )
            else:
                raw_list = [dict(a) for a in auxs]
                if is_pad_design:
                    jnp_mod = cdu.jnp
                    if all("grad" in d for d in raw_list):
                        padded_grad_buf = jax_mod.tree_util.tree_map(
                            lambda *xs: jnp_mod.mean(jnp_mod.stack([jnp_mod.asarray(x) for x in xs], axis=0), axis=0),
                            *[d["grad"] for d in raw_list],
                        )
                    real_tot = int(self._fbc_real_total_len)
                    real_b = int(self._fbc_real_binder_len)
                    raw_list = [
                        af2_padding.crop_design_aux(
                            d, real_total=real_tot, real_binder_len=real_b, crop_grad=True
                        )
                        for d in raw_list
                    ]
                new_aux = _LazyHostAuxDict.from_multi_device_trees(
                    raw_list, mode="avg", np_mod=np_mod
                )
                if "losses" in raw_list[0]:
                    new_aux["losses"] = _materialize_multi_tree(
                        [a["losses"] for a in raw_list], mode="avg", np_mod=np_mod
                    )
                new_aux._set_lazy_thunk(
                    "all",
                    lambda _raw=raw_list, _np=np_mod: _LazyHostAuxDict.from_multi_device_trees(
                        _raw, mode="stack", np_mod=_np
                    ),
                )

            if is_pad_design and padded_grad_buf is not None and not post_cbs:
                new_aux._fbc_padded_grad = padded_grad_buf
            self.aux = new_aux
            self._fbc_last_lazy_aux_ref = weakref.ref(new_aux)

            # After `self.aux = new_aux`, `prev_ref()` is only alive if something else still
            # holds a strong reference to `prev_aux`. If the sole extra holder is synchronous
            # Stage 4's internal running `best_aux` (no external/callback ref), keep its heavy
            # leaves lazily deferred (zero D2H, zero stripping; freed immediately if a later
            # trial beats it, or preserved on final `self.aux` if it wins). Otherwise offload
            # to host so retained dicts (`return_aux=True`, post-callbacks, user refs) stay intact.
            if prev_ref is not None:
                prev_aux = prev_ref()
                if prev_aux is not None and prev_aux is not new_aux:
                    is_only_internal_best = (
                        getattr(self, "_fbc_internal_predict", False)
                        and id(prev_aux) == getattr(self, "_fbc_internal_best_id", None)
                        and sys.getrefcount(prev_aux) <= 3
                    )
                    is_only_sync_rollback = (
                        id(prev_aux) == getattr(self, "_fbc_sync_rollback_aux_id", None)
                        and sys.getrefcount(prev_aux) <= 3
                    )
                    if not ((is_only_internal_best or is_only_sync_rollback) and not _should_keep_heavy_aux(self)):
                        prev_aux._materialize_heavy_keys()

            for fn in post_cbs:
                fn(self)
            if is_pad_design and post_cbs and hasattr(self.aux, "_fbc_padded_grad"):
                self.aux._fbc_padded_grad = None

            self.aux["log"] = {**self.aux["losses"]}
            self.aux["log"]["plddt"] = 1 - self.aux["log"]["plddt"]
            for k in ["loss", "i_ptm", "ptm"]:
                self.aux["log"][k] = self.aux[k]
            for k in ["hard", "soft", "temp"]:
                self.aux["log"][k] = self.opt[k]

            if self.protocol in ["fixbb", "partial"] or (self.protocol == "binder" and self._args["redesign"]):
                if self.protocol == "partial":
                    aatype = self.aux["aatype"][..., self.opt["pos"]]
                else:
                    aatype = self.aux["seq"]["pseudo"].argmax(-1)
                mask = self._wt_aatype != -1
                true = self._wt_aatype[mask]
                pred = aatype[..., mask]
                self.aux["log"]["seqid"] = (true == pred).mean()

            self.aux["log"] = to_float(self.aux["log"])
            self.aux["log"].update({
                "recycles": int(self.aux["num_recycles"]),
                "models": model_nums,
            })
            if return_aux:
                if isinstance(self.aux, _LazyHostAuxDict) and not getattr(self, "_fbc_internal_predict", False):
                    self.aux._fbc_returned_externally = True
                return self.aux

        _fast_run._fbc_single_model_run = True
        af_design._af_design.run = _fast_run

    # 2b. Non-aliasing `_save_results` skipping `_tmp["traj"]` when animations are off,
    #     batching on-device CA slice when animations are on, and keeping `best_aux` lazy.
    if not getattr(af_design._af_design._save_results, "_fbc_lazy_save_results", False):
        def _fast_save_results(
            self,
            aux=None,
            save_best=False,
            best_metric=None,
            metric_higher_better=False,
            verbose=True,
        ):
            jax_mod = cdu.jax
            np_mod = cdu.np
            if aux is None:
                aux = self.aux
            self._tmp["log"].append(aux["log"])
            if (not getattr(self, "_fbc_skip_traj_capture", False)) and ((self._k % self._args["traj_iter"]) == 0):
                traj = _extract_traj_frame_batched(aux, jax_mod, np_mod)
                for k, v in traj.items():
                    if len(self._tmp["traj"][k]) == self._args["traj_max"]:
                        self._tmp["traj"][k].pop(0)
                    self._tmp["traj"][k].append(v)

            if save_best:
                if best_metric is None:
                    best_metric = self._args["best_metric"]
                metric = float(aux["log"][best_metric])
                if (
                    self._args["best_metric"] in ["plddt", "ptm", "i_ptm", "seqid", "composite"]
                    or metric_higher_better
                ):
                    metric = -metric
                if "metric" not in self._tmp["best"] or metric < self._tmp["best"]["metric"]:
                    self._tmp["best"]["aux"] = _snapshot_best_aux(self, aux, np_mod)
                    self._tmp["best"]["metric"] = metric

            if verbose and ((self._k + 1) % verbose) == 0:
                self._print_log(f"{self._k + 1}", aux=aux)

        _fast_save_results._fbc_lazy_save_results = True
        af_design._af_design._save_results = _fast_save_results

    # 3. GPU-JIT `_norm_seq_grad`, cached optax optimizer, and fused/pipelined device `step()`.
    if not getattr(shared_model.design_model._norm_seq_grad, "_fbc_gpu_norm_seq_grad", False):
        def _gpu_norm_seq_grad(self):
            from . import af2_padding

            jnp_mod = cdu.jnp
            np_mod = cdu.np
            is_pad_design = af2_padding.is_padded_design_model(self)
            if is_pad_design and "_fbc_pad_binder_seq_mask" in getattr(self, "_inputs", {}):
                pad_mask = self._inputs["_fbc_pad_binder_seq_mask"]
                padded_norm_fn = get_jitted_padded_norm_seq_grad(cdu)
                g = self.aux["grad"]["seq"]
                was_numpy = isinstance(g, np_mod.ndarray)
                if getattr(g, "shape", (0, 0))[1] == pad_mask.shape[0]:
                    normed = padded_norm_fn(jnp_mod.asarray(g, dtype=jnp_mod.float32), pad_mask)
                else:
                    normed = get_jitted_norm_seq_grad(cdu)(jnp_mod.asarray(g, dtype=jnp_mod.float32))
                self.aux["grad"]["seq"] = np_mod.array(normed, copy=True) if was_numpy else normed
                return
            norm_fn = get_jitted_norm_seq_grad(cdu)
            if isinstance(self.aux, _LazyHostAuxDict):
                dev_grad = self.aux._peek_device_value("grad")
                if isinstance(dev_grad, dict) and "seq" in dev_grad:
                    new_grad = dict(dev_grad)
                    new_grad["seq"] = norm_fn(dev_grad["seq"])
                    self.aux._set_deferred_value("grad", new_grad)
                    return
            g = self.aux["grad"]["seq"]
            was_numpy = isinstance(g, np_mod.ndarray)
            normed = norm_fn(jnp_mod.asarray(g, dtype=jnp_mod.float32))
            self.aux["grad"]["seq"] = np_mod.array(normed, copy=True) if was_numpy else normed

        _gpu_norm_seq_grad._fbc_gpu_norm_seq_grad = True
        shared_model.design_model._norm_seq_grad = _gpu_norm_seq_grad

    if not getattr(shared_model.design_model.set_optimizer, "_fbc_opt_cached", False):
        orig_set_opt = shared_model.design_model.set_optimizer

        def _cached_set_optimizer(self, optimizer=None, learning_rate=None, norm_seq_grad=None, **kwargs):
            jax_mod = cdu.jax
            jnp_mod = cdu.jnp
            if optimizer is None:
                optimizer = self._args["optimizer"]
            if learning_rate is not None:
                self.opt["learning_rate"] = learning_rate
            if norm_seq_grad is not None:
                self.opt["norm_seq_grad"] = norm_seq_grad
            if kwargs:
                self._fbc_opt_name = None
                self._fbc_cached_optimizer_fn = None
                return orig_set_opt(
                    self,
                    optimizer=optimizer,
                    learning_rate=learning_rate,
                    norm_seq_grad=norm_seq_grad,
                    **kwargs,
                )
            o, jit_update = _get_or_create_optax_pair(str(optimizer), cdu)
            if "seq" in self._params:
                self._params["seq"] = jax_mod.device_put(
                    jnp_mod.asarray(self._params["seq"], dtype=jnp_mod.float32),
                    jax_mod.devices()[0],
                )
            self._state = o.init(self._params)
            self._optimizer = jit_update
            self._fbc_opt_name = str(optimizer)
            self._fbc_cached_optimizer_fn = jit_update

        _cached_set_optimizer._fbc_opt_cached = True
        shared_model.design_model.set_optimizer = _cached_set_optimizer

    if not getattr(af_design._af_design.step, "_fbc_gpu_opt_step", False):
        def _fast_step(
            self,
            lr_scale=1.0,
            num_recycles=None,
            num_models=None,
            sample_models=None,
            models=None,
            backprop=True,
            callback=None,
            save_best=False,
            verbose=1,
        ):
            jax_mod = cdu.jax
            jnp_mod = cdu.jnp
            opt_name = getattr(self, "_fbc_opt_name", None)
            can_fused = (
                opt_name is not None
                and self._optimizer is getattr(self, "_fbc_cached_optimizer_fn", None)
                and getattr(self._norm_seq_grad, "_fbc_gpu_norm_seq_grad", False)
            )

            # Fast 1-step async GPU pipeline path when active inside `design()`:
            # dispatches step i's GPU work (`_recycle` + `fused_step`) BEFORE draining
            # step i-1's scalar logs to host so the GPU queue stays continuously fed.
            pipe = getattr(self, "_fbc_pipeline", None)
            if (
                pipe is not None
                and pipe["active"]
                and can_fused
                and backprop
                and callback is None
                and not (self._callbacks["design"]["pre"] or self._callbacks["design"]["post"])
            ):
                model_nums = self._get_model_nums(num_models, sample_models, models)
                assert len(model_nums) > 0, "ERROR: no model params defined"
                if len(model_nums) == 1:
                    is_last = pipe["remaining"] <= 1
                    pipe["remaining"] -= 1
                    guard_on = finite_grad_guard_enabled()
                    pre_prev_raw = self._inputs.get("prev") if isinstance(getattr(self, "_inputs", None), dict) else None
                    pre_prev = dict(pre_prev_raw) if isinstance(pre_prev_raw, dict) else pre_prev_raw
                    pre_state = self._state

                    raw_aux = dict(
                        self._recycle(
                            self._model_params[model_nums[0]],
                            num_recycles=num_recycles,
                            backprop=True,
                        )
                    )
                    dev = jax_mod.devices()[0]
                    if "seq" in self._params and not (
                        isinstance(self._params["seq"], jax_mod.Array)
                        and self._params["seq"].dtype == jnp_mod.float32
                    ):
                        self._params["seq"] = jax_mod.device_put(
                            jnp_mod.asarray(self._params["seq"], dtype=jnp_mod.float32),
                            dev,
                        )
                    pre_params = dict(self._params)
                    lr = float(self.opt["learning_rate"]) * float(lr_scale)
                    from . import af2_padding

                    if af2_padding.is_padded_design_model(self):
                        padded_step = get_jitted_padded_opt_step(
                            opt_name,
                            norm_seq_grad=bool(self.opt["norm_seq_grad"]),
                            return_valid=guard_on,
                            cdu_mod=cdu,
                        )
                        step_out = padded_step(
                            self._state,
                            raw_aux["grad"],
                            self._params,
                            cdu.np.float32(lr),
                            self._inputs["_fbc_pad_binder_seq_mask"],
                        )
                    else:
                        fused_step = get_jitted_opt_step(
                            opt_name,
                            norm_seq_grad=bool(self.opt["norm_seq_grad"]),
                            return_valid=guard_on,
                            cdu_mod=cdu,
                        )
                        step_out = fused_step(
                            self._state,
                            raw_aux["grad"],
                            self._params,
                            cdu.np.float32(lr),
                        )
                    if len(step_out) == 4:
                        self._state, new_grad, self._params, step_valid = step_out
                    else:
                        self._state, new_grad, self._params = step_out
                        step_valid = None
                    # Drop step i's unread heavy device tensors immediately on non-final steps
                    if (not is_last) and (not _should_keep_heavy_aux(self)):
                        for hk in HEAVY_UNREAD_AUX_KEYS:
                            raw_aux.pop(hk, None)

                    cur_pending = {
                        "raw_aux": raw_aux,
                        "new_grad": new_grad,
                        "model_nums": model_nums,
                        "opt_snapshot": {
                            "hard": self.opt["hard"],
                            "soft": self.opt["soft"],
                            "temp": self.opt["temp"],
                        },
                        "save_best": save_best,
                        "verbose": verbose,
                        "step_valid": step_valid,
                        "pre_params": pre_params,
                        "pre_state": pre_state,
                        "pre_prev": pre_prev,
                    }
                    prev_pending = pipe["pending"]
                    pipe["pending"] = cur_pending
                    if prev_pending is not None:
                        prev_aux, prev_ok = _drain_pending_step(
                            self, pipe, prev_pending, cdu, to_float, set_as_current=False
                        )
                        if not prev_ok:
                            # Step k-1 had a non-finite update: speculative step k has been rolled back.
                            pipe["pending"] = None
                            return
                    if is_last:
                        pipe["pending"] = None
                        _drain_pending_step(self, pipe, cur_pending, cdu, to_float, set_as_current=True)
                    return

                # Multi-model fallback mid-pipeline: flush pending first, then run sync step
                if pipe["pending"] is not None:
                    _drain_pending_step(self, pipe, pipe["pending"], cdu, to_float, set_as_current=True)
                    pipe["pending"] = None
                pipe["remaining"] = max(0, pipe["remaining"] - 1)

            # Standard synchronous step (also pipelines `fused_step` ahead of host scalar D2H
            # when no post-design callbacks inspect `self.aux` during `run()`).
            guard_on = finite_grad_guard_enabled()
            pre_prev_sync = None
            pre_aux_sync = None
            pre_lazy_ref_sync = None
            if guard_on:
                cur_prev = self._inputs.get("prev") if isinstance(getattr(self, "_inputs", None), dict) else None
                pre_prev_sync = dict(cur_prev) if isinstance(cur_prev, dict) else cur_prev
                pre_aux_sync = getattr(self, "aux", None)
                pre_lazy_ref_sync = getattr(self, "_fbc_last_lazy_aux_ref", None)
            prev_rb_id = getattr(self, "_fbc_sync_rollback_aux_id", None)
            self._fbc_sync_rollback_aux_id = (
                id(pre_aux_sync) if isinstance(pre_aux_sync, _LazyHostAuxDict) else None
            )
            try:
                self.run(
                    num_recycles=num_recycles,
                    num_models=num_models,
                    sample_models=sample_models,
                    models=models,
                    backprop=backprop,
                    callback=callback,
                )
            finally:
                self._fbc_sync_rollback_aux_id = prev_rb_id

            lr = float(self.opt["learning_rate"]) * float(lr_scale)
            step_valid = None
            from . import af2_padding

            is_pad_design = af2_padding.is_padded_design_model(self)
            if is_pad_design:
                cap_seq_len = int(self._fbc_cap_seq_len)
                real_b = int(self._fbc_real_binder_len)
                b_seq_mask = self._inputs["_fbc_pad_binder_seq_mask"]
                grad_in = getattr(self.aux, "_fbc_padded_grad", None)
                if hasattr(self.aux, "_fbc_padded_grad"):
                    self.aux._fbc_padded_grad = None
                if grad_in is None:
                    raw_g = self.aux["grad"]
                    if isinstance(raw_g, dict) and "seq" in raw_g:
                        g_arr = jnp_mod.asarray(raw_g["seq"], dtype=jnp_mod.float32)
                        if g_arr.ndim == 2:
                            g_arr = g_arr[None, :, :]
                        if g_arr.ndim == 3:
                            if int(g_arr.shape[1]) < cap_seq_len:
                                pad_w = cap_seq_len - int(g_arr.shape[1])
                                g_arr = jnp_mod.pad(g_arr, ((0, 0), (0, pad_w), (0, 0)))
                            elif int(g_arr.shape[1]) > cap_seq_len:
                                raise ValueError(
                                    f"Callback gradient sequence length {int(g_arr.shape[1])} "
                                    f"exceeds capacity {cap_seq_len}"
                                )
                            valid_3d = (jnp_mod.asarray(b_seq_mask) > 0)[None, :, None]
                            g_arr = jnp_mod.where(valid_3d, g_arr, jnp_mod.zeros_like(g_arr))
                        grad_in = dict(raw_g)
                        grad_in["seq"] = g_arr
                    else:
                        grad_in = raw_g
                if can_fused:
                    dev = jax_mod.devices()[0]
                    if "seq" in self._params and not (
                        isinstance(self._params["seq"], jax_mod.Array)
                        and self._params["seq"].dtype == jnp_mod.float32
                    ):
                        self._params["seq"] = jax_mod.device_put(
                            jnp_mod.asarray(self._params["seq"], dtype=jnp_mod.float32),
                            dev,
                        )
                    padded_step = get_jitted_padded_opt_step(
                        opt_name,
                        norm_seq_grad=bool(self.opt["norm_seq_grad"]),
                        return_valid=guard_on,
                        cdu_mod=cdu,
                    )
                    step_out = padded_step(
                        self._state,
                        grad_in,
                        self._params,
                        cdu.np.float32(lr),
                        b_seq_mask,
                    )
                    if len(step_out) == 4:
                        self._state, new_grad, self._params, step_valid = step_out
                    else:
                        self._state, new_grad, self._params = step_out
                        step_valid = None
                    self._fbc_last_step_valid = step_valid
                    cropped_grad = af2_padding.crop_seq_tree(new_grad, real_b)
                    if isinstance(self.aux, _LazyHostAuxDict):
                        self.aux._set_deferred_value("grad", cropped_grad)
                    else:
                        self.aux["grad"] = cropped_grad
                else:
                    valid_3d = (jnp_mod.asarray(b_seq_mask) > 0)[None, :, None]
                    grad_work = dict(grad_in) if isinstance(grad_in, dict) else grad_in
                    seq_shape = None
                    if isinstance(grad_work, dict) and "seq" in grad_work:
                        g_seq = jnp_mod.where(
                            valid_3d,
                            jnp_mod.asarray(grad_work["seq"], dtype=jnp_mod.float32),
                            jnp_mod.zeros_like(grad_work["seq"], dtype=jnp_mod.float32),
                        )
                        seq_shape = g_seq.shape
                        grad_work["seq"] = g_seq
                    if guard_on:
                        grad_finite = _tree_all_isfinite(grad_work, jax_mod, jnp_mod)
                        grad_work = _zero_tree_if_invalid(grad_finite, grad_work, jax_mod, jnp_mod)
                    if isinstance(grad_work, dict) and "seq" in grad_work and self.opt["norm_seq_grad"]:
                        grad_work = dict(grad_work)
                        grad_work["seq"] = get_jitted_padded_norm_seq_grad(cdu)(grad_work["seq"], b_seq_mask)
                    if seq_shape is not None:
                        self._state = jax_mod.tree_util.tree_map(
                            lambda leaf: jnp_mod.where(valid_3d, leaf, jnp_mod.zeros_like(leaf))
                            if getattr(leaf, "shape", None) == seq_shape
                            else leaf,
                            self._state,
                        )
                        self._params["seq"] = jnp_mod.where(
                            valid_3d,
                            jnp_mod.asarray(self._params["seq"], dtype=jnp_mod.float32),
                            jnp_mod.zeros_like(self._params["seq"], dtype=jnp_mod.float32),
                        )
                    old_state = self._state
                    old_params = dict(self._params) if isinstance(self._params, dict) else self._params
                    cand_state, upd_grad = self._optimizer(old_state, grad_work, old_params)
                    if seq_shape is not None:
                        cand_state = jax_mod.tree_util.tree_map(
                            lambda leaf: jnp_mod.where(valid_3d, leaf, jnp_mod.zeros_like(leaf))
                            if getattr(leaf, "shape", None) == seq_shape
                            else leaf,
                            cand_state,
                        )
                        if isinstance(upd_grad, dict) and "seq" in upd_grad:
                            upd_grad = dict(upd_grad)
                            upd_grad["seq"] = jnp_mod.where(
                                valid_3d, upd_grad["seq"], jnp_mod.zeros_like(upd_grad["seq"])
                            )
                    cand_params = jax_mod.tree_util.tree_map(
                        lambda x, g: x - lr * g, old_params, upd_grad
                    )
                    if seq_shape is not None and isinstance(cand_params, dict) and "seq" in cand_params:
                        cand_params = dict(cand_params)
                        cand_params["seq"] = jnp_mod.where(
                            valid_3d, cand_params["seq"], jnp_mod.zeros_like(cand_params["seq"])
                        )
                    if guard_on:
                        post_finite = _tree_all_isfinite((cand_params, cand_state, upd_grad), jax_mod, jnp_mod)
                        step_valid = grad_finite & post_finite
                        self._state = _select_tree_if_valid(step_valid, cand_state, old_state, jax_mod, jnp_mod)
                        self._params = _select_tree_if_valid(step_valid, cand_params, old_params, jax_mod, jnp_mod)
                        upd_grad = _zero_tree_if_invalid(step_valid, upd_grad, jax_mod, jnp_mod)
                        self._fbc_last_step_valid = step_valid
                    else:
                        self._state, self._params = cand_state, cand_params
                        self._fbc_last_step_valid = None
                    self.aux["grad"] = af2_padding.crop_seq_tree(upd_grad, real_b)
            elif can_fused:
                dev = jax_mod.devices()[0]
                if "seq" in self._params and not (
                    isinstance(self._params["seq"], jax_mod.Array)
                    and self._params["seq"].dtype == jnp_mod.float32
                ):
                    self._params["seq"] = jax_mod.device_put(
                        jnp_mod.asarray(self._params["seq"], dtype=jnp_mod.float32),
                        dev,
                    )
                grad_in = None
                if isinstance(self.aux, _LazyHostAuxDict):
                    grad_in = self.aux._peek_device_value("grad")
                if grad_in is None:
                    grad_in = self.aux["grad"]
                fused_step = get_jitted_opt_step(
                    opt_name,
                    norm_seq_grad=bool(self.opt["norm_seq_grad"]),
                    return_valid=guard_on,
                    cdu_mod=cdu,
                )
                step_out = fused_step(
                    self._state,
                    grad_in,
                    self._params,
                    cdu.np.float32(lr),
                )
                if len(step_out) == 4:
                    self._state, new_grad, self._params, step_valid = step_out
                else:
                    self._state, new_grad, self._params = step_out
                    step_valid = None
                self._fbc_last_step_valid = step_valid
                if isinstance(self.aux, _LazyHostAuxDict):
                    self.aux._set_deferred_value("grad", new_grad)
                else:
                    self.aux["grad"] = new_grad
            else:
                if guard_on:
                    raw_grad = self.aux["grad"]
                    grad_finite = _tree_all_isfinite(raw_grad, jax_mod, jnp_mod)
                    safe_grad = _zero_tree_if_invalid(grad_finite, raw_grad, jax_mod, jnp_mod)
                    self.aux["grad"] = safe_grad
                    if self.opt["norm_seq_grad"]:
                        self._norm_seq_grad()
                    old_state = self._state
                    old_params = dict(self._params) if isinstance(self._params, dict) else self._params
                    cand_state, upd_grad = self._optimizer(old_state, self.aux["grad"], old_params)
                    cand_params = jax_mod.tree_util.tree_map(
                        lambda x, g: x - lr * g, old_params, upd_grad
                    )
                    post_finite = _tree_all_isfinite((cand_params, cand_state, upd_grad), jax_mod, jnp_mod)
                    step_valid = grad_finite & post_finite
                    self._state = _select_tree_if_valid(step_valid, cand_state, old_state, jax_mod, jnp_mod)
                    self._params = _select_tree_if_valid(step_valid, cand_params, old_params, jax_mod, jnp_mod)
                    self.aux["grad"] = _zero_tree_if_invalid(step_valid, upd_grad, jax_mod, jnp_mod)
                    self._fbc_last_step_valid = step_valid
                else:
                    if self.opt["norm_seq_grad"]:
                        self._norm_seq_grad()
                    self._state, self.aux["grad"] = self._optimizer(
                        self._state, self.aux["grad"], self._params
                    )
                    self._params = jax_mod.tree_util.tree_map(
                        lambda x, g: x - lr * g, self._params, self.aux["grad"]
                    )
                    self._fbc_last_step_valid = None

            if guard_on and step_valid is not None and not bool(step_valid):
                if pre_prev_sync is not None and isinstance(getattr(self, "_inputs", None), dict):
                    self._inputs["prev"] = dict(pre_prev_sync) if isinstance(pre_prev_sync, dict) else pre_prev_sync
                self.aux = pre_aux_sync
                self._fbc_last_lazy_aux_ref = pre_lazy_ref_sync
                self._fbc_last_step_valid = False
                warnings.warn(
                    "Design step produced non-finite gradient or optimizer state; "
                    "freezing parameters/optimizer state and skipping invalid step publication.",
                    RuntimeWarning,
                )
                return
            pre_aux_sync = None
            pre_prev_sync = None

            recorded_log_len = len(self._tmp["log"])
            try:
                self._save_results(save_best=save_best, verbose=verbose)
            finally:
                if len(self._tmp["log"]) > recorded_log_len:
                    self._k += 1

        _fast_step._fbc_gpu_opt_step = True
        af_design._af_design.step = _fast_step

    # 4. 1-step async GPU pipelining across `design()` iterations (zero extra XLA compiles,
    #    exact schedule/RNG/log/best/telemetry parity via `self.step()`).
    if not getattr(af_design._af_design.design, "_fbc_async_design", False):
        def _fast_design(
            self,
            iters=100,
            soft=0.0,
            e_soft=None,
            temp=1.0,
            e_temp=None,
            hard=0.0,
            e_hard=None,
            step=1.0,
            e_step=None,
            dropout=True,
            opt=None,
            weights=None,
            num_recycles=None,
            ramp_recycles=False,
            num_models=None,
            sample_models=None,
            models=None,
            backprop=True,
            callback=None,
            save_best=False,
            verbose=1,
        ):
            self.set_opt(opt, dropout=dropout)
            self.set_weights(weights)
            m = {
                "soft": [soft, e_soft],
                "temp": [temp, e_temp],
                "hard": [hard, e_hard],
                "step": [step, e_step],
            }
            m = {k: [s, (s if e is None else e)] for k, (s, e) in m.items()}

            if ramp_recycles:
                if num_recycles is None:
                    num_recycles = self.opt["num_recycles"]
                m["num_recycles"] = [0, num_recycles]

            eff_num_models = self.opt.get("num_models", 1) if num_models is None else num_models
            can_pipeline = (
                iters > 1
                and bool(backprop)
                and callback is None
                and eff_num_models == 1
                and not (self._callbacks["design"]["pre"] or self._callbacks["design"]["post"])
                and getattr(self, "_fbc_opt_name", None) is not None
                and self._optimizer is getattr(self, "_fbc_cached_optimizer_fn", None)
                and getattr(self._norm_seq_grad, "_fbc_gpu_norm_seq_grad", False)
                and not (
                    self.protocol in ("fixbb", "partial")
                    or (self.protocol == "binder" and self._args.get("redesign", False))
                )
                and _async_step_pipeline_enabled()
            )

            prev_pipe = getattr(self, "_fbc_pipeline", None)
            pipe = (
                {"active": can_pipeline, "pending": None, "remaining": int(iters), "warned_nonfinite": False}
                if can_pipeline
                else None
            )
            if can_pipeline and isinstance(getattr(self, "aux", None), _LazyHostAuxDict):
                if (
                    _should_keep_heavy_aux(self)
                    or getattr(self.aux, "_fbc_returned_externally", False)
                    or sys.getrefcount(self.aux) > 2
                ):
                    self.aux._materialize_heavy_keys()
                else:
                    self.aux._release_heavy_device_refs()
            self._fbc_pipeline = pipe
            failed = False
            try:
                for i in range(iters):
                    for k, (s, e) in m.items():
                        if k == "temp":
                            self.set_opt({k: (e + (s - e) * (1 - (i + 1) / iters) ** 2)})
                        else:
                            v = s + (e - s) * ((i + 1) / iters)
                            if k == "step":
                                step = v
                            elif k == "num_recycles":
                                num_recycles = round(v)
                            else:
                                self.set_opt({k: v})

                    lr_scale = step * ((1 - self.opt["soft"]) + (self.opt["soft"] * self.opt["temp"]))
                    self.step(
                        lr_scale=lr_scale,
                        num_recycles=num_recycles,
                        num_models=num_models,
                        sample_models=sample_models,
                        models=models,
                        backprop=backprop,
                        callback=callback,
                        save_best=save_best,
                        verbose=verbose,
                    )
                    ee_hook = getattr(self, "_fbc_early_exit_hook", None)
                    if ee_hook is not None:
                        next_step = len(self._tmp.get("log", ())) + (
                            1 if (pipe is not None and pipe["pending"] is not None) else 0
                        )
                        if ee_hook.wants_checkpoint(next_step):
                            if pipe is not None and pipe["pending"] is not None:
                                _drain_pending_step(
                                    self, pipe, pipe["pending"], cdu, to_float, set_as_current=True
                                )
                                pipe["pending"] = None
                            ee_hook.check_step(self, len(self._tmp.get("log", ())))
            except BaseException:
                failed = True
                raise
            finally:
                try:
                    if pipe is not None and pipe["pending"] is not None:
                        pending_step = pipe["pending"]
                        pipe["pending"] = None
                        if not failed:
                            _drain_pending_step(
                                self, pipe, pending_step, cdu, to_float, set_as_current=True
                            )
                        else:
                            # Reconcile any already-dispatched prior step whose optimizer update
                            # already advanced self._params, without masking the active exception.
                            try:
                                _drain_pending_step(
                                    self, pipe, pending_step, cdu, to_float, set_as_current=True
                                )
                            except Exception:
                                pass
                finally:
                    self._fbc_pipeline = prev_pipe

        _fast_design._fbc_async_design = True
        af_design._af_design.design = _fast_design

    # 5. Fast shallow settings save in `predict()` (avoids recursive PyTree walk over static
    #    template batch tensors on every Stage 4 trial and validation fold).
    if not getattr(af_design._af_design.predict, "_fbc_fast_predict", False):
        def _fast_predict(
            self,
            seq=None,
            bias=None,
            num_models=None,
            num_recycles=None,
            models=None,
            sample_models=False,
            dropout=False,
            hard=True,
            soft=False,
            temp=1,
            return_aux=False,
            verbose=True,
            seed=None,
            **kwargs,
        ):
            def load_settings():
                if "save" in self._tmp:
                    [self.opt, self._args, self._params, self._inputs] = self._tmp.pop("save")

            def save_settings():
                load_settings()
                inp_saved = dict(self._inputs)
                if isinstance(inp_saved.get("prev"), dict):
                    inp_saved["prev"] = dict(inp_saved["prev"])
                self._tmp["save"] = [
                    copy_dict(self.opt),
                    dict(self._args),
                    dict(self._params),
                    inp_saved,
                ]

            save_settings()
            if seed is not None:
                self.set_seed(seed)
            if seq is not None:
                self.set_seq(seq=seq, bias=bias)
            self.set_opt(hard=hard, soft=soft, temp=temp, dropout=dropout, pssm_hard=True)
            self.set_args(shuffle_first=False)

            sg_pipe = getattr(self, "_fbc_sg_pipe", None)
            if (
                sg_pipe is not None
                and sg_pipe["active"]
                and return_aux
                and (not verbose)
                and kwargs.get("callback") is None
                and not (self._callbacks["design"]["pre"] or self._callbacks["design"]["post"])
                and not _should_keep_heavy_aux(self)
            ):
                m_nums = kwargs.get("model_nums")
                if m_nums is None:
                    m_nums = self._get_model_nums(num_models, sample_models, models)
                assert len(m_nums) > 0, "ERROR: no model params defined"
                if len(m_nums) == 1:
                    opt_snapshot = {
                        "hard": self.opt["hard"],
                        "soft": self.opt["soft"],
                        "temp": self.opt["temp"],
                    }
                    raw_aux = dict(
                        self._recycle(
                            self._model_params[m_nums[0]],
                            num_recycles=num_recycles,
                            backprop=False,
                        )
                    )
                    if not sg_pipe.get("is_last_iter", False):
                        for hk in HEAVY_UNREAD_AUX_KEYS:
                            raw_aux.pop(hk, None)
                    load_settings()
                    cur_seq = sg_pipe.get("cur_mut_seq", seq)
                    cur_tok = _PendingTrialToken(
                        raw_aux=raw_aux,
                        model_nums=m_nums,
                        opt_snapshot=opt_snapshot,
                        mut_seq=cdu.np.array(cur_seq, copy=True),
                    )
                    prev_tok = sg_pipe["pending"]
                    sg_pipe["pending"] = cur_tok
                    if prev_tok is not None:
                        _consume_sg_trial_token(sg_pipe, prev_tok)
                    return _SG_PIPE_HANDLED

            self.run(
                num_recycles=num_recycles,
                num_models=num_models,
                sample_models=sample_models,
                models=models,
                backprop=False,
                **kwargs,
            )
            if verbose:
                self._print_log("predict")

            load_settings()
            if return_aux:
                if isinstance(self.aux, _LazyHostAuxDict) and not getattr(self, "_fbc_internal_predict", False):
                    self.aux._fbc_returned_externally = True
                return self.aux

        _fast_predict._fbc_fast_predict = True
        af_design._af_design.predict = _fast_predict

    # 6. Item 2.4a: Streaming & 1-step GPU-pipelined semigreedy winner (O(1) trial
    #    retention, exact first-winner tie-breaking, skips losing trial log D2H, and
    #    eliminates per-iteration jnp.array -> np.array round-trip).
    if not getattr(af_design._af_design.design_semigreedy, "_fbc_streaming_semigreedy", False):
        def _fast_design_semigreedy(
            self,
            iters=100,
            tries=10,
            dropout=False,
            save_best=True,
            seq_logits=None,
            e_tries=None,
            **kwargs,
        ):
            np_mod = cdu.np
            if e_tries is None:
                e_tries = tries

            from . import af2_padding

            is_pad_design = af2_padding.is_padded_design_model(self)
            real_b = int(self._fbc_real_binder_len) if is_pad_design else None

            def _logical_bias():
                b_arr = self._inputs["bias"]
                return np_mod.asarray(b_arr[:real_b]) if is_pad_design else b_arr

            if hasattr(self, "aux"):
                seq = np_mod.asarray(self.aux["seq"]["logits"]).argmax(-1)
            else:
                p_seq = self._params["seq"][:, :real_b] if is_pad_design else self._params["seq"]
                seq = np_mod.asarray(p_seq + _logical_bias()).argmax(-1)

            if seq_logits is None:
                seq_logits = 0

            model_flags = {k: kwargs.pop(k, None) for k in ["num_models", "sample_models", "models"]}
            verbose = kwargs.pop("verbose", 1)

            self.predict(seq, return_aux=False, verbose=False, **model_flags, **kwargs)
            plddt = self.aux["plddt"]
            plddt = plddt[self._target_len:] if self.protocol == "binder" else plddt[:self._len]

            if verbose:
                print("Running semigreedy optimization...")

            can_sg_pipe = (
                _async_step_pipeline_enabled()
                and not _should_keep_heavy_aux(self)
                and kwargs.get("callback") is None
                and not (self._callbacks["design"]["pre"] or self._callbacks["design"]["post"])
                and not (
                    self.protocol in ("fixbb", "partial")
                    or (self.protocol == "binder" and self._args.get("redesign", False))
                )
            )

            for i in range(iters):
                model_nums = self._get_model_nums(**model_flags)
                num_tries = int(tries + (e_tries - tries) * ((i + 1) / iters))
                if num_tries <= 0:
                    raise ValueError("attempt to get argmin of an empty sequence")
                biased_logits = seq_logits + _logical_bias()

                best_loss = None
                best_aux = None
                best_seq = None
                use_pipe = can_sg_pipe and len(model_nums) == 1
                prev_sg_pipe = getattr(self, "_fbc_sg_pipe", None)
                prev_internal_predict = getattr(self, "_fbc_internal_predict", False)
                prev_internal_best_id = getattr(self, "_fbc_internal_best_id", None)
                sg_pipe = (
                    {
                        "active": True,
                        "pending": None,
                        "best_loss": None,
                        "best_token": None,
                        "is_last_iter": (i == iters - 1),
                    }
                    if use_pipe
                    else None
                )
                self._fbc_sg_pipe = sg_pipe
                self._fbc_internal_predict = True
                self._fbc_internal_best_id = None
                failed = False
                try:
                    for _t in range(num_tries):
                        cand_aux = None
                        mut_seq = self._mutate(seq=seq, plddt=plddt, logits=biased_logits)
                        if sg_pipe is not None:
                            sg_pipe["cur_mut_seq"] = mut_seq
                        cand_aux = self.predict(
                            seq=mut_seq,
                            return_aux=True,
                            model_nums=model_nums,
                            verbose=False,
                            **kwargs,
                        )
                        if cand_aux is _SG_PIPE_HANDLED:
                            continue
                        if sg_pipe is not None and sg_pipe["pending"] is not None:
                            _consume_sg_trial_token(sg_pipe, sg_pipe["pending"])
                            sg_pipe["pending"] = None
                        cand_loss = float(cand_aux["loss"])
                        if _is_better_argmin_loss(cand_loss, best_loss):
                            best_loss = cand_loss
                            best_aux = cand_aux
                            best_seq = np_mod.array(mut_seq, copy=True)
                            self._fbc_internal_best_id = id(best_aux)
                except BaseException:
                    failed = True
                    raise
                finally:
                    self._fbc_sg_pipe = prev_sg_pipe
                    self._fbc_internal_predict = prev_internal_predict
                    self._fbc_internal_best_id = prev_internal_best_id
                    if failed and sg_pipe is not None:
                        if sg_pipe["pending"] is not None:
                            sg_pipe["pending"].raw_aux.clear()
                            sg_pipe["pending"] = None
                        if sg_pipe["best_token"] is not None:
                            sg_pipe["best_token"].raw_aux.clear()
                            sg_pipe["best_token"] = None

                if sg_pipe is not None:
                    if sg_pipe["pending"] is not None:
                        _consume_sg_trial_token(sg_pipe, sg_pipe["pending"])
                        sg_pipe["pending"] = None
                    tok = sg_pipe["best_token"]
                    if tok is not None:
                        tok_loss = sg_pipe["best_loss"]
                        if _is_better_argmin_loss(tok_loss, best_loss):
                            prev_ref = getattr(self, "_fbc_last_lazy_aux_ref", None)
                            best_aux = _build_single_lazy_aux_and_log(
                                self,
                                tok.raw_aux,
                                model_nums=tok.model_nums,
                                opt_snapshot=tok.opt_snapshot,
                                cdu=cdu,
                                to_float_fn=to_float,
                            )
                            best_seq = tok.mut_seq
                            self.aux = best_aux
                            self._fbc_last_lazy_aux_ref = weakref.ref(best_aux)
                            if prev_ref is not None:
                                prev_aux = prev_ref()
                                if prev_aux is not None and prev_aux is not best_aux:
                                    prev_aux._materialize_heavy_keys()
                        else:
                            tok.raw_aux.clear()

                if best_aux is None:
                    raise ValueError("attempt to get argmin of an empty sequence")

                self.aux = best_aux
                seq = best_seq
                self.set_seq(seq=seq, bias=_logical_bias())
                self._save_results(save_best=save_best, verbose=verbose)

                plddt = best_aux["plddt"]
                plddt = plddt[self._target_len:] if self.protocol == "binder" else plddt[:self._len]
                self._k += 1

        _fast_design_semigreedy._fbc_streaming_semigreedy = True
        af_design._af_design.design_semigreedy = _fast_design_semigreedy

    return True
