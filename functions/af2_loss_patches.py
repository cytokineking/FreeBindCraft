# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

"""Lane A3 AF2 model/loss compilation hooks and static empty-extra-MSA seam.

Kept separate from ``functions/af2_graph_patches.py`` so that module stays
within its <= 350 LOC budget (``tests/test_af2_graph_patches.py``). Zero heavy
top-level imports.
"""
from __future__ import annotations


def _resolve_cdu(cdu_mod):
    if cdu_mod is not None:
        return cdu_mod
    from . import colabdesign_utils
    return colabdesign_utils


def prepare_static_empty_extra_msa_call(cdu_mod, model, inputs):
    """Evaluate static empty-extra-MSA eligibility and build call inputs + context manager.

    Returns ``(call_inputs, is_static_empty, context_manager)`` resolving all
    predicates dynamically via ``cdu_mod``.
    """
    cdu = _resolve_cdu(cdu_mod)
    from .af2_graph_patches import static_empty_extra_msa_context

    is_static_empty = cdu._should_use_static_empty_extra_msa(model, inputs)
    call_inputs = cdu._tag_static_empty_extra_msa_inputs(inputs, is_static_empty)
    return call_inputs, is_static_empty, static_empty_extra_msa_context(is_static_empty)


def install_model_loss_hooks(cdu_mod=None) -> bool:
    """Install idempotent ``mk_af_model._get_model`` and MPNN hooks for Lane A3.

    Attaches the lean ``prev``-only JIT entry point (``prev_fn``) so stopped
    recycles dead-code-eliminate unused PAE/distogram/pLDDT/masked_msa heads
    and losses without altering Haiku parameter paths or RNG streams.
    """
    cdu = _resolve_cdu(cdu_mod)
    from colabdesign.af import model as af_model_mod
    from . import mpnn_patches

    mpnn_patches.install_mpnn_hooks(cdu)

    if getattr(af_model_mod.mk_af_model._get_model, "_fbc_prev_fn_patched", False):
        return True

    orig_get_model = af_model_mod.mk_af_model._get_model

    def _get_model_with_prev_fn(self, cfg, callback=None):
        res = orig_get_model(self, cfg, callback=callback)
        if isinstance(res, dict) and "prev_fn" not in res:
            runner = res.get("runner")
            if runner is not None and callable(getattr(runner, "apply", None)):
                from . import ariax_formers_bridge

                raw_prev_fn = cdu._build_prev_only_callable(self, runner)
                res["prev_fn"] = ariax_formers_bridge.wrap_af2_jitted_callable(
                    raw_prev_fn,
                    cfg=getattr(runner, "config", cfg),
                    stopped_recycle=True,
                    jax_mod=cdu.jax,
                )
                res["_fbc_prev_fn_compiled"] = False
        return res

    _get_model_with_prev_fn._fbc_prev_fn_patched = True
    af_model_mod.mk_af_model._get_model = _get_model_with_prev_fn
    return True
