# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Zero-dependency empirical trajectory early-exit classifier and physics guard.

Implements opt-in trajectory early exit (``--early-exit off|shadow|safe|balanced``)
using frozen 8-scalar linear dot-product models fit on 149,995 historical BindCraft
trajectories (126,148 4-stage miniprotein + 23,847 3-stage peptide, strict 5-fold
user-held-out OOF audited).

No runtime ML libraries (``sklearn``, ``scipy``, ``numpy``, ``jax``) are imported;
all feature standardization and probability cutoffs are algebraically folded into
raw-feature linear weights ``w`` and logit thresholds ``z_cut`` (verified at
0 / 149,995 decision mismatches against ``sklearn.linear_model.LogisticRegression``).
Safe to import from the pure-stdlib coordinator as well as design workers.
"""
from __future__ import annotations

import importlib.util
import json
import math
import os
import statistics
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

_CONTRACTS_MOD = None


def _get_contracts_mod():
    global _CONTRACTS_MOD
    if _CONTRACTS_MOD is not None:
        return _CONTRACTS_MOD
    existing = sys.modules.get("functions.contracts") or sys.modules.get("_bindcraft_contracts_ee")
    if existing is not None:
        _CONTRACTS_MOD = existing
        return _CONTRACTS_MOD
    contracts_path = Path(__file__).resolve().with_name("contracts.py")
    if contracts_path.is_file():
        spec = importlib.util.spec_from_file_location("_bindcraft_contracts_ee", contracts_path)
        if spec is not None and spec.loader is not None:
            mod = importlib.util.module_from_spec(spec)
            sys.modules[spec.name] = mod
            spec.loader.exec_module(mod)
            _CONTRACTS_MOD = mod
            return _CONTRACTS_MOD
    return None

VALID_EARLY_EXIT_MODES = ("off", "shadow", "safe", "balanced")
MODEL_VERSION = "early_exit_v1_8scalar_logistic_20261216"
QUANTIZATION_DECIMALS = 2

# Canonical feature orders (exact match with frozen weight vectors below).
STEP_FEATURES = (
    "cum_max_plddt",
    "cum_max_i_ptm",
    "cum_min_i_pae",
    "r5_med_plddt",
    "r5_med_i_ptm",
    "r5_med_i_pae",
    "r5_med_i_con",
    "r5_med_loss",
)
# Strictly causal pre-relax AF2 trajectory scalars (excludes post-relax traj_i_plddt).
PRE_MPNN_FEATURES = (
    "traj_plddt",
    "traj_i_ptm",
    "traj_i_pae",
)

# Frozen linear models (StandardScaler folded into raw weights + intercept;
# marginal-return cutoffs g * lambda_0 * mean_t_rem folded into logit thresholds).
FROZEN_MODELS: dict[str, dict[str, Any]] = {
    "4stage": {
        "lambda_0": 0.0005825421371581954,
        "gammas": {"standard": 0.28, "step_down": 0.13},
        "checkpoints": {
            35: {
                "features": STEP_FEATURES,
                "medians": (0.8, 0.55, 0.39, 0.73, 0.28, 0.56, 3.81, 5.97),
                "weights": (
                    5.74847076,
                    1.28395917,
                    -0.81991532,
                    1.65745819,
                    -0.81024665,
                    -0.51063317,
                    -0.23787958,
                    0.08904788,
                ),
                "intercept": -7.88956397,
                "mean_t_rem": 117.286422,
                "logit_cutoffs": {
                    "standard": -3.93713956,
                    "step_down": -4.71478904,
                },
            },
            50: {
                "features": STEP_FEATURES,
                "medians": (0.83, 0.67, 0.3, 0.72, 0.29, 0.56, 3.81, 5.97),
                "weights": (
                    8.95069554,
                    1.29114264,
                    -1.20473394,
                    1.56278859,
                    -0.08788767,
                    0.36627403,
                    -0.22231524,
                    0.04908756,
                ),
                "intercept": -11.31696957,
                "mean_t_rem": 102.469001,
                "logit_cutoffs": {
                    "standard": -4.07465924,
                    "step_down": -4.85097925,
                },
            },
            75: {
                "features": STEP_FEATURES,
                "medians": (0.9, 0.81, 0.19, 0.75, 0.32, 0.54, 3.73, 5.89),
                "weights": (
                    13.6453913,
                    3.38584581,
                    -1.39529392,
                    1.77889176,
                    0.17508011,
                    0.13030925,
                    -0.18838962,
                    0.08570823,
                ),
                "intercept": -18.342207,
                "mean_t_rem": 99.26887,
                "logit_cutoffs": {
                    "standard": -4.10691824,
                    "step_down": -4.88295176,
                },
            },
            90: {
                "features": STEP_FEATURES,
                "medians": (0.9, 0.81, 0.18, 0.83, 0.61, 0.33, 3.08, 4.97),
                "weights": (
                    12.79456158,
                    3.07226911,
                    -1.55382173,
                    3.79090521,
                    0.83042912,
                    0.53821278,
                    -0.19626962,
                    0.05244905,
                ),
                "intercept": -19.58408808,
                "mean_t_rem": 83.750315,
                "logit_cutoffs": {
                    "standard": -4.27947995,
                    "step_down": -5.05412728,
                },
            },
            "pre_mpnn": {
                "features": PRE_MPNN_FEATURES,
                "medians": (0.87, 0.77, 0.21),
                "weights": (8.46212359, 3.68925754, -1.27395636),
                "intercept": -11.61140162,
                "mean_t_rem": 61.684705,
                "logit_cutoffs": {
                    "standard": -4.58892625,
                    "step_down": -5.3616115,
                },
            },
        },
    },
    "3stage_peptide": {
        "lambda_0": 0.00021096942686490045,
        "gammas": {"standard": 0.13, "step_down": 0.07},
        "checkpoints": {
            35: {
                "features": STEP_FEATURES,
                "medians": (0.56, 0.52, 0.33, 0.49, 0.4, 0.41, 3.56, 4.27),
                "weights": (
                    4.69551696,
                    2.11276224,
                    -2.82138735,
                    4.65825447,
                    -2.16895442,
                    1.68554682,
                    -0.42673166,
                    0.36342655,
                ),
                "intercept": -9.66238994,
                "mean_t_rem": 123.227827,
                "logit_cutoffs": {
                    "standard": -5.68659789,
                    "step_down": -6.307201,
                },
            },
            50: {
                "features": STEP_FEATURES,
                "medians": (0.62, 0.61, 0.28, 0.53, 0.42, 0.4, 3.55, 4.23),
                "weights": (
                    4.67926872,
                    2.72742708,
                    -2.97389027,
                    7.50100476,
                    -2.89559379,
                    0.23272768,
                    -0.33620758,
                    0.42186536,
                ),
                "intercept": -12.32567423,
                "mean_t_rem": 109.231653,
                "logit_cutoffs": {
                    "standard": -5.80754699,
                    "step_down": -6.42797206,
                },
            },
            75: {
                "features": STEP_FEATURES,
                "medians": (0.66, 0.67, 0.25, 0.51, 0.39, 0.42, 3.61, 4.35),
                "weights": (
                    9.4044714,
                    1.6617218,
                    -3.58859315,
                    6.49500372,
                    -1.22384181,
                    0.28278419,
                    -0.23720229,
                    0.52900097,
                ),
                "intercept": -16.51589399,
                "mean_t_rem": 84.231653,
                "logit_cutoffs": {
                    "standard": -6.06813457,
                    "step_down": -6.68824189,
                },
            },
            90: {
                "features": STEP_FEATURES,
                "medians": (0.68, 0.68, 0.24, 0.54, 0.42, 0.4, 3.56, 4.22),
                "weights": (
                    11.4197326,
                    0.47085862,
                    -5.48619341,
                    5.21368987,
                    0.03238571,
                    0.56214899,
                    -0.16914958,
                    0.51671482,
                ),
                "intercept": -17.30011436,
                "mean_t_rem": 69.231653,
                "logit_cutoffs": {
                    "standard": -6.26465943,
                    "step_down": -6.88457627,
                },
            },
            "pre_mpnn": {
                "features": PRE_MPNN_FEATURES,
                "medians": (0.8, 0.77, 0.19),
                "weights": (11.34588632, -0.28449643, -4.39981524),
                "intercept": -10.82613994,
                "mean_t_rem": 37.606846,
                "logit_cutoffs": {
                    "standard": -6.87580011,
                    "step_down": -7.49531573,
                },
            },
        },
    },
}


class EarlyExitTriggered(Exception):
    """Internal control-flow signal raised when an active early-exit checkpoint triggers."""

    def __init__(self, checkpoint: int | str, logit: float, cutoff: float, mode: str, tier: str):
        self.checkpoint = checkpoint
        self.logit = float(logit)
        self.cutoff = float(cutoff)
        self.mode = str(mode)
        self.tier = str(tier)
        self.gate_name = (
            "EARLY_EXIT_PRE_MPNN"
            if checkpoint == "pre_mpnn"
            else f"EARLY_EXIT_T{int(checkpoint)}"
        )
        super().__init__(
            f"Early exit triggered at {self.gate_name} "
            f"(mode={mode}, tier={tier}, logit={logit:.3f} < cutoff={cutoff:.3f})"
        )


def resolve_early_exit_mode(cli_mode: str | None = None) -> str:
    """Resolve ``--early-exit`` CLI flag or ``BINDCRAFT_EARLY_EXIT`` env var (default: ``'safe'``)."""
    raw = cli_mode
    if raw is None or str(raw).strip() == "":
        raw = os.environ.get("BINDCRAFT_EARLY_EXIT", "")
    normalized = str(raw or "").strip().lower()
    if not normalized:
        return "safe"
    if normalized not in VALID_EARLY_EXIT_MODES:
        raise ValueError(
            f"Invalid early-exit mode {raw!r}; expected one of {VALID_EARLY_EXIT_MODES}"
        )
    return normalized


@dataclass(frozen=True)
class EarlyExitPolicy:
    """Resolved per-campaign early-exit policy after inspecting effective physics settings."""

    mode: str  # off | shadow | safe | balanced
    active: bool  # True when mode != off and config passed physics compatibility checks
    enforcing: bool  # True for safe/balanced when active (False for off/shadow/bypass)
    protocol_family: str | None  # "4stage" | "3stage_peptide" | None
    tier: str  # "off" | "bypass" | "standard" | "step_down"
    reason: str
    checkpoints: tuple[int | str, ...]
    protect_beta: bool  # Skip post-step-50 checks if stock step-50 beta detector fired
    model_version: str = MODEL_VERSION

    def describe(self) -> str:
        if self.mode == "off":
            return "Early exit: off"
        if not self.active:
            return f"Early exit: requested={self.mode} -> bypassed ({self.reason})"
        ckpts_txt = ",".join(str(c) for c in self.checkpoints)
        beta_txt = ", protect_beta=True" if self.protect_beta else ""
        return (
            f"Early exit: mode={self.mode} ({'shadow-only' if not self.enforcing else 'enforcing'}), "
            f"family={self.protocol_family}, tier={self.tier} ({self.reason}), "
            f"checkpoints=[{ckpts_txt}]{beta_txt}, model={self.model_version}"
        )


def _to_finite_float(val: Any) -> float | None:
    if val is None or isinstance(val, bool):
        return None
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(f):
        return None
    return f


def _has_active_filter_thresholds(filters: dict[str, Any] | None) -> bool:
    """Return True if at least one filter entry defines a non-None threshold.

    ``filters is None`` means the caller did not supply a filter dictionary and
    defers to the caller; an explicitly passed empty dict ``{}`` has zero active
    filters and returns ``False``. Delegates to ``contracts.has_active_filters``
    without importing ``functions.__init__`` so stdlib-only coordinator paths stay isolated.
    """
    if filters is None:
        return True
    if not isinstance(filters, dict) or not filters:
        return False
    c_mod = _get_contracts_mod()
    if c_mod is not None and hasattr(c_mod, "has_active_filters"):
        return bool(c_mod.has_active_filters(filters))
    for key, cfg in filters.items():
        if not isinstance(cfg, dict):
            continue
        if cfg.get("threshold") is not None:
            return True
        if str(key).endswith("InterfaceAAs"):
            for aa_cfg in cfg.values():
                if isinstance(aa_cfg, dict) and aa_cfg.get("threshold") is not None:
                    return True
    return False


def resolve_early_exit_policy(
    mode: str | None,
    advanced_settings: dict[str, Any] | None,
    *,
    bypass_gates: bool = False,
    filters: dict[str, Any] | None = None,
) -> EarlyExitPolicy:
    """Resolve effective early-exit policy from config physics keys (never preset filenames).

    Precedence (bypass always evaluated before step-down):
      1. ``mode == 'off'`` or ``bypass_gates=True`` -> inactive.
      2. Supported schedule / multimer / MPNN checks:
         - Requires ``design_algorithm in ('4stage', '3stage')``, ``soft_iterations == 75``,
           ``temporary_iterations == 45``, ``hard_iterations == 5``, ``enable_mpnn=True``,
           ``use_multimer_design=True``, ``random_helicity=False``, ``max_mpnn_sequences >= 2``,
           ``num_seqs >= 2``. (Automatically bypasses ``apple_silicon*small`` and custom schedules.)
      3. Physics bypass rules:
         - 4-stage with ``weights_helicity <= -1.0`` (``betasheet_*`` uses ``-2.0``; standard
           4-stage uses ``-0.3`` -> kept active!), OR
         - 3-stage peptide with ``mpnn_fix_interface is False`` (``peptide_3stage_multimer_mpnn*``;
           kept in bypass for v2.7.0 because hard historical peptide-MPNN campaigns lost 2/20
           hits in ``safe`` and 11/20 in ``balanced`` despite 137/137 Wave 1 retention on
           higher-hit-rate targets).
      4. Physics step-down rules (1 tier more conservative):
         - ``rm_template_seq_design is True`` (``*_flexible*``), OR
         - 4-stage with ``mpnn_fix_interface is False`` (``default_4stage_*_mpnn*``).
      5. Otherwise ``standard`` tier.
    """
    resolved_mode = resolve_early_exit_mode(mode)
    if resolved_mode == "off":
        return EarlyExitPolicy(
            mode="off",
            active=False,
            enforcing=False,
            protocol_family=None,
            tier="off",
            reason="disabled",
            checkpoints=(),
            protect_beta=False,
        )

    if bypass_gates:
        return EarlyExitPolicy(
            mode=resolved_mode,
            active=False,
            enforcing=False,
            protocol_family=None,
            tier="bypass",
            reason="benchmark_bypass_gates_active",
            checkpoints=(),
            protect_beta=False,
        )

    adv = advanced_settings if isinstance(advanced_settings, dict) else {}
    alg = str(adv.get("design_algorithm", "")).strip().lower()
    if alg == "4stage":
        family = "4stage"
    elif alg == "3stage":
        family = "3stage_peptide"
    else:
        return EarlyExitPolicy(
            mode=resolved_mode,
            active=False,
            enforcing=False,
            protocol_family=None,
            tier="bypass",
            reason=f"unsupported_algorithm:{alg or 'missing'}",
            checkpoints=(),
            protect_beta=False,
        )

    # Validate standard schedule & design/MPNN configuration (bypasses apple_silicon*small & custom schedules)
    soft_i = adv.get("soft_iterations")
    temp_i = adv.get("temporary_iterations")
    hard_i = adv.get("hard_iterations")
    if (soft_i, temp_i, hard_i) != (75, 45, 5):
        return EarlyExitPolicy(
            mode=resolved_mode,
            active=False,
            enforcing=False,
            protocol_family=family,
            tier="bypass",
            reason=f"nonstandard_schedule:{soft_i}/{temp_i}/{hard_i}",
            checkpoints=(),
            protect_beta=False,
        )
    if adv.get("enable_mpnn") is not True:
        return EarlyExitPolicy(
            mode=resolved_mode,
            active=False,
            enforcing=False,
            protocol_family=family,
            tier="bypass",
            reason="mpnn_disabled_or_unset",
            checkpoints=(),
            protect_beta=False,
        )
    if adv.get("use_multimer_design") is not True:
        return EarlyExitPolicy(
            mode=resolved_mode,
            active=False,
            enforcing=False,
            protocol_family=family,
            tier="bypass",
            reason="non_multimer_design",
            checkpoints=(),
            protect_beta=False,
        )
    if adv.get("sample_models") is not True:
        return EarlyExitPolicy(
            mode=resolved_mode,
            active=False,
            enforcing=False,
            protocol_family=family,
            tier="bypass",
            reason="sample_models_disabled",
            checkpoints=(),
            protect_beta=False,
        )
    if adv.get("num_recycles_design") != 1:
        return EarlyExitPolicy(
            mode=resolved_mode,
            active=False,
            enforcing=False,
            protocol_family=family,
            tier="bypass",
            reason=f"nonstandard_recycles:{adv.get('num_recycles_design')}",
            checkpoints=(),
            protect_beta=False,
        )
    if bool(adv.get("random_helicity", False)):
        return EarlyExitPolicy(
            mode=resolved_mode,
            active=False,
            enforcing=False,
            protocol_family=family,
            tier="bypass",
            reason="random_helicity_enabled",
            checkpoints=(),
            protect_beta=False,
        )
    max_mpnn = adv.get("max_mpnn_sequences")
    num_seqs = adv.get("num_seqs")
    if max_mpnn is None or num_seqs is None or int(max_mpnn) < 2 or int(num_seqs) < 2:
        return EarlyExitPolicy(
            mode=resolved_mode,
            active=False,
            enforcing=False,
            protocol_family=family,
            tier="bypass",
            reason=f"small_mpnn_budget:max_mpnn={max_mpnn},num_seqs={num_seqs}",
            checkpoints=(),
            protect_beta=False,
        )

    # Physics bypass checks (MUST run before step-down checks!)
    weights_hel = _to_finite_float(adv.get("weights_helicity"))
    if family == "4stage":
        if weights_hel is not None and weights_hel <= -1.0:
            return EarlyExitPolicy(
                mode=resolved_mode,
                active=False,
                enforcing=False,
                protocol_family=family,
                tier="bypass",
                reason=f"betasheet_helicity_weight:{weights_hel:g}",
                checkpoints=(),
                protect_beta=False,
            )
        if weights_hel is None or not (-0.5 <= weights_hel <= 0.0):
            return EarlyExitPolicy(
                mode=resolved_mode,
                active=False,
                enforcing=False,
                protocol_family=family,
                tier="bypass",
                reason=f"nonstandard_helicity_weight:{weights_hel}",
                checkpoints=(),
                protect_beta=False,
            )
        if adv.get("optimise_beta") is not True:
            return EarlyExitPolicy(
                mode=resolved_mode,
                active=False,
                enforcing=False,
                protocol_family=family,
                tier="bypass",
                reason="optimise_beta_disabled",
                checkpoints=(),
                protect_beta=False,
            )
        if (adv.get("optimise_beta_extra_soft", 0) or 0) != 0 or (adv.get("optimise_beta_extra_temp", 0) or 0) != 0:
            return EarlyExitPolicy(
                mode=resolved_mode,
                active=False,
                enforcing=False,
                protocol_family=family,
                tier="bypass",
                reason="custom_beta_stage_extension",
                checkpoints=(),
                protect_beta=False,
            )
    else:  # 3stage_peptide
        if adv.get("mpnn_fix_interface", True) is False:
            return EarlyExitPolicy(
                mode=resolved_mode,
                active=False,
                enforcing=False,
                protocol_family=family,
                tier="bypass",
                reason="peptide_interface_redesign",
                checkpoints=(),
                protect_beta=False,
            )
        if weights_hel is None or not (0.5 <= weights_hel <= 1.5):
            return EarlyExitPolicy(
                mode=resolved_mode,
                active=False,
                enforcing=False,
                protocol_family=family,
                tier="bypass",
                reason=f"nonstandard_peptide_helicity_weight:{weights_hel}",
                checkpoints=(),
                protect_beta=False,
            )

    if resolved_mode in ("safe", "balanced") and not _has_active_filter_thresholds(filters):
        return EarlyExitPolicy(
            mode=resolved_mode,
            active=False,
            enforcing=False,
            protocol_family=family,
            tier="bypass",
            reason="no_active_filters",
            checkpoints=(),
            protect_beta=False,
        )

    # Step-down rules
    mpnn_fix_iface = adv.get("mpnn_fix_interface", True)
    is_flexible = bool(adv.get("rm_template_seq_design", False))
    is_4s_mpnn = (family == "4stage") and (mpnn_fix_iface is False)
    if is_flexible and is_4s_mpnn:
        tier = "step_down"
        reason = "flexible_and_interface_redesign"
    elif is_flexible:
        tier = "step_down"
        reason = "flexible_target"
    elif is_4s_mpnn:
        tier = "step_down"
        reason = "interface_redesign"
    else:
        tier = "standard"
        reason = "standard_physics"

    # Mode-specific checkpoint schedule
    if resolved_mode == "safe":
        ckpts: tuple[int | str, ...] = (75,)
        protect_beta = family == "4stage"
        enforcing = True
    elif resolved_mode == "balanced":
        ckpts = (35, 50, 75, 90, "pre_mpnn")
        protect_beta = False
        enforcing = True
    else:  # shadow evaluates both safe and balanced read-only without stopping
        ckpts = (35, 50, 75, 90, "pre_mpnn")
        protect_beta = False
        enforcing = False

    return EarlyExitPolicy(
        mode=resolved_mode,
        active=True,
        enforcing=enforcing,
        protocol_family=family,
        tier=tier,
        reason=reason,
        checkpoints=ckpts,
        protect_beta=protect_beta,
    )


def _quantize(val: float) -> float:
    return round(val, QUANTIZATION_DECIMALS)


def extract_step_features(log_history: list[dict[str, Any]], step_num: int) -> list[float | None] | None:
    """Extract the 8 checkpoint features from ``af_model._tmp['log'][:step_num]``.

    Returns None if fewer than ``step_num`` entries exist or core pLDDT is unavailable.
    Applies 2-decimal quantization matching ColabDesign's printed scalar logs.
    """
    if not log_history or len(log_history) < step_num or step_num < 5:
        return None
    prefix = log_history[:step_num]
    plddts: list[float] = []
    iptms: list[float] = []
    ipaes: list[float] = []
    for entry in prefix:
        if not isinstance(entry, dict):
            continue
        v_plddt = _to_finite_float(entry.get("plddt"))
        if v_plddt is not None:
            plddts.append(_quantize(v_plddt))
        v_iptm = _to_finite_float(entry.get("i_ptm"))
        if v_iptm is not None:
            iptms.append(_quantize(v_iptm))
        v_ipae = _to_finite_float(entry.get("i_pae"))
        if v_ipae is not None:
            ipaes.append(_quantize(v_ipae))
    if not plddts:
        return None

    tail5 = prefix[max(0, step_num - 5):step_num]

    def _med(key: str) -> float | None:
        vals = []
        for entry in tail5:
            if isinstance(entry, dict):
                v = _to_finite_float(entry.get(key))
                if v is not None:
                    vals.append(_quantize(v))
        return float(statistics.median(vals)) if vals else None

    return [
        max(plddts),
        max(iptms) if iptms else None,
        min(ipaes) if ipaes else None,
        _med("plddt"),
        _med("i_ptm"),
        _med("i_pae"),
        _med("i_con"),
        _med("loss"),
    ]


def extract_pre_mpnn_features(trajectory_metrics: dict[str, Any]) -> list[float | None] | None:
    """Extract the 3 causal pre-relax AF2 trajectory features from ``trajectory_metrics``."""
    if not isinstance(trajectory_metrics, dict):
        return None
    p = _to_finite_float(trajectory_metrics.get("plddt"))
    if p is None:
        return None
    iptm = _to_finite_float(trajectory_metrics.get("i_ptm"))
    ipae = _to_finite_float(trajectory_metrics.get("i_pae"))
    return [
        _quantize(p),
        _quantize(iptm) if iptm is not None else None,
        _quantize(ipae) if ipae is not None else None,
    ]


def score_checkpoint(
    protocol_family: str,
    checkpoint: int | str,
    tier: str,
    features: list[float | None],
) -> tuple[bool, float, float]:
    """Evaluate frozen linear dot-product score at one checkpoint.

    Returns ``(should_exit, logit_score, logit_cutoff)``.
    Missing/non-finite entries are imputed with training-corpus medians; if the
    primary feature (``features[0]``, pLDDT) is missing, returns ``(False, nan, cutoff)``.
    """
    fam = FROZEN_MODELS.get(protocol_family)
    if fam is None:
        return False, float("nan"), float("nan")
    spec = fam["checkpoints"].get(checkpoint)
    if spec is None:
        return False, float("nan"), float("nan")
    cutoff = spec["logit_cutoffs"].get(tier)
    if cutoff is None:
        return False, float("nan"), float("nan")
    if not features or features[0] is None or not math.isfinite(float(features[0])):
        return False, float("nan"), float(cutoff)

    weights = spec["weights"]
    medians = spec["medians"]
    if len(features) != len(weights):
        return False, float("nan"), float(cutoff)

    z = float(spec["intercept"])
    for val, w, med in zip(features, weights, medians):
        x = med if (val is None or not math.isfinite(val)) else float(val)
        z += float(w) * x
    return (z < float(cutoff)), z, float(cutoff)


@dataclass
class EarlyExitController:
    """Per-trajectory stateful evaluator supporting ``safe``, ``balanced``, and ``shadow`` modes."""

    policy: EarlyExitPolicy
    design_name: str = ""
    beta_detected: bool = False
    checked_steps: set[int | str] = field(default_factory=set)
    evaluations: list[dict[str, Any]] = field(default_factory=list)
    triggered_event: dict[str, Any] | None = None
    # In shadow mode, track hypothetical first triggers for BOTH safe and balanced tiers
    shadow_safe_trigger: dict[str, Any] | None = None
    shadow_balanced_trigger: dict[str, Any] | None = None

    def set_beta_detected(self, detected: bool) -> None:
        self.beta_detected = bool(detected)

    def wants_checkpoint(self, step_num: int) -> bool:
        """Return True ONLY when the design loop should flush & check ``step_num`` live.

        Always returns False in ``off`` and ``shadow`` modes so shadow runs have ZERO
        pipeline flushes and bit-for-bit identical optimization behavior to stock runs.
        On 4-stage, Step 50 is evaluated explicitly right after stock ``initial_plddt``
        + ``optimise_beta`` so stock Step-50 failures are never misattributed.
        """
        if not self.policy.active or not self.policy.enforcing:
            return False
        if step_num in self.checked_steps:
            return False
        if self.policy.protocol_family == "4stage" and step_num == 50:
            return False
        return step_num in self.policy.checkpoints

    def _record_eval(
        self,
        checkpoint: int | str,
        should_exit: bool,
        logit: float,
        cutoff: float,
        *,
        skipped_reason: str | None = None,
        features: tuple[float, ...] | None = None,
        safe_would_exit: bool | None = None,
        balanced_would_exit: bool | None = None,
    ) -> dict[str, Any]:
        rec: dict[str, Any] = {
            "checkpoint": checkpoint,
            "should_exit": bool(should_exit),
            "logit": round(logit, 6) if math.isfinite(logit) else None,
            "cutoff": round(cutoff, 6) if math.isfinite(cutoff) else None,
            "margin": round(logit - cutoff, 6) if (math.isfinite(logit) and math.isfinite(cutoff)) else None,
            "beta_detected": bool(self.beta_detected),
            "skipped_reason": skipped_reason,
        }
        if self.policy.mode == "shadow":
            if features is not None:
                feat_names = PRE_MPNN_FEATURES if checkpoint == "pre_mpnn" else STEP_FEATURES
                rec["features"] = {
                    name: (round(float(val), 6) if math.isfinite(float(val)) else None)
                    for name, val in zip(feat_names, features)
                }
            if safe_would_exit is not None:
                rec["safe_would_exit"] = bool(safe_would_exit)
            if balanced_would_exit is not None:
                rec["balanced_would_exit"] = bool(balanced_would_exit)
        self.evaluations.append(rec)
        return rec

    def check_step(self, af_model: Any, step_num: int, *, force_allow_step50: bool = False) -> bool:
        """Evaluate step checkpoint ``step_num``; raises ``EarlyExitTriggered`` if enforcing and triggered."""
        if not self.policy.active or not self.policy.enforcing:
            return False
        if step_num in self.checked_steps:
            return False
        if step_num not in self.policy.checkpoints:
            return False
        if (
            self.policy.protocol_family == "4stage"
            and step_num == 50
            and not force_allow_step50
        ):
            return False

        self.checked_steps.add(step_num)
        if self.policy.protect_beta and self.beta_detected and step_num > 50:
            self._record_eval(step_num, False, float("nan"), float("nan"), skipped_reason="beta_protected")
            return False

        log_hist = getattr(af_model, "_tmp", {}).get("log", [])
        feats = extract_step_features(log_hist, step_num)
        if feats is None:
            self._record_eval(step_num, False, float("nan"), float("nan"), skipped_reason="missing_features")
            return False

        should_exit, z, cut = score_checkpoint(
            self.policy.protocol_family or "",
            step_num,
            self.policy.tier,
            feats,
        )
        rec = self._record_eval(step_num, should_exit, z, cut)
        if should_exit:
            self.triggered_event = rec
            raise EarlyExitTriggered(
                checkpoint=step_num,
                logit=z,
                cutoff=cut,
                mode=self.policy.mode,
                tier=self.policy.tier,
            )
        return False

    def check_pre_mpnn(self, trajectory_metrics: dict[str, Any]) -> dict[str, Any] | None:
        """Evaluate causal 3-scalar ``pre_mpnn`` checkpoint before starting-trajectory relaxation.

        Returns the triggered event dict if enforcing and triggered, else None.
        Also updates shadow evaluation if ``mode == 'shadow'``.
        """
        if not self.policy.active:
            return None
        if "pre_mpnn" in self.checked_steps:
            return None

        feats = extract_pre_mpnn_features(trajectory_metrics)
        if self.policy.mode == "shadow":
            self.checked_steps.add("pre_mpnn")
            if feats is not None:
                should_exit, z, cut = score_checkpoint(
                    self.policy.protocol_family or "",
                    "pre_mpnn",
                    self.policy.tier,
                    feats,
                )
                rec = self._record_eval(
                    "pre_mpnn",
                    should_exit,
                    z,
                    cut,
                    features=feats,
                    safe_would_exit=False,
                    balanced_would_exit=should_exit,
                )
                if should_exit and self.shadow_balanced_trigger is None:
                    self.shadow_balanced_trigger = rec
            return None

        if not self.policy.enforcing or "pre_mpnn" not in self.policy.checkpoints:
            return None
        self.checked_steps.add("pre_mpnn")
        if self.policy.protect_beta and self.beta_detected:
            self._record_eval("pre_mpnn", False, float("nan"), float("nan"), skipped_reason="beta_protected")
            return None
        if feats is None:
            self._record_eval("pre_mpnn", False, float("nan"), float("nan"), skipped_reason="missing_features")
            return None

        should_exit, z, cut = score_checkpoint(
            self.policy.protocol_family or "",
            "pre_mpnn",
            self.policy.tier,
            feats,
        )
        rec = self._record_eval("pre_mpnn", should_exit, z, cut)
        if should_exit:
            self.triggered_event = rec
            return rec
        return None

    def evaluate_shadow_from_log(
        self,
        log_history: list[dict[str, Any]],
        *,
        stock_s1_failed: bool = False,
    ) -> None:
        """Read-only post-design shadow pass computing BOTH safe and balanced hypothetical stops."""
        if not self.policy.active or self.policy.mode != "shadow":
            return
        fam = self.policy.protocol_family or ""
        n_steps = len(log_history) if log_history else 0

        # Evaluate 5-gate balanced checkpoints in causal order (mirroring enforcing precedence)
        for step_num in (35, 50, 75, 90):
            if step_num in self.checked_steps or n_steps < step_num:
                continue
            # On 4-stage, Step 50 only runs AFTER stock initial_plddt > 0.65 passes
            if fam == "4stage" and step_num == 50 and stock_s1_failed:
                continue
            self.checked_steps.add(step_num)
            feats = extract_step_features(log_history, step_num)
            if feats is None:
                continue
            should_exit, z, cut = score_checkpoint(fam, step_num, self.policy.tier, feats)
            safe_protected = (step_num == 75) and (fam == "4stage") and self.beta_detected
            safe_hit = (step_num == 75) and should_exit and (not safe_protected)
            rec = self._record_eval(
                step_num,
                should_exit,
                z,
                cut,
                skipped_reason=("beta_protected_safe" if (safe_protected and should_exit) else None),
                features=feats,
                safe_would_exit=safe_hit,
                balanced_would_exit=should_exit,
            )
            if should_exit and self.shadow_balanced_trigger is None:
                self.shadow_balanced_trigger = rec
            if safe_hit and self.shadow_safe_trigger is None:
                self.shadow_safe_trigger = rec

    def summary_dict(self) -> dict[str, Any]:
        return {
            "mode": self.policy.mode,
            "active": self.policy.active,
            "enforcing": self.policy.enforcing,
            "protocol_family": self.policy.protocol_family,
            "tier": self.policy.tier,
            "reason": self.policy.reason,
            "model_version": self.policy.model_version,
            "beta_detected": bool(self.beta_detected),
            "triggered": self.triggered_event,
            "shadow_safe_would_exit": self.shadow_safe_trigger is not None,
            "shadow_safe_trigger": self.shadow_safe_trigger,
            "shadow_balanced_would_exit": self.shadow_balanced_trigger is not None,
            "shadow_balanced_trigger": self.shadow_balanced_trigger,
            "n_checkpoints_evaluated": len(self.evaluations),
        }


def append_shadow_record(
    design_path: str,
    controller: EarlyExitController,
    *,
    actual_exit_gate: str,
    n_accepted: int = 0,
    best_accepted_iptm: float | None = None,
    length: int | None = None,
    seed: int | None = None,
    invocation_id: str | None = None,
) -> str | None:
    """Append one compact JSONL audit line for ``--early-exit shadow`` mode (best-effort)."""
    if not controller.policy.active or controller.policy.mode != "shadow":
        return None
    try:
        out_path = os.path.join(os.path.abspath(design_path), "early_exit_shadow.jsonl")
        rec = {
            "ts": round(time.time(), 3),
            "invocation_id": invocation_id,
            "design_name": controller.design_name,
            "length": length,
            "seed": seed,
            "actual_exit_gate": actual_exit_gate,
            "n_accepted": int(n_accepted),
            "best_accepted_iptm": best_accepted_iptm,
            **controller.summary_dict(),
            "evaluations": list(controller.evaluations),
        }
        line = json.dumps(rec, sort_keys=True) + "\n"
        fd = os.open(out_path, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
        try:
            os.write(fd, line.encode("utf-8"))
        finally:
            os.close(fd)
        return out_path
    except Exception:
        return None
