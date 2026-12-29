"""Metal execution selection and an observable, conservative memory preflight.

Admission combines a necessary score-buffer bound and an empirical working-set
estimate. The native runtime remains responsible for actual allocations and
pressure handling; the estimate is not a guarantee.
"""
import math
import os
import sys
import warnings

_GIB = 1024 ** 3
_TRUE_ENV_VALUES = frozenset({'1', 'true', 'yes', 'on'})
_FALSE_ENV_VALUES = frozenset({'0', 'false', 'no', 'off'})
_LEGACY_FALSE_ENV_VALUES = frozenset({'0', 'false', 'f', 'no', 'n', 'off'})

# Static zero-mask extra_msa_skip removes 5 opaque haiku_ln FFI barriers in
# extra_msa_stack, raising transient MLX complex-validation peak at N=406 BF16
# by ~3.53 GiB (5.91 -> 9.44 GiB JAX peak; 9.84 -> 13.27 GiB physical footprint;
# zero post-call leak). Guard automatic enablement on <= 36 GiB Macs or low
# available headroom unless explicitly forced via FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP
# or FREEBINDCRAFT_EXTRA_MSA_SKIP.
EXTRA_MSA_SKIP_MAX_CONSTRAINED_TOTAL_GIB = 36
EXTRA_MSA_SKIP_MAX_CONSTRAINED_TOTAL_BYTES = EXTRA_MSA_SKIP_MAX_CONSTRAINED_TOTAL_GIB * _GIB
EXTRA_MSA_SKIP_MIN_AVAILABLE_GIB = 20
EXTRA_MSA_SKIP_MIN_AVAILABLE_BYTES = EXTRA_MSA_SKIP_MIN_AVAILABLE_GIB * _GIB
EXTRA_MSA_SKIP_MIN_PROCESS_BUDGET_GIB = 24
EXTRA_MSA_SKIP_MIN_PROCESS_BUDGET_BYTES = EXTRA_MSA_SKIP_MIN_PROCESS_BUDGET_GIB * _GIB
EXTRA_MSA_SKIP_VALIDATION_OVERHEAD_406_GIB = 3.6
LARGE_N_NAX_MIN_TOTAL_GIB = 128
LARGE_N_NAX_MIN_TOTAL_BYTES = LARGE_N_NAX_MIN_TOTAL_GIB * _GIB
LARGE_N_FBC6_DESIGN_MIN_TOTAL_GIB = 36
LARGE_N_FBC6_DESIGN_MIN_TOTAL_BYTES = LARGE_N_FBC6_DESIGN_MIN_TOTAL_GIB * _GIB
LARGE_N_FBC6_1280_MIN_TOTAL_GIB = 128
LARGE_N_FBC6_1280_MIN_TOTAL_BYTES = LARGE_N_FBC6_1280_MIN_TOTAL_GIB * _GIB

# Piecewise linear-in-N^2 Flash design anchors for N <= 406 (GiB at BF16, H=4).
_FLASH_DESIGN_ANCHORS = (
    (0, 5.0),
    (146, 8.4),
    (256, 14.5),
    (406, 22.0),
)

# Piecewise linear-in-N^2 fbc6+ (caps & 0x40, O(N^2) dBias) BF16 H=4 design anchors (GiB).
# M5 Max verified ri_phys_footprint peaks: 640: 23.8, 768: 27.5, 896: 36.5, 1024: 38.5, 1280: 61.0 GiB.
# Uses >= 1.20x safety margin (integer GiB ceiling) above each measured peak.
_FLASH_DESIGN_ANCHORS_FBC6 = (
    (0, 5.0),
    (146, 8.4),
    (256, 14.5),
    (406, 22.0),
    (640, 29.0),
    (768, 33.0),
    (896, 44.0),
    (1024, 47.0),
    (1280, 74.0),
)

# Piecewise linear-in-N^2 fbc6+ forward-only validation anchors (GiB at BF16, H=4).
# M5 Max verified peaks: 640: 8.8, 1024: 10.9, 1280: 12.8 GiB (>= 1.20x margin, monotonic with N=406).
_FLASH_VAL_ANCHORS_FBC6 = (
    (406, 11.5),
    (640, 11.5),
    (1024, 13.5),
    (1280, 16.0),
)


def _parse_tri_state_env(name, environ=None):
    """Parse an optional override env var -> (value_or_none, is_invalid)."""
    env = os.environ if environ is None else environ
    raw = env.get(name)
    if raw is None or str(raw).strip() == '':
        return None, False
    norm = str(raw).strip().lower()
    if norm in _TRUE_ENV_VALUES:
        return True, False
    if norm in _FALSE_ENV_VALUES:
        return False, False
    return None, True


def resolve_metal_flash_selection(caps, env=None, *, flash_disabled_override=None):
    """Single pure-stdlib Metal Flash Attention capability and backend selector.

    Shared across the coordinator (`functions/design_workers.py`), worker runtime
    (`functions/metal_utils.py`), and installed ColabDesign preparation (`af/prep.py`).
    Matches native C++ (`flash_tri_attn.cc:EnvFlagDefault`) grammar verbatim for
    `METALJAX_FORCE_SIMDGROUP_FLASH` (only literal ``"1"`` forces simdgroup_matrix).
    """
    environ = os.environ if env is None else env
    c = 0 if caps is None else int(caps)
    has_nax = (c & 0x12) == 0x12
    has_r2_nax = (c & 0x1A) == 0x1A
    has_sg = (c & 0x30) == 0x30
    o2_dbias = (c & 0x40) != 0
    native_batched_ffi = (c & 0x80) != 0
    super_kernels = (c & 0x100) != 0
    wave5_kernels = (c & 0x200) != 0

    # Native C++ ForceSimdgroupFlash() checks literal getenv(...) == "1" only.
    force_sg = environ.get('METALJAX_FORCE_SIMDGROUP_FLASH') == '1'
    raw_sg_opt = environ.get('FREEBINDCRAFT_METAL_SIMDGROUP_FLASH')
    sg_env_opt = (
        raw_sg_opt is not None and str(raw_sg_opt).strip().lower() in _TRUE_ENV_VALUES
    )
    sg_opt_in = sg_env_opt or force_sg

    fast_k_val, _ = _parse_tri_state_env('FREEBINDCRAFT_METAL_FAST_KERNELS', environ)
    flash_attn_val, _ = _parse_tri_state_env('FREEBINDCRAFT_METAL_FLASH_ATTN', environ)
    qkvg_val, _ = _parse_tri_state_env('FREEBINDCRAFT_METAL_FLASH_QKVG', environ)

    enabled_by_env = (fast_k_val is not False) and (flash_attn_val is not False)
    if flash_disabled_override is not None:
        enabled_by_env = enabled_by_env and (not bool(flash_disabled_override))
    qkvg_enabled = (qkvg_val is not False)

    if not enabled_by_env:
        backend = 'none'
        has_flash = False
        r2_qkvg_eligible = False
        nax_qualified = False
        support_d16 = False
    elif force_sg and has_sg:
        backend = 'simdgroup'
        has_flash = True
        r2_qkvg_eligible = qkvg_enabled
        nax_qualified = False
        support_d16 = True
    elif has_nax:
        backend = 'nax'
        has_flash = True
        r2_qkvg_eligible = bool(has_r2_nax and qkvg_enabled)
        nax_qualified = bool(has_r2_nax and qkvg_enabled)
        support_d16 = r2_qkvg_eligible
    elif has_sg and sg_opt_in:
        backend = 'simdgroup'
        has_flash = True
        r2_qkvg_eligible = qkvg_enabled
        nax_qualified = False
        support_d16 = True
    else:
        backend = 'none'
        has_flash = False
        r2_qkvg_eligible = False
        nax_qualified = False
        support_d16 = False

    # Working-set Flash credit requires BOTH D=32 and D=16 coverage so TemplatePairStack
    # does not fall back to dense [N, 4, N, N] attention.
    flash_memory_credit = bool(has_flash and support_d16)
    return {
        'caps': c,
        'backend': backend,
        'eligible': has_flash,
        'has_flash': has_flash,
        'flash_memory_credit': flash_memory_credit,
        'nax_available': has_nax,
        'r2_nax_available': has_r2_nax,
        'simdgroup_available': has_sg,
        'simdgroup_opt_in': sg_opt_in,
        'force_simdgroup': force_sg,
        'qkvg_enabled': qkvg_enabled,
        'r2_qkvg_eligible': r2_qkvg_eligible,
        'support_d16': support_d16,
        'nax_qualified': nax_qualified,
        'o2_dbias': o2_dbias,
        'native_batched_ffi': native_batched_ffi,
        'super_kernels': super_kernels,
        'wave5_kernels': wave5_kernels,
    }


def _interpolate_anchors_n2(total_residues, anchors):
    """Piecewise linear-in-N^2 interpolation across calibrated (N, GiB) anchors."""
    n = max(0, int(total_residues))
    n2 = float(n * n)
    if n <= anchors[0][0]:
        return anchors[0][1]
    for (n0, y0), (n1, y1) in zip(anchors, anchors[1:]):
        if n <= n1:
            t = (n2 - float(n0 * n0)) / float(n1 * n1 - n0 * n0)
            return y0 + t * (y1 - y0)
    return anchors[-1][1]


def _interpolate_flash_design_gib(total_residues):
    """Piecewise linear-in-N^2 interpolation across calibrated N <= 406 Flash anchors."""
    return _interpolate_anchors_n2(total_residues, _FLASH_DESIGN_ANCHORS)


def _nax_large_n_design_gib(total_residues):
    """Recalibrated quadratic M5 NAX design working set for 406 < N <= 1024 (GiB)."""
    n = int(total_residues)
    return max(22.0, float(math.ceil(1.20 * (13.0 + 42.0 * ((n / 1024.0) ** 2)))))


def _is_nax_large_n_qualified(*, flash_attention, nax_qualified, element_bytes,
                              num_heads, rematerialization=True, recycle_mode='last',
                              total_bytes=None, co_tenants=1, o2_dbias=False,
                              total_residues=None):
    """Return True iff the workload qualifies for the calibrated M5 NAX large-N curve.

    Legacy fbc5 (``o2_dbias=False``):
      - verified NAX Flash Attention (`flash_attention` and `nax_qualified`)
      - BF16/FP16 (`element_bytes <= 2`) and `num_heads == 4`
      - `rematerialization=True` and `recycle_mode == 'last'`
      - 128 GiB+ unified memory (`total_bytes >= 128 GiB`), N <= 1024
      - solo worker (`co_tenants == 1`)

    fbc6+ O(N^2) dBias (``o2_dbias=True``):
      - same kernel/dtype/remat/recycle/solo invariants
      - 36 GiB+ unified memory for N <= 1024; 128 GiB+ unified memory for 1024 < N <= 1280
    """
    if not (flash_attention and nax_qualified):
        return False
    if int(element_bytes) > 2 or int(num_heads) != 4:
        return False
    if not (bool(rematerialization) and str(recycle_mode) == 'last'):
        return False
    if co_tenants is None or int(co_tenants) != 1:
        return False
    if total_bytes is None:
        return False
    tb = int(total_bytes)
    if bool(o2_dbias):
        if total_residues is not None and int(total_residues) > 1024:
            return int(total_residues) <= 1280 and tb >= LARGE_N_FBC6_1280_MIN_TOTAL_BYTES
        return tb >= LARGE_N_FBC6_DESIGN_MIN_TOTAL_BYTES
    if total_residues is not None and int(total_residues) > 1024:
        return False
    return tb >= LARGE_N_NAX_MIN_TOTAL_BYTES


def estimate_extra_msa_skip_validation_overhead_bytes(total_residues, element_bytes=2, num_heads=4):
    """Estimate transient MLX validation peak overhead from static extra_msa_skip.

    Calibrated to the measured +3.53 GiB JAX / +3.43 GiB physical-footprint spike
    on N=406 BF16 complex validation, scaling with pair area (N / 406)^2 and dtype/heads.
    """
    total_residues, element_bytes, num_heads = map(int, (total_residues, element_bytes, num_heads))
    if min(total_residues, element_bytes, num_heads) <= 0:
        raise ValueError('Positive residue, element and head sizes are required')
    ratio = total_residues / 406.0
    dtype_heads = max(1.0, (element_bytes / 2.0) * (num_heads / 4.0))
    return int(EXTRA_MSA_SKIP_VALIDATION_OVERHEAD_406_GIB * (ratio ** 2) * dtype_heads * _GIB)


def estimate_metal_design_working_set_bytes(total_residues, num_heads=4, element_bytes=2, *,
                                            flash_attention=False, nax_qualified=False,
                                            rematerialization=True, recycle_mode='last',
                                            total_bytes=None, co_tenants=1, o2_dbias=False):
    """Single canonical owner for Metal design working-set estimates (bytes).

    Shared directly by both installed `metal_execution_policy.py` and the
    multi-worker planner in `functions/design_workers.py`.
    """
    total_residues, num_heads, element_bytes = map(int, (total_residues, num_heads, element_bytes))
    if min(total_residues, num_heads, element_bytes) <= 0:
        raise ValueError('Positive residue, head and element sizes are required')
    r = total_residues / 406.0
    dtype_heads = max(1.0, (element_bytes / 2.0) * (num_heads / 4.0))
    cubic_bytes = int((6.0 + 24.0 * max(r ** 2, r ** 3) * dtype_heads) * _GIB)
    if not flash_attention:
        return cubic_bytes
    if total_residues <= 406:
        base_gib = _interpolate_flash_design_gib(total_residues)
        return int((5.0 + (base_gib - 5.0) * dtype_heads) * _GIB)
    o2_active = bool(o2_dbias)
    max_n = 1280 if o2_active else 1024
    if total_residues <= max_n and _is_nax_large_n_qualified(
        flash_attention=True,
        nax_qualified=nax_qualified,
        element_bytes=element_bytes,
        num_heads=num_heads,
        rematerialization=rematerialization,
        recycle_mode=recycle_mode,
        total_bytes=total_bytes,
        co_tenants=co_tenants,
        o2_dbias=o2_active,
        total_residues=total_residues,
    ):
        if o2_active:
            return int(_interpolate_anchors_n2(total_residues, _FLASH_DESIGN_ANCHORS_FBC6) * _GIB)
        return int(_nax_large_n_design_gib(total_residues) * _GIB)
    return cubic_bytes


def estimate_metal_validation_working_set_bytes(total_residues, num_heads=4, element_bytes=2, *,
                                                flash_attention=False, extra_msa_skip=False,
                                                nax_qualified=False, rematerialization=True,
                                                recycle_mode='last', total_bytes=None,
                                                co_tenants=1, o2_dbias=False):
    """Estimate forward-only Metal validation working set in bytes.

    Calibrated against M5 Max BF16 complex validation at N=146 (4.53 GiB phys)
    and N=406 (9.84 GiB phys without extra_msa_skip; 13.27 GiB phys with
    extra_msa_skip). On legacy fbc5 (``o2_dbias=False``), stays conservative at
    max(D_nax(N), V_quad(N)) for 406 < N <= 1024 on 128 GiB+ solo M5 NAX.
    On fbc6+ (``o2_dbias=True``), interpolates verified M5 Max validation peaks
    (640: 8.8 GiB, 1024: 10.9 GiB, 1280: 12.8 GiB) with >= 1.20x margin.
    """
    total_residues, num_heads, element_bytes = map(int, (total_residues, num_heads, element_bytes))
    if min(total_residues, num_heads, element_bytes) <= 0:
        raise ValueError('Positive residue, head and element sizes are required')
    r = total_residues / 406.0
    dtype_heads = max(1.0, (element_bytes / 2.0) * (num_heads / 4.0))
    skip_gib = (EXTRA_MSA_SKIP_VALIDATION_OVERHEAD_406_GIB * (r ** 2) * dtype_heads) if extra_msa_skip else 0.0
    cubic_bytes = int((4.5 + 12.0 * max(r ** 2, r ** 3) * dtype_heads + skip_gib) * _GIB)
    if not flash_attention:
        return cubic_bytes
    v_quad_bytes = int((3.5 + (3.5 * min(r, 1.0) + 4.5 * (r ** 2)) * dtype_heads + skip_gib) * _GIB)
    if total_residues <= 406:
        return v_quad_bytes
    o2_active = bool(o2_dbias)
    max_n = 1280 if o2_active else 1024
    if total_residues <= max_n and _is_nax_large_n_qualified(
        flash_attention=True,
        nax_qualified=nax_qualified,
        element_bytes=element_bytes,
        num_heads=num_heads,
        rematerialization=rematerialization,
        recycle_mode=recycle_mode,
        total_bytes=total_bytes,
        co_tenants=co_tenants,
        o2_dbias=o2_active,
        total_residues=total_residues,
    ):
        if o2_active:
            base_val_gib = _interpolate_anchors_n2(total_residues, _FLASH_VAL_ANCHORS_FBC6)
            return int((base_val_gib + skip_gib) * _GIB)
        d_nax_bytes = int(_nax_large_n_design_gib(total_residues) * _GIB)
        if extra_msa_skip:
            # Unmeasured large-N validation with extra_msa_skip enabled stays conservative
            # via ceil(1.20 * (3.5 + (8.0 + 3.6) * (N/406)^2)) -> ~93 GiB at N=1024.
            v_quad_skip_bytes = int(
                math.ceil(
                    1.20 * (3.5 + (8.0 + EXTRA_MSA_SKIP_VALIDATION_OVERHEAD_406_GIB) * (r ** 2) * dtype_heads)
                ) * _GIB
            )
            return max(d_nax_bytes, v_quad_bytes, v_quad_skip_bytes)
        return max(d_nax_bytes, v_quad_bytes)
    return cubic_bytes


def _parse_ceiling_mb_env(name, environ=None):
    env = os.environ if environ is None else environ
    value = env.get(name)
    try:
        mb = int(value) if value else 0
    except ValueError:
        return None
    return mb * 1024 ** 2 if mb > 0 else None


def _parse_co_tenants_env(environ=None):
    env = os.environ if environ is None else environ
    raw = env.get('BINDCRAFT_GPU_CO_TENANTS')
    if raw is None or str(raw).strip() == '':
        return 1
    try:
        return max(1, int(str(raw).strip()))
    except ValueError:
        return 1


def should_enable_metal_extra_msa_skip(*, total_bytes=None, available_bytes=None,
                                       system_claimed_bytes=None,
                                       system_ceiling_bytes=None,
                                       process_ceiling_bytes=None,
                                       environ=None):
    """Decide whether static zero-mask extra_msa_skip is safe to enable on Metal.

    Precedence:
      1. Explicit ``FREEBINDCRAFT_AF2_GRAPH_PATCHES=0`` disables all AF2 graph patches.
      2. Explicit ``FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP`` or ``FREEBINDCRAFT_EXTRA_MSA_SKIP``
         overrides automatic memory gating strictly for ``1/true/yes/on`` (force on) or
         ``0/false/no/off`` (force off). Misspelled values warn and fall back to policy
         rather than force-enabling on constrained hosts.
      3. Otherwise, require unified memory > 36 GiB, available memory and governor
         ceiling headroom >= 20 GiB, and process budget > 24 GiB so small Macs
         (16/24/32/36 GiB) or constrained hosts avoid the +3.5 GiB validation peak.
    """
    env = os.environ if environ is None else environ

    def _opt(val):
        return max(0, int(val)) if val is not None else None

    total_b = _opt(total_bytes)
    avail_b = _opt(available_bytes)
    claimed_b = _opt(system_claimed_bytes)
    sys_ceil_b = _opt(system_ceiling_bytes)
    proc_ceil_b = _opt(process_ceiling_bytes)
    if proc_ceil_b is None:
        proc_ceil_b = _parse_ceiling_mb_env('METALJAX_MEM_BUDGET_MB', env)
    if sys_ceil_b is None:
        sys_ceil_b = _parse_ceiling_mb_env('METALJAX_MEM_SYS_MB', env)
        if sys_ceil_b is None and total_b:
            sys_ceil_b = int(total_b * 0.75)

    details = {
        'allowed': False,
        'reason': '',
        'source': 'metal_memory_guard',
        'total_bytes': total_b,
        'available_bytes': avail_b,
        'system_claimed_bytes': claimed_b,
        'system_ceiling_bytes': sys_ceil_b,
        'process_ceiling_bytes': proc_ceil_b,
        'max_constrained_total_bytes': EXTRA_MSA_SKIP_MAX_CONSTRAINED_TOTAL_BYTES,
        'min_available_bytes': EXTRA_MSA_SKIP_MIN_AVAILABLE_BYTES,
        'min_process_budget_bytes': EXTRA_MSA_SKIP_MIN_PROCESS_BUDGET_BYTES,
    }

    raw_master = env.get('FREEBINDCRAFT_AF2_GRAPH_PATCHES')
    if raw_master is not None and str(raw_master).strip().lower() in _LEGACY_FALSE_ENV_VALUES:
        details.update(allowed=False, reason='af2_graph_patches_disabled',
                       source='FREEBINDCRAFT_AF2_GRAPH_PATCHES')
        return False, details

    for env_name in ('FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP', 'FREEBINDCRAFT_EXTRA_MSA_SKIP'):
        parsed, invalid = _parse_tri_state_env(env_name, env)
        if invalid:
            warnings.warn(
                f"Ignoring unrecognized {env_name}={env.get(env_name)!r}; expected one of "
                "1/true/yes/on or 0/false/no/off. Falling back to automatic Metal memory policy.",
                RuntimeWarning,
            )
            continue
        if parsed is not None:
            details.update(
                allowed=parsed,
                reason='explicit_env_forced' if parsed else 'explicit_env_disabled',
                source=env_name,
            )
            return parsed, details

    if total_b is None or total_b <= 0:
        details.update(allowed=False, reason='unknown_unified_memory')
        return False, details

    if total_b <= EXTRA_MSA_SKIP_MAX_CONSTRAINED_TOTAL_BYTES:
        details.update(allowed=False, reason='constrained_unified_memory')
        return False, details

    if proc_ceil_b is not None and proc_ceil_b <= EXTRA_MSA_SKIP_MIN_PROCESS_BUDGET_BYTES:
        details.update(allowed=False, reason='constrained_process_budget')
        return False, details

    if avail_b is None and (claimed_b is None or sys_ceil_b is None):
        details.update(allowed=False, reason='missing_live_memory_telemetry')
        return False, details

    if avail_b is not None and avail_b < EXTRA_MSA_SKIP_MIN_AVAILABLE_BYTES:
        details.update(allowed=False, reason='low_available_memory')
        return False, details

    if sys_ceil_b is not None and claimed_b is not None:
        ceiling_headroom = max(0, sys_ceil_b - claimed_b)
        details['system_ceiling_headroom_bytes'] = ceiling_headroom
        if ceiling_headroom < EXTRA_MSA_SKIP_MIN_AVAILABLE_BYTES:
            details.update(allowed=False, reason='low_system_ceiling_headroom')
            return False, details

    details.update(allowed=True, reason='sufficient_unified_memory')
    return True, details


def select_global_policy(global_config, total_residues, backend):
    """Apply the global policy before creating the model's final callables."""
    total_residues = int(total_residues)
    if total_residues <= 0:
        raise ValueError('The model must contain at least one residue')
    chunking = backend != 'metal' or os.environ.get('FREEBINDCRAFT_METAL_CHUNKING') == '1'
    desired = 4 if chunking and total_residues > 384 else None
    changed = global_config.subbatch_size != desired
    global_config.subbatch_size = desired
    return changed, {
        'backend': backend,
        'total_residues': total_residues,
        'global_subbatch_size': desired,
    }


def assess_metal_memory(total_residues, num_heads, element_bytes, *, total_bytes,
                        available_bytes, process_bytes=None, device_limit_bytes=None,
                        device_used_bytes=None, system_claimed_bytes=None,
                        system_ceiling_bytes=None, process_ceiling_bytes=None,
                        retained_model_bytes=None, nonreusable_process_bytes=None,
                        reclaimable_process_cache_bytes=None,
                        reclaimable_claimed_cache_bytes=None,
                        reported_device_cache_bytes=None,
                        rematerialization=True, recycles=None,
                        recycle_mode='last', model_kind=None,
                        flash_attention=False, extra_msa_skip=False,
                        validation_only=False, nax_qualified=False,
                        co_tenants=1, o2_dbias=False):
    """Estimate incremental headroom without counting retained memory twice.

    Process bytes are macOS physical footprint, not RSS. System claimed bytes
    use the native governor's wired + internal - purgeable + compressed metric.
    Retained and reclaimable arguments are *physical bytes already included* in
    the corresponding measurement, not logical tensor sizes or cache estimates.
    Unclassified process memory is never credited as reusable: if its unknown
    ownership is the only reason a limit might be exceeded, the answer is
    unknown and the live runtime governor makes the actual allocation decision.
    """
    total_residues, num_heads, element_bytes = map(int, (total_residues, num_heads, element_bytes))
    if min(total_residues, num_heads, element_bytes) <= 0:
        raise ValueError('Positive residue, head and element sizes are required')

    def optional_bytes(value):
        return max(0, int(value)) if value is not None else None

    total_bytes, available_bytes, process_bytes = map(optional_bytes, (total_bytes, available_bytes, process_bytes))
    device_limit_bytes, device_used_bytes = map(optional_bytes, (device_limit_bytes, device_used_bytes))
    system_claimed_bytes, system_ceiling_bytes, process_ceiling_bytes = map(
        optional_bytes, (system_claimed_bytes, system_ceiling_bytes, process_ceiling_bytes))
    retained_model_bytes = optional_bytes(retained_model_bytes)
    nonreusable_process_bytes = optional_bytes(nonreusable_process_bytes)
    reclaimable_process_cache_bytes = optional_bytes(reclaimable_process_cache_bytes)
    reclaimable_claimed_cache_bytes = optional_bytes(reclaimable_claimed_cache_bytes)
    reported_device_cache_bytes = optional_bytes(reported_device_cache_bytes)
    recycles = int(recycles) if recycles is not None else None
    co_tenants_val = max(1, int(co_tenants)) if co_tenants is not None else 1
    flash_active = bool(flash_attention)
    nax_qual = bool(nax_qualified and flash_active)
    o2_dbias_active = bool(o2_dbias and flash_active)
    extra_skip_active = bool(extra_msa_skip)
    val_only = bool(validation_only)

    if flash_active and val_only:
        # Forward-only FlashAttention never allocates backward dBpart; bound only
        # the O(N^2) forward output [N, N, H, 32] + FP32 L[N, H, N, 2] normalizer.
        score_bytes = total_residues * total_residues * num_heads * (32 * element_bytes + 8)
    elif o2_dbias_active:
        # fbc6+ (caps & 0x40) replaces cubic dBpart [ceil(N/4), H, N, N] with O(N^2) dBslab.
        score_bytes = total_residues * total_residues * num_heads * (32 * element_bytes + 16)
    elif flash_active:
        # Design Flash Triangle Attention eliminates dense [N, H, N, N] scores but
        # allocates legacy backward bias-gradient scratch [ceil(N/4), H, N, N].
        score_bytes = ((total_residues + 3) // 4) * num_heads * (total_residues ** 2) * element_bytes
    else:
        score_bytes = total_residues ** 3 * num_heads * element_bytes

    skip_overhead = (
        estimate_extra_msa_skip_validation_overhead_bytes(total_residues, element_bytes, num_heads)
        if extra_skip_active else 0
    )
    has_live_headroom_measurements = (
        available_bytes is not None
        and system_claimed_bytes is not None
        and system_ceiling_bytes is not None
    )
    max_large_n = 1280 if o2_dbias_active else 1024
    large_n_workload_qualified = (
        406 < total_residues <= max_large_n
        and _is_nax_large_n_qualified(
            flash_attention=flash_active,
            nax_qualified=nax_qual,
            element_bytes=element_bytes,
            num_heads=num_heads,
            rematerialization=rematerialization,
            recycle_mode=recycle_mode,
            total_bytes=total_bytes,
            co_tenants=co_tenants_val,
            o2_dbias=o2_dbias_active,
            total_residues=total_residues,
        )
    )
    # Single qualified decision controlling BOTH the reduced large-N working-set
    # envelope AND large_n_drift_cushion. Never activate large-N relaxation without BOTH
    # live headroom measurements (available_bytes and system_claimed_bytes + ceiling).
    large_n_nax_active = bool(large_n_workload_qualified and has_live_headroom_measurements)
    eff_nax_for_estimate = nax_qual if (total_residues <= 406 or large_n_nax_active) else False
    eff_o2_for_estimate = o2_dbias_active if (total_residues <= 406 or large_n_nax_active) else False
    val_estimate = estimate_metal_validation_working_set_bytes(
        total_residues, num_heads, element_bytes,
        flash_attention=flash_active,
        extra_msa_skip=extra_skip_active,
        nax_qualified=eff_nax_for_estimate,
        rematerialization=rematerialization,
        recycle_mode=recycle_mode,
        total_bytes=total_bytes,
        co_tenants=co_tenants_val,
        o2_dbias=eff_o2_for_estimate,
    )
    calibrated = bool(rematerialization) and recycle_mode == 'last'
    if val_only:
        estimate = val_estimate
    elif calibrated:
        estimate = estimate_metal_design_working_set_bytes(
            total_residues, num_heads, element_bytes,
            flash_attention=flash_active,
            nax_qualified=eff_nax_for_estimate,
            rematerialization=rematerialization,
            recycle_mode=recycle_mode,
            total_bytes=total_bytes,
            co_tenants=co_tenants_val,
            o2_dbias=eff_o2_for_estimate,
        )
        if extra_skip_active and not large_n_nax_active:
            estimate = max(estimate, val_estimate)
    else:
        estimate = None

    # Do not invent ownership or exceed the footprint measurement. Only the
    # supplied, physically verified subset is credited as retained model data.
    retained = min(process_bytes, retained_model_bytes or 0) if process_bytes is not None else 0
    remaining = max(0, process_bytes - retained) if process_bytes is not None else None
    nonreusable = min(remaining, nonreusable_process_bytes or 0) if remaining is not None else None
    remaining_after_live = max(0, remaining - nonreusable) if remaining is not None else None
    cache = min(remaining_after_live, reclaimable_process_cache_bytes or 0) if remaining_after_live is not None else 0
    unclassified = remaining_after_live - cache if remaining_after_live is not None else None
    claimed_cache = min(cache, reclaimable_claimed_cache_bytes or 0,
                        system_claimed_bytes or 0)
    reserve = max(2 * _GIB, min(8 * _GIB, total_bytes // 10)) if total_bytes else None
    # Hold back the existing drift cushion min(4 GiB, total/16) for new large-N NAX admissions.
    large_n_drift_cushion = (
        min(4 * _GIB, total_bytes // 16) if (large_n_nax_active and total_bytes) else 0
    )
    result = {
        'status': 'unknown', 'score_tensor_bytes': score_bytes,
        'total_bytes': total_bytes, 'available_bytes': available_bytes,
        'process_footprint_bytes': process_bytes, 'system_claimed_bytes': system_claimed_bytes,
        'retained_model_footprint_bytes': retained_model_bytes,
        'credited_retained_model_bytes': retained,
        'known_nonreusable_process_bytes': nonreusable_process_bytes,
        'reclaimable_process_cache_bytes': reclaimable_process_cache_bytes,
        'reclaimable_claimed_cache_bytes': reclaimable_claimed_cache_bytes,
        'unclassified_process_footprint_bytes': unclassified,
        'reported_device_cache_bytes': reported_device_cache_bytes,
        'device_limit_bytes': device_limit_bytes, 'device_used_bytes': device_used_bytes,
        'system_ceiling_bytes': system_ceiling_bytes,
        'process_ceiling_bytes': process_ceiling_bytes,
        'estimated_working_set_bytes': estimate,
        'estimated_validation_working_set_bytes': val_estimate,
        'extra_msa_skip_validation_overhead_bytes': skip_overhead,
        'reserved_headroom_bytes': reserve,
        'large_n_drift_cushion_bytes': large_n_drift_cushion,
        'rematerialization': bool(rematerialization), 'recycles': recycles,
        'recycle_mode': str(recycle_mode), 'model_kind': model_kind,
        'flash_attention': flash_active,
        'nax_qualified': nax_qual,
        'o2_dbias': o2_dbias_active,
        'large_n_nax_active': large_n_nax_active,
        'co_tenants': co_tenants_val,
        'extra_msa_skip': extra_skip_active,
        'validation_only': val_only,
        'measured_reference': (
            (
                {'residues': 1280, 'peak_process_footprint_gib': 12.8,
                 'runtime': 'metaljax 0.11.9+fbc6+',
                 'note': 'M5 Max BF16 complex validation with O(N^2) dBias Flash (640: 8.8, 1024: 10.9, 1280: 12.8 GiB); not a memory guarantee'}
                if val_only else
                {'residues': 1280, 'peak_process_footprint_gib': 61.0,
                 'runtime': 'metaljax 0.11.9+fbc6+',
                 'note': 'M5 Max BF16 multimer design with O(N^2) dBias Flash (640: 23.8, 768: 27.5, 896: 36.5, 1024: 38.5, 1280: 61.0 GiB); not a memory guarantee'}
            )
            if o2_dbias_active and total_residues > 406 else
            (
                {'residues': 406, 'peak_process_footprint_gib': 13.27,
                 'runtime': 'metaljax 0.11.9+fbc4',
                 'note': 'M5 Max BF16 complex validation with Flash Attention and extra_msa_skip; not a memory guarantee'}
                if extra_skip_active else
                {'residues': 406, 'peak_process_footprint_gib': 9.84,
                 'runtime': 'metaljax 0.11.9+fbc4',
                 'note': 'M5 Max BF16 complex validation with Flash Attention; not a memory guarantee'}
            )
            if val_only and flash_active else
            {'residues': 406, 'peak_process_footprint_gib': 19.22,
             'runtime': 'metaljax 0.11.9+fbc4',
             'note': 'M5 Max BF16 multimer with NAX Flash Triangle Attention; not a memory guarantee'}
            if flash_active else
            {'residues': 406, 'peak_process_footprint_gib': 27.48,
             'runtime': 'metaljax 0.11.9+fbc3',
             'note': 'Two processes, one BF16 multimer fixture on M5; not a memory guarantee'}
        ),
        'note': ('The estimate includes a safety margin and is not a guarantee; '
                 'the native runtime guards remain authoritative.'),
    }
    if total_bytes and reserve is not None and score_bytes > max(0, total_bytes - reserve):
        raise MemoryError(f'Unchunked Metal attention needs at least {score_bytes / _GIB:.2f} GiB '
                          'for one score/scratch tensor, exceeding physical memory after system headroom; '
                          'set FREEBINDCRAFT_METAL_CHUNKING=1, reduce the target size, or use a larger-memory host.')
    if device_limit_bytes and score_bytes > device_limit_bytes:
        raise MemoryError(f'Unchunked Metal attention needs at least {score_bytes / _GIB:.2f} GiB '
                          f'for one score/scratch tensor, exceeding the {device_limit_bytes / _GIB:.2f} GiB '
                          'device limit; set FREEBINDCRAFT_METAL_CHUNKING=1, reduce the target size, or use a larger-memory host.')
    if process_ceiling_bytes and score_bytes > process_ceiling_bytes:
        raise MemoryError('One unchunked Metal score/scratch tensor exceeds the configured process limit; '
                          'set FREEBINDCRAFT_METAL_CHUNKING=1, reduce the target size, or use a larger-memory host.')

    # The total process estimate and per-device allocation limit are different
    # metrics. Do not compare the former against device remaining capacity.
    # A free-device comparison can be inconclusive when buffers may be reused.
    uncertain = []
    if device_limit_bytes and device_used_bytes is not None:
        if score_bytes > max(0, device_limit_bytes - device_used_bytes):
            uncertain.append('device buffers may already include reusable storage')
    if estimate is None:
        result['note'] = ('Whole-model peak is uncalibrated for this rematerialization '
                          'or recycle mode; native runtime guards remain authoritative.')
        result['uncertainty'] = uncertain
        return result

    # A known retained allocation overlaps the estimate; all other current
    # footprint remains additive unless separately proven reclaimable. The
    # optimistic bound below is used only to distinguish refusal from unknown,
    # never to claim that unclassified memory will actually be available.
    upper_extra = max(0, estimate - retained)
    possible_overlap = min(upper_extra, unclassified) if unclassified is not None else upper_extra
    constraints = []
    if available_bytes is not None and reserve is not None:
        constraints.append((
            'system headroom',
            available_bytes - reserve - large_n_drift_cushion,
            0,
            upper_extra,
            possible_overlap,
        ))
    if system_ceiling_bytes:
        if system_claimed_bytes is None:
            uncertain.append('system claimed memory is unavailable')
        else:
            system_retained = min(retained, system_claimed_bytes)
            system_extra = max(0, estimate - system_retained)
            system_unknown = (min(unclassified, max(0, system_claimed_bytes - system_retained))
                              if unclassified is not None else system_extra)
            constraints.append((
                'system claimed-memory limit',
                system_ceiling_bytes - system_claimed_bytes - large_n_drift_cushion,
                claimed_cache,
                system_extra,
                min(system_extra, system_unknown),
            ))
    if process_ceiling_bytes:
        if process_bytes is None:
            uncertain.append('process physical footprint is unavailable')
        else:
            constraints.append(('process physical-footprint limit',
                                process_ceiling_bytes - process_bytes, cache, upper_extra, possible_overlap))
    if total_residues > 406:
        if total_bytes is None:
            uncertain.append('total unified memory is unavailable for large-N admission')
        if available_bytes is None:
            uncertain.append('available memory is unavailable for large-N admission')
        if system_ceiling_bytes is None:
            uncertain.append('system claimed-memory limit is unavailable for large-N admission')
        if system_claimed_bytes is None and 'system claimed memory is unavailable' not in uncertain:
            uncertain.append('system claimed memory is unavailable')
    if not constraints:
        uncertain.append('no comparable memory headroom is available')
    headrooms = []
    violations = []
    for label, headroom, confirmed_cache, required, unknown_overlap in constraints:
        extra = required - confirmed_cache
        optimistic = extra - min(required, unknown_overlap)
        headrooms.append(headroom)
        if optimistic > headroom:
            violations.append((label, optimistic, headroom))
        elif extra > headroom:
            uncertain.append(label + ' depends on unclassified live allocations or cache')
    result['estimated_additional_bytes'] = upper_extra
    result['possible_unclassified_overlap_bytes'] = possible_overlap
    result['projected_process_footprint_bytes'] = (
        process_bytes + upper_extra - cache if process_bytes is not None else None)
    result['projected_system_claimed_bytes'] = (
        system_claimed_bytes + max(0, estimate - min(retained, system_claimed_bytes)) - claimed_cache
        if system_claimed_bytes is not None else None)
    if headrooms:
        result['usable_bytes'] = max(0, min(headrooms))
    result['uncertainty'] = uncertain
    if violations:
        label, needed, headroom = violations[0]
        raise MemoryError(f'The estimated unchunked Metal working set is {estimate / _GIB:.2f} GiB; '
                          f'at least {max(0, needed) / _GIB:.2f} GiB of additional headroom is estimated '
                          f'but {label} has {max(0, headroom) / _GIB:.2f} GiB. This estimate includes a '
                          'safety margin and is not a guarantee; set FREEBINDCRAFT_METAL_CHUNKING=1, '
                          'reduce the target size, or use a larger-memory host.')
    result['status'] = 'unknown' if uncertain else 'admitted'
    return result


def _process_physical_footprint():
    """Return the same process physical-footprint metric used by MetalJAX."""
    import ctypes
    if sys.platform != 'darwin':
        return None
    class RusageInfoV4(ctypes.Structure):
        _fields_ = [('ri_uuid', ctypes.c_uint8 * 16)] + [
            ('ri_' + name, ctypes.c_uint64) for name in (
                'user_time system_time pkg_idle_wkups interrupt_wkups pageins '
                'wired_size resident_size phys_footprint proc_start_abstime proc_exit_abstime '
                'child_user_time child_system_time child_pkg_idle_wkups child_interrupt_wkups '
                'child_pageins child_elapsed_abstime diskio_bytesread diskio_byteswritten '
                'cpu_time_qos_default cpu_time_qos_maintenance cpu_time_qos_background '
                'cpu_time_qos_utility cpu_time_qos_legacy cpu_time_qos_user_initiated '
                'cpu_time_qos_user_interactive billed_system_time serviced_system_time '
                'logical_writes lifetime_max_phys_footprint instructions cycles billed_energy '
                'serviced_energy interval_max_phys_footprint runnable_time').split()]
    try:
        lib = ctypes.CDLL('/usr/lib/libproc.dylib', use_errno=True)
        lib.proc_pid_rusage.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_void_p]
        lib.proc_pid_rusage.restype = ctypes.c_int
        usage = RusageInfoV4()
        if lib.proc_pid_rusage(os.getpid(), 4, ctypes.byref(usage)) == 0:
            return int(usage.ri_phys_footprint)
    except (OSError, AttributeError):
        pass
    return None


def _system_claimed_memory_host_statistics64():
    """Fast ctypes host_statistics64 path matching MetalJAX's claimed-memory formula."""
    import ctypes
    import ctypes.util
    if sys.platform != 'darwin':
        return None

    class _VmStatistics64Rev1(ctypes.Structure):
        _fields_ = [
            ('free_count', ctypes.c_uint32),
            ('active_count', ctypes.c_uint32),
            ('inactive_count', ctypes.c_uint32),
            ('wire_count', ctypes.c_uint32),
            ('zero_fill_count', ctypes.c_uint64),
            ('reactivations', ctypes.c_uint64),
            ('pageins', ctypes.c_uint64),
            ('pageouts', ctypes.c_uint64),
            ('faults', ctypes.c_uint64),
            ('cow_faults', ctypes.c_uint64),
            ('lookups', ctypes.c_uint64),
            ('hits', ctypes.c_uint64),
            ('purges', ctypes.c_uint64),
            ('purgeable_count', ctypes.c_uint32),
            ('speculative_count', ctypes.c_uint32),
            ('decompressions', ctypes.c_uint64),
            ('compressions', ctypes.c_uint64),
            ('swapins', ctypes.c_uint64),
            ('swapouts', ctypes.c_uint64),
            ('compressor_page_count', ctypes.c_uint32),
            ('throttled_count', ctypes.c_uint32),
            ('external_page_count', ctypes.c_uint32),
            ('internal_page_count', ctypes.c_uint32),
            ('total_uncompressed_pages_in_compressor', ctypes.c_uint64),
        ]

    libc = None
    host = None
    try:
        lib_name = ctypes.util.find_library('c')
        libc = ctypes.CDLL(lib_name) if lib_name else ctypes.CDLL(None)
        mach_host_self = libc.mach_host_self
        mach_host_self.argtypes = []
        mach_host_self.restype = ctypes.c_uint32

        host_page_size = libc.host_page_size
        host_page_size.argtypes = [ctypes.c_uint32, ctypes.POINTER(ctypes.c_size_t)]
        host_page_size.restype = ctypes.c_int

        host_statistics64 = libc.host_statistics64
        host_statistics64.argtypes = [
            ctypes.c_uint32, ctypes.c_int, ctypes.c_void_p, ctypes.POINTER(ctypes.c_uint32),
        ]
        host_statistics64.restype = ctypes.c_int

        host = mach_host_self()
        page_sz = ctypes.c_size_t(0)
        if host_page_size(host, ctypes.byref(page_sz)) != 0 or page_sz.value == 0:
            page = 16384
        else:
            page = int(page_sz.value)
        vm = _VmStatistics64Rev1()
        count = ctypes.c_uint32(ctypes.sizeof(vm) // ctypes.sizeof(ctypes.c_int32))
        if host_statistics64(host, 4, ctypes.byref(vm), ctypes.byref(count)) != 0:
            return None
        return page * (
            int(vm.wire_count)
            + max(0, int(vm.internal_page_count) - int(vm.purgeable_count))
            + int(vm.compressor_page_count)
        )
    except (AttributeError, OSError, ValueError):
        return None
    finally:
        if libc is not None and host:
            try:
                task_self = ctypes.c_uint32.in_dll(libc, 'mach_task_self_').value
                dealloc = libc.mach_port_deallocate
                dealloc.argtypes = [ctypes.c_uint32, ctypes.c_uint32]
                dealloc.restype = ctypes.c_int
                dealloc(task_self, host)
            except (AttributeError, ValueError, OSError):
                pass


def _system_claimed_memory():
    """Read MetalJAX's host_statistics64 claimed formula via ctypes with vm_stat fallback."""
    import re
    import subprocess
    if sys.platform != 'darwin':
        return None
    fast = _system_claimed_memory_host_statistics64()
    if fast is not None:
        return fast
    try:
        env = dict(os.environ, LC_ALL='C')
        output = subprocess.run(['/usr/bin/vm_stat'], check=True, capture_output=True,
                                text=True, timeout=3, env=env).stdout
        match = re.search(r'page size of (\d+) bytes', output)
        pages = {m.group(1): int(m.group(2)) for line in output.splitlines()
                 if (m := re.match(r'^([^:]+):\s*(\d+)\.', line))}
        names = ('Pages wired down', 'Anonymous pages', 'Pages purgeable',
                 'Pages occupied by compressor')
        if not match or not all(name in pages for name in names):
            return None
        return int(match.group(1)) * (pages[names[0]] + max(0, pages[names[1]] - pages[names[2]]) + pages[names[3]])
    except (OSError, subprocess.SubprocessError, ValueError):
        return None


def _verified_retained_model_pages(model_params):
    """Count only fully covered, resident, dirty anonymous model buffer pages.

    Called only for an already prepared model. JAX's Metal external reference
    may settle an array, so a first preparation never probes model buffers.
    Overlapping ranges are merged; incomplete pages and any failed queries
    receive no credit. This intentionally does not count a logical array size as
    a resident allocation or claim unrelated process memory as reusable.
    """
    import ctypes
    if model_params is None or sys.platform != 'darwin':
        return None, {'source': 'unavailable or first preparation'}
    try:
        import jax
        import numpy as np
        page = int(os.sysconf('SC_PAGE_SIZE'))
        lib = ctypes.CDLL(None, use_errno=True)
        task = ctypes.c_uint.in_dll(lib, 'mach_task_self_').value
        query = lib.mach_vm_page_range_query
        query.argtypes = [ctypes.c_uint, ctypes.c_uint64, ctypes.c_uint64,
                          ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint64)]
        query.restype = ctypes.c_int
    except (ImportError, AttributeError, OSError, ValueError):
        return None, {'source': 'resident-page query unavailable'}
    stack, seen, ranges, failures = [model_params], set(), [], 0
    checked = 0
    while stack:
        value = stack.pop()
        if id(value) in seen:
            continue
        seen.add(id(value))
        if isinstance(value, dict):
            stack.extend(value.values())
            continue
        if isinstance(value, (list, tuple)):
            stack.extend(value)
            continue
        try:
            if isinstance(value, np.ndarray):
                if not value.flags.owndata or not value.flags.c_contiguous or value.dtype.hasobject or isinstance(value, np.memmap):
                    continue
                ptr, size = int(value.ctypes.data), int(value.nbytes)
            elif isinstance(value, jax.Array):
                device = value.device
                if callable(device):
                    device = device()
                if getattr(device, 'platform', None) != 'metal' or not value.is_fully_addressable:
                    continue
                ptr, size = int(value.unsafe_buffer_pointer()), int(value.nbytes)
            else:
                continue
            checked += 1
            start = ((ptr + page - 1) // page) * page
            end = ((ptr + size) // page) * page
            if start < end:
                ranges.append((start, end))
        except (AttributeError, RuntimeError, ValueError, TypeError):
            failures += 1
    merged = []
    for start, end in sorted(ranges):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    good_pages = queried_pages = 0
    # Exclude pages that could belong to an external mapping or cache, or have
    # been paged out; only resident dirty private-like model pages are counted.
    excluded = 0x0002 | 0x0010 | 0x0020 | 0x0040 | 0x0080 | 0x0800
    for start, end in merged:
        while start < end:
            count = min((end - start) // page, 16384)
            flags = (ctypes.c_int * count)()
            returned = ctypes.c_uint64(count)
            if query(task, start, count * page, ctypes.addressof(flags), ctypes.byref(returned)) == 0:
                n = min(count, int(returned.value))
                queried_pages += n
                good_pages += sum((f & 0x0009) == 0x0009 and not (f & excluded) for f in flags[:n])
            else:
                failures += 1
            start += count * page
    return good_pages * page, {
        'source': 'resident dirty anonymous full pages of retained model buffers',
        'buffers_checked': checked, 'pages_queried': queried_pages,
        'pages_credited': good_pages, 'query_failures': failures,
    }


def _host_unified_memory_bytes():
    """Return (total_bytes, available_bytes) via psutil with stdlib sysconf fallback."""
    total, available = None, None
    try:
        import psutil
        memory = psutil.virtual_memory()
        total, available = int(memory.total), int(memory.available)
    except (ImportError, OSError, AttributeError, ValueError):
        pass
    if not total:
        try:
            pages = int(os.sysconf('SC_PHYS_PAGES'))
            page_size = int(os.sysconf('SC_PAGE_SIZE'))
            if pages > 0 and page_size > 0:
                total = pages * page_size
        except (OSError, ValueError, AttributeError):
            pass
    return total, available


def _active_extra_msa_skip_flag():
    """Inspect whether functions.af2_graph_patches currently has extra_msa_skip active."""
    mod = sys.modules.get('functions.af2_graph_patches')
    if mod is None:
        return False
    fn = getattr(mod, 'is_extra_msa_skip_active', None)
    try:
        return bool(fn()) if callable(fn) else False
    except Exception:
        return False


def resolve_prep_flash_flags(bfloat16, *, environ=None):
    """Resolve ``(flash_attention, nax_qualified)`` for af/prep.py memory preflight.

    Delegates capability and env parsing to `resolve_metal_flash_selection(...)` when
    `functions.metal_utils` exposes active capability metadata, and preserves failed
    startup probe dense reassessment (`verified is False -> (False, False)`).
    """
    if not bool(bfloat16):
        return False, False
    env = os.environ if environ is None else environ
    mu = sys.modules.get('functions.metal_utils')
    info = None
    if mu is not None:
        info_fn = getattr(mu, 'metal_effective_flash_info', None)
        if callable(info_fn):
            try:
                info = info_fn()
            except Exception:
                info = None
    if info is not None and (info.get('verified') is not None or info.get('eligible')):
        if info.get('verified') is False or not info.get('active'):
            return False, False
        if info.get('caps') is not None:
            sel = resolve_metal_flash_selection(info['caps'], env)
            eff_flash = bool(sel['flash_memory_credit'])
            eff_nax = bool(eff_flash and sel['nax_qualified'])
            return eff_flash, eff_nax
        eff_flash = bool(
            info['flash_memory_credit']
            if 'flash_memory_credit' in info
            else (info.get('r2_qkvg_eligible') or info.get('backend') == 'simdgroup')
        )
        eff_nax = bool(
            eff_flash
            and info.get('backend') == 'nax'
            and info.get('r2_qkvg_eligible')
        )
        return eff_flash, eff_nax
    # Fallback when functions.metal_utils is not loaded (e.g. standalone ColabDesign prep).
    try:
        from colabdesign.af.alphafold.model import modules as af_modules
        attn_patched = bool(getattr(getattr(af_modules, 'Attention', None), '_fbc_flash_patched', False))
    except Exception:
        attn_patched = False
    if not attn_patched:
        return False, False
    qkvg_val, _ = _parse_tri_state_env('FREEBINDCRAFT_METAL_FLASH_QKVG', env)
    return (qkvg_val is not False), False


def _resolve_runtime_flash_flags_with_o2(flash_attention, nax_qualified, o2_dbias=None, *, environ=None):
    """Reconcile caller Flash, NAX, and fbc6+ o2_dbias flags with metal_utils state."""
    env = os.environ if environ is None else environ
    mod = sys.modules.get('functions.metal_utils')
    info = None
    if mod is not None:
        fn = getattr(mod, 'metal_effective_flash_info', None)
        if callable(fn):
            try:
                info = fn()
            except Exception:
                info = None
    if info is not None and info.get('verified') is False:
        return False, False, False
    has_live_plugin_caps = (
        info is not None
        and info.get('caps') is not None
        and (info.get('verified') is True or info.get('eligible') or int(info['caps']) != 0)
    )
    sel = resolve_metal_flash_selection(info['caps'], env) if has_live_plugin_caps else None
    if flash_attention is None:
        if info is not None and info.get('active'):
            if sel is not None:
                eff_flash = bool(sel['flash_memory_credit'])
            else:
                eff_flash = bool(
                    info['flash_memory_credit']
                    if 'flash_memory_credit' in info
                    else (info.get('r2_qkvg_eligible') or info.get('backend') == 'simdgroup')
                )
        else:
            eff_flash = False
    else:
        eff_flash = bool(flash_attention)
        if eff_flash and sel is not None and not sel['flash_memory_credit']:
            eff_flash = False
    if not eff_flash:
        return False, False, False
    if nax_qualified is None:
        if info is not None and info.get('active'):
            if sel is not None:
                eff_nax = bool(sel['nax_qualified'])
            else:
                eff_nax = bool(
                    info.get('backend') == 'nax'
                    and info.get('r2_qkvg_eligible')
                )
        else:
            eff_nax = False
    else:
        eff_nax = bool(nax_qualified)
        if sel is not None and not sel['nax_qualified']:
            eff_nax = False
        elif info is not None and info.get('verified') is True and info.get('backend') != 'nax':
            eff_nax = False
    if o2_dbias is None:
        if info is not None and info.get('active'):
            if sel is not None:
                eff_o2 = bool(sel['o2_dbias'])
            else:
                eff_o2 = bool(info.get('o2_dbias', False))
        else:
            eff_o2 = False
    else:
        eff_o2 = bool(o2_dbias)
        if sel is not None and not sel['o2_dbias']:
            eff_o2 = False
    return eff_flash, eff_nax, eff_o2


def _resolve_runtime_flash_flags(flash_attention, nax_qualified, *, environ=None):
    """Reconcile caller Flash flags with functions.metal_utils verification/fallback state.

    If `enable_metal_flash_attention()` failed its startup probe (`verified is False`),
    force `flash_attention=False` and `nax_qualified=False` so preflight reassesses
    strictly with dense costs.
    """
    eff_flash, eff_nax, _eff_o2 = _resolve_runtime_flash_flags_with_o2(
        flash_attention, nax_qualified, o2_dbias=None, environ=environ,
    )
    return eff_flash, eff_nax


def current_metal_extra_msa_skip_policy(*, environ=None):
    """Evaluate the Metal extra_msa_skip memory guard against live host memory."""
    env = os.environ if environ is None else environ
    total, available = _host_unified_memory_bytes()
    claimed = _system_claimed_memory()
    return should_enable_metal_extra_msa_skip(
        total_bytes=total,
        available_bytes=available,
        system_claimed_bytes=claimed,
        environ=env,
    )


def current_metal_memory(total_residues, num_heads, element_bytes, *,
                         device_limit_bytes=None, device_used_bytes=None,
                         reported_device_cache_bytes=None, model_params=None,
                         rematerialization=True, recycles=None, recycle_mode='last', model_kind=None,
                         flash_attention=False, extra_msa_skip=None, validation_only=False,
                         nax_qualified=None, co_tenants=None, o2_dbias=None):
    # Probe retained pages before the memory samples, so any settling of model
    # arrays is included in the footprint and available-memory measurements.
    retained, evidence = _verified_retained_model_pages(model_params)
    total, available = _host_unified_memory_bytes()
    process, claimed = _process_physical_footprint(), _system_claimed_memory()

    system_ceiling = _parse_ceiling_mb_env('METALJAX_MEM_SYS_MB')
    if system_ceiling is None and total:
        # Mirror MetalJAX's native governor default ceiling (75% of physical RAM).
        system_ceiling = int(total * 0.75)

    extra_skip = _active_extra_msa_skip_flag() if extra_msa_skip is None else bool(extra_msa_skip)
    eff_flash, eff_nax, eff_o2 = _resolve_runtime_flash_flags_with_o2(
        flash_attention, nax_qualified, o2_dbias=o2_dbias,
    )
    eff_co_tenants = _parse_co_tenants_env() if co_tenants is None else max(1, int(co_tenants))

    result = assess_metal_memory(
        total_residues, num_heads, element_bytes, total_bytes=total,
        available_bytes=available, process_bytes=process, system_claimed_bytes=claimed,
        retained_model_bytes=retained, reported_device_cache_bytes=reported_device_cache_bytes,
        device_limit_bytes=device_limit_bytes, device_used_bytes=device_used_bytes,
        system_ceiling_bytes=system_ceiling,
        process_ceiling_bytes=_parse_ceiling_mb_env('METALJAX_MEM_BUDGET_MB'),
        rematerialization=rematerialization, recycles=recycles,
        recycle_mode=recycle_mode, model_kind=model_kind,
        flash_attention=eff_flash, extra_msa_skip=extra_skip,
        validation_only=validation_only, nax_qualified=eff_nax,
        co_tenants=eff_co_tenants, o2_dbias=eff_o2)
    result['retained_model_measurement'] = evidence
    return result
