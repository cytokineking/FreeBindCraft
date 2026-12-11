# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""CPU-runnable unit tests for curated Track B Wave 1 Metal Python hardening.

Covers:
  1. MetalJAX capability bitmask hardening: `(caps & 0x30) == 0x30` required for
     portable M1-M4 `simdgroup_matrix` Flash Attention (bare `0x20` rejected),
     M1-M4 `caps=0x35` opt-in by default (`FREEBINDCRAFT_METAL_SIMDGROUP_FLASH=1`
     or `METALJAX_FORCE_SIMDGROUP_FLASH=1`, strict boolean parsing), M5 NAX
     `0x1f`/`0x3f` default-on, and structured `metal_effective_flash_info()`.
  2. Upgraded `_verify_metal_flash_attn` self-test (`B=5, N=17, H=2`, broadcast
     mask + fully masked row + nonzero pair bias, independent `Y/dQ/dK/dV/dGate/
     dGateBias/dBias` cosine & magnitude checks, separate `D=16` + `D=32` even
     when `use_r2=True`, and `(backend, dtype_override, use_r2, plugin_identity)`
     cache-key invalidation).
  3. Real nonzero-bias gradient execution through `_metal_flash_tri_attn` and
     `_metal_flash_tri_attn_qkvg` custom VJPs (no source-string inspection).
  4. Small-Mac `extra_msa_skip` guard wiring and misspelled
     `FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP` / `FREEBINDCRAFT_EXTRA_MSA_SKIP`
     override rejection.

Run strictly CPU-only:
  JAX_PLATFORMS=cpu python -m unittest tests/test_metal_wave1.py
"""
from __future__ import annotations

import os
import sys
import types
import unittest
from unittest.mock import patch
import warnings

import haiku as hk
import jax
import jax.numpy as jnp
import numpy as np

from colabdesign.af.alphafold.model import common_modules, config, modules
from functions import af2_graph_patches, metal_utils


def _cos_sim(a, b) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    denom = float(np.linalg.norm(af) * np.linalg.norm(bf))
    if denom == 0.0:
        return 1.0 if np.allclose(af, bf) else 0.0
    return float(np.dot(af, bf) / denom)


def _ref_flash_tri_attn(q, k, v, mask, nonbatched_bias):
    """Exact pure-JAX equivalent of metaljax_flash_tri_attn_{fwd,bwd}."""
    logits = jnp.clip(
        jnp.einsum("bqhc,bkhc->bhqk", q.astype(jnp.float32), k.astype(jnp.float32))
        + nonbatched_bias.astype(jnp.float32)[None, ...]
        + mask.astype(jnp.float32),
        -1e8,
        1e8,
    )
    weights = jax.nn.softmax(logits, axis=-1)
    out = jnp.einsum("bhqk,bkhc->bqhc", weights, v.astype(jnp.float32))
    return out.astype(q.dtype)


def _ref_flash_tri_attn_qkvg(qkvg, gb, mask, nonbatched_bias):
    """Exact pure-JAX equivalent of metaljax_flash_tri_attn_qkvg_{fwd,bwd}."""
    q, k, v, g = qkvg[:, :, 0], qkvg[:, :, 1], qkvg[:, :, 2], qkvg[:, :, 3]
    attn_out = _ref_flash_tri_attn(q, k, v, mask, nonbatched_bias)
    gate = jax.nn.sigmoid(g.astype(jnp.float32) + gb.astype(jnp.float32))
    return (attn_out.astype(jnp.float32) * gate).astype(qkvg.dtype)


def _make_fake_flash_ffi(*, corrupt_kind: str | None = None):
    """Pure-JAX drop-in for `jax.ffi.ffi_call` implementing all 4 Metal Flash FFI targets."""

    def _sep_fwd_math(q, k, v, m, b):
        logits = jnp.clip(
            jnp.einsum("bqhc,bkhc->bhqk", q.astype(jnp.float32), k.astype(jnp.float32))
            + b.astype(jnp.float32)[None, ...]
            + m.astype(jnp.float32),
            -1e8,
            1e8,
        )
        mx = jnp.max(logits, axis=-1, keepdims=True)
        ex = jnp.exp(logits - mx)
        sm = jnp.sum(ex, axis=-1, keepdims=True)
        y = jnp.einsum("bhqk,bkhc->bqhc", ex / sm, v.astype(jnp.float32)).astype(q.dtype)
        l_stat = jnp.concatenate([mx, 1.0 / sm], axis=-1).astype(jnp.float32)
        return y, l_stat

    def _sep_bwd_math(q, k, v, y, l_stat, g_out, m, b):
        del y, l_stat
        _, vjp_fn = jax.vjp(
            lambda qq, kk, vv, bb: _ref_flash_tri_attn(qq, kk, vv, m, bb).astype(jnp.float32),
            q.astype(jnp.float32),
            k.astype(jnp.float32),
            v.astype(jnp.float32),
            b.astype(jnp.float32),
        )
        dq, dk, dv, db = vjp_fn(g_out.astype(jnp.float32))
        if corrupt_kind == "zero_db":
            db = jnp.zeros_like(db)
        elif corrupt_kind == "scale_dq":
            dq = dq * 2.0
        elif corrupt_kind == "corrupt_sep_d16" and int(q.shape[-1]) == 16:
            dv = dv * 0.25
        return dq.astype(q.dtype), dk.astype(k.dtype), dv.astype(v.dtype), db.astype(b.dtype)

    def _qkvg_fwd_math(qkvg, gb, m, b):
        q, k, v, g = qkvg[:, :, 0], qkvg[:, :, 1], qkvg[:, :, 2], qkvg[:, :, 3]
        ao, l_stat = _sep_fwd_math(q, k, v, m, b)
        y = (ao.astype(jnp.float32) * jax.nn.sigmoid(g.astype(jnp.float32) + gb.astype(jnp.float32))).astype(qkvg.dtype)
        return y, l_stat

    def _qkvg_bwd_math(qkvg, gb, y, l_stat, g_out, m, b):
        del y, l_stat
        _, vjp_fn = jax.vjp(
            lambda x, bb: _ref_flash_tri_attn_qkvg(x, gb, m, bb).astype(jnp.float32),
            qkvg.astype(jnp.float32),
            b.astype(jnp.float32),
        )
        dqkvg, db = vjp_fn(g_out.astype(jnp.float32))
        if corrupt_kind == "zero_gate_grad":
            dqkvg = dqkvg.at[:, :, 3, :, :].set(0.0)
        elif corrupt_kind == "zero_db_qkvg":
            db = jnp.zeros_like(db)
        return dqkvg.astype(qkvg.dtype), db.astype(b.dtype)

    def _fake_ffi_call(target_name, result_shape_dtypes, **kwargs):
        del result_shape_dtypes, kwargs
        if target_name == "metaljax_flash_tri_attn_fwd":
            return _sep_fwd_math
        if target_name == "metaljax_flash_tri_attn_bwd":
            return _sep_bwd_math
        if target_name == "metaljax_flash_tri_attn_qkvg_fwd":
            return _qkvg_fwd_math
        if target_name == "metaljax_flash_tri_attn_qkvg_bwd":
            return _qkvg_bwd_math
        raise AssertionError(f"Unexpected FFI target in test: {target_name!r}")

    return _fake_ffi_call


def _random_params_like(params, seed: int = 100, scale: float = 0.08):
    leaves, treedef = jax.tree_util.tree_flatten(params)
    new_leaves = [
        jax.random.normal(jax.random.PRNGKey(seed + i), leaf.shape, leaf.dtype) * scale
        for i, leaf in enumerate(leaves)
    ]
    return jax.tree_util.tree_unflatten(treedef, new_leaves)


class MetalWave1ExtraMsaSkipGuardTests(unittest.TestCase):
    def setUp(self):
        self._graph_snap = af2_graph_patches.snapshot_af2_graph_patch_state()
        self._orig_caps = metal_utils._PLUGIN_FBC_CAPS
        self._orig_policy_mod = metal_utils._METAL_POLICY_MOD
        self._orig_methods = [
            (common_modules.LayerNorm, common_modules.LayerNorm.__call__, "_fbc_ln_patched"),
            (modules.Attention, modules.Attention.__call__, "_fbc_flash_patched"),
            (modules.TriangleMultiplication, modules.TriangleMultiplication.__call__, "_fbc_tm_patched"),
            (modules.Transition, modules.Transition.__call__, "_fbc_trans_patched"),
        ]
        self.addCleanup(self._restore)

    def _restore(self):
        for cls, orig_fn, flag in self._orig_methods:
            cls.__call__ = orig_fn
            if hasattr(cls, flag):
                delattr(cls, flag)
        af2_graph_patches.restore_af2_graph_patch_state(self._graph_snap)
        metal_utils._PLUGIN_FBC_CAPS = self._orig_caps
        metal_utils._METAL_POLICY_MOD = self._orig_policy_mod

    def test_misspelled_extra_msa_skip_override_warns_and_never_force_enables(self):
        metal_utils._METAL_POLICY_MOD = None
        with patch.object(metal_utils, "_load_metal_execution_policy", return_value=None):
            for env_var in ("FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP", "FREEBINDCRAFT_EXTRA_MSA_SKIP"):
                for bad_val in ("typo", "flase", "2", "maybe", "y", "t"):
                    with self.subTest(env_var=env_var, bad_val=bad_val):
                        with warnings.catch_warnings(record=True) as caught:
                            warnings.simplefilter("always")
                            allowed, info = metal_utils.metal_extra_msa_skip_policy(environ={env_var: bad_val})
                        self.assertFalse(allowed)
                        self.assertEqual(info["reason"], "policy_unavailable")
                        self.assertEqual(info["source"], "metal_memory_guard")
                        self.assertTrue(
                            any(env_var in str(w.message) for w in caught),
                            f"Expected RuntimeWarning for misspelled {env_var}={bad_val!r}",
                        )

                for true_val in ("1", "true", "YES", "on"):
                    with self.subTest(env_var=env_var, true_val=true_val):
                        allowed, info = metal_utils.metal_extra_msa_skip_policy(environ={env_var: true_val})
                        self.assertTrue(allowed)
                        self.assertEqual(info["reason"], "explicit_env_forced")
                        self.assertEqual(info["source"], env_var)

                for false_val in ("0", "false", "NO", "off"):
                    with self.subTest(env_var=env_var, false_val=false_val):
                        allowed, info = metal_utils.metal_extra_msa_skip_policy(environ={env_var: false_val})
                        self.assertFalse(allowed)
                        self.assertEqual(info["reason"], "explicit_env_disabled")
                        self.assertEqual(info["source"], env_var)

    def test_enable_metal_fast_kernels_wires_extra_msa_skip_guard_warning(self):
        g = 1024 ** 3
        metal_utils._PLUGIN_FBC_CAPS = 0x05  # portable kernels, no Flash

        def _run_with_policy_result(allowed: bool, details: dict):
            af2_graph_patches.restore_af2_graph_patch_state(self._graph_snap)
            with (
                patch.object(jax, "default_backend", return_value="metal"),
                patch.object(metal_utils, "enable_metal_threefry", return_value=True),
                patch.object(metal_utils, "metal_extra_msa_skip_policy", return_value=(allowed, details)),
                warnings.catch_warnings(record=True) as caught,
            ):
                warnings.simplefilter("always")
                enabled = metal_utils.enable_metal_fast_kernels()
                active = af2_graph_patches.is_extra_msa_skip_active()
            return enabled, active, caught

        enabled, active, caught = _run_with_policy_result(
            False,
            {
                "allowed": False,
                "reason": "constrained_unified_memory",
                "source": "metal_memory_guard",
                "total_bytes": 36 * g,
                "available_bytes": 24 * g,
            },
        )
        self.assertNotIn("extra_msa_skip", enabled)
        self.assertFalse(active)
        self.assertTrue(enabled.get("fast_opm"))
        self.assertTrue(enabled.get("tri_mul"))
        self.assertTrue(any("extra_msa_skip" in str(w.message) for w in caught))

        enabled_ok, active_ok, caught_ok = _run_with_policy_result(
            True,
            {"allowed": True, "reason": "sufficient_unified_memory", "source": "metal_memory_guard"},
        )
        self.assertTrue(enabled_ok.get("extra_msa_skip"))
        self.assertTrue(active_ok)
        self.assertFalse(any("Disabling static extra_msa_skip" in str(w.message) for w in caught_ok))

    def test_metal_extra_msa_skip_policy_delegates_to_real_execution_policy(self):
        g = 1024 ** 3
        metal_utils._METAL_POLICY_MOD = None
        policy_mod = metal_utils._load_metal_execution_policy()
        self.assertIsNotNone(policy_mod)
        fake_psutil = types.SimpleNamespace(
            virtual_memory=lambda: types.SimpleNamespace(total=36 * g, available=28 * g)
        )
        with (
            patch.dict(sys.modules, {"psutil": fake_psutil}),
            patch.object(policy_mod, "_system_claimed_memory", return_value=4 * g),
            warnings.catch_warnings(record=True) as caught,
        ):
            warnings.simplefilter("always")
            allowed, info = metal_utils.metal_extra_msa_skip_policy(
                environ={"FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP": "typo"}
            )
        self.assertFalse(allowed)
        self.assertEqual(info["reason"], "constrained_unified_memory")
        self.assertTrue(any("FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP" in str(w.message) for w in caught))

    def test_metal_extra_msa_skip_precedence_aligned_with_af2_graph_patches(self):
        """On Metal, FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP takes precedence over FREEBINDCRAFT_EXTRA_MSA_SKIP everywhere."""
        g = 1024 ** 3
        metal_utils._METAL_POLICY_MOD = None
        policy_mod = metal_utils._load_metal_execution_policy()
        self.assertIsNotNone(policy_mod)
        fake_psutil = types.SimpleNamespace(
            virtual_memory=lambda: types.SimpleNamespace(total=36 * g, available=28 * g)
        )

        # Case 1: FREEBINDCRAFT_EXTRA_MSA_SKIP=0 + FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP=1 -> ENABLED in both!
        env_force_on = {
            k: v for k, v in os.environ.items()
            if not k.startswith(("FREEBINDCRAFT_AF2_GRAPH_PATCHES", "FREEBINDCRAFT_EXTRA_MSA_SKIP", "FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP", "FREEBINDCRAFT_CUDA_FAST_KERNELS", "FREEBINDCRAFT_METAL_FAST_KERNELS"))
        }
        env_force_on.update({
            "FREEBINDCRAFT_EXTRA_MSA_SKIP": "0",
            "FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP": "1",
        })
        with (
            patch.dict(os.environ, env_force_on, clear=True),
            patch.object(jax, "default_backend", return_value="metal"),
            patch.dict(sys.modules, {"psutil": fake_psutil}),
            patch.object(policy_mod, "_system_claimed_memory", return_value=4 * g),
        ):
            pol_allowed, pol_info = metal_utils.metal_extra_msa_skip_policy()
            self.assertTrue(pol_allowed)
            self.assertEqual(pol_info["source"], "FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP")

            af2_graph_patches.restore_af2_graph_patch_state(self._graph_snap)
            enabled = af2_graph_patches.enable_af2_graph_patches(include_fast_opm=False)
            self.assertTrue(enabled.get("extra_msa_skip"))
            self.assertTrue(af2_graph_patches.is_extra_msa_skip_active())

        # Case 2: FREEBINDCRAFT_EXTRA_MSA_SKIP=1 + FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP=0 -> DISABLED in both!
        env_force_off = dict(env_force_on)
        env_force_off.update({
            "FREEBINDCRAFT_EXTRA_MSA_SKIP": "1",
            "FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP": "0",
        })
        with (
            patch.dict(os.environ, env_force_off, clear=True),
            patch.object(jax, "default_backend", return_value="metal"),
            patch.dict(sys.modules, {"psutil": fake_psutil}),
            patch.object(policy_mod, "_system_claimed_memory", return_value=4 * g),
        ):
            pol_allowed, pol_info = metal_utils.metal_extra_msa_skip_policy()
            self.assertFalse(pol_allowed)
            self.assertEqual(pol_info["source"], "FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP")

            af2_graph_patches.restore_af2_graph_patch_state(self._graph_snap)
            enabled = af2_graph_patches.enable_af2_graph_patches(include_fast_opm=False)
            self.assertNotIn("extra_msa_skip", enabled)
            self.assertFalse(af2_graph_patches.is_extra_msa_skip_active())


class MetalWave1Fbc5CapabilitiesTests(unittest.TestCase):
    def setUp(self):
        self._orig_caps = metal_utils._PLUGIN_FBC_CAPS
        self._orig_selftest_ok = metal_utils._NAX_SELFTEST_OK
        self._orig_selftest_cache = dict(metal_utils._METAL_FLASH_SELFTEST_CACHE)
        self._orig_attn_call = modules.Attention.__call__
        self._orig_attn_flag = getattr(modules.Attention, "_fbc_flash_patched", None)
        self._graph_snap = af2_graph_patches.snapshot_af2_graph_patch_state()
        self._orig_other = [
            (common_modules.LayerNorm, common_modules.LayerNorm.__call__, "_fbc_ln_patched"),
            (modules.TriangleMultiplication, modules.TriangleMultiplication.__call__, "_fbc_tm_patched"),
            (modules.Transition, modules.Transition.__call__, "_fbc_trans_patched"),
        ]
        self.addCleanup(self._restore)

    def _restore(self):
        metal_utils._PLUGIN_FBC_CAPS = self._orig_caps
        metal_utils._NAX_SELFTEST_OK = self._orig_selftest_ok
        metal_utils._METAL_FLASH_SELFTEST_CACHE.clear()
        metal_utils._METAL_FLASH_SELFTEST_CACHE.update(self._orig_selftest_cache)
        modules.Attention.__call__ = self._orig_attn_call
        if self._orig_attn_flag is None:
            if hasattr(modules.Attention, "_fbc_flash_patched"):
                delattr(modules.Attention, "_fbc_flash_patched")
        else:
            modules.Attention._fbc_flash_patched = self._orig_attn_flag
        for cls, orig_fn, flag in self._orig_other:
            cls.__call__ = orig_fn
            if hasattr(cls, flag):
                delattr(cls, flag)
        af2_graph_patches.restore_af2_graph_patch_state(self._graph_snap)

    def _reset_attn_patch(self):
        modules.Attention.__call__ = self._orig_attn_call
        if hasattr(modules.Attention, "_fbc_flash_patched"):
            delattr(modules.Attention, "_fbc_flash_patched")
        for cls, orig_fn, flag in self._orig_other:
            cls.__call__ = orig_fn
            if hasattr(cls, flag):
                delattr(cls, flag)
        metal_utils._NAX_SELFTEST_OK = None
        metal_utils._METAL_FLASH_SELFTEST_CACHE.clear()

    def _clean_flash_env(self, extra: dict | None = None) -> dict:
        env = {
            k: v
            for k, v in os.environ.items()
            if not k.startswith((
                "FREEBINDCRAFT_METAL_",
                "METALJAX_FORCE_SIMDGROUP_FLASH",
                "METALJAX_SIMDGROUP_FLASH_DTYPE",
                "MLX_METAL_GPU_ARCH",
            ))
        }
        if extra:
            env.update(extra)
        return env

    def test_capability_bitmask_requires_0x30_and_opt_in_for_m1_m4(self):
        # 1) Default environment (no SG opt-in): M5 NAX (0x1f / 0x3f) default-on; M1-M4 (0x35) opt-in OFF; bare 0x20 rejected.
        default_matrix = [
            # (label, caps, fbc, r2_port, nax, r2_nax, sg_avail, flash_eff, qkvg_eff, backend)
            ("stock_0x00", 0x00, False, False, False, False, False, False, False, "none"),
            ("fbc4_m1_m4_0x05", 0x05, True, True, False, False, False, False, False, "none"),
            ("bare_0x20_no_v2_abi", 0x20, False, False, False, False, False, False, False, "none"),
            ("bare_0x25_no_v2_abi", 0x25, True, True, False, False, False, False, False, "none"),
            ("fbc4_m5_0x1f", 0x1F, True, True, True, True, False, True, True, "nax"),
            ("fbc5_m1_m4_0x35_default_off", 0x35, True, True, False, False, True, False, False, "none"),
            ("fbc5_minimal_0x30_default_off", 0x30, False, False, False, False, True, False, False, "none"),
            ("fbc5_m5_0x3f_default_nax", 0x3F, True, True, True, True, True, True, True, "nax"),
        ]
        with patch.dict(os.environ, self._clean_flash_env(), clear=True):
            for label, caps, fbc, r2p, nax, r2n, sg_avail, flash, qkvg, exp_backend in default_matrix:
                with self.subTest(mode="default", case=label, caps=hex(caps)):
                    metal_utils._PLUGIN_FBC_CAPS = caps
                    self.assertEqual(metal_utils.metal_plugin_capabilities(), caps)
                    self.assertEqual(metal_utils.metal_plugin_has_fbc_kernels(), fbc)
                    self.assertEqual(metal_utils.metal_plugin_has_r2_portable(), r2p)
                    self.assertEqual(metal_utils.metal_plugin_has_nax(), nax)
                    self.assertEqual(metal_utils.metal_plugin_has_r2_nax(), r2n)
                    self.assertEqual(metal_utils.metal_plugin_has_simdgroup_flash(), sg_avail)
                    self.assertEqual(metal_utils.metal_plugin_has_flash_attn(), flash)
                    self.assertEqual(metal_utils.metal_plugin_has_flash_qkvg(), qkvg)

                    flags = metal_utils.metal_plugin_capability_flags()
                    self.assertEqual(flags["simdgroup_flash"], sg_avail)
                    self.assertEqual(flags["simdgroup_opt_in"], False)
                    self.assertEqual(flags["flash_attn"], flash)
                    self.assertEqual(flags["flash_qkvg"], qkvg)

                    info = metal_utils.metal_effective_flash_info()
                    self.assertEqual(info["backend"], exp_backend)
                    self.assertEqual(info["eligible"], flash)
                    self.assertEqual(info["nax_available"], nax)
                    self.assertEqual(info["simdgroup_available"], sg_avail)
                    self.assertFalse(info["simdgroup_opt_in"])
                    self.assertEqual(info["r2_qkvg_eligible"], qkvg)
                    self.assertIsNone(info["verified"])
                    self.assertFalse(info["active"])

                    ident = metal_utils.metal_plugin_identity()
                    self.assertEqual(ident["caps"], hex(caps))
                    self.assertEqual(ident["simdgroup_flash"], sg_avail)
                    self.assertEqual(ident["flash_attn"], flash)

        # 2) Explicit opt-in enables M1-M4 caps=0x35 and 0x30, still rejects bare 0x20, keeps M5 0x3f on NAX.
        for opt_var in ("FREEBINDCRAFT_METAL_SIMDGROUP_FLASH", "METALJAX_FORCE_SIMDGROUP_FLASH"):
            with patch.dict(os.environ, self._clean_flash_env({opt_var: "1"}), clear=True):
                # Bare 0x20 MUST stay rejected even with opt-in!
                metal_utils._PLUGIN_FBC_CAPS = 0x20
                self.assertFalse(metal_utils.metal_plugin_has_simdgroup_flash())
                self.assertFalse(metal_utils.metal_plugin_has_flash_attn())
                self.assertEqual(metal_utils.metal_effective_flash_info()["backend"], "none")

                # M1-M4 caps=0x35 now eligible on simdgroup backend
                metal_utils._PLUGIN_FBC_CAPS = 0x35
                self.assertTrue(metal_utils.metal_plugin_has_simdgroup_flash())
                self.assertTrue(metal_utils.metal_plugin_has_flash_attn())
                self.assertTrue(metal_utils.metal_plugin_has_flash_qkvg())
                info_35 = metal_utils.metal_effective_flash_info()
                self.assertEqual(info_35["backend"], "simdgroup")
                self.assertTrue(info_35["eligible"])
                self.assertTrue(info_35["simdgroup_opt_in"])
                self.assertTrue(info_35["r2_qkvg_eligible"])

                # M5 caps=0x3f: stays on "nax" unless METALJAX_FORCE_SIMDGROUP_FLASH=1 forces "simdgroup"
                metal_utils._PLUGIN_FBC_CAPS = 0x3F
                info_3f = metal_utils.metal_effective_flash_info()
                self.assertEqual(
                    info_3f["backend"],
                    "simdgroup" if opt_var == "METALJAX_FORCE_SIMDGROUP_FLASH" else "nax",
                )

        # 3) Strict boolean parsing: typos must NEVER silently enable portable SG Flash,
        #    and METALJAX_FORCE_SIMDGROUP_FLASH matches native C++ literal "1" grammar verbatim!
        for bad_opt in ("typo", "2", "t", "y", "enable", "false", "0"):
            with self.subTest(bad_sg_opt=bad_opt):
                with patch.dict(
                    os.environ,
                    self._clean_flash_env({"FREEBINDCRAFT_METAL_SIMDGROUP_FLASH": bad_opt}),
                    clear=True,
                ):
                    metal_utils._PLUGIN_FBC_CAPS = 0x35
                    self.assertFalse(metal_utils.metal_simdgroup_flash_opt_in())
                    self.assertFalse(metal_utils.metal_plugin_has_flash_attn())
                    self.assertEqual(metal_utils.metal_effective_flash_info()["backend"], "none")

        for non_literal_force in ("true", "yes", "on", " 1 ", "0"):
            with self.subTest(non_literal_force=non_literal_force):
                with patch.dict(
                    os.environ,
                    self._clean_flash_env({"METALJAX_FORCE_SIMDGROUP_FLASH": non_literal_force}),
                    clear=True,
                ):
                    metal_utils._PLUGIN_FBC_CAPS = 0x3F
                    self.assertEqual(metal_utils.metal_effective_flash_info()["backend"], "nax")
                    self.assertTrue(metal_utils.metal_effective_flash_info()["nax_qualified"])
                    metal_utils._PLUGIN_FBC_CAPS = 0x35
                    self.assertEqual(metal_utils.metal_effective_flash_info()["backend"], "none")

        # 4) Legacy NAX 0x12 (without 0x08 r2_nax) does NOT claim nax_qualified or flash_memory_credit,
        #    and fbc4 0x1f + FORCE_SG=1 cleanly falls through to NAX!
        with patch.dict(os.environ, self._clean_flash_env(), clear=True):
            metal_utils._PLUGIN_FBC_CAPS = 0x12
            info_12 = metal_utils.metal_effective_flash_info()
            self.assertEqual(info_12["backend"], "nax")
            self.assertFalse(info_12["r2_qkvg_eligible"])
            self.assertFalse(info_12["flash_memory_credit"])
            self.assertFalse(info_12["nax_qualified"])
        with patch.dict(
            os.environ,
            self._clean_flash_env({"METALJAX_FORCE_SIMDGROUP_FLASH": "1"}),
            clear=True,
        ):
            metal_utils._PLUGIN_FBC_CAPS = 0x1F
            info_1f_fsg = metal_utils.metal_effective_flash_info()
            self.assertEqual(info_1f_fsg["backend"], "nax")
            self.assertTrue(info_1f_fsg["flash_memory_credit"])
            self.assertTrue(info_1f_fsg["nax_qualified"])

    def test_upgraded_verify_metal_flash_attn_shapes_paths_corruption_and_cache_invalidation(self):
        """Verify B=5,N=17,H=2, broadcast + fully-masked rows, sep D=16 even when use_r2=True, and cache keys."""
        seen_calls: list[tuple[str, tuple[int, ...], tuple[int, ...], tuple[int, ...]]] = []

        def _guard_runtime_values(y, m_shape: tuple[int, ...], mask, nonbatched_bias):
            # Enforce runtime mask/bias invariants in-graph (works under strict JAX_PLATFORMS=metal
            # without needing a CPU host device for jax.debug.callback): per-batch (5,1,1,17) must
            # include a fully masked row, broadcast (1,1,1,17) must not, and bias must be nonzero.
            expected_all_masked = m_shape[0] == 5
            ok_mask = jnp.equal(jnp.any(jnp.all(mask <= -1e8, axis=-1)), expected_all_masked)
            ok_bias = jnp.any(nonbatched_bias != 0)
            return jnp.where(ok_mask & ok_bias, y, jnp.nan)

        def _spy_sep_exact(q, k, v, mask, nonbatched_bias):
            m_shape = tuple(int(d) for d in mask.shape)
            seen_calls.append((
                "sep",
                tuple(int(d) for d in q.shape),
                m_shape,
                tuple(int(d) for d in nonbatched_bias.shape),
            ))
            y = _ref_flash_tri_attn(q, k, v, mask, nonbatched_bias)
            return _guard_runtime_values(y, m_shape, mask, nonbatched_bias)

        def _spy_qkvg_exact(qkvg, gb, mask, nonbatched_bias):
            m_shape = tuple(int(d) for d in mask.shape)
            seen_calls.append((
                "qkvg",
                tuple(int(d) for d in qkvg.shape),
                m_shape,
                tuple(int(d) for d in nonbatched_bias.shape),
            ))
            y = _ref_flash_tri_attn_qkvg(qkvg, gb, mask, nonbatched_bias)
            return _guard_runtime_values(y, m_shape, mask, nonbatched_bias)

        with (
            patch.object(metal_utils, "_metal_flash_tri_attn", _spy_sep_exact),
            patch.object(metal_utils, "_metal_flash_tri_attn_qkvg", _spy_qkvg_exact),
            patch.dict(os.environ, self._clean_flash_env({"FREEBINDCRAFT_METAL_SIMDGROUP_FLASH": "1"}), clear=True),
        ):
            self._reset_attn_patch()
            metal_utils._PLUGIN_FBC_CAPS = 0x35
            self.assertTrue(metal_utils._verify_metal_flash_attn(True, check_d16=True, backend="simdgroup"))

            # Must exercise B=5, N=17, H=2 on BOTH sep D=32, sep D=16, qkvg D=32, AND qkvg D=16!
            sep_shapes = {(s[1], s[2], s[3]) for s in seen_calls if s[0] == "sep"}
            qkvg_shapes = {(s[1], s[2], s[3]) for s in seen_calls if s[0] == "qkvg"}
            for d in (32, 16):
                # Per-batch mask (5, 1, 1, 17) and broadcast mask (1, 1, 1, 17), nonzero bias (2, 17, 17)
                self.assertIn(((5, 17, 2, d), (5, 1, 1, 17), (2, 17, 17)), sep_shapes)
                self.assertIn(((5, 17, 2, d), (1, 1, 1, 17), (2, 17, 17)), sep_shapes)
                # Fused QKVG for both masks and both D=32 & D=16
                self.assertIn(((5, 17, 4, 2, d), (5, 1, 1, 17), (2, 17, 17)), qkvg_shapes)
                self.assertIn(((5, 17, 4, 2, d), (1, 1, 1, 17), (2, 17, 17)), qkvg_shapes)

            # Second call with identical key hits cache (0 new calls)
            before = len(seen_calls)
            self.assertTrue(metal_utils._verify_metal_flash_attn(True, check_d16=True, backend="simdgroup"))
            self.assertEqual(len(seen_calls), before)

            # Changing backend invalidates cache
            self.assertTrue(metal_utils._verify_metal_flash_attn(True, check_d16=True, backend="nax"))
            self.assertGreater(len(seen_calls), before)

            # Changing dtype_override invalidates cache
            before = len(seen_calls)
            with patch.dict(os.environ, {"METALJAX_SIMDGROUP_FLASH_DTYPE": "fp16"}, clear=False):
                self.assertTrue(metal_utils._verify_metal_flash_attn(True, check_d16=True, backend="simdgroup"))
            self.assertGreater(len(seen_calls), before)

            # Changing use_r2 invalidates cache
            before = len(seen_calls)
            self.assertTrue(metal_utils._verify_metal_flash_attn(False, check_d16=True, backend="simdgroup"))
            self.assertGreater(len(seen_calls), before)

            # Changing plugin identity (sha256) invalidates cache
            before = len(seen_calls)
            fake_ident = {
                "version": "0.11.9+fbc5",
                "path": "/tmp/other_plugin.dylib",
                "sha256": "deadbeef" * 8,
                "caps": "0x35",
            }
            with patch.object(metal_utils, "metal_plugin_identity", return_value=fake_ident):
                self.assertTrue(metal_utils._verify_metal_flash_attn(True, check_d16=True, backend="simdgroup"))
            self.assertGreater(len(seen_calls), before)

        # Verify corruption detection via real custom VJPs + fake FFI dispatcher!
        for corrupt in ("zero_db", "scale_dq", "corrupt_sep_d16", "zero_gate_grad", "zero_db_qkvg"):
            with self.subTest(corrupt_kind=corrupt):
                self._reset_attn_patch()
                metal_utils._PLUGIN_FBC_CAPS = 0x35
                with (
                    patch.object(jax.ffi, "ffi_call", side_effect=_make_fake_flash_ffi(corrupt_kind=corrupt)),
                    patch.dict(os.environ, self._clean_flash_env({"FREEBINDCRAFT_METAL_SIMDGROUP_FLASH": "1"}), clear=True),
                    warnings.catch_warnings(record=True) as caught,
                ):
                    warnings.simplefilter("always")
                    ok = metal_utils._verify_metal_flash_attn(True, check_d16=True, backend="simdgroup")
                self.assertFalse(ok, f"Expected _verify_metal_flash_attn to reject corruption {corrupt!r}")
                self.assertTrue(any("self-test failed" in str(w.message) for w in caught))

    def test_enable_metal_flash_attention_opt_in_and_dispatch(self):
        """Verify caps=0x35 stays opt-in by default, enables with opt-in, and M5 0x1f stays default-on."""
        cfg = config.model_config("model_1_multimer")
        gc = cfg.model.global_config
        gc.bfloat16 = True
        gc.subbatch_size = None
        gc.use_remat = False
        gc.zero_init = False
        ec = cfg.model.embeddings_and_evoformer.evoformer
        tc = cfg.model.embeddings_and_evoformer.template.template_pair_stack

        n = 17
        pair32 = jax.random.normal(jax.random.PRNGKey(40), (n, n, 128), jnp.bfloat16) * 0.3
        pair16 = jax.random.normal(jax.random.PRNGKey(41), (n, n, 64), jnp.bfloat16) * 0.3
        pmask = jnp.ones((n, n), jnp.float32).at[:, -2:].set(0.0)
        cot32 = jax.random.normal(jax.random.PRNGKey(42), (n, n, 128), jnp.bfloat16) * 0.3
        cot16 = jax.random.normal(jax.random.PRNGKey(43), (n, n, 64), jnp.bfloat16) * 0.3

        t32 = hk.transform(lambda p, m: modules.TriangleAttention(ec.triangle_attention_starting_node, gc)(p, m))
        t16 = hk.transform(lambda p, m: modules.TriangleAttention(tc.triangle_attention_starting_node, gc)(p, m))
        p32 = _random_params_like(t32.init(jax.random.PRNGKey(1), pair32, pmask), seed=500)
        p16 = _random_params_like(t16.init(jax.random.PRNGKey(2), pair16, pmask), seed=600)

        y32_ref = jax.jit(t32.apply)(p32, jax.random.PRNGKey(3), pair32, pmask)
        dx32_ref = jax.jit(
            jax.grad(lambda x: jnp.sum(t32.apply(p32, jax.random.PRNGKey(3), x, pmask).astype(jnp.float32) * cot32.astype(jnp.float32)))
        )(pair32)
        y16_ref = jax.jit(t16.apply)(p16, jax.random.PRNGKey(4), pair16, pmask)
        dx16_ref = jax.jit(
            jax.grad(lambda x: jnp.sum(t16.apply(p16, jax.random.PRNGKey(4), x, pmask).astype(jnp.float32) * cot16.astype(jnp.float32)))
        )(pair16)

        seen_calls = []

        def _fake_sep(q, k, v, mask, nonbatched_bias):
            seen_calls.append(("sep", int(q.shape[1]), int(q.shape[-1])))
            return _ref_flash_tri_attn(q, k, v, mask, nonbatched_bias)

        def _fake_qkvg(qkvg, gb, mask, nonbatched_bias):
            seen_calls.append(("qkvg", int(qkvg.shape[1]), int(qkvg.shape[-1])))
            return _ref_flash_tri_attn_qkvg(qkvg, gb, mask, nonbatched_bias)

        with (
            patch.object(metal_utils, "_metal_flash_tri_attn", _fake_sep),
            patch.object(metal_utils, "_metal_flash_tri_attn_qkvg", _fake_qkvg),
        ):
            # 1) M1-M4 fbc5 (caps=0x35) WITHOUT opt-in: MUST stay disabled!
            self._reset_attn_patch()
            metal_utils._PLUGIN_FBC_CAPS = 0x35
            with patch.dict(os.environ, self._clean_flash_env(), clear=True):
                self.assertFalse(metal_utils.enable_metal_flash_attention())
                self.assertFalse(getattr(modules.Attention, "_fbc_flash_patched", False))
                with (
                    patch.object(jax, "default_backend", return_value="metal"),
                    patch.object(metal_utils, "enable_metal_threefry", return_value=True),
                    patch.object(metal_utils, "metal_extra_msa_skip_policy", return_value=(False, {"source": "FREEBINDCRAFT_EXTRA_MSA_SKIP"})),
                ):
                    enabled_default = metal_utils.enable_metal_fast_kernels()
                self.assertNotIn("flash_attn", enabled_default)

            # 2) M1-M4 fbc5 (caps=0x35) WITH FREEBINDCRAFT_METAL_SIMDGROUP_FLASH=1: verifies all 4 paths & patches!
            self._reset_attn_patch()
            seen_calls.clear()
            metal_utils._PLUGIN_FBC_CAPS = 0x35
            with patch.dict(
                os.environ,
                self._clean_flash_env({"FREEBINDCRAFT_METAL_SIMDGROUP_FLASH": "1", "FREEBINDCRAFT_METAL_FLASH_QKVG": "1"}),
                clear=True,
            ):
                self.assertTrue(metal_utils.enable_metal_flash_attention())
                self.assertTrue(getattr(modules.Attention, "_fbc_flash_patched", False))
                info_active = metal_utils.metal_effective_flash_info()
                self.assertEqual(info_active["backend"], "simdgroup")
                self.assertTrue(info_active["verified"])
                self.assertTrue(info_active["active"])
                self.assertIn(("sep", 17, 32), seen_calls)
                self.assertIn(("sep", 17, 16), seen_calls)
                self.assertIn(("qkvg", 17, 32), seen_calls)
                self.assertIn(("qkvg", 17, 16), seen_calls)

                seen_calls.clear()
                y32_got = jax.jit(lambda pr, x, m: t32.apply(pr, jax.random.PRNGKey(3), x, m))(p32, pair32, pmask)
                dx32_got = jax.jit(
                    jax.grad(lambda x: jnp.sum(t32.apply(p32, jax.random.PRNGKey(3), x, pmask).astype(jnp.float32) * cot32.astype(jnp.float32)))
                )(pair32)
                y16_got = jax.jit(lambda pr, x, m: t16.apply(pr, jax.random.PRNGKey(4), x, m))(p16, pair16, pmask)
                dx16_got = jax.jit(
                    jax.grad(lambda x: jnp.sum(t16.apply(p16, jax.random.PRNGKey(4), x, pmask).astype(jnp.float32) * cot16.astype(jnp.float32)))
                )(pair16)
                self.assertIn(("qkvg", 17, 32), seen_calls)
                self.assertIn(("qkvg", 17, 16), seen_calls)
                self.assertGreater(_cos_sim(y32_got, y32_ref), 0.9995)
                self.assertGreater(_cos_sim(dx32_got, dx32_ref), 0.9990)
                self.assertGreater(_cos_sim(y16_got, y16_ref), 0.9995)
                self.assertGreater(_cos_sim(dx16_got, dx16_ref), 0.9990)

            # 3) M5 NAX (caps=0x1f and 0x3f) stays DEFAULT-ON without SG opt-in!
            for m5_caps in (0x1F, 0x3F):
                self._reset_attn_patch()
                metal_utils._PLUGIN_FBC_CAPS = m5_caps
                with patch.dict(os.environ, self._clean_flash_env(), clear=True):
                    with (
                        patch.object(jax, "default_backend", return_value="metal"),
                        patch.object(metal_utils, "enable_metal_threefry", return_value=True),
                        patch.object(metal_utils, "metal_extra_msa_skip_policy", return_value=(False, {"source": "FREEBINDCRAFT_EXTRA_MSA_SKIP"})),
                    ):
                        enabled_m5 = metal_utils.enable_metal_fast_kernels()
                    self.assertTrue(enabled_m5.get("flash_attn"))
                    info_m5 = metal_utils.metal_effective_flash_info()
                    self.assertEqual(info_m5["backend"], "nax")
                    self.assertTrue(info_m5["verified"])
                    self.assertTrue(info_m5["active"])

            # 4) Failed probe records verified=False and active=False cleanly
            self._reset_attn_patch()
            metal_utils._PLUGIN_FBC_CAPS = 0x35
            with (
                patch.dict(os.environ, self._clean_flash_env({"FREEBINDCRAFT_METAL_SIMDGROUP_FLASH": "1"}), clear=True),
                patch.object(metal_utils, "_metal_flash_tri_attn", side_effect=RuntimeError("unsupported shader")),
                warnings.catch_warnings(record=True) as caught,
            ):
                warnings.simplefilter("always")
                self.assertFalse(metal_utils.enable_metal_flash_attention())
                info_fail = metal_utils.metal_effective_flash_info()
                self.assertFalse(info_fail["verified"])
                self.assertFalse(info_fail["active"])
            self.assertFalse(getattr(modules.Attention, "_fbc_flash_patched", False))
            self.assertTrue(any("self-test" in str(w.message) for w in caught))

    def test_flash_attention_custom_vjps_preserve_nonzero_db_and_all_gradients(self):
        """Real nonzero-bias gradient test through `_metal_flash_tri_attn` & `_metal_flash_tri_attn_qkvg` VJPs."""
        b, n, h = 5, 17, 2
        bias_f32 = jax.random.normal(jax.random.PRNGKey(70), (h, n, n), jnp.float32) * 0.3
        mask_full = (
            jnp.zeros((b, 1, 1, n), jnp.bfloat16)
            .at[0, :, :, :].set(-1e9)
            .at[1:, :, :, -2:].set(-1e9)
        )

        with patch.object(jax.ffi, "ffi_call", side_effect=_make_fake_flash_ffi()):
            for head_dim in (16, 32):
                with self.subTest(head_dim=head_dim):
                    q = jax.random.normal(jax.random.PRNGKey(71 + head_dim), (b, n, h, head_dim), jnp.bfloat16) * 0.4
                    k = jax.random.normal(jax.random.PRNGKey(72 + head_dim), (b, n, h, head_dim), jnp.bfloat16) * 0.4
                    v = jax.random.normal(jax.random.PRNGKey(73 + head_dim), (b, n, h, head_dim), jnp.bfloat16) * 0.4
                    g = jax.random.normal(jax.random.PRNGKey(74 + head_dim), (b, n, h, head_dim), jnp.bfloat16) * 0.4
                    gb = jax.random.normal(jax.random.PRNGKey(75 + head_dim), (h, head_dim), jnp.bfloat16) * 0.3 + 0.5
                    g_out = jax.random.normal(jax.random.PRNGKey(76 + head_dim), (b, n, h, head_dim), jnp.bfloat16) * 0.5
                    qkvg = jnp.stack([q, k, v, g], axis=2)

                    # 1. Separate QKV VJP (with FP32 bias to verify dtype preservation & nonzero db)
                    dq, dk, dv, dm, db = jax.jit(
                        jax.grad(
                            lambda qq, kk, vv, mm, bb: jnp.sum(
                                metal_utils._metal_flash_tri_attn(qq, kk, vv, mm, bb).astype(jnp.float32)
                                * g_out.astype(jnp.float32)
                            ),
                            argnums=(0, 1, 2, 3, 4),
                        )
                    )(q, k, v, mask_full, bias_f32)
                    ref_dq, ref_dk, ref_dv, ref_db = jax.jit(
                        jax.grad(
                            lambda qq, kk, vv, bb: jnp.sum(
                                _ref_flash_tri_attn(qq, kk, vv, mask_full, bb).astype(jnp.float32)
                                * g_out.astype(jnp.float32)
                            ),
                            argnums=(0, 1, 2, 3),
                        )
                    )(q, k, v, bias_f32)

                    self.assertEqual(db.dtype, jnp.float32)
                    self.assertGreater(float(jnp.linalg.norm(db)), 1e-2, "dBias must be strictly nonzero")
                    np.testing.assert_array_equal(np.asarray(dm, dtype=np.float32), 0.0)
                    for label, got_t, ref_t in (("dQ", dq, ref_dq), ("dK", dk, ref_dk), ("dV", dv, ref_dv), ("dBias", db, ref_db)):
                        self.assertTrue(
                            metal_utils._tensor_parity_ok(got_t, ref_t),
                            f"Separate QKV D={head_dim} {label} parity failed",
                        )

                    # 2. Fused QKVG VJP (verifying dQ, dK, dV, dGate, dGateBias, dBias, zero dMask)
                    dqkvg, dgb, dm2, db2 = jax.jit(
                        jax.grad(
                            lambda x, gate_b, mm, bb: jnp.sum(
                                metal_utils._metal_flash_tri_attn_qkvg(x, gate_b, mm, bb).astype(jnp.float32)
                                * g_out.astype(jnp.float32)
                            ),
                            argnums=(0, 1, 2, 3),
                        )
                    )(qkvg, gb, mask_full, bias_f32)
                    ref_dqkvg, ref_dgb, ref_db2 = jax.jit(
                        jax.grad(
                            lambda x, gate_b, bb: jnp.sum(
                                _ref_flash_tri_attn_qkvg(x, gate_b, mask_full, bb).astype(jnp.float32)
                                * g_out.astype(jnp.float32)
                            ),
                            argnums=(0, 1, 2),
                        )
                    )(qkvg, gb, bias_f32)

                    self.assertEqual(db2.dtype, jnp.float32)
                    self.assertGreater(float(jnp.linalg.norm(db2)), 1e-2, "QKVG dBias must be strictly nonzero")
                    self.assertGreater(float(jnp.linalg.norm(dgb)), 1e-2, "QKVG dGateBias must be strictly nonzero")
                    np.testing.assert_array_equal(np.asarray(dm2, dtype=np.float32), 0.0)
                    for label, got_t, ref_t in (
                        ("dQ", dqkvg[:, :, 0], ref_dqkvg[:, :, 0]),
                        ("dK", dqkvg[:, :, 1], ref_dqkvg[:, :, 1]),
                        ("dV", dqkvg[:, :, 2], ref_dqkvg[:, :, 2]),
                        ("dGate", dqkvg[:, :, 3], ref_dqkvg[:, :, 3]),
                        ("dGateBias", dgb, ref_dgb),
                        ("dBias", db2, ref_db2),
                    ):
                        self.assertTrue(
                            metal_utils._tensor_parity_ok(got_t, ref_t),
                            f"Fused QKVG D={head_dim} {label} parity failed",
                        )


if __name__ == "__main__":
    unittest.main()
