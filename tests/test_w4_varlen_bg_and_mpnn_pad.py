"""Wave 4 Lane 4C unit tests for default-auto MPNN padding & background monomer/MPNN precompile."""
from __future__ import annotations

import json
import os
from pathlib import Path
import random
import tempfile
import unittest
from unittest.mock import patch

import jax
import numpy as np
from colabdesign import mk_afdesign_model
from colabdesign.mpnn import mk_mpnn_model

from functions import colabdesign_utils as cdu
from functions import mpnn_patches, runtime_lifecycle

ROOT = Path(__file__).resolve().parents[1]


class TestW4MpnnAutoPaddingAndBgPrecompile(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text())
        self.settings["num_recycles_validation"] = 2
        self.pdb = str(ROOT / "example/PDL1.pdb")
        self.prev_mpnn_range = mpnn_patches._MPNN_TOTAL_LENGTH_RANGE

    def tearDown(self):
        mpnn_patches._MPNN_TOTAL_LENGTH_RANGE = self.prev_mpnn_range

    def test_mpnn_auto_padding_policy_buckets_varlen_and_keeps_fixed_exact(self):
        # PD-L1 [65..140] -> total [180..255]: collapses into 1 bucket cap=256!
        mpnn_patches.configure_mpnn_length_range(180, 255)
        caps = {
            mpnn_patches.resolve_mpnn_capacity(n, k_neighbors=64, environ={})
            for n in (180, 195, 215, 231, 255)
        }
        self.assertEqual(caps, {(256, True)})

        # Fixed-length range stays strictly exact (no padding)
        cap_fix, act_fix = mpnn_patches.resolve_mpnn_capacity(220, k_neighbors=64, length_range=(220, 220), environ={})
        self.assertEqual((cap_fix, act_fix), (220, False))

        # Explicit off disables padding
        cap_off, act_off = mpnn_patches.resolve_mpnn_capacity(
            200, k_neighbors=64, length_range=(180, 255), environ={"FREEBINDCRAFT_PAD_MPNN": "off"}
        )
        self.assertEqual((cap_off, act_off), (200, False))

        # Non-threefry PRNG fails closed in auto mode
        with patch.object(mpnn_patches, "_is_threefry_prng_active", return_value=False):
            cap_nf, act_nf = mpnn_patches.resolve_mpnn_capacity(200, k_neighbors=64, length_range=(180, 255), environ={})
            self.assertEqual((cap_nf, act_nf), (200, False))

    def test_mpnn_seeded_ar_equivalence_and_bg_precompile_key_match(self):
        mpnn_patches.install_mpnn_hooks()
        mpnn_patches.configure_mpnn_length_range(180, 255)
        m = mk_mpnn_model(backbone_noise=0.0, model_name="v_48_020", weights="soluble")
        adv = dict(self.settings, num_seqs=4, sampling_temp=0.1, backbone_noise=0.0, model_path="v_48_020", mpnn_weights="soluble")

        orig_cache = dict(cdu._MPNN_MODEL_CACHE)
        cache_key = (0.0, "v_48_020", "soluble", jax.default_backend())
        cdu._MPNN_MODEL_CACHE[cache_key] = m
        try:
            # 1. Background precompile populates _BoundedJitCache WITHOUT mutating m._inputs
            m._inputs = {"sentinel": "untouched"}
            ok = runtime_lifecycle.precompile_mpnn_background(115, 100, adv, cdu_mod=cdu)
            self.assertTrue(ok)
            self.assertEqual(m._inputs, {"sentinel": "untouched"})
            self.assertEqual(m._sample_parallel._cache_size(), 1)
            self.assertEqual(m._sample_parallel.misses, 1)

            # 2. Second background call for a different length in the same bucket skips cleanly
            ok2 = runtime_lifecycle.precompile_mpnn_background(115, 130, adv, cdu_mod=cdu)
            self.assertTrue(ok2)
            self.assertEqual(m._sample_parallel._cache_size(), 1)
            self.assertEqual(m._sample_parallel.misses, 1)

            # 3. Foreground sample_parallel hits the EXACT precompiled slot (0 new misses!)
            with tempfile.TemporaryDirectory() as td:
                pdb = os.path.join(td, "traj.pdb")
                runtime_lifecycle._write_synthetic_two_chain_pdb(pdb, 115, 107)
                mpnn_patches.prepare_mpnn_inputs(m, pdb_filename=pdb, chain="A,B", fix_pos="A", rm_aa="C")
                k = jax.random.PRNGKey(123)
                hits_before = m._sample_parallel.hits
                misses_before = m._sample_parallel.misses
                out_pad = m.sample_parallel(batch=4, temperature=0.1, key=k)
                self.assertEqual(m._sample_parallel.hits, hits_before + 1)
                self.assertEqual(m._sample_parallel.misses, misses_before)

                # Compare against exact unpadded output under the same key
                with patch.dict(os.environ, {"FREEBINDCRAFT_PAD_MPNN": "off"}):
                    out_ref = m.sample_parallel(batch=4, temperature=0.1, key=k)
                np.testing.assert_array_equal(out_pad["seq"], out_ref["seq"])
                np.testing.assert_array_equal(out_pad["decoding_order"], out_ref["decoding_order"])
                self.assertLess(float(np.max(np.abs(out_pad["logits"] - out_ref["logits"]))), 2e-2)
                self.assertLess(float(np.max(np.abs(out_pad["score"] - out_ref["score"]))), 1e-3)
        finally:
            cdu._MPNN_MODEL_CACHE.clear()
            cdu._MPNN_MODEL_CACHE.update(orig_cache)

    def test_bg_monomer_precompile_and_opt_out_preserve_rng(self):
        np.random.seed(999111)
        random.seed(999111)
        np_before = np.random.get_state()
        py_before = random.getstate()

        val_rt = cdu.ValidationModelRuntime(max_cached_lengths=3, max_binder_lengths=3, length_range=(65, 140))
        roles_called = []
        with (
            patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)),
            patch.object(
                runtime_lifecycle,
                "precompile_af_model_fn",
                side_effect=lambda m, **kw: (roles_called.append((getattr(m, "protocol", ""), kw.get("shape_key"))), True)[1],
            ),
            patch.object(runtime_lifecycle, "precompile_mpnn_background", return_value=True) as mock_bg_mpnn,
        ):
            ok = runtime_lifecycle.precompile_val_complex_background(
                self.pdb, "A", 116, self.settings, False,
                validation_runtime=val_rt, cdu_mod=cdu,
            )
            self.assertTrue(ok)
            self.assertTrue(val_rt.has_warm_complex(self.pdb, "A", 116))
            self.assertTrue(val_rt.has_warm_binder(116))
            self.assertTrue(val_rt.has_warm_binder(107))  # Same monomer bucket!
            self.assertEqual([r[0] for r in roles_called], ["binder", "hallucination"])
            mock_bg_mpnn.assert_called_once()

            # Calling precompile_val_binder_background again for same bucket is an instant no-op
            roles_called.clear()
            self.assertTrue(
                runtime_lifecycle.precompile_val_binder_background(
                    107, self.settings, False, validation_runtime=val_rt, cdu_mod=cdu
                )
            )
            self.assertEqual(roles_called, [])

            # Opt-out env suppresses monomer background precompile
            with patch.dict(os.environ, {"BINDCRAFT_DISABLE_BG_MONOMER_COMPILE": "1"}):
                self.assertFalse(
                    runtime_lifecycle.precompile_val_binder_background(
                        68, self.settings, False, validation_runtime=val_rt, cdu_mod=cdu
                    )
                )
                self.assertFalse(val_rt.has_warm_binder(68))

        np_after = np.random.get_state()
        py_after = random.getstate()
        self.assertEqual(np_before[0], np_after[0])
        np.testing.assert_array_equal(np_before[1], np_after[1])
        self.assertEqual(np_before[2:], np_after[2:])
        self.assertEqual(py_before, py_after)

    def test_mpnn_auto_padding_requires_partitionable_threefry(self):
        """MUST-FIX #5: PAD_MPNN=auto must fall back to exact lengths when partitionable Threefry is off/unknown."""
        import subprocess
        import sys
        from types import SimpleNamespace

        mpnn_patches.configure_mpnn_length_range(180, 255)
        # 1) Explicit env JAX_THREEFRY_PARTITIONABLE=0 disables auto padding
        self.assertEqual(
            mpnn_patches.resolve_mpnn_capacity(
                200, k_neighbors=64, length_range=(180, 255), environ={"JAX_THREEFRY_PARTITIONABLE": "0"}
            ),
            (200, False),
        )
        # 2) Live jax.config.jax_threefry_partitionable=False disables auto padding even with empty environ
        with jax.threefry_partitionable(False):
            self.assertEqual(
                mpnn_patches.resolve_mpnn_capacity(200, k_neighbors=64, length_range=(180, 255), environ={}),
                (200, False),
            )
            # Explicit FREEBINDCRAFT_PAD_MPNN=on still honors explicit opt-in
            self.assertEqual(
                mpnn_patches.resolve_mpnn_capacity(
                    200, k_neighbors=64, length_range=(180, 255), environ={"FREEBINDCRAFT_PAD_MPNN": "on"}
                ),
                (256, True),
            )
        # 3) Unknown / missing setting (None or jax not loaded) fails closed to exact length
        fake_unknown_jax = SimpleNamespace(
            config=SimpleNamespace(jax_default_prng_impl="threefry2x32", jax_threefry_partitionable=None)
        )
        with patch.dict(sys.modules, {"jax": fake_unknown_jax}):
            self.assertEqual(
                mpnn_patches.resolve_mpnn_capacity(200, k_neighbors=64, length_range=(180, 255), environ={}),
                (200, False),
            )
        with patch.dict(sys.modules, {"jax": None}):
            self.assertEqual(
                mpnn_patches.resolve_mpnn_capacity(200, k_neighbors=64, length_range=(180, 255), environ={}),
                (200, False),
            )
        # 4) Fresh subprocess initialized with JAX_THREEFRY_PARTITIONABLE=0 falls back to exact length
        sub_env = dict(os.environ)
        sub_env["JAX_THREEFRY_PARTITIONABLE"] = "0"
        sub_env.pop("FREEBINDCRAFT_PAD_MPNN", None)
        proc = subprocess.run(
            [
                sys.executable,
                "-c",
                "import jax; from functions import mpnn_patches; "
                "assert jax.config.jax_threefry_partitionable is False; "
                "cap, act = mpnn_patches.resolve_mpnn_capacity(200, k_neighbors=64, length_range=(180, 255), environ={}); "
                "assert (cap, act) == (200, False), (cap, act)",
            ],
            cwd=str(ROOT),
            env=sub_env,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, f"Subprocess failed:\n{proc.stdout}\n{proc.stderr}")

    def test_bg_mpnn_precompile_cache_only_main_thread_preload_and_canonical_key(self):
        """MUST-FIX #1 + SIMPLIFY #4/#5: Bg MPNN is cache-only, zero RNG/device_put, shares canonical key."""
        adv = dict(
            self.settings,
            num_seqs=4,
            sampling_temp=0.1,
            backbone_noise=0.0,
            model_path="v_48_020",
            mpnn_weights="soluble",
        )
        cache_key = (0.0, "v_48_020", "soluble", jax.default_backend())
        orig_cache = dict(cdu._MPNN_MODEL_CACHE)
        try:
            # 1) On cold cache miss, precompile_mpnn_background MUST return False without calling
            #    mk_mpnn_model or touching global np.random / random state.
            cdu._MPNN_MODEL_CACHE.pop(cache_key, None)
            with patch.object(cdu, "mk_mpnn_model", side_effect=AssertionError("bg must not construct MPNN")), \
                 patch.object(np.random, "set_state", side_effect=AssertionError("bg must not mutate global RNG")):
                self.assertFalse(runtime_lifecycle.precompile_mpnn_background(115, 100, adv, cdu_mod=cdu))

            # 2) Main-thread preload_mpnn_model constructs & upgrades resident MPNN preserving RNG state
            np.random.seed(424242)
            random.seed(424242)
            np_before = np.random.get_state()
            py_before = random.getstate()
            self.assertTrue(runtime_lifecycle.preload_mpnn_model(adv, cdu_mod=cdu))
            np_after = np.random.get_state()
            py_after = random.getstate()
            self.assertEqual(np_before[0], np_after[0])
            np.testing.assert_array_equal(np_before[1], np_after[1])
            self.assertEqual(np_before[2:], np_after[2:])
            self.assertEqual(py_before, py_after)
            self.assertIn(cache_key, cdu._MPNN_MODEL_CACHE)

            # 3) Background precompile now succeeds strictly cache-only with ZERO mk_mpnn_model,
            #    ZERO global RNG mutation, and ZERO jax.device_put!
            mpnn_patches.configure_mpnn_length_range(180, 255)
            recorded_bg_keys = []
            orig_lock = runtime_lifecycle.compile_shape_lock

            def _capture_lock(name, *a, **kw):
                recorded_bg_keys.append(name)
                return orig_lock(name, *a, **kw)

            with patch.object(cdu, "mk_mpnn_model", side_effect=AssertionError("bg must not construct MPNN")), \
                 patch.object(np.random, "set_state", side_effect=AssertionError("bg must not mutate global RNG")), \
                 patch.object(jax, "device_put", side_effect=AssertionError("bg must not issue jax.device_put")), \
                 patch.object(runtime_lifecycle, "compile_shape_lock", side_effect=_capture_lock):
                self.assertTrue(runtime_lifecycle.precompile_mpnn_background(115, 100, adv, cdu_mod=cdu))

            # 4) SIMPLIFY #4: precompile_mpnn_shape uses the exact same canonical shape key!
            recorded_warmup_keys = []

            def _capture_warmup_lock(name, *a, **kw):
                recorded_warmup_keys.append(name)
                return orig_lock(name, *a, **kw)

            m = cdu._MPNN_MODEL_CACHE[cache_key]
            with patch.object(runtime_lifecycle, "compile_shape_lock", side_effect=_capture_warmup_lock):
                self.assertTrue(runtime_lifecycle.precompile_mpnn_shape(m, 115, 100, adv, cdu_mod=cdu))
            self.assertEqual(recorded_bg_keys, recorded_warmup_keys)
            self.assertEqual(
                recorded_bg_keys[0],
                ("mpnn_sample", runtime_lifecycle.build_mpnn_shape_key(256, 4, adv, backend=jax.default_backend())),
            )

            # 5) bindcraft.py preloads MPNN on main thread before submit_after_step1
            bc_src = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
            self.assertIn("preload_mpnn_model", bc_src)
            self.assertLess(bc_src.index("preload_mpnn_model"), bc_src.index("submit_after_step1"))
        finally:
            cdu._MPNN_MODEL_CACHE.clear()
            cdu._MPNN_MODEL_CACHE.update(orig_cache)

    def test_pure_abstract_bg_lowering_with_no_cpu_backend_executes_zero_device_ops(self):
        """Pure-abstract bg lowering under JAX_PLATFORMS=cuda (no CPU backend): zero device_put / PRNG kernels."""
        from types import SimpleNamespace
        from functions import val_scan

        orig_devices = jax.devices
        orig_prng_key = jax.random.PRNGKey
        eager_prng_calls = []

        def _devices_no_cpu(backend=None):
            if backend == "cpu":
                return []
            return orig_devices(backend)

        def _guard_prng_key(*args, **kwargs):
            res = orig_prng_key(*args, **kwargs)
            if not isinstance(res, jax.core.Tracer):
                eager_prng_calls.append(res)
            return res

        # Build lightweight realistic validation-only model stub (no real AF2 weights needed)
        fake_inputs = {
            "residue_index": np.arange(12, dtype=np.int32),
            "aatype": np.zeros((12,), dtype=np.int32),
            "extra_msa_mask": np.zeros((1, 12), dtype=np.float32),
            "batch": {"all_atom_positions": np.zeros((12, 37, 3), dtype=np.float32)},
        }
        lower_received = []

        class _FakeCompiled:
            def compile(self):
                return self

        class _FakeFn:
            def lower(self, *args, **kwargs):
                lower_received.append((args, kwargs))
                return _FakeCompiled()

        fake_val_model = SimpleNamespace(
            _args={"use_dgram": True, "use_initial_guess": True, "use_initial_atom_pos": True},
            _inputs=fake_inputs,
            _params={"seq": np.zeros((1, 12, 20), dtype=np.float32)},
            _model_params=[{"w": np.zeros((2,), dtype=np.float32)}],
            _model={"fn": _FakeFn()},
            opt={"num_recycles": 3, "hard": 1.0, "soft": 0.0, "temp": 1.0, "dropout": False, "pssm_hard": True},
        )

        with patch.object(jax, "devices", side_effect=_devices_no_cpu), \
             patch.object(jax, "device_put", side_effect=AssertionError("must not call jax.device_put")), \
             patch.object(jax.numpy, "asarray", side_effect=AssertionError("must not call jnp.asarray")), \
             patch.object(jax.numpy, "zeros", side_effect=AssertionError("must not call jnp.zeros")), \
             patch.object(jax.numpy, "stack", side_effect=AssertionError("must not call jnp.stack")), \
             patch.object(jax.random, "PRNGKey", side_effect=_guard_prng_key):
            # 1) MPNN dummy keys are pure ShapeDtypeStruct via jax.eval_shape
            mpnn_keys = runtime_lifecycle._build_mpnn_dummy_keys(jax, 4)
            self.assertIsInstance(mpnn_keys, jax.ShapeDtypeStruct)
            self.assertEqual(mpnn_keys.shape[0], 4)

            # 2) val_scan.build_validation_scan_precompile_args produces pure ShapeDtypeStruct args
            p_copy, _mp0, sh_in, init_prev, dummy_keys, _is_se, _ctx = (
                val_scan.build_validation_scan_precompile_args(fake_val_model, num_recycles=3, cdu_mod=cdu)
            )
            self.assertIsInstance(p_copy["seq"], jax.ShapeDtypeStruct)
            self.assertIsInstance(sh_in["initial_atom_pos"], jax.ShapeDtypeStruct)
            self.assertIsInstance(dummy_keys, jax.ShapeDtypeStruct)
            self.assertEqual(dummy_keys.shape[0], 4)
            for k_name in ("prev_msa_first_row", "prev_pair", "prev_pos", "prev_dgram"):
                self.assertIsInstance(init_prev[k_name], jax.ShapeDtypeStruct)

            # 3) Single-pass precompile_af_model_fn also lowers strictly with ShapeDtypeStruct args
            ok = runtime_lifecycle.precompile_af_model_fn(
                fake_val_model, role="fn", blocking=True, record_marker=False, cdu_mod=cdu
            )
            self.assertTrue(ok)
            self.assertEqual(len(lower_received), 1)
            low_params, _low_mp0, low_inputs, low_key = lower_received[0][0]
            self.assertIsInstance(low_params["seq"], jax.ShapeDtypeStruct)
            self.assertIsInstance(low_inputs["initial_atom_pos"], jax.ShapeDtypeStruct)
            self.assertIsInstance(low_inputs["prev"]["prev_pos"], jax.ShapeDtypeStruct)
            self.assertIsInstance(low_key, jax.ShapeDtypeStruct)

        self.assertEqual(eager_prng_calls, [], "PRNGKey must only be traced inside jax.eval_shape")


if __name__ == "__main__":
    unittest.main()
