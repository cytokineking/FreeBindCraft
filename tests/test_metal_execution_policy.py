"""Policy and memory decisions without a GPU or an installed dependency."""
import importlib.util
import hashlib
import json
import os
import sys
import types
from pathlib import Path
import unittest
from unittest.mock import patch
import warnings
import numpy as np

path = Path(__file__).resolve().parents[1] / 'installation/colabdesign-metal/metal_execution_policy.py'
spec = importlib.util.spec_from_file_location('metal_execution_policy', path)
policy = importlib.util.module_from_spec(spec)
spec.loader.exec_module(policy)


class Config(dict):
    __getattr__ = dict.__getitem__
    __setattr__ = dict.__setitem__


class MetalExecutionPolicyTests(unittest.TestCase):
    def setUp(self):
        environment = patch.dict(os.environ, {'FREEBINDCRAFT_METAL_CHUNKING': '0'})
        environment.start()
        self.addCleanup(environment.stop)

    def test_metal_is_unchunked_at_and_above_old_boundary(self):
        for length in (128, 383, 384, 385, 406):
            with self.subTest(length=length):
                config = Config(subbatch_size=4)
                changed, route = policy.select_global_policy(config, length, 'metal')
                self.assertTrue(changed)
                self.assertIsNone(config.subbatch_size)
                self.assertEqual(route['total_residues'], length)
                self.assertIsNone(route['global_subbatch_size'])

    def test_other_backends_keep_length_cutoff(self):
        for backend in ('cpu', 'gpu', 'cuda'):
            for length, expected in ((384, None), (385, 4)):
                with self.subTest(backend=backend, length=length):
                    config = Config(subbatch_size=None)
                    _, route = policy.select_global_policy(config, length, backend)
                    self.assertEqual(config.subbatch_size, expected)
                    self.assertEqual(route['global_subbatch_size'], expected)

    def test_chunking_opt_in_restores_original_size_cutoff(self):
        with patch.dict(os.environ, {'FREEBINDCRAFT_METAL_CHUNKING': '1'}):
            for length, expected in ((146, None), (384, None), (385, 4), (406, 4)):
                with self.subTest(length=length):
                    config = Config(subbatch_size=None)
                    _, route = policy.select_global_policy(config, length, 'metal')
                    self.assertEqual(config.subbatch_size, expected)
                    self.assertEqual(route['global_subbatch_size'], expected)

    def test_reuse_detects_policy_changes_even_with_an_aliased_config(self):
        config = Config(subbatch_size=None)
        changed, _ = policy.select_global_policy(config, 384, 'cpu')
        self.assertFalse(changed)
        changed, _ = policy.select_global_policy(config, 385, 'cpu')
        self.assertTrue(changed)
        changed, _ = policy.select_global_policy(config, 384, 'cpu')
        self.assertTrue(changed)
        changed, route = policy.select_global_policy(config, 406, 'metal')
        self.assertFalse(changed)
        self.assertEqual(route['total_residues'], 406)

    def test_memory_preflight_respects_headroom_and_limits(self):
        g = 1024 ** 3
        result = policy.assess_metal_memory(406, 4, 2, total_bytes=128*g,
                                           available_bytes=80*g,
                                           system_claimed_bytes=48*g,
                                           process_bytes=0,
                                           system_ceiling_bytes=104*g,
                                           rematerialization=True, recycles=1)
        self.assertEqual(result['status'], 'admitted')
        self.assertEqual(result['score_tensor_bytes'], 406**3 * 4 * 2)
        self.assertEqual(result['reserved_headroom_bytes'], 8*g)
        self.assertEqual(result['usable_bytes'], 56*g)
        self.assertEqual(result['recycles'], 1)
        self.assertEqual(result['estimated_working_set_bytes'], 30*g)
        self.assertIn('not a memory guarantee', result['measured_reference']['note'])
        with self.assertRaisesRegex(MemoryError, 'reduce the target size'):
            policy.assess_metal_memory(2048, 4, 2, total_bytes=16*g,
                                       available_bytes=5*g)
        with self.assertRaisesRegex(MemoryError, 'larger-memory host'):
            policy.assess_metal_memory(406, 4, 2, total_bytes=128*g,
                                       available_bytes=80*g,
                                       device_limit_bytes=100*1024**2,
                                       device_used_bytes=90*1024**2)

    def test_unknown_memory_does_not_invent_a_budget(self):
        result = policy.assess_metal_memory(406, 4, 2, total_bytes=None,
                                           available_bytes=None)
        self.assertEqual(result['status'], 'unknown')
        self.assertIsNone(result['device_limit_bytes'])
        self.assertNotIn('usable_bytes', result)
        self.assertIsNone(result['process_footprint_bytes'])

    def test_working_set_estimate_and_uncalibrated_modes(self):
        g = 1024 ** 3
        with self.assertRaisesRegex(MemoryError, 'estimated unchunked Metal working set'):
            policy.assess_metal_memory(406, 4, 2, total_bytes=32*g,
                                       available_bytes=20*g, process_bytes=0)
        for options in ({'rematerialization': False}, {'recycle_mode': 'backprop'}):
            with self.subTest(options=options):
                result = policy.assess_metal_memory(406, 4, 2, total_bytes=128*g,
                                                   available_bytes=80*g, **options)
                self.assertEqual(result['status'], 'unknown')
                self.assertIsNone(result['estimated_working_set_bytes'])

    def test_warm_model_counts_only_proven_overlap(self):
        g = 1024 ** 3
        common = dict(total_bytes=128*g, available_bytes=80*g,
                      system_claimed_bytes=50*g, system_ceiling_bytes=104*g,
                      process_ceiling_bytes=40*g)
        cold = policy.assess_metal_memory(406, 4, 2, process_bytes=5*g,
                                          retained_model_bytes=5*g, **common)
        warm = policy.assess_metal_memory(406, 4, 2, process_bytes=20*g,
                                          retained_model_bytes=20*g, **common)
        for result in (cold, warm):
            self.assertEqual(result['status'], 'admitted')
            self.assertEqual(result['projected_process_footprint_bytes'], 30*g)
        self.assertEqual(warm['estimated_additional_bytes'], 10*g)
        self.assertEqual(warm['projected_system_claimed_bytes'], 60*g)
        self.assertEqual(warm['unclassified_process_footprint_bytes'], 0)
        with self.assertRaisesRegex(MemoryError, 'process physical-footprint limit'):
            policy.assess_metal_memory(406, 4, 2, process_bytes=20*g,
                                       retained_model_bytes=0,
                                       nonreusable_process_bytes=20*g, **common)
        unknown = policy.assess_metal_memory(406, 4, 2, process_bytes=20*g,
                                             retained_model_bytes=0, **common)
        self.assertEqual(unknown['status'], 'unknown')
        self.assertEqual(unknown['credited_retained_model_bytes'], 0)
        self.assertEqual(unknown['projected_process_footprint_bytes'], 50*g)
        self.assertEqual(unknown['unclassified_process_footprint_bytes'], 20*g)

    def test_cache_and_device_bytes_are_not_silently_credited(self):
        g = 1024 ** 3
        common = dict(total_bytes=128*g, available_bytes=80*g,
                      process_bytes=20*g, retained_model_bytes=10*g,
                      process_ceiling_bytes=35*g, device_limit_bytes=1*g,
                      device_used_bytes=900*1024**2)
        result = policy.assess_metal_memory(406, 4, 2,
                                           reported_device_cache_bytes=10*g, **common)
        self.assertEqual(result['status'], 'unknown')
        self.assertEqual(result['projected_process_footprint_bytes'], 40*g)
        self.assertEqual(result['reported_device_cache_bytes'], 10*g)
        self.assertTrue(any('device buffers' in text for text in result['uncertainty']))
        result = policy.assess_metal_memory(
            406, 4, 2, reclaimable_process_cache_bytes=10*g,
            **{**common, 'device_used_bytes': 0})
        self.assertEqual(result['status'], 'admitted')
        self.assertEqual(result['projected_process_footprint_bytes'], 30*g)

    def test_physical_footprint_and_claimed_limit_use_comparable_metrics(self):
        g = 1024 ** 3
        with self.assertRaisesRegex(MemoryError, 'system claimed-memory limit'):
            policy.assess_metal_memory(406, 4, 2, total_bytes=128*g,
                available_bytes=80*g, process_bytes=5*g, retained_model_bytes=5*g,
                nonreusable_process_bytes=0, system_claimed_bytes=95*g,
                system_ceiling_bytes=104*g)
        unknown = policy.assess_metal_memory(406, 4, 2, total_bytes=128*g,
            available_bytes=80*g, process_bytes=5*g, retained_model_bytes=5*g,
            system_claimed_bytes=None, system_ceiling_bytes=104*g)
        self.assertEqual(unknown['status'], 'unknown')
        self.assertTrue(any('claimed memory is unavailable' in text
                            for text in unknown['uncertainty']))
        self.assertIsNone(unknown['system_claimed_bytes'])
        # A limit below the current measured footprint is not admitted even
        # when the retained model alone exceeds the empirical estimate.
        with self.assertRaisesRegex(MemoryError, 'process physical-footprint limit'):
            policy.assess_metal_memory(406, 4, 2, total_bytes=128*g,
                available_bytes=80*g, process_bytes=45*g, retained_model_bytes=45*g,
                process_ceiling_bytes=40*g)

    @unittest.skipUnless(sys.platform == 'darwin', 'macOS resident-page query')
    def test_retained_pages_deduplicate_aliases_and_ignore_views(self):
        model_array = np.ones(8 * 1024 ** 2, dtype=np.uint8)
        page = os.sysconf('SC_PAGE_SIZE')
        retained, evidence = policy._verified_retained_model_pages(
            {'weight': model_array, 'same_weight': model_array,
             'view': model_array[100:]})
        self.assertGreaterEqual(retained, model_array.nbytes - 2 * page)
        self.assertLessEqual(retained, model_array.nbytes)
        self.assertEqual(evidence['buffers_checked'], 1)
        self.assertGreater(evidence['pages_queried'], 0)
        self.assertIsInstance(policy._process_physical_footprint(), int)
        self.assertGreater(policy._system_claimed_memory(), 0)

    def test_numpy_shape_metadata_is_json_serializable(self):
        config = Config(subbatch_size=4)
        _, route = policy.select_global_policy(config, np.int64(406), 'metal')
        route['memory'] = policy.assess_metal_memory(
            np.int64(406), np.int64(4), np.int64(2), total_bytes=None,
            available_bytes=None, recycles=np.int64(1))
        self.assertEqual(json.loads(json.dumps(route))['total_residues'], 406)
        self.assertEqual(route['memory']['recycles'], 1)

    def test_flash_attention_branch_uses_calibrated_fbc4_envelope_and_scratch_bound(self):
        g = 1024 ** 3
        flash = policy.assess_metal_memory(
            406, 4, 2, total_bytes=128*g, available_bytes=80*g,
            system_claimed_bytes=20*g, process_bytes=0,
            system_ceiling_bytes=96*g, process_ceiling_bytes=36*g,
            rematerialization=True, recycles=1, flash_attention=True,
        )
        self.assertEqual(flash['status'], 'admitted')
        self.assertTrue(flash['flash_attention'])
        self.assertEqual(flash['score_tensor_bytes'], ((406 + 3) // 4) * 4 * (406 ** 2) * 2)
        self.assertEqual(flash['estimated_working_set_bytes'], 22*g)
        self.assertEqual(flash['measured_reference']['runtime'], 'metaljax 0.11.9+fbc4')

        # Dense (flash_attention=False) remains 30 GiB and rejects a 24 GiB process cap,
        # whereas flash_attention=True (22 GiB) is admitted under 24 GiB.
        admitted_flash = policy.assess_metal_memory(
            406, 4, 2, total_bytes=64*g, available_bytes=40*g,
            process_bytes=0, process_ceiling_bytes=24*g,
            rematerialization=True, flash_attention=True,
        )
        self.assertEqual(admitted_flash['status'], 'admitted')
        with self.assertRaisesRegex(MemoryError, 'FREEBINDCRAFT_METAL_CHUNKING=1'):
            policy.assess_metal_memory(
                406, 4, 2, total_bytes=64*g, available_bytes=40*g,
                process_bytes=0, process_ceiling_bytes=24*g,
                rematerialization=True, flash_attention=False,
            )

        # Default 75% system ceiling mirror in current_metal_memory when METALJAX_MEM_SYS_MB is unset
        import types
        fake_psutil = types.SimpleNamespace(
            virtual_memory=lambda: types.SimpleNamespace(total=128*g, available=80*g)
        )
        clean_env = {k: v for k, v in os.environ.items() if not k.startswith('METALJAX_MEM_')}
        with patch.dict(os.environ, clean_env, clear=True), \
             patch.dict(sys.modules, {'psutil': fake_psutil}), \
             patch.object(policy, '_verified_retained_model_pages', return_value=(None, {})), \
             patch.object(policy, '_process_physical_footprint', return_value=2*g), \
             patch.object(policy, '_system_claimed_memory', return_value=20*g):
            cur = policy.current_metal_memory(406, 4, 2, flash_attention=True)
        self.assertEqual(cur['system_ceiling_bytes'], int(128 * g * 0.75))
        self.assertEqual(cur['estimated_working_set_bytes'], 22 * g)

        # Parity between metal_execution_policy and design_workers.estimate_metal_working_set_gb
        # across the full (146, 256, 406, 512, 768, 1024) grid and all Flash / NAX combinations.
        dw_path = Path(__file__).resolve().parents[1] / 'functions/design_workers.py'
        dw_spec = importlib.util.spec_from_file_location('_parity_dw', dw_path)
        dw = importlib.util.module_from_spec(dw_spec)
        dw_spec.loader.exec_module(dw)
        for length in (146, 256, 406, 512, 768, 1024):
            for flash_flag, nax_flag in ((False, False), (True, False), (True, True)):
                with self.subTest(length=length, flash=flash_flag, nax=nax_flag):
                    pol_bytes = policy.assess_metal_memory(
                        length, 4, 2, total_bytes=512*g, available_bytes=500*g,
                        system_claimed_bytes=12*g, system_ceiling_bytes=450*g,
                        process_bytes=0, flash_attention=flash_flag, nax_qualified=nax_flag,
                    )['estimated_working_set_bytes']
                    dw_gb = dw.estimate_metal_working_set_gb(
                        length, flash_attention=flash_flag, nax_qualified=nax_flag, total_gb=512.0,
                    )
                    self.assertEqual(pol_bytes, int(dw_gb * g))

    def test_recalibrated_n_anchors_and_tier_admissions_across_hosts(self):
        g = 1024 ** 3
        # Exact calibrated BF16 H=4 design anchors on 128 GiB qualified M5 NAX:
        expected_nax_gib = {146: 8.4, 256: 14.5, 406: 22.0, 512: 29.0, 768: 44.0, 1024: 66.0}
        for n, exp_gib in expected_nax_gib.items():
            with self.subTest(anchor_n=n):
                res = policy.assess_metal_memory(
                    n, 4, 2, total_bytes=128*g, available_bytes=108*g,
                    process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
                    flash_attention=True, nax_qualified=True,
                )
                self.assertEqual(res['status'], 'admitted')
                self.assertEqual(res['estimated_working_set_bytes'], int(exp_gib * g))

        # 16 GiB Mac safely REFUSES N=256 (14.5 GiB > 12 GiB default ceiling and > 14 GiB avail-reserve)
        with self.assertRaisesRegex(MemoryError, 'FREEBINDCRAFT_METAL_CHUNKING=1'):
            policy.assess_metal_memory(
                256, 4, 2, total_bytes=16*g, available_bytes=14*g,
                process_bytes=0, system_claimed_bytes=2*g, system_ceiling_bytes=12*g,
                flash_attention=True, nax_qualified=True,
            )

        # 36 GiB NAX Mac ADMITS N=406 (22.0 GiB <= 27 GiB ceiling with clean claimed=3 GiB)
        res_36_406 = policy.assess_metal_memory(
            406, 4, 2, total_bytes=36*g, available_bytes=30*g,
            process_bytes=0, system_claimed_bytes=3*g, system_ceiling_bytes=27*g,
            flash_attention=True, nax_qualified=True,
        )
        self.assertEqual(res_36_406['status'], 'admitted')
        self.assertEqual(res_36_406['estimated_working_set_bytes'], 22*g)

        # 32 / 36 / 48 / 64 / 96 GiB hosts stay on conservative cubic (54.06 GiB) above N=406
        # until physically tested; only the measured 128 GiB+ solo M5 NAX tier unlocks 29/44/66 GiB!
        cubic_512 = int((6.0 + 24.0 * ((512 / 406.0) ** 3)) * g)
        for unmeasured_gib in (32, 36, 48, 64, 96):
            with self.subTest(unmeasured_host_512=unmeasured_gib):
                est = policy.estimate_metal_design_working_set_bytes(
                    512, 4, 2, flash_attention=True, nax_qualified=True,
                    total_bytes=unmeasured_gib * g, co_tenants=1,
                )
                self.assertEqual(est, cubic_512)
                if unmeasured_gib <= 64:
                    with self.assertRaisesRegex(MemoryError, 'estimated unchunked Metal working set'):
                        policy.assess_metal_memory(
                            512, 4, 2, total_bytes=unmeasured_gib*g, available_bytes=int(unmeasured_gib * 0.9 * g),
                            process_bytes=0, system_claimed_bytes=2*g,
                            system_ceiling_bytes=int(unmeasured_gib * 0.75 * g),
                            flash_attention=True, nax_qualified=True,
                        )
                else:
                    # 96 GiB host (72 GiB ceiling - 4 GiB claimed = 68 GiB) still charges conservative cubic 54.06 GiB (0 drift)
                    res_96 = policy.assess_metal_memory(
                        512, 4, 2, total_bytes=96*g, available_bytes=90*g,
                        process_bytes=0, system_claimed_bytes=4*g, system_ceiling_bytes=72*g,
                        flash_attention=True, nax_qualified=True,
                    )
                    self.assertEqual(res_96['estimated_working_set_bytes'], cubic_512)
                    self.assertEqual(res_96['large_n_drift_cushion_bytes'], 0)
                    self.assertFalse(res_96['large_n_nax_active'])

        # 128 GiB solo NAX Mac: admits N=512, N=768, N=1024 with 4 GiB drift cushion;
        # refuses N=1024 when claimed=30 GiB (96 - 30 - 4 drift = 62 < 66 GiB)!
        res_128_512 = policy.assess_metal_memory(
            512, 4, 2, total_bytes=128*g, available_bytes=108*g,
            process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
            flash_attention=True, nax_qualified=True, co_tenants=1,
        )
        self.assertEqual(res_128_512['status'], 'admitted')
        self.assertEqual(res_128_512['estimated_working_set_bytes'], 29*g)
        self.assertEqual(res_128_512['large_n_drift_cushion_bytes'], 4*g)
        self.assertTrue(res_128_512['large_n_nax_active'])

        # Explicit multi-worker packing (co_tenants >= 2) NEVER activates large-N relaxation even on 128 GiB NAX!
        res_128_512_k2 = policy.assess_metal_memory(
            512, 4, 2, total_bytes=128*g, available_bytes=108*g,
            process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
            flash_attention=True, nax_qualified=True, co_tenants=2,
        )
        self.assertEqual(res_128_512_k2['estimated_working_set_bytes'], cubic_512)
        self.assertEqual(res_128_512_k2['large_n_drift_cushion_bytes'], 0)
        self.assertFalse(res_128_512_k2['large_n_nax_active'])

        with self.assertRaisesRegex(MemoryError, 'system claimed-memory limit'):
            policy.assess_metal_memory(
                1024, 4, 2, total_bytes=128*g, available_bytes=98*g,
                process_bytes=0, system_claimed_bytes=30*g, system_ceiling_bytes=96*g,
                flash_attention=True, nax_qualified=True,
            )

        # Non-NAX / opt-in SG / FP32 / non-H4 / N > 1024 MUST stay on conservative cubic!
        sg_512 = policy.assess_metal_memory(
            512, 4, 2, total_bytes=128*g, available_bytes=108*g,
            process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
            flash_attention=True, nax_qualified=False,
        )
        self.assertEqual(sg_512['estimated_working_set_bytes'], cubic_512)
        with self.assertRaisesRegex(MemoryError, 'estimated unchunked Metal working set'):
            policy.assess_metal_memory(
                768, 4, 2, total_bytes=128*g, available_bytes=108*g,
                process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
                flash_attention=True, nax_qualified=False,
            )
        # N=1025 (> 1024) stays conservative cubic even on 128 GiB NAX
        with self.assertRaisesRegex(MemoryError, 'estimated unchunked Metal working set'):
            policy.assess_metal_memory(
                1025, 4, 2, total_bytes=128*g, available_bytes=108*g,
                process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
                flash_attention=True, nax_qualified=True,
            )

    def test_large_n_single_qualified_predicate_missing_measurements_and_skip_validation(self):
        g = 1024 ** 3
        # 1) Single qualified predicate: validation_only=True with remat=False or recycle_mode='backprop'
        #    MUST NOT get 44 GiB with zero drift cushion — falls back to conservative cubic (~85.72 GiB) & refuses!
        cubic_val_768 = int((4.5 + 12.0 * ((768 / 406.0) ** 3)) * g)
        for bad_kw in ({'rematerialization': False}, {'recycle_mode': 'backprop'}):
            with self.subTest(val_unqualified=bad_kw):
                est = policy.estimate_metal_validation_working_set_bytes(
                    768, 4, 2, flash_attention=True, nax_qualified=True,
                    total_bytes=128*g, co_tenants=1, **bad_kw,
                )
                self.assertEqual(est, cubic_val_768)
                with self.assertRaisesRegex(MemoryError, 'estimated unchunked Metal working set'):
                    policy.assess_metal_memory(
                        768, 4, 2, total_bytes=128*g, available_bytes=108*g,
                        process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
                        flash_attention=True, nax_qualified=True, validation_only=True,
                        **bad_kw,
                    )

        # 2) Validation at N=1024 with extra_msa_skip=True charges ~93 GiB (NOT hidden under 66 GiB!),
        #    while skip=False charges 66 GiB, and design (validation_only=False) stays 66 GiB even with skip=True!
        v1024_skip_off = policy.estimate_metal_validation_working_set_bytes(
            1024, 4, 2, flash_attention=True, extra_msa_skip=False,
            nax_qualified=True, total_bytes=128*g, co_tenants=1,
        )
        v1024_skip_on = policy.estimate_metal_validation_working_set_bytes(
            1024, 4, 2, flash_attention=True, extra_msa_skip=True,
            nax_qualified=True, total_bytes=128*g, co_tenants=1,
        )
        self.assertEqual(v1024_skip_off, 66 * g)
        self.assertEqual(v1024_skip_on, 93 * g)
        des_1024_skip_on = policy.assess_metal_memory(
            1024, 4, 2, total_bytes=128*g, available_bytes=108*g,
            process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
            flash_attention=True, nax_qualified=True, extra_msa_skip=True, validation_only=False,
        )
        self.assertEqual(des_1024_skip_on['status'], 'admitted')
        self.assertEqual(des_1024_skip_on['estimated_working_set_bytes'], 66 * g)
        with self.assertRaisesRegex(MemoryError, '93.00 GiB'):
            policy.assess_metal_memory(
                1024, 4, 2, total_bytes=128*g, available_bytes=108*g,
                process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
                flash_attention=True, nax_qualified=True, extra_msa_skip=True, validation_only=True,
            )

        # 3) Missing live headroom measurements at N > 406 MUST fail-closed (no 29/44/66 GiB admission!):
        #    - Missing available_bytes at N=768 -> falls back to cubic (~168.45 GiB) -> refuses under 96-20=76 GiB!
        with self.assertRaisesRegex(MemoryError, 'estimated unchunked Metal working set'):
            policy.assess_metal_memory(
                768, 4, 2, total_bytes=128*g, available_bytes=None,
                process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
                flash_attention=True, nax_qualified=True,
            )
        #    - Even on a huge host where cubic fits, missing available_bytes/system_claimed/system_ceiling
        #      MUST return status='unknown' with populated uncertainty and large_n_nax_active=False!
        cubic_768 = int((6.0 + 24.0 * ((768 / 406.0) ** 3)) * g)
        for missing_label, missing_kw in (
            ('missing_available', dict(available_bytes=None, system_claimed_bytes=20*g, system_ceiling_bytes=384*g)),
            ('missing_claimed', dict(available_bytes=500*g, system_claimed_bytes=None, system_ceiling_bytes=384*g)),
            ('missing_ceiling', dict(available_bytes=500*g, system_claimed_bytes=20*g, system_ceiling_bytes=None)),
        ):
            with self.subTest(missing=missing_label):
                res = policy.assess_metal_memory(
                    768, 4, 2, total_bytes=512*g, process_bytes=0,
                    flash_attention=True, nax_qualified=True, **missing_kw,
                )
                self.assertEqual(res['status'], 'unknown')
                self.assertFalse(res['large_n_nax_active'])
                self.assertEqual(res['large_n_drift_cushion_bytes'], 0)
                self.assertEqual(res['estimated_working_set_bytes'], cubic_768)
                self.assertTrue(res['uncertainty'])

        # 4) current_metal_memory reads BINDCRAFT_GPU_CO_TENANTS=2 and disables large-N relaxation!
        fake_psutil = types.SimpleNamespace(
            virtual_memory=lambda: types.SimpleNamespace(total=128*g, available=108*g)
        )
        clean_env = {k: v for k, v in os.environ.items() if not k.startswith(('METALJAX_MEM_', 'BINDCRAFT_GPU_CO_TENANTS'))}
        with patch.dict(os.environ, {**clean_env, 'BINDCRAFT_GPU_CO_TENANTS': '2'}, clear=True), \
             patch.dict(sys.modules, {'psutil': fake_psutil, 'functions.metal_utils': None}), \
             patch.object(policy, '_verified_retained_model_pages', return_value=(None, {})), \
             patch.object(policy, '_process_physical_footprint', return_value=0), \
             patch.object(policy, '_system_claimed_memory', return_value=20*g):
            cur_k2 = policy.current_metal_memory(512, 4, 2, flash_attention=True, nax_qualified=True)
        self.assertEqual(cur_k2['co_tenants'], 2)
        self.assertFalse(cur_k2['large_n_nax_active'])
        self.assertEqual(cur_k2['estimated_working_set_bytes'], int((6.0 + 24.0 * ((512 / 406.0) ** 3)) * g))

    def test_validation_only_curves_and_skips_backward_dbpart_hard_bound(self):
        g = 1024 ** 3
        # Exact V_quad(N) checkpoints at N=146 (5.34 GiB) and N=406 (11.50 / 15.10 GiB)
        v146 = policy.estimate_metal_validation_working_set_bytes(146, 4, 2, flash_attention=True, extra_msa_skip=False)
        self.assertAlmostEqual(v146 / g, 5.34, places=2)
        v406_off = policy.estimate_metal_validation_working_set_bytes(406, 4, 2, flash_attention=True, extra_msa_skip=False)
        v406_on = policy.estimate_metal_validation_working_set_bytes(406, 4, 2, flash_attention=True, extra_msa_skip=True)
        self.assertAlmostEqual(v406_off / g, 11.50, places=6)
        self.assertAlmostEqual(v406_on / g, 15.10, places=6)

        # Above 406 on qualified M5 NAX: conservative max(D_nax(N), V_quad(N))
        for n, exp_gib in ((512, 29.0), (768, 44.0), (1024, 66.0)):
            v_hi = policy.estimate_metal_validation_working_set_bytes(
                n, 4, 2, flash_attention=True, extra_msa_skip=False, nax_qualified=True, total_bytes=128*g,
            )
            self.assertEqual(v_hi, int(exp_gib * g))

        # Forward-only validation MUST NOT charge backward dBpart (2.0 GiB at N=1024)!
        # With device_limit_bytes=512 MiB, design (validation_only=False) refuses on 2.0 GiB dBpart,
        # while validation_only=True only charges forward output + normalizer (~288 MiB) and admits!
        val_res = policy.assess_metal_memory(
            1024, 4, 2, total_bytes=128*g, available_bytes=108*g,
            process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
            device_limit_bytes=512 * (1024 ** 2),
            flash_attention=True, nax_qualified=True, validation_only=True,
        )
        self.assertEqual(val_res['status'], 'admitted')
        self.assertLess(val_res['score_tensor_bytes'], 512 * (1024 ** 2))
        with self.assertRaisesRegex(MemoryError, 'device limit'):
            policy.assess_metal_memory(
                1024, 4, 2, total_bytes=128*g, available_bytes=108*g,
                process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
                device_limit_bytes=512 * (1024 ** 2),
                flash_attention=True, nax_qualified=True, validation_only=False,
            )

    def test_extra_msa_skip_guard_and_misspelled_override_rejection(self):
        g = 1024 ** 3
        for small_gib in (16, 24, 32, 36):
            allowed, info = policy.should_enable_metal_extra_msa_skip(
                total_bytes=small_gib*g, available_bytes=int(small_gib * 0.8 * g),
                system_claimed_bytes=3*g, environ={},
            )
            self.assertFalse(allowed)
            self.assertEqual(info['reason'], 'constrained_unified_memory')

            # Misspelled FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP / FREEBINDCRAFT_EXTRA_MSA_SKIP MUST NOT force-enable!
            for env_var in ('FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP', 'FREEBINDCRAFT_EXTRA_MSA_SKIP'):
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter('always')
                    bad_allowed, bad_info = policy.should_enable_metal_extra_msa_skip(
                        total_bytes=small_gib*g, available_bytes=int(small_gib * 0.8 * g),
                        system_claimed_bytes=3*g, environ={env_var: 'typo'},
                    )
                self.assertFalse(bad_allowed)
                self.assertEqual(bad_info['reason'], 'constrained_unified_memory')
                self.assertTrue(any(env_var in str(w.message) for w in caught))

            # Explicit valid override '1' forces enable cleanly
            forced, f_info = policy.should_enable_metal_extra_msa_skip(
                total_bytes=small_gib*g, available_bytes=int(small_gib * 0.5 * g),
                system_claimed_bytes=6*g, environ={'FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP': '1'},
            )
            self.assertTrue(forced)
            self.assertEqual(f_info['reason'], 'explicit_env_forced')

        # 64 GiB roomy host allowed by default, explicit '0' disables cleanly
        ok_64, ok_info = policy.should_enable_metal_extra_msa_skip(
            total_bytes=64*g, available_bytes=48*g, system_claimed_bytes=10*g, environ={},
        )
        self.assertTrue(ok_64)
        self.assertEqual(ok_info['reason'], 'sufficient_unified_memory')
        off_64, off_info = policy.should_enable_metal_extra_msa_skip(
            total_bytes=64*g, available_bytes=48*g, system_claimed_bytes=10*g,
            environ={'FREEBINDCRAFT_METAL_EXTRA_MSA_SKIP': 'off'},
        )
        self.assertFalse(off_64)
        self.assertEqual(off_info['reason'], 'explicit_env_disabled')

        # Known total_bytes=128 GiB with BOTH live headroom measurements missing MUST fail conservative!
        miss_128, miss_info = policy.should_enable_metal_extra_msa_skip(
            total_bytes=128*g, available_bytes=None, system_claimed_bytes=None, environ={},
        )
        self.assertFalse(miss_128)
        self.assertEqual(miss_info['reason'], 'missing_live_memory_telemetry')

    def test_shared_flash_selection_matrix_agrees_across_policy_planner_and_metal_utils(self):
        dw_path = Path(__file__).resolve().parents[1] / 'functions/design_workers.py'
        dw_spec = importlib.util.spec_from_file_location('_sel_parity_dw', dw_path)
        dw = importlib.util.module_from_spec(dw_spec)
        dw_spec.loader.exec_module(dw)
        from functions import metal_utils

        # Matrix covering all capability/override edge cases + normal fbc4/fbc5 paths:
        # (label, caps, env, exp_backend, exp_has_flash, exp_mem_credit, exp_nax_qual, exp_r2_qkvg)
        cases = [
            ('legacy_nax_0x12', 0x12, {}, 'nax', True, False, False, False),
            ('fbc4_0x1f_force_sg_1', 0x1F, {'METALJAX_FORCE_SIMDGROUP_FLASH': '1'}, 'nax', True, True, True, True),
            ('fbc5_0x3f_force_sg_true_ignored', 0x3F, {'METALJAX_FORCE_SIMDGROUP_FLASH': 'true'}, 'nax', True, True, True, True),
            ('fbc5_0x3f_force_sg_1', 0x3F, {'METALJAX_FORCE_SIMDGROUP_FLASH': '1'}, 'simdgroup', True, True, False, True),
            ('fbc5_0x35_force_sg_true_ignored', 0x35, {'METALJAX_FORCE_SIMDGROUP_FLASH': 'true'}, 'none', False, False, False, False),
            ('fbc5_0x35_force_sg_1', 0x35, {'METALJAX_FORCE_SIMDGROUP_FLASH': '1'}, 'simdgroup', True, True, False, True),
            ('fbc4_0x1f_qkvg_n_not_false', 0x1F, {'FREEBINDCRAFT_METAL_FLASH_QKVG': 'n'}, 'nax', True, True, True, True),
            ('fbc4_0x1f_qkvg_0_disables_d16', 0x1F, {'FREEBINDCRAFT_METAL_FLASH_QKVG': '0'}, 'nax', True, False, False, False),
            ('fbc5_0x35_sg1_qkvg_0_keeps_d16', 0x35, {'FREEBINDCRAFT_METAL_SIMDGROUP_FLASH': '1', 'FREEBINDCRAFT_METAL_FLASH_QKVG': '0'}, 'simdgroup', True, True, False, False),
            ('fast_kernels_0_disables_all', 0x3F, {'FREEBINDCRAFT_METAL_FAST_KERNELS': '0'}, 'none', False, False, False, False),
            ('flash_attn_0_disables_all', 0x3F, {'FREEBINDCRAFT_METAL_FLASH_ATTN': '0'}, 'none', False, False, False, False),
        ]
        for label, caps, env, exp_be, exp_hf, exp_mc, exp_nq, exp_qkvg in cases:
            with self.subTest(case=label, caps=hex(caps), env=env):
                sel = policy.resolve_metal_flash_selection(caps, env)
                self.assertEqual(sel['backend'], exp_be)
                self.assertEqual(sel['has_flash'], exp_hf)
                self.assertEqual(sel['flash_memory_credit'], exp_mc)
                self.assertEqual(sel['nax_qualified'], exp_nq)
                self.assertEqual(sel['r2_qkvg_eligible'], exp_qkvg)

                # Planner (`design_workers._metal_flash_plan_flags`) agrees 100%
                plan_flash, plan_nax = dw._metal_flash_plan_flags(
                    {'metal_fbc_caps': caps}, fast_kernels_enabled=True, environ=env,
                )
                self.assertEqual((plan_flash, plan_nax), (exp_mc, exp_nq))

                # Runtime (`metal_utils.metal_effective_flash_info`) agrees 100%
                mu_info = metal_utils.metal_effective_flash_info(caps=caps, environ=env)
                self.assertEqual(mu_info['backend'], exp_be)
                self.assertEqual(mu_info['has_flash'], exp_hf)
                self.assertEqual(mu_info['flash_memory_credit'], exp_mc)
                self.assertEqual(mu_info['nax_qualified'], exp_nq)
                self.assertEqual(mu_info['r2_qkvg_eligible'], exp_qkvg)

                # Prep (`policy.resolve_prep_flash_flags`) agrees 100% when active & verified
                active_info = dict(mu_info, verified=True, active=exp_hf)
                fake_mu = types.SimpleNamespace(metal_effective_flash_info=lambda _i=active_info: _i)
                with patch.dict(sys.modules, {'functions.metal_utils': fake_mu}):
                    prep_flash, prep_nax = policy.resolve_prep_flash_flags(True, environ=env)
                self.assertEqual((prep_flash, prep_nax), (exp_mc, exp_nq))

    def test_failed_flash_probe_forces_dense_reassessment_in_current_metal_memory(self):
        g = 1024 ** 3
        fake_psutil = types.SimpleNamespace(
            virtual_memory=lambda: types.SimpleNamespace(total=64*g, available=48*g)
        )
        fake_metal_utils = types.SimpleNamespace(
            metal_effective_flash_info=lambda: {
                'backend': 'simdgroup',
                'eligible': True,
                'nax_available': False,
                'simdgroup_available': True,
                'simdgroup_opt_in': True,
                'r2_qkvg_eligible': True,
                'verified': False,
                'active': False,
            }
        )
        clean_env = {k: v for k, v in os.environ.items() if not k.startswith('METALJAX_MEM_')}
        with patch.dict(os.environ, {**clean_env, 'METALJAX_MEM_BUDGET_MB': '24576'}, clear=True), \
             patch.dict(sys.modules, {'psutil': fake_psutil, 'functions.metal_utils': fake_metal_utils}), \
             patch.object(policy, '_verified_retained_model_pages', return_value=(None, {})), \
             patch.object(policy, '_process_physical_footprint', return_value=0), \
             patch.object(policy, '_system_claimed_memory', return_value=10*g):
            # Even if caller passes flash_attention=True, verified=False forces dense 30 GiB (> 24 GiB cap -> refuses!)
            with self.assertRaisesRegex(MemoryError, '30.00 GiB'):
                policy.current_metal_memory(406, 4, 2, flash_attention=True)

    def test_policy_asset_matches_installer_manifest(self):
        assets = path.parent
        manifest = json.loads((assets / 'manifest.json').read_text())
        self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(),
                         manifest['files']['af/metal_execution_policy.py']['after'])
        self.assertEqual(hashlib.sha256((assets / manifest['patch']).read_bytes()).hexdigest(),
                         manifest['patch_sha256'])
        # Every previous revision must point to an immutable archival reverse patch with verified SHA-256
        prev_policy_hashes = set()
        for prev in manifest.get('previous_revisions', []):
            rev_path = assets / prev['reverse_patch']
            self.assertTrue(rev_path.is_file(), f"Missing reverse patch {rev_path}")
            self.assertNotEqual(prev['reverse_patch'], manifest['patch'],
                                'Previous revision must point to an immutable archival reverse patch')
            self.assertEqual(hashlib.sha256(rev_path.read_bytes()).hexdigest(), prev['reverse_patch_sha256'])
            prev_policy_hashes.add(prev['files']['af/metal_execution_policy.py'])
        self.assertIn('0bcd0552f66d5fcd51f35e70ea3a5335862d5e1ec890be4aa4e10b638930a945', prev_policy_hashes)
        self.assertIn('faeb468d981d8934b5ed16a541f8b9f173c3863a3d4d570d8c50e0cfa02f38bb', prev_policy_hashes)
        self.assertIn('cabe1af51d75fbf5cba9a3f2949b74d258b830e01d27efad2a874e9a953d5676', prev_policy_hashes)


if __name__ == '__main__':
    unittest.main()
