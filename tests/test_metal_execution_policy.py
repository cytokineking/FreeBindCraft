import importlib.util
import os
import sys
import types
from pathlib import Path
import unittest
from unittest.mock import patch
import ast
import copy
import json
import shutil
import tempfile

path = Path(__file__).resolve().parents[1] / 'installation/colabdesign-metal/metal_execution_policy.py'

spec = importlib.util.spec_from_file_location('metal_execution_policy', path)

policy = importlib.util.module_from_spec(spec)

spec.loader.exec_module(policy)

class PrepConfig(dict):
    __getattr__ = dict.__getitem__
    __setattr__ = dict.__setitem__

    def __deepcopy__(self, memo):
        return PrepConfig({key: copy.deepcopy(value, memo) for key, value in self.items()})

class MetalExecutionPolicyTests(unittest.TestCase):
    def setUp(self):
        environment = patch.dict(os.environ, {'FREEBINDCRAFT_METAL_CHUNKING': '0'})
        environment.start()
        self.addCleanup(environment.stop)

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

    def test_fbc6_o2_dbias_score_bound_curves_and_admissions(self):
        g = 1024 ** 3
        # O(N^2) dBslab bound: N*N*H*(32*elem + 16) vs legacy cubic ceil(N/4)*H*N^2*elem
        res_1024 = policy.assess_metal_memory(
            1024, 4, 2, total_bytes=128*g, available_bytes=108*g,
            process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
            flash_attention=True, nax_qualified=True, o2_dbias=True,
        )
        self.assertEqual(res_1024['status'], 'admitted')
        self.assertTrue(res_1024['o2_dbias'])
        self.assertEqual(res_1024['score_tensor_bytes'], 1024 * 1024 * 4 * (32 * 2 + 16))
        self.assertEqual(res_1024['estimated_working_set_bytes'], 47 * g)
        self.assertEqual(res_1024['measured_reference']['runtime'], 'metaljax 0.11.9+fbc6+')

        # Device limit of 512 MiB admits fbc6+ N=1024 (320 MiB dBslab) while refusing fbc5 (2.0 GiB dBpart)
        ok_dev = policy.assess_metal_memory(
            1024, 4, 2, total_bytes=128*g, available_bytes=108*g,
            process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
            device_limit_bytes=512 * (1024 ** 2),
            flash_attention=True, nax_qualified=True, o2_dbias=True,
        )
        self.assertEqual(ok_dev['status'], 'admitted')
        with self.assertRaisesRegex(MemoryError, 'device limit'):
            policy.assess_metal_memory(
                1024, 4, 2, total_bytes=128*g, available_bytes=108*g,
                process_bytes=0, system_claimed_bytes=20*g, system_ceiling_bytes=96*g,
                device_limit_bytes=512 * (1024 ** 2),
                flash_attention=True, nax_qualified=True, o2_dbias=False,
            )

        # Verified fbc6+ design anchors (BF16 H=4, >= 1.20x raw M5 Max ri_phys_footprint)
        design_anchors = {640: 29.0, 768: 33.0, 896: 44.0, 1024: 47.0, 1280: 74.0}
        for n, exp_gib in design_anchors.items():
            with self.subTest(fbc6_design_n=n):
                est = policy.estimate_metal_design_working_set_bytes(
                    n, 4, 2, flash_attention=True, nax_qualified=True,
                    total_bytes=128*g, co_tenants=1, o2_dbias=True,
                )
                self.assertEqual(est, int(exp_gib * g))

        # Verified fbc6+ validation anchors (BF16 H=4, >= 1.20x raw peaks, monotonic with N=406)
        val_anchors = {640: 11.5, 1024: 13.5, 1280: 16.0}
        for n, exp_gib in val_anchors.items():
            with self.subTest(fbc6_val_n=n):
                est = policy.estimate_metal_validation_working_set_bytes(
                    n, 4, 2, flash_attention=True, extra_msa_skip=False,
                    nax_qualified=True, total_bytes=128*g, co_tenants=1, o2_dbias=True,
                )
                self.assertEqual(est, int(exp_gib * g))

        # 36 GB Mac admits N=448 on fbc6+ when headroom permits (23.03 GiB), stays cubic on fbc5
        r36 = policy.assess_metal_memory(
            448, 4, 2, total_bytes=36*g, available_bytes=34*g,
            process_bytes=0, system_claimed_bytes=1*g, system_ceiling_bytes=27*g,
            flash_attention=True, nax_qualified=True, o2_dbias=True,
        )
        self.assertEqual(r36['status'], 'admitted')
        self.assertLess(r36['estimated_working_set_bytes'], 24 * g)
        with self.assertRaisesRegex(MemoryError, 'estimated unchunked Metal working set'):
            policy.assess_metal_memory(
                448, 4, 2, total_bytes=36*g, available_bytes=34*g,
                process_bytes=0, system_claimed_bytes=1*g, system_ceiling_bytes=27*g,
                flash_attention=True, nax_qualified=True, o2_dbias=False,
            )

        # 48 GB Mac admits N=640 (29 GiB); 64 GB admits N=768 (33 GiB); 96 GB admits N=1024 (47 GiB)
        for total_gib, n, claimed_gib in ((48, 640, 2), (64, 768, 4), (96, 1024, 10)):
            with self.subTest(tier_gib=total_gib, n=n):
                res = policy.assess_metal_memory(
                    n, 4, 2, total_bytes=total_gib*g, available_bytes=(total_gib - claimed_gib)*g,
                    process_bytes=0, system_claimed_bytes=claimed_gib*g,
                    system_ceiling_bytes=int(total_gib * 0.75 * g),
                    flash_attention=True, nax_qualified=True, o2_dbias=True,
                )
                self.assertEqual(res['status'], 'admitted')

        # 96 GB Mac refuses N=1280 (requires 128 GB+); 128 GB admits N=1280 when headroom permits
        with self.assertRaisesRegex(MemoryError, 'estimated unchunked Metal working set'):
            policy.assess_metal_memory(
                1280, 4, 2, total_bytes=96*g, available_bytes=92*g,
                process_bytes=0, system_claimed_bytes=4*g, system_ceiling_bytes=72*g,
                flash_attention=True, nax_qualified=True, o2_dbias=True,
            )
        r128_1280 = policy.assess_metal_memory(
            1280, 4, 2, total_bytes=128*g, available_bytes=112*g,
            process_bytes=0, system_claimed_bytes=14*g, system_ceiling_bytes=96*g,
            flash_attention=True, nax_qualified=True, o2_dbias=True,
        )
        self.assertEqual(r128_1280['status'], 'admitted')
        self.assertEqual(r128_1280['estimated_working_set_bytes'], 74 * g)
        # 128 GB refuses N=1280 when live claimed leaves < 74 GiB after 4 GiB drift cushion
        with self.assertRaisesRegex(MemoryError, 'system claimed-memory limit'):
            policy.assess_metal_memory(
                1280, 4, 2, total_bytes=128*g, available_bytes=106*g,
                process_bytes=0, system_claimed_bytes=22*g, system_ceiling_bytes=96*g,
                flash_attention=True, nax_qualified=True, o2_dbias=True,
            )
        # 128 GB refuses N=1281 (> 1280) and co_tenants=2 stays conservative cubic
        with self.assertRaisesRegex(MemoryError, 'estimated unchunked Metal working set'):
            policy.assess_metal_memory(
                1281, 4, 2, total_bytes=128*g, available_bytes=118*g,
                process_bytes=0, system_claimed_bytes=10*g, system_ceiling_bytes=96*g,
                flash_attention=True, nax_qualified=True, o2_dbias=True,
            )
        cubic_640 = int((6.0 + 24.0 * ((640 / 406.0) ** 3)) * g)
        self.assertEqual(
            policy.estimate_metal_design_working_set_bytes(
                640, 4, 2, flash_attention=True, nax_qualified=True,
                total_bytes=128*g, co_tenants=2, o2_dbias=True,
            ),
            cubic_640,
        )

        # Parity with design_workers.estimate_metal_working_set_gb(..., o2_dbias=True)
        dw_path = Path(__file__).resolve().parents[1] / 'functions/design_workers.py'
        dw_spec = importlib.util.spec_from_file_location('_fbc6_parity_dw', dw_path)
        dw = importlib.util.module_from_spec(dw_spec)
        dw_spec.loader.exec_module(dw)
        for length in (146, 256, 406, 640, 768, 896, 1024, 1280):
            pol_b = policy.estimate_metal_design_working_set_bytes(
                length, 4, 2, flash_attention=True, nax_qualified=True,
                total_bytes=128*g, co_tenants=1, o2_dbias=True,
            )
            dw_gb = dw.estimate_metal_working_set_gb(
                length, flash_attention=True, nax_qualified=True, total_gb=128.0, o2_dbias=True,
            )
            self.assertEqual(pol_b, int(dw_gb * g))

class PrepIntegrationTests(unittest.TestCase):
    def setUp(self):
        environment = patch.dict(os.environ, {'FREEBINDCRAFT_METAL_CHUNKING': '0'})
        environment.start()
        self.addCleanup(environment.stop)
        helper_path = Path(__file__).resolve().parents[1] / 'installation/colabdesign-metal/metal_execution_policy.py'
        spec = importlib.util.spec_from_file_location('policy_under_test', helper_path)
        self.helper = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.helper)
        override = os.environ.get('FBC_TEST_COLABDESIGN_PREP')
        if override:
            source = Path(override)
        else:
            package = importlib.util.find_spec('colabdesign')
            if package is None:
                raise unittest.SkipTest('ColabDesign is not installed')
            installed = Path(package.origin).parent
            temporary = tempfile.TemporaryDirectory()
            self.addCleanup(temporary.cleanup)
            staged = Path(temporary.name) / 'colabdesign'
            assets = helper_path.parent
            manifest = json.loads((assets / 'manifest.json').read_text())
            for name in manifest['files']:
                if (installed / name).is_file():
                    target = staged / name
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(installed / name, target)
            installer_path = assets.parent / 'apply_colabdesign_metal.py'
            installer_spec = importlib.util.spec_from_file_location('prep_test_installer', installer_path)
            installer = importlib.util.module_from_spec(installer_spec)
            installer_spec.loader.exec_module(installer)
            installer.apply(staged, assets)
            source = staged / 'af/prep.py'
        parsed = ast.parse(source.read_text())
        owner = next(node for node in parsed.body if isinstance(node, ast.ClassDef) and node.name == '_af_prep')
        methods = [node for node in owner.body if isinstance(node, ast.FunctionDef)
                   and node.name in ('_prep_model', 'get_execution_policy')]
        self.assertTrue(any(node.name == 'get_execution_policy' for node in methods),
                        'Install the checked Metal preparation patch before running this test')
        klass = ast.ClassDef(name='Prepared', bases=[], keywords=[], body=methods, decorator_list=[])
        module = ast.fix_missing_locations(ast.Module(body=[klass], type_ignores=[]))
        self.backend = types.SimpleNamespace(name='metal')
        jax = types.SimpleNamespace(default_backend=lambda: self.backend.name,
                                   devices=lambda: [types.SimpleNamespace(memory_stats=lambda: {})])
        scope = {'jax': jax, 'copy_dict': copy.deepcopy}
        exec(compile(module, str(source), 'exec'), scope)
        self.model = scope['Prepared']()
        global_config = PrepConfig(subbatch_size=4, bfloat16=True, use_remat=True)
        self.model._cfg = PrepConfig(model=PrepConfig(global_config=global_config, num_recycle=1,
            embeddings_and_evoformer=PrepConfig(evoformer=PrepConfig(
                triangle_attention_starting_node=PrepConfig(num_head=4)))))
        self.model._lengths = [256, 150]
        self.model.opt = {'dropout': True, 'num_recycles': 1}
        self.model._args = {'recycle_mode': 'last', 'use_multimer': True}
        self.model._model_params = {'retained': object()}
        self.model.restart = lambda **kwargs: None
        self.build_sizes = []

        def build(cfg):
            size = cfg.model.global_config.subbatch_size
            self.build_sizes.append(size)
            return {'runner': types.SimpleNamespace(config=cfg), 'fn': ('forward', size), 'grad_fn': ('gradient', size)}

        self.model._get_model = build
        prev_policy_mod = sys.modules.get('colabdesign.af.metal_execution_policy')
        sys.modules['colabdesign.af.metal_execution_policy'] = self.helper
        self.addCleanup(
            lambda: sys.modules.pop('colabdesign.af.metal_execution_policy', None)
            if prev_policy_mod is None
            else sys.modules.__setitem__('colabdesign.af.metal_execution_policy', prev_policy_mod)
        )

    def test_refusal_and_failed_build_preserve_existing_config(self):
        original = self.model._cfg
        old_runner = {'runner': types.SimpleNamespace(config=original)}
        self.model._model = old_runner
        self.model._execution_policy = {'previous': True}
        with patch.object(self.helper, 'current_metal_memory', side_effect=MemoryError('low headroom')):
            with self.assertRaisesRegex(MemoryError, 'low headroom'):
                self.model._prep_model()
        self.assertIs(self.model._cfg, original)
        self.assertEqual(original.model.global_config.subbatch_size, 4)
        self.assertIs(self.model._model, old_runner)
        with patch.object(self.helper, 'current_metal_memory', return_value={'status': 'admitted'}):
            with patch.object(self.model, '_get_model', side_effect=RuntimeError('failed build')):
                with self.assertRaisesRegex(RuntimeError, 'failed build'):
                    self.model._prep_model()
            self.assertIs(self.model._cfg, original)
            self.assertEqual(original.model.global_config.subbatch_size, 4)
            self.assertEqual(self.model.get_execution_policy(), {'previous': True})
            self.model._prep_model()
        self.assertIsNot(self.model._cfg, original)
        self.assertIsNone(self.model._cfg.model.global_config.subbatch_size)
        self.assertEqual(original.model.global_config.subbatch_size, 4)

    def test_validation_only_and_effective_flash_status_propagation_including_failed_probe(self):
        seen_restart_kwargs = []
        self.model.restart = lambda **kw: seen_restart_kwargs.append(dict(kw))

        # 1) validation_only=True is consumed before restart() and propagated to current_metal_memory()
        with patch.object(self.helper, 'current_metal_memory', return_value={'status': 'admitted'}) as mem:
            self.model._prep_model(validation_only=True, seed=7)
            self.assertTrue(mem.call_args.kwargs.get('validation_only'))
            self.assertEqual(seen_restart_kwargs[-1], {'seed': 7})
            self.assertTrue(self.model.get_execution_policy()['validation_only'])

            # Generic _prep_model() defaults conservatively to validation_only=False
            self.model._prep_model(seed=8)
            self.assertFalse(mem.call_args.kwargs.get('validation_only'))
            self.assertEqual(seen_restart_kwargs[-1], {'seed': 8})
            self.assertFalse(self.model.get_execution_policy()['validation_only'])

        # 2) M5 NAX verified=True -> flash_attention=True, nax_qualified=True
        nax_mu = types.SimpleNamespace(
            metal_effective_flash_info=lambda: {
                'backend': 'nax', 'eligible': True, 'nax_available': True,
                'simdgroup_available': True, 'simdgroup_opt_in': False,
                'r2_qkvg_eligible': True, 'verified': True, 'active': True,
            }
        )
        with patch.dict(sys.modules, {'functions.metal_utils': nax_mu}), \
             patch.object(self.helper, 'current_metal_memory', return_value={'status': 'admitted'}) as mem:
            self.model._prep_model()
            self.assertTrue(mem.call_args.kwargs.get('flash_attention'))
            self.assertTrue(mem.call_args.kwargs.get('nax_qualified'))

        # 3) Opt-in M1-M4 simdgroup verified=True -> flash_attention=True, nax_qualified=False
        sg_mu = types.SimpleNamespace(
            metal_effective_flash_info=lambda: {
                'backend': 'simdgroup', 'eligible': True, 'nax_available': False,
                'simdgroup_available': True, 'simdgroup_opt_in': True,
                'r2_qkvg_eligible': True, 'verified': True, 'active': True,
            }
        )
        with patch.dict(sys.modules, {'functions.metal_utils': sg_mu}), \
             patch.object(self.helper, 'current_metal_memory', return_value={'status': 'admitted'}) as mem:
            self.model._prep_model()
            self.assertTrue(mem.call_args.kwargs.get('flash_attention'))
            self.assertFalse(mem.call_args.kwargs.get('nax_qualified'))

        # 4) Failed startup Flash probe (verified=False, active=False) -> falls back to dense (30 GiB),
        #    rejecting a 24 GiB process cap even if Attention._fbc_flash_patched were stale True!
        fail_mu = types.SimpleNamespace(
            metal_effective_flash_info=lambda: {
                'backend': 'simdgroup', 'eligible': True, 'nax_available': False,
                'simdgroup_available': True, 'simdgroup_opt_in': True,
                'r2_qkvg_eligible': True, 'verified': False, 'active': False,
            }
        )
        fake_attn = types.SimpleNamespace(_fbc_flash_patched=True)
        fake_modules = types.SimpleNamespace(Attention=fake_attn)
        fake_pkg = types.ModuleType('colabdesign.af.alphafold.model')
        fake_pkg.modules = fake_modules
        gib = 1024 ** 3
        fake_psutil = types.SimpleNamespace(
            virtual_memory=lambda: types.SimpleNamespace(total=64*gib, available=48*gib)
        )
        with patch.dict(sys.modules, {
            'functions.metal_utils': fail_mu,
            'colabdesign.af.alphafold.model': fake_pkg,
            'colabdesign.af.alphafold.model.modules': fake_modules,
            'psutil': fake_psutil,
        }), patch.dict(os.environ, {'METALJAX_MEM_BUDGET_MB': '24576'}, clear=False), \
             patch.object(self.helper, '_verified_retained_model_pages', return_value=(None, {})), \
             patch.object(self.helper, '_process_physical_footprint', return_value=0), \
             patch.object(self.helper, '_system_claimed_memory', return_value=10*gib):
            with self.assertRaisesRegex(MemoryError, '30.00 GiB'):
                self.model._prep_model()

    def test_large_n_unknown_status_refuses_in_prep_instead_of_silently_continuing(self):
        """For N > 406, status!='admitted' (including 'unknown') MUST refuse cleanly without calling _get_model."""
        original_cfg = self.model._cfg
        self.model._lengths = [400, 112]  # N = 512 > 406
        unknown_assessment = {
            'status': 'unknown',
            'uncertainty': ['system claimed memory is unavailable'],
        }
        with patch.object(self.helper, 'current_metal_memory', return_value=unknown_assessment):
            with self.assertRaisesRegex(MemoryError, 'N=512'):
                self.model._prep_model()
        self.assertEqual(self.build_sizes, [])
        self.assertIs(self.model._cfg, original_cfg)
        self.assertFalse(hasattr(self.model, '_model'))

        # With FREEBINDCRAFT_METAL_CHUNKING=1, chunked path proceeds cleanly (subbatch_size=4)
        with patch.dict(os.environ, {'FREEBINDCRAFT_METAL_CHUNKING': '1'}):
            self.model._prep_model()
        self.assertEqual(self.build_sizes, [4])
        self.assertEqual(self.model.get_execution_policy()['memory']['status'], 'native_guards_only')

if __name__ == "__main__":
    unittest.main()
