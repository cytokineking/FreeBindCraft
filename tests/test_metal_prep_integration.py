"""Exercise a patched dependency copy with fake runners, without compiling AF2."""
import ast
import copy
import hashlib
import importlib.util
import os
import json
import shutil
import subprocess
import tempfile
from pathlib import Path
import sys
import types
import unittest
from unittest.mock import patch


class Config(dict):
    __getattr__ = dict.__getitem__
    __setattr__ = dict.__setitem__

    def __deepcopy__(self, memo):
        return Config({key: copy.deepcopy(value, memo) for key, value in self.items()})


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
        global_config = Config(subbatch_size=4, bfloat16=True, use_remat=True)
        self.model._cfg = Config(model=Config(global_config=global_config, num_recycle=1,
            embeddings_and_evoformer=Config(evoformer=Config(
                triangle_attention_starting_node=Config(num_head=4)))))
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

    def test_both_metal_callables_are_unchunked_across_boundary(self):
        with patch.object(self.helper, 'current_metal_memory', return_value={'status': 'admitted'}):
            for length in (383, 384, 385, 406, 146):
                self.model._lengths = [length]
                self.model._prep_model()
                self.assertEqual(self.model._model['fn'], ('forward', None))
                self.assertEqual(self.model._model['grad_fn'], ('gradient', None))
                self.assertEqual(self.model.get_execution_policy()['total_residues'], length)
            self.assertEqual(self.build_sizes, [None])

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

    def test_chunking_opt_in_updates_both_callables_and_can_be_disabled(self):
        with patch.dict(os.environ, {'FREEBINDCRAFT_METAL_CHUNKING': '1'}), \
             patch.object(self.helper, 'current_metal_memory', side_effect=AssertionError('Unchunked estimate must not reject chunked jobs')):
            self.model._prep_model()
            self.assertEqual(self.model._model['fn'], ('forward', 4))
            self.assertEqual(self.model._model['grad_fn'], ('gradient', 4))
            self.assertEqual(self.model.get_execution_policy()['memory']['status'], 'native_guards_only')
        with patch.object(self.helper, 'current_metal_memory', return_value={'status': 'admitted'}):
            self.model._prep_model()
            self.assertEqual(self.model._model['fn'], ('forward', None))
            self.assertEqual(self.model._model['grad_fn'], ('gradient', None))
        self.assertEqual(self.build_sizes, [4, None])

    def test_chunking_opt_in_keeps_small_jobs_unchunked_on_model_reuse(self):
        with patch.dict(os.environ, {'FREEBINDCRAFT_METAL_CHUNKING': '1'}), \
             patch.object(self.helper, 'current_metal_memory', return_value={'status': 'admitted'}) as memory:
            for length, expected in ((384, None), (385, 4), (406, 4), (146, None)):
                self.model._lengths = [length]
                self.model._prep_model()
                self.assertEqual(self.model._model['fn'], ('forward', expected))
                self.assertEqual(self.model._model['grad_fn'], ('gradient', expected))
            self.assertEqual(memory.call_count, 2)
            self.assertEqual(self.build_sizes, [None, 4, None])

    def test_nonmetal_preserves_pinned_callable_selection(self):
        with patch.object(self.helper, 'current_metal_memory', side_effect=AssertionError('Metal-only preflight')):
            for backend in ('cpu', 'gpu'):
                for length in (384, 385):
                    with self.subTest(backend=backend, length=length):
                        self.backend.name = backend
                        if hasattr(self.model, '_model'):
                            del self.model._model
                        self.build_sizes.clear()
                        self.model._lengths = [length]
                        self.model._prep_model()
                        expected = 4 if length > 384 else None
                        self.assertEqual(self.model._model['fn'], ('forward', expected))
                        self.assertEqual(self.model._model['grad_fn'], ('gradient', None))
                        self.assertEqual(self.build_sizes, [None, 4] if length > 384 else [None])

    def test_warm_model_retained_bytes_are_not_counted_twice(self):
        gib = 1024 ** 3
        samples = {'warm': False, 'process': 5*gib}

        def retained(params):
            self.assertIs(params, self.model._model_params if samples['warm'] else None)
            return (20*gib if samples['warm'] else None), {'source': 'test fixture'}

        fake_psutil = types.SimpleNamespace(virtual_memory=lambda: types.SimpleNamespace(total=128*gib, available=80*gib))
        with patch.dict(sys.modules, {'psutil': fake_psutil}), \
             patch.dict(os.environ, {'METALJAX_MEM_SYS_MB': '106496', 'METALJAX_MEM_BUDGET_MB': '40960'}), \
             patch.object(self.helper, '_verified_retained_model_pages', retained), \
             patch.object(self.helper, '_system_claimed_memory', return_value=50*gib), \
             patch.object(self.helper, '_process_physical_footprint', side_effect=lambda: samples['process']):
            self.model._prep_model()
            samples.update(warm=True, process=20*gib)
            self.model._prep_model()
            details = self.model.get_execution_policy()
            self.assertEqual(details['memory']['status'], 'admitted')
            self.assertEqual(details['memory']['projected_process_footprint_bytes'], 30*gib)
            details['memory']['status'] = 'mutated outside the model'
            self.assertEqual(self.model.get_execution_policy()['memory']['status'], 'admitted')
            self.assertEqual(self.build_sizes, [None])

    def test_flash_attention_flag_passed_to_preflight_when_patched(self):
        fake_attn = types.SimpleNamespace(_fbc_flash_patched=True)
        fake_modules = types.SimpleNamespace(Attention=fake_attn)
        fake_pkg = types.ModuleType('colabdesign.af.alphafold.model')
        fake_pkg.modules = fake_modules
        with patch.dict(sys.modules, {
            'colabdesign.af.alphafold.model': fake_pkg,
            'colabdesign.af.alphafold.model.modules': fake_modules,
            'functions.metal_utils': None,
        }), patch.object(self.helper, 'current_metal_memory', return_value={'status': 'admitted'}) as mem:
            with patch.dict(os.environ, {'FREEBINDCRAFT_METAL_FLASH_QKVG': '1'}, clear=False):
                self.model._prep_model()
                self.assertTrue(mem.call_args.kwargs.get('flash_attention'))
                self.assertFalse(mem.call_args.kwargs.get('validation_only'))
            with patch.dict(os.environ, {'FREEBINDCRAFT_METAL_FLASH_QKVG': '0'}, clear=False):
                self.model._prep_model()
                self.assertFalse(mem.call_args.kwargs.get('flash_attention'))
            fake_attn._fbc_flash_patched = False
            self.model._prep_model()
            self.assertFalse(mem.call_args.kwargs.get('flash_attention'))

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

    def test_validation_entry_points_propagate_validation_only_true(self):
        root = Path(__file__).resolve().parents[1]
        # Verify both cached (functions/colabdesign_utils.py) and uncached (bindcraft.py) validation
        # prep_inputs calls pass validation_only=True via AST inspection (zero GPU touch).
        for rel_path, expected_min_calls in (
            ('functions/colabdesign_utils.py', 3),
            ('bindcraft.py', 3),
        ):
            tree = ast.parse((root / rel_path).read_text(encoding='utf-8'), filename=rel_path)
            val_true_calls = 0
            for node in ast.walk(tree):
                if (
                    isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Attribute)
                    and node.func.attr == 'prep_inputs'
                ):
                    for kw in node.keywords:
                        if kw.arg == 'validation_only' and isinstance(kw.value, ast.Constant) and kw.value.value is True:
                            val_true_calls += 1
            self.assertGreaterEqual(
                val_true_calls, expected_min_calls,
                f'{rel_path}: expected >= {expected_min_calls} prep_inputs(..., validation_only=True) calls',
            )

    def test_installer_upgrade_matrix_pristine_both_prior_revisions_interrupted_idempotent_unknown(self):
        root = Path(__file__).resolve().parents[1]
        assets = root / 'installation/colabdesign-metal'
        installer_path = root / 'installation/apply_colabdesign_metal.py'
        manifest = json.loads((assets / 'manifest.json').read_text())
        installer_spec = importlib.util.spec_from_file_location('upgrade_matrix_installer', installer_path)
        installer = importlib.util.module_from_spec(installer_spec)
        installer_spec.loader.exec_module(installer)

        package = importlib.util.find_spec('colabdesign')
        if package is None:
            raise unittest.SkipTest('ColabDesign is not installed')
        installed_prep = Path(package.origin).parent / 'af/prep.py'
        if not installed_prep.is_file():
            raise unittest.SkipTest('ColabDesign af/prep.py is missing')

        def sha_bytes(data: bytes) -> str:
            return hashlib.sha256(data).hexdigest()

        # Reconstruct exact pristine af/prep.py bytes cleanly in a temp directory without touching the venv.
        with tempfile.TemporaryDirectory() as tmp_root:
            tmp = Path(tmp_root)
            prep_bytes = installed_prep.read_bytes()
            prep_sha = sha_bytes(prep_bytes)
            pristine_dir = tmp / 'pristine_build'
            (pristine_dir / 'colabdesign/af').mkdir(parents=True)
            (pristine_dir / 'colabdesign/af/prep.py').write_bytes(prep_bytes)
            if prep_sha == manifest['files']['af/prep.py']['before']:
                pristine_bytes = prep_bytes
            elif prep_sha == manifest['files']['af/prep.py']['after']:
                subprocess.run(['git', 'apply', '-R', '--no-index', str(assets / manifest['patch'])],
                               cwd=pristine_dir, check=True)
                pristine_bytes = (pristine_dir / 'colabdesign/af/prep.py').read_bytes()
            else:
                rev = next(
                    (p['reverse_patch'] for p in manifest['previous_revisions']
                     if p['files']['af/prep.py'] == prep_sha),
                    None,
                )
                self.assertIsNotNone(rev, f'Installed af/prep.py sha {prep_sha} not recognized by manifest')
                subprocess.run(['git', 'apply', '-R', '--no-index', str(assets / rev)],
                               cwd=pristine_dir, check=True)
                pristine_bytes = (pristine_dir / 'colabdesign/af/prep.py').read_bytes()
            self.assertEqual(sha_bytes(pristine_bytes), manifest['files']['af/prep.py']['before'])

            # Construct exact v2 af/prep.py (2cac72be...) and v1 af/prep.py (99b63607...)
            def _apply_patch_to_pristine(patch_name: str) -> bytes:
                d = tmp / f'build_{patch_name}'
                (d / 'colabdesign/af').mkdir(parents=True, exist_ok=True)
                (d / 'colabdesign/af/prep.py').write_bytes(pristine_bytes)
                subprocess.run(['git', 'apply', '--no-index', str(assets / patch_name)], cwd=d, check=True)
                return (d / 'colabdesign/af/prep.py').read_bytes()

            v2_prep_bytes = _apply_patch_to_pristine('unchunked-preparation-v2.patch')
            v1_prep_bytes = _apply_patch_to_pristine('unchunked-preparation-v1.patch')
            self.assertEqual(sha_bytes(v2_prep_bytes), '2cac72be6b5ee4364961cf84eb6d03a0839a05ddb8d6252df8296b0fb827e79d')
            self.assertEqual(sha_bytes(v1_prep_bytes), '99b63607fd5b3966a9be4897d5d4c42d17679eb60cd38ad8eb00b027d84a1cbf')

            # Fetch exact historical policy payloads from git when present; fall back gracefully on shallow clones.
            def _try_git_blob(spec_ref: str, expected_sha: str):
                try:
                    blob = subprocess.check_output(['git', 'show', spec_ref], cwd=str(root), stderr=subprocess.DEVNULL)
                    if sha_bytes(blob) == expected_sha:
                        return blob
                except Exception:
                    pass
                return None

            v2a_sha = '0bcd0552f66d5fcd51f35e70ea3a5335862d5e1ec890be4aa4e10b638930a945'
            v2b_sha = 'faeb468d981d8934b5ed16a541f8b9f173c3863a3d4d570d8c50e0cfa02f38bb'
            v1_sha = 'cabe1af51d75fbf5cba9a3f2949b74d258b830e01d27efad2a874e9a953d5676'
            pol_v2a = _try_git_blob('5d36a616:installation/colabdesign-metal/metal_execution_policy.py', v2a_sha)
            pol_v2b = _try_git_blob('661f99c9:installation/colabdesign-metal/metal_execution_policy.py', v2b_sha)

            def _apply_with_optional_synthetic_policy(pkg_dir: Path, synthetic_pol_sha: str | None):
                if synthetic_pol_sha is None:
                    return installer.apply(pkg_dir, assets)
                orig_sha = installer.sha
                pol_target = (pkg_dir / 'af/metal_execution_policy.py').resolve()
                def _wrapped_sha(p):
                    if Path(p).resolve() == pol_target:
                        return synthetic_pol_sha
                    return orig_sha(p)
                with patch.object(installer, 'sha', side_effect=_wrapped_sha):
                    return installer.apply(pkg_dir, assets)

            def _assert_target_hashes(pkg_dir: Path):
                self.assertEqual(
                    sha_bytes((pkg_dir / 'af/prep.py').read_bytes()),
                    manifest['files']['af/prep.py']['after'],
                )
                self.assertEqual(
                    sha_bytes((pkg_dir / 'af/metal_execution_policy.py').read_bytes()),
                    manifest['files']['af/metal_execution_policy.py']['after'],
                )

            # 1) Pristine install -> applied, then idempotent reapplication -> already applied
            pkg_pristine = tmp / 'case_pristine'
            (pkg_pristine / 'af').mkdir(parents=True)
            (pkg_pristine / 'af/prep.py').write_bytes(pristine_bytes)
            r1 = installer.apply(pkg_pristine, assets)
            self.assertEqual(r1['status'], 'applied')
            _assert_target_hashes(pkg_pristine)
            r1_again = installer.apply(pkg_pristine, assets)
            self.assertEqual(r1_again['status'], 'already applied')
            _assert_target_hashes(pkg_pristine)

            target_prep_bytes = (pkg_pristine / 'af/prep.py').read_bytes()
            target_pol_bytes = (pkg_pristine / 'af/metal_execution_policy.py').read_bytes()

            # 2) Upgrade from BOTH prior v2 revisions (0bcd0552... and faeb468d...) AND v1 (99b63607.../cabe1af5...)
            for label, old_prep, old_pol, old_pol_sha in (
                ('v2a_0bcd0552', v2_prep_bytes, pol_v2a, v2a_sha),
                ('v2b_faeb468d', v2_prep_bytes, pol_v2b, v2b_sha),
                ('v1_cabe1af5', v1_prep_bytes, None, v1_sha),
            ):
                with self.subTest(upgrade_from=label):
                    pkg = tmp / f'case_{label}'
                    (pkg / 'af').mkdir(parents=True)
                    (pkg / 'af/prep.py').write_bytes(old_prep)
                    (pkg / 'af/metal_execution_policy.py').write_bytes(old_pol if old_pol is not None else b'# synthetic')
                    res = _apply_with_optional_synthetic_policy(pkg, None if old_pol is not None else old_pol_sha)
                    self.assertEqual(res['status'], 'upgraded')
                    _assert_target_hashes(pkg)

            # 3) Interrupted upgrade (prep upgraded + old policy, AND old prep + new policy)
            for label, prep_b, pol_b, pol_sha in (
                ('interrupted_new_prep_old_0bcd', target_prep_bytes, pol_v2a, v2a_sha),
                ('interrupted_new_prep_old_faeb', target_prep_bytes, pol_v2b, v2b_sha),
                ('interrupted_old_prep_new_pol', v2_prep_bytes, target_pol_bytes, None),
            ):
                with self.subTest(interrupted=label):
                    pkg = tmp / f'case_{label}'
                    (pkg / 'af').mkdir(parents=True)
                    (pkg / 'af/prep.py').write_bytes(prep_b)
                    (pkg / 'af/metal_execution_policy.py').write_bytes(pol_b if pol_b is not None else b'# synthetic')
                    syn = None if (pol_b is not None or pol_sha is None) else pol_sha
                    res = _apply_with_optional_synthetic_policy(pkg, syn)
                    self.assertEqual(res['status'], 'upgraded')
                    _assert_target_hashes(pkg)

            # 3b) Interrupted fresh install (pristine prep + new policy, AND new prep + missing policy)
            pkg_int_fresh_a = tmp / 'case_interrupted_fresh_new_pol'
            (pkg_int_fresh_a / 'af').mkdir(parents=True)
            (pkg_int_fresh_a / 'af/prep.py').write_bytes(pristine_bytes)
            (pkg_int_fresh_a / 'af/metal_execution_policy.py').write_bytes(target_pol_bytes)
            r_fresh_a = installer.apply(pkg_int_fresh_a, assets)
            self.assertEqual(r_fresh_a['status'], 'applied')
            _assert_target_hashes(pkg_int_fresh_a)

            pkg_int_fresh_b = tmp / 'case_interrupted_fresh_new_prep'
            (pkg_int_fresh_b / 'af').mkdir(parents=True)
            (pkg_int_fresh_b / 'af/prep.py').write_bytes(target_prep_bytes)
            r_fresh_b = installer.apply(pkg_int_fresh_b, assets)
            self.assertEqual(r_fresh_b['status'], 'applied')
            _assert_target_hashes(pkg_int_fresh_b)

            # 4) Rejection of unknown bytes (must raise RuntimeError and leave package untouched)
            pkg_bad = tmp / 'case_unknown'
            (pkg_bad / 'af').mkdir(parents=True)
            bad_bytes = v2_prep_bytes + b'\n# unknown local edit\n'
            pol_bad = pol_v2a if pol_v2a is not None else target_pol_bytes
            (pkg_bad / 'af/prep.py').write_bytes(bad_bytes)
            (pkg_bad / 'af/metal_execution_policy.py').write_bytes(pol_bad)
            with self.assertRaisesRegex(RuntimeError, 'pinned baseline'):
                installer.apply(pkg_bad, assets)
            self.assertEqual((pkg_bad / 'af/prep.py').read_bytes(), bad_bytes)
            self.assertEqual((pkg_bad / 'af/metal_execution_policy.py').read_bytes(), pol_bad)


if __name__ == '__main__':
    unittest.main()
