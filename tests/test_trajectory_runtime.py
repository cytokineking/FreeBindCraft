"""Exercise real ColabDesign preparation without loading AF2 weights."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import numpy as np
from colabdesign import mk_afdesign_model
from functions import colabdesign_utils as design

ROOT = Path(__file__).resolve().parents[1]


class TrajectoryRuntimeTests(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads((ROOT / 'settings_advanced/default_4stage_multimer.json').read_text())
        self.pdb = str(ROOT / 'example/ubiquitin_1ubq.pdb')
        self.runtime = design.TrajectoryDesignRuntime()
        factory = patch.object(design, 'mk_afdesign_model',
                               side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw))
        self.build = factory.start()
        self.addCleanup(factory.stop)

    def prepare(self, length, seed=11, helix=-0.3, hotspot='44'):
        return self.runtime.prepare(self.pdb, 'A', hotspot, length, seed, helix, self.settings)

    def test_repeated_length_has_fresh_inputs_options_rng_and_history(self):
        model = self.prepare(66)
        callbacks = list(model._callbacks['model']['loss'])
        initial_functions = model._model
        model.opt.update(temp=.01, hard=1., num_recycles=7)
        model.aux = {'log': {}}
        model._tmp['best'] = {'sentinel': 1}
        model._inputs['prev'] = object()
        self.runtime.release_outputs()
        self.assertFalse(hasattr(model, 'aux'))
        self.assertNotIn('prev', model._inputs)
        self.assertFalse(model._tmp)

        warm = self.prepare(66, seed=22, helix=.6)
        self.assertIs(warm, model)
        self.assertIs(warm._model, initial_functions)
        self.assertEqual(warm._callbacks['model']['loss'], callbacks)
        self.assertEqual(self.build.call_count, 1)
        self.assertEqual(warm.opt['weights']['helix'], .6)
        self.assertEqual(warm._tmp['best'], {})
        self.assertEqual(warm._k, 0)
        warm_key = warm.key()
        self.runtime = design.TrajectoryDesignRuntime()
        cold = self.prepare(66, seed=22, helix=.6)
        for key in ('num_recycles', 'temp', 'hard', 'dropout', 'weights', 'con', 'i_con'):
            self.assertEqual(warm.opt[key], cold.opt[key])
        np.testing.assert_array_equal(warm._params['seq'], cold._params['seq'])
        np.testing.assert_array_equal(warm._inputs['bias'], cold._inputs['bias'])
        np.testing.assert_array_equal(warm_key, cold.key())

    def test_new_length_and_loss_topology_retire_the_old_runner(self):
        first = self.prepare(64)
        second = self.prepare(65)
        self.assertIsNot(second, first)
        self.assertEqual(self.runtime.lengths, {65})
        self.assertIs(self.prepare(65), second)
        self.assertEqual(self.build.call_count, 2)
        self.settings['use_termini_distance_loss'] = True
        updated = self.prepare(65)
        self.assertIsNot(updated, second)
        self.assertIn('NC', updated.opt['weights'])
        self.assertEqual(self.runtime.lengths, {65})

    def test_retirement_clears_jax_caches_without_deleting_other_live_buffers(self):
        self.prepare(64)
        unrelated = design.jnp.arange(5)
        with patch.object(design.jax, 'clear_caches', wraps=design.jax.clear_caches) as clear_caches, \
             patch.object(design, 'clear_mem', side_effect=AssertionError('unsafe buffer deletion')):
            self.prepare(65)
        self.assertEqual(clear_caches.call_count, 1)
        np.testing.assert_array_equal(np.asarray(unrelated), np.arange(5))

    def test_new_target_at_the_same_length_rebuilds(self):
        original = self.prepare(66)
        self.pdb = (ROOT / 'example/PDL1.pdb').read_text()
        updated = self.prepare(66)
        self.assertIsNot(original, updated)
        self.assertNotEqual(original._target_len, updated._target_len)
        self.assertIs(self.prepare(66), updated)

    def test_cuda_subbatch_boundary_uses_cold_preparation(self):
        with patch.object(design.jax, 'default_backend', return_value='gpu'):
            small = self.prepare(308)  # 76 + 308 = 384
            large = self.prepare(309)
            self.assertIsNot(small, large)
            self.assertEqual(large._cfg.model.global_config.subbatch_size, 4)
            self.assertIsNone(self.prepare(308)._cfg.model.global_config.subbatch_size)

    def test_failed_warm_prep_is_discarded(self):
        first = self.prepare(66)
        with patch.object(first, 'prep_inputs', side_effect=MemoryError('headroom')):
            with self.assertRaisesRegex(MemoryError, 'headroom'):
                self.prepare(66)
        self.assertIsNone(self.runtime.model)
        self.assertFalse(self.runtime.lengths)
        self.assertIsNot(self.prepare(66), first)

    def test_multi_length_lru_reuses_and_evicts_least_recently_used(self):
        lru_runtime = design.TrajectoryDesignRuntime(max_cached_lengths=2)
        m64 = lru_runtime.prepare(self.pdb, 'A', '44', 64, 11, -0.3, self.settings)
        m65 = lru_runtime.prepare(self.pdb, 'A', '44', 65, 12, -0.3, self.settings)
        self.assertEqual(self.build.call_count, 2)
        # Re-selecting 64 must hit LRU cache without rebuilding and refresh recency.
        self.assertIs(lru_runtime.prepare(self.pdb, 'A', '44', 64, 13, -0.3, self.settings), m64)
        self.assertEqual(self.build.call_count, 2)
        # Adding 66 evicts LRU length 65 while keeping 64 warm.
        m66 = lru_runtime.prepare(self.pdb, 'A', '44', 66, 14, -0.3, self.settings)
        self.assertEqual(self.build.call_count, 3)
        self.assertEqual(lru_runtime.lengths, {64, 66})
        self.assertIs(lru_runtime.prepare(self.pdb, 'A', '44', 64, 15, -0.3, self.settings), m64)
        self.assertIs(lru_runtime.prepare(self.pdb, 'A', '44', 66, 16, -0.3, self.settings), m66)
        self.assertEqual(self.build.call_count, 3)

    def test_shared_af_params_survives_clear_mem_and_distinguishes_fuse(self):
        from colabdesign.af.alphafold.model import data as af_data
        from colabdesign.shared.utils import clear_mem

        design._install_colabdesign_runtime_optimizations()
        design._SHARED_AF_PARAMS.clear()
        calls = []

        # Wrap the underlying loader inside _cached_get_params by calling prepare once first,
        # then directly exercising af_data.get_model_haiku_params with real jax.Array leaves.
        real_cached = af_data.get_model_haiku_params
        self.assertTrue(getattr(real_cached, '_fbc_shared_cached', False))

        def fake_loader(model_name, data_dir='.', fuse=None):
            calls.append((model_name, fuse))
            if model_name == 'missing_model':
                return None
            return {'w': design.jnp.ones((4, 4), dtype=design.jnp.float32) * (len(calls) + 1)}

        # Reinstall on top of fake_loader to verify _cached_get_params semantics directly.
        orig_flag = design._RUNTIME_OPTS_INSTALLED
        orig_fn = af_data.get_model_haiku_params
        try:
            design._RUNTIME_OPTS_INSTALLED = False
            af_data.get_model_haiku_params = fake_loader
            design._install_colabdesign_runtime_optimizations()
            cached_fn = af_data.get_model_haiku_params

            p1 = cached_fn('m1', data_dir='.', fuse=None)
            p2 = cached_fn('m1', data_dir='.', fuse=None)
            self.assertIs(p1, p2)
            self.assertEqual(len(calls), 1)

            # fuse=None vs fuse=False vs fuse=True must not collide.
            p_false = cached_fn('m1', data_dir='.', fuse=False)
            p_true = cached_fn('m1', data_dir='.', fuse=True)
            self.assertIsNot(p_false, p1)
            self.assertIsNot(p_true, p_false)
            self.assertEqual(len(calls), 3)

            # Missing checkpoint returning None must never be cached.
            self.assertIsNone(cached_fn('missing_model', data_dir='.', fuse=True))
            self.assertIsNone(cached_fn('missing_model', data_dir='.', fuse=True))
            self.assertEqual(len(calls), 5)

            # Simulating default uncached trajectory: clear_mem deletes all live jax.Array buffers.
            clear_mem()
            self.assertTrue(p1['w'].is_deleted())
            p3 = cached_fn('m1', data_dir='.', fuse=None)
            self.assertIsNot(p3, p1)
            self.assertFalse(p3['w'].is_deleted())
            np.testing.assert_array_equal(np.asarray(p3['w']), np.ones((4, 4), dtype=np.float32) * 7.0)
        finally:
            design._SHARED_AF_PARAMS.clear()
            af_data.get_model_haiku_params = orig_fn
            design._RUNTIME_OPTS_INSTALLED = orig_flag

    def test_multi_length_lru_clears_metal_cache_on_slot_switch(self):
        lru_runtime = design.TrajectoryDesignRuntime(max_cached_lengths=2)
        with patch.object(design, '_clear_metal_cache') as clear_metal, \
             patch.object(design.jax, 'clear_caches', wraps=design.jax.clear_caches) as clear_jax:
            lru_runtime.prepare(self.pdb, 'A', '44', 64, 11, -0.3, self.settings)
            self.assertEqual(clear_metal.call_count, 0)
            # Switching to a second cached slot clears stale MLX pool buffers.
            lru_runtime.prepare(self.pdb, 'A', '44', 65, 12, -0.3, self.settings)
            self.assertEqual(clear_metal.call_count, 1)
            # Re-selecting the active length does not need a cache flush.
            lru_runtime.prepare(self.pdb, 'A', '44', 65, 13, -0.3, self.settings)
            self.assertEqual(clear_metal.call_count, 1)
            # Switching back to cached slot 64 clears stale pool buffers from 65.
            lru_runtime.prepare(self.pdb, 'A', '44', 64, 14, -0.3, self.settings)
            self.assertEqual(clear_metal.call_count, 2)
            # Evicting 65 to add 66 must NOT wipe surviving slot 64 via global jax.clear_caches().
            lru_runtime.prepare(self.pdb, 'A', '44', 66, 15, -0.3, self.settings)
            self.assertEqual(clear_jax.call_count, 0)
            self.assertEqual(clear_metal.call_count, 3)

    def test_default_runtime_cache_len_slots_defaults_to_one_and_honors_env(self):
        import os
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop('FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS', None)
            self.assertEqual(design._default_runtime_cache_len_slots(), 1)
        with patch.dict(os.environ, {'FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS': '3'}, clear=False):
            self.assertEqual(design._default_runtime_cache_len_slots(), 3)
        with patch.dict(os.environ, {'FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS': 'invalid'}, clear=False):
            self.assertEqual(design._default_runtime_cache_len_slots(), 1)

    def test_mpnn_gen_sequence_reuses_model_when_cache_enabled(self):
        created = []

        class FakeMpnn:
            def __init__(self, **kw):
                self.kw = kw
                self.seeds = []
                self.preps = 0
                created.append(self)

            def set_seed(self, seed):
                self.seeds.append(seed)

            def prep_inputs(self, **kw):
                self.preps += 1

            def sample(self, **kw):
                return {'seq': ['AAAA'], 'score': [0.1], 'seqid': [0.5]}

        adv = dict(self.settings, backbone_noise=0.0, model_path='v_48_020',
                   mpnn_weights='soluble', mpnn_fix_interface=False,
                   omit_AAs='C', sampling_temp=0.1, num_seqs=1)
        design._MPNN_MODEL_CACHE.clear()
        with patch.object(design, 'mk_mpnn_model', side_effect=lambda **kw: FakeMpnn(**kw)) as mk, \
             patch.object(design, 'clear_mem'):
            design.mpnn_gen_sequence(self.pdb, 'B', '', adv, clear_gpu_memory=False)
            design.mpnn_gen_sequence(self.pdb, 'B', '', adv, clear_gpu_memory=False)
            self.assertEqual(mk.call_count, 1)
            self.assertEqual(created[0].preps, 2)
            self.assertEqual(created[0].seeds, [None])
            design.mpnn_gen_sequence(self.pdb, 'B', '', adv, clear_gpu_memory=True)
            self.assertEqual(mk.call_count, 2)
        design._MPNN_MODEL_CACHE.clear()


class ValidationModelRuntimeTests(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads((ROOT / 'settings_advanced/default_4stage_multimer.json').read_text())
        self.pdb = str(ROOT / 'example/ubiquitin_1ubq.pdb')
        self.traj_pdb = str(ROOT / 'example/PDL1.pdb')
        self.runtime = design.ValidationModelRuntime()
        factory = patch.object(
            design,
            'mk_afdesign_model',
            side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw),
        )
        self.build = factory.start()
        self.addCleanup(factory.stop)

    def test_complex_reused_across_trajectories_and_monomer_is_lazy(self):
        c1 = self.runtime.get_complex_model(self.pdb, 'A', self.traj_pdb, 66, self.settings, True)
        self.assertEqual(self.build.call_count, 1)
        self.assertIsNone(self.runtime.binder_model)

        c1._tmp['save'] = [c1.opt, c1._args, c1._params, c1._inputs]
        c1._tmp['best'] = {'aux': {'log': {}}}
        c1._tmp['log'] = [{'loss': 1.0}]
        c1._tmp['traj']['seq'].append('dummy')
        c1.aux = {'log': {}}
        c1._inputs['prev'] = object()
        self.runtime.release_outputs()
        self.assertFalse(hasattr(c1, 'aux'))
        self.assertNotIn('prev', c1._inputs)
        self.assertNotIn('save', c1._tmp)
        self.assertEqual(
            c1._tmp,
            {'traj': {'seq': [], 'xyz': [], 'plddt': [], 'pae': []}, 'log': [], 'best': {}},
        )
        self.assertNotIn('aux', c1._tmp['best'])

        with patch.object(c1, 'prep_inputs', wraps=c1.prep_inputs) as prep_spy:
            c2 = self.runtime.get_complex_model(self.pdb, 'A', self.traj_pdb, 66, self.settings, True)
            self.assertIs(c2, c1)
            self.assertEqual(prep_spy.call_count, 0)
        self.assertEqual(self.build.call_count, 1)

        b1 = self.runtime.get_binder_model(66, self.settings, True)
        self.assertEqual(self.build.call_count, 2)
        b1._tmp['best'] = {'aux': {}}
        b1.aux = {'log': {}}
        self.runtime.release_outputs()
        self.assertFalse(hasattr(b1, 'aux'))
        self.assertEqual(
            b1._tmp,
            {'traj': {'seq': [], 'xyz': [], 'plddt': [], 'pae': []}, 'log': [], 'best': {}},
        )
        self.assertNotIn('aux', b1._tmp['best'])
        b2 = self.runtime.get_binder_model(66, self.settings, True)
        self.assertIs(b2, b1)
        self.assertEqual(self.build.call_count, 2)

    def test_initial_guess_repreps_and_length_or_recycle_change_rebuilds(self):
        guess_settings = dict(self.settings, predict_initial_guess=True)
        with tempfile.TemporaryDirectory() as td:
            traj_pdb = Path(td) / '3_PDL1_l66_s627125_mpnn8_model1.pdb'
            with zipfile.ZipFile(ROOT / 'performance_data/pdl1_miniprotein/PDL1-pyrosetta.zip') as zf:
                traj_pdb.write_bytes(zf.read('3_PDL1_l66_s627125_mpnn8_model1.pdb'))
            c1 = self.runtime.get_complex_model(self.pdb, 'A', str(traj_pdb), 66, guess_settings, True)
            with patch.object(c1, 'prep_inputs') as prep_spy:
                c2 = self.runtime.get_complex_model(self.pdb, 'A', str(traj_pdb), 66, guess_settings, True)
                self.assertIs(c2, c1)
                self.assertEqual(prep_spy.call_count, 1)

            c3 = self.runtime.get_complex_model(self.pdb, 'A', str(traj_pdb), 68, guess_settings, True)
            self.assertIsNot(c3, c1)
            self.assertIsNone(self.runtime.binder_model)

            bumped_recycles = dict(guess_settings, num_recycles_validation=4)
            c4 = self.runtime.get_complex_model(self.pdb, 'A', str(traj_pdb), 68, bumped_recycles, True)
            self.assertIsNot(c4, c3)


if __name__ == '__main__':
    unittest.main()
