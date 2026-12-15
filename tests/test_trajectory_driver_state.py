"""Exercise the real driver loop with CPU-only scientific stubs."""
import ast
import contextlib
import copy
import gc
import io
import os
from pathlib import Path
import random
import tempfile
from types import SimpleNamespace
import unittest
import warnings

ROOT = Path(__file__).resolve().parents[1]
source = ast.parse((ROOT / 'bindcraft.py').read_text())
start = next(
    i for i, n in enumerate(source.body)
    if isinstance(n, ast.Assign)
    and any(isinstance(t, ast.Name) and t.id == 'script_start_time' for t in n.targets)
)
end = next(
    i for i, n in enumerate(source.body)
    if isinstance(n, ast.Assign)
    and any(isinstance(t, ast.Name) and t.id == 'elapsed_time' for t in n.targets)
)
DRIVER_LOOP = compile(
    ast.fix_missing_locations(ast.Module(body=source.body[start:end], type_ignores=[])),
    str(ROOT / 'bindcraft.py'),
    'exec',
)


class FakeRuntime:
    instances = []

    def __init__(self, *args, **kwargs):
        self.model = object()
        self.init_kwargs = dict(kwargs)
        self.release_calls = 0
        self.invalidated = False
        FakeRuntime.instances.append(self)

    def release_outputs(self, *args, **kwargs):
        self.release_calls += 1

    def invalidate(self, *args, **kwargs):
        self.model = None
        self.invalidated = True


class FakeTrajectory:
    def __init__(self, length, terminated):
        self.length = length
        self.aux = {'log': {'terminate': terminated}}
        self._tmp = {'best': {'aux': {'log': {'plddt': 0.8, 'ptm': 0.7, 'i_ptm': 0.6,
                                             'pae': 0.1, 'i_pae': 0.2}}}}

    def get_seq(self, get_best=True):
        return ['A' * self.length]


class FakeModel:
    def prep_inputs(self, **kwargs):
        pass


class DriverHarness:
    def __init__(self, root):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        self.pdb = self.root / 'target.pdb'
        self.pdb.write_text('TARGET')
        keys = [
            'Accepted', 'Accepted/Ranked', 'Trajectory', 'Trajectory/Relaxed',
            'Trajectory/LowConfidence', 'Trajectory/Clashing', 'Trajectory/Plots',
            'Trajectory/Animation', 'MPNN', 'MPNN/Binder', 'MPNN/Relaxed', 'Rejected',
        ]
        self.paths = {key: str(self.root / key) for key in keys}
        for path in self.paths.values():
            Path(path).mkdir(parents=True, exist_ok=True)
        self.counter = 0
        self.all_lengths = []
        self.runtimes_seen = []
        self.prediction_calls = []
        self.af_builds = []
        self.advanced = dict(
            design_algorithm='4stage', enable_mpnn=True, num_seqs=1,
            force_reject_AA=False, omit_AAs='', optimise_beta=False, num_recycles_validation=3,
            af_params_dir='unused', predict_initial_guess=False, predict_bigbang=False,
            rm_template_seq_predict=False, rm_template_sc_predict=False,
            save_mpnn_fasta=False, remove_unrelaxed_complex=False, remove_binder_monomer=False,
            save_design_animations=False, remove_unrelaxed_trajectory=False,
            max_mpnn_sequences=1, start_monitoring=100, enable_rejection_check=False,
        )
        self.target = dict(
            design_path=str(self.root), binder_name='UBQ', starting_pdb=str(self.pdb),
            chains='A', target_hotspot_residues='A44', lengths=[65, 200],
            number_of_final_designs=20,
        )

    def run(self, outcomes, *, goal=20, max_attempts=None, stop_after=None, choice_lengths=None, rng_seed=42):
        outcomes = iter(outcomes)
        self.target['number_of_final_designs'] = goal
        calls = []
        self.finalization_calls = []
        current = {'outcome': None, 'length': None}
        outer = self
        py_rng = random.Random(rng_seed)
        planned_choices = iter(choice_lengths) if choice_lengths is not None else None

        class Random:
            def randint(self, *args, **kwargs):
                outer.counter += 1
                return [outer.counter]

            def choice(self, values):
                if planned_choices is not None:
                    chosen = next(planned_choices)
                    assert chosen in values, f'{chosen} not in sampled range'
                    return chosen
                return py_rng.choice(values)

        class Shutil:
            def copy(self, source, dest):
                (Path(dest) / Path(source).name).write_text('accepted')

        def binder(name, pdb, chains, hotspot, length, seed, helicity, models, settings, paths, failure, runtime=None):
            result = next(outcomes)
            current.update(outcome=result, length=length)
            calls.append((length, result))
            self.all_lengths.append(length)
            self.runtimes_seen.append(runtime)
            if result == 'crash':
                raise RuntimeError('interrupted')
            terminated = {'clash': 'Clashing', 'low_confidence': 'LowConfidence'}.get(result, '')
            return FakeTrajectory(length, terminated)

        scores = {
            key: 0 for key in [
                'binder_score', 'surface_hydrophobicity', 'interface_sc', 'interface_packstat',
                'interface_dG', 'interface_dSASA', 'interface_dG_SASA_ratio', 'interface_fraction',
                'interface_hydrophobicity', 'interface_nres', 'interface_interface_hbonds',
                'interface_hbond_percentage', 'interface_delta_unsat_hbonds',
                'interface_delta_unsat_hbonds_percentage',
            ]
        }

        def interface(*args, **kwargs):
            return scores, {}, '' if current['outcome'] == 'no_interface' else 'B1'

        def check_goal(*args, **kwargs):
            if kwargs.get('finalize'):
                self.finalization_calls.append(kwargs['rank_by'])
            return len(list((self.root / 'Accepted').glob('*.pdb'))) >= goal

        def check_trajectories(*args, **kwargs):
            return stop_after is not None and len(calls) >= stop_after

        def mpnn(*args, **kwargs):
            count = self.advanced['num_seqs']
            return {
                'seq': ['A' * (current['length'] - 1) + 'CDEFGH'[i] for i in range(count)],
                'score': [float(i) for i in range(count)],
                'seqid': [0.0] * count,
            }

        def predict_complex(*args, **kwargs):
            self.prediction_calls.append(args[1])
            return ({1: dict(metrics)}, current['outcome'] != 'early_reject', {})

        class FailureFrame:
            columns = []

            def to_csv(self, *args, **kwargs):
                pass

        metrics = {'pLDDT': 80.0, 'pTM': 0.5, 'i_pTM': 0.5, 'pAE': 1.0, 'i_pAE': 1.0}
        FakeRuntime.instances.clear()
        env = dict(
            time=__import__('time'), os=os, gc=gc, warnings=warnings,
            np=SimpleNamespace(random=Random(), arange=lambda start, end: list(range(start, end))),
            shutil=Shutil(), copy_dict=copy.deepcopy,
            args=SimpleNamespace(rank_by='i_pTM', max_attempts=max_attempts),
            TrajectoryDesignRuntime=FakeRuntime,
            target_settings=copy.deepcopy(self.target),
            advanced_settings=copy.deepcopy(self.advanced), filters={}, design_paths=self.paths,
            mpnn_csv=str(self.root / 'mpnn.csv'), trajectory_csv=str(self.root / 'trajectories.csv'),
            final_csv=str(self.root / 'final.csv'), failure_csv=str(self.root / 'failures.csv'),
            rejected_mpnn_full_stats_csv=str(self.root / 'rejected.csv'),
            filter_column_names_for_rejected_log=[],
            final_labels=[], design_labels=[], settings_file='target', filters_file='filters',
            advanced_file='advanced',
            design_models=[0], prediction_models=[0], multimer_validation=False, use_pyrosetta=False,
            check_accepted_designs=check_goal, check_n_trajectories=check_trajectories,
            load_helicity=lambda settings: 0, binder_hallucination=binder,
            pr_relax=lambda *a, **k: None,
            calculate_clash_score=lambda *a: 0, calc_ss_percentage=lambda *a, **k: (0, 0, 0, 0, 0, 0, 0, 0),
            score_interface=interface, validate_design_sequence=lambda *a: '', target_pdb_rmsd=lambda *a: 0,
            insert_data=lambda *a: None, mpnn_gen_sequence=mpnn,
            mk_afdesign_model=lambda **k: (self.af_builds.append(k.get('protocol')), FakeModel())[1],
            predict_binder_complex=predict_complex,
            predict_binder_alone=lambda *a, **k: {1: dict(metrics)},
            calculate_averages=lambda *a, **k: dict(metrics),
            check_filters=lambda *a: {} if current['outcome'] == 'final_reject' else True,
            pd=SimpleNamespace(read_csv=lambda *a, **k: FailureFrame()),
            clear_mem=lambda: None, clear_dssp_cache=lambda: None, rmsd_binder=0,
            mpnn_interface_residues='B1',
        )
        with contextlib.redirect_stdout(io.StringIO()):
            exec(DRIVER_LOOP, env)
        return calls


class DriverStateTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def test_driver_samples_lengths_per_trajectory_with_resident_runtime_and_no_schedule_file(self):
        h = DriverHarness(Path(self.tmp.name) / 'random-lengths')
        expected = [65, 142, 88, 200, 111]
        calls = h.run(
            ['clash', 'low_confidence', 'no_interface', 'final_reject', 'success'],
            goal=10,
            max_attempts=5,
            choice_lengths=expected,
        )
        self.assertEqual([n for n, _ in calls], expected)
        self.assertEqual(len(FakeRuntime.instances), 1)
        rt = FakeRuntime.instances[0]
        self.assertEqual(rt.init_kwargs.get('length_range'), (65, 200))
        self.assertTrue(all(seen is rt for seen in h.runtimes_seen))
        self.assertEqual(rt.release_calls, 5)
        self.assertTrue(rt.invalidated)
        self.assertFalse((h.root / '.trajectory-schedule.json').exists())

    def test_max_attempts_counts_only_current_invocation(self):
        h = DriverHarness(Path(self.tmp.name) / 'resume-max-attempts')
        first = h.run(['success'], goal=10, stop_after=1, choice_lengths=[80])
        second = h.run(['success'], goal=10, max_attempts=1, choice_lengths=[120])
        self.assertEqual([n for n, _ in first + second], [80, 120])
        self.assertEqual(len(second), 1)
        self.assertFalse((h.root / '.trajectory-schedule.json').exists())

    def test_multiple_accepted_outputs_respect_mpnn_limit_and_global_goal(self):
        h = DriverHarness(Path(self.tmp.name) / 'global-goal')
        h.advanced.update(num_seqs=3, max_mpnn_sequences=3)
        calls = h.run(['success'], goal=2, choice_lengths=[90])
        self.assertEqual(len(calls), 1)
        self.assertEqual(len(list((h.root / 'Accepted').glob('*.pdb'))), 2)
        self.assertEqual(len(h.prediction_calls), 2)

        h = DriverHarness(Path(self.tmp.name) / 'mpnn-cap')
        h.advanced.update(num_seqs=3, max_mpnn_sequences=2)
        calls = h.run(['success', 'clash'], goal=10, max_attempts=2, choice_lengths=[82, 116])
        self.assertEqual([n for n, _ in calls], [82, 116])
        self.assertEqual(len(list((h.root / 'Accepted').glob('*.pdb'))), 2)
        self.assertEqual(len(h.prediction_calls), 2)

    def test_attempt_cap_finalizes_partial_and_empty_results(self):
        for outcome in ('success', 'clash', 'low_confidence', 'no_interface'):
            with self.subTest(outcome=outcome):
                h = DriverHarness(Path(self.tmp.name) / f'partial-{outcome}')
                calls = h.run([outcome], goal=10, max_attempts=1, choice_lengths=[100])
                self.assertEqual(len(calls), 1)
                self.assertEqual(h.finalization_calls, ['Average_i_pTM'])
                self.assertFalse((h.root / '.trajectory-schedule.json').exists())

    def test_early_reject_skips_lazy_monomer_model_construction(self):
        h = DriverHarness(Path(self.tmp.name) / 'lazy-monomer')
        calls = h.run(['early_reject', 'success'], goal=1, max_attempts=2, choice_lengths=[75, 125])
        self.assertEqual([c[1] for c in calls], ['early_reject', 'success'])
        self.assertEqual(h.af_builds.count('binder'), 2)
        self.assertEqual(h.af_builds.count('hallucination'), 1)


if __name__ == '__main__':
    unittest.main()
