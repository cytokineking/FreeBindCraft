"""Exercise the real CLI argument definitions without loading GPU libraries."""
import argparse
import ast
import contextlib
import io
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import warnings


ROOT = Path(__file__).resolve().parents[1]
source = ast.parse((ROOT / 'bindcraft.py').read_text())
start = next(i for i, node in enumerate(source.body)
             if isinstance(node, ast.Assign) and any(
                 isinstance(target, ast.Name) and target.id == 'parser' for target in node.targets))
end = next(i for i, node in enumerate(source.body[start:], start)
           if isinstance(node, ast.If) and isinstance(node.test, ast.Compare)
           and isinstance(node.test.left, ast.Attribute) and node.test.left.attr == 'seed')
PARSER = compile(ast.fix_missing_locations(ast.Module(body=source.body[start:end], type_ignores=[])),
                 str(ROOT / 'bindcraft.py'), 'exec')

_dep_start = next(
    i for i, node in enumerate(source.body)
    if isinstance(node, ast.Assign) and any(
        isinstance(target, ast.Name) and target.id == '_legacy_tc_json' for target in node.targets
    )
)
_dep_end = next(
    i for i, node in enumerate(source.body[_dep_start:], _dep_start)
    if isinstance(node, ast.If)
    and isinstance(node.test, ast.BoolOp)
    and any(isinstance(v, ast.Name) and v.id == '_deprecated_length_flags' for v in node.test.values)
) + 1
DEPRECATION_CHECK = compile(
    ast.fix_missing_locations(ast.Module(body=source.body[_dep_start:_dep_end], type_ignores=[])),
    str(ROOT / 'bindcraft.py'),
    'exec',
)


class TrajectoryCliTests(unittest.TestCase):
    def parse_with_parser(self, *arguments):
        env = {'argparse': argparse}
        with patch.object(sys, 'argv', ['bindcraft.py', *arguments]):
            exec(PARSER, env)
        return env['args'], env['parser']

    def parse(self, *arguments):
        return self.parse_with_parser(*arguments)[0]

    def resolve_deprecated(self, *arguments, advanced_settings=None, is_worker=False):
        args, parser = self.parse_with_parser(*arguments)
        env = {
            'args': args,
            'parser': parser,
            'advanced_settings': dict(advanced_settings or {}),
            '_design_workers_mod': SimpleNamespace(running_as_design_worker=lambda: is_worker),
            'sys': sys,
        }
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr), warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('error')
            exec(DEPRECATION_CHECK, env)
        return caught, stderr.getvalue()

    def test_deprecated_length_flags_are_hidden_and_default_to_none(self):
        args, parser = self.parse_with_parser()
        self.assertIsNone(args.trajectory_cache)
        self.assertIsNone(args.attempts_per_length)
        self.assertIsNone(args.accepted_per_length)
        for flag in ('--trajectory-cache', '--no-trajectory-cache', '--attempts-per-length', '--accepted-per-length'):
            self.assertEqual(parser._option_string_actions[flag].help, argparse.SUPPRESS)
        help_text = parser.format_help()
        for flag in ('--trajectory-cache', '--no-trajectory-cache', '--attempts-per-length', '--accepted-per-length'):
            self.assertNotIn(flag, help_text)

    def test_deprecated_flags_emit_brief_coordinator_only_note_and_never_fail_under_werror(self):
        caught, stderr = self.resolve_deprecated()
        self.assertEqual(caught, [])
        self.assertEqual(stderr, '')

        args = self.parse('--trajectory-cache', '--attempts-per-length', '12', '--accepted-per-length', '5')
        self.assertIs(args.trajectory_cache, True)
        self.assertEqual((args.attempts_per_length, args.accepted_per_length), (12, 5))

        for cli_args, adv, expected_token in [
            (('--trajectory-cache',), {}, '--trajectory-cache'),
            (('--no-trajectory-cache',), {}, '--no-trajectory-cache'),
            (('--attempts-per-length', '12'), {}, '--attempts-per-length'),
            (('--accepted-per-length', '5'), {}, '--accepted-per-length'),
            ((), {'trajectory_cache': False}, 'advanced.trajectory_cache'),
        ]:
            with self.subTest(cli_args=cli_args, adv=adv):
                warned, err_text = self.resolve_deprecated(*cli_args, advanced_settings=adv)
                self.assertEqual(warned, [])
                self.assertIn(expected_token, err_text)
                self.assertIn('ignoring deprecated', err_text)
                # Suppressed inside worker subprocesses to prevent 1 + N_workers duplicate notes
                _, worker_err = self.resolve_deprecated(*cli_args, advanced_settings=adv, is_worker=True)
                self.assertEqual(worker_err, '')

    def test_repeat_rejects_zero_negative_and_noninteger_values(self):
        for value in ('0', '-2', '1.5'):
            with self.subTest(value=value), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as caught:
                    self.parse('--attempts-per-length', value)
                self.assertEqual(caught.exception.code, 2)

    def test_accepted_design_target_rejects_invalid_values(self):
        for value in ('0', '-2', '1.5'):
            with self.subTest(value=value), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as caught:
                    self.parse('--accepted-per-length', value)
                self.assertEqual(caught.exception.code, 2)

    def test_non_boolean_advanced_trajectory_cache_still_rejected(self):
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as caught:
                self.resolve_deprecated(advanced_settings={'trajectory_cache': 'yes'})
        self.assertEqual(caught.exception.code, 2)


if __name__ == '__main__':
    unittest.main()
