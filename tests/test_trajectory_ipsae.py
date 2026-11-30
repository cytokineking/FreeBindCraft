"""Behavioral regression tests for propagating trajectory ipSAE into trajectory_stats.csv."""

import ast
import pathlib
import types
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent


def _extract_binder_hallucination_ipsae_code() -> types.CodeType:
    """Compile the trailing ipSAE calculation block of binder_hallucination."""
    source = (ROOT / "functions" / "colabdesign_utils.py").read_text(encoding="utf-8")
    tree = ast.parse(source)
    fn = next(
        node
        for node in tree.body
        if isinstance(node, ast.FunctionDef) and node.name == "binder_hallucination"
    )
    # Trailing statements right before `return af_model`:
    #   best_log = ...
    #   if af_model.aux["log"]["terminate"] == "": ...
    stmts = fn.body[-3:-1]
    mod = ast.Module(body=stmts, type_ignores=[])
    ast.fix_missing_locations(mod)
    return compile(mod, str(ROOT / "functions" / "colabdesign_utils.py"), "exec")


class TestTrajectoryIpsaePropagation(unittest.TestCase):
    def test_binder_hallucination_writes_ipsae_to_best_aux_log_and_aux_log(self):
        code = _extract_binder_hallucination_ipsae_code()
        af_model = types.SimpleNamespace(
            _target_len=100,
            aux={"log": {"terminate": ""}},
            _tmp={
                "best": {
                    "aux": {
                        "pae": [[1.0]],
                        "log": {"plddt": 0.92, "ptm": 0.89, "i_ptm": 0.87, "pae": 0.14, "i_pae": 0.09},
                    }
                }
            },
        )
        ns = {
            "af_model": af_model,
            "length": 65,
            "np": types.SimpleNamespace(array=lambda x: x),
            "calculate_ipsae": lambda pae, tlen, blen: {"ipSAE": 0.75},
            "vprint": lambda *_a, **_kw: None,
        }
        exec(code, ns)

        self.assertEqual(af_model.aux["log"]["ipSAE"], 0.75)
        self.assertEqual(af_model._tmp["best"]["aux"]["log"]["ipSAE"], 0.75)

    def test_binder_hallucination_sets_none_when_terminated(self):
        code = _extract_binder_hallucination_ipsae_code()
        af_model = types.SimpleNamespace(
            _target_len=100,
            aux={"log": {"terminate": "low_plddt"}},
            _tmp={"best": {"aux": {"log": {"plddt": 0.5}}}},
        )
        ns = {
            "af_model": af_model,
            "length": 65,
            "np": types.SimpleNamespace(array=lambda x: x),
            "calculate_ipsae": lambda *_a: (_ for _ in ()).throw(AssertionError("should not calculate")),
            "vprint": lambda *_a, **_kw: None,
        }
        exec(code, ns)

        self.assertIsNone(af_model.aux["log"]["ipSAE"])
        self.assertIsNone(af_model._tmp["best"]["aux"]["log"]["ipSAE"])

    def test_bindcraft_preserves_ipsae_when_present_only_in_aux_log(self):
        source = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
        lines = source.splitlines()
        start = next(
            i for i, line in enumerate(lines)
            if 'trajectory_metrics = copy_dict(trajectory._tmp["best"]["aux"]["log"])' in line
        )
        # Dedent the 4 lines: copy_dict, fallback merge, rounding
        snippet_lines = [
            lines[start].lstrip(),
            lines[start + 1].lstrip(),
            "    " + lines[start + 2].lstrip(),
            next(line.lstrip() for line in lines[start : start + 10] if "round(v, 2)" in line),
        ]
        code = compile("\n".join(snippet_lines), "bindcraft_metrics", "exec")
        trajectory = types.SimpleNamespace(
            aux={"log": {"ipSAE": 0.7512}},
            _tmp={"best": {"aux": {"log": {"plddt": 0.923, "i_ptm": 0.871}}}},
        )
        ns = {"trajectory": trajectory, "copy_dict": dict}
        exec(code, ns)

        self.assertEqual(ns["trajectory_metrics"]["ipSAE"], 0.75)
        self.assertEqual(ns["trajectory_metrics"]["i_ptm"], 0.87)


if __name__ == "__main__":
    unittest.main()
