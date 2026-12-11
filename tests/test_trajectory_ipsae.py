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
    # Locate `best_log = ...` and its immediately following `if` statement (anchored by name,
    # immune to trailing telemetry lines before `return af_model`).
    best_log_idx = next(
        i for i, node in enumerate(fn.body)
        if isinstance(node, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == "best_log" for t in node.targets)
    )
    stmts = fn.body[best_log_idx:best_log_idx + 2]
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
        """Extract the trajectory_metrics AST statements from bindcraft.py and verify behavioral rounding."""
        source = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
        tree = ast.parse(source)

        extracted_stmts = None
        for node in ast.walk(tree):
            body = getattr(node, "body", None)
            if not isinstance(body, list):
                continue
            for idx, stmt in enumerate(body):
                if (
                    isinstance(stmt, ast.Assign)
                    and len(stmt.targets) == 1
                    and isinstance(stmt.targets[0], ast.Name)
                    and stmt.targets[0].id == "trajectory_metrics"
                    and isinstance(stmt.value, ast.Call)
                    and isinstance(stmt.value.func, ast.Name)
                    and stmt.value.func.id == "copy_dict"
                ):
                    # Collect statements through the subsequent trajectory_metrics rounding assignment
                    block = [stmt]
                    for follow in body[idx + 1 : idx + 8]:
                        if (
                            isinstance(follow, ast.Assign)
                            and len(follow.targets) == 1
                            and isinstance(follow.targets[0], ast.Name)
                            and follow.targets[0].id == "trajectory_pdb"
                        ):
                            continue
                        block.append(follow)
                        if (
                            isinstance(follow, ast.Assign)
                            and len(follow.targets) == 1
                            and isinstance(follow.targets[0], ast.Name)
                            and follow.targets[0].id == "trajectory_metrics"
                        ):
                            extracted_stmts = block
                            break
                    break
            if extracted_stmts is not None:
                break

        self.assertIsNotNone(extracted_stmts, "Could not locate trajectory_metrics block in bindcraft.py")
        mod = ast.Module(body=extracted_stmts, type_ignores=[])
        ast.fix_missing_locations(mod)
        code = compile(mod, str(ROOT / "bindcraft.py"), "exec")

        trajectory = types.SimpleNamespace(
            aux={"log": {"ipSAE": 0.75126}},
            _tmp={"best": {"aux": {"log": {"plddt": 0.923, "i_ptm": 0.871}}}},
        )
        ns = {"trajectory": trajectory, "copy_dict": dict}
        exec(code, ns)

        self.assertEqual(ns["trajectory_metrics"]["ipSAE"], 0.7513)
        self.assertEqual(ns["trajectory_metrics"]["plddt"], 0.92)
        self.assertEqual(ns["trajectory_metrics"]["i_ptm"], 0.87)

    def test_calculate_ipsae_preserves_exact_float32_reduction_order_and_rounding(self):
        import numpy as np
        from functions.ipsae_utils import calculate_ipsae

        # Edge case 1: (1, 1) float32 rounding boundary (must match baseline 0.2127, not 0.2128)
        pae_1x1 = np.array([[0.0, 12.0], [1.99844253, 0.0]], dtype=np.float32)
        res_1x1 = calculate_ipsae(pae_1x1, 1, 1)
        self.assertEqual(res_1x1["ipSAE"], 0.2127)
        self.assertEqual(res_1x1["ipSAE_binder"], 0.2127)

        # Edge case 2: 9x9 float32 (8, 1) with masked entry mid-row (must match baseline 0.1576, not 0.1577)
        pae_9x9 = np.full((9, 9), 12.0, dtype=np.float32)
        pae_9x9[8, :8] = np.array([1.8, 6.4, 12.0, 3.3, 3.9, 7.4, 0.9, 3.5], dtype=np.float32)
        res_9x9 = calculate_ipsae(pae_9x9, 8, 1)
        self.assertEqual(res_9x9["ipSAE"], 0.1576)
        self.assertEqual(res_9x9["ipSAE_binder"], 0.1576)
        self.assertEqual(res_9x9["ipSAE_target"], 0.0)
        self.assertEqual(res_9x9["n0dom"], 8)


if __name__ == "__main__":
    unittest.main()
