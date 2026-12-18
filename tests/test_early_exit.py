"""Unit tests for zero-dependency trajectory early exit (Option B: off|shadow|safe|balanced)."""
from __future__ import annotations

import glob
import json
import os
import tempfile
import unittest
from unittest.mock import patch

from functions import early_exit
from functions import telemetry_utils


ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class EarlyExitPolicyAllPresetsTests(unittest.TestCase):
    """Verify config-based physics guard against ALL 22 shipped settings_advanced/*.json files."""

    def test_all_22_shipped_presets_classify_accurately(self):
        paths = sorted(glob.glob(os.path.join(ROOT, "settings_advanced", "*.json")))
        self.assertEqual(len(paths), 22, f"Expected 22 preset files, found {len(paths)}")

        for path in paths:
            name = os.path.basename(path)
            with open(path, "r", encoding="utf-8") as fh:
                adv = json.load(fh)

            # Mode = off is always inactive
            pol_off = early_exit.resolve_early_exit_policy("off", adv)
            self.assertFalse(pol_off.active, name)
            self.assertFalse(pol_off.enforcing, name)

            pol_safe = early_exit.resolve_early_exit_policy("safe", adv)
            pol_bal = early_exit.resolve_early_exit_policy("balanced", adv)
            pol_sh = early_exit.resolve_early_exit_policy("shadow", adv)

            if name.startswith("apple_silicon"):
                # Small 1-sequence presets must bypass cleanly
                for pol in (pol_safe, pol_bal, pol_sh):
                    self.assertFalse(pol.active, f"{name} should bypass")
                    self.assertEqual(pol.tier, "bypass", name)
            elif name.startswith("betasheet_"):
                # weights_helicity == -2.0 <= -1.0 must bypass BEFORE step-down
                for pol in (pol_safe, pol_bal, pol_sh):
                    self.assertFalse(pol.active, f"{name} must bypass")
                    self.assertEqual(pol.tier, "bypass", name)
                    self.assertIn("betasheet_helicity_weight", pol.reason, name)
            elif name in ("peptide_3stage_multimer_mpnn.json", "peptide_3stage_multimer_mpnn_flexible.json"):
                # 3-stage peptide interface redesign (mpnn_fix_interface=false) stays bypassed in v2.7.0
                # to preserve 0/507 historical wipeouts on hard peptide targets (11/20 lost in balanced).
                for pol in (pol_safe, pol_bal, pol_sh):
                    self.assertFalse(pol.active, f"{name} must bypass")
                    self.assertEqual(pol.tier, "bypass", name)
                    self.assertEqual(pol.reason, "peptide_interface_redesign", name)
            elif name == "peptide_3stage_multimer_flexible.json":
                self.assertTrue(pol_safe.active and pol_safe.enforcing, name)
                self.assertEqual(pol_safe.protocol_family, "3stage_peptide")
                self.assertEqual(pol_safe.tier, "step_down")
                self.assertEqual(pol_safe.checkpoints, (75,))
                self.assertFalse(pol_safe.protect_beta)
                self.assertEqual(pol_bal.tier, "step_down")
                self.assertEqual(pol_bal.checkpoints, (35, 50, 75, 90, "pre_mpnn"))
                self.assertTrue(pol_sh.active and not pol_sh.enforcing)
            elif name == "peptide_3stage_multimer.json":
                self.assertTrue(pol_safe.active and pol_safe.enforcing, name)
                self.assertEqual(pol_safe.protocol_family, "3stage_peptide")
                self.assertEqual(pol_safe.tier, "standard")
                self.assertEqual(pol_safe.checkpoints, (75,))
            elif name in ("default_4stage_multimer.json", "default_4stage_multimer_hardtarget.json"):
                # CRITICAL: weights_helicity == -0.3 must NOT be bypassed!
                self.assertTrue(pol_safe.active and pol_safe.enforcing, f"{name} must stay active (helicity=-0.3)")
                self.assertEqual(pol_safe.protocol_family, "4stage")
                self.assertEqual(pol_safe.tier, "standard")
                self.assertEqual(pol_safe.checkpoints, (75,))
                self.assertTrue(pol_safe.protect_beta)
                self.assertEqual(pol_bal.tier, "standard")
                self.assertEqual(pol_bal.checkpoints, (35, 50, 75, 90, "pre_mpnn"))
                self.assertFalse(pol_bal.protect_beta)
            elif name.startswith("default_4stage_multimer_"):
                # flexible / mpnn / combined default 4stage presets must step down
                self.assertTrue(pol_safe.active and pol_safe.enforcing, name)
                self.assertEqual(pol_safe.protocol_family, "4stage")
                self.assertEqual(pol_safe.tier, "step_down", name)
                self.assertTrue(pol_safe.protect_beta, name)
                self.assertEqual(pol_bal.tier, "step_down", name)
            else:
                self.fail(f"Unhandled preset in test: {name}")

    def test_custom_and_unsupported_configs_bypass_safely(self):
        with open(os.path.join(ROOT, "settings_advanced", "default_4stage_multimer.json"), "r", encoding="utf-8") as fh:
            base = json.load(fh)

        for label, overrides in [
            ("random_helicity", {"random_helicity": True}),
            ("2stage", {"design_algorithm": "2stage"}),
            ("nonstandard_iters", {"soft_iterations": 100}),
            ("mpnn_disabled", {"enable_mpnn": False}),
            ("non_multimer", {"use_multimer_design": False}),
            ("weights_helicity_minus_1", {"weights_helicity": -1.0}),
            ("optimise_beta_disabled", {"optimise_beta": False}),
            ("sample_models_disabled", {"sample_models": False}),
            ("nonstandard_recycles", {"num_recycles_design": 7}),
            ("nonstandard_helicity_pos", {"weights_helicity": 4.0}),
            ("custom_beta_extra_soft", {"optimise_beta_extra_soft": 25}),
            ("4s_weights_in_3stage", {"design_algorithm": "3stage"}),
        ]:
            cfg = dict(base, **overrides)
            pol = early_exit.resolve_early_exit_policy("balanced", cfg)
            self.assertFalse(pol.active, f"Expected bypass for {label}")
            self.assertEqual(pol.tier, "bypass", label)

        # no_filters.json (all thresholds None) bypasses enforcing modes, keeps shadow active
        no_filters = {"Average_i_pTM": {"threshold": None, "higher": True}}
        pol_nf_safe = early_exit.resolve_early_exit_policy("safe", base, filters=no_filters)
        self.assertFalse(pol_nf_safe.active)
        self.assertEqual(pol_nf_safe.reason, "no_active_filters")
        pol_nf_shadow = early_exit.resolve_early_exit_policy("shadow", base, filters=no_filters)
        self.assertTrue(pol_nf_shadow.active and not pol_nf_shadow.enforcing)

        pol_bench = early_exit.resolve_early_exit_policy("balanced", base, bypass_gates=True)
        self.assertFalse(pol_bench.active)
        self.assertEqual(pol_bench.reason, "benchmark_bypass_gates_active")

    def test_env_resolution_and_invalid_mode(self):
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("BINDCRAFT_EARLY_EXIT", None)
            self.assertEqual(early_exit.resolve_early_exit_mode(None), "safe")
            self.assertEqual(early_exit.resolve_early_exit_mode("off"), "off")
        with patch.dict(os.environ, {"BINDCRAFT_EARLY_EXIT": "off"}):
            self.assertEqual(early_exit.resolve_early_exit_mode(None), "off")
            self.assertEqual(early_exit.resolve_early_exit_mode("balanced"), "balanced")
        with patch.dict(os.environ, {"BINDCRAFT_EARLY_EXIT": "safe"}):
            self.assertEqual(early_exit.resolve_early_exit_mode(None), "safe")
            self.assertEqual(early_exit.resolve_early_exit_mode("balanced"), "balanced")
        with self.assertRaises(ValueError):
            early_exit.resolve_early_exit_mode("aggressive")


class EarlyExitScoringAndControllerTests(unittest.TestCase):
    def _make_log(self, n: int, *, plddt: float, i_ptm: float, i_pae: float, i_con: float = 3.5, loss: float = 5.0):
        return [
            {
                "plddt": plddt,
                "i_ptm": i_ptm,
                "i_pae": i_pae,
                "i_con": i_con,
                "loss": loss,
            }
            for _ in range(n)
        ]

    def _base_4s_adv(self):
        with open(os.path.join(ROOT, "settings_advanced", "default_4stage_multimer.json"), "r", encoding="utf-8") as fh:
            return json.load(fh)

    def _base_pep_adv(self):
        with open(os.path.join(ROOT, "settings_advanced", "peptide_3stage_multimer.json"), "r", encoding="utf-8") as fh:
            return json.load(fh)

    def test_feature_extraction_quantization_and_missing_handling(self):
        log = self._make_log(10, plddt=0.716, i_ptm=0.314, i_pae=0.456, i_con=3.219, loss=5.126)
        log[2]["plddt"] = 0.804
        feats = early_exit.extract_step_features(log, 10)
        self.assertIsNotNone(feats)
        self.assertEqual(feats[0], 0.80)  # cum_max_plddt quantized to 2 decimals
        self.assertEqual(feats[1], 0.31)
        self.assertEqual(feats[2], 0.46)
        self.assertEqual(feats[3], 0.72)  # r5_med_plddt
        self.assertEqual(feats[6], 3.22)  # r5_med_i_con
        self.assertEqual(feats[7], 5.13)  # r5_med_loss

        # Missing or non-finite primary feature must never trigger exit
        should_exit, _z, _cut = early_exit.score_checkpoint("4stage", 75, "standard", [None] * 8)
        self.assertFalse(should_exit)
        should_exit_nan, _z2, _cut2 = early_exit.score_checkpoint("4stage", 75, "standard", [float("nan")] + [0.1] * 7)
        self.assertFalse(should_exit_nan)

    def test_safe_mode_step75_triggers_and_protects_beta(self):
        pol = early_exit.resolve_early_exit_policy("safe", self._base_4s_adv())
        weak_model = type("DummyAF", (), {"_tmp": {"log": self._make_log(75, plddt=0.55, i_ptm=0.10, i_pae=0.75, i_con=4.8, loss=8.0)}})()

        # Without beta detection: step 35 is NOT checked in safe mode; step 75 triggers!
        ctrl = early_exit.EarlyExitController(pol, design_name="d_weak")
        self.assertFalse(ctrl.wants_checkpoint(35))
        self.assertFalse(ctrl.wants_checkpoint(50))
        self.assertTrue(ctrl.wants_checkpoint(75))
        with self.assertRaises(early_exit.EarlyExitTriggered) as ctx:
            ctrl.check_step(weak_model, 75)
        self.assertEqual(ctx.exception.gate_name, "EARLY_EXIT_T75")
        self.assertIn(ctx.exception.gate_name, telemetry_utils.EXIT_GATES)

        # With beta detection: step 75 MUST be skipped (protected)!
        ctrl_beta = early_exit.EarlyExitController(pol, design_name="d_beta")
        ctrl_beta.set_beta_detected(True)
        self.assertFalse(ctrl_beta.check_step(weak_model, 75))
        self.assertIsNone(ctrl_beta.triggered_event)
        self.assertEqual(ctrl_beta.evaluations[-1]["skipped_reason"], "beta_protected")

        # Strong trajectory must continue cleanly
        strong_model = type("DummyAF", (), {"_tmp": {"log": self._make_log(75, plddt=0.92, i_ptm=0.84, i_pae=0.16, i_con=2.4, loss=3.2)}})()
        ctrl_ok = early_exit.EarlyExitController(pol, design_name="d_strong")
        self.assertFalse(ctrl_ok.check_step(strong_model, 75))
        self.assertIsNone(ctrl_ok.triggered_event)

    def test_balanced_mode_triggers_early_and_pre_mpnn(self):
        pol = early_exit.resolve_early_exit_policy("balanced", self._base_4s_adv())
        ctrl = early_exit.EarlyExitController(pol, design_name="d_bal")
        self.assertTrue(ctrl.wants_checkpoint(35))
        # On 4-stage, step 50 is held until after stock initial_plddt + optimise_beta
        self.assertFalse(ctrl.wants_checkpoint(50))
        self.assertTrue(ctrl.wants_checkpoint(75))
        self.assertTrue(ctrl.wants_checkpoint(90))

        weak_35 = type("DummyAF", (), {"_tmp": {"log": self._make_log(35, plddt=0.45, i_ptm=0.08, i_pae=0.80, i_con=5.0, loss=8.5)}})()
        with self.assertRaises(early_exit.EarlyExitTriggered) as ctx:
            ctrl.check_step(weak_35, 35)
        self.assertEqual(ctx.exception.gate_name, "EARLY_EXIT_T35")

        # Causal 3-feature pre_mpnn check
        ctrl_pre = early_exit.EarlyExitController(pol, design_name="d_pre")
        hit_weak = ctrl_pre.check_pre_mpnn({"plddt": 0.62, "i_ptm": 0.15, "i_pae": 0.72})
        self.assertIsNotNone(hit_weak)
        self.assertTrue(hit_weak["should_exit"])

        ctrl_pre_ok = early_exit.EarlyExitController(pol, design_name="d_pre_ok")
        hit_strong = ctrl_pre_ok.check_pre_mpnn({"plddt": 0.91, "i_ptm": 0.85, "i_pae": 0.14})
        self.assertIsNone(hit_strong)

    def test_shadow_mode_never_stops_and_writes_jsonl(self):
        pol = early_exit.resolve_early_exit_policy("shadow", self._base_4s_adv())
        ctrl = early_exit.EarlyExitController(pol, design_name="d_shadow")
        # Never interrupts pipeline in shadow mode
        for s in (35, 50, 75, 90):
            self.assertFalse(ctrl.wants_checkpoint(s))

        weak_log = self._make_log(95, plddt=0.52, i_ptm=0.12, i_pae=0.75, i_con=4.8, loss=8.0)
        ctrl.evaluate_shadow_from_log(weak_log, stock_s1_failed=False)
        ctrl.check_pre_mpnn({"plddt": 0.60, "i_ptm": 0.15, "i_pae": 0.70})
        self.assertIsNotNone(ctrl.shadow_safe_trigger)
        self.assertEqual(ctrl.shadow_safe_trigger["checkpoint"], 75)
        self.assertIsNotNone(ctrl.shadow_balanced_trigger)
        self.assertEqual(ctrl.shadow_balanced_trigger["checkpoint"], 35)

        with tempfile.TemporaryDirectory() as td:
            out = early_exit.append_shadow_record(
                td,
                ctrl,
                actual_exit_gate="FULL",
                n_accepted=0,
                length=72,
                seed=123,
            )
            self.assertIsNotNone(out)
            with open(out, "r", encoding="utf-8") as fh:
                rec = json.loads(fh.readline())
            self.assertEqual(rec["design_name"], "d_shadow")
            self.assertTrue(rec["shadow_safe_would_exit"])
            self.assertTrue(rec["shadow_balanced_would_exit"])
            self.assertEqual(rec["n_accepted"], 0)

        # Stock S1 failure skips step 50 in shadow mode (matching enforcing precedence)
        ctrl_s1 = early_exit.EarlyExitController(pol, design_name="d_s1")
        ctrl_s1.evaluate_shadow_from_log(weak_log[:50], stock_s1_failed=True)
        evaluated_ckpts = [e["checkpoint"] for e in ctrl_s1.evaluations]
        self.assertEqual(evaluated_ckpts, [35])

    def test_peptide_safe_and_balanced_modes(self):
        pol_safe = early_exit.resolve_early_exit_policy("safe", self._base_pep_adv())
        pol_bal = early_exit.resolve_early_exit_policy("balanced", self._base_pep_adv())
        self.assertTrue(pol_safe.active and pol_safe.enforcing)
        self.assertEqual(pol_safe.checkpoints, (75,))
        self.assertTrue(pol_bal.active and pol_bal.enforcing)

        weak_pep = type("DummyAF", (), {"_tmp": {"log": self._make_log(75, plddt=0.35, i_ptm=0.12, i_pae=0.72, i_con=4.6, loss=7.0)}})()
        ctrl = early_exit.EarlyExitController(pol_safe, design_name="pep_weak")
        with self.assertRaises(early_exit.EarlyExitTriggered) as ctx:
            ctrl.check_step(weak_pep, 75)
        self.assertEqual(ctx.exception.gate_name, "EARLY_EXIT_T75")

        # On 3-stage peptide, step 50 IS checked live inside balanced mode
        ctrl_b = early_exit.EarlyExitController(pol_bal, design_name="pep_bal")
        self.assertTrue(ctrl_b.wants_checkpoint(50))

    def test_step_hook_context_stops_design_loop_and_cleans_up(self):
        from functions import colabdesign_utils

        pol = early_exit.resolve_early_exit_policy("balanced", self._base_4s_adv())
        ctrl = early_exit.EarlyExitController(pol, design_name="hook_test")

        class FakeAFModel:
            def __init__(self):
                self._tmp = {"log": []}
                self.steps_run = 0

            def design(self, iters):
                for _ in range(iters):
                    self.step()

            def step(self):
                self.steps_run += 1
                self._tmp["log"].append({
                    "plddt": 0.45,
                    "i_ptm": 0.08,
                    "i_pae": 0.80,
                    "i_con": 5.0,
                    "loss": 8.5,
                })

        m = FakeAFModel()
        with self.assertRaises(early_exit.EarlyExitTriggered) as ctx:
            with colabdesign_utils._early_exit_step_hook_context(m, ctrl):
                m.design(50)
        self.assertEqual(ctx.exception.gate_name, "EARLY_EXIT_T35")
        self.assertEqual(m.steps_run, 35, "Must halt immediately at step 35 without running step 36")
        self.assertFalse(hasattr(m, "_fbc_early_exit_hook"))
        self.assertNotIn("step", m.__dict__)

        # Verify nesting outside a step-1 self-restoring wrapper preserves the fallback step hook
        class DummyBgCompiler:
            enabled = True

            def __init__(self):
                self.notified = 0

            def notify_step1_complete(self, result=None):
                self.notified += 1

        from functions import runtime_lifecycle

        m2 = FakeAFModel()
        ctrl2 = early_exit.EarlyExitController(pol, design_name="hook_nested_test")
        bg = DummyBgCompiler()
        with self.assertRaises(early_exit.EarlyExitTriggered) as ctx2:
            with (
                colabdesign_utils._early_exit_step_hook_context(m2, ctrl2),
                runtime_lifecycle.step1_gate_context(m2, bg),
            ):
                m2.design(50)
        self.assertEqual(ctx2.exception.gate_name, "EARLY_EXIT_T35")
        self.assertEqual(m2.steps_run, 35)
        self.assertEqual(bg.notified, 1)

    def test_cli_flag_forwarding_in_build_worker_command(self):
        import ast
        import sys
        import types

        with open(os.path.join(ROOT, "bindcraft.py"), "r", encoding="utf-8") as fh:
            src = fh.read()
        tree = ast.parse(src)
        fn_node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "_build_worker_command")
        mod_ast = ast.Module(body=[fn_node], type_ignores=[])
        ns = {"sys": sys, "os": os, "__file__": os.path.join(ROOT, "bindcraft.py")}
        exec(compile(mod_ast, "bindcraft.py", "exec"), ns)

        cli_args = types.SimpleNamespace(
            rank_by="i_pTM",
            no_pyrosetta=False,
            backend="pyrosetta",
            relax_backend=None,
            trajectory_relax_backend=None,
            early_filter_prune=False,
            early_exit="safe",
            pyrosetta_workers="6",
            max_attempts=20,
            seed=7,
            verbose=False,
            debug_pdbs=False,
            plots=False,
            no_plots=False,
            animations=False,
            no_animations=False,
            no_fast_kernels=False,
            mol1=False,
        )
        cmd = ns["_build_worker_command"](cli_args, "s.json", "f.json", "a.json")
        self.assertIn("--early-exit", cmd)
        self.assertEqual(cmd[cmd.index("--early-exit") + 1], "safe")
        self.assertIn("--pyrosetta-workers", cmd)
        self.assertEqual(cmd[cmd.index("--pyrosetta-workers") + 1], "6")

    def test_attempt_manifest_loader_and_deterministic_mpnn_seed(self):
        import ast
        from unittest import mock
        from functions import colabdesign_utils

        with open(os.path.join(ROOT, "bindcraft.py"), "r", encoding="utf-8") as fh:
            tree = ast.parse(fh.read())
        fn_node = next(
            n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "_load_attempt_manifest_from_env"
        )
        ns = {"os": os, "json": json}
        exec(compile(ast.Module(body=[fn_node], type_ignores=[]), "bindcraft.py", "exec"), ns)

        with tempfile.TemporaryDirectory() as td:
            mp = os.path.join(td, "manifest.json")
            with open(mp, "w", encoding="utf-8") as fh:
                json.dump(
                    {"attempts": [{"attempt_id": 0, "length": 72, "seed": 12345, "helicity": -0.3}]},
                    fh,
                )
            with mock.patch.dict(os.environ, {"FREEBINDCRAFT_ATTEMPT_MANIFEST": mp}, clear=False):
                loaded = ns["_load_attempt_manifest_from_env"]()
        self.assertEqual(len(loaded), 1)
        self.assertEqual(loaded[0]["length"], 72)
        self.assertEqual(loaded[0]["seed"], 12345)
        self.assertEqual(loaded[0]["helicity"], -0.3)
        self.assertIsInstance(loaded[0]["mpnn_seed"], int)

        class DummyMpnn:
            def __init__(self):
                self.seen = []

            def set_seed(self, val):
                self.seen.append(val)

        m = DummyMpnn()
        colabdesign_utils._reset_mpnn_seed_isolated(m, explicit_seed=998877)
        colabdesign_utils._reset_mpnn_seed_isolated(m, explicit_seed=998877)
        self.assertEqual(m.seen, [998877, 998877])

    def test_empty_filter_dict_bypasses_and_interface_aas_only_stays_active(self):
        with open(os.path.join(ROOT, "settings_advanced/default_4stage_multimer.json"), "r", encoding="utf-8") as fh:
            base = json.load(fh)
        # Empty dict {} means no active filters -> bypass in enforcing modes
        pol_empty = early_exit.resolve_early_exit_policy("safe", base, filters={})
        self.assertFalse(pol_empty.active)
        self.assertEqual(pol_empty.tier, "bypass")
        self.assertEqual(pol_empty.reason, "no_active_filters")
        # filters=None defers to caller (active)
        pol_none = early_exit.resolve_early_exit_policy("safe", base, filters=None)
        self.assertTrue(pol_none.active)
        # Nested InterfaceAAs-only threshold is an active filter -> stays enforcing
        iface_only = {"Average_InterfaceAAs": {"C": {"threshold": 0, "higher": False}}}
        pol_iface = early_exit.resolve_early_exit_policy("safe", base, filters=iface_only)
        self.assertTrue(pol_iface.active)
        self.assertTrue(pol_iface.enforcing)

    def test_shadow_record_serializes_checkpoint_features_and_logits_without_trigger(self):
        with open(os.path.join(ROOT, "settings_advanced/default_4stage_multimer.json"), "r", encoding="utf-8") as fh:
            base = json.load(fh)
        pol = early_exit.resolve_early_exit_policy("shadow", base)
        ctrl = early_exit.EarlyExitController(pol, design_name="TEST_l70_s42")
        # Strong trajectory that never triggers any early-exit gate
        strong_hist = [
            {"plddt": 0.92, "i_ptm": 0.85, "i_pae": 0.12, "i_con": 1.10, "loss": 1.50}
            for _ in range(95)
        ]
        ctrl.evaluate_shadow_from_log(strong_hist, stock_s1_failed=False)
        ctrl.check_pre_mpnn({"plddt": 0.91, "i_ptm": 0.84, "i_pae": 0.13})
        with tempfile.TemporaryDirectory() as td:
            out_path = early_exit.append_shadow_record(
                td, ctrl, actual_exit_gate="CLASH", n_accepted=0, length=70, seed=42
            )
            self.assertIsNotNone(out_path)
            with open(out_path, "r", encoding="utf-8") as fh:
                rec = json.loads(fh.read().strip())
        self.assertEqual(rec["actual_exit_gate"], "CLASH")
        self.assertFalse(rec["shadow_safe_would_exit"])
        self.assertFalse(rec["shadow_balanced_would_exit"])
        evals = rec.get("evaluations")
        self.assertIsInstance(evals, list)
        self.assertEqual([e["checkpoint"] for e in evals], [35, 50, 75, 90, "pre_mpnn"])
        for ev in evals:
            self.assertIsInstance(ev["logit"], float)
            self.assertIsInstance(ev["cutoff"], float)
            self.assertIsInstance(ev["features"], dict)
            self.assertIn("safe_would_exit", ev)
            self.assertIn("balanced_would_exit", ev)
        self.assertEqual(len(evals[0]["features"]), 8)
        self.assertEqual(len(evals[-1]["features"]), 3)

    def test_mixed_openmm_relax_vram_reserve_is_additive(self):
        from functions import design_workers

        # Same-engine OpenMM (both omm-cuda): non-additive max(1.2, 0.5) = 1.2 + 0.75 = 1.95
        same_omm = design_workers.estimate_non_jax_gpu_reserve_gb(
            "openmm", relax_backend="auto", trajectory_relax_backend=None, environ={}, platform="linux"
        )
        # Mixed OpenMM (legacy traj + omm-cuda MPNN, and reverse): additive 1.2 + 0.5 + 0.75 = 2.45
        mixed_1 = design_workers.estimate_non_jax_gpu_reserve_gb(
            "openmm", relax_backend="auto", trajectory_relax_backend="legacy", environ={}, platform="linux"
        )
        mixed_2 = design_workers.estimate_non_jax_gpu_reserve_gb(
            "openmm", relax_backend="legacy", trajectory_relax_backend="omm-cuda", environ={}, platform="linux"
        )
        self.assertAlmostEqual(
            mixed_1 - same_omm,
            design_workers.OMM_CUDA_RELAX_VRAM_GB,
            places=6,
        )
        self.assertAlmostEqual(mixed_1, mixed_2, places=6)


if __name__ == "__main__":
    unittest.main()
