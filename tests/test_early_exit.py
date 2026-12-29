from __future__ import annotations

from pathlib import Path
import sys
import glob
import json
import os
import tempfile
import unittest

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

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

if __name__ == "__main__":
    unittest.main()
