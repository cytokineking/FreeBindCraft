"""Regression tests for P0/P1 FreeBindCraft pipeline, OpenMM, SASA, and CSV audit fixes."""
from __future__ import annotations

import ast
import contextlib
import copy
import csv
import gc
import io
import json
import math
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import warnings

import numpy as np
from Bio.PDB import PDBIO, PDBParser

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from functions import biopython_utils
from functions import campaign_state
from functions import generic_utils
from functions import pr_alternative_utils as alt


EXAMPLE_UBQ = ROOT / "example" / "ubiquitin_1ubq.pdb"


def _make_mini_complex_pdb(
    out_path: Path,
    *,
    target_chain: str = "A",
    binder_chain: str = "B",
    target_residues=(1, 2, 3, 4, 5, 6),
    binder_residues=(1, 2, 3, 4, 5),
    binder_shift=(6.5, 0.0, 0.0),
    target_bfactor_offset: float = 0.0,
) -> Path:
    """Build a tiny real-geometry 2-chain complex PDB from ubiquitin_1ubq.pdb."""
    parser = PDBParser(QUIET=True)
    src = parser.get_structure("ubq", str(EXAMPLE_UBQ))
    src_chain = src[0]["A"]

    from Bio.PDB import Chain, Model, Structure

    struct = Structure.Structure("mini")
    model = Model.Model(0)

    t_chain = Chain.Chain(target_chain)
    for new_idx, src_resseq in enumerate(target_residues, start=1):
        res = copy.deepcopy(src_chain[(" ", src_resseq, " ")])
        res.detach_parent()
        res.id = (" ", new_idx, " ")
        for atom in res:
            if target_bfactor_offset:
                atom.set_bfactor(round(target_bfactor_offset + new_idx * 1.5, 2))
        t_chain.add(res)
    model.add(t_chain)

    b_chain = Chain.Chain(binder_chain)
    shift_vec = np.array(binder_shift, dtype=float)
    for new_idx, src_resseq in enumerate(binder_residues, start=1):
        res = copy.deepcopy(src_chain[(" ", src_resseq, " ")])
        res.detach_parent()
        res.id = (" ", new_idx, " ")
        for atom in res:
            atom.set_coord(atom.get_coord() + shift_vec)
            atom.set_bfactor(round(80.0 + new_idx, 2))
        b_chain.add(res)
    model.add(b_chain)

    struct.add(model)
    io_writer = PDBIO()
    io_writer.set_structure(struct)
    io_writer.save(str(out_path))
    return out_path


def _make_two_chain_starting_pdb(out_path: Path, seg1_res=(1, 2, 3), seg2_res=(4, 5, 6)) -> Path:
    """Build a 2-chain starting PDB (chains A and C) to trigger OpenMM de-concatenation."""
    parser = PDBParser(QUIET=True)
    src = parser.get_structure("ubq", str(EXAMPLE_UBQ))
    src_chain = src[0]["A"]

    from Bio.PDB import Chain, Model, Structure

    struct = Structure.Structure("start")
    model = Model.Model(0)
    for cid, res_list in (("A", seg1_res), ("C", seg2_res)):
        ch = Chain.Chain(cid)
        for new_idx, src_resseq in enumerate(res_list, start=1):
            res = copy.deepcopy(src_chain[(" ", src_resseq, " ")])
            res.detach_parent()
            res.id = (" ", new_idx, " ")
            ch.add(res)
        model.add(ch)
    struct.add(model)
    io_writer = PDBIO()
    io_writer.set_structure(struct)
    io_writer.save(str(out_path))
    return out_path


class TestGenericUtilsAveragesAndFilters(unittest.TestCase):
    def test_calculate_averages_handles_none_nan_ipsae_4dp_and_interface_aas_none(self):
        stats = {
            1: {
                "pLDDT": 0.85,
                "ipSAE": 0.75124,
                "ShapeComplementarity": 0.72,
                "PackStat": None,
                "dG": float("nan"),
                "InterfaceAAs": {"A": 2, "L": 4},
            },
            2: {
                "pLDDT": 0.90,
                "ipSAE": 0.76128,
                "ShapeComplementarity": None,
                "PackStat": None,
                "dG": float("inf"),
                "InterfaceAAs": None,
            },
            3: {
                "pLDDT": float("nan"),
                "ipSAE": None,
                "ShapeComplementarity": float("nan"),
                "PackStat": None,
                "dG": -12.0,
                "InterfaceAAs": {"A": 4, "L": 6},
            },
        }
        avg = generic_utils.calculate_averages(stats, handle_aa=True)
        # pLDDT averages only valid finite models (1 and 2): (0.85 + 0.90) / 2 = 0.875 -> 0.88
        self.assertEqual(avg["pLDDT"], 0.88)
        # ipSAE keeps 4 decimal places across valid models (1 and 2): (0.75124 + 0.76128) / 2 = 0.75626 -> 0.7563
        self.assertEqual(avg["ipSAE"], 0.7563)
        # ShapeComplementarity averages only model 1 (not divided by 3 or treating None as 0!)
        self.assertEqual(avg["ShapeComplementarity"], 0.72)
        # PackStat has 0 valid values -> honest None, not 0.0
        self.assertIsNone(avg["PackStat"])
        # dG ignores NaN and inf, averages only model 3
        self.assertEqual(avg["dG"], -12.0)
        # InterfaceAAs averages across 2 valid dict models (models 1 and 3), ignoring model 2's None
        self.assertEqual(avg["InterfaceAAs"], {"A": 3.0, "L": 5.0})

    def test_calculate_averages_all_none_or_nan_interface_aas_returns_none(self):
        stats = {
            1: {"pLDDT": float("nan"), "InterfaceAAs": None},
            2: {"pLDDT": None, "InterfaceAAs": None},
        }
        avg = generic_utils.calculate_averages(stats, handle_aa=True)
        self.assertIsNone(avg["pLDDT"])
        self.assertIsNone(avg["InterfaceAAs"])

    def test_check_filters_skips_none_and_rejects_nan_and_inf(self):
        labels = [
            "Average_pLDDT",
            "Average_PackStat",
            "Average_ShapeComplementarity",
            "Average_dG",
            "Average_InterfaceAAs",
            "1_pLDDT",
            "3_pLDDT",
        ]
        filters = {
            "Average_pLDDT": {"threshold": 0.80, "higher": True},
            "Average_PackStat": {"threshold": 0.50, "higher": True},
            "Average_ShapeComplementarity": {"threshold": 0.60, "higher": True},
            "Average_dG": {"threshold": 0.0, "higher": False},
            "Average_InterfaceAAs": {
                "K": {"threshold": 3, "higher": False},
                "M": {"threshold": None, "higher": False},
            },
            "1_pLDDT": {"threshold": 0.80, "higher": True},
            "3_pLDDT": {"threshold": 0.80, "higher": True},
        }

        # Honest None values (PackStat, sc-rs failure ShapeComplementarity, unrun model 3) are skipped -> PASS
        data_with_nones = [0.85, None, None, -15.0, {"K": 1, "M": float("nan")}, 0.85, None]
        self.assertIs(generic_utils.check_filters(data_with_nones, labels, filters), True)

        # NaN and inf with active thresholds MUST be rejected (in both scalar and InterfaceAAs)
        data_with_nonfinite = [
            float("nan"),
            None,
            float("-inf"),
            np.float64("nan"),
            {"K": float("nan"), "M": float("nan")},
            float("inf"),
            None,
        ]
        unmet = generic_utils.check_filters(data_with_nonfinite, labels, filters)
        self.assertIsInstance(unmet, list)
        self.assertIn("Average_pLDDT", unmet)
        self.assertIn("Average_ShapeComplementarity", unmet)
        self.assertIn("Average_dG", unmet)
        self.assertIn("Average_InterfaceAAs_K", unmet)
        self.assertNotIn("Average_InterfaceAAs_M", unmet)  # threshold is None
        self.assertIn("1_pLDDT", unmet)
        self.assertNotIn("Average_PackStat", unmet)
        self.assertNotIn("3_pLDDT", unmet)


class TestOpenMMAndAlternativeScoring(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tmp_path = Path(self.tmp.name)

    def test_openmm_cpu_relax_updates_live_context_parameters_across_stages(self):
        """Real CPU OpenMM run verifies context.getParameter('k_rep_lj' / 'k_restraint') updates at every stage."""
        import openmm
        from openmm import app, unit

        complex_pdb = _make_mini_complex_pdb(self.tmp_path / "mini_complex.pdb")
        relaxed_pdb = self.tmp_path / "mini_relaxed.pdb"

        perf = {}
        restraint_k = 3.0
        restraint_factors = (1.0, 0.4, 0.0)
        lj_base = 10.0
        lj_factors = (0.0, 1.5, 3.0)

        platform = alt.openmm_relax(
            str(complex_pdb),
            str(relaxed_pdb),
            use_gpu_relax=False,
            override_platform_order=["CPU"],
            openmm_max_iterations=10,
            restraint_k_kcal_mol_A2=restraint_k,
            restraint_ramp_factors=restraint_factors,
            md_steps_per_shake=0,
            lj_rep_base_k_kj_mol=lj_base,
            lj_rep_ramp_factors=lj_factors,
            perf_report=perf,
            use_faspr_repack=False,
            post_faspr_minimize=False,
        )
        self.assertEqual(platform, "CPU")
        self.assertTrue(relaxed_pdb.is_file() and relaxed_pdb.stat().st_size > 0)

        # Pre-minimization stage context parameters
        self.assertAlmostEqual(perf["initial_min_context_k_rep_lj"], 0.0, places=5)
        self.assertAlmostEqual(
            perf["initial_min_context_k_restraint"],
            alt._k_kj_per_nm2(restraint_k),
            places=3,
        )

        # Every ramp stage must have live OpenMM Context parameters matching the ramp schedule
        self.assertEqual(len(perf["stages"]), 3)
        for stage, rf, ljf in zip(perf["stages"], restraint_factors, lj_factors):
            self.assertAlmostEqual(stage["context_k_rep_lj"], lj_base * ljf, places=5)
            self.assertAlmostEqual(
                stage["context_k_restraint"],
                alt._k_kj_per_nm2(restraint_k * rf),
                places=3,
            )

        # P0 Hamiltonian check: stage 1 (k_rep_lj=0) has lower potential energy than stage 3 (k_rep_lj=30),
        # yet openmm_relax MUST keep the final full-weight stage 3 coordinates (not revert to stage 1!).
        self.assertLess(perf["stages"][0]["final_energy_kj"], perf["stages"][2]["final_energy_kj"])
        self.assertEqual(perf["selected_stage_index"], 3)
        self.assertAlmostEqual(perf["final_stage_energy_kj"], perf["stages"][2]["final_energy_kj"], places=3)

        stage1_only_pdb = self.tmp_path / "mini_relaxed_stage1_only.pdb"
        alt.openmm_relax(
            str(complex_pdb),
            str(stage1_only_pdb),
            use_gpu_relax=False,
            override_platform_order=["CPU"],
            openmm_max_iterations=10,
            restraint_k_kcal_mol_A2=restraint_k,
            restraint_ramp_factors=(1.0,),
            md_steps_per_shake=0,
            lj_rep_base_k_kj_mol=lj_base,
            lj_rep_ramp_factors=(0.0,),
            use_faspr_repack=False,
            post_faspr_minimize=False,
        )
        p_out = PDBParser(QUIET=True).get_structure("final", str(relaxed_pdb))
        p_s1 = PDBParser(QUIET=True).get_structure("s1", str(stage1_only_pdb))
        coords_final = np.array([a.get_coord() for a in p_out.get_atoms() if a.element != "H"])
        coords_s1 = np.array([a.get_coord() for a in p_s1.get_atoms() if a.element != "H"])
        self.assertEqual(coords_final.shape, coords_s1.shape)
        max_diff = float(np.max(np.linalg.norm(coords_final - coords_s1, axis=1)))
        self.assertGreater(max_diff, 1e-2, msg="Output PDB reverted to Stage 1 coordinates instead of Stage 3!")

        # Also directly confirm in a live CPU Context that setParameter changes potential energy
        fixer = alt.PDBFixer(filename=str(complex_pdb))
        fixer.findMissingResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.0)
        ff = alt._get_openmm_forcefield()
        system = ff.createSystem(
            fixer.topology,
            nonbondedMethod=app.CutoffNonPeriodic,
            nonbondedCutoff=1.0 * unit.nanometer,
            constraints=app.HBonds,
        )
        nb_idx = next(
            i for i in range(system.getNumForces())
            if isinstance(system.getForce(i), openmm.NonbondedForce)
        )
        nb_force = system.getForce(nb_idx)
        sigmas = [
            nb_force.getParticleParameters(p)[1].value_in_unit(unit.nanometer)
            for p in range(nb_force.getNumParticles())
        ]
        alt._create_lj_repulsive_force(system, 10.0, (0.0, 1.5, 3.0), sigmas, nb_idx)
        alt._create_backbone_restraint_force(system, fixer, 3.0)
        integrator = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
        sim = app.Simulation(fixer.topology, system, integrator, openmm.Platform.getPlatformByName("CPU"))
        # Perturb positions slightly so harmonic restraint energy is nonzero
        perturbed = [pos + openmm.Vec3(0.1, 0.0, 0.0) * unit.nanometer for pos in fixer.positions]
        sim.context.setPositions(perturbed)

        sim.context.setParameter("k_restraint", float(alt._k_kj_per_nm2(3.0)))
        self.assertAlmostEqual(sim.context.getParameter("k_restraint"), alt._k_kj_per_nm2(3.0), places=3)
        e_restrained = sim.context.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

        sim.context.setParameter("k_restraint", 0.0)
        self.assertAlmostEqual(sim.context.getParameter("k_restraint"), 0.0, places=5)
        e_unrestrained = sim.context.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

        self.assertGreater(e_restrained, 1.0)
        self.assertAlmostEqual(e_unrestrained, 0.0, places=5)

    def test_openmm_multichain_reconcatenation_restores_target_bfactors(self):
        """Re-concatenating multi-chain targets before B-factor restoration preserves chain A B-factors."""
        starting_pdb = _make_two_chain_starting_pdb(self.tmp_path / "start_two_chain.pdb")
        complex_pdb = _make_mini_complex_pdb(
            self.tmp_path / "concat_complex.pdb",
            target_residues=(1, 2, 3, 4, 5, 6),
            binder_residues=(1, 2, 3),
            target_bfactor_offset=50.0,
        )
        relaxed_pdb = self.tmp_path / "concat_relaxed.pdb"

        with patch.dict(
            os.environ,
            {
                "BINDCRAFT_STARTING_PDB": str(starting_pdb),
                "BINDCRAFT_TARGET_CHAINS": "A,C",
                "BINDCRAFT_DEBUG_PDBS": "0",
            },
        ):
            platform = alt.openmm_relax(
                str(complex_pdb),
                str(relaxed_pdb),
                use_gpu_relax=False,
                override_platform_order=["CPU"],
                openmm_max_iterations=5,
                md_steps_per_shake=0,
                use_faspr_repack=False,
                post_faspr_minimize=False,
            )
        self.assertEqual(platform, "CPU")

        parser = PDBParser(QUIET=True)
        struct = parser.get_structure("out", str(relaxed_pdb))
        model = struct[0]
        self.assertIn("A", model)
        self.assertIn("B", model)
        # All 6 residues of re-concatenated chain A must retain their original B-factors (51.5, 53.0, ..., 59.0)
        chain_a_residues = list(model["A"].get_residues())
        self.assertEqual(len(chain_a_residues), 6)
        for idx, res in enumerate(chain_a_residues, start=1):
            expected_bf = round(50.0 + idx * 1.5, 2)
            self.assertAlmostEqual(res["CA"].get_bfactor(), expected_bf, places=1)

    def test_pr_alternative_score_interface_honest_none_placeholders_and_legacy_openmm_defaults(self):
        complex_pdb = _make_mini_complex_pdb(self.tmp_path / "score_complex.pdb")

        # Point SC_RS_BIN to a script that fails (exits 1) so we also confirm sc-rs failure -> None
        fake_sc = self.tmp_path / "fake_sc_fail.sh"
        fake_sc.write_text("#!/bin/sh\necho 'boom' >&2\nexit 1\n", encoding="utf-8")
        fake_sc.chmod(fake_sc.stat().st_mode | stat.S_IXUSR)

        with patch.dict(os.environ, {"SC_RS_BIN": str(fake_sc)}):
            scores, iface_aa, iface_str = alt.pr_alternative_score_interface(
                str(complex_pdb), binder_chain="B", target_chain="A", sasa_engine="biopython"
            )

        # P0-3: PackStat and buried unsats MUST be None (never 0.65 / 1 / 0.0)
        self.assertIsNone(scores["interface_packstat"])
        self.assertIsNone(scores["interface_delta_unsat_hbonds"])
        self.assertIsNone(scores["interface_delta_unsat_hbonds_percentage"])
        # P1: sc-rs failure returns None (never 0.70)
        self.assertIsNone(scores["interface_sc"])
        # Preserved legacy OpenMM defaults (overridden by tmol_utils when backend=tmol)
        self.assertEqual(scores["binder_score"], -1.0)
        self.assertEqual(scores["interface_dG"], -10.0)
        self.assertEqual(scores["interface_dG_SASA_ratio"], 0.0)
        self.assertEqual(scores["interface_interface_hbonds"], 5)
        self.assertEqual(scores["interface_hbond_percentage"], 60.0)
        self.assertIsInstance(scores["surface_hydrophobicity"], float)
        self.assertGreater(scores["surface_hydrophobicity"], 0.0)
        self.assertIsInstance(scores["interface_dSASA"], float)
        self.assertIsInstance(iface_aa, dict)
        self.assertIsInstance(iface_str, str)

    def test_sc_rs_failure_modes_return_none_never_070(self):
        complex_pdb = _make_mini_complex_pdb(self.tmp_path / "sc_modes.pdb")

        # 1. Missing binary
        with patch.object(alt.shutil, "which", return_value=None), \
             patch.object(alt.os.path, "isfile", return_value=False), \
             patch.dict(os.environ, {"SC_RS_BIN": "", "SC_BIN": ""}):
            self.assertIsNone(alt._calculate_shape_complementarity(str(complex_pdb)))

        # 2. Timeout
        fake_sc = self.tmp_path / "fake_sc.sh"
        fake_sc.write_text("#!/bin/sh\necho '{\"sc\": 0.5}'\n", encoding="utf-8")
        fake_sc.chmod(fake_sc.stat().st_mode | stat.S_IXUSR)
        with patch.dict(os.environ, {"SC_RS_BIN": str(fake_sc)}), \
             patch.object(alt.subprocess, "run", side_effect=subprocess.TimeoutExpired(cmd=["sc"], timeout=1)):
            self.assertIsNone(alt._calculate_shape_complementarity(str(complex_pdb)))

        # 3. Invalid JSON / NaN
        bad_proc = SimpleNamespace(stdout='{"sc": "not-a-number"}')
        with patch.dict(os.environ, {"SC_RS_BIN": str(fake_sc)}), \
             patch.object(alt.subprocess, "run", return_value=bad_proc):
            self.assertIsNone(alt._calculate_shape_complementarity(str(complex_pdb)))

        nan_proc = SimpleNamespace(stdout='{"sc": NaN}')
        with patch.dict(os.environ, {"SC_RS_BIN": str(fake_sc)}), \
             patch.object(alt.subprocess, "run", return_value=nan_proc):
            self.assertIsNone(alt._calculate_shape_complementarity(str(complex_pdb)))

        # 4. Valid score still parses cleanly
        ok_proc = SimpleNamespace(stdout='{"sc": 0.642}')
        with patch.dict(os.environ, {"SC_RS_BIN": str(fake_sc)}), \
             patch.object(alt.subprocess, "run", return_value=ok_proc):
            self.assertAlmostEqual(alt._calculate_shape_complementarity(str(complex_pdb)), 0.642)

    def test_freesasa_failure_falls_back_cleanly_to_biopython_and_double_failure_returns_none(self):
        complex_pdb = _make_mini_complex_pdb(self.tmp_path / "sasa_complex.pdb")
        expected_bp = alt._compute_sasa_metrics(str(complex_pdb), binder_chain="B", target_chain="A")
        self.assertGreater(expected_bp[0], 0.0)  # surface hydrophobicity > 0
        self.assertGreater(expected_bp[1], 0.0)  # binder complex SASA > 0

        # Case 1: FreeSASA selectArea fails on hydrophobic selection -> must fall back to Biopython (NOT return 0.0!)
        if alt._HAS_FREESASA:
            real_select = alt.freesasa.selectArea

            def _fail_hydro(defs, *args, **kwargs):
                if any("hydro" in d for d in defs):
                    raise RuntimeError("simulated hydro selection error")
                return real_select(defs, *args, **kwargs)

            with patch.object(alt.freesasa, "selectArea", side_effect=_fail_hydro):
                res = alt._compute_sasa_metrics_with_freesasa(str(complex_pdb), binder_chain="B", target_chain="A")
            self.assertAlmostEqual(res[0], expected_bp[0], places=6)
            self.assertAlmostEqual(res[1], expected_bp[1], places=6)

            # Case 2: FreeSASA complex chain selection returns 0.0 while monomer > 0 -> must fall back to Biopython!
            def _zero_complex(defs, *args, **kwargs):
                if any("binder" in d for d in defs):
                    return {"binder": 0.0, "target": 0.0}
                return real_select(defs, *args, **kwargs)

            with patch.object(alt.freesasa, "selectArea", side_effect=_zero_complex):
                res2 = alt._compute_sasa_metrics_with_freesasa(str(complex_pdb), binder_chain="B", target_chain="A")
            self.assertAlmostEqual(res2[1], expected_bp[1], places=6)

        # Case 3: Both FreeSASA and Biopython fail -> honest None tuple and None SASA scores (never 0.30/0.0!)
        with patch.object(alt, "_HAS_FREESASA", False), \
             patch.object(alt, "ShrakeRupley", side_effect=RuntimeError("SASA broken")):
            sasa_tuple = alt._compute_sasa_metrics(str(complex_pdb), binder_chain="B", target_chain="A")
            self.assertEqual(sasa_tuple, (None, None, None, None, None))
            scores, _, _ = alt.pr_alternative_score_interface(
                str(complex_pdb), binder_chain="B", target_chain="A", sasa_engine="biopython"
            )
            self.assertIsNone(scores["surface_hydrophobicity"])
            self.assertIsNone(scores["interface_dSASA"])
            self.assertIsNone(scores["interface_fraction"])


class TestBiopythonUtilsGuardsAndInterface(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tmp_path = Path(self.tmp.name)

    def test_hotspot_residues_supports_custom_and_multichain_targets(self):
        # Target chain is 'C' (no chain 'A' present!)
        pdb_c = _make_mini_complex_pdb(
            self.tmp_path / "target_c.pdb",
            target_chain="C",
            binder_chain="B",
            binder_shift=(5.0, 0.0, 0.0),
        )
        res_explicit = biopython_utils.hotspot_residues(str(pdb_c), binder_chain="B", atom_distance_cutoff=6.0, target_chain="C")
        self.assertTrue(len(res_explicit) > 0)
        # Default target_chain='A' falls back to all non-binder chains when 'A' is absent
        res_fallback = biopython_utils.hotspot_residues(str(pdb_c), binder_chain="B", atom_distance_cutoff=6.0)
        self.assertEqual(res_explicit, res_fallback)
        # target_chain=None checks all non-binder chains
        res_none = biopython_utils.hotspot_residues(str(pdb_c), binder_chain="B", atom_distance_cutoff=6.0, target_chain=None)
        self.assertEqual(res_explicit, res_none)

    def test_calc_ss_percentage_respects_explicit_interface_residues(self):
        pdb = _make_mini_complex_pdb(self.tmp_path / "ss_test.pdb")
        # Fake DSSP assigning res 1,2 as helix ('H'), res 3,4 as sheet ('E'), res 5 as loop ('-')
        fake_dssp = {
            ("B", 1): (1, "M", "H", 0.0),
            ("B", 2): (2, "Q", "H", 0.0),
            ("B", 3): (3, "I", "E", 0.0),
            ("B", 4): (4, "F", "E", 0.0),
            ("B", 5): (5, "V", "-", 0.0),
        }
        with patch.object(biopython_utils, "safe_dssp_calculation", return_value=fake_dssp), \
             patch.object(biopython_utils, "hotspot_residues", side_effect=AssertionError("should not recompute")):
            # Pass relaxed-PDB interface string "B1,B2,B3" -> 2/3 helix (66.67%), 1/3 sheet (33.33%), 0% loop
            h, e, l, ih, ie, il, i_plddt, ss_plddt = biopython_utils.calc_ss_percentage(
                str(pdb), {"dssp_path": "dssp"}, chain_id="B", interface_residues="B1,B2,B3"
            )
        self.assertEqual((h, e, l), (40.0, 40.0, 20.0))
        self.assertEqual((ih, ie, il), (66.67, 33.33, 0.0))
        self.assertGreater(i_plddt, 0.0)
        self.assertGreater(ss_plddt, 0.0)

        # Empty explicit interface_residues="" -> 0 interface residues (not fallback to hotspot_residues)
        with patch.object(biopython_utils, "safe_dssp_calculation", return_value=fake_dssp), \
             patch.object(biopython_utils, "hotspot_residues", side_effect=AssertionError("should not recompute")):
            _, _, _, ih0, ie0, il0, i_plddt0, _ = biopython_utils.calc_ss_percentage(
                str(pdb), {"dssp_path": "dssp"}, chain_id="B", interface_residues=""
            )
        self.assertEqual((ih0, ie0, il0, i_plddt0), (0, 0, 0, 0))

    def test_multichain_target_ac_vs_binder_b_consistent_across_hotspot_biopython_and_freesasa(self):
        """Multi-chain target A+C vs binder B: hotspot_residues, Biopython SASA, and FreeSASA all include both A and C."""
        from Bio.PDB import Chain, Model, Structure

        src = PDBParser(QUIET=True).get_structure("ubq", str(EXAMPLE_UBQ))[0]["A"]
        multi_pdb = self.tmp_path / "target_ac_binder_b.pdb"
        struct = Structure.Structure("ac_b")
        model = Model.Model(0)

        # Chain A sits near binder residues 1-2; Chain C sits near binder residues 4-5 (far from A)
        chain_a = Chain.Chain("A")
        for idx, rs in enumerate((1, 2), start=1):
            r = copy.deepcopy(src[(" ", rs, " ")])
            r.detach_parent()
            r.id = (" ", idx, " ")
            chain_a.add(r)
        model.add(chain_a)

        chain_c = Chain.Chain("C")
        for idx, rs in enumerate((5, 6), start=1):
            r = copy.deepcopy(src[(" ", rs, " ")])
            r.detach_parent()
            r.id = (" ", idx, " ")
            chain_c.add(r)
        model.add(chain_c)

        chain_b = Chain.Chain("B")
        shift = np.array([5.5, 0.0, 0.0], dtype=float)
        for idx, rs in enumerate((1, 2, 3, 4, 5, 6), start=1):
            r = copy.deepcopy(src[(" ", rs, " ")])
            r.detach_parent()
            r.id = (" ", idx, " ")
            for a in r:
                a.set_coord(a.get_coord() + shift)
            chain_b.add(r)
        model.add(chain_b)

        struct.add(model)
        io_w = PDBIO()
        io_w.set_structure(struct)
        io_w.save(str(multi_pdb))

        self.assertEqual(biopython_utils.resolve_target_chains(["A", "C", "B"], "B", None), ["A", "C"])
        self.assertEqual(biopython_utils.resolve_target_chains(["A", "C", "B"], "B", "A,C"), ["A", "C"])
        self.assertEqual(biopython_utils.resolve_target_chains(["A", "C", "B"], "B", ["C", "A"]), ["C", "A"])

        # hotspot_residues default (target_chain=None) must match explicit "A,C" and include contacts from BOTH A and C
        hs_default = biopython_utils.hotspot_residues(str(multi_pdb), binder_chain="B", atom_distance_cutoff=6.5)
        hs_ac = biopython_utils.hotspot_residues(str(multi_pdb), binder_chain="B", atom_distance_cutoff=6.5, target_chain="A,C")
        hs_a_only = biopython_utils.hotspot_residues(str(multi_pdb), binder_chain="B", atom_distance_cutoff=6.5, target_chain="A")
        hs_c_only = biopython_utils.hotspot_residues(str(multi_pdb), binder_chain="B", atom_distance_cutoff=6.5, target_chain="C")
        self.assertEqual(hs_default, hs_ac)
        self.assertTrue(len(hs_a_only) > 0 and len(hs_c_only) > 0)
        self.assertEqual(set(hs_default.keys()), set(hs_a_only.keys()) | set(hs_c_only.keys()))
        self.assertGreater(len(hs_default), len(hs_a_only))

        # Biopython SASA default (None) matches explicit "A,C" and includes BOTH A and C (strictly larger than A alone)
        bp_default = alt._compute_sasa_metrics(str(multi_pdb), binder_chain="B")
        bp_ac = alt._compute_sasa_metrics(str(multi_pdb), binder_chain="B", target_chain="A,C")
        bp_a = alt._compute_sasa_metrics(str(multi_pdb), binder_chain="B", target_chain="A")
        for x, y in zip(bp_default, bp_ac):
            self.assertAlmostEqual(x, y, places=6)
        self.assertGreater(bp_default[3], bp_a[3] + 100.0)  # target_sasa_in_complex includes C
        self.assertGreater(bp_default[4], bp_a[4] + 100.0)  # target_sasa_monomer includes C

        # FreeSASA default (None) matches explicit "A,C" and includes BOTH A and C (strictly larger than A alone)
        if alt._HAS_FREESASA:
            fs_default = alt._compute_sasa_metrics_with_freesasa(str(multi_pdb), binder_chain="B")
            fs_ac = alt._compute_sasa_metrics_with_freesasa(str(multi_pdb), binder_chain="B", target_chain="A,C")
            fs_a = alt._compute_sasa_metrics_with_freesasa(str(multi_pdb), binder_chain="B", target_chain="A")
            for x, y in zip(fs_default, fs_ac):
                self.assertAlmostEqual(x, y, places=6)
            self.assertGreater(fs_default[3], fs_a[3] + 100.0)
            self.assertGreater(fs_default[4], fs_a[4] + 100.0)

    def test_merge_chains_into_single_propagates_errors_and_verifies_output(self):
        # Missing input file must propagate OSError instead of being silently swallowed
        with self.assertRaises(FileNotFoundError):
            biopython_utils.merge_chains_into_single(
                str(self.tmp_path / "does_not_exist.pdb"), ["C", "D"], dest_chain_id="A"
            )

        # Valid merge succeeds and verifies chains & residue count
        src_pdb = _make_two_chain_starting_pdb(self.tmp_path / "two_chain.pdb")
        merged_pdb = self.tmp_path / "merged.pdb"
        biopython_utils.merge_chains_into_single(str(src_pdb), ["A", "C"], dest_chain_id="A", output_path=str(merged_pdb))
        chains, res_count = biopython_utils._pdb_chain_and_residue_summary(str(merged_pdb))
        self.assertEqual(chains, {"A"})
        self.assertGreater(res_count, 0)

        # Shared prepare_deconcatenated_pdb splits multi-segment chain A, validates counts, and skips single-segment
        concat_pdb = _make_mini_complex_pdb(
            self.tmp_path / "concat_for_split.pdb", target_residues=(1, 2, 3, 4, 5, 6), binder_residues=(1, 2, 3)
        )
        self.assertEqual(
            biopython_utils.prepare_deconcatenated_pdb(str(concat_pdb), starting_pdb=str(src_pdb), target_chains="A"),
            (None, None, None),
        )
        tmp_split, split_ids, seg_lens = biopython_utils.prepare_deconcatenated_pdb(
            str(concat_pdb), starting_pdb=str(src_pdb), target_chains="A,C"
        )
        try:
            self.assertTrue(tmp_split and os.path.isfile(tmp_split))
            self.assertEqual(split_ids, ["C", "D"])
            self.assertEqual(seg_lens, [3, 3])
            self.assertEqual(biopython_utils._count_chain_residues(tmp_split, ["C", "D", "B"]), {"C": 3, "D": 3, "B": 3})
        finally:
            if tmp_split and os.path.exists(tmp_split):
                os.remove(tmp_split)

    def test_validate_design_sequence_parse_interface_and_unaligned_rmsd_guards(self):
        # num_clashes=None, Python NaN, and numpy float32 NaN must not raise TypeError or report clashes
        self.assertEqual(biopython_utils.validate_design_sequence("WWWWWWWW", None, {"omit_AAs": None}), "")
        self.assertEqual(biopython_utils.validate_design_sequence("WWWWWWWW", float("nan"), {"omit_AAs": None}), "")
        self.assertEqual(biopython_utils.validate_design_sequence("WWWWWWWW", np.float32("nan"), {"omit_AAs": None}), "")

        # _parse_interface_residue_numbers must ONLY strip matching chain_id, not arbitrary chain letters
        self.assertEqual(biopython_utils._parse_interface_residue_numbers("A5,B1,B3,C9,7", chain_id="B"), {1, 3, 7})

        # biopython_unaligned_rmsd with zero CA atoms must return None instead of ZeroDivisionError
        no_ca_pdb = self.tmp_path / "no_ca.pdb"
        no_ca_pdb.write_text(
            "ATOM      1  N   ALA A   1       1.000   1.000   1.000  1.00 10.00           N  \nEND\n",
            encoding="utf-8",
        )
        self.assertIsNone(biopython_utils.biopython_unaligned_rmsd(str(no_ca_pdb), str(no_ca_pdb), "A", "A"))


class TestBindcraftDriverWinningModelAndResume(unittest.TestCase):
    _DRIVER_CODE = None
    _BASE_SCORES = {
        "binder_score": -1.0, "surface_hydrophobicity": 0.25, "interface_sc": 0.65,
        "interface_packstat": None, "interface_dG": -10.0, "interface_dSASA": 1200.0,
        "interface_dG_SASA_ratio": -0.83, "interface_fraction": 20.0,
        "interface_hydrophobicity": 50.0, "interface_nres": 10,
        "interface_interface_hbonds": 5, "interface_hbond_percentage": 50.0,
        "interface_delta_unsat_hbonds": None, "interface_delta_unsat_hbonds_percentage": None,
    }

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tmp_path = Path(self.tmp.name)

    @classmethod
    def _driver_code(cls):
        if cls._DRIVER_CODE is None:
            source = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
            start = next(
                i for i, n in enumerate(source.body)
                if isinstance(n, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == "script_start_time" for t in n.targets)
            )
            end = next(
                i for i, n in enumerate(source.body)
                if isinstance(n, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == "elapsed_time" for t in n.targets)
            )
            cls._DRIVER_CODE = compile(
                ast.fix_missing_locations(ast.Module(body=source.body[start:end], type_ignores=[])),
                str(ROOT / "bindcraft.py"),
                "exec",
            )
        return cls._DRIVER_CODE

    def _run_driver(
        self,
        sub_dir,
        *,
        seed=1,
        prediction_models=(0, 1),
        predict_complex=None,
        predict_alone=None,
        score_interface=None,
        traj_log=None,
        os_mod=os,
        pre_seed=None,
    ):
        """Run bindcraft.py's driver loop in a single reusable CPU-only mock environment."""
        out_dir = Path(sub_dir)
        paths = campaign_state.generate_directories(out_dir)
        if pre_seed is not None:
            pre_seed(paths)
        traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
        rec = {"traj": [], "mpnn": [], "final": [], "accepted": [], "rejected": [], "calc_ss_args": []}

        log_vals = dict(
            traj_log
            or {"plddt": 0.85, "ptm": 0.75, "i_ptm": 0.65, "pae": 0.1, "i_pae": 0.2, "ipSAE": 0.5}
        )

        class FakeTraj:
            aux = {"log": {"terminate": "", "ipSAE": log_vals.get("ipSAE")}}
            _tmp = {"best": {"aux": {"log": dict(log_vals)}}}
            def get_seq(self, get_best=True): return ["A" * 65]

        class FakeShutil:
            def copy(self, src, dst):
                name = os.path.basename(src)
                if dst == paths["Accepted"]:
                    rec["accepted"].append(name)
                elif dst == paths["Rejected"]:
                    rec["rejected"].append(name)
                if os.path.exists(src):
                    (Path(dst) / name).write_text(Path(src).read_text())

        class FakeRandom:
            def randint(self, *a, **k): return [seed]
            def choice(self, values): return values[0]

        class FakeModel:
            def prep_inputs(self, **k): pass

        def _default_score(pdb_path, binder_chain="B", **k):
            return dict(self._BASE_SCORES), {"A": 1}, "B1"

        def _default_calc_ss(pdb_path, adv, chain_id="B", **k):
            rec["calc_ss_args"].append((os.path.basename(pdb_path), k.get("interface_residues")))
            return (50.0, 10.0, 40.0, 60.0, 10.0, 30.0, 0.88, 0.90)

        def _insert_data(csv_path, data_row, cols=None):
            if csv_path.endswith("trajectories.csv"):
                rec["traj"].append(dict(zip(traj_labels, data_row)))
            elif csv_path.endswith("mpnn.csv"):
                rec["mpnn"].append(dict(zip(design_labels, data_row)))
            elif csv_path.endswith("final.csv"):
                rec["final"].append(dict(zip(final_labels, data_row)))

        advanced = dict(
            design_algorithm="4stage", enable_mpnn=True, num_seqs=1,
            force_reject_AA=False, omit_AAs="", optimise_beta=False, num_recycles_validation=3,
            af_params_dir="unused", predict_initial_guess=False, predict_bigbang=False,
            rm_template_seq_predict=False, rm_template_sc_predict=False,
            save_mpnn_fasta=False, remove_unrelaxed_complex=False, remove_binder_monomer=False,
            save_design_animations=False, remove_unrelaxed_trajectory=False,
            max_mpnn_sequences=1, start_monitoring=100, enable_rejection_check=False,
        )
        target = dict(
            design_path=str(out_dir), binder_name="UBQ", starting_pdb=str(EXAMPLE_UBQ),
            chains="A", target_hotspot_residues="A44", lengths=[65, 65], number_of_final_designs=1,
        )
        models_list = list(prediction_models)
        env = dict(
            time=__import__("time"), os=os_mod, gc=gc, warnings=warnings,
            np=SimpleNamespace(random=FakeRandom(), arange=lambda a, b: list(range(a, b))),
            shutil=FakeShutil(), copy_dict=copy.deepcopy,
            args=SimpleNamespace(rank_by="i_pTM", max_attempts=1, attempts_per_length=1, accepted_per_length=1),
            cache_enabled=False, TrajectoryDesignRuntime=lambda: None,
            target_settings=target, advanced_settings=advanced, filters={}, design_paths=paths,
            mpnn_csv=str(out_dir / "mpnn.csv"), trajectory_csv=str(out_dir / "trajectories.csv"),
            final_csv=str(out_dir / "final.csv"), failure_csv=str(out_dir / "failures.csv"),
            rejected_mpnn_full_stats_csv=str(out_dir / "rejected.csv"),
            filter_column_names_for_rejected_log=[],
            trajectory_labels=traj_labels, design_labels=design_labels, final_labels=final_labels,
            settings_file="target", filters_file="filters", advanced_file="advanced",
            design_models=[0], prediction_models=models_list,
            multimer_validation=len(models_list) > 2, use_pyrosetta=False,
            check_accepted_designs=lambda *a, **k: len(rec["accepted"]) >= 1,
            check_n_trajectories=lambda *a, **k: False,
            load_helicity=lambda s: 0, binder_hallucination=lambda *a, **k: FakeTraj(),
            pr_relax=lambda *a, **k: None, calculate_clash_score=lambda *a: 0,
            calc_ss_percentage=_default_calc_ss,
            score_interface=score_interface or _default_score,
            validate_design_sequence=lambda *a: "", target_pdb_rmsd=lambda *a: 0.5,
            unaligned_rmsd=lambda *a, **k: 0.4, insert_data=_insert_data,
            mpnn_gen_sequence=lambda *a, **k: {"seq": ["A" * 65], "score": [1.0], "seqid": [0.5]},
            mk_afdesign_model=lambda **k: FakeModel(),
            predict_binder_complex=lambda *a, **k: predict_complex(paths, *a, **k),
            predict_binder_alone=predict_alone or (
                lambda *a, **k: {m + 1: {"pLDDT": 0.85, "pTM": 0.75, "pAE": 0.15} for m in models_list}
            ),
            calculate_averages=generic_utils.calculate_averages,
            check_filters=lambda *a: True, clear_mem=lambda: None, clear_dssp_cache=lambda: None,
        )
        with contextlib.redirect_stdout(io.StringIO()):
            exec(self._driver_code(), env)
        return paths, rec

    def test_winning_model_5_interface_residues_4dp_traj_ipsae_and_stale_pdb_cleanup(self):
        """Verify Model 5 can win, winning InterfaceResidues is recorded, 4dp traj ipSAE is kept, and stale PDBs are cleaned."""
        stale_state = {}

        def pre_seed(paths):
            (Path(paths["MPNN"]) / "UBQ_l65_s1_mpnn1_model1.pdb").write_text("STALE_COMPLEX\n", encoding="utf-8")
            (Path(paths["MPNN/Binder"]) / "UBQ_l65_s1_mpnn1_model1.pdb").write_text("STALE_BINDER\n", encoding="utf-8")

        def predict_complex(paths, model, seq, mpnn_name, *a, **k):
            stale_state["complex"] = (Path(paths["MPNN"]) / f"{mpnn_name}_model1.pdb").exists()
            stale_state["binder"] = (Path(paths["MPNN/Binder"]) / f"{mpnn_name}_model1.pdb").exists()
            plddts = {1: 0.82, 2: 0.85, 3: 0.81, 4: 0.88, 5: 0.95}
            stats = {}
            for m, plddt in plddts.items():
                (Path(paths["MPNN"]) / f"{mpnn_name}_model{m}.pdb").write_text(f"MPNN_MODEL_{m}\n")
                (Path(paths["MPNN/Relaxed"]) / f"{mpnn_name}_model{m}.pdb").write_text(f"RELAXED_MODEL_{m}\n")
                stats[m] = {"pLDDT": plddt, "pTM": 0.70, "i_pTM": 0.65, "pAE": 0.20, "i_pAE": 0.25, "ipSAE": 0.60 + m * 0.0111}
            return stats, True, {}

        def score_iface(pdb_path, binder_chain="B", **k):
            name = os.path.basename(pdb_path)
            if "_model" in name:
                idx = int(name.rsplit("_model", 1)[1].split(".")[0])
                return dict(self._BASE_SCORES), {"A": idx}, f"B{idx},B{idx + 10}"
            return dict(self._BASE_SCORES), {"A": 1}, "B1,B2"

        _, rec = self._run_driver(
            self.tmp_path / "m5",
            seed=1,
            prediction_models=(0, 1, 2, 3, 4),
            traj_log={"plddt": 0.884, "ptm": 0.776, "i_ptm": 0.664, "pae": 0.123, "i_pae": 0.234, "ipSAE": 0.75126},
            predict_complex=predict_complex,
            score_interface=score_iface,
            pre_seed=pre_seed,
        )

        self.assertFalse(stale_state["complex"])
        self.assertFalse(stale_state["binder"])
        self.assertEqual(len(rec["traj"]), 1)
        self.assertEqual(rec["traj"][0]["ipSAE"], 0.7513)
        self.assertEqual(rec["traj"][0]["pLDDT"], 0.88)
        self.assertEqual(rec["accepted"], ["UBQ_l65_s1_mpnn1_model5.pdb"])
        self.assertEqual(len(rec["mpnn"]), 1)
        self.assertEqual(rec["mpnn"][0]["InterfaceResidues"], "B5,B15")
        self.assertEqual(len(rec["final"]), 1)
        self.assertEqual(rec["final"][0]["Rank"], "")
        self.assertEqual(rec["final"][0]["Design"], "UBQ_l65_s1_mpnn1")
        self.assertEqual(rec["final"][0]["InterfaceResidues"], "B5,B15")
        self.assertEqual(rec["calc_ss_args"][0], ("UBQ_l65_s1.pdb", "B1,B2"))
        self.assertIn(("UBQ_l65_s1_mpnn1_model5.pdb", "B5,B15"), rec["calc_ss_args"])

    def test_winning_model_1_beats_model_2_and_writes_model_1_interface_residues(self):
        """Even when Model 2 runs last, if Model 1 has higher pLDDT, InterfaceResidues MUST be Model 1's."""
        def predict_complex(paths, model, seq, mpnn_name, *a, **k):
            for m in (1, 2):
                (Path(paths["MPNN"]) / f"{mpnn_name}_model{m}.pdb").write_text(f"M{m}\n")
                (Path(paths["MPNN/Relaxed"]) / f"{mpnn_name}_model{m}.pdb").write_text(f"R{m}\n")
            return {
                1: {"pLDDT": 0.94, "pTM": 0.7, "i_pTM": 0.6, "pAE": 0.2, "i_pAE": 0.2, "ipSAE": 0.7},
                2: {"pLDDT": 0.81, "pTM": 0.7, "i_pTM": 0.6, "pAE": 0.2, "i_pAE": 0.2, "ipSAE": 0.6},
            }, True, {}

        def score_iface(pdb_path, binder_chain="B", **k):
            name = os.path.basename(pdb_path)
            if "_model1" in name:
                return dict(self._BASE_SCORES), {"A": 1}, "B1,B2,B3"
            if "_model2" in name:
                return dict(self._BASE_SCORES), {"A": 2}, "B9,B10"
            return dict(self._BASE_SCORES), {"A": 1}, "B1"

        _, rec = self._run_driver(
            self.tmp_path / "m1_wins",
            seed=2,
            prediction_models=(0, 1),
            predict_complex=predict_complex,
            score_interface=score_iface,
        )
        self.assertEqual(rec["accepted"], ["UBQ_l65_s2_mpnn1_model1.pdb"])
        self.assertEqual(rec["mpnn"][0]["InterfaceResidues"], "B1,B2,B3")

    def test_bindcraft_propagates_stale_pdb_permission_error_and_skips_all_nan_plddt(self):
        """Non-FileNotFoundError during stale cleanup must propagate; no finite pLDDT must warn & skip commit."""
        def _deny_remove(path):
            if "UBQ_l65_s3_mpnn1_model1.pdb" in str(path):
                raise PermissionError("read-only stale pdb")
            return os.remove(path)

        fake_os = SimpleNamespace(**{k: getattr(os, k) for k in dir(os) if not k.startswith("__")})
        fake_os.remove = _deny_remove
        with self.assertRaises(PermissionError):
            self._run_driver(
                self.tmp_path / "perm_err",
                seed=3,
                predict_complex=lambda paths, *a, **k: ({}, True, {}),
                os_mod=fake_os,
            )

        with self.assertWarnsRegex(RuntimeWarning, "No model produced a finite pLDDT"):
            _, rec = self._run_driver(
                self.tmp_path / "no_finite_plddt",
                seed=3,
                predict_complex=lambda paths, *a, **k: (
                    {1: {"pLDDT": float("nan")}, 2: {"pLDDT": None}},
                    True,
                    {},
                ),
            )
        self.assertEqual(rec["mpnn"], [])
        self.assertEqual(rec["accepted"], [])
        self.assertEqual(rec["rejected"], [])


class TestColabDesignFailureCountingAndRounding(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tmp_path = Path(self.tmp.name)

    def test_binder_hallucination_single_counts_early_stage_failures(self):
        """Early logits/softmax/one-hot failure must increment failure_csv ONCE (no post-hoc double count)."""
        from functions import colabdesign_utils

        for failing_stage, plddt_seq, expected_col in (
            ("logits", [0.50, 0.50], "Trajectory_logits_pLDDT"),
            ("softmax", [0.80, 0.55, 0.55], "Trajectory_softmax_pLDDT"),
            ("one-hot", [0.80, 0.80, 0.60, 0.60], "Trajectory_one-hot_pLDDT"),
        ):
            with self.subTest(stage=failing_stage):
                sub_dir = self.tmp_path / failing_stage
                paths = campaign_state.generate_directories(sub_dir)
                failure_calls = []

                plddt_iter = iter(plddt_seq)

                class FakeAF:
                    _target_len = 10
                    def __init__(self):
                        self.aux = {"log": {}, "seq": {"logits": None}, "all": {}}
                        self._tmp = {"best": {"aux": {"log": {}, "pae": np.zeros((15, 15))}}}
                    def design_logits(self, *a, **k): pass
                    def design_soft(self, *a, **k): pass
                    def design_hard(self, *a, **k): pass
                    def design_pssm_semigreedy(self, *a, **k): pass
                    def clear_best(self): pass
                    def save_pdb(self, path): Path(path).write_text("ATOM\n")
                    def get_seqs(self): return ["AAAAA"]

                fake_af = FakeAF()
                fake_runtime = SimpleNamespace(prepare=lambda *a, **k: fake_af)
                adv = {
                    "greedy_percentage": 5,
                    "design_algorithm": "4stage",
                    "sample_models": True,
                    "soft_iterations": 50,
                    "temporary_iterations": 10,
                    "hard_iterations": 5,
                    "greedy_iterations": 5,
                    "optimise_beta": False,
                    "save_design_trajectory_plots": False,
                    "save_design_animations": False,
                    "save_trajectory_pickle": False,
                }
                with patch.object(colabdesign_utils, "get_best_plddt", side_effect=lambda *a: next(plddt_iter)), \
                     patch.object(colabdesign_utils, "update_failures", side_effect=lambda fcsv, col: failure_calls.append(col)), \
                     patch.object(colabdesign_utils, "calculate_clash_score", side_effect=AssertionError("should skip post-hoc clash check on early failure")), \
                     contextlib.redirect_stdout(io.StringIO()):
                    af_out = colabdesign_utils.binder_hallucination(
                        "T_l5_s1", "start.pdb", "A", None, 5, 1, 0.0, [0], adv, paths, "fail.csv", runtime=fake_runtime
                    )

                self.assertEqual(failure_calls, [expected_col])
                self.assertEqual(af_out.aux["log"]["terminate"], "LowConfidence")
                self.assertTrue((Path(paths["Trajectory/LowConfidence"]) / "T_l5_s1.pdb").is_file())

    def test_predict_binder_complex_aligns_early_filter_rounding_with_check_filters(self):
        """0.796 rounds to 0.80 and MUST pass early filter >= 0.80; 0.794 rounds to 0.79 and MUST fail; NaN MUST fail."""
        from functions import colabdesign_utils

        filters = {
            "1_pLDDT": {"threshold": 0.80, "higher": True},
            "1_pTM": {"threshold": 0.55, "higher": True},
            "1_i_pTM": {"threshold": 0.50, "higher": True},
            "1_pAE": {"threshold": None, "higher": False},
            "1_i_pAE": {"threshold": 0.35, "higher": False},
        }
        adv = {"num_recycles_validation": 1}

        for case_name, raw_plddt, raw_ipae, expect_pass in (
            ("boundary_pass_plddt_0796", 0.796, 0.354, True),
            ("boundary_fail_plddt_0794", 0.794, 0.30, False),
            ("boundary_fail_ipae_0356", 0.85, 0.356, False),
            ("nan_plddt_fails", float("nan"), 0.20, False),
        ):
            with self.subTest(case=case_name):
                paths = campaign_state.generate_directories(self.tmp_path / case_name)
                raw_metrics = {
                    "plddt": raw_plddt,
                    "ptm": 0.70,
                    "i_ptm": 0.60,
                    "pae": 0.15,
                    "i_pae": raw_ipae,
                }

                class FakePredModel:
                    _target_len = 5
                    _binder_len = 5
                    def __init__(self):
                        self.aux = {"log": dict(raw_metrics), "pae": np.full((10, 10), 2.0)}
                    def predict(self, **kwargs): pass
                    def save_pdb(self, path): Path(path).write_text("ATOM\n")

                with patch.object(colabdesign_utils, "pr_relax_batch", return_value=None), \
                     patch.object(colabdesign_utils, "update_failures", return_value=None):
                    stats, passed, failures = colabdesign_utils.predict_binder_complex(
                        FakePredModel(), "AAAAA", "D1_mpnn1", "t.pdb", "A", 5, "traj.pdb",
                        [0], adv, filters, paths, "fail.csv", use_pyrosetta=False, backend="openmm",
                    )
                self.assertEqual(passed, expect_pass, msg=f"case={case_name} stats={stats} failures={failures}")

        # Respect explicit 'higher' direction in filters (e.g. higher=False on 1_pLDDT rejects 0.90 > 0.80)
        custom_filters = {"1_pLDDT": {"threshold": 0.80, "higher": False}}
        paths_dir = campaign_state.generate_directories(self.tmp_path / "custom_higher")
        class FakePredCustom:
            _target_len = 5
            _binder_len = 5
            aux = {"log": {"plddt": 0.90, "ptm": 0.7, "i_ptm": 0.6, "pae": 0.1, "i_pae": 0.2}, "pae": np.full((10, 10), 2.0)}
            def predict(self, **kwargs): pass
            def save_pdb(self, path): Path(path).write_text("ATOM\n")
        with patch.object(colabdesign_utils, "pr_relax_batch", return_value=None), \
             patch.object(colabdesign_utils, "update_failures", return_value=None):
            _, passed_custom, failures_custom = colabdesign_utils.predict_binder_complex(
                FakePredCustom(), "AAAAA", "D2_mpnn1", "t.pdb", "A", 5, "traj.pdb",
                [0], adv, custom_filters, paths_dir, "fail.csv", use_pyrosetta=False, backend="openmm",
            )
        self.assertFalse(passed_custom)
        self.assertIn("1_pLDDT", failures_custom)


class TestFilterPresetsAndCampaignStateCsv(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.tmp_path = Path(self.tmp.name)

    def test_all_four_filter_presets_have_5_interface_unsat_hbonds_pct_higher_false(self):
        preset_files = (
            "default_filters.json",
            "relaxed_filters.json",
            "peptide_filters.json",
            "peptide_relaxed_filters.json",
        )
        for fname in preset_files:
            data = json.loads((ROOT / "settings_filters" / fname).read_text(encoding="utf-8"))
            self.assertIs(data["5_InterfaceUnsatHbondsPercentage"]["higher"], False, msg=fname)
            # Also confirm all 6 prefixes agree on 'higher' for every scalar metric
            by_base: dict[str, set[bool]] = {}
            for key, val in data.items():
                if isinstance(val, dict) and "higher" in val:
                    for pref in ("Average_", "1_", "2_", "3_", "4_", "5_"):
                        if key.startswith(pref):
                            by_base.setdefault(key[len(pref):], set()).add(val["higher"])
            for base, higher_vals in by_base.items():
                self.assertEqual(len(higher_vals), 1, msg=f"{fname} inconsistent higher for {base}: {higher_vals}")

    def test_csv_migration_reorders_columns_handles_width_mismatch_and_aligns_appends(self):
        csv_path = self.tmp_path / "reorder.csv"
        # Same column names as required, but DIFFERENT ORDER!
        csv_path.write_text("pLDDT,Design,Sequence\n0.88,D1,AAAA\n", encoding="utf-8")
        required = ["Design", "Sequence", "pLDDT"]

        # Must migrate when order differs even though no column name is missing
        self.assertTrue(campaign_state.locked_migrate_csv_columns(csv_path, required))
        # Second call is idempotent
        self.assertFalse(campaign_state.locked_migrate_csv_columns(csv_path, required))

        with csv_path.open("r", encoding="utf-8", newline="") as f:
            rows = list(csv.reader(f))
        self.assertEqual(rows, [["Design", "Sequence", "pLDDT"], ["D1", "AAAA", "0.88"]])

        # Width mismatch in an existing data row triggers migration
        csv_width = self.tmp_path / "width.csv"
        csv_width.write_text("Design,Sequence,pLDDT\nD1,AAAA\n", encoding="utf-8")
        self.assertTrue(campaign_state.locked_migrate_csv_columns(csv_width, required))
        self.assertFalse(campaign_state.locked_migrate_csv_columns(csv_width, required))
        with csv_width.open("r", encoding="utf-8", newline="") as f:
            rows_w = list(csv.reader(f))
        self.assertEqual(rows_w, [["Design", "Sequence", "pLDDT"], ["D1", "AAAA", ""]])

        # Appending with columns aligns by column name even when target header has different order + extra col
        csv_align = self.tmp_path / "align.csv"
        csv_align.write_text("pLDDT,Design,Extra,Sequence\n0.81,D1,keep,AAAA\n", encoding="utf-8")
        campaign_state.locked_append_csv_row(
            csv_align,
            ["D2", "BBBB", 0.92],
            columns=["Design", "Sequence", "pLDDT"],
        )
        with csv_align.open("r", encoding="utf-8", newline="") as f:
            dict_rows = list(csv.DictReader(f))
        self.assertEqual(len(dict_rows), 2)
        self.assertEqual(dict_rows[1], {"pLDDT": "0.92", "Design": "D2", "Extra": "", "Sequence": "BBBB"})

    def test_tail_repair_preserves_valid_complete_last_row_without_trailing_newline(self):
        csv_path = self.tmp_path / "no_trailing_nl.csv"
        # Valid complete last row lacking trailing '\n'
        csv_path.write_bytes(b"Design,Worker,Iter\nD1,0,1")

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            campaign_state.locked_append_csv_row(csv_path, ["D2", 1, 2], columns=["Design", "Worker", "Iter"])

        self.assertEqual(len(caught), 0, msg="Valid complete row lacking trailing newline should NOT warn/drop")
        with csv_path.open("r", encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(
            rows,
            [
                {"Design": "D1", "Worker": "0", "Iter": "1"},
                {"Design": "D2", "Worker": "1", "Iter": "2"},
            ],
        )

    def test_tail_repair_still_trims_genuinely_torn_or_unclosed_quote_rows(self):
        # Torn partial row with too few columns
        torn_short = self.tmp_path / "torn_short.csv"
        torn_short.write_bytes(b"Design,Worker,Iter\nD1,0,1\nTORN_HALF,0")
        with self.assertWarns(RuntimeWarning):
            campaign_state.locked_append_csv_row(torn_short, ["D2", 1, 2])
        with torn_short.open("r", encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual([r["Design"] for r in rows], ["D1", "D2"])

        # Torn row with unclosed quote even though comma count matches
        torn_quote = self.tmp_path / "torn_quote.csv"
        torn_quote.write_bytes(b'Design,Worker,Iter\nD1,0,1\nD_BAD,0,"unterminated')
        with self.assertWarns(RuntimeWarning):
            campaign_state.locked_append_csv_row(torn_quote, ["D2", 1, 2])
        with torn_quote.open("r", encoding="utf-8", newline="") as f:
            rows_q = list(csv.DictReader(f))
        self.assertEqual([r["Design"] for r in rows_q], ["D1", "D2"])

    def test_tail_repair_preserves_valid_row_with_quoted_newline_and_trims_torn_quoted_newline_cleanly(self):
        """P0 Bug 2a: quoted newline in final row without trailing \\n must NOT be split or swallow next append."""
        quoted_valid = self.tmp_path / "quoted_valid.csv"
        quoted_valid.write_bytes(
            b'Design,Notes,pLDDT\n'
            b'D1,"first\nsecond",0.85\n'
            b'D2,"note line A\nnote line B",0.90'
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            campaign_state.locked_append_csv_row(
                quoted_valid, ["D3", "clean", "0.95"], columns=["Design", "Notes", "pLDDT"]
            )
        self.assertEqual(len(caught), 0, msg="Valid quoted-newline final row must NOT trigger truncation warning")
        with quoted_valid.open("r", encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(
            rows,
            [
                {"Design": "D1", "Notes": "first\nsecond", "pLDDT": "0.85"},
                {"Design": "D2", "Notes": "note line A\nnote line B", "pLDDT": "0.90"},
                {"Design": "D3", "Notes": "clean", "pLDDT": "0.95"},
            ],
        )

        # Genuinely torn row cut inside a quoted multi-line field: MUST truncate at start of D2, NOT at inner \n
        quoted_torn = self.tmp_path / "quoted_torn.csv"
        quoted_torn.write_bytes(
            b'Design,Notes,pLDDT\n'
            b'D1,"first\nsecond",0.85\n'
            b'D2,"torn line A\ntorn line B'
        )
        with self.assertWarns(RuntimeWarning):
            campaign_state.locked_append_csv_row(
                quoted_torn, ["D3", "after", "0.91"], columns=["Design", "Notes", "pLDDT"]
            )
        with quoted_torn.open("r", encoding="utf-8", newline="") as f:
            rows_torn = list(csv.DictReader(f))
        self.assertEqual(
            rows_torn,
            [
                {"Design": "D1", "Notes": "first\nsecond", "pLDDT": "0.85"},
                {"Design": "D3", "Notes": "after", "pLDDT": "0.91"},
            ],
        )

    def test_csv_migration_wider_row_under_legacy_header_creates_backup_and_zero_data_loss(self):
        """P0 Bug 2b: wider row under legacy header creates .pre_migration.<ts>.bak and maps values accurately."""
        # Case 1: newer 4-col row (with ipSAE) appended to a 3-col legacy header missing ipSAE
        legacy_csv = self.tmp_path / "legacy_ipsae.csv"
        original_bytes = (
            b"Design,i_pAE,i_pLDDT\n"
            b"D1,0.20,0.90\n"
            b"D2,0.18,0.7512,0.92\n"
        )
        legacy_csv.write_bytes(original_bytes)
        required = ["Design", "i_pAE", "ipSAE", "i_pLDDT"]

        with self.assertWarnsRegex(RuntimeWarning, "pre-migration backup"):
            migrated = campaign_state.locked_migrate_csv_columns(legacy_csv, required)
        self.assertTrue(migrated)
        # Idempotent on second call
        self.assertFalse(campaign_state.locked_migrate_csv_columns(legacy_csv, required))

        backups = list(self.tmp_path.glob("legacy_ipsae.csv.pre_migration.*.bak"))
        self.assertEqual(len(backups), 1)
        self.assertEqual(backups[0].read_bytes(), original_bytes)

        with legacy_csv.open("r", encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(
            rows,
            [
                {"Design": "D1", "i_pAE": "0.20", "ipSAE": "", "i_pLDDT": "0.90"},
                {"Design": "D2", "i_pAE": "0.18", "ipSAE": "0.7512", "i_pLDDT": "0.92"},
            ],
        )

        # Case 2: unmatched wider overflow row preserves extra fields in _extra_col_* + backup
        overflow_csv = self.tmp_path / "overflow.csv"
        overflow_bytes = b"Design,pLDDT\nD1,0.85,extra_a,extra_b\n"
        overflow_csv.write_bytes(overflow_bytes)
        with self.assertWarnsRegex(RuntimeWarning, "pre-migration backup"):
            self.assertTrue(campaign_state.locked_migrate_csv_columns(overflow_csv, ["Design", "pLDDT"]))
        self.assertFalse(campaign_state.locked_migrate_csv_columns(overflow_csv, ["Design", "pLDDT"]))
        with overflow_csv.open("r", encoding="utf-8", newline="") as f:
            ov_rows = list(csv.DictReader(f))
        self.assertEqual(
            ov_rows,
            [{"Design": "D1", "pLDDT": "0.85", "_extra_col_1": "extra_a", "_extra_col_2": "extra_b"}],
        )

    def test_locked_append_csv_row_brand_new_file_writes_header_for_both_list_and_dict(self):
        """P2 cleanup: brand-new file with columns provided gets header + row for both list and dict."""
        list_csv = self.tmp_path / "new_list.csv"
        dict_csv = self.tmp_path / "new_dict.csv"
        cols = ["Design", "pLDDT"]
        campaign_state.locked_append_csv_row(list_csv, ["D1", 0.91], columns=cols)
        campaign_state.locked_append_csv_row(dict_csv, {"Design": "D1", "pLDDT": 0.91}, columns=cols)
        self.assertEqual(list_csv.read_text(encoding="utf-8"), dict_csv.read_text(encoding="utf-8"))
        with list_csv.open("r", encoding="utf-8", newline="") as f:
            self.assertEqual(list(csv.DictReader(f)), [{"Design": "D1", "pLDDT": "0.91"}])


if __name__ == "__main__":
    unittest.main()
