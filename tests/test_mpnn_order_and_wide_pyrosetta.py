from __future__ import annotations

import ast
import copy
import csv
import gc
import multiprocessing
import os
import sys
import tempfile
import time
import unittest
import warnings
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import textwrap

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from functions import campaign_state, contracts, pyrosetta_async, tmol_utils
from functions import pyrosetta_async, tmol_utils

ROOT = Path(__file__).resolve().parents[1]

EXAMPLE_UBQ = ROOT / "example" / "UBQ.pdb"

def _write_csv_header(csv_path, columns):
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        csv.writer(fh).writerow(columns)

def _mp_race_publish_worker(
    design_dir,
    mpnn_csv,
    design_labels,
    src_pdb,
    design_name,
    seq,
    target_designs,
    barrier,
    out_queue,
):
    """Subprocess worker for strict multi-driver final-slot race test."""
    paths = {
        "Accepted": os.path.join(design_dir, "Accepted"),
    }
    state = campaign_state.CampaignState(design_dir)
    # Wait until both OS processes are simultaneously ready at the publication lock.
    barrier.wait()
    row = [None] * len(design_labels)
    row[0] = design_name
    row[6] = seq
    ok, _path = state.try_publish_accepted_design(
        None,
        design_paths=paths,
        mpnn_csv=mpnn_csv,
        mpnn_row=row,
        design_labels=design_labels,
        best_model_pdb=src_pdb,
        expected_invocation_id=None,
        target_designs_override=target_designs,
    )
    out_queue.put((design_name, bool(ok)))

def _write_mock_pyrosetta_worker(path: str) -> str:
    """Write a standalone JSON-line worker mirroring pyrosetta_worker.py (with OS stdout noise!)."""
    src = textwrap.dedent(
        """\
        import json, os, sys, time

        proto_fd = os.dup(1)
        os.dup2(2, 1)
        proto_out = os.fdopen(proto_fd, "w", encoding="utf-8", buffering=1)

        def send(obj):
            proto_out.write(json.dumps(obj) + "\\n")
            proto_out.flush()

        for raw in sys.stdin:
            line = raw.strip()
            if not line:
                continue
            req = json.loads(line)
            req_id = req.get("id")
            cmd = req.get("cmd")
            # Emit noisy C++/stdout chatter to verify fd 1 redirection protects JSON protocol
            sys.stdout.write("core.init: noisy rosetta banner\\n")
            sys.stdout.flush()
            if cmd == "shutdown":
                send({"id": req_id, "ok": True, "shutdown": True})
                sys.exit(0)
            if cmd in ("init", "ping"):
                send({"id": req_id, "ok": True, "pid": os.getpid(), "init_seconds": 0.01})
                continue
            src_pdb = req.get("pdb_file", "")
            dst_pdb = req.get("relaxed_pdb_path", "")
            if "CRASH" in src_pdb:
                send({"id": req_id, "ok": False, "error": "Simulated FastRelax failure"})
                continue
            if "SLEEP_LONG" in src_pdb:
                time.sleep(30.0)
            elif "SLOW" in src_pdb:
                time.sleep(0.35)
            else:
                time.sleep(0.08)
            if dst_pdb:
                os.makedirs(os.path.dirname(os.path.abspath(dst_pdb)), exist_ok=True)
                with open(dst_pdb, "w", encoding="utf-8") as fh:
                    fh.write(f"REMARK relaxed by pid={os.getpid()} from {os.path.basename(src_pdb)}\\nEND\\n")
            resp = {
                "id": req_id,
                "ok": True,
                "pid": os.getpid(),
                "relax_seconds": 0.08,
            }
            if cmd == "relax_and_score":
                resp["score_seconds"] = 0.02
                resp["interface_scores"] = {"interface_dG": -35.5, "interface_sc": 0.74}
                resp["interface_AA"] = {"A": 2}
                resp["interface_residues"] = "B1,B2"
            send(resp)
        """
    )
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(src)
    return path

class BindcraftDriverMpnnOrderAndWidePoolTests(unittest.TestCase):
    _DRIVER_CODE = None

    _BASE_SCORES = {
        "binder_score": -1.0, "surface_hydrophobicity": 0.25, "interface_sc": 0.65,
        "interface_packstat": None, "interface_dG": -35.0, "interface_dSASA": 1200.0,
        "interface_dG_SASA_ratio": -2.5, "interface_fraction": 20.0,
        "interface_hydrophobicity": 50.0, "interface_nres": 12,
        "interface_interface_hbonds": 5, "interface_hbond_percentage": 50.0,
        "interface_delta_unsat_hbonds": 1, "interface_delta_unsat_hbonds_percentage": 10.0,
    }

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

    def _run_driver_scenario(
        self,
        sub_dir,
        *,
        scoring_backend="pyrosetta",
        relax_backend=None,
        mpnn_order="iptm",
        mpnn_specs,
        max_mpnn_sequences=2,
        number_of_final_designs=10,
        max_attempts=1,
    ):
        out_dir = Path(sub_dir)
        paths = campaign_state.generate_directories(out_dir)
        traj_labels, design_labels, final_labels = campaign_state.generate_dataframe_labels()
        mpnn_csv, traj_csv, final_csv = str(out_dir / "mpnn_design_stats.csv"), str(out_dir / "trajectory_stats.csv"), str(out_dir / "final_design_stats.csv")
        fail_csv, rej_csv = str(out_dir / "failure_csv.csv"), str(out_dir / "rejected_mpnn_full_stats.csv")
        for p, cols in ((mpnn_csv, design_labels), (traj_csv, traj_labels), (final_csv, final_labels), (rej_csv, ["Design", "Sequence", "dG", "i_pTM"])):
            _write_csv_header(p, cols)
        _ledger_obj = campaign_state.CampaignState(str(out_dir))
        _inv_id = "test-inv-1"
        _ledger_obj.start_invocation(
            invocation_id=_inv_id, target_designs=number_of_final_designs, max_trajectories=None,
            max_attempts=max_attempts, rank_by="i_pTM", workers_planned=1, design_paths=paths,
        )
        events, mol1_calls = [], []
        seq_to_spec = {spec["seq"]: spec for spec in mpnn_specs}
        name_to_spec = {}

        class FakeTraj:
            aux = {"log": {"terminate": "", "ipSAE": 0.65}}
            _tmp = {"best": {"aux": {"log": {"plddt": 0.88, "ptm": 0.78, "i_ptm": 0.72, "pae": 0.1, "i_pae": 0.2, "ipSAE": 0.65}}}}
            def get_seq(self, get_best=True): return ["A" * 65]

        class FakeRandom:
            def __init__(self): self._c = 0
            def randint(self, *a, **k): self._c += 1; return [100 + self._c]
            def choice(self, values): return values[0]

        class FakeModel:
            def prep_inputs(self, **k): pass

        def predict_binder_complex(model, seq, mpnn_name, start_pdb, chains, length, traj_pdb, pred_models,
                                   adv_s, filts, dpaths, fcsv, seed=0, use_pyrosetta=False, backend="tmol",
                                   relax_backend=None, telemetry=None, run_relax=True):
            spec = seq_to_spec[seq]
            name_to_spec[mpnn_name] = spec
            events.append(("screen", mpnn_name, spec["iptm"]))
            passed = bool(spec.get("af2_pass", True))
            if passed:
                for m in pred_models:
                    (Path(dpaths["MPNN"]) / f"{mpnn_name}_model{m+1}.pdb").write_text(
                        f"REMARK FAST_{mpnn_name}\nATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00           C\nEND\n"
                    )
            stats = {
                m + 1: {"pLDDT": 0.90, "pTM": 0.80, "i_pTM": spec["iptm"], "pAE": 0.12, "i_pAE": 0.15, "ipSAE": spec.get("ipsae", 0.70),
                        "_raw_i_ptm": spec.get("raw_iptm", spec["iptm"]), "_raw_ipSAE": spec.get("raw_ipsae", spec.get("ipsae", 0.70))}
                for m in pred_models
            }
            if passed and run_relax:
                relax_binder_complex(mpnn_name, pred_models, dpaths, use_pyrosetta=use_pyrosetta, backend=backend, relax_backend=relax_backend)
            return stats, passed, ({} if passed else {"Average_i_pTM": "fail"})

        def relax_binder_complex(mpnn_name, pred_models, dpaths, use_pyrosetta=False, backend="tmol", relax_backend=None, telemetry=None):
            events.append(("relax", mpnn_name, name_to_spec[mpnn_name]["iptm"]))
            for m in pred_models:
                src = os.path.join(dpaths["MPNN"], f"{mpnn_name}_model{m+1}.pdb")
                dst = os.path.join(dpaths["MPNN/Relaxed"], f"{mpnn_name}_model{m+1}.pdb")
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                Path(dst).write_text(Path(src).read_text() if os.path.exists(src) else "RELAXED\n")

        def score_interface(pdb_path, binder_chain="B", **k):
            mpnn_name = os.path.basename(pdb_path).rsplit("_model", 1)[0]
            sc = dict(self._BASE_SCORES, interface_dG=name_to_spec.get(mpnn_name, {}).get("dG", -35.0))
            events.append(("score", mpnn_name))
            return sc, {"A": 1}, "B1,B2"

        def check_filters(mpnn_data, labels, filts):
            spec = name_to_spec[dict(zip(labels, mpnn_data))["Design"]]
            return True if spec.get("final_pass", True) else {"Average_dG": "fail"}

        def calculate_averages(stats, handle_aa=False):
            keys = {k for d in stats.values() for k in d}
            return {k: round(sum(v) / len(v), 4) for k in keys if (v := [d[k] for d in stats.values() if k in d and isinstance(d[k], (int, float)) and not isinstance(d[k], bool)])}

        advanced = dict(
            design_algorithm="4stage", enable_mpnn=True, num_seqs=len(mpnn_specs), force_reject_AA=False, omit_AAs="",
            optimise_beta=False, num_recycles_validation=1, af_params_dir="unused", predict_initial_guess=False,
            predict_bigbang=False, rm_template_seq_predict=False, rm_template_sc_predict=False, save_mpnn_fasta=False,
            remove_unrelaxed_complex=False, remove_binder_monomer=False, save_design_animations=False,
            remove_unrelaxed_trajectory=False, save_all=False, max_mpnn_sequences=max_mpnn_sequences,
            start_monitoring=100, enable_rejection_check=False,
        )
        target = dict(design_path=str(out_dir), binder_name="UBQ", starting_pdb=str(EXAMPLE_UBQ), chains="A", target_hotspot_residues="A44", lengths=[65, 65], number_of_final_designs=number_of_final_designs)
        pred_models = [0, 1]
        _sel_pol = contracts.resolve_mpnn_selection_policy(
            screen_all_mpnn=(mpnn_order == "iptm"), mol1_enabled=False, rank_by="i_pTM",
            scoring_backend=scoring_backend, relax_backend=relax_backend, async_pyrosetta_workers=0, gpu_workers=1,
            filters={"Average_dG": {"threshold": -20.0, "higher": False}}, advanced_settings=advanced, env={},
        )
        env = dict(
            time=time, os=os, gc=gc, warnings=warnings, shutil=__import__("shutil"),
            np=SimpleNamespace(random=FakeRandom(), arange=lambda a, b: list(range(a, b))), copy_dict=copy.deepcopy,
            args=SimpleNamespace(rank_by="i_pTM", max_attempts=max_attempts, screen_all_mpnn=(mpnn_order == "iptm"), mol1_pool=None),
            TrajectoryDesignRuntime=lambda *a, **k: None, target_settings=target, advanced_settings=advanced,
            filters={"Average_dG": {"threshold": -20.0, "higher": False}}, design_paths=paths,
            mpnn_csv=mpnn_csv, trajectory_csv=traj_csv, final_csv=final_csv, failure_csv=fail_csv,
            rejected_mpnn_full_stats_csv=rej_csv, filter_column_names_for_rejected_log=["dG", "i_pTM"],
            rejected_stats_columns=["Design", "Sequence", "dG", "i_pTM"],
            trajectory_labels=traj_labels, design_labels=design_labels, final_labels=final_labels,
            settings_file="target", filters_file="filters", advanced_file="advanced",
            design_models=[0], prediction_models=pred_models, multimer_validation=False,
            use_pyrosetta=(scoring_backend == "pyrosetta"), scoring_backend=scoring_backend, relax_backend=relax_backend,
            _mpnn_selection_policy=_sel_pol, _worker_count=1, _pyrosetta_async_pool=None, _pyrosetta_async_mod=None,
            _pyrosetta_async_q_depth=0, AsyncTmolDrainQueue=tmol_utils.AsyncTmolDrainQueue,
            resolve_async_tmol_queue_depth=lambda **kw: 1, _cross_traj_enabled_fn=lambda **kw: False,
            _campaign_state_mod=campaign_state, _campaign_ledger=_ledger_obj, invocation_id=_inv_id, worker_count=1,
            is_coordinator_worker=False, rank_by_column="i_pTM",
            _mol1_mod=SimpleNamespace(maybe_score_design_inline=lambda **kw: mol1_calls.append(kw.get("design_name"))),
            _mol1_config=None, _mol1_inline_state=None,
            check_accepted_designs=lambda dpaths, *a, **kw: len(list(Path(dpaths["Accepted"]).glob("*.pdb"))) >= number_of_final_designs,
            check_n_trajectories=lambda *a, **k: False, load_helicity=lambda *a, **k: 0.5, check_filters=check_filters,
            calc_helicity=lambda *a, **k: 0.5, mk_design_model=lambda *a, **k: FakeModel(), mk_afdesign_model=lambda *a, **k: FakeModel(),
            binder_hallucination=lambda *a, **k: (events.append(("traj_design",)) or FakeTraj()),
            save_trajectory_pdb=lambda traj, pdb_path: Path(pdb_path).write_text("TRAJ\n"),
            calculate_clash_score=lambda *a, **k: 0, pr_relax=lambda src, dst, **k: Path(dst).write_text("RELAXED_TRAJ\n"),
            score_interface=score_interface, calc_ss_percentage=lambda *a, **k: (50.0, 10.0, 40.0, 60.0, 10.0, 30.0, 0.88, 0.90),
            mpnn_gen_sequence=lambda *a, **k: {"seq": [s["seq"] for s in mpnn_specs], "score": [1.0] * len(mpnn_specs), "seqid": [0.5] * len(mpnn_specs)},
            predict_binder_complex=predict_binder_complex, relax_binder_complex=relax_binder_complex,
            predict_binder_alone=lambda model, seq, mpnn_name, length, *a, **kw: (
                [(Path(paths["MPNN/Binder"]) / f"{mpnn_name}_model{m+1}.pdb").write_text("MONOMER\n") for m in pred_models]
                and {m + 1: {"pLDDT": 0.9, "pTM": 0.8, "pAE": 0.1} for m in pred_models}
            ),
            unaligned_rmsd=lambda *a, **k: 0.5, target_pdb_rmsd=lambda *a, **k: 0.5, calculate_averages=calculate_averages,
            validate_design_sequence=lambda *a, **k: "", insert_data=lambda *a, **k: None, update_failures=lambda *a, **k: None,
            save_fasta=lambda *a, **k: None, clear_mem=lambda: None, clear_dssp_cache=lambda: None, _tmol_score_batch_fn=None,
        )
        exec(self._driver_code(), env)
        return out_dir, paths, events, mol1_calls, env

    def test_iptm_order_all_four_backends_ranking_ties_nan_and_fallthrough(self):
        """Verify iptm mode across pyrosetta/tmol/openmm/omm-cuda: screens all, sorts desc with stable ties & NaN last, falls through on late reject."""
        specs = [
            # ordinal 1: NaN i_pTM (must sort LAST!)
            {"seq": "A" * 60 + "AAAAA", "iptm": float("nan"), "af2_pass": True, "final_pass": True},
            # ordinal 2: 0.72 (ties with ordinal 5 -> ordinal 2 MUST beat ordinal 5!)
            {"seq": "A" * 60 + "BBBBB", "iptm": 0.72, "af2_pass": True, "final_pass": True},
            # ordinal 3: 0.95 (highest, but FAILS late dG filter -> must fall through!)
            {"seq": "A" * 60 + "CCCCC", "iptm": 0.95, "af2_pass": True, "final_pass": False, "dG": -5.0},
            # ordinal 4: AF2 screen reject (must NEVER be relaxed!)
            {"seq": "A" * 60 + "DDDDD", "iptm": 0.99, "af2_pass": False, "final_pass": True},
            # ordinal 5: 0.72 (tied with ordinal 2 -> loses tie-break!)
            {"seq": "A" * 60 + "EEEEE", "iptm": 0.72, "af2_pass": True, "final_pass": True},
            # ordinal 6: 0.88 (2nd highest -> ACCEPTED!)
            {"seq": "A" * 60 + "FFFFF", "iptm": 0.88, "af2_pass": True, "final_pass": True},
        ]
        for backend, rb in (
            ("pyrosetta", None),
            ("tmol", None),
            ("openmm", None),
            ("tmol", "omm-cuda"),
        ):
            with tempfile.TemporaryDirectory() as td:
                out_dir, paths, events, mol1_calls, _env = self._run_driver_scenario(
                    os.path.join(td, f"{backend}_{rb}"),
                    scoring_backend=backend,
                    relax_backend=rb,
                    mpnn_order="iptm",
                    mpnn_specs=specs,
                    max_mpnn_sequences=2,
                )
                screen_events = [e[1] for e in events if e[0] == "screen"]
                relax_events = [e[1] for e in events if e[0] == "relax"]
                # Pass 1 screened ALL 6 before Pass 2 relaxed ANY!
                self.assertEqual(len(screen_events), 6, f"{backend}/{rb}")
                first_relax_idx = next(i for i, e in enumerate(events) if e[0] == "relax")
                last_screen_idx = max(i for i, e in enumerate(events) if e[0] == "screen")
                self.assertGreater(first_relax_idx, last_screen_idx, f"{backend}/{rb}: must finish Pass-1 before Pass-2")

                # Relax order: mpnn3 (0.95, late reject) -> mpnn6 (0.88, accept #1) -> mpnn2 (0.72 tie winner, accept #2) -> STOP!
                # mpnn5 (0.72 tie loser) and mpnn1 (NaN) are NEVER relaxed!
                suffixes = [n.split("_")[-1] for n in relax_events]
                self.assertEqual(suffixes, ["mpnn3", "mpnn6", "mpnn2"], f"Wrong relax order for {backend}/{rb}: {suffixes}")

                # Accepted designs & Mol-1 calls are ONLY mpnn6 and mpnn2!
                accepted = sorted(p.name for p in Path(paths["Accepted"]).glob("*.pdb"))
                self.assertEqual(len(accepted), 2)
                self.assertTrue(any("_mpnn6_" in a for a in accepted))
                self.assertTrue(any("_mpnn2_" in a for a in accepted))
                self.assertEqual([n.split("_")[-1] for n in mol1_calls], ["mpnn6", "mpnn2"])

                # Un-dispatched passers (mpnn5, mpnn1) had their unrelaxed PDBs cleaned up!
                leftover_unrelaxed = [p.name for p in Path(paths["MPNN"]).glob("*.pdb")]
                self.assertFalse(any("_mpnn5_" in f or "_mpnn1_" in f for f in leftover_unrelaxed), leftover_unrelaxed)

                # Zero leaked sequence reservations in campaign_state!
                self.assertEqual(
                    campaign_state._load_active_mpnn_reservations_unlocked(Path(out_dir)),
                    {},
                )

class StrictMultiDriverPublishRaceTests(unittest.TestCase):
    def test_concurrent_final_slot_race_never_overshoots_target_designs(self):
        """Two OS processes racing simultaneously for the final campaign slot produce exact target_designs."""
        with tempfile.TemporaryDirectory() as td:
            paths = campaign_state.generate_directories(td)
            _traj_l, design_labels, _final_l = campaign_state.generate_dataframe_labels()
            mpnn_csv = os.path.join(td, "mpnn_design_stats.csv")
            _write_csv_header(mpnn_csv, design_labels)

            # Seed 1 already-accepted design (target_designs = 2 -> only 1 slot left!)
            pdb_seed = os.path.join(td, "UBQ_seed_mpnn1_model1.pdb")
            Path(pdb_seed).write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00           C\nEND\n")
            st = campaign_state.CampaignState(td)
            row0 = [None] * len(design_labels)
            row0[0] = "UBQ_seed_mpnn1"
            row0[6] = "A" * 65
            ok0, _p0 = st.try_publish_accepted_design(
                None,
                design_paths=paths,
                mpnn_csv=mpnn_csv,
                mpnn_row=row0,
                design_labels=design_labels,
                best_model_pdb=pdb_seed,
                target_designs_override=2,
            )
            self.assertTrue(ok0)

            pdb_a = os.path.join(td, "UBQ_raceA_mpnn1_model1.pdb")
            pdb_b = os.path.join(td, "UBQ_raceB_mpnn1_model1.pdb")
            Path(pdb_a).write_text("ATOM      1  CA  ALA A   1       1.000   0.000   0.000  1.00 90.00           C\nEND\n")
            Path(pdb_b).write_text("ATOM      1  CA  ALA A   1       2.000   0.000   0.000  1.00 90.00           C\nEND\n")

            ctx = multiprocessing.get_context("spawn")
            barrier = ctx.Barrier(2)
            out_q = ctx.Queue()
            p1 = ctx.Process(
                target=_mp_race_publish_worker,
                args=(td, mpnn_csv, design_labels, pdb_a, "UBQ_raceA_mpnn1", "C" * 65, 2, barrier, out_q),
            )
            p2 = ctx.Process(
                target=_mp_race_publish_worker,
                args=(td, mpnn_csv, design_labels, pdb_b, "UBQ_raceB_mpnn1", "D" * 65, 2, barrier, out_q),
            )
            p1.start()
            p2.start()
            p1.join(timeout=15)
            p2.join(timeout=15)
            self.assertEqual(p1.exitcode, 0)
            self.assertEqual(p2.exitcode, 0)

            results = [out_q.get(timeout=5), out_q.get(timeout=5)]
            winners = [r for r in results if r[1]]
            losers = [r for r in results if not r[1]]
            self.assertEqual(len(winners), 1, f"Expected exactly 1 winner, got {results}")
            self.assertEqual(len(losers), 1, f"Expected exactly 1 loser, got {results}")

            # Exact 2 accepted PDBs and exact 2 rows in mpnn_design_stats.csv!
            accepted = sorted(p.name for p in Path(paths["Accepted"]).glob("*.pdb"))
            self.assertEqual(len(accepted), 2, f"Overshoot in Accepted/: {accepted}")
            lines = Path(mpnn_csv).read_text(encoding="utf-8").strip().splitlines()
            self.assertEqual(len(lines), 3, f"Overshoot in mpnn_design_stats.csv: {lines}")

class AcceptedPublicationRegressionTests(unittest.TestCase):
    def test_publication_stages_pdb_before_csv_and_fails_closed_on_read_error(self):
        """Missing/invalid source PDB must NOT append to mpnn_csv; transient CSV read OSError must raise."""
        with tempfile.TemporaryDirectory() as td:
            paths = campaign_state.generate_directories(td)
            _tl, design_labels, _fl = campaign_state.generate_dataframe_labels()
            mpnn_csv = os.path.join(td, "mpnn_design_stats.csv")
            _write_csv_header(mpnn_csv, design_labels)
            st = campaign_state.CampaignState(td)

            # 1) Empty/corrupt PDB fails staging BEFORE CSV append -> 0 rows written, sequence NOT consumed!
            bad_pdb = os.path.join(td, "UBQ_bad_mpnn1_model1.pdb")
            Path(bad_pdb).write_text("", encoding="utf-8")
            row = [None] * len(design_labels)
            row[0] = "UBQ_bad_mpnn1"
            row[6] = "M" * 65
            with self.assertRaises(OSError):
                st.try_publish_accepted_design(
                    None, design_paths=paths, mpnn_csv=mpnn_csv, mpnn_row=row,
                    design_labels=design_labels, best_model_pdb=bad_pdb, target_designs_override=2,
                )
            self.assertEqual(len(Path(mpnn_csv).read_text(encoding="utf-8").strip().splitlines()), 1)
            self.assertEqual(list(Path(paths["Accepted"]).glob("*.pdb")), [])

            # 2) Failed os.replace leaves CSV untouched and sequence reservable on retry!
            good_pdb = os.path.join(td, "UBQ_ok_mpnn1_model1.pdb")
            Path(good_pdb).write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00           C\nEND\n")
            with patch.object(campaign_state.os, "replace", side_effect=OSError("simulated rename failure")):
                with self.assertRaises(OSError):
                    st.try_publish_accepted_design(
                        None, design_paths=paths, mpnn_csv=mpnn_csv, mpnn_row=row,
                        design_labels=design_labels, best_model_pdb=good_pdb, target_designs_override=1,
                    )
            self.assertEqual(len(Path(mpnn_csv).read_text(encoding="utf-8").strip().splitlines()), 1)
            self.assertEqual(list(Path(paths["Accepted"]).glob("*.pdb")), [])
            self.assertTrue(
                campaign_state.locked_reserve_mpnn_sequence(td, mpnn_csv, row[6], claim_id="claim_retry")
            )
            campaign_state.locked_release_mpnn_sequence(td, row[6], claim_id="claim_retry")

            # 3) Failed CSV append after os.replace cleans up Accepted PDB so nothing leaks!
            with patch.object(campaign_state, "locked_append_csv_row", side_effect=OSError("simulated csv append failure")):
                with self.assertRaises(OSError):
                    st.try_publish_accepted_design(
                        None, design_paths=paths, mpnn_csv=mpnn_csv, mpnn_row=row,
                        design_labels=design_labels, best_model_pdb=good_pdb, target_designs_override=1,
                    )
            self.assertEqual(list(Path(paths["Accepted"]).glob("*.pdb")), [])

            # 4) Valid publish works, then transient CSV read OSError fails CLOSED (raises, never overshoots!)
            ok, _p = st.try_publish_accepted_design(
                None, design_paths=paths, mpnn_csv=mpnn_csv, mpnn_row=row,
                design_labels=design_labels, best_model_pdb=good_pdb, target_designs_override=1,
            )
            self.assertTrue(ok)
            with patch.object(campaign_state, "_read_csv_column_locked", side_effect=OSError("transient IO error")):
                with self.assertRaises(OSError):
                    st.try_publish_accepted_design(
                        None, design_paths=paths, mpnn_csv=mpnn_csv, mpnn_row=row,
                        design_labels=design_labels, best_model_pdb=good_pdb, target_designs_override=1,
                    )

class AsyncPyRosettaPoolSubprocessTests(unittest.TestCase):
    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        self.worker_script = _write_mock_pyrosetta_worker(os.path.join(self.td.name, "mock_pyro_worker.py"))

    def tearDown(self):
        pyrosetta_async.shutdown_pyrosetta_pool(graceful=False)
        self.td.cleanup()

    def _touch(self, name: str) -> str:
        p = os.path.join(self.td.name, name)
        with open(p, "w", encoding="utf-8") as fh:
            fh.write("ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 80.00           C\nEND\n")
        return p

    def test_sigint_during_blocking_drain_spawns_zero_replacement_workers(self):
        import signal
        import subprocess
        import threading

        spawned_pids = []
        real_popen = subprocess.Popen

        def _tracking_popen(*args, **kwargs):
            proc = real_popen(*args, **kwargs)
            spawned_pids.append(proc.pid)
            return proc

        pool = pyrosetta_async.AsyncPyRosettaPool(
            1,
            python_exe=sys.executable,
            worker_script=self.worker_script,
        )
        try:
            with patch.object(pyrosetta_async.subprocess, "Popen", side_effect=_tracking_popen):
                q = tmol_utils.AsyncTmolDrainQueue(max_depth=2)
                sc1 = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
                j1 = sc1.submit_relax([(self._touch("SLEEP_LONG_sig1.pdb"), os.path.join(self.td.name, "rel", "sig1.pdb"))])
                q.defer(j1, sc1, lambda: j1.result())

                deadline = time.monotonic() + 3.0
                while not spawned_pids and time.monotonic() < deadline:
                    time.sleep(0.05)
                self.assertEqual(len(spawned_pids), 1)

                sc2 = pyrosetta_async.AsyncPyRosettaRelaxScope(pool, enabled=True, score_after_relax={"binder_chain": "B"})
                j2 = sc2.submit_relax([(self._touch("SLEEP_LONG_sig2.pdb"), os.path.join(self.td.name, "rel", "sig2.pdb"))])
                q.defer(j2, sc2, lambda: j2.result())

                def _fire_sigint():
                    time.sleep(0.25)
                    os.kill(os.getpid(), signal.SIGINT)

                t = threading.Thread(target=_fire_sigint, daemon=True)
                t.start()
                with self.assertRaises(KeyboardInterrupt):
                    q.drain()
                t.join(timeout=2.0)
                time.sleep(0.25)
                self.assertEqual(
                    len(spawned_pids),
                    1,
                    f"SIGINT during drain must not spawn replacement workers; spawned PIDs={spawned_pids}",
                )
                self.assertEqual(pool.active_pids(), [])
        finally:
            pool.shutdown(graceful=False)

    def test_pyrosetta_worker_standalone_scoring_cache_parses_without_functions_package(self):
        """Regression: spawned pyrosetta_worker loads scoring_cache.py via spec_from_file_location
        (__package__ == ''), so get_parsed_pdb and _hotspot_residues_standalone must work without
        relative imports or importing functions/__init__.py."""
        import json
        import subprocess

        repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        pdb_path = os.path.join(self.td.name, "mini_complex.pdb")
        with open(pdb_path, "w", encoding="utf-8") as fh:
            fh.write(
                "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 50.00           C\n"
                "TER       2\n"
                "ATOM      3  CA  GLY B   1       3.000   0.000   0.000  1.00 50.00           C\n"
                "TER       4\n"
                "END\n"
            )
        worker_py = os.path.join(repo_root, "functions", "pyrosetta_worker.py")
        probe = (
            "import importlib.util, json, sys\n"
            f"spec = importlib.util.spec_from_file_location('_pw_test', {worker_py!r})\n"
            "pw = importlib.util.module_from_spec(spec)\n"
            "spec.loader.exec_module(pw)\n"
            "sc = pw._load_scoring_cache()\n"
            "assert sc is not None and not sc.__package__\n"
            f"parsed = sc.get_parsed_pdb({pdb_path!r})\n"
            f"hs = pw._hotspot_residues_standalone({pdb_path!r}, binder_chain='B', scoring_cache_mod=sc)\n"
            "assert 'functions' not in sys.modules\n"
            "print(json.dumps({'chains': list(parsed.chain_order), 'hotspots': hs}))\n"
        )
        proc = subprocess.run(
            [sys.executable, "-c", probe],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, f"stderr:\n{proc.stderr}\nstdout:\n{proc.stdout}")
        data = json.loads(proc.stdout.strip())
        self.assertEqual(data["chains"], ["A", "B"])
        self.assertEqual(data["hotspots"], {"1": "G"})

if __name__ == "__main__":
    unittest.main()
