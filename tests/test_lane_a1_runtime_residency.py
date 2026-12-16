# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Unit tests for Lane A1 runtime residency, bounded LRU, compile locking, background compiler, and warmup."""
from __future__ import annotations

import argparse
import ast
import contextlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import threading
import time
import types
import unittest
from unittest.mock import patch
import warnings
import zipfile

import numpy as np
from colabdesign import mk_afdesign_model

from functions import colabdesign_utils as cdu
from functions import runtime_lifecycle

ROOT = Path(__file__).resolve().parents[1]


def _compile_bindcraft_parser():
    source = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
    start = next(
        i
        for i, node in enumerate(source.body)
        if isinstance(node, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == "parser" for t in node.targets)
    )
    end = next(
        i
        for i, node in enumerate(source.body[start:], start)
        if isinstance(node, ast.If)
        and isinstance(node.test, ast.Compare)
        and isinstance(node.test.left, ast.Attribute)
        and node.test.left.attr == "seed"
    )
    return compile(
        ast.fix_missing_locations(ast.Module(body=source.body[start:end], type_ignores=[])),
        str(ROOT / "bindcraft.py"),
        "exec",
    )


def _extract_cache_enabled_resolution_code():
    source = ast.parse((ROOT / "bindcraft.py").read_text(encoding="utf-8"))
    start = next(
        i
        for i, node in enumerate(source.body)
        if isinstance(node, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == "_legacy_tc_json" for t in node.targets)
    )
    end = next(
        i
        for i, node in enumerate(source.body[start:], start)
        if isinstance(node, ast.If)
        and isinstance(node.test, ast.BoolOp)
        and any(isinstance(v, ast.Name) and v.id == "_deprecated_length_flags" for v in node.test.values)
    ) + 1
    return compile(
        ast.fix_missing_locations(ast.Module(body=source.body[start:end], type_ignores=[])),
        str(ROOT / "bindcraft.py"),
        "exec",
    )


class TestRuntimeResidencyAcrossTrajectories(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads(
            (ROOT / "settings_advanced/default_4stage_multimer.json").read_text(encoding="utf-8")
        )
        self.pdb = str(ROOT / "example/ubiquitin_1ubq.pdb")
        self.traj_pdb = str(ROOT / "example/PDL1.pdb")

    def _run_simulated_multi_trajectory_residency(self, *, use_trajectory_cache: bool):
        from colabdesign.af.alphafold.model import data as af_data

        params_dict_id = id(cdu._SHARED_AF_PARAMS)
        mpnn_dict_id = id(cdu._MPNN_MODEL_CACHE)
        opt_dict_id = id(cdu._SHARED_OPT_CACHE)

        param_loads: list[str] = []
        mpnn_builds: list[dict] = []

        def fake_param_loader(model_name, data_dir=".", fuse=None):
            param_loads.append(model_name)
            return {"w": cdu.jnp.ones((4, 4), dtype=cdu.jnp.float32) * len(param_loads)}

        class FakeMpnn:
            def __init__(self, **kw):
                mpnn_builds.append(kw)
                self._params = {"mpnn_w": cdu.jnp.ones((2, 2), dtype=cdu.jnp.float32)}
                self.seeds: list[object] = []
                self.preps = 0

            def set_seed(self, seed):
                self.seeds.append(seed)

            def prep_inputs(self, **kw):
                self.preps += 1

            def sample(self, **kw):
                return {"seq": ["A" * 66], "score": [0.1], "seqid": [0.5]}

        orig_get_params = af_data.get_model_haiku_params
        orig_installed = cdu._RUNTIME_OPTS_INSTALLED
        cdu._SHARED_AF_PARAMS.clear()
        cdu._MPNN_MODEL_CACHE.clear()
        cdu._SHARED_OPT_CACHE.clear()
        try:
            af_data.get_model_haiku_params = fake_param_loader
            cdu._RUNTIME_OPTS_INSTALLED = False
            cdu._install_colabdesign_runtime_optimizations()

            # Seed shared AF2 params as trajectory 1 does; _SHARED_OPT_CACHE is populated
            # by real Optax during trajectory 1's prepare() and verified identical across trajectories.
            p0 = af_data.get_model_haiku_params("model_1_multimer_v3", data_dir=".", fuse=True)
            opt_key = ("sgd", cdu.jax.default_backend())
            first_opt_entry = None

            adv = dict(
                self.settings,
                backbone_noise=0.0,
                model_path="v_48_020",
                mpnn_weights="soluble",
                mpnn_fix_interface=False,
                omit_AAs="C",
                sampling_temp=0.1,
                num_seqs=1,
            )

            design_rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=2) if use_trajectory_cache else None
            val_rt = cdu.ValidationModelRuntime(max_cached_lengths=2) if use_trajectory_cache else None

            with (
                patch.object(
                    cdu,
                    "mk_afdesign_model",
                    side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw),
                ),
                patch.object(cdu, "mk_mpnn_model", side_effect=lambda **kw: FakeMpnn(**kw)),
                patch.object(
                    cdu,
                    "clear_mem",
                    side_effect=AssertionError("destructive clear_mem() must not be called between trajectories"),
                ),
                patch.object(cdu.jax, "clear_caches", wraps=cdu.jax.clear_caches) as clear_jax_spy,
            ):
                for idx, length in enumerate((64, 65, 64), start=1):
                    if design_rt is None:
                        # Uncached (--no-trajectory-cache) path mirrors binder_hallucination(runtime=None)
                        runtime_lifecycle.release_transient_buffers(cdu_mod=cdu)
                        local_rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=1)
                        af_model = local_rt.prepare(self.pdb, "A", "44", length, 10 + idx, -0.3, adv)
                        af_model.aux = {"log": {"plddt": 0.8}}
                        af_model._tmp["best"] = {"aux": {"log": {"plddt": 0.8}}}
                        runtime_lifecycle.release_transient_buffers(af_model, cdu_mod=cdu)
                        del af_model, local_rt
                    else:
                        af_model = design_rt.prepare(self.pdb, "A", "44", length, 10 + idx, -0.3, adv)
                        af_model.aux = {"log": {"plddt": 0.8}}
                        af_model._tmp["best"] = {"aux": {"log": {"plddt": 0.8}}}
                        design_rt.release_outputs()

                    # MPNN boundary (uses default clear_gpu_memory=False in both modes!)
                    cdu.mpnn_gen_sequence(self.pdb, "B", "", adv)

                    # Validation boundary
                    if val_rt is None:
                        runtime_lifecycle.release_transient_buffers(cdu_mod=cdu)
                        cm = cdu.mk_afdesign_model(protocol="binder", num_recycles=3, data_dir=".", use_multimer=False)
                        cm.aux = {"log": {}}
                        runtime_lifecycle.release_transient_buffers(cm, cdu_mod=cdu)
                        del cm
                    else:
                        cm = val_rt.get_complex_model(self.pdb, "A", self.traj_pdb, length, adv, False)
                        cm.aux = {"log": {}}
                        val_rt.release_outputs()

                    # Verify shared AF2 params, MPNN cache, and opt cache survive intact after EVERY trajectory!
                    p_check = af_data.get_model_haiku_params("model_1_multimer_v3", data_dir=".", fuse=True)
                    self.assertIs(p_check, p0)
                    self.assertFalse(p_check["w"].is_deleted())
                    self.assertEqual(len(param_loads), 1)
                    self.assertEqual(len(mpnn_builds), 1)
                    self.assertEqual(len(cdu._MPNN_MODEL_CACHE), 1)
                    self.assertIn(opt_key, cdu._SHARED_OPT_CACHE)
                    if first_opt_entry is None:
                        first_opt_entry = cdu._SHARED_OPT_CACHE[opt_key]
                    else:
                        self.assertIs(cdu._SHARED_OPT_CACHE[opt_key], first_opt_entry)

                self.assertEqual(clear_jax_spy.call_count, 0)
                self.assertEqual(id(cdu._SHARED_AF_PARAMS), params_dict_id)
                self.assertEqual(id(cdu._MPNN_MODEL_CACHE), mpnn_dict_id)
                self.assertEqual(id(cdu._SHARED_OPT_CACHE), opt_dict_id)
        finally:
            cdu._SHARED_AF_PARAMS.clear()
            cdu._MPNN_MODEL_CACHE.clear()
            cdu._SHARED_OPT_CACHE.clear()
            af_data.get_model_haiku_params = orig_get_params
            cdu._RUNTIME_OPTS_INSTALLED = orig_installed

    def test_shared_caches_survive_across_trajectories_cached_and_uncached(self):
        for cached in (True, False):
            with self.subTest(trajectory_cache=cached):
                self._run_simulated_multi_trajectory_residency(use_trajectory_cache=cached)

    def test_binder_hallucination_runtime_none_uses_scoped_release_not_clear_mem(self):
        """binder_hallucination(runtime=None) must never call destructive clear_mem()."""
        with (
            patch.object(
                cdu,
                "clear_mem",
                side_effect=AssertionError("clear_mem() must not be called in binder_hallucination"),
            ),
            patch.object(
                runtime_lifecycle,
                "release_transient_buffers",
                wraps=runtime_lifecycle.release_transient_buffers,
            ) as release_spy,
            patch.object(
                cdu.TrajectoryDesignRuntime,
                "prepare",
                side_effect=RuntimeError("stop-after-prepare"),
            ),
        ):
            with self.assertRaisesRegex(RuntimeError, "stop-after-prepare"):
                cdu.binder_hallucination(
                    "test_d",
                    self.pdb,
                    "A",
                    "44",
                    64,
                    7,
                    -0.3,
                    [0],
                    self.settings,
                    {"Trajectory": "/tmp"},
                    "/tmp/fail.csv",
                    runtime=None,
                )
        self.assertGreaterEqual(release_spy.call_count, 1)


class TestBoundedLruAndDeterminism(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads(
            (ROOT / "settings_advanced/default_4stage_multimer.json").read_text(encoding="utf-8")
        )
        self.pdb = str(ROOT / "example/ubiquitin_1ubq.pdb")
        self.traj_pdb = str(ROOT / "example/PDL1.pdb")
        factory = patch.object(
            cdu,
            "mk_afdesign_model",
            side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw),
        )
        self.build = factory.start()
        self.addCleanup(factory.stop)

    def test_lru_slot_policy_vram_tiers_and_env_overrides(self):
        clean_env: dict[str, str] = {}
        self.assertEqual(runtime_lifecycle.recommended_runtime_lru_slots(16.0, env=clean_env), 2)
        self.assertEqual(runtime_lifecycle.recommended_runtime_lru_slots(24.0, env=clean_env), 2)
        self.assertEqual(runtime_lifecycle.recommended_runtime_lru_slots(32.0, env=clean_env), 2)
        self.assertEqual(runtime_lifecycle.recommended_runtime_lru_slots(48.0, env=clean_env), 3)
        self.assertEqual(runtime_lifecycle.recommended_runtime_lru_slots(80.0, env=clean_env), 3)
        self.assertEqual(runtime_lifecycle.recommended_runtime_lru_slots(96.0, env=clean_env), 3)
        self.assertEqual(runtime_lifecycle.recommended_runtime_lru_slots(0.0, env=clean_env), 2)

        # BINDCRAFT_RUNTIME_LRU_SLOTS overrides VRAM tiers and legacy env var
        self.assertEqual(
            runtime_lifecycle.recommended_runtime_lru_slots(
                96.0,
                env={"BINDCRAFT_RUNTIME_LRU_SLOTS": "4", "FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS": "1"},
            ),
            4,
        )
        self.assertEqual(
            runtime_lifecycle.recommended_runtime_lru_slots(
                96.0, env={"BINDCRAFT_RUNTIME_LRU_SLOTS": "1"}
            ),
            1,
        )
        self.assertEqual(
            runtime_lifecycle.recommended_runtime_lru_slots(
                24.0, env={"FREEBINDCRAFT_RUNTIME_CACHE_LEN_SLOTS": "5"}
            ),
            5,
        )

        # Co-tenant division: 2 workers on a 48 GiB GPU -> 24 GiB/worker -> 2 slots
        with patch.object(runtime_lifecycle.subprocess, "check_output", return_value="49152\n"):
            self.assertEqual(runtime_lifecycle.recommended_runtime_lru_slots(env={}), 3)
            self.assertEqual(
                runtime_lifecycle.recommended_runtime_lru_slots(env={"BINDCRAFT_WORKERS_PER_GPU": "2"}),
                2,
            )

    def test_no_jax_clear_caches_on_normal_length_switches_design_and_validation_lru(self):
        design_rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=2)
        val_rt = cdu.ValidationModelRuntime(max_cached_lengths=2)
        with (
            patch.object(cdu.jax, "clear_caches", wraps=cdu.jax.clear_caches) as clear_jax_spy,
            patch.object(runtime_lifecycle, "should_hard_reset_on_pressure", return_value=False),
        ):
            # Design bounded LRU: 64 -> 65 -> 64 (hit) -> 66 (evicts 65) -> 64 (hit)
            d64 = design_rt.prepare(self.pdb, "A", "44", 64, 11, -0.3, self.settings)
            d65 = design_rt.prepare(self.pdb, "A", "44", 65, 12, -0.3, self.settings)
            self.assertIs(design_rt.prepare(self.pdb, "A", "44", 64, 13, -0.3, self.settings), d64)
            d66 = design_rt.prepare(self.pdb, "A", "44", 66, 14, -0.3, self.settings)
            self.assertIsNot(d66, d65)
            self.assertEqual(design_rt.lengths, {64, 66})
            self.assertIs(design_rt.prepare(self.pdb, "A", "44", 64, 15, -0.3, self.settings), d64)

            # Validation bounded LRU: 64 -> 65 -> 64 (hit) -> 66 (evicts 65) + recycle bump
            vc64 = val_rt.get_complex_model(self.pdb, "A", self.traj_pdb, 64, self.settings, False)
            vb64 = val_rt.get_binder_model(64, self.settings, False)
            vc65 = val_rt.get_complex_model(self.pdb, "A", self.traj_pdb, 65, self.settings, False)
            self.assertIsNone(val_rt.binder_model)
            self.assertIs(val_rt.get_complex_model(self.pdb, "A", self.traj_pdb, 64, self.settings, False), vc64)
            self.assertIs(val_rt.get_binder_model(64, self.settings, False), vb64)
            vc66 = val_rt.get_complex_model(self.pdb, "A", self.traj_pdb, 66, self.settings, False)
            self.assertIsNot(vc66, vc65)
            self.assertEqual(val_rt.complex_lengths, {64, 66})

            bumped = dict(self.settings, num_recycles_validation=4)
            vc66_r4 = val_rt.get_complex_model(self.pdb, "A", self.traj_pdb, 66, bumped, False)
            self.assertIsNot(vc66_r4, vc66)

            self.assertEqual(clear_jax_spy.call_count, 0)

    def test_template_refresh_and_seed_determinism_across_cached_lru_trajectories(self):
        lru_rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=2)
        m64 = lru_rt.prepare(self.pdb, "A", "44", 64, seed=101, helicity=-0.3, settings=self.settings)
        # Mutate transient state during trajectory 1
        m64._inputs["bias"] = np.zeros_like(m64._inputs["bias"])
        m64._inputs["prev"] = {"stale": True}
        m64.opt.update(temp=0.01, hard=1.0, num_recycles=5)
        m64.aux = {"log": {"stale": 1}}
        lru_rt.release_outputs()

        # Interleave a second length (65), then return to cached length 64 with seed=202
        lru_rt.prepare(self.pdb, "A", "44", 65, seed=102, helicity=-0.3, settings=self.settings)
        warm64 = lru_rt.prepare(self.pdb, "A", "44", 64, seed=202, helicity=0.4, settings=self.settings)
        self.assertIs(warm64, m64)
        warm_key = warm64.key()

        # Compare bitwise against a cold runtime with identical seed/helicity
        cold_rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=1)
        cold64 = cold_rt.prepare(self.pdb, "A", "44", 64, seed=202, helicity=0.4, settings=self.settings)
        for k in ("num_recycles", "temp", "hard", "dropout", "weights", "con", "i_con"):
            self.assertEqual(warm64.opt[k], cold64.opt[k])
        np.testing.assert_array_equal(warm64._params["seq"], cold64._params["seq"])
        np.testing.assert_array_equal(warm64._inputs["bias"], cold64._inputs["bias"])
        np.testing.assert_array_equal(warm_key, cold64.key())

        # Modifying the target PDB on disk must invalidate & refresh template
        with tempfile.TemporaryDirectory() as tmp:
            pdb_copy = Path(tmp) / "target.pdb"
            pdb_copy.write_text(Path(self.pdb).read_text(encoding="utf-8"), encoding="utf-8")
            m_disk1 = lru_rt.prepare(str(pdb_copy), "A", "44", 64, seed=11, helicity=-0.3, settings=self.settings)
            pdb_copy.write_text(Path(self.traj_pdb).read_text(encoding="utf-8"), encoding="utf-8")
            m_disk2 = lru_rt.prepare(str(pdb_copy), "A", "44", 64, seed=11, helicity=-0.3, settings=self.settings)
            self.assertIsNot(m_disk2, m_disk1)
            self.assertNotEqual(m_disk1._target_len, m_disk2._target_len)

        # ValidationModelRuntime with predict_initial_guess=True refreshes trajectory template on hit
        guess_settings = dict(self.settings, predict_initial_guess=True)
        val_lru = cdu.ValidationModelRuntime(max_cached_lengths=2)
        with tempfile.TemporaryDirectory() as td:
            traj_pdb = Path(td) / "3_PDL1_l66_s627125_mpnn8_model1.pdb"
            with zipfile.ZipFile(ROOT / "performance_data/pdl1_miniprotein/PDL1-pyrosetta.zip") as zf:
                traj_pdb.write_bytes(zf.read("3_PDL1_l66_s627125_mpnn8_model1.pdb"))
            c1 = val_lru.get_complex_model(self.pdb, "A", str(traj_pdb), 66, guess_settings, True)
            with patch.object(c1, "prep_inputs") as prep_spy:
                c2 = val_lru.get_complex_model(self.pdb, "A", str(traj_pdb), 66, guess_settings, True)
                self.assertIs(c2, c1)
                self.assertEqual(prep_spy.call_count, 1)


class TestBackgroundCompilerAndStep1Gate(unittest.TestCase):
    def test_auto_disabled_outside_campaign_loop_and_suppressed_by_env(self):
        # 1. Auto-disabled when in_campaign_loop=False (Tier 0/1 isolated microbench protection)
        bg_outside = runtime_lifecycle.BackgroundRuntimeCompiler(
            in_campaign_loop=False,
            backend="gpu",
            vram_gib=96.0,
            env={},
        )
        self.assertFalse(bg_outside.enabled)
        ran: list[str] = []
        self.assertFalse(bg_outside.submit_after_step1(("t1",), lambda: ran.append("t1")))
        self.assertEqual(bg_outside.notify_step1_complete(result="ok"), 0)
        bg_outside.close(wait=True)
        self.assertEqual(ran, [])

        # 2. Suppressed when BINDCRAFT_DISABLE_BG_COMPILE=1 even inside campaign loop & force
        bg_disabled = runtime_lifecycle.BackgroundRuntimeCompiler(
            in_campaign_loop=True,
            backend="gpu",
            vram_gib=96.0,
            env={"BINDCRAFT_DISABLE_BG_COMPILE": "1", "BINDCRAFT_BG_COMPILE": "force"},
        )
        self.assertFalse(bg_disabled.enabled)
        self.assertFalse(bg_disabled.submit_after_step1(("t2",), lambda: ran.append("t2")))
        bg_disabled.close(wait=True)
        self.assertEqual(ran, [])

        # 3. Sub-18 GiB GPU auto-disabled unless forced
        self.assertFalse(
            runtime_lifecycle.is_background_compile_enabled(
                in_campaign_loop=True, backend="gpu", vram_gib=16.0, env={}
            )
        )
        self.assertTrue(
            runtime_lifecycle.is_background_compile_enabled(
                in_campaign_loop=True, backend="gpu", vram_gib=24.0, env={}
            )
        )
        self.assertFalse(
            runtime_lifecycle.is_background_compile_enabled(
                in_campaign_loop=True, backend="metal", vram_gib=96.0, env={}
            )
        )

    def test_background_compiler_strictly_gated_after_step1_block_until_ready(self):
        events: list[str] = []
        bg_started = threading.Event()
        bg_compiler = runtime_lifecycle.BackgroundRuntimeCompiler(
            in_campaign_loop=True,
            backend="gpu",
            vram_gib=80.0,
            env={},
        )
        self.assertTrue(bg_compiler.enabled)
        try:
            def _bg_task():
                events.append("bg_task_run")
                bg_started.set()
                return True

            self.assertTrue(bg_compiler.submit_after_step1(("val_fn", 64), _bg_task, use_compile_lock=False))
            # Duplicate task key is deduplicated
            self.assertFalse(bg_compiler.submit_after_step1(("val_fn", 64), _bg_task, use_compile_lock=False))
            self.assertEqual(bg_compiler.pending_count, 1)
            self.assertFalse(bg_compiler.step1_completed)

            # Must NOT start before step-1 gate fires
            self.assertFalse(bg_started.wait(timeout=0.1))
            self.assertEqual(events, [])

            # Firing notify_step1_complete MUST execute block_until_ready BEFORE dispatching bg_task
            def _fake_block_until_ready(payload):
                events.append(f"block_until_ready:{payload}")
                self.assertFalse(bg_started.is_set())

            dispatched = bg_compiler.notify_step1_complete(
                result="step1_out", block_until_ready_fn=_fake_block_until_ready
            )
            self.assertEqual(dispatched, 1)
            self.assertTrue(bg_started.wait(timeout=5.0))
            bg_compiler.wait_all(timeout=5.0)
            self.assertEqual(events, ["block_until_ready:step1_out", "bg_task_run"])
        finally:
            bg_compiler.close(wait=True)

    def test_step1_gate_context_fires_only_once_after_step1_and_restores_step(self):
        timeline: list[str] = []
        done = threading.Event()

        class _FakeAfModel:
            def __init__(self):
                self.aux = {"step": 0}
                self._params = {"seq": [1.0]}

            def step(self, n):
                self.aux["step"] = n
                timeline.append(f"step_{n}_done")
                return f"res_{n}"

        model = _FakeAfModel()
        orig_step = model.step
        bg = runtime_lifecycle.BackgroundRuntimeCompiler(
            in_campaign_loop=True, backend="gpu", vram_gib=96.0, env={}
        )
        try:
            bg.submit_after_step1(
                ("precompile_val", 64),
                lambda: (timeline.append("bg_fired"), done.set(), True)[2],
                use_compile_lock=False,
            )
            with patch.object(cdu.jax, "block_until_ready", side_effect=lambda x: timeline.append("blocked") or x):
                with runtime_lifecycle.step1_gate_context(model, bg, cdu_mod=cdu):
                    self.assertEqual(model.step(1), "res_1")
                    # Immediately restored after step 1 so step 2 has zero wrapper overhead
                    self.assertEqual(model.step, orig_step)
                    self.assertTrue(done.wait(timeout=5.0))
                    self.assertEqual(model.step(2), "res_2")
            bg.wait_all(timeout=5.0)
            self.assertEqual(timeline[:3], ["step_1_done", "blocked", "bg_fired"])
            self.assertEqual(timeline[-1], "step_2_done")
            self.assertEqual(bg.step1_gate_events, 1)
        finally:
            bg.close(wait=True)


class TestCompileShapeLockAndWarmupCli(unittest.TestCase):
    def test_compile_shape_lock_serializes_concurrent_threads_and_nonblocking_returns_false(self):
        with tempfile.TemporaryDirectory() as tmp:
            active = 0
            max_active = 0
            guard = threading.Lock()
            intervals: list[tuple[float, float]] = []
            errors: list[BaseException] = []

            def _worker():
                nonlocal active, max_active
                try:
                    with runtime_lifecycle.compile_shape_lock(
                        ("design", 406), cache_dir=tmp, blocking=True, poll_interval_s=0.01
                    ) as acquired:
                        self.assertTrue(acquired)
                        t0 = time.monotonic()
                        with guard:
                            active += 1
                            max_active = max(max_active, active)
                        time.sleep(0.06)
                        t1 = time.monotonic()
                        with guard:
                            active -= 1
                            intervals.append((t0, t1))
                except BaseException as exc:
                    errors.append(exc)

            threads = [threading.Thread(target=_worker) for _ in range(4)]
            for t in threads:
                t.start()
            for t in threads:
                t.join(timeout=10.0)
            self.assertEqual(errors, [])
            self.assertEqual(max_active, 1)
            self.assertEqual(len(intervals), 4)
            intervals.sort()
            for (_, end_prev), (start_next, _) in zip(intervals, intervals[1:]):
                self.assertGreaterEqual(start_next, end_prev - 1e-6)

            # Non-blocking acquisition must return False immediately while held
            held_ready = threading.Event()
            release_now = threading.Event()
            nb_results: list[bool] = []

            def _holder():
                with runtime_lifecycle.compile_shape_lock(("val", 146), cache_dir=tmp, blocking=True) as ok:
                    self.assertTrue(ok)
                    held_ready.set()
                    release_now.wait(timeout=5.0)

            holder_t = threading.Thread(target=_holder)
            holder_t.start()
            self.assertTrue(held_ready.wait(timeout=5.0))
            try:
                with runtime_lifecycle.compile_shape_lock(
                    ("val", 146), cache_dir=tmp, blocking=False
                ) as got:
                    nb_results.append(got)
            finally:
                release_now.set()
                holder_t.join(timeout=5.0)
            self.assertEqual(nb_results, [False])

    def test_compile_shape_lock_serializes_concurrent_subprocesses(self):
        with tempfile.TemporaryDirectory() as tmp:
            log_path = Path(tmp) / "events.jsonl"
            worker_code = (
                "import json, sys, time\n"
                f"sys.path.insert(0, {str(ROOT)!r})\n"
                "from functions import runtime_lifecycle\n"
                "cache_dir, log_file, wid = sys.argv[1], sys.argv[2], int(sys.argv[3])\n"
                "with runtime_lifecycle.compile_shape_lock(('mp_shape', 512), cache_dir=cache_dir, blocking=True, poll_interval_s=0.01) as ok:\n"
                "    assert ok\n"
                "    t0 = time.time()\n"
                "    time.sleep(0.12)\n"
                "    t1 = time.time()\n"
                "    with open(log_file, 'a', encoding='utf-8') as fh:\n"
                "        fh.write(json.dumps({'wid': wid, 't0': t0, 't1': t1}) + '\\n')\n"
            )
            procs = [
                subprocess.Popen(
                    [sys.executable, "-c", worker_code, tmp, str(log_path), str(i)],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                for i in range(3)
            ]
            for p in procs:
                out, err = p.communicate(timeout=20.0)
                self.assertEqual(p.returncode, 0, msg=err + out)

            rows = [json.loads(line) for line in log_path.read_text(encoding="utf-8").splitlines() if line.strip()]
            self.assertEqual(len(rows), 3)
            rows.sort(key=lambda r: r["t0"])
            for prev_row, next_row in zip(rows, rows[1:]):
                self.assertGreaterEqual(
                    next_row["t0"],
                    prev_row["t1"] - 0.005,
                    msg=f"Overlapping cross-process lock intervals: {rows}",
                )

    def test_wrap_model_first_compile_lock_locks_first_call_only_in_multi_worker(self):
        with tempfile.TemporaryDirectory() as tmp:
            call_count = 0
            lock_entries = 0
            orig_lock = runtime_lifecycle.compile_shape_lock

            @contextlib.contextmanager
            def _spy_lock(*a, **kw):
                nonlocal lock_entries
                lock_entries += 1
                with orig_lock(*a, **kw) as ok:
                    yield ok

            def _fake_grad(*args):
                nonlocal call_count
                call_count += 1
                return args[0]

            model = types.SimpleNamespace(_model={"grad_fn": _fake_grad})
            # Single-worker default -> no wrapping
            self.assertFalse(
                runtime_lifecycle.wrap_model_first_compile_lock(
                    model, role="grad_fn", shape_key=("s", 64), env={"BINDCRAFT_WORKER_COUNT": "1"}
                )
            )
            # Multi-worker -> wraps and locks ONLY first invocation
            self.assertTrue(
                runtime_lifecycle.wrap_model_first_compile_lock(
                    model,
                    role="grad_fn",
                    shape_key=("s", 64),
                    cache_dir=tmp,
                    env={"BINDCRAFT_WORKER_COUNT": "4"},
                    cdu_mod=cdu,
                )
            )
            with patch.object(runtime_lifecycle, "compile_shape_lock", side_effect=_spy_lock):
                self.assertEqual(model._model["grad_fn"](10), 10)
                self.assertEqual(model._model["grad_fn"](20), 20)
                self.assertEqual(model._model["grad_fn"](30), 30)
            self.assertEqual(call_count, 3)
            self.assertEqual(lock_entries, 1)

    def test_cli_trajectory_cache_default_on_explicit_overrides_and_warmup_only_flag(self):
        parser_code = _compile_bindcraft_parser()
        cache_code = _extract_cache_enabled_resolution_code()

        def _parse(*argv):
            env = {"argparse": argparse}
            with patch.object(sys, "argv", ["bindcraft.py", *argv]):
                exec(parser_code, env)
            return env["args"], env["parser"]

        def _resolve(parsed_args, parser_obj, adv, *, is_worker=False):
            res_env = {
                "args": parsed_args,
                "advanced_settings": dict(adv),
                "parser": parser_obj,
                "_design_workers_mod": types.SimpleNamespace(running_as_design_worker=lambda: is_worker),
                "sys": sys,
            }
            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr):
                exec(cache_code, res_env)
            return stderr.getvalue()

        # 1. Default omitted -> args.trajectory_cache is None, silent
        args_default, parser = _parse()
        self.assertIsNone(args_default.trajectory_cache)
        self.assertFalse(args_default.warmup_only)
        self.assertEqual(_resolve(args_default, parser, {}), "")

        # 2. Legacy JSON trajectory_cache=False prints brief coordinator-only note
        err_j = _resolve(args_default, parser, {"trajectory_cache": False})
        self.assertIn("advanced.trajectory_cache", err_j)
        self.assertEqual(_resolve(args_default, parser, {"trajectory_cache": False}, is_worker=True), "")

        # 3. Explicit --no-trajectory-cache and --trajectory-cache parse and print brief note
        args_off, parser = _parse("--no-trajectory-cache")
        self.assertIs(args_off.trajectory_cache, False)
        self.assertIn("--no-trajectory-cache", _resolve(args_off, parser, {}))

        args_on, parser = _parse("--trajectory-cache")
        self.assertIs(args_on.trajectory_cache, True)
        self.assertIn("--trajectory-cache", _resolve(args_on, parser, {}))

        # 4. --warmup-only parses cleanly and rejects --finalize-only combination
        args_warm, _ = _parse("--warmup-only")
        self.assertTrue(args_warm.warmup_only)
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as exc:
                _parse("--finalize-only", "--warmup-only")
            self.assertEqual(exc.exception.code, 2)

    def test_warmup_campaign_shapes_and_length_selection(self):
        self.assertEqual(runtime_lifecycle.select_warmup_lengths([65, 65], env={}), [65])
        self.assertEqual(runtime_lifecycle.select_warmup_lengths([65, 68], env={}), [65, 66, 67, 68])
        self.assertEqual(runtime_lifecycle.select_warmup_lengths([65, 150], env={}), [65, 107, 150])
        self.assertEqual(
            runtime_lifecycle.select_warmup_lengths([65, 150], env={"BINDCRAFT_WARMUP_LENGTHS": "70, 90, 70"}),
            [70, 90],
        )

        settings = json.loads((ROOT / "settings_advanced/default_4stage_multimer.json").read_text(encoding="utf-8"))
        target = {
            "starting_pdb": str(ROOT / "example/ubiquitin_1ubq.pdb"),
            "chains": "A",
            "target_hotspot_residues": "44",
            "lengths": [65, 65],
        }

        # Reports honest unavailable/non-ok on Metal (no persistent XLA disk cache) when allow_metal=False
        with patch.object(cdu.jax, "default_backend", return_value="metal"):
            with contextlib.redirect_stderr(io.StringIO()):
                skip_res = runtime_lifecycle.warmup_campaign_shapes(
                    target_settings=target,
                    advanced_settings=settings,
                    cdu_mod=cdu,
                )
        self.assertTrue(skip_res["skipped"])
        self.assertFalse(skip_res["ok"])
        self.assertEqual(skip_res["reason"], "metal_backend_no_persistent_cache")
        self.assertIn("metal_backend_no_persistent_cache", skip_res["incomplete_roles"])

        # Full warmup compiles design (grad_fn + fn), validation (complex + binder), and MPNN
        compiled_roles: list[str] = []

        def _fake_precompile(model, *, role="fn", shape_key=None, **kw):
            compiled_roles.append(f"{shape_key[0]}:{role}:{shape_key[2] if len(shape_key) > 2 else ''}")
            return True

        cdu._MPNN_MODEL_CACHE.clear()
        try:
            with (
                patch.object(cdu.jax, "default_backend", return_value="gpu"),
                patch.object(
                    cdu,
                    "mk_afdesign_model",
                    side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw),
                ),
                patch.object(
                    cdu,
                    "mk_mpnn_model",
                    side_effect=lambda **kw: types.SimpleNamespace(
                        _params={},
                        _sample_parallel=types.SimpleNamespace(
                            lower=lambda *a, **k: types.SimpleNamespace(compile=lambda: None)
                        ),
                        kw=kw,
                    ),
                ),
                patch.object(runtime_lifecycle, "precompile_af_model_fn", side_effect=_fake_precompile),
                patch.object(runtime_lifecycle, "precompile_mpnn_shape", return_value=True),
                tempfile.TemporaryDirectory() as tmp_cache,
                contextlib.redirect_stdout(io.StringIO()),
            ):
                res = runtime_lifecycle.warmup_campaign_shapes(
                    target_settings=target,
                    advanced_settings=settings,
                    cache_dir=tmp_cache,
                    cdu_mod=cdu,
                )
            self.assertFalse(res["skipped"])
            self.assertTrue(res["ok"])
            self.assertEqual(res["incomplete_roles"], [])
            self.assertEqual(res["warmed_lengths"], [65])
            self.assertEqual(res["design_grad"], [65])
            self.assertEqual(res["design_fn"], [65])
            self.assertEqual(res["validation_complex"], [65])
            self.assertEqual(res["validation_binder"], [65])
            self.assertEqual(res["mpnn_lengths"], [65])
            self.assertTrue(res["mpnn"])
            self.assertEqual(len(cdu._MPNN_MODEL_CACHE), 1)
            self.assertEqual(len(compiled_roles), 4)

            # Greedy protocol skips grad_fn and still completes cleanly with ok=True
            greedy_roles: list[str] = []
            with (
                patch.object(cdu.jax, "default_backend", return_value="gpu"),
                patch.object(
                    cdu,
                    "mk_afdesign_model",
                    side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw),
                ),
                patch.object(
                    runtime_lifecycle,
                    "precompile_af_model_fn",
                    side_effect=lambda model, *, role="fn", **kw: greedy_roles.append(role) or True,
                ),
                tempfile.TemporaryDirectory() as tmp_cache,
                contextlib.redirect_stdout(io.StringIO()),
            ):
                greedy_adv = dict(settings, design_algorithm="greedy", enable_mpnn=False)
                res_greedy = runtime_lifecycle.warmup_campaign_shapes(
                    target_settings=target,
                    advanced_settings=greedy_adv,
                    cache_dir=tmp_cache,
                    cdu_mod=cdu,
                )
            self.assertTrue(res_greedy["ok"])
            self.assertEqual(res_greedy["incomplete_roles"], [])
            self.assertEqual(res_greedy["design_grad"], [])
            self.assertEqual(res_greedy["design_fn"], [65])
            self.assertEqual(greedy_roles, ["fn"])
        finally:
            cdu._MPNN_MODEL_CACHE.clear()

    def test_bindcraft_warmup_only_cli_executes_without_creating_campaign_state(self):
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "unused_out"
            settings_path = Path(tmp) / "settings.json"
            settings_path.write_text(
                json.dumps(
                    {
                        "design_path": str(out_dir),
                        "binder_name": "UBQ",
                        "starting_pdb": str(ROOT / "example/ubiquitin_1ubq.pdb"),
                        "chains": "A",
                        "target_hotspot_residues": "44",
                        "lengths": [65, 65],
                        "number_of_final_designs": 1,
                    }
                ),
                encoding="utf-8",
            )
            runner = Path(tmp) / "warmup_cli_runner.py"
            runner.write_text(
                "import json, runpy, sys, types\n"
                "from pathlib import Path\n"
                "root, settings_p, adv_p = sys.argv[1:4]\n"
                "sys.path.insert(0, root)\n"
                "called = []\n"
                "fn_pkg = types.ModuleType('functions')\n"
                "fn_pkg.__path__ = [str(Path(root) / 'functions')]\n"
                "fn_pkg.check_jax_gpu = lambda: {'xla_cache': True}\n"
                "fn_pkg.load_af2_models = lambda u: ([0, 1], [0, 1], False)\n"
                "fn_pkg.perform_advanced_settings_check = lambda a, b: a\n"
                "gen_mod = types.ModuleType('functions.generic_utils')\n"
                "gen_mod.insert_data = lambda *a, **k: None\n"
                "bio_mod = types.ModuleType('functions.biopython_utils')\n"
                "bio_mod.clear_dssp_cache = lambda: None\n"
                "rl_mod = types.ModuleType('functions.runtime_lifecycle')\n"
                "def _fake_warmup(**kw):\n"
                "    called.append(kw)\n"
                "    return {'skipped': False, 'warmed_lengths': [65]}\n"
                "rl_mod.warmup_campaign_shapes = _fake_warmup\n"
                "fn_pkg.runtime_lifecycle = rl_mod\n"
                "sys.modules['functions'] = fn_pkg\n"
                "sys.modules['functions.generic_utils'] = gen_mod\n"
                "sys.modules['functions.biopython_utils'] = bio_mod\n"
                "sys.modules['functions.runtime_lifecycle'] = rl_mod\n"
                "sys.argv = [str(Path(root) / 'bindcraft.py'), '--warmup-only', '--settings', settings_p, '--advanced', adv_p]\n"
                "try:\n"
                "    runpy.run_path(str(Path(root) / 'bindcraft.py'), run_name='__main__')\n"
                "except SystemExit as exc:\n"
                "    assert exc.code == 0, f'unexpected exit code {exc.code}'\n"
                "else:\n"
                "    raise AssertionError('--warmup-only did not exit')\n"
                "assert len(called) == 1, f'expected 1 warmup call, got {len(called)}'\n"
                "print('WARMUP_OK', json.dumps(called[0]['target_settings']['lengths']))\n",
                encoding="utf-8",
            )
            proc = subprocess.run(
                [
                    sys.executable,
                    str(runner),
                    str(ROOT),
                    str(settings_path),
                    str(ROOT / "settings_advanced/default_4stage_multimer.json"),
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, msg=proc.stderr + proc.stdout)
            self.assertIn("WARMUP_OK [65, 65]", proc.stdout)
            self.assertFalse(out_dir.exists(), "--warmup-only must not create campaign output dir or owner lock")


class TestIteration2RegressionFixes(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads(
            (ROOT / "settings_advanced/default_4stage_multimer.json").read_text(encoding="utf-8")
        )
        self.pdb = str(ROOT / "example/ubiquitin_1ubq.pdb")

    def test_bg_val_complex_hits_uncached_ubq_once_skips_t2_t3_and_prewarmed_disk_marker(self):
        """Fixed-length ubq (--no-trajectory-cache) compiles val_complex ONCE on T1, 0x on T2/T3 & prewarmed."""
        with tempfile.TemporaryDirectory() as tmp_cache:
            precompile_calls: list[tuple] = []

            def _fake_precompile(model, *, role="fn", shape_key=None, cache_dir=None, blocking=True, **kw):
                precompile_calls.append((role, shape_key))
                # Simulate JAX writing a real XLA cache entry + our verified v2 dot-prefixed marker
                (Path(cache_dir) / "xla_entry_001.bin").write_bytes(b"compiled")
                runtime_lifecycle.record_disk_cached_shape(
                    shape_key, artifacts=["xla_entry_001.bin"], cache_dir=cache_dir, cdu_mod=cdu
                )
                return True

            shape_key = runtime_lifecycle.build_val_complex_shape_key(
                self.pdb, "A", 70, self.settings, False, cdu_mod=cdu
            )
            bg = runtime_lifecycle.BackgroundRuntimeCompiler(
                in_campaign_loop=True, backend="gpu", vram_gib=96.0, cache_dir=tmp_cache, env={}, cdu_mod=cdu
            )
            try:
                with (
                    patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)),
                    patch.object(runtime_lifecycle, "precompile_af_model_fn", side_effect=_fake_precompile),
                ):
                    # T1 (--no-trajectory-cache -> validation_runtime=None): cold -> submits and compiles ONCE
                    self.assertFalse(runtime_lifecycle.has_disk_cached_shape(shape_key, cache_dir=tmp_cache, cdu_mod=cdu))
                    submitted_t1 = bg.submit_after_step1(
                        shape_key,
                        lambda: runtime_lifecycle.precompile_val_complex_background(
                            self.pdb, "A", 70, self.settings, False,
                            validation_runtime=None, shape_key=shape_key, cache_dir=tmp_cache, cdu_mod=cdu,
                        ),
                    )
                    self.assertTrue(submitted_t1)
                    bg.notify_step1_complete(result=None)
                    self.assertTrue(bg.wait_for_task(shape_key, timeout=10.0))
                    self.assertEqual(len(precompile_calls), 1)
                    self.assertTrue(bg.is_completed(shape_key))

                    # Marker must be dot-prefixed so benchmark non-dot file counters never count it
                    marker = runtime_lifecycle.disk_cache_shape_marker_path(shape_key, cache_dir=tmp_cache, cdu_mod=cdu)
                    self.assertIsNotNone(marker)
                    self.assertTrue(os.path.basename(marker).startswith(".fbc_shape_"))
                    self.assertTrue(os.path.isfile(marker))
                    self.assertTrue(runtime_lifecycle.has_disk_cached_shape(shape_key, cache_dir=tmp_cache, cdu_mod=cdu))

                    # T2 & T3 (same fixed length 70): already known & disk-cached -> 0 wasted submits/compiles
                    self.assertTrue(bg.is_known(shape_key))
                    self.assertFalse(bg.submit_after_step1(shape_key, lambda: precompile_calls.append(("bad",))))
                    self.assertEqual(len(precompile_calls), 1)

                    # Fresh process ("ubq_fixed_prewarmed") reusing tmp_cache sees disk marker -> 0 compiles
                    bg_prewarmed = runtime_lifecycle.BackgroundRuntimeCompiler(
                        in_campaign_loop=True, backend="gpu", vram_gib=96.0, cache_dir=tmp_cache, env={}, cdu_mod=cdu
                    )
                    try:
                        self.assertTrue(runtime_lifecycle.has_disk_cached_shape(shape_key, cache_dir=tmp_cache, cdu_mod=cdu))
                        self.assertTrue(
                            runtime_lifecycle.precompile_val_complex_background(
                                self.pdb, "A", 70, self.settings, False,
                                validation_runtime=None, shape_key=shape_key, cache_dir=tmp_cache, cdu_mod=cdu,
                            )
                        )
                        self.assertEqual(len(precompile_calls), 1)
                    finally:
                        bg_prewarmed.close(wait=False)

                    # Removing all real non-dot XLA files must invalidate the marker check
                    (Path(tmp_cache) / "xla_entry_001.bin").unlink()
                    self.assertFalse(runtime_lifecycle.has_disk_cached_shape(shape_key, cache_dir=tmp_cache, cdu_mod=cdu))
            finally:
                bg.close(wait=False)

    def test_bg_val_prep_and_mpnn_prewarm_never_mutate_global_rng(self):
        """Background val_complex prep and prewarm_mpnn_model must leave global np.random & random untouched."""
        import random

        np.random.seed(424242)
        random.seed(424242)
        np_before = np.random.get_state()
        py_before = random.getstate()

        val_rt = cdu.ValidationModelRuntime(max_cached_lengths=1)
        with patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)):
            cm = val_rt.get_complex_model(self.pdb, "A", self.pdb, 70, self.settings, False, isolate_rng=True)
            # Instance overrides must be cleanly restored after prep_inputs
            self.assertNotIn("set_seed", cm.__dict__)
            self.assertNotIn("set_seq", cm.__dict__)

        np_after_val = np.random.get_state()
        py_after_val = random.getstate()
        self.assertEqual(np_before[0], np_after_val[0])
        np.testing.assert_array_equal(np_before[1], np_after_val[1])
        self.assertEqual(np_before[2:], np_after_val[2:])
        self.assertEqual(py_before, py_after_val)

        # prewarm_mpnn_model must also preserve global np.random and random even if mk_mpnn_model reseeds
        def _reseeding_mpnn(**kw):
            np.random.seed(None)
            random.seed(99999)
            return types.SimpleNamespace(_params={})

        adv = dict(self.settings, backbone_noise=0.0, model_path="v_48_020", mpnn_weights="soluble")
        cdu._MPNN_MODEL_CACHE.clear()
        try:
            with patch.object(cdu, "mk_mpnn_model", side_effect=_reseeding_mpnn):
                self.assertTrue(runtime_lifecycle.prewarm_mpnn_model(adv, blocking=False, cdu_mod=cdu))
        finally:
            cdu._MPNN_MODEL_CACHE.clear()

        np_after_mpnn = np.random.get_state()
        py_after_mpnn = random.getstate()
        self.assertEqual(np_before[0], np_after_mpnn[0])
        np.testing.assert_array_equal(np_before[1], np_after_mpnn[1])
        self.assertEqual(np_before[2:], np_after_mpnn[2:])
        self.assertEqual(py_before, py_after_mpnn)

    def test_precompile_af_model_fn_normalizes_predict_opt_without_mutating_model(self):
        """precompile_af_model_fn(role='fn') passes predict()-matching opt without mutating model.opt."""
        captured_opts: list[dict] = []

        class _DummyLowered:
            def compile(self):
                return self

        class _DummyFn:
            def lower(self, params, model_params, call_inputs, key):
                captured_opts.append(dict(call_inputs["opt"]))
                return _DummyLowered()

        orig_opt = {
            "hard": 0,
            "soft": 1,
            "temp": 1,
            "dropout": True,
            "pssm_hard": False,
            "alpha": 2,
            "learning_rate": 0.1,
        }
        fake_model = types.SimpleNamespace(
            _model={"fn": _DummyFn()},
            _model_params=[{"w": 1.0}],
            _inputs={"prev": {"prev_pos": cdu.jnp.zeros((4, 37, 3), dtype=cdu.jnp.float32)}},
            _params={"seq": np.zeros((1, 4, 20), dtype=np.float32)},
            _args={},
            opt=dict(orig_opt),
        )
        with tempfile.TemporaryDirectory() as tmp:
            ok = runtime_lifecycle.precompile_af_model_fn(
                fake_model, role="fn", shape_key=("val_complex", 70), cache_dir=tmp, blocking=True, cdu_mod=cdu
            )
            self.assertTrue(ok)
            self.assertEqual(len(captured_opts), 1)
            opt = captured_opts[0]
            self.assertIs(opt["dropout"], False)
            self.assertIs(opt["pssm_hard"], True)
            self.assertIsInstance(opt["hard"], float)
            self.assertEqual(opt["hard"], 1.0)
            self.assertIsInstance(opt["soft"], float)
            self.assertEqual(opt["soft"], 0.0)
            self.assertIsInstance(opt["temp"], float)
            self.assertEqual(opt["temp"], 1.0)
            self.assertIsInstance(opt["alpha"], float)
            # Original model.opt must NOT be mutated
            self.assertEqual(fake_model.opt, orig_opt)

    def test_clear_jax_staging_caches_keeps_pjit_hot_and_skips_during_bg_trace(self):
        """clear_jax_staging_caches prunes staging ASTs with 0 retraces and never calls jax.clear_caches()."""
        traces = [0]

        @cdu.jax.jit
        def _hot_fn(x):
            traces[0] += 1
            return x * 2.0 + 1.0

        x = cdu.jnp.ones((8,), dtype=cdu.jnp.float32)
        _ = _hot_fn(x).block_until_ready()
        self.assertEqual(traces[0], 1)
        self.assertEqual(_hot_fn._cache_size(), 1)

        with patch.object(cdu.jax, "clear_caches", side_effect=AssertionError("must not call jax.clear_caches")):
            # Skipped while a background trace is active
            with runtime_lifecycle._bg_trace_guard():
                self.assertTrue(runtime_lifecycle.is_bg_trace_active())
                self.assertFalse(runtime_lifecycle.clear_jax_staging_caches())
            self.assertFalse(runtime_lifecycle.is_bg_trace_active())
            # Succeeds when idle and preserves hot PjitFunctionCache (0 retraces)
            self.assertTrue(runtime_lifecycle.clear_jax_staging_caches())

        _ = _hot_fn(x).block_until_ready()
        self.assertEqual(traces[0], 1)
        self.assertEqual(_hot_fn._cache_size(), 1)

    def test_background_compiler_wait_for_task_and_nonblocking_fast_teardown(self):
        """wait_for_task drains before mpnn_loop; close(wait=False) returns immediately on slow tasks."""
        started = threading.Event()
        release = threading.Event()
        bg = runtime_lifecycle.BackgroundRuntimeCompiler(
            in_campaign_loop=True, backend="gpu", vram_gib=96.0, env={}
        )
        bg.submit_after_step1(
            ("slow_task", 70),
            lambda: (started.set(), release.wait(timeout=5.0), True)[2],
            use_compile_lock=False,
        )
        bg.notify_step1_complete(result=None)
        self.assertTrue(started.wait(timeout=5.0))
        # close(wait=False) must NOT block waiting for release
        t0 = time.monotonic()
        bg.close(wait=False)
        elapsed = time.monotonic() - t0
        release.set()
        self.assertLess(elapsed, 0.25)

        # wait_for_task blocks until target task finishes and cancel_pending drops queued tasks
        bg2 = runtime_lifecycle.BackgroundRuntimeCompiler(
            in_campaign_loop=True, backend="gpu", vram_gib=96.0, env={}
        )
        try:
            finished = threading.Event()
            bg2.submit_after_step1(
                ("val_task", 70),
                lambda: (time.sleep(0.05), finished.set(), True)[2],
                use_compile_lock=False,
            )
            bg2.submit_after_step1(("canceled_task", 99), lambda: True, use_compile_lock=False)
            self.assertTrue(bg2.cancel_pending(("canceled_task", 99)))
            bg2.notify_step1_complete(result=None)
            self.assertTrue(bg2.wait_for_task(("val_task", 70), timeout=5.0))
            self.assertTrue(finished.is_set())
            self.assertFalse(bg2.is_completed(("canceled_task", 99)))
        finally:
            bg2.close(wait=True)

    def test_bindcraft_loop_does_not_bg_prewarm_mpnn_and_uses_nonblocking_close(self):
        """bindcraft.py must never schedule prewarm_mpnn_model on bg thread and must close(wait=False)."""
        src = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
        self.assertNotIn("prewarm_mpnn_model", src)
        self.assertIn("_bg_compiler.close(wait=False)", src)
        self.assertIn("_bg_compiler.wait_for_task(_val_bg_key)", src)
        self.assertIn("clear_jax_staging_caches(", src)
        self.assertIn("drain_and_cancel()", src)
        self.assertIn("has_unpromoted_precompiled_models", src)
        self.assertIn("use_compile_lock=False", src)


class TestIteration3Gate2CouncilFixes(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads(
            (ROOT / "settings_advanced/default_4stage_multimer.json").read_text(encoding="utf-8")
        )
        self.pdb = str(ROOT / "example/ubiquitin_1ubq.pdb")

    def test_target_pdb_same_size_and_mtime_chain_break_invalidates_design_and_validation_caches(self):
        """P1-1: Editing a target PDB while keeping identical size and mtime invalidates caches."""
        with tempfile.TemporaryDirectory() as tmp:
            pdb_path = Path(tmp) / "target.pdb"
            orig_text = Path(self.pdb).read_text(encoding="utf-8")
            pdb_path.write_text(orig_text, encoding="utf-8")
            st_orig = pdb_path.stat()

            design_rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=2)
            val_rt = cdu.ValidationModelRuntime(max_cached_lengths=2)
            with patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)):
                m_des_orig = design_rt.prepare(str(pdb_path), "A", None, 65, 11, 0.0, self.settings)
                m_val_orig = val_rt.get_complex_model(str(pdb_path), "A", str(pdb_path), 65, self.settings, False)
                des_idx_orig = np.array(m_des_orig._inputs["residue_index"], copy=True)
                val_idx_orig = np.array(m_val_orig._inputs["residue_index"], copy=True)

                # Shift residue numbers >= 41 by +10 while keeping exact line/file byte length and mtime
                edited_lines = []
                for line in orig_text.splitlines(keepends=True):
                    if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 26:
                        resseq = int(line[22:26])
                        if resseq >= 41:
                            line = line[:22] + f"{resseq + 10:4d}" + line[26:]
                    edited_lines.append(line)
                edited_text = "".join(edited_lines)
                self.assertEqual(len(edited_text.encode("utf-8")), st_orig.st_size)
                pdb_path.write_text(edited_text, encoding="utf-8")
                os.utime(pdb_path, ns=(st_orig.st_atime_ns, st_orig.st_mtime_ns))
                st_edit = pdb_path.stat()
                self.assertEqual(st_edit.st_size, st_orig.st_size)
                self.assertEqual(st_edit.st_mtime_ns, st_orig.st_mtime_ns)

                # Re-prepare both cached runtimes — content SHA-256 must trigger invalidation
                m_des_new = design_rt.prepare(str(pdb_path), "A", None, 65, 11, 0.0, self.settings)
                m_val_new = val_rt.get_complex_model(str(pdb_path), "A", str(pdb_path), 65, self.settings, False)
                self.assertTrue(design_rt.last_prepare_fresh)
                self.assertTrue(val_rt.last_complex_fresh)

                # Must match fresh cold preparation and differ from pre-edit indices
                cold_des = cdu.TrajectoryDesignRuntime(max_cached_lengths=1).prepare(
                    str(pdb_path), "A", None, 65, 11, 0.0, self.settings
                )
                cold_val = cdu.ValidationModelRuntime(max_cached_lengths=1).get_complex_model(
                    str(pdb_path), "A", str(pdb_path), 65, self.settings, False
                )
                np.testing.assert_array_equal(m_des_new._inputs["residue_index"], cold_des._inputs["residue_index"])
                np.testing.assert_array_equal(m_val_new._inputs["residue_index"], cold_val._inputs["residue_index"])
                self.assertFalse(np.array_equal(des_idx_orig, m_des_new._inputs["residue_index"]))
                self.assertFalse(np.array_equal(val_idx_orig, m_val_new._inputs["residue_index"]))

    def test_staging_cache_prune_mutual_exclusion_version_guard_and_unpromoted_precompile(self):
        """P1-2: Mutual exclusion vs _bg_trace_guard, JAX version guard, and 1-trace lower().compile() protection."""
        # (a) JAX version bounds guard
        self.assertTrue(runtime_lifecycle.is_staging_cache_prune_supported(jax_version="0.11.2", env={}))
        self.assertTrue(runtime_lifecycle.is_staging_cache_prune_supported(jax_version="0.4.35", env={}))
        self.assertFalse(runtime_lifecycle.is_staging_cache_prune_supported(jax_version="0.3.25", env={}))
        self.assertFalse(runtime_lifecycle.is_staging_cache_prune_supported(jax_version="0.99.0", env={}))
        self.assertFalse(
            runtime_lifecycle.is_staging_cache_prune_supported(
                jax_version="0.11.2", env={"BINDCRAFT_DISABLE_STAGING_CACHE_PRUNE": "1"}
            )
        )
        self.assertTrue(
            runtime_lifecycle.is_staging_cache_prune_supported(
                jax_version="0.99.0", env={"BINDCRAFT_FORCE_STAGING_CACHE_PRUNE": "1"}
            )
        )

        # (b) Concurrent trace guard vs clear_jax_staging_caches mutual exclusion (no TOCTOU overlap)
        in_clear = threading.Event()
        release_clear = threading.Event()
        overlap_detected = []
        entered_trace = threading.Event()

        def _slow_clear():
            if runtime_lifecycle.is_bg_trace_active():
                overlap_detected.append("trace_active_during_clear")
            in_clear.set()
            release_clear.wait(timeout=5.0)
            if runtime_lifecycle.is_bg_trace_active():
                overlap_detected.append("trace_entered_during_clear")

        from jax._src import util as _jax_util

        with patch.object(_jax_util, "clear_all_caches", side_effect=_slow_clear):
            t_clear = threading.Thread(target=lambda: runtime_lifecycle.clear_jax_staging_caches(force=True))
            t_clear.start()
            self.assertTrue(in_clear.wait(timeout=5.0))

            def _try_trace():
                with runtime_lifecycle._bg_trace_guard():
                    entered_trace.set()

            t_trace = threading.Thread(target=_try_trace)
            t_trace.start()
            # Trace must NOT enter while clear is running
            self.assertFalse(entered_trace.wait(timeout=0.08))
            release_clear.set()
            t_clear.join(timeout=5.0)
            t_trace.join(timeout=5.0)
            self.assertTrue(entered_trace.is_set())
            self.assertEqual(overlap_detected, [])

        # (c) Unpromoted lower().compile() executable survives early-terminated prune and traces ONCE
        traces = [0]

        @cdu.jax.jit
        def _val_fn(params, model_params, inputs, key):
            traces[0] += 1
            return inputs["x"] * 2.0 + model_params["w"]

        fake_model = types.SimpleNamespace(
            _model={"fn": _val_fn},
            _model_params=[{"w": cdu.jnp.asarray(1.0, dtype=cdu.jnp.float32)}],
            _inputs={"x": cdu.jnp.ones((4,), dtype=cdu.jnp.float32), "prev": {"p": cdu.jnp.zeros((4,), dtype=cdu.jnp.float32)}},
            _params={"seq": cdu.jnp.zeros((1, 4, 20), dtype=cdu.jnp.float32)},
            _args={},
            opt={"hard": 1.0, "soft": 0.0, "temp": 1.0, "dropout": False, "pssm_hard": True},
        )
        val_rt = types.SimpleNamespace(complex_model=fake_model, _complex_cache={70: (fake_model, ("sig",))})
        with tempfile.TemporaryDirectory() as tmp:
            ok = runtime_lifecycle.precompile_af_model_fn(
                fake_model, role="fn", shape_key=("val_complex", "unpromoted_test"), cache_dir=tmp, blocking=True, cdu_mod=cdu
            )
            self.assertTrue(ok)
            self.assertEqual(traces[0], 1)
            self.assertEqual(_val_fn._cache_size(), 0)
            self.assertTrue(runtime_lifecycle.has_unpromoted_precompiled_models(val_rt))

            # Early-terminated trajectory attempts staging-cache prune -> MUST be suppressed!
            self.assertFalse(runtime_lifecycle.clear_jax_staging_caches(protected_runtimes=(val_rt,)))
            runtime_lifecycle.release_transient_buffers(
                prune_staging_caches=True, protected_runtimes=(val_rt,), cdu_mod=cdu
            )

            # First foreground dispatch must reuse the lower().compile() cache -> STILL 1 trace total!
            call_inputs = dict(fake_model._inputs)
            call_inputs["opt"] = dict(fake_model.opt)
            out = fake_model._model["fn"](
                fake_model._params, fake_model._model_params[0], call_inputs, cdu.jax.random.PRNGKey(0)
            )
            out.block_until_ready()
            self.assertEqual(traces[0], 1, "Unpromoted lower().compile() fn must NOT retrace on first foreground call")
            self.assertEqual(_val_fn._cache_size(), 1)
            self.assertFalse(runtime_lifecycle.has_unpromoted_precompiled_models(val_rt))
            # Wrapper cleanly unwrapped to original jit callable
            self.assertIs(fake_model._model["fn"], _val_fn)

            # Once promoted, staging-cache pruning succeeds and subsequent calls still have 0 retraces
            self.assertTrue(runtime_lifecycle.clear_jax_staging_caches(protected_runtimes=(val_rt,)))
            out2 = fake_model._model["fn"](
                fake_model._params, fake_model._model_params[0], call_inputs, cdu.jax.random.PRNGKey(0)
            )
            out2.block_until_ready()
            self.assertEqual(traces[0], 1)

    def test_dual_queue_cancel_drain_and_interrupt_exclusive_ownership(self):
        """P1-3: cancel_pending cancels from _run_queue; drain_and_cancel drains; close preserves exclusive ownership."""
        started_a = threading.Event()
        release_a = threading.Event()
        ran_b = threading.Event()

        bg = runtime_lifecycle.BackgroundRuntimeCompiler(
            in_campaign_loop=True, backend="gpu", vram_gib=96.0, env={}
        )
        try:
            self.assertTrue(
                bg.submit_after_step1(
                    ("task_a", 70),
                    lambda: (started_a.set(), release_a.wait(timeout=5.0), True)[2],
                    use_compile_lock=False,
                )
            )
            self.assertTrue(
                bg.submit_after_step1(
                    ("task_b", 80),
                    lambda: (ran_b.set(), True)[1],
                    use_compile_lock=False,
                )
            )
            # Step 1 flushes BOTH task_a and task_b into _run_queue; worker takes task_a while task_b stays queued
            bg.notify_step1_complete(result=None)
            self.assertTrue(started_a.wait(timeout=5.0))
            self.assertTrue(bg.has_active_task())
            # Canceling task_b MUST remove it from _run_queue!
            self.assertTrue(bg.cancel_pending(("task_b", 80)))
            self.assertFalse(bg.is_known(("task_b", 80)))

            # drain_and_cancel waits for task_a to finish cleanly before returning
            release_thread = threading.Thread(target=lambda: (time.sleep(0.04), release_a.set()))
            release_thread.start()
            self.assertTrue(bg.drain_and_cancel(timeout=5.0))
            release_thread.join(timeout=5.0)
            self.assertFalse(bg.has_active_task())
            self.assertFalse(ran_b.is_set(), "Canceled _run_queue task must never execute")
            self.assertFalse(bg.is_completed(("task_b", 80)))
            self.assertTrue(bg.is_completed(("task_a", 70)))
        finally:
            bg.close(wait=True)

        # Interrupt teardown during active prep/lowering: close(wait=False) reports has_active_task() == True
        # so driver retains exclusive ownership for active bg thread instead of invalidating shared validation_runtime.
        in_prep = threading.Event()
        release_prep = threading.Event()
        bg_int = runtime_lifecycle.BackgroundRuntimeCompiler(
            in_campaign_loop=True, backend="gpu", vram_gib=96.0, env={}
        )
        bg_int.submit_after_step1(
            ("prep_interrupt", 70),
            lambda: (in_prep.set(), release_prep.wait(timeout=5.0), True)[2],
            use_compile_lock=False,
        )
        bg_int.notify_step1_complete(result=None)
        self.assertTrue(in_prep.wait(timeout=5.0))
        invalidated = {"design": False, "val": False}
        try:
            raise KeyboardInterrupt("simulated Ctrl-C during bg prep")
        except KeyboardInterrupt:
            bg_int.close(wait=False)
            still_active = bg_int.has_active_task()
            invalidated["design"] = True
            if not still_active:
                invalidated["val"] = True
        self.assertTrue(still_active)
        self.assertTrue(invalidated["design"])
        self.assertFalse(invalidated["val"], "Driver must not invalidate validation_runtime while bg task is active")
        release_prep.set()
        if bg_int._worker_thread is not None:
            bg_int._worker_thread.join(timeout=5.0)
        self.assertFalse(bg_int.has_active_task())

    def test_unified_compile_lock_keys_hardened_markers_and_cached_bg_prep(self):
        """P1-4: Canonical lock keys match across paths; markers honor HLO envs, disabled cache, eviction & cached bg prep."""
        # (a) Canonical lock keys match across ValidationModelRuntime, precompile_af_model_fn, and build_val_*_shape_key
        expected_complex_key = runtime_lifecycle.build_val_complex_shape_key(
            self.pdb, "A", 70, self.settings, False, cdu_mod=cdu
        )
        expected_binder_key = runtime_lifecycle.build_val_binder_shape_key(
            70, self.settings, False, cdu_mod=cdu
        )
        val_rt = cdu.ValidationModelRuntime(max_cached_lengths=2)
        with (
            patch.dict(os.environ, {"BINDCRAFT_WORKER_COUNT": "2"}, clear=False),
            patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)),
        ):
            cm = val_rt.get_complex_model(self.pdb, "A", self.pdb, 70, self.settings, False)
            bm = val_rt.get_binder_model(70, self.settings, False)
            self.assertEqual(getattr(cm._model["fn"], "_fbc_compile_lock_shape", None), expected_complex_key)
            self.assertEqual(getattr(bm._model["fn"], "_fbc_compile_lock_shape", None), expected_binder_key)

        # (b) Disabled persistent cache respected in resolve_xla_cache_dir
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(
                runtime_lifecycle.resolve_xla_cache_dir(env={"JAX_COMPILATION_CACHE_DIR": tmp}),
                tmp,
            )
            self.assertIsNone(
                runtime_lifecycle.resolve_xla_cache_dir(
                    env={"JAX_COMPILATION_CACHE_DIR": tmp, "JAX_ENABLE_COMPILATION_CACHE": "0"}
                )
            )
            self.assertIsNone(
                runtime_lifecycle.resolve_xla_cache_dir(
                    env={"JAX_COMPILATION_CACHE_DIR": tmp, "JAX_ENABLE_COMPILATION_CACHE": "false"}
                )
            )
            self.assertIsNone(
                runtime_lifecycle.resolve_xla_cache_dir(
                    env={"JAX_COMPILATION_CACHE_DIR": tmp, "FREEBINDCRAFT_CUDA_COMPILATION_CACHE": "0"}
                )
            )
            _prev_enable_cc = bool(getattr(cdu.jax.config, "jax_enable_compilation_cache", True))
            try:
                cdu.jax.config.update("jax_enable_compilation_cache", False)
                self.assertIsNone(
                    runtime_lifecycle.resolve_xla_cache_dir(env={"JAX_COMPILATION_CACHE_DIR": tmp})
                )
            finally:
                cdu.jax.config.update("jax_enable_compilation_cache", _prev_enable_cc)

            # (c) Marker digest changes on FREEBINDCRAFT_EXTRA_MSA_SKIP and every HLO/subbatch knob
            base_marker = runtime_lifecycle.disk_cache_shape_marker_path(
                expected_complex_key, cache_dir=tmp, env={}, cdu_mod=cdu
            )
            for env_var, val in (
                ("FREEBINDCRAFT_EXTRA_MSA_SKIP", "0"),
                ("FREEBINDCRAFT_AF2_GRAPH_PATCHES", "0"),
                ("FREEBINDCRAFT_FAST_OPM", "0"),
                ("FREEBINDCRAFT_FAST_OPM_MAX_NSEQ", "4"),
                ("FREEBINDCRAFT_CUDA_MAX_UNCHUNKED_LEN", "512"),
                ("FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE", "64"),
                ("FREEBINDCRAFT_CUDA_UNCHUNKED_PREP", "0"),
                ("FREEBINDCRAFT_CUDA_FLASH_ATTN", "cudnn"),
                ("FREEBINDCRAFT_CUDA_TRI_MUL_MIN_LEN", "256"),
                ("BINDCRAFT_VAL_SINGLE_TRUNK_SCAN", "0"),
                ("BINDCRAFT_VAL_DEVICE_SCALARS", "1"),
                ("BINDCRAFT_CUDA_VAL_KERNEL", "val_cueq"),
                ("BINDCRAFT_CUDA_VAL_TRIMUL_MIN_N", "128"),
                ("BINDCRAFT_STRICT_BACKEND", "1"),
            ):
                alt_marker = runtime_lifecycle.disk_cache_shape_marker_path(
                    expected_complex_key, cache_dir=tmp, env={env_var: val}, cdu_mod=cdu
                )
                self.assertNotEqual(base_marker, alt_marker, f"{env_var}={val} must change marker digest")

            key_c384 = runtime_lifecycle.build_val_complex_shape_key(
                self.pdb, "A", 70, self.settings, False, cuda_limit=384, cdu_mod=cdu
            )
            key_c768 = runtime_lifecycle.build_val_complex_shape_key(
                self.pdb, "A", 70, self.settings, False, cuda_limit=768, cdu_mod=cdu
            )
            self.assertNotEqual(key_c384, key_c768)

            # (d) v2 atomic markers detect specific artifact eviction even when unrelated cache files exist
            (Path(tmp) / "target_artifact.xla").write_bytes(b"real-hlo")
            (Path(tmp) / "unrelated_other_shape.xla").write_bytes(b"other-hlo")
            marker_path = runtime_lifecycle.record_disk_cached_shape(
                expected_complex_key,
                cache_dir=tmp,
                artifacts=["target_artifact.xla"],
                env={},
                cdu_mod=cdu,
            )
            self.assertIsNotNone(marker_path)
            self.assertTrue(
                runtime_lifecycle.has_disk_cached_shape(expected_complex_key, cache_dir=tmp, env={}, cdu_mod=cdu)
            )
            # Evict ONLY target_artifact.xla (unrelated_other_shape.xla remains!)
            (Path(tmp) / "target_artifact.xla").unlink()
            self.assertFalse(
                runtime_lifecycle.has_disk_cached_shape(expected_complex_key, cache_dir=tmp, env={}, cdu_mod=cdu)
            )
            self.assertFalse(os.path.exists(marker_path), "Stale v2 marker must be auto-unlinked on eviction")

            # (e) Under --trajectory-cache (validation_runtime is not None), a valid disk marker must NOT
            # suppress in-memory background prep when the length is not yet resident in validation_runtime!
            (Path(tmp) / "target_artifact.xla").write_bytes(b"real-hlo")
            runtime_lifecycle.record_disk_cached_shape(
                expected_complex_key, cache_dir=tmp, artifacts=["target_artifact.xla"], cdu_mod=cdu
            )
            val_rt_cached = cdu.ValidationModelRuntime(max_cached_lengths=2)
            precompiled = []
            with (
                patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)),
                patch.object(
                    runtime_lifecycle,
                    "precompile_af_model_fn",
                    side_effect=lambda m, **kw: (precompiled.append(kw.get("skip_if_disk_cached")), True)[1],
                ),
            ):
                # Cached mode: prepares & lowers complex + monomer in-memory even though disk marker exists
                ok_cached = runtime_lifecycle.precompile_val_complex_background(
                    self.pdb, "A", 70, self.settings, False,
                    validation_runtime=val_rt_cached, shape_key=expected_complex_key, cache_dir=tmp, cdu_mod=cdu,
                )
                self.assertTrue(ok_cached)
                self.assertIn(70, val_rt_cached.complex_lengths)
                self.assertIn(70, val_rt_cached.binder_lengths)
                self.assertEqual(precompiled, [False, False])

                # Uncached mode (validation_runtime=None): skips via valid disk marker (0 throwaway compiles)
                ok_uncached = runtime_lifecycle.precompile_val_complex_background(
                    self.pdb, "A", 70, self.settings, False,
                    validation_runtime=None, shape_key=expected_complex_key, cache_dir=tmp, cdu_mod=cdu,
                )
                self.assertTrue(ok_uncached)
                self.assertEqual(len(precompiled), 2)

    def test_rng_isolation_no_unisolated_retry_and_deterministic_validation_key(self):
        """P1-5: No unisolated TypeError retry; identical seeded outputs & global RNG across bg ON/OFF/prewarmed."""
        import random

        # (a) Custom validation_runtime without isolate_rng must be safely skipped (never retried unisolated)
        calls = []

        class _LegacyValRT:
            def get_complex_model(self, starting_pdb, chain, trajectory_pdb, length, settings, mv):
                calls.append(length)
                return object()

        self.assertFalse(
            runtime_lifecycle.precompile_val_complex_background(
                self.pdb, "A", 70, self.settings, False, validation_runtime=_LegacyValRT(), cdu_mod=cdu
            )
        )
        self.assertEqual(calls, [])

        # (b) Seeded validation outputs & global RNG progression are bitwise identical across bg ON, OFF, disk-prewarmed
        def _run_regime(mode: str, cache_dir: str):
            np.random.seed(777123)
            random.seed(777123)
            val_rt = cdu.ValidationModelRuntime(max_cached_lengths=2)
            recorded_keys = []
            with patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)):
                if mode == "bg_on":
                    with patch.object(runtime_lifecycle, "precompile_af_model_fn", return_value=True):
                        runtime_lifecycle.precompile_val_complex_background(
                            self.pdb, "A", 70, self.settings, False,
                            validation_runtime=val_rt, cache_dir=cache_dir, cdu_mod=cdu,
                        )
                elif mode == "disk_prewarmed":
                    key = runtime_lifecycle.build_val_complex_shape_key(
                        self.pdb, "A", 70, self.settings, False, cdu_mod=cdu
                    )
                    (Path(cache_dir) / "entry.xla").write_bytes(b"warm")
                    runtime_lifecycle.record_disk_cached_shape(
                        key, cache_dir=cache_dir, artifacts=["entry.xla"], cdu_mod=cdu
                    )
                cm = val_rt.get_complex_model(self.pdb, "A", self.pdb, 70, self.settings, False)
                bm = val_rt.get_binder_model(70, self.settings, False)

                # Bind trajectory-owned keys exactly as predict_binder_complex/alone do
                cdu._bind_trajectory_validation_key(cm, 42, "UBQ_l70_s42_mpnn1", "complex")
                recorded_keys.append(np.asarray(cm.key()).tolist())
                cdu._bind_trajectory_validation_key(bm, 42, "UBQ_l70_s42_mpnn1", "monomer")
                recorded_keys.append(np.asarray(bm.key()).tolist())

                next_np = int(np.random.randint(0, 999999))
                next_py = random.randint(0, 999999)
                return recorded_keys, next_np, next_py

        with tempfile.TemporaryDirectory() as tmp_cache:
            res_off = _run_regime("bg_off", tmp_cache)
            res_on = _run_regime("bg_on", tmp_cache)
            res_warm = _run_regime("disk_prewarmed", tmp_cache)

        self.assertEqual(res_off, res_on)
        self.assertEqual(res_off, res_warm)

    def test_effective_vram_budget_drop_before_alloc_and_20_trajectory_lru_soak(self):
        """P1-6: Effective VRAM respects caps/44 GiB tier; drop-before-alloc eviction; 22-traj LRU soak."""
        import gc
        import weakref

        # (a) 44.0 GiB threshold covers real 48 GB ECC/non-ECC cards
        self.assertEqual(runtime_lifecycle.recommended_runtime_lru_slots(44.0, env={}), 3)
        self.assertEqual(runtime_lifecycle.recommended_runtime_lru_slots(44.99, env={}), 3)
        self.assertEqual(runtime_lifecycle.recommended_runtime_lru_slots(43.99, env={}), 2)

        # (b) Capped worker (0.18 * 80 GiB = 14.4 GiB) must NOT divide bytes_limit back up to 80 GiB
        fake_dev = types.SimpleNamespace(
            memory_stats=lambda: {"bytes_limit": int(14.4 * (1024 ** 3)), "bytes_in_use": int(2.0 * (1024 ** 3))}
        )
        fake_jax = types.SimpleNamespace(devices=lambda: [fake_dev], default_backend=lambda: "gpu")
        fake_cdu = types.SimpleNamespace(jax=fake_jax)
        with patch.object(runtime_lifecycle.subprocess, "check_output", return_value="81920\n"):
            eff = runtime_lifecycle.probe_gpu_vram_gib(
                cdu_mod=fake_cdu,
                env={"XLA_PYTHON_CLIENT_MEM_FRACTION": "0.18"},
                memory_cap=0.85,
            )
            self.assertAlmostEqual(eff, 14.4, delta=0.1)
            self.assertEqual(
                runtime_lifecycle.recommended_runtime_lru_slots(
                    cdu_mod=fake_cdu, env={"XLA_PYTHON_CLIENT_MEM_FRACTION": "0.18"}, memory_cap=0.85
                ),
                2,
            )
            self.assertFalse(
                runtime_lifecycle.is_background_compile_enabled(
                    in_campaign_loop=True,
                    backend="gpu",
                    cdu_mod=fake_cdu,
                    env={"XLA_PYTHON_CLIENT_MEM_FRACTION": "0.18"},
                    memory_cap=0.85,
                )
            )

        # (c) Drop-before-alloc LRU eviction in ValidationModelRuntime
        created_refs: list[weakref.ref] = []
        alive_at_alloc: list[int] = []

        def _tracking_mk_model(**kw):
            gc.collect()
            alive_at_alloc.append(sum(1 for r in created_refs if r() is not None))
            m = mk_afdesign_model(model_names=[], **kw)
            created_refs.append(weakref.ref(m))
            return m

        val_rt_drop = cdu.ValidationModelRuntime(max_cached_lengths=2)
        with patch.object(cdu, "mk_afdesign_model", side_effect=_tracking_mk_model):
            val_rt_drop.get_complex_model(self.pdb, "A", self.pdb, 65, self.settings, False)
            val_rt_drop.get_complex_model(self.pdb, "A", self.pdb, 70, self.settings, False)
            # Adding 3rd length must evict & GC length 65 BEFORE constructing replacement!
            val_rt_drop.get_complex_model(self.pdb, "A", self.pdb, 75, self.settings, False)
        self.assertEqual(alive_at_alloc, [0, 1, 1], "Evicted model must be released before replacement allocation")

        # (d) 22-trajectory multi-length LRU soak across 6 lengths with evictions & revisits
        lengths_seq = [65, 70, 75, 80, 85, 90, 65, 70, 75, 80, 85, 90, 70, 75, 65, 85, 90, 80, 65, 70, 75, 80]
        design_rt = cdu.TrajectoryDesignRuntime(max_cached_lengths=2)
        val_rt = cdu.ValidationModelRuntime(max_cached_lengths=2)
        design_refs: list[weakref.ref] = []
        val_refs: list[weakref.ref] = []
        cdu._MPNN_MODEL_CACHE[("soak",)] = types.SimpleNamespace(_params={"w": np.ones(2)})
        try:
            with (
                patch.object(cdu.jax, "clear_caches", side_effect=AssertionError("must not call jax.clear_caches")),
                patch.object(cdu, "clear_mem", side_effect=AssertionError("must not call clear_mem")),
                patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)),
            ):
                cold_ref_inputs = {}
                for step_i, length in enumerate(lengths_seq):
                    dm = design_rt.prepare(self.pdb, "A", None, length, 100 + step_i, 0.0, self.settings)
                    design_refs.append(weakref.ref(dm))
                    if length not in cold_ref_inputs:
                        cold_ref_inputs[length] = np.array(dm._inputs["residue_index"], copy=True)
                    else:
                        np.testing.assert_array_equal(dm._inputs["residue_index"], cold_ref_inputs[length])
                    del dm
                    design_rt.release_outputs()

                    vm = val_rt.get_complex_model(self.pdb, "A", self.pdb, length, self.settings, False)
                    val_refs.append(weakref.ref(vm))
                    del vm
                    val_rt.release_outputs()

                    self.assertLessEqual(len(design_rt._length_cache), 2)
                    self.assertLessEqual(len(val_rt._complex_cache), 2)
                    gc.collect()
                    live_design = len({id(r()) for r in design_refs if r() is not None})
                    live_val = len({id(r()) for r in val_refs if r() is not None})
                    self.assertLessEqual(live_design, 2)
                    self.assertLessEqual(live_val, 2)
                    self.assertIn(("soak",), cdu._MPNN_MODEL_CACHE)
        finally:
            design_rt.invalidate(hard_reset=False)
            val_rt.invalidate(hard_reset=False)
            cdu._MPNN_MODEL_CACHE.pop(("soak",), None)

    def test_warmup_only_real_mpnn_persistent_cache_reuse_rng_and_nonzero_exit(self):
        """P1-7: warmup preserves RNG, CLI exits non-zero on role failure, and MPNN XLA cache hits in fresh process."""
        import random

        # (a) Programmatic RNG preservation across warmup_campaign_shapes
        np.random.seed(987654)
        random.seed(987654)
        np_before = np.random.get_state()
        py_before = random.getstate()

        target = {
            "starting_pdb": self.pdb,
            "chains": "A",
            "target_hotspot_residues": "44",
            "lengths": [65, 65],
        }
        adv = dict(self.settings, enable_mpnn=True, backbone_noise=0.0, model_path="v_48_020", mpnn_weights="soluble")

        def _reseeding_af(**kw):
            np.random.seed(None)
            random.seed(111)
            return mk_afdesign_model(model_names=[], **kw)

        with (
            patch.object(cdu.jax, "default_backend", return_value="gpu"),
            patch.object(cdu, "mk_afdesign_model", side_effect=_reseeding_af),
            patch.object(
                cdu,
                "mk_mpnn_model",
                side_effect=lambda **kw: (
                    np.random.seed(None),
                    types.SimpleNamespace(
                        _params={},
                        _sample_parallel=types.SimpleNamespace(
                            lower=lambda *a, **k: types.SimpleNamespace(compile=lambda: None)
                        ),
                    ),
                )[1],
            ),
            patch.object(runtime_lifecycle, "precompile_af_model_fn", return_value=True),
            patch.object(runtime_lifecycle, "precompile_mpnn_shape", return_value=False),
            tempfile.TemporaryDirectory() as tmp_cache,
            contextlib.redirect_stdout(io.StringIO()),
        ):
            res_fail = runtime_lifecycle.warmup_campaign_shapes(
                target_settings=target, advanced_settings=adv, cache_dir=tmp_cache, cdu_mod=cdu
            )
        self.assertFalse(res_fail["ok"])
        self.assertIn("mpnn(0/1)", res_fail["incomplete_roles"])
        np_after = np.random.get_state()
        py_after = random.getstate()
        self.assertEqual(np_before[0], np_after[0])
        np.testing.assert_array_equal(np_before[1], np_after[1])
        self.assertEqual(np_before[2:], np_after[2:])
        self.assertEqual(py_before, py_after)

        # (b) CLI exits non-zero when warmup_campaign_shapes reports ok=False
        with tempfile.TemporaryDirectory() as tmp:
            settings_path = Path(tmp) / "settings.json"
            settings_path.write_text(
                json.dumps(
                    {
                        "design_path": str(Path(tmp) / "unused_out"),
                        "binder_name": "UBQ",
                        "starting_pdb": self.pdb,
                        "chains": "A",
                        "target_hotspot_residues": "44",
                        "lengths": [65, 65],
                        "number_of_final_designs": 1,
                    }
                ),
                encoding="utf-8",
            )
            runner = Path(tmp) / "warmup_fail_runner.py"
            runner.write_text(
                "import runpy, sys, types\n"
                "from pathlib import Path\n"
                "root, settings_p, adv_p = sys.argv[1:4]\n"
                "sys.path.insert(0, root)\n"
                "fn_pkg = types.ModuleType('functions')\n"
                "fn_pkg.__path__ = [str(Path(root) / 'functions')]\n"
                "fn_pkg.check_jax_gpu = lambda: {'xla_cache': True}\n"
                "fn_pkg.load_af2_models = lambda u: ([0, 1], [0, 1], False)\n"
                "fn_pkg.perform_advanced_settings_check = lambda a, b: a\n"
                "gen_mod = types.ModuleType('functions.generic_utils')\n"
                "gen_mod.insert_data = lambda *a, **k: None\n"
                "bio_mod = types.ModuleType('functions.biopython_utils')\n"
                "bio_mod.clear_dssp_cache = lambda: None\n"
                "rl_mod = types.ModuleType('functions.runtime_lifecycle')\n"
                "rl_mod.warmup_campaign_shapes = lambda **kw: {'ok': False, 'incomplete_roles': ['mpnn(0/1)']}\n"
                "fn_pkg.runtime_lifecycle = rl_mod\n"
                "sys.modules['functions'] = fn_pkg\n"
                "sys.modules['functions.generic_utils'] = gen_mod\n"
                "sys.modules['functions.biopython_utils'] = bio_mod\n"
                "sys.modules['functions.runtime_lifecycle'] = rl_mod\n"
                "sys.argv = [str(Path(root) / 'bindcraft.py'), '--warmup-only', '--settings', settings_p, '--advanced', adv_p]\n"
                "runpy.run_path(str(Path(root) / 'bindcraft.py'), run_name='__main__')\n",
                encoding="utf-8",
            )
            proc = subprocess.run(
                [
                    sys.executable,
                    str(runner),
                    str(ROOT),
                    str(settings_path),
                    str(ROOT / "settings_advanced/default_4stage_multimer.json"),
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 1, msg=proc.stderr + proc.stdout)
            self.assertIn("mpnn(0/1)", proc.stderr)

        # (c) Fresh-process real MPNN XLA persistent cache reuse on CPU starting from empty cache dir
        with tempfile.TemporaryDirectory() as tmp_cache:
            child_env = dict(os.environ)
            child_env["JAX_PLATFORMS"] = "cpu"
            child_env["JAX_COMPILATION_CACHE_DIR"] = tmp_cache
            child_env["JAX_ENABLE_COMPILATION_CACHE"] = "1"
            child_env["JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS"] = "0"
            child_env["JAX_PERSISTENT_CACHE_MIN_ENTRY_SIZE_BYTES"] = "-1"
            child_env["PYTHONPATH"] = str(ROOT)
            child_env["MPLCONFIGDIR"] = "/tmp/fbc-mpl"

            warm_code = (
                "import os, sys, json\n"
                "from pathlib import Path\n"
                "from colabdesign.mpnn import mk_mpnn_model\n"
                "from functions import runtime_lifecycle, colabdesign_utils as cdu\n"
                "adv = json.loads((Path(sys.argv[1]) / 'settings_advanced/default_4stage_multimer.json').read_text())\n"
                "adv['num_seqs'] = 2\n"
                "mpnn = mk_mpnn_model(backbone_noise=0.0, model_name='v_48_020', weights='soluble')\n"
                "ok = runtime_lifecycle.precompile_mpnn_shape(mpnn, 24, 16, adv, cache_dir=sys.argv[2], blocking=True, cdu_mod=cdu)\n"
                "assert ok, 'precompile_mpnn_shape returned False'\n"
                "files = [f for f in os.listdir(sys.argv[2]) if not f.startswith('.')]\n"
                "assert len(files) > 0, f'expected XLA cache files, found {files}'\n"
                "print('WARMED_FILES', len(files))\n"
            )
            p_warm = subprocess.run(
                [sys.executable, "-c", warm_code, str(ROOT), tmp_cache],
                env=child_env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_warm.returncode, 0, msg=p_warm.stderr + p_warm.stdout)
            self.assertIn("WARMED_FILES", p_warm.stdout)

            reuse_code = (
                "import os, sys, json, tempfile\n"
                "from pathlib import Path\n"
                "import jax\n"
                "from jax._src import monitoring\n"
                "hits = []; misses = []\n"
                "monitoring.register_event_listener(lambda e: hits.append(e) if e.endswith('/cache_hits') else (misses.append(e) if e.endswith('/cache_misses') else None))\n"
                "from colabdesign.mpnn import mk_mpnn_model\n"
                "from functions import runtime_lifecycle, mpnn_patches\n"
                "adv = json.loads((Path(sys.argv[1]) / 'settings_advanced/default_4stage_multimer.json').read_text())\n"
                "mpnn = mk_mpnn_model(backbone_noise=0.0, model_name='v_48_020', weights='soluble')\n"
                "with tempfile.TemporaryDirectory() as td:\n"
                "    pdb = os.path.join(td, 'fresh_traj.pdb')\n"
                "    runtime_lifecycle._write_synthetic_two_chain_pdb(pdb, 24, 16)\n"
                "    mpnn_patches.prepare_mpnn_inputs(mpnn, pdb_filename=pdb, chain='A,B', fix_pos='A', rm_aa=adv['omit_AAs'])\n"
                "    out = mpnn.sample(temperature=adv['sampling_temp'], num=1, batch=2)\n"
                "    assert len(out['seq']) == 2\n"
                "print('CACHE_COUNTS', len(hits), len(misses))\n"
                "assert len(hits) > 0, f'expected persistent cache hits, got hits={hits} misses={misses}'\n"
                "assert len(misses) == 0, f'expected 0 persistent cache misses, got misses={misses}'\n"
            )
            p_reuse = subprocess.run(
                [sys.executable, "-c", reuse_code, str(ROOT)],
                env=child_env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_reuse.returncode, 0, msg=p_reuse.stderr + p_reuse.stdout)
            self.assertIn("CACHE_COUNTS", p_reuse.stdout)


class TestIteration4Gate2FinalFixes(unittest.TestCase):
    def setUp(self):
        self.settings = json.loads(
            (ROOT / "settings_advanced/default_4stage_multimer.json").read_text(encoding="utf-8")
        )
        self.pdb = str(ROOT / "example/ubiquitin_1ubq.pdb")

    def test_item1_exact_role_owned_cache_attribution_and_no_legacy_fallback(self):
        """Item 1: Unrelated concurrent worker files are never attributed; empty/malformed markers are rejected."""
        with tempfile.TemporaryDirectory() as tmp_cache:
            shape_key = ("val_complex", "cpu", "item1_attr_test")

            # (a) Reject empty, malformed, wrong-version, and missing-artifact markers even when real files exist
            (Path(tmp_cache) / "jit_unrelated_other-cache").write_bytes(b"other-worker")
            marker = runtime_lifecycle.disk_cache_shape_marker_path(shape_key, cache_dir=tmp_cache, cdu_mod=cdu)
            self.assertIsNotNone(marker)
            for bad_payload in (
                b"",
                b"not-json{{{",
                json.dumps({"version": 1, "artifacts": ["jit_unrelated_other-cache"]}).encode(),
                json.dumps({"version": 2, "artifacts": []}).encode(),
                json.dumps({"version": 2, "artifacts": ["missing_file-cache"]}).encode(),
            ):
                Path(marker).write_bytes(bad_payload)
                self.assertFalse(
                    runtime_lifecycle.has_disk_cached_shape(shape_key, cache_dir=tmp_cache, cdu_mod=cdu)
                )
                self.assertFalse(os.path.exists(marker), "Invalid/stale marker must be auto-unlinked")

            # record_disk_cached_shape refuses empty or non-existent artifacts
            self.assertIsNone(
                runtime_lifecycle.record_disk_cached_shape(shape_key, artifacts=[], cache_dir=tmp_cache, cdu_mod=cdu)
            )
            self.assertIsNone(
                runtime_lifecycle.record_disk_cached_shape(
                    shape_key, artifacts=["does_not_exist-cache"], cache_dir=tmp_cache, cdu_mod=cdu
                )
            )

        # (b) Concurrent unrelated worker writes jit_unrelated_worker...-cache while audited compile persists nothing
        with tempfile.TemporaryDirectory() as tmp_cache:
            child_env = dict(os.environ)
            child_env["JAX_PLATFORMS"] = "cpu"
            child_env["JAX_COMPILATION_CACHE_DIR"] = tmp_cache
            child_env["JAX_ENABLE_COMPILATION_CACHE"] = "1"
            child_env["JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS"] = "999"
            child_env["JAX_PERSISTENT_CACHE_MIN_ENTRY_SIZE_BYTES"] = "0"
            child_env["PYTHONPATH"] = str(ROOT)
            child_env["MPLCONFIGDIR"] = "/tmp/fbc-mpl"

            probe_code = (
                "import os, sys, types\n"
                "from pathlib import Path\n"
                "import jax, jax.numpy as jnp\n"
                "from functions import runtime_lifecycle, colabdesign_utils as cdu\n"
                "cache_dir = sys.argv[1]\n"
                "shape_key = ('val_complex', 'cpu', 'concurrent_pollution')\n"
                "@jax.jit\n"
                "def _audited_fn(params, mp, inp, key):\n"
                "    # Simulate a second concurrent process writing an unrelated cache file during compile\n"
                "    (Path(cache_dir) / 'jit_unrelated_worker_abc123-cache').write_bytes(b'unrelated')\n"
                "    return inp['x'] + mp['w']\n"
                "m = types.SimpleNamespace(\n"
                "    _model={'fn': _audited_fn},\n"
                "    _model_params=[{'w': jnp.asarray(1.0, dtype=jnp.float32)}],\n"
                "    _inputs={'x': jnp.ones((4,), dtype=jnp.float32), 'prev': {'p': jnp.zeros((4,), dtype=jnp.float32)}},\n"
                "    _params={'seq': jnp.zeros((1, 4, 20), dtype=jnp.float32)},\n"
                "    _args={},\n"
                "    opt={'hard': 1.0, 'soft': 0.0, 'temp': 1.0, 'dropout': False, 'pssm_hard': True},\n"
                ")\n"
                "ok_req = runtime_lifecycle.precompile_af_model_fn(\n"
                "    m, role='fn', shape_key=shape_key, cache_dir=cache_dir, blocking=True, require_persisted=True, cdu_mod=cdu\n"
                ")\n"
                "assert ok_req is False, f'expected require_persisted=False when audited role wrote 0 files, got {ok_req}'\n"
                "assert not runtime_lifecycle.has_disk_cached_shape(shape_key, cache_dir=cache_dir, cdu_mod=cdu)\n"
                "marker = runtime_lifecycle.disk_cache_shape_marker_path(shape_key, cache_dir=cache_dir, cdu_mod=cdu)\n"
                "assert not os.path.exists(marker), 'must not write marker for unrelated worker file'\n"
                "print('POLLUTION_GUARD_OK')\n"
            )
            proc = subprocess.run(
                [sys.executable, "-c", probe_code, tmp_cache],
                env=child_env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, msg=proc.stderr + proc.stdout)
            self.assertIn("POLLUTION_GUARD_OK", proc.stdout)

    def test_item2_warmup_only_honest_persistence_initial_guess_and_mpnn_coverage(self):
        """Item 2: Warmup requires active persistence, keeps initial-guess enabled, and reports partial MPNN coverage."""
        target = {
            "starting_pdb": self.pdb,
            "chains": "A",
            "target_hotspot_residues": "44",
            "lengths": [65, 65],
        }
        # (a) Disabled persistent caching fails loudly with ok=False
        with (
            patch.object(cdu.jax, "default_backend", return_value="gpu"),
            patch.dict(os.environ, {"JAX_ENABLE_COMPILATION_CACHE": "0"}, clear=False),
            contextlib.redirect_stderr(io.StringIO()),
        ):
            res_disabled = runtime_lifecycle.warmup_campaign_shapes(
                target_settings=target,
                advanced_settings=self.settings,
                cdu_mod=cdu,
            )
        self.assertFalse(res_disabled["ok"])
        self.assertEqual(res_disabled["reason"], "persistent_cache_disabled")
        self.assertIn("persistent_cache_disabled", res_disabled["incomplete_roles"])

        # (b) Real MPNN compile with min_compile_time_secs=999 (0 persisted files) returns False for require_persisted
        with tempfile.TemporaryDirectory() as tmp_cache:
            child_env = dict(os.environ)
            child_env["JAX_PLATFORMS"] = "cpu"
            child_env["JAX_COMPILATION_CACHE_DIR"] = tmp_cache
            child_env["JAX_ENABLE_COMPILATION_CACHE"] = "1"
            child_env["JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS"] = "999"
            child_env["PYTHONPATH"] = str(ROOT)
            child_env["MPLCONFIGDIR"] = "/tmp/fbc-mpl"
            mpnn_probe = (
                "import json, sys\n"
                "from pathlib import Path\n"
                "from colabdesign.mpnn import mk_mpnn_model\n"
                "from functions import runtime_lifecycle, colabdesign_utils as cdu\n"
                "adv = json.loads((Path(sys.argv[1]) / 'settings_advanced/default_4stage_multimer.json').read_text())\n"
                "adv['num_seqs'] = 2\n"
                "mpnn = mk_mpnn_model(backbone_noise=0.0, model_name='v_48_020', weights='soluble')\n"
                "ok = runtime_lifecycle.precompile_mpnn_shape(\n"
                "    mpnn, 24, 16, adv, cache_dir=sys.argv[2], blocking=True, require_persisted=True, cdu_mod=cdu\n"
                ")\n"
                "assert ok is False, f'expected False when MPNN compile was not persisted, got {ok}'\n"
                "print('MPNN_UNPERSISTED_FALSE_OK')\n"
            )
            p_unp = subprocess.run(
                [sys.executable, "-c", mpnn_probe, str(ROOT), tmp_cache],
                env=child_env,
                capture_output=True,
                text=True,
            )
            self.assertEqual(p_unp.returncode, 0, msg=p_unp.stderr + p_unp.stdout)
            self.assertIn("MPNN_UNPERSISTED_FALSE_OK", p_unp.stdout)

        # (c) predict_initial_guess=True is NOT silently turned off; synthetic 2-chain traj PDB is passed
        # (d) mpnn_fix_interface=True reports partial coverage; False reports full coverage
        seen_initial_guess: list[tuple[bool, bool]] = []
        orig_get_cm = cdu.ValidationModelRuntime.get_complex_model

        def _spy_get_cm(self_vr, starting_pdb, chain, trajectory_pdb, length, settings, mv, **kw):
            seen_initial_guess.append(
                (bool(settings.get("predict_initial_guess")), os.path.basename(str(trajectory_pdb)) == "synthetic_trajectory.pdb")
            )
            return orig_get_cm(self_vr, starting_pdb, chain, trajectory_pdb, length, settings, mv, **kw)

        adv_ig_fix = dict(self.settings, predict_initial_guess=True, mpnn_fix_interface=True)
        adv_no_fix = dict(self.settings, predict_initial_guess=False, mpnn_fix_interface=False)
        cdu._MPNN_MODEL_CACHE.clear()
        try:
            with (
                patch.object(cdu.jax, "default_backend", return_value="gpu"),
                patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)),
                patch.object(
                    cdu,
                    "mk_mpnn_model",
                    side_effect=lambda **kw: types.SimpleNamespace(
                        _params={},
                        _sample_parallel=types.SimpleNamespace(
                            lower=lambda *a, **k: types.SimpleNamespace(compile=lambda: None)
                        ),
                    ),
                ),
                patch.object(cdu.ValidationModelRuntime, "get_complex_model", new=_spy_get_cm),
                patch.object(runtime_lifecycle, "precompile_af_model_fn", return_value=True),
                patch.object(runtime_lifecycle, "precompile_mpnn_shape", return_value=True),
                tempfile.TemporaryDirectory() as tmp_cache,
                contextlib.redirect_stdout(io.StringIO()),
            ):
                res_partial = runtime_lifecycle.warmup_campaign_shapes(
                    target_settings=target,
                    advanced_settings=adv_ig_fix,
                    cache_dir=tmp_cache,
                    cdu_mod=cdu,
                )
                res_full = runtime_lifecycle.warmup_campaign_shapes(
                    target_settings=target,
                    advanced_settings=adv_no_fix,
                    cache_dir=tmp_cache,
                    cdu_mod=cdu,
                )
            self.assertEqual(seen_initial_guess[0], (True, True))
            self.assertTrue(res_partial["ok"])
            self.assertEqual(res_partial["mpnn_coverage"], "partial")
            self.assertIn("mpnn(variable_fix_interface_shape)", res_partial["partial_roles"])
            self.assertTrue(res_full["ok"])
            self.assertEqual(res_full["mpnn_coverage"], "full")
            self.assertEqual(res_full["partial_roles"], [])
        finally:
            cdu._MPNN_MODEL_CACHE.clear()

    def test_item3_unpromoted_published_inside_trace_guard_and_val_foriloop_locked(self):
        """Item 3: mark_model_fn_unpromoted runs inside _bg_trace_guard; FREEBINDCRAFT_VAL_FORILOOP holds fn lock."""
        # (a) Controlled interleaving: thread 2 attempts force prune immediately after lower().compile() returns
        traces = [0]
        compile_done = threading.Event()
        prune_result: list[bool] = []

        @cdu.jax.jit
        def _val_fn(params, model_params, inputs, key):
            traces[0] += 1
            return inputs["x"] * 3.0 + model_params["w"]

        fake_model = types.SimpleNamespace(
            _model={"fn": _val_fn},
            _model_params=[{"w": cdu.jnp.asarray(1.0, dtype=cdu.jnp.float32)}],
            _inputs={"x": cdu.jnp.ones((4,), dtype=cdu.jnp.float32), "prev": {"p": cdu.jnp.zeros((4,), dtype=cdu.jnp.float32)}},
            _params={"seq": cdu.jnp.zeros((1, 4, 20), dtype=cdu.jnp.float32)},
            _args={},
            opt={"hard": 1.0, "soft": 0.0, "temp": 1.0, "dropout": False, "pssm_hard": True},
        )
        val_rt = types.SimpleNamespace(complex_model=fake_model, _complex_cache={70: (fake_model, ("sig",))})
        orig_mark = runtime_lifecycle.mark_model_fn_unpromoted

        def _signaling_mark(model, role):
            # Trace guard MUST STILL be active when mark_model_fn_unpromoted runs!
            self.assertTrue(runtime_lifecycle.is_bg_trace_active())
            compile_done.set()
            time.sleep(0.05)  # Give competing prune thread time to block on _STAGING_OP_COND
            return orig_mark(model, role)

        def _competing_pruner():
            compile_done.wait(timeout=5.0)
            prune_result.append(
                runtime_lifecycle.clear_jax_staging_caches(force=True, protected_runtimes=(val_rt,))
            )

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(runtime_lifecycle, "mark_model_fn_unpromoted", side_effect=_signaling_mark),
        ):
            t_prune = threading.Thread(target=_competing_pruner)
            t_prune.start()
            ok = runtime_lifecycle.precompile_af_model_fn(
                fake_model, role="fn", shape_key=("val_complex", "interleave_test"), cache_dir=tmp, blocking=True, cdu_mod=cdu
            )
            t_prune.join(timeout=5.0)

        self.assertTrue(ok)
        self.assertEqual(prune_result, [False], "Competing force-prune must see unpromoted flag once trace guard exits")
        call_inputs = dict(fake_model._inputs)
        call_inputs["opt"] = dict(fake_model.opt)
        out = fake_model._model["fn"](
            fake_model._params, fake_model._model_params[0], call_inputs, cdu.jax.random.PRNGKey(0)
        )
        out.block_until_ready()
        self.assertEqual(traces[0], 1, "Zero retracing under controlled interleaving")

        # (b) FREEBINDCRAFT_VAL_FORILOOP=1 holds canonical ('fn', shape_key) lock across outer jit__fori_predict compile
        from functions import val_scan
        from jax._src import compiler as _jax_compiler

        val_scan.install_validation_recycle_hooks(cdu_mod=cdu)
        lock_state = {"held": False, "saw_held_during_backend_compile": False, "lock_keys": []}
        orig_lock = runtime_lifecycle.compile_shape_lock
        orig_backend_compile = _jax_compiler.backend_compile_and_load

        @contextlib.contextmanager
        def _spy_lock(shape_key, **kw):
            lock_state["lock_keys"].append(shape_key)
            with orig_lock(shape_key, **kw) as acq:
                lock_state["held"] = True
                try:
                    yield acq
                finally:
                    lock_state["held"] = False

        def _spy_backend_compile(*a, **k):
            if lock_state["held"]:
                lock_state["saw_held_during_backend_compile"] = True
            return orig_backend_compile(*a, **k)

        @cdu.jax.jit
        def _inner_fn(params, mp, inp, key):
            prev_out = {"prev_pos": inp["prev"]["prev_pos"] + 1.0}
            return cdu.jnp.sum(prev_out["prev_pos"]), {"prev": prev_out}

        class _FakeForiModel:
            def __init__(self):
                self._args = {"recycle_mode": "last", "clear_prev": True, "use_initial_atom_pos": False}
                self.opt = {"num_recycles": 2}
                self._inputs = {"x": cdu.jnp.ones((2,), dtype=cdu.jnp.float32)}
                self._params = {"seq": cdu.jnp.zeros((2,), dtype=cdu.jnp.float32)}
                self._model = {"fn": _inner_fn}
                self._callbacks = {"model": {"loss": []}}
                self._key_i = 0

            def key(self):
                self._key_i += 1
                return cdu.jax.random.PRNGKey(self._key_i)

        m_fori = _FakeForiModel()
        canon_key = ("val_complex", "foriloop_lock_test")
        with (
            tempfile.TemporaryDirectory() as tmp_cache,
            patch.dict(os.environ, {"BINDCRAFT_WORKER_COUNT": "2", "FREEBINDCRAFT_VAL_FORILOOP": "1"}, clear=False),
            patch.object(runtime_lifecycle, "compile_shape_lock", side_effect=_spy_lock),
            patch.object(_jax_compiler, "backend_compile_and_load", side_effect=_spy_backend_compile),
            patch.object(cdu, "_build_initial_recycle_state", return_value=({"prev_pos": cdu.jnp.zeros((2,), dtype=cdu.jnp.float32)}, None)),
            patch.object(cdu, "_normalize_device_inputs", return_value=None),
            patch.object(cdu, "_can_use_val_foriloop", return_value=True),
            patch.object(cdu, "_lean_stopped_recycle_mode", return_value="off"),
            patch.object(cdu, "_all_loss_callbacks_prev_readonly", return_value=True),
        ):
            self.assertTrue(
                runtime_lifecycle.wrap_model_first_compile_lock(
                    m_fori, role="fn", shape_key=canon_key, cache_dir=tmp_cache, cdu_mod=cdu
                )
            )
            from colabdesign.af import design as _af_design
            aux = _af_design._af_design._recycle(m_fori, {"w": 1.0}, num_recycles=2, backprop=False)
            self.assertIsNotNone(aux)

        self.assertIn(("fn", canon_key), lock_state["lock_keys"])
        self.assertTrue(
            lock_state["saw_held_during_backend_compile"],
            "Canonical ('fn', shape_key) lock must stay held during jit__fori_predict backend compilation",
        )

    def test_item4_bg_prep_reeligible_after_lru_eviction(self):
        """Item 4: Length 65 -> evict 65 -> revisit 65 re-enables background prep cleanly."""
        val_rt = cdu.ValidationModelRuntime(max_cached_lengths=2)
        bg = runtime_lifecycle.BackgroundRuntimeCompiler(
            in_campaign_loop=True, backend="gpu", vram_gib=96.0, env={}, cdu_mod=cdu
        )
        compile_counts = {65: 0, 70: 0, 75: 0}

        def _submit_len(length: int) -> bool:
            key = runtime_lifecycle.build_val_complex_shape_key(
                self.pdb, "A", length, self.settings, False, cdu_mod=cdu
            )
            already_warm = bg.is_inflight(key) or (length in val_rt.complex_lengths)
            if already_warm:
                return False
            bg.reset_step1_gate()

            def _work():
                compile_counts[length] += 1
                return runtime_lifecycle.precompile_val_complex_background(
                    self.pdb, "A", length, self.settings, False,
                    validation_runtime=val_rt, shape_key=key, cdu_mod=cdu,
                )

            ok = bg.submit_after_step1(key, _work, use_compile_lock=False, force_resubmit=True)
            if ok:
                bg.notify_step1_complete(result=None)
                bg.wait_for_task(key, timeout=10.0)
            return ok

        try:
            with (
                patch.object(cdu, "mk_afdesign_model", side_effect=lambda **kw: mk_afdesign_model(model_names=[], **kw)),
                patch.object(runtime_lifecycle, "precompile_af_model_fn", return_value=True),
            ):
                # 1. Cold 65 compiles; immediate repeat 65 skips (still resident in LRU)
                self.assertTrue(_submit_len(65))
                self.assertIn(65, val_rt.complex_lengths)
                self.assertFalse(_submit_len(65))
                self.assertEqual(compile_counts[65], 1)

                # 2. Lengths 70 and 75 evict 65 from 2-slot LRU
                self.assertTrue(_submit_len(70))
                self.assertTrue(_submit_len(75))
                self.assertNotIn(65, val_rt.complex_lengths)

                # 3. Revisiting 65 MUST schedule and execute background prep again!
                self.assertTrue(_submit_len(65))
                self.assertIn(65, val_rt.complex_lengths)
                self.assertEqual(compile_counts[65], 2)
        finally:
            bg.close(wait=True)
            val_rt.invalidate(hard_reset=False)

    def test_item5_no_double_discount_packed_worker_vram_slice(self):
        """Item 5: Planner and worker both select 3 slots for 2 tmol workers on 141 GiB GPU with cap 0.85."""
        fake_dev = types.SimpleNamespace(
            memory_stats=lambda: {"bytes_limit": int(57.669 * (1024 ** 3)), "bytes_in_use": int(4.0 * (1024 ** 3))}
        )
        fake_jax = types.SimpleNamespace(devices=lambda: [fake_dev], default_backend=lambda: "gpu")
        fake_cdu = types.SimpleNamespace(jax=fake_jax)

        # 141 GiB = 144384 MiB
        with patch.object(runtime_lifecycle.subprocess, "check_output", return_value="144384\n"):
            # Coordinator (before XLA fraction): (141 * 0.85) / 2 = 59.925 GiB -> 3 slots
            coord_vram = runtime_lifecycle.probe_gpu_vram_gib(
                env={"BINDCRAFT_GPU_CO_TENANTS": "2"}, memory_cap=0.85
            )
            coord_slots = runtime_lifecycle.recommended_runtime_lru_slots(
                env={"BINDCRAFT_GPU_CO_TENANTS": "2"}, memory_cap=0.85
            )
            # Worker (with XLA_PYTHON_CLIENT_MEM_FRACTION=0.409 already per-worker): 141 * 0.409 = 57.669 GiB -> 3 slots
            worker_env = {
                "BINDCRAFT_GPU_CO_TENANTS": "2",
                "XLA_PYTHON_CLIENT_MEM_FRACTION": "0.409",
            }
            worker_vram = runtime_lifecycle.probe_gpu_vram_gib(
                cdu_mod=fake_cdu, env=worker_env, memory_cap=0.85
            )
            worker_slots = runtime_lifecycle.recommended_runtime_lru_slots(
                cdu_mod=fake_cdu, env=worker_env, memory_cap=0.85
            )
        self.assertAlmostEqual(coord_vram, 59.925, delta=0.1)
        self.assertAlmostEqual(worker_vram, 57.669, delta=0.1)
        self.assertEqual(coord_slots, 3)
        self.assertEqual(worker_slots, 3)

    def test_item6_driver_drops_val_model_refs_foreground_then_two_replacements(self):
        """Item 6: Driver clears complex/binder local refs so 2-slot LRU keeps at most 2 live validators."""
        import gc
        import weakref

        # Verify bindcraft.py clears local refs after release_outputs AND in per-trajectory finally
        src = (ROOT / "bindcraft.py").read_text(encoding="utf-8")
        self.assertGreaterEqual(src.count("complex_prediction_model = None"), 3)
        self.assertGreaterEqual(src.count("binder_prediction_model = None"), 3)

        # Simulate exact driver sequence: T1 foreground 65 (cleared at traj end), then T2 (70) & T3 (75)
        refs: list[weakref.ref] = []
        alive_at_alloc: list[int] = []

        def _mk_tracked(**kw):
            gc.collect()
            alive_at_alloc.append(sum(1 for r in refs if r() is not None))
            m = mk_afdesign_model(model_names=[], **kw)
            refs.append(weakref.ref(m))
            return m

        val_rt = cdu.ValidationModelRuntime(max_cached_lengths=2)
        with patch.object(cdu, "mk_afdesign_model", side_effect=_mk_tracked):
            # T1 foreground validation for len 65, followed by driver clearing local refs
            complex_prediction_model = val_rt.get_complex_model(self.pdb, "A", self.pdb, 65, self.settings, False)
            complex_prediction_model = None
            val_rt.release_outputs()

            # T2 prepares len 70 (e.g., bg prep on early-terminated traj)
            val_rt.get_complex_model(self.pdb, "A", self.pdb, 70, self.settings, False)
            val_rt.release_outputs()

            # T3 prepares len 75 -> MUST evict & free len 65 BEFORE constructing 75 (<= 2 live after!)
            val_rt.get_complex_model(self.pdb, "A", self.pdb, 75, self.settings, False)
            gc.collect()
            live_after = sum(1 for r in refs if r() is not None)

        self.assertEqual(alive_at_alloc, [0, 1, 1])
        self.assertEqual(live_after, 2)
        self.assertEqual(val_rt.complex_lengths, {70, 75})

    def test_item7_wait_all_returns_immediately_after_canceling_runnable_future(self):
        """Item 7: Canceling a runnable future retires it from _futures so wait_all() never hangs."""
        started_a = threading.Event()
        release_a = threading.Event()
        bg = runtime_lifecycle.BackgroundRuntimeCompiler(
            in_campaign_loop=True, backend="gpu", vram_gib=96.0, env={}
        )
        try:
            bg.submit_after_step1(
                ("run_a", 70),
                lambda: (started_a.set(), release_a.wait(timeout=5.0), True)[2],
                use_compile_lock=False,
            )
            bg.submit_after_step1(("run_b", 80), lambda: True, use_compile_lock=False)
            bg.notify_step1_complete(result=None)
            self.assertTrue(started_a.wait(timeout=5.0))
            self.assertTrue(bg.cancel_pending(("run_b", 80)))
            release_a.set()
            self.assertTrue(bg.drain_and_cancel(timeout=5.0))

            t0 = time.monotonic()
            bg.wait_all(timeout=1.0)
            elapsed = time.monotonic() - t0
            self.assertLess(elapsed, 0.05, f"wait_all() hung on canceled future ({elapsed:.3f}s)")
        finally:
            bg.close(wait=True)

    def test_iter5_v3_marker_rejects_and_unlinks_stale_v2_and_unverified_markers(self):
        """Iter 5 P1-1: v3 observer-verified schema rejects & auto-unlinks v2 and unverified v3 markers."""
        with tempfile.TemporaryDirectory() as tmp_cache:
            shape_key = ("val_complex", "cpu", "iter5_v3_schema")
            unrelated = Path(tmp_cache) / "jit_unrelated_worker_0001-cache"
            unrelated.write_bytes(b"other-worker")
            marker = runtime_lifecycle.disk_cache_shape_marker_path(shape_key, cache_dir=tmp_cache, cdu_mod=cdu)
            self.assertIsNotNone(marker)

            # Stale v2 marker referencing an existing unrelated file MUST be rejected and unlinked
            Path(marker).write_text(
                json.dumps({"version": 2, "artifacts": ["jit_unrelated_worker_0001-cache"]}),
                encoding="utf-8",
            )
            self.assertFalse(
                runtime_lifecycle.has_disk_cached_shape(shape_key, cache_dir=tmp_cache, cdu_mod=cdu)
            )
            self.assertFalse(os.path.exists(marker), "Stale v2 marker must be auto-unlinked")

            # v3 marker missing observer_verified=True MUST also be rejected and unlinked
            for unverified_payload in (
                {"version": 3, "artifacts": ["jit_unrelated_worker_0001-cache"]},
                {"version": 3, "observer_verified": False, "artifacts": ["jit_unrelated_worker_0001-cache"]},
            ):
                Path(marker).write_text(json.dumps(unverified_payload), encoding="utf-8")
                self.assertFalse(
                    runtime_lifecycle.has_disk_cached_shape(shape_key, cache_dir=tmp_cache, cdu_mod=cdu)
                )
                self.assertFalse(os.path.exists(marker))

            # Observer-verified v3 marker written via record_disk_cached_shape succeeds and persists schema
            own_art = Path(tmp_cache) / "jit_own_role-cache"
            own_art.write_bytes(b"own-hlo")
            written = runtime_lifecycle.record_disk_cached_shape(
                shape_key, artifacts=["jit_own_role-cache"], cache_dir=tmp_cache, cdu_mod=cdu
            )
            self.assertEqual(written, marker)
            meta = json.loads(Path(marker).read_text(encoding="utf-8"))
            self.assertEqual(meta["version"], 3)
            self.assertIs(meta["observer_verified"], True)
            self.assertEqual(meta["artifacts"], ["jit_own_role-cache"])
            self.assertTrue(
                runtime_lifecycle.has_disk_cached_shape(shape_key, cache_dir=tmp_cache, cdu_mod=cdu)
            )

    def test_iter5_design_grad_marker_never_satisfies_design_fn_and_metal_warmup_fails_honestly(self):
        """Iter 5 P1-2: grad_fn marker is distinct from fn marker; Metal warmup reports ok=False."""
        with tempfile.TemporaryDirectory() as tmp_cache:
            grad_art = Path(tmp_cache) / f"jit__model-{'a' * 64}-cache"
            grad_art.write_bytes(b"grad-exec")

            class _DummyCompiled:
                def compile(self):
                    return self

            class _DummyRoleFn:
                def __init__(self, emit_artifact: str | None):
                    self.__name__ = "_model"
                    self.emit_artifact = emit_artifact

                def lower(self, *args, **kwargs):
                    if self.emit_artifact:
                        obs = getattr(runtime_lifecycle._CACHE_OBSERVER_TLS, "active", None)
                        if obs is not None:
                            obs[1].requested.add(self.emit_artifact.removesuffix("-cache"))
                            obs[1].append(self.emit_artifact)
                    return _DummyCompiled()

            fake_design_model = types.SimpleNamespace(
                _model={
                    "grad_fn": _DummyRoleFn(grad_art.name),
                    "fn": _DummyRoleFn(None),  # Simulates fn failing to persist
                },
                _model_params=[{"w": cdu.jnp.asarray(1.0, dtype=cdu.jnp.float32)}],
                _inputs={"x": cdu.jnp.ones((4,), dtype=cdu.jnp.float32), "prev": {"p": cdu.jnp.zeros((4,), dtype=cdu.jnp.float32)}},
                _params={"seq": cdu.jnp.zeros((1, 4, 20), dtype=cdu.jnp.float32)},
                _args={},
                opt={"hard": 1.0, "soft": 0.0, "temp": 1.0, "dropout": False, "pssm_hard": True},
                _target_len=76,
            )

            shape_base = ("design", "gpu", 76, 65, True, 1)
            ok_grad = runtime_lifecycle.precompile_af_model_fn(
                fake_design_model,
                role="grad_fn",
                shape_key=shape_base,
                cache_dir=tmp_cache,
                blocking=True,
                require_persisted=True,
                cdu_mod=cdu,
            )
            ok_fn = runtime_lifecycle.precompile_af_model_fn(
                fake_design_model,
                role="fn",
                shape_key=shape_base,
                cache_dir=tmp_cache,
                blocking=True,
                require_persisted=True,
                cdu_mod=cdu,
            )
            self.assertTrue(ok_grad)
            self.assertFalse(ok_fn, "Persisted grad_fn marker must NEVER satisfy design_fn require_persisted=True")

            # Also verify end-to-end inside warmup_campaign_shapes
            target = {
                "starting_pdb": self.pdb,
                "chains": "A",
                "target_hotspot_residues": "44",
                "lengths": [65, 65],
            }
            with (
                patch.object(cdu.jax, "default_backend", return_value="gpu"),
                patch.object(cdu.TrajectoryDesignRuntime, "prepare", return_value=fake_design_model),
                patch.object(cdu.TrajectoryDesignRuntime, "invalidate", return_value=None),
                contextlib.redirect_stdout(io.StringIO()),
            ):
                res = runtime_lifecycle.warmup_campaign_shapes(
                    target_settings=target,
                    advanced_settings=self.settings,
                    include_design=True,
                    include_validation=False,
                    include_mpnn=False,
                    cache_dir=tmp_cache,
                    cdu_mod=cdu,
                )
            self.assertEqual(res["design_grad"], [65])
            self.assertEqual(res["design_fn"], [])
            self.assertIn("design_fn(0/1)", res["incomplete_roles"])
            self.assertFalse(res["ok"])


class TestCpuFusedParamLoaderAndThreadSafety(unittest.TestCase):
    def _build_synthetic_npz(self, path: Path, *, pre_fused: bool = False) -> dict[str, np.ndarray]:
        rng = np.random.default_rng(7)
        base = "alphafold/alphafold_iteration/evoformer/evoformer_iteration/triangle_multiplication_incoming"
        arrays = {
            "alphafold/alphafold_iteration/other//weights": rng.standard_normal((4, 3)).astype(np.float32),
        }
        if not pre_fused:
            arrays[f"{base}/center_layer_norm//scale"] = rng.standard_normal((6,)).astype(np.float32)
            arrays[f"{base}/layer_norm_input//scale"] = rng.standard_normal((6,)).astype(np.float32)
            for part in ("gate", "projection"):
                for side in ("left", "right"):
                    arrays[f"{base}/{side}_{part}//weights"] = rng.standard_normal((6, 4)).astype(np.float32)
                    arrays[f"{base}/{side}_{part}//bias"] = rng.standard_normal((4,)).astype(np.float32)
        else:
            arrays[f"{base}/center_norm//scale"] = rng.standard_normal((6,)).astype(np.float32)
            arrays[f"{base}/left_norm_input//scale"] = rng.standard_normal((6,)).astype(np.float32)
            for part in ("gate", "projection"):
                arrays[f"{base}/{part}//weights"] = rng.standard_normal((6, 8)).astype(np.float32)
                arrays[f"{base}/{part}//bias"] = rng.standard_normal((8,)).astype(np.float32)
        np.savez(path, **arrays)
        return arrays

    def test_cpu_numpy_fusion_matches_stock_flat_params_to_haiku(self):
        from colabdesign.af.alphafold.model import utils as af_utils

        with tempfile.TemporaryDirectory() as tmp:
            for pre_fused, fuse_flag in ((False, True), (False, None), (True, False)):
                npz_path = Path(tmp) / f"params_model_{pre_fused}_{fuse_flag}.npz"
                self._build_synthetic_npz(npz_path, pre_fused=pre_fused)
                with np.load(npz_path, allow_pickle=False) as loaded_ref:
                    ref_tree = af_utils.flat_params_to_haiku(loaded_ref, fuse=fuse_flag)
                with np.load(npz_path, allow_pickle=False) as loaded_cpu:
                    cpu_tree = runtime_lifecycle._flat_params_to_haiku_numpy(
                        loaded_cpu, fuse=fuse_flag, np_mod=np
                    )
                self.assertEqual(set(cpu_tree.keys()), set(ref_tree.keys()))
                for scope, sub in ref_tree.items():
                    self.assertEqual(set(cpu_tree[scope].keys()), set(sub.keys()))
                    for name, ref_arr in sub.items():
                        got = cpu_tree[scope][name]
                        self.assertIsInstance(got, np.ndarray)
                        np.testing.assert_array_equal(got, np.asarray(ref_arr))

    def test_cached_get_params_fuses_on_cpu_and_serializes_concurrent_threads(self):
        from colabdesign.af.alphafold.model import data as af_data

        orig_get_params = af_data.get_model_haiku_params
        orig_installed = cdu._RUNTIME_OPTS_INSTALLED
        cdu._SHARED_AF_PARAMS.clear()
        try:
            with tempfile.TemporaryDirectory() as tmp:
                params_dir = Path(tmp) / "params"
                params_dir.mkdir(parents=True)
                self._build_synthetic_npz(params_dir / "params_model_1_ptm.npz", pre_fused=False)

                # Reset hook cleanly so stock loader is captured
                if getattr(af_data.get_model_haiku_params, "_fbc_shared_cached", False):
                    # Restore real stock function from module if previously wrapped
                    pass
                cdu._RUNTIME_OPTS_INSTALLED = False

                # Ensure fresh wrap over stock function by calling _load_haiku_params_cpu_fused directly
                with patch.object(
                    cdu.jnp,
                    "concatenate",
                    side_effect=AssertionError("jnp.concatenate must not run during CPU-fused param load"),
                ):
                    loaded = runtime_lifecycle._load_haiku_params_cpu_fused(
                        "model_1_ptm",
                        tmp,
                        True,
                        jax_mod=cdu.jax,
                        np_mod=cdu.np,
                        dev=cdu.jax.devices()[0],
                    )
                self.assertIsNotNone(loaded)
                base = "alphafold/alphafold_iteration/evoformer/evoformer_iteration/triangle_multiplication_incoming"
                self.assertIn(f"{base}/gate", loaded)
                self.assertEqual(tuple(loaded[f"{base}/gate"]["weights"].shape), (6, 8))

                # Concurrent thread-safety check on _cached_get_params with slow loader
                load_calls = 0
                barrier = threading.Barrier(2)

                def slow_loader(model_name, data_dir=".", fuse=None):
                    nonlocal load_calls
                    load_calls += 1
                    time.sleep(0.05)
                    return {"w": cdu.jnp.ones((2, 2), dtype=cdu.jnp.float32)}

                af_data.get_model_haiku_params = slow_loader
                runtime_lifecycle.install_param_cache_hooks(cdu)
                results: list[object] = []

                def worker():
                    barrier.wait()
                    results.append(af_data.get_model_haiku_params("model_1_ptm", data_dir=tmp, fuse=True))

                threads = [threading.Thread(target=worker) for _ in range(2)]
                for t in threads:
                    t.start()
                for t in threads:
                    t.join(timeout=5.0)
                self.assertEqual(load_calls, 1)
                self.assertEqual(len(results), 2)
                self.assertIs(results[0], results[1])
        finally:
            cdu._SHARED_AF_PARAMS.clear()
            af_data.get_model_haiku_params = orig_get_params
            cdu._RUNTIME_OPTS_INSTALLED = orig_installed

    def test_preload_validation_af_params_loads_exact_validation_models_on_main_thread(self):
        from colabdesign.af.alphafold.model import data as af_data

        orig_get_params = af_data.get_model_haiku_params
        cdu._SHARED_AF_PARAMS.clear()
        calls: list[tuple[str, str, object, int]] = []
        main_tid = threading.get_ident()

        def tracking_loader(model_name, data_dir=".", fuse=None):
            calls.append((model_name, data_dir, fuse, threading.get_ident()))
            return {"w": cdu.jnp.ones((2, 2), dtype=cdu.jnp.float32)}

        try:
            af_data.get_model_haiku_params = tracking_loader
            count_mono = runtime_lifecycle.preload_validation_af_params(
                {"af_params_dir": "/tmp/fake_params"},
                False,
                cdu_mod=cdu,
            )
            self.assertEqual(count_mono, 2)
            self.assertEqual([c[0] for c in calls], ["model_1_ptm", "model_2_ptm"])
            self.assertTrue(all(c[2] is True and c[3] == main_tid for c in calls))

            # Repeat call must hit _SHARED_AF_PARAMS with zero extra loads
            count_mono_2 = runtime_lifecycle.preload_validation_af_params(
                {"af_params_dir": "/tmp/fake_params"},
                False,
                cdu_mod=cdu,
            )
            self.assertEqual(count_mono_2, 2)
            self.assertEqual(len(calls), 2)

            count_mm = runtime_lifecycle.preload_validation_af_params(
                {"af_params_dir": "/tmp/fake_params"},
                True,
                cdu_mod=cdu,
            )
            self.assertEqual(count_mm, 5)
            self.assertEqual(
                [c[0] for c in calls[2:]],
                [f"model_{k}_multimer_v3" for k in (1, 2, 3, 4, 5)],
            )
        finally:
            cdu._SHARED_AF_PARAMS.clear()
            af_data.get_model_haiku_params = orig_get_params

    def test_reentrant_and_decorated_custom_loaders_do_not_deadlock_or_bypass(self):
        import functools
        from colabdesign.af.alphafold.model import data as af_data

        orig_get_params = af_data.get_model_haiku_params
        cdu._SHARED_AF_PARAMS.clear()
        calls: list[str] = []

        @functools.wraps(orig_get_params)
        def reentrant_decorated_loader(model_name, data_dir=".", fuse=None):
            calls.append(model_name)
            if model_name == "outer_model":
                inner = af_data.get_model_haiku_params("inner_model", data_dir=data_dir, fuse=fuse)
                return {"w": inner["w"] + 1.0}
            return {"w": cdu.jnp.ones((2, 2), dtype=cdu.jnp.float32)}

        try:
            af_data.get_model_haiku_params = reentrant_decorated_loader
            runtime_lifecycle.install_param_cache_hooks(cdu)
            out = af_data.get_model_haiku_params("outer_model", data_dir="/tmp/nope", fuse=True)
            self.assertEqual(calls, ["outer_model", "inner_model"])
            self.assertAlmostEqual(float(out["w"][0, 0]), 2.0)
        finally:
            cdu._SHARED_AF_PARAMS.clear()
            af_data.get_model_haiku_params = orig_get_params


if __name__ == "__main__":
    unittest.main()
