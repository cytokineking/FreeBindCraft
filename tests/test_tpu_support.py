# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

from __future__ import annotations

import json
import sys
import os
import unittest
from unittest import mock
import bindcraft_stdlib as stdlib
from pathlib import Path
import tempfile
import numpy as np

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from functions import mol1_utils
from functions.mol1_tpu import cli as mol1_cli
from functions.mol1_tpu import scoring as mol1_scoring
from functions.mol1_tpu import weights as mol1_weights

class TestTpuEnv(unittest.TestCase):
    def setUp(self):
        self.tpu_env = stdlib.load_tpu_env()

    def test_single_chip_env_and_sanitization(self):
        self.assertEqual(
            self.tpu_env.single_chip_tpu_env("03"),
            {
                "TPU_VISIBLE_CHIPS": "3",
                "TPU_CHIPS_PER_HOST_BOUNDS": "1,1,1",
                "TPU_HOST_BOUNDS": "1,1,1",
            },
        )
        env = {
            "JAX_PLATFORMS": "tpu,cpu",
            "CUDA_VISIBLE_DEVICES": "0",
            "XLA_PYTHON_CLIENT_MEM_FRACTION": "0.85",
            "XLA_CLIENT_MEM_FRACTION": "0.85",
            "OPENMM_PLATFORM_ORDER": "CUDA",
            "TPU_PROCESS_BOUNDS": "2,2,1",
        }
        self.tpu_env.apply_single_chip_tpu_env(env, "tpu:2")
        self.assertEqual(env["JAX_PLATFORMS"], "tpu,cpu")
        self.assertEqual(env["TPU_VISIBLE_CHIPS"], "2")
        for key in ("CUDA_VISIBLE_DEVICES", "XLA_PYTHON_CLIENT_MEM_FRACTION", "XLA_CLIENT_MEM_FRACTION", "OPENMM_PLATFORM_ORDER", "TPU_PROCESS_BOUNDS"):
            self.assertNotIn(key, env)

class TestTpuXlaFlagsAndCoordinator(unittest.TestCase):
    def test_tpu_worker_planning_and_mol1_env(self):
        dw = stdlib.load_design_workers()
        mol1 = stdlib.load_mol1_utils()
        tpu_env_mod = dw._load_tpu_env()
        clean_env = {k: v for k, v in os.environ.items() if k not in ("JAX_PLATFORMS", "JAX_PLATFORM_NAME", "TPU_VISIBLE_CHIPS")}
        clean_env["TPU_ACCELERATOR_TYPE"] = "v5p-8"
        with (
            mock.patch.dict(os.environ, clean_env, clear=True),
            mock.patch.object(tpu_env_mod, "_local_tpu_chip_indices", return_value=[]),
        ):
            vis = dw.visible_design_gpus()
            self.assertEqual(vis, ["tpu:0", "tpu:1", "tpu:2", "tpu:3"])
            self.assertEqual(dw.selected_design_gpus("0,2"), ["tpu:0", "tpu:2"])
            self.assertEqual(dw.selected_design_gpus("tpu:2"), ["tpu:2"])
            plan = dw.plan_design_workers({"gpu_ids": "all", "workers_per_gpu": 1})
            self.assertEqual(len(plan), 4)
            self.assertTrue(all(w["platform"] == "tpu" for w in plan))
            self.assertTrue(all(w["memory_fraction"] is None for w in plan))
            mem_info = dw.apply_single_worker_memory_env({}, gpu_id="tpu:0")
            self.assertEqual(mem_info["platform"], "tpu")
            self.assertFalse(mem_info["applied"])

            cfg = mol1.Mol1Config(enabled=True)
            ok, cap, reason = mol1.can_score_mol1_inline(cfg, gpu_id="tpu:0")
            self.assertFalse(ok)
            self.assertIn("TPU", reason)
            sub_env = mol1._subprocess_env_for_gpu("tpu:3")
            self.assertEqual(sub_env["JAX_PLATFORMS"], "tpu")
            self.assertEqual(sub_env["TPU_VISIBLE_CHIPS"], "3")
            self.assertEqual(sub_env["TPU_CHIPS_PER_HOST_BOUNDS"], "1,1,1")
            self.assertNotIn("CUDA_VISIBLE_DEVICES", sub_env)

class TestTpuPolicyAndAsyncTmol(unittest.TestCase):
    def test_async_tmol_and_openmm_guard_on_tpu(self):
        from functions import pr_alternative_utils, relax_backends, tmol_utils, val_scan

        clean_env = {k: v for k, v in os.environ.items() if k not in ("JAX_PLATFORMS", "JAX_PLATFORM_NAME")}
        clean_env["TPU_ACCELERATOR_TYPE"] = "v6e-1"
        with (
            mock.patch.dict(os.environ, clean_env, clear=True),
            mock.patch.object(tmol_utils, "_is_tpu_backend", return_value=True),
        ):
            self.assertFalse(relax_backends.is_auto_omm_cuda_host(platform="linux"))
            self.assertTrue(tmol_utils.async_tmol_enabled(workers_per_gpu=1, mps_active=False))
            self.assertTrue(tmol_utils.async_tmol_cross_traj_enabled(workers_per_gpu=1, mps_active=False))
            self.assertEqual(tmol_utils._resolve_tmol_device(None), "cpu")
            self.assertEqual(tmol_utils._resolve_tmol_coalesce_max_poses({"device": "cpu"}), 4)
            self.assertFalse(tmol_utils._openmm_fallback_allowed(None))
            self.assertFalse(tmol_utils._openmm_fallback_allowed(True))
            # Centralized TPU refusal covers env-selected omm-cuda AND scoring_backend=openmm
            with mock.patch.dict(os.environ, {"BINDCRAFT_RELAX_BACKEND": "omm-cuda"}, clear=False):
                with self.assertRaises(ValueError):
                    relax_backends.resolve_runtime_relax_backends(scoring_backend="tmol")
            with self.assertRaises(ValueError):
                relax_backends.resolve_runtime_relax_backends(scoring_backend="openmm")

        # Live non-TPU JAX backend must override stale TPU env vars in tmol_utils (H2 fix)
        fake_cuda_jax = mock.MagicMock()
        fake_cuda_jax.default_backend.return_value = "gpu"
        with (
            mock.patch.dict(os.environ, clean_env, clear=True),
            mock.patch.dict("sys.modules", {"jax": fake_cuda_jax}),
        ):
            self.assertFalse(tmol_utils._is_tpu_backend())

        # C2 guard: missing OpenMM/PDBFixer raises RuntimeError instead of copying unrelaxed PDB
        with mock.patch.object(pr_alternative_utils, "_HAS_OPENMM", False):
            self.assertFalse(tmol_utils._openmm_fallback_allowed(True))
            with self.assertRaises(RuntimeError):
                pr_alternative_utils.openmm_relax("in.pdb", "out.pdb")
            with self.assertRaises(RuntimeError):
                pr_alternative_utils.openmm_relax_subprocess("in.pdb", "out.pdb")

        self.assertTrue(val_scan.val_single_trunk_scan_enabled(is_cuda=False, is_tpu=True))
        sig_on = val_scan.resolve_validation_policy_signature({}, backend="tpu", environ={})
        sig_off = val_scan.resolve_validation_policy_signature({}, backend="tpu", environ={"FREEBINDCRAFT_TPU_FAST_KERNELS": "0"})
        self.assertTrue(sig_on[0])
        self.assertFalse(sig_off[0])
        self.assertNotEqual(sig_on, sig_off)

    def test_pallas_tpu_plan_v5p_64mib_vmem_and_bchunk_cpu(self):
        import jax
        import jax.numpy as jnp
        import numpy as np
        from functions import pallas_tpu

        # Verify H4: v5p has 64 MiB VMEM per TensorCore (NOT 128 MiB), and unknown falls back conservatively
        v5p_vmem, v5p_mxu, _ = pallas_tpu._fallback_hw_from_label("TPU v5")
        self.assertEqual(v5p_vmem, 64 * 1024 * 1024)
        self.assertEqual(v5p_mxu, 128)
        unk_vmem, _, _ = pallas_tpu._fallback_hw_from_label("unknown_tpu")
        self.assertEqual(unk_vmem, 64 * 1024 * 1024)

        p_v5p = pallas_tpu.select_tpu_tri_attn_plan(320, 4, 32, 320, vmem_bytes=64 * 1024 * 1024, mxu_size=128, chip="TPU v5")
        self.assertEqual(p_v5p["mode"], "per_head_1pass")
        self.assertEqual(p_v5p["small_threshold"], 0)
        self.assertLessEqual(p_v5p["vmem_limit_bytes"], 56 * 1024 * 1024)
        p_v6e = pallas_tpu.select_tpu_tri_attn_plan(640, 4, 32, 640, vmem_bytes=128 * 1024 * 1024, mxu_size=256, chip="v6e")
        self.assertEqual(p_v6e["mode"], "all_h_1pass")
        self.assertEqual(p_v6e["block_q"], 256)

        q = jax.random.normal(jax.random.PRNGKey(0), (8, 4, 32, 24), jnp.bfloat16)
        k = jax.random.normal(jax.random.PRNGKey(1), (8, 4, 32, 24), jnp.bfloat16)
        v = jax.random.normal(jax.random.PRNGKey(2), (8, 4, 32, 24), jnp.bfloat16)
        tb = jax.random.normal(jax.random.PRNGKey(3), (4, 24, 24), jnp.bfloat16)
        sm = jnp.ones((8, 24), dtype=bool).at[6:].set(False)
        o, grads = jax.value_and_grad(
            lambda qq, kk, vv, bb: jnp.sum(pallas_tpu.tpu_triangle_attention_bhds(qq, kk, vv, bb, sm).astype(jnp.float32)),
            argnums=(0, 1, 2, 3),
        )(q, k, v, tb)
        self.assertTrue(np.isfinite(float(o)))
        self.assertTrue(all(bool(jnp.all(jnp.isfinite(g))) for g in grads))

class TestMol1TpuWeights(unittest.TestCase):
    def test_dequantize_int8_row_blocks_exact(self) -> None:
        codes = np.array([[10, -20, 30, 40], [5, -10, 15, -20], [1, 2, 3, 4]], dtype=np.int8)
        scales = np.array([[0.5, 0.25, 0.1, 2.0], [1.0, 2.0, 3.0, 4.0]], dtype=np.float32)
        # rows=3, row_blocks=2 -> g = ceil(3/2) = 2 -> rows 0,1 use scale[0], row 2 uses scale[1]
        out = mol1_weights._dequantize_int8(codes.tobytes(), (3, 4), scales)
        expected = np.vstack([
            codes[:2].astype(np.float32) * scales[0],
            codes[2:].astype(np.float32) * scales[1],
        ])
        np.testing.assert_allclose(out, expected, rtol=0.0, atol=1e-7)
        # M12: reject mismatched scale channel width (no silent broadcast)
        with self.assertRaises(ValueError):
            mol1_weights._dequantize_int8(codes.tobytes(), (3, 4), np.ones((2, 1), dtype=np.float32))

class TestMol1TpuScoring(unittest.TestCase):
    def test_has_clash_chain_pairs_rules(self) -> None:
        # Two chains with 3 atoms each
        atoms = [
            mol1_scoring.ScoreAtom(i, "A", "ALA", nm, nm[0], "ALA", 1, " ", False, 1)
            for i, nm in enumerate(("N", "CA", "C"))
        ] + [
            mol1_scoring.ScoreAtom(3 + i, "B", "ALA", nm, nm[0], "ALA", 1, " ", False, 1)
            for i, nm in enumerate(("N", "CA", "C"))
        ]
        chains = mol1_scoring.build_score_chains(atoms)
        self.assertEqual(len(chains), 2)
        self.assertTrue(all(c.polymer for c in chains))

        far = np.array(
            [[0, 0, 0], [1.5, 0, 0], [3.0, 0, 0], [10, 0, 0], [11.5, 0, 0], [13.0, 0, 0]],
            dtype=np.float32,
        )
        self.assertFalse(mol1_scoring.has_clash_chain_pairs(atoms, chains, far))

        # Two atom pairs < 1.1 A -> 2/3 > 0.5 -> clash
        clashing = np.array(
            [[0, 0, 0], [1.5, 0, 0], [3.0, 0, 0], [0.2, 0, 0], [1.6, 0, 0], [10.0, 0, 0]],
            dtype=np.float32,
        )
        self.assertTrue(mol1_scoring.has_clash_chain_pairs(atoms, chains, clashing))

        # Single polymer chain never clashes even with overlapping atoms
        self.assertFalse(mol1_scoring.has_clash_chain_pairs(atoms[:3], chains[:1], clashing[:3]))

        # M8: match native scores.cuh 3-decimal FP32 boundary (1.000 vs 2.100 A -> 1.0999999 < 1.1 -> clash)
        pair_atoms = [
            mol1_scoring.ScoreAtom(0, "A", "ALA", "CA", "C", "ALA", 1, " ", False, 1),
            mol1_scoring.ScoreAtom(1, "B", "ALA", "CA", "C", "ALA", 1, " ", False, 1),
        ]
        pair_chains = mol1_scoring.build_score_chains(pair_atoms)
        boundary = np.array([[1.0, 0.0, 0.0], [2.1, 0.0, 0.0]], dtype=np.float32)
        self.assertTrue(mol1_scoring.has_clash_chain_pairs(pair_atoms, pair_chains, boundary))

    def test_write_cif_and_summary_parsed_by_mol1_utils(self) -> None:
        # Build a minimal 2-chain (3 aa target + 3 aa binder) complex
        dense = 24
        n_tok = 6
        atoms = []
        for t in range(n_tok):
            ch = "A" if t < 3 else "B"
            seq = (t % 3) + 1
            for k, (nm, el) in enumerate((("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O"))):
                atoms.append(
                    mol1_scoring.ScoreAtom(t * dense + k, ch, "ALA", nm, el, "ALA", seq, " ", False, 1)
                )
        chains = mol1_scoring.build_score_chains(atoms)
        coords = np.zeros((n_tok * dense, 3), dtype=np.float32)
        for idx, a in enumerate(atoms):
            coords[a.slot] = [float(idx * 2.0), float((idx % 3) * 1.5), 0.0]
        plddt = np.full((n_tok * dense,), 91.25, dtype=np.float32)
        pae = np.full((n_tok, n_tok), 2.5, dtype=np.float32)
        tm_global = np.full((n_tok, n_tok), 0.85, dtype=np.float32)
        tm_chain = np.full((n_tok, n_tok), 0.82, dtype=np.float32)
        contact = np.full((n_tok, n_tok), 0.4, dtype=np.float32)
        asym = np.array([1, 1, 1, 2, 2, 2], dtype=np.int32)
        seq_mask = np.ones((n_tok,), dtype=np.float32)
        pred_mask = np.zeros((n_tok * dense,), dtype=np.float32)
        for a in atoms:
            pred_mask[a.slot] = 1.0

        layout, _tmg, _tmc = mol1_scoring.build_tm_tables(asym, seq_mask)
        frame_mask = np.ones((n_tok,), dtype=bool)
        sc = mol1_scoring.score_sample(
            coords=coords,
            plddt=plddt,
            pae=pae,
            tm_global=tm_global,
            tm_chain=tm_chain,
            contact_probs=contact,
            layout=layout,
            frame_mask=frame_mask,
            seq_mask=seq_mask,
            asym_global=asym,
            pred_atom_mask=pred_mask,
            atoms=atoms,
            chains=chains,
        )
        self.assertAlmostEqual(sc["ptm"], 0.85, places=5)
        self.assertAlmostEqual(sc["iptm"], 0.85, places=5)
        self.assertFalse(sc["has_clash"])
        self.assertAlmostEqual(sc["ranking_score"], 0.85, places=5)

        meta = {"batch.tokens": float(n_tok), "batch.dense": float(dense)}
        tensors = {
            "batch.asymId": asym,
            "batch.outputAsymId": asym,
            "batch.residueIndex": np.array([1, 2, 3, 1, 2, 3], dtype=np.int32),
        }
        with tempfile.TemporaryDirectory() as td:
            out_cif = Path(td) / "design_0.cif"
            order = mol1_scoring.write_structure(out_cif, coords, plddt, atoms, chains, [])
            mol1_scoring.write_confidences(
                out_cif,
                order,
                meta=meta,
                tensors=tensors,
                layout=layout,
                frame_mask=frame_mask,
                chain_names=["A", "B"],
                scores=sc,
            )
            parsed_chains = mol1_utils._parse_structure_chains(out_cif)
            self.assertEqual([(c.chain_id, c.sequence) for c in parsed_chains], [("A", "AAA"), ("B", "AAA")])
            metrics = mol1_utils.parse_mol1_prediction(
                out_cif,
                num_target_chains=1,
                n_samples=1,
                max_rmsd=2.5,
                rmsd=1.0,
            )
            self.assertEqual(metrics["Mol1_Status"], "ok")
            self.assertEqual(metrics["Mol1_Pose_Pass"], "1")
            self.assertEqual(metrics["Mol1_has_clash"], "0")
            self.assertAlmostEqual(float(metrics["Mol1_Interface_ipTM"]), 0.82, places=3)


class TestMol1TpuCli(unittest.TestCase):
    def test_resolve_job_seeds_honors_job_json_and_cli_override(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            job_path = Path(td) / "job.json"
            job_path.write_text(json.dumps({"name": "demo", "modelSeeds": [101, 202]}), encoding="utf-8")

            cfg_job = mol1_cli._parse_job_flags(["--model=mol1", f"--job={job_path}"])
            self.assertEqual(mol1_cli._resolve_job_seeds(cfg_job), [101, 202])

            cfg_seed = mol1_cli._parse_job_flags(["--model=mol1", f"--job={job_path}", "--seed=7"])
            self.assertEqual(mol1_cli._resolve_job_seeds(cfg_seed), [7])

            cfg_default_seed_explicit = mol1_cli._parse_job_flags(["--model=mol1", f"--job={job_path}", "--seed=42"])
            self.assertEqual(mol1_cli._resolve_job_seeds(cfg_default_seed_explicit), [42])

            cfg_seeds = mol1_cli._parse_job_flags(["--model=mol1", f"--job={job_path}", "--seeds=9,11"])
            self.assertEqual(mol1_cli._resolve_job_seeds(cfg_seeds), [9, 11])

            cfg_default = mol1_cli._parse_job_flags(["--model=mol1", "--sequence=AAA"])
            self.assertEqual(mol1_cli._resolve_job_seeds(cfg_default), [int(cfg_default["seed"])])


class TestMol1TpuDeepMsaChunking(unittest.TestCase):
    def test_msa_cutoff_bucketing_and_prepare_inputs_shape_stability(self) -> None:
        from functions.mol1_tpu import model as mol1_model

        with mock.patch.dict(os.environ, {}, clear=False):
            os.environ.pop("FREEBINDCRAFT_MOL1_TPU_MAX_MSA", None)
            # Matches upstream colabfold-cuda trunk.cuh: default numMsa>=1024 samples full pool; <1024 caps.
            self.assertEqual(mol1_model._effective_msa_cutoff(4359, 1024), 4359)
            self.assertEqual(mol1_model._effective_msa_cutoff(4359, 512), 512)
            self.assertEqual(mol1_model._effective_msa_cutoff(1, 1024), 1)
            with mock.patch.dict(os.environ, {"FREEBINDCRAFT_MOL1_TPU_MAX_MSA": "1024"}):
                self.assertEqual(mol1_model._effective_msa_cutoff(4359, 1024), 1024)
                self.assertEqual(mol1_model._effective_msa_cutoff(4359, 512), 512)

        for raw, expected in (
            (1, 1), (2, 64), (64, 64), (65, 128), (128, 128), (129, 256),
            (512, 512), (987, 1024), (1024, 1024), (4359, 4608), (4608, 4608),
        ):
            got = mol1_model._bucket_msa_depth(raw)
            self.assertEqual(got, expected)
            if got >= mol1_model._MSA_CHUNK_SIZE:
                self.assertEqual(got % mol1_model._MSA_CHUNK_SIZE, 0)

        t_len, d_len, s_len, pool_rows = 6, 24, 1, 4359
        rng = np.random.default_rng(7)
        codes = rng.integers(0, 22, size=(pool_rows, t_len), dtype=np.int32)
        dels = rng.integers(0, 10, size=(pool_rows, t_len), dtype=np.int32)
        masks = np.ones((pool_rows, t_len), dtype=np.int32)
        packed = codes | (dels << 8) | (masks << 16)

        def _make_featurised(p_rows: int, num_msa: int) -> tuple[dict[str, float], dict[str, np.ndarray]]:
            meta = {
                "batch.tokens": float(t_len),
                "batch.dense": float(d_len),
                "batch.subsets": float(s_len),
                "batch.sequences": float(p_rows),
                "batch.numMsa": float(num_msa),
                "template.passes": 0.0,
            }
            tensors = {
                "batch.msaPacked": packed[:p_rows].copy(),
                "batch.aatype": np.zeros((t_len,), dtype=np.int32),
                "batch.profile": np.zeros((t_len, 31), dtype=np.float32),
                "batch.deletionMean": np.zeros((t_len,), dtype=np.float32),
                "batch.seqMask": np.ones((t_len,), dtype=np.float32),
                "batch.features.residueIndex": np.arange(t_len, dtype=np.int32),
                "batch.features.tokenIndex": np.arange(t_len, dtype=np.int32),
                "batch.features.asymId": np.ones((t_len,), dtype=np.int32),
                "batch.features.entityId": np.ones((t_len,), dtype=np.int32),
                "batch.features.symId": np.ones((t_len,), dtype=np.int32),
                "batch.refPos": np.zeros((t_len * d_len, 3), dtype=np.float32),
                "batch.refMask": np.ones((t_len * d_len,), dtype=np.float32),
                "batch.refElement": np.zeros((t_len * d_len,), dtype=np.int32),
                "batch.refCharge": np.zeros((t_len * d_len,), dtype=np.float32),
                "batch.refAtomNameChars": np.zeros((t_len * d_len, 4), dtype=np.int32),
                "batch.refSpaceUid": np.zeros((t_len * d_len,), dtype=np.float32),
                "batch.predDenseAtomMask": np.ones((t_len * d_len,), dtype=np.float32),
                "batch.tokenAtomsToQueries.indices": np.zeros((s_len, 32), dtype=np.int32),
                "batch.tokenAtomsToQueries.mask": np.zeros((s_len, 32), dtype=np.float32),
                "batch.queriesToKeys.indices": np.zeros((s_len, 128), dtype=np.int32),
                "batch.queriesToKeys.mask": np.zeros((s_len, 128), dtype=np.float32),
                "batch.queriesToTokenAtoms.indices": np.zeros((t_len, d_len), dtype=np.int32),
                "batch.queriesToTokenAtoms.mask": np.zeros((t_len, d_len), dtype=np.float32),
                "batch.tokensToQueries.indices": np.zeros((s_len, 32), dtype=np.int32),
                "batch.tokensToQueries.mask": np.zeros((s_len, 32), dtype=np.float32),
                "batch.tokensToKeys.indices": np.zeros((s_len, 128), dtype=np.int32),
                "batch.tokensToKeys.mask": np.zeros((s_len, 128), dtype=np.float32),
                "batch.tokenAtomsToPseudoBeta.indices": np.zeros((t_len,), dtype=np.int32),
                "batch.tokenAtomsToPseudoBeta.mask": np.ones((t_len,), dtype=np.float32),
            }
            return meta, tensors

        with mock.patch.dict(os.environ, {}, clear=False):
            os.environ.pop("FREEBINDCRAFT_MOL1_TPU_MAX_MSA", None)
            meta_deep, ten_deep = _make_featurised(pool_rows, 1024)
            shapes = set()
            for sd in (101, 202, 303):
                inp = mol1_model.prepare_mol1_inputs(meta_deep, ten_deep, seed=sd, n_passes=20)
                shapes.add(inp["msa_code"].shape)
                self.assertEqual(str(inp["msa_code"].dtype), "uint8")
                self.assertEqual(str(inp["msa_del"].dtype), "uint8")
                self.assertEqual(str(inp["msa_mask"].dtype), "bool")
            self.assertEqual(shapes, {(20, 4608, t_len)})

            meta_cap, ten_cap = _make_featurised(pool_rows, 512)
            inp_cap = mol1_model.prepare_mol1_inputs(meta_cap, ten_cap, seed=101, n_passes=20)
            self.assertEqual(inp_cap["msa_code"].shape, (20, 512, t_len))

            meta_nomsa, ten_nomsa = _make_featurised(1, 1024)
            inp_nomsa = mol1_model.prepare_mol1_inputs(meta_nomsa, ten_nomsa, seed=101, n_passes=20)
            self.assertEqual(inp_nomsa["msa_code"].shape, (20, 1, t_len))

    def test_chunked_msa_embed_and_stack_matches_unchunked_exact(self) -> None:
        import jax
        import jax.numpy as jnp
        from functions.mol1_tpu import model as mol1_model

        rng = np.random.default_rng(123)
        n_blk, t_len, c_msa, c_pair, c_outer = 4, 8, 32, 16, 4
        s_live, s_pad = 29, 64

        def _w(shape, dtype):
            return jnp.asarray(rng.normal(0.0, 0.15, size=shape), dtype=dtype)

        def _ones(shape, dtype):
            return jnp.ones(shape, dtype=dtype)

        def _zeros(shape, dtype):
            return jnp.zeros(shape, dtype=dtype)

        def _build_msa_weights(dt):
            def _tri():
                return {
                    "ln_s": _ones((n_blk, c_pair), jnp.float32),
                    "ln_b": _zeros((n_blk, c_pair), jnp.float32),
                    "pg_w": _w((n_blk, c_pair, 4 * c_pair), dt),
                    "cn_s": _ones((n_blk, c_pair), jnp.float32),
                    "cn_b": _zeros((n_blk, c_pair), jnp.float32),
                    "out_w": _w((n_blk, c_pair, c_pair), dt),
                    "g_w": _w((n_blk, c_pair, c_pair), dt),
                }

            def _attn():
                return {
                    "ln_s": _ones((n_blk, c_pair), jnp.float32),
                    "ln_b": _zeros((n_blk, c_pair), jnp.float32),
                    "bias_w": _w((n_blk, c_pair, 2), dt),
                    "qkvg_w": _w((n_blk, c_pair, 4 * 2 * 4), dt),
                    "out_w": _w((n_blk, 2 * 4, c_pair), dt),
                }

            return {
                "tri_outgoing": _tri(),
                "tri_incoming": _tri(),
                "attn1": _attn(),
                "attn2": _attn(),
                "pair_tr": {
                    "ln_s": _ones((n_blk, c_pair), jnp.float32),
                    "ln_b": _zeros((n_blk, c_pair), jnp.float32),
                    "w1": _w((n_blk, c_pair, 4 * c_pair), dt),
                    "w2": _w((n_blk, 2 * c_pair, c_pair), dt),
                },
                "opm_ln_s": _ones((n_blk, c_msa), jnp.float32),
                "opm_ln_b": _zeros((n_blk, c_msa), jnp.float32),
                "opm_lw": _w((n_blk, c_msa, c_outer), dt),
                "opm_rw": _w((n_blk, c_msa, c_outer), dt),
                "opm_ow": _w((n_blk, c_outer, c_outer, c_pair), dt),
                "opm_ob": _w((n_blk, c_pair), jnp.float32),
                "ma_s": _ones((n_blk, c_msa), jnp.float32),
                "ma_b": _zeros((n_blk, c_msa), jnp.float32),
                "mp_s": _ones((n_blk, c_pair), jnp.float32),
                "mp_b": _zeros((n_blk, c_pair), jnp.float32),
                "mp_w": _w((n_blk, c_pair, 8), dt),
                "mv_w": _w((n_blk, c_msa, 8, 8), dt),
                "mg_w": _w((n_blk, c_msa, 64), dt),
                "mo_w": _w((n_blk, 64, c_msa), dt),
                "mt_s": _ones((n_blk, c_msa), jnp.float32),
                "mt_b": _zeros((n_blk, c_msa), jnp.float32),
                "mt_w1": _w((n_blk, c_msa, 4 * c_msa), dt),
                "mt_w2": _w((n_blk, 2 * c_msa, c_msa), dt),
            }

        code_live = rng.integers(0, 22, size=(s_live, t_len), dtype=np.uint8)
        del_live = rng.integers(0, 12, size=(s_live, t_len), dtype=np.uint8)
        mask_live = np.ones((s_live, t_len), dtype=np.bool_)
        mask_live[5:, -1] = False  # partial gap column

        code_pad = np.zeros((s_pad, t_len), dtype=np.uint8)
        del_pad = np.zeros((s_pad, t_len), dtype=np.uint8)
        mask_pad = np.zeros((s_pad, t_len), dtype=np.bool_)
        code_pad[:s_live] = code_live
        del_pad[:s_live] = del_live
        mask_pad[:s_live] = mask_live

        pair_mask = jnp.ones((t_len, t_len), dtype=jnp.float32)

        for dt, atol, rtol in ((jnp.float32, 1e-5, 0.0), (jnp.bfloat16, 2e-2, 2e-2)):
            mw = _build_msa_weights(dt)
            msa_w = _w((34, c_msa), dt)
            msa_tf = _w((t_len, c_msa), jnp.float32)
            pair_init = _w((t_len, t_len, c_pair), dt)

            def _run(c_in, d_in, m_in, csz):
                msa_e = mol1_model._embed_msa_slice(c_in, d_in, m_in, msa_w, msa_tf, dt, chunk_size=csz)
                return mol1_model._msa_stack(msa_e, pair_init, m_in, pair_mask, mw, chunk_size=csz)

            ref = jax.jit(_run, static_argnums=(3,))(
                jnp.asarray(code_live, dtype=jnp.int32),
                jnp.asarray(del_live, dtype=jnp.float32),
                jnp.asarray(mask_live, dtype=jnp.float32),
                1024,
            )
            chunked_unpadded = jax.jit(_run, static_argnums=(3,))(
                jnp.asarray(code_live, dtype=jnp.uint8),
                jnp.asarray(del_live, dtype=jnp.uint8),
                jnp.asarray(mask_live, dtype=jnp.bool_),
                8,
            )
            chunked_padded = jax.jit(_run, static_argnums=(3,))(
                jnp.asarray(code_pad, dtype=jnp.uint8),
                jnp.asarray(del_pad, dtype=jnp.uint8),
                jnp.asarray(mask_pad, dtype=jnp.bool_),
                8,
            )
            ref_np = np.asarray(ref, np.float32)
            cu_np = np.asarray(chunked_unpadded, np.float32)
            cp_np = np.asarray(chunked_padded, np.float32)
            np.testing.assert_array_equal(cp_np, cu_np)
            np.testing.assert_allclose(cu_np, ref_np, atol=atol, rtol=rtol)
            cos = float(np.dot(cu_np.ravel(), ref_np.ravel()) / (np.linalg.norm(cu_np) * np.linalg.norm(ref_np)))
            self.assertGreater(cos, 0.99995)

if __name__ == "__main__":
    unittest.main()
