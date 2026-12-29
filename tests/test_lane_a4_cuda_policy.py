# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

from __future__ import annotations

from pathlib import Path
import copy
import os
import sys
import types
import unittest
from unittest.mock import patch
import haiku as hk
import jax
import jax.numpy as jnp
import numpy as np
import ml_collections

_TEST_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_TEST_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_TEST_REPO_ROOT))

from functions import af2_weights_bf16, colabdesign_utils as cdu, contracts, cuda_batched_val as cbv, cuda_mempool, cuda_policy, cuda_utils
from tests.test_cuda_kernels import _cos_sim, _make_mock_cueq_primitives, _restore_cuda_patch_state, _snapshot_cuda_patch_state
from colabdesign.af import design as af_design
from colabdesign.af.alphafold.common import residue_constants
from colabdesign.shared.utils import Key

def _rel_l2(a, b) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    return float(np.linalg.norm(af - bf) / (np.linalg.norm(bf) + 1e-12))

class _ToyValAF2Model(af_design._af_design):
    """Minimal ColabDesign-shaped JAX AF2 stub supporting serial + vmap OOM ladder testing."""

    def __init__(self, *, binder_len: int = 10, num_recycles: int = 1):
        self.protocol = "hallucination"
        self._target_len = 0
        self._binder_len = int(binder_len)
        self._len = int(binder_len)
        self._num = 1
        self._lengths = [self._binder_len]
        self._fbc_padded_validation = False
        self._fbc_cuda_validation_only = True
        self._cfg = {"model": {"global_config": {"fbc_val_only": True}}}
        self._args = {
            "recycle_mode": "last", "clear_prev": True, "use_dgram": False,
            "use_initial_guess": False, "use_initial_atom_pos": False, "use_templates": False,
            "use_mlm": False, "use_multimer": False, "debug": False, "redesign": False,
            "realign": True, "shuffle_first": False, "alphabet_size": 20,
            "copies": 1, "repeat": False, "homooligomer": False,
        }
        self.opt = {"num_recycles": int(num_recycles), "num_models": 1, "sample_models": False, "hard": 1.0, "soft": 0.0, "temp": 1.0, "dropout": False, "pssm_hard": True}
        self._callbacks = {"model": {"pre": [], "post": [], "loss": []}, "design": {"pre": [], "post": []}}
        self._params = {"seq": np.zeros((1, self._binder_len, 20), dtype=np.float32)}
        self._inputs = {"residue_index": np.arange(self._binder_len, dtype=np.int32), "seq_mask": np.ones((self._binder_len,), dtype=np.float32), "bias": np.zeros((self._binder_len, 20), dtype=np.float32), "extra_msa_mask": np.zeros((1, self._binder_len), dtype=np.float32), "batch": None}
        self._model_names = ["model_1_ptm"]
        self._model_params = [{"model_id": jnp.int32(0), "scale": jnp.float32(0.85)}]
        self.key = Key(seed=1234).get
        L = self._binder_len

        def _core_prev(params, model_params, inputs, key):
            k_noise = (jax.random.uniform(Key(key=key).get(), shape=(), dtype=jnp.float32) - 0.5) * 1e-4
            seq_sig = jnp.mean(params["seq"][0] * jnp.arange(1, 21, dtype=jnp.float32)[None, :]) * 0.05
            prev = inputs["prev"]
            return {
                "prev_msa_first_row": prev["prev_msa_first_row"].astype(jnp.float32) * 0.98 + (seq_sig + k_noise) * 0.01,
                "prev_pair": prev["prev_pair"].astype(jnp.float32) * 0.98 + (seq_sig + k_noise) * 0.005,
                "prev_pos": jnp.zeros((L, 37, 3), dtype=jnp.float32) + seq_sig,
            }

        def _core_full(params, model_params, inputs, key):
            new_prev = _core_prev(params, model_params, inputs, key)
            seq_sig = jnp.mean(params["seq"][0] * jnp.arange(1, 21, dtype=jnp.float32)[None, :]) * 0.05
            plddt = jnp.clip(jnp.full((L,), model_params["scale"] + seq_sig * 1e-2, dtype=jnp.float32), 0.0, 1.0)
            loss = jnp.float32(1.0) - jnp.mean(plddt)
            aux = {
                "atom_positions": new_prev["prev_pos"],
                "atom_mask": jnp.ones((L, 37), dtype=jnp.float32),
                "residue_index": inputs["residue_index"],
                "aatype": jnp.argmax(params["seq"][0], axis=-1).astype(jnp.int32),
                "plddt": plddt,
                "pae": jnp.full((L, L), 4.0, dtype=jnp.float32),
                "ptm": jnp.float32(0.80),
                "i_ptm": jnp.float32(0.82),
                "seq": {"pseudo": params["seq"], "hard": params["seq"], "logits": params["seq"]},
                "prev": new_prev,
                "losses": {"plddt": loss, "pae": jnp.float32(4.0 / 31.0)},
            }
            return loss, aux

        self._model = {"prev_fn": jax.jit(_core_prev), "fn": jax.jit(_core_full), "_fbc_prev_fn_compiled": False}

    def set_seq(self, seq=None, **kwargs):
        cap_seq_len = int(self._params["seq"].shape[1])
        one_hot = np.zeros((1, cap_seq_len, 20), dtype=np.float32)
        if isinstance(seq, str):
            for i, ch in enumerate(seq[:cap_seq_len]):
                idx = residue_constants.restype_order.get(ch, -1)
                if 0 <= idx < 20:
                    one_hot[0, i, idx] = 1.0
        self._params["seq"] = one_hot
        self._inputs["bias"] = np.zeros((cap_seq_len, 20), dtype=np.float32)

GIB = 1 << 30

class TestLaneA4VramTierTables(unittest.TestCase):
    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()

    def tearDown(self):
        _restore_cuda_patch_state(self._snap)

    def test_all_sku_vram_tiers_gradient_and_forward_caps(self):
        # (sku_label, effective_vram_gib, expected_grad_cap, expected_val_cap)
        sku_cases = (
            ("unknown_zero", 0.0, 384, 384),
            ("negative", -4.0, 384, 384),
            ("nan", float("nan"), 384, 384),
            ("tiny_8gib", 8.0, 384, 384),
            # 16 GB RTX A4000 (0.68-0.85 BFC -> ~10.6-13.6 GiB; 10.5..14.5 -> 448 grad, 640 val)
            ("below_16gb_threshold", 10.4, 384, 640),
            ("a4000_16gb_prod_tmol_085", 10.64, 448, 640),
            ("a4000_16gb_070", 10.9, 448, 640),
            ("a4000_16gb_075", 12.0, 448, 640),
            ("a4000_16gb_085", 13.6, 448, 640),
            # 24 GB tight (14.5..16.9 GiB -> 512 grad) & 24 GB RTX 4090 (17.0..21.9 GiB -> 640 grad, 1024 val)
            ("rtx4090_24gb_tight_edge", 14.5, 512, 640),
            ("rtx4090_24gb_tight_16", 16.0, 512, 1024),
            ("rtx4090_24gb_070", 16.5, 512, 1024),
            ("rtx4090_24gb_floor_17", 17.0, 640, 1024),
            ("rtx4090_24gb_prod_tmol_085", 17.31, 640, 1024),
            ("rtx4090_24gb_075", 18.0, 640, 1024),
            ("rtx4090_24gb_085", 20.4, 640, 1024),
            ("rtx4090_24gb_upper_edge", 21.9, 640, 1024),
            # 32 GB RTX 5090 (22.0..34.4 GiB -> 768 grad; 30 GiB/896 tier held pending floor qualification)
            ("gpu_32gb_070", 22.4, 768, 1024),
            ("rtx5090_32gb_prod_tmol_085", 24.02, 768, 1024),
            ("rtx5090_32gb_085_raw", 27.1, 768, 1024),
            ("gpu_32gb_upper_edge", 29.9, 768, 1280),
            # 48 GB L40 / L40S / RTX 6000 Ada (34.5..41.9 -> 960 grad, 1280 val; <34.5 stays 768)
            ("l40s_48gb_ecc_070", 31.5, 768, 1280),
            ("l40_48gb_070", 33.6, 768, 1280),
            ("l40s_48gb_ecc_prod_tmol_085", 34.89, 960, 1280),
            ("l40_48gb_075", 36.0, 960, 1280),
            ("l40_48gb_085", 40.8, 960, 1280),
            ("l40_48gb_upper_edge", 41.9, 960, 1280),
            # 80 GB H100 / A100 (0.70-0.85 BFC -> ~55.4-67.7 GiB; stays at 1024 grad!)
            ("gpu_64gb_edge", 42.0, 1024, 1280),
            ("h100_80gb_070", 55.4, 1024, 1536),
            ("h100_80gb_075", 60.0, 1024, 1536),
            ("h100_80gb_085_tmol", 65.4, 1024, 1536),
            ("h100_80gb_085_raw_phys", 67.7, 1024, 1536),
            ("below_96gb_threshold", 67.99, 1024, 1536),
            # 96 GB RTX PRO 6000 / 141 GB H200 / 180 GB B200 (>= 68.0 GiB -> 1280 grad, 2048 val!)
            ("rtx6000pro_96gb_threshold", 68.0, 1280, 2048),
            ("rtx6000pro_96gb_075", 72.0, 1280, 2048),
            ("rtx6000pro_96gb_085_tmol", 78.3, 1280, 2048),
            ("rtx6000pro_96gb_085_raw", 81.6, 1280, 2048),
            ("h200_141gb_075", 105.75, 1280, 2048),
            ("b200_180gb_085", 153.0, 1280, 2048),
        )
        clean_env: dict[str, str] = {}
        for label, vram, exp_grad, exp_val in sku_cases:
            with self.subTest(sku=label, vram=vram):
                self.assertEqual(cuda_policy.recommended_unchunked_max_len(vram, validation_only=False), exp_grad)
                self.assertEqual(cuda_policy.recommended_unchunked_max_len(vram, validation_only=True), exp_val)
                self.assertEqual(cuda_utils._recommended_unchunked_max_len(vram, validation_only=False), exp_grad)
                self.assertEqual(cuda_utils._recommended_unchunked_max_len(vram, validation_only=True), exp_val)
                self.assertEqual(
                    cuda_policy.cuda_subbatch_threshold(effective_vram_gib=vram, validation_only=False, environ=clean_env),
                    exp_grad,
                )
                self.assertEqual(
                    cuda_policy.cuda_subbatch_threshold(effective_vram_gib=vram, validation_only=True, environ=clean_env),
                    exp_val,
                )
                if vram == vram:  # not NaN
                    self.assertEqual(contracts.recommended_cuda_unchunked_max_len(vram), exp_grad)

class TestLaneA4Iteration2CouncilFixes(unittest.TestCase):
    """Regression tests for all 5 Gate 2 Seat 1 council findings."""

    def setUp(self):
        self._snap = _snapshot_cuda_patch_state()

    def tearDown(self):
        _restore_cuda_patch_state(self._snap)

    def test_p1_4_invalid_xla_fraction_and_low_memory_free_never_fail_open(self):
        """Reject NaN/Inf/out-of-range XLA_PYTHON_CLIENT_MEM_FRACTION and bound fallback by live memory.free."""
        # 1. Mocked 96 GiB card + XLA_PYTHON_CLIENT_MEM_FRACTION=nan + 4 co-tenants ->
        #    MUST apply default 0.75 discount AND /4 co-tenant division -> 18.0 GiB (caps 512/1024, NEVER 1280/2048!)
        for bad_frac in ("nan", "NaN", "inf", "-inf", "0", "-0.5", "1.5", "bogus"):
            with self.subTest(bad_frac=bad_frac):
                with (
                    patch.object(cuda_utils, "_is_cuda_backend", return_value=False),
                    patch.object(cuda_utils.subprocess, "check_output", return_value="98304, 98304\n"),
                    patch.dict(
                        os.environ,
                        {
                            "XLA_PYTHON_CLIENT_MEM_FRACTION": bad_frac,
                            "XLA_CLIENT_MEM_FRACTION": "",
                            "XLA_PYTHON_CLIENT_PREALLOCATE": "true",
                            "XLA_PYTHON_CLIENT_ALLOCATOR": "",
                            "BINDCRAFT_GPU_CO_TENANTS": "4",
                        },
                        clear=False,
                    ),
                ):
                    eff = cuda_utils._effective_gpu_vram_gib()
                    self.assertAlmostEqual(eff, 18.0, places=3)
                    # Multi-worker packing (BINDCRAFT_GPU_CO_TENANTS=4) suppresses expanded tiers to legacy 512
                    self.assertEqual(cuda_policy.recommended_unchunked_max_len(eff, validation_only=False), 512)
                    self.assertEqual(cuda_policy.recommended_unchunked_max_len(eff, validation_only=True), 1024)

        # 2. Foreign process occupies 76 GiB of a 96 GiB card (only 20 GiB free = 20480 MiB):
        #    even under valid 0.85 fraction, platform allocator, or PREALLOCATE=false, fallback MUST bound to 20.0 GiB!
        for mode_label, extra_env in (
            ("explicit_085", {"XLA_PYTHON_CLIENT_MEM_FRACTION": "0.85", "XLA_PYTHON_CLIENT_PREALLOCATE": "true", "XLA_PYTHON_CLIENT_ALLOCATOR": ""}),
            ("platform_alloc", {"XLA_PYTHON_CLIENT_MEM_FRACTION": "", "XLA_PYTHON_CLIENT_PREALLOCATE": "true", "XLA_PYTHON_CLIENT_ALLOCATOR": "platform"}),
            ("prealloc_false", {"XLA_PYTHON_CLIENT_MEM_FRACTION": "", "XLA_PYTHON_CLIENT_PREALLOCATE": "false", "XLA_PYTHON_CLIENT_ALLOCATOR": ""}),
        ):
            with self.subTest(mode=mode_label):
                seen_cmds: list[list[str]] = []

                def _fake_smi(cmd, **_kw):
                    seen_cmds.append(cmd)
                    return "98304, 20480\n"

                with (
                    patch.object(cuda_utils, "_is_cuda_backend", return_value=False),
                    patch.object(cuda_utils.subprocess, "check_output", side_effect=_fake_smi),
                    patch.dict(
                        os.environ,
                        {
                            **extra_env,
                            "XLA_CLIENT_MEM_FRACTION": "",
                            "BINDCRAFT_GPU_CO_TENANTS": "",
                            "BINDCRAFT_WORKERS_PER_GPU": "",
                        },
                        clear=False,
                    ),
                ):
                    eff = cuda_utils._effective_gpu_vram_gib()
                    self.assertIn("--query-gpu=memory.total,memory.free", seen_cmds[-1])
                    self.assertAlmostEqual(eff, 20.0, places=3)
                    self.assertEqual(cuda_policy.recommended_unchunked_max_len(eff, validation_only=False), 640)
                    self.assertEqual(cuda_policy.recommended_unchunked_max_len(eff, validation_only=True), 1024)

    def test_p1_2_split_band_dispatch_and_numerical_equivalence_on_triangle_attention(self):
        """Verify matched-input/param/key forward & gradient equivalence and Flash dispatch on split-band _cuda_prep_model."""
        from colabdesign.af import prep as af_prep
        from colabdesign.af.alphafold.model import config as af_config, modules

        seen_cueq_batches: list[int] = []
        _, _, mock_tri_attn = _make_mock_cueq_primitives("lane_a4_split")

        def _spy_cueq(q, k, v, bias, mask, scale=1.0, precision=None):
            seen_cueq_batches.append(int(q.shape[1]))
            return mock_tri_attn(q, k, v, bias, mask, scale=scale, precision=precision)

        fake_cuex = types.SimpleNamespace(triangle_attention=_spy_cueq)
        n_len, d_head = 65, 32  # odd length exercises remainder shard (65 = 2*32 + 1)
        c_z = 4 * d_head

        cfg_base = copy.deepcopy(af_config.model_config("model_1_multimer"))
        cfg_base.model.global_config.bfloat16 = True
        cfg_base.model.global_config.zero_init = False
        cfg_base.model.global_config.subbatch_size = None
        ta_cfg = copy.deepcopy(cfg_base.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node)
        ta_cfg.num_head = 4
        ta_cfg.key_dim = c_z
        ta_cfg.value_dim = c_z

        x = jax.random.normal(jax.random.PRNGKey(201), (n_len, n_len, c_z), jnp.bfloat16) * 0.2
        mask = jnp.ones((n_len, n_len), jnp.float32).at[n_len - 2 :, :].set(0.0).at[:, n_len - 2 :].set(0.0)

        # Unpatched stock reference (unchunked)
        fn_ref = hk.without_apply_rng(
            hk.transform(
                lambda xx: modules.TriangleAttention(ta_cfg, cfg_base.model.global_config, name="ta")(xx, mask)
            )
        )
        params = fn_ref.init(jax.random.PRNGKey(202), x)
        ref_out = fn_ref.apply(params, x)
        ref_loss, ref_grads = jax.value_and_grad(
            lambda xx, pp: jnp.sum(fn_ref.apply(pp, xx)[: n_len - 2, : n_len - 2].astype(jnp.float32) ** 2),
            argnums=(0, 1),
        )(x, params)

        class _Runner:
            def __init__(self, cfg):
                self.config = cfg

        class _SplitHarness(af_prep._af_prep):
            def __init__(self, cfg, lengths):
                self._cfg = cfg
                self._lengths = list(lengths)
                self.opt = {"a": 1}

            def _get_model(self, cfg):
                gc = cfg.model.global_config
                transformed = hk.without_apply_rng(
                    hk.transform(lambda xx: modules.TriangleAttention(ta_cfg, gc, name="ta")(xx, mask))
                )

                def _loss_fn(xx, pp):
                    out = transformed.apply(pp, xx)
                    loss = jnp.sum(out[: n_len - 2, : n_len - 2].astype(jnp.float32) ** 2)
                    return loss, out

                return {
                    "runner": _Runner(cfg),
                    "fn": jax.jit(_loss_fn),
                    "grad_fn": jax.jit(jax.value_and_grad(_loss_fn, argnums=(0, 1), has_aux=True)),
                }

            def restart(self, **kwargs):
                pass

        with (
            patch.dict(sys.modules, {"cuequivariance_jax": fake_cuex}),
            patch.dict(
                os.environ,
                {
                    "FREEBINDCRAFT_CUDA_FLASH_ATTN": "cueq",
                    "FREEBINDCRAFT_CUDA_FLASH_CHUNKS": "1",
                    "FREEBINDCRAFT_CUDA_FLASH_CHUNK_SIZE": "32",
                },
                clear=False,
            ),
            patch.object(cuda_utils, "_verify_cueq_tri_attn", return_value=True),
            patch.object(cuda_utils, "_cuda_compute_capability", return_value=(9, 0)),
        ):
            self.assertEqual(cuda_utils.enable_cuda_flash_attention(min_batch=32, min_seq_len=16, require_cuda=False), "cueq_tri_attn")
            self.assertEqual(cuda_utils.enable_cuda_unchunked_prep(max_len=512, val_max_len=1024, require_cuda=False), 512)

            # Prepare split-band model (N_prep=576 -> grad_sb=32, fwd_sb=None)
            harness = _SplitHarness(cfg_base, [376, 200])
            harness._prep_model(validation_only=False)
            self.assertEqual(harness._fbc_cuda_subbatch_size, 32)
            self.assertIsNone(harness._fbc_cuda_fwd_subbatch_size)

            # 1. Forward callable dispatches UNCHUNKED Flash (batch=65) and matches stock output & loss
            seen_cueq_batches.clear()
            fwd_loss, fwd_out = harness._model["fn"](x, params)
            self.assertEqual(set(seen_cueq_batches), {n_len})
            self.assertAlmostEqual(float(fwd_loss), float(ref_loss), delta=max(0.05, 0.02 * abs(float(ref_loss))))
            self.assertGreater(_cos_sim(fwd_out[: n_len - 2, : n_len - 2], ref_out[: n_len - 2, : n_len - 2]), 0.999)
            self.assertLessEqual(_rel_l2(fwd_out[: n_len - 2, : n_len - 2], ref_out[: n_len - 2, : n_len - 2]), 0.05)

            # 2. Gradient callable dispatches CHUNKED Flash (batches={32, 1}) and matches BOTH direction and magnitude
            seen_cueq_batches.clear()
            (grad_loss, grad_out), split_grads = harness._model["grad_fn"](x, params)
            self.assertEqual(set(seen_cueq_batches), {32, 1})
            self.assertAlmostEqual(float(grad_loss), float(fwd_loss), delta=max(0.05, 0.02 * abs(float(fwd_loss))))
            self.assertGreater(_cos_sim(grad_out[: n_len - 2, : n_len - 2], fwd_out[: n_len - 2, : n_len - 2]), 0.999)
            self.assertLessEqual(_rel_l2(grad_out[: n_len - 2, : n_len - 2], fwd_out[: n_len - 2, : n_len - 2]), 0.05)
            self.assertGreater(_cos_sim(split_grads[0][: n_len - 2, : n_len - 2], ref_grads[0][: n_len - 2, : n_len - 2]), 0.999)
            self.assertLessEqual(_rel_l2(split_grads[0][: n_len - 2, : n_len - 2], ref_grads[0][: n_len - 2, : n_len - 2]), 0.05)
            for g_got, g_ref in zip(jax.tree_util.tree_leaves(split_grads[1]), jax.tree_util.tree_leaves(ref_grads[1])):
                self.assertGreater(_cos_sim(g_got, g_ref), 0.999)
                self.assertLessEqual(_rel_l2(g_got, g_ref), 0.05)

class TestVmapParityWarmupLruAndOom(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cdu._install_colabdesign_runtime_optimizations()

    def test_oom_downgrade_ladder_10_to_5_to_2_to_1_trims_mempool_outside_except(self):
        for fail_phase in ("execute", "compile"):
            with self.subTest(fail_phase=fail_phase):
                m = _ToyValAF2Model(binder_len=10, num_recycles=1)
                seqs = [f"{chr(65 + i)}" + "A" * 9 for i in range(6)]
                params_list = [cbv.encode_candidate_seq_params(m, s) for s in seqs]
                keys_list = [jnp.stack([Key(seed=100 + i).get() for _ in range(2)], axis=0) for i in range(6)]

                # Serial ground truth
                ref_out = cbv.run_batched_validation_model(
                    m, params_list, 0, keys_list, num_recycles=1, batch_size=1
                )

                attempted_widths = []
                trim_calls = []
                trim_exc_infos = []
                run_exc_infos = []

                class XlaRuntimeError(RuntimeError):
                    pass

                fake_mempool = types.ModuleType("functions.cuda_mempool")

                def _fake_trim():
                    trim_calls.append(1)
                    trim_exc_infos.append(sys.exc_info())

                fake_mempool.trim_cuda_async_mempool = _fake_trim

                orig_build = cbv.build_vmapped_validation_fn
                fail_widths = {10, 5, 2}

                def _fault_build(fn):
                    vfn = orig_build(fn)

                    class _Faulty:
                        def lower(self, p_arg, *rest):
                            bs = int(p_arg["seq"].shape[0])
                            lowered = vfn.lower(p_arg, *rest)

                            class _Lowered:
                                def compile(self):
                                    if fail_phase == "compile":
                                        attempted_widths.append(bs)
                                        run_exc_infos.append(sys.exc_info())
                                        if bs in fail_widths:
                                            raise XlaRuntimeError(
                                                f"RESOURCE_EXHAUSTED: Out of memory allocating batch={bs}"
                                            )
                                    compiled = lowered.compile()

                                    def _run(*args):
                                        w = int(args[0]["seq"].shape[0])
                                        attempted_widths.append(w)
                                        run_exc_infos.append(sys.exc_info())
                                        if fail_phase == "execute" and w in fail_widths:
                                            raise XlaRuntimeError(
                                                f"RESOURCE_EXHAUSTED: Out of memory running batch={w}"
                                            )
                                        return compiled(*args)

                                    return _run

                            return _Lowered()

                    return _Faulty()

                with patch.dict(sys.modules, {"functions.cuda_mempool": fake_mempool}), \
                     patch.object(cbv, "_is_cuda_backend", return_value=True), \
                     patch.object(cbv, "build_vmapped_validation_fn", side_effect=_fault_build):
                    bat_out = cbv.run_batched_validation_model(
                        m, params_list, 0, keys_list, num_recycles=1, batch_size=10
                    )

                # Exact downgrade ladder: 10 -> 5 -> 2 -> 1 (serial fallback)
                self.assertEqual(attempted_widths, [10, 5, 2])
                self.assertEqual(len(trim_calls), 3)
                # Every trim & retry executed strictly outside any active except frame
                self.assertEqual(trim_exc_infos, [(None, None, None)] * 3)
                self.assertTrue(all(ei == (None, None, None) for ei in run_exc_infos))
                # Learned cap is now 1 -> subsequent call stays serial without re-triggering OOM
                self.assertEqual(list(m._fbc_cuda_val_shape_max_bs.values()), [1])
                for (l_b, a_b), (l_s, a_s) in zip(bat_out, ref_out):
                    np.testing.assert_allclose(np.asarray(l_b), np.asarray(l_s), atol=1e-6)
                    np.testing.assert_allclose(np.asarray(a_b["plddt"]), np.asarray(a_s["plddt"]), atol=1e-6)

        # Non-OOM errors MUST propagate cleanly (never swallowed as OOM)
        m_err = _ToyValAF2Model(binder_len=8, num_recycles=0)
        p_err = [cbv.encode_candidate_seq_params(m_err, "A" * 8) for _ in range(2)]
        k_err = [jnp.stack([Key(seed=i).get()], axis=0) for i in range(2)]

        def _non_oom_build(_fn):
            raise ValueError("synthetic non-OOM failure")

        with patch.object(cbv, "build_vmapped_validation_fn", side_effect=_non_oom_build):
            with self.assertRaisesRegex(ValueError, "synthetic non-OOM failure"):
                cbv.run_batched_validation_model(m_err, p_err, 0, k_err, num_recycles=0, batch_size=2)

class TestBf16WeightResidency(unittest.TestCase):
    def test_bfloat16_getter_patch_and_real_evoformer_bit_exact_parity(self):
        from colabdesign.af.alphafold.model import modules, utils as af_utils

        self.assertTrue(af2_weights_bf16.install_bf16_weight_residency_patches(patch_data_loader=False))
        getter_first = af_utils.bfloat16_getter
        self.assertTrue(af2_weights_bf16.install_bf16_weight_residency_patches(patch_data_loader=False))
        self.assertIs(af_utils.bfloat16_getter, getter_first)

        # Direct getter checks: pass-through BF16, cast FP32, reject bad dtypes, untouched FP32 request
        ctx_bf16 = types.SimpleNamespace(original_dtype=jnp.bfloat16, full_name="evoformer/w")
        ctx_fp32 = types.SimpleNamespace(original_dtype=jnp.float32, full_name="head/w")
        pre_bf16 = jnp.array([1.25, -2.5], dtype=jnp.bfloat16)
        self.assertIs(af_utils.bfloat16_getter(lambda v: v, pre_bf16, ctx_bf16), pre_bf16)

        src_fp32 = jnp.array([1.2345679, -0.33333334], dtype=jnp.float32)
        out_cast = af_utils.bfloat16_getter(lambda v: v, src_fp32, ctx_bf16)
        self.assertEqual(out_cast.dtype, jnp.bfloat16)
        np.testing.assert_array_equal(
            np.asarray(out_cast.view(jnp.uint16)),
            np.asarray(src_fp32.astype(jnp.bfloat16).view(jnp.uint16)),
        )
        for bad in (
            jnp.array([1, 2], dtype=jnp.int32),
            jnp.array([1.0, 2.0], dtype=jnp.float16),
        ):
            with self.assertRaises(AssertionError):
                af_utils.bfloat16_getter(lambda v: v, bad, ctx_bf16)
        self.assertIs(af_utils.bfloat16_getter(lambda v: v, src_fp32, ctx_fp32), src_fp32)

        # Real Haiku EvoformerIteration forward pass: bit-exact parity FP32 vs BF16-resident weights
        cfg = ml_collections.ConfigDict({
            "msa_row_attention_with_pair_bias": {
                "dropout_rate": 0.0, "gating": True, "num_head": 2, "orientation": "per_row", "shared_dropout": True,
            },
            "msa_column_attention": {
                "dropout_rate": 0.0, "gating": True, "num_head": 2, "orientation": "per_column", "shared_dropout": True,
            },
            "msa_transition": {
                "dropout_rate": 0.0, "num_intermediate_factor": 2, "orientation": "per_row", "shared_dropout": True,
            },
            "outer_product_mean": {
                "first": True, "chunk_size": 16, "dropout_rate": 0.0, "num_outer_channel": 4,
                "orientation": "per_row", "shared_dropout": True,
            },
            "triangle_attention_starting_node": {
                "dropout_rate": 0.0, "gating": True, "num_head": 2, "orientation": "per_row", "shared_dropout": True,
            },
            "triangle_attention_ending_node": {
                "dropout_rate": 0.0, "gating": True, "num_head": 2, "orientation": "per_column", "shared_dropout": True,
            },
            "triangle_multiplication_outgoing": {
                "dropout_rate": 0.0, "equation": "ikc,jkc->ijc", "num_intermediate_channel": 8,
                "orientation": "per_row", "shared_dropout": True, "fuse_projection_weights": True,
            },
            "triangle_multiplication_incoming": {
                "dropout_rate": 0.0, "equation": "kjc,kic->ijc", "num_intermediate_channel": 8,
                "orientation": "per_row", "shared_dropout": True, "fuse_projection_weights": True,
            },
            "pair_transition": {
                "dropout_rate": 0.0, "num_intermediate_factor": 2, "orientation": "per_row", "shared_dropout": True,
            },
        })
        gc_cfg = ml_collections.ConfigDict({
            "bfloat16": True,
            "bfloat16_output": False,
            "subbatch_size": None,
            "use_remat": False,
            "zero_init": False,
        })

        def _run_evo(activations, masks):
            with hk.experimental.name_scope("alphafold/alphafold_iteration/evoformer"):
                with af_utils.bfloat16_context():
                    evo = modules.EvoformerIteration(cfg, gc_cfg, is_extra_msa=False, name="evoformer_iteration")
                    return evo(activations, masks, use_dropout=jnp.array(False))

        tr = hk.transform(_run_evo)
        rng = np.random.default_rng(7)
        acts = {
            "msa": jnp.asarray(rng.standard_normal((3, 5, 8)) * 0.2, dtype=jnp.bfloat16),
            "pair": jnp.asarray(rng.standard_normal((5, 5, 8)) * 0.2, dtype=jnp.bfloat16),
        }
        masks = {
            "msa": jnp.ones((3, 5), dtype=jnp.bfloat16),
            "pair": jnp.ones((5, 5), dtype=jnp.bfloat16),
        }
        fp32_params = tr.init(jax.random.PRNGKey(0), acts, masks)
        bf16_params, saved = af2_weights_bf16.convert_evoformer_weights_to_bfloat16(
            {s: dict(m) for s, m in fp32_params.items()}
        )
        self.assertGreater(saved, 0)
        self.assertEqual(af2_weights_bf16.bf16_resident_bfloat16_bytes(bf16_params), saved)

        out_fp32 = tr.apply(fp32_params, jax.random.PRNGKey(1), acts, masks)
        out_bf16 = tr.apply(bf16_params, jax.random.PRNGKey(1), acts, masks)
        for k in ("msa", "pair"):
            self.assertEqual(out_fp32[k].dtype, jnp.bfloat16)
            self.assertEqual(out_bf16[k].dtype, jnp.bfloat16)
            np.testing.assert_array_equal(
                np.asarray(out_fp32[k].view(jnp.uint16)),
                np.asarray(out_bf16[k].view(jnp.uint16)),
            )

class TestCudaMempoolPolicyAndWiring(unittest.TestCase):
    def test_effective_gpu_vram_gib_adds_back_cuda_async_mempool_reserved_bytes(self):
        stats: dict[str, int] = {"bytes_limit": 0, "bytes_in_use": int(2.4 * GIB)}
        fake_dev = types.SimpleNamespace(local_hardware_id=0, memory_stats=lambda: stats)

        # 16 GiB GPU with 9.0 GiB cached in own cuda_async mempool -> nvidia-smi sees only 6.5 GiB free.
        # Adding back 9.0 GiB yields min(16.0, 6.5 + 9.0) = 15.5 GiB -> 12.0 GiB at 0.75 fraction!
        with (
            patch.object(cuda_utils, "_is_cuda_backend", return_value=True),
            patch.object(cuda_utils.jax, "devices", return_value=[fake_dev]),
            patch.object(cuda_utils.subprocess, "check_output", return_value="16384, 6656\n"),
            patch.object(cuda_mempool, "cuda_default_mempool_reserved_bytes", return_value=int(9.0 * GIB)),
            patch.dict(
                os.environ,
                {
                    "XLA_PYTHON_CLIENT_ALLOCATOR": "cuda_async",
                    "XLA_PYTHON_CLIENT_PREALLOCATE": "false",
                    "XLA_PYTHON_CLIENT_MEM_FRACTION": "0.75",
                    "XLA_CLIENT_MEM_FRACTION": "",
                    "BINDCRAFT_GPU_CO_TENANTS": "",
                    "BINDCRAFT_WORKERS_PER_GPU": "",
                },
                clear=False,
            ),
        ):
            self.assertAlmostEqual(cuda_utils._effective_gpu_vram_gib(), 12.0, places=2)

        # With a 6.0 GiB foreign co-tenant + 5.0 GiB own cached pool -> nvidia-smi free=4.5 GiB ->
        # adjusted free = min(16.0, 4.5 + 5.0) = 9.5 GiB (respects co-tenant without double-counting self!)
        with (
            patch.object(cuda_utils, "_is_cuda_backend", return_value=True),
            patch.object(cuda_utils.jax, "devices", return_value=[fake_dev]),
            patch.object(cuda_utils.subprocess, "check_output", return_value="16384, 4608\n"),
            patch.object(cuda_mempool, "cuda_default_mempool_reserved_bytes", return_value=int(5.0 * GIB)),
            patch.dict(
                os.environ,
                {
                    "XLA_PYTHON_CLIENT_ALLOCATOR": "cuda_async",
                    "XLA_PYTHON_CLIENT_PREALLOCATE": "false",
                    "XLA_PYTHON_CLIENT_MEM_FRACTION": "0.75",
                    "XLA_CLIENT_MEM_FRACTION": "",
                    "BINDCRAFT_GPU_CO_TENANTS": "",
                    "BINDCRAFT_WORKERS_PER_GPU": "",
                },
                clear=False,
            ),
        ):
            self.assertAlmostEqual(cuda_utils._effective_gpu_vram_gib(), 9.5, places=2)

        # Clamped by total_gib even if mempool reserved + free > total_gib due to timing skew
        with (
            patch.object(cuda_utils, "_is_cuda_backend", return_value=True),
            patch.object(cuda_utils.jax, "devices", return_value=[fake_dev]),
            patch.object(cuda_utils.subprocess, "check_output", return_value="16384, 14336\n"),
            patch.object(cuda_mempool, "cuda_default_mempool_reserved_bytes", return_value=int(8.0 * GIB)),
            patch.dict(
                os.environ,
                {
                    "XLA_PYTHON_CLIENT_ALLOCATOR": "cuda_async",
                    "XLA_PYTHON_CLIENT_PREALLOCATE": "false",
                    "XLA_PYTHON_CLIENT_MEM_FRACTION": "",
                    "XLA_CLIENT_MEM_FRACTION": "",
                    "BINDCRAFT_GPU_CO_TENANTS": "",
                    "BINDCRAFT_WORKERS_PER_GPU": "",
                },
                clear=False,
            ),
        ):
            self.assertAlmostEqual(cuda_utils._effective_gpu_vram_gib(), 16.0, places=2)

        # When bytes_limit > 0 (from_jax_limit=True), skips mempool query completely
        stats["bytes_limit"] = int(20.0 * GIB)
        with (
            patch.object(cuda_utils, "_is_cuda_backend", return_value=True),
            patch.object(cuda_utils.jax, "devices", return_value=[fake_dev]),
            patch.object(
                cuda_mempool,
                "cuda_default_mempool_reserved_bytes",
                side_effect=AssertionError("unexpected mempool query when bytes_limit > 0"),
            ),
            patch.dict(os.environ, {"XLA_PYTHON_CLIENT_ALLOCATOR": "cuda_async"}, clear=False),
        ):
            self.assertAlmostEqual(cuda_utils._effective_gpu_vram_gib(), 20.0, places=2)

    def test_effective_gpu_vram_gib_adds_back_ariax_vmm_external_tape_without_eager_import(self):
        from functions import ariax_formers_bridge

        # Never eagerly imports ariax_formers when absent from sys.modules
        with patch.dict(sys.modules, {}, clear=False):
            sys.modules.pop("ariax_formers.af2", None)
            sys.modules.pop("ariax_formers.jax.trunk_ops", None)
            self.assertEqual(cuda_mempool.ariax_external_tape_mapped_bytes(device_ordinal=0), 0)
            self.assertNotIn("ariax_formers.af2", sys.modules)
            self.assertNotIn("ariax_formers.jax.trunk_ops", sys.modules)

        # Sums slot 0 + slot 1 mapped_bytes when loaded
        fake_af2 = types.ModuleType("ariax_formers.af2")
        slot_calls = []

        def _fake_stats(*, slot=0, device_ordinal=None):
            slot_calls.append((slot, device_ordinal))
            if slot == 0:
                return {"available": True, "mapped_bytes": int(6.0 * GIB)}
            if slot == 1:
                return {"available": True, "mapped_bytes": int(2.0 * GIB)}
            return {"available": False, "mapped_bytes": 0}

        fake_af2.external_tape_stats = _fake_stats
        stats = {"bytes_limit": 0, "bytes_in_use": int(2.0 * GIB)}
        fake_dev = types.SimpleNamespace(local_hardware_id=0, memory_stats=lambda: stats)

        # 24 GiB GPU: 4 GiB cuda_async pool + 8 GiB VMM tape + 7 GiB foreign co-tenant -> 5 GiB free.
        # Reclaimable = 4 + 8 = 12 GiB -> adjusted_free = min(24, 5 + 12) = 17.0 GiB (respects foreign co-tenant!)
        with (
            patch.dict(sys.modules, {"ariax_formers.af2": fake_af2}, clear=False),
            patch.object(cuda_utils, "_is_cuda_backend", return_value=True),
            patch.object(cuda_utils.jax, "devices", return_value=[fake_dev]),
            patch.object(cuda_utils.subprocess, "check_output", return_value="24576, 5120\n"),
            patch.object(cuda_mempool, "cuda_default_mempool_reserved_bytes", return_value=int(4.0 * GIB)),
            patch.object(ariax_formers_bridge, "is_cuda_ariax_active", return_value=True),
            patch.dict(
                os.environ,
                {
                    "XLA_PYTHON_CLIENT_ALLOCATOR": "cuda_async",
                    "XLA_PYTHON_CLIENT_PREALLOCATE": "false",
                    "XLA_PYTHON_CLIENT_MEM_FRACTION": "",
                    "XLA_CLIENT_MEM_FRACTION": "",
                    "BINDCRAFT_GPU_CO_TENANTS": "",
                    "BINDCRAFT_WORKERS_PER_GPU": "",
                },
                clear=False,
            ),
        ):
            eff = cuda_utils._effective_gpu_vram_gib()
            self.assertAlmostEqual(eff, 17.0, places=2)
            self.assertEqual(slot_calls, [(0, 0), (1, 0)])

        # Also works when PREALLOCATE=false without cuda_async (self_held_bytes + VMM tape)
        slot_calls.clear()
        with (
            patch.dict(sys.modules, {"ariax_formers.af2": fake_af2}, clear=False),
            patch.object(cuda_utils, "_is_cuda_backend", return_value=True),
            patch.object(cuda_utils.jax, "devices", return_value=[fake_dev]),
            patch.object(cuda_utils.subprocess, "check_output", return_value="24576, 10240\n"),
            patch.object(ariax_formers_bridge, "is_cuda_ariax_active", return_value=True),
            patch.dict(
                os.environ,
                {
                    "XLA_PYTHON_CLIENT_ALLOCATOR": "",
                    "XLA_PYTHON_CLIENT_PREALLOCATE": "false",
                    "XLA_PYTHON_CLIENT_MEM_FRACTION": "",
                    "XLA_CLIENT_MEM_FRACTION": "",
                    "BINDCRAFT_GPU_CO_TENANTS": "",
                    "BINDCRAFT_WORKERS_PER_GPU": "",
                },
                clear=False,
            ),
        ):
            # free=10 + self_held=2 + vmm=8 = 20.0 GiB
            self.assertAlmostEqual(cuda_utils._effective_gpu_vram_gib(), 20.0, places=2)

        # When is_cuda_ariax_active() is False, skips external_tape_stats even if module is loaded
        slot_calls.clear()
        with (
            patch.dict(sys.modules, {"ariax_formers.af2": fake_af2}, clear=False),
            patch.object(cuda_utils, "_is_cuda_backend", return_value=True),
            patch.object(cuda_utils.jax, "devices", return_value=[fake_dev]),
            patch.object(cuda_utils.subprocess, "check_output", return_value="24576, 10240\n"),
            patch.object(cuda_mempool, "cuda_default_mempool_reserved_bytes", return_value=int(4.0 * GIB)),
            patch.object(ariax_formers_bridge, "is_cuda_ariax_active", return_value=False),
            patch.dict(
                os.environ,
                {
                    "XLA_PYTHON_CLIENT_ALLOCATOR": "cuda_async",
                    "XLA_PYTHON_CLIENT_PREALLOCATE": "false",
                    "XLA_PYTHON_CLIENT_MEM_FRACTION": "",
                    "XLA_CLIENT_MEM_FRACTION": "",
                    "BINDCRAFT_GPU_CO_TENANTS": "",
                    "BINDCRAFT_WORKERS_PER_GPU": "",
                },
                clear=False,
            ),
        ):
            self.assertAlmostEqual(cuda_utils._effective_gpu_vram_gib(), 14.0, places=2)
            self.assertEqual(slot_calls, [])

    def test_two_tier_cuda_oom_recovery_ariax_status3_and_idle_helpers(self):
        from functions import cuda_batched_val, relax_backends, runtime_lifecycle, tmol_utils

        # OOM detector catches ariax-formers VMM tape status=3 errors without false positives
        self.assertTrue(
            cuda_batched_val.is_out_of_memory(
                RuntimeError("tc2_trunk_ext_tape_reserve(dev=0, slot=0, bytes=1024) failed: status=3")
            )
        )
        self.assertTrue(
            cuda_batched_val.is_out_of_memory(
                RuntimeError("PAIR_ONLY tape plan infeasible (status=3, free=100)")
            )
        )
        self.assertTrue(
            cuda_batched_val.is_out_of_memory(RuntimeError("cudaErrorMemoryAllocation"))
        )
        self.assertFalse(cuda_batched_val.is_out_of_memory(ValueError("bad shape status=3")))

        # Tier-1 recovery stops idle helpers & trims mempool without invoking Tier 2
        events = []
        attempts = {"n": 0}

        def _op_tier1():
            attempts["n"] += 1
            if attempts["n"] == 1:
                raise RuntimeError("RESOURCE_EXHAUSTED: out of memory")
            return "recovered_tier1"

        fake_rt = types.SimpleNamespace(invalidate=lambda **kw: events.append(("inv", kw)))
        with (
            patch.object(cuda_mempool, "trim_cuda_async_mempool", side_effect=lambda *a, **k: events.append("trim") or True),
            patch.object(cuda_mempool, "release_ariax_external_tape_if_loaded", side_effect=lambda **k: events.append("tape") or True),
            patch.object(tmol_utils, "shutdown_idle_tmol_workers", side_effect=lambda: events.append("tmol_idle") or 1),
            patch.object(relax_backends, "shutdown_idle_omm_relax_workers", side_effect=lambda: events.append("omm_idle") or 1),
        ):
            res = runtime_lifecycle.run_with_cuda_oom_recovery(
                _op_tier1,
                stage="unit_tier1",
                on_tier1=lambda: events.append("cb_t1"),
                on_tier2=lambda: events.append("cb_t2"),
                runtimes=(fake_rt,),
                is_cuda=True,
            )
        self.assertEqual(res, "recovered_tier1")
        self.assertEqual(attempts["n"], 2)
        self.assertIn("cb_t1", events)
        self.assertIn("tmol_idle", events)
        self.assertIn("omm_idle", events)
        self.assertIn("trim", events)
        self.assertNotIn("cb_t2", events)
        self.assertNotIn("tape", events)

        # Tier-2 escalation releases VMM tape, invalidates runtimes, trims mempool, retries once
        events.clear()
        attempts["n"] = 0

        def _op_tier2():
            attempts["n"] += 1
            if attempts["n"] <= 2:
                raise RuntimeError("tc2_trunk_ext_tape_reserve(dev=0, slot=0, bytes=999) failed: status=3")
            return "recovered_tier2"

        with (
            patch.object(cuda_mempool, "trim_cuda_async_mempool", side_effect=lambda *a, **k: events.append("trim") or True),
            patch.object(cuda_mempool, "release_ariax_external_tape_if_loaded", side_effect=lambda **k: events.append(("tape", k)) or True),
            patch.object(tmol_utils, "shutdown_idle_tmol_workers", side_effect=lambda: events.append("tmol_idle") or 0),
            patch.object(relax_backends, "shutdown_idle_omm_relax_workers", side_effect=lambda: events.append("omm_idle") or 0),
        ):
            res2 = runtime_lifecycle.run_with_cuda_oom_recovery(
                _op_tier2,
                stage="unit_tier2",
                on_tier1=lambda: events.append("cb_t1"),
                on_tier2=lambda: events.append("cb_t2"),
                runtimes=(fake_rt,),
                is_cuda=True,
            )
        self.assertEqual(res2, "recovered_tier2")
        self.assertEqual(attempts["n"], 3)
        self.assertIn("cb_t2", events)
        self.assertIn(("inv", {"hard_reset": False}), events)
        self.assertIn(("tape", {"clear_jax_caches": True}), events)

        # Non-CUDA and non-OOM exceptions pass through with zero recovery
        events.clear()
        with self.assertRaisesRegex(ValueError, "non-oom"):
            runtime_lifecycle.run_with_cuda_oom_recovery(
                lambda: (_ for _ in ()).throw(ValueError("non-oom")),
                on_tier1=lambda: events.append("cb_t1"),
                is_cuda=True,
            )
        self.assertEqual(events, [])

        # Idle-only tmol worker shutdown skips busy workers and cleans up idle ones
        idle_w = tmol_utils._PersistentTmolWorker("/fake/python")
        busy_w = tmol_utils._PersistentTmolWorker("/fake/python2")
        fake_proc_idle = types.SimpleNamespace(poll=lambda: None)
        fake_proc_busy = types.SimpleNamespace(poll=lambda: None)
        idle_w._proc = fake_proc_idle
        busy_w._proc = fake_proc_busy
        busy_w._busy = True
        cleaned = []
        idle_w._cleanup_process = lambda graceful=False: (cleaned.append(("idle", graceful)), setattr(idle_w, "_proc", None))
        busy_w._cleanup_process = lambda graceful=False: cleaned.append(("busy", graceful))
        with patch.dict(tmol_utils._PERSISTENT_WORKERS, {"a": idle_w, "b": busy_w}, clear=True):
            stopped = tmol_utils.shutdown_idle_tmol_workers()
        self.assertEqual(stopped, 1)
        self.assertEqual(cleaned, [("idle", True)])
        self.assertFalse(idle_w._shutdown_requested)

        # Idle-only omm-relax daemon shutdown skips locked/busy daemon and cleans up idle one
        omm_idle = relax_backends._PersistentOmmRelaxWorker("/fake/omm1")
        omm_busy = relax_backends._PersistentOmmRelaxWorker("/fake/omm2")
        omm_idle._proc = types.SimpleNamespace(poll=lambda: None)
        omm_busy._proc = types.SimpleNamespace(poll=lambda: None)
        omm_busy._current_owner_token = "tok-active"
        omm_cleaned = []
        omm_idle._cleanup_process = lambda graceful=False: (omm_cleaned.append(("idle", graceful)), setattr(omm_idle, "_proc", None))
        omm_busy._cleanup_process = lambda graceful=False: omm_cleaned.append(("busy", graceful))
        with patch.dict(relax_backends._OMM_WORKERS, {"1": omm_idle, "2": omm_busy}, clear=True):
            omm_stopped = relax_backends.shutdown_idle_omm_relax_workers()
        self.assertEqual(omm_stopped, 1)
        self.assertEqual(omm_cleaned, [("idle", True)])

if __name__ == "__main__":
    unittest.main()
