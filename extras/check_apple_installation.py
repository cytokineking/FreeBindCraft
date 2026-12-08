#!/usr/bin/env python3
"""Exercise native scoring/relaxation and GPU MPNN on a bundled PDL1 benchmark.

This uses an existing published design, not a newly generated candidate. Run:
JAX_PLATFORMS=metal .venv-metaljax/bin/python extras/check_apple_installation.py
"""
import os
import sys
from pathlib import Path
root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
os.chdir(root)
os.environ.setdefault('JAX_PLATFORMS', 'metal')
os.environ['OPENMM_PLATFORM_ORDER'] = 'OpenCL'
os.environ['LIBCIFPP_DATA_DIR'] = str(root/'.local/dssp/share/libcifpp')
os.environ['FASPR_BIN'] = str(root/'.local/src/FASPR/FASPR')
os.environ['SC_RS_BIN'] = str(root/'.local/src/sc-rs/target/release/sc')
import importlib.util
import json
import logging
import zipfile
import jax
import jax.numpy as jnp
import haiku as hk
from Bio.PDB import PDBParser, DSSP
from functions import check_jax_gpu, calc_ss_percentage, score_interface, mpnn_gen_sequence, tmol_relax_subprocess
from functions.metal_utils import enable_metal_fast_kernels, metal_plugin_identity
from functions.pr_alternative_utils import openmm_relax

logging.basicConfig(level=logging.WARNING)
logging.getLogger('functions').setLevel(logging.DEBUG)
check_jax_gpu()
plugin_info = metal_plugin_identity()
enabled_kernels = enable_metal_fast_kernels()
# Exercise AF2 forward + backward kernels (Attention, TriMul, Transition, LayerNorm) on a tiny graph.
from colabdesign.af.alphafold.model import config as af_config, modules as af_modules
_af_cfg = af_config.model_config('model_1_multimer')
_af_gc = _af_cfg.model.global_config
_af_gc.bfloat16 = True
_af_gc.subbatch_size = None
_af_gc.use_remat = False
_af_gc.zero_init = False
_af_ec = _af_cfg.model.embeddings_and_evoformer.evoformer
_af_n = 32
_af_pair = jax.random.normal(jax.random.PRNGKey(0), (_af_n, _af_n, 128), jnp.bfloat16)
_af_mask = jnp.ones((_af_n, _af_n), jnp.float32)
def _af_smoke_fn(p, pm):
    p = af_modules.TriangleMultiplication(_af_ec.triangle_multiplication_outgoing, _af_gc)(p, pm)
    p = af_modules.TriangleAttention(_af_ec.triangle_attention_starting_node, _af_gc)(p, pm)
    p = af_modules.Transition(_af_ec.pair_transition, _af_gc)(p, pm)
    return jnp.sum(p.astype(jnp.float32) ** 2)
_af_t = hk.transform(_af_smoke_fn)
_af_params = _af_t.init(jax.random.PRNGKey(1), _af_pair, _af_mask)
_af_loss, _af_grad = jax.jit(jax.value_and_grad(lambda x: _af_t.apply(_af_params, jax.random.PRNGKey(2), x, _af_mask)))(_af_pair)
_af_smoke_loss = float(_af_loss)
assert bool(jnp.isfinite(_af_loss)) and _af_smoke_loss > 0.0 and bool(jnp.all(jnp.isfinite(_af_grad))) and float(jnp.max(jnp.abs(_af_grad))) > 0.0, ('AF2 kernel smoke failed', _af_smoke_loss)
del _af_loss, _af_grad, _af_params, _af_pair, _af_mask
folder = root/'runs/native-validation'
folder.mkdir(parents=True, exist_ok=True)
pdb = str(folder/'reference.pdb')
out = str(folder/'relaxed.pdb')
with zipfile.ZipFile('performance_data/pdl1_miniprotein/PDL1-freebindcraft.zip') as archive:
    Path(pdb).write_bytes(archive.read('8_PDL1_l65_s321660_mpnn17_model1.pdb'))
a = json.loads((root/'settings_advanced/default_4stage_multimer.json').read_text())
a.update(dssp_path=str(root/'.local/dssp/bin/mkdssp'), num_seqs=1, max_mpnn_sequences=1)
dssp = DSSP(PDBParser(QUIET=True).get_structure('p',pdb)[0], pdb, dssp=a['dssp_path'])
assert len(dssp) == 180, len(dssp)
ss = calc_ss_percentage(pdb, a, 'B')
assert sum(ss[:3]) > 99
perf = {}
plat = openmm_relax(pdb, out, override_platform_order=['OpenCL'], perf_report=perf)
assert plat == 'OpenCL' and perf['faspr_success'] and perf['post_faspr_min_platform'] == 'OpenCL', perf
metrics, aa, residues = score_interface(out, 'B', use_pyrosetta=False)
assert metrics['interface_nres'] > 0 and residues, metrics
tmol_installed = importlib.util.find_spec('tmol') is not None
tmol_perf = None
tmol_metrics = None
if tmol_installed:
    tmol_out = str(folder/'relaxed_tmol.pdb')
    tmol_perf = {}
    tmol_relax_subprocess(pdb, tmol_out, perf_report=tmol_perf)
    assert os.path.isfile(tmol_out) and not tmol_perf.get('used_fallback'), tmol_perf
    tmol_metrics, _, tmol_residues = score_interface(tmol_out, 'B', backend='tmol')
    assert tmol_metrics['interface_nres'] > 0 and tmol_residues, tmol_metrics
    assert (
        tmol_metrics['interface_packstat'] is None
        and isinstance(tmol_metrics['interface_delta_unsat_hbonds'], int)
        and tmol_metrics['interface_delta_unsat_hbonds'] >= 0
    ), tmol_metrics
    assert tmol_metrics['binder_score'] < 0 and tmol_metrics['interface_dG'] < 0, tmol_metrics
seqs = mpnn_gen_sequence(out, 'B', residues, a)
assert len(seqs['seq']) == 1 and len(seqs['seq'][0].replace('/', '')) == 180
report = dict(reference='Bundled benchmark complex, not the new design',
              metal_plugin=plugin_info, metal_plugin_caps=plugin_info['caps'],
              enabled_metal_kernels=sorted(enabled_kernels),
              af2_kernel_smoke_loss=_af_smoke_loss,
              dssp_residues=len(dssp), secondary_structure=ss[:3], relaxation=perf,
              interface=metrics, tmol_installed=tmol_installed,
              tmol_relaxation=tmol_perf, tmol_interface=tmol_metrics,
              mpnn_sequence=seqs['seq'][0][-65:])
(folder/'report.json').write_text(json.dumps(report, indent=2, default=float)+'\n')
print(json.dumps(report, indent=2, default=float))
