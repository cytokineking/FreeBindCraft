#!/usr/bin/env python3
"""Check the installed CUDA runtime with real JAX gradients and OpenMM energy.

The numerical check catches the non-finite GEMM gradients observed with an
older Conda CUDA stack on RTX 5090. Run in the activated BindCraft environment.
"""
import argparse
import importlib.util
import json
import math
import os
import subprocess
import sys
import tempfile
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.append(str(REPO_ROOT))

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--no-pyrosetta', action='store_true')
parser.add_argument('--no-tmol', action='store_true')
parser.add_argument('--skip-gpu-check', action='store_true', help='Import checks only, for container image builds')
args = parser.parse_args()
driver_versions = []
if not args.skip_gpu_check:
    from check_linux_driver import check_driver
    driver_versions = check_driver()

import colabdesign
import freesasa
import jax
import jax.numpy as jnp
import numpy as np
import openmm
import pdbfixer

def _opt_version(pkg):
    try:
        return version(pkg)
    except PackageNotFoundError:
        return None


report = {'packages': {
    **{name: version(name) for name in
       ['jax', 'jaxlib', 'jax-cuda12-plugin', 'filelock', 'numpy', 'flax', 'colabdesign', 'openmm']},
    **{name: _opt_version(name) for name in
       ['cuequivariance', 'cuequivariance-jax', 'cuequivariance-ops-cu12', 'cuequivariance-ops-jax-cu12']},
},
    'pyrosetta_installed': importlib.util.find_spec('pyrosetta') is not None,
    'gpu_execution_checked': not args.skip_gpu_check, 'nvidia_driver_versions': driver_versions}
if args.skip_gpu_check:
    from functions.cuda_utils import _nvidia_package_roots
    nvrtc_found = any(
        os.path.isfile(os.path.join(r, 'nvidia', 'cuda_nvrtc', 'lib', 'libnvrtc.so.12'))
        for r in _nvidia_package_roots()
    )
    report['pip_nvrtc_present'] = nvrtc_found
    if report['packages'].get('cuequivariance-ops-jax-cu12'):
        if importlib.util.find_spec('cuequivariance_ops_jax') is None:
            raise RuntimeError('cuequivariance-ops-jax-cu12 is installed but cuequivariance_ops_jax module is not importable')
        if not nvrtc_found:
            raise RuntimeError('Missing pip-installed nvidia/cuda_nvrtc/lib/libnvrtc.so.12 required by cuEquivariance')
if not args.no_pyrosetta:
    import pyrosetta
    pyrosetta.init('-mute all')
    energy = pyrosetta.get_fa_scorefxn()(pyrosetta.pose_from_sequence('AAAAAA'))
    if not math.isfinite(energy):
        raise RuntimeError('PyRosetta returned a non-finite energy')
    report['pyrosetta_version'] = version('pyrosetta')

    dalphaball_bin = Path(os.environ.get('DALPHABALL_BIN') or (REPO_ROOT / 'functions' / 'DAlphaBall.gcc'))
    if not dalphaball_bin.is_file():
        raise RuntimeError(f'Missing DAlphaBall executable required by PyRosetta scoring: {dalphaball_bin}')
    spheres = 'NPOINTS\n2\nCOORDS\n0 0 0 1\n5 0 0 1\nEND\n'
    try:
        db_proc = subprocess.run(
            [str(dalphaball_bin), 'surf_vol'],
            input=spheres,
            text=True,
            capture_output=True,
            check=True,
        )
    except (OSError, subprocess.CalledProcessError) as error:
        stderr = (getattr(error, 'stderr', '') or '').strip()
        raise RuntimeError(
            f'DAlphaBall executable failed ({dalphaball_bin}): {stderr or error}. '
            'On bare Linux containers, install system libgfortran5 (e.g. apt-get install -y libgfortran5) '
            'because activation unsets LD_LIBRARY_PATH, or run with --no-pyrosetta / --backend tmol.'
        ) from error
    rows = [list(map(float, row.split())) for row in db_proc.stdout.splitlines() if row.strip()]
    if len(rows) != 2 or not all(
        math.isclose(r[1], 4 * math.pi, rel_tol=1e-9) and math.isclose(r[2], 4 * math.pi / 3, rel_tol=1e-9)
        for r in rows
    ):
        raise RuntimeError(f'Unexpected DAlphaBall sphere output: {db_proc.stdout}')
    report['dalphaball_checked'] = True

if not args.skip_gpu_check:
    if jax.default_backend() != 'gpu' or not all(d.platform == 'gpu' for d in jax.devices()):
        raise RuntimeError('The CUDA profile requires a working NVIDIA JAX GPU device')
    report['jax_devices'] = [str(d) for d in jax.devices()]
    matrix = jnp.arange(256 * 256, dtype=jnp.float32).reshape(256, 256) / 65536
    loss, gradient = jax.jit(jax.value_and_grad(lambda x: jnp.mean(jnp.sin(x @ x))))(matrix)
    host = np.asarray(matrix)
    product = host @ host
    derivative = np.cos(product) / product.size
    reference_gradient = derivative @ host.T + host.T @ derivative
    if not np.isfinite(float(loss)) or not np.isfinite(np.asarray(gradient)).all():
        raise RuntimeError('JAX produced non-finite GPU values or gradients')
    np.testing.assert_allclose(float(loss), float(np.sin(product).mean()), rtol=.005, atol=1e-5)
    np.testing.assert_allclose(np.asarray(gradient), reference_gradient, rtol=.01, atol=2e-5)
    report['jit_loss'] = float(loss)
    report['gradient_max_absolute_error'] = float(np.max(np.abs(np.asarray(gradient) - reference_gradient)))

    from functions import ariax_formers_bridge as _afm_bridge
    from functions.cuda_utils import _cuda_compute_capability, cuda_device_info, enable_cuda_fast_kernels
    cuda_info = cuda_device_info()
    enabled_cuda = enable_cuda_fast_kernels()
    report['cuda_device_info'] = cuda_info
    report['enabled_cuda_kernels'] = enabled_cuda
    report['ariax_formers'] = {
        'installed': _afm_bridge.is_ariax_formers_installed(),
        'version': _afm_bridge.ariax_formers_version(),
        'active': _afm_bridge.is_cuda_ariax_active(),
        'requested_backend': _afm_bridge.parse_kernel_backend(),
    }
    cc = _cuda_compute_capability()
    flash_pref = os.environ.get('FREEBINDCRAFT_CUDA_FLASH_ATTN', '1').strip().lower()
    req_kb = _afm_bridge.parse_kernel_backend()
    if (
        os.environ.get('FREEBINDCRAFT_CUDA_FAST_KERNELS', '1').strip().lower() not in ('0', 'false', 'f', 'no', 'n', 'off')
        and req_kb != 'off'
        and flash_pref in ('1', 'true', 'yes', 'on', 'auto', 'cueq', 'cuequivariance')
        and cuda_info.get('cueq_ops_version')
        and cc >= (8, 0)
        and enabled_cuda.get('flash_attn') not in ('ariax_formers', 'cueq_tri_attn')
    ):
        raise RuntimeError(
            f'Accelerated CUDA backend unavailable on sm_{cc[0]}{cc[1]} '
            f'(ariax_formers={cuda_info.get("ariax_formers_version")!r}, '
            f'cueq_ops={cuda_info["cueq_ops_version"]!r}): '
            f'flash_attn selected {enabled_cuda.get("flash_attn")!r} instead of ariax_formers or cueq_tri_attn'
        )

    system = openmm.System()
    system.addParticle(12)
    system.addParticle(12)
    force = openmm.HarmonicBondForce()
    force.addBond(0, 1, .15, 100)
    system.addForce(force)
    integrator = openmm.VerletIntegrator(.001)
    context = openmm.Context(system, integrator, openmm.Platform.getPlatformByName('CUDA'))
    context.setPositions([[0, 0, 0], [.2, 0, 0]])
    energy = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(openmm.unit.kilojoule_per_mole)
    if not math.isclose(energy, .125, rel_tol=1e-4, abs_tol=1e-6):
        raise RuntimeError(f'Unexpected OpenMM CUDA energy: {energy}')
    report['openmm_platform'] = context.getPlatform().getName()
    report['openmm_energy_kj_mol'] = energy
    del context, integrator

if not args.no_tmol:
    from functions.tmol_utils import resolve_tmol_python

    tmol_python = resolve_tmol_python()
    worker = str(REPO_ROOT / 'functions' / 'tmol_worker.py')
    test_pdb = str(REPO_ROOT / 'example' / 'PDL1.pdb')
    device_arg = 'cpu' if args.skip_gpu_check else 'cuda'
    with tempfile.NamedTemporaryFile(suffix='.json', delete=False) as tf:
        result_path = tf.name
    try:
        subprocess.run(
            [tmol_python, worker, 'check', '--pdb', test_pdb, '--device', device_arg, '--result-json', result_path],
            check=True,
            cwd=str(REPO_ROOT),
        )
        tmol_report = json.loads(Path(result_path).read_text())
    finally:
        if os.path.isfile(result_path):
            os.remove(result_path)
    if not math.isfinite(tmol_report.get('test_energy', float('nan'))):
        raise RuntimeError(f'tmol returned non-finite test energy: {tmol_report}')
    if not args.skip_gpu_check and not (tmol_report.get('tmol_has_cuda') and tmol_report.get('torch_cuda_available')):
        raise RuntimeError(f'The CUDA profile requires working tmol CUDA support: {tmol_report}')
    tmol_report['python'] = tmol_python
    report['tmol'] = tmol_report

from functions import relax_backends as _relax_backends
_omm_bin = _relax_backends.resolve_omm_relax_binary()
_omm_needs, _omm_reason = (
    _relax_backends.omm_relax_binary_needs_build(_omm_bin) if _omm_bin else (True, 'missing')
)
report['omm_relax'] = {
    'available': _omm_bin is not None,
    'binary': _omm_bin,
    'status': 'up_to_date' if (_omm_bin and not _omm_needs) else _omm_reason,
    'nvcc': _relax_backends.find_nvcc(),
}

print(json.dumps(report, indent=2))
