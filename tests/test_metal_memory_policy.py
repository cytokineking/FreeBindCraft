# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).

from __future__ import annotations

import importlib.util
import os
from pathlib import Path
import sys
import tempfile
import unittest
import hashlib
import json
import shutil
import shlex
import subprocess
import difflib
import types
from unittest import mock
import bindcraft_stdlib

REPO_ROOT = Path(__file__).resolve().parents[1]

POLICY_PATH = REPO_ROOT / "functions" / "metal_memory_policy.py"

_GIB = 1 << 30

_MIB = 1 << 20

def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod

mmp = _load_mod("_test_metal_memory_policy", POLICY_PATH)

def _snap(total_gib=128, claimed_gib=20, free_gib=80, purgeable_gib=8, pressure=1, source="test"):
    return mmp.UnifiedMemorySnapshot(
        total_bytes=int(total_gib * _GIB),
        free_bytes=int(free_gib * _GIB),
        speculative_bytes=0,
        active_bytes=0,
        inactive_bytes=0,
        wired_bytes=int(claimed_gib * _GIB),
        purgeable_bytes=int(purgeable_gib * _GIB),
        file_backed_bytes=0,
        anonymous_bytes=0,
        compressor_bytes=0,
        claimed_bytes=int(claimed_gib * _GIB),
        reclaimable_bytes=int(purgeable_gib * _GIB),
        pressure_level=pressure,
        source=source,
    )

_apple_dep_spec = importlib.util.spec_from_file_location(
    'apple_dependencies', Path(__file__).resolve().parents[1]/'installation/install_apple_python.py')

_apple_dep_installer = importlib.util.module_from_spec(_apple_dep_spec)

_apple_dep_spec.loader.exec_module(_apple_dep_installer)

LAUNCHER = Path(__file__).resolve().parents[1]/'run_apple_silicon.sh'

_cd_metal_path = Path(__file__).resolve().parents[1] / 'installation/apply_colabdesign_metal.py'

_cd_metal_spec = importlib.util.spec_from_file_location('apply_colabdesign_metal', _cd_metal_path)

_cd_metal_installer = importlib.util.module_from_spec(_cd_metal_spec)

_cd_metal_spec.loader.exec_module(_cd_metal_installer)

mol1_utils = bindcraft_stdlib.load_mol1_utils(repo_root=REPO_ROOT)

class MetalMemoryPolicyTests(unittest.TestCase):
    def test_memory_parsing_and_budget_decisions(self):
        vm_text = (
            "Mach Virtual Memory Statistics: (page size of 16384 bytes)\n"
            "Pages free: 1000.\n"
            "Pages speculative: 200.\n"
            "Pages active: 300.\n"
            "Pages inactive: 400.\n"
            "Pages wired down: 500.\n"
            "Pages purgeable: 100.\n"
            "File-backed pages: 600.\n"
            "Anonymous pages: 700.\n"
            "Pages occupied by compressor: 50.\n"
        )
        parsed = mmp._parse_vm_stat_output(vm_text, total_bytes=128 * _GIB, pressure_level=1)
        self.assertIsNotNone(parsed)
        self.assertEqual(parsed.free_bytes, 800 * 16384)
        self.assertEqual(parsed.claimed_bytes, (500 + 600 + 50) * 16384)
        self.assertEqual(parsed.reclaimable_bytes, (600 + 100) * 16384)
        self.assertEqual(parsed.source, "vm_stat")

        self.assertEqual(mmp.working_set_fraction(16 * _GIB), 0.60)
        self.assertEqual(mmp.working_set_fraction(36 * _GIB), 0.70)
        self.assertEqual(mmp.working_set_fraction(128 * _GIB), 0.85)

        dec = mmp.compute_memory_budget(
            _snap(total_gib=128, claimed_gib=28, pressure=1),
            env={"FREEBINDCRAFT_METAL_CBUF_PROFILE": "low_mem"},
            self_footprint_bytes=8 * _GIB,
            worker_count=2,
            caps=0x3FF,
        )
        # other_claimed = 28 - 8 = 20 GiB; system_cap = min(108.8, 112) = 108.8 GiB
        self.assertEqual(dec.worker_count, 2)
        self.assertAlmostEqual(dec.worker_budget_fraction, 0.5)
        self.assertEqual(dec.env["MLX_MAX_OPS_PER_BUFFER"], "100")
        self.assertEqual(dec.env["MLX_MAX_MB_PER_BUFFER"], "128")
        self.assertLess(dec.budget_bytes, dec.system_ceiling_bytes)

        # Explicit METALJAX_MEM_BUDGET_MB is per-process and not divided again by worker_count
        dec_exp = mmp.compute_memory_budget(
            _snap(total_gib=128, claimed_gib=10, pressure=1),
            env={"METALJAX_MEM_BUDGET_MB": "32768"},
            worker_count=2,
            include_cbuf_env=False,
        )
        self.assertEqual(dec_exp.budget_bytes, 32768 * _MIB)

        # Warning pressure scales headroom by 0.80; critical pressure anchors to free + purgeable//2 - reserve
        dec_warn = mmp.compute_memory_budget(
            _snap(total_gib=64, claimed_gib=24, pressure=2),
            env={},
            include_cbuf_env=False,
        )
        dec_norm = mmp.compute_memory_budget(
            _snap(total_gib=64, claimed_gib=24, pressure=1),
            env={},
            include_cbuf_env=False,
        )
        self.assertLess(dec_warn.budget_bytes, dec_norm.budget_bytes)

        dec_crit = mmp.compute_memory_budget(
            _snap(total_gib=64, claimed_gib=24, free_gib=20, purgeable_gib=4, pressure=4),
            env={},
            include_cbuf_env=False,
        )
        # crit_bytes = (20 + 2 - 16) = 6 GiB
        self.assertEqual(dec_crit.budget_bytes, 6 * _GIB)

        with self.assertRaisesRegex(ValueError, "FREEBINDCRAFT_METAL_RESERVE_GIB"):
            mmp.compute_memory_budget(_snap(), env={"FREEBINDCRAFT_METAL_RESERVE_GIB": "-1"}, include_cbuf_env=False)

        # High-memory flush unlock scales footprint/clear caps (84/70 GiB on 128 GiB) & 4 GiB floor
        m6_128 = mmp.resolve_m6_flush_env(98304, total_bytes=128 * _GIB, env={}, caps=0xDFFFFBFF)
        self.assertEqual(m6_128["METALJAX_FLUSH_FOOTPRINT_MB"], str((128 * 1024 * 21) // 32))
        self.assertEqual(m6_128["METALJAX_FLUSH_CLEAR_MB"], str((128 * 1024 * 35) // 64))
        self.assertEqual(m6_128["METALJAX_MEM_FREE_FLOOR_MB"], "4096")
        # Legacy MetalJAX (caps < 0x4000) stays cleanly gated off flush unlock
        self.assertEqual(
            mmp.resolve_m6_flush_env(98304, total_bytes=128 * _GIB, env={}, caps=0x3FF),
            {},
        )
        self.assertEqual(
            mmp.resolve_m6_flush_env(98304, total_bytes=128 * _GIB, env={"FREEBINDCRAFT_METAL_M6_FLUSH_UNLOCK": "0"}),
            {},
        )

    def test_selftest_cache_dirs_atomic_roundtrip_and_invalidation(self):
        self.assertTrue(mmp.selftest_cache_enabled(env={}))
        self.assertFalse(mmp.selftest_cache_enabled(env={"FREEBINDCRAFT_METAL_NO_SELFTEST_CACHE": "1"}))
        self.assertEqual(
            mmp.selftest_cache_dir(env={"FREEBINDCRAFT_METAL_SELFTEST_CACHE_DIR": "/tmp/custom-st"}),
            Path("/tmp/custom-st"),
        )
        self.assertEqual(
            mmp.selftest_cache_dir(env={"XDG_CACHE_HOME": "/tmp/xdg-c"}),
            Path("/tmp/xdg-c/freebindcraft/metal_selftest"),
        )
        self.assertEqual(
            mmp.selftest_cache_dir(env={}),
            Path.home() / ".cache" / "freebindcraft" / "metal_selftest",
        )

        with tempfile.TemporaryDirectory() as tmp:
            cache_dir = Path(tmp) / "selftest"
            key = mmp.make_metal_selftest_cache_key(
                plugin_dylib_sha256="AABBCC",
                caps_hex=0x3FF,
                chip_name="Apple M5 Max",
                macos_version="26.0",
                variant="nax",
            )
            self.assertEqual(key["caps_hex"], "0x3ff")
            self.assertEqual(key["plugin_dylib_sha256"], "aabbcc")
            self.assertIsNone(mmp.load_cached_metal_selftest(key, cache_dir=cache_dir, env={}))
            self.assertTrue(mmp.save_cached_metal_selftest(key, {"ok": True, "d16": True}, cache_dir=cache_dir, env={}))
            self.assertEqual(
                mmp.load_cached_metal_selftest(key, cache_dir=cache_dir, env={}),
                {"ok": True, "d16": True},
            )
            # Bypass when disabled
            self.assertIsNone(
                mmp.load_cached_metal_selftest(
                    key, cache_dir=cache_dir, env={"FREEBINDCRAFT_METAL_NO_SELFTEST_CACHE": "1"},
                )
            )
            # Different caps -> miss
            key2 = dict(key, caps_hex="0x3f")
            self.assertIsNone(mmp.load_cached_metal_selftest(key2, cache_dir=cache_dir, env={}))
            # Corrupted JSON -> miss
            entry = next(cache_dir.glob("*.json"))
            entry.write_text("{corrupt", encoding="utf-8")
            self.assertIsNone(mmp.load_cached_metal_selftest(key, cache_dir=cache_dir, env={}))

class AppleDependencyInstallTests(unittest.TestCase):
    def test_checksum_failure_preserves_cache_and_removes_partial(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root/'source/backend.whl'
            source.parent.mkdir()
            source.write_bytes(b'bad download')
            cache = root/'cache'
            cache.mkdir()
            (cache/source.name).write_bytes(b'previous cached bytes')
            asset = {'url': source.as_uri(), 'sha256': '0'*64}
            with self.assertRaisesRegex(RuntimeError, 'checksum mismatch'):
                _apple_dep_installer.download_verified(asset, cache)
            self.assertEqual((cache/source.name).read_bytes(), b'previous cached bytes')
            self.assertEqual(list(cache.iterdir()), [cache/source.name])

    def test_percent_encoded_plus_in_wheel_url_is_unquoted(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root/'source/metaljax-0.11.9+fbc4-py3-none-macosx_26_0_arm64.whl'
            source.parent.mkdir()
            source.write_bytes(b'wheel bytes with plus')
            cache = root/'cache'
            encoded_url = source.as_uri().replace('+', '%2B')
            asset = {'url': encoded_url, 'sha256': hashlib.sha256(source.read_bytes()).hexdigest()}
            wheel = _apple_dep_installer.download_verified(asset, cache)
            self.assertEqual(wheel.name, 'metaljax-0.11.9+fbc4-py3-none-macosx_26_0_arm64.whl')
            self.assertNotIn('%252B', wheel.as_uri())

    def test_download_verified_resumes_partial_http_and_handles_416(self):
        import http.server
        import threading

        payload = b'0123456789abcdef' * 512  # 8192 bytes
        digest = hashlib.sha256(payload).hexdigest()
        req_log = []

        class _FlakyHandler(http.server.BaseHTTPRequestHandler):
            def log_message(self, fmt, *args):
                pass

            def do_GET(self):
                rng = self.headers.get('Range')
                req_log.append((self.path, rng))
                if self.path == '/resume.whl':
                    if rng is None:
                        # Serve first half then drop connection (short read vs Content-Length)
                        self.send_response(200)
                        self.send_header('Content-Length', str(len(payload)))
                        self.end_headers()
                        self.wfile.write(payload[:4096])
                        self.wfile.flush()
                        return
                    start = int(rng.split('bytes=')[1].split('-')[0])
                    rest = payload[start:]
                    self.send_response(206)
                    self.send_header('Content-Range', f'bytes {start}-{len(payload)-1}/{len(payload)}')
                    self.send_header('Content-Length', str(len(rest)))
                    self.end_headers()
                    self.wfile.write(rest)
                elif self.path == '/stale416.whl':
                    if len([p for p, _ in req_log if p == '/stale416.whl']) == 1:
                        self.send_response(416)
                        self.end_headers()
                        return
                    self.send_response(200)
                    self.send_header('Content-Length', str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload)

        server = http.server.ThreadingHTTPServer(('127.0.0.1', 0), _FlakyHandler)
        port = server.server_address[1]
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            with tempfile.TemporaryDirectory() as temporary:
                cache = Path(temporary) / 'cache'
                wheel = _apple_dep_installer.download_verified(
                    {'url': f'http://127.0.0.1:{port}/resume.whl', 'sha256': digest},
                    cache,
                    attempts=3,
                    timeout=10.0,
                    retry_delay=0.0,
                )
                self.assertEqual(wheel.read_bytes(), payload)
                self.assertIn(('/resume.whl', 'bytes=4096-'), req_log)

                wheel2 = _apple_dep_installer.download_verified(
                    {'url': f'http://127.0.0.1:{port}/stale416.whl', 'sha256': digest},
                    cache,
                    attempts=3,
                    timeout=10.0,
                    retry_delay=0.0,
                )
                self.assertEqual(wheel2.read_bytes(), payload)
        finally:
            server.shutdown()
            server.server_close()

class AppleLauncherTests(unittest.TestCase):
    def launch(self, args, inherited=None, pyrosetta=False):
        with tempfile.TemporaryDirectory(prefix='apple launcher ') as temporary:
            root = Path(temporary)
            shutil.copyfile(LAUNCHER, root/'run_apple_silicon.sh')
            python = root/'.venv-metaljax/bin/python'
            python.parent.mkdir(parents=True)
            # Observe the environment at every Python entry, then execute real
            # Python without site packages;
            # no installed PyRosetta/GPU/model assets are needed for this test.
            recorder = root/'record entry.py'
            recorder.write_text(
                'import json, os, sys\n'+
                'with open("python-entry.jsonl", "a") as f:\n'+
                ' f.write(json.dumps({"attention":os.getenv("METALJAX_EVO_ATTN"),"argv":sys.argv[1:]})+"\\n")\n'+
                f'os.execv({str(sys.executable)!r}, [{str(sys.executable)!r}, "-S", *sys.argv[1:]])\n')
            python.write_text('#!/bin/sh\nexec '+shlex.quote(sys.executable)+
                              ' -S '+shlex.quote(str(recorder))+' "$@"\n')
            python.chmod(0o755)
            if pyrosetta:
                (root/'pyrosetta.py').write_text('# Probe-visible fixture module.\n')
            (root/'bindcraft.py').write_text(
                'import json,os,sys\n'
                'with open("result.json","w") as f:\n'
                ' json.dump({"argv":sys.argv[1:],"attention":os.getenv("METALJAX_EVO_ATTN"),'
                '"flash":os.getenv("FREEBINDCRAFT_METAL_FLASH_ATTN"),'
                '"fast":os.getenv("FREEBINDCRAFT_METAL_FAST_KERNELS"),'
                '"slice":os.getenv("METALJAX_SLICE_BEFORE_CONVERT")},f)\n')
            env = {k:v for k,v in os.environ.items() if not k.startswith(
                ('METALJAX_', 'MLX_', 'JAX_', 'OPENMM_', 'PYTHON', 'FREEBINDCRAFT_'))}
            if inherited is not None:
                env['METALJAX_EVO_ATTN'] = inherited
            completed = subprocess.run(['/bin/bash', str(root/'run_apple_silicon.sh'), *args],
                                       cwd=root.parent, env=env, text=True, capture_output=True)
            self.assertEqual(completed.returncode, 0, completed.stderr)
            return (json.loads((root/'result.json').read_text()),
                    [json.loads(x) for x in (root/'python-entry.jsonl').read_text().splitlines()],
                    completed.stdout)

    def test_defaults_opt_out_precedence_and_forwarding(self):
        forwarded = ['--settings', 'path with spaces/target.json', '--seed', '42',
                     '--max-attempts', '12', '--rank-by', 'ipSAE']
        cases = [
            # Arguments, inherited setting, PyRosetta availability, expected setting.
            ([], None, True, None),
            (forwarded, None, False, None),
            (['--no-pyrosetta', *forwarded], '0', True, '0'),
            ([*forwarded[:2], '--no-attention-epilogues', *forwarded[2:]], '1', True, '0'),
            (forwarded, '1', False, '1'),
            (['--no-attention-epilogues'], None, False, '0'),
        ]
        for args, inherited, pyrosetta, expected in cases:
            with self.subTest(args=args, inherited=inherited, pyrosetta=pyrosetta):
                result, entries, _ = self.launch(args, inherited, pyrosetta)
                wanted = [a for a in args if a != '--no-attention-epilogues']
                self.assertEqual(result['argv'], wanted)
                self.assertEqual(result['attention'], expected)
                self.assertIsNone(result['slice'])
                self.assertEqual(len(entries), 1)
                self.assertTrue(all(e['attention'] == expected for e in entries))

class InstallerTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.assets = self.root / 'assets'
        self.assets.mkdir()
        self.package = self.root / 'package'
        (self.package / 'af').mkdir(parents=True)
        self.prep = self.package / 'af/prep.py'
        self.prep.write_text('original\n')
        self.helper = self.package / 'af/metal_execution_policy.py'
        payload = self.assets / 'metal_execution_policy.py'
        payload.write_text('helper\n')
        self.patch = self.assets / 'unchunked-preparation.patch'
        self.patch.write_text(''.join(difflib.unified_diff(
            ['original\n'], ['unchunked\n'],
            fromfile='a/colabdesign/af/prep.py', tofile='b/colabdesign/af/prep.py')))
        self.manifest = {
            'patch': self.patch.name, 'patch_sha256': _cd_metal_installer.sha(self.patch),
            'files': {
                'af/prep.py': {'before': _cd_metal_installer.sha(self.prep),
                              'after': _cd_metal_installer.hashlib.sha256(b'unchunked\n').hexdigest()},
                'af/metal_execution_policy.py': {'before': None, 'after': _cd_metal_installer.sha(payload),
                                                 'payload': payload.name},
            },
        }
        self.save_manifest()

    def save_manifest(self):
        (self.assets / 'manifest.json').write_text(json.dumps(self.manifest))

    def test_wrong_final_hash_leaves_original_package_intact(self):
        self.manifest['files']['af/prep.py']['after'] = '0' * 64
        self.save_manifest()
        with self.assertRaisesRegex(RuntimeError, 'Patched ColabDesign checksum mismatch'):
            _cd_metal_installer.apply(self.package, self.assets)
        self.assertEqual(self.prep.read_text(), 'original\n')
        self.assertFalse(self.helper.exists())

    def test_shipped_manifest_assets_exist_and_match_hashes(self):
        shipped = Path(__file__).resolve().parents[1] / 'installation/colabdesign-metal'
        manifest = json.loads((shipped / 'manifest.json').read_text())
        self.assertEqual(_cd_metal_installer.sha(shipped / manifest['patch']), manifest['patch_sha256'])
        for name, values in manifest['files'].items():
            if 'payload' in values:
                self.assertEqual(_cd_metal_installer.sha(shipped / values['payload']), values['after'])
        self.assertTrue(manifest.get('previous_revisions'))
        for prev in manifest['previous_revisions']:
            rev_path = shipped / prev['reverse_patch']
            self.assertTrue(rev_path.is_file(), f'Missing shipped reverse patch {rev_path}')
            self.assertEqual(_cd_metal_installer.sha(rev_path), prev['reverse_patch_sha256'])

class TestMol1DarwinHeadroom(unittest.TestCase):
    def test_live_metal_headroom_no_double_scale_with_metal_memory_policy(self):
        gib = 1 << 30
        snap = types.SimpleNamespace(
            total_bytes=64 * gib,
            claimed_bytes=20 * gib,
            free_bytes=10 * gib,
            purgeable_bytes=2 * gib,
            pressure_level=2,
            source="host_statistics64",
        )
        fake_policy = types.SimpleNamespace(
            query_unified_memory=lambda: snap,
            process_phys_footprint_gib=lambda pid=None: 10.0,
            memory_ceiling_gib=lambda: 48.0,
            query_memory_pressure_level=lambda: 2,
        )
        with mock.patch.dict(sys.modules, {"functions.metal_memory_policy": fake_policy}):
            with mock.patch.object(mol1_utils.sys, "platform", "darwin"):
                with mock.patch.dict(os.environ, {"BINDCRAFT_METAL_RESERVE_GIB": "16"}):
                    # ceiling-fp = 48 - 10 = 38; avail-reserve = (64-20) - 16 = 28 -> min = 28 -> * 0.80 = 22.4
                    hr = mol1_utils.live_metal_headroom_gib()
                    self.assertAlmostEqual(hr, 28.0 * 0.80, places=4)

class TestMol1CatchUpQueue(unittest.TestCase):
    def test_fifo_dedup_flush_order_and_requeue_semantics(self):
        q = mol1_utils.Mol1CatchUpQueue()
        self.assertFalse(bool(q))
        self.assertEqual(q.enqueue(["d1", "d2", " d1 ", "", "d3"]), ["d1", "d2", "d3"])
        self.assertTrue(bool(q))
        self.assertEqual(len(q), 3)
        self.assertEqual(q.pending(), ["d1", "d2", "d3"])

        cfg = mol1_utils.Mol1Config(enabled=True, use_msa=False, inline_mode="auto")
        order: list[str] = []

        # Insufficient headroom defers without dropping anything, flushing first.
        done, rem, reason = q.drain_ready(
            config=cfg,
            platform_name="darwin",
            darwin_total_gib=64.0,
            flush_cache_fn=lambda: order.append("flush"),
            headroom_fn=lambda: (order.append("headroom") or 5.0),
            run_batch_fn=lambda batch: order.append("run") or [],
        )
        self.assertEqual(done, [])
        self.assertEqual(rem, ["d1", "d2", "d3"])
        self.assertEqual(order, ["flush", "headroom"])
        self.assertIn("5.0", reason)

        # Partial refusal requeues deferred items at front ahead of newly enqueued d4.
        def _partial_runner(batch):
            q.enqueue(["d4"])
            return ["d2"]

        done, rem, reason = q.drain_ready(
            config=cfg,
            platform_name="darwin",
            darwin_total_gib=64.0,
            flush_cache_fn=lambda: None,
            headroom_fn=lambda: 20.0,
            run_batch_fn=_partial_runner,
            max_batch_size=2,
        )
        self.assertEqual(done, ["d1"])
        self.assertEqual(rem, ["d2", "d3", "d4"])
        self.assertIn("partial_deferred", reason)

        # Transient exception restores entire batch to front without dropping items.
        def _boom(batch):
            raise RuntimeError("transient metal error")

        done, rem, reason = q.drain_ready(
            config=cfg,
            platform_name="darwin",
            darwin_total_gib=64.0,
            flush_cache_fn=lambda: None,
            headroom_fn=lambda: 20.0,
            run_batch_fn=_boom,
            max_batch_size=2,
        )
        self.assertEqual(done, [])
        self.assertEqual(rem, ["d2", "d3", "d4"])
        self.assertIn("deferred_retry", reason)

        # Pressure >= 2 blocks drain even when headroom looks large.
        done, rem, reason = q.drain_ready(
            config=cfg,
            platform_name="darwin",
            darwin_total_gib=64.0,
            flush_cache_fn=lambda: None,
            headroom_fn=lambda: 30.0,
            pressure_fn=lambda: 2,
            run_batch_fn=lambda batch: [],
        )
        self.assertEqual(done, [])
        self.assertEqual(rem, ["d2", "d3", "d4"])
        self.assertIn("pressure", reason)

        # force=True bypasses headroom/pressure gate and completes all remaining.
        done, rem, _ = q.drain_ready(
            config=cfg,
            platform_name="darwin",
            force=True,
            run_batch_fn=lambda batch: [],
        )
        self.assertEqual(done, ["d2", "d3", "d4"])
        self.assertEqual(rem, [])
        self.assertFalse(bool(q))


class MetalJaxReleaseManifestTests(unittest.TestCase):
    def test_release_manifest_fbc8_and_legacy_warnings(self):
        repo_root = Path(__file__).resolve().parents[1]
        spec = importlib.util.spec_from_file_location(
            "_test_check_apple_install", repo_root / "extras" / "check_apple_installation.py"
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        manifest = mod.load_metaljax_release_manifest(repo_root)
        self.assertEqual(manifest["version"], "0.11.9+fbc8")
        self.assertEqual(manifest["tag"], "v0.11.9-fbc8")

        ok_res = mod.verify_metaljax_release(
            {
                "version": manifest["version"],
                "sha256": manifest["plugin_sha256"],
                "mlx_sha256": manifest["mlx_runtime_sha256"],
            },
            manifest,
        )
        self.assertTrue(ok_res["ok"])
        self.assertEqual(ok_res["status"], "ok")
        self.assertFalse(ok_res["legacy_fbc7"])

        fbc7_res = mod.verify_metaljax_release(
            {
                "version": "0.11.9+fbc7",
                "sha256": "0" * 64,
                "mlx_sha256": manifest["mlx_runtime_sha256"],
            },
            manifest,
        )
        self.assertTrue(fbc7_res["ok"])
        self.assertEqual(fbc7_res["status"], "warning_legacy_fbc7")
        self.assertTrue(fbc7_res["legacy_fbc7"])
        self.assertTrue(any("0.11.9+fbc8" in w for w in fbc7_res["warnings"]))

        dc8 = mod.decode_metal_caps(0xDFFFFBFF)
        self.assertTrue(dc8["native_full_trunk"])
        self.assertTrue(dc8["native_trunk_t0"])
        self.assertTrue(dc8["native_trunk_grad"])
        dc7 = mod.decode_metal_caps(0x3FF)
        self.assertFalse(dc7["native_full_trunk"])

        # Regression: _metal_allocator_runtime_allowed must inspect sys.modules cleanly
        from unittest import mock

        with mock.patch.dict(sys.modules, {"jax": None}):
            self.assertTrue(mmp._metal_allocator_runtime_allowed(env={}))
            self.assertFalse(mmp._metal_allocator_runtime_allowed(env={"JAX_PLATFORMS": "cpu"}))


if __name__ == "__main__":
    unittest.main()
