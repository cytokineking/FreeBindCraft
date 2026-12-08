"""Verify staged, repeatable patching without touching the installed package."""
import difflib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

path = Path(__file__).resolve().parents[1] / 'installation/apply_colabdesign_metal.py'
spec = importlib.util.spec_from_file_location('apply_colabdesign_metal', path)
installer = importlib.util.module_from_spec(spec)
spec.loader.exec_module(installer)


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
            'patch': self.patch.name, 'patch_sha256': installer.sha(self.patch),
            'files': {
                'af/prep.py': {'before': installer.sha(self.prep),
                              'after': installer.hashlib.sha256(b'unchunked\n').hexdigest()},
                'af/metal_execution_policy.py': {'before': None, 'after': installer.sha(payload),
                                                 'payload': payload.name},
            },
        }
        self.save_manifest()

    def save_manifest(self):
        (self.assets / 'manifest.json').write_text(json.dumps(self.manifest))

    def test_fresh_install_and_repeat(self):
        self.assertEqual(installer.apply(self.package, self.assets)['status'], 'applied')
        self.assertEqual(self.prep.read_text(), 'unchunked\n')
        self.assertEqual(self.helper.read_text(), 'helper\n')
        self.assertEqual(installer.apply(self.package, self.assets)['status'], 'already applied')

    def test_local_edits_are_preserved(self):
        self.prep.write_text('user edit\n')
        with self.assertRaisesRegex(RuntimeError, 'exact pinned baseline'):
            installer.apply(self.package, self.assets)
        self.assertEqual(self.prep.read_text(), 'user edit\n')
        self.assertFalse(self.helper.exists())

    def test_corrupt_patch_is_rejected_before_writing(self):
        self.patch.write_text(self.patch.read_text() + 'corrupt')
        with self.assertRaisesRegex(RuntimeError, 'patch checksum mismatch'):
            installer.apply(self.package, self.assets)
        self.assertEqual(self.prep.read_text(), 'original\n')
        self.assertFalse(self.helper.exists())

    def test_corrupt_helper_is_rejected_before_writing(self):
        (self.assets / 'metal_execution_policy.py').write_text('corrupt')
        with self.assertRaisesRegex(RuntimeError, 'helper checksum mismatch'):
            installer.apply(self.package, self.assets)
        self.assertEqual(self.prep.read_text(), 'original\n')
        self.assertFalse(self.helper.exists())

    def test_wrong_final_hash_leaves_original_package_intact(self):
        self.manifest['files']['af/prep.py']['after'] = '0' * 64
        self.save_manifest()
        with self.assertRaisesRegex(RuntimeError, 'Patched ColabDesign checksum mismatch'):
            installer.apply(self.package, self.assets)
        self.assertEqual(self.prep.read_text(), 'original\n')
        self.assertFalse(self.helper.exists())

    def test_modified_installed_helper_is_not_overwritten(self):
        installer.apply(self.package, self.assets)
        self.helper.write_text('user helper edit\n')
        with self.assertRaisesRegex(RuntimeError, 'exact pinned baseline'):
            installer.apply(self.package, self.assets)
        self.assertEqual(self.helper.read_text(), 'user helper edit\n')

    def test_previous_revision_upgrades_in_place_and_rejects_corrupted_previous(self):
        # Install v1 first
        self.assertEqual(installer.apply(self.package, self.assets)['status'], 'applied')
        v1_prep_sha = installer.sha(self.prep)
        v1_helper_sha = installer.sha(self.helper)
        v1_patch = self.assets / 'v1.patch'
        v1_patch.write_text(self.patch.read_text())

        # Create v2 payload and patch from original -> v2
        (self.assets / 'metal_execution_policy.py').write_text('helper v2\n')
        self.patch.write_text(''.join(difflib.unified_diff(
            ['original\n'], ['unchunked v2\n'],
            fromfile='a/colabdesign/af/prep.py', tofile='b/colabdesign/af/prep.py')))
        self.manifest['patch_sha256'] = installer.sha(self.patch)
        self.manifest['files']['af/prep.py']['after'] = installer.hashlib.sha256(b'unchunked v2\n').hexdigest()
        self.manifest['files']['af/metal_execution_policy.py']['after'] = installer.sha(
            self.assets / 'metal_execution_policy.py'
        )
        self.manifest['previous_revisions'] = [{
            'files': {'af/prep.py': v1_prep_sha, 'af/metal_execution_policy.py': v1_helper_sha},
            'reverse_patch': v1_patch.name,
            'reverse_patch_sha256': installer.sha(v1_patch),
        }]
        self.save_manifest()

        # In-place upgrade from v1 -> v2 succeeds cleanly and is idempotent
        self.assertEqual(installer.apply(self.package, self.assets)['status'], 'upgraded')
        self.assertEqual(self.prep.read_text(), 'unchunked v2\n')
        self.assertEqual(self.helper.read_text(), 'helper v2\n')
        self.assertEqual(installer.apply(self.package, self.assets)['status'], 'already applied')

        # Interrupted partial upgrade (helper=v2, prep=v1) recovers cleanly
        self.prep.write_text('unchunked\n')
        self.assertEqual(installer.apply(self.package, self.assets)['status'], 'upgraded')
        self.assertEqual(self.prep.read_text(), 'unchunked v2\n')

        # Tampered v1 file is rejected cleanly without touching files
        self.prep.write_text('unchunked tampered\n')
        with self.assertRaisesRegex(RuntimeError, 'exact pinned baseline'):
            installer.apply(self.package, self.assets)
        self.assertEqual(self.prep.read_text(), 'unchunked tampered\n')

        # Corrupted reverse_patch checksum is rejected before changing files
        self.prep.write_text('unchunked\n')
        self.helper.write_text('helper\n')
        v1_patch.write_text(v1_patch.read_text() + 'corrupt')
        with self.assertRaisesRegex(RuntimeError, 'reverse-patch checksum mismatch'):
            installer.apply(self.package, self.assets)
        self.assertEqual(self.prep.read_text(), 'unchunked\n')

    def test_shipped_manifest_assets_exist_and_match_hashes(self):
        shipped = Path(__file__).resolve().parents[1] / 'installation/colabdesign-metal'
        manifest = json.loads((shipped / 'manifest.json').read_text())
        self.assertEqual(installer.sha(shipped / manifest['patch']), manifest['patch_sha256'])
        for name, values in manifest['files'].items():
            if 'payload' in values:
                self.assertEqual(installer.sha(shipped / values['payload']), values['after'])
        self.assertTrue(manifest.get('previous_revisions'))
        for prev in manifest['previous_revisions']:
            rev_path = shipped / prev['reverse_patch']
            self.assertTrue(rev_path.is_file(), f'Missing shipped reverse patch {rev_path}')
            self.assertEqual(installer.sha(rev_path), prev['reverse_patch_sha256'])


if __name__ == '__main__':
    unittest.main()
