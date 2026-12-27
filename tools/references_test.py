"""Offline failure checks. Run with python3 tools/references_test.py."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

if __package__:
    from . import references
else:
    import references


class ReferencesTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.prefix = Path(tmp.name)
        self.exe = self.prefix / "bin" / references.NAME
        self.exe.parent.mkdir()
        self.record = self.prefix / references.NAME / "build.json"
        self.record.parent.mkdir()

    def rejected(self, *args):
        result = subprocess.run([sys.executable, references.__file__, *args, "--prefix", self.prefix],
                                capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertNotIn("Traceback", result.stderr)
        return result.stderr

    def test_local_cache_and_offline_fallback(self):
        project = self.prefix / "project"
        local = project / "out/model-sources"
        shared = self.prefix / "mirch-references"
        args = argparse.Namespace(family="models", sources=None, fetch=False, osdi=None, openvaf=None)
        resolve = references.models.source_directory
        self.assertEqual(resolve(args, project), local)
        for tree in (shared, local):
            (tree / "ngspice").mkdir(parents=True)
        (shared / "Xyce").mkdir()
        (shared / "openvaf.tgz").touch()
        self.assertEqual(resolve(args, project), shared)
        args.fetch = True
        self.assertEqual(resolve(args, project), local)
        args.fetch = False
        args.family = "bsim4"
        self.assertEqual(resolve(args, project), local)
        args.family = "models"
        args.osdi = "library.osdi"
        self.assertEqual(resolve(args, project), local)
        args.sources = shared
        self.assertEqual(resolve(args, project), shared)

    def test_preserve_existing_install(self):
        self.record.write_text("keep me")
        self.assertIn("already exists", self.rejected("install"))
        self.assertEqual(self.record.read_text(), "keep me")

    def test_check_before_execution(self):
        self.exe.write_text("""#!/bin/sh
if [ "$1" = "-v" ]; then
    echo '** ngspice-47 : test'
    echo '** Compiled with KLU Direct Linear Solver'
fi
exit 0
""")
        self.exe.chmod(0o700)
        record = dict(commit=references.models.NG_VERSION, flags=references.FLAGS,
                      sha256=references.digest(self.exe))
        for field, wrong in [("sha256", "000"), ("commit", "other"), ("flags", [])]:
            with self.subTest(field=field):
                self.record.write_text(json.dumps({**record, field: wrong}))
                self.assertIn("SHA-256" if field == "sha256" else field, self.rejected("verify"))
        # The digest alone cannot establish that the program solved the circuit.
        self.record.write_text(json.dumps(record))
        self.assertIn("did not confirm KLU", self.rejected("verify"))


if __name__ == "__main__":
    unittest.main()
