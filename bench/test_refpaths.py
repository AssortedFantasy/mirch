"""Offline tests for optional engine selection. No user installation is touched."""

import argparse
from contextlib import redirect_stderr
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

if __package__:
    from . import refpaths
else:
    import refpaths


NG = "** ngspice-47 : test\n** Compiled with KLU Direct Linear Solver"
XYCE = "Xyce Release 7.10.0-opensource"


class ReferencePaths(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        root = Path(scratch.name).resolve() / "mirch"
        patched = patch.object(refpaths, "ROOT", root)
        patched.start()
        self.addCleanup(patched.stop)
        self.local = root / "out/references/bin"
        self.sibling = root.parent / "mirch-references/bin"
        self.parser = argparse.ArgumentParser()

    def tool(self, directory, banner, name="ngspice-47"):
        directory.mkdir(parents=True, exist_ok=True)
        path = directory / name
        path.write_text(f"#!/bin/sh\ntest \"$1\" = -v || exit 1\necho '{banner}'\n")
        path.chmod(0o700)
        return path

    def test_core_and_missing(self):
        self.assertEqual(refpaths.reference_bins(self.parser, ["mirch", "generic"], None), {})
        errors = io.StringIO()
        with redirect_stderr(errors), self.assertRaises(SystemExit):
            refpaths.reference_bins(self.parser, ["ngspice"], None)
        self.assertIn("docs/references.md", errors.getvalue())

    def test_precedence_and_aliases(self):
        external = self.tool(self.sibling, NG)
        xyce = self.tool(self.sibling, XYCE, "Xyce-7.10.0")
        self.assertEqual(refpaths.ngspice_executable(self.parser, None), external)
        local = self.tool(self.local, NG)
        paths = refpaths.reference_bins(self.parser, ["ng", "ng-control", "xyce"], None)
        self.assertEqual(paths, {"ng": local, "ng-control": local, "xyce": xyce})
        self.assertEqual(refpaths.reference_bins(self.parser, ["ngspice"], self.sibling),
                         {"ngspice": external})
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            refpaths.reference_bins(self.parser, ["xyce"], self.local)

    def test_bad_install_is_visible(self):
        self.tool(self.sibling, NG)
        for banner in ["** ngspice-47 : without solver", NG.replace("47", "470")]:
            bad = self.tool(self.local, banner)
            with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                refpaths.ngspice_executable(self.parser, None)
        errors = io.StringIO()
        with redirect_stderr(errors):
            self.assertEqual(refpaths.ngspice_executable(self.parser, bad), bad)
        self.assertIn("ngspice-470", errors.getvalue())
        self.tool(self.local, "Xyce Release 7.10.01", "Xyce-7.10.0")
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            refpaths.reference_bins(self.parser, ["xyce"], None)

    def test_broken_symlink_does_not_fall_back(self):
        self.tool(self.sibling, NG)
        self.local.mkdir(parents=True)
        (self.local / "ngspice-47").symlink_to("absent")
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            refpaths.ngspice_executable(self.parser, None)

    def test_source_cache(self):
        examples = self.sibling.parent / "ngspice/examples"
        examples.mkdir(parents=True)
        self.assertEqual(refpaths.examples_directory(), examples)
        local = self.local.parents[1] / "model-sources/ngspice/examples"
        local.mkdir(parents=True)
        self.assertEqual(refpaths.examples_directory(), local)


if __name__ == "__main__":
    unittest.main()
