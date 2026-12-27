"""Offline tests of validation reporting. No simulator or model installation needed."""

from contextlib import redirect_stderr
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import modelcheck as mc


class ModelCheck(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_missing_inputs_and_overwrite(self):
        output = self.root / "run"
        cmd = [sys.executable, mc.__file__, "--out", str(output)]
        for flag in ("mirch", "refs", "cmg107", "cmg111", "sky130", "asap7"):
            cmd.extend(["--" + flag, str(self.root / flag)])
        result = subprocess.run(cmd, capture_output=True)
        self.assertEqual(result.returncode, 2, result.stderr)
        before = (output / "report.json").read_bytes()
        report = json.loads(before)
        self.assertEqual(report["status"], "incomplete")
        self.assertTrue(report["suites"])
        self.assertEqual({r["status"] for r in report["suites"].values()}, {"blocked"})
        self.assertEqual(subprocess.run(cmd, capture_output=True).returncode, 2)
        self.assertEqual((output / "report.json").read_bytes(), before)

    def test_wrong_module(self):
        module = self.root / "bad.osdi"
        module.write_bytes(b"untrusted")
        bad = mc.identify("cmg111", module)
        self.assertEqual(bad["status"], "invalid")
        self.assertEqual(mc.verdict({"cmg111": bad}, {}), ("failed", 1))

    def test_solver_replaced_even_when_every_suite_passes(self):
        path = self.root / "solver"
        path.write_bytes(b"revision one")
        original = mc.digest(path)
        inputs = {"mirch": dict(status="ready", path=str(path), sha256=original)}
        path.write_bytes(b"revision two")
        with redirect_stderr(io.StringIO()) as err:
            mc.check_unchanged(inputs)
        self.assertEqual(inputs["mirch"]["sha256_after"], mc.digest(path))
        self.assertIn(str(path), err.getvalue())
        self.assertIn(original, err.getvalue())
        self.assertIn(mc.digest(path), err.getvalue())
        self.assertEqual(mc.verdict(inputs, {"audit": {"status": "passed"}}), ("failed", 1))

    def test_exit_code_is_insufficient(self):
        for name, file, report in [
            ("audit", "audit.json", dict(passed=True, skipped=["xyce"], unmet=[])),
            ("sky130", "sky130.jsonl", dict(count=6, compared=5, failures=0)),
        ]:
            (self.root / file).write_text(json.dumps(report))
            row = mc.run(name, [sys.executable, "-c", "pass"], self.root, 5)
            self.assertEqual(row["exit"], 0)
            self.assertEqual(row["status"], "failed")

    def test_timeout_failure_and_recovery(self):
        def run(text, timeout=5):
            return mc.run("sample", [sys.executable, "-c", text], self.root, timeout)
        failed = run("raise SystemExit(9)")
        self.assertEqual(failed["exit"], 9)
        timed = run("import time; time.sleep(5)", 0.1)
        self.assertIn("timed out", timed["error"])
        passed = run("assert __debug__")
        self.assertEqual(mc.verdict({}, {"good": passed}), ("passed", 0))
        self.assertEqual(mc.verdict({}, {"good": passed, "bad": failed}), ("failed", 1))
        self.assertEqual(mc.verdict({}, {"good": passed, "bad": timed}), ("failed", 1))


if __name__ == "__main__":
    unittest.main()
