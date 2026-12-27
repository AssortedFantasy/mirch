"""Exercise the focused runner in a throwaway worktree. No simulator build needed."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


class RunnerTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        for directory in ("src", "tools", "tests/demo", "tests/other"):
            (self.root / directory).mkdir(parents=True)
        for name in ("test.py", "diagnostics.py"):
            shutil.copy(Path(__file__).with_name(name), self.root / "tools")
        (self.root / ".gitignore").write_text("/out/\n__pycache__/\n")
        (self.root / "Makefile").write_text(
            "CLI_EXTRA := tests/demo/extra.py\n"
            "cli: out/mirch\n"
            "\t@for t in tests/*/check.py $(CLI_EXTRA); do python3 \"$$t\" $<; done\n"
            "out/check-demo out/mirch: src/demo.cpp\n"
            "\tmkdir -p out\n"
            "\tprintf '#!/bin/sh\\necho unit >>out/ran\\n' >$@\n"
            "\tchmod +x $@\n")
        (self.root / "src/demo.cpp").touch()
        (self.root / "tests/demo/check.cpp").touch()
        (self.root / "tests/check.py").write_text("GROUPS = (diode, trace)\n")
        (self.root / "tests/demo/extra.py").touch()
        self.check = self.root / "tests/demo/check.py"
        self.check.write_text("open('out/ran','a').write('cli\\n')\nprint('noise')")
        self.ran = self.root / "out/ran"

    def runner(self, *args, succeeds=True):
        proc = subprocess.run([sys.executable, "tools/test.py", *args], cwd=self.root,
                              capture_output=True, text=True)
        self.assertEqual(proc.returncode == 0, succeeds, (args, proc.stdout, proc.stderr))
        return proc.stdout + proc.stderr

    def git(self, *args):
        subprocess.run(["git", "-c", "user.name=Test", "-c", "user.email=test@example.invalid",
                        "-c", "commit.gpgsign=false", "-c", "core.hooksPath=/dev/null", *args],
                       cwd=self.root, check=True, capture_output=True,
                       env={k: v for k, v in os.environ.items() if not k.startswith("GIT_")})

    def checkout(self):
        self.git("init", "-q")
        self.git("add", ".")
        self.git("commit", "-qm", "initial")

    def test_select(self):
        plan = self.runner("--plan", "demo", "cli/demo", "tests/demo/check.cpp", "smoke/trace")
        self.assertEqual(plan.count("build  "), 1)
        self.assertEqual(plan.count("cli/demo  "), 1)
        self.assertEqual(plan.count("unit/demo  "), 1)
        self.assertIn("tests/check.py out/mirch trace", plan)
        self.assertIn("cli/demo/extra", plan)
        self.assertFalse((self.root / "out").exists())
        self.assertIn("Did you mean 'cli/demo'?", self.runner("cli/deom", succeeds=False))
        for _ in range(2):
            self.assertEqual(self.runner("demo"), "")
        self.assertEqual(self.ran.read_text(), "unit\ncli\nunit\ncli\n")
        self.assertEqual(list((self.root / "out/tests").iterdir()), [])

    def test_logs_and_build_failure(self):
        self.check.write_text("print('x'*50000)\nraise AssertionError('wrong units')")
        message = self.runner("demo", succeeds=False)
        self.assertIn("Replay with python3 tools/test.py cli/demo", message)
        self.assertIn("wrong units", message)
        self.assertLess(len(message), 500)
        log = self.root / message.split("Log ")[1].strip()
        self.assertGreater(log.stat().st_size, 50000)
        (self.root / "Makefile").write_text("out/check-demo:\n\techo 'model.hpp:5: error: nope'\n\tfalse\n")
        failure = self.runner("--rebuild", "unit/demo", succeeds=False)
        self.assertIn("model.hpp:5: error: nope", failure)
        self.assertEqual(self.ran.read_text(), "unit\n")

    def test_ci_diagnostic(self):
        log = self.root / "build.log"
        for primary in ("cpp:3: fatal error: cannot convert", "ld: undefined reference to f",
                        "AssertionError: expected 0.001 found 0.002", "cc1plus: Killed"):
            data = ("a.cpp:2: required from here\n" + primary + "\n" + "note: detail\n"*5000).encode()
            log.write_bytes(data)
            result = subprocess.run([sys.executable, "tools/diagnostics.py", log], cwd=self.root,
                                    text=True, capture_output=True, check=True)
            self.assertIn(primary, result.stderr)
            self.assertLess(len(result.stderr), 250)
            self.assertEqual(data, log.read_bytes())

    def test_changes(self):
        self.checkout()
        self.assertIn("No checks selected", self.runner("--changed"))
        self.check.write_text("print(42)")
        self.git("add", "tests/demo/check.py")
        (self.root / "tests/other/check.py").touch()
        plan = self.runner("--changed", "--plan")
        self.assertIn("cli/other", plan)
        self.assertIn("cli/demo", plan)
        self.assertNotIn("unit/demo", plan)
        self.git("commit", "-qm", "second")
        self.assertIn("cli/demo", self.runner("--since", "HEAD^", "--plan"))
        self.assertNotIn("cli/demo", self.runner("--changed", "--plan"))
        (self.root / "src/demo.cpp").write_text("// new")
        self.assertIn("unit/demo", self.runner("--changed", "--plan"))
        (self.root / "src/unknown name.cpp").touch()
        self.assertIn("make check", self.runner("--changed", succeeds=False))
        (self.root / "src/demo.cpp").unlink()
        self.assertIn("make -B check", self.runner("--changed", succeeds=False))
        self.assertFalse(self.ran.exists())

    def test_incremental_units(self):
        # A tiny real build. The unused object would break an indiscriminate link.
        shutil.copy(Path(__file__).resolve().parents[1] / "Makefile", self.root)
        source = self.root / "src/demo.cpp"
        source.write_text("int answer() { return 1; }")
        (self.root / "src/spare.cpp").write_text("int absent(); int spare() { return absent(); }")
        self.check.with_suffix(".cpp").write_text(
            '#include "expected.hpp"\n#ifdef NDEBUG\n#error assertions disabled\n#endif\n'
            'int answer(); int main() { return answer() != expected; }')
        header = self.root / "tests/demo/expected.hpp"
        header.write_text("constexpr int expected = 1;")

        def run_check(*args):
            build = subprocess.run(["make", "-s", "CXXFLAGS=-std=c++20 -DNDEBUG",
                                    "out/check-demo", *args], cwd=self.root,
                                   capture_output=True, text=True)
            self.assertEqual(build.returncode, 0, build.stderr)
            return subprocess.run(["out/check-demo"], cwd=self.root).returncode

        self.assertEqual(run_check(), 0)
        driver = self.root / "out/drivers/check-demo.o"
        compiled = driver.stat().st_mtime_ns
        source.write_text("int answer() { return 2; }")
        self.assertEqual(run_check("-W", "src/demo.cpp"), 1)
        self.assertEqual(driver.stat().st_mtime_ns, compiled)
        header.write_text("constexpr int expected = 2;")
        self.assertEqual(run_check("-W", "tests/demo/expected.hpp"), 0)

    def test_stale(self):
        self.checkout()
        self.check.write_text("open('src/demo.cpp','a').write('// edited while testing')")
        self.assertIn("src/demo.cpp' changed during", self.runner("--changed", succeeds=False))


if __name__ == "__main__":
    unittest.main()
