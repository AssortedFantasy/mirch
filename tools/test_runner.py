"""Exercise the focused runner in a throwaway worktree. No simulator build needed."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


if __package__:
    from . import test as runner
    from .mutations import FAULTS
else:
    import test as runner
    from mutations import FAULTS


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

    def runner(self, *args, succeeds=True, exit_code=None):
        proc = subprocess.run([sys.executable, "tools/test.py", *args], cwd=self.root,
                              capture_output=True, text=True)
        if exit_code is None:
            self.assertEqual(proc.returncode == 0, succeeds, (args, proc.stdout, proc.stderr))
        else:
            self.assertEqual(proc.returncode, exit_code, (args, proc.stdout, proc.stderr))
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

    def test_cli_jobs(self):
        args = ("--no-build", "--test-jobs", "4", "smoke", "cli/demo", "cli/demo/extra")
        plan = self.runner("--plan", *args)
        self.assertEqual(plan, self.runner("--plan", "--no-build", *args[3:]))
        self.assertEqual([line.split()[0] for line in plan.splitlines()],
                         ["smoke", "cli/demo", "cli/demo/extra"])
        self.assertFalse((self.root / "out").exists())
        self.assertIn("must be positive", self.runner("--test-jobs", "0", "demo", succeeds=False))
        self.assertIn("conflicts", self.runner("--rebuild", *args, succeeds=False))
        (self.root / "tests/check.py").write_text("print('smoke')")
        (self.root / "tests/demo/extra.py").write_text("open('out/ran','a').write('extra\\n')")
        self.assertEqual(self.runner(*args), "")
        self.assertCountEqual(self.ran.read_text().splitlines(), ["cli", "extra"])
        self.assertFalse((self.root / "out/mirch").exists())
        self.assertEqual(list((self.root / "out/tests").iterdir()), [])

    @unittest.skipIf(hasattr(os, "sched_getaffinity") and len(os.sched_getaffinity(0)) < 2,
                     "parallel execution needs two available CPUs")
    def test_parallel_failures(self):
        # The first driver can only finish if the second runs concurrently.
        self.check.write_text(
            "import time, pathlib\n"
            "deadline = time.monotonic() + 5\n"
            "while not pathlib.Path('out/started').exists():\n"
            "    assert time.monotonic() < deadline, 'no overlap'\n"
            "    time.sleep(.01)\n"
            "time.sleep(.05)\n"
            "raise AssertionError('first in plan')\n")
        (self.root / "tests/other/check.py").write_text(
            "open('out/started','w').close()\nraise AssertionError('second in plan')")
        (self.root / "tests/demo/extra.py").write_text("open('out/ran','w').close()")
        failure = self.runner("--test-jobs", "2", "cli/demo", "cli/other", "cli/demo/extra",
                              succeeds=False)
        self.assertIn("first in plan", failure)
        self.assertNotIn("second in plan", failure)
        self.assertIn("Replay with python3 tools/test.py cli/demo", failure)
        self.assertFalse(self.ran.exists())
        logs = sorted((self.root / "out/tests").glob("*.log"))
        self.assertEqual(len(logs), 2)
        self.assertIn("first in plan", logs[0].read_text())
        self.assertIn("second in plan", logs[1].read_text())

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

    def test_partial(self):
        self.checkout()
        unknown = self.root / "src/demo_unknown.cpp"
        unknown.touch()
        self.assertIn("Cannot focus", self.runner("--changed", "demo", succeeds=False))
        self.assertFalse(self.ran.exists())
        self.assertIn("Cannot focus", self.runner("--changed", "--partial", succeeds=False))
        self.assertIn("requires", self.runner("--partial", "demo", succeeds=False))
        self.assertIn("Partial selection", self.runner("--changed", "--partial", "demo", exit_code=2))
        self.assertEqual(self.ran.read_text(), "unit\ncli\n")
        self.check.write_text("raise AssertionError('wrong capacitance')")
        self.assertIn("wrong capacitance", self.runner("--changed", "--partial", exit_code=1))
        unknown.unlink()
        self.assertIn("cli/demo", self.runner("--since", "HEAD", "--partial", "--plan"))

    def test_changed_requires_fresh_build(self):
        self.checkout()
        self.runner("demo")
        (self.root / "src/demo.cpp").write_text("// revision after build")
        for base in (("--changed",), ("--since", "HEAD")):
            diagnostic = self.runner(*base, "--no-build", exit_code=2)
            self.assertIn("Omit --no-build", diagnostic)
        self.assertEqual(self.ran.read_text(), "unit\ncli\n")

    def test_partial_parallel(self):
        # A shared source may offer checks by itself. CI must still see an
        # incomplete result even if all parallel CLI commands succeed.
        cli = self.root / "tests/meter/check.py"
        cli.parent.mkdir()
        cli.write_text("open('out/ran','a').write('meter\\n')")
        (self.root / "tests/check.py").write_text("GROUPS = ()")
        self.checkout()
        (self.root / "src/source.cpp").touch()
        args = ("--test-jobs", "2", "--changed", "--partial", "cli/demo")
        self.assertIn("src/source.cpp", self.runner(*args, exit_code=2))
        self.assertCountEqual(self.ran.read_text().splitlines(), ["cli", "meter"])
        cli.write_text("raise AssertionError('meter regression')")
        self.assertIn("meter regression", self.runner(*args, exit_code=1))

    def test_inspect(self):
        self.checkout()
        (self.root / "src/unrelated.cpp").touch()
        (self.root / "src/source.cpp").touch()
        self.assertIn("unit/demo", self.runner("--why", "src/demo.cpp"))
        self.assertIn("make check", self.runner("--why", "src/source.cpp"))
        self.assertIn("make -B check", self.runner("--why", "deleted.cpp"))
        self.assertIn("Unknown check", self.runner("--covers", "cli/deom", succeeds=False))
        self.assertEqual(self.runner("--covers", "unit/demo").splitlines(),
                         ["src/demo.cpp", "tests/demo/check.cpp"])
        report = self.runner("--unmapped")
        self.assertIn("src/unrelated.cpp", report)
        self.assertIn("src/source.cpp", report)
        self.assertNotIn("src/demo.cpp", report)
        self.assertFalse(self.ran.exists())

    def test_source_recommendations(self):
        # New implementations must have at least one useful check. Shared
        # and optional sources can still require a separate integration run.
        checks = runner.catalog()
        aliases = runner.selectors(checks)
        if (runner.ROOT / ".git").exists():
            paths = os.fsdecode(runner.git("ls-files", "-z", "--", "src")).split("\0")
        else:
            paths = [str(p.relative_to(runner.ROOT)) for p in (runner.ROOT / "src").rglob("*")]
        for path in paths:
            if path.endswith((".cpp", ".hpp")) and (runner.ROOT / path).is_file():
                keys, reason = runner.recommendation(path, aliases)
                self.assertTrue(keys, f"{path} has no checks ({reason}). Add a COMPONENTS or SHARED entry.")
        self.assertTrue(runner.recommendation("src/transient.cpp", aliases)[1])
        if "affine" in aliases:
            for path in ("src/parser.cpp", "src/hierarchy.cpp", "src/affine_source.hpp"):
                keys, _ = runner.recommendation(path, aliases)
                self.assertIn("affine", keys)
                self.assertIn("hierarchy", keys)
                self.assertIn("parser", keys)
        if "transient_feedback" in aliases:
            for path in ("src/transient.cpp", "src/transient_feedback.cpp"):
                keys, reason = runner.recommendation(path, aliases)
                self.assertTrue(reason, path)
                self.assertIn("transient_feedback", keys)

    def test_relationships(self):
        # Exercise the real catalog too. A fake discovery tree won't catch
        # a missing CLI_EXTRA entry, renamed driver or stale alias.
        checks = runner.catalog()
        aliases = runner.selectors(checks)
        for path, expected in {
            "src/ac_sensitivity.cpp": ["cli/gradients/ac", "cli/ac", "unit/ports"],
            "src/derived.cpp": ["cli/trig_targ", "unit/mi_derived"],
            "src/meter.cpp": ["unit/meter", "cli/current", "cli/trig_targ", "cli/drain"],
            "src/ac.cpp": ["cli/current", "cli/scoreboard", "cli/magnetics"],
            "src/bias.cpp": ["cli/bias", "cli/drain"],
            "src/corner.cpp": ["cli/current", "cli/corner"],
            "src/probe.hpp": ["cli/current", "cli/drain", "cli/scoreboard"],
            "src/trajectory.cpp": ["cli/current", "cli/trace", "cli/profile"],
            "src/native_measure.hpp": ["cli/trig_targ", "cli/import_spice"],
            "src/stability_cli.hpp": ["cli/stability", "cli/noise"],
            "src/hierarchy.cpp": ["cli/parser", "cli/hierarchy"],
            "src/ac_sensitivity.hpp": ["cli/gradients/ac"],
            "src/physics_ir.cpp": ["unit/compiler", "cli/compiler", "gradients/analog"],
            "src/physics_simd.hpp": ["unit/compiler", "cli/compiler"],
            "src/compiled_plan.cpp": ["unit/compiler", "unit/device"],
            "src/device_plan.hpp": ["unit/compiler", "unit/diode"],
            "src/inspect.cpp": ["cli/terminal", "cli/diagnose", "cli/record"],
            "src/cli_help.hpp": ["cli/help", "cli/terminal"],
            "src/dc_balance.cpp": ["cli/dc", "cli/gradients/ac", "bench/dc-returns"],
            "src/regeneration.cpp": ["unit/transient", "cli/transient"],
            "src/thermal_input.hpp": ["cli/thermal", "cli/thermistor", "cli/gradients/ac"],
            "src/noise_samples.cpp": ["cli/noise_samples"],
            "examples/amplifier/amp.inc": ["cli/amplifier"],
            "tests/current/pad.cir": ["cli/current", "cli/trace"],
            "tests/import_spice/second-pair.cir": ["cli/import_spice"],
            "tests/diagnose/last_update.cir": ["cli/diagnose"],
            "tests/trig_targ/edges.cir": ["cli/trig_targ"],
            "tools/study.py": ["cli/comparison", "cli/study"],
            "bench/noise/hidden.cir": ["cli/stability"],
            "bench/sta/timing.py": ["bench/sta"],
            "tools/modelcheck.py": ["tool/modelcheck"],
            "tools/fuzz/campaign.py": ["tool/fuzz"],
            "bench/verify/runner.py": ["bench/verify"],
            "bench/rc/waveform.py": ["bench/rc"],
            "bench/gradients/thermal_zero.py": ["bench/thermal-zero"],
            "tests/gradients/buffered.cir": ["gradients/analog"],
            "tests/rf/reference.py": ["cli/rf"],
            "tests/logic/race.mi": ["cli/logic/race"],
            "examples/physics/coil.cir": ["cli/compiler", "cli/gradients/ac"],
        }.items():
            with self.subTest(path=path):
                chosen = runner.select(checks, [], [path])
                self.assertLessEqual(set(expected), set(chosen))
        for table in (runner.SOURCE_CHECKS, runner.BROAD_CHECKS, runner.INPUTS):
            for key, names in table.items():
                self.assertFalse(set(names) - aliases.keys(), (key, names))
        for path in ("src/source.cpp", "src/mirch.hpp", "tests/gradients/compact.py", "Makefile"):
            self.assertFalse(runner.affected(path, aliases), path)
        for name, fault in FAULTS.items():
            path = "src/" + fault.source
            with self.subTest(fault=name):
                self.assertEqual((runner.ROOT / path).read_text().count(fault.good), 1)
                unresolved = []
                chosen = runner.select(checks, [], [path], partial=unresolved)
                self.assertIn(fault.check, chosen)
                self.assertEqual(unresolved, [path] if fault.partial else [])
        # A missing check must force review even if other hints survive.
        del checks["cli/gradients/ac"]
        with self.assertRaisesRegex(ValueError, "Cannot focus"):
            runner.select(checks, [], ["src/ac_sensitivity.cpp"])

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


class BuildTest(unittest.TestCase):
    """Exercise the real Makefile with tiny translation units and local model stubs."""

    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        shutil.copy(Path(__file__).resolve().parents[1] / "Makefile", self.root)
        for directory in ("src", "tests/demo", "out/models"):
            (self.root / directory).mkdir(parents=True)
        (self.root / "src/value.hpp").write_text(
            "#ifndef LEVEL\n#define LEVEL 1\n#endif\nint value();\n")
        (self.root / "src/value.cpp").write_text(
            '#include "value.hpp"\n'
            '#ifdef MIRCH_OSDI\n#include "osdi.h"\n#else\n#define OSDI_VALUE 0\n#endif\n'
            '#ifdef MIRCH_BSIM4\nextern "C" int adapter();\n#else\nint adapter() { return 0; }\n#endif\n'
            'int value() { return LEVEL + OSDI_VALUE + adapter(); }\n')
        main = '#include "value.hpp"\nint main() { return LEVEL + value(); }\n'
        (self.root / "src/main.cpp").write_text(main)
        (self.root / "tests/demo/check.cpp").write_text(main)
        self.active = self.root / "out/models/active"

    def make(self, *args, fail=False):
        command = ["make", "-j2", *args]
        result = subprocess.run(command, cwd=self.root, text=True, capture_output=True,
                                env={k: v for k, v in os.environ.items()
                                     if k not in {"CXX", "CXXFLAGS", "CPPFLAGS", "DEVFLAGS", "DEBUG", "NGBUILD",
                                                  "NGSOURCE", "MAKEFLAGS", "MAKELEVEL", "MFLAGS"}})
        self.assertEqual(result.returncode != 0, fail, (args, result.stdout, result.stderr))
        return result.stdout + result.stderr

    def value(self, binary="mirch"):
        return subprocess.run([self.root / "out" / binary], cwd=self.root).returncode

    def test_cache_only_wraps_default_compilation(self):
        cache = self.root / "cache"
        cache.write_text('#!/bin/sh\ncase " $* " in *" -c "*) exec "$@";; *) exit 1;; esac\n')
        cache.chmod(0o755)
        targets = ("all", "dev", "out/check-demo", "out/dev/check-demo")
        commands = self.make("CCACHE=./cache", "V=1", *targets)
        self.assertEqual(commands.count("./cache "), 6)
        self.assertEqual(self.value(), 2)
        # Bypassing the cache does not change the compiler identity or force a rebuild.
        self.make("CCACHE=", "-q", *targets)
        self.assertNotIn("./cache", self.make("CCACHE=./cache", "CXX=c++", "-nB", *targets))

    def test_debug_info_is_opt_in(self):
        targets = ("all", "dev", "out/check-demo", "out/dev/check-demo")
        for flags, symbol in (((), "-g0"), (("DEBUG=1",), "-g"), ((), "-g0")):
            commands = self.make("V=1", *targets, *flags)
            builds = [line.split() for line in commands.splitlines() if " -c " in line]
            self.assertEqual(len(builds), 6)
            for build in builds:
                self.assertIn(symbol, build)
                self.assertIn("-O1" if build[build.index("-o")+1].startswith("out/dev/") else "-O3", build)
            self.make("-q", *targets, *flags)
            for name in ("mirch", "mirch-dev", "check-demo", "dev/check-demo"):
                binary = self.root / "out" / name
                self.assertEqual(self.value(name), 2)
                if shutil.which("readelf"):
                    sections = subprocess.check_output(["readelf", "-SW", binary], text=True)
                    self.assertIn(".symtab", sections)
                    self.assertEqual(".debug_info" in sections, symbol == "-g")
        self.assertIn("DEBUG must be 0 or 1", self.make("DEBUG=2", fail=True))

    def test_config_and_reversion(self):
        targets = ("out/mirch", "out/check-demo")
        self.assertEqual(self.make(*targets), "")
        self.assertEqual(self.value(), 2)
        for option in ("CXXFLAGS=-O1 -g0 -DLEVEL=3", "CPPFLAGS=-DLEVEL=3"):
            self.assertIn("-c src/value.cpp", self.make(*targets, "-n", option))
            self.assertEqual(self.value(), 2)
            self.make(*targets, option)
            self.assertEqual(self.value(), 6)
            self.assertEqual(self.value("check-demo"), 6)
            self.make(*targets)
            self.assertEqual(self.value(), 2)
            self.assertEqual(self.value("check-demo"), 2)
        # A linker-only change must relink even after switching back.
        for args in (("LDFLAGS=-Wl,--as-needed",), ()):
            commands = self.make(*targets, "V=1", *args)
            self.assertIn("-o out/mirch.tmp", commands)
            self.assertIn("-o out/check-demo", commands)
            self.assertNotIn(" -c ", commands)
        # Same name and compiler version, different wrapper bytes.
        wrapper = self.root / "compiler"
        for level in (4, 5):
            wrapper.write_text(f'#!/bin/sh\nexec c++ -DLEVEL={level} "$@"\n')
            wrapper.chmod(0o755)
            self.make("CXX=./compiler")
            self.assertEqual(self.value(), level * 2)
        self.make()
        self.assertEqual(self.value(), 2)

    def test_development_and_deletion(self):
        spare = self.root / "src/spare.cpp"
        spare.write_text("int spare() { return 1; }")
        self.make("all", "out/check-demo", "dev", "out/dev/check-demo", "DEVFLAGS=-DLEVEL=6")
        self.assertEqual(self.value("mirch-dev"), 12)
        self.assertEqual(self.value("dev/check-demo"), 12)
        self.assertEqual(self.value(), 2)
        self.assertEqual(self.value("check-demo"), 2)
        self.assertNotIn("-c src/", self.make("all", "-n"))
        spare.unlink()
        commands = self.make("all", "out/check-demo", "V=1")
        self.assertIn("-o out/mirch.tmp", commands)
        self.assertNotIn("spare.o", commands)
        archive = subprocess.check_output(["ar", "t", "out/testlib.a"], cwd=self.root)
        self.assertNotIn(b"spare.o", archive)
        (self.root / "out/value.o").unlink()
        self.assertIn("-c src/value.cpp", self.make("V=1"))
        with (self.root / "Makefile").open("a") as rules:
            rules.write("\n# revision\n")
        self.assertIn("-c src/main.cpp", self.make("V=1"))

    def test_corner_dependencies(self):
        # out/corner.o and the separate out/corner lab need distinct depfiles.
        lab = self.root / "lab/corner"
        lab.mkdir(parents=True)
        (lab / "grid.cpp").write_text('#include "lab.hpp"\nint main() { return 0; }')
        (lab / "lab.hpp").touch()
        (self.root / "src/corner.cpp").write_text('#include "core.hpp"\n')
        (self.root / "src/core.hpp").touch()
        for first, second in (("out/corner.o", "out/corner"), ("out/corner", "out/corner.o")):
            # -B would also refresh the common settings stamp and force the
            # older object regardless of whether it tracks the right header.
            for target in (first, second):
                (self.root / target).unlink(missing_ok=True)
                self.make(target)
            self.make("-q", first, second)
            core = self.make("-n", "-W", "src/core.hpp", "out/corner.o")
            self.assertIn("-c src/corner.cpp", core)
            grid = self.make("-n", "-W", "lab/corner/lab.hpp", "out/corner")
            self.assertIn("lab/corner/grid.cpp", grid)

    def test_model_selection(self):
        ng = self.root / "out/models/ng"
        osdi = ng / "src/osdi/osdi.h"
        osdi.parent.mkdir(parents=True)
        osdi.write_text("#define OSDI_VALUE 8\n")
        config = ng / "build/src/include/ngspice/config.h"
        config.parent.mkdir(parents=True)
        config.write_text("int adapter(void) { return 16; }\n")
        for subdir in ("include", "spicelib/devices/bsim4", "spicelib/devices/bsim4v5",
                       "spicelib/devices/bsim4v6", "spicelib/devices/bsim4v7"):
            (ng / "src/src" / subdir).mkdir(parents=True)
        model = self.root / "models/bsim4"
        (model / "include/ngspice").mkdir(parents=True)
        (model / "include/ngspice/config.h").touch()
        for name in ("adapter.c", "bsim4.h", "host.h", "revision.c", "bridge.h"):
            (model / name).touch()
        script = model / "build.sh"
        script.write_text('#!/bin/sh\nset -eu\n'
                          'cc -x c -c "$1/build/src/include/ngspice/config.h" -o "$2.o"\n'
                          'ar rcs "$2" "$2.o"\n')
        script.chmod(0o755)
        self.make("all", "osdi", "bsim4", "models")
        self.assertEqual(self.value(), 2)
        for family, expected in (("models", 26), ("osdi", 10), ("bsim4", 18), ("models", 26)):
            self.active.write_text(family + "\n")
            self.make()
            self.assertEqual(self.value(), expected)
        # The C adapter has a separate build stamp.
        self.assertIn("MIRCH_DEBUG=1", self.make("DEBUG=1", "V=1"))
        self.assertIn("MIRCH_DEBUG=0", self.make("V=1"))
        # A newly provisioned snapshot can have older timestamps.
        osdi.write_text("#define OSDI_VALUE 32\n")
        config.write_text("int adapter(void) { return 64; }\n")
        for f in (osdi, config):
            os.utime(f, (1, 1))
        self.make()
        self.assertEqual(self.value(), 98)
        self.active.write_text("osdi models\n")
        self.assertIn("out/models/active", self.make(fail=True))
        self.active.unlink()
        self.make()
        self.assertEqual(self.value(), 2)


if __name__ == "__main__":
    unittest.main()
