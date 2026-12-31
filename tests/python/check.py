"""Run a designer's Python study from outside the simulator checkout."""
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
MIRCH = Path(sys.argv[1]).absolute()
FAKE = ROOT / "tests/python/fault_worker.py"
sys.path[:0] = [str(ROOT / "python"), str(ROOT / "examples/python")]
from mirch import CaseError, WorkerError, ask_many, find_mirch, study
from probe import DECK, delay_bounds
import corners


class ClientTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory(prefix="mirch client ")
        self.addCleanup(directory.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(directory.name)
        self.deck = Path('µ "sensor" \\ trial.mi')
        self.deck.write_text(DECK.read_text() + """
experiment forced {
    drive = V(src, 0, 1V)
    clamp = V(src, 0, 0V)
    dc = op()
    reading = dc.v(pad)
}
""")

    def test_exited_worker_group(self):
        from mirch._worker import Worker
        worker = Worker([sys.executable, "-c", "input()"], Path.cwd())
        self.addCleanup(worker.close)
        with patch("os.killpg", side_effect=PermissionError):
            with self.assertRaises(PermissionError):
                worker.kill()
            worker.proc.stdin.close()
            self.assertEqual(worker.proc.stdout.read(), b"")
            # The child has closed its pipes. Wait for it to be waitable
            # without reaping it until the simulated group signal fails.
            os.waitid(os.P_PID, worker.proc.pid, os.WEXITED | os.WNOWAIT)
            worker.kill()
            self.assertIsNotNone(worker.proc.returncode)

    def test_builder(self):
        import circuit
        circuit.check(self, MIRCH)

    def test_discovery(self):
        # A deck directory's out/mirch cannot shadow the checkout.
        from mirch import _executable
        Path("out").mkdir()
        Path("out/mirch").symlink_to(FAKE)
        with patch.dict(os.environ, MIRCH_BIN=str(MIRCH)):
            self.assertEqual(find_mirch(), MIRCH)
            self.assertEqual(find_mirch(FAKE), FAKE)
            with study(self.deck, experiment="attached") as base:
                self.assertEqual(base.ask(source="mag(tone.v(src))").value("source", "V"), .7)
            os.environ["MIRCH_BIN"] = "absent"
            with self.assertRaisesRegex(FileNotFoundError, "MIRCH_BIN"):
                find_mirch()
            del os.environ["MIRCH_BIN"]
            Path("mirch").symlink_to(FAKE)
            os.environ["PATH"] = str(Path.cwd())
            with patch.object(_executable, "__file__", "repo/python/mirch/_executable.py"):
                self.assertEqual(find_mirch(), Path("mirch").absolute())
                os.environ["PATH"] = ""
                with self.assertRaisesRegex(FileNotFoundError, "MIRCH_BIN"):
                    find_mirch()
                Path("repo/out").mkdir(parents=True)
                Path("repo/out/mirch").symlink_to(MIRCH)
                self.assertEqual(find_mirch(), Path("repo/out/mirch").absolute())

    def test_console(self):
        from mirch import _executable
        wrapper = Path("virtual env/mirch").absolute()
        wrapper.parent.mkdir()
        wrapper.write_text(f"#!{sys.executable}\nfrom mirch._cli import main\nraise SystemExit(main())\n")
        wrapper.chmod(0o755)
        with patch.object(_executable, "__file__", "site-packages/mirch/_executable.py"), \
                patch.dict(os.environ, MIRCH_BIN="", PATH=str(wrapper.parent)):
            with self.assertRaisesRegex(FileNotFoundError, "MIRCH_BIN"):
                find_mirch()
            Path("mirch").symlink_to(MIRCH)
            os.environ["PATH"] += os.pathsep + str(Path.cwd())
            self.assertEqual(find_mirch(), Path("mirch").absolute())

        def launch(engine, *args):
            return subprocess.run([sys.executable, wrapper, *args], capture_output=True, text=True,
                                  input="V1 n 0 1\nR1 n 0 1k\n.op\n", timeout=5,
                                  env=dict(os.environ, PYTHONPATH=str(ROOT / "python"), MIRCH_BIN=str(engine)))
        run = launch(MIRCH, "-", "--ask", "i(R1)")
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(json.loads(run.stdout)["results"]["i(R1)"]["value"], .001)
        self.assertEqual(launch(MIRCH, "--oops").returncode, 2)
        missing = launch(wrapper, "--version")
        self.assertEqual(missing.returncode, 127)
        self.assertFalse(missing.stdout)
        self.assertIn("MIRCH_BIN", missing.stderr)
        self.assertNotIn("Traceback", missing.stderr)
        wrapper.write_text("from mirch._cli import main\nraise SystemExit(main())\n")
        self.assertEqual(launch(wrapper, "--version").returncode, 127)

    def test_outcomes(self):
        with study(self.deck, mirch=MIRCH, experiment="attached", record=True) as base:
            heavy = base.ask()
            light = base.edit("probe.value", "3pF")
            self.deck.write_text("invalid replacement")
            # Invalid bindings, failed solves and missing events are
            # different outcomes. Each leaves the older design usable.
            with self.assertRaises(CaseError) as bad:
                light.edit("lead.value", "1s").ask()
            self.assertEqual((bad.exception.solve, bad.exception.code), ("not_run", "E_UNIT"))
            with self.assertRaises(CaseError) as failed:
                base.experiment("forced").ask()
            self.assertEqual((failed.exception.solve, failed.exception.code), ("failed", "E_CONFLICT"))
            self.assertIn("clamp", failed.exception.row["error"]["message"])
            late = base.edit("storage.value", "11pF").experiment("removed").ask()
            self.assertFalse(late.complete)
            self.assertEqual(late.status("half"), "no_crossing_in_window")
            self.assertAlmostEqual(late.value("final", "V"), -math.expm1(-250 / 1100))
            with self.assertRaises(ValueError):
                late.value("half", "s")
            with self.assertRaises(ValueError):
                late.value("final", "s")
            with self.assertRaises(KeyError):
                late.status("absent")

            with self.assertRaises(ValueError):
                light.ask(broken="tone.v(pad)\rnext -")
            observed = light.ask(source="mag(tone.v(src))")
            self.assertEqual(observed.value("source", "V"), .7)
            self.assertEqual(observed.row["record"]["request"]["overrides"], ["probe.value=3pF"])
            again = base.ask()
            self.assertEqual(again.row["results"], heavy.row["results"])
            self.assertEqual(again.row["record"]["inputs"], heavy.row["record"]["inputs"])
            self.assertEqual(again.row["record"]["request"]["path"], "-")
        with self.assertRaises(RuntimeError):
            base.ask()
        with study(self.deck, mirch=MIRCH) as replacement:
            with self.assertRaises(CaseError):
                replacement.ask()

    def test_first_error(self):
        with study(self.deck, mirch=MIRCH, experiment="removed") as base:
            with self.assertRaises(CaseError):
                base.edit("storage.value", "10s").ask()
            self.deck.unlink()
            self.assertAlmostEqual(base.ask().value("half", "s") * 1e9, 100 * math.log(2))

    def test_independent_asks(self):
        with study(self.deck, mirch=MIRCH, experiment="removed", record=True) as base:
            designs = iter([base.edit("storage.value", "1s"), base,
                            base.edit("storage.value", "11pF"), base.experiment("forced"),
                            base.experiment("attached"), base])
            pending = ask_many(designs, chunk_size=2)
            bad = next(pending)
            self.assertEqual((bad.solve, bad.code), ("not_run", "E_UNIT"))
            self.deck.unlink()
            first, late, failed, tone, repeat = list(pending)
            self.assertEqual([r.row["case"] for r in (bad, first, late, failed, tone, repeat)],
                             list("123456"))
            self.assertFalse(late.complete)
            self.assertEqual(late.status("half"), "no_crossing_in_window")
            self.assertEqual((failed.solve, failed.code), ("failed", "E_CONFLICT"))
            self.assertGreater(tone.value("level", "V"), 0)
            self.assertEqual(first.row["results"], repeat.row["results"])
            self.assertEqual(first.row["results"], base.ask().row["results"])

    def test_bounded_prefetch(self):
        with study(self.deck, mirch=MIRCH, experiment="attached") as base:
            with study(self.deck, mirch=MIRCH) as other:
                with self.assertRaisesRegex(ValueError, "one study"):
                    next(ask_many([base, other]))
            with self.assertRaises(ValueError):
                next(ask_many([base, base.edit("probe.value", "1pF\nnext -")]))
            for size in (True, 0, 129):
                with self.assertRaises(ValueError):
                    next(ask_many([base], chunk_size=size))
            self.assertEqual(list(ask_many([])), [])

            with self.assertRaisesRegex(ValueError, "16 MiB"):
                large = base.edit("probe.value", "1" * (256 * 1024))
                next(ask_many([large] * 128, chunk_size=128))

            consumed = []

            def designs():
                for i in itertools.count():
                    consumed.append(i)
                    yield base

            pending = ask_many(designs(), probes={"source": "mag(tone.v(src))"}, chunk_size=3)
            answer = next(pending)
            self.assertEqual(answer.row["case"], "1")
            self.assertEqual(answer.value("source", "V"), .7)
            self.assertEqual(consumed, [0, 1, 2])
            pending.close()
            # An early break leaves no stray replies in the pipe.
            self.assertEqual(base.ask().row["case"], "4")

    def test_stb(self):
        from copy import deepcopy
        from mirch._worker import validate_reply

        path = Path("feedback.cir")
        # Both transconductances contribute. T = 10 mS / (1 mS + s C).
        path.write_text("""Gf out 0 fb 0 9m
Gr fb 0 out 0 1m
R1 out 0 2k
R2 fb 0 2k
C1 out 0 1u
Vloop out fb 0
.ac freq=1k
.measure x v(out) mag
""")
        with study(path, mirch=MIRCH, record=True) as base:
            report = base.stb("Vloop", band=(10, "1Meg", 7)).ask()
            self.assertTrue(math.isclose(report.row["unity_hz"], math.sqrt(99)/(2*math.pi*.001)))
            self.assertAlmostEqual(report.row["phase_margin_deg"], 180-math.degrees(math.acos(.1)))
            self.assertIsNone(report.row["gain_margin_db"])
            for hz, gain in report.loop_gain():
                expected = 10/(1+2j*math.pi*hz*.001)
                self.assertLess(abs(gain - expected), 1e-10)
            for corrupt in (lambda r: r["points"].pop(),
                            lambda r: r["points"][1].update(real=.5),
                            lambda r: r.update(unity_status="none_in_band")):
                row = deepcopy(report.row)
                corrupt(row)
                args = ["--stb", "--probe", "Vloop", "--band", "10", "1Meg", "7"]
                with self.assertRaises(WorkerError):
                    validate_reply(row, "1", str(path.absolute()), args, "", True)
            self.assertIsNone(base.stb("Vloop").ask().row["phase_margin_deg"])
            with self.assertRaises(ValueError):
                base.stb("Vloop", common_mode=True)
            with self.assertRaises(CaseError):
                base.stb("R1").ask()

        path.write_text(path.read_text().replace(".ac freq=1k", ".ac dec 2 10 1Meg"))
        with study(path, mirch=MIRCH) as base:
            self.assertEqual(len(base.stb("Vloop").ask().loop_gain()), 11)

    def test_pss(self):
        from copy import deepcopy
        from mirch._worker import validate_reply

        path = ROOT / "examples/pss/mixer.cir"
        with study(path, mirch=MIRCH, record=True) as base:
            convert = base.pss("1u", probe="out", wave=True, pac=("Vsig", "100k", 2))
            folded = base.pss("1u", probe="out", pnoise=("Rn", "100k", 2))
            answer = convert.ask()
            # The two signed sidebands are the LO Fourier coefficients
            # filtered at the sum and difference frequencies.
            for band in answer.row["pac"]["sidebands"]:
                k = band["k"]
                gain = -.5j*k/(1+1j*(.1+k)) if abs(k) == 1 else 0j
                self.assertLess(abs(complex(band["re"],band["im"]) - gain), 2e-6)
            with self.assertRaises(ValueError):
                answer.value("base", "V")
            ac, noise = ask_many([convert, folded], jobs=2)
            self.assertEqual(answer.row["pac"], ac.row["pac"])
            power = 4*1.380649e-23*300.15*1e3*.5/1.01
            self.assertTrue(math.isclose(noise.row["pnoise"]["contribution_v2_per_hz"], power, rel_tol=1e-6))
            every = base.pss("1u", probe="out", pnoise=("@all", "100k", 2))
            sample = base.pss("1u", probe="out", pnoise=("@all", "100k", 64), sample_at="125n")
            observed = sample.ask().row
            self.assertEqual(observed["pnoise"]["sample_at_s"], 125e-9)
            self.assertIn("--sample-at", observed["record"]["request"]["analysis"])
            with self.assertRaises(ValueError):
                base.pss("1u", probe="out", sample_at="125n")
            combined = every.ask().row
            self.assertTrue(math.isclose(combined["pnoise"]["contribution_v2_per_hz"],
                                         3*power, rel_tol=1e-6))
            broken = deepcopy(combined)
            broken["pnoise"]["contributors"][1]["sidebands"][2]["re"] = 1.
            with self.assertRaises(WorkerError):
                validate_reply(broken, broken["case"], str(path), every._analysis, "", True)
            for corrupt in (lambda r: r.update(frequency_hz=10.),
                            lambda r: r["wave_s_v"].pop(),
                            lambda r: r["pac"]["sidebands"][0].update(k=7),
                            lambda r: r["pac"]["sidebands"][1].update(output_hz=9.)):
                row = deepcopy(answer.row)
                corrupt(row)
                with self.assertRaises(WorkerError):
                    validate_reply(row, row["case"], str(path), convert._analysis, "", True)
            for opts in (dict(wave=True), dict(period="1u", rise=("lo",0)),
                         dict(period="1u", pac=("Vsig","100k",1)),
                         dict(period="1u", probe="out", pnoise=("Rn","100k",-1))):
                with self.assertRaises(ValueError):
                    base.pss(**opts)
            self.assertEqual(base.ask().value("base", "V"), 0)
        with study(ROOT / "examples/pss/tank.cir", mirch=MIRCH) as base:
            cycle = base.pss(rise=("tank", 0), warmup="16n", probe="tank", wave=True).ask()
            self.assertAlmostEqual(cycle.row["ripple_pp_v"], 4/math.sqrt(3), delta=.001)

        path = ROOT / "examples/pss/phase.cir"
        with study(path, mirch=MIRCH, record=True) as base:
            with self.assertRaises(ValueError):
                base.pss("1u", phase_noise=("@all", "1k", 2))
            with self.assertRaises(ValueError):
                base.pss(rise=("x", 0), warmup="7u", frozen_compact_noise=True)
            sample = base.pss(rise=("x", 0), warmup="7u", crossing_noise=("Rt", "5k", 2),
                              frozen_compact_noise=True).ask()
            self.assertEqual(sample.row["phase_noise"]["compact_assumption"], "frozen_bias")
            self.assertEqual(sample.row["phase_noise"]["method"], "crossing_projection")
            case = base.pss(rise=("x", 0), warmup="7u", phase_noise=("@all", "1k", 2))
            row = case.ask().row
            self.assertAlmostEqual(row["phase_noise"]["ssb_dbc_per_hz"], -108.86724, delta=.001)
            for field in ("phase_rad2_per_hz", "ssb_per_hz", "ssb_dbc_per_hz", "neutral_left"):
                broken = deepcopy(row)
                broken["phase_noise"][field] = 12.
                with self.assertRaises(WorkerError):
                    validate_reply(broken, broken["case"], str(path), case._analysis, "", True)

    def test_sampling_policy(self):
        path = Path("scope.cir")
        path.write_text(".param z=agauss(0,1,1)\nV1 x 0 {z-z}\n.op\n.measure diff v(x)\n")
        with study(path, mirch=MIRCH, record=True, seed=2, sampling="ngspice47") as sample:
            native = sample.sampling("native")
            with self.assertRaises(ValueError):
                sample.sampling("guess")
            a,b,c = ask_many([sample, native, sample],jobs=2)
            self.assertEqual(b.value("diff","V"), 0)
            self.assertNotEqual(a.value("diff","V"), 0)
            self.assertEqual(a.value("diff","V"), c.value("diff","V"))
            self.assertEqual(a.row["record"]["request"]["sampling"], "ngspice47")

    def test_seed(self):
        from copy import deepcopy
        from mirch._worker import validate_reply

        path = Path("random.cir")
        path.write_text(""".param drive=unif(1,.1)
V1 out 0 {drive}
R1 out 0 1k
.op
.measure voltage v(out)
""")
        with study(path, mirch=MIRCH, record=True, seed=0) as base:
            for seed in (-1, 2**64, True, .1):
                with self.assertRaises(ValueError):
                    base.seed(seed)
            first, other, repeat, missing = ask_many(
                [base, base.seed(2**64-1), base.seed(0), base.seed(None)], jobs=3)
            self.assertEqual(first.value("voltage", "V"), repeat.value("voltage", "V"))
            self.assertNotEqual(first.value("voltage", "V"), other.value("voltage", "V"))
            self.assertTrue(.9 <= first.value("voltage", "V") <= 1.1)
            self.assertEqual(missing.code, "E_STOCHASTIC")
            self.assertEqual(first.row["results"], base.ask().row["results"])
            row = deepcopy(first.row)
            row["record"]["request"]["seed"] = 1
            with self.assertRaisesRegex(WorkerError, "seed"):
                validate_reply(row, "1", str(path.absolute()), ["--seed", "0"], "", True)

    def test_ac_sweep(self):
        from copy import deepcopy
        from mirch._worker import validate_reply

        deck = ROOT / "examples/filter.mi"
        with study(deck, mirch=MIRCH, experiment="bandwidth", record=True) as base:
            query = base.ac("dec", 2, "1kHz", "2MHz")
            run, normal, linear, octave = ask_many([
                query, base, base.ac("lin", 3, "1Hz", "5Hz"),
                base.ac("oct", 1, "1Hz", "8Hz")], jobs=2)
            self.assertAlmostEqual(normal.value("lag", "deg"), -45)
            self.assertEqual([f for f, _ in linear.sweep("Hz")], [1, 3, 5])
            self.assertEqual([f for f, _ in octave.sweep("Hz")], [1, 2, 4, 8])
            points = list(run.sweep("Hz"))
            self.assertEqual(len(points), 7)
            for i, (f, point) in enumerate(points):
                self.assertTrue(math.isclose(f, 1000 * 10**(i/2)))
                gain = 1 / math.hypot(1, 2*math.pi*f*1e-6)
                self.assertTrue(math.isclose(point.value("amplitude", "V"), gain))
            with self.assertRaises(ValueError):
                list(run.sweep("V"))
            row = deepcopy(run.row)
            row["sweep"]["points"][2]["value"] += 1
            args = ["--experiment", "bandwidth", "--ac", "dec", "2", "1kHz", "2MHz"]
            with self.assertRaises(WorkerError):
                validate_reply(row, "1", str(deck), args, "bandwidth", True)

    def test_band_observations(self):
        from copy import deepcopy
        from mirch._worker import validate_reply

        path = Path("filter.cir").absolute()
        path.write_text("""V1 in 0 ac 2
R1 in out 1k
C1 out 0 1n
.ac dec 20 1k 1Meg
.measure ac trace vdb(out)
""")
        for record in (False, True):
            with study(path, mirch=MIRCH, record=record) as base:
                query = dict(unity="when vdb(out)=0", phase="find vp(out) when vdb(out)=0")
                a = base.ask(**query)
                self.assertAlmostEqual(a.value("unity", "Hz") / (math.sqrt(3)/(math.tau*1e-6)), 1, delta=.001)
                self.assertAlmostEqual(a.value("phase", "deg"), -60, delta=.03)
                self.assertEqual(a.status("unity"), "ok")
                self.assertGreater(next(a.sweep("Hz"))[1].value("trace", "dB"), 6)
                with self.assertRaises(ValueError):
                    a.value("trace", "dB")
                b = base.edit("C1.c", "10n").ask(**query)
                self.assertAlmostEqual(b.value("unity", "Hz"), a.value("unity", "Hz")/10)
                with self.assertRaises(CaseError):
                    base.ask(invalid="find vm(out) at=1")
                m = base.ask(missing="when vm(out)=3")
                self.assertEqual(m.status("missing"), "no_crossing_in_window")
                self.assertEqual(base.ask(**query).value("phase", "deg"), a.value("phase", "deg"))
                if record:
                    args = [t for k, v in query.items() for t in ("--ask", f"{k} {v}")]
                    validate_reply(a.row, a.row["case"], str(path), args, "", True)
                    for change in ("unit", "missing"):
                        row = deepcopy(a.row)
                        if change == "missing":
                            del row["results"]
                        else:
                            row["results"]["unity"]["unit"] = "V"
                        with self.assertRaises(WorkerError):
                            validate_reply(row, row["case"], str(path), args, "", True)

    def test_nested_sweep(self):
        from copy import deepcopy
        from mirch._worker import validate_reply

        path = Path("nested.cir")
        path.write_text("""Vin drive 0 .4
R1 drive out 1k
Ibias 0 out 0
.dc Vin 0 1 .5 Ibias 1m 0 -.5m
.measure level v(out)
""")
        grid = [(v, i) for i in (.001, .0005, 0) for v in (0, .5, 1)]
        with study(path, mirch=MIRCH, record=True) as base:
            run = base.ask()
            with self.assertRaises(ValueError):
                list(run.sweep("V"))
            self.assertEqual([pair for pair, _ in run.sweep("V", "A")], grid)
            for (v, i), p in run.sweep("V", "A"):
                self.assertAlmostEqual(p.value("level", "V"), v+1000*i)
            for change in (dict(seed="previous"), dict(outer_value=0)):
                row = deepcopy(run.row)
                row["sweep"]["points"][3].update(change)
                with self.assertRaises(WorkerError):
                    validate_reply(row, "1", str(path.absolute()), [], "", True)

    def test_dc_override(self):
        from mirch._worker import _check_axis

        path = Path("op.cir")
        path.write_text("""Vin drive 0 .4
R1 drive out 1k
Ibias 0 out 0
.op
.measure level v(out)
""")
        with study(path, mirch=MIRCH, record=True) as base:
            sweep = base.dc("Vin", 0, 1, .5, outer=("Ibias", "1m", 0, "-.5m"))
            answer = sweep.ask()
            self.assertEqual(len(list(answer.sweep("V", "A"))), 9)
            for (v, i), p in answer.sweep("V", "A"):
                self.assertAlmostEqual(p.value("level", "V"), v+1000*i)
            # Both axes shorten their last step. Exercise stream binding,
            # metadata validation and the host iterator together.
            short = base.dc("Vin", 0, .85, .2, outer=("Ibias", "1m", 0, "-.6m")).ask()
            points = list(short.sweep("V", "A"))
            self.assertEqual(len(points), 18)
            self.assertEqual(points[-1][0], (.85, 0))
            for count in (5, 7):
                with self.assertRaises(ValueError):
                    _check_axis(dict(short.row["sweep"], count=count), False)
            for (v, i), p in points:
                self.assertAlmostEqual(p.value("level", "V"), v+1000*i)
            # The tiny offset can disappear when the solver subtracts
            # the two endpoints right on its snapping threshold.
            stop = 1.0000000000000018
            for sign in (1, -1):
                edge = base.dc("Vin", -sign*1e-20, sign*stop, sign).ask()
                drives = [v for v, _ in edge.sweep("V")]
                self.assertEqual((drives[0], drives[-1]), (-sign*1e-20, sign*stop))
            self.assertAlmostEqual(base.ask().value("level", "V"), .4)

    def test_sensitivity(self):
        from copy import deepcopy
        from mirch._worker import validate_reply

        path = ROOT / "examples/filter.mi"
        for record in (True, False):
            with study(path, mirch=MIRCH, experiment="bandwidth", record=record) as base:
                query = base.sensitivity("dut.c", compact_geometry=False)
                result, normal, invalid, full = ask_many(
                    [query, base, base.sensitivity("unknown"), base.sensitivity()], jobs=2)
                self.assertIsInstance(invalid, CaseError)
                grid = base.ac("dec", 2, "1kHz", "1MHz").sensitivity("dut.c").ask()
                self.assertEqual(len(list(grid.sweep("Hz"))), 7)
                for hz, sample in grid.sweep("Hz"):
                    x = math.tau*hz*1e-6
                    expected = -1e9*x*x/(1+x*x)**1.5
                    slope_at_f = sample.derivative("amplitude", "dut.c", "V")
                    self.assertTrue(math.isclose(slope_at_f,expected), (hz,slope_at_f,expected))
                self.assertNotIn("parameters", normal.row)
                # At wRC=1, d|H|/dC = -1/(2*sqrt(2)*C), d(angle)/dC = -1/(2*C).
                slope = -1/(2*math.sqrt(2)*1e-9)
                self.assertTrue(math.isclose(result.derivative("amplitude", "dut.c", "V"), slope))
                self.assertTrue(math.isclose(full.derivative("amplitude", "dut.store.value", "V"), slope))
                self.assertTrue(math.isclose(result.derivative("lag", "dut.c", "deg"), math.degrees(-.5e9)))
                self.assertAlmostEqual(normal.value("amplitude", "V"), result.value("amplitude", "V"))
                with self.assertRaises(ValueError):
                    result.derivative("lag", "dut.c", "s")
                with self.assertRaises(KeyError):
                    result.derivative("lag", "DUT.C", "deg")
                with self.assertRaises(ValueError):
                    normal.derivative("lag", "dut.c", "deg")
                row = deepcopy(result.row)
                row["results"]["lag"]["derivatives"].clear()
                args = ["--experiment", "bandwidth", "--sensitivity", "--wrt", "dut.c", "--no-compact-geometry"]
                with self.assertRaises(WorkerError):
                    validate_reply(row, "1", str(path), args, "bandwidth", record)

    def test_jacobian_order_and_recovery(self):
        from mirch import Circuit, Differentiable
        circuit = (Circuit().voltage("V1", "in", 0, 1).resistor("R1", "in", "q", 1000)
                   .resistor("R2", "q", 0, 2000).op().measure("v", "v(q)").measure("i", "i(V1)"))
        with Differentiable(circuit, ["r2.r", "R1.r"], {"i": "A", "v": "V"}, mirch=MIRCH) as sim:
            x = [2000, 1000]
            self.assertEqual(sim.parameters, ("r2.r", "R1.r"))
            self.assertEqual(sim.outputs, ("i", "v"))
            y, jac = sim(x)
            self.assertAlmostEqual(y[0], -1/3000)
            self.assertAlmostEqual(y[1], 2/3)
            for row, expected in zip(jac, ((1, 1), (1000, -2000)), strict=True):
                for actual, numerator in zip(row, expected, strict=True):
                    self.assertAlmostEqual(actual*3000**2, numerator)
            with self.assertRaises(CaseError):
                sim([0, 1000])
            self.assertFalse(sim.derivative_scope)
            for bad in ([], [2000], [2000, 1000, 1], [True, 1000], [math.nan, 1], [math.inf, 1]):
                with self.assertRaises(ValueError):
                    sim(bad)
            self.assertEqual(sim(x), (y, jac))
            with self.assertRaises(ValueError):
                sim.value_and_grad(x)
        with self.assertRaises(RuntimeError):
            sim(x)
        with self.assertRaises(ValueError):
            Differentiable(circuit, ["R1.r", "r1.R"], {"i": "A"}, mirch=MIRCH)

    def test_jacobian_units_and_missing_event(self):
        from mirch import Differentiable
        path = ROOT / "examples/filter.mi"
        with Differentiable(path, {"dut.r": "Ohm", "dut.c": "F"}, {"lag": "deg", "amplitude": "V"},
                            experiment="bandwidth", mirch=MIRCH) as sim:
            x = [1000, 1e-9]
            (lag, gain), (phase, mag) = sim(x)
            self.assertAlmostEqual(lag, -45)
            self.assertAlmostEqual(gain, math.sqrt(.5))
            for k, p, m in zip(x, phase, mag, strict=True):
                self.assertAlmostEqual(k*p, math.degrees(-.5))
                self.assertAlmostEqual(k*m, -.5*gain)
        for units, target in (("nF", "V"), ("F", "A")):
            with Differentiable(path, {"dut.c": units}, {"amplitude": target},
                                experiment="bandwidth", mirch=MIRCH) as sim:
                with self.assertRaises(ValueError):
                    sim([1 if units == "nF" else 1e-9])
        with Differentiable(path, {"dut.c": "F"}, {"rise": "s"}, experiment="charge", mirch=MIRCH) as sim:
            with self.assertRaisesRegex(ValueError, "no_crossing"):
                sim([1e-7])
            t, (dt,) = sim.value_and_grad([1e-9])
            self.assertTrue(math.isclose(t, 1e-6*math.log(9), rel_tol=1e-5))
            self.assertTrue(math.isclose(dt, 1e3*math.log(9), rel_tol=5e-4))

    def test_native_sensitivity(self):
        path = Path("divider.cir")
        path.write_text("Vin src 0 1\nRtop src q 1k\nRbot q 0 2k\n.op\n.measure vq v(q)\n")
        with study(path, mirch=MIRCH, record=True) as base:
            answer = base.sensitivity("RTOP.r").ask()
            for field in ("Rtop.r", "rtop.r", "RTOP.r"):
                self.assertAlmostEqual(answer.derivative("vq", field, "V"), -2000/3000**2)

    def test_dc_sweep(self):
        from copy import deepcopy
        from mirch._worker import validate_reply

        path = Path("source.cir")
        path.write_text("""Vdrive g 0 0
M1 out g 0 0 mn
.model mn nmos (vto=.5)
.param low=.75 high=1 inc=.05
.dc Vdrive {low} {high} {inc}
.measure y v(out)
""")
        with study(path, mirch=MIRCH, record=True) as base:
            bad = base.edit("low", "1").edit("high", ".45").edit("inc", "-.05")
            run, failed, again = ask_many([base, bad, base], probes={"drive": "v(g)"})
            self.assertTrue(run.complete)
            self.assertEqual(run.row["sweep"], again.row["sweep"])
            self.assertIsInstance(failed, CaseError)
            self.assertEqual(failed.row["sweep"]["failed_point"], 11)
            self.assertEqual(len(failed.row["sweep"]["points"]), 10)
            self.assertEqual(len(list(run.sweep("V"))), 6)
            for v, p in run.sweep("V"):
                self.assertEqual(p.value("drive", "V"), v)
                self.assertEqual(p.value("y", "V"), 0)
            with self.assertRaises(ValueError):
                list(run.sweep("A"))
            with self.assertRaises(ValueError):
                run.value("drive", "V")

            for corrupt in (lambda axis: axis.update(unit="A"),
                            lambda axis: axis["points"].pop(),
                            lambda axis: axis["points"][2].update(value=.81),
                            lambda axis: axis["points"][1].update(seed="initial"),
                            lambda axis: axis["points"][-1]["results"].pop("y")):
                row = deepcopy(run.row)
                corrupt(row["sweep"])
                with self.assertRaises(WorkerError):
                    validate_reply(row, row["case"], str(path.absolute()), ["--ask", "drive v(g)"], "", True)

    def test_chunk_transport(self):
        for mode, error in [("drift", "input changed"), ("slow-second", "timed out"),
                            ("foreign-second", "expected 2"), ("oversized", "16 MiB"),
                            ("internal-second", "E_INTERNAL")]:
            with study(mode, mirch=FAKE, timeout=1 if mode == "slow-second" else 5,
                       record=True) as base:
                with self.assertRaisesRegex(WorkerError, error):
                    next(ask_many([base, base]))
                with self.assertRaisesRegex(RuntimeError, "closed"):
                    base.ask()
        # The whole chunk exceeds this deadline. Individual rows do not.
        with study("paced", mirch=FAKE, timeout=1) as base:
            self.assertEqual(sum(r.complete for r in ask_many([base] * 6)), 6)
        with study("large", mirch=FAKE, generic=True, timeout=5) as base:
            large = base.edit("R.r", "1" * 160000)
            self.assertTrue(all(r.complete for r in ask_many([large, base])))

    def test_parallel(self):
        with study(self.deck, mirch=MIRCH, record=True, experiment="removed") as base:
            for jobs in (True, 0, -1, 1.5, 129):
                with self.assertRaisesRegex(ValueError, "jobs"):
                    next(ask_many([base], jobs=jobs))
            with self.assertRaisesRegex(ValueError, "single line"):
                next(ask_many([base, base.edit("storage.value", "1pF\n3 -")], jobs=2))
            bad = base.edit("storage.value", "1s")
            late = base.edit("storage.value", "11pF")
            designs = [bad, base, late, base.experiment("forced"), bad, base]
            pending = ask_many(designs, jobs=3, chunk_size=3)
            invalid = next(pending)
            self.assertEqual((invalid.solve, invalid.code), ("not_run", "E_UNIT"))
            self.deck.unlink()
            normal, delayed, failed, rejected, again = pending
            self.assertEqual((failed.solve, failed.code), ("failed", "E_CONFLICT"))
            self.assertEqual(rejected.code, invalid.code)
            self.assertEqual(delayed.status("half"), "no_crossing_in_window")
            self.assertEqual(again.row["results"], normal.row["results"])
            self.assertAlmostEqual(normal.value("half", "s") * 1e9, 100 * math.log(2))
            self.assertEqual([x.row["case"] for x in (invalid, normal, delayed, failed, rejected, again)],
                             list("123456"))
            self.assertEqual(base.ask().row["case"], "7")

    def test_comparison_jobs(self):
        from mirch.comparison import Comparison, Limit

        # Every worker waits for two peers before it can answer. This
        # distinguishes constructor dispatch from a serial run in plan order.
        plan = Comparison({"a": {}, "b": {}, "c": {}}, {"nominal": {}}, {"request": ("", {})},
                          {"constant": Limit(lambda get: 1, "V", at_least=1)}, jobs=3)
        with study("barrier", mirch=FAKE, timeout=5, record=True) as base:
            report = plan.live(base)
            self.assertEqual(len(list(Path().glob("pid-*"))), 3)
            self.assertEqual(list(report["candidates"]), ["a", "b", "c"])

    def test_worker_threads(self):
        for solo in (False, True):
            for limit in (None, "3"):
                with patch.dict(os.environ):
                    os.environ.pop("MIRCH_THREADS", None)
                    if limit:
                        os.environ["MIRCH_THREADS"] = limit
                    with study("threads", mirch=FAKE) as base:
                        if solo:
                            self.assertEqual(base.ask().row["stats"]["threads"], limit)
                        for jobs in (2, 3, 1):
                            rows = ask_many([base] * jobs, jobs=jobs)
                            self.assertEqual([r.row["stats"]["threads"] for r in rows],
                                             [limit or "1"] * jobs)
                    self.assertEqual(os.environ.get("MIRCH_THREADS"), limit)

    def test_parallel_reuse(self):
        # A single worker cannot pass this barrier, even with forged order.
        with study("barrier", mirch=FAKE, timeout=5) as base:
            pending = ask_many(itertools.repeat(base), jobs=3, chunk_size=5)
            pids = [next(pending).row["stats"]["pid"] for _ in range(5)]
            self.assertEqual(len(set(pids)), 3)
            self.assertEqual(pids[3:], pids[:2])
            pending.close()
            rows = list(ask_many([base]*3, jobs=8))
            self.assertEqual([x.row["stats"]["pid"] for x in rows], pids[:3])
            self.assertEqual(base.ask().row["case"], "9")
        for pid in set(pids):
            self.assertFalse(Path(f"/proc/{pid}").exists())

    def test_parallel_drift(self):
        Path("leaf").write_text("R1 in out 1k\nR2 out 0 1k\n")
        Path("test.cir").write_text("Vin in 0 1\n.include leaf\n.op\n.measure v v(out)\n")
        with study("test.cir", mirch=MIRCH) as base:
            self.assertEqual(base.ask().value("v", "V"), .5)
            Path("leaf").write_text("R1 in out 3k\nR2 out 0 1k\n")
            with self.assertRaisesRegex(WorkerError, "input changed"):
                next(ask_many([base, base], jobs=2))
            with self.assertRaisesRegex(RuntimeError, "closed"):
                base.ask()

    def test_parallel_transport(self):
        for mode, error in [("other-build", "solver, module or input changed"),
                            ("foreign-second", "expected 2"), ("oversized", "16 MiB"),
                            ("internal-second", "E_INTERNAL"), ("slow-second", "timed out"),
                            ("stuck-first", "second stream failed")]:
            with self.subTest(mode=mode):
                with study(mode, mirch=FAKE, timeout=1) as base:
                    with self.assertRaisesRegex(WorkerError, error):
                        next(ask_many([base, base], jobs=2))
                    with self.assertRaisesRegex(RuntimeError, "closed"):
                        base.ask()
        with self.assertRaisesRegex(WorkerError, "worker exited"):
            with study("exit", mirch=FAKE) as base:
                list(ask_many([base, base], jobs=2))

    def test_probe(self):
        with study(self.deck, mirch=MIRCH, experiment="attached") as base:
            for r in (100, 70, 50):
                c = 1000 / r - 9
                board = base.edit("lead.value", f"{r}kOhm").edit("storage.value", f"{c}pF")
                heavy = board.ask().value("level", "V")
                truth = r * c * 1e-9 * math.log(2)
                # Every extreme of the light load and the two meter errors.
                for pf in (2, 3, 4):
                    light = board.edit("probe.value", f"{pf}pF").ask().value("level", "V")
                    for a, b in itertools.product((.99, 1.01), repeat=2):
                        lo, hi = delay_bounds(heavy * a, light * b)
                        self.assertLessEqual(lo - 1e-18, truth)
                        self.assertGreaterEqual(hi + 1e-18, truth)
                    if pf == 3:
                        lo, hi = delay_bounds(heavy, light)
                        self.assertEqual(hi < 250e-9, r == 100)
                        self.assertEqual(lo > 250e-9, r == 50)

            # A weaker drive can mimic a different board. Measuring the
            # input in both experiments reveals the broken assumption.
            def readings(design):
                row = design.ask(ref="mag(tone.v(src))")
                return row.value("level", "V"), row.value("ref", "V")

            h, x = readings(base)
            l, y = readings(base.edit("probe.value", "3pF").edit("drive.ac", "420mV"))
            self.assertGreater(delay_bounds(h, l)[0], 250e-9)
            self.assertLess(delay_bounds(h / x, l / y)[1], 250e-9)
            self.assertTrue(base.experiment("removed").ask().complete)

    def test_corners(self):
        corners.check(self, MIRCH)

    def test_transport(self):
        for mode, error in [("slow", "timed out"), ("duplicate", "duplicate JSON"),
                            ("foreign", "expected 1"), ("gone", "worker"),
                            ("drift", "input changed"), ("empty", "missing measurement")]:
            with study(mode, mirch=FAKE, timeout=.5, record=mode != "empty") as base:
                if mode == "drift":
                    self.assertTrue(base.ask().complete)
                with self.assertRaisesRegex(WorkerError, error):
                    if mode == "empty":
                        base.ask(extra="v(pad)")
                    else:
                        base.ask()
                with self.assertRaisesRegex(RuntimeError, "closed"):
                    base.ask()
        with study("large", mirch=FAKE, generic=True, timeout=5) as base:
            self.assertTrue(base.edit("R.r", "1" * 160000).ask().complete)
            self.assertTrue(base.ask().complete)
        with study("module", mirch=FAKE, osdi="custom module.osdi", record=True) as base:
            module = base.ask().row["record"]["osdi"]
            self.assertEqual(module["path"], str(Path("custom module.osdi").absolute()))
        libraries = [Path("custom module.osdi"), "other.osdi"]
        with study("modules", mirch=FAKE, osdi=libraries, record=True) as base:
            recorded = base.ask().row["record"]["osdi"]
            self.assertEqual([x["path"] for x in recorded], [str(Path(p).absolute()) for p in libraries])
        with study("reordered", mirch=FAKE, osdi=libraries, record=True) as base:
            with self.assertRaisesRegex(WorkerError, "load order"):
                base.ask()
        with self.assertRaisesRegex(WorkerError, "worker exited"):
            with study("exit", mirch=FAKE) as base:
                self.assertTrue(base.ask().complete)


if __name__ == "__main__":
    unittest.main(argv=sys.argv[:1])
