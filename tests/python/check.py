"""Run a designer's Python study from outside the simulator checkout."""
import itertools
import math
import os
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
MIRCH = Path(sys.argv[1]).absolute()
FAKE = ROOT / "tests/python/fault_worker.py"
sys.path[:0] = [str(ROOT / "python"), str(ROOT / "examples/python")]
from mirch import CaseError, WorkerError, ask_many, study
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
        with self.assertRaisesRegex(WorkerError, "worker exited"):
            with study("exit", mirch=FAKE) as base:
                self.assertTrue(base.ask().complete)


if __name__ == "__main__":
    unittest.main(argv=sys.argv[:1])
