"""Compare sampled control with independent thermal and electrical solutions."""

import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[2]
MIRCH = Path(sys.argv[1]).absolute()
sys.path[:0] = [str(ROOT / "python"), str(ROOT / "examples/python")]
from mirch import CaseError, study
from mirch.feedback import PwlDrive
import thermostat


def heater_oracle():
    # T' + T/tau = 100 V(t)^2. For a linear ramp parameterized on x in
    # [0,1], integrate x^k exp(-ramp/tau * (1-x)) by expanding the exponential.
    # The first omitted term for k=0 is 1e-24/9!.
    tau, ramp, period = .1, .0001, .01

    def moment(k):
        return math.factorial(k) * math.fsum(
            (-ramp / tau) ** j / math.factorial(k + j + 1) for j in range(8))

    a, b, c = map(moment, range(3))
    previous = rise = 0
    for _ in range(64):
        drive = 2 if rise < 18 else 0 if rise > 22 else previous
        delta = drive - previous
        heating = a * previous ** 2 + b * 2 * previous * delta + c * delta ** 2
        end = rise * math.exp(-ramp / tau) + 100 * ramp * heating
        target = 10 * drive ** 2
        rise = target + (end - target) * math.exp(-(period - ramp) / tau)
        yield drive, rise
        previous = drive


DRIVE = PwlDrive(ticks=6, period=.001, ramp=.0001)
RC = "R1 x y 1k\nC1 y 0 1u"


def circuit(parts=RC, options=""):
    return f"""{DRIVE.source("Vcmd x 0")}
{parts}
.tran to={{fb_stop}} maxstep=80u rtol=1e-6 atol=1e-8 {options}
.end
"""


def regulate(plant, **options):
    return DRIVE.run(plant, probe="v(y)", unit="V", initial_reading=0,
                     decide=lambda h: int(h[-1].value < .62), **options)


class FeedbackTest(unittest.TestCase):
    def plant(self, deck, **options):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        path = Path(directory.name) / "plant.cir"
        path.write_text(deck)
        settings = {"generic": True, "record": True} | options
        return study(path, mirch=MIRCH, **settings)

    def test_thermostat(self):
        expected = list(heater_oracle())

        def check(samples, tolerance):
            for i, (point, (drive, rise)) in enumerate(zip(samples[1:], expected, strict=True), 1):
                self.assertAlmostEqual(point.time, i / 100)
                self.assertEqual(point.drive, drive, i)
                self.assertAlmostEqual(point.value, rise, delta=tolerance, msg=f"tick {i}")

        with self.plant(thermostat.circuit()) as heater:
            baseline = thermostat.simulate(heater)
            self.assertEqual(baseline.calls, 64)
            check(baseline.samples, 25e-6)
            for window, estimate, calls in [(8, None, 20), (8, 32, 11), (8, 40, 8),
                                            (8, 48, 11), (64, 40, 1), (64, 48, 11)]:
                run = thermostat.simulate(heater, window, estimate)
                self.assertEqual(run.samples, baseline.samples)
                self.assertEqual(run.calls, calls)
                self.assertEqual(run.discarded == 0, estimate == 40)
            fine = heater.edit("tran.maxstep", "500u").edit("tran.rtol", 1e-6).edit("tran.atol", 1e-9)
            check(thermostat.simulate(fine, 64, 40).samples, 3e-6)
            # The independent solution is just below this edited threshold.
            # A coarse run can turn off too soon even with perfect prediction.
            self.assertLess(expected[7][1], 22.01486)
            near = thermostat.simulate(fine, 64, 40, upper=22.01486)
            self.assertEqual(near.samples[9].drive, 2)

    def test_wrong_second_command(self):
        # The ideal step reaches 0.632 V. A 100 us ramp leaves only 0.613 V.
        def step(history, command):
            return command + (history[-1].value - command) * math.exp(-1)

        with self.plant(circuit()) as rc:
            run = regulate(rc, lookahead=6, predict=step)
            self.assertEqual(run.samples, regulate(rc).samples)
            self.assertEqual((run.calls, run.discarded), (2, 5))
            self.assertGreater(1 - math.exp(-1), .62)
            # Exact ramp response of a 1 ms RC, followed by a 0.9 ms hold.
            v = previous = 0
            for point in run.samples[1:]:
                drive = int(v < .62)
                self.assertEqual(point.drive, drive)
                slope = (drive - previous) / .1
                end = drive - slope + (v - previous + slope) * math.exp(-.1)
                v = drive + (end - drive) * math.exp(-.9)
                self.assertAlmostEqual(point.value, v, delta=1e-6)
                previous = drive

    def test_clock_edit(self):
        # Change the clock, ramp fraction and operating point on a frozen
        # plant. Verify against the independent RC response at the new time.
        slower = PwlDrive(6, period=.002, ramp=.0004, initial_drive=.25)
        with self.plant(circuit()) as rc:
            before = regulate(rc)
            run = slower.run(rc, probe="v(y)", unit="V", decide=lambda h: 1, lookahead=6)
            self.assertEqual(run.calls, 2)  # Held initial solve, then one prediction.
            self.assertEqual(run.samples[0].value, .25)
            self.assertEqual(run.samples[1].time, .002)
            expected = 1 - .75 / .4 * (1 - math.exp(-.4)) * math.exp(-1.6)
            self.assertAlmostEqual(run.samples[1].value, expected, delta=1e-6)
            self.assertEqual(regulate(rc).samples, before.samples)

    def test_extra_measurements(self):
        extra = ".measure never v(y) rise=1 level=2"
        with self.plant(circuit(RC + "\n" + extra)) as rc:
            run = regulate(rc)
            self.assertFalse(run.answer.complete)
            self.assertEqual(run.answer.status("never"), "no_crossing_in_window")
            self.assertEqual(run.answer.value("fb_y6", "V"), run.samples[-1].value)

    def test_future_dependency(self):
        # Removing a hold knot leaves the controller reading a chord that
        # extends into the next interval.
        broken = circuit().replace(" {fb_t1} {fb_u1}", "")
        with self.plant(broken) as rc, self.assertRaisesRegex(ValueError, "accepted sample"):
            regulate(rc, lookahead=2)
        # A private command parameter also used by a different source
        # can rewrite an already accepted sample on a later replay.
        leak = "Vearly y 0 pwl(0 0 .001 {fb_u2})\nR1 y 0 1k"
        with self.plant(circuit(leak)) as plant, self.assertRaisesRegex(ValueError, "tick 1"):
            regulate(plant)

    def test_initial_slope(self):
        with self.plant(circuit("C1 x 0 1n", "init=given")) as plant:
            for volts in (1, 2):
                answer = plant.edit("fb_u1", volts).ask(start="i(Vcmd) at=0")
                self.assertEqual(answer.row["stats"]["sampling"]["start"], [[0, 0]])
                self.assertAlmostEqual(answer.value("start", "A"), -volts * 1e-5)
            with self.assertRaisesRegex(ValueError, "init=given"):
                DRIVE.run(plant, probe="i(Vcmd)", unit="A", initial_reading=-1e-5,
                          decide=lambda h: 1)

    def test_clock_and_inputs(self):
        for ticks, period, ramp in [(False, 1, .1), (0, 1, .1), (2, math.inf, 1),
                                    (2, 1, 1), (2, 1, 0), (2, 1, 1e-30)]:
            with self.assertRaises(ValueError):
                PwlDrive(ticks, period, ramp).source("Vcmd x 0")
        with self.plant(circuit()) as rc:
            for count in (True, 1.5, 0):
                with self.assertRaisesRegex(ValueError, "lookahead"):
                    regulate(rc, lookahead=count)
            with self.assertRaisesRegex(ValueError, "reserves"):
                regulate(rc.edit("FB_u1", "5"))

    def test_rejections(self):
        for option in ({"record": False}, {"generic": False}):
            with self.plant(circuit(), **option) as rc, self.assertRaisesRegex(ValueError, "study"):
                regulate(rc)
        with self.plant(circuit(options="maxsteps=1")) as rc, self.assertRaises(CaseError) as bad:
            regulate(rc, lookahead=6)
        self.assertEqual((bad.exception.code, bad.exception.solve), ("E_STEPS", "failed"))
        with self.plant(circuit()) as rc:
            with self.assertRaisesRegex(ValueError, "prediction"):
                regulate(rc, lookahead=2, predict=lambda h, u: math.nan)
            policy = iter([1, 0])
            with self.assertRaisesRegex(ValueError, "Decision changed"):
                DRIVE.run(rc, probe="v(y)", unit="V", initial_reading=0,
                          decide=lambda h: next(policy))
            with self.assertRaisesRegex(ValueError, "expected A"):
                DRIVE.run(rc, probe="v(y)", unit="A", initial_reading=0, decide=lambda h: 1)
            with self.assertRaisesRegex(ValueError, "tick 0"):
                DRIVE.run(rc, probe="v(y)", unit="V", initial_reading=1, decide=lambda h: 1)
            self.assertEqual(regulate(rc).calls, 6)


if __name__ == "__main__":
    unittest.main(argv=sys.argv[:1])
