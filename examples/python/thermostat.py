"""A 10 ms thermostat. Compare predictions against the causal run."""

import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from mirch import study
from mirch.feedback import PwlDrive


DRIVE = PwlDrive(ticks=64, period=.01, ramp=.0001)


def simulate(heater, window=1, equilibrium=None, *, upper=22):
    def thermostat(history):
        last = history[-1]
        return 2 if last.value < 18 else 0 if last.value > upper else last.drive

    def forecast(history, command):
        # Approximate the finite ramp by an immediate voltage step.
        target = equilibrium * (command / 2) ** 2
        return target + (history[-1].value - target) * math.exp(-.1)

    return DRIVE.run(heater, probe="v(@Rh[dt])", unit="K", initial_reading=0,
                     decide=thermostat, lookahead=window,
                     predict=forecast if equilibrium is not None else None)


def circuit():
    return f"""{DRIVE.source("Vcmd h 0")}
Rh h 0 10 rth=100 cth=1m
.tran to={{fb_stop}} maxstep=1m rtol=1e-5 atol=1e-8
.end
"""


def main(mirch):
    with TemporaryDirectory() as folder:
        path = Path(folder) / "heater.cir"
        path.write_text(circuit())
        with study(path, mirch=mirch, generic=True, record=True) as heater:
            baseline = simulate(heater)
            print(f"At 80 ms the rise is {baseline.samples[8].value:.6f} K. "
                  f"Next command {baseline.samples[9].drive:g} V.")
            print("window  forecast  calls  steps  discarded")
            for window, limit in [(1, None), (8, None), (8, 32), (8, 40), (8, 48),
                                  (64, 40), (64, 48)]:
                run = baseline if window == 1 else simulate(heater, window, limit)
                if run.samples != baseline.samples:
                    raise RuntimeError(f"Feedback changed for window={window}, forecast={limit}")
                label = "hold" if limit is None else f"{limit} K"
                print(f"{window:6}  {label:>8}  {run.calls:5}  {run.steps:5}  {run.discarded:9}")

            # A consistent prediction can still give the wrong answer near
            # a threshold. Repeat with a smaller step and tighter tolerances.
            fine = heater.edit("tran.maxstep", "500u").edit("tran.rtol", 1e-6).edit("tran.atol", 1e-9)
            print("With the upper threshold moved to 22.014860 K")
            for name, design in (("nominal", heater), ("refined", fine)):
                points = simulate(design, 64, 40, upper=22.01486).samples
                print(f"{name} at 80 ms {points[8].value:.6f} K, next command {points[9].drive:g} V")


if __name__ == "__main__":
    main(sys.argv[1])
