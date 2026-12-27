"""Compare a Mirch nonlinear inductor to flux-coordinate and analytic references.

Voltage drive uses finite ramps so the initial condition is an ordinary DC
solve. For current drive, measure away from voltage jumps at the PWL corners.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import tempfile
from pathlib import Path

from integrators import first_crossing, gl3_integrate_functional, gl3_ode, rk4_ode
from moving_cap_oracle import nl_inductor_current, nl_inductor_energy, nl_inductor_linc
from runner import checked_wave, run_mirch_json, values, wave_integral


VOLTAGE = """V1 in 0 pwl(0 0 5n 1.5 100n 1.5 110n -1.5 200n -1.5)
L1 in 0 l0=1u isat=100m rser=10
.tran to=200n maxstep=2n rtol=1e-6 atol=1e-9
.measure up i(L1) at=100n
.measure reverse i(L1) at=200n
.measure zero i(L1) fall=1 level=0
.measure charge i(V1) integral
.end
"""
CURRENT = """I1 0 coil pwl(0 0 100n .2 300n -.2)
L1 coil 0 l0=1u isat=100m rser=1
.tran to=300n maxstep=1n rtol=1e-3 atol=1e-6
.measure up v(coil) at=50n
.measure flip v(coil) at=150n
.measure reverse v(coil) at=250n
.measure flux v(coil) integral
.end
"""


def voltage_reference():
    # Integrate flux directly. Compare with RK4 in current coordinates,
    # which uses the incremental inductance instead of inverting the flux.
    l0, sat, r, stop = 1e-6, 0.1, 10, 200e-9
    knots = (5e-9, 100e-9, 110e-9)

    def drive(t):
        if t < knots[0]:
            return 1.5*t/knots[0]
        if t < knots[1]:
            return 1.5
        return max(-1.5, 1.5 - 3*(t-knots[1])/(knots[2]-knots[1]))

    def current(y):
        return nl_inductor_current(y[0], l0, sat)

    def di(t, y):
        return [(drive(t) - r*y[0])/nl_inductor_linc(y[0], l0, sat)]

    def dphi(t, y):
        return [drive(t) - r*current(y)]

    ts, ys, stages = gl3_ode(dphi, [0.0], 0, stop, 1024, breakpoints=knots)
    times, currents = rk4_ode(di, [0.0], 0, stop, 4096, breakpoints=knots)
    amps = [current(y) for y in ys]

    def metrics(grid, samples):
        return dict(up=samples[grid.index(knots[1])], reverse=samples[-1],
                    zero=first_crossing(grid, samples, 0, "falling"))

    expected = metrics(ts, amps)
    other = metrics(times, [y[0] for y in currents])
    if (abs(other["up"]-expected["up"]) > 1e-10 or abs(other["reverse"]-expected["reverse"]) > 1e-10
            or abs(other["zero"]-expected["zero"]) > 1e-13):
        raise ArithmeticError(f"Flux and current references disagree {expected} vs {other}")
    expected["charge"] = gl3_integrate_functional(ts, stages, lambda t, y: -current(y))
    expected["energy"] = nl_inductor_energy(amps[-1], l0, sat)
    return expected


def evaluate(exe, current_drive=False, overrides=()):
    with tempfile.TemporaryDirectory() as tmp:
        trace = Path(tmp)/"coil.csv"
        args = ["--generic"] if current_drive else ["--generic", "--trace", str(trace)]
        rc, rows, err, _ = run_mirch_json(exe, [*args, "-", *overrides],
                                         stdin_text=CURRENT if current_drive else VOLTAGE)
        if rc:
            raise ValueError(f"Nonlinear inductor exit {rc} {err[:240]}")
        measured = values(rows[0])
        if current_drive:
            # v = R*i + L_inc(i)*di/dt. The drive has slope ±2 MA/s.
            v = 2 / math.cosh(1)**2
            expected = dict(up=0.1+v, flip=0.1-v, reverse=-0.1-v,
                            flux=1e-8 - 1e-7*math.tanh(2))
            limits = dict(up=5e-4, flip=5e-4, reverse=5e-4, flux=5e-11)
        else:
            expected = voltage_reference()
            with trace.open(newline="") as f:
                reader = csv.reader(f)
                header = next(reader)
                points = [list(map(float, row)) for row in reader]
            ts, w = checked_wave(header, points, ["v(in)", "i(v1)", "i(l1)"], 200e-9)
            work = [(v - 10*i)*i for v, i in zip(w["v(in)"], w["i(l1)"])]
            measured["energy"] = wave_integral(ts, work)
            limits = dict(up=1e-6, reverse=1e-6, zero=1e-12, charge=1e-13, energy=1e-13)
        errors = {k: measured[k]-expected[k] for k in limits}
        return dict(passed=all(abs(errors[k]) <= limits[k] for k in limits),
                    expected=expected, errors=errors, limits=limits, stats=rows[0]["stats"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--current-drive", action="store_true")
    parser.add_argument("--rtol")
    parser.add_argument("--atol")
    args = parser.parse_args()
    controls = [f"tran.{k}={v}" for k, v in [("atol", args.atol), ("rtol", args.rtol)] if v]
    try:
        result = evaluate(args.candidate.resolve(), args.current_drive, controls)
    except (ValueError, ArithmeticError, OSError) as exc:
        raise SystemExit(str(exc)) from exc
    print(json.dumps(result, indent=2, allow_nan=False))
    return int(not result["passed"])


if __name__ == "__main__":
    raise SystemExit(main())
