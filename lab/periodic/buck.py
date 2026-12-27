#!/usr/bin/env python3
"""Continuous extrema of a PWM-driven ideal buck, with sparse load changes."""

import argparse
import cmath
import json
import math
from dataclasses import dataclass
from itertools import groupby

MAX_WORK = 1_000_000


def positive(*values):
    if not all(math.isfinite(v) and v > 0 for v in values):
        raise ValueError("expected finite positive component values and timing")


def hull_prefix(decay, phase, count):
    """Beyond this prefix the phase states are in its convex hull."""
    theta = abs(math.remainder(phase, math.tau))
    if theta < 1e-7 or theta > math.pi - 1e-7:
        return count  # avoid ill-conditioned coverage or inradius
    cover = math.floor(math.tau / theta) + 2
    # Each direction is within theta/2 of a sampled direction. Round the
    # radius down a little in log space and include one extra cycle.
    gap = -math.log(math.cos(theta / 2)) + 1e-10
    return min(count, cover + math.ceil(gap/decay))


@dataclass(frozen=True)
class Buck:
    L: float = 10e-6
    C: float = 22e-6
    high: float = 12.0
    period: float = 2e-6
    duty: float = 0.4

    def __post_init__(self):
        positive(self.L, self.C, self.high, self.period, self.duty)
        if self.duty >= 1:
            raise ValueError("duty must be below one")

    @property
    def on(self):
        return self.duty * self.period


@dataclass
class Peaks:
    min_v: float = math.inf
    max_v: float = -math.inf
    max_i: float = -math.inf
    max_ripple_v: float = 0.0

    def add_cycle(self, cycle):
        self.min_v = min(self.min_v, cycle.min_v)
        self.max_v = max(self.max_v, cycle.max_v)
        self.max_i = max(self.max_i, cycle.max_i)
        self.max_ripple_v = max(self.max_ripple_v, cycle.max_v - cycle.min_v)


class Orbit:
    """Coordinate z = v + j (i/C - a v)/w rotates and decays about each drive."""

    def __init__(self, circuit, load):
        positive(load)
        self.c = c = circuit
        self.a = a = 0.5 / (load * c.C)
        w2 = 1 / (c.L * c.C) - a*a
        if w2 <= 0:
            raise ValueError("load must give underdamped poles")
        self.w = w = math.sqrt(w2)
        self.rate = complex(-a, -w)
        positive(a, w, a*c.period, w*c.period)
        if w*c.period > 1000 or a*c.period < 1e-10:
            raise ValueError("phase advance or Q outside the experiment's range")
        self.high = c.high * complex(1, a/w)
        self.up = cmath.exp(self.rate * c.on)
        self.down = cmath.exp(self.rate * (c.period - c.on))
        self.turn = cmath.exp(self.rate * c.period)
        self.fixed = self.down * (1 - self.up) * self.high / (1 - self.turn)

    def current(self, z):
        return self.c.C * (self.a*z.real + self.w*z.imag)

    def state(self, i, v):
        return complex(v, (i/self.c.C - self.a*v) / self.w)

    def span(self, z, center, duration, factor, peaks):
        """Check endpoints and both signs of the damped sinusoid's extrema."""
        d = z - center
        end = center + d * factor
        peaks.min_v = min(peaks.min_v, z.real, end.real)
        peaks.max_v = max(peaks.max_v, z.real, end.real)
        peaks.max_i = max(peaks.max_i, self.current(z), self.current(end))
        # dv/dt = Re(rate*d*exp(rate*t)), di/dt = -Re(d*exp(rate*t))/L.
        # Each following stationary value of the same sign is closer to DC.
        tv = ((cmath.phase(self.rate*d) - math.pi/2) % math.pi) / self.w
        ti = ((cmath.phase(d) - math.pi/2) % math.pi) / self.w
        for _ in range(2):
            if tv < duration:
                v = (center + d * cmath.exp(self.rate * tv)).real
                peaks.min_v = min(peaks.min_v, v)
                peaks.max_v = max(peaks.max_v, v)
            if ti < duration:
                i = self.current(center + d * cmath.exp(self.rate * ti))
                peaks.max_i = max(peaks.max_i, i)
            tv += math.pi / self.w
            ti += math.pi / self.w
        return end

    def cycle(self, z):
        peaks = Peaks()
        mid = self.span(z, self.high, self.c.on, self.up, peaks)
        end = self.span(mid, 0j, self.c.period - self.c.on, self.down, peaks)
        return end, peaks

    def recovery(self, z, count):
        """First run of twenty cycle means within one percent of duty*high."""
        target = self.c.duty * self.c.high
        # Volt-second balance gives mean = target - L/T * (i_end - i_start).
        delta = (z - self.fixed) * (self.turn - 1)
        streak = 0
        for n in range(min(count, MAX_WORK)):
            error = self.c.L / self.c.period * self.current(delta)
            streak = streak + 1 if abs(error) <= target * 0.01 else 0
            if streak == 20:
                return n - 19, n + 1
            delta *= self.turn
        if count > MAX_WORK:
            raise ValueError("recovery scan exceeded work limit")
        return None, count


def simulate(cycles, *, circuit=Buck(), load=2.4, initial=None, edits=(), direct=False):
    """Use zero-based (cycle, offset_s, load_ohm) edits and optional (A, V) initial."""
    if type(cycles) is not int or not 1 <= cycles <= 10**15:
        raise ValueError("expected 1 to 10^15 complete cycles")
    orbit = Orbit(circuit, load)
    if initial is not None and not all(map(math.isfinite, initial)):
        raise ValueError("nonfinite initial state")
    z = orbit.fixed if initial is None else orbit.state(*initial)
    peaks = Peaks()
    spans = []
    resolved = 0
    start = 0

    def uniform(stop):
        nonlocal z, resolved
        count = stop - start
        if not count:
            return
        steps = count
        if not direct:
            steps = 1 if z == orbit.fixed else hull_prefix(
                orbit.a*circuit.period, orbit.w*circuit.period, count)
        if not direct and steps > MAX_WORK:
            raise ValueError("extremum search exceeded work limit")
        first, checked = orbit.recovery(z, count)
        spans.append(dict(start=start, end_exclusive=stop, load_ohm=load,
                          recovered=None if first is None else start + first,
                          means_checked=checked, cycles_resolved=steps))
        initial_delta = z - orbit.fixed
        for _ in range(steps):
            z, cycle = orbit.cycle(z)
            peaks.add_cycle(cycle)
        resolved += steps
        if steps < count:
            z = orbit.fixed + initial_delta * cmath.exp(orbit.rate * (count*circuit.period))

    # Never add a sub-cycle offset to a large absolute floating-point time.
    for index, group in groupby(edits, key=lambda edit: edit[0]):
        if type(index) is not int or not start <= index < cycles:
            raise ValueError("edits must be ordered by cycle and within the run")
        uniform(index)
        cycle = Peaks()
        switches = [(circuit.on, None), (circuit.period, None)]
        previous = 0.0
        for _, offset, new_load in group:
            if not previous < offset < circuit.period:
                raise ValueError("edits need increasing offsets inside the cycle")
            positive(new_load)
            switches.append((offset, new_load))
            previous = offset
        t = 0.0
        for offset, new_load in sorted(switches, key=lambda event: event[0]):
            center = orbit.high if t < circuit.on else 0j
            dt = offset - t
            if dt > 0:
                z = orbit.span(z, center, dt, cmath.exp(orbit.rate * dt), cycle)
            if new_load is not None:
                load = new_load
                new = Orbit(circuit, load)
                z = new.state(orbit.current(z), z.real)
                orbit = new
            t = offset
        peaks.add_cycle(cycle)
        resolved += 1
        start = index + 1
    uniform(cycles)
    values = dict(**vars(peaks), end_v=z.real, end_i=orbit.current(z))
    if not all(map(math.isfinite, values.values())):
        raise ValueError("nonfinite state or measurement")
    return dict(cycles=cycles, cycles_resolved=resolved, spans=spans, **values)


def edit_arg(arg):
    cycle, offset, load = arg.split(",")
    return int(cycle), float(offset), float(load)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cycles", type=int, default=10**9)
    parser.add_argument("--load", type=float, default=2.4)
    parser.add_argument("--initial", type=float, nargs=2, metavar=("A", "V"))
    parser.add_argument("--edit", action="append", default=[], type=edit_arg,
                        metavar="CYCLE,OFFSET_S,LOAD_OHM")
    parser.add_argument("--direct", action="store_true", help="resolve every cycle")
    args = parser.parse_args()
    try:
        result = simulate(args.cycles, load=args.load, edits=args.edit,
                          initial=args.initial, direct=args.direct)
        print(json.dumps(result, allow_nan=False))
    except (ValueError, ArithmeticError) as exc:
        parser.error(str(exc))
