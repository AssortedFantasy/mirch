"""Recover a passive uniform transmission line from a reciprocal two-port."""

import cmath
from dataclasses import dataclass
import math
from pathlib import Path
from typing import Iterable

from .channel import (Ladder, _anchor, _components, _distributed, _dot, _factor, _ladder,
                      _quantity, _samples, _solve, rlgc)


@dataclass(frozen=True)
class UniformLineFit:
    """Integrated RLGC parameters and errors of the synthesized network."""

    line: Ladder
    min_hz: float
    max_hz: float
    max_flight_s: float
    flight_s: float
    dc_source: str
    fit_error: float
    validation_error: float
    passivity_tol: float
    samples_over_default: int

    def subckt(self, name: str) -> str:
        """Native pin order near, far, common return."""
        header, cards = self.line.subckt(name).split("\n", 1)
        return "\n".join([header,
                          f"* Input gain tolerance {self.passivity_tol}, "
                          f"samples over default {self.samples_over_default}",
                          f"* Uniform line from {self.min_hz} to {self.max_hz} Hz, DC {self.dc_source}",
                          f"* Front delay {self.flight_s} s, assumed upper limit {self.max_flight_s} s",
                          f"* Fit error {self.fit_error}, withheld {self.validation_error}", cards])


def _totals(data):
    # For a uniform reciprocal line with equal references the normalized
    # ABCD diagonal is cosh(gamma), off-diagonals Z and Y times sinhc(gamma).
    # Only invert DC and a low-frequency point where the *principal*
    # solution can be used. High-frequency phase wraps are never inverted.
    s11, s12, s21, s22 = data
    r, t = .5*(s11 + s22), .5*(s12 + s21)
    if abs(t) < 1e-10:
        raise ValueError("Too little transmission to identify a uniform line")
    gamma = cmath.acosh((1 - r*r + t*t)/(2*t))
    h = cmath.sinh(gamma)/gamma if gamma else 1.
    if abs(h) < 1e-10:
        raise ValueError("Uniform line inversion is unresolved near a half wave")
    return ((1+r)**2 - t*t)/(2*t*h), ((1-r)**2 - t*t)/(2*t*h)


def _model(z, y, line=None):
    if line is None:
        r, t = _distributed(z, y)
    else:
        r, t = _ladder(z, y, line.sections, line.method)
    return r, t, t, r


def _refine(rows, r, g, x, y):
    # Fit normalized full-band reactance and susceptance. R and G stay
    # fixed by the independent DC point, even for a noisy S sweep.
    def residual(a, b):
        return _components(v-m for q, data in rows
                           for v, m in zip(data, _model(r+q*a, g+q*b)))

    right = residual(x, y)
    for _ in range(10):
        dx, dy = min(.01*x, 1e-5), min(.01*y, 1e-5)
        if _dot(right, right) <= 1e-26 * len(right):
            break
        columns = [[(lo-hi)/(2*dx) for lo, hi in zip(residual(x-dx, y), residual(x+dx, y))],
                   [(lo-hi)/(2*dy) for lo, hi in zip(residual(x, y-dy), residual(x, y+dy))]]
        a, b = _solve(_factor(columns), right)
        cost = _dot(right, right)
        for trial in range(10):
            u, v = x + a/2**trial, y + b/2**trial
            if not (0 < u < math.inf and 0 < v < math.inf):
                continue
            after = residual(u, v)
            if _dot(after, after) < cost:
                x, y, right = u, v, after
                break
        else:
            break
    return x, y


def _peak(samples, totals, line=None):
    r, l, g, c = totals
    worst = where = 0.
    for f, data in samples:
        s = 1j*math.tau*f
        for value, expected in zip(data, _model(r+s*l, g+s*c, line)):
            error = abs(value-expected)
            if not math.isfinite(error):
                raise ValueError(f"Unresolved uniform line at {f} Hz")
            if error > worst:
                worst, where = error, f
    return worst, where


def fit_uniform_line(path: str | Path, *, mirch: str | Path, ohms: Iterable[float],
                     max_flight_s: float, max_error: float,
                     dc: str | Iterable[Iterable[float]] = "require",
                     method: str = "split", max_sections: int = 1024,
                     passivity_tol: float = 1e-12) -> UniformLineFit:
    """Fit integrated nonnegative R,L,G,C using a known upper bound on sqrt(LC).

    Requires equal real references and a measured or supplied DC matrix.
    Assumes reciprocity, end symmetry, a common return and frequency-independent
    per-length parameters. Test the actual driver independently.
    """
    refs = tuple(_quantity(v, "reference resistance") for v in ohms)
    if len(refs) != 2 or refs[0] != refs[1]:
        raise ValueError("Use two identical reference resistances for a uniform line")
    bound = _quantity(max_flight_s, "upper bound on line flight time in seconds")
    limit = _quantity(max_error, "absolute S error")
    tolerance = _quantity(passivity_tol, "input gain tolerance")
    samples, excess = _samples(path, mirch, refs, (0., 0.), tolerance)
    source, zero = _anchor(samples, 2, dc)
    if not zero:
        raise ValueError("Provide a measured or supplied DC matrix for a uniform line")
    if abs(zero[0]-zero[3]) > 1e-12 or abs(zero[1]-zero[2]) > 1e-12 or zero[1] <= 0:
        raise ValueError("Need a reciprocal, end-symmetric DC matrix with positive transmission")
    if len(samples) < 5:
        raise ValueError("Need at least five frequencies to fit and validate a line")
    start = int(source != "measured")
    training, withheld = samples[start::2], samples[1-start::2]
    if start:
        training.insert(0, (0., zero))
    if (training[1][0] * bound > .25 or
            any((b[0]-a[0])*bound >= .5 for a, b in zip(training, training[1:]))):
        raise ValueError("Require f_first * max_flight_s <= 0.25 and "
                         "max_spacing_hz * max_flight_s < 0.5 on the fitting grid")

    # Normalize impedance to the reference and length to the entire line.
    # Use the highest training point in the first quarter turn as a seed,
    # and extend the fit one octave at a time to avoid cycle slips.
    r, g = (v.real for v in _totals(zero))
    if min(r, g) < -1e-12:
        raise ValueError("DC requires negative resistance or conductance")
    r, g = max(r, 0.), max(g, 0.)
    f0, data = max((row for row in training if row[0]*bound <= .25), key=lambda row: row[0])
    hz = training[-1][0]
    x, y = (v.imag*(hz/f0) for v in _totals(data))
    if not (0 < x < math.inf and 0 < y < math.inf):
        raise ValueError("Could not identify positive line inductance and capacitance")
    end = f0
    while True:
        x, y = _refine([(1j*(f/hz), row) for f, row in training if f <= end], r, g, x, y)
        if end >= hz:
            break
        end = min(2*end, hz)
    l, c = x/(math.tau*hz), y/(math.tau*hz)
    flight = math.sqrt(l) * math.sqrt(c)
    if flight > bound*(1 + 1e-12):
        raise ValueError(f"Identified line flight time {flight} s exceeds the supplied upper bound")
    totals = r, l, g, c
    ideal, where = _peak(training, totals)
    if ideal >= limit:
        raise ValueError(f"Uniform line S error {ideal} at {where} Hz exhausts the {limit} budget")
    ref = refs[0]
    line = rlgc(length_m=1., r_per_m=r*ref, l_per_m=l*ref, g_per_m=g/ref,
                c_per_m=c/ref, ohms=ref, max_hz=samples[-1][0], method=method,
                max_sections=max_sections, max_error=limit-ideal)
    errors = []
    for kind, rows in (("fit", training), ("withheld", withheld)):
        error, where = _peak(rows, totals, line)
        if error > limit:
            raise ValueError(f"{kind} ladder S error {error} at {where} Hz exceeds {limit}")
        errors.append(error)
    return UniformLineFit(line, samples[0][0], samples[-1][0], bound, flight, source,
                          *errors, tolerance, excess)
