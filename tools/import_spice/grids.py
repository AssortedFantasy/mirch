"""Shared bounds and endpoint checks for native and caller-managed grids."""
from fractions import Fraction
import math
import re

from .source import _code
from .values import NAME, literal, positive


def checked_points(values):
    points = tuple(values)
    if not points or not all(map(math.isfinite, points)):
        raise ValueError("nonfinite or empty grid")
    ascending = points[-1] >= points[0]
    if any((b <= a if ascending else a <= b) for a, b in zip(points, points[1:])):
        raise ValueError("grid points collide after rounding")
    return points


def ac_grid(mode, count, start, stop, limit):
    if not re.fullmatch(r"[1-9][0-9]{0,8}", count):
        raise ValueError("expected an explicit positive AC point count")
    n = int(count)
    values = tuple(positive(t, "Hz") for t in (start, stop))
    a, b = map(Fraction, values)
    if a >= b or n > limit:
        raise ValueError(f"expected an increasing frequency range and at most {limit} points")
    if mode == "lin" and n > 1:
        return values, n
    if mode not in ("dec", "oct"):
        raise ValueError("expected .ac lin with at least two points, dec or oct")
    # Refuse uncertain endpoint conventions. Count complete intervals using
    # the decimal inputs exactly, round each final frequency independently.
    base = 10 if mode == "dec" else 2
    span = b/a
    intervals = 0
    while span > 1:
        span /= base
        intervals += 1
    if span != 1:
        raise ValueError(f"expected a whole number of {'decades' if base == 10 else 'octaves'}")
    if n*intervals+1 > limit:
        raise ValueError(f"AC grid exceeds {limit} points")
    return values, n * intervals + 1


def frequency(mode, count, start, stop, limit):
    values, size = ac_grid(mode, count, start, stop, limit)
    a, b = map(Fraction, values)
    n = int(count)
    if mode == "lin":
        return checked_points(float(a + (b-a)*i/(n-1)) for i in range(n))
    base = 10 if mode == "dec" else 2
    return checked_points(float(a*base**(i//n)) * base**((i % n)/n) for i in range(size))


def dc_grid(rows, name, start, stop, delta, limit):
    if not re.fullmatch(NAME, name) or name[0].lower() not in "vi":
        raise ValueError("expected an independent voltage or current source to sweep")
    source = next((r.detail for r in rows if r.scope == "deck" and r.kind == "device" and r.status == "mapped"
                   and _code(r).split()[0].lower() == name.lower()), "")
    # Mapped sources have two pins and then either a scalar or a named
    # drive. Braced DC and AC expressions can both contain parentheses.
    if not source or re.match(r"[a-zA-Z]+\(", source.split(None, 3)[3]):
        raise ValueError(f"expected an existing DC source named {name} without a transient waveform")
    unit = "V" if name[0].lower() == "v" else "A"
    values = tuple(literal(t, unit) for t in (start, stop, delta))
    a, b, step = map(Fraction, values)
    n = (b-a)/step if step else None
    if not n or n.denominator != 1 or not 0 < n < limit:
        raise ValueError(f"expected a directed DC step landing exactly on stop within {limit} points")
    return unit, values, int(n)+1


def dc(rows, name, start, stop, delta, limit):
    unit, values, size = dc_grid(rows, name, start, stop, delta, limit)
    a, _, step = map(Fraction, values)
    return unit, checked_points(float(a+i*step) for i in range(size))
