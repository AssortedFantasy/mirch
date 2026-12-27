"""Bound the peak sampled voltage over every finite binary drive history."""

import argparse
from bisect import bisect_right
from dataclasses import dataclass, fields
from decimal import Decimal
from fractions import Fraction as Q
from itertools import product
import json
import sys


@dataclass(frozen=True)
class Line:
    z: Q = Q(50)
    source: Q = Q(50, 3)
    load: Q = Q(150)
    clamp: Q | None = None
    threshold: Q = Q(9, 10)
    trip: Q = Q(1)
    phase: Q = Q(1, 2)
    ramp: Q = Q(0)

    def __post_init__(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if value is not None:
                object.__setattr__(self, field.name, Q(value))
        if min(self.z, self.source, self.load, self.trip) <= 0:
            raise ValueError("line and termination impedances and round trip must be positive")
        if self.clamp is not None and self.clamp <= 0:
            raise ValueError("clamp resistance must be positive")
        if self.threshold < 0 or not (0 <= self.phase < 1 and 0 <= self.ramp <= 1):
            raise ValueError("require threshold >= 0, 0 <= phase < 1 and 0 <= ramp <= 1")


class Waves:
    """Map the previous reflected wave and present source drive to a sample."""

    def __init__(self, line):
        self.launch = line.z / (line.source + line.z)
        self.gamma = 1 - 2 * self.launch
        g = 1 + line.z / line.load
        self.slope = Q(2) / g
        self.turn = None
        if line.clamp is not None:
            c = line.z / line.clamp
            self.turn = line.threshold / self.slope
            self.on_slope = Q(2) / (g + c)
            self.offset = c * line.threshold / (g + c)
        self.lo, self.hi = self.invariant()

    def voltage(self, a):
        if self.turn is not None and a > self.turn:
            return self.on_slope * a + self.offset
        return self.slope * a

    def invariant(self):
        # Close the reflected-wave interval [l,h] under *continuous* 0..1 V
        # drives. Each extreme is one of a handful of affine forms in l,h.
        # Try each pair of active forms, then prove closure from the actual law.
        s = self.gamma
        edges = [(s, 0, 0), (0, s, self.launch)]
        if s < 0:
            edges = [(0, s, 0), (s, 0, self.launch)]
        forms = [(Q(0), Q(0), Q(0))]
        pieces = [(self.slope - 1, 0)]
        if self.turn is not None:
            pieces.append((self.on_slope - 1, self.offset))
            forms.append((Q(0), Q(0), self.voltage(self.turn) - self.turn))
        for (a, b, d), (m, c) in product(edges, pieces):
            forms.append((m*a, m*b, m*d + c))
        for (a, b, c), (d, e, f) in product(forms, repeat=2):
            det = (1-a)*(1-e) - b*d
            if not det:
                continue
            lo = (c*(1-e) + b*f) / det
            hi = (f*(1-a) + c*d) / det
            if lo > 0 or hi < 0:
                continue
            incident = [u*lo + v*hi + w for u, v, w in edges]
            if self.turn is not None and incident[0] < self.turn < incident[1]:
                incident.append(self.turn)
            reflected = [self.voltage(x) - x for x in incident] + [Q(0)]
            if min(reflected) == lo and max(reflected) == hi:
                return lo, hi
        raise ArithmeticError("could not enclose the reflected voltage")

    def step(self, drive, wave, final):
        a = self.launch * drive + self.gamma * wave
        v = self.voltage(a)
        return v if final else v-a

    def transfer(self, drive, final):
        xs = [self.lo]
        if self.turn is not None and self.gamma:
            cut = (self.turn - self.launch * drive) / self.gamma
            if self.lo < cut < self.hi:
                xs.append(cut)
        if self.lo < self.hi:
            xs.append(self.hi)
        return [(x, self.step(drive, x, final)) for x in xs]


# Each continuous piecewise-linear function is its ordered knots on [lo,hi].
# Both arguments and values are fractions, including all inserted intersections.
def at(curve, x):
    i = bisect_right(curve, x, key=lambda point: point[0]) - 1
    if i < 0 or x > curve[-1][0]:
        raise ArithmeticError("wave outside proved invariant")
    a, b = curve[i]
    if a == x:
        return b
    c, d = curve[i+1]
    return b + (d-b)*(x-a)/(c-a)


def append(curve, x, y):
    if len(curve) >= 2:
        (a, b), (c, d) = curve[-2:]
        if (d-b)*(x-c) == (y-d)*(c-a):
            curve.pop()
    curve.append((x, y))


def compose(outer, inner):
    # A kink in the suffix can have several preimages under a clamp.
    result = []
    for (a, b), (c, d) in zip(inner, inner[1:]):
        append(result, a, at(outer, b))
        if b == d:
            continue
        knots = outer if b < d else reversed(outer)
        for x, y in knots:
            if b < x < d or d < x < b:
                append(result, a + (c-a)*(x-b)/(d-b), y)
    x, y = inner[-1]
    append(result, x, at(outer, y))
    return result


def maximum(left, right):
    result = []
    for x in sorted({k for curve in (left, right) for k, _ in curve}):
        a, b = at(left, x), at(right, x)
        diff = a-b
        if result and prev_diff * diff < 0:
            fraction = prev_diff / (prev_diff-diff)
            append(result, prev_x + (x-prev_x)*fraction, prev_a + (a-prev_a)*fraction)
        append(result, x, max(a, b))
        prev_x, prev_a, prev_diff = x, a, diff
    return result


def drive(p, b, weight):
    return p + (b-p)*weight


def extend(waves, suffix, echoes, p, b):
    # Work backwards through every echo in this single bit, sharing (p,b).
    curve = suffix[b] if suffix else None
    for weight, final in echoes:
        turn = waves.transfer(drive(p, b, weight), final)
        curve = turn if final else compose(curve, turn)
    return curve


def witness(waves, layers, best):
    # Replay from rest, using the optimum suffix for each branch as a policy.
    wave = Q(0)
    p = 0
    bits = []
    for depth in reversed(range(len(layers))):
        echoes, _ = layers[depth]
        for b in (0, 1):
            x = wave
            for weight, final in reversed(echoes):
                x = waves.step(drive(p, b, weight), x, final)
            value = at(layers[depth-1][1][b], x) if depth else x
            if value == best:
                bits.append(str(b))
                wave, p = x, b
                break
        else:
            raise ArithmeticError("failed to replay optimal pattern")
    return "".join(bits)


def limit_if_repeated(old, new):
    # Check new = offset + scale * old globally across *both* predecessor
    # choices. The next whole period of the recursion commutes with this
    # transformation. A contraction proves the exact infinite-length limit.
    low, high = (op(y for curve in old for _, y in curve) for op in (min, max))
    if low == high:
        return None
    lo, hi = (op(y for curve in new for _, y in curve) for op in (min, max))
    scale = (hi-lo)/(high-low)
    if scale >= 1:
        return None
    offset = lo-scale*low
    for a, b in zip(old, new):
        if len(a) != len(b):
            return None
        if any(x != u or offset+scale*y != v for (x, y), (u, v) in zip(a, b)):
            return None
    return offset/(1-scale)


def solve(line, *, tolerance=Q(1, 1000), limit=256):
    """With tolerance=None, solve the exact fixed-length problem at limit."""
    if limit < 1 or (tolerance is not None and tolerance < 0):
        raise ValueError("require a positive bit limit and nonnegative tolerance")
    waves = Waves(line)
    layers = []
    suffix = None
    t = line.phase
    count = 0
    peak_knots = 0
    supremum = None
    period = line.trip.numerator
    for age in range(limit):
        echoes = []
        while t >= -age:
            weight = min(Q(1), (t+age)/line.ramp) if line.ramp else Q(1)
            echoes.append((weight, count == 0))
            t -= line.trip
            count += 1
        values = []
        for p in (0, 1):
            if p and all(w == 1 for w, _ in echoes):
                values.append(values[0])
            else:
                values.append(maximum(*(extend(waves, suffix, echoes, p, b) for b in (0, 1))))
        suffix = values
        layers.append((echoes, suffix))
        peak_knots = max(peak_knots, *(len(curve) for curve in suffix))
        lower = at(suffix[0], Q(0))
        upper = max(y for curve in suffix for _, y in curve)
        if upper == lower:
            supremum = lower
        elif supremum is None and age >= period:
            # Negative reflections can reverse the slope every period.
            for stride in (period, 2*period):
                if age >= stride:
                    supremum = limit_if_repeated(layers[age-stride][1], suffix)
                    if supremum is not None:
                        break
        if supremum is not None:
            if not lower <= supremum <= upper:
                raise ArithmeticError("repeated policy escaped all-length bounds")
            upper = supremum
        if tolerance is not None and upper-lower <= tolerance:
            break
    bits = witness(waves, layers, lower)
    status = "fixed_length" if tolerance is None else (
        "bounded" if upper-lower <= tolerance else "unresolved")
    return dict(status=status, bits=bits, echoes=count, max_knots=peak_knots,
                peak_V=lower, upper_all_lengths_V=upper, gap_V=upper-lower,
                exact_supremum_V=supremum,
                reflected_min_V=waves.lo, reflected_max_V=waves.hi)


def rational(value):
    try:
        return Q(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise argparse.ArgumentTypeError(f"invalid rational {value}") from exc


def exact_text(value):
    # Large fixed-length searches can exceed Python's integer-to-string limit.
    try:
        return str(value)
    except ValueError:
        return f"{Decimal(value.numerator)}/{Decimal(value.denominator)}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key, help_text in {
        "z": "line impedance (ohms)", "source": "source resistance (ohms)",
        "load": "load resistance (ohms)", "clamp": "optional clamp resistance (ohms)",
        "threshold": "clamp turn-on voltage (V)", "trip": "round trip in bit periods",
        "phase": "sample offset after arrival, in bit periods",
        "ramp": "linear edge duration, in bit periods",
    }.items():
        parser.add_argument("--"+key, type=rational, default=getattr(Line, key), help=help_text)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--bits", type=int, help="optimize this exact length from rest")
    mode.add_argument("--limit", type=int, help="maximum witness length (default 256)")
    parser.add_argument("--tolerance", type=rational, default=None, help="maximum gap in V (default 1mV)")
    args = vars(parser.parse_args())
    bits, limit, tol = (args.pop(k) for k in ("bits", "limit", "tolerance"))
    if bits is not None and tol is not None:
        parser.error("--tolerance applies only to the all-length search")
    try:
        if bits is not None:
            result = solve(Line(**args), limit=bits, tolerance=None)
        else:
            result = solve(Line(**args), limit=256 if limit is None else limit,
                           tolerance=Q(1, 1000) if tol is None else tol)
    except (ArithmeticError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, default=exact_text))
    return int(result["status"] == "unresolved")


if __name__ == "__main__":
    sys.exit(main())
