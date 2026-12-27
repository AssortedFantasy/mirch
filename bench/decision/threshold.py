"""Compare first arrivals at every threshold in an interval on paired PWL traces."""
import argparse
from dataclasses import dataclass
from fractions import Fraction as F
import json
from math import isfinite
from pathlib import Path
import sys


@dataclass
class Band:
    lo: F
    hi: F
    left: bool
    right: bool
    choice: str

    def contains(self, x):
        return ((x > self.lo or (self.left and x == self.lo)) and
                (x < self.hi or (self.right and x == self.hi)))

    def reversed(self):
        return Band(-self.hi, -self.lo, self.right, self.left, self.choice)


def append(bands, lo, hi, left, right, choice):
    """All callers supply contiguous cells in order, including singleton ties."""
    if bands and bands[-1].choice == choice:
        bands[-1].hi = hi
        bands[-1].right = right
    else:
        bands.append(Band(lo, hi, left, right, choice))


def inverse(samples, sign, low, high):
    """Each record increase owns the levels (old record, new record].

    Time is affine in level there. Keep the original segment endpoints
    even if it began below the previous record. A plateau or ringing can
    make first arrival discontinuous immediately above a record.
    """
    lines = []
    prev = None
    if not isinstance(samples, list) or len(samples) < 2:
        raise ValueError("expected at least two [seconds, volts] pairs")
    for point in samples:
        if not isinstance(point, list) or len(point) != 2 or any(
                type(v) not in (float, int) or not isfinite(v) for v in point):
            raise ValueError("expected finite [seconds, volts] pairs")
        t, v = point
        if isinstance(t, int) and float(t) != t:
            raise ValueError("time cannot be represented exactly as a binary64 sample")
        v *= sign
        if prev is None:
            if v >= low:
                raise ValueError("start strictly on the approach side of the whole interval")
            record = v
        else:
            t0, v0 = prev
            if t <= t0:
                raise ValueError("sample times must strictly increase")
            if v > record:
                if record < high and v >= low:
                    lines.append((v, v0, t, t0))
                record = v
        prev = t, v
    return lines


def windows(points):
    """Visit each knot and each open interval, never stepping across a jump."""
    previous = None
    for x in points:
        if previous is not None and x > previous:
            yield previous, x, False, (previous + x) / 2
        yield x, x, True, x
        previous = x


def line(segment):
    v, v0, t, t0 = map(F, segment)
    slope = (t - t0) / (v - v0)
    return slope, t - slope * v


def compare(a, b, low, high, margin=0, rising=False):
    if not all(isfinite(x) for x in (low, high, margin)) or high <= low or margin < 0:
        raise ValueError("require low < high and a nonnegative time margin")
    sign = 1 if rising else -1
    if not rising:
        low, high = -high, -low
    lines_a = inverse(a, sign, low, high)
    lines_b = inverse(b, sign, low, high)
    i = j = 0
    pos, closed = low, True
    bands = []
    while i < len(lines_a) and j < len(lines_b):
        end_a, _, ta, ta0 = lines_a[i]
        end_b, _, tb, tb0 = lines_b[j]
        end = min(end_a, end_b, high)
        # The whole voltage interval can often be settled from time
        # order alone. For binary64, rounded addition strictly below a
        # representable endpoint implies exact addition below it too.
        if ta + margin < tb0:
            append(bands, pos, end, closed, True, "A")
        elif tb + margin < ta0:
            append(bands, pos, end, closed, True, "B")
        else:
            # Only the overlapping time boxes need exact inverse lines.
            # Their roots can be closer than the spacing of either trace.
            ma, ca = line(lines_a[i])
            mb, cb = line(lines_b[j])
            m, c = mb - ma, cb - ca
            knots = {F(pos), F(end)}
            if m:
                for threshold in (-margin, margin):
                    root = (F(threshold) - c) / m
                    if pos < root < end:
                        knots.add(root)
            for lo, hi, point, x in windows(sorted(knots)):
                if point and x == pos and not closed:
                    continue
                diff = m*x + c
                choice = "A" if diff > margin else "B" if diff < -margin else "close"
                append(bands, lo, hi, point, point, choice)
        pos, closed = end, False
        if end == high:
            break
        i += end == end_a
        j += end == end_b
    if pos < high:
        append(bands, pos, high, closed, True, "missing")
    for b in bands:
        b.lo, b.hi = F(b.lo), F(b.hi)
    return bands if rising else [b.reversed() for b in reversed(bands)]


def at(bands, x):
    lo, hi = 0, len(bands)
    while lo < hi:
        mid = (lo + hi) // 2
        b = bands[mid]
        if b.contains(x):
            return b.choice
        if b.hi <= x:
            lo = mid + 1
        else:
            hi = mid
    raise ValueError("input comparisons must cover the requested threshold range")


def combine(cases):
    """A strict winner must clear the margin in every supplied pair."""
    if not cases:
        raise ValueError("no trace pairs selected")
    knots = {x for bands in cases.values() for b in bands for x in (b.lo, b.hi)}
    merged = []
    for lo, hi, point, x in windows(sorted(knots)):
        votes = {at(bands, x) for bands in cases.values()}
        if "missing" in votes:
            decision = "missing"
        elif {"A", "B"} <= votes:
            decision = "depends"
        elif "close" in votes:
            decision = "close"
        else:
            decision, = votes
        append(merged, lo, hi, point, point, decision)
    return merged


def encode(b):
    # The rational endpoints disambiguate very narrow intervals and ties.
    return dict(low_V=float(b.lo), high_V=float(b.hi), exact_V=[str(b.lo), str(b.hi)],
                include_low=b.left, include_high=b.right, choice=b.choice)


def report(cases):
    summary = []
    for band in combine(cases):
        x = (band.lo + band.hi) / 2
        examples = {}
        for name, bands in cases.items():
            examples.setdefault(at(bands, x), name)
        summary.append(dict(**encode(band), example_V=float(x), examples=examples))
    return dict(summary=summary, cases={name: list(map(encode, bs)) for name, bs in cases.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pairs", type=Path, help="one JSON object per line with name, a and b")
    parser.add_argument("low", type=float, help="minimum receiver threshold in V")
    parser.add_argument("high", type=float, help="maximum receiver threshold in V")
    parser.add_argument("--margin", type=float, default=0, help="strict delay advantage in seconds")
    parser.add_argument("--rising", action="store_true", help="compare rising arrivals (default falling)")
    parser.add_argument("--match", default="", help="include only names containing this literal text")
    parser.add_argument("--json", action="store_true", help="include per-pair results and exact endpoints")
    args = parser.parse_args()
    cases = {}
    with args.pairs.open() as f:
        for line, text in enumerate(f, 1):
            try:
                row = json.loads(text)
                name = row["name"]
                if not isinstance(name, str) or not name or name in cases:
                    raise ValueError("expected a unique nonempty name")
                if args.match in name:
                    cases[name] = compare(row["a"], row["b"], args.low, args.high,
                                          args.margin, args.rising)
            except (KeyError, TypeError, ValueError, OverflowError) as e:
                raise ValueError(f"line {line}: {e}") from e
    result = report(cases)
    if args.json:
        print(json.dumps(dict(**result, rising=args.rising, margin_s=args.margin), allow_nan=False))
        return
    print(f"{len(cases)} trace pairs, {'rising' if args.rising else 'falling'}, "
          f"required advantage > {args.margin*1e12:g} ps")
    for b in result["summary"]:
        opening, closing = ("[" if b["include_low"] else "("), ("]" if b["include_high"] else ")")
        print(f'{opening}{b["low_V"]:.10g}, {b["high_V"]:.10g}{closing} V   {b["choice"]}')
        if b["choice"] == "depends":
            a, other = b["examples"]["A"], b["examples"]["B"]
            print(f'  At {b["example_V"]:.10g} V, A wins in {a} and B wins in {other}.')


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, OverflowError) as exc:
        sys.exit(f"Threshold comparison failed. {exc}")
