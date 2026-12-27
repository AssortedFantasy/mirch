"""Independently scan original trace segments at breakpoints and inside every reported band."""
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
import random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bench" / "decision"))
from threshold import compare, at, combine


def arrival(samples, level, sign):
    for (t0, v0), (t, v) in pairwise(samples):
        if sign*v0 < sign*level <= sign*v:
            return F(t0) + (F(t) - F(t0)) * (level - F(v0)) / (F(v) - F(v0))
    return None


def oracle(a, b, level, sign, margin):
    ta = arrival(a, level, sign)
    tb = arrival(b, level, sign)
    if ta is None or tb is None:
        return "missing"
    if ta + margin < tb:
        return "A"
    if tb + margin < ta:
        return "B"
    return "close"


def check():
    rng = random.Random(9173)
    for sign in (1, -1):
        for _ in range(100):
            def trace():
                return [[-1, -2*sign]] + [[i, rng.randrange(-12, 13)/8] for i in range(1, 13)]
            a, b = trace(), trace()
            margin = rng.choice([0., .125, .1, .002])
            bands = compare(a, b, -1, 1, margin, sign == 1)
            # Probe both sides of each original turning point. Check
            # singletons separately to exercise plateau and exact-tie rules.
            knots = sorted({F(-1), F(1), *(F(y) for _, y in a+b if -1 <= y <= 1),
                            *(x for r in bands for x in (r.lo, r.hi))})
            for x in knots + [(x+y)/2 for x, y in pairwise(knots)]:
                assert sum(r.contains(x) for r in bands) == 1, (x, bands)
                assert at(bands, x) == oracle(a, b, x, sign, F(margin)), (x, bands, a, b)


check()
# A touches 1 V early, rings back, then makes a second (much later) pass.
a = [[0, 0], [1, 1], [2, 1], [3, .5], [6, 2]]
b = [[0, 0], [4, 2]]
bands = compare(a, b, .5, 1.5, rising=True)
assert at(bands, 1) == "A" and at(bands, F(1) + F(1, 10**30)) == "B"
assert combine({"early": bands, "late": compare(b, a, .5, 1.5, rising=True)})[0].choice == "depends"
# A 2^-48-wide decision band would escape an ordinary threshold sweep.
small = compare([[0, 0], [2, 2]], [[-1, 0], [3, 2]], .5, 1.5, 2**-49, rising=True)
assert [s.choice for s in small] == ["B", "close", "A"]
assert small[1].hi - small[1].lo == 2**-48 and small[1].left and small[1].right
for broken in ([], [[0, 0], [0, 2]], [[0, 1], [1, 2]], [[0, 0], [1, float("nan")]]):
    try:
        compare(broken, b, .5, 1.5, rising=True)
        raise AssertionError("invalid input accepted")
    except ValueError:
        pass
