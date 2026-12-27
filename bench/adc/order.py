"""Bound sensor error over balanced scan orders and replay a violating order."""

from itertools import combinations
from math import exp, hypot
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "python"))
from mirch import study

LIMIT = 2 / 4096 / 2
RECOVER = exp(-9.8e-6 / (10e3 * 1e-6))


def predict(rmux):
    # During tracking, x' = -(p+q)x + qy and y' = r(x-y).
    # Find the two decay rates, then match initial values and slopes.
    p, q, r = 1 / (10e3 * 1e-6), 1 / (rmux * 1e-6), 1 / (rmux * 10e-12)
    fast = (p + q + r + hypot(p + q - r, 2 * (q * r)**0.5)) / 2
    slow = p * r / fast
    e, f = exp(-slow * 200e-9), exp(-fast * 200e-9)
    k = (e - f) / (fast - slow)
    return RECOVER * (e - k * (p + q - slow)), RECOVER * k * q, k * r, f + k * (fast - r)


def acquire(design, x, previous):
    answer = design.edit("pad", x).edit("previous", previous).ask()
    return RECOVER * answer.value("memory", "V"), answer.value("reading", "V")


def check(label, got, expected):
    if not abs(got - expected) < 1e-10:
        raise ValueError(f"{label}: got {got} V, predicted {expected} V")


def characterize(design, rmux):
    design = design.edit("Rmux.r", rmux)
    a, c = acquire(design, 1, 0)
    b, d = acquire(design, 0, 1)
    for label, got, expected in zip("abcd", (a, b, c, d), predict(rmux)):
        check(f"{rmux} ohm {label}", got, expected)
    if not (0 < a < 1 and c > 0 and d >= c * b > 0):
        raise ValueError("The proof needs positive, decreasing history weights")
    return a, b, c, d


def peaks(coeff, m, frames):
    # x_next = a*x + b*u, reading = c*x + d*u. A frame has m of each sign.
    a, b, c, d = coeff
    cold = d + c * b * (1 - a**(m-1)) / (1 - a)
    boundary = b * (1 - a**m) / ((1 - a) * (1 + a**m))
    carry = c * a**(m-1) * boundary
    return cold, cold - carry, cold + carry * (1 - a**(2*m*frames)), cold + carry


def enumerate_small(coeff, m=4):
    # Check the extremal orders by brute force for short frames.
    a, b, c, d = coeff

    def run(order, x):
        peak = 0
        for i in range(2*m):
            u = 1 if i in order else -1
            peak = max(peak, abs(c*x + d*u))
            x = a*x + b*u
        return x, peak

    orders = list(combinations(range(2*m), m))
    starts = [run(order, 0)[0] for order in orders]
    periodic = [x / (1 - a**(2*m)) for x in starts]
    cold, steady, pair, limit = peaks(coeff, m, 1)
    check("cold", max(run(o, 0)[1] for o in orders), cold)
    check("periodic", max(run(o, x)[1] for o, x in zip(orders, periodic)), steady)
    check("two frames", max(run(o, x)[1] for x in starts for o in orders), pair)
    check("limit", max(run(o, x)[1] for x in periodic for o in orders), limit)


def replay(design, m, frames, expected):
    # Run a fresh electrical solve at each acquisition up to the first bad sample.
    history = ([-1] * m + [1] * m) * frames + [1] * m
    x = 0
    for i, u in enumerate(history, 1):
        x, reading = acquire(design, x, u)
        if i < len(history) and not abs(reading) < LIMIT:
            raise ValueError(f"Unexpected early miss at {i}: {reading} V")
    check(f"reading {i}", reading, expected)
    print(f"  sample {i} after reordering: {reading * 1e6:.6f} µV")


def main():
    deck, exe = HERE / "track.cir", ROOT / "out/mirch"
    with study(deck, mirch=exe) as base, study(deck, mirch=exe, generic=True) as generic:
        for rmux, m, frames in [(1000, 24, 2), (1000, 16, None), (2000, 16, 22)]:
            coeff = characterize(base, rmux)
            characterize(generic, rmux)
            enumerate_small(coeff)
            cold, steady, peak, limit = peaks(coeff, m, frames or 0)
            print(f"{rmux} Ω, {2*m} slots: cold {cold*1e6:.6f}, periodic {steady*1e6:.6f}, "
                  f"arbitrary order supremum {limit*1e6:.6f} µV")
            if not (0 < steady < cold < LIMIT and (limit > LIMIT if frames else limit < LIMIT)):
                raise ValueError("Frame verdict changed")
            if frames:
                prior = peaks(coeff, m, frames - 1)[2]
                if not prior < LIMIT < peak:
                    raise ValueError("First violating frame changed")
                replay(base.edit("Rmux.r", rmux), m, frames, peak)


if __name__ == "__main__":
    main()
