"""Sharp yield from production histograms of a binary resistor bank."""

import argparse
from fractions import Fraction as Q
from math import comb, isclose, isqrt, lcm
from pathlib import Path

from bench.session.study import study

from .bounds import Population


def _critical(poly):
    """Integers near a change in sign of the first difference of a cubic."""
    values = [poly(k) for k in range(4)]
    u, v, w = (y - x for x, y in zip(values, values[1:]))
    # Twice the first difference is a k² + b k + c.
    a = w - 2*v + u
    b = 2*(v - u) - a
    c = 2*u
    scale = lcm(a.denominator, b.denominator, c.denominator)
    a, b, c = (int(t * scale) for t in (a, b, c))
    if a:
        d = b*b - 4*a*c
        if d < 0:
            return
        # Replacing sqrt(d) by its floor moves either root by < 1/2.
        roots = [(-b + sign * isqrt(d)) // (2*a) for sign in (-1, 1)]
    elif b:
        roots = [(-c) // b]
    else:
        return
    for k in roots:
        yield from range(k - 1, k + 3)


def _triple(n, k):
    return {j: Q(comb(k, j), comb(n, j)) for j in (1, 2, 3)}


def _price(n, answer, k, rates):
    """Dual value at a count k, including counts absent from the LP."""
    prices = answer.prices
    value = prices.get(("selected",), 0)
    terms = _triple(n, k)
    for j, (lo, hi) in rates.items():
        value += prices.get((0, j, "hi"), 0) * (terms[j] - hi)
        value += prices.get((0, j, "lo"), 0) * (lo - terms[j])
    return value


def bank(n, first, last, rates=None):
    """Sharp yield for first <= #high <= last. Also return the LP support.

    rates[j] constrains the chance j distinct positions chosen uniformly
    from a random unit are all high. Only j in {1, 2, 3} is supported.
    """
    if any(type(x) is not int for x in (n, first, last)):
        raise ValueError("expected integer counts")
    if not (n >= 3 and 0 <= first <= last <= n):
        raise ValueError("need at least three segments and a nonempty count window")
    if rates is None:
        rates = {j: Q(1, 2**j) for j in (1, 2, 3)}
    if not rates.keys() <= {1, 2, 3}:
        raise ValueError("expected rates for one, two or three positions")
    ends = {0, first - 1, first, last, last + 1, n} - {-1, n + 1}
    counts = ends | {n // 2, (n + 1) // 2}

    def violations(answer, target, facts):
        def price(k):
            return _price(n, answer, k, facts)

        # On each constant-label interval, either an endpoint or an
        # integer near a stationary point gives the worst violation.
        candidates = ends | {k for k in _critical(price) if 0 <= k <= n}
        new = {k for k in candidates if price(k) < target(k)}
        if new & counts:
            raise ArithmeticError("a restricted bound fails on its own support")
        return new

    feasible = False
    while True:
        rows = {k: {**_triple(n, k), "pass": first <= k <= last} for k in sorted(counts)}
        model = Population(rows, rates)
        if not feasible:
            # Extra artificial class with all observed rates at their lower
            # limits ensures a feasible start even for strongly biased bins.
            # Can actual classes carry all probability without that class?
            trial = {k: {**row, "real": True} for k, row in rows.items()}
            dummy = {j: lo for j, (lo, hi) in model.rates.items()}
            trial[None] = {**rows[0], **dummy, "real": False}
            answer = Population(trial, rates).bounds("real")[1]
            if answer.value < 1:
                new = violations(answer, lambda k: 1, model.rates)
                if not new:
                    raise ValueError("no bank population fits the reported rates")
                counts.update(new)
                continue
            feasible = True
        bounds = model.bounds("pass")
        new = set()
        for sign, answer in zip((-1, 1), bounds):
            new.update(violations(answer, lambda k: sign * (first <= k <= last), model.rates))
        if not new:
            return bounds, counts
        counts.update(new)


def check_current(mirch, n, counts):
    """Verify the reduced circuit on every visited count against 1/R."""
    with study(Path(__file__).with_suffix(".mi"), mirch=mirch, experiment="test") as base:
        for k in sorted(counts):
            resistance = 99*n + 2*k
            measured = base.edit("chain.value", f"{resistance}Ohm").ask()
            draw = -measured.value("current", "A")
            if not isclose(draw, 1 / resistance, rel_tol=1e-12):
                raise ArithmeticError(f"{k} high units: {draw} A at {resistance} ohms")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", nargs="?", default="out/mirch")
    parser.add_argument("--segments", type=int, default=2**20)
    parser.add_argument("--counts", type=int, nargs=2, metavar=("FIRST", "LAST"))
    parser.add_argument("--high", nargs=3, action="append", metavar=("J", "LOW", "HIGH"),
                        help="supply rates for J distinct high positions instead of defaults")
    args = parser.parse_args()
    n = args.segments
    if n < 3:
        parser.error("need at least three segments")
    margin = isqrt(4*n - 1)
    first, last = args.counts or ((n - margin + 1) // 2, (n + margin) // 2)
    if not 0 <= first <= last <= n:
        parser.error("require 0 <= FIRST <= LAST <= segments")
    rates = None
    try:
        if args.high:
            rates = {int(j): (lo, hi) for j, lo, hi in args.high}
            if len(rates) < len(args.high):
                parser.error("repeated --high constraint")
        bounds, counts = bank(n, first, last, rates)
    except (ValueError, ZeroDivisionError) as error:
        parser.error(str(error))
    check_current(args.mirch, n, counts)
    print(f"{n} segments, pass at {99*n + 2*first} to {99*n + 2*last} ohms")
    print(f"LP used {len(counts)} of {n+1} count classes")
    for label, result in zip(("Minimum", "Maximum"), bounds):
        print(f"{label} yield {result.value}")
        print("  lot", " ".join(f"{k}={p}" for k, p in result.lots[0].items()))


if __name__ == "__main__":
    main()
