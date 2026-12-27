"""Paired trim observations, possible populations and a misleading test."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isclose, log
import random
from pathlib import Path
import sys
from unittest import TestCase

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.session.study import study
from lab.paired.bank import bank, check_current, _price
from lab.paired.bounds import Population, pending, _verify
from lab.paired.trim import characterize, events


def verify_lot(lot, order):
    assert sum(lot.values()) == 1 and min(lot.values()) > 0
    for positions in combinations(range(4), order):
        for outcome in product("LH", repeat=order):
            probability = sum(p for bins, p in lot.items()
                              if tuple(bins[i] for i in positions) == outcome)
            assert probability == Q(1, 2**order)


def test_modes(mirch):
    times = characterize(mirch)
    assert len(times) == 16
    for bins, (before, after) in times.items():
        extra = sum(r for b, r in zip(bins, (10, 20, 30, 30)) if b == "H")
        assert isclose(before, log(2) * (400 + extra) * 1e-9, rel_tol=1e-10)
        assert isclose(after, log(2) * (525 + extra) * .75e-9, rel_tol=1e-10)

    for order in (2, 3):
        model = Population(*events(times, order))
        lo, hi = model.bounds("fails", among="installed")
        assert (lo.value, hi.value) == (0, Q(1, 6))
        for result in (lo, hi):
            lot, = result.lots
            verify_lot(lot, order)
            # Only LLLL and HLLL miss the new window. Only HLLL was installed.
            assert lot.get("HLLL", 0) == Q(3, 4) * result.value
            assert lot.get("HLLL", 0) + lot.get("LLLL", 0) == Q(1, 8)
            if order == 3:
                assert all(k.count("H") % 2 == (result is hi) for k in lot)

        def gap(name, error=0):
            return model.ambiguity("fails", among="installed", report={name: error})

        assert gap("early").value == 0
        assert gap("early", "1/200").value == Q(1, 75)
        fast = gap("fast")
        assert fast.value == (0 if order == 3 else Q(1, 6))
        if order == 2:
            for lot in fast.lots:
                verify_lot(lot, order)
                assert sum(lot.get(k, 0) for k in ("LLLL", "HLLL", "LHLL")) == Q(1, 4)

        # A pending study needn't know every scenario to attain both bounds.
        partial = characterize(mirch, adaptive_order=order)
        assert any(v[1] is None for v in partial.values()) == (order == 2)
        low, high, todo = pending(*events(partial, order), "fails", among="installed")
        assert not todo and (low.value, high.value) == (lo.value, hi.value)


def test_censored():
    rows = {"a": dict(sold=True, fail=False), "b": dict(sold=True, fail=None)}
    rates = {"fail": "1/2"}
    lo, hi, todo = pending(rows, rates, "fail", among="sold")
    # Even a singleton interval could become infeasible on the next query.
    assert lo.value == hi.value == Q(1, 2) and todo == ["b"]
    rows["b"]["fail"] = False
    with TestCase().assertRaisesRegex(ValueError, "inconsistent"):
        pending(rows, rates, "fail", among="sold")

    # Independent intersection bounds when only two marginal rates are known.
    all_four = {(a, b): dict(sold=a, fail=b) for a, b in product((False, True), repeat=2)}
    for sold in (Q(1, 3), Q(3, 4), Q(1)):
        for fail in (Q(0), Q(2, 7), Q(5, 6), Q(1)):
            pop = Population(all_four, dict(sold=sold, fail=fail))
            a, b = pop.bounds("fail", among="sold")
            assert a.value == max(0, fail + sold - 1) / sold
            assert b.value == min(sold, fail) / sold

    pop = Population(all_four, dict(sold=("2/3", "3/4"), fail=("1/2", "3/5")))
    a, b = pop.bounds("fail", among="sold")
    assert (a.value, b.value) == (Q(1, 4), Q(9, 10))
    with TestCase().assertRaisesRegex(ValueError, "positive share"):
        Population(all_four, {"sold": 0}).bounds("fail", among="sold")
    with TestCase().assertRaises(ValueError):
        Population(all_four, {"sold": 0.125})
    with TestCase().assertRaises(ValueError):
        Population({"a": {"fail": None}}, {})
    with TestCase().assertRaises(ValueError):
        Population(all_four, {"sold": ("0.9", "0.8")})
    with TestCase().assertRaisesRegex(ArithmeticError, "misses"):
        _verify([(1, 1)], (0, 1), [1, 0], [0])


def test_bank(mirch):
    n = 2**20
    a, b = n//2 - 1023, n//2 + 1023
    exact, counts = bank(n, a, b)
    assert (exact[0].value, exact[1].value) == (Q(3, 4), 1)
    assert len(counts) < 20
    check_current(mirch, n, counts)
    rates = {1: "1/2", 2: (".24999", ".25001"), 3: (".12499", ".12501")}
    fuzzy, _ = bank(n, a, b, rates)
    assert (fuzzy[0].value, fuzzy[1].value) == (0, 1)
    skew, _ = bank(1024, 481, 543, {1: "1/10", 2: (".00999", ".01001")})
    assert skew[1].value == Q(17777, 24871875)
    with TestCase().assertRaisesRegex(ValueError, "no bank population"):
        bank(101, 30, 80, {1: "1/4", 2: "3/4"})
    with TestCase().assertRaisesRegex(ValueError, "constant"):
        Population({1: {"mixed": Q(1, 2)}}, {}).bounds("mixed")

    # Verify every count, bypassing the integer extremum search. Half the
    # cases have skewed, correlated rates from a hidden four-unit lot.
    rng = random.Random(340)
    for trial in range(16):
        n = rng.randrange(3, 80)
        a = rng.randrange(n + 1)
        b = rng.randrange(a, n + 1)
        rates = {}
        hidden = [rng.randint(0, n) for _ in range(4)]
        for j in (1, 2, 3):
            mean = Q(1, 2**j)
            if trial % 2:
                mean = Q(sum(comb(k, j) for k in hidden), 4 * comb(n, j))
            rates[j] = mean, mean
        answers, _ = bank(n, a, b, rates)
        for sign, result in zip((-1, 1), answers):
            lot, = result.lots
            assert sum(lot.values()) == 1
            assert sum(p for k, p in lot.items() if a <= k <= b) == result.value
            for j in rates:
                total = sum(comb(k, j)*p for k, p in lot.items())
                assert total == comb(n, j)*rates[j][0]
            for k in range(n + 1):
                assert _price(n, result, k, rates) >= sign * (a <= k <= b)

    # The count cannot certify internal voltages. Keep identical current
    # but put the 101 ohm resistor above and then below the first tap.
    deck = Path(__file__).resolve().parents[2] / "bench/fault/divider.mi"
    with study(deck, mirch=mirch, experiment="operating") as base:
        for top, middle in ((101, 99), (99, 101)):
            design = base.edit("dut.Feed.value", f"{top}Ohm")
            design = design.edit("dut.feed.value", f"{middle}Ohm")
            result = design.edit("dut.load.value", "99Ohm").ask(draw="bias.i(supply.p)")
            assert isclose(result.value("draw", "A"), -1/299, rel_tol=1e-12)
            assert isclose(result.value("midpoint", "V"), (299-top)/299, rel_tol=1e-12)


if __name__ == "__main__":
    test_modes(sys.argv[1])
    test_censored()
    test_bank(sys.argv[1])
