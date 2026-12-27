"""What can matched changes break? Exact population bounds for finite support."""

from collections.abc import Mapping
from dataclasses import dataclass
from fractions import Fraction

from ._simplex import maximize


def _rate(value):
    if isinstance(value, (bool, float)):
        raise ValueError("use exact rates such as '0.1' or '1/10'")
    value = Fraction(value)
    if not 0 <= value <= 1:
        raise ValueError("a rate must be in [0, 1]")
    return value


@dataclass
class Answer:
    value: Fraction
    lots: tuple[dict, ...]  # sparse case probabilities, one or two populations
    prices: dict           # nonzero multipliers certifying optimality


class Population:
    """Map each unit or class of units to events. Rates constrain their shares.

    Rows are exhaustive. A missing outcome must be resolved or represented
    explicitly by alternative rows. Rates use exact values or (low, high).
    A class can use Fraction for a known rate within it. The target and
    conditioning events must still be boolean and constant on each class.
    """

    def __init__(self, rows, rates):
        if not rows:
            raise ValueError("at least one possible unit is required")
        self.units = tuple(rows)
        names = rows[self.units[0]].keys()
        for key, row in rows.items():
            if row.keys() != names:
                raise ValueError(f"incomplete event set for {key!r}")
            for v in row.values():
                if type(v) is not bool and not (isinstance(v, Fraction) and 0 <= v <= 1):
                    raise ValueError(f"{key!r} needs boolean events or exact class rates")
        self.events = {name: tuple(row[name] for row in rows.values()) for name in names}
        self.rates = {}
        for name, rate in rates.items():
            lo, hi = map(_rate, rate if isinstance(rate, tuple) else (rate, rate))
            if lo > hi:
                raise ValueError(f"reversed bounds for {name!r}")
            self.rates[name] = lo, hi
            self._event(name)

    def _event(self, name):
        if name is None or name not in self.events:
            raise ValueError(f"unknown event {name!r}")
        return self.events[name]

    def _indicator(self, name):
        values = self._event(name)
        if any(type(v) is not bool for v in values):
            raise ValueError(f"event {name!r} must be constant within each class")
        return values

    def bounds(self, event, *, among=None):
        """Sharp lower and upper shares of event among the selected units."""
        return tuple(self._query(event, among, None, direction) for direction in (-1, 1))

    def ambiguity(self, event, *, among=None, report):
        """Largest gap still possible after one common production report.

        report maps event names to absolute errors on reported shares.
        For a conditional question include the exact selected share too.
        """
        if not isinstance(report, Mapping):
            raise ValueError("report must map observed events to absolute errors")
        return self._query(event, among, report, 1)

    def _query(self, event, among, report, direction):
        n = len(self.units)
        all_units = (1,) * n
        keep = all_units if among is None else self._indicator(among)
        hit = tuple(a * b for a, b in zip(keep, self._indicator(event)))
        paired = report is not None
        empty = (0,) * n if paired else ()

        # x is population mass divided by the selected share. Thus keep.x = 1
        # and every rate constraint can be written with zero right hand side.
        rows = {("selected",): keep + empty}
        for name, (lo, hi) in self.rates.items():
            values = self._event(name)
            for side, row in (("lo", tuple(lo - v for v in values)),
                              ("hi", tuple(v - hi for v in values))):
                rows[0, name, side] = row + empty
                if paired:
                    rows[1, name, side] = empty + row

        if paired:
            # Equal totals mean the two distributions have the same selected
            # fraction. Equal selected mass pins both conditional denominators.
            def match(name, values, gap):
                plus = tuple(v - gap for v in values) + tuple(-v for v in values)
                minus = tuple(-v - gap for v in values) + values
                rows["match", name, "+"] = plus
                rows["match", name, "-"] = minus

            match(None, all_units, 0)
            if among is not None:
                match(among, keep, 0)
            for name, error in report.items():
                if name == among:
                    raise ValueError("the selected share is already reported exactly")
                match(name, self._event(name), 2 * _rate(error))
            objective = hit + tuple(-v for v in hit)
        else:
            objective = tuple(direction * v for v in hit)
        solution = maximize(tuple(rows.values()), objective)
        if solution is None:
            if among is not None:
                self._query(event, None, None, 1)
                raise ValueError(f"no population has positive share of {among!r}")
            raise ValueError("inconsistent population facts")
        mass, dual = solution
        _verify(rows.values(), objective, mass, dual)
        total = sum(mass[:n])
        lots = tuple({k: v / total for k, v in zip(self.units, mass[i:i+n]) if v}
                     for i in range(0, len(mass), n))
        prices = {k: v for k, v in zip(rows, dual) if v}
        return Answer(direction * dual[0], lots, prices)


def _verify(rows, c, x, prices):
    """Check a witness and a supporting inequality without any pivots."""
    def dot(a, b):
        return sum(i * j for i, j in zip(a, b, strict=True))

    values = [dot(row, x) for row in rows]
    if min(x) < 0 or values[0] != 1 or any(y > 0 for y in values[1:]):
        raise ArithmeticError("infeasible population witness")
    if any(p < 0 for p in prices[1:]) or dot(c, x) != prices[0]:
        raise ArithmeticError("inconsistent population bound")
    for col, target in zip(zip(*rows, strict=True), c, strict=True):
        if dot(col, prices) < target:
            raise ArithmeticError("population bound misses a possible case")


def pending(rows, rates, event, *, among=None):
    """Bound a partially evaluated study. Only the target event can be None.

    Unresolved cases can split their population mass between both labels.
    The resulting interval encloses every deterministic completion. Rerun
    a case in todo and repeat until neither witness uses unknown labels.
    """
    expanded = {}
    for unit, row in rows.items():
        for label in ((False, True) if row[event] is None else (row[event],)):
            expanded[unit, label] = {**row, event: label}
    lo, hi = Population(expanded, rates).bounds(event, among=among)
    weight = {}
    for bound in (lo, hi):
        for (unit, _), p in bound.lots[0].items():
            if rows[unit][event] is None:
                weight[unit] = weight.get(unit, 0) + p
    return lo, hi, sorted(weight, key=weight.get, reverse=True)
