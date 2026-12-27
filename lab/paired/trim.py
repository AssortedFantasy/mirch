"""Could a higher-yield trim mode break boards already in service?"""

import argparse
from fractions import Fraction
from itertools import combinations, product
from math import isfinite
from pathlib import Path

from bench.session.study import study

from .bounds import Population, pending


def _board(base, bins):
    for name, delta, level in zip("abcd", (10, 20, 30, 30), bins):
        resistance = 95 if level == "L" else 95 + delta
        base = base.edit(name + ".value", f"{resistance}Ohm")
    return base


def _time(board):
    answer = board.ask().value("half", "s")
    if not isfinite(answer) or answer <= 0:
        raise ValueError("invalid half-rise")
    return answer


def characterize(mirch, *, adaptive_order=None):
    """Return paired times in seconds. Use None for unrequested mode changes."""
    deck = Path(__file__).with_suffix(".mi")
    with study(deck, mirch=mirch, experiment="test") as base:
        boards = {"".join(k): _board(base, k) for k in product("LH", repeat=4)}
        times = {k: (_time(board), None) for k, board in boards.items()}

        def change(key):
            changed = boards[key].edit("trim", "145Ohm").edit("load", "750pF")
            times[key] = times[key][0], _time(changed)

        if adaptive_order is None:
            for key in boards:
                change(key)
        else:
            while True:
                _, _, todo = pending(*events(times, adaptive_order), "fails", among="installed")
                if not todo:
                    break
                change(todo[0])
    return times


def events(measured, order):
    # Fair marginals plus all-high counts through this order determine every
    # corresponding joint histogram by inclusion-exclusion.
    probes = ["".join(g) for i in range(1, order + 1) for g in combinations("abcd", i)]
    rates = {name: Fraction(1, 2**len(name)) for name in probes}
    rates.update(installed="3/4", fails="1/8")
    rows = {}
    for bins, (old, new) in measured.items():
        high = {name for name, level in zip("abcd", bins) if level == "H"}
        row = {name: set(name) <= high for name in probes}
        row.update(installed=280e-9 <= old <= 322e-9,
                   fails=None if new is None else not 280e-9 <= new <= 322e-9,
                   early=old < 280e-9, fast=old < 295e-9)
        rows[bins] = row
    return rows, rates


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", nargs="?", default="out/mirch")
    parser.add_argument("--times", action="store_true", help="show paired observations")
    parser.add_argument("--adaptive", type=int, choices=(1, 2, 3),
                        help="request mode changes on demand given uniform N-way histograms")
    args = parser.parse_args()
    measured = characterize(args.mirch, adaptive_order=args.adaptive)
    if args.times:
        for bins, (old, new) in measured.items():
            result = "unrequested" if new is None else f"{new*1e9:.5f} ns"
            print(f"{bins}  {old*1e9:10.5f} ns  ->  {result}")
    print("Factory facts: 3/4 pass before, 7/8 pass after.")
    if args.adaptive:
        count = sum(new is not None for old, new in measured.values())
        lo, hi, todo = pending(*events(measured, args.adaptive), "fails", among="installed")
        if todo:
            raise RuntimeError("a bound still depends on unresolved outcomes")
        print(f"Uniform {args.adaptive}-way histograms. {count}/16 changed-mode simulations.")
        print(f"Share of installed units lost: {lo.value} to {hi.value}")
        return

    model = Population(*events(measured, 3))
    print("Every triple histogram is uniform.")
    for end, result in zip(("Minimum", "Maximum"), model.bounds("fails", among="installed")):
        print(f"{end} share of installed units lost: {result.value}")
        print("  population", " ".join(f"{k}={v}" for k, v in result.lots[0].items()))
    for order in (3, 2):
        model = Population(*events(measured, order))
        for report in ({"fast": 0}, {"early": 0}, {"early": "1/200"}):
            gap = model.ambiguity("fails", among="installed", report=report)
            print(f"{order}-way facts, {report}: worst remaining gap {gap.value}")


if __name__ == "__main__":
    main()
