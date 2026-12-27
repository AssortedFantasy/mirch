"""Sweep unequal reference impedances on a two-node contact with a differential monitor."""

import argparse
from collections import Counter
from itertools import product
from pathlib import Path
import shlex
import sys
import tempfile

from check import SolveFailure, check, foil, mirch


def grid(extreme):
    ohms = (1e-3, 1, 50, 1e3, 1e6, 1e9)
    if extreme:
        ohms = (1e-15, 1e-12, 1e-9, 1e-6, *ohms, 1e12, 1e15)
    for r, p, x in product(ohms, repeat=3):
        yield r, p, x, 50
        if x != 50:
            yield r, p, 50, x


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--extreme", action="store_true", help="include known unresolved cases")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    exe = args.mirch.resolve()
    counts, examples = Counter(), {}
    with tempfile.TemporaryDirectory() as tmp:
        for values in grid(args.extreme):
            trial = foil(*values)
            try:
                points = list(mirch(exe, trial, Path(tmp)))
                check(trial, points)
            except SolveFailure as exc:
                code, message = exc.args
            except ValueError as exc:
                code, message = "invalid answer", str(exc)
            else:
                counts["ok"] += 1
                continue
            counts[code] += 1
            # Prefer the smallest spread among failures of the same kind.
            ratio = max(values)/min(values)
            if code not in examples or ratio < examples[code][0]:
                examples[code] = (ratio, values, message)
    if args.show or examples:
        print(dict(counts))
    for code, (ratio, values, message) in examples.items():
        print(f"{code} at (r, P, N, Z) = {values} Ω, ratio {ratio:g}. {message}", file=sys.stderr)
    if examples:
        print("Replay", shlex.join(sys.orig_argv), file=sys.stderr)
    return int(bool(examples))


if __name__ == "__main__":
    sys.exit(main())
