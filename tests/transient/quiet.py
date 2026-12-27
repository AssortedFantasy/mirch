"""A statically driven cell should remain at its DC solution through 50 ps."""

import argparse
import itertools
import json
from pathlib import Path
import subprocess


def check(mirch, root, a, b):
    deck = f""".include "{root}/process.inc"
.include "{root}/rvt/schematic/AND2x2_ASAP7_75t_R.inc"
Vdd vdd 0 .7
.temp 25
Vi0 i0 0 {0.7*a}
Vi1 i1 0 {0.7*b}
Xg i0 i1 vdd 0 y AND2x2_ASAP7_75t_R
Cload y 0 2f
.measure low v(y) min
.measure high v(y) max
.tran to=50p maxsteps=300 maxstep=.25p rtol=2e-6 atol=2e-9
.end
"""
    process = subprocess.run([mirch, "--osdi", root / "process.osdi", "-"],
                             input=deck, text=True, capture_output=True, timeout=10)
    if process.returncode:
        raise AssertionError((a, b, process.stderr, process.stdout))
    row = json.loads(process.stdout)
    if row["status"] != "ok" or row["solve"] != "ok":
        raise AssertionError(row)
    low, high = (row["results"][k]["value"] for k in ("low", "high"))
    target = 0.7*(a & b)
    if not (target - .07 <= low <= high <= target + .07 and high-low <= 2e-9):
        raise AssertionError((a, b, target, low, high))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("asap7", type=Path)
    args = parser.parse_args()
    for a, b in itertools.product(range(2), repeat=2):
        check(args.mirch.resolve(), args.asap7.resolve(), a, b)
