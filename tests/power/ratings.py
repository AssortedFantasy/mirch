"""Look for missed limit excursions in high- and low-side programmable loads."""

import argparse
import itertools
import json
from pathlib import Path
import subprocess


def trial(binary, method, rail, bias, ohms, fraction):
    # Eliminate the supply resistor. At normalized time u, the load
    # moves from open circuit to short circuit. Its heat is unchanged by
    # changing polarity and by shifting both ends of the supply.
    scale = rail**2 / ohms
    limit = fraction * (1 - fraction) * scale
    deck = f"""Vbus feed ref {rail}
Vref ref 0 {bias}
Rwire feed pad {ohms}
Iload pad ref pwl(0 0 1u {rail/ohms})
.tran to=1u method={method}
.measure peak p(Iload) max
.measure in p(Iload) rise=1 level={limit}
.measure out p(Iload) fall=1 level={limit}
.measure safe p(Iload) settled upper={limit}
.measure rated p(Iload) settled lower={limit} to=.5u
.measure charge INTEG i(Iload)
.measure heat INTEG p(Iload)
.measure loss INTEG p(Rwire)
.measure source INTEG p(Vbus)
.measure drop FIND v(pad,ref) WHEN p(Iload)={limit} fall=1
"""
    command = subprocess.run([binary, "-"], input=deck, text=True, capture_output=True, timeout=10)
    if command.returncode:
        raise AssertionError((command.stderr, command.stdout[:1200], deck))
    q = {name: row["value"] for name, row in json.loads(command.stdout)["results"].items()}
    timing = max(abs(q[key] - t * 1e-6) for key, t in
                 (("in", fraction), ("rated", fraction), ("out", 1-fraction), ("safe", 1-fraction)))
    energy = max(abs(q[key] / (scale * 1e-6) - p) for key, p in
                 (("heat", 1/6), ("loss", 1/3), ("source", -1/2)))
    static = max(abs(q["peak"]/scale - .25), abs(q["drop"]/rail - fraction),
                 abs(q["charge"] * ohms / (rail*1e-6) - .5))
    if timing > 1e-15 or max(energy, static) > 1e-9:
        raise AssertionError((timing, energy, static, q, deck))
    return timing, energy, static


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    samples = [trial(args.binary.resolve(), *settings) for settings in itertools.product(
        ("sdirk2", "bdf", "trap"), (.125, -1.25, 12), (-48, 0, 48),
        (1, 100, 10000), (.02, .23, .49))]
    if args.show:
        timing, energy, static = map(max, zip(*samples))
        print(f"{len(samples)} load ramps, max timing error {timing:.4g} s, "
              f"normalized energy {energy:.4g}, peak, voltage or charge {static:.4g}")
