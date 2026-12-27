"""Exchange a current excitation and voltage probe on an almost floating RC pair."""

import argparse
import itertools
import json
import math
import subprocess
from pathlib import Path


def deck(sign, resistance, ratio, transpose, reverse):
    # A and B are linked by a parallel RC. B's only other connection
    # is a shunt to ground. Swapping the port roles interchanges whether
    # small voltage drops are needed by a forward or a transpose solve.
    i, sense = ("b", "a") if transpose else ("0", "a,b")
    ends = "b a" if reverse else "a b"
    return f"""Iexc {i} a ac {sign}
Rlink {ends} {resistance:.17g}
Clink {ends} 1n
Rret b 0 {ratio * resistance:.17g}
.ac freq=1Meg
.measure re v({sense}) real
.measure im v({sense}) imag
"""


def measure(binary, text, *edits):
    p = subprocess.run(
        [binary, "--generic", "-", *edits],
        input=text,
        text=True,
        capture_output=True,
        check=False,
        timeout=10,
    )
    report = json.loads(p.stdout)
    if p.returncode or report["status"] != "ok" or report["solve"] != "ok":
        raise RuntimeError((text, edits, report))
    fields = [report["results"][name] for name in ("re", "im")]
    if any(f["unit"] != "V" or f["status"] != "ok" for f in fields):
        raise RuntimeError((text, edits, fields))
    return complex(*(f["value"] for f in fields))


def check(binary):
    omega = math.tau * 1e6
    h = 2**-16
    worst = [0.0, 0.0]
    trials = 0
    for sign, r, ratio, transpose, reverse in itertools.product(
        (1, -1),
        (1.0, 80.0, 800.0),
        (1e10, 1e14, 1e18, 1e24, 1e30),
        (False, True),
        (False, True),
    ):
        text = deck(sign, r, ratio, transpose, reverse)
        nominal = measure(binary, text)
        hi, lo = (
            measure(binary, text, f"Rlink.r={r * (1 + step):.17g}") for step in (h, -h)
        )
        # A unit differential current has zero net drive into Rret.
        # A unit grounded current has the same drop across Rlink and Clink.
        z = 1 / (1 / r + 1j * omega * 1e-9)
        reference = sign * z
        slope = sign * (z / r) ** 2
        observed = (hi - lo) / (2 * h * r)
        for j, (a, b) in enumerate(((nominal, reference), (observed, slope))):
            error = abs(a / b - 1)
            if not error <= (1e-10, 5e-8)[j]:
                raise AssertionError(
                    f"{text}observed {a}, expected {b}, relative error {error:g}"
                )
            worst[j] = max(worst[j], error)
        trials += 1
    return trials, worst


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("mirch", type=Path, nargs="?", default=Path("out/mirch"))
    args.add_argument("--show", action="store_true")
    config = args.parse_args()
    count, errors = check(config.mirch.resolve())
    if config.show:
        print(
            f"{count} cases, max relative error voltage {errors[0]:.6g}, slope {errors[1]:.6g}"
        )
