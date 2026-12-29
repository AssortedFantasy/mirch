"""Independent operating point and small-signal checks for a clipped amplifier."""

from collections import Counter
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

NAMES = "a bias ro rf rb rin".split()
AXES = ([1e3, 1e5, 1e6, 1e7], [0, 1.65, 12, 48], [.01, 1, 10, 100],
        [1e3, 1e4, 1e5, 1e6], [1e6, 1e9, 1e12], [1e3, 1e4])
SMOKE = [(1e5, 12, .01, 1e4, 1e6, 1e4), (1e5, 1.65, 10, 1e3, 1e6, 1e3),
         (1e7, 48, 10, 1e6, 1e6, 1e4)]


def amplifier(style):
    ref = "ref" if style in ("floating", "current") else "0"
    drive = ".001" if ref == "ref" else "{bias+.001}"
    sense = "(v(ref)-v(sum))" if style == "separate" else "v(ref,sum)"
    law = f"limit(a*{sense},-1,1)" if style == "limit" else f"tanh(a*{sense})"
    offset = "" if ref == "ref" else "bias+"
    axes = "".join(f".step param {name} list {v}\n" for name, v in zip(NAMES, SMOKE[0]))
    # A transconductance source into a 1 ohm RC load gives the
    # same transfer as the voltage source and buffered RC pole.
    if style == "current":
        stage = f"""Braw ref raw i={{{law}}}
Rdom raw ref 1
Cdom raw ref 15.915494309189533m
Eout drive ref raw ref 1"""
    else:
        stage = f"""Braw raw {ref} v={{{offset}{law}}}
Rdom raw pole 1k
Cdom pole {ref} 15.915494309189533u
Eout drive {ref} pole {ref} 1"""
    return axes + f"""Vref ref 0 {{bias}}
Vin in {ref} dc {drive} ac 1
R1 in sum {{rin}}
Rf out sum {{rf}}
Rb sum ref {{rb}}
{stage}
Ro drive out {{ro}}
Rl out ref 10k
Cl out {ref} 10p
"""


def oracle(style, a, bias, ro, rf, rb, rin):
    # Eliminate both buffers. Relative to the reference, the summing
    # junction KCL is a monotone scalar function with one root.
    yi, yo, yb, yf = 1/rin, 1/ro, 1/rb, 1/rf
    g, f = yi+yb+yf, yo+yf+1e-4
    drive = .001 if style in ("floating", "current") else (bias+.001)-bias
    low, high = 0, drive
    for _ in range(80):
        x = (low+high)/2
        raw = -min(1,a*x) if style == "limit" else -math.tanh(a*x)
        out = (yo*raw + yf*x)/f
        if g*x - yf*out < yi*drive:
            low = x
        else:
            high = x
    if style == "limit":
        slope = a if a*x < 1 else 0
    else:
        slope = a/math.cosh(a*x)**2

    # KCL at sum and out gives [g, -yf; b, d] [sum, out] = [yi*in, 0].
    def transfer(s):
        b = slope*yo/(1+s*.015915494309189533) - yf
        d = f + s*1e-11
        det = g*d + yf*b
        return -b*yi/det, 1/(yi*(1-yi*d/det)), g/det
    return transfer


def check_cases(binary, deck, style, ac, cases, survey):
    deck.write_text(amplifier(style) + (""".ac dec 4 1 10Meg
.meas ac hr vr(out,ref)
.meas ac hi vi(out,ref)
.meas ac ir ir(Vin)
.meas ac ii ii(Vin)
""" if ac else ".tf v(out,ref) Vin\n"))
    stream = "".join(f'{i} "{deck if not i else "-"}" ' +
                     " ".join(f"{k}={v}" for k, v in zip(NAMES, case)) + "\n"
                     for i, case in enumerate(cases))
    p = subprocess.run([binary, "--stream", "--reuse"], input=stream, capture_output=True,
                       text=True, timeout=90)
    lines = p.stdout.splitlines()
    assert len(lines) == len(cases), (p.returncode, p.stderr[:200])

    misses = Counter()
    maximum = successful_newton = 0
    for i, (line, case) in enumerate(zip(lines, cases)):
        row = json.loads(line)
        assert row["case"] == str(i)
        if row["status"] != "ok":
            misses[row.get("error", {}).get("code", row["status"])] += 1
            if survey:
                continue
            raise AssertionError((style, case, row.get("error")))
        successful_newton += row["stats"]["newton"]
        reference = oracle(style, *case)

        def compare(actual, target):
            nonlocal maximum
            relative = abs((actual-target)/target)
            maximum = max(maximum, relative)
            if not survey:
                assert relative <= 1e-7, (style, case, actual, target)

        if ac:
            assert len(row["sweep"]["points"]) == 29
            for point in row["sweep"]["points"]:
                h, rin, _ = reference(1j*math.tau*point["value"])
                r = {k: v["value"] for k, v in point["results"].items()}
                compare(complex(r["hr"],r["hi"]), h)
                compare(complex(r["ir"],r["ii"]), -1/rin)
        else:
            for key, expected in zip(("gain", "rin", "rout"), reference(0)):
                compare(row["results"][key]["value"], expected)
    assert p.returncode == int(bool(misses)), p.stderr[:200]
    if survey:
        print(style, "ac" if ac else "tf", len(cases), "misses", dict(misses),
              "worst relative error", maximum, "Newton steps on successful cases", successful_newton)
    return not misses and maximum <= 1e-7


def feedback(binary, sweep=False, survey=False):
    passed = True
    cases = list(itertools.product(*AXES)) if sweep else SMOKE
    with tempfile.TemporaryDirectory() as root:
        deck = Path(root)/"amp.cir"
        for style in ("current", "floating", "grounded", "separate", "limit"):
            for ac in (False, True):
                passed &= check_cases(binary, deck, style, ac, cases, survey)
    return passed


if __name__ == "__main__":
    sys.exit(int(not feedback(sys.argv[1], sweep=True, survey=True)))
