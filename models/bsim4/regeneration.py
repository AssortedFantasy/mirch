"""Check the measured growth of a tiny 6T perturbation against AC admittance."""

import argparse
import json
import math
from pathlib import Path
import subprocess

if __package__:
    from .latch import _cell
    from .networks import cards, MODES
else:
    from latch import _cell
    from networks import cards, MODES


def estimate(y1, y2, f2):
    # Fit Y(s) = g + c*s + d*s^2 + e*s^3 at two imaginary frequencies.
    # Source and drain contacts introduce curvature absent in G+sC.
    w = math.tau*1e9
    z = w*f2
    d = (y1.real-y2.real)/(z*z-w*w)
    e = (y1.imag/w-y2.imag/z)/(z*z-w*w)
    g = y1.real+d*w*w
    c = y1.imag/w+e*w*w
    rate = -g/c
    for _ in range(8):
        value = g+rate*(c+rate*(d+rate*e))
        rate -= value/(c+rate*(2*d+rate*3*e))
    if not rate > 0 or abs(g+rate*(c+rate*(d+rate*e))) > 1e-9*abs(g):
        raise ValueError(f"unresolved positive root {rate} /s")
    return rate


def check(binary, library, mode):
    cell = cards(library, mode) + """
Vdd vdd 0 1
Vwl wl 0 0
Vbl bl 0 1
Vblb blb 0 1
""" + _cell()

    def run(analysis):
        reply = subprocess.run([binary, "-"], input=cell+analysis, text=True,
                               capture_output=True, timeout=10)
        data = json.loads(reply.stdout)
        if reply.returncode or data["status"] != "ok":
            raise ValueError((mode, analysis, data.get("error", data)))
        return {key: r["value"] for key, r in data["results"].items()}

    def admittance(ghz):
        z = run(f"""Iseed qb q 0 ac 1
.ac freq={ghz}G
.measure zr v(q,qb) real
.measure zi v(q,qb) imag
""")
        return 1/complex(z["zr"], z["zi"])

    y = admittance(1)
    predicted = estimate(y, admittance(10), 10)
    refined = estimate(y, admittance(5), 5)
    if not math.isclose(predicted, refined, rel_tol=1e-4):
        raise ValueError((mode, "AC fit moved under refinement", predicted, refined))
    for method in ("bdf", "trap"):
        for sign in (-1, 1):
            v = run(f"""Iseed qb q pwl(0 0 200p 0 201p {sign}p 202p 0)
.tran method={method} to=250p maxstep=2p
.measure hold v(q,qb) at=200p
.measure a v(q,qb) at=205p
.measure b v(q,qb) at=230p
""")
            if not (abs(v["hold"]) < 1e-12 and 0 < sign*v["a"] < sign*v["b"] < 1e-6):
                raise ValueError((mode, method, sign, v))
            observed = math.log(v["b"]/v["a"])/25e-12
            if not math.isclose(observed, refined, rel_tol=.005):
                raise ValueError((mode, method, sign, "growth /s", observed, refined))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("library", type=Path)
    parser.add_argument("--mode", choices=MODES, nargs="+", default=MODES)
    args = parser.parse_args()
    library = args.library.read_text()
    for mode in args.mode:
        check(args.mirch.resolve(), library, mode)
