"""Inductive slope jumps with a floating BSIM-CMG 107 differential tank."""
import argparse
import json
import math
from pathlib import Path
import subprocess


def run(args, method, first=2, kick=200, body_cap=False, tight=False):
    process = args.process.resolve()
    card = f'.lib "{process}/process.lib" TT'
    if body_cap:
        # Give the gate a real path for displacement current to the
        # grounded body. The same injection must now start continuously.
        section = (process / "process.lib").read_text().split(".lib TT", 1)[1]
        model = next(line for line in section.splitlines() if line.startswith(".model nmos_rvt "))
        card = model.replace(" cgbo=0 ", " cgbo=1e-4 ")
        assert model != card
    deck = f"""{card}
Vrail rail 0 0.7
La rail a {first}n
Lb rail b 2n
Cdiff a b 2p
Rloss a b 1k
Ma a b x 0 nmos_rvt nfin=16 l=20n
Mb b a x 0 nmos_rvt nfin=16 l=20n
Isink x 0 400u
Iin 0 a pwl(0 0 10p {kick}u 50p 0)
.tran to={'1p' if body_cap else '2n'} method={method} maxsteps=30000
"""
    instants = ["0", "0.0001p"]
    if not body_cap:
        instants += ["10p", "10.0001p", "50p", "50.0001p"]
        deck += """.measure first v(a,b) rise=1 level=0 from=100p
.measure third v(a,b) rise=3 level=0 from=100p
.measure high v(a) max from=1n
.measure low v(a) min from=1n
"""
    for index, time in enumerate(instants):
        for name, signal in (("a", "v(a)"), ("b", "v(b)"), ("i", "i(Vrail)")):
            deck += f".measure {name}{index} {signal} at={time}\n"
    cmd = [args.mirch, "--osdi", process / "process.osdi", "--json", "-"]
    if tight:
        cmd += ["tran.rtol=1e-7", "tran.atol=1e-10"]
    proc = subprocess.run(cmd, input=deck + ".end\n", capture_output=True, text=True, timeout=10)
    assert proc.returncode == 0, (cmd, deck, proc.stderr)
    row = json.loads(proc.stdout)
    r = {name: value["value"] for name, value in row["results"].items()}
    # KCL gives Ia+Ib = Isink-Iin. Differentiate and use both winding
    # equations, including the 1/L weighting for unequal inductances.
    parallel = first * 2 / (first + 2) * 1e-9
    slopes = [0, kick*1e-6/1e-11, kick*1e-6/1e-11, -kick*1e-6/4e-11, -kick*1e-6/4e-11, 0]
    for k in range(len(instants)):
        voltage = (2*r[f"a{k}"] + first*r[f"b{k}"]) / (first+2)
        want = .7 if body_cap else .7 + parallel*slopes[k]
        assert abs(voltage-want) < 1e-6, (method, first, kick, k, voltage, want)
        if not body_cap and k % 2 == 0:
            expected = (-400 + (kick if k == 2 else 0)) * 1e-6
            assert abs(r[f"i{k}"]-expected) < 1e-10, (method, r)
    if body_cap:
        return
    # The small, damped oscillation should be close to the bare LC
    # period. Device capacitance and conductance perturb that prediction.
    period = (r["third"]-r["first"])/2
    bare = 2*math.pi*math.sqrt((first+2)*1e-9*2e-12)
    assert abs(period/bare - 1) < .001, (method, period, bare)
    assert .001 < r["high"] - r["low"] < .002, (method, r)
    return period, r["high"], r["low"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("process", type=Path)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch-models"))
    args = parser.parse_args()
    reference = run(args, "sdirk2", tight=True)
    for method in ("auto", "bdf", "trap"):
        for tight in (False, True):
            period, high, low = run(args, method, tight=tight)
            assert abs(period-reference[0]) < (3e-15 if tight else 5e-14), (method, period, reference)
            assert max(abs(high-reference[1]), abs(low-reference[2])) < 5e-8, (method, high, low)
        run(args, method, first=3)
        run(args, method, kick=-200)
        run(args, method, body_cap=True)
