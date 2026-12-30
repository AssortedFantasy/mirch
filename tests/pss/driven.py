"""Opt-in driven shooting checks. See docs/shooting.md for reference runs."""
import argparse
import json
import math
from pathlib import Path
import subprocess


def orbit(deck, warmup, period, probe):
    cmd = [args.binary, "pss", "-", "--warmup", warmup, "--period", period, "--probe", probe]
    p = subprocess.run(cmd, input=deck, capture_output=True, text=True, timeout=120)
    assert p.returncode == 0, (cmd, p.stdout[:800], p.stderr[:800])
    row = json.loads(p.stdout)
    assert row["solve"] == "ok"
    assert max(row["scaled_residual"], row["scaled_correction"]) <= 1
    return row


def near(value, expected, tol):
    assert math.isclose(value, expected, abs_tol=tol), (value, expected, tol)


def inverter():
    deck = """* Directly driven gates
.model n nmos level=54 version=4.8.2 igcmod=0
.model p pmos level=54 version=4.8.2 igcmod=0
Vdd vdd 0 1.8
Vin in 0 sin(.9 .4 10Meg)
Mp out in vdd vdd p w=4u l=.18u
Mn out in 0 0 n w=2u l=.18u
Cl out 0 1p
.tran .5n 1u
"""
    # Without gate leakage the drive supplies zero net charge. Moving
    # the phase by a quarter cycle must preserve the mean output.
    a, b = [orbit(d, "400n", "100n", "out") for d in
            (deck, deck.replace("10Meg)", "10Meg 0 0 90)"))]
    near(a["states"]["i(Vin)"]["mean"], 0, 1e-11)
    near(a["states"]["out"]["start"], 1.319416, 1e-5)
    near(a["mean_v"], b["mean_v"], 2e-6)


def bridge():
    row = orbit("""* Transformer secondary rings between conduction intervals
.model j d(is=1e-11 n=1.1 rs=.1 cjo=20p)
Vac vin 0 sin(0 10 10k)
Rpri vin pri .5
Lp pri 0 10m
Ls a b 10m
K1 Lp Ls .98
Rref b 0 1Meg
D1 a hi j
D2 b hi j
D3 lo a j
D4 lo b j
Rg lo 0 1m
C1 hi lo 10u
R1 hi lo 200
.tran 1u 1m
""", "600u", "100u", "hi")
    s = row["states"]
    # Return to the original rising zero. Both windings have zero
    # mean voltage, and the upper diode pair supplies the mean load.
    near(s["vin"]["start"], 0, 1e-10)
    near(s["hi"]["start"], 6.34151, 1e-3)
    near(s["pri"]["mean"], 0, 1e-7)
    near(s["a"]["mean"], s["b"]["mean"], 1e-7)
    near(s["i(D1)"]["mean"] + s["i(D2)"]["mean"],
         (row["mean_v"] - s["lo"]["mean"])/200, 1e-7)
    near(row["mean_v"], 6.314084, 5e-5)


def multiplier():
    deck = """* Four sections with a common DC load
Vin in 0 sin(0 10 100k)
Rin in ac 1
"""
    nodes = ["ac", "0"] + [f"n{i}" for i in range(1, 9)]
    for i in range(1, 9):
        deck += f"C{i} {nodes[i-1]} n{i} 1u\n"
    for i in range(1, 9):
        deck += f"D{i} {nodes[i]} n{i} j\n"
    deck += """Rload n8 0 100k
.model j d(is=1e-6 n=1.1 rs=.05 cjo=10p)
.tran to=500u maxstep=.2u
"""
    row = orbit(deck, "400u", "10u", "n8")
    # Every pump capacitor returns to the same charge. Allow for
    # endpoint voltage error amplified by C/T in the inferred current.
    for i in range(1, 9):
        near(row["states"][f"i(D{i})"]["mean"], row["mean_v"]/1e5, 2e-6)
    near(row["mean_v"], 76.96260, 3e-4)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--bsim4", action="store_true")
    args = parser.parse_args()
    if args.bsim4:
        inverter()
    multiplier()
    bridge()
