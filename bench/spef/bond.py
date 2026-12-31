"""Check a two-die extraction against the first moment of the physical ladder."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"python"))
from mirch.spef import read_assembly

HOST = """.subckt driver A Z
Rdrv A Z 50
.ends driver
.subckt tx D PAD
Xbuf D PAD driver
.ends tx
.subckt receiver A
Cl A 0 6f
.ends receiver
.subckt rx PAD
Xbuf PAD receiver
.ends rx
XchipA stimulus signal tx
XchipB signal rx
"""
CONTROL = """Rdrv stimulus src 50
Ra1 src x1 10
Ra2 x1 pad 10
Ca1 x1 0 1f
Ca2 pad 0 1f
Rbond pad bump {r}
Rb1 bump x2 10
Rb2 x2 load 10
Cb1 x2 0 50f
Cb2 load 0 50f
Cl load 0 6f
"""
TEST = """Vin stimulus 0 pwl(0 0 100p 0 110p 1)
.tran to=40n
.measure rx v({output}) rise=1 level=.5
.measure area v({output}) integral
.measure sample v({output}) at=260p
"""


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("assembly", type=Path)
    cli.add_argument("--binary", type=Path, default=ROOT/"out/mirch")
    args = cli.parse_args()
    net = read_assembly(args.assembly)
    link = net.stitch("path")
    deck = HOST + link.deck + TEST.format(output=link.nodes["chipB/buf:A"])
    bond, = [e for e in net.components if e.part == "link" and e.name.startswith("R")]
    key = f"{link.instance}.{bond.name}.r"

    def solve(text, command, *options):
        data = subprocess.check_output([args.binary, command, "-", "--json", *options],
                                       text=True, input=text, timeout=30)
        return json.loads(data)["results"]

    def query(r):
        return solve(deck, "run", "--extract", f"{key}={r}")

    for r in (bond.value, 3000):
        row = query(r)
        hand = solve(CONTROL.format(r=r)+TEST.format(output="load"), "run", "--extract")
        for name, tol in (("rx", 1e-16), ("area", 1e-18), ("sample", 1e-10)):
            if abs(row[name]["value"]-hand[name]["value"]) > tol:
                raise ArithmeticError((r, name, row[name], hand[name]))
        # Area deficit = input deficit + sum R(edge)*C(downstream).
        # With 40 ns to settle, the missing tail is negligible here.
        measured = 40e-9-row["area"]["value"]-105e-12
        expected = (50*108+10*108+10*107+r*106+10*106+10*56)*1e-15
        if not math.isclose(measured, expected, abs_tol=1e-18):
            raise ArithmeticError((measured, expected))
        print(json.dumps(dict(ohm=r, arrival_s=row["rx"]["value"],
                              at_260ps_V=row["sample"]["value"], moment_s=measured)))

    adj = solve(deck, "sensitivity", "--wrt", key, "tran.atol=1e-10", "tran.rtol=1e-7")
    derivative = adj["rx"]["derivatives"][key]
    reference = (query(bond.value+1)["rx"]["value"] - query(bond.value-1)["rx"]["value"])/2
    downstream = -adj["area"]["derivatives"][key]
    if not math.isclose(derivative, reference, rel_tol=2e-4):
        raise ArithmeticError((derivative, reference))
    if not math.isclose(downstream, 106e-15, rel_tol=1e-6):
        raise ArithmeticError((downstream, 106e-15))
    print(json.dumps(dict(handle=key, d_arrival_s_per_ohm=derivative,
                          central_s_per_ohm=reference, downstream_F=downstream)))


if __name__ == "__main__":
    main()
