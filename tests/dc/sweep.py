"""A DC path is a sequence of physical solves, including at a branch change."""
import json
import math
from pathlib import Path
import subprocess
import sys

LATCH = Path(__file__).with_name("latch.cir")


def run(binary):
    def ask(text, *args, status="ok"):
        p = subprocess.run([binary, "-", *args], input=text, capture_output=True,
                           text=True, timeout=10)
        row = json.loads(p.stdout)
        assert row["status"] == status and (p.returncode == 0) == (status == "ok"), p.stderr
        return row

    divider = """Vin p 0 5
R1 p out 1k
R2 out 0 2k
C1 out 0 1p
.dc vIn 0 .3 .1
.measure out v(out)
.measure cap i(C1)
"""
    row = ask(divider, "--ask", "supply i(Vin)", "--record")
    grid = row["sweep"]
    assert row["record"]["experiment"]["sweep"] == {k:v for k,v in grid.items() if k != "points"}
    assert grid["unit"] == "V" and grid["source"] == "Vin"
    assert [p["value"] for p in grid["points"]] == [0, .1, .2, .3]
    for p in grid["points"]:
        r = p["results"]
        assert math.isclose(r["out"]["value"], p["value"]*2/3)
        assert math.isclose(r["supply"]["value"], -p["value"]/3000)
        assert r["cap"]["value"] == 0
    for bad, code in [("Vin 0 1 -1", "E_RANGE"), ("Vin 0 1 0", "E_RANGE"),
                      ("Vin 0 1 .3", "E_RANGE"), ("Vin 0 1 1e-6", "E_RANGE"),
                      ("Vin 1e16 10000000000000002 1", "E_RANGE"),
                      ("R1 0 1 .1", "E_ANALYSIS"), ("Vmiss 0 1 .1", "E_ANALYSIS"),
                      ("Vin 0 1 .1 extra", "E_SYNTAX")]:
        row = ask(divider.replace("vIn 0 .3 .1", bad), status="invalid")
        assert row["error"]["code"] == code, row
    row = ask(divider.replace("p 0 5", "p 0 pwl(0 5 1n 2)"), status="invalid")
    assert row["error"]["code"] == "E_ANALYSIS", row
    assert ask(divider, "Vin.dc=2", status="invalid")["error"]["code"] == "E_OVERRIDE"

    line = """I1 0 a 0
T1 a 0 b 0 z0=50 td=1n
R1 b 0 1k
.dc I1 1m -1m -.5m
.measure branch i(I1)
.measure read v(b)
"""
    grid = ask(line)["sweep"]
    assert grid["unit"] == "A" and len(grid["points"]) == 5
    for i, p in enumerate(grid["points"]):
        assert p["results"]["branch"]["value"] == .001*(1-i/2)
        assert p["results"]["read"]["value"] == 1-i/2

    # The rejected point has zero residual, but its Jacobian is singular.
    row = ask("""Vg g 0 1
M1 d g 0 0 mn
.model mn nmos (vto=.5)
.dc Vg 1 0 -.25
.measure y v(d)
""", status="failed")
    assert row["error"]["code"] == "E_SINGULAR" and row["error"]["dc"]["stage"] == "previous"
    assert (row["sweep"]["failed_point"], row["sweep"]["failed_value"]) == (3,.5)
    assert [p["value"] for p in row["sweep"]["points"]] == [1,.75]

    # No midpoint witness ever escapes as a seed on the next solve.
    row = ask("""Vdd vdd 0 1.8
Vg g 0 1
M1 vdd 0 m 0 mn
M2 m g 0 0 mn
.model mn nmos (vto=.45)
.dc Vg 1 0 -.25
.measure y v(m)
""", status="incomplete")
    points = row["sweep"]["points"]
    assert [p["results"]["y"]["status"] for p in points] == ["ok"]*3 + ["undetermined_dc"]*2
    assert points[-1]["seed"] == "after_cutoff" and points[-1]["dc_floating"] == ["m"]

    # At equal input and half supply one equilibrium is the symmetric
    # saddle. Two more are related by reflection about half supply.
    latch = LATCH.read_text()
    center = ask(latch, "lo=.9")["sweep"]["points"]
    assert len(center) == 1 and math.isclose(center[0]["results"]["q"]["value"],.9)

    def channel(gate, drain):
        over = max(gate-.45, 0.)
        active = min(over,drain)
        return .001*active*(over-active/2)*(1+.04*drain)

    paths = []
    for edits in [("hi=1.8",), ("lo=1.8", "hi=0", "step=-.01")]:
        row = ask(latch, *edits, "--ask", "i i(Mn1)")
        assert row["stats"]["warm_starts"] == 180
        path = row["sweep"]["points"]
        for i,p in enumerate(path):
            assert p["seed"] == ("previous" if i else "initial")
            q, qb = (p["results"][name]["value"] for name in ("q", "qb"))
            assert abs(channel(qb,q) - p["results"]["i"]["value"]) < 1e-14
            assert abs(channel(qb,q) - channel(1.8-qb,1.8-q) + .001*(q-p["value"])) < 1e-13
            assert abs(channel(q,qb) - channel(1.8-q,1.8-qb)) < 1e-13
        paths.append(path[90]["results"]["q"]["value"])
    assert paths[0] < .45 and paths[1] > 1.35 and math.isclose(sum(paths),1.8)

    # Select either stored bit once. A supply sweep keeps the bit and
    # must not repeat the auxiliary pulls at each drive.
    memory = (LATCH.parents[1] / "prebias" / "nodeset.cir").read_text()
    for edits, sign in [((), 1), (("lo=.9", "hi=.1"), -1)]:
        row = ask(memory.replace(".op", ".dc Vdd 1 .8 -.05"), *edits)
        assert len(row["stats"]["nodeset"]) == 2 and row["stats"]["warm_starts"] == 4
        for point in row["sweep"]["points"]:
            assert math.isclose(point["results"]["bit"]["value"], sign*point["value"])
            assert abs(point["results"]["leakage"]["value"]) < 1e-14

    # Frozen edits change direction, a bad request must not poison the next one.
    commands = f'a "{LATCH}"\nb - lo=1.8 step=-.01\nc - Vin.dc=1\nd -\n'
    proc = subprocess.run([binary, "--stream", "--reuse"], input=commands, capture_output=True,
                          text=True, timeout=10)
    a,b,c,d = map(json.loads,proc.stdout.splitlines())
    assert a["sweep"] == d["sweep"] and c["error"]["code"] == "E_OVERRIDE"
    for row, target in zip((a,b), paths):
        assert math.isclose(row["sweep"]["points"][-1]["results"]["q"]["value"],target)


if __name__ == "__main__":
    run(sys.argv[1])
