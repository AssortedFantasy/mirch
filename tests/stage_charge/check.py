"""Compare accepted-stage charge to independently known terminal balances."""
import json
import math
from pathlib import Path
import subprocess
import sys


exe = sys.argv[1]
root = Path(__file__).resolve().parents[2]


def run(deck, *args, method="--stage-charge", error=None):
    command = [exe, method, *args, "-"]
    result = subprocess.run(command, input=deck, text=True, capture_output=True, timeout=15)
    assert result.returncode == int(error is not None), (command, deck, result.stdout, result.stderr)
    row = json.loads(result.stdout)
    if error:
        assert row["error"]["code"] == error, row
    else:
        assert row["status"] == "ok"
        if method == "--stage-charge":
            assert row["stats"]["method"] == "sdirk2-charge"
    return row


def values(row):
    return {k: v["value"] for k, v in row["results"].items()}


# On a deliberately coarse grid, the accepted load charge must be exactly
# the integral delivered by the source, including with pins reversed.
rc = """Vin rail 0 1
Vreverse 0 rev -1
R1 rail a 1k
R2 rev b 1k
C1 a 0 2n ic=0
C2 b 0 2n ic=0
.tran to=3u init=given rtol=0.01
.measure charge i(Vin) integral
.measure reverse i(Vreverse) integral
.measure mid i(Vin) at=2u
.measure amid v(a) at=2u
.measure end v(a) at=3u
.measure area v(a) integral
"""
row = run(rc, "--record")
assert row["record"]["request"]["strategy"] == "stage-charge"
assert row["stats"]["rejected"] > 0
assert row["stats"]["sampling"]["charge"] == [row["stats"]["steps"]]
got = values(row)
for key, sign in (("charge", -1), ("reverse", 1)):
    assert math.isclose(got[key], sign*2e-9*got["end"], rel_tol=2e-14), got
normal = values(run(rc, method="--generic"))
assert all(normal[k] == got[k] for k in ("mid", "amid", "area", "end"))
assert math.isclose(got["mid"], (got["amid"]-1)/1000, rel_tol=2e-14)
assert abs(normal["charge"] - got["charge"]) > 1e-13

# Projected ramp corners have two current limits. The rising and
# falling displacements cancel exactly except for the final 0.25 V.
pulse = """Vdrive p 0 pwl(0 0 1n 1 2n 1 4n .25 5n .25)
C1 p 0 2p
.tran to=5n
.measure net i(Vdrive) integral
.measure hold i(Vdrive) at=1.5n
"""
got = values(run(pulse))
assert math.isclose(got["net"], -0.5e-12, rel_tol=2e-14) and abs(got["hold"]) < 1e-16, got

# Nonlinear displacement. A single large accepted interval is sufficient
# for the integral. An extra point probe needs ordinary current resolution.
junction = """V1 a 0 pwl(0 0 1n 0.4)
Q1 0 a 0 stage
.model stage npn (is=1e-30 bf=100 cje=1p vje=1 mje=.5 fc=.6)
.tran to=1n rtol=1e-4
.measure charge i(V1) integral
"""
total = run(junction)
sampled = run(junction + ".measure probe i(V1) at=.6n\n")
assert total["stats"]["steps"] < sampled["stats"]["steps"]
for row in (total, sampled):
    assert math.isclose(values(row)["charge"], -2e-12*(1-math.sqrt(.6)), rel_tol=1e-12)
assert math.isclose(values(sampled)["probe"], -4e-4/math.sqrt(.76), rel_tol=.002)

# A huge constant stored charge must not hide a curved conductive load.
load = """V1 a 0 .2
I1 a 0 sin(0 1m 1Meg)
Q1 0 a 0 stage
.model stage npn (is=1e-30 bf=100 cje=1p)
C1 a 0 1m
.tran to=.25u
.measure charge i(V1) integral
"""
for observed in ("", ".measure mid i(V1) at=.125u\n"):
    assert math.isclose(values(run(load + observed))["charge"], -1e-3/(2*math.pi*1e6), rel_tol=1e-5)

# Checked experiments use the same charge for derived energy and live edits.
deck = root/"examples/filter.mi"
script = f'base "{deck}"\nresize - dut.c=0.75nF\nundo -\n'
stream = subprocess.check_output([exe, "--stage-charge", "--stream", "--reuse", "--experiment", "charge"],
                                 text=True, input=script, timeout=15)
rows = list(map(json.loads, stream.splitlines()))
assert rows[0]["results"] == rows[2]["results"]
for row, cap in zip(rows, (1e-9, .75e-9, 1e-9), strict=True):
    got = values(row)
    assert row["stats"]["method"] == "sdirk2-charge"
    assert math.isclose(got["energy"], cap*got["final"], rel_tol=2e-13), row

# Requests outside the method's domain must decline before solving.
run(rc.replace("i(Vin) integral", "i(Vin) integral from=1u"), error="E_MEASURE")
run("V1 a b 1\nR1 b 0 1k\n.tran to=1u\n.measure q i(V1) integral\n", error="E_MEASURE")
run("L1 a 0 1m\nR1 a 0 1k\n.tran to=1u\n.measure q i(L1) integral\n", error="E_MEASURE")
run("V1 a 0 1\n.tran to=1u\n.measure val v(a) at=1u\n", error="E_MEASURE")
run("V1 a 0 1\n.op\n.measure val v(a)\n", error="E_OPTION")
run((root/"tests/prebias/bipolar.cir").read_text(), error="E_OPTION")
