"""Production BDF binding, accepted trajectory, regenerative and right-limit checks."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

EXE = Path(sys.argv[1] if len(sys.argv)>1 else "out/mirch").resolve()
ROOT = Path(__file__).resolve().parents[2]


def run(deck, *options, status="ok", method="bdf"):
    flags = [item for item in options if "=" not in str(item)]
    edits = [item for item in options if "=" in str(item)]
    trial = subprocess.run([EXE, *flags, "-", *edits], input=deck, text=True,
                           capture_output=True, timeout=15)
    row = json.loads(trial.stdout)
    if row["status"] != status or trial.returncode != int(status != "ok"):
        raise AssertionError((deck, options, row, trial.stderr))
    if status in ("invalid", "failed"):
        return row["error"]["code"]
    work = row["stats"]
    if work["method"] != method:
        raise AssertionError(work)
    if method == "bdf" and (not 0 <= work["scaled_residual"] <= 1 or
                            not 1 <= work["peak_order"] <= work["order_limit"] or
                            work["control"] != "projected"):
        raise AssertionError(work)
    return row


def check(row, key, expected, budget):
    actual = row["results"][key]["value"]
    if not abs(actual-expected) <= budget:
        raise AssertionError(f"{key} got {actual:.17g}, expected {expected:.17g} ± {budget}")


rc = """net src, y
drive = V(src, 0, 1V)
feed = R(src, y, 1kOhm)
store = C(y, 0, 1nF)
step = tran(stop=5us, start=discharged, method=bdf)
half = crossings(step.v(y), rising=500mV).first
ready = settled(step.v(y), lower=900mV)
delay = elapsed(half, ready)
charge = integral(step.i(drive))
energy = delivered(drive, charge)
stored = integral(step.i(store))
"""
for deck, edits in [(rc, []), (rc.replace(", method=bdf", ""), ["step.method=bdf"])]:
    row = run(deck, "--mi", *edits)
    check(row, "half", math.log(2)*1e-6, 2e-10)
    check(row, "delay", math.log(5)*1e-6, 2e-10)
    for name in ("energy", "stored"):
        check(row, name, 1e-9*(1-math.exp(-5)), 2e-14)
    assert row["stats"]["peak_order"] == 5
run(rc, "--mi", "--generic", "tran.method=auto", method="sdirk2")
assert run(rc.replace("method=bdf", "method=bad"), "--mi", status="invalid") == "E_OPTION"

corner = """Vin src 0 pwl(0 0 1n 0 2n 1 3n 1)
Vsense src out 0
Cx out 0 1p
.tran to=3n method=bdf
.measure left i(Vsense) at=1n
.measure after i(Vsense) at=1.00000001n
.measure narrow i(Vsense) integral from=1n to=1.00000001n
.measure source i(Vin) integral
.measure width trig i(Vsense) rise=1 level=.5m targ i(Vsense) fall=1 level=.5m
"""
with tempfile.TemporaryDirectory() as tmp:
    trace = Path(tmp) / "ramp.csv"
    row = run(corner, "--trace", trace)
    check(row, "left", 0, 1e-18)
    check(row, "after", .001, 1e-12)
    check(row, "narrow", 1e-20, 1e-27)
    check(row, "source", -1e-12, 1e-24)
    check(row, "width", 1e-9, 1e-23)
    with trace.open() as stream:
        times = [float(point["time"]) for point in csv.DictReader(stream)]
    assert math.nextafter(1e-9, math.inf) in times
    assert all(s < t for s, t in zip(times, times[1:]))

assert run(corner, "--stage-charge", status="invalid") == "E_OPTION"
assert run(corner.replace("method=bdf", "method=x"), status="invalid") == "E_OPTION"
assert run(corner.replace("method=bdf", "method=bdf maxsteps=2"), status="failed") == "E_STEPS"
run(corner+"\n.measure miss v(out) rise=1 level=2\n", status="incomplete")

for name in ("latch", "common"):
    deck = (ROOT / "bench" / "analog" / (name+".cir")).read_text()
    row = run(deck, "tran.method=bdf")
    check(row, "edge", math.log(.1/2e-9)*1e-9, 1e-12)
    check(row, "last", 2e-9*math.exp(20) if name=="common" else 1, 1e-4)

# An unrelated knot one tick before a ramp ends used to discard both
# the slope and the post-corner step scale. At the 12 V offset the two
# drive samples round to the same value. The true dV/dt is still 1 V/s.
row = run("""V1 node 0 pwl(0 12 1 13 2 13)
Vdummy aux 0 pwl(0 0 .9999999999999999 0 1 0 2 0)
Eout out 0 node 0 2
C1 out 0 1p
.tran to=2 method=bdf maxsteps=500 rtol=1e-5 atol=1e-12
.measure left i(Eout) at=1
.measure after i(Eout) at=1.000000000000001
.measure local i(Eout) integral from=.9999999999999999 to=1
.measure release i(Eout) rise=1 level=-1p
""")
check(row, "left", -2e-12, 1e-24)
check(row, "after", 0, 1e-24)
check(row, "local", -2e-12*(1-math.nextafter(1, 0)), 1e-38)
check(row, "release", 1, 0)
