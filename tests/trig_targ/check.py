"""Native paired crossings. Keep event identity visible through stream edits."""

import json
import math
from pathlib import Path
import subprocess
import sys

deck = Path(__file__).with_name("edges.cir")
edges = deck.read_text()
solver = sys.argv[1]


def run(source, *args, status="ok", overrides=()):
    p = subprocess.run([solver, *args, "-", *overrides], text=True, input=source, capture_output=True)
    row = json.loads(p.stdout)
    assert (p.returncode == 0) == (status == "ok") and row["status"] == status, (args, row)
    return row


def seconds(row, name, expected, rel=1e-11):
    result = row["results"][name]
    assert result["status"] == "ok" and result["unit"] == "s", result
    assert math.isclose(result["value"], expected, rel_tol=rel), (result, expected)


def absent(row, name, status="no_crossing_in_window"):
    result = row["results"][name]
    assert result["status"] == status and "value" not in result, result


# Two independent ordinal counts. The first fall is earlier than the second rise.
timing = run(edges, "--record", "--generic")
seconds(timing, "width.trig", 11e-9)
seconds(timing, "width.targ", 3e-9)
seconds(timing, "width", -8e-9)
stats = timing["stats"]
names = ["width.trig", "width.targ"]
assert stats["sampling"]["width"] == [stats["sampling"][k][0] for k in names]
assert stats["confirmed_at"]["width"] == max(stats["confirmed_at"][k] for k in names)
exp = timing["record"]["experiment"]
assert [q["name"] for q in exp["queries"]] == names
assert [q["metric"] for q in exp["queries"]] == ["rise", "fall"]
assert exp["derived"] == [{"name": "width", "probe": "elapsed(width.trig, width.targ)",
                           "unit": "s", "inputs": names}]

# Each endpoint owns its own window. The source current flows out of the positive pin.
extra = "late trig v(targ,0) level=.5 rise=1 from=7n targ i(V1) rise=1 level=-.5m from=11n"
seconds(run(edges, "--ask", extra), "late", 2e-9)
for event, missing, present, value in [("rise=2", "trig", "targ", 3e-9),
                                       ("fall=1", "targ", "trig", 11e-9)]:
    row = run(edges.replace(event, event[:-1]+"3"), status="incomplete")
    assert row["solve"] == "ok"
    absent(row, "width."+missing)
    absent(row, "width")
    seconds(row, "width."+present, value)

# An unresolved threshold contact takes precedence over a known missing event.
contact = """V1 n 0 pwl(0 .4999 1n .5 2n .5 3n .49)
R1 n 0 1k
.tran to=3n maxstep=1n rtol=.001 atol=10n
.measure delay trig v(n) rise=1 level=.5 to=1n targ v(n) rise=1 level=1
"""
row = run(contact, "--generic", status="incomplete")
absent(row, "delay.trig", "uncertain_crossing")
absent(row, "delay.targ")
absent(row, "delay", "uncertain_crossing")

# An RC reaches 25% and 75% one time constant times ln(3) apart.
rc = """V1 in 0 1
R1 in out 1k
C1 out 0 1n
.tran to=3u init=given maxstep=200p
.measure t trig v(out) rise=1 level=.25 targ v(out) rise=1 level=.75
"""
seconds(run(rc), "t", math.log(3)*1e-6)
twins = rc.replace("targ v(out)", "targ v(twin)") + "R2 in twin 1k\nC2 twin 0 1n\n"
folded = run(twins, "--fold")
assert folded["stats"]["unknowns"] < folded["stats"]["original_unknowns"]
seconds(folded, "t", math.log(3)*1e-6, 2e-5)
grad = run(rc, "sensitivity", "--json")
seconds(grad, "t", math.log(3)*1e-6, 2e-5)
assert math.isclose(grad["results"]["t"]["derivatives"]["R1.r"], math.log(3)*1e-9, rel_tol=2e-4), grad

# Both probes must survive indexed node selection, even in an otherwise unobserved bank.
bank = """V1 in 0 1
.subckt leg a
R1 a out 1k
C1 out 0 1n
.ends
.parallel 5 in
Xbank in leg
.endparallel
.tran to=3u init=given
.measure t trig v(Xbank[2].out) rise=1 level=.5 targ v(Xbank[3].out) rise=1 level=.5
"""
seconds(run(bank, overrides=("Xbank[3].R1.r=2k",)), "t", math.log(2)*1e-6)

# Named and frozen rows can replace paired requests without stale labels or inputs.
stream = f"""one "{deck}"
two - --ask "{extra}"
three - --ask "{extra}"
four - --ask "Width v(targ) at=0"
five - --ask "sample v(targ) at=0"
six -
seven - mark=.25
eight -
"""
p = subprocess.run([solver, "--stream", "--reuse"], input=stream, text=True, capture_output=True)
one, two, three, four, five, six, seven, eight = map(json.loads, p.stdout.splitlines())
assert p.returncode and four["error"]["code"] == "E_DUPLICATE"
assert one["results"] == six["results"] and two["results"] == three["results"]
assert set(five["results"]) == set(one["results"]) | {"sample"}
seconds(two, "late", 2e-9)
seconds(seven, "width", -7.5e-9)
assert eight["results"] == one["results"]
assert two["stats"]["elaboration"] == "probe" and three["stats"]["elaboration"] == "patch"

for bad, code in [
        (edges + ".measure width.TRIG v(targ) at=0\n", "E_DUPLICATE"),
        (edges.replace(".measure width", ".measure Width.targ v(targ) at=0\n.measure width"), "E_DUPLICATE"),
        (edges.replace("rise=2 level={mark}", "at=1n"), "E_MEASURE"),
        (edges.replace("fall=1 level=.5", "min"), "E_MEASURE"),
        (edges.split(" targ v(")[0], "E_MEASURE"),
        (edges.replace(".tran to=15n", ".op"), "E_MEASURE"),
        (edges.replace("fall=1", "fall=0"), "E_RANGE"),
        (edges.replace("fall=1", "fall=1 to=16n"), "E_WINDOW"),
        (edges.replace("fall=1", "fall=1 td=2n"), "E_FIELD")]:
    row = run(bad, status="invalid")
    assert row["solve"] == "not_run" and row["error"]["code"] == code, row
