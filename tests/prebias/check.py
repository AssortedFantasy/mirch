"""Check the current release against an RC solution and a charge-bearing bipolar latch."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
MIRCH = sys.argv[1]


def run(*args, text=None, error=None):
    cmd = [MIRCH, *args]
    p = subprocess.run(cmd, text=True, input=text, capture_output=True, timeout=30)
    assert p.returncode == int(bool(error)), (cmd, text, p.stdout, p.stderr)
    row = json.loads(p.stdout)
    if error:
        assert row["error"]["code"] == error, (cmd, text, row)
    return row


def value(row, key):
    return row["results"][key]["value"]


# Both spellings select the same internal node. The separate source
# begins moving on the original time axis, inside the release interval.
NATIVE = """.param bias=1
.subckt Cell ref
R1 current_ramp ref 1k
C1 current_ramp ref 1n
.ends
X1 0 Cell
V1 s 0 pwl(0 0 200n 1)
.tran to=2u init=prebias
.prebias v(x1.current_ramp)={bias} current_ramp=1u
.measure start v(X1.current_ramp) at=0
.measure middle v(X1.current_ramp) at=500n
.measure ramp v(X1.current_ramp) at=1u
.measure end v(X1.current_ramp) at=2u
.measure edge v(s) rise=1 level=.5
"""
TYPED = """param bias = 1V
component Cell(ref) {
    net current_ramp
    r = R(current_ramp, ref, 1kOhm)
    c = C(current_ramp, ref, 1nF)
}
X1 = Cell(ref=0)
net s
drive = V(s, 0, pwl(0s, 0V, 200ns, 1V))
step = tran(stop=2us, start=prebias(clamp(X1.c.p, bias), current_ramp=1us))
start = at(step.v(X1.current_ramp), 0s)
middle = at(step.v(X1.current_ramp), 500ns)
ramp = at(step.v(X1.current_ramp), 1us)
end = at(step.v(X1.current_ramp), 2us)
edge = crossings(step.v(s), rising=500mV).first
"""


def rc(folder):
    native, typed = folder / "test.cir", folder / "test.mi"
    native.write_text(NATIVE)
    typed.write_text(TYPED)
    baseline = run(native, "--record")
    assert baseline["stats"]["method"] == "sdirk2", baseline
    inputs = baseline["record"]["experiment"]["prebias"]
    assert inputs == dict(current_ramp=1e-6, clamps=[dict(node="X1.current_ramp", volts=1)]), inputs
    assert run("--inspect", typed)["prebias"] == inputs
    assert baseline["stats"]["prebias"]["clamps"][0]["amps_to_ground"] == -1e-3
    # In units of RC the equation during release is v' + v = 1-t.
    for name, expected in [("start", 1), ("middle", 1.5-math.exp(-0.5)),
                           ("ramp", 1-math.exp(-1)), ("end", math.exp(-1)-math.exp(-2))]:
        assert abs(value(baseline, name)-expected) < 5e-6, (name, expected, baseline)
    assert abs(value(baseline, "edge") - 1e-7) < 1e-18, baseline
    for flag in ("--generic", "--feed", "--logic", "--fold", "--extract", "--memory"):
        assert run(flag, native)["results"] == baseline["results"], flag
    trace = folder / "trace.csv"
    assert run(typed, "--trace", trace)["results"] == baseline["results"]
    header, *points = trace.read_text().splitlines()
    assert "prebias" not in header and any(float(row.split(",")[0]) == 1e-6 for row in points)
    for path, edit in [(native, "bias=-2"), (typed, "bias=-2V")]:
        batch = f'a "{path}"\nb - {edit}\nc -\n'
        p = subprocess.run([MIRCH, "--stream", "--reuse"], input=batch, text=True,
                           capture_output=True, timeout=30)
        assert p.returncode == 0, p.stderr
        a, b, c = map(json.loads, p.stdout.splitlines())
        assert a["results"] == c["results"] == baseline["results"]
        assert b["results"] == run(path, edit)["results"] and value(b, "start") == -2
        assert b["stats"]["prebias"]["clamps"][0]["amps_to_ground"] == 2e-3


def bipolar():
    latch = HERE / "bipolar.cir"
    high = run(latch)
    low = run(latch, "q0=.1", "qb0=1.8")
    assert value(high, "bit") > 1.8 and value(low, "bit") < -1.8
    for name in ("start", "ramp", "bit"):
        assert abs(value(high, name)+value(low, name)) < 1e-7, (name, high, low)
    # Each load draws (2-Vc)/1k. The sum fixes the initial branch current.
    assert abs(value(high, "rail") + 2.1e-3) < 1e-14
    fine = run(latch, "tran.maxstep=50p", "tran.rtol=1e-6")
    assert abs(value(fine, "ramp")-value(high, "ramp")) < 1e-5
    assert abs(value(fine, "charge")-value(high, "charge")) < 1e-15
    unchanged = latch.read_text().partition(".tran")[0] + ".tran to=1n init=given\n"
    run("-", text=unchanged, error="E_IC")


def invalid():
    base = "R1 q 0 1k\n.tran to=1n init=prebias\n"
    for field, code in [("v(q)=1", "E_IC"), ("current_ramp=1p", "E_IC"),
                        ("v(q)=1 current_ramp=0", "E_RANGE"), ("v(q)=1 current_ramp=1n", "E_RANGE"),
                        ("v(0)=1 current_ramp=1p", "E_IC"), ("v(bad)=1 current_ramp=1p", "E_IC"),
                        ("v(q)=1 v(Q)=1 current_ramp=1p", "E_DUPLICATE")]:
        run("-", text=base+".prebias "+field, error=code)
    valid = ".prebias v(q)=1 current_ramp=1p\n"
    run("-", text=base, error="E_IC")
    for analysis in (".op", ".tran to=1n", ".tran to=1n init=op", ".tran to=1n init=given"):
        run("-", text=f"R1 q 0 1k\n{analysis}\n"+valid, error="E_IC")
    run("-", text="C1 q 0 1p ic=0\n"+base+valid, error="E_IC")
    run("-", text="T1 q 0 out 0 z0=50 td=1p\n"+base+valid, error="E_ANALYSIS")
    run("-", text="V1 q 0 2\n"+base+valid, error="E_CONFLICT")
    # Even a matching parallel voltage source makes the release current ambiguous.
    run("-", text="V1 q 0 1\n"+base+valid, error="E_SINGULAR")
    run("-", text=base.replace("R1 q 0 1k", "I1 q 0 1m")+valid, error="E_SINGULAR")
    run("sensitivity", "--json", "-", text=base+valid, error="E_SENSITIVITY")
    for arg, code in [("clamp(X1.c.p, 1A)", "E_UNIT"), ("clamp(0, 1V)", "E_IC"),
                      ("clamp(X1.r.p, 1V), clamp(X1.c.p, 1V)", "E_DUPLICATE"),
                      ("clamp(unknown, 1V)", "E_PROBE"), ("bogus=1V", "E_IC")]:
        run("--mi", "-", text=TYPED.replace("clamp(X1.c.p, bias)", arg), error=code)
    for arg, code in [("1V", "E_UNIT"), ("0s", "E_RANGE"), ("3us", "E_RANGE")]:
        run("--mi", "-", text=TYPED.replace("current_ramp=1us", "current_ramp="+arg), error=code)


with tempfile.TemporaryDirectory() as tmp:
    rc(Path(tmp))
bipolar()
invalid()
