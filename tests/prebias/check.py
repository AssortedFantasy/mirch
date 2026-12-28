"""Check the current release against an RC solution and a charge-bearing bipolar latch."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
MIRCH = sys.argv[1]


def run(*args, text=None, error=None, stream=False):
    cmd = [MIRCH, *args]
    p = subprocess.run(cmd, text=True, input=text, capture_output=True, timeout=30)
    assert p.returncode == int(bool(error)), (cmd, text, p.stdout, p.stderr)
    if stream:
        return list(map(json.loads, p.stdout.splitlines()))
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


def nodeset():
    cell = HERE / "nodeset.cir"
    text = cell.read_text()
    hints = "v(q)={lo} v(qb)={hi}"
    row = run(cell, "--record")
    targets = [dict(node="q", volts=.1), dict(node="qb", volts=.9)]
    assert row["record"]["experiment"]["nodeset"] == row["stats"]["nodeset"] == targets
    assert run("--inspect", cell)["nodeset"] == targets
    # One node, even at 0 V, suffices to select the complementary state.
    # Each high gate shorts its opposite output to the low rail with
    # zero differential drain voltage, so unloaded leakage vanishes.
    for side, sign in [("q", 1), ("qb", -1)]:
        single = text.replace(hints, f"v({side})=0")
        result = run("-", text=single)
        assert abs(value(result, "bit")-sign) < 1e-9 and abs(value(result, "leakage")) < 1e-14
        bias = run("bias", "--json", "-", text=single)
        assert abs(bias["nodes"][side]) < 1e-9
    # Equal seeds can still land at the symmetric saddle.
    assert abs(value(run(cell, "lo=.5", "hi=.5"), "bit")) < 1e-9
    rows = run("--stream", "--reuse", text=f'a "{cell}"\nb - lo=.9 hi=.1\nc -\n', stream=True)
    assert all(abs(value(r, "bit")-sign) < 1e-9 for r, sign in zip(rows, [1,-1,1], strict=True))

    tran = text.partition(".op")[0] + """.tran to=10p
.measure first v(qb,q) at=0
.measure last v(qb,q) at=10p
"""
    for strategy in ["--generic", "--logic", "--fold", "--feed"]:
        result = run(strategy, "-", text=tran)
        for name in ["first", "last"]:
            assert abs(value(result, name)-1) < 1e-9

    # Removing the leading idle resistor renumbers both storage nodes.
    # The disturbance solver must preserve the branch and the hint labels.
    with tempfile.TemporaryDirectory() as tmp:
        watch = Path(tmp) / "watch"
        watch.write_text("q")
        row = run("--disturb", ".4", "--watch", watch, "-", text="Ridle idle 0 10k\n"+tran)
        assert row["stats"]["nodeset"] == targets and abs(value(row, "first")-1) < 1e-9
    charge = run("--stage-charge", "-", text=tran+".measure draw i(Vdd) integral\n")
    assert abs(value(charge, "last")-1) < 1e-9 and abs(value(charge, "draw")) < 1e-22

    # At either rail gm vanishes. The selected side sees 1 pF in
    # parallel with the on channel, twice as wide for the high state.
    ac = text.partition(".op")[0].replace("p w=1u", "p w=2u") + """Itest 0 q 0 ac 1u
.ac freq=1Meg
.measure response v(q) mag
"""
    for edits, scale in [((), 1), (("lo=.9", "hi=.1"), 2)]:
        expected = 1e-6/math.hypot(scale*200e-6*.7, math.tau*1e6*1e-12)
        row = run("-", *edits, text=ac)
        assert abs(value(row, "response")-expected) < 1e-10, row

    # A wrong guess on a source and diode cannot leave either node
    # clamped or add a shunt current to the final KCL.
    diode = """V1 rail 0 1
R1 rail q 1k
.model d d (is=1p)
D1 q 0 d
.nodeset v(q)=.8
.nodeset v(rail)=0
.op
.measure vq v(q)
.measure id i(D1)
.measure rail v(rail)
"""
    result = run("-", text=diode)
    assert value(result,"rail") == 1 and .4 < value(result,"vq") < .6
    assert abs((1-value(result, "vq"))/1e3-value(result, "id")) < 1e-14
    run("-", text="C1 q 0 1p\n.nodeset v(q)=1\n.op", error="E_SINGULAR")
    for field, code in [("", "E_IC"), ("v(x)=1", "E_IC"), ("v(0)=1", "E_IC"),
                        ("v(q)=0\n.nodeset v(Q)=1", "E_DUPLICATE")]:
        run("-", text=text.replace(hints, field), error=code)
    run("-", text=tran.replace(".tran", ".tran init=given"), error="E_IC")
    run("-", text=NATIVE+".nodeset v(s)=0", error="E_IC")

    # A qualified terminal and the internal node alias the same voltage.
    typed = TYPED.replace("prebias(clamp(X1.c.p, bias), current_ramp=1us)", "nodeset(X1.c.p=bias)")
    assert abs(value(run("--mi", "-", text=typed), "start")) < 1e-12
    op = typed.partition("step =")[0] + "dc = op(start=nodeset(X1.current_ramp=bias))\nv = dc.v(X1.c.p)"
    assert abs(value(run("--mi", "-", text=op), "v")) < 1e-12
    for field, code in [("X1.c.p=1A", "E_UNIT"), ("other=1V", "E_PROBE"),
                        ("X1.c.p=0V, X1.current_ramp=bias", "E_DUPLICATE"),
                        ("", "E_IC"), ("1V", "E_IC")]:
        run("--mi", "-", text=typed.replace("X1.c.p=bias", field), error=code)


nodeset()
with tempfile.TemporaryDirectory() as tmp:
    rc(Path(tmp))
bipolar()
invalid()
