"""Independent partials at a declared observation time and fixed rail."""
import json
import math
from pathlib import Path
import subprocess
import sys

from shared import run as solve_deck, shared

root = Path(__file__).resolve().parents[2]
deck = root/"examples/filter.mi"
cmd = [sys.argv[1], "sensitivity", "--experiment", "charge", "--json"]


def run(*args, success=True, text=""):
    result = subprocess.run([*cmd, *args], capture_output=True, text=True, input=text, timeout=15)
    assert (result.returncode == 0) == success, (result.stderr, result.stdout)
    return [json.loads(row) for row in result.stdout.splitlines()]


rows = run("--stream", "--reuse", success=False, text=f'base "{deck}"\nslow - dut.c=3nF\nundo -\n')
base, slow, undo = rows
assert base["results"] == undo["results"]
assert base["parameters"] == {"dut.feed.value": 1000, "dut.store.value": 1e-9}
assert slow["status"] == "incomplete"
assert "derivatives" not in slow["results"]["rise"]
assert "derivatives" in slow["results"]["energy"]
r = base["results"]
for field, nominal in base["parameters"].items():
    delay = r["rise"]["derivatives"][field] * nominal
    assert math.isclose(delay, math.log(9)*1e-6, rel_tol=.005), delay
    denergy = r["energy"]["derivatives"][field] * nominal
    expected = -5*math.exp(-5)
    if field == "dut.store.value":
        expected += 1-math.exp(-5)
    assert math.isclose(denergy, expected*1e-9, rel_tol=.0002), denergy
assert "mid" in run(deck, "--ask", "mid = at(step.v(out), 2us)")[0]["results"]

# An ideal sine source in a fixed C,V loop needs a current projection.
# Vout is unaffected by it. Check the adjoint against the exact phasor
# solution plus the decaying transient from zero initial charge.
divider = """V1 in 0 sin(0 1 1Meg)
C1 in out 1n
C2 out 0 1n
R1 out 0 100
.tran to=500n maxstep=5n rtol=1e-6
.measure vo v(out) at=400n
.measure draw i(V1) at=400n
"""


def divider_value(c1=1e-9, c2=1e-9, r=100):
    s = 1j*math.tau*1e6
    response = s*c1/(1/r+s*(c1+c2))
    angle = 400e-9*s.imag
    decay = math.exp(-400e-9/(r*(c1+c2)))
    return (response*complex(math.cos(angle)-decay, math.sin(angle))).imag


# KCL gives (C1+C2) dVout/dt = C1 dVin/dt - Vout/R.
def divider_current(c1=1e-9, c2=1e-9, r=100):
    w = math.tau*1e6
    return -c1*(c2*w*math.cos(400e-9*w) + divider_value(c1,c2,r)/r)/(c1+c2)


def projected_currents():
    exe = sys.argv[1]
    flags = ("sensitivity", "--json", "-")
    readings = solve_deck(exe, *flags, source=divider)["results"]
    for key, oracle in (("vo", divider_value), ("draw", divider_current)):
        answer = readings[key]
        assert math.isclose(answer["value"], oracle(), rel_tol=1e-6), answer
        for field, arg, value in [("C1.c", "c1", 1e-9), ("C2.c", "c2", 1e-9), ("R1.r", "r", 100)]:
            delta = value*1e-4
            lo, hi = (oracle(**{arg: value+sign*delta}) for sign in (-1,1))
            assert math.isclose(answer["derivatives"][field], (hi-lo)/(2*delta), rel_tol=1e-5), answer

    # The other end of a floating capacitor is on a DC supply. The exact
    # zero sample sees DC bias, but the first interval starts with C*omega.
    supplies = """V1 in 0 sin(.25 1 1Meg)
V2 ref 0 -.4
C1 in ref 1n
R1 in ref 1k
.tran to=300n rtol=1e-6
.measure dc i(V2) at=0
.measure right i(V2) at=1e-17
.measure charge i(V2) integral to=250n
"""
    readings = solve_deck(exe, *flags, source=supplies)["results"]
    w = math.tau*1e6
    for key, dv, area in (("dc", 0, .65), ("right", w, .65), ("charge", 1, .65*250e-9+1/w)):
        a = readings[key]
        assert math.isclose(a["value"], 1e-9*dv + area/1e3, rel_tol=1e-6), a
        assert math.isclose(a["derivatives"]["C1.c"], dv, rel_tol=1e-6), a
        assert math.isclose(a["derivatives"]["R1.r"], -area/1e6, rel_tol=1e-6), a
    delayed = supplies.replace("1Meg)", "1Meg 100n)")
    error = solve_deck(exe, *flags, source=delayed, ok=False)["error"]
    assert error["code"] == "E_SENSITIVITY", error

    # Nonlinear channel and fixed gate overlap. Perturb load resistance
    # while the device is off and channel width while it conducts.
    rect = (root/"tests/seams/cases/14_mos1_rectifier_cgs_sens_pss.cir").read_text()
    rect = rect.replace("v(out)", "i(Vin)").replace("rtol=1e-4", "rtol=1e-7")
    rect = rect.replace(".end", ".measure active i(Vin) at=22u\n.end")
    readings = solve_deck(exe, *flags, source=rect)["results"]
    for key, field, value in (("vo", "Rload.r", 1000), ("active", "M1.w", 200e-6)):
        slope = readings[key]["derivatives"][field]
        delta = .005*value
        variants = (solve_deck(exe, "run", "--json", "-", f"{field}={value+sign*delta}", source=rect)
                    for sign in (-1, 1))
        lo, hi = (row["results"][key]["value"] for row in variants)
        assert slope > 0 and math.isclose(slope, (hi-lo)/(2*delta), rel_tol=.01), (slope, lo, hi)


projected_currents()


def affine_outputs():
    """Instantaneous currents and voltages on driven C loops and L cutsets."""
    def solve(deck, *args):
        return solve_deck(sys.argv[1], "sensitivity", "--json", "-", *args, source=deck)["results"]

    def close(value, expected, atol=1e-14):
        assert math.isclose(value, expected, rel_tol=3e-6, abs_tol=atol), (value, expected)

    w = math.tau*1e4
    for law, gain in (("E1 n 0 in 0 2", 2), ("B1 n 0 V=2*v(in)", 2), ("H1 n 0 V1 100", -1)):
        branch = law[:2]
        deck = f"""V1 in 0 sin(0 1 10k)
R1 in 0 100
{law}
C1 n 0 1u
R2 n 0 1k
.tran to=25u rtol=1e-6
.measure dc i({branch}) at=0
.measure launch i({branch}) at=1e-17
.measure charge i({branch}) integral
.measure peak v(n) at=25u
"""
        row = solve(deck)
        # At launch the branch supplies C v'. At a quarter cycle it
        # has supplied C Δv plus the time integral of v/R.
        close(row["dc"]["derivatives"]["C1.c"], 0)
        close(row["launch"]["derivatives"]["C1.c"], -gain*w)
        close(row["peak"]["value"], gain)
        close(row["peak"]["derivatives"]["C1.c"], 0)
        close(row["charge"]["value"], -gain*(1e-6+1/(1e3*w)))
        close(row["charge"]["derivatives"]["C1.c"], -gain)
        if branch == "H1":
            close(row["launch"]["derivatives"]["R1.r"], gain*w*1e-6/100)
            close(row["peak"]["derivatives"]["R1.r"], -gain/100)
        if branch != "B1":
            field = branch+".gain"
            result = solve(deck, "--wrt", field)["launch"]
            close(result["derivatives"][field], result["value"]/(100 if branch == "H1" else 2))

    # Zero initial secondary current gives V2(0+) = 0. The primary
    # therefore sees the leakage inductance L1 (1-k²). At finite time
    # V2 solves V2' + R/L2 V2 = RM/L2 I1' with the same zero initial value.
    for law in ("I1 0 a sin(0 10m 10k)", "G1 0 a in 0 10m", "F1 a 0 V1 1", "B1 0 a I=10m*v(in)"):
        deck = f"""V1 in 0 sin(0 1 10k)
R1 in 0 100
{law}
L1 a 0 1m
L2 b 0 4m
K1 L1 L2 .8
R2 b 0 100
.tran to=17u rtol=1e-6
.measure dc v(a) at=0
.measure launch v(a) at=1e-17
.measure diff v(b,a) at=17u
"""
        row = solve(deck)
        close(row["dc"]["derivatives"]["K1.k"], 0)
        ramp = w*.01
        close(row["launch"]["value"], ramp*.001*(1-.8**2))
        close(row["launch"]["derivatives"]["K1.k"], -2*.8*.001*ramp)
        close(row["launch"]["derivatives"]["L2.l"], 0, atol=1e-9)

        def diff(k):
            t, rate, m = 17e-6, 100/.004, k*.002
            z = complex(math.cos(w*t)-math.exp(-rate*t), math.sin(w*t))
            secondary = ramp*rate*m*(z/(rate+1j*w)).real
            primary = .001*(1-k*k)*ramp*math.cos(w*t) + m/.004*secondary
            return secondary-primary

        close(row["diff"]["value"], diff(.8))
        close(row["diff"]["derivatives"]["K1.k"], (diff(.80001)-diff(.79999))/2e-5)
        if law.startswith("G"):
            gain = solve(deck, "--wrt", "G1.gain")["diff"]
            close(gain["derivatives"]["G1.gain"], diff(.8)/.01)

    # With symmetric drives the first stage sees noise gain 1+2Rf/Rg.
    # Finite open-loop gain A divides that gain by 1+gain/A and the
    # unity difference stage by 1+2/A. Input capacitor currents are free.
    amp = solve("""V1 p 0 sin(0 .1 10k)
V2 m 0 sin(0 -.1 10k)
Cp p 0 1n
Cm m 0 1n
E1 o1 0 p n1 1e5
E2 o2 0 m n2 1e5
Rf1 o1 n1 10k
Rf2 o2 n2 10k
Rg n1 n2 2k
R1 o1 inv 10k
R2 inv out 10k
R3 o2 vp 10k
R4 vp 0 10k
E3 out 0 vp inv 1e5
.tran to=25u
.measure output v(out) at=25u
""")["output"]
    close(amp["value"], -.2*11/(1+11e-5)/(1+2e-5))
    close(amp["derivatives"]["Rg.r"], .2*2e4/2e3**2/(1+11e-5)**2/(1+2e-5))
    close(amp["derivatives"]["Cp.c"], 0)


affine_outputs()

# The ideal source's current drops to zero at 1 ns, but the buffer
# precludes exact slope projection. No derivative of a fictitious ramp.
corner = """V1 a 0 pwl(0 0 1n 1 2n 1)
C1 a 0 1p
E1 b 0 a 0 1
.tran to=2n
.measure after i(V1) at=1.000000001n
.measure trip i(V1) rise=1 level=-.5m
.measure held v(b) at=1.5n
"""
case = subprocess.run([sys.argv[1], "sensitivity", "--json", "-"], timeout=15,
                      capture_output=True, text=True, input=corner)
answer = json.loads(case.stdout)["results"]
assert case.returncode == 1 and answer["held"]["derivatives"]["C1.c"] == 0, answer
assert answer["after"] == {"status": "unresolved_jump", "unit": "A"}, answer
assert answer["trip"] == {"status": "uncertain_crossing", "unit": "s"}, answer

# The first 10 attoseconds after a ramp corner need the internal stage
# contribution. C dv and L di give both the answer and its derivative.
for circuit, signal, field, rate in [
    ("V1 a 0 pwl(0 0 1n 0 2n 1)\nE1 b 0 a 0 2\nC1 b 0 .5p", "i(E1)", "C1.c", -2e9),
    ("I1 0 a pwl(0 0 1n 0 2n 1m)\nL1 a 0 1n\nE1 b 0 a 0 1", "v(0,b)", "L1.l", -1e6),
]:
    edge = 1.00000001e-9
    text = f"""{circuit}
.tran to=3n
.measure local {signal} integral from=1n to={edge}
.measure whole {signal} integral
"""
    case = subprocess.run([sys.argv[1], "sensitivity", "--json", "-"], timeout=15,
                          capture_output=True, text=True, input=text, check=True)
    report = json.loads(case.stdout)
    for name, duration in [("local", edge-1e-9), ("whole", 1e-9)]:
        answer = report["results"][name]
        slope = rate*duration
        assert math.isclose(answer["derivatives"][field], slope, rel_tol=1e-10), answer
        assert math.isclose(answer["value"], slope*report["parameters"][field], rel_tol=1e-10)

# Nonlinear depletion capacitance, negligible conduction. At the last
# point the source has deposited 0.7 pC independently of Cextra. For this
# constitutive law |Q| = Cextra |v| + 2 Cje (1 - sqrt(1 - |v|)).
for kind, source, edge, sign in [('npn', '0 a', 'rise', 1), ('pnp', 'a 0', 'fall', -1)]:
    text = f"""I1 {source} pwl(0 0 1n 1m 2n 1m)
Q1 0 a 0 stage
.model stage {kind} (is=1e-30 bf=100 cje=1p vje=1 mje=.5 fc=.6)
Cextra a 0 .5p
.tran to=1.2n maxstep=5p rtol=1e-4
.measure edge v(a) {edge}=1 level={sign*.4}
.measure final v(a) at=1.2n
"""
    case = subprocess.run([sys.argv[1], "sensitivity", "--json", "-"], timeout=15,
                          capture_output=True, text=True, input=text, check=True)
    report = json.loads(case.stdout)
    assert report["reverse_factors"] <= 2*report["steps"]+1 < report["reverse_solves"]
    answer = report["results"]
    value = answer["final"]["value"]
    knee = math.sqrt(1-sign*value)
    assert abs(.5*sign*value + 2*(1-knee) - .7) < 2e-6
    exact = -value / (.5e-12 + 1e-12/knee)
    assert math.isclose(answer["final"]["derivatives"]["Cextra.c"], exact, rel_tol=1e-10)
    assert abs(answer["edge"]["derivatives"]["Cextra.c"] - 400) < 1

# A checked edit may also change how a trajectory starts or is observed.
def typed(source, *edits, gradient=True, fail=False, incomplete=False):
    flags = ["sensitivity", "--json"] if gradient else ["--generic"]
    p = subprocess.run([sys.argv[1], *flags, "--mi", "-", *edits],
                       input=source, text=True, capture_output=True, timeout=15)
    assert (p.returncode != 0) == (fail or incomplete), (source, p.stderr, p.stdout)
    row = json.loads(p.stdout)
    if incomplete:
        assert row["status"] == "incomplete", row
    if fail:
        assert row["error"]["code"] == "E_SENSITIVITY" and "results" not in row, row
    return row


# A fixed window enclosing the complete ramp has charge -2*C. Moving
# the lower edge through the launch gives different one-sided slopes.
window = """net a, b
drive = V(a, 0, pwl(0s, 0V, 1ns, 0V, 2ns, 1V))
buffer = E(p=b, n=0, cp=a, cn=0, value=2)
store = C(b, 0, 1pF)
step = tran(stop=3ns, start=dc)
charge = integral(step.i(buffer), from=store.value*1kOhm, to=2ns)
"""
assert "moving window" in typed(window, fail=True)["error"]["message"]
fixed = typed(window.replace("store.value*1kOhm", "1ns"))
assert math.isclose(fixed["results"]["charge"]["derivatives"]["store.value"], -2)

# A 1 V RC step on a 10 V common mode has the same 40%-to-60%
# travel time in either direction. Linear interpolation can locate the
# crossings accurately while distorting their slopes in opposite directions.
for direction, rail, start, first, second in (("rising", 1, 0, 400, 600),
                                               ("falling", 0, 1, 600, 400)):
    rc = f"""net src, out, ref
offset = V(ref, 0, 10V)
drive = V(src, ref, {rail}V)
feed = R(src, out, 1kOhm)
store = C(out, ref, 1nF)
step = tran(stop=3us, start=state(store.v={start}V))
sample = at(step.v(out,ref), 2.5us)
"""
    events = rc + f"""a = crossings(step.v(out,ref), {direction}={first}mV).first
b = crossings(step.v(out,ref), {direction}={second}mV).first
span = elapsed(a,b)
"""
    plain = typed(rc, gradient=False)
    forward = typed(events, gradient=False)
    reverse = typed(events)
    assert forward["stats"]["steps"] == reverse["steps"]
    # An extra event request can change the mesh. Both runs still have
    # to resolve the independent point sample at the requested tolerance.
    exact = rail + (start - rail) * math.exp(-2.5)
    for row in (plain, forward):
        assert math.isclose(row["results"]["sample"]["value"], exact, rel_tol=1e-5)
    for name, scale in (("a", math.log(5/3)), ("b", math.log(5/2)), ("span", math.log(3/2))):
        result = reverse["results"][name]
        assert result["value"] == forward["results"][name]["value"]
        assert math.isclose(result["value"], 1e-6 * scale, rel_tol=1e-5)
        slope = result["derivatives"]["store.value"]
        assert math.isclose(slope, 1e3 * scale, rel_tol=.002 if name == "span" else .001), (
            direction, name, slope, 1e3 * scale)


# At one time constant the voltage is independent of R. Its fixed-time
# derivative must cancel sample motion even though the latter uses a
# time slope and the former uses a state derivative. Source current
# retains its explicit 1/R factor.
moving_rc = """net src, out
drive = V(src, 0, 1V)
feed = R(src, out, 1kOhm)
store = C(out, 0, 1nF)
step = tran(stop=5us, start=state(store.v=0.2*drive.value), rtol=1e-3)
tracked = at(step.v(src,out), feed.value*store.value)
frozen = at(step.v(src,out), 1us)
current = at(step.i(drive), feed.value*store.value)
"""
for tol in (1e-3, 1e-5):
    samples = typed(moving_rc.replace("1e-3", str(tol)), "--wrt", "feed.value")["results"]
    tracked = samples["tracked"]
    fixed = samples["frozen"]["derivatives"]["feed.value"]
    assert fixed == tracked["fixed_experiment_derivatives"]["feed.value"]
    exact = .8/math.e/1000
    assert math.isclose(fixed, exact, rel_tol=tol)
    dv = tracked["derivatives"]["feed.value"]
    assert abs(dv) < tol*exact
    # Differentiate I = -V/R. The voltage and time derivative each
    # contribute a discretization error to this current derivative.
    di = samples["current"]["derivatives"]["feed.value"]
    assert math.isclose(di, tracked["value"]/1e6 - dv/1000, rel_tol=1e-10)
    assert math.isclose(di, exact/1000, rel_tol=2*tol)

# A polynomial through a source corner would mix the two ramp slopes.
ramps = """net src
drive = V(src, 0, pwl(0s, 0V, 1us, 1V, 1.5us, 0V, 2us, 0V))
feed = R(src, 0, 1kOhm)
step = tran(stop=2us, start=dc, maxstep=100ns)
before = at(step.v(src), feed.value*0.992nF)
after = at(step.v(src), feed.value*1.001nF)
"""
values = typed(ramps)["results"]
for name, slope in (("before", .000992), ("after", -.002002)):
    assert math.isclose(values[name]["derivatives"]["feed.value"], slope, rel_tol=1e-12)


def verify(source, expected):
    row = typed(source)
    assert row["derivative_scope"]["parameter"] == "checked_device_field"
    assert row["derivative_scope"]["linked_inputs"]
    low, high = [typed(source, f"store.value={value}nF", gradient=False)["results"]
                 for value in (.999, 1.001)]
    for name, slope in expected.items():
        actual = row["results"][name]["derivatives"]["store.value"] * 1e-9
        independent = (high[name]["value"] - low[name]["value"]) / .002
        assert math.isclose(actual, slope, rel_tol=.002), (name, actual, slope)
        assert math.isclose(actual, independent, rel_tol=.002), (name, actual, independent)
    return row["results"]


linked = Path(__file__).with_name("moving.mi").read_text()
time_slope = (math.log(2)-1)*1e-6
sample_slope = .5*math.exp(-.5)
rows = verify(linked, dict(half=time_slope, sample=sample_slope))
assert rows["half"]["fixed_experiment_derivatives"]["store.value"] > 0
assert rows["sample"]["fixed_experiment_derivatives"]["store.value"] < 0
printed = subprocess.check_output([sys.argv[1], "sensitivity", "--mi", "-"],
                                  input=linked, text=True, timeout=15)
assert "store.value affects initial store.v" in printed
assert "store.value  -" in printed and "store.value  +" in printed

# A dependent static voltage at the source drops an earlier storage row.
# It must not move the gradient onto a different initial condition.
fixed_loop = linked.replace("store = C", "fixed = C(src, 0, 1pF)\nstore = C").replace(
    "state(store", "state(fixed.v=1V, store")
verify(fixed_loop, dict(half=time_slope, sample=sample_slope))
# A tied storage voltage is invalid after a field edit, even when the
# initializer retained its row and dropped the *other* capacitor.
for when in ("store = C", "step = tran"):
    tied = linked.replace(when, "pinned = C(out, 0, 1pF)\n" + when).replace(
        "state(store", "state(pinned.v=0V, store")
    typed(tied, fail=True)

blank = linked.replace("state(store.v=1V*(store.value/1nF-1))", "discharged")
tracking = blank.replace("500mV", "500mV*1nF/store.value")
verify(tracking, dict(half=time_slope, sample=-sample_slope))
# At nominal threshold the source starts exactly on the level. Raising
# the threshold a little selects an earlier edge, despite a clean slope
# on the nominal first event. The separate fixed sample remains useful.
corner = tracking.replace("V(src, 0, 1V)", "V(src, 0, pwl(0s, 500mV, 100ns, 750mV, 200ns, 250mV, 300ns, 1V))").replace(
    "crossings(step.v(out)", "crossings(step.v(src)")
tied = typed(corner, incomplete=True)["results"]
assert tied["half"]["status"] == "ambiguous_crossing"
assert "derivatives" not in tied["half"] and "derivatives" in tied["sample"]
typed(corner.replace("500ns", "100ns*store.value/1nF"), fail=True)

observed = tracking + """
late = crossings(step.v(out), rising=750mV).first
interval = elapsed(half, late)
moving = at(step.v(out), 500.125ns*(store.value/1nF)^2)
charge = integral(step.i(drive), from=feed.value*store.value/4, to=3*store.value*feed.value/4)
energy = delivered(drive, charge)
"""
joules = 1e-9 * (math.exp(-.25)-math.exp(-.75))
values = verify(observed, dict(interval=(math.log(2)+1)*1e-6, energy=joules,
                               charge=-joules, moving=.500125*math.exp(-.500125)))
for key in ("derivatives", "fixed_experiment_derivatives"):
    d = {name: v[key]["store.value"] for name,v in values.items()}
    assert d["interval"] == d["late"]-d["half"]
    assert d["energy"] == -d["charge"]

rl = """net a
feed = R(a, 0, 1kOhm)
coil = L(a, 0, 1uH)
step = tran(stop=1ns, start=state(coil.i=1mA*(coil.value/1uH)^2), maxstep=1ps)
initial = at(step.i(coil), 0s)
sample = at(step.i(coil), 500ps)
"""
values = typed(rl)["results"]
for name, t in (("initial",0), ("sample",.5)):
    expected = 1e-3*math.exp(-t)
    actual = values[name]["derivatives"]["coil.value"] * 1e-6
    assert math.isclose(actual, (2+t)*expected, rel_tol=1e-5), (name,actual)
for case in (
    blank.replace("500ns", "0s*store.value/1nF"),
    blank.replace("500ns", "2us*store.value/1nF"),
    blank.replace("maxstep=1ns", "maxstep=1ns*store.value/1nF"),
    blank.replace("start=discharged", "start=dc, temperature=300.15K*store.value/1nF"),
    blank.replace("500mV", "500mV*(store.value/1nF)^(store.value/1nF)"),
    blank + "\nz = integral(step.i(drive), to=2us*store.value/1nF)\n",
):
    typed(case,fail=True)

# An explicit checked override follows every active branch of a binding.
base, large, undo = run("--stream", "--reuse", "--wrt", "dut.c",
                        text=f'base "{deck}"\nlarge - dut.c=1.5nF\nundo -\n')
assert base["results"] == undo["results"]
assert large["parameters"] == {"dut.c":1.5e-9}
assert base["derivative_scope"]["binding"] == dict(
    name="dut.c", unit="F", field_derivatives={"dut.store.value":1})
assert base["results"]["rise"]["derivatives"]["dut.c"] == r["rise"]["derivatives"]["dut.store.value"]
assert base["reverse_solves"] == undo["reverse_solves"]
rail = run(deck, "--wrt", "rail")[0]
assert rail["derivative_scope"]["binding"]["field_derivatives"] == {"drive.value":1}
results = rail["results"]
assert abs(results["rise"]["derivatives"]["rail"]) < 1e-17
assert results["rise"]["fixed_experiment_derivatives"]["rail"] < -8e-6
assert math.isclose(results["energy"]["derivatives"]["rail"], 2*results["energy"]["value"],
                    rel_tol=1e-10)
run(deck, "--wrt", "dut.c", "dut.store.value=200pF", success=False)

coupled = """param scale = 1
component Stage(src, out, ref; ratio=1) {
    param r = 1kOhm / ratio
    feed = R(src, out, r)
    store = C(out, ref, 1nF * ratio^2)
}
net src, out
drive = V(src, 0, 1V)
dut = Stage(src=src, out=out, ref=0, ratio=scale+scale-1)
step = tran(stop=2us, start=state(dut.store.v=1V*(scale-1)), maxstep=1ns, rtol=1e-6)
half = crossings(step.v(out), rising=500mV/dut.ratio).first
"""
for param, opts, expected, fields in (
    ("scale", [], 2*math.log(2)-3, {"dut.feed.value":-2000, "dut.store.value":4e-9}),
    ("dut.ratio", [], math.log(2)-1, {"dut.feed.value":-1000, "dut.store.value":2e-9}),
    ("scale", ["dut.feed.value=1kOhm"], 4*math.log(2)-3, {"dut.store.value":4e-9}),
    ("scale", ["dut.ratio=1"], -1, {}),
):
    row = typed(coupled, "--wrt", param, *opts)
    assert row["derivative_scope"]["parameter"] == "checked_binding"
    assert row["derivative_scope"]["binding"]["field_derivatives"] == fields
    actual = row["results"]["half"]["derivatives"][param]
    a,b = [typed(coupled, *opts, f"{param}={v}", gradient=False)["results"]["half"]["value"]
           for v in (.999, 1.001)]
    assert abs(actual-expected*1e-6) < 3e-9, (param,actual,expected)
    assert abs(actual-(b-a)/.002) < 3e-9, (param,actual,b,a)

# All four source signs, with repeated dependence through the control pins.
sources = """param gain = 2
net a, b, out
drive = V(a, 0, gain*1V)
buf = E(p=b, n=0, cp=a, cn=0, value=gain)
gm = G(p=0, n=out, cp=b, cn=0, value=gain*1mS)
bias = I(0, out, gain*1mA)
load = R(out, 0, 1kOhm)
dc = op()
y = dc.v(out)
"""
assert math.isclose(typed(sources, "--wrt", "gain")["results"]["y"]["derivatives"]["gain"],13)
mirror = (root/"tests/mi_device/mirror.mi").read_text()
args = ("--experiment", "match", "--wrt")
match = typed(mirror,*args,"dut.width")
assert match["derivative_scope"]["binding"]["field_derivatives"] == {"dut.copy.w":1,"dut.diode.w":1}
assert abs(match["results"]["source_current"]["derivatives"]["dut.width"]) < 1e-10
assert match["results"]["gate_bias"]["derivatives"]["dut.width"] < -6e4
assert typed(mirror,*args,"offset.value")["results"]["drain_offset"]["derivatives"]["offset.value"] == 1
typed(mirror,*args,"nch.kp",fail=True)
typed(fixed_loop,"--wrt","drive.value",fail=True)
for invalid in (coupled.replace("1ns,", "1ns*scale,"),
                coupled.replace("1V)", "pwl(0s, 1V, 1us, scale*1V))"),
                coupled.replace("ratio^2", "ratio^scale")):
    typed(invalid, "--wrt","scale",fail=True)
typed(coupled,"--wrt","no_such_parameter",fail=True)

# Native --wrt uses the physical fields and case spelling of the bound
# deck. One resistor divider has both a moving DC input and a moving pole.
def native(source, key):
    p = subprocess.run([sys.argv[1], "sensitivity", "--json", "--wrt", key, "-"],
                       input=source, text=True, capture_output=True, check=True, timeout=15)
    reply = json.loads(p.stdout)
    assert reply["derivative_scope"]["parameter"] == "resolved_device_field"
    result = reply["results"]["out"]
    assert len(reply["parameters"]) == len(result["derivatives"]) == 1
    return result


divider = """Vin in 0 1 ac 1
Rtop in out 1k
Rload out 0 1k
Cout out 0 1n
"""
dc = divider + ".op\n.measure out v(out)\n"
assert native(dc,"rtop.R")["derivatives"] == {"Rtop.r": -.00025}
assert native(dc,"Vin.dc")["derivatives"] == {"Vin.dc": .5}
ac = divider + ".ac freq=1Meg\n.measure out v(out) mag\n"
expected = .5/(1+math.pi**2)**.5
assert math.isclose(native(ac,"Vin.ac")["derivatives"]["Vin.ac"], expected)
freq = native(ac,"ac.freq")
assert math.isclose(freq["derivatives"]["ac.freq"], -expected*math.pi**2/(1+math.pi**2)/1e6)
assert freq["derivatives"]["ac.freq"] == freq["frequency_derivative"]
shared(sys.argv[1])

# At t=tau, a ramp into a one-pole network has reached 1/e of
# the DC response at the final drive. Both sources use the same
# sensor, but the H output sees a divider before the capacitor.
controlled = """V1 i 0 pwl(0 0 100n 1)
Rin i a 100
Vs a 0 0
F1 0 f Vs 2
Rf f 0 100
Cf f 0 1n
H1 h 0 Vs -200
Rs h g 200
Rg g 0 200
Cg g 0 1n
.tran to=100n maxstep=100p
.measure vf v(f) at=100n
.measure vg v(g) at=100n
"""
for output, field, gain, scale in (("vf","F1.gain",2,1), ("vg","H1.gain",-200,.005)):
    answer = solve_deck(sys.argv[1],"sensitivity","--json","-",source=controlled)["results"][output]
    assert math.isclose(answer["value"],gain*scale/math.e,rel_tol=2e-6), answer
    assert math.isclose(answer["derivatives"]["Rin.r"],-gain*scale/(100*math.e),rel_tol=2e-6), answer
    for edit in (gain, 0):
        row = solve_deck(sys.argv[1],"sensitivity","--json","--wrt",field,"-",f"{field}={edit}",
                         source=controlled)["results"][output]
        assert math.isclose(row["derivatives"][field],scale/math.e,rel_tol=2e-6), row

# For a unit step into a series RLC, the kth stationary capacitive
# voltage is 1 - (-M)^k, M = exp(-pi*zeta/sqrt(1-zeta^2)).
ringing = Path(__file__).with_name("ringing.cir")
def ringing_results(*args, gradient=False):
    flags = ["sensitivity", "--json"] if gradient else ["--generic"]
    return json.loads(subprocess.check_output([sys.argv[1], *flags, ringing, *args],
                                              timeout=15))["results"]


ring = ringing_results(gradient=True)
observed = ringing_results()
zeta = 10*math.sqrt(1e-9/1e-6)
decay = math.exp(-math.pi*zeta/math.sqrt(1-zeta*zeta))
for name, k in (("overshoot", 1), ("undershoot", 2)):
    r = ring[name]
    t = k*math.pi*math.sqrt(1e-9*1e-6/(1-zeta*zeta))
    assert r["extremum_bracket"][0] < t < r["extremum_bracket"][1]
    assert math.isclose(r["extremum_at"], t, rel_tol=2e-5)
    assert r["value"] == observed[name]["value"]
    assert math.isclose(r["value"], 1-(-decay)**k, abs_tol=2e-7)
    log_r = k*(-decay)**k*math.pi*zeta/(1-zeta*zeta)**1.5
    for key, nominal, factor in (("Rloss.r", 20, 1), ("Ltrace.l", 1e-6, -.5), ("Cload.c", 1e-9, .5)):
        actual = r["derivatives"][key]*nominal
        assert math.isclose(actual, factor*log_r, rel_tol=.0003), (name, key, actual, factor*log_r)
    lo, hi = [ringing_results(f"Rloss.r={20*(1+sign*.001)}")[name] for sign in (-1,1)]
    assert math.isclose((hi["value"]-lo["value"])/.002, log_r, rel_tol=.0001)
assert ring["inverted"]["derivatives"] == {k: -x for k,x in ring["overshoot"]["derivatives"].items()}

# A peak-to-peak objective seeds the same reverse sweep with both signs.
# The first crest and trough have different R, L and C derivatives.
span = ringing_results("--ask", "span v(out) pp from=60n to=275n", gradient=True)["span"]
assert span["value"] == ring["overshoot"]["value"] - ring["undershoot"]["value"]
assert span["minimum_bracket"] == ring["undershoot"]["extremum_bracket"]
assert span["maximum_bracket"] == ring["overshoot"]["extremum_bracket"]
for key, actual in span["derivatives"].items():
    expected = ring["overshoot"]["derivatives"][key] - ring["undershoot"]["derivatives"][key]
    assert math.isclose(actual, expected, rel_tol=1e-9), (key, actual, expected)

# Two cycles can have tied crests, tied troughs or both. A clipped
# window can select an endpoint even inside the first accepted segment.
pp = solve_deck(sys.argv[1], "sensitivity", "--json", "-", source="""V1 a 0 sin(0 1 1Meg)
R1 a b 100
R2 b 0 100
.tran to=2u maxstep=1n
.measure periodic v(b) pp
.measure repeated_high v(b) pp from=113n to=1.4u
.measure repeated_low v(b) pp from=315n to=1.9u
.measure clipped v(b) pp from=113.33n to=450n
.measure single v(b) pp from=113n to=937n
.measure reverse v(0,b) pp from=113n to=937n
""", ok=False)
assert pp["solve"] == "ok" and pp["status"] == "incomplete"
for key in ("periodic", "repeated_high", "repeated_low"):
    assert pp["results"][key] == {"status": "ambiguous_extremum", "unit": "V"}, pp
assert pp["results"]["clipped"]["status"] == "extremum_on_window_boundary", pp
for key in ("single", "reverse"):
    for field, exact in (("R1.r", -.005), ("R2.r", .005)):
        assert math.isclose(pp["results"][key]["derivatives"][field], exact, rel_tol=1e-10), pp

# The decaying startup transient separates both extrema in this
# two-period window. V2' + R/L2 V2 = RM/L2 I1', with V2(0) = 0.
loaded = solve_deck(sys.argv[1], "sensitivity", "--json", "-", source="""V1 in 0 sin(0 1 100k)
G1 0 a in 0 10m
L1 a 0 1m
L2 b 0 4m
K1 L1 L2 .8
R2 b 0 100
.tran to=50u
.measure swing pp v(b) from=30u to=50u
""")["results"]["swing"]


def secondary(t):
    w, rate, mutual = math.tau*1e5, 100/.004, .8*.002
    z = complex(math.cos(w*t)-math.exp(-rate*t), math.sin(w*t))
    return w*.01*rate*mutual*(z/(rate+1j*w)).real


samples = [secondary(i*1e-9) for i in range(30000,50001)]
expected = max(samples)-min(samples)
assert math.isclose(loaded["value"], expected, rel_tol=1e-5), loaded
assert math.isclose(loaded["derivatives"]["K1.k"], expected/.8, rel_tol=1e-5), loaded

# Distinguish a repeated maximum, a source corner, a clipped peak and a
# flat top from a failed solve. Another objective still has a valid slope.
corners = """V1 a 0 pwl(0 0 1n 1 2n 0 3n 1 4n 0 5n 2 6n 2 7n 0)
R1 a 0 10
.tran to=7n maxstep=10p
.measure repeated v(a) max to=4n
.measure kink v(a) max to=1.5n
.measure clipped v(a) max to=0.5n
.measure plateau v(a) max
.measure normal i(V1) at=1n
"""
case = subprocess.run([sys.argv[1], "sensitivity", "--json", "-"], timeout=15,
                      capture_output=True, text=True, input=corners)
report = json.loads(case.stdout)
assert case.returncode == 1 and report["status"] == "incomplete" and report["solve"] == "ok"
for key, status in [("repeated", "ambiguous_extremum"), ("kink", "nonsmooth_extremum"),
                    ("clipped", "extremum_on_window_boundary"), ("plateau", "ambiguous_extremum")]:
    r = report["results"][key]
    assert r["status"] == status and "derivatives" not in r, r
assert report["results"]["normal"]["derivatives"] == {"R1.r": .01}

# A moving window still contains the peak. Its motion adds no term.
peak = typed("""net rail, a, out
drive = V(rail, 0, 1V)
loss = R(rail, a, 20Ohm)
trace = L(a, out, 1uH)
load = C(out, 0, 1nF)
step = tran(stop=280ns, start=discharged, maxstep=100ps, rtol=1e-6)
high = max(step.v(out), from=loss.value*1nF, to=160ns)
low = min(step.v(out), from=120ns, to=275ns)
""", "--wrt", "loss.value")["results"]["high"]
assert peak["fixed_experiment_derivatives"] == peak["derivatives"]
assert peak["derivatives"]["loss.value"] == ring["overshoot"]["derivatives"]["Rloss.r"]

# The last crossing of the upper limit occurs on the way back from
# overshoot. It erases all earlier events, including the first exit.
entry = ("--ask", "ready v(out) settled upper=1.2")
settle = ringing_results(*entry, gradient=True)["ready"]
lo, hi = [ringing_results(*entry, f"Rloss.r={20+s*.002}")["ready"]["value"] for s in (-1,1)]
assert settle["value"] > ring["overshoot"]["extremum_at"]
assert math.isclose(settle["derivatives"]["Rloss.r"], (hi-lo)/.004, rel_tol=.001), settle

# Only the active one of two linked band edges can move a confirmed
# final entry. Polarity reversal switches which edge is active.
ramp = """net a
param level = 432.7mV
drive = V(a, 0, pwl(0s, 0V, 10ns, 1V))
load = R(a, 0, 1kOhm)
step = tran(stop=10ns, start=dc, maxstep=.2ns)
up = settled(step.v(a), lower=level, upper=level+1V)
down = settled(step.v(0,a), lower=-level-1V, upper=-level)
never = settled(step.v(a), lower=1.2V)
all = settled(step.v(a), upper=2V)
"""
arrival = typed(ramp, "--wrt", "level", incomplete=True)["results"]
for name in ("up", "down"):
    assert math.isclose(arrival[name]["value"], 4.327e-9)
    assert math.isclose(arrival[name]["derivatives"]["level"], 1e-8)
    assert arrival[name]["fixed_experiment_derivatives"] == {"level": 0}
assert arrival["never"] == {"status": "not_settled", "unit": "s"}
assert arrival["all"] == {"status": "settling_on_window_boundary", "unit": "s"}

# The final excursion vanishes exactly when the band touches the
# analytic peak. Neither one-sided branch is a valid local slope.
case = subprocess.run([sys.argv[1], "sensitivity", "--json", ringing, "--ask",
                       f"touch v(out) settled upper={1+decay:.17g}"],
                      capture_output=True, text=True, timeout=15)
assert case.returncode == 1
assert json.loads(case.stdout)["results"]["touch"] == {"status": "uncertain_settling", "unit": "s"}
