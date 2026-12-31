"""Terminal work and instantaneous power with independent energy balances."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

solver = Path(sys.argv[1]).resolve()
here = Path(__file__).resolve().parent


def run(deck, *args, edits=(), error=None):
    p = subprocess.run([solver, *args, "-", *edits], input=deck, text=True, capture_output=True, timeout=20)
    row = json.loads(p.stdout)
    if error:
        assert p.returncode and row["error"]["code"] == error, (row, deck)
    else:
        assert not p.returncode and row["status"] == "ok", (row, deck)
    return row


def value(row, name, unit="W"):
    result = row["results"][name]
    assert result["unit"] == unit and result["status"] == "ok", result
    return result["value"]


def check(row, name, target, unit="W", rel=1e-10, absolute=0.):
    actual = value(row, name, unit)
    assert math.isclose(actual, target, rel_tol=rel, abs_tol=absolute), (name, actual, target)


# Opposite endpoint voltages and currents give equal endpoint powers.
# A trapezoid of watts overstates both resistor and driver energy by 3x.
driver = (here/"driver.cir").read_text()
for method in ("sdirk2", "bdf", "trap"):
    row = run(driver, "--ask", "mid FIND p(Rload) WHEN v(in,ref)=.5",
              "--ask", "clip AVG p(Rload) from=.25u to=.75u", edits=["tran.method="+method])
    check(row, "center", 0, absolute=1e-25)
    check(row, "avg", 1e-3/3)
    check(row, "work", -1e-9/3, "J")
    check(row, "heat", 1e-9/3, "J")
    check(row, "minimum", 0, absolute=1e-25)
    check(row, "peak", .001)
    check(row, "ripple", .001)
    check(row, "rms", .001/math.sqrt(5))
    check(row, "slope", 2000, "W/s")
    check(row, "mid", .00025)
    check(row, "clip", .001/12)
    assert math.isclose(row["stats"]["extremum_at"]["minimum"], .5e-6)

with tempfile.TemporaryDirectory() as directory:
    trace = Path(directory, "trace.csv")
    run(driver, "--trace", trace, "--trace-probe", "work", "--trace-probe", "heat")
    with trace.open() as f:
        records = list(csv.DictReader(f))
    for r in records:
        assert math.isclose(float(r["work[W]"]), -float(r["heat[W]"]), abs_tol=1e-20)

# The 3 V rail supplies 3 pC to R1 and receives 1 pC when the
# buffer rises by 2 V. Vdc absorbs (-2 V)*(-2 pC). The tap leaves
# SDIRK without a slope projection at either end of the ramp.
rail = """Vret ret 0 5
Vdc rail ret -2
Vin in 0 pwl(0 0 1n 0 2n 1 3n 1)
Rtap in tap 1k
E1 buf 0 tap 0 2
C1 buf rail .5p
R1 rail 0 3k
.tran to=3n
.measure energy p(Vdc) integral
.measure mean p(Vdc) avg
"""
for method in ("sdirk2", "bdf", "trap"):
    for extra in ("", ".measure charge i(Vdc) integral\n"):
        row = run(rail+extra, edits=["tran.method="+method])
        check(row, "energy", 4e-12, "J")
        check(row, "mean", 4e-3/3)
        if extra:
            check(row, "charge", -2e-12, "C")
        if method == "sdirk2":
            assert row["stats"]["jump_quadratures"]["energy"] == 2, row

# A switching BSIM4 inverter has displacement current even on its
# fixed rail. Its 1 V source transfers numerically equal J and C.
if json.loads(subprocess.check_output([solver, "--version", "--json"]))["models"]["bsim4"]:
    inverter = """.model n4 nmos level=54 version=4.8.2 capmod=2 igcmod=0 toxe=1.5n vth0=.35
.model p4 pmos level=54 version=4.8.2 capmod=2 igcmod=0 toxe=1.5n vth0=-.35
Vdd vdd 0 1
Vin in 0 pulse(0 1 10p 10p 10p 40p 100p)
Mp out in vdd vdd p4 w=2u l=.1u
Mn out in 0 0 n4 w=1u l=.1u
Cload out 0 5f
.tran to=300p maxstep=1p rtol=1e-7 atol=1e-12 method=bdf
"""
    def supply(signal):
        return run(inverter + f".measure supply {signal}(Vdd) integral from=100p to=200p\n")
    current, power = supply("i"), supply("p")
    transferred = value(current, "supply", "C")
    assert transferred < -5e-15, current
    check(power, "supply", transferred, "J")
    assert power["stats"]["steps"] == current["stats"]["steps"]

# Differential capacitance C0*(1+v+2*v^2). Energy is integral V dQ.
for cap, energy in (("1p", lambda v: 1e-12*v*v/2),
                    ("c0=1p vc1=1 vc2=2", lambda v: 1e-12*(v*v/2+v**3/3+v**4/2))):
    deck = f"""V1 in 0 pwl(0 0 1n 1 2n 0)
C1 in 0 {cap}
.tran to=2n rtol=1e-6
.meas stored INTEG p(C1) from=.25n to=1n
.meas back INTEG p(C1) from=1n to=2n
.meas roundtrip INTEG p(C1)
.meas source INTEG p(V1) to=1n
.meas hold AVG p(C1) to=1n
.meas at_turn p(C1) at=1n
"""
    row = run(deck)
    check(row, "stored", energy(1)-energy(.25), "J")
    check(row, "back", -energy(1), "J")
    check(row, "roundtrip", 0., "J", absolute=1e-25)
    check(row, "source", -energy(1), "J", rel=5e-6)
    check(row, "hold", energy(1)*1e9)
    check(row, "at_turn", .001 if cap == "1p" else .004, rel=1e-6)

# An ideal voltage ramp fixes an exponential diode current even with a
# heavy parallel load. Integrate V*Is*(exp(V/Vt)-1) in voltage coordinates.
vt = 300.15*1.380649e-23/1.602176634e-19
diode = """V1 pad 0 pwl(0 -.05 10u .55)
Iload pad 0 1
D1 pad 0 j
.model j d (is=1f)
.tran to=10u
.meas pulse p(D1) integral
.meas midpoint p(D1) at=5u
.meas least p(D1) min
"""
def primitive(v):
    return 1e-15*(vt*(v-vt)*math.exp(v/vt)-v*v/2)
for load in ("1", "0"):
    row = run(diode, edits=["Iload.dc="+load])
    check(row, "pulse", (primitive(.55)-primitive(-.05))*1e-5/.6, "J")
    check(row, "midpoint", .25e-15*math.expm1(.25/vt))
    check(row, "least", 0, absolute=1e-30)

# Depletion work for C(v)=1 pF/sqrt(1-v). Check both signs
# and a window cutting through accepted steps.
def reverse_work(magnitude):
    u = math.sqrt(1+magnitude)
    return 1e-12*(2*u**3/3-2*u+4/3)


reverse = """V1 a 0 pwl(0 0 1n -1 2n 0)
D1 a 0 rect
.model rect d(is=1e-28 cjo=1p)
.tran to=2n
.measure up p(D1) integral to=1n
.measure down p(D1) integral from=1n
.measure part p(D1) avg from=.25n to=.75n
.measure charge i(D1) integral to=1n
"""
for method in ("bdf", "trap"):
    edits = ["tran.method="+method]
    row = run(reverse, edits=edits)
    check(row, "up", reverse_work(1), "J")
    check(row, "down", -reverse_work(1), "J")
    check(row, "part", (reverse_work(.75)-reverse_work(.25))/.5e-9)
    check(row, "charge", 2e-12*(1-math.sqrt(2)), "C")

    # A linear junction behind 100 ohms draws -1 mA*(1-exp(-t/100 ps)).
    # Multiplying by the external ramp includes series dissipation.
    row = run(reverse.replace("cjo=1p", "cjo=1p rs=100 m=0"), edits=edits+["tran.rtol=1e-6"])
    check(row, "up", 1e-12*(.5-.01*(1-11*math.exp(-10))), "J", rel=1e-6)

    # Diffusion charge Q=TT*J adds TT times the first moment of dJ.
    row = run("""V1 a 0 pwl(0 0 1n .55)
D1 a 0 rect
.model rect d(is=1p tt=3n)
.tran to=1n rtol=1e-6
.measure energy p(D1) integral
""", edits=edits)
    moment = (.55-vt)*math.exp(.55/vt)+vt
    check(row, "energy", 1e-12*((1e-9*vt/.55+3e-9)*moment-1e-9*.55/2), "J", rel=1e-6)

# Voltage sources at all external terminals give an independent power
# balance. BJT base current and external contact resistances both matter.
for card in ("""Q1 d g s n
.model n npn (is=1e-15 bf=50 rb=40 re=2 rc=5)""",
             """M1 d g s s n w=2u l=1u
.model n nmos (level=1 vto=.4 kp=200u)"""):
    for ref in (0, 3):
        row = run(f"""Vr s 0 {ref}
Vd d s 1
Vg g s .65
{card}
.op
.measure device P({card[:2]})
.measure drive i(Vd)
.measure gate i(Vg)
""")
        expected = -value(row,"drive","A")-.65*value(row,"gate","A")
        assert expected > 0
        check(row, "device", expected, rel=1e-7)

# A controlled output consumes or supplies power relative to both pins.
row = run("""Vx x 0 2
Vref r 0 1
G1 r 0 x r 2m
R1 x r 1k
.op
.measure load p(G1)
.measure resistor p(R1)
.measure supply p(Vx)
.measure ref p(Vref)
""")
check(row, "load", .002)
check(row, "resistor", .001)
check(row, "supply", -.002)
check(row, "ref", -.001)

typed = """net a
drive = V(a, 0, pwl(0s, 0V, 1us, 1V))
load = R(a, 0, 1kOhm)
step = tran(stop=1us, start=dc)
readout = at(step.p(load), 500ns)
work = integral(step.p(drive))
heating = avg(step.p(load))
"""
row = run(typed, "--mi")
check(row, "readout", .00025)
check(row, "work", -1e-9/3, "J")
check(row, "heating", .001/3)
run("V1 n 0 1 ac 1\n.ac freq=1k\n.meas bad p(V1) mag", error="E_PROBE")

# Iload = u, Vload = 1-u. Even with two zero-watt endpoints, a load
# rated at 3/16 W is overloaded for half the ramp. The end of the last
# violation is the start of the safe suffix, including clipped windows.
overload = (here/"overload.cir").read_text()
for method in ("sdirk2", "bdf", "trap"):
    row = run(overload, "--ask", "later p(Iload) cross=2 level=.1875",
              "--ask", "inside p(Iload) settled lower=.1875 to=.6u",
              "--ask", "clip p(Iload) settled upper=.1875 from=.4u to=.9u",
              edits=["tran.method="+method])
    check(row, "high", .25)
    check(row, "length.trig", .25e-6, "s")
    check(row, "length.targ", .75e-6, "s")
    check(row, "length", .5e-6, "s")
    for name in ("safe", "later", "clip"):
        check(row, name, .75e-6, "s")
    check(row, "inside", .25e-6, "s")
    check(row, "sample", .75, "V")
    check(row, "rate", -5e5, "W/s")

    # At a capacitor slope jump the arrival occurs at the knot. Do not
    # fit a fictitious VI curve between the arriving and departing states.
    row = run("""V1 x 0 pwl(0 1 1n 1 2n 2 3n 2)
C1 x 0 1p
.tran to=3n
.measure high p(C1) rise=1 level=.25m
.measure low p(C1) fall=1 level=.25m
.measure safe p(C1) settled upper=.25m
.measure back p(V1) settled lower=-.5m
""", edits=["tran.method="+method])
    check(row, "high", 1e-9, "s")
    for name in ("low", "safe", "back"):
        check(row, name, 2e-9, "s")

# Two distinct contacts, one contact at a passive zero, or no resolved
# arrival when a tolerance-sized change could create a pair.
flags = ["--ask", "tangent p(Iload) rise=1 level=.25",
         "--ask", "clear p(Iload) rise=1 level=.3"]
# The stationary point can be interior to a step or on a rounded knot.
for edits in ([], ["tran.maxstep=62.5n"], ["tran.method=bdf"], ["tran.method=trap"]):
    proc = subprocess.run([solver, "-", *flags, *edits], input=overload,
                          text=True, capture_output=True, timeout=20)
    data = json.loads(proc.stdout)
    assert data["solve"] == "ok" and data["status"] == "incomplete", data
    assert data["results"]["tangent"] == {"unit":"s", "status":"uncertain_crossing"}
    assert data["results"]["clear"] == {"unit":"s", "status":"no_crossing_in_window"}
info = json.loads(subprocess.check_output([solver, "--inspect", "-"], input=overload, text=True, timeout=20))
assert {q["signal_unit"] for q in info["queries"] if q["unit"] == "s"} == {"W"}, info
row = run(driver, "--ask", "down p(Rload) fall=1 level=.5m",
          "--ask", "up p(Vin) fall=1 level=-.5m",
          "--ask", "zero p(Rload) cross=1 level=0")
check(row, "down", .5e-6*(1-math.sqrt(.5)), "s")
check(row, "up", .5e-6*(1+math.sqrt(.5)), "s")
check(row, "zero", .5e-6, "s")

# A 10 micro-ohm high-side shunt dissipates 2.5 pW at 500 microamps.
# The voltage drop here is smaller than the default voltage tolerance.
row = run("""Vbus rail 0 48
Rsh rail load 10u
Iload load 0 pwl(0 0 1u 1m)
.tran to=1u
.measure stop p(Rsh) rise=1 level=2.5p
.measure keep p(Rsh) settled lower=2.5p
.measure half i(Rsh) rise=1 level=.5m
""")
check(row, "stop", 5e-7, "s", rel=1e-6)
check(row, "keep", value(row, "half", "s"), "s")

# Two lobes on each full triangle. Counting only endpoint sign changes
# misses all 400 crossings in the first 100 cycles.
row = run("""Vbat feed 0 1
Rpath feed node 1
Iload node 0 pulse(0 1 0 1u 1u 0 2u)
.tran to=200u
.measure target p(Iload) cross=400 level=.1875
.measure narrow p(Iload) cross=2 level=.1875 from=198.5u to=199.5u
""")
check(row, "target", 199.75e-6, "s")
check(row, "narrow", 199.25e-6, "s")

# Choose a threshold from the independent Shockley law at 0.25 V.
level = .25e-15*math.expm1(.25/vt)
row = run(diode, "--ask", f"forward p(D1) rise=1 level={level}",
          "--ask", f"stable p(D1) settled lower={level}")
for name in ("forward", "stable"):
    check(row, name, 5e-6, "s")

window = typed.replace("0s, 0V", "0s, -1V") + """
off = crossings(step.p(load), falling=250uW).first
on = nth(crossings(step.p(load), either=250uW), 2)
hot = settled(step.p(load), lower=250uW)
sample = at(step.v(a), when=off)
valid = elapsed(off, on)
"""
row = run(window, "--mi")
check(row, "on", .75e-6, "s")
check(row, "hot", .75e-6, "s")
check(row, "valid", .5e-6, "s")
check(row, "sample", -.5, "V")
run(window.replace("250uW", "250uA"), "--mi", error="E_UNIT")

run(driver, "--ask", "bad p(missing) at=0", error="E_PROBE")

# Below channel threshold, the gate draws displacement current. At
# 150 ps, Cgd transfers 20 uA to the drain and Cgs takes 8 uA. The
# source and body are grounded so total work also follows from KCL.
gate = (here/"gate.cir").read_text()
for method in ("sdirk2", "bdf", "trap"):
    row = run(gate, "--ask", "returning p(M1) fall=1 level=-11u",
              "--ask", "recovered p(M1) settled lower=-11u", edits=[f"tran.method={method}"])
    # The 100 ps gate edge reverses power instantly. After that,
    # P = 28 uA * Vgate - 14 uW re-enters the band at Vgate = 3/28 V.
    check(row, "returning", 100e-12, "s")
    check(row, "recovered", (100 + 500*3/28)*1e-12, "s")
    check(row, "absorbed", .1*28e-6-.7*20e-6)
    check(row, "gate", -.1*28e-6)
    check(row, "drain", .7*20e-6)
    delta = .5*(4e-15*.2**2 + 10e-15*((.7-.2)**2-.7**2))
    check(row, "stored", delta, "J")
    assert abs(math.fsum(value(row, term, "J") for term in ("stored","drive","hold"))) < 1e-24
    assert row["stats"]["unknowns"] == 4

sweep = run("""V1 a 0 1
R1 a 0 2k
.dc V1 -1 1 1
.measure p p(R1)
.measure v p(V1)
""")
for point in sweep["sweep"]["points"]:
    check(point, "p", point["value"]**2/2000)
    check(point, "v", -point["value"]**2/2000)

indexed = run("""V1 rail 0 1
.subckt leg x
R1 x 0 1k
.ends
.parallel 5 rail
Xbank rail leg
.endparallel
.tran to=1u
.meas one p(Xbank[1].R1) avg
.meas total p(Xbank.R1) avg
""")
check(indexed, "one", 1e-3)
check(indexed, "total", 5e-3)

# A 50 µV excitation on a high rail used to stall Newton at t=0.
# Only the 1 pF path to ground can draw current from the reference.
# The nonlinear companion checks the local differential capacitance.
w = math.tau * 20e6
angle = math.radians(40) + w*15e-9
signal, slope = 50e-6*math.sin(angle), 50e-6*w*math.cos(angle)
for bias, stray, k in ((400, False, 0), (-12, True, 0), (400, True, 1e8)):
    law = "Q={10p*(x+1e8*x*x*x)}" if k else "10p"
    current = 10e-12*(1 + 3*k*signal**2)*slope
    leak = 1e-12*slope if stray else 0
    for method in ("sdirk2", "bdf", "trap"):
        row = run(f"""Vref ref 0 {bias}
V1 x ref sin(0 50u 20Meg 0 0 40)
C1 x ref {law}
{'Cstray x 0 1p' if stray else ''}
.tran to=30n maxstep=1n rtol=1e-6 atol=1e-12 method={method}
.measure sense v(x,ref) at=15n
.measure displacement i(C1) at=15n
.measure source i(V1) at=15n
.measure supply i(Vref) at=15n
.measure work_rate p(Vref) at=15n
""")
        check(row, "sense", signal, "V", rel=1e-5)
        check(row, "displacement", current, "A", rel=1e-5)
        check(row, "source", -current-leak, "A", rel=1e-5)
        check(row, "supply", -leak, "A", rel=1e-5)
        check(row, "work_rate", -bias*leak, rel=1e-5)

# A 600 mV/ns local ramp drives 1.2 mA through a 2 pF isolation
# capacitor. Its static bias affects stored work but not charge transfer.
floating = here / "floating.cir"


def check_floating(row, left, right):
    span = left + right + .3
    check(row, "absolute", left + .3, "V")
    check(row, "remote", -right, "V", absolute=1e-14)
    check(row, "span", span, "V")
    check(row, "drive", .3, "V")
    check(row, "calibration", 1e-14, "V")
    check(row, "crossing", 100e-12 + (400.3 - left)/6e8, "s")
    check(row, "local_crossing", 600e-12, "s")
    for name in ("left", "right", "forward", "reverse"):
        check(row, name, 1.2e-3 if name == "forward" else -1.2e-3, "A")
    for name in ("Qleft", "Qright", "Qsen", "Qrev", "Qcap"):
        check(row, name, 1.2e-12 if name in ("Qsen", "Qcap") else -1.2e-12, "C", rel=1e-6)
    check(row, "Wleft", -left * 1.2e-12, "J")
    check(row, "Wright", -right * 1.2e-12, "J", absolute=1e-25)
    check(row, "Wstored", span * 1.2e-12, "J")
    check(row, "power", span * 1.2e-3)
    check(row, "Id", 4.5e-6, "A")
    check(row, "Pd", value(row, "local", "V") * 4.5e-6)


for method in ("bdf", "trap", "sdirk2"):
    row = run(floating.read_text(), edits=["tran.method="+method])
    check_floating(row, 400, 400)

with tempfile.TemporaryDirectory() as directory:
    trace = Path(directory, "all.csv")
    run(floating.read_text(), "--trace", trace)
    with trace.open() as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        assert abs(float(r["v(hi)"]) - 400) < 1e-10, r
        assert abs(float(r["v(lo)"]) + 400) < 1e-10, r
        assert abs(float(r["i(Vsen)"]) + float(r["i(Vrev)"])) < 1e-14, r
    assert math.isclose(float(rows[-1]["v(gate)"]), 400.6)
    trace = Path(directory, "selected.csv")
    run(floating.read_text(), "--trace", trace, "--trace-probe", "span", "--trace-probe", "calibration")
    with trace.open() as f:
        rows = list(csv.DictReader(f))
    assert math.isclose(float(rows[-1]["span[V]"]), 800.6)
    assert math.isclose(float(rows[-1]["calibration[V]"]), 1e-14)

commands = f"""base "{floating}"
moved - Vleft.dc=400.1 Vright.dc=-200
invalid - Vleft.dc=wrong
zero - Vleft.dc=399.9 Vright.dc=0
reset -
"""
p = subprocess.run([solver, "--stream", "--reuse"], input=commands, text=True, capture_output=True, timeout=15)
base, moved, invalid, zero, reset = map(json.loads, p.stdout.splitlines())
assert p.returncode == 1 and invalid["status"] != "ok", p
check_floating(base, 400, 400)
check_floating(moved, 400.1, -200)
check_floating(zero, 399.9, 0)
assert base["results"] == reset["results"], reset

# Disconnect the inter-domain path. The reference now carries zero
# even though its supply feeds the transistor. Retain terminal polarity
# and local power across the device connected directly to this reference.
isolated = floating.read_text().partition("Vsen")[0] + """.tran to=1.4n maxstep=10p
.measure return_charge i(Vleft) integral
.measure supply i(Vdd) at=1.4n
.measure driver p(Vdd) at=1.4n
.measure stored p(Cload) integral
.measure relative v(out,hi) at=1.4n
.measure drain p(M1) at=1.4n
.measure gate v(gate) at=1.4n
"""
for method in ("bdf", "trap", "sdirk2"):
    row = run(isolated, edits=["tran.method="+method])
    check(row, "return_charge", 0, "C", absolute=1e-23)
    check(row, "gate", 400.6, "V")
    check(row, "driver", value(row, "supply", "A"))
    volts = value(row, "relative", "V")
    check(row, "stored", .5e-14*(volts*volts-1), "J")
    check(row, "drain", 4.5e-6*volts)
