"""Time-weighted power, clipped waveform moments and triggered one-sided observations."""
import json
import math
from pathlib import Path
import subprocess
import sys

solver = Path(sys.argv[1]).resolve()
here = Path(__file__).resolve().parent


def run(deck, *args, status="ok", edits=(), error=None):
    p = subprocess.run([solver, *args, "-", *edits], input=deck, text=True, capture_output=True, timeout=20)
    row = json.loads(p.stdout)
    if error:
        assert p.returncode and row["error"]["code"] == error, (deck, row)
    else:
        assert p.returncode == int(status != "ok") and row["status"] == status and row["solve"] == "ok", row
    return row


def check(row, name, expected, unit="V", rel=1e-12, absolute=0.):
    r = row["results"][name]
    assert r["status"] == "ok" and r["unit"] == unit, r
    assert math.isclose(r["value"], expected, rel_tol=rel, abs_tol=absolute), (name, r, expected)


def missing(row, name, reason):
    r = row["results"][name]
    assert "value" not in r and r["status"] == reason, (name, r)


# Predict the third complete cycle without fitting a trace. On each ramp,
# i(t) = C*slope + (i0 - C*slope)*exp(-t/RC). The capacitor reaches an
# extremum wherever this current vanishes, including inside either ramp.
def gate():
    tau, capacitance, resistance = 1e-6, 10e-9, 100
    current = square = 0.
    extreme = []
    for cycle in range(3):
        start = current
        for seconds, slope, volts in ((1e-7, 1e8, 0), (4.9e-6, 0, 10),
                                      (1e-7, -1e8, 10), (4.9e-6, 0, 0)):
            a = capacitance*slope
            b = current - a
            decay = math.exp(-seconds/tau)
            if cycle == 2:
                if slope:
                    extreme.append(volts - slope*tau*math.log(-a/b))
                elif volts == 10:
                    trip = 20.1e-6 + tau*math.log(current/.03)
                square += a*a*seconds + 2*a*b*tau*(1-decay) + b*b*tau*(1-decay*decay)/2
            current = a + b*decay
    return (math.sqrt(square/1e-5), max(extreme)-min(extreme), trip,
            -current*resistance, (start-current)*tau/1e-5)


heat, swing, trip, end, signed = gate()
assert 0.095 < heat*heat*100 < 0.096
for method in ("auto", "bdf"):
    row = run((here/"gate.cir").read_text(), edits=["tran.method="+method])
    check(row, "heat", heat, "A", 5e-6)
    check(row, "swing", swing, rel=2e-6)
    check(row, "drive.when", trip, "s", 2e-6)
    check(row, "drive", .03, "A")
    check(row, "slew", 3e6, "V/s", .005)
    check(row, "endgate", end, rel=5e-6)
    # The signed trapezoids nearly cancel. The isolated node proves
    # that both currents integrate to the capacitor's charge change.
    check(row, "signed", signed, "A", absolute=2e-14)
    assert row["stats"]["sampling"]["signed"] == [[2e-5,2e-5],[3e-5,3e-5]]
    check(row, "stored", signed, "A", absolute=2e-14)


ramps = """* Unequal segment lengths, independent regions and a differential output
.param trip=.75
V1 a 0 pwl(0 -2 2u 2 3u 1 4u -1)
R1 a 0 1k
V2 b 0 pwl(0 0 2u 1 4u 2)
.tran to=4u
"""
asks = """a AVG v(a) FROM=.5u TO=2.75u
b RMS i(R1) from=.5u to=2u
c PP V(a,b) from=.5u to=2.75u
d DERIV V(a) at=2u
e FIND i(V1) WHEN V(b)={trip} RISE=1
f DERIV i(V1) WHEN V(a)=0 cross=2
g WHEN V(a)=0
h FIND i(V1) at=1.5u
i v(a) rms from=0 to=2u
j v(a) deriv at=0
k INTEG v(a) from=.5u to=2.75u
l TRIG v(a) val=0 rise=1 TARG v(a) val=0 fall=1
"""
for flags, card in (([], ".meas tran "), (["--legacy"], ".measure "), (["--generic"], ".measure TRAN ")):
    row = run(ramps+"".join(card+ask+"\n" for ask in asks.splitlines()), *flags, "--record")
    check(row, "a", .875)
    check(row, "b", .001, "A")
    check(row, "c", 2.25)
    check(row, "d", 2e6, "V/s")
    check(row, "e.when", 1.5e-6, "s")
    check(row, "e", -.001, "A")
    check(row, "f", 2000, "A/s")
    check(row, "g", 1e-6, "s")
    check(row, "h", -.001, "A")
    check(row, "i", 2/math.sqrt(3))
    check(row, "j", 2e6, "V/s")
    check(row, "k", 1.96875e-6, "V*s")
    check(row, "l", 2.5e-6, "s")
    queries = {q["name"]:q for q in row["record"]["experiment"]["queries"]}
    assert queries["e"]["when"] == "e.when" and queries["f"]["metric"] == "deriv"
    assert len(row["stats"]["sampling"]["c"]) == 2


# One accepted straight voltage ramp can hide a highly curved diode current.
# Compare both a heavy parallel load and a much finer accepted grid.
clamp = """Vdrive pin 0 pwl(0 .55 10u 0)
Iload pin 0 1
Dprotect pin 0 probe
.model probe d (is=1e-15)
.tran to=10u
.measure avg AVG i(Dprotect)
.meas rms RMS i(Dprotect) from=1u to=6u
.meas slew deriv i(Dprotect) when i(Dprotect)=1u fall=1
.meas shoot find i(Dprotect) when v(pin)=.22
.meas vin find v(pin) when i(Dprotect)=1u fall=1
"""
vt = 300.15*1.380649e-23/1.602176634e-19
z = .55/vt
for load in (1, 0):
    row = run(clamp, edits=[f"Iload.dc={load}"])
    check(row, "avg", 1e-15*(math.expm1(z)/z-1), "A")
    def moment(n):
        return (math.exp(.9*z*n)-math.exp(.4*z*n))/(.5*z*n)
    check(row, "rms", 1e-15*math.sqrt(moment(2)-2*moment(1)+1), "A")
    check(row, "slew", -(1e-6+1e-15)*z/1e-5, "A/s")
    check(row, "shoot", 1e-15*math.expm1(.22/vt), "A")
    check(row, "vin", vt*math.log1p(1e9))
tiny = clamp.split(".measure")[0].replace("0 .55 10u 0", "0 -1p 10u 1p")
check(run(tiny+".measure z RMS i(Dprotect)\n"), "z", 1e-27/(vt*math.sqrt(3)), "A")


# A jump has zero duration. Do not draw a sloped chord across its limits.
corner = """Vdrive pin 0 pwl(0 0 1n 1 2n 0)
C1 pin 0 1p
R1 pin 0 1k
.tran to=2n
.meas pp pp i(C1)
.meas rms rms i(C1)
.meas avg avg i(C1) from=.25n to=1n
.meas at_jump find v(pin) when i(C1)=0 fall=1
.meas slope deriv v(pin) when i(C1)=0 fall=1
.meas jumping find i(Vdrive) when i(C1)=0 fall=1
.meas missing find v(pin) when i(C1)=2m
"""
row = run(corner, status="incomplete")
for name, target in (("pp",.002), ("rms",.001), ("avg",.001)):
    check(row, name, target, "A")
check(row, "at_jump", 1)
missing(row, "slope", "unresolved_jump")
missing(row, "jumping", "unresolved_jump")
for name in ("missing", "missing.when"):
    missing(row, name, "no_crossing_in_window")


# Confirmation may be later than the sample itself, or may never come.
plateau = """V1 n 0 pwl(0 .4999 1n .5 2n .5 3n .51)
V2 x 0 pwl(0 0 3n 3)
.tran to=3n maxstep=1n rtol=.001 atol=10n
.meas when_n FIND v(x) WHEN v(n)=.5 to=1n
"""
row = run(plateau)
check(row, "when_n", 1)
assert row["stats"]["confirmed_at"]["when_n"] == 3e-9
row = run(plateau.replace("3n .51","3n .49"), status="incomplete")
for name in ("when_n", "when_n.when"):
    missing(row, name, "uncertain_crossing")

for ask, code in (
        ("x AVG v(a) to=0", "E_WINDOW"), ("x rms v(a) from=4u", "E_WINDOW"),
        ("x PP v(a) to=5u", "E_WINDOW"), ("x DERIV v(a)", "E_MEASURE"),
        ("x FIND v(a) when i(R1)=0 rise=1 fall=2", "E_MEASURE"),
        ("x FIND v(a) when v(b)=0 cross=0", "E_RANGE"),
        ("x FIND v(a) when v(missing)=0", "E_PROBE"),
        ("x find v(a) at=5u", "E_WINDOW"), ("x rms v(a) form=1n", "E_FIELD"),
        ("ac x v(a) mag", "E_MEASURE"), ("x when v(a)=1 at=2u", "E_MEASURE")):
    run(ramps, "--ask", ask, error=code)
run(ramps+".measure x.when v(b) at=1u\n.meas X find v(b) when v(a)=0", error="E_DUPLICATE")

# Both probes can select different indexed copies in an otherwise
# synchronized bank. k replicas share a stamp, each current stays per-copy.
bank = """V1 rail 0 pwl(0 0 1n 1 2n 0)
.subckt leg pin
R1 pin 0 1k
.ends
.parallel 5 rail
Xbank rail leg
.endparallel
.tran to=2n
.meas tran one rms i(Xbank[1].R1)
.meas tran pair find i(Xbank[2].R1) when i(Xbank[3].R1)=.4m rise=1
"""
row = run(bank, edits=["Xbank[3].R1.r=2k"])
check(row, "one", .001/math.sqrt(3), "A")
check(row, "pair.when", .8e-9, "s")
check(row, "pair", .0008, "A")

# A checked experiment can name a single event and hang several probes
# on it. Check the closed-form one-pole step, including branch orientation.
checked = """net src, out
drive = V(src, 0, 1V)
feed = R(src, out, 1kOhm)
store = C(out, 0, 1nF)
step = tran(stop=2us, start=discharged, rtol=1e-6)
half = crossings(step.v(out), either=500mV).first
bias = avg(step.i(store), to=1us)
ripple = pp(step.v(out), to=1us)
heat = rms(step.i(feed), to=1us)
supply = at(step.i(feed), when=half)
slope = deriv(step.v(out), when=half)
early = deriv(step.i(feed), 500ns)
"""
row = run(checked, "--mi", "--ask", "reverse = at(step.i(drive), when=half)")
check(row, "half", math.log(2)*1e-6, "s", 1e-6)
check(row, "supply", 5e-4, "A")
check(row, "reverse", -5e-4, "A")
check(row, "slope", 5e5, "V/s", 1e-3)
check(row, "bias", .001*(1-math.exp(-1)), "A", 1e-6)
check(row, "ripple", 1-math.exp(-1), "V", 1e-6)
check(row, "heat", .001*math.sqrt((1-math.exp(-2))/2), "A", 1e-6)
check(row, "early", -1e3*math.exp(-.5), "A/s", 1e-3)
for edit, error in (("when=bias", "E_MEASURE"), ("when=2ns", "E_MEASURE")):
    run(checked.replace("when=half", edit), "--mi", error=error)
run(checked.replace("500ns", "500mV"), "--mi", error="E_UNIT")
run(checked.replace("to=1us", "to=0s"), "--mi", error="E_WINDOW")
run(checked.replace("500mV", "2V"), "--mi", status="incomplete")


# Current direction depends on the resistor orientation, independently
# of which terminal of the grounded capacitor was declared first.
gate_deck = (here/"gate.cir").read_text()
for r, c, sign in (("gate in", "0 gate", -1), ("in gate", "0 gate", 1)):
    changed = gate_deck.replace("Rgate in gate", "Rgate "+r).replace("Cgate gate 0", "Cgate "+c)
    row = run(changed, "--ask", "net i(Rgate) integral from=20u to=30u")
    check(row, "signed", sign*signed, "A", absolute=1e-15)
    check(row, "net", sign*signed*1e-5, "C", absolute=1e-20)

# A third terminal at the node spoils the current identity. With equal
# 1k resistors the Thevenin source is 0.5 V behind 500 ohms.
leak = """Vdrive in 0 1
Rcharge in out 1k
Rleak out 0 1k
Cgate out 0 1n
.tran to=1u init=given rtol=1e-6
.meas avg avg i(Rcharge)
.meas cap avg i(Cgate)
"""
row = run(leak)
check(row, "avg", .001*(.5+.25*(1-math.exp(-2))), "A", 1e-6)
check(row, "cap", .0005*(1-math.exp(-2)), "A", 1e-6)

# At 1 V bias, 1 A through 1 F for just 1 fs gives about 4.5 ULPs.
# Stay with Ohm's law for R rather than trusting the rounded voltage step.
row = run("""Vdrive in 0 2
Rcharge in out 1
Cgate out 0 1 ic=1
.tran to=1e-15 init=given
.meas avg avg i(Rcharge)
""")
check(row, "avg", -math.expm1(-1e-15)/1e-15, "A")
assert len(row["stats"]["sampling"]["avg"]) == 1
