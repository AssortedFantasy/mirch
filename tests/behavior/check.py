"""Bias, small-signal slopes and finite-slope PWM timing from independent equations."""

import cmath
import itertools
import json
import math
import subprocess
import sys

from conditional import conditional
from coupled import coupled
from derivative import derivative
from feedback import feedback
from phase import phase_detector
from storage import storage


def solve(deck, *edits, error=None):
    p = subprocess.run([sys.argv[1], "-", *edits], input=deck, capture_output=True, text=True)
    row = json.loads(p.stdout)
    if error:
        assert p.returncode and row["error"]["code"] == error, row
        return row["error"]["message"]
    assert not p.returncode and row["status"] == "ok", row
    return {k: v["value"] for k, v in row["results"].items()}


def check(actual, **expected):
    for name, target in expected.items():
        assert math.isclose(actual[name], target, abs_tol=1e-14, rel_tol=1e-11), (actual, name, target)


# Split the input between two sources so that the last KVL correction
# survives rounding. Both the small value and its slope must survive.
for sign, bias in [("+", .9), ("-", -.878)]:
    deck = f"""V1 in a 10m
V2 a 0 1m
Bcmp out 0 V={{.9*(1{sign}tanh(50*(v(in)-({bias}))))}}
.op
.measure y v(out)
"""
    tail = solve(deck)["y"]
    assert math.isclose(tail, 1.8/(1+math.exp(88.9)), rel_tol=1e-12), tail


# Two instances of one law share a kernel even though their limits engage
# on different sides. Controls are subcircuit ports, including +/- names.
deck = """.subckt stage VC+ VC- out gain=2
.param cap=4
Bclip out 0 V={LIMIT(gain*V(VC+, VC-),-cap,cap)}
.ends
Vsrc vp 0 5 ac 1
Vref vm 0 4
X1 vp vm x stage
X2 vm vp y stage gain=5
Rx x 0 2k
Erail rail 0 VALUE = {limit(pwr(v(y),2),v(x,vm),v(vp,x))}
Gcl 0 k value={IF( (v(x)>5 | v(y)<0),V(x)*1m,0)}
Rcl k 0 1k
Etbl p 0 TABLE {abs(v(k))} = (0,0) (1,1) (3,5)
Bq q 0 v={v(y)<=-3 ? pwr(-v(x),2) : 0}
Bload 0 z I=table(v(x),-2,-1m,1,2m,3,3m)
Rz z 0 1k
Etemp t 0 value={5u*(TEMP-27)}
.temp 127
"""
probes = [f".measure {node} v({node})" for node in "xykpqzt"]
probes += [".measure rail v(rail)", ".measure current i(X1.Bclip)"]
op = deck + ".op\n" + "\n".join(probes)
ac = deck + ".ac freq=1k\n" + "\n".join(f"{p} real" for p in probes)
check(solve(op), x=2, y=-4, k=2, p=3, q=4, z=2.5, rail=3, current=-.001, t=.0005)
check(solve(ac), x=2, y=0, k=2, p=4, q=8, z=1, rail=-1, current=-.001, t=0)
# TABLE holds endpoints and chooses the right-hand slope at knots.
check(solve(op, "X1.gain=-5"), x=-4, k=-4, p=5, z=-1)
check(solve(ac, "X1.gain=-5"), x=0, k=0, p=0, z=0)
check(solve(ac, "X1.gain=1"), x=1, k=1, p=2, z=.5)

# Nonlinear feedback with an analytic root and slope. x + x^2 = 6,
# so x=2 from zero bias and dx/dv = 1/(1+2*x).
loop = """V1 in 0 6 ac 1
R1 in x 1k
Bload x 0 I={1m*V(x)*V(x)}
"""
x = solve(loop + ".op\n.measure x v(x)")["x"]
assert x > 0 and abs((6-x-x*x)*1e-3) < 1e-12, x  # KCL within 1 pA
check(solve(loop + ".ac freq=1k\n.measure dx v(x) real"), dx=1/(1+2*x))

# A 1 V/us input ramps a floating gate from 0 to 5 V in 10 ns.
# Charge from a 1 us RC at 1 us follows by integrating the linear ramp.
pwm = """V1 ramp 0 pwl(0 0 1u 1)
V2 sw 0 12
Bcmp gate sw V={limit(2.5+500*(v(ramp)-.58),0,5)}
R gate out 1k
C out sw 1n ic=0
.tran to=1u init=given
.measure edge v(gate,sw) rise=1 level=2.5
.measure final v(out,sw) at=1u
.measure initial v(out,sw) at=0
"""
actual = solve(pwm)
check(actual, edge=.58e-6, initial=0)
final = 5*(1 - math.exp(-.415)*(-math.expm1(-.01))/.01)
assert abs(actual["final"] - final) < 3e-6, (actual, final)

# Reordering the two limits still clamps. The inactive expression has
# no effect, even though its logarithm is outside the domain.
probe = "B x 0 v={%s}\n.op\n.measure x v(x)"
check(solve(probe % "if(0,ln(-1),limit(2,5,0))"), x=2)
check(solve(probe % "max(abs(-2),min(3,4)) + tanh(0)"), x=3)
for expr in ("limit(sqrt(-1),0,5)", "if(1/0,2,3)", "exp(1e6)"):
    solve(probe % expr, error="E_DEVICE")
for expr in ("table(1,0,0,0,1)", "table(1,0,0)", "table(1,1,0,-1,1)"):
    solve(probe % expr, error="E_RANGE")
solve(probe % "unknown(3)", error="E_BEHAVIOR")
solve(probe % "v(y)+missing", error="E_PARAM")
solve(probe % "v(y)+1M", error="E_SCALE")
solve(probe % "limit(1,2)", error="E_SYNTAX")
solve(probe % ("(1+" * 70 + "1" + ")"*70), error="E_RANGE")

# A 10 uA current on a 400 V rail produces a 1 nV shunt drop.
# Refer the difference to the high side before applying gain and
# computing the small-signal slope at that bias.
sense = """Vrail bus 0 400
Vin input 0 1 ac 1
Gload bus tap input 0 10u
Rtap tap bus 100u
Bdrive gain 0 V={tanh(1e9*(v(tap)-v(bus)))}
Bsum same 0 V={1e9*(v(tap)+-v(bus))}
Brev rev 0 V={1e9*(v(bus)-v(tap))}
Bamp amp 0 V={1e9*(v(tap)-v(bus))+1e-3*v(bus)}
Gsen 0 sensed value={1e6*(v(tap)-v(bus))}
Rsen sensed 0 1k
"""
names = ["gain", "same", "rev", "amp", "sensed"]
measures = [f".measure {n} v({n})" for n in names]
check(solve(sense + ".op\n" + "\n".join(measures)),
      gain=math.tanh(1), same=1, rev=-1, amp=1.4, sensed=1)
check(solve(sense + ".ac freq=1k\n" + "\n".join(m + " real" for m in measures)),
      gain=1/math.cosh(1)**2, same=1, rev=-1, amp=1, sensed=1)

# The sign matters even when both absolute terminal voltages round to 400.
check(solve("""Vrail bus 0 400
Gload bus tap input 0 1n
Vin input 0 1
Rtap tap bus 1u
Bdrive out 0 V={if(v(tap)>v(bus),1,0)}
.op
.measure trip v(out)
"""), trip=1)

# In one instance both references resolve to ground. Kernel sharing
# must preserve the independent references in the other instances.
check(solve(""".subckt stage tap bus r s out
B1 out 0 V={V(tap,r)-V(bus,s)}
.ends
V1 a 0 2
V2 b 0 .5
X1 a b 0 0 x stage
X2 a b b a y stage
X3 a b b 0 z stage
.op
.measure x v(x)
.measure y v(y)
.measure z v(z)
"""), x=1.5, y=3, z=1)

# Report each differential control, including pins beyond Device::pin.
def report(*args):
    result = subprocess.run([sys.argv[1], *args], input=op, capture_output=True, text=True, check=True)
    return json.loads(result.stdout)["devices"]


rail = next(d for d in report("inspect", "-") if d["name"] == "Erail")
assert rail["pins"] == ["rail", "0", "y", "0", "x", "vm", "vp", "x"], rail
devices = report("bias", "-", "--json")
terminals = devices["Erail"]["terminals"]
assert [t["node"] for t in terminals.values()] == rail["pins"]
assert all(t["i"] == 0 for t in terminals.values())
check(devices["Bload"]["terminals"]["p"], i=.0025)
check(devices["Bload"]["terminals"]["n"], i=-.0025)

# At V(n)=1, d(3*n^2)/dn=6. A matched divider gives gain 3 and
# 500 ohms of noise resistance. The ideal sources add no noise. The
# loaded current version adds the 1 kohm load's independent Johnson PSD.
for source, extra in (("Bamp out 0 V={3*pwr(v(n),2)}", 0),
                      ("Eamp out 0 VALUE={3*pwr(v(n),2)}", 0),
                      ("Gamp 0 out VALUE={3m*pwr(v(n),2)}\nRload out 0 1k", 1000)):
    noise = f"""Vin in 0 2 ac 1
R1 in n 1k
R2 n 0 1k
{source}
.ac freq=1k
.measure out v(out) mag
"""
    result = subprocess.run([sys.argv[1], "--noise", "--input", "Vin", "-"],
                            input=noise, capture_output=True, text=True, check=True)
    data = json.loads(result.stdout)
    assert data["noise_laws"] == ["ideal_behavioral_source"], data
    point = data["results"]["out"]["points"][0]
    psd = 4 * 1.380649e-23 * 300.15 * (36 * 500 + extra)
    check(point, gain_real=3)
    assert math.isclose(point["output_psd"], psd, rel_tol=1e-11), (point, psd)

# Branch control references the child source, even when it appears later.
# The positive reference direction goes into the source's first terminal.
sensed = """.subckt sense inp output
Bamp output 0 V={-2k*I(Vsen)+time*1e6}
Vsen inp 0 2 ac 1
R inp 0 1k
.ends
X1 in a sense
Bcur 0 b I={I(X1.Vsen)}
R b 0 1k
"""
check(solve(sensed + ".op\n.measure a v(a)\n.measure b v(b)"), a=4, b=-2)
check(solve(sensed + ".ac freq=1k\n.measure a v(a) real\n.measure b v(b) real"), a=2, b=-1)
check(solve(sensed + ".tran to=1u\n.measure a v(a) at=1u\n.measure b v(b) at=0"), a=5, b=-2)
for wrong in ("R", "unknown"):
    solve(sensed.replace("I(Vsen)", f"I({wrong})") + ".op", error="E_CONTROL")

# A 3 ps pulse lies between every stage of the initial 1 us trial.
# Check the jump area, the two separate roots and the response of real
# storage. An absolute floor for the tiny integral would hide lost charge.
for test in ("time>.71u && time<.710003u", "(time-.71u)*(time-.710003u)<0",
             "v(a)>.71 && v(a)<.710003", "-I(Vdrive)>.71m && -I(Vdrive)<.710003m"):
    hidden = f"""Vdrive a 0 pwl(0 0 1u 1)
Rsen a 0 1k
Bpulse gate 0 V={{if({test},5,0)}}
Rout gate cap 1k
Cout cap 0 1n
.tran to=1u
.measure edge v(gate) rise=1 level=2.5
.measure off v(gate) fall=1 level=2.5
.measure area v(gate) integral
.measure final v(cap) at=1u
"""
    v = solve(hidden)
    check(v, edge=.71e-6, off=.710003e-6)
    assert math.isclose(v["area"], 5*3e-12, rel_tol=1e-8), v
    predicted = -5*math.expm1(-3e-6)*math.exp(-.289997)
    assert math.isclose(v["final"], predicted, rel_tol=2e-4), v
solve(hidden.replace(".tran", ".tran method=bdf"), error="E_OPTION")

# Two continuous implementations of the same triangular pulse.
for x in ("1e6*time", "v(a)"):
    triangle = f"""Vdrive a 0 pwl(0 0 1u 1)
Ecurve e 0 table {{{x}}} = (.71,0) (.7100015,5) (.710003,0)
Gclip 0 g value={{limit(5m-abs({x}-.7100015)*3333.3333333,0,5m)}}
R g 0 1k
.tran to=1u
.measure e v(e) rise=1 level=2.5
.measure g v(g) rise=1 level=2.5
"""
    check(solve(triangle), e=.71000075e-6, g=.71000075e-6)

# The control is a solved capacitor voltage rather than the clock
# or a prescribed ramp. Vcap=1-exp(-t/RC) crosses 0.5 at RC*ln(2).
rc_signal = """V1 hi 0 1
R1 hi m 1k
C1 m 0 1n ic=0
Bprobe y 0 V={IF(V(m)>.5 && V(m)<.500001,5,0)}
.tran to=3u init=given
.measure edge v(y) rise=1 level=2.5
.measure area v(y) integral
"""
v = solve(rc_signal)
assert math.isclose(v["edge"], 1e-6*math.log(2), rel_tol=2e-6), v
assert math.isclose(v["area"], -5e-6*math.log1p(-2e-6), rel_tol=1e-7), v

# An ideal voltage ramp drives a capacitor through a series ammeter.
# C*dV/dt=1 mA jumps at t=0 and at 1 us, no voltage crosses a threshold.
for sensor in ("Vdrive", "Vmeter"):
    branch = f"""Vdrive in 0 pwl(0 0 1u 1 2u 1)
Vmeter load in 0
C1 load 0 1n
Bprobe y 0 V={{IF(-I({sensor})>.5m,5,0)}}
.tran to=2u
.measure edge v(y) rise=1 level=2.5
.measure off v(y) fall=1 level=2.5
.measure area v(y) integral
.measure start v(y) at=.25u
.measure final v(y) at=1.5u
"""
    check(solve(branch), edge=0, off=1e-6, area=5e-6, start=5, final=0)

# All sampled outputs can be zero, including the guard operands after
# exponent underflow. Splitting at a smooth minimum or zero factor
# exposes the two sides of the hidden pulse.
for guard, first, area in [
    ("exp(-pwr((time-.71u)/1p,2))>.5", .71e-6-1e-12*math.sqrt(math.log(2)),
     10e-12*math.sqrt(math.log(2))),
    ("(time-.7u)*(time-.701u)*(time-.8u)*(time-.801u)<0", .7e-6, 1e-8),
]:
    v = solve(f"""B1 a 0 v={{if({guard},5,0)}}
.tran to=1u
.measure area v(a) integral
.measure on v(a) rise=1 level=2.5
""")
    assert math.isclose(v["area"], area, rel_tol=1e-8), v
    assert math.isclose(v["on"], first, rel_tol=1e-11), v

# Two cascaded comparators both respond at the same accepted time.
# Publishing a partially settled solution would invent a 5 V glitch.
check(solve("""Ba a 0 v={if(time>.5u,5,0)}
Bb b 0 v={if(v(a)>2,5,0)}
Bglitch z 0 v={v(a)-v(b)}
.tran to=1u
.measure glitch v(z) max
.measure on v(b) rise=1 level=2.5
"""), glitch=0, on=.5e-6)

# C*dV/dt reaches 2 mA at both zero crossings. The resistor draws
# nothing there and its integral over the complete rising edge is zero.
# A finite-difference stage current previously exhausted time resolution.
loaded = """Vin in 0 pulse(-1 1 0 10n 10n 1u 2u)
B1 out 0 V={tanh(10*V(in))}
R1 out 0 1k
C1 out 0 1p
.tran to=2u maxstep=20n
"""
for method in ("auto", "bdf", "trap"):
    result = solve(loaded + """.measure peak v(out) max
.measure rising i(B1) at=5n
.measure falling i(B1) at=1015n
.measure cap i(C1) at=5n
.measure charge i(B1) integral to=10n
""", f"tran.method={method}")
    for key, value in dict(peak=math.tanh(10), rising=-.002, falling=.002, cap=.002,
                           charge=-2e-12*math.tanh(10)).items():
        assert math.isclose(result[key], value, rel_tol=2e-5), (method, key, result)

# A continuous predicate changes slope. An event probe can be one
# tick past equality, so re-evaluating the condition would smear the
# post-event current over the incoming segment of the capacitor trace.
clipped = loaded.replace("tanh(10*V(in))", "if(v(in)>0,v(in),0)")
check(solve(clipped + """.measure before i(C1) at=2n
.measure arrive i(B1) at=5n
.measure after i(C1) at=6n
.measure total i(B1) at=6n
.measure corner i(B1) at=10n
.measure flat i(B1) at=15n
"""), before=0, arrive=0, after=.0002, total=-.0004, corner=-.0012, flat=-.001)
# A triangular rail crosses 1 V in both directions. Each unit of
# one-sided slope gives 1 nF * 0.5 V/us = 0.5 mA. At the knot, both
# meters must see the arriving current. Integrated charge is C * dV.
for law, left, right in [
    ("limit(v(in),0,1)", 1, 0),
    ("clamp(v(in),1,0)", 1, 0),
    ("min(v(in),1)", 1, 0),
    ("max(v(in),1)", 0, 1),
    ("uramp(v(in)-1)", 0, 1),
    ("abs(v(in)-1)", -1, 1),
    ("table(v(in),0,0,1,1,2,.5)", 1, -.5),
    ("limit(5,v(in),2-v(in))", -1, 1),
]:
    check(solve(f"""Vin in 0 PWL(0 0 4u 2 8u 0)
B1 out 0 V={{{law}}}
C1 out 0 1n
.tran 123n 8u
.measure rise i(C1) at=2u
.measure fall i(B1) at=6u
.measure after i(C1) at=3u
.measure back i(B1) at=7u
.measure charge i(B1) integral to=4u
"""), rise=.0005*left, fall=.0005*right, after=.0005*right, back=.0005*left,
          charge=-1e-9*(left+right))

# At the first knot in a slow RC tail, several representable time
# increments can leave the solved voltage unchanged. The source delivers
# 1 nF * .995 V, and i(C2) at 5 us = 100 * exp(-5) mA.
v = solve("""Vin in 0 1
R1 in x 1k
C1 x 0 1n ic=0
B1 out 0 V={limit(100*(v(x)-.995)+.995,0,.995)}
C2 out 0 1n ic=0
.tran to=8u init=given maxstep=300n maxsteps=10000
.measure slope i(C2) at=5u
.measure charge i(B1) integral
""")
assert math.isclose(v["slope"], .1*math.exp(-5), rel_tol=1e-4), v
assert math.isclose(v["charge"], -.995e-9, rel_tol=1e-4), v

# Around the clamp at -ln(.0005) us, the next voltage increment can
# disappear when added to the common mode. Changing either plate's bias
# must preserve the signed charging current and the full charge transfer.
tails = [(0, 1, 1.5, .9995, "300n"), (2, 1, 1.5, .9995, "300n"), (-2, -1, 1.5, .9995, "300n")]
if "--sweep" in sys.argv:
    tails = itertools.product((-100, -2, -1, 0, .01, 2, 10, 50), (-1, 1), (1.5, 4, 10),
                              (.995, .999, .9995), ("300n", "1n", "100n"))
for reference, sign, gain, level, step in tails:
    v = solve(f"""Vin in 0 1
Vref ref 0 {reference}
R1 in x 1k
C1 x 0 1n ic=0
B1 out ref V={{{sign}*limit({gain}*(v(x)-{level})+{level},0,{level})}}
C2 out ref 1n ic=0
.tran to=8u init=given maxstep={step} maxsteps=10000
.measure slope i(C2) at=5u
.measure charge i(B1) integral
.measure final v(out,ref) at=8u
""")
    assert math.isclose(v["slope"], sign*gain*.001*math.exp(-5), rel_tol=1e-4), v
    assert math.isclose(v["charge"], -sign*level*1e-9, rel_tol=1e-4), v
    assert math.isclose(v["final"], sign*level, abs_tol=1e-9), v

# A phase probe helps locate the crossings but never changes the law.
v = solve("""B1 out 0 V={limit(sin(2*pi*1e6*time),.1,.9)}
C1 out 0 1n
.tran 123n 1u
.measure ramp i(C1) at=83.333333333333n
.measure flat i(B1) at=250n
.measure charge i(B1) integral to=250n
""")
check(v, flat=0)
assert math.isclose(v["ramp"], math.pi*math.sqrt(3)*1e-3, rel_tol=2e-5), v
assert math.isclose(v["charge"], -.8e-9, rel_tol=2e-5), v

for law in ("if(v(in)>0,1,-1)", "v(in)>0 ? 1 : -1"):
    msg = solve(loaded.replace("tanh(10*V(in))", law), error="E_SWITCH")
    assert "B1" in msg and "impulse" in msg and "series resistance" in msg, msg

# The input is a solved RC state, with x' = exp(-t/1us) V/us.
# Deliberately declare the driven cap first, reversed against a rail.
# The explicit clock term adds 3 V/us even at the given-state start.
clock = """Vref ref 0 3
C2 ref out 1n ic=0
Bout out ref V={2*v(x)+3*time*1e6}
Vin i 0 1
R1 i x 2k
C1 x 0 500p ic=0
.tran to=2u init=given
.measure start i(Bout) at=0
.measure cap i(C2) at=0
.measure later i(Bout) at=1u
"""
v = solve(clock)
check(v, start=-.005, cap=-.005)
assert math.isclose(v["later"], -.001*(3+2/math.e), rel_tol=1e-5), v
solve(clock.replace("1n ic=0", "1n ic=1"), error="E_IC")

# A capacitor cannot resolve the current split between two ideal drives.
solve("""V1 a 0 1
B1 a 0 V={1}
C1 a 0 1n ic=1
.tran to=1u init=given
.measure val v(a) at=1u
""", error="E_SINGULAR")

# An inactive IF arm may have an undefined local derivative.
check(solve("""Vin in 0 pwl(0 1 1n 2)
B1 out 0 V={if(v(in)>0,v(in),v(in)*ln(-1))}
C1 out 0 1p
.tran to=1n
.measure active i(B1) at=1n
"""), active=-.001)

# A constant level cannot depend on rounding the event time. Even a
# sub-picovolt jump would transfer nonzero charge instantaneously.
for condition in ("time>1u", "v(in)>.5"):
    solve(f"""Vin in 0 pwl(0 0 2u 1)
B1 out 0 V={{if({condition},1e-13,0)}}
C1 out 0 1
.tran to=2u
.measure charge i(C1) integral
""", error="E_SWITCH")


# The complete deck gives each equation a separate output. No reference
# simulator is needed for the predicted levels and analytic derivatives.
def transfer_laws(x):
    a = abs(x)
    return [
        ("sin(X)", math.sin(x), math.cos(x)),
        ("cos(X)", math.cos(x), -math.sin(x)),
        ("tan(X)", math.tan(x), 1 / math.cos(x)**2),
        ("asin(X)", math.asin(x), 1 / math.sqrt(1-x*x)),
        ("acos(X)", math.acos(x), -1 / math.sqrt(1-x*x)),
        ("atan(X)", math.atan(x), 1/(1+x*x)),
        ("atan2(X,-.7)", math.atan2(x,-.7), -.7/(.49+x*x)),
        ("atan2(-.7,X)", math.atan2(-.7,x), .7/(.49+x*x)),
        ("hypot(3,X)", math.hypot(3,x), x/math.hypot(3,x)),
        ("sinh(X)", math.sinh(x), math.cosh(x)),
        ("cosh(X)", math.cosh(x), math.sinh(x)),
        ("asinh(X)", math.asinh(x), 1/math.hypot(x,1)),
        ("acosh(X+2)", math.acosh(x+2), 1/math.sqrt((x+2)**2-1)),
        ("atanh(X)", math.atanh(x), 1/(1-x*x)),
        ("log(X+1)", math.log(x+1), 1/(1+x)),
        ("log10(X+1)", math.log10(x+1), 1/(math.log(10)*(1+x))),
        ("log1p(X)", math.log1p(x), 1/(1+x)),
        ("expm1(X)", math.expm1(x), math.exp(x)),
        ("sqr(X)", x*x, 2*x),
        ("pwrs(X,1.5)", math.copysign(a**1.5,x), 1.5*math.sqrt(a)),
        ("pow(X,3)", x**3, 3*x*x),
        ("X ** 3", x**3, 3*x*x),
        ("-X^2", -x*x, -2*x),
        ("X^-2", 1/(x*x), -2/x**3),
        ("X^2**3", x**6, 6*x**5),
        ("(1+X)^X", (1+x)**x, (1+x)**x*(math.log1p(x)+x/(1+x))),
        ("0^(X+2)", 0, 0),
        ("uramp(X)", max(x,0), int(x>0)),
        ("SGN(X)", math.copysign(1,x), 0),
        ("U(X)", int(x>0), 0),
        ("floor(X)", math.floor(x), 0),
        ("ceil(X)", math.ceil(x), 0),
    ]


for x in (-.45, .45):
    laws = transfer_laws(x)
    lines = [f"Vin in 0 {x} ac 1"]
    probes = []
    for i, (expr, level, gain) in enumerate(laws):
        law = expr.replace("X","v(in)")
        if i%3 == 0:
            lines.append(f"B{i} n{i} 0 V={{{law}}}")
        elif i%3 == 1:
            lines.append(f"E{i} n{i} 0 VALUE={{{law}}}")
        else:
            lines.extend((f"G{i} 0 n{i} VALUE={{1m*({law})}}", f"R{i} n{i} 0 1k"))
        probes.append(f".measure o{i} v(n{i})")
    for ac_slope in (False, True):
        mode = ".ac freq=1k" if ac_slope else ".op"
        rows = [p+" real" if ac_slope else p for p in probes]
        check(solve("\n".join(lines+[mode]+rows)),
              **{f"o{i}": law[2 if ac_slope else 1] for i, law in enumerate(laws)})

check(solve(probe % "sin(pi/2)+sgn(0)+u(0)+2^3^2"), x=65.5)
for expr, value in (("2**3**2", 64), ("(2^3)^2", 64), ("2^(3^2)", 512)):
    check(solve(probe % expr), x=value)
check(solve(probe % "log1p(1e-16)*1e16+expm1(1e-16)*1e16"), x=2)
check(solve(".param PI=2\n"+probe % "pi"), x=2)
check(solve(".subckt s x pi=3\nB x 0 v=PI\n.ends\nX1 x s\n.op\n.measure x v(x)"), x=3)
check(solve(probe % "IF(1,pwrs(0,0),atan(1/0))"), x=0)
for expr in ("atan2(0,0)", "atan(1/0)", "log10(-1)", "sinh(1e6)", "(-2)**1.5", "0^-2"):
    assert "nonfinite behavioral" in solve(probe % expr, error="E_DEVICE")

# A single trial can span all four output transitions of a staircase
# current DAC. Integral of floor(4t/T-.25) over [0,T] is 1.25T.
for control in ("4e6*time-.25", "v(ctrl)"):
    staircase = f"""V1 ctrl 0 pwl(0 -.25 1u 3.75)
Bq 0 cap I={{1m*floor({control})}}
C1 cap 0 1n ic=0
Ecode code 0 VALUE={{ceil(-({control}))}}
.tran to=1u init=given
.measure final v(cap) at=1u
.measure area v(code) integral
.measure edge v(code) fall=1 level=-1.5
"""
    v = solve(staircase)
    check(v, final=1.25, area=-1.25e-6, edge=.5625e-6)

# Recover the held level after a 500-code jump in the quantizer input.
check(solve("""Bq out 0 V={floor(if(time>.4u,500.1,.5))}
.tran to=1u
.measure x v(out) integral
"""), x=300e-6)

# Reaching a threshold and holding there changes the equality result
# even if there is no departure on the opposite side.
check(solve("""V1 in 0 pwl(0 2 .5u 1 1u 1)
Bsign s 0 v={sgn(v(in)-1)}
Bstep u 0 v={u(v(in)-1)}
.tran to=1u
.measure s v(s) integral
.measure u v(u) integral
"""), s=.5e-6, u=.75e-6)

# PWRS(x,1) is x even at zero, so a parallel capacitor draws the
# same current across the crossing. For ATAN2 the negative real axis
# really is a jump and a capacitor there would require an impulse.
check(solve("""Bdrive y 0 v={pwrs(2e6*time-1,1)}
C1 y 0 1n
.tran to=1u
.measure i i(Bdrive) at=.5u
.measure q i(Bdrive) integral
"""), i=-.002, q=-2e-9)
cut = """Btheta y 0 v={atan2(2e6*time-1,-1)}
.tran to=1u
.measure angle v(y) at=.5u
"""
check(solve(cut), angle=-math.pi)
solve("C y 0 1n\n"+cut, error="E_SWITCH")

# All three samples of an unrestricted step can lie outside every
# pulse. Over an integer number of turns each period contributes
# acos(threshold)/pi of its length, independent of phase or direction.
waves = [("sin", 10, 0, 0), ("sin", -11, .15, .99999999), ("cos", 2, 1.7, .9999)]
if "--sweep" in sys.argv:
    from itertools import product
    waves = product(("sin", "cos"), (-11, -1, 2, 10, 37),
                    (0, .15, 1.7), (0, .7, .9999, .99999999))
for func, turns, phase, threshold in waves:
    pulses = f"""Bcmp gate 0 v={{{func}(2*pi*({turns}e6*time+{phase}))>{threshold}}}
.tran to=1u maxsteps=10000
.measure area v(gate) integral
"""
    actual = solve(pulses)["area"] * 1e6
    duty = math.acos(threshold) / math.pi
    assert math.isclose(actual, duty, abs_tol=1e-11, rel_tol=1e-8), (pulses, actual, duty)

# A frequency sweep can reverse the apparent curvature of the
# comparator even at a flat pulse peak. Invert the phase law to
# obtain each pulse's two edge times independently of interpolation.
chirps = [(7, 2, .9999)]
if "--sweep" in sys.argv:
    chirps = product((1, 7, 13), (.5, 1.4, 2, 4), (.1, .9, .9999))
for turns, power, threshold in chirps:
    chirp = f"""Bcmp gate 0 v={{sin(2*pi*{turns}*(1e6*time)^{power})>{threshold}}}
.tran to=1u maxsteps=10000
.measure area v(gate) integral
"""
    w = math.acos(threshold)/(2*math.pi)
    duty = math.fsum(((i+.25+w)/turns)**(1/power) - ((i+.25-w)/turns)**(1/power)
                     for i in range(turns))
    actual = solve(chirp)["area"] * 1e6
    assert math.isclose(actual, duty, rel_tol=1e-8), (chirp, actual, duty)

if "--sweep" in sys.argv:
    # Continuous primitive of floor(x), including negative arguments.
    def integral(x):
        k = math.floor(x)
        return k*(k-1)/2 + k*(x-k)

    for a, b in product((-.7, 0, 1, 2.1, -127.5, 7, 812.6), (8, -20.1, 0, 371.9, 1)):
        if a == b:
            continue
        ramp = f"""Bq y 0 v={{floor({a}+({b}-{a})*1e6*time)}}
.tran to=1u
.measure area v(y) integral
"""
        check(solve(ramp), area=1e-6*(integral(b)-integral(a))/(b-a))

# At a zero initial guess the divider outputs lie outside the usable
# domains of several laws. The actual circuit sets n=2Vdd/3, z=Vdd/3.
conditioner = """Vdd vdd 0 1.5 ac 1
Rn vdd n 1k
Rz n z 1k
R0 z 0 1k
Broot root 0 V={sqrt(v(z))}
Glog 0 y VALUE={1m*log(v(root))}
Ry y 0 1k
Ephase p 0 VALUE={atan2(v(n),v(z))}
"""
check(solve(conditioner + ".op\n.measure y v(y)\n.measure p v(p)"),
      y=math.log(.5)/2, p=math.atan(2))
check(solve(conditioner + ".ac freq=1k\n.measure y v(y) real\n.measure p v(p) real"),
      y=1/3, p=0)
for rail in ("0", "-1.5"):
    solve(conditioner.replace("1.5",rail) + ".op\n.measure y v(y)", error="E_DEVICE")

# A held drive is only a seed. Loading the divider leaves n = 2*z
# and 3*z + sqrt(z) = 1.5, rather than the unloaded z = 0.5.
divider = conditioner.split("Broot")[0]
loaded = divider + "Bload n 0 I={1m*sqrt(v(z))}\n.op\n.measure z v(z)"
z = solve(loaded)["z"]
assert z > 0 and abs(3*z+math.sqrt(z)-1.5) < 1e-10, z

# The first linearization of hypot at the zero guess predicts zero.
# Check the final correction relative to the signal, even below 1 pV.
norm = divider.replace("1.5","1p")
observed = solve(norm + "B1 y 0 v={hypot(v(n),v(z))}\n.op\n.measure y v(y)")["y"]
assert math.isclose(observed, math.sqrt(5)*1e-12/3, rel_tol=1e-10), observed

# Positive feedback can put both Newton endpoints on the same side
# of the root. With y=sign*v(out), y=a*sqrt(max(y,floor)) has exactly
# one solution. The active and clamped candidates meet at a²=floor.
for sign, source in itertools.product((-1, 1), ("B1 out 0 V=", "B1 0 out I=1m*")):
    for gain, floor in ((.3,1e-6), (.3,1e-24), (3,1e-9), (.001,1e-12), (.001,1e-4)):
        deck = f"""{source}({sign*gain}*sqrt(max({sign}*v(out),{floor})))
R1 out 0 1k
.op
.measure vo v(out)
"""
        expected = sign*gain*max(gain,math.sqrt(floor))
        actual = solve(deck)["vo"]
        assert math.isclose(actual, expected, rel_tol=1e-9), (deck, actual, expected)

conditional(sys.argv[1])
coupled(solve)

# A different exponent also tests the linearization at the selected
# root. Here y=0.3^(3/2) and dy=(dy+din)/3, so dy/din=1/2.
cube = """Vin in 0 0 ac 1
B1 y 0 V={0.3*pwr(max(v(y)+v(in),1e-6),1/3)}
R1 y 0 1k
"""
check(solve(cube + ".op\n.measure q v(y)"), q=.3**1.5)
check(solve(cube + ".ac freq=1k\n.measure q v(y) real"), q=.5)

# x²−x+2 is strictly positive. The fixed-point trial must also give
# up on a discontinuous law whose jump is below the voltage floor.
for law in ("v(y)*v(y)+2", "1e-15*if(v(y)>0,-1,1)"):
    solve(f"Bbad y 0 V={{{law}}}\nR1 y 0 1k\n.op\n.measure q v(y)", error="E_CONVERGENCE")

# x³−x has three roots. Preserve the branch selected by a nodeset.
for target in (-1, 0, 1):
    check(solve(f"""B1 y 0 I={{1m*(v(y)*v(y)*v(y)-v(y))}}
.nodeset v(y)={target}
.op
.measure q v(y)
"""), q=target)

# This sign reversal has no consistent root, even though the KVL
# residual changes sign inside a Newton step.
solve("""Bbad y 0 v={if(v(y)>0,-1,1)}
R1 y 0 1k
.op
.measure level v(y)
""", error="E_CONVERGENCE")
feedback(sys.argv[1], "--sweep" in sys.argv)


# The same state equations must start at their explicit ICs and acquire
# ±90 degrees of phase in AC. The input ramp integrates to 1/2 at 10 us.
states = """Vi in 0 pwl(0 0 10u 1) ac 1
Bsum z 0 v={idt(100k*v(in),2)+v(in)}
Bdiff y 0 v={1u*ddt(v(in))}
Bround q 0 v={ddt(idt(v(in)))}
"""
check(solve(states + ".op\n.measure ic v(z)\n.measure rate v(y)"), ic=2, rate=0)
check(solve(states + """.ac freq=100k
.measure zre v(z) real
.measure zim v(z) imag
.measure yim v(y) imag
.measure qre v(q) real
"""), zre=1, zim=-1/(2*math.pi), yim=math.pi*.2, qre=1)
start = states + """.tran to=10u maxstep=100n rtol=1e-7 atol=1e-10
.measure z v(z) at=10u
.measure y v(y) at=5u
.measure q v(q) at=5u
"""
check(solve(start), z=3.5, y=.1, q=.5)
for expr in ("idt(1,v(p))", "idt(time,time)", "idt(1,0,1)", "ddt(1,0)"):
    solve(probe % expr, error="E_BEHAVIOR")

# A switching comparator changes the integrand, never the already
# accumulated state. Preserve it through the departing algebraic solve.
check(solve("""Bgate out 0 v={idt(if(time>1u,1Meg,2Meg),1)}
.tran to=2u maxstep=20n
.measure before v(out) at=.8u
.measure after v(out) at=2u
"""), before=2.6, after=4)
storage(solve)
phase_detector(solve)
derivative(solve)
for expr in ("ddt(if(time>1u,1,0))", "ddt(floor(time))", "ddt(ddt(time))"):
    solve(probe % expr, error="E_BEHAVIOR")

# Compare differentiated charge with both its analytic current and
# total displaced charge at the zero slope of a sinusoidal input.
rates = solve("""Vin in 0 sin(0 2 100k)
Bder 0 meter i={ddt(1n*(.2*v(in)+.8*tanh(v(in))))}
Rmeter meter 0 1k
.tran to=5u maxstep=10n rtol=1e-6 atol=1e-8
.measure dose i(Rmeter) integral from=0 to=2.5u
.measure neg v(meter) at=5u
""")
assert abs(rates["dose"] - 1e-9*(.4+.8*math.tanh(2))) < 1e-15, rates
assert abs(rates["neg"] + math.pi*.4) < 1e-6, rates

# A clock with a large DC offset has no representable motion on the
# first small steps. Check both signs and both extrema through a chain
# of reversed aliases against the continuous derivative.
times = [.125*i for i in range(1,81)]
clock_rate = """Bsrc 0 x v={12+cos(2*pi*100k*time)}
Eneg n 0 x 0 -1
Bbuf 0 tap v={v(n)}
Bdiff out 0 v={1u*ddt(v(0,tap))}
Rload out 0 1k
.tran to=10u maxstep=50n maxsteps=10000
""" + "".join(f".measure x{i} v(out) at={t}u\n" for i,t in enumerate(times))
for method in ("auto", "bdf", "trap", "sdirk2"):
    trace = solve(clock_rate, "tran.method="+method)
    for i,t in enumerate(times):
        target = -.2*math.pi*math.sin(.2*math.pi*t)
        assert abs(trace[f"x{i}"] - target) < 1e-5, (method,t,target,trace[f"x{i}"])

# Yocto 46. The phase is a solved integral. Near saturation the output
# can be identical in both stages even while the phase is advancing.
phase_meter = """.param gain=25
Bph p 0 V=idt(10Meg)
Bfb 0 fb V={.5*(1+tanh(gain*sin(2*pi*v(p))))}
Bmeasure out 0 V={1n*ddt(v(0,fb))}
.tran to=101n init=given maxstep=500p maxsteps=10000
.measure y1 v(out) at=1n
.measure y2 v(out) at=50n
.measure y3 v(out) at=100n
.measure area v(out) integral from=0 to=25n
"""
for method in ("sdirk2", "bdf", "trap"):
    for polarity in (1, -1):
        meter = phase_meter if polarity == 1 else phase_meter.replace("v(0,fb)", "v(fb)")
        reading = solve(meter, "tran.method="+method)
        for key, t in (("y1", 1), ("y2", 50), ("y3", 100)):
            angle = math.tau*t/100
            expected = polarity*math.pi/4*math.cos(angle)/math.cosh(25*math.sin(angle))**2
            assert abs(reading[key]-expected) < 1e-5, (method, polarity, reading)
        assert abs(reading["area"]-polarity*.5e-9) < 2e-15, reading

# A floating differential input, a clock and time itself contribute
# three rates to the first meter. Work in microseconds.
chained = """B2 out 0 V={1u*ddt(v(tap))}
Eneg tap 0 first 0 -1
B1 0 first V={1u*ddt(sqr(1+v(ref,wave))+.4*v(clk)+.1*sqr(1Meg*time))}
Vref ref 0 2.5
Vwave wave ref sin(2 1 100k 0 20k 120)
Bclk clk 0 v={cos(2*pi*100k*time)}
.tran to=4u maxstep=5n
"""
times = [.0001,.125,1.,2.5,4.]
chained += "".join(f".measure x{i} v(out) at={t}u\n" for i,t in enumerate(times))
chain = """Vin in 0 sin(0 1 100k 1u 0 90) ac 1
B1 mid 0 V={1u*ddt(v(in))}
B2 out 0 V={1u*ddt(v(mid))}
"""
w = math.tau*.1
check(solve(chain+".op\n.measure dc v(out)"), dc=0)
check(solve(chain+".ac freq=100k\n.measure gain v(out) real"), gain=-w*w)
delay = chain + """.tran to=2u maxstep=10n
.measure before v(out) at=.5u
.measure after v(out) at=2u
"""
for method in ("auto", "bdf", "trap", "sdirk2"):
    trace = solve(chained, "tran.method="+method)
    for i,t in enumerate(times):
        # Re(z) is the AC part of the damped sine. Its two time
        # derivatives follow from multiplication by the complex pole.
        pole = complex(-.02,w)
        z = cmath.exp(pole*t + 1j*math.pi/6)
        expected = 2*((pole*z).real**2 + (1+z.real)*(pole**2*z).real)
        expected += .2 - .4*w*w*math.cos(w*t)
        assert abs(trace[f"x{i}"]-expected)<1e-5, (method,t,trace[f"x{i}"],expected)
    # A delayed cosine starts with zero slope and finite curvature.
    # The first meter can stay continuous through the delay.
    check(solve(delay, "tran.method="+method), before=0, after=-w*w*math.cos(w))
    for source in ("sin(0 1 100k 1u)", "pwl(0 0 1u 1 2u 0)"):
        broken = delay.replace("sin(0 1 100k 1u 0 90)", source)
        assert "impulse" in solve(broken, "tran.method="+method, error="E_BEHAVIOR")
# At this offset both signs of the first meter's 1 V contribution
# round to the same value. The slope reversal still needs an impulse.
solve(delay.replace("sin(0 1 100k 1u 0 90)", "pwl(0 0 1u 1 2u 0)").replace(
    "mid 0 V={1u", "mid 0 V={1e16+1u"), error="E_BEHAVIOR")
# A real capacitor still holds the arriving voltage of the first meter.
solve("Cextra mid 0 1p\n" + delay.replace("1u 0 90", "0"), error="E_SINGULAR")

# A delayed cosine can step at the second meter. The third meter
# would have to differentiate that very step, even under a large offset.
third = delay.replace("B2 out 0 V={", "B3 z 0 V={1u*ddt(v(out))}\nB2 out 0 V={1e16+")
# The squared input has a fundamental, a second harmonic and a
# decaying envelope. For z = exp(p*t - i*pi/3), its value is
# 1 + 2 Re(z) + Re(z**2)/2 + |z|**2/2 in units of 100 ns.
pole = complex(-.01,w)
z = cmath.exp(10*pole-1j*math.pi/3)
meters = "".join(f"B{i} x{i} 0 V={{100n*ddt(v(x{i-1}))}}\n" for i in range(6,0,-1))
meters += """.tran to=1u
.measure third v(x3) at=1u
.measure sixth v(x6) at=1u
"""
for method in ("auto", "bdf", "trap", "sdirk2"):
    assert "impulse" in solve(third, "tran.method="+method, error="E_BEHAVIOR")
    for source in ("Vin a 0 sin(1 1 1meg 0 100k 30)",
                   "Bin a 0 V={1+exp(-100k*time)*sin(2*pi*1meg*time+pi/6)}"):
        trace = solve(source+"\nBsq x0 0 V={sqr(v(a))}\n"+meters, "tran.method="+method)
        for name,n in (("third",3),("sixth",6)):
            target = 2*(pole**n*z).real + .5*((2*pole)**n*z*z).real
            target += .5*(2*pole.real)**n * abs(z)**2
            check(trace, **{name:target})

# Neither input in a feedback loop is prescribed. In microseconds
# x'' + x = t with x(0)=x'(0)=0, and y=-x'.
loop = solve("""B1 x 0 v={1u*ddt(v(y))+1Meg*time}
B2 y 0 v={-1u*ddt(v(x))}
.tran to=1u maxstep=1n
.measure x v(x) at=1u
.measure y v(y) at=1u
""")
assert abs(loop["x"] - (1-math.sin(1))) < 1e-6, loop
assert abs(loop["y"] - (math.cos(1)-1)) < 1e-6, loop

# One side of the differentiated voltage has a prescribed slope and
# the other side participates in feedback. Eliminating u gives
# 2 us * y' + y = 1 us * cmd'. At each command knee y stays continuous
# and the control voltage changes by half the change in scaled slope.
mixed = """Vcmd cmd 0 pwl(0 0 1u 0 2u 1 3u 1)
Bder u 0 v={1u*ddt(v(cmd,y))}
R1 u y 1k
C1 y 0 1n
.tran to=3u
.measure ramp v(y) at=2u
.measure hold v(y) at=3u
.measure mid v(u) at=1.5u
"""
for body in (mixed, mixed.replace("u 0 v={1u*ddt(v(cmd,y))}", "0 u v={1u*ddt(v(y,cmd))}")):
    trace = solve(body)
    ramp = 1-math.exp(-.5)
    assert abs(trace["ramp"]-ramp) < 1e-6, trace
    assert abs(trace["hold"]-ramp*math.exp(-.5)) < 1e-6, trace
    assert abs(trace["mid"]-(1-.5*math.exp(-.25))) < 2e-6, trace
# A capacitor across the derivative drive would require an impulse.
solve("Cextra u 0 1n\n"+mixed, error="E_SINGULAR")

# Differentiating a voltage copy in closed loop must retain the tiny
# motion near the plant's turning points. Independently eliminate the
# derivative of y using C2's current from KCL.
pid = """Vcmd cmd 0 pulse(0 1 1u 100n 100n 40u 100u)
Berr err 0 v={v(cmd)-v(y)}
Bact u 0 v={limit(5*v(err)+200k*idt(v(err))+1u*ddt(v(err)),-2,2)}
R1 u n1 1k
C1 n1 0 1n
R2 n1 y 1k
C2 y 0 1n
.tran to=60u maxstep=.5u maxsteps=20000
""" + "".join(f".measure y{i} v(y) at={i}u\n" for i in range(1,61))
model = solve(pid)
control = solve(pid.replace("ddt(v(err))", "(ddt(v(cmd))-1Meg*v(n1,y))"))
for key, value in model.items():
    assert abs(value - control[key]) < 1e-5, (key,value,control[key])

# At a switch edge the winding keeps its current and the capacitor
# keeps its voltage. The copied error is initially stationary, then
# moves by less than an ulp as the diode commutates. Check the slope
# after turn-off directly against output KCL, in both orientations.
switched = """.model d1 d is=1e-14 n=1.05 rs=1 cjo=1p tt=2n
.model sw1 sw vt=.5 vh=.05 ron=.5 roff=1meg
Vbus bus 0 12
Vref ref 0 5
Vgate gate 0 pulse(1 0 250n 20n 20n 2u 3u)
Berr err 0 V=v(ref)-v(out)
Brate slew 0 V=1u*ddt(v(err))
S1 bus sw gate 0 sw1
D1 0 sw d1
L1 sw out 50u
Cout out 0 22u
Rload out 0 10
.tran to=1u maxsteps=10000
.measure vo v(out) at=.9u
.measure amp i(L1) at=.9u
.measure rate v(slew) at=.9u
"""
for copy in (switched, switched.replace("v(ref)-v(out)", "v(out,ref)").replace("1u*ddt", "-1u*ddt")):
    result = solve(copy)
    expected = (result["vo"]/10-result["amp"])/22
    assert abs(result["rate"]-expected) < 1e-10 and expected > 0, (result,expected)

# A 10 kHz sine gives a 0.2*pi V peak after differentiation and
# scaling. Both replay paths must identify the unsupported meter even
# in a circuit with no switches.
prescribed = """V1 in 0 sin(0 1 10k)
Bmeter out 0 V=1e-5*ddt(v(in))
R1 out 0 1k
.tran to=300u
.measure vo v(out) at=200u
"""
assert abs(solve(prescribed)["vo"]-.2*math.pi) < 1e-5
for analysis, args, code in (("pss", ["--period", "100u", "--warmup", "100u"], "E_PSS"),
                             ("sensitivity", [], "E_SENSITIVITY")):
    result = subprocess.run([sys.argv[1], analysis, "-", "--json", *args],
                            input=prescribed, capture_output=True, text=True, timeout=10)
    row = json.loads(result.stdout)
    assert result.returncode and row["error"]["code"] == code, row
    msg = row["error"]["message"].lower()
    assert all(term in msg for term in (analysis, "ddt", "bmeter", "direct transient")), row
    assert "switch" not in msg, row

# The same ramp through a copied feedback voltage must give the same
# transient adjoint. Check the closed-loop partial against two cold runs.
def rate_partial(body, field):
    p = subprocess.run([sys.argv[1], "sensitivity", "--json", "--wrt", field, "-"],
                       input=body, capture_output=True, text=True, check=True, timeout=10)
    return json.loads(p.stdout)["results"]["rate"]["derivatives"][field]


short = pid.split(".measure")[0].replace("60u", "40u") + ".measure rate v(y) at=35u\n"
slope = (solve(short, "R1.r=1010")["rate"] - solve(short, "R1.r=990")["rate"])/20
for copy in (short, short.replace("Berr err 0 v={v(cmd)-v(y)}", "Eerr err 0 cmd y 1")):
    derivative = rate_partial(copy, "R1.r")
    assert math.isclose(derivative, slope, rel_tol=.002), (derivative, slope)

# An editable unity gain must remain visible in reverse. A linear ramp
# yields d(in-y)/dt = 0.5 V/us * exp(-t/RC), or simply 0.5 V/us
# when probing the prescribed input directly.
alias = """Vcmd in 0 pwl(0 0 2u 1)
R1 in y 1k
C1 y 0 1n
Eerr err 0 in y 1
Bcopy ext 0 v={v(0,err)}
Bmeter out 0 v={1u*ddt(v(ext))}
.tran to=1u maxstep=1n rtol=1e-6
.measure rate v(out) at=.5u
"""
for node, target in (("y", -.5*math.exp(-.5)), ("0", -.5)):
    actual = rate_partial(alias.replace("err 0 in y", "err 0 in "+node), "Eerr.gain")
    assert math.isclose(actual, target, rel_tol=1e-5), (actual,target)

# A derivative shunt and a nonlinear capacitor share a charge balance.
# On the first plateau, KCL integrated from the initial equilibrium gives
# integral(v) = R*(injected charge - change of stored charge).
shunt = """Iexc 0 out pulse(.2m .6m .3u .1u .1u 4u 10u)
Rload out 0 1k
Cq out 0 Q={50p*(x+x^3)}
Bd out 0 I={25p*ddt(v(out))}
.tran to=9u maxstep=60n rtol=1e-5 atol=1e-9 maxsteps=10000
.measure area v(out) integral from=0 to=4u
.measure edge v(out) rise=1 level=.42
.measure low v(out) at=9u
"""
expected = .2*.35e-6 + .6*3.65e-6 - 1000*(75e-12*.4 + 50e-12*(.6**3-.2**3))
reference = solve(shunt.replace("Bd out 0 I={25p*ddt(v(out))}", "Cbranch out 0 25p"))
for current in ("25p*ddt(v(out))", "-ddt(v(0,out))*25p"):
    trace = solve(shunt.replace("25p*ddt(v(out))", current))
    assert abs(trace["area"]-expected) < 2e-11, trace
    assert abs(trace["low"]-.2) < 1e-6, trace
    assert abs(trace["edge"]-reference["edge"]) < 5e-11, (trace,reference)

# Initial voltage belongs to the surrounding circuit. For a 1 V/µs ramp
# through 1 kΩ, the response above the initial volt is t-τ*(1-exp(-t/τ))
# with t and τ in microseconds. Only the explicit C2 has an initial charge.
initial_rate = """V1 in 0 pwl(0 1 1u 2)
R1 in out 1k
Bd out 0 I={1n*ddt(v(out))}
.tran to=1u init=given maxstep=10n
.measure start v(out) at=0
.measure end v(out) at=1u
"""
parallel = initial_rate.replace("Bd out 0 I={1n*ddt(v(out))}", """.subckt rate p
Bd p 0 I={1n*ddt(v(p))}
.ends
X1 out rate
C2 out 0 1n ic=1""")
for deck, tau in ((initial_rate, 1), (parallel, 2)):
    trace = solve(deck)
    assert abs(trace["start"]-1) < 1e-11, trace
    assert abs(trace["end"]-(2-tau*(1-math.exp(-1/tau)))) < 2e-6, trace

gain = """.param k=1n
V1 out 0 pwl(0 1 1u 2)
Bd out 0 I={k*ddt(v(out))}
.tran to=1u maxstep=10n
.measure draw i(Bd) at=500n
.measure charge i(Bd) integral
.measure supply i(V1) integral
"""
check(solve(gain, "k=2n"), draw=.002, charge=2e-9, supply=-2e-9)
solve(gain, "Bd.ic=2", error="E_OVERRIDE")

# Account for explicit clock motion in the hidden integrand's chord.
# The ramp lasts 1 us. Its area is .5, then it holds high for .25 us.
check(solve("""B out 0 v={idt(limit(1Meg*(time-.5u),0,1)*1Meg)}
.tran to=1.75u maxstep=5n
.measure area v(out) at=1.75u
"""), area=.75)

# Holding the integrator at its IC is a different equation from
# setting its derivative to zero. Check both DC and the first pullback.
div = """Vi i 0 1 ac 1
R1 i n 1k
R2 n 0 1k
B1 a 0 v={idt(v(i)-v(n),2)+v(n)}
R3 a 0 1k
"""
check(solve(div + ".tf v(a) Vi"), gain=.5, rin=2000, rout=0)
device = subprocess.run([sys.argv[1], "bias", "-", "--json"], capture_output=True,
                        input=div + ".op", text=True, check=True)
terminals = json.loads(device.stdout)["devices"]["B1"]["terminals"]
assert terminals["p"]["v"] == 2.5 and "state0" not in terminals
for analysis, slope in [
        (".op\n.measure y v(a)", -.00025),
        (".tran to=2 maxstep=.02\n.measure y v(a) at=2", .00025),
        (".ac freq=1\n.measure y v(a) imag", -.00025/(2*math.pi))]:
    jac = subprocess.run([sys.argv[1], "sensitivity", "--json", "--wrt", "R1.r", "-"],
                         capture_output=True, input=div + analysis, text=True, check=True)
    actual = json.loads(jac.stdout)["results"]["y"]["derivatives"]["R1.r"]
    assert math.isclose(actual, slope, rel_tol=1e-10), (analysis, actual, slope)

# The phase integrator has a nonzero derivative at startup even though
# the prehistory was stationary. At 1 us the triangular tune voltage
# turns around. Its derivative must jump while the phase rate stays
# continuous, and the integral over two microseconds is 3 cycles.
tune = """Vin tune 0 pwl(0 0 1u 1 2u 0)
.tran to=2u maxstep=5n rtol=1e-6 atol=1e-8
"""
phase = """Bphi phase 0 V={idt(1Meg*(1+v(tune)),.125)}
Bmeter mhz 0 V={1u*ddt(v(phase))}
.measure phase v(phase) at=2u
.measure freq v(mhz) at=1.5u
.measure peak v(mhz) at=1u
"""
edges = """Bedges slope 0 V={1u*ddt(v(tune))}
.measure pos v(slope) at=.5u
.measure neg v(slope) at=1.5u
"""
# The edge meter forces a simultaneous projection at the reversal.
# Recover the phase rate from the integral even with reversed probes
# on a level-shifted copy. No physical capacitor holds this voltage.
shifted = """Vref ref 0 2
Bphi phase ref V={idt(1Meg*(1+v(tune)),.125)}
Bmeter mhz 0 V={1u*ddt(v(ref,phase))}
.measure phase v(phase,ref) at=2u
.measure freq v(mhz) at=1.5u
.measure peak v(mhz) at=1u
"""
for method in ("auto", "bdf", "trap"):
    edit = "tran.method=" + method
    check(solve(tune + edges, edit), pos=1, neg=-1)
    for body, sign in ((phase, 1), (phase + edges, 1), (edges + shifted, -1)):
        reading = solve(tune + body, edit)
        assert abs(reading["phase"] - 3.125) < 1e-5, reading
        assert abs(reading["peak"] - sign*2) < 1e-5, reading
        assert abs(reading["freq"] - sign*1.5) < 1e-5, reading
        if edges in body:
            check(reading, pos=1, neg=-1)

# Independent charge and flux recovery. KCL gives dQ/dt = 1 mA * cmd
# and KVL gives dPhi/dt = 1 V * cmd. Either derivative predicts cmd.
# The constitutive functions are asymmetric to expose reversed inputs.
for cap, meter, voltage, current in [
        ("plate 0", "cmd winding", "v(plate)", "i(Vmeter)"),
        ("0 plate", "winding cmd", "-v(plate)", "-i(Vmeter)")]:
    sign = "-" if voltage.startswith("-") else ""
    def f(x):
        return f"(.2*({x})+.8*tanh({x})+.1*({x})^2)"
    state = solve(f"""Vcmd cmd 0 pwl(0 0 .1u 1)
Gdrive 0 plate cmd 0 1m
Cstore {cap} Q={{1n*{f('x')}}}
Vmeter {meter} 0
Lstore winding 0 Flux={{1u*{f('x')}}}
Berror err 0 V={{{sign}1u*ddt({f(voltage)})+1u*ddt({f(current)})-2*v(cmd)}}
.tran to=.6u init=given maxstep=5n maxsteps=6000 rtol=1e-5 atol=1e-7
.measure peak v(err) pp
.measure last v(err) at=.6u
""")
    assert state["peak"] < 1e-8 and abs(state["last"]) < 1e-8, state
