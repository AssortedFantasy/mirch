"""Bias, small-signal slopes and finite-slope PWM timing from independent equations."""

import json
import math
import subprocess
import sys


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
