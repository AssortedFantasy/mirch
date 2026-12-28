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
        return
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
