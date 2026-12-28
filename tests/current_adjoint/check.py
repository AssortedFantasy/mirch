"""DC current and power derivatives need both the state and the direct device term."""
import argparse
import json
import math
from pathlib import Path
import subprocess

parser = argparse.ArgumentParser()
parser.add_argument("exe", type=Path)
parser.add_argument("--compact", action="store_true")
parser.add_argument("--osdi", type=Path)
args = parser.parse_args()


def run(deck, *flags, wrt="", primal=False, refuse=False):
    cmd = [args.exe.resolve(), *flags]
    if not primal:
        cmd += ["sensitivity", "--json"]
    if wrt:
        cmd += ["--wrt", wrt]
    p = subprocess.run([*cmd, "-"], input=deck, text=True, capture_output=True, timeout=15)
    row = json.loads(p.stdout)
    if refuse:
        assert p.returncode and row["error"]["code"] == "E_SENSITIVITY", (cmd, row)
        return
    assert not p.returncode and row["status"] == "ok", (cmd, deck, row)
    return row


def close(actual, expected, rel=1e-10, atol=1e-18):
    assert math.isclose(actual, expected, rel_tol=rel, abs_tol=atol), (actual, expected)


def slope(row, name, key, unit="A"):
    r = row["results"][name]
    assert r["unit"] == unit and r["status"] == "ok", r
    return r["derivatives"][key]


# V/R in a voltage clamp. Keeping only the voltage response gives zero.
clamp = """V1 d 0 2
R1 d 0 1k
C1 d 0 1p
C2 d 0 c0=2p vc1=-.25 vc2=.5
.op
.measure draw i(R1)
.measure load p(R1)
.measure source p(V1)
.measure fixed i(C1)
.measure nonlinear i(C2)
"""
row = run(clamp)
close(slope(row, "draw", "R1.r"), -2e-6)
close(slope(row, "load", "R1.r", "W"), -4e-6)
close(slope(row, "source", "R1.r", "W"), 4e-6)
for name in ("fixed", "nonlinear"):
    assert row["results"][name]["value"] == 0
    assert not any(row["results"][name]["derivatives"].values())
assert row["reverse_solves"] == 3 and row["reverse_factors"] == 1

# A prescribed current has no state gradient. It still has a direct
# derivative, and changing the bias moves both factors of P = -I² R.
bias = clamp.replace("V1 d 0 2", "I1 0 d 2m").replace("V1)", "I1)")
row = run(bias)
close(slope(row, "draw", "R1.r"), 0)
close(slope(row, "load", "R1.r", "W"), 4e-6)
row = run(bias + ".measure stimulus i(I1)\n", wrt="I1.dc")
close(slope(row, "stimulus", "I1.dc"), 1)
close(slope(row, "draw", "I1.dc"), 1)
close(slope(row, "source", "I1.dc", "W"), -4)

row = run(""".param scale=2k
V1 a 0 2
R1 a d {scale}
R2 d 0 {scale}
.op
.measure draw i(R1)
.measure load p(R1)
""", wrt="scale")
assert row["derivative_scope"]["method"] == "direct_adjoint"
close(slope(row, "draw", "scale"), -1/2000**2)
close(slope(row, "load", "scale", "W"), -1/2000**2)

# Output pins can coincide. The source still carries a signed current.
controlled = """V1 d 0 2
R1 d 0 1k
G1 d d d 0 1m
F1 a 0 V1 2
R2 a 0 1k
H1 b 0 V1 500
R3 b 0 2k
.op
.measure g i(G1)
.measure f i(F1)
.measure pg p(G1)
.measure pf p(F1)
.measure ph p(H1)
"""
for field, target, expected in (("G1.gain","g",2), ("V1.dc","g",.001),
                                ("F1.gain","f",-.002), ("R1.r","f",4e-6)):
    row = run(controlled, wrt=field)
    close(slope(row, target, field), expected)
    close(slope(row, "pg", field, "W"), 0)
close(slope(run(controlled, wrt="F1.gain"), "pf", "F1.gain", "W"), -.016)
close(slope(run(controlled, wrt="H1.gain"), "ph", "H1.gain", "W"), -2e-6)

# The ordinary diode slope is Is exp(v/Vt) / Vt. VSWITCH interpolates
# log R, so at midpoint a fractional Ron edit changes I by half as much.
devices = """V1 d 0 .5
D1 d 0 diode
.model diode d(is=1p)
S1 d 0 d 0 sw
.model sw vswitch(ron=1 roff=1e8 von=1 voff=0)
.op
.measure junction i(D1)
.measure contact i(S1)
"""
row = run(devices, wrt="V1.dc")
vt = 300.15*1.380649e-23/1.602176634e-19
close(slope(row, "junction", "V1.dc"), 1e-12*math.exp(.5/vt)/vt)
close(slope(row, "contact", "V1.dc"), 1e-4*(1+.5*1.5*math.log(1e8)))
close(slope(run(devices), "contact", "S1.ron"), -2.5e-5)

# Reverse the external drain, then the polarity. In saturation the
# independent prediction is 0.5 * 200u * (2/1) * (1-.4)^2 = 72 uA.
for polarity in (1, -1):
    for reverse in (1, -1):
        pins = "d g 0 0" if reverse == 1 else "0 g d 0"
        row = run(f"""Vd d 0 {polarity*.8}
Vg g 0 {polarity}
M1 {pins} n w=2u l=1u
.model n {"n" if polarity == 1 else "p"}mos (level=1 vto={polarity*.4} kp=200u)
.op
.measure id i(M1)
.measure heat p(M1)
""", "--delvto")
        close(slope(row, "id", "M1.w"), reverse*polarity*36)
        close(slope(row, "id", "M1.l"), -reverse*polarity*72)
        close(slope(row, "id", "M1.delvto"), -reverse*240e-6)
        close(slope(row, "heat", "M1.w", "W"), .8*36)

mirror = (Path(__file__).resolve().parents[1]/"mi_device"/"mirror.mi").read_text()
row = run(mirror, "--mi", "--experiment", "match", "--ask", "id = dc.i(dut.copy.d)",
          "--ask", "heat = dc.p(dut.copy)", wrt="dut.width")
# The two widths move together. Equal Vds fixes the copy current, but
# its power follows the moving gate bias.
close(slope(row, "id", "dut.width"), 0, atol=1e-12)
close(slope(row, "heat", "dut.width", "W"), 1e-5*slope(row, "gate_bias", "dut.width", "V"))

# This multi-terminal power needs separate base and contact rows.
run("""Vd d 0 1
Vg g 0 .65
Q1 d g 0 n
.model n npn (is=1e-15 bf=50 rb=40 re=2 rc=5)
.op
.measure total p(Q1)
""", wrt="Vg.dc", refuse=True)


def channel(card, size, field, nominal, *flags):
    def deck(value):
        return f"""Vd rail 0 .6
Rd rail d 1k
Vg g 0 .8
M1 d g 0 0 n {size} {field}={value:.17g}
.model n {card}
.op
.measure drain i(M1)
.measure drive i(Vd)
.measure heat p(M1)
.measure gate i(Vg)
"""
    key = "M1."+field
    row = run(deck(nominal), *flags, wrt=key)
    di = slope(row, "drain", key)
    assert abs(di*nominal) > 1e-7, row
    close(di, -slope(row, "drive", key), rel=1e-7)
    # Power balance includes the gate and the resistor. The independent
    # check perturbs the physical deck and resolves the complete circuit.
    i = row["results"]["drain"]["value"]
    dp = slope(row, "heat", key, "W")
    close(dp, (.6-2e3*i)*di - .8*slope(row, "gate", key), rel=1e-7)
    h = nominal*1e-4
    left, right = [run(deck(v), *flags, primal=True)["results"] for v in (nominal-h, nominal+h)]
    for name, predicted in (("drain",di), ("heat",dp)):
        close(predicted,(right[name]["value"]-left[name]["value"])/(2*h),rel=2e-5)


channel("ekvn gamma=0", "l=180n", "w", 2e-6)
if args.compact:
    channel("nmos (level=54 version=4.8.3 vth0=.4 u0=.05)", "l=180n", "w", 2e-6)
if args.osdi:
    channel("nmos (level=111 rdsmod=2)", "nfin=2", "l", 30e-9, "--osdi", args.osdi)
