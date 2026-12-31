"""Startup must preserve charge while the channels are still off."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

NAND = Path(__file__).with_name("nand.cir").read_text()


def run(deck, *args, error=None):
    command = [sys.argv[1], *(a for a in args if "=" not in a), "-", *(a for a in args if "=" in a)]
    p = subprocess.run(command, text=True, input=deck, capture_output=True, timeout=15)
    row = json.loads(p.stdout)
    if error:
        assert p.returncode and row["error"]["code"] == error, (command, deck, row)
    else:
        assert p.returncode == 0 and row["status"] == "ok", (command, deck, row)
    return row


def near(row, key, target, tol=1e-11):
    assert abs(row["results"][key]["value"]-target) <= tol, (key, target, row)


def stack(row):
    start = row["stats"]["stack_start"]
    assert start["assumption"] == "zero_net_charge", row
    return {n["node"]: n["volts"] for n in start["nodes"]}


# At 20 ps, a=0.2 V, b=0. Both channels still have negative overdrive.
# No DC path can charge mid. 1 fF*(mid-a) + 0.5 fF*(mid-b) = 0.
rows = [run(NAND, "--record"), run(NAND, "tran.method=bdf"), run(NAND, "--generic")]
for row in rows:
    assert stack(row) == {"mid": 0.0}, row
    near(row, "start", 0)
    near(row, "share", .2*2/3)
    near(row, "final", 0, 1e-6)
    near(row, "delay", rows[0]["results"]["delay"]["value"], 1e-13)
assert rows[0]["record"]["experiment"]["floating_stack_policy"] == "zero_net_charge"

# Exercise other device laws in the very same connected component. A
# buffer on a shared node and a reverse-biased input clamp must leave the
# midpoint's charge balance intact. Check that the buffers actually run.
for extra, value in [
    ("Ebuf z 0 a 0 2", .4),
    ("Dcl 0 a clamp\n.model clamp d(is=1f)\nEbuf z 0 a 0 1", .2),
    ("Gbuf 0 z hi 0 2m\nRz z 0 1k", 3.6),
    ("Bsum z 0 v={v(a)+v(b)+v(hi)}", 2.),
]:
    row = run(NAND+extra+"\n.measure z v(z) at=20p\n")
    assert stack(row) == {"mid": 0.0}, row
    near(row, "share", .2*2/3)
    near(row, "z", value)
    near(row, "delay", rows[0]["results"]["delay"]["value"], 1e-13)
# A control on the midpoint itself invalidates the cutoff proof, even
# for an extra behavioral input with zero slope at the trial voltage.
for extra in ("Ebuf z 0 mid 0 1", "Bsum z 0 v={v(a)+v(b)+v(mid)*v(mid)}"):
    run(NAND+extra+"\n", error="E_SINGULAR")

# No storage. While both devices are off no physical midpoint is defined.
# Compare the output with the small-capacitance limit and retain the
# original hidden node name across decomposition.
ideal = "".join(line for line in NAND.splitlines(True) if "v(mid)" not in line)
ideal = ideal.replace(" cgs=1f cgd=.5f", "")
tiny = run(ideal+"Cmid mid 0 .001f\n")
assert "stack_gauge" not in tiny["stats"]
for option in ("sdirk2", "bdf", "trap", "auto"):
    row = run(ideal, "tran.method="+option)
    assert row["stats"]["dc_floating"] == ["mid"]
    assert row["stats"]["stack_gauge"] == "unobserved_algebraic_pair"
    near(row, "delay", tiny["results"]["delay"]["value"], 5e-15)
    near(row, "final", 0, 1e-6)
for extra in ("Ebuf z 0 y 0 1\n", "Vextra s 0 1\nRextra s 0 1k\n"):
    assert run(ideal+extra)["stats"]["dc_floating"] == ["mid"]
run(ideal+".measure hidden v(hi,mid) at=0\n", error="E_SINGULAR")
with tempfile.TemporaryDirectory() as path:
    run(ideal, "--trace", str(Path(path)/"all.csv"), error="E_SINGULAR")

# A loaded pull-up leaves the upper channel just at threshold after
# Newton. A witness above 1.35 V turns both channels strictly off.
loaded = """.model n nmos level=1 vto=.45 kp=200u lambda=.04
.model p pmos level=1 vto=-.45 kp=100u lambda=.04
Vdd dd 0 1.8
Mp y 0 dd dd p w=2u l=180n
Mtop y dd x 0 n w=2u l=180n
Mbottom x 0 0 0 n w=2u l=180n
Cy y 0 5f
Rload y 0 100k
.tran to=1n maxstep=5p
.measure out v(y) at=.8n
"""
for r in (5000, 100000):
    row = run(loaded, f"Rload.r={r}")
    assert row["stats"]["dc_floating"] == ["x"]
    y = row["results"]["out"]["value"]
    u = 1.8-y
    assert y > 1.35 and abs(y/r-100e-6*(2/.18)*u*(1.35-.5*u)*(1+.04*u)) < 1e-12
run(loaded+".measure tap v(x) at=0\n", error="E_SINGULAR")


# In two equal series devices at VGS=VDS=1.8 V across the pair, the
# lower device operates in triode while the upper is saturated. Equal
# current gives I=beta*(VDD-VT)^2/4. Complement all gates for pMOS.
for kind, off, on, body, vt in [("nmos",0,1.8,0,.45), ("pmos",1.8,0,"hi",-.45)]:
    pair = f"""Vdd hi 0 1.8
Va a 0 pwl(0 {off} 10p {off} 100p {on})
Vb b 0 pwl(0 {off} 100p {off} 200p {on})
.model fet {kind} (vto={vt} kp=200u)
M1 hi a mid {body} fet w=2u l=.18u
M2 mid b 0 {body} fet w=2u l=.18u
.tran to=500p
.measure off i(Vdd) at=105p
.measure on i(Vdd) at=500p
"""
    for option in ("sdirk2", "bdf", "trap"):
        row = run(pair, "tran.method="+option)
        near(row, "off", 0, 1e-16)
        near(row, "on", -200e-6*(2/.18)*1.35**2/4, 1e-14)

# A load invalidates simple rail propagation. Check the branch current
# after removing any auxiliary constraints, using two parallel pMOS in
# triode. Also exercise finite supply resistance and nMOS body effect.
loaded = NAND + """Rload y 0 100k
.measure y0 v(y) at=0
.measure i0 i(Vdd) at=0
"""
wired = loaded.replace("Vdd hi 0 1.8", "Vdd src 0 1.8\nRwire src hi 10")
wired = wired.replace("vto=.45 ", "vto=.45 gamma=.2 ")
for deck, wire in [(loaded, 0), (wired, 10)]:
    for method in ("bdf", "sdirk2", "auto"):
        row = run(deck, "tran.method="+method)
        assert stack(row) == {"mid": 0.0}, row
        near(row, "share", .2*2/3)
        y = row["results"]["y0"]["value"]
        rail = 1.8-wire*y/1e5
        drop = rail-y
        assert 0 < drop < .01, row
        current = 2*100e-6*(2/.18)*drop*(rail-.45-.5*drop)
        assert abs(current-y/1e5) < 1e-13, row
        near(row, "i0", -current, 1e-13)
run(wired+"M5 y mid 0 0 n w=2u l=.18u\n", error="E_SINGULAR")

# A deliberate history must win. Here no DC current is needed to keep
# either channel off, even when the capacitor plates carry nonzero charge.
pre = NAND.replace(".tran", ".prebias v(mid)=.3 current_ramp=1p\n.tran init=prebias")
row = run(pre)
near(row, "share", .3 + .2*2/3)
assert "stack_start" not in row["stats"]
row = run(NAND+"Rleak hi mid 1t\n")
near(row, "start", 1.8)
assert "stack_start" not in row["stats"]

# With only the upper gate high, charge neutrality predicts 1.2 V.
# That turns M1 on. Show that the boundary depends on capacitance,
# while a stored 1.6 V is also consistent without any new capacitor.
upper = NAND.replace("pwl(0 0 10p 0 100p 1.8)", "1.8")
upper = upper.replace("pwl(0 0 100p 0 200p 1.8)", "0")
upper = upper.replace(".measure delay v(y) fall=1 level=.9\n", "")
assert "M1" in run(upper, error="E_IC")["error"]["message"]
stored = run(upper+"Cstore mid hi 1f\n")
near(stored, "start", 1.8*2/2.5)
assert abs(stack(stored)["mid"] - 1.44) < 1e-12
held = run(upper.replace(".tran", ".prebias v(mid)=1.6 current_ramp=1p\n.tran init=prebias"))
near(held, "share", 1.6)
assert "stack_start" not in held["stats"]

# Three series devices, with both floating nodes coupled. The capacitance
# equations reduce to 2x-y = 1.8 V, 2y-x = 0. An unrelated region must
# not hide the global names or the startup convention.
CORE = """Vdd hi 0 1.8
.model nf nmos (vto=.45)
M1 hi 0 x 0 nf
M2 x 0 y 0 nf
M3 y 0 0 0 nf
Cxy x y 1f
.tran to=10p
.measure a v(x) at=0
.measure b v(y) at=10p
"""
CHARGED = CORE+"Cx x hi 1f\nCy y 0 1f\n"
for extra in ("", "Vextra s 0 2\nRextra s 0 1k\n"):
    row = run(CHARGED+extra)
    assert set(stack(row)) == {"x", "y"}, row
    near(row, "a", 1.2)
    near(row, "b", .6)
run(CORE, error="E_SINGULAR")
run(CHARGED+"Vneg low 0 -5\nCx2 x low 10f\n", error="E_IC")
run(NAND, "sensitivity", "--json", error="E_SENSITIVITY")
run(NAND.replace(".tran", ".tran init=given"), error="E_IC")


def amplifier():
    # Check each KCL row separately from Mirch and ngspice. The tail
    # device can operate in triode, so a fixed 2:1 mirror ratio is unsafe.
    def n(width, drain, gate, source=0):
        assert drain >= source
        over = max(gate-source-.4, 0)
        v = min(over, drain-source)
        return .001*width*v*(over-.5*v)*(1+.02*(drain-source))

    def p(width, drain, gate):
        return .5*n(width, 1.8-drain, 1.8-gate)

    deck = Path(__file__).with_name("ota.cir").read_text()
    for current, load in [(100, 100), (5, 100), (25, 10000), (400, 10000), (400, 100000)]:
        text = deck.replace("100u", f"{current}u").replace("100k", f"{load}k")
        row = run(text)
        v = {k: result["value"] for k, result in row["results"].items()}
        vb, left, right, tail, out = (v[k] for k in ("bias", "l", "r", "t", "y"))
        one, two = n(5, left, out, tail), n(5, right, .99, tail)
        three, four, five = p(10, left, left), p(10, right, left), p(30, out, right)
        residual = (n(1, vb, vb)-current*1e-6, n(2, tail, vb)-one-two,
                    three-one, four-two, five-n(3, out, vb)-out/(load*1e3),
                    v["i"]+current*1e-6+three+four+five)
        assert max(map(abs, residual)) < 1e-12, (current, load, residual, v)
        if current == 100:
            near(row, "y", .9899796870993559, 1e-8)  # ngspice 47 with explicit W and L
            assert row["stats"]["dc_supply_steps"] > row["stats"]["dc_relaxations"] > 0


amplifier()
