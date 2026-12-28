"""Startup must preserve charge while the channels are still off."""
import json
from pathlib import Path
import subprocess
import sys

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
