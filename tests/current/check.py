"""Signed terminal currents, solver dispatch and an unpowered rail."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


exe = Path(sys.argv[1]).resolve()
here = Path(__file__).resolve().parent


def run(deck, *args, error=None, edits=()):
    command = [exe, *args, "-", *edits]
    proc = subprocess.run(command, input=deck, text=True, capture_output=True, timeout=20)
    row = json.loads(proc.stdout)
    if error:
        assert proc.returncode and row["error"]["code"] == error, (command, deck, row)
    elif "--inspect" in args:
        assert proc.returncode == 0 and "devices" in row, (command, deck, row)
    else:
        assert proc.returncode == 0 and row["status"] == "ok", (command, deck, row)
    return row


def value(row, key, unit="A"):
    r = row["results"][key]
    assert r["unit"] == unit and r["status"] == "ok", (key, r)
    return r["value"]


def close(row, key, expected, unit="A", *, rel=1e-12, absolute=0.):
    actual = value(row, key, unit)
    assert math.isclose(actual, expected, rel_tol=rel, abs_tol=absolute), (key, actual, expected)


# The 8 fV drop vanishes if the two endpoints are projected separately.
# This stresses the refined DC return in tests/dc/check.py.
refined = """V1 a 0 1024
R1 a b 2
I1 b 0 4f
G1 0 c a b 1
R2 c 0 1
.op
.measure contact i(r1)
.measure control i(G1)
.measure load i(I1)
"""
row = run(refined)
assert row["stats"]["method"] == "op-refined", row
close(row, "contact", 4e-15, absolute=2**-55)
close(row, "control", 8e-15, absolute=2**-55)
close(row, "load", 4e-15)

# A current-source output tied to itself still carries its declared current.
# Passive terminals at the same potential have zero conduction.
model = ".model j d (is=1p n=1.2 tnom=25 eg=1.09 xti=2.8)"
kq = 1.380649e-23 / 1.602176634e-19
for voltage, temp in ((.37, 85), (-.37, -40), (1e-15, 25)):
    row = run(f"""V1 a 0 {voltage}
R1 a a 2k
I1 a a -2m
G1 a a 0 a 2m
D1 a a j
D2 a 0 j
{model}
.temp {temp}
.op
.measure r i(R1)
.measure prescribed i(I1)
.measure g i(G1)
.measure tied i(D1)
.measure diode i(D2)
""")
    t = 273.15 + temp
    saturation = 1e-12*(t/298.15)**(2.8/1.2)*math.exp(1.09/(1.2*kq)*(1/298.15-1/t))
    close(row, "r", 0)
    close(row, "prescribed", -.002)
    close(row, "g", -.002*voltage)
    close(row, "tied", 0)
    close(row, "diode", saturation*math.expm1(voltage/(1.2*kq*t)))

# The input itself can name synchronized groups. The retained element
# carries all replicas' current, just as in the bias report.
row = run("""V1 rail 0 .4
.parallel 7 rail
R1 rail 0 1k
D1 rail 0 j
.endparallel
.model j d (is=1p)
.op
.measure r i(R1)
.measure d i(D1)
""")
close(row, "r", 7*.4e-3)
close(row, "d", 7e-12*math.expm1(.4/(kq*300.15)))

# An indexed question must survive edits on either side of its index.
# The symmetric block still has one retained element per distinct edit.
bank = """V1 rail 0 pwl(0 0 1n 1 2n 0)
.subckt leg pin
R1 pin 0 1k
.ends
.parallel 5 rail
Xbank rail leg
.endparallel
.tran to=2n
.measure one i(Xbank[3].R1) at=1n
.measure charge i(xBANK[3].r1) integral
.measure width trig i(Xbank[3].R1) rise=1 level=250u targ i(Xbank[3].R1) fall=1 level=250u
.measure rail i(V1) at=1n
"""
group = ".measure remainder i(Xbank.R1) at=1n\n"
for changed in ((), (3,), (3, 4), (3, 2), (2, 4), (0, 1, 2, 3, 4)):
    edits = [f"Xbank[{i}].R1.r=2k" for i in changed]
    n = 5-len(changed)
    body = bank + (group if n else "")
    with tempfile.TemporaryDirectory() as tmp:
        trace = Path(tmp)/"copy.csv"
        row = run(body, "--trace", trace, "--trace-probe", "one", edits=edits)
        with trace.open() as file:
            header, *samples = csv.reader(file)
        assert header == ["time", "one[A]"]
        assert max(float(r[1]) for r in samples) == value(row, "one")
    peak = .5e-3 if 3 in changed else .001
    close(row, "one", peak)
    close(row, "charge", peak*1e-9, "C")
    close(row, "width", 2e-9*(1-.00025/peak), "s")
    close(row, "rail", -.001*n-.0005*len(changed))
    if n:
        close(row, "remainder", .001*n)
    assert row["results"] == run(body, edits=edits)["results"]
    devices = run(body, "--inspect", edits=edits)["devices"]
    assert len(devices) == 1+bool(changed)+bool(n), devices
run(bank.replace("Xbank[3]", "Xbank[5]"), error="E_PARALLEL")
# Both legs of a paired question must collect aliases even with no
# standalone probes. The edited leg reaches 250 µA at 0.5 ns and
# the untouched leg returns to 250 µA at 1.75 ns.
row = run(bank.partition(".measure one")[0], "--ask",
          "span trig i(Xbank[3].R1) rise=1 level=250u targ i(Xbank[4].R1) fall=1 level=250u",
          edits=["Xbank[2].R1.r=2k", "Xbank[3].R1.r=2k"])
close(row, "span", 1.25e-9, "s")

# A nested diode shares its model and the same node potential across
# copies. Its per-copy current must still use the indexed class size.
dcs = """V1 rail 0 .4
.model j d (is=1p)
.subckt pair pin
R1 pin 0 1k
D1 pin 0 j
.ends
.subckt leg pin
Xinner pin pair
.ends
.parallel 5 rail
Xbank rail leg
.endparallel
.op
.measure first i(Xbank[2].Xinner.D1)
.measure last i(Xbank[3].Xinner.D1)
"""
row = run(dcs, "--ask", "other i(Xbank[4].Xinner.D1)",
          edits=["Xbank[2].Xinner.R1.r=2k", "Xbank[3].Xinner.R1.r=2k"])
for name in ("first", "last", "other"):
    close(row, name, 1e-12*math.expm1(.4/(kq*300.15)))

# Signed ampere and coulomb answers from an exact triangle. The load
# resistor is wired in reverse, the controlled source has negative gain.
ramp = """I1 0 a pwl(0 0 1u 2m 2u 0)
R1 0 a 1k
G1 0 b a 0 -2m
R2 b 0 1k
.tran to=2u
.measure peak i(I1) max
.measure reverse i(R1) min
.measure area i(R1) integral from=.25u to=1.75u
.measure sample i(I1) at=1.25u
.measure trip i(G1) fall=1 level=-2m
.measure stop i(I1) settled upper=.5m
.measure cap i(G1) max from=1.1u to=1.75u
"""
for flags in ((), ("--generic",), ("--fold",), ("--extract",), ("--logic",), ("--feed",)):
    row = run(ramp, *flags)
    close(row, "peak", .002)
    close(row, "reverse", -.002)
    close(row, "area", -1.875e-9, "C")
    close(row, "sample", .0015)
    close(row, "trip", .5e-6, "s")
    close(row, "stop", 1.75e-6, "s")
    close(row, "cap", -.001)
    times = row["stats"]["extremum_at"]
    assert times == {"peak": 1e-6, "reverse": 1e-6, "cap": 1.75e-6}, row
run(ramp, "--stage-charge", error="E_MEASURE")
run(ramp, "sensitivity", "--json", error="E_SENSITIVITY")
run("V1 a 0 1 ac 1\nR1 a 0 1k\n.ac freq=1k\n.measure bad i(R1) mag\n", error="E_PROBE")
run("V1 a 0 1\nR1 a 0 1k rth=5\n.op\n.measure bad i(R1)\n", error="E_PROBE")

# The F output reads a signed branch unknown, including in refined DC.
# Reversing only the sensor flips the mirrored flow.
mirror = """F1 0 out Vsense -2
Rload out 0 1k
Vsense a 0 0
I1 0 a pwl(0 1m 1u 2m)
"""
for sign in (1, -1):
    deck = mirror if sign == 1 else mirror.replace("Vsense a 0", "Vsense 0 a")
    row = run(deck + ".tran to=1u\n.measure half i(F1) at=.5u\n.measure net i(F1) integral\n")
    close(row, "half", -sign*.003)
    close(row, "net", -sign*3e-9, "C")
    row = run(deck + ".tran to=1u\n.measure q i(Vsense) integral\n.measure half i(F1) at=.5u\n",
              "--stage-charge")
    close(row, "half", -sign*.003)
    close(row, "q", sign*1.5e-9, "C")
row = run(refined + "Fcopy 0 c V1 1e15\n.measure copy i(Fcopy)\n")
close(row, "copy", -4)

# The line solver rewrites T devices for the delayed network. Probes
# must still identify the original physical load after that rewrite.
row = run("""V1 in 0 pwl(0 0 .1n 1)
Rs in a 50
T1 a 0 b 0 z0=50 td=1n
Rl b 0 50
.tran to=2n
.measure wait i(Rl) at=.5n
.measure flow i(Rl) at=1.5n
""")
close(row, "wait", 0, absolute=1e-16)
close(row, "flow", .01)

# Zero initial charge through a 1 mA source feeding a parallel diode
# and 1 pF. Reuse the closed form derived in tests/diode/README.md.
checked = (here.parent/"diode"/"clamp.mi").read_text()
row = run(checked, "--mi", "--experiment", "charge",
          "--ask", "draw = at(step.i(clamp.p), 750ps)",
          "--ask", "injected = integral(step.i(drive))",
          "--ask", "used = integral(step.i(clamp))")
t = 300.15
scale = 1.2*kq*t
sat = 1e-14*(t/298.15)**(2.8/1.2)*math.exp(1.09/(1.2*kq)*(1/298.15-1/t))
total = 1e-3 + sat


def voltage_at(ps):
    return scale*math.log(total/(sat + 1e-3*math.exp(-total*ps/scale)))


close(row, "draw", sat*math.expm1(voltage_at(750)/scale), rel=5e-6)
close(row, "injected", 1.2e-12, "C")
close(row, "used", 1.2e-12 - 1e-12*voltage_at(1200), "C", rel=5e-6)
run(checked, "--mi", "--experiment", "response", "--ask", "bad = mag(tone.i(clamp))",
    error="E_PROBE")

# Changing a parameter and replacing a question must each see the live device.
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)/"load.cir"
    path.write_text("V1 rail 0 1\nR1 rail 0 1k\nI1 rail 0 1m\n.op\n")
    commands = f'''base "{path}" --ask "a i(V1)"
next - R1.r=4k --ask "a i(R1)"
undo - --ask "a i(R1)"
more - I1.dc=2m --ask "a i(I1)"
'''
    stream = subprocess.check_output([exe, "--stream", "--reuse"], text=True, input=commands)
    for row, current in zip(map(json.loads, stream.splitlines()), [-.002,.00025,.001,.002], strict=True):
        close(row, "a", current)

# Two 10 us pulses, 100 us apart, act on the same rail capacitor.
# Inserting an ideal ammeter changes the electrical unknowns and the grid.
# A direct current question alone must leave every state bit-for-bit intact.
pad = (here/"pad.cir").read_text()
with tempfile.TemporaryDirectory() as tmp:
    a, b = Path(tmp)/"a.csv", Path(tmp)/"b.csv"
    plain = run(pad.partition(".measure peak")[0], "--trace", a)
    direct = run(pad, "--trace", b)
    assert a.read_bytes() == b.read_bytes()
    for key in ("steps", "rejected", "factors", "newton", "solves", "unknowns"):
        assert plain["stats"][key] == direct["stats"][key], key
    assert run(pad)["results"] == direct["results"]

assert value(direct,"peak") < .003 < -value(direct,"source")
close(direct,"feed",-value(direct,"source"))
assert value(direct,"first","V") < .3 < value(direct,"second","V")
assert .24 < value(direct,"held","V") < .25
peak = direct["stats"]["extremum_at"]["peak"]
(left, right), = direct["stats"]["sampling"]["peak"]
assert left <= peak <= right and 1e-6 < peak < 1.1e-6
fine = ("tran.maxstep=5n", "tran.rtol=1e-7", "tran.atol=1e-10")
for load, sign in (("20k", 1), ("5k", -1)):
    args = (*fine, "Rbleed.r="+load)
    row = run(pad, edits=args)
    pins = "pad tap" if sign == 1 else "tap pad"
    measured = pad.replace("Dclamp pad rail", f"Vmeter {pins} 0\nDclamp tap rail")
    measured = measured.replace("i(Dclamp) max", "i(Vmeter) " + ("max" if sign == 1 else "min"))
    measured = measured.replace("i(Dclamp) integral", "i(Vmeter) integral")
    meter = run(measured, edits=args)
    close(row, "peak", sign*value(meter, "peak"), rel=1e-6)
    close(row, "injection", sign*value(meter, "injection", "C"), "C", absolute=1e-15, rel=0)
    stored = 100e-9*value(row,"final","V")
    close(row, "injection", stored + value(row, "loss", "C"), "C", absolute=1e-15, rel=0)
