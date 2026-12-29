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

# A heavy parallel load changes the solver grid, but the voltage ramp
# still fixes the exact diode current. Check both clipped limits as well
# as the integral, a threshold contact and its subsequent valid suffix.
discharge = """Vdrive pin 0 pwl(0 .55 10u 0)
Iload pin 0 1
Dprotect pin 0 probe
.model probe d (is=1e-15)
.tran to=10u
.measure pulse i(Dprotect) integral
.measure clip i(Dprotect) integral from=1u to=6u
.measure tail i(Dprotect) at=5u
.measure high i(Dprotect) max from=1u to=6u
.measure low i(Dprotect) min from=1u to=6u
.measure trip i(Dprotect) fall=1 level=1u to=.5u
.measure ready i(Dprotect) settled upper=1u from=.1u to=.5u
.measure steady i(Dprotect) settled upper=1u from=.3u to=.5u
"""
z = .55/(kq*300.15)
trip = 10e-6*(1-math.log1p(1e9)/z)
pulse = 10e-6*1e-15*(math.expm1(z)/z-1)
for load in ("1", "0"):
    row = run(discharge, edits=["Iload.dc="+load])
    close(row, "pulse", pulse, "C")
    close(row, "clip", 10e-6*1e-15*((math.exp(.9*z)-math.exp(.4*z))/z-.5), "C")
    for key, fraction in (("tail", .5), ("high", .9), ("low", .4)):
        close(row, key, 1e-15*math.expm1(z*fraction))
    close(row, "trip", trip, "s")
    close(row, "ready", trip, "s")
    close(row, "steady", .3e-6, "s")

# The same law in a synchronized bank, now with both ramp directions.
row = run("""Vdrive pin 0 pwl(0 .55 10u 0 20u .55)
Iload pin 0 4
.model probe d (is=1e-15)
.subckt clamp p
D1 p 0 probe
.ends
.parallel 4 pin
Xbank pin clamp
.endparallel
.tran to=20u
.measure one i(Xbank[1].D1) integral
.measure all i(Xbank.D1) integral
.measure width trig i(Xbank[1].D1) fall=1 level=1u targ i(Xbank[1].D1) rise=1 level=1u
.measure ready i(Xbank[1].D1) settled lower=1u from=10u
""")
close(row, "one", 2*pulse, "C")
close(row, "all", 8*pulse, "C")
close(row, "width", 20e-6-2*trip, "s")
close(row, "ready", 20e-6-trip, "s")

# Changing to a prescribed *current* ramp curves the junction voltage.
# Interpolation can now have error. KCL predicts the delivered charge.
row = run("""Iin 0 pin pwl(0 1u 10u 1m)
D1 pin 0 d
.model d d (is=1e-15)
.tran to=10u
.measure delivered i(D1) integral
""")
close(row, "delivered", 5.005e-9, "C", rel=1e-6)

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
row = run(dcs, "--ask", "other i(Xbank[4].Xinner.D1)", "--ask", "i(Xbank[1].Xinner.R1)",
          edits=["Xbank[2].Xinner.R1.r=2k", "Xbank[3].Xinner.R1.r=2k"])
close(row, "i(Xbank[1].Xinner.R1)", .4/1e3)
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

# Driving a capacitor fixes current through a voltage constraint. Its
# mirror must see the instantaneous derivative, including after a knot.
frequency = 20e6
omega = 2*math.pi*frequency
phase = math.radians(40)
angle = phase + omega*15e-9
displacement = 10e-12*50e-6*omega*math.cos(angle)
sine = "sin(0 50u 20Meg 0 0 40)"
settings = ".tran to=30n maxstep=1n maxsteps=20000 rtol=1e-6 atol=1e-12"
for method in ("bdf", "trap", "sdirk2"):
    edits = [f"tran.method={method}"]
    row = run(f"""V1 x 0 {sine}
C1 x 0 10p
F1 out 0 V1 1
R1 out 0 10k
{settings}
.measure output v(out) at=15n
.end
""", edits=edits)
    close(row, "output", 1e4*displacement, "V", rel=3e-6)

    # Feed the H output back to the sensor. KCL gives
    # Is = C*dV/dt + (V + 10k*Is)/50k. A passive projection misses
    # the gain, and measuring only the capacitor misses the resistive path.
    row = run(f"""V1 x 0 {sine}
V2 x n 0
C1 n 0 10p
F1 out 0 V2 1
R1 out 0 10k
H1 h 0 V2 -10k
R2 h 0 1k
Rfb h n 50k
{settings}
.measure copy v(out) at=15n
.measure gain v(h) at=15n
.measure sense i(V2) at=15n
.measure stored i(C1) at=15n
""", edits=edits)
    sense = (displacement + 50e-6*math.sin(angle)/50e3)/.8
    close(row, "sense", sense, rel=3e-6)
    close(row, "stored", displacement, rel=3e-6)
    for key in ("copy", "gain"):
        close(row, key, -1e4*sense, "V", rel=3e-6)

    # A transconductance in parallel with C adds G*Vin to the current.
    # E buffers the jumping H output and must inherit the same limit.
    row = run(f"""V1 x 0 {sine}
V2 x n 0
C1 n 0 10p
E1 buf 0 h 0 2
R3 buf 0 5k
G3 n 0 n 0 20u
H1 h 0 V2 -10k
R2 h 0 1k
{settings}
.measure buffer v(buf) at=15n
.measure stored i(C1) at=15n
""", edits=edits)
    sense = displacement + 20e-6*50e-6*math.sin(angle)
    close(row, "buffer", -2e4*sense, "V", rel=5e-6)
    close(row, "stored", displacement, rel=5e-6)

    row = run(f"""V1 x 0 pwl(0 0 10n 50u 20n -50u 30n 0)
V2 n x 0
C1 n 0 10p
H1 h 0 V2 -10k
R2 h 0 1k
{settings}
.measure initial v(h) at=0
.measure launch v(h) at=1f
.measure knee v(h) at=10n
.measure after v(h) at=10.0001n
""", edits=edits)
    close(row, "initial", 0, "V")
    close(row, "launch", .5e-3, "V", rel=1e-8)
    close(row, "knee", .5e-3, "V", rel=1e-8)
    close(row, "after", -1e-3, "V", rel=1e-8)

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

# A fixed capacitor driven across a source corner has three distinct
# current limits. The rising and falling ramps have only one step each.
triangle = """Vdrive a 0 pwl(0 0 1n 1 2n 0 3n 0)
C1 a 0 1p
.tran to=3n
.measure state v(a) at=1n
"""
cap_signals = """.measure bias i(C1) at=0
.measure peak i(C1) at=1n
.measure half i(C1) at=1.5n
.measure tail i(C1) at=2.5n
.measure first i(C1) integral to=1n
.measure net i(C1) integral
.measure down i(C1) fall=1 level=0
"""
with tempfile.TemporaryDirectory() as tmp:
    a, b, selected = (Path(tmp)/n for n in ("a", "b", "cap"))
    plain = run(triangle, "--trace", a)
    row = run(triangle+cap_signals, "--trace", b)
    assert a.read_bytes() == b.read_bytes()
    for key in ("steps", "rejected", "unknowns"):
        assert plain["stats"][key] == row["stats"][key]
    assert row["stats"]["factors"] == plain["stats"]["factors"] + 1
    traced = run(triangle+cap_signals, "--trace", selected,
                 "--trace-probe", "peak", "--trace-probe", "state")
    assert traced["results"] == row["results"]
    with selected.open() as file:
        header, *records = csv.reader(file)
    assert header == ["time","peak[A]","state[V]"]
    csv_at = {float(t): float(i) for t, i, _ in records}
    for t, arrival, departure in ((0, 0, .001), (1e-9, .001, -.001), (2e-9, -.001, 0)):
        assert math.isclose(csv_at[t], arrival)
        assert math.isclose(csv_at[math.nextafter(t, math.inf)], departure)
close(row, "bias", 0)
close(row, "peak", .001)
close(row, "half", -.001)
close(row, "tail", 0)
close(row, "first", 1e-12, "C")
close(row, "net", 0, "C")
close(row, "down", 1e-9, "s")
close(run("V1 a 0 2\nC1 a 0 1p\n.op\n.measure bias i(C1)\n"), "bias", 0)

# KCL fixes the total through a parallel pair, but the two capacitances
# set the split. Check the reverse pin order and a clipped charge window.
row = run("""V1 in 0 pwl(0 0 1n 1 2n 0)
C1 in mid 3p
C2 mid 0 2p
C3 0 mid 1p
R1 mid 0 1e15
.tran to=2n
.measure cap i(C1) at=1n
.measure a i(C2) at=1n
.measure b i(C3) at=1n
.measure rev i(C3) integral from=.2n to=.8n
""")
close(row, "cap", .0015)
close(row, "a", .001)
close(row, "b", -.0005)
close(row, "rev", -3e-13, "C")

# The charging time constant is 1 ns. Given-state startup has current
# even at zero voltage. Charge agrees with the final stored state exactly
# to roundoff, including on a grid too coarse for accurate trapezoids.
rc = """V1 in 0 1
R1 in a 1k
C1 a 0 1p
.tran to=1n init=given rtol=1e-6
.measure initial i(C1) at=0
.measure last i(C1) at=1n
.measure volts v(a) at=1n
.measure half i(C1) at=.5n
.measure net i(C1) integral
.measure down i(C1) fall=1 level=500u
"""
row = run(rc)
close(row, "initial", .001)
close(row, "half", .001*math.exp(-.5), rel=2e-6)
close(row, "last", .001/math.e, rel=2e-6)
close(row, "net", 1e-12*(1-1/math.e), "C", rel=2e-6)
close(row, "down", 1e-9*math.log(2), "s", rel=2e-6)
for run_rc in (row, run(rc, edits=["tran.rtol=.01"])):
    close(run_rc, "net", 1e-12*value(run_rc, "volts", "V"), "C")

# A nonlinear KCL check from the same closed form as the diode above.
row = run(checked, "--mi", "--experiment", "charge",
          "--ask", "displacement = at(step.i(store.p), 750ps)",
          "--ask", "stored = integral(step.i(store))")
close(row, "displacement", .001-sat*math.expm1(voltage_at(750)/scale), rel=5e-6)
close(row, "stored", 1e-12*voltage_at(1200), "C", rel=5e-6)

# A class representing multiple edited copies stores their total charge.
row = run("""V1 in 0 pwl(0 0 1n 1 2n 0)
.subckt cell a
C1 a 0 1p
.ends
.parallel 7 in
Xbank in cell
.endparallel
.tran to=2n
.measure single i(Xbank[3].C1) at=1n
.measure stored i(Xbank[3].C1) integral from=.125n to=.875n
.measure sum i(Xbank.C1) at=1n
""", edits=["Xbank[3].C1.c=2p", "Xbank[4].C1.c=2p"])
close(row, "single", .002)
close(row, "stored", 1.5e-12, "C")
close(row, "sum", .005)

# A delayed line terminal requires the history left out of the static stamp.
run("""V1 a 0 1
T1 a 0 b 0 z0=50 td=1n
C1 b 0 1p
.tran to=2n
.measure missing i(C1) at=.5n
""", error="E_PROBE")

# Charge alone needs only the observable voltage on each boundary. A
# trace asking for that same signal in amperes still needs the full law.
line = """V1 a 0 pwl(0 0 1n 1)
T1 a 0 b 0 z0=50 td=1n
C1 b 0 1p
.tran to=2n
.measure stored i(C1) integral
.measure final v(b) at=2n
"""
row = run(line)
close(row, "stored", 1e-12*value(row,"final","V"), "C")
with tempfile.TemporaryDirectory() as tmp:
    run(line, "--trace", Path(tmp)/"bad.csv", "--trace-probe", "stored", error="E_PROBE")
    selected = Path(tmp)/"charge.csv"
    total = triangle + ".measure stored i(C1) integral to=1n\n"
    row = run(total)
    assert row["stats"]["solves"] == plain["stats"]["solves"]
    traced = run(total, "--trace", selected, "--trace-probe", "stored")
    assert traced["results"] == row["results"]
    with selected.open() as file:
        header, *records = csv.reader(file)
    assert header == ["time", "stored[A]"]
    assert math.isclose(max(float(i) for t, i in records), .001)

# Across a sinusoidal source, C sees the analytical derivative. Even the
# last sample must retain the nonzero current at the end of the cycle.
row = run("""V1 in 0 sin(.5 .25 1Meg)
C1 in 0 1n
.tran to=1u
.measure phase i(C1) at=.5u
.measure back i(C1) at=1u
""")
close(row, "phase", -.0005*math.pi, rel=1e-5)
close(row, "back", .0005*math.pi)

# A biased junction senses a small signal at high common mode. Its
# private Vj is a local difference. Neither remote amplifier can draw
# current from the sense pair. Their outputs are ground referenced.
omega = math.tau*20e6
angle = math.radians(40) + omega*15e-9
signal, slope = 50e-6*math.sin(angle), 50e-6*omega*math.cos(angle)
bias = .1 + signal
clamp = 1e-15*math.expm1(bias/(kq*300.15)) + 2e-12*slope/math.sqrt(1-bias)
for method in ("sdirk2", "bdf", "trap"):
    row = run(f"""Vref ref 0 400
Voffset mid ref .1
V1 x mid sin(0 50u 20Meg 0 0 40)
C1 x ref 10p
D1 x ref j
.model j d (is=1f cjo=2p vj=1 m=.5)
E1 analog 0 x mid 1000
G1 0 out x mid .1
R1 out 0 10k
.tran to=30n maxstep=1n rtol=1e-6 atol=1e-12 method={method}
.measure junction v(@D1[vj]) at=15n
.measure clamp i(D1) at=15n
.measure source i(V1) at=15n
.measure quiet i(Vref) at=15n
.measure analog v(analog) at=15n
.measure transimp v(out) at=15n
""")
    close(row, "junction", bias, "V", rel=1e-8)
    close(row, "clamp", clamp, rel=1e-5)
    close(row, "source", -clamp-10e-12*slope, rel=1e-5)
    close(row, "quiet", 0)
    for output in ("analog", "transimp"):
        close(row, output, 1000*signal, "V", rel=1e-5)

# A 1 ms linear turn-on drives a 1 s time constant. Integrate its
# slope against exp(-t/tau) to predict the remaining displacement current.
# The 100 aA excitation sits between two opposing 1 A stamps.
sensor = (here.parent/"differential"/"sensor.cir").read_text()
row = run(sensor, "--ask", "sense i(C1) at=.5")
close(row, "sense", 1e-16*math.exp(-.5)*math.expm1(.001)/.001, rel=2e-6)

# A variable capacitance changes the other branch's current too. In
# parallel KCL partitions the known drive by differential capacitance.
# In series the tiny leak accounts for the entire current imbalance.
for quadratic in (0, .5, 4):
    linear = .1 if quadratic else 0
    for sign in (1, -1):
        parallel = run(f"""V1 in 0 1
R1 in x 1k
C1 x 0 1p
C2 {'x 0' if sign > 0 else '0 x'} c0=1p vc1={linear} vc2={quadratic}
.tran to=5n init=given rtol=1e-6 atol=1e-9
.measure first i(C1) at=0
.measure fixed i(C1) at=1n
.measure variable i(C2) at=1n
.measure voltage v(x) at=1n
.measure final v(x) at=5n
.measure q i(C2) integral
""")
        v = value(parallel, "voltage", "V")
        ratio = 1 + sign * linear * v + quadratic*v*v
        fixed = (1-v) / (1000 * (1+ratio))
        close(parallel, "first", .5e-3)
        close(parallel, "fixed", fixed, rel=2e-5)
        close(parallel, "variable", sign*fixed*ratio, rel=2e-5)
        end = sign * value(parallel, "final", "V")
        close(parallel, "q", 1e-12 * (end + .5*linear*end**2 + quadratic*end**3/3), "C")

        series = run(f"""V1 in 0 pwl(0 0 1n 1 2n 1)
C1 x 0 1p
C2 {'in x' if sign > 0 else 'x in'} c0=1p vc2={quadratic}
R1 x 0 1T
.tran to=2n rtol=1e-6 atol=1e-9
.measure fixed i(C1) at=.5n
.measure voltage v(x) at=.5n
.measure supply i(V1) at=.5n
""")
        close(series, "fixed", -value(series, "supply") - value(series, "voltage", "V") / 1e12,
              rel=2e-5)

# The RC low-pass has transfer H. The resistor points back towards the
# source. G drives a different node from the one it senses.
ac = """V1 a 0 0 ac 1
R1 out a 1k
C1 out 0 1u
G1 0 b out 0 -2m
R2 b 0 1k
.ac freq=1k
.measure r i(R1) real
.measure c i(C1) imag
.measure g i(G1) phase
.measure gain i(G1) mag
"""
row = run(ac)
omega = math.tau*1e3
h = 1/(1 + 1j*omega*1e-6*1e3)
current = (1-h)/1e3
close(row, "r", -current.real)
close(row, "c", current.imag)
close(row, "g", math.degrees(math.atan2(-h.imag, -h.real)), "deg")
close(row, "gain", .002*abs(h))
run(ac, "sensitivity", "--json", error="E_SENSITIVITY")
noise = run(ac, "noise", "--input", "V1", "--observe", "gain")
point, = noise["results"]["gain"]["points"]
assert math.isclose(point["output_psd"], 4*1.380649e-23*300.15*1000*abs(.002*h)**2)
typed = (here.parents[1]/"examples"/"filter.mi").read_text()
row = run(typed, "--mi", "--experiment", "bandwidth",
          "--ask", "lead = phase(tone.i(dut.store.p))")
close(row, "lead", 45, "deg")

# Norton equivalent with neither node grounded. Only the difference
# has a reference. Both branch currents should still be measurable.
row = run("""I1 y x 0 ac 1m
R1 x y 1k
C1 x y 1u
.ac freq=1k
.measure c i(C1) real
.measure r i(R1) imag
""")
assert row["stats"]["method"] == "ac-floating", row
close(row, "c", current.real)
close(row, "r", -current.imag)

# Both node phasors round to 1 V. The low parts carry the contact drop.
row = run("""V1 a 0 0 ac 1
R1 a b 1e-20
R2 b 0 1
.ac freq=1k
.measure contact i(R1) real
""")
close(row, "contact", 1)

# Reuse the differential capacitance for a frequency edit, then
# recompute it when DC bias changes. Each edit starts at the base.
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)/"bias.cir"
    path.write_text("""V1 a 0 2 ac 1
C1 a 0 c0=1p vc1=-.25 vc2=.5
.ac freq=1k
.measure c i(C1) imag
""")
    commands = f'base "{path}"\nfreq - ac.freq=2k\nbias - V1.dc=1\n'
    stream = subprocess.check_output([exe, "--stream", "--reuse"], text=True, input=commands)
    base, freq, bias = map(json.loads, stream.splitlines())
    assert freq["stats"]["elaboration"] == "frequency", freq
    close(base, "c", omega*2.5e-12)
    close(freq, "c", 2*omega*2.5e-12)
    close(bias, "c", omega*1.25e-12)

# A synchronized class sums currents unless its name selects one copy.
row = run("""V1 in 0 0 ac 1
.subckt pair a
C1 a 0 1p
R1 a 0 1k
.ends
.parallel 5 in
Xbank in pair
.endparallel
.ac freq=1k
.measure single i(Xbank[3].C1) imag
.measure group i(Xbank.C1) imag
.measure load i(Xbank[1].R1) real
""", edits=["Xbank[3].C1.c=2p", "Xbank[4].C1.c=2p"])
close(row, "single", omega*2e-12)
close(row, "group", omega*3e-12)
close(row, "load", .001)
