"""The signed current belongs to the external drain, including in reverse."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

binary = Path(sys.argv[1]).resolve()
root = Path(__file__).resolve().parent.parent


def run(deck, *args, error=None):
    cmd = [binary, *args, "-"]
    p = subprocess.run(cmd, input=deck, text=True, capture_output=True, timeout=15)
    row = json.loads(p.stdout)
    if error:
        assert p.returncode and row["error"]["code"] == error, (cmd, row)
    else:
        assert not p.returncode and row["status"] == "ok", (cmd, row)
    return row


def current(row, name):
    point = row["results"][name]
    assert point["status"] == "ok" and point["unit"] == "A", point
    return point["value"]


# In saturation, 0.5 * 200 uA/V² * (2/1) * (1-.4)² = 72 uA.
# The voltage supply stays on the same node when the card swaps D and S.
for polarity in (1, -1):
    for reverse in (False, True):
        pins = "0 g x 0" if reverse else "x g 0 0"
        devices = f"""Vx x 0 {polarity*.8}
Vg g 0 {polarity}
M1 {pins} nch w=2u l=1u
.model nch {"n" if polarity > 0 else "p"}mos (level=1 vto={polarity*.4} kp=200u)
"""
        base = devices + ".op\n.measure supply i(Vx)\n"
        plain = run(base)
        row = run(base + ".measure draw i(m1)\n")
        assert math.isclose(current(row, "supply"), -polarity*72e-6, rel_tol=1e-12)
        assert math.isclose(current(row, "draw"), current(row, "supply")*(1 if reverse else -1))
        for key in ("unknowns", "solves", "factors"):
            assert plain["stats"][key] == row["stats"][key], key

# A tied D/G mirror has two separate drain currents. The second device
# leaves triode when the load drops. Observe both without a series sensor.
mirror = (root/"bias"/"mirror.cir").read_text()
for load, expected in (("20k", 50e-6), ("5k", 90e-6)):
    row = run(mirror.replace("20k",load), "--ask", "ref i(Mref)", "--ask", "out i(Mout)")
    assert math.isclose(current(row, "ref"), 90e-6, rel_tol=1e-10)
    assert math.isclose(current(row, "out"), expected, rel_tol=1e-10)

typed = (root/"mi_device"/"mirror.mi").read_text()
flags = ("--mi","--experiment","match")
row = run(typed, *flags, "--ask", "copied = dc.i(dut.copy.d)", "--ask", "ref = dc.i(dut.diode)")
for name in ("copied", "ref"):
    assert math.isclose(current(row, name), 10e-6, rel_tol=1e-10)
for path in ("dut.copy.p","dut.diode.s","offset.d"):
    run(typed, *flags, "--ask", f"bad = dc.i({path})", error="E_PROBE")

# The compiled channel also has distinct rows for tied gate and drain.
row = run("""V1 rail 0 1
M1 rail rail 0 0 n w=2u l=1u
.model n ekvn gamma=0
.op
.measure branch i(V1)
.measure drain i(M1)
""")
assert current(row, "drain") > 0
assert math.isclose(current(row, "drain"), -current(row, "branch"), rel_tol=1e-12)

# A tied gate and drain share a voltage, but Cgs charges the gate only.
# Hold the external drain at AC ground and drive its gate through 1 V.
ac = """Vd supply 0 .7
Vs supply d 0
Vg g 0 .5 ac 1
M1 d g 0 0 n w=1u l=1u
.model n nmos (level=1 vto=.4 kp=200u cgd=10f cgs=4f)
.ac freq=10G
.measure conduct i(M1) real
.measure displace i(M1) imag
.measure check_g i(Vs) real
.measure check_c i(Vs) imag
"""
row = run(ac)
for name, ref, expected in (("conduct", "check_g", 20e-6),
                            ("displace", "check_c", -math.tau*1e10*10e-15)):
    assert math.isclose(current(row,name), expected, rel_tol=1e-12)
    assert math.isclose(current(row,name), current(row,ref), rel_tol=1e-12)
tied = run(ac.replace("Vd supply 0 .7\nVs supply d 0\n","").replace("M1 d g","M1 g g")
           .replace("i(Vs)", "i(Vg)"))
assert abs(current(tied,"displace")) < 1e-20
assert math.isclose(current(tied,"check_c"), -math.tau*1e10*4e-15, rel_tol=1e-12)

# Below threshold, displacement alone gives -10 fF × 0.8 V / 100 ps.
# At 170 ps, the channel contributes another +2.56 µA.
tran = ac.split(".ac freq")[0].replace(".5 ac 1", "pulse(0 .8 100p 100p 100p 100p 800p)") + """
.tran to=440p maxstep=1p rtol=1e-5 atol=1e-8
.measure early i(M1) at=115p
.measure on i(M1) at=170p
.measure steady i(M1) at=265p
.measure sense i(Vs) at=170p
.measure delivered i(M1) integral from=110p to=150p
"""
for method in ("sdirk2","bdf","trap"):
    deck = tran.replace(".tran to", f".tran method={method} to")
    row = run(deck)
    for name, expected in (("early", -80e-6), ("on", -77.44e-6), ("steady", 16e-6)):
        assert math.isclose(current(row,name), expected, rel_tol=1e-5), (name,row)
    assert math.isclose(current(row,"on"), current(row,"sense"), rel_tol=1e-9)
    assert math.isclose(row["results"]["delivered"]["value"], -3.2e-15, rel_tol=1e-8)

    # A gate swing smaller than one ulp of the drain bias vanishes
    # in Q=Cgd*(Vd-Vg). Cgd*dVg is still measurable. Keep both cuts
    # off the step grid and check the ammeter against the same physics.
    assert .7-1e-17 == .7
    tiny = deck.replace("pulse(0 .8", "pulse(0 1e-17")
    tiny = tiny.replace("from=110p to=150p", "from=110.376p to=150.376p")
    row = run(tiny + ".measure ref i(Vs) integral from=110.376p to=150.376p\n")
    for k in ("on", "sense"):
        assert math.isclose(current(row,k), -1e-21, rel_tol=1e-8), (method,k,row)
    for k in ("delivered", "ref"):
        assert math.isclose(row["results"][k]["value"], -4e-32, rel_tol=1e-8), (method,k,row)

    if method != "sdirk2":
        # Repeat across a source corner, after rejected steps and over
        # cuts that lie inside the accepted grid. The ammeter is in series.
        probes = ("at=100p", "at=100.01p", "at=200p", "at=220p", "at=345p",
                  "at=420p", "integral", "avg from=111.432p to=357.251p",
                  "integral from=102.17p to=150.32p")
        pairs = "".join(f".measure {key}{i} i({device}) {metric}\n"
                        for key,device in (("a","Vs"), ("m","M1"))
                        for i,metric in enumerate(probes))
        both = run(deck+pairs)
        assert both["stats"]["rejected"] > 0 and both["stats"]["peak_order"] >= 2
        for i,metric in enumerate(probes):
            a,m = (both["results"][f"{key}{i}"] for key in "am")
            unit = "C" if "integral" in metric else "A"
            assert m["unit"] == a["unit"] == unit
            assert math.isclose(m["value"], a["value"], rel_tol=1e-8,
                                abs_tol=1e-20 if unit=="C" else 1e-14), (method,metric,a,m)

    # Save the physical terminal current even when its named observation is
    # an integral. The ramp has distinct arriving and departing limits.
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "drain.csv"
        run(deck, "--trace", str(path), "--trace-probe", "delivered")
        heading, *lines = path.read_text().splitlines()
        assert heading == "time,delivered[A]", heading
        samples = dict(tuple(map(float, line.split(","))) for line in lines)
        assert samples[0.] == samples[100e-12] == 0
        assert math.nextafter(0., math.inf) not in samples
        assert math.isclose(samples[math.nextafter(100e-12, math.inf)], -80e-6, rel_tol=1e-8)

# A moving output forces both gate feedthrough and channel currents.
# Adding drain reads to an eligible CMOS deck keeps automatic BDF dispatch.
inverter = """Vdd rail 0 1
Vin in 0 pulse(0 1 100p 100p 100p 100p 800p)
VsN out n 0
VsP out p 0
Mn n in 0 0 nch w=1u l=1u
Mp p in rail rail pch w=2u l=1u
.model nch nmos (level=1 vto=.4 kp=200u cgd=10f cgs=4f)
.model pch pmos (level=1 vto=-.4 kp=100u cgd=5f cgs=3f)
Cl out 0 20f
.tran to=600p maxstep=2p rtol=1e-4 atol=1e-7
"""
metrics = ("at=120p", "at=170p", "at=245p", "at=345p", "at=510p",
           "integral", "avg from=131.1p to=398.2p")


def observe(devices):
    return run(inverter + "".join(f".meas {d}{i} i({d}) {metric}\n"
                                  for d in devices for i, metric in enumerate(metrics)))


control = observe(("Vsn", "Vsp"))
row = observe(("Vsn", "Vsp", "Mn", "Mp"))
assert row["stats"]["method"] == "bdf"
for key in ("method", "steps", "rejected", "unknowns", "factors"):
    assert row["stats"][key] == control["stats"][key], key
for sense, drain in (("Vsn", "Mn"), ("Vsp", "Mp")):
    for i, metric in enumerate(metrics):
        m, a = (row["results"][f"{name}{i}"] for name in (drain, sense))
        assert m["status"] == a["status"] == "ok"
        # Charge cut on one side of the sensor can include other devices.
        # Allow 1 aC total or 10 pA mean quadrature error on this grid.
        bound = 1e-18 if metric=="integral" else 1e-11 if "avg" in metric else 1e-14
        assert abs(m["value"]-a["value"]) < bound, (metric, m, a)

# When a gate has no storage the conduction current can jump instantly.
# Keeping the old current on the departing side of the jump turns the
# first flat power segment into a ramp, losing 18 fJ in the first case.
for control, amps in [
    ("Bstep g 0 V={if(time>1n,1,0)}", 36e-6),
    ("""Vg cmd 0 pwl(0 0 2n 1)
S1 d g cmd 0 relay
R1 g 0 1k
.model relay SW(ron=1k roff=1e12 vt=.5)""", 1e-6),
]:
    row = run(f"""Vd d 0 1
{control}
M1 d g 0 0 n w=1u l=1u
.model n nmos(level=1 vto=.4 kp=200u)
.tran to=3n maxstep=1n
.measure arriving i(M1) at=1n
.measure on i(M1) at=1.1n
.measure work p(M1) integral
.measure charge i(M1) integral
""")
    assert current(row,"arriving") == 0
    assert math.isclose(current(row,"on"), amps, rel_tol=1e-10)
    for key, unit in [("work", "J"), ("charge", "C")]:
        r = row["results"][key]
        assert r["unit"] == unit and math.isclose(r["value"], amps*2e-9, rel_tol=1e-10), row
