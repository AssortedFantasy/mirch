"""RF bindings against closed forms, including signed and dimensional edits."""
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def run(deck, *args, error=None):
    cmd = [sys.argv[1], "--mi", "-", *args]
    p = subprocess.run(cmd, input=deck, text=True, capture_output=True)
    assert p.stdout, (cmd, deck, p.stderr)
    data = json.loads(p.stdout)
    if error:
        assert p.returncode and data["error"]["code"] == error, (cmd, deck, data)
        return data["error"]["message"]
    assert not p.returncode and data["status"] == "ok", (cmd, deck, data)
    return {name: result["value"] for name, result in data["results"].items()}


def close(got, want, tol=1e-11):
    assert math.isclose(got, want, rel_tol=tol, abs_tol=1e-14), (got, want)


# Solve for the secondary voltage with the primary voltage prescribed.
# Eliminate i1 to leave ideal turns ratio k sqrt(L2/L1) and leakage L2(1-k²).
pair = """component Pair(a, b) {
    core = K(coil[0], load, 0.5)
    coil[1] = L(a, 0, 1nH)
    load = L(b, 0, 4nH)
}
net a, b
drive = V(a, 0, 0V, ac=1V)
dut = Pair(a=a, b=b)
load = R(b, 0, 50Ohm)
rf = ac(freq=2.4GHz)
vr = real(rf.v(b))
vi = imag(rf.v(b))
"""
for k in (-0.5, 0.5):
    value = run(pair, "dut.core.k=" + str(k))
    want = 2*k / (1 + 2j*math.pi*2.4e9*4e-9*(1-k*k)/50)
    close(value["vr"], want.real)
    close(value["vi"], want.imag)

run(pair, "dut.core.k=2", error="E_COUPLING")
run(pair, "dut.core.k=1H", error="E_UNIT")
run(pair.replace("K(coil[0]", "K(coil[1]"), error="E_COUPLING")
run(pair.replace("K(coil[0]", "K(dut.coil[0]"), error="E_COUPLING")
run(pair.replace("K(coil[0]", "K(load"), error="E_COUPLING")
run(pair, "drive.value=1V", error="E_CONFLICT")

line = """net a, b
src = V(a, 0, 0V, ac=1V)
link = T(a, 0, b, 0, z0=50Ohm, td=100ps)
load = R(b, 0, 50Ohm)
"""
test = line + "rf = ac(freq=2.4GHz)\nampl = mag(rf.v(link.p2))\nlag = phase(rf.v(b))"
close(run(test)["ampl"], 1)
close(run(test)["lag"], -86.4)
close(run(test, "link.td=50ps")["lag"], -43.2)
run(test, "link.z0=1V", error="E_UNIT")
run(test, "link.td=0s", error="E_RANGE")
run(line + "tr = tran(stop=1ns, start=discharged)", error="E_ANALYSIS")

sin = """net a
drive = I(0, a, sin(1mA, 100uA, 1GHz))
load = R(a, 0, 50Ohm)
tr = tran(stop=250ps, start=dc, maxstep=2ps)
end = at(tr.v(a), 250ps)
"""
close(run(sin)["end"], 0.055)
close(run(sin, "drive.sin.freq=2GHz")["end"], 0.050)
run(sin, "drive.sin.amplitude=1V", error="E_UNIT")
run(sin, "drive.sin.freq=-1GHz", error="E_RANGE")

damped = sin.replace("1GHz)", "1GHz, 125ps, 1[1/ns], -90)")
close(run(damped)["end"], .05 - .005*math.exp(-.125)/math.sqrt(2))
close(run(damped, "drive.sin.phase=90")["end"], .05 + .005*math.exp(-.125)/math.sqrt(2))
close(run(sin.replace("1GHz)", "1GHz, phase=90)"))["end"], .05)
run(damped, "drive.sin.damping=1s", error="E_UNIT")
run(damped, "drive.sin.delay=-1ps", error="E_RANGE")
run(damped, "drive.sin.phase=1V", error="E_UNIT")

# The HB phasor is a peak cosine. A matched line adds the flight phase,
# and the sign of either harmonic index matters for the product drive.
tone = line.replace("0V, ac=1V", "tone(0.2V, 40mV, 2.4GHz, 30)") + """
steady = hb(freq=2.4GHz, harmonics=5)
mean = real(steady.v(b), k=0)
first = mag(steady.v(b), k=1)
lag = phase(steady.v(b), k=1)
"""
value = run(tone, "--ask", "lead=phase(steady.v(b), k=-1)")
close(value["mean"], 0.2)
close(value["first"], 0.04)
close(value["lag"], 30 - 86.4)
close(value["lead"], 86.4 - 30)
value = run(tone.replace("phase(steady.v(b), k=1)", "phase(steady.v(b), k=2)"),
            "hb.freq=1.2GHz", "steady.harmonics=2", "--ask", "i=mag(steady.i(src), k=2)")
close(value["first"], 0)
close(value["i"], 0.04/50)

product = """net a
drive = V(a, 0, mix(2V, 101MHz, 30, 100MHz, -60, 0))
load = R(a, 0, 50Ohm)
hb1 = hb(freq=100MHz, harmonics=3, freq2=101MHz, harmonics2=2, samples=16)
sum = phase(hb1.v(a), k=1, l=1)
diff = imag(hb1.v(a), k=-1, l=1)
"""
value = run(product)
close(value["sum"], -30)
close(value["diff"], 1)
for edit in ["hb.samples=6", "hb.harmonics=2048", "drive.mix.gain=-1", "hb.freq2=100MHz",
             "drive.mix.freq=100.1MHz", "hb.rtol=0"]:
    run(product, edit, error="E_RANGE")
run(product, "drive.mix.phase2=1s", error="E_UNIT")
run(tone, "src.tone.freq=2.41GHz", error="E_RANGE")
run(tone, "hb.freq2=1GHz", error="E_ARGUMENT")
run(tone, "hb.freq=2V", error="E_UNIT")
for index in ("k=6", "l=1", "k=1.5"):
    run(tone, "--ask", f"bad=real(steady.v(b), {index})", error="E_RANGE")
run(tone.replace("30)", "30), ac=0V"), error="E_ANALYSIS")
run(tone.replace("hb(freq=2.4GHz, harmonics=5)", "op()"), error="E_ANALYSIS")
run(sin.replace("tran(stop=250ps, start=dc, maxstep=2ps)", "hb(freq=1GHz, harmonics=1)"),
    error="E_ANALYSIS")
assert "mirch ports" in run(line + "s = ports(a, b)", error="E_ANALYSIS")
assert "mirch noise" in run(line + "n = noise(input=src, freq=1GHz)", error="E_ANALYSIS")

# With collector and emitter shorted, the two base junction currents add.
# At TNOM the signed base current is area * Is * expm1(Vbe/Vt) * (1/BF + 1/BR).
diode_pair = """net base
force = V(base, 0, 600mV)
q = BJT(c=0, b=base, e=0, s=0, model=rf, area=2)
rf = NPN(is=1fA, bf=150, br=5, tnom=300.15K)
dc = op()
current = dc.i(force.p)
"""
vt = 300.15 * (1.38064852e-23 / 1.6021766208e-19)
for polarity in (1, -1):
    deck = diode_pair if polarity > 0 else diode_pair.replace("NPN", "PNP").replace("600mV", "-600mV")
    for area in (0.5, 2):
        current = run(deck, f"q.area={area}")["current"]
        close(current, -polarity * area * 1e-15 * math.expm1(0.6/vt) * (1/150 + 1/5))
for bad in ["rf.is=1V", "rf.bf=1A", "q.area=1[um^2]", "rf.tnom=27"]:
    run(diode_pair, bad, error="E_UNIT")
run(diode_pair, "rf.bf=0", error="E_RANGE")
run(diode_pair, "q.area=-1", error="E_RANGE")
run(diode_pair.replace("br=5", "subs=0"), error="E_RANGE")
run(diode_pair.replace("br=5", "tf=1F"), error="E_UNIT")
run(diode_pair.replace("br=5", "typo=1"), error="E_FIELD")
run(diode_pair.replace("rf = NPN(is=1fA, bf=150, br=5, tnom=300.15K)",
                       "rf = NMOS(vto=1V, kp=1[mA/V^2])"), error="E_MODEL")

# A four-terminal card with extrinsic resistances exercises the node/branch
# boundary. Compare private, shared and imported cards against native Q
# with the same area and a driven substrate, away from nominal temperature.
native = """Vcc rail 0 2
Vb b 0 0.7 ac 1
Vs sub 0 -1
R1 rail out 1k
Q1 out b 0 sub gain area=2
.model gain npn (is=2e-16 bf=145 rb=31 re=1 rc=4 cjs=2p tf=10p xtb=1.2)
.temp 65
.ac freq=300Meg
.measure gain_re v(out) real
.measure gain_im v(out) imag
.measure base_im i(Vb) imag
.measure sub_im i(Vs) imag
.end
"""
device = """net rail, b, sub, out
Vcc = V(rail, 0, 2V)
Vb = V(b, 0, 700mV, ac=1V)
Vs = V(sub, 0, -1V)
R1 = R(rail, out, 1kOhm)
Q1 = BJT(c=out, b=b, e=0, s=sub, area=2, model=gain)
small = ac(freq=300MHz, temperature=338.15K)
gain_re = real(small.v(Q1.c))
gain_im = imag(small.v(out))
base_im = imag(small.i(Vb))
sub_im = imag(small.i(Vs))
"""
fields = "is=200aA, bf=145, rb=31Ohm, re=1Ohm, rc=4Ohm, cjs=2pF, tf=10ps, xtb=1.2"
for suffix, typed in [
    ("", ""),
    (" rbm=3 irb=1u tbf1=0 tre1=.002 trm2=1e-6",
     ", rbm=3Ohm, irb=1uA, tbf1=0[1/K], tre1=.002[1/K], trm2=1e-6[1/K^2]"),
]:
    raw = native.replace("xtb=1.2)", "xtb=1.2"+suffix+")")
    checked = fields+typed
    reference = json.loads(subprocess.check_output([sys.argv[1], "-"], input=raw, text=True))["results"]
    with TemporaryDirectory() as tmp:
        card = Path(tmp) / "cards.cir"
        card.write_text(next(s for s in raw.splitlines() if s.startswith(".model")) + "\n")
        for text in (f"gain = NPN({checked})\n" + device,
                     device.replace("BJT(", "NPN(").replace("model=gain", checked),
                     f'models kit from "{card}"\n' + device.replace("model=gain", "model=kit.gain")):
            result = run(text)
            for name, entry in reference.items():
                close(result[name], entry["value"])
for bad in ("rbm=1A", "irb=1Ohm", "tbf1=1K", "tnf2=1[1/K]", "tvjc=1V"):
    run(diode_pair.replace("br=5",bad), error="E_UNIT")


# AC side analyses have the same checked bindings as ordinary solves.
rc = """net a, b
vin = V(a, 0, 0V, ac=1V)
rs = R(a, b, 50Ohm)
load = C(b, 0, 1pF)
small = ac(freq=2.4GHz)
out = mag(small.v(b))
"""
noise = json.loads(subprocess.check_output(
    [sys.argv[1], "noise", "--mi", "-", "--input", "vin"], input=rc, text=True))
point = noise["results"]["out"]["points"][0]
thermal = 4 * 1.380649e-23 * 300.15 * 50
assert math.isclose(point["input_psd"], thermal, rel_tol=1e-11)
assert math.isclose(point["output_psd"], thermal / (1 + (2*math.pi*2.4e9*50e-12)**2), rel_tol=1e-11)

amp = Path(__file__).resolve().parents[2] / "examples/mi/lna.mi"


def experiment(name, *edits):
    data = json.loads(subprocess.check_output([sys.argv[1], amp, "--experiment", name, *edits]))
    return {name: result["value"] for name, result in data["results"].items()}


# Convert the 50/500 ohm power waves to volts. The input reference plane
# excludes the DC block. Forgetting it gives a plausible but incorrect gain.
for freq, bias in [(2.4, 770), (2.38, 715)]:
    settings = [f"center={freq}GHz", f"bias={bias}mV"]
    linear = experiment("linear", *settings)
    waves = json.loads(subprocess.check_output([
        sys.argv[1], "ports", amp, "--experiment", "waves", *settings,
        "--port", "rf_in,0,50Ohm", "--port", "out,0,500Ohm"]))
    point = waves["points"][0]
    close(point["hz"], freq * 1e9)
    s11, s21 = (complex(*row[0]) for row in point["s"])
    zc = 1 / (2j * math.pi * freq * 1e9 * 8e-12)
    incident = 1 / (2 + zc * (1 - s11) / 50)
    vin = 1 - incident * (1 - s11)
    vout = s21 * math.sqrt(500/50) * incident
    close(linear["gain"], abs(vout))
    close(linear["lag"], math.degrees(math.atan2(vout.imag, vout.real)))
    close(linear["input_re"], vin.real)
    close(linear["input_im"], vin.imag)
    weak = experiment("driven", *settings, "drive=100uV")
    close(weak["carrier"] / 1e-4, linear["gain"], 1e-5)

idle = experiment("idle")
driven = experiment("driven")
close(idle["rail"], -465.933e-6, 2e-6)
close(driven["rail"], -639.004e-6, 2e-6)
mixed = experiment("intermod", "steady.harmonics=5", "steady.harmonics2=5")
close(mixed["lower"], 1.16922e-3, 1e-5)
close(mixed["upper"], 3.77937e-3, 1e-5)

# The base voltage acts through the DC operating point and the linearized
# device. Differentiate the complete edit independently of the adjoint.
gradient = json.loads(subprocess.check_output([
    sys.argv[1], "sensitivity", amp, "--experiment", "linear", "--wrt", "bias", "--json"]))
plus = experiment("linear", "bias=770001uV")
minus = experiment("linear", "bias=769999uV")
for name in plus:
    close(gradient["results"][name]["derivatives"]["bias"], (plus[name]-minus[name])/2e-6, 1e-6)

# Exercise a frozen session across topology changes. A failed refinement
# must preserve the original source, harmonic limits and model properties.
edits = ["bias=720mV", "Q1.area=1.5", "steady.temperature=318.15K"]
cases = f"""read "{amp}" --experiment linear
hot - --experiment driven {' '.join(edits)}
bad - --experiment driven steady.harmonics=1
original - --experiment driven
dc - --experiment idle
"""
batch = subprocess.run([sys.argv[1], "--stream", "--reuse"], input=cases,
                       text=True, capture_output=True)
assert batch.returncode == 1, (batch.stdout, batch.stderr)
read, hot, bad, original, dc = map(json.loads, batch.stdout.splitlines())
assert bad["solve"] == "not_run" and bad["error"]["code"] == "E_RANGE", bad
for row, fresh in [(read, experiment("linear")), (hot, experiment("driven", *edits)),
                   (original, driven), (dc, idle)]:
    assert row["status"] == "ok", row
    assert {k: v["value"] for k, v in row["results"].items()} == fresh, (row, fresh)
