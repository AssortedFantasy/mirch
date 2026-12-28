"""RF bindings against closed forms, including signed and dimensional edits."""
import json
import math
import subprocess
import sys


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
