"""Check the public noise command with closed-form transfer functions."""

import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
MIRCH = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()
B = ROOT / "bench/noise"
K = 1.380649e-23
T = 300.15


def run(*args, deck=None, code=0):
    cmd = [str(MIRCH), "--noise", *map(str, args)]
    proc = subprocess.run(cmd, input=deck, capture_output=True, text=True, timeout=15)
    if proc.returncode != code:
        raise AssertionError((cmd, deck, code, proc.returncode, proc.stderr, proc.stdout[:300]))
    return json.loads(proc.stdout)


def close(actual, target, tol=1e-11):
    if not math.isclose(actual, target, rel_tol=tol):
        raise AssertionError((actual, target, tol))


def check_resonance():
    # Differential measurement across two grounded parallel RLC tanks.
    # Their independent spectra add. Neither peak is a requested grid point.
    lines = ["I1 b a 0 ac 1"]
    c, r = 1e-6, 1e6
    total = 0
    for name, f0 in [("a", 10**3.05), ("b", 17320)]:
        l = 1/((math.tau*f0)**2*c)
        lines += [f"R{name} {name} 0 1Meg", f"C{name} {name} 0 1u",
                  f"L{name} {name} 0 {l:.17g}"]
        q = math.tau*f0*c*r
        a = .5/q
        b = math.sqrt(1-a*a)

        def primitive(f):
            x = f/f0
            log = math.log(((x-b)**2+a*a)/((x+b)**2+a*a))/(8*b)
            angle = (math.atan((x-b)/a)+math.atan((x+b)/a))/(4*a)
            return f0*(log+angle)/(q*q)

        total += 4*K*T*r*(primitive(1e5)-primitive(1))
    deck = "\n".join(lines+[".ac freq=1", ".measure diff v(a,b) mag"])+"\n"
    args = ("--input", "I1", "--band", 1, "100k", 2)
    measured = run(*args, "-", deck=deck)["results"]["diff"]
    close(measured["output_rms"], math.sqrt(total), 1e-8)
    assert measured["output_integration"] == measured["input_integration"] == "passive_contour"
    sampled = run(*args, "--sampled", "-", deck=deck)["results"]["diff"]
    assert sampled["output_integration"] == "trapezoidal_psd_hz"
    assert sampled["output_rms"] < measured["output_rms"]/20
    # With Ra omitted the first mode has no damping. Counting its contour
    # residue would create noise absent from all resistor sources.
    lossless = deck.replace("Ra a 0 1Meg\n", "")
    raw = run(*args, "-", deck=lossless, code=1)["results"]["diff"]
    assert raw["output_integration"] == "trapezoidal_psd_hz"
    assert raw["input_integration"] == "possible_gain_null"


def check_frontend():
    args = ("--input", "drive", ROOT / "examples/filter.mi", "--experiment", "bandwidth")
    # The design asks for both magnitude and phase. Do not silently drop phase.
    assert run(*args, code=3)["error"]["code"] == "E_NOISE_PROBE"
    assert run(*args, "--observe", "Amplitude", code=3)["error"]["code"] == "E_PROBE"
    assert run(*args, "--legacy", code=3)["error"]["code"] == "E_OPTION"
    assert run(*args, "--observe", "amplitude", "--band", "1V", "2Hz", 2,
               code=3)["error"]["code"] == "E_UNIT"
    data = run("--band", "1Hz", "100kHz", 11, *args, "dut.r=2kOhm",
               "--ask", "branch = mag(tone.i(drive.p))",
               "--observe", "amplitude", "--observe", "branch", "--contributors")
    assert data["sources"] == ["dut.feed"]
    assert set(data["results"]) == {"amplitude", "branch"}
    assert data["results"]["branch"]["unit"] == "A"
    for trace in data["results"].values():
        close(trace["input_rms"], math.sqrt(4*K*T*2000*99999))

    # A voltage source and an idle current source share one folded spelling.
    deck = """net src, out
Drive = V(src, 0, 0V, ac=1V)
drive = I(out, 0, 0A)
Feed = R(src, out, 10kOhm)
feed = R(out, 0, 10kOhm)
tone = ac(freq=1Hz)
signal = mag(tone.v(out))
Signal = mag(tone.v(src, out))
"""
    typed = ("--mi", "-", "--input", "Drive", "--contributors", "--observe", "signal")
    data = run(*typed, "--mute-noise", "Feed", "--inject-current-noise", "drive", "2pA", deck=deck)
    assert data["input_unit"] == "V" and data["sources"] == ["feed", "drive"]
    assert list(data["results"]) == ["signal"]
    point = data["results"]["signal"]["points"][0]
    close(point["gain_real"], .5)
    close(point["output_psd"], 4*K*T*2500 + (5000*2e-12)**2)
    for flags, error in [
        (("--mute-noise", "FEED"), "E_NOISE"),
        (("--inject-current-noise", "Drive", "2pA"), "E_NOISE_SOURCE"),
        (("--inject-current-noise", "drive", "2pV"), "E_UNIT"),
        (("--observe", "signal"), "E_NOISE_PROBE"),
    ]:
        assert run(*typed, *flags, deck=deck, code=3)["error"]["code"] == error
    native = run("--input", "v1", "--legacy", "--observe", "NoIsE", B / "divider.cir")
    assert list(native["results"]) == ["noise"]


def check_cross():
    args = ("--input", "Vsig", B / "bridge.cir", "--contributors", "--cross", "LEFT", "right")
    baseline = run(*args)
    opposite = run(*args, "coupling=-.01")
    # Both per-source powers and signal gains match. The correct intervention
    # differs because the disturbance changes sign on only one arm.
    assert baseline["results"] == opposite["results"]
    assert baseline["stats"] == run(*args[:-3])["stats"]
    for sign, data in ((1, baseline), (-1, opposite)):
        x = data["cross"][0]
        assert (x["unit"], x["first"], x["second"]) == ("V^2/Hz", "left", "right")
        scale = 4*K*T*1000/(1+(.1*math.tau)**2)
        close(x["points"][0]["real"], sign*100*scale)
        close(x["points"][0]["difference_psd"], (2+100*(1-sign)**2)*scale)
    changed = run(*args, "--cross", "right", "left", "Cb.c=2n", "--band", 1, "1Meg", 9,
                  "--ask", "diff v(a,b) mag")
    for xy, yx, diff in zip(*(pair["points"] for pair in changed["cross"]),
                            changed["results"]["diff"]["points"], strict=True):
        w = math.tau*xy["hz"]
        target = 4*K*T*1000*100 / ((1+1j*w*1e-6)*(1-1j*w*2e-6))
        close(xy["real"], target.real)
        close(xy["imag"], target.imag)
        close(xy["imag"], -yx["imag"])
        close(xy["difference_psd"], diff["output_psd"])
    # Independent channel noise is still observable below one ULP of the
    # common-mode powers. Subtracting the printed powers gives zero.
    huge = (B / "bridge.cir").read_text().replace(".01", "1Meg")
    data = run("--input", "Vsig", "--cross", "left", "right", "-", deck=huge)
    x = data["cross"][0]["points"][0]
    close(x["difference_psd"], 2*scale)
    assert x["real"] == data["results"]["left"]["points"][0]["output_psd"]
    for flags in (("--cross", "left", "right"), ("--observe", "left"), ("--cross", "foo", "right")):
        assert run(*args, *flags, code=3)["error"]["code"] == "E_NOISE_PROBE"
    flat = run("--input", "V1", "--cross", "noise", "noise", "--band", 10, 100, 3, B / "divider.cir")
    assert flat["stats"]["solves"] == 2 and len(flat["cross"][0]["points"]) == 3
    assert all(p["difference_psd"] == 0 for p in flat["cross"][0]["points"])
    typed = ("--input", "drive", ROOT / "examples/filter.mi", "--experiment", "bandwidth",
             "--ask", "branch = mag(tone.i(drive.p))", "--observe", "amplitude", "--observe", "branch")
    x = run(*typed, "--cross", "branch", "amplitude")["cross"][0]
    assert x["unit"] == "A*V/Hz" and "difference_psd" not in x["points"][0]
    assert run(*typed, "--cross", "Branch", "amplitude", code=3)["error"]["code"] == "E_NOISE_PROBE"


def test():
    check_cross()
    check_frontend()
    result = run("--input", "v1", "--band", 1, "100k", 501, "--contributors", B / "divider.cir")
    t = result["results"]["noise"]
    assert result["sources"] == ["R1", "R2"] and result["stats"]["solves"] == 2
    full = math.sqrt(4*K*T*5000*99999)
    close(t["output_rms"], full)
    close(t["input_rms"], 2*full)
    half = run("--input", "V1", "--mute-noise", "r2", B / "divider.cir")
    h = half["results"]["noise"]
    assert "output_rms" not in h and half["muted_resistors"] == ["r2"]
    close(h["points"][0]["output_psd"], 2*K*T*5000)
    close(h["points"][0]["gain_real"], .5)
    for temp in (77, 300, 516):
        r = run("--input", "V1", "--kelvin", temp, B / "divider.cir", "R2.r=20k")
        close(r["results"]["noise"]["points"][0]["output_psd"], 4*K*temp*20000/3)

    # Keep every sample at physical frequencies when assessing integration.
    y = run("--input", "v1", "--band", 1, "100k", 1001, B / "filter.cir")["results"]["noise"]
    w = 2*math.pi*.005
    band = (math.atan(w*1e5)-math.atan(w))/w
    close(y["output_rms"], math.sqrt(4*K*T*5000*band), 2e-5)
    close(y["input_rms"], 2*full)
    for p in y["points"]:
        gain = .5 / (1+1j*w*p["hz"])
        close(p["gain_real"], gain.real)
        close(p["gain_imag"], gain.imag)
        close(p["input_psd"], 4*K*T*20000)
        close(p["output_psd"], p["input_psd"] * abs(gain)**2)

    assert y["output_integration"] == "passive_contour"
    assert y["input_integration"] == "constant_port_loss"
    close(y["output_rms"], math.sqrt(4*K*T*5000*band))
    wide = run("--input", "V1", "--band", 1, "1e28", 3, B / "filter.cir",
               "R1.r=2k", "R2.r=2k", "C1.c=100u")["results"]["noise"]
    low = math.tau*.1
    close(wide["output_rms"], math.sqrt(4*K*T*1000*(math.pi/2-math.atan(low))/low))
    check_resonance()

    tia = run("--input", "Iphoto", "--inject-current-noise", "Iphoto", "2p",
              "--contributors", B / "tia.cir")
    p = tia["results"]["noise"]["points"][0]
    assert tia["input_psd_unit"] == "A^2/Hz" and tia["sources"] == ["Rf", "Iphoto"]
    close(p["input_psd"], 4*K*T/1e5+4e-24)
    close(sum(p["source_output_psd"]), p["output_psd"])

    # The two divider gains cancel. Real resistor noise survives subtraction.
    balanced = """V1 in 0 0 ac 1
R1 in a 1k
R2 a 0 2k
R3 in b 2k
R4 b 0 4k
.ac freq=1
.measure diff v(a,b) mag
.measure single v(a) mag
"""
    bridge = run("--input", "V1", "--band", 1, 10, 2, "-", deck=balanced, code=1)
    d = bridge["results"]["diff"]
    assert d["input_status"] == "zero_gain" and d["input_rms"] is None
    assert all(p["input_psd"] is None for p in d["points"])
    close(d["output_rms"], math.sqrt(4*K*T*2000*9))
    assert bridge["status"] == "incomplete" and bridge["results"]["single"]["input_rms"]

    # Add a reactive coupling. Phase cancellation can leave a roundoff
    # residue where the two voltage gains are mathematically identical.
    coupled = balanced.replace("R1 in a 1k", "R1 in a 2k").replace(
        "R4 b 0 4k", "R4 b 0 2k\nCc a b 100n")
    r = run("--input", "V1", "--band", 1, "100k", 9, "-", deck=coupled, code=1)
    for point in r["results"]["diff"]["points"]:
        assert point["input_psd"] is None and point["input_status"] in ("zero_gain", "uncertain_gain")
        assert point["output_psd"] > 0

    for source, feed in [("V1", "V1 feed 0 0 ac 1\nE1 in 0 feed 0 1"),
                         ("V1", "V1 feed 0 0 ac 1\nL1 feed in 500u"),
                         ("I1", "I1 0 in 0 ac 1")]:
        shifted = coupled.replace("V1 in 0 0 ac 1", feed)
        r = run("--input", source, "--band", 1, "100k", 9, "-", deck=shifted, code=1)
        assert all(p["input_psd"] is None for p in r["results"]["diff"]["points"])

    tiny = """Vin signal 0 0 ac 1
Eatten rail 0 signal 0 1e-20
R1 rail mid 10k
R2 mid 0 10k
.ac freq=1234
.measure tiny v(mid) mag
"""
    r = run("--input", "Vin", "-", deck=tiny)
    close(r["results"]["tiny"]["points"][0]["gain_real"], 5e-21)

    for case, expected in [
        (["--band", 1, 0, 2, B / "divider.cir"], "E_NOISE_FREQ"),
        (["--mute-noise", "X", B / "divider.cir"], "E_NOISE"),
        (["--inject-current-noise", "V1", "2p", B / "divider.cir"], "E_NOISE_SOURCE"),
        (["--kelvin", 0, B / "divider.cir"], "E_NOISE"),
        (["--band", "1", "1k", "1.5", B / "divider.cir"], "E_NOISE_FREQ"),
    ]:
        assert run("--input", "V1", *case, code=3)["error"]["code"] == expected
    diode = run("--input", "Vbias", ROOT / "tests/noise/diode.cir", code=3)
    assert diode["error"]["code"] == "E_NOISE_MODEL" and "D1" in diode["error"]["message"]
    folded = """V1 in 0 0 ac 1
.parallel 2 in
R1 in a 1k
R2 a 0 1k
.endparallel
.ac freq=1
.measure a v(a) mag
"""
    assert run("--input", "V1", "-", deck=folded, code=3)["error"]["code"] == "E_NOISE_UNSUPPORTED"


if __name__ == "__main__":
    test()
