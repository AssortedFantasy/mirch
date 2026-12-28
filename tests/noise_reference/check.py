"""Check the two input noise metrics against independent closed forms."""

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


def noise(*args, deck=None, code=0):
    cmd = [str(MIRCH), "noise", *map(str, args)]
    proc = subprocess.run(cmd, input=deck, capture_output=True, text=True, timeout=15)
    if proc.returncode != code:
        raise AssertionError((cmd, deck, code, proc.returncode, proc.stderr, proc.stdout[:300]))
    return json.loads(proc.stdout)


def close(actual, expected, tol=1e-11):
    if not math.isclose(actual, expected, rel_tol=tol):
        raise AssertionError((actual, expected, tol))


def check_tia():
    # A single-pole transimpedance. The first integral depends only on
    # bandwidth, the second follows the arctangent of the band edges.
    lo, hi, ref = 100, 5e6, 12345
    args = ("--input", "Iphoto", "--band", lo, hi, 2001, B/"tia.cir")
    data = noise(*args, "--reference", ref)
    t = data["results"]["noise"]
    assert data["input_unit"] == "A" and data["reference_hz"] == ref
    assert t["gain_unit"] == "V/A" and t["reference_status"] == "ok"
    w = math.tau*1e-5
    bw = (math.atan(hi*w)-math.atan(lo*w))/w
    g = 1e10/100001
    psd = 4*K*T/1e5
    close(t["reference_gain"], g/math.hypot(1, ref*w))
    close(t["input_rms"], math.sqrt((hi-lo)*psd))
    close(t["reference_input_rms"], math.sqrt(bw*psd)*math.hypot(1, ref*w), 3e-6)
    # Moving the tone to the stopband reverses the ordering of the two metrics.
    end = noise(*args, "--reference", hi)
    e = end["results"]["noise"]
    assert t["reference_input_rms"] < t["input_rms"] < e["reference_input_rms"]
    assert (t["points"], t["input_rms"]) == (e["points"], e["input_rms"])
    assert data["stats"]["solves"] == end["stats"]["solves"] + 2


def check_reference():
    # This output integral uses the contour, even though the two requested
    # samples miss the pole. The reference is also between the samples.
    args = ("--input", "V1", "--band", 1, "100k", 2, B/"filter.cir")
    data = noise(*args, "--reference", 10, "--cross", "noise", "noise")
    t = data["results"]["noise"]
    assert len(data["cross"][0]["points"]) == len(t["points"]) == 2
    assert t["output_integration"] == "passive_contour"
    w = math.tau*.005
    bw = (math.atan(1e5*w)-math.atan(w))/w
    close(t["reference_input_rms"], math.sqrt(4*K*T*20000*bw)*math.hypot(1, 10*w))

    flat = noise("--input", "V1", "--band", 1, 11, 2, "--reference", 2, B/"divider.cir")
    assert flat["stats"]["solves"] == 2
    close(flat["results"]["noise"]["reference_input_rms"], math.sqrt(4*K*T*20000*10))
    for extra in ((), ("--band", 1, 4, 2), ("--band", 11, 12, 3)):
        bad = noise("--input", "V1", "--reference", 10, *extra, B/"filter.cir", code=3)
        assert bad["error"]["code"] == "E_NOISE_FREQ"

    typed = (ROOT/"examples/filter.mi", "--experiment", "bandwidth", "--observe", "amplitude",
             "--input", "drive", "--band", "1Hz", "1MHz", 9, "--reference")
    assert noise(*typed, "10V", code=3)["error"]["code"] == "E_UNIT"
    source = (*typed, "10kHz", "--source-resistor")
    assert noise(*source, "dut.Feed", code=3)["error"]["code"] == "E_NOISE_SOURCE"
    data = noise(*source, "dut.feed")
    assert data["reference_hz"] == 10000
    assert all(p["noise_figure_db"] == 0 for p in data["results"]["amplitude"]["points"])


def check_notch():
    # Twin T from bench/first_use/notch.md. A signal null between samples
    # prevents pointwise referral, yet a tone elsewhere has a finite budget.
    deck = """Vin rail 0 0 ac 1
Ra rail mid 1k
Rb mid out 1k
Cc mid 0 2u
Ca rail sh 1u
Cb sh out 1u
Rc sh 0 500
.ac freq=100
.measure notch v(out) mag
"""
    args = ("--input", "Vin", "--band", 100, 300, 2, "-", "--reference")
    t = noise(*args, 100, deck=deck, code=1)["results"]["notch"]
    assert t["input_rms"] is None and t["input_status"] == "possible_gain_null"
    assert t["reference_status"] == "ok" and t["reference_input_rms"] > 0
    n = noise(*args, 1000/math.tau, deck=deck, code=1)["results"]["notch"]
    assert n["reference_input_rms"] is None and n["reference_status"] in ("zero_gain", "uncertain_gain")
    assert t["points"] == n["points"] and t["output_rms"] == n["output_rms"]


def check_figure():
    # A symmetric 50-ohm T attenuator. The power loss of 4 implies F=4
    # at 290 K and F=1+3*T/290 at any other pad temperature.
    deck = """Vin src 0 0 ac 7
Rs src in 50
Ra in x 16.666666666666668
Rb x 0 66.666666666666667
Rc x out 16.666666666666668
Rload out 0 50
.ac freq=2.4G
.measure gain v(out) mag
"""
    norton = deck.replace("Vin src 0", "Iin 0 in").replace("Rs src in", "Rs in 0")
    reversed_pair = deck.replace("Vin src 0", "Vin 0 src").replace("Rs src in", "Rs in src")
    args = ("-", "--source-resistor", "rs", "--mute-noise", "Rload", "--contributors")
    for temperature in (77, 290, 394):
        for source, circuit, gain in (("Vin", deck, .25), ("Vin", reversed_pair, -.25),
                                      ("Iin", norton, 12.5)):
            data = noise(*args, "--kelvin", temperature, "--input", source, deck=circuit)
            p = data["results"]["gain"]["points"][0]
            assert data["source_resistor"] == "Rs" and data["source_resistance_ohm"] == 50
            assert data["noise_reference_kelvin"] == 290
            close(p["gain_real"], gain)
            close(p["output_psd"], 4*K*temperature*50/4)
            close(p["noise_factor"], 1+3*temperature/290)
            close(p["noise_figure_db"], 10*math.log10(1+3*temperature/290))
            close(p["source_output_psd"][0], p["output_psd"]/4)
    # Counting the external load as a second noisy part doubles F.
    hot = noise("-", "--input", "Vin", "--kelvin", 290, "--source-resistor", "Rs", deck=deck)
    close(hot["results"]["gain"]["points"][0]["noise_factor"], 8)

    # Wrong source, muted source, sensing the private drive node, and a
    # high-impedance tap all invalidate the source-noise equivalence.
    for name, circuit, extra in [
        ("Vin", deck, ("--mute-noise", "Rs")),
        ("Vin", deck.replace("Rs src in", "Rs in 0"), ()),
        ("Iin", norton.replace("Rs in 0", "Rs x 0"), ()),
        ("Vin", deck.replace("v(out)", "v(src)"), ()),
        ("Vin", "E1 sense 0 src 0 1\n"+deck, ()),
        ("Vin", deck.replace("Rs src in", "Rs src 0"), ()),
    ]:
        bad = noise(*args, "--input", name, *extra, deck=circuit, code=3)
        assert bad["error"]["code"] == "E_NOISE_SOURCE"

    bridge = deck.replace("v(out)", "v(a,b)")+"R1 in a 1k\nR2 a 0 2k\nR3 in b 1k\nR4 b 0 2k\n"
    zero = noise(*args, "--input", "Vin", deck=bridge, code=1)["results"]["gain"]["points"][0]
    assert zero["noise_factor"] is zero["noise_figure_db"] is zero["input_psd"] is None

    # A weak excess disappears when subtracting rounded output powers.
    tiny = noise("--input", "V1", "--source-resistor", "R1", "--contributors",
                 B/"divider.cir", "R2.r=1e24")["results"]["noise"]["points"][0]
    assert tiny["source_output_psd"][0] == tiny["output_psd"]
    close(tiny["noise_figure_db"], 10*math.log1p(T/290*1e-20)/math.log(10))


def check_receiver():
    # Different declaration orders put Rs at different contributor
    # indices. Both decks should agree at either amplifier bias.
    base = ("--input", "Vin", "--source-resistor", "Rs", "--mute-noise", "Rload", "--contributors")
    for bias in (720, 770):
        native = noise(*base, B/"lna.cir", f"bias={bias}m")
        typed = noise(*base, ROOT/"examples/mi/lna.mi", "--experiment", "linear",
                      "--observe", "gain", f"bias={bias}mV")
        assert typed["stability"]["status"] == native["stability"]["status"] == "stable"
        a, b = (d["results"]["gain"]["points"][0] for d in (native, typed))
        for key in ("gain_real", "gain_imag", "input_psd", "noise_figure_db"):
            close(a[key], b[key])
        if bias == 770:
            # Independent ngspice 47 comparison in bench/noise/lna.py.
            close(a["noise_figure_db"], 1.4354494155298716, 1e-6)


if __name__ == "__main__":
    check_receiver()
    check_figure()
    check_tia()
    check_reference()
    check_notch()
