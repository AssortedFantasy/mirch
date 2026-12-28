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
    assert noise(*typed, "10kHz")["reference_hz"] == 10000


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


if __name__ == "__main__":
    check_tia()
    check_reference()
    check_notch()
