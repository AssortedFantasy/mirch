"""Fourier metering on accepted transient intervals."""
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

MIRCH = sys.argv[1]
DRIVE = Path(__file__).with_name("drive.cir").read_text()


def run(deck, *args, status="ok", error=None):
    cmd = [MIRCH, "-", *args]
    p = subprocess.run(cmd, input=deck, capture_output=True, timeout=10, text=True)
    row = json.loads(p.stdout)
    assert p.returncode == int(bool(error) or status != "ok"), (cmd, deck, p.stderr, row)
    if error:
        assert row["error"]["code"] == error, row
    elif "--inspect" not in args:
        assert row["solve"] == "ok" and row["status"] == status, row
    return row


def check(actual, expected, tol=1e-6):
    assert math.isclose(actual, expected, abs_tol=tol), (actual, expected, tol)


def two_tones():
    # Phases advance by a quarter and a half cycle respectively at
    # the start of the last period. Referenced to the input source,
    # the current flows out of its positive terminal.
    for flags in ((), ("--legacy",), ("tran.method=bdf",), ("tran.method=trap",)):
        reply = run(DRIVE, *flags)
        for name, scale, unit, phase1, phase2 in [
            ("four.v(out)", 1, "V", 120, -90),
            ("four.i(V1)", -.01, "A", -60, 90),
        ]:
            result = reply["results"][name]
            assert result["unit"] == "%" and result["signal_unit"] == unit, result
            check(result["value"], 5, 1e-5)
            check(result["dc"], 1.5*scale, 1e-7)
            h = result["harmonics"]
            assert len(h) == 9 and h[0]["order"] == 1 and h[-1]["frequency"] == 9000
            check(h[0]["magnitude"], abs(scale), 1e-7)
            check(h[0]["phase_deg"], phase1, 1e-4)
            check(h[1]["phase_deg"], phase2, 1e-4)
            check(h[1]["normalized_phase_deg"], phase2-phase1, 1e-4)
            check(h[1]["normalized_magnitude"], .05)
            assert max(k["normalized_magnitude"] for k in h[2:]) < 1e-6, h
    query = run(DRIVE, "--inspect")["queries"][0]
    assert query["metric"] == "fourier" and query["harmonics"] == 9, query
    check(query["from"], 1.25e-3, 1e-17)
    recorded = run(DRIVE, "--record")
    assert recorded["record"]["experiment"]["queries"][0] == query
    # Multiple independent frequency windows. Differential voltage
    # cancels the fundamental shared by both nodes.
    extra = ".four 2k 4 V(out, mid), i(R1) v(out)\n.meas tran swing PP v(mid)\n"
    reply = run(DRIVE.replace(".end", extra + ".end"))
    check(reply["results"]["swing"]["value"], 2, 1e-4)
    result = reply["results"]["four.v(out,mid)"]
    assert reply["results"]["four2.v(out)"]["harmonics"][0]["frequency"] == 2000
    assert len(result["harmonics"]) == 4
    check(result["harmonics"][0]["magnitude"], .05)
    check(result["harmonics"][0]["phase_deg"], -90, 1e-4)


def rectifier():
    # max(0, sin(theta)) = 1/pi + sin(theta)/2
    #                     - 2/pi sum_even cos(n theta)/(n*n-1).
    row = run("""Vsrc in 0 SIN(0 1 1k)
B1 o 0 V={max(v(in),0)}
R1 o 0 100
.tran 100u 2.25m
.four 1k v(o)
""")
    result = row["results"]["four.v(o)"]
    check(result["dc"], 1/math.pi)
    expected = [.5] + [2/math.pi/(n*n-1) if n % 2 == 0 else 0 for n in range(2, 10)]
    for h, amplitude in zip(result["harmonics"], expected, strict=True):
        check(h["magnitude"], amplitude)
    check(result["value"], 200*math.hypot(*expected[1:]), 1e-4)


def missed_by_resampling():
    # A 200 ns wide triangle inside a 1 ms window after a long hold.
    # All 200 uniformly spaced samples would fall on the baseline.
    # A centered pulse has DC = half_width/period and sinc-squared peaks.
    deck = """V1 o 0 PWL(0 0 .999111 0 .9991111 1 .9991112 0 1 0)
R1 o 0 1
.tran to=1
.four 1k v(o)
"""
    for method in ("sdirk2", "bdf", "trap"):
        row = run(deck, "tran.method=" + method)
        assert row["stats"]["steps"] < 3000, row["stats"]
        result = row["results"]["four.v(o)"]
        duty = 1e-4
        check(result["dc"], duty, 1e-12)
        for h in result["harmonics"]:
            z = h["order"]*duty*math.pi
            check(h["magnitude"], 2*duty*(math.sin(z)/z)**2, 1e-12)
        check(result["harmonics"][0]["phase_deg"], 90 - 360*.1111, 1e-7)


def null_fundamental():
    # Transfer 1/(1+j*2) at 2 kHz. After 26 time constants, any
    # apparent 1 kHz component should be below numerical resolution.
    deck = """Vsrc in 0 SIN(0 1 2k)
R1 in x 1k
C1 x 0 159.15494309189535n
Vdc rail 0 3
.tran to=5.25m
.four 1k v(x) v(rail)
.meas tran bias find v(rail) at=2m
"""
    for method in ("sdirk2", "bdf", "trap"):
        row = run(deck, "tran.method=" + method, status="incomplete")
        check(row["results"]["bias"]["value"], 3)
        for name, peak in [("four.v(x)", 1/math.sqrt(5)), ("four.v(rail)", 0)]:
            result = row["results"][name]
            assert result["status"] == "unresolved_fundamental" and "value" not in result, result
            first, second = result["harmonics"][:2]
            assert first["phase_deg"] is None and first["magnitude"] <= result["phase_floor"]
            assert second["normalized_magnitude"] is None and second["normalized_phase_deg"] is None
            check(second["magnitude"], peak, 1e-5)


def reuse():
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "drive.cir"
        path.write_text(".param tone=1k\n" + DRIVE.replace(".four 1k", ".four {tone}"))
        rows = f"base {path}\nedit - tone=2k\nbad - tone=1\nagain -\n"
        process = subprocess.run([MIRCH, "--stream", "--reuse"], input=rows,
                                 capture_output=True, timeout=10, text=True)
        base, edit, bad, again = map(json.loads, process.stdout.splitlines())
        assert bad["error"]["code"] == "E_WINDOW", bad
        assert again["results"] == base["results"]
        assert edit["results"]["four.v(out)"]["harmonics"][0]["frequency"] == 2000


def refusals():
    for body, code in [
        ("0 v(out)", "E_RANGE"), ("1k 1 v(out)", "E_RANGE"),
        ("1k 3.5 v(out)", "E_RANGE"), ("1k 129 v(out)", "E_RANGE"),
        ("1e18 v(out)", "E_TIME_RESOLUTION"), ("1k", "E_MEASURE"),
        ("1k v(out),", "E_MEASURE"), ("1k p(R1)", "E_MEASURE"),
        ("1k v(out) v(OUT)", "E_DUPLICATE"), ("1k v(typo)", "E_PROBE"),
    ]:
        run(DRIVE.replace("1k v(out) i(V1)", body), error=code)
    run(DRIVE.replace(".tran 1u 2.25m", ".op"), error="E_MEASURE")
    run(DRIVE.replace(".tran 1u 2.25m", ".tran 1u 2.25m 1.5m"), error="E_WINDOW")


two_tones()
rectifier()
missed_by_resampling()
null_fundamental()
reuse()
refusals()
