"""DC stability, complex thermal transfer and delayed overload from a scalar energy balance."""

import json
from math import exp, isclose, pi, sqrt
from pathlib import Path
import subprocess
import sys


NTC = Path(__file__).resolve().parents[2] / "examples/physics/thermistor.cir"
T0, B, R, RT, C = 300.15, 3950, 10_000, 1000, .001


def run(*args, text=None, code=0):
    p = subprocess.run([sys.argv[1], *args], input=text, text=True, timeout=15, capture_output=True)
    assert p.returncode == code, (args, p.stderr, p.stdout[:400])
    return json.loads(p.stdout)


def close(label, actual, expected, rtol=1e-9, atol=1e-12):
    assert isclose(actual, expected, rel_tol=rtol, abs_tol=atol), (label,actual,expected)


def resistance(x):
    return R*exp(B*(1/(T0+x)-1/T0))


def trip_time(n):
    # Integrate time in the temperature domain, not temperature in time.
    dx = 40/n
    seconds = slope = 0
    for j in range(n):
        x = (j+.5)*dx
        heat = 9.6**2 / resistance(x)
        rate = heat - x/RT
        assert rate > 0
        seconds += C*dx/rate
        slope -= C*dx*heat*(1/T0-1/(T0+x))/rate**2
    return seconds, slope


def escape():
    # At the low-temperature fold B*x = (T0+x)^2. Below that drive a
    # solution starting at ambient cannot cross the first stable root.
    fold = 2*T0**2/(B-2*T0+sqrt(B**2-4*B*T0))
    vc = sqrt(fold * resistance(fold) / RT)
    assert 9.5 < vc < 9.6
    low = run(NTC, "supply=9.5", code=1)
    assert low["solve"] == "ok"
    assert low["results"]["trip"]["status"] == "no_crossing_in_window"
    assert low["results"]["final"]["value"] < fold
    seconds, slope = trip_time(20_000)
    close("refinement", trip_time(10_000)[0], seconds, rtol=1e-8)
    high = run("sensitivity", "--json", NTC)["results"]
    assert high["slow"]["value"] < fold and high["final"]["value"] > 40
    # An ideal step at either end of the 1 us ramp bounds the true time.
    # Budget another 0.1 ms for integration and sampled crossing error.
    close("trip", high["trip"]["value"], seconds, rtol=0, atol=101e-6)
    close("beta slope", high["trip"]["derivatives"]["Rntc.beta"], slope, rtol=.005)
    close("source sign", high["draw"]["value"], -9.6/resistance(high["final"]["value"]))


def small_signal():
    # The lower root at 9.5 V. Verify both electrical current and temperature
    # phasors, including feedback of temperature into Joule heating.
    left, right = 0, 27
    for _ in range(60):
        x = (left+right)/2
        if 9.5**2 / resistance(x) > x/RT:
            left = x
        else:
            right = x
    i = 9.5/resistance(x)
    di = i*B/(T0+x)**2
    for f in (.01, 1, 1000):
        deck = f"""V1 pad 0 9.5 ac 1
R1 pad 0 10k beta=3950 rth=1k cth=1m
.ac freq={f}
.measure tr v(@R1[dt]) real
.measure ti v(@R1[dt]) imag
.measure ir i(V1) real
.measure ii i(V1) imag
"""
        rows = run("-", text=deck)["results"]
        rise = 2*i / (1/RT+2j*pi*f*C-9.5*di)
        draw = -(1/resistance(x)+di*rise)
        for k, want in (("tr",rise.real), ("ti",rise.imag), ("ir",draw.real), ("ii",draw.imag)):
            close((k,f), rows[k]["value"], want, rtol=1e-8)


def shared_case():
    deck = """Vh pad 0 3
Rh pad 0 10 rth=10
Is 0 probe 10u
Rs probe 0 10k rth=200 beta=3950
Ycase Rh Rs rth=20 cth=1m
.op
"""
    for temp in (0, 27, 85):
        circuit = f".temp {temp}\n"+deck
        rows = run("bias","--json","-",text=circuit)["devices"]
        close("heater watts", rows["Rh"]["heat"], .9)
        # 10 uA readout current dissipates a small but nonzero power.
        r = R
        for _ in range(10):
            r = resistance(temp-27 + .9*20 + (10e-6)**2*r*(20+200))
        close("readout", rows["Rs"]["resistance"], r)
        close("body", rows["Rs"]["rise"], .9*20+(10e-6)**2*r*(20+200))
        unpowered = run("bias","--json","-","Is.dc=0",text=circuit)["devices"]["Rs"]
        close("unpowered",unpowered["resistance"],resistance(temp-27 + .9*20))
    for edit in ("Rs.beta=-1", "Rs.tnom=-275", "Rh.rth=0", "Rs.cth=-1"):
        row = run("-",edit,text=deck,code=1)
        assert row["error"]["code"] == "E_RANGE", row
    row = run("-",text=".temp -272\n"+deck,code=1)
    assert row["error"]["code"] == "E_RANGE" and row["solve"] == "not_run"


if __name__ == "__main__":
    escape()
    small_signal()
    shared_case()
