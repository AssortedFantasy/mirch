"""Verify unidirectional level 1 logic with an analytic charge/discharge limit."""

import json
import math
from pathlib import Path
import subprocess
import sys


def circuit(reverse=False, cap="1p", stop="1m", ramp="1e-18"):
    a, b = (1, 0) if reverse else (0, 1)
    direction = "rise" if reverse else "fall"
    return f"""Vhigh rail 0 1
vin gate 0 pwl(0 {a} {ramp} {b})
.model modn nmos (vto=0.25 kp=1m)
.model modp pmos (vto=-0.25 kp=1m)
mp out gate rail rail modp
mn out gate 0 0 modn
c1 0 out {cap}
.tran to={stop} rtol=1e-6 maxsteps=1000
.measure t v(out) {direction}=1 level=0.5
.measure v v(out) at={stop}
.measure charge i(Vhigh) integral
.measure drive i(vin) integral
"""


def run(deck, *args, complete=True):
    path = sys.argv[1] if len(sys.argv) > 1 else "out/mirch"
    result = subprocess.run([Path(path).resolve(), *args, "-"], input=deck,
                            text=True, capture_output=True, timeout=5)
    assert result.returncode == (0 if complete else 1), (deck, result)
    data = json.loads(result.stdout)
    assert data["solve"] == "ok", data
    return data


def solve(deck, *, fast=True, complete=True):
    data = run(deck, "--feed", complete=complete)
    assert (data["stats"]["method"] == "feed-rk4") == fast, data
    if fast:
        assert data["stats"]["solves"] == 0, data
    return data["results"]


def close(r, name, expected, error):
    got = r[name]["value"]
    if abs(got-expected) > error:
        raise AssertionError(f"{name} = {got} vs {expected} ± {error}")


def supply():
    # During this short falling ramp the PMOS is saturated after turn-on.
    # Its current in mA is (t/100ps - .25)^2 / 2, so a cut on either side
    # of an accepted knot has an exactly cubic primitive.
    ramp = circuit(True, stop="10n", ramp="100p") + (
        ".measure cut i(Vhigh) integral from=46.2p to=81.7p\n")
    expected = -1e-13*((.817-.25)**3 - (.462-.25)**3)/6
    # Now the rising drive makes a short supply pulse with its minimum
    # strictly between knots. Reference by integrating the scalar load
    # equation on a 1 fs grid (see README).
    pulse = """Vrail rail 0 1.8
Vgate in 0 pwl(0 0 200p 0 400p 1.8)
.model n nmos (vto=.4 kp=200u lambda=.05)
.model p pmos (vto=-.4 kp=100u lambda=.05)
mn out in 0 0 n w=2u l=1u
mp out in rail rail p w=4u l=1u
c1 out 0 50f
.tran to=5n rtol=1e-6
.measure tran cut integ i(Vrail) from=310p to=370p
.measure tran peak min i(Vrail) from=310p to=370p
.measure tran clip min i(Vrail) from=310p to=323p
.measure tran high max i(Vrail) from=323p to=324p
.measure tran point min i(Vrail) from=323p to=323p
.measure left i(Vrail) at=323p
.measure right i(Vrail) at=324p
"""
    for flags, method in [((), "feed-replay"), (("--feed",), "feed-rk4")]:
        close(run(ramp, *flags)["results"], "cut", expected, 1e-28)
        for step, budget in [("", 2e-21), (" maxstep=.5p", 1e-23)]:
            data = run(pulse.replace("rtol=1e-6", "rtol=1e-6"+step), *flags)
            assert data["stats"]["method"] == method
            values = data["results"]
            close(values, "cut", -1.7648636313e-16, budget)
            close(values, "peak", -5.7108074203e-6, 2e-13)
            assert values["clip"] == values["left"] == values["point"]
            assert values["high"] == values["right"]
            t = data["stats"]["extremum_at"]["peak"]
            assert abs(t-323.480563e-12) < 1e-17
            lo, hi = data["stats"]["sampling"]["peak"][0]
            assert lo < t < hi


def main():
    supply()
    # After the fast input ramp, the sink is in saturation until 3/4 V.
    # At unit normalized time C/KP the saturation slope is -9/32.
    # Triode discharge follows 1.5/(1+exp(.75*(t-8/9))).
    cross = 8/9 + math.log(2)/.75
    for reverse in (False, True):
        for cap, stop, scale in [("1p", "1m", 1e-9), ("1m", "1Meg", 1)]:
            r = solve(circuit(reverse, cap, stop))
            close(r, "t", cross*scale, 1e-5*scale)
            close(r, "v", float(reverse), 1.1e-12)
            close(r, "charge", -1e-3*scale*reverse, 1e-11*scale)
            close(r, "drive", 0, 0)

    # A constant reference in either polarity describes the same event,
    # including the sign of its implicit derivative with respect to C.
    for reverse in (False, True):
        direct, swapped = ("rise", "fall") if reverse else ("fall", "rise")
        deck = circuit(reverse, stop="10n", ramp="100p") + (
            f".measure a v(out,rail) {direct}=1 level=-0.5\n"
            f".measure b v(rail,out) {swapped}=1 level=0.5\n"
            f".measure c v(0,out) {swapped}=1 level=-0.5\n")
        replay = run(deck)
        assert replay["stats"]["method"] == "feed-replay"
        grad = run(deck, "sensitivity", "--feed", "--json", "--wrt", "c1.c")["results"]
        assert grad["t"]["derivatives"]["c1.c"] > 0
        for values in (solve(deck), replay["results"], grad):
            assert all(values[key] == values["t"] for key in "abc"), values

    # A PWL input can reach a prescribed endpoint. Its loaded output
    # approaches the opposite rail only asymptotically.
    for reverse in (False, True):
        drive, output = ("fall", "rise") if reverse else ("rise", "fall")
        rail = circuit(reverse, stop="10n", ramp="100p") + (
            f".measure input v(gate) {drive}=1 level={int(not reverse)}\n"
            f".measure target v(out) {output}=1 level={int(reverse)}\n")
        r = solve(rail, complete=False)
        close(r, "input", 1e-10, 0)
        assert r["target"]["status"] == "no_crossing_in_window"

    # Split one capacitor, add two more gates in deliberately scrambled
    # order. One drives the same direction, the next the opposite.
    base = circuit().replace("c1 0 out 1p", """c1 0 out 600f
c2 out 0 400f
mn2 fan out 0 0 modn
mp2 fan out rail rail modp
c3 fan 0 1p
mp3 dup gate rail rail modp w=2u
mn3 dup gate 0 0 modn w=2u
c4 dup 0 2p""")
    r = solve(base + """.measure delta v(out,dup) at=1.9n
.measure mid v(out) at=2n
.measure foo v(fan) rise=1 level=0.5
.measure missing v(out) fall=2 level=0.5
""", complete=False)
    assert r["missing"]["status"] == "no_crossing_in_window"
    assert r["foo"]["value"] > r["t"]["value"]
    close(r, "delta", 0, 1e-13)
    close(r, "mid", 1.5/(1+math.exp(.75*(2-8/9))), 2e-6)
    close(r, "t", cross*1e-9, 1e-14)

    # Capacitance at the gate and a second input edge invalidate the
    # reduction, even though these voltages still look like inverter arcs.
    short = circuit(stop="10n", ramp="100p").replace("maxsteps=1000", "")
    solve(short.replace("kp=1m)", "kp=1m cgd=1f)"), fast=False)
    solve(short.replace("100p 1)", "100p 1 5n 1 5.1n 0)"), fast=False)
    solve(short + ".measure current i(Vhigh) at=5n\n")


if __name__ == "__main__":
    main()
