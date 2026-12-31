"""Asymmetric drives, algebraic taps and a nominally unobserved RC region."""
import json
import math
import subprocess

DECK = """Va a 0 pwl(0 0 10p 0 20p 1 500p 1 510p 0)
Vb 0 b pwl(0 0 160p 0 190p -1 710p -1 740p 0)
Ra a t 400
R2 t y 900
R3 y t 1800
Rb z b 1000
Ca y 0 100f
Cb z 0 100f
Cm z y 50f
Cx x 0 1f
Rx a x 2.3k
.tran to=1n
.measure first v(y,z) rise=1 level=.25
.measure second v(y,z) fall=1 level=.25
.measure mid v(t) at=300p
.measure sample v(z) at=15p
.measure area v(y) integral from=12p to=400p
.measure peak v(y) max
"""
# Each path to a receiver is 1 kOhm. The common-mode response has
# tau=100 ps and the differential mode tau=200 ps. Keep units in ps.
RAMPS = [(10, 10, 1, 1), (160, 30, 1, -1), (500, 10, -1, -1), (710, 30, -1, 1)]


def voltage(t, leg=0, area=False):
    def ramp(a, w, tau):
        u = min(w, max(0, t-a))
        y = (u+tau*math.expm1(-u/tau)*math.exp(-(t-a-u)/tau))/w
        # Integrate tau*y' + y = ramp directly.
        return u*(t-a-u/2)/w - tau*y if area else y

    return sum((common*ramp(a, w, 100)+leg*diff*ramp(a, w, 200))/2
               for a, w, common, diff in RAMPS)


def forest(binary, check):
    def solve(deck, *args, success=True):
        proc = subprocess.run([binary, "-", *args], input=deck, capture_output=True, text=True, timeout=10)
        data = json.loads(proc.stdout)
        assert (proc.returncode == 0) == success, (deck, data)
        return data

    def crossing(a, b):
        def high(t):
            return voltage(t, 1)-voltage(t, -1) >= .25
        assert high(a) != high(b)
        for _ in range(60):
            if high((a+b)/2) == high(a):
                a = (a+b)/2
            else:
                b = (a+b)/2
        return (a+b)/2 * 1e-12

    deck = DECK
    times = (10, 15, 20, 160, 180, 190, 412, 500, 505, 700, 730, 900)
    for i, t in enumerate(times):
        deck += f".measure tap{i} v(y,z) at={t}p\n"
    deck += ".end\n"
    row = solve(deck)
    assert row["stats"]["method"] == "rc-forest", row["stats"]
    assert row["stats"]["active_states"] == 3
    values = row["results"]
    check(values, "first", "s", crossing(20, 160), 1e-20)
    check(values, "second", "s", crossing(190, 500), 1e-20)
    check(values, "mid", "V", .6+.4*voltage(300, 1), 1e-10)
    check(values, "sample", "V", voltage(15, -1), 1e-10)
    for i, t in enumerate(times):
        check(values, f"tap{i}", "V", voltage(t, 1)-voltage(t, -1), 1e-10)

    area = (voltage(400, 1, True) - voltage(12, 1, True))*1e-12
    check(values, "area", "V*s", area, 1e-21)

    # A different integration scheme checks the overshoot.
    ref = solve(deck, "tran.method=bdf", "tran.rtol=1e-8", "tran.atol=1e-11")["results"]
    check(values, "peak", "V", ref["peak"]["value"], 1e-7)

    # Rewire just the skipped load. A capacitor which touches the measured
    # region must be retained even though its far side is never queried.
    linked = deck.replace("Cx x 0 1f", "Cx x y 50f")
    obs = solve(linked, "--extract")
    assert obs["stats"]["active_states"] == 4
    assert abs(obs["results"]["first"]["value"] - values["first"]["value"]) > 1e-12
    ref = solve(linked, "tran.method=bdf", "tran.rtol=1e-8", "tran.atol=1e-11")
    check(obs["results"], "first", "s", ref["results"]["first"]["value"], 1e-16)
    broken = solve(deck.replace("Rx a", "Rx open"), success=False)
    assert broken["error"]["code"] == "E_SINGULAR"
    loop = solve(deck.replace("Rx a x 2.3k", "Rx a x 2.3k\nRextra x b 1k"))
    assert loop["stats"]["method"] != "rc-forest"
    # A supply-current measurement spans all branches on the shared rail.
    load = solve(deck.replace(".end", ".measure rail i(Va) at=15p\n.end"))
    assert load["stats"]["method"] != "rc-forest"
