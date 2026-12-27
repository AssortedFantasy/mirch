"""A translated shunt monitor must select the same filter on either rail."""

import json
import math
from pathlib import Path
import subprocess
import sys


MIRCH = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()
DECK = Path(__file__).with_name("shunt.cir")


def exact(resistance):
    # Thevenin driver ramps to I*Rs. After the ramp, the remaining
    # fraction of the excursion is a single real exponential.
    tau = (resistance + .001) * 100e-12
    left = -math.expm1(-10e-9 / tau) * tau / 10e-9
    early = 100e-6 * (1 - left * math.exp(-10e-9 / tau))
    trip = 110e-9 + tau * math.log(left / .4)
    return early, trip


def solve(args, deck=None, code=0):
    run = subprocess.run([MIRCH, *args], input=deck, capture_output=True, text=True, timeout=10)
    if run.returncode != code:
        raise AssertionError(f"{run.args}\n{deck or ''}\n{run.stderr}\n{run.stdout}")
    return json.loads(run.stdout)


def dc_updates():
    # With R*kp = 1/V, v = (overdrive-v)^2 / 2 in volts. Use the small
    # root in a form that avoids subtracting nearly equal numbers.
    def source(u):
        return u*u / (1 + u + math.sqrt(1 + 2*u))

    deck = DECK.with_name("followers.cir")
    expected = source(10e-6) - source(6e-6)
    item = solve(["--generic", deck])["results"]["diff"]
    if not math.isclose(item["value"], expected, rel_tol=0, abs_tol=1e-18):
        raise AssertionError(f"{deck}: {item}, expected {expected:.17g} V")

    # Two transconductors draw (1-v) A and -1 A. The resistor leaves
    # 1/999999 S. Every drain is above the 10 mV saturation boundary,
    # so the five transistors each draw 100 pA at the solution.
    bias = ["Vref ref 0 1", ".model mn nmos (level=1 vto=.99 kp=2u)"]
    probes = [".op"]
    targets = {}
    for n in range(30, 35):
        bias += [f"Gon{n} x{n} 0 ref x{n} 1", f"Goff{n} 0 x{n} ref 0 1",
                 f"R{n} x{n} 0 .999999", f"Gin{n} 0 x{n} ref 0 {n}n",
                 f"M{n} x{n} ref 0 0 mn w=1u l=1u"]
        probes.append(f".measure y{n} v(x{n})")
        targets[f"y{n}"] = (n*1e-9 - 100e-12) * 999999
    raw = "\n".join(bias + probes) + "\n"
    results = solve(["--generic", "-"], raw)["results"]
    for name, volts in targets.items():
        if not math.isclose(results[name]["value"], volts, rel_tol=0, abs_tol=0.2e-9):
            raise AssertionError(f"{raw}\n{name}: {results[name]}, expected {volts:.17g} V")

    # At exactly 1 ohm each net conductance vanishes. A temporary shunt
    # provides the only way to carry the excess input current.
    failed = solve(["--generic", "-"], raw.replace(".999999", "1"), code=1)
    if failed["solve"] != "failed" or failed["error"]["code"] != "E_SINGULAR":
        raise AssertionError(failed)


def cancellation():
    # Drive the small conductance left after a 1 S negative load
    # cancels the resistor. Use the actual binary64 resistance.
    deck = DECK.with_name("cancellation.cir")
    r = .9999998
    expected = (26e-9 - 100e-12)*r/(1-r)
    item = solve(["--generic", deck])["results"]["drain"]
    if not math.isclose(item["value"], expected, rel_tol=0, abs_tol=30e-12):
        raise AssertionError(f"{deck}: {item}, expected {expected:.17g} V")

    # With no MOS, the first linear solve used to pass a tiny residual
    # even when adding the 1 nA drive first lost 363 nV at the output.
    r = .99999999
    expected = 128*7.8125e-12*r/(1-r)
    parts = ["Gin 0 x ref 0 7.8125p", "Gon x 0 ref x 1", "Goff 0 x ref 0 1",
             "R1 x 0 .99999999"]
    for order in (parts, reversed(parts)):
        raw = "\n".join(["Vref ref 0 128", *order, ".op", ".measure drain v(x)", ""])
        item = solve(["--generic", "-"], raw)["results"]["drain"]
        if not math.isclose(item["value"], expected, rel_tol=0, abs_tol=30e-12):
            raise AssertionError(f"{raw}\n{item}, expected {expected:.17g} V")


def filter_response():
    raw = DECK.read_text()
    # Only the floating gain stage output is measured in the second
    # variant. Turning the capacitor around must leave its physics intact.
    amp = (raw.replace("Cf sense bus 100p", "Cf bus sense 100p\nEamp out bus sense bus 2")
           .replace("v(sense,bus)", "v(out,bus)").replace("level=60u", "level=120u"))
    # The bus is an ideal DC clamp. Grounding Cf changes its initial
    # stored energy, but neither its dV/dt nor the sensed voltage.
    loaded = raw.replace("Cf sense bus 100p", "Cf sense 0 100p\nIload bus 0 1")
    for r in (500, 1000):
        early, trip = exact(r)
        for rail in (0, 400):
            for deck, gain in ((raw, 1), (amp, 2), (loaded, 1)):
                args = ["--generic", "-", f"Vbus.dc={rail}", f"Rf.r={r}"]
                result = solve(args, deck)["results"]
                for name, target, budget in (("early", gain * early, gain * 30e-9),
                                              ("trip", trip, 100e-12)):
                    item = result[name]
                    if item["status"] != "ok" or abs(item["value"] - target) > budget:
                        raise AssertionError(f"{args}\n{deck}\n{name}: {item}, expected "
                                             f"{target:.17g} ± {budget:g}")


def reference():
    # The 400 V supply has no electrical connection to the moving node.
    # An off-grid difference and integral must survive regional splitting.
    deck = DECK.with_name("reference.cir").read_text()
    tau, h = 100e-9, 10e-9
    left = -math.expm1(-h / tau) * tau / h
    early = 100e-6 * (1 - left * math.exp(-h / tau))
    area = 100e-6 * (h + tau * left * math.expm1(-h / tau))
    trip = 110e-9 + tau * math.log(left / .4)
    other = "Vextra extra 0 2\nRextra extra 0 1k\n.measure quiet v(extra) at=120n\n"
    ref = "Vref ref 0 400\n"
    for text in (deck, other + deck.replace(ref, "") + ref):
        for args in (["-"], ["--generic", "-"]):
            result = solve(args, text)["results"]
            for name, target, budget in (("early", early, 30e-9), ("reversed", -early, 30e-9),
                                          ("area", area, h * 30e-9)):
                if abs(result[name]["value"] - target) > budget:
                    raise AssertionError(f"{args}\n{text}\n{name}: {result[name]}, expected "
                                         f"{target:.17g} ± {budget:g}")
            if "quiet" in result and result["quiet"]["value"] != 2:
                raise AssertionError(result)
    # A direct scalar response must retain the small drop across regions.
    data = solve(["-", "--ask", "trip v(sense,ref) rise=1 level=60u"], deck)
    if (data["results"]["trip"]["method"] != "difference-ramp" or
            abs(data["results"]["trip"]["value"] - trip) > 1e-15):
        raise AssertionError(data)


def jump():
    # L * di/dt jumps by 1 mV. Ecopy repeats it atop 400 V and prevents
    # an exact corner solve. Intervals inside the restart must be flagged.
    deck = """Vbus bus 0 400
Iforce 0 x pwl(0 0 1u 1u)
L1 x 0 1m
Ecopy out bus x 0 1
Rload out bus 1k
.tran to=1u
.measure early v(out,bus) at=1f
.measure trip v(out,bus) rise=1 level=500u
.measure late v(out,bus) at=100n
"""
    result = solve(["--generic", "-"], deck, code=1)["results"]
    if (result["early"]["status"] != "unresolved_jump" or
            result["trip"]["status"] != "uncertain_crossing" or
            not math.isclose(result["late"]["value"], 1e-3, abs_tol=1e-12)):
        raise AssertionError(f"{deck}\n{result}")


def choice():
    # Early rejection and fast response are independent specifications.
    # Only the 1 kΩ part meets both. Ask the two constrained questions.
    for goals in (["--at-most", "early", "24uV", "--minimize", "trip", "1ns"],
                  ["--at-most", "trip", "208ns", "--minimize", "early", "1uV"]):
        args = ["compare", DECK, "--vary", "Rf.r", "500", "1k", *goals, "--json"]
        report = solve(args)
        if report["winner"] != "Rf.r=1k":
            raise AssertionError(f"{args}: {report['winner']}, {report['checks']}")


if __name__ == "__main__":
    dc_updates()
    cancellation()
    filter_response()
    reference()
    jump()
    choice()
