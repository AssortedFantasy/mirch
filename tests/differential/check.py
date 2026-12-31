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


def transient_balance():
    # With no storage or changing sources the bias is the entire trace.
    r = .999999999999999
    constant = [("I0 0 x 1e-16\nR1 x 0 .999999999999999\nGneg 0 x x 0 1", 1e-16*r/(1-r)),
                ("Iload 0 x 1\nIsensor 0 x 100f\nIdummy x 0 1\nR1 x 0 1T", .1)]
    for devices, expected in constant:
        raw = devices + """
.tran to=1n maxstep=1p atol=1e-12 rtol=1e-8
.measure out v(x) at=1n
.measure initial v(x) at=0
.measure trip v(x) fall=1 level=.09995
"""
        for args in (["-"], ["--generic", "-"]):
            reply = solve(args, raw, code=1)
            readings = reply["results"]
            if (reply["solve"] != "ok" or readings["trip"]["status"] != "no_crossing_in_window" or
                    any(abs(readings[name]["value"]-expected) > 30e-12 for name in ("initial", "out"))):
                raise AssertionError(f"{raw}\n{reply}")

    # tau = 1 s. After a ramp of width h the exact response is
    # Vfinal * (1 - exp(-t) * expm1(h) / h), with t and h in seconds.
    def check(raw, h, end):
        left = math.expm1(h)/h
        expected = {"initial": 0, "out": .1*(1 - math.exp(-end)*left), "trip": math.log(2*left)}
        for args in (["-"], ["--generic", "-"]):
            values = solve(args, raw)["results"]
            for name, target in expected.items():
                limit = 1e-6 if name == "trip" else 50e-9
                if not math.isclose(values[name]["value"], target, rel_tol=0, abs_tol=limit):
                    raise AssertionError(f"{raw}\n{name}: {values[name]}, expected {target:.17g}")

    sensor = DECK.with_name("sensor.cir").read_text()
    for extra in ("", "Ddark 0 x dark\n.model dark d (is=1e-30)",
                  "Q1 x 0 0 off\n.model off npn (is=1e-30 bf=100)", "R2 0 x 1e30 rth=1k cth=1u"):
        check(sensor.replace(".tran", extra + "\n.tran"), .001, 10)
    check(sensor.replace("0 x 1\n", "0 x pwl(0 0 1m 1)\n")
          .replace("x 0 1\n", "x 0 pwl(0 0 1m 1)\n"), .001, 10)

    # Set capacitance equal to the true net conductance, in SI units.
    # Rounding 1/R before the subtraction shifts the time constant.
    net = (1-r)/r
    check(f"""I0 0 x pwl(0 0 .1 {.1*net:.17g})
R1 x 0 {r}
Gneg 0 x x 0 1
C1 x 0 {net:.17g}
.tran to=2 maxstep=10m rtol=1e-6 atol=1e-9
.measure out v(x) at=2
.measure initial v(x) at=0
.measure trip v(x) rise=1 level=.05
""", .1, 2)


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
    # L * di/dt jumps by 1 mV. Ecopy repeats it atop 400 V.
    # A joint solution keeps the time of the jump at launch.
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
    result = solve(["--generic", "-"], deck)["results"]
    if (not math.isclose(result["early"]["value"], 1e-3, abs_tol=1e-12) or
            result["trip"]["value"] != 0 or
            not math.isclose(result["late"]["value"], 1e-3, abs_tol=1e-12)):
        raise AssertionError(f"{deck}\n{result}")


def choice():
    # Early rejection and fast response are independent specifications.
    # Only the 1 kΩ part meets both. Ask the two constrained questions.
    for goals in (["--at-most", "early", "24uV", "--minimize", "trip", "1ns"],
                  ["--at-most", "trip", "208ns", "--minimize", "early", "1uV"]):
        args = ["compare", DECK, "--vary", "Rf.r", "500", "1k", *goals, "--json"]
        report = solve(args)
        for history in report["history"].values():
            if history[0]["method"] == "rc-forest":
                assert len(history) >= 4 and all(level["steps"] for level in history[1:]), history
        if report["winner"] != "Rf.r=1k":
            raise AssertionError(f"{args}: {report['winner']}, {report['checks']}")


if __name__ == "__main__":
    dc_updates()
    cancellation()
    transient_balance()
    filter_response()
    reference()
    jump()
    choice()
