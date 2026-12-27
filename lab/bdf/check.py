"""Check startup, amplified seeds and optional Gear ring reference from the repository root."""
import argparse
import json
import math
import os
from pathlib import Path
import runpy
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary")
    parser.add_argument("--ngspice")
    parser.add_argument("--asap7", type=Path, help="also check a mixed capacitor loop")
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    control = os.environ.get("MIRCH_BDF_CONTROL", "local")

    def run(label, deck, status="ok", options=()):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "case.cir"
            path.write_text(deck)
            child = subprocess.run([args.binary, *options, path], capture_output=True, text=True, timeout=30)
        result = json.loads(child.stdout)
        if result["status"] != status or child.returncode != int(status != "ok"):
            raise AssertionError((label, result, child.stderr))
        if args.report:
            print(json.dumps({"case": label, **result}))
        if status == "failed":
            if result["error"]["code"] != "E_PROBE":
                raise AssertionError(result)
            return
        stats = result["stats"]
        if (stats["method"] != "lab-bdf5" or stats["control"] != control
                or not 0 <= stats["scaled_residual"] <= 1
                or not math.isfinite(stats["worst_backward_error"])):
            raise AssertionError((label, stats))
        return result["results"]

    def check(rows, key, target, budget):
        value = rows[key]["value"]
        if not abs(value-target) <= budget:
            raise AssertionError(f"{key} got {value:.17g}, expected {target:.17g} ± {budget}")

    # First trial h = 10 ps, ten times the time constant. No prior LTE history.
    rc = """V1 in 0 1
R1 in y 1k
Cy y 0 1f ic=0
.tran to=1u init=given
.measure d v(y) rise=1 level=.5
.measure end v(y) at=1u
"""
    result = run("rc", rc)
    check(result, "d", math.log(2)*1e-12, 1e-16)
    check(result, "end", 1, 1e-6)
    run("point_current", rc + ".measure flow i(V1) at=1u\n", "failed")

    # A 0.1 fA ramp between cancelling 1 A drives. The response after
    # the ramp is 0.1*(1 - exp(-t)*expm1(width)/width), with RC = 1 s.
    driven = """Iload 0 x 1
Isensor 0 x pwl(0 0 1m 1e-16)
Idummy x 0 1
R1 x 0 1e15
C1 x 0 1f
.tran to=10 maxstep=10m rtol=1e-6 atol=1e-9
.measure out v(x) at=10
.measure initial v(x) at=0
.measure trip v(x) rise=1 level=.05
"""
    factor = math.expm1(1e-3)/1e-3
    result = run("weak-drive", driven)
    check(result, "initial", 0, 0)
    check(result, "out", .1*(1-math.exp(-10)*factor), 1e-10)
    check(result, "trip", math.log(2*factor), 1e-7)

    # A full-ramp integral alone misses a pair of compensating errors.
    # Test the first 10 attoseconds after the ramp starts and after it ends.
    result = run("clipped", """Vin in 0 pwl(0 0 1n 0 2n 1 3n 1)
C1 in 0 1p
.tran to=3n
.measure q i(Vin) integral from=1n to=1.00000001n
.measure trail i(Vin) integral from=2n to=2.00000001n
.measure full i(Vin) integral
""")
    check(result, "q", -1e-20, 1e-27)
    check(result, "trail", 0, 1e-27)
    check(result, "full", -1e-12, 1e-24)

    # Integrating i(Vdd) must give -C*delta(Vdd), including after
    # a short ramp and over ten complete cycles of asymmetric slew.
    for label, wave, window, final in [
            ("hold", "pwl(0 0 1n 1)", "from=1n to=1m", 1),
            ("cycles", "pulse(0 1 1n 1n 100n 10u 100u)", "from=2n to=10u", 0)]:
        result = run(label, f"""Vdd vdd 0 {wave}
Cstore vdd 0 1p
.tran to=1m
.measure total i(Vdd) integral
.measure leakage i(Vdd) integral {window}
.measure final v(vdd) at=1m
""")
        check(result, "total", -final*1e-12, 1e-24)
        check(result, "leakage", 0, 1e-24)
        check(result, "final", final, 1e-12)

    # With zero BSIM4 gate conduction, the current integral equals
    # minus the gate charge change. Compare against the bias difference.
    gate_charge = 3.105959957722663e-15
    for label, fall, stop in [("gate-hold", "", "1m"), ("gate-cycle", " 2n 0", "2n")]:
        result = run(label, f"""Vin in 0 pwl(0 0 1n 1{fall})
Mn 0 in 0 0 nmod w=1u l=180n
.model nmod nmos (level=54 vth0=0.45 u0=0.05)
.tran to={stop}
.measure charge i(Vin) integral
.measure last i(Vin) integral from=1n to={stop}
""")
        check(result, "charge", 0 if fall else -gate_charge, 1e-25)
        check(result, "last", gate_charge if fall else 0, 1e-25)

    if args.asap7:
        # The unrelated compact inverter disables the slope projector.
        kit = args.asap7.resolve()
        result = run("mixed-loop", f""".include "{kit}/process.inc"
.include "{kit}/rvt/schematic/INVx1_ASAP7_75t_R.inc"
.temp 25
Vaux vaux 0 .7
Xg 0 vaux 0 y INVx1_ASAP7_75t_R
Cload y 0 2f
Vdd vdd 0 pwl(0 0 1n 1)
Cstore vdd 0 1p
.tran to=1m
.measure leakage i(Vdd) integral from=1n to=1m
.measure total i(Vdd) integral
""", options=("--osdi", kit / "process.osdi"))
        check(result, "leakage", 0, 1e-24)
        check(result, "total", -1e-12, 1e-24)

    # Same independent targets and budgets as tests/transient/check.py.
    base = Path("bench/analog")
    for name, high, low in [("latch", "0.500000001", "0.499999999"), ("common", "1n", "-1n")]:
        deck = (base / f"{name}.cir").read_text()
        flipped = deck.replace("v(a,b)", "v(b,a)").replace("ic="+high, "ic=tmp")
        flipped = flipped.replace("ic="+low, "ic="+high).replace("ic=tmp", "ic="+low)
        for polarity, trial in [(1, deck), (-1, flipped)]:
            result = run(name+str(polarity), trial)
            check(result, "edge", math.log(.1 / 2e-9)*1e-9, 1e-12)
            target = 2e-9*math.exp(20) if name == "common" else 1
            check(result, "last", target, 1e-4)
            if name == "common":
                check(result, "a", 1+polarity*target/2, 5e-5)
                check(result, "b", 1-polarity*target/2, 5e-5)
        if name == "latch":
            zero = deck.replace(high, "0.5").replace(low, "0.5")
            result = run("balanced", zero, "incomplete")
            if result["edge"]["status"] != "no_crossing_in_window":
                raise AssertionError(result)
            check(result, "last", 0, 0)
            # Zero initial derivative. Ramp to a peak drive then back
            # down, forcing a restart while the solution grows rapidly.
            start = zero.partition(".tran")[0]
            peak = 1e-6*(math.expm1(6)-6)/6
            end = 1e-6*(math.expm1(12)-12)/6 - 2*peak
            for pins, sign in [("b a", 1), ("a b", -1)]:
                for controls, budget in [("", 2e-6), (" rtol=1e-6", 2e-7)]:
                    driven = start + f"""Idrive {pins} pwl(0 0 6n .5n 12n 0)
.tran to=12n init=given{controls}
.measure kink v(a,b) at=6n
.measure last v(a,b) at=12n
"""
                    result = run(f"ramp{sign}{controls}", driven)
                    check(result, "kink", sign*peak, budget/500)
                    check(result, "last", sign*end, budget)
    result = run("skew", (base / "skew.cir").read_text())
    check(result, "last", 1+2e-9*math.exp(20), 1e-4)
    check(result, "b", 2-1e-9*math.exp(20), 1e-4)
    check(result, "edge", 19.39565061878e-9, 1e-12)

    if args.ngspice:
        ring = runpy.run_path("tests/transient/ring.py")
        engine = str(Path(args.ngspice).resolve()) if "/" in args.ngspice else args.ngspice
        target = ring["reference"](engine, "20f")
        if args.report:
            print(json.dumps({"case": "gear", "target": target}))
        source = ring["DECK"].read_text()
        fine = source.replace("rtol=1e-4 atol=1e-7", "rtol=1e-5 atol=1e-8")
        if fine == source:
            raise AssertionError("Ring controls changed, check refined deck")
        for label, deck in [("ring", source), ("fine", fine)]:
            result = run(label, deck)
            for key, limit in ring["LIMITS"].items():
                check(result, key, target[key], limit)


if __name__ == "__main__":
    main()
