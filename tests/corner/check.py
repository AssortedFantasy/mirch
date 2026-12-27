"""One-sided limits of passive networks at continuous source slope changes."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

EXE = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()


def check(deck, exact, missing=(), trace=False, tolerance=1e-8, uncertain=None,
          abs_tol=1e-19, quadratures=None):
    for flags in ([], ["--generic"]):
        with tempfile.TemporaryDirectory() as scratch:
            output = Path(scratch)/"jump.csv"
            if trace and flags:
                flags += ["--trace", output]
            run = subprocess.run([EXE, *flags, "-"], capture_output=True, text=True, input=deck)
            data = json.loads(run.stdout)
            if run.returncode != int(bool(missing or uncertain)) or data["solve"] != "ok":
                raise AssertionError(f"{deck}\n{run.stderr}\n{run.stdout}")
            for name, goal in exact.items():
                answer = data["results"][name]
                if answer["status"] != "ok" or not math.isclose(answer["value"], goal,
                                                                 rel_tol=tolerance, abs_tol=abs_tol):
                    raise AssertionError(f"{deck}\n{name} expected {goal}, got {answer}")
            if quadratures is not None and data["stats"].get("jump_quadratures") != quadratures:
                raise AssertionError(f"Wrong jump quadrature counts: {data['stats']}")
            for name in missing:
                if data["results"][name]["status"] != "no_crossing_in_window":
                    raise AssertionError(f"{name} is a fictitious crossing: {data['results'][name]}")
            for key, status in (uncertain or {}).items():
                answer = data["results"][key]
                if answer["status"] != status or "value" in answer:
                    raise AssertionError(f"{key} should be {status} without a value, got {answer}")
            if output.exists():
                with output.open() as stream:
                    rows = [(float(row["time"]), float(row["v(rail)"])) for row in csv.DictReader(stream)]
                if any(t >= u for (t,_), (u,_) in zip(rows, rows[1:])):
                    raise AssertionError("non-increasing trace times")
                left, right = dict(rows)[.001], dict(rows)[math.nextafter(.001, math.inf)]
                if left != 0 or not math.isclose(right, .001, rel_tol=1e-10):
                    raise AssertionError(f"lost one-sided limit in trace {left}, {right}")


def inductor():
    # v = L di/dt. At launch + 1 ps it is already 1 mV. Joining the
    # endpoints with a line used to invent a crossing late in the ramp.
    check("""I1 0 rail pwl(0 0 1m 0 1.1m 1 2m 1)
L1 rail 0 100n
.tran to=2m
.measure left v(rail) at=1m
.measure after v(rail) at=1.000000001m
.measure before v(rail) max to=1m
.measure rise v(rail) rise=1 level=500u
.measure fall v(rail) fall=1 level=500u
.measure false v(rail) rise=1 level=500u from=1.000000001m
.measure flux v(rail) integral
""", dict(left=0, after=.001, before=0, rise=.001, fall=.0011, flux=1e-7), ["false"], True)

    # KCL between two floating terminals. Both RL paths have the same
    # L/R, so the parallel equivalent is 1 uH and 1 ohm.
    check("""I1 lo hi pulse(0 1m 1u 1u 1u 1u 4u)
L1 hi a 2u
R1 a lo 2
R2 hi b 2
L2 b lo 2u
Rb lo 0 5
.tran to=7u
.measure first v(hi,lo) at=1.000001u
.measure peak v(hi,lo) max
.measure again v(hi,lo) rise=2 level=500u
.measure post v(hi,lo) at=2.000001u
""", dict(first=.001000001, peak=.002, again=5e-6, post=.001))


def capacitor():
    # Two series capacitors have 1 pF equivalent. The current entering
    # the source is negative during a positive ramp.
    check("""Vin hi 0 pwl(0 0 1n 0 2n 1 3n 1 4n 0)
C1 hi mid 2p
C2 mid 0 2p
.tran to=5n init=given
.measure current i(Vin) at=1.000001n
.measure reversal i(Vin) at=3.000001n
.measure absorbed i(Vin) integral from=1n to=2n
.measure charge i(Vin) integral
.measure late i(Vin) fall=1 level=-500u from=1.000001n
""", dict(current=-.001, reversal=.001, absorbed=-1e-12, charge=0), ["late"])

    # With an immediate ramp, given IC initialization already computes
    # the right-limit source current. Do not add the jump a second time.
    for init in ("op", "given"):
        check(f"""V1 src 0 pwl(0 0 1n 1)
C1 src 0 1p
.tran to=2n init={init}
.measure start i(V1) at=0
.measure instant i(V1) at=1e-16
.measure area i(V1) integral
""", dict(start=0 if init=="op" else -.001, instant=-.001, area=-1e-12))


def mixed():
    # Grounded drain and source eliminate channel current. The two MOS
    # gate capacitors present exactly 1 pF to the source.
    check("""Vin src 0 pwl(0 0 1n 0 2n 1 3n 1)
M1 0 src 0 0 n w=1u l=180n
.model n nmos (level=1 vto=.45 kp=200u cgs=.6p cgd=.4p)
.tran to=3n
.measure launch i(Vin) at=1.00000001n
.measure drop i(Vin) fall=1 level=-500u
.measure absorbed i(Vin) integral
""", dict(launch=-.001, drop=1e-9, absorbed=-1e-12))

    # The diode across a fixed bias is internal to an equipotential
    # island. Adding it cannot smooth the inductor voltage.
    check("""I1 0 rail pwl(0 0 1m 0 1.1m 1 2m 1)
L1 rail base 100n
Voff base 0 0
D1 base 0 rect
.model rect d (is=1e-14)
.tran to=2m
.measure launch v(rail) at=1.000000001m
""", dict(launch=.001))


def unsupported():
    # An ideal dependent voltage source driving C is outside the exact
    # jump graph. Its current has a jump while its voltage is continuous.
    check("""Vin src 0 pwl(0 0 1n 0 2n 1 3n 1)
E1 out 0 src 0 2
C1 out 0 .5p
.tran to=3n
.measure launch i(E1) at=1.00000001n
.measure drop i(E1) fall=1 level=-.5m
.measure clipped i(E1) fall=1 level=-.5m from=1.00000001n
.measure absent i(E1) fall=1 level=-.5m from=1.05n
.measure left i(E1) at=1n
.measure later i(E1) at=1.5n
.measure voltage v(out) at=1.00000001n
""", dict(left=0, later=-.001, voltage=2e-8), ["absent"], tolerance=1e-7,
          uncertain=dict(launch="unresolved_jump", drop="uncertain_crossing",
                         clipped="uncertain_crossing"))


def clipped_windows():
    # These dependent sources prevent exact corner projection. Inside
    # the ramp the waveforms still follow i = -C dv/dt and v = L di/dt.
    capacitor = """Vin src 0 pwl(0 0 1n 0 2n 1 3n 1)
E1 out 0 src 0 2
C1 out 0 .5p"""
    inductor = """I1 0 x pwl(0 0 1n 0 2n 1m 3n 1m)
L1 x 0 1n
E1 y 0 x 0 1"""
    for circuit, signal, level in [(capacitor, "i(E1)", -.001),
                                   (inductor, "v(y)", .001),
                                   (inductor, "v(0,y)", -.001)]:
        extreme = "max" if level > 0 else "min"
        edge = 1.00000001e-9
        deck = f"""{circuit}
.tran to=3n
.measure peak {signal} {extreme} from=1n to={edge}
.measure local {signal} integral from=1n to={edge}
.measure whole {signal} integral
.measure later {signal} at=1.5n
"""
        exact = dict(peak=level, local=level*(edge-1e-9), whole=level*1e-9, later=level)
        counts = dict(local=1, whole=2)
        check(deck, exact, abs_tol=0, quadratures=counts)
        check(deck+f".measure launch {signal} at={edge}\n", dict(exact, launch=level),
              abs_tol=0, quadratures=counts)
        # A window's left endpoint must be sampled even if the first
        # right-hand value is the only extremum of interest.
        check(f"""{circuit}
.tran to=3n
.measure tail {signal} integral from={edge} to=2n
.measure point {signal} {extreme} from={edge} to={edge}
""", dict(tail=level*(2e-9-edge), point=level), abs_tol=0)

    # The difference between rounded source currents cannot resolve the
    # slope one tick past this biased corner. Retain independent answers.
    biased = inductor.replace("0 0 1n 0 2n 1m 3n 1m", "0 1m 1n 1m 2n 2m 3n 2m")
    tick = math.nextafter(1e-9, math.inf)
    check(f"""{biased}
.tran to=3n
.measure peak v(y) max from=1n to={tick}
.measure local v(y) integral from=1n to={tick}
.measure whole v(y) integral
.measure later v(y) at=1.5n
""", dict(whole=1e-12, later=.001), abs_tol=0, quadratures=dict(whole=2),
          uncertain=dict(peak="unresolved_jump", local="unresolved_jump"))

    # An affine voltage drive has a known slope. A dependent source
    # still sees its rounded absolute potential when the solver resumes.
    biased = capacitor.replace("0 0 1n 0 2n 1 3n 1", "0 1 1n 1 2n 2 3n 2")
    tick = 1e-9 + 10*math.ulp(1e-9)
    check(f"""{biased}
.tran to=3n rtol=1e-8
.measure peak i(E1) min from=1n to={tick}
.measure local i(E1) integral from=1n to={tick}
.measure whole i(E1) integral
.measure later i(E1) at=1.5n
""", dict(whole=-1e-12, later=-.001), abs_tol=0, quadratures=dict(whole=2),
          uncertain=dict(peak="unresolved_jump", local="unresolved_jump"))


def small_jump():
    # E1 prevents exact corner projection. L di/dt is 1.43 nV, giving
    # the same 1.042 scaled defect on every attempted step until the
    # short-interval test can identify the algebraic jump.
    for tol in ("1e-6", "1e-10"):
        check(f"""I1 0 x pwl(0 0 1n 0 2n 1u 3n 1u)
L1 x 0 1.43p
E1 y 0 x 0 1
.tran to=3n rtol={tol} atol=2n
.measure during v(y) at=1.5n
.measure after v(y) at=2.5n
.measure rise v(x) rise=1 level=.7n
""", dict(during=1.43e-9, after=0), uncertain=dict(rise="uncertain_crossing"))


def continuous():
    # A parallel resistor prevents an inductive cutset. The response is
    # 1 mV * (1 - exp(-t/10ns)), continuous even at the source corner.
    check("""I1 0 rail pwl(0 0 1u 0 2u 1m)
R1 rail 0 100
L1 rail 0 1u
.tran to=2u maxstep=20p rtol=1e-6 atol=1e-12
.measure near v(rail) at=1.01u
.measure early v(rail) rise=1 level=500u to=1.001u
""", dict(near=.001*(1-math.exp(-1))), ["early"], tolerance=1e-6)


if __name__ == "__main__":
    inductor()
    capacitor()
    mixed()
    unsupported()
    clipped_windows()
    continuous()
    small_jump()
