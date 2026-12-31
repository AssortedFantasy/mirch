"""One-sided limits of passive and feedback networks at continuous source slope changes."""
import cmath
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


def controlled_voltage():
    # A reversed declaration order and floating output exercise both
    # control terminals. The ramp's slope doubles through the cascade.
    check("""Vin src 0 pwl(0 0 1n 0 2n 1 3n 1)
E2 out ref ref tap -4
E1 tap ref src 0 .5
Vref ref 0 2
C1 out ref .5p
.tran to=3n
.measure left i(E2) at=1n
.measure launch i(E2) at=1.00000001n
.measure reversal i(C1) at=2n
.measure after i(C1) at=2.00000001n
.measure drop i(E2) fall=1 level=-.5m
.measure clipped i(E2) fall=1 level=-.5m from=1.00000001n
.measure charge i(E2) integral
""", dict(left=0, launch=-.001, reversal=.001, after=0, drop=1e-9, charge=-1e-12),
          ["clipped"], abs_tol=1e-18)

    # At a quiet source's unrelated breakpoint, the sinusoidal
    # derivative must remain continuous and equal to 2*C*omega*cos(wt).
    check("""V1 drive 0 sin(0 1 1G)
E1 x 0 drive 0 2
C1 x 0 1p
Vquiet q 0 pwl(0 0 .25n 0 .5n 0 1n 0)
.tran to=1n
.measure quarter i(E1) at=.25n
.measure half i(E1) at=.5n
.measure cap i(C1) at=.5n
.measure peak i(E1) max
.measure charge i(E1) integral
""", dict(quarter=0, half=4e-3*math.pi, cap=-4e-3*math.pi, peak=4e-3*math.pi,
          charge=0), abs_tol=2e-17)


def orbit(deck, warmup, signal, start, period="10u"):
    result = subprocess.run([EXE, "pss", "-", "--period", period, "--warmup", warmup],
                            capture_output=True, text=True, input=deck, timeout=10)
    row = json.loads(result.stdout)
    assert not result.returncode and row["status"] == "ok", (deck, row)
    assert max(row["scaled_residual"], row["scaled_correction"]) <= 1, row
    state = row["states"][signal]
    for key in ("start", "end"):
        assert math.isclose(state[key], start, rel_tol=3e-6), (deck, state, start)
    return row["states"]


def sinusoidal_constraints():
    # A peak-to-peak voltage alone cannot detect a bad displacement
    # current or the wrong sign of a differentiated winding current.
    sine = "V1 in 0 sin(0 1 100k)\n"
    sense = "R1 in tap 100\nVs tap 0 0\n"
    divider = "R1 in tap 100\nRb tap 0 100\n"
    omega = math.tau * 100e3

    for control, law, gain in ((divider, "E1 out 0 tap 0 2", 1),
                               (sense, "H1 out 0 Vs 200", 2),
                               ("", "B1 out 0 V=2*v(in)", 2)):
        source = f"i({law[:2]})"
        deck = sine + control + law + f"""
R2 out 0 100
C2 out 0 1n
.tran to=50u
.measure vpp pp v(out) from=30u to=50u
.measure supply {source} at=50u
.measure stored i(C2) at=50u
.measure peak {source} at=42.5u
"""
        displacement = gain * omega * 1e-9
        for method in ("auto", "bdf", "trap"):
            check(deck.replace(".tran", f".tran method={method}"),
                  dict(vpp=2*gain, supply=-displacement, stored=displacement, peak=-gain/100),
                  tolerance=1e-5)
        orbit(deck, "20u", source, -displacement)

    for drivers in (sine + "G1 0 out in 0 10m", sine + sense + "F1 0 out Vs 1",
                    sine + "B1 0 out I=10m*v(in)", "I1 0 out sin(0 10m 100k)"):
        deck = drivers + """
L1 out 0 1m
.tran to=50u
.measure vpp pp v(out) from=30u to=50u
.measure launch v(out) at=1f
.measure reverse v(out) at=45u
.measure peak i(L1) at=42.5u
"""
        voltage = omega * .01 * .001
        for method in ("auto", "bdf", "trap"):
            check(deck.replace(".tran", f".tran method={method}"),
                  dict(vpp=2*voltage, launch=voltage, reverse=-voltage, peak=.01),
                  tolerance=1e-5)
        orbit(deck, "20u", "out", voltage)

    # Branch incidence cancels within a floating capacitor component.
    orbit(sine + divider + """E1 out ref tap 0 2
C2 out ref 1n
R2 ref 0 100
.tran to=50u
""", "0", "i(E1)", -omega*1e-9)

    # Neither voltage branch closes the loop alone. The series sensor
    # must follow i(C1) with either orientation, independent of C2.
    for extra, sensor, sign in (("C2 in 0 1p", "Vs out p 0", 1), ("", "Vs p out 0", -1)):
        series_sensor = sine + f"""E1 out 0 in 0 2
{sensor}
C1 p 0 1n
R2 in l 100
L1 l 0 1m
{extra}
.tran to=10u
.measure launch i(Vs) at=1f
.measure driver i(E1) at=10u
"""
        current = 2e-9*omega
        for method in ("auto", "sdirk2", "bdf", "trap"):
            check(series_sensor.replace(".tran", f".tran method={method}"),
                  dict(launch=sign*current, driver=-current), tolerance=1e-10)
        orbit(series_sensor, "0", "i(Vs)", sign*current)

    # A second differentiation would be needed to recover i(H1).
    result = subprocess.run([EXE, "-"], capture_output=True, text=True, input=sine + """C1 in 0 1n
H1 out 0 V1 100
C2 out 0 1n
.tran to=50u
.measure peak i(H1) max
""")
    error = json.loads(result.stdout)["error"]
    assert result.returncode and error["code"] == "E_SINGULAR", result
    assert "second derivative" in error["message"], error

    # A series resistor translates with the coil. Its 1 V peak drop
    # is in quadrature with the coil voltage. Include a C,V loop too.
    series = sine + """C1 in 0 1n
G1 0 out in 0 10m
R1 out tap 100
L1 tap 0 1m
.tran to=10u
.measure total pp v(out)
.measure coil pp v(tap)
.measure drop v(out,tap) at=2.5u
"""
    for method in ("auto", "bdf", "trap"):
        check(series.replace(".tran", f".tran method={method}"),
              dict(total=2*math.hypot(1, math.tau), coil=2*math.tau, drop=1), tolerance=1e-5)
    orbit(series, "0", "out", math.tau)

    # At wRC = 1 the filtered control has sine phasor (1-j)/2.
    # A current driving a winding shunted by R = wL gives the same
    # voltage response. Only the unshunted node is algebraic.
    states = orbit(sine + """R1 in tap 100
C1 tap 0 15.9154943091895n
G1 0 out tap 0 10m
L1 out 0 1m
G2 0 loaded in 0 10m
L2 loaded 0 1m
R2 loaded 0 628.3185307179587
.tran to=50u
""", "0", "out", math.pi)
    for node in ("out", "loaded"):
        assert math.isclose(states[node]["start"], math.pi, rel_tol=3e-6), states
        assert math.isclose(states[node]["max"], math.sqrt(2)*math.pi, rel_tol=1e-5), states


def coupled_drive():
    # i1 = .01*sin(wt). With secondary load R and winding dot at the
    # measured terminal, i2 = -v2/R, so (1 + L2/R d/dt)v2 = M di1/dt.
    # At launch v2 is zero, hence v1 sees the leakage L1 - M^2/L2.
    voltage = "V1 in 0 sin(0 1 100k)\n"
    omega = math.tau*1e5
    tau = .004/100
    for driver, k in ((voltage+"G1 0 a in 0 10m", .8),
                      (voltage+"B1 0 a I=10m*v(in)", -.6),
                      (voltage+"R1 in 0 100\nF1 a 0 V1 1", .8),
                      ("I1 0 a sin(0 10m 100k)", .8)):
        mutual = k*math.sqrt(.001*.004)
        secondary = 1j*omega*.01*mutual/(1+1j*omega*tau)
        primary = 1j*omega*(.01*.001-mutual*secondary/100)
        deck = driver + f"""
L1 a 0 1m
L2 b 0 4m
K1 L1 L2 {k}
R2 b 0 100
.tran to=50u
.measure launch v(a) at=1f
.measure signed v(b) at=42.5u
.measure last v(a) at=50u
"""
        exact = dict(launch=.01*omega*.001*(1-k*k),
                     signed=secondary.real-secondary.imag*math.exp(-42.5e-6/tau),
                     last=primary.imag-mutual/.004*secondary.imag*math.exp(-50e-6/tau))
        for method in ("auto", "sdirk2", "bdf", "trap"):
            check(deck.replace(".tran", f".tran method={method}"), exact, tolerance=2e-5)
        states = orbit(deck, "0" if k < 0 else "20u", "a", primary.imag)
        for end in ("start", "end"):
            assert math.isclose(states["b"][end], secondary.imag, rel_tol=3e-6), states


def differentiator():
    # H(s) = -A Rf C s / ((1+A)(1+tau s)). The finite gain leaves a
    # real pole even without Rin. The homogeneous term cancels H at t=0.
    def circuit(rin, gain=1e5, rf=1e4, freq=1e4, delay=0, theta=0, phase=0):
        tau = (rin+rf/(gain+1))*1e-9
        s = complex(-theta, math.tau*freq)
        h = -gain*rf*1e-9*s/(1+gain)/(1+tau*s)*cmath.exp(1j*math.radians(phase))

        def expected(t):
            return (h*(cmath.exp(s*t)-math.exp(-t/tau))).imag

        drive = f"V1 in 0 sin(0 1 {freq} {delay} {theta} {phase})\n"
        if rin:
            drive += f"Rin in x {rin}\n"
        cap = "x" if rin else "in"
        pins = f"inv {cap}" if delay else f"{cap} inv"
        deck = drive+f"""C1 {pins} 1n
Rf inv out {rf}
E1 out 0 0 inv {gain}
.tran to={delay+2/freq} maxsteps=30000
.measure launch v(out) at={delay+tau}
.measure mid v(out) at={delay+.4/freq}
.measure end v(out) at={delay+2/freq}
"""
        exact = dict(launch=expected(tau), mid=expected(.4/freq), end=expected(2/freq))
        for method in ("auto", "sdirk2", "bdf", "trap"):
            check(deck.replace(".tran", f".tran method={method}"), exact, tolerance=2e-5)
        if not delay:
            orbit(deck, "200u" if rin else "0", "out", h.imag, period="100u")
        if rin == 100:
            # Swap the voltage source and series lead for a Norton drive.
            check(deck.replace(drive, "I1 0 x sin(0 10m 10k)\nRs x 0 100\n"),
                  exact, tolerance=2e-5)

    for rin in (0, 10, 100, 1000):
        circuit(rin)
    circuit(40, gain=5e4, rf=2000, freq=25000, delay=2e-6, theta=8000, phase=30)


def controlled_winding():
    source = "V1 in 0 sin(0 1 100k)\n"
    series = source + """G1 0 out in 0 10m
R1 out tap 100
L1 tap 0 1m
R2 mon 0 1k
"""
    # The series drop is continuous even as both ends jump by 2*pi V.
    # With a lost jump, interpolating the first step once gave 63 mV.
    for monitor in ("E2 mon 0 out tap 1", "G2 0 mon out tap 1m",
                    "B2 mon 0 V=v(out,tap)", "B2 0 mon I=1m*v(out,tap)"):
        for method in ("auto", "bdf", "trap"):
            check(series + monitor + f"""
.tran to=100n method={method}
.measure launch v(tap) at=1f
.measure sensed v(mon) at=100n
""", dict(launch=math.tau, sensed=math.sin(math.tau*.01)))

    # An absolute monitor has to jump too. A rigid shift alone cannot
    # project the affected controls. Never draw a chord to the first step.
    for monitor in ("E2 mon 0 tap 0 1", "B2 mon 0 V=v(tap)"):
        result = subprocess.run([EXE, "-"], capture_output=True, text=True,
                                input=series + monitor + """
.tran to=100n
.measure launch v(tap) at=1f
""")
        error = json.loads(result.stdout)["error"]
        assert result.returncode and error["code"] == "E_SINGULAR", result
        assert "coupled algebraic jumps" in error["message"], error

    winding = """G1 0 l in 0 10m
L1 l 0 1m
.tran to=100n
.measure launch v(l) at=1f
.measure rise v(l) rise=1 level=3
.measure flux v(l) integral to=10f
"""
    for drive in ("pwl(0 0 1u 1)", "pulse(0 1 0 1u 1u 2u 5u)"):
        check(f"V1 in 0 {drive}\n" + winding, dict(launch=10, rise=0, flux=1e-13))

    # A remote diode excludes the affine projection. Flag the ambiguous
    # samples, while the accepted stages still give the transferred flux.
    check(source + "D1 in 0 m\n.model m d(is=1f)\n" + winding,
          dict(flux=math.tau*1e-14), uncertain=dict(launch="unresolved_jump", rise="uncertain_crossing"))


def unsupported():
    # The input across a resistor has no known derivative in the
    # capacitor graph. Keep the unresolved interval local to the probe.
    check("""Vin src 0 pwl(0 0 1n 0 2n 1 3n 1)
Rtap src tap 1k
E1 out 0 tap 0 2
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
    # Both storage types have a projection with E1. With a resistive
    # control tap the capacitor loop still needs fallback quadrature.
    held = """Vin src 0 pwl(0 0 1n 0 2n 1 3n 1)
E1 out 0 src 0 2
C1 out 0 .5p"""
    capacitor = held.replace("E1 out 0 src", "Rtap src tap 1k\nE1 out 0 tap")
    inductor = """I1 0 x pwl(0 0 1n 0 2n 1m 3n 1m)
L1 x 0 1n
E1 y 0 x 0 1"""
    for circuit, signal, level in [(held, "i(E1)", -.001),
                                   (capacitor, "i(E1)", -.001),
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
        counts = dict(local=1, whole=2) if circuit == capacitor else None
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
    # slope one tick past this biased corner. Use the known source slope.
    biased = inductor.replace("0 0 1n 0 2n 1m 3n 1m", "0 1m 1n 1m 2n 2m 3n 2m")
    tick = math.nextafter(1e-9, math.inf)
    check(f"""{biased}
.tran to=3n
.measure peak v(y) max from=1n to={tick}
.measure local v(y) integral from=1n to={tick}
.measure whole v(y) integral
.measure later v(y) at=1.5n
""", dict(whole=1e-12, later=.001, peak=.001, local=.001*(tick-1e-9)), abs_tol=0)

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
    # L di/dt is only 1.43 nV. A jump smaller than the absolute
    # interpolation tolerance still has a well-defined crossing time.
    for tol in ("1e-6", "1e-10"):
        check(f"""I1 0 x pwl(0 0 1n 0 2n 1u 3n 1u)
L1 x 0 1.43p
E1 y 0 x 0 1
.tran to=3n rtol={tol} atol=2n
.measure during v(y) at=1.5n
.measure after v(y) at=2.5n
.measure rise v(x) rise=1 level=.7n
""", dict(during=1.43e-9, after=0, rise=1e-9))


def feedback():
    # A buck filter biased at 0.3 A. At the corner the switch and
    # capacitor stay fixed. Both inductors share the change in di/dt.
    # The error amplifier moves both sides of Clead, changing the
    # nonlinear clamp current even though its stored voltage is fixed.
    drop = 1.2 / 100e-9 / (1/.35e-9 + 1/4.7e-6)
    feed = 14*drop
    amp = -(feed/1e4 + 1e-6*math.expm1(feed/(1.380649e-23/1.602176634e-19*300.15)))
    tick = math.nextafter(65e-6, math.inf)
    for load in ("pwl(0 .3 65u .3 65.1u 1.5)", "pulse(.3 1.5 65u 100n 100n 1u 2u)"):
        check(f"""Vin supply 0 3.3
L1 supply mid 4.7u
Rdcr mid out .038
Lesl out pad .35n
Resr pad cap .004
Cout cap 0 31u
Iload out 0 {load}
Vref ref 0 3.2886
Eamp error 0 ref out 14
Clead error sum 330p
Rsum sum 0 10k
D1 sum 0 clamp
.model clamp d (is=1e-6)
.tran to=65.2u rtol=1e-6 atol=1e-9
.measure before v(out) at=65u
.measure after v(out) at={tick}
.measure feed v(sum) at={tick}
.measure iamp i(Eamp) at={tick}
.measure held v(error,sum) at={tick}
.measure trip v(out) fall=1 level=3.286
.measure settled v(out) settled lower=3 upper=3.286
.measure false v(out) fall=1 level=3.286 from={tick} to=65.1u
""", dict(before=3.2886, after=3.2886-drop, feed=feed, iamp=amp, held=0,
          trip=65e-6, settled=65e-6), ["false"], tolerance=1e-10, abs_tol=1e-14)

    # Directly forcing the voltage on a grounded capacitor to jump
    # would require an impulse. Never turn it into a finite meter value.
    run = subprocess.run([EXE, "--generic", "-"], capture_output=True, text=True, input="""I1 0 x pwl(0 0 1u 1u)
L1 x 0 1m
E1 out 0 x 0 1
C1 out 0 1n
.tran to=1u
.measure early v(out) at=1f
""")
    data = json.loads(run.stdout)
    message = data["error"]["message"]
    assert run.returncode == 1 and data["error"]["code"] == "E_SINGULAR", data
    assert all(word in message for word in ("cutset", "I1", "capacitor")), message


def adjacent():
    # A second source places a real breakpoint one clock tick later.
    # Iload has moved by far less than an ulp of its 1 A bias, but its
    # slope already imposes a 10 uV voltage across L1.
    tick = math.nextafter(1e-6, math.inf)
    for extra in ("", "E1 out 0 x 0 2\nR1 out marker 100k"):
        check(f"""Iload 0 x pwl(0 1 1u 1 2u 1.01)
L1 x 0 1n
Vtick marker 0 pwl(0 0 {tick} 1)
{extra}
.tran to=2u
.measure amplitude v(x) at={tick}
.measure first v(x) rise=1 level=5u
""", dict(amplitude=1e-5, first=1e-6))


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


def shunted_winding():
    # The 1 as time constant is still over 600,000 clock ticks at the
    # 10 ns corner. A completed run can miss both continuous transients.
    after = 1e-8 + 1e-18
    for method in ("auto", "sdirk2", "bdf", "trap"):
        for source, shunt, bias, sign in (
            ("I1 0 x pwl(0 0 10n 1m)", "R1 x 0 1e12", 0, 1),
            ("I1 x 0 pwl(0 1 10n 1.001)", "R1 x y 5e11\nR2 y 0 5e11", -1, -1),
            # The same 1 mA ramp must survive opposing current drives.
            ("I2 0 x pwl(0 0 10n 1e14)\nI1 0 x pwl(0 0 10n 1m)\nI3 x 0 pwl(0 0 10n 1e14)",
             "R1 x 0 1e12", 0, 1),
        ):
            check(f"""{source}
L1 x 0 1u ic={bias}
{shunt}
.tran to=100n init=given method={method}
.measure start v(x) at=1e-18
.measure corner v(x) at=10n
.measure decay v(x) at={after}
.measure done v(x) at=100n
.measure final i(L1) at=100n
""", dict(start=-sign*.1*math.expm1(-1), corner=sign*.1,
          decay=sign*.1*math.exp(-(after-1e-8)/1e-18), done=0,
          final=bias+sign*.001), tolerance=3e-5, abs_tol=1e-10)


if __name__ == "__main__":
    inductor()
    capacitor()
    mixed()
    controlled_voltage()
    sinusoidal_constraints()
    coupled_drive()
    differentiator()
    controlled_winding()
    unsupported()
    clipped_windows()
    continuous()
    shunted_winding()
    small_jump()
    feedback()
    adjacent()
