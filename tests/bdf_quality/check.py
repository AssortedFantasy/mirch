"""Independent transient checks for current pulses, clipped charge and coupled modes.

Run python3 tests/bdf_quality/check.py out/mirch. Add --compact for BSIM4.
On bd46de5 the projected lab solver missed a complete 1.67 µA pulse,
reporting -1.39e-37 C where the square law gives -1.634 fC. The updated
solver recovered -1.63398 fC. A small endpoint residual alone cannot
bound error between samples. The DC gate oracle shares the device model.
"""
import argparse
import cmath
import json
import math
from pathlib import Path
import subprocess


def execute(binary, deck, *args, edits=()):
    child = subprocess.run([binary, *args, "-", *edits], input=deck, text=True,
                           capture_output=True, timeout=15)
    if child.returncode:
        raise AssertionError(f"{deck}\n{child.stderr}\n{child.stdout}")
    row = json.loads(child.stdout)
    if row["solve"] != "ok":
        raise AssertionError(row)
    return row


def solve(binary, deck, method="bdf"):
    row = execute(binary, deck.replace(".tran ", f".tran method={method} "))
    stats = row["stats"]
    if (stats["method"] != method or stats["control"] != "projected"
            or not 0 <= stats["scaled_residual"] <= 1):
        raise AssertionError(stats)
    return row


def check(row, key, target, budget, unit):
    result = row["results"][key]
    if result["status"] != "ok" or result["unit"] != unit:
        raise AssertionError((key, result))
    value = result["value"]
    if not abs(value-target) <= budget:
        raise AssertionError(f"{key} got {value:.17g}, expected {target:.17g} ± {budget:.3g} {unit}")


def sensed_rail(binary):
    # A ramp charges the 2 fF coupling capacitor through two series
    # resistors. After the ramp ends the remaining current decays as
    # exp(-t/tau). Check the contact itself as well as signed supply
    # charge over the full and clipped intervals.
    for feed, pins, sign in ((100e-6, "src rail", -1), (1e-6, "rail src", 1)):
        tau = (1000+feed)*2e-15
        total = .7*2e-15
        peak = total/10e-12*(-math.expm1(-10e-12/tau))
        clipped = total - peak*tau*math.exp(-2e-12/tau)
        for method in ("bdf", "trap", "sdirk2"):
            row = execute(binary, f"""Vdd src 0 .7
Rfeed {pins} {feed}
Rload swing target 1k
C1 rail target 2f
Vsig swing 0 pulse(0 .7 20p 10p 10p 200p 500p)
.tran to=150p maxstep=1p method={method} rtol=1e-6 atol=1e-9
.measure q i(Vdd) integral
.measure early i(Vdd) integral to=32p
.measure feed i(Rfeed) at=30p
""")
            check(row, "q", total, 5e-21, "C")
            check(row, "early", clipped, 5e-21, "C")
            check(row, "feed", sign*peak, 5e-10, "A")


def crossover(binary):
    # Vg and Vd are affine and their sum is constant. Both ramp endpoints
    # have zero drain current. The whole pulse fits in the last 1.96 ns.
    # For u = |Vd|/delta in [0,1] its size in units of beta*delta^2 is
    # (1-u)^2/2 above .5, u-1.5*u^2 below .5. Area = 1/12, peak = 1/6.
    beta, delta = .1, .01
    scale = beta*delta**2
    duration = 100e-9*delta/(.5+delta)
    start = 200e-9-duration*(1-math.sqrt(.2))
    end = 200e-9-duration*(1-math.sqrt(.4))/3
    for polarity, kind, extremum, enter, leave, bound in (
            (1, "nmos", "min", "fall", "rise", "lower"),
            (-1, "pmos", "max", "rise", "fall", "upper")):
        rail = polarity*(.5+delta)
        level = -polarity*scale/10
        deck = f"""Vd d 0 pwl(0 {rail} 100n {rail} 200n 0)
Vg g 0 pwl(0 0 100n 0 200n {rail})
M1 d g 0 0 sw w=100u l=1u
.model sw {kind} (vto={polarity*.5} kp=1m)
.tran to=200n
.measure q i(Vd) integral
"""
        # A charge-only request must not depend on asking for edges.
        target = -polarity*scale*duration/12
        check(solve(binary, deck), "q", target, 2e-18, "C")
        row = solve(binary, deck+f""".measure peak i(Vd) {extremum}
.measure width trig i(Vd) {enter}=1 level={level} targ i(Vd) {leave}=1 level={level}
.measure ready i(Vd) settled {bound}={level} from=100n
""")
        check(row, "q", target, 2e-18, "C")
        check(row, "peak", -polarity*scale/6, 2e-9, "A")
        check(row, "width.trig", start, 1e-12, "s")
        check(row, "width.targ", end, 1e-12, "s")
        check(row, "width", end-start, 1e-12, "s")
        check(row, "ready", end, 1e-12, "s")


def diode(binary):
    # Forced linear voltage, exponential current. Independent signed areas
    # through the diode and the opposite-facing ammeter across a clipped ramp.
    row = solve(binary, """Vdrive d 0 pwl(0 0 1n 0 2n .61)
D1 d 0 junction
.model junction d (is=1p n=1)
.tran to=2n
.measure rail i(Vdrive) integral from=1.82n to=1.97n
.measure clamp i(D1) integral from=1.82n to=1.97n
""")
    a = .61/(1.380649e-23*300.15/1.602176634e-19)
    area = 1e-21*((math.exp(.97*a)-math.exp(.82*a))/a - .15)
    check(row, "rail", -area, 1e-4*area, "C")
    check(row, "clamp", area, 1e-4*area, "C")


def scheduled_samples(binary):
    # A continuous measurement forces all dense samples. The point-only
    # path must retain the same brackets through corners and at stop.
    deck = """Vin in 0 pulse(0 1 1n 100p 100p 1n 3n)
R1 in out 1k
C1 out 0 1p
.tran to=6n
.measure end v(out) at=6n
.measure mid v(out) at=4.123n
.measure corner v(in) at=1.1n
.measure start v(in) at=0
"""
    for method in ("bdf", "trap"):
        points = solve(binary, deck, method)
        dense = solve(binary, deck+".measure mean v(out) avg\n", method)
        for key, item in points["results"].items():
            if (item != dense["results"][key] or
                    points["stats"]["sampling"][key] != dense["stats"]["sampling"][key]):
                raise AssertionError((key, points, dense))


    # The endpoint polynomial can be exact while linear interpolation
    # between two interior output samples misses by several microamps.
    for branch in ("B1 in 0 I=0.05*v(in)*v(in)*v(in)", "C1 in 0 Q=1n*x+0.5n*x*x*x ic=0"):
        for method in ("bdf", "trap"):
            row = solve(binary, f"""V1 in 0 PWL(0 0 100n 2)
{branch}
.tran to=100n init=given rtol=1e-9
.measure late i(V1) at=99n
.measure early i(V1) at=80.013n
.measure same i(V1) at=99n
""", method)
            for key, v in (("late", 1.98), ("early", 1.60026), ("same", 1.98)):
                expected = -.05*v**3 if branch.startswith("B") else -.02*(1+1.5*v*v)
                check(row, key, expected, 5e-10, "A")


def trap_latch(binary):
    # The initial differential is so small that the predictor defect
    # rounds to exactly zero on some steps. PI must still make progress.
    deck = (Path(__file__).resolve().parents[2] / "bench/analog/latch.cir").read_text()
    row = execute(binary, deck, edits=("tran.method=trap",))
    if row["stats"]["method"] != "trap":
        raise AssertionError(row["stats"])
    check(row, "edge", math.log(.1/2e-9)*1e-9, 1e-12, "s")
    check(row, "last", 1, 1e-4, "V")


def winding(binary):
    # L=1 uH, C=100 pF. Scale current by Z0=100 ohms, time by 10 ns.
    # The free LC state should land at exp(63j) with unit squared norm.
    deck = """C1 a 0 100p ic=1
L1 a 0 1u ic=0
.tran to=630n init=given rtol=1e-6
.measure v v(a) at=630n
.measure i i(L1) at=630n
.measure trough v(a) min
"""
    for method, order, energy, phase in (("bdf", 5, 8e-6, 8e-4),
                                          ("trap", 2, 1e-8, 2e-4)):
        row = execute(binary, deck, edits=(f"tran.method={method}",))
        stats = row["stats"]
        if (stats["method"] != method or stats["peak_order"] != order
                or stats["order_limit"] != order or not 0 <= stats["scaled_residual"] <= 1
                or bool(stats["order_drops"]) != (method == "bdf")):
            raise AssertionError(stats)
        x = row["results"]["v"]["value"]
        y = 100*row["results"]["i"]["value"]
        if not (abs(x*x+y*y-1) < energy and
                abs(math.remainder(math.atan2(y, x)-63, math.tau)) < phase):
            raise AssertionError((method, x, y))

    # A damped oscillation (zeta=1/2) and a stiff, overdamped case
    # with poles separated by nearly six decades should retain order 5.
    for resistance in ("100", "100k"):
        series = f"L1 a r 1u ic=0\nR1 r 0 {resistance}"
        row = solve(binary, deck.replace("L1 a 0 1u ic=0", series))
        stats = row["stats"]
        if stats["peak_order"] != 5 or stats["order_drops"]:
            raise AssertionError(stats)
        if resistance == "100":
            check(row, "trough", -math.exp(-math.pi/math.sqrt(3)), 3e-6, "V")
        else:
            fast = 500 + math.sqrt(500**2-1)
            slow = 1/fast
            tail = math.exp(-63*slow)/(fast-slow)
            check(row, "v", fast*tail, 1e-6, "V")
            check(row, "i", tail/100, 1e-10, "A")


def nonlinear_tank(binary):
    # Yocto V8-16. In units of V and Z*i, twice the initial energy is
    # x² + 3x⁴/4 + y² = 16 (nJ). Write x = 2 cos(theta) and use
    # dQ/dt = -i to remove the singularity at the turning point.
    z = math.sqrt(1000)

    def quarter(n):
        u = (math.cos((j+.5)*math.pi/(2*n))**2 for j in range(n))
        return math.sqrt(1e-15)*math.pi/(2*n)*math.fsum(
            (1+6*s)/math.sqrt(4+3*s) for s in u)

    period = 4*quarter(128)
    assert math.isclose(period, 4*quarter(64), rel_tol=1e-13)
    tank = """C1 n1 0 Q=1e-9*x+0.5e-9*x*x*x ic=2
L1 n1 0 1e-6 ic=0
"""
    # Dual circuit starts at peak current. Scale the cubic coefficient
    # by Z² and swap the two normalized states with one sign reversal.
    dual = f"""C1 n1 0 1n ic=0
L1 n1 0 Flux={{1u*(x+500*x*x*x)}} ic={2/z}
"""
    for network, probe in ((tank, "v(n1)"), (dual, "i(L1)")):
        row = solve(binary, network+f""".tran to=20u init=given rtol=1e-6
.measure v v(n1) at=20u
.measure i i(L1) at=20u
.measure late {probe} fall=62 level=0
""")
        check(row, "late", 61.25*period, 5e-4*period/math.tau, "s")
        v, i = (row["results"][key]["value"] for key in ("v", "i"))
        x, y = (v, z*i) if network == tank else (z*i, -v)
        energy = (x*x+.75*x**4+y*y)/16
        if not abs(energy-1) < 8e-6:
            raise AssertionError((probe, energy, row["stats"]))

    # A 10 kohm shunt removes energy. Account for the resistor heat.
    row = solve(binary, tank+"""R1 n1 0 10k
.tran to=5u init=given rtol=1e-6
.measure v v(n1) at=5u
.measure i i(L1) at=5u
.measure heat p(R1) integral
""")
    v, i, heat = (row["results"][key]["value"] for key in ("v", "i", "heat"))
    stored = .5e-9*(v*v+.75*v**4) + .5e-6*i*i
    if not (heat > 1e-9 and abs(stored+heat-8e-9) < 4e-14):
        raise AssertionError((stored, heat))

    # Exact driven orbit v = 2 sin(wt), i = -.1 cos(wt).
    # Q = (5 sin(wt) - sin(3wt)) nC, so dQ/dt + i = -.06 cos(3wt).
    w, stop = 2e7, 6.4e-6
    f = w/math.tau
    row = solve(binary, f"""C1 n1 0 c0=1n vc2=1.5 ic=0
L1 n1 0 1u ic=-.1
R1 n1 0 40
I1 0 n1 sin(0 .05 {f})
I3 n1 0 sin(0 .06 {3*f} 0 0 90)
.tran to={stop} init=given rtol=1e-6
.measure v v(n1) at={stop}
.measure i i(L1) at={stop}
.measure heat p(R1) integral
""")
    check(row, "v", 2*math.sin(w*stop), 2e-6, "V")
    check(row, "i", -.1*math.cos(w*stop), 1e-7, "A")
    check(row, "heat", .05*(stop-math.sin(2*w*stop)/(2*w)), 2e-12, "J")


def coupled(binary):
    # Equal windings. The two eigenmodes see L*(1+k) and L*(1-k).
    # A 30 mV imbalance rides on a 985 mV common oscillation. Changing
    # the dot sign and secondary IC together must reverse just winding 2.
    for sign, controls in ((1, "rtol=1e-6"), (-1, "rtol=1e-7 atol=1e-10")):
        row = solve(binary, f"""L1 a 0 1u ic=0
L2 b 0 1u ic=0
K1 L1 L2 {sign*.96}
C1 a 0 100p ic=1
C2 b 0 100p ic={sign*.97}
.tran to=250n init=given {controls} maxstep=10p
.measure a v(a) at=250n
.measure b v(b) at=250n
.measure ia i(L1) at=250n
.measure ib i(L2) at=250n
""" + (".measure late v(a,b) fall=20 level=0\n" if sign > 0 else ""))
        stats = row["stats"]
        if stats["peak_order"] != 5 or stats["order_limit"] != 5:
            raise AssertionError(stats)
        slow, fast = 25/1.4, 25/.2
        v = .985*math.cos(slow)
        w = .015*math.cos(fast)
        i = .01*.985*math.sin(slow)/1.4
        j = .01*.015*math.sin(fast)/.2
        check(row, "a", v+w, 100e-6, "V")
        check(row, "b", sign*(v-w), 100e-6, "V")
        check(row, "ia", i+j, 2e-6, "A")
        check(row, "ib", sign*(i-j), 2e-6, "A")
        if sign > 0:
            check(row, "late", 19.25*math.tau*2e-9, 5e-12, "s")


def switched_windings(binary):
    # The two equal but oppositely wound arms see the leakage inductance
    # L*(1-k). Both draw current through the switch's Thevenin resistance.
    # After ten cycles the capacitor voltage and winding current together
    # expose phase error and excess damping. The rail diode stays reverse
    # biased throughout, so this converter has an analytic RLC response.
    for k in (0, .98, .999):
        r = 1/(1/.025+1/1000)
        initial = 1000/(1000+1e10)
        u = r/.025
        inductance = 1e-6*(1-k)
        a = r/inductance
        w = math.sqrt(1/(inductance*1e-9)-a*a)
        theta = math.tau*10.125
        t = theta/w
        end = 1.5e-9+t
        row = solve(binary, f"""Vrail rail 0 1
Vclk clk 0 pwl(0 0 1n 0 2n 1)
S1 rail src clk 0 sw1
.model sw1 sw vt=.5 vh=0 ron=.025 roff=1e10
R1 src 0 1k
L1 src cap 1u
L2 cap2 src 1u
C2 cap2 0 1n
K1 L1 L2 {k}
D1 0 rail d
.model d d is=1p rs=.1 cjo=20p
C1 cap 0 1n
.tran to={end} maxstep=5n
.measure vc v(cap) at={end}
.measure primary i(L1) at={end}
.measure secondary i(L2) at={end}
""")
        gain = (u-initial)*math.exp(-a*t)
        v = u-gain*(math.cos(theta)+a/w*math.sin(theta))
        i = gain*math.sin(theta)/(inductance*w)
        check(row, "vc", v, 50e-6, "V")
        check(row, "primary", i, 12e-6, "A")
        check(row, "secondary", -i, 12e-6, "A")


def moving_channel(binary):
    # A 600 kS channel on a moving rail sees a triangular current.
    # C/g = 33 as, so lag at the steepest ramp is below 0.14 fA.
    # A single voltage ulp at 100 V instead costs 8.5 nA in KCL.
    for sign, model in ((1, "nmos"), (-1, "pmos")):
        deck = f"""Vrail b 0 pwl(0 100 2u 102)
Vg g b {sign*12}
I1 b d pwl(0 0 1u 2u 2u -2u)
C1 d b 20p
M1 d g b b sw w=4m l=1u
.model sw {model} level=1 vto={sign*2} kp=15
.tran to=2u maxsteps=500
.measure forward i(M1) at=1u
.measure backward i(M1) at=2u
"""
        for method in ("bdf", "trap"):
            row = solve(binary, deck, method)
            check(row, "forward", 2e-6, 5e-12, "A")
            check(row, "backward", -2e-6, 5e-12, "A")


def floating_drive(binary):
    # Opposite windings and symmetric drive excite L*(1-k). Both MOS
    # channels stay saturated when on, supplying I*(t/tr)^2 on the ramp
    # and I thereafter. Convolve its derivative with the parallel RLC
    # step response exp(-a*t)*sin(w*t)/(C*w). Recover i(L1) by KCL.
    r, c, k, current = 2e4, 1e-9, .98, .1
    a = 1/(2*r*c)
    w = math.sqrt(1/(1e-6*(1-k)*c)-a*a)
    p = complex(-a, w)
    tr, end = 1/w, math.tau*200.125/w
    z = 2*(cmath.exp(p*end)-(1+p*tr)*cmath.exp(p*(end-tr)))/(p*tr)**2
    v = current*z.imag/(c*w)
    i = current*(1-((p+2*a)*z).imag/w)
    deck = f"""Vbus d 0 5
V1 g1 s1 pulse(1 2 0 {tr} 1n 10u 20u)
V2 s2 g2 pulse(-1 -2 0 {tr} 1n 10u 20u)
.model n nmos level=1 vto=1 kp=.2
M1 d g1 s1 s1 n w=1 l=1
M2 d g2 s2 s2 n w=1 l=1
L1 s1 0 1u
L2 0 s2 1u
K1 L1 L2 {k}
C1 s1 0 {c}
C2 s2 0 {c}
R1 s1 0 {r}
R2 s2 0 {r}
D1 0 d dm
.model dm d is=1p rs=.1 cjo=20p
.tran to={end}
.measure v v(s1) at={end}
.measure i i(L1) at={end}
.measure j i(L2) at={end}
"""
    row = execute(binary, deck)
    if row["stats"]["method"] != "bdf":
        raise AssertionError(row["stats"])
    check(row, "v", v, 125e-6, "V")
    check(row, "i", i, 12e-6, "A")
    check(row, "j", -i, 12e-6, "A")

    # Replace both windings by their leakage inductances and give
    # each driver a series gate resistor. The insulated gates draw no
    # current, so this uncoupled circuit must follow the same solution.
    package = deck.replace(f"K1 L1 L2 {k}", "").replace(" 1u\n", " 20n\n")
    package = package.replace("V1 g1 s1", "Rg1 g1 a 5\nV1 a s1")
    package = package.replace("V2 s2 g2", "Rg2 b g2 5\nV2 s2 b")
    row = execute(binary, package, edits=("tran.maxsteps=16000",))
    check(row, "v", v, 125e-6, "V")
    check(row, "i", i, 12e-6, "A")
    check(row, "j", -i, 12e-6, "A")

    # Turn the current source upside down. A grounded-source channel
    # sinks the same pulse into a single leakage inductance returned
    # to 5 V. After 200.125 periods even modest phase error is visible.
    grounded = f"""Vbus d 0 5
V1 g 0 pulse(1 2 0 {tr} 1n 10u 20u)
.model n nmos level=1 vto=1 kp=.2
M1 s g 0 0 n w=1 l=1
L1 d s 20n
C1 s 0 {c}
R1 s d {r}
D1 0 d dm
.model dm d is=1p rs=.1 cjo=20p
.tran to={end} maxsteps=16000
.measure v v(s) at={end}
.measure i i(L1) at={end}
"""
    row = execute(binary, grounded)
    check(row, "v", 5-v, 300e-6, "V")
    check(row, "i", i, 35e-6, "A")

    # Move both junctions onto the resonant nodes. Now the frequency
    # depends on amplitude. Integrate the independent two-state ODE
    # with RK4, splitting at the end of the ramp. The peak below 2 V
    # keeps both FETs saturated and the 1 pA diodes reverse biased.
    varactor = deck.replace("kp=.2", "kp=1").replace("D1 0 d dm", "D1 s1 d dm\nD2 s2 d dm")
    varactor = varactor.replace("rs=.1 cjo=20p", "cjo=2n")
    varactor += ".measure peak v(s1) max\n"

    def derivative(t, v, i):
        drive = .5*min(t/tr, 1)**2
        capacitance = c+2e-9/math.sqrt(1+(5-v))
        return (drive-i-v/r)/capacitance, v/(1e-6*(1-k))

    v = i = 0.
    for start, length, count in ((0, tr, 512), (tr, end-tr, 200*512)):
        h = length/count
        for j in range(count):
            t = start+j*h
            v1, i1 = derivative(t, v, i)
            v2, i2 = derivative(t+h/2, v+v1*h/2, i+i1*h/2)
            v3, i3 = derivative(t+h/2, v+v2*h/2, i+i2*h/2)
            v4, i4 = derivative(t+h, v+v3*h, i+i3*h)
            v += h*(v1+2*(v2+v3)+v4)/6
            i += h*(i1+2*(i2+i3)+i4)/6
    row = execute(binary, varactor, edits=("tran.maxsteps=12000",))
    check(row, "peak", 1.6, .4, "V")
    check(row, "v", v, 200e-6, "V")
    check(row, "i", i, 20e-6, "A")
    check(row, "j", -i, 20e-6, "A")

    # A pulse referenced to the opposite winding no longer prescribes
    # Vgs. Check the selection near the start of the ramp.
    cross = deck.replace("V1 g1 s1", "V1 g1 s2").replace(str(end), "1p")
    row = execute(binary, cross)
    if row["stats"]["method"] != "sdirk2":
        raise AssertionError(row["stats"])


def split_secondary(binary):
    # Vbus imposes the same drive with and without the parallel MOS.
    # At threshold the extra channel can force sub-fs trials. A rounded
    # KCL residual at the common rectifier node looks like L*ulp(I)/h.
    deck = """.model d1 d is=1e-14 n=1.05 rs=.2 cjo=2p tt=5n
Rsrc p x .01
M1 x g 0 0 n1 w=3000u l=1u
.model n1 nmos level=1 vto=1 kp=2m lambda=.01
Vg g 0 pulse(0 10 115n 10p 20n 2u 5u)
Vbus x 0 pwl(0 0 200n 1)
Lp p 0 200u
Ls1 s1 0 50u
Ls2 0 s2 50u
K1 Lp Ls1 0.98
K2 Lp Ls2 0.98
K3 Ls1 Ls2 0.98
Ds1 s1 rect d1
Ds2 s2 rect d1
Lo rect out 40u
Vload out 0 0
.tran to=200n
.measure a v(s1) at=115.001n
.measure b v(s2) at=115.001n
.measure c v(rect,out) at=115.001n
.measure i1 i(Ls1) at=115.001n
.measure i2 i(Ls2) at=115.001n
.measure io i(Lo) at=115.001n
"""

    def balance(row):
        # With opposite winding directions io = i2 - i1. Subtracting
        # the two winding equations cancels the primary flux, giving
        # v1 + v2 = -Ls*(1-k)*dio/dt = -Ls*(1-k)*v(Lo)/Lo.
        values = row["results"]
        check(row, "io", values["i2"]["value"]-values["i1"]["value"], 1e-14, "A")
        check(row, "a", -values["b"]["value"]-.025*values["c"]["value"], 1e-9, "V")

    row = solve(binary, deck)
    balance(row)
    # Series losses leave the same identity on the winding side of
    # each resistor. The entire secondary still floats between coils.
    lossy = deck.replace("Ds1 s1", "Ra s1 x1 .2\nDs1 x1").replace(
        "Ds2 s2", "Rb s2 x2 .2\nDs2 x2")
    for method in ("bdf", "trap"):
        balance(solve(binary, lossy, method))
    quiet = solve(binary, deck.replace("pulse(0 10", "pulse(0 .5"))
    check(row, "a", quiet["results"]["a"]["value"], 1e-6, "V")

    # Give the rectifier a loaded capacitor and prescribe both pulses.
    # A series gate resistor leaves the insulated gate voltage unchanged
    # but takes it outside the conservative auto-selection rule.
    loaded = deck.replace("Vload out 0 0", "Cr out 0 1u\nRload out 0 5")
    loaded = loaded.replace("pwl(0 0 200n 1)", "pulse(0 1 0 200n 200n 2u 5u)")
    driven = execute(binary, loaded)
    indirect = execute(binary, loaded.replace("Vg g ", "Rg gate g 100\nVg gate "))
    if driven["stats"]["method"] != "bdf" or indirect["stats"]["method"] != "sdirk2":
        raise AssertionError((driven["stats"], indirect["stats"]))
    balance(driven)
    check(driven, "a", indirect["results"]["a"]["value"], 5e-6, "V")


def transformer(binary):
    # With a shorted primary, flux conservation gives Isense = 2 k Is
    # and Leff = Ls (1-k²). The nonlinear capacitor stores ∫v C(v) dv,
    # so equal energy at the two turning points does not imply equal |V|.
    def energy(v):
        return 1e-9*(v*v/2-v**3/12+v**4/8)

    # Integrate C(v) dv / Is from 0 to 2 V for the first zero.
    # v = 2 - 2u² removes the singularity, midpoints avoid 0/0.
    def integrand(u):
        v = 2-2*u*u
        return 4*u*1e-9*(1-v/4+v*v/2)/math.sqrt(2*(energy(2)-energy(v)))

    n = 2048
    time_factor = math.fsum(integrand((i+.5)/n) for i in range(n))/n
    deck = Path(__file__).with_name("transformer.cir").read_text()
    # Leave the million-step SDIRK2 counterexample for manual replay.
    moderate = ("K1.k=.8", "stop=250n", "step=50p")
    for method, k, edits in (("bdf", .9999, ()), ("bdf", .8, moderate),
                             ("trap", .9999, ("tran.method=trap",)),
                             ("sdirk2", .8, (*moderate, "tran.method=auto"))):
        row = execute(binary, deck, edits=edits)
        if row["stats"]["method"] != method:
            raise AssertionError(row["stats"])
        inductance = 4e-6*(1-k*k)
        peak = math.sqrt(2*energy(2)/inductance)
        edge = math.sqrt(inductance)*time_factor
        check(row, "secondary", peak, 2e-6*peak, "A")
        check(row, "primary", 2*k*peak, 4e-6*peak, "A")
        check(row, "edge", edge, 2e-6*edge, "s")
        low = row["results"]["low"]["value"]
        if not (low < 0 and abs(energy(low)-energy(2)) < 2e-6*energy(2)):
            raise AssertionError((method, k, low, energy(low)))
        v = row["results"]["last"]["value"]
        dq = 1e-9*(v-v*v/8+v**3/6 - (2-4/8+8/6))
        check(row, "cap", dq, 1e-16, "C")
        check(row, "charge", -2*k*dq, 2e-15, "C")


def quadrature(binary):
    # A buffered voltage output followed by 1 kΩ can synthesize 1 mS.
    # Both topologies give d(a-1)/dt = -(b-1), d(b-1)/dt = a-1 in ns.
    # Common-mode voltage is 1000 times the oscillatory component.
    for amplifier in ("""Ga a 0 b ref 1m
Gb 0 b a ref 1m
""", """Ea x ra ref b 1
Eb y rb a ref 1
Ebufa ra 0 a 0 1
Ebufb rb 0 b 0 1
Ra x a 1k
Rb y b 1k
"""):
        row = solve(binary, amplifier+"""Vref ref 0 1
Ca a 0 1p ic=1.001
Cb b 0 1p ic=1
.tran init=given to=630n
.measure x v(a,ref) at=630n
.measure y v(b,ref) at=630n
.measure late v(a,ref) rise=100 level=0
""")
        check(row, "x", 1e-3*math.cos(630), 1e-6, "V")
        check(row, "y", 1e-3*math.sin(630), 1e-6, "V")
        check(row, "late", 99.75*math.tau*1e-9, 1e-12, "s")


def superposition(binary, method):
    # A 1 pF load on twice the ramp plus a sinusoid. One-sided currents
    # must include the continuous SIN slope and the current PWL segment.
    # A redundant ramp knot coincides with zero slope on the sine wave.
    row = solve(binary, """Vdrive drive 0 pwl(0 0 1n 0 1.25n .25 2n 1 3n 1)
Vbase base 0 sin(0 .1 1G)
E1 x base drive 0 2
C1 x 0 1p
.tran to=3n
.measure left i(E1) at=1n
.measure start i(E1) at=1.00000001n
.measure crest i(E1) at=1.25n
.measure center i(E1) at=1.5n
.measure right i(E1) at=2.00000001n
.measure width trig i(E1) fall=1 level=-1m targ i(E1) rise=1 level=-1m
.measure ramp i(E1) integral from=1n to=1.25n
.measure supply i(Vbase) integral from=1n to=1.25n
.measure tail i(E1) integral from=2n to=2.25n
""", method)
    ac = math.tau*1e-4
    for key, current in (("left", -ac), ("start", -2e-3-ac), ("crest", -2e-3),
                         ("center", -2e-3+ac), ("right", -ac)):
        check(row, key, current, 50e-9, "A")
    check(row, "width", 1e-9, 1e-18, "s")
    check(row, "ramp", -6e-13, 1e-18, "C")
    check(row, "supply", -6e-13, 1e-18, "C")
    check(row, "tail", -1e-13, 1e-18, "C")


def small_charge(binary):
    # This 0.35 fC transfer moves a 1 F supercapacitor by less than
    # half one binary64 spacing at its 5 V bias. Reverse the ammeter.
    for pins, sign in (("cell drive", -1), ("drive cell", 1)):
        row = solve(binary, f"""I1 0 drive pwl(0 0 1u 0 2u 700p)
Vmeter {pins} 0
Ccell cell 0 1 ic=5
.tran to=2u init=given
.measure source i(I1) integral
.measure stored i(Ccell) integral
.measure meter i(Vmeter) integral
.measure end i(Vmeter) at=2u
""")
        check(row, "source", 3.5e-16, 1e-24, "C")
        check(row, "stored", 3.5e-16, 5e-19, "C")
        check(row, "meter", sign*3.5e-16, 5e-19, "C")
        check(row, "end", sign*700e-12, 1e-13, "A")

    # A floating meter has two possible KCL cuts. The supply side
    # contains a nonlinear driver, the isolated side stores exactly CΔV.
    for pins, sign in (("cell drive", -1), ("drive cell", 1)):
        row = solve(binary, f"""Vsrc src 0 pwl(0 0 1n 1)
R1 src drive 10k
D1 drive 0 j
.model j d(is=1f)
Vmeter {pins} 0
Ccell cell 0 20f
.tran to=2n maxstep=10p rtol=1e-4 atol=1e-6
.measure meter i(Vmeter) integral
.measure end v(cell) at=2n
""")
        expected = sign * 20e-15 * row["results"]["end"]["value"]
        assert abs(expected)>1e-14
        check(row, "meter", expected, 1e-26, "C")

    # Numerical stress only. Over one binary64 time interval the terminal
    # voltage still rounds to 24 V. The departing current is -1 mA.
    edge = math.nextafter(1e-9, math.inf)
    row = solve(binary, f"""Vin src 0 pwl(0 12 1n 12 2n 13 3n 13)
E1 out 0 src 0 2
C1 out 0 .5p
.tran to=3n
.measure first i(E1) integral from=1n to={edge}
.measure full i(E1) integral
""")
    check(row, "first", -1e-3*(edge-1e-9), 1e-33, "C")
    check(row, "full", -1e-12, 1e-24, "C")


def write_current(binary):
    # Trap's measured supply current can alternate until it runs out
    # of clock ticks (fast) or settles on an unusably small h (delayed).
    # ngspice 47 Gear2, reltol=1e-5, 31.25 fs step ceiling.
    for name, before, during, after, supply in (
            ("fast_write.cir", -1.2, -.74862, -1.2, -42.8004e-15),
            ("delayed_write.cir", -1.5, 1.49934, 1.5, -267.719e-15)):
        deck = Path(__file__).with_name(name).read_text()
        for method in ("trap", "bdf"):
            row = solve(binary, deck, method)
            check(row, "before", before, 1e-5, "V")
            check(row, "during", during, 1e-4, "V")
            check(row, "after", after, 1e-5, "V")
            check(row, "supply", supply, 1e-17, "C")


def compact_hold(binary):
    # The static 6T bias is unstable. Without a kick, constant X and Q
    # solve the transient exactly, even across the redundant 10 ps knot.
    # A triangular 1 pA kick transfers 1e-24 C and selects a side.
    cell = """Vdd d 0 1
Vwl w 0 0
Vbl b 0 1
Mpl q qb d d p w=2u l=180n
Mpr qb q d d p w=2u l=180n
Mnl q qb 0 0 n w=1u l=180n
Mnr qb q 0 0 n w=1u l=180n
Mal b w q 0 n w=600n l=180n
Mar b w qb 0 n w=600n l=180n
C1 q 0 1f
C2 qb 0 1f
.model n nmos (level=54 version=4.8.3 vth0=.35 u0=.05 rgatemod=3 rbodymod=1 rdsmod=1)
.model p pmos (level=54 version=4.8.3 vth0=-.35 u0=.02 rgatemod=3 rbodymod=1 rdsmod=1)
"""
    # As in tests/stability/retention.py, estimate the growth rate
    # independently of the transient using 1/Z = G + j omega C.
    ac = execute(binary, cell + """Iseed qb q 0 ac 1
.ac freq=1G
.measure zr v(q,qb) real
.measure zi v(q,qb) imag
""")["results"]
    rate = math.tau*1e9*ac["zr"]["value"]/ac["zi"]["value"]
    if not rate > 0:
        raise AssertionError(ac)
    for method in ("bdf", "trap"):
        for sign in (0, 1, -1):
            row = solve(binary, cell + f"""Iseed qb q pwl(0 0 10p 0 400p 0 401p {sign}p 402p 0)
.tran to=600p maxstep=5p
.measure first v(q) at=0
.measure hold v(q) at=400p
.measure first_i i(Vdd) at=0
.measure supply i(Vdd) integral from=3p to=398p
.measure early v(q,qb) at=410p
.measure late v(q,qb) at=600p
""", method)
            results = row["results"]
            check(row, "hold", results["first"]["value"], 0, "V")
            check(row, "supply", results["first_i"]["value"]*395e-12, 1e-23, "C")
            if not sign:
                check(row, "late", 0, 1e-13, "V")
                if row["stats"]["steps"] > 125 or row["stats"]["rejected"]:
                    raise AssertionError(row["stats"])
                continue
            a, b = (sign*results[key]["value"] for key in ("early", "late"))
            if not (0 < a < b < 1e-8 and math.isclose(math.log(b/a)/190e-12, rate, rel_tol=.02)):
                raise AssertionError((method, sign, rate, results))


def second_write(binary):
    # Both widths disturb the stored bit by the end of the first 100 ps.
    # Only the long pulse reverses it. Skipping a short access would pass
    # the final voltage check but miss the disturbance and supply charge.
    # ngspice 47 Gear, reltol=1e-7 abstol=1e-14 vntol=1e-9, maxstep
    # 0.5 -> 0.25 -> 0.125 ps. Last two agree within 2 uV and 0.3 aC.
    deck = Path(__file__).with_name("second_write.cir").read_text()
    for left in (0, 1):
        sign = 2*left-1
        for width, final, charge in (("100p", sign, -23.4799e-15),
                                     ("1000p", -sign, -55.2775e-15)):
            for method in ("auto", "bdf", "trap", "sdirk2"):
                edits = (f"left={left}", f"width={width}", f"tran.method={method}")
                try:
                    row = execute(binary, deck, edits=edits)
                    if method != "auto" and row["stats"]["method"] != method:
                        raise AssertionError(row["stats"])
                    check(row, "before", sign, 1e-3, "V")
                    check(row, "during", sign*.706400, 1e-4, "V")
                    check(row, "after", final, 1e-3, "V")
                    check(row, "supply", charge, abs(charge)*1e-3, "C")
                except AssertionError as error:
                    raise AssertionError(f"second_write.cir {' '.join(edits)}: {error}") from error

    # The first wordline turns on after bitline setup. At 2.5 ns the
    # second wordline and the low bitline rise together. On 7cf6229 all
    # three methods stalled at the shared-bulk access device's drain.
    # ngspice 47 Gear2, reltol=1e-4, maxstep 500 -> 125 -> 31.25 fs.
    # Only the wider access devices manage to overwrite the stored bit.
    deck = Path(__file__).with_name("coincident_write.cir").read_text()
    for edits, during, after, charge in (
            ((), -.847833, -1.09994, -445.167e-15),
            (("Mal.w=1u", "Mar.w=1u"), 1.08752, 1.09992, -442.109e-15)):
        for method in ("auto", "bdf", "trap", "sdirk2"):
            row = execute(binary, deck, edits=(*edits, f"tran.method={method}"))
            if method != "auto" and row["stats"]["method"] != method:
                raise AssertionError(row["stats"])
            check(row, "before", -1.09995, 1e-4, "V")
            check(row, "during", during, 1e-4, "V")
            check(row, "after", after, 1e-4, "V")
            check(row, "supply", charge, abs(charge)*1e-3, "C")


def compact_dispatch(binary):
    # Reduce the gate turn-off of a resistor-driven SEPIC to the local
    # driver and a fixed drain. At 34 us a charge subtraction drove
    # Newton down to a single tick. The gate should trail the ramp.
    gate = """Vg g0 0 pulse(5 0 34u 20n 20n 4u 10u)
Rg g0 g 5
Vd sw 0 1.70625
M1 sw g 0 0 nch w=2000u l=.5u
.model nch nmos level=54 version=4.8.2
.tran maxstep=5u to=3.40001e-5
.measure v v(g) at=3.40001e-5
"""
    # SDIRK2 gives 4.98896383 V, between the 4.975 V drive and 5 V.
    check(solve(binary, gate), "v", 4.98896383, 2e-6, "V")

    # Compare direct and resistor-fed pulse drivers against SDIRK2.
    # Use each circuit's own reference since charging the gate takes time.
    for drive in ("V1 g 0", "Rg x g 5\nV1 x 0"):
        deck = f"""Vbus d 0 2.5
{drive} pulse(0 3.3 0 5n 5n 990n 2u)
.model n nmos level=54 version=4.8.3 vth0=.475 u0=.05
M1 s g 0 0 n w=500u l=.5u
L1 d s 10u
D1 s out dm
.model dm d is=1u n=1.1 rs=.05 cjo=10p
C1 out 0 10u
R1 out 0 50
.tran to=1900n maxstep=50n
.measure out v(out) at=1900n
.measure peak i(L1) at=990n
"""
        row = execute(binary, deck)
        if row["stats"]["method"] != "bdf":
            raise AssertionError(row["stats"])
        ref = execute(binary, deck, edits=("tran.method=sdirk2",))
        check(row, "out", ref["results"]["out"]["value"], 5e-6, "V")
        check(row, "peak", ref["results"]["peak"]["value"], 5e-6, "A")

    # The six-stage chain has a 6000-step budget. Tightening either
    # control used to select SDIRK2. Tight atol then exhausted the budget.
    # Check propagation against ngspice 47 Gear at 0.1 ps maxstep,
    # and charge by KCL across the ideal output ammeter and 10 fF load.
    chain = Path(__file__).resolve().parents[1] / "transient/bsim.cir"
    deck = chain.read_text() + """
.measure initial v(yy) at=0
.measure final v(yy) at=10n
.measure load i(Vload) integral
"""
    for edits in (("tran.rtol=2e-6",), ("tran.atol=2e-9",),
                  ("tran.rtol=2e-6", "tran.atol=2e-9")):
        row = execute(binary, deck, edits=edits)
        stats = row["stats"]
        if stats["method"] != "bdf" or not 0 <= stats["scaled_residual"] <= 1:
            raise AssertionError(stats)
        check(row, "edge", 1.31550e-9, 2e-13, "s")
        check(row, "initial", 0, 1e-7, "V")
        check(row, "final", 1.8, 1e-7, "V")
        result = row["results"]
        check(row, "load", 10e-15*(result["final"]["value"]-result["initial"]["value"]),
              1e-22, "C")


def bipolar_cv(binary):
    # Both reverse-biased junctions have C(V) = C0 / (1 - V/.75)^.33.
    # Only Cbc contributes to Ic. At the midpoint of a -3 V ramp both
    # have the same bias, with negligible reverse leakage (< 2 fA).
    base = .045 / 3**.33
    charge = 1.5e-9*.75*(3**.67-1)/.67
    for method in ("bdf", "trap", "sdirk2"):
        for sign, low, drive in ((1, "0", "b 0"), (-1, "ref", "ref b")):
            # Reverse the source and translate the device during the
            # sweep. The two slopes in Cbc*d(Vb-Vc)/dt must cancel.
            reference = "Vref ref 0 pwl(0 .3 100n .4)" if sign < 0 else ""
            row = execute(binary, f"""V1 {drive} pwl(0 0 100n {-3*sign})
Q1 c b {low} qmod
Vc c {low} 0
{reference}
.model qmod npn (is=1e-15 bf=100 cje=1n vje=.75 mje=.33 cjc=.5n vjc=.75 mjc=.33)
.tran to=100n method={method} rtol=1e-7 atol=1e-12 maxsteps=5000
.measure base i(V1) at=50n
.measure collector i(Vc) at=50n
.measure charge i(V1) integral to=50n
""")
            check(row, "base", sign*base, 1e-8, "A")
            check(row, "collector", -base/3, 4e-9, "A")
            check(row, "charge", sign*charge, 2e-16, "C")


def gate_cv(binary):
    # A centered difference of static gate charge shares the compact
    # model, but uses neither its Jacobian nor transient current samples.
    device = """Mn 0 g 0 0 nmod w=10u l=180n
.model nmod nmos (level=54 vth0=.45 u0=.05)
"""

    def gate(v):
        row = execute(binary, device+f"V1 g 0 {v}\n.op\n", "bias", "--json")
        return row["devices"]["Mn"]["terminals"]["g"]["q"]

    dv = 1e-5
    current = -1.8e7*(gate(.9+dv)-gate(.9-dv))/(2*dv)
    for method in ("bdf", "trap", "sdirk2"):
        row = execute(binary, device+f"""V1 g 0 pwl(0 0 100n 1.8)
.tran to=100n method={method} rtol=1e-9 atol=1e-12 maxsteps=40000
.measure gate i(V1) at=50n
""")
        check(row, "gate", current, 2e-14, "A")


def trap_reversal(binary):
    # A free RC node rules out the all-prescribed shortcut. The drain
    # and gate are still clamped. Use static current and one-sided
    # differences of terminal charge, independent of time integration.
    dut = """.model n nmos (level=54 version=4.8.3 vth0=.32 u0=.05)
M1 d g 0 0 n w=1.1u l=180n
Vg g 0 1
"""

    def dc(v):
        row = execute(binary, dut+f"Vd d 0 {v}\n.op\n", "bias", "--json")
        return row["devices"]["M1"]["terminals"]["d"]

    for sign, load, cap in ((1, "g", "maxstep=1p"), (-1, "d", "")):
        def current(v):
            dv = 1e-8
            capacitance = (dc(v+dv)["q"]-dc(v-dv)["q"])/(2*dv)
            # When the RC branch loads the drain, include its
            # exponential approach to C times the ramp slope.
            elapsed = 50e-12 + v/(sign*2e9)
            if load == "d":
                capacitance -= 1e-12*math.expm1(-elapsed/1e-9)
            return -dc(v)["i"]-sign*2e9*capacitance

        level = -sign*(6.5e-6 if load == "g" else 104e-6)
        row = solve(binary, dut+f"""Vd d 0 pwl(0 {-sign*.1} 10p {-sign*.1} 110p {sign*.1})
R1 {load} x 1k
C1 x 0 1p
.tran to=110p {cap} maxsteps=2000
.measure before i(Vd) at=59.999p
.measure after i(Vd) at=60.001p
.measure high i(Vd) max from=59.999p to=60.001p
.measure low i(Vd) min from=59.999p to=60.001p
.measure edge i(Vd) fall=1 level={level} from=59.999p
""", "trap")
        ends = [current(v) for v in (-sign*2e-6, sign*2e-6)]
        limits = ends + [current(v) for v in (-2e-8, 2e-8)]
        budget = 1e-10 if load == "g" else 1e-9
        check(row, "before", ends[0], budget, "A")
        check(row, "after", ends[1], budget, "A")
        check(row, "high", max(limits), budget, "A")
        check(row, "low", min(limits), budget, "A")
        # The bracket is at most cbrt(eps) times 1 ps or 50 ps.
        check(row, "edge", 60e-12, 1e-17 if cap else 3.1e-16, "s")


def compact_feedback(binary):
    decks = Path(__file__).resolve().parents[2] / "bench/unfamiliar"
    # The OTA changes direction after the 17.2 ns corner. A nearly
    # stationary gate drop used to force Newton below charge resolution.
    # The omitted 0.899 V crossing is intentionally absent on Gear too.
    ota = (decks / "01_ota_recovery/ota_large_cc.cir").read_text()
    row = execute(binary, ota.partition(".measure t_899")[0])
    if row["stats"]["method"] != "bdf":
        raise AssertionError(row["stats"])
    # Interpolated 0.901 V edge and final voltage from ngspice 47 Gear.
    check(row, "t_901", 40.9840098e-9, 2e-12, "s")
    check(row, "v_end", .89911335, 2e-6, "V")

    # During the first two nanoseconds all gates are quiet. The DC
    # supply divider sees the 2 kOhm leak through 120 mOhm in series.
    pdn = (decks / "04_package_pdn_prbs/pdn_low_esr_single_edge.cir").read_text()
    pdn = pdn.replace("to=30n", "to=2n")
    row = execute(binary, pdn)
    if row["stats"]["method"] != "sdirk2" or "winding" not in row["stats"]["dispatch"]:
        raise AssertionError(row["stats"])
    check(row, "vrail_min", 1.2/(1+.12/2000), 1e-8, "V")

    # Removing coupling and observing the same coil with a unilateral
    # buffer leaves both the DC divider and the ordinary BDF path.
    isolated = "\n".join(line for line in pdn.splitlines() if not line.startswith("Em_"))
    isolated = isolated.replace("lv1", "vdd_die").replace("lv2", "p2")
    isolated = isolated.replace(".end", "Eread tap 0 p1 vdd_die 1\nRload tap 0 1k\n.end\n")
    row = execute(binary, isolated)
    if row["stats"]["method"] != "bdf":
        raise AssertionError(row["stats"])
    check(row, "vrail_min", 1.2/(1+.12/2000), 1e-8, "V")


def gate_corner(binary):
    # Gate leakage is off. The finite electrode resistance isolates
    # internal capacitances at the start of a ramp. Only Cx draws
    # immediate current from Vg. Even at 65536 ticks the electrode
    # voltage excursion is below 23 pV. The two gate resistances
    # (Rshg*W/(3*L) = 20.4 ohm each) contribute at most 2.3 pA.
    pair = """Vd d 0 .8
Mn d g 0 0 n w=1.1u l=180n nrs=1 nrd=1
Mp d g d d p w=1.1u l=180n nrs=1 nrd=1
.model n nmos level=54 version=4.8.3 vth0=.32 u0=.05 rgatemod=3 rshg=10 rbodymod=1 rdsmod=1
.model p pmos level=54 version=4.8.3 vth0=-.32 u0=.05 rgatemod=3 rshg=10 rbodymod=1 rdsmod=1
Cx g 0 1f
"""
    for start in (0, .4):
        target = -1e-15*(.2-start)/15e-12
        for ticks in (1, 65536):
            stop = 125e-12 + ticks*math.ulp(125e-12)
            deck = pair+f"""Vg g 0 pulse({start} .2 125p 15p 15p 600p 2n)
.tran to={stop} maxstep=2p rtol=1e-6 atol=1e-9
.measure gate i(Vg) at={stop}
"""
            for method in ("bdf", "trap"):
                row = solve(binary, deck, method)
                check(row, "gate", target, 3e-12 if ticks>1 else 1e-14, "A")


def compact(binary):
    # The drain can charge and discharge through the channel. Regardless
    # of the BSIM4 body network, KCL fixes the current at the other end
    # of L. Its derivative reverses at 10 ps and stops at 20 ps.
    winding = """Iin in 0 pwl(0 0 10p 100u 20p 0)
L1 in d 1n
Vg g 0 1
Mn d g 0 0 nmod w=500n l=50n ad=5e-14 as=5e-14 pd=1.2u ps=1.2u
.model nmod nmos level=54 version=4.8.3 rbodymod=1 vth0=.45 u0=.05
.tran to=100p
.measure before v(in,d) at=10p
.measure reverse v(in,d) at=10.000000001p
.measure hold v(in,d) at=20.000000001p
.measure coil i(L1) at=10p
.measure after i(L1) at=10.000000001p
"""
    for method in ("bdf", "trap"):
        row = solve(binary, winding, method)
        check(row, "before", -.01, 1e-9, "V")
        check(row, "reverse", .01, 1e-9, "V")
        check(row, "hold", 0, 1e-9, "V")
        check(row, "coil", -100e-6, 1e-15, "A")
        check(row, "after", -100e-6*(1-1e-10), 1e-15, "A")

    # Shift a whole biased transistor, including gate, contact and body
    # resistances. All internal voltage differences are invariant. The
    # winding sets the common voltage independently of the drain current.
    island = """Iin 0 a pwl(0 0 1n 0 2n 1m 3n 0 4n 0)
L1 a 0 100n
Vd d a .5
Vg g a 1
M1 d g a a nmod w=1u l=180n ad=1e-13 as=1e-13 pd=2u ps=2u
.model nmod nmos level=54 version=4.8.3 rbodymod=1 rgatemod=3 rdsmod=1
.tran to=4n
.measure start v(a) at=1.00000001n
.measure reverse v(a) at=2.00000001n
.measure hold v(a) at=3.00000001n
.measure mid i(L1) at=1.5n
.measure current i(Vd) at=0
.measure shifted i(Vd) at=2.00000001n
"""
    for method in ("bdf", "trap", "sdirk2"):
        row = execute(binary, island, edits=("tran.method="+method,))
        check(row, "start", .1, 1e-9, "V")
        check(row, "reverse", -.1, 1e-9, "V")
        check(row, "hold", 0, 1e-9, "V")
        check(row, "mid", .0005, 1e-14, "A")
        check(row, "shifted", row["results"]["current"]["value"], 1e-12, "A")

    # Closed cycles conceal equal and opposite interpolation errors.
    # The gate is insulated. Determine its charge independently from DC
    # at each clipping voltage. Include the explicit C and R in gate KCL.
    load = """Vd d 0 .6
Mn d g 0 0 nmod w=1u l=180n
.model nmod nmos (level=54 vth0=.45 u0=.05)
Cx g d 2f
Rsh g 0 5meg
"""

    def gate(v):
        row = execute(binary, load+f"Vg g 0 {v}\n.op\n", "bias", "--json")
        pin = row["devices"]["Mn"]["terminals"]["g"]
        if pin["i"] != 0:
            raise AssertionError(pin)
        return pin["q"]

    q0 = gate(0)
    targets = {v: gate(v)-q0+2e-15*v+.5e-9*v*v/5e6 for v in (.65, .9, 1)}
    for sign in (1, -1):
        deck = load+f"""Vg {'g 0' if sign > 0 else '0 g'} pwl(0 0 1n 0 2n {sign} 3n {sign} 4n 0)
.tran to=4n
.measure total i(Vg) integral
.measure hold i(Vg) integral from=2n to=3n
"""
        for i, v in enumerate(targets):
            deck += f".measure q{i} i(Vg) integral from=1n to={1+v}n\n"
        row = solve(binary, deck)
        for i, target in enumerate(targets.values()):
            check(row, f"q{i}", -sign*target, 5e-19, "C")
        check(row, "total", -sign*4e-16, 1e-24, "C")
        check(row, "hold", -sign*2e-16, 1e-24, "C")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--compact", action="store_true", help="also check BSIM4 circuits and charge")
    args = parser.parse_args()
    sensed_rail(args.binary)
    crossover(args.binary)
    diode(args.binary)
    scheduled_samples(args.binary)
    trap_latch(args.binary)
    winding(args.binary)
    nonlinear_tank(args.binary)
    coupled(args.binary)
    switched_windings(args.binary)
    moving_channel(args.binary)
    floating_drive(args.binary)
    split_secondary(args.binary)
    transformer(args.binary)
    quadrature(args.binary)
    for method in ("bdf", "trap"):
        superposition(args.binary, method)
    small_charge(args.binary)
    bipolar_cv(args.binary)
    if args.compact:
        gate_corner(args.binary)
        gate_cv(args.binary)
        compact(args.binary)
        compact_dispatch(args.binary)
        trap_reversal(args.binary)
        compact_feedback(args.binary)
        write_current(args.binary)
        compact_hold(args.binary)
        second_write(args.binary)
