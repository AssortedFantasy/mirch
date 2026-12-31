"""Exercise T cards against reflection coefficients, closed-form loads and echoes."""

import csv
import json
import math
from pathlib import Path
from random import Random
import subprocess
import sys
from tempfile import TemporaryDirectory

from echo_oracle import expected_detuned, skin_line

MIRCH = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()
RAMP = """Vdrive d 0 pwl(0 0 0.5n 0 0.6n 1)
Rs d a 50
T1 a 0 b 0 z0=50 td=1n
Rl b 0 100
"""


def run(deck, *args, options=(), status="ok", timeout=10):
    result = subprocess.run([MIRCH, *options, "-", *args], input=deck, text=True,
                            capture_output=True, timeout=timeout)
    if not result.stdout or (result.returncode == 0) != (status == "ok"):
        raise ValueError(f"{deck}\n{result.stderr}\n{result.stdout}")
    data = json.loads(result.stdout)
    if data["status"] != status:
        raise ValueError(f"{deck}\n{data}")
    return data


def check(data, name, target, tol=1e-12):
    actual = data["results"][name]["value"]
    if not abs(actual-target) <= tol:
        raise ValueError(f"{name}: got {actual!r}, expected {target!r} ± {tol:g}")


def sensitivity():
    deck = RAMP + """.tran to=4n
.measure middle v(b) at=1.55n
.measure first v(b) at=2n
.measure later v(b) at=4n
.measure area v(b) integral to=2n
"""
    options = ("sensitivity","--json")
    row = run(deck,options=options)
    scope = row["derivative_scope"]
    assert scope["method"] == "centered_line" and scope["forward_runs"] == 17, row
    assert "accepted_time_grid" not in scope["fixed"]
    # First arrival is 2 Z Rl / ((Rs + Z)(Rl + Z)). The round trip
    # scales that by the product of load and source reflection factors.
    # At Rs = Z the echo vanishes but its derivative cancels the Z slope.
    check(row,"first",2/3)
    first = row["results"]["first"]["derivatives"]
    for key, expected in (("Rs.r",-1/150),("Rl.r",1/450),("T1.z0",1/450),("T1.td",0)):
        assert math.isclose(first[key], expected, abs_tol=1e-11), first
    assert abs(row["results"]["later"]["derivatives"]["T1.z0"]) < 1e-11, row
    middle = row["results"]["middle"]["derivatives"]["T1.td"]
    assert math.isclose(middle,-2/3e-10,rel_tol=1e-8), middle
    area = row["results"]["area"]["derivatives"]["T1.td"]
    assert math.isclose(area,-2/3,rel_tol=1e-8), area

    # Moving the delay across a sampled knee gives distinct one-sided
    # slopes. A fixed-delay impedance edit at that same time is smooth.
    edge = deck + ".measure knee v(b) at=1.6n\n"
    delay = run(edge,options=(*options,"--wrt","T1.td"),status="incomplete")
    assert delay["derivative_scope"]["forward_runs"] == 5, delay
    assert delay["results"]["knee"]["status"] == "inconsistent_parameter_slopes", delay
    assert "derivatives" not in delay["results"]["knee"]
    assert delay["results"]["middle"]["derivatives"] == {"T1.td":middle}
    impedance = run(edge,options=(*options,"--wrt","T1.z0"))
    assert math.isclose(impedance["results"]["knee"]["derivatives"]["T1.z0"],1/450,rel_tol=1e-8)
    # Fixed relative delay offsets of 6.10 and 3.05 ps both miss the
    # whole four-picosecond pulse and agree on a false zero derivative.
    # At the zero crossing the launch slope is -1e12 V/s. Each return
    # sees another two flights of delay and both reflection factors.
    narrow = """Vdrive d 0 pwl(0 0 1p 0 2p 1 4p -1 5p 0)
Rs d a 50
T1 a 0 b 0 z0=50 td=100n
Rl b 0 50
.tran to=101n
.measure middle v(b) at=1.00003e-7
"""
    delay = run(narrow,options=(*options,"--wrt","T1.td"))
    assert math.isclose(delay["results"]["middle"]["derivatives"]["T1.td"],5e11,rel_tol=1e-8), delay
    for sign in (-1,1):
        check(run(narrow,f"T1.td={1e-7+sign*.25e-12:.17g}"),"middle",sign*.125,1e-10)
    echo = narrow.replace("101n","301n").replace("1.00003","3.00003")
    delay = run(echo,"Rs.r=100","Rl.r=100",options=(*options,"--wrt","T1.td"))
    assert math.isclose(delay["results"]["middle"]["derivatives"]["T1.td"],4e12/27,rel_tol=1e-8), delay

    dynamic = run("C1 b 0 2p\n"+deck,options=options,status="failed")
    assert dynamic["error"]["code"] == "E_SENSITIVITY", dynamic


def simultaneous_arrivals(za, zb, ta, tb):
    # Both matched lines see identical launches. Their difference
    # integrates to the net launch drop times the flight-time skew.
    answer = run(f"""Vdd power 0 1.2
Rup power a 56
Vgate gate 0 pwl(0 0 .2n 0 1.7n 1.2)
.model sw nmos (level=1 vto=.3 kp=.15 lambda=0)
M1 a gate 0 0 sw w=1u l=1u
Ta a 0 ra 0 z0={za} td={ta}
Tb a 0 rb 0 z0={zb} td={tb}
Ra ra 0 {za}
Rb rb 0 {zb}
.tran to=2.3n maxstep=2p rtol=1e-6 atol=1e-9 maxsteps=24000
.measure area v(ra,rb) integral from=0 to=2.3n
""")
    current = 1.2 / 56
    g = 1/56 + 1/za + 1/zb
    # Initial cutoff and final triode with 0.9 V overdrive.
    a = g + .15*.9
    final = 2*current / (a + math.sqrt(a*a - 2*.15*current))
    check(answer, "area", (current/g - final)*(ta-tb), 1e-17)


def coincident_samples():
    # Independent T2 and T3 arrivals sample the middle of V1's ramp
    # one tick apart. At the matched receiver, adding 4 ns rounds
    # those samples together. The delayed ramp itself is still resolved.
    deck = """V1 a 0 pwl(0 0 1.374n 0 1.376n 1)
T1 a 0 b 0 td=4n z0=50
R1 b 0 50
V2 c 0 pwl(0 0 .125n 0 .15n 1)
T2 c 0 d 0 td=1.25e-09 z0=50
T3 c 0 e 0 td=1.2500000000000002e-09 z0=50
R2 d 0 50
R3 e 0 50
.tran to=6n
.measure middle v(b) at=5.375n
.measure area v(b) integral
"""
    data = run(deck, options=("--generic",))
    check(data, "middle", .5, 1e-12)
    check(data, "area", 625e-12, 1e-22)
    # The same two times as actual edges must stay distinguishable.
    # Even a half-picovolt source step exceeds arithmetic roundoff.
    narrow = deck.replace("1.374n 0 1.376n 1", "1.375e-9 0 1.3750000000000003e-9 .5p")
    assert run(narrow, options=("--generic",), status="failed")["error"]["code"] == "E_TIME_RESOLUTION"


def inherited_rounding():
    # T2 and T3 force solves one tick apart during V1's 16-tick ramp.
    # Both receiver times are representable. Adding the unrelated
    # quarter-tick remainder can instead move one sample onto the other,
    # or move them both. A matched load must see the ramp fractions.
    u = math.ulp(1.)
    for base, amplitude in ((.15625, 1e-11), (.125, 1)):
        for k, sign in ((1, 1), (2, -1)):
            td = base + sign*u/4
            drive = .25 + sign*u/4
            deck = f"""V1 a 0 pwl(0 0 {1.5-8*u} 0 {1.5+8*u} {amplitude})
T1 a 0 b 0 td={td} z0=50
R1 b 0 50
V2 c 0 pwl(0 0 {drive} 1)
T2 c 0 d 0 td={1.25+k*u} z0=50
T3 c 0 e 0 td={1.25+(k+1)*u} z0=50
R2 d 0 50
R3 e 0 50
.tran to=1.7
.measure first v(b) at={1.5+base+k*u}
.measure second v(b) at={1.5+base+(k+1)*u}
"""
            data = run(deck, options=("--generic",))
            check(data, "first", amplitude*(8+k)/16, amplitude*1e-12)
            check(data, "second", amplitude*(9+k)/16, amplitude*1e-12)


def repeated_flights():
    # At first arrival the series source launches 2/3 V. The load
    # multiplies it by 1.5, with a 375 fs time constant. The first
    # plateau lasts over 1000 time constants. The returning echoes
    # alternate with ratio -1/6 on the settled part of each plateau.
    rc = """V1 in 0 pulse(0 1 0 50p 50p 400p 2n)
Rs in a 25
T1 a 0 b 0 Z0=50 TD=1n
Rl b 0 150
C1 b 0 10f
.tran to=20n
.measure peak v(b) max
.measure late v(b) at=19.25n
"""
    data = run(rc)
    check(data, "peak", 1, 1e-5)
    check(data, "late", (1-(-1/6)**10)/(1+1/6), 1e-5)

    # At the splice the forward and returning pulses are disjoint.
    # The former tends to (2/3)/(1+1/6) V. Keep full histories here.
    split = """V1 in 0 pulse(0 1 0 100p 100p 400p 2n)
Rs in a 25
T1 a 0 m 0 Z0=50 TD=300p
T2 m 0 b 0 Z0=50 TD=700p
Rl b 0 150
.tran to=300n
.measure peak v(m) max from=250n to=300n
.measure returning v(m) at=299.95n
"""
    data = run(split, options=("--generic",))
    assert data["stats"]["method"] == "line-sdirk2"
    check(data, "peak", 4/7)
    check(data, "returning", 2/7)

    # Add a capacitor to the same cable. One round trip is one
    # period, so the steady forward wave has transfer function
    # (4/7)(1+s*tau)/(1+4*s*tau/7), tau = (Z0 || Rl) * C. The
    # maximum is at ramp end, above the 4/7 V resistive plateau.
    loaded = split.replace("Rl b 0 150", "Rl b 0 150\nC1 b 0 1f")
    for cap, first, second in ((1, 300, 700), (10, 500, 500)):
        data = run(loaded, f"C1.c={cap}f", f"T1.td={first}p", f"T2.td={second}p")
        tau = 37.5*cap*1e-15
        ramp = 100e-12
        peak = 4/7*(1-3*tau/(7*ramp)*math.expm1(-7*ramp/(4*tau)))
        check(data, "peak", peak, 1e-6)
        check(data, "returning", 2/7, 1e-6)

    # Two identical series R||L sections in matched lines. Before
    # the first cavity echo the ramp sees (1-beta*s*tau/(1+s*tau))².
    r, l = 5.553263828406666, 2.2095734714608598e-11
    beta = r/(100+r)
    tau = l*(1/r+1/100)
    t = 25e-12
    expected = (t+2*beta*tau*math.expm1(-t/tau)+beta**2*t*math.exp(-t/tau))/50e-12
    foster = f"""V1 src 0 pwl(0 0 50p 0 100p 2 2n 2)
Rs src a 50
T1 a 0 m1 0 z0=50 td=31.25p
R1 m1 m2 {r}
L1 m1 m2 {l}
T2 m2 0 m3 0 z0=50 td=62.5p
R2 m3 m4 {r}
L2 m3 m4 {l}
T3 m4 0 b 0 z0=50 td=31.25p
Rl b 0 50
.tran to=600p maxstep=5p rtol=1e-6
.measure before v(b) at=174p
.measure ramp v(b) at=200p
.measure late v(b) at=500p
"""
    data = run(foster)
    check(data, "before", 0)
    check(data, "ramp", expected, 1e-6)
    check(data, "late", 1, 1e-6)

    deck, expected = skin_line()
    data = run(deck, timeout=60)
    check(data, "before", 0)
    check(data, "late", expected, 1e-6)


def reflections():
    for load in (25, 50, 100):
        v = load/(load+50)
        gamma = (load-50)/(load+50)
        for shift in (0, 0.0037):
            deck = RAMP.replace("0.5n 0 0.6n", f"{0.5+shift}n 0 {0.6+shift}n")
            deck += f""".tran to=4n
.measure far v(b) at=2n
.measure near v(a) at=3n
.measure launch v(a) at=2n
.measure i1 i(Vdrive) at=2n
.measure i2 i(Vdrive) at=3n
.measure first v(b) rise=1 level={v/2}
.measure later v(b) rise=2 level={v/2}
.measure area v(b) integral
"""
            if gamma:
                deck += f".measure bounce v(a) {'rise' if gamma > 0 else 'fall'}=1 level={0.5+gamma/4}\n"
            for options, method in [((), "line-pwl"), (("--generic",), "line-sdirk2")]:
                data = run(deck, f"Rl.r={load}", options=options, status="incomplete")
                if data["stats"]["method"] != method:
                    raise ValueError(data["stats"])
                if data["results"]["later"]["status"] != "no_crossing_in_window":
                    raise ValueError(data["results"]["later"])
                check(data, "far", v)
                check(data, "launch", .5)
                check(data, "near", .5 + gamma/2)
                check(data, "i1", -.01)
                check(data, "i2", -.01 + gamma/100)
                check(data, "first", (1.55+shift)*1e-9, 1e-20)
                check(data, "area", v*(2.45-shift)*1e-9, 1e-20)
                if gamma:
                    check(data, "bounce", (2.55+shift)*1e-9, 1e-20)


def splices():
    # An equal-impedance splice transmits either way, even with the
    # second section reversed at both ends. A numerical reflection
    # here can branch at every subsequent splice.
    deck = """Vdrive d 0 pwl(0 0 50p 0 70p 1)
Rs d a 72.013
T1 a 0 b 0 z0=72.013 td=60p
T2 0 b 0 c z0=72.013 td=113.87p
T3 c 0 e 0 z0=72.013 td=171.4p
T4 e 0 f 0 z0=72.013 td=95.623p
Rl f 0 144.026
.tran to=20n maxsteps=32
.measure incident v(b) at=150p
.measure back v(a) at=250p
.measure far v(f) at=15n
.measure supply i(Vdrive) at=16n
"""
    result = run(deck)
    check(result, "incident", .5)
    check(result, "back", .5)
    check(result, "far", 2/3)
    check(result, "supply", -1/216.039)
    # An observed branch-current average still has a piecewise-linear
    # waveform. Until the first return, the matched source drives 2 Z.
    observed = run(deck + ".measure mean i(Vdrive) avg from=40p to=80p\n")
    assert observed["stats"]["method"] == "line-pwl", observed
    assert observed["stats"]["steps"] == result["stats"]["steps"]
    check(observed, "supply", -1/216.039)
    check(observed, "mean", -.5/(2*72.013))
    # A small impedance step still produces a real first reflection.
    # Adding a shunt produces a larger one of the opposite sign.
    short = deck.split(".tran")[0]
    for z, extra in [(72.01301, ""), (72.013, "Rtap b 0 100\n")]:
        test = short + extra + ".tran to=250p\n.measure back v(a) at=250p\n"
        impedance = z if not extra else 100*z/(100+z)
        check(run(test, f"T2.z0={z}"), "back", impedance/(72.013+impedance))


def topology():
    # Open stub at the launch junction sees +1 reflection, then the parallel
    # matched source and line give -1/3 on each subsequent visit.
    stub = RAMP + """Tstub a 0 tap 0 td=315p z0=50
.tran to=3.2n
.measure tap v(tap) at=1n
.measure initial v(b) at=1.8n
.measure first v(b) at=2.3n
.measure second v(b) at=3.05n
"""
    for options in [(), ("--generic",)]:
        result = run(stub, "Rl.r=50", options=options)
        check(result, "tap", 2/3)
        check(result, "initial", 1/3)
        check(result, "first", 5/9)
        check(result, "second", 13/27)

    # Explicit nonzero return references and DC bias, cascaded sections.
    floating = """Vn n 0 0.3
Vm m 0 -0.1
V1 d n pwl(0 1 0.5n 1 0.6n 2)
Rs d a 50
T1 a n mid 0 z0=50 td=275p
T2 mid 0 b m z0=50 td=625p
Rl b m 100
"""
    dc = run(floating + ".op\n.measure dc v(b,m)\n.measure draw i(V1)\n")
    check(dc, "dc", 2/3)
    check(dc, "draw", -1/150)
    tran = run(floating + """.tran to=3n
.measure bias v(b,m) at=0
.measure before v(b) at=1.39n
.measure edge v(b,m) rise=1 level=1
.measure after v(b,m) at=2n
""")
    check(tran, "bias", 2/3)
    check(tran, "before", 2/3-.1)
    check(tran, "edge", 1.45e-9, 1e-20)
    check(tran, "after", 4/3)

    # One bit every round trip. The load obeys v[k] = 9/8*b[k] - v[k-1]/4.
    history = """Vdrive d 0 pulse(0 1 1n 125p 125p 875p 2n)
Rs d a 16.666666666666668
T1 a 0 b 0 td=0.5n z0=50
Rl b 0 150
.tran to=6.25n
.measure final v(b) at=6n
.measure high v(b) max
"""
    data = run(history)
    check(data, "final", 1.19970703125)
    check(data, "high", 1.19970703125)

    # A current source driving an ideal inverting amplifier and a shorted end.
    active = """I1 0 s pwl(0 0 0.5n 0 0.6n 1m)
R1 s 0 1k
E1 out 0 s 0 -1
R2 out a 50
T1 a 0 b 0 z0=50 td=0.5n
Vsense b 0 0
.tran to=2n
.measure near v(a) at=1n
.measure far i(Vsense) at=1.2n
.measure end v(a) at=2n
"""
    data = run(active)
    check(data, "near", -.5)
    check(data, "far", -.02)
    check(data, "end", 0)


def dc_contact():
    # The lossless line carries the same current as the 10 uOhm contact.
    # The refined node vector cannot be used to read the line branch.
    deck = """Vin in 0 1
R1 in p 10u
T1 p 0 out 0 z0=50 td=1n
R2 out 0 10k
.measure draw i(Vin)
.measure delta v(in,p)
.measure level v(out)
"""
    def verify(point, supply):
        current = supply / (1e4 + 1e-5)
        check(point, "draw", -current, 1e-15)
        check(point, "delta", current * 1e-5, 1e-19)
        check(point, "level", current * 1e4)

    verify(run(deck + ".op\n"), 1)
    points = run(deck + ".dc Vin 0 1 .5\n")["sweep"]["points"]
    for point, supply in zip(points, (0, .5, 1), strict=True):
        verify(point, supply)


def biased_coil():
    # The DC line is a short. At 50 mV across 50 ohms I = Isat, so
    # the incremental inductance is L0 / cosh(1)^2. Exercise the AC path
    # both fresh and with cached derivatives while the line phase changes.
    base = """V1 source 0 dc 50m ac 1
T1 source 0 load 0 z0=50 td=1n
L1 load 0 l0=1u isat=1m rser=50
"""
    dc = run(base + ".op\n.measure current i(L1)\n")
    check(dc, "current", 1e-3)
    deck = base + """.ac freq=1G
.measure load_real v(load) real
.measure load_imag v(load) imag
.measure current i(L1) mag
"""
    freqs = [1e9, 5e8, 2.5e8]
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "termination.cir"
        path.write_text(deck)
        batch = "".join(f'{i} "{path if i == 0 else "-"}" ac.freq={f}\n'
                        for i, f in enumerate(freqs))
        proc = subprocess.run([MIRCH, "--stream", "--reuse"], input=batch, text=True,
                              capture_output=True, timeout=10, check=True)
        points = list(map(json.loads, proc.stdout.splitlines()))
    assert len(points) == len(freqs)
    for f, saved in zip(freqs, points):
        fresh = run(deck, f"ac.freq={f}")
        assert fresh["results"] == saved["results"], (fresh, saved)
        angle = math.tau*f*1e-9
        z = 50 + 1j*math.tau*f*1e-6/math.cosh(1)**2
        current = 1/(z*math.cos(angle) + 50j*math.sin(angle))
        check(fresh, "load_real", (current*z).real)
        check(fresh, "load_imag", (current*z).imag)
        check(fresh, "current", abs(current))
    delayed = run(base + ".tran to=3n\n.measure current i(L1) at=3n\n")
    check(delayed, "current", 1e-3)


def storage():
    # A matched source absorbs all returns. The far load is driven by the
    # retarded Thevenin ramp through Z. Its RC time constant is 100/3 ps.
    data = run(RAMP + """C1 b 0 1p
.tran to=3n rtol=1e-5
.measure v1 v(b) at=1.55n
.measure v2 v(b) at=1.6n
.measure v3 v(b) at=1.7n
.measure back v(a) at=2.7n
""")
    if data["stats"]["method"] != "line-sdirk2" or not data["stats"]["rejected"]:
        raise ValueError("expected a rejected attempt before the accepted wave")
    for name, u in [("v1", .5), ("v2", 1.), ("v3", 2.), ("back", 2.)]:
        target = (min(u,1) + math.expm1(-3*min(u,1))/3 * math.exp(-3*max(0,u-1))) * 2/3
        check(data, name, target, 1e-5)

    # Solve KCL directly for the loaded plateau using a monotone bisection.
    vt = 1.380649e-23 * 300.15 / 1.602176634e-19
    lo, hi = 0., 1.
    for _ in range(80):
        v = (lo+hi)/2
        if (1-v)/50 > v/100 + 1e-14*math.expm1(v/vt):
            lo = v
        else:
            hi = v
    result = run(RAMP + """Dclamp b 0 md
.model md d (is=1e-14)
.tran to=3n
.measure clamp v(b) at=2n
.measure back v(a) at=3n
""")
    for name in ("clamp", "back"):
        check(result, name, lo, 1e-6)


def charged_clamp():
    # A 50 ohm source absorbs every return. At the load, the drive
    # reaches the junction through Z0 + RS = 51 ohms after one flight.
    # Integrate just this scalar KCL in elapsed ps by explicit RK4,
    # including dQ/dv from both depletion and diffusion charge.
    vt = 1.380649e-23 * 300.15 / 1.602176634e-19

    def drive(t):
        return 2*min(1, t/50)

    def slope(t, v):
        i = 1e-14*math.expm1(v/vt)
        cj = 2e-12*(1/math.sqrt(1-v) if v <= .5 else math.sqrt(2)*(.5+v))
        return 1e-12*((drive(t)-v)/51-i)/(cj + 100e-12*(i+1e-14)/vt)

    def response(h):
        far = {}
        v = 0.
        for k in range(round(400/h)):
            t = k*h
            a = slope(t, v)
            b = slope(t+h/2, v+h*a/2)
            c = slope(t+h/2, v+h*b/2)
            d = slope(t+h, v+h*c)
            v += h*(a+2*b+2*c+d)/6
            if t+h in (25, 50, 75, 150, 400):
                far[int(t+h)] = v + (drive(t+h)-v)/51
        return far

    coarse, target = response(1/8), response(1/16)
    assert max(abs(coarse[t]-target[t]) for t in target) < 1e-10
    base = """Vdrive d 0 pwl(0 0 50p 2)
Rs d a 50
T1 a 0 b 0 z0=50 td=200p
D1 b 0 md
.model md d (is=1e-14 n=1 rs=1 cjo=2p tt=100p bv=5)
.tran to=850p
.measure before v(b) at=199p
.measure quiet v(a) at=399p
"""
    for t in target:
        base += f".measure far{t} v(b) at={t+200}p\n.measure back{t} v(a) at={t+400}p\n"
    for tol, step, bound in [(1e-3, "50p", 5e-4), (1e-6, "5p", 1e-6)]:
        data = run(base, f"tran.rtol={tol}", f"tran.atol={tol*1e-3}", f"tran.maxstep={step}")
        assert data["stats"]["method"] == "line-sdirk2" and data["stats"]["rejected"]
        far_only = "\n".join(line for line in base.splitlines()
                              if "v(a)" not in line)
        fast = run(far_only, f"tran.rtol={tol}", f"tran.atol={tol*1e-3}", f"tran.maxstep={step}")
        assert fast["stats"]["method"] == "line-matched", fast
        check(fast, "before", 0)
        check(data, "before", 0)
        check(data, "quiet", 1)
        for t, far in target.items():
            # The near port sees the present 1 V launch plus the
            # reflection from the opposite port one flight earlier.
            check(fast, f"far{t}", far, bound)
            check(data, f"far{t}", far, bound)
            check(data, f"back{t}", 1 + far - drive(t)/2, bound)

    # At exactly -BV the model draws -IBV. The two resistances
    # add another 51 mV to the drive needed for 1 mA.
    reverse = run("""Vdrive d 0 pwl(0 0 50p -1.051)
Rs d a 50
T1 a 0 b 0 z0=50 td=200p
D1 b 0 md
.model md d (is=1e-14 rs=1 bv=1 ibv=1m)
.tran to=500p
.measure far v(b) at=300p
.measure current i(D1) at=300p
.measure back v(a) at=500p
""")
    check(reverse, "far", -1.001, 1e-7)
    check(reverse, "current", -.001, 1e-9)
    check(reverse, "back", -1.001, 1e-7)


def compiled_loads():
    # Two sections sharing an attenuator exercise the split channel
    # topology. A matched pi pad with shunts 150 ohms and series
    # 37.5 ohms presents 50 ohms at either end and halves the wave.
    split = """Vdrive d 0 pwl(0 0 50p 1)
Rs d a 50
T1 a 0 p 0 z0=50 td=125p
Ra p 0 150
Rx p q 37.5
Rb q 0 150
T2 q 0 b 0 z0=50 td=125p
B1 b 0 I={1m*tanh(5*V(b))}
.tran to=1n
.measure before v(b) at=249p
.measure plateau v(b) at=950p
"""
    data = run(split)
    check(data, "before", 0)
    v = data["results"]["plateau"]["value"]
    assert abs(v + .05*math.tanh(5*v) - .5) < 1e-6, data

    # A JFET at VGS = -2 V is off. After the delayed gate ramp,
    # ID = beta*(0-Vto)^2 = 2.25 mA, with VDS > 1.5 V.
    jfet = """Vdd vdd 0 5
V1 d 0 pulse(-2 0 0 50p 50p 1n 4n)
Rs d a 50
T1 a 0 b 0 z0=50 td=200p
J1 out b 0 jf
Rd vdd out 1k
.model jf njf (beta=1m vto=-1.5)
.tran to=500p
.measure off v(out) at=199p
.measure on v(out) at=300p
"""
    data = run(jfet)
    check(data, "off", 5, 1e-9)
    check(data, "on", 2.75, 1e-8)

    # The matched load must reproduce the launch one flight later, even
    # when recovering the capacitor current requires one-sided slopes.
    clipped = """B1 a 0 V={limit(time/1n,.1,.8)}
T1 a 0 b 0 z0=50 td=1n
Rl b 0 50
.tran to=2n
.measure launch v(a) at=.5n
.measure mid v(b) at=1.5n
.measure high v(b) at=2n
"""
    loaded = run("C1 a 0 1p\n" + clipped + ".measure drive i(B1) at=.5n\n", options=("--generic",))
    check(loaded, "drive", -(.5/50 + 1e-12/1e-9))
    for smooth in (run(clipped), loaded):
        check(smooth, "launch", .5)
        check(smooth, "mid", .5)
        check(smooth, "high", .8)

    # An explicit comparison can be located but the two resulting
    # branches in this feedback loop have no consistent state.
    chatter = run(RAMP + "B1 b 0 I={if(v(b)>.5,1m,0)}\n.tran to=3n\n", status="failed")
    assert chatter["error"]["code"] == "E_SWITCH", chatter
    for truth in ("v(a) ? 1m : 0", "if(v(a)>.5,if(v(b),1m,0),0)"):
        result = run(RAMP + "B1 b 0 I={" + truth + "}\n.tran to=3n\n", status="failed")
        assert result["error"]["code"] == "E_ANALYSIS" and "switching predicate" in result["error"]["message"], result


def smooth_history():
    # A damped source starts at a nonzero phase. The prehistory is its
    # DC value. Each change reaches the load through successively
    # reflected images of the source, including negative echoes.
    def delta(ns):
        t = max(0., ns-.2)
        phase = math.radians(42)
        return .9*(math.exp(-.8*t)*math.sin(4*math.pi*t+phase)-math.sin(phase))

    times = [.21, .43, .49, .713, 1.196, 1.733, 2.]
    for drive, load, rs, rl in [
        ("Vd d 0 sin(.15 .9 2G .2n 8e8 42)\nRs d a 25", "Rl b 0 100", 25, 100),
        ("Id 0 a sin(3m 18m 2G .2n 8e8 42)\nRs a 0 50", "B1 b 0 I={v(b)/25}", 50, 25),
        ("Vd d 0 sin(.15 .9 2G .2n 8e8 42)\nRs d a 50", "B1 b 0 I={v(b)/50}", 50, 50),
    ]:
        deck = f"""{drive}
T1 a 0 b 0 z0=50 td=230p
{load}
.tran to=2n rtol=1e-5 atol=1e-8
"""
        for i, t in enumerate(times):
            deck += f".measure v{i} v(b) at={t}n\n"
        data = run(deck)
        dc = (.15+.9*math.sin(math.radians(42)))*rl/(rs+rl)
        g = (rl-50)/(rl+50)
        ratio = g*(rs-50)/(rs+50)
        for i, t in enumerate(times):
            changes = sum(ratio**k * delta(t-(2*k+1)*.23) for k in range(5))
            check(data, f"v{i}", dc + changes*50/(rs+50)*(1+g), 1.2e-5)

    # A moving load reflects even with a constant launcher. With C
    # ramping at 2 mS, d(Cv)/dt=(1-v)/50 gives a power of C, not
    # the exponential of a fixed RC. The matched launch absorbs the
    # return. The source must supply 1 pC, one flight behind the load.
    data = run("""V1 d 0 1
Rs d a 50
T1 a 0 b 0 z0=50 td=230p
C1 b 0 c0=1p c1=2p t0=.15n t1=.65n
.tran to=2n rtol=1e-5 atol=1e-8
.measure far v(b) at=.49n
.measure before v(a) at=.3n
.measure near v(a) at=.72n
.measure area i(V1) integral
""")
    for name in ("near", "far"):
        check(data, name, (10+1.68**-11)/11, 5e-6)
    check(data, "before", 1)
    check(data, "area", -1e-12, 2e-17)


def switched_history():
    # At the matched source a change in load voltage returns one
    # flight later, then disappears. Initial and final line energies
    # coincide so all supplied work must become heat in Rs and S1.
    base = """Vdd d 0 1
Rs d a 50
T1 a 0 b 0 z0=50 td=1n
Vg g 0 pwl(0 0 1n 1 2n 0)
S1 b 0 g 0 contact
.model contact sw(ron=50 roff=150 vt=.5)
"""
    checks = """.tran to=3n
.measure near v(a) at=1n
.measure far v(b) at=1n
.measure near2 v(a) at=2n
.measure far2 v(b) at=2n
.measure draw i(Vdd) integral
.measure heat p(Rs) integral
.measure ret v(a) fall=1 level=.625
"""
    loss = ".measure sink i(S1) integral\n.measure work p(S1) integral\n"
    data = run(base + checks + loss)
    check(data, "sink", 20e-12, 1e-24)
    check(data, "work", 12.5e-12, 1e-24)
    # The same law expressed as a current sink, and a W control
    # sensing a voltage source current. Both inputs close at .5 ns.
    b = base.replace("S1 b 0 g 0 contact", "B1 b 0 I={if(v(g)>.5,v(b)/50,v(b)/150)}")
    w = base.replace("S1 b 0 g 0 contact", "W1 b 0 Vg contact\nRg 0 g 1k")
    w = w.replace("Vg g 0 pwl(0 0 1n 1", "Vg g 0 pwl(0 0 1n -1")
    w = w.replace("sw(ron", "csw(ron").replace("vt=.5", "it=.5m")
    for result in (data, run(b+checks), run(w+checks+loss.replace("S1", "W1"))):
        check(result, "near", .75)
        check(result, "far", .5)
        check(result, "near2", .5)
        check(result, "far2", .75)
        check(result, "ret", 1.5e-9, 1e-22)
        check(result, "draw", -20e-12, 1e-24)
        check(result, "heat", 7.5e-12, 1e-24)
    # DC must settle the switch before initializing both line waves.
    dc = base.replace("pwl(0 0 1n 1 2n 0)", "1")
    check(run(dc+".op\n.measure amp i(S1)\n"), "amp", .01)
    check(run(dc+".tran to=3n\n.measure v v(b) at=2n\n"), "v", .5)

    # A clamped launch reflects with coefficient -1 even though the
    # near voltage is fixed. Its returning front trips a comparator,
    # producing a second launch on a line of different flight time.
    data = run("""B1 a 0 V={if(time>.25n,1,0)}
T1 a 0 b 0 z0=50 td=.5n
Rl b 0 100
B2 d 0 V={if(v(b)>1,2,0)}
T2 d 0 e 0 z0=50 td=.3n
R2 e 0 50
.tran to=3n maxsteps=128
.measure first v(b) at=1n
.measure second v(b) at=2n
.measure third v(b) at=3n
.measure high v(e) at=1.1n
.measure low v(e) at=2.1n
.measure rise v(e) rise=1 level=1
.measure fall v(e) fall=1 level=1
""")
    for key, v in zip(("first","second","third","high","low"), (4/3, 8/9, 28/27, 2, 0)):
        check(data, key, v)
    check(data, "rise", 1.05e-9, 1e-22)
    check(data, "fall", 2.05e-9, 1e-22)

    # A neighboring PWL corner forces a solve on the post-jump
    # plateau. At the receiver both times round to the same timestamp.
    # Compare against the pending right limit, then verify a real
    # second jump still fails rather than silently losing a pulse.
    edge = """B1 a 0 V={if(time>0.5n,1,0)}
Vp g 0 pwl(0 0 5.000000000000002e-10 1 6n 1)
R2 g a 50
T1 a 0 b 0 z0=50 td=5n
R1 b 0 50
.tran to=6n
.measure rise v(b) rise=1 level=.5
.measure high v(b) at=5.75n
"""
    data = run(edge)
    check(data, "rise", 5.5e-9, 1e-22)
    check(data, "high", 1)
    pulse = edge.replace("0.5n,1", "0.5n,if(time>5.000000000000003e-10,0,1)")
    assert run(pulse, status="failed")["error"]["code"] == "E_TIME_RESOLUTION"

    # The first front charges the remote 2 pF through Z. Hold its
    # voltage across the instantaneous event and count the extra
    # line charge C_line = TD/Z = 10 pF when settled.
    data = run("""B1 d 0 V={if(time>.2n,1,0)}
Rs d a 50
T1 a 0 b 0 z0=50 td=.5n
C1 b 0 2p
.tran to=3n rtol=1e-5 atol=1e-8
.measure far v(b) at=.8n
.measure near v(a) at=1.3n
.measure edge v(b) rise=1 level=.5
.measure charge i(Rs) integral
""")
    for name in ("near", "far"):
        check(data, name, 1-math.exp(-1), 1e-5)
    check(data, "edge", (.7+.1*math.log(2))*1e-9, 1e-15)
    check(data, "charge", 12e-12, 1e-16)


def monotone_history():
    # Two matched 50 ohm branches present 25 ohms at the junction.
    # The return is -1/3 of the incident wave. Each receiver sees
    # 2/3 of the RC launch, after one more flight.
    star = """V1 d 0 pwl(0 0 .1n 0 .2n 1)
Rs d a 50
Ca a 0 4p
T1 a 0 h 0 z0=50 td=1n
T2 h 0 b 0 z0=50 td=.3n
T3 h 0 c 0 z0=50 td=.4n
Rb b 0 50
Rc c 0 50
.tran to=2.5n
.measure receive v(b) at=1.5n
.measure return v(a) at=2.2n
"""
    # At ramp end (one time constant), launch = exp(-1)/2.
    # The echo passes through that same RC filter again, giving
    # half the integral of 1-(1+t)exp(-t) on [0,1].
    for options in ((), ("--generic",)):
        data = run(star, options=options)
        check(data, "receive", math.exp(-1)/3, 2e-6)
        check(data, "return", .5-(3/math.e-1)/6, 2e-6)
        assert ("40%" in data["stats"]["dispatch"]) == (not options)

    # Before a return can reach a, the source sees 1 kΩ in parallel
    # with Z. At b the incident ramp response gains (1 + reflection).
    deck = """Idrive 0 a pulse(0 2m 20n 20n 20n 4u 10u)
Ra a 0 1k
C1 a 0 80p
T1 a 0 b 0 Z0=300 TD=10n
Rb b 0 1k
.tran to=9u maxstep=60n rtol=1e-5 atol=1e-9
.measure first v(b) at=45n
.measure high v(b) at=4u
.measure low v(b) at=8u
.measure area v(b) integral
"""
    r = 1000*300/1300
    tau = r*80e-12
    first = 2000/1300 * r * 2e-3/20e-9 * (15e-9 + tau*math.expm1(-15e-9/tau))
    # Full pulse area follows from the DC transimpedance of 500 Ω.
    # A 9 µs window covers 900 flights. Without coalescing the knots,
    # each edge of the original ramp costs tens of thousands of steps.
    compressed = run(deck, "tran.maxsteps=25000")
    assert "monotone" in compressed["stats"]["dispatch"], compressed["stats"]
    whole = run(deck, options=("--generic",))
    assert "monotone" not in whole["stats"]["dispatch"], whole["stats"]
    # The equivalent compiled load used to disable interpolation only
    # when tracing. The trace must retain the returning wave at a.
    compiled = deck.replace("Rb b 0 1k", "Bload b 0 I={.001*V(b)}")
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "reflections.csv"
        traced = run(compiled, "tran.maxsteps=25000", options=("--trace", path))
        with path.open() as f:
            plateau = next(row for row in csv.DictReader(f) if float(row["time"]) >= 3e-6)
        assert abs(float(plateau["v(a)"]) - 1) < 1e-8, plateau
    for data in (compressed, whole, traced):
        check(data, "first", first, 1e-6)
        check(data, "high", 1, 1e-8)
        check(data, "low", 0, 1e-8)
        check(data, "area", 4.02e-6, 5e-12)

    # A small reversal and a change of slope riding a large common
    # voltage must both survive. Neither exceeds the voltage tolerance.
    tiny = run("""V1 a 0 pwl(0 1 1n 1.000000002 2n 1.000000003 3n 1)
Ca a 0 1f
T1 a 0 b 0 z0=50 td=4n
Rb b 0 50
.tran to=8n maxstep=125p
.measure knee v(b) at=5n
.measure peak v(b) max
""")
    check(tiny, "knee", 1.000000002, 1e-14)
    check(tiny, "peak", 1.000000003, 1e-14)


def integral_history():
    # A triangular control sweeps the instantaneous frequency 0→1→0 GHz.
    # The integral of the control ramp gives a quarter cycle at the
    # first delayed sample, including the 1/8-cycle initial phase.
    oscillator = """Vstart in 0 pwl(0 0 1n 1 2n 0)
B1 a 0 V={sin(2*pi*idt(1G*v(in),.125))}
T1 a 0 b 0 z0=50 td=.5n
Rl b 0 50
.tran to=3n rtol=1e-5 atol=1e-8 maxstep=20p
.measure before v(b) at=.2n
.measure mid v(b) at=1n
.measure rev v(b) at=1.5n
.measure end v(b) at=2.5n
"""
    data = run(oscillator)
    for key, v in zip(("before","mid","rev","end"), (math.sqrt(.5), 1, -math.sqrt(.5), math.sqrt(.5))):
        check(data, key, v, 1e-5)
    refused = run(oscillator.replace("idt(1G*v(in),.125)", "ddt(v(in))"), status="failed")
    assert refused["error"]["code"] == "E_ANALYSIS" and "ddt" in refused["error"]["message"]

    # A behavioral integrator closes the loop on the load itself.
    # Its current is that of a 50 nH inductor, so L/Z = 1 ns.
    deck = """V1 d 0 pwl(0 0 1n 1)
Rs d a 50
T1 a 0 b 0 z0=50 td=.5n
B1 b 0 I={idt(v(b)/50n)}
.tran to=3n rtol=1e-6 atol=1e-9 maxstep=20p
.measure early v(b) at=1n
.measure high v(b) at=1.5n
.measure late v(b) at=2.5n
"""
    for data in (run(deck), run(deck,options=("--generic",))):
        check(data, "early", 1-math.exp(-.5), 1e-6)
        check(data, "high", 1-math.exp(-1), 1e-6)
        check(data, "late", (1-math.exp(-1))*math.exp(-1), 1e-6)

    # A gate reads both the delayed step and an independent clock.
    # Only one nanosecond contributes. Preserve the accumulated state
    # at each change, including the arrival itself.
    data = run("""B1 d 0 V={if(time>.25n,1,0)}
Rs d a 50
T1 a 0 b 0 z0=50 td=.5n
Rl b 0 50
Bsum z 0 V={idt(if((v(b)>.25)&(time<1.75n),v(b)/1n,0),.25)}
.tran to=2.25n
.measure before v(z) at=.5n
.measure during v(z) at=1.2n
.measure after v(z) at=2.25n
""")
    check(data, "before", .25)
    check(data, "during", .475)
    check(data, "after", .75)


def matched_source():
    # A tiny delay need not constrain SDIRK stages when the matched
    # source absorbs the only return. Keep both histories observable,
    # including the final partial ramp and a negative reflection.
    for r in (25, 50, 100):
        rho = (r-50)/(r+50)
        short = RAMP + """.tran to=1n maxstep=10p maxsteps=200
.measure near v(a) at=.55n
.measure far v(b) at=.55n
.measure drawn i(Vdrive) at=.55n
"""
        fast = run(short, "Rl.r="+str(r), "T1.td=10f", "tran.method=sdirk2")
        assert fast["stats"]["method"] == "line-sdirk2", fast
        assert "exact launch" in fast["stats"]["dispatch"]
        check(fast, "near", (.5+rho*.4998)/2)
        check(fast, "far", (1+rho)*.4999/2)
        check(fast, "drawn", (rho*.4998-.5)/100)
    mid = run(RAMP+".tran to=.55n\n.measure near v(a) at=.55n\n",
              "T1.td=1p", "tran.method=sdirk2")
    check(mid, "near", (.5+.48/3)/2)
    for load in ("Rs.r=50.0001", "Rl.r=100"):
        extra = "Rtap b 0 100\n" if load.startswith("Rl") else ""
        mismatch = run(extra+short, load, "T1.td=10f", "tran.method=sdirk2", status="failed")
        assert mismatch["error"]["code"] == "E_STEPS", mismatch

    # A billion flights, but no observable return. The far side sees a
    # retarded Thevenin source through 50 ohms. The linear B load is
    # equivalent to a 100 ohm resistor.
    base = RAMP.replace("Rl b 0 100", "Bload b 0 I={.01*V(b)}")
    long = base + """.tran to=1m maxsteps=64
.measure far v(b) at=1m
.measure edge v(b) rise=1 level=.3333333333333333
"""
    fast = run(long, "T1.td=1p")
    assert fast["stats"]["method"] == "line-matched", fast
    check(fast, "far", 2/3)
    check(fast, "edge", 551e-12, 1e-20)
    limited = run(long, "T1.td=1p", options=("--generic",), status="failed")
    assert limited["error"]["code"] == "E_STEPS", limited

    # Restore the full return history for every path by which it can
    # be seen, including a behavioral control beyond the inline pins.
    short = ".tran to=4n\n.measure far v(b) at=3n\n"
    for control, probe, expected in [
        ("", "v(a)", 2/3),
        ("", "i(Vdrive)", -1/150),
        ("B1 m 0 V={I(Vdrive)}\n", "v(m)", -1/150),
        ("B1 m 0 V={V(d)+V(b)+V(a)}\n", "v(m)", 7/3),
    ]:
        result = run(base + control + short + f".measure seen {probe} at=3n\n")
        assert result["stats"]["method"] == "line-sdirk2", result
        check(result, "seen", expected)
    assert run(base + short, "Rs.r=50.0001")["stats"]["method"] == "line-sdirk2"
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "return.csv"
        result = run(base + short, options=("--trace", path))
        assert result["stats"]["method"] == "line-sdirk2", result
        with path.open() as f:
            final = list(csv.DictReader(f))[-1]
        assert abs(float(final["v(a)"])-2/3) < 1e-12

    # Removing the 10 ps flight cap here let an adaptive step jump
    # from 310 ps to 1 ns, missing a 1 V pulse at the 300 mV input.
    narrow = run("""V1 d 0 pwl(0 0 1n 1)
R1 d a 50
T1 a 0 b 0 z0=50 td=10p
Rl b 0 50
Bshape pulse 0 V={exp(-((V(b)-.3)/.005)*((V(b)-.3)/.005))}
.tran to=2n
.measure peak v(pulse) at=.61n
""")
    assert narrow["stats"]["method"] == "line-sdirk2", narrow
    check(narrow, "peak", 1, 1e-5)

    # A time expression has no source corners at its internal peak.
    # Resolve it explicitly and check both clocks.
    gaussian = run("""Bsrc a 0 V={exp(-((time-.6n)/.05n)*((time-.6n)/.05n))}
T1 a 0 b 0 z0=50 td=1n
R1 b 0 50
.tran to=2n maxstep=20p
.measure near v(a) at=.6n
.measure far v(b) at=1.6n
""")
    assert "maxstep" in gaussian["stats"]["dispatch"], gaussian
    for name in ("near", "far"):
        check(gaussian, name, 1, 1e-5)


def periodic():
    deck = Path(__file__).with_name("billion.cir").read_text()
    data = run(deck + ".measure never v(b) rise=1 level=0.5\n", status="incomplete")
    if data["stats"]["method"] != "line-periodic" or data["stats"]["steps"]:
        raise ValueError(data["stats"])
    if data["results"]["never"]["status"] != "no_crossing_in_window":
        raise ValueError("finite echoes cannot reach the asymptote")
    check(data, "leading", 1.99999999955, 1e-15)
    check(data, "trailing", 2.00000000015, 1e-15)
    check(data, "last", .5)
    check(data, "peak", .5)
    check(data, "area", .3-1e-10, 1e-15)
    check(data, "charge", -(.5e9+1/3)*.6e-9/150, 1e-17)

    # Negative round-trip product. Only every other echo exceeds the
    # limiting amplitude, even after it rounds to that same amplitude.
    base = deck.split(".measure")[0]
    data = run(base + """.measure odd v(b) rise=500000000 level=0.9375
.measure next v(b) rise=500000001 level=0.9375
""", "Rs.r=10", status="incomplete")
    check(data, "odd", 1.9999999976, 1e-15)
    if data["results"]["next"]["status"] != "no_crossing_in_window":
        raise ValueError(data)

    # Matched loads remain exact for arbitrary flight time. Detuning a
    # mismatched line, even slightly, must disable clock-aligned reuse.
    data = run(base + ".measure last v(b) rise=1000000000 level=0.125\n",
               "T1.td=731p", "Rl.r=50")
    check(data, "last", 1.999999999281, 1e-15)
    # A near-asymptotic contact lies within the echo remainder. The
    # bounded method must decline, triggering the deck's ordinary step cap.
    unresolved = run(deck + ".measure touch v(b) rise=1 level=.5\n",
                     "T1.td=1.000000001n", status="failed")
    if unresolved["error"]["code"] != "E_STEPS":
        raise ValueError(unresolved)


def long_splices():
    # Rs=Rl=150, Z=50. Forward pulses launch at 1/4 V, load
    # reflections at 1/8 V and subsequent round trips scale by 1/4.
    deck = Path(__file__).with_name("billion.cir").read_text()
    section = "T1 a 0 b 0 z0=50 td=1n"
    split = deck.replace(section, """T3 b 0 r 0 z0=50 td=250p
T2 0 r 0 q z0=50 td=500p
T1 a 0 q 0 z0=50 td=250p""")
    long = run(split + """.measure first v(q) at=1n
.measure back v(q) at=2.5n
.measure tap v(q) rise=1000000000 level=.2
.measure local v(q,q) max
.measure span v(a,b) at=1n
""")
    if long["stats"]["method"] != "line-bounded" or long["stats"]["steps"]:
        raise ValueError(long)
    check(long, "first", .25)
    check(long, "back", .125)
    check(long, "local", 0)
    check(long, "span", .25)
    check(long, "leading", 1.99999999955, 1e-15)
    # At q, the prior pulse's 1/6 V return overlaps the next
    # 1/3 V forward edge. Only 10 ps more is needed to reach 0.2 V.
    check(long, "tap", 1.99999999876, 1e-15)
    check(long, "charge", -(.5e9+1/3)*.6e-9/150, 1e-17)
    # The line estimator must decline branches and impedance edits.
    for changed in [split.replace("T2 0 r 0 q z0=50", "T2 0 r 0 q z0=51"),
                    split + "Rtap q 0 500\n"]:
        if run(changed, status="failed")["error"]["code"] != "E_STEPS":
            raise ValueError(changed)
    # Exercise an arbitrary phase, negative return and windowed
    # differential measurements against every actual PWL arrival.
    short = split.split(".tran")[0] + """.tran to=300n
.measure tap v(q) rise=51 level=.1
.measure low v(r,q) min from=21n to=145n
.measure peak v(q,b) max from=18n to=223n
.measure drop v(a,q) integral from=1.2n to=210.1n
.measure mixed v(d,r) at=162.37n
"""
    edits = ("Rs.r=17", "T2.td=613p")
    fast = run(short, *edits)
    if fast["stats"]["method"] != "line-bounded":
        raise ValueError(fast["stats"])
    with TemporaryDirectory() as tmp:
        direct = run(short, *edits, options=("--trace", Path(tmp)/"tap.csv"))
    for name, tol in [("tap",1e-18), ("low",1e-10), ("peak",1e-10), ("drop",1e-17), ("mixed",1e-10)]:
        check(fast, name, direct["results"][name]["value"], tol)


def detuned():
    deck = Path(__file__).with_name("billion.cir").read_text()
    data = run(deck, "T1.td=873p")
    if data["stats"]["method"] != "line-bounded":
        raise ValueError(data)
    for key,target in expected_detuned(10**9).items():
        tol = {"peak":1e-12,"last":1e-12,"charge":1e-17}.get(key,1e-15)
        check(data,key,target,tol)

    # Negative feedback, mixed phases and clipped windows against all
    # actual wave arrivals for a shorter case.
    short = deck.split(".tran")[0]+""".tran to=270n
.measure cross v(b) rise=51 level=.35 from=20n to=250n
.measure low v(a,b) min from=119.2n to=141n
.measure net i(Vdrive) integral from=8.9n to=264.72n
.measure point v(b) at=201.934n
"""
    edits = ("Rs.r=20","T1.td=2.391n")
    data = run(short,*edits)
    if data["stats"]["method"] != "line-bounded":
        raise ValueError(data)
    with TemporaryDirectory() as tmp:
        direct = run(short,*edits,options=("--trace",Path(tmp)/"wave.csv"))
    for key,tol in [("cross",1e-18),("low",1e-10),("net",1e-18),("point",1e-10)]:
        check(data,key,direct["results"][key]["value"],tol)


def compare_periodic(trials=12):
    # The trace forces ordinary wave propagation. Compare against the
    # geometric algorithm including arbitrary clipped windows and both signs.
    random = Random(45)
    with TemporaryDirectory() as directory:
        for i in range(trials):
            m = random.choice([1,2,4,8])
            rs = random.choice([5,50,75,150,300])
            rl = random.choice([15,25,100,150,321])
            delay = random.randint(0,2000)
            stop = random.randint(4,12)*2000*m+delay
            deck = f"""Vd d 0 pulse(-.25 1 {delay}p 137p 193p 260p {2*m}n)
Rs d a {rs}
T1 a 0 b 0 td=1n z0=50
Rl b 0 {rl}
.tran to={stop}p
"""
            for j,probe in enumerate(["v(d)", "v(a)", "v(b)", "v(a,d)", "v(0,b)", "i(Vd)"]):
                left = random.randint(0,stop-1)
                right = random.randint(left+1,stop)
                window = f"from={left}p to={right}p"
                level = -.0007 if j == 5 else .084
                for name, op in [("lo","min"),("hi","max"),("area","integral"),
                                 ("up",f"rise=2 level={level}"),("down",f"fall=1 level={level}")]:
                    deck += f".measure {name}{j} {probe} {op} {window}\n"
                deck += f".measure sample{j} {probe} at={left}p\n"
            deck += ".measure miss v(b) rise=7 level=8\n"
            fast = run(deck, status="incomplete")
            direct = run(deck, options=("--trace", Path(directory)/f"{i}.csv"), status="incomplete")
            if (fast["stats"]["method"], direct["stats"]["method"]) != ("line-periodic","line-pwl"):
                raise ValueError(deck)
            for key,answer in direct["results"].items():
                if fast["results"][key]["status"] != answer["status"]:
                    raise ValueError(f"case {i} status mismatch {key}, {deck}")
                if "value" in answer:
                    tol = {"s":1e-19,"A":1e-11,"V":1e-9,"C":1e-18,"V*s":1e-16}[answer["unit"]]
                    check(fast,key,answer["value"],tol)


def eye_witness():
    folder = Path(__file__).resolve().parents[2] / "lab/channel"
    args = [sys.executable, folder/"eye.py", folder/"pair.json", "--deck", "high",
            "--ramp", ".05", "--aperture", ".85", "1.3", "--jitter", ".05"]
    signal = subprocess.check_output(args, timeout=10, text=True)
    data = run(signal)
    check(data, "sample", .2580080293388657, 1e-10)
    subprocess.run([sys.executable, folder/"check_network.py", MIRCH], check=True, timeout=30)


def controls():
    # The line sees a continuous buffered ramp even though the local
    # capacitor current jumps. Its control voltage has a known slope.
    buffered = """V1 a 0 pwl(0 0 1n 1 2n 1)
C1 a 0 1p
E1 b 0 a 0 1
T1 b 0 c 0 z0=50 td=1.2n
Rl c 0 50
.tran to=2n
.measure after i(V1) at=1.000000001n
.measure trip i(V1) rise=1 level=-.5m
.measure far v(c) at=1.5n
"""
    answer = run(buffered)
    check(answer, "far", .3)
    check(answer, "after", 0, 1e-15)
    check(answer, "trip", 1e-9, 0)
    # A resistive control tap leaves the current's jump unresolved.
    answer = run(buffered.replace("E1 b 0 a", "Rtap a tap 1k\nE1 b 0 tap"), status="incomplete")
    check(answer, "far", .3)
    assert answer["results"]["after"] == {"status": "unresolved_jump", "unit": "A"}, answer
    assert answer["results"]["trip"] == {"status": "uncertain_crossing", "unit": "s"}, answer
    # Removing the buffer makes the line load visible directly.
    # On the matched line the 20 mA launch continues after C stops drawing.
    direct = buffered.replace("E1 b 0 a 0 1\nT1 b", "T1 a").replace("-.5m", "-20.5m")
    answer = run(direct + ".measure left i(V1) at=1n\n")
    check(answer, "left", -.021)
    check(answer, "after", -.020)
    check(answer, "trip", 1e-9, 0)
    assert answer["stats"]["sampling"]["trip"] == [[1e-9, 1e-9]], answer

    # Mirroring the same current directly into the port would launch
    # an unresolved voltage discontinuity into the history.
    launch = buffered.replace("E1 b 0 a 0 1", "F1 0 b V1 -2")
    failed = run(launch, status="failed")
    assert failed["error"]["code"] == "E_LINE" and "port voltage" in failed["error"]["message"]

    deck = RAMP + ".tran to=1 maxsteps=10\n.measure final v(b) at=1\n"
    answer = run(deck, "T1.td=1.2n", "T1.z0=50", "Rl.r=50")
    check(answer, "final", .5)
    limited = run(deck.replace("maxsteps=10", "maxsteps=2"), status="failed")
    if limited["error"]["code"] != "E_STEPS":
        raise ValueError(limited)
    # Both physical corners would land on a single binary64 timestamp.
    tiny = RAMP.replace("0.5n 0 0.6n", "1p 0 1.0000000001p")
    for option in [(), ("--generic",)]:
        result = run(tiny + ".tran to=2m\n", "T1.td=1m", options=option, status="failed")
        if result["error"]["code"] != "E_TIME_RESOLUTION":
            raise ValueError(result)

    with TemporaryDirectory() as directory:
        trace = Path(directory) / "trace.csv"
        run(RAMP + ".tran to=4n maxstep=123p\n", options=("--trace", trace))
        with trace.open() as f:
            rows = list(csv.reader(f))[1:]
        times = [float(row[0]) for row in rows]
        if times[0] != 0 or times[-1] != 4e-9 or any(
                not (0 < b-a < 123.0001e-12) for a,b in zip(times,times[1:])):
            raise ValueError(f"invalid trace grid {times[:10]}")


if __name__ == "__main__":
    try:
        reflections()
        sensitivity()
        coincident_samples()
        inherited_rounding()
        repeated_flights()
        simultaneous_arrivals(50, 75, 410e-12, 350e-12)
        simultaneous_arrivals(109.54451150103322, 85.28028654224417,
                              4.1079191812887455e-10, 3.5178118198675717e-10)
        splices()
        topology()
        dc_contact()
        biased_coil()
        storage()
        charged_clamp()
        compiled_loads()
        smooth_history()
        switched_history()
        monotone_history()
        integral_history()
        matched_source()
        controls()
        periodic()
        long_splices()
        detuned()
        compare_periodic()
        eye_witness()
    except Exception:
        print(f"Replay with python3 tests/line/check.py {MIRCH}", file=sys.stderr)
        raise
