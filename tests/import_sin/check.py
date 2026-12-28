"""A smooth drive must reach internal stages even over whole input periods."""
import cmath
import itertools
import json
import math
import subprocess
import sys


def solve(deck, *flags, status="ok"):
    p = subprocess.run([sys.argv[1], *flags, "-"], input=deck, capture_output=True,
                       text=True, timeout=10)
    report = json.loads(p.stdout)
    assert (p.returncode == 0) == (status == "ok") and report["status"] == status, (p, deck)
    return {name: r["value"] for name, r in report.get("results", {}).items()}


def response():
    # Two opposing simultaneous excitations. The current adds a second
    # sine at twice the frequency. Their RC startup terms have to survive.
    deck = """V1 in 0 sin(0.2 1 1k)
I1 out 0 sin(0 0.25m 2k)
R1 in out 1k
C1 out 0 100n
.tran to=2m
.measure edge v(in) rise=2 level=0.7
"""
    times = [j*25e-6 for j in range(81)]
    deck += "".join(f".measure v{j} v(out) at={t:.12g}\n" for j, t in enumerate(times))

    def exact(t, frequency):
        w = math.tau * frequency
        r = w * 1e-4
        return (math.sin(w*t) + r*(math.exp(-t/1e-4) - math.cos(w*t))) / (1+r*r)

    for flags in [(), ("--generic",)]:
        result = solve(deck, *flags)
        assert abs(result["edge"] - 13e-3/12) < 2e-9, result["edge"]
        for j, t in enumerate(times):
            expected = .2 + exact(t, 1000) - .25*exact(t, 2000)
            assert abs(result[f"v{j}"] - expected) < 1.5e-5, (t, result[f"v{j}"], expected)


def nonlinear():
    # Voltage imposed directly on Shockley diode. Branch current has
    # a nonlinear closed form, also exercising stage Newton residuals.
    result = solve("""V1 x 0 SIN(.4 .16 1k) ac 1
D1 x 0 d
.model d d(is=1e-14)
.tran to=1m
.measure peak i(V1) at=250u
""")
    vt = 300.15 * 1.380649e-23 / 1.602176634e-19
    assert math.isclose(result["peak"], -1e-14*math.expm1(.56/vt), rel_tol=2e-5), result


def projected():
    # Constrained storage. Voltage source current and inductor voltage
    # both contain a derivative. At t=0 return the arriving DC value.
    for devices, probe, scale, injection in [
        ("V1 x 0 sin(0 1 1k)\nC1 x 0 1u\nI1 0 x sin(0 .1m 2k)", "i(V1)", -1e-3, 1e-4),
        ("I1 0 x sin(0 1 1k)\nL1 x 0 1m", "v(x)", 1, 0),
    ]:
        times = [0, 1e-9, .000125, .00025, .0004, .0005, .00075, .002]
        samples = "".join(f".measure p{k} {probe} at={t}\n" for k, t in enumerate(times))
        values = solve(devices + "\n.tran to=2m\n" + samples)
        for k, t in enumerate(times):
            phase = math.tau * 1000*t
            target = scale*math.tau*math.cos(phase) + injection*math.sin(2*phase) if t else 0
            assert abs(values[f"p{k}"] - target) < 7e-5*abs(scale), (t, values, target)


def damped():
    # Solve tau * V' + V = Vs as the sum of a complex forced response
    # and a free exponential selected by the pre-delay operating point.
    tau = 1e-4
    s = complex(-500, math.tau*1000)
    phasor = cmath.rect(1, math.pi/3)
    forced = phasor/(1+s*tau)
    times = [j*25e-6 for j in range(41)]
    samples = "".join(f".measure p{k} v(out) at={t:.12g}\n" for k, t in enumerate(times))
    deck = """V1 in 0 SIN(.2, 1, 1k, 100u, 500, 60)
R1 in out 1k
C1 out 0 100n
.tran to=1m
"""
    for method in ("auto", "bdf"):
        result = solve((deck + samples).replace(".tran", ".tran method="+method))
        for k, t in enumerate(times):
            u = max(t-1e-4, 0)
            expected = .2 + (forced*cmath.exp(s*u) + (phasor-forced)*math.exp(-u/tau)).imag
            assert abs(result[f"p{k}"]-expected) < 2e-5, (method, t, result[f"p{k}"], expected)

    # A million nominal cycles before the trigger or after exponential
    # underflow should not exhaust the step budget.
    for method in ("auto", "bdf"):
        for delay, damping, end in [(1., 0., 1.00000025), (.0001, 1e8, 1.)]:
            result = solve(f"""V1 in 0 sin(.2 1 1Meg {delay} {damping} 60)
R1 in 0 1k
.tran to={end} method={method} maxsteps=3000
.measure before v(in) at={delay}
.measure final v(in) at={end}
""")
            u = end-delay
            expected = .2 + (phasor*cmath.exp(complex(-damping, math.tau*1e6)*u)).imag
            assert math.isclose(result["before"], .2+phasor.imag, abs_tol=1e-12)
            assert math.isclose(result["final"], expected, abs_tol=1e-10), (method, result)


def launch():
    # A voltage-clamped capacitor and a current-fed inductive island
    # jump simultaneously at TD. Each of two RL paths has L/R = 1 ms.
    # Their equivalent is 1 H in series with 1 kOhm.
    deck = """V1 a 0 sin(.2 1 1000 100u 500 60)
C1 a 0 1u
I1 0 b sin(0 1m 1000 100u 500 60)
L1 b c 2
R1 c 0 2k
R2 b d 2k
L2 d 0 2
.tran to=350u
"""
    times = [0, .0001, .0001000001, .00015, .00025, .00035]
    for j, t in enumerate(times):
        for name, probe in [("source", "i(V1)"), ("cap", "i(C1)"), ("coil", "v(b)")]:
            deck += f".measure {name}{j} {probe} at={t}\n"
    for method in ("auto", "bdf"):
        result = solve(deck.replace(".tran", ".tran method="+method))
        for j, t in enumerate(times):
            u = max(t-1e-4, 0)
            s = complex(-500, math.tau*1000)
            ac = cmath.rect(1, math.pi/3)*cmath.exp(s*u)
            slope = (s*ac).imag if u > 0 else 0
            for name, goal in [("source", -1e-6*slope), ("cap", 1e-6*slope),
                               ("coil", ac.imag+1e-3*slope)]:
                value = result[f"{name}{j}"]
                assert abs(value-goal) < (7e-5 if name == "coil" else 7e-8), (method, t, name, value, goal)


def coupled():
    # Unequal RL branches, both signs of mutual inductance M. KCL
    # i1+i2=I and equal terminal voltage give a single ODE:
    # (L1+L2-2M)i1' + (R1+R2)i1 = R2*I + (L2-M)*I'.
    times = [1e-4+i*25e-6 for i in range(21)]
    # Supplying methods after the binary requests the wider matrix.
    methods = sys.argv[2:] or ["auto", "bdf"]
    cases = itertools.product([200, 2200, 20000], [.5, 2.5], [-.85, 0, .85], [60, -135])
    if not sys.argv[2:]:
        cases = [(20000, .5, k, 60) for k in (-.85, .85)]
    for r, l, k, phase in cases:
        deck = f"""I1 0 x sin(0 1m 1k 100u 500 {phase})
L1 x a 1
R1 a 0 1k
R2 x b {r}
L2 b 0 {l}
K1 L1 L2 {k}
.tran to=1m rtol=1e-6
"""
        deck += "".join(f".measure p{i} v(x) at={t:.12g}\n" for i, t in enumerate(times))
        m = k*math.sqrt(l)
        s = complex(-500, math.tau*1000)
        drive = cmath.rect(.001, math.radians(phase))
        tau = (1+l-2*m)/(1000+r)
        forced = drive*(r+(l-m)*s)/((1000+r)*(1+tau*s))
        initial = r/(1000+r)*drive.imag
        for method in methods:
            values = solve(deck.replace(".tran", ".tran method="+method))
            for i, t in enumerate(times):
                u = t-1e-4
                ac = forced*cmath.exp(s*u)
                free = (initial-forced.imag)*math.exp(-u/tau)
                di1 = (s*ac).imag-free/tau if i else 0
                di = (s*drive*cmath.exp(s*u)).imag if i else 0
                expected = 1000*(ac.imag+free) + (1-m)*di1 + m*di
                value = values[f"p{i}"]
                assert abs(value-expected) < 4e-5, (method, r, l, k, phase, t, value, expected)


def boundaries():
    deck = """V1 x 0 sin(.5 2 1k) ac 3
R1 x 0 2k
"""
    assert solve(deck + ".op\n.measure bias v(x)\n")["bias"] == .5
    assert solve(deck + ".ac freq=1k\n.measure gain v(x) real\n")["gain"] == 3
    solve(deck + ".hb freq=1k harmonics=1\n", status="invalid")
    for args, bias in [(".2 1 1k 1u", .2), (".2 1 1k 1u 500", .2),
                       (".2 1 1k 1u 500 -450", -.8), (".2 1e30 1k 1u 0 180", .2)]:
        assert solve(f"V x 0 sin({args})\n.op\n.measure bias v(x)\n")["bias"] == bias
    for args in ("0 1", "0 1 0", "0 1 -1k", "0 1 1k -1u", "0 1 1k 0 -1", "0 1 1k 0 1 2 3",
                 "1e308 1e308 1", "0 1 1e308", "0 1 1e308 1u 0 90", "0 2 1 1u 1e308"):
        solve(f"V x 0 sin({args})\n.tran to=1m\n", status="invalid")


if __name__ == "__main__":
    response()
    nonlinear()
    projected()
    damped()
    launch()
    coupled()
    boundaries()
