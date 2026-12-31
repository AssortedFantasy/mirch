"""Analytic continuous RC/RLC and exact rational PWL checks for --skew."""

from fractions import Fraction as Q
import cmath
import json
import math
from pathlib import Path
import random
import subprocess
import sys

OVERLAP = Path(__file__).with_name("overlap.cir").read_text()


def run(binary, deck, *options, code=0, solving=False):
    p = subprocess.run([binary, "--skew", "-", *options], input=deck, text=True,
                       capture_output=True, timeout=15)
    if p.returncode != code:
        raise AssertionError(f"{options} exited {p.returncode}, expected {code}\n{p.stderr}\n{deck}")
    data = json.loads(p.stdout)
    if code == 3:
        state = ("failed", "failed") if solving else ("invalid", "not_run")
        assert (data["status"], data["solve"]) == state and data["error"]["code"], data
        return
    assert data["status"] == "ok" and data["unit"] == "V", data
    assert data["lower"] <= data["upper"], data
    return data


def rc(binary):
    # In units of ns the victim and buffered line both have tau=1.
    # The impulse from the direct line is exp(-t)/4 and from the
    # buffered line t*exp(-t)/2. Integrate over a ramp of length d.
    d = .01
    rise = -math.expm1(-d)
    a_peak = .25 * rise / d
    b_time = d / rise

    def contribution(t, direct):
        if t <= 0:
            return 0.
        x = max(0., t-d)
        def tail(s):
            return (1 if direct else (1+s))*math.exp(-s)
        return (.25 if direct else .5)*(tail(x)-tail(t))/d

    actual = a_peak + contribution(b_time, False)
    cases = [
        ([], "pass", 0, contribution(b_time-.5, True)+contribution(b_time-.5, False)),
        (["--delay", "Va=0:2n"], "fail", 1, actual),
        (["--all", "0:2n"], "fail", 1, actual),
    ]
    for options, decision, code, exact in cases:
        data = run(binary, OVERLAP, *options, "--gap", "1n", "--limit", "360m", code=code)
        lo, hi = data["lower"], data["upper"]
        assert data["decision"] == decision and hi-lo <= 1e-9, data
        # Decimal card constants and the closed form agree to within
        # floating roundoff (the parsed time constants differ by <1 ulp).
        assert lo-1e-13 <= exact <= hi+1e-13, (exact, data)
        w = data["witness"]
        delays = {name.lower(): delay for name, delay in w["delays"].items()}
        ta = (w["time"] - delays["va"])*1e9 - 1
        tb = (w["time"] - delays["vb"])*1e9 - 1
        replay = contribution(ta, True) + contribution(tb, False)
        assert w["lower"]-1e-13 <= replay <= w["upper"]+1e-13, (w, replay)
        if options:
            assert abs(tb-ta-(b_time-d)) < 1e-5, w
    # An unknown shared shift keeps both inputs simultaneous.
    tied = run(binary, OVERLAP, "--delay", "Va,Vb=0:2n", "--limit", "360m")
    assert tied["decision"] == "pass" and tied["upper"] < .304, tied
    assert len(set(tied["witness"]["delays"].values())) == 1, tied
    sync = run(binary, OVERLAP, "--all", "250p:250p", "--limit", "360m")
    assert sync["decision"] == "pass" and sync["upper"] < .304, sync
    neg = run(binary, OVERLAP.replace("v(v) max", "v(0,v) min"),
              "--all", "0:2n", "--limit", "-360m", code=1)
    assert neg["upper"] <= -.43268 and neg["lower"] <= -actual, neg

    # Independent current injection into a first-order RC load. The
    # earliest possible launch maximizes voltage at the observation stop.
    current = """I1 0 out pwl(0 100u 1n 100u 2n 500u)
R1 out 0 1k
C1 out 0 1p
.tran to=3n
.measure pos v(out) max from=1n to=2n
"""
    data = run(binary, current, "--delay", "I1=250p:3n", "--gap", "10n")
    exact = .1 + .4 * (.75+math.expm1(-.75))
    assert data["lower"]-1e-14 <= exact <= data["upper"]+1e-14, (data, exact)


def damped_ramp(damp, d):
    # Average the series RLC step response over a unit ramp of duration
    # d in units of sqrt(LC). After the ramp, the derivative vanishes
    # when the averaged exponential is real.
    omega = math.sqrt(1-damp*damp)
    pole = complex(-damp,omega)
    average = (cmath.exp(pole*d)-1)/(pole*d)
    crest = d+(math.pi-cmath.phase(average))/omega
    lag = math.pi/omega

    def response(t):
        return 1 - (complex(1,-damp/omega)*cmath.exp(pole*(t-d))*average).real

    return crest, lag, response


def long_ringdown(binary):
    # sqrt(LC) = 100 ps, sqrt(L/C) = 100 ohms. In the late window the
    # eighth crest precedes the start unless the ramp is delayed.
    for resistance, start, cycles in [(10, 0, 0), (50, 0, 0), (10, 4.8, 7)]:
        deck = f"""V1 a 0 pwl(0 0 100p 1)
R1 a x {resistance}
L1 x out 10n
C1 out 0 1p
.tran to=5n
.measure peak v(out) max from={start}n to=5n
"""
        crest, lag, response = damped_ramp(resistance/200, 1)
        expected = response(crest+2*cycles*lag)
        options = ["--delay", "V1=0:100p"] if cycles else []
        got = run(binary, deck, "--gap", "1n", *options)
        assert got["lower"] <= expected <= got["upper"], (expected, got)
        assert got["upper"]-got["lower"] <= 1e-9, got
        w = got["witness"]
        delay, = w["delays"].values()
        assert start*1e-9 <= w["time"] <= 5e-9 and 0 <= delay <= 1e-10, w
        if not cycles:
            assert delay == 0, w
        replay = response((w["time"]-delay)*1e10)
        assert w["lower"]-1e-14 <= replay <= w["upper"]+1e-14, (w, replay)


def ringing(binary):
    # Two opposed ramps at the ends of a series RLC network. Delaying
    # one by half the damped period aligns its crest with the first trough.
    deck = Path(__file__).with_name("ringing.cir").read_text()
    fixed = run(binary, deck, "--gap", "1u")
    assert fixed["lower"] <= 0 <= fixed["upper"] < 1e-6, fixed
    crest, lag, response = damped_ramp(.1, .1)  # time in ns

    for port, expected in [("Va", response(crest)-response(crest+lag)),
                           ("Vb", response(crest))]:
        got = run(binary, deck, "--delay", f"{port}=0:5n", "--gap", "1n")
        assert got["lower"] <= expected <= got["upper"], (got,expected)
        if port=="Va":
            delays = {k.lower():v for k,v in got["witness"]["delays"].items()}
            assert abs(1e9*delays["va"]-lag)<1e-4, delays

    # Only the differential mode has capacitance.
    floating = """V1 a 0 pwl(0 0 1n 1)
R1 a x 1k
R2 y 0 1k
Cc x y 500f
.tran to=2n
.measure v v(x,y) max
"""
    got = run(binary, floating, "--all", "0:1n", "--gap", "1n")
    exact = 1 + math.expm1(-1)*math.exp(-1)
    assert got["lower"]-1e-14 <= exact <= got["upper"]+1e-14, got

    # Here one island terminal has no path outside the component. Its
    # total KCL constraint determines the other terminal instead.
    island = """I1 0 y pwl(0 0 1n 1m)
Rx x 0 1k
Rxy x y 1k
Cxy x y 1p
.tran to=2n
.measure diff v(y,x) max
"""
    for wiring in ["x y", "y x"]:
        query = island.replace("Cxy x y", "Cxy "+wiring)
        got = run(binary, query, "--all", "0:1n", "--gap", "1n")
        assert got["lower"]-1e-14 <= exact <= got["upper"]+1e-14, got


def correlated(binary):
    # Unequal waveforms on a shared clock. The source peaks are one
    # second apart, so no shared delay can make them coincide.
    deck = """V1 p 0 pwl(0 0 1 1 2 0)
V2 q 0 pwl(0 0 1 0 2 1 3 0)
R1 p o 1
R2 q o 1
.tran to=3
.measure peak v(o) max
"""
    same = run(binary, deck, "--delay", "V1,V2=0:1", "--limit", "600m")
    free = run(binary, deck, "--all", "0:1", "--limit", "600m", code=1)
    assert same["lower"] <= .5 <= same["upper"] <= .50001, same
    assert len(set(same["witness"]["delays"].values())) == 1, same
    assert .99999 <= free["lower"] <= 1 <= free["upper"], free


def rational(binary):
    # Resistive summing network. For integer edge times and launch bounds
    # each moving maximum is convex on each open unit interval (a maximum
    # of the two endpoint lines and a set of included knot values). Thus
    # integer launch and probe times contain a global optimum.
    rng = random.Random(17821)
    for case in range(15):
        count = rng.randrange(2,7)
        samples = [[rng.randrange(-4,5) for _ in range(6)] for _ in range(count)]
        if case % 3 == 0:
            samples[-1] = samples[0]
        delays = [(rng.randrange(0,2),rng.randrange(2,5)) for _ in samples]
        if case % 3 == 0:
            delays[-1] = delays[0]
        lines = ["R0 o 0 1"]
        options = ["--gap", "1u"]
        for i, (ys,(a,b)) in enumerate(zip(samples,delays)):
            knots = " ".join(f"{j} {y}" for j,y in enumerate(ys))
            lines += [f"V{i} s{i} 0 pwl({knots})", f"R{i+1} s{i} o 1"]
            options += ["--delay", f"V{i}={a}:{b}"]
        start, stop = rng.randrange(0,3), rng.randrange(4,9)
        fn = max if case%2 else min
        lines += [f".tran to={stop}", f".measure z v(o) {fn.__name__} from={start}"]
        deck = "\n".join(lines) + "\n"

        def value(ys,t):
            if t<=0:
                return ys[0]
            if t>=5:
                return ys[5]
            j = int(t)
            return ys[j]+(t-j)*(ys[j+1]-ys[j])

        exact = Q(fn(sum(fn(value(ys,t-s) for s in range(a,b+1))
                         for ys,(a,b) in zip(samples,delays))
                     for t in range(start,stop+1)), count+1)
        got = run(binary, deck, *options)
        assert got["lower"] <= exact <= got["upper"], (case,exact,got,deck)
        assert got["upper"]-got["lower"] <= 1e-6, got
        w = got["witness"]
        t = Q(w["time"])
        assert start<=t<=stop, w
        shifts = {key.lower():Q(x) for key,x in w["delays"].items()}
        assert all(a<=shifts[f"v{i}"]<=b for i,(a,b) in enumerate(delays)), w
        observed = sum(value(ys,t-shifts[f"v{i}"]) for i,ys in enumerate(samples))
        observed = Q(observed)/(count+1)
        assert w["lower"]<=observed<=w["upper"], (case,observed,w)


def adverse(binary):
    # The exact 0.5 V peak is representable. Reporting the enclosing
    # endpoints still costs at least one binary64 spacing here. A narrow
    # time bracket alone cannot certify the requested voltage gap.
    run(binary, """V1 a 0 pwl(0 0 1 1)
R1 a x 1
R2 x 0 1
.tran to=1
.measure peak v(x) max
""", "--gap", "1e-19", code=3, solving=True)
    for options in [("--delay","missing=0:1n"), ("--delay","Va=2n:1n"),
                    ("--delay","Va=-1n:1n"), ("--delay","Va,va=0:2n"),
                    ("--delay","Va,=0:1n"), ("--gap","0")]:
        run(binary, OVERLAP, *options, code=3)
    for deck in [OVERLAP.replace("to=6n", "to=6n init=given"),
                 OVERLAP.replace("Rb d q 1k", "Db d q diode\n.model diode d (is=1p)"),
                 OVERLAP.replace("Rb d q 1k", "Rb d q 1k\nRextra p x 1k")]:
        run(binary, deck, code=3)


if __name__ == "__main__":
    from rc import routes
    routes(run, sys.argv[1])
    rc(sys.argv[1])
    ringing(sys.argv[1])
    long_ringdown(sys.argv[1])
    correlated(sys.argv[1])
    rational(sys.argv[1])
    adverse(sys.argv[1])
