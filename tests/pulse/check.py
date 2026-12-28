"""Loaded billion-cycle rail, including oriented current and opposing modes."""
from math import exp, log
from pathlib import Path
import json
import subprocess
import sys


def run(deck, status="ok", method="pulse-rc"):
    p = subprocess.run([sys.argv[1], "-"], input=deck, text=True, capture_output=True, timeout=5)
    assert p.stdout, (deck, p.stderr)
    row = json.loads(p.stdout)
    assert row["status"] == status, (deck, row)
    assert row["stats"]["steps"] == 0 and row["stats"]["method"] == method, row
    return row["results"]


def near(values, name, target, error):
    entry = values[name]
    assert entry["status"] == "ok" and abs(entry["value"]-target) <= error, (name, entry, target)


def root(f, l, r):
    assert f(l) < 0 < f(r)
    for _ in range(60):
        m = (l+r)/2
        if f(m) > 0:
            r = m
        else:
            l = m
    return l


# ns units. The steady solution satisfies x(t+5) = 1-x(t).
def low(tau):
    return tau*(1-exp(-1/tau))*exp(-4/tau)/(1+exp(-5/tau))


def voltage(tau, t, initial=None):
    if initial is None:
        initial = low(tau)
    if t <= 1:
        return t+(initial+tau)*exp(-t/tau)-tau
    return 1+(voltage(tau, 1, initial)-1)*exp((1-t)/tau)


deck = Path(__file__).with_name("billion.cir").read_text().replace("to=10", "to=10 maxsteps=32")
original = run(deck)
other = "R2 a in 2k\nC2 a 0 1p\n"
shunt = "Rsh 0 in 2k\n"
supply = """.measure source i(V1) at=10
.measure up i(V1) rise=1000000000 level=0
.measure dn i(V1) fall=999999999 level=0
.measure peak i(V1) max
.measure valley i(V1) min
"""


def check(branches, g, extra):
    def current(t):
        u = min(t, 1)
        return sum((voltage(tau, t)-u)/(tau*1000) for tau in branches) - g*u

    for loaded in (extra+deck+supply, deck+extra+supply):
        row = run(loaded)
        for name, expected in original.items():
            if name != "charge":
                assert row[name] == expected, (name, expected, row[name])
        near(row, "charge", -5*g-sum(low(t) for t in branches)*1e-12, 1e-18 if g else 1e-24)
        near(row, "source", current(0), 2e-17)
        near(row, "peak", -current(1)-g, 2e-17)
        near(row, "valley", sum((voltage(t, 1, 0)-1)/(t*1000) for t in branches)-g, 2e-17)
        near(row, "up", 10-5e-9+1e-9*root(lambda t: -current(t)-g, 0, 1), 3e-15)
        near(row, "dn", 10-1e-8+1e-9*root(lambda t: -current(t), 0, 1), 3e-15)
    return row


check([1], .0005, shunt)
check([1, 2], 0, other)
both = check([1, 2], .0005, other+shunt)
reverse = (deck+shunt+other+supply).replace("in 0 pulse(0 1", "0 in pulse(0 -1")
reverse = reverse.replace("rise=1000000000 level=0\n", "fall=1000000000 level=0\n")
reverse = reverse.replace("fall=999999999", "rise=999999999")
rev = run(reverse)
for name, opposite in (("peak", "valley"), ("valley", "peak"), ("charge", "charge"), ("source", "source")):
    near(rev, name, -both[opposite]["value"], 1e-18)
for name in ("up", "dn", "riseN"):
    near(rev, name, both[name]["value"], 3e-15)

# On a high hold, v(out,a) = b*z - a*z^2 with z = exp(-(t-1)/2).
# Maximum at startup, minimum on the limiting complementary half-cycle.
diff = run(deck+other+""".measure delta v(out,a) at=10
.measure hi_delta v(out,a) max
.measure lo_delta v(out,a) min
.measure up_delta v(out,a) rise=1000000000 level=.1
""", method="pulse-rc-spectrum")
near(diff, "delta", low(1)-low(2), 2e-15)
for name, sign, x0 in (("hi_delta", 1, 0), ("lo_delta", -1, None)):
    a, b = (1-voltage(tau, 1, x0) for tau in (1, 2))
    near(diff, name, sign*b*b/(4*a), 1e-8)
up = root(lambda t: voltage(1, t)-voltage(2, t)-.1, 1, 1.5)
near(diff, "up_delta", 10-1e-8+up*1e-9, 3e-15)

# Same pole, same forced response, different IC. No finite zero.
decay = run("""V1 in 0 pulse(0 1 0 1n 1n 4n 10n)
R1 in a 1k
R2 in b 1k
C1 a 0 1p ic=1
C2 b 0 1p ic=0
.tran to=10 maxsteps=32 init=given
.measure zero v(a,b) fall=1 level=0
.measure half v(a,b) fall=1 level=.5
.measure total v(a,b) integral
""", "incomplete")
assert decay["zero"]["status"] == "no_crossing_in_window"
near(decay, "half", 1e-9*log(2), 1e-22)
near(decay, "total", 1e-9, 1e-22)

# A divider with a capacitor sees exactly half the command and a 1 ns
# time constant. Resistors may also form an instantaneous divider.
div = run(deck+"""Ra in a 2k
Rb a 0 2k
Ca a 0 1p
Rc b in 2k
Rd 0 b 2k
.measure xa v(a) at=10
.measure xb v(b) integral
.measure time v(a) rise=1000000000 level=.25
""")
near(div, "xa", low(1)/2, 1e-15)
near(div, "xb", 2.5, 1e-14)
near(div, "time", original["riseN"]["value"], 0)
near(div, "charge", -5*.0005-1.25e-12*low(1), 1e-18)

# A very short window on a ramp. The integral is h^3/(6*tau*rise)
# to leading order. KCL by direct subtraction loses most digits.
short = run(deck+".measure tiny v(out) integral from=0 to=1e-21\n")
near(short, "tiny", 1e-45/6, 1e-57)

# Both drops underflow during the high hold. No reversal occurs until
# the falling command, and none occurs during the following low hold.
hold = run("""V1 in 0 pulse(0 1 0 1n 1n 50u 100u)
R1 in x 1k
C1 x 0 1p
R2 in y 2k
C2 y 0 1p
.tran to=90u maxsteps=32
.measure down i(V1) fall=1 level=0
.measure up i(V1) rise=1 level=0
.measure early i(V1) rise=1 level=0 to=49u
""", "incomplete")
assert hold["early"]["status"] == hold["down"]["status"] == "no_crossing_in_window"
near(hold, "up", 50.001e-6, 2e-20)

# With opposing ICs during the delay the rail current is
# 2 exp(-t) - .5 exp(-t/2) mA, using ns. It reverses before the pulse.
opposed = run("""V1 in 0 pulse(0 1 5n 1n 1n 4n 10n)
R1 in x 1k
C1 x 0 1p ic=2
R2 in y 2k
C2 y 0 1p ic=-1
.tran to=10 init=given maxsteps=32
.measure down i(V1) fall=1 level=0
.measure later i(V1) rise=999999999 level=.1m
.measure hi i(V1) max
""", method="pulse-rc-spectrum")
near(opposed, "down", 2e-9*log(4), 1e-21)
near(opposed, "hi", .0015, 1e-16)
later = root(lambda t: sum((t-voltage(tau, t))/tau for tau in (1, 2))-.1, 0, 1)
near(opposed, "later", 10-1e-8+1e-9*later, 3e-15)


def run_prefix(deck, *args, invalid=False):
    p = subprocess.run([sys.argv[1], *args, "-"], input=deck, text=True, capture_output=True, timeout=5)
    data = json.loads(p.stdout)
    assert data["status"] == ("invalid" if invalid else "ok"), (deck, data)
    return data.get("results", {})


# All prefix lengths. The nominal step sets *both* missing transitions.
# Check event times and stop values, including a fall clipped by TSTOP.
for drive, edge, final in [("0 1", 1, 1), ("0 1 5n", 6, 1),
                           ("0 1 5n 4n", 7, 1), ("0 1 5n 4n 2n", 7, 1),
                           ("0 1 5n 4n 2n 5n", 7, 0), ("0 1 5n 4n 2n 90n", 7, .5)]:
    one = f"""V1 in 0 pulse({drive})
R1 in 0 1k
.tran to=100n
.measure half v(in) rise=1 level=.5
.measure final v(in) at=100n
"""
    for variant, flags in [(one, ()), (one, ("--generic",)),
                           (one.replace(".tran", ".tran method=bdf"), ())]:
        values = run_prefix(variant, *flags)
        near(values, "half", edge*1e-9, 1e-16)
        near(values, "final", final, 1e-10)

# The edge time is part of the circuit. Solver refinement leaves it fixed.
one = """I1 0 in pulse(0 1m 5n)
R1 in 0 1k
.tran to=100n maxstep=4n
.measure mid v(in) at=7n
"""
near(run_prefix(one), "mid", .5, 1e-12)
p = subprocess.run([sys.argv[1], "-", "tran.maxstep=500p"], input=one, text=True, capture_output=True)
near(json.loads(p.stdout)["results"], "mid", .5, 1e-12)

# Positional TSTEP controls the edges independently of TMAX. Keep
# the same source delay when output starts partway through the ramp.
positional = one.replace("to=100n maxstep=4n", "4n 100n 6n 100p")
near(run_prefix(positional), "mid", .5, 1e-12)
near(run_prefix("Pulse deck\n" + positional + ".end\n", "--legacy"), "mid", .5, 1e-12)

# A 10 as one-shot is representable close to zero. At 1 s an
# artificial repeat or fall could round to the same tick as TSTOP.
for width, final in [("", 1), ("1e-17", 0)]:
    spike = f"""V1 in 0 pulse(0 1 0 1e-17 1e-17 {width})
R1 in 0 1k
.tran to=1
.measure mid v(in) at=5e-18
.measure final v(in) at=1
"""
    values = run_prefix(spike, "--generic")
    near(values, "mid", .5, 1e-12)
    near(values, "final", final, 1e-12)

# The same edge actually scheduled at 1 s cannot be separated.
run_prefix("V1 x 0 pulse(0 1 1 1e-17 1)\nR1 x 0 1k\n.tran to=2\n", invalid=True)

# No timing fields are needed for bias-only analyses.
near(run_prefix("V x 0 pulse(.2 .6)\n.op\n.measure bias v(x)\n"), "bias", .2, 1e-14)
near(run_prefix("V x 0 pulse(.2 .6 1u) ac 2\n.ac freq=1k\n.measure gain v(x) real\n"),
     "gain", 2, 1e-14)
for args in ("1", "0 1 -1n", "0 1 0 0", "0 1 0 1n -1n", "0 1 0 1n 1n -1n",
             "0 1 0 1n 1n 2n 3n", "0 1 0 1n 1n 2n 5n 0"):
    run_prefix(f"V x 0 pulse({args})\n.tran to=100n\n", invalid=True)
