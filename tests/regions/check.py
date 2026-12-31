"""An added circuit can fail on its own merits, but must not corrupt its neighbors."""
from math import exp, expm1, log, sqrt
from pathlib import Path
import json
import subprocess
import sys

tests = Path(__file__).resolve().parent.parent


def run(deck, status="ok", *args):
    p = subprocess.run([sys.argv[1], *args, "-"], input=deck, capture_output=True,
                       text=True, timeout=8)
    row = json.loads(p.stdout)
    assert row["status"] == status and bool(p.returncode) == (status != "ok"), (p.stderr, row, deck)
    return row


def preserved(deck, extra, status):
    solo = run(deck, status)
    for together in (extra + deck, deck + extra):
        mixed = run(together, status)
        for name, expected in solo["results"].items():
            actual = mixed["results"][name]
            assert actual.pop("method") == solo["stats"]["method"], (name, mixed)
            assert actual == expected, (actual, expected)
    return mixed


pulse = (tests / "pulse/billion.cir").read_text().replace("to=10", "to=10 maxsteps=30")
pair = preserved(pulse, "R2 quiet 0 1k\n", "ok")
assert pair["stats"]["steps"] == 0
assert pair["stats"]["regions"] == {"pulse-rc": 1, "exact-rc": 1}
assert run(pulse, "failed", "--generic")["error"]["code"] == "E_STEPS"

# The second system has a dependent source, private branch variable and
# measurements. Independent clocks must not shift either t=0 or a crossing.
step = (tests / "cases/asymptote.cir").read_text()
preserved(step, "V2 aux 0 0\nR2 aux quiet 1k\nD2 quiet 0 zero\n.model zero d(is=1e-14)\n",
          "incomplete")
extra = """V2 u 0 1
E2 v 0 u 0 3
R2 v 0 1k
.measure current i(E2) at=1u
.measure diff v(u,v) at=2u
"""
mixed = preserved(step, extra, "incomplete")
assert abs(mixed["results"]["current"]["value"] + .003) < 1e-13
assert abs(mixed["results"]["diff"]["value"] + 2) < 1e-12
# Control pins and spanning probes must keep their required variables.
single = run("""V1 in 0 1
E1 out 0 in 0 2
R1 out 0 1k
V2 ref 0 3
.tran to=1u
.measure cross v(ref,out) at=1u
""")
assert abs(single["results"]["cross"]["value"]-1) < 1e-13
broken = run("V2 broken 0 1\nV3 broken 0 2\n" + pulse, "failed")
assert "broken" in broken["error"]["message"]

# An absolute-time difference must not resample a billion pulses to
# accommodate a second reference. Check both signs and traversal orders.
reference = "V2 ref 0 0.25\nR2 ref 0 1k\n"
diffs = """.measure sample_diff v(out,ref) at=10
.measure sample_rev v(ref,out) at=10
.measure area_diff v(out,ref) integral
.measure area_rev v(ref,out) integral
"""
for pair in (reference+pulse, pulse+reference):
    data = run(pair+diffs)
    results = data["results"]
    assert data["stats"]["steps"] == 0
    for name, expected in [("sample", results["sample"]["value"]-.25),
                           ("area", results["avg"]["value"]-2.5)]:
        assert abs(results[name+"_diff"]["value"] - expected) < 1e-14
        assert abs(results[name+"_rev"]["value"] + expected) < 1e-14
        assert results[name+"_diff"]["method"].startswith("difference(pulse-rc,")


def near(row, name, target, budget):
    item = row["results"][name]
    assert item["status"] == "ok" and abs(item["value"] - target) <= budget, (name, item, target)


# DC rails differ by 8 binary64 ulps. Integrating each in isolation
# rounds a 5000 V s common area before subtracting the tiny difference.
a = """V1 a 0 1e12
R1 a n1 1k
C1 n1 0 1p ic=1e12
"""
b = """V2 b 0 1000000000000.001
R2 b n2 1k
C2 n2 0 1p ic=1000000000000.001
"""
diff_rc = """.tran to=5n init=given
.measure point v(n1,n2) at=2n
.measure area v(n1,n2) integral
.measure sub v(n2,n1) integral from=1n to=4n
"""
for deck in (a+b, b+a):
    row = run(deck+diff_rc)
    near(row, "point", -2**-10, 0)
    near(row, "area", -5e-9*2**-10, 1e-27)
    near(row, "sub", 3e-9*2**-10, 1e-27)
    assert row["stats"]["steps"] == 0

# A 1 pA load causes a 1 nV drop on a common 1 TV rail. Both separate
# samples round to the same voltage even in extended precision.
loaded = b.replace("1000000000000.001", "1e12") + "I2 n2 0 1p\n"
row = run(a+loaded+diff_rc)
near(row, "point", -1e-9*expm1(-2), 1e-24)
near(row, "area", 1e-18*(5+expm1(-5)), 1e-32)
near(row, "sub", -1e-18*(3-exp(-1)+exp(-4)), 1e-32)


# The higher rail now has a load cancelling all but 1 nV of its
# mismatch. Form the residual before adding it to the absolute rail.
balanced = b.replace("ic=1000000000000.001", "ic=1e12") + "I2 n2 0 9.765615e-7\n"
for deck in (a+balanced, balanced+a):
    row = run(deck+diff_rc)
    near(row, "point", 1e-9*expm1(-2), 2e-19)
    near(row, "area", -1e-18*(5+expm1(-5)), 1e-27)
    static = run(deck.replace(" ic=1e12", "")+diff_rc.replace("init=given", ""))
    near(static, "point", -1e-9, 2e-19)


# The pulse has a billionth arrival, even with an external comparator.
# Changing the orientation flips edge direction and exchanges extrema.
for pair in (reference+pulse, pulse+reference):
    row = run(pair + """.measure up v(out,ref) rise=1000000000 level=.25
.measure rev v(ref,out) fall=1000000000 level=-.25
.measure negative v(ref,out) min
""")
    for name in ("up", "rev"):
        near(row, name, row["results"]["riseN"]["value"], 2e-15)
    near(row, "negative", .25-row["results"]["high"]["value"], 1e-14)
    assert row["stats"]["steps"] == 0


# The first maximum falls inside B's ramp, after A enters its
# hold. A' = B' gives a quadratic in z = exp(-(t-1.1 ns)/2 ns).
def deficit(ramp, tau):
    return -expm1(-ramp/tau)*tau/ramp


def rising(t, ramp, tau, initial):
    settled = (t+tau*expm1(-t/tau))/ramp if t <= ramp else 1-deficit(ramp, tau)*exp(-(t-ramp)/tau)
    return settled + initial*exp(-t/tau)


def diff(t, x=0, y=0):
    return rising(t, 1, 1, x)-rising(t-1.1, .7, 2, y)


skew = (tests / "regions/skew.cir").read_text()
row = run(skew)
assert row["stats"]["regions"] == {"pulse-rc": 2} and row["stats"]["steps"] == 0
assert all(item["method"] == "difference-periodic" for item in row["results"].values())
z = 2/(1+sqrt(1+4*.7*deficit(1, 1)*exp(-.1)))
near(row, "pos", diff(1.1-2*log(z)), 1e-14)


# Superpose the last falling and rising ramps, then sum prior
# periods geometrically. Startup vanishes long before cycle 10^9.
def low(up, down, tau):
    return (deficit(down, tau)*exp(-(10-up-4-down)/tau)
            - deficit(up, tau)*exp(-(10-up)/tau)) / -expm1(-10/tau)


def root(f, left, right):
    assert f(left) < 0 < f(right)
    for _ in range(64):
        mid = (left+right)/2
        if f(mid) > 0:
            right = mid
        else:
            left = mid
    return left


turn_on = root(lambda t: rising(t, 1, 1, 0)-.35, 0, 1.0)
near(row, "first", turn_on*1e-9, 2e-23)
x, y = low(1, 1, 1), low(.7, 2, 2)
on = root(lambda t: diff(t, x, y)-.35, 1.1, 1.5)
off = root(lambda t: .35-diff(t, x, y), 2, 4)
near(row, "million", .01+(on-10)*1e-9, 5e-18)
near(row, "billion", 10+(on-10)*1e-9, 2e-15)
near(row, "late", 10+(off-10)*1e-9, 2e-15)

# Equality at t=0 contributes no arrival. The billionth fall is in
# the window. The billionth rise would be in the next cycle.
zero = run(skew.replace("level=.35", "level=0"), "incomplete")
assert zero["results"]["billion"]["status"] == "no_crossing_in_window"
assert zero["results"]["first"]["value"] > 10e-9
assert zero["results"]["late"]["status"] == "ok"

# Two frequencies share a 20 ns superperiod. Compare both cases
# to direct joint integration for 10 fast cycles, including the
# clipped final minimum. One ULP of frequency drift cannot be folded.
for second in ("10n", "20n"):
    short = (skew.replace("2n 4n 10n", "2n 4n "+second)
             .replace("10 maxsteps=30", "100n rtol=1e-7")
             .replace("1000000000", "10").replace("1000000", "5")
             .replace("9.99999999", "90n"))
    answer, reference_run = run(short), run(short, "ok", "--generic")
    assert answer["stats"]["steps"] == 0
    for name, item in reference_run["results"].items():
        near(answer, name, item["value"], 2e-15 if item["unit"] == "s" else 2e-6)
drift = run(skew.replace("2n 4n 10n", "2n 4n 10.000000000000002n"), "failed")
assert drift["error"]["code"] == "E_STEPS", drift

# A 50% duty cycle has a primitive deviation from its mean of
# range <= 2.5 ns. Integrating by parts bounds the total ripple below
# 2.5 ns * (1/1 ms + 1/2 ms). The mean reaches 1/8 V at 2 ms * ln(2),
# deep in the interior of the billion cycles.
slow = run("""Va p 0 pulse(0 1 0 1n 1n 4n 10n)
Ra p a 1k
Ca 0 a 1u
Vb 0 n pulse(0 -1 0 1n 1n 4n 10n)
Rb n b 2k
Cb b 0 1u
.tran to=10 maxsteps=30
.measure peak v(a,b) max
.measure before v(a,b) max to=100u
.measure after v(a,b) max from=1
""")
near(slow, "peak", .125, 3.75e-6)
near(slow, "before", .5*(exp(-.05)-exp(-.1)), 3.75e-6)
near(slow, "after", 0, 3.75e-6)

# PWL knots on different grids. Count the arrival at a plateau
# once, even if the closed measurement window begins there.
knots = """Va a 0 pwl(0 0 1 1 2 1 3 0 4 1 5 0)
Vb b 0 pwl(0 .25 2 .25 3 .5 4 .5 6 0)
.tran to=6
.measure hit v(a,b) rise=1 level=.75 from=1 to=2
.measure back v(b,a) rise=1 level=.5
.measure dip v(a,b) min from=1.5 to=4
.measure twice v(a,b) rise=2 level=0
"""
knotted = run(knots)
for name, target in [("hit", 1), ("back", 3), ("dip", -.5), ("twice", 3.5)]:
    near(knotted, name, target, 1e-15)
    assert knotted["results"][name]["method"] == "difference-ramp"

# A single coupling path, however small, invalidates the split.
# A failure in an unrelated region must still reach the caller.
assert run("Cc a b 1e-18\n"+skew, "failed")["error"]["code"] == "E_STEPS"
bad = run(skew+"Vx broken 0 0\nVy broken 0 1\n", "failed")
assert "broken" in bad["error"]["message"]

# An independent reference cannot justify interpolating a jump. A
# driven inductor and the dependent source need the joint restart.
jump = run("""Vref ref 0 400
Vbus bus 0 400
Iforce 0 x pwl(0 0 1u 1u)
L1 x 0 1m
Ecopy out bus x 0 1
Rload out bus 1k
.tran to=1u
.measure early v(out,ref) at=1f
.measure trip v(out,ref) rise=1 level=500u
.measure late v(out,ref) at=100n
""")
assert jump["stats"]["method"] == "sdirk2"
near(jump, "early", .001, 1e-12)
near(jump, "trip", 0, 0)
near(jump, "late", .001, 1e-12)

# Deliberately exceed the common-mode range of a long double. The
# current triangle generates a tiny signal on an independently specified
# DC offset. All six measurements must agree on the translated signal.
translated = """Vref ref 0 1e12
Ibias 0 sense 1e12
Istep 0 sense pwl(0 0 1 1n 2 0)
Rf sense 0 1
Cf sense 0 1
.tran to=2
.measure high v(sense,ref) max
.measure low v(ref,sense) min
.measure point v(sense,ref) at=1
.measure total v(sense,ref) integral
.measure area v(sense,ref) integral from=1.5 to=1.5000001
.measure up v(sense,ref) rise=1 level=.3n
"""
# In nV the first half is t-1+exp(-t). Thereafter the response is
# 3-t-(2-exp(-1))*exp(1-t). The integral follows by integrating KCL.
high = run(translated)
factor = 2-exp(-1)
near(high, "high", (1-log(factor))*1e-9, 1e-22)
near(high, "low", -(1-log(factor))*1e-9, 1e-22)
near(high, "up", root(lambda t: t+expm1(-t)-.3, 0, 1), 2e-15)
near(high, "point", 1e-9*exp(-1), 1e-22)
near(high, "total", 1e-9*factor*exp(-1), 1e-22)
width = 1.5000001-1.5
near(high, "area", 1e-9*width*(1.5-width/2-factor*exp(-.5-width/2)), 1e-30)

# Matched filters driven by independent copies of the same command
# retain the initial difference as a homogeneous decay. Underflow
# cannot be counted as an arrival at zero.
matched = """Va src_a 0 pulse(0 1 0 1n 1n 4n 10n)
Ra src_a a 1k
Ca a 0 1p ic=1
Vb src_b 0 pulse(0 1 0 1n 1n 4n 10n)
Rb src_b b 1k
Cb b 0 1p ic=0
.tran to=10 maxsteps=30 init=given
.measure zero v(a,b) fall=1 level=0
.measure half v(a,b) fall=1 level=.5
.measure peak v(a,b) max
"""
decay = run(matched, "incomplete")
assert decay["results"]["zero"]["status"] == "no_crossing_in_window"
assert decay["results"]["zero"]["method"] == "difference-decay"
near(decay, "half", log(2)*1e-9, 1e-22)
near(decay, "peak", 1, 0)
flat = run(matched.replace("ic=1", "ic=0"), "incomplete")
assert flat["results"]["half"]["status"] == "no_crossing_in_window"
near(flat, "peak", 0, 0)
changed = run(matched.replace("Rb src_b b 1k", "Rb src_b b 2k"))
assert changed["results"]["zero"]["method"] == "difference-periodic"
assert 5e-9 < changed["results"]["zero"]["value"] < 10e-9
