"""Black-box numerical and scripting tests. Run python3 tests/check.py out/mirch [group]."""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

CASES = Path(__file__).resolve().parent / "cases"


def require(condition, detail):
    if not condition:
        raise AssertionError(detail)


def close(label, value, expected, limit):
    require(type(value) in (int, float) and abs(value - expected) <= limit,
            f"{label} got {value}, expected {expected} ± {limit}")


def result(data, name, units, expected, limit):
    entry = data["results"][name]
    require(entry["status"] == "ok" and entry["unit"] == units, f"{name} {entry}")
    close(name, entry["value"], expected, limit)
    return entry["value"]


class Runner:
    def __init__(self, binary, directory):
        self.binary = binary
        self.directory = directory

    def write(self, name, deck):
        path = self.directory / name
        path.write_text(deck)
        return path

    def call(self, *args, batch=None, status=("ok",)):
        proc = subprocess.run([self.binary, *args], cwd=self.directory,
                              env={**os.environ, "HOME": str(self.directory)},
                              text=True, input=batch or "", capture_output=True, timeout=10)
        context = f"{args} exit {proc.returncode} {proc.stderr[:500]} {proc.stdout[:500]}"
        success = all(s == "ok" for s in status)
        require(proc.returncode == 0 if success else proc.returncode > 0, context)
        if "--check" in args:
            require(not proc.stdout and not proc.stderr, context)
            return
        rows = [json.loads(line) for line in proc.stdout.splitlines()]
        require(tuple(row["status"] for row in rows) == status, context)
        for row in rows:
            solve = {"invalid": "not_run", "failed": "failed"}.get(row["status"], "ok")
            require(row["solve"] == solve, context)
            if solve != "ok":
                require(row["error"]["code"] and row["error"]["message"], context)
        if batch is None:
            return rows[0]
        require([r["case"] for r in rows] == [s.split()[0] for s in batch.splitlines()], context)
        return rows


def rc(components="C1 a 0 1n ic=0", extra=""):
    return f"""V1 in 0 1
R1 in a 1k
{components}
.tran to=5u init=given rtol=1e-5
.measure ta v(a) rise=1 level=0.5
.measure va v(a) at=1u
.measure current i(V1) at=1u
.measure charge i(V1) integral
{extra}
"""


def metamorphic(run):
    edits = [
        ("base", rc(), 1, 1),
        ("split", rc("C1 a 0 500p ic=0\nC2 a 0 500p ic=0"), 1, 1),
        ("changed", rc("C1 a 0 500p ic=0\nC2 a 0 750p ic=0"), 1.25, 1),
        ("double", rc("C1 a 0 1n ic=0\nR2 in b 1k\nC2 b 0 1n ic=0",
                      ".measure tb v(b) rise=1 level=0.5\n.measure vb v(b) at=1u"), 1, 2),
    ]
    for flags in [(), ("--generic",)]:
        pairs = {}
        for name, deck, nf, n in edits:
            data = run.call(*flags, run.write(name, deck))
            for node in "ab"[:n]:
                t = result(data, "t" + node, "s", nf * 1e-6 * math.log(2), 1e-9)
                v = result(data, "v" + node, "V", -math.expm1(-1 / nf), 1e-3)
                pairs[name + "." + node] = (t, v)
            result(data, "current", "A", -n * 1e-3 * math.exp(-1 / nf), n * 1e-6)
            result(data, "charge", "C", n * nf * 1e-9 * math.expm1(-5 / nf), n * 1e-12)
        for i, limit in enumerate([1e-9, 1e-3]):
            for branch in ["double.a", "double.b", "split.a"]:
                close(branch, pairs[branch][i], pairs["base.a"][i], limit)
            require(abs(pairs["changed.a"][i] - pairs["base.a"][i]) > limit,
                    f"negative control not detected {pairs}")


def batch(run):
    run.write("pair", """V1 in 0 1
.param load=1k
Ra in a {load}
Rb in b {load}
Ca a 0 1n ic=0
Cb b 0 1n ic=0
.tran to=5u init=given
.measure ta v(a) rise=1 level=0.5 to=1u
.measure tb v(b) rise=1 level=0.5 to=1u
.measure current i(V1) at=1u
""")
    run.write("conflict", "V1 in 0 1\nV2 in 0 2\n.op\n.measure v v(in)\n")
    run.write("single", rc())
    run.write("path with spaces", rc())
    path_cases = 'one "path with spaces" R1.r=2k\ntwo "path with spaces\nthree "single"\n'
    one, _, three = run.call("--batch", batch=path_cases, status=("ok", "invalid", "ok"))
    result(one, "ta", "s", 2e-6 * math.log(2), 1e-9)
    result(three, "ta", "s", 1e-6 * math.log(2), 1e-9)
    cases = """first pair
slow pair rb.r=2k
typo pair re.r=5k
bad conflict
fast pair load=500
edit single
last pair
"""
    expected = ("ok", "incomplete", "invalid", "failed", "ok", "ok", "ok")
    for flags in [(), ("--generic",)]:
        first, slow, _, _, fast, edit, last = run.call(
            *flags, "--batch", batch=cases, status=expected)
        miss = slow["results"]["tb"]
        require(miss["status"] == "no_crossing_in_window" and miss["unit"] == "s"
                and "value" not in miss, miss)
        result(slow, "ta", "s", math.log(2) * 1e-6, 1e-9)
        result(slow, "current", "A", -1e-3 * (math.exp(-1) + .5 * math.exp(-.5)), 2e-6)
        for data, r in [(first, 1), (fast, .5), (last, 1)]:
            for key in ("ta", "tb"):
                result(data, key, "s", math.log(2) * r * 1e-6, 1e-9)
            result(data, "current", "A", -2e-3 / r * math.exp(-1 / r), 2e-6)
        result(edit, "current", "A", -1e-3 * math.exp(-1), 1e-6)
        require(first["results"] == last["results"] == run.call(*flags, "pair")["results"],
                "batch changed results after returning to a fresh baseline")


def coupled(run):
    # Common and differential modes have 1 and 2 microsecond time constants.
    for flags in [(), ("--generic",)]:
        data = run.call(*flags, CASES / "coupled.cir")
        result(data, "edge", "s", 2e-6 * math.asinh(.5), 1e-9)
        result(data, "peak", "V", .125, 1e-3)
        result(data, "diff", "V", -math.expm1(-.5), 1e-3)
        result(data, "ia", "A", -.5e-3 * (math.exp(-1) + math.exp(-.5)), 1e-6)
        result(data, "ib", "A", .5e-3 * (math.exp(-.5) - math.exp(-1)), 1e-6)
        both = run.call(*flags, CASES / "coupled.cir", "Vb.dc=1")
        result(both, "edge", "s", 1e-6 * math.log(2), 1e-9)
        result(both, "diff", "V", 0, 1e-6)
        result(both, "peak", "V", -math.expm1(-5), 1e-3)


def ladder(n):
    deck = ["V1 n0 0 1"]
    for j in range(1, n + 1):
        deck.extend([f"R{j} n{j-1} n{j} 1k", f"C{j} n{j} 0 1n ic=0"])
    return deck


def modes(run):
    # Three independently charged caps give a cubic in exp(-t/3us).
    # Its two extrema occur at z = 1/2 ± 1/(4 sqrt(3)).
    for flags in [(), ("--generic",)]:
        data = run.call(*flags, CASES / "polynomial.cir")
        for key, root in [("first", .75), ("second", .5), ("third", .25)]:
            result(data, key, "s", -3e-6 * math.log(root), 1e-10)
        extreme = 1e-3 / (96 * math.sqrt(3))
        result(data, "dip", "A", -extreme, 1e-9)
        result(data, "crest", "A", extreme, 1e-9)

    # A uniform RC ladder has Dirichlet and open ends. The initial voltage
    # deficit is 1 at every internal node. Project that onto discrete sines.
    n = 11
    pins = range(1, n + 1)
    theta = [(2*k - 1)*math.pi/(2*n + 1) for k in pins]
    coeff = [4/(2*n + 1)*sum(math.sin(i*a) for i in pins) for a in theta]

    def voltage(pin, us):
        return 1 - math.fsum(c*math.sin(pin*a)*math.exp(-2*(1 - math.cos(a))*us)
                             for c, a in zip(coeff, theta))

    lo, hi = 0, 250
    for _ in range(60):
        mid = (lo + hi)/2
        if voltage(n, mid) < .5:
            lo = mid
        else:
            hi = mid
    deck = ladder(n)
    deck.extend([".tran to=250u init=given", f".measure far v(n{n}) rise=1 level=0.5",
                 ".measure tap v(n5) at=10u", ".measure supply i(V1) at=20u",
                 ".measure charge i(V1) integral"])
    for flags in [(), ("--generic",)]:
        data = run.call(*flags, run.write("ladder", "\n".join(deck)))
        result(data, "far", "s", hi * 1e-6, 1e-9)
        result(data, "tap", "V", voltage(5, 10), 1e-4)
        result(data, "supply", "A", (voltage(1, 20) - 1) * 1e-3, 1e-7)
        result(data, "charge", "C", -1e-9 * sum(voltage(i, 250) for i in pins), 1e-12)


def walk(run):
    # Uniformize the ladder with jump rate 2/us. Sum its Poisson-weighted
    # voltage iterates to 300 us. After 1000 terms, omitted mass < 3e-50.
    n = 65
    deck = ladder(n)
    deck.extend([".tran to=300u init=given", f".measure far v(n{n}) at=300u",
                 ".measure near v(n1) at=300u", ".measure charge i(V1) integral"])
    path = run.write("walk", "\n".join(deck))
    for load in (1, 8):
        v = [1.] + [0.]*n
        p = math.exp(-600)
        y = [0.] * (n + 1)
        for k in range(1000):
            for j in range(1, n + 1):
                y[j] += p*v[j]
            tail = v[n] + (v[n-1] - v[n])/(2*load)
            v = [1.] + [(a+b)/2 for a, b in zip(v, v[2:])] + [tail]
            p *= 600/(k + 1)
        data = run.call(path, f"C{n}.c={load}n")
        result(data, "far", "V", y[-1], 1e-5)
        result(data, "near", "V", y[1], 1e-5)
        charge = -1e-9 * (math.fsum(y) + (load-1)*y[-1])
        result(data, "charge", "C", charge, 1e-12)


def asymptote(run):
    data = run.call(CASES / "asymptote.cir", status=("incomplete",))
    for key in ("rail", "zero"):
        miss = data["results"][key]
        require(miss["status"] == "no_crossing_in_window" and "value" not in miss, miss)
    # The rounded sample equals the rail even though the exact response does not.
    result(data, "final", "V", 1, 1e-15)
    result(data, "peak", "V", 1, 1e-15)


def diode(run):
    # y = exp(-v/Vt) obeys a *linear* ODE for constant current drive.
    vt = 300.15 * 1.380649e-23 / 1.602176634e-19
    tau = vt * 1e-12 / (1e-3 + 1e-12)
    floor = 1e-12 / (1e-3 + 1e-12)
    data = run.call(CASES / "diode.cir")
    edge = -tau * math.log((math.exp(-.5 / vt) - floor) / (1 - floor))
    result(data, "edge", "s", edge, 1e-12)
    for key, at in [("knee", 530e-12), ("final", 2e-9)]:
        value = -vt * math.log(floor + (1 - floor) * math.exp(-at / tau))
        result(data, key, "V", value, 1e-4)


def lc(run):
    data = run.call(CASES / "lc.cir")
    result(data, "quarter", "A", .01, 1e-5)
    result(data, "late", "s", 1e-8 * math.pi * 18.5, 1e-11)
    v = result(data, "endv", "V", math.cos(63), 1e-3)
    i = result(data, "endi", "A", .01 * math.sin(63), 1e-5)
    close("relative stored energy", v*v + (100*i)**2, 1, 1e-3)


def alias(run):
    # With x=t/(1 ns), normalized drain current is zero up to x=.5,
    # then (x-.5)^2/2 until x=.75, then (1-x)*(1.5*x-1).
    # Endpoints and an early internal stage alone can all return zero.
    # The small ramp reduces both swings 50× and increases W/L 100×.
    for deck, scale, overrides in [
        ("alias.cir", -.01, []),
        ("alias-pmos.cir", .01, []),
        ("alias-small.cir", -.0004, ["Vbase.dc=0"]),
        ("alias-small.cir", -.0004, []),
    ]:
        data = run.call(CASES / deck, *overrides)
        result(data, "peak", "A", scale / 24, abs(scale) * 1e-4)
        result(data, "enter", "s", .7e-9, 1e-12)
        result(data, "exit", "s", (1 - (.5 - math.sqrt(.13)) / 3) * 1e-9, 1e-12)
        result(data, "charge", "C", scale * 1e-9 / 96, abs(scale) * 1e-14)

    # At x=.6 the forward body shift reaches its clip. The channel
    # overdrive is triangular around that kink and both end slopes vanish
    # in the off-state drain current.
    data = run.call(CASES / "alias-body.cir")
    up, down = .7/(6*math.sqrt(.1)) - .18, .18
    peak = .42 - .6*down - .5 + .7*math.sqrt(.1)
    over = math.sqrt(3e-6/.005)
    result(data, "peak", "A", -.005*peak**2, 1e-8)
    result(data, "enter", "s", (.6 - (peak - over)/up) * 1e-9, 1e-12)
    result(data, "exit", "s", (.6 + (peak - over)/down) * 1e-9, 1e-12)
    result(data, "charge", "C", -.005e-9*peak**3*(1/up + 1/down)/3, 1e-18)


def trace(run):
    path = run.directory / "trace.csv"
    data = run.call("--generic", "--trace", path, run.write("step", rc()))
    deck = run.directory / "step"
    collision = run.call("--trace", deck, deck, status=("failed",))
    require(collision["error"]["code"] == "E_IO" and deck.read_text() == rc(),
            "Trace path collision overwrote an input file")
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        rows = [{k.lower(): float(v) for k, v in row.items()} for row in reader]
    t, v, i = ([r[key] for r in rows] for key in ["time", "v(a)", "i(v1)"])
    close("start", t[0], 0, 0)
    close("stop", t[-1], 5e-6, 1e-20)
    require(all(a < b for a, b in zip(t, t[1:])), "duplicate or reversed trace time")
    for time, y, current in zip(t, v, i):
        close(f"sample t={time}", y, -math.expm1(-time * 1e6), 1e-3)
        close(f"KCL t={time}", current, (y - 1) * 1e-3, 1e-9)

    def interpolate(xs, ys, target):
        for a, b, ya, yb in zip(xs, xs[1:], ys, ys[1:]):
            if a <= target <= b:
                return ya + (target - a) * (yb - ya) / (b - a)
        raise AssertionError(f"no bracket for {target}")

    result(data, "ta", "s", interpolate(v, t, .5), 1e-18)
    result(data, "va", "V", interpolate(t, v, 1e-6), 1e-12)
    result(data, "current", "A", interpolate(t, i, 1e-6), 1e-15)
    integral = math.fsum((b - a) * (p + q) / 2 for a, b, p, q in zip(t, t[1:], i, i[1:]))
    result(data, "charge", "C", integral, 1e-20)


def events(run):
    data = run.call(CASES / "pulse.cir")
    result(data, "edge", "s", (4690 + 178.7) * 1e-12, 1e-15)
    result(data, "tail", "s", 223.7e-12, 1e-15)
    result(data, "charge", "C", -90e-15, 1e-17)
    result(data, "peak", "V", 1, 1e-6)
    result(data, "middle", "V", .5, 1e-6)

    window = run.write("ramp", """V1 in 0 pwl(0 0 1u 0.5 2u 1)
R1 in 0 1k
.tran to=3u
.measure start v(in) rise=1 level=0.5 from=1u
.measure end v(in) rise=1 level=0.5 to=1u
.measure area v(in) integral from=0.5u to=1.5u
.measure low v(in) min from=0.5u to=1.5u
.measure high v(in) max from=0.5u to=1.5u
""")
    data = run.call(window)
    for name in ["start", "end"]:
        result(data, name, "s", 1e-6, 1e-16)
    result(data, "area", "V*s", .5e-6, 1e-16)
    result(data, "low", "V", .25, 1e-9)
    result(data, "high", "V", .75, 1e-9)


def input_rules(run):
    (run.directory / "models").mkdir()
    run.write(".spiceinit", "Evil defaults\n")
    run.write("load.inc", "R1 in 0 1m\n")
    run.write("models/load.inc", "R1 in 0 1Meg\n")
    run.write("models/sub.inc", ".include load.inc\n")
    top = run.write("top", "V1 in 0 1\n.include models/sub.inc\n.op\n.measure i i(v1)\n")
    run.call("--check", top)
    result(run.call(top), "i", "A", -1e-6, 1e-12)
    titled = run.write("legacy", "Title\nV1 in 0 1\nR1 in 0 1M\n.op\n.measure i i(V1)\n")
    run.call(titled, status=("invalid",))
    result(run.call("--legacy", titled), "i", "A", -1e3, 1e-6)
    base = run.write("valid", rc())
    for args in [("R1.r=1M",), ("R1.r=10kk",), ("R1.r=nan",),
                 ("R1.r=1k", "r1.r=2k"), ("bogus=1",)]:
        run.call(base, *args, status=("invalid",))
    for bad in [".measure missing v(absent) at=1u", ".measure va v(a) at=2u",
                ".measure backwards v(a) max from=3u to=1u", ".mystery activate",
                ".include malformed"]:
        run.call(run.write("malformed", rc(extra=bad)), status=("invalid",))
    floating = run.write("floating", "C1 a 0 1p\n.op\n.measure out v(a)\n")
    run.call(floating, status=("failed",))


GROUPS = (metamorphic, batch, coupled, modes, walk, asymptote, diode, lc, alias, trace, events, input_rules)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("group", nargs="?", choices=[fn.__name__ for fn in GROUPS])
    args = parser.parse_args()
    for fn in GROUPS:
        if args.group and fn.__name__ != args.group:
            continue
        with tempfile.TemporaryDirectory() as directory:
            try:
                fn(Runner(args.binary.resolve(), Path(directory)))
            except (AssertionError, KeyError, ValueError, IndexError, TypeError, OSError,
                    subprocess.TimeoutExpired) as error:
                command = shlex.join([sys.executable, sys.argv[0], str(args.binary), fn.__name__])
                raise SystemExit(f"{fn.__name__} failed with {error!s}\nReplay with {command}") from error


if __name__ == "__main__":
    main()
