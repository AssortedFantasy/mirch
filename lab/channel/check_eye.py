"""Check all-history eyes by physical current balance and short-word enumeration."""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from pathlib import Path

from eye import Lane, Mode, display_interval, read, solve

PAIR = Path(__file__).with_name("pair.json")


def expect(label, x, y):
    if x != y:
        raise ValueError(f"{label}: observed {x}, expected {y}")


def physical(lane, word, shifts, first, phase):
    """Forward waves. Balance currents at each end without a step expansion."""
    def drive(t):
        old = 0
        for i, (bit, shift) in enumerate(zip(word, shifts), first):
            dt = t - (i + shift + lane.skew)
            if dt <= 0:
                return old
            if dt < lane.ramp:
                return old + (int(bit)-old)*dt/lane.ramp
            old = int(bit)
        return old

    result = Q(0)
    for m in lane.modes:
        r = far = Q(0)
        elapsed = phase-m.td-first-shifts[0]-lane.skew
        for k in reversed(range(1 + elapsed//(2*m.td))):
            source = drive(phase - (2*k+1)*m.td)
            near = (source/m.source + 2*r/m.z) / (1/m.source + 1/m.z)
            launched = near-r
            far = (2*launched/m.z)/(1/m.z + 1/m.load)
            r = far-launched
        result += m.gain*far
    return result


def validate(spec, result):
    first, last = result["first"], result["last"]
    for bit, side in enumerate(("low", "high")):
        row = result[side]
        expect("selected bit", int(row["words"][spec["target"]][-first]), bit)
        t = row["phase_UI"]
        a, b = spec["aperture"]
        expect("sampling aperture", a <= t <= b, True)
        actual = Q(0)
        for name, lane in spec["lanes"].items():
            word = row["words"][name]
            shifts = row["shifts_UI"][lane.clock]
            expect("word length", len(word), last-first+1)
            expect("schedule length", len(shifts), len(word))
            expect("jitter range", max(map(abs, shifts)) <= spec["jitter"], True)
            actual += physical(lane, word, shifts, first, t)
        expect("independent replay", actual, row["witness_V"])
        sign = 1 - 2*bit
        expect("directed gap", sign*(row["bound_V"]-actual), row["gap_V"])


def enumerate_eye(lanes, prior, future):
    # All parameters are on the eighth-UI lattice. Every phase or shift
    # corner therefore belongs to this small Cartesian product.
    spec = dict(lanes=lanes, target="d", jitter=Q(1, 8), aperture=[Q(3, 4), Q(5, 4)])
    size = prior+future+1
    words = list(product((0, 1), repeat=size))
    clocks = sorted({lane.clock for lane in lanes.values()})
    timings = list(product((Q(-1, 8), Q(0), Q(1, 8)), repeat=size))
    at = cache(physical)
    low, high = [], []
    for phase in (Q(i, 8) for i in range(6, 11)):
        for chosen in product(timings, repeat=len(clocks)):
            shifts = dict(zip(clocks, chosen))
            for bits in product(words, repeat=len(lanes)):
                patterns = dict(zip(lanes, bits))
                level = sum(at(lane, patterns[name], shifts[lane.clock], -prior, phase)
                            for name, lane in lanes.items())
                (low, high)[patterns["d"][prior]].append(level)
    result = solve(**spec, tolerance=None, limit=prior)
    validate(spec, result)
    expect("exact low", result["low"]["bound_V"], max(low))
    expect("exact high", result["high"]["bound_V"], min(high))
    earlier = solve(**spec, limit=0)
    validate(spec, earlier)
    expect("upper envelope", earlier["low"]["bound_V"] >= max(low), True)
    expect("lower envelope", earlier["high"]["bound_V"] <= min(high), True)


def check_windows():
    ends = [Q(-1, 3), Q(1, 3)]
    expect("rounded inner interval", display_interval(ends, 2, True), ("-0.33", "0.33"))
    expect("rounded outer interval", display_interval(ends, 2), ("-0.34", "0.34"))
    expect("exact singleton", display_interval([ends[1]]*2, 2, True), ("1/3", "1/3"))
    # The matched load reaches 3/4 of its swing after 3/16 UI. The
    # earliest following edge can advance 1/16 UI into a 1/4 UI ramp.
    lane = Lane("tx", [Mode("1/2")], "1/4")
    mask = [Q(1, 8), Q(3, 8)]
    result = solve({"d": lane}, "d", [0, 2], Q(1, 8), mask=mask)
    expect("matched limits", result["guaranteed_UI"], [[Q(13, 16), Q(23, 16)]])
    result = solve({"d": lane}, "d", [0, 2], Q(3, 8), mask=[0, Q(1, 2)])
    expect("only one legal phase", result["guaranteed_UI"], [[Q(9, 8), Q(9, 8)]])
    result = solve({"d": lane}, "d", [1, 1], Q(1, 8), mask=mask)
    expect("point query", result["guaranteed_UI"], [[1, 1]])

    # On [7/8, 9/8] the data coefficient is 1/2. The aggressor adds
    # (a_0-a_-1)*4*(t-1). No knot lies inside, but both ends fail and
    # there is a safe island. Joining the two worst extremes misses it.
    data = Lane("tx", [Mode("1/4")], "1/4")
    a = Lane("tx", [Mode("1/2", gain=-1), Mode("7/8", gain=2),
                    Mode("5/4", gain=-1)], "1/4")
    result = solve({"d": data, "a": a}, "d", [Q(7, 8), Q(9, 8)], 0, mask=mask)
    expect("no interior knots", result["phases"], 2)
    expect("safe interior", result["guaranteed_UI"], [[Q(31, 32), Q(33, 32)]])
    expect("exact answer", result["possible_UI"], result["guaranteed_UI"])

    spec = read(PAIR, ramp=Q(".05"))
    spec.update(aperture=[Q(".85"), Q("1.30")], jitter=Q(".05"))
    mask = [Q(".24"), Q(".34")]
    result = solve(**spec, mask=mask)
    inner, outer = result["guaranteed_UI"], result["possible_UI"]
    expect("two safe islands", (len(inner), len(outer)), (2, 2))
    expect("first gap", Q(".98547") < inner[0][1] < outer[0][1] < Q(".98548"), True)
    expect("second gap", Q("1.16600") < outer[1][0] < inner[1][0] < Q("1.16601"), True)
    # Check the whole of each guaranteed interval again as a standalone
    # worst-case query. Keep the same retained history with a fixed limit.
    for part in inner:
        check = solve(**dict(spec, aperture=part), limit=-result["first"], tolerance=None)
        expect("low mask", check["low"]["witness_V"] <= mask[0], True)
        expect("high mask", check["high"]["witness_V"] >= mask[1], True)


def check():
    check_windows()
    data = Lane("common", [Mode("1/2", source=25, load=85)], "1/4")
    for clock in ("common", "other"):
        aggressor = Lane(clock, [Mode("3/8", gain="-1/4"), Mode("5/8", gain="1/4")],
                         "1/2", "1/4")
        enumerate_eye({"d": data, "a": aggressor}, 1, 0)
    enumerate_eye({"d": Lane("tx", [Mode("1/4", 50, 12, 9)], "1/2", "-1/8")}, 1, 1)

    # These exact thresholds have the same 3/4 V opening as the
    # one-round-trip recurrence v_i = 9 b_i/8 - v_{i-1}/4.
    direct = Lane("tx", [Mode("1/2", source=Q(50, 3), load=150)], "1/4")
    spec = dict(lanes={"d": direct}, target="d", aperture=[1, 1], jitter=0)
    result = solve(**spec)
    validate(spec, result)
    expect("direct bound", result["opening_V"][0], Q(3, 4))
    expect("cap exhausted", solve(**spec, limit=0)["status"], "unresolved")
    expect("prior from rest", solve(**spec, limit=0, tolerance=None)["opening_V"], [Q(9, 8)]*2)
    try:
        solve(**dict(spec, jitter=Q(2, 5)))
    except ValueError as exc:
        if "ramp" not in str(exc):
            raise
    else:
        raise ValueError("accepted overlapping ramps")

    for independent, target in [(False, 106028), (True, -40809)]:
        spec = read(PAIR, independent)
        result = solve(**spec)
        validate(spec, result)
        expect("clock groups", result["status"], "bounded")
        for end in result["opening_V"]:
            expect("eye width in uV", abs(end*1000000-target) < 1, True)
    fast = read(PAIR, ramp=Q(1, 20))
    fast.update(aperture=[Q(".85"), Q("1.30")], jitter=Q(".05"))
    for t in fast["aperture"]:
        result = solve(**dict(fast, aperture=[t, t]))
        expect("safe ends", result["opening_V"][0] > Q(".452"), True)
    result = solve(**fast)
    validate(fast, result)
    expect("hidden closure", result["opening_V"][1] < Q("-.067"), True)
    fast.update(aperture=[Q("1.07")]*2, jitter=Q(".15"))
    interior = solve(**fast)
    validate(fast, interior)
    expect("jitter interior", interior["opening_V"][1] < Q("-.067"), True)
    for side in ("low", "high"):
        expect("interior launch", abs(interior[side]["shifts_UI"]["tx"][-1]) < Q(".15"), True)


if __name__ == "__main__":
    check()
