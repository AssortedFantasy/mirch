"""Certify failure on the resolved nominal deck without a sampled trace."""
from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction as Q


def segments(net):
    """Exact DC/PWL ranges. For a PULSE, only try its first rise and hold."""
    end = net.stop
    knots = {Q(0), end}
    start = net.stop
    waves = {}
    initial = {p: (v,v) for p,v in net.ic.items()}
    initial["0"] = (Q(0), Q(0))
    for p, direction, d in net.sources:
        if "value" in d:
            times, values = [Q(0)], [direction*d["value"]]
        elif "pwl" in d:
            times = d["pwl"][::2]
            values = [direction*v for v in d["pwl"][1::2]]
        elif "pulse" in d:
            lo, hi, delay, rise, _, width, _ = d["pulse"]
            times, values = [Q(0)], [direction*lo]
            if delay:
                times.append(delay)
                values.append(direction*lo)
            times.append(delay+rise)
            values.append(direction*hi)
            end = min(end,delay+rise+width)
        else:
            return
        knots.update(t for t in times if t < end)
        if len(knots) > 128:
            return
        for i in range(1, len(times)):
            if values[i] != values[0]:
                start = min(start, times[i-1])
                break
        waves[p] = times, values
        initial[p] = values[0], values[0]

    # A flat stimulus proves the state is constant only if the initial
    # voltages also satisfy KCL. Checking each branch is sufficient.
    if any(e.current(e.a,e.b,initial) or e.current(e.b,e.a,initial) for e in net.edges):
        start = Q(0)

    def at(t, times, values):
        i = bisect_right(times, t)
        if i == len(times):
            return values[-1]
        f = (t-times[i-1]) / (times[i]-times[i-1])
        return values[i-1] + f*(values[i]-values[i-1])

    times = sorted({t for t in knots if t < end} | {end})
    for a,b in zip(times, times[1:]):
        if a < start:
            continue
        bounds = {}
        for p,wave in waves.items():
            lo, hi = sorted((at(a,*wave), at(b,*wave)))
            bounds[p] = lo, hi
        yield start, a, b, bounds


def violation(net, goal):
    """A contradiction under y >= goal over the entire requested horizon."""
    y = net.target
    if net.initial[y][0] < goal:
        return {"kind": "initial", "node_V": str(net.sign*net.initial[y][0])}
    if net.injections:
        return None
    # For each neighbor z, bound currents entering y and {y,z} through
    # their respective boundaries. Never count internal currents twice.
    box = dict(net.box)
    box[y] = goal, net.top
    bound = defaultdict(Q)
    pair = defaultdict(list)
    for e in net.edges:
        for p,q in [(e.a,e.b), (e.b,e.a)]:
            if p == q:
                continue
            if q in net.cap:
                bound[q] += e.current(p,q,box)
            if p == y and q in net.cap:
                pair[q].append(e)
    cy = net.cap[y]
    spare = cy*(net.ic[y]-goal)
    candidates = []
    for z,edges in pair.items():
        if net.ic[z] >= goal:
            continue
        limit_y = bound[y] - sum(e.current(z,y,box) for e in edges)
        limit_pair = limit_y + bound[z] - sum(e.current(y,z,box) for e in edges)
        if net.ic[z] + spare/net.cap[z] < goal:
            candidates.append((z, edges, limit_y, limit_pair))
    if not candidates:
        return None
    for t0, a, b, clamps in segments(net):
        wave = box | clamps
        for z,edges,limit_y,limit_pair in candidates:
            # Try dyadic subintervals. Their placement affects discovery
            # only. Every returned witness satisfies the exact inequality.
            duration = b-a
            witness = None
            for _ in range(32):
                elapsed = a + duration - t0
                zmax = net.ic[z] + (spare + limit_pair*elapsed)/net.cap[z]
                if zmax < goal:
                    wave[z] = net.floor, min(net.top,zmax)
                    guaranteed = sum(e.current(y,z,wave,lower=True) for e in edges)
                    wave[z] = box[z]
                    margin = guaranteed*duration - spare - limit_y*elapsed
                    if margin > 0:
                        witness = {"kind": "nominal_transfer", "neighbor": z,
                                "prefix_s": t0, "begin_s": a, "end_s": a+duration,
                                "pair_in_A": limit_pair, "probe_in_A": limit_y,
                                "forced_out_A": guaranteed, "margin_C": margin}
                    elif witness:
                        break
                duration /= 2
            if witness:
                return witness
    return None
