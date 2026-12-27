"""Check the analytical buck against RK4, all-cycle evaluation and adversarial inputs."""

import math
from dataclasses import replace
from random import Random

from buck import Buck, Orbit, simulate

FIELDS = ("end_i", "end_v", "min_v", "max_v", "max_i", "max_ripple_v")
EDITS = [(2000, 801e-9, 1.2), (3000, 801e-9, 2.4)]
INIT = (1.7, 4.78)


def compare(a, b, tolerance=1e-10):
    for key in FIELDS:
        if abs(a[key] - b[key]) > tolerance:
            raise AssertionError(f"{key} {a[key]} vs {b[key]} exceeds {tolerance}")
    if "spans" in b:
        recovery = [s["recovered"] for s in a["spans"]]
        expected = [s["recovered"] for s in b["spans"]]
        assert recovery == expected, (recovery, expected)


def rk4(count, edits, initial, subdivisions):
    """Numerically solve in physical units, integrating mean voltage as a third state."""
    c = Buck()
    i, v = initial
    r = 2.4
    vmin = vmax = v
    imax = i
    ripple = 0
    changes = {}
    for index, t, resistance in edits:
        changes.setdefault(index, {})[t] = resistance
    means = []
    for n in range(count):
        update = changes.get(n, {})
        lo = hi = v
        area = start = 0.0
        for stop in sorted({*update, c.on, c.period}):
            u = c.high if start < c.on else 0.0
            steps = math.ceil((stop - start)/c.period * subdivisions)
            h = (stop - start) / steps
            for _ in range(steps):
                di = (u-v)/c.L
                dv = (i-v/r)/c.C
                i2, v2 = i + di*h/2, v + dv*h/2
                di2 = (u-v2)/c.L
                dv2 = (i2-v2/r)/c.C
                i3, v3 = i + di2*h/2, v + dv2*h/2
                di3 = (u-v3)/c.L
                dv3 = (i3-v3/r)/c.C
                i4, v4 = i + di3*h, v + dv3*h
                di4 = (u-v4)/c.L
                dv4 = (i4-v4/r)/c.C
                area += (v + 2*v2 + 2*v3 + v4)*h/6
                i += (di + 2*di2 + 2*di3 + di4)*h/6
                v += (dv + 2*dv2 + 2*dv3 + dv4)*h/6
                imax, lo, hi = max(imax, i), min(lo, v), max(hi, v)
            r = update.get(stop, r)
            start = stop
        means.append(area / c.period)
        vmin, vmax, ripple = min(vmin, lo), max(vmax, hi), max(ripple, hi-lo)
    spans = []
    start = 0
    for stop in [*changes, count]:
        if stop > start:
            good = [abs(m - 4.8) <= 0.048 for m in means[start:stop]]
            first = next((k for k in range(len(good)-19) if all(good[k:k+20])), None)
            spans.append(dict(recovered=None if first is None else start + first))
        start = stop + 1
    return dict(end_i=i, end_v=v, min_v=vmin, max_v=vmax, max_i=imax,
                max_ripple_v=ripple, spans=spans)


def check():
    orbit = Orbit(Buck(), 2.4)
    z = orbit.fixed
    edge_ripple = abs((orbit.high + (z-orbit.high)*orbit.up).real - z.real)
    assert edge_ripple < 41e-6, edge_ripple
    for n in (1, 100):
        steady = simulate(n, direct=True)
        assert abs(steady["max_ripple_v"] - 6.54843e-3) < 2e-9
        assert abs(steady["max_i"] - 2.288105) < 1e-7
        assert abs(steady["end_v"] - 4.799107002) < 1e-9
        assert abs(steady["end_i"] - 1.711895419) < 1e-9
    case = dict(initial=INIT, edits=EDITS)
    reference = simulate(5000, direct=True, **case)
    compare(simulate(5000, **case), reference)
    for resolution, tolerance in [(40, 20e-6), (160, 2e-6)]:
        compare(reference, rk4(5000, EDITS, INIT, resolution), tolerance)

    # Preserve the same local transition even when it lies a billion cycles later.
    n = 10**9
    far = [(n + k, t, r) for k, t, r in EDITS]
    long = simulate(n+5000, initial=INIT, edits=far)
    compare(long, {key: reference[key] for key in FIELDS})
    assert long["cycles_resolved"] <= 160
    assert [s["recovered"] for s in long["spans"]] == [0, n+2088, n+3177]
    assert simulate(19)["spans"][0]["recovered"] is None
    assert simulate(20)["spans"][0]["recovered"] == 0
    assert simulate(50, initial=(0, 0))["spans"][0]["recovered"] is None

    edits = [(0, 3e-9, 1.2), (0, 800e-9, 2.4), (0, 801e-9, 1.2)]
    compare(simulate(1, initial=INIT, edits=edits), rk4(1, edits, INIT, 512), 2e-7)
    delayed = simulate(n+1, edits=[(n, 801e-9, 1.2)])
    early = simulate(n+1, edits=[(n, 800e-9, 1.2)])
    assert abs(delayed["end_v"] - early["end_v"]) > 80e-6
    for invalid in [dict(load=0.3), dict(initial=(math.nan, 0)),
                    dict(edits=[(1, 1e-9, 2)]), dict(edits=edits[::-1])]:
        try:
            simulate(1, **invalid)
        except ValueError:
            continue
        raise AssertionError(f"accepted {invalid}")

    # Probe angular wrap, many interior extrema, near aliasing and arbitrary states.
    rng = Random(9121)
    for phase in (0.05, 0.7, 1.57, math.pi, math.tau, 6.7, 11.3, 37, 93):
        for load in (0.38, 2.4, 43.0):
            base = Orbit(Buck(), load)
            circuit = replace(Buck(), period=phase/base.w, duty=rng.uniform(0.01, 0.99))
            kwargs = dict(circuit=circuit, load=load,
                          initial=(rng.uniform(-5, 7), rng.uniform(-7, 15)))
            compare(simulate(1000, **kwargs), simulate(1000, direct=True, **kwargs))


if __name__ == "__main__":
    check()
