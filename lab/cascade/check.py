"""Independent finite ladders, sparse edits, and extreme attenuation."""

import cmath
import json
import random
from statistics import median
from time import perf_counter_ns

from cascade import response
from reference import analytic


def explicit(n, r, c, omega, edits, load):
    # Start with a nominal 1 V at the load, march KCL and Ohm's law
    # from right to left, then renormalize to a 1 V drive.
    v, i = 1, load
    values = {n: (v, i)}
    for k in range(n, 0, -1):
        rk, ck = edits.get(k, (r, c))
        i += 1j * omega * ck * v
        v += rk * i
        values[k-1] = v, i
    return {k: (vk/v, ik/v) for k, (vk, ik) in values.items()}


def check(actual, reference):
    error_v = max(abs(actual[k].voltage-v) for k, (v, i) in reference.items())
    error_i = max(abs(actual[k].current-i) for k, (v, i) in reference.items())
    if not (error_v <= 1e-12 and error_i <= 1e-14):
        raise AssertionError(f"max errors {error_v} V and {error_i} A")
    return error_v, error_i


def test():
    rng = random.Random(1079)
    for n in (1, 2, 3, 63, 64, 65, 257):
        edits = {rng.randrange(1, n+1): (rng.random()*200, rng.random()*1e-10)
                 for _ in range(5)}
        for omega in (0, 1e-10, 1e6):
            args = n, 1000/n, 1e-9/n, omega
            load = 1e-3 + 1j * omega * 1e-10
            check(response(*args, range(n+1), edits, load), explicit(*args, edits, load))

    n = 10**12
    args = n, 1000/n, 1e-9/n, 1e6
    probes = (0, 1, 1489, n//2-1, n//2, n//2+1, n-1, n)
    edits = {n//2: (100, 2e-10), n//2+1: (10, 1e-11)}
    baseline = response(*args, probes)
    check(baseline, analytic(*args, probes, {}))
    changed = response(*args, probes, edits)
    error_v, error_i = check(changed, analytic(*args, probes, edits))
    if not abs(changed[n].voltage - baseline[n].voltage) > 0.1:
        raise AssertionError("edit lost")
    if response(*args, probes) != baseline:
        raise AssertionError("baseline failed to recover")

    # Each section now has jωRC=j. Ordinary transfer matrices overflow
    # in a few thousand cells. Check log magnitude against the large-n
    # limit of cosh(h/2)/cosh((n+1/2)h).
    far = response(n, 1e3, 1e-9, 1e6, [n])[n]
    h = 2 * cmath.asinh(cmath.sqrt(1j) / 2)
    log_abs = cmath.log(2 * cmath.cosh(h/2)).real - (n+0.5)*h.real
    if abs(far.log_gain.real - log_abs) > 1e-3:
        raise AssertionError("wrong log attenuation")
    try:
        far.voltage
    except ArithmeticError:
        pass
    else:
        raise AssertionError("silent voltage underflow")

    times = []
    for _ in range(101):
        start = perf_counter_ns()
        values = response(*args, probes, edits)
        pairs = [(v.voltage, v.current) for v in values.values()]
        times.append(perf_counter_ns() - start)
    print(json.dumps(dict(n=n, probes=len(pairs), edits=len(edits),
                          baseline_V=abs(baseline[n].voltage), edited_V=abs(changed[n].voltage),
                          error_V=error_v, error_A=error_i,
                          median_ns=median(times), min_ns=min(times), max_ns=max(times))))


if __name__ == "__main__":
    test()
