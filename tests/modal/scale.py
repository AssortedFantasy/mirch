"""Time a fresh explicit ladder and check its far end via inverse Laplace."""

import cmath
import json
import math
import resource
import subprocess
import sys
import time


def far(n, t, a=24):
    # In RC units solve the transformed tridiagonal equations by recurrence.
    # Stable evaluation of acosh(1 + s/2) for very small s.
    def term(k):
        s = complex(a/2, math.pi*k) / t
        g = 2 * cmath.asinh(cmath.sqrt(s)/2)
        h = cmath.cosh(g/2) / cmath.cosh((n + 0.5)*g)
        return (-1)**k * (h/s).real

    # Fourier inversion with spacing pi/t. Copies of the unit step response
    # at (1+2k)t have total weight <= 1/(exp(a)-1). Refine a as a cross-check.
    return math.exp(a/2)/t * math.fsum([term(0)/2] + [term(k) for k in range(1, 4097)])


def measure(binary, n):
    start = time.perf_counter()
    # Reverse both the orientation and order to exercise graph recognition.
    deck = "V1 0 n0 -1\n" + "".join(
        f"R{i} n{i} n{i-1} 1k\nC{i} 0 n{i} 1n\n" for i in range(n, 0, -1))
    deck += f""".tran to={1000*n*n}u init=given
.measure sample v(n{n}) at={n*n}u
.measure half v(n{n}) rise=1 level=0.5
.measure initial i(V1) at=0
.measure charge i(V1) integral
"""
    p = subprocess.run([binary, "-"], input=deck, text=True, capture_output=True, timeout=60)
    if p.returncode:
        raise RuntimeError(p.stderr)
    result = json.loads(p.stdout)
    vals = {k: m["value"] for k, m in result["results"].items()}
    elapsed = time.perf_counter() - start

    if result["stats"]["method"] != "ladder-rc":
        raise ValueError(result["stats"])
    for t, voltage in ((n*n, vals["sample"]), (vals["half"]*1e6, 0.5)):
        for a in (22, 24):
            ref = far(n, t, a)
            if not abs(voltage - ref) < 1e-8:
                raise ValueError(f"t={t} RC, measured {voltage}, inversion {ref}")
    if abs(vals["initial"] - 1e-3) > 1e-15 or abs(vals["charge"] / (n*1e-9) - 1) > 1e-10:
        raise ValueError(vals)
    print(json.dumps(dict(n=n, seconds=elapsed, values=vals,
                          child_peak_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)))


if __name__ == "__main__":
    measure(sys.argv[1], int(sys.argv[2]))
