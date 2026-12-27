"""Cold all-pairs bridge runs with an independent free-grid spectral check."""
import argparse
import cmath
import functools
import hashlib
import json
import math
import os
import resource
import statistics
import subprocess
import sys
import time
from pathlib import Path

from grid import grid


@functools.cache
def rotations(n):
    return [cmath.exp(-2j*math.pi*k/n) for k in range(n//2)]


def fft(values):
    n = len(values)
    if n == 1:
        return values
    even = fft(values[::2])
    odd = [x*r for x, r in zip(fft(values[1::2]), rotations(n))]
    return [a+b for a,b in zip(even, odd)] + [a-b for a,b in zip(even, odd)]


def oracle(n, limit):
    # Solve a different problem: a free mesh driven by one ampere from
    # the last corner to the requested node. The grounded anchor gives
    # a 1 V offset to the physical solution. The zero mode drops out.
    frequencies = [4*math.sin(math.pi*k/(2*n))**2 for k in range(n)]
    norm = [math.sqrt((1 if k == 0 else 2)/n) for k in range(n)]
    phase = [norm[k]*cmath.exp(-.5j*math.pi*k/n) for k in range(n)]

    def basis(i):
        return [norm[k]*math.cos(math.pi*k*(i+.5)/n) for k in range(n)]

    def synth(coeff):
        return [v.real for v in fft([p*c for p,c in zip(phase,coeff)] + [0]*n)[:n]]

    def voltage(row, col):
        y, x, sink = basis(row), basis(col), basis(n-1)
        modes = [synth([(y[i]*x[j]-sink[i]*sink[j])/(frequencies[i]+frequencies[j])
                        if i+j else 0 for j in range(n)]) for i in range(n)]
        grid_v = [v for column in zip(*modes) for v in synth(column)]
        return [1+v-grid_v[-1] for v in grid_v]

    x = voltage(0,0)
    z = voltage(n-1,n//3)
    nominal = x[(n//3)*n+n-1]
    assert abs(nominal-z[0]) < 1e-9
    margin = nominal-limit
    # For a bridge at the source, the effective resistance is x[0].
    critical = x[0]*limit/margin

    # Independently exclude all other pairs without any port solves.
    # Drop the nonnegative resistance penalty, bound the product by
    # extrema in 128 equal voltage bins, and handle ground separately.
    other = max(v*w/margin for v,w in zip(x[1:],z[1:]))
    bins = {}
    minimum, maximum = min(x), max(x)
    for v, w in zip(x,z):
        key = int(128*(v-minimum)/(maximum-minimum))
        a,b,c,d = bins.get(key,(v,v,w,w))
        bins[key] = min(a,v),max(b,v),min(c,w),max(d,w)
    for a,b,c,d in bins.values():
        for u,v,w,h in bins.values():
            other = max(other, max(0,b-u)*max(0,d-w)/margin)
    if other >= critical:
        raise ValueError(f"cosine cross-check inconclusive, upper {other} vs {critical}")
    return dict(critical_ohm=critical, other_upper_ohm=other, nominal_V=nominal, source_V=x[0])


def worker(binary, n, limit, fresh):
    args = [binary,"--fault",f"bridge={limit}"]
    if fresh:
        args.append("--fresh")
    p = subprocess.run([*args,"-"], input=grid(n),
                       text=True, capture_output=True, timeout=120)
    if p.returncode:
        raise RuntimeError(p.stderr + p.stdout[:500])
    result = json.loads(p.stdout)
    result["peak_kib"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    ap.add_argument("--width", type=int, default=128)
    ap.add_argument("--limit", type=float, default=3.9)
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--output", type=Path,default=Path("out/fault-pairs.jsonl"))
    ap.add_argument("--worker", action="store_true")
    ap.add_argument("--fresh", action="store_true")
    opts = ap.parse_args()
    n, limit = opts.width, opts.limit
    if n < 8 or n & (n-1):
        ap.error("spectral reference requires a power-of-two width >= 8")
    if opts.worker:
        print(json.dumps(worker(opts.mirch,n,limit,opts.fresh)))
        return
    expected = oracle(n,limit)
    print("Spectral check", expected)
    cmd = [sys.executable,__file__,"--worker","--mirch",str(opts.mirch),
           "--width",str(n),"--limit",str(limit)]
    if opts.fresh:
        cmd.append("--fresh")
    revision = subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip()
    binary = hashlib.sha256(opts.mirch.read_bytes()).hexdigest()
    elapsed = []
    with opts.output.open("w") as file:
        for repeat in range(opts.repeats):
            start = time.perf_counter_ns()
            proc = subprocess.run(cmd, capture_output=True, text=True,
                                  env=dict(os.environ,OMP_NUM_THREADS="1"))
            got = json.loads(proc.stdout) if proc.returncode == 0 else {}
            dt = time.perf_counter_ns()-start
            elapsed.append(dt/1e6)
            f,stats = got.get("fault",{}),got.get("stats",{})
            ok = (got.get("status") == "ok" and set(f["witness"]) == {"0","n0"}
                  and f["pairs"] == n*n*(n*n+1)//2 == stats["pruned"]+stats["checked"]
                  and f["critical_ohm"][0] <= expected["critical_ohm"] <= f["critical_ohm"][1]
                  and f["nominal_range_V"][0] <= expected["nominal_V"] <= f["nominal_range_V"][1]
                  and f["fail_range_V"][1] < limit < f["pass_range_V"][0])
            print(json.dumps(dict(revision=revision,width=n,limit_V=limit,fresh=opts.fresh,engine_sha256=binary,
                                  repeat=repeat,observed=got,expected=expected,elapsed_ns=dt,
                                  ok=ok)),file=file,flush=True)
            if not ok:
                raise SystemExit(f"failed at width {n} repetition {repeat}: {proc.stderr[:400]} {f}")
    print("Median ms",statistics.median(elapsed),"range",min(elapsed),max(elapsed))


if __name__ == "__main__":
    main()
