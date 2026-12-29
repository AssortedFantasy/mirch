"""Time complete Python Jacobian jobs. Every measurement and slope has an analytic oracle."""
import argparse
import cmath
import json
import math
import os
from pathlib import Path
import resource
from statistics import median
import subprocess
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[2]
OMEGA = 1e6
AT = 1e-6


def closed_form(analysis, r, c, load):
    if analysis == "ac":
        z = 1 + r/load + 1j*OMEGA*r*c
        # Return derivatives with respect to log R and log C so the
        # units of both columns agree with those of their measurement.
        dr, dc = (z - 1)/z, 1j*OMEGA*r*c/z
        mag = 1/abs(z)
        yield mag, -mag*dr.real, -mag*dc.real
        yield tuple(-math.degrees(v) for v in (cmath.phase(z), dr.imag, dc.imag))
    else:
        k = load/(r + load)
        u = AT/(k*r*c)
        v = -k*math.expm1(-u)
        dc = -k*u*math.exp(-u)
        yield v, (k-1)*v + k*dc, dc


def run(backend, path, analysis, job):
    sys.path.insert(0, str(ROOT / "python"))
    from mirch import Circuit, Differentiable

    options = {"mirch": path} if backend == "stream" else {"backend": "native", "library": path}
    start = perf_counter()
    worst = 0.
    for edit in range(2 if job == "edit" else 1):
        circuit = (Circuit().voltage("V1", "p", 0, 1, ac=1).resistor("R1", "p", "q", 1000)
                   .resistor("R2", "q", 0, 2000))
        circuit.capacitor("C1", "q", 0, "1n", **({"ic": 0} if analysis == "tran" else {}))
        if edit:
            circuit.resistor("R3", "q", 0, 2000)
        if analysis == "ac":
            circuit.ac(OMEGA/(2*math.pi)).measure("gain", "v(q) mag").measure("phase", "v(q) phase")
            outputs = {"gain": "V", "phase": "deg"}
        else:
            circuit.tran(to="2u", init="given").measure("sample", "v(q) at=1u")
            outputs = {"sample": "V"}
        with Differentiable(circuit, ["R1.r", "C1.c"], outputs, **options) as sim:
            for i in range(64 if job == "sweep" else 1):
                r = 1000. + 30*i
                c = 1e-9 + 20e-12*((19*i) % 64)
                y, jac = sim([r, c])
                refs = closed_form(analysis, r, c, 1000 if edit else 2000)
                for value, (dr, dc), expected in zip(y, jac, refs, strict=True):
                    for a, b in zip((value, r*dr, c*dc), expected, strict=True):
                        if not math.isfinite(a):
                            raise ValueError(f"{analysis} {r} {c} nonfinite value")
                        worst = max(worst, abs(a/b-1))
    if worst > (1e-10 if analysis == "ac" else 1e-4):
        raise ValueError(f"{analysis} {job} relative error {worst}")
    elapsed = perf_counter() - start
    scale = 1024 if sys.platform == "darwin" else 1
    rss = [resource.getrusage(who).ru_maxrss / scale
           for who in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)]
    print(json.dumps(dict(error=worst, session_s=elapsed, peak_kib=rss)))


def benchmark():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("library", type=Path)
    parser.add_argument("--repeat", type=int, default=7)
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("Need at least one pair")
    paths = {"stream": args.mirch, "native": args.library}
    for analysis in ("ac", "tran"):
        for job in ("cold", "sweep", "edit"):
            samples = {key: [] for key in paths}
            for i in range(args.repeat):
                for backend in (reversed(paths) if i % 2 else paths):
                    cmd = [sys.executable, __file__, "--run", backend, paths[backend], analysis, job]
                    start = perf_counter()
                    output = subprocess.check_output(cmd, env=dict(os.environ, MIRCH_THREADS="1"))
                    elapsed = perf_counter() - start
                    samples[backend].append(dict(json.loads(output), wall_s=elapsed))
            medians = {k: median(t["wall_s"] for t in runs) for k, runs in samples.items()}
            print(json.dumps(dict(analysis=analysis, job=job, median_s=medians, samples=samples)),
                  flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--run"]:
        run(*sys.argv[2:])
    else:
        benchmark()
