"""Compare complete decision scripts against an independent cosine-series oracle."""
import argparse
import hashlib
import json
import math
import os
import random
import statistics
import subprocess
import sys
import time
from pathlib import Path

from grid import grid
from worker import spice

HERE = Path(__file__).resolve().parent


def oracle(n):
    # Tensor-product eigenvectors of the free path Laplacian. Voltage and
    # test current sum to zero away from the grounded corner, leaving a
    # unique free-mesh voltage difference and a 1 V common-mode offset.
    source, sink, probe = 0, n*n-1, n*(n-1)+n//3
    modes = []
    for k in range(n):
        norm = math.sqrt((1 if k == 0 else 2) / n)
        modes.append([norm*math.cos(math.pi*k*(x+.5)/n) for x in range(n)])
    u = [0.] * (n*n)
    z = [0.] * (n*n)
    horizontal = [0.] * (n*n)
    vertical = [0.] * (n*n)
    for j in range(n):
        for i in range(n):
            if i+j == 0:
                continue
            phi = [y*x for y in modes[j] for x in modes[i]]
            scale = 1 / (4*(math.sin(math.pi*i/(2*n))**2 + math.sin(math.pi*j/(2*n))**2))
            ux = (phi[source]-phi[sink])*scale
            zx = (phi[probe]-phi[sink])*scale
            for k, val in enumerate(phi):
                u[k] += val*ux
                z[k] += val*zx
                if k % n:
                    horizontal[k] += (val-phi[k-1])**2*scale
                if k >= n:
                    vertical[k] += (val-phi[k-n])**2*scale
    nominal = 1 + u[probe] - u[sink]
    scores = {}
    for k in range(n*n):
        for distance, resistances in ((1,horizontal), (n,vertical)):
            other = k-distance
            if other >= 0 and (distance == n or k % n):
                delta = (u[k]-u[other])*(z[k]-z[other])/(1-resistances[k])
                scores[f"Rmesh_{other}_{k}"] = delta
    winner = max(scores, key=lambda key: abs(scores[key]))
    return dict(witness=winner, nominal=nominal, edited=nominal+scores[winner])


def digest(data):
    return hashlib.sha256(data).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    ap.add_argument("--ngspice", type=Path)
    ap.add_argument("--xyce", type=Path)
    ap.add_argument("--sizes", nargs="+", type=int, default=[8,16])
    ap.add_argument("--repeats", type=int, default=5)
    ap.add_argument("--output", type=Path, default=Path("out/fault.jsonl"))
    options = ap.parse_args()
    if any(n < 4 or n > 32 for n in options.sizes) or options.repeats < 1:
        ap.error("use sizes 4–32 for full sweeps and at least one repeat")
    engines = {key: options.mirch.resolve() for key in ["bound","scan","exhaustive"]}
    for key in ["ngspice","xyce"]:
        path = getattr(options,key)
        if path:
            engines[key] = path.resolve()
    hashes = {key: digest(path.read_bytes()) for key,path in engines.items()}
    revision = subprocess.check_output(["git","rev-parse","HEAD"], text=True).strip()
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    rng = random.Random(401)
    failed = False
    with options.output.open("w") as file:
        for width in options.sizes:
            truth = oracle(width)
            times = {k: [] for k in engines}
            for rep in range(options.repeats):
                for engine in rng.sample(list(engines), len(engines)):
                    cmd = [sys.executable, str(HERE/"worker.py"), engine, str(width), str(engines[engine])]
                    start = time.perf_counter_ns()
                    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
                    got = json.loads(p.stdout) if p.returncode == 0 else {}
                    elapsed = time.perf_counter_ns()-start
                    deck = grid(width)
                    if engine in ("ngspice", "xyce"):
                        deck = spice(engine, width, deck)[0]
                    ok = got.get("witness") == truth["witness"] and all(
                        abs(got[k]-truth[k]) <= 1e-8 for k in ("nominal","edited"))
                    row = dict(revision=revision, engine=engine, binary_sha256=hashes[engine],
                               deck_sha256=digest(deck.encode()), width=width, repeat=rep,
                               elapsed_ns=elapsed, expected=truth, observed=got, ok=ok)
                    if not ok:
                        row["failure"] = p.stderr[-400:] or "wrong winner or excessive error"
                        print(engine, width, row["failure"], file=sys.stderr)
                        failed = True
                    else:
                        times[engine].append(elapsed)
                    print(json.dumps(row,allow_nan=False), file=file, flush=True)
            for engine, samples in times.items():
                if samples:
                    print(width, engine, len(samples), f"median {statistics.median(samples)/1e6:.3f} ms")
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
