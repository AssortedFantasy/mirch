"""Cold subprocess comparisons. Record every attempt, including failures."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import random
import statistics
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.refpaths import reference_bins

from reference import LIMITS, reference


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--refs", type=Path, help="override the reference bin directory (see docs/references.md)")
    parser.add_argument("--engines", nargs="+", default=[
        "extract", "generic-100", "ng-100", "ng-20", "xyce-100", "xyce-20"])
    parser.add_argument("--cases", nargs="+", default=["4x8","8x32","16x64"])
    parser.add_argument("--ratio", type=float, default=.5)
    parser.add_argument("--element", choices=("coupling","shunt","series"), default="coupling")
    parser.add_argument("--stagger", action="store_true",
                        help="opposing finite ramps from an initially settled array")
    parser.add_argument("--edit", type=float, default=1.,
                        help="scale one element at the driven wire's first tap")
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--timeout", type=float, default=20)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.edit<0 or (args.element=="series" and args.edit==0):
        parser.error("edit must be nonnegative for C or positive for R")
    wanted = {key.partition("-")[0] for key in args.engines}
    if not wanted <= {"extract", "generic", "ng", "xyce"}:
        parser.error("choose an extract, generic, ng or xyce setting")
    paths = dict(extract=args.mirch, generic=args.mirch, **reference_bins(parser, wanted, args.refs))
    rng = random.Random(105)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    worker = Path(__file__).with_name("worker.py")
    binaries = {key:paths[key.partition("-")[0]].resolve() for key in args.engines}
    info = {k:dict(binary=str(p), sha256=hashlib.sha256(p.read_bytes()).hexdigest())
            for k,p in binaries.items()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w") as log:
        def save(**data):
            print(json.dumps(data, allow_nan=False), file=log, flush=True)

        save(command=sys.argv, engines=info, limits=LIMITS, python=sys.version)
        for case in args.cases:
            m,n = map(int, case.split("x"))
            ref = reference(m,n,args.ratio,args.edit,args.element,args.stagger)
            save(case=case, reference=ref)
            records = {k:[] for k in args.engines}
            for repeat in range(args.repeat):
                order = list(args.engines)
                rng.shuffle(order)
                for k in order:
                    cmd = [sys.executable, str(worker), str(binaries[k]), k,
                           str(m), str(n), str(args.ratio), str(args.timeout), str(args.edit),
                           args.element, str(int(args.stagger))]
                    start = time.perf_counter_ns()
                    p = subprocess.run(cmd, env=env, capture_output=True, text=True)
                    row = json.loads(p.stdout) if p.returncode==0 else dict(error=p.stderr[-1024:])
                    duration = time.perf_counter_ns()-start
                    row.update(case=case, engine=k, trial=repeat, wall_ns=duration)
                    if "error" not in row:
                        err = {metric:abs(value-ref["fine"][metric])
                               for metric,value in row["values"].items()}
                        row.update(errors=err, worst=max(err[key]/LIMITS[key] for key in LIMITS))
                    row["pass"] = "error" not in row and row["worst"]<=1.
                    records[k].append(row)
                    save(**row)
            for k,rows in records.items():
                ms = statistics.median(r["wall_ns"] for r in rows)/1e6
                rss = max(r.get("child_kib", 0) for r in rows)/1024
                err = max(r.get("worst", math.inf) for r in rows)
                print(f"{case:>10} {k:>12} {ms:9.3f} ms {rss:7.1f} MiB {err:10.3g} x budget",
                      flush=True)


if __name__ == "__main__":
    main()
