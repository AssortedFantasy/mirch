"""Drive Xyce with a sampled controller, one transient solve per period."""

import argparse
import json
import os
from pathlib import Path
import resource
import subprocess
import tempfile
import time

from check import FROZEN_NS, errors
from feedback import summarize
from replay import deck, score


def source(name, n, points):
    knots = [name + " PWL("]
    previous = None
    for t, u in points:
        if previous is not None and u != previous[1]:
            for j in range(1, n):
                tj = previous[0]+(t-previous[0])*j/n
                uj = previous[1]+(u-previous[1])*j/n
                knots.append(f"+ {tj:.17g}n {uj:.17g}")
        knots.append(f"+ {t:.17g}n {u:.17g}")
        previous = t, u
    return "\n".join(knots)+")"


def circuit(row, offset, n, step_ns):
    net = deck("xyce", row, offset, step_ns*1000)
    t = row["duty"]*2000
    p = source("Vpm gp in", n, [(0, 0), (2, -12), (t, -12), (t+2, 0), (2000, 0)])
    q = source("Vnm gn 0", n, [(0, 0), (t+22, 0), (t+24, 12), (1978, 12), (1980, 0), (2000, 0)])
    return "\n".join(p if line.startswith("Vpm ") else q if line.startswith("Vnm ")
                     else line for line in net.splitlines())+"\n"


def simulate(args, offset):
    executable = args.xyce.resolve()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    rows = []
    i, v, duty = 1.711895419, 4.799107002, .4
    with tempfile.TemporaryDirectory() as tmp:
        net = Path(tmp) / "case.cir"
        wave = Path(tmp) / "case.cir.csv"
        for k in range(5000):
            row = dict(cycle=k, start_A=i, start_V=v, duty=duty)
            net.write_text(circuit(row, offset, args.knots, args.hold_ns))
            wave.unlink(missing_ok=True)
            process = subprocess.run([executable, net.name], env=env, cwd=tmp, text=True,
                                     capture_output=True, timeout=10)
            try:
                process.check_returncode()
                data = score(wave, row, offset)
            except Exception as exc:
                raise RuntimeError(f"Xyce cycle {k} from {row}: {exc}\n"
                                   f"{process.stdout[-800:]}\n{process.stderr[-800:]}") from exc
            rows.append(dict(ia=i, vo=v, end_i=data["end_A"], end_v=data["end_V"],
                             avg=data["mean_V"], lo=data["min_V"], hi=data["max_V"],
                             loss=data["switch_uJ"], input=data["rail_uJ"],
                             demand=data["load_uJ"], winding=data["winding_uJ"]))
            i, v = data["end_A"], data["end_V"]
            duty = min(.8, max(.1, duty+.0002*(4.8-data["mean_V"])))
    return summarize(rows, offset)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xyce", type=Path)
    parser.add_argument("report", type=Path, help="check.py --full --report file")
    parser.add_argument("--knots", type=int, default=10)
    parser.add_argument("--hold-ns", type=int, default=8)
    parser.add_argument("--frozen", action="store_true")
    args = parser.parse_args()
    if args.knots < 1 or args.hold_ns < 1:
        parser.error("expected positive knot and step controls")
    reference = json.loads(args.report.read_text())["reference"]["runs"][int(args.frozen)]["ref1024"]
    start = time.perf_counter_ns()
    measurements = simulate(args, FROZEN_NS if args.frozen else 801)
    elapsed = time.perf_counter_ns()-start
    diff = errors(measurements, reference)
    rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    print(json.dumps(dict(xyce=measurements, maxrss_KiB=rss, elapsed_ns=elapsed,
                          knots=args.knots, step_ns=args.hold_ns, error=diff)))
    if diff["score"] > 1:
        raise SystemExit("above budget")


if __name__ == "__main__":
    main()
