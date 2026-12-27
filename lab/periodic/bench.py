"""Interleave fresh Python processes for equal analytical queries, emitting JSON."""

import hashlib
import json
from pathlib import Path
import resource
import statistics
import subprocess
import sys
import time

from check import EDITS, INIT, compare, simulate

SOLVER = Path(__file__).with_name("buck.py")


def run(cycles, direct):
    start = time.perf_counter_ns()
    cmd = [sys.executable, str(SOLVER), "--cycles", str(cycles),
           "--initial", *map(str, INIT)]
    for event in EDITS:
        cmd.extend(["--edit", ",".join(map(str, event))])
    if direct:
        cmd.append("--direct")
    raw = subprocess.run(cmd, check=True, capture_output=True, timeout=30)
    answer = json.loads(raw.stdout)
    elapsed = time.perf_counter_ns() - start
    return dict(direct=direct, ns=elapsed, answer=answer)


if __name__ == "__main__":
    # All runs share the first 5000 cycles. The decaying tail here is below
    # the 1e-10 comparison budget. See check.py for the independent RK4 test.
    baseline = simulate(5000, initial=INIT, edits=EDITS, direct=True)
    runs = []
    medians = {}
    for count in (5000, 100_000, 10**9):
        methods = [False, True] if count < 10**9 else [False]
        times = {direct: [] for direct in methods}
        for _ in range(5):
            for direct in methods:
                row = run(count, direct)
                compare(row["answer"], baseline)
                runs.append(row)
                times[direct].append(row["ns"])
            methods.reverse()
        medians[count] = {"direct" if direct else "hull": statistics.median(samples)
                          for direct, samples in times.items()}
    print(json.dumps(dict(medians_ns=medians, runs=runs, python=sys.version,
                          max_child_rss=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                          solver_sha256=hashlib.sha256(SOLVER.read_bytes()).hexdigest())))
