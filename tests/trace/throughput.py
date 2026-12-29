"""Optional NumPy replay. Time a bank of RC taps through consumption of all columns."""
import argparse
import json
from pathlib import Path
from statistics import median
import subprocess
import tempfile
from time import perf_counter

import numpy as np


def bank(resistance, count):
    lines = ["Vin src 0 pwl(0 0 100n 1 400n 1 500n 0 1000n 0)"]
    for i in range(count):
        lines.extend([f"R{i} src x{i} {resistance+i}", f"C{i} x{i} 0 {10+i}p"])
    return "\n".join([*lines, ".tran to=1u maxstep=100p", f".meas peak v(x{count-1}) max", ""])


def read(path, count):
    if path.suffix == ".csv":
        return np.loadtxt(path, delimiter=",", skiprows=1)
    if path.suffix == ".npy":
        return np.load(path, mmap_mode="r", allow_pickle=False).view("=f8").reshape(-1, count+3)
    with path.open("rb") as f:
        for line in f:
            if line == b"Binary:\n":
                return np.fromfile(f, dtype="=f8").reshape(-1, count+3)
    raise ValueError("missing SPICE binary block")


def check(matrix, resistance, count):
    t, tap = matrix[:, 0], matrix[:, 2:-1]
    assert t[0] == 0 and t[-1] == 1e-6 and np.all(np.diff(t) > 0)
    # Each linear source segment has a ramp particular solution plus
    # an exponential tail. Control every tap and the total source current.
    r = resistance + np.arange(count)
    tau = r * (10 + np.arange(count)) * 1e-12
    start = 0
    initial = 0
    expected = np.empty_like(tap)
    for stop, v, slope in [(1e-7, 0, 1e7), (4e-7, 1, 0), (5e-7, 1, -1e7), (1e-6, 0, 0)]:
        def solution(dt):
            return v + slope*(dt-tau) + (initial-v+slope*tau)*np.exp(-dt/tau)
        which = (t >= start) & (t <= stop)
        expected[which] = solution(t[which, None]-start)
        initial = solution(stop-start)
        start = stop
    source = np.interp(t, [0, 1e-7, 4e-7, 5e-7, 1e-6], [0, 1, 1, 0, 0])
    np.testing.assert_allclose(matrix[:, 1], source, atol=1e-14, rtol=0)
    current = np.sum((expected-source[:, None])/r, axis=1)
    voltage_error = float(np.max(np.abs(expected-tap)))
    current_error = float(np.max(np.abs(current-matrix[:, -1])))
    if not (voltage_error < 2e-6 and current_error < 1e-7):
        raise ValueError(f"peak error {voltage_error} V, {current_error} A")
    return dict(peak_error_V=voltage_error, peak_error_A=current_error)


def trial(mirch, root, suffix, jobs):
    start = perf_counter()
    data = []
    size = 0
    for index, (r, count) in enumerate(jobs):
        path = root / f"{index}.{suffix}"
        p = subprocess.run([mirch, "-", "--trace", path], input=bank(r, count),
                           text=True, capture_output=True, timeout=30, check=True)
        assert json.loads(p.stdout)["status"] == "ok"
        a = read(path, count)
        # Touch every mapped page before stopping the clock.
        assert np.isfinite(a).all()
        data.append(a)
        size += path.stat().st_size
    elapsed = perf_counter() - start
    return elapsed, size, data


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mirch", default="out/mirch")
    cli.add_argument("--pairs", type=int, default=3)
    args = cli.parse_args()
    if args.pairs < 1:
        cli.error("choose at least one pair")
    for name, jobs in [("one", [(1000, 64)]), ("sweep", [(r, 64) for r in (900, 1000, 1100)]),
                       ("extra_tap", [(1000, 65)])]:
        elapsed = {k: [] for k in ("csv", "raw", "npy")}
        sizes = {}
        reference = None
        for j in range(args.pairs):
            for fmt in (elapsed if j % 2 == 0 else reversed(elapsed)):
                with tempfile.TemporaryDirectory() as tmp:
                    dt, sizes[fmt], data = trial(args.mirch, Path(tmp), fmt, jobs)
                    elapsed[fmt].append(dt)
                    if reference is None:
                        reference = [np.array(m) for m in data]
                        errors = [check(m, *job) for m, job in zip(reference, jobs)]
                    for m, ref in zip(data, reference):
                        np.testing.assert_array_equal(m, ref)
        print(json.dumps(dict(case=name, seconds={k: median(v) for k, v in elapsed.items()},
                              bytes=sizes, samples=[len(m) for m in reference], errors=errors)))


if __name__ == "__main__":
    main()
