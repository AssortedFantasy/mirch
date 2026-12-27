"""Independently interpolate raw RC traces and isolate error from sample spacing."""

from bisect import bisect_left
import math
from pathlib import Path
import subprocess
import tempfile

from worker import CASES, ENV, circuit


def read(engine, exe, case, step, rtol="1e-5"):
    _, n, _ = case
    probes = [f"v(o{j})" for j in range(1, n + 1)] + ["i(v1)"]
    signals = " ".join(probes)
    if engine == "generic":
        args = ["--generic", "--trace", "wave"]
        lines = [*circuit(case), f".tran to=5u init=given maxstep={step} rtol={rtol}",
                 ".measure sample v(o1) at=1u"]
    else:
        lines = ["RC", *circuit(case), f".tran 1n 5u 0 {step} UIC"]
        if engine == "ngspice":
            args = ["-n", "-b"]
            lines.extend([f".option klu reltol={rtol}", ".control", "set wr_singlescale",
                          "set wr_vecnames", "set numdgt=16", "run",
                          f"wrdata wave {signals}", "quit", ".endc"])
        else:
            args = ["-quiet"]
            lines.extend([f".options timeint reltol={rtol}",
                          f".print tran format=csv precision=16 file=wave {signals}"])
    with tempfile.TemporaryDirectory() as tmp:
        Path(tmp, "rc.cir").write_text("\n".join([*lines, ".end", ""]), encoding="ascii")
        proc = subprocess.run([exe, *args, "rc.cir"], cwd=tmp, env=dict(ENV, HOME=tmp),
                              timeout=15, text=True, capture_output=True)
        if proc.returncode:
            raise ValueError(f"exit {proc.returncode}: {proc.stderr[-300:]} {proc.stdout[-300:]}")
        data = Path(tmp, "wave").read_text().lower().replace(",", " ").splitlines()
    header = data[0].split()
    indices = [header.index(p) for p in ["time", *probes]]
    rows = []
    for line in data[1:]:
        values = [float(x) for x in line.split()]
        if len(values) != len(header) or not all(map(math.isfinite, values)):
            raise ValueError(f"invalid sample {line[:120]}")
        if rows and rows[-1][0] >= values[indices[0]]:
            raise ValueError(f"time failed to advance {line[:120]}")
        rows.append([values[i] for i in indices])
    if not rows or abs(rows[-1][0] - 5e-6) > 1e-15:
        raise ValueError("truncated transient")
    return list(zip(*rows))


def interpolate(x, y, i, target):
    if not 0 < i < len(x):
        raise ValueError(f"missing bracket for {target}")
    return y[i-1] + (target - x[i-1]) * (y[i] - y[i-1]) / (x[i] - x[i-1])


def measure(times, *signals):
    result = []
    at = bisect_left(times, 1e-6)
    for volts in signals[:-1]:
        crossing = next((i for i in range(1, len(times)) if volts[i-1] < .5 <= volts[i]), 0)
        result.append(interpolate(volts, times, crossing, .5))
        result.append(interpolate(times, volts, at, 1e-6))
    result.append(interpolate(times, signals[-1], at, 1e-6))
    return result


def check(engines, expected):
    # Exact mode has no grid. Check the forced numerical trace once per distinct case.
    paths = ("cold", "parameter", "topology", "split")
    cases = {repr(c): c for path in paths for c in CASES[path]}
    if "mirch" in engines and "generic" not in engines:
        engines = dict(engines, generic=engines["mirch"])
    if "ng-control" in engines and "ngspice" not in engines:
        engines = dict(engines, ngspice=engines["ng-control"])
    for engine, exe in engines.items():
        if engine in ("mirch", "ng-control"):
            continue
        for case in cases.values():
            r, n, caps = case
            tau = r * sum(caps) * 1e-12
            previous = None
            for step in ("10n", "5n"):
                columns = read(engine, exe, case, step)
                values = measure(*columns)
                times = columns[0]
                tail = [math.exp(-time / tau) for time in times]
                volts = [1 - x for x in tail]
                exact_grid = measure(times, *([volts] * n), [-n*x/r for x in tail])
                for i, (key, ideal, budget, unit) in enumerate(expected(case)):
                    checks = [(values[i], ideal, budget), (exact_grid[i], ideal, budget / 10)]
                    if previous is not None:
                        checks.append((values[i], previous[i], budget / 10))
                    for actual, reference, limit in checks:
                        if not abs(actual - reference) <= limit:
                            raise ValueError(f"{engine} {case} {step} {key} {actual} {unit}, "
                                             f"expected {reference} within {limit}")
                previous = values


def explain_grid():
    """Split the measured timing error into sampling error and the remaining shift."""
    import argparse
    parser = argparse.ArgumentParser(description=explain_grid.__doc__)
    parser.add_argument("ngspice", type=Path, help="path to ngspice 47")
    exe = parser.parse_args().ngspice.absolute()
    case = (500, 1, [1000])
    tau = 500e-9
    exact = tau * math.log(2)
    print("reltol samples left_ns right_ns total_ns sampling_ns remaining_ns")
    for tol in ("1e-3", "1e-4", "1e-5", "1e-6", "1e-7"):
        times, v, i = read("ngspice", exe, case, "100n", tol)
        k = bisect_left(v, .5)
        measured = measure(times, v, i)[0]
        sampled = measure(times, [-math.expm1(-t / tau) for t in times], i)[0]
        values = times[k-1], times[k], measured-exact, sampled-exact, measured-sampled
        print(tol, len(times), *(f"{x * 1e9:.6f}" for x in values))


if __name__ == "__main__":
    explain_grid()
