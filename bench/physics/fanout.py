"""Replay a distributed capacitive load, a load edit and a larger array.

Run from the repository root with one or more Mirch executables.
"""
import argparse
import json
import math
import resource
from pathlib import Path
import statistics
import subprocess
import tempfile
import time


def deck(n, method):
    # Each triplet has identical ideal supplies and inputs. Repeating the
    # triplet cannot affect propagation delay, but increases supply charge.
    lines = Path("examples/physics/inverter.cir").read_text().splitlines()
    inputs = [line for line in lines if line.startswith(("V", ".model", ".temp"))]
    for i in range(n):
        inputs.extend([f"Mp{i} out{i} in vdd vdd p w=4u l=.18u",
                       f"Mn{i} out{i} in 0 0 n w=2u l=.18u",
                       f"Cl{i} out{i} 0 {20 + i % 3}f"])
    inputs.extend([f".tran method={method} to=1n maxstep=10p rtol=1e-5 atol=1e-7",
                   ".measure first v(out0) fall=1 level=.9",
                   f".measure last v(out{n-1}) fall=1 level=.9",
                   ".measure charge i(Vdd) integral", ".end"])
    return "\n".join(inputs) + "\n"


def run(exe, method, n):
    with tempfile.TemporaryDirectory() as tmp:
        start = time.perf_counter()
        for count in (n, n + 3):
            Path(tmp, f"{count}.cir").write_text(deck(count, method))
        stream = f"cold {tmp}/{n}.cir\nedit - Cl0.c=22f\nmore {tmp}/{n+3}.cir\n"
        p = subprocess.run([exe, "--stream", "--reuse", "--profile"], input=stream,
                           text=True, capture_output=True, timeout=180)
        if p.returncode:
            raise RuntimeError(p.stdout + p.stderr)
        rows = [json.loads(row) for row in p.stdout.splitlines()]
        if [row["case"] for row in rows] != ["cold", "edit", "more"]:
            raise ValueError("expected three stream replies")
        values = []
        for row in rows:
            if row["status"] != "ok" or row["stats"]["method"] != method:
                raise ValueError(row)
            values.append(tuple(row["results"][key]["value"] for key in ("first", "last", "charge")))
        wall = time.perf_counter() - start
    first, last, q = values[0]
    if not (0 < first < last < 1e-9 and q > 0 and values[1][2] > 0):
        raise ValueError(values)
    check(values[1][:2], [last, last])
    check(values[2], [first, last, q * (n + 3) / n])
    return values, wall, sum(row["stats"]["profile"]["device_seconds"] for row in rows)


def check(values, expected):
    for v, ref in zip(values, expected, strict=True):
        if not math.isclose(v, ref, rel_tol=3e-5):
            raise ValueError(f"{v} differs from {ref} by more than 30 ppm")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executables", nargs="+")
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--triplets", type=int, default=43)
    parser.add_argument("--method", choices=["bdf", "trap", "sdirk2"], default="bdf")
    args = parser.parse_args()
    if min(args.triplets, args.repeat) < 1:
        parser.error("positive triplet and repeat counts required")
    reference = None
    max_rel_error = 0.0
    timings = {exe: [] for exe in args.executables}
    for i in range(args.repeat):
        for exe in args.executables[::(-1 if i % 2 else 1)]:
            values, wall, device = run(exe, args.method, 3 * args.triplets)
            if reference is None:
                reference = values
                print(f"first/last [s], charge [C] for each request: {values}", flush=True)
            for actual, expected in zip(values, reference, strict=True):
                check(actual, expected)
                max_rel_error = max(max_rel_error, *(abs(a / b - 1)
                                                     for a, b in zip(actual, expected, strict=True)))
            timings[exe].append((wall, device))
    for exe, times in timings.items():
        wall, device = zip(*times)
        print(f"{exe} {args.method} total wall {statistics.median(wall):.4f} s "
              f"[{min(wall):.4f}, {max(wall):.4f}], devices {statistics.median(device):.4f} s")
    print(f"maximum relative difference from first run {max_rel_error:.3g}, "
          f"largest child ru_maxrss {resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}")


if __name__ == "__main__":
    main()
