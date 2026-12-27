"""Time fresh line-periodic cases through full result consumption on Linux."""

import argparse
import json
from pathlib import Path
import resource
from statistics import median
import subprocess
import sys
from time import perf_counter_ns

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests/line"))
from echo_oracle import expected_detuned


def trial(exe, count, reference):
    start = perf_counter_ns()
    stop = count*2000 + 400
    text = f"""Vdrive d 0 pulse(0 1 500p 100p 100p 500p 2n)
Rs d a 150
T1 a 0 b 0 z0=50 td=1n
Rl b 0 150
.tran to={stop}p maxsteps=16
.measure leading v(b) rise={count} level=0.25
.measure trailing v(b) fall={count} level=0.25
.measure last v(b) at={stop-600}p
.measure peak v(b) max
.measure area v(b) integral
.measure charge i(Vdrive) integral
"""
    command = [exe,"-"] + (["T1.td=873p"] if reference else [])
    result = subprocess.run(command,input=text,text=True,capture_output=True,timeout=5)
    data = json.loads(result.stdout)
    elapsed = perf_counter_ns()-start
    method = "line-bounded" if reference else "line-periodic"
    if result.returncode or data["stats"]["method"] != method:
        raise ValueError(f"{count} cycles: {result.stderr} {data}")
    last = .5*(1-.25**count)
    expected = reference or dict(leading=(stop-900+25/last)*1e-12, trailing=(stop-200-25/last)*1e-12,
                    last=last, peak=last, area=(.5*count-last/3)*.6e-9,
                    charge=-(.5*count+2*last/3)*.6e-9/150)
    for key,target in expected.items():
        value = data["results"][key]["value"]
        tol = 2e-15*abs(target)
        if reference:
            tol = {"peak":1e-12,"last":1e-12,"charge":1e-17}.get(key,1e-15)
        if not abs(value-target) <= tol:
            raise ValueError(f"{count} cycles, {key}: observed {value!r}, expected {target!r}")
    return elapsed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path, nargs="?", default=Path("out/mirch"))
    parser.add_argument("--detuned", action="store_true", help="race a line with 873 ps flight time")
    args = parser.parse_args()
    times = {n: [] for n in [10,1000,10**6,10**9]}
    if args.detuned:
        del times[10]
    reference = {n: expected_detuned(n) if args.detuned else None for n in times}
    for _ in range(11):
        for count in times:
            times[count].append(trial(args.mirch.absolute(),count,reference[count]))
    for count, ns in times.items():
        print(f"{count:10} periods, median {median(ns)/1e6:.4f} ms, "
              f"range {min(ns)/1e6:.4f}..{max(ns)/1e6:.4f} ms")
    print("Child peak RSS (Linux KiB)", resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)


if __name__ == "__main__":
    main()
