"""Optional end-to-end distortion check against exact RC transfer including startup."""
import argparse
from cmath import exp
import json
from math import expm1, hypot, isfinite, pi, tau
from random import Random
from statistics import median
import subprocess


def fixture(rng, startup):
    freq = 10**rng.uniform(1, 9)
    r = 10**rng.uniform(0, 5)
    peak = 10**rng.uniform(-2, 1)
    scales = [1, 10**rng.uniform(-3, -1), 10**rng.uniform(-3, -1)]
    dc = rng.uniform(-3, 3)
    pole = 10**rng.uniform(-2, 1)  # omega * R * C
    c = pole/(tau*freq*r)
    angles = [rng.uniform(-180, 180) for _ in scales]
    cycles = 1 + rng.random() + startup*pole/tau
    order = rng.choice((3, 5, 9))
    lines, source, output = [], [], []
    for k, (scale, angle) in enumerate(zip(scales, angles), 1):
        ref = "0" if k == 1 else f"n{k-1}"
        amp = peak*scale
        lines.append(f"V{k} n{k} {ref} sin({dc if k == 1 else 0} {amp} {k*freq} 0 0 {angle})")
        source.append(amp*exp(1j*pi*angle/180))
        output.append(source[-1]/(1 + 1j*k*pole))
    lines += [f"R1 n3 x {r}", f"C1 x 0 {c}", f".tran to={cycles/freq}",
              f".four {freq} {order} v(x) i(V1)"]

    # Start at the instantaneous drive, then add the homogeneous
    # exponential that makes this initial state agree with the tones.
    # Its complex projection is analytic on any one-cycle interval.
    decay = tau/pole
    delta = (sum(source)-sum(output)).imag
    tail = -2j*delta*exp(-(cycles-1)*decay)*expm1(-decay)
    volts, current = [], []
    for k in range(1, order+1):
        shift = exp(1j*tau*k*cycles)
        v = output[k-1]*shift if k <= len(output) else 0
        drive = source[k-1]*shift if k <= len(source) else 0
        volts.append(v + tail/(decay + 1j*tau*k))
        current.append((volts[-1]-drive)/r)

    def thd(values):
        return 100*hypot(*map(abs, values[1:]))/abs(values[0])

    return "\n".join(lines)+"\n", freq, {"four.v(x)": thd(volts), "four.i(V1)": thd(current)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch")
    parser.add_argument("--count", type=int, default=30)
    parser.add_argument("--case", type=int, help="emit a zero-based case for replay")
    parser.add_argument("--startup", type=float, default=20, help="extra RC time constants before capture")
    parser.add_argument("--steps-per-cycle", type=int, help="cap the step across the full transient")
    args = parser.parse_args()
    if args.count <= 0 or (args.case is not None and args.case < 0):
        parser.error("use a positive count and nonnegative case index")
    if not isfinite(args.startup) or args.startup < 0:
        parser.error("use finite nonnegative startup time constants")
    if args.steps_per_cycle is not None and args.steps_per_cycle <= 0:
        parser.error("use a positive number of steps per cycle")
    rng = Random(321771)
    rows = {method: [] for method in ("bdf", "trap", "sdirk2")}
    for index in range(args.count if args.case is None else args.case+1):
        deck, frequency, expected = fixture(rng, args.startup)
        if args.case is not None:
            if index == args.case:
                print(deck, end="")
                return
            continue
        for method in rows:
            cmd = [args.mirch, "-", "tran.method="+method]
            if args.steps_per_cycle:
                cmd.append(f"tran.maxstep={1/(frequency*args.steps_per_cycle)}")
            run = subprocess.run(cmd, input=deck, text=True, capture_output=True, timeout=30)
            if run.returncode:
                raise RuntimeError((cmd, index, deck, run.stderr, run.stdout))
            results = json.loads(run.stdout)["results"]
            for probe, target in expected.items():
                actual = results[probe]["value"]
                rows[method].append((abs(actual-target), index, probe, target, actual))
    for method, sample in rows.items():
        worst, index, probe, target, actual = max(sample)
        middle = median(row[0] for row in sample)
        print(f"{method}  {len(sample)} results  THD error in percentage points  median {middle:.6g}  "
              f"worst {worst:.6g}  case {index} {probe}  expected {target:.9g}% got {actual:.9g}%")


if __name__ == "__main__":
    main()
