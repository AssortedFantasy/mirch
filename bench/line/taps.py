"""Long cable tap voltages from direct sums of exact-time pulse samples."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import subprocess


def seconds(ps):
    # Use the binary64 seconds the simulator receives, then do all delay
    # and modulo operations as exact rational arithmetic.
    return Fraction(float(f"{ps}e-12"))


def deck(n, delays, rs, rl):
    lines = ["Vdrive d 0 pulse(-.25 1 500p 100p 100p 500p 2n)", f"Rs d n0 {rs}"]
    for i, delay in enumerate(delays):
        a, b = f"n{i}", f"n{i+1}"
        if i%3 == 2:
            a, b = b, a
        ports = f"0 {a} 0 {b}" if i%2 else f"{a} 0 {b} 0"
        lines.append(f"T{i} {ports} z0=50 td={delay}p")
    lines += [f"Rl n{n} 0 {rl}", ".tran to=2.0000000004 maxsteps=16"]
    probes = {}
    for i in range(n+1):
        for j, t in enumerate([1999999999800, 2000000000113, 2000000000341]):
            name = f"v{i}_{j}"
            other = i-1 if j == 1 and i else None
            probe = f"n{i},n{other}" if other is not None else f"n{i}"
            lines.append(f".measure {name} v({probe}) at={t}p")
            probes[name] = (i, other, t)
    return "\n".join(lines)+"\n", probes


def predict(delays, rs, rl, positions):
    taps = [0, *itertools.accumulate(map(seconds, delays))]
    period, ramp = seconds(2000), seconds(100)
    # Reduce everything to integer ticks without rounding.
    times = [(i, j, seconds(t)-seconds(500)) for i, j, t in positions]
    ticks = max(t.denominator for t in [*taps, period, ramp, *(t for _,_,t in times)])
    offsets = [int(t*ticks) for t in taps]
    trip = 2*offsets[-1]
    period, ramp, width = (int(t*ticks) for t in [period, ramp, seconds(500)])

    def pulse(t):
        t %= period
        return max(0, min(1, t/ramp, (2*ramp+width-t)/ramp))

    feed = 50/(rs+50)
    load = (rl-50)/(rl+50)
    ratio = load*(rs-50)/(rs+50)
    # All first 96 round trips have arrived, and every pulse starts
    # from zero. The omitted tail must be below 1e-18 V.
    if 1.25*feed*(1+abs(load))*abs(ratio)**96/(1-abs(ratio)) >= 1e-18:
        raise ValueError("increase the independent echo count")
    if min(int(t*ticks) for _, _, t in times) < 96*trip:
        raise ValueError("an echo has yet to arrive")

    def value(i, t):
        if i is None:
            return 0
        x = offsets[i]
        response = math.fsum(ratio**k * (pulse(t-x-k*trip) + load*pulse(t+x-(k+1)*trip))
                             for k in range(96))
        return -.25*rl/(rl+rs) + 1.25*feed*response

    return [value(i,int(t*ticks))-value(j,int(t*ticks)) for i,j,t in times]


def trial(path, case):
    n, spacing, rs, rl = case
    delays = [spacing + 3*i for i in range(n)]
    net, probes = deck(n, delays, rs, rl)
    expected = predict(delays, rs, rl, probes.values())
    proc = subprocess.run([path, "-"], input=net, capture_output=True, text=True, timeout=10)
    result = json.loads(proc.stdout)
    if proc.returncode or result["stats"]["steps"]:
        raise ValueError((case,result))
    worst = max(abs(result["results"][k]["value"]-v) for k,v in zip(probes,expected))
    if worst > 1e-11:
        raise ValueError((case,worst))
    return len(probes), worst


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    cases = itertools.product([2, 3, 5, 9], [67, 83, 150, 225], [15, 50, 80, 150], [25, 50, 100, 150])
    with ThreadPoolExecutor(args.jobs) as pool:
        counts, errors = zip(*pool.map(lambda case: trial(args.mirch.resolve(), case), cases))
    print(f"{sum(counts)} voltage samples, maximum error {max(errors):.4g} V")


if __name__ == "__main__":
    main()
