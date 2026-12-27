"""Whole-script thermal noise trial with all spatial modes checked offline."""
import argparse
import json
import math
from pathlib import Path
import resource
import statistics
import subprocess
import time

# Ground, horizontal and vertical. C and G share spatial modes in this oracle.
C, R = 10e-12, 100e3
CX, RX = 3e-12, 3e3
CY, RY = 30e-12, 6.7e3


def grid(width, height):
    lines = []
    for i in range(width*height):
        lines += [f"R{i} a{i} 0 {R}", f"C{i} a{i} 0 {C}"]
        if i%width:
            lines += [f"Rx{i} a{i} a{i-1} {RX}", f"Cx{i} a{i} a{i-1} {CX}"]
        if i >= width:
            lines += [f"Ry{i} a{i} a{i-width} {RY}", f"Cy{i} a{i} a{i-width} {CY}"]
    lines += [".ac freq=1", ".measure first v(a0) mag", ".measure second v(a1,a2) mag"]
    return "\n".join(lines)+"\n"


def axis(n):
    for k in range(n):
        scale = math.sqrt((1+(k > 0))/n)
        yield (4*math.sin(math.pi*k/(2*n))**2,
               [scale*math.cos(math.pi*k*(i+.5)/n) for i in range(3)])


def modes(width, height, lag):
    # Independently diagonalize the free-boundary grid by a discrete cosine
    # transform. Combine common and differential observations with signs.
    terms = []
    for lx, (a, b, c) in axis(width):
        for ly, (v, _, _) in axis(height):
            p, q = a*v, (b-c)*v
            capacitance = C + lx*CX + ly*CY
            conductance = 1/R + lx/RX + ly/RY
            terms.append((p*p+q*q-2*p*q*math.exp(-lag*conductance/capacitance))/capacitance)
    return math.sqrt(1.380649e-23*300.15*math.fsum(terms))


def trial(exe, width, height, lags):
    started = time.perf_counter()
    args = [exe, "noise", "-"]
    for lag in lags:
        args += ["--difference", "first", "second", str(lag)]
    raw = subprocess.check_output(args, input=grid(width, height), text=True)
    obj = json.loads(raw)
    values = [q["rms"] for q in obj["differences"]]
    duration = time.perf_counter()-started
    error = max(abs(x/modes(width, height, t)-1) for x, t in zip(values, lags, strict=True))
    if error > 1e-9:
        raise ValueError((width, height, lags, values, error))
    return duration, error, obj["stats"]


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    cmd.add_argument("--side", type=int, default=64)
    cmd.add_argument("--repeats", type=int, default=3)
    args = cmd.parse_args()
    n = args.side
    if n < 3 or args.repeats < 1:
        cmd.error("Use --side >= 3 and --repeats >= 1")
    sweep = [125e-9*8**(i/16) for i in range(17)]
    for width, lags in [(n, [150e-9]), (n, sweep), (n+1, [150e-9])]:
        times, errors, stats = zip(*(trial(args.mirch, width, n, lags) for _ in range(args.repeats)))
        print(json.dumps(dict(width=width, height=n, lag_s=lags, seconds=times,
                              median_s=statistics.median(times), worst_relative=max(errors),
                              counters=stats[-1], peak_child_rss=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)))


if __name__ == "__main__":
    main()
