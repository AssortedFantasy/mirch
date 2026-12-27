"""Check the peak bounds by exhaustive enumeration and optional ngspice replay."""

import argparse
from bisect import bisect_left
from fractions import Fraction as Q
from itertools import product
import json
from math import isfinite
from pathlib import Path
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from check_eye import check as check_eye
from peak import Line, solve

OFF_GRID = Line(clamp=25, trip=Q("0.7"), ramp=Q("0.25"), phase=Q("0.15"))


def expect(label, actual, expected):
    if actual != expected:
        raise ValueError(f"{label}: got {actual}, expected {expected}")


def sample(line, bits):
    """Independent forward evaluation by physical source and load current balance."""
    last = len(bits)-1 + line.phase
    reflected = Q(0)
    for k in reversed(range(last // line.trip + 1)):
        t = last - k * line.trip
        i = int(t)
        u = Q(bits[i])
        if t-i < line.ramp:
            prev = Q(bits[i-1]) if i else 0
            u = prev + (u-prev)*(t-i)/line.ramp
        # The incoming wave acts as a Thevenin source at either end.
        near = (u/line.source + 2*reflected/line.z) / (1/line.source + 1/line.z)
        launched = near - reflected
        far_i = 2*launched/line.z
        far_g = 1/line.z + 1/line.load
        rx = far_i/far_g
        if line.clamp and rx > line.threshold:
            rx = (far_i + line.threshold/line.clamp) / (far_g + 1/line.clamp)
        reflected = rx - launched
    return rx


def exhaustive(line, bits):
    measured = max(sample(line, p) for p in product((0, 1), repeat=bits))
    result = solve(line, limit=bits, tolerance=None)
    label = f"{line} bits={bits}"
    expect(label, result["peak_V"], measured)
    expect(label+" replay", sample(line, result["bits"]), measured)
    # Even an upper bound from a much shorter search must cover this length.
    short = solve(line, limit=2, tolerance=None)
    if short["upper_all_lengths_V"] < measured:
        raise ValueError(f"{label} escaped two-bit enclosure")


def replay(exe, line, bits, step):
    """Compare with a distributed ngspice T line, at one ns per bit."""
    # For aligned ideal edges the echo sample sees settled values exclusively.
    ramp = line.ramp or Q(1, 8)
    points = ["0 0"]
    prev = "0"
    for i, bit in enumerate(bits, 1):
        if bit != prev:
            points.extend([f"{i}n {prev}", f"{float(i+ramp):.15g}n {bit}"])
        prev = bit
    sample_ns = len(bits) + line.phase + line.trip/2
    deck = ["Transmission line witness", "V1 s 0 PWL("+" ".join(points)+")",
            f"Rs s a {float(line.source):.17g}",
            f"T1 a 0 b 0 Z0={float(line.z):.17g} TD={float(line.trip/2):.15g}n",
            f"Rl b 0 {float(line.load):.17g}"]
    if line.clamp:
        deck.append(f"Bc b 0 i=max(0,v(b)-{float(line.threshold):.17g})/{float(line.clamp):.17g}")
    deck.extend([".option reltol=1e-8 abstol=1e-13 vntol=1e-10",
                 f".tran {step}p {float(sample_ns+1):.15g}n 0 {step}p",
                 ".control", "set wr_singlescale", "set numdgt=16", "run",
                 "wrdata trace v(b)", "quit", ".endc", ".end"])
    with TemporaryDirectory() as directory:
        wd = Path(directory)
        (wd / "line.cir").write_text("\n".join(deck)+"\n")
        result = subprocess.run([str(exe.absolute()), "-n", "-b", "line.cir"], cwd=wd,
                                env=dict(HOME=directory, LC_ALL="C", OMP_NUM_THREADS="1",
                                         PATH="/usr/bin:/bin"), timeout=15,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if result.returncode or not (wd / "trace").exists():
            raise ValueError(f"ngspice exit {result.returncode}, {result.stdout[-800:]}")
        rows = [tuple(map(float, row.split())) for row in (wd / "trace").read_text().splitlines()]
    target = float(sample_ns) * 1e-9
    if not rows or rows[-1][0] < target+0.99e-9:
        raise ValueError(f"truncated ngspice trajectory for {bits}")
    i = bisect_left(rows, (target,))
    (t0, v0), (t1, v1) = rows[i-1:i+1]
    observed = v0 + (v1-v0)*(target-t0)/(t1-t0)
    predicted = float(sample(line, bits))
    if not isfinite(observed) or abs(observed-predicted) > 1e-5:
        raise ValueError(f"{bits} {step} ps ngspice {observed}, expected {predicted} +/- 10 uV")
    return observed-predicted


def benchmark():
    """Time fresh processes through JSON consumption, excluding scoring."""
    import resource

    program = Path(__file__).with_name("peak.py")
    timings = {}
    for _ in range(7):
        for args in (["--tolerance", "1e-12"], ["--bits", "256"]):
            start = perf_counter()
            command = [sys.executable, str(program), "--trip", "7/10", "--phase", "3/20",
                       "--ramp", "1/4", "--clamp", "25", *args]
            result = json.loads(subprocess.check_output(command, timeout=30))
            timings.setdefault(" ".join(args), []).append((perf_counter()-start)*1e3)
            expect("timed replay", sample(OFF_GRID, result["bits"]), Q(result["peak_V"]))
            expect("timed supremum", Q(result["exact_supremum_V"]), Q("0.92165625"))
            if args[0] == "--bits":
                expect("timed fixed length", len(result["bits"]), 256)
            else:
                expect("timed tolerance", Q(result["gap_V"]) <= Q("1e-12"), True)
    for label, ms in timings.items():
        print(f"{label} median {median(ms):.3f} ms, range {min(ms):.3f}..{max(ms):.3f} ms")
    print("child peak RSS (Linux KiB)", resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ngspice", type=Path, help="also replay witnesses using this executable")
    parser.add_argument("--show", action="store_true")
    parser.add_argument("--benchmark", action="store_true", help="time the validated CLI on Unix")
    args = parser.parse_args()
    check_eye()
    if args.benchmark:
        benchmark()
    for line, bound, bits in [(Line(), Q("1.2"), "10101"),
                              (Line(clamp=25), Q("1.0125"), "1101"),
                              (OFF_GRID, Q("0.92165625"), "1111111101011")]:
        exhaustive(line, 4)
        result = solve(line, tolerance=Q("1e-12") if line == OFF_GRID else Q("1e-3"))
        expect("all lengths", result["upper_all_lengths_V"], bound)
        expect("exact supremum", result["exact_supremum_V"], bound)
        expect("witness", result["bits"], bits)
        expect("replay", sample(line, bits), result["peak_V"])
        if args.ngspice:
            for step in (4, 1):
                err = replay(args.ngspice, line, bits, step)
                if args.show:
                    print(f"{bits} max step {step} ps, error {err:.8g} V")
    expect("clamp defeated alternation", sample(Line(clamp=25), "0101"), Q("1.008"))
    expect("honest gap", solve(Line(), limit=1)["status"], "unresolved")
    resonant = Line(source=1, load=5000, trip=Q("0.5"), phase=Q("0.5"), ramp=Q("0.1"))
    expect("repeated echoes must share bits", solve(resonant)["exact_supremum_V"], Q(10000, 5151))
    for case in [resonant, Line(), Line(clamp=25), OFF_GRID,
                 Line(source=50, load=50, ramp=1, phase=0),
                 Line(source=75, load=15, trip=Q("1.7"), phase=0),
                 Line(source=8, load=200, clamp=32, threshold=Q("0.53"),
                      trip=Q("1.41"), ramp=Q("0.9"), phase=Q("0.08")),
                 Line(source=160, load=120, clamp=15, threshold=Q("0.1"),
                      trip=Q("0.3"), ramp=1, phase=Q("0.8"))]:
        exhaustive(case, 8)
    long = solve(OFF_GRID, tolerance=None, limit=256)
    expect("256 bits", sample(OFF_GRID, long["bits"]), long["peak_V"])


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        sys.exit(f"{exc}\nreplay: {' '.join(sys.orig_argv)}")
