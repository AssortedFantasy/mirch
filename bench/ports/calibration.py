"""Can forward measurements qualify a second 75 ohm receiver?"""

import argparse
import json
from math import sqrt, tau
import shlex
import subprocess
import sys

# Conductance in units of 1/75 S and capacitance in units of 100 pF.
CASES = {"A": (2, 0), "B": (4, 0), "C": (2, 1), "lower": (1, 0),
         "upper": (5, 0), "boundary": (2.8, 1)}
F0 = 1 / (tau * 75 * 100e-12)
SCALE = 4 * 1.380649e-23 * 300 * 37.5
DRIVE = "Vs s 0 1.4 ac 1\nRs s x 75\nRload y 0 75\n"


def pad(g, k):
    net = ""
    for name, pins, conductance, cap in (
        ("in", "x 0", (5-g)/2, 1-k/2),
        ("link", "x y", g, k),
        ("out", "y 0", g-1, k),
    ):
        if conductance:
            net += f"R{name} {pins} {75/conductance}\n"
        if cap:
            net += f"C{name} {pins} {100*cap}p\n"
    return net


def run(exe, deck, *args):
    cmd = [exe, *args, "-"]
    result = subprocess.run(cmd, input=deck, text=True, capture_output=True, timeout=10)
    if result.returncode:
        raise ValueError(f"{shlex.join(cmd)}\n{deck}{result.stderr}{result.stdout[:300]}")
    return json.loads(result.stdout)


def check(label, value, expected):
    if not abs(value-expected) <= 1e-12:
        raise ValueError(f"{label} got {value}, expected {expected}")


def loaded(g):
    return 2.8*g/(15*g + 7)


def infer_g(readings, error):
    # Noise powers are in units of SCALE. Extremize the straight-line
    # intercept over independent error bars around the two readings.
    (p1, h1), (p2, h2) = readings
    q1 = p1*(1+error) - h1.real/2
    q2 = p2*(1-error) - h2.real/2
    if min(q1, q2) <= 0:
        raise ValueError("noise power too uncertain to invert")
    return (4/q1 - 1/q2)/3


def replay(exe, g, k):
    net = pad(g, k)
    grid = (0.1, 1, 2, 10)
    freqs = [arg for x in grid for arg in ("--freq", str(x*F0))]
    sweep = run(exe, net + ".ac freq=1\n", "ports", "--port", "x,0,75",
                "--port", "y,0,75", *freqs)
    readings = []
    for x, point in zip(grid, sweep["points"], strict=True):
        check("frequency", point["hz"]/F0, x)
        (s11, s12), (s21, s22) = [[complex(*z) for z in row] for row in point["s"]]
        h = 1/(3.5 + 1j*x)
        check("S11", s11, 2*h-1)
        check("S12", s12, h)
        check("S21", s21, h)
        check("S22", s22, 1/(g+1j*k*x) + h/2-1)
        check("g from reflection", (1/(1+s22-s21/2)).real, g)
        if x in (1, 2):
            ac = net + DRIVE + f".ac freq={x*F0}\n.measure rx v(y) mag\n"
            result = run(exe, ac, "noise", "--kelvin", "300", "--input", "Vs")
            sample, = result["results"]["rx"]["points"]
            check("noise frequency", sample["hz"]/F0, x)
            power = sample["output_psd"]/SCALE
            check("normalized noise", power, 1+s22.real)
            readings.append((power, s21))

    # Predict before touching the load. Only the forward transfer and
    # two measured output noise powers enter the prediction.
    prediction = loaded(infer_g(readings, 0))
    low = loaded(max(1, infer_g(readings, .01)))
    high = loaded(min(5, infer_g(readings, -.01)))
    for extra, expected in (("", .2), ("Rextra y 0 75\n", loaded(g))):
        dc = net + DRIVE + extra + ".op\n.measure rx v(y)\n"
        voltage = run(exe, dc)["results"]["rx"]["value"]
        check("output V", voltage, expected)
    check("predicted V", prediction, voltage)
    if not low-1e-12 <= voltage <= high+1e-12 or (low <= .16 <= high) != (g == 2.8):
        raise ValueError(f"unexpected envelope [{low}, {high}] V for {voltage} V")
    return [sqrt(p*SCALE)*1e9 for p, _ in readings], voltage, low, high


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", default="out/mirch")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    if args.show:
        print("case        noise at f, 2f (nV/√Hz)    two loads (mV)    ±1% PSD range (mV)")
    for name, (g, k) in CASES.items():
        try:
            noise, voltage, low, high = replay(args.mirch, g, k)
        except (ValueError, KeyError, TypeError, OSError, subprocess.SubprocessError) as exc:
            print(f"{name} {exc}\nReplay {shlex.join(sys.orig_argv)}", file=sys.stderr)
            return 1
        if args.show:
            print(f"{name:10} {noise[0]:.9f} {noise[1]:.9f}  {voltage*1e3:14.6f}"
                  f"      [{low*1e3:.6f}, {high*1e3:.6f}]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
