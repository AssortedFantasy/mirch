"""Challenge near-cancelled conductances with and without a saturated transistor."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory


def sweep(binary, folder, seed, mos, show):
    rng = random.Random(seed)
    devices = ["Gon x 0 ref x {g}", "Goff 0 x ref 0 {g}", "R1 x 0 {r}",
               "Gin 0 x ref 0 {drive}"]
    if mos:
        devices.append("M1 x gate 0 0 mn w=1u l=1u")
    for k in range(8):
        if k:
            rng.shuffle(devices)
        raw = [".param g=1 r=1 vin=1 drive=1n", "Vref ref 0 {vin}", "Vgate gate 0 1",
               ".model mn nmos (level=1 vto=.99 kp=2u)", *devices, ".op", ".measure out v(x)"]
        (folder/f"{k}.cir").write_text("\n".join(raw) + "\n")

    requests = []
    targets = []
    for n in range(1200):
        g = 2**rng.uniform(-4, 4)
        vin = 2**rng.uniform(-1, 7)
        r = (1-10**rng.uniform(-8.5, -5.5))/g
        x = rng.uniform(.02, .2)
        channel = 100e-12 if mos else 0.
        drive = (x*(1/r-g)+channel)/vin
        requests.append(f"c{n} {n%8}.cir g={g:.17g} vin={vin:.17g} r={r:.17g} drive={drive:.17g}\n")
        # Exact rational operations on the rounded inputs. Above 10 mV
        # the Level 1 device is saturated and draws 100 pA.
        current = Fraction(drive)*Fraction(vin) - Fraction(channel)
        expected = current / (1/Fraction(r) - Fraction(g))
        if expected <= .01:
            raise AssertionError(requests[-1])
        targets.append(float(expected))

    process = subprocess.run([binary, "--generic", "--batch"], input="".join(requests),
                             cwd=folder, text=True, capture_output=True, timeout=60)
    counts = Counter()
    worst = 0
    first = None
    for n, (line, target) in enumerate(zip(process.stdout.splitlines(), targets, strict=True)):
        data = json.loads(line)
        if data["case"] != f"c{n}":
            raise AssertionError(line)
        if data["status"] == "ok":
            value = data["results"]["out"]["value"]
            error = abs(value-target)
            status = "ok" if error <= 1e-9 else "wrong"
            worst = max(worst, error)
        else:
            status = data["status"]
        counts[status] += 1
        if status != "ok" and first is None:
            first = (requests[n], target, line)
    if show or first:
        print("MOS" if mos else "linear", dict(counts), f"maximum absolute error {worst:.8g} V")
    if first:
        print("First discrepancy", *first)
    return first is None and process.returncode == 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--seed", type=int, default=913226)
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        passed = [sweep(args.binary.resolve(), Path(work), args.seed, mos, args.show)
                  for mos in (False, True)]
    raise SystemExit(0 if all(passed) else 1)
