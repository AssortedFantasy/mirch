"""Choose the bypass resistor, checking Mirch against independent impedance bounds."""
import argparse
import json
import math
from pathlib import Path
import shlex
import subprocess
import sys

from bounds import BAND, EDGE, cover, counterexample

DECK = Path(__file__).resolve().parents[2] / "examples/power/bypass.mi"


def ripple(mhz, package, local, damping):
    """Voltage phasor from the three parallel branches, using SI units."""
    s = 2j*math.pi*mhz*1e6
    total = 1/(.020 + s*package*1e-9) + 1/(.020 + s*1e-9 + 1/(s*47e-9))
    if local:
        total += 1/(.010 + damping*.001 + s*200e-12 + 1/(s*local*1e-9))
    return .100 / total


def sample(binary, layout, points):
    """Each point specifies MHz, nH, nF, nominal mOhm and actual mOhm."""
    args = [binary, "--stream", "--experiment", layout,
            "--ask", "in_phase = real(response.v(rail))",
            "--ask", "quadrature = imag(response.v(rail))"]
    lines = []
    for name, (freq, package, local, part, actual) in points.items():
        line = f"{name} {json.dumps(str(DECK), ensure_ascii=False)} tone={freq}MHz package_L={float(package)}nH"
        if local:
            ratio = float(actual/part) if part else 1
            line += f" bypass_C={float(local)}nF damping={part}mOhm ratio={ratio}"
        lines.append(line)
    run = subprocess.run(args, input="\n".join(lines)+"\n", text=True,
                         capture_output=True, timeout=60)
    if run.returncode:
        raise ValueError(run.stderr[:500] or f"simulator exit {run.returncode}")
    values = {}
    rows = run.stdout.splitlines()
    for (name, (f, pkg, cap, _, r)), line in zip(points.items(), rows, strict=True):
        data = json.loads(line)
        if data["case"] != name or data["status"] != "ok" or data["solve"] != "ok":
            raise ValueError(f"invalid answer for {name}: {line[:200]}")
        v = ripple(f, pkg, cap, r)
        for field, target in [("ripple", abs(v)), ("in_phase", v.real), ("quadrature", v.imag)]:
            answer = data["results"][field]
            if (answer["unit"] != "V" or answer["status"] != "ok"
                    or not math.isclose(answer["value"], target, rel_tol=1e-10, abs_tol=1e-12)):
                raise ValueError(f"{name} {field} expected {target:.17g} V, got {answer}")
        values[name] = 1000*data["results"]["ripple"]["value"]
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", default="out/mirch")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    bare = sample(args.mirch, "bare", {"bare": (300, .8, 0, 0, 0)})
    grid = [10**(k/10) for k in range(10, 25)] + [300]
    points = {f"grid{k}": (f, .8, 4.7, 100, 100) for k, f in enumerate(grid)}
    points["miss"] = (91, .8, 4.7, 100, 100)
    points["undamped"] = (91, .8, 4.7, 0, 0)
    rejected = (100, 120, 150, 180, 270, 330)
    for part in rejected:
        freq, pkg, cap, r = counterexample(part)
        points[f"reject{part}"] = (freq, pkg, cap, part, r)

    # The bound covers each entire box. Also check its center with the
    # simulator to detect a discrepancy in the fixture or the solver.
    counts = []
    for name, span, limit in [("band", BAND, 485), ("edge", EDGE, 280)]:
        boxes = list(cover(span, limit))
        counts.append(len(boxes))
        for k, box in enumerate(boxes):
            w, pkg, cap, r = (sum(pair)/2 for pair in box)
            points[f"{name}{k}"] = (w/(2*math.pi), pkg, cap, 220, r)
    points["return"] = points["miss"]
    mv = sample(args.mirch, "fitted", points)
    coarse = max(mv[f"grid{k}"] for k in range(len(grid)))
    if not coarse < 50 < mv["miss"] or mv["miss"] != mv["return"]:
        raise ValueError(f"frequency sweep or restore changed {coarse}, {mv['miss']}, {mv['return']}")
    if args.show:
        print(f"Bare board at 300 MHz {bare['bare']:.3f} mV")
        print(f"No damping resistor at 91 MHz {mv['undamped']:.3f} mV")
        print(f"100 mΩ nominal sweep {coarse:.3f} mV, but 91 MHz reaches {mv['miss']:.3f} mV")
        for p in rejected:
            key = f"reject{p}"
            print(f"{p} mΩ fails at {points[key][0]} MHz with {mv[key]:.3f} mV")
        print(f"220 mΩ passes across the model ranges using {counts[0]} band and {counts[1]} endpoint boxes")


if __name__ == "__main__":
    try:
        main()
    except (KeyError, ValueError, OSError, subprocess.SubprocessError) as error:
        sys.exit(f"Bypass check failed: {error}\nReplay with {shlex.join([sys.executable, *sys.argv])}")
