"""Which loads deliver 500 mV without disturbing the neighboring wire?"""
import argparse
import json
import math
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.session import run as pair
from bench.session.study import study

SECTIONS = 1000
LOADS = pair.cases("sweep", 256)


def predict(hz, extra, driver, r, c):
    """Start at the receivers. Walk the two wires back to the sources."""
    jw = 2j * math.pi * hz
    series = 10000 / SECTIONS
    ground = jw * 10e-9 / SECTIONS
    coupling = jw * 3e-9 / SECTIONS

    def upstream(x, y):
        ix = x * (1/r + jw*c)
        iy = y * (1/12000 + jw*2e-9)
        if extra:
            iy += y/extra
        for _ in range(SECTIONS):
            between = coupling * (x - y)
            ix += ground*x + between
            iy += ground*y - between
            x += series*ix
            y += series*iy
        return x, y + driver*iy, ix

    # Combine two trial voltage pairs to give 1 V and 0 V at the sources.
    a, b, i = upstream(1, 0)
    d, e, k = upstream(0, 1)
    det = a*e - b*d
    x, y = e/det, -b/det
    into_source = -(i*x + k*y)
    return [part for z in (x, y, into_source) for part in (z.real, z.imag)]


def magnitudes_mv(row):
    return 1000 * math.hypot(*row[:2]), 1000 * math.hypot(*row[2:4])


def passes(row, limit):
    signal, interference = magnitudes_mv(row)
    return signal >= 500 and interference <= limit


def sweep(base, stage, hz, args, extra=None):
    quiet = 12000 / (1 + 12000/extra) if extra else 12000
    design = base.edit("Rquiet.r", quiet)
    if hz != pair.FREQ:
        design = design.edit("ac.freq", hz)
    if args.driver_ohm:
        # Nothing branches before the first series resistor on the quiet wire.
        design = design.edit("Ry1.r", 10000/SECTIONS + args.driver_ohm)
    rows = []
    for index, (r, c, _) in enumerate(LOADS):
        case = f"{stage}, {hz} Hz, load {index} ({r} ohm, {c} F)"
        expected = predict(hz, extra, args.driver_ohm, r, c)
        try:
            answer = design.edit("Rload.r", r).edit("Cload.c", c).ask()
            values = [answer.value(key, "V" if j < 4 else "A")
                      for j, key in enumerate(pair.NAMES)]
        except (RuntimeError, KeyError, ValueError) as exc:
            raise ValueError(f"{case} failed with {exc}") from exc
        errors = []
        for name, actual, target, budget in zip(pair.NAMES, values, expected, pair.BUDGET):
            ratio = abs(actual - target) / budget
            if not math.isfinite(ratio) or ratio > 1:
                raise ValueError(f"{case}, {name} = {actual}, expected {target} ± {budget}")
            errors.append(ratio)
        for limit in (50, args.limit_mv):
            if passes(values, limit) != passes(expected, limit):
                raise ValueError(f"{case}, verdict differs at {limit} mV")
        rows.append(dict(stage=stage, hz=hz, extra_ohm=extra, driver_ohm=args.driver_ohm,
                         load_ohm=r, load_f=c, measured=values, predicted=expected,
                         worst_ratio=max(errors), limit_mv=args.limit_mv,
                         passed=passes(values, args.limit_mv)))
    return rows


def report(groups, args):
    original, low, high, undo = groups
    for index, (first, last) in enumerate(zip(original, undo)):
        if first["measured"] != last["measured"]:
            raise ValueError(f"undo changed load {index}: {first['measured']} -> {last['measured']}")

    def quietest(group):
        candidates = (row for row in group if magnitudes_mv(row["measured"])[0] >= 500)
        return min(candidates, key=lambda row: magnitudes_mv(row["measured"])[1], default=None)

    def load(row):
        return f"{row['load_ohm']} ohm in parallel with {row['load_f']*1e9:g} nF"

    example = quietest(original) or original[0]
    index = original.index(example)
    print(f"Quiet driver {args.driver_ohm:g} ohm. Extra termination {args.extra_ohm:g} ohm.")
    print(f"Need at least 500 mV. Last two columns follow {load(example)}.")
    print(f"Stage       Hz    Pass at 50 mV   Pass at {args.limit_mv:g} mV   Signal mV   Quiet mV")
    for group in groups:
        count = sum(passes(row["measured"], 50) for row in group)
        kept = sum(row["passed"] for row in group)
        signal, quiet = magnitudes_mv(group[index]["measured"])
        print(f"{group[0]['stage']:8} {group[0]['hz']:5}   {count:6}/{len(group)}"
              f"      {kept:6}/{len(group)}    {signal:9.3f}   {quiet:8.3f}")
    both = sum(a["passed"] and b["passed"] for a, b in zip(low, high))
    print(f"{both}/{len(LOADS)} loads pass at both frequencies "
          f"with the extra resistor and {args.limit_mv:g} mV limit.")
    best = quietest(high)
    if best:
        signal, quiet = magnitudes_mv(best["measured"])
        print(f"At 2 kHz the quietest eligible load gives {quiet:.3f} mV "
              f"({signal:.3f} mV received, {load(best)}).")
    else:
        print("No load delivers 500 mV at 2 kHz.")
    worst = max(row["worst_ratio"] for group in groups for row in group)
    print(f"Undo matched exactly. The largest error used {worst:.3g} of its allowance.")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--extra-ohm", type=float, default=12000, help="parallel quiet termination")
    parser.add_argument("--driver-ohm", type=float, default=0, help="series resistance of quiet driver")
    parser.add_argument("--limit-mv", type=float, default=25, help="maximum quiet signal")
    parser.add_argument("--output", type=Path, help="write every observation to a new JSONL file")
    args = parser.parse_args()
    if not args.mirch.is_file():
        parser.error(f"cannot find {args.mirch}. Run make or supply --mirch PATH")
    if not 0 < args.extra_ohm < math.inf:
        parser.error("--extra-ohm must be positive and finite")
    if not 0 <= args.driver_ohm < math.inf or not 0 <= args.limit_mv < math.inf:
        parser.error("--driver-ohm and --limit-mv must be nonnegative and finite")
    if not math.isfinite(12000/args.extra_ohm):
        parser.error("--extra-ohm is too small for this calculation")
    if len(LOADS) != 256 or len(set(LOADS)) != 256:
        raise ValueError("expected 256 distinct load pairs")
    with tempfile.TemporaryDirectory() as tmp:
        deck = Path(tmp) / "pair.cir"
        pair.write_pair(deck, SECTIONS, bridge=False, params=False)
        with study(deck, mirch=args.mirch) as base:
            groups = [sweep(base, "Original", 1000, args),
                      sweep(base, "Parallel", 1000, args, args.extra_ohm),
                      sweep(base, "Parallel", 2000, args, args.extra_ohm),
                      sweep(base, "Undo", 1000, args)]
    report(groups, args)
    if args.output:
        with args.output.open("x") as out:
            for group in groups:
                for row in group:
                    print(json.dumps(row, allow_nan=False), file=out)


if __name__ == "__main__":
    main()
