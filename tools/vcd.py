"""Export a successful Mirch transient trace as real and sampled logic VCD."""
import argparse
from contextlib import closing
import json
import math
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

from trace_input import rows


SCALES = {f"{n}{unit}": (10**power, n)
          for unit, power in zip(("s", "ms", "us", "ns", "ps", "fs"), range(0, 16, 3))
          for n in (1, 10, 100)}


def thresholds(specs, header):
    levels = {}
    for spec in specs:
        label, _, limits = spec.rpartition("=")
        try:
            low, high = map(float, limits.split(","))
            if not -math.inf < low < high < math.inf:
                raise ValueError
        except ValueError:
            raise ValueError(f"expected COLUMN=LOW,HIGH with finite LOW < HIGH, got {spec!r}") from None
        if label not in header[1:]:
            raise ValueError(f"unknown logic input {label!r}. Choose from {header[1:]}")
        i = header.index(label)
        if i in levels:
            raise ValueError(f"repeated logic input {label!r}")
        levels[i] = (low, high)
    return levels


def write(trace, output, specs, scale, allow_same_tick, logic_only):
    header = next(trace)
    levels = thresholds(specs, header)
    per_second, step = SCALES[scale]
    put = output.write
    put(f"$timescale {scale} $end\n$scope module mirch $end\n")
    if not logic_only:
        put("$var real 64 a0 time_s $end\n")
    for i, label in enumerate(header[1:], 1):
        if logic_only and i not in levels:
            continue
        # Keep the reference a plain identifier even for hierarchical or
        # quoted CSV fields. The index distinguishes colliding spellings.
        name = re.sub("[^a-zA-Z0-9_]+", "_", label).strip("_") or "signal"
        ref = f"ch{i}_{name}"
        original = json.dumps(label).replace("$", r"\u0024")
        put(f"$comment {ref} = {original} $end\n")
        if not logic_only:
            put(f"$var real 64 a{i} {ref} $end\n")
        if i in levels:
            low, high = levels[i]
            put(f"$comment {ref}_logic low <= {low} high >= {high} $end\n")
            put(f"$var wire 1 d{i} {ref}_logic $end\n")
    put("$upscope $end\n$enddefinitions $end\n")

    previous = previous_tick = written_tick = None
    shared = 0
    states = {}
    for sample in trace:
        t = sample[0]
        if t < 0:
            raise ValueError(f"negative trace time {t} s")
        # Avoid a second rounding of t*scale, especially beyond 2^53 ticks.
        num, den = t.as_integer_ratio()
        den *= step
        tick = (num * per_second + den // 2) // den
        if tick >= 1 << 63:
            raise ValueError(f"{t} s exceeds signed 64-bit ticks at {scale}. Choose a coarser --timescale")
        if tick == previous_tick:
            # A discontinuity uses the very next binary64 time for its
            # departing value. Keep both changes in order at this tick.
            if not allow_same_tick and math.nextafter(previous, math.inf) != t:
                raise ValueError(f"{previous} s and {t} s share tick {tick} at {scale}. "
                                 "Choose a finer --timescale or --allow-same-tick")
            shared += 1
        changes = []
        for i, (low, high) in levels.items():
            value = "0" if sample[i] <= low else "1" if sample[i] >= high else "x"
            if value != states.get(i):
                changes.append(f"{value}d{i}\n")
                states[i] = value
        if changes or not logic_only:
            if tick != written_tick:
                put(f"#{tick}\n")
                written_tick = tick
            if previous is None:
                put("$dumpvars\n")
            if not logic_only:
                put("".join(f"r{x} a{i}\n" for i, x in enumerate(sample)))
            put("".join(changes))
            if previous is None:
                put("$end\n")
        previous, previous_tick = t, tick
    if previous_tick != written_tick:
        # Preserve the final quiet interval on a logic-only trace.
        put(f"#{previous_tick}\n")
    return shared


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace", type=Path, help="Mirch CSV, RAW or NPY")
    parser.add_argument("output", type=Path, help="new .vcd file")
    parser.add_argument("--logic", action="append", default=[], metavar="COLUMN=LOW,HIGH",
                        help="add a wire, unknown between the two inclusive logic bands (repeatable)")
    parser.add_argument("--logic-only", action="store_true",
                        help="keep only sampled logic changes and trace bounds")
    parser.add_argument("--timescale", choices=SCALES, default="1fs", metavar="TICK",
                        help="1, 10 or 100 with s, ms, us, ns, ps or fs (default 1fs)")
    parser.add_argument("--allow-same-tick", action="store_true",
                        help="keep ordered changes sharing a tick even beyond adjacent float times")
    args = parser.parse_args()
    if args.logic_only and not args.logic:
        parser.error("--logic-only needs at least one --logic COLUMN=LOW,HIGH")
    try:
        with TemporaryDirectory(dir=args.output.parent) as folder:
            staged = Path(folder) / "trace.vcd"
            with closing(rows(args.trace)) as trace, staged.open("x", encoding="ascii") as out:
                shared = write(trace, out, args.logic, args.timescale, args.allow_same_tick, args.logic_only)
            os.link(staged, args.output)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    if shared:
        print(f"{shared} samples share a tick with the preceding sample. "
              "Viewers may hide earlier changes at these ticks.", file=sys.stderr)


if __name__ == "__main__":
    main()
