"""Find capture times in an independent check.py report. All times are ps."""
import argparse
import json
import math
from pathlib import Path

from adder import SLEW, case_id


def opportunities(report, label, index, setup, hold, pins=()):
    """Return sample intervals and the event or window limiting each end."""
    case = case_id(label)
    data = report["cases"][label]
    wave = data["gold"]["wave"][index]
    previous = case.expected(data["operands"][index])
    start = wave["launch_ps"]
    end = start + case.span
    midpoint = start + SLEW/2
    shared = [(start+setup, end-hold, "start", "end")]
    for pin in pins or wave["expected"]:
        high = wave["expected"][pin]
        # Enter a valid high above 80%, or a valid low below 20%.
        enter = 80 if high else -20
        left = start if previous[pin] == high else None
        valid = []
        for code, t in wave["pins"][pin]["events"]:
            if code == enter:
                left = t
            elif code == -enter:
                valid.append((left, t))
                left = None
        valid.append((left, end))  # the reference checks every final rail

        # The entire setup and hold interval must fit on each pin.
        common = []
        for a, b, first, last in shared:
            for begin, finish in valid:
                lo = max(a, begin + setup)
                hi = min(b, finish - hold)
                if lo < hi:
                    common.append((lo, hi, first if lo == a else pin, last if hi == b else pin))
        shared = common
    return [(a-midpoint, b-midpoint, first, last) for a, b, first, last in shared]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("case")
    parser.add_argument("window", type=int, help="zero-based launch index")
    parser.add_argument("pins", nargs="*", help="default to every observed bit")
    parser.add_argument("--setup", type=float, default=20)
    parser.add_argument("--hold", type=float, default=20)
    args = parser.parse_args()
    if args.window < 0 or not all(math.isfinite(t) and t >= 0 for t in (args.setup, args.hold)):
        parser.error("window, setup and hold must be finite and nonnegative")
    try:
        intervals = opportunities(json.loads(args.report.read_text()), args.case, args.window,
                                  args.setup, args.hold, args.pins)
    except (KeyError, IndexError, ValueError, OSError) as error:
        parser.error(f"check report, case, window and pin names ({error})")
    print("Estimated capture intervals after the first input midpoint")
    for a, b, first, last in intervals:
        print(f"{a:9.3f} … {b:9.3f} ps    opens at {first}, closes at {last}")
    if not intervals:
        print("No positive-width interval fits the requested setup and hold.")
