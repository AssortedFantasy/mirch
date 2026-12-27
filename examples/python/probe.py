"""Can a second, imperfect probe tell whether the unprobed board meets its deadline?"""
import math
from pathlib import Path
import sys

from mirch import study

DECK = Path(__file__).with_name("probe.mi")


def delay_bounds(heavy, light):
    """Seconds to 50% given 1% amplitude errors, a 9 pF probe and a 2–4 pF probe."""
    if not all(math.isfinite(x) and x > 0 for x in (heavy, light)):
        raise ValueError("Expected positive, finite AC magnitudes")
    omega = 2 * math.pi * 1e6
    tau9 = 1e-6  # known from a separate step test with the 9 pF probe
    reference = math.hypot(1, omega * tau9)

    def bound(ratio, pf):
        # Source amplitude cancels if both measurements use the same drive.
        tau = math.sqrt(max(0, (ratio * reference)**2 - 1)) / omega
        return (tau9 - 9 * (tau9 - tau) / (9 - pf)) * math.log(2)

    ratio = heavy / light
    if ratio * .99 > 1.01:
        raise ValueError("A heavier capacitive load cannot increase the AC response")
    lo = max(0, bound(ratio * .99 / 1.01, 4))
    hi = min(tau9 * math.log(2), bound(ratio * 1.01 / .99, 2))
    if lo > hi:
        raise ValueError("Measurements incompatible with the assumed RC model")
    return lo, hi


def main(mirch):
    with study(DECK, mirch=mirch, experiment="attached") as base:
        for resistance in (100, 70, 50):
            # Every board has the same 1 us time constant with the heavy probe.
            board = (base.edit("lead.value", f"{resistance}kOhm")
                     .edit("storage.value", f"{1000 / resistance - 9}pF"))
            heavy = board.ask().value("level", "V")
            light = board.edit("probe.value", "3pF").ask().value("level", "V")
            lo, hi = delay_bounds(heavy, light)
            decision = "pass" if hi <= 250e-9 else "miss" if lo > 250e-9 else "uncertain"

            # Hold out the unprobed measurement until after the prediction.
            truth = board.experiment("removed").ask()
            if truth.status("half") == "no_crossing_in_window":
                observed = f"only {1000 * truth.value('final', 'V'):.1f} mV at 250 ns"
            else:
                observed = f"500 mV at {1e9 * truth.value('half', 's'):.1f} ns"
            print(f"{resistance:3} kΩ   {lo*1e9:5.1f}–{hi*1e9:5.1f} ns   {decision:<10} {observed}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: python3 probe.py PATH_TO_MIRCH")
    main(sys.argv[1])
