"""Bound an unobserved DC voltage from changes in supply current under known loads."""
import argparse
from fractions import Fraction as F
import json
from math import sqrt


def recover(voltage, readings, error):
    """Take exact rationals. Readings are (R to ground, increase in delivered A).

    A port drive of V gives the hidden node V*h. With the source clamped
    to zero, the node sees impedance Z. Reciprocity implies
        dI(R) = q/(R+Z), q = V*h^2.
    Hence each measurement gives two lines bounding q as a function of Z.
    Include passivity: Z >= 0 and 0 <= h <= 1.
    """
    if voltage <= 0 or error < 0 or not readings:
        raise ValueError("require positive voltage, nonnegative error and at least one observation")
    lower, upper = [(F(0), F(0))], [(voltage, F(0))]
    for resistance, change in readings:
        if resistance <= 0:
            raise ValueError("shunt resistances must be positive")
        if change + error < 0:
            return None
        low, high = max(F(0), change-error), change+error
        lower.append((resistance*low, low))
        upper.append((resistance*high, high))

    # For feasible Z, each lower line lies below every upper line. All
    # slopes are nonnegative, so q extrema occur at the two ends of Z.
    lo, hi = F(0), None
    for a, b in lower:
        for c, d in upper:
            if b == d:
                if a > c:
                    return None
                continue
            cut = (c-a)/(b-d)
            if b < d:
                lo = max(lo, cut)
            elif hi is None or cut < hi:
                hi = cut
    if hi is not None and hi < lo:
        return None
    small = max(a+b*lo for a, b in lower)
    if hi is None:
        large = min(c for c,d in upper if d == 0)
    else:
        large = min(c+d*hi for c,d in upper)
    return voltage*small, voltage*large, lo, hi


def report(voltage, readings, error, threshold):
    if threshold < 0:
        raise ValueError("require a nonnegative threshold")
    box = recover(voltage, readings, error)
    if box is None:
        return {"status": "inconsistent"}
    low, high, zmin, zmax = box
    status = ("above" if low > threshold**2 else
              "below" if high < threshold**2 else "unresolved")
    return {"status": status,
            "voltage_V": [sqrt(low), sqrt(high)],
            "squared_voltage_exact_V2": [str(low), str(high)],
            "impedance_ohm": [float(zmin), None if zmax is None else float(zmax)]}


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--drive", type=F, default=F(1), help="common port bias in volts")
    args.add_argument("--threshold", type=F, required=True, help="decision level in volts")
    args.add_argument("--error", type=F, default=F(0), help="absolute error per current change in A")
    args.add_argument("--read", type=F, nargs=2, action="append", required=True,
                      metavar=("OHM", "DELTA_A"))
    options = args.parse_args()
    try:
        out = report(options.drive, options.read, options.error, options.threshold)
    except (ValueError, OverflowError) as exc:
        args.error(str(exc))
    print(json.dumps(out, allow_nan=False))
    raise SystemExit(0 if out["status"] in ("above", "below") else 1)
