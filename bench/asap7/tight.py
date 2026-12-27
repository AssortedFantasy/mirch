"""Check the stock 5 fF TT starter at the first 107 cancellation failure."""

import argparse
import json
import math
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver")
    parser.add_argument("module")
    parser.add_argument("starter", help="unedited TT inverter.mi")
    args = parser.parse_args()
    baseline = {}
    # Regression targets in seconds and coulombs from a 20 ps cap.
    # These compare refinements of this solver, independently of the
    # ngspice and Xyce comparisons on other loads in check.py.
    targets = {"fall_delay": (2.937636768e-11, 1e-15),
               "rise_delay": (3.385402709e-11, 1e-15),
               "charge": (-3.610686617e-15, 1e-19)}
    for cap in ("100ps", "20ps"):
        cmd = [args.solver, "--osdi", args.module, "run", args.starter, "--json",
               f"step.maxstep={cap}", "step.rtol=1e-7", "step.atol=0.1nV"]
        result = subprocess.run(cmd, text=True, capture_output=True, timeout=60)
        if result.returncode:
            raise SystemExit(f"{cap} failed. {result.stderr or result.stdout}")
        report = json.loads(result.stdout)
        if report["status"] != "ok":
            raise SystemExit(f"{cap} incomplete. {report}")
        for name, (target, limit) in targets.items():
            value = report["results"][name]["value"]
            if not math.isclose(value, target, rel_tol=0, abs_tol=limit):
                raise SystemExit(f"{cap} {name} got {value}, expected {target} ± {limit}")
            first = baseline.setdefault(name, value)
            if abs(first - value) > limit/10:
                raise SystemExit(f"{cap} {name} changed from {first} to {value}")


if __name__ == "__main__":
    main()
