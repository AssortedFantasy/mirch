"""Compare series RC and RL thermal-current integrals against closed forms."""
import argparse
import concurrent.futures
import functools
import itertools
import json
import math
from pathlib import Path
import subprocess


def rms(kind, r, x, lo, hi):
    if kind == "L":
        # Avoid subtracting two arctangents close to pi/2.
        s = math.tau*x/r
        area = math.atan2((hi-lo)*s, 1+lo*hi*s*s)/s
    else:
        s = math.tau*r*x

        def highpass(u):
            if u < .01:
                return u**3*(1/3-u*u*(1/5-u*u*(1/7-u*u/9)))
            return u-math.atan(u)

        area = (highpass(hi*s)-highpass(lo*s))/s
    return math.sqrt(4*1.380649e-23*300.15/r*area)


def trial(args, values):
    kind, r, x, lo, hi = values
    deck = f"""Vin in 0 0 ac 1
R1 in n {r}
{kind}1 n a {x}
Vm a 0 0
.ac freq=1
.measure source i(Vin) mag
.measure sense i(Vm) mag
.measure resistor i(R1) mag
.measure reactive i({kind}1) mag
"""
    expected = rms(*values)
    result = dict(kind=kind, resistance=r, lo=lo, hi=hi, expected=expected)
    result["capacitance_f" if kind=="C" else "inductance_h"] = x
    for label, exe in (("mirch", args.mirch), ("baseline", args.baseline)):
        if not exe:
            continue
        p = subprocess.run([exe, "noise", "--input", "Vin", "--band", str(lo), str(hi),
                            "19", "-"], input=deck, capture_output=True, text=True, timeout=20)
        data = json.loads(p.stdout)
        traces = data.get("results", {})
        missing = {k: t["input_integration"] for k, t in traces.items() if t["input_rms"] is None}
        worst = max((abs(1-(t["output_rms"] or 0)/expected) for t in traces.values()), default=None)
        result[label] = dict(status=data["status"], error=data.get("error"), count=len(traces),
                             missing_inputs=missing, max_rms_error=worst)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    cases = itertools.product("CL", (.001, .1, 1, 50, 1000, 1e4, 1e6, 1e8),
                              (1e-15, 1e-13, 1e-12, 1e-10, 1e-9, 1e-7, 1e-6, 1e-3),
                              (.01, 10, 1000), (1e4, 1e6, 1e9, 1e11))
    failures = 0
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as workers:
        for row in workers.map(functools.partial(trial, args), cases):
            print(json.dumps(row))
            item = row["mirch"]
            # The high-pass gain can be too small to resolve at individual
            # points. The current RMS should remain available even then.
            if (item["count"] != 4 or item["max_rms_error"] is None or item["max_rms_error"] > 1e-8
                    or any(v != "undefined_gain" for v in item["missing_inputs"].values())):
                failures += 1
    if failures:
        raise SystemExit(f"{failures} unresolved or inaccurate integrals")
