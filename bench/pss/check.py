#!/usr/bin/env python3
"""Time cold solves through JSON consumption and check orbit physics."""
import argparse
import json
import math
from pathlib import Path
import resource
import subprocess
import time

ROOT = Path(__file__).resolve().parents[2]
PWM = "examples/pss/pwm.cir"
RING = "tests/transient/ring.cir"
BUCK = "pss examples/power/buck.cir --period 2u --warmup 60u --probe out"
JOBS = {
    "pwm": f"pss {PWM} --period 2u --probe out",
    "pwm_1000_cycles": f"--generic {PWM}",
    "buck": BUCK + " --pac Vline 5 1",
    "buck_minus": BUCK + " Vline.dc=13.15",
    "buck_plus": BUCK + " Vline.dc=13.25",
    "synchronous": "pss tests/transient/buck.cir --period 1u --probe out",
    "ring": f"pss {RING} --rise a .9 --warmup 400p --probe a",
    "tank": "pss examples/pss/tank.cir --rise tank 0 --warmup 16n --probe tank",
    "folding": "pss examples/pss/mixer.cir --period 1u --probe out --pnoise Rn 100k 2",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    reviews, errors, rows = {}, [], {}
    overall = time.monotonic()
    for name, arguments in JOBS.items():
        start = time.monotonic()
        try:
            result = subprocess.run([args.mirch.resolve(), *arguments.split()], cwd=ROOT,
                                    capture_output=True, text=True, timeout=60)
            row = json.loads(result.stdout)
            if result.returncode or row["solve"] != "ok":
                errors.append(f"{name} failed with {row.get('error', result.stderr)}")
                continue
            rows[name] = row
            summary = reviews[name] = dict(seconds=time.monotonic()-start,
                                           steps=row["stats"]["steps"])
            if "iterations" in row:
                summary.update({k: row[k] for k in ("iterations", "period_s", "scaled_residual",
                                "scaled_correction", "mean_v", "ripple_pp_v")})
                if not max(row["scaled_residual"], row["scaled_correction"]) <= 1:
                    errors.append(f"{name} failed closure or Newton correction")
        except (OSError, subprocess.SubprocessError, KeyError, ValueError) as exc:
            errors.append(f"{name} could not consume result ({exc})")

    def check(label, actual, expected, budget):
        if not abs(actual - expected) <= budget:
            errors.append(f"{label} expected {expected} +/- {budget}, observed {actual}")

    if len(rows) == len(JOBS):
        # Affine LC switch arcs from lab/periodic. The ramp edges are 1 ps.
        check("PWM mean V", rows["pwm"]["mean_v"], 4.8, 1e-6)
        check("PWM ripple V", rows["pwm"]["ripple_pp_v"], .006548431, 1e-6)
        tail = rows["pwm_1000_cycles"]["results"]
        ripple = tail["high"]["value"] - tail["low"]["value"]
        reviews["pwm_1000_cycles"]["ripple_pp_v"] = ripple
        check("PWM startup ripple V", ripple, .006548431, 1e-6)
        for name in ("buck", "buck_plus", "buck_minus", "synchronous"):
            states = rows[name]["states"]
            v = rows[name]["mean_v"]
            sync = name == "synchronous"
            current = states["i(L1)" if sync else "i(Lfilter)"]["mean"]
            load = v/5 if sync else 1.8 + v/1e7
            dcr = .05 if sync else .035
            check(f"{name} capacitor charge balance A", current, load, 20e-6)
            check(f"{name} inductor volt-second balance V", states["sw"]["mean"], v+dcr*current, 50e-6)
        plus, minus = (rows[f"buck_{s}"]["mean_v"] for s in ("plus", "minus"))
        gain = rows["buck"]["pac"]["sidebands"][1]["re"]
        reviews["buck"].update(gain_5hz=gain, finite_difference=(plus-minus)/.1)
        check("buck line gain V/V", gain, (plus-minus)/.1, 2e-5)
        # ngspice-47 20 fs crossing average (r10-r5)/5, tests/transient/ring.py.
        check("CMOS ring period s", rows["ring"]["period_s"], 1.8959871544218016e-10, 4e-15)
        check("tank period s", rows["tank"]["period_s"], math.tau*1e-9*(1+.1**2/16), 3e-14)
        check("tank swing V", rows["tank"]["ripple_pp_v"], 4/math.sqrt(3), .001)
        expected = 4*1.380649e-23*300.15*1e3*.5/1.01
        psd = rows["folding"]["pnoise"]["contribution_v2_per_hz"]
        reviews["folding"]["contribution_v2_per_hz"] = psd
        check("folded noise V^2/Hz", psd, expected, expected*1e-6)
    report = dict(requested=len(JOBS), solved=len(rows), seconds=time.monotonic()-overall,
                  peak_child_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                  verified=not errors and len(rows) == len(JOBS), errors=errors, cases=reviews)
    if args.json or errors:
        print(json.dumps(report, allow_nan=False))
    return 0 if report["verified"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
