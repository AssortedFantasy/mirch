"""Check a local threshold-variance projection against every +/- sigma assignment."""

import argparse
from itertools import product
import json
import math
from pathlib import Path
from statistics import fmean, pstdev
import subprocess
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))
from mirch import CaseError, ask_many, study
from mirch.mismatch import project


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("deck", type=Path)
    p.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    p.add_argument("--metric", required=True)
    p.add_argument("--unit", required=True)
    p.add_argument("--sigma", type=float, required=True, help="per-device standard deviation in V")
    p.add_argument("--field", action="append", help="repeat to limit the devices (e.g. M1.delvto)")
    p.add_argument("--experiment")
    p.add_argument("--osdi", type=Path)
    p.add_argument("--edit", action="append", default=[], metavar="NAME=VALUE")
    p.add_argument("--max-cases", type=int, default=4096)
    p.add_argument("--direction-only", action="store_true",
                   help="only verify the two projected extremes on the unit sphere")
    args = p.parse_args()
    if not math.isfinite(args.sigma) or args.sigma <= 0:
        p.error("--sigma must be finite and positive")
    start = perf_counter()
    cmd = [args.mirch, "sensitivity", "--delvto", "--json", args.deck, *args.edit]
    if args.experiment:
        cmd += ["--experiment", args.experiment]
    if args.osdi:
        cmd += ["--osdi", args.osdi]
    trial = subprocess.run(cmd, stdout=subprocess.PIPE)
    if not trial.stdout:
        p.error("No sensitivity reply")
    row = json.loads(trial.stdout)
    if row["solve"] != "ok":
        raise CaseError(row)
    if args.metric not in row["results"]:
        p.error(f"Unknown measurement {args.metric}. Choose from {', '.join(row['results'])}")
    nominal = row["parameters"]
    fields = args.field or [name for name in nominal if name.endswith(".delvto")]
    if len(set(fields)) != len(fields) or not all(k.endswith(".delvto") for k in fields):
        p.error("Use distinct delvto fields")
    result = project(row, args.metric, args.unit, sigma=dict.fromkeys(fields, args.sigma))
    report = dict(metric=args.metric, unit=args.unit, nominal=result.value, sigma_V=args.sigma,
                  projected_sigma=result.sigma, effects=result.effects,
                  projection_s=perf_counter()-start)
    if not args.direction_only and 2**len(fields) > args.max_cases:
        p.error("Select fewer --field entries or increase --max-cases for exhaustive verification")

    suffix = "V" if args.deck.suffix == ".mi" else ""
    def edited(design, changes):
        for field, delta in changes.items():
            design = design.edit(field, f"{nominal[field]+delta:.17g}{suffix}")
        return design

    def measure(answer, changes):
        try:
            if isinstance(answer, CaseError):
                raise answer
            return answer.value(args.metric, args.unit)
        except (CaseError, ValueError) as error:
            report.setdefault("first_failure", dict(increments_V=changes, reason=str(error)))
            return None

    begin = perf_counter()
    with study(args.deck, mirch=args.mirch, experiment=args.experiment,
               osdi=args.osdi, generic=True) as base:
        for edit in args.edit:
            base = base.edit(*edit.split("=", 1))
        if base.ask().value(args.metric, args.unit) != result.value:
            raise ValueError("Sensitivity and verification used different nominal measurements")
        # Check the most sensitive direction on the unit sphere before
        # considering all binary combinations. A flat derivative has none.
        if result.direction is not None:
            steps = [{k: sign*v for k,v in result.direction.items()} for sign in (-1,1)]
            answers = ask_many(edited(base, step) for step in steps)
            report["direction_values"] = [measure(a, s) for a,s in zip(answers, steps, strict=True)]
        elif args.direction_only:
            raise ValueError("Zero projected slope. Check finite perturbations along other directions.")
        if not args.direction_only:
            # Uniform independent signs give exactly the requested covariance
            # without sampling error. The nonlinear population has 2^N members.
            def cases():
                for signs in product((-1, 1), repeat=len(fields)):
                    yield {k: sign*args.sigma for k,sign in zip(fields, signs)}
            errors, values, failures = [], [], 0
            designs = (edited(base, changes) for changes in cases())
            slopes = row["results"][args.metric]["derivatives"]
            for shifts, answer in zip(cases(), ask_many(designs), strict=True):
                value = measure(answer, shifts)
                if value is None:
                    failures += 1
                    continue
                linear = result.value + math.fsum(slopes[k]*v for k,v in shifts.items())
                values.append(value)
                errors.append(value-linear)
            if not failures:
                report.update(nonlinear_mean=fmean(values), nonlinear_sigma=pstdev(values),
                              rms_linear_error=math.hypot(*errors)/math.sqrt(len(errors)),
                              max_linear_error=max(map(abs, errors)))
            report.update(cases=2**len(fields), failures=failures)
    report["verification_s"] = perf_counter()-begin
    print(json.dumps(report, allow_nan=False))
    return int("first_failure" in report)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (CaseError, ValueError) as error:
        sys.exit(str(error))
