"""Check Miller compensation under a specified set of loads. See docs/comparison.md."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "python"))
from mirch import study
from mirch.comparison import Comparison, Limit

DECK = HERE / "amplifier.mi"


def edits(values, name):
    if len(set(values)) != len(values) or any(not math.isfinite(x) or x <= 0 for x in values):
        raise ValueError("Choose distinct positive capacitances in pF")
    return {str(x).removesuffix(".0"): {name + ".value": f"{x}pF"} for x in values}


def screen(candidates, conditions, extra):
    frequencies = sorted([10 ** (i/50) for i in range(451)] + [5e6] + ([11.4e6] if extra else []))
    samples = {f"ac{i}": ("response", {"ac.freq": f"{f}Hz"}) for i, f in enumerate(frequencies)}
    requests = {
        "bias": ("rest", {}),
        **samples,
        "coarse": ("step", {"tran.maxstep": "1ns", "tran.rtol": "1e-5", "tran.atol": "10nV"}),
        "refined": ("step", {}),
    }

    def gains(get):
        return [get(key, "gain", "V") for key in samples]

    def peaking(get):
        curve = gains(get)
        return 20 * math.log10(max(curve) / curve[0])

    def bandwidth(get):
        curve = gains(get)
        first = next((i for i, v in enumerate(curve) if v < curve[0]/math.sqrt(2)), len(curve))
        return frequencies[first - 1]

    checks = {
        "bias_V": Limit(("bias", "output"), "V", at_least=.799, at_most=.801),
        "peak_dB": Limit(peaking, "dB", at_most=.5),
        "bandwidth_Hz": Limit(bandwidth, "Hz", at_least=5e6),
        "settling_s": Limit(lambda get: get("refined", "ready", "s") - 11e-9, "s", at_most=200e-9),
    }
    # Reopen saved advice after a host formula, circuit or model edit.
    inputs = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
              for p in (DECK, HERE / "cards.cir", Path(__file__))}
    return Comparison(candidates, conditions, requests, checks, revision=inputs)


def summarize(report, ngspice, extra):
    identity = report["identity"]
    if identity:
        revision = report["spec"]["revision"]
        for source in identity["inputs"]:
            if revision.get(Path(source["path"]).name) != source["sha256"]:
                raise ValueError("Study used a different circuit or model revision")
    print("Miller_pF load_pF bias_V peak_dB bandwidth_MHz settling_ns verdict")
    for c, candidate in report["candidates"].items():
        for load, point in candidate["points"].items():
            checks = point["checks"]
            fields = [f"{obs['value'] * scale:.8g}" if "value" in obs else obs["status"]
                      for obs, scale in zip(checks.values(), (1, 1, 1e-6, 1e9), strict=True)]
            issues = point["issues"]
            detail = ""
            if issues:
                request, issue = next(iter(issues.items()))
                detail = f"{request} {issue}" + (f" and {len(issues)-1} more" if len(issues) > 1 else "")
            print(c, load, *fields, point["verdict"], detail)
            if ngspice:
                from reference import reference
                ref = reference(float(c), float(load), ngspice, extra)
                point["ngspice"] = ref
                tolerances = dict(bias_V=1e-7, peak_dB=1e-6, bandwidth_Hz=.001, settling_s=20e-12)
                for name, tolerance in tolerances.items():
                    value = checks[name].get("value")
                    if value is None or ref[name] is None or abs(value - ref[name]) > tolerance:
                        raise ValueError(f"{c}/{load}/{name}: Mirch {value}, ngspice {ref[name]}")
                    spec = report["spec"]["checks"][name]
                    lo, hi = spec["at_least"], spec["at_most"]
                    passed = (lo is None or ref[name] >= lo) and (hi is None or ref[name] <= hi)
                    if passed != (checks[name]["verdict"] == "pass"):
                        raise ValueError(f"{c}/{load}/{name} changed verdict in ngspice")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mirch", type=Path)
    cli.add_argument("--jobs", type=int, default=1, help="parallel workers for a live comparison")
    cli.add_argument("--miller", type=float, nargs="+", default=[.6, .9, 1.2, 1.8, 2.4])
    cli.add_argument("--loads", type=float, nargs="+", default=[2.5, 5, 10])
    cli.add_argument("--extra", action="store_true", help="also sample 11.4 MHz")
    cli.add_argument("--output", type=Path, help="write full comparison JSON")
    cli.add_argument("--ngspice", type=Path, help="also check every point in ngspice 47")
    sources = cli.add_mutually_exclusive_group()
    sources.add_argument("--plan", action="store_true", help="write a study.py plan to stdout")
    sources.add_argument("--read", action="store_true", help="read study.py show from stdin")
    sources.add_argument("--review", type=Path, help="test applicability of an existing report")
    args = cli.parse_args()
    candidates = edits(args.miller, "Cmiller")
    comparison = screen(candidates, edits(args.loads, "Cload"), args.extra)
    if args.plan:
        for row in comparison.plan():
            print(json.dumps(row))
        return
    if args.review:
        report = json.loads(args.review.read_text())
        for name in candidates:
            print(name, comparison.verdict(report, name))
        return
    if args.read:
        report = comparison.report(json.loads(line) for line in sys.stdin)
    else:
        with study(DECK, mirch=args.mirch, record=True) as base:
            report = comparison.live(base, jobs=args.jobs)
    summarize(report, args.ngspice, args.extra)
    if args.output:
        args.output.write_text(json.dumps(report, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
