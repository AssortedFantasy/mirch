"""Validate converter metrics and time fresh native processes. No Python packages."""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import statistics
import subprocess
import tempfile
import time


FROZEN_NS = 817.2758357706726  # First falling edge from --steps 1024, plus 1 ns.
OFFSETS = (801, FROZEN_NS)
LONG = ["--cycles", 100000, "--connect", 40000, "--release", 60000]
BILLION = ["--cycles", 10**9, "--connect", 4*10**8, "--release", 6*10**8]
ALTERNATE = ["--dither", .01, "--connect", 2001, "--release", 3001]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def validate(x):
    def finite(item):
        if isinstance(item, dict):
            return all(finite(v) for v in item.values())
        if isinstance(item, list):
            return all(finite(v) for v in item)
        return not isinstance(item, float) or math.isfinite(item)
    require(finite(x) and len(x["spans"]) == 3, "invalid output")
    e = x["rail_uJ"] + x["gate_uJ"]
    losses = x["load_uJ"] + x["winding_uJ"] + x["switch_uJ"] + x["gate_uJ"]
    residual = e - losses - x["storage_change_uJ"]
    require(abs(x["gate_uJ"] - .00288*x["cycles"]) < 1e-12*e,
            "gate supply energy differs from four linear gate edges")
    require(abs(residual-x["imbalance_uJ"]) < 1e-12*e and abs(residual) < 2e-6*e,
            f"energy closure {residual/e:.6g} relative")
    return x


def run(exe, method, *flags):
    args = [exe, "--method", method, *map(str, flags)]
    result = subprocess.run(args, text=True, capture_output=True, timeout=60)
    require(result.returncode == 0, f"{args}: {result.stderr}")
    return validate(json.loads(result.stdout))


def errors(x, y):
    require(x["cycles"] == y["cycles"] and x["offset_ns"] == y["offset_ns"],
            "different input schedules")
    dv = abs(x["final_V"] - y["final_V"])
    ripple = 0.
    recovery = 0
    for a, b in zip([x, *x["spans"]], [y, *y["spans"]], strict=True):
        dv = max(dv, abs(a["min_V"]-b["min_V"]), abs(a["max_V"]-b["max_V"]))
        ripple = max(ripple, abs(a["ripple_V"]-b["ripple_V"]))
        u, v = a.get("recovery_cycle"), b.get("recovery_cycle")
        if u != v:
            require(None not in (u, v), f"recovery mismatch {u} vs {v}")
            recovery = max(recovery, abs(u-v))
    loss = abs(x["switch_uJ"]/y["switch_uJ"] - 1)
    return dict(delta_V=dv, delta_ripple_V=ripple, delta_cycles=recovery, rel_switch=loss,
                score=max(dv/.001, ripple/50e-6, recovery, loss/.01))


def trace_error(a, b, n):
    result = dict(peak_V=0., ripple_V=0., mean_V=0.)
    with a.open() as file1, b.open() as file2:
        rows = zip(csv.DictReader(file1), csv.DictReader(file2), strict=True)
        for k, (x, y) in enumerate(rows):
            require(x["cycle"] == y["cycle"] == str(k), f"missing trace cycle {k}")
            low, high, mean = (float(x[p])-float(y[p]) for p in ["min_V", "max_V", "mean_V"])
            result["peak_V"] = max(result["peak_V"], abs(low), abs(high))
            result["mean_V"] = max(result["mean_V"], abs(mean))
            result["ripple_V"] = max(result["ripple_V"], abs(high-low))
    require(k+1 == n, f"truncated trace at cycle {k}")
    require(result["peak_V"] < 1e-3 and result["ripple_V"] < 50e-6 and result["mean_V"] < .0001,
            f"per-cycle errors {result}")
    return result


def dense_error(exe, flags, direct, ref):
    # Expensive by design. Request every cycle, including those inside
    # jumps, then verify the result differs only in probe work.
    probes = [word for k in range(5000) for word in ("--sample", k)]
    data = run(exe, "jump", *flags, *probes)
    require(errors(data, ref)["score"] == 0, "probes changed the jump summary")
    samples = data["samples"]
    result = dict(state_A=0., state_V=0., gap_A=0., gap_V=0., duty=0.)
    with direct.open() as file:
        for k, (x, y) in enumerate(zip(samples, csv.DictReader(file), strict=True)):
            require(x["cycle"] == int(y["cycle"]) == k, f"missing reconstructed cycle {k}")
            result["duty"] = max(result["duty"], abs(x["duty"]-float(y["duty"])))
            for unit in ("A", "V"):
                for prefix in ("start_", "end_"):
                    delta = abs(x[prefix+unit]-float(y[prefix+unit]))
                    result["state_"+unit] = max(result["state_"+unit], delta)
                if k:
                    gap = abs(samples[k-1]["end_"+unit]-x["start_"+unit])
                    result["gap_"+unit] = max(result["gap_"+unit], gap)
    require(len(samples) == 5000 and max(result.values()) < 3e-5,
            f"dense reconstruction error {result}")
    return result


def recovery_windows(exe, method, *options):
    # Independently scan all full cycles between the two load edits.
    loaded = range(2001, 2300)
    probes = [word for k in loaded for word in ("--sample", k)]
    rows = []
    for offset, expected in ((797, 2178), (798, 2075)):
        result = run(exe, method, "--cycles", 2302, "--connect", 2000, "--release", 2300,
                     "--gain", .0001753, "--offset-ns", offset, *options, *probes)
        label = f"{method} {offset} ns"
        samples = result["samples"]
        require([s["cycle"] for s in samples] == list(loaded), f"{label}: incomplete loaded span")
        means = {s["cycle"]: s["mean_V"] for s in samples}
        outside = {k for k, v in means.items() if not 4.752 <= v <= 4.848}
        first = next((k for k in loaded[:-19] if outside.isdisjoint(range(k, k+20))), None)
        last = max(outside, default=None)
        reported = result["spans"][1]["recovery_cycle"]
        require(reported == first == expected,
                f"{label}: reported {reported}, scanned {first}, expected {expected}, "
                f"mean at 2094 was {means[2094]} V")
        require(outside.isdisjoint(range(2075, 2094)) and (means[2094] < 4.752) == (offset == 797),
                f"{label}: expected 19 good cycles then a marginal mean, got {means[2094]} V")
        require(means[2095] < 4.749 and last == 2177,
                f"{label}: mean at 2095 was {means[2095]} V, last outside at {last}")
        rows.append(dict(method=method, steps=result["steps"], offset_ns=offset,
                         recovery_cycle=first, last_outside=last,
                         mean_2094_V=means[2094], mean_2095_V=means[2095]))
    return rows


def controls(exe):
    tests = []
    for flags in [[], ["--offset-ns", FROZEN_NS], ["--offset-ns", 0], ["--offset-ns", 1999.9],
                  ["--gain", .0001], ["--gain", .002], ["--gain", 0], ALTERNATE, LONG]:
        direct = run(exe, "direct", *flags)
        jump = run(exe, "jump", *flags)
        err = errors(jump, direct)
        require(err["score"] < .05 and abs(jump["final_A"]-direct["final_A"]) < 3e-5,
                f"jump vs direct {flags}: {err}")
        if not flags:
            require(jump["jumps"] == 3 and jump["rejected"] > 0, "jump guards untested")
            require([s["recovery_cycle"] for s in jump["spans"]] == [301, 2074, 3118],
                    "unexpected default recovery")
        if flags == ALTERNATE:
            require(jump["jumps"] == 3 and abs(jump["spans"][-1]["last_delta_A"]) > .011,
                    "lost alternating branch")
        if flags == ["--gain", .002]:
            require(jump["rejected"] and not jump["jumps"] and jump["visits"] > 5000,
                    "unresolved spectral guard")
        if flags == ["--gain", 0]:
            require(all(s["recovery_cycle"] is None for s in jump["spans"]),
                    "false recovery with disabled feedback")
        tests.append(dict(flags=flags, direct=direct, jump=jump, comparison=err))
    indices = (0, 381, 701, 702, 1227, 1999, 2000, 2001, 2002, 2500, 2501, 2596,
               2999, 3000, 3001, 3002, 3781, 3999, 4000, 4999)
    probes = [value for k in indices for value in ("--sample", k)]
    for flags in ([], ALTERNATE):
        direct = run(exe, "direct", *flags, *probes)
        jump = run(exe, "jump", *flags, *probes)
        require(len(jump["samples"]) == len(indices), "incomplete sparse output")
        for k, a, b in zip(indices, direct["samples"], jump["samples"], strict=True):
            require(k == a["cycle"] == b["cycle"] and
                    all(abs(a[key]-b[key]) < 3e-5 for key in a), f"bad sparse sample {k}")
    long = tests[-1]["direct"]
    huge = run(exe, "jump", *BILLION)
    require(huge["visits"] < 2000 and huge["jumps"] == 3, "work grew with dwell")
    for key in ("final_A", "final_V", "final_duty", "min_V", "max_V", "ripple_V"):
        require(abs(long[key]-huge[key]) < 1e-8, f"stretched settled tail changed {key}")
    shifts = (0, 4*10**8-40000, 6*10**8-60000)
    for first, second, shift in zip(long["spans"], huge["spans"], shifts, strict=True):
        require(first["recovery_cycle"] + shift == second["recovery_cycle"],
                "shifted recovery mismatch")
    for flags, cause in [(["--initial", ".1", "12", ".1"], "outside model range"),
                         (["--offset-ns", "2000"], "load schedule"),
                         (["--gain", "nan"], "invalid number"),
                         (["--sample", "10", "--sample", "10"], "unique increasing"),
                         (["--trace", "unused"], "full traces require")]:
        p = subprocess.run([exe, *flags], text=True, capture_output=True, timeout=5)
        require(p.returncode != 0 and not p.stdout and cause in p.stderr, f"silent failure {flags}")
    short = ["--cycles", 160, "--connect", 55, "--release", 98]
    a = run(exe, "reference", "--steps", 128, *short)
    b = run(exe, "jump", *short)
    require(errors(a, b)["score"] <= 1, "short reference mismatch")
    return dict(controls=tests, billion=huge,
                windows=recovery_windows(exe, "direct") + recovery_windows(exe, "jump"))


def refined(exe):
    runs = []
    with tempfile.TemporaryDirectory() as tmp:
        p, q = Path(tmp)/"direct", Path(tmp)/"ref"
        for offset in OFFSETS:
            flags = ["--offset-ns", offset]
            a = run(exe, "reference", *flags, "--steps", 512)
            b = run(exe, "reference", *flags, "--steps", 1024, "--trace", q)
            d = run(exe, "direct", *flags, "--trace", p)
            j = run(exe, "jump", *flags)
            require(abs(b["fall_ns"][0]+1-FROZEN_NS) < .001, "frozen schedule drift")
            change = errors(a, b)
            require(change["score"] <= .1, f"unresolved reference {change}")
            for candidate in (d, j):
                diff = errors(candidate, b)
                require(diff["score"] <= 1, f"{offset} ns {candidate['method']}: {diff}")
            runs.append(dict(offset_ns=offset, ref512=a, ref1024=b, refinement=change,
                             direct=errors(d, b), jump=errors(j, b),
                             trace=trace_error(p, q, 5000), dense=dense_error(exe, flags, p, j)))
    alternate = run(exe, "reference", *ALTERNATE, "--steps", 256)
    discrepancy = errors(run(exe, "jump", *ALTERNATE), alternate)
    require(discrepancy["score"] <= 1, f"alternating feedback mismatch {discrepancy}")
    return dict(runs=runs, alternating=discrepancy,
                windows=recovery_windows(exe, "reference", "--steps", 1024))


def benchmark(exe, ref, repeats):
    # The timed POSIX shell generates all arguments for a fresh native script.
    # Capture RSS with GNU time. Consumption of each JSON result is timed too.
    cases = [
        ("cold", "801", ref["runs"][0]["ref1024"]),
        ("frozen", str(FROZEN_NS), ref["runs"][1]["ref1024"]),
        ("stretch", "100000", run(exe, "direct", *LONG)),
    ]
    script = """
        case "$2" in
            100000) set -- "$1" --method "$3" --steps "$4" --cycles "$2" \\
                       --connect "$((2*$2/5))" --release "$((3*$2/5))" ;;
            *) set -- "$1" --method "$3" --steps "$4" --offset-ns "$2" ;;
        esac
        exec "$@"
    """
    rows = []
    for rep in range(repeats):
        for label, key, refdata in cases:
            trials = [("jump", 64), ("direct", 64)]
            if label != "stretch":
                trials += [("reference", n) for n in (1, 2, 3, 4, 5, 6, 7, 8, 16, 32)]
            for method, n in (trials[rep % len(trials):] + trials[:rep % len(trials)]):
                args = ["/usr/bin/time", "-f", "%M", "/bin/sh", "-c", script, "case",
                        exe, key, method, str(n)]
                t = time.perf_counter_ns()
                p = subprocess.run(args, text=True, capture_output=True, timeout=30)
                require(p.returncode == 0, f"{args}: {p.stderr}")
                value = json.loads(p.stdout)
                elapsed = time.perf_counter_ns() - t
                err = errors(validate(value), refdata)
                rows.append(dict(case=label, method=method, steps=n, repetition=rep,
                                 elapsed_ns=elapsed, maxrss_KiB=int(p.stderr),
                                 answer=value, error=err))
    summary = {}
    for row in rows:
        key = f"{row['case']}/{row['method']}/{row['steps']}"
        item = summary.setdefault(key, dict(times_ms=[], worst_score=0., peak_KiB=0))
        item["times_ms"].append(row["elapsed_ns"]/1e6)
        item["median_ms"] = statistics.median(item["times_ms"])
        item["worst_score"] = max(item["worst_score"], row["error"]["score"])
        item["peak_KiB"] = max(item["peak_KiB"], row["maxrss_KiB"])
    source = Path(__file__).parent
    hashes = {f.name: hashlib.sha256(f.read_bytes()).hexdigest()
              for f in source.iterdir() if f.suffix in (".hpp", ".cpp", ".py")}
    return dict(source_hashes=hashes, summary=summary, rows=rows, command_template=script, repeats=repeats,
                kernel=platform.release(), arch=platform.machine(), python=platform.python_version(),
                executable_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
                affinity=sorted(os.sched_getaffinity(0)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("converter", type=Path)
    parser.add_argument("--full", action="store_true", help="refine both schedules")
    parser.add_argument("--bench", type=int, default=0, metavar="N", help="run N repetitions")
    parser.add_argument("--report", type=Path, help="write all results as JSON")
    args = parser.parse_args()
    if args.bench and (args.bench < 1 or not args.report):
        parser.error("--bench requires positive count and --report")
    exe = args.converter.resolve()
    data = controls(exe)
    if args.full or args.bench:
        data["reference"] = refined(exe)
    if args.bench:
        data["timing"] = benchmark(exe, data["reference"], args.bench)
    if args.report:
        args.report.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
