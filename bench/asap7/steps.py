"""Compare source charge, crossings and sampled voltages across SDIRK controls."""
import argparse
from bisect import bisect_left
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import shlex
import statistics
import subprocess
import sys
import tempfile
from time import perf_counter_ns

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.asap7 import cards, check
from tools.pdk import KITS, example

# Keep the existing charge, crossing and extrema limits. Apply the extrema
# voltage budget separately at fixed times throughout the two transitions.
LIMITS = dict(check.LIMITS, waveform=5e-4)
CASES = {
    "starter": ("tt", "rvt", 3, False),
    "resized": ("tt", "rvt", 5, False),
    "quick": ("tt", "lvt", 3, True),
    "sram": ("ss", "sram", 3, True),
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def samples(fast):
    if fast:
        return list(range(1, 120))
    return sorted({base + t for base in (500, 2550) for t in range(0, 201, 2)})


def deck(vt, fast):
    source = example(KITS["asap7"]).replace("_rvt", "_" + vt)
    if fast:
        source = source.replace("500ps, 50ps, 50ps, 2ns, 5ns", "10ps, 10ps, 10ps, 40ps, 1ns")
        source = source.replace("5fF", "1fF").replace("5ns", "120ps").replace("2ns", "55ps")
        source = source.replace("maxstep=5ps", "maxstep=0.2ps")
    return source


def external(args, path, corner, vt, fins, fast):
    pulse, stop, load = ("10p 10p 10p 40p 1n", 120, 1) if fast else ("500p 50p 50p 2n 5n", 5000, 5)
    circuit = f"""Vdd vdd 0 0.7
Vin in 0 pulse(0 0.7 {pulse})
Mn out in 0 0 nmos_{vt} l=21n nfin=3
Mp out in vdd vdd pmos_{vt} l=21n nfin={fins}
Cload out 0 {load}f"""
    result = {}
    for solver in ("Xyce", "ngspice"):
        pair = []
        for h in (("0.05p", "0.025p") if fast else ("0.2p", "0.1p")):
            cmd = f"tran {h} {stop}p 0 {h}"
            if solver == "Xyce":
                lines = check.xyce(args, path, corner, 25, circuit,
                                   f".{cmd}\n.options timeint method=gear reltol=1e-7 abstol=1e-14",
                                   "v(out) i(vdd)")
            else:
                lines = check.ngspice(args, path, corner, 25, circuit, cmd, "v(out) i(vdd)")
            answer = check.measures(lines, stop)
            rows = [tuple(map(float, line.split())) for line in lines[1:]]
            times = [row[0] for row in rows]
            points = []
            for ps in samples(fast):
                t = ps*1e-12
                i = bisect_left(times, t)
                a, b = rows[i-1], rows[i]
                points.append(a[1]+(b[1]-a[1])*(t-a[0])/(b[0]-a[0]))
            pair.append(dict(answer, waveform=points))
        result[solver] = pair
    return result


def errors(values, reference):
    result = {k: abs(values[k]-reference[k]) for k in check.LIMITS}
    result["waveform"] = max(abs(a-b) for a, b in zip(values["waveform"], reference["waveform"], strict=True))
    return result


def score(label, actual, reference, factor=1.0):
    delta = errors(actual, reference)
    check.compare(label, delta, dict.fromkeys(delta, 0.0), LIMITS, factor)
    return delta


def controls(fast, loose, tight=False):
    pairs = [("default", []), ("cap", ["step.maxstep=2ps" if fast else "step.maxstep=100ps"])]
    if loose:
        pairs.append(("loose", [*pairs[1][1], "step.rtol=1e-3", "step.atol=1uV"]))
    pairs += [
        ("screen", [*pairs[1][1], "step.rtol=5e-4", "step.atol=500nV"]),
        ("refine", ["step.maxstep=0.5ps" if fast else "step.maxstep=10ps", "step.rtol=1e-4", "step.atol=100nV"]),
        ("fine", ["step.maxstep=0.1ps" if fast else "step.maxstep=0.5ps", "step.rtol=2e-6", "step.atol=2nV"]),
    ]
    if tight:
        for cap in ("100ps", "20ps"):
            pairs.append((f"tight-{cap}", [f"step.maxstep={cap}", "step.rtol=1e-7", "step.atol=0.1nV"]))
    return [(f"{name}/{method}", [f"--{method}", *options])
            for name, options in pairs for method in ("generic", "stage-charge")]


def trial(args, path, vt, fins, fast, options, waveform=False):
    start = perf_counter_ns()
    design = path/"inverter.mi"
    design.write_text(deck(vt, fast))
    cmd = [args.mirch, "--osdi", args.model, "--json", design, *options,
           "--ask", "peak = max(step.v(out))", "--ask", "trough = min(step.v(out))"]
    if fins != 3:
        cmd.append(f"pull_up.nfin={fins}")
    if waveform:
        for ps in samples(fast):
            cmd.extend(("--ask", f"s{ps} = at(step.v(out), {ps}ps)"))
    # Read stdout before waiting, and keep diagnostic output off the pipe.
    # wait4 reports this process's high-water mark, excluding the references.
    with tempfile.TemporaryFile(mode="w+") as log, subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=log, text=True) as proc:
        output = proc.stdout.read()
        _, status, usage = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(status)
        if proc.returncode:
            log.seek(0)
            raise ValueError(f"{options} failed {log.read(300)} {output[:300]}")
    row = json.loads(output)
    method = "sdirk2-charge" if "--stage-charge" in options else "sdirk2"
    check.require(row["status"] == "ok" and row["stats"]["method"] == method, f"{options} bad result")
    vals = {k: v["value"] for k, v in row["results"].items()}
    check.require(all(map(math.isfinite, vals.values())), f"{options} non-finite answer")
    check.require(vals["energy"] == -.7*vals["charge"], f"{options} wrong energy sign")
    answer = dict(fall=vals["output_down"], rise=vals["output_up"], charge=vals["charge"],
                  peak=vals["peak"], trough=vals["trough"])
    if waveform:
        answer["waveform"] = [vals[f"s{ps}"] for ps in samples(fast)]
    stats = {k: row["stats"][k] for k in ("steps", "rejected", "newton", "factors")}
    return answer, stats, perf_counter_ns()-start, usage.ru_maxrss


def experiment(args, path, key):
    corner, vt, fins, fast = CASES[key]
    library = path/"process.inc"
    library.write_text(cards.library(args.root, corner))
    refs = external(args, path, corner, vt, fins, fast)
    comparison = {name: score(f"{key} {name} refinement", a, b, .2) for name, (a, b) in refs.items()}
    comparison["between"] = score(f"{key} references", refs["ngspice"][1], refs["Xyce"][1])
    matrix = controls(fast, args.loose, args.tight and key == 'starter')
    observations = {}
    for repeat in range(args.repeat):
        for label, options in (matrix if repeat % 2 == 0 else reversed(matrix)):
            values, stats, elapsed, peak = trial(args, path, vt, fins, fast, options)
            row = observations.setdefault(label, dict(options=options, stats=stats, values=values, ns=[], peak_kib=[]))
            check.require(values == row["values"] and stats == row["stats"], f"{key} {label} changed on replay")
            row["ns"].append(elapsed)
            row["peak_kib"].append(peak)
    for label, options in matrix:
        values, stats, _, _ = trial(args, path, vt, fins, fast, options, True)
        row = observations[label]
        check.require(stats == row["stats"] and all(values[k] == v for k, v in row["values"].items()),
                      f"{key} {label} extra samples changed the grid or measurements")
        row["median_ns"] = statistics.median(row["ns"])
        row["values"] = values
        row["errors"] = {name: errors(values, pair[1]) for name, pair in refs.items()}
    report = dict(case=key, library=digest(library), deck=digest(path/"inverter.mi"), references=refs,
                  comparison=comparison, trials=observations)
    if args.report:
        print(json.dumps(report), flush=True)
    for label, trial_data in observations.items():
        for name, pair in refs.items():
            score(f"{key} {label} vs {name}", trial_data["values"], pair[1])
    for method in ("generic", "stage-charge"):
        a, b = (observations[f"{k}/{method}"]["values"] for k in ("refine", "fine"))
        score(f"{key} {method} refinement", a, b, .2)
        if args.tight and key == "starter":
            a, b = (observations[f"tight-{h}/{method}"]["values"] for h in ("100ps", "20ps"))
            score(f"{key} {method} tight refinement", a, b, .2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "mirch", "model", "ngspice", "xyce"):
        parser.add_argument(name, type=lambda p: Path(p).resolve())
    parser.add_argument("--case", choices=CASES, action="append")
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--report", action="store_true")
    parser.add_argument("--tight", action="store_true",
                        help="also compare the 5 fF starter at rtol=1e-7 and atol=0.1 nV")
    parser.add_argument("--loose", action="store_true", help="also test the 1e-3 setting that missed the SRAM waveform limit")
    args = parser.parse_args()
    if args.tight and args.case and "starter" not in args.case:
        parser.error("--tight requires the starter case")
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    cards.files(args.root)
    check.require(digest(args.model) == check.MODULE, "expected pinned CMG 107 module from build107.py")
    if args.report:
        print(json.dumps({"sha256": {k: digest(getattr(args, k))
                                    for k in ("mirch", "model", "ngspice", "xyce")}}), flush=True)
    with tempfile.TemporaryDirectory() as work:
        path = Path(work)
        (path/"model.osdi").symlink_to(args.model)
        for key in args.case or CASES:
            experiment(args, path, key)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        raise SystemExit(f"{exc}\nReplay with python3 {shlex.join(sys.argv)}") from None
