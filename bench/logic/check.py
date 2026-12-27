"""Compare CMOS arithmetic measurements with an independent two-resolution transient."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import shlex
import statistics
import subprocess
import sys
import tempfile
import time

from adder import case_id, verify
from oracle import compile_reference, errors, reference

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.refpaths import reference_bins

HERE = Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def settings(value):
    fields = value.split(",")
    if len(fields) not in (3, 4) or fields[0] not in ("logic", "generic", "ngspice", "xyce"):
        raise ValueError(f"expected engine,maxstep_ps,rtol[,atol], got {value}")
    if fields[0] in ("ngspice", "xyce") and len(fields) > 3:
        raise ValueError("references use their own absolute tolerance defaults")
    if any(not math.isfinite(float(k)) or float(k) <= 0 for k in fields[1:]):
        raise ValueError(f"invalid controls {value}")
    return fields if len(fields) == 4 else [*fields, "1e-8"]


def run(label, controls, binary, gold, env, audit):
    engine, step, rel, absolute = settings(controls)
    request = dict(ranks=gold["ranks"] if label.startswith("mul") else None)
    if audit:
        request["cap"] = 1 + max(max(pair) for pair in gold["counts"].values())
    command = [sys.executable, "-S", str(HERE / "worker.py"), engine, binary, label,
               step, rel, absolute, "audit" if audit else "timed", json.dumps(request)]
    begin = time.perf_counter_ns()
    proc = subprocess.run(command, text=True, capture_output=True, env=env)
    if proc.returncode:
        raise ValueError(proc.stderr[-450:])
    data = json.loads(proc.stdout)
    data["wall_ns"] = time.perf_counter_ns() - begin
    case = case_id(label)
    if audit:
        for key, expected in gold["counts"].items():
            actual = data["counts"][key]
            if expected != actual:
                data["failure"] = f"{key} rising/falling crossings {actual}, expected {expected}"
                break
    data["errors"] = errors(case, data["values"], gold["values"])
    data["worst"] = max(data["errors"], key=data["errors"].get)
    data["score"] = data["errors"][data["worst"]]
    return data


def certify(label, controls, rows, audit):
    worst = max(row["score"] for row in [*rows, audit])
    if worst > 1:
        limit = max([*rows, audit], key=lambda r: r["score"])
        raise ValueError(f"{limit['worst']} used {worst:.6g} budgets")
    for row in rows:
        if row["values"] != audit["values"]:
            mismatch = next(k for k, value in row["values"].items() if value != audit["values"][k])
            raise ValueError(f"{mismatch} changed with audit enabled")
    times = sorted(row["wall_ns"] / 1e6 for row in rows)
    bodies = sorted(row["body_ns"] / 1e6 for row in rows)
    method = rows[0]["stats"].get("method", controls.split(",")[0])
    if controls.startswith("logic,") and method != "logic-radau":
        raise ValueError(f"solver fell back to {method}")
    if any(row["stats"].get("method", method) != method for row in [*rows, audit]):
        raise ValueError("different solver methods between trials")
    return dict(case=label, controls=controls, method=method, score=worst,
                median_ms=statistics.median(times), times_ms=times,
                body_ms=statistics.median(bodies),
                peak_worker_kib=max(r["worker_kib"] for r in rows),
                peak_child_kib=max(r["child_kib"] for r in rows))


def save(path, info):
    if path:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(info, allow_nan=False, separators=(",", ":")) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    p.add_argument("--logic-binary", type=Path, help="optional separate Mirch build for --logic")
    p.add_argument("--refs", type=Path, help="override the reference bin directory (see docs/references.md)")
    p.add_argument("--cases", nargs="+", default=["2-carry", "4-skew-coupled", "4-dense"],
                   help="[mul]BITS-PATTERN[-coupled][-xREPEATS]")
    p.add_argument("--settings", nargs="+", default=["logic,1000,.01,.0001"],
                   help="engine,maxstep_ps,rtol[,atol] for logic, generic, ngspice or xyce")
    p.add_argument("--repeat", type=int, default=1)
    p.add_argument("--revision", help="build revision for the Mirch executable")
    p.add_argument("--report", type=Path, help="save references, controls and raw measurements")
    p.add_argument("--waves", type=Path, help="directory for reference CSV output at 1 ps spacing")
    p.add_argument("--show", action="store_true")
    args = p.parse_args()
    if (args.repeat < 1 or len(set(args.cases)) != len(args.cases)
            or len(set(args.settings)) != len(args.settings)):
        p.error("positive repeats and unique settings/cases required")
    engines = sorted({settings(setting)[0] for setting in args.settings})
    paths = dict(logic=args.logic_binary or args.mirch, generic=args.mirch,
                 **reference_bins(p, engines, args.refs))
    binaries = {e:paths[e].resolve() for e in engines}
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", LC_ALL="C")
    verify()
    if args.waves:
        args.waves.mkdir(parents=True, exist_ok=True)
    info = dict(argv=sys.argv, binary_hashes={e:digest(path) for e,path in binaries.items()},
                revision=args.revision, platform=platform.platform(), python=sys.version,
                environment={k:env[k] for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "LC_ALL")},
                timeout_s=180, order_seed=1024, oracle_hash=digest(HERE/"reference.cpp"),
                script_hashes={p.name:digest(p) for p in HERE.glob("*.py")},
                cases={}, runs=[], audits=[],
                passed=[], failed=[])
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp)/"reference"
        compile_reference(binary)
        for label in args.cases:
            case = case_id(label)
            trace = args.waves/(label+".csv") if args.waves else None
            gold = reference(binary, case, trace)
            queries = list(case.queries(gold["ranks"] if case.multiply else None))
            answers = [a*b if case.multiply else a+b for a,b in case.windows[1:]]
            info["cases"][label] = dict(operands=case.windows, expected=answers,
                                        queries=queries, gold=gold)
    last_save = time.monotonic()
    rng = random.Random(1024)
    grid = [(label, controls) for label in args.cases for controls in args.settings]
    for trial in range(args.repeat+1):
        audit = trial == args.repeat
        jobs = grid.copy()
        rng.shuffle(jobs)
        for label, controls in jobs:
            row = dict(case=label, controls=controls, trial=trial)
            exe = binaries[settings(controls)[0]]
            start = time.perf_counter_ns()
            try:
                row.update(run(label, controls, exe, info["cases"][label]["gold"], env, audit))
            except (KeyError, ValueError, OSError) as e:
                row["failure"] = str(e)
                row["wall_ns"] = time.perf_counter_ns() - start
            info["audits" if audit else "runs"].append(row)
            if time.monotonic() - last_save > 5:
                save(args.report, info)
                last_save = time.monotonic()
        save(args.report, info)

    changed = [e for e, path in binaries.items() if digest(path) != info["binary_hashes"][e]]
    if changed:
        raise ValueError(f"binary changed during comparison {changed}")
    for label, controls in grid:
        def match(r):
            return r["case"] == label and r["controls"] == controls
        rows = list(filter(match, info["runs"]))
        audit = next(filter(match, info["audits"]))
        try:
            for row in [*rows,audit]:
                if "failure" in row:
                    raise ValueError(row["failure"])
            result = certify(label, controls, rows, audit)
            info["passed"].append(result)
            if args.show:
                print(f"{label:16} {controls:27} {result['method']:14} "
                      f"{result['median_ms']:8.3f} ms, {result['score']:.4g} budgets")
        except ValueError as e:
            info["failed"].append(dict(case=label, controls=controls, error=str(e)))
            print(f"{label} {controls}: {e}", file=sys.stderr)
    save(args.report, info)
    if info["failed"]:
        raise ValueError(f"{len(info['failed'])} of {len(grid)} settings failed")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        sys.exit(f"Logic comparison: {e}\nReplay with {shlex.join([sys.executable, *sys.argv])}")
