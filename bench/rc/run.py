"""Time the RC script in a fresh interpreter, then score each physical measurement."""

import argparse
from collections import defaultdict
import hashlib
import itertools
import json
import math
from pathlib import Path
import platform
import random
import re
import resource
import shlex
import statistics
import subprocess
import sys
import tempfile
from time import perf_counter_ns

from worker import BASE, CASES, ENV

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.refpaths import reference_bins

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PATHS = ("cold", "parameter", "parameter-fresh", "topology", "topology-fresh", "split")
SEED = 397


def expected(case):
    r, n, caps = case
    tau = r * (sum(caps) * 1e-12)
    tail = math.exp(-1e-6 / tau)
    for j in range(1, n + 1):
        yield f"t{j}", tau * math.log(2), 1e-9, "s"
        yield f"vout{j}", 1 - tail, 1e-3, "V"
    # Compare signed source current. A negative value denotes power delivery.
    yield "isrc", -n * tail / r, n * 1e-6, "A"


def score(path, rows):
    cases = CASES[path.removesuffix("-fresh")]
    if len(rows) != len(cases):
        raise ValueError("case count mismatch")
    errors = []
    for index, (case, row) in enumerate(zip(cases, rows)):
        for key, ideal, budget, unit in expected(case):
            if key not in row or not math.isfinite(row[key]):
                raise ValueError(f"case {index} missing or nonfinite {key}")
            errors.append(dict(case=index, key=key, exact=ideal, unit=unit, budget=budget,
                               error=row[key] - ideal))
    if path == "split":
        for key, _, budget, unit in expected(BASE):
            difference = rows[1][key] - rows[0][key]
            if abs(difference) > budget:
                raise ValueError(f"split changed {key} by {difference} {unit}, limit {budget}")
            if abs(rows[2][key] - rows[0][key]) <= budget:
                raise ValueError(f"negative control failed to change {key}")
    return errors


def worst(errors):
    return max(errors, key=lambda item: abs(item["error"]) / item["budget"])


def self_test():
    row = {k: x for k, x, _, _ in expected(BASE)}
    for broken in [dict(row, t1=math.nan), {k: v for k, v in row.items() if k != "t1"}]:
        try:
            score("cold", [broken])
        except ValueError as exc:
            if "t1" in str(exc):
                continue
        raise ValueError("failed to detect absent or nonfinite crossing")
    for mutation, key in [(dict(row, vout1=row["vout1"] + .002), "vout1"),
                          (dict(row, isrc=-row["isrc"]), "isrc")]:
        bad = worst(score("cold", [mutation]))
        if bad["key"] != key or abs(bad["error"]) <= bad["budget"]:
            raise ValueError(f"failed to reject bad {key}")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def metadata(engines, args):
    revision = None
    if (ROOT / ".git").exists():
        revision = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT,
                                  capture_output=True, text=True).stdout.strip()
    return dict(revision=revision, argv=sys.argv, notes=args.notes, seed=SEED, env=ENV,
                platform=platform.platform(), python=platform.python_version(),
                cpu_limit=resource.getrlimit(resource.RLIMIT_CPU),
                address_limit=resource.getrlimit(resource.RLIMIT_AS),
                worker_sha256=sha((HERE / "worker.py").read_bytes()),
                checker_sha256=sha(Path(__file__).read_bytes()),
                binaries={n: dict(path=str(f), sha256=sha(f.read_bytes())) for n, f in engines.items()},
                cases=CASES, deadline_s=15)


def run_one(engine, exe, path, step, rtol, repeat):
    row = dict(engine=engine, path=path, step=step, rtol=rtol, repeat=repeat)
    cmd = [sys.executable, "-S", str(HERE / "worker.py"), engine, str(exe), path, step, rtol]
    with tempfile.TemporaryDirectory() as tmp:
        env = dict(ENV, HOME=tmp)
        start = perf_counter_ns()
        worker = subprocess.run(cmd, env=env, cwd=tmp, capture_output=True, text=True)
        row["wall_ns"] = perf_counter_ns() - start
        if worker.returncode:
            return dict(row, status="failed", reason=worker.stderr[-900:])
        try:
            row.update(json.loads(worker.stdout))
            row["inputs"] = [(name, sha(text.encode())) for name, text in row["inputs"]]
            row["errors"] = score(path, row["rows"])
            bad = worst(row["errors"])
            row["score"] = abs(bad["error"]) / bad["budget"]
            row["status"] = "ok" if row["score"] <= 1 else "over_budget"
            if row["status"] != "ok":
                row["reason"] = (f"case {bad['case']} {bad['key']} error {bad['error']:.7g} "
                                 f"{bad['unit']} exceeds {bad['budget']}")
        except (TypeError, KeyError, ValueError) as exc:
            row.update(status="invalid", reason=str(exc))
    return row


def summarize(groups):
    print("engine path maxstep rtol fail/total worst_score median_ms [min,max] cases/s script_body_ms child_KiB")
    for settings, rows in sorted(groups.items()):
        times = [r["wall_ns"] / 1e6 for r in rows]
        failed = sum(r["status"] != "ok" for r in rows)
        score_max = max(r.get("score", math.inf) for r in rows)
        print(*settings, f"{failed}/{len(rows)}", f"{score_max:.5g}", end=" ")
        if failed:
            print("-")
            continue
        body = statistics.median(r["consumed_ns"][-1] for r in rows) / 1e6
        median = statistics.median(times)
        throughput = len(rows[0]["rows"]) * 1e3 / median
        print(f"{median:.3f} [{min(times):.3f},{max(times):.3f}] {throughput:.2f} {body:.3f}",
              max(r["rss_kib"] for r in rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    parser.add_argument("--refs", type=Path, help="override the reference bin directory (see docs/references.md)")
    parser.add_argument("--engines", nargs="+", choices=["mirch", "generic", "ngspice", "xyce", "ng-control"],
                        default=["mirch", "generic"])
    parser.add_argument("--paths", nargs="+", default=PATHS, choices=PATHS + ("wide",))
    parser.add_argument("--steps", nargs="+", default=["10n"])
    parser.add_argument("--rtols", nargs="+", default=["1e-5"])
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument("--notes", default="", help="build flags, revisions and other run conditions")
    parser.add_argument("--output", type=Path, default=ROOT / "out/rc.jsonl")
    parser.add_argument("--waveforms", action="store_true", help="validate raw traces after timing")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    self_test()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    for value in [*args.steps, *args.rtols]:
        if not re.fullmatch(r"[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+|[fpnum])?", value):
            parser.error(f"invalid value {value!r}")
    binaries = dict(mirch=args.mirch, generic=args.mirch,
                    **reference_bins(parser, args.engines, args.refs))
    engines = {e: binaries[e].absolute() for e in args.engines}
    for exe in engines.values():
        if not exe.is_file():
            parser.error(f"missing executable {exe}")
    groups = defaultdict(list)
    failed = False
    rng = random.Random(SEED)
    tasks = list(itertools.product(engines, args.paths, args.steps, args.rtols))
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with args.output.open("w", encoding="utf-8") as log:
        print(json.dumps(metadata(engines, args)), file=log)
        for repeat in range(args.repeat):
            rng.shuffle(tasks)
            for engine, path, step, rtol in tasks:
                key = engine, path, step, rtol
                row = run_one(engine, engines[engine], path, step, rtol, repeat)
                if row["status"] != "ok":
                    if all(old["status"] == "ok" for old in groups[key]):
                        print("FAIL", *key, row["reason"], file=sys.stderr)
                    failed = True
                groups[key].append(row)
                print(json.dumps(row, allow_nan=False), file=log, flush=True)
    if args.show:
        summarize(groups)
    if args.waveforms:
        from waveform import check
        try:
            check(engines, expected)
        except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
            print(f"FAIL waveform {exc}", file=sys.stderr)
            failed = True
    if failed:
        print(f"Replay with {sys.executable} {shlex.join(sys.argv)}", file=sys.stderr)
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
