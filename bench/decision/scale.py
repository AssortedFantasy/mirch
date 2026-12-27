"""Measure complete adaptive and exhaustive design searches in alternating order."""
import argparse
import hashlib
import json
from pathlib import Path
import random
import resource
import statistics
import subprocess
import sys
from time import perf_counter_ns

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import decision


def study(size, tied, seed):
    plan = json.loads((HERE / "chain.json").read_text())
    rng = random.Random(seed)
    # Keep two near alternatives. Vary load and final transistor widths together.
    designs = list(plan["cases"].items())[:2]
    for i in range(size - 2):
        load, width = rng.uniform(12.5, 40), rng.uniform(.9, 1.1)
        if tied:
            load, width = rng.uniform(10.185, 10.18505), 1
        overrides = {"C6.c": f"{load}f", "Mn6.w": f"{width}u", "Mp6.w": f"{1.7 * width}u"}
        designs.append((f"candidate{i}", {"set": overrides}))
    rng.shuffle(designs)
    plan["cases"] = dict(designs)
    return plan


def worker(args):
    plan = study(args.size, args.tied, args.seed)
    cmd = [args.mirch.absolute(), *(["--feed"] if args.feed else []), "--batch"]
    result = decision.decide(plan, HERE, cmd, exhaustive=args.worker == "all")
    result["rss_kib"] = [resource.getrusage(kind).ru_maxrss for kind in
                         (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)]
    print(json.dumps(result, allow_nan=False))


def validate(results, args):
    partial, full = results["selective"], results["all"]
    for run in (partial, full):
        if run["failures"] or len(run["history"]) != args.size:
            raise ValueError(f"invalid case {next(iter(run['failures'].items()), 'count mismatch')}")
        expected = "inconclusive" if args.tied else "preferred"
        if run["status"] != expected or (not args.tied and run["winner"] != "lighter"):
            raise ValueError(f"unexpected ranking {run['status']} {run['winner']}")
    if partial["remaining"] != full["remaining"]:
        raise ValueError("different surviving sets")
    for key, series in partial["history"].items():
        if series != full["history"][key][:len(series)]:
            raise ValueError(f"case {key} changed on exhaustive replay")
    if full["solves"] != full["full_solves"]:
        raise ValueError("exhaustive search stopped early")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--size", type=int, default=32)
    p.add_argument("--seed", type=int, default=1741)
    p.add_argument("--repeat", type=int, default=3)
    p.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    p.add_argument("--feed", action="store_true")
    p.add_argument("--tied", action="store_true", help="cluster many candidates within the margins")
    p.add_argument("--report", type=Path, default=ROOT / "out/decision-scale.jsonl")
    p.add_argument("--worker", choices=("selective", "all"), help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.size < 3 or args.repeat < 1:
        p.error("require at least three cases and one repetition")
    if args.worker:
        return worker(args)
    elapsed = {"selective": [], "all": []}
    peak = {method: [0, 0] for method in elapsed}
    with args.report.open("w") as f:
        print(json.dumps(dict(argv=sys.argv, binary=hashlib.sha256(args.mirch.read_bytes()).hexdigest(),
                              git=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                                                          text=True).strip())), file=f)
        for rep in range(args.repeat):
            results = {}
            for method in list(elapsed)[::(-1 if rep % 2 else 1)]:
                cmd = [sys.executable, *sys.argv, "--worker", method]
                start = perf_counter_ns()
                run = json.loads(subprocess.check_output(cmd, text=True))
                ns = perf_counter_ns() - start
                elapsed[method].append(ns / 1e6)
                peak[method] = list(map(max, peak[method], run["rss_kib"]))
                results[method] = run
                print(json.dumps(dict(method=method, ns=ns, result=run)), file=f, flush=True)
            validate(results, args)
    for method, times in elapsed.items():
        run = results[method]
        med = statistics.median(times)
        print(f"{method} {run['status']}  {run['rounds']}  {med:.2f} ms "
              f"[{min(times):.2f}, {max(times):.2f}]  {1000*args.size/med:.1f} designs/s  "
              f"worker, child KiB {peak[method]}")


if __name__ == "__main__":
    main()
