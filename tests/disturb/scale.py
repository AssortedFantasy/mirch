"""Compare automatic spatial bounds with the same integration on the whole bank."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import resource
from statistics import median
import subprocess
import sys
import tempfile
from time import perf_counter_ns

from bank import bank


def worker(exe, n, columns, feedback, mode):
    deck, watches = bank(int(n), columns=int(columns), feedback=float(feedback))
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / "bank.cir").write_text(deck)
        (Path(tmp) / "bank.watch").write_text(watches)
        options = [] if mode == "auto" else ["--no-cut"]
        cmd = [exe, "--disturb", "0.6", "--watch", "bank.watch", *options, "bank.cir"]
        run = subprocess.run(cmd, cwd=tmp, capture_output=True, text=True, timeout=60)
        if run.returncode:
            sys.exit(run.stderr)
        reply = json.loads(run.stdout)
        if reply["status"] != "ok" or reply["solve"] != "ok":
            sys.exit(run.stdout)
        answer = reply["disturb"]
        if answer["checked_nodes"] != int(n)*2:
            sys.exit(f"missing watches {answer}")
        print(json.dumps(dict(mode=mode, cmd=cmd[1:], sha256=hashlib.sha256(deck.encode()).hexdigest(),
                              answer=answer, stats=reply["stats"],
                              peak_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary", type=Path)
    p.add_argument("--count", type=int, default=1024)
    p.add_argument("--columns", type=int, default=0)
    p.add_argument("--feedback", type=float, default=0, help="adjacent feedback in fF")
    p.add_argument("--repeat", type=int, default=3)
    p.add_argument("--report", type=Path, required=True)
    args = p.parse_args()
    if args.repeat <= 0 or args.count < 1 or args.columns < 0:
        p.error("expected positive count and repeat, nonnegative columns")
    runs = []
    binary = args.binary.resolve()
    digest = hashlib.sha256(binary.read_bytes()).hexdigest()
    for i in range(args.repeat):
        for mode in (["auto", "uncut"] if i % 2 == 0 else ["uncut", "auto"]):
            cmd = [sys.executable, "-S", __file__, "worker", binary,
                   str(args.count), str(args.columns), str(args.feedback), mode]
            start = perf_counter_ns()
            child = subprocess.run(cmd, capture_output=True, text=True)
            elapsed = perf_counter_ns() - start
            row = dict(mode=mode, repeat=i, ns=elapsed)
            if child.returncode:
                row["failure"] = child.stderr[-750:]
            else:
                row.update(json.loads(child.stdout))
            runs.append(row)
    args.report.write_text(json.dumps(dict(argv=sys.argv, binary=digest, runs=runs), indent=2)+"\n")
    if hashlib.sha256(binary.read_bytes()).hexdigest() != digest:
        sys.exit("binary changed during comparison")
    for row in runs:
        if "failure" in row:
            sys.exit(f"{row['mode']} repetition {row['repeat']} {row['failure']}")
    for row in runs:
        ref = runs[1]  # first uncut
        if row["sha256"] != ref["sha256"]:
            sys.exit("input changed between trials")
        if row["stats"]["method"] != "disturb-bs32":
            sys.exit(f"Different integrator selected: {row['stats']['method']}")
        d, a = row["answer"], ref["answer"]
        if d["node"] != a["node"] or d["status"] != "crossing":
            sys.exit(f"event classification mismatch: {d}, {a}")
        for k, limit in dict(time=1e-12, return_time=1e-12, peak_time=2e-12, peak=1e-3).items():
            if not math.isclose(d[k], a[k], rel_tol=0, abs_tol=limit):
                sys.exit(f"{row['mode']} {k} got {d[k]}, expected {a[k]} within {limit}")
    for mode in ("auto", "uncut"):
        group = [r for r in runs if r["mode"] == mode]
        ms = [r["ns"]*1e-6 for r in group]
        rss = max(r["peak_kib"] for r in group)
        print(f"{mode:5} {median(ms):.3f} ms [{min(ms):.3f}, {max(ms):.3f}] {rss} KiB")


if __name__ == "__main__":
    if sys.argv[1:2] == ["worker"]:
        worker(*sys.argv[2:])
    else:
        main()
