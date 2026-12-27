"""Compare a connected CMG chain and its edits across compact-model worker schedules."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import statistics
import subprocess
import tempfile
import time


def chain(stages):
    rows = ["Vdd vdd 0 0.8", "Vin n0 0 pulse(0 0.8 100p 30p 30p 400p 1n)",
            ".model nf nmos (level=111 rdsmod=1 rgatemod=1 rgext=5)",
            ".model pf pmos (level=111 rdsmod=1 rgatemod=1 rgext=5)"]
    for i in range(stages):
        rows += [f"Mfp{i} n{i+1} n{i} vdd vdd pf l=30n nfin=5",
                 f"Mfn{i} n{i+1} n{i} 0 0 nf l=30n nfin=3",
                 f"Cl{i} n{i+1} 0 2f"]
    rows += [".tran to=300p maxstep=2p rtol=1e-3 atol=1e-5",
             ".measure supply i(Vdd) integral", ".measure first v(n2) rise=1 level=0.4"]
    rows += [f".measure v{i} v(n{i}) at=300p" for i in range(1, stages+1)]
    return "\n".join([*rows, ".end", ""])


def run(engine, model, root, serial, report):
    start = time.perf_counter()
    (root/"chain.cir").write_text(chain(8))
    (root/"extra.cir").write_text(chain(10))
    commands = "first chain.cir\nedit - Mfn1.nfin=4\nback -\nextra extra.cir\n"
    cmd = [engine, "--generic", "--osdi", model, "--batch", "--reuse"]
    if serial and hasattr(os, "sched_getaffinity"):
        cmd = ["taskset", "-c", str(min(os.sched_getaffinity(0))), *cmd]
    if report:
        cmd = ["/usr/bin/time", "-o", "cost", "-f", "%U %S %M", *cmd]
    proc = subprocess.run(cmd, cwd=root, input=commands, capture_output=True, text=True, timeout=60)
    if proc.returncode:
        raise ValueError(f"{engine} failed {proc.stderr[:500]}")
    rows = [json.loads(line) for line in proc.stdout.splitlines()]
    if [r["case"] for r in rows] != ["first", "edit", "back", "extra"]:
        raise ValueError("unexpected cases")
    for row, stages in zip(rows, (8, 8, 8, 10), strict=True):
        if row["status"] != "ok" or len(row["results"]) != stages+2:
            raise ValueError(f"missing CMG measurement {row}")
        for key in ("seconds", "simulated_per_second"):
            row["stats"].pop(key, None)
    if (rows[0]["results"] != rows[2]["results"] or
            rows[0]["results"]["first"] == rows[1]["results"]["first"]):
        raise ValueError("expected timing change and recovery")
    wall = time.perf_counter()-start
    if report:
        user, system, rss = (root/"cost").read_text().split()
        return rows, (wall, float(user)+float(system), int(rss))
    return rows, None


def compare(rows, reference, name):
    for got, want in zip(rows, reference, strict=True):
        for key in sorted(got.keys() | want.keys()):
            if key not in got or key not in want or got[key] != want[key]:
                raise ValueError(f"CMG plan mismatch on {name} {want['case']} {key}\n"
                                 f"expected {want.get(key, '<absent>')}\ngot {got.get(key, '<absent>')}")


def concurrent(engine, model, clients, report):
    def batch(_):
        with tempfile.TemporaryDirectory() as tmp:
            return run(engine, model, Path(tmp), False, report)

    start = time.perf_counter()
    with ThreadPoolExecutor(clients) as pool:
        results, costs = zip(*pool.map(batch, range(clients)))
    wall = time.perf_counter() - start
    for index, rows in enumerate(results[1:], 1):
        compare(rows, results[0], f"{engine} client {index}")
    if report:
        _, cpu, rss = zip(*costs)
        return results[0], (wall, sum(cpu), max(rss))
    return results[0], None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("solver", type=Path)
    ap.add_argument("model", type=Path)
    ap.add_argument("--baseline", type=Path, help="compare a different binary, serial by default")
    ap.add_argument("--clients", type=int,
                    help="compare both worker builds with N simultaneous sessions each")
    ap.add_argument("--report", action="store_true")
    args = ap.parse_args()
    modes = {"serial": (args.baseline or args.solver).resolve(), "workers": args.solver.resolve()}
    if args.clients is not None:
        if not args.baseline or args.clients < 1:
            ap.error("--clients needs a positive count and --baseline")
        modes = {"baseline_workers": args.baseline.resolve(), "workers": args.solver.resolve()}
    costs = {name: [] for name in modes}
    reference = None
    with tempfile.TemporaryDirectory() as tmp:
        for i in range(5 if args.report else 1):
            for name in modes if i%2 == 0 else reversed(modes):
                if args.clients:
                    rows, cost = concurrent(modes[name], args.model.resolve(), args.clients, args.report)
                else:
                    rows, cost = run(modes[name], args.model.resolve(), Path(tmp), name == "serial", args.report)
                if reference is None:
                    reference = rows
                compare(rows, reference, name)
                costs[name].append(cost)
    if args.report:
        for name, data in costs.items():
            wall, cpu, rss = zip(*data)
            report = dict(mode=name, seconds=wall, median_wall=statistics.median(wall),
                          median_cpu=statistics.median(cpu), peak_KiB=max(rss),
                          results=[row["results"] for row in reference])
            if args.clients:
                report.update(clients=args.clients, cpu_seconds=cpu, peak_per_child_KiB=rss)
            print(json.dumps(report))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        raise SystemExit(f"CMG plan check failed: {e}")
