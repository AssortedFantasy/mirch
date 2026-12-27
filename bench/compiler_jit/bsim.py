"""Differential timing for two builds on distinct-bias BSIM4 chains."""
import argparse
import json
from pathlib import Path
import statistics
import subprocess
import tempfile
import time


def chain(stages):
    rows = ["Vdd vdd 0 1.2", "Vin n0 0 pulse(0 1.2 100p 30p 30p 400p 1n)",
            ".model nch nmos (level=54 version=4.8.3 vth0=0.32 u0=0.05 rsh=10)",
            ".model pch pmos (level=54 version=4.8.3 vth0=-0.32 u0=0.025 rsh=10)"]
    for i in range(stages):
        rows += [f"Mp{i} m{i} n{i} vdd vdd pch w=2u l=180n nrs=1 nrd=1",
                 f"Mn{i} m{i} n{i} 0 0 nch w=1u l=180n nrs=1 nrd=1",
                 f"Rwire{i} m{i} n{i+1} 200", f"Cwire{i} n{i+1} 0 2f", f"Cmid{i} m{i} 0 1f"]
    rows += [".tran to=300p maxstep=2p rtol=1e-3 atol=1e-5",
             ".measure t2 v(n2) rise=1 level=0.6", ".measure supply i(Vdd) integral",
             f".measure out_v v(n{stages}) at=300p"]
    return "\n".join([*rows, ".end", ""])


def run(engine, root, stages):
    start = time.perf_counter()
    (root/"chain.cir").write_text(chain(stages))
    (root/"extra.cir").write_text(chain(stages+2))
    commands = "first chain.cir\nedit - Mn1.w=0.95u\nback -\nextra extra.cir\n"
    cmd = ["/usr/bin/time", "-f", "%U %S %M", "-o", "cost",
           engine, "--generic", "--batch", "--reuse"]
    result = subprocess.run(cmd, cwd=root, input=commands, text=True, timeout=90, capture_output=True)
    if result.returncode:
        raise ValueError(f"{engine} failed {result.stderr[:500]}")
    rows = [json.loads(line) for line in result.stdout.splitlines()]
    if [row["case"] for row in rows] != ["first", "edit", "back", "extra"]:
        raise ValueError("unexpected BSIM4 cases")
    for row in rows:
        if row["status"] != "ok" or row["results"].keys() != {"t2", "supply", "out_v"}:
            raise ValueError(f"missing BSIM4 measurement {row}")
        for key in ("seconds", "simulated_per_second"):
            row["stats"].pop(key, None)
    if (rows[0]["results"] != rows[2]["results"] or
            rows[0]["results"]["t2"] == rows[1]["results"]["t2"] or
            rows[0]["stats"]["unknowns"] == rows[3]["stats"]["unknowns"]):
        raise ValueError("expected timing change, recovery and new topology")
    wall = time.perf_counter()-start
    user, system, rss = (root/"cost").read_text().split()
    return rows, (wall, float(user)+float(system), int(rss))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("solvers", nargs=2, type=lambda s: Path(s).resolve())
    ap.add_argument("--repetitions", type=int, default=7)
    args = ap.parse_args()
    if args.repetitions < 1 or args.solvers[0] == args.solvers[1]:
        ap.error("use two different executables and at least one repetition")
    with tempfile.TemporaryDirectory() as tmp:
        for stages in (8, 32, 100):
            reference = None
            costs = {engine: [] for engine in args.solvers}
            for rep in range(args.repetitions):
                for engine in args.solvers if rep%2 == 0 else args.solvers[::-1]:
                    rows, cost = run(engine, Path(tmp), stages)
                    if reference is None:
                        reference = rows
                    for got, want in zip(rows, reference, strict=True):
                        if got != want:
                            raise ValueError(f"{engine} at {stages} stages\nexpected {want}\ngot {got}")
                    costs[engine].append(cost)
            for engine, data in costs.items():
                wall, cpu, rss = zip(*data)
                print(json.dumps(dict(solver=str(engine), stages=stages, seconds=wall,
                      median_wall=statistics.median(wall), median_cpu=statistics.median(cpu),
                      peak_KiB=max(rss), results=[row["results"] for row in reference])), flush=True)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        raise SystemExit(f"BSIM4 comparison failed: {e}")
