"""Whole-script Newton work and accuracy on a coupled compact-model design."""
import argparse
import json
from pathlib import Path
from statistics import median
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

from check import WAVE, LIMITS, compare, references


def cases():
    edit = WAVE.replace("Mbn mid in 0 0 nb w=1u", "Mbn mid in 0 0 nb w=1.1u")
    wire = WAVE.replace("Cload out", "Rwire out far 220\nCload far")
    return dict(initial=WAVE, resize=edit, undo=WAVE, wired=wire)


def reference(args, path):
    # ngspice reads the edited dimensions and an explicit new load network.
    values = {}
    for name, text in cases().items():
        circuit = text.partition(".tran")[0]
        try:
            values[name] = references(args, path, 27, circuit)["ngspice_fine"]
        except ValueError as error:
            raise ValueError(f"{name} reference {error}") from error
    return values


def measure(args, path, engine, expected):
    start = perf_counter()
    decks = cases()
    for name in ("initial", "wired"):
        (path / (name + ".cir")).write_text(decks[name])
    script = "initial initial.cir\nresize - Mbn.w=1.1u\nundo -\nwired wired.cir\n"
    cmd = ["/usr/bin/time", "-o", "cost", "-f", "%U %S %M", engine,
           "--osdi", args.model, "--generic", "--batch", "--reuse"]
    trial = subprocess.run(cmd, cwd=path, text=True, input=script, timeout=120, capture_output=True)
    if trial.returncode:
        raise ValueError(f"{engine} exited {trial.returncode} {trial.stderr[:400]} {trial.stdout[:400]}")
    rows = [json.loads(line) for line in trial.stdout.splitlines()]
    if [row["case"] for row in rows] != list(expected):
        raise ValueError("missing or unexpected case")
    results = {}
    for row in rows:
        if row["solve"] != "ok" or row["status"] != "ok":
            raise ValueError(row)
        name = row["case"]
        found = {key: r["value"] for key, r in row["results"].items() if r["status"] == "ok"}
        compare(name, found, expected[name], LIMITS)
        results[name] = found
    if (results["initial"] != results["undo"] or results["initial"] == results["resize"]
            or rows[0]["stats"]["unknowns"] == rows[-1]["stats"]["unknowns"]):
        raise ValueError("expected a changed delay, recovery and a topology edit")
    work = {k: sum(row["stats"][k] for row in rows)
            for k in ("steps", "rejected", "newton", "solves", "factors")}
    wall = perf_counter() - start
    user, system, rss = (path / "cost").read_text().split()
    return dict(results=results, work=work, wall_s=wall, cpu_s=float(user)+float(system), rss_kib=int(rss))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("baseline", "candidate", "model", "ngspice"):
        parser.add_argument(key, type=lambda s: Path(s).resolve())
    parser.add_argument("--repetitions", type=int, default=3)
    args = parser.parse_args()
    if args.baseline == args.candidate or args.repetitions < 1:
        parser.error("use two different executables and at least one repetition")
    with TemporaryDirectory() as directory:
        path = Path(directory)
        (path / "model.osdi").symlink_to(args.model)
        expected = reference(args, path)
        costs = {"baseline": [], "candidate": []}
        for trial in range(args.repetitions):
            for key in reversed(costs) if trial % 2 else costs:
                costs[key].append(measure(args, path, getattr(args, key), expected))
        print(json.dumps(dict(gear=expected, trials=costs,
                              median_wall_s={k: median(t["wall_s"] for t in v) for k, v in costs.items()})))


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, subprocess.SubprocessError) as error:
        raise SystemExit(f"Mixed model timing failed. {error}")
