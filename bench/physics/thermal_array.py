"""Find every hot cell in a sheet of heaters sharing one heat sink."""

import argparse
import json
from math import isfinite
from pathlib import Path
import resource
from statistics import median
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter


def measure(exe, size, script):
    start = perf_counter()
    cells = [f"R{i}" for i in range(size)]
    parts = ["V1 in 0 1"] + [f"{r} in 0 1k rth={1+i%97}" for i, r in enumerate(cells)]
    queries = [".op"] + [f".measure t{i} v(@{r}[dt])" for i, r in enumerate(cells)]
    with TemporaryDirectory() as work:
        def write(name, shared):
            Path(work, name).write_text("\n".join(parts + shared + queries) + "\n")

        write("base.cir", [f"Ycase {' '.join(cells)} rth=.3"])
        args, batch, expected = [exe, "base.cir"], None, {"default": 0}
        if script:
            # Two distinct ways to create an overtemperature. The first
            # raises one cell's power, the second impedes a group's cooling.
            write("edit.cir", [f"Ypad {' '.join(cells[:1000])} rth=.5",
                               f"Ycase Ypad {' '.join(cells[1000:])} rth=.3"])
            args = [exe, "--stream", "--reuse"]
            batch = "base base.cir\nfault - R96.r=100\nedit edit.cir\n"
            expected = {"base": 0, "fault": 1, "edit": 1000}
        p = subprocess.run(args, cwd=work, input=batch, capture_output=True,
                           text=True, timeout=60)
        if p.returncode:
            raise RuntimeError((args, batch, p.stderr, p.stdout[:400]))
        worst = 0
        for line, (case, hot) in zip(p.stdout.splitlines(), expected.items(), strict=True):
            row = json.loads(line)
            if row["case"] != case or row["status"] != "ok":
                raise RuntimeError((case, line[:400]))
            # Each cell dissipates 1 mW, except the 10 mW fault. Add
            # the temperature rise across each resistance on its path.
            count = 0
            for i in range(size):
                entry = row["results"][f"t{i}"]
                value = entry["value"]
                want = (size + (9 if case == "fault" else 0)) * .0003
                if case == "edit" and i < 1000:
                    want += .5
                want += (1+i%97)*(.01 if case == "fault" and i == 96 else .001)
                error = abs(value-want)
                if entry["unit"] != "K" or not isfinite(error) or error > 1e-7:
                    raise RuntimeError((case, i, entry, want))
                worst = max(worst, error)
                count += value > size*.0003 + .5
            if count != hot:
                raise RuntimeError((case, count, hot))
    return perf_counter()-start, worst


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--size", type=int, default=50_000)
    parser.add_argument("--repeats", type=int, default=3)
    opts = parser.parse_args()
    if opts.size < 1000 or opts.repeats < 1:
        parser.error("need at least 1000 heaters and one repeat")
    report = {"size": opts.size, "repeats": opts.repeats}
    for script, label in enumerate(("cold", "script")):
        samples = [measure(opts.mirch.resolve(), opts.size, script) for _ in range(opts.repeats)]
        seconds, errors = zip(*samples)
        report[label] = {"median_s": median(seconds), "max_error_K": max(errors),
                         "samples_s": seconds}
    report["max_child_rss"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    print(json.dumps(report))


if __name__ == "__main__":
    main()
