"""Whole-script times for skewed receivers, a resistor sweep and a coupling edit."""

import json
import resource
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def worker(binary, study, control):
    deck = Path(__file__).with_name("skew.cir").read_text()
    tight = control == "reference"
    settings = "100n rtol=1e-7" if tight else "100n"
    short = (deck.replace("10 maxsteps=30", settings).replace("1000000000", "10")
             .replace("1000000", "5").replace("9.99999999", "90n"))
    with tempfile.TemporaryDirectory() as folder:
        base = Path(folder)/"base.cir"
        base.write_text(short)
        commands = [f"base {base}"]
        if study == "sweep":
            commands += [f"r{r} - Ra.r={r}" for r in (750, 900, 1100, 1250)]
            commands += ["undo -"]
        if study == "topology":
            linked = Path(folder)/"coupled.cir"
            linked.write_text("Cc a b 10f\n"+short)
            commands += [f"coupled {linked}", f"undo {base}"]
        flags = ["--generic"] if tight else []
        run = subprocess.run([binary, "--stream", "--reuse", *flags],
                             input="\n".join(commands)+"\n", capture_output=True,
                             text=True, check=True, timeout=60)
        rows = [json.loads(line) for line in run.stdout.splitlines()]
        assert len(rows) == len(commands), rows
        assert all(row["status"] == "ok" for row in rows), rows
        answers = {row["case"]: row["results"] for row in rows}
        if "undo" in answers:
            assert answers["base"] == answers["undo"]
        print(json.dumps([answers, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss]))


def trial(binary, study, control):
    start = time.perf_counter()
    output = subprocess.check_output([sys.executable, __file__, "--worker", binary, study, control])
    answers, memory = json.loads(output)
    return answers, memory, 1000*(time.perf_counter()-start)


def compare(base, new):
    for study in ("cold", "sweep", "topology"):
        ref = trial(new, study, "reference")[0]
        order = ["base", "candidate"]
        history = {tag: [] for tag in order}
        for _ in range(7):
            for tag in order:
                binary = base if tag == "base" else new
                actual, rss, ms = trial(binary, study, tag)
                assert actual.keys() == ref.keys()
                worst = 0
                for name, target in ref.items():
                    assert actual[name].keys() == target.keys()
                    for key, item in target.items():
                        got = actual[name][key]
                        assert got["unit"] == item["unit"]
                        error = abs(got["value"]-item["value"])
                        worst = max(worst, error/(1e-12 if item["unit"] == "s" else 50e-6))
                assert worst <= 1, (tag, study, worst)
                history[tag].append((ms, rss, worst))
            order.reverse()
        for tag, trials in history.items():
            ms, rss, worst = zip(*trials)
            print(f"{study:8} {tag:10} {statistics.median(ms):7.2f} ms "
                  f"[{min(ms):.2f}, {max(ms):.2f}]  {max(rss):6} KiB  {max(worst):.5f}")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        worker(*sys.argv[2:])
    elif len(sys.argv) == 3:
        compare(*sys.argv[1:])
    else:
        raise SystemExit("usage: python3 tests/regions/scale.py BASELINE_MIRCH NEW_MIRCH")
