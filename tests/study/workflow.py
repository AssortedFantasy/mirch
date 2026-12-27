"""Does a 150 ohm source resistance change the largest reliable capacitance?"""
from collections import Counter
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[2]
ENGINE = Path(sys.argv[1]).absolute()
GROUP = sys.argv[2] if len(sys.argv) > 2 else "64"
CLI = [sys.executable, ROOT / "tools/study.py"]


def trial(stage, source_r, db, *command):
    start = time.monotonic()
    if stage == "new":
        Path("design.mi").write_bytes((ROOT / "examples/filter.mi").read_bytes())
        with Path("plan").open("w") as f:
            for r in range(930, 1058):
                for c in ("1nF", "2nF", "3nF", "3s"):
                    print(json.dumps([f"{r}-{c}", f"dut.r={r}Ohm", f"dut.c={c}"]), file=f)
    elif stage == "edit":
        source = Path("design.mi").read_text()
        source = source.replace("net src, out", "net src, out, pad\nseries = R(src, pad, 150Ohm)")
        Path("design.mi").write_text(source.replace("Filter(input=src", "Filter(input=pad"))
    elif stage == "undo":
        Path("design.mi").unlink()
        Path("plan").unlink()
    run = subprocess.run([*CLI, *command, "--mirch", ENGINE, "--commit-every", GROUP],
                         capture_output=True, text=True, timeout=300)
    assert run.returncode == 1, run.stderr
    rows = subprocess.check_output([*CLI, "show", db], timeout=30).splitlines()
    counts = Counter()
    measurements = {}
    worst_t = worst_v = 0
    for index, data in enumerate(rows):
        row = json.loads(data)
        r, c = 930 + index // 4, ("1nF", "2nF", "3nF", "3s")[index % 4]
        reply = row["reply"]
        assert row["case"] == reply["case"] == f"{r}-{c}"
        counts[row["status"]] += 1
        if c == "3s":
            assert row["status"] == "invalid" and reply["error"]["code"] == "E_UNIT"
            continue
        tau = (r + source_r) * int(c[0]) * 1e-9
        t90 = math.log(10) * tau
        results = reply["results"]
        measurements[r, c] = results
        worst_v = max(worst_v, abs(results["final"]["value"] + math.expm1(-5e-6 / tau)))
        if t90 <= 5e-6:
            assert row["status"] == "ok"
            worst_t = max(worst_t, abs(results["high"]["value"] - t90))
        else:
            assert row["status"] == "incomplete" and results["high"]["status"] == "no_crossing_in_window"
    assert len(rows) == 512 and json.loads(run.stdout) == counts
    assert worst_v < 1e-9 and worst_t < 1e-14, (stage, worst_t, worst_v)
    print(json.dumps(dict(stage=stage, seconds=time.monotonic()-start, counts=counts,
                          max_seconds_error=worst_t, max_volts_error=worst_v,
                          database_bytes=Path(db).stat().st_size)))
    return measurements


with tempfile.TemporaryDirectory() as temp:
    os.chdir(temp)
    args = ("design.mi", "plan", "--experiment", "charge")
    original = trial("new", 0, "original", "run", "original", *args)
    resumed = trial("resume", 0, "original", "resume", "original")
    assert resumed == original
    trial("edit", 150, "edited", "run", "edited", *args)
    repeated = trial("undo", 0, "repeat", "replay", "original", "repeat")
    assert repeated == original
    os.chdir(ROOT)
    print(json.dumps(dict(peak_child_KiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)))
