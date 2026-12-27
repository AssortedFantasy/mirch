"""Filtered traces must be exact projections of the ordinary accepted grid."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile


def record(*flags, code=0, stdin=None):
    args = [sys.argv[1], *flags]
    p = subprocess.run(args, input=stdin, capture_output=True, text=True, timeout=10)
    assert p.returncode == code, (args, p.stdout[:500], p.stderr)
    return p.stdout if code else json.loads(p.stdout)


def rows(path):
    with path.open() as file:
        return list(csv.reader(file))


with tempfile.TemporaryDirectory() as tmp:
    raw, part = Path(tmp, "all.csv"), Path(tmp, "selected.csv")
    deck = ["examples/filter.mi", "--experiment", "charge"]
    full = record(*deck, "--trace", raw)
    selected = record(*deck, "--trace", part, "--trace-window", "1us", "2us",
                      "--trace-probe", "charge_in", "--trace-probe", "high", "--record")
    req = selected["record"]["request"]
    assert req["trace_probes"] == ["charge_in", "high"] and req["trace_window"] == [1e-6, 2e-6]
    assert selected["results"] == full["results"]
    assert selected["stats"]["steps"] == full["stats"]["steps"]
    header, *grid = rows(raw)
    iv, vv = header.index("i(drive)"), header.index("v(out)")
    expected = [[r[0], r[iv], r[vv]] for r in grid if 1e-6 <= float(r[0]) <= 2e-6]
    assert expected and rows(part) == [["time", "charge_in[A]", "high[V]"], *expected]

    missing = Path(tmp, "bad.csv")
    for flags in [("--trace-probe", "rise"), ("--trace-probe", "missing"),
                  ("--trace-probe", "high", "--trace-probe", "high"),
                  ("--trace-window", "1us", "0s"), ("--trace-window", "0s", "6us"),
                  ("--trace-window", "1V", "3us")]:
        record(*deck, "--trace", missing, *flags, code=1)
        assert not missing.exists()
    record(*deck, "--trace-probe", "high", code=2)

    # The stored quantity is a signed difference, even when the scalar
    # observation names a maximum rather than a single sample.
    native = "Va a 0 1\nVb b 0 3\n.tran to=1u\n.measure delta v(a,b) max\n"
    record("-", "--trace", missing, "--trace-probe", "DELTA", "--trace-window", "0", "1u",
           stdin=native)
    labels, *samples = rows(missing)
    assert labels == ["time", "delta[V]"] and samples and all(float(s[1]) == -2 for s in samples)

    # A diode has no separate branch variable. Save its physical current
    # while leaving the peak measurement and its accepted sample intact.
    clip = Path(tmp, "pad.csv")
    report = record("tests/current/pad.cir", "--trace", clip, "--trace-window", "1u", "2u",
                    "--trace-probe", "peak", "--trace-probe", "feed")
    labels, *samples = rows(clip)
    assert labels == ["time", "peak[A]", "feed[A]"]
    assert max(float(row[1]) for row in samples) == report["results"]["peak"]["value"]
    assert max(float(row[2]) for row in samples) > 0.003
