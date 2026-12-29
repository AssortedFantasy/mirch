"""Filtered traces must be exact projections of the ordinary accepted grid."""
import ast
import csv
import json
import math
from pathlib import Path
import struct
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


deck = ["examples/filter.mi", "--experiment", "charge"]
with tempfile.TemporaryDirectory() as tmp:
    raw, part = Path(tmp, "all.csv"), Path(tmp, "selected.csv")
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


def read_npy(path, labels, n):
    data = path.read_bytes()
    assert data[:8] == b"\x93NUMPY\x01\0"
    offset = 10 + int.from_bytes(data[8:10], "little")
    assert offset % 64 == 0 and data[offset-1] == 10
    header = ast.literal_eval(data[10:offset].decode("ascii"))
    dtype = "<f8" if sys.byteorder == "little" else ">f8"
    assert header == {"descr": [(name, dtype) for name in labels],
                      "shape": (n,), "fortran_order": False}, header
    return data[offset:]


def read_raw(path, vectors, n):
    header, binary = path.read_bytes().split(b"Binary:\n", 1)
    fields, var = header.decode().split("Variables:\n")
    info = dict(s.split(": ", 1) for s in fields.splitlines())
    assert info["Plotname"] == "Transient Analysis" and info["Flags"] == "real"
    assert int(info["No. Variables"]) == len(vectors) and int(info["No. Points"]) == n
    assert var.splitlines() == [f"\t{i}\t{name}\t{unit}" for i, (name, unit) in enumerate(vectors)]
    return binary


def compare(directory, deck, vectors, *flags, stdin=None):
    # Python's decimal conversion of CSV must reproduce every stored bit,
    # including the extra right-limit sample immediately after a corner.
    path = directory / "reference.csv"
    baseline = record(*deck, *flags, "--trace", path, stdin=stdin)
    labels, *samples = rows(path)
    binary = b"".join(struct.pack(f"={len(labels)}d", *map(float, r)) for r in samples)
    for suffix in ("npy", "raw"):
        dest = path.with_suffix("." + suffix)
        run = record(*deck, *flags, "--record", "--trace", dest, stdin=stdin)
        assert run["record"]["request"]["trace_format"] == suffix
        assert run["results"] == baseline["results"]
        assert run["stats"]["steps"] == baseline["stats"]["steps"]
        if suffix == "npy":
            assert read_npy(dest, labels, len(samples)) == binary
        else:
            assert read_raw(dest, [("time", "time"), *vectors], len(samples)) == binary
    return samples


corner = """Vin src 0 pwl(0 0 1n 0 2n 1 3n 1)
Vsense src out 0
Cx out 0 1p
.tran to=3n method=bdf
.measure left i(Vsense) at=1n
"""
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    vectors = [("v(src)", "voltage"), ("v(out)", "voltage"),
               ("i(Vin)", "current"), ("i(Vsense)", "current")]
    result = compare(root, ["-"], vectors, stdin=corner)
    assert any(float(r[0]) == math.nextafter(1e-9, math.inf) for r in result)
    for i, opts in enumerate([("1us", "2us"), ("1as", "2as")]):
        sub = root / f"selection {i}"
        sub.mkdir()
        result = compare(sub, deck, [("i(charge_in)", "current"), ("v(high)", "voltage")],
                         "--trace-window", *opts, "--trace-probe", "charge_in", "--trace-probe", "high")
        assert bool(result) == (i == 0)
    sub = root / "floating"
    sub.mkdir()
    # Hundreds of volts of reference shift are absent from the private
    # integration coordinates. Physical probes still resolve 10 fV.
    samples = compare(sub, ["tests/power/floating.cir"],
                      [("v(span)", "voltage"), ("v(calibration)", "voltage")],
                      "--trace-probe", "span", "--trace-probe", "calibration")
    assert all(float(s[1]) >= 800 and abs(float(s[2])-1e-14) < 1e-26 for s in samples)
    sub = root / "power"
    sub.mkdir()
    compare(sub, ["tests/power/driver.cir"], [("p(work)", "power")], "--trace-probe", "work")
    for suffix in [".RAW", ".npy"]:
        broken = root / ("failed" + suffix)
        result = json.loads(record("-", "--trace", broken, code=1,
                                   stdin=corner.replace("method=bdf", "method=bdf maxstep=1p maxsteps=2")))
        assert result["error"]["code"] == "E_STEPS" and not broken.exists()
        # An absent crossing with a completed solve leaves a useful trace.
        result = json.loads(record("-", "--trace", broken, code=1,
                                   stdin=corner + ".measure never v(out) rise=1 level=4\n"))
        assert result["status"] == "incomplete" and broken.is_file()
        data = broken.read_bytes()
        assert data.startswith(b"Title:" if suffix == ".RAW" else b"\x93NUMPY")
        alias = root / ("alias" + suffix)
        alias.symlink_to(broken)
        for dest in (broken, alias):
            result = json.loads(record(*deck, "--trace", dest, code=1))
            assert result["error"]["code"] == "E_IO" and dest.read_bytes() == data
        assert not list(root.glob(".mirch-trace-*"))
