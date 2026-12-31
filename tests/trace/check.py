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

# A sparse plotting grid can miss the crossing entirely. The scalar
# measurement must still come from the continuous trajectory.
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    pair = "examples/spef/quiet.cir"
    flags = ("--extract", "--trace-probe", "neighbor", "--trace-probe", "bump")
    sparse = root/"sparse.csv"
    data = record(pair, "--trace", sparse, "--trace-points", "5", *flags, "--record")
    assert data["record"]["request"]["trace_points"] == 5
    assert data["stats"]["method"] == "coupled-pwl" and data["stats"]["steps"] == 0
    assert data["results"]["unsafe"]["status"] == "ok"
    assert max(float(y) for t, z, y in rows(sparse)[1:]) < .12 < data["results"]["bump"]["value"]
    assert data["results"] == record(pair, "--extract")["results"]
    assert abs(data["stats"]["extremum_at"]["bump"]-149.130061111e-12) < 1e-18
    assert "at 149.1301 ps" in subprocess.check_output([sys.argv[1], "run", pair, "--extract"], text=True)

    # The settled measurement must coexist with the supply current.
    path = root/"supply.csv"
    report = record(pair, "--ask", "supply i(Vb) min", "--trace", path,
                    "--trace-points", "1001", "--trace-probe", "supply")
    assert report["stats"]["extremum_at"]["supply"] == 10e-12+1e-12
    assert report["results"]["clear"] == data["results"]["clear"]
    for t, i in rows(path)[1:]:
        age = 1e12*float(t)-10
        width = min(1., max(0., age))
        expected = sum(tau*math.expm1(-width/tau)*math.exp((width-age)/tau)
                       for tau in (100, 200))/2000
        assert abs(float(i)-expected) < 1e-15

    # Retain the named SPEF resistor, orientation and sign of the
    # source. Their sum is zero by KCL on every sample, including
    # the end of the launch. Adding a direct pad capacitor invalidates
    # that identity and must never silently omit displacement current.
    wire = root/"wire.csv"
    meters = ("--ask", "supply i(Vb) min", "--ask", "wire i(Xbus.R42) max",
              "--trace-probe", "supply", "--trace-probe", "wire", "--trace-points", "1001")
    pair_meters = record(pair, "--extract", "--trace", wire, *meters)
    both = rows(wire)
    assert both[0] == ["time", "supply[A]", "wire[A]"] and len(both) == 1002
    for (_, src, branch), (_, ref) in zip(both[1:], rows(path)[1:]):
        assert abs(float(src)-float(ref)) < 1e-15 and abs(float(src)+float(branch)) < 1e-15
    assert abs(pair_meters["results"]["wire"]["value"]+report["results"]["supply"]["value"]) < 1e-15
    extended = Path(pair).read_text().replace('.include "pair.inc"', Path("examples/spef/pair.inc").read_text())
    record("-", "--trace", root/"unavailable.csv", *meters, code=1,
           stdin=extended.replace(".tran", "Cextra b 0 1p\n.tran"))

    # Ramp the neighboring wire. Common and differential modes have
    # 100 ps and 200 ps time constants. Include the corner and both
    # ends of the selected window in all three file formats.
    grid = compare(root, [pair], [("v(neighbor)", "voltage"), ("v(bump)", "voltage")],
                   *flags, "--trace-points", "4097", "--trace-window", "10p", "266p")
    assert len(grid) == 4097
    for j, row in enumerate(grid):
        t, z, y = map(float, row)
        age = t*1e12-10
        assert abs(age-j/16) < 1e-12
        width = min(1., age)
        for tau, v in ((100, z+y), (200, z-y)):
            expected = width+tau*math.expm1(-width/tau)*math.exp((width-age)/tau)
            assert abs(v-expected) < 2e-13, (t, tau, v, expected)

    # The trace extends far beyond the only requested point. Two
    # unequal sections and a zero-volt join require the graph solver.
    deck = """Va a 0 pwl(0 0 1p 0 11p 1 2n 1)
R1 a m 600
R2 m y 400
Vs y tap 0
C0 tap 0 100f
.tran to=2n
.measure early v(m,tap) at=0
"""
    file = root/"tap.csv"
    data = record("-", "--trace-points", "2001", "--trace-probe", "early",
                  "--trace", file, stdin=deck)
    assert data["stats"]["method"] == "rc-forest"
    assert data["results"]["early"]["value"] == 0
    for j, (t, v) in enumerate(rows(file)[1:]):
        width = min(10, max(j-1, 0))
        expect = -4*math.expm1(-width/100)*math.exp(-(j-1-width)/100)
        assert abs(float(t)-j*1e-12) < 1e-24 and abs(float(v)-expect) < 2e-13
    assert j == 2000

    # A late window includes the final pulse of a billion-cycle train.
    # Its period and all offsets are exactly representable in seconds.
    train = """Va p 0 pulse(0 1 0 1 1 6 16)
R1 p y 1k
C1 y 0 1m
.tran to=16G
.measure first v(y) at=0
"""
    pulse = root/"late.csv"
    data = record("-", "--trace", pulse, "--trace-probe", "first",
                  "--trace-points", "17", "--trace-window", "15999999984", "16G", stdin=train)
    assert data["stats"]["method"] == "ladder-periodic", data
    # Iterate just enough periods for the startup residual to vanish.
    v = 0.
    for _ in range(4):
        path = [v]
        for start, stop, dt in ((0, 1, 1), (1, 1, 6), (1, 0, 1), (0, 0, 8)):
            slope = (stop-start)/dt
            for j in range(dt):
                u = start+slope*j
                v = u+(v-u+slope)/math.e
                path.append(v)
    for j, (t, value) in enumerate(rows(pulse)[1:]):
        assert float(t) == 15999999984+j and abs(float(value)-path[j]) < 1e-12
    assert j == 16

    # Refuse unsupported circuits, grids and options before creating
    # a file. Never silently substitute the adaptive accepted grid.
    file = root/"missing.npy"
    cli = (pair, "--trace", file, "--trace-probe", "bump", "--trace-points")
    for invalid in ("1", "0", "2.5", "-1", "200m"):
        record(*cli, invalid, code=2)
    record(*cli, "9999999", code=1)
    record(*cli, "9", "--trace-window", "1e-10", "1.0000000000000002e-10", code=1)
    record(*cli, "9", "tran.method=trap", code=1)
    record(pair, "--trace", file, "--trace-points", "21", code=2)
    record("tests/current/pad.cir", "--trace", file, "--trace-probe", "peak",
           "--trace-points", "101", code=1)
    assert not file.exists()
