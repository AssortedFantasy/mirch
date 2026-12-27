"""Validate the board with 15k, 10nF and a stock diode + 1.2k discharge path."""

import csv
import itertools
import json
import math
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with Python assertions enabled")
HERE = Path(__file__).resolve().parent
OUT = HERE.parents[2] / "out/handoff"
if not (OUT / "results.csv").is_file():
    raise SystemExit("Run python3 bench/handoff/replay/verify.py first.")
os.chdir(OUT)
subprocess.run(
    ["c++", "-Wall", "-Wextra", "-O3", "-std=c++17", HERE / "check.cpp", "-o", "check"],
    check=True,
)
limits = [(1.62, 1.98), (1e6, 1e7), (14850, 15150), (9, 11), (1188, 1212)]
corners = list(itertools.product(*limits))
grid = list(
    itertools.product(*[[l + (r - l) * i / 4 for i in range(5)] for l, r in limits])
)


def scalar(points, dt):
    deck = "".join(" ".join(map(str, (*p, dt))) + "\n" for p in points)
    rows = subprocess.check_output(["./check"], input=deck, text=True).splitlines()
    return {
        p: tuple(map(float, row.split())) for p, row in zip(points, rows, strict=True)
    }


def run(case, outage=60):
    end = 401 + outage
    h, rin, r, c, rb = case
    common = f"""Vrail rail 0 pwl(0 0 2u {h} 400u {h} 401u 0 {end}u 0 {end + 2}u {h} 800u {h})
Rcharge rail reset {r}
Cstore reset 0 {c}n
Rin reset 0 {rin}
Ddis reset mid stock
Rdis mid rail {rb}
.model stock d (is=1e-7 n=1.1)
"""
    windows = {
        "early": ("max", 0, 40, 40),
        "runmin": ("min", 240, 400, 240),
        "late": ("max", end - 6, end, end - 6),
        "reboot": ("min", 700, 800, 700),
    }
    ng = (
        "Independent board validation\n"
        + common
        + """.temp 27
.options tnom=27 reltol=1e-8 vntol=1e-10 abstol=1e-14
.tran 20n 800u 0 20n
"""
    )
    mi = common + ".tran to=800u maxstep=20n\n"
    for name, (op, a, b, t) in windows.items():
        ng += f".meas tran {name} {op} v(reset) from={a}u to={b}u\n"
        ng += f".meas tran {name}point find v(reset) at={t}u\n"
        mi += f".measure {name} v(reset) {op} from={a}u to={b}u\n"
    for name, op in [("flowout", "min"), ("flowin", "max")]:
        ng += f".meas tran {name} {op} i(Vrail) from=0 to=800u\n"
        mi += f".measure {name} i(Vrail) {op} from=0 to=800u\n"
    ng += f".meas tran delay when v(reset)={h * 0.3} fall=1\n.end\n"
    mi += f".measure delay v(reset) fall=1 level={h * 0.3}\n.end\n"
    if case == corners[0] and outage == 60:
        Path("ngspice.cir").write_text(ng)
        Path("mirch.cir").write_text(mi)
    if outage != 60:
        Path(f"stress-{outage}.cir").write_text(mi)
    log = subprocess.check_output(
        ["ngspice", "-n", "-b"],
        input=ng,
        text=True,
        timeout=30,
        stderr=subprocess.STDOUT,
    )
    m = {
        k: float(v)
        for k, v in re.findall(r"^([a-z]+)\s*=\s*([-+e.0-9]+)", log, re.MULTILINE)
    }
    # ngspice extrema skip interpolated window boundaries, so add them.
    a = [
        (max if op == "max" else min)(m[name], m[name + "point"])
        for name, (op, *_) in windows.items()
    ]
    a += [-m["flowout"], -m["flowin"], m["delay"] * 1e6]
    log = json.loads(
        subprocess.check_output(
            [OUT.parent / "mirch", "-"], input=mi, text=True, timeout=30
        )
    )
    assert log["solve"] == "ok" and log["status"] == "ok", log
    m = {k: r["value"] for k, r in log["results"].items() if r["status"] == "ok"}
    return a, [*(m[k] for k in windows), -m["flowout"], -m["flowin"], m["delay"] * 1e6]


def margins(p, row):
    h = p[0]
    a, b, c, d, x, y, *_, t = row
    return (
        0.30 * h - a,
        b - 0.70 * h,
        0.30 * h - c,
        d - 0.70 * h,
        0.002 - x,
        0.002 + y,
        455 - t,
    )


def report(title, data):
    print(title)
    for p, row in data.items():
        assert all(map(math.isfinite, row)) and 401 < row[-1] < 455, (p, row)
    for i, name in enumerate(
        [
            "boot V",
            "run V",
            "low V",
            "restart V",
            "source A",
            "sink A",
            "outage slack us",
        ]
    ):
        slack, p = min((margins(p, row)[i], p) for p, row in data.items())
        assert slack > 0 and 401 < data[p][-1] < 455
        print(f" {name:17} slack {slack:.10g} at {p}")


def compare(title, a, b):
    assert b.keys() == a.keys() and all(
        all(map(math.isfinite, row)) for row in b.values()
    )
    delta = [max(abs(a[k][j] - b[k][j]) for k in a) for j in [0, 1, 2, 3, 4, 5, -1]]
    print(title, "max differences V V V V A A us", *map("{:.5g}".format, delta))
    assert all(x < y for x, y in zip(delta, [1e-5] * 4 + [1e-7] * 2 + [0.005])), delta


ref = scalar(corners, 0.025)
assert all((a[6], a[7]) == (2.0, 401.0) for a in ref.values())
report("32 required corners", ref)
compare("RK4 refinement 100 to 25 ns", ref, scalar(corners, 0.1))
with ThreadPoolExecutor(max_workers=4) as ex:
    results = dict(zip(corners, ex.map(run, corners), strict=True))
for i, title in enumerate(["ngspice", "Mirch"]):
    data = {k: a[i] for k, a in results.items()}
    compare(title, ref, data)
    assert all(min(margins(k, a)) > 0 for k, a in data.items())
print("checking 5^5 grid...", flush=True)
with ThreadPoolExecutor(max_workers=4) as ex:
    sweep = {
        k: v
        for s in ex.map(lambda i: scalar(grid[i::4], 0.2), range(4))
        for k, v in s.items()
    }
report("5^5 stress grid", sweep)
for metric in range(7):
    worst = min(margins(k, a)[metric] for k, a in sweep.items())
    endpoint = min(margins(k, sweep[k])[metric] for k in corners)
    assert worst == endpoint, (metric, worst, endpoint)
assert all((a[6], a[7]) == (2.0, 401.0) for a in sweep.values())
with open("corners.csv", "w") as f:
    w = csv.writer(f)
    labels = ["boot_V", "run_V", "low_V", "restart_V", "imax_A", "imin_A", "fall_us"]
    w.writerow(
        ["H_V", "load_ohm", "charge_ohm", "store_nF", "bypass_ohm"]
        + [s + "_" + x for s in ["rk4", "ng", "mirch"] for x in labels]
    )
    for k, v in ref.items():
        w.writerow([*k, *v[:6], v[-1], *results[k][0], *results[k][1]])
p = max(ref, key=lambda k: ref[k][-1])
print(
    "minimum outage for six whole us low, strict inequality:",
    ref[p][-1] - 401 + 6,
    "us",
)
for outage in (24.6, 24.7):
    ans = run(p, outage)
    a, b = [margins(p, v)[2] for v in ans]
    print(f"{outage} us outage: low margin (ngspice, Mirch) in V: {a:.10g}, {b:.10g}")
    assert (a > 0) == (b > 0) == (outage > ref[p][-1] - 401 + 6)
with open("results.csv", newline="") as f:
    reader = csv.reader(f)
    assert next(reader) == [
        "H_V",
        "Rin_Mohm",
        "Rcharge_ohm",
        "Cstore_nF",
        "Rdis_ohm",
        "grid",
        "before_V",
        "running_V",
        "dropped_V",
        "restarted_V",
        "i_min_A",
        "i_max_A",
    ]
    seen = {"base": {}, "fine": {}}
    for h, load, r, c, rb, step, *values in reader:
        key = (float(h), float(load) * 1e6, float(r), float(c), float(rb))
        assert key not in seen[step] and all(math.isfinite(float(x)) for x in values)
        start, high, low, boot, mi, ma = map(float, values)
        seen[step][key] = (start, high, low, boot, -mi, -ma)
for label, rows in seen.items():
    assert rows.keys() == ref.keys()
    assert all(min(margins(k, (*a, ref[k][-1]))) > 0 for k, a in rows.items())
    delta = [max(abs(rows[k][i] - ref[k][i]) for k in ref) for i in range(6)]
    assert max(delta[:4]) < 1e-6 and max(delta[4:]) < 1e-9
    print(
        label,
        "handoff vs RK4 max absolute V, A differences:",
        max(delta[:4]),
        max(delta[4:]),
    )
