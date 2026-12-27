"""Finite-window settling across dialects, solver paths and repeated probes."""
import json
import math
from pathlib import Path
import subprocess
import sys

EXE = sys.argv[1]


def run(source, *args, status="ok"):
    p = subprocess.run([EXE, "-", *args], input=source, text=True, capture_output=True, timeout=10)
    row = json.loads(p.stdout)
    assert row["status"] == status and (p.returncode == 0) == (status == "ok"), (args, row)
    assert row["solve"] == ("not_run" if status == "invalid" else "ok"), row
    return row


def time(row, name, value, tol=1e-21):
    result = row["results"][name]
    assert result["status"] == "ok" and result["unit"] == "s", result
    assert math.isclose(result["value"], value, abs_tol=tol, rel_tol=0), (result, value)


def missing(row, name, status):
    assert row["results"][name] == {"unit": "s", "status": status}, row
    for key in ("sampling", "confirmed_at"):
        assert name not in row["stats"].get(key, {}), row


# An in-band sample and the first good crossing both miss the overshoot.
driver = """Vdrive x 0 pwl(0 0 1n .75 2n .75 3n 1.25 4n 1.25 5n .75 6n .75)
Rload x 0 1k
.tran to=6n
"""
bands = driver + """.measure full v(x) settled lower=.5 upper=1
.measure high v(x) settled lower=.5
.measure late v(x) settled upper=.5
.measure first v(x) settled lower=.5 upper=1 to=2n
.measure valid v(x) settled lower=.5 upper=1 from=1.2n to=1.8n
.measure flow i(Vdrive) settled lower=-1m upper=-.5m
.measure touch v(x) settled lower=.5 upper=1 to=4.5n
"""
for flags in [(), ("--generic",), ("--logic",), ("--feed",), ("--extract",), ("--memory",)]:
    row = run(bands, *flags, status="incomplete")
    time(row, "full", 4.5e-9)
    time(row, "flow", 4.5e-9)
    time(row, "high", 2e-9/3)
    time(row, "first", 2e-9/3)
    time(row, "valid", 1.2e-9)
    assert row["stats"]["confirmed_at"]["valid"] == 2e-9
    missing(row, "late", "not_settled")
    missing(row, "touch", "uncertain_settling")

# Slope changes on an ideal capacitor give two different current limits.
jump = """Vstep v 0 pwl(0 0 1n 0 2n 1 3n 1)
Cload v 0 1p
.tran to=3n
.measure before i(Vstep) settled upper=-.5m to=2n
.measure after i(Vstep) settled lower=-.5m
.measure edge i(Vstep) settled upper=-.5m from=1n to=2n
"""
row = run(jump)
for name, value in [("before", 1e-9), ("after", 2e-9), ("edge", 1e-9)]:
    time(row, name, value)
    assert row["stats"]["sampling"][name] == [[value, value]]

# A line has 1 ns flight time, a 100 ps ramp and a final voltage of 2/3 V.
line = """Vdrive d 0 pwl(0 0 .5n 0 .6n 1)
Rs d a 50
T1 a 0 b 0 z0=50 td=1n
Rl b 0 100
.tran to=4n
.measure far v(b) settled lower=.5 upper=.8
"""
for flags in [(), ("--generic",)]:
    time(run(line, *flags), "far", 1.575e-9)

# Two independent domains must be observed together for a band on their difference.
diff = driver + """Vref ref 0 .25
.measure delta v(x,ref) settled lower=.25 upper=.75
"""
time(run(diff), "delta", 4.5e-9)

for definition, code in [("", "E_MEASURE"), ("lower=1 upper=1", "E_MEASURE"),
                         ("lower=1 upper=.5", "E_MEASURE"), ("lower=0 from=2n to=2n", "E_WINDOW")]:
    assert run(driver, "--ask", "x v(x) settled "+definition, status="invalid")["error"]["code"] == code


# The same data transition, but a coupled glitch changes the meaning of
# the first edge. Check against the independent calculation in
# bench/session/which_transition.md, including fresh/undo and edited probes.
fixture = Path(__file__).resolve().parents[2] / "bench/session/after_launch.mi"
probe = "ready = settled(run.v(out), lower=500mV, from=5.1ns)"
delay = "latency = elapsed(launch, ready)"
lines = f"""base "{fixture}"
early - leak.value=1.2kOhm
miss - --ask "other = settled(run.v(out), lower=950mV)" --ask "missing = elapsed(launch, other)"
again -
"""
p = subprocess.run([EXE, "--stream", "--reuse", "--record", "--ask", probe, "--ask", delay],
                   input=lines, text=True, capture_output=True, timeout=10)
assert p.returncode == 1, p
base, early, miss, again = map(json.loads, p.stdout.splitlines())
for row, entry in [(base, 6.06193e-9), (early, 6.15403e-9), (again, 6.06193e-9)]:
    time(row, "ready", entry, 1e-14)
    time(row, "latency", entry - 5.098039215686e-9, 1e-14)
    assert row["stats"]["confirmed_at"]["latency"] == 7e-9
    q = next(x for x in row["record"]["experiment"]["queries"] if x["name"] == "ready")
    assert q["metric"] == "settled" and q["lower"] == .5 and "upper" not in q
    assert q["to"] == 7e-9 and q["from"] == 5.1e-9
assert base["results"] == again["results"]
assert early["results"]["delay"]["value"] < base["results"]["delay"]["value"]
assert early["results"]["latency"]["value"] > base["results"]["latency"]["value"]
missing(miss, "other", "not_settled")
missing(miss, "missing", "not_settled")

for args, code in [("", "E_MEASURE"), (", lower=1mA", "E_UNIT"), (", lower=0V, upper=0V", "E_MEASURE"),
                   (", lower=0V, from=2ns, to=2ns", "E_WINDOW"), (", upper=1V, above=0V", "E_ARGUMENT")]:
    assert run(fixture.read_text(), "--mi", "--ask", f"bad = settled(run.v(out){args})",
               status="invalid")["error"]["code"] == code
