"""Finite-window settling across dialects, solver paths and repeated probes."""
import json
import math
from pathlib import Path
import subprocess
import sys
from startup import ready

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
    if flags in ((), ("--extract",)):
        assert row["stats"]["method"] == "rc-forest"
        assert "confirmed_at" not in row["stats"] and "sampling" not in row["stats"]
    else:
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
for flags in [(), ("--generic",)]:
    p = subprocess.run([EXE, *flags, "--stream", "--reuse", "--record", "--ask", probe, "--ask", delay],
                       input=lines, text=True, capture_output=True, timeout=10)
    assert p.returncode == 1, p
    base, early, miss, again = map(json.loads, p.stdout.splitlines())
    for row, entry in [(base, 6.06193e-9), (early, 6.15403e-9), (again, 6.06193e-9)]:
        time(row, "ready", entry, 1e-14)
        time(row, "latency", entry - 5.098039215686e-9, 1e-14)
        if flags:
            assert row["stats"]["confirmed_at"]["latency"] == 7e-9
        else:
            assert row["stats"]["method"] == "rc-mesh", row
            assert "sampling" not in row["stats"] and "confirmed_at" not in row["stats"]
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


# Prepared analytical waveforms can inspect extrema over the entire suffix.
# Do not fabricate a sample bracket to accompany these answers.

here = Path(__file__).resolve().parent
startup = (here / "startup.cir").read_text()
row = run(startup, "--ask", "near v(out) settled upper=.510000000020005", status="incomplete")
assert row["stats"]["method"] == "pulse-rc" and row["stats"]["steps"] == 0, row
assert "sampling" not in row["stats"] and "confirmed_at" not in row["stats"], row
time(row, "ready", float(ready()), 5e-15)
# This changes the limit by just 20 pV and puts a peak on the boundary.
missing(row, "near", "uncertain_settling")

rc = """V1 x 0 1
R1 x y 1k
C1 y 0 1n
.tran to=5u init=given
.measure ready v(y) settled lower=.9 upper=1.01
.measure wide v(y) settled lower=-.1 upper=1.1 from=1u
"""
for args, tol in [((), 3e-21), (("--generic",), 8e-12)]:
    row = run(rc, *args)
    if not args:
        assert row["stats"]["method"] == "exact-rc"
    time(row, "ready", 1e-6*math.log(10), tol)
    time(row, "wide", 1e-6)

# One pole enters once. Near the asymptote use the actual parsed gap
# to the rail, even if neighboring samples round to the same voltage.
for rail in (1., 1e3, 1e6):
    limit = rail * (1 - 1e-7)
    narrow = rail * (1 - 1e-11)
    row = run(f"""V1 x 0 {rail}
R1 x y 1k
C1 y 0 1p ic=0
.tran to=40n init=given
.measure up v(y) settled lower={limit} upper={2*rail-limit} to=20n
.measure down v(0,y) settled upper={-limit} from=1n
.measure flow i(V1) settled lower={-rail*1e-10}
.measure tight v(y) settled lower={narrow}
.measure early v(y) settled lower={limit} to=15n
.measure late v(y) settled lower={limit} from=18n
.measure touch v(y) settled lower={rail}
.measure tiny v(y) settled lower={rail*(1-1e-14)}
""", status="incomplete")
    assert row["stats"]["method"] == "exact-rc"
    for name in ("up", "down"):
        time(row, name, 1e-9*math.log(rail/(rail-limit)))
    time(row, "flow", 1e-9*math.log(1e7))
    time(row, "tight", 1e-9*math.log(rail/(rail-narrow)))
    time(row, "late", 18e-9)
    missing(row, "early", "not_settled")
    missing(row, "touch", "uncertain_settling")
    missing(row, "tiny", "uncertain_settling")

pulse = (here.parent / "pulse/billion.cir").read_text()
row = run(pulse, "--ask", "ready v(out) settled upper=.5",
          "--ask", "missing v(out) settled lower=.5", status="incomplete")
time(row, "ready", row["results"]["fallN"]["value"], 2e-15)
missing(row, "missing", "not_settled")

reflected = (here.parent / "line/billion.cir").read_text()
for args, method in [((), "line-periodic"), (("T1.td=873p",), "line-bounded")]:
    row = run(reflected, *args, "--ask", "ready v(b) settled upper=.25")
    assert row["stats"]["method"] == method and row["stats"]["steps"] == 0
    time(row, "ready", row["results"]["trailing"]["value"], 1e-15)
row = run(reflected, "--ask", "grazing v(b) settled upper=.5", status="incomplete")
missing(row, "grazing", "uncertain_settling")

# Residuals below machine epsilon are possible when opposite currents
# share a clamp, a free node or a pole. Keep the residual, even when
# it is too small for a confident comparison with the requested band.
for bias, probe in [("Vref x 0 1", "i(Vref)"), ("Rload x 0 1", "v(x)")]:
    for currents in [(1, 1e-20, -1), (-1, 1, 1e-20), (1e-20, -1, 1)]:
        residual = bias + "\n" + "".join(f"I{i} x 0 {a}\n" for i, a in enumerate(currents))
        row = run(residual + f""".tran to=1
.measure leakage {probe} min
.measure ready {probe} settled lower=-1e-21 upper=1e-21
""", status="incomplete")
        assert row["results"]["leakage"]["value"] == -1e-20, row
        missing(row, "ready", "uncertain_settling")

loads = """Vref x 0 0
R1 x a 1
C1 a 0 1 ic=1
R2 x b 1
C2 b 0 1 ic=1e-20
R3 x c 1
C3 c 0 1 ic=-1
.tran to=1 init=given
.measure leakage i(Vref) at=1
.measure ready i(Vref) settled lower=-1e-21 upper=1e-21
"""
row = run(loads, status="incomplete")
assert math.isclose(row["results"]["leakage"]["value"], 1e-20/math.e, rel_tol=1e-15), row
missing(row, "ready", "uncertain_settling")

# Two identically driven nodes differ by their initial decaying offset.
# Subtracting the low rail before merging poles can erase that difference.
pair = """V1 x 0 pulse(1 0 0 .1 .1 .5 1)
R1 x a 1
C1 a 0 1 ic=0
R2 x b 1
C2 b 0 1 ic=1e-20
.tran to=1 init=given
.measure ready v(a,b) settled lower=-1e-21 upper=1e-21
"""
row = run(pair, status="incomplete")
assert row["stats"]["method"] == "pulse-rc"
missing(row, "ready", "uncertain_settling")
