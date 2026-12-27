"""Independent ngspice drive and measurements for the intact follower."""
from bisect import bisect_left
import cmath
from itertools import pairwise
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


def simulate(binary, tmp, deck):
    (tmp / "job.cir").write_text(deck)
    proc = subprocess.run([binary.resolve(), "-n", "-b", "job.cir"], cwd=tmp,
                          capture_output=True, text=True, timeout=30)
    if proc.returncode or re.search(r"(?im)^\s*(error|warning|fatal)", proc.stderr + proc.stdout):
        raise ValueError(f"ngspice failed {proc.stderr[:400]} {proc.stdout[-400:]}")
    return proc.stdout


def junction(binary, devices):
    deck = devices + """.option gmin=1e-16 reltol=1e-10 vntol=1e-14 abstol=1e-18
.control
set numdgt=17
op
print i(vd) i(vg)
ac lin 1 1Meg 1Meg
print i(vd) i(vg)
.endc
.end
"""
    with tempfile.TemporaryDirectory() as directory:
        output = simulate(binary, Path(directory), deck)
    drain, gate, ydg, ygg = re.findall(r"^i\(v[dg]\) = (\S+)$", output, re.M)
    return (float(drain), float(gate), *map(float, ydg.split(",")), *map(float, ygg.split(",")))


def ngspice(binary, example, load, step):
    # Keep every device and source card. Translate the host analysis
    # requests only. The DC and AC input share the transient's 200 mV start.
    devices = (example / "follower.cir").read_text().partition(".tran")[0]
    devices = devices.replace("Vin in 0 pwl", "Vin in 0 dc .2 ac 1 pwl")
    deck = devices + f""".option gmin=1e-16 method=gear maxord=2 reltol=1e-8 abstol=1e-15 vntol=1e-10 chgtol=1e-21
.control
set numdgt=17
set wr_vecnames
set wr_singlescale
op
print v(out)
ac lin 1 500k 500k
print v(out)
tran {step} 12u 0 {step}
wrdata wave.dat v(out) i(h.xamp.hdrive) i(vpos)
.endc
.end
"""
    with tempfile.TemporaryDirectory() as directory:
        tmp = Path(directory)
        shutil.copyfile(example / "amp.inc", tmp / "amp.inc")
        fixture = (example / "follower.inc").read_text()
        fixture = fixture.replace("Rload out 0 10k", "Rload out 0 " + load[0])
        fixture = fixture.replace("Cload out 0 220p", "Cload out 0 " + load[1])
        (tmp / "follower.inc").write_text(fixture)
        output = simulate(binary, tmp, deck)
        bias, ac = re.findall(r"^v\(out\) = (\S+)$", output, re.M)
        phasor = complex(*map(float, ac.split(",")))
        lines = (tmp / "wave.dat").read_text().splitlines()
    assert lines[0].split() == ["time", "v(out)", "i(h.xamp.hdrive)", "i(vpos)"]
    rows = [tuple(map(float, line.split())) for line in lines[1:]]
    assert rows[0][0] == 0 and abs(rows[-1][0]-12e-6) < 1e-20
    assert all(math.isfinite(v) for row in rows for v in row)
    assert all(a[0] < b[0] for a, b in pairwise(rows))

    def at(t, col=1):
        i = bisect_left(rows, t, key=lambda row: row[0])
        a, b = rows[i-1], rows[i]
        return a[col] + (b[col]-a[col])*(t-a[0])/(b[0]-a[0])

    def crossing(a, b, level):
        return a[0] + (b[0]-a[0])*(level-a[1])/(b[1]-a[1])

    def first(level):
        return next(crossing(a, b, level) for a, b in pairwise(rows) if a[1] < level <= b[1])

    # Find the LAST band entry through the window end. Heavy loading
    # can take the follower through the band and back out again.
    window = [(3.4e-6, at(3.4e-6))]
    window.extend(row[:2] for row in rows if 3.4e-6 < row[0] < 6e-6)
    window.append((6e-6, at(6e-6)))
    assert .196 <= window[-1][1] <= .200
    b, a = next((b, a) for b, a in pairwise(reversed(window)) if not .196 <= a[1] <= .200)
    enters = next(crossing(a, b, .2) for a, b in pairwise(window) if a[1] > .2 >= b[1])
    minimum = min(v for _, v in window)
    settled = crossing(a, b, .196 if a[1] < .196 else .200)
    return dict(bias=float(bias), gain=abs(phasor), phase=math.degrees(cmath.phase(phasor)),
                high=at(3.2e-6), low=at(8.8e-6), drive=at(3.2e-6, 2), rail=at(3.2e-6, 3),
                enters=enters, undershoot=minimum,
                half=first(.5), onehalf=first(1.5), recovered=settled, final=rows[-1][1])
