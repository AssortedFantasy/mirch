"""The signed DC current belongs to the external drain, including in reverse."""
import json
import math
from pathlib import Path
import subprocess
import sys

binary = Path(sys.argv[1]).resolve()
root = Path(__file__).resolve().parent.parent


def run(deck, *args, error=None):
    cmd = [binary, *args, "-"]
    p = subprocess.run(cmd, input=deck, text=True, capture_output=True, timeout=15)
    row = json.loads(p.stdout)
    if error:
        assert p.returncode and row["error"]["code"] == error, (cmd, row)
    else:
        assert not p.returncode and row["status"] == "ok", (cmd, row)
    return row


def current(row, name):
    point = row["results"][name]
    assert point["status"] == "ok" and point["unit"] == "A", point
    return point["value"]


# In saturation, 0.5 * 200 uA/V² * (2/1) * (1-.4)² = 72 uA.
# The voltage supply stays on the same node when the card swaps D and S.
for polarity in (1, -1):
    for reverse in (False, True):
        pins = "0 g x 0" if reverse else "x g 0 0"
        devices = f"""Vx x 0 {polarity*.8}
Vg g 0 {polarity}
M1 {pins} nch w=2u l=1u
.model nch {"n" if polarity > 0 else "p"}mos (level=1 vto={polarity*.4} kp=200u)
"""
        base = devices + ".op\n.measure supply i(Vx)\n"
        plain = run(base)
        row = run(base + ".measure draw i(m1)\n")
        assert math.isclose(current(row, "supply"), -polarity*72e-6, rel_tol=1e-12)
        assert math.isclose(current(row, "draw"), current(row, "supply")*(1 if reverse else -1))
        for key in ("unknowns", "solves", "factors"):
            assert plain["stats"][key] == row["stats"][key], key

# A tied D/G mirror has two separate drain currents. The second device
# leaves triode when the load drops. Observe both without a series sensor.
mirror = (root/"bias"/"mirror.cir").read_text()
for load, expected in (("20k", 50e-6), ("5k", 90e-6)):
    row = run(mirror.replace("20k",load), "--ask", "ref i(Mref)", "--ask", "out i(Mout)")
    assert math.isclose(current(row, "ref"), 90e-6, rel_tol=1e-10)
    assert math.isclose(current(row, "out"), expected, rel_tol=1e-10)

typed = (root/"mi_device"/"mirror.mi").read_text()
flags = ("--mi","--experiment","match")
row = run(typed, *flags, "--ask", "copied = dc.i(dut.copy.d)", "--ask", "ref = dc.i(dut.diode)")
for name in ("copied", "ref"):
    assert math.isclose(current(row, name), 10e-6, rel_tol=1e-10)
for path in ("dut.copy.p","dut.diode.s","offset.d"):
    run(typed, *flags, "--ask", f"bad = dc.i({path})", error="E_PROBE")

# The compiled channel also has distinct rows for tied gate and drain.
row = run("""V1 rail 0 1
M1 rail rail 0 0 n w=2u l=1u
.model n ekvn gamma=0
.op
.measure branch i(V1)
.measure drain i(M1)
""")
assert current(row, "drain") > 0
assert math.isclose(current(row, "drain"), -current(row, "branch"), rel_tol=1e-12)

# A DC external terminal stamp omits displacement and parameter terms.
run(devices+".tran to=1n\n.measure bad i(M1) at=0\n", error="E_PROBE")
run(devices+".ac freq=1k\n.measure bad i(M1) mag\n", error="E_PROBE")
run(devices+".op\n.measure bad i(M1)\n", "sensitivity", "--json", error="E_SENSITIVITY")
