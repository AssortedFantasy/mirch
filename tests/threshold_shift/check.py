"""A PMOS and an NMOS must respond oppositely to the same signed shift."""
import json
from math import isclose
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
mirch = sys.argv[1]


def checked(*args, deck="", error=""):
    p = subprocess.run([mirch, *args], input=deck, text=True, capture_output=True, timeout=15)
    assert bool(p.returncode) == bool(error), (args, p.stderr)
    data = json.loads(p.stdout)
    if error:
        assert data["error"]["code"] == error, data
    return data


def check_pair(n, p, *args):
    results = checked(here / "pair.mi", *args)["results"]
    # Both devices have |VGS| = |VDS| = 1 V and beta = 200 uA/V^2.
    for name, expected in [("in_n", -100e-6*(.6-n)**2), ("in_p", 100e-6*(.6+p)**2)]:
        assert isclose(results[name]["value"], expected, rel_tol=1e-10), results


check_pair(.008, .008)
check_pair(-.012, .008, "left.delvto=-12mV")
check_pair(0, -.01, "left.delvto=0V", "shift=-10mV")
checked(here / "pair.mi", "right.delvto=5nm", error="E_UNIT")
# Even an omitted, nested field can be edited. The parallel diode is unchanged.
fixture = here.parent / "mi_device" / "bias.mi"
nominal = checked(fixture)["results"]["current"]["value"]
edited = checked(fixture, "dut.channel.delvto=8mV")["results"]["current"]["value"]
assert isclose(edited - nominal, 200e-6 * (.3**2 - .292**2) * 1.02), (edited, nominal)
checked(fixture, "dut.channel.delvto=8m", error="E_UNIT")

deck = """V1 d 0 1
.model n nmos vto=.4 kp=200u
.param shift=8m
Ma d d 0 0 n delvto={shift}
Mb d d 0 0 n
.op
.measure a i(Ma)
.measure b i(Mb)
"""
for args, a, b in [((), .008, 0), (("shift=5m", "Mb.delvto=-2m"), .005, -.002),
                   (("Ma.delvto=0",), 0, 0)]:
    data = checked("-", *args, deck=deck)["results"]
    for name, shift in [("a", a), ("b", b)]:
        assert isclose(data[name]["value"], 100e-6*(.6-shift)**2), data
checked("-", "Ma.delvto=1e308", deck=deck.replace("vto=.4", "vto=1e308"), error="E_RANGE")

# Referencing the default shift in an experiment must work without an
# override too. A 1 V/ns ramp crosses the adjusted level after 400 or 408 ps.
for args, time in [((), 400e-12), (("left.delvto=8mV",), 408e-12)]:
    data = checked(here / "ramp.mi", *args)["results"]
    assert isclose(data["reach"]["value"], time), data
checked(here / "ramp.mi", "--ask", "bad = crossings(step.v(g), rising=400mV + supply.delvto).first",
        error="E_PARAM")
