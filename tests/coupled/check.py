"""Two coupled wires with known, different attenuation and flight times."""
import cmath
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
from mirch.coupled import coupled_rlgc


SPEC = dict(length_m=.1, r_per_m=36, l_per_m=280e-9, g_per_m=.01, c_per_m=100e-12,
            mutual_l_per_m=80e-9, mutual_c_per_m=12.5e-12, mutual_g_per_m=.00625,
            ohms=50, max_hz=320e6, max_error=.005)
EXE = Path(sys.argv[1]).absolute()


def wire(**changes):
    return coupled_rlgc(**(SPEC | changes))


def solve(text, *args):
    proc = subprocess.run([EXE, *args], text=True, input=text, capture_output=True, timeout=15)
    assert proc.returncode == 0, (proc.stderr, proc.stdout[:500])
    return json.loads(proc.stdout)


def reference(f):
    # Distortionless lines. Independently sum all the round trips
    # between the modal impedance and the single-ended 50 ohm loads.
    def mode(z, attenuation, delay):
        rho = (z - 50) / (z + 50)
        h = cmath.exp(-attenuation - 1j*math.tau*f*delay)
        den = 1 - (rho*h)**2
        return rho*(1-h*h)/den, h*(1-rho*rho)/den

    even, odd = mode(60, .06, 600e-12), mode(40, .09, 500e-12)
    # Same side and same lane, NEXT, through, FEXT.
    return [(even[i]+sign*odd[i])*.5 for i in range(2) for sign in (1, -1)]


def off_grid(model):
    ports = [arg for i in range(4) for arg in ("--port", f"n{i},0,50")]
    net = model.subckt("wire") + "Xpair n0 n1 n2 n3 0 wire\n.ac freq=1Meg\n"
    data = solve(net, "ports", "-", *ports, "--linear", "3Meg", "319Meg", "9")
    assert len(data["points"]) == 9
    worst = 0.
    for point in data["points"]:
        expected = reference(point["hz"])
        for i in range(4):
            for j in range(4):
                error = abs(complex(*point["s"][i][j]) - expected[i ^ j])
                assert math.isfinite(error)
                worst = max(worst, error)
    return worst


def step(model):
    # The two 60 ohm loads with 240 ohms across them also terminate
    # the odd mode at 40 ohms. Translate the common return away from 0.
    deck = model.subckt("pair") + """Voff ref 0 1.25
Vstep a ref pwl(0 0 100p 0 160p 1.8)
Xboard a ref b c ref pair
Ra b ref 60
Rb c ref 60
Rd b c 240
.tran to=900p rtol=1e-4 maxstep=4p
.measure before v(c,ref) at=590p
.measure half v(c,ref) at=630p
.measure low v(c,ref) at=698p
.measure after v(c,ref) at=890p
"""
    args = ["tran.method=bdf"] if model.even.method == "pi" else []
    data = solve(deck, "-", *args)
    assert data["status"] == "ok"
    return {k: item["value"] for k, item in data["results"].items()}


for invalid in (dict(min_sections=3), dict(max_sections=1), dict(mutual_g_per_m=-.001),
                dict(mutual_l_per_m=-280e-9), dict(mutual_l_per_m=1e-30),
                dict(l_per_m=-1), dict(mutual_c_per_m=-1e-12), dict(c_per_m=float("nan"))):
    try:
        wire(**invalid)
    except ValueError:
        continue
    raise AssertionError(invalid)

split = wire(method="split", max_error=1e-12)
assert split.sections == 1 and off_grid(split) < 1e-12
y = step(split)
odd, even = .9*math.exp(-.09), .9*math.exp(-.06)
for key, expected in dict(before=0., half=-odd/2, low=-odd, after=even-odd).items():
    assert abs(y[key] - expected) < 1e-10, y

coarse = wire()
fine = wire(min_sections=2*coarse.sections)
wide_error, refined_error = off_grid(coarse), off_grid(fine)
assert refined_error < .26 * wide_error and wide_error < SPEC["max_error"]
# Frequency convergence is not a guarantee about a broadband step.
a, b = step(coarse), step(fine)
assert a["before"] < b["before"] < -.01, (a, b)
