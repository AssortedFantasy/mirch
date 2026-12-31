"""Two coupled wires with known, different attenuation and flight times."""
import argparse
import cmath
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "python"), str(ROOT)]
from bench.line.check import Measure, execute
from bench.refpaths import reference_bins
from mirch.coupled import coupled_rlgc
from mirch.channel import rlgc


SPEC = dict(length_m=.1, r_per_m=36, l_per_m=280e-9, g_per_m=.01, c_per_m=100e-12,
            mutual_l_per_m=80e-9, mutual_c_per_m=12.5e-12, mutual_g_per_m=.00625,
            ohms=50, max_hz=320e6, max_error=.005)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("mirch", type=Path)
parser.add_argument("--references", action="store_true", help="check the finite mesh with ngspice and Xyce")
parser.add_argument("--bin", type=Path, help="directory containing optional reference binaries")
args = parser.parse_args()
EXE = args.mirch.absolute()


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


def dispersed_ramp(t_ps):
    # The exact transfer is a delay times exp(-.01 - .2*s/(w+s)).
    # Integrate the Erlang CDFs in its Poisson expansion over a 400 ps ramp.
    def integral(t):
        if t <= 0:
            return 0.
        w = math.tau * 5e-4  # radians per ps
        cdf = 1.
        result = 0.
        for k in range(18):
            previous = cdf
            cdf -= math.exp(-w*t) * (w*t)**k / math.factorial(k)
            result += .2**k / math.factorial(k) * (t*previous - k/w*cdf)
        return math.exp(-.21)*result

    return (integral(t_ps - 300) - integral(t_ps - 700)) / 400


def early_crosstalk():
    # The edge has scarcely entered the line. Almost all of the far
    # end is quiet, even while the input sees a sizeable reflection.
    pair = wire(length_m=.075, r_per_m=0, g_per_m=0, l_per_m=250e-9,
                c_per_m=100e-12, mutual_l_per_m=62.5e-9, mutual_g_per_m=0,
                mutual_c_per_m=100e-12/3, max_hz=1e9, max_error=.03,
                method="pi", min_sections=64)
    assert pair.sections == 64
    deck = pair.subckt("line") + """Xp a b y z 0 line
V1 src 0 pulse(0 1 100p 30p 30p 2n 5n)
R1 src a 50
R2 y 0 50
R3 b 0 50
R4 z 0 50
.tran to=166p maxsteps=500 rtol=1e-6 atol=1e-9
.measure near max v(b)
.measure far max v(z)
"""
    row = solve(deck, "-")
    assert row["stats"]["method"] == "radau6", row
    assert abs(row["results"]["near"]["value"]-.06443928602226) < 1e-9
    assert abs(row["results"]["far"]["value"]) < 1e-12


def dispersion():
    spec = dict(length_m=.04, r_per_m=12.5, l_per_m=250e-9, g_per_m=.005,
                c_per_m=100e-12, ohms=50, max_hz=1.5e9, max_error=.004, method="pi")
    poles = dict(conductor_poles=[(5e8, 250.)],
                 dielectric_poles=[(5e8, 250/(math.tau*5e8*2500))])
    model = rlgc(**spec, **poles)
    data = solve(model.subckt("wire") + "Xpair a b 0 wire\n.ac freq=1Meg\n",
                 "ports", "-", "--port", "a,0,50", "--port", "b,0,50",
                 "--linear", "191Meg", "1499Meg", "19")
    assert len(data["points"]) == 19
    for point in data["points"]:
        s = 1j*math.tau*point["hz"]
        h = cmath.exp(-.01 - 2e-10*s - .2*s/(s+math.tau*5e8))
        for i in range(2):
            for j in range(2):
                ref = h if i != j else 0.
                assert abs(complex(*point["s"][i][j]) - ref) < .002, point

    times = [540, 900, 1140, 1700, 2300]
    fixture = """Vstep src 0 pwl(0 0 100p 0 500p 2)
Rsrc src a 50
Xboard a b 0 cable
Rload b 0 50
"""
    probes = "".join(f".measure far{t} v(b) at={t}p\n" for t in times)
    deck = fixture + ".tran to=2400p maxstep=4p rtol=1e-5 method=bdf\n" + probes
    results = solve(model.subckt("cable") + deck, "-")["results"]
    for t in times:
        assert abs(results[f"far{t}"]["value"] - dispersed_ramp(t)) < .0005, results
    # In particular these are not the waveforms with the same DC loss only.
    plain = solve(rlgc(**spec).subckt("cable") + deck, "-")["results"]
    assert plain["far540"]["value"] - results["far540"]["value"] > .07

    if args.references:
        net = model.subckt("cable") + fixture
        tight = net + ".tran to=2.4n maxstep=.1p rtol=1e-7 atol=1e-10 method=bdf\n" + probes
        values = solve(tight, "-")["results"]
        requests = [Measure("v(b)", t/1000, values[f"far{t}"]["value"], 1e-5) for t in times]
        tools = reference_bins(parser, ("ngspice", "xyce"), args.bin, flag="--bin")
        for engine, exe in tools.items():
            ref = execute(engine, exe, net, requests, .1, stop_ns=2.4)["values"]
            error = max(abs(r.expected-x) for r, x in zip(requests, ref, strict=True))
            assert error < 1e-5, (engine, error, ref)
            print(f"{engine} worst finite-ladder difference {error*1e6:.3g} µV")


for invalid in (dict(conductor_poles=[(1e9, -1)]), dict(dielectric_poles=[(0, 1e-12)]),
                dict(method="split", conductor_poles=[(2e9, 1.)]), dict(min_sections=3),
                dict(max_sections=1), dict(mutual_g_per_m=-.001),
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

early_crosstalk()
dispersion()
