"""Challenge channel synthesis with unseen frequencies, bias and nonlinear loads."""

import argparse
import cmath
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "python"), str(ROOT / "examples/python"), str(ROOT)]

from mirch.channel import fit_touchstone, rlgc
import channel as example

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("mirch", type=Path)
parser.add_argument("--report", action="store_true")
parser.add_argument("--references", action="store_true", help="compare the shunt in ngspice and Xyce")
parser.add_argument("--bin", type=Path, help="compare using this reference binary directory")
args = parser.parse_args()
EXE = args.mirch.absolute()


def refuse(reason, function, *args, **kwargs):
    try:
        function(*args, **kwargs)
    except ValueError as error:
        assert reason in str(error), error
    else:
        raise AssertionError(f"Did not reject {reason}")


def ports(deck, ohms, *grid):
    command = [EXE, "ports", "-"]
    for i, z in enumerate(ohms, 1):
        command.extend(["--port", f"n{i},0,{z}"])
    raw = subprocess.check_output([*command, *grid], input=deck + ".ac freq=1Meg\n",
                                  text=True, timeout=10)
    for point in json.loads(raw)["points"]:
        yield point["hz"], [[complex(*pair) for pair in row] for row in point["s"]]


def run(deck):
    raw = subprocess.check_output([EXE, "-"], input=deck, text=True, timeout=10)
    answer = json.loads(raw)
    assert answer["status"] == "ok", answer
    return {k: v["value"] for k, v in answer["results"].items()}


def write(path, frequencies, ohms, response):
    with path.open("w") as out:
        print("# Hz S RI R", *ohms, file=out)
        for f in frequencies:
            data = response(1j * math.tau * f)
            print(f, *(x for z in data for x in (z.real, z.imag)), file=out)


def delayed(path):
    example.fixture(path)
    options = dict(mirch=EXE, ohms=(50, 50), max_error=1e-10)
    delays = (5e-10, 5e-10)
    model = fit_touchstone(path, delays_s=delays, **options)
    assert abs(model.time_constants_s[0] - 100e-12) < 1e-23, model
    assert model.validation_error < 1e-13 and model.gain_bound <= 1 + 1e-12
    deck = model.subckt("cable") + "Xc n1 0 n2 0 cable\n"
    worst = 0.
    for f, s in ports(deck, model.ohms, "--linear", "5Meg", "19995Meg", "2000"):
        w = 1j*math.tau*f
        actual = cmath.exp(-w*1e-9) / (1 + w*1e-10)
        worst = max(worst, abs(s[0][0]), abs(s[1][1]),
                    abs(s[0][1]-actual), abs(s[1][0]-actual))
    assert worst < 1e-12, worst

    # A 2 V Thevenin drive launches a 1 V wave. Integrate the exponential
    # step over a finite ramp to predict the half crossing after its end.
    values = run(deck + """Vdrive d 0 pwl(0 0 .5n 0 .58n 2)
Rs d n1 50
Rl n2 0 50
.tran to=2n maxstep=2p rtol=1e-5
.measure early v(n2) at=1.499n
.measure half v(n2) rise=1 level=.5
.measure late v(n2) at=2n
""")
    scale = math.expm1(.8) / .8
    target = 1.5e-9 + 1e-10 * math.log(2*scale)
    assert abs(values["early"]) < 1e-12, values
    assert abs(values["half"] - target) < 5e-15, values
    assert abs(values["late"] - (1 - scale*math.exp(-5))) < 2e-5, values
    refuse("delay", fit_touchstone, path, delays_s=(0, -1e-9), **options)
    refuse("error", fit_touchstone, path, delays_s=(0, 0), time_constants_s=(), **options)
    refuse("identifier", model.subckt, "bad\n.end")
    return worst, values["half"] - target


def two_poles(path):
    # Two cascaded low-pass sections require residues of opposite signs.
    # A triangle inequality on their magnitudes would reject a passive fit.
    times = (1e-10, 25e-12)
    response = lambda s: 1 / ((1 + s*times[0]) * (1 + s*times[1]))
    write(path, [i*1e9 for i in range(31)], (50, 75), lambda s: (0, response(s), 0, 0))
    options = dict(mirch=EXE, ohms=(50, 75), delays_s=(0, 0), max_error=1e-10)
    model = fit_touchstone(path, time_constants_s=times, **options)
    deck = model.subckt("pair") + "Xpair n1 0 n2 0 pair\n"
    for f, s in ports(deck, model.ohms, "--freq", "3.7G"):
        assert abs(s[1][0] - response(1j*math.tau*f)) < 1e-13, s
        assert abs(s[0][1]) < 1e-13, s

    # Independent unequal, biased returns. A matched 1 V voltage wave
    # should become sqrt(75/50) V, even at the initial DC solve.
    values = run(model.subckt("pair") + """Vsrc d low 2
Vfirst low 0 .1
Vsecond ref 0 -.3
Rs d near 50
Xpair near low far ref pair
Rl far ref 75
.tran to=.1n
.measure bias v(far,ref) at=0
""")
    assert abs(values["bias"] - math.sqrt(1.5)) < 1e-10, values
    refuse("unresolved", fit_touchstone, path, time_constants_s=(1e-10,)*2, **options)
    refuse("reference", fit_touchstone, path, **dict(options, ohms=(50, 50)))


def crossing(path):
    # Two lanes. Flipping the sign of crosstalk would leave power unchanged.
    def response(s):
        h = .7 / (1 + s*50e-12)
        k = -.2 / (1 + s*50e-12)
        return (0, h, 0, k, h, 0, k, 0, 0, k, 0, h, k, 0, h, 0)

    write(path, [i*200e6 for i in range(51)], (50,), response)
    fit = fit_touchstone(path, mirch=EXE, ohms=(50,)*4, delays_s=(0,)*4, max_error=1e-10)
    values = run(fit.subckt("lanes") + """Vd d 0 pwl(0 0 .1n 2)
Rs d n1 50
Xlane n1 0 n2 0 n3 0 n4 0 lanes
Ra n2 0 50
Rb n3 0 50
Rc n4 0 50
.tran to=1n maxstep=5p
.measure active v(n2) at=1n
.measure victim v(n4) at=1n
""")
    assert abs(values["active"] - .7) < 1e-6 and abs(values["victim"] + .2) < 1e-6, values


def refusals(path):
    options = dict(mirch=EXE, ohms=(50, 50), delays_s=(0, 0), max_error=1e-10)
    write(path, range(5), (50,), lambda s: (.6, .6, .6, .6))
    refuse("E_TOUCHSTONE_PASSIVITY", fit_touchstone, path, **options)
    write(path, range(1, 8), (50,), lambda s: (0, 1, 1, 0))
    refuse("DC sample", fit_touchstone, path, **options)
    write(path, range(5), (50,), lambda s: (0, .5 if s.imag == math.tau else .6, 0, 0))
    refuse("withheld", fit_touchstone, path, **options)
    # The sampled data pass. The very same poles and residues give gain
    # above unity between 1 and 50 GHz. A sample-only check would miss it.
    def peak(s):
        return 2 / (1 + s*1e-11) - 2 / (1 + s*1e-10)
    assert abs(peak(1j*math.tau*5e9)) > 1.6
    write(path, (0, 1e8, 2e8, 1e9, 5e10, 1e11, 2e11), (50,),
          lambda s: (0, peak(s), 0, 0))
    refuse("certify passivity", fit_touchstone, path, time_constants_s=(1e-10, 1e-11), **options)


def shunt(path):
    # A single 4 pF shunt sees two matched 50 ohm terminations. Transmission
    # includes its RC pole. Reflection is the difference from a direct path.
    from bench.line.check import Measure, execute
    from bench.refpaths import reference_bins

    def response(s):
        h = 1 / (1 + s*100e-12)
        a, b = cmath.exp(-s*350e-12), cmath.exp(-s*650e-12)
        return ((h-1)*a*a, h*a*b, h*a*b, (h-1)*b*b)

    write(path, [i*50e6 for i in range(401)], (50,), response)
    fit = fit_touchstone(path, mirch=EXE, ohms=(50, 50), delays_s=(350e-12, 650e-12),
                         max_error=1e-10)
    original = Path(__file__).with_name("shunt.cir").read_text()
    physical = original.split(".tran")[0]
    drive = physical.split("T1 ")[0]
    fitted = fit.subckt("cable") + drive + "Xline a 0 b 0 cable\n"
    requests = [Measure(probe, t, 0., 1e-4) for probe in ("v(a)", "v(b)")
                for t in (.1, .56, 1.24, 1.51, 1.55, 1.72, 2.14, 2.24)]
    # The original 4 ns replay hits the native delayed-history resolution
    # limit in both models. Compare the first drive and reflection only.
    model = execute("mirch", EXE, fitted, requests, 0., stop_ns=2.3)["values"]
    assert abs(model[0] - .1*100/135) < 1e-8 and .6 < model[13] < .8, model
    engines = {"mirch": EXE}
    if args.references or args.bin:
        engines.update(reference_bins(parser, ("ngspice", "xyce"), args.bin, flag="--bin"))
    errors = {}
    for engine, exe in engines.items():
        true = execute(engine, exe.absolute(), physical, requests, .5, stop_ns=2.3)["values"]
        errors[engine] = max(abs(x-y) for x, y in zip(model, true))
        assert errors[engine] < 1e-4, (errors, model, true)
    return errors


def distributed():
    spec = dict(length_m=.1, r_per_m=50, l_per_m=250e-9, g_per_m=.001,
                c_per_m=100e-12, ohms=50, max_hz=1e9, max_error=.001)
    refuse("sections", rlgc, max_sections=1, **spec)
    refuse("siemens", rlgc, **dict(spec, g_per_m=-1e-5))
    # If R/L=G/C the loss and propagation generators commute. Through
    # amplitude is exactly exp(-sqrt(RG)) with whole-line R and G.
    for r, g in ((50, .02), (0, 0)):
        exact = rlgc(**dict(spec, r_per_m=r, g_per_m=g, max_sections=1, max_error=1e-12))
        values = run(exact.subckt("wire") + """V1 d 0 pwl(0 0 .10n 0 .20n 2)
Rs d n1 50
Rl n2 0 50
Xwire n1 n2 0 wire
.tran to=.8n
.measure half v(n2) at=650p
.measure after v(n2) at=799p
""")
        target = math.exp(-.1 * math.sqrt(r*g))
        assert abs(values["half"] - .5*target) < 1e-12, values
        assert abs(values["after"] - target) < 1e-12, values

    result = []
    for method in ("split", "pi"):
        line = rlgc(method=method, **spec)
        deck = line.subckt("wire") + "Xwire n1 n2 0 wire\n"
        # Independent front/back reflection series on a different grid.
        worst = 0.
        for f, s in ports(deck, (50, 50), "--linear", "3Meg", "999Meg", "61"):
            w = 1j * math.tau * f
            z, y = 5 + w*25e-9, .0001 + w*1e-11
            zc, h = cmath.sqrt(z/y), cmath.exp(-cmath.sqrt(z*y))
            rho = (zc - 50) / (zc + 50)
            r = rho*(1 - h*h)/(1 - (rho*h)**2)
            t = h*(1 - rho*rho)/(1 - (rho*h)**2)
            worst = max(worst, abs(s[0][0]-r), abs(s[1][1]-r), abs(s[1][0]-t), abs(s[0][1]-t))
        assert worst < .001, (line, worst)
        values = run(deck + """Vdrv d 0 pwl(0 0 .10n 0 .20n 2)
Rs d n1 50
Rl n2 0 50
.tran to=.8n maxstep=10p
.measure before v(n2) at=599p
.measure half v(n2) rise=1 level=.5
""")
        result.append((line.sections, worst, values["before"], values["half"]))
    assert result[0][0] < result[1][0] and abs(result[0][2]) < 1e-12 and result[1][2] > .01, result
    return result


with TemporaryDirectory() as folder:
    path = Path(folder) / "wire.s2p"
    step = delayed(path)
    two_poles(path)
    crossing(path.with_suffix(".s4p"))
    refusals(path)
    clamp = shunt(path)
    lines = distributed()
    early, late, _, matched = example.run(EXE)
    assert early["opening_v"] < -1 and late["opening_v"] > 1.5
    assert 0 < matched["opening_v"] < .3
    if args.report:
        print(dict(max_midpoint_error=step[0], half_error_s=step[1], split_and_pi=lines, clamp_error_v=clamp))
