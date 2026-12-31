"""Challenge channel synthesis with unseen frequencies, bias and nonlinear loads."""

import argparse
import cmath
import json
import math
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "python"), str(ROOT / "examples/python"), str(ROOT)]

from mirch.channel import fit_touchstone, rlgc
from mirch.line_fit import fit_uniform_line
import channel as example
import physical
from bench.line.check import Measure, execute
from bench.refpaths import reference_bins

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("mirch", type=Path)
parser.add_argument("--report", action="store_true")
parser.add_argument("--references", action="store_true", help="compare the clamps in ngspice and Xyce")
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


def vna(path):
    # An unknown intercept and one real pole, with matched port fixtures.
    frequencies = [i*10_000_000 for i in range(1, 101)]
    options = dict(mirch=EXE, ohms=(50, 50), delays_s=(200e-12, 300e-12), max_error=1e-10)

    def channel(s):
        h = .82 * cmath.exp(-s * 500e-12) / (1 + s*180e-12)
        return (0, h, h, 0)

    write(path, frequencies, (50,), channel)
    refuse("DC sample", fit_touchstone, path, **options)
    refuse("DC scattering", fit_touchstone, path, dc=((0, 1),), **options)
    refuse("coherent", fit_touchstone, path, dc=((.6, .6), (.6, .6)), **options)
    refuse("dc=", fit_touchstone, path, dc="approximate", **options)
    for policy in ("extrapolate", ((0, .82), (.82, 0))):
        fit = fit_touchstone(path, dc=policy, **options)
        assert fit.min_hz == 10e6 and fit.max_hz == 1e9
        assert fit.dc_source == ("extrapolated" if isinstance(policy, str) else "supplied")
        assert abs(fit.dc_s[1][0] - .82) < 1e-12 and fit.validation_error < 1e-12
        assert abs(fit.time_constants_s[0] - 180e-12) < 1e-22
        deck = fit.subckt("vna")
        assert f"DC {fit.dc_source}" in deck
        answer = run(deck + """Vsrc d 0 2
Rs d tx 50
Xline tx 0 rx 0 vna
Rl rx 0 50
.tran to=.1n
.measure bias v(rx) at=0
""")
        assert abs(answer["bias"] - .82) < 1e-11, answer

    # Changing just the first point must fail validation. An extrapolated
    # passivity violation can also hide below a completely passive VNA band.
    write(path, frequencies, (50,), lambda s: (0, .5, .5, 0) if s.imag < 1e8 else channel(s))
    refuse("withheld", fit_touchstone, path, dc="extrapolate", **options)
    options["delays_s"] = (0, 0)
    write(path, frequencies, (50,), lambda s: (0, 1.1/(1+s*10e-9), 0, 0))
    refuse("certify passivity", fit_touchstone, path, dc="extrapolate", **options)

    # A missing low corner is unidentifiable. Two passive continuations
    # both meet the measurement budget yet give different bias voltages.
    write(path, frequencies, (50,), lambda s: (0, .8, 0, 0))
    options["max_error"] = .002
    through = fit_touchstone(path, dc="extrapolate", time_constants_s=(), **options)
    block = fit_touchstone(path, dc=((0, 0), (0, 0)), time_constants_s=(10e-6,), **options)
    assert abs(through.dc_s[1][0] - .8) < 1e-12 and abs(block.dc_s[1][0]) < 1e-12


def compare_physical(fitted, physical, requests, step, stop):
    model = execute("mirch", EXE, fitted, requests, 0., stop_ns=stop)["values"]
    engines = {"mirch": EXE}
    if args.references or args.bin:
        engines.update(reference_bins(parser, ("ngspice", "xyce"), args.bin, flag="--bin"))
    errors = {}
    for engine, exe in engines.items():
        true = execute(engine, exe.absolute(), physical, requests, step, stop_ns=stop)["values"]
        errors[engine] = max(abs(x-y) for x, y in zip(model, true))
        assert errors[engine] < 1e-4, (errors, model, true)
    return model, errors


def resonance(path):
    # A series LC between two 50 ohm ports. With both ends matched this
    # becomes a damped series loop. The two-port itself is lossless.
    inductance, capacitance = 1e-7, 1e-12
    time = math.sqrt(inductance*capacitance)
    frequency = 1 / (math.tau*time)
    quality = time / (100*capacitance)

    def series(s):
        z = s*inductance + 1 / (s*capacitance)
        return (z / (z + 100), 100 / (z + 100), 100 / (z + 100), z / (z + 100))

    grid = [i*10_000_000 for i in range(1, 101)]
    write(path, grid, (50,), series)
    options = dict(mirch=EXE, ohms=(50, 50), delays_s=(0, 0), max_error=1e-10)
    fit = fit_touchstone(path, dc="extrapolate", resonance="fit", **options)
    assert abs(fit.resonance.frequency_hz/frequency - 1) < 1e-12
    assert abs(fit.resonance.quality_factor/quality - 1) < 1e-12
    assert abs(fit.dc_s[0][0] - 1) < 1e-12 and abs(fit.dc_s[1][0]) < 1e-12
    explicit = fit_touchstone(path, dc=((1, 0), (0, 1)),
                               resonance=(frequency, quality), **options)
    assert explicit.validation_error < 1e-12
    deck = fit.subckt("cable") + "Xc n1 0 n2 0 cable\n"
    worst = 0.
    for f, matrix in ports(deck, fit.ohms, "--linear", "5Meg", "1995Meg", "200"):
        reference = series(1j*math.tau*f)
        worst = max(worst, *(abs(z-reference[2*i+j]) for i, row in enumerate(matrix)
                             for j, z in enumerate(row)))
    assert worst < 1e-12, worst

    # Integrate the exact damped sinusoidal step over a 20 ps source ramp.
    values = run(deck + """V1 d 0 pwl(0 0 .1n 0 .12n 2)
Rs d n1 50
Rl n2 0 50
.tran to=2n maxstep=2p rtol=1e-5
.measure first v(n2) at=600p
.measure second v(n2) at=1.6n
""")
    decay = 100 / (2*inductance)
    omega = math.sqrt(1/time**2 - decay**2)
    pole = complex(-decay, omega)

    def target(t):
        ramp = 20e-12
        integral = (cmath.exp(pole*t) - cmath.exp(pole*(t-ramp))) / pole
        return 100 / (inductance*omega) * integral.imag / ramp

    error = max(abs(values["first"]-target(500e-12)), abs(values["second"]-target(1.5e-9)))
    assert error < 1e-5, values
    refuse("either", fit_touchstone, path, dc="extrapolate", resonance="fit",
           time_constants_s=(), **options)
    refuse("Q >", fit_touchstone, path, dc="extrapolate", resonance=(frequency, .5), **options)

    # Gain 1.25 at 505 MHz only under coherent excitation. Individual
    # column norms are below 0.9 there and all sampled matrices pass.
    def hidden(s):
        q = s / (math.tau * 505e6)
        h = .0055 / (1 + .01*q + q*q)
        return (.7, -h, h, .7)
    write(path, grid, (50,), hidden)
    refuse("gain exceeds", fit_touchstone, path, dc="extrapolate",
           resonance="fit", **options)

    # A gain peak away from the natural frequency. Even checking DC,
    # infinity and the exact resonance center would miss this one.
    def low(s):
        q = s / (math.tau * 1e9)
        return (0, .91 / (1 + q + q*q), 0, 0)
    write(path, (0, 1e8, 2e8, 1e9, 1.1e9, 1.2e9, 1.3e9), (50,), low)
    refuse("gain exceeds", fit_touchstone, path, resonance="fit", **options)
    # A 6 V source drives the receiver clamp into conduction. The physical
    # deck has no fitted elements and only the series L and C between ports.
    fixture = """Vsrc d 0 pwl(0 0 .1n 0 .12n 6)
Rs d n1 50
Rl n2 0 50
Dclamp n2 0 md
.model md d (is=1e-14)
"""
    physical = fixture + "L1 n1 tap 100n\nC1 tap n2 1p\n"
    probes = [Measure("v(n2)", t, 0., 1e-4) for t in (.26, .42, .6, .9, 1.2, 1.6, 1.9)]
    values, clamp = compare_physical(deck + fixture, physical, probes, .25, 2.)
    assert .64 < values[2] < .69 and values[5] < -.4, values
    return fit.resonance.frequency_hz, fit.resonance.quality_factor, worst, error, clamp


def measurement_ripple(path):
    # +80 ppm in one withheld sample raises coherent gain about 20 ppm
    # above unity. Report that point unchanged in the error budget.
    grid = [i*50e6 for i in range(21)]
    def noisy(s):
        gain = .99996 + (8e-5 if s.imag == math.tau*grid[1] else 0.)
        h = gain/(1+s*20e-12)
        return 0, h, h, 0

    write(path, grid, (50,), noisy)
    options = dict(mirch=EXE, ohms=(50, 50), delays_s=(0, 0), order=1, max_error=1e-4)
    refuse("E_TOUCHSTONE_PASSIVITY", fit_touchstone, path, **options)
    options.update(passivity_tol=3e-5)
    report = json.loads(subprocess.check_output([EXE, "channel", path, "--ohms", "50", "50",
                        "--passivity-tol", "3e-5", "--max-error", "1e-4", "--order", "1", "--json"]))
    assert report["samples_over_default"] == 1 and report["passivity_tol"] == 3e-5
    assert "samples over default 1" in report["subckt"]
    assert 7.9e-5 < report["validation_error"] < 8.1e-5
    refuse("withheld", fit_touchstone, path, **dict(options, max_error=6e-5))
    # Neither a measured nor an extrapolated active DC value is usable.
    def active(s):
        h = 1.000005/(1+s*20e-12)
        return 0, h, h, 0

    write(path, grid, (50,), active)
    refuse("DC scattering", fit_touchstone, path, **options)
    write(path, grid[1:], (50,), active)
    refuse("gain exceeds", fit_touchstone, path, dc="extrapolate", **options)


def mixed_modes(path):
    # Repeated real poles, distinct real poles and conjugate pairs can
    # share the same denominator without any pole matching or ordering.
    grid = [i*1e8 for i in range(121)]
    options = dict(mirch=EXE, ohms=(50, 50), delays_s=(0, 0), max_error=1e-10)

    def response(s):
        q = s * 40e-12
        h = .66 / ((1 + 2*q) * (1 + 1.2*q + q*q))
        return 0, h, h, 0

    write(path, grid, (50,), response)
    fit = fit_touchstone(path, order=3, **options)
    assert len(fit.state_times_s) == 3 and abs(fit.dc_s[1][0]-.66) < 1e-13
    deck = fit.subckt("link")
    # The CLI must emit the same circuit and preserve existing files,
    # even when the input itself is accidentally named as the output.
    args = [EXE, "--json", "channel", path.name, "--ohms", "50", "50", "--order", "3",
            "--max-error", "1e-10", "--name", "link"]
    include = path.with_name("board link.inc")
    output = subprocess.check_output([*args, "-o", include.name], cwd=path.parent, text=True)
    report = json.loads(output)
    assert include.read_text() == deck and report["state_times_s"] == list(fit.state_times_s)
    assert report["pins"] == ["p1", "n1", "p2", "n2"] and report["dc_source"] == "measured"
    original = path.read_bytes()
    refused = subprocess.run([*args, "-o", path.name], cwd=path.parent, text=True, capture_output=True)
    assert refused.returncode == 2 and path.read_bytes() == original
    row = json.loads(refused.stdout)
    assert row["status"] == "invalid" and row["solve"] == "not_run" and "subckt" not in row
    assert row["error"]["code"] == "E_CHANNEL" and row["error"]["message"] in refused.stderr
    worst = 0.
    for f, matrix in ports(deck + "Xc n1 0 n2 0 link\n", fit.ohms,
                           "--linear", "10Meg", "11.9G", "37"):
        ref = response(1j * math.tau*f)
        worst = max(worst, *(abs(z-ref[2*i+j]) for i, row in enumerate(matrix)
                             for j, z in enumerate(row)))
    assert worst < 1e-11, worst

    # A matched far end gives the CMOS driver a 50 ohm resistive load.
    # Realize H(s) independently by buffering one RC and one RLC section.
    drive = """Vdd rail 0 1.8
Vdata data 0 pwl(0 0 1n 0 1.08n 1.8 3n 1.8 3.08n 0)
.model nf nmos (level=1 vto=.45 kp=200u lambda=.04 cgs=30f cgd=5f)
.model pf pmos (level=1 vto=-.45 kp=100u lambda=.04 cgs=50f cgd=8f)
Mn launch data 0 0 nf w=50u l=180n
Mp launch data rail rail pf w=100u l=180n
Rs launch tx 35
.tran to=4n maxstep=2p rtol=1e-6
"""
    drive += "".join(f".measure a{i} v(rx) at={i}p\n" for i in range(1000, 3600, 77))
    model = run(drive + deck + "Xh tx 0 rx 0 link\nRload rx 0 50\n")
    actual = run(drive + """Rterm tx 0 50
Edrive s 0 tx 0 1
R1 s a 80
C1 a 0 1p
Escale b 0 a 0 .66
R2 b c 48
L2 c rx 1.6n
C2 rx 0 1p
""")
    error = max(abs(model[k]-v) for k, v in actual.items())
    assert error < 1e-6 and max(actual.values()) - min(actual.values()) > .4, (model, actual)
    refuse("order", fit_touchstone, path, order=17, **options)
    refuse("Choose", fit_touchstone, path, order=2, resonance="fit", **options)

    # An entrywise amplitude test is insufficient. All sampled gains pass but
    # the complex pair boosts a coherent drive near 505 MHz.
    def hidden(s):
        q = s / (math.tau * 505e6)
        h = .0055 / ((1 + .01*q + q*q) * (1 + .1*q))
        return .7, -h, h, .7

    write(path, [i*10e6 for i in range(101)], (50,), hidden)
    refuse("gain exceeds", fit_touchstone, path, order=3, **options)

    # All positive coefficients, yet two right-half-plane poles. Even a
    # global amplitude test on the imaginary axis would accept the data.
    def unstable(s):
        q = s * 40e-12
        h = .1/(1 + q + q*q + 2*q**3)
        return 0, h, h, 0

    write(path, grid, (50,), unstable)
    refuse("unstable", fit_touchstone, path, order=3, **options)
    output = path.with_name("bad.inc")
    refused = subprocess.run([*args, "-o", output], cwd=path.parent, text=True, capture_output=True)
    assert refused.returncode == 2 and "unstable" in refused.stderr and not output.exists()
    return worst, error


def passive_ladders(path):
    # Normalized chain matrix [A B; C D]/m at equal 50 ohm references.
    # For reciprocal two-ports the two transmission coefficients coincide.
    def scatter(a, b, c, d, m=1):
        total = a+b+c+d
        t = 2*m/total
        return (a+b-c-d)/total, t, t, (-a+b-c+d)/total

    def section(s):
        y = 50*s*5e-12
        return scatter(1+y, 1, y, 1)

    def ladder(s):
        # Square a section with 25 ohms series and 5 pF shunt.
        y = 50*s*5e-12
        a = 1+.5*y
        return scatter(a*a+.5*y, .5*(a+1), y*(a+1), 1+.5*y)

    def coupled(s):
        # Windings with 5 ohms series loss, then a shunt on the output.
        z, mutual, y = (5+s*1e-6)/50, s*.95e-6/50, 50*s*5e-12
        det = z*z-mutual*mutual
        return scatter(z+det*y, det, 1+z*y, z, mutual)

    options = dict(mirch=EXE, ohms=(50, 50), delays_s=(0, 0), max_error=1e-10,
                   dc="extrapolate")
    worst = []
    for order, response in enumerate((section, ladder, coupled), 1):
        grid = [10**(3+i/8) for i in range(49)]
        if order == 1:
            grid.insert(0, 0.)
        write(path, grid, (50,), response)
        fit = fit_touchstone(path, **options)
        assert fit.gain_bound <= 1 + 1e-12
        if order == 1:
            # The capacitor sees 50 ohms in parallel with 100 ohms.
            assert abs(fit.time_constants_s[0]-5e-12*100/3) < 1e-22
            explicit = fit_touchstone(path, order=1, **options)
            assert explicit.validation_error < 1e-12
            refuse("unresolved", fit_touchstone, path, order=2, **options)
        else:
            assert len(fit.state_times_s) == order
        deck = fit.subckt("model") + "Xc n1 0 n2 0 model\n"
        error = 0.
        for f, matrix in ports(deck, fit.ohms, "--linear", "3Meg", "997Meg", "64"):
            ref = response(1j*math.tau*f)
            error = max(error, *(abs(z-ref[2*i+j]) for i, row in enumerate(matrix)
                                 for j, z in enumerate(row)))
        assert error < 1e-11, (order, error)
        worst.append(error)
    # Order selection must not adapt to a corrupted held-out sample.
    write(path, grid, (50,), lambda s: (0, 0, 0, 0) if s.imag < 7e3 else coupled(s))
    refuse("withheld", fit_touchstone, path, **options)
    return worst


def automatic_order(path):
    options = dict(mirch=EXE, ohms=(50, 50), delays_s=(0, 0), max_error=.02,
                   dc="extrapolate")

    # Series 10 ohms, then a shunt inductor in series with a parallel RC.
    # The one-pole approximation is close in band but active at infinity.
    def shunt(s):
        y = 50/(1e-6*s + 1/(1/1.5 + 1e-9*s))
        t = 2/(2.2 + 1.2*y)
        return (.2-.8*y)*t/2, t, t, (.2-1.2*y)*t/2

    write(path, [1e5*10**(i/20) for i in range(61)], (50,), shunt)
    refuse("gain exceeds", fit_touchstone, path, order=1, **options)
    model = fit_touchstone(path, **options)
    assert len(model.state_times_s) == 2 and model.validation_error < 1e-12

    # 5 ohms series, 500 ohms shunt, a matched 150 ps flight, then
    # the reversed attenuator. Sum the internal reflection series.
    def cable(s):
        p = cmath.exp(-150e-12*s)
        r = .01/2.21
        t = (2/2.21)**2*p/(1-(r*p)**2)
        back = r*(1-t*p)
        return back, t, t, back

    grid = [1e6*5000**(i/50) for i in range(51)]
    write(path, grid, (50,), cable)
    refuse("withheld", fit_touchstone, path, order=3, **options)
    model = fit_touchstone(path, **options)
    assert model.fit_error < 1e-5 and model.validation_error < .003
    deck = model.subckt("link") + "Xc n1 0 n2 0 link\n"
    worst = 0.
    for f, matrix in ports(deck, model.ohms, "--linear", "2Meg", "4999Meg", "151"):
        ref = cable(1j*math.tau*f)
        worst = max(worst, *(abs(z-ref[2*i+j]) for i, row in enumerate(matrix)
                             for j, z in enumerate(row)))
    assert worst < .003, worst

    # Replace only the final withheld sample with order three's prediction.
    # An order search that peeked or retried here could wrongly succeed.
    low = fit_touchstone(path, order=3, **dict(options, max_error=.1))
    deck = low.subckt("link") + "Xc n1 0 n2 0 link\n"
    _, edge = next(ports(deck, low.ohms, "--freq", "5G"))
    altered = tuple(z for row in edge for z in row)
    write(path, grid, (50,), lambda s: altered if s.imag > math.tau*4.99e9 else cable(s))
    fit_touchstone(path, order=3, **options)
    refuse("withheld", fit_touchstone, path, **options)
    return worst


def anchored_endpoints(path):
    from mirch.channel import _narrow_model

    # A 2 pF shunt has unit reflection magnitude. Exercise endpoint
    # recovery directly since the ordinary one-pole fit can also pass.
    rows = []
    for f in (0., 1e9, 1.25e9, 1.5e9, 1.75e9, 2e9):
        q = 1j*math.tau*f*50*2e-12
        rows.append((f, ((1-q)/(1+q),)))
    _, error, bound, scale, ends = _narrow_model(rows, (1.,), .001, (50.,), .001)
    assert ends == ("anchor", "short") and error < 1e-12
    assert bound <= 1+1e-12 and scale == 1.

    # A 50 ohm resistor with 1 pF at each end. Even drives see just
    # the shunt, odd drives also see 25 ohms to virtual ground.
    def pi(s):
        q = 50*s*1e-12
        even, odd = (1-q)/(1+q), (-1-q)/(3+q)
        r, t = (even+odd)/2, (even-odd)/2
        return r, t, t, r

    grid = [i*1e6 for i in range(25)]
    write(path, grid, (50,), pi)
    options = dict(mirch=EXE, ohms=(50, 50), delays_s=(0, 0), max_error=1e-4)
    fit = fit_touchstone(path, **options)
    assert fit.fit_error < 1e-12 and fit.validation_error < 1e-12
    assert fit.gain_bound <= 1+1e-12 and fit.gain_scale == 1.
    assert max(abs(x-y) for x, y in zip(sum(fit.dc_s, ()), pi(0))) < 1e-15
    deck = fit.subckt("wire") + "Xfit n1 0 n2 0 wire\n"
    for f, row in ports(deck, fit.ohms, "--linear", "0.5Meg", "23.5Meg", "24"):
        assert max(abs(x-y) for x, y in zip(sum(row, []), pi(1j*math.tau*f))) < 1e-12
    write(path, grid, (50,), lambda s: (0,)*4 if s.imag == math.tau*grid[1] else pi(s))
    refuse("withheld", fit_touchstone, path, **options)


def narrow_sweeps(path):
    # Two quartz-like series arms with parallel feedthrough capacitance
    # and one shunt capacitor. Normalize the series Z and shunt Y by 50 Ω.
    def crystal(s):
        arm = 18 + .01*s + 1/(25.33e-15*s)
        z = 1/(1/arm + s*4.5e-12)/50
        y = s*33e-12*50
        a = 1 + z*y
        b = z*(1+a)
        t = 2/(2*a+b+y)
        r = (b-y)*t/2
        return r, t, t, r

    # Four coupled parallel tanks. In even and odd excitation the
    # central coupling capacitor sees zero or twice the inner voltage.
    def tanks(s):
        y = 1/2700 + s*10e-12 + 1/(s*2.533e-9)

        def mode(bridge):
            load = y + bridge
            admittance = y + 1/(1/load + 1/(s*.25e-12))
            return (1-50*admittance)/(1+50*admittance)

        even, odd = mode(0), mode(2*s*.22e-12)
        r, t = (even+odd)/2, (even-odd)/2
        return r, t, t, r

    options = dict(mirch=EXE, ohms=(50, 50), delays_s=(0, 0), max_error=1e-6)
    crystal_grid = [9.94e6+2e3*i for i in range(61)]
    tanks_grid = [910e6+1.5e6*i for i in range(121)]
    worst = []
    for grid, source, dc, start, stop in (
            (crystal_grid, crystal, "extrapolate", "9.9401Meg", "10.0599Meg"),
            (tanks_grid, tanks, ((-1, 0), (0, -1)), "910.2Meg", "1089.8Meg")):
        write(path, grid, (50,), source)
        fit = fit_touchstone(path, dc=dc, **options)
        assert fit.gain_bound <= 1+1e-12 and fit.validation_error < 1e-6
        if dc == "extrapolate":
            assert fit.endpoint_constraints == ("open", "short"), fit
            assert "DC open, infinite frequency short" in fit.subckt("test")
        else:
            assert fit.dc_s == dc and fit.gain_scale == 1., fit
        deck = fit.subckt("model") + "Xc n1 0 n2 0 model\n"
        error = 0.
        for f, matrix in ports(deck, fit.ohms, "--linear", start, stop, "600"):
            ref = source(1j*math.tau*f)
            error = max(error, *(abs(x-y) for x, y in zip(sum(matrix, []), ref)))
        assert error < 1e-6, error
        worst.append(error)

    # Changing only the lowest (held-out) frequency must be detected.
    write(path, crystal_grid, (50,), lambda s: (0,)*4 if s.imag < math.tau*9.941e6 else crystal(s))
    refuse("withheld", fit_touchstone, path, dc="extrapolate", **options)

    # Open at both ends of the frequency axis. Halfway between samples
    # the even excitation has gain 1.25 while either column stays below 1.
    def active(s):
        q = s/(math.tau*10.001e6)
        odd = (1+.05*q+q*q)/(1+.1*q+q*q)
        even = odd * (1+2.5e-5*q+q*q)/(1+1e-5*q+q*q)
        r, t = (even+odd)/2, (even-odd)/2
        return r, t, t, r

    r, t, _, _ = active(1j*math.tau*10.001e6)
    assert abs(r+t) > 1.24 and abs(r)**2 + abs(t)**2 < 1
    write(path, crystal_grid, (50,), active)
    for limit in (1e-6, .03):
        refuse("gain exceeds", fit_touchstone, path, dc="extrapolate",
               **dict(options, max_error=limit))
    write(path, [0., *crystal_grid], (50,), active)
    refuse("gain exceeds", fit_touchstone, path, **options)
    return worst


def reflection_modes(path):
    # Predict all entries directly from the full chain of normalized
    # series and shunt elements, independently of the modal decomposition.
    def cascade(series, shunts):
        a, b, c, d = 1, 0, 0, 1
        for z, y in zip(series, shunts, strict=True):
            b, d = a*z+b, c*z+d
            a, c = a+b*y, c+d*y
        t = 2/(a+b+c+d)
        r = (a+b-c-d)*t/2
        return r, t, t, r

    def crystal(s):
        arm = 21 + .01*s + 1/(25.33e-15*s)
        z = 1/(1/arm + s*3.3e-12)/50
        return cascade([z]*4, [s*v*50e-12 for v in (31, 51, 31, 0)])

    def tanks(s):
        coupling = [0] + [1/(s*v*50e-12) for v in (2.2, .35, .22, .21, .22, .35, 2.2)]
        loads = [50*(s*v*1e-12 + 1/4100 + 1/(s*11.5e-9)) for v in (0, 2, 2.1, 2.1, 2, 0)]
        return cascade(coupling, [50/8e6, *loads, 50/8e6])

    options = dict(mirch=EXE, ohms=(50, 50), delays_s=(0, 0), max_error=1e-6,
                   dc="extrapolate")
    crystal_grid = [9.99e6 + i*250 for i in range(161)]
    tanks_grid = [700e6 + i*10e6 for i in range(61)]
    worst = []
    for source, grid, order, dc in ((crystal, crystal_grid, 5, 1.),
                                    (tanks, tanks_grid, 7, (8e6-50)/(8e6+50))):
        write(path, grid, (50,), source)
        fit = fit_touchstone(path, **options)
        assert fit.reflection_modes and fit.gain_bound <= 1+1e-12, fit
        assert [len(mode.state_times_s) for mode in fit.reflection_modes] == [order]*2
        assert fit.validation_error < 1e-7 and 1-1e-7 <= fit.gain_scale <= 1
        assert abs(fit.dc_s[0][0] - dc*fit.gain_scale) < 1e-10
        assert abs(fit.dc_s[0][1]) < 1e-10
        deck = fit.subckt("model") + "Xc n1 0 n2 0 model\n"
        error = 0.
        for f, matrix in ports(deck, fit.ohms, "--linear", str(grid[0]+125),
                               str(grid[-1]-125), "600"):
            ref = source(1j*math.tau*f)
            error = max(error, *(abs(x-y) for x, y in zip(sum(matrix, []), ref)))
        assert error < 1e-7, error
        worst.append(error)

    # A passive attenuator on just one port destroys the symmetry.
    def unbalanced(s):
        r, t, _, _ = crystal(s)
        return r*.9999**2, .9999*t, .9999*t, r

    write(path, crystal_grid, (50,), unbalanced)
    asymmetric = fit_touchstone(path, **options)
    assert asymmetric.reflection_modes is None and asymmetric.state_space
    deck = asymmetric.subckt("model") + "Xc n1 0 n2 0 model\n"
    for f, matrix in ports(deck, asymmetric.ohms, "--linear", "9990125", "10029875", "160"):
        ref = unbalanced(1j*math.tau*f)
        assert max(abs(x-y) for x, y in zip(sum(matrix, []), ref)) < 1e-6
    write(path, crystal_grid, (50,), lambda s: (0,)*4 if s.imag < math.tau*9990100 else crystal(s))
    refuse("withheld", fit_touchstone, path, **options)
    return worst


def high_order(path):
    # Five unequal LC sections have ten independent storage elements.
    # Cascade normalized series/shunt chain matrices, then convert to S.
    def response(s):
        a, b, c, d = 1, 0, 0, 1
        for k in range(5):
            z, y = s*(.55+.1*k)*1e-9, s*(.5+.15*k)*1e-9
            b, d = a*z+b, c*z+d
            a, c = a+b*y, c+d*y
        t = 2/(a+b+c+d)
        return (a+b-c-d)*t/2, t, t, (b+d-c-a)*t/2

    grid = [1e6*1000**(i/120) for i in range(121)]
    options = dict(mirch=EXE, ohms=(50, 50), delays_s=(0, 0), max_error=1e-6,
                   dc="extrapolate")
    write(path, grid, (50,), response)
    fit = fit_touchstone(path, **options)
    assert len(fit.state_times_s) == 10 and fit.gain_bound <= 1 + 1e-12
    deck = fit.subckt("model") + "Xc n1 0 n2 0 model\n"
    worst = 0.
    for f, matrix in ports(deck, fit.ohms, "--linear", "2Meg", "999Meg", "151"):
        ref = response(1j*math.tau*f)
        worst = max(worst, *(abs(x-y) for x, y in zip(sum(matrix, []), ref)))
    assert worst < 1e-6, worst

    # All measured gains pass. A slight excess below the band can be
    # traded for a reported loss, but explicit fits must still refuse it.
    def write_gain(gain):
        write(path, grid, (50,), lambda s: (0, gain/(1+s*2e-9), gain/(1+s*2e-9), 0))

    write_gain(1+1e-8)
    refuse("gain exceeds", fit_touchstone, path, order=1, **options)
    fit = fit_touchstone(path, **options)
    assert 1-1e-7 <= fit.gain_scale < 1 and str(fit.gain_scale) in fit.subckt("model")
    assert fit.gain_bound <= 1+1e-12 and 0 < fit.dc_s[0][1] <= 1
    assert 1e-8 < fit.fit_error < 1e-7 and 1e-8 < fit.validation_error < 1e-7
    write_gain(1+1e-6)
    refuse("gain exceeds", fit_touchstone, path, **options)
    return worst


def diplexer(path):
    # Normalized chain matrices for the two arms of Quecto 05. Changing
    # the loss in the second arm and adding an RC section to the first
    # gives a second network with one more independent capacitor voltage.
    def response(s, extra):
        def arm(caps, l, r, tanks, lead=False):
            a, b, c, d = 1, 0, 0, 1
            sections = [(1/(s*x*50e-12), 50*(1/r + 1/(s*l*1e-9) + s*y*1e-12))
                        for x, y in zip(caps[:-1], tanks, strict=True)]
            sections.append((1/(s*caps[-1]*50e-12), 0))
            if lead:
                sections.insert(0, (1/(s*2e-12*50), 50/100))
            for z, y in sections:
                b, d = a*z+b, c*z+d
                a, c = a+b*y, c+d*y
            return 1/(a+b), (a-b)/(a+b), (c+d)/(a+b)

        x = arm((1.5, .8, .9, 1.8), 10, 250, (2, 2.3, 2.1), extra)
        y = arm((.8, .45, .5, .9), 5, 215 if extra else 200, (1, 1.15, 1.05))
        # For incident waves u and common voltage v, the outgoing
        # waves are p*v - q*u. Sum both arm currents to find v.
        p, q = (1, x[0], y[0]), (1, x[1], y[1])
        scale = 2/(1+x[2]+y[2])
        return tuple(scale*p[i]*p[j] - (q[i] if i == j else 0)
                     for i in range(3) for j in range(3))

    grid = [2e8+i*28e8/199 for i in range(200)]
    options = dict(mirch=EXE, ohms=(50,)*3, delays_s=(0,)*3, max_error=.02, dc="extrapolate")
    # Inspect rejected candidates separately from the public fit. Fourteen
    # poles meet the sampled budget but the limiting |S22| exceeds one.
    from mirch.channel import _candidate, _checked_error

    training = [(f, response(1j*math.tau*f, False)) for f in grid[1::2]]
    controls = {}
    for order in (12, 14):
        trial = _candidate(training, None, order)
        controls[order] = (_checked_error(training, trial, math.inf, "fit"), trial[0][4])
    assert controls[12][0] > .02 > controls[14][0] and controls[14][1] < -1, controls

    results = []
    for extra in (False, True):
        write(path, grid, (50,), lambda s: response(s, extra))
        if not extra:
            refuse("gain exceeds", fit_touchstone, path, order=14, **options)
            refuse("unresolved", fit_touchstone, path, order=16, **options)
        fit = fit_touchstone(path, **options)
        assert len(fit.state_times_s) == 15+extra and fit.gain_bound <= 1+1e-12
        assert fit.dc_source == "extrapolated" and fit.endpoint_constraints is None
        assert 1-1e-7 <= fit.gain_scale <= 1 and fit.validation_error < 2e-7
        # Every port is behind a series capacitor at DC.
        for i, row in enumerate(fit.dc_s):
            for j, value in enumerate(row):
                assert abs(value - (fit.gain_scale if i == j else 0)) < 1e-10
        deck = fit.subckt("05_split") + "Xc n1 0 n2 0 n3 0 05_split\n"
        worst = 0.
        for f, matrix in ports(deck, fit.ohms, "--linear", "200.5Meg", "2999.5Meg", "601"):
            ref = response(1j*math.tau*f, extra)
            worst = max(worst, *(abs(x-y) for x, y in zip(sum(matrix, []), ref, strict=True)))
        assert worst < 2e-7, worst
        results.append((fit.fit_error, fit.validation_error, fit.gain_scale, worst))

    # The lowest point was withheld. A passive replacement must still fail.
    write(path, grid, (50,), lambda s: (0,)*9 if s.imag < math.tau*2.01e8 else response(s, False))
    refuse("withheld", fit_touchstone, path, **options)
    return controls, results


def bus_energy(path):
    # All pairs satisfy |k|<1. In the common mode the inductor is
    # L(1+2k), which can be negative even with contractive samples.
    def mode(s, scale):
        z = (2+s*scale*2e-9)/50
        y = s*.75e-12*50
        a, b, c, d = 1, 0, 0, 1
        for _ in range(5):
            a, b, c, d = (1+z*y)*a+z*c, (1+z*y)*b+z*d, y*a+c, y*b+d
        t = 2/(a+b+c+d)
        return (a+b-c-d)*t/2, t, t, (d+b-c-a)*t/2

    def response(s):
        common, other = mode(s, 1+2*k), mode(s, 1-k)
        result = []
        for i in range(6):
            for j in range(6):
                a = 2*(i//3)+j//3
                result.append((common[a]-other[a])/3 + (other[a] if i%3 == j%3 else 0))
        return result

    for k in (.65, -.65):
        write(path, [1e7*400**(j/40) for j in range(41)], (50,), response)
        options = dict(mirch=EXE, ohms=(50,)*6, delays_s=(0,)*6, max_error=1e-8, dc="extrapolate")
        if k > 0:
            fit = fit_touchstone(path, **options)
            assert math.isclose(fit.repeated_ladder.bus.k[0][2], k)
        else:
            refuse("fit", fit_touchstone, path, **options)


def coupled_bus(path):
    # Permute three unequal lanes. There is a capacitive link only
    # between A and B, and negative magnetic coupling between B and C.
    lines = []
    for p in range(5):
        end = p == 4
        left = [f"x{i}_{p}" for i in range(3)] if p else ["n5", "n1", "n2"]
        right = ["n3", "n6", "n4"] if end else [f"x{i}_{p+1}" for i in range(3)]
        for i in range(3):
            key = f"{p}_{i}"
            lines.extend([f"R{key} {left[i]} r{key} {1.2+.3*i}",
                          f"L{key} r{key} {right[i]} {1.2+.2*i}n",
                          f"C{key} {right[i]} 0 {(.8+.1*i)*(.5 if end else 1)}p"])
        lines.extend([f"Kab{p} L{p}_0 L{p}_1 .38", f"Kbc{p} L{p}_1 L{p}_2 -.25",
                      f"Cm{p} {right[0]} {right[1]} {.09 if end else .18}p"])
    original = "\n".join([*lines, ""])
    options = dict(mirch=EXE, ohms=(55,)*6, delays_s=(0,)*6, max_error=1e-8, dc="extrapolate")
    points = list(ports(original, options["ohms"], "--band", "15Meg", "6G", "41"))

    def measure(corrupt=False):
        with path.open("w") as out:
            print("# Hz S RI R 55", file=out)
            for i, (f, data) in enumerate(points):
                row = [0]*36 if corrupt and i == 0 else sum(data, [])
                print(f, *(v for z in row for v in (z.real, z.imag)), file=out)

    measure()
    fit = fit_touchstone(path, **options)
    ladder = fit.repeated_ladder
    assert fit.gain_bound == 1 and ladder.sections == 5 and ladder.bus.last_shunt == .5
    assert ladder.ends == ((1, 2, 5), (6, 4, 3))
    assert math.isclose(ladder.bus.k[0][1], -.25) and math.isclose(ladder.bus.cm[0][2], .18e-12)
    assert abs(fit.dc_s[2][4]-110/(110+5*1.2)) < 1e-11 and abs(fit.dc_s[0][4]) < 1e-11
    deck = fit.subckt("model") + "Xc n1 0 n2 0 n3 0 n4 0 n5 0 n6 0 model\n"
    grid = "--linear", "19Meg", "5967Meg", "79"
    wanted, actual = ports(original, fit.ohms, *grid), ports(deck, fit.ohms, *grid)
    worst = max(abs(x-y) for (_, left), (_, right) in zip(wanted, actual, strict=True)
                for x, y in zip(sum(left, []), sum(right, [])))
    assert worst < 1e-10, worst

    drive = """Vdrive d 0 pwl(0 1.2 .2n 1.2 .3n 2.1 1n 2.1 1.1n 0)
Rs d n5 45
Rl n3 0 120
R1x n1 0 80
R2x n2 0 92
R4x n4 0 72
R6x n6 0 65
.tran to=2n maxstep=2p rtol=1e-5
.measure dc v(n3) at=0
.measure sample v(n3) at=.78n
.measure cross v(n6) at=1.4n
"""
    wanted, actual = run(original+drive), run(deck+drive)
    transient = max(abs(actual[key]-v) for key, v in wanted.items())
    assert abs(actual["dc"]-1.2*120/(45+6+120)) < 1e-12
    assert actual["cross"] < -.1 and transient < 5e-6, (wanted, actual)
    measure(corrupt=True)
    refuse("withheld", fit_touchstone, path, **options)
    return worst, transient


def dispersive_ladder(path):
    # Use a different circuit from the Foster expansion the fit emits.
    # Two RL arms and a resistor sit in parallel after the series RL.
    def reference(s):
        loss = 1/(1/1.5 + 1/(.6+s*.9e-9) + 1/(2.8+s*.18e-9))
        z = (.25+s*3.1e-9+loss)/45
        y = (1/80000+s*1.6e-12)*45
        a, b, c, d = 1, 0, 0, 1
        for _ in range(11):
            a, b, c, d = (1+z*y)*a+z*c, (1+z*y)*b+z*d, y*a+c, y*b+d
        t = 2/(a+b+c+d)
        return (a+b-c-d)*t/2, t, t, (d+b-c-a)*t/2

    write(path, [1e6*10**(i/36) for i in range(145)], (45,), reference)
    fit = fit_touchstone(path, mirch=EXE, ohms=(45,)*2, delays_s=(0,)*2,
                         max_error=1e-8, dc="extrapolate")
    assert fit.repeated_ladder.sections == 11 and fit.gain_bound == 1
    part, = fit.repeated_ladder.modes
    assert len(part.skin) == 2 and math.isclose(part.l, 3.1e-9)
    assert math.isclose(part.r, .25+1/(1/1.5+1/.6+1/2.8))
    assert math.isclose(part.r+sum(x.r for x in part.skin), .25+1.5)
    assert abs(fit.dc_s[1][0]-reference(0)[1]) < 1e-11
    deck = fit.subckt("model") + "Xc n1 0 n2 0 model\n"
    worst = 0.
    for f, data in ports(deck, fit.ohms, "--linear", "8Meg", "9993Meg", "91"):
        wanted = reference(1j*math.tau*f)
        worst = max(worst, *(abs(x-y) for x, y in zip(sum(data, []), wanted)))
    assert worst < 1e-10, worst
    return worst


def repeated_ladders(path):
    # Two physical lines, negative magnetic coupling, shunt losses and
    # ports ordered near B, far A, near A, far B. Hiding one mismatch
    # by fitting only common/differential diagonal blocks must fail.
    lines = []
    for k in range(6):
        x, y = (f"a{k}", f"b{k}") if k else ("n3", "n1")
        a, b = ("n2", "n4") if k == 5 else (f"a{k+1}", f"b{k+1}")
        lines.extend([f"Ra{k} {x} ra{k} 1.2", f"La{k} ra{k} {a} 1.4n",
                      f"Rb{k} {y} rb{k} 1.2", f"Lb{k} rb{k} {b} 1.4n",
                      f"K{k} La{k} Lb{k} -.22", f"Ca{k} {a} 0 1.1p",
                      f"Cb{k} {b} 0 1.1p", f"Cm{k} {a} {b} .17p",
                      f"Rga{k} {a} 0 4500", f"Rgb{k} {b} 0 4500"])
    original = "\n".join([*lines, ""])
    options = dict(mirch=EXE, ohms=(65,)*4, delays_s=(0,)*4,
                   max_error=1e-8, dc="extrapolate")

    def measure(deck, corrupt=False):
        points = list(ports(deck, options["ohms"], "--band", "10Meg", "8G", "65"))
        with path.open("w") as out:
            print("# Hz S RI R 65", file=out)
            for i, (f, data) in enumerate(points):
                row = [0]*len(data)**2 if corrupt and i == 0 else sum(data, [])
                print(f, *(v for z in row for v in (z.real, z.imag)), file=out)

    measure(original)
    fit = fit_touchstone(path, **options)
    ladder = fit.repeated_ladder
    assert ladder.sections == 6 and ladder.ends == ((1, 3), (4, 2))
    assert fit.gain_bound == 1 and max(fit.fit_error, fit.validation_error) < 1e-11
    # Orthogonal modes see L(1 ± k) and C or C + 2 Cm.
    for part, sign in zip(ladder.modes, (1, -1)):
        assert math.isclose(part.l, 1.4e-9*(1-.22*sign))
        assert math.isclose(part.c, 1.1e-12+(1-sign)*.17e-12)
        assert math.isclose(part.r, 1.2) and math.isclose(part.g, 1/4500)
    deck = fit.subckt("model") + "Xc n1 0 n2 0 n3 0 n4 0 model\n"
    grid = "--linear", "11Meg", "7993Meg", "107"
    wanted = ports(original, fit.ohms, *grid)
    actual = ports(deck, fit.ohms, *grid)
    error = max(abs(x-y) for (_, left), (_, right) in zip(wanted, actual, strict=True)
                for x, y in zip(sum(left, []), sum(right, [])))
    assert error < 1e-11, error

    drive = """Vind d 0 pwl(0 1.2 .2n 1.2 .3n 2.1 1n 2.1 1.1n 0)
Rs d n3 45
Rl n2 0 115
Rnear n1 0 80
Rfar n4 0 50
.tran to=2n maxstep=2p rtol=1e-5
.measure dc v(n2) at=0
.measure sample v(n2) at=.78n
.measure cross v(n4) at=1.4n
"""
    wanted, actual = run(original+drive), run(deck+drive)
    transient = max(abs(actual[key]-v) for key, v in wanted.items())
    assert transient < 5e-6 and actual["cross"] < -.05, (wanted, actual)
    measure(original, corrupt=True)
    refuse("withheld", fit_touchstone, path, **options)
    changed = original.replace("ra2 1.2", "ra2 2.5")
    measure(changed)
    asymmetric = fit_touchstone(path, **options)
    assert asymmetric.repeated_ladder is None and asymmetric.state_space
    deck = asymmetric.subckt("model") + "Xc n1 0 n2 0 n3 0 n4 0 model\n"
    wanted = ports(changed, asymmetric.ohms, *grid)
    actual = ports(deck, asymmetric.ohms, *grid)
    error_changed = max(abs(x-y) for (_, left), (_, right) in zip(wanted, actual, strict=True)
                        for x, y in zip(sum(left, []), sum(right, [])))
    assert error_changed < 1e-8, error_changed
    # A single line, reversed port order. At DC the seven resistors
    # are in series, so the two-port transmission is fixed independently.
    single = []
    for k in range(7):
        x = f"v{k}" if k else "n2"
        y = f"v{k+1}" if k < 6 else "n1"
        single.extend([f"R{k} {x} r{k} 1.5", f"L{k} r{k} {y} 3.2n", f"C{k} {y} 0 1.7p"])
    path = path.with_suffix(".s2p")
    options.update(ohms=(65, 65), delays_s=(0, 0))
    measure("\n".join([*single, ""]))
    fit = fit_touchstone(path, **options)
    assert fit.repeated_ladder.sections == 7 and fit.repeated_ladder.ends == ((2,), (1,))
    assert abs(fit.dc_s[1][0] - 130/(130+7*1.5)) < 1e-12
    assert fit.direct == (-1., 0., 0., 1.)
    return error, transient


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

    # Unequal references and distinct fixture delays on a resonant four-port.
    delays = (80e-12, 125e-12, 130e-12, 48e-12)
    ohms = (45, 50, 55, 60)

    def lanes(s):
        q = s/(math.tau*730e6)
        den = 1 + 1.2*q + q*q
        h, k = .61/den, -.12*q/den
        base = (0, h, 0, k, h, 0, k, 0, 0, k, 0, h, k, 0, h, 0)
        return [v * cmath.exp(-s*(delays[i//4]+delays[i%4])) for i, v in enumerate(base)]

    def loaded(s):
        # Include a repeated real pole and an unequal reference at each
        # terminal. Hold back the first measured point to test extrapolation.
        return [v/(1+100e-12*s)**2 for v in lanes(s)]

    for response, params in [(lanes, dict(resonance="fit")), (loaded, dict(order=4))]:
        write(path, [i*50e6 for i in range(1, 41)], ohms, response)
        model = fit_touchstone(path, mirch=EXE, ohms=ohms, delays_s=delays, dc="extrapolate",
                               max_error=1e-10, **params)
        deck = model.subckt("coupler") + "Xnet n1 0 n2 0 n3 0 n4 0 coupler\n"
        for f, row in ports(deck, ohms, "--linear", "25Meg", "1975Meg", "40"):
            ref = response(1j*math.tau*f)
            for i, data in enumerate(row):
                for j, value in enumerate(data):
                    assert abs(value-ref[4*i+j]) < 1e-12, (f, i, j, value)


def distributed_divider(path):
    # Two transmission lines meet at the input and a resistor bridges
    # their far ends. Each port has its own series loss. Even and odd
    # output excitations diagonalize the bridge. Invert I + (50+R)Y
    # in this basis to independently predict all nine S parameters.
    ohms = (50,)*3
    r, z0, td, bridge = 52.5, 69., 205e-12, 110.

    def divider(s):
        if not s:
            inv = (1/3,)*9
        else:
            y = r/(z0*cmath.sinh(s*td))
            c = y*cmath.cosh(s*td)
            a, d = 1+2*c, 1+c
            det = a*d - 2*y*y
            even, odd = a/det, 1/(d+2*r/bridge)
            through, refl, cross = y/det, (even+odd)/2, (even-odd)/2
            inv = (d/det, through, through, through, refl, cross, through, cross, refl)
        return tuple((1-100/r if i%4 == 0 else 0)+100*x/r for i, x in enumerate(inv))

    grid = [1e8*47**(i/100) for i in range(101)]
    write(path, grid, (50,), divider)
    dc = [divider(0)[i:i+3] for i in range(0, 9, 3)]
    options = dict(mirch=EXE, ohms=ohms, dc=dc, max_error=.02)
    fit = fit_touchstone(path, delays_s=(0,)*3, **options)
    assert fit.state_space and fit.state_space.damping > 0
    assert fit.gain_bound <= 1+1e-12 and fit.gain_scale == 1.
    assert max(abs(x-y) for x, y in zip(sum(fit.dc_s, ()), divider(0))) < 1e-12
    deck = fit.subckt("divider") + "Xc n1 0 n2 0 n3 0 divider\n"
    worst = 0.
    for f, matrix in ports(deck, ohms, "--linear", "101Meg", "4699Meg", "133"):
        ref = divider(1j*math.tau*f)
        worst = max(worst, *(abs(x-y) for x, y in zip(sum(matrix, []), ref)))
    assert worst < 1e-6, worst
    # Splitting the through delay equally between ports advances the
    # prompt input reflection. It cannot describe matched fixtures.
    refuse("matched fixtures", fit_touchstone, path, delays_s=(td/2,)*3, **options)
    return worst


def shared_states(path):
    # Unequal R-C-L arms meeting at a common hub. At each port eliminate
    # the matched source and arm node, then solve just the hub KCL.
    arms = [(13, 1.0e-12, 4.1e-9), (20, 1.5e-12, 6.3e-9),
            (28, 1.3e-12, 4.9e-9), (21, 1.9e-12, 5.3e-9)]

    def star(s):
        b = [1/(s*l+(50+r)*(1+s*s*l*c)) for r, c, l in arms]
        h = [x*(1+s*s*l*c) for x, (_, c, l) in zip(b, arms)]
        hub = 1/67 + s*2.3e-12 + sum(x*(1+(50+r)*s*c) for x, (r, c, _) in zip(b, arms))
        return tuple((1-100*h[i] if i == j else 0)+100*x*y/hub
                     for i, x in enumerate(b) for j, y in enumerate(b))

    grid = [i*25e6 for i in range(81)]
    options = dict(mirch=EXE, ohms=(50,)*4, delays_s=(0,)*4, max_error=1e-8)
    write(path, grid, (50,), star)
    fit = fit_touchstone(path, **options)
    # One state per independent L or C, shared across all four drives.
    assert fit.state_space and len(fit.state_space.a) == 9
    refuse("reserved for hierarchy", fit.subckt, "06.02_board")
    assert fit.gain_bound <= 1+1e-12 and fit.gain_scale == 1.
    assert max(abs(x-y) for x, y in zip(sum(fit.dc_s, ()), star(0))) < 1e-12
    deck = fit.subckt("star") + "Xc n1 0 n2 0 n3 0 n4 0 star\n"
    worst = 0.
    for f, matrix in ports(deck, fit.ohms, "--linear", "12.5Meg", "1987.5Meg", "80"):
        ref = star(1j*math.tau*f)
        worst = max(worst, *(abs(x-y) for x, y in zip(sum(matrix, []), ref)))
    assert worst < 1e-11, worst
    physical = "Rh hub 0 67\nCh hub 0 2.3p\n" + "".join(
        f"R{i} n{i} m{i} {r}\nC{i} m{i} 0 {c}\nL{i} m{i} hub {l}\n"
        for i, (r, c, l) in enumerate(arms, 1))
    drive = """Vd d 0 pwl(0 .3 .1n .3 .2n 1)
Rs d n1 41
R2load n2 0 75
R3load n3 0 42
R4load n4 0 60
.tran to=2n maxstep=2p rtol=1e-5
.measure bias v(n2) at=0
.measure edge v(n3) at=.35n
.measure tail v(n4) at=1.8n
"""
    target = run(physical+drive)
    result = run(deck+drive.replace("to=2n", "to=2n maxsteps=5000"))
    transient = max(abs(v-result[key]) for key, v in target.items())
    assert transient < 5e-6, (target, result)
    # The very first non-DC point is reserved. A passive replacement
    # must not influence the selection or trigger a second fit.
    write(path, grid, (50,), lambda s: (0,)*16 if 0 < s.imag < math.tau*40e6 else star(s))
    refuse("withheld", fit_touchstone, path, **options)

    # Challenge the storage certificate directly. A stable peak between
    # samples has gain 1.1 only for coherent drive. The other response
    # stays small everywhere on the axis despite a right-half-plane pole.
    from mirch._channel_loewner import identify
    from mirch._channel_storage import certify

    def peak(q):
        return .0055*q/(1+.01*q+q*q)

    for transfer in (peak, lambda q: .01/(1-2*q)):
        rows = [(f, (transfer(1j*f/512.5e6),)*4 + (0.,)*12) for f in grid[::2]]
        assert all(2*abs(row[0]) < 1 for _, row in rows)
        trial = identify(rows, 4, tuple(x.real for x in rows[0][1]))
        assert max(abs(x-y) for f, row in rows
                   for x, y in zip(row, trial.response(f))) < 1e-10
        refuse("certify passivity", certify, trial)
    return worst, transient


def rotating_mode(path):
    # One received wave. Its unit-gain input direction changes with frequency
    # because the last two inputs pass through an all-pass section.
    def rotating(s):
        q = s*200e-12
        h = .5*(1-q)/(1+q)
        return (.5, .5, h, -h) + (0,)*12

    ohms = (45, 50, 55, 60)
    options = dict(mirch=EXE, ohms=ohms, delays_s=(0,)*4, max_error=1e-10)
    grid = [i*10e6 for i in range(101)]
    write(path, grid, ohms, rotating)
    model = fit_touchstone(path, order=1, **options)
    assert model.gain_bound <= 1 + 1e-12 and model.validation_error < 1e-12

    # At 505 MHz even the strongest three-port submatrix has gain
    # 0.55*sqrt(3) < 1. Four simultaneous drives have gain 1.1.
    def hidden(s):
        q = s/(math.tau*505e6)
        h = .0055*q/(1 + .01*q + q*q)
        return (h,)*4 + (0,)*12

    write(path, grid, ohms, hidden)
    refuse("gain exceeds", fit_touchstone, path, order=2, **options)
    refuse("gain exceeds", fit_touchstone, path, **options)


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
    model, errors = compare_physical(fitted, physical, requests, .5, 2.3)
    assert abs(model[0] - .1*100/135) < 1e-8 and .6 < model[13] < .8, model
    return errors


def trace_response(s):
    # Independent geometric series of front and back reflections.
    z, y = 5 + s*25e-9, .0001 + s*1e-11
    zc, h = cmath.sqrt(z/y), cmath.exp(-cmath.sqrt(z*y))
    rho = (zc - 50) / (zc + 50)
    r = rho*(1 - h*h)/(1 - (rho*h)**2)
    t = h*(1 - rho*rho)/(1 - (rho*h)**2)
    return r, t, t, r


def identify_trace(path):
    # Ten complete phase turns and independent VNA perturbations. Keep
    # the DC reference exact and check a third, noise-free grid separately.
    rng = random.Random(6)

    def measured(s):
        row = trace_response(s)
        return [v+complex(rng.uniform(-1e-4, 1e-4), rng.uniform(-1e-4, 1e-4))
                for v in row] if s else row

    grid = [i*62.5e6 for i in range(321)]
    write(path, grid, (50,), measured)
    report = json.loads(subprocess.check_output([
        EXE, "channel", path, "--ohms", "50", "50", "--max-error", ".002",
        "--uniform-line", "1e-9", "--json"], text=True))
    assert report["pins"] == ["near", "far", "ref"]
    assert abs(report["flight_s"]-500e-12) < .1e-12
    assert report["fit_error"] <= .002 and report["validation_error"] <= .002
    deck = report["subckt"] + "Xwire n1 n2 0 channel\n"
    worst = 0.
    for f, matrix in ports(deck, (50, 50), "--linear", "7Meg", "19997Meg", "61"):
        ref = trace_response(1j*math.tau*f)
        worst = max(worst, *(abs(z-ref[2*i+j]) for i, row in enumerate(matrix)
                             for j, z in enumerate(row)))
    assert worst < .002, worst
    values = run(deck + """Vdrv d 0 pwl(0 0 100p 0 180p 2)
Rs d n1 50
Rl n2 0 50
.tran to=1.5n
.measure before v(n2) at=599p
.measure after v(n2) at=681p
""")
    assert abs(values["before"]) < 1e-10 and .94 < values["after"] < .96, values

    options = dict(mirch=EXE, ohms=(50, 50), max_error=.002)
    refuse("fitting grid", fit_uniform_line, path, max_flight_s=9e-9, **options)
    refuse("exceeds", fit_uniform_line, path, max_flight_s=400e-12, **options)
    # Move an interior *withheld* point. A retry must not learn from it.
    write(path, grid, (50,), lambda s: (0., .3, .3, 0.) if s.imag == math.tau*grid[19]
          else trace_response(s))
    refuse("withheld", fit_uniform_line, path, max_flight_s=1e-9, **options)
    return report["flight_s"], report["validation_error"], worst, values["after"]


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
            r, t, _, _ = trace_response(1j*math.tau*f)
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
    physical.check(path, EXE, write, ports, refuse, run)
    step = delayed(path)
    vna(path)
    ringing = resonance(path)
    modes = mixed_modes(path)
    measurement_ripple(path)
    passive = passive_ladders(path)
    edge = automatic_order(path)
    high = high_order(path)
    split = diplexer(path.with_suffix(".s3p"))
    symmetric = reflection_modes(path)
    anchored_endpoints(path)
    narrow = narrow_sweeps(path)
    two_poles(path)
    crossing(path.with_suffix(".s4p"))
    divider = distributed_divider(path.with_suffix(".s3p"))
    shared = shared_states(path.with_suffix(".s4p"))
    rotating_mode(path.with_suffix(".s4p"))
    repeated = repeated_ladders(path.with_suffix(".s4p"))
    skin = dispersive_ladder(path)
    bus = coupled_bus(path.with_suffix(".s6p"))
    bus_energy(path.with_suffix(".s6p"))
    refusals(path)
    clamp = shunt(path)
    trace = identify_trace(path)
    lines = distributed()
    early, late, _, matched = example.run(EXE)
    assert early["opening_v"] < -1 and late["opening_v"] > 1.5
    assert 0 < matched["opening_v"] < .3
    if args.report:
        print(dict(max_midpoint_error=step[0], half_error_s=step[1],
                   split_and_pi=lines, clamp_error_v=clamp, resonance=ringing, mixed_modes=modes,
                   trace=trace, passive=passive, edge=edge, high_order=high, narrow=narrow, repeated=repeated,
                   skin=skin, bus=bus, shared=shared, divider=divider,
                   symmetric=symmetric, diplexer=split))
