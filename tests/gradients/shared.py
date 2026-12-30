"""Audit a shared override against independent algebra and cold solves."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"python"))
from mirch import CaseError, study


def run(exe, *args, source="", ok=True):
    p = subprocess.run([exe, *args], input=source, capture_output=True, text=True, timeout=30)
    assert (p.returncode == 0) == ok, (args, p.stderr, p.stdout[:500])
    return json.loads(p.stdout)


def ac_grid(exe):
    # The same edit changes both R and C. At unit scale, d(omega*R*C)
    # is twice omega*R*C. The random source must stay fixed for all points.
    rc = """.param scale=1
.param lot='aunif(1,0.1)'
V1 a 0 ac {lot}
R1 a b '1k*scale'
C1 b 0 '1n*scale'
.measure gain v(b) mag
.measure lag v(b) phase
"""
    flags = ["sensitivity", "--json", "--wrt", "scale", "--seed", "7"]
    grid = ".ac dec 2 1k 1Meg"
    row = run(exe, *flags, "-", source=rc+grid)
    assert row["analysis"] == "sensitivity" and "results" not in row
    assert row["derivative_scope"]["method"] == "centered_rebind"
    assert row["stats"]["points"] == row["sweep"]["count"] == 7
    drive = run(exe, "--seed", "7", "-", source=rc+".ac freq=1k\n.measure drive v(a) mag")
    lot = drive["results"]["drive"]["value"]
    for point in row["sweep"]["points"]:
        hz = point["value"]
        single = run(exe, *flags, "-", source=rc+f".ac freq={hz:.17g}")
        assert point["results"] == single["results"]
        x = math.tau*hz*1e-6
        expected = {"gain": -lot*2*x*x/math.hypot(1,x)**3,
                    "lag": -math.degrees(2*x/(1+x*x))}
        for key, slope in expected.items():
            actual = point["results"][key]["derivatives"]["scale"]
            assert math.isclose(actual, slope, rel_tol=1e-7), (hz,key,actual,slope)
    via_host = run(exe, *flags, "--ac", "dec", "2", "1k", "1Meg", "-", source=rc+".ac freq=5k")
    assert via_host["sweep"] == row["sweep"]
    bad = run(exe, *flags, "-", source=rc+".ac lin 3 '1k*scale' 1Meg", ok=False)
    assert bad["error"]["code"] == "E_SENSITIVITY" and "changes the AC grid" in bad["error"]["message"]
    missing = run(exe,*flags,"-",source=rc+grid+"\n.measure undefined v(a,a) phase",ok=False)
    assert missing["status"] == "incomplete" and missing["solve"] == "ok"
    for point in missing["sweep"]["points"]:
        assert point["results"]["gain"]["status"] == "ok"
        assert point["results"]["undefined"] == {"unit":"deg","status":"undefined_phase"}

    # gm = 1mS * (scale/2). The 1 kOhm load gives -scale/2 at DC.
    # Each perturbation owns its bias, reused across all three frequencies.
    mos = """.param scale=1
Vdd rail 0 3
Vg in 0 'scale*.5 + .5' ac 1
Rd rail out 1k
Mx out in 0 0 nch w=1u l=1u
.model nch nmos (level=1 vto=.5 kp=1m lambda=0)
Cload out 0 1n
.ac lin 3 1k 1Meg
.measure inphase v(out) real
.measure quadrature v(out) imag
"""
    row = run(exe,*flags,"-",source=mos)
    assert row["stats"]["linearizations"] == 5
    assert row["stats"]["newton"] == row["sweep"]["points"][0]["newton"] > 0
    for point in row["sweep"]["points"]:
        y = -.5/(1+1j*math.tau*point["value"]*1e-6)
        for key, ref in (("inphase", y.real), ("quadrature", y.imag)):
            assert math.isclose(point["results"][key]["derivatives"]["scale"],ref,rel_tol=1e-8)

    # Only the outer negative perturbation lands exactly on resonance at
    # point two. The nominal circuit completes all three points.
    tank = """.param scale=1
I1 0 a ac 1
L1 a 0 1
C1 a 0 'scale + 0.00006103515625'
.ac lin 3 .07957747154594767 .238732414637843
.measure response v(a) imag
"""
    assert len(run(exe,"-",source=tank)["sweep"]["points"]) == 3
    bad = run(exe,*flags,"-",source=tank,ok=False)
    assert bad["status"] == bad["solve"] == "failed" and bad["error"]["code"] == "E_SINGULAR"
    assert "scale=0.99993896484375" in bad["error"]["message"]
    assert bad["sweep"]["failed_point"] == 2 and bad["stats"]["points"] == 1
    assert math.isclose(bad["sweep"]["failed_value"],1/math.tau)
    first, = bad["sweep"]["points"]
    slope = .5/(2-.5*(1+1/16384))**2
    assert math.isclose(first["results"]["response"]["derivatives"]["scale"],slope)

    # A study can select a temporary band for a scalar experiment. The
    # next ordinary solve must use the original scalar and lot.
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"test.cir"
        path.write_text(rc+".ac freq=5k")
        with study(path, mirch=exe, record=True) as base:
            design = base.seed(7)
            grid = design.ac("dec",2,"1k","1Meg").sensitivity("scale")
            initial = grid.ask()
            for (hz,answer), point in zip(initial.sweep("Hz"), via_host["sweep"]["points"], strict=True):
                assert hz == point["value"]
                assert answer.derivative("gain","scale","V") == point["results"]["gain"]["derivatives"]["scale"]
            assert design.ask().value("gain","V") > 0
            assert grid.ask().row["sweep"] == initial.row["sweep"]
        path.write_text(tank)
        with study(path, mirch=exe, record=True) as base:
            try:
                base.sensitivity("scale").ask()
            except CaseError as error:
                assert "E_SINGULAR" in str(error)
            else:
                raise AssertionError("expected a singular perturbation")
            assert len(list(base.ask().sweep("Hz"))) == 3


def transient_grid(exe):
    # In saturation the channel draws scale*125 uA times the square
    # of a unit ramp from 60 to 70 ps. The 40 ps RC convolves this
    # waveform with an exponential, then settles for 70 ps.
    deck = """.param scale=1
Vdd vdd 0 2
Vg in 0 pulse(0 1 50p 20p 20p 400p 1n)
.model nch nmos level=1 vto=.5 kp=1m lambda=0
M1 out in 0 0 nch w={1u*scale} l=1u
R1 vdd out 1k
Cl out 0 40f
.tran to=300p
.measure vo v(out) at=140p
"""
    flags = ["sensitivity", "--json", "--wrt", "scale", "-"]
    row = run(exe, *flags, source=deck)
    scope = row["derivative_scope"]
    assert row["method"] == "bdf" and scope["matched_steps"] == 4*scope["nominal_steps"]
    vo = row["results"]["vo"]
    ratio = 40/10
    remaining = 2*ratio - 2*ratio**2*(1-math.exp(-1/ratio))
    slope = -.125*(1-remaining*math.exp(-70/40))
    assert math.isclose(vo["derivatives"]["scale"], slope, rel_tol=2e-5), vo
    assert vo["value"] == run(exe, "--generic", "-", source=deck)["results"]["vo"]["value"]

    # Moving the strobe across the pulse start gives different one-sided
    # slopes. The shared grid must preserve the kink and the other answer.
    kink = run(exe, *flags, source=deck+".measure edge v(in) at='50p*scale'", ok=False)
    assert kink["results"]["edge"] == {"status":"inconsistent_parameter_slopes", "unit":"V"}
    assert kink["results"]["vo"] == vo

    # Changing the first corner disables replay from the first step.
    moving = deck.replace("50p", "'50p*scale'")
    row = run(exe, *flags, source=moving)
    assert row["derivative_scope"]["matched_steps"] == 0
    expected = slope + .125*remaining*math.exp(-70/40)*50/40
    assert math.isclose(row["results"]["vo"]["derivatives"]["scale"], expected, rel_tol=.001)

    # The outer negative arm shrinks the time constant by a factor of
    # 42.67. It must reject a nominal step and exhaust a nominal budget.
    stiff = deck.replace("40f", "'40f*(1+16000*(scale - 1))'")
    bad = run(exe, *flags, f'tran.maxsteps={scope["nominal_steps"]}', source=stiff, ok=False)
    assert bad["error"]["code"] == "E_STEPS" and "parameter stencil" in bad["error"]["message"]


def shared(exe):
    ac_grid(exe)
    transient_grid(exe)
    pair = """.param scale=1
V1 supply 0 1
R1 supply mid {1k/scale}
R2 mid 0 {2k/scale}
.op
.measure id i(V1)
.measure vm v(mid)
"""
    flags = ["sensitivity", "--json", "--wrt", "scale"]
    # Freeze the random drive across all perturbations. At unit scale,
    # the signed source current and its derivative are equal for each lot.
    random_pair = ".param lot='aunif(1,0.1)'\n" + pair.replace("supply 0 1", "supply 0 {lot}")
    currents = []
    for seed in ("7", "11", "7"):
        result = run(exe, *flags, "--seed", seed, "-", source=random_pair)["results"]["id"]
        assert math.isclose(result["value"], result["derivatives"]["scale"], rel_tol=1e-8)
        currents.append(result["value"])
    assert currents[0] == currents[2] != currents[1]
    # I(V1) = -scale/3000. Freezing just R2 leaves one third of the slope.
    for overrides, expected in [((), -1/3000), (("R2.r=2k",), -1/9000)]:
        row = run(exe, *flags, "-", *overrides, source=pair)
        assert math.isclose(row["results"]["id"]["derivatives"]["scale"], expected, rel_tol=1e-9)
        fields = row["derivative_scope"]["binding"]["field_derivatives"]
        assert set(fields) == ({"R1.value"} if overrides else {"R1.value", "R2.value"})
        assert math.isclose(fields["R1.value"], -1000, rel_tol=1e-9)
    direct = pair.replace("scale=1","scale=2000").replace("1k/scale","scale").replace("2k/scale","scale")
    row = run(exe, *flags, "-", source=direct)
    assert row["derivative_scope"]["method"] == "direct_adjoint"
    assert row["derivative_scope"]["forward_runs"] == 1 and row["reverse_factors"] == 1
    assert row["results"]["vm"]["derivatives"]["scale"] == 0
    assert math.isclose(row["results"]["id"]["derivatives"]["scale"], 1/8e6)
    # The same nominal pair with a shadowed path must lose this shortcut.
    row = run(exe, *flags, "-", "R2.r=2k", source=direct)
    assert row["derivative_scope"]["method"] == "centered_rebind"
    assert math.isclose(row["results"]["id"]["derivatives"]["scale"], 1/16e6)
    # One direct consumer and one indirect consumer of the same source.
    mixed = pair.replace("0 1\n","0 {scale}\n").replace("{1k/scale}","{1k*scale}").replace("{2k/scale}","2k")
    row = run(exe, *flags, "-", source=mixed)
    assert row["derivative_scope"]["method"] == "centered_rebind"
    assert math.isclose(row["results"]["id"]["derivatives"]["scale"], -2/9000)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"pair.cir"
        path.write_text(pair)
        rows = subprocess.run([exe, *flags, "--stream", "--reuse"], text=True, capture_output=True,
                              input=f'a "{path}" scale=2\nb - R1.r=1k R2.r=2k\nc -\n', timeout=30)
        before, bad, undo = map(json.loads, rows.stdout.splitlines())
        assert before["parameters"]["scale"] == 2 and undo["parameters"]["scale"] == 1
        assert bad["error"]["code"] == "E_SENSITIVITY" and "results" not in bad
        assert math.isclose(undo["results"]["id"]["derivatives"]["scale"], -1/3000, rel_tol=1e-9)
        # Mix a recorded direction with ordinary requests. A replacement
        # on disk cannot change a stencil or the following nominal solve.
        with study(path, mirch=exe, record=True) as base:
            q = base.sensitivity("scale")
            original = q.ask()
            path.write_text("unreadable as a deck")
            part = q.edit("R2.r","2k").ask()
            assert math.isclose(part.derivative("id","scale","A"), -1/9000, rel_tol=1e-8)
            assert q.ask().row["results"] == original.row["results"]
            assert math.isclose(base.ask().value("id","A"), -1/3000)
    for deck in (pair,direct):
        row = run(exe,*flags,"--no-compact-geometry","-", source=deck)
        assert "scale" in row["results"]["id"]["derivatives"]
    # A kink in a leaf can hide under an exactly constant observable.
    kink = pair.replace("{1k/scale}", "'1k*(1+abs(scale - 1))'").replace("i(V1)", "v(supply)")
    bad = run(exe, *flags, "-", source=kink, ok=False)
    assert bad["error"]["code"] == "E_SENSITIVITY" and "R1.value" in bad["error"]["message"], bad
    # A parameter in the model itself must reach the result, even when the
    # supplying device width is also active. Saturation gives I=-K Vov²/2.
    model = """.param scale=1
Vd d 0 1
Vg g 0 .8
.model n nmos level=1 vto='0.3 + 0.1*scale' kp=100u
M1 d g 0 0 n w='1u*scale' l=1u
.op
.measure id i(Vd)
"""
    row = run(exe, *flags, "-", source=model)
    expected = -50e-6*(.4**2 - 2*.4*.1)
    assert math.isclose(row["results"]["id"]["derivatives"]["scale"], expected, rel_tol=1e-8), row


def compact(exe):
    # A 0.0001 nm overlap lies between the nominal and the first
    # positive sample. The total shift exceeds a W-relative stencil by
    # more than 100 times. A gentle edit at another cut has the opposite risk.
    sliver = """.param scale=1
Vd d 0 1
Vg g 0 1
M1 d g 0 0 nd w='800n+100u*(scale - 1)' l=180n
.model nd.1 nmos level=54 version=4.8.3 wmin=500n wmax=1.5u lmin=100n lmax=300n vth0=.3
.model nd.2 nmos level=54 version=4.8.3 wmin=801n wmax=801.0001n lmin=100n lmax=300n vth0=.8
.op
.measure id i(Vd)
"""
    flags = ["sensitivity","--json","--wrt","scale","-"]
    witness = run(exe,"--generic","-","scale=1.0000100005",source=sliver,ok=False)
    assert witness["error"]["code"] == "E_BIN"
    bad = run(exe,*flags,source=sliver,ok=False)
    assert bad["error"]["code"] == "E_SENSITIVITY" and "overlapping" in bad["error"]["message"]
    gentle = sliver.replace("800n+100u","999.99n+1n").replace("wmax=1.5u","wmax=1u")
    gentle = gentle.replace("wmin=801n wmax=801.0001n","wmin=1u wmax=2u")
    assert run(exe,*flags,source=gentle)["results"]["id"]["derivatives"]["scale"] < 0

    # Bias both diffusion terminals away from ground. Their capacitive
    # currents respond to different area and sidewall coefficients.
    cards = """.model nd.1 nmos level=54 version=4.8.3 wmin=500n wmax=1u lmin=100n lmax=300n vth0=.3
+ cjd=3e-3 cjs=4e-3 cjswd=2e-9 cjsws=3e-9
.model nd.2 nmos level=54 version=4.8.3 wmin=1u wmax=2u lmin=100n lmax=300n vth0=.6
+ cjd=2e-3 cjs=3e-3 cjswd=2e-9 cjsws=3e-9
"""
    native = cards + """.param total=1.6u
.subckt cell d g s b total=1.6u fingers=2
.param width='total/fingers' area='width*150n' edge='2*(width+150n)'
M1 d g s b nd w=width l=180n m=fingers ad=area as=area pd=edge ps=edge
.ends
Vd d 0 1 ac 1
Vg g 0 1
Vs s 0 .1 ac 1
Xdut d g s 0 cell total={total}
.ac freq=1G
.measure id i(Vd) imag
.measure is i(Vs) imag
"""
    checked = """models fab from "bins.lib"
component Cell(d, g, s; total=1.6um, fingers=2) {
    param width = total/fingers
    param area = width * 150nm
    param edge = 2*(width + 150nm)
    fet = MOS(d=d, g=g, s=s, b=0, model=fab.nd, w=width, l=180nm, m=fingers,
              ad=area, as=area, pd=edge, ps=edge)
}
net d, g, s
source = V(d, 0, 1V, ac=1V)
drive = V(g, 0, 1V)
low = V(s, 0, 100mV, ac=1V)
dut = Cell(d=d, g=g, s=s)
bias = ac(freq=1GHz)
id = imag(bias.i(source.p))
is = imag(bias.i(low.p))
"""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path/"bins.lib").write_text(cards)
        mi = path/"cell.mi"
        mi.write_text(checked)
        flags = ["sensitivity", "--json", "--compact-geometry", "--wrt"]
        for total in (1.6, 2.4):
            native_row = run(exe, *flags, "total", "-", f"total={total}u", source=native)
            typed = run(exe, *flags, "dut.total", mi, f"dut.total={total}um")
            for row in [typed, native_row]:
                fields = row["derivative_scope"]["binding"]["field_derivatives"]
                actual = {k.rsplit(".", 1)[1]: x for k,x in fields.items()}
                expected = dict(w=.5, ad=75e-9, pd=1, ps=1)
                expected["as"] = 75e-9
                assert actual.keys() == expected.keys()
                assert all(math.isclose(actual[k],x,rel_tol=1e-8) for k,x in expected.items())
            # Expand the physical card independently, pin the exact model and
            # edit at a different radius from either differentiation stencil.
            def cold(width):
                model = "nd.1" if width < 2 else "nd.2"
                area, perimeter = width*.075, width+.3
                text = cards + f"""Vd d 0 1 ac 1
Vg g 0 1
Vs s 0 .1 ac 1
M1 d g s 0 {model} w={width/2}u l=180n m=2 ad={area}p as={area}p pd={perimeter}u ps={perimeter}u
.ac freq=1G
.measure id i(Vd) imag
.measure is i(Vs) imag
"""
                return run(exe, "--generic", "-", source=text)["results"]
            lo, hi = cold(total-.001), cold(total+.001)
            for key in ("id", "is"):
                ref = (hi[key]["value"] - lo[key]["value"])/2e-9
                assert ref < -25
                for row, name in [(typed, "dut.total"), (native_row, "total")]:
                    value = row["results"][key]["derivatives"][name]
                    assert math.isclose(value, ref, rel_tol=1e-6), (key, value, ref)
        refused = run(exe, "sensitivity", "--json", "--no-compact-geometry", "--wrt", "total",
                      "-", source=native, ok=False)
        assert refused["error"]["code"] == "E_SENSITIVITY" and "results" not in refused
        for args in [("total","-","total=2u"), ("dut.total",mi,"dut.total=2um")]:
            bad = run(exe, *flags, *args, source=native, ok=False)
            assert bad["error"]["code"] == "E_SENSITIVITY" and "results" not in bad
            assert "bin boundary" in bad["error"]["message"]
        pulse = checked.split("source = V")[0] + """source = V(d, 0, pwl(0s, 0.6V, 1ns, 0.6V, 2ns, 1V, 3ns, 1V))
drive = V(g, 0, 0V)
low = V(s, 0, 100mV)
dut = Cell(d=d, g=g, s=s)
bias = tran(stop=3ns, start=dc, maxstep=5ps)
charge = integral(bias.i(source.p))
"""
        transient = path/"charge.mi"
        transient.write_text(pulse)
        g = run(exe, *flags, "dut.total", transient)
        actual = g["results"]["charge"]["derivatives"]["dut.total"]
        # Freeze the integration method, since automatic dispatch may use
        # projected BDF for this driven terminal even on --generic.
        a, b = [run(exe, "--generic", transient, "tran.method=sdirk2",
                    f"dut.total={w}um")["results"]["charge"]["value"]
                for w in (1.599, 1.601)]
        assert actual < -1e-9 and math.isclose(actual, (b-a)/2e-9, rel_tol=1e-6)
        # m is continuous, nf is discrete. A zero physical area is on a
        # domain boundary, so do not take a logarithmic stencil there.
        linked = run(exe, *flags, "dut.fingers", mi)
        assert linked["derivative_scope"]["binding"]["field_derivatives"]["dut.fet.m"] == 1
        bad = run(exe, *flags, "dut.fet.ad", mi, "dut.fet.ad=0[um^2]", ok=False)
        assert bad["error"]["code"] == "E_SENSITIVITY", bad


if __name__ == "__main__":
    shared(sys.argv[1])
    if "--compact" in sys.argv:
        compact(sys.argv[1])
