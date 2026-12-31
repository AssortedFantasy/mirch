"""Standalone migration, assumption visibility and fail-closed extraction."""
from dataclasses import asdict
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import tempfile
import sys
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "python"))
from mirch import CaseError, study
from examples.import_spice.sweep import sweep
from tools.import_spice import plan
from tools.import_spice.host import review_sweep


def run(binary, project, job=None, edits=()):
    command = subprocess.run([binary, "-", *edits], input=project.native(job), text=True, capture_output=True)
    if command.returncode != 0:
        raise AssertionError((project.native(job), command.stdout, command.stderr))
    return {key: row["value"] for key, row in json.loads(command.stdout)["results"].items()}


def refused(project):
    try:
        project.native()
    except ValueError:
        return
    raise AssertionError(asdict(project))


def couplings(binary):
    deck = """Open secondary
I1 0 p pwl(0 0 10u 1)
K12 l1 L2 900m
L1 p 0 10u
L2 out 0 40u
.tran to=12u
.measure sample v(out) at=5u
.end
"""
    # M = 18 uH, dI/dt = 100 kA/s. Reversing either sign flips the dot voltage.
    project = plan(deck)
    assert project.native("run") == project.native("J1")
    assert math.isclose(run(binary, project, "run")["sample"], 1.8)
    assert math.isclose(run(binary, plan(deck.replace("out 0", "0 out")))["sample"], -1.8)
    spice = deck.replace("to=12u", "10n 12u").replace("sample v", "tran sample find v")
    assert math.isclose(run(binary, plan(spice.replace("900m", "-.9")))["sample"], -1.8)
    assert math.isclose(run(binary, plan(spice.replace("900m", "0")))["sample"], 0, abs_tol=1e-12)
    for old, new in [("l1 L2", "l1 L1"), ("l1 L2", "l1 L3"), ("l1 L2", "I1 L2"),
                     ("900m", "900m extra"), ("900m", "1.001"), ("900m", "{missing}"),
                     ("900m", ".9\nK21 l2 L1 .8"), ("to=12u", "to=0"), ("at=5u", "at=13u"),
                     ("to=12u", "to=12u init=given"), ("sample v", "tran v"), ("v(out)", "v(l1)")]:
        refused(plan(deck.replace(old, new)))

    ac = """Local winding names in two transformers
.subckt pair p s params: factor=0.9
K12 l1 l2 {factor}
L1 p 0 10u
L2 s 0 40u
.ends pair
I1 0 a ac 1
I2 0 b ac 1
Xa a upper pair
Xb b lower pair factor=-0.75
.ac lin 1 100k 100k
.end
"""
    results = run(binary, plan(ac))
    assert math.isclose(results["node_upper_imag"], math.tau * 1e5 * 18e-6)
    assert math.isclose(results["node_lower_imag"], -math.tau * 1e5 * 15e-6)
    refused(plan(ac.replace("factor=0.9", "factor=-1.1")))
    refused(plan(ac.replace("l1 l2", "l1 l3").replace("I1 0", "L3 orphan 0 1u\nI1 0")))
    # A job alias must not guess among analyses or evaluate scripts.
    for source in (deck.replace(".end", ".op\n.end"), deck.replace(".end", ".control\nrun\n.endc\n.end")):
        p = subprocess.run([binary, "import", "-", "--emit", "run"], text=True, input=source,
                           capture_output=True, timeout=5)
        assert p.returncode == 1 and not p.stdout and "No deck emitted" in p.stderr, p


def standalone(binary):
    project = plan("""RC gain
V1 a 0 DC 0.3 AC 1 ; small signal
R1 a b 1kOhm
C1 b 0 1nF
.op
.print op v(b)
.ac lin 1 159154.943091895Hz 159154.943091895Hz
.end
""")
    assert project.status == "ready", project
    refused(project)  # Ambiguous without an explicit job.
    assert math.isclose(run(binary, project, "J1")["print_6_1"], .3)
    response = run(binary, project, "J2")
    assert math.isclose(response["node_b_real"], .5)
    assert math.isclose(response["node_b_imag"], -.5)

    project = plan("""Signed branches
I1 0 in 1mA
R1 in 0 1k
E1 v 0 in 0 2
G1 0 q v 0 1m
R2 q 0 1k
.op
.end
""")
    result = run(binary, project)
    assert math.isclose(result["node_q"], 2)
    assert math.isclose(result["node_v"], 2)

    source = """Integrator
Va a 0 pwl(0 0, ; linear ramp
+ 1us 1V)
R1 a 0 1k
.tran 1n 1u 0 1n
.meas tran load INTEG i(Va) from=0 to=1u
.meas tran hi MAX v(a)
.meas tran lo MIN v(a) from=500n
.end
"""
    project = plan(source)
    assert (project.statements[0].line, project.statements[0].end_line) == (2, 3)
    result = run(binary, project)
    assert math.isclose(result["load"], -5e-10)
    assert math.isclose(result["hi"], 1)
    assert math.isclose(result["lo"], .5)

    drive = (ROOT / "tests/four/drive.cir").read_text()
    project = plan(drive)
    assert any("harmonic 9" in warning for warning in project.warnings), project
    results = run(binary, project)
    for name in ("four.v(out)", "four.i(V1)"):
        assert math.isclose(results[name], 5, abs_tol=1e-5), results
    for replacement in ("1k v(typo)", "1k 5 v(out)", "1k v(out) V(OUT)", "1 v(out)", "1e20 v(out)"):
        refused(plan(drive.replace("1k v(out) i(V1)", replacement)))
    refused(plan(drive.replace(".end", ".tran 1u 2m\n.end")))
    two = plan(drive.replace(".end", ".four 1k v(mid)\n.meas tran hi MAX v(out)\n.end"))
    assert len(run(binary, two)) == 4

    scales = plan("title\nR1 a 0 1M\nC1 a 0 1F\n.tran 1n 1u\n.end")
    assert "0.001" in scales.native() and "1E-15" in scales.native(), scales
    assert "1E-18" in plan("scale\nI1 x 0 1A\nR1 x 0 1\n.op\n.end").native()
    for pf, result in sweep(binary):
        tau = pf * 1e-9
        x = 20e-9 / tau
        half = 100e-9 + tau * math.log(2 * math.expm1(x) / x)
        sample = 1 - math.exp(-(2e-6 - 100e-9) / tau) * math.expm1(x) / x
        assert math.isclose(result["sample"]["value"], sample, rel_tol=1e-6)
        if half <= 5e-6:
            assert math.isclose(result["half"]["value"], half, rel_tol=1e-6)
        else:
            assert result["half"]["status"] == "no_crossing_in_window"


def controlled(binary):
    source = """Current controlled signed gains
Vrail rail 0 1
Xone rail a b 0 pair
Xtwo rail c d 0 pair ratio=-3 trans=-2k
.subckt pair pos outi outv neg params: ratio=2 trans=1k
Fmirror outi neg VSENSE {ratio}
Hread outv neg Vsense {trans}
Vsense pos x 0
Rin x neg 1k
Rload outi neg 1k
.ends
.op
.end
"""
    result = run(binary, plan(source))
    # Each sense source carries +1 mA. F sinks from its first pin,
    # H imposes its positive voltage on the first pin.
    for node, volts in zip("abcd", (-2, 1, 3, -2), strict=True):
        assert math.isclose(result["node_" + node], volts), result
    for before, after in [
        ("VSENSE", "Vrail"), ("VSENSE", "E1"), ("VSENSE", "Xone.Vsense"),
        ("VSENSE", "POLY(1) Vsense"), ("Vsense {trans}", "Vsense 1k extra"),
        ("trans=-2k", "trans=20pF"), ("ratio=-3", "ratio=2kOhm"),
    ]:
        refused(plan(source.replace(before, after)))


def diode_temperature(binary):
    source = """Nominal temperature and room-temperature diode bias
Vtest in 0 .1
D1 in 0 clamp
.model clamp D (is=1e-14 tnom={reference})
.param reference=-273.14
.op
.end
"""
    # Check declared parameters, including a forward reference, both sides
    # of the IS(T) range and loss of a representable inverse thermal scale.
    for value, extra in (("-273.14", ""), ("-257", ""), ("150", "xti=10000"), ("27", "n=1e-307")):
        project = plan(source.replace("-273.14", value).replace("is=", extra + " is="))
        refused(project)
        model = next(r for r in project.statements if r.kind == "model")
        assert model.status == "blocked" and "27 °C" in model.detail, model
    # At -256 °C exp(shift) overflows but IS * exp(shift) remains finite.
    for temp in ("-250", "-256"):
        recipe = plan(source.replace("-273.14", temp)).native()
        subprocess.run([binary, "check", "-", "--json"], input=recipe, text=True,
                       capture_output=True, timeout=5, check=True)
    # No temperature dependence of IS. Even the coldest nominal temperature
    # above is legal, and the measured supply current obeys Shockley's law.
    flat = plan(source.replace("is=", "eg=0 xti=0 is="))
    thermal = 300.15 * 1.380649e-23 / 1.602176634e-19
    assert math.isclose(run(binary, flat)["branch_Vtest"], -1e-14 * math.expm1(.1 / thermal))


def macromodel(binary):
    source = """Private package and differential inputs
V1 a+ 0 2
V2 a- 0 1
X1 a+ a- out package
.subckt package 1in+ 1in- 1out
Xinner 1in+ 1in- 1out stage+_1
.subckt stage+_1 IN+ IN- y
.param scale=2
Eref mid 0 POLY(2) (IN+,0) (IN-,0) .25 {scale} -1
Gtest 0 tap POLY (1) mid 0 0 1m
Rtest tap 0 1k
Hsum y 0 POLY(2) Vsense (Vextra) -.25 1k -2k
Fsum 0 sink POLY(2) VSENSE Vextra 1m 2 -1
Rout sink 0 1k
Vsense tap sense 0
Rsense sense 0 1k
Vextra IN- probe 0
Rextra probe 0 1k
.ends
.ends package
.op
.end
"""
    # Gtest drives 3.25 mA into two equal resistors, so the sensors
    # carry 1.625 mA and 1 mA. Reverse only IN+ and IN- for the second run.
    for deck, sensor, extra in ((source, 1.625, 1), (source.replace("X1 a+ a-", "X1 a- a+"), .125, 2)):
        project = plan(deck.replace(".op", ".op\n.print op v(out) v(X1.Xinner.sink)"))
        result = list(run(binary, project).values())
        assert math.isclose(result[0], -.25 + sensor - 2*extra), result
        assert math.isclose(result[1], 1 + 2*sensor - extra), result
    for old, new in (("POLY(2)", "POLY(0)"), ("-1\nGtest", "-1 4\nGtest"),
                     ("Vextra 1m", "Vmissing 1m"), ("(IN-,0)", "(IN-,gnd)"),
                     ("(IN-,0)", "(IN-,0"), ("{scale}", "{unknown}"),
                     ("(Vextra)", "(X1.Vextra)"), ("(Vextra)", "(Vextra) 1k"),
                     ("X1 a+ a- out package", "X1 a+ a- out stage+_1"),
                     ("IN+ IN- y", "IN+ in+ y")):
        refused(plan(source.replace(old, new)))

    junctions = """Local models and forward references
.model pair NJF (vto=-1 beta=300u)
.subckt cell d g s params: beta0=300u
J1 d g s pair 2
D1 d s clamp
.model pair PJF (is=10f beta={beta0}
+ VTO=-1 level=1)
.model clamp D(is=10f)
.ends
Vp p 0 -3
Vq q 0 -3
Vn n 0 3
Xleft p 0 0 cell
Xright q 0 0 cell beta0=200u
Jn n 0 0 pair
.op
.end
"""
    # |Vds| > 1 V with Vgs = 0, so the saturation current is area*beta.
    dc = run(binary, plan(junctions))
    for name, amps in (("Vp", 600e-6), ("Vq", 400e-6), ("Vn", -300e-6)):
        assert math.isclose(dc["branch_" + name], amps, abs_tol=1e-12), dc
    for old, new in (("pair 2", "pair 0"), ("pair 2", "clamp 2"),
                     ("is=10f)", "is=10f rs=0)"), ("is=10f)", "is=10f IS=1f)"),
                     ("is=10f)", "is=0)"), ("is=10f)", "is=10f) extra"),
                     ("level=1", "level=2"), ("level=1", "fc=.96"),
                     ("{beta0}", "{missing}"), ("beta0=200u", "beta0=-1"),
                     ("D1 d s clamp", "D1 d s missing"), ("D1 d s clamp", "D1 d s pair"),
                     (".ends", ".model CLAMP D\n.ends")):
        refused(plan(junctions.replace(old, new)))
    capture = """Do not bind global refs to a caller's local card
.model d1 D(is=1f)
.subckt parent p
.model d1 D(is=1p)
X1 p child
.ends
.subckt child p
D1 p 0 d1
.ends
X0 a parent
Vx a 0 .1
.op
.end
"""
    refused(plan(capture))

    # Moving the definition inside its caller deliberately changes which
    # card applies. With Vgs = 0, Vds = 2 and Vto = -1, Id = beta.
    child = ".subckt child d\nJ1 d 0 0 pair\n.ends child"
    stage = """Lexical card
.model pair NJF(vto=-1 beta=100u)
.subckt parent d
.model pair NJF(vto=-1 beta=500u)
X1 d child
.ends parent
Xtop a parent
Vtest a 0 2
.op
.end
"""
    nested = stage.replace("X1 d child", child + "\nX1 d child")
    assert math.isclose(run(binary, plan(nested))["branch_Vtest"], -500e-6)
    external = stage.replace(".op", child + "\n.op")
    refused(plan(external))
    renamed = external.replace("pair NJF(vto=-1 beta=500u)", "private NJF(vto=-1 beta=500u)")
    assert math.isclose(run(binary, plan(renamed))["branch_Vtest"], -100e-6)
    # A sibling intermediary must not shadow the actual declaration.
    wrapper = ".subckt wrap d\n.model pair NJF\nX2 d child\n.ends wrap\nX1 d wrap"
    refused(plan(nested.replace("X1 d child", wrapper)))


def scopes(binary):
    base = Path(__file__).parent
    source = (base / "scoped.cir").read_text()
    project = plan(source)
    assert project.statements[7].scope == "subckt pair"
    assert "Xone in left 0 Pair top={base}" in project.native()
    assert ".param base=3E+3 rail=1" in project.native()
    for edit, expected in [((), (.25, .5, 1/3)), (("base=4k",), (.2, .5, 1/3)),
                           (("Xtwo.top=9k",), (.25, .1, 1/3)),
                           (("Xone.Xinner.bot=3k",), (.5, .5, 1/3))]:
        result = run(binary, project, edits=edit)
        for name, value in zip(("left", "right", "center"), expected, strict=True):
            assert math.isclose(result["node_" + name], value), (edit, result)
    for before, after in [
        ("base=3kOhm", "base=3pF"), ("base=3kOhm", "base=0"),
        ("base=3kOhm", "base={ln(rail)*3k}"), ("base=3kOhm", "base={alias} alias={base}"),
        ("base=3kOhm", "base=3k BaSe=4k"), ("base=3kOhm", "base=3k temper=27"),
        ("top={base}", "top={unknown}"), ("top={base}", "top={link}"),
        ("top={base}", "top=0"), ("top={base}", "top=1k TOP=2k"),
        ("top={base}", "link=2k"), ("top={base}", "m=3"),
        ("Xtwo", "xone"), ("Xtwo in right", "Xtwo right"),
        ("Xtwo in right 0 Pair", "Xtwo in right 0 missing"),
        ("pair p y n", "pair p P n"), ("pair p y n", "pair p y 0"),
        ("divider pull={link}", "pair top={link}"), ("Rhi", "Rlo"),
        (".ends pair", ".ends divider"), (".ends pair", ""),
        ("Rhi p", ".include library.inc\nRhi p"), ("Rhi p", ".op\nRhi p"),
        ("Rhi p", ".subckt inner x y\nRhi p"), ("Rhi p", "A1 p"),
        ("Rhi p", ".param pull=2k\nRhi p"), ("Rhi p", "Rhi p  global.nodes"),
    ]:
        edited = plan(source.replace(before, after))
        assert edited.status == "blocked", (before, after, edited)
        refused(edited)

    private = source.replace("Rlo tap n {bot}", "Rlo tap mid {bot}\nRtail mid n 1k")
    private = private.replace(".op", ".op\n.print op v(Xtwo.Xinner.mid)")
    assert math.isclose(run(binary, plan(private))["print_18_1"], 1/3)
    for path in ("Xtwo.Xinner.tap", "Xtwo.mid", "Xbad.Xinner.mid", "Xtwo.Xinner.0"):
        refused(plan(private.replace("Xtwo.Xinner.mid", path)))

    # An unbound child reference may resolve to the caller in ngspice,
    # but native free references always resolve to a global parameter.
    captured = source.replace("rail=1V", "rail=1V top=2k").replace("tap {pull}", "tap {top}")
    blocked = plan(captured)
    assert blocked.status == "blocked" and "capture" in blocked.statements[7].detail, blocked
    refused(blocked)


def global_nodes(binary):
    # Only the portless supply block drives the rails. The wrapper uses
    # an explicit positive rail and the leaf takes VSS implicitly.
    source = """Shared rails
Xsup supply
Xouter y vdd wrap
.subckt supply
V1 VDD 0 1.2
V2 vss 0 0.2
.ends
.subckt wrap out p
X1 p out inner
.ends
.subckt inner vDD y
Ra VDD y 3k
Rb y VSS 1k
.ends
.include rails.inc
.op
.end
"""
    rails = ".global vdd VSS\n+ 0 unused"
    nested = plan(source, includes={"rails.inc": rails})
    assert ".global vdd VSS 0 unused" in nested.native()
    flat = plan("""Divider
Vp VDD 0 1.2
Vn vss 0 .2
Ra VDD y 3k
Rb y vss 1k
.op
.end
""")
    result = run(binary, nested)
    expected = run(binary, flat)
    assert set(result) == {"node_VDD", "node_vss", "node_y"}
    assert math.isclose(result["node_y"], .45)
    for key, value in result.items():
        assert math.isclose(value, expected[key])
    source = source.replace(".include rails.inc", rails)
    observed = source.replace(".op", ".op\n.print op v(Vdd)")
    supply, = run(binary, plan(observed)).values()
    assert math.isclose(supply, 1.2)
    marked = source.lower().replace("vdd", "vdd!").replace("vss", "gnd!")
    result = run(binary, plan(marked))
    assert math.isclose(result["node_y"], .45) and math.isclose(result["node_gnd!"], .2)
    for name in ("Xsup.VDD", "Xouter.X1.VSS", "unused"):
        refused(plan(observed.replace("v(Vdd)", f"v({name})")))
    # ngspice takes VDD even when the explicit formal is wired to VSS.
    # Retain the constraint separately for every call to the same wrapper.
    crossed = plan(source.replace(".op", "Xbad z VSS wrap\n.op"))
    assert any("global vdd" in row.detail and row.status == "blocked" for row in crossed.statements)
    refused(crossed)
    for bad in (".global", ".global gnd", ".global Xsup.VDD"):
        refused(plan(source.replace(rails, bad)))
    refused(plan(source.replace("Ra VDD", ".global vdd\nRa VDD")))


def ground_formal(binary):
    # ngspice 47 fixes GND to 0 even with a 1.5 V actual pin. Native
    # would follow that rail and shift the divider from 2 V to 2.5 V.
    deck = """Reference pin
.subckt div p out GND ratio=2
Ra p out 1k
Rb out gNd {1k*ratio}
.ends
V1 src 0 3
Vref ref 0 1.5
X1 src mid 0 div
.op
.print op v(mid)
.end
"""
    outer = """.subckt wrap in out ret
Xinner in out ret div
.ends
X1 src mid 0 wrap"""
    nested = deck.replace("X1 src mid 0 div", outer)
    for source in (deck, nested, nested.replace("ret", "gnd")):
        value, = run(binary, plan(source)).values()
        assert math.isclose(value, 2)
        # Force both call sites through the same validated definition.
        target = "wrap" if "wrap" in source else "div"
        mismatch = plan(source.replace(".op", f"Xbad src other ref {target}\n.op"))
        bad = [r for r in mismatch.statements if r.status == "blocked"]
        assert len(bad) == 1 and "ground 0" in bad[0].detail and "ngspice" in bad[0].detail
        refused(mismatch)
    local = deck.replace("GND", "ret").replace("gNd", "ret").replace("mid 0", "mid ref")
    value, = run(binary, plan(local)).values()
    assert math.isclose(value, 2.5)
    for old, new in (("src 0 3", "src gnd 3"), ("mid 0 div", "mid gnd div"),
                     ("out GND", "out ret"), ("out GND", "out 0"), ("out GND", "gnd GND")):
        refused(plan(deck.replace(old, new)))


def unused_rails(binary):
    for formal, rail, binding, expected in [("GND", "0", "ground 0", -.006),
                                             ("VSS", "vss", "global vss", -.005)]:
        definitions = f""".global VSS
.subckt wrap p ret
X1 p ret inner
.ends
.subckt inner a {formal}
R1 a {formal} 1k
.ends
"""
        deck = f"""Unconnected wrapper
{definitions}V1 src 0 3
V2 vss 0 1
R1 src 0 1k
.op
.end
"""
        # At present only R1 draws current. Connecting the wrapper later
        # adds 3 mA to ground or 2 mA to VSS at 1 V.
        project = plan(deck)
        assert math.isclose(run(binary, project)["branch_V1"], -.003)
        for report in (project, plan(definitions, library=True)):
            assert report.status == "ready" and len(report.warnings) == 2
            assert any(".subckt wrap " in w and f"ret to {binding}" in w for w in report.warnings)
        emitted = subprocess.run([binary, "import", "--emit", "run", "-"], input=deck,
                                 capture_output=True, check=True, text=True, timeout=5)
        assert emitted.stdout == project.native() and all(w in emitted.stderr for w in project.warnings)
        wired = plan(deck.replace(".op", f"Xtop src {rail} wrap\n.op"))
        assert not wired.warnings and math.isclose(run(binary, wired)["branch_V1"], expected)
        refused(plan(deck.replace(".op", "Xtop src src wrap\n.op")))
        refused(plan(deck.replace("X1 p ret", "X1 p private")))


def pullup(binary):
    base = Path(__file__).parent
    # Both readings are on the exponential tail after the rail finishes
    # ramping. Its unknown initial amplitude and time origin cancel.
    for variant in ("", "-param", "-subckt", "-pair"):
        project = plan((base / f"pullup{variant}.cir").read_text())
        result = run(binary, project)
        duration = result["duration"] if variant == "-pair" else result["high"] - result["low"]
        assert math.isclose(duration, 2000 * 150e-12 * math.log(7/3), rel_tol=1e-9)
    edited = (base / "pullup-param.cir").read_text().replace("rp=2k", "rp=3k")
    result = run(binary, plan(edited))
    assert math.isclose(result["high"] - result["low"], 3000 * 150e-12 * math.log(7/3))


def parameterized(binary):
    source = """Refactor the drive, measurement and analysis together
.param high=3.3V trigger=.99V target=2.31V step=1n stop=3u delay=10n rise=1n
Vrail rail 0 pulse(0 {high} {delay} {rise} {rise} 10u 20u)
Rpull rail sda 2k
Cbus sda 0 150p
.tran {step} {stop}
.meas tran duration trig v(sda) val={trigger} rise=1 targ v(sda) val={target} rise=1
.end
"""
    project = plan(source)
    assert ".tran to={stop} maxstep={step}" in project.native()
    for high, target in [(3.3, 2.31), (4.2, 2.7)]:
        edits = (f"high={high}", f"target={target}")
        expected = 300e-9 * math.log((high - .99)/(high - target))
        assert math.isclose(run(binary, project, edits=edits)["duration"], expected)
    for before, after in [
        ("step=1n", "step=1u"), ("rise=1n", "rise=0"), ("rise=1n", "rise=1V"),
        ("high=3.3V", "high=33pF"), ("val={trigger}", "val={unknown}"),
        ("target=2.31V", "target=1mA"), ("pulse(0", "DC 3.3 pulse({high}"),
        ("{step} {stop}", "{step} {stop} 0 {unknown}"), ("stop=3u", "stop={step**1000}"),
    ]:
        refused(plan(source.replace(before, after)))


def arithmetic(binary):
    base = Path(__file__).parent
    trim = (base / "trim.cir").read_text()
    offset = (base / "offset.cir").read_text()
    assert "squares={(ratio-1)}" in plan(trim).native()
    assert "V_ref_in_A1" in plan(offset).native()  # Nominally zero, still editable.
    assert plan(trim.replace("{sheet / 2}", "sheet/2")).native() == plan(trim).native()
    refused(plan(trim.replace("{sheet / 2}", "sheet / 2")))
    assert plan(trim.replace("2k trim=200", "2k trim={100 + 100}")).status == "ready"
    # Freeze each imported deck once. A direct patch of the edited parameter
    # would leave stale dependent values, particularly in repeated instances.
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "import.cir"
        path.write_text(plan(trim).native())
        with study(path, mirch=Path(binary).resolve(), record=True) as design:
            for case, a, b in [
                (design, 1/5.2, 1/3.2), (design.edit("ratio", "4"), 1/7.2, 1/3.2),
                (design.edit("Xright.squares", "3"), 1/5.2, 1/7.2),
                (design.edit("sheet", "1k"), .5/2.7, .5/1.7), (design, 1/5.2, 1/3.2),
            ]:
                result = case.ask()
                assert math.isclose(result.value("first", "V"), a)
                assert math.isclose(result.value("second", "V"), b)
        path.write_text(plan(offset).native())
        with study(path, mirch=Path(binary).resolve(), record=True) as design:
            assert design.ask().value("readout", "V") == .75
            assert design.edit("top", "3k").ask().value("readout", "V") == 1
            try:
                design.edit("bottom", "0").ask()
            except CaseError as error:
                assert error.code == "E_PARAM" and error.solve == "not_run"
            else:
                raise AssertionError("zero denominator must fail before solving")
            assert math.isclose(design.edit("bias", "10").ask().value("readout", "V"), .78)
            assert design.ask().value("readout", "V") == .75

    for bad in ["sheet/(ratio-3)", "missing*2", "lower+1", "sin(sheet)", "sheet ^ 2",
                "1e308*2", "sheet 1", "1e + 3", "1.2.3", "2**3", "sheet/2)",
                "("*33+"sheet"+")"*33, "__import__('subprocess')"]:
        refused(plan(trim.replace("sheet / 2", bad)))
    refused(plan(trim.replace("ratio - 1", "squares + ratio")))
    refused(plan(trim.replace(".param sheet", ".param ignored sheet")))
    refused(plan(offset.replace("top / bottom", "top / 0")))

    def chain(prefix, last):
        return "\n".join(f".param {prefix}{i}={{{prefix}{i+1}+1}}" for i in range(last))

    # Local and global references share the depth guard even on a cache miss.
    long = f"""deep
{chain('g', 125)}
.param g125=1
.subckt cell p n
{chain('x', 125)}
.param x125={{g0+1}}
R1 p n {{x0}}
.ends
X1 a 0 cell
V1 a 0 1
.op
.end"""
    refused(plan(long))

    # Native arithmetic is explicit. A name containing '-' is still a name.
    native = """.param r=4 r-1=12
V1 p 0 1
R1 p tap {r-1}
R2 tap 0 {(r - 1)}
.op
.measure reading v(tap)
"""
    out = subprocess.run([binary, "-"], input=native, text=True, capture_output=True, check=True)
    assert math.isclose(json.loads(out.stdout)["results"]["reading"]["value"], .2)
    power = native.replace("r - 1", "2**3")
    out = subprocess.run([binary, "-"], input=power, text=True, capture_output=True, check=True)
    assert math.isclose(json.loads(out.stdout)["results"]["reading"]["value"], 8/(12+8))
    for expr in ("r/0", "unknown+1", "1e308*2", "2**", "1+2 junk", "a()", "1e-2k + 1M"):
        invalid = native.replace("r - 1", expr)
        out = subprocess.run([binary, "-"], input=invalid, text=True, capture_output=True)
        assert out.returncode and json.loads(out.stdout)["solve"] == "not_run", (expr, out)


def edges(binary):
    base = Path(__file__).parent
    separate = run(binary, plan((base / "second.cir").read_text()))
    assert math.isclose(separate["high"] - separate["low"], 2.4e-9)
    source = (base / "second-pair.cir").read_text()
    project = plan(source)
    assert project.jobs[0].requests == [5] and project.statements[3].end_line == 6
    assert ".measure duration trig v(x) rise=2 level=0.2 targ v(x) rise=2 level=0.8" in project.native()
    for edited, start, stop in [
        (source, 10.8, 13.2),
        (source.replace("rise=2", "RISE = 1"), 1.2, 1.8),
        (source.replace("0.8 rise=2", "0.8 rise=1"), 10.8, 1.8),
        (source.replace("0.2 rise=2", "0.2 fall=1"), 3.8, 13.2),
        (source.replace("v(x) val=0.2 rise=2", "i(Vsrc) val=-200u fall=2"), 10.8, 13.2),
    ]:
        result = run(binary, plan(edited))
        assert math.isclose(result["duration.trig"], start * 1e-9), result
        assert math.isclose(result["duration.targ"], stop * 1e-9), result
        assert math.isclose(result["duration"], (stop - start) * 1e-9), result
    missing = plan(source.replace("0.8 rise=2", "0.8 rise=3"))
    command = subprocess.run([binary, "-"], input=missing.native(), text=True, capture_output=True)
    assert command.returncode == 1
    result = json.loads(command.stdout)
    assert result["solve"] == "ok" and result["status"] == "incomplete", result
    assert result["results"]["duration.trig"]["status"] == "ok", result
    for key in ("duration.targ", "duration"):
        assert result["results"][key] == {"status": "no_crossing_in_window", "unit": "s"}, result
    # The reference pin is grounded only at the X call, and the sense
    # polarity can be reversed. Check both exposed and private nodes.
    nested = source.replace("Vsrc x 0", ".subckt ramp p n\nVsrc p n").replace(
        "R1 x 0 1k", "R1 p n 1k\n.ends ramp\nXdrive x 0 ramp")
    assert math.isclose(run(binary, plan(nested))["duration"], 2.4e-9)
    implicit = nested.replace("ramp p n", "ramp n").replace(" p n ", " X n ").replace(
        "Xdrive x 0 ramp", ".global x\nXdrive 0 ramp")
    assert math.isclose(run(binary, plan(implicit))["duration"], 2.4e-9)
    refused(plan(implicit.replace("2n 1 3n 1", "2n 0.2 3n 0")))
    tangent = nested.replace("2n 1 3n 1", "2n 0.2 3n 0")
    refused(plan(tangent))
    refused(plan(tangent.replace("Xdrive x 0", "Xdrive 0 x").replace("val=0.2", "val=-0.2")))
    private = tangent.replace("Vsrc p n", "Vsrc mid n").replace("R1 p n", "R1 mid n")
    refused(plan(private.replace("v(x)", "v(Xdrive.mid)")))
    wrapped = tangent.replace("Xdrive x 0 ramp", "Xdrive x 0 wrap\n.subckt wrap a b\nX1 a b ramp\n.ends")
    when = wrapped.split(".meas")[0] + ".meas tran low when v(x)=0.2 rise=1\n.end"
    # A 0.1 V bias shifts the tangent to 0.3 V. The single-ended
    # probe cannot compare its threshold directly to source arguments.
    biased = when.replace("Xdrive x 0", "Vbias ref 0 0.1\nXdrive x ref").replace("=0.2", "=0.3")
    for deck in (wrapped, when, biased, when.replace("v(x)=0.2", "v(x,0)=0.3")):
        partial = plan(deck)
        assert partial.status == "partial", partial
        refused(partial)
    for before, after, side in [
        ("rise=2", "rise=0", "TRIG"), ("rise=2", "rise=-1", "TRIG"),
        ("rise=2", "rise=LAST", "TRIG"), ("rise=2", "cross=2", "TRIG"),
        ("val=0.2", "val=0.2 td=2n", "TRIG"), ("val=0.2", "val=0.2 rise=1", "TRIG"),
        ("val=0.8", "val=0.8 from=1n", "TARG"), ("val=0.8", "", "TARG"),
        ("targ v(x)", "targ v(x,0)", "TARG"), ("targ v(x)", "targ v(missing)", "TARG"),
        ("targ", "targ targ", "TARG"), ("val=0.8 rise=2", "val=0.8", "TARG"),
        # A tangent at 2 ns can count as an arrival before a later clean rise.
        ("2n 1 3n 1", "2n 0.2 3n 0", "TRIG"),
    ]:
        edited = plan(source.replace(before, after))
        assert edited.status == "partial" and side in edited.statements[3].detail, edited
        refused(edited)


def gain(binary):
    text = """Differential voltage gain and shared offsets
Vpos p 0 DC 1 ac 2 sin(1V 1V 1kHz)
Vneg n 0 .4
A1 %vd(p, n) %vd(out, n) amp
A2 %v p second AMP
.model Amp gain(in_offset = .1 gain=-2
+ out_offset=4)
R1 out 0 1000
R2 second 0 1k
.op
.ac lin 1 1k 1k
.tran 1u 1m
.meas tran high find v(out,n) at=250u
.end
"""
    project = plan(text)
    dc = run(binary, project, "J1")
    assert math.isclose(dc["node_out"], 3) and math.isclose(dc["node_second"], 1.8), dc
    assert not any("ref_" in k.lower() for k in dc)
    ac = run(binary, project, "J2")
    assert math.isclose(ac["node_out_real"], -4) and ac["node_out_imag"] == 0, ac
    assert math.isclose(run(binary, project, "J3")["high"], .6, abs_tol=1e-5)
    for before, after in [
        ("gain=-2", "gain=false"), ("gain=-2", "gain=-2 gain=9"),
        ("gain=-2", "gain=-2 noise_voltage=1n"),
        ("A1 %vd(p, n)", "A1 %i p"), ("A1 %vd(p, n)", "A1 p n"),
        ("A1 %vd(p, n)", "A1 null"), (".op", ".model amp gain(gain=99)\n.op"),
        ("A2", "a1"), ("A2", "A3 ref_in_a2 third amp\nA2"),
        ("R1 out", "R1 ref_out_a1"), ("R1 out", "E_gain_a1 z 0 p 0 3\nR1 out"),
        ("R1 out", "V_ref_in_a1 z 0 1\nR1 out"),
        ("DC 1", "DC 2"), ("1kHz)", "0)"), ("1kHz)", "1k 0 0 45)"),
        ("in_offset", "mystery"), ("v(out,n)", "v(ref_out_a1)"),
    ]:
        edited = plan(text.replace(before, after))
        assert edited.status != "ready", (before, after)
        refused(edited)


def host(binary):
    data = b"""Source sweep
I1 0 x 0 ac 1m
R1 x 0 2k
.dc I1 1m -1m -0.5m
.print dc v(x)
.control
alter R1=1
shell unwanted
write none.raw all
.endc
.end
"""
    external = {5: "Read node_x in V", 6: "Keep the original 2 kOhm load for this study."}
    digest = sha256(data).hexdigest()

    def reviewed(source, **kwargs):
        return review_sweep(source, expected_sha256=sha256(source).hexdigest(),
                            external=external, **kwargs)

    def refused_review(source, **options):
        try:
            review_sweep(source, **options)
        except ValueError:
            return
        raise AssertionError(source)

    with patch("builtins.open", side_effect=AssertionError), patch("io.open", side_effect=AssertionError), \
            patch("subprocess.Popen", side_effect=AssertionError), patch("os.system", side_effect=AssertionError):
        dc = reviewed(data)
        assert dc.inventory.status == "blocked" and dc.external == external
        refused(dc.inventory)
        assert "alter" not in dc.native and "shell" not in dc.native
        refused_review(data.replace(b"2k", b"3k"), expected_sha256=digest, external=external)
        for moves in ({}, {5:"print"}, {5:"print",6:" "}, {**external, 7:"extra"}):
            refused_review(data, expected_sha256=digest, external=moves)
        refused_review(data, expected_sha256=digest, external=external, max_points=4)
        for before, after in [
            (b"R1 x 0 2k", b".include unsafe"), (b".endc", b".endc hidden"),
            (b".endc", b".control"), (b"alter", b".control\nalter"),
            (b".endc", b".endc\n.include missing"), (b"I1 0 x 0 ac 1m", b"I1 0 x sin(0 1 1k)"),
            (b".dc I1", b".dc I2"), (b"-0.5m", b"-0.3m"), (b"-0.5m", b"-1e-100"),
            (b"-0.5m", b"0.5m"), (b"2k", b"{{unknown}}"), (b"-0.5m", b"-0.5m I2 0 1 1"),
            (b".dc I1 1m -1m -0.5m", b".ac dec 5 1 9"),
            (b".dc I1 1m -1m -0.5m", b".ac lin 2 1 1.00000000000000001"),
        ]:
            changed = data.replace(before, after)
            refused_review(changed, expected_sha256=sha256(changed).hexdigest(), external=external)

    # Keep the caller's sweep independent of a similarly named component value.
    scoped = b"""Caller frequency
.param import_hz=1k
V1 in 0 AC 1
.global in
Xload out 0 divider
.subckt divider y n
Rhi in y {import_hz}
Rlo y n 1k
.ends
.ac lin 3 1 3
.end
"""
    grid = review_sweep(scoped, expected_sha256=sha256(scoped).hexdigest(), external={})
    assert grid.parameter != "import_hz"
    out = subprocess.run([binary, "-", grid.edits()[-1]], input=grid.native,
                         text=True, capture_output=True, check=True)
    assert json.loads(out.stdout)["results"]["node_out_real"]["value"] == .5

    assert dc.points == (1e-3, .5e-3, 0, -.5e-3, -1e-3)
    for edit, expected in zip(dc.edits(), (2, 1, 0, -1, -2), strict=True):
        out = subprocess.run([binary, "-", edit], input=dc.native, text=True,
                             capture_output=True, check=True)
        assert json.loads(out.stdout)["results"]["node_x"]["value"] == expected
    for mode, points in [(b"lin 3 2 4", (2,3,4)), (b"dec 1 1k 100k", (1e3,1e4,1e5)),
                         (b"oct 2 4 8", (4,math.sqrt(32),8))]:
        ac = reviewed(data.replace(b".dc I1 1m -1m -0.5m", b".ac " + mode))
        assert ac.points == points and ac.unit == "Hz"
        out = subprocess.run([binary, "-", ac.edits()[-1]], input=ac.native, text=True,
                             capture_output=True, check=True)
        assert json.loads(out.stdout)["results"]["node_x_real"]["value"] == 2


def libraries(binary):
    pair = """* An untitled package
.subckt pkg 1in+ 1in- 1out
.include core.lib
X1 1in+ 1in- 1out branch
.ends
"""
    part = """.subckt branch IN+ IN- out
E1 out 0 POLY(2) (IN+,0)
+ (IN-,0) .1 1 -2
.ends
"""
    experiment = """Small signal
V1 x 0 2 AC 1
V2 y 0 .25
X1 x y z pkg
.include "pkg.lib"
.op
.ac lin 1 1k 1k
.end
"""
    bindings = {"pkg.lib": pair, "core.lib": part.replace("\n", "\r\n")}
    with patch("builtins.open", side_effect=AssertionError), patch("io.open", side_effect=AssertionError), \
            patch("subprocess.Popen", side_effect=AssertionError), patch("os.system", side_effect=AssertionError):
        package = plan(pair, includes={"core.lib": part})
        assert package.library and not package.jobs and package.status == "ready"
        assert ".include" not in package.native() and package.native().endswith(".ends pkg\n")
        assert plan(part, library=True).native("LIB") in package.native()
        assert plan(".model q PJF", library=True).native() == ".model q PJF\n"
        project = plan(experiment, includes=bindings)
        row = next(r for r in project.statements if r.kind == "device" and r.source == "core.lib")
        assert (row.line, row.end_line) == (2, 3) and "+ (IN-,0)" in row.text
        assert project.status == "ready" and package.native() in project.native("J1")
        refused(plan(pair))
        refused(plan(part, library=False))
        refused(plan(experiment, library=True, includes=bindings))
        refused(plan(experiment, includes={**bindings, "typo": part}))
        refused(plan(experiment, includes={"pkg.lib": pair}))
        refused(plan(experiment, includes={"pkg.lib": ".include pkg.lib"}))
        for extra in (".include private", ".end", ".control\nshell secret\n.endc", ".op",
                      ".print op v(x)", ".ends", ".subckt broken p", ".include core.lib"):
            refused(plan(experiment, includes={**bindings, "core.lib": part + extra}))
        # The file boundary itself matters, even if the combined text
        # looks balanced after a caller closes an included definition.
        refused(plan(experiment, includes={"pkg.lib": pair.replace("core.lib", "core.lib\n.ends"),
                                          "core.lib": part.replace(".ends", "")}))
        inert = plan(experiment.replace('.include "pkg.lib"', '.control\n.inc pkg.lib\n.endc'), includes=bindings)
        assert not any(s.source for s in inert.statements)
        refused(inert)

    assert math.isclose(run(binary, project, "J1")["node_z"], 1.6)
    assert run(binary, project, "J2")["node_z_real"] == 1
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        (root / "pkg.lib").write_text(pair)
        (root / "selected.lib").write_text(part)
        (root / "core.lib").write_text(".control\nquit\n.endc")
        cmd = [str(Path(binary).resolve()), "import", "pkg.lib", "--emit", "LIB"]
        missing = subprocess.run(cmd, cwd=root, text=True, capture_output=True)
        assert missing.returncode == 1 and not missing.stdout and "--include" in missing.stderr
        cmd += ["--include", "core.lib=selected.lib"]
        got = subprocess.run(cmd, cwd=root, text=True, capture_output=True, check=True)
        assert got.stdout == package.native()
        assert subprocess.run(cmd + cmd[-2:], cwd=root, capture_output=True).returncode == 2


def inert():
    source = """Inherited
.include nested/models.lib
V1 in 0 1
R1 in 0 1k
.tran 1n 1u
.control
repeat 10
alter R1=2k
run
plot v(in)
wrdata results.dat v(in)
shell example-command
end
.endc
.end
"""
    with patch("builtins.open", side_effect=AssertionError), patch("io.open", side_effect=AssertionError), \
            patch("subprocess.Popen", side_effect=AssertionError), patch("os.system", side_effect=AssertionError):
        project = plan(source)
        refused(project)
    assert project.status == "blocked"
    assert len(project.jobs) == 1 and project.jobs[0].native is None
    assert project.statements[0].kind == "dependency"
    lines = [row.line for row in project.statements if row.scope == "control"]
    assert lines == list(range(6, 15)), lines
    for mode in (["--emit", "J1"], ["--json"], []):
        cmd = [sys.executable, "-m", "tools.import_spice", "-", *mode]
        p = subprocess.run(cmd, cwd=ROOT, text=True, input=source, capture_output=True)
        assert p.returncode == 1, p
        if "--emit" in mode:
            assert not p.stdout and "No deck emitted" in p.stderr, p
        elif "--json" in mode:
            assert asdict(project) == json.loads(p.stdout)
        else:
            assert "wrdata" in p.stdout and "unopened" in p.stdout

    partial = plan("Title\nV1 in 0 1\nR1 in 0 1k\n.tran 1n 2u\n.print tran v(in)\n.end")
    assert partial.status == "partial" and partial.jobs[0].requests == [5]
    assert partial.statements[3].status == "unhandled"
    refused(partial)
    for card in [
        ".control\nrun\n.endc", ".lib model tt", ".op\n.op", ".tran 1n 1u uic",
        ".model x nmos", ".options reltol=1e-5", "X1 a 0 stage", ".dc Vin 0 1 .1",
        ".meas tran t WHEN v(missing)=1 RISE=1", ".measure tran peak MAX v(a) extra",
        ".tran 1n 1u\n.meas tran t WHEN v(a)=1 CROSS=LAST",
        ".ac dec 10 1 1.5Meg", ".end\n.include other", "R2 a 0 1k junk", "R2 a 0 1e1000",
        "V2 b 0 pulse(0 1 0 1n 1n 1u 2u 5)", "V2 b 0 pulse(0 1 0 0 0 1u 2u)",
        "V2 b 0 DC 0.5 PWL(0 0 1u 1)", "V2 b 0 ac 1 90", "R1 a 0 1k",
        ".tran 1n 1u\n.print tran v(a)", ".save v(a)", "C2 a 0 1F ic=0",
        "R2 a 0 {x}", "R2 a 0 1mystery", "R2 a 0 1k\x00", ".end\nV2 b 0 4",
        ".meas tran y FIND v(a) AT=1u\n.meas tran Y FIND v(a) AT=1u",
    ]:
        setup = "" if card.startswith((".tran", ".ac", ".dc", ".op")) else ".tran 1n 2u\n"
        deck = "Title\nV1 a 0 1\nR1 a 0 1k\n" + setup + card + "\n.end\n"
        project = plan(deck)
        assert project.status != "ready" and all(j.native is None for j in project.jobs), card
        refused(project)


def sweep_points(binary, source, edits=()):
    project = plan(source, strip_control=True)
    recipe = project.native()
    p = subprocess.run([binary, "-", *edits], input=recipe, text=True, capture_output=True,
                       timeout=10, check=True)
    row = json.loads(p.stdout)
    assert row["status"] == "ok", (recipe, row)
    return row["sweep"]["points"]


def dc_sweeps(binary):
    source = """Supply grid
.dc Vin 0 1 .1
Vin rail 0 1
Itrim 0 out 0
Rhi rail out 1k
Rlo out 0 1k
.control
alter Rhi=4k
run
.endc
.end
"""
    # Only the caller changes the load. Every sweep retains the source grid.
    for top in (1000, 4000, 10000):
        points = sweep_points(binary, source, [f"Rhi.r={top}"])
        for k, point in zip(range(11), points, strict=True):
            assert math.isclose(point["value"], k/10)
            assert math.isclose(point["results"]["node_out"]["value"], k/10*1000/(1000+top))
    double = source.replace(".1\n", ".5 Itrim 1mA -1mA -.5mA\n.print dc v(out)\n")
    points = sweep_points(binary, double)
    coords = [(v, i) for i in (.001, .0005, 0, -.0005, -.001) for v in (0, .5, 1)]
    for point, (volts, amps) in zip(points, coords, strict=True):
        assert (point["value"], point["outer_value"]) == (volts, amps)
        assert math.isclose(point["results"]["print_3_1"]["value"], (volts+1000*amps)/2)
    for axis in ("Vin 0 1 .3", "Vin 0 1 .1 vIN 0 1 1", "Vin 0 1 .001 Itrim 0 1 .01",
                 "Rhi 0 1 .1", "Vin 0 1 .1 Itrim 1m 0 .1m", "Vin 1e16 10000000000000002 1"):
        refused(plan(source.replace("Vin 0 1 .1", axis), strip_control=True))
    # Grouping a DC expression and an AC magnitude must not classify the
    # source as a transient waveform. Both grid axes override nominal bias.
    formulas = double.replace("Vin rail 0 1", ".param v0=2\nVin rail 0 {(v0+1)*2} ac {v0+1}").replace(
        "Itrim 0 out 0", "Itrim 0 out dc {v0*1m}")
    assert "{((v0+1)*2)}" in plan(formulas, strip_control=True).native()
    assert sweep_points(binary, formulas) == points
    for wave in ("sin(0 1 1k)", "pulse(0 1) ac 1", "pwl(0 0 1u 1)"):
        refused(plan(source.replace("rail 0 1", "rail 0 " + wave), strip_control=True))


def ac_sweeps(binary):
    source = """RC filter
Vin p 0 ac 1
R1 p out 1k
C1 out 0 1u
.ac dec 2 10 1kHz
.end
"""
    for sweep, grid in [("dec 2 10 1kHz", [10**(1+k/2) for k in range(5)]),
                        ("oct 2 1 4", [2**(k/2) for k in range(5)]),
                        ("lin 3 100 200", [100,150,200])]:
        points = sweep_points(binary, source.replace("dec 2 10 1kHz", sweep))
        for point, hz in zip(points, grid, strict=True):
            assert math.isclose(hz, point["value"])
            row = point["results"]
            got = complex(row["node_out_real"]["value"], row["node_out_imag"]["value"])
            assert abs(got - 1/(1 + 1j*math.tau*hz*.001)) < 1e-11
    for sweep in ("lin 2 10 20", "lin 3 1 1.00000000000000001", "dec 2 1 50", "oct 2 1 7",
                  "dec 10000 1 1e10", "lin 3 1 1"):
        refused(plan(source.replace("dec 2 10 1kHz", sweep)))
    observed = source.replace(".end", """.plot ac v(out)
.probe i(R1) vd(R1) i(C1) vd(C1)
.end""")
    assert len(plan(observed).warnings) == 2
    for point in sweep_points(binary, observed):
        row = point["results"]
        y = 1/(1 + 1j*math.tau*point["value"]*.001)
        for label, target in (("plot_6_1", y), ("probe_7_1", (1-y)/1000), ("probe_7_2", 1-y),
                              ("probe_7_3", (1-y)/1000), ("probe_7_4", y)):
            z = complex(row[label+"_real"]["value"], row[label+"_imag"]["value"])
            assert abs(z-target) < 1e-11, point
    for old, new in (("vd(R1)", "vd(Rmissing)"), ("i(C1)", "i(out)"), ("v(out)", "v(out) extra"),
                     (".end", ".op\n.end"), (".probe i(R1)", ".probe alli")):
        refused(plan(observed.replace(old, new)))

    # Imported phase observations are degrees. ngspice in default radians
    # reaches -pi/4 at exactly the same frequency as its half-power point.
    response = source.replace("dec 2", "dec 200").replace(".end", """.print AC vm(out) vdb(out) vp(out) vr(out,p) vi(out) im(R1)
.meas ac peak max vdb(out) from=10Hz to=1kHz
.meas ac cut when vdb(out) = -3.010299956639812 fall=1
.meas ac lag find vp(out) when vm(out)=.7071067811865476
.meas ac value find vm(out) at=100Hz
.meas ac pole when vp(out)=-.7853981633974483 cross=last
.meas ac span trig vp(out) val=-.7853981633974483 fall=1 targ vp(out) val=-1.1071487177940904 fall=1
.end""")
    generated = plan(response)
    assert any("radians" in s and "degrees" in s for s in generated.warnings)
    answers = run(binary, generated)
    assert abs(answers["lag"] + 45) < .001
    assert math.isclose(answers["value"], 1/math.hypot(1, math.tau*.1))
    for k in ("cut", "pole", "span"):
        assert math.isclose(answers[k], 1000/math.tau, rel_tol=5e-5), (k, answers)
    for point in sweep_points(binary, response):
        row = point["results"]
        z = 1/(1 + 1j*math.tau*point["value"]*.001)
        for i, expected in enumerate((abs(z), 20*math.log10(abs(z)), math.degrees(math.atan2(z.imag, z.real)),
                                      z.real-1, z.imag, abs(1-z)/1000), 1):
            assert math.isclose(row[f"print_6_{i}"]["value"], expected, abs_tol=1e-13)
    for old, new in (("vm(out)", "vm(missing)"), ("at=100Hz", "at=10kHz"),
                     ("im(R1)", "im(unknown)"), ("fall=1", "fall=1 cross=2"),
                     ("cross=last", "cross=0"), ("-.7853981633974483", "-45"),
                     ("to=1kHz", "to=1kHz from=1kHz"), ("-1.1071487177940904", "bad"),
                     ("when vm(out)", "when v(out)"), ("dec 200 10 1kHz", "lin 1 10 10")):
        refused(plan(response.replace(old, new)))


SHORT_PULSE = """Missing edge defaults
Vstep in 0 pulse(0 1 10n)
R1 in out 1k
R2 out 0 3k
.tran 4n 100n 0 .1n
.meas tran mid find v(out) at=12n
.meas tran trip when v(out)=.375 rise=1
.end
"""

DAMPED = """Damped oscillator
V1 in 0 sin(.2 1 1k 100u 500 60)
R1 in out 1k
R2 out 0 1k
.tran 1u 1m
.meas tran start find v(out) at=50u
.meas tran later find v(out) at=350u
.end
"""


def stimuli(binary):
    for source in (SHORT_PULSE, SHORT_PULSE.replace("pulse(0 1 10n)", "pulse 0 1 10n"),
                   SHORT_PULSE.replace("4n 100n 0 .1n", "to=100n maxstep=4n init=op"),
                   SHORT_PULSE.replace("0 .1n", ""), SHORT_PULSE.replace("10n)", "10n 4n)")):
        results = run(binary, plan(source))
        # Rise time follows TSTEP, even if the step cap shrinks to TMAX or STOP/50.
        assert math.isclose(results["mid"], .375)
        assert math.isclose(results["trip"], 12e-9)
    # AC and transient drive different analyses. Reordering the terms must
    # preserve both the editable AC magnitude and the time-domain source.
    for wave in ("pulse(0 1 10n)", "pulse 0 1 10n", "sin(0 1 1Meg)", "pwl(0 0 20n 1)"):
        source = ("AC and transient\n.param amp=1\nVs in 0 DC 0 " + wave + " AC {amp+1}\n"
                  "R1 in 0 1k\n.ac lin 1 1k 1k\n.tran 4n 100n\n.meas tran mid find v(in) at=12n\n.end")
        after = plan(source)
        before = plan(source.replace(wave + " AC {amp+1}", "AC {amp+1} " + wave))
        for job in ("J1", "J2"):
            assert after.native(job) == before.native(job)
        assert run(binary, after, "J1", edits=("amp=2",))["node_in_real"] == 3
        if wave.startswith("pulse"):
            assert math.isclose(run(binary, after, "J2")["mid"], .5)
        for invalid in ("AC 1 " + wave + " AC 2", wave + " AC 1 90", wave + " AC", wave + " AC {missing}"):
            bad = plan(source.replace(wave + " AC {amp+1}", invalid))
            assert bad.status == "blocked" and all(j.native is None for j in bad.jobs), invalid
    readings = run(binary, plan(DAMPED))
    assert math.isclose(readings["start"], .1 + math.sqrt(3)/4)
    assert math.isclose(readings["later"], .1 + .25 * math.exp(-.125), abs_tol=1e-6)
    for old, new in (("sin(", "dc .2 sin("), ("1k 100u", "1k -1u"), ("500 60", "-5 60"),
                     ("500 60", "500 60 20"), ("find v(out) at=50u", "when v(in)=.4 rise=1")):
        refused(plan(DAMPED.replace(old, new)))


def reductions(binary):
    source = """Divider on a linear ramp
Vdrive in 0 pwl(0 0 1u 2)
R1 in out 1k
R2 out 0 1k
.tran 1n 1u
.meas tran slope deriv v(out) at=.25u
.meas tran average avg v(out) from=0.25u to=0.75u
.meas tran root rms v(out)
.meas tran peak pp v(in,out)
.meas tran matched find i(Vdrive) when v(out)=.75 rise=1
.meas tran switched deriv v(in) when v(out)=.75 cross=1
.end
"""
    project = plan(source)
    assert len(project.warnings) == 2 and "DERIV" in project.warnings[0]
    result = run(binary, project)
    for name, expected in {"slope": 1e6, "average": .5, "root": 1/math.sqrt(3), "peak": 1,
                           "matched": -.75e-3, "matched.when": .75e-6, "switched": 2e6}.items():
        assert math.isclose(result[name], expected), (name, result)
    for old, new in (("cross=1", "cross=LAST"), ("rise=1", "rise=1 fall=1"),
                     ("to=0.75u", "to=20u"), ("deriv v(out)", "deriv v(other)"),
                     ("when v(out)=.75", "when v(in)=2")):
        refused(plan(source.replace(old, new)))


def migration(binary):
    command = [str(Path(binary).resolve()), "import"]
    flags = ["--strip-control", "--follow-includes"]
    deck = """Paired receiver
.include "parts/board rev2.lib"
Vs rail 0 1
Xfast rail fast 0 tap
Xslow rail slow 0 tap upper=3k
.op
  .CONTROL ; keep every statement inert
alter Vs=4
.include hidden.inc
shell touch ran
run
.ENDC
.end
"""
    part = """.subckt tap p out n params: upper=1k
.inc '../common/arms.inc'
.ends
"""
    arms = "R1 p out {upper}\nR2 out n 1k\n"
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        src = root / "project"
        (src / "parts").mkdir(parents=True)
        (src / "common").mkdir()
        main = src / "pair.cir"
        main.write_text(deck)
        package = src / "parts/board rev2.lib"
        package.write_text(part)
        load = src / "common/arms.inc"
        load.write_text(arms)
        (root / "hidden.inc").write_text("Vextra rail 0 2")
        (src / "hidden.inc").write_text("No translation allowed")

        def invoke(*args, code=0):
            p = subprocess.run([*command, main, *args], cwd=root, text=True,
                               capture_output=True, timeout=5)
            assert p.returncode == code, p
            if code and "--emit" in args:
                assert not p.stdout, p
            return p

        for selected, hint in [([], "--include"), (flags[:1], "--follow-includes"),
                               (flags[1:], "--strip-control")]:
            assert hint in invoke(*selected, "--emit", "J1", code=1).stderr
        inventory = json.loads(invoke(*flags, "--json").stdout)
        assert inventory["status"] == "ready" and "7-12" in inventory["warnings"][0]
        rows = inventory["statements"]
        assert [(r["source"], r["line"]) for r in rows if r["text"].startswith("R1")] == [
            ("common/arms.inc", 1)]
        assert [r["line"] for r in rows if r["status"] == "stripped"] == list(range(7, 13))
        assert "hidden.inc" in invoke(*flags, "--text").stdout

        def solve(extra=()):
            response = invoke(*flags, "--emit", "J1", *extra)
            assert "Omitted .control lines 7-12" in response.stderr
            assert all(t not in response.stdout for t in ("include", "alter", "control", "shell"))
            result = subprocess.run([binary, "-"], input=response.stdout, capture_output=True,
                                    text=True, timeout=5, check=True)
            return json.loads(result.stdout)["results"]

        result = solve()
        assert result["node_fast"]["value"] == .5 and result["node_slow"]["value"] == .25
        assert not (root / "ran").exists()

        # Punctuation inside a quoted include path is literal. The same
        # characters after the closing quote still introduce a comment.
        for quote, name, comment in [('"', "parts/a;b.lib", "//"), ("'", "parts//a $b.lib", ";"),
                                     ("'", "parts/c;d.lib", "$")]:
            (src / name).write_text(part)
            main.write_text(deck.replace('"parts/board rev2.lib"', f"{quote}{name}{quote} {comment} trailing"))
            assert solve()["node_fast"]["value"] == .5
        main.write_text(deck)
        # Explicit names win. Once consumed, they must never fall back to disk.
        alternate = root / "chosen.inc"
        alternate.write_text(arms.replace("n 1k", "n 3k"))
        supplied = ["--include", "../common/arms.inc=chosen.inc"]
        assert solve(supplied)["node_slow"]["value"] == .5
        package.write_text(part.replace(".ends", ".inc ../common/arms.inc\n.ends"))
        assert "Already used" in invoke(*flags, *supplied, "--emit", "J1", code=1).stderr
        package.write_text(part)
        (src / "link").symlink_to(alternate)
        (src / "bad.inc").write_bytes(b"\xff")
        for wanted in ("../pair.cir", "../link", "../../chosen.inc", str(alternate),
                       "absent", "../bad.inc", "../common"):
            package.write_text(f".inc '{wanted}'")
            p = invoke(*flags, "--json", code=1)
            problem = next(r for r in json.loads(p.stdout)["statements"] if r["status"] == "blocked")
            assert problem["source"] == "parts/board rev2.lib" and "--include" in problem["detail"], p
        package.write_text(part)
        load.write_text(arms + ".control\n.include private\n.endc\n")
        assert "common/arms.inc:3-5" in invoke(*flags, "--emit", "J1").stderr
        load.write_text(arms + ".control")
        assert "Unclosed" in invoke(*flags, "--emit", "J1", code=1).stderr
        load.write_text(arms)
        main.write_text(deck.replace(".op\n", ""))
        assert "No standalone analysis" in invoke(*flags, "--emit", "J1", code=1).stderr
        invoke("--strip-c", code=2)
        invoke("--follow-i", code=2)
        p = subprocess.run([*command, "-", *flags], cwd=root, text=True, input=deck,
                           capture_output=True, timeout=5)
        assert p.returncode == 2 and "--include" in p.stderr and not p.stdout
        for token, code in (("absent.cir", "E_IO"), ("--unknown", "E_OPTION")):
            p = subprocess.run([*command, token, "--json"], cwd=root, text=True,
                               capture_output=True, timeout=5)
            assert p.returncode == 2
            error = json.loads(p.stdout)
            assert error["status"] == "invalid" and error["solve"] == "not_run"
            assert error["error"]["code"] == code and error["error"]["message"] in p.stderr

    # The text API never follows a path. A block cannot span multiple files.
    with patch("io.open", side_effect=AssertionError), patch("os.open", side_effect=AssertionError):
        bindings = {"parts/board rev2.lib": part, "../common/arms.inc": arms}
        converted = plan(deck, includes=bindings, strip_control=True)
        assert converted.status == "ready" and len(converted.warnings) == 1
        refused(plan(deck, strip_control=True))
        for invalid in (".endc extra", ".control\n.endc\n.endc", "", ".endc\n.endc", ".endc\n+ tail"):
            refused(plan(deck.replace(".ENDC", invalid), includes=bindings, strip_control=True))
        refused(plan(deck.replace(".CONTROL", ".CONTROL extra"), includes=bindings, strip_control=True))
        refused(plan(deck.replace(".end", ".end\n.control\n.endc"), includes=bindings, strip_control=True))
        refused(plan(deck.replace("Vs rail", ".endc\nVs rail"), strip_control=True,
                     includes={**bindings, "../common/arms.inc": arms + ".control"}))


if __name__ == "__main__":
    inert()
    couplings(sys.argv[1])
    migration(sys.argv[1])
    dc_sweeps(sys.argv[1])
    ac_sweeps(sys.argv[1])
    stimuli(sys.argv[1])
    reductions(sys.argv[1])
    standalone(sys.argv[1])
    controlled(sys.argv[1])
    macromodel(sys.argv[1])
    diode_temperature(sys.argv[1])
    libraries(sys.argv[1])
    scopes(sys.argv[1])
    global_nodes(sys.argv[1])
    ground_formal(sys.argv[1])
    unused_rails(sys.argv[1])
    pullup(sys.argv[1])
    parameterized(sys.argv[1])
    arithmetic(sys.argv[1])
    edges(sys.argv[1])
    gain(sys.argv[1])
    host(sys.argv[1])
