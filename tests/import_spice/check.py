"""Standalone migration, assumption visibility and fail-closed extraction."""
from dataclasses import asdict
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from examples.import_spice.sweep import sweep
from tools.import_spice import plan
from tools.import_spice.host import review_sweep


def run(binary, project, job=None):
    command = subprocess.run([binary, "-"], input=project.native(job), text=True, capture_output=True)
    if command.returncode != 0:
        raise AssertionError((project.native(job), command.stdout, command.stderr))
    return {key: row["value"] for key, row in json.loads(command.stdout)["results"].items()}


def refused(project):
    try:
        project.native()
    except ValueError:
        return
    raise AssertionError(asdict(project))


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

    scales = plan("title\nR1 a 0 1M\nC1 a 0 1F\n.tran 1n 1u\n.end")
    assert "0.001" in scales.native() and "1E-15" in scales.native(), scales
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
        ".ac dec 10 1 1Meg", ".end\n.include other", "R2 a 0 1k junk", "R2 a 0 1e1000",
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


if __name__ == "__main__":
    inert()
    standalone(sys.argv[1])
    gain(sys.argv[1])
    host(sys.argv[1])
