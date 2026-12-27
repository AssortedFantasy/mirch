"""Reusable checked cells, lexical binding and replay after source changes."""
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

MIRCH = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()
EXAMPLE = Path(__file__).resolve().parents[2] / "examples/mi/probe/readout.mi"


def run(*args, text=None, error=None):
    command = [MIRCH]
    if text is not None:
        command.extend(("--mi", "-"))
    command.extend(args)
    row = subprocess.run(command, input=text, text=True, capture_output=True, timeout=10)
    data = json.loads(row.stdout)
    if error:
        assert row.returncode and data["solve"] == "not_run" and data["error"]["code"] == error, data
        return data["error"]["message"]
    assert row.returncode == 0, (data, row.stderr)
    return data


def expect(data, key, unit, answer):
    reading = data["results"][key]
    assert reading["unit"] == unit and reading["status"] == "ok", reading
    assert math.isclose(reading["value"], answer, rel_tol=1e-11), (reading, answer)


def loading():
    # Norton equivalent from the detector's perspective. Adding a passive
    # probe pushes the 500 mV crossing past the read despite little DC error.
    for experiment, resistance, capacitance, args in [
        ("bare", math.inf, 0, ()), ("bench", 10e6, 10e-12, ()),
        ("bench", 10e6, 1e-12, ("scope.c=1pF",)),
    ]:
        result = run(EXAMPLE, "--experiment", experiment, *args)
        r = 1 / (1/100e3 + 1/resistance)
        tau = r * (5e-12 + capacitance)
        final = r / 100e3
        expect(result, "read", "V", -final * math.expm1(-1e-6/tau))
        expect(result, "trip", "s", -tau * math.log1p(-0.5/final))


def wiring(root):
    # A private spare node and a similarly named caller net should not
    # compete with a misspelled formal port inside a repeated cell.
    library = root / "channels.mi"
    declaration = """component Tap(SENSE1, ref) {
    net sample
    feed = R(SENSE1, sample, 100kOhm)
    load = R(sample, ref, 100kOhm)
}
"""
    design = f"""components kit from "{library}"
net sense1, SENSE2
drive = V(sense1, 0, 1V)
other = V(SENSE2, 0, 2V)
bank[2] = kit.Tap(SENSE1=sense1, ref=0)
point = op()
reading = point.v(bank[1].sample)
"""
    library.write_text(declaration.replace("R(SENSE1", "R(sense1"))
    case = run(text=design, error="E_NET")
    assert "bank[0].feed.p" in case and f"SENSE1 at {library}:1:" in case, case
    assert "SENSE2" not in case, case
    library.write_text(declaration)
    expect(run(text=design), "reading", "V", 0.5)
    for typo in ("sampl", "samples", "samplx", "sapmle", "Sample"):
        bad = design.replace("bank[1].sample", "bank[1]." + typo)
        probe = run(text=bad, error="E_PROBE")
        assert "bank[1].sample" in probe and "bank[0]" not in probe, probe
    for name in ("SENSE3", "SENSE", "SENSE12"):
        wrong_lane = run(text=design.replace("SENSE1=sense1", "SENSE1=" + name), error="E_NET")
        assert "SENSE2 at" not in wrong_lane and "sense1 at" not in wrong_lane, wrong_lane
    hidden = run(text=design + "extra = R(bank[1].sample, 0, 10kOhm)\n", error="E_NET")
    assert "named port" in hidden and "bank[1].sample" in hidden, hidden
    wrong_kind = run(text=design.replace("SENSE1=sense1", "SENSE1=drive"), error="E_NET")
    assert "declaration at -:3:" in wrong_kind and "neither a net nor a port" in wrong_kind, wrong_kind


def snapshot(root):
    # Identical exports under distinct aliases use distinct edits and
    # physical paths. Neither library gets to use the caller's 'width'.
    bench = root / "test.mi"
    parts = root / "parts #1"
    parts.mkdir()
    cells, leaf, cards = [parts / name for name in ("cells.mi", "leaf.mi", "process.lib")]
    cards.write_text(""".lib tt
.model n-7 nmos (vto=.5 kp=200u)
.endl tt
.lib ff
.model n-7 nmos (vto=.4 kp=200u)
.endl ff
""")
    leaf.write_text("""models process from "process.lib" section tt
param width = 2um
component Diode(A, B; w=width) {
    m = MOS(d=A, g=A, s=B, b=B, model=process["n-7"], w=w, l=1um)
}
""")
    cells.write_text("""components core from "leaf.mi"
component Cell(a, b) { load = Helper(p=a, n=b) }
component Helper(p, n) { device = core.Diode(A=p, B=n) }
""")
    bench.write_text("""components cells from "parts #1/cells.mi"
components copy from "parts #1/cells.mi"
param width = 99um
component Helper(p, n) { other = R(p, n, 1Ohm) }
net bus
drive = V(bus, 0, 1V)
dut = cells.Cell(a=bus, b=0)
ref = copy.Cell(a=bus, b=0)
experiment a { first = op(); draw = first.i(drive) }
experiment b { second = op(); draw = second.i(drive.p) }
""")
    target = "dut.load.device"
    fast = "cells.core.process.section=ff"
    info = run("--inspect", bench, "--experiment", "a", fast)
    assert info["bindings"][target + ".w"]["dependencies"] == ["cells.core.width"], info
    occurrence = info["occurrences"][target]
    assert occurrence["type"] == "cells.core.Diode" and occurrence["definition"] == f"{leaf}:3:11"
    assert info["model_imports"]["cells.core.process"]["section"] == "ff"
    assert info["model_imports"]["copy.core.process"]["section"] == "tt"
    assert info["component_imports"]["copy.core"]["path"] == str(leaf)

    # The shared syntax tree must not alias the two width directions.
    gradient = run("sensitivity", "--json", bench, "--experiment", "a",
                   "--wrt", "cells.core.width", fast)
    binding = gradient["derivative_scope"]["binding"]
    assert binding["field_derivatives"] == {target + ".m.w": 1}, binding
    slope = gradient["results"]["draw"]["derivatives"]["cells.core.width"]
    assert math.isclose(slope, -36.0, rel_tol=1e-12), slope

    # Id = 1/2 * 200 µA/V² * (W/L) * (1 V - Vth)^2. One fast device
    # draws 72 µA, the nominal draws 50 µA. Current enters the supply.
    frozen = run(bench, "--record", "--experiment", "a")
    expect(frozen, "draw", "A", -100e-6)
    records = frozen["record"]["inputs"]
    for record, path in zip(records, (bench, cells, leaf, cells, leaf, cards, cards), strict=True):
        assert record["path"] == str(path)
        assert record["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()

    worker = subprocess.Popen([MIRCH, "--mi", "--stream", "--reuse", "--record"], text=True,
                              stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    def ask(path, draw, experiment="a", *edits):
        worker.stdin.write(f'case "{path}" --experiment {experiment} {" ".join(edits)}\n')
        worker.stdin.flush()
        row = json.loads(worker.stdout.readline())
        if isinstance(draw, str):
            assert row["error"]["code"] == draw, row
            return
        expect(row, "draw", "A", -draw * 1e-6)
        return row["record"]["inputs"]

    with worker:
        assert ask(bench, 100) == records
        assert ask("-", 122, "b", fast) == records
        ask("-", 150, "b", "copy.core.width=4um")
        ask("-", 150, "a", target + ".w=4um")
        ask("-", "E_UNIT", "a", "cells.core.width=4V")
        # Changing the root may reuse declarations, never an old alias.
        original = bench.read_text()
        bench.write_text(original.replace("copy", "twin") + "shunt = R(bus, 0, 100kOhm)\n")
        ask(bench, 110)
        ask("-", "E_OVERRIDE", "a", "copy.core.width=4um")
        ask("-", 160, "a", "twin.core.width=4um")
        bench.write_text(original)
        assert ask(bench, 100) == records
        # Same length and mtime, even on a nested source read via two aliases.
        before = leaf.stat()
        leaf.write_text(leaf.read_text().replace("2um", "3um"))
        os.utime(leaf, ns=(before.st_atime_ns, before.st_mtime_ns))
        assert ask("-", 100, "b") == records
        changed = ask(bench, 150)
        assert changed == run(bench, "--record", "--experiment", "a")["record"]["inputs"] != records
        leaf.unlink()
        cards.unlink()
        assert ask("-", 183, "b", fast) == changed
        assert ask("-", 150) == changed
        ask(bench, "E_IO")
        ask("-", "E_SNAPSHOT")
        worker.stdin.close()
        assert worker.wait(timeout=10) == 1


def boundaries(root):
    lib = root / "parts.mi"
    decl = f'components parts from "{lib}"\n'
    design = """param r = 1Ohm
net bus
drive = V(bus, 0, 1V)
dut = parts.Cell(p=bus)
bias = op()
read = bias.i(drive)
"""
    def reject(body, code, main=design):
        lib.write_text(body)
        return run(text=decl + main, error=code)

    for injection in ("net a", "sneak = R(p, 0, r)", "x = NMOS + 3V", "b = op()", "experiment e {}"):
        error = reject("component Cell(p) {}\n" + injection, "E_LIBRARY")
        assert str(lib) + ":2:" in error and "-:1:" in error, error
    assert "unknown parameter r" in reject("component Cell(p) { x=R(p, 0, r) }", "E_PARAM")
    assert "recursive" in reject('components again from "parts.mi"', "E_INCLUDE")
    reject("component Cell(p) { x=Cell(p=p) }", "E_COMPONENT")
    reject("component Cell(p) {}", "E_DUPLICATE", decl + design)
    reject("component Cell(p) {}", "E_DUPLICATE", "param parts = 1V\n" + design)
    reject("component Cell(p) {}", "E_COMPONENT", design.replace("parts.Cell", "parts.other.Cell"))
    hint = reject("component Cell(p) {}", "E_COMPONENT", design.replace("parts.Cell", "parts.cell"))
    assert "parts.cell" in hint and "Cell" in hint and str(lib) in hint, hint
    hints = reject("component Cell(p, GND; width=1um) {}", "E_BIND")
    assert "missing argument GND" in hints and "Named pins p, GND" in hints, hints
    assert "Optional parameters width" in hints and str(lib) + ":1:" in hints, hints
    reject("component R(p) {}", "E_DUPLICATE")
    reject("component Cell(p) {}\ncomponent Cell(q) {}", "E_DUPLICATE")
    reject("component Cell(p) { x=Missing(p=p) }", "E_COMPONENT", "component Missing(p) {}\n" + design)
    reject("component Cell(p) {}", "E_RANGE", design.replace("dut =", "dut[1000001] ="))
    run(text='components parts from "parts.mi"\n' + design, error="E_INCLUDE")
    run(text="component Helper() { " + decl + " }\n" + design, error="E_SYNTAX")
    # A library-local inline model wins over a same-named caller card.
    lib.write_text("""local = NMOS(vto=0.5V, kp=200[uA/V^2])
component i(p) { d = MOS(d=p, g=p, s=0, b=0, model=local, w=2um, l=1um) }
""")
    call = design.replace("parts.Cell", "parts.i")
    outer = decl + "local = NMOS(vto=0.8V, kp=200[uA/V^2])\n" + call
    expect(run(text=outer), "read", "A", -50e-6)
    expect(run("parts.local.vto=0.4V", text=outer), "read", "A", -72e-6)


loading()
with tempfile.TemporaryDirectory(prefix="mirch-parts-") as directory:
    wiring(Path(directory))
    snapshot(Path(directory))
    boundaries(Path(directory))
