"""SPICE .lib sections share source, case and snapshot rules with checked imports."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory(prefix="sections µ ") as tmp:
    root = Path(tmp)
    folder = root/"models with spaces"
    folder.mkdir()
    lib = folder/"process.lib"
    ext = folder/"detail.inc"
    ext.write_text(".model mn nmos level=1\n+ vto={vt} kp=200u\n")
    source = """* Numeric model library
.lib typical
.param vt=.4
.include detail.inc
.endl TYPICAL
.lib unused
.include missing.cir
.control
.endc
.endl
.LIB slow
.param vt=.6
.include detail.inc
.ENDL
"""
    lib.write_text(source)
    typed = root/"design.mi"
    native = root/"design.cir"
    native.write_text(""".lib 'models with spaces/process.lib' TYPICAL
Vd d 0 1
Mn d d 0 0 mn w=1u l=1u
.op
.measure drain i(Vd)
""")

    def circuit(section):
        return f'''models kit from "models with spaces/process.lib" section {section}
net d
power = V(d, 0, 1V)
switch1 = MOS(d=d, g=d, s=0, b=0, model=kit.mn, w=1um, l=1um)
dc = op()
drain = dc.i(power.p)
'''

    def check(row, expected):
        assert row["status"] == "ok", row
        assert abs(row["results"]["drain"]["value"] - expected) < 1e-16, row
        return row["record"]["inputs"]

    def fail(deck, code, detail):
        proc = subprocess.run([exe, "check", deck], text=True, capture_output=True, timeout=10)
        assert proc.returncode and code in proc.stderr and detail in proc.stderr, proc

    p = subprocess.Popen([exe, "--stream", "--reuse", "--record"], cwd=root,
                         stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)

    def ask(path):
        print("point", json.dumps(str(path), ensure_ascii=False), file=p.stdin, flush=True)
        return json.loads(p.stdout.readline())

    assert [i["path"] for i in check(ask(native), -36e-6)] == list(map(str, (native, lib, ext)))
    typed.write_text(circuit("Typical"))
    frozen = check(ask(typed), -36e-6)
    # Only the section selection changed. A path-only cache would reuse the wrong model.
    typed.write_text(circuit('"slow"'))
    assert check(ask("-"), -36e-6) == frozen
    assert check(ask(typed), -16e-6)[1:] == frozen[1:]
    lib.write_text(source.replace("vt=.6", "vt=.5"))
    check(ask("-"), -16e-6)
    new = check(ask(typed), -25e-6)
    assert new[1]["sha256"] == hashlib.sha256(lib.read_bytes()).hexdigest()
    p.stdin.close()
    assert p.wait(timeout=10) == 0

    # A section may include a different one in this file. Preserve the physical line.
    lib.write_text('.lib typical\n.lib "process.lib" base\n.endl\n.lib base\n.param vt=.6\n.include detail.inc\n.endl')
    check(json.loads(subprocess.check_output([exe, native, "--record"])), -16e-6)
    lib.write_text(".lib typical\n.lib process.lib TYPICAL\n.endl")
    fail(native, "E_INCLUDE", "recursive")
    # A mismatched descriptive label in an unrelated inactive section
    # does not change what is selected. Protect both ends of this selection.
    lib.write_text(source + ".lib dio\n.control\n.endl diode\n")
    check(json.loads(subprocess.check_output([exe, native, "--record"])), -36e-6)
    for content, detail in [
        (".lib other\n.endl typical\n.lib typical\n.model x d\n.endl", "expected .endl"),
        (".lib other\n.endl x y\n.lib typical\n.model x d\n.endl", "expected .endl"),
        (".lib typ\n.endl", "no .lib section"),
        (".lib typical\n.endl\n.lib Typical\n.endl", "duplicate section"),
        (".lib typical\n.endl fast", "expected .endl"),
        (".lib typical\n.lib sub\n.endl\n.endl", "nested section"),
        (".lib typical\n.endl", "empty .lib"),
        (".lib typical\n", "missing .endl"),
        (".param vt=.6\n.lib typical\n.endl", "outside"),
        (".endl\n.lib typical\n.endl", "unmatched"),
    ]:
        lib.write_text(content)
        fail(native, "E_LIBRARY", detail)
    lib.write_text(source.replace("vt=.4", "vt=bad"))
    fail(native, "E_NUMBER", "process.lib:3")
    typed.write_text(circuit("typical"))
    # A reference to a section in a different file does not define one here.
    lib.write_text('.lib "cards.lib" tt\n.bins fn ngspice47\n')
    fail(typed, "E_LIBRARY", "Wrap the reference in .lib typical ... .endl typical")
    lib.write_text('.lib typical\n.lib "cards.lib" tt\n.endl typical\n.bins fn ngspice47\n')
    fail(typed, "E_LIBRARY", "process.lib:4 .bins outside a .lib section")
    lib.write_text(".lib typical\nR1 n 0 100\n.endl")
    fail(typed, "E_LIBRARY", "process.lib:2")
    lib.write_text(".lib typical\n.control\n.endl")
    fail(typed, "E_DIRECTIVE", ".control")

    # Import selection must precede parsing a section. Only the requested
    # dependency tree appears in --record, including after a frozen switch.
    alias = "kit.section"
    extra = folder/"external.inc"
    extra.write_text(".model mn nmos level=1 vto=.7 kp=200u\n")
    source += """.lib outside
.include external.inc
.endl
.lib direct
.model mn nmos level=1 vto=.2 kp=200u
.endl
"""
    lib.write_text(source)
    typed.write_text(circuit("typical"))

    def run(*args, error=None):
        proc = subprocess.run([exe, *args], text=True, capture_output=True, timeout=10)
        row = json.loads(proc.stdout)
        if error:
            assert proc.returncode and row["error"]["code"] == error, (args, row)
        else:
            assert not proc.returncode, (args, proc.stderr, row)
        return row

    edits = [alias + "=SlOw", "switch1.w=2um"]
    result = run(typed, *edits, "--record")
    assert result["record"]["request"]["overrides"] == edits, result
    assert [f["path"] for f in check(result, -32e-6)] == list(map(str, (typed, lib, ext)))
    info = run("--inspect", typed, *reversed(edits))
    assert info["model_imports"] == {"kit": {"path": str(lib), "section": "slow"}}
    assert result["record"]["experiment"]["model_imports"] == info["model_imports"]
    assert info["devices"][1]["vto"] == .6 and info["bindings"]["switch1.w"]["overridden"]
    run(typed, *edits, alias+"=slow", error="E_OVERRIDE")
    run(typed, alias+"=missing", error="E_LIBRARY")
    run(typed, alias+"=external.inc", error="E_LIBRARY")
    run(typed, alias+"=slow typical", error="E_OVERRIDE")
    # Simultaneous swaps are legal, but a repeated path and section isn't.
    typed.write_text('models other from "models with spaces/process.lib" section slow\n' + circuit("typical"))
    run(typed, alias+"=slow", error="E_DUPLICATE")
    check(run(typed, alias+"=slow", "other.section=typical", "--record"), -16e-6)
    typed.write_text(circuit("unused"))
    check(run(typed, alias+"=direct", "--record"), -64e-6)
    typed.write_text(circuit("typical").replace("process.lib\" section typical", "external.inc\""))
    run(typed, alias+"=slow", error="E_OVERRIDE")

    # An unrelated instance can have a physical parameter named section.
    typed.write_text(circuit("typical").replace(
        "switch1 = MOS(d=d, g=d, s=0, b=0, model=kit.mn, w=1um, l=1um)",
        """component Cell(d; section=1um) {
    m = MOS(d=d, g=d, s=0, b=0, model=kit.mn, w=section, l=1um)
}
dut = Cell(d=d)"""))
    check(run(typed, alias+"=slow", "dut.section=2um", "--record"), -32e-6)

    typed.write_text(circuit("typical"))
    p = subprocess.Popen([exe, "--stream", "--reuse", "--record"], cwd=root,
                         stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)

    def select(path, *args, error=None):
        print("case", json.dumps(str(path), ensure_ascii=False), *args, file=p.stdin, flush=True)
        row = json.loads(p.stdout.readline())
        if error:
            assert row["error"]["code"] == error, row
        else:
            assert row["record"]["request"]["overrides"] == list(args), row
            section = next((e.split("=")[1].lower() for e in args if e.startswith(alias+"=")), "typical")
            assert row["record"]["experiment"]["model_imports"]["kit"]["section"] == section
        return row

    with p:
        frozen = check(select(typed), -36e-6)
        slow = alias+"=slow"
        outside = alias+"=outside"
        check(select("-", slow), -16e-6)
        # A section using fewer files must not shrink the original snapshot.
        assert check(select("-", alias+"=direct"), -64e-6) == frozen[:2]
        saved = ext.read_bytes()
        ext.write_bytes(saved.replace(b"200u", b"300u"))
        lib.write_text(source.replace("vt=.6", "vt=.5"))
        assert check(select("-", *edits), -32e-6) == frozen
        select("-", outside, error="E_SNAPSHOT")
        select("-", slow, slow, error="E_OVERRIDE")
        assert check(select("-"), -36e-6) == frozen
        updated = check(select(typed, slow), -37.5e-6)
        assert updated[1]["sha256"] == hashlib.sha256(lib.read_bytes()).hexdigest()
        assert updated[2]["sha256"] == hashlib.sha256(ext.read_bytes()).hexdigest()
        check(select("-"), -54e-6)
        assert check(select("-", slow), -37.5e-6) == updated
        remote = check(select(typed, outside), -9e-6)
        assert remote[2]["path"] == str(extra)
        extra.unlink()
        assert check(select("-", outside), -9e-6) == remote
        select("-", error="E_SNAPSHOT")  # the declared section requires another file
        select(typed, outside, error="E_IO")
        select("-", outside, error="E_SNAPSHOT")
        p.stdin.close()
        assert p.wait(timeout=10) == 1

    for invalid in [".lib slow\n.endl\n.lib SLOW\n.endl", ".lib slow\n.endl typical"]:
        lib.write_text(invalid)
        run(typed, slow, error="E_LIBRARY")

    # Reusing a frequency response is valid only for the same selected
    # library. A changed section, experiment and undo all require rebinding.
    lib.write_text(source)
    ext.write_bytes(saved)
    typed.write_text(circuit("typical").split("dc =")[0].replace("1V)", "1V, ac=1V)") + """
experiment point {
    dc = op()
    drain = dc.i(power.p)
}
experiment small {
    tone = ac(freq=1MHz)
    drain = mag(tone.i(power.p))
}
""")
    cases = [
        ("small", "", 120e-6, "read"),
        ("small", "ac.freq=1kHz", 120e-6, "frequency"),
        ("small", "ac.freq=1kHz kit.section=slow", 80e-6, "rebind"),
        ("small", "ac.freq=2kHz kit.section=slow", 80e-6, "frequency"),
        ("point", "kit.section=slow", -16e-6, "rebind"),
        ("small", "ac.freq=3kHz", 120e-6, "rebind"),
    ]
    jobs = "".join(f"c{i} {'-' if i else typed.name} --experiment {name} {edits}\n"
                   for i, (name, edits, _, _) in enumerate(cases))
    rows = subprocess.check_output([exe, "--stream", "--reuse", "--record"],
                                   cwd=root, text=True, input=jobs, timeout=10).splitlines()
    for text, (name, edits, expected, action) in zip(rows, cases, strict=True):
        row = json.loads(text)
        check(row, expected)
        assert row["stats"]["elaboration"] == action, row
        assert row["record"]["request"]["experiment"] == name, row
        assert row["record"]["request"]["overrides"] == edits.split(), row
