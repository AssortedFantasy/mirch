"""Library boundaries, file provenance and observations through the checked CLI."""
import hashlib
import json
import os
import math
from pathlib import Path
import subprocess
import sys
import tempfile


BINARY = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()
DECLARATION = 'models process from "cards #1.cir"\n'
CIRCUIT = """net rail
drive = V(rail, 0, 1V)
dut = MOS(d=rail, g=rail, s=0, b=0, model=process["n-oxide.7"], w=2um, l=1um)
point = op()
current = point.i(drive.p)
"""


def run(*args, text=None, error=None):
    command = [str(BINARY), *map(str, args)]
    if text is not None:
        command.extend(("--mi", "-"))
    proc = subprocess.run(command, input=text, capture_output=True, text=True, timeout=10)
    data = json.loads(proc.stdout)
    if error is not None:
        assert proc.returncode and data["status"] == "invalid" and data["solve"] == "not_run", data
        assert data["error"]["code"] == error, data
    else:
        assert proc.returncode == 0, (command, proc.stderr, data)
    return data


def reimport(source, library, leaf):
    """Live edits replace the circuit. Frozen requests retain exactly its bytes."""
    proc = subprocess.Popen([BINARY, "--stream", "--reuse", "--record"], text=True,
                            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    def ask(path, files=None, error=None):
        proc.stdin.write(f'case "{path}"\n')
        proc.stdin.flush()
        response = json.loads(proc.stdout.readline())
        if error:
            assert response["error"]["code"] == error, response
            return
        assert response["status"] == "ok", response
        if files:
            for record, file in zip(response["record"]["inputs"], files, strict=True):
                assert record["path"] == str(file), record
                assert record["sha256"] == hashlib.sha256(file.read_bytes()).hexdigest()
        return response

    with proc:
        original = source.read_text()
        files = (source, library, leaf)
        base = ask(source, files)
        source.write_text(original + "load = R(rail, 0, 10kOhm)\n")
        assert ask("-")["record"]["inputs"] == base["record"]["inputs"]
        changed = ask(source, files)
        assert changed["results"] != base["results"]
        source.write_text(original)
        assert ask(source, files)["results"] == base["results"]

        # The same bytes under a new lexical path need new file provenance.
        alias = library.with_name("alias.inc")
        alias.symlink_to(library.name)
        source.write_text(original.replace(library.name, alias.name))
        assert ask(source, (source, alias, leaf))["results"] == base["results"]

        # Simultaneously edit the circuit and a nested card behind the alias.
        previous, before = leaf.read_text(), leaf.stat()
        leaf.write_text(previous.replace(".5 ", ".4 "))
        os.utime(leaf, ns=(before.st_atime_ns, before.st_mtime_ns))
        source.write_text(source.read_text() + "load = R(rail, 0, 10kOhm)\n")
        updated = ask(source, (source, alias, leaf))
        assert updated["results"] == run(source)["results"] != changed["results"]
        leaf.unlink()
        assert ask("-")["record"]["inputs"] == updated["record"]["inputs"]
        source.write_text(source.read_text() + "# trigger a live replacement\n")
        ask(source, error="E_IO")
        ask("-", error="E_SNAPSHOT")
        proc.stdin.close()
        assert proc.wait(timeout=5) == 1
        source.write_text(original)
        leaf.write_text(previous)


def check(root):
    source = root / "probe.mi"
    models = root / "cards #1.cir"
    leaf = root / "corner.inc"
    card = ".model n-oxide.7 nmos (vto=.5 kp=200u)\n"
    leaf.write_text(card)
    models.write_text(".include corner.inc\n")
    source.write_text(DECLARATION + CIRCUIT)

    # A 1 V diode-connected NMOS, W/L = 2, Vth = 0.5 V.
    nominal = run(source)
    current = nominal["results"]["current"]
    assert current["unit"] == "A" and math.isclose(current["value"], -50e-6, rel_tol=1e-12), current
    info = run("--inspect", source)
    assert info["occurrences"]["dut"]["definition"] == str(leaf) + ":1:1", info
    assert str(models) in info["devices"][1]["origin"], info

    run(text=DECLARATION + CIRCUIT, error="E_INCLUDE")
    absolute = f'models process from "{models}"\n'
    assert run(text=absolute + CIRCUIT)["results"] == nominal["results"]
    for word in ('models other from', 'models process from'):
        imported = absolute.replace("models process from", word)
        duplicate = run(text=absolute + imported + CIRCUIT, error="E_DUPLICATE")
        assert "first declared at" in duplicate["error"]["message"], duplicate
    for malformed in ['models process from "unclosed', 'models process from ""',
                      'models process from unquoted', 'experiment a { ' + absolute + '}',
                      'component Cell() { ' + absolute + '}']:
        run(text=malformed, error="E_SYNTAX")
    missing = run(text=absolute + CIRCUIT.replace("n-oxide.7", "missing"), error="E_MODEL")
    assert str(models) in missing["error"]["message"] and "missing" in missing["error"]["message"], missing
    run(text=absolute + CIRCUIT.replace("process[", "Process["), error="E_MODEL")
    run(text=absolute + CIRCUIT.replace("n-oxide.7", "N-OXIDE.7"))
    bare = CIRCUIT.replace('process["n-oxide.7"]', 'process.n-oxide.7')
    hint = run(text=absolute + bare, error="E_SYNTAX")["error"]["message"]
    assert 'process["n-oxide.7"]' in hint, hint
    run(text=absolute + CIRCUIT.replace('process["n-oxide.7"]', 'process[""]'), error="E_SYNTAX")

    reimport(source, models, leaf)

    # A valid first card must never authorize ignoring extra material.
    for injected in ["Rload rail 0 1k", ".op", ".temp 50", ".measure leak v(rail)", ".subckt trap a"]:
        leaf.write_text(card + injected + "\n")
        problem = run(source, error="E_LIBRARY")["error"]["message"]
        for location in [str(leaf) + ":2", str(models) + ":1", str(source) + ":1"]:
            assert location in problem, problem
    leaf.write_text(card + ".control\n")
    run(source, error="E_DIRECTIVE")


with tempfile.TemporaryDirectory(prefix="mirch-models-") as tmp:
    check(Path(tmp))
