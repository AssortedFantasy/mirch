"""Run the examples exactly as printed, without a shell or installed data."""
import json
import math
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()


def invoke(*args, stdin="", cwd=None, code=0):
    p = subprocess.run([exe, *args], input=stdin, text=True, cwd=cwd,
                       capture_output=True, timeout=10)
    assert p.returncode == code, (args, p.stdout, p.stderr)
    assert bool(p.stderr) == bool(code), (args, p.stderr)
    return p.stdout


def example(topic):
    text = invoke("--help", topic)
    begin = text.rindex("\n", 0, text.index(" <<")) + 1
    command, body = text[begin:].split("\n", 1)
    prefix, delimiter = command.split(" <<")
    end = "\n" + shlex.split(delimiter)[0] + "\n"
    assert end in body
    return shlex.split(prefix)[1:], body.split(end)[0] + "\n"


with tempfile.TemporaryDirectory() as tmp:
    for topic in ("mi", "native"):
        args, body = example(topic)
        assert "693" in invoke(*args, stdin=body, cwd=tmp)
        edit = "feed.value=2kOhm" if topic == "mi" else "R1.r=2k"
        assert "1.386" in invoke(*args, edit, stdin=body, cwd=tmp)
    for topic in ("run", "check", "outline", "inspect", "bias", "sensitivity", "ports", "noise",
                  "disturb", "skew", "fault", "tolerance", "compare", "pdk", "import"):
        result = invoke("--help", topic, cwd=tmp)
        assert topic in result and result == invoke(topic, "--help", cwd=tmp), (topic, result)
    assert not invoke("--help", "nonsense", code=2, cwd=tmp)
    # Neither the working directory nor the deck selects executable code.
    Path(tmp, "import_spice.py").write_text("raise AssertionError()")
    sensor = Path("examples/import_spice/sensor.cir").resolve()
    assert json.loads(invoke("import", sensor, "--json", cwd=tmp))["status"] == "ready"
    native = invoke("import", "-", "--emit", "J1", stdin=sensor.read_text(), cwd=tmp)
    assert json.loads(invoke("-", stdin=native, cwd=tmp))["results"]["half"]["status"] == "ok"
    assert not invoke("import", "-", "--emit", "J1", stdin="Title\n.control\nrun\n.endc\n.end\n",
                      code=1, cwd=tmp)

args, body = example("stream")
answers = [json.loads(line) for line in invoke(*args, stdin=body).splitlines()]
assert [r["case"] for r in answers] == ["base", "slow", "again"]
a, b, c = [r["results"]["rise"]["value"] for r in answers]
assert math.isclose(a * 2, b, rel_tol=1e-5) and a == c, answers
