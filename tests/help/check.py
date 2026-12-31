"""Run the examples exactly as printed, without a shell or installed data."""
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()


def invoke(*args, stdin="", cwd=None, code=0, diagnostic=None, program=exe, env=None):
    p = subprocess.run([program, *args], input=stdin, text=True, cwd=cwd, env=env,
                       capture_output=True, timeout=10)
    assert p.returncode == code, (args, p.stdout, p.stderr)
    assert bool(p.stderr) == (bool(code) if diagnostic is None else diagnostic), (args, p.stderr)
    return p.stdout


def example(topic, program=exe, cwd=None):
    text = invoke("--help", topic, program=program, cwd=cwd)
    begin = text.rindex("\n", 0, text.index(" <<")) + 1
    command, body = text[begin:].split("\n", 1)
    prefix, delimiter = command.split(" <<")
    end = "\n" + shlex.split(delimiter)[0] + "\n"
    assert end in body
    printed, *args = shlex.split(prefix)
    assert printed == str(program), (printed, program)
    return [printed, *args], body.split(end)[0] + "\n"


with tempfile.TemporaryDirectory() as tmp:
    Path(tmp, "out").mkdir()
    for program in ("out/mirch", "out/engineer's $build λ"):
        Path(tmp, program).symlink_to(exe)
        (printed, *args), body = example("native", program, tmp)
        assert "693" in invoke(*args, stdin=body, cwd=tmp, program=printed)
    for topic in ("mi", "native"):
        (printed, *args), body = example(topic)
        assert "693" in invoke(*args, stdin=body, cwd=tmp, program=printed)
        edit = "feed.value=2kOhm" if topic == "mi" else "R1.r=2k"
        assert "1.386" in invoke(*args, edit, stdin=body, cwd=tmp)
    commands = ("run", "check", "outline", "inspect", "bias", "sensitivity", "ports", "noise",
                "disturb", "skew", "fault", "tolerance", "compare", "pdk", "import", "channel", "spef",
                "step", "plot", "stb", "pss")
    # Keep both help spellings in step with the dispatcher.
    dispatch = Path("src/main.cpp").read_text()
    assert set(commands) == set(re.findall(r'cmd == "([a-z]+)"', dispatch))
    for folder in ("examples", "bench", "tests"):
        Path(tmp, folder).symlink_to(Path(folder).resolve(), target_is_directory=True)
    for topic in (*commands, "version", "quantity", "stream", "methods"):
        result = invoke("--help", topic, cwd=tmp)
        spelling = "--" + topic if topic in ("version", "quantity", "stream") else topic
        assert result and result == invoke(spelling, "--help", cwd=tmp), (topic, result)
        if topic in commands:
            # Replay the checkout example, including the plot's trace producer.
            examples = [shlex.split(line) for line in result.splitlines()
                        if line.startswith(("  mirch ", "  " + shlex.quote(str(exe)) + " "))]
            if topic == "plot":
                invoke(*examples[0][1:], cwd=tmp)
            command = next((args for args in examples if args[1] == topic and
                            (topic in ("plot", "pdk") or any(
                                word.startswith(("examples/", "bench/", "tests/")) for word in args))), None)
            assert command, (topic, result)
            invoke(*command[1:], cwd=tmp)
        assert result == invoke("--json", spelling, "--help", cwd=tmp)
        assert result == invoke("--osdi", "missing", "--help", topic, cwd=tmp)
    assert invoke("--json", "--help", cwd=tmp) == invoke("--help", cwd=tmp)
    assert not invoke("--help", "nonsense", code=2, cwd=tmp)
    # Neither the working directory nor the deck selects executable code.
    Path(tmp, "import_spice.py").write_text("raise AssertionError()")
    sensor = Path("examples/import_spice/sensor.cir").resolve()
    assert json.loads(invoke("import", sensor, "--json", cwd=tmp))["status"] == "ready"
    native = invoke("import", "-", "--emit", "J1", stdin=sensor.read_text(), cwd=tmp)
    assert json.loads(invoke("-", stdin=native, cwd=tmp))["results"]["half"]["status"] == "ok"
    assert not invoke("import", "-", "--emit", "J1", stdin="Title\n.control\nrun\n.endc\n.end\n",
                      code=1, cwd=tmp)

(printed, *args), body = example("stream")
answers = [json.loads(line) for line in invoke(*args, stdin=body, program=printed).splitlines()]
assert [r["case"] for r in answers] == ["base", "slow", "again"]
a, b, c = [r["results"]["rise"]["value"] for r in answers]
assert math.isclose(a * 2, b, rel_tol=1e-5) and a == c, answers

# Check the physics as well as the selected command. A raw title must never
# erase a real first card. A change of R1 from 1 to 3 kOhm quarters the input.
divider = """Divider
V1 a 0 1
R1 a b 1k
R2 b 0 1k
.op
.measure y v(b)
"""


def read(*args, stdin=divider, **kwargs):
    return json.loads(invoke(*args, stdin=stdin, **kwargs))


for args in (("--legacy", "--json", "run", "-"), ("--json", "run", "--legacy", "-"),
             ("run", "-", "--legacy", "--json")):
    assert read(*args, "R1.r=3k")["results"]["y"]["value"] == .25
# Names of bare probes preserve the requested spelling, including qualifiers.
asks = ["i(R1)", "i(V1)", "  V(a, b)   ", "p(R2)"]
row = read("--legacy", "-", "--record", *(v for ask in asks for v in ("--ask", ask)))
assert row["record"]["request"]["asks"] == asks
for name, value in {"y": .5, "i(R1)": 5e-4, "i(V1)": -5e-4, "V(a, b)": .5, "p(R2)": 2.5e-4}.items():
    assert math.isclose(row["results"][name]["value"], value), row
dupe = read("--legacy", "-", "--ask", "i(R1)", "--ask", " I(r1) ", code=1)
assert dupe["error"]["code"] == "E_DUPLICATE"
assert read("--legacy", "-", stdin=divider + ".measure i(R1)\n", code=1)["status"] == "invalid"
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp, "ask.cir")
    path.write_text(divider.split("\n", 1)[1])
    rows = f'''a "{path}" --ask "i(R1)"
b - --ask "dc i(R1)"
c - R1.r=3k --ask "v(b)"
'''
    stream = invoke("--stream", "--reuse", "--record", "--ask", "dc i(V1)", stdin=rows, code=1)
    a, b, c = map(json.loads, stream.splitlines())
    assert a["results"]["dc"]["value"] == -a["results"]["i(R1)"]["value"]
    assert b["error"]["code"] == "E_DUPLICATE" and "omit the names" in b["error"]["message"]
    assert c["results"]["v(b)"]["value"] == .25 and "i(R1)" not in c["results"]

# Process option precedence, missing operands and width overflow.
for value in ("", "-1", "0", "1.5", "2m", " 3", "+1", "4294967296"):
    assert not invoke("--threads", value, "--stream", code=2)
    assert not invoke("--stream", env=dict(os.environ, MIRCH_THREADS=value), code=2)
assert not invoke("--stream", "--threads", code=2)
assert not invoke("--threads", "1", "--stream", "--threads", "2", code=2)
for args in (("--threads", "1", "run", "-"), ("run", "-", "--threads", "3")):
    row = read(*args, "--legacy", "--json", env=dict(os.environ, MIRCH_THREADS="bad"))
    assert row["results"]["y"]["value"] == .5
assert "MIRCH_THREADS" in invoke("run", "--help")
assert read("--legacy", "--record", "check", "-")["record"]["request"]["dialect"] == "legacy"
item = read("--record-inputs", "--legacy", "--json", "inspect", "-", "R1")
assert item["devices"][0]["origin"] == "-:3" and item["record"]["inputs"][0]["bytes"] == len(divider)
slope = read("--json", "--legacy", "sensitivity", "-")["results"]["y"]["derivatives"]
assert math.isclose(slope["R1.r"], -1/4000) and math.isclose(slope["R2.r"], 1/4000)
assert read("--legacy", "bias", "-", "--json")["nodes"]["b"] == .5
assert read("--mi", "--experiment", "charge", "run", "--json", "examples/filter.mi")["solve"] == "ok"
noise = read("--json", "--legacy", "noise", "--input", "V1", "bench/noise/divider.cir")
assert math.isclose(noise["results"]["noise"]["points"][0]["gain_real"], .5)
matched = "Termination\nR1 tx 0 50\n.ac freq=1k\n"
port = read("--legacy", "--json", "ports", "-", "--port", "tx,0,50", stdin=matched)
assert abs(complex(*port["points"][0]["s"][0][0])) < 1e-14
assert read("--json", "import", sensor)["status"] == "ready"

with tempfile.TemporaryDirectory() as tmp:
    for path in ("run", "noise", "deck = λ ; $1", "--legacy"):
        Path(tmp, path).write_text(divider)
        row = read("--json", "run", "--legacy", "--", path, cwd=tmp)
        assert row["results"]["y"]["value"] == .5
    # A command spelling in an option operand or after the deck stays data.
    data = Path("examples/filter.mi").read_text().replace("experiment charge", "experiment bias")
    assert read("--experiment", "bias", "--mi", "run", "-", "--json", stdin=data, cwd=tmp)["solve"] == "ok"
    dev = read("--legacy", "--json", "inspect", "-", "run", stdin=divider.replace("R1", "run"), cwd=tmp)
    assert dev["devices"][0]["name"] == "run"
    assert not invoke("--legacy", "run", "-", "--oops", stdin=divider, code=2, cwd=tmp)
    assert not invoke("--osdi", "", "check", "-", stdin=divider, code=2, cwd=tmp)

# Forward a title choice through both compare phases. The time for this
# discharged RC circuit to reach 0.5 V is log(2)*R*C.
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp, "bias")
    path.write_text("Trial\nV1 in 0 1\nR1 in out 1k\nC1 out 0 1p ic=0\n"
                    ".tran to=8n init=given\n.measure half v(out) rise=1 level=.5\n")
    comparison = read("--legacy", "--json", "compare", path, "--vary", "C1.c", "1p", "2p",
                      "--minimize", "half", "1ps")
    assert comparison["legacy"] and comparison["winner"] == "C1.c=1p"
    for key, cap in (("C1.c=1p", 1e-12), ("C1.c=2p", 2e-12)):
        delay = comparison["history"][key][-1]["values"]["half"]
        assert math.isclose(delay, math.log(2)*1e3*cap, rel_tol=1e-5)
    assert read("--legacy", "--json", "inspect", "--", path, "R1")["item"] == "R1"

assert read("--json", "--quantity", "1nF") == {"unit": "F", "value": 1e-9}
assert read("--json", "--version")["name"] == "Mirch"
assert read("--mi", "--json", "outline", "examples/filter.mi")["experiments"]
conflict = read("--json", "run", "-", "--text", code=2)
assert conflict["error"]["code"] == "E_OPTION" and conflict["solve"] == "not_run"
for flags in (("--text", "run", "-", "--record"),
              ("--experiment", "charge", "check", "-", "--experiment", "bias")):
    assert not invoke(*flags, code=2, stdin=divider)

# An unsupported output request is a failure, even if the circuit has
# other measurements. Check the suggested migration on a titled deck.
for legacy in (True, False):
    for kind in (".print", ".plot", ".probe", ".save"):
        source = divider if legacy else divider.split("\n", 1)[1]
        args = ["--legacy"] if legacy else []
        row = read(*args, "-", stdin=source + kind + " op v(b)\n", code=1)
        error = row["error"]
        assert row["solve"] == "not_run" and error["code"] == "E_DIRECTIVE"
        assert all(token in error["message"] for token in (kind, ".measure", "--trace FILE"))
        assert ("mirch import" in error["message"]) == (kind != ".save")
printed = divider.replace(".measure y v(b)", ".print op v(b) i(V1)") + ".end\n"
native = invoke("import", "-", "--emit", "J1", stdin=printed)
results = read("-", stdin=native)["results"]
assert {r["unit"]: r["value"] for r in results.values()} == {"V": .5, "A": -.0005}

# No implicit source directory for piped input, even if a file matches in cwd.
with tempfile.TemporaryDirectory() as tmp:
    child = Path(tmp, "child.inc")
    child.write_text("R2 b 0 1k\n")
    for card in ('.include "child.inc"', '.lib "child.inc" nominal', 'models p from "child.inc"'):
        args = ["--mi"] if card.startswith("models") else []
        err = read(*args, "-", stdin=card + "\n", cwd=tmp, code=1)["error"]
        assert err["code"] == "E_INCLUDE"
        assert all(token in err["message"] for token in ("child.inc", "stdin", "absolute", "filename"))
    Path(tmp, "parent.inc").write_text('.include "child.inc"\n')
    source = divider.replace("R2 b 0 1k", '.include "parent.inc"')
    Path(tmp, "deck.cir").write_text(source)
    assert read("--legacy", "deck.cir", cwd=tmp)["results"]["y"]["value"] == .5
    source = source.replace("parent.inc", str(Path(tmp, "parent.inc")))
    assert read("--legacy", "-", stdin=source)["results"]["y"]["value"] == .5

# A log grid can end short of the requested ceiling. Keep the status for
# scripts, but tell a terminal user where the measured band actually ends.
ac = "V1 in 0 ac 1\nR1 in 0 1k\n.ac dec 20 10Meg 5G\n"
assert "--ask" in invoke("run", "-", stdin=ac)
missing = ac + ".meas ac end find vdb(in) at=5G\n"
assert "4466835922" in invoke("run", "-", stdin=missing, code=1, diagnostic=False)
assert read("-", stdin=missing, code=1, diagnostic=False)["results"]["end"]["status"] == "outside_sampled_band"
assert read("-", stdin=missing.replace("dec", "lin"))["results"]["end"]["value"] == 0
err = read("-", "--ask", "g db(v(in))", stdin=ac, code=1)["error"]
assert err["code"] == "E_PROBE" and "v(out) db" in err["message"]
err = read("-", stdin=ac + ".meas ac g find db(v(in)) at=10Meg\n", code=1)["error"]
assert err["code"] == "E_SYNTAX" and "find vdb(out)" in err["message"]
assert read("-", stdin=ac + ".meas ac g find v(in) db at=10Meg\n")["results"]["g"]["value"] == 0
err = read("-", "R1=2k", stdin=ac, code=1)["error"]
assert err["code"] == "E_OVERRIDE" and "R1.r=2k" in err["message"]
assert "R1.r" not in read("-", "typo=2k", stdin=ac, code=1)["error"]["message"]

features = read("--json", "--version")["models"]
for family in ("bsim4", "osdi"):
    if not features[family]:
        row = read(f"models/{family}/inverter.cir", code=1)
        err = row["error"]
        assert err["code"] == "E_MODEL" and family.upper() in err["message"]
        assert "docs/models.md" in err["message"]
        if sys.platform == "linux" and os.uname().machine in ("x86_64", "aarch64"):
            assert "python3 tools/models.py" in err["message"] and "--fetch" in err["message"]
            assert "out/mirch" in err["message"]
        if family == "osdi":
            options = subprocess.run([exe, "--osdi", "missing", "-"], text=True, capture_output=True)
            assert options.returncode == 2 and not options.stdout
            assert err["message"].split("enabled. ", 1)[1] in options.stderr
