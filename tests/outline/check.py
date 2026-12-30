"""The first look at an unfamiliar project may precede installation of its PDK."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

mirch = Path(sys.argv[1]).resolve()


def outline(*args, stdin="", error=None):
    p = subprocess.run([mirch, "outline", *args], input=stdin, text=True,
                       timeout=5, capture_output=True)
    if error:
        assert p.returncode == 2 and p.stderr.startswith(error), p
        if "--json" in args and error != "E_OPTION":
            row = json.loads(p.stdout)
            assert row["status"] == "invalid" and row["solve"] == "not_run", row
            assert row["error"]["code"] == error and row["error"]["message"] in p.stderr, row
            assert "experiments" not in row, row
            return row
        assert not p.stdout, p
    else:
        assert not p.returncode and not p.stderr, p
        return json.loads(p.stdout) if "--json" in args else p.stdout


design = "examples/filter.mi"
text = outline(design)
for phrase in ("--experiment charge", "--experiment bandwidth", "Filter(input, output, ref; r, c)"):
    assert phrase in text, text
row = outline(design, "--json")
assert row["path"] == design and row["parameters"] == ["rail"] and not row["imports"]
cell, = row["components"]
assert cell["pins"] == ["input", "output", "ref"] and cell["parameters"] == ["r", "c"]
assert cell["source"].endswith(":3:11")
experiments = {e["name"]: e for e in row["experiments"]}
assert set(experiments) == {"bandwidth", "charge"}
assert experiments["bandwidth"]["parameters"] == ["original_tau"]
assert not experiments["charge"]["parameters"]
for name, e in experiments.items():
    # The declarations and a completely bound design must agree on names.
    actual = json.loads(subprocess.check_output([mirch, "inspect", design, "--experiment", name]))
    assert {q["name"] for key in ("queries", "derived") for q in actual.get(key, [])} == set(e["observations"])
    assert e["analyses"][0]["kind"] == actual["analysis"]

with tempfile.TemporaryDirectory() as directory:
    root = Path(directory)
    deck = root / 'a "missing" kit.mi'
    # A read of the component library would block even before parsing.
    os.mkfifo(root / "cells.mi")
    deck.write_text('components gates from "cells.mi"\n'
                    'models tech from "kit.lib" section SS\n'
                    'param supply = 1V\n'
                    'point = op()\n'
                    'bias = point.v(missing)\n')
    row = outline("--json", deck)
    assert row["path"] == str(deck)
    assert [(i["kind"], i["name"], i["path"]) for i in row["imports"]] == [
        ("components", "gates", str(root / "cells.mi")), ("models", "tech", str(root / "kit.lib"))]
    assert row["imports"][1]["section"] == "ss"
    top, = row["experiments"]
    assert top["name"] is None and top["observations"] == ["bias"]
    assert top["parameters"] == [] and row["parameters"] == ["supply"]
    assert outline(root / "missing.mi", error="E_IO") is None
    failure = outline("--json", root / 'no "kit".mi', error="E_IO")
    assert failure["path"] == str(root / 'no "kit".mi')

library = outline("-", "--json", stdin="component Pad(p) { net x }\n")
assert library["components"][0]["name"] == "Pad" and not library["experiments"]
outline("-", stdin="experiment test {}\nexperiment test {}\n", error="E_DUPLICATE")
outline("-", stdin="a = op()\nexperiment test {}\n", error="E_EXPERIMENT")
outline("-", "--json", stdin="experiment test {}\ncomponent Cell(p) {", error="E_SYNTAX")
assert "'é'" in outline("-", "--json", stdin="net café", error="E_SYNTAX")["error"]["message"]
outline(design, "--experiment", "charge", error="E_OPTION")
outline("--json", error="E_OPTION")
outline(design, "--json", "--json", error="E_OPTION")
