"""Check electrical replacement, stale routes and per-instance reuse."""
import json
import math
from pathlib import Path
import subprocess
import tempfile

from mirch.spef import read_spef


def check(exe, example, pair, invoke, solve, rejects):
    def bad(body, detail):
        row = json.loads(invoke("run", "-", "--json", text=body, code=1))
        assert row["solve"] == "not_run" and row["error"]["code"] == "E_STITCH", row
        assert detail in row["error"]["message"], row

    # Two ideal sources driving a nested load. Swap the formal order
    # relative to SPEF, with one cell type spelled out on the first pin.
    host = """Va a 0 1
Vb b 0 2
.subckt sink D1 D0
R0 D0 0 2k
R1 D1 0 3k
.ends
.subckt receiver x y
Xrx y x sink
.ends
Xtop a b receiver
.op
.measure va v(Xwire.p2)
.measure vb v(Xwire.p4)
.measure source v(a)
.measure load i(Vb)
"""
    w = pair.extract()
    link = w.stitch("wire")
    assert link.nodes == {"A": "A", "B": "B", "top/rx:D0": "Xwire.p2", "top/rx:D1": "Xwire.p4"}
    deck = host + link.deck
    for body in [deck, link.deck+host]:
        values, _ = solve(body)
        for name, expected in dict(va=2/3, vb=1.5, source=1, load=-.0005).items():
            assert math.isclose(values[name], expected, rel_tol=1e-12), values

    bad(deck.replace("Xtop a b", "Xtop b a"), "expected net A")
    bad(deck.replace("(sink)", "(flop)"), "expected cell flop")
    bad(deck.replace("Xrx.D1", "Xrx.d0"), "repeated terminal")
    bad(deck.replace("Xrx.D1", "Xrx.NO"), "absent")
    bad(deck.replace("Xrx.D1", "Xlost.D1"), "unlisted connection")
    bad(deck.replace("R0 D0", "R0 D1"), "unused inside the cell")
    bad(deck.replace("p4=X", "p7=X"), "no binding")
    bad(deck.replace("p3=port", "p2=port"), "repeated wire terminal")
    bad(deck.replace("Xtop a b", "Xwire a b"), "already exists")
    bad(".global A\n"+deck, "global node")
    bad(deck.replace(".op", "Xextra b a sink\n.op"), "unlisted connection")
    bad(deck.replace("Xrx y x sink", "Xrx y x sink\nRtap y 0 3k"), "unlisted connection")
    # A generated wire terminal isn't an original net. Reaching into a
    # cell after splitting its parent cannot validate a second cut.
    bad("""Vdrv in 0 1
.subckt load A
R1 A 0 1k
.ends
.subckt wrapper T
R1 T 0 1k
Xrx T load
Xtx T load
.ends
Xtop in wrapper
.subckt wires p1 p2 p3 p4
R1 p1 p2 1k
R2 p3 p4 1k
.ends
.stitch Xroute wires in p1=port p2=Xtop.T
.stitch Xroute wires Xroute.p2 p3=Xtop.Xrx.A p4=Xtop.Xtx.A
.op
""", "already split")
    bad(deck.replace("wire A p1=port", "wire Xtop.A p1=port"), "top-level node")
    bad(""".subckt load A
R A 0 1k
.ends
V1 in 0 1
Xhost in load
.subckt wire p1 p2
R1 p1 p2 1k
Xtap t load
Xaux t load
.ends
.stitch Xright wire Xleft.t p1=Xleft.Xtap.A p2=Xleft.Xaux.A
.stitch Xleft wire in p1=port p2=Xhost.A
.op
""", "generated wire instance")
    # Distinct logical wires must not alias after native case folding.
    rejects("multiple nets", lambda: w.stitch(bindings={"nets": {"lane[1]": "a"}}))
    rejects("unused", lambda: w.stitch(bindings={"instances": {"typo": "Xrx"}}))
    rejects("invalid native", lambda: w.stitch(bindings={"pins": {"top/rx:D0": "Xrx.D\n.end"}}))
    rejects("repeated native terminal", lambda: w.stitch(bindings={"pins": {"top/rx:D1": "XTOP.XRX.d0"}}))
    rejects("capacitor plates", lambda: pair.extract("lane[0]", boundary="ports").stitch())
    with tempfile.TemporaryDirectory() as folder:
        bindings = Path(folder) / "pins.json"
        bindings.write_text(json.dumps({"nets": {"lane[1]": "din"},
                                        "instances": {"top/rx": "Xtop.Xcell"},
                                        "cells": {"sink": "cell"}}))
        path = example/"pair.spef"
        row = json.loads(invoke("spef", path, "--stitch", "wire", "--bindings", bindings, "--json"))
        assert row["host_nodes"]["B"] == "din" and row["bindings"][1]["cell"] == "cell"
        assert "p2=Xtop.Xcell.D0(cell)" in row["include"]
        solve(host.replace("Vb b", "Vb din").replace("a b receiver", "a din receiver")
              .replace("sink", "cell").replace("Xrx", "Xcell")+row["include"])
        bindings.write_text('{"nets":{"A":"a","A":"b"}}')
        row = json.loads(invoke("spef", path, "--stitch", "wire", "--bindings", bindings, "--json", code=1))
        assert "repeated key" in row["error"]["message"]

    # Public example. Build a separate explicit tee inside the pipeline
    # from the circuit values, without any generated subcircuit or map.
    pipeline = (example/"path.cir").read_text()
    slot = '.include "path.inc"'
    plain, _ = solve(pipeline.replace(slot, ""))
    assert plain["near"] == plain["far"]
    actual = []
    for corner, values in [("min", (80, 75, 1100, 3, 8, 6, 30)),
                           ("typ", (120, 100, 1600, 4, 10, 8, 35)),
                           ("max", (180, 125, 2600, 5, 12, 10, 41))]:
        a, b, c, d, e, f, g = values
        control = pipeline.replace(slot, "").replace("Xnear mid", "Xnear left").replace("Xfar mid", "Xfar right")
        control = control.replace(".ends pipeline", f"""R1 mid t {a}
R2 t left {b}
R3 t right {c}
C1 mid 0 {d}f
C2 t 0 {e}f
C3 left 0 {f}f
C4 right 0 {g}f
.ends pipeline""")
        expected, _ = solve(control)
        path = example/"path.spef"
        inc = invoke("spef", path, "--corner", corner, "--stitch", "wires")
        link = read_spef(path, corner=corner).extract().stitch()
        assert link.deck == inc and link.nodes["path/tx:Y"] == "Xpath.mid"
        if corner == "typ":
            assert inc == (example/"path.inc").read_text()
        row, _ = solve(pipeline.replace(slot, inc))
        assert max(abs(row[k]-v) for k, v in expected.items()) < 1e-16, (row, expected)
        actual.append(row["far"])
    assert actual[2] > actual[1] > actual[0] > plain["far"]

    # A topology change must validate targets again on every binding.
    # Failure must not poison the next edit or revert to ideal wiring.
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"conditional.cir"
        path.write_text(".param mode=1\n"+deck.replace("Xrx y x sink",
                        ".if (mode)\nXrx y x sink\n.else\nXrx x y sink\n.endif"))
        cases = ["", "Xwire.R32.r=2k", "mode=0", ""]
        request = "".join(f"c{i} {path if not i else '-'} {arg}\n" for i, arg in enumerate(cases))
        proc = subprocess.run([exe, "--batch", "--reuse"], input=request, capture_output=True,
                              text=True, timeout=15)
        rows = [json.loads(line) for line in proc.stdout.splitlines()]
        assert len(rows) == 4 and rows[2]["error"]["code"] == "E_STITCH", (proc, rows)
        assert rows[0]["results"] == rows[3]["results"]
        assert math.isclose(rows[1]["results"]["va"]["value"], .5), rows[1]
