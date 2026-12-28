"""Exercise scope, topology, batch rebinding and symbolic replication."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from conditional import conditional
from indexed import cmos, indexed


def run(deck, *args, error="", detail=""):
    path = ROOT / "top.cir"
    path.write_text(deck)
    command = [BIN, path, *args]
    p = subprocess.run(command, capture_output=True, timeout=5, text=True)
    row = json.loads(p.stdout)
    if error:
        if (p.returncode and row.get("status") == "invalid" and row["error"]["code"] == error
                and detail in row["error"]["message"]):
            return
    elif p.returncode == 0 and not p.stderr:
        return row
    raise AssertionError(f"Expected {error or 'success'} {detail}, got {p.stdout}{p.stderr}\n{args}\n{deck}")


def expect(row, name, value, rel=2e-13):
    result = row["results"][name]
    if result["status"] != "ok" or not math.isclose(result["value"], value, rel_tol=rel):
        raise AssertionError(f"{name} expected {value:.17g} at relative error {rel}, got {result}")


def includes():
    lib = ROOT / "lib"
    lib.mkdir()
    cells = lib / "cells.inc"
    cells.write_text(""".subckt divide a b params: top=1k
Vsense a s 0
Rtop s tap {top}
Rbot tap b {bottom}
.ends DIVIDE
""")
    (lib / "wrappers.inc").write_text(""".subckt wrap pos neg params: top=1k
.param local={top}
Xdiv pos neg divide top = {local}
.ends
.include cells.inc
""")
    deck = """V1 rail 0 1
Xleft rail 0 wrap
Xright rail 0 WRAP params: TOP={top}
.param top=2k bottom=1k
.include "lib/wrappers.inc"
.op
.measure left v(Xleft.Xdiv.tap)
.measure delta v(xLeft.xdiv.Tap,XRIGHT.XDIV.tap)
.measure through i(Xright.Xdiv.Vsense)
.measure total i(V1)
"""
    cases = [
        ("", 1000, 2000),
        ("top=3k", 1000, 3000),
        ("Xleft.Top=7k xRIGHT.xdiv.top=5k", 7000, 5000),
        ("Xleft.local=2k Xleft.Xdiv.Rtop.r=500 Xright.top=4k", 500, 4000),
        ("Xleft.Xdiv.missing=9k", None, None),
        ("", 1000, 2000),
    ]
    path = ROOT / "top.cir"
    path.write_text(deck)
    lines = "".join(f"c{i} {path} {args}\n" for i, (args, _, _) in enumerate(cases))
    p = subprocess.run([BIN, "--batch"], text=True, capture_output=True, input=lines, timeout=5)
    batch = list(map(json.loads, p.stdout.splitlines()))
    if len(batch) != len(cases) or p.returncode == 0:
        raise AssertionError(f"Wrong batch length or status {p}")
    for i, ((args, l, r), row) in enumerate(zip(cases, batch)):
        if row["case"] != f"c{i}":
            raise AssertionError(f"Batch ordering changed at {row}")
        if l is None:
            if row["error"]["code"] != "E_OVERRIDE":
                raise AssertionError(f"Unknown override accepted {row}")
            continue
        expect(row, "left", 1000 / (l+1000))
        expect(row, "delta", 1000 / (l+1000) - 1000 / (r+1000))
        expect(row, "through", 1 / (r+1000))
        expect(row, "total", -1 / (r+1000) - 1 / (l+1000))
        flat = f"""V1 rail 0 1
Vl rail ls 0
Rl ls lt {l}
Rla lt 0 1000
Vr rail rs 0
Rr rs rt {r}
Rra rt 0 1000
.op
.measure left v(lt)
.measure delta v(lt,rt)
.measure through i(Vr)
.measure total i(V1)
"""
        if row["results"] != run(flat)["results"] or run(deck, *args.split())["results"] != row["results"]:
            raise AssertionError(f"Flattening or stale overrides in {args} {row}")
    devices = run(deck, "--inspect")["devices"]
    if (devices[2]["name"] != "Xleft.Xdiv.Rtop" or devices[2]["pins"] != ["Xleft.Xdiv.s", "Xleft.Xdiv.tap"]
            or devices[2]["origin"] != f"{cells}:3 in Xleft.Xdiv"):
        raise AssertionError(f"Lost path, pin or source span {devices[2]}")
    cells.write_text(cells.read_text().replace("{top}", "10kk"))
    run(deck, error="E_SCALE", detail=f"{cells}:3 in Xleft.Xdiv")


def nested():
    examples = Path(__file__).parent
    package = ROOT / "nested"
    package.mkdir()
    wrapper = package / "package.inc"
    leaf = package / "leg.inc"
    wrapper.write_text((examples / "nested/package.inc").read_text())
    leaf.write_text((examples / "nested/leg.inc").read_text())
    deck = (examples / "nested.cir").read_text()
    probes = [s for n in "abcd" for s in ("--ask", f"{n} v({n})")]

    # A 1 V source and four 1 kΩ loads. A global definition must never
    # displace a closer one. Each invocation has its own parameter scope.
    def check(text, resistances, *args):
        row = run(text, *args, *probes)
        for n, r in zip("abcd", resistances, strict=True):
            expect(row, n, 1/(1+r))

    check(deck, (2, 3, 4, 7))
    check(deck, (1, 3, 4, 5), "Xfirst.r=1k", "r=5k")
    check(deck, (2, 6, 4, 7), "Xsecond.Xcall.Xtop.Rprivate.r=6k")
    device = next(d for d in run(deck, "--inspect")["devices"]
                  if d["name"] == "Xfirst.Xcall.Xtop.Rprivate")
    assert device["origin"] == f"{leaf}:2 in Xfirst.Xcall.Xtop", device

    # Two parents can include the same file independently. Neither leaks
    # its local name to a call at the top level.
    other = deck.replace(".subckt leg x y\nRother x y 4k\n.ends",
                         ".param r=4k\n.include nested/leg.inc")
    check(other, (2, 3, 4, 7))
    run(other.replace("Xfourth in d leg", "Xfourth in d wrapper"),
        error="E_SUBCKT", detail="undefined .subckt wrapper")
    run(other.replace(".include nested/leg.inc", ".include nested/leg.inc\n.include nested/leg.inc"),
        error="E_DUPLICATE", detail="duplicate .subckt leg")
    wrapper.write_text(wrapper.read_text().replace("wrapper x y", "wrapper x y r=9k"))
    check(deck, (9, 9, 4, 7))
    check(deck, (9, 8, 4, 7), "Xsecond.Xcall.r=8k")

    # A raw fragment also belongs to the enclosing definition. Check both
    # the private model and the parameter that sets its saturation current.
    leaf.write_text(".param di={leak}\n.model junction d (is={di})\n"
                    ".subckt branch p n\nD1 n p junction\n.ends\nXdie p n branch\n")
    pair = """V1 p 0 1
.subckt package p n leak=1n
.include nested/leg.inc
.ends
X1 p 0 package
X2 p 0 package leak=3n
.op
.measure a i(X1.Xdie.D1)
.measure b i(X2.Xdie.D1)
"""
    row = run(pair)
    expect(row, "a", -1e-9)
    expect(row, "b", -3e-9)
    for text, code, detail in [
        (".subckt leg a b\nXbad a b wrapper\n.ends", "E_SUBCKT", "recursive .subckt"),
        (".ends\n.subckt swapped a b", "E_SUBCKT", "unmatched .ends"),
        (".subckt leg a b\nR1 a b 1k", "E_SUBCKT", "missing .ends"),
        (".include leg.inc", "E_INCLUDE", "recursive include"),
        (".op", "E_SUBCKT", "unsupported within"),
        (".end", "E_SUBCKT", "unsupported within"),
        (".control\nshell ignored\n.endc", "E_SUBCKT", "unsupported within"),
        (".subckt leg a b\n" * 64, "E_SUBCKT", "nesting exceeds"),
    ]:
        leaf.write_text(text + "\n")
        run(deck, error=code, detail=detail)


def replicas():
    deck = """V1 rail 0 1
.subckt cell port r=1Meg
R1 port node {r}
C1 node 0 1p ic=0
.ends
.subckt group vin
Xinner vin cell
.ends
.parallel 1000000 rail
Xbank rail group
.endparallel
Xslow rail cell r=2Meg
.tran init=given to=5u
.measure t v(Xbank.Xinner.node) rise=1 level=0.5
.measure slow v(Xslow.node) rise=1 level=0.5
.measure charge i(V1) at=1u
"""
    for r in (1e6, 3e6):
        row = run(deck, f"Xbank.Xinner.r={r}")
        if row["stats"]["original_unknowns"] != 4:
            raise AssertionError(f"Expanded synchronized replicas {row}")
        expect(row, "t", math.log(2) * r * 1e-12)
        expect(row, "slow", math.log(2) * 2e-6)
        expect(row, "charge", -math.exp(-1e6/r) * 1e6/r - math.exp(-.5) * .5e-6)
    run(deck.replace("Xbank rail group", "Xbank bad group").replace(
        "Xslow rail", "Rcross rail bad 1k\nXslow rail"), error="E_PARALLEL")


def invalid():
    deck = """V1 rail 0 1
.subckt cell a b r=1k
R1 a mid {r}
R2 mid b 1k
.ends cell
X1 rail 0 cell
.op
"""
    for src, bad, code in [
        ("a b r=", "a A r=", "E_SUBCKT"),
        ("a b r=", "a 0 r=", "E_SUBCKT"),
        ("X1 rail", "X1", "E_SUBCKT"),
        ("X1 rail", "X1 rail 0 cell\nx1 rail", "E_DUPLICATE"),
        ("X1 rail", "X1 x1.mid", "E_SUBCKT"),
        ("V1 rail", "V1 x1.mid", "E_SUBCKT"),
        ("0 cell", "0 cell missing=1", "E_PARAM"),
        ("0 cell", "0 other", "E_SUBCKT"),
        ("0 cell", "0 cell r=1 R=2", "E_DUPLICATE"),
        ("R2 mid", "r1 mid", "E_DUPLICATE"),
        ("r=1k", "r={missing}", "E_PARAM"),
        ("r=1k", "r={q}\n.param q={r}", "E_PARAM"),
        ("a mid {r}", "a mid {r}k", "E_SUBCKT"),
        (".ends cell", ".ends other", "E_SUBCKT"),
        ("R2 mid b 1k", "X2 a b cell", "E_SUBCKT"),
    ]:
        run(deck.replace(src, bad), error=code)
    # The acyclic call graph contains 2**30 physical devices.
    chain = ".subckt s0 a\nR1 a 0 1k\n.ends\n" + "".join(
        f".subckt s{i+1} a\nX1 a s{i}\nX2 a s{i}\n.ends\n" for i in range(30))
    run(chain + "Xroot in s30\n.op\n", error="E_SUBCKT", detail="exceeds")


if __name__ == "__main__":
    BIN = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory() as folder:
        ROOT = Path(folder)
        includes()
        nested()
        conditional(BIN, ROOT, run, expect)
        replicas()
        invalid()
        indexed(run, expect)
        cmos(run, expect)
