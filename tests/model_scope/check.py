"""Adversarial checked imports. The control deck contains no subcircuits or includes."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


EXE = Path(sys.argv[1]).resolve()


def run(*args, error=None):
    p = subprocess.run([EXE, *args], capture_output=True, text=True, timeout=10)
    row = json.loads(p.stdout)
    if error:
        assert p.returncode and row["status"] == "invalid" and row["solve"] == "not_run", (args, row)
        assert row["error"]["code"] == error, (args, row)
    else:
        assert not p.returncode, (args, p.stderr)
    return row


def stream(root, requests):
    text = "".join(f"i{i} {case}\n" for i, case in enumerate(requests))
    p = subprocess.run([EXE, "--stream", "--reuse", "--record"], cwd=root, input=text,
                       capture_output=True, text=True, timeout=10)
    rows = [json.loads(line) for line in p.stdout.splitlines()]
    assert [r["case"] for r in rows] == [f"i{i}" for i in range(len(requests))], p
    assert p.returncode == 1, p  # Each batch contains one deliberately rejected edit.
    return rows


TWO = """net a, b
left = V(a, 0, 1V)
right = V(b, 0, 1V)
first = MOS(d=a, g=a, s=0, b=0, model=fast.mn, w=1um, l=1um)
second = MOS(d=b, g=b, s=0, b=0, model=slow.mn, w=2um, l=1um)
point = op()
ia = point.i(left.p)
ib = point.i(right.p)
"""

MIXED = """models fast from "lib/views.lib" section typical
models slow from "lib/views.lib" section slow
"""

# The same private model, parameter and subcircuit names are legal in
# both packages. Their contents must never escape into the global index.
PACK = """.func twice(z) {2*z}
.subckt pack p n vt=.94
.include private/inner.inc
.ends pack
.subckt other p n vt=.91
.include private/inner.inc
.ends other
.subckt declarations p n
.model mn nmos vto=.98 kp=20u
.ends declarations
"""

# Private declarations may still call global functions. Both a device
# value and a model field need this scope during the syntax-only pass.
INNER = """.model MN nmos (vto={vt} kp={twice(15u)})
Rload p n {twice(1k)}
.param hidden=.97
.model spare nmos (vto={hidden} kp=1u)
.subckt cell p n vt=.93
.model mn nmos vto={vt} kp=100u
Mn p p n n mn w=2u l=1u
.ends cell
Xcell p n cell
"""

GLOBAL = ".model mn nmos level=1\n+ vto={vt} kp=200u\n"


def check(root):
    folder = root / "lib"
    (folder / "private").mkdir(parents=True)
    library = folder / "views.lib"
    cards = folder / "cards.inc"
    inner = folder / "private" / "inner.inc"
    library.write_text(""".lib typical
.param vt=.4
.include cards.inc
.endl
.lib slow
.param vt=.6
.include cards.inc
.endl
.lib swift
.param vt=.2
.include cards.inc
.endl
.lib unused
.include absent.inc
.endl
""")
    cards.write_text(PACK + GLOBAL)
    inner.write_text(INNER)
    design = root / "design.mi"
    design.write_text(MIXED + TWO)
    control = root / "control.mi"
    (root / "a.inc").write_text(".model a nmos vto=.4 kp=200u\n.model b nmos vto=.6 kp=200u\n")

    def explicit(a, b):
        body = TWO.replace("fast.mn", "ref." + a).replace("slow.mn", "ref." + b)
        control.write_text('models ref from "a.inc"\n' + body)
        return run(control)["results"]

    nominal = explicit("a", "b")
    swapped = explicit("b", "a")
    # Diode-connected level 1 in saturation, I = -kp*(W/L)*(1-Vt)^2/2.
    for results, currents in [(nominal, (-36e-6, -32e-6)), (swapped, (-16e-6, -72e-6))]:
        for key, value in zip(("ia", "ib"), currents, strict=True):
            assert results[key]["unit"] == "A" and results[key]["status"] == "ok", results
            assert math.isclose(results[key]["value"], value, rel_tol=1e-12), results

    assert run(design)["results"] == nominal
    info = run("--inspect", design)
    assert len(info["devices"]) == 4, info["devices"]
    for name in ("first", "second"):
        assert info["occurrences"][name]["definition"] == f"{cards}:{len(PACK.splitlines())+1}:1", info["occurrences"][name]
    edits = "fast.section=slow slow.section=typical"
    assert run(design, *edits.split())["results"] == swapped
    strict = root / "strict.mi"
    strict.write_text(MIXED.replace("section typical", "section typical strict") + TWO)
    clean = root / "clean.mi"
    clean.write_text(control.read_text().replace('"a.inc"', '"a.inc" strict'))
    assert run(clean)["results"] == swapped
    rows = stream(root, ["design.mi", "- " + edits, "- fast.section=swift",
                         "- slow.section=swift", "-", "strict.mi"])
    for row, expected in zip(rows[:-1], [nominal, swapped, None, None, nominal], strict=True):
        if expected is not None:
            assert row["results"] == expected, row
        paths = [f["path"] for f in row["record"]["inputs"]]
        assert str(inner.relative_to(root)) in paths, paths
    # A third section can replace either import independently.
    for index, (changed, fixed, current) in enumerate([("ia", "ib", -64e-6),
                                                       ("ib", "ia", -128e-6)], start=2):
        results = rows[index]["results"]
        assert results[fixed] == nominal[fixed], results
        assert math.isclose(results[changed]["value"], current, rel_tol=1e-12), results
    blocked = rows[-1]
    assert blocked["error"]["code"] == "E_LIBRARY" and blocked["solve"] == "not_run", blocked

    design.write_text(MIXED + TWO.replace("fast.mn", "fast.spare"))
    run(design, error="E_MODEL")
    design.write_text(MIXED + TWO)
    cards.write_text(PACK + GLOBAL.replace("{vt}", "{hidden}"))
    run(design, error="E_PARAM")
    cards.write_text(PACK + GLOBAL)
    for malformed, code in [
        (".model mn nmos vto=.2", "E_DUPLICATE"),
        (".param hidden=.91", "E_DUPLICATE"),
        (".subckt cell q\n.ends cell", "E_DUPLICATE"),
        (".subckt broken p p\n.ends broken", "E_SUBCKT"),
        (".subckt unclosed p", "E_LIBRARY"),
        (".ends pack", "E_SUBCKT"),
        (".model bad nmos (vto=)", "E_SYNTAX"),
        (".model bad nmos (vto={1+})", "E_PARAM"),
        ("Rarity p n {twice(1k,2k)}", "E_PARAM"),
        (".param broken=", "E_SYNTAX"),
        ("Xbad p n cell z=", "E_SYNTAX"),
        ("Rbad p n", "E_SUBCKT"),
        ("Cbad p n 1u 2u", "E_SUBCKT"),
        ("Vbad p", "E_SYNTAX"),
        ("??? p n invalid", "E_SUBCKT"),
        (".op", "E_LIBRARY"),
        (".control\n.endc", "E_SUBCKT"),
    ]:
        inner.write_text(INNER + malformed + "\n")
        problem = run(design, error=code)
        assert str(inner) in problem["error"]["message"], (malformed, problem)
    inner.write_text(INNER)
    for forbidden in ("Rleak a 0 1k", "Xleak a 0 pack", ".tran to=1u"):
        cards.write_text(PACK + GLOBAL + forbidden + "\n")
        run(design, error="E_LIBRARY")


def bins(root):
    # A private third bin would wrongly make the 2.1 um edit legal.
    # Check the selected identity and replay a separately pinned card.
    card = ".model nd.{} nmos level=54 version=4.8.3 lmin=100n lmax=300n wmin={} wmax={} vth0={}\n"
    public = card.format(1, "500n", "1u", ".3") + card.format(2, "1u", "2u", ".8")
    private = ".subckt custom p n\n" + card.format(1, "500n", "1u", ".9")
    private += card.format(3, "2u", "4u", ".2") + "Mlocal p p n n nd w=1u l=180n\n.ends custom\n"
    (root / "family.inc").write_text(public + private)
    top = root / "family.mi"
    top.write_text("""models kit from "family.inc"
net a
supply = V(a, 0, 1V)
device = MOS(d=a, g=a, s=0, b=0, model=kit.nd, w=999nm, l=180nm)
bias = op()
current = bias.i(supply.p)
""")
    control = root / "pin.cir"
    expected = []
    requests = ["family.mi"]
    for width in (999, 1000, 1001):
        name, threshold = ("nd.1", ".3") if width < 1000 else ("nd.2", ".8")
        edit = f"device.w={width}nm"
        info = run("--inspect", top, edit)
        assert info["devices"][-1]["model"] == "kit." + name, (width, info)
        control.write_text(f""".model pinned nmos level=54 version=4.8.3 vth0={threshold}
V1 a 0 1
M1 a a 0 0 pinned w={width}n l=180n
.op
.measure current i(V1)
""")
        target = run(control)["results"]["current"]["value"]
        assert target < 0, target
        expected.append(target)
        if width > 999:
            requests.append("- " + edit)
    assert expected[0] < expected[1]
    rows = stream(root, requests + ["- device.w=2.1um", "-"])
    assert rows[-2]["error"]["code"] == "E_BIN" and rows[-2]["solve"] == "not_run", rows[-2]
    for row, target in zip(rows[:3] + rows[-1:], expected + expected[:1], strict=True):
        actual = row["results"]["current"]["value"]
        assert math.isclose(actual, target, rel_tol=1e-11), (row, target)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp))
        if run("--version", "--json")["models"]["bsim4"]:
            bins(Path(tmp))
