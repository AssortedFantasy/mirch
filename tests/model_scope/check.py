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
        ("Bbad p n v={v(p)+}", "E_SYNTAX"),
        ("Ebad p n n 0", "E_SYNTAX"),
        ("Gbad p n poly(1) p n 0", "E_POLY"),
        ("Fbad p n Vctl {1+}", "E_PARAM"),
        ("Jbad p n n", "E_SYNTAX"),
        ("Kbad L1 L2 {1+}", "E_PARAM"),
        ("Nbad p m area=", "E_SYNTAX"),
        ("Sbad p n p n relay unknown", "E_SUBCKT"),
        ("Wbad p n Vctrl", "E_SYNTAX"),
        ("Tbad p n n p z0=50", "E_SYNTAX"),
        ("Ybad D1 cth=5n", "E_SYNTAX"),
        ("??? p n invalid", "E_SUBCKT"),
        (".op", "E_LIBRARY"),
        (".control\n.endc", "E_SUBCKT"),
    ]:
        inner.write_text(INNER + malformed + "\n")
        problem = run(design, error=code)
        assert str(inner) in problem["error"]["message"], (malformed, problem)
    # Syntax alone suffices, even for parametric tables, unresolved control
    # names and unavailable external models. No instantiation is needed.
    inner.write_text(INNER + """B1 p n V={if(v(p)>0,1,1/0)}
E1 p n table {v(p,n)} = (lo,0) (hi,1)
G1 p n poly(1) (p,n) 0 {scale}
H1 p n Vsense 3
J1 p n 0 njf
K1 L1 L2 .9
N1 p vendor area={pad}
S1 p n p n relay off
W1 p n Vcontrol rs on
T1 p 0 n 0 z0=50 td={flight}
Y1 D1 rth=1k
C1 p n {val} capmodel
""")
    assert run(design)["results"] == nominal
    inner.write_text(INNER)
    for forbidden in ("Rleak a 0 1k", "Xleak a 0 pack", ".tran to=1u"):
        cards.write_text(PACK + GLOBAL + forbidden + "\n")
        run(design, error="E_LIBRARY")

    # A rejected arm has a separate namespace. Check its syntax, but
    # never look up its model, evaluate the division or draw a sample.
    inactive = """.if {vt>0}
.subckt choice p n
R1 p n 1k
.ends choice
.elseif {1/0}
.subckt choice p n
.param random=agauss(1,.1,3)
X1 p n absent
.ends choice
.endif
"""
    cards.write_text(GLOBAL + inactive)
    assert run(design)["results"] == nominal
    for malformed, code in [
        (inactive.replace("X1 p n absent", ".model spare nmos vto={1+}"), "E_PARAM"),
        (inactive.replace("absent\n.ends choice", "absent\n.ends stray"), "E_SUBCKT"),
        (inactive.replace("{1/0}", "{1+}"), "E_PARAM"),
        (inactive.replace(".endif", ".param no=\n.endif"), "E_SYNTAX"),
        (inactive.replace(".endif", ".model bad nmos kp={1+}\n.endif"), "E_PARAM"),
    ]:
        cards.write_text(GLOBAL + malformed)
        run(design, error=code)


def resample(root):
    # Each corner has a different dependency tree. Swap sections and
    # seeds together, then compare the frozen request with a fresh load.
    (root / "views.lib").write_text(""".lib tt
.include fast.inc
.endl
.lib ss
.include slow.inc
.endl
""")
    for file, vt in [("fast.inc", .4), ("slow.inc", .6)]:
        (root / file).write_text(f".param vt=agauss({vt},.03,3)\n" + GLOBAL +
                                 ".subckt private p\nR1 p 0 1k\n.ends\n")
    deck = root / "seeded.mi"
    deck.write_text('models fast from "views.lib" section tt\nmodels slow from "views.lib" section ss\n' + TWO)
    edits = "fast.section=ss slow.section=tt"
    rows = stream(root, ["seeded.mi --seed 1", f"- {edits} --seed 2",
                         f"seeded.mi {edits} --seed 2", "- --seed 1", "- --seed 2",
                         "- fast.section=missing"])
    assert rows[-1]["error"]["code"] == "E_LIBRARY", rows[-1]
    a, b, c, d, e = (r["results"] for r in rows[:-1])
    assert b == c and a == d and a != e, rows
    assert math.isclose(e["ia"]["value"] * 2, b["ib"]["value"], rel_tol=1e-12)
    assert math.isclose(e["ib"]["value"], b["ia"]["value"] * 2, rel_tol=1e-12)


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

    # At the shared endpoint, ngspice47 takes the last declared match.
    # A true guard and an include must preserve the original order.
    first, second = public.splitlines(keepends=True)
    (root / "later.inc").write_text(second)
    for guarded in (".if 1\n" + first + ".endif\n.include later.inc\n",
                    first + ".if 1\n" + second + ".endif\n"):
        (root / "family.inc").write_text(".bins nd ngspice47\n" + guarded + private)
        assert run("--inspect", top, "device.w=1um")["devices"][-1]["model"] == "kit.nd.2"
        actual = run(top, "device.w=1um")["results"]["current"]["value"]
        assert math.isclose(actual, expected[1], rel_tol=1e-11), actual


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp))
        resample(Path(tmp))
        if run("--version", "--json")["models"]["bsim4"]:
            bins(Path(tmp))
