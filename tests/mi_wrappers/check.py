"""Checked SPICE component imports, replay and independent geometry controls."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

MIRCH = Path(sys.argv[1]).resolve()
EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "mi" / "wrappers" / "bias.mi"


def run(*args, error=None, batch=None):
    cmd = [MIRCH, *args]
    p = subprocess.run(cmd, input=batch, text=True, capture_output=True, timeout=20)
    if batch:
        return [json.loads(line) for line in p.stdout.splitlines()]
    record = json.loads(p.stdout)
    if error:
        assert p.returncode and record["error"]["code"] == error, (args, record)
        assert record["solve"] == "not_run", record
    else:
        assert p.returncode == 0, (cmd, p.stderr[:500])
    return record


def independent_sections(root):
    # Device corner and load corner can coincide or cross. A repeated
    # declaration in the same mode is still an error.
    path = root/'separate.mi'
    (root/'process.lib').write_text("".join(f""".lib {section}
.model rm r rsh={r}
.subckt load plus minus
R0 plus minus {r}
.ends load
.endl {section}
""" for section,r in [('tt',1000),('high',2000)]))
    text = """models sheet from "process.lib" section tt
components fab from "process.lib" section tt
net rail,tap
source = V(rail,0,1V)
top = R(rail,tap,model=sheet.rm,l=1um,w=1um)
bottom = fab.load(plus=tap,minus=0)
dc = op()
v = dc.v(tap)
"""
    path.write_text(text)
    cases = [('tt','tt',.5),('high','tt',1/3),('tt','high',2/3),('high','high',.5)]
    rows = ''.join(f'r{i} {json.dumps(str(path)) if i==0 else "-"} sheet.section={s} fab.section={f}\n'
                   for i,(s,f,_) in enumerate(cases))
    for item,(s,f,value) in zip(run('--batch','--reuse','--record',batch=rows),cases,strict=True):
        assert math.isclose(item['results']['v']['value'],value,rel_tol=1e-13),item
        bound = item['record']['experiment']['model_imports']
        assert (bound['sheet']['section'],bound['fab']['section'])==(s,f)
    path.write_text(text.replace('models sheet','components sheet'))
    run(path,error='E_DUPLICATE')
    path.write_text(text.replace('models sheet','models fab'))
    run(path,error='E_DUPLICATE')


def core(root):
    # Native pin order deliberately differs from MOS order. A forward X
    # reference and two instances exercise local-card shadowing and scaling.
    lib = root / "cells.lib"
    lib.write_text(""".model nch nmos vto=.99 kp=1u
.subckt stage S G B D size=2 turn=.5
Xleaf D G S B leaf w={size} vt={turn}
.ends stage
.subckt leaf d g s b vt=.45
+
.param w=1 l=1
.model nch nmos vto={vt} kp=200u
Mch d g s b nch w={w} l={l}
.ends leaf
""")
    top = root / "bias.mi"
    text = """components kit from "cells.lib" units(w=1um, size=1um, vt=1V, turn=1V) scale 1um
net gate, left, right
bias = V(gate,0,1V)
a = V(left,0,1V)
b = V(right,0,1V)
dut = kit.stage(G=gate,D=left,S=0,B=0)
other = kit.stage(G=gate,D=right,S=0,B=0,turn=600mV)
dc = op()
ia = dc.i(a.p)
ib = dc.i(b.p)
"""
    top.write_text(text)
    for edits, expected in [((), -50e-6), (("dut.size=3um",), -75e-6), (("dut.turn=400mV",), -72e-6)]:
        result = run(top, *edits)["results"]
        # Both MOS devices are saturated. I = -kp (W/L) (1 - Vt)^2 / 2.
        assert math.isclose(result["ia"]["value"], expected, rel_tol=1e-11), result
        assert math.isclose(result["ib"]["value"], -32e-6, rel_tol=1e-11), result
    info = run("--inspect", top)
    device = info["devices"][-2]
    assert device["name"] == "dut.Xleaf.Mch" and device["pins"] == ["left", "gate", "0", "0"]
    assert device["w"] == 2e-6 and device["l"] == 1e-6
    assert info["occurrences"][device["name"]]["definition"] == f"{lib}:8:1"
    assert info["bindings"]["dut.Xleaf.l"]["value"] == 1e-6
    run(top, "dut.Xleaf.l=1", error="E_UNIT")
    # A direct edit to a private geometry parameter uses the import scale,
    # just like a checked argument. Doubling L halves the saturated current.
    current = run(top, "dut.Xleaf.l=2um")["results"]["ia"]["value"]
    assert math.isclose(current, -25e-6, rel_tol=1e-11), current
    run(top, "dut.size=2V", error="E_UNIT")
    run(top, "dut.Xleaf.Mch.w=1", error="E_UNIT")
    for old, new, error in [
        ("size=1um", "unknown=1um", "E_FIELD"),
        ("turn=1V", "turn=1V, TURN=1V", "E_DUPLICATE"),
        ("scale 1um", "scale 1V", "E_UNIT"),
        ("G=gate,D=left", "G=gate", "E_BIND"),
        ("S=0,B=0", "S=0,B=0,unknown=1", "E_FIELD"),
    ]:
        top.write_text(text.replace(old,new))
        run(top,error=error)
    top.write_text(text)
    lib.write_text(lib.read_text() + "Rleak left 0 1\n")
    run(top,error="E_LIBRARY")


def unused(root):
    lib = root / "inactive.lib"
    top = root / "unused.mi"
    top.write_text("""models p from "inactive.lib"
net n
src = V(n,0,1V)
fet = MOS(d=n,g=n,s=0,b=0,model=p.nch,w=1um,l=1um)
bias = op()
current = bias.i(src.p)
""")
    for body, code in [("R1 a b r=1 r=2","E_DUPLICATE"), ("C1 a b cap=1 cap=2","E_DUPLICATE"),
                       ("R1 a b {1*} 2k","E_PARAM"), ("V1 a b pwl(0 1 2)","E_SUBCKT"),
                       ("I1 a b sin(1)","E_SUBCKT")]:
        lib.write_text(f".model nch nmos vto=.5 kp=200u\n.subckt bad a b\n{body}\n.ends bad\n")
        run(top,error=code)


def shadowed_function(root):
    # Falling back to the built-in sqrt changes a 1 Mohm load into 1 kohm.
    (root / "shadow.lib").write_text(""".func sqrt(x) {x}
.subckt tap p n
R1 p n 'sqrt(1Meg)'
.ends
""")
    native = root / "shadow.cir"
    native.write_text(""".include shadow.lib
V1 n 0 1
X1 n 0 tap
.op
.measure supply i(V1)
""")
    assert run(native)["results"]["supply"]["value"] == -1e-6
    checked = root / "shadow.mi"
    checked.write_text("""components fab from "shadow.lib" spice
net n
drive = V(n, 0, 1V)
dut = fab.tap(p=n,n=0)
bias = op()
supply = bias.i(drive)
""")
    assert run(checked)["results"]["supply"]["value"] == -1e-6

    # A local scale is the argument, while scale inside the function
    # belongs to the declaring file. Check device and private card fields.
    lib = root / "shadow.lib"
    lib.write_text(""".param scale=2
.func ratio(x) {scale*x}
.subckt tap p n scale=3
R1 p n 'ratio(scale)*1k'
.model mn nmos vto=.5 kp={ratio(scale)*1u}
M1 p p n n mn w=1u l=1u
.ends
""")
    for scale in (3, 4, 3):
        result = run(checked, f"dut.scale={scale}")["results"]["supply"]["value"]
        expected = -1/(2*scale*1000) - 0.5*(2*scale*1e-6)*.5**2
        assert math.isclose(result,expected,rel_tol=1e-12), result
    # Tracking the caller's arguments also prevents a partial slope when
    # the same edit changes the local model via a user-defined function.
    lib.write_text(lib.read_text().replace("'ratio(scale)*1k'", "1k"))
    run("sensitivity","--json","--wrt","dut.scale",checked,error="E_SENSITIVITY")
    lib.write_text(lib.read_text().replace("ratio(scale)*1u","ratio(scale,1)*1u"))
    run(checked,error="E_PARAM")


def passive_coefficients(root):
    lib = root / "passives.lib"
    top = root / "passives.mi"
    # Numeric node spellings remain distinct across a local resistor
    # chain. Native instance TC1 overrides only TC1 of the shared card.
    lib.write_text(""".model sheet r res=1000 tc1=-.002 tc2=10u tnom=25
.subckt branch drive alpha=.001
R1 drive 1 sheet tc1={alpha}
R2 1 01 sheet
R3 01 0 1k tce=.1 tnom=25
.ends branch
""")
    top.write_text("""components fab from "passives.lib" spice
net v
drive = V(v,0,1V)
dut = fab.branch(drive=v)
dc = op(temperature=348.15K)
flow = dc.i(drive)
""")
    for dt in (-65,0,50):
        exp = 1.01**(.1*dt)
        r = 1000*(2-.001*dt+2e-5*dt**2+exp)
        for name,slope in (("dut.alpha",1000*dt),
                           ("dut.R3.tce",1000*exp*dt*math.log1p(.01)),
                           ("dut.R3.tnom",-100*exp*math.log1p(.01))):
            row = run("sensitivity",top,"--json","--wrt",name,f"dc.temperature={dt+298.15}K")
            result = row["results"]["flow"]
            assert math.isclose(result["value"],-1/r,rel_tol=1e-12), (dt,result,r)
            assert math.isclose(result["derivatives"][name],slope/r**2,rel_tol=1e-12), (dt,result,slope)
    lib.write_text(lib.read_text().replace("tc1={alpha}","tce={alpha}"))
    run(top,error="E_MODEL")
    top.write_text("""net v
drive = V(v,0,1V)
load = R(v,0,2kOhm,tc1=.001[1/K],tc2=1e-5[1/K^2],tnom=298.15K)
dc = op(temperature=348.15K)
flow = dc.i(drive)
""")
    vals = run("sensitivity",top,"--json","--wrt","load.tc2")["results"]["flow"]
    assert math.isclose(vals["derivatives"]["load.tc2"],50**2/(2000*1.075**2))
    top.write_text(top.read_text().replace(".001[1/K]",".001"))
    run(top,error="E_UNIT")


def wrapper_sensitivity(root):
    lib = root / "resistance.lib"
    top = root / "resistance.mi"
    top.write_text("""components kit from "resistance.lib" spice
net a
v = V(a,0,1V)
dut = kit.tap(p=a)
dc = op()
i = dc.i(v.p)
""")

    def model(expression):
        lib.write_text(f""".subckt tap p x=2
.param r={{1k*({expression})}}
R1 p 0 {{r}}
.ends
""")

    args = ("sensitivity", top, "--json", "--wrt", "dut.x")
    # I = -1/R, dI/dx = R'/R^2. SPICE evaluates magnitude powers
    # left to right, including signed exponents and negative bases.
    for expr, r, slope in [
        ("X**2", 4, 4), ("x*x", 4, 4), ("x^2**3", 64, 192),
        ("(x-4)^3", 8, -12), ("x**-2", .25, -.25),
        ("2**x", 4, 4*math.log(2)), ("x**x", 4, 4*(1+math.log(2))),
        ("1+(x-2)^2+x/2", 2, .5),
        ("max(2,x,3*x)",6,3), ("min(x,2*x,2*x-2+2)",2,1),
        ("min(max(x,1),x,4)",2,1), ("ln(x)+log(x)",2*math.log(2),1),
        ("1+MAX(0,x-3)+x",3,1),
    ]:
        model(expr)
        row = run(*args)
        field = row["derivative_scope"]["binding"]["field_derivatives"]["dut.R1.value"]
        assert math.isclose(field, slope*1000, rel_tol=1e-13), (expr, row)
        current = row["results"]["i"]
        assert math.isclose(current["value"], -1e-3/r, rel_tol=1e-13), (expr, row)
        assert math.isclose(current["derivatives"]["dut.x"], 1e-3*slope/r**2,
                            rel_tol=1e-13), (expr, row)
    for expr in ("x>1?x:1/0", "if(x,1,x)", "1+x%2", "1+(x-2)**1", "1+!x",
                 "1+(x*1e-200)**2", "max(2,x)", "min(2*x,6-x)"):
        model(expr)
        run(top)
        error = run(*args, error="E_SENSITIVITY")["error"]
        assert f"{lib}:2:" in error["message"] and expr in error["message"], error
    # A same-named .func shadows the builtin even when its formula
    # happens to agree at the evaluation point.
    model("max(x,1)")
    lib.write_text(".func max(a,b) {2*b}\n"+lib.read_text())
    run(top)
    run(*args,error="E_SENSITIVITY")
    # Ordinary evaluation errors still take precedence over derivatives.
    model("x**")
    run(*args, error="E_PARAM")

    # Measure the derivative per metre even though the arithmetic sees
    # a width in micrometres. At 2 um the resistor is 4 kohm.
    model("w**2")
    lib.write_text(lib.read_text().replace("x=2", "w=1"))
    top.write_text(top.read_text().replace(" spice", " scale 1um").replace("p=a", "p=a,w=2um"))
    row = run("sensitivity", top, "--json", "--wrt", "dut.w")
    assert math.isclose(row["results"]["i"]["derivatives"]["dut.w"], 250, rel_tol=1e-13), row


def substrate(root):
    # Only the four-terminal transistor sees the substrate AC drive.
    # The third transistor has a positional area, not a substrate.
    (root / "junctions.inc").write_text(""".model cell npn cjs=2p
.subckt test c b e body n=3
Q1 c b e body cell {n}
Q2 c b e cell 2
Q3 c b e cell area=4
.ends
""")
    deck = root / "junction.mi"
    deck.write_text("""components fab from "junctions.inc" spice
net sub
drive = V(sub,0,0V,ac=1V)
part = fab.test(c=0,b=0,e=0,body=sub)
ac1 = ac(freq=1MHz)
coupling = mag(ac1.i(drive.p))
""")
    for args, area in [((),3), (("part.n=5",),5)]:
        value = run(deck,*args)["results"]["coupling"]["value"]
        assert math.isclose(value,math.tau*1e6*area*2e-12,rel_tol=1e-10), value


def scaled_geometry(root):
    # The drain uses explicit physical fields, the source computes the same
    # diffusion from a 200 nm extension. A DC current alone can miss bad areas.
    lib = root / "scaled.lib"
    lib.write_text(""".model nch nmos level=54 version=4.8.3 vth0=.4
.subckt cell d g w=1 l=.1 ad=.2 pd=2.4
M1 d g 0 0 nch w={w} l={l} ad={ad} pd={pd} as={w*.2} ps={2*(w+.2)}
.ends cell
""")
    top = root / "scaled.mi"
    deck = """components kit from "scaled.lib" scale 1um
net d, g
vd = V(d,0,1V)
vg = V(g,0,.7V)
dut = kit.cell(d=d,g=g,w=2um,l=200nm,ad=.4[um^2],pd=4.4um)
dc = op()
id = dc.i(vd.p)
"""
    top.write_text(deck)
    leaf = run("--inspect", top)["devices"][-1]
    assert leaf["w"] == 2e-6 and math.isclose(leaf["l"], 2e-7, rel_tol=1e-14), leaf
    for key, expected in (("ad",4e-13), ("as",4e-13), ("pd",4.4e-6), ("ps",4.4e-6)):
        assert math.isclose(leaf["parameters"][key], expected, rel_tol=1e-14), leaf
    # The same wrapper can accept metres for one field and convert it
    # internally. Explicit units override only the declared parameter.
    original = run(top)["results"]["id"]["value"]
    lib.write_text(lib.read_text().replace("l={l}", "l={l*1Meg}"))
    top.write_text(deck.replace("scale 1um", "units(l=1m) scale 1um"))
    converted = run(top)["results"]["id"]["value"]
    assert math.isclose(original, converted, rel_tol=1e-12), (original, converted)


def compact(root):
    def check(total_nm, fingers, corner="typical", temp=27):
        # Write an independently chosen single card with literal geometry.
        # This control has no bins, wrapper arithmetic or section selector.
        width_nm = total_nm // fingers
        assert width_nm * fingers == total_nm
        wide = width_nm >= 1000
        vth = (600 if wide else 300) + (100 if corner == "slow" else 0)
        area = width_nm * 150
        perimeter = 2 * (width_nm + 150)
        deck = root / "direct.cir"
        deck.write_text(f""".model direct nmos level=54 version=4.8.3 vth0={vth}m
Vg g 0 1
Vd d 0 1
M1 d g 0 0 direct w={width_nm}n l=180n m={fingers}
+ ad={area}e-18 as={area}e-18 pd={perimeter}n ps={perimeter}n
.temp {temp}
.op
.measure id i(Vd)
""")
        expected = run(deck)["results"]["id"]["value"]
        edits = [f"dut.total={total_nm}nm",f"dut.fingers={fingers}",f"fab.section={corner}",
                 f"dc.temperature={temp+273.15:g}K"]
        info = run("--inspect",EXAMPLE,*edits)
        leaf = info["devices"][-2]
        assert leaf["model"] == ("fab.nd.2" if wide else "fab.nd.1"), leaf
        assert leaf["version"] == "4.8.3" and leaf["pins"] == ["out","gate","0","0"]
        assert leaf["parameters"]["m"] == fingers and leaf["w"] == width_nm / 1e9
        for field, value in [("ad",area/1e18),("as",area/1e18),
                             ("pd",perimeter/1e9),("ps",perimeter/1e9)]:
            assert math.isclose(leaf["parameters"][field],value,rel_tol=1e-14), leaf
            assert info["bindings"]["dut.M1."+field]["dependencies"] == ["dut.width"]
        assert info["bindings"]["dut.width"]["dependencies"] == ["dut.total","dut.fingers"]
        answer = run(EXAMPLE,*edits)["results"]
        assert math.isclose(answer["id"]["value"],expected,rel_tol=1e-12), (edits, answer, expected)
        return " ".join(edits), answer

    base = run(EXAMPLE)["results"]
    edits = [check(*case) for case in [(1600,2),(2400,2),(2400,3),(1998,2),(2000,2),(2002,2)]]
    assert all(value["reference_id"] == base["reference_id"] for _,value in edits)
    assert edits[0][1] == base
    assert math.isclose(edits[2][1]["id"]["value"],1.5*base["id"]["value"],rel_tol=1e-12)
    rows = [("",base),*edits[1:3],("dut.total=5um","E_BIN"),("",base),
            *edits[3:],check(2400,2,"slow"),check(1600,2,"typical",80),
            ("dut.fingers=2.5","E_RANGE"),("dut.total=1V","E_UNIT"),("",base)]
    batch = "".join(f'c{i} {json.dumps(str(EXAMPLE)) if not i else "-"} {edit}\n'
                    for i,(edit,_) in enumerate(rows))
    replay = run("--batch","--reuse","--record",batch=batch)
    for record,(edit,expected) in zip(replay,rows,strict=True):
        if isinstance(expected,str):
            assert record["solve"] == "not_run" and record["error"]["code"] == expected, record
        else:
            assert record["results"] == expected, (edit,record["results"],expected)
            assert len(record["record"]["inputs"]) == 3
    assert replay[8]["record"]["experiment"]["model_imports"]["fab"]["section"] == "slow"


with tempfile.TemporaryDirectory() as folder:
    core(Path(folder))
    independent_sections(Path(folder))
    substrate(Path(folder))
    unused(Path(folder))
    shadowed_function(Path(folder))
    wrapper_sensitivity(Path(folder))
    passive_coefficients(Path(folder))
    if run("--version","--json")["models"]["bsim4"]:
        scaled_geometry(Path(folder))
        compact(Path(folder))
