"""Exercise front-end behavior without invoking a solver."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile


def run(binary, path, body, *args, error="", detail=""):
    path.write_text(body)
    cmd = [binary, "--inspect", path, *args]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=5)
    record = json.loads(p.stdout)
    if error:
        if (p.returncode and record.get("status") == "invalid"
                and record["error"]["code"] == error and detail in record["error"]["message"]):
            return record["error"]["message"]
        expected = f"{error} {detail}"
    elif p.returncode == 0 and not p.stderr:
        return record["devices"]
    else:
        expected = "successful elaboration"
    raise AssertionError(f"Expected {expected}, got {p.stdout} {p.stderr}\n{body}\nOverrides {args}")


def transistor_area(binary, deck):
    # A model can have a numeric name. Qualification must use the same
    # terminal count in the hierarchy pass and in the flat binder.
    pre = ".model np npn\n.model jj njf\n.param scale=3\n"
    for line in ("Q1 c b 0 np 3", "Q1 c b 0 0 np {scale}",
                 "Q1 c b 0 np area=3", "J1 c b 0 jj area={scale}", "J1 c b 0 jj 3"):
        for body in (line, f".subckt amp c b\n{line}\n.ends\nX1 c b amp"):
            d, = run(binary, deck, pre+body+"\n.op\n")
            assert d["area"] == 3, d
        d, = run(binary, deck, pre+line+"\n.op\n", line[:2]+".area=4")
        assert d["area"] == 4, d
    for name in ("2", "2N3904"):
        model = f".model {name} npn\n"
        cell = f".subckt cell c b s\nQ1 c b 0 s {name}\n.ends\nX1 c b sub cell\n.op\n"
        for text in (model+cell, cell.replace("Q1",model+"Q1")):
            d, = run(binary, deck, text)
            assert d["pins"][-1] == "sub" and d["area"] == 1, d
    for line in ("Q1 c b 0 np 0", "J1 c b 0 jj area=-1"):
        run(binary, deck, pre+line+"\n.op\n", error="E_RANGE")
    run(binary, deck, pre+"J1 c b 0 jj area=1 area=2\n.op\n", error="E_DUPLICATE")


def continued(binary, directory):
    deck = directory / "wrapped.cir"
    package = directory / "part.lib"
    part = """.lib slow
.subckt cell in+ in-
+ params: load=4k
  R1 in+ in-
* continued below

  +{load}
.ends
.endl slow
"""
    circuit = """ V1 a 0 PWL(0 0
+1u 1
+ 2u 0)
X1 a 0
+ cell load=1k
.lib part.lib
+ slow
.tran
+ to=2u
.measure sample v(a)
+ at=1u"""
    for eol in ("\n", "\r\n"):
        package.write_bytes(part.replace("\n", eol).encode())
        v, r = run(binary, deck, circuit.replace("\n", eol))
        assert v["origin"] == f"{deck}:1" and r["origin"] == f"{package}:4 in X1"
        assert r["value"] == 1000 and r["pins"] == ["a", "0"]
    run(binary, deck, circuit.replace("to=2u", "to=2u wrong=1"), error="E_FIELD",
        detail=f"{deck}:8")
    run(binary, deck, circuit.replace("1u 1", " "), error="E_SYNTAX", detail=f"{deck}:2")
    run(binary, deck, "title\n+ 1\n.op", "--legacy", error="E_SYNTAX", detail=f"{deck}:2")
    package.write_text("* header\n  + 1\n")
    run(binary, deck, ".include part.lib\n.op", error="E_SYNTAX", detail=f"{package}:2")

    # Calibre metadata can follow each part of a logical statement,
    # including continuations containing only metadata. A quoted path
    # and a dollar within a node name remain electrical input.
    package = directory / "part $1.lib"
    package.write_text("""$ extraction
.lib rc $ nominal
.subckt cell p
R1 p $X=0.0
 $ intervening comment
+ x$node 15 $layer=M1
+ $Y=1
R2 x$node 0 30\t$Y=2
.ends
.endl rc $ end
""")
    card = """title
.lib "part $1.lib" rc $ include
X1 in cell
.op
"""
    r1, r2 = run(binary, deck, card, "--legacy")
    assert r1["origin"] == f"{package}:4 in X1"
    assert [r1["value"], r2["value"]] == [15, 30]
    assert r1["pins"][1].lower() == r2["pins"][0].lower() == "x1.x$node"
    # Native mode retains dollar-prefixed identifiers and strict fields.
    r, = run(binary, deck, "R1 $n 0 1k\n.op")
    assert r["pins"][0] == "$n"
    run(binary, deck, "R1 a 0 1k $layer=M1\n.op", error="E_FIELD")
    run(binary, deck, "Title\nR1 a 0 1k oops=1 $x=2\n.op", "--legacy", error="E_FIELD")


def powers(binary, deck):
    # SPICE PWR(-2, 3) is +8. A signed pow would reverse the source.
    fields = """.param width=2 x*y=11
.param scale={MAX(2*width, SQRT(16))}
.subckt cell p base=-2
.param gain={pWr(base, 3)}
V1 p 0 {gain}
R1 p 0 { 1k * PWR(base, .5) / MIN(ABS(base), 2) }
R2 p 0 {x*y}
D1 p 0 local
.model local D (is={1p*PWR(base,2)})
.ends
X1 a cell base={-1*scale}
X2 b cell base=-9
V2 c 0 {2*width}
.op
"""
    values = run(binary, deck, fields, "X2.base=-16")
    assert [d.get("value") for d in values] == [64, 1000, 11, None, 4096, 2000, 11, None, 4]
    assert [d["is"] for d in values if "is" in d] == [16e-12, 256e-12]
    for expr in ("pwr(0,-1)", "sqrt(-4)", "pwr(1e200,2)", "max(x,1)", "foo(1)",
                 "pwr(1,2,3)", "pwr(1)", "pwr(1,2)k", "abs("*33 + "1" + ")"*33):
        code = "E_SYNTAX" if expr in ("pwr(1)", "pwr(1,2,3)", "pwr(1,2)k") else "E_PARAM"
        run(binary, deck, fields.replace("pWr(base, 3)", expr), error=code)


def calculator(binary, deck):
    # Test the boundary between operator-bearing names and arithmetic.
    for names, expected in [("x=3", 1), ("x=3 x-2=11", 11)]:
        values = run(binary, deck, f".param {names}\nV1 a 0 {{x-2}}\nV2 b 0 {{(x-2)}}\n.op\n")
        assert [v["value"] for v in values] == [expected, 1]

    scalars = {"-2**2": -4, "2^-2": .25, "2^3**2": 64, "(-2)^3": 8,
               "pwrs(-2,3)": -8, "PWRS(-4,.5)": -2, "pwrs(-2,2)": -4,
               "pwrs(0,0)": 0, "pwrs(4,-.5)": .5, "0?pwrs(0,-1):1": 1,
               "limit(5,1,10)": 5, "LIMIT(-4,3,2)": 2, "limit(9,1,x)": 3,
               "pow(-2,3)": -8, "-5.5%2": -1.5, "5%-2": 1, "{2}": 2,
               "!(x==2)": 1, "x==3&&x<=3": 1, "1||0&&0": 1, "x!=3": 0,
               "(x<>2)&&x>=3": 1, "0?1:0?2:3": 3, "0.1?1:0": 1,
               "x>1?sqrt(4):1/0": 2, "0?sqrt(-1):sqrt(9)": 3,
               "0&&agauss(0,1,1)": 0, "1||1/0": 1, "if(0,1/0,7)": 7,
               "ternary_fcn(1,clamp(8,2,5),1/0)": 5, "_width*x": 12}
    body = ".param x=3 _width=4\n" + "".join(
        f".param y{i}={expr}\nV{i} n{i} 0 {{y{i}}}\n" for i, expr in enumerate(scalars))
    assert [v["value"] for v in run(binary, deck, body + ".op\n")] == list(scalars.values())
    legacy = "Legacy title\n.param y=limit(5,1,10)\nV1 n 0 {y}\n.op\n"
    run(binary, deck, legacy, "--legacy", error="E_SYNTAX", detail="clamp(x,a,b)")
    assert run(binary, deck, legacy.replace("limit", "clamp"), "--legacy")[0]["value"] == 5
    run(binary, deck, legacy.replace("5,1,10", "5,10"), "--legacy", error="E_STOCHASTIC")
    for broken, code in [("1?2:3+", "E_PARAM"), ("0?abs(1,2):3", "E_PARAM"),
                         ("1?2:1kk", "E_SCALE"), ("1?2:1e+", "E_NUMBER"),
                         ("0?foo(1):1", "E_PARAM"), ("1?2", "E_SYNTAX"),
                         ("1?1/0:3", "E_PARAM"), ("4%0", "E_PARAM"),
                         ("1?2:limit(1,2,3,4)", "E_SYNTAX"), ("limit(1)", "E_SYNTAX"),
                         ("pwrs(1)", "E_SYNTAX"), ("pwrs(0,-1)", "E_PARAM"),
                         ("1e300^2", "E_PARAM"), ("0^-1", "E_PARAM")]:
        run(binary, deck, f"V1 a 0 '{broken}'\n.op\n", error=code)


def functions(binary, deck):
    # The outer and global helpers have different free parameters and
    # different meanings of twice(). A leaf cannot capture either mul.
    body = """.param x=3 mul=10
.param y='twice(x)'
.func wide(z) {twice(z)+mul}
.func twice(z) {2*z}
.func idle() = 'mul + 1'
.subckt outer a mul=2
.func twice(z) {mul*z}
.func gain(z) {wide(z)+twice(z)}
.subckt leaf p mul=7 n=twice(x)
.func pack(u,v) {gain(u)+v}
V1 p 0 pack(n,mul)+idle()
D1 p 0 dlocal
.model dlocal D(is=1p*twice(1))
.ends
Xleaf a leaf
.ends
X1 a outer
X2 b outer mul=4
V3 c 0 {y}
.op
"""
    for edits, expected in [((), (52, 100, 2e-12)), (("X1.mul=3", "mul=12"), (77, 104, 3e-12))]:
        a, da, b, db, c = run(binary, deck, body, *edits)
        assert (a["value"], b["value"], da["is"]) == expected
        assert db["is"] == 4e-12 and c["value"] == 6

    # Formal arguments are case insensitive and do not leak into callees.
    for define, code, why in [
        (".func f(z,Z) {z}", "E_DUPLICATE", "duplicate argument"),
        (".func f(z) {z}\n.func F(y) {y}", "E_DUPLICATE", "duplicate function"),
        (".func f(x,y) {x+y}", "E_PARAM", "function f expects 2 arguments"),
        (".func f(x) {g(3)}\n.func g(z) {x}", "E_PARAM", ":2 function g undefined parameter x"),
        (".func f(x) {g(x)}\n.func g(z) {f(z)}", "E_PARAM", "cyclic function"),
        (".func f(x) {x}\n.func unused(t) {1?t:t+}", "E_PARAM", ":2 function unused"),
        (".func f(z) {0?f(z):1}", "E_PARAM", "cyclic function"),
        (".func f(z) {z}\n.func unused(t) {t+param_typo}", "E_PARAM", ":2 function unused"),
        (".func f(z) {0?z:1/0}", "E_PARAM", ":1 function f division by zero"),
        (".func f(z) {1?z:f()}", "E_PARAM", "function f expects 1 argument"),
    ]:
        run(binary, deck, define + "\nV1 n 0 f(1)\n.op\n", error=code, detail=why)
    run(binary, deck, ".func f(x) {x?1/x:2}\nV1 a 0 f(0)\n.op\n")
    run(binary, deck, ".func f(x) {agauss(0,x,1)}\n.param draw=f(2)\nV1 a 0 2\n.op\n")
    run(binary, deck, ".func f(x) {agauss(0,x,1)}\n.param draw=f(2)\nV1 a 0 draw\n.op\n",
        error="E_STOCHASTIC")


def check(binary, directory):
    functions(binary, directory / "functions.cir")
    calculator(binary, directory / "calculator.cir")
    powers(binary, directory / "powers.cir")
    continued(binary, directory)
    deck = directory / "top.cir"
    load = directory / "my load.inc"
    load.write_text("RA In a {res}\nRB in b {res}\n")
    case = """V1 in 0 1
.include "my load.inc"
.param res={nominal} nominal=1k
C1 a 0 1e+3p
.tran to=1u
.measure edge v(a,b) rise=1 level=0.5 from=1000n to=1e-6
.measure sample v(a) at=1000n
"""
    for args, expected in [((), [1000, 1000]), (("NOMINAL=2k", "rb.r=1m"), [2000, .001]),
                           (("res=1Meg",), [1e6, 1e6]), ((), [1000, 1000])]:
        v, a, b, c = run(binary, deck, case, *args)
        if ([a["value"], b["value"]] != expected or c["value"] != 1e-9
                or a["pins"] != ["in", "a"] or b["origin"] != f"{load}:2"):
            raise AssertionError(f"Parameter or instance mismatch after {args}: {v,a,b,c}")
    # Each instantiation owns its model parameters, including references
    # from a nested X call. A local declaration may follow its first use.
    scoped = """.model j d (is=1e-14)
.subckt leaf a
Dlocal a 0 j
.ends
.subckt outer p scale=2p
Xchild p leaf
.model j d (is={scale})
.ends
X1 a outer
X2 b outer scale=3p
Dglobal c 0 j
.op
"""
    cards = run(binary, deck, scoped, "X1.scale=4p")
    assert [(d["model"], d["is"]) for d in cards] == [
        ("X1.j", 4e-12), ("X2.j", 3e-12), ("j", 1e-14)]
    run(binary, deck, scoped.partition("\n")[2], error="E_MODEL", detail="Dglobal")
    run(binary, deck, scoped.replace(".model j d (is={scale})", ".model J d\n.model j d"),
        error="E_DUPLICATE", detail="X1.j")
    resistor = """.model quiet RES
.subckt box p
R1 p 0 quiet 3k
.model quiet RES (TCE=0 T_ABS=-273.15)
.ends
X1 a box
R2 a 0 quiet 4k
.op
"""
    a, b = run(binary, deck, resistor, "X1.R1.r=2k")
    assert (a["model"], a["noiseless"], a["value"]) == ("X1.quiet", True, 2000)
    assert (b["model"], b["noiseless"], b["value"]) == ("quiet", False, 4000)
    for before, after in [("quiet RES\n", "quiet D\n"), ("TCE=0", "TCE=1"),
                          ("T_ABS=-273.15", "T_ABS=0"), ("quiet 3k", "missing 3k")]:
        run(binary, deck, resistor.replace(before, after), error="E_MODEL")
    # A unit letter mistaken for a scale changes a capacitor by 10^15.
    for suffix, value in [("", 1.0), ("f", 1e-15)]:
        cap, = run(binary, deck, "C1 a 0 1" + suffix + "\n.op\n")
        if cap["value"] != value:
            raise AssertionError(f"Wrong scale in {cap}")
    storage = ".param bias=1\nC1 a 0 1n ic={bias}\nL1 a b 1m\n.tran to=1u init=given\n"
    cap, coil = run(binary, deck, storage, "C1.ic=-2", "bias=5", "l1.IC=-3m")
    assert (cap["ic"], coil["ic"]) == (-2, -.003)
    moving, = run(binary, deck, "C1 a 0 c0=1n c1=3n t1=2u\n.tran to=2u init=given\n", "C1.ic=-1")
    assert moving["ic"] == -1
    run(binary, deck, case, "C1.ic=0", error="E_IC")
    run(binary, deck, storage, "C1.ic=1", "c1.IC=2", error="E_OVERRIDE")
    run(binary, deck, "C1 a 0 1F\n.op\n", error="E_SCALE", detail="farads")
    run(binary, deck, "C1 a 0 1nF\n.op\n", error="E_SCALE", detail="Write 1n in .cir")
    run(binary, deck, "V1 a 0 125mV\n.op\n", error="E_SCALE", detail="Write 125m in .cir")
    run(binary, deck, "R1 a 0 1MOhm\n.op\n", error="E_SCALE", detail="1Meg for mega or 1m for milli")
    run(binary, deck, "RC low pass filter\n" + case, error="E_NUMBER", detail="--legacy")
    run(binary, deck, "RC filter\n" + case, error="E_SYNTAX", detail="SPICE title")
    run(binary, deck, ".param load=1F\nC1 a 0 {load}\n.op\n", error="E_SCALE")
    run(binary, deck, case, "C1.c=1F", error="E_SCALE", detail="1f for femto")
    cap, = run(binary, deck, "Legacy title\nC1 a 0 1F\n.op\n", "--legacy")
    if cap["value"] != 1e-15:
        raise AssertionError(f"Lost legacy scale in {cap}")
    # Historical SPICE value forms: quoted arithmetic with a function,
    # a bare parameter alias, and a bare positional value. base=100 gives
    # 2*100 + abs(-25) = 225; overriding base rescales both devices.
    quoted = (".param base=100\n"
              ".param scaled='base*2 + abs(-25)'\n"
              ".param alias=scaled\n"
              "R1 in out alias\n"
              "C1 out 0 {alias}\n.op\n")
    r, c = run(binary, deck, quoted)
    if [r["value"], c["value"]] != [225, 225]:
        raise AssertionError(f"Quoted or bare parameter value mismatch: {r} {c}")
    r, c = run(binary, deck, quoted, "base=200")
    if [r["value"], c["value"]] != [425, 425]:
        raise AssertionError(f"Quoted parameter did not rescale: {r} {c}")
    # A quoted model field is evaluated with the same binder.
    diode, = run(binary, deck, ".model j d (is='1e-14*2')\nD1 a 0 j\n.op\n")
    if diode["is"] != 2e-14:
        raise AssertionError(f"Quoted model field mismatch: {diode}")
    # A stochastic distribution is deferred while unused, but reading it
    # must fail instead of drawing or substituting a mean.
    run(binary, deck, ".param draw=AGAUSS(0,1,1)\nR1 in out 1k\n.op\n")
    run(binary, deck, ".param draw=AGAUSS(0,1,1)\nR1 in out {draw}\n.op\n",
        error="E_STOCHASTIC", detail="stochastic distribution")
    for bad in [".param bad='nosuchfn(1)'\nR1 in out {bad}\n.op\n",
                ".param bad='sqrt(-1)'\nR1 in out {bad}\n.op\n",
                ".param bad='1/0'\nR1 in out {bad}\n.op\n",
                ".param bad='1+2\nR1 in out 1k\n.op\n"]:
        run(binary, deck, bad, error="E_PARAM")
    run(binary, deck, ".param bad='1+2\nR1 in out 1k\n.op\n",
        error="E_PARAM", detail="unterminated quoted")
    # Subcircuit header continuations, a quoted header parameter and a
    # bare field / positional value inside the definition.
    leg = ("V1 rail 0 1\n.subckt leg pos neg rbase=1k\n+extra='2'\n"
           "+scaled='rbase*extra'\nRload pos neg r=scaled\n.ends leg\n"
           "Xa rail 0 leg\n.op\n")
    _, leg_dev = run(binary, deck, leg)
    if leg_dev["value"] != 2000:
        raise AssertionError(f"Header continuation or bare field mismatch: {leg_dev}")
    positional = ("V1 rail 0 1\n.subckt leg pos neg rbase=1k\n"
                  "+offset='2'\nRload pos neg rbase\n.ends leg\nXa rail 0 leg\n.op\n")
    _, leg_dev = run(binary, deck, positional)
    if leg_dev["value"] != 1000:
        raise AssertionError(f"Bare positional value mismatch: {leg_dev}")
    # A model inside a definition evaluates quoted fields in that
    # definition's scope (scale=3, base=1e-14 gives is=3e-14).
    scoped_model = ("V1 a 0 1\n.param base=1e-14\n"
                    ".subckt cell x y scale=3\n.param factor='scale'\n"
                    ".model jloc d (is='base*factor')\nD1 x y jloc\n.ends cell\n"
                    "X1 a 0 cell\n.op\n")
    _, diode = run(binary, deck, scoped_model)
    if diode["is"] != 3e-14:
        raise AssertionError(f"Scoped quoted model field mismatch: {diode}")
    # A dotted model name inside a definition instantiates in that
    # definition's scope, not only parses as a declaration.
    dotted = ("V1 a 0 1\n.subckt cell p\n.model bin.1 d (is=1e-14)\n"
              "D1 p 0 bin.1\n.ends\nX1 a cell\n.op\n")
    _, diode = run(binary, deck, dotted)
    if diode["model"] != "X1.bin.1" or diode["is"] != 1e-14:
        raise AssertionError(f"Dotted scoped model mismatch: {diode}")
    # Numeric-leading bare expressions, function and parenthesized
    # positional values, and pow/pwr sign conventions (ngspice 42).
    _, r = run(binary, deck, "V1 a 0 1\n.param x=500 z=2*x\nR1 a 0 {z}\n.op\n")
    if r["value"] != 1000:
        raise AssertionError(f"Bare numeric-leading expression mismatch: {r}")
    for body, expected in [("R1 a 0 '500 + 500'", 1000),
                           ("R1 a 0 sqrt(1000000)", 1000),
                           ("R1 a 0 (2*500)", 1000)]:
        _, r = run(binary, deck, "V1 a 0 1\n" + body + "\n.op\n")
        if r["value"] != expected:
            raise AssertionError(f"Positional value {body} gave {r}")
    _, r = run(binary, deck, "V1 a 0 1\n.param t='pwr(-2,3)+100'\nR1 a 0 {t}\n.op\n")
    if r["value"] != 108:
        raise AssertionError(f"pwr sign convention mismatch: {r}")
    _, r = run(binary, deck, "V1 a 0 1\n.param t='pow(-2,3)+100'\nR1 a 0 {t}\n.op\n")
    if r["value"] != 92:
        raise AssertionError(f"pow sign convention mismatch: {r}")
    # Parameters named like scale or exponent parts must not rewrite a
    # complete numeric token inside a subcircuit.
    for formal, token in [("k=2", "1k"), ("e3=4", "1e3")]:
        deck_text = (f"V1 a 0 1\n.subckt leg p {formal}\nR1 p 0 {token}\n.ends\n"
                     "X1 a leg\n.op\n")
        _, r = run(binary, deck, deck_text)
        if r["value"] != 1000:
            raise AssertionError(f"Numeric token {token} rewritten: {r}")
    # A locally bound parameter's failed evaluation must not fall back
    # to a global parameter of the same name.
    run(binary, deck, "V1 a 0 1\n.param d=2\n.subckt leg p d=0\n"
                      "R1 p 0 '1000/d'\n.ends\nX1 a leg\n.op\n",
        error="E_PARAM", detail="division by zero")
    # Overrides do not mask a binding error in the definition, and an
    # undeclared bare token keeps the native E_NUMBER diagnostic.
    run(binary, deck, ".param bad={missing}\nR1 a 0 {bad}\n.op\n", "bad=1k",
        error="E_PARAM", detail="undefined parameter missing")
    run(binary, deck, ".param vt=bad\n.model n d (is=1e-14)\nD1 a 0 n\n.op\n",
        error="E_NUMBER")
    # Stochastic calls are validated even when unused; a well-formed
    # local stochastic parameter is deferred while unused.
    run(binary, deck, ".param draw=AGAUSS()\nR1 a 0 1k\n.op\n",
        error="E_PARAM", detail="at least two arguments")
    run(binary, deck, "V1 a 0 1\n.subckt leg p\n.param draw=AGAUSS(0,1,1)\n"
                      "R1 p 0 1k\n.ends\nX1 a leg\n.op\n")
    # Structural rewriting: model names and types are preserved, only
    # field values are evaluated in the instance scope, and spaces
    # inside quoted or braced expressions do not change the binding.
    shadow = ("V1 a 0 0.45\n.model cellmodel d (is=1e-12)\n"
              ".subckt cell pin cellmodel=2\n.model cellmodel d (is=1e-15)\n"
              "D1 pin 0 cellmodel\n.ends\nX1 a cell\n.op\n")
    _, diode = run(binary, deck, shadow)
    if diode["model"] != "X1.cellmodel" or diode["is"] != 1e-15:
        raise AssertionError(f"Native model shadowing mismatch: {diode}")
    type_guard = ("V1 a 0 1\n.subckt cell pin d=2\n"
                  ".model guarded d (is=1e-15)\nD1 pin 0 guarded\n.ends\n"
                  "X1 a cell\n.op\n")
    _, diode = run(binary, deck, type_guard)
    if diode["is"] != 1e-15:
        raise AssertionError(f"Model type rewritten: {diode}")
    for model_line, expected in [
        (".model localmodel d (is=x)", 1e-15),
        (".model localmodel d is=x", 1e-15),
        (".model localmodel d (is='x * 2')", 2e-15),
        (".model localmodel d (is='x*2')", 2e-15),
        (".model localmodel d (is={(x * 2)})", 2e-15)]:
        deck_text = ("V1 a 0 1\n.param x=1e-12\n.subckt cell pin x=1e-15\n"
                     + model_line + "\nD1 pin 0 localmodel\n.ends\nX1 a cell\n.op\n")
        _, diode = run(binary, deck, deck_text)
        if diode["is"] != expected:
            raise AssertionError(f"Model field {model_line} gave {diode}")
    # A locally bound stochastic or invalid expression is not rescued
    # by a global parameter of the same name.
    for model_line in [".model localmodel d (is='s * 2')", ".model localmodel d (is='s*2')"]:
        run(binary, deck, "V1 a 0 1\n.param s=1e-12\n.subckt cell pin\n"
                          ".param s=AGAUSS(1e-15,1e-16,3)\n" + model_line +
                          "\nD1 pin 0 localmodel\n.ends\nX1 a cell\n.op\n",
            error="E_STOCHASTIC")
    run(binary, deck, "V1 a 0 1\n.param z=2\n.subckt cell pin z=0\n"
                      "R1 pin 0 r='1000 / z'\n.ends\nX1 a cell\n.op\n",
        error="E_PARAM", detail="division by zero")
    run(binary, deck, "V1 a 0 1\n.param x=100\n.subckt cell pin x=300\n"
                      "R1 pin 0 1{x}\n.ends\nX1 a cell\n.op\n", error="E_SYNTAX")
    run(binary, deck, ".param a=20 b='AGAUSS(0,1,1) + '\nR1 a 0 1k\n.op\n",
        error="E_PARAM")
    run(binary, deck, ".param a=20 b='AGAUSS(0,1,1) + sqrt('\nR1 a 0 1k\n.op\n",
        error="E_PARAM")
    # Flat and hierarchical cards share one scalar grammar: the same
    # waveform, gain function and trailing junk behave identically.
    flat = "V1 n 0 1\nV2 y 0 pulse(1 2 1n 1p 1p 2n 5n)\nR1 y 0 1k\n.op\n"
    v = run(binary, deck, flat)[1]
    if v.get("pulse", [None])[0] != 1:
        raise AssertionError(f"Flat pulse mismatch: {v}")
    wrapped = ("V1 n 0 1\n.subckt cell n y\nV2 y 0 pulse(1 2 1n 1p 1p 2n 5n)\n"
               ".ends\nX1 n y cell\nR1 y 0 1k\n.op\n")
    v = run(binary, deck, wrapped)[1]
    if v.get("pulse", [None])[0] != 1:
        raise AssertionError(f"Hierarchical pulse mismatch: {v}")
    gain_flat = "V1 n 0 1\nE1 y 0 n 0 max(1,2)\nR1 y 0 1k\n.op\n"
    v = run(binary, deck, gain_flat)[1]
    if v["value"] != 2:
        raise AssertionError(f"Flat gain function mismatch: {v}")
    gain_wrap = ("V1 n 0 1\n.subckt cell n y\nE1 y 0 n 0 max(1,2)\n.ends\n"
                 "X1 n y cell\nR1 y 0 1k\n.op\n")
    v = run(binary, deck, gain_wrap)[1]
    if v["value"] != 2:
        raise AssertionError(f"Hierarchical gain function mismatch: {v}")
    for body in ["V1 n 0 1\nE1 y 0 n 0 2 3\nR1 y 0 1k\n.op\n",
                 "V1 n 0 1\n.subckt cell n y\nE1 y 0 n 0 2 3\n.ends\n"
                 "X1 n y cell\nR1 y 0 1k\n.op\n"]:
        run(binary, deck, body, error="E_SUBCKT") if ".subckt" in body else \
            run(binary, deck, body, error="E_SYNTAX")
    # A stochastic local parameter named like a global one (hyphenated
    # name included) is not shadowed by the global value.
    run(binary, deck, "V1 n 0 0.45\n.param res-1=200\n.subckt cell n\n"
                      ".param res-1=AGAUSS(0,1,1)\nR1 n 0 {res-1}\n.ends\n"
                      "X1 n cell\n.op\n", error="E_STOCHASTIC")
    run(binary, deck, ".param a='AGAUSS(0,1,1)+sqrt(1,2)'\nR1 a 0 1k\n.op\n",
        error="E_PARAM", detail="expects 1 argument")
    # Adjacent arithmetic belongs to the same field. Splitting off
    # both suffixes would silently add a third point to this waveform.
    for points in ["0 max(1,2)+1 2 max(3,4)+5", "0 'max(1,2)+1' 2 9",
                   "0 (1 + 2) 2 +9", "0,max(1, 2)+1,2,(2+1)*sqrt(9)"]:
        source = f"V1 n 0 pwl({points})\n"
        for body in [source, ".subckt box n\n" + source + ".ends\nX1 n box\n"]:
            assert run(binary, deck, body + "R1 n 0 1k\n.op\n")[0]["pwl"] == [0, 3, 2, 9]
    for form in ["sin(max(0,0))+cos(0)", "dc sin(0)+1", "{sin(0)+1}"]:
        for body in [f"V1 a 0 {form}", f".subckt cell p\nV1 p 0 {form}\n.ends\nX1 a cell"]:
            assert run(binary, deck, body + "\n.op\n")[0]["value"] == 1
    for malformed in ["'2'+1", "max(1,2)1", "(2)1"]:
        run(binary, deck, f"V1 n 0 pwl(0 {malformed} 2 9)\nR1 n 0 1k\n.op\n",
            error="E_SYNTAX")
    run(binary, deck, "V1 n 0 1\nV2 y 0 sqrt(9)\nR1 y 0 1k\n.op\n")
    run(binary, deck, "V1 n 0 1\n.subckt cell n y\nV2 y 0 sqrt(9)\n.ends\n"
                      "X1 n y cell\nR1 y 0 1k\n.op\n")
    # Malformed expressions hidden behind an indirect stochastic alias
    # are rejected when the definition is validated, not deferred.
    for broken, code in [("draw + ", "E_PARAM"), ("abs(draw,3)", "E_PARAM"),
                         ("draw + sqrt(", "E_PARAM"), ("draw+1e+", "E_NUMBER"),
                         ("draw+1kk", "E_SCALE")]:
        run(binary, deck, f".param draw=AGAUSS(0,1,1) broken='{broken}'\n"
                          "R1 a 0 1k\n.op\n", error=code)
    # Dotted declared names coexist with scope-prefixed names: the
    # pair (outer., leaf.model) is not the pair (outer.leaf., model).
    dot = ("V1 a 0 0.45\n.model joint d (is=2e-15)\n"
           ".subckt outer p\n.model xleaf.joint d (is=2e-12)\n"
           ".subckt inner q\nD1 q 0 joint\n.ends\nXleaf p inner\n.ends\n"
           "Xtop a outer\n.op\n")
    _, diode = run(binary, deck, dot)
    if diode["model"] != "joint" or diode["is"] != 2e-15:
        raise AssertionError(f"Dotted identity collision: {diode}")
    renamed = dot.replace("Xleaf p inner", "Xother p inner")
    _, diode = run(binary, deck, renamed)
    if diode["model"] != "joint" or diode["is"] != 2e-15:
        raise AssertionError(f"Renamed instance changed binding: {diode}")
    reverse = ("V1 a 0 0.45\n.model xleaf.joint d (is=2e-15)\n"
               ".subckt outer p\nD1 p 0 xleaf.joint\n"
               ".subckt inner q\n.model joint d (is=2e-12)\nR1 q 0 1G\n.ends\n"
               "Xleaf p inner\n.ends\nXtop a outer\n.op\n")
    diode = run(binary, deck, reverse)[1]
    if diode["model"] != "xleaf.joint" or diode["is"] != 2e-15:
        raise AssertionError(f"Reverse dotted binding mismatch: {diode}")
    both = dot.replace("D1 q 0 joint", ".model joint d (is=4p)\nD1 q 0 joint")
    both = both.replace("Xleaf p inner", "D2 p 0 xleaf.joint\nXleaf p inner")
    assert [d["is"] for d in run(binary, deck, both) if "is" in d] == [2e-12, 4e-12]
    for expr in ["(1+2)", "dc (1+2)"]:
        assert run(binary, deck, f"V1 a 0 {expr}\nR1 a 0 1k\n.op\n")[0]["value"] == 3
    for drive in ("EXP(0 1 1n 2n 4n 2n)", "exp(1 -1 1n 2n)", "am (1,2,3,4,5)", "Sffm(0 1 10Meg 2 1k)"):
        for body in (f"V1 a 0 {drive}\n", f".subckt leg p\nI1 p 0 {drive}\n.ends\nX1 a leg\n"):
            run(binary, deck, body + "R1 a 0 1k\n.op\n", error="E_WAVEFORM",
                detail="unsupported SPICE waveform " + drive.partition("(")[0].strip())
    for arg in ("1000", "1 + 999"):
        run(binary, deck, f"V1 a 0 exp({arg})\n.op\n", error="E_PARAM", detail="non-finite")
    values = run(binary, deck, ".func am(a,b) {a+b}\nV1 a 0 exp(1 - 1)+1\nV2 b 0 am(1,2)\n.op\n")
    assert [v["value"] for v in values] == [2, 3]
    modeled = resistor.replace("box p", "box p quiet=1 factor=3").replace("quiet 3k", "quiet 'factor * 1k'")
    a, b = run(binary, deck, modeled)
    assert a["model"] == "X1.quiet" and a["value"] == 3000 and a["noiseless"]
    # Deferred stochastic definitions validate every binder form and
    # honor the deck scale policy when read or left unused.
    for form in ["draw", "'draw+2'", "{2*draw}", "{abs(draw)}", "{draw}", "{(draw+2)}", "{(AGAUSS(0,1,1))}"]:
        run(binary, deck, f".param draw=AGAUSS(0,1,1) copy={form}\nR1 a 0 1k\n.op\n")
        run(binary, deck, f".param draw=AGAUSS(0,1,1) copy={form}\nR1 a 0 {{copy}}\n.op\n",
            error="E_STOCHASTIC")
    for name in ["draw-1", "draw*1"]:
        run(binary, deck, f".param {name}=AGAUSS(0,1,1) copy={{{name}}}\nR1 a 0 1k\n.op\n")
    run(binary, deck, "Legacy title\n.param draw=AGAUSS(0,1M,1)\nR1 a 0 1k\n.op\n", "--legacy")
    run(binary, deck, "Legacy title\n.param draw=AGAUSS(0,1M,1)\nR1 a 0 {draw}\n.op\n",
        "--legacy", error="E_STOCHASTIC")
    run(binary, deck, ".param draw=AGAUSS(0,1M,1)\nR1 a 0 {draw}\n.op\n", error="E_SCALE")
    run(binary, deck, case, "RB.r=10kk", error="E_SCALE", detail="10k?")
    run(binary, deck, case, "RB.r=1MM", error="E_SCALE", detail="m for milli or Meg for mega")
    run(binary, deck, case, "C1.c=1FF", error="E_SCALE", detail="f for femto")
    run(binary, deck, case, "C1.c=1fF", error="E_SCALE", detail="1f?")
    run(binary, deck, case.replace("nominal=1k", "nominal={res}"),
        error="E_PARAM", detail="cyclic")
    load.write_text(".include top.cir\n")
    run(binary, deck, case, error="E_INCLUDE", detail="recursive")
    # A nested failure reports the innermost site first, then each caller once.
    child = directory / "child.inc"
    load.write_text(".include child.inc\n")
    for content, code in [('.include "my load.inc"', "E_INCLUDE"),
                          (".include missing.inc", "E_IO"), (".bad", "E_DIRECTIVE")]:
        child.write_text(content)
        message = run(binary, deck, case, error=code)
        for site in (f"{child}:1", f"{load}:1", f"{deck}:2"):
            assert message.count(site) == 1, message
        assert message.endswith(f" (included by {load}:1) (included by {deck}:2)"), message
    load.write_text("RA in 0 1M\n")
    run(binary, deck, case, error="E_SCALE", detail=f"{load}:1")
    for text, code in [
        ("V1 a 0 pwl(0 0 1u 1 1000n 0)", "E_RANGE"),
        ("V1 a 0 pulse(0 1 0 1n 1n 1n 2n)", "E_RANGE"),
        ("V1 a 0 +1e+3.2", "E_NUMBER"),
        ("V1 a 0 1e-310f", "E_NUMBER"),
        ("V1 a 0 1\nv1 b 0 2", "E_DUPLICATE"),
        ("C1 a 0 1n ic=1", "E_IC"),
        ("D1 a 0 n\n.model n nmos (level=1)", "E_MODEL"),
        ("D1 a 0 n\n.model n d (typo=1)", "E_FIELD"),
        ("M1 a a 0 0 n\n.model n nmos (level=42)", "E_MODEL"),
        ("V1 a 0 1\n.tran to=1u", "E_ANALYSIS"),
    ]:
        run(binary, deck, text + "\n.op\n", error=code)
    run(binary, deck, "R1 a 0 1k rth=100\n.measure bad i(R1)\n.op\n",
        error="E_PROBE", detail="i(Vsense)")
    run(binary, deck, "R1 a 0 1k rth=100 tc1=1m\n.op\n", error="E_FIELD", detail="beta")
    run(binary, deck, "L1 a 0 1u rser=1\n.op\n", error="E_FIELD", detail="resistor in series")
    run(binary, deck, "V1 a 0 pwl(0 0 1u 1)\n.tran to=1u\n", "V1.dc=2", error="E_OVERRIDE")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        check(Path(sys.argv[1]).resolve(), Path(directory))
        transistor_area(Path(sys.argv[1]).resolve(), Path(directory)/"area.cir")
