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
            return
        expected = f"{error} {detail}"
    elif p.returncode == 0 and not p.stderr:
        return record["devices"]
    else:
        expected = "successful elaboration"
    raise AssertionError(f"Expected {expected}, got {p.stdout} {p.stderr}\n{body}\nOverrides {args}")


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


def check(binary, directory):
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
    run(binary, deck, "C1 a 0 1nF\n.op\n", error="E_SCALE")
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
    # Waveform arguments need a separator: an immediately adjacent
    # continuation after a group is rejected in both contexts, while
    # quoted arguments and signed following values remain valid.
    run(binary, deck, "V1 n 0 pwl(0 max(1,2)+1 2 9)\nR1 n 0 1k\n.op\n",
        error="E_SYNTAX")
    run(binary, deck, "V1 n 0 pwl(0 'max(1,2)+1' 2 9)\nR1 n 0 1k\n.op\n")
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
    load.write_text("RA in 0 1M\n")
    run(binary, deck, case, error="E_SCALE", detail=f"{load}:1")
    for text, code in [
        ("V1 a 0 pwl(0 0 1u 1 1000n 0)", "E_RANGE"),
        ("V1 a 0 pulse(0 1 0 1n 1n 1n 2n)", "E_RANGE"),
        ("V1 a 0 +1e+3.2", "E_NUMBER"),
        ("V1 a 0 1e-310f", "E_NUMBER"),
        ("V1 a 0 1\nv1 b 0 2", "E_DUPLICATE"),
        ("R1 a 0 1k rth=100\n.measure bad i(R1)", "E_PROBE"),
        ("C1 a 0 1n ic=1", "E_IC"),
        ("D1 a 0 n\n.model n nmos (level=1)", "E_MODEL"),
        ("D1 a 0 n\n.model n d (typo=1)", "E_FIELD"),
        ("M1 a a 0 0 n\n.model n nmos (level=42)", "E_MODEL"),
        ("V1 a 0 1\n.tran to=1u", "E_ANALYSIS"),
    ]:
        run(binary, deck, text + "\n.op\n", error=code)
    run(binary, deck, "V1 a 0 pwl(0 0 1u 1)\n.tran to=1u\n", "V1.dc=2", error="E_OVERRIDE")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        check(Path(sys.argv[1]).resolve(), Path(directory))
