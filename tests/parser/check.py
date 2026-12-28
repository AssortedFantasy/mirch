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
