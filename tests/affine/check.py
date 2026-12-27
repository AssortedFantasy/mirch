"""Independent superposition checks for controlled sources, including nested instances."""

import json
import math
import subprocess
import sys


def run(deck, *edits, error=None):
    p = subprocess.run([sys.argv[1], "-", *edits], input=deck, capture_output=True, text=True)
    row = json.loads(p.stdout)
    if error:
        assert p.returncode and row["error"]["code"] == error, row
        return
    assert p.returncode == 0 and row["status"] == "ok", row
    return {k: v["value"] for k, v in row["results"].items()}


def expect(values, **known):
    for k, v in known.items():
        assert math.isclose(values[k], v, abs_tol=2e-14), (k, values[k], v)


# I(V1) = -2 mA, I(V2) = -1.5 mA. Include both signs and a DC offset.
flat = """V1 a 0 2
V2 b 0 3
Ra a 0 1k
Rb b 0 2k
Eout e 0 POLY(2) (a,0) (b,0) -.2 -.1 .5
Fout f 0 POLY(2) V1 V2 -.1m -1 .5
Gout g 0 poly(2) a 0 b 0 .1m .3m -.5m
Hout h 0 poly(2) V1 V2 .2 -1k 3k
Re e 0 1k
Rf f 0 1k
Rg g 0 1k
Rh h 0 1k
.op
.measure e v(e)
.measure f v(f)
.measure g v(g)
.measure h v(h)
.measure fc i(Fout)
.measure gc i(Gout)
.measure ec i(Eout)
.measure hc i(Hout)
.end
"""
expect(run(flat), e=1.1, f=-1.15, g=.8, h=-2.3, fc=.00115, gc=-.0008, ec=-.0011, hc=.0023)

# Superposition. DC offsets vanish under small-signal excitation.
ac = flat[:flat.index(".op")].replace("a 0 2", "a 0 2 ac 1")
ac += ".ac freq=1k\n" + "".join(f".measure {n} v({n}) real\n" for n in "efgh")
expect(run(ac), e=-.1, f=-1, g=-.3, h=1)

# The sensor sits inside the child. Port names and a same-named
# top-level source must not redirect the current reference.
cell = """.subckt stage a b out ref params: k=2
Eref ref 0 poly (2) (a,0) (b,0) 0 .5 .5
Fmix out ref POLY(2) V1 V2 0 {k} -1
Ra a ta 1k
Rb b tb 2k
V1 ta 0 0
V2 tb 0 0
Rl out ref 1k
.ends
V1 a 0 PWL(0 0 1u 2)
V2 b 0 3
X1 a b o p stage
X2 b a q r stage k=-1
.tran to=1u
.measure x v(o,p) at=1u
.measure y v(q,r) at=1u
.measure a v(p) at=1u
.measure b v(r) at=0
.measure start i(X1.Fmix) at=0
"""
expect(run(cell), x=-2.5, y=4, a=2.5, b=1.5, start=-.0015)
expect(run(cell, "X1.k=1"), x=-.5, y=4)
run(flat.replace("-.2 -.1 .5", "-.2 -.1 .5 1"), error="E_POLY")
run(flat.replace("-.2 -.1 .5", "-.2 -.1"), error="E_POLY")
run(flat.replace("POLY(2)", "POLY(0)"), error="E_RANGE")
run(flat.replace("V1 V2", "V1 ghost"), error="E_CONTROL")

# Recover a tiny sensed current coupled to a much larger driven RC network.
# Both voltage sources hold lim at AC ground. Rweak conducts 1e-200 A
# into lim. At vp, i(Vrail) + i(Vbias) + 2*i(Vbias) = 0. Use no absolute
# tolerance here. The ordinary expect() would accept losing both currents.
tiny = run("""Rout w u 73
Vrail vp 0 0
Vbias vp lim 0
Eamp w 0 out 0 1
Vdrive out 0 0 ac 1
Rbleed u 0 1
Rweak out lim 1e200
Cfeed out u 1n
Fgain 0 u Vbias 1e6
Fmore vp u Vbias 2
.ac freq=1k
.measure sense i(Vbias) real
.measure rail i(Vrail) real
.end
""")
assert math.isclose(tiny["sense"], -1e-200, rel_tol=1e-12), tiny
assert math.isclose(tiny["rail"], 3e-200, rel_tol=1e-12), tiny
