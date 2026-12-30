"""Scoped samples, statistical laws and cache boundaries in a running process."""
from itertools import combinations
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile

EXE = Path(sys.argv[1]).resolve()

PAIR = """.param lot=AGAUSS(2,6,3) alias={lot}
.param unused=AGAUSS(0,1,0)
.subckt pair a b width=1
.param mismatch=agauss(0,width,1) copy='mismatch+0'
V1 a 0 {copy}
V2 b 0 {alias}
.ends
XA a x pair
XB b y pair
Vu u 0 UNIF(4,.5)
Vv v 0 AUNIF(-1,2)
Vg g 0 GAUSS(-4,.25,2)
Vl l 0 LIMIT(8,2)
Vd d 0 'agauss(0,1,1)-agauss(0,1,1)'
.op
""" + "".join(f".measure {c} v({c})\n" for c in "abxyuvgld")


def call(*args, rows="", invalid=False):
    p = subprocess.run([EXE, *args], input=rows, text=True, capture_output=True, timeout=25)
    assert p.returncode == int(invalid), (args, p.returncode, p.stderr[:1000])
    if rows:
        result = list(map(json.loads, p.stdout.splitlines()))
        assert len(result) == len(rows.splitlines())
        return result
    return json.loads(p.stdout)


def values(row):
    assert row["status"] == "ok", row
    return {k: result["value"] for k, result in row["results"].items()}


def laws(deck):
    deck.write_text(PAIR)
    assert call(deck, invalid=True)["error"]["code"] == "E_STOCHASTIC"
    # Deterministic ensemble. Differential variance must add even for two
    # identical calls in one expression. Aliases share one global draw.
    rows = "".join(f"s{i} {deck if not i else '-'} --seed {i}\n" for i in range(2048))
    samples = [values(x) for x in call("--stream", "--reuse", rows=rows)]
    assert all(s["x"] == s["y"] and 2 < s["u"] < 6 and -3 < s["v"] < 1 and
               s["l"] in (6, 10) for s in samples)
    expected = dict(a=(0, 1), b=(0, 1), x=(2, 2), u=(4, 2/math.sqrt(3)),
                    v=(-1, 2/math.sqrt(3)), g=(-4, .5), l=(8, 2), d=(0, math.sqrt(2)))
    columns = {k: [s[k] for s in samples] for k in expected}
    for k, (mean, sd) in expected.items():
        xs = columns[k]
        assert abs(statistics.fmean(xs) - mean) < .1*sd, k
        assert abs(statistics.pstdev(xs) - sd) < .09*sd, k
    for a, b in combinations(columns, 2):
        assert abs(statistics.correlation(columns[a], columns[b])) < .1, (a, b)

    # Changing enumeration order, adding active and unused sites, and
    # case-folding an instance do not shift another site's sequence.
    deck.write_text(".param extra=agauss(0,1,1)\nVextra z 0 {extra}\n" +
                    PAIR.replace("XA a x pair\nXB b y pair", "XB b y pair\nxa a x pair"))
    for i in (0, 19):
        cold = call(deck, "--seed", str(i), "--record")
        assert cold["record"]["request"]["seed"] == i
        assert values(cold) == samples[i]
        edited = values(call(deck, "--seed", str(i), "xa.width=2"))
        assert edited == dict(samples[i], a=2*samples[i]["a"])


def inactive(deck):
    # The selected branch and aliases must leave the next active call at
    # exactly the same counter index. Repeat through a user-defined function.
    for call_expr in ("agauss(0,1,1)", "jitter(1)"):
        def evaluate(expr):
            deck.write_text(".func jitter(s) {agauss(0,s,1)}\n"
                            f".param test='{expr}'\nV1 n 0 {{test}}\n.op\n.measure z v(n)\n")
            return values(call(deck, "--seed", "1"))
        assert evaluate(f"(0 ? {call_expr} : 0) + aunif(0,1)") == evaluate("aunif(0,1)")
        assert evaluate(f"{call_expr}-{call_expr}")["z"] != 0
        assert evaluate(f"limit(-2,0,1)+{call_expr}") == evaluate(call_expr)


def frozen(deck):
    deck.write_text("""Vin x 0 AC 1
R1 x y AUNIF(1000,100)
R2 y 0 1k
.ac freq=1k
.measure gain v(y) real
""")
    # A frequency edit alone would normally reuse the full linearization.
    seeds = [2**64-1, 0, 0, 2**64-1]
    rows = "".join(f"s{i} {deck if not i else '-'} --seed {n} ac.freq={i+1}k\n"
                   for i, n in enumerate(seeds))
    data = call("--stream", "--reuse", "--record", rows=rows)
    assert [r["record"]["request"]["seed"] for r in data] == seeds
    gains = [values(r)["gain"] for r in data]
    assert gains[0] == gains[3] != gains[1] == gains[2]
    assert all(1/2.1 < g < 1/1.9 for g in gains)
    assert gains[1] == values(call(deck, "--seed", "0"))["gain"]

    # A frozen checked library has already materialized its model cards.
    # A new sample must re-evaluate the same bytes, even after a bad row.
    lib = deck.with_suffix(".lib")
    lib.write_text(""".lib mc
.param vt=aunif(.4,.1)
.model n nmos level=1 vto={vt} kp=200u
.endl
""")
    typed = deck.with_suffix(".mi")
    typed.write_text(f'''models kit from "{lib.name}" section mc
net d
rail = V(d, 0, 1V)
m = MOS(d=d, g=d, s=0, b=0, model=kit.n, w=1um, l=1um)
dc = op()
drain = dc.i(rail.p)
''')
    rows = f"a {typed} --seed 4\nb - --seed 5\nc -\nd - --seed 4\ne {typed} --seed 5\n"
    a, b, c, d, e = call("--stream", "--reuse", rows=rows, invalid=True)
    assert values(a) == values(d) != values(b) == values(e)
    assert c["error"]["code"] == "E_STOCHASTIC"
    for n, row in [("4", a), ("5", b)]:
        vt = call("inspect", typed, "--seed", n)["devices"][1]["vto"]
        assert .3 <= vt <= .5
        expected = -100e-6*(1-vt)**2
        assert abs(values(row)["drain"] - expected) < 1e-16


def wrappers(deck):
    # The global draw must use basis=.5 even when first requested through
    # a local model with basis=5. Checked instance paths are case sensitive.
    lib = deck.with_suffix(".lib")
    lib.write_text(""".param basis=.5 shared=agauss(basis,.01,1)
.subckt twin d local copy direct
.param basis=5 z=aunif(0,.1) alias=z
.model n nmos level=1 vto=shared kp=200u
M1 d d 0 0 n w=1u l=1u
V1 local 0 z
V2 copy 0 alias
V3 direct 0 aunif(0,.1)
.ends
.subckt readout a
V1 a 0 shared
.ends
""")
    typed = deck.with_suffix(".mi")
    typed.write_text(f'''components fab from "{lib.name}" spice
net a, b, c, d, e, f, g, h, i
left = fab.twin(d=a, local=b, copy=c, direct=d)
Left = fab.twin(d=e, local=f, copy=g, direct=h)
meter = fab.readout(a=i)
rail = V(a, 0, 1V)
other = V(e, 0, 1V)
dc = op()
lot = dc.v(i)
l = dc.v(b)
lc = dc.v(c)
ld = dc.v(d)
r = dc.v(f)
rc = dc.v(g)
rd = dc.v(h)
ia = dc.i(rail.p)
ib = dc.i(other.p)
''')
    rows = f"a {typed} --seed 1\nb - --seed 2\nc - --seed 1\nd -\n"
    a, b, c, d = call("--stream", "--reuse", rows=rows, invalid=True)
    assert values(a) == values(c) != values(b)
    assert d["error"]["code"] == "E_STOCHASTIC"
    for row in (a, b):
        v = values(row)
        assert v["l"] == v["lc"] != v["r"] == v["rc"]
        assert len({v[k] for k in ("l", "r", "ld", "rd")}) == 4
        assert .4 < v["lot"] < .6
        assert v["ia"] == v["ib"] and abs(v["ia"] + 100e-6*(1-v["lot"])**2) < 1e-16
    # Remove the earlier-sorted alias that triggered recursive resolution.
    # A caller-dependent key would silently reseed the local parameter.
    lib.write_text(lib.read_text().replace(" alias=z", "").replace("0 alias", "0 z"))
    assert values(call(typed, "--seed", "1")) == values(a)


def dormant_wrapper(deck):
    lib = deck.with_suffix(".lib")
    typed = deck.with_suffix(".mi")
    typed.write_text(f'''components fab from "{lib.name}" spice
net a
rail = V(a, 0, 1V)
dut = fab.tap(p=a)
bias = op()
id = bias.i(rail)
''')
    template = """.param vt=.99
.subckt tap p
.param lot=aunif(.5,.1) vt=lot
.model n nmos vto=.4 kp=200u
M1 p p 0 0 n w=1u l=1u
.ends
"""
    lib.write_text(template)
    assert math.isclose(values(call(typed))["id"], -36e-6, rel_tol=1e-12)
    for active in [template.replace("vto=.4","vto={vt}"),
                   template.replace("w=1u","w={vt*1u}")]:
        lib.write_text(active)
        assert call(typed,invalid=True)["error"]["code"] == "E_STOCHASTIC"
        current = values(call(typed, "--seed", "47"))["id"]
        assert -37e-6 < current < -14e-6
    lib.write_text(template.replace("aunif(.5,.1)", "{aunif(.5,.1)+}"))
    assert call(typed,invalid=True)["error"]["code"] == "E_PARAM"


def diagnostics(deck):
    for expr, code in [
        ("agauss(0,1)", "E_PARAM"), ("unif(0,1,2)", "E_SYNTAX"),
        ("agauss(1,1,0)", "E_PARAM"), ("gauss(1,-.5,2)", "E_PARAM"),
        ("aunif(1,-1)", "E_PARAM"), ("bif(1,2)", "E_STOCHASTIC"),
        ("gauss(1e308,1e308,1)", "E_PARAM")
    ]:
        deck.write_text(f".param bad={expr}\nV1 a 0 {{bad}}\n.op\n")
        row = call(deck, "--seed", "1", invalid=True)
        assert row["error"]["code"] == code, (expr, row)
    for flags in ["--seed -1", "--seed 1.2", "--seed 18446744073709551616",
                  "--seed 1 --seed 2", "--seed"]:
        p = subprocess.run([EXE, deck, *flags.split()], capture_output=True, timeout=5)
        assert p.returncode == 2 and b"E_OPTION" in p.stderr, (flags, p.stderr)


with tempfile.TemporaryDirectory() as folder:
    deck = Path(folder)/"pair.cir"
    laws(deck)
    inactive(deck)
    frozen(deck)
    wrappers(deck)
    dormant_wrapper(deck)
    diagnostics(deck)
