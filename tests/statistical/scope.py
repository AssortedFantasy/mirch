"""Compare sampling scope and amplifier offset. Optional second binary is ngspice 47."""
import json
import math
from pathlib import Path
import re
from statistics import correlation, mean, stdev
import subprocess
import sys
import tempfile


DRAW = "agauss(0,0.005,1)"
GLOBAL = ".param z=" + DRAW
PAIR = """.param process_draw=agauss(0,3m,1)
.param lot={process_draw}
.param mismatch=agauss(0,4m,1)
.subckt sensor p area=1 enabled=1
.param local_draw={mismatch}
.param offset={enabled ? local_draw/sqrt(area) : 0}
Vref p 0 {lot+offset}
.ends
Xa a sensor
Xb b sensor
Xc c sensor area=4
Xd d sensor enabled=0
Xe e sensor enabled=0
Eamp out 0 a b 10
"""


def examples():
    # Equal letters denote values that must be exactly equal.
    def pair(globals="", local="", expr="z", formal="", arg=""):
        return f"""{globals}
.subckt unit p q {formal}
{local}
V1 p 0 {{{expr}}}
V2 q 0 {{{expr}}}
.ends
Xa a b unit {arg}
Xb c d unit {arg}
"""
    yield "top", GLOBAL+"\n"+"".join(f"V{k} {k} 0 {{z}}\n" for k in "abcd"), "abcd"
    yield "global", pair(GLOBAL), "abcd"
    yield "local", pair(local=GLOBAL), "abcd"
    yield "alias", pair(GLOBAL, ".param hold={z}", "hold"), "aabb"
    yield "chain", pair(GLOBAL, ".param hold={z} again={hold}", "again"), "aabb"
    yield "lot", pair(GLOBAL+"\n.param hold={z}", expr="hold"), "aaaa"
    yield "formal", pair(formal="z="+DRAW), "abcd"
    yield "default", pair(GLOBAL, formal="v1x={z}", expr="v1x"), "aabb"
    yield "assignment", pair(GLOBAL, formal="k=0", arg="k={z}", expr="k"), "aabb"
    yield "function", pair(".func dev(x) {agauss(x,.1,1)}", expr="dev(1)"), "abcd"
    yield "function_alias", pair(".func dev(x) {agauss(x,.1,1)}", ".param z=dev(1)"), "aabb"
    yield "function_actual", pair(GLOBAL+"\n.func diff(x) {x-x}", expr="diff(z)"), "abcd"
    yield "device", pair(expr=DRAW), "abcd"
    yield "conditional", pair(".param z={1 ? "+DRAW+" : 0}"), "abcd"
    yield "model", """.param rnd=aunif(.4,.05)
.subckt cell a b
.model nm nmos level=1 vto={rnd} kp=200u
Vg g 0 1
Ra g a 1k
Rb g b 1k
M1 a g 0 0 nm w=1u l=1u
M2 b g 0 0 nm w=1u l=1u
.ends
Xa a b cell
Xb c d cell
""", "aabb"
    yield "nested", GLOBAL+"""
.subckt leaf p v=0
V1 p 0 {v}
.ends
.subckt parent p q
.param hold={z}
X1 p leaf v={hold}
X2 q leaf v={hold}
.ends
Xa a b parent
Xb c d parent
""", "aabb"


def mirch(binary, folder, src, names, count, policy="ngspice47"):
    deck = folder/"sample.cir"
    deck.write_text(src+".op\n"+"".join(f".measure m{k} v({k})\n" for k in names))
    rows = "".join(f"{i} {deck if not i else '-'} --seed {i} --sampling {policy}\n" for i in range(count))
    data = subprocess.check_output([binary, "--stream", "--reuse"], input=rows, text=True, timeout=25)
    result = [[row["results"]["m"+k]["value"] for k in names]
              for row in map(json.loads, data.splitlines())]
    assert len(result) == count
    return result


def reference(binary, folder, src, names, count):
    deck = folder/"reference.cir"
    deck.write_text("* sample scope\n"+src+".op\n.control\nset numdgt=17\nrun\nprint "+
                    " ".join(f"v({k})" for k in names)+"\nquit\n.endc\n.end\n")
    data = []
    for _ in range(count):
        p = subprocess.run([binary, "-n", "-b", deck], cwd=folder, capture_output=True,
                           text=True, timeout=10)
        assert p.returncode == 0, (src, p.stderr[:500])
        v = dict(re.findall(r"^v\((\w+)\)\s*=\s*(\S+)", p.stdout, re.M))
        assert all(k in v for k in names), (src, p.stderr)
        data.append([float(v[k]) for k in names])
    return data


def check(run, n):
    for label, src, pattern in examples():
        rows = run(src, "abcd", 4)
        for row in rows:
            for i in range(4):
                for j in range(i):
                    equal = math.isclose(row[i], row[j], rel_tol=1e-13, abs_tol=1e-15)
                    assert equal == (pattern[i] == pattern[j]), (label, row)
        assert len({r[0] for r in rows}) > 1, label

    # A direct distribution expands against the local geometry. A
    # second reference to the captured scalar must not redraw it.
    shadow = """.param base=1
.param draw=aunif(base,.01)
.subckt sensor p q base=5
.param alias={draw}
V1 p 0 {alias}
V2 q 0 {alias}
.ends
Xa a b sensor
Xb c d sensor base=3
"""
    for u,v,w,x in run(shadow,"abcd",4):
        assert u == v and w == x and abs(u-5)<.01 and abs(w-3)<.01, (u,v,w,x)

    function = shadow.replace(".param draw=aunif(base,.01)", ".func pick(x) {aunif(base,x)}")
    for u,v,w,x in run(function.replace("{draw}","{pick(.01)}"),"abcd",4):
        assert u == v and w == x and abs(u-5)<.01 and abs(w-3)<.01, (u,v,w,x)

    rows = run(PAIR, ["a","b","c","d","e","out"], n)
    a,b,c,d,e,out = zip(*rows)
    assert d == e
    assert all(math.isclose(y,10*(u-v),abs_tol=1e-14) for u,v,y in zip(a,b,out))
    residuals = [[u-v for u,v in zip(col,d)] for col in (a,b,c)]
    # Six standard errors. Gaussian SD has relative SE about 1/sqrt(2n).
    for col, sd in zip([a,b,d,*residuals,out], [.005,.005,.003,.004,.004,.002,.04*math.sqrt(2)]):
        assert abs(mean(col)) < 6*sd/math.sqrt(n)
        assert abs(stdev(col)/sd-1) < 6/math.sqrt(2*(n-1)), (stdev(col),sd)
    for col, other, rho in [(a,b,.36), (residuals[0],residuals[1],0), (residuals[0],d,0)]:
        assert abs(math.atanh(correlation(col,other))-math.atanh(rho)) < 6/math.sqrt(n-3)
    return dict(trials=n, offset_sd_V=stdev(out), correlation=correlation(a,b),
                sigma_V=list(map(stdev,residuals)), outside_50mV=sum(abs(x)>.05 for x in out))


def qualify(binary, folder, ng=None):
    result = {"mirch": check(lambda *args: mirch(binary,folder,*args), 2048)}
    native = mirch(binary,folder,PAIR,["out"],32,"native")
    assert all(row == [0] for row in native)
    if ng:
        result["ngspice"] = check(lambda *args: reference(ng,folder,*args), 512)
    return result


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        print(json.dumps(qualify(Path(sys.argv[1]).resolve(), Path(folder),
                                 Path(sys.argv[2]).resolve() if len(sys.argv)>2 else None), indent=2))
