"""Replay the terminal ambiguity, inverse bounds and diagnostic loads."""
import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from bounds import audit, deck, read, transformed
from recover import recover, report

HERE = Path(__file__).resolve().parent


def require(condition, msg):
    if not condition:
        raise AssertionError(msg)


def near(label, value, expected, budget):
    if not abs(value-float(expected)) <= budget:
        raise AssertionError(f"{label} got {value} expected {float(expected)} ± {budget}")


def mirch(binary, text, expected="ok"):
    p = subprocess.run([binary, "-"], capture_output=True, input=text, text=True, timeout=10)
    row = json.loads(p.stdout)
    require(row["status"] == expected and p.returncode == (expected != "ok"), str(row))
    return row["results"]


def ngspice(binary, components, voltage, current, x, i):
    with TemporaryDirectory() as td:
        path = Path(td)/"case.cir"
        path.write_text("terminal ambiguity\n"+components+"""
.option klu reltol=1e-7
.control
set numdgt=17
set wr_singlescale
op
wrdata op.out v(x) i(Vin)
tran 1n 5u 0 1n uic
wrdata wave.out v(x) i(Vin)
.endc
.end
""")
        subprocess.run([binary, "-n", "-b", path], cwd=td, capture_output=True, text=True,
                       check=True, timeout=10)
        _, xv, iv = map(float, (Path(td)/"op.out").read_text().split())
        near("ngspice DC x", xv, voltage, 1e-12)
        near("ngspice DC i", iv, -current, 1e-14)
        last = None
        for line in (Path(td)/"wave.out").read_text().splitlines():
            t, v, a = map(float, line.split())
            if last and last[0] <= 1e-6 <= t:
                frac = (1e-6-last[0])/(t-last[0])
                near("ngspice x", last[1]+frac*(v-last[1]), x, 2e-7)
                near("ngspice i", last[2]+frac*(a-last[2]), i, 2e-10)
                return
            last = t,v,a
        raise AssertionError("missing sample at 1 µs")


def pair(binary, ng):
    terminal = {}
    for name, r, load, bleed, v, z in [
        ("low", 1560, 520, 6240, F(1,6), F(845,2)),
        ("high", 8840, 26520, 1632, F(1,2), F(13845,2)),
    ]:
        text = (HERE/(name+".cir")).read_text()
        bit = mirch(binary, text, "ok" if name == "high" else "incomplete")["bit"]
        if name == "high":
            near("bit arrival", bit["value"], 520e-9*math.log(3), 1e-10)
        else:
            require(bit["status"] == "no_crossing_in_window", str(bit))
        obs = []
        for shunt in (0,390,1560):
            components = text.split(".tran")[0].replace(" ic=0", "")
            g = F(1,load)
            if shunt:
                components += f"Rprobe x 0 {shunt}\n"
                g += F(1,shunt)
            yw = F(1,bleed)+1/(r+1/g)
            if shunt < 1560:
                require(terminal.setdefault(shunt,yw) == yw, "different w admittance")
            else:
                require(terminal.setdefault(shunt,yw) != yw or name == "low", "same w admittance")
            current = 1/(780+1/yw)
            w = 1-780*current
            voltage = w/(1+r*g)
            rows = mirch(binary, components+".op\n.measure v v(x)\n.measure i i(Vin)\n")
            near(name+" DC x", rows["v"]["value"], voltage, 1e-12)
            near(name+" DC i", rows["i"]["value"], -current, 1e-14)
            alpha = -math.expm1(-1e3*float(F(1,780)+yw))
            x, i = float(voltage)*alpha, (float(w)*alpha-1)/780
            sample = mirch(binary, components+".tran to=5u init=given\n"
                           ".measure v v(x) at=1u\n.measure i i(Vin) at=1u\n")
            near(name+" transient x", sample["v"]["value"], x, 1e-6)
            near(name+" transient i", sample["i"]["value"], i, 1e-9)
            if ng:
                ngspice(ng, components, voltage, current, x, i)
            if shunt:
                obs.append((F(shunt), current-base))
            else:
                base = current
                require(voltage == v, "nominal voltage")
        require(obs[0][1] == F(1,29250), "first diagnostic load disagrees")
        require(recover(F(1),obs,F(0)) == (v*v,v*v,z,z), "two-load inverse")
        for count, expected in [(1, "unresolved"), (2, "above" if name=="high" else "below")]:
            result = report(F(1),obs[:count],F("1e-8"),F(1,3))
            require(result["status"] == expected, str(result))
        # A physically unique answer can still be unresolved under measurement noise.
        if name == "low":
            close = [(F(s),v*v/(s+z)) for s in (10**9,10**9+100)]
            require(report(F(1),close,F("1e-15"),F(1,3))["status"] == "unresolved", "noise")
    require(recover(F(1),[(F(1),F(1)),(F(2),F(2))],F(0)) is None, "inconsistent readings")
    # A very weak transfer should survive rational arithmetic.
    q = F(1,10**60)
    require(recover(F(2),[(F(i),q/(i+7)) for i in [1,2,3]],F(0))
            == (2*q,2*q,F(7),F(7)), "tiny transfer")


def eliminate(graph, s):
    # Exact star-mesh reduction at real Laplace frequencies, independent
    # of the joint Dirichlet solve in bounds.py.
    _, hidden, edges, caps = graph
    y = dict(edges)
    def add(i,j,g):
        pair = tuple(sorted((i,j)))
        y[pair] = y.get(pair,F(0)) + g
    for i,c in caps.items():
        add(i,"0",c*s)
    for k in reversed(hidden):
        neighbors = [(j if i==k else i,y.pop((i,j))) for i,j in list(y) if k in (i,j)]
        total = sum(g for _,g in neighbors)
        for n,(i,gi) in enumerate(neighbors):
            for j,gj in neighbors[n+1:]:
                add(i,j,gi*gj/total)
    return {e:g for e,g in y.items() if g}


def dynamic_inverse(graph, s):
    # Independent star-mesh elimination at a real Laplace frequency.
    # Leave z exposed to get its exact voltage at this s, then treat
    # z as hidden when computing baseline and loaded terminal currents.
    ports, hidden, edges, caps = graph
    y = eliminate((ports, [i for i in hidden if i != "z"], edges, caps),s)
    total = sum(g for pair,g in y.items() if "z" in pair)
    h = 1-y.get(("0","z"),F(0))/total

    def delivered(network):
        return sum(g for pair,g in eliminate(network,s).items() if "0" in pair)
    base = delivered(graph)
    readings = []
    for resistance in (F(390),F(1560)):
        loaded = dict(edges)
        loaded["0","z"] = loaded.get(("0","z"), F(0)) + 1/resistance
        readings.append((resistance, delivered((ports,hidden,loaded,caps))-base))
    require(recover(F(1), readings, F(0)) == (h*h,h*h,1/total,1/total),
            f"Laplace inverse at s={s}")


def mesh(binary):
    graph = read(HERE/"mesh.cir",binary)
    u, top, z, port = audit(graph, "z")
    require(port == "b" and u["z"] == F(50,151) and u["z"]/top["z"] == F(550,5889),
            "mesh range")
    optimum = z/(u["z"]*top["z"])
    differences = []
    for t in (u,top):
        altered = transformed(graph,t)
        for s in (0, 1, 10**6, 10**12):
            dynamic_inverse(altered,s)
            require(eliminate(altered,s) == eliminate(graph,s), f"changed terminal map at s={s}")
        text = deck(altered)
        suffix = ".op\n.measure z v(z)\n.measure ia i(V0)\n.measure ib i(V1)\n"
        base = mirch(binary,text+suffix)
        near("endpoint witness",base["z"]["value"],u["z"]/t["z"],1e-12)
        deltas = []
        for r in (optimum/2,optimum,2*optimum):
            row = mirch(binary,text+f"Rprobe z 0 {float(r):.17g}\n"+suffix)
            change = sum(base[k]["value"]-row[k]["value"] for k in ("ia","ib"))
            near("predicted perturbation",change,u["z"]**2/(r*t["z"]**2+z),1e-14)
            deltas.append(change)
        differences.append(deltas)
    gaps = [x-y for x,y in zip(*differences,strict=True)]
    require(gaps[1] > max(gaps[0],gaps[2]), f"calibration gaps {gaps}")
    near("optimal separation",gaps[1],F(1405,7778312),1e-14)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", nargs="?", default="out/mirch")
    parser.add_argument("--ngspice", type=Path)
    args = parser.parse_args()
    pair(args.binary, args.ngspice.resolve() if args.ngspice else None)
    mesh(args.binary)
