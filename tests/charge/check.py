"""Analytic guard checks and adverse physical decks. Run with the Mirch binary."""
from fractions import Fraction as Q
from itertools import permutations
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[1] / "lab" / "charge"
sys.path.insert(0, str(LAB))
from prove import potential
from regions import min_cut


def check(condition, evidence):
    if not condition:
        raise AssertionError(evidence)


def guard(mirch, deck, status, *args, node="y"):
    cmd = [sys.executable, LAB / "prove.py", deck, node, "--mirch", mirch, "--details", *args]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=10)
    row = json.loads(proc.stdout)
    check(proc.returncode == ["proved", "violated", "inconclusive"].index(status)
          and row["status"] == status, (cmd, proc.stderr, row))
    return row


def simulate(mirch, deck, *args):
    row = json.loads(subprocess.check_output([mirch, "--generic", deck, *args], timeout=10))
    return {k: v["value"] for k,v in row["results"].items()}


def decks(mirch, folder):
    def make(name, text):
        path = folder / name
        path.write_text(text)
        return path

    nand = HERE / "nand.cir"
    uncertainty = ["--initial", "z=0:1", "--cap-tol", ".1"]
    safe = guard(mirch,nand,"proved","--at-least",".55","--set","Cy.c=75f",*uncertainty)
    check(abs(float(safe["bound_V"])-67.5/122.5) < 1e-14, safe)
    fail = guard(mirch,nand,"violated","--at-least",".5",*uncertainty)
    check(float(fail["witness"]["margin_C"]) > 0, fail)
    check(simulate(mirch,nand)["read"] < .2 and simulate(mirch,nand,"hidden=.8")["read"] > .99,
          "different hidden histories should have opposite logic levels")
    # A statement proved with one transistor off cannot survive a free gate.
    guard(mirch,nand,"inconclusive","--at-least",".55","--set","Cy.c=75f",
          "--input","b=0:1",*uncertainty)

    mirror = make("mirror.cir", nand.read_text().replace("rail 0 1", "rail 0 -1")
                  .replace("Va a 0", "Va 0 a").replace("ic=1","ic=-1")
                  .replace("nmos (level=1 vto=0.2","pmos (level=1 vto=-0.2")
                  .replace("pmod pmos (level=1 vto=-0.2", "pmod nmos (level=1 vto=0.2"))
    guard(mirch,mirror,"proved","--at-most","-.55","--set","Cy.c=75f",
          "--initial","z=-1:0","--cap-tol",".1")
    guard(mirch,mirror,"violated","--at-most","-.5")
    check(simulate(mirch,mirror)["read"] > -.2, "inverted NAND guard should fail")

    unsupported = make("coupled.cir", nand.read_text()+"Ccross y z 0.1f ic=1\n")
    row = guard(mirch,unsupported,"inconclusive","--at-least",".1")
    check("grounded" in row["reason"], row)
    row = guard(mirch, HERE.parents[1]/"examples"/"million.cir", "inconclusive",
                "--at-least", "0", node="common")
    check("replicas" in row["reason"],row)
    weak = HERE / "weak.cir"
    row = guard(mirch,weak,"proved","--at-least",".89")
    check(row["region"] == ["y","z"] and float(row["loss_limit_A"]) == 1e-6, row)
    check(simulate(mirch,weak)["low"] >= float(row["bound_V"]), "weak cut")
    sink = make("sink.cir","Cy y 0 100f ic=1\nI1 y 0 1u\n.tran to=10n init=given\n")
    row = guard(mirch,sink,"proved","--at-least",".899")
    check(abs(float(row["bound_V"])-.9) < 1e-14, row)

    read = HERE / "read.cir"
    corners = ["--box", "--cap-tol", ".3", "--kp-tol", ".15", "--vto-tol", ".02",
               "--initial", "q=0:.05", "--initial", "qb=.95:1",
               "--initial", "blb=.95:1", "--initial", "bl=0:1"]
    good = guard(mirch,read,"proved","--at-most",".182",*corners,node="q")
    check(good["method"] == "invariant-box" and good["bound_all_times"],good)
    # Independent closed-form check at the limiting Q upper face.
    x = float(good["bound_V"])
    pull_min = 85e-6*4*x*(.95-.32-x/2)
    access_max = 115e-6*(1-.28-x)**2
    check(.18 < x < .182 and pull_min >= access_max,good)
    guard(mirch,read,"proved","--at-least",".95",*corners,node="qb")
    copies = guard(mirch,read,"proved","--at-most",".182",*corners,
                   "--repeat-at","bl,blb",node="q")
    check(copies["copies"]["count"] == "any_positive_integer", copies)
    guard(mirch,read,"inconclusive","--at-most",".182",*corners,
          "--repeat-at","rail",node="q")
    change = "Mpd.w=.5u"
    failed = guard(mirch,read,"violated","--at-most",".182",*corners,"--set",change,node="q")
    check(float(failed["witness"]["end_s"]) < 1.1e-9,failed)
    check(simulate(mirch,read)["upset"] < x and simulate(mirch,read,change)["stored"] > .99, failed)

    star = HERE / "star.cir"
    row = guard(mirch,star,"proved","--at-least",".25")
    check(float(row["bound_V"]) == .25, row)
    values = simulate(mirch,star)
    check(abs(values["half"]-.5) < 1e-8 and abs(values["final"]-.25) < 1e-8, values)
    guard(mirch,star,"inconclusive","--at-least",".3")
    # A single copy of this star is safe, but extra fresh cold stores
    # on the same root can lower the voltage further.
    guard(mirch,star,"inconclusive","--at-least",".25","--repeat-at","y")
    warm = make("warm.cir",star.read_text().replace("ic=0","ic=.4",1).replace("ic=0","ic=.1"))
    row = guard(mirch,warm,"proved","--at-least",".4")
    check(abs(float(row["bound_V"])-.4) < 1e-14 and abs(simulate(mirch,warm)["low"]-.4) < 1e-8, row)

    text = ["V1 a 0 2", "Cy y 0 1f ic=1", ".model pass nmos (kp=100u vto=.3)"]
    prev = "y"
    for i in range(20):
        text += [f"M{i} {prev} a n{i} 0 pass", f"C{i} n{i} 0 1f ic=0"]
        prev = f"n{i}"
    path = make("path.cir","\n".join(text+[".tran to=1n init=given"]))
    row = guard(mirch,path,"proved","--at-least",".039","--cap-tol",".1","--input","a=0:2")
    check(row["method"] == "ordered-path" and abs(float(row["bound_V"])-.9/22.9) < 1e-14, row)


def properties():
    rng = random.Random(7371)
    for _ in range(32):
        y, cy = Q(rng.randint(-2,5),4), Q(rng.randint(1,7))
        stores = [(Q(rng.randint(-2,5),4),Q(rng.randint(1,7))) for _ in range(4)]
        outcomes = [y]
        for ordering in permutations(stores):
            v = y
            for z,c in ordering:
                v = (v*cy+z*c)/(cy+c)
                outcomes.append(v)
        gap = min(outcomes)-potential(y,cy,stores)
        check(0 <= gap <= Q(len(stores), 1<<192), (y, cy, stores, gap))

        # Check the graph heuristic against every region on small digraphs.
        nodes = set(range(6))
        costs = {p: Q(rng.randrange(10)) for p in nodes}
        graph = {p:{q:Q(rng.randrange(1,8)) for q in nodes
                    if p != q and (q==p+1 or rng.random() < .3)} for p in nodes}

        def score(s):
            return sum(costs[p]+sum(w for q,w in graph[p].items() if q not in s) for p in s)

        found = min_cut(0,nodes,costs,graph)
        reference = min(score({p for p in nodes if bits & (1<<p)}) for bits in range(1,64,2))
        check(0 in found and score(found) == reference,(found,costs,graph,reference))


if __name__ == "__main__":
    properties()
    with tempfile.TemporaryDirectory() as tmp:
        decks(sys.argv[1], Path(tmp))
