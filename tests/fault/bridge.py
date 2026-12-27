"""Recover each exact critical bridge resistance from two explicit circuits."""
from fractions import Fraction
from itertools import combinations
import json
import random
import subprocess
import sys

from check import exact, enclosed


def run(binary, deck, minimum, *, mode=()):
    p = subprocess.run([binary, "--fault", f"bridge={minimum}", *mode, "-"], text=True,
                       capture_output=True, input=deck, timeout=10)
    data = json.loads(p.stdout)
    assert (p.returncode == 0) == (data["status"] == "ok"), p.stdout
    return data


def threshold(devices, probe, minimum, a, b, base):
    # Independently stamp a physical bridge at both 1 and 2 ohms. The
    # reciprocal drop is affine in the added resistance, by the linearity
    # of the numerator and denominator determinants in one conductance.
    drop1 = base-exact(devices + [("Radded",a,b,1)],probe)
    if drop1 <= 0:
        return Fraction()
    drop2 = base-exact(devices + [("Radded",a,b,2)],probe)
    root = 1+(1/(base-minimum)-1/drop1)/(1/drop2-1/drop1)
    return max(root,Fraction())


def audit(binary, devices, probe, minimum, ground=False, scan=False):
    deck = "".join(f"{name} {p} {n} {value}\n" for name, p, n, value in devices)
    deck += f".op\n.measure y v({probe[0]},{probe[1]})\n"
    nodes = sorted({t for _, p, n, _ in devices for t in (p,n)} | {0})
    base = exact(devices,probe)
    limit = Fraction(float(minimum))
    assert base > limit
    values = {(p,n):threshold(devices,probe,limit,p,n,base)
              for p,n in combinations(nodes,2) if not ground or p == 0}
    largest = max(values.values())
    winners = {pair for pair,r in values.items() if r == largest}
    mode = (["--scan"] if scan else []) + (["--to-ground"] if ground else [])
    data = run(binary,deck,minimum,mode=mode)
    try:
        f, stats = data["fault"], data["stats"]
        assert f["pairs"] == stats["pruned"]+stats["checked"] == len(values)
        if scan:
            assert stats["pruned"] == 0
        if largest == 0:
            assert data["results"]["y"]["status"] in ("no_destructive_bridge","unresolved_threshold")
            return
        assert enclosed(f["critical_ohm"],largest)
        assert f["contenders"] >= len(winners)
        if len(winners) == 1:
            assert data["status"] == "ok"
        else:
            assert data["results"]["y"]["status"] == "ambiguous_winner"
        p,n = sorted(map(int,f["witness"]))
        assert (p,n) in winners
        assert Fraction(f["fail_ohm"]) < largest < Fraction(f["pass_ohm"])
        for state in ("fail","pass"):
            value = exact(devices+[("Radded",p,n,f[state+"_ohm"])],probe)
            assert enclosed(f[state+"_range_V"],value)
            assert (value < limit) == (state == "fail")
    except Exception as e:
        raise AssertionError((deck,mode,minimum,data,largest,winners)) from e


def main(binary, repeats=8):
    divider = [("V1",1,0,1), ("R1",1,2,500000), ("R2",2,3,499000), ("R3",3,0,1000)]
    for scan in (False,True):
        audit(binary,divider,(3,0),.0009,scan=scan)
        audit(binary,divider,(3,0),.0009,ground=True,scan=scan)
        audit(binary,[("V1",1,0,1),("R1",1,0,1)],(1,0),.99,scan=scan)
        # Two distinct zero rails give equally weak destructive bridges.
        audit(binary,[("V1",1,0,0),("R1",2,0,1),("I1",0,2,1)],(2,0),.5,scan=scan)
        # Floating voltage source and a physically distinct alias across L.
        audit(binary,[("V1",1,2,1), ("L1",2,3,1), ("R1",1,0,1), ("R2",2,0,2),
                      ("R3",4,2,5), ("R4",4,0,4)],(1,4),.25,scan=scan)

    sample = "V1 in 0 1\nR1 in out 1k\nR2 out 0 1k\n.op\n.measure y v(out)\n"
    prediction = run(binary,sample,0.4)
    fresh = run(binary,sample,0.4,mode=["--fresh"])
    assert prediction["fault"]["witness"] == fresh["fault"]["witness"]
    assert prediction["stats"]["factors"] == 1 and prediction["stats"]["projected_checks"] == 2
    assert fresh["stats"]["factors"] == 3 and fresh["stats"]["projected_checks"] == 0
    for kind in ("fail_range_V","pass_range_V"):
        a,b = prediction["fault"][kind],fresh["fault"][kind]
        assert max(a[0],b[0]) <= min(a[1],b[1])

    for seed in range(repeats):
        rng = random.Random(475+seed)
        n = rng.randrange(4,8)
        devices = [("I1",0,n,1), ("V1",1,2 if seed % 2 else 0,rng.choice([-2,1]))]
        edges = [(i,rng.randrange(i)) for i in range(1,n+1)]
        edges += [tuple(rng.sample(range(n+1),2)) for _ in range(n)]
        for k,(p,q) in enumerate(edges):
            devices.append((f"R{k}",p,q,rng.choice((.5,1,3,7))))
        probe = tuple(rng.sample(range(n+1),2))
        limit = float(exact(devices,probe))-rng.choice([.01,.125,.25])
        audit(binary,devices,probe,limit,ground=seed%3 == 0,scan=seed%5 == 0)

    deck = "R1 n 0 1\nI1 0 n 1\n.op\n.measure y v(n)\n"
    assert run(binary,deck,1.1)["results"]["y"]["status"] == "already_below_limit"
    assert run(binary,deck,1)["results"]["y"]["status"] == "unresolved_margin"


if __name__ == "__main__":
    main(sys.argv[1], *(int(value) for value in sys.argv[2:]))
