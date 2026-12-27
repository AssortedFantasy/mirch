"""Check continuous bridges against exact circuits with explicit internal taps."""
from fractions import Fraction as Q
import random
import sys

from bridge import run
from check import exact, enclosed


def circuit(devices, probe):
    return "".join(f"{name} {p} {n} {r}\n" for name, p, n, r in devices) + (
        f".op\n.measure y v({probe[0]},{probe[1]})\n")


def split(devices, k, t, tap):
    result = devices.copy()
    name, p, n, r = devices[k]
    if t == 0:
        return result,p
    if t == 1:
        return result,n
    result[k] = name, p, tap, Q(r)*t
    result.append((name+"tail",tap,n,Q(r)*(1-t)))
    return result,tap


def edits(devices, i, j, t, s):
    # New node labels do not overlap trial circuits.
    d,p = split(devices,i,t,100)
    d,n = split(d,j,s,101)
    return d,p,n


def score(d, probe, p, n, minimum):
    # Solve for the resistance with a test source at the actual taps and
    # use a 1-ohm physical bridge for the output response. All sample
    # positions and both pieces of each witness are exactly binary64.
    passive = [(name,a,b,r if name.startswith("R") else 0) for name,a,b,r in d]
    r = exact(passive+[("Itest",n,p,1)],(p,n))
    base = exact(d,probe)
    drop = base-exact(d+[("Rtest",p,n,1)],probe)
    return drop*(1+r)/(base-minimum)-r


def oracle(devices, probe, i, j, minimum):
    # Fit a full bivariate quadratic to six exact physical circuits and
    # check every stationary point, including a possible interior one.
    def f(t,s):
        d,p,n = edits(devices,i,j,t,s)
        return score(d,probe,p,n,minimum)

    h = Q(1,2)
    a = f(0,0)
    b,c = f(1,0)-a,f(0,1)-a
    d,e = 2*b-4*(f(h,0)-a),2*c-4*(f(0,h)-a)
    g = f(1,1)-a-b-c
    b -= d
    c -= e
    def poly(t,s):
        return a+b*t+c*s+d*t*t+e*s*s+g*t*s

    assert poly(h,h) == f(h,h)
    best = Q()
    points = [(0,0),(1,0),(0,1),(1,1)]
    for k in (0,1):
        if d:
            points.append((-(b+g*k)/(2*d),k))
        if e:
            points.append((k,-(c+g*k)/(2*e)))
    det = 4*d*e-g*g
    if det:
        points.append(((g*c-2*e*b)/det,(g*b-2*d*c)/det))
    for t,s in points:
        if 0 <= t <= 1 and 0 <= s <= 1:
            best = max(best,poly(t,s))
    return best


def audit(binary, devices, probe, i, j, limit, scan=False):
    mode = ["--wire",devices[i][0],"--wire",devices[j][0]] + (["--scan"] if scan else [])
    deck = circuit(devices,probe)
    data = run(binary,deck,limit,mode=mode)
    largest = oracle(devices,probe,i,j,Q(limit))
    try:
        f, stats = data["fault"], data["stats"]
        assert f["segment_pairs"] == stats["pruned"]+stats["checked"] == 1
        assert stats["curves"] == stats["checked"]*4
        if scan:
            assert not stats["pruned"]
        assert enclosed(f["critical_ohm"],largest)
        if largest == 0:
            assert data["results"]["y"]["status"] in ("no_destructive_bridge","unresolved_threshold")
            return
        assert data["status"] == "ok"
        taps = []
        for k,site in zip((i,j),f["witness"]):
            name,p,n,r = devices[k]
            assert name == site["segment"]
            assert (p,n) == (int(site["from"]),int(site["to"]))
            left,right = map(Q,site["split_ohm"])
            assert left+right == r
            taps.append(left/r)
        assert any(t in (0,1) for t in taps)
        d,p,n = edits(devices,i,j,*taps)
        at_witness = score(d,probe,p,n,Q(limit))
        assert enclosed(f["witness_critical_ohm"],at_witness)
        assert f["critical_ohm"][0] <= at_witness <= largest
        for state in ("pass","fail"):
            answer = exact(d+[("Rtest",p,n,f[state+"_ohm"])],probe)
            assert enclosed(f[state+"_range_V"],answer)
            assert (answer < limit) == (state == "fail")
    except Exception as exc:
        raise AssertionError((deck,mode,limit,data,largest)) from exc


def main(binary, repeats=8):
    whole = [("V1",1,0,1), ("Rtop",1,2,999000), ("Rbottom",2,0,1000)]
    probe = (2,0)
    deck = circuit(whole,probe)
    point = run(binary,deck,.0009,mode=["--to-ground"])
    assert abs(point["fault"]["critical_ohm"][0]-8991) < 1.e-8
    for parts in ((999000,), (500000,499000), (123456,321000,554544)):
        # Segment orientations intentionally alternate, and the middle
        # case places the worst site exactly at a junction.
        path = []
        for k,r in enumerate(parts):
            a,b = 1 if k == 0 else 10+k, 2 if k+1 == len(parts) else 11+k
            p,n = (a,b) if k%2 == 0 else (b,a)
            path.append((f"R{k}",p,n,r))
        segmentation = circuit(whole[::2]+path,probe)
        names = ",".join(v[0].lower() for v in path)
        for target in (["--to-ground"],["--to-node","0"],["--wire","Rbottom"]):
            data = run(binary,segmentation,.0009,mode=["--wire",names]+target)
            assert data["status"] == "ok", data
            fault = data["fault"]
            expected = 250000*Q(.0009)/(Q(1,1000)-Q(.0009))
            assert enclosed(fault["critical_ohm"],expected)
            assert fault["scope"] == "continuous_wires"
            assert abs(fault["witness"][0]["path_ohm"][0]-500000)<1.e-7
            assert fault["fail_range_V"][1]<.0009<fault["pass_range_V"][0]
    # Reversing wire order forces the interior contact onto side two.
    audit(binary,whole,probe,2,1,.0009)
    loop = run(binary,deck,.0009,mode=["--wire","Rbottom","--wire","Rbottom"])
    assert loop["status"] == "ok" and abs(loop["fault"]["critical_ohm"][0]-8991)<1.e-8
    fail = run(binary,deck,.0009,mode=["--wire","Rtop","--to-node","1"])
    assert fail["status"] == "incomplete" and fail["fault"]["critical_ohm"][0] == 0
    inert = run(binary,deck,.002,mode=["--wire","Rtop","--to-ground"])
    assert inert["results"]["y"]["status"] == "already_below_limit"
    lines = deck + "Rother 1 0 2\nRoff 3 0 2\n"
    for names in ("","Rmissing","Rtop,Rtop","Rtop,Roff","Rtop,","V1","Rtop,Rbottom,Rtop"):
        err = run(binary,lines,.0009,mode=["--wire",names,"--to-ground"])
        assert err["error"]["code"] == "E_FAULT_WIRE", err
    for args in (["--wire","Rtop"],["--to-node","1"],["--wire","Rtop","--wire","Rbottom","--to-ground"]):
        assert run(binary,deck,.0009,mode=args)["error"]["code"] == "E_FAULT_OPTION"
    for seed in range(repeats):
        rng = random.Random(7789+seed)
        n = rng.randrange(4,7)
        devices = [("I1",0,n,1),("V1",1,2 if seed%2 else 0,rng.choice((-2,1)))]
        edges = [(k,rng.randrange(k)) for k in range(1,n+1)]
        edges += [tuple(rng.sample(range(n+1),2)) for _ in range(n)]
        for k,(p,q) in enumerate(edges):
            devices.append((f"R{k}",p,q,rng.choice((.5,1,3,7))))
        probe = tuple(rng.sample(range(n+1),2))
        limit = float(exact(devices,probe))-rng.choice([.01,.125,.25])
        i,j = rng.sample(range(2,len(devices)),2)
        audit(binary,devices,probe,i,j,limit,scan=seed%2 == 0)


if __name__ == "__main__":
    main(sys.argv[1], *(int(v) for v in sys.argv[2:]))
