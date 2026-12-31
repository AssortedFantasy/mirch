"""Check the extracted solver against circuit equations without diagonalization."""

import json
import math
from pathlib import Path
import random
import subprocess
import sys

from forest import forest

BINARY = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()


def run(deck, method="coupled-grid", status="ok", *, times=None):
    proc = subprocess.run([BINARY, "--extract", "-"], input=deck, capture_output=True,
                          text=True, timeout=15)
    try:
        data = json.loads(proc.stdout)
        if ((proc.returncode == 0) != (status == "ok") or data["status"] != status
                or (method and data["stats"]["method"] != method)):
            raise AssertionError(f"{proc.stdout}\n{proc.stderr}")
    except Exception:
        print(deck, file=sys.stderr)
        raise
    if times is not None:
        times.update(data["stats"]["extremum_at"])
    return data["results"]


def check(results, key, unit, expected, limit):
    r = results[key]
    if r["status"] != "ok" or r["unit"] != unit or not abs(r["value"]-expected) <= limit:
        raise AssertionError(f"{key} got {r}, expected {expected:.16g} {unit} ± {limit:g}")


def pair():
    deck = """Va drive 0 1
Ra drive a 1k
Rb 0 b 1k
Ca a 0 1n
Cb 0 b 1n
Cc a b 500p
.tran to=1000 init=given
.measure edge v(a) rise=1 level=0.5
.measure enter v(b) rise=1 level=0.1
.measure leave v(b) fall=1 level=0.1
.measure peak v(b) max
.measure dip v(0,b) min
.measure clipped v(b) max from=3u to=5u
.measure total i(Va) integral
.measure absent v(b) rise=1 level=0.126
.measure tangent v(b) rise=1 level=0.125
"""
    times = {}
    results = run(deck, status="incomplete", times=times)
    assert set(times) == {"peak", "dip", "clipped"}, times
    for key in ("peak", "dip"):
        assert abs(times[key]-2e-6*math.log(2)) < 1e-13, times
    assert times["clipped"] == 3e-6, times
    golden = (math.sqrt(5)-1)/2
    check(results, "edge", "s", -2e-6*math.log(golden), 1e-17)
    for key, z in (("enter", 1), ("leave", -1)):
        check(results, key, "s", -2e-6*math.log((1+z*math.sqrt(.2))/2), 1e-17)
    check(results, "peak", "V", .125, 1e-10)
    check(results, "dip", "V", -.125, 1e-10)
    check(results, "clipped", "V", .5*(math.exp(-1.5)-math.exp(-3)), 1e-10)
    check(results, "total", "C", -1.5e-9, 1e-20)
    if results["absent"]["status"] != "no_crossing_in_window":
        raise AssertionError(f"invented crossing {results}")
    if results["tangent"]["status"] != "uncertain_crossing":
        raise AssertionError(f"missed tangent ambiguity {results}")


def rk4(lanes, n, ratio, steps, change=None):
    """Solve physical KCL in RC units. A direct tridiagonal C solve per depth."""
    m = len(lanes)
    r=[1.]*(m*n)
    cap=[1.]*(m*n)
    across=[0.]*n+[ratio]*((m-1)*n)+[0.]*n
    if change:
        kind,p,value=change
        {"R":r,"C":cap,"CY":across}[kind][p]=value

    def derivative(x):
        f = [0.] * len(x)
        for j in range(n):
            alpha = 0.
            for i in range(m):
                p = i*n + j
                left = lanes[i] if j == 0 else x[p-1]
                right = x[p] if j+1 == n else x[p+1]
                lo=across[p]
                hi=across[p+n]
                load = cap[p] + lo*(1-alpha) + hi
                alpha = hi/load
                left_flow=(left-x[p])/r[p]
                right_flow=0. if j+1==n else (right-x[p])/r[p+1]
                f[p] = (left_flow+right_flow + (lo*f[p-n] if i else 0))/load
                inv[i] = alpha
            for i in reversed(range(m-1)):
                p = i*n + j
                f[p] += inv[i]*f[p+n]
        for i in range(m):
            f[m*n+i] = (x[i*n]-lanes[i])/r[i*n]
        return f

    inv = [0.]*m
    x = [0.]*(m*n+m)
    h = 3.25/steps
    for _ in range(steps):
        a = derivative(x)
        b = derivative([z+h*dz/2 for z, dz in zip(x, a)])
        c = derivative([z+h*dz/2 for z, dz in zip(x, b)])
        d = derivative([z+h*dz for z, dz in zip(x, c)])
        x = [z + h*(p+2*q+2*r+s)/6 for z, p, q, r, s in zip(x,a,b,c,d)]
    return x


def shuffled():
    n, ratio = 7, .47
    lanes = [1., -.7, 1., 0., .33]
    m = len(lanes)
    # Two lanes share the same rail. Reverse one V source and ground
    # a quiet lane directly rather than through an ideal voltage source.
    rails = ["a", "b", "a", "0", "c"]
    lines = ["VA a 0 1", "VB 0 b .7", "VC c 0 .33"]
    edges = []
    for i, rail in enumerate(rails):
        prev = rail
        for j in range(n):
            p = i*n+j
            node = f"x{p}"
            lines.extend([f"R{p} {node} {prev} 1k", f"C{p} 0 {node} 1n"])
            if i:
                lines.append(f"CY{p} x{p-n} {node} 470p")
            edges.append(f".measure tap{p} v({node}) at=3.25u")
            prev = node
    for rail in ("a", "b", "c"):
        edges.append(f".measure i{rail} i(V{rail}) at=3.25u")
        edges.append(f".measure q{rail} i(V{rail}) integral")
    edges.append(".measure diff v(x7,x34) at=3.25u")
    fine = rk4(lanes, n, ratio, 512)
    coarse = rk4(lanes, n, ratio, 256)
    diff = max(abs(a-b) for a,b in zip(fine,coarse))
    if diff > 5e-10:
        raise AssertionError(f"RK4 oracle did not settle {diff}")
    for seed in (23, 481):
        random.Random(seed).shuffle(lines)
        deck = "\n".join(lines+[".tran to=3.25u init=given"]+edges)
        results = run(deck)
        for p in range(n*m):
            check(results, f"tap{p}", "V", fine[p], 1e-10)
        check(results, "diff", "V", fine[7]-fine[34], 1e-10)
        for rail, sign in (("a",1), ("b",-1), ("c",1)):
            taps = [i for i,r in enumerate(rails) if r == rail]
            current = sum(fine[i*n]-lanes[i] for i in taps)
            charge = sum(fine[m*n+i] for i in taps)
            check(results, "i"+rail, "A", sign*current*1e-3, 1e-13)
            check(results, "q"+rail, "C", sign*charge*1e-9, 1e-19)
    # A single differing cross-capacitance or shunt invalidates separation.
    for edit in ("CY7 x0 x7 470p", "C7 0 x7 1n"):
        altered = deck.replace(edit, edit.rsplit(" ",1)[0]+" 1.07n")
        r = run(altered, method=None)
        if abs(r["tap7"]["value"]-fine[7]) < 1e-5:
            raise AssertionError(f"ignored {edit}")



def local_edits():
    rng=random.Random(733)
    lanes=[1.,-.4,.1,.7,0.,-.7,.2,0.,.3,-.8,.2,.4]
    n=8
    for kind,p,w in (("CY",8,.12),("CY",35,1.63),("CY",86,.470001),("CY",24,0.),
                     ("C",43,.6),("C",72,0.),("R",42,.75),("R",16,2.1)):
        lines=[]
        for i,u in enumerate(lanes):
            lines.append(f"V{i} v{i} 0 {u}")
            prev=f"v{i}"
            for j in range(n):
                t=i*n+j
                r=w if t==p and kind=="R" else 1.
                cap=w if t==p and kind=="C" else 1.
                across=w if t==p and kind=="CY" else .47
                lines.append(f"R{t} x{t} {prev} {r}k")
                if cap:
                    lines.append(f"C{t} 0 x{t} {cap}n")
                if i and across:
                    lines.append(f"CY{t} x{t-n} x{t} {across}n")
                prev=f"x{t}"
        if w>1:
            # The exceptional value can occur before every regular one.
            lines.sort(key=lambda s:not s.startswith(f"{kind}{p} "))
        else:
            rng.shuffle(lines)
        taps=sorted({0,13,p,p-n,p+1})
        qs=[f".measure tap{t} v(x{t}) at=3.25u" for t in taps]
        qs.append(f".measure pair v(x{p},x{p-n}) at=3.25u")
        qs.append(f".measure qi i(V{p//n}) integral")
        deck="\n".join(lines+[".tran to=3.25u init=given"]+qs)
        results=run(deck,method="coupled-edit")
        expected=rk4(lanes,n,.47,512,(kind,p,w))
        for t in taps:
            check(results,f"tap{t}","V",expected[t],1e-10)
        check(results,"pair","V",expected[p]-expected[p-n],1e-10)
        check(results,"qi","C",expected[n*len(lanes)+p//n]*1e-9,1e-19)


def staggered():
    deck="""Va top 0 PULSE(0 1 0 100n 100n 4u 10u)
Vb 0 sink PWL(0 -1 200n -1 600n 0 5u 0)
Ra top a 1k
Rb sink b 1k
Ca a 0 1n
Cb b 0 1n
CX a b .5n
.tran to=20u
.measure a1 v(a) at=1u
.measure b1 v(b) at=1u
.measure edge v(a) rise=2 level=.5
.measure drop v(a) fall=2 level=.5
.measure pk v(a) max
.measure total i(Va) integral
.measure totalb i(Vb) integral
.measure clipped i(Va) integral from=.01u to=3.9u
.measure branch i(Va) at=10.05u
.measure all v(a,b) integral
.measure direct v(top) rise=2 level=.5
"""
    # Independent first-order equations for the sum and difference.
    points=[(0,0,1),(.1,1,1),(.2,1,1),(.6,1,0),(4.1,1,0),(4.2,0,0),
            (10,0,0),(10.1,1,0),(14.1,1,0),(14.2,0,0),(20,0,0)]

    def sample(t,given):
        total,delta=(0,0) if given else (1,-1)
        integral=0.
        for (a,u,v),(b,w,z) in zip(points,points[1:]):
            dt=min(b,t)-a
            step=(w-u)/(b-a)
            other=(z-v)/(b-a)
            du,dv=step+other,step-other
            total=(u+v)+du*(dt-1)+(total-u-v+du)*math.exp(-dt)
            start=delta
            delta=(u-v)+dv*(dt-2)+(delta-u+v+2*dv)*math.exp(-dt/2)
            integral+=(u-v)*dt+dv*dt**2/2-2*(delta-start)
            if t<=b:
                break
        return (total+delta)/2,(total-delta)/2,integral

    for given in (False,True):
        text=deck.replace("to=20u","to=20u init=given") if given else deck
        results=run(text,method="coupled-pwl")
        def at(t):
            return sample(t,given)

        def charge(t):
            a,b,_=at(t)
            return -1.5*a+.5*b,-.5*a+1.5*b

        a,b,_=at(1)
        check(results,"a1","V",a,1e-11)
        check(results,"b1","V",b,1e-11)
        for metric,sign,x,y in (("edge",1,10,14),("drop",-1,14.2,20)):
            for _ in range(52):
                mid=(x+y)/2
                if sign*(at(mid)[0]-.5)<0:
                    x=mid
                else:
                    y=mid
            check(results,metric,"s",mid*1e-6,1e-16)
        peaks=[]
        for x,y in ((4.1,4.2),(14.1,14.2)):
            for _ in range(56):
                lo,hi=(2*x+y)/3,(x+2*y)/3
                if at(lo)[0]<at(hi)[0]:
                    x=lo
                else:
                    y=hi
            peaks.append(at((x+y)/2)[0])
        check(results,"pk","V",max(peaks),1e-9)
        check(results,"direct","s",10.05e-6,1e-16)
        check(results,"branch","A",(at(10.05)[0]-.5)*1e-3,1e-14)
        check(results,"all","V*s",at(20)[2]*1e-6,1e-16)
        for i,name in enumerate(("total","totalb")):
            check(results,name,"C",(charge(20)[i]-charge(0)[i])*1e-9,1e-19)
        check(results,"clipped","C",(charge(3.9)[0]-charge(.01)[0])*1e-9,1e-19)

    # A rise ten orders shorter than the slowest time scale. The ramp's
    # charge approaches its triangular area even over that one interval.
    tiny=deck.split(".tran")[0].replace("100n 100n","1e-16 1e-16")
    tiny+=".tran to=1e-16\n.measure impulse i(Va) integral\n"
    check(run(tiny,method="coupled-pwl"),"impulse","C",-5e-20,1e-28)


def periodic():
    # Over 8,000 nominal periods fit in the window, but there are only
    # two intervals before stop. The second drive never starts. The
    # difference y=a-b satisfies 2 y' + y = ramp during the last 1/8 s.
    delayed = """Va src_a 0 pulse(0 1 8192 .125 .125 .25 1)
Ra src_a a 1
Ca a 0 1
Vb src_b 0 pulse(0 1 8193 .125 .125 .25 1)
Rb src_b b 1
Cb b 0 1
Cc a b .5
.tran to=8192.125 maxsteps=1
.measure late v(a,b) at=8192.125
"""
    check(run(delayed,method="coupled-pwl"),"late","V",1+16*math.expm1(-1/16),1e-14)

    deck="""Va in 0 PULSE(0 1 0 1 1 6 16)
Vb sink 0 0
Ra in a 1k
Rb sink b 1k
Ca a 0 1m
Cb b 0 1m
Cx a b .5m
.tran to=16000000000
.measure first v(a) rise=1 level=.5
.measure last v(a) rise=1000000000 level=.5
.measure final v(a) at=16000000000
.measure victim v(b) rise=1000000000 level=.05
.measure peak v(b) max
.measure dip v(b) min
.measure charge i(Va) integral
.measure hold v(a) integral
"""
    def cycle(initial,tau,t):
        y=initial
        for h,start,end in ((1,0,1),(6,1,1),(1,1,0),(8,0,0)):
            dt=min(t,h)
            slope=(end-start)/h
            y=start+slope*(dt-tau)+(y-start+slope*tau)*math.exp(-dt/tau)
            t-=dt
            if not t:
                break
        return y

    start=[0.,0.]
    for _ in range(32):
        start=[cycle(y,tau,16) for tau,y in enumerate(start,1)]
    def value(t,sign,late):
        x,y=start if late else (0.,0.)
        return .5*(cycle(x,1,t)+sign*cycle(y,2,t))

    def extreme(a,b,sign,late):
        for _ in range(56):
            l,r=(2*a+b)/3,(a+2*b)/3
            if sign*value(l,-1,late)<sign*value(r,-1,late):
                a=l
            else:
                b=r
        return value((a+b)/2,-1,late)

    peak=extreme(1,4,1,False)
    late_peak=extreme(1,4,1,True)
    if peak<=late_peak:
        raise AssertionError("startup-only crosstalk control not discriminating")
    # At this level only the initial cycle crosses. The solver must not
    # extrapolate one event per period from its first observation.
    deck+=f".measure once v(b) rise=2 level={(peak+late_peak)/2}\n"
    # The first peak and a window in the billionth cycle require
    # different offsets. Replay the late witness in the original phase.
    deck+=".measure last_dip v(b) min from=15999999991 to=15999999996\n"
    times={}
    results=run(deck,method="coupled-periodic",status="incomplete",times=times)
    assert 1<times["peak"]<4 and 8<times["last_dip"]%16<11 and times["last_dip"]>15999999991, times
    for name in ("peak","dip","last_dip"):
        t=times[name]
        x,y=0.,0.
        for _ in range(min(32,int(t/16))):
            x,y=cycle(x,1,16),cycle(y,2,16)
        check(results,name,"V",.5*(cycle(x,1,t%16)-cycle(y,2,t%16)),1e-9)
    if results["once"]["status"]!="no_crossing_in_window":
        raise AssertionError(f"wrong startup count {results['once']}")
    for name,sign,target,late in (("first",1,.5,False),("last",1,.5,True),
                                 ("victim",-1,.05,True)):
        a,b=0.,2.
        for _ in range(54):
            mid=(a+b)/2
            if value(mid,sign,late)<target:
                a=mid
            else:
                b=mid
        edge=(15999999984 if late else 0)+mid
        check(results,name,"s",edge,2*math.ulp(edge)+1e-11)
    check(results,"peak","V",peak,1e-9)
    check(results,"dip","V",extreme(8,11,-1,True),1e-9)
    a,b=value(0,1,True),value(0,-1,True)
    q=-.0015*a+.0005*b
    check(results,"final","V",a,1e-12)
    check(results,"charge","C",q,1e-15)
    check(results,"hold","V*s",7e9+1000*q,2e-6)

    # Compare clipped windows and opposing pulses from a non-steady
    # start to an explicit PWL rollout of the same two drive histories.
    signals=[(0,1),(1,0)]
    pulse="".join(f"V{i} v{i} 0 pulse({a} {b} 0 1 1 6 16)\n"
                  for i,(a,b) in enumerate(signals))
    pieces=[]
    for i,(a,b) in enumerate(signals):
        line=f"V{i} v{i} 0 pwl("
        for k in range(38):
            line+=f"{16*k} {a} {16*k+1} {b} {16*k+7} {b} {16*k+8} {a} "
        pieces.append(line+")\n")
    body="""R0 v0 a 1k
R1 v1 b 1k
Ca a 0 1m
Cb b 0 1.3m
Cab b a .5m
.tran to=589 init=given
.measure tap v(a,b) at=585.25
.measure rise v(a) rise=27 level=.55 from=13.1 to=558.3
.measure down v(b) fall=23 level=.45 from=38 to=564
.measure q i(V1) integral from=6.2 to=567.3
.measure total i(V0) integral
.measure hi v(a,b) max from=9.1 to=565
.measure lo v(a,b) min from=6.7 to=587
"""
    direct=run("".join(pieces)+body,method="coupled-edit-pwl")
    skipped=run(pulse+body,method="coupled-periodic")
    for key,r in direct.items():
        check(skipped,key,r["unit"],r["value"],1e-12 if r["unit"]=="C" else 1e-8)


    # Compare a delayed, decimal pulse against its explicitly rounded
    # PWL corners. Pre-delay state, the first edge, signs and clipped
    # charge all survive the transition into the periodic representation.
    single="""V0 in 0 pulse(.1 1 2.3n 1.1n 1.3n 5.6n 16.7n)
"""
    knots=["0 .1"]
    for i in range(64):
        base=2.3+16.7*i
        for t,v in ((0,.1),(1.1,1),(6.7,1),(8,.1)):
            knots.append(f"{base+t}n {v}")
    explicit="V0 in 0 pwl("+" ".join(knots)+")\n"
    core="""Ra in a 1k
Rb 0 b 1k
Ca a 0 1p
Cb b 0 1p
Cx a b .5p
.tran to=1068n init=given
.measure before v(a) at=1n
.measure early v(a) rise=1 level=.03
.measure first v(a) rise=1 level=.5
.measure late v(a) rise=64 level=.5
.measure victim v(b) rise=64 level=.05
.measure final v(a) at=1068n
.measure peak v(b) max
.measure valley v(b) min
.measure charge i(V0) integral from=1n
.measure area v(a) integral
"""
    a=run(explicit+core,method="coupled-pwl")
    b=run(single+core,method="coupled-periodic")
    limits={"s":1e-18,"V":2e-9,"C":1e-21,"V*s":1e-18}
    for key,r in a.items():
        check(b,key,r["unit"],r["value"],limits[r["unit"]])
    large=(single+core).replace("to=1068n","to=16.7000000023")
    large=large.replace("rise=64","rise=1000000000")
    billion=run(large,method="coupled-periodic")
    for key in ("late","victim"):
        check(billion,key,"s",a[key]["value"]+(10**9-64)*16.7e-9,2e-14)


def irregular():
    """Nonuniform 96-node mesh with lateral resistors and a capacitance chain."""
    n=96
    rng=random.Random(853)
    lines=["Vtop in 0 1", "Vlow 0 sink .2", "Iload in x11 40u"]
    shunts=[rng.uniform(.8,1.7) for _ in range(n)]
    mutual=[0.]+[rng.uniform(.1,.8) for _ in range(n-1)]+[0.]
    edges=[]
    for i in range(n):
        lines.append(f"C{i} 0 x{i} {shunts[i]}n")
        if i:
            lines.append(f"CY{i} x{i} x{i-1} {mutual[i]}n")
        if i%8==0:
            edges.append((i,-1,rng.uniform(.7,1.1)))
        else:
            edges.append((i,i-1,rng.uniform(.7,1.9)))
        if i%8==7:
            edges.append((i,-2,rng.uniform(.9,1.4)))
        if i>=8:
            edges.append((i,i-8,rng.uniform(.9,2.0)))
        if i>=11 and i%3==1:
            edges.append((i,i-11,1.5))
    for k,(i,j,z) in enumerate(edges):
        other="in" if j==-1 else "sink" if j==-2 else f"x{j}"
        lines.append(f"R{k} {other} x{i} {z}k")

    def derivative(x):
        # Time in us, current in mA. Compute physically signed branch
        # currents (the low source points from ground to the local rail).
        y=[0.]*(n+2)
        y[n]=-.04
        y[11]=.04
        for i,j,z in edges:
            flow=((1. if j==-1 else -.2 if j==-2 else x[j])-x[i])/z
            y[i]+=flow
            if j==-1:
                y[n]-=flow
            elif j==-2:
                y[n+1]+=flow
            else:
                y[j]-=flow
        upper=[0.]*n
        for i in range(n):
            den=shunts[i]+mutual[i]*(1-upper[i-1])+mutual[i+1]
            upper[i]=mutual[i+1]/den
            y[i]=(y[i]+mutual[i]*y[i-1])/den
        for i in reversed(range(n-1)):
            y[i]+=upper[i]*y[i+1]
        return y

    def advance(t,steps):
        x=[0.]*(n+2)
        h=t/steps
        for _ in range(steps):
            a=derivative(x)
            b=derivative([v+h*s/2 for v,s in zip(x,a)])
            c=derivative([v+h*s/2 for v,s in zip(x,b)])
            d=derivative([v+h*s for v,s in zip(x,c)])
            x=[v+h*(p+2*q+2*r+s)/6 for v,p,q,r,s in zip(x,a,b,c,d)]
        return x

    fine=advance(1.5,384)
    coarse=advance(1.5,192)
    if max(abs(a-b) for a,b in zip(coarse,fine))>1e-9:
        raise AssertionError("irregular reference did not settle")
    level=advance(.7,256)[0]
    current=derivative(fine)
    tests=f""".tran to=1.5u init=given
.measure edge v(x0) rise=1 level={level}
.measure q0 i(Vtop) integral
.measure q1 i(Vlow) integral
.measure i0 i(Vtop) at=1.5u
.measure i1 i(Vlow) at=1.5u
.measure lead v(x0) max
.measure pair v(x11,x82) at=1.5u
.measure source v(in,x0) at=1.5u
.measure held v(sink) min
"""
    for i in (0,1,7,9,13,40,61,88,95):
        tests+=f".measure tap{i} v(x{i}) at=1.5u\n"
    for _ in range(2):
        rng.shuffle(lines)
        deck="\n".join(lines+[tests])
        r=run(deck,method="projected-rc")
        check(r,"edge","s",.7e-6,1e-13)
        check(r,"lead","V",fine[0],1e-8)
        check(r,"pair","V",fine[11]-fine[82],1e-8)
        check(r,"source","V",1-fine[0],1e-8)
        check(r,"held","V",-.2,1e-12)
        for i in range(2):
            check(r,f"q{i}","C",fine[n+i]*1e-9,1e-18)
            check(r,f"i{i}","A",current[n+i]*1e-3,1e-12)
        for i in (0,1,7,9,13,40,61,88,95):
            check(r,f"tap{i}","V",fine[i],1e-8)


if __name__ == "__main__":
    try:
        forest(BINARY, check)
        pair()
        shuffled()
        irregular()
        local_edits()
        staggered()
        periodic()
    except Exception:
        print(f"Replay with python3 tests/extracted/check.py {BINARY}", file=sys.stderr)
        raise
