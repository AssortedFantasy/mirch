"""Ask whether a high pulse occurred. Sample agreement alone never proves absence."""
import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path
import subprocess


class Unsupported(ValueError):
    pass


def ensure(condition, reason):
    if not condition:
        raise Unsupported(reason)


def controls(coeff):
    """Bernstein hull on [0,1] from ascending powers."""
    n = len(coeff)-1
    return [sum(coeff[j]*F(math.comb(i,j),math.comb(n,j)) for j in range(i+1))
            for i in range(n+1)]


def restrict(coeff, a, b):
    """Exact change of variable s = a + (b-a)u."""
    return [sum(coeff[i]*math.comb(i,j)*a**(i-j) for i in range(j,len(coeff)))*(b-a)**j
            for j in range(len(coeff))]


def dyadic_upper(x):
    scale = 1 << 110
    ensure(x <= 10**100, "enclosure grew too wide")
    return F(math.ceil(x*scale),scale)


def outward(x, up):
    y = float(x)
    if (up and y < x) or (not up and y > x):
        y = math.nextafter(y,math.inf if up else -math.inf)
    return y


def source(d,t):
    if "pwl" not in d:
        return F(d["value"])
    points = list(map(F,d["pwl"]))
    if t <= points[0]:
        return points[1]
    for a,x,b,y in zip(points[::2],points[1::2],points[2::2],points[3::2]):
        if t <= b:
            return x+(t-a)*(y-x)/(b-a)
    return points[-1]


class Network:
    """Rebuild explicit KCL independently of the numerical stamps."""
    def __init__(self, deck, header):
        ensure(deck["given"], "need prescribed initial conditions")
        self.names = header["names"]
        self.gamma = F(header["gamma"])
        self.fixed = {"0":F(0)}
        self.caps, self.ic = {}, {}
        for d in deck["devices"]:
            kind, (p,n,*_) = d["type"],d["pins"]
            ensure(kind in ["v","i","g","r","c"],"unsupported device "+kind)
            if kind in ["i","v"]:
                ensure("value" in d or (kind == "i" and "pwl" in d),
                       "only DC sources and PWL current sources")
            if kind in ["v","c"]:
                ensure((p == "0") != (n == "0"),"storage and supplies must be grounded")
                pin,sign = (p,1) if n == "0" else (n,-1)
                ensure(pin not in self.fixed and pin not in self.caps,
                       "expected one independent state or supply per node")
                if kind == "v":
                    self.fixed[pin] = sign*F(d["value"])
                else:
                    self.ic[pin] = sign*F(d["ic"])
                    self.caps[pin] = F(d["value"])
        ensure(self.caps and set(self.names) == (set(self.fixed)|set(self.caps))-{"0"},
               "every free voltage must have grounded storage")
        self.a = {p:{q:F(0) for q in self.caps} for p in self.caps}
        self.b = {p:F(0) for p in self.caps}
        self.drive = []
        for d in deck["devices"]:
            kind = d["type"]
            if kind in ["v","c"]:
                continue
            p,n,*control = d["pins"]
            for pin,sign in [(p,-1),(n,1)]:
                if pin in self.fixed:
                    continue
                coeff = sign/self.caps[pin]
                if kind == "i":
                    self.drive.append((pin,coeff,d))
                    continue
                if kind == "r":
                    coeff /= F(d["value"])
                    control = [p,n]
                else:
                    coeff *= F(d["value"])
                for key,gain in zip(control,[coeff,-coeff]):
                    if key in self.fixed:
                        self.b[pin] += gain*self.fixed[key]
                    else:
                        self.a[pin][key] += gain
        self.mu = max(row[p]+sum(abs(x) for q,x in row.items() if q != p)
                      for p,row in self.a.items())

    def interval(self, previous, current, corrections):
        t,u = F(previous["t"]),F(current["t"])
        h = u-t
        ensure(h > 0,"invalid trajectory times")
        b = {p:[x,F()] for p,x in self.b.items()}
        for p,g,d in self.drive:
            ensure(not any(t < F(k) < u for k in d.get("pwl",[])[::2]),"missed drive corner")
            left,right = source(d,t),source(d,u)
            b[p][0] += g*left
            b[p][1] += g*(right-left)
        g = self.gamma
        poly = {}
        for i,p in enumerate(self.names):
            if p not in self.caps:
                continue
            y,z = F(previous["x"][i]),F(current["x"][i])
            bend = (g*F(current["last"][i])-F(current["first"][i]))/(g*(1-2*g))
            poly[p] = [y,z-y-bend,bend]

        def rhs():
            # Right-hand side in normalized step time.
            return {p:[h*((b[p][k] if k < 2 else 0)+sum(
                       a*poly[q][k] for q,a in row.items() if a))
                       for k in range(len(poly[p]))] for p,row in self.a.items()}

        # One optional defect correction is a Picard integral. It is a
        # different observation of these records, with no solver retries.
        for _ in range(corrections):
            poly = {p:[poly[p][0]]+[v/(k+1) for k,v in enumerate(values)]
                    for p,values in rhs().items()}

        residual = F()
        for p,values in rhs().items():
            derivative = [(k+1)*v for k,v in enumerate(poly[p][1:])]+[F()]
            residual = max(residual,*map(abs,controls([x-y for x,y in zip(derivative,values)])))
        mismatch = max(abs(self.start[p]-poly[p][0]) for p in self.caps)
        growth = max(F(),h*self.mu)
        ensure(growth <= 32,"step logarithmic norm too large for this checker")
        m = max(1,math.ceil(2*growth))
        # For ds = 1, exp(growth) <= (1-growth/m)^(-m).
        self.radius = dyadic_upper((self.radius+mismatch+residual)/(1-growth/m)**m)
        self.start = {p:sum(values) for p,values in poly.items()}
        for p,value in self.fixed.items():
            poly[p] = [value]+[F()]*(2+corrections)
        return t,u,poly

    def begin(self):
        self.start = self.ic
        self.radius = F()


class Pulse:
    """Prove an ordered low/high/low witness, or exclusion over the window."""
    def __init__(self, q, pins, net):
        names = net.names+["0"]
        self.p,self.n = [names[i] for i in pins]
        self.mult = int(self.p in net.caps)+int(self.n in net.caps)
        self.a,self.b,self.level = map(F,[q["from"],q["to"],q["level"]])
        self.low = self.high = self.floor = None
        self.before = self.first_high = self.last_high = self.after = None
        self.possible_peak = []

    def piece(self, t, u, coeff, radius, depth=0):
        bounds = controls(coeff)
        lo,hi = min(bounds)-radius,max(bounds)+radius
        # Refine only the *proof* near possible crossings or peaks.
        tol = 2*F(math.ulp(float(self.level)))
        near = lo-tol <= self.level <= hi+tol
        interior = max(bounds[1:-1]) >= max(bounds[0],bounds[-1])-radius
        improve = (self.low is None or hi >= self.low) and interior
        if depth < 12 and (near or improve) and hi-lo > 3*radius and t < u:
            mid = (t+u)/2
            self.piece(t,mid,restrict(coeff,F(0),F(1,2)),radius,depth+1)
            self.piece(mid,u,restrict(coeff,F(1,2),F(1)),radius,depth+1)
            return
        self.high = hi if self.high is None else max(hi,self.high)
        self.floor = lo if self.floor is None else min(lo,self.floor)
        for time,value in [(t,bounds[0]),(u,bounds[-1])]:
            self.low = value-radius if self.low is None else max(self.low,value-radius)
            if self.after:
                continue
            # Use strict comparisons even after rounding the exported
            # voltage bound outward. Keep the adjacent sign witnesses.
            if outward(value+radius,True) < self.level:
                if self.first_high:
                    self.after = (time,value+radius)
                else:
                    self.before = (time,value+radius)
            if self.before and outward(value-radius,False) > self.level:
                self.last_high = (time,value-radius)
                if not self.first_high:
                    self.first_high = self.last_high
        if hi >= self.low:
            self.possible_peak.append((t,u,hi))

    def add(self,t,u,poly,radius):
        a,b = max(t,self.a),min(u,self.b)
        if a <= b:
            delta = [p-n for p,n in zip(poly[self.p],poly[self.n])]
            self.piece(a,b,restrict(delta,(a-t)/(u-t),(b-t)/(u-t)),radius*self.mult)

    def finish(self):
        ensure(self.high is not None,"no time coverage")
        data = {"peak_bounds":[outward(self.low,False),outward(self.high,True)]}
        active = [(t,u) for t,u,hi in self.possible_peak if hi >= self.low]
        data["peak_time_window"] = [outward(active[0][0],False),outward(active[-1][1],True)]
        if self.after:
            data.update(verdict="pulse", rise_between=[
                outward(self.before[0],False),outward(self.first_high[0],True)],
                fall_between=[outward(self.last_high[0],False),outward(self.after[0],True)],
                witnesses=[{"time_bounds":[outward(t,False),outward(t,True)],
                            ("upper" if below else "lower"):outward(v,below)}
                           for (t,v),below in [(self.before,True),(self.first_high,False),
                                               (self.last_high,False),(self.after,True)]])
        elif self.high < self.level or self.floor > self.level:
            data.update(verdict="absent",side="above" if self.floor > self.level else "below")
        else:
            data.update(verdict="unresolved",reason="enclosure overlaps the threshold")
        return data


def evaluate(records, corrections=1):
    deck,header,prev = next(records),next(records),next(records)
    if prev["t"] != 0:
        raise ValueError("missing initial state")
    probes = {}
    failure = None
    try:
        net = Network(deck,header)
        net.begin()
        for q in deck["queries"]:
            if q["metric"] in ["rise","fall"] and q["probe"].lower().startswith("v("):
                probes[q["name"]] = Pulse(q,header["pins"][q["name"]],net)
    except Unsupported as e:
        failure = str(e)
    seen = 0
    for current in records:
        if "probes" in current:
            if seen != current["steps"] or prev["t"] != deck["stop"]:
                raise ValueError("incomplete time coverage")
            for name,entry in current["probes"].items():
                if failure or name not in probes:
                    entry["physical"] = {"verdict":"unresolved",
                                         "reason":failure or "unsupported current observer"}
                else:
                    entry["physical"] = probes[name].finish()
            return current
        if not failure:
            try:
                t,u,poly = net.interval(prev,current,corrections)
                for probe in probes.values():
                    probe.add(t,u,poly,net.radius)
            except Unsupported as e:
                failure = str(e)
        prev = current
        seen += 1
    raise ValueError("missing final summary")


def run(exe, deck, corrections):
    with subprocess.Popen([exe,deck],stdout=subprocess.PIPE,text=True) as task:
        records = (json.loads(line) for line in task.stdout)
        try:
            result = evaluate(records,corrections)
        except Exception:
            task.terminate()
            raise
        if task.wait():
            raise RuntimeError("trajectory solve failed")
    result["corrections"] = corrections
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("deck",type=Path)
    p.add_argument("--solver",type=Path,default=Path("out/trajectory"))
    p.add_argument("--corrections",type=int,choices=range(4),default=1)
    args = p.parse_args()
    print(json.dumps(run(args.solver,args.deck,args.corrections),indent=2,allow_nan=False))
