"""Cross-check generic startup decisions, corners and overlap current analytically."""
import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import subprocess


@dataclass
class Case:
    name: str
    deck: str
    check: dict
    sensitive: bool = False


def kicks():
    latch = Path(__file__).with_name("latch.cir").read_text()
    latch = latch.replace("0.500000001","0.5").replace("0.499999999","0.5").replace("30n","65n")
    for ramp in (False,True):
        delay = 1.1-math.log(math.expm1(.1)/.1) if ramp else 0
        for exp in (11,13,15,17,18,20):
            amp = 10.**-exp
            wave = f"pwl(0 0 1n 0 1.1n {amp})" if ramp else str(amp)
            expected = 1e-9*(math.log1p(1e-4/amp)+delay)
            for swap in (False,True):
                a,b = ("b","a") if swap else ("a","b")
                for reverse in (False,True):
                    command = f"I1 0 {a} {wave}\n"
                    deck = latch.replace("v(a,b)",f"v({a},{b})")
                    name = f"{'ramp' if ramp else 'dc'}-{exp}-{a}-{'pre' if reverse else 'post'}"
                    yield Case(name, (command+deck if reverse else deck+command),
                               {"edge":(expected,10e-12),"last":(1.,1e-4)},exp>=17)
        for exp in (5,12,18):
            wave = f"pwl(0 0 1n 0 1.1n 1e-{exp} 1.2n 1e-{exp} 1.3n 0)" if ramp else f"1e-{exp}"
            pair = "".join(f"I{i} 0 {p} {wave}\n" for i,p in enumerate("ab"))
            yield Case(f"balanced-{'ramp' if ramp else 'dc'}-{exp}",pair+latch.split(".measure")[0]+
                       ".measure peak v(a,b) max\n.measure valley v(a,b) min\n",
                       {"peak":(0,1e-9),"valley":(0,1e-9)})


def switches():
    # Deep saturation makes drain current a prescribed quadratic in gate
    # overdrive. Integrate each linear excursion, including off intervals.
    for delay in (0,1000,100000):
        for count in (1,8):
            for peak in (.6,.9):
                cycle = [(0,.1),(330,.4),(415,peak),(520,.4),(660,.1),(1000,.1)]
                knots = [(0,.1)] + ([(delay,.1)] if delay else [])
                for i in range(count):
                    knots.extend((delay+1000*i+t,v) for t,v in cycle[1:])
                drive = " ".join(f"{t}p {v}" for t,v in knots)
                stop = delay+1000*count
                deck = f"""Vg g 0 pwl({drive})
C1 x 0 10p ic=1
M1 x g 0 0 n w=1u l=1u
.model n nmos (vto=.4 kp=2m)
.tran to={stop}p init=given
.measure final v(x) at={stop}p
.measure low v(x) min
"""
                target = 1-count*1e8*(peak-.4)**2*(520-330)*1e-12/3
                yield Case(f"saturation-{delay}-{count}-{peak}",deck,
                           {"final":(target,3e-5),"low":(target,3e-5)})
                # Force the capacitive source current to jump at corners.
                deck += "C2 g 0 5p ic=.1\n.measure charge i(Vg) integral\n"
                yield Case(f"charge-{delay}-{count}-{peak}",deck,
                           {"final":(target,3e-5),"charge":(0,1e-16)})


def run(engine,case):
    p = subprocess.run([engine,"--generic","-"],input=case.deck,text=True,
                       capture_output=True,timeout=15)
    data = json.loads(p.stdout)
    if data["status"] != "ok":
        code = data.get("error",{}).get("code",data["status"])
        return ("flagged" if code == "E_GROWTH" and case.sensitive else "failed",code)
    result = []
    for k,(target,tol) in case.check.items():
        value = data["results"][k]["value"]
        if abs(value-target) > tol:
            result.append(f"{k}={value:.16g}, expected {target:.16g} ± {tol:.2g}")
    return ("wrong"," ".join(result)) if result else ("ok",str(data["stats"]["steps"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("engines",nargs="+",type=Path)
    p.add_argument("--print",dest="show")
    args = p.parse_args()
    for trial in [*kicks(),*switches()]:
        if args.show:
            if trial.name == args.show:
                print(trial.deck,end="")
            continue
        row = [run(engine,trial) for engine in args.engines]
        if any(status != "ok" for status,_ in row):
            print(trial.name,*row)
