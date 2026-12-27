"""Replay explicit skew witnesses on independent adaptive transient grids."""
import argparse
import bisect
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile


def run(path, cmd):
    r = subprocess.run(cmd, text=True, capture_output=True, cwd=path, timeout=60,
                       env={**os.environ, "OMP_NUM_THREADS":"1"})
    if r.returncode:
        raise RuntimeError(f"{cmd} exited {r.returncode} {r.stderr[-500:]} {r.stdout[-500:]}")
    return r.stdout


def schedule(deck, witness):
    devices = []
    delays = {k.lower():s for k,s in witness["delays"].items()}
    for line in deck.read_text().split(".tran")[0].splitlines():
        if "pwl(" in line:
            name = line.split()[0].lower()
            head, knots = line[:-1].split("pwl(")
            fields = knots.split()
            # Both fixtures have an initial zero plateau. Keep a sample
            # at zero and regenerate every following knot in SI units.
            assert fields[:2] == ["0","0"] and fields[3]=="0"
            shift = delays.pop(name)
            for j in range(2,len(fields),2):
                assert fields[j].endswith("n")
                t = float(fields[j][:-1]+"e-9")
                fields[j] = format(t+shift, ".17g")
            line = head+"pwl("+" ".join(fields)+")"
        devices.append(line)
    assert not delays
    pair = "v 0" if deck.stem=="overlap" else "y b"
    devices.append("Eprobe observer 0 "+pair+" 1")
    return "\n".join(devices)+"\n"


def replay(engine, exe, devices, end, maxstep, t):
    ng = engine=="ngspice"
    body = "Mirch skew replay\n"+devices
    if ng:
        body += f""".option klu method=gear maxord=2 reltol=1e-8 vntol=1e-10 abstol=1e-16
.control
set numdgt=17
tran {maxstep} {end} 0 {maxstep}
wrdata wave.dat v(observer)
quit
.endc
.end
"""
    else:
        body += f""".options timeint reltol=1e-8 abstol=1e-13
.tran {maxstep} {end} 0 {maxstep}
.print tran format=csv precision=16 v(observer)
.end
"""
    cmd = [exe, *(["-n","-b"] if ng else []),"case.cir"]
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path/"case.cir").write_text(body)
        log = run(path,cmd)
        if ng and "Using KLU" not in log:
            raise RuntimeError("expected ngspice KLU")
        raw = (path/("wave.dat" if ng else "case.cir.csv")).read_text().splitlines()
        rows = [tuple(map(float,r.split(None if ng else ","))) for r in raw[0 if ng else 1:]]
    x,y = zip(*rows)
    if (x[0]!=0 or not math.isclose(x[-1],float(end[:-1]+"e-9"),rel_tol=1e-12)
        or not all(a<b for a,b in zip(x,x[1:])) or not all(map(math.isfinite,y))):
        raise ValueError(f"incomplete {engine} grid")
    i = bisect.bisect_left(x,t)
    u = (t-x[i-1])/(x[i]-x[i-1])
    return dict(engine=engine, step=maxstep, samples=len(rows), peak=max(y),
                at=(1-u)*y[i-1]+u*y[i], sha256=hashlib.sha256(body.encode()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary",type=Path)
    parser.add_argument("refs",type=Path,help="directory holding ngspice-47 and Xyce-7.10.0")
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    rows = []
    for name,delay,stop in [("overlap","Va=0:2n","6n"), ("ringing","Va=0:5n","10n"),
                            ("ringing","Vb=0:5n","10n")]:
        deck = Path(__file__).with_name(name+".cir").resolve()
        data = json.loads(run(Path.cwd(),[args.binary.resolve(),"--skew",deck,
                                          "--delay",delay,"--gap","1n"]))
        w = data["witness"]
        body = schedule(deck,w)
        for engine,exe in [("ngspice","ngspice-47"),("xyce","Xyce-7.10.0")]:
            pair = [replay(engine,(args.refs/exe).resolve(),body,stop,h,w["time"])
                    for h in ("500f","100f")]
            for point in pair:
                point.update(deck=name,delay=delay,witness=w)
                for key in ("at","peak"):
                    point[key+"_error"] = point[key]-w["lower"]
                    if abs(point[key+"_error"])>1e-5:
                        raise ValueError(point)
            rows.extend(pair)
            print(name,delay,engine,*(f'{p["at_error"]:+.3g}/{p["peak_error"]:+.3g} V'
                                     for p in pair))
    if args.output:
        args.output.write_text(json.dumps(rows,indent=2)+"\n")


if __name__=="__main__":
    main()
